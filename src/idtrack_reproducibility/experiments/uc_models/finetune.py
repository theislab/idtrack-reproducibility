"""scGPT's perturbation tutorial, fine-tuned and evaluated in two arms that differ only in which genes get a token.

    python -m idtrack_reproducibility.experiments.uc_models.finetune prepare                                # CPU
    python -m idtrack_reproducibility.experiments.uc_models.finetune train --label <v> --arm <arm> --seed <k> # a GPU
    python -m idtrack_reproducibility.experiments.uc_models.finetune pilot --label <v> --epochs <n>        # a GPU
    python -m idtrack_reproducibility.experiments.uc_models.finetune evaluate --label <v>                  # CPU

All run in `environments/exp_uc_models_gpu.yml` (scGPT 0.2.1, GEARS 0.0.2). The tutorial is scGPT's
`tutorials/Tutorial_Perturbation.ipynb` (stored in `raw/`); its settings are `TUTORIAL`, its seeds `SEEDS`, and every
departure from it is listed in `DEPARTURES` (docs/experiments/uc_models.md, "The fine-tuning arms").

`prepare` gives GEARS its data folder from the store, without the network (`derived/finetune/gears/`: the screen's
archive unpacked, GEARS's gene list and gene-to-GO table), builds GEARS's cell graphs once with the tutorial's seed,
makes the splits of every seed of `SEEDS` by GEARS's own splitter and writes them (`derived/finetune/splits.tsv`:
seed, condition, set, target, cells).

`train` runs the tutorial's fine-tuning (its cells 3 to 11) in one arm and seed: the genes' tokens are the arm's
(`arms.tsv` of the label), everything else is the tutorial's. It keeps a checkpoint after every epoch and continues
from it when run again; at the end it runs the tutorial's test evaluation (its cell 16: `eval_perturb` on the test
loader with the best model) and stores the predictions (`derived/finetune/<label>/runs/<arm>_s<k>/test.npz`) with the
validation metrics of every epoch (`epochs.tsv`) and the run's record (`done.json`: GPU, seconds, peak memory). A run
whose `done.json` is there is not made again; `--force` removes the run's folder first, so that the run is made anew
(its steps declare it, `prepare` and `evaluate` too, which write their outputs whole: the spine adds it where a run's
outputs are not the present code's, while a run that a job left without its outputs continues from its checkpoint).
`pilot` is the same run in the arm `exact` and seed 1 for a few epochs, to measure the cost; it writes under
`pilot/`.

`evaluate` reads the stored predictions and computes the tutorial's metrics by the tutorial's own code
(`scgpt.utils.compute_perturbation_metrics`; GEARS's `deeper_analysis` and `non_dropout_analysis`) per test
condition, and the endpoint fixed in advance (`evaluation.py`).
"""
import argparse
import copy
import csv
import json
import os
import shutil
import time
import zipfile

from idtrack_reproducibility.experiments.uc_models import layout as LY
from idtrack_reproducibility.experiments.uc_models import perturb as PT
from idtrack_reproducibility.experiments.uc_models import sources as S

# The tutorial's settings (its cell 3), as written; `use_fast_transformer` is the one departure (DEPARTURES).
TUTORIAL = dict(pad_token="<pad>", special_tokens=("<pad>", "<cls>", "<eoc>"), pad_value=0, pert_pad_id=0,
                include_zero_gene="all", max_seq_len=1536, MLM=True, CLS=False, CCE=False, MVC=False, ECS=False,
                amp=True, load_param_prefixs=("encoder", "value_encoder", "transformer_encoder"), lr=1e-4,
                batch_size=64, eval_batch_size=64, epochs=15, schedule_interval=1, early_stop=10, embsize=512,
                d_hid=512, nlayers=12, nhead=8, n_layers_cls=3, dropout=0.0, use_fast_transformer=False,
                log_interval=100, data_name="adamson", split="simulation")
# A run's seed k: GEARS's split seed and the training seed (scgpt.utils.set_seed). Seed 1 is the tutorial's own run
# (split seed 1, training seed 42).
SEEDS = {1: (1, 42), 2: (2, 43), 3: (3, 44)}
PILOT = (1, "exact")
DEPARTURES = [
    "attention by PyTorch's own layer (`use_fast_transformer=False`) instead of flash-attn 1.x, which publishes no "
    "binary and must be compiled against CUDA 11.7; the pretrained weights are loaded by scGPT's `load_pretrained`, "
    "which maps flash-attn's fused projection to PyTorch's (the same parameters)",
    "the genes' tokens come from the arm (`arms.tsv`); in the arm `exact` they are the tutorial's own (checked)",
    "a checkpoint after every epoch, so that a job ended by the scheduler continues where it stopped",
    "seeds 2 and 3: GEARS's split seed and the training seed one and two above the tutorial's",
]
GEARS_FILES = {"gene2go_all.pkl": "https://dataverse.harvard.edu/api/access/datafile/6153417",
               "essential_all_data_pert_genes.pkl": "https://dataverse.harvard.edu/api/access/datafile/6934320"}
SCGPT_HUMAN = ("best_model.pt", "args.json", "vocab.json")


# --------------------------------------------------------------------------------------------------- places


def gears_dir(L):
    return os.path.dirname(L.derived("finetune", "gears", "x"))


def run_dir(L, label, arm, seed, pilot_epochs=None):
    name = f"{arm}_s{seed}" + (f"_e{pilot_epochs}" if pilot_epochs else "")
    return os.path.dirname(L.derived("finetune", label, "pilot" if pilot_epochs else "runs", name, "x"))


def model_files(L):
    """{name: stored file} of scGPT's pretrained whole-human model (fetched by `fetch scgpt`)."""
    from idtrack_reproducibility.experiments.uc_models import store as ST
    s = ST.Store(L.raw())
    page = s.full(S.path_of(S.SCGPT_HUMAN_FOLDER))
    ids = S.drive_files(page)
    out = {}
    for name in SCGPT_HUMAN:
        p = S.drive_path(ids[name], name)
        if not s.has(p):
            raise FileNotFoundError(f"{name} of scGPT's model is not in the store: run `fetch scgpt` first")
        out[name] = s.full(p)
    return out


# --------------------------------------------------------------------------------------------------- prepare


def _gears_data(L):
    """GEARS's data folder from the store: the screen's archive unpacked, its gene list and gene-to-GO table."""
    g = gears_dir(L)
    z = S.file_of(L, PT.ADAMSON)
    with zipfile.ZipFile(z) as zf:
        for m in zf.namelist():
            if m.endswith("/") or "/." in m:
                continue
            dst = os.path.join(g, m)
            if not os.path.exists(dst):
                os.makedirs(os.path.dirname(dst), exist_ok=True)
                with zf.open(m) as src, open(dst + ".part", "wb") as out:
                    shutil.copyfileobj(src, out, 1 << 22)
                os.replace(dst + ".part", dst)
    for name, url in GEARS_FILES.items():
        dst = os.path.join(g, name)
        if not os.path.exists(dst):
            shutil.copyfile(S.file_of(L, url), dst + ".part")
            os.replace(dst + ".part", dst)
    return g


def _pert_data(L, split_seed=None, loaders=False):
    from gears import PertData
    pd_ = PertData(gears_dir(L))
    pd_.load(data_name=TUTORIAL["data_name"])
    if split_seed is not None:
        pd_.prepare_split(split=TUTORIAL["split"], seed=split_seed)
        if loaders:
            pd_.get_dataloader(batch_size=TUTORIAL["batch_size"], test_batch_size=TUTORIAL["eval_batch_size"])
    return pd_


def prepare(L):
    from scgpt.utils import set_seed
    _gears_data(L)
    set_seed(SEEDS[1][1])  # the tutorial's seed when GEARS builds its cell graphs (its cell 1, before cell 5)
    pd_ = _pert_data(L)
    cells = pd_.adata.obs["condition"].astype(str).value_counts().to_dict()
    rows = []
    for k, (split_seed, _) in sorted(SEEDS.items()):
        pd_.prepare_split(split=TUTORIAL["split"], seed=split_seed)
        for part, conds in sorted(pd_.set2conditions.items()):
            for c in sorted(conds):
                rows.append(dict(seed=k, split_seed=split_seed, condition=c, set=part,
                                 target=" ".join(x for x in c.split("+") if x != "ctrl"), cells=cells.get(c, 0)))
    out = L.derived("finetune", "splits.tsv")
    with open(out + ".tmp", "w") as fh:
        w = csv.DictWriter(fh, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    os.replace(out + ".tmp", out)
    for k in SEEDS:
        print(k, {p: sum(1 for r in rows if r["seed"] == k and r["set"] == p) for p in ("train", "val", "test")})


# --------------------------------------------------------------------------------------------------- train


def arm_tokens(L, label, arm, genes_ids):
    """The arm's token of every gene of the screen in the AnnData file's order ('' is `<pad>`); the rows of `arms.tsv`
    must be the same genes in the same order."""
    with open(L.derived("finetune", label, "arms.tsv")) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    ids = [r["gene_id"] for r in rows]
    if ids != list(genes_ids):
        raise SystemExit("arms.tsv does not list the screen's genes in the AnnData file's order")
    return [r[arm] for r in rows]


def _record(path, row):
    new = not os.path.exists(path)
    with open(path, "a") as fh:
        if new:
            fh.write("\t".join(row) + "\n")
        fh.write("\t".join(str(v) for v in row.values()) + "\n")


def train(L, label, arm, seed, epochs=None, pilot=False):
    import numpy as np
    import torch
    from torch import nn
    from scgpt.loss import masked_mse_loss
    from scgpt.model import TransformerGenerator
    from scgpt.tokenizer.gene_tokenizer import GeneVocab
    from scgpt.utils import compute_perturbation_metrics, load_pretrained, map_raw_id_to_vocab_id, set_seed

    T = dict(TUTORIAL)
    epochs = epochs or T["epochs"]
    out = run_dir(L, label, arm, seed, epochs if pilot else None)
    if os.path.exists(os.path.join(out, "done.json")):
        print(f"{out}: done")
        return
    os.makedirs(out, exist_ok=True)
    split_seed, train_seed = SEEDS[seed]
    set_seed(train_seed)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    if device.type != "cuda":
        raise SystemExit("train needs a GPU")
    pert_data = _pert_data(L, split_seed, loaders=True)

    files = model_files(L)
    vocab = GeneVocab.from_file(files["vocab.json"])
    for s in T["special_tokens"]:
        if s not in vocab:
            vocab.append_token(s)
    genes = pert_data.adata.var["gene_name"].tolist()
    from idtrack_reproducibility.experiments.uc_models import names as N
    tokens = arm_tokens(L, label, arm, [N.unversion(g) for g in pert_data.adata.var.index])
    tutorial_ids = np.array([vocab[g] if g in vocab else vocab[T["pad_token"]] for g in genes], dtype=int)
    vocab.set_default_index(vocab["<pad>"])
    gene_ids = np.array([vocab[t] if t else vocab[T["pad_token"]] for t in tokens], dtype=int)
    if arm == "exact" and not (gene_ids == tutorial_ids).all():
        raise SystemExit("the arm `exact` differs from the tutorial's own lookup")
    n_genes = len(genes)
    fed = int((gene_ids != vocab[T["pad_token"]]).sum())
    print(f"arm {arm} seed {seed}: {fed}/{n_genes} genes fed", flush=True)

    with open(files["args.json"]) as fh:
        cfg = json.load(fh)
    T.update(embsize=cfg["embsize"], nhead=cfg["nheads"], d_hid=cfg["d_hid"], nlayers=cfg["nlayers"],
             n_layers_cls=cfg["n_layers_cls"])
    model = TransformerGenerator(len(vocab), T["embsize"], T["nhead"], T["d_hid"], T["nlayers"],
                                 nlayers_cls=T["n_layers_cls"], n_cls=1, vocab=vocab, dropout=T["dropout"],
                                 pad_token=T["pad_token"], pad_value=T["pad_value"], pert_pad_id=T["pert_pad_id"],
                                 use_fast_transformer=T["use_fast_transformer"])
    pretrained = torch.load(files["best_model.pt"], map_location="cpu")
    # the tutorial's cell 8: only the parameters whose names start with its prefixes; scGPT's own loader maps the
    # fused attention projection of flash-attn to PyTorch's (DEPARTURES)
    load_pretrained(model, pretrained, prefix=list(T["load_param_prefixs"]), verbose=False)
    model.to(device)

    criterion = masked_mse_loss
    optimizer = torch.optim.Adam(model.parameters(), lr=T["lr"])
    scheduler = torch.optim.lr_scheduler.StepLR(optimizer, T["schedule_interval"], gamma=0.9)
    scaler = torch.cuda.amp.GradScaler(enabled=T["amp"])
    ctrl = pert_data.adata[pert_data.adata.obs["condition"] == "ctrl"]

    state = dict(epoch=0, best_val_corr=0.0, patience=0, seconds=0.0)
    best_model = None
    ck = os.path.join(out, "checkpoint.pt")
    if os.path.exists(ck):
        c = torch.load(ck, map_location="cpu")
        model.load_state_dict(c["model"])
        optimizer.load_state_dict(c["optimizer"])
        scheduler.load_state_dict(c["scheduler"])
        scaler.load_state_dict(c["scaler"])
        state = c["state"]
        best_model = copy.deepcopy(model)
        best_model.load_state_dict(c["best_model"])
        torch.set_rng_state(c["rng"]["torch"])
        torch.cuda.set_rng_state_all(c["rng"]["cuda"])
        np.random.set_state(c["rng"]["numpy"])
        import random
        random.setstate(c["rng"]["python"])
        print(f"continued after epoch {state['epoch']}", flush=True)

    def run_epoch(epoch):
        model.train()
        loader = pert_data.dataloader["train_loader"]
        t0, total = time.time(), 0.0
        for batch, batch_data in enumerate(loader):
            batch_size = len(batch_data.y)
            batch_data.to(device)
            x = batch_data.x
            ori_gene_values = x[:, 0].view(batch_size, n_genes)
            pert_flags = x[:, 1].long().view(batch_size, n_genes)
            target_gene_values = batch_data.y
            input_gene_ids = torch.arange(n_genes, device=device, dtype=torch.long)
            if len(input_gene_ids) > T["max_seq_len"]:
                input_gene_ids = torch.randperm(len(input_gene_ids), device=device)[:T["max_seq_len"]]
            input_values = ori_gene_values[:, input_gene_ids]
            input_pert_flags = pert_flags[:, input_gene_ids]
            target_values = target_gene_values[:, input_gene_ids]
            mapped = map_raw_id_to_vocab_id(input_gene_ids, gene_ids).repeat(batch_size, 1)
            src_key_padding_mask = torch.zeros_like(input_values, dtype=torch.bool, device=device)
            with torch.cuda.amp.autocast(enabled=T["amp"]):
                output_dict = model(mapped, input_values, input_pert_flags, src_key_padding_mask=src_key_padding_mask,
                                    CLS=T["CLS"], CCE=T["CCE"], MVC=T["MVC"], ECS=T["ECS"])
                output_values = output_dict["mlm_output"]
                masked_positions = torch.ones_like(input_values, dtype=torch.bool)
                loss = criterion(output_values, target_values, masked_positions)
            model.zero_grad()
            scaler.scale(loss).backward()
            scaler.unscale_(optimizer)
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0, error_if_nonfinite=False if scaler.is_enabled()
                                           else True)
            scaler.step(optimizer)
            scaler.update()
            total += loss.item()
            if batch % T["log_interval"] == 0 and batch > 0:
                print(f"| epoch {epoch:3d} | {batch:3d}/{len(loader):3d} batches | ms/batch "
                      f"{(time.time() - t0) * 1000 / (batch + 1):5.1f} | loss {total / (batch + 1):5.3f} |", flush=True)
        return total / max(1, len(loader))

    while state["epoch"] < epochs:
        epoch = state["epoch"] + 1
        t0 = time.time()
        loss = run_epoch(epoch)
        t_train = time.time() - t0
        val_res = eval_perturb(pert_data.dataloader["val_loader"], model, device, gene_ids, T)
        val_metrics = compute_perturbation_metrics(val_res, ctrl)
        elapsed = time.time() - t0
        state["seconds"] += elapsed
        val_score = val_metrics["pearson"]
        best = val_score > state["best_val_corr"]
        if best:
            state["best_val_corr"] = val_score
            best_model = copy.deepcopy(model)
            state["patience"] = 0
            state["best_epoch"] = epoch
        else:
            state["patience"] += 1
        _record(os.path.join(out, "epochs.tsv"), dict(
            epoch=epoch, train_loss=round(loss, 6), seconds_train=round(t_train, 1), seconds=round(elapsed, 1),
            best="yes" if best else "no", peak_gpu_gb=round(torch.cuda.max_memory_allocated() / 2 ** 30, 2),
            **{f"val_{k}": round(float(v), 6) for k, v in val_metrics.items()}))
        print(f"| end of epoch {epoch:3d} | time: {elapsed:5.1f}s | val {val_metrics}", flush=True)
        state["epoch"] = epoch
        stop = state["patience"] >= T["early_stop"]
        if not stop:
            scheduler.step()
        import random
        torch.save(dict(model=model.state_dict(), optimizer=optimizer.state_dict(), scheduler=scheduler.state_dict(),
                        scaler=scaler.state_dict(), best_model=best_model.state_dict(), state=state,
                        rng=dict(torch=torch.get_rng_state(), cuda=torch.cuda.get_rng_state_all(),
                                 numpy=np.random.get_state(), python=random.getstate())), ck + ".part")
        os.replace(ck + ".part", ck)
        if stop:
            print(f"Early stop at epoch {epoch}", flush=True)
            break

    t0 = time.time()
    test_res = eval_perturb(pert_data.dataloader["test_loader"], best_model, device, gene_ids, T)
    t_test = time.time() - t0
    np.savez_compressed(os.path.join(out, "test.npz.part.npz"), **test_res)
    os.replace(os.path.join(out, "test.npz.part.npz"), os.path.join(out, "test.npz"))
    test_metrics = compute_perturbation_metrics(test_res, ctrl)
    torch.save(best_model.state_dict(), os.path.join(out, "best_model.pt"))
    done = dict(arm=arm, seed=seed, split_seed=split_seed, train_seed=train_seed, label=label, epochs_run=state["epoch"],
                best_epoch=state.get("best_epoch"), genes_fed=fed, genes=n_genes,
                seconds_epochs=round(state["seconds"], 1), seconds_test=round(t_test, 1),
                peak_gpu_gb=round(torch.cuda.max_memory_allocated() / 2 ** 30, 2),
                gpu=torch.cuda.get_device_name(0), torch=torch.__version__, cuda=torch.version.cuda,
                test_metrics={k: float(v) for k, v in test_metrics.items()}, settings=T, departures=DEPARTURES)
    with open(os.path.join(out, "done.json.part"), "w") as fh:
        json.dump(done, fh, indent=1, default=list)
    os.replace(os.path.join(out, "done.json.part"), os.path.join(out, "done.json"))
    os.unlink(ck)
    print(json.dumps({k: v for k, v in done.items() if k not in ("settings", "departures")}), flush=True)


def eval_perturb(loader, model, device, gene_ids, T):
    """The tutorial's `eval_perturb` (its cell 9): the model's prediction of every cell of a loader."""
    import numpy as np
    import torch
    model.eval()
    model.to(device)
    pert_cat, pred, truth, pred_de, truth_de = [], [], [], [], []
    for batch in loader:
        batch.to(device)
        pert_cat.extend(batch.pert)
        with torch.no_grad():
            p = model.pred_perturb(batch, include_zero_gene=T["include_zero_gene"], gene_ids=gene_ids)
            t = batch.y
            pred.extend(p.cpu())
            truth.extend(t.cpu())
            for i, de_idx in enumerate(batch.de_idx):
                pred_de.append(p[i, de_idx])
                truth_de.append(t[i, de_idx])
    return dict(pert_cat=np.array(pert_cat),
                pred=torch.stack(pred).detach().cpu().numpy().astype(float),
                truth=torch.stack(truth).detach().cpu().numpy().astype(float),
                pred_de=torch.stack(pred_de).detach().cpu().numpy().astype(float),
                truth_de=torch.stack(truth_de).detach().cpu().numpy().astype(float))


# --------------------------------------------------------------------------------------------------- main


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("what", choices=["prepare", "train", "pilot", "evaluate"])
    LY.add_arguments(ap, force=True)
    ap.add_argument("--label", help="IDTrack's version label of the answers the arm `read` is made from")
    ap.add_argument("--arm", choices=["exact", "read"])
    ap.add_argument("--seed", type=int, choices=sorted(SEEDS))
    ap.add_argument("--epochs", type=int, help="pilot: the epochs to run")
    a = ap.parse_args(argv)
    L = LY.from_args(a)
    if a.what == "prepare":
        prepare(L)
    elif a.what == "train":
        if not (a.label and a.arm and a.seed):
            ap.error("train needs --label, --arm and --seed")
        if a.force:
            shutil.rmtree(run_dir(L, a.label, a.arm, a.seed), ignore_errors=True)
        train(L, a.label, a.arm, a.seed)
    elif a.what == "pilot":
        if not (a.label and a.epochs):
            ap.error("pilot needs --label and --epochs")
        if a.force:
            shutil.rmtree(run_dir(L, a.label, PILOT[1], PILOT[0], a.epochs), ignore_errors=True)
        train(L, a.label, PILOT[1], PILOT[0], epochs=a.epochs, pilot=True)
    else:
        from idtrack_reproducibility.experiments.uc_models import evaluation as EV
        if not a.label:
            ap.error("evaluate needs --label")
        EV.run(L, a.label)


if __name__ == "__main__":
    main()
