"""The fine-tuning arms' evaluation: the tutorial's metrics per test condition, and the endpoint fixed in advance.

    python -m idtrack_reproducibility.experiments.uc_models.finetune evaluate --label <v>   # exp_uc_models_gpu

The metrics are the tutorial's (its cells 10 and 16), computed by its own code on the stored predictions of each run
(`runs/<arm>_s<k>/test.npz`): `scgpt.utils.compute_perturbation_metrics` (`pearson`, `pearson_de`, `pearson_delta`,
`pearson_de_delta`: Pearson's correlation over genes of the mean predicted and observed expression of a condition's
cells, or of their change from the control cells' mean, over all genes or the condition's 20 most changed genes),
and GEARS's `non_dropout_analysis` (`pearson_delta_top20_de_non_dropout`, `pearson_top20_de_non_dropout`: the same on
the condition's 20 most changed genes that are not dropouts), each per test condition. A metric of a set of conditions
is the mean over its conditions, as the tutorial's code averages them.

The endpoint (docs/experiments/uc_models.md, "The fine-tuning arms"; fixed before any run was evaluated), for each
metric, `HEADLINE` first:

- (a) the primary: the test conditions whose target the arm `exact` pads (`padded_exact`); per seed, the arms'
  metrics and their difference (`read` minus `exact`: same seed, same split, same conditions); the mean of the seeds'
  differences with a t interval over seeds; and the mean of the per-condition differences of every seed with an
  interval from `DRAWS` draws of targets (a condition's target is the unit: a target in the test set of two seeds is
  one cluster);
- (b) every test condition (`all`);
- the conditions whose target both arms feed (`fed_both`): where the arms differ only in genes other than the target;
- (c) per padded target (`finetune_targets.tsv`).

Tables, under `derived/tables/<label>/`: `finetune_conditions.tsv` (per run and test condition, every metric),
`finetune_endpoint.tsv` (per set of conditions, metric and seed, and over seeds), `finetune_targets.tsv`,
`finetune_runs.tsv` (per run: the tutorial's printed test metrics, epochs, seconds, peak memory, the GPU).
"""
import csv
import json
import math
import os
import random

METRICS = ("pearson_de_delta", "pearson_delta", "pearson_de", "pearson", "pearson_delta_top20_de_non_dropout",
           "pearson_top20_de_non_dropout")
HEADLINE = "pearson_de_delta"
SETS = ("padded_exact", "all", "fed_both")
DRAWS = 10000
DRAW_SEED = 20261201
# Student's t, two-sided 95 %, by degrees of freedom (scipy.stats.t.ppf(0.975, df)).
T975 = {1: 12.706205, 2: 4.302653, 3: 3.182446, 4: 2.776445, 5: 2.570582, 6: 2.446912, 7: 2.364624, 8: 2.306004,
        9: 2.262157}


def _mean(xs):
    xs = [x for x in xs if x is not None and not math.isnan(x)]
    return sum(xs) / len(xs) if xs else float("nan")


def in_set(row, name):
    if name == "all":
        return True
    if name == "padded_exact":
        return row["padded_exact"] == "yes"
    if name == "fed_both":
        return row["padded_exact"] == "no" and row["padded_read"] == "no"
    raise ValueError(name)


def paired(rows, metric, name):
    """{(seed, condition): (target, exact, read)} of the conditions of a set that both arms of a seed hold."""
    by = {}
    for r in rows:
        if in_set(r, name):
            by.setdefault((int(r["seed"]), r["condition"]), {})[r["arm"]] = (r["target"], float(r[metric]))
    return {k: (v["exact"][0], v["exact"][1], v["read"][1]) for k, v in by.items() if "exact" in v and "read" in v}


def bootstrap_targets(pairs, draws=DRAWS, seed=DRAW_SEED):
    """95 % interval of the mean per-condition difference, drawing targets (clusters) with replacement."""
    by_target = {}
    for (_s, _c), (t, e, r) in pairs.items():
        by_target.setdefault(t, []).append(r - e)
    targets = sorted(by_target)
    if len(targets) < 2:
        return float("nan"), float("nan")
    rng = random.Random(seed)
    stats = []
    for _ in range(draws):
        ds = []
        for t in rng.choices(targets, k=len(targets)):
            ds += by_target[t]
        stats.append(sum(ds) / len(ds))
    stats.sort()
    return stats[int(0.025 * draws)], stats[min(draws - 1, int(math.ceil(0.975 * draws)) - 1)]


def endpoint(rows, seeds):
    """The rows of `finetune_endpoint.tsv` from the rows of `finetune_conditions.tsv`."""
    out = []
    for name in SETS:
        for metric in (HEADLINE,) + tuple(m for m in METRICS if m != HEADLINE):
            pairs = paired(rows, metric, name)
            diffs = []
            for s in seeds:
                p = {k: v for k, v in pairs.items() if k[0] == s}
                e, r = _mean([v[1] for v in p.values()]), _mean([v[2] for v in p.values()])
                d = r - e if p else float("nan")
                if p:
                    diffs.append(d)
                out.append(dict(set=name, metric=metric, seed=s, conditions=len(p), targets=len({v[0] for v in p.values()}),
                                exact=_r(e), read=_r(r), difference=_r(d), low="", high="", interval="",
                                read_higher=sum(1 for v in p.values() if v[2] > v[1]),
                                read_lower=sum(1 for v in p.values() if v[2] < v[1])))
            m = _mean(diffs)
            if len(diffs) >= 2:
                sd = math.sqrt(sum((d - m) ** 2 for d in diffs) / (len(diffs) - 1))
                h = T975[len(diffs) - 1] * sd / math.sqrt(len(diffs))
                lo, hi = m - h, m + h
            else:
                lo = hi = float("nan")
            out.append(dict(set=name, metric=metric, seed="mean_of_seeds", conditions=len(pairs),
                            targets=len({v[0] for v in pairs.values()}),
                            exact=_r(_mean([_mean([v[1] for k, v in pairs.items() if k[0] == s]) for s in seeds])),
                            read=_r(_mean([_mean([v[2] for k, v in pairs.items() if k[0] == s]) for s in seeds])),
                            difference=_r(m), low=_r(lo), high=_r(hi), interval=f"t over {len(diffs)} seeds",
                            read_higher=sum(1 for v in pairs.values() if v[2] > v[1]),
                            read_lower=sum(1 for v in pairs.values() if v[2] < v[1])))
            pm = _mean([v[2] - v[1] for v in pairs.values()])
            lo, hi = bootstrap_targets(pairs)
            out.append(dict(set=name, metric=metric, seed="pooled_conditions", conditions=len(pairs),
                            targets=len({v[0] for v in pairs.values()}), exact=_r(_mean([v[1] for v in pairs.values()])),
                            read=_r(_mean([v[2] for v in pairs.values()])), difference=_r(pm), low=_r(lo), high=_r(hi),
                            interval=f"{DRAWS} draws of targets",
                            read_higher=sum(1 for v in pairs.values() if v[2] > v[1]),
                            read_lower=sum(1 for v in pairs.values() if v[2] < v[1])))
    return out


def targets(rows):
    """Per target the arm `exact` pads: the seeds whose test set holds it, each metric per arm (mean over those seeds)."""
    out = []
    for t in sorted({r["target"] for r in rows if r["padded_exact"] == "yes"}):
        rs = [r for r in rows if r["target"] == t]
        row = dict(target=t, seeds=" ".join(sorted({str(r["seed"]) for r in rs}, key=int)), cells=rs[0]["cells"])
        for metric in METRICS:
            e = _mean([float(r[metric]) for r in rs if r["arm"] == "exact"])
            d = _mean([float(r[metric]) for r in rs if r["arm"] == "read"])
            row.update({f"{metric}_exact": _r(e), f"{metric}_read": _r(d), f"{metric}_difference": _r(d - e)})
        out.append(row)
    return out


def _r(x):
    return "" if x is None or (isinstance(x, float) and math.isnan(x)) else round(float(x), 6)


def _write(path, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path + ".tmp", "w") as fh:
        w = csv.DictWriter(fh, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    os.replace(path + ".tmp", path)


# --------------------------------------------------------------------------------------------------- the runs


def condition_rows(L, label, runs):
    """Every metric per run and test condition, by the tutorial's code (needs the GPU environment, not a GPU)."""
    import numpy as np
    from gears.inference import non_dropout_analysis
    from scgpt.utils import compute_perturbation_metrics

    from idtrack_reproducibility.experiments.uc_models import finetune as FT
    pert_data = FT._pert_data(L)
    adata = pert_data.adata
    ctrl = adata[adata.obs["condition"] == "ctrl"]
    cells = adata.obs["condition"].astype(str).value_counts().to_dict()
    with open(L.derived("tables", label, "finetune_inputs_targets.tsv")) as fh:
        tg = {r["target"]: r for r in csv.DictReader(fh, delimiter="\t")}
    rows, whole = [], []
    for arm, seed, d in runs:
        z = np.load(os.path.join(d, "test.npz"), allow_pickle=False)
        res = {k: z[k] for k in z.files}
        nd = non_dropout_analysis(adata, res)
        whole.append((arm, seed, compute_perturbation_metrics(res, ctrl)))
        for c in sorted(set(res["pert_cat"].tolist())):
            mask = res["pert_cat"] == c
            sub = {k: v[mask] for k, v in res.items()}
            m = compute_perturbation_metrics(sub, ctrl)
            t = " ".join(x for x in c.split("+") if x != "ctrl")
            rows.append(dict(arm=arm, seed=seed, condition=c, target=t, cells=cells.get(c, 0),
                             padded_exact=tg[t]["padded_exact"], padded_read=tg[t]["padded_read"],
                             **{k: _r(m[k]) for k in METRICS[:4]},
                             **{k: _r(nd[c][k]) for k in METRICS[4:]}))
    return rows, whole


def finished_runs(L, label):
    from idtrack_reproducibility.experiments.uc_models import finetune as FT
    out = []
    for arm in ("exact", "read"):
        for seed in sorted(FT.SEEDS):
            d = FT.run_dir(L, label, arm, seed)
            if os.path.exists(os.path.join(d, "done.json")):
                out.append((arm, seed, d))
    return out


def run(L, label):
    from idtrack_reproducibility.experiments.uc_models import finetune as FT
    runs = finished_runs(L, label)
    missing = [(a, s) for a in ("exact", "read") for s in FT.SEEDS if not any(r[:2] == (a, s) for r in runs)]
    if missing:
        raise SystemExit(f"runs not finished: {missing}")
    rows, whole = condition_rows(L, label, runs)
    _write(L.derived("tables", label, "finetune_conditions.tsv"), rows)
    ep = endpoint(rows, sorted(FT.SEEDS))
    _write(L.derived("tables", label, "finetune_endpoint.tsv"), ep)
    _write(L.derived("tables", label, "finetune_targets.tsv"), targets(rows))
    rr = []
    for (arm, seed, d), (_a, _s, m) in zip(runs, whole):
        with open(os.path.join(d, "done.json")) as fh:
            done = json.load(fh)
        # the tutorial's printed test metrics (its cell 16), and the same metrics recomputed from the stored
        # predictions: equal, or the stored predictions are not those the run evaluated
        rr.append(dict(arm=arm, seed=seed, split_seed=done["split_seed"], train_seed=done["train_seed"],
                       epochs_run=done["epochs_run"], best_epoch=done["best_epoch"], genes_fed=done["genes_fed"],
                       **{f"test_{k}": _r(done["test_metrics"][k]) for k in METRICS[:4]},
                       **{f"recomputed_{k}": _r(m[k]) for k in METRICS[:4]},
                       seconds_epochs=done["seconds_epochs"], seconds_test=done["seconds_test"],
                       peak_gpu_gb=done["peak_gpu_gb"], gpu=done["gpu"]))
    _write(L.derived("tables", label, "finetune_runs.tsv"), rr)
    for r in ep:
        if r["metric"] == HEADLINE:
            print(r)
