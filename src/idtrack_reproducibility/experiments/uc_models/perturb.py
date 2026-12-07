"""A foundation model's own perturbation tutorial on its own input (U15, with GEARS's gene list as U17's control).

    python -m idtrack_reproducibility.experiments.uc_models.perturb prepare   # exp_uc_models.yml
    python -m idtrack_reproducibility.experiments.uc_models.perturb lists
    python -m idtrack_reproducibility.experiments.uc_models.perturb score --label <v>

The input is the screen of Adamson et al. 2016 (GEO GSE90546; the fold's unit) as GEARS distributes it (`adamson.zip`:
5,060 genes with their Ensembl ids and symbols, the condition of every cell, the 20 most changed genes of each
condition that GEARS's and scGPT's evaluation scores, `top_non_dropout_de_20`). The tutorial gives every gene the token
of its symbol in the model's vocabulary and `<pad>` otherwise (its cell 6, which prints "match 4399/5060").

`prepare` reads the archive's AnnData file (unpacked into `derived/perturb/`, removed after reading) and writes
`derived/perturb/genes.tsv` (gene id, symbol, the sum of the expression values), `conditions.tsv` (condition, targets,
cells) and `de20.tsv` (condition, rank, gene id). `lists` writes the list `perturb__adamson__scgpt` (the genes, the
vocabulary's tokens, release 104, the model's own id table `gene_info.csv` as the naming of ids) and
`perturb__adamson__gears` (the 86 targets against GEARS's perturbable genes: its gene list that has GO terms, read at
the release its overlap dating gives).

`score` writes `tables/perturb_genes.tsv.gz` (each gene, its truth, each route's token), `tables/perturb_routes.tsv`
(per route: genes fed, share of expression, among the genes exact matching pads: restored, right, wrong and unjudged by
the truth; targets fed; perturbed cells whose target is fed; scored pairs whose gene is fed) and
`tables/perturb_targets.tsv` (every target and each route's token, in scGPT's and GEARS's lists). Both tables carry the
screen's half (`fold`, of the unit `UNIT`); where the screen is held out (`fold.held_out`), the rows of IDTrack's routes
and of the composed `two_line` (`routes.sealed`) lie in the sealed twin `tables/perturb_routes_sealed.tsv` with every
other route's, and `perturb_targets.tsv` keeps their columns empty, its rows whole in
`tables/perturb_targets_sealed.tsv` (`portal.write_halves`).

The truth of a gene's token is the model's own id table read with the data's own Ensembl id: the token whose id in
`gene_info.csv` is the gene's id (two tables IDTrack did not write); a gene whose id the table does not hold is
unjudged.
"""
import argparse
import csv
import gzip
import json
import os
import zipfile

from idtrack_reproducibility.experiments.uc_models import layout as LY
from idtrack_reproducibility.experiments.uc_models import names as N
from idtrack_reproducibility.experiments.uc_models import routes as RT
from idtrack_reproducibility.experiments.uc_models import sources as S

ADAMSON = "https://dataverse.harvard.edu/api/access/datafile/6154417"
GEARS_GENES = "https://dataverse.harvard.edu/api/access/datafile/6934320"
GEARS_GO = "https://dataverse.harvard.edu/api/access/datafile/6153417"
SCGPT_VOCAB = "https://huggingface.co/u-cellm/scGPT-whole-human/resolve/main/vocab.json"
SCGPT_INFO = "https://github.com/bowang-lab/scGPT/files/13243634/gene_info.csv"
UNIT = "GSE90546"
SCGPT_RELEASE = 104  # the maker's statement: CELLxGENE Census of 2023-05-15, schema 3.0.0, GENCODE 38 = Ensembl 104
MEMBER = "adamson/perturb_processed.h5ad"


def prepare(L):
    import anndata as ad
    import numpy as np
    z = S.file_of(L, ADAMSON)
    tmp = L.derived("perturb", "perturb_processed.h5ad")
    with zipfile.ZipFile(z) as zf, zf.open(MEMBER) as src, open(tmp, "wb") as dst:
        while True:
            b = src.read(1 << 22)
            if not b:
                break
            dst.write(b)
    a = ad.read_h5ad(tmp)
    tot = np.asarray(a.X.sum(axis=0)).ravel()
    with open(L.derived("perturb", "genes.tsv"), "w") as fh:
        fh.write("gene_id\tsymbol\texpression\n")
        for g, s, t in zip(a.var.index, a.var["gene_name"].astype(str), tot):
            fh.write(f"{N.unversion(g)}\t{s}\t{float(t):.4f}\n")
    cond = a.obs["condition"].astype(str).value_counts()
    with open(L.derived("perturb", "conditions.tsv"), "w") as fh:
        fh.write("condition\ttargets\tcells\n")
        for c, n in sorted(cond.items()):
            fh.write(f"{c}\t{' '.join(x for x in c.split('+') if x != 'ctrl')}\t{n}\n")
    names = dict(a.obs[["condition_name", "condition"]].astype(str).drop_duplicates().values)
    with open(L.derived("perturb", "de20.tsv"), "w") as fh:
        fh.write("condition\trank\tgene_id\n")
        for k, genes in a.uns["top_non_dropout_de_20"].items():
            for r, g in enumerate(genes):
                fh.write(f"{names.get(k, k)}\t{r + 1}\t{N.unversion(g)}\n")
    os.unlink(tmp)


def _tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def scgpt_tokens(L):
    with open(S.file_of(L, SCGPT_VOCAB)) as fh:
        vocab = json.load(fh)
    return {t for t in vocab if not t.startswith("<")}


def scgpt_id_table(L):
    import pandas as pd
    gi = pd.read_csv(S.file_of(L, SCGPT_INFO))
    return dict(zip(gi.feature_id.map(N.unversion), gi.feature_name))


def gears_genes(L):
    from idtrack_reproducibility.experiments.uc_models import safepickle
    ess = {str(x) for x in safepickle.load(S.file_of(L, GEARS_GENES))}
    g2g = safepickle.load(S.file_of(L, GEARS_GO))
    return {g for g in ess if g in g2g}


def lists(L):
    genes = _tsv(L.derived("perturb", "genes.tsv"))
    RT.write_list(L, dict(list_id="perturb__adamson__scgpt", piece="perturb", organism="homo_sapiens", unit=UNIT,
                          release_stated=None, target_release=SCGPT_RELEASE, target_kind="symbol",
                          target_name="scgpt_vocab_mirror"), [(g["symbol"], g["gene_id"]) for g in genes],
                  scgpt_tokens(L))
    idt = scgpt_id_table(L)
    with gzip.open(L.derived("lists", "perturb__adamson__scgpt") + ".idtable.tsv.gz", "wt") as fh:
        for i, t in sorted(idt.items()):
            fh.write(f"{i}\t{t}\n")
    sym = {g["symbol"]: g["gene_id"] for g in genes}
    targets = sorted({t for c in _tsv(L.derived("perturb", "conditions.tsv")) for t in c["targets"].split()})
    gg = gears_genes(L)
    d = N.date_list(L, "homo_sapiens", [x for x in gg if not RT.is_clone(x)], "symbol")
    RT.write_list(L, dict(list_id="perturb__adamson__gears", piece="perturb", organism="homo_sapiens", unit=UNIT,
                          release_stated=None, target_release=N.dated_release(d), target_kind="symbol",
                          target_name="gears_pert_genes"), [(t, sym.get(t, "")) for t in targets], gg)


def score(L, label):
    from idtrack_reproducibility.experiments.uc_models import portal as PO
    genes = _tsv(L.derived("perturb", "genes.tsv"))
    conds = _tsv(L.derived("perturb", "conditions.tsv"))
    de = _tsv(L.derived("perturb", "de20.tsv"))
    lid = "perturb__adamson__scgpt"
    meta, lines, targets = RT.read_list(L, lid)
    idt = scgpt_id_table(L)
    tset = set(targets)
    R = PO.read_routes(L, lid)
    I = _idtrack(L, lid, label, meta, targets)
    routes = ["exact", "updater", "release_dated", "release_union", "release_latest", "release_off",
              "two_line"] + sorted({k[1] for k in I})
    tok = {}
    for i in range(len(lines)):
        for r in routes:
            tok[(i, r)] = R.get((i, r), "") if not r.startswith("idtrack") else I.get((i, r), "")
    expr = [float(g["expression"]) for g in genes]
    total = sum(expr)
    truth = [idt.get(g["gene_id"]) if idt.get(g["gene_id"]) in tset else None for g in genes]
    rows = []
    for i, g in enumerate(genes):
        rows.append(dict(line=i, gene_id=g["gene_id"], symbol=g["symbol"], expression=g["expression"],
                         truth=truth[i] or "", **{r: tok[(i, r)] for r in routes}))
    PO._write(L.derived("tables", label, "perturb_genes.tsv.gz"), rows)
    line_of_symbol = {g["symbol"]: i for i, g in enumerate(genes)}
    line_of_id = {g["gene_id"]: i for i, g in enumerate(genes)}
    targets_all = sorted({t for c in conds for t in c["targets"].split()})
    cells_of = {}
    for c in conds:
        for t in c["targets"].split():
            cells_of[t] = cells_of.get(t, 0) + int(c["cells"])
    perturbed = sum(int(c["cells"]) for c in conds if c["targets"])
    exact_lost = [i for i in range(len(genes)) if not tok[(i, "exact")]]
    half = meta["fold"]
    out = []
    for r in routes:
        fed = [i for i in range(len(genes)) if tok[(i, r)] and len(tok[(i, r)].split()) == 1]
        fedset = set(fed)
        restored = [i for i in exact_lost if i in fedset]
        right = sum(1 for i in restored if truth[i] and tok[(i, r)] == truth[i])
        wrong = sum(1 for i in restored if truth[i] and tok[(i, r)] != truth[i])
        harm = sum(1 for i in fed if tok[(i, "exact")] and truth[i] and tok[(i, r)] != truth[i]
                   and tok[(i, "exact")] == truth[i])
        tfed = [t for t in targets_all if t in line_of_symbol and line_of_symbol[t] in fedset]
        pairs = [d for d in de if d["gene_id"] in line_of_id]
        pfed = sum(1 for d in pairs if line_of_id[d["gene_id"]] in fedset)
        out.append(dict(route=r, fold=half, genes=len(genes), fed=len(fed),
                        expression_share=round(sum(expr[i] for i in fed) / total, 5),
                        exact_lost=len(exact_lost), restored=len(restored),
                        restored_expression_share=round(sum(expr[i] for i in restored) / total, 5),
                        restored_right=right, restored_wrong=wrong, restored_unjudged=len(restored) - right - wrong,
                        harm_exact_right_now_wrong=harm, wrong_all=sum(1 for i in fed if truth[i] and tok[(i, r)] != truth[i]),
                        targets=len(targets_all), targets_fed=len(tfed),
                        perturbed_cells=perturbed,
                        perturbed_cells_target_fed=sum(cells_of[t] for t in tfed),
                        scored_pairs=len(pairs), scored_pairs_fed=pfed,
                        conditions_with_a_padded_pair=len({d["condition"] for d in pairs
                                                           if line_of_id[d["gene_id"]] not in fedset})))
    PO.write_halves(L.derived("tables", label, "perturb_routes.tsv"), out, lambda x: RT.sealed(x["route"]))
    # the targets in scGPT's vocabulary and in GEARS's perturbable genes
    gl = "perturb__adamson__gears"
    gmeta, glines, gtargets = RT.read_list(L, gl)
    if gmeta["fold"] != half:
        raise SystemExit(f"{gl} and {lid} are lists of one screen ({UNIT}) and must lie in one half")
    GR = PO.read_routes(L, gl)
    GI = _idtrack(L, gl, label, gmeta, gtargets)
    groutes = ["exact", "updater", "release_dated", "two_line"] + sorted({k[1] for k in GI})
    trows = []
    for j, (t, g) in enumerate(glines):
        i = line_of_symbol.get(t)
        row = dict(target=t, fold=half, gene_id=g, cells=cells_of.get(t, 0),
                   scgpt_truth=truth[i] if i is not None else "")
        for r in routes:
            row[f"scgpt_{r}"] = tok[(i, r)] if i is not None else ""
        for r in groutes:
            row[f"gears_{r}"] = GR.get((j, r), "") if not r.startswith("idtrack") else GI.get((j, r), "")
        trows.append(row)
    shut = {f"scgpt_{r}" for r in routes if RT.sealed(r)} | {f"gears_{r}" for r in groutes if RT.sealed(r)}
    PO.write_halves(L.derived("tables", label, "perturb_targets.tsv"), trows, lambda x: True, blank=lambda c: c in shut)


def _idtrack(L, lid, label, meta, targets):
    """{(line, 'idtrack_<links>:<mode>'): token} from IDTrack's answers (symbol and id questions)."""
    p = L.derived("answers", label, f"{lid}.tsv.gz")
    if not os.path.exists(p):
        return {}
    T = RT.Tokens(L, meta, targets)
    out = {}
    with gzip.open(p, "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out[(int(r["line"]), f"{r['route']}:{r['mode']}")] = " ".join(T(r["ids"].split()))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("what", choices=["prepare", "lists", "score"])
    LY.add_arguments(ap)
    ap.add_argument("--label", help="IDTrack's version label of the answers read (score only)")
    a = ap.parse_args(argv)
    if a.what == "score" and not a.label:
        ap.error("score reads IDTrack's answers: --label is required")
    L = LY.from_args(a)
    {"prepare": prepare, "lists": lists}.get(a.what, lambda L: score(L, a.label))(L)


if __name__ == "__main__":
    main()
