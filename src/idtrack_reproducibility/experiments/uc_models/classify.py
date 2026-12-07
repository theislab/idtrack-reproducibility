"""The classifier as released, with its majority voting, on every deposit under every route (U14, second part).

    python -m idtrack_reproducibility.experiments.uc_models.classify --label <v> \
        [--only <unit> ...] [--seeds 20]        # exp_uc_models.yml

For a deposit and a model, a route says which of the model's features each column of the deposit feeds (one token;
a tie or none feeds nothing; two columns that feed one feature are summed). Every route is given the same input:
the deposit's counts normalised to 10,000 per cell over all its columns and log1p-transformed, as the classifier asks,
the features a route feeds as columns and the rest of each cell's counts in one column no model holds (so that each
cell still sums to 10,000). The over-clustering of majority voting is the classifier's own (`Classifier.over_cluster`,
its default resolution) on the deposit as deposited (all columns, the deposit's names), computed once per deposit and
given to every route, so that routes differ only in the features they feed.

The random-removal control: from the reference route (`release_stated` where the deposit states its release, else
`release_dated`), as many fed features as the classifier's own exact matching feeds fewer are removed at random, for
each of `--seeds` seeds, and the deposit is classified again.

Writes `derived/labels/<unit>__<model>.tsv.gz`: per cell its name, its label in the deposit, and per route (and control
seed) the classifier's label of the cell (`<route>`) and after majority voting (`<route>|mv`); and
`derived/labels/<unit>__<model>.features.tsv`: per route, the features fed and the columns summed into one.
"""
import argparse
import csv
import gzip
import os

import numpy as np
import pandas as pd
import scipy.sparse as sp

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.uc_models import layout as LY
from idtrack_reproducibility.experiments.uc_models import routes as RT
from idtrack_reproducibility.experiments.uc_models import sources as S

ROUTES = ["exact", "updater", "release_stated", "release_dated", "release_union", "release_latest", "release_off",
          "two_line"]
ID_ROUTES = ["idtrack_recorded:given", "idtrack_inferred:given", "idtrack_inferred:undated", "idtrack_inferred:self",
             "idtrack_inferred:given_id"]
REST = "__rest_of_the_counts__"


def route_tokens(L, list_id, label):
    """{route: [token or '' per line]} of the non-IDTrack routes and of IDTrack's (every list asked)."""
    meta, lines, targets = RT.read_list(L, list_id)
    out = {r: [""] * len(lines) for r in ROUTES}
    with gzip.open(L.derived("routes", f"{list_id}.tsv.gz"), "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["route"] in out and r["status"] == "one":
                out[r["route"]][int(r["line"])] = r["token"]
    seen = set()  # the classifier's own rule: the deposit's names made unique, so a repeated name feeds once
    for i, t in enumerate(out["exact"]):
        if t in seen:
            out["exact"][i] = ""
        seen.add(t)
    out = {r: v for r, v in out.items() if any(v)}
    p = L.derived("answers", label, f"{list_id}.tsv.gz")
    if os.path.exists(p):
        T = RT.Tokens(L, meta, targets)
        for r in ID_ROUTES:
            out[r] = [""] * len(lines)
        with gzip.open(p, "rt") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                key = f"{r['route']}:{r['mode']}"
                if key in out:
                    t = T(r["ids"].split())
                    if len(t) == 1:
                        out[key][int(r["line"])] = t[0]
        out = {r: v for r, v in out.items() if any(v)}
    return meta, out


def route_matrix(X, total, tokens):
    """(log1p-normalised matrix of the fed features plus the rest column, the features, columns summed)."""
    toks = sorted({t for t in tokens if t})
    col = {t: k for k, t in enumerate(toks)}
    rows = [i for i, t in enumerate(tokens) if t]
    A = sp.csr_matrix((np.ones(len(rows)), (rows, [col[tokens[i]] for i in rows])), shape=(X.shape[1], len(toks)))
    F = (X @ A).toarray().astype(np.float64)
    rest = total - F.sum(axis=1)
    M = np.column_stack([F, rest]) / total[:, None] * 1e4
    summed = int(len(rows) - len(toks))
    return np.log1p(M).astype(np.float32), toks + [REST], summed


def classify(L, unit, model_name, label, seeds):
    import anndata as ad
    import celltypist
    import scanpy as sc
    sc.settings.n_jobs = len(os.sched_getaffinity(0))  # the processors this process may use, not the machine's
    from celltypist import models as CM
    from celltypist.classifier import Classifier
    lid = f"classify__{unit}__{model_name}"
    meta, toks = route_tokens(L, lid, label)
    X = sp.load_npz(L.derived("deposits", unit, "counts.npz")).astype(np.float64).tocsr()
    cells = pd.read_csv(L.derived("deposits", unit, "cells.tsv"), sep="\t", dtype=str, keep_default_na=False)
    genes = pd.read_csv(L.derived("deposits", unit, "genes.tsv"), sep="\t", dtype=str, keep_default_na=False)
    total = np.asarray(X.sum(axis=1)).ravel()
    keep = total > 0
    X, cells, total = X[keep], cells[keep].reset_index(drop=True), total[keep]
    reg = {S.model_name(r): r for r in S.registry(L)}
    model = CM.Model.load(S.file_of(L, reg[model_name]["url"]))
    # the over-clustering, once, on the deposit as deposited
    fx = sp.csr_matrix(X.multiply(1e4 / total[:, None]))
    fx.data = np.log1p(fx.data)
    full = ad.AnnData(X=fx.astype(np.float32))
    full.var_names = pd.Index(genes.symbol.where(genes.symbol != "", genes.gene_id)).astype(str)
    full.var_names_make_unique()
    oc = np.asarray(Classifier(filename=full, model=model).over_cluster()).astype(str)
    out = pd.DataFrame({"cell": cells.cell, "label": cells.label, "over_clustering": oc})
    frows = []

    def run(name, tokens):
        M, feats, summed = route_matrix(X, total, tokens)
        a = ad.AnnData(X=M)
        a.var_names = pd.Index(feats)
        res = celltypist.annotate(a, model=model, majority_voting=True, over_clustering=oc)
        pl = res.predicted_labels
        out[name] = pl["predicted_labels"].astype(str).to_numpy()
        out[name + "|mv"] = pl["majority_voting"].astype(str).to_numpy()
        frows.append(dict(route=name, fed=len(feats) - 1, columns_summed=summed))
        # printed: the features a sealed route (IDTrack's, or composed) feeds on a deposit held out are not
        shown = "(held out)" if RT.sealed(name) and FO.held_out(meta["fold"], meta["organism"]) else \
            len(feats) - 1
        print(unit, model_name, name, shown, flush=True)

    for r, t in toks.items():
        run(r, t)
    ref = "release_stated" if "release_stated" in toks else "release_dated"
    if ref in toks and "exact" in toks:
        fed_ref = sorted({x for x in toks[ref] if x})
        k = max(0, len(fed_ref) - len({x for x in toks["exact"] if x}))
        for s in range(seeds):
            rng = np.random.default_rng(20261130 + s)
            drop = set(rng.choice(fed_ref, size=min(k, len(fed_ref)), replace=False)) if k else set()
            run(f"control_{s}", [x if x not in drop else "" for x in toks[ref]])
    path = L.derived("labels", label, f"{unit}__{model_name}.tsv.gz")
    pd.DataFrame(frows).assign(reference=ref).to_csv(
        L.derived("labels", label, f"{unit}__{model_name}.features.tsv"), sep="\t", index=False)
    out.to_csv(path + ".tmp", sep="\t", index=False, compression="gzip")
    os.replace(path + ".tmp", path)  # written last and whole: a run stopped before has left no labels file


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    LY.add_arguments(ap, force=True)
    ap.add_argument("--label", required=True, help="IDTrack's version label of the answers read")
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--seeds", type=int, default=20)
    ap.add_argument("--model", default="Immune_All_Low")
    a = ap.parse_args(argv)
    L = LY.from_args(a)
    with open(L.derived("deposits", "index.tsv")) as fh:
        units = [r["unit"] for r in csv.DictReader(fh, delimiter="\t") if r["read"] == "read"]
    for u in units:
        if a.only and u not in a.only:
            continue
        if os.path.exists(L.derived("labels", a.label, f"{u}__{a.model}.tsv.gz")) and not a.force:
            print(u, "stored", flush=True)
            continue
        classify(L, u, a.model, a.label, a.seeds)


if __name__ == "__main__":
    main()
