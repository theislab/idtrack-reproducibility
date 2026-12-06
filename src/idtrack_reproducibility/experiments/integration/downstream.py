"""One downstream outcome with its control: the authors' labels of each held-out dataset predicted from the others,
by one fixed pipeline, in three feature spaces: the join by name, the harmonizer's, and the join by gene id (the
control that needs no tool) (design.toml, `[downstream]`; docs/experiments/integration.md, "The downstream
outcome").

Usage: python -m idtrack_reproducibility.experiments.integration.downstream --label <IDTrack's version> [--routes ...]

A route's feature space is the keys every dataset holds (an atlas builder's intersection); a dataset's rows that share
a key are summed (the harmonizer's `merge="sum"`). For each held-out dataset and seed: `train_cells` labelled cells of
each other dataset (seeded) and every cell of the held-out one; counts normalised to 10,000 per cell, log1p;
`n_hvg` variable genes (scanpy, flavor `seurat`, batch_key the dataset) chosen on the training cells; scaled (max
10); `n_pcs` principal components (arpack, the seed); Harmony over the dataset (harmonypy, the seed); a k-nearest-
neighbour classifier (`k`) from the training cells' classes to the held-out cells. The classes are classes.tsv's (the
first pattern that matches an author's label; `other` is never trained on or scored). Score: the share of the
held-out cells whose class is not `other` and is among the training cells' classes that are predicted their class.
Endpoint: per held-out dataset (mean over seeds), the harmonizer's score minus the name join's, and the control, the
id join's minus the name join's; the mean over held-out datasets with a 95 % interval by a bootstrap over them.

Writes `<experiments>/integration/scored_<label>/downstream.tsv` (route, held-out, seed, cells scored, right, score,
features, variable genes, training classes; by route, held-out dataset and seed), `downstream_summary.json`, and
`downstream_runs.tsv`, the runs as they end with each run's seconds (a cost of the step, published nowhere). Runs in
the environment `exp_integration`. `downstream_runs.tsv` is the log a rerun continues: a run's row is appended whole,
with its line end, and a rerun skips the runs it holds; a last line without its line end (a run stopped while writing
it) is dropped, with a message, by writing the log again under a temporary name, and its run is made again (seeded, so
the same). `--force` starts the log again, every run made anew (the step declares it: the spine adds it where the
step's outputs are not those of its present code, arguments and inputs, so that no run of earlier code or answers is
kept).
"""
import argparse
import collections
import csv
import gzip
import hashlib
import json
import os
import random
import re
import statistics
import time

from idtrack_reproducibility import rawfile
from idtrack_reproducibility.experiments.integration import layout as L

ROUTES = ("name", "idtrack", "id")


def resume_log(path, cols, log=print):
    """The runs the log `path` holds ({(route, held_out, seed)}), the log made whole first: a new log is its header; a
    last line without its line end is dropped, the log written again under a temporary name (`rawfile`)."""
    head = ("\t".join(cols) + "\n").encode()
    data = open(path, "rb").read() if os.path.exists(path) else b""
    whole = data[:data.rfind(b"\n") + 1] or head
    if not whole.startswith(head):
        raise SystemExit(f"{path}: its header is not {cols}: a log of other columns (remove it to start again)")
    if whole != data:
        if data:
            log(f"{path}: a last line without its line end dropped ({len(data) - len(whole)} bytes): a run stopped "
                "while writing it; its run is made again")
        rawfile.write_new(path, whole, derived=True)
    with open(path) as fh:
        return {(r["route"], r["held_out"], r["seed"]) for r in csv.DictReader(fh, delimiter="\t")}


def classes():
    with open(L.CLASSES) as fh:
        return [(r["class"], re.compile(r["pattern"])) for r in csv.DictReader(fh, delimiter="\t")]


def class_of(label, pats):
    for c, rx in pats:
        if rx.search(label):
            return c
    return "other"


def keys_of(acc, route, label):
    if route == "idtrack":
        with gzip.open(L.derived("answers", f"idtrack_{label}", f"{acc}.tsv.gz"), "rt") as fh:
            return [r["gene"] if r["status"] in ("converted", "converted_no_final_id") and r["gene"] else "-"
                    for r in csv.DictReader(fh, delimiter="\t")]
    with gzip.open(L.derived("rows", f"{acc}.tsv.gz"), "rt") as fh:
        return [r[route] if r[route] not in ("several", "") else "-" for r in csv.DictReader(fh, delimiter="\t")]


def space(accs, route, label):
    """{acc: cells x features CSR} on the route's shared keys, and the keys."""
    import numpy as np
    import scipy.sparse as sp
    keys = {a: keys_of(a, route, label) for a in accs}
    shared = sorted(set.intersection(*({k for k in ks if k != "-"} for ks in keys.values())))
    col = {k: j for j, k in enumerate(shared)}
    out = {}
    for a in accs:
        x = sp.load_npz(L.derived("datasets", a, "counts.npz")).tocsr()
        pairs = [(i, col[k]) for i, k in enumerate(keys[a]) if k in col]
        agg = sp.csr_matrix((np.ones(len(pairs), dtype=np.float32), ([i for i, _ in pairs], [j for _, j in pairs])),
                            shape=(x.shape[1], len(shared)))
        out[a] = sp.csr_matrix(x @ agg)
    return out, shared


def seeded(n, k, seed, *parts):
    import numpy as np
    if n <= k:
        return np.arange(n)
    rng = np.random.default_rng(int(hashlib.sha256(":".join(map(str, (seed,) + parts)).encode()).hexdigest()[:12], 16))
    return np.sort(rng.choice(n, size=k, replace=False))


def one_run(mats, cls, held, seed, dd):
    import anndata as ad
    import harmonypy
    import numpy as np
    import pandas as pd
    import scanpy as sc
    import scipy.sparse as sp
    from sklearn.neighbors import KNeighborsClassifier
    parts, ds, ys = [], [], []
    for a, x in mats.items():
        lab = np.array(cls[a])
        if a == held:
            idx = np.arange(x.shape[0])
        else:
            ok = np.flatnonzero(lab != "other")
            idx = ok[seeded(len(ok), dd["train_cells"], seed, a)]
        parts.append(x[idx])
        ds += [a] * len(idx)
        ys += list(lab[idx])
    adata = ad.AnnData(X=sp.vstack(parts).tocsr(), obs=pd.DataFrame({"dataset": ds, "y": ys},
                                                                     index=[str(i) for i in range(len(ds))]))
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    train = (adata.obs["dataset"] != held).to_numpy()
    tr = adata[train].copy()
    sc.pp.highly_variable_genes(tr, flavor="seurat", n_top_genes=dd["n_hvg"], batch_key="dataset")
    genes = tr.var_names[tr.var["highly_variable"]]
    adata = adata[:, genes].copy()
    sc.pp.scale(adata, max_value=10)
    sc.pp.pca(adata, n_comps=dd["n_pcs"], svd_solver="arpack", random_state=seed)
    ho = harmonypy.run_harmony(adata.obsm["X_pca"], adata.obs, ["dataset"], random_state=seed, verbose=False)
    z = np.asarray(ho.Z_corr).T
    y = adata.obs["y"].to_numpy()
    knn = KNeighborsClassifier(n_neighbors=dd["k"])
    fit = train & (y != "other")
    knn.fit(z[fit], y[fit])
    test = (~train) & (y != "other") & np.isin(y, np.unique(y[fit]))
    pred = knn.predict(z[test]) if test.any() else np.array([])
    right = int((pred == y[test]).sum())
    return dict(scored=int(test.sum()), right=right, score=round(right / test.sum(), 6) if test.any() else None,
                variable=len(genes), classes_train=len(np.unique(y[fit])))


def boot(values, b, seed):
    rng = random.Random(seed)
    v = list(values)
    if not v:
        return dict(mean=None, lo=None, hi=None, n=0)
    ms = sorted(statistics.fmean(rng.choice(v) for _ in v) for _ in range(b))
    return dict(mean=round(statistics.fmean(v), 4), lo=round(ms[int(0.025 * b)], 4), hi=round(ms[int(0.975 * b) - 1], 4),
                n=len(v))


def write_published(rows, path, cols, accs):
    """The runs without their seconds, in the order of the routes (`ROUTES`), the held-out datasets (`accs`) and the
    seeds, whatever order they ended in."""
    def rank(r):
        return (ROUTES.index(r["route"]) if r["route"] in ROUTES else len(ROUTES), r["route"],
                accs.index(r["held_out"]) if r["held_out"] in accs else len(accs), r["held_out"], int(r["seed"]))

    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in sorted(rows, key=rank):
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--label", required=True)
    ap.add_argument("--routes", default=",".join(ROUTES))
    ap.add_argument("--force", action="store_true", help="start the log of runs again: every run made anew")
    a = ap.parse_args(argv)
    design = L.design()
    dd = dict(design["downstream"], n_hvg=design["markers"]["n_hvg"])
    with open(L.derived("datasets", "datasets.tsv")) as fh:
        accs = [m["series"] for m in csv.DictReader(fh, delimiter="\t")]
    pats = classes()
    cls = {}
    for acc in accs:
        with open(L.derived("datasets", acc, "cells.tsv")) as fh:
            cls[acc] = [class_of(r["label"], pats) for r in csv.DictReader(fh, delimiter="\t")]
    out_dir = os.path.join(L.root(), f"scored_{a.label}")
    os.makedirs(out_dir, exist_ok=True)
    part = os.path.join(out_dir, "downstream_runs.tsv")
    cols = ["route", "held_out", "seed", "scored", "right", "score", "features", "variable", "classes_train", "seconds"]
    if a.force and os.path.exists(part):
        os.remove(part)
    done = resume_log(part, cols)
    for route in a.routes.split(","):
        mats, shared = space(accs, route, a.label)
        for held in accs:
            for seed in dd["seeds"]:
                if (route, held, str(seed)) in done:
                    continue
                t0 = time.time()
                r = one_run(mats, cls, held, seed, dd)
                r.update(route=route, held_out=held, seed=seed, features=len(shared), seconds=round(time.time() - t0, 1))
                with open(part, "a") as fh:
                    fh.write("\t".join(str(r[c]) for c in cols) + "\n")
                print(json.dumps(r), flush=True)
    with open(part) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    write_published(rows, os.path.join(out_dir, "downstream.tsv"), cols[:-1], accs)
    by = collections.defaultdict(dict)
    for r in rows:
        if r["score"] not in ("", "None"):
            by[(r["route"], r["held_out"])][r["seed"]] = float(r["score"])
    per = collections.defaultdict(dict)
    for (route, held), s in by.items():
        per[route][held] = statistics.fmean(s.values())
    summary = dict(label=a.label, classes=dict(collections.Counter(c for v in cls.values() for c in v)),
                   scores={rt: boot(per[rt].values(), dd["bootstrap"], design["choice"]["seed"]) for rt in per})
    for x, y, name in (("idtrack", "name", "harmonizer_minus_name"), ("id", "name", "id_minus_name"),
                       ("idtrack", "id", "harmonizer_minus_id")):
        common = sorted(set(per.get(x, {})) & set(per.get(y, {})))
        diffs = [per[x][h] - per[y][h] for h in common]
        summary[name] = dict(boot(diffs, dd["bootstrap"], design["choice"]["seed"]),
                             per_held_out={h: round(per[x][h] - per[y][h], 4) for h in common},
                             seed_spread={h: round(max(by[(x, h)].values()) - min(by[(x, h)].values()), 4) for h in common})
    with open(os.path.join(out_dir, "downstream_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=1)
    print(json.dumps({k: v for k, v in summary.items() if k != "classes"}, indent=1))


if __name__ == "__main__":
    main()
