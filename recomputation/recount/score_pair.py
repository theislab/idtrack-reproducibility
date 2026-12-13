"""Independent scoring of the recount experiment from the truth tables of truth_from_molecules.py and the stored
route answers, written from docs/experiments/recount.md ("Classes", "The fold", "Routes", "Endpoints"); no code of the
benchmark is imported.

Usage: python score_pair.py <library> <assembly_a> <a> <assembly_b> <b> <mine dir> [seed]

Reads <mine>/<library>/<a>_<b>/long.tsv.gz, cells.tsv.gz and meta.json (truth_from_molecules.py); in the data root,
experiments/recount/genes/<assembly>/<release>.genes.parquet (both releases), the route answers
experiments/recount/routes/<organism>/<a>_<b>/*.tsv, and the vendor's analysis archive
experiments/recount/raw/vendor/*/<library>/<library>_analysis.tar.gz (its graph-cluster markers); in this repository,
src/idtrack_reproducibility/experiments/seen.tsv (the units of the sealed half left out as seen).

Writes <mine>/<library>/<a>_<b>/genes.tsv.gz (per gene: fold, region, class, cell fraction, each route's molecules
right and on another gene, and its verdict) and summary_seed<seed>.tsv (per part, half, route: shares, detected
verdicts, intervals by this script's bootstrap over genes, and the paired difference against release_aware_tiers).
"""
import glob
import hashlib
import io
import json
import os
import sys
import tarfile

import numpy as np
import pandas as pd

from common import DATA, REPO

ROOT = f"{DATA}/experiments/recount"
SEEN = f"{REPO}/src/idtrack_reproducibility/experiments/seen.tsv"
SALT = "idtrack-fold-2026-11-30:"
NO_GENE = {"several", "none", "unaligned"}
BOOT = 2000
CAREFUL = "release_aware_tiers"


def half_of(gene):
    return "sealed" if int(hashlib.sha256((SALT + gene).encode()).hexdigest()[:8], 16) % 2 else "open"


def seen_units():
    s = pd.read_csv(SEEN, sep="\t", dtype=str)
    return set(s.loc[s["experiment"] == "recount", "unit"])


def vendor_markers(lib, top=10):
    tars = glob.glob(f"{ROOT}/raw/vendor/*/{lib}/{lib}_analysis.tar.gz")
    if not tars:
        return {}
    with tarfile.open(tars[0]) as tf:
        names = sorted([m for m in tf.getnames() if m.endswith("graphclust/differential_expression.csv")],
                       key=lambda m: ("gex" not in m, m))
        if not names:
            return {}
        de = pd.read_csv(io.BytesIO(tf.extractfile(names[0]).read()))
    idc = [c for c in de.columns if c.lower() in ("feature id", "gene id")][0]
    out = {}
    for c in [c for c in de.columns if c.endswith("Log2 fold change")]:
        p = c.replace("Log2 fold change", "Adjusted p value")
        for g in de[de[p] < 0.05].sort_values(c, ascending=False).head(top)[idc]:
            out.setdefault(g.split(".")[0], []).append(c.split()[1])
    return out


def per_gene_truth(long, cells, meta, genes_a, genes_b):
    tot = long.groupby("a_gene")["molecules"].sum()
    single = long[~long["b"].isin(NO_GENE)].copy()
    single["share"] = single["molecules"] / single["a_gene"].map(tot)
    single = single.sort_values(["a_gene", "molecules", "b"], ascending=[True, False, True])
    top = single.groupby("a_gene").head(1).set_index("a_gene")
    g = pd.DataFrame({"molecules": tot})
    g["top_gene"] = top["b"].reindex(g.index).fillna("")
    g["top_share"] = top["share"].reindex(g.index).fillna(0.0)
    g["single_mol"] = single.groupby("a_gene")["molecules"].sum().reindex(g.index).fillna(0)
    nowhere = long[long["b"].isin({"none", "unaligned"})].groupby("a_gene")["molecules"].sum()
    g["nowhere_share"] = (nowhere.reindex(g.index).fillna(0) / g["molecules"])
    g["n_split"] = single[single["share"] >= 0.2].groupby("a_gene").size().reindex(g.index).fillna(0).astype(int)
    judged = g["molecules"] >= 20
    cls = np.where(~judged, "", np.where(g["top_share"] >= 0.8, "one_gene", np.where(
        g["nowhere_share"] >= 0.8, "nowhere", np.where(g["n_split"] >= 2, "split", "mixed"))))
    g["class"] = cls
    det = cells.set_index("a_gene")["cells_detected"]
    g["cell_fraction"] = det.reindex(g.index).fillna(0) / meta["cells_with_molecules"]
    ids_b = set(genes_b["gene_id"])
    g["kept_id_moved"] = (g["class"] == "one_gene") & g.index.isin(ids_b) & (g["top_gene"] != g.index)
    reg = genes_a.set_index("gene_id")["region"]
    g["region"] = reg.reindex(g.index).fillna("main")
    g["fold"] = [half_of(x) for x in g.index]
    return g


def read_answers(path):
    r = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    return {a: [x for x in s.split(";") if x] for a, s in zip(r["a_gene"], r["answers"])}


def score(long, g, answers):
    """Per gene: molecules right and on another gene, the count of answers, the verdict."""
    single = long[~long["b"].isin(NO_GENE)]
    n_ans = pd.Series({a: len(answers.get(a, [])) for a in g.index})
    one = {a: v[0] for a, v in answers.items() if len(v) == 1}
    hit = single[single["b"].to_numpy() == single["a_gene"].map(one).to_numpy()]
    right = hit.groupby("a_gene")["molecules"].sum().reindex(g.index).fillna(0)
    is_one = (n_ans == 1).to_numpy()
    r = np.where(is_one, right.to_numpy(), 0.0)
    an = np.where(is_one, g["single_mol"].to_numpy() - right.to_numpy(), 0.0)
    ans1 = pd.Series(g.index.map(lambda a: one.get(a, "")), index=g.index)
    verdict = np.where(g["top_gene"] == "", "no_gene_at_b",
                       np.where(~is_one, "lost", np.where(ans1 == g["top_gene"], "right", "misplaced")))
    return r, an, verdict


def oracle_answers(g):
    return {a: ([t] if t else []) for a, t in zip(g.index, g["top_gene"])}


def boot_sums(values, seed, n=BOOT, chunk=200):
    rng = np.random.default_rng(seed)
    m = len(values)
    out = np.empty((n, values.shape[1]))
    for s in range(0, n, chunk):
        c = min(chunk, n - s)
        idx = rng.integers(0, m, size=(c, m))
        w = np.zeros((c, m))
        for i in range(c):
            w[i] = np.bincount(idx[i], minlength=m)
        out[s:s + c] = w @ values
    return out


def pct(x):
    x = x[np.isfinite(x)]
    return (float(np.percentile(x, 2.5)), float(np.percentile(x, 97.5))) if len(x) else (np.nan, np.nan)


def summarize(G, routes, seed, label, extra_units=None):
    """G: per-gene frame with molecules, cell_fraction, right:<r>, another:<r>, verdict:<r>, fold, region, class,
    kept_id_moved, marker. Returns rows per part, half, route."""
    seen = seen_units()
    rows = []
    parts = {"main": G["region"] != "PAR", "par": G["region"] == "PAR",
             "kept_id_moved": G["kept_id_moved"].astype(bool)}
    if "marker" in G:
        parts["markers"] = G["marker"].astype(bool)
    for pt, sel in parts.items():
        X = G[sel]
        op = X[X["fold"] == "open"]
        se_all = X[X["fold"] == "sealed"]
        se = se_all[~se_all.index.isin(seen)]
        left = int(se_all.index.isin(seen).sum())
        for half, Y in (("open", op), ("sealed", se), ("both", pd.concat([op, se]))):
            cols = ["molecules"] + [f"right:{r}" for r in routes] + [f"another:{r}" for r in routes]
            V = Y[cols].to_numpy(dtype=float)
            cell = int(hashlib.sha256(f"{label}/{pt}/{half}".encode()).hexdigest()[:6], 16)
            B = boot_sums(V, [seed, cell]) if len(Y) else None
            k = len(routes)
            tot = V.sum(axis=0) if len(Y) else np.zeros(len(cols))
            det = Y[Y["cell_fraction"] >= 0.1]
            for j, r in enumerate(routes):
                row = dict(label=label, part=pt, fold=half, route=r, genes=len(Y), judged_units=len(Y),
                           left_out_seen=left, molecules=int(tot[0]), right=float(tot[1 + j]),
                           another=float(tot[1 + k + j]))
                row["right_share"] = tot[1 + j] / tot[0] if tot[0] else np.nan
                row["another_gene_share"] = tot[1 + k + j] / tot[0] if tot[0] else np.nan
                ci = routes.index("oracle")
                row["relabel_share"] = tot[1 + j] / tot[1 + ci] if tot[1 + ci] else np.nan
                if B is not None:
                    row["right_low"], row["right_high"] = pct(B[:, 1 + j] / B[:, 0])
                    row["another_low"], row["another_high"] = pct(B[:, 1 + k + j] / B[:, 0])
                    row["relabel_low"], row["relabel_high"] = pct(B[:, 1 + j] / B[:, 1 + ci])
                    if CAREFUL in routes:
                        c = routes.index(CAREFUL)
                        row["vs_careful"] = (tot[1 + j] - tot[1 + c]) / tot[0]
                        row["vs_careful_low"], row["vs_careful_high"] = pct((B[:, 1 + j] - B[:, 1 + c]) / B[:, 0])
                        row["vs_careful_another"] = (tot[1 + k + j] - tot[1 + k + c]) / tot[0]
                row["detected_genes"] = len(det)
                for v in ("right", "lost", "misplaced", "no_gene_at_b"):
                    row[f"detected_{v}"] = int((det[f"verdict:{r}"] == v).sum()) if len(det) else 0
                    row[f"verdict_{v}"] = int((Y[f"verdict:{r}"] == v).sum()) if len(Y) else 0
                rows.append(row)
    return rows


def main(lib, asm_a, a, asm_b, b, mine, seed=7):
    od = os.path.join(mine, lib, f"{a}_{b}")
    long = pd.read_csv(os.path.join(od, "long.tsv.gz"), sep="\t", dtype={"a_gene": str, "b": str})
    cells = pd.read_csv(os.path.join(od, "cells.tsv.gz"), sep="\t")
    meta = json.load(open(os.path.join(od, "meta.json")))
    org = "homo_sapiens" if asm_a.startswith("GRCh") else "mus_musculus"
    genes_a = pd.read_parquet(f"{ROOT}/genes/{asm_a}/{a}.genes.parquet", columns=["gene_id", "region"])
    genes_b = pd.read_parquet(f"{ROOT}/genes/{asm_b}/{b}.genes.parquet", columns=["gene_id"])
    g = per_gene_truth(long, cells, meta, genes_a, genes_b)
    rdir = f"{ROOT}/routes/{org}/{a}_{b}"
    routes = {"oracle": oracle_answers(g)}
    for p in sorted(glob.glob(f"{rdir}/*.tsv")):
        n = os.path.basename(p)[:-4]
        if n == "a_genes":
            continue
        routes[n] = read_answers(p)
    for n, ans in routes.items():
        r, an, v = score(long, g, ans)
        g[f"right:{n}"], g[f"another:{n}"], g[f"verdict:{n}"] = r, an, v
    mk = vendor_markers(lib)
    g["marker"] = g.index.isin(set(mk))
    g.index.name = "a_gene"
    g.to_csv(os.path.join(od, "genes.tsv.gz"), sep="\t")
    rows = summarize(g, list(routes), seed, f"{lib}/{a}_{b}")
    pd.DataFrame(rows).to_csv(os.path.join(od, f"summary_seed{seed}.tsv"), sep="\t", index=False)
    print(od, len(g), "genes;", len(mk), "markers")


if __name__ == "__main__":
    lib, asm_a, a, asm_b, b, mine = sys.argv[1:7]
    seed = int(sys.argv[7]) if len(sys.argv) > 7 else 7
    main(lib, asm_a, int(a), asm_b, int(b), mine, seed)
