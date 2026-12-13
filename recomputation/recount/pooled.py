"""Pooled shares over every human library (the per-gene tables of score_pair.py): a gene id is one unit, its molecules
summed over libraries; halves by the gene; this script's bootstrap over gene ids (2000 resamples) for every route's
right and another-gene shares and their paired difference against the careful route (release_aware_tiers).

Usage: python pooled.py <mine dir> <pair a_b> <seed> <library> [<library> ...]

Reads <mine>/<library>/<pair>/genes.tsv.gz for each library named (score_pair.py) and, in this repository,
src/idtrack_reproducibility/experiments/seen.tsv. Writes <mine>/pooled_<pair>_seed<seed>.tsv and prints the table.
"""
import hashlib
import sys

import numpy as np
import pandas as pd

from common import REPO

SEEN = f"{REPO}/src/idtrack_reproducibility/experiments/seen.tsv"
ROUTES = ["oracle", "exact_id", "release_aware_tiers", "idtrack_0.2.0", "idtrack_strict_0.2.0", "overlap",
          "exact_symbol"]


def pct(x):
    return float(np.percentile(x, 2.5)), float(np.percentile(x, 97.5))


def main(mine, pair, seed, libs):
    seen = set(pd.read_csv(SEEN, sep="\t", dtype=str).query("experiment == 'recount'")["unit"])
    cols = ["molecules"] + [f"right:{r}" for r in ROUTES] + [f"another:{r}" for r in ROUTES]
    parts = []
    for lib in libs:
        g = pd.read_csv(f"{mine}/{lib}/{pair}/genes.tsv.gz", sep="\t", usecols=["a_gene", "fold", "region"] + cols)
        parts.append(g)
    x = pd.concat(parts)
    x = x[x["region"] != "PAR"]
    fold = x.groupby("a_gene")["fold"].first()
    g = x.groupby("a_gene")[cols].sum()
    g["fold"] = fold
    out = []
    for half in ("open", "sealed", "both"):
        y = g[g["fold"] == "open"] if half == "open" else g[(g["fold"] == "sealed") & ~g.index.isin(seen)] \
            if half == "sealed" else g[(g["fold"] == "open") | ((g["fold"] == "sealed") & ~g.index.isin(seen))]
        V = y[cols].to_numpy(dtype=float)
        rng = np.random.default_rng([seed, int(hashlib.sha256(f"{pair}/{half}".encode()).hexdigest()[:6], 16)])
        n = len(V)
        B = np.empty((2000, V.shape[1]))
        for s in range(0, 2000, 100):
            idx = rng.integers(0, n, size=(100, n))
            w = np.zeros((100, n))
            for i in range(100):
                w[i] = np.bincount(idx[i], minlength=n)
            B[s:s + 100] = w @ V
        tot = V.sum(axis=0)
        k = len(ROUTES)
        c = ROUTES.index("release_aware_tiers")
        for j, r in enumerate(ROUTES):
            row = dict(pair=pair, half=half, route=r, genes=n, molecules=int(tot[0]), right_share=tot[1 + j] / tot[0],
                       another_share=tot[1 + k + j] / tot[0])
            row["right_low"], row["right_high"] = pct(B[:, 1 + j] / B[:, 0])
            row["another_low"], row["another_high"] = pct(B[:, 1 + k + j] / B[:, 0])
            row["vs_careful_right"] = (tot[1 + j] - tot[1 + c]) / tot[0]
            row["vs_careful_right_low"], row["vs_careful_right_high"] = pct((B[:, 1 + j] - B[:, 1 + c]) / B[:, 0])
            row["vs_careful_another"] = (tot[1 + k + j] - tot[1 + k + c]) / tot[0]
            row["vs_careful_another_low"], row["vs_careful_another_high"] = pct(
                (B[:, 1 + k + j] - B[:, 1 + k + c]) / B[:, 0])
            out.append(row)
    t = pd.DataFrame(out)
    t.to_csv(f"{mine}/pooled_{pair}_seed{seed}.tsv", sep="\t", index=False)
    pd.set_option("display.width", 300)
    print(t.to_string())


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4:])
