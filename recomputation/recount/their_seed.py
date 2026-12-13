"""Replay the repository's resampling scheme (as docs/experiments/recount.md and intervals.py describe it: 2000
resamples in chunks of 250, seed [20261130, first 8 hex of sha256 of the cell's name]) on this recomputation's own
per-gene pooled table, to tell a seed effect from a data difference in the pooled interval of IDTrack against the
record through its tiers (sealed half, part main, every human library pooled by gene id).

Usage: python their_seed.py <mine dir> <pair a_b> <a> <b> <across>
(the steps run it as `mine 75_116 75 116 True`, the cell all_homo_sapiens/exon50/75/116/True/main/sealed)

Reads <mine>/<library>/<pair>/genes.tsv.gz of the nine human libraries (score_pair.py) and, in this repository,
src/idtrack_reproducibility/experiments/seen.tsv. Writes nothing: prints the cell's name, its number of genes and the
2.5 and 97.5 percentiles of the paired margin and of IDTrack's right share.
"""
import hashlib, sys
import numpy as np, pandas as pd
from common import REPO
mine, pair, a, b, across = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5]
SEEN = f"{REPO}/src/idtrack_reproducibility/experiments/seen.tsv"
libs = ["pbmc_1k_v3", "500_PBMC_3p_LT_Chromium_X", "pbmc3k", "human_brain_3k", "pbmc_10k_v3",
        "10k_PBMC_3p_nextgem_Chromium_X", "5k_pbmc_v3", "pbmc_10k_protein_v3", "5k_pbmc_protein_v3_nextgem"]
seen = set(pd.read_csv(SEEN, sep="\t", dtype=str).query("experiment == 'recount'")["unit"])
cols = ["molecules", "right:idtrack_0.2.0", "right:release_aware_tiers"]
x = pd.concat([pd.read_csv(f"{mine}/{l}/{pair}/genes.tsv.gz", sep="\t", usecols=["a_gene", "fold", "region"] + cols) for l in libs])
x = x[x.region != "PAR"]
x = x[(x.fold == "sealed") & ~x.a_gene.isin(seen)]
g = x.groupby("a_gene", sort=True)[cols].sum()
V = g.to_numpy(dtype=float)
name = "/".join(["all_homo_sapiens", "exon50", a, b, across, "main", "sealed"])
rng = np.random.default_rng([20261130, int(hashlib.sha256(name.encode()).hexdigest()[:8], 16)])
n = len(V); out = np.empty((2000, 3))
for s in range(0, 2000, 250):
    c = min(250, 2000 - s)
    idx = rng.integers(0, n, size=(c, n))
    w = np.bincount((idx + n * np.arange(c)[:, None]).ravel(), minlength=c * n).reshape(c, n)
    out[s:s + c] = w @ V
d = (out[:, 1] - out[:, 2]) / out[:, 0]
r = out[:, 1] / out[:, 0]
print(name, n, "margin", np.percentile(d, [2.5, 97.5]), "idtrack share", np.percentile(r, [2.5, 97.5]))
