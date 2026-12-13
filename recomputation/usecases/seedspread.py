"""The spread of the bootstrap interval's ends across 20 seeds (0 to 19, 1,000 paper draws each) for the GWAS shares
of the committee, IDTrack dated and the recipe on the sealed half's changed units: the tolerance by which a stated
interval is compared with the recomputed one (build_recomputed.py).

Usage: python seedspread.py
Reads: out/gwas_units.tsv.gz in the group's output folder (written by gwas.py).
Writes: one line per route on standard output (the range of the lower ends and of the upper ends).
"""
import numpy as np, pandas as pd, sys

from common import out_folder

OUT = str(out_folder("usecases") / "out")
df = pd.read_csv(f"{OUT}/gwas_units.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
ch = df[(df.held_out == "1") & (~df.pmid.isin({"15761122", "16252231"})) & (df.changed == "1")]
R = {"on", "nearest", "near"}
papers, idx = np.unique(ch.pmid.to_numpy(), return_inverse=True)
n = np.bincount(idx).astype(float)
for r in ("committee", "idtrack_date", "composite"):
    k = np.bincount(idx, weights=ch[r].isin(R).astype(float))
    los, his = [], []
    for seed in range(20):
        rng = np.random.default_rng(seed)
        d = [k[j].sum() / n[j].sum() for j in (rng.integers(0, len(papers), len(papers)) for _ in range(1000))]
        lo, hi = np.percentile(d, [2.5, 97.5]); los.append(lo); his.append(hi)
    print(r, "lo range %.4f-%.4f hi range %.4f-%.4f" % (min(los), max(los), min(his), max(his)))
