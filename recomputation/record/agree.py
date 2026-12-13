"""record.stricter_row from the per-line agreement file: human, every release to the target, sealed lineages (hash
recomputed) minus seen, minus the stricter row's left-out lineages; recorded_vs_record == agree; lineage bootstrap of
this script's own (2,000, seed 3).

Usage: python agree.py

Reads, in the data root: experiments/record/homo_sapiens/{agree_0.2.0_lines.tsv.gz, agree_0.2.0_strict_sealed.tsv};
in this repository: src/idtrack_reproducibility/experiments/seen.tsv.
Prints the counts, the share and its interval (no file written).
"""
import hashlib
import numpy as np
import pandas as pd

from common import DATA, REPO

R = f"{DATA}/experiments/record/homo_sapiens"
seen = pd.read_csv(f"{REPO}/src/idtrack_reproducibility/experiments/seen.tsv", sep="\t", dtype=str)
SEEN = set(seen[seen.experiment == "record"].unit)
st = pd.read_csv(f"{R}/agree_0.2.0_strict_sealed.tsv", sep="\t", dtype=str)
STRICT = set(st.unit)
d = pd.read_csv(f"{R}/agree_0.2.0_lines.tsv.gz", sep="\t", dtype=str, keep_default_na=False,
                usecols=["release", "gene_id", "unit", "fold", "recorded_vs_record"])
units = d.unit.unique()
half = {u: ("sealed" if int(hashlib.sha256(f"idtrack-fold-2026-11-30:{u}".encode()).hexdigest()[:8], 16) % 2 else "open") for u in units}
d["half"] = d.unit.map(half)
print("fold mismatches", (d.half != d.fold).sum(), "seen record units", len(SEEN), "strict list", len(STRICT))
x = d[(d.half == "sealed") & ~d.unit.isin(SEEN) & ~d.unit.isin(STRICT) & (d.recorded_vs_record != "")]
print(x.recorded_vs_record.value_counts().to_dict())
k = (x.recorded_vs_record == "agree").astype(float).values
u, inv = np.unique(x.unit.values, return_inverse=True)
K = np.bincount(inv, weights=k); N = np.bincount(inv)
rng = np.random.default_rng(3); w = rng.multinomial(len(u), np.full(len(u), 1 / len(u)), size=2000)
sh = (w @ K) / (w @ N)
print("strict agree", int(k.sum()), "of", len(x), "units", len(u), round(k.mean(), 6), np.percentile(sh, [2.5, 97.5]).round(6))
y = d[(d.half == "sealed") & ~d.unit.isin(SEEN) & (d.recorded_vs_record != "")]
print("sealed agree", int((y.recorded_vs_record == "agree").sum()), "of", len(y), round((y.recorded_vs_record == "agree").mean(), 6))
z = d[(d.half == "open") & (d.recorded_vs_record != "")]
print("open agree", int((z.recorded_vs_record == "agree").sum()), "of", len(z), round((z.recorded_vs_record == "agree").mean(), 6))
