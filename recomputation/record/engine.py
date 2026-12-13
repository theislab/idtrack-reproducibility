"""engine.* keys judged by sequence: IDTrack's reliability answers (human, retired ids) against the sequence
instrument's named gene at the target, per half by the lineage; expected share right (1/k when the truth's gene is
among k genes), lineage bootstrap of this script's own (2,000, seed 11), and exact counts.

Usage: python engine.py

Reads out/lines_homo_sapiens.tsv.gz (seqlines.py) in the output folder; in the data root:
experiments/reliability/0.2.0/answers/homo_sapiens.tsv.gz; in this repository: src/idtrack_reproducibility/experiments/seen.tsv.
Prints one line per deciding evidence, relation and half (no file written).
"""
import numpy as np
import pandas as pd

from common import DATA, REPO, out_folder

OUT = out_folder("record") / "out"
REL = f"{DATA}/experiments/reliability/0.2.0"
seen = pd.read_csv(f"{REPO}/src/idtrack_reproducibility/experiments/seen.tsv", sep="\t", dtype=str)
SEEN = set(seen[seen.experiment == "sequence"].unit)
rng = np.random.default_rng(11)

a = pd.read_csv(f"{REL}/answers/homo_sapiens.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
a = a[a.set == "retired"]
l = pd.read_csv(f"{OUT}/lines_homo_sapiens.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
l = l[l.region_scored == "primary"][["gene_id", "release", "lineage", "half", "cls", "named", "one_gene"]].rename(columns={"release": "read"})
m = a.merge(l, on=["gene_id", "read"], how="left")
print("answers", len(a), "without a sequence line", m.lineage.isna().sum())
m = m[m.one_gene == "1"]


def score(r):
    genes = [g for g in r.genes.split(";") if g]
    return (1.0 / len(genes)) if r.named in genes else 0.0


m["score"] = m.apply(score, axis=1)
m["exact"] = (m.genes == m.named).astype(int)
for dec in ("content", "tie", "shared_identifier"):
    for rel in ("same", "chain", "none"):
        x = m[(m.decided_by == dec) & (m.relation == rel)]
        for hname, h in (("sealed", x[(x.half == "sealed") & ~x.lineage.isin(SEEN)]),
                         ("both", x[(x.half == "open") | ((x.half == "sealed") & ~x.lineage.isin(SEEN))])):
            if len(h) == 0:
                continue
            u, inv = np.unique(h.lineage.values, return_inverse=True)
            K = np.bincount(inv, weights=h.score.values)
            N = np.bincount(inv)
            w = rng.multinomial(len(u), np.full(len(u), 1 / len(u)), size=2000)
            sh = (w @ K) / (w @ N)
            print(dec, rel, hname, "judged", len(h), "units", len(u), "share", round(K.sum() / N.sum(), 4),
                  "lineage CI", round(np.percentile(sh, 2.5), 4), round(np.percentile(sh, 97.5), 4),
                  "right_exact", int(h.exact.sum()))
