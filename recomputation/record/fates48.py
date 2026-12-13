"""Fates of human gene ids of release 48 (primary assembly) recomputed: `same` (listed at the target), and the gene
tier by this script's own walk (recordwalk.py's rule, last listing from the GTF gene tables); the rest from the stored
per-id fates for comparison.

Usage: python fates48.py

Reads, in the data root: truth/homo_sapiens/gtf/genes_<release>.tsv.gz (every release),
truth/homo_sapiens/core/homo_sapiens_core_116_*.{stable_id_event,mapping_session}.txt.gz,
experiments/record/homo_sapiens/fates_ids.tsv.gz.
Prints the cohort's sizes and the stored fates crossed with this walk's (no file written).
"""
import glob, re
from collections import defaultdict
import pandas as pd

from common import DATA

ROOT = str(DATA)
T = f"{ROOT}/truth/homo_sapiens"
rels = sorted(int(re.search(r"genes_(\d+)", p).group(1)) for p in glob.glob(f"{T}/gtf/genes_*.tsv.gz"))
last = {}
listed = {}
for r in rels:
    g = pd.read_csv(f"{T}/gtf/genes_{r}.tsv.gz", sep="\t", usecols=["gene_id", "region"], dtype=str)
    listed[r] = g
    for x in g.gene_id:
        last[x] = r
g48 = listed[48]
print("release 48 genes", len(g48), g48.region.value_counts().to_dict())
at116 = set(listed[116].gene_id)
core = glob.glob(f"{T}/core/homo_sapiens_core_116_*.stable_id_event.txt.gz")[0]
ev = pd.read_csv(core, sep="\t", header=None, dtype=str, names=["old", "ov", "new", "nv", "session", "type", "score"])
se = pd.read_csv(core.replace("stable_id_event", "mapping_session"), sep="\t", header=None, dtype=str,
                 names=["session", "a", "b", "old_rel", "new_rel", "c", "d", "e"])
se["nr"] = pd.to_numeric(se.new_rel, errors="coerce")
ev = ev[(ev.type == "gene") & (ev.old != "\\N") & (ev.new != "\\N") & (ev.old != ev.new)].merge(se[["session", "nr"]], on="session")
succ = defaultdict(list)
for r in ev.itertuples(index=False):
    succ[r.old].append((r.new, r.nr))
def reach(g, after, seen):
    out = set()
    for y, nr in succ.get(g, ()):
        if nr != nr or nr <= after:
            continue
        if y in at116:
            out.add(y)
        elif y not in seen:
            seen.add(y); out |= reach(y, max(nr - 1, last.get(y, nr - 1)), seen)
    return out
f = pd.read_csv(f"{ROOT}/experiments/record/homo_sapiens/fates_ids.tsv.gz", sep="\t", dtype=str, keep_default_na=False,
                usecols=["release", "gene_id", "region", "fate", "tier"])
f = f[(f.release == "48") & (f.region == "primary")]
print("stored cohort 48 primary", len(f))
p = g48[g48.gene_id.isin(set(f.gene_id))]
same = p.gene_id.isin(at116)
mine = {}
for x in p.gene_id:
    mine[x] = "same" if x in at116 else ("gene" if reach(x, last[x], {x}) else "not_gene")
f["mine"] = f.gene_id.map(mine)
print(pd.crosstab(f.fate, f.mine))
