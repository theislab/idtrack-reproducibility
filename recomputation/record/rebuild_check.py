"""Rebuild's last ten human steps: retired primary ids per step (listed at R-1, not at R), those with a gene event of
the step's session to an id listed at R (recorded successions), and whether a recorded successor overlaps the old gene
on its strand (coordinates of the two GTF gene tables; one assembly).

Usage: python rebuild_check.py

Reads, in the data root: truth/homo_sapiens/gtf/genes_<release>.tsv.gz (106 to 116),
truth/homo_sapiens/core/homo_sapiens_core_116_*.{stable_id_event,mapping_session}.txt.gz.
Prints one line per step and the sums (no file written).
"""
import glob
import pandas as pd

from common import DATA

ROOT = str(DATA)
T = f"{ROOT}/truth/homo_sapiens"
core = glob.glob(f"{T}/core/homo_sapiens_core_116_*.stable_id_event.txt.gz")[0]
ev = pd.read_csv(core, sep="\t", header=None, dtype=str, names=["old", "ov", "new", "nv", "session", "type", "score"])
se = pd.read_csv(core.replace("stable_id_event", "mapping_session"), sep="\t", header=None, dtype=str,
                 names=["session", "a", "b", "old_rel", "new_rel", "c", "d", "e"])
ev = ev[(ev.type == "gene") & (ev.old != "\\N") & (ev.new != "\\N") & (ev.old != ev.new)]
g = lambda r: pd.read_csv(f"{T}/gtf/genes_{r}.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
tot = [0, 0, 0]
for R in range(107, 117):
    a, b = g(R - 1), g(R)
    sess = se[(se.new_rel == str(R))].session.tolist()
    ap = a[a.region == "primary"]
    ret = ap[~ap.gene_id.isin(set(b.gene_id))]
    e = ev[ev.session.isin(sess) & ev.old.isin(set(ret.gene_id)) & ev.new.isin(set(b.gene_id))]
    t1 = set(e.old)
    bb = b.set_index("gene_id")
    aa = ret.set_index("gene_id")
    ov = 0
    for x, z in e.groupby("old"):
        r0 = aa.loc[x]
        for y in z.new:
            r1 = bb.loc[y]
            if r0.seqname == r1.seqname and r0.strand == r1.strand and int(r0.start) <= int(r1.end) and int(r1.start) <= int(r0.end):
                ov += 1
                break
    tot[0] += len(ret); tot[1] += len(t1); tot[2] += ov
    print(R, "sessions", sess, "retired primary", len(ret), "with tier1", len(t1), "successor overlaps", ov)
print("sum retired", tot[0], "tier1", tot[1], "overlapping", tot[2])
