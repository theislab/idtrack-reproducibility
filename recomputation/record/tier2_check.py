"""rebuild.tier2_*: for each within-assembly human step (by_step.tsv's sessions, fold both), the retired primary ids;
the gene tier (a gene event of the session to an id listed at the new release) and this script's own second tier (the
genes of the new release that hold the successors, by transcript and translation events of the same session, of the
old gene's transcripts and translations). same: the second tier's genes equal the first's; part: they overlap; other:
disjoint.

Usage: python tier2_check.py

Reads, in the data root: experiments/rebuild/products/homo_sapiens/scores/by_step.tsv,
truth/homo_sapiens/gtf/{genes,tx}_<release>.tsv.gz,
truth/homo_sapiens/core/homo_sapiens_core_116_*.stable_id_event.txt.gz.
Prints one line per step, the counts and the two shares (no file written).
"""
import glob
from collections import defaultdict
import pandas as pd

from common import DATA

ROOT = str(DATA)
T = f"{ROOT}/truth/homo_sapiens"
RB = f"{ROOT}/experiments/rebuild/products/homo_sapiens/scores/by_step.tsv"
core = glob.glob(f"{T}/core/homo_sapiens_core_116_*.stable_id_event.txt.gz")[0]
ev = pd.read_csv(core, sep="\t", header=None, dtype=str, names=["old", "ov", "new", "nv", "session", "type", "score"])
ev = ev[(ev.old != "\\N") & (ev.new != "\\N")]
def genes(r):
    g = pd.read_csv(f"{T}/gtf/genes_{r}.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    return g, g[(g.region == "primary") & ~g.seqname.str.match(r"^(CHR_|HSCHR|HG\d)")]
st = pd.read_csv(RB, sep="\t", dtype=str)
st = st[(st.fold == "both") & (st.assembly_change == "False")]
c = defaultdict(int)
for s, r0, r1 in zip(st.session, st.old_release.astype(int), st.new_release.astype(int)):
    a, ap = genes(r0); b, _ = genes(r1)
    ids1 = set(b.gene_id)
    ret = set(ap.gene_id) - ids1
    e = ev[ev.session == s]
    g1 = e[(e.type == "gene") & e.old.isin(ret) & e.new.isin(ids1)].groupby("old").new.apply(set).to_dict()
    ta = pd.read_csv(f"{T}/gtf/tx_{r0}.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    tb = pd.read_csv(f"{T}/gtf/tx_{r1}.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    ta = ta[ta.gene_id.isin(ret)]
    tgene = dict(zip(tb.transcript_id, tb.gene_id)); pgene = {p: x for p, x in zip(tb.protein_id, tb.gene_id) if p}
    et = e[e.type == "transcript"].groupby("old").new.apply(set).to_dict()
    ep = e[e.type == "translation"].groupby("old").new.apply(set).to_dict()
    g2 = defaultdict(set)
    for x, t, p in zip(ta.gene_id, ta.transcript_id, ta.protein_id):
        g2[x] |= {tgene[y] for y in et.get(t, {t}) if y in tgene}
        if p:
            g2[x] |= {pgene[y] for y in ep.get(p, {p}) if y in pgene}
    print(s, r0, r1, len(ret), len(g1), sum(1 for x in g1 if g2.get(x)), flush=True)
    for x in ret:
        c["questions"] += 1
        one, two = g1.get(x, set()), g2.get(x, set())
        if one:
            c["with_record"] += 1
            c["same" if two == one else ("part" if two & one else ("other" if two else "none_t2"))] += 1
        else:
            c["without_record"] += 1
            c["proposes"] += bool(two)
print(dict(c))
print("recorded_found (same+part)/with_record", round((c["same"] + c["part"]) / c["with_record"], 4),
      "proposes", round(c["proposes"] / c["without_record"], 4))
