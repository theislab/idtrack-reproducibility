"""The uc_gwas units judged by place again: each unit's answer of every route and of IDTrack 0.2.0 classified against
the gene spans of the target release (written from docs/experiments/uc_gwas.md; no scoring function of the
repository).

The fold of every unit is recomputed from its paper's PubMed id (SHA-256 of the salt and the id, first eight hex digits
odd = sealed) and a paper with associations added from 2021 on is held out; the mismatches with the stored columns are
printed. A single answer is "on" the reported variant (inside the gene's span), "nearest" (no gene closer), "near"
(within 1 Mb), or "far"; several genes are a "tie"; no answer is "none"; a gene without a primary-assembly span is
"no_place".

Usage: python gwas.py
Reads (data root): experiments/uc_gwas/tables/units.tsv.gz, experiments/uc_gwas/routes/answers.tsv.gz,
experiments/uc_gwas/answers/0.2.0/answers.tsv.gz, experiments/uc_gwas/answers/0.2.0/self_dating.tsv.gz,
truth/homo_sapiens/gtf/genes_116.tsv.gz.
Writes: out/gwas_units.tsv.gz in the group's output folder (one row per unit: its outcome and answer count by route);
the fold checks and the answers missing per route on standard error.
"""
import gzip, hashlib, json, os, sys
import numpy as np
import pandas as pd

from common import DATA, out_folder

DR = str(DATA)
E = f"{DR}/experiments/uc_gwas"
OUT = str(out_folder("usecases") / "out")
os.makedirs(OUT, exist_ok=True)
SEEN = {"15761122", "16252231"}
MB = 1_000_000
SEED = 7771  # this script's seed
NB = 2000

u = pd.read_csv(f"{E}/tables/units.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
print("units", len(u), file=sys.stderr)

# fold check: sealed when int(sha256(salt+pmid)[:8],16) odd
def fold(pm):
    return "sealed" if int(hashlib.sha256(("idtrack-fold-2026-11-30:" + pm).encode()).hexdigest()[:8], 16) % 2 else "open"
myfold = u.pmid.map(lambda p: fold(p))
print("fold mismatches", int((myfold != u.fold).sum()), file=sys.stderr)
later = u.groupby("pmid")["part"].transform(lambda s: (s == "added_2021_on").any())
myheld = ((myfold == "sealed") | later).astype(int).astype(str)
print("held_out mismatches", int((myheld != u.held_out).sum()), file=sys.stderr)

# gene spans, primary assembly, release 116
g = pd.read_csv(f"{DR}/truth/homo_sapiens/gtf/genes_116.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
g = g[g.region == "primary"]
span = {r.gene_id: (r.seqname, int(r.start), int(r.end)) for r in g.itertuples()}
bychr = {}
for c, d in g.groupby("seqname"):
    bychr[c] = (d.start.astype(int).to_numpy(), d.end.astype(int).to_numpy())
_near = {}
def nearest(c, p):
    k = (c, p)
    if k not in _near:
        a = bychr.get(c)
        _near[k] = None if a is None else int(np.clip(np.maximum(a[0] - p, p - a[1]), 0, None).min())
    return _near[k]

def dist(gid, c, p):
    s = span.get(gid)
    if s is None or s[0] != c:
        return None
    if s[1] <= p <= s[2]:
        return 0
    return s[1] - p if p < s[1] else p - s[2]

def classify(ans, pos):
    """'none','no_place','tie', or single gene's 'on','nearest','near','far'."""
    if not ans:
        return "none"
    if len(ans) > 1:
        return "tie"
    gid = next(iter(ans))
    if gid not in span:
        return "no_place"
    best = "far"
    order = ["far", "near", "nearest", "on"]
    for c, p in pos:
        d = dist(gid, c, p)
        if d is None:
            continue
        if d == 0:
            k = "on"
        elif d <= nearest(c, p):
            k = "nearest"
        elif d <= MB:
            k = "near"
        else:
            k = "far"
        if order.index(k) > order.index(best):
            best = k
    return best

# answers
ra = pd.read_csv(f"{E}/routes/answers.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
ia = pd.read_csv(f"{E}/answers/0.2.0/answers.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
ANS = {}
for r, s, rel, a in zip(ra.route, ra.string, ra.release, ra.answer):
    ANS[(r, s, rel)] = frozenset(x for x in a.split("|") if x)
for r, s, rel, a in zip(ia.route, ia.string, ia.release, ia.best):
    ANS[(r, s, rel)] = frozenset(x for x in a.split("|") if x)
sd = pd.read_csv(f"{E}/answers/0.2.0/self_dating.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
selfrel = dict(zip(sd.pmid, sd.release_read))

SYMBOL = {"exact", "committee", "ncbi_today", "loc_ncbi", "idtrack_none"}
ROUTES = ["exact", "committee", "ncbi_today", "loc_ncbi", "ensembl_id", "release_aware", "archive_nearest",
          "composite", "idtrack_none", "idtrack_date", "idtrack_date_recorded", "idtrack_self"]
miss = {}
rows = []
for x in u.itertuples(index=False):
    pos = []
    for t in x.positions.split("|"):
        c, p = t.rsplit(":", 1)
        pos.append((c, int(p)))
    rec = {"pmid": x.pmid, "string": x.string, "year": x.year, "kind": x.kind, "changed": x.changed,
           "held_out": x.held_out, "part": x.part}
    for r in ROUTES:
        rel = "" if r in SYMBOL else (selfrel.get(x.pmid, "") if r == "idtrack_self" else x.release_at_date)
        key = (r, x.string, rel)
        if key not in ANS:
            miss[r] = miss.get(r, 0) + 1
        a = ANS.get(key, frozenset())
        rec[r] = classify(a, pos)
        rec[r + "_n"] = len(a)
    rows.append(rec)
df = pd.DataFrame(rows)
print("answers missing per route", miss, file=sys.stderr)
df.to_csv(f"{OUT}/gwas_units.tsv.gz", sep="\t", index=False)
