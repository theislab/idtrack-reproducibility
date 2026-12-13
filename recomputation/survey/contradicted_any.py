"""The contradiction re-read with one rule per list: a list contradicts its deposit when its band holds none of the
releases its series states for its organism (instead of one check per stated release). Also the class of each
statement (states a release by an Ensembl or GENCODE pattern, or only names a 10x package).

Usage: python contradicted_any.py
Reads (data root, through census.py): experiments/survey/records/census/{series,stated,readings}.jsonl and its
overlap.jsonl (the stored dating).
Writes nothing; prints the counts of lists and series by that rule and by the class of statement.
"""
import collections, re, sys
import numpy as np
import census as K
series = K.last(K.jl(K.C + "/series.jsonl"), "accession")
stated = K.last(K.jl(K.C + "/stated.jsonl"), "accession")
ov = K.load_overlap("stored")
G37 = re.compile(r"hg19|GRCh37", re.I)
lists = []
for r in K.jl(K.C + "/readings.jsonl"):
    o = ov.get((r.get("content_file"), r.get("organism")))
    if not o or r["series"] not in series:
        continue
    d = dict(o, organism=r["organism"])
    b = K.list_band(d, "base")
    if not b or not K.is_whole(d) or K.is_g37(d):
        continue
    st = stated.get(r["series"]) or {}
    if not st.get("stated"):
        continue
    rel = st.get("releases") or {}
    rel = rel.get(r["organism"]) or rel.get("_unknown") or {}
    checks = []
    for s, ev in rel.items():
        s = int(s)
        if s > 116:
            continue
        g = any(G37.search(e["text"]) for e in ev)
        checks.append((min(b) <= s <= max(b)) or (g and min(b) <= 75 <= max(b)))
    if checks:
        lists.append((r["series"], any(checks), len(checks), K.classify(st)))
n = len(lists)
k = sum(1 for x in lists if x[1])
print("lists with a stated release", n, "held by any stated release", k, round(k / n, 4))
by = collections.defaultdict(list)
for s, h, m, c in lists:
    by[s].append(h)
cs = sum(1 for v in by.values() if not all(v))
print("series", len(by), "with a list holding none of its stated releases", cs, round(cs / len(by), 4))
cls = collections.Counter(c for s, h, m, c in {x[0]: x for x in lists}.values())
print("series by statement class", dict(cls))
for c in ("states_release", "names_reference"):
    ss = {x[0] for x in lists if x[3] == c}
    kk = sum(1 for s in ss if not all(by[s]))
    print(c, "series", len(ss), "contradicted (any-rule)", kk, round(kk / len(ss), 4) if ss else None)
