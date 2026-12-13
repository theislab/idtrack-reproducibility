"""What the contradicted statements say: the patterns and texts behind the (series, stated release) pairs a dated
whole list contradicts, against those all of whose lists hold; and how many contradicted pairs have another stated
release of the same series that the list holds (several releases stated).

Usage: python contradicted_texts.py
Reads (data root, through census.py): experiments/survey/records/census/{series,stated,readings}.jsonl and its
overlap.jsonl (the stored dating).
Writes nothing; prints the counts of pairs and series, the patterns and the most frequent texts.
"""
import collections, json, re, sys
import census as K
series = K.last(K.jl(K.C + "/series.jsonl"), "accession")
stated = K.last(K.jl(K.C + "/stated.jsonl"), "accession")
ov = K.load_overlap("stored")
G37 = re.compile(r"hg19|GRCh37", re.I)
pairs = collections.defaultdict(list)
held_other = collections.Counter()
texts = collections.defaultdict(collections.Counter)
pats = collections.defaultdict(collections.Counter)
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
    hs = {}
    for s, ev in rel.items():
        s = int(s)
        if s > 116:
            continue
        g = any(G37.search(e["text"]) for e in ev)
        hs[s] = (min(b) <= s <= max(b)) or (g and min(b) <= 75 <= max(b))
        pairs[(r["series"], s)].append(hs[s])
        for e in ev[:1]:
            texts[(r["series"], s)][e["text"]] += 1
            pats[(r["series"], s)][e["pattern"]] += 1
    for s, h in hs.items():
        if not h and any(hs.values()):
            held_other[(r["series"], s)] += 1
con = [k for k, v in pairs.items() if not all(v)]
ok = [k for k, v in pairs.items() if all(v)]
print("pairs", len(pairs), "contradicted", len(con), "series", len({k[0] for k in con}))
print("contradicted pairs where the same list holds another stated release of its series", len({k for k in held_other if k in set(con)}))
print("series with >1 stated release among contradicted", sum(1 for k in con if sum(1 for kk in pairs if kk[0] == k[0]) > 1))
pc = collections.Counter(p for k in con for p in pats[k]); po = collections.Counter(p for k in ok for p in pats[k])
print("patterns contradicted", pc.most_common()); print("patterns held", po.most_common())
tc = collections.Counter(t for k in con for t in texts[k])
print("top texts contradicted", tc.most_common(25))
