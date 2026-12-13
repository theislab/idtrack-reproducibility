"""Compare the re-dating of redate.py (out/redate.jsonl) with the stored overlap.jsonl, content by content: band,
n, coding share, wholeness and best release of the ids and of the symbols.

Usage: python compare_redate.py
Reads: out/redate.jsonl of the output folder; the data root's experiments/survey/records/census/overlap.jsonl.
Writes nothing; prints the counts of equal and differing fields and up to 15 examples of a differing band.
"""
import json, collections

from common import DATA, out_folder

C = str(DATA) + "/experiments/survey/records/census"
OUT = out_folder("survey") / "out"
st = {}
for l in open(C + "/overlap.jsonl"):
    try:
        r = json.loads(l)
    except Exception:
        continue
    st[(r["content"], r["organism"])] = r
redated = {}
for l in open(OUT / "redate.jsonl"):
    r = json.loads(l)
    redated[(r["content"], r["organism"])] = r
c = collections.Counter()
ex = []
for k, m in redated.items():
    s = st.get(k)
    if not s:
        c["missing_in_stored"] += 1
        continue
    for kind in ("ids", "symbols"):
        sb = s.get(f"{kind}_band")
        mb = (m.get(kind) or {}).get("band")
        if not sb and not mb:
            continue
        if (sb or None) == (mb or None):
            c[f"{kind}_band_same"] += 1
        else:
            c[f"{kind}_band_diff"] += 1
            if len(ex) < 15:
                ex.append((k[0][:12], k[1], kind, sb[:3] if sb else sb, (sb or [None])[-1], mb[:3] if mb else mb, (mb or [None])[-1], s.get(f"{kind}_n")))
        if sb and mb:
            c[f"{kind}_n_same"] += s[f"{kind}_n"] == m[kind]["n"]
            cs, cm = s.get(f"{kind}_coding_share"), m[kind]["coding_share"]
            c[f"{kind}_coding_same_4dp"] += (cs is not None and cm is not None and abs(cs - cm) < 1e-4)
            c[f"{kind}_whole_same"] += ((cs or 0) >= 0.9) == ((cm or 0) >= 0.9)
            c[f"{kind}_best_same"] += s[f"{kind}_best"] == m[kind]["best"]
print(len(redated), len(st), dict(c))
for e in ex:
    print(e)
