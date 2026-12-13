"""survey.age_newest_reference_months and survey.age_no_vendor_share: the series whose release is the vendor's newest
packaged reference on the first public date; their median age to the first public date and to submission.

Usage: python vendor_lag.py
Reads (data root, through census.py): experiments/survey/records/census/{series,stated,readings}.jsonl and its
overlap.jsonl (the stored dating), and IDTrack 0.2.0's release dates.
Writes nothing; prints the counts and the two medians.
"""
import collections, statistics, sys
import census as K
rd = K.rdates()
series = K.last(K.jl(K.C + "/series.jsonl"), "accession")
stated = K.last(K.jl(K.C + "/stated.jsonl"), "accession")
ov = K.load_overlap("stored")
by = collections.defaultdict(list)
for r in K.jl(K.C + "/readings.jsonl"):
    o = ov.get((r.get("content_file"), r.get("organism")))
    if not o or r["series"] not in series:
        continue
    d = dict(o, organism=r["organism"])
    b = K.list_band(d, "base")
    if b and K.is_whole(d) and not K.is_g37(d):
        by[(r["series"], r["organism"])].append((min(b), max(b)))
vd = [("2016-11-16", "1.2.0"), ("2018-02-07", "2.1.0"), ("2018-11-19", "3.0.0"), ("2019-07-24", "3.1.0"), ("2020-07-07", "2020-A"), ("2024-03-13", "2024-A")]
vr = {"1.2.0": {"homo_sapiens": [84, 82], "mus_musculus": [84]}, "2.1.0": {"homo_sapiens": [82], "mus_musculus": [84]},
      "3.0.0": {"homo_sapiens": [93, 87], "mus_musculus": [93]}, "3.1.0": {"homo_sapiens": [93], "mus_musculus": [93]},
      "2020-A": {"homo_sapiens": [98], "mus_musculus": [98]}, "2024-A": {"homo_sapiens": [110], "mus_musculus": [110]}}
allv = {"homo_sapiens": {82, 84, 87, 93, 98, 110}, "mus_musculus": {84, 93, 98, 110}}
pub, sub, n, notv = [], [], 0, 0
for (acc, org), sp in by.items():
    lo = max(s[0] for s in sp); hi = min(s[1] for s in sp)
    rel = hi if lo <= hi else max(s[1] for s in sp)
    p = series[acc].get("pdat")
    if not p or rel not in rd:
        continue
    newest = [k for d, k in vd if d <= p]
    if not newest or org not in vr[newest[-1]]:
        continue
    n += 1
    nr = max(vr[newest[-1]][org])
    notv += rel not in allv[org]
    if rel == nr:
        pub.append(K.months(rel, p, rd))
        s = (stated.get(acc) or {}).get("dates", {}).get("submitted")
        if s:
            sub.append(K.months(rel, s, rd))
print(dict(series_rows=n, not_vendor=notv, not_vendor_share=round(notv / n, 4), at_newest=len(pub),
           median_age_to_public=statistics.median(pub), median_age_to_submission=statistics.median(sub)))
