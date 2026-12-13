"""draft.distance.* recomputed: Ensembl REST's lines of family G's sets A1 and A* (form best, view all, posed, kept by
the rule of equal truth) by distance in releases from the line's release to 115, per organism: n, right, and the rate
right / (right + wrong + error); from the scored folders' outcome and answer files (read only).

Usage: python draft.py
Reads (data root): families/g/runs/ensembl_rest/best/<organism>/{outcomes,answers}/*.parquet and
families/g/likeforlike/<organism>/release_*.parquet.
Writes out/draft_by_distance.tsv in the output folder (organism, distance bin, n, right, undetermined, rate) and prints it.
"""
import collections, glob, json, os
import pandas as pd
from common import DATA, out_folder
G = str(DATA) + "/families/g"
OUT = out_folder("survey") / "out"
OUT.mkdir(exist_ok=True)
BINS = ((0, 0), (1, 5), (6, 15), (16, 30), (31, 10 ** 6))
def b(d):
    for lo, hi in BINS:
        if lo <= d <= hi:
            return f"{lo}-{hi}" if hi < 10 ** 6 else f"{lo}+"
rows = []
for org in ("sus_scrofa", "mus_musculus", "homo_sapiens", "macaca_mulatta", "macaca_fascicularis"):
    f = f"{G}/runs/ensembl_rest/best/{org}"
    o = pd.concat([pd.read_parquet(p, columns=["qid", "view", "outcome", "set"]) for p in glob.glob(f + "/outcomes/*.parquet")])
    a = pd.concat([pd.read_parquet(p, columns=["qid", "view", "flags"]) for p in glob.glob(f + "/answers/*.parquet")])
    rel = {q: json.loads(x).get("release") for q, x in zip(a["qid"], a["flags"]) if isinstance(x, str) and x}
    lf = {}
    for p in glob.glob(f"{G}/likeforlike/{org}/release_*.parquet"):
        t = pd.read_parquet(p)
        lf[int(p.rsplit("_", 1)[1].split(".")[0])] = dict(zip(t["qid"], t["equal"]))
    v = o[(o.view == "all") & (o.outcome != "not_supported") & o["set"].isin(["g_a1_v1", "g_astar_v1"])].drop_duplicates("qid", keep="last")
    c = collections.defaultdict(collections.Counter)
    for q, x in zip(v.qid, v.outcome):
        parts = q.split("|"); fam, fr, to = parts[0], parts[-2], parts[-1]
        if False:
            continue
        r = rel.get(q)
        if int(to) == 115 and r is not None and r == r and int(r) != 115:
            if not lf.get(int(r), {}).get(q, False):
                continue
        c[b(115 - int(fr))][x] += 1
    for k, cc in sorted(c.items()):
        den = cc["right"] + cc["wrong"] + cc["error"]
        rows.append(dict(organism=org, distance=k, n=sum(cc.values()), right=cc["right"], undetermined=cc["undetermined"],
                         rate=round(cc["right"] / den, 4) if den else None))
t = pd.DataFrame(rows)
print(t.to_string())
t.to_csv(OUT / "draft_by_distance.tsv", sep="\t", index=False)
