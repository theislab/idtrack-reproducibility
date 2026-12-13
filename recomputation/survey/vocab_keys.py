"""The vocabularies keys from the dating of vocab.py (out/vocab_dating.tsv) and the roster's statements; years from
the newest release of the range to the target release by IDTrack 0.2.0's release dates.

Usage: python vocab_keys.py
Reads: out/vocab_dating.tsv of the output folder; (repository) src/idtrack_reproducibility/experiments/vocabularies/roster.tsv;
(data root) trees/v0.2.0/idtrack/default_config/ensembl_release_dates.json.
Writes nothing; prints the counts of lists, dated, six years or more, the oldest, and the stated lists' checks.
"""
import json, re
import pandas as pd
from common import DATA, REPO, out_folder
REPO = str(REPO)
R = str(DATA)
d = pd.read_csv(out_folder("survey") / "out" / "vocab_dating.tsv", sep="\t")
ro = pd.read_csv(f"{REPO}/src/idtrack_reproducibility/experiments/vocabularies/roster.tsv", sep="\t", dtype=str)
rd = {r["release"]: (r["year"], r["month"]) for r in json.load(open(R + "/trees/v0.2.0/idtrack/default_config/ensembl_release_dates.json"))["releases"]}
def years(rel):
    y, m = rd[int(rel)]; Y, M = rd[116]
    return round(((Y - y) * 12 + (M - m)) / 12, 1)
d = d.merge(ro[["list_id", "stated_release", "stated_kind"]], on="list_id", how="left")
dd = d[d.status == "dated"].copy()
dd["lo"] = dd["range"].str.split("-").str[0].astype(int)
dd["hi"] = dd["range"].str.split("-").str[1].astype(int)
dd["years"] = dd["hi"].map(years)
print("lists", len(d), "dated", len(dd), "six_or_more", int((dd.years >= 6).sum()), "oldest", dd.years.max(),
      dd.loc[dd.years == dd.years.max(), "list_id"].tolist())
st = dd[dd.stated_kind.isin(["stated", "pin"])].copy()
def holds(r):
    s = str(r["stated_release"])
    rels = [int(x) for x in re.findall(r"\d+", s)] if not s.startswith("GRCh37") else [75]
    return any(r["lo"] <= x <= r["hi"] for x in rels), rels
st["holds"], st["rels"] = zip(*st.apply(holds, axis=1))
st["narrow"] = st["width"] <= 3
print("checked", len(st), "holds", int(st.holds.sum()), "narrow & holds", int((st.holds & st.narrow).sum()))
print(st[["list_id", "stated_release", "stated_kind", "range", "width", "holds"]].to_string())
