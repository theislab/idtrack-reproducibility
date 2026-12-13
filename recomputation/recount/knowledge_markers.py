"""Independent recount of exact matching's unread share of CellMarker 2.0 by year band, and of the shipped cell-cycle
list's positions whose symbol is another gene's today (docs/experiments/knowledge.md). Scores exact matching by this
script's own code.

Usage: python knowledge_markers.py <seen tsv> <markers json>
(the steps give this repository's src/idtrack_reproducibility/experiments/seen.tsv and out/knowledge_markers.json)

Reads, in the data root: experiments/knowledge/tables/entries.tsv.gz (the entries with the truth each writes),
experiments/knowledge/tables/seurat_cc.tsv (the shipped cell-cycle list, original and updated in 2019) and
truth/homo_sapiens/hgnc/hgnc_complete_set.txt (HGNC's current set). Prints the share unread by year band and half,
what the unread rows of papers until 2010 are, and the swapped cell-cycle positions; writes <markers json>
(until_2010, since_2016, cc_swapped; knowledge_case.py adds case_sets to it).
"""
import csv, gzip, hashlib, os, sys
from collections import Counter, defaultdict
import pandas as pd
from common import DATA
T = f"{DATA}"
K = f"{T}/experiments/knowledge"
SEEN = sys.argv[1]
SALT = "idtrack-fold-2026-11-30:"
half = lambda u: "sealed" if int(hashlib.sha256((SALT + u).encode()).hexdigest()[:8], 16) % 2 else "open"
approved, prev, alias, sym = {}, defaultdict(set), defaultdict(set), {}
for r in csv.DictReader(open(f"{T}/truth/homo_sapiens/hgnc/hgnc_complete_set.txt", newline=""), delimiter="\t"):
    if r["status"] != "Approved":
        continue
    approved[r["symbol"]] = r["hgnc_id"]; sym[r["hgnc_id"]] = r["symbol"]
    for s in (r["prev_symbol"] or "").split("|"):
        if s: prev[s.upper()].add(r["hgnc_id"])
    for s in (r["alias_symbol"] or "").split("|"):
        if s: alias[s.upper()].add(r["hgnc_id"])
seen = {r["unit"] for r in csv.DictReader(open(SEEN), delimiter="\t") if r["experiment"] == "knowledge"}
e = pd.read_csv(f"{K}/tables/entries.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
print(e.columns.tolist())
c = e[e.collection == "cellmarker2"].copy()
c["unit"] = [t if t.startswith("HGNC:") else s for t, s in zip(c.truth, c.second)]
c["half"] = c.unit.map(half)
c = c[~((c.half == "sealed") & c.unit.isin(seen))]
decided = c[c.truth.str.startswith("HGNC:")]
print("cellmarker2 rows", len(c), "decided", len(decided), "truth not decided", len(c) - len(decided))
yr = decided.date.str[:4]
band = pd.Series("no_year", index=decided.index)
y = pd.to_numeric(yr, errors="coerce")
band[y <= 2010] = "until_2010"; band[(y >= 2011) & (y <= 2015)] = "2011_2015"; band[y >= 2016] = "since_2016"
decided = decided.assign(band=band)
ans = decided.symbol.map(approved)
decided = decided.assign(outcome=["none" if pd.isna(a) else ("right" if a == t else "wrong") for a, t in zip(ans, decided.truth)])
for h in ("open", "sealed", "both"):
    d = decided if h == "both" else decided[decided.half == h]
    for b, g in d.groupby("band"):
        oc = g.outcome.value_counts()
        print(h, b, "n", len(g), "units", g.unit.nunique(), "none", oc.get("none", 0), "none_share", round(oc.get("none", 0) / len(g), 6), "wrong", oc.get("wrong", 0))
# what the unread old entries are
old = decided[(decided.band == "until_2010") & (decided.outcome == "none")]
def kind(s, t):
    u = s.upper()
    if u in {k.upper() for k in ()}: return ""
    if s.upper() != s and s.upper() in approved: return "case_only"
    if t in prev.get(u, set()): return "previous_symbol_of_its_gene"
    if t in alias.get(u, set()): return "alias_of_its_gene"
    if u in prev or u in alias: return "synonym_of_another_gene_only"
    return "unrecorded_spelling"
old = old.assign(kind=[kind(s, t) for s, t in zip(old.symbol, old.truth)])
print(old.kind.value_counts().to_string())
print("units among unread old", old.unit.nunique())
print(old.groupby(["symbol", "kind"]).size().sort_values(ascending=False).head(25).to_string())
# the cell-cycle list
cc = pd.read_csv(f"{K}/tables/seurat_cc.tsv", sep="\t", dtype=str, keep_default_na=False)
def committee(s):
    if s in approved: return {approved[s]}
    u = s.upper()
    return prev.get(u) or alias.get(u) or set()
sw = []
for _, r in cc.iterrows():
    truth = committee(r.cc_genes)
    now = approved.get(r.cc_genes_updated_2019)
    if len(truth) == 1 and now and now not in truth:
        sw.append((r.phase, r.position, r.cc_genes, r.cc_genes_updated_2019, sym[next(iter(truth))]))
print("cell-cycle 2019 positions naming another gene today:", len(sw), sw)
res = {}
for b in ("until_2010", "since_2016"):
    g = decided[decided.band == b]
    res[b] = float((g.outcome == "none").sum() / len(g))
res["cc_swapped"] = len(sw)
import json
os.makedirs(os.path.dirname(os.path.abspath(sys.argv[2])), exist_ok=True)
json.dump(res, open(sys.argv[2], "w"), indent=1)
