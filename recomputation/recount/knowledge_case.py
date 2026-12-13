"""The updaters' case: of the open half's approved symbols an updater turns into another gene's, the one the most sets
of MSigDB 2026.2 (symbols file) hold as written; ties by the symbol. Counts sets per symbol from the raw GMT.

Usage: python knowledge_case.py <wrong tsv> <markers json>
(the steps give out/census_wrong.tsv of knowledge_census.py and out/knowledge_markers.json of knowledge_markers.py)

Reads <wrong tsv>; in the data root, truth/homo_sapiens/hgnc/hgnc_complete_set.txt and
experiments/knowledge/raw/msigdb.v2026.2.Hs.symbols.gmt. Prints each updater's case; adds case_sets (the number of
sets holding the case of Seurat's rule of today) to <markers json>.
"""
import csv, hashlib, sys
from collections import Counter
from common import DATA
T = f"{DATA}"
K = f"{T}/experiments/knowledge"
SALT = "idtrack-fold-2026-11-30:"
half = lambda u: "sealed" if int(hashlib.sha256((SALT + u).encode()).hexdigest()[:8], 16) % 2 else "open"
approved = {r["symbol"]: r["hgnc_id"] for r in csv.DictReader(open(f"{T}/truth/homo_sapiens/hgnc/hgnc_complete_set.txt"), delimiter="\t") if r["status"] == "Approved"}
sets = Counter()
nsets = 0
for line in open(f"{K}/raw/msigdb.v2026.2.Hs.symbols.gmt"):
    f = line.rstrip("\n").split("\t")
    nsets += 1
    for s in set(f[2:]):
        sets[s] += 1
print("sets in file", nsets)
wrong = [l.rstrip("\n").split("\t") for l in open(sys.argv[1])]
for upd in ("seurat_today", "seurat_2019", "limma_table"):
    rows = [(s, a) for u, s, a in wrong if u == upd and half(approved[s]) == "open"]
    held = [(sets[s], s, a, sets[a]) for s, a in rows if sets[s] > 0]
    best = min(held, key=lambda x: (-x[0], x[1]))
    print(upd, "open rows", len(rows), "case:", best[1], "->", best[2], "sets holding the input symbol", best[0], "sets holding the returned symbol", best[3])
    # across both halves, for comparison
    allh = max(((sets[s], s, a) for u, s, a in wrong if u == upd), key=lambda x: (x[0], [-ord(c) for c in x[1]]))
    print("   over both halves the most-held:", allh)
import json, os
p = sys.argv[2]
m = json.load(open(p)) if os.path.exists(p) else {}
rows = [(s, a) for u, s, a in wrong if u == "seurat_today" and half(approved[s]) == "open"]
m["case_sets"] = min(((sets[s], s) for s, a in rows if sets[s] > 0), key=lambda x: (-x[0], x[1]))[0]
json.dump(m, open(p, "w"), indent=1)
