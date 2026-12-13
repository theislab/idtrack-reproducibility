"""Independent recount of the knowledge experiment's census, cell-cycle and marker keys (docs/experiments/knowledge.md),
written from the document's words; no code of the repository is imported.

- census: every approved symbol of HGNC's complete set of the truth store; each symbol given to each updater; an
  answer read through today's approved symbols (exact spelling); `wrong` = the answer is the approved symbol of another
  gene. The toolkit's rules are recomputed from HGNC's file: today, a symbol is replaced when exactly one approved gene
  lists it (letter case ignored) as a previous symbol; 2019, the same over alias and previous symbols. limma and
  HGNChelper are read as stored (R answers).
- halves: unit = HGNC id; sealed when the first 8 hex digits of sha256(salt + unit) are odd; both = open + sealed less
  the units of `knowledge` on the seen list.

Usage: python knowledge_census.py <wrong tsv> <census json>
(the steps give out/census_wrong.tsv and out/knowledge_census.json)

Reads, in the data root: truth/homo_sapiens/hgnc/hgnc_complete_set.txt, experiments/knowledge/updaters/r_tools.tsv.gz
(limma's and HGNChelper's stored answers) and experiments/knowledge/updaters/seurat_rules.tsv.gz (the stored answers of
Seurat's two rules, compared with this script's own); in this repository, src/idtrack_reproducibility/experiments/
seen.tsv. Writes <wrong tsv> (updater, symbol, answer: every approved symbol an updater turns into another gene's) and
the census's counts as JSON to <census json> and to standard output.
"""
import csv
import gzip
import hashlib
import json
import os
import sys
from collections import defaultdict

from common import DATA, REPO

T = f"{DATA}"
K = f"{T}/experiments/knowledge"
SEEN = f"{REPO}/src/idtrack_reproducibility/experiments/seen.tsv"
SALT = "idtrack-fold-2026-11-30:"


def half(u):
    return "sealed" if int(hashlib.sha256((SALT + u).encode()).hexdigest()[:8], 16) % 2 else "open"


def split(x):
    return [s.strip() for s in (x or "").split("|") if s.strip()]


def hgnc(path):
    approved, prev, alias, sym = {}, defaultdict(set), defaultdict(set), {}
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["status"] != "Approved":
                continue
            h = r["hgnc_id"]
            approved[r["symbol"]] = h
            sym[h] = r["symbol"]
            for s in split(r["prev_symbol"]):
                prev[s.upper()].add(h)
            for s in split(r["alias_symbol"]):
                alias[s.upper()].add(h)
    return approved, prev, alias, sym


def seurat(symbol, prev, alias, sym, rule):
    found = []
    for table in ((prev,) if rule == "today" else (alias, prev)):
        hits = table.get(symbol.upper(), set())
        if len(hits) == 1:
            found.append(sym[next(iter(hits))])
    return found[0] if len(found) == 1 else symbol, len(found)


def main():
    approved, prev, alias, sym = hgnc(f"{T}/truth/homo_sapiens/hgnc/hgnc_complete_set.txt")
    seen = {r["unit"] for r in csv.DictReader(open(SEEN), delimiter="\t") if r["experiment"] == "knowledge"}
    stored = {}
    with gzip.open(f"{K}/updaters/r_tools.tsv.gz", "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            stored[r["symbol"]] = r
    stored_seurat = {}
    with gzip.open(f"{K}/updaters/seurat_rules.tsv.gz", "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            stored_seurat[r["symbol"]] = r
    out = {"approved": len(approved)}
    halves = {"open": [], "sealed": [], "seen": []}
    for s, h in approved.items():
        f = half(h)
        halves["seen" if (f == "sealed" and h in seen) else f].append(s)
    both = halves["open"] + halves["sealed"]
    out["n_both"] = len(both)
    out["n_open"] = len(halves["open"])
    out["left_out_seen"] = len(halves["seen"])
    wrong = defaultdict(list)
    disagree_stored = defaultdict(int)
    two_hits_2019 = 0
    for s in both:
        h = approved[s]
        for rule in ("today", "2019"):
            a, nfound = seurat(s, prev, alias, sym, rule)
            if rule == "2019" and nfound == 2:
                two_hits_2019 += 1
            if a != stored_seurat.get(s, {}).get(f"seurat_{rule}"):
                disagree_stored[f"seurat_{rule}"] += 1
            if a in approved and approved[a] != h:
                wrong[f"seurat_{rule}"].append((s, a))
        for col in ("limma_table", "hgnchelper"):
            if s not in stored:
                disagree_stored[f"missing_{col}"] += 1
                continue
            a = stored[s][col]
            for x in [y for y in a.split(";") if y] if col == "limma_table" else ([a] if a else []):
                pass
            # a route answers one symbol; several (if any) are read as a set of HGNC ids: wrong only if every id
            # is another gene's (counted separately below)
            ids = {approved[y] for y in a.replace("///", ";").split(";") if y in approved}
            if ids and h not in ids:
                wrong[col].append((s, a))
            elif len(ids) > 1:
                wrong[col + "_tie"].append((s, a))
    for k, v in wrong.items():
        out[f"wrong_{k}"] = len(v)
    out["seurat_2019_symbols_hit_in_both_alias_and_prev"] = two_hits_2019
    out["disagreements_with_stored_answers"] = dict(disagree_stored)
    json.dump(out, sys.stdout, indent=1)
    os.makedirs(os.path.dirname(os.path.abspath(sys.argv[2])), exist_ok=True)
    with open(sys.argv[2], "w") as fh:
        json.dump(out, fh, indent=1)
    with open(sys.argv[1], "w") as fh:
        for k, v in wrong.items():
            for s, a in v:
                fh.write(f"{k}\t{s}\t{a}\n")


if __name__ == "__main__":
    main()
