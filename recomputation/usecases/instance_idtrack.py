"""IDTrack 0.2.0 asked to read the opening instance's two lists by their names alone: each list dated by
API.date_list on its distinct names, read at its dating (84 and 93) with convert_many to release 116 (final database
base_ensembl_gene, inferred links allowed by default); then the older list's open-half rows judged by this script's
reading of the rule in docs/experiments/survey.md: a row meets the newer rows whose names are read to a gene its name is
read to; right when those rows carry its own gene id.

Usage: python instance_idtrack.py <graph>
<graph> is IDTrack 0.2.0's released human graph of 116 ({graphs}/graph_homo_sapiens_assembly38_min48_max116.npz).
Reads (data root, experiments/survey/raw/): GSM4134617/GSM4134617_CY155_blood-genes.tsv.gz,
GSM4134626/GSM4134626_CY129-2-Center-genes.tsv.gz; the graph.
Writes: standard output only (the signatures of the two calls, each list's dating, and the counts of the older list's
open rows: meet_same_gene, meet_same_gene_among_several, meet_on_another_genes_row, no_partner,
no_partner_though_the_gene_is_there, no_answer).
"""
import collections, gzip, hashlib, sys, time, inspect
from idtrack import API

from common import DATA

S = f"{DATA}/experiments/survey/raw"
def fold(u):
    return "sealed" if int(hashlib.sha256(("idtrack-fold-2026-11-30:" + u).encode()).hexdigest()[:8], 16) % 2 else "open"
t0 = time.time()
api = API.load(sys.argv[1])
print("loaded", round(time.time() - t0), flush=True)
print("date_list signature:", inspect.signature(api.date_list), flush=True)
print("convert_many signature:", inspect.signature(api.convert_many), flush=True)
lists = []
for p in ("GSM4134617/GSM4134617_CY155_blood-genes.tsv.gz", "GSM4134626/GSM4134626_CY129-2-Center-genes.tsv.gz"):
    feats = [l.rstrip("\n").split("\t")[:2] for l in gzip.open(f"{S}/{p}", "rt")]
    names = list(dict.fromkeys(n for _, n in feats))
    d = api.date_list(names)
    print("dating", p, repr(d)[:400], flush=True)
    lists.append((feats, names, d))
by = []
for (feats, names, d), rel in zip(lists, (84, 93)):
    res = api.convert_many(names, from_release=rel, to_release=116, to_database="base_ensembl_gene")
    m = {}
    for q, r in zip(names, res):
        m[q] = frozenset(t.split(".")[0] for t in r.targets()) if r.status != "error" else frozenset()
    by.append(m)
    print("read", rel, len(m), round(time.time() - t0), flush=True)
a, b = lists[0][0], lists[1][0]
bmap = collections.defaultdict(set)
bname = {i: n for i, n in b}
for i, n in b:
    for g in by[1].get(n, ()):
        bmap[g].add(i)
c = collections.Counter(); units = 0
for i, n in a:
    if fold(i) != "open":
        continue
    units += 1
    got = by[0].get(n, frozenset())
    partners = set().union(*(bmap[g] for g in got)) if got else set()
    if not got:
        k = "no_answer"
    elif not partners:
        k = "no_partner"
    elif i in partners and len(got) == 1:
        k = "meet_same_gene"
    elif i in partners:
        k = "meet_same_gene_among_several"
    else:
        k = "meet_on_another_genes_row"
    if k != "no_answer" and not partners and i in bname:
        k = "no_partner_though_the_gene_is_there"
    c[k] += 1
print("units", units, dict(c))
