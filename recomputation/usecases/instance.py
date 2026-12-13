"""The opening instance (the survey's case GSE139249: GSM4134617 against GSM4134626) recomputed from the raw lists
and matrices: molecules per feature (matrix rows summed), joined by name keeping every row; the top 50 by |difference
of molecules per million| and by |log2((pm_a+1)/(pm_b+1))| among names with >= 50 molecules in one sample; for each,
whether it is one gene under two names (an id of it in one list carries another name in the other); the molecules of
GNB2L1 and RACK1 in each sample; of the top 50 by log2 ratio, those whose by-id difference is at least half the by-name
difference (remain by id); and the older list's rows joined by name to the newer list, by the half of their gene id
(SHA-256 of the salt and the id, first eight hex digits odd = sealed).

Usage: python instance.py
Reads (data root, experiments/survey/raw/): GSM4134617/GSM4134617_CY155_blood-{genes.tsv,matrix.mtx}.gz,
GSM4134626/GSM4134626_CY129-2-Center-{genes.tsv,matrix.mtx}.gz.
Writes: standard output only (rows and molecules of each sample, the two-name counts of both top 50s, the two names'
molecules, remain by id, and the counts of the join by name: no_partner, meet_same_gene, meet_on_another_genes_row by
half).
"""
import collections, gzip, math, sys

from common import DATA

S = f"{DATA}/experiments/survey/raw"
def side(sample, stem):
    feats = [l.rstrip("\n").split("\t")[:2] for l in gzip.open(f"{S}/{sample}/{stem}genes.tsv.gz" if stem else "", "rt")]
    return feats
def load(sample, genes, mtx):
    feats = [l.rstrip("\n").split("\t")[:2] for l in gzip.open(f"{S}/{sample}/{genes}", "rt")]
    cnt = collections.Counter()
    with gzip.open(f"{S}/{sample}/{mtx}", "rt") as fh:
        for l in fh:
            if l.startswith("%"):
                continue
            break
        for l in fh:
            r, c, v = l.split()
            cnt[int(r)] += float(v)
    by_name, by_id, ids_of, name_of = collections.Counter(), collections.Counter(), collections.defaultdict(set), {}
    for k, (i, n) in enumerate(feats, 1):
        by_name[n] += cnt.get(k, 0); by_id[i] += cnt.get(k, 0); ids_of[n].add(i); name_of[i] = n
    return dict(by_name=by_name, by_id=by_id, ids_of=ids_of, name_of=name_of, total=sum(cnt.values()), rows=len(feats))
def run(a, b, label):
    pm = lambda x, n: 1e6 * x["by_name"].get(n, 0) / x["total"]
    names = set(a["by_name"]) | set(b["by_name"])
    def two(n):
        ia, ib = a["ids_of"].get(n, set()), b["ids_of"].get(n, set())
        return any(i in b["name_of"] and b["name_of"][i] != n for i in ia) or any(i in a["name_of"] and a["name_of"][i] != n for i in ib)
    d = sorted(names, key=lambda n: (-abs(pm(a, n) - pm(b, n)), n))[:50]
    l = sorted((n for n in names if max(a["by_name"].get(n, 0), b["by_name"].get(n, 0)) >= 50),
               key=lambda n: (-abs(math.log2((pm(a, n) + 1) / (pm(b, n) + 1))), n))[:50]
    print(label, "rows", a["rows"], b["rows"], "molecules", a["total"], b["total"],
          "pm_diff two-names", sum(map(two, d)), "log2 two-names", sum(map(two, l)))
    for n in ("GNB2L1", "RACK1"):
        print("  ", n, a["by_name"].get(n, 0), b["by_name"].get(n, 0))
a = load("GSM4134617", "GSM4134617_CY155_blood-genes.tsv.gz", "GSM4134617_CY155_blood-matrix.mtx.gz")
b = load("GSM4134626", "GSM4134626_CY129-2-Center-genes.tsv.gz", "GSM4134626_CY129-2-Center-matrix.mtx.gz")
run(a, b, "GSE139249 (hand-chosen opening case)")

# remain by id (top by log2 ratio): |by-id difference| >= half the by-name difference, ids = the name's ids in both lists
import hashlib
def fold(u):
    return "sealed" if int(hashlib.sha256(("idtrack-fold-2026-11-30:" + u).encode()).hexdigest()[:8], 16) % 2 else "open"
pm = lambda x, n, key: 1e6 * x[key].get(n, 0) / x["total"]
names = set(a["by_name"]) | set(b["by_name"])
l = sorted((n for n in names if max(a["by_name"].get(n, 0), b["by_name"].get(n, 0)) >= 50),
           key=lambda n: (-abs(math.log2((pm(a, n, "by_name") + 1) / (pm(b, n, "by_name") + 1))), n))[:50]
rem = 0
for n in l:
    ids = a["ids_of"].get(n, set()) | b["ids_of"].get(n, set())
    da, db = pm(a, n, "by_name"), pm(b, n, "by_name")
    ida, idb = sum(pm(a, i, "by_id") for i in ids), sum(pm(b, i, "by_id") for i in ids)
    rem += abs(ida - idb) >= 0.5 * abs(da - db)
print("remain_by_id (log2 top)", rem)
# whole lists joined by name, older to newer, rows of the older list by the fold of their gene id
fa = [x.rstrip("\n").split("\t")[:2] for x in gzip.open(f"{S}/GSM4134617/GSM4134617_CY155_blood-genes.tsv.gz", "rt")]
fb = [x.rstrip("\n").split("\t")[:2] for x in gzip.open(f"{S}/GSM4134626/GSM4134626_CY129-2-Center-genes.tsv.gz", "rt")]
bn = collections.defaultdict(set)
for i, n in fb:
    bn[n].add(i)
c = collections.Counter()
for i, n in fa:
    f = fold(i)
    k = "no_partner" if n not in bn else ("meet_same_gene" if i in bn[n] else "meet_on_another_genes_row")
    c[(k, f)] += 1; c[(k, "all")] += 1; c[("rows", f)] += 1
print(dict(c))
