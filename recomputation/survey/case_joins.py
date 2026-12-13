"""The opening case's joins without a tool (fig1.a.whole.*, fig1.a.window.*, survey.instance_*), from the two raw
gene lists of GSE139249 (older GSM4134617, newer GSM4134626), written from the keys' notes; plus the instance's
log2-ratio top 50 recomputed from the raw matrices.

Usage: python case_joins.py
Reads (data root): experiments/survey/raw/GSM4134617/GSM4134617_CY155_blood-{genes.tsv,matrix.mtx}.gz and
experiments/survey/raw/GSM4134626/GSM4134626_CY129-2-Center-{genes.tsv,matrix.mtx}.gz.
Writes out/case_joins.json in the output folder (the counts of the joins, the window and the two top-50 measures) and
prints it.
"""
import collections, gzip, json, math
from common import DATA, out_folder
S = str(DATA) + "/experiments/survey/raw"
A = (S + "/GSM4134617/GSM4134617_CY155_blood-genes.tsv.gz", S + "/GSM4134617/GSM4134617_CY155_blood-matrix.mtx.gz")
B = (S + "/GSM4134626/GSM4134626_CY129-2-Center-genes.tsv.gz", S + "/GSM4134626/GSM4134626_CY129-2-Center-matrix.mtx.gz")


def rows(p):
    out = []
    for line in gzip.open(p, "rt"):
        if line.strip():
            f = line.rstrip("\n").split("\t")
            out.append((f[0].split(".")[0], f[1] if len(f) > 1 else f[0]))
    return out


def mols(p):
    c = collections.Counter()
    with gzip.open(p, "rt") as fh:
        hdr = True
        for line in fh:
            if line.startswith("%"):
                continue
            if hdr:
                hdr = False
                continue
            g, _, v = line.split()
            c[int(g)] += float(v)
    return c


a, b = rows(A[0]), rows(B[0])
ida = {g: n for g, n in a}
idb = {g: n for g, n in b}
namesb = collections.defaultdict(list)
for g, n in b:
    namesb[n].append(g)
namesa = collections.defaultdict(list)
for g, n in a:
    namesa[n].append(g)
res = dict(older_rows=len(a), newer_rows=len(b))
res["shared_ids"] = sum(1 for g in ida if g in idb)
res["older_without_partner"] = sum(1 for g in ida if g not in idb)
res["shared_ids_two_names"] = sum(1 for g in ida if g in idb and ida[g] != idb[g])
res["names_on_two_ids"] = sum(1 for n, gs in namesa.items() if len(gs) == 1 and len(namesb.get(n, [])) == 1 and namesb[n] != gs)
right = lost = other = other_row_own = meets_own_any = 0
for g, n in a:
    p = namesb.get(n, [])
    if not p:
        lost += 1
    elif p == [g]:
        right += 1
    else:
        other += 1
        if any(x != g and x in ida for x in p):
            other_row_own += 1
    if g in p:
        meets_own_any += 1
res.update(by_name_right=right, by_name_lost=lost, by_name_another_any=other, by_name_another_row_of_older=other_row_own,
           by_name_meets_own_gene_even_if_also_another=meets_own_any)
at = [i for i, (g, n) in enumerate(a) if g == "ENSG00000204628"][0]
win = range(at - 2, at + 6)
res["window"] = dict(first=win[0] + 1, last=win[-1] + 1, rows=len(win),
                     by_id=sum(1 for i in win if a[i][0] in idb),
                     by_name=sum(1 for i in win if namesb.get(a[i][1], []) == [a[i][0]]))
# the log2 ratio top 50 (names with >= 50 molecules in one sample; pseudocount 1 on molecules per million)
ma, mb = mols(A[1]), mols(B[1])
def byname(rs, m):
    c = collections.Counter()
    for k, (g, n) in enumerate(rs, 1):
        c[n] += m.get(k, 0)
    return c
na, nb = byname(a, ma), byname(b, mb)
ta, tb = sum(ma.values()), sum(mb.values())
res["molecules"] = (ta, tb)
pm = lambda c, t, n: 1e6 * c.get(n, 0) / t
names = set(na) | set(nb)
cand = [n for n in names if max(na.get(n, 0), nb.get(n, 0)) >= 50]
top = sorted(cand, key=lambda n: (-abs(math.log2((pm(na, ta, n) + 1) / (pm(nb, tb, n) + 1))), n))[:50]
idsa = collections.defaultdict(set); idsb = collections.defaultdict(set)
for g, n in a: idsa[n].add(g)
for g, n in b: idsb[n].add(g)
def two(n):
    return any(i in idb and idb[i] != n for i in idsa.get(n, ())) or any(i in ida and ida[i] != n for i in idsb.get(n, ()))
res["log2_top50_one_gene_two_names"] = sum(two(n) for n in top)
top2 = sorted(names, key=lambda n: (-abs(pm(na, ta, n) - pm(nb, tb, n)), n))[:50]
res["pm_top50_one_gene_two_names"] = sum(two(n) for n in top2)
print(json.dumps(res, indent=1))
OUT = out_folder("survey") / "out"
OUT.mkdir(exist_ok=True)
(OUT / "case_joins.json").write_text(json.dumps(res, indent=1) + "\n")
