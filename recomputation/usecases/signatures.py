"""The sealed half's signatures recomputed from the hub's matrices and survival tables (docs/experiments/uc_lncrna.md,
"The signatures"), for seven routes (exact_v36, newest, by_hand, IDTrack undated, recorded and self-dated, hgnc): for each signature and route, each term read to the route's genes (one gene per
term, present in the matrix: the term is found); computed whole when every term is found; the risk score
sum(coefficient * value) on primary tumours (sample type 01), one sample per patient (the first in sorted order),
overall survival from the hub's table; high against low half (above the median against the rest), a log-rank test of
its own and a Cox hazard ratio for the binary group (Newton-Raphson, Breslow ties). The published association is found
again when log-rank p < 0.05 and HR > 1. The matrix values are used as served (the hub's log2(FPKM+1)).

Usage: python signatures.py
Reads (data root, experiments/uc_lncrna/): tables/signature_terms_sealed.tsv, tables/signature_choice_sealed.tsv, signatures/routes_sealed.tsv, signatures/0.2.0/idtrack_sealed.tsv; raw/xena/TCGA-<project>.star_fpkm.tsv.gz and
raw/xena/TCGA-<project>.survival.tsv.gz of every project the signatures name.
Writes: out/signatures_mine_sealed.tsv in the group's output folder (one row per signature and route: terms, found, whole, unscored,
hr_median, p_logrank, worse_whole) and prints it; per project the genes found and the patients on standard error.
"""
import collections, gzip, math, os, sys
import numpy as np
import pandas as pd
from scipy.stats import chi2

from common import DATA, out_folder

DR = f"{DATA}/experiments/uc_lncrna"
OUT = str(out_folder("usecases") / "out")
os.makedirs(OUT, exist_ok=True)
terms = pd.read_csv(f"{DR}/tables/signature_terms_sealed.tsv", sep="\t", dtype=str, keep_default_na=False)
choice = pd.read_csv(f"{DR}/tables/signature_choice_sealed.tsv", sep="\t", dtype=str, keep_default_na=False)
proj = dict(zip(choice.unit, choice.project))
strat = dict(zip(choice.unit, choice.stratum))
r1 = pd.read_csv(f"{DR}/signatures/routes_sealed.tsv", sep="\t", dtype=str, keep_default_na=False)
r2 = pd.read_csv(f"{DR}/signatures/0.2.0/idtrack_sealed.tsv", sep="\t", dtype=str, keep_default_na=False)
ans = {}
for d in (r1, r2):
    for u, n, r, a in zip(d.unit, d.name, d.route, d.answer):
        ans[(u, n, r)] = [x for x in a.replace("|", " ").split() if x]
ROUTES = ["exact_v36", "newest", "by_hand", "idtrack_undated", "idtrack_recorded", "idtrack_self_dated", "hgnc"]

def logrank(t, e, g):
    order = np.argsort(t)
    t, e, g = t[order], e[order], g[order]
    O = Ex = V = 0.0
    for time in np.unique(t[e == 1]):
        at = t >= time
        n = at.sum(); n1 = (at & (g == 1)).sum()
        d = ((t == time) & (e == 1)).sum(); d1 = ((t == time) & (e == 1) & (g == 1)).sum()
        O += d1; Ex += d * n1 / n
        if n > 1:
            V += d * (n1 / n) * (1 - n1 / n) * (n - d) / (n - 1)
    stat = (O - Ex) ** 2 / V if V > 0 else float("nan")
    return float(chi2.sf(stat, 1))

def cox_binary(t, e, g):
    b = 0.0
    times = np.unique(t[e == 1])
    for _ in range(50):
        U = I = 0.0
        for time in times:
            at = t >= time
            d = ((t == time) & (e == 1)); dk = d.sum(); d1 = (d & (g == 1)).sum()
            w = np.exp(b * g[at]); s0 = w.sum(); s1 = (w * g[at]).sum()
            m = s1 / s0
            U += d1 - dk * m; I += dk * (m - m * m)
        step = U / I if I > 0 else 0
        b += step
        if abs(step) < 1e-9:
            break
    return math.exp(b)

need = collections.defaultdict(set)
plan = []
for u, d in terms.groupby("unit"):
    for r in ROUTES:
        genes = []
        for lab, co in zip(d.label, d.coefficient):
            a = ans.get((u, lab, r), [])
            genes.append((lab, co, a[0] if len(a) == 1 else None))
            if len(a) == 1:
                need[proj[u]].add(a[0])
        plan.append((u, r, genes))
mat = {}
for p, gs in need.items():
    rows = {}
    with gzip.open(f"{DR}/raw/xena/TCGA-{p}.star_fpkm.tsv.gz", "rt") as fh:
        head = fh.readline().rstrip("\n").split("\t")[1:]
        for line in fh:
            k = line[:line.index("\t")].split(".")[0]
            if k in gs:
                rows[k] = np.array(line.rstrip("\n").split("\t")[1:], dtype=float)
    sv = pd.read_csv(f"{DR}/raw/xena/TCGA-{p}.survival.tsv.gz", sep="\t", dtype=str)
    samples = sorted(s for s in head if s[13:15] == "01")
    first = {}
    for s in samples:
        first.setdefault(s[:12], s)
    keep = [head.index(s) for s in first.values()]
    sv = sv.set_index("sample")
    mat[p] = (rows, keep, [s for s in first.values()], sv)
    print(p, len(rows), "of", len(gs), "patients", len(keep), file=sys.stderr, flush=True)
out = []
for u, r, genes in plan:
    p = proj[u]
    rows, keep, names, sv = mat[p]
    found = [g for _, _, g in genes if g is not None and g in rows]
    whole = len(found) == len(genes)
    unscored = any(c == "" for _, c, _ in genes)
    hr = pv = None
    if found and not unscored:
        score = np.zeros(len(keep))
        for lab, co, g in genes:
            if g is not None and g in rows:
                score += float(co) * rows[g][keep]
        ok = [i for i, s in enumerate(names) if s in sv.index and sv.loc[s, "OS.time"] not in ("", None)]
        t = np.array([float(sv.loc[names[i], "OS.time"]) for i in ok]); e = np.array([int(float(sv.loc[names[i], "OS"])) for i in ok])
        sc = score[ok]
        g = (sc > np.median(sc)).astype(int)
        pv = logrank(t, e, g); hr = cox_binary(t, e, g)
    out.append(dict(unit=u, stratum=strat[u], project=p, route=r, terms=len(genes), found=len(found), whole=int(whole),
                    unscored=int(unscored), hr_median=hr, p_logrank=pv,
                    worse_whole=int(bool(whole and pv is not None and pv < 0.05 and hr > 1))))
o = pd.DataFrame(out)
o.to_csv(f"{OUT}/signatures_mine_sealed.tsv", sep="\t", index=False)
print(o.to_string())
