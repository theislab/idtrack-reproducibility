"""The uc_gwas, fig3.places and names.byhand_margin_word values from the per-unit outcomes of gwas.py: the sealed
half's changed units and papers, each route's share within 1 Mb with a bootstrap over papers (2,000 draws, seed 7771),
the paired margin IDTrack dated minus the recipe, the far answers of each side, the committee's first and last year,
its trend over the paper's year (least-squares slope, 1,000 paper draws), the clone-based papers read whole; and a few
extra outcomes (the ceiling of approved symbols, each route's outcome counts and its share by the nearest-gene truth).

Usage: python gwas_keys.py
Reads: out/gwas_units.tsv.gz in the group's output folder (written by gwas.py).
Writes: out/gwas_keys.tsv (key, value, how; column "mine" holds the value) and prints the same rows.
"""
import os, sys
import numpy as np
import pandas as pd

from common import out_folder

OUT = str(out_folder("usecases") / "out")
os.makedirs(OUT, exist_ok=True)
SEEN = {"15761122", "16252231"}
SEED, NB = 7771, 2000
df = pd.read_csv(f"{OUT}/gwas_units.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
RIGHT = {"on", "nearest", "near"}

def scope(d, s):
    if s == "open":
        return d[d.held_out == "0"]
    sealed = d[(d.held_out == "1") & (~d.pmid.isin(SEEN))]
    return sealed if s == "sealed" else pd.concat([d[d.held_out == "0"], sealed])

def boot_share(pm, flag, seed=SEED, nb=NB):
    papers, idx = np.unique(pm, return_inverse=True)
    k = np.bincount(idx, weights=flag.astype(float), minlength=len(papers))
    n = np.bincount(idx, minlength=len(papers)).astype(float)
    rng = np.random.default_rng(seed)
    out = np.empty(nb)
    for i in range(nb):
        j = rng.integers(0, len(papers), len(papers))
        out[i] = k[j].sum() / n[j].sum()
    return np.percentile(out, [2.5, 97.5])

def boot_diff(pm, fa, fb, seed=SEED, nb=NB):
    papers, idx = np.unique(pm, return_inverse=True)
    a = np.bincount(idx, weights=fa.astype(float), minlength=len(papers))
    b = np.bincount(idx, weights=fb.astype(float), minlength=len(papers))
    n = np.bincount(idx, minlength=len(papers)).astype(float)
    rng = np.random.default_rng(seed)
    out = np.empty(nb)
    for i in range(nb):
        j = rng.integers(0, len(papers), len(papers))
        out[i] = (a[j].sum() - b[j].sum()) / n[j].sum()
    return np.percentile(out, [2.5, 97.5])

res = []
def put(key, val, how):
    res.append((key, val, how))

S = scope(df, "sealed"); B = scope(df, "both"); O = scope(df, "open")
ch = S[S.changed == "1"]; chB = B[B.changed == "1"]; chO = O[O.changed == "1"]
put("uc_gwas.names", len(ch), "sealed changed units")
put("uc_gwas.papers", ch.pmid.nunique(), "their papers")
for key, r in (("committee", "committee"), ("idtrack", "idtrack_date"), ("recipe", "composite"),
               ("idtrack_undated", "idtrack_none")):
    f = ch[r].isin(RIGHT).to_numpy()
    lo, hi = boot_share(ch.pmid.to_numpy(), f)
    fb = chB[r].isin(RIGHT).to_numpy()
    put(f"uc_gwas.{key}_share", [round(f.mean(), 6), round(lo, 4), round(hi, 4), ch.pmid.nunique(), int(f.sum()), len(f), int(fb.sum()), len(fb)],
        "share within 1 Mb, my bootstrap 2000 over papers seed 7771")
    fo = chO[r].isin(RIGHT).to_numpy()
    put(f"open:{key}_share", [round(fo.mean(), 6), int(fo.sum()), len(fo), chO.pmid.nunique()], "open half, same")
# paired
fa = ch["idtrack_date"].isin(RIGHT).to_numpy(); fb = ch["composite"].isin(RIGHT).to_numpy()
lo, hi = boot_diff(ch.pmid.to_numpy(), fa, fb)
put("uc_gwas.margin_points", [round(fa.mean() - fb.mean(), 6), round(lo, 4), round(hi, 4), ch.pmid.nunique()], "paired diff")
# harm: single answer far where the other was right (within 1Mb) or answered nothing
ia, ib = ch["idtrack_date"], ch["composite"]
put("uc_gwas.idtrack_far", int(((ia == "far") & (ib.isin(RIGHT) | (ib == "none"))).sum()), "idtrack far where recipe within 1Mb or none")
put("uc_gwas.recipe_far", int(((ib == "far") & (ia.isin(RIGHT) | (ia == "none"))).sum()), "recipe far where idtrack within 1Mb or none")
# variants of harm: other definition (right = on/nearest)
put("alt:idtrack_far_strict", int(((ia == "far") & (ib.isin({"on", "nearest"}) | (ib == "none"))).sum()), "right=nearest")
# years (committee, sealed changed)
for key, y in (("first", "2007"), ("last", "2019")):
    d = ch[ch.year == y]
    f = d["committee"].isin(RIGHT).to_numpy()
    lo, hi = boot_share(d.pmid.to_numpy(), f) if len(d) else (np.nan, np.nan)
    dB = chB[chB.year == y]
    put(f"uc_gwas.committee_{key}_year_share", [round(f.mean(), 6), round(lo, 4), round(hi, 4), d.pmid.nunique(), int(f.sum()), len(f), int(dB["committee"].isin(RIGHT).sum()), len(dB)], f"year {y}")
# trend: LS slope of unit outcome over paper year, bootstrap papers
def slope(yr, f):
    if np.unique(yr).size < 2:
        return np.nan
    return np.polyfit(yr, f, 1)[0]
d = ch[ch.year != ""]
yr = d.year.astype(float).to_numpy(); f = d["committee"].isin(RIGHT).to_numpy().astype(float)
s0 = slope(yr, f)
papers, idx = np.unique(d.pmid.to_numpy(), return_inverse=True)
groups = [np.where(idx == i)[0] for i in range(len(papers))]
rng = np.random.default_rng(SEED); draws = []
for _ in range(1000):
    j = rng.integers(0, len(papers), len(papers))
    sel = np.concatenate([groups[i] for i in j])
    draws.append(slope(yr[sel], f[sel]))
draws = np.array(draws); draws = draws[~np.isnan(draws)]
put("uc_gwas.committee_trend_points", [round(s0, 7), round(np.percentile(draws, 2.5), 5), round(np.percentile(draws, 97.5), 5), len(papers), int((ch.year == "").sum())], "slope per year, 1000 draws")
# papers with clone names: every unit answered
cl = ch[ch.kind == "clone"]
put("uc_gwas.papers_clone_based", cl.pmid.nunique(), "sealed papers with changed clone units")
for key, r in (("today", "committee"), ("idtrack", "idtrack_date")):
    ans = cl.groupby("pmid")[r + "_n"].apply(lambda s: (s.astype(int) > 0).all())
    put(f"uc_gwas.papers_all_read_{key}", int(ans.sum()), "papers whose every clone unit answered")
# extra: approved ceiling and ties
ap = S[S.changed == "0"]
put("extra:approved_exact_1mb_sealed", round(ap["exact"].isin(RIGHT).mean(), 4), "ceiling: approved symbols read exactly, within 1Mb")
put("extra:approved_exact_nearest_sealed", round(ap["exact"].isin({"on", "nearest"}).mean(), 4), "ceiling nearest")
for r in ("idtrack_date", "composite", "committee", "idtrack_none", "release_aware", "archive_nearest", "idtrack_self", "ncbi_today"):
    vc = ch[r].value_counts().to_dict()
    put(f"extra:sealed_changed_outcomes:{r}", vc, "")
    put(f"extra:sealed_changed_nearest:{r}", round(ch[r].isin({"on", "nearest"}).mean(), 4), "nearest truth")
pd.DataFrame(res, columns=["key", "mine", "how"]).to_csv(f"{OUT}/gwas_keys.tsv", sep="\t", index=False)
for r in res:
    print(*r, sep="\t")
