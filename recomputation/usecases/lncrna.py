"""The uc_lncrna primer keys recomputed from the questions' primer truth and the stored answers
(docs/experiments/uc_lncrna.md, "Scoring", "Dated against undated"; no scoring function of the repository): every
sealed question of class pair scored for each route and IDTrack 0.2.0's routes (right when the answer lies within the
primers' genes, tie when it meets them in part, wrong, none); each route's right and wrong counts with a bootstrap
over papers (2,000 draws, seed 4242); the paired margin IDTrack undated minus the newest archived table and its
discordant questions; IDTrack dated against undated on all, reused (more than one reading in readings.tsv) and stable
names.

Usage: python lncrna.py [<truth file>]
With a truth file (columns unit, name, genes) the questions are scored against its genes instead of the stored
primer truth.
Reads (data root, experiments/uc_lncrna/): tables/questions.tsv, routes/answers.tsv, answers/0.2.0/answers.tsv,
routes/readings.tsv.
Writes: out/lncrna_keys_stored.tsv (key, value; "_given" in place of "_stored" with a truth file) and
out/lncrna_sealed_lines_stored.tsv (every sealed question with its outcome by route) in the group's output folder, and
prints the keys.
"""
import os, sys
import numpy as np
import pandas as pd

from common import DATA, out_folder

DR = f"{DATA}/experiments/uc_lncrna"
OUT = str(out_folder("usecases") / "out")
os.makedirs(OUT, exist_ok=True)
SEED, NB = 4242, 2000
q = pd.read_csv(f"{DR}/tables/questions.tsv", sep="\t", dtype=str, keep_default_na=False)
a = pd.concat([pd.read_csv(f"{DR}/routes/answers.tsv", sep="\t", dtype=str, keep_default_na=False),
               pd.read_csv(f"{DR}/answers/0.2.0/answers.tsv", sep="\t", dtype=str, keep_default_na=False)])
ans = {(u, n, r): frozenset(x for x in v.split("|") if x) for u, n, r, v in zip(a.unit, a.name, a.route, a.answer)}
rd = pd.read_csv(f"{DR}/routes/readings.tsv", sep="\t", dtype=str, keep_default_na=False)
nread = dict(zip(rd.name, rd.n_readings.astype(int)))

if len(sys.argv) > 1:
    given = pd.read_csv(sys.argv[1], sep="\t", dtype=str, keep_default_na=False)
    tmap = {(u, n): g for u, n, g in zip(given.unit, given.name, given.genes)}
    q["primer_genes"] = [tmap.get((u, n), "") for u, n in zip(q.unit, q.name)]
    q["primer_class"] = ["pair" if g else "" for g in q.primer_genes]
    tag = "given"
else:
    tag = "stored"

def outcome(A, T):
    if not A:
        return "none"
    if A <= T:
        return "right"
    if A & T:
        return "tie"
    return "wrong"

S = q[(q.fold == "sealed") & (q.primer_class == "pair") & (q.primer_genes != "")].copy()
B = q[(q.primer_class == "pair") & (q.primer_genes != "")].copy()
ROUTES = ["exact_target", "hgnc", "newest", "by_hand", "release_aware", "idtrack_undated", "idtrack_recorded",
          "idtrack_self_dated"]
def score(d):
    for r in ROUTES:
        d[r] = [outcome(ans.get((u, n, r), frozenset()), frozenset(t.split("|"))) for u, n, t in
                zip(d.unit, d.name, d.primer_genes)]
    return d
S = score(S); B = score(B)

def boot(units, flags, seed=SEED):
    lab, idx = np.unique(units, return_inverse=True)
    n = np.bincount(idx).astype(float)
    k = np.bincount(idx, weights=flags.astype(float))
    rng = np.random.default_rng(seed)
    v = []
    for _ in range(NB):
        j = rng.integers(0, len(lab), len(lab))
        v.append(k[j].sum() / n[j].sum())
    return np.percentile(v, [2.5, 97.5])

res = []
res.append(("uc_lncrna.primers_names", len(S))); res.append(("uc_lncrna.primers_papers", S.unit.nunique()))
for r in ROUTES:
    f = (S[r] == "right").to_numpy(); w = (S[r] == "wrong").to_numpy()
    lo, hi = boot(S.unit.to_numpy(), f)
    res.append((f"{r}:right", [int(f.sum()), round(f.mean(), 4), round(lo, 4), round(hi, 4), S.unit.nunique(),
                                int((B[r] == "right").sum()), len(B)]))
    res.append((f"{r}:wrong", [int(w.sum()), round(w.mean(), 4)]))
    res.append((f"{r}:outcomes", S[r].value_counts().to_dict()))
# paired idtrack_undated - newest
fa = (S.idtrack_undated == "right").to_numpy().astype(float); fb = (S.newest == "right").to_numpy().astype(float)
lab, idx = np.unique(S.unit.to_numpy(), return_inverse=True)
A_ = np.bincount(idx, weights=fa); B_ = np.bincount(idx, weights=fb); N_ = np.bincount(idx).astype(float)
rng = np.random.default_rng(SEED); v = []
for _ in range(NB):
    j = rng.integers(0, len(lab), len(lab)); v.append((A_[j].sum() - B_[j].sum()) / N_[j].sum())
res.append(("uc_lncrna.primers_margin_points", [round(fa.mean() - fb.mean(), 4), *np.round(np.percentile(v, [2.5, 97.5]), 4)]))
# discordant pairs idtrack vs newest
res.append(("discordant idtrack_right_newest_not", int(((S.idtrack_undated == "right") & (S.newest != "right")).sum())))
res.append(("discordant newest_right_idtrack_not", int(((S.idtrack_undated != "right") & (S.newest == "right")).sum())))
# dated against undated: all, reused
S["reused"] = S.name.map(lambda x: nread.get(x, 0) > 1)
for cls, d in (("all", S), ("reused", S[S.reused]), ("stable", S[~S.reused])):
    res.append((f"dated:{cls}", dict(questions=len(d), undated_right=int((d.idtrack_undated == "right").sum()),
                                     dated_right=int((d.idtrack_self_dated == "right").sum()),
                                     undated_wrong=int((d.idtrack_undated == "wrong").sum()),
                                     dated_wrong=int((d.idtrack_self_dated == "wrong").sum()),
                                     dated_none=int((d.idtrack_self_dated == "none").sum()),
                                     dated_tie=int((d.idtrack_self_dated == "tie").sum()))))
pd.DataFrame(res, columns=["key", "mine"]).to_csv(f"{OUT}/lncrna_keys_{tag}.tsv", sep="\t", index=False)
S.to_csv(f"{OUT}/lncrna_sealed_lines_{tag}.tsv", sep="\t", index=False)
for r in res:
    print(*r, sep="\t")
