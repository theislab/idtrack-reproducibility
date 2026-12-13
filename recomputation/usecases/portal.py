"""The portal keys recomputed (human, schema 7.0, sealed half) from the truth table (record tiers, place) and IDTrack
0.2.0's stored answers (docs/experiments/portal.md, "Scoring"; no scoring function of the repository). Judged by
place: right when the single answer is the one gene holding at least half the old model's exonic bases (place_one);
another gene when a single answer differs from it (or the place holds no gene / is undecided and an answer is given
and differs from every gene at the place); a tie is no answer. Four readers are judged: IDTrack inferred and recorded,
the record walked in tiers (gene-level successors in the target, else the transcript and translation tier) and the
portal's own rule (renamed_to); the paired differences IDTrack minus the portal and minus the walk are bootstrapped
over lineages (2,000 draws, seed 99).

Usage: python portal.py
Reads (data root, experiments/portal/derived/): truth_homo_sapiens.tsv, answers_0.2.0_homo_sapiens.tsv.
Writes: out/portal_lines.tsv in the group's output folder (every removed id of schema 7.0 with each reader's answer and
judgement); the counts, the paired differences and the disagreements of IDTrack and the walk on standard output.
"""
import os
import numpy as np, pandas as pd

from common import DATA, out_folder

R = f"{DATA}/experiments/portal"
OUT = str(out_folder("usecases") / "out")
os.makedirs(OUT, exist_ok=True)
t = pd.read_csv(f"{R}/derived/truth_homo_sapiens.tsv", sep="\t", dtype=str, keep_default_na=False)
t = t[t.migration == "schema_7_0"].copy()
a = pd.read_csv(f"{R}/derived/answers_0.2.0_homo_sapiens.tsv", sep="\t", dtype=str, keep_default_na=False)
a = a[a.migration == "schema_7_0"]
inf = a[a["mode"] == "inferred"].set_index("feature_id")
rec = a[a["mode"] == "recorded"].set_index("feature_id")
def one(x):
    g = [y for y in x.replace("|", " ").replace(";", " ").split() if y]
    return g[0] if len(set(g)) == 1 else ("TIE" if g else "")
t["ans_idtrack"] = t.feature_id.map(lambda f: one(inf.best.get(f, "")) if f in inf.index else "MISSING")
t["ans_idtrack_rec"] = t.feature_id.map(lambda f: one(rec.best.get(f, "")) if f in rec.index else "MISSING")
# the record walked in tiers: gene-level successors in the target, else transcript/translation tier
def walk(r):
    g = r.record_successors_target or ""
    gs = [y for y in g.replace("|", " ").replace(";", " ").split() if y]
    if not gs:
        gs = [y for y in r.tx_successors.replace("|", " ").replace(";", " ").split() if y]
    return gs[0] if len(set(gs)) == 1 else ("TIE" if gs else "")
t["ans_walk"] = t.apply(walk, axis=1)
t["ans_portal"] = t.renamed_to
def by_place(ans, r):
    placeset = {x.split(":")[0] for x in r.place_genes.split(";") if x}
    if ans in ("", "TIE"):
        return "lost" if r.place_class == "place_one" else ("none_right" if r.place_class == "place_none" else "undecided_none")
    if r.place_class == "place_one":
        if ans == r.place_gene:
            return "right_by_place"
        return "other_gene_at_place" if ans in placeset else "elsewhere"
    if r.place_class == "place_none":
        return "elsewhere"
    return "at_place_undecided" if ans in placeset else "elsewhere"
for p in ("idtrack", "idtrack_rec", "walk", "portal"):
    t[f"j_{p}"] = [by_place(x, r) for x, r in zip(t[f"ans_{p}"], t.itertuples())]
seen = {"ENSG00000204628"}
S = t[(t.fold == "sealed") & (~t.lineage_unit.isin(seen))]
print("sealed ids", len(S), "lineages", S.lineage_unit.nunique(), "seen-left", int(((t.fold == "sealed") & t.lineage_unit.isin(seen)).sum()))
for p in ("idtrack", "idtrack_rec", "walk", "portal"):
    print(p, S[f"j_{p}"].value_counts().to_dict())
print("removed", len(t), "merged", int((t.record_class == "merged_into_present").sum()))
# paired differences with bootstrap over lineages
def bdiff(a, b, seed=99, nb=2000):
    fa = (S[f"j_{a}"] == "right_by_place").to_numpy(float); fb = (S[f"j_{b}"] == "right_by_place").to_numpy(float)
    lab, idx = np.unique(S.lineage_unit.to_numpy(), return_inverse=True)
    A = np.bincount(idx, weights=fa); B = np.bincount(idx, weights=fb); N = np.bincount(idx).astype(float)
    rng = np.random.default_rng(seed); v = []
    for _ in range(nb):
        j = rng.integers(0, len(lab), len(lab)); v.append((A[j].sum() - B[j].sum()) / N[j].sum())
    return round(fa.mean() - fb.mean(), 4), np.round(np.percentile(v, [2.5, 97.5]), 4), len(lab)
print("idtrack-portal", bdiff("idtrack", "portal")); print("idtrack-walk", bdiff("idtrack", "walk"))
print("disagreements idtrack vs walk:"); d = S[S.j_idtrack != S.j_walk]
print(d[["feature_id", "name", "record_class", "place_class", "place_gene", "ans_idtrack", "ans_walk", "j_idtrack", "j_walk"]].to_string())
print("open idtrack", t[t.fold == "open"].j_idtrack.value_counts().to_dict())
print("open walk", t[t.fold == "open"].j_walk.value_counts().to_dict())
t.to_csv(f"{OUT}/portal_lines.tsv", sep="\t", index=False)
