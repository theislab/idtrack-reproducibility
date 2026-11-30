"""The outcome of the task `chromatin` with a truth by the data, and the genes NCBI pairs with nothing, for one
version of IDTrack.

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.chromatin.outcome <label>

Reads the gene scores and the RNA summed over groups of cells (`gene_scores.py`), and every route's answer per unit
as scored (`scores/<label>/chromatin/lines.tsv.gz`: answers cut to the RNA reference's genes; IDTrack's answers blank
on the sealed half). A route **pairs** an annotation gene's score with an RNA gene where its answer is one gene. A
pair is **judged** where both the score and the RNA vary across the groups; its value is Spearman's correlation across
the groups. Only the human annotation has same-cell data. The fold: every comparison is on the open half; the routes
without IDTrack are also given on every unit.

Writes into `scores/<label>/chromatin/`:

- `outcome_routes.tsv`: per route and half, the genes paired, judged, and the correlation's quartiles and mean;
- `outcome_differences.tsv`: per IDTrack reading against the coalesced routes and the usual route (open half): the
  genes both pair to different RNA genes (each pairing's median correlation, and how often IDTrack's is the higher),
  the genes only one pairs (their pairs' median correlation);
- `outcome_controls.tsv`: the instrument (both halves; no IDTrack): each decided gene's score against its truth's RNA,
  against a random RNA gene's (seed 20261130), and against the RNA of the nearest other reference gene (by the
  distance between the genes' midpoints on the same chromosome);
- `outcome_features.tsv`: the dataset's variable RNA genes (the integration's features) that are the truth of an open
  unit: per route, how many are paired with their own gene's score, how many with none, and how many with another
  gene's score;
- `ncbi_unpaired.tsv`: the open units the truth decides whose NCBI gene id NCBI's own record pairs with no RNA gene:
  every route's classes there (IDTrack against Ensembl's table of the RNA's release).
"""
import json
import sys

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.chromatin import fetch as F
from idtrack_reproducibility.experiments.crossmodal.chromatin import gene_scores as GS
from idtrack_reproducibility.experiments.crossmodal.chromatin import units as U

TASK = "chromatin"
SEED, MIN_GROUP = 20261130, 20
IDT = ("idtrack", "idtrack_dated", "idtrack_recorded", "idtrack_extra")


def zrank(M):
    r = np.apply_along_axis(rankdata, 1, M)
    r = r - r.mean(axis=1, keepdims=True)
    n = np.linalg.norm(r, axis=1, keepdims=True)
    var = n[:, 0] > 0
    n[n == 0] = 1
    return r / n, var


def describe(v):
    v = np.asarray(v, dtype=float)
    if not len(v):
        return dict(judged=0, q25=np.nan, median=np.nan, q75=np.nan, mean=np.nan)
    return dict(judged=len(v), q25=float(np.quantile(v, 0.25)), median=float(np.median(v)),
                q75=float(np.quantile(v, 0.75)), mean=float(v.mean()))


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 1:
        sys.exit(__doc__)
    label = argv[0]
    table = F.ANNOTATIONS[GS.ORG]
    units = C.read_tsv(C.tables(TASK, "units.tsv.gz"))
    units = units[units["table"] == table].set_index("row")
    lines = C.read_tsv(C.scores(label, TASK, "lines.tsv.gz"))
    lines = lines[lines["table"] == table]
    sc = np.load(C.tables(TASK, "outcome_scores.npz"), allow_pickle=True)
    rn = np.load(C.tables(TASK, "outcome_rna.npz"), allow_pickle=True)
    meta = json.load(open(C.tables(TASK, "outcome_meta.json")))
    big = np.array(meta["group_sizes"]) >= MIN_GROUP  # groups of too few cells are too noisy to judge by
    ZS, vs = zrank(sc["scores"][:, big])
    ZR, vr = zrank(rn["rna"][:, big])
    srow = {str(r): i for i, r in enumerate(sc["rows"])}
    rrow = {g: i for i, g in enumerate(rn["ids"])}

    def rho(row, gene):
        i, j = srow.get(row), rrow.get(gene)
        if i is None or j is None or not (vs[i] and vr[j]):
            return None
        return float(ZS[i] @ ZR[j])

    lines["one"] = [a if a and "|" not in a else "" for a in lines["answer"]]
    lines["rho"] = [rho(r, g) if g else None for r, g in zip(lines["row"], lines["one"])]
    out = []
    for (route, role), d in lines.groupby(["route", "role"]):
        for half, h in (("open", d[d["fold"] == "open"]), ("all", d)):
            if half == "all" and role in IDT:
                continue
            v = h["rho"].dropna()
            out.append(dict(route=route, role=role, half=half, units=len(h), paired=int((h["one"] != "").sum()),
                            several=int(h["answer"].str.contains("|", regex=False).sum()), **describe(v)))
    C.write_tsv(pd.DataFrame(out), C.scores(label, TASK, "outcome_routes.tsv"))

    op = lines[lines["fold"] == "open"]
    w1 = op.pivot_table(index="row", columns="route", values="one", aggfunc="first")
    w2 = op.pivot_table(index="row", columns="route", values="rho", aggfunc="first")
    roles = C.roles(TASK)
    diffs = []
    for a in [r for r, ro in roles.items() if ro in IDT]:
        for b in [r for r, ro in roles.items() if ro in ("coalesced", "coalesced_other", "usual")]:
            both = (w1[a] != "") & (w1[b] != "") & (w1[a] != w1[b])
            x = w2.loc[both, [a, b]].dropna()
            only_a = w2.loc[(w1[a] != "") & (w1[b] == ""), a].dropna()
            only_b = w2.loc[(w1[b] != "") & (w1[a] == ""), b].dropna()
            diffs.append(dict(idtrack=a, other=b, other_role=roles[b], differ=int(both.sum()), differ_judged=len(x),
                              median_idtrack=float(x[a].median()) if len(x) else np.nan,
                              median_other=float(x[b].median()) if len(x) else np.nan,
                              idtrack_higher=int((x[a] > x[b]).sum()), other_higher=int((x[b] > x[a]).sum()),
                              only_idtrack=int(((w1[a] != "") & (w1[b] == "")).sum()),
                              only_idtrack_judged=len(only_a),
                              only_idtrack_median=float(only_a.median()) if len(only_a) else np.nan,
                              only_other=int(((w1[b] != "") & (w1[a] == "")).sum()),
                              only_other_judged=len(only_b),
                              only_other_median=float(only_b.median()) if len(only_b) else np.nan))
    C.write_tsv(pd.DataFrame(diffs), C.scores(label, TASK, "outcome_differences.tsv"))

    # the instrument: both halves, no IDTrack
    dec = units[units["truth_status"] == "decided"]
    g98 = C.ensembl_genes(GS.ORG, U.TARGET, primary=False).set_index("gene_id")
    ref = g98.loc[g98.index.intersection(list(rrow))]
    mid = ((ref["start"].astype(int) + ref["end"].astype(int)) // 2)
    chrom = ref["seqname"].astype(str)
    by_chr = {c: (mid[chrom == c].sort_values()) for c in chrom.unique()}
    rng = np.random.default_rng(SEED)
    variable = [g for g, j in rrow.items() if vr[j]]
    ctl = {"truth": [], "random": [], "nearest_other": []}
    for row, u in dec.iterrows():
        t = u["truth"]
        r_t = rho(row, t)
        if r_t is None:
            continue
        ctl["truth"].append(r_t)
        r_r = rho(row, variable[int(rng.integers(len(variable)))])
        if r_r is not None:
            ctl["random"].append(r_r)
        if t in mid.index:
            m = by_chr[chrom[t]]
            dist = (m - mid[t]).abs().drop(index=t)
            if len(dist):
                r_n = rho(row, dist.idxmin())
                if r_n is not None:
                    ctl["nearest_other"].append(r_n)
    C.write_tsv(pd.DataFrame([dict(pairing=k, **describe(v)) for k, v in ctl.items()]),
                C.scores(label, TASK, "outcome_controls.tsv"))

    # the integration's features
    hv = set(meta["variable_genes"])
    opu = units[(units["fold"] == "open") & (units["truth_status"] == "decided") & units["truth"].isin(hv)]
    feats = []
    for route, d in op.groupby("route"):
        d = d.set_index("row")
        own = {u["truth"] for row, u in opu.iterrows() if row in d.index and d.at[row, "one"] == u["truth"]}
        onto = {g for row, g in zip(d.index, d["one"]) if g in hv and g not in own
                and (row not in units.index or units.at[row, "truth"] != g)}
        feats.append(dict(route=route, role=roles.get(route, ""), features=opu["truth"].nunique(),
                          with_own_score=len(own), without=opu["truth"].nunique() - len(own),
                          paired_with_another_score=len(onto)))
    C.write_tsv(pd.DataFrame(feats), C.scores(label, TASK, "outcome_features.tsv"))

    # the genes NCBI's own record pairs with nothing (both annotations, open half)
    allines = C.read_tsv(C.scores(label, TASK, "lines.tsv.gz"))
    allines = allines[allines["fold"] == "open"]
    nc = allines[(allines["route"] == "ncbi_record") & (allines["answer"] == "")][["table", "row"]]
    sub = allines.merge(nc, on=["table", "row"])
    sub = sub[~sub["class"].isin(("undecided",))]
    t = sub.groupby(["table", "route", "class"]).size().unstack(fill_value=0).reset_index()
    C.write_tsv(t, C.scores(label, TASK, "ncbi_unpaired.tsv"))
    print(pd.DataFrame(out)[lambda d: d["half"] == "open"].to_string())
    print(pd.DataFrame(diffs).to_string())
    print({k: describe(v) for k, v in ctl.items()})
    print(pd.DataFrame(feats).to_string())
    print(t.to_string())


if __name__ == "__main__":
    main()
