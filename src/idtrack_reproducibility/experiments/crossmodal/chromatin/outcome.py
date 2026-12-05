"""The outcome of the task `chromatin` with a truth by the data, and the genes NCBI pairs with nothing, for one
version of IDTrack.

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.chromatin.outcome <label>

Reads the gene scores and the RNA summed over groups of cells (`gene_scores.py`), and every route's answer per unit
as scored (`scores/<label>/chromatin/lines.tsv.gz`: answers cut to the RNA reference's genes). A route **pairs** an
annotation gene's score with an RNA gene where its answer is one gene. A pair is **judged** where both the score and
the RNA vary across the groups; its value is Spearman's correlation across the groups. Only the human annotation has
same-cell data. The fold: every table that holds a route is written for the open half, the sealed half without the
units seen and both (`half`; `fold.halves`, with `judged_units` and `left_out_seen`); the rows of IDTrack's readings
on the sealed half and on both lie in each table's sealed twin `<table>_sealed.tsv` (`common.write_halves`).

Writes into `scores/<label>/chromatin/`:

- `outcome_routes.tsv`: per route and half, the genes paired, judged, and the correlation's quartiles and mean;
- `outcome_differences.tsv`: per IDTrack reading against the coalesced routes and the usual route, and half: the
  genes both pair to different RNA genes (each pairing's median correlation, and how often IDTrack's is the higher),
  the genes only one pairs (their pairs' median correlation);
- `outcome_controls.tsv`: the instrument (both halves; no IDTrack): each decided gene's score against its truth's RNA,
  against a random RNA gene's (seed 20261130), and against the RNA of the nearest other reference gene (by the
  distance between the genes' midpoints on the same chromosome);
- `outcome_features.tsv`: the dataset's variable RNA genes (the integration's features) that are the truth of a unit
  of the half: per route and half, how many are paired with their own gene's score, how many with none, and how many
  with another gene's score;
- `ncbi_unpaired.tsv`: the units the truth decides whose NCBI gene id NCBI's own record pairs with no RNA gene: every
  route's classes there per half (IDTrack against Ensembl's table of the RNA's release), a column for every class of
  `common.CLASSES`.
"""
import json
import sys

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.chromatin import fetch as F
from idtrack_reproducibility.experiments.crossmodal.chromatin import gene_scores as GS
from idtrack_reproducibility.experiments.crossmodal.chromatin import units as U

TASK = "chromatin"
SEED, MIN_GROUP = 20261130, 20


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

    lines = lines.reset_index(drop=True)
    lines["one"] = [a if a and "|" not in a else "" for a in lines["answer"]]
    lines["rho"] = [rho(r, g) if g else None for r, g in zip(lines["row"], lines["one"])]
    masks, left = C.half_masks(lines)
    roles = C.roles(TASK)
    out, diffs = [], []
    for (route, role), d in lines.groupby(["route", "role"]):
        cell = np.zeros(len(lines), dtype=bool)
        cell[d.index] = True
        for half in FO.HALVES:
            h = lines[cell & masks[half]]
            v = h["rho"].dropna()
            out.append(dict(route=route, role=role, half=half, units=len(h), paired=int((h["one"] != "").sum()),
                            several=int(h["answer"].str.contains("|", regex=False).sum()), **describe(v),
                            judged_units=int(h.loc[h["rho"].notna(), "unit"].nunique()),
                            left_out_seen=0 if half == "open" else C.left_out(lines, cell, left)))
    for half in FO.HALVES:
        op = lines[masks[half]]
        unit = dict(zip(op["row"], op["unit"]))
        w1 = op.pivot_table(index="row", columns="route", values="one", aggfunc="first")
        w2 = op.pivot_table(index="row", columns="route", values="rho", aggfunc="first")
        for a in [r for r, ro in roles.items() if ro in C.IDT_ROLES]:
            for b in [r for r, ro in roles.items() if ro in ("coalesced", "coalesced_other", "usual")]:
                if a not in w1 or b not in w1:
                    continue
                both = (w1[a] != "") & (w1[b] != "") & (w1[a] != w1[b])
                x = w2.loc[both, [a, b]].dropna()
                only_a = w2.loc[(w1[a] != "") & (w1[b] == ""), a].dropna()
                only_b = w2.loc[(w1[b] != "") & (w1[a] == ""), b].dropna()
                pair = (lines["route"].isin((a, b))).to_numpy()
                diffs.append(dict(idtrack=a, other=b, other_role=roles[b], half=half, differ=int(both.sum()),
                                  differ_judged=len(x),
                                  median_idtrack=float(x[a].median()) if len(x) else np.nan,
                                  median_other=float(x[b].median()) if len(x) else np.nan,
                                  idtrack_higher=int((x[a] > x[b]).sum()), other_higher=int((x[b] > x[a]).sum()),
                                  only_idtrack=int(((w1[a] != "") & (w1[b] == "")).sum()),
                                  only_idtrack_judged=len(only_a),
                                  only_idtrack_median=float(only_a.median()) if len(only_a) else np.nan,
                                  only_other=int(((w1[b] != "") & (w1[a] == "")).sum()),
                                  only_other_judged=len(only_b),
                                  only_other_median=float(only_b.median()) if len(only_b) else np.nan,
                                  judged_units=len({unit[r] for r in list(x.index) + list(only_a.index) +
                                                    list(only_b.index)}),
                                  left_out_seen=0 if half == "open" else C.left_out(lines, pair, left)))
    out, diffs = pd.DataFrame(out), pd.DataFrame(diffs)
    C.write_halves(out, C.scores(label, TASK, "outcome_routes.tsv"), out["role"].isin(C.IDT_ROLES).to_numpy(),
                   organisms=[GS.ORG] * len(out))
    C.write_halves(diffs, C.scores(label, TASK, "outcome_differences.tsv"), np.ones(len(diffs), dtype=bool),
                   organisms=[GS.ORG] * len(diffs))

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
    umasks, uleft = C.half_masks(units.reset_index())
    is_feature = (units["truth_status"] == "decided").to_numpy() & units["truth"].isin(hv).to_numpy()
    feats = []
    for half in FO.HALVES:
        opu = units[is_feature & umasks[half]]
        op = lines[masks[half]]
        for route, d in op.groupby("route"):
            d = d.set_index("row")
            own = {u["truth"] for row, u in opu.iterrows() if row in d.index and d.at[row, "one"] == u["truth"]}
            onto = {g for row, g in zip(d.index, d["one"]) if g in hv and g not in own
                    and (row not in units.index or units.at[row, "truth"] != g)}
            feats.append(dict(route=route, role=roles.get(route, ""), half=half, features=opu["truth"].nunique(),
                              with_own_score=len(own), without=opu["truth"].nunique() - len(own),
                              paired_with_another_score=len(onto), judged_units=int(opu["unit"].nunique()),
                              left_out_seen=0 if half == "open" else
                              int(units.loc[is_feature & uleft, "unit"].nunique())))
    feats = pd.DataFrame(feats)
    C.write_halves(feats, C.scores(label, TASK, "outcome_features.tsv"),
                   feats["role"].isin(C.IDT_ROLES).to_numpy() if len(feats) else [],
                   organisms=[GS.ORG] * len(feats))

    # the genes NCBI's own record pairs with nothing (both annotations)
    allines = C.read_tsv(C.scores(label, TASK, "lines.tsv.gz")).reset_index(drop=True)
    t = unpaired(allines)
    all_units = C.read_tsv(C.tables(TASK, "units.tsv.gz"))
    C.write_halves(t, C.scores(label, TASK, "ncbi_unpaired.tsv"),
                   t["route"].isin([r for r, ro in roles.items() if ro in C.IDT_ROLES]).to_numpy() if len(t) else [],
                   organisms=t["table"].map(C.organisms_of(all_units)) if len(t) else None)
    print(out[out["half"] == "open"].to_string())
    print(diffs[diffs["half"] == "open"].to_string())
    print({k: describe(v) for k, v in ctl.items()})
    print(feats[feats["half"] == "open"].to_string() if len(feats) else "")
    print(t[t["half"] == "open"].to_string() if len(t) else "")


def unpaired(allines):
    """Per table, route and half: the classes of the units the truth decides whose NCBI gene id NCBI's own record
    (`ncbi_record`) pairs with no RNA gene, with the units judged and the units left out as seen. The classes are the
    columns of `common.CLASSES`, in its order and as integers, whatever classes the rows hold, so that a class only
    the sealed half holds adds no column to the open half's rows."""
    masks, left = C.half_masks(allines)
    nc = allines[(allines["route"] == "ncbi_record") & (allines["answer"] == "")][["table", "row"]]
    keys = pd.MultiIndex.from_frame(nc)
    on = pd.MultiIndex.from_frame(allines[["table", "row"]]).isin(keys) & \
        ~allines["class"].isin(("undecided",)).to_numpy()
    rows = []
    for half in FO.HALVES:
        sub = allines[on & masks[half]]
        for (table, route), g in sub.groupby(["table", "route"]):
            cell = on & (allines["table"] == table).to_numpy() & (allines["route"] == route).to_numpy()
            counts = g["class"].value_counts()
            unknown = sorted(set(counts.index) - set(C.CLASSES))
            if unknown:
                raise ValueError(f"classes outside common.CLASSES: {unknown}")
            rows.append(dict(table=table, route=route, half=half, **{c: int(counts.get(c, 0)) for c in C.CLASSES},
                             judged_units=int(g["unit"].nunique()),
                             left_out_seen=0 if half == "open" else C.left_out(allines, cell, left)))
    return pd.DataFrame(rows, columns=["table", "route", "half", *C.CLASSES, "judged_units", "left_out_seen"])


if __name__ == "__main__":
    main()
