"""The statements of experiments `record` and `joins`, read back from their tables (docs/experiments/record.md,
"Facts"): each count with its total, its Wilson interval and the table it comes from.

**Halves.** The statements of IDTrack's answers (`agree` and the joins' parts) are read per half (`fold`: `open`,
`sealed`, `both`; the agreement also `sealed_strict`, the stricter row), every route of a joins' part on the stratum
of its half (`fold:<half>`), and written twice (`stricter.split`): `facts_<label>_<part>.tsv` holds the rows of the
routes that read one source on every half and the rows of IDTrack's and the composed routes (`joins.pairs.sealed`) of
the open half, and its sealed twin `facts_<label>_<part>_sealed.tsv` their rows of the halves held out
(`fold.held_out`).

Usage: python -m idtrack_reproducibility.experiments.record.facts --organism <o> --label <IDTrack's version label>

Writes `experiments/record/<organism>/facts_<label>_<part>.tsv` (cohorts, events, census, churn, studied_changed, agree,
joins_safety, joins_named, joins_alone, joins_curve, joins_margin, joins_table), the twins of agree and the joins'
parts but `alone`, and prints a digest (IDTrack's agreement of the open half only).
"""
import argparse
import glob
import os

import pandas as pd

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import stricter as ST
from idtrack_reproducibility.experiments.joins import pairs as JP
from idtrack_reproducibility.experiments.record import history as HI
from idtrack_reproducibility.harness import harness_lib as H
from idtrack_reproducibility.target import TARGET

NAMED_PAIRS = ((75, 84), (84, 93), (93, 98), (98, 110), (75, 98), (84, 98), (93, 110), (98, TARGET), (110, TARGET),
               (75, TARGET))
GENE_TIER = ("replaced_one_to_one", "replaced_merged", "replaced_split")


def wil(n, t):
    lo, hi = H.wilson(n, t) if t else (float("nan"), float("nan"))
    return round(n / t, 5) if t else None, round(lo, 5), round(hi, 5)


def cohorts(h_rels, assemblies, dates):
    """The cohorts read: the first release, the first of the last assembly, the releases nearest to 5 and 10 years
    before the target, and the release just before the target (`last_step`: the last step into it)."""
    rels = [r for r in h_rels if r < HI.TARGET]
    last_asm = assemblies.get(HI.TARGET)
    out = {"first": rels[0], "first_of_assembly": min(r for r in rels if assemblies.get(r) == last_asm),
           ST.LAST_STEP: ST.release_before(rels, HI.TARGET)}
    t = dates.get(HI.TARGET, (None,))[0]
    for y in (5, 10):
        if t:
            cand = [(abs((t - dates[r][0]).days / 365.25 - y), r) for r in rels if r in dates]
            out[f"{y}_years"] = min(cand)[1]
    return out


def part_cohorts(d, which):
    f = pd.read_csv(os.path.join(d, "fates_summary.tsv"), sep="\t")
    ids = pd.read_csv(os.path.join(d, "fates_ids.tsv.gz"), sep="\t", dtype=str, keep_default_na=False, usecols=["release", "region", "group", "fate",
                                                                               "place", "name_class"])
    rows = []
    for label, R in which.items():
        for unit, strata in (("gene_id", ("all", "group:protein_coding", "names:named", "studied:top1000",
                                          "studied:pubs_gt100", "region:par_x", "region:par_y", "region:patch_fix",
                                          "region:patch_novel", "region:hap")),
                             ("symbol", ("all", "protein_coding|names:named", "names:placeholder",
                                         "named|studied:top1000", "named|studied:pubs_gt100"))):
            for st in strata:
                x = f[(f.release == R) & (f.unit == unit) & (f.stratum == st)]
                for _, r in x.iterrows():
                    rows.append(dict(cohort=label, release=R, date=r.date, unit=unit, stratum=st, fate=r.fate, n=r.n,
                                     total=r.total, share=r.share, lo=r.lo, hi=r.hi))
                if unit == "gene_id" and not x.empty:
                    tot = int(x.total.iloc[0])
                    g = int(x[x.fate.isin(GENE_TIER)].n.sum())
                    rows.append(dict(cohort=label, release=R, date=x.date.iloc[0], unit=unit, stratum=st,
                                     fate="replaced_gene_record", n=g, total=tot, **dict(zip(("share", "lo", "hi"), wil(g, tot)))))
        # the place split of no recorded successor (primary)
        y = ids[(ids.release == str(R)) & (ids.region == "primary")]
        for gs, z in (("all", y), ("group:protein_coding", y[y.group == "protein_coding"])):
            tot = len(z)
            for place, n in z[z.fate == "no_recorded_successor"].place.value_counts().items():
                rows.append(dict(cohort=label, release=R, date="", unit="gene_id", stratum=gs,
                                 fate=f"no_recorded_successor:{place}", n=int(n), total=tot,
                                 **dict(zip(("share", "lo", "hi"), wil(int(n), tot)))))
    return pd.DataFrame(rows)


def part_events(d):
    e = pd.read_csv(os.path.join(d, "events_per_release.tsv"), sep="\t")
    tot = e.retired_for_good.sum()
    e = e.sort_values("retired_for_good", ascending=False)
    e["cum_share"] = (e.retired_for_good.cumsum() / tot).round(4)
    e["rank"] = range(1, len(e) + 1)
    return e[["rank", "release", "previous", "date", "assembly", "assembly_change", "born", "retired",
              "retired_for_good", "retired_protein_coding", "renamed", "renamed_named_to_named",
              "renamed_placeholder_to_named", "renamed_to_unnamed", "cum_share"]]


def part_census(d):
    c = pd.read_csv(os.path.join(d, "census_symbols.tsv.gz"), sep="\t", keep_default_na=False)
    c = c[(c.name_class == "named") & (c.family_label == 0)]
    rows = []
    for gs, z in (("all", c), ("protein_coding", c[c.biotypes.str.contains("protein_coding")])):
        hp = z[(z.handover_by_place == "1") | (z.handover_by_place == 1)]
        rows += [dict(gene_set=gs, measure="named symbols, two or more lineages by record", n=len(z)),
                 dict(gene_set=gs, measure="... of which passed from one lineage to another (record)",
                      n=int((z.handover.astype(int) == 1).sum())),
                 dict(gene_set=gs, measure="... passed between genes apart by record and by place", n=len(hp)),
                 dict(gene_set=gs, measure="... of these with every pair of places compared",
                      n=int((hp.place_undecided.astype(str) == "0").sum())),
                 dict(gene_set=gs, measure="... held by two or more lineages at one release (record)",
                      n=int((z.concurrent.astype(int) == 1).sum()))]
    return pd.DataFrame(rows), c


def part_churn(d):
    s = pd.read_csv(os.path.join(d, "churn_strata.tsv"), sep="\t")
    keep = ("all", "group:protein_coding", "committee_symbol", "studied:top1000", "studied:top5000",
            "studied:pubs_gt100", "gencc", "protein_coding:studied:top1000", "protein_coding:gencc")
    s = s[s.stratum.isin(keep)]
    g = pd.read_csv(os.path.join(d, "churn_genes.tsv.gz"), sep="\t", keep_default_na=False)
    g["pubs"] = pd.to_numeric(g.pubs, errors="coerce").fillna(0)
    top = []
    for k in ("id_changed", "renamed_named"):
        z = g[g[k].astype(int) == 1].sort_values(["pubs", "gene_id"], ascending=[False, True]).head(10)
        for _, r in z.iterrows():
            top.append(dict(rule=f"the 10 genes of {HI.TARGET} with the most publications among those with {k}",
                            gene_id=r.gene_id, name=r["name"], biotype=r.biotype, pubs=int(r.pubs),
                            predecessors=r.predecessors, names=r.names))
    return s, pd.DataFrame(top)


AGREE_COLS = ["organism", "step", "fold", "gene_set", "comparison", "verdict", "n", "total", "units", "left_out",
              "strict_left_out", "share", "lo", "hi"]


def part_agree(d, label):
    """IDTrack's agreement with the record over every release (`step` `all`) and on the last step into the target
    (`last_step`), per half: the rows of the agreement's summary and of its sealed twin (record/agree.py)."""
    p = os.path.join(d, f"agree_{label}_summary.tsv")
    parts = [x for x in (p, ST.sealed_name(p)) if os.path.exists(x)]
    if not parts:
        return pd.DataFrame(columns=AGREE_COLS)
    a = pd.concat(pd.read_csv(x, sep="\t", dtype={"release": str}) for x in parts)
    return a[a.step.isin(["all", ST.LAST_STEP])][AGREE_COLS].reset_index(drop=True)


def read_pairs(org, label):
    """Every row of the joins' pairs: the published file and its sealed twin, each whole or in shards."""
    d = HI.out_dir("joins", org, label)
    parts = sorted(glob.glob(os.path.join(d, "pairs.tsv.gz")) + glob.glob(os.path.join(d, "pairs.part*.tsv.gz")) +
                   glob.glob(os.path.join(d, "pairs_sealed*.tsv.gz")))
    return pd.concat(pd.read_csv(p, sep="\t") for p in parts) if parts else pd.DataFrame()


def rates(x):
    x = x.copy()
    x["kept_all"] = x.kept + x.kept_t2
    x["wrong"] = x.swapped + x.swapped_t2 + x.kept_with_others + x.kept_with_others_t2 + x.swapped_by_place
    x["swapped_record"] = x.swapped + x.swapped_t2 + x.kept_with_others + x.kept_with_others_t2
    x["lost"] = x[[c for c in x.columns if c.startswith("lost_")]].sum(axis=1)
    for c in ("kept_all", "wrong", "swapped_record", "lost", "matched_undecided", "matched_same_place", "restored",
              "harm"):
        x[c + "_share"] = (x[c] / x.asked).round(5)
    return x


def part_joins(org, label):
    """The joins' statements per half (`fold`): every route on the stratum of its half (`fold:<half>`)."""
    P = read_pairs(org, label)
    if P.empty:
        return {}
    P = rates(P)
    out = {k: [] for k in ("safety", "named", "curve", "margin", "table")}
    asked_pairs = set(map(tuple, P[P.route == "idtrack"][["r1", "r2"]].drop_duplicates().values.tolist()))
    for half in FO.HALVES:
        st = f"fold:{half}"
        sel = P[(P.list == "all") & (P.stratum == st)]
        for y in (5, 10):
            w = sel[((sel.years_apart - y).abs() <= 0.5) & (sel.assembly_change == 0)]
            for (gs, route), z in w.groupby(["gene_set", "route"]):
                out["safety"].append(pd.DataFrame([dict(
                    years=y, fold=half, gene_set=gs, route=route, pairs=len(z), units_median=z.units.median(),
                    kept_median=z.kept_all_share.median(), kept_min=z.kept_all_share.min(),
                    lost_median=z.lost_share.median(), wrong_record_median=z.swapped_record_share.median(),
                    wrong_record_max=z.swapped_record_share.max(), wrong_median=z.wrong_share.median())]))
        for lst in ("all", "vendor"):
            b = P[(P.list == lst) & (P.stratum == st)]
            for r1, r2 in NAMED_PAIRS:
                out["named"].append(b[(b.r1 == r1) & (b.r2 == r2)].assign(fold=half))
        curve = sel.groupby(["gene_set", "route", "assembly_change", "releases_apart"]).agg(
            pairs=("asked", "size"), kept=("kept_all_share", "median"), lost=("lost_share", "median"),
            wrong_record=("swapped_record_share", "median"), wrong=("wrong_share", "median")).reset_index()
        out["curve"].append(curve.assign(fold=half))
        # IDTrack's margin over the release-aware baseline and the recipe on the pairs where it was asked
        m = []
        for (gs, r1, r2), z in sel.groupby(["gene_set", "r1", "r2"]):
            z = z.set_index("route")
            if "idtrack" not in z.index:
                continue
            for other in ("release_aware", "recipe", "hybrid", "symbol", "id"):
                if other in z.index:
                    m.append(dict(fold=half, gene_set=gs, r1=r1, r2=r2, versus=other,
                                  asked=int(z.loc["idtrack", "asked"]), units=int(z.loc["idtrack", "units"]),
                                  kept_idtrack=int(z.loc["idtrack", "kept_all"]),
                                  kept_other=int(z.loc[other, "kept_all"]),
                                  wrong_idtrack=int(z.loc["idtrack", "wrong"]), wrong_other=int(z.loc[other, "wrong"]),
                                  undecided_idtrack=int(z.loc["idtrack", "matched_undecided"]
                                                        + z.loc["idtrack", "matched_same_place"]),
                                  undecided_other=int(z.loc[other, "matched_undecided"]
                                                      + z.loc[other, "matched_same_place"])))
        out["margin"].append(pd.DataFrame(m))
        # the paper's table: within one assembly and across a change of assembly, per route, pooled over every pair
        # (`every_pair`: IDTrack on the pairs it was asked, the other routes on all pairs) and over the pairs IDTrack
        # was asked (`paired`: the comparison)
        t = []
        for basis, lst in (("every_pair", "all"), ("every_pair", "vendor"), ("paired", "all"), ("paired", "vendor")):
            b = P[(P.list == lst) & (P.stratum == st)]
            if basis == "paired":
                b = b[b.apply(lambda r: (r.r1, r.r2) in asked_pairs, axis=1)]
            for (asm, gs, route), z in b.groupby(["assembly_change", "gene_set", "route"]):
                a = int(z.asked.sum())
                row = dict(basis=basis, list=lst, assembly_change=asm, gene_set=gs, route=route, fold=half,
                           stratum=st, pairs=len(z), genes=a, units_median=z.units.median(),
                           left_out_median=z.left_out.median(), kept_gene_record=int(z.kept.sum()),
                           kept_transcript_record=int(z.kept_t2.sum()),
                           wrong_by_record=int((z.swapped + z.kept_with_others + z.swapped_t2
                                                + z.kept_with_others_t2).sum()),
                           matched_without_record_same_place=int(z.matched_same_place.sum()),
                           matched_without_record_elsewhere=int(z.swapped_by_place.sum()),
                           matched_without_record_place_undecided=int(z.matched_undecided.sum()),
                           lost=int(z.lost.sum()),
                           lost_left_out_by_filter=int(z.lost_left_out_by_filter.sum()),
                           kept_share_median=round(float(z.kept_all_share.median()), 5),
                           wrong_by_record_share_median=round(float(z.swapped_record_share.median()), 5))
                for k in ("kept_gene_record", "kept_transcript_record", "wrong_by_record",
                          "matched_without_record_same_place", "matched_without_record_elsewhere",
                          "matched_without_record_place_undecided", "lost"):
                    row[k + "_share"] = round(row[k] / a, 5) if a else None
                t.append(row)
        out["table"].append(pd.DataFrame(t))
    cols = ["r1", "r2", "years_apart", "assembly_change", "list", "gene_set", "fold", "stratum", "route", "asked",
            "units", "left_out", "kept_all", "lost", "swapped_record", "matched_same_place", "swapped_by_place",
            "matched_undecided", "restored", "harm", "lost_left_out_by_filter", "lost_renamed", "lost_replaced",
            "lost_replaced_t2", "lost_retired_gene_there", "lost_retired_no_gene_there", "lost_retired_undecided",
            "new", "list_b"]
    out = {k: pd.concat(v) if v else pd.DataFrame() for k, v in out.items()}
    out["named"] = out["named"][cols] if not out["named"].empty else out["named"]
    al = glob.glob(os.path.join(HI.out_dir("joins", org), "lists_alone.tsv.gz"))  # the step joins:lists_alone
    if al:
        A = pd.concat(pd.read_csv(p, sep="\t") for p in al)
        A = A[A.apply(lambda r: (r.r1, r.r2) in NAMED_PAIRS, axis=1)]
        out["alone"] = A
    return out


def of_idtrack(row):
    """Whether a row of a statement is sealed on a half held out: the agreement and IDTrack's margins, and a route of
    the joins that is IDTrack's or composed (`joins.pairs.sealed`)."""
    return "route" not in row or JP.sealed(str(row["route"]))


def write_part(d, label, name, df, organism):
    """`facts_<label>_<name>.tsv`, and its sealed twin for a part that reads IDTrack's answers per half
    (`stricter.split`); returns the published rows."""
    path = os.path.join(d, f"facts_{label}_{name}.tsv")
    if "fold" not in df.columns:
        df.to_csv(path, sep="\t", index=False)
        return df
    rows = df.to_dict("records")
    pub, sealed = ST.split(rows, organism, of_idtrack=of_idtrack)
    pd.DataFrame(pub, columns=df.columns).to_csv(path, sep="\t", index=False)
    pd.DataFrame(sealed, columns=df.columns).to_csv(ST.sealed_name(path), sep="\t", index=False)
    return pd.DataFrame(pub, columns=df.columns)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--organism", required=True)
    ap.add_argument("--label", required=True, help="IDTrack's version label of the answers the tables read")
    a = ap.parse_args(argv)
    d = HI.out_dir("record", a.organism)
    ev = pd.read_csv(os.path.join(d, "events_per_release.tsv"), sep="\t")
    rels = sorted(set(ev.release) | set(ev.previous))
    asm = dict(zip(ev.release, ev.assembly))
    asm[min(rels)] = H.gtf_assemblies(a.organism).get(min(rels), asm.get(min(rels)))
    dates = {int(r): (pd.Timestamp(x).date(), "") for r, x in zip(ev.release, ev.date) if isinstance(x, str) and x}
    which = cohorts(rels, asm, dates)
    parts = {"cohorts": part_cohorts(d, which), "events": part_events(d)}
    parts["census"], _ = part_census(d)
    parts["churn"], parts["studied_changed"] = part_churn(d)
    parts["agree"] = part_agree(d, a.label)
    for k, v in part_joins(a.organism, a.label).items():
        parts["joins_" + k] = v
    for k, v in parts.items():
        parts[k] = write_part(d, a.label, k, v, a.organism)
    print("cohorts:", which)
    for k in ("census", "churn", "agree"):
        print(f"--- {k}")
        print(parts[k].to_string(index=False))


if __name__ == "__main__":
    main()
