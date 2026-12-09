"""The removed ids' table, the shares, the policies judged by place, the weights and the named cases
(docs/experiments/portal.md, "Scoring"). Reads only `<derived>`; cheap to repeat when IDTrack's answers change.

    python -m idtrack_reproducibility.experiments.portal.score --idtrack <version> [--out <folder>]
    python -m idtrack_reproducibility.experiments.portal.score --classes

With `--classes` (step `classes`, which reads no answer of IDTrack) it writes `<derived>/classes.tsv`: per migration,
organism, region, half (both halves, and each id's own half) and record class, the ids, the share with its interval
over lineages (`lineage_intervals`), by biotype, non-zero cells and dataset pairs held in the Census build before the
migration. The record's
classes hold no answer of IDTrack, and the step that counts them reads none, so the table is independent of IDTrack
by declaration and lists every half.

Otherwise it writes to `<out>` (default `<experiments>/portal/scored_<version>/`):

    removed_ids.tsv      one row per removed human and mouse id (`TABLE_COLUMNS`): class, evidence, every policy's
                         answer and its judgement by place, the committees' record, what the id held in the Census
    policies.tsv         per migration, organism, region, half and policy: answers by judgement, by ids and by non-zero
                         cells, each judgement's share of the ids with its interval over lineages, on the open half,
                         the sealed half and both
    paired.tsv           IDTrack's policies against each other policy on each half, primary assembly, paired by id,
                         with a bootstrap over lineages
    renamed.tsv          the curators' renames, with what the record, the place, the portal's rule and IDTrack say
    named_cases.tsv      the named cases by the rules fixed in the document (`NAMED_RULES`)
    counted_only.tsv     the listed ids of organisms not judged here (rat, fly): counts only

The halves are `fold.halves` over the lineage units: the sealed half leaves out the units on the fold's list of what
was seen, and every row of `policies.tsv` and `paired.tsv` counts its judged lineages (`judged_units`) and the units
it left out (`left_out_seen`). **Intervals are over lineages**: a lineage holds every id joined to it by recorded
events, so its ids are not independent, and a share of ids (a judgement's in `policies.tsv`, a class's in
`classes.tsv`: `<name>_lo`, `<name>_hi`) has the percentile interval of a bootstrap that resamples the cell's lineages
with all their ids (`lineage_intervals`: `unit_bootstrap.share_intervals`, `REPS` draws, seed `SEED`, one set of
draws per cell for every share of it, so the policies of a cell are drawn on the same lineages); the paired
differences use the same unit. The rows of the halves held out (`fold.held_out`) lie in sealed twins written beside the
tables and declared sealed, `policies_sealed.tsv` and `paired_sealed.tsv`, every policy's, so that a policy compared
with IDTrack's is read there on the same units; the published `policies.tsv` keeps those of the policies that are
neither IDTrack's nor composed too (`ROUTE_SOURCES`: no policy is composed; `symbol_exact` reads the id, then its exact
name, in Ensembl's tables alone). The step reads IDTrack's answers,
and which ids a table lists can carry them, so the tables of ids hold the ids not held out alone: `removed_ids.tsv`,
`renamed.tsv` and `named_cases.tsv` (the named cases drawn among those ids) are published, and `removed_ids_sealed.tsv`,
`renamed_sealed.tsv` and `named_cases_sealed.tsv` (the named cases drawn among the held-out ids) hold the held-out ids
with every policy's answer.
"""
import argparse
import collections
import gzip
import math
import os

from idtrack_reproducibility.experiments import composed as CO
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import unit_bootstrap as UB
from idtrack_reproducibility.experiments.portal import fetch as F
from idtrack_reproducibility.experiments.portal import lists as L
from idtrack_reproducibility.experiments.portal import store as P

POLICIES = ("portal", "remove", "two_file", "two_file_any", "sum_recorded", "sum_recorded_tiers", "symbol_exact",
            "idtrack_recorded", "idtrack_inferred")
IDTRACK = ("idtrack_recorded", "idtrack_inferred")
ROUTE_SOURCES = {
    "portal": ("portal",), "remove": ("none",),
    "two_file": ("ensembl",), "two_file_any": ("ensembl",), "sum_recorded": ("ensembl",),
    "sum_recorded_tiers": ("ensembl",),
    # by gene id, then by the id's exact name, both in Ensembl's tables of the two pins: one source
    "symbol_exact": ("ensembl",),
    "idtrack_recorded": ("idtrack",), "idtrack_inferred": ("idtrack",),
}
"""The sources each policy draws its answers from (`experiments/composed.py`): none is composed."""
EXPERIMENT = "portal"  # the fold's list of what was seen (`fold.seen`) is read for this experiment's units
JUDGES = ("right_by_place", "other_gene_at_place", "elsewhere", "lost", "at_place_undecided", "none_right")
BEFORE = {m: b for b, x in F.CENSUS_BUILDS.items() for m in [x.split(":")[0]] if x.endswith(":before")}
AFTER = {m: b for b, x in F.CENSUS_BUILDS.items() for m in [x.split(":")[0]] if x.endswith(":after")}
NAMED_RULES = {
    "most_cells_successor_in_pin": "the five removed ids of each migration and organism with the most non-zero cells in "
                                   "the Census build before it, among the classes merged_into_present, replaced, split",
    "most_cells_no_successor": "the five removed ids of each migration and organism with the most non-zero cells, among "
                               "the classes with no recorded successor in the new pin",
}
SEED = 20261130
REPS = 2000
"""The bootstrap over lineages: its seed and its number of draws (`lineage_intervals`, `paired`)."""
TABLE_COLUMNS = [
    "migration", "organism", "feature_id", "fold", "lineage_unit", "region", "name", "biotype", "biotype_group",
    "old_release", "new_release", "last_release", "portal_action", "renamed_to", "record_class", "record_tier",
    "record_successors", "record_successors_target", "tx_successors", "tx_how", "successor_biotype",
    "place_class", "place_gene", "place_gene_name", "place_gene_biotype", "place_share", "place_genes",
] + [f"{p}_{k}" for p in POLICIES for k in ("answer", "judge")] + [
    "idtrack_recorded_status", "idtrack_inferred_status", "idtrack_inferred_bridges",
    "committee", "committee_symbol", "committee_ensembl", "committee_ensembl_in_new_pin",
    "census_build", "census_nnz", "census_n_measured_obs", "census_n_datasets",
    "census_build_after", "census_after_removed_id_nnz", "census_after_target", "census_after_target_nnz",
    "census_after_target_n_datasets",
]


def lineage_intervals(rows, shares):
    """{name: (low, high)} of each share of `rows` (`shares[name]`: whether each row counts, one per row; the share is
    over every row), by the bootstrap over the rows' lineages (`lineage_unit`; module docstring), rounded to four
    places; a cell without rows has none ("", "")."""
    if not rows:
        return {name: ("", "") for name in shares}
    got = UB.share_intervals([r["lineage_unit"] for r in rows], {k: [float(x) for x in v] for k, v in shares.items()},
                             n=REPS, seed=SEED)
    return {k: ("", "") if math.isnan(lo) else (round(lo, 4), round(hi, 4)) for k, (lo, hi) in got.items()}


def biotype_group(b):
    return "protein_coding" if b == "protein_coding" else ("lncRNA" if b == "lncRNA" else "other")


def one(cell):
    """The one gene of an answer, or '' (nothing, or several)."""
    return cell if cell and "|" not in cell else ""


def judge(answer, row, shared_genes):
    pc, pg = row["place_class"], row["place_gene"]
    if answer:
        if pc == "place_one":
            return "right_by_place" if answer == pg else ("other_gene_at_place" if answer in shared_genes else "elsewhere")
        return "at_place_undecided" if answer in shared_genes else "elsewhere"
    if pc == "place_one":
        return "lost"
    return "none_right" if pc in ("place_none",) else "at_place_undecided"


def census_table(build, organism):
    p = os.path.join(P.derived_root(), f"census_genes_{build}_{organism}.tsv")
    if not os.path.exists(p):
        return None
    return {r["feature_id"]: r for r in L.read_tsv(p)}


def presence(build, organism, ids):
    p = os.path.join(P.derived_root(), f"census_presence_{build}_{organism}.tsv.gz")
    out = collections.defaultdict(set)
    if not os.path.exists(p):
        return out
    with gzip.open(p, "rt") as fh:
        next(fh)
        for line in fh:
            g, d = line.rstrip("\n").split("\t")
            if g in ids:
                out[g].add(d)
    return out


def table(version):
    """One row per removed id of every organism: the truth's columns, the Census's, and every policy's answer with its
    judgement by place; IDTrack's answers of `version` (None: none read, its policies answer nothing)."""
    rows = []
    for o in L.ORGANISMS:
        tp = os.path.join(P.derived_root(), f"truth_{o}.tsv")
        if not os.path.exists(tp):
            continue
        truth = L.read_tsv(tp)
        ans = collections.defaultdict(dict)
        ap = os.path.join(P.derived_root(), f"answers_{version}_{o}.tsv")
        if version is not None and os.path.exists(ap):
            for a in L.read_tsv(ap):
                ans[(a["migration"], a["feature_id"])][a["mode"]] = a
        censuses = {}
        for t in truth:
            mig = t["migration"]
            for b in (BEFORE[mig], AFTER[mig]):
                if b not in censuses:
                    censuses[b] = census_table(b, o)
            before, after = censuses[BEFORE[mig]], censuses[AFTER[mig]]
            shared = {x.split(":")[0] for x in t["place_genes"].split(";") if x}
            sums = t["record_successors"]
            pol = dict(portal=t["renamed_to"], remove="", two_file=one(t["two_file"]), two_file_any=one(t["two_file_any"]),
                       sum_recorded=one(sums) if t["record_class"] in ("merged_into_present", "replaced") else "",
                       sum_recorded_tiers=(one(sums) if t["record_class"] in ("merged_into_present", "replaced") else
                                           one(t["tx_successors"]) if t["record_class"] in (
                                               "tx_merged_into_present", "tx_replaced") else ""),
                       symbol_exact=one(t["symbol_exact"]))
            a = ans.get((mig, t["feature_id"]), {})
            for mode in ("recorded", "inferred"):
                x = a.get(mode)
                pol[f"idtrack_{mode}"] = one(x["best"]) if x and not int(x["tie"]) else ""
            r = dict(t, biotype_group=biotype_group(t["biotype"]),
                     portal_action="renamed" if t["renamed_to"] else "removed")
            for p, v in pol.items():
                r[f"{p}_answer"] = v
                r[f"{p}_judge"] = judge(v, t, shared)
            for mode in ("recorded", "inferred"):
                x = a.get(mode)
                r[f"idtrack_{mode}_status"] = (x["status"] + (f" ({x['best']})" if int(x["tie"]) else "")) if x else ""
            r["idtrack_inferred_bridges"] = a["inferred"]["best_bridges"] if "inferred" in a else ""
            r["census_build"], r["census_build_after"] = BEFORE[mig], AFTER[mig]
            c = (before or {}).get(t["feature_id"])
            r["census_nnz"] = c["nnz"] if c else ("" if before is None else "absent")
            r["census_n_measured_obs"] = c["n_measured_obs"] if c else ""
            r["census_n_datasets"] = c["n_datasets"] if c else ""
            ca = (after or {}).get(t["feature_id"])
            r["census_after_removed_id_nnz"] = ca["nnz"] if ca else ("" if after is None else "absent")
            tgt = t["renamed_to"] or (one(sums) if t["record_class"] in ("merged_into_present", "replaced") else "")
            r["census_after_target"] = tgt
            ct = (after or {}).get(tgt) if tgt else None
            r["census_after_target_nnz"] = ct["nnz"] if ct else ""
            r["census_after_target_n_datasets"] = ct["n_datasets"] if ct else ""
            rows.append(r)
    return rows


def num(x):
    try:
        return int(float(x))
    except (TypeError, ValueError):
        return 0


def held(row, half=None):
    """Whether a row of IDTrack's answers lies in the sealed files (`fold.held_out`), by its half (default: the id's
    fold) and its organism."""
    return FO.held_out(half or row["fold"], row.get("organism"))


def halves(rows):
    """`fold.halves` over the lineage units (the fold's unit)."""
    return FO.halves(rows, EXPERIMENT, lambda r: r["lineage_unit"], lambda r: r["fold"])


def class_rows(rows):
    """The record's class counts per region, on both halves and on each id's own half (`--classes`: no answer of
    IDTrack is read)."""
    classes = []
    groups = collections.defaultdict(list)
    for r in rows:
        for half in ("both", r["fold"]):
            groups[(r["migration"], r["organism"], r["region"], half)].append(r)
    for (mig, o, region, half), rr in sorted(groups.items()):
        n = len(rr)
        tot_nnz = sum(num(r["census_nnz"]) for r in rr)
        counts = collections.Counter(r["record_class"] for r in rr)
        ci = lineage_intervals(rr, {cls: [r["record_class"] == cls for r in rr] for cls in counts})
        for cls, cc in sorted(counts.items()):
            sub = [r for r in rr if r["record_class"] == cls]
            lo, hi = ci[cls]
            bt = collections.Counter(r["biotype_group"] for r in sub)
            nnz = sum(num(r["census_nnz"]) for r in sub)
            classes.append(dict(migration=mig, organism=o, region=region, half=half, record_class=cls, ids=cc, of=n,
                                share=round(cc / n, 4), share_lo=lo, share_hi=hi, lncRNA=bt["lncRNA"],
                                protein_coding=bt["protein_coding"], other=bt["other"],
                                renamed_by_portal=sum(1 for r in sub if r["renamed_to"]),
                                census_nnz=nnz, census_nnz_share=round(nnz / tot_nnz, 4) if tot_nnz else "",
                                census_dataset_pairs=sum(num(r["census_n_datasets"]) for r in sub),
                                census_ids_measured=sum(1 for r in sub if num(r["census_n_datasets"]) > 0)))
    return classes


def policy_rows(rows):
    """The policies judged by place on the open half, the sealed half and both (`halves`), every policy on the same
    ids, each judgement's share with its interval over lineages (`lineage_intervals`)."""
    policies = []
    cells = collections.defaultdict(list)
    for r in rows:
        cells[(r["migration"], r["organism"], r["region"])].append(r)
    for (mig, o, region), cell in sorted(cells.items()):
        for half, rr, left in halves(cell):
            n = len(rr)
            ci = lineage_intervals(rr, {(p, j): [r[f"{p}_judge"] == j for r in rr] for p in POLICIES for j in JUDGES})
            for p in POLICIES:
                cnt = collections.Counter(r[f"{p}_judge"] for r in rr)
                w = collections.Counter()
                for r in rr:
                    w[r[f"{p}_judge"]] += num(r["census_nnz"])
                row = dict(migration=mig, organism=o, region=region, half=half, policy=p, ids=n,
                           answered=sum(1 for r in rr if r[f"{p}_answer"]))
                for j in JUDGES:
                    row[j] = cnt[j]
                    row[f"{j}_lo"], row[f"{j}_hi"] = ci[(p, j)]
                    row[f"{j}_nnz"] = w[j]
                row.update(judged_units=FO.judged_units(rr, lambda r: r["lineage_unit"]), left_out_seen=left)
                policies.append(row)
    return policies


def paired(rows, reps=REPS, seed=SEED):
    """IDTrack's policies against each other policy on each half (`halves`) of the primary assembly, paired by id: the
    difference of the shares right by place and elsewhere, with a bootstrap over lineages (the fold's unit)."""
    import random
    out = []
    cells = collections.defaultdict(list)
    for r in rows:
        if r["region"] == "primary":
            cells[(r["migration"], r["organism"])].append(r)
    groups = {(mig, o, half): (rr, left) for (mig, o), cell in cells.items() for half, rr, left in halves(cell)}
    for (mig, o, half), (rr, left) in sorted(groups.items(), key=lambda kv: (kv[0][0], kv[0][1],
                                                                             FO.HALVES.index(kv[0][2]))):
        clusters = collections.defaultdict(list)
        for r in rr:
            clusters[r["lineage_unit"]].append(r)
        keys = sorted(clusters)
        for a in IDTRACK:
            for b in POLICIES:
                if b == a or (b in IDTRACK and b < a):
                    continue
                for j in ("right_by_place", "other_gene_at_place", "elsewhere", "lost"):
                    def diff(sample):
                        n = sum(len(clusters[k]) for k in sample)
                        d = sum((r[f"{a}_judge"] == j) - (r[f"{b}_judge"] == j) for k in sample for r in clusters[k])
                        return d / n if n else 0.0
                    if not keys:
                        continue
                    est = diff(keys)
                    # the open half keeps the seed it was drawn with; the other halves name theirs
                    rng = random.Random(f"{seed}:{mig}:{o}:{a}:{b}:{j}" + ("" if half == "open" else f":{half}"))
                    boots = sorted(diff([rng.choice(keys) for _ in keys]) for _ in range(reps))
                    out.append(dict(migration=mig, organism=o, half=half, a=a, b=b, judge=j, ids=len(rr),
                                    lineages=len(keys), a_count=sum(r[f"{a}_judge"] == j for r in rr),
                                    b_count=sum(r[f"{b}_judge"] == j for r in rr),
                                    difference=round(est, 4), lo=round(boots[int(0.025 * reps)], 4),
                                    hi=round(boots[int(0.975 * reps) - 1], 4), judged_units=len(keys),
                                    left_out_seen=left))
    return out


def named(rows):
    out = []
    groups = collections.defaultdict(list)
    for r in rows:
        groups[(r["migration"], r["organism"])].append(r)
    for (mig, o), rr in sorted(groups.items()):
        for rule, keep in (("most_cells_successor_in_pin", lambda r: r["record_class"] in ("merged_into_present", "replaced", "split")),
                           ("most_cells_no_successor", lambda r: r["record_class"] not in ("merged_into_present", "replaced", "split"))):
            cand = sorted((r for r in rr if keep(r)), key=lambda r: (-num(r["census_nnz"]), r["feature_id"]))[:5]
            for i, r in enumerate(cand, 1):
                out.append(dict(rule=rule, rank=i, **{k: r[k] for k in TABLE_COLUMNS}))
    return out


PAIRED_COLUMNS = ["migration", "organism", "half", "a", "b", "judge", "ids", "lineages", "a_count", "b_count",
                  "difference", "lo", "hi", "judged_units", "left_out_seen"]


def sealed(policy):
    """Whether a policy's rows on a half held out lie in the sealed twins: it is IDTrack's or composed
    (`experiments/composed.py`, `ROUTE_SOURCES`)."""
    return CO.sealed(ROUTE_SOURCES, policy)


def write_twins(path, rows, sealed_row, columns=None):
    """`rows` into `path` and its sealed twin `<name>_sealed.tsv`, in the same columns: every row on a half held out
    (`fold.held_out`, by the row's half and organism) goes to the twin, so that a policy compared with IDTrack's is
    read there on the same units; the published file keeps every row not held out and the held-out rows of the
    policies that are neither IDTrack's nor composed (`sealed_row`)."""
    twin = [r for r in rows if held(r, r["half"])]
    keep = [r for r in rows if not (sealed_row(r) and held(r, r["half"]))]
    cols = columns or (list(rows[0]) if rows else None)
    L.write_tsv(path, keep, cols)
    L.write_tsv(path[:-4] + "_sealed.tsv", twin, cols)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--idtrack", help="the IDTrack version whose answers are scored")
    ap.add_argument("--out", default=None)
    ap.add_argument("--classes", action="store_true", help="the record's classes alone, reading no answer of IDTrack")
    a = ap.parse_args(argv)
    if a.classes:
        classes = class_rows(table(None))
        L.write_tsv(os.path.join(P.derived_root(), "classes.tsv"), classes)
        for c in classes:
            if c["half"] == "both":
                print(c["migration"], c["organism"], c["region"], c["record_class"], c["ids"], c["share"],
                      c["census_nnz"])
        return
    if not a.idtrack:
        ap.error("--idtrack is required (or --classes)")
    out = a.out or os.path.join(os.path.dirname(P.derived_root()), f"scored_{a.idtrack}")
    rows = table(a.idtrack)
    shown = [r for r in rows if not held(r)]
    L.write_tsv(os.path.join(out, "removed_ids.tsv"), shown, TABLE_COLUMNS)
    L.write_tsv(os.path.join(out, "removed_ids_sealed.tsv"), [r for r in rows if held(r)], TABLE_COLUMNS)
    write_twins(os.path.join(out, "policies.tsv"), policy_rows(rows), lambda r: sealed(r["policy"]))
    # every row of the paired table compares one of IDTrack's policies
    write_twins(os.path.join(out, "paired.tsv"), paired(rows), lambda r: True, PAIRED_COLUMNS)
    L.write_tsv(os.path.join(out, "renamed.tsv"), [r for r in shown if r["renamed_to"]], TABLE_COLUMNS)
    L.write_tsv(os.path.join(out, "renamed_sealed.tsv"), [r for r in rows if r["renamed_to"] and held(r)],
                TABLE_COLUMNS)
    L.write_tsv(os.path.join(out, "named_cases.tsv"), named(shown))
    L.write_tsv(os.path.join(out, "named_cases_sealed.tsv"), named([r for r in rows if held(r)]))
    counted = [c for c in L.read_tsv(os.path.join(P.derived_root(), "lists_check.tsv"))
               if c["organism"] not in L.ORGANISMS]
    L.write_tsv(os.path.join(out, "counted_only.tsv"), counted)


if __name__ == "__main__":
    main()
