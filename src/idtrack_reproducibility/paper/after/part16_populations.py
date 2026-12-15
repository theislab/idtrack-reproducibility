"""Part 5.16 of the table of analyses made after the opening: the paper's comparisons on further populations and
denominators (rows 16.1 to 16.12 of the paper's note), from stored tables and stored line records alone; no answer of
IDTrack is asked again.

- 16.1 (`uc_lists`): the held-out human deposits read by order, each distinct gene list once (row 8.1's rule: lists
  equal id for id count once), per route: the rows right and on another gene over the scored rows, and the rows right
  over the rows at issue;
- 16.2 (`uc_lists`): the rows at issue of the held-out human deposits read by order by kind of name: the clone- and
  accession-based names (`uc_lncrna.papers.CLONE` and `ACCESSION`, the patterns by which the primers experiment finds
  such names, matched to the whole name); each route on the other rows and on the rows whose reference gene is
  protein-coding; the release found by hand (`table_hand`) on every row at issue, and the deposits whose release
  found by hand is the reference's;
- 16.3 (`uc_lists`): IDTrack's dating of a list from its names alone against the release of the reference the list
  was counted on, on the experiment's lists of both halves and on the census's shared references (the range their
  gene ids fix, `shared_references_cut_dating.tsv`);
- 16.4 (`survey`): the census's own dating (`survey.overlap.date`, which no answer of IDTrack enters) applied to every
  release's own gene table of human and mouse, whole and cut to `CUT` gene ids drawn with the seed `SEED`: how often
  its range holds the table's release, and the median and largest width (`CALIBRATION`, computed by `tables`);
- 16.5 (`paper`): the stated numbers whose halves have a difference (`results/paper/halves.tsv`), each set of numbers
  counted once, and those whose interval excludes zero;
- 16.6 (`tools`): retired human gene ids, on the lines whose truth decides the answer of both IDTrack on recorded links
  and the service followed: each one's share right and the paired difference (part 5.3's readings);
- 16.7 (`reliability`): the lines of row 5.8 judged by the rule of the reliability of answers, IDTrack over every
  judged line, answered or not (`tier2_reliability.tsv`);
- 16.8 (`recount`): the measured cost of counting the pilot library again (the steps of `recount.recount_core_hours`);
- 16.9 (`knowledge`): HGNChelper on the approved symbols every route decides, and on the gene sets of 2017;
- 16.10 (`uc_gwas`): every held-out reported name, approved today or not, matched to a gene near the paper's lead variant;
- 16.11 (`survey`): IDTrack's own dating on the stated lists both published guessers were run on;
- 16.12 (`crossmodal`, `tools`): the protein network's links of two held-out proteins (`NETWORK_HELD`, computed by
  `tables`), and the share right of the Human Cell Atlas's rule for retired ids.
"""

from __future__ import annotations

import collections
import json
import random
import re
import statistics

from idtrack_reproducibility.paper.after.base import Row
from idtrack_reproducibility.paper.after.common import REPOSITORY, count, data_root, iter_tsv, one, points, read_tsv
from idtrack_reproducibility.paper.after.common import row, share, slug
from idtrack_reproducibility.paper.sources import LABEL

PART = "5.16"
LISTS_S = f"results/experiments/sealed/uc_lists/derived/scores/{LABEL}/table_sealed.tsv"
POOLED_S = f"results/experiments/sealed/uc_lists/derived/scores/{LABEL}/pooled_sealed.tsv"
DATING = f"results/experiments/uc_lists/derived/scores/{LABEL}/dating.tsv"
DATING_S = f"results/experiments/sealed/uc_lists/derived/scores/{LABEL}/dating_sealed.tsv"
LIST_LINES = f"experiments/uc_lists/derived/scores/{LABEL}/rows.tsv.gz"
"""Every row of every input of `uc_lists` with each route's outcome, relative to the data root."""
LIST_ROWS = "experiments/uc_lists/derived/routes/{content}.truth.tsv.gz"
"""A deposit's rows with the gene id of each row's reference (`truth_id`), relative to the data root."""
CUT_DATING = "results/paper/after/shared_references_cut_dating.tsv"
CALIBRATION = "results/paper/after/census_dating_known.tsv"
"""Row 16.4's table: the census's dating of every release's own gene table, whole and cut, one line each."""
NETWORK_HELD = "results/paper/after/network_held_out.tsv"
"""Row 16.12's table: the network's held-out links by the halves of their two proteins, IDTrack's links kept right."""
STORED = (CALIBRATION, NETWORK_HELD)
HALVES = "results/paper/halves.tsv"
COSTS = f"results/experiments/recount/tables/{LABEL}/costs.tsv"
GENESETS_S = f"results/experiments/sealed/knowledge/scores/{LABEL}/genesets_sealed.tsv"
GWAS_S = f"results/experiments/sealed/uc_gwas/scores/{LABEL}/rates_sealed.tsv"
GUESSERS = "experiments/survey/records/census/guessers_compared.jsonl"
GUESSERS_S = "experiments/survey/records/census/guessers_compared_sealed.jsonl"
ANALYSIS = "results/experiments/survey/records/census/analysis_idtrack-0.2.0.json"
FOLLOWED = "results/experiments/tools/tables/followed.tsv"
NETWORK_EDGES_S = f"results/experiments/sealed/crossmodal/scores/{LABEL}/network/edges_sealed.tsv"
NETWORK_TABLE = "v11.0:homo_sapiens"
HUMAN = "homo_sapiens"
T2_POP = ("retired human ids across a change of assembly that the gene tier leaves without a successor and for which a "
          "walk of the second tier names one that the sequence judges")
"""The lines of row 5.8, in the words of its rows (`part5_record_sequence.tier2_rows`)."""

LIST_ROUTES = (("idtrack_selfdated", "IDTrack with the list dated by itself"),
               ("updater_target", "HGNC's updater, then today's names"),
               ("table_right_tiers", "the annotation file of the deposit's release, each gene carried through both "
                                     "tiers of Ensembl's record"))
"""The routes of rows 16.1 and 16.2, as `uc_lists` names them."""
KIND_RULE = ("a clone- or accession-based name is a token the patterns of the primers experiment match whole "
             "(`uc_lncrna.papers.CLONE`: a clone library, a clone and a serial number, as RP11-445H22.4; "
             "`uc_lncrna.papers.ACCESSION`: a sequence accession and a serial number, as AC092718.4)")

CUT = 2000
"""Row 16.4: the gene ids a cut table holds."""
SEED = 20261215
"""Row 16.4: the seed of every cut (`random.Random(SEED + release)` draws the cut of each release's table)."""
ORGANISMS = (("homo_sapiens", "human"), ("mus_musculus", "mouse"))

COUNTING = ("prepare", "align", "assign", "molecules")
"""Row 16.8: the steps that count the pilot library again (`paper.keys.routes.COUNTING`)."""

KNOWLEDGE_LINES = f"experiments/knowledge/scores/{LABEL}/lines.tsv.gz"
GWAS_ROUTES = (("exact", "exact matching to today's symbols"), ("committee", "HGNC's table"),
               ("composite", "the authors' recipe of five sources"), ("idtrack_date", "IDTrack given the paper's date"))
"""Row 16.10's routes, as `uc_gwas` names them."""


def _shares_boot(per_unit: list[collections.Counter], key: str, total: str = "n"):
    """The low and high ends of `uc_lists`' bootstrap over series (`uc_lists.score.boot_ci`, the experiment's draws and
    seed) of sum(key) / sum(total) over the units, or Wilson's over the rows where one unit gives them all."""
    from idtrack_reproducibility.experiments.uc_lists import design as UD
    from idtrack_reproducibility.experiments.uc_lists import score as US

    des = UD.design()
    units = [u for u in per_unit if u[total]]
    if len(units) > 1:
        lo, hi = US.boot_ci(units, lambda s: (sum(u[key] for u in s) / sum(u[total] for u in s))
                            if sum(u[total] for u in s) else None, des["score"]["bootstrap"], des["dating"]["seed"])
        return float(lo), float(hi), "bootstrap over series"
    lo, hi = US.wilson(sum(u[key] for u in units), sum(u[total] for u in units))
    return float(lo), float(hi), "wilson"


# --- row 16.1: each distinct gene list once ----------------------------------------------------------------------


def _held_human(table: list[dict]) -> list[str]:
    return sorted({r["content"] for r in table if r["fold"] == "sealed" and r["input"] == "deposit_order"
                   and r["organism"] == HUMAN})


def distinct_rows() -> list[Row]:
    """Row 16.1."""
    table = read_tsv(REPOSITORY / LISTS_S)
    held = _held_human(table)
    lists = collections.defaultdict(list)  # the gene ids of a list's rows, in order: its deposits
    for c in held:
        ids = tuple(x["truth_id"] for x in read_tsv(data_root() / LIST_ROWS.format(content=c)) if x["truth_id"])
        lists[ids].append(c)
    keep = sorted(min(cs) for cs in lists.values())
    columns = ("n", "right", "wrong", "at_issue_n", "at_issue_right")
    for cs in lists.values():
        for route, _ in LIST_ROUTES + (("table_hand", ""),):
            got = {tuple(r[c] for c in columns) for r in table if r["content"] in cs and r["route"] == route}
            if len(got) != 1:
                raise ValueError(f"the deposits {cs} of one gene list differ in their counts by {route}")
    pop = (f"the held-out human deposits read by order (the deposits of uc_lists.table_*), each distinct gene list "
           f"once (lists equal id for id, rows with a gene id in order, counted once: {len(keep)} lists of "
           f"{len(held)} deposits)")
    src = f"{LISTS_S}; {LIST_ROWS.format(content='<content>')}"
    out = []
    first = None
    for route, says in LIST_ROUTES:
        per = []
        for c in keep:
            r = one(table, content=c, route=route)
            per.append(collections.Counter(n=int(r["n"]), right=int(r["right"]), wrong=int(r["wrong"]),
                                           at_issue_n=int(r["at_issue_n"]), at_issue_right=int(r["at_issue_right"])))
        tot = sum(per, collections.Counter())
        first = first or tot
        base = f"{pop}, read by {says} ({route})"
        lo, hi, how = _shares_boot(per, "right")
        out.append(row(PART, "16.1", f"after.uc_lists.distinct_lists.{route}.right", "uc_lists", "sealed", "share",
                       tot["right"] / tot["n"], f"{base}: the share of the scored rows given their own gene id", src,
                       k=tot["right"], n=tot["n"], low=lo, high=hi, interval=how))
        out.append(count(PART, "16.1", f"after.uc_lists.distinct_lists.{route}.another_gene", "uc_lists", "sealed",
                         tot["wrong"], tot["n"], f"{base}: the scored rows put on another gene", src))
        lo, hi, how = _shares_boot(per, "at_issue_right", "at_issue_n")
        out.append(row(PART, "16.1", f"after.uc_lists.distinct_lists.{route}.at_issue_right", "uc_lists", "sealed",
                       "share", tot["at_issue_right"] / tot["at_issue_n"], f"{base}: the share of the rows at issue "
                       "(those exact matching to today's table does not get right) given their own gene id", src,
                       k=tot["at_issue_right"], n=tot["at_issue_n"], low=lo, high=hi, interval=how))
    out.append(count(PART, "16.1", "after.uc_lists.distinct_lists.lists", "uc_lists", "sealed", len(keep), len(held),
                     f"{pop}: the distinct gene lists", src))
    return out


# --- row 16.2: the rows at issue by kind of name --------------------------------------------------------------------


def clone_or_accession(token: str) -> bool:
    """Whether a token is a clone- or accession-based name (`KIND_RULE`)."""
    from idtrack_reproducibility.experiments.uc_lncrna import papers as PA

    return bool(PA.CLONE.fullmatch(token) or PA.ACCESSION.fullmatch(token))


def kinds_rows() -> list[Row]:
    """Row 16.2."""
    table = read_tsv(REPOSITORY / LISTS_S)
    held = set(_held_human(table))
    routes = [r for r, _ in LIST_ROUTES]
    groups = {"all": collections.defaultdict(collections.Counter),
              "other_names": collections.defaultdict(collections.Counter),
              "protein_coding": collections.defaultdict(collections.Counter)}
    named = collections.Counter()
    for r in iter_tsv(data_root() / LIST_LINES):
        if r["content"] not in held or r["input"] != "deposit_order" or r["at_issue"] != "1":
            continue
        unit = r["series"]
        kind = clone_or_accession(r["token"])
        named[kind] += 1
        mine = ["all"] + ([] if kind else ["other_names"]) + (["protein_coding"] if r["biotype"] == "protein_coding"
                                                              else [])
        for g in mine:
            c = groups[g][unit]
            c["n"] += 1
            for route in routes + ["table_hand"]:
                c[route] += r[route] == "right"
    want = {r["series"]: int(r["at_issue_n"]) for r in table if r["content"] in held and r["route"] == "exact_target"}
    got = {u: c["n"] for u, c in groups["all"].items()}
    if got != want:
        raise ValueError(f"the rows at issue read ({got}) are not the table's ({want})")
    n_all = sum(got.values())
    pop = ("the rows at issue (those exact matching to today's table does not get right) of the held-out human "
           "deposits read by order (the deposits of uc_lists.table_*)")
    src = f"{LIST_LINES}: columns token, biotype, at_issue and each route's outcome; {LISTS_S}"
    out = [row(PART, "16.2", "after.uc_lists.at_issue_kind.clone_or_accession", "uc_lists", "sealed", "share",
               named[True] / n_all, f"{pop}: the share whose name is a clone- or accession-based name; {KIND_RULE}",
               src, k=named[True], n=n_all)]
    for g, words in (("other_names", "whose name is no clone- or accession-based name (" + KIND_RULE + ")"),
                     ("protein_coding", "whose reference gene (the row's gene id in its reference) is protein-coding "
                                        "at its last release in Ensembl's gene tables")):
        per = list(groups[g].values())
        tot = sum(per, collections.Counter())
        for route, says in LIST_ROUTES:
            lo, hi, how = _shares_boot(per, route)
            out.append(row(PART, "16.2", f"after.uc_lists.at_issue_kind.{g}.{route}.right", "uc_lists", "sealed",
                           "share", tot[route] / tot["n"], f"{pop}, those {words}, read by {says} ({route}): the "
                           "share given their own gene id", src, k=tot[route], n=tot["n"], low=lo, high=hi,
                           interval=how))
    pooled = one(read_tsv(REPOSITORY / POOLED_S), input="deposit_order", organism=HUMAN, fold="sealed",
                 route="table_hand")
    hand = sum(c["table_hand"] for c in groups["all"].values())
    if (int(pooled["at_issue_right"]), int(pooled["at_issue_n"])) != (hand, n_all):
        raise ValueError(f"the release found by hand reads {hand} of {n_all} rows at issue, the pooled table "
                         f"{pooled['at_issue_right']} of {pooled['at_issue_n']}")
    out.append(row(PART, "16.2", "after.uc_lists.at_issue.table_hand.right", "uc_lists", "sealed", "share",
                   hand / n_all, f"{pop}, read by the annotation file of the release found by hand (the latest release "
                   "whose gene table holds the most of the list's named tokens, every release's table compared), each "
                   "gene carried by Ensembl's gene history (table_hand): the share given their own gene id",
                   f"{POOLED_S}; {LIST_LINES}", k=hand, n=n_all, low=float(pooled["at_issue_lo"]),
                   high=float(pooled["at_issue_hi"]), interval="bootstrap over series"))
    dating = [d for d in read_tsv(REPOSITORY / DATING_S) if d["content"] in held]
    same = sum(1 for d in dating if d["hand"] and d["r_star"] and int(d["hand"]) == int(d["r_star"]))
    out.append(count(PART, "16.2", "after.uc_lists.hand_release.reference", "uc_lists", "sealed", same, len(dating),
                     "the held-out human deposits read by order: those whose release found by hand is the release of "
                     "their reference (r*, the newest release of the band its pairs of gene id and name fix)",
                     DATING_S))
    return out


# --- row 16.3: dating from names against the reference's release ---------------------------------------------------


def _ends(text: str) -> tuple[int, int] | None:
    """(oldest, newest) of a release, a range `a-b` or releases separated by spaces; None for none."""
    p = [int(x) for x in re.split(r"[- ]", text.strip()) if x]
    return (min(p), max(p)) if p else None


def dating_rows() -> list[Row]:
    """Row 16.3."""
    out = []
    for half, src in (("sealed", DATING_S), ("open", DATING)):
        lists = [d for d in read_tsv(REPOSITORY / src) if d["fold"] == half and d["band"]]
        pop = (f"the lists of uc_lists of the {'held-out' if half == 'sealed' else 'open'} half whose reference is "
               "known (a reference list of the library holds their rows; deposits, the vendor's lists), dated by "
               "IDTrack from their names alone")
        meets = sum(int(d["idtrack_band_holds"] or 0) for d in lists)
        out.append(count(PART, "16.3", f"after.uc_lists.dating.{half}.meets_reference", "uc_lists", half, meets,
                         len(lists), f"{pop}: those whose range meets the band of releases the reference's pairs of "
                         "gene id and name fix", src))
        single = sum(1 for d in lists if d["idtrack_band_width"] == "1")
        out.append(count(PART, "16.3", f"after.uc_lists.dating.{half}.single_release", "uc_lists", half, single,
                         len(lists), f"{pop}: those dated to a single release", src))
        if half == "sealed":
            before = sum(1 for d in lists if d["idtrack_band_holds"] != "1" and d["idtrack_band_hi"]
                         and int(d["idtrack_band_hi"]) == _ends(d["band"])[0] - 1)
            out.append(count(PART, "16.3", "after.uc_lists.dating.sealed.one_release_before", "uc_lists", half,
                             before, len(lists) - meets, f"{pop}, those whose range does not meet the reference's "
                             "band: those whose range ends one release before it", src))
            out.append(count(PART, "16.3", "after.uc_lists.dating.sealed.series_missed", "uc_lists", half,
                             len({d["series"] for d in lists if d["idtrack_band_holds"] != "1"}), len(lists) - meets,
                             f"{pop}, those whose range does not meet the reference's band: the series they belong "
                             "to", src))
    refs = read_tsv(REPOSITORY / CUT_DATING)
    dated = [r for r in refs if r["whole_band"]]
    pop = ("the tested shared references of the census (both halves), each whole list dated by IDTrack from its names "
           "alone, beside the band of releases the census dates it to by its gene ids")
    apart = [r for r in dated if _ends(r["whole_band"])[1] < _ends(r["census_band"])[0]
             or _ends(r["whole_band"])[0] > _ends(r["census_band"])[1]]
    for name, k, n, words in (
            ("dated", len(dated), len(refs), "those IDTrack dates"),
            ("meets_ids", len(dated) - len(apart), len(dated), "of those dated, those whose range meets the band its "
                                                              "gene ids fix"),
            ("apart", len(apart), len(dated), "of those dated, those whose range is apart from the band its gene ids "
                                              "fix"),
            ("single_release", sum(1 for r in dated if _ends(r["whole_band"])[0] == _ends(r["whole_band"])[1]),
             len(dated), "of those dated, those dated to a single release")):
        out.append(count(PART, "16.3", f"after.uc_lists.shared_references.dating.{name}", "uc_lists", "both", k, n,
                         f"{pop}: {words}", CUT_DATING))
    return out


# --- row 16.4: the census's dating on tables of known release --------------------------------------------------------


def calibration() -> list[dict]:
    """Row 16.4's lines: the census's dating by overlap (`survey.overlap.tables` and `date`, its own functions, no
    answer of IDTrack) of each release's own gene table, as the list of its gene ids, whole and cut to `CUT` ids drawn
    by `random.Random(SEED + release)` from the sorted ids; the releases read are checked against the census's stored
    record of its datings (`records/census/overlap.jsonl`)."""
    from idtrack_reproducibility.experiments.survey import census as CE
    from idtrack_reproducibility.experiments.survey import overlap as OV

    stored = {}
    for r in CE.read_rows(CE.rec("overlap.jsonl")):
        stored.setdefault(r["organism"], r["releases"])
        if all(o in stored for o, _ in ORGANISMS):
            break
    out = []
    for org, _ in ORGANISMS:
        rels, ids, _names, _pc, _pcn = OV.tables(org)
        if rels != stored.get(org):
            raise ValueError(f"{org}: the releases read ({rels[0]}-{rels[-1]}, {len(rels)}) are not the census's")
        for i, rel_ in enumerate(rels):
            own = sorted(g for g, m in ids.items() if (m >> i) & 1)
            cut = sorted(random.Random(SEED + rel_).sample(own, CUT))
            for which, values in (("whole", own), ("cut", cut)):
                d = OV.date(values, ids, len(rels))
                band = [rels[j] for j in d["band"]]
                lo, hi = min(band), max(band)
                out.append(dict(organism=org, release=rel_, list=which, ids=len(values), best=rels[d["best"]],
                                band_lo=lo, band_hi=hi, width=hi - lo + 1, holds=int(lo <= rel_ <= hi)))
    return out


def _text(columns: tuple, lines: list[dict]) -> str:
    return "\n".join(["\t".join(columns)] + ["\t".join(str(x[c]) for c in columns) for x in lines]) + "\n"


def calibration_text() -> str:
    return _text(("organism", "release", "list", "ids", "best", "band_lo", "band_hi", "width", "holds"), calibration())


def calibration_rows() -> list[Row]:
    """Row 16.4."""
    lines = read_tsv(REPOSITORY / CALIBRATION)
    out = []
    for org, word in ORGANISMS:
        for which, words in (("whole", "its whole list of gene ids"),
                             ("cut", f"{CUT} of its gene ids drawn with the seed {SEED} plus the release")):
            mine = [x for x in lines if x["organism"] == org and x["list"] == which]
            widths = [int(x["width"]) for x in mine]
            pop = (f"every release's own gene table of {word} in the truth store ({mine[0]['release']} to "
                   f"{mine[-1]['release']}), {words}, dated by the census's own dating by overlap "
                   "(survey.overlap.date: the band of releases not significantly fewer than the release with most, "
                   "read as its range)")
            holds = sum(int(x["holds"]) for x in mine)
            out.append(count(PART, "16.4", f"after.survey.dating_known.{word}.{which}.holds", "survey", "both", holds,
                             len(mine), f"{pop}: the tables whose range holds their own release", CALIBRATION))
            out.append(row(PART, "16.4", f"after.survey.dating_known.{word}.{which}.width_median", "survey", "both",
                           "releases", statistics.median(widths), f"{pop}: the median width of the range, in "
                           "releases", CALIBRATION, n=len(mine)))
            out.append(row(PART, "16.4", f"after.survey.dating_known.{word}.{which}.width_largest", "survey", "both",
                           "releases", max(widths), f"{pop}: the largest width of the range, in releases",
                           CALIBRATION, n=len(mine)))
            one_wide = sum(1 for x in mine if x["width"] == "1")
            out.append(count(PART, "16.4", f"after.survey.dating_known.{word}.{which}.single_release", "survey",
                             "both", one_wide, len(mine), f"{pop}: the tables dated to a single release",
                             CALIBRATION))
    return out


# --- row 16.5: the halves without repeated rows ---------------------------------------------------------------------


def halves_rows() -> list[Row]:
    """Row 16.5: two rows of the table of the halves are one where their estimates and judged units on both halves
    are equal (the same numbers under a second key)."""
    rows_ = [r for r in read_tsv(REPOSITORY / HALVES) if r["difference"] != ""]
    same = ("open_estimate", "open_units", "sealed_estimate", "sealed_units")
    groups = collections.defaultdict(list)
    for r in rows_:
        groups[tuple(r[c] for c in same)].append(r)
    differ = 0
    for g in groups.values():
        flags = {r["differs"] for r in g}
        if len(flags) != 1:
            raise ValueError(f"{', '.join(r['key'] for r in g)}: one set of numbers, intervals that disagree")
        differ += flags == {"1"}
    pop = ("the stated numbers with an interval of the difference of their halves (results/paper/halves.tsv), two "
           "numbers whose estimates and judged units on both halves are equal (one number under a second key) "
           "counted once")
    return [count(PART, "16.5", "after.halves.distinct", "paper", "both", len(groups), len(rows_),
                  f"{pop}: the distinct numbers", HALVES),
            count(PART, "16.5", "after.halves.distinct_differ", "paper", "both", differ, len(groups),
                  f"{pop}: those whose interval excludes zero", HALVES),
            row(PART, "16.5", "after.halves.distinct_one_in_twenty", "paper", "both", "count", len(groups) / 20,
                f"{pop}: one in twenty of the distinct numbers", HALVES, n=len(groups))]


# --- row 16.6: retired gene ids on one denominator -------------------------------------------------------------------


def tools_rows() -> list[Row]:
    """Row 16.6."""
    from idtrack_reproducibility.experiments.tools import score as TS
    from idtrack_reproducibility.paper.after import part3_tools as P3

    o = P3.outcomes()

    def decided(w):
        k = o[w]["kind"]
        return set(o[w].index[(k == "right") | k.str.startswith("wrong")])

    qids = sorted(decided("idtrack") & decided("followed"))
    pop = ("the kept lines of task a (an old human gene id to its gene at the release of the comparison) of the "
           "sealed half whose truth decides the answer of both IDTrack on recorded links and the service followed "
           "(right, or wrong in any way; undetermined for either left out)")
    out = []
    for w in ("idtrack", "followed"):
        d = o[w].loc[qids]
        right = (d["kind"] == "right").astype(int).to_numpy()
        lo, hi, _, _ = TS.boot(d["unit"].tolist(), right, [1] * len(d), [1] * len(d), P3.REPS, seed=P3.SEED)
        out.append(row(PART, "16.6", f"after.tools.decided_both.{w}_right", "tools", "sealed", "share",
                       share(int(right.sum()), len(d)), f"{pop}: the share {P3.WORDS[w]} answers right",
                       P3._source((w,)), k=int(right.sum()), n=len(d), low=lo, high=hi,
                       interval="bootstrap over lineages"))
    d, lo, hi = P3._paired(o, "idtrack", "followed", set(qids))
    out.append(row(PART, "16.6", "after.tools.decided_both.idtrack_minus_followed", "tools", "sealed", "points",
                   points(d), f"{pop}: the share IDTrack on recorded links answers right less the share the service "
                   "followed answers right, paired", P3._source(("idtrack", "followed")), n=len(qids),
                   low=points(lo), high=points(hi), interval="bootstrap over lineages"))
    return out


# --- row 16.7: IDTrack over every judged line of row 5.8 -------------------------------------------------------------


def walk_rows() -> list[Row]:
    """Row 16.7: the lines of row 5.8 on both halves that the rule of the reliability of answers judges, IDTrack's
    answer scored on every one of them, a line it leaves unanswered scoring nothing (as `part5_record_sequence`'s
    `_tier2_rule` scores the walk on every line)."""
    from idtrack_reproducibility.paper.after import part5_record_sequence as P5

    rows_ = [u for u in read_tsv(REPOSITORY / P5.TIER2_RELIABILITY) if u["in_lines"] == "1" and P5.in_half(u, "both")]
    judged = [u for u in rows_ if u["truth_kind"] == "one"]
    scores = [P5.rule_score(u["genes"].split(";") if u["decided_by"] else [], u["truth_gene"]) for u in judged]
    right, exact = sum(s[0] for s in scores), sum(s[1] for s in scores)
    base = (f"{T2_POP}, every line, answered or not, judged by the rule of the reliability of answers. "
            f"{P5.RELIABILITY_RULE}")
    lo, hi = P5.wilson(right, len(judged))
    org = HUMAN
    return [count(PART, "16.7", f"after.sequence.tier2_rule.both.lines_idtrack_exact.{org}", "reliability", "both",
                  exact, len(judged), f"{base}: the judged lines where IDTrack's answer ({P5.CALL}) is exactly the "
                  "truth's gene alone, a line it does not answer counted as not right", P5.TIER2_RELIABILITY),
            row(PART, "16.7", f"after.sequence.tier2_rule.both.lines_idtrack_right.{org}", "reliability", "both",
                "share", right / len(judged), f"{base}: the expected share right of the judged lines, IDTrack's "
                f"answer ({P5.CALL}), a line it does not answer scoring nothing", P5.TIER2_RELIABILITY,
                k=round(right, 2), n=len(judged), low=lo, high=hi, interval="wilson")]


# --- row 16.8: the recount's measured cost ---------------------------------------------------------------------------


def cost_rows() -> list[Row]:
    """Row 16.8: the steps that `recount.recount_core_hours` sums (`paper.keys.routes`), their measured processor
    hours and their wall time, the steps run one after another."""
    from idtrack_reproducibility.target import TARGET

    what = {"pbmc_1k_v3", "pbmc_1k_v3_GRCh38", f"pbmc_1k_v3_exon50_{TARGET}"}
    steps = [r for r in read_tsv(REPOSITORY / COSTS) if r["library"] == "pbmc_1k_v3" and r["kind"] in COUNTING
             and r["what"] in what]
    if sorted(r["kind"] for r in steps) != sorted(COUNTING):
        raise ValueError(f"the steps of the recount's cost are {[r['kind'] for r in steps]}")
    pop = ("the steps that count the pilot library (pbmc_1k_v3) again at the target release, as "
           "recount.recount_core_hours sums their reserved core hours: its reads, their alignment to GRCh38 (the "
           "genome index, built once and shared by the libraries, apart), their assignment to genes and their "
           "molecules")
    cpu = round(sum(float(r["cpu_hours"]) for r in steps), 4)
    wall = round(sum(float(r["wall_seconds"]) for r in steps) / 60, 2)
    return [row(PART, "16.8", "after.recount.recount_cost.cpu_hours", "recount", "both", "count", cpu,
                f"{pop}: the processor hours they measured, summed", COSTS, n=len(steps)),
            row(PART, "16.8", "after.recount.recount_cost.wall_minutes", "recount", "both", "count", wall,
                f"{pop}: their wall time in minutes, summed (the steps run one after another)", COSTS, n=len(steps))]


# --- row 16.9: HGNChelper on the approved symbols and the gene sets ---------------------------------------------------


def hgnchelper_rows() -> list[Row]:
    """Row 16.9."""
    import pandas as pd

    from idtrack_reproducibility.experiments import sealed_twin as ST
    from idtrack_reproducibility.experiments.knowledge import score as KS

    path = data_root() / KNOWLEDGE_LINES
    lines = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    census = lines[lines["collection"] == "census_hgnc"]
    census = census[KS.decided_by_all(census)]
    census = census.assign(unit=KS.unit_of(census))
    both = {h: d for h, d, _ in ST.frame_halves(census, KS.EXPERIMENT, "unit", "fold")}["both"]
    n = len(both)
    src = f"{KNOWLEDGE_LINES}: rows of census_hgnc that every route decides"
    pop = "the approved human symbols of the census of symbols that every route decides (both halves)"
    out = [count(PART, "16.9", "after.knowledge.approved_another_gene.hgnchelper", "knowledge", "both",
                 int((both["hgnchelper_out"] == "wrong").sum()), n,
                 f"{pop}: those HGNChelper answers with another gene", src),
           count(PART, "16.9", "after.knowledge.approved_no_gene.hgnchelper", "knowledge", "both",
                 int((both["hgnchelper_out"] == "none").sum()), n, f"{pop}: those HGNChelper answers with nothing",
                 src)]
    g = one(read_tsv(REPOSITORY / GENESETS_S), route="hgnchelper", members_half="sealed")
    sets = int(g["sets"])
    pop = ("the gene sets of MSigDB 6.0 (2017) read on their held-out members by HGNChelper, then today's names (the "
           "experiment's table of gene sets)")
    out.append(row(PART, "16.9", "after.knowledge.genesets.hgnchelper.not_whole", "knowledge", "sealed", "share",
                   int(g["with_member_lost"]) / sets, f"{pop}: the share of the sets not read back whole",
                   GENESETS_S, k=int(g["with_member_lost"]), n=sets))
    out.append(count(PART, "16.9", "after.knowledge.genesets.hgnchelper.another_gene", "knowledge", "sealed",
                     int(g["with_wrong_gene"]), sets, f"{pop}: the sets that gain another gene", GENESETS_S))
    return out


# --- row 16.10: every held-out reported name ---------------------------------------------------------------------------


def gwas_rows() -> list[Row]:
    """Row 16.10."""
    rates = read_tsv(REPOSITORY / GWAS_S)
    out = []
    for route, says in GWAS_ROUTES:
        r = one(rates, route=route, scope="sealed", subset="all")
        out.append(row(PART, "16.10", f"after.uc_gwas.every_name.{route}.right_1mb", "uc_gwas", "sealed", "share",
                       float(r["right_1mb_share"]), "the held-out reported names of the association papers, every one "
                       f"of them, approved today or not, read by {says}: the share matched to a gene within a megabase "
                       "of the paper's lead variant", GWAS_S, k=int(r["right_1mb"]), n=int(r["units"]),
                       low=float(r["right_1mb_lo"]), high=float(r["right_1mb_hi"]), interval="bootstrap over papers"))
    return out


# --- row 16.11: IDTrack's dating on the lists both published guessers answered ---------------------------------------


def guessers_rows() -> list[Row]:
    """Row 16.11: the stated lists of both halves that both published guessers (genevintage, cbGenes on the ids and on
    the symbols) and the dating by overlap answered, as `survey.analysis.guessers_common` draws them (its group
    `all`), read from each list's stored answers (`guessers_compared.jsonl`, IDTrack's answer on a held-out list in its
    sealed twin); the population and the dating by overlap are checked against the census's stored analysis."""
    from idtrack_reproducibility.experiments import fold as FO
    from idtrack_reproducibility.experiments.survey import analysis as AN

    held = {}
    with open(data_root() / GUESSERS_S, encoding="utf-8") as fh:
        for line in fh:
            r = json.loads(line)
            held[(r["list"], r["organism"])] = r
    lists = []
    with open(data_root() / GUESSERS, encoding="utf-8") as fh:
        for line in fh:
            r = json.loads(line)
            lists.append(held.get((r["list"], r["organism"]), r))
    both = {h: rs for h, rs, _ in FO.halves(lists, "survey", lambda r: r["series"])}["both"]
    others = [n for n in AN.ROUTES if n != AN.IDTRACK]
    pop = [r for r in both if r["stated"] and all(AN.supports(n, r["organism"]) for n in others)
           and all(n in r["answers"] for n in others)]

    def answer(a):
        return (None, tuple(a)) if isinstance(a, list) else (a, {a})

    with open(REPOSITORY / ANALYSIS, encoding="utf-8") as fh:
        stored = json.load(fh)["guessers_common_by_half"]["both"]["all_organisms"]["common"]["all"]
    overlap = sum(AN.held_by(answer(r["answers"]["overlap"]), r["stated"])[0] for r in pop)
    if (len(pop), overlap) != (stored["lists"], stored["overlap"]["stated_in_answer_set"]["k"]):
        raise ValueError(f"{len(pop)} lists, {overlap} held by overlap; the analysis {stored['lists']}, "
                         f"{stored['overlap']['stated_in_answer_set']['k']}")

    def held_by(r, within=False):
        if AN.IDTRACK not in r["answers"]:
            return False
        a = answer(r["answers"][AN.IDTRACK])
        return AN.held_by(a, r["stated"])[0] and (not within or AN.answer_size(a) <= AN.WITHIN)

    src = (f"{GUESSERS}; {GUESSERS_S} (IDTrack's answers on held-out lists); {ANALYSIS}: "
           "guessers_common_by_half.both.all_organisms.common.all")
    words = ("of the stated lists both published guessers and the dating by overlap were run on and answered (both "
             "halves, human and mouse), those whose range dated by IDTrack from its gene ids holds a stated release")
    out = []
    for name, within, more in (("idtrack_holds", False, ""),
                               ("idtrack_holds_within", True, f" and is at most {AN.WITHIN} releases wide")):
        s = AN.unit_share(pop, lambda r, w=within: held_by(r, w))
        out.append(row(PART, "16.11", f"after.survey.guessers_lists.{name}", "survey", "both", "share", s["k"] / s["n"],
                       f"{words}{more}; a list IDTrack did not answer is not held", src, k=s["k"], n=s["n"],
                       low=s["lo"], high=s["hi"], interval="bootstrap over series"))
    return out


# --- row 16.12: the network's held-out links and the Human Cell Atlas's rule --------------------------------------------


def network_held() -> list[dict]:
    """Row 16.12's lines: the links of the network's table `NETWORK_TABLE` (score 700 or more) of the sealed half,
    as `crossmodal.network.edges` reads and counts them (`link_halves`, `count`, `kept_right_intervals`, its draws and
    seed), split by whether both proteins are held out or one is open; the sealed half's counts are checked against
    the stored `edges_sealed.tsv`."""
    from idtrack_reproducibility.experiments.crossmodal import common as C
    from idtrack_reproducibility.experiments.crossmodal.network import edges as E
    from idtrack_reproducibility.experiments.crossmodal.network import fetch as F

    v, org = NETWORK_TABLE[1:].split(":")
    lines = C.read_tsv(C.scores(LABEL, E.TASK, "lines.tsv.gz"))
    ln = lines[lines["table"] == NETWORK_TABLE]
    first = ln.drop_duplicates("row")
    fold_of, unit_of = dict(zip(first["row"], first["fold"])), dict(zip(first["row"], first["unit"]))
    d = ln[ln["route"] == "idtrack"]
    cls = {"idtrack": dict(zip(d["row"], d["class"]))}
    answered = {"idtrack": dict(zip(d["row"], d["answer"] != ""))}
    links = []
    with C.open_text(C.raw(E.TASK, F.path(v, org, "links"))) as fh:
        next(fh)
        for line in fh:
            p1, p2, s = line.split()
            if p1 >= p2 or int(s) < 700:
                continue
            links.append((p1.split(".", 1)[1], p2.split(".", 1)[1]))
    sealed = {h: hl for h, hl, _ in E.link_halves(links, fold_of, unit_of)}["sealed"]
    out = []
    for kind, keep in (("sealed", lambda lk: True),
                       ("both_held_out", lambda lk: fold_of[lk[0]] == "sealed" and fold_of[lk[1]] == "sealed"),
                       ("one_open", lambda lk: "open" in (fold_of[lk[0]], fold_of[lk[1]]))):
        hl = [lk for lk in sealed if keep(lk)]
        counts, flags = E.count(hl, cls, answered)
        ci, judged = E.kept_right_intervals(hl, unit_of, flags)
        x = counts["idtrack"]
        out.append(dict(table=NETWORK_TABLE, route="idtrack", links_of=kind, links=x["links"], kept=x["kept"],
                        kept_right=x["kept_right"], kept_right_share=repr(x["kept_right"] / x["links"]),
                        kept_right_low=repr(float(ci["idtrack"][0])), kept_right_high=repr(float(ci["idtrack"][1])),
                        judged_units=judged))
    stored = one(read_tsv(REPOSITORY / NETWORK_EDGES_S), table=NETWORK_TABLE, route="idtrack", half="sealed")
    whole = out[0]
    if (whole["links"], whole["kept_right"], whole["judged_units"]) != (
            int(stored["links"]), int(stored["kept_right"]), int(stored["judged_units"])):
        raise ValueError(f"the sealed half's links ({whole}) are not the stored table's ({stored})")
    if out[1]["links"] + out[2]["links"] != whole["links"]:
        raise ValueError("the held-out links do not split into those of two held-out proteins and of one open")
    return out


def network_text() -> str:
    return _text(("table", "route", "links_of", "links", "kept", "kept_right", "kept_right_share", "kept_right_low",
                  "kept_right_high", "judged_units"), network_held())


def network_rows() -> list[Row]:
    """Row 16.12."""
    x = one(read_tsv(REPOSITORY / NETWORK_HELD), links_of="both_held_out")
    out = [row(PART, "16.12", f"after.crossmodal.network_both_held_out.{slug(NETWORK_TABLE)}", "crossmodal", "sealed",
               "share", float(x["kept_right_share"]), f"the links of the network's table {NETWORK_TABLE} (score 700 "
               "or more) of the held-out half whose two proteins are both held out: the share IDTrack keeps on the "
               "right gene (both proteins answered right), with the experiment's bootstrap over the proteins' units "
               f"({x['judged_units']} proteins)", NETWORK_HELD, k=int(x["kept_right"]), n=int(x["links"]),
               low=float(x["kept_right_low"]), high=float(x["kept_right_high"]),
               interval="bootstrap over protein units")]
    r = one(read_tsv(REPOSITORY / FOLLOWED), organism=HUMAN, route="hca_rule", subset="a1+astar", block="history",
            half="sealed")
    out.append(row(PART, "16.12", "after.tools.hca_rule.right", "tools", "sealed", "share", float(r["rate_und_wrong"]),
                   "the human retired gene ids of the scorecard's row (tools.old_ids: lines of the block history, "
                   "families A1 and A*, the sealed half) read by the Human Cell Atlas's validation rule for retired "
                   "ids (one successor per id among the events scored above 0, followed to the reference; hca_rule): "
                   "the share right, an undetermined line counted not right", FOLLOWED, k=int(r["right"]),
                   n=int(r["lines"]), low=float(r["boot_low_und_wrong"]), high=float(r["boot_high_und_wrong"]),
                   interval="bootstrap over lineages"))
    return out


# --- the part -------------------------------------------------------------------------------------------------------


def tables() -> dict[str, str]:
    """{path in the repository: text} of the tables this part stores under `results/paper/after/` and reads: each
    computed again from the data root, and checked there against the stored records it rests on."""
    return {CALIBRATION: calibration_text(), NETWORK_HELD: network_text()}


def rows() -> list[Row]:
    """Every row of part 5.16, in the order of the note."""
    return (distinct_rows() + kinds_rows() + dating_rows() + calibration_rows() + halves_rows() + tools_rows()
            + walk_rows() + cost_rows() + hgnchelper_rows() + gwas_rows() + guessers_rows() + network_rows())
