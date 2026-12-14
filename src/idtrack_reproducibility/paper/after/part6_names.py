"""Part 5.6 of the table of analyses made after the opening: names read through time (rows 6.1 to 6.6 of the paper's
note), from the published sealed twins of the experiments `uc_lncrna` and `uc_gwas`, from IDTrack's own datings of
each paper's names, from the primers experiment's scored lines and from the table of the halves.

Every row reads a stored table as the experiment wrote it: the rates of the names printed with their primers per
route, the same names read with the release IDTrack finds for the paper's own names beside the reading with no
release, the published signatures computed again, the names association studies report judged by the place of the
paper's lead variant, and the band of releases a paper's names date to. The intervals are the experiments' own (a
bootstrap over papers). Row 6.6 compares, name by name, the answers of the two routes of the scorecard's row of
primers, and gives the open half of the scorecard's difference for the association papers.
"""

from __future__ import annotations

import json
import statistics

from idtrack_reproducibility.paper.after.base import Row
from idtrack_reproducibility.paper.after.common import REPOSITORY, data_root, one, read_tsv, row
from idtrack_reproducibility.paper.sources import LABEL

PART = "5.6"
LNC = f"results/experiments/sealed/uc_lncrna/scores/{LABEL}"
"""The sealed twins of the primers' scores, relative to the repository."""
SIGNATURES = f"results/experiments/sealed/uc_lncrna/signatures/{LABEL}/summary_sealed.tsv"
GWAS = f"results/experiments/sealed/uc_gwas/scores/{LABEL}/rates_sealed.tsv"
LNC_DATING = f"experiments/uc_lncrna/answers/{LABEL}/manifest.json"
"""IDTrack's dating of each paper's names (`self_dated`: the band `<first>-<last>`, or one release), relative to the
data root."""
GWAS_DATING = f"experiments/uc_gwas/answers/{LABEL}/self_dating.tsv.gz"
"""IDTrack's dating of each association paper's names (`band`: the releases, `|`-separated), relative to the data
root."""
CLONE = ("clone", "cited_and_clone")
"""The signatures written with a clone-based name: those the rule of such names took and those the citations took that
are written with one (as `uc_lncrna.signatures` sums them)."""
KINDS = (("clone", "clone-based names"), ("accession", "accession-based names"),
         ("loc", "NCBI's placeholders LOC<n>"), ("cdna", "cDNA names"))
"""The kinds of association names of row 6.2 (`changed_kind_<kind>` of the rates)."""
GWAS_ROUTES = (("idtrack_date", "IDTrack given the paper's date"), ("composite", "the authors' recipe of five sources"),
               ("committee", "the committee's checker"))
WITHIN = 3
"""Row 6.5: a band of at most this many releases."""


def width(band: str) -> int:
    """The number of releases of a band written `<first>-<last>` or as one release."""
    p = band.split("-")
    return int(p[-1]) - int(p[0]) + 1 if len(p) == 2 else 1


def band_widths(rows: list[dict]) -> list[int]:
    """The widths of the bands of the papers that have one (`band`: releases separated by `|`)."""
    return [len([x for x in r["band"].split("|") if x]) for r in rows if r["band"].strip("|")]


# --- rows 6.1 and 6.3: the names printed with their primers --------------------------------------------------------


def primers_rows() -> list[Row]:
    """Row 6.1: the held-out names printed with their primers, read by hand and by IDTrack with the release read from
    the paper's own names; row 6.3: the names that named more than one gene over the releases, dated and undated."""
    src = f"{LNC}/rates_sealed.tsv"
    rates = read_tsv(REPOSITORY / src)
    pop = "the held-out names printed with their primers (uc_lncrna.primers_names)"
    out = []
    r = one(rates, truth="primer", stratum="all", route="by_hand", fold="sealed")
    out.append(row(PART, "6.1", "after.uc_lncrna.by_hand_right", "uc_lncrna", "sealed", "share",
                   float(r["right_share"]), f"{pop}: read right by hand (the archives searched release by release)",
                   src, k=int(r["right"]), n=int(r["n"]), low=r["right_lo"], high=r["right_hi"],
                   interval="bootstrap over papers"))
    r = one(rates, truth="primer", stratum="all", route="idtrack_self_dated", fold="sealed")
    n = int(r["n"])
    what = f"{pop}, read by IDTrack at the release it reads from the paper's own names"
    out.append(row(PART, "6.1", "after.uc_lncrna.dated_right", "uc_lncrna", "sealed", "share", float(r["right_share"]),
                   f"{what}: right (the primers' gene alone)", src, k=int(r["right"]), n=n, low=r["right_lo"],
                   high=r["right_hi"], interval="bootstrap over papers"))
    out.append(row(PART, "6.1", "after.uc_lncrna.dated_tie", "uc_lncrna", "sealed", "count", int(r["tie"]),
                   f"{what}: a tie that holds the primers' gene and another", src, k=int(r["tie"]), n=n))
    out.append(row(PART, "6.1", "after.uc_lncrna.dated_another", "uc_lncrna", "sealed", "share",
                   float(r["wrong_share"]), f"{what}: another gene", src, k=int(r["wrong"]), n=n, low=r["wrong_lo"],
                   high=r["wrong_hi"], interval="bootstrap over papers"))
    out.append(row(PART, "6.1", "after.uc_lncrna.dated_none", "uc_lncrna", "sealed", "count", int(r["none"]),
                   f"{what}: no answer", src, k=int(r["none"]), n=n))

    src = f"{LNC}/dated_sealed.tsv"
    r = one(read_tsv(REPOSITORY / src), fold="sealed", truth="primer", lines="reused")
    n = int(r["questions"])
    pop = "the held-out names that named more than one gene over the releases (uc_lncrna.primers_reused_names)"
    for reading, words in (("dated", "at the release IDTrack reads from the paper's own names"),
                           ("undated", "with no release")):
        for what, unit, desc in (("right", "share", "right"), ("tie", "count", "a tie that holds the primers' gene"),
                                 ("wrong", "share", "another gene")):
            k = int(r[f"{reading}_{what}"])
            name = f"after.uc_lncrna.reused_{reading}_{'another' if what == 'wrong' else what}"
            if unit == "share":
                out.append(row(PART, "6.3", name, "uc_lncrna", "sealed", "share", float(r[f"{reading}_{what}_share"]),
                               f"{pop}, read by IDTrack {words}: {desc}", src, k=k, n=n, low=r[f"{reading}_{what}_lo"],
                               high=r[f"{reading}_{what}_hi"], interval="bootstrap over papers"))
            else:
                out.append(row(PART, "6.3", name, "uc_lncrna", "sealed", "count", k,
                               f"{pop}, read by IDTrack {words}: {desc}", src, k=k, n=n))
    return out


# --- row 6.2: association names by kind ----------------------------------------------------------------------------


def gwas_rows() -> list[Row]:
    """Row 6.2: the held-out reported names that are no approved symbol today, by kind of name, read as a gene within
    a megabase of the paper's lead variant, per route."""
    rates = read_tsv(REPOSITORY / GWAS)
    out = []
    for kind, words in KINDS:
        for route, rwords in GWAS_ROUTES:
            r = one(rates, route=route, scope="sealed", subset=f"changed_kind_{kind}")
            out.append(row(PART, "6.2", f"after.uc_gwas.{kind}.{route}", "uc_gwas", "sealed", "share",
                           float(r["right_1mb_share"]),
                           f"the held-out reported names that are no approved symbol today (uc_gwas.names), {words}: "
                           f"the share {rwords} reads as a gene within a megabase of the paper's lead variant", GWAS,
                           k=int(r["right_1mb"]), n=int(r["units"]), low=r["right_1mb_lo"], high=r["right_1mb_hi"],
                           interval="bootstrap over papers"))
    return out


# --- row 6.4: the signatures over both halves ----------------------------------------------------------------------


def signatures_rows() -> list[Row]:
    """Row 6.4: the published signatures written with a clone-based name, both halves, per route: computed whole, and
    with the published association found again (computed whole and worse survival found); the same by hand on the
    sealed half."""
    rows = read_tsv(REPOSITORY / SIGNATURES)
    out = []

    def summed(fold, route, column):
        return sum(int(one(rows, fold=fold, stratum=s, route=route)[column]) for s in CLONE)

    for fold, routes in (("both", (("idtrack_undated", "IDTrack with no release"),
                                   ("newest", "the newest archived table"), ("by_hand", "the search by hand"))),
                         ("sealed", (("by_hand", "the search by hand"),))):
        n = summed(fold, routes[0][0], "signatures")
        pop = ("the published signatures written with a clone-based name "
               f"({'both halves' if fold == 'both' else 'held out'})")
        for route, words in routes:
            out.append(row(PART, "6.4", f"after.uc_lncrna.signatures_{fold}.{route}.whole", "uc_lncrna", fold, "count",
                           summed(fold, route, "whole"), f"{pop}: those {words} computes whole", SIGNATURES,
                           k=summed(fold, route, "whole"), n=n))
            out.append(row(PART, "6.4", f"after.uc_lncrna.signatures_{fold}.{route}.found_again", "uc_lncrna", fold,
                           "count", summed(fold, route, "worse_whole"),
                           f"{pop}: those {words} computes whole with the published association found again "
                           "(log-rank p below 0.05, hazard ratio above 1)", SIGNATURES,
                           k=summed(fold, route, "worse_whole"), n=n))
    return out


# --- row 6.5: the width of the band a paper's names date to ---------------------------------------------------------


def bands_rows() -> list[Row]:
    """Row 6.5: per experiment, the papers whose names IDTrack dated together; the median width in releases of the
    band they date to, and the papers whose band is at most `WITHIN` releases wide."""
    with open(data_root() / LNC_DATING, encoding="utf-8") as fh:
        lnc = [width(v) for v in json.load(fh)["self_dated"].values() if v]
    gwas = band_widths(read_tsv(data_root() / GWAS_DATING))
    out = []
    for exp, w, src, words in (("uc_lncrna", lnc, LNC_DATING, "papers that print primers"),
                               ("uc_gwas", gwas, GWAS_DATING, "association papers")):
        pop = f"the {words} whose names IDTrack dated together, every paper of the experiment"
        out.append(row(PART, "6.5", f"after.{exp}.band_width_median", exp, "both", "releases", statistics.median(w),
                       f"{pop}: the median width in releases of the band they date to", src, n=len(w)))
        k = sum(x <= WITHIN for x in w)
        out.append(row(PART, "6.5", f"after.{exp}.band_within_three", exp, "both", "count", k,
                       f"{pop}: those whose band is at most {WITHIN} releases wide", src, k=k, n=len(w)))
    return out


# --- row 6.6: the two routes of the scorecard's rows of printed names ------------------------------------------------


LNC_LINES = f"experiments/uc_lncrna/scores/{LABEL}/lines.tsv"
"""The primers experiment's scored lines (`uc_lncrna.score`: one line per name, truth and route, with its answer),
relative to the data root."""
HALVES = "results/paper/halves.tsv"
"""The table of the halves (`paper.halves`), relative to the repository."""
HALF_WORDS = {"sealed": "the sealed half without the papers seen", "open": "the open half",
              "both": "both halves without the papers seen"}


def answer_set(answer: str) -> frozenset:
    """A route's answer as the experiment scores it (`uc_lncrna.score.outcome`): its genes, `|`-separated."""
    return frozenset(x for x in answer.split("|") if x)


def same_answer_rows() -> list[Row]:
    """Row 6.6: of the names printed with their primers (truth `primer`), those to which IDTrack given no release and
    the newest archived table give the identical answer (the same genes, or both none), on each half by the fold's
    rule (`uc_lncrna.score.halves`), and the papers in which the other names lie; and the open half of the
    scorecard's difference for the association papers (IDTrack less the authors' recipe), read from the table of the
    halves."""
    from idtrack_reproducibility.experiments.uc_lncrna import score as SC

    by = {}
    for r in read_tsv(data_root() / LNC_LINES):
        if r["truth"] == "primer" and r["route"] in ("idtrack_undated", "newest"):
            by.setdefault((r["unit"], r["name"]), dict(unit=r["unit"], fold=r["fold"]))[r["route"]] = r["answer"]
    lines = list(by.values())
    if any(set(x) != {"unit", "fold", "idtrack_undated", "newest"} for x in lines):
        raise ValueError("a name printed with its primers lacks one of the two routes")
    out = []
    for half, part, _left in SC.halves(lines):
        same = [x for x in part if answer_set(x["idtrack_undated"]) == answer_set(x["newest"])]
        differ = {x["unit"] for x in part if answer_set(x["idtrack_undated"]) != answer_set(x["newest"])}
        pop = f"the names printed with their primers ({HALF_WORDS[half]})"
        out.append(row(PART, "6.6", f"after.uc_lncrna.same_answer.{half}", "uc_lncrna", half, "count", len(same),
                       f"{pop}: those to which IDTrack given no release and the newest archived table give the "
                       "identical answer (the same genes, or both none)", LNC_LINES, k=len(same), n=len(part)))
        out.append(row(PART, "6.6", f"after.uc_lncrna.same_answer_differing_papers.{half}", "uc_lncrna", half,
                       "count", len(differ), f"{pop}: the papers in which the names lie to which the two routes give "
                       "different answers", LNC_LINES, k=len(differ), n=len({x["unit"] for x in part})))
    r = one(read_tsv(REPOSITORY / HALVES), key="uc_gwas.margin_points")
    out.append(row(PART, "6.6", "after.uc_gwas.margin_points_open", "uc_gwas", "open", "points",
                   100 * float(r["open_estimate"]), "the names reported by association papers of the open half: the "
                   "share IDTrack reads right less the share the authors' recipe of five sources reads right, paired, "
                   "in points (the scorecard's difference on the open half)", HALVES, n=int(r["open_units"]),
                   low=100 * float(r["open_low"]), high=100 * float(r["open_high"]),
                   interval="bootstrap over papers"))
    return out


def rows() -> list[Row]:
    """Every row of part 5.6, in the order of the note."""
    out = primers_rows() + gwas_rows() + signatures_rows() + bands_rows() + same_answer_rows()
    return sorted(out, key=lambda r: tuple(int(x) for x in r.row.split(".")))
