"""Part 5.6 of the table of analyses made after the opening: names read through time (rows 6.1 to 6.5 of the paper's
note), from the published sealed twins of the experiments `uc_lncrna` and `uc_gwas` and from IDTrack's own datings of
each paper's names.

Every row reads a stored table as the experiment wrote it: the rates of the names printed with their primers per
route, the same names read with the release IDTrack finds for the paper's own names beside the reading with no
release, the published signatures computed again, the names association studies report judged by the place of the
paper's lead variant, and the band of releases a paper's names date to. The intervals are the experiments' own (a
bootstrap over papers).
"""

from __future__ import annotations

import csv
import gzip
import json
import statistics
from pathlib import Path

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.paper.after.base import Row

REPOSITORY = Path(__file__).resolve().parents[4]
LABEL = "0.2.0"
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


def _read(path: Path) -> list[dict]:
    with (gzip.open(path, "rt", encoding="utf-8", newline="") if path.suffix == ".gz" else
          open(path, encoding="utf-8", newline="")) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _repo(rel: str) -> list[dict]:
    return _read(REPOSITORY / rel)


def _data(rel: str) -> Path:
    return Path(CFG.get().experiments).parent / rel


def _num(x) -> str:
    if isinstance(x, int):
        return str(x)
    return f"{float(x):.6f}".rstrip("0").rstrip(".")


def _row(row, name, experiment, half, unit, value, k="", n="", low="", high="", interval="", definition="",
         source="") -> Row:
    end = lambda x: "" if x in ("", None) else _num(x)  # noqa: E731
    return Row(PART, row, name, experiment, half, unit, value if isinstance(value, str) else _num(value), end(k),
               end(n), end(low), end(high), interval, definition, source)


def one(rows: list[dict], **where) -> dict:
    """The one row of `rows` whose columns equal `where`."""
    hit = [r for r in rows if all(r[c] == v for c, v in where.items())]
    if len(hit) != 1:
        raise ValueError(f"{len(hit)} rows for {where}")
    return hit[0]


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
    rates = _repo(src)
    pop = "the held-out names printed with their primers (uc_lncrna.primers_names)"
    out = []
    r = one(rates, truth="primer", stratum="all", route="by_hand", fold="sealed")
    out.append(_row("6.1", "after.uc_lncrna.by_hand_right", "uc_lncrna", "sealed", "share", float(r["right_share"]),
                    int(r["right"]), int(r["n"]), r["right_lo"], r["right_hi"], "bootstrap over papers",
                    f"{pop}: read right by hand (the archives searched release by release)", src))
    r = one(rates, truth="primer", stratum="all", route="idtrack_self_dated", fold="sealed")
    n = int(r["n"])
    what = f"{pop}, read by IDTrack at the release it reads from the paper's own names"
    out.append(_row("6.1", "after.uc_lncrna.dated_right", "uc_lncrna", "sealed", "share", float(r["right_share"]),
                    int(r["right"]), n, r["right_lo"], r["right_hi"], "bootstrap over papers",
                    f"{what}: right (the primers' gene alone)", src))
    out.append(_row("6.1", "after.uc_lncrna.dated_tie", "uc_lncrna", "sealed", "count", int(r["tie"]), int(r["tie"]),
                    n, definition=f"{what}: a tie that holds the primers' gene and another", source=src))
    out.append(_row("6.1", "after.uc_lncrna.dated_another", "uc_lncrna", "sealed", "share",
                    float(r["wrong_share"]), int(r["wrong"]), n, r["wrong_lo"], r["wrong_hi"],
                    "bootstrap over papers", f"{what}: another gene", src))
    out.append(_row("6.1", "after.uc_lncrna.dated_none", "uc_lncrna", "sealed", "count", int(r["none"]),
                    int(r["none"]), n, definition=f"{what}: no answer", source=src))

    src = f"{LNC}/dated_sealed.tsv"
    r = one(_repo(src), fold="sealed", truth="primer", lines="reused")
    n = int(r["questions"])
    pop = "the held-out names that named more than one gene over the releases (uc_lncrna.primers_reused_names)"
    for reading, words in (("dated", "at the release IDTrack reads from the paper's own names"),
                           ("undated", "with no release")):
        for what, unit, desc in (("right", "share", "right"), ("tie", "count", "a tie that holds the primers' gene"),
                                 ("wrong", "share", "another gene")):
            k = int(r[f"{reading}_{what}"])
            name = f"after.uc_lncrna.reused_{reading}_{'another' if what == 'wrong' else what}"
            if unit == "share":
                out.append(_row("6.3", name, "uc_lncrna", "sealed", "share", float(r[f"{reading}_{what}_share"]), k, n,
                                r[f"{reading}_{what}_lo"], r[f"{reading}_{what}_hi"], "bootstrap over papers",
                                f"{pop}, read by IDTrack {words}: {desc}", src))
            else:
                out.append(_row("6.3", name, "uc_lncrna", "sealed", "count", k, k, n,
                                definition=f"{pop}, read by IDTrack {words}: {desc}", source=src))
    return out


# --- row 6.2: association names by kind ----------------------------------------------------------------------------


def gwas_rows() -> list[Row]:
    """Row 6.2: the held-out reported names that are no approved symbol today, by kind of name, read as a gene within
    a megabase of the paper's lead variant, per route."""
    rates = _repo(GWAS)
    out = []
    for kind, words in KINDS:
        for route, rwords in GWAS_ROUTES:
            r = one(rates, route=route, scope="sealed", subset=f"changed_kind_{kind}")
            out.append(_row("6.2", f"after.uc_gwas.{kind}.{route}", "uc_gwas", "sealed", "share",
                            float(r["right_1mb_share"]), int(r["right_1mb"]), int(r["units"]), r["right_1mb_lo"],
                            r["right_1mb_hi"], "bootstrap over papers",
                            f"the held-out reported names that are no approved symbol today (uc_gwas.names), {words}: "
                            f"the share {rwords} reads as a gene within a megabase of the paper's lead variant", GWAS))
    return out


# --- row 6.4: the signatures over both halves ----------------------------------------------------------------------


def signatures_rows() -> list[Row]:
    """Row 6.4: the published signatures written with a clone-based name, both halves, per route: computed whole, and
    with the published association found again (computed whole and worse survival found); the same by hand on the
    sealed half."""
    rows = _repo(SIGNATURES)
    out = []

    def summed(fold, route, column):
        return sum(int(one(rows, fold=fold, stratum=s, route=route)[column]) for s in CLONE)

    for fold, routes in (("both", (("idtrack_undated", "IDTrack with no release"),
                                   ("newest", "the newest archived table"), ("by_hand", "the search by hand"))),
                         ("sealed", (("by_hand", "the search by hand"),))):
        n = summed(fold, routes[0][0], "signatures")
        pop = (f"the published signatures written with a clone-based name ({'both halves' if fold == 'both' else 'held out'})")
        for route, words in routes:
            out.append(_row("6.4", f"after.uc_lncrna.signatures_{fold}.{route}.whole", "uc_lncrna", fold, "count",
                            summed(fold, route, "whole"), summed(fold, route, "whole"), n,
                            definition=f"{pop}: those {words} computes whole", source=SIGNATURES))
            out.append(_row("6.4", f"after.uc_lncrna.signatures_{fold}.{route}.found_again", "uc_lncrna", fold,
                            "count", summed(fold, route, "worse_whole"), summed(fold, route, "worse_whole"), n,
                            definition=f"{pop}: those {words} computes whole with the published association found "
                                       "again (log-rank p below 0.05, hazard ratio above 1)", source=SIGNATURES))
    return out


# --- row 6.5: the width of the band a paper's names date to ---------------------------------------------------------


def bands_rows() -> list[Row]:
    """Row 6.5: per experiment, the papers whose names IDTrack dated together; the median width in releases of the
    band they date to, and the papers whose band is at most `WITHIN` releases wide."""
    with open(_data(LNC_DATING), encoding="utf-8") as fh:
        lnc = [width(v) for v in json.load(fh)["self_dated"].values() if v]
    gwas = band_widths(_read(_data(GWAS_DATING)))
    out = []
    for exp, w, src, words in (("uc_lncrna", lnc, LNC_DATING, "papers that print primers"),
                               ("uc_gwas", gwas, GWAS_DATING, "association papers")):
        pop = f"the {words} whose names IDTrack dated together, every paper of the experiment"
        out.append(_row("6.5", f"after.{exp}.band_width_median", exp, "both", "number", statistics.median(w),
                        n=len(w), definition=f"{pop}: the median width in releases of the band they date to",
                        source=src))
        k = sum(x <= WITHIN for x in w)
        out.append(_row("6.5", f"after.{exp}.band_within_three", exp, "both", "count", k, k, len(w),
                        definition=f"{pop}: those whose band is at most {WITHIN} releases wide", source=src))
    return out


def rows() -> list[Row]:
    """Every row of part 5.6, in the order of the note."""
    out = primers_rows() + gwas_rows() + signatures_rows() + bands_rows()
    return sorted(out, key=lambda r: tuple(int(x) for x in r.row.split(".")))
