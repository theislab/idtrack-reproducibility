"""The scorecard: for each kind of identifier, one call against the careful route fixed for that kind, with a verdict
by a margin fixed before the fold is opened (docs/paper.md, "The scorecard").

Its constants are one constant of `paper.design`, `SCORECARD` (its margin in points, its verdicts in words and its
rows), which the list of stated numbers prints whole (`stated.write_list`, column `constant`). A row of the scorecard
names three stated numbers of the list by their keys: IDTrack's share on the sealed half, the careful route's share on
the same units, and their paired difference with its 95 % interval (`sign` turns a difference written as the careful
route less IDTrack around). `verdict` gives the row's verdict from the difference alone, by the verdicts of
`design.SCORECARD`; under `values.SMALL` judged units, or where an end of the difference's interval is missing, it is
*few*. A share whose bootstrap interval has no spread takes Wilson's over the judged units (`values.no_spread`), as
the printed number does. The sentence that states a number of a row in words says the row's verdict (`words`): the
keys `scorecard.verdict.<n>` read it from this table, and the manuscript's sentences for another outcome take their
wording from it.

`write` reads the three numbers of every row from the stored list (as `paper.halves` reads a row: from the file and the
path the list holds) and writes the table into this repository (`FILE`); before the fold is opened the sealed numbers
are awaited and the row's cells are empty. Extended Data Table 1 and the keys `scorecard.*` read that file.
"""
from __future__ import annotations

import csv
import io
from pathlib import Path
from typing import Any

from idtrack_reproducibility.paper import design
from idtrack_reproducibility.paper import halves as H
from idtrack_reproducibility.paper.values import SMALL

__all__ = ["COLUMNS", "FILE", "PRINTED_COLUMNS", "TO", "few", "margin", "printed", "read", "text", "to_words",
           "verdict", "write"]

FILE = "results/paper/scorecard.tsv"
"""The scorecard, in this repository."""
COLUMNS = ("kind", "experiment", "comparator", "idtrack_key", "comparator_key", "difference_key", "idtrack",
           "idtrack_low", "idtrack_high", "units", "careful", "careful_low", "careful_high", "difference",
           "difference_low", "difference_high", "margin", "verdict")


def margin() -> float:
    """The margin as a share (`design.SCORECARD["margin_points"]` points)."""
    return design.SCORECARD["margin_points"] / 100


def verdict(difference: tuple[float, float, float], units: int, m: float | None = None) -> str:
    """The verdict of a row from its difference [estimate, low, high] (IDTrack less the careful route) and the
    judged units of its cell (`design.SCORECARD["verdicts"]`)."""
    m = margin() if m is None else m
    _, lo, hi = difference
    if units < SMALL or any(x is None or x != x for x in (lo, hi)):
        return "few"
    if lo > 0:
        return "ahead"
    if lo >= -m:
        return "within"
    if hi < -m:
        return "behind"
    return "between"


def _rows_by_key(repository: Path) -> dict[str, dict[str, str]]:
    return {r["key"]: r for r in H._list(repository)}


def _value(row: dict[str, str] | None, repository: Path, data: Path | None, share: bool = False) -> list[Any] | None:
    if row is None:
        return None
    path = H._path(row)
    if isinstance(path, dict):
        path = {"where": path.get("where") or {}, "column": list(path["column"])[:4],
                **({"turned": True} if path.get("turned") else {})}
    return H._read(row["file"], path, repository, data, share)


def read(repository: Path, data: Path | None = None) -> list[dict[str, Any]]:
    """The scorecard's records, one per row of `design.SCORECARD["rows"]`, in its order."""
    listed = _rows_by_key(repository)
    out = []
    for row in design.SCORECARD["rows"]:
        rec: dict[str, Any] = {"kind": row["kind"], "experiment": row["experiment"], "comparator": row["comparator"],
                               "idtrack_key": row["idtrack"], "comparator_key": row.get("careful", ""),
                               "difference_key": row.get("difference", ""), "margin": margin()}
        idt = _value(listed.get(row["idtrack"]), repository, data, share=True)
        careful = _value(listed.get(row.get("careful", "")), repository, data, share=True)
        diff = _value(listed.get(row.get("difference", "")), repository, data)
        for prefix, got in (("idtrack", idt), ("careful", careful)):
            rec[prefix], rec[f"{prefix}_low"], rec[f"{prefix}_high"] = (got[:3] if got else (None, None, None))
        rec["units"] = idt[3] if idt else None
        if diff:
            sign = row.get("sign", 1)
            d, lo, hi = (sign * diff[0], *sorted((sign * diff[1], sign * diff[2])))
            rec.update(difference=d, difference_low=lo, difference_high=hi,
                       verdict=verdict((d, lo, hi), int(diff[3])))
        else:
            few = rec["units"] is not None and rec["units"] < SMALL
            awaited = idt is None and row.get("careful")
            rec.update(difference=None, difference_low=None, difference_high=None,
                       verdict="" if awaited else "few" if few else "none")
        out.append(rec)
    return out


def text(repository: Path, data: Path | None = None) -> str:
    """The scorecard's text from the stored list, as `write` writes it."""
    buf = io.StringIO()
    w = csv.writer(buf, delimiter="\t", lineterminator="\n")
    w.writerow(COLUMNS)
    for rec in read(repository, data):
        w.writerow([H._cell(rec[c]) for c in COLUMNS])
    return buf.getvalue()


def write(repository: Path, data: Path | None = None) -> Path:
    """Write the scorecard (`FILE`) from the stored list; return its path."""
    path = Path(repository) / FILE
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text(repository, data), encoding="utf-8")
    return path


# ---- Extended Data Table 1 -----------------------------------------------------------------------------------------

PRINTED_COLUMNS = ("kind", "call", "idtrack", "careful", "difference", "verdict")
"""The columns of Extended Data Table 1: the kind, how IDTrack was called, the two shares, their difference and the
verdict; under each kind, a row across the table names its careful route and its population (`printed`)."""


SET_MARK = "$^{\\mathrm{b}}$"
"""The note of a row whose scored set was fixed after its rates had been read (`design.SCORECARD_PRINTED`,
`set_after_rates`): a lettered footnote, b, the second in the table's order of rows; the note under the table says what
it means."""


def _after_cell(name: str, interval: bool = False, few: bool = False, share: bool = False) -> str:
    """A number of the table of analyses made after the opening as the manuscript prints it, a difference with its
    interval, its ends joined by "to" as every difference of the table is (`TO`; a share's interval, joined by a dash,
    where `share`); on fewer than `values.SMALL` judged units, a share as its count, k of n, with no interval."""
    if few:
        return f"\\aftk{{{name}}} of \\aftn{{{name}}}"
    ends = f" (\\aftlow{{{name}}}{'--' if share else TO}\\afthigh{{{name}}})" if interval else ""
    return f"\\aft{{{name}}}{ends}"


TO = " to "
"""What joins the two ends of a difference's interval in Extended Data Table 1 (and Figure 8b): a word, since a dash
between two negative numbers reads as a sign."""


def to_words(cell: str) -> str:
    """A difference's cell, its estimate with its interval in parentheses, with the interval's ends joined by `TO`
    in place of the dash (`--`) of the format."""
    estimate, sep, interval = cell.partition(" (")
    if not sep or interval.count("--") != 1:
        return cell
    return f"{estimate} ({interval.replace('--', TO)}"


def few(r: dict[str, str]) -> bool:
    """Whether a row of the stored scorecard rests on fewer than `values.SMALL` judged units: its shares are then
    printed as counts, k of n, with no interval (the paper's rule of a rate on few units)."""
    try:
        return float(r.get("units") or "nan") < SMALL
    except ValueError:
        return False


def _call(words: str) -> tuple[str, bool]:
    """A thin row's call (`design.SCORECARD_PRINTED`, `thin`): a key of `design.CALLS`, and whether inferred links
    were off ("recorded" after the key)."""
    made, _, recorded = words.partition(" ")
    return made, recorded == "recorded"


PERIOD_MARK = "$^{\\mathrm{a}}$"
"""The note of a row whose halves differ in period (`design.SCORECARD_PRINTED`, `period`): a lettered footnote, a, the
first in the table's order of rows; the note under the table says how."""
JUDGED = ("ahead", "within", "between", "behind")
"""The verdicts of a row judged at the margin; a row of another verdict (few, none) stands apart, last."""
NOTHING = 0.005
"""Half the last place of a difference printed with two decimals, in points: an interval whose two ends both lie
closer to zero rounds to nothing, and the row prints the share of identical answers in its place."""


def _group(r: dict[str, str], p: dict | None) -> str | None:
    """A row's group in Extended Data Table 1 (`design.JUDGE_WORDS`): what judges it, or the empty word where it has
    no verdict at the margin; None for a row the design does not print in words (last, under no heading)."""
    if p is None:
        return None
    return p.get("judge", "") if r["verdict"] in JUDGED else ""


def _concordance(p: dict) -> str:
    """The words of a row's comparison item by item (`design.SCORECARD_PRINTED`, `concordance`), its numbers rows of
    the table of analyses made after the opening, its unit as the paper counts it (`words.unit`)."""
    from idtrack_reproducibility.paper.tables import latex_text
    from idtrack_reproducibility.paper.words import unit

    word, items = p["concordance"]
    stem = f"after.scorecard.concordance.{word}"
    return (f"; \\emph{{identical answers:}} \\aftk{{{stem}.identical}} of \\aftn{{{stem}.identical}} "
            f"{latex_text(unit(word, items))}, right by IDTrack alone \\aft{{{stem}.idtrack_only}}, by the careful "
            f"route alone \\aft{{{stem}.careful_only}}")


def _undated(p: dict) -> str:
    """The words of IDTrack given no release on a row's items (`design.SCORECARD_PRINTED`, `undated`): its share (a
    stated key) and, where stored, its paired difference from the careful route (a row of the table of analyses made
    after the opening)."""
    key, difference = p["undated"]
    out = f"; \\emph{{IDTrack given no release:}} \\val{{{key}}}"
    if difference:
        out += f", {_after_cell(difference, True)} points against the careful route"
    return out


def _nothing(r: dict[str, str]) -> bool:
    """Whether a row's difference and both ends of its interval, in points, round to nothing at two decimals."""
    try:
        ends = [float(r[f]) * 100 for f in ("difference", "difference_low", "difference_high")]
    except (KeyError, ValueError):
        return False
    return all(abs(x) < NOTHING for x in ends)


def printed(rows: list[dict[str, str]], numbers: dict[str, Any]) -> list[dict[str, str]]:
    """The records of Extended Data Table 1, each cell LaTeX: one per row of the stored scorecard (`rows`), its words
    from `design.SCORECARD_PRINTED` (the kind, how IDTrack was called, the careful route and the population), printed
    in the paper's vocabulary (`words.printed`), and its numbers by the functions of `numbers` (a row's cell of
    `idtrack`, `careful` and `difference`); a row the design does not print in words keeps the scorecard's own. The
    rows stand in groups by what judges them
    (`design.JUDGE_WORDS`, each group opened by a row across the table with its words), in the order of the scorecard
    within a group; the rows without a verdict at the margin come last, and after them, under no heading, a row the
    design does not print in words. Under each kind's row, a row across the table
    (`tables.SPAN`) names its careful route and its population, and where stored its answers compared item by item
    with the careful route's (`concordance`) and IDTrack given no release (`undated`); under a kind whose database's
    own history file was read after the opening, two rows of that table: the file read first, and the file followed
    by IDTrack where it is silent (their shares without the intervals that table gives, their differences with them).
    Under a kind with further rows of that table (`thin`), one row each: its words, how IDTrack was called, the two
    shares (the kind's own, without its interval, where the design names none; the file's first row prints IDTrack's
    so) and their difference with its interval where that table holds one. A row on fewer than `values.SMALL` judged
    units (`few`) prints its shares as counts, k of n, with no interval (the cells of `numbers`, and here the careful
    route scored after the opening). A kind with a stronger careful route scored after the opening (`careful_after`)
    prints that route's share in the careful column, with its interval where the row's units allow one, and the row
    across the table gives, beside that route's words, the route the scorecard names with its share; a kind whose
    scored set was fixed after its rates had been read carries `SET_MARK`, a kind whose halves differ in period
    `PERIOD_MARK`. A difference whose interval rounds to nothing at two decimals (`NOTHING`) prints, in place of its
    interval, the share of identical answers."""
    from idtrack_reproducibility.paper.tables import SPAN, latex_text
    from idtrack_reproducibility.paper.tasks import latex_words, made_cell
    from idtrack_reproducibility.paper.words import printed as paper_words
    from idtrack_reproducibility.paper.words import verdict as paper_verdict

    words = {p["idtrack"]: p for p in design.SCORECARD_PRINTED}
    order = list(design.JUDGE_WORDS) + [None]
    ranked = sorted(enumerate(rows), key=lambda x: (order.index(_group(x[1], words.get(x[1].get("idtrack_key", "")))),
                                                    x[0]))
    out = []
    group = None
    for _, r in ranked:
        p = words.get(r.get("idtrack_key", ""))
        g = _group(r, p)
        if g != group and g is not None:
            out.append({SPAN: f"\\textit{{{latex_text(paper_words(design.JUDGE_WORDS[g])).capitalize()}}}"})
            group = g
        cells = {name: numbers[name](r) for name in ("idtrack", "careful", "difference")}
        own = {name: cells[name].split(" (")[0] for name in ("idtrack", "careful")}  # the kind's shares alone
        if p is None:
            out.append({"kind": latex_text(r["kind"]), "call": "--", **cells,
                        "verdict": latex_text(paper_verdict(r["verdict"]))})
            if r["comparator"]:
                out.append({SPAN: f"\\emph{{careful route:}} {latex_text(r['comparator'])}"})
            continue
        careful = f"{latex_words(p['careful']) or '--'}"
        if p.get("careful_after"):
            name, declared = p["careful_after"]
            careful += f" ({latex_words(declared)}: {cells['careful']})"
            cells["careful"] = _after_cell(name, interval=not few(r), few=few(r), share=True)
        if p.get("concordance") and _nothing(r):
            stem = f"after.scorecard.concordance.{p['concordance'][0]}"
            cells["difference"] = (cells["difference"].split(" (")[0]
                                   + f" (identical answers: \\aft{{{stem}.identical}})")
        extra = (_concordance(p) if p.get("concordance") else "") + (_undated(p) if p.get("undated") else "")
        out.append({"kind": latex_text(paper_words(p["kind"])) + (SET_MARK if p.get("set_after_rates") else "")
                    + (PERIOD_MARK if p.get("period") else ""),
                    "call": made_cell(p["call"], p.get("recorded", False)), **cells,
                    "verdict": latex_text(paper_verdict(r["verdict"]))})
        out.append({SPAN: f"\\emph{{careful route:}} {careful}; \\emph{{population:}} "
                          f"{latex_words(p['population'])}{extra}"})
        if p.get("files"):
            prefix, file = p["files"]
            out.append({"kind": f"\\hspace{{1em}}{latex_text(paper_words(file))}",
                        "call": made_cell(p["call"]), "idtrack": own["idtrack"],
                        "careful": _after_cell(f"{prefix}.history_first_right"),
                        "difference": _after_cell(f"{prefix}.idtrack_minus_history_first", True), "verdict": "--"})
            out.append({"kind": "\\hspace{1em}the file, then IDTrack, against the file alone",
                        "call": made_cell(p["call"]), "idtrack": _after_cell(f"{prefix}.history_then_idtrack_right"),
                        "careful": _after_cell(f"{prefix}.history_first_right"),
                        "difference": _after_cell(f"{prefix}.history_then_idtrack_minus_history_first", True),
                        "verdict": "--"})
        for words_, made, idtrack, other, difference in p.get("thin", ()):
            out.append({"kind": f"\\hspace{{1em}}{latex_text(paper_words(words_))}",
                        "call": made_cell(*_call(made)),
                        "idtrack": _after_cell(idtrack) if idtrack else own["idtrack"],
                        "careful": _after_cell(other) if other else own["careful"],
                        "difference": _after_cell(difference, True) if difference else "--", "verdict": "--"})
    return out
