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

__all__ = ["COLUMNS", "FILE", "PRINTED_COLUMNS", "margin", "printed", "read", "text", "verdict", "write"]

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


SET_MARK = "$^{\\ddagger}$"
"""The mark of a row whose scored set was fixed after its rates had been read (`design.SCORECARD_PRINTED`,
`set_after_rates`); the table's caption says what it means."""


def _after_cell(name: str, interval: bool = False) -> str:
    """A number of the table of analyses made after the opening as the manuscript prints it, a difference with its
    interval (a share's interval is in that table; the row's first cell carries the mark of such a number)."""
    ends = f" (\\aftlow{{{name}}}--\\afthigh{{{name}}})" if interval else ""
    return f"\\aft{{{name}}}{ends}"


def printed(rows: list[dict[str, str]], numbers: dict[str, Any]) -> list[dict[str, str]]:
    """The records of Extended Data Table 1, each cell LaTeX: one per row of the stored scorecard (`rows`), its words
    from `design.SCORECARD_PRINTED` (the kind, how IDTrack was called, the careful route and the population) and its
    numbers by the functions of `numbers` (a row's cell of `idtrack`, `careful` and `difference`); a row the design
    does not print in words keeps the scorecard's own. Under each kind's row, a row across the table (`tables.SPAN`)
    names its careful route and its population; under a kind whose database's own history file was read after the
    opening, two rows of that table: the file read first, and the file followed by IDTrack where it is silent (their
    shares without the intervals that table gives, their differences with them). A kind with a stronger careful route
    scored after the opening (`careful_after`) prints that route's share in the careful column (its interval is in
    the table of analyses made after the opening), and the row across the table gives, beside that route's words, the
    route the scorecard names with its share; a kind whose scored set was fixed after its rates had been read carries
    `SET_MARK`."""
    from idtrack_reproducibility.paper.tables import SPAN, latex_text
    from idtrack_reproducibility.paper.tasks import AFTER_MARK, latex_words, made_cell

    words = {p["idtrack"]: p for p in design.SCORECARD_PRINTED}
    out = []
    for r in rows:
        p = words.get(r.get("idtrack_key", ""))
        cells = {name: numbers[name](r) for name in ("idtrack", "careful", "difference")}
        if p is None:
            out.append({"kind": latex_text(r["kind"]), "call": "--", **cells, "verdict": latex_text(r["verdict"])})
            if r["comparator"]:
                out.append({SPAN: f"\\emph{{careful route:}} {latex_text(r['comparator'])}"})
            continue
        mark = AFTER_MARK if any(prefix.startswith("aft") for prefix, _ in _refs(p["population"])) else ""
        careful = f"{latex_words(p['careful']) or '--'}"
        if p.get("careful_after"):
            name, declared = p["careful_after"]
            careful += f" ({latex_words(declared)}: {cells['careful']})"
            cells["careful"] = _after_cell(name) + AFTER_MARK
        out.append({"kind": latex_text(p["kind"]) + (SET_MARK if p.get("set_after_rates") else ""),
                    "call": made_cell(p["call"], p.get("recorded", False)), **cells,
                    "verdict": latex_text(r["verdict"])})
        out.append({SPAN: f"\\emph{{careful route:}} {careful}; \\emph{{population:}} "
                          f"{latex_words(p['population'])}{mark}"})
        if p.get("files"):
            prefix, file = p["files"]
            out.append({"kind": f"\\hspace{{1em}}{latex_text(file)}{AFTER_MARK}",
                        "call": made_cell(p["call"]), "idtrack": "as above",
                        "careful": _after_cell(f"{prefix}.history_first_right"),
                        "difference": _after_cell(f"{prefix}.idtrack_minus_history_first", True), "verdict": "--"})
            out.append({"kind": f"\\hspace{{1em}}the file, then IDTrack{AFTER_MARK}",
                        "call": made_cell(p["call"]), "idtrack": _after_cell(f"{prefix}.history_then_idtrack_right"),
                        "careful": _after_cell(f"{prefix}.history_first_right"),
                        "difference": _after_cell(f"{prefix}.history_then_idtrack_minus_history_first", True),
                        "verdict": "--"})
    return out


def _refs(words: str) -> list[tuple[str, str]]:
    """(prefix, name) of every number in braces of a design's words (`tasks.latex_words` prints them)."""
    from idtrack_reproducibility.paper.tasks import _BRACED

    return [(prefix or "val", name) for prefix, name in _BRACED.findall(words)]
