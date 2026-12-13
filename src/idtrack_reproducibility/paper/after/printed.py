"""The table of analyses made after the opening as the manuscript prints it (docs/paper.md, "The table of analyses
made after the opening", "In the manuscript").

A row of the table is never typed in the paper's text: `paper after --to <manuscript>` writes, beside
`generated/after_opening.json`,

- `generated/after_opening.tex`: one line `\\setaft{name}{text}{k}{n}{low}{high}` per row (`macros_text`), which the
  manuscript's macros print as `\\aft{name}` (the value), `\\aftk{name}` and `\\aftn{name}` (a share's or a count's k
  and n), `\\aftlow{name}` and `\\afthigh{name}` (the ends of its interval);
- `generated/after_opening_rows.tex`: the rows of the supplement's `longtable` that prints the stored table whole,
  with each row's definition (`table_text`), and `generated/after_opening_compact.tex`: the same rows without the
  definitions (`table_text(compact=True)`), which then stand in the repository's file that the caption names.

A figure prints a row in its words as `{aft:name}`, `{aftk:name}`, `{aftn:name}`, `{aftlow:name}` and
`{afthigh:name}` (`figures.draw.words`), the same text in plain type (`printed(row, plain=True)`), and its code reads a
row's numbers by name (`numbers`); both read the stored table of the repository (`stored`), never the data root.

Each is made from the stored table alone (`after.FILE`), so that `paper check` and the manuscript's check of traced
numbers write it again and compare it byte for byte (`check`).

How a row is printed (`printed`), by the formats of `paper.values`:

- `count`, `releases`, `months`: a whole number, thousands grouped (`values.count`); a value that is not whole (a mean)
  as a decimal number by the rule of places below;
- `share`: a percentage (`values.percent`), never 100 % for a share below 1 nor 0 % for one above 0;
- `points`, `percent`: a decimal number by the rule of places, without a unit for points (the sentence says
  "points") and with `\\%` for a percentage;
- `text`: the stored words, escaped for LaTeX;
- k and n: whole numbers grouped; a weighted count that is not whole as a decimal number by the rule of places;
- the ends of an interval: in the row's unit and places, rounded outwards (the lower end down, the upper up), as
  `values.interval` rounds them, so that the printed interval holds the computed one; the ends of a row whose unit is
  text are those of its share k of n, printed as percentages.

The rule of places (`places`): one decimal; a value whose magnitude, as printed, is above 0 and below 0.1 keeps two
significant digits (−0.056, not −0.1); never more places than the stored value holds (a stored `43.5` prints `43.5`,
a stored share `0.8359` prints `83.59` at most).
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass
from decimal import Decimal
from pathlib import Path

from idtrack_reproducibility.paper import values as V
from idtrack_reproducibility.paper.after.base import Row
from idtrack_reproducibility.paper.tables import latex_text

__all__ = ["COMPACT", "MACROS", "PART_NAMES", "ROWS", "Numbers", "check", "macros_text", "numbers", "places", "printed",
           "stored", "table_text", "texts", "write"]

MACROS = "after_opening.tex"
"""The definitions of the rows for the text, in the manuscript's `generated/` folder."""
ROWS = "after_opening_rows.tex"
"""The rows of the supplement's table, with their definitions, in the manuscript's `generated/` folder."""
COMPACT = "after_opening_compact.tex"
"""The rows of the supplement's table without their definitions, in the manuscript's `generated/` folder."""

HALF_WORDS = {"sealed": "held-out", "open": "open", "both": "both"}
"""A row's half as a reader meets it in the supplement's table."""

PART_NAMES = ("text", "k", "n", "low", "high")
"""The parts of a printed row, in the order of `\\setaft`'s arguments."""

_WHOLE = re.compile(r"^-?\d+$")


def _stored_places(cell: str) -> int:
    """The decimal places a stored number holds (`3.25`: 2; `7`: 0)."""
    exponent = Decimal(cell).as_tuple().exponent
    return max(0, -int(exponent)) if isinstance(exponent, int) else 0


def places(cell: str, scale: int = 0) -> int:
    """The decimal places a stored number is printed with, the number taken as printed (times 10**`scale`: a share is
    printed as a percentage, `scale` 2): one; two significant digits where its magnitude is above 0 and below 0.1;
    never more than the stored number holds."""
    x = abs(Decimal(cell).scaleb(scale))
    want = 1
    if 0 < x < Decimal("0.1"):
        want = 1 - math.floor(math.log10(x))
    return min(want, max(0, _stored_places(cell) - scale))


def _pick(p: V.Printed, plain: bool) -> str:
    return p.plain if plain else p.tex


def _number(cell: str, decimals: int, bound: str | None = None, percent: bool = False, plain: bool = False) -> str:
    """A stored number as LaTeX (or plain type): a share as a percentage, else a decimal number with `decimals`
    places."""
    x = V._cell(cell)
    if percent:
        return _pick(V.percent(decimals, bound)(x), plain)
    return _pick(V.number(decimals, bound)(x), plain)


def _tally(cell: str, plain: bool = False) -> str:
    """A stored k or n: a whole number grouped (`values.count`), a stored `26.0` included; a weighted count that is
    not whole as a decimal number by the rule of places."""
    x = Decimal(cell)
    if x == x.to_integral_value():
        return _pick(V.count()(int(x)), plain)
    return _number(cell, places(cell), plain=plain)


def printed(r: Row, plain: bool = False) -> dict[str, str]:
    """{text, k, n, low, high} of a row as LaTeX (with `plain`, as a figure prints it), each empty where the row
    holds none."""
    out = {"text": "", "k": "", "n": "", "low": "", "high": ""}
    for c in ("k", "n"):
        if getattr(r, c):
            out[c] = _tally(getattr(r, c), plain)
    if r.unit == "text":
        out["text"] = r.value if plain else latex_text(r.value)
        if r.low:  # the interval of its share k of n
            d = places(str(Decimal(r.k) / Decimal(r.n)), 2) if r.k and r.n and Decimal(r.n) else 1
            out["low"] = _number(r.low, d, "at_least", percent=True, plain=plain)
            out["high"] = _number(r.high, d, "at_most", percent=True, plain=plain)
        return out
    share = r.unit == "share"
    scale = 2 if share else 0
    whole = r.unit in ("count", "releases", "months") and _WHOLE.match(r.value) and \
        all(_WHOLE.match(e) for e in (r.low, r.high) if e)
    d = places(r.value, scale)
    unit = ("%" if plain else "\\%") if r.unit == "percent" else ""
    if whole:
        out["text"] = _pick(V.count()(int(r.value)), plain)
    else:
        out["text"] = _number(r.value, d, percent=share, plain=plain) + unit
    if r.low:
        if whole:
            out["low"], out["high"] = _pick(V.count()(int(r.low)), plain), _pick(V.count()(int(r.high)), plain)
        else:
            out["low"] = _number(r.low, d, "at_least", percent=share, plain=plain) + unit
            out["high"] = _number(r.high, d, "at_most", percent=share, plain=plain) + unit
    return out


def stored(repository: Path) -> dict[str, Row]:
    """{name: row} of the stored table of the repository (`after.FILE`); the data root is not read."""
    from idtrack_reproducibility.paper.after import FILE, parse

    return {r.name: r for r in parse((Path(repository) / FILE).read_text(encoding="utf-8"))}


@dataclass(frozen=True)
class Numbers:
    """A row's numbers for a figure's code: its value (a number, or the stored words of a row whose unit is text), k
    and n, the ends of its interval (each None where the row holds none) and its unit (a share between 0 and 1;
    points in points)."""

    value: float | int | str | None
    k: float | int | None
    n: float | int | None
    low: float | int | None
    high: float | int | None
    unit: str


def numbers(repository: Path) -> dict[str, Numbers]:
    """{name: Numbers} of the stored table, as `after.as_json` reads its cells."""
    from idtrack_reproducibility.paper.after import as_json

    return {name: Numbers(**cells) for name, cells in as_json(list(stored(repository).values())).items()}


def texts(rows_: list[Row]) -> dict[str, dict[str, str]]:
    """{name: printed(row)} of the rows."""
    return {r.name: printed(r) for r in rows_}


def macros_text(rows_: list[Row]) -> str:
    """`generated/after_opening.tex`: one `\\setaft{name}{text}{k}{n}{low}{high}` line per row, in the table's
    order."""
    from idtrack_reproducibility.paper.after import FILE, _order

    head = [f"% Generated by `idtrack-repro paper after --to` from {FILE} (repository): every row of the table of",
            "% analyses made after the opening as \\setaft{name}{text}{k}{n}{low}{high}. Never edited by hand."]
    lines = []
    for r in sorted(rows_, key=_order):
        p = printed(r)
        lines.append("\\setaft{" + r.name + "}" + "".join("{" + p[c] + "}" for c in ("text", "k", "n", "low", "high")))
    return "\n".join(head + lines) + "\n"


def _value_cell(r: Row, p: dict[str, str]) -> str:
    """The value of a row as the supplement's table prints it: the value with its unit, k of n, and the interval with
    its kind."""
    unit = {"points": " points", "releases": " releases", "months": " months"}.get(r.unit, "")
    parts = [p["text"] + unit if p["text"] else ""]
    if p["k"] and p["n"]:
        if r.unit == "count" and r.k == r.value:  # a count of a population: k of n says it once
            parts = []
        parts.append(f"{p['k']} of {p['n']}")
    elif p["n"]:
        parts.append(f"n = {p['n']}")
    if p["low"]:
        kind = "Wilson" if r.interval == "wilson" else r.interval
        parts.append(f"95\\,\\% CI {p['low']} to {p['high']}{unit if r.unit != 'text' else ''} "
                     f"({latex_text(kind)})")
    return "; ".join(x for x in parts if x)


def _name_cell(name: str) -> str:
    """A row's name in type, breakable after each dot and underscore."""
    return "\\texttt{" + latex_text(name).replace(".", ".\\allowbreak{}").replace("\\_", "\\_\\allowbreak{}") + "}"


def table_text(rows_: list[Row], compact: bool = False) -> str:
    """The rows of the supplement's `longtable`, in the table's order: part, row, name, half and value, and below
    them the row's definition (none with `compact`); a rule between parts."""
    from idtrack_reproducibility.paper.after import FILE, _order

    which = "without the definitions" if compact else "with the definitions"
    head = [f"% Generated by `idtrack-repro paper after --to` from {FILE} (repository): the rows of the table of",
            f"% analyses made after the opening, {which}. Never edited by hand."]
    lines, part = [], None
    for r in sorted(rows_, key=_order):
        if part is not None and r.part != part:
            lines.append("\\midrule")
        part = r.part
        p = printed(r)
        lines.append(f"{r.part} & {r.row} & {_name_cell(r.name)} & {HALF_WORDS[r.half]} & {_value_cell(r, p)} \\\\")
        if not compact:
            lines.append("\\multicolumn{5}{@{}p{\\linewidth}@{}}{\\idtafterdefinition{" + latex_text(r.definition) +
                         "}} \\\\")
    return "\n".join(head + lines) + "\n"


def written(rows_: list[Row]) -> dict[str, str]:
    """{file name in `generated/`: text} of every file the manuscript reads of the table, beside its JSON."""
    return {MACROS: macros_text(rows_), ROWS: table_text(rows_), COMPACT: table_text(rows_, compact=True)}


def write(rows_: list[Row], manuscript: Path) -> list[Path]:
    """The files of `written` in `<manuscript>/generated/`."""
    folder = Path(manuscript) / "generated"
    folder.mkdir(parents=True, exist_ok=True)
    out = []
    for name, content in written(rows_).items():
        (folder / name).write_text(content, encoding="utf-8")
        out.append(folder / name)
    return out


def check(manuscript: Path, rows_: list[Row]) -> list[str]:
    """Each file of `written` in `<manuscript>/generated/` that is missing or is not what `paper after --to` writes
    from the stored rows (`rows_`)."""
    folder = Path(manuscript) / "generated"
    out = []
    for name, content in written(rows_).items():
        path = folder / name
        if not path.exists():
            out.append(f"{path}: not written (`idtrack-repro paper after --to`)")
        elif path.read_text(encoding="utf-8") != content:
            out.append(f"{path}: not what `idtrack-repro paper after --to` writes from the stored table")
    return out
