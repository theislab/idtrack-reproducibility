"""The table of analyses made after the opening as the manuscript prints it (docs/paper.md, "The table of analyses
made after the opening", "In the manuscript").

A row of the table is never typed in the paper's text: `paper after --to <manuscript>` writes, beside
`generated/after_opening.json`, `generated/after_opening.tex`: one line `\\setaft{name}{text}{k}{n}{low}{high}` per
row (`macros_text`), which the manuscript's macros print as `\\aft{name}` (the value), `\\aftk{name}` and
`\\aftn{name}` (a share's or a count's k and n), `\\aftlow{name}` and `\\afthigh{name}` (the ends of its interval).
The table itself is a supplementary file (`paper.supplementary`).

A figure prints a row in its words as `{aft:name}`, `{aftk:name}`, `{aftn:name}`, `{aftlow:name}` and
`{afthigh:name}` (`figures.draw.words`), the same text in plain type (`printed(row, plain=True)`), and its code reads a
row's numbers by name (`numbers`); both read the stored table of the repository (`stored`), never the data root.

The file is made from the stored table alone (`after.FILE`), so that `paper check` and the manuscript's check of traced
numbers write it again and compare it byte for byte (`check`).

How a row is printed (`printed`), by the formats of `paper.values`:

- `count`, `releases`, `months`: a whole number, thousands grouped (`values.count`); a value that is not whole (a mean)
  as a decimal number by the rule of places below, and as a whole number where its magnitude is at least 100
  (`WHOLE_FROM`: a mean of 4,808.7 genes prints 4,809);
- `share`: a percentage (`values.percent`), never 100 % for a share below 1 nor 0 % for one above 0;
- `points`, `percent`: a decimal number by the rule of places, without a unit for points (the sentence says
  "points") and with `\\%` for a percentage;
- `text`: the stored words, escaped for LaTeX;
- k and n: whole numbers grouped; a weighted count that is not whole as a decimal number by the rule of places;
- the ends of an interval: in the row's unit and places, rounded outwards (the lower end down, the upper up), as
  `values.interval` rounds them, so that the printed interval holds the computed one; the ends of a row whose unit is
  text are those of its share k of n, printed as percentages; the ends of an interval read at the bar of a contest
  (`lines`) with the fewest more places that print each end on its side of the bar (an upper end of 89.958% under a
  bar of 90% prints 89.96%, not 90%); two rows that are the ends of one interval (`end_rows`) at the more places of
  the two, rounded outwards.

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

__all__ = ["ENDS", "MACROS", "PART_NAMES", "Numbers", "check", "end_rows", "lines", "macros_text", "numbers", "places",
           "printed", "stored", "texts", "write"]

MACROS = "after_opening.tex"
"""The definitions of the rows for the text, in the manuscript's `generated/` folder."""
PART_NAMES = ("text", "k", "n", "low", "high")
"""The parts of a printed row, in the order of `\\setaft`'s arguments."""

_WHOLE = re.compile(r"^-?\d+$")
WHOLE_FROM = 100
"""A mean of a count (`count`, `releases`, `months`) whose magnitude is at least this prints with no decimal: its
tenths are below what a sentence of counts this large can use. The stored value keeps its places."""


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


def lines(rows_: list[Row]) -> dict[str, float]:
    """{name: bar} of the rows whose interval is read at the bar of a contest (`design.CONTEST_BAR`): a row whose
    words are a verdict at the bar (`values.BAR_WORDS`), and a row whose own row `<name>.verdict` is one."""
    from idtrack_reproducibility.paper import design

    verdict = {r.name for r in rows_ if r.unit == "text" and r.value in V.BAR_WORDS}
    return {r.name: design.CONTEST_BAR for r in rows_
            if r.low and r.high and (r.name in verdict or f"{r.name}.verdict" in verdict)}


def _ends(r: Row, d: int, share: bool, line: float | None) -> int:
    """The places of the ends of a row's interval: the row's own (`d`), and where the interval is read at a bar
    (`line`), the fewest more that print each end on its side of the bar as the verdict reads it (an upper end below
    the bar never at or above it, a lower end at or above it never below), rounded outwards as always."""
    if line is None:
        return d
    scale = 2 if share else 0
    bar = Decimal(str(line)).scaleb(scale)

    def wrong(places: int) -> bool:
        low = V.rounded(Decimal(r.low).scaleb(scale), places, "at_least")
        high = V.rounded(Decimal(r.high).scaleb(scale), places, "at_most")
        return ((Decimal(r.high).scaleb(scale) < bar <= high) or (low < bar <= Decimal(r.low).scaleb(scale)))
    while wrong(d) and d < 4:
        d += 1
    return d


ENDS = ("_t_low", "_t_high")
"""The endings of two rows that are the ends of one interval, each a row of its own (`<stem>_t_low`, `<stem>_t_high`:
a Student's t interval stated beside the row `<stem>`)."""


def end_rows(rows_: list[Row]) -> dict[str, tuple[int, str]]:
    """{name: (places, bound)} of the rows that are the two ends of one interval (`ENDS`): both printed with the more
    places of the two by the rule of places, the lower end rounded down and the upper up, as the ends of an interval
    are (−0.145 to 0.033, not −0.1 to 0.033)."""
    by_name = {r.name: r for r in rows_}
    out: dict[str, tuple[int, str]] = {}
    for r in rows_:
        if not r.name.endswith(ENDS[0]) or r.unit == "text":
            continue
        high = by_name.get(r.name[: -len(ENDS[0])] + ENDS[1])
        if high is None or high.unit != r.unit:
            continue
        scale = 2 if r.unit == "share" else 0
        d = max(places(r.value, scale), places(high.value, scale))
        out[r.name], out[high.name] = (d, "at_least"), (d, "at_most")
    return out


def printed(r: Row, plain: bool = False, line: float | None = None,
            end: tuple[int, str] | None = None) -> dict[str, str]:
    """{text, k, n, low, high} of a row as LaTeX (with `plain`, as a figure prints it), each empty where the row
    holds none; `line`, the bar its interval is read at (`lines`); `end`, the places and the rounding of a row that is
    one end of an interval stated as two rows (`end_rows`)."""
    out = {"text": "", "k": "", "n": "", "low": "", "high": ""}
    for c in ("k", "n"):
        if getattr(r, c):
            out[c] = _tally(getattr(r, c), plain)
    if r.unit == "text":
        out["text"] = r.value if plain else latex_text(r.value)
        if r.low:  # the interval of its share k of n
            d = places(str(Decimal(r.k) / Decimal(r.n)), 2) if r.k and r.n and Decimal(r.n) else 1
            d = _ends(r, d, True, line)
            out["low"] = _number(r.low, d, "at_least", percent=True, plain=plain)
            out["high"] = _number(r.high, d, "at_most", percent=True, plain=plain)
        return out
    share = r.unit == "share"
    scale = 2 if share else 0
    whole = r.unit in ("count", "releases", "months") and _WHOLE.match(r.value) and \
        all(_WHOLE.match(e) for e in (r.low, r.high) if e)
    d = places(r.value, scale)
    if r.unit in ("count", "releases", "months") and abs(Decimal(r.value)) >= WHOLE_FROM:
        d = 0
    unit = ("%" if plain else "\\%") if r.unit == "percent" else ""
    if whole:
        out["text"] = _pick(V.count()(int(r.value)), plain)
    elif end:
        out["text"] = _number(r.value, end[0], end[1], percent=share, plain=plain) + unit
    else:
        out["text"] = _number(r.value, d, percent=share, plain=plain) + unit
    if r.low:
        if whole:
            out["low"], out["high"] = _pick(V.count()(int(r.low)), plain), _pick(V.count()(int(r.high)), plain)
        else:
            d = _ends(r, d, share, line)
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
    """{name: printed(row)} of the rows, each interval read at a bar printed by its bar (`lines`), the two rows that
    are the ends of one interval at one precision (`end_rows`)."""
    bars, ends = lines(rows_), end_rows(rows_)
    return {r.name: printed(r, line=bars.get(r.name), end=ends.get(r.name)) for r in rows_}


def macros_text(rows_: list[Row]) -> str:
    """`generated/after_opening.tex`: one `\\setaft{name}{text}{k}{n}{low}{high}` line per row, in the table's
    order, and `\\aftcount` defined as the number of rows, thousands grouped (`values.count`), in place of the
    manuscript's own counter of the lines."""
    from idtrack_reproducibility.paper.after import FILE, _order

    head = [f"% Generated by `idtrack-repro paper after --to` from {FILE} (repository): every row of the table of",
            "% analyses made after the opening as \\setaft{name}{text}{k}{n}{low}{high}, then \\aftcount, how many",
            "% rows it holds, as the paper prints a count. Never edited by hand."]
    out = []
    texts_ = texts(rows_)
    for r in sorted(rows_, key=_order):
        p = texts_[r.name]
        out.append("\\setaft{" + r.name + "}" + "".join("{" + p[c] + "}" for c in ("text", "k", "n", "low", "high")))
    out.append("\\renewcommand{\\aftcount}{" + V.count()(len(rows_)).tex + "}")
    return "\n".join(head + out) + "\n"


def written(rows_: list[Row]) -> dict[str, str]:
    """{file name in `generated/`: text} of every file the manuscript's text reads of the table, beside its JSON."""
    return {MACROS: macros_text(rows_)}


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
