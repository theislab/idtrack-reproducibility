"""The paper's numbers: one registry, written as `generated/values.tex` and `generated/values.json` (docs/paper.md).

No number the paper states is typed by hand. Each is a `Value`: a key (dotted, lower case), the raw number read from
a file of this repository or of the data root, the text printed, the file it was read from (relative to the
repository or to the data root, never a machine path), where inside the file (`Source.path`), the file's sha256, a
note of its kind and the format that turned the raw number into the text. The manuscript prints a value as
`\\val{key}`; its check reads every file again, compares its sha256 and its raw number and formats the raw number
again with the format stored beside it (`Format.from_spec`).

Formats:

- `count`: an integer, thousands grouped by `THOUSANDS` from `GROUP_FROM` on (`8,500`; `999`);
- `number`: a decimal number with stated decimals (`0.77`), times its `scale` (`points`: a difference of two shares in
  percentage points, the number times 100);
- `percent`: a share between 0 and 1 printed as a percentage with stated decimals (`56.4%`);
- `ratio`: a ratio with stated decimals, as a fold change (`2.5-fold`), with a times sign (`2.5x`) or bare;
- `span`: two numbers as a range (`56-92%`: the unit once, at the end), rounded outwards (the lower down, the upper
  up), so that the printed range holds the measured one;
- `interval`: an estimate with its interval (`91.0% (90.3-91.6%)`, optionally labelled: `95% CI`), the estimate
  rounded to nearest and the interval outwards;
- `held`: a number of the held-out half by the small rule (docs/fold.md, rule 6): with at least `SMALL` judged units
  of the fold in its cell, the estimate with its interval as `interval` prints it; under `SMALL`, the count "k of n"
  of the held-out half with the count of both halves beside it (`7 of 12 (both halves: 15 of 25)`), and no rate. Its
  raw number is [estimate, low, high, judged units, k, n, k of both halves, n of both halves]: the format reads the
  judged units when the value is written, so that no key is declared small or large by hand. A held difference
  between two routes has no count: its raw number is [estimate, low, high, judged units], and under `SMALL` it is not
  printed at all (no margin is stated on so few units). A step leaves the estimate or a bound of a cell with no judged
  unit empty: under `SMALL` judged units such a cell is read as no number (`None`), which the small rule never prints;
  an empty cell anywhere else is a problem;
- `word`: a whole number as the prose writes it in words (`one` to `twenty`; a larger one in digits), from the raw
  number as it is (`style` ""), from its reciprocal ("reciprocal": a share of 0.2 is "one in five"'s `five`) or its
  complement ("complement": 1 less the number), or as an ordinal ("ordinal": `fifth`), times `scale` (12 months to a year: `scale` 1/12), rounded by its
  bound; a word of the held-out half reads [the number, its judged units] and is refused under `SMALL`.

A count of rows (`reduce: count`) whose filter selects rows by name (an equality or a list of values) and whose
comparisons (`COMPARE`) leave none is 0; where the names select no row, the table does not hold the rows yet (`NoRow`).

The parts of a value (`parts`, written as `generated/value_parts.tex`): where a sentence needs a piece of a value
rather than its whole text, the manuscript prints `\\valc{key}` (the central value alone: in its format's decimals,
without a percent sign, a ratio's suffix or an interval), `\\vallow{key}` and `\\valhigh{key}` (the ends of its
interval or span, the same way, rounded outwards as the whole text rounds them), `\\valk{key}` and `\\valn{key}`
(the counts it reads: k and n of a held share of the held-out half, "k of n"; for a held number without counts, n alone,
its judged units). A part is defined only where the value holds it: a count, a number, a share and a ratio have a
central value; an interval has a central value and ends, a span ends; a held number has a central value and ends only
with at least `SMALL` judged units (under it the small rule states no rate); a word, a label and a verdict at the bar
have no parts. So a difference stated as a share prints as points: `\\valc{key}` points (95% CI `\\vallow{key}` to
`\\valhigh{key}`).

Directional rounding: a value stated as a bound is rounded so that the printed statement stays true. An "at most"
value (`bound="at_most"`) is rounded up, an "at least" value (`bound="at_least"`) down. Without a bound a number is
rounded half up; a share is never printed as 100% unless it is 1, nor as 0% unless it is 0 (it is rounded down from
just below 1 and up from just above 0). Rounding is done on the decimal form of the number (`Decimal(str(x))`), so
that 0.565 is not taken for 0.56499999.
"""
from __future__ import annotations

import ast
import csv
import gzip
import hashlib
import json
import math
import os
import re
import statistics
from dataclasses import dataclass, field
from decimal import ROUND_CEILING, ROUND_FLOOR, ROUND_HALF_UP, Decimal
from pathlib import Path
from typing import Any

__all__ = ["BAR_WORDS", "GROUP_FROM", "SMALL", "THOUSANDS", "Format", "NoRow", "Registry", "Source", "TooFew", "Value",
           "bar", "bar_verdict", "count", "estimate", "held", "interval", "is_share", "label", "no_spread", "number",
           "parts", "parts_text", "percent", "points", "ratio", "read_source", "reads_held", "rounded", "sha256", "span",
           "wilson", "word"]

THOUSANDS = ","
"""The separator of thousands, as the journal prints them (`1,173`). One setting: a thin space is `"\\,"`."""
GROUP_FROM = 1000
"""The smallest whole number whose thousands are grouped (`1,000` with 1000; `1000` and `10,000` with 10000)."""

SMALL = 30
"""Under this many judged units of the fold in the held-out half of a stated cell (the size under which no contest was
run), a number of that half is a count, "k of n", never a rate (`held`)."""

KEY = re.compile(r"^[a-z0-9]+(?:_[a-z0-9]+)*(?:\.[a-z0-9]+(?:_[a-z0-9]+)*)*$")
"""A key: lower-case words of letters and digits joined by underscores, dotted (`g.history.oldest.range`)."""
MACHINE = re.compile(r"^(?:/|~|[A-Za-z]:[\\/])|\\|(?:^|/)\.\.(?:/|$)|/(?:home|lustre|ictstr0\d|Users|scratch)/")
"""What a file of a value may not be: absolute, under a home or a cluster's file system, or climbing out of its
root with `..`. A file is named relative to the repository or to the data root."""
BOUNDS = (None, "at_most", "at_least")
RATIO_SUFFIX = {"fold": ("-fold", "-fold"), "times": ("$\\times$", "\u00d7"), "bare": ("", "")}
"""What follows a ratio of each style (LaTeX, plain)."""
ROOTS = ("repository", "data")


def rounded(x: float | int | Decimal, decimals: int, bound: str | None = None) -> Decimal:
    """`x` to `decimals` places: half up without a bound, up for `"at_most"`, down for `"at_least"`."""
    if bound not in BOUNDS:
        raise ValueError(f"bound {bound!r} is not one of {BOUNDS}")
    if isinstance(x, bool) or not isinstance(x, (int, float, Decimal)) or not math.isfinite(x):
        raise ValueError(f"{x!r} is not a finite number")
    mode = {None: ROUND_HALF_UP, "at_most": ROUND_CEILING, "at_least": ROUND_FLOOR}[bound]
    d = x if isinstance(x, Decimal) else Decimal(str(x))
    return d.quantize(Decimal(1).scaleb(-decimals), rounding=mode)


def _grouped(d: Decimal, sep: str) -> str:
    """A non-negative decimal with its integer part grouped in thousands from `GROUP_FROM` on."""
    whole, _, frac = f"{d:f}".partition(".")
    if int(whole) >= GROUP_FROM:
        whole = f"{int(whole):,}".replace(",", sep)
    return whole + ("." + frac if frac else "")


def _signed(d: Decimal, tex: bool) -> str:
    text = _grouped(abs(d), THOUSANDS if tex else THOUSANDS.replace("\\,", "\u2009"))
    return (("$-$" if tex else "\u2212") + text) if d < 0 else text


@dataclass(frozen=True)
class Printed:
    """A number as the paper prints it: `tex` for LaTeX (generated/values.tex), `plain` for a figure's text."""

    tex: str
    plain: str


@dataclass(frozen=True)
class Format:
    """How a raw number becomes text. `kind` is one of `KINDS`; `inner` is the format of the numbers of a span or an
    interval; `line` is the bar of a verdict at a bar."""

    kind: str
    decimals: int = 0
    bound: str | None = None
    style: str = ""
    label: str = ""
    inner: Format | None = None
    scale: float = 1
    line: float = 0

    def __post_init__(self) -> None:
        if self.kind not in KINDS:
            raise ValueError(f"no format {self.kind!r}")
        if self.bound not in BOUNDS:
            raise ValueError(f"bound {self.bound!r} is not one of {BOUNDS}")
        if self.decimals < 0:
            raise ValueError("decimals must be 0 or more")

    @property
    def note(self) -> str:
        """The kind of number, in words (a value's default note)."""
        return KINDS[self.kind]

    def spec(self) -> dict[str, Any]:
        """The format as a JSON object (stored with each value)."""
        out: dict[str, Any] = {"kind": self.kind}
        for name in ("decimals", "bound", "style", "label"):
            if getattr(self, name) not in (0, None, ""):
                out[name] = getattr(self, name)
        if self.scale != 1:
            out["scale"] = self.scale
        if self.line:
            out["line"] = self.line
        if self.inner is not None:
            out["inner"] = self.inner.spec()
        return out

    @classmethod
    def from_spec(cls, spec: dict[str, Any]) -> Format:
        """The format a `spec()` describes."""
        inner = spec.get("inner")
        return cls(kind=spec["kind"], decimals=spec.get("decimals", 0), bound=spec.get("bound"),
                   style=spec.get("style", ""), label=spec.get("label", ""),
                   inner=cls.from_spec(inner) if inner else None, scale=spec.get("scale", 1),
                   line=spec.get("line", 0))

    def __call__(self, raw: Any) -> Printed:
        return getattr(self, "_" + self.kind)(raw)

    # one method per kind
    def _count(self, raw: Any) -> Printed:
        if isinstance(raw, bool) or not isinstance(raw, (int, float)) or float(raw) != int(raw):
            raise ValueError(f"a count must be a whole number, not {raw!r}")
        d = Decimal(int(raw))
        return Printed(_signed(d, True), _signed(d, False))

    def _number(self, raw: Any) -> Printed:
        d = rounded(self._scaled(raw), self.decimals, self.bound)
        return Printed(_signed(d, True), _signed(d, False))

    def _percent(self, raw: Any) -> Printed:
        d = self._share(raw, self.bound)
        return Printed(_signed(d, True) + "\\%", _signed(d, False) + "%")

    def _share(self, raw: Any, bound: str | None) -> Decimal:
        if isinstance(raw, bool) or not isinstance(raw, (int, float)):
            raise ValueError(f"a share must be a number, not {raw!r}")
        if not math.isfinite(raw):
            raise ValueError(f"{raw!r} is not a finite number")
        scaled = Decimal(str(raw)) * 100
        d = rounded(scaled, self.decimals, bound)
        if bound is None and d == 100 and raw < 1:
            d = rounded(scaled, self.decimals, "at_least")
        if bound is None and d == 0 and raw > 0:
            d = rounded(scaled, self.decimals, "at_most")
        return d

    def _scaled(self, raw: Any) -> Any:
        if self.scale == 1:
            return raw
        if isinstance(raw, bool) or not isinstance(raw, (int, float)) or not math.isfinite(raw):
            raise ValueError(f"{raw!r} is not a finite number")
        return Decimal(str(raw)) * Decimal(str(self.scale))

    def _ratio(self, raw: Any) -> Printed:
        d = rounded(raw, self.decimals, self.bound)
        tex, plain = RATIO_SUFFIX[self.style or "fold"]
        return Printed(_signed(d, True) + tex, _signed(d, False) + plain)

    def _held(self, raw: Any) -> Printed:
        if not isinstance(raw, (list, tuple)) or len(raw) not in (4, 8):
            raise ValueError(f"a held number needs [estimate, low, high, judged units] and, for a share, [k, n, k of "
                             f"both halves, n of both halves], not {raw!r}")
        est, lo, hi, judged = raw[:4]
        if judged >= SMALL:
            return Format("interval", inner=self.inner, label=self.label or "95% CI")([est, lo, hi])
        if len(raw) == 4:
            raise TooFew(f"{judged} judged units, under {SMALL}: a difference is not stated on so few units; the "
                         "sentence gives each route's count")
        k, n, kb, nb = raw[4:]
        c = count()
        parts = [c(x) for x in (k, n, kb, nb)]
        return Printed(f"{parts[0].tex} of {parts[1].tex} (both halves: {parts[2].tex} of {parts[3].tex})",
                       f"{parts[0].plain} of {parts[1].plain} (both halves: {parts[2].plain} of {parts[3].plain})")

    def _parts(self, raw: Any, n: int) -> list[Any]:
        if not isinstance(raw, (list, tuple)) or len(raw) != n:
            raise ValueError(f"a {self.kind} needs {n} numbers, not {raw!r}")
        if self.inner is None or self.inner.kind not in ("count", "number", "percent", "ratio"):
            raise ValueError(f"a {self.kind} needs an inner format of a single number")
        return list(raw)

    def _bare(self, raw: Any, bound: str | None) -> tuple[str, str, str, str]:
        """An inner number without its unit, and the unit (tex, plain)."""
        inner = self.inner
        assert inner is not None
        if inner.kind == "percent":
            d = inner._share(raw, bound)
            return _signed(d, True), _signed(d, False), "\\%", "%"
        if inner.kind == "count":
            p = inner(raw)
            return p.tex, p.plain, "", ""
        d = rounded(inner._scaled(raw), inner.decimals, bound)
        if inner.kind == "ratio":
            tex, plain = RATIO_SUFFIX[inner.style or "fold"]
            return _signed(d, True), _signed(d, False), tex, plain
        return _signed(d, True), _signed(d, False), "", ""

    def _span(self, raw: Any) -> Printed:
        if self.inner is not None and self.inner.kind == "word":
            return self._word_span(raw)
        lo, hi = self._parts(raw, 2)
        if lo > hi:
            raise ValueError(f"a span runs from its lower to its upper end, not {raw!r}")
        a, ap, unit, unitp = self._bare(lo, "at_least")
        b, bp, _, _ = self._bare(hi, "at_most")
        if a == b:
            return Printed(a + unit, ap + unitp)
        return Printed(f"{a}--{b}{unit}", f"{ap}\u2013{bp}{unitp}")

    def _word_span(self, raw: Any) -> Printed:
        """A range in words ("seven to nine"): each end made by the inner word's style and scale, the range of the two
        rounded outwards (a complement or a reciprocal turns the ends around)."""
        if not isinstance(raw, (list, tuple)) or len(raw) != 2 or raw[0] > raw[1]:
            raise ValueError(f"a span runs from its lower to its upper end, not {raw!r}")
        w = self.inner
        assert w is not None
        if w.style == "ordinal":
            raise ValueError("a span of ordinal words is not written")
        made = {"": lambda v: v, "reciprocal": lambda v: 1 / v, "complement": lambda v: 1 - v}[w.style]
        lo, hi = sorted(made(v) for v in raw)
        a = Format("word", bound="at_least", scale=w.scale)(lo)
        b = Format("word", bound="at_most", scale=w.scale)(hi)
        if a == b:
            return a
        return Printed(f"{a.tex} to {b.tex}", f"{a.plain} to {b.plain}")

    def _interval(self, raw: Any) -> Printed:
        est, lo, hi = self._parts(raw, 3)
        if lo > hi:  # a percentile interval of a weighted share need not hold its estimate; its ends are ordered
            raise ValueError(f"an interval runs from its lower to its upper end, not {raw!r}")
        e, ep, unit, unitp = self._bare(est, self.bound)
        a, ap, _, _ = self._bare(lo, "at_least")
        b, bp, _, _ = self._bare(hi, "at_most")
        label = (self.label.replace("%", "\\%") + " ", self.label + " ") if self.label else ("", "")
        return Printed(f"{e}{unit} ({label[0]}{a}--{b}{unit})", f"{ep}{unitp} ({label[1]}{ap}\u2013{bp}{unitp})")


    def _bar(self, raw: Any) -> Printed:
        """[share, low, high, judged units] as the verdict of a rule measured at the bar `line` (`BAR_WORDS`): under
        `SMALL` judged units no conclusion; else it holds where the lower end reaches the bar, fails where the upper
        end is below it, and is short of the bar between (a share with no spread takes Wilson's interval, `no_spread`)."""
        if not isinstance(raw, (list, tuple)) or len(raw) != 4:
            raise ValueError(f"a verdict at a bar reads [share, low, high, judged units], not {raw!r}")
        est, lo, hi, units = no_spread(list(raw))
        word = BAR_WORDS[bar_verdict(lo, hi, units, self.line)]
        return Printed(word, word)

    def _label(self, raw: Any) -> Printed:
        if not isinstance(raw, str) or not re.fullmatch(r"[a-z][a-z ]*", raw):
            raise ValueError(f"a label is a word of lower-case letters, not {raw!r}")
        return Printed(raw, raw)

    def _word(self, raw: Any) -> Printed:
        if isinstance(raw, (list, tuple)):  # [the number, the judged units of the held-out half]
            if len(raw) != 2:
                raise ValueError(f"a word of the held-out half needs [number, judged units], not {raw!r}")
            if raw[1] < SMALL:
                raise TooFew(f"{raw[1]} judged units, under {SMALL}: no rate is put in words on so few units; the "
                             "sentence gives the count")
            raw = raw[0]
        if isinstance(raw, bool) or not isinstance(raw, (int, float)) or not math.isfinite(raw):
            raise ValueError(f"a word is made of a number, not {raw!r}")
        x = {"": lambda v: v, "reciprocal": lambda v: 1 / v, "complement": lambda v: 1 - v,
             "ordinal": lambda v: v}[self.style](raw)
        d = int(rounded(Decimal(str(x)) * Decimal(str(self.scale)), 0, self.bound))
        if self.style == "ordinal":
            if not 1 <= d < len(ORDINALS):
                raise ValueError(f"no ordinal word for {d}")
            return Printed(ORDINALS[d], ORDINALS[d])
        if 0 <= d < len(WORDS):
            return Printed(WORDS[d], WORDS[d])
        return Printed(_signed(Decimal(d), True), _signed(Decimal(d), False))


KINDS = {"count": "a count", "number": "a number", "percent": "a share, as a percentage", "ratio": "a ratio",
         "span": "a range", "interval": "an estimate with its interval",
         "held": "a number of the held-out half: an estimate with its interval, or a count under the small rule",
         "word": "a whole number in words", "label": "a word read as the file writes it (a verdict)",
         "bar": "the verdict of a share at a bar, in words"}
WORDS = ("zero", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten", "eleven", "twelve",
         "thirteen", "fourteen", "fifteen", "sixteen", "seventeen", "eighteen", "nineteen", "twenty")
"""The whole numbers the prose writes in words; a larger one is written in digits."""
ORDINALS = ("", "first", "second", "third", "fourth", "fifth", "sixth", "seventh", "eighth", "ninth", "tenth",
            "eleventh", "twelfth", "thirteenth", "fourteenth", "fifteenth", "sixteenth", "seventeenth", "eighteenth",
            "nineteenth", "twentieth")
"""The ordinal words the prose writes (`word("ordinal")`)."""
WORD_STYLES = ("", "reciprocal", "complement", "ordinal")


def count() -> Format:
    """A whole number, thousands grouped."""
    return Format("count")


def number(decimals: int, bound: str | None = None) -> Format:
    """A decimal number with `decimals` places."""
    return Format("number", decimals, bound)


def points(decimals: int = 0, bound: str | None = None) -> Format:
    """A difference of two shares in percentage points: the number times 100, with `decimals` places and no unit (the
    sentence says "points")."""
    return Format("number", decimals, bound, scale=100)


def percent(decimals: int = 0, bound: str | None = None) -> Format:
    """A share (0 to 1) as a percentage with `decimals` places."""
    return Format("percent", decimals, bound)


def ratio(decimals: int = 1, bound: str | None = None, style: str = "fold") -> Format:
    """A ratio: `style` "fold" (`2.5-fold`), "times" (`2.5x`) or "bare" (`2.5`)."""
    if style not in RATIO_SUFFIX:
        raise ValueError(f"no ratio style {style!r}")
    return Format("ratio", decimals, bound, style=style)


def held(inner: Format, label: str = "") -> Format:
    """A number of the held-out half by the small rule (`SMALL`): its interval, or "k of n" with both halves beside."""
    return Format("held", inner=inner, label=label)


BAR_WORDS = {"holds": "holds at the bar", "fails": "fails", "short": "short of the bar", "few": "no conclusion"}
"""The words of a rule measured once on the held-out half at its bar (docs/fold.md, "Which half each stated number
reads", point 8)."""


def bar_verdict(lo: float | None, hi: float | None, units: float, line: float) -> str:
    """A rule's verdict at the bar `line` (`BAR_WORDS`): `few` under `SMALL` judged units or without both ends, `holds`
    where the lower end is at least the bar, `fails` where the upper end is below it, `short` between."""
    if units < SMALL or lo is None or hi is None or lo != lo or hi != hi:
        return "few"
    return "holds" if lo >= line else "fails" if hi < line else "short"


def bar(line: float) -> Format:
    """The verdict of a share at the bar `line`, in words (`BAR_WORDS`), read from [share, low, high, judged units]."""
    return Format("bar", line=line)


def label() -> Format:
    """A word read as the file writes it (a column read with `:text`): the scorecard's verdict of a row."""
    return Format("label")


def word(style: str = "", scale: float = 1, bound: str | None = None) -> Format:
    """A whole number in words, from the raw number (`style` ""), its reciprocal or its complement, times `scale`."""
    if style not in WORD_STYLES:
        raise ValueError(f"no word style {style!r} (one of {WORD_STYLES})")
    return Format("word", bound=bound, style=style, scale=scale)


def span(inner: Format) -> Format:
    """Two numbers [low, high] as a range, rounded outwards."""
    return Format("span", inner=inner)


def interval(inner: Format, label: str = "") -> Format:
    """An estimate with its interval [estimate, low, high], the interval rounded outwards."""
    return Format("interval", inner=inner, label=label)


# ---- sources ----------------------------------------------------------------------------------------------------

REDUCE = (None, "min", "max", "sum", "mean", "median", "count", "distinct", "range")
"""How the values of a column over the rows a path selects become one number."""
COMBINE = (None, "sum", "difference", "ratio", "rest")
"""How the columns of a path become one number: their sum, the first less the others, the sum of all but the last
over the last, and 1 less that ratio."""
COMPARE = {"at_least": lambda x, v: x >= v, "at_most": lambda x, v: x <= v, "above": lambda x, v: x > v,
           "below": lambda x, v: x < v}
"""The comparisons a path's `where` may make of a number (beside equality and `not`)."""


@dataclass(frozen=True)
class Source:
    """Where a raw number lies: a file (relative to `root`, "repository" or "data") and a path inside it.

    For a table (`.tsv`, `.csv`, `.tsv.gz`) the path is a dict:

    - `where`: {column: what}: the rows whose columns hold it; `what` is a value (compared as text), a list of values
      (any of them), {"not": value or list} (none of them), {"prefix": text} (a cell that begins with it), or a
      comparison of the number in the cell ({"at_least": x}, {"at_most": x}, {"above": x}, {"below": x}; several are
      all to hold);
    - `column`: a name, or a list of names (then a list of numbers, unless `combine` makes them one); a name ending
      `:low` or `:high` reads one bound of an interval stored in one cell, `low-high` or `(low, high)`, and one ending
      `:text` the cell as its text (`PARTS`);
    - `reduce` (`REDUCE`): none: exactly one row; else each column's values over the rows reduced (`count` counts
      the rows, `distinct` the different values of the column, `range` gives [min, max]);
    - `divide_by`: the sum of the column over the rows divided by the sum of this column;
    - `combine` (`COMBINE`): the columns, each read as above, made one number;
    - `other`: {"where": {...}, "combine": "difference" | "ratio" | "sum"}: the same path read again with these columns
      of `where` replaced, and the two numbers combined (the first less the second; the first over the second);
    - `scale`: a factor the number is multiplied by at the end (-1 turns a single difference around);
    - `per_row`: true: the columns are made one number (`combine`) in each row before the reduction (the range over
      the organisms of a ratio of two columns);
    - `turned`: true: an estimate with its interval read the other way round, [-estimate, -high, -low, ...] (a
      difference written as B less A, stated as A less B);
    - `beside`: {"where": {...}, "column": [names]}: the numbers of these columns in the row with these columns of
      `where` replaced, appended (a count of both halves beside one of the held-out half).

    For a JSON file the path is a list of steps: a key, an index, or {field: value} (the one element of a list whose
    field holds the value, compared as text), or `#` (the number of its elements); a list of such paths gives their
    numbers in order, and {"keys": [paths], "combine": ..., "scale": ...} makes them one number as a table's `combine`
    does. A module of this repository (`.py`) is read the same way from one of its constants, its first step the constant's name (an
    assignment of a literal at the top of the module, read from the text without importing it).
    """

    file: str
    path: Any
    root: str = "repository"

    def __post_init__(self) -> None:
        if self.root not in ROOTS:
            raise ValueError(f"root {self.root!r} is not one of {ROOTS}")
        if not self.file or MACHINE.search(self.file) or Path(self.file).is_absolute():
            raise ValueError(f"{self.file!r} is a machine path: a value's file is relative to the repository or to "
                             "the data root")


def sha256(path: str | os.PathLike) -> str:
    """The sha256 of a file."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _cell(text: str) -> int | float:
    text = text.strip()
    if text == "":
        raise ValueError("an empty cell")
    try:
        return int(text)
    except ValueError:
        return float(text)


def _holds(cell: str | None, what: Any) -> bool:
    if cell is None:
        return False
    if isinstance(what, dict):
        if "not" in what:
            no = what["not"] if isinstance(what["not"], list) else [what["not"]]
            if cell in [str(x) for x in no]:
                return False
        if "prefix" in what and not cell.startswith(str(what["prefix"])):
            return False
        tests = [(k, v) for k, v in what.items() if k not in ("not", "prefix")]
        if tests:
            try:
                x = _cell(cell)
            except ValueError:
                return False
            return all(COMPARE[k](x, v) for k, v in tests)
        return True
    return cell in ([str(x) for x in what] if isinstance(what, list) else [str(what)])


Z = 1.959964
"""The normal quantile of a two-sided 95 % interval."""


def wilson(k: int, n: int, z: float = Z) -> tuple[float, float]:
    """Wilson's 95 % score interval of `k` successes in `n` trials."""
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0.0, c - h), min(1.0, c + h)


def no_spread(raw: Any) -> Any:
    """A held share [estimate, low, high, judged units, ...] whose bootstrap interval has no spread (a share of 0 or 1:
    every resample of the units gives the same share) with Wilson's interval over the judged units in its place, every
    unit then giving one outcome; any other number as it is. The rule was fixed before the fold was opened (the
    fold's log, a row `corrected`)."""
    if not isinstance(raw, (list, tuple)) or len(raw) < 4 or isinstance(raw[3], bool):
        return raw
    est, lo, hi, units = raw[:4]
    if not all(isinstance(x, (int, float)) for x in (est, lo, hi, units)) or units < 1:
        return raw
    if est in (0, 1) and lo == hi == est:
        low, high = wilson(round(est * units), int(units))
        return [est, round(low, 6), round(high, 6), *raw[3:]]
    return raw


def estimate(raw: Any) -> Any:
    """The point estimate of a registered number's raw value: the number itself, or the first of a held number's
    [estimate, low, high, judged units, ...] (None where a cell with no judged unit has none)."""
    return raw[0] if isinstance(raw, (list, tuple)) else raw


def reads_held(fmt: Format) -> bool:
    """Whether a number's raw value is [estimate, low, high, judged units, ...] of the held-out half by the small rule:
    a held number or a verdict at the bar (an estimate left empty under `SMALL` judged units is no number)."""
    return fmt.kind in ("held", "bar")


def is_share(fmt: Format) -> bool:
    """Whether a held number is a share (its inner format a percentage), to which `no_spread` applies."""
    return fmt.kind == "held" and fmt.inner is not None and fmt.inner.kind == "percent"


PARTS_FILE = "value_parts.tex"
"""The parts of the values (`parts`), in the manuscript's `generated/` folder beside `values.tex`."""
PART_NAMES = ("c", "low", "high", "k", "n")
"""The parts a value may hold, in the order `value_parts.tex` gives them; the manuscript's macros are `\\valc`,
`\\vallow`, `\\valhigh`, `\\valk` and `\\valn`."""
_SINGLE = ("count", "number", "percent", "ratio")


def _bare_part(inner: Format, x: Any, bound: str | None) -> Printed:
    tex, plain, _, _ = Format("interval", inner=inner)._bare(x, bound)
    return Printed(tex, plain)


def _whole(x: Any) -> bool:
    return not isinstance(x, bool) and isinstance(x, (int, float)) and math.isfinite(x) and float(x) == int(x)


def parts(fmt: Format, raw: Any) -> dict[str, Printed]:
    """{part: printed} of the parts a registered value holds (`PART_NAMES`; the module's docstring): the central value
    rounded as the whole text rounds it, the ends outwards, each without its unit; k and n as counts."""
    out: dict[str, Printed] = {}
    if fmt.kind in _SINGLE:
        out["c"] = _bare_part(fmt, raw, fmt.bound)
    elif fmt.kind == "interval" and fmt.inner is not None and fmt.inner.kind in _SINGLE:
        est, lo, hi = raw
        out["c"] = _bare_part(fmt.inner, est, fmt.bound)
        out["low"], out["high"] = _bare_part(fmt.inner, lo, "at_least"), _bare_part(fmt.inner, hi, "at_most")
    elif fmt.kind == "span" and fmt.inner is not None and fmt.inner.kind in _SINGLE:
        lo, hi = raw
        out["low"], out["high"] = _bare_part(fmt.inner, lo, "at_least"), _bare_part(fmt.inner, hi, "at_most")
    elif fmt.kind == "held" and fmt.inner is not None:
        est, lo, hi, judged = raw[:4]
        if judged >= SMALL:
            out["c"] = _bare_part(fmt.inner, est, None)
            out["low"], out["high"] = _bare_part(fmt.inner, lo, "at_least"), _bare_part(fmt.inner, hi, "at_most")
            if len(raw) == 4 and _whole(judged):
                out["n"] = count()(judged)
        if len(raw) == 8 and _whole(raw[4]) and _whole(raw[5]):
            out["k"], out["n"] = count()(raw[4]), count()(raw[5])
    return out


def parts_text(records: dict[str, dict[str, Any]]) -> str:
    """`generated/value_parts.tex`: one `\\setvalpart{key}{part}{text}` line per part of each value of a values.json
    (`{key: {"raw", "format", ...}}`), by key and in the order of `PART_NAMES`."""
    lines = ["% Generated by `idtrack-repro paper values` (idtrack-reproducibility, docs/paper.md): the parts of each",
             "% number as \\setvalpart{key}{part}{text}, made from values.json. Never edited by hand."]
    for key in sorted(records):
        got = parts(Format.from_spec(records[key]["format"]), records[key]["raw"])
        lines += [f"\\setvalpart{{{key}}}{{{p}}}{{{got[p].tex}}}" for p in PART_NAMES if p in got]
    return "\n".join(lines) + "\n"


def check_parts(folder: str | os.PathLike) -> list[str]:
    """The problem of a written `value_parts.tex` that is missing or is not what `parts_text` makes of the
    values.json beside it; none where no values.json is written."""
    folder = Path(folder)
    if not (folder / "values.json").exists():
        return []
    path = folder / PARTS_FILE
    want = parts_text(json.loads((folder / "values.json").read_text(encoding="utf-8")))
    if not path.exists():
        return [f"{path}: not written (`idtrack-repro paper values --to`)"]
    if path.read_text(encoding="utf-8") != want:
        return [f"{path}: not the parts of the values of values.json (`idtrack-repro paper values --to`)"]
    return []


class TooFew(ValueError):
    """A rate of the held-out half on fewer than `SMALL` judged units that has no count to print in its place (a
    difference, a rate in words): the small rule states no such number; the sentence gives the counts."""


class NoRow(ValueError):
    """A stored table holds no row a number's filter selects (the table was written before the rows were)."""


def _rows(full: str, where: dict[str, Any]) -> list[dict[str, str]]:
    for column, what in where.items():
        if isinstance(what, dict) and set(what) - set(COMPARE) - {"not", "prefix"}:
            raise ValueError(f"no comparison {sorted(set(what) - set(COMPARE) - {'not', 'prefix'})} "
                             f"(one of {sorted(COMPARE)}, not, prefix)")
    opener = gzip.open if full.endswith(".gz") else open
    with opener(full, "rt", newline="", encoding="utf-8") as fh:
        delimiter = "," if full.endswith((".csv", ".csv.gz")) else "\t"
        rows = [r for r in csv.DictReader(fh, delimiter=delimiter)
                if all(_holds(r.get(k), v) for k, v in where.items())]
    if not rows:
        raise NoRow(f"no row of {os.path.basename(full)} has {where}")
    return rows


def _combined(how: str, xs: list[Any]) -> Any:
    if how == "sum":
        return sum(xs)
    if how == "difference":
        return xs[0] - sum(xs[1:])
    ratio = sum(xs[:-1]) / xs[-1]
    return ratio if how == "ratio" else 1 - ratio


PARTS = (":low", ":high", ":text")
"""Suffixes of a column that read one bound of an interval stored in one cell, as `low-high` (`0.8123-0.8541`) or as a
pair `(low, high)` (`(-0.012, 0.031)`), or the cell as its text (`:text`: a word, such as a verdict). A cell of one
number is a range of that one value: both bounds read it (a dating to one release, beside a range `a-b`)."""


def stored_column(column: str) -> str:
    """The column of the stored table a path's column reads (`right_bootstrap` for `right_bootstrap:low`)."""
    return column[: -len(next(p for p in PARTS if column.endswith(p)))] if column.endswith(PARTS) else column


def _part(row: dict[str, str], column: str) -> Any:
    """The number in a row's column; one bound of an interval's cell for a column ending in `PARTS`."""
    cell = row[stored_column(column)]
    if not column.endswith(PARTS):
        return _cell(cell)
    if column.endswith(":text"):
        if not cell.strip():
            raise ValueError(f"an empty cell of {stored_column(column)!r}")
        return cell.strip()
    number = r"[0-9.]+(?:[eE][-+]?[0-9]+)?"
    m = (re.fullmatch(rf"\s*({number})\s*-\s*({number})\s*", cell)
         or re.fullmatch(rf"\s*[(\[]\s*(-?{number})\s*,\s*(-?{number})\s*[)\]]\s*", cell))
    if not m:
        raise ValueError(f"the cell {cell!r} of {stored_column(column)!r} is not an interval (low-high or (low, high))")
    return float(m.group(1) if column.endswith(":low") else m.group(2))


def _held_parts(row: dict[str, str], columns: list[str]) -> list[Any]:
    """[estimate, low, high, judged units, ...] of a held number or of a verdict at the bar: an estimate or a bound
    that the step left empty is None where the judged units are under `SMALL` (a cell with no judged unit); every
    other cell is read as `_part` reads it, an empty one a problem."""
    judged = _part(row, columns[3])
    return [None if i < 3 and judged < SMALL and not row[stored_column(c)].strip() else _part(row, c)
            for i, c in enumerate(columns)]


def _named(where: dict[str, Any]) -> dict[str, Any]:
    """The filter's selections by name (an equality or a list of values), its comparisons (`COMPARE`) left out."""
    return {k: v for k, v in where.items() if not isinstance(v, dict)}


def _table(full: str, path: Any, held: bool = False) -> Any:
    if not isinstance(path, dict) or "column" not in path:
        raise ValueError(f"the path into a table names a column: {path!r}")
    where = dict(path.get("where") or {})
    how, combine = path.get("reduce"), path.get("combine")
    if how not in REDUCE:
        raise ValueError(f"no reduction {how!r} (one of {REDUCE})")
    if combine not in COMBINE:
        raise ValueError(f"no combination {combine!r} (one of {COMBINE})")
    try:
        rows = _rows(full, where)
    except NoRow:  # a count over rows that the names select and the comparisons leave none of is 0
        if how != "count" or _named(where) == where:
            raise
        rows = []
        named = _rows(full, _named(where))
    columns = path["column"] if isinstance(path["column"], list) else [path["column"]]
    for c in columns + ([path["divide_by"]] if path.get("divide_by") else []):
        if stored_column(c) not in (rows or named)[0]:
            raise ValueError(f"{os.path.basename(full)} has no column {stored_column(c)!r}")
    if path.get("per_row"):  # the columns made one number in each row, then reduced over the rows
        if not combine or how in ("count", "distinct"):
            raise ValueError("`per_row` combines the columns of each row (`combine`) before a reduction of numbers")
        made = [_combined(combine, [_part(r, c) for c in columns]) for r in rows]
        if how is None and len(made) != 1:
            raise ValueError(f"{len(rows)} rows of {os.path.basename(full)} have {where}; a value needs one")
        got: Any = made[0] if how is None else _reduced(how, made)
    elif path.get("divide_by"):
        got = sum(_part(r, columns[0]) for r in rows) / sum(_part(r, path["divide_by"]) for r in rows)
    elif how is None:
        if len(rows) != 1:
            raise ValueError(f"{len(rows)} rows of {os.path.basename(full)} have {where}; a value needs one")
        got = _held_parts(rows[0], columns) if held and len(columns) >= 4 else [_part(rows[0], c) for c in columns]
    elif how == "count":
        got = [len(rows)]
    elif how == "distinct":
        got = [len({r[stored_column(c)] for r in rows}) for c in columns]
    else:
        got = [_reduced(how, [_part(r, c) for r in rows]) for c in columns]
    if not path.get("divide_by") and not path.get("per_row"):
        if combine:
            got = _combined(combine, got)
        elif not isinstance(path["column"], list) or how == "count":
            got = got[0]
    if path.get("other"):
        o = path["other"]
        again = _table(full, {**{k: v for k, v in path.items() if k not in ("other", "scale", "beside", "turned")},
                              "where": {**where, **o["where"]}})
        got = _combined(o.get("combine", "difference"), [got, again])
    if path.get("scale") is not None:
        got = [None if x is None else x * path["scale"] for x in got] if isinstance(got, list) else \
            got * path["scale"]
    if path.get("turned"):  # a difference read the other way round: [estimate, low, high, ...] negated
        if not isinstance(got, list) or len(got) < 3:
            raise ValueError("`turned` negates an estimate with its interval [estimate, low, high, ...]")
        got = [None if x is None else -x for x in (got[0], got[2], got[1])] + got[3:]
    if path.get("beside"):  # the same cell read in another row (the count of both halves beside a held one)
        b = path["beside"]
        more = _table(full, {"where": {**where, **b["where"]}, "column": list(b["column"])})
        got = (got if isinstance(got, list) else [got]) + more
    return got


def _reduced(how: str, vals: list[Any]) -> Any:
    return {"min": min, "max": max, "sum": sum, "mean": lambda v: sum(v) / len(v), "median": statistics.median,
            "range": lambda v: [min(v), max(v)]}[how](vals)


def _json_step(node: Any, step: Any) -> Any:
    if step == "#":
        return len(node)
    if isinstance(step, dict):
        if not isinstance(node, list):
            raise ValueError(f"a selection {step!r} is made in a list, not in {type(node).__name__}")
        found = [e for e in node if isinstance(e, dict) and all(str(e.get(k)) == str(v) for k, v in step.items())]
        if len(found) != 1:
            raise ValueError(f"{len(found)} elements of the list have {step!r}; a step selects one")
        return found[0]
    return node[step]


def read_source(full: str | os.PathLike, path: Any, held: bool = False) -> Any:
    """The raw number (or list of numbers) at `path` in the file `full` (`Source` says what a path is). `held`: the
    path reads [estimate, low, high, judged units, ...] of a held number or of a verdict at the bar (`reads_held`)."""
    full = str(full)
    if full.endswith((".tsv", ".csv", ".tsv.gz", ".csv.gz")):
        return _table(full, path, held)
    if full.endswith((".json", ".py")):
        if isinstance(path, dict):  # several paths combined: {"keys": [path, ...], "combine": ..., "scale": ...}
            if path.get("combine") not in COMBINE:
                raise ValueError(f"no combination {path.get('combine')!r} (one of {COMBINE})")
            got: Any = [read_source(full, p) for p in path["keys"]]
            got = _combined(path["combine"], got) if path.get("combine") else got
            return got * path["scale"] if path.get("scale") is not None else got
        if path and all(isinstance(p, list) for p in path):  # several paths: their numbers, in order
            return [read_source(full, p) for p in path]
        node: Any = _module_constant(full, path[0]) if full.endswith(".py") else _json(full)
        for step in path[1:] if full.endswith(".py") else path:
            node = _json_step(node, step)
        return node
    raise ValueError(f"no reader for {os.path.basename(full)} (a table .tsv, .csv or .tsv.gz, .json, or a module's "
                     "constant)")


def _json(full: str) -> Any:
    with open(full, encoding="utf-8") as fh:
        return json.load(fh)


def _module_constant(full: str, name: str) -> Any:
    """The value of a module's constant `name` (an assignment at the top of the module to a literal), read from its
    text without importing it."""
    tree = ast.parse(Path(full).read_text(encoding="utf-8"))
    for node in tree.body:
        targets = node.targets if isinstance(node, ast.Assign) else [node.target] if isinstance(node, ast.AnnAssign) \
            else []
        if any(isinstance(t, ast.Name) and t.id == name for t in targets) and node.value is not None:
            return ast.literal_eval(node.value)
    raise KeyError(f"{os.path.basename(full)} has no constant {name!r} assigned a literal")


# ---- the registry -----------------------------------------------------------------------------------------------


@dataclass(frozen=True)
class Value:
    """One number of the paper (written to generated/values.json under its key)."""

    key: str
    raw: Any
    text: str
    plain: str
    source: Source
    sha256: str
    note: str
    format: Format

    def record(self) -> dict[str, Any]:
        return {"raw": self.raw, "text": self.text, "plain": self.plain, "file": self.source.file,
                "root": self.source.root, "path": self.source.path, "sha256": self.sha256, "note": self.note,
                "format": self.format.spec()}


@dataclass
class Registry:
    """The paper's numbers. `repository` is this repository's folder, `data` the data root (or None: then a value
    read from the data root is refused)."""

    repository: Path
    data: Path | None = None
    values: dict[str, Value] = field(default_factory=dict)

    def base(self, root: str) -> Path:
        if root == "data":
            if self.data is None:
                raise ValueError("a value of the data root needs the data root (idtrack-repro.toml, [data] root)")
            return Path(self.data)
        return Path(self.repository)

    def add(self, key: str, source: Source, fmt: Format, note: str = "") -> Value:
        """Read the number at `source`, format it and register it under `key`; a key is registered once."""
        if not KEY.match(key):
            raise ValueError(f"{key!r} is not a key (dotted, lower case: {KEY.pattern})")
        if key in self.values:
            raise ValueError(f"{key!r} is registered twice")
        full = self.base(source.root) / source.file
        raw = read_source(full, source.path, reads_held(fmt))
        raw = no_spread(raw) if is_share(fmt) else raw
        printed = fmt(raw)
        value = Value(key, raw, printed.tex, printed.plain, source, sha256(full), note or fmt.note, fmt)
        self.values[key] = value
        return value

    def tsv(self, key: str, file: str, fmt: Format, *, column: str | list[str], where: dict[str, Any] | None = None,
            reduce: str | None = None, divide_by: str | None = None, root: str = "repository", note: str = "") -> Value:
        """`add` for a table: the rows `where` holds, their `column` (`Source`)."""
        path: dict[str, Any] = {"where": {k: [str(x) for x in v] if isinstance(v, (list, tuple)) else
                                          v if isinstance(v, dict) else str(v) for k, v in (where or {}).items()},
                                "column": column}
        if reduce:
            path["reduce"] = reduce
        if divide_by:
            path["divide_by"] = divide_by
        return self.add(key, Source(file, path, root), fmt, note)

    def __getitem__(self, key: str) -> Value:
        return self.values[key]

    def write(self, folder: str | os.PathLike) -> tuple[Path, Path, Path]:
        """Write `values.tex` (`\\setval{key}{text}`, sorted), `values.json` and the values' parts
        (`PARTS_FILE`, `parts_text`) into `folder`."""
        out = Path(folder)
        out.mkdir(parents=True, exist_ok=True)
        keys = sorted(self.values)
        tex = ["% Generated by `idtrack-repro paper values` (idtrack-reproducibility, docs/paper.md): every number of",
               "% the paper as \\setval{key}{text}, read from the files named in values.json. Never edited by hand."]
        tex += [f"\\setval{{{k}}}{{{self.values[k].text}}}" for k in keys]
        (out / "values.tex").write_text("\n".join(tex) + "\n", encoding="utf-8")
        records = {k: self.values[k].record() for k in keys}
        (out / "values.json").write_text(json.dumps(records, indent=1, sort_keys=True) + "\n", encoding="utf-8")
        (out / PARTS_FILE).write_text(parts_text(json.loads(json.dumps(records))), encoding="utf-8")
        return out / "values.tex", out / "values.json", out / PARTS_FILE


def check(values_json: str | os.PathLike, repository: Path, data: Path | None = None) -> list[str]:
    """The problems of a written values.json: a file whose sha256 changed, a raw number that is no longer at its
    path, a text that its format does not give from the raw number; none where no values.json is written."""
    problems = []
    if not Path(values_json).exists():
        return problems
    records = json.loads(Path(values_json).read_text(encoding="utf-8"))
    for key, r in sorted(records.items()):
        base = data if r["root"] == "data" else repository
        if base is None:
            problems.append(f"{key}: read from the data root, which is not given")
            continue
        full = Path(base) / r["file"]
        if not full.exists():
            problems.append(f"{key}: {r['file']} does not exist")
            continue
        if sha256(full) != r["sha256"]:
            problems.append(f"{key}: {r['file']} has changed since the value was written")
        try:
            raw = read_source(full, r["path"], reads_held(Format.from_spec(r["format"])))
        except (ValueError, KeyError, IndexError) as e:
            problems.append(f"{key}: {e}")
            continue
        raw = no_spread(raw) if is_share(Format.from_spec(r["format"])) else raw
        if raw != r["raw"]:
            problems.append(f"{key}: {r['file']} holds {raw!r} where the value says {r['raw']!r}")
        if Format.from_spec(r["format"])(r["raw"]).tex != r["text"]:
            problems.append(f"{key}: its text {r['text']!r} is not its raw number under its format")
    return problems
