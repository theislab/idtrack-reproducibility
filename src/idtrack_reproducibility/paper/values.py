"""The paper's numbers: one registry, written as `generated/values.tex` and `generated/values.json` (docs/paper.md).

No number the paper states is typed by hand. Each is a `Value`: a key (dotted, lower case), the raw number read from
a file of this repository or of the data root, the text printed, the file it was read from (relative to the
repository or to the data root, never a machine path), where inside the file (`Source.path`), the file's sha256, a
note of its kind and the format that turned the raw number into the text. The manuscript prints a value as
`\\val{key}`; its check reads every file again, compares its sha256 and its raw number and formats the raw number
again with the format stored beside it (`Format.from_spec`).

Formats:

- `count`: an integer, thousands grouped by `THOUSANDS` from `GROUP_FROM` on (`8,500`; `999`);
- `number`: a decimal number with stated decimals (`0.77`);
- `percent`: a share between 0 and 1 printed as a percentage with stated decimals (`56.4%`);
- `ratio`: a ratio with stated decimals, as a fold change (`2.5-fold`), with a times sign (`2.5x`) or bare;
- `span`: two numbers as a range (`56-92%`: the unit once, at the end), rounded outwards (the lower down, the upper
  up), so that the printed range holds the measured one;
- `interval`: an estimate with its interval (`91.0% (90.3-91.6%)`, optionally labelled: `95% CI`), the estimate
  rounded to nearest and the interval outwards.

Directional rounding: a value stated as a bound is rounded so that the printed statement stays true. An "at most"
value (`bound="at_most"`) is rounded up, an "at least" value (`bound="at_least"`) down. Without a bound a number is
rounded half up; a share is never printed as 100% unless it is 1, nor as 0% unless it is 0 (it is rounded down from
just below 1 and up from just above 0). Rounding is done on the decimal form of the number (`Decimal(str(x))`), so
that 0.565 is not taken for 0.56499999.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import os
import re
from dataclasses import dataclass, field
from decimal import ROUND_CEILING, ROUND_FLOOR, ROUND_HALF_UP, Decimal
from pathlib import Path
from typing import Any

__all__ = ["GROUP_FROM", "THOUSANDS", "Format", "Registry", "Source", "Value", "count", "interval", "number",
           "percent", "ratio", "read_source", "rounded", "sha256", "span"]

THOUSANDS = ","
"""The separator of thousands, as the journal prints them (`1,173`). One setting: a thin space is `"\\,"`."""
GROUP_FROM = 1000
"""The smallest whole number whose thousands are grouped (`1,000` with 1000; `1000` and `10,000` with 10000)."""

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
    """How a raw number becomes text. `kind` is one of count, number, percent, ratio, span, interval; `inner` is the
    format of the numbers of a span or an interval."""

    kind: str
    decimals: int = 0
    bound: str | None = None
    style: str = ""
    label: str = ""
    inner: Format | None = None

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
        if self.inner is not None:
            out["inner"] = self.inner.spec()
        return out

    @classmethod
    def from_spec(cls, spec: dict[str, Any]) -> Format:
        """The format a `spec()` describes."""
        inner = spec.get("inner")
        return cls(kind=spec["kind"], decimals=spec.get("decimals", 0), bound=spec.get("bound"),
                   style=spec.get("style", ""), label=spec.get("label", ""),
                   inner=cls.from_spec(inner) if inner else None)

    def __call__(self, raw: Any) -> Printed:
        return getattr(self, "_" + self.kind)(raw)

    # one method per kind
    def _count(self, raw: Any) -> Printed:
        if isinstance(raw, bool) or not isinstance(raw, (int, float)) or float(raw) != int(raw):
            raise ValueError(f"a count must be a whole number, not {raw!r}")
        d = Decimal(int(raw))
        return Printed(_signed(d, True), _signed(d, False))

    def _number(self, raw: Any) -> Printed:
        d = rounded(raw, self.decimals, self.bound)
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

    def _ratio(self, raw: Any) -> Printed:
        d = rounded(raw, self.decimals, self.bound)
        tex, plain = RATIO_SUFFIX[self.style or "fold"]
        return Printed(_signed(d, True) + tex, _signed(d, False) + plain)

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
        d = rounded(raw, inner.decimals, bound)
        if inner.kind == "ratio":
            tex, plain = RATIO_SUFFIX[inner.style or "fold"]
            return _signed(d, True), _signed(d, False), tex, plain
        return _signed(d, True), _signed(d, False), "", ""

    def _span(self, raw: Any) -> Printed:
        lo, hi = self._parts(raw, 2)
        if lo > hi:
            raise ValueError(f"a span runs from its lower to its upper end, not {raw!r}")
        a, ap, unit, unitp = self._bare(lo, "at_least")
        b, bp, _, _ = self._bare(hi, "at_most")
        if a == b:
            return Printed(a + unit, ap + unitp)
        return Printed(f"{a}--{b}{unit}", f"{ap}\u2013{bp}{unitp}")

    def _interval(self, raw: Any) -> Printed:
        est, lo, hi = self._parts(raw, 3)
        if not lo <= est <= hi:
            raise ValueError(f"an interval holds its estimate, not {raw!r}")
        e, ep, unit, unitp = self._bare(est, self.bound)
        a, ap, _, _ = self._bare(lo, "at_least")
        b, bp, _, _ = self._bare(hi, "at_most")
        label = (self.label.replace("%", "\\%") + " ", self.label + " ") if self.label else ("", "")
        return Printed(f"{e}{unit} ({label[0]}{a}--{b}{unit})", f"{ep}{unitp} ({label[1]}{ap}\u2013{bp}{unitp})")


KINDS = {"count": "a count", "number": "a number", "percent": "a share, as a percentage", "ratio": "a ratio",
         "span": "a range", "interval": "an estimate with its interval"}


def count() -> Format:
    """A whole number, thousands grouped."""
    return Format("count")


def number(decimals: int, bound: str | None = None) -> Format:
    """A decimal number with `decimals` places."""
    return Format("number", decimals, bound)


def percent(decimals: int = 0, bound: str | None = None) -> Format:
    """A share (0 to 1) as a percentage with `decimals` places."""
    return Format("percent", decimals, bound)


def ratio(decimals: int = 1, bound: str | None = None, style: str = "fold") -> Format:
    """A ratio: `style` "fold" (`2.5-fold`), "times" (`2.5x`) or "bare" (`2.5`)."""
    if style not in RATIO_SUFFIX:
        raise ValueError(f"no ratio style {style!r}")
    return Format("ratio", decimals, bound, style=style)


def span(inner: Format) -> Format:
    """Two numbers [low, high] as a range, rounded outwards."""
    return Format("span", inner=inner)


def interval(inner: Format, label: str = "") -> Format:
    """An estimate with its interval [estimate, low, high], the interval rounded outwards."""
    return Format("interval", inner=inner, label=label)


# ---- sources ----------------------------------------------------------------------------------------------------

REDUCE = (None, "min", "max", "sum", "mean", "count", "range")


@dataclass(frozen=True)
class Source:
    """Where a raw number lies: a file (relative to `root`, "repository" or "data") and a path inside it.

    For a table (`.tsv`, `.csv`) the path is ``{"where": {column: value or [values], ...}, "column": name or [names],
    "reduce": None | "min" | "max" | "sum" | "mean" | "count" | "range", "divide_by": name}``: the rows whose
    columns equal the values given (compared as text; a list: any of its values); without `reduce` exactly one row, and the value of its column
    (several columns: a list); with `reduce` the column's values over the rows reduced (`count` counts the rows,
    `range` gives [min, max]); with `divide_by` the sum of the column over the rows divided by the sum of that column.
    For a JSON file the path is a list of keys and indices.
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


def read_source(full: str | os.PathLike, path: Any) -> Any:
    """The raw number (or list of numbers) at `path` in the file `full` (`Source` says what a path is)."""
    full = str(full)
    if full.endswith((".tsv", ".csv")):
        if not isinstance(path, dict) or "column" not in path:
            raise ValueError(f"the path into a table names a column: {path!r}")
        where = {k: [str(x) for x in v] if isinstance(v, list) else [str(v)]
                 for k, v in (path.get("where") or {}).items()}
        how = path.get("reduce")
        if how not in REDUCE:
            raise ValueError(f"no reduction {how!r}")
        with open(full, newline="", encoding="utf-8") as fh:
            rows = [r for r in csv.DictReader(fh, delimiter="\t" if full.endswith(".tsv") else ",")
                    if all(r.get(k) in v for k, v in where.items())]
        if not rows:
            raise ValueError(f"no row of {os.path.basename(full)} has {where}")
        columns = path["column"] if isinstance(path["column"], list) else [path["column"]]
        for c in columns + ([path["divide_by"]] if path.get("divide_by") else []):
            if c not in rows[0]:
                raise ValueError(f"{os.path.basename(full)} has no column {c!r}")
        if path.get("divide_by"):
            num = sum(_cell(r[columns[0]]) for r in rows)
            den = sum(_cell(r[path["divide_by"]]) for r in rows)
            return num / den
        if how is None:
            if len(rows) != 1:
                raise ValueError(f"{len(rows)} rows of {os.path.basename(full)} have {where}; a value needs one")
            got = [_cell(rows[0][c]) for c in columns]
            return got if isinstance(path["column"], list) else got[0]
        if how == "count":
            return len(rows)
        vals = [_cell(r[columns[0]]) for r in rows]
        return {"min": min, "max": max, "sum": sum, "mean": lambda v: sum(v) / len(v),
                "range": lambda v: [min(v), max(v)]}[how](vals)
    if full.endswith(".json"):
        with open(full, encoding="utf-8") as fh:
            node: Any = json.load(fh)
        for step in path:
            node = node[step]
        return node
    raise ValueError(f"no reader for {os.path.basename(full)} (a table .tsv or .csv, or .json)")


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
        raw = read_source(full, source.path)
        printed = fmt(raw)
        value = Value(key, raw, printed.tex, printed.plain, source, sha256(full), note or fmt.note, fmt)
        self.values[key] = value
        return value

    def tsv(self, key: str, file: str, fmt: Format, *, column: str | list[str], where: dict[str, Any] | None = None,
            reduce: str | None = None, divide_by: str | None = None, root: str = "repository", note: str = "") -> Value:
        """`add` for a table: the rows `where` holds, their `column` (`Source`)."""
        path: dict[str, Any] = {"where": {k: [str(x) for x in v] if isinstance(v, (list, tuple)) else str(v)
                                          for k, v in (where or {}).items()}, "column": column}
        if reduce:
            path["reduce"] = reduce
        if divide_by:
            path["divide_by"] = divide_by
        return self.add(key, Source(file, path, root), fmt, note)

    def __getitem__(self, key: str) -> Value:
        return self.values[key]

    def write(self, folder: str | os.PathLike) -> tuple[Path, Path]:
        """Write `values.tex` (`\\setval{key}{text}`, sorted) and `values.json` into `folder`."""
        out = Path(folder)
        out.mkdir(parents=True, exist_ok=True)
        keys = sorted(self.values)
        tex = ["% Generated by `idtrack-repro paper values` (idtrack-reproducibility, docs/paper.md): every number of",
               "% the paper as \\setval{key}{text}, read from the files named in values.json. Never edited by hand."]
        tex += [f"\\setval{{{k}}}{{{self.values[k].text}}}" for k in keys]
        (out / "values.tex").write_text("\n".join(tex) + "\n", encoding="utf-8")
        records = {k: self.values[k].record() for k in keys}
        (out / "values.json").write_text(json.dumps(records, indent=1, sort_keys=True) + "\n", encoding="utf-8")
        return out / "values.tex", out / "values.json"


def check(values_json: str | os.PathLike, repository: Path, data: Path | None = None) -> list[str]:
    """The problems of a written values.json: a file whose sha256 changed, a raw number that is no longer at its
    path, a text that its format does not give from the raw number."""
    problems = []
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
            raw = read_source(full, r["path"])
        except (ValueError, KeyError, IndexError) as e:
            problems.append(f"{key}: {e}")
            continue
        if raw != r["raw"]:
            problems.append(f"{key}: {r['file']} holds {raw!r} where the value says {r['raw']!r}")
        if Format.from_spec(r["format"])(r["raw"]).tex != r["text"]:
            problems.append(f"{key}: its text {r['text']!r} is not its raw number under its format")
    return problems
