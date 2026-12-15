"""The numbers and tables the paper states, each declared with the half of the fold it reads and read from the file
that holds it (docs/paper.md, "Numbers"; docs/fold.md, "Which half each stated number reads").

Every number the paper states is declared once (`declarations`), before any outcome of IDTrack on a held-out unit is
read, as a `stated.Stated`: its key, its file and the rows and column it is read from, its format, its half, its kind,
the keys it is compared with and the column of its judged units. The declarations live in the modules of
`paper.keys`, one per part of the paper; `Declare` makes them. `registry` reads every declared number whose file
exists into a `values.Registry`: a number whose table is awaited (not published, not in the data root, or without a
column its path reads) registers nothing, and a figure prints its sentence without it. A figure that states a number
in its words takes it from the registry too (its `plain` text), so that the figure and the prose cannot disagree.
`tables` gives every generated table with its records.

Drafts (keys `draft.*`) are placeholders that proved the chain before any result existed; they stay on the list,
which is closed, and are not results of the paper: nothing of the paper prints them.
"""
from __future__ import annotations

import csv
import json
import re
from collections.abc import Callable
from decimal import Decimal
from pathlib import Path
from typing import Any

from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper import stated as S
from idtrack_reproducibility.paper import values as V
from idtrack_reproducibility.paper.tables import Column, Table
from idtrack_reproducibility.paper.tables import latex_text as tables_text

__all__ = ["CASES", "DESIGN", "G_BY_DISTANCE", "SURVEY", "SURVEY_DATING", "VOCABULARIES", "Declare", "declarations",
           "labelled", "define", "published", "register", "registry", "sealed", "tables", "twin_problems",
           "unregistered"]

SURVEY = "results/experiments/survey/records/summary.json"
"""The survey's pilot: the tables of its 288 sampled series (docs/experiments/survey.md, "The pilot")."""
SURVEY_DATING = "results/experiments/survey/records/summary_dating.json"
"""The pilot's lists by IDTrack's dating over both halves, the instrument's measures: their ages on the day of deposit
and their agreement within a series (docs/experiments/survey.md, "The pilot")."""
VOCABULARIES = "results/experiments/vocabularies/derived/scores/"
"""The lists that data are joined to, each dated (docs/experiments/vocabularies.md)."""

CASES = {figure: f"src/idtrack_reproducibility/paper/cases_{figure}.json" for figure in ("fig1", "fig2", "fig4")}
"""The stored cases of the illustrations, per figure (`paper.cases`): the numbers printed inside an illustration
are registered from them (keys `fig<n>.a.*`)."""

DESIGN = "src/idtrack_reproducibility/paper/design.py"
"""The constants of the paper's design that it states (the scorecard's margin, the bars of the rules), read from the
module by name."""

G_BY_DISTANCE = "results/g/v0.2.0/all/by_distance.tsv"
"""Family G's lines of families A and A* by their distance in releases to release 115, per subject and organism: n
(the lines kept), right, and the share right among the lines the truth decides (docs/families/g.md, "Tables")."""
SERVICE = "ensembl_rest"
"""The subject of family G that poses the question of history itself: Ensembl's ID History Converter (REST)."""


def published(experiment: str, rel: str) -> str:
    """The published path of an experiment's file (`sources.PREFIX`)."""
    return f"{sources.PREFIX}{experiment}/{rel}"


def sealed(experiment: str, rel: str) -> str:
    """The path of an experiment's sealed file once the fold is opened (`sources.SEALED_PREFIX`): `rel` is the sealed
    file's own path (`<name>_sealed.<ext>`)."""
    return f"{sources.SEALED_PREFIX}{experiment}/{rel}"


def _where(where: dict[str, Any] | None) -> dict[str, Any]:
    return {k: [str(x) for x in v] if isinstance(v, (list, tuple)) else v if isinstance(v, dict) else str(v)
            for k, v in (where or {}).items()}


class Declare:
    """Makes the declarations (`stated.Stated`) of one registry of the paper's numbers.

    - `table`: a number of a table: the rows `where` selects, their `column`, a `reduce`, `divide_by`, `combine`,
      `other` or `scale` (`values.Source`);
    - `json`: a number at a path of keys in a JSON file (or of the constants of the paper's code: `design`), or
      several paths combined (`combine`);
    - `held`: a rate of the held-out half by the small rule (`values.held`): the columns of its estimate, its interval
      and its judged units, and, for a share, the count `k` of `n` read in the same row and in the row of both halves
      beside it (the half's column of `where` set to `both`);
    - `word`: a number in words (`values.word`); on the held-out half it reads its judged units beside it.

    Each takes the number's half and kind (`stated.KINDS`), the keys it is compared with (`paired`), the column of its
    judged units (`judged`) and a note in words."""

    def __init__(self) -> None:
        self.stated: list[S.Stated] = []

    def _add(self, key: str, file: str, path: Any, fmt: V.Format, half: str, kind: str, paired: tuple | list,
             judged: str, note: str) -> None:
        self.stated.append(S.Stated(key, file, path, fmt, half, kind, tuple(paired), judged, note))

    def table(self, key: str, file: str, fmt: V.Format, half: str, kind: str, *, column: str | list[str],
              where: dict[str, Any] | None = None, reduce: str | None = None, divide_by: str | None = None,
              combine: str | None = None, other: dict[str, Any] | None = None, scale: float | None = None,
              per_row: bool = False, judged: str = "", paired: tuple | list = (), note: str = "") -> None:
        path: dict[str, Any] = {"where": _where(where), "column": column}
        for name, value in (("reduce", reduce), ("divide_by", divide_by), ("combine", combine), ("scale", scale)):
            if value is not None:
                path[name] = value
        if per_row:
            path["per_row"] = True
        if other is not None:
            path["other"] = {**other, "where": _where(other.get("where"))}
        self._add(key, file, path, fmt, half, kind, paired, judged, note)

    def json(self, key: str, file: str, fmt: V.Format, half: str, kind: str, *keys: Any, combine: str | None = None,
             judged: str = "", paired: tuple | list = (), note: str = "") -> None:
        """A number at a path of keys; with `combine`, `keys` are several paths made one number (`values.COMBINE`)."""
        path: Any = {"keys": list(keys), "combine": combine} if combine else list(keys)
        self._add(key, file, path, fmt, half, kind, paired, judged, note)

    def design(self, key: str, fmt: V.Format, *keys: Any, note: str = "") -> None:
        """A constant of the paper's design (`DESIGN`), read by its name and keys."""
        self._add(key, DESIGN, list(keys), fmt, "none", "design", (), "", note)

    def held(self, key: str, file: str, half: str, kind: str, *, where: dict[str, Any], estimate: str, low: str,
             high: str, judged: str, k: str | None = None, n: str | None = None, inner: V.Format | None = None,
             label: str = "", turned: bool = False, paired: tuple | list = (), note: str = "") -> None:
        column = [estimate, low, high, judged] + ([k, n] if k and n else [])
        path: dict[str, Any] = {"where": _where(where), "column": column}
        if turned:
            path["turned"] = True
        if k and n:
            col = next((c for c in S.HALF_COLUMNS if c in where and S.half_of(where[c]) is not None), None)
            if col is None:
                raise ValueError(f"{key}: a held share names the column of its half in `where`")
            path["beside"] = {"where": {col: "both"}, "column": [k, n]}
        self._add(key, file, path, V.held(inner or V.percent(1), label), half, kind, paired, judged, note)

    def word(self, key: str, file: str, half: str, kind: str, *, column: str | list[str],
             where: dict[str, Any] | None = None, reduce: str | None = None, combine: str | None = None,
             per_row: bool = False, style: str = "", scale: float = 1, bound: str | None = None,
             judged: str = "", paired: tuple | list = (), note: str = "") -> None:
        if judged and (combine or isinstance(column, list)):
            raise ValueError(f"{key}: a word of the held-out half reads one column beside its judged units")
        path: dict[str, Any] = {"where": _where(where), "column": [column, judged] if judged else column}
        for name, value in (("reduce", reduce), ("combine", combine)):
            if value is not None:
                path[name] = value
        if per_row:
            path["per_row"] = True
        self._add(key, file, path, V.word(style, scale, bound), half, kind, paired, judged, note)


def declarations() -> list[S.Stated]:
    """Every number the paper states, declared (`paper.keys`), those that wait on a step marked (`keys.waits`)."""
    from idtrack_reproducibility.paper import keys
    from idtrack_reproducibility.paper.keys import waits

    d = Declare()
    define(d)
    for module in keys.MODULES:
        module.declare(d)
    return waits.mark(d.stated)


def _missing_columns(full: Path, path: dict[str, Any]) -> list[str]:
    """The columns a table's path reads or selects by that the stored table does not hold yet."""
    import gzip

    opener = gzip.open if full.name.endswith(".gz") else open
    with opener(full, "rt", newline="", encoding="utf-8") as fh:
        header = next(csv.reader(fh, delimiter="," if ".csv" in full.name else "\t"), [])
    wanted = list(path.get("where") or {}) + (path["column"] if isinstance(path["column"], list) else [path["column"]])
    wanted += [path["divide_by"]] if path.get("divide_by") else []
    wanted += list((path.get("beside") or {}).get("column", []))
    return [c for c in wanted if V.stored_column(c) not in header]


def labelled(path: Any) -> Any:
    """The path with `{label}` in its values replaced by the label of the version of IDTrack the paper states
    (`sources.LABEL`)."""
    if "{label}" not in repr(path):
        return path
    lab = sources.LABEL

    def fill(x: Any) -> Any:
        if isinstance(x, str):
            return x.replace("{label}", lab)
        if isinstance(x, list):
            return [fill(y) for y in x]
        if isinstance(x, dict):
            return {k: fill(v) for k, v in x.items()}
        return x
    return fill(path)


def register(reg: V.Registry, s: S.Stated) -> V.Value | None:
    """Read a declared number into the registry; None where its table is awaited (`sources.Awaited`, a column, a row
    or a field the stored file does not hold yet), or where the small rule states no such number (`values.TooFew`)."""
    return _register(reg, s)[0]


def _register(reg: V.Registry, s: S.Stated) -> tuple[V.Value | None, str]:
    """(the value, ""), or (None, why it is not read: "" where its file does not exist, else what the file lacks)."""
    if s.file.startswith((sources.PREFIX, sources.SEALED_PREFIX)):
        try:
            root, file = sources.locate(s.file, reg.repository, reg.data)
            path = labelled(s.path)
        except (sources.Awaited, ValueError):  # not published, not stored, or not yet declared or labelled: the
            return None, ""  # check of the declarations (`stated.problems`) names a path that no step declares
    else:
        root, file, path = "repository", s.file, s.path
        if not (reg.repository / file).is_file():
            return None, ""
    full = reg.base(root) / file
    if isinstance(path, dict) and "column" in path:
        missing = _missing_columns(full, path)
        if missing:
            return None, f"{file} holds no column {', '.join(missing)}"
    try:
        return reg.add(s.key, V.Source(file, path, root), s.fmt, s.note), ""
    except V.TooFew:  # the small rule: on so few judged units the number is not stated, the sentence gives counts
        return None, ""
    except V.NoRow as e:  # a row the stored file does not hold yet (written before the step that writes it)
        return None, str(e) or f"{file} holds no row its filter selects"
    except (KeyError, IndexError) as e:  # a field the stored file does not hold yet
        if isinstance(path, dict) and "column" in path:
            raise
        return None, f"{file} holds no field {e}"


def unregistered(repository: Path, data: Path | None = None, waiting: bool = True) -> list[str]:
    """The declared numbers whose file exists and that do not register, with what the file lacks, and, with `waiting`,
    those that still wait on a step (`stated.Stated.waits`). `paper check` names them as problems: before the opening
    the numbers of the open half and of both halves (a sealed file is not there yet), the numbers that wait apart;
    once a sealed half is opened (`stated.opened`), every number, none awaited any more."""
    reg = V.Registry(Path(repository), Path(data) if data else None)
    out = []
    for s in declarations():
        if s.waits:
            if waiting:
                out.append(f"{s.key}: it still waits on {s.waits}")
            continue
        try:
            got, why = _register(reg, s)
        except ValueError as e:  # a number its format cannot print (a rate on too few units, more than one row)
            got, why = None, str(e)
        if got is None and why:
            out.append(f"{s.key}: its file exists and it does not register: {why}")
    return out


def _at_open(path: Any) -> tuple[Any, bool]:
    """(a sealed number's path with its half set to the open half, whether a row of the open half answers it): the
    filter's half column (`stated.HALF_COLUMNS`) of a table, the count of both halves beside it (`beside`) as well, or
    the step of each JSON path that names the half. A qualified half (`sealed_strict`) has no open counterpart by its
    definition, and a number of the organisms on which nothing was developed (kind `organisms`: every unit held out)
    has no open half; a path that names no half reads the open twin as it reads the sealed file."""
    if isinstance(path, dict):
        where = dict(path.get("where") or {})
        col = next((c for c in S.HALF_COLUMNS if c in where and S.half_of(where[c]) is not None), None)
        if col is None:
            return path, True
        if S.half_of(where[col]) != str(where[col]):
            return path, False
        where[col] = "open"
        out = {**path, "where": where}
        if path.get("beside"):
            out["beside"] = {**path["beside"], "where": {k: "open" if k == col else v
                                                         for k, v in path["beside"]["where"].items()}}
        return out, True

    def step(p: list[Any]) -> list[Any]:
        for i, x in enumerate(p):
            if isinstance(x, str):
                for h in S.HALVES[:3]:
                    if x == h or x.endswith("_" + h):
                        return p[:i] + [x[: len(x) - len(h)] + "open"] + p[i + 1:]
        return p

    if not path:  # a JSON path of no step: the whole file, which names no half
        return path, True
    if all(isinstance(p, list) for p in path):
        return [step(p) for p in path], True
    return step(list(path)), True


def twin_problems(repository: Path, data: Path | None = None) -> list[str]:
    """Before the opening, every number of a sealed file read in shape from its open twin (`stated.pair_of`), with its
    half set to the open half (`_at_open`): the twin is stored and published, it holds the columns the path reads and
    selects by, its filter selects a row, and the format prints the number read there (a number the small rule does
    not state passes). A sealed number of a kind with no open half, or of a qualified half, has no open counterpart:
    its twin, where it is published, is checked for its columns alone. No cell of a sealed file is read; `paper check`
    names these problems before the opening, and `idtrack-repro experiments publish --sealed` refuses to open the fold
    while one is named, since no list can be logged after the opening."""
    reg = V.Registry(Path(repository), Path(data) if data else None)
    out = []
    for s in declarations():
        if s.waits or not s.file.startswith(sources.SEALED_PREFIX):
            continue
        twin = S.pair_of(s.file)
        path, rows = _at_open(labelled(s.path))
        rows = rows and s.kind != "organisms"
        try:
            root, file = sources.locate(twin, repository, data)
        except sources.Awaited:
            if rows:
                out.append(f"{s.key}: its open twin {twin} is not stored")
            continue
        except ValueError as e:
            if rows:
                out.append(f"{s.key}: its open twin is not published: {e}")
            continue
        full = reg.base(root) / file
        if isinstance(path, dict) and "column" in path:
            missing = _missing_columns(full, path)
            if missing:
                out.append(f"{s.key}: its open twin {file} holds no column {', '.join(missing)}")
                continue
        if not rows:
            continue
        try:
            raw = V.read_source(full, path, V.reads_held(s.fmt))
            s.fmt(V.no_spread(raw) if V.is_share(s.fmt) else raw)
        except V.TooFew:
            pass
        except V.NoRow:
            out.append(f"{s.key}: no row of its open twin {file} has the filter of the open half")
        except (ValueError, KeyError, IndexError, TypeError) as e:
            out.append(f"{s.key}: its open twin {file} does not give a number its format prints: "
                       f"{type(e).__name__}: {e}")
    return out


def registry(repository: Path, data: Path | None = None) -> V.Registry:
    """The registry with every declared number whose file exists read."""
    reg = V.Registry(Path(repository), Path(data) if data else None)
    for s in declarations():
        register(reg, s)
    return reg


def define(d: Declare) -> None:
    """Declare the drafts: family G's service by distance (no fold: family G is not split)."""
    service = {"subject": SERVICE}
    d.table("draft.distance.organisms", G_BY_DISTANCE, V.count(), "none", "no_idtrack", column="distance",
            where=service | {"distance": "0-0"}, reduce="count", note="the organisms the service was asked for")
    d.table("draft.distance.current.lowest", G_BY_DISTANCE, V.percent(0, "at_least"), "none", "no_idtrack",
            column="rate", where=service | {"distance": "0-0"}, reduce="min",
            note="the lowest share right among the organisms, for identifiers of the current release")
    d.table("draft.distance.oldest.range", G_BY_DISTANCE, V.span(V.percent(0)), "none", "no_idtrack", column="rate",
            where=service | {"distance": "31+"}, reduce="range",
            note="the shares right among the organisms, for the oldest identifiers asked")
    d.table("draft.distance.oldest.organisms", G_BY_DISTANCE, V.count(), "none", "no_idtrack", column="rate",
            where=service | {"distance": "31+"}, reduce="count", note="the organisms with identifiers in the oldest band")
    d.table("draft.distance.oldest.n", G_BY_DISTANCE, V.count(), "none", "no_idtrack", column="n",
            where=service | {"distance": "31+"}, reduce="sum", note="the lines of the oldest band, all organisms")
    d.table("draft.distance.n.range", G_BY_DISTANCE, V.span(V.count()), "none", "no_idtrack", column="n",
            where=service, reduce="range", note="the lines behind each point of the draft panel")


def tables(repository: Path, data: Path | None = None) -> list[tuple[Table, list[dict[str, str]]]]:
    """Every generated table of the paper, with its records: the halves of every accuracy and the scorecard, once they
    exist in this repository (`_summaries`), and the real tasks (Extended Data Table 2, `tasks.written`), whose
    numbers are keys the manuscript fills."""
    from idtrack_reproducibility.paper import tasks

    return _summaries(Path(repository)) + [tasks.written(Path(repository))]


def _interval(fields: tuple[str, str, str], inner: V.Format, units: str = ""):
    """A cell of an estimate with its interval from three fields of a record; "--" where they are empty, and the
    judged units alone where the record's `units` field is under `values.SMALL` (no rate on so few units). `inner` is
    a format or a function of the record that gives it (the format of the row's own number)."""
    def cell(r: dict[str, str]) -> str:
        if units and r.get(units) and float(r[units]) < V.SMALL:
            n = int(float(r[units]))
            return V.count()(n).tex + (" unit" if n == 1 else " units")
        if not all(r.get(f) for f in fields):
            return "--"
        fmt = inner(r) if callable(inner) and not isinstance(inner, V.Format) else inner
        return V.interval(fmt)([float(r[f]) for f in fields]).tex
    return cell


def _inner(listed: dict[str, dict[str, str]], key: str) -> V.Format:
    """The format of a held number of the list as its estimate prints (a percentage, or points), read from the list's
    own `format`."""
    return V.Format.from_spec(json.loads(listed[key]["format"])["inner"])


def _as_points(fmt: V.Format) -> V.Format:
    """A difference of two numbers of `fmt` in percentage points, with its places: of two percentages, the
    difference times 100; of two numbers already in points, the same."""
    return V.Format("number", fmt.decimals, scale=100 if fmt.kind == "percent" else fmt.scale)


def _difference_places(r: dict[str, str]) -> V.Format:
    """The format of a difference of Extended Data Table 1, in points: one decimal, and two where an end of its
    interval would print as zero with one (it lies within a tenth of a point of zero), so that the interval says on
    which side of zero it ends."""
    ends = [float(r[f]) * 100 for f in ("difference_low", "difference_high") if r.get(f)]
    return V.Format("number", 2 if any(abs(x) < 0.1 for x in ends) else 1, scale=100)


def _counted(fields: tuple[str, str, str], key: str, inner: V.Format) -> Callable[[dict[str, str]], str]:
    """A share of Extended Data Table 1: its estimate with its interval (`_interval`), or, where the row rests on
    fewer than `values.SMALL` judged units (`scorecard.few`), its count, k of n, by the parts of the stated key the
    row names in `key` (the paper's rule of a rate on few units: no interval)."""
    from idtrack_reproducibility.paper import scorecard

    whole = _interval(fields, inner)

    def cell(r: dict[str, str]) -> str:
        if scorecard.few(r) and r.get(key):
            return f"\\valk{{{r[key]}}} of \\valn{{{r[key]}}}"
        return whole(r)
    return cell


def _difference_cell(points: Callable[[dict[str, str]], V.Format]) -> Callable[[dict[str, str]], str]:
    """The difference of the two halves of Extended Data Table 3, in points with its interval (`_interval`); where
    the interval excludes zero (`differs`) and its end nearer zero would print as zero at the row's places, with the
    fewest more places that print that end on its side of zero."""
    def cell(r: dict[str, str]) -> str:
        fmt = points(r)
        if r.get("differs") == "1" and all(r.get(f) for f in ("difference_low", "difference_high")):
            low, high = float(r["difference_low"]), float(r["difference_high"])
            end, bound = (low, "at_least") if low > 0 else (high, "at_most")
            places = fmt.decimals
            while V.rounded(Decimal(str(end)) * Decimal(str(fmt.scale)), places, bound) == 0 and places < 6:
                places += 1
            fmt = V.Format(fmt.kind, places, scale=fmt.scale)
        return _interval(("difference", "difference_low", "difference_high"), fmt)(r)
    return cell


DIFFERENCE = re.compile(r"(^|[._])(margin|minus)([._]|$)")
"""A key named for a margin or for one route less another: a paired difference of two shares, printed in points
(Extended Data Table 3), whatever the format of the key's own sentence."""


def no_units(r: dict[str, str]) -> bool:
    """Whether a row of the table of the halves has no judged unit in either half (Extended Data Table 3 leaves it
    out; Supplementary Table 2 keeps it)."""
    return all(float(r.get(f"{h}_units") or 0) == 0 for h in ("open", "sealed"))


def not_printed(key: str) -> bool:
    """Whether Extended Data Table 3 leaves a row of the table of the halves out (`design.HALVES_NOT_PRINTED`: a key,
    or the start of keys)."""
    from idtrack_reproducibility.paper import design

    return any(key == k or (k.endswith("_") and key.startswith(k)) for k, _ in design.HALVES_NOT_PRINTED)


def _summaries(repository: Path) -> list[tuple[Table, list[dict[str, str]]]]:
    """The tables written from the list of stated numbers once they exist in this repository: the halves of every
    accuracy side by side (`halves.FILE`; Extended Data Table 3 leaves out the rows of `design.HALVES_NOT_PRINTED`,
    which Supplementary Table 2 keeps) and the scorecard (`scorecard.FILE`, printed with the design's words of each row:
    `scorecard.printed`)."""
    from idtrack_reproducibility.paper import halves, scorecard

    out = []
    share = V.percent(1)
    if (repository / halves.FILE).is_file():
        with open(repository / halves.FILE, newline="", encoding="utf-8") as fh:
            stored = list(csv.DictReader(fh, delimiter="\t"))
        rows = [r for r in stored if not not_printed(r["key"]) and not no_units(r)]
        left = sorted(r["key"] for r in stored if not_printed(r["key"]) or no_units(r))
        with open(repository / S.LIST, newline="", encoding="utf-8") as fh:
            listed = {r["key"]: r for r in csv.DictReader(fh, delimiter="\t")}

        def own(r: dict[str, str]) -> V.Format:  # the row's number as the list prints it: a percentage, or points
            fmt = _inner(listed, r["key"])
            return _as_points(fmt) if DIFFERENCE.search(r["key"]) else fmt

        def points(r: dict[str, str]) -> V.Format:
            return _as_points(_inner(listed, r["key"]))

        def key(r: dict[str, str]) -> str:
            return "\\texttt{" + tables_text(r["key"]).replace(".", ".\\allowbreak{}") + "}"

        columns = (Column("key", key),) + tuple(
            Column(f"{h}_estimate", _interval((f"{h}_estimate", f"{h}_low", f"{h}_high"), own, f"{h}_units"))
            for h in halves.HALVES) + (
            Column("difference", _difference_cell(points)),)
        where = {"key": {"not": left}} if left else {}
        out.append((Table("halves", columns, V.Source(halves.FILE, {"where": where, "column": list(halves.COLUMNS)})),
                    rows))
    if (repository / scorecard.FILE).is_file():
        with open(repository / scorecard.FILE, newline="", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        cells = {"idtrack": _counted(("idtrack", "idtrack_low", "idtrack_high"), "idtrack_key", share),
                 "careful": _counted(("careful", "careful_low", "careful_high"), "comparator_key", share),
                 "difference": _interval(("difference", "difference_low", "difference_high"), _difference_places)}
        columns = tuple(Column(name, (lambda field: lambda r: r[field])(name)) for name in scorecard.PRINTED_COLUMNS)
        out.append((Table("scorecard", columns, V.Source(scorecard.FILE, {"where": {},
                                                                          "column": list(scorecard.COLUMNS)})),
                    scorecard.printed(rows, cells)))
    return out
