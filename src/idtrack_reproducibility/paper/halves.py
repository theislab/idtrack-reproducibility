"""The halves of every accuracy of IDTrack side by side (docs/fold.md, "Which half each stated number reads", point 2):
the table of the Extended Data and its panel, written from the list of stated numbers (`stated.LIST`) and nothing
else.

Every row of the list whose kind rests on IDTrack's answers and is compared across the halves (`COMPARED`: an
accuracy of IDTrack, a rule adopted by a contest) and whose format is a held rate (`values.held`) is read three times
from the same summary: the open half from the published file of the twin pair (`stated.pair_of`), and both halves and
the sealed half from the sealed twin, each by the row's own path with its half set (`with_half`). Each half gives its
estimate, its 95 % interval and its judged units. Sealed minus open is given with its 95 % interval by the method of
variance estimates recovered from the two halves' intervals (`stated.difference`), which needs no outcome beyond the
two summaries' own intervals; a row whose interval of the difference excludes zero is marked (`differs` 1, else 0),
and the paper counts such rows beside one in twenty of the rows that have a difference, the number expected by chance.
No test between the halves decides anything. A row with fewer than `values.SMALL` judged units on either half has no
difference (`differs` empty): its cells give the units alone. A share
whose bootstrap interval has no spread (every unit of the half right, or none) takes Wilson's interval over the judged
units (`values.no_spread`), as the printed number does. A row whose half is qualified (`sealed_strict`: the stricter
reading of the sealed half) has no open counterpart by its definition: only its sealed cell is read, and it has no
difference. A row its file does not hold yet is awaited, as in the registry (`values.NoRow`). A cell with no judged
unit, whose estimate and bounds the step left empty, gives its units alone, as the small rule reads it (`values`,
`held`).

`write` writes the table into this repository (`FILE`); before the fold is opened the sealed twins are awaited and
only the open half is filled. The manuscript's table and the paper's keys `halves.*` read that file; the panel is
`figures.ed10_halves`.
"""
from __future__ import annotations

import csv
import io
import json
from pathlib import Path
from typing import Any

from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper import stated as S
from idtrack_reproducibility.paper import values as V

__all__ = ["COLUMNS", "COMPARED", "FILE", "HALVES", "compared", "qualified", "read", "text", "with_half", "write"]

FILE = "results/paper/halves.tsv"
"""The table of the halves, in this repository."""
COMPARED = ("accuracy", "contest")
"""The kinds of stated number whose halves are set side by side: those that rest on IDTrack's answers on units of a
fold that has an open half (the organisms on which nothing was developed have none)."""
HALVES = ("open", "both", "sealed")
COLUMNS = ("key", "experiment", "file") + tuple(f"{h}_{c}" for h in HALVES for c in ("estimate", "low", "high",
                                                                                      "units")) + (
    "difference", "difference_low", "difference_high", "differs")


def _list(repository: Path) -> list[dict[str, str]]:
    with open(Path(repository) / S.LIST, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def compared(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    """The rows of the list whose halves are set side by side (`COMPARED`, a held rate)."""
    return [r for r in rows if r["kind"] in COMPARED and json.loads(r["format"]).get("kind") == "held"]


def with_half(path: Any, half: str) -> Any:
    """A list row's path, reading its estimate, interval and judged units only (turned around where the list's path
    turns them), with its half set to `half`: the filter's half column (`stated.half_column`; a qualified half such as
    `sealed_strict` keeps its qualifier) of a table, or the step of a JSON path that names the half; of several JSON
    paths (one per number: estimate, low, high, judged units, then the counts), the first four, each with its half
    set."""
    if isinstance(path, list) and path and all(isinstance(p, list) for p in path):
        return [with_half(p, half) for p in path[:4]]
    if isinstance(path, dict):
        where = dict(path.get("where") or {})
        col = next((c for c in S.HALF_COLUMNS if c in where and S.half_of(where[c]) is not None), None)
        if col is None:
            raise ValueError(f"the path {path!r} names no half")
        was = str(where[col])
        where[col] = half + was[len(S.half_of(was) or ""):] if S.half_of(was) in S.HALVES[:3] else half
        return {"where": where, "column": list(path["column"])[:4], **({"turned": True} if path.get("turned") else {})}
    steps = list(path)
    for i, step in enumerate(steps):
        if isinstance(step, str):
            for h in S.HALVES[:3]:
                if step == h or step.endswith("_" + h):
                    steps[i] = step[: len(step) - len(h)] + half
                    return steps
    raise ValueError(f"the path {path!r} names no half")


def _path(row: dict[str, str]) -> Any:
    filt = json.loads(row["filter"]) if row["filter"] else {}
    if "keys" in filt:
        return filt["keys"]
    column = json.loads(row["column"]) if row["column"].startswith("[") else row["column"]
    return {**filt, "column": column}


def _read(file: str, path: Any, repository: Path, data: Path | None, share: bool = False) -> list[Any] | None:
    """[estimate, low, high, judged units] of a list row's path in `file`; None where the file is awaited or does not
    hold the row yet. A share (`share`) whose interval has no spread takes Wilson's (`values.no_spread`)."""
    try:
        root, rel = sources.locate(file, repository, data)
    except sources.Awaited:
        return None
    from idtrack_reproducibility.paper.numbers import labelled

    base = Path(repository) if root == "repository" else Path(data)  # type: ignore[arg-type]
    try:
        got = list(V.read_source(base / rel, labelled(path), held=True))[:4]
    except V.NoRow:
        return None
    return V.no_spread(got) if share else got


def qualified(path: Any) -> bool:
    """Whether a list row's path selects a qualified half (a half with a qualifier, such as `sealed_strict`)."""
    if not isinstance(path, dict):
        return False
    where = path.get("where") or {}
    return any(S.half_of(where[c]) is not None and str(where[c]) != S.half_of(where[c])
               for c in S.HALF_COLUMNS if c in where)


def read(repository: Path, data: Path | None = None) -> list[dict[str, Any]]:
    """The table's records, one per compared row of the stored list, sorted by key."""
    out = []
    for row in sorted(compared(_list(repository)), key=lambda r: r["key"]):
        path = _path(row)
        rec: dict[str, Any] = {"key": row["key"], "file": S.pair_of(row["file"]),
                               "experiment": S.pair_of(row["file"])[len(sources.PREFIX):].partition("/")[0]}
        files = {"open": S.pair_of(row["file"]), "both": row["file"], "sealed": row["file"]}
        share = json.loads(row["format"]).get("inner", {}).get("kind") == "percent"
        halves = ("sealed",) if qualified(path) else HALVES
        got = {h: _read(files[h], with_half(path, h), repository, data, share) if h in halves else None
               for h in HALVES}
        for h in HALVES:
            for name, x in zip(("estimate", "low", "high", "units"), got[h] or [None] * 4):
                rec[f"{h}_{name}"] = x
        if got["open"] and got["sealed"] and min(got["open"][3], got["sealed"][3]) >= V.SMALL:
            d, lo, hi = S.difference(tuple(got["sealed"][:3]), tuple(got["open"][:3]))
            rec.update(difference=d, difference_low=lo, difference_high=hi, differs=int(lo > 0 or hi < 0))
        else:
            rec.update(difference=None, difference_low=None, difference_high=None, differs=None)
        out.append(rec)
    return out


def _cell(x: Any) -> str:
    if x is None:
        return ""
    return repr(round(x, 6)) if isinstance(x, float) else str(x)


def text(repository: Path, data: Path | None = None) -> str:
    """The table's text from the stored list, as `write` writes it."""
    buf = io.StringIO()
    w = csv.writer(buf, delimiter="\t", lineterminator="\n")
    w.writerow(COLUMNS)
    for rec in read(repository, data):
        w.writerow([_cell(rec[c]) for c in COLUMNS])
    return buf.getvalue()


def write(repository: Path, data: Path | None = None) -> Path:
    """Write the table (`FILE`) from the stored list; return its path."""
    path = Path(repository) / FILE
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text(repository, data), encoding="utf-8")
    return path
