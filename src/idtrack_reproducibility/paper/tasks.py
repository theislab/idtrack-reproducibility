"""The real tasks of the paper: Figure 8a and Extended Data Table 2 read them from one constant of the design.

`design.TASK_ROUTES` holds, in the order and the words of `design.TASKS`, each task's unit, its n, its three routes
(the usual route, the careful route and IDTrack), each with its words and the key that gives its number, and how
IDTrack was called (`design.CALLS`). This module reads them as `Task` and `Way` (`TASKS`), says where the constant and
`design.TASKS` disagree or a key is not declared (`problems`), gives the share of its unit that a route misses
(`missed`, which places Figure 8a's marks), and writes the rows of Extended Data Table 2 (`table`, `records`), every
number a key of the list of stated numbers or a row of the table of analyses made after the opening, and the
design's words in the paper's vocabulary (`words.printed`; docs/paper.md, "The real tasks"). What no figure draws of
a task, a second outcome or the same outcome on another set, is a further row of the table under the task's own
(`FURTHER`, `further_records`); a task without a usual route prints in its place the share that says why
(`NO_ROUTE`).
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

from idtrack_reproducibility.paper import design
from idtrack_reproducibility.paper.tables import Column, Table, latex_text
from idtrack_reproducibility.paper.values import Source
from idtrack_reproducibility.paper.words import printed

__all__ = ["FILE", "FURTHER", "MARK_ONLY", "NO_MARK", "NO_ROUTE", "TASKS", "Task", "Way", "further_records",
           "made_cell", "missed", "problems", "records", "table", "written"]

FILE = "src/idtrack_reproducibility/paper/design.py"
"""The module the tasks are read from (the source of Extended Data Table 2 in `generated/tables.json`)."""
MARK_ONLY = "mark only"
NO_MARK = "no mark"
AFTER = "aftn:"
"""The prefix of a count that is the n of a row of the table of analyses made after the opening."""


@dataclass(frozen=True)
class Way:
    """One route of a task: its words (`words`, which may hold a key in braces) and what places its mark (`key`):
    a stated key, or "<key> of <n>" (a count with its own n: a stated key, or `aftn:<row>` of the table of analyses
    made after the opening), or `MARK_ONLY` (the mark stands and `place` names the keys "<k> of <n>" it is placed
    from), or `NO_MARK` (no mark; `words` say what stands in its place). `lost`: the key counts what the route
    misses (rows lost), not what it reaches. `counts`: the table prints the key's share as its count, k of n."""

    words: str
    key: str
    lost: bool = False
    place: str = ""
    counts: bool = False

    @property
    def counted(self) -> str:
        """What the route's number is read from: `place` for a mark only, else `key` ('' for no mark)."""
        key = self.place if self.key == MARK_ONLY else self.key
        return "" if key == NO_MARK else key

    @property
    def own_n(self) -> bool:
        """Whether the route is counted on its own n, another population than the task's n."""
        return " of " in self.counted


@dataclass(frozen=True)
class Task:
    """One real task: its group, the task in words, its unit, its n (words with keys in braces), its three routes,
    and how IDTrack was called (`made`, a key of `design.CALLS`). `label` is the task on Figure 8's sheet, in one line,
    and `noun` the unit after its n there."""

    group: str
    task: str
    unit: str
    n: str
    usual: Way
    careful: Way
    call: Way
    label: str
    noun: str
    made: str = ""


def _read(groups=design.TASKS, routes=design.TASK_ROUTES) -> tuple[Task, ...]:
    return tuple(Task(group, row["task"], row["unit"], row["n"], *(Way(**row[w]) for w in ("usual", "careful", "call")),
                      row["label"], row["noun"], row.get("made", ""))
                 for (group, _), row in zip(groups, routes))


TASKS = _read()
"""The real tasks, in the paper's order (`design.TASKS`), as Figure 8a draws them and Extended Data Table 2 prints
them."""

FURTHER = (
    {"under": "join a legacy tumor matrix to its re-quantified matrix",
     "unit": "rows the tumors support", "n": "{crossmodal.legacy_judged_rows}",
     "usual": {"words": "a join by name", "key": "crossmodal.legacy_symbol_supported"},
     "careful": {"words": "the sources tried in turn", "key": "crossmodal.legacy_turn_supported"},
     "call": {"words": "", "key": "crossmodal.legacy_idtrack_supported"}, "made": "none"},
    {"under": "give a count table deposited with symbols alone its gene ids back",
     "unit": "rows that exact matching does not get right, deposits of mouse",
     "n": "{valn:uc_lists.unread_idtrack_share_mouse}",
     "usual": {"words": "a symbol updater on MGI’s table", "key": "uc_lists.unread_updater_share_mouse"},
     "careful": {"words": "the release’s own file", "key": "uc_lists.unread_release_file_share_mouse"},
     "call": {"words": "", "key": "uc_lists.unread_idtrack_share_mouse"}, "made": "self"},
)
"""Further rows of Extended Data Table 2, each under the task it names (`under`, a task of `design.TASKS`): a second
outcome of that task, counted on the same n, or the same outcome counted on another set, which its unit names, with
its three routes as `design.TASK_ROUTES` writes them. Figure 8a draws the tasks of `design.TASK_ROUTES` alone."""

NO_ROUTE = {"know which release a deposit used": "survey.stated_share"}
"""A task without a usual route (its usual route `NO_MARK`) and the stated key of the share its cell prints after
the words, in place of a route's number: the share of what a usual route would start from (the second task: the
series that state a release by the census's fixed patterns, which the design's words give as under a tenth). Figure
8a draws no mark for it."""


def _further(rows=FURTHER) -> tuple[tuple[str, Task], ...]:
    """(the task it stands under, the further row read as a task without a group, a label or a noun)."""
    return tuple((row["under"], Task("", "", row["unit"], row["n"], *(Way(**row[w]) for w in ("usual", "careful",
                                                                                              "call")),
                                     "", "", row.get("made", ""))) for row in rows)


_BRACED = re.compile(r"\{(?:(val[a-z]*|aft[a-z]*):)?([a-z0-9_.]+)\}")


def _refs(task: Task) -> list[tuple[str, str]]:
    """(kind, name) of every number the task names: ("key", key) or ("after", row); the share printed where it has
    no usual route (`NO_ROUTE`) too."""
    out = [("key", NO_ROUTE[task.task])] if task.task in NO_ROUTE else []
    texts = [task.n] + [w.words for w in (task.usual, task.careful, task.call)]
    for text in texts:
        for prefix, name in _BRACED.findall(text):
            out.append(("after" if prefix.startswith("aft") else "key", name))
    for way in (task.usual, task.careful, task.call):
        for part in way.counted.split(" of ") if way.counted else []:
            out.append(("after", part[len(AFTER):]) if part.startswith(AFTER) else ("key", part))
    return out


def problems(keys=None, rows=None, groups=design.TASKS, routes=design.TASK_ROUTES) -> list[str]:
    """Where `design.TASK_ROUTES` and `design.TASKS` disagree (not the same tasks in the same order), and the numbers
    the tasks name that are not declared (`keys`: the stated keys, default `numbers.declarations`; `rows`: the
    names of the table of analyses made after the opening, default its declaration)."""
    if keys is None:
        from idtrack_reproducibility.paper import numbers

        keys = {s.key for s in numbers.declarations()}
    if rows is None:
        from idtrack_reproducibility.paper import after

        rows = set(after.declared_names())
    out = []
    if [t for _, t in groups] != [r["task"] for r in routes]:
        out.append("design.TASK_ROUTES: not the tasks of design.TASKS in their order")
    for task in _read(groups, routes):
        if task.made not in design.CALLS:
            out.append(f"design.TASK_ROUTES, {task.task}: how IDTrack was called is not one of design.CALLS")
        for kind, name in _refs(task):
            if kind == "key" and name not in keys:
                out.append(f"design.TASK_ROUTES, {task.task}: {name} is not a stated key")
            elif kind == "after" and name not in rows:
                out.append(f"design.TASK_ROUTES, {task.task}: {name} is not a row of the analyses after the opening")
        for way in (task.usual, task.careful, task.call):
            if way.key == MARK_ONLY and " of " not in way.place:
                out.append(f"design.TASK_ROUTES, {task.task}: a mark only is placed from no k of n")
        if task.task in NO_ROUTE and task.usual.key != NO_MARK:
            out.append(f"tasks.NO_ROUTE, {task.task}: the task has a usual route")
    for task in sorted(set(NO_ROUTE) - {t for _, t in groups}):
        out.append(f"tasks.NO_ROUTE, {task}: not a task of design.TASKS")
    for under, row in _further():  # the further rows of Extended Data Table 2
        if under not in [t for _, t in groups]:
            out.append(f"tasks.FURTHER, {under}: not a task of design.TASKS")
        if row.made not in design.CALLS:
            out.append(f"tasks.FURTHER, {under}: how IDTrack was called is not one of design.CALLS")
        for kind, name in _refs(row):
            if kind == "key" and name not in keys:
                out.append(f"tasks.FURTHER, {under}: {name} is not a stated key")
            elif kind == "after" and name not in rows:
                out.append(f"tasks.FURTHER, {under}: {name} is not a row of the analyses after the opening")
    return out


# ---- the share a route misses (Figure 8a) --------------------------------------------------------------------------


def _count(src, ref: str) -> float | None:
    """A count named by `ref`: a stated key's number (a held share's n), or `aftn:<row>`, the n of a row of the
    table of analyses made after the opening."""
    if ref.startswith(AFTER):
        return src.after(ref[len(AFTER):]).n
    value = src.values.values.get(ref)
    if value is None:
        return None
    if isinstance(value.raw, (list, tuple)):
        return float(value.raw[5]) if len(value.raw) == 8 and value.raw[5] else None
    return float(value.raw)


def _reached(src, key: str) -> tuple[float, float | None] | None:
    """(k, n) of a key: a held share's counts of the held-out half where it holds them, else its estimate as a share
    of one; a count is returned as (count, None), its n given by the task."""
    value = src.values.values.get(key)
    if value is None:
        return None
    raw, kind = value.raw, value.format.kind
    if kind == "held":
        if len(raw) == 8 and raw[5]:
            return float(raw[4]), float(raw[5])
        return float(raw[0]), 1.0
    if kind == "interval":
        return float(raw[0]), 1.0
    if kind == "percent":
        return float(raw), 1.0
    return float(raw), None


def missed(src, task: Task, way: Way) -> float | None:
    """The share of the task's unit that a route misses (does not read right, loses, or leaves outside), from the
    parts of its key (`src`: a figure's `panels.Sources`): k of n where the key holds them, else its count over the
    task's n; None where the route has no mark or its key is not registered."""
    key = way.counted
    if not key:
        return None
    if " of " in key:
        k_ref, n_ref = key.split(" of ")
        k, n = _count(src, k_ref), _count(src, n_ref)
        if k is None or not n:
            return None
        return 1.0 - k / n
    got = _reached(src, key)
    if got is None:
        return None
    k, n = got
    if n is None:
        n = _count(src, task.n.strip("{}").split(":")[-1])
        if not n:
            return None
    share = k / n
    return share if way.lost else 1.0 - share


# ---- Extended Data Table 2 -----------------------------------------------------------------------------------------

OWN_N = r"\textsuperscript{*}"
"""The mark of a route counted on its own n, another population than the task's n (the table's legend says so)."""


def latex_words(words: str) -> str:
    """Words with keys in braces as the manuscript prints them: the design's phrases in the paper's vocabulary
    (`words.printed`), `{key}` as `\\val{key}`, `{valc:key}` as `\\valc{key}`, `{aftn:row}` as `\\aftn{row}` and
    so on; the rest escaped for LaTeX, a typographic apostrophe as a plain one."""
    words = printed(words)
    out, at = [], 0
    for m in _BRACED.finditer(words):
        out.append(latex_text(words[at:m.start()].replace("’", "'")))
        out.append("\\" + (m.group(1) or "val") + "{" + m.group(2) + "}")
        at = m.end()
    out.append(latex_text(words[at:].replace("’", "'")))
    return "".join(out)


def _number(ref: str) -> str:
    return "\\aftn{" + ref[len(AFTER):] + "}" if ref.startswith(AFTER) else "\\val{" + ref + "}"


def route_cell(way: Way, share: str = "") -> str:
    """A route's cell: its words, then its number (the key, or k of n; not again where the words print it; a share
    marked `counts` as its count, k of n), marked where it is counted on its own n; "--" where the task has no such
    route. A route with no mark prints its words alone, or, given `share` (`NO_ROUTE`), its words and that key's
    number."""
    words = latex_words(way.words)
    key = way.counted
    if not key:
        return f"{words}: {_number(share)}" if share else words or "--"
    marks = OWN_N if way.own_n else ""
    if any(name == key for _, name in _BRACED.findall(way.words)):  # the words print the number already
        return words + marks
    if way.counts:
        number = f"\\valk{{{key}}} of \\valn{{{key}}}"
    else:
        number = " of ".join(_number(part) for part in key.split(" of "))
    if way.lost:
        number += " lost"
    return (f"{words}: " if words else "") + number + marks


def made_cell(made: str, recorded: bool = False) -> str:
    """How IDTrack was called, in the table's short words (`design.CALLS`; ", without inferred links" added where
    inferred links were off)."""
    words = design.CALLS[made][0] + (", without inferred links" if recorded else "")
    return latex_text(printed(words))


def records(tasks: tuple[Task, ...] = TASKS) -> list[dict[str, str]]:
    """The table's records, one per task, each cell already LaTeX: the task (the first of its group led by the
    group's name), its unit, its n, the usual and the careful route, how IDTrack was called and what it gave; the
    design's words in the paper's vocabulary (`words.printed`)."""
    out, group = [], None
    for task in tasks:
        lead = f"\\emph{{{latex_text(printed(task.group))}}}\\newline " if task.group != group else ""
        group = task.group
        out.append({"task": lead + latex_text(printed(task.task)), "unit": latex_words(task.unit),
                    "n": latex_words(task.n), "usual": route_cell(task.usual, NO_ROUTE.get(task.task, "")),
                    "careful": route_cell(task.careful),
                    "made": made_cell(task.made), "call": route_cell(task.call)})
    return out


def further_records() -> list[tuple[str, dict[str, str]]]:
    """The further rows of the table (`FURTHER`), each with the task it stands under: a record as `records` writes
    one, its task's cell empty (the row continues the task above it)."""
    return [(under, {"task": "", "unit": latex_words(row.unit), "n": latex_words(row.n),
                     "usual": route_cell(row.usual), "careful": route_cell(row.careful),
                     "made": made_cell(row.made), "call": route_cell(row.call)}) for under, row in _further()]


def table() -> Table:
    """Extended Data Table 2: its columns (each cell the record's LaTeX) and its source, the constant of the design
    (`design.TASK_ROUTES`)."""
    def given(name: str):
        return lambda r: r[name]

    columns = tuple(Column(name, given(name)) for name in ("task", "unit", "n", "usual", "careful", "made", "call"))
    return Table("tasks", columns, Source(FILE, ["TASK_ROUTES"]))


def written(repository: Path) -> tuple[Table, list[dict[str, str]]]:
    """The table with its records, for `idtrack-repro paper values`: the tasks in their order, each followed by its
    further rows."""
    further = further_records()
    rows = []
    for task, record in zip(TASKS, records()):
        rows.append(record)
        rows.extend(row for under, row in further if under == task.task)
    return table(), rows
