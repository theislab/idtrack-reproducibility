"""The table of analyses made after the opening of the held-out half (docs/paper.md, "The table of analyses made
after the opening").

Each part of the table is one module with one public function, `rows()`, which reads the stored records of its
experiments from the data root of the configuration and returns its rows (`base.Row`). This module holds the parts
(`PARTS`), the declaration of the rows each part must yield (`DECLARED`, by the row of the paper's note), and what
`idtrack-repro paper after` and `paper check` do with them: the rule a table must meet (`problems`), its text
(`text`, one line per row, sorted by part, row and name, the same rows giving the same bytes), its reading back
(`parse`), the JSON the manuscript reads (`as_json`), and the check of the stored table (`check_stored`). No number of
the table is a stated number: no name is a key of the list (`results/paper/stated.tsv`), and the table never writes
`generated/values.json`.
"""

from __future__ import annotations

import dataclasses
import importlib
import json
import re
from pathlib import Path

from idtrack_reproducibility.paper.after.base import Row

FILE = "results/paper/after_opening.tsv"
"""The stored table, in this repository."""
JSON = "after_opening.json"
"""The file the manuscript reads, in its `generated/` folder."""
COLUMNS = tuple(f.name for f in dataclasses.fields(Row))
"""The table's columns: the fields of a row, in their order."""
PARTS = {"5.1": "part1_survey", "5.2": "part2_recount_knowledge", "5.3": "part3_tools",
         "5.4": "part4_authority_connected"}
"""Each part of the table by the module that computes it."""
HALVES = ("sealed", "open", "both")
UNITS = ("count", "percent", "points", "releases", "months", "share", "text")
NAME = re.compile(r"^after(\.[a-z0-9_]+){2,}$")
"""A row's name: `after.`, its experiment and what it is, in lower case, digits, dots and underscores."""
NUMBER = re.compile(r"^-?(\d+|\d+\.\d*(e[-+]?\d+)?|\d+e[-+]?\d+|inf)$")
"""A number as the table writes it (`common.text`): an integer, or a decimal in Python's shortest form."""

DECLARED: dict[str, dict[str, tuple[str, ...]]] = {
    "5.1": {
        "1.1": ("after.survey.instance_unmet_placeholders",),
        "1.2": ("after.survey.lists_held_by_overlap",),
        "1.3": ("after.survey.series_contradicted", "after.survey.series_contradicted_by_every_list",
                "after.survey.series_with_a_list_holding_none"),
    },
    "5.2": {
        "2.1": tuple(f"after.recount.pilot_misplaced.{r}.{c}" for r in ("idtrack", "record") for c in
                     ("right", "tie_with_gene", "tie_without_gene", "another_gene", "nothing"))
        + ("after.recount.pilot_kept_id.genes", "after.recount.pilot_kept_id.genes_both_halves")
        + tuple(f"after.recount.pilot_kept_id.{r}.{c}" for r in ("idtrack", "record", "symbol") for c in
                ("right", "tie_with_gene", "tie_without_gene", "another_gene", "nothing"))
        + ("after.recount.libraries_kept_id.genes",)
        + tuple(f"after.recount.libraries_kept_id.{r}.{c}" for r in ("idtrack", "record") for c in
                ("right", "tie_with_gene", "tie_without_gene", "another_gene", "nothing"))
        + ("after.recount.libraries_kept_id_every_gene.idtrack_ties",
           "after.recount.libraries_kept_id_every_gene.idtrack_ties_with_gene")
        + tuple(f"after.recount.{s}_kept_id_every_gene.{r}_molecules_another_gene" for s in ("libraries", "pilot")
                for r in ("record", "idtrack")),
        "2.2": ("after.knowledge.approved_another_gene.idtrack", "after.knowledge.approved_another_gene.updater")
        + tuple(f"after.knowledge.approved_another_gene.idtrack.{p}" for p in (
            "same_name", "same_name.committee_id_attached_to_both", "same_name.overlapping",
            "same_name.pseudogene_and_lncrna", "same_name.pseudogene_and_lncrna.committee_pseudogene",
            "same_name.idtrack_higher_numbered", "same_name.judged_by_pilot",
            "same_name.judged_by_pilot.idtrack_molecules_gene", "rest.committee_on_patch", "rest.several_genes",
            "rest.others", "rest.others.present_column_equals_idtrack")),
    },
    "5.3": {
        "3.1": tuple(f"after.tools.successor.{r}_right" for r in ("idtrack", "followed", "once", "walk"))
        + ("after.tools.successor.idtrack_minus_followed",),
        "3.2": tuple(f"after.tools.no_successor.{r}_nothing" for r in ("walk", "followed", "once", "idtrack"))
        + ("after.tools.no_successor.idtrack_names_gene",)
        + tuple(f"after.tools.no_successor.idtrack_names_gene.{p}" for p in (
            "transcript_tier", "transcript_tier.equal_to_walk", "gene_tier", "id_not_in_annotation", "undetermined",
            "another_gene")),
        "3.3": ("after.tools.decided.idtrack_right", "after.tools.decided.followed_right"),
        "3.4": ("after.tools.default.right", "after.tools.default.another_gene", "after.tools.default.beyond_record",
                "after.tools.default.beyond_recorded_links")
        + tuple(f"after.tools.default.beyond_record.{c}" for c in (
            "transcript_record", "same_coordinates", "shared_identifier", "tie", "other")),
        "3.5": tuple(f"after.tools.weighted.{r}_right" for r in ("followed", "idtrack", "once"))
        + ("after.tools.weighted.idtrack_minus_followed",),
    },
    "5.4": {
        "4.1": tuple(f"after.connected.ncbi.{r}" for r in (
            "history_first_right", "history_first_another_gene", "history_then_idtrack_right",
            "history_then_idtrack_another_gene", "idtrack_another_gene", "idtrack_minus_history_first",
            "history_then_idtrack_minus_history_first")),
        "4.2": tuple(f"after.connected.uniprot_unreviewed.{r}" for r in (
            "history_first_right", "history_first_another_gene", "history_then_idtrack_right",
            "history_then_idtrack_another_gene", "idtrack_another_gene", "idtrack_minus_history_first",
            "history_then_idtrack_minus_history_first")),
        "4.3": ("after.connected.ncbi.withdrawn", "after.connected.ncbi.withdrawn_answered",
                "after.connected.uniprot_unreviewed.deleted", "after.connected.uniprot_unreviewed.deleted_answered"),
        "4.4": tuple(f"after.authority_record.committee_margin.{p}" for p in ("ties", "no_answer",
                                                                                "another_gene_net")),
        "4.5": ("after.authority_record.one_database.loc_form",)
        + tuple(f"after.authority_record.one_database.loc.{r}_right" for r in ("ncbi_files", "pairing_file",
                                                                                 "idtrack")),
        "4.6": tuple(f"after.authority_record.changed.{r}_right" for r in (
            "exact", "release_walk", "ncbi_table", "committee", "idtrack", "files", "files_then_idtrack"))
        + ("after.authority_record.changed.files_then_idtrack_minus_files",),
    },
}
"""Every row the table holds, by part and by the row of the paper's note: the names each must yield."""


def declared_names(declared: dict | None = None) -> dict[str, tuple[str, str]]:
    """{name: (part, row)} of a declaration (default `DECLARED`)."""
    declared = DECLARED if declared is None else declared
    return {name: (part, r) for part, rows_ in declared.items() for r, names in rows_.items() for name in names}


def rows(parts: dict | None = None) -> list[Row]:
    """The rows of every part (default `PARTS`), each part's `rows()` read from the data root of the
    configuration."""
    out = []
    for module in (PARTS if parts is None else parts).values():
        out.extend(importlib.import_module(f"{__name__}.{module}").rows())
    return out


def _order(r: Row) -> tuple:
    def numbers(x):
        return tuple(int(p) if p.isdigit() else -1 for p in x.split("."))

    return numbers(r.part), numbers(r.row), r.name


def problems(rows_: list[Row], stated_keys=frozenset(), declared: dict | None = None) -> list[str]:
    """What the rule of the table refuses in its rows: a name not well formed, twice, a key of the list of stated
    numbers or not declared; a declared name missing; a part or row other than its declaration's; a half, unit or
    interval not of the table's; a number that is not one; a row without its definition, experiment or source."""
    out = []
    want = declared_names(declared)
    seen = set()
    for r in rows_:
        if not all(isinstance(getattr(r, c), str) for c in COLUMNS):
            out.append(f"{r.name}: a field that is not text")
            continue
        if not NAME.match(r.name):
            out.append(f"{r.name}: not a name of the table (after.<experiment>.<what>, lower case, dots and "
                       "underscores)")
        if r.name in seen:
            out.append(f"{r.name}: twice in the table")
        seen.add(r.name)
        if r.name in stated_keys:
            out.append(f"{r.name}: a key of the list of stated numbers")
        if r.name not in want:
            out.append(f"{r.name}: not declared")
        elif want[r.name] != (r.part, r.row):
            out.append(f"{r.name}: declared in part {want[r.name][0]}, row {want[r.name][1]}, not {r.part}, "
                       f"{r.row}")
        if r.half not in HALVES:
            out.append(f"{r.name}: half {r.half!r} is none of {', '.join(HALVES)}")
        if r.unit not in UNITS:
            out.append(f"{r.name}: unit {r.unit!r} is none of {', '.join(UNITS)}")
        if r.interval not in ("", "wilson") and not r.interval.startswith("bootstrap over "):
            out.append(f"{r.name}: interval {r.interval!r} is not wilson, a bootstrap over its units or none")
        if bool(r.low) != bool(r.high) or bool(r.low) != bool(r.interval):
            out.append(f"{r.name}: an interval needs its two ends and its kind")
        cells = ("k", "n", "low", "high") + (("value",) if r.unit != "text" else ())
        for c in cells:
            if getattr(r, c) and not NUMBER.match(getattr(r, c)):
                out.append(f"{r.name}: {c} {getattr(r, c)!r} is not a number")
        if r.unit != "text" and not r.value:
            out.append(f"{r.name}: no value")
        for c in ("experiment", "definition", "source"):
            if not getattr(r, c).strip():
                out.append(f"{r.name}: no {c}")
        if any("\t" in getattr(r, c) or "\n" in getattr(r, c) for c in COLUMNS):
            out.append(f"{r.name}: a tab or a line break in a field")
    out += [f"{name}: declared in part {p}, row {r}, and not in the table" for name, (p, r) in sorted(want.items())
            if name not in seen]
    return out


def text(rows_: list[Row]) -> str:
    """The table's text: its columns, then one line per row sorted by part, row and name."""
    lines = ["\t".join(COLUMNS)] + ["\t".join(getattr(r, c) for c in COLUMNS) for r in sorted(rows_, key=_order)]
    return "\n".join(lines) + "\n"


def parse(content: str) -> list[Row]:
    """The rows of a table's text (`text`); a head other than the columns, or a line of another length, is an
    error."""
    head, *body = content.rstrip("\n").split("\n")
    if tuple(head.split("\t")) != COLUMNS:
        raise ValueError("the head is not the table's columns")
    out = []
    for line in body:
        cells = line.split("\t")
        if len(cells) != len(COLUMNS):
            raise ValueError(f"a line of {len(cells)} cells, not {len(COLUMNS)}: {line[:60]}")
        out.append(Row(*cells))
    return out


def _number(cell: str):
    if cell == "":
        return None
    return int(cell) if re.fullmatch(r"-?\d+", cell) else float(cell)


def as_json(rows_: list[Row]) -> dict:
    """{name: {value, k, n, low, high, unit}} of the rows, numbers as numbers and an empty cell as null."""
    return {r.name: {"value": r.value if r.unit == "text" else _number(r.value), "k": _number(r.k),
                     "n": _number(r.n), "low": _number(r.low), "high": _number(r.high), "unit": r.unit}
            for r in sorted(rows_, key=_order)}


def json_text(rows_: list[Row]) -> str:
    return json.dumps(as_json(rows_), indent=1, sort_keys=False) + "\n"


def write(rows_: list[Row], repository: Path) -> Path:
    """The stored table (`FILE`)."""
    path = Path(repository) / FILE
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text(rows_), encoding="utf-8")
    return path


def write_json(rows_: list[Row], manuscript: Path) -> Path:
    """`<manuscript>/generated/after_opening.json` (`JSON`)."""
    path = Path(manuscript) / "generated" / JSON
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json_text(rows_), encoding="utf-8")
    return path


def stated_keys(repository: Path) -> frozenset:
    """The keys of the stored list of stated numbers (none where the list is not stored)."""
    import csv

    from idtrack_reproducibility.paper.stated import LIST

    path = Path(repository) / LIST
    if not path.exists():
        return frozenset()
    with open(path, encoding="utf-8", newline="") as fh:
        return frozenset(r["key"] for r in csv.DictReader(fh, delimiter="\t"))


def check_stored(repository: Path, declared: dict | None = None) -> list[str]:
    """The stored table against the rule (`problems`, with the list's keys) and against its own text: a table edited
    by hand (rows out of order, a cell written otherwise than `text` writes it) is named."""
    path = Path(repository) / FILE
    if not path.exists():
        return [f"{FILE}: not written (`idtrack-repro paper after`)"]
    content = path.read_text(encoding="utf-8")
    try:
        stored = parse(content)
    except ValueError as e:
        return [f"{FILE}: {e}"]
    out = [f"{FILE}: {p}" for p in problems(stored, stated_keys(repository), declared)]
    if text(stored) != content:
        out.append(f"{FILE}: not the text `idtrack-repro paper after` writes from its rows (edited by hand)")
    return out


def compare(rows_: list[Row], repository: Path) -> list[str]:
    """Each row computed again whose cells differ from the stored table's, and each row only one of them holds."""
    path = Path(repository) / FILE
    if not path.exists():
        return [f"{FILE}: not written (`idtrack-repro paper after`)"]
    stored = {r.name: r for r in parse(path.read_text(encoding="utf-8"))}
    now = {r.name: r for r in rows_}
    out = []
    for name in sorted(set(stored) | set(now)):
        a, b = stored.get(name), now.get(name)
        if a is None or b is None:
            out.append(f"{name}: {'computed, not stored' if a is None else 'stored, not computed'}")
            continue
        changed = [c for c in COLUMNS if getattr(a, c) != getattr(b, c)]
        if changed:
            out.append(f"{name}: computed otherwise than stored ({', '.join(changed)})")
    return out


def check_json(path: Path, repository: Path) -> list[str]:
    """A written `after_opening.json` against the stored table."""
    stored = Path(repository) / FILE
    if not stored.exists():
        return [f"{path}: written, but the table {FILE} is not stored"]
    want = json_text(parse(stored.read_text(encoding="utf-8")))
    return [] if Path(path).read_text(encoding="utf-8") == want else [
        f"{path}: not what `idtrack-repro paper after --to` writes from {FILE}"]
