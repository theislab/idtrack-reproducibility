"""Where the paper reads an experiment's tables (docs/paper.md, "Sources").

A figure, a number or a table of the paper names an experiment's table by the path it has once it is published,
`results/experiments/<experiment>/<path>` (`idtrack-repro experiments publish` copies each experiment's headline
tables there, docs/reproduce.md). While that file is not yet in the repository, `locate` finds its source in the data
root, `<data>/experiments/<experiment>/<path>`, and only there: the path must be one the experiment declares in its
`PUBLISH` or its `COSTS` (the files of the costs it measures, published beside the headline tables;
`experiments/<experiment>/steps.py`) or one of `UNDECLARED` below. Publication therefore changes no code
of the paper: the same path is read from the repository from then on.

`{label}` in a path stands for the label of the one version of IDTrack the paper states (`LABEL`): the label its
complete run gave its tables. A value named by the label inside a table (a route named `idtrack_<label>`) takes the
same label. A published table that another version of IDTrack made (its row of `results/experiments/provenance.tsv`
names another label in its column `idtrack`) is not the paper's: it is read as not published, from the data root.

A table that is neither published nor in the data root is awaited (`Awaited`): a figure draws the panel's frame with
the note "awaiting: <what>", and a number of it is not registered. So is a table that does not yet hold a column its
reader selects rows by or reads (a table written before the column was, such as a summary written before its halves,
or a table published before a column was named anew).

A file an experiment declares sealed (`SEALED`: IDTrack's outcomes on the units held out) is named by the path it has
once the fold is opened, `results/experiments/sealed/<experiment>/<path>` (`SEALED_PREFIX`; `idtrack-repro experiments
publish --sealed`). It is read from the repository alone, never from the data root: before the opening it is awaited,
and the figure draws the published half without it. Figure 3 reads such a pair, the record's safety of joins:
`record/homo_sapiens/facts_<label>_joins_safety.tsv`, published, and its twin `facts_<label>_joins_safety_sealed.tsv`
with one call on the held-out half, sealed. The opening publishes the sealed half's tables alone; its records
(an experiment's `SEALED_RECORDS`, line by line) are kept in the data root, and nothing of the paper reads one
(`stated.problems` refuses a number that does).
"""
from __future__ import annotations

import csv
import functools
import gzip
import importlib
import json
import re
from pathlib import Path
from typing import Any

__all__ = ["Awaited", "LABEL", "PREFIX", "SEALED_PREFIX", "UNDECLARED", "declared", "jsonl", "locate", "made_by",
           "read_json", "table"]

PREFIX = "results/experiments/"
"""Where published tables lie in the repository."""

SEALED_PREFIX = PREFIX + "sealed/"
"""Where the files an experiment declares sealed lie in the repository once the fold is opened."""

LABEL = "0.2.0"
"""The label of the one version of IDTrack the paper states: the version its complete run installed, which labels the
run's tables (`experiments.spine.label`)."""

UNDECLARED = {
    "survey/records/pilot_sample.jsonl": "each sampled series with its date of deposit",
    "survey/records/stated.jsonl": "each sampled series with what its deposit states of its release",
}
"""Tables the figures read that their experiment does not declare in `PUBLISH` yet (a pattern under the experiments'
folder: why the figure needs it). Each is to join its experiment's `PUBLISH`, or to be replaced by the headline table
that holds the same rows; until then it is read from the data root alone."""


class Awaited(LookupError):
    """A table that is neither published nor in the data root: `what` says what is awaited."""

    def __init__(self, what: str) -> None:
        super().__init__(what)
        self.what = what


@functools.cache
def _provenance(path: Path, stamp: int) -> dict[str, str]:
    with open(path, encoding="utf-8", newline="") as fh:
        return {r["file"]: r.get("idtrack") or "" for r in csv.DictReader(fh, delimiter="\t")}


def made_by(file: str, repository: str | Path) -> str:
    """The label of the IDTrack that made the published file `file` (relative to the repository), as its row of
    `provenance.tsv` names it: empty where its unit asks no answer of IDTrack or the file has no row."""
    p = Path(repository) / PREFIX / "provenance.tsv"
    if not p.is_file():
        return ""
    return _provenance(p, p.stat().st_mtime_ns).get(file, "")


def _ours(file: str, repository: str | Path) -> bool:
    """Whether the repository's file `file` is published and made by no other version of IDTrack than `LABEL`."""
    return (Path(repository) / file).is_file() and made_by(file, repository) in ("", LABEL)


def _split(path: str) -> tuple[str, str]:
    if not path.startswith(PREFIX):
        raise ValueError(f"{path!r} is not a published path ({PREFIX}<experiment>/<path>)")
    experiment, _, rel = path[len(PREFIX):].partition("/")
    if not experiment or not rel:
        raise ValueError(f"{path!r} names no table of an experiment")
    return experiment, rel.replace("{label}", LABEL)


@functools.cache
def _published(experiment: str) -> tuple[str, ...]:
    try:
        steps = importlib.import_module(f"idtrack_reproducibility.experiments.{experiment}.steps")
    except ModuleNotFoundError:
        return ()
    return tuple(getattr(steps, "PUBLISH", ())) + tuple(getattr(steps, "COSTS", ()))


def _pattern(declared_path: str) -> re.Pattern[str]:
    parts = re.split(r"(\{[a-z_:]+\}|\*)", declared_path)
    return re.compile("".join("[^/]+" if p.startswith("{") or p == "*" else re.escape(p) for p in parts))


def declared(experiment: str, rel: str) -> str | None:
    """How the experiment's table `rel` may be read before it is published: "publish" where the experiment declares
    it in `PUBLISH` or `COSTS`, "undeclared" where `UNDECLARED` holds it, else None."""
    if any(_pattern(p).fullmatch(rel) for p in _published(experiment)):
        return "publish"
    if any(_pattern(p).fullmatch(f"{experiment}/{rel}") for p in UNDECLARED):
        return "undeclared"
    return None


def locate(path: str, repository: str | Path, data: str | Path | None = None) -> tuple[str, str]:
    """The root ("repository" or "data") and the file, relative to it, of the published path `path`: the repository's
    own file where it is published by the version of IDTrack the paper states (`LABEL`), else its source in the data
    root. Raises `Awaited` where neither holds it. A sealed file (`SEALED_PREFIX`) is the repository's own file once
    the fold is opened, else awaited."""
    if path.startswith(SEALED_PREFIX):
        experiment, _, rel = path[len(SEALED_PREFIX):].partition("/")
        if not experiment or not rel:
            raise ValueError(f"{path!r} names no sealed file of an experiment")
        rel = rel.replace("{label}", LABEL)
        if _ours(f"{SEALED_PREFIX}{experiment}/{rel}", repository):
            return "repository", f"{SEALED_PREFIX}{experiment}/{rel}"
        raise Awaited(f"the sealed half: {experiment}/{rel}")
    experiment, rel = _split(path)
    if _ours(f"{PREFIX}{experiment}/{rel}", repository):
        return "repository", f"{PREFIX}{experiment}/{rel}"
    how = declared(experiment, rel)
    if how is None and _published(experiment):
        raise ValueError(f"{path!r}: {experiment} does not declare {rel} in its PUBLISH or COSTS, and "
                         "sources.UNDECLARED does not hold it")
    if data is not None and how is not None and (Path(data) / "experiments" / experiment / rel).is_file():
        return "data", f"experiments/{experiment}/{rel}"
    raise Awaited(f"{experiment}: {rel}")


def _full(path: str, repository: str | Path, data: str | Path | None) -> Path:
    root, file = locate(path, repository, data)
    return (Path(repository) if root == "repository" else Path(data)) / file  # type: ignore[arg-type]


def _open(full: Path):
    return gzip.open(full, "rt", encoding="utf-8", newline="") if full.suffix == ".gz" else \
        open(full, encoding="utf-8", newline="")


def table(path: str, repository: str | Path, data: str | Path | None = None, *, reads: tuple[str, ...] = (),
          **where: Any) -> list[dict[str, str]]:
    """The rows of the published table `path` (tab-separated) whose columns equal the values of `where` (compared as
    text; a tuple or a list of values: any of them). Raises `Awaited` where the table does not hold a column of
    `where`, or a column the reader reads (`reads`), yet."""
    with _open(_full(path, repository, data)) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    for column in reads:
        if rows and column not in rows[0]:
            raise Awaited(f"{path}: its column {column!r}")
    for column, value in where.items():
        if rows and column not in rows[0]:
            raise Awaited(f"{path}: its column {column!r}")
        wanted = {str(v) for v in value} if isinstance(value, (tuple, list, set)) else {str(value)}
        rows = [r for r in rows if r[column] in wanted]
    return rows


def read_json(path: str, repository: str | Path, data: str | Path | None = None, *keys: Any) -> Any:
    """The published JSON file `path`, or the node at `keys` in it."""
    with _open(_full(path, repository, data)) as fh:
        node = json.load(fh)
    for key in keys:
        node = node[key]
    return node


def jsonl(path: str, repository: str | Path, data: str | Path | None = None) -> list[dict[str, Any]]:
    """The records of the published file `path` (one JSON object a line)."""
    with _open(_full(path, repository, data)) as fh:
        return [json.loads(line) for line in fh if line.strip()]
