"""Every number the paper states, declared with the half of the fold it reads (docs/fold.md, "Which half each stated
number reads"; docs/paper.md, "The list of stated numbers").

A stated number is declared once (`Stated`), before any outcome of IDTrack on a held-out unit is read: its key, the
file and the rows it is read from, its format, and how it reads the fold:

- `half`: `sealed`, `open`, `both`, or `none` where the number reads no fold (a constant of the design, a file of an
  experiment without a fold);
- `kind`: what the number is (`KINDS`): an accuracy of IDTrack, a route compared with it, a number with no answer of
  IDTrack, IDTrack as the instrument, a case, a rule adopted by a contest, an experiment with no sealed counterpart, a
  number of the organisms on which nothing was developed, a constant of the design; each kind names the halves it may
  read and the point of the rule that allows them (`Kind.clause`, the numbering of docs/fold.md);
- `unit`: the unit of its experiment's fold (`UNITS`), derived from the experiment of its file, never typed per key;
- `paired`: the keys stated in the same sentence, panel or row whose difference with it is drawn on the same units;
- `judged`: the column that gives the judged units of the fold where a rate is stated;
- `waits`: where a step still has to write the number's file, column or rows, what it is to write (words); empty for
  every other number.

One rule decides what a declaration may say (`problems`), and `idtrack-repro paper check` applies it to every key: a
number whose file is written by a step that reads IDTrack's answers (`spine.reads_package`) is an accuracy of IDTrack
and reads the sealed half from the file its experiment declares sealed, unless its kind is one that the rule allows on
another half; its filter selects the half it declares; a rate of the sealed half names its judged units and is printed
by the small rule (`values.held`). Nothing is decided per key that this rule decides. A number that waits on a step
(`waits`) is declared on the names that step is to write; the rule does not refuse it for a file no step declares yet,
and once a sealed half is opened nothing may wait (`numbers.unregistered`).

The list (`write_list`): one row per key, sorted, with its digest; it is written before the fold is opened and
`paper check` compares the stored list with the declarations (`check_list`).
"""
from __future__ import annotations

import csv
import hashlib
import io
import json
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper.values import KEY, SMALL, Format

__all__ = ["EVERY_UNIT", "FOLD_LOG", "HALVES", "HALF_COLUMNS", "KINDS", "LIST", "LIST_COLUMNS", "SMALL", "UNITS",
           "Kind", "Stated", "check_list", "difference", "digest", "half_column", "half_of", "is_rate", "is_record",
           "list_rows", "listed", "listed_after_opening", "opened", "pair_of", "problems", "selected_half",
           "write_list"]

REPOSITORY = Path(__file__).resolve().parents[3]
"""This repository's checkout (the design's constants are read from its modules)."""
HALVES = ("sealed", "open", "both", "none")
"""The halves a stated number may read: one of the fold's three (`fold.HALVES`), or none."""

HALF_COLUMNS = ("fold", "half", "scope")
"""The columns by which a summary names the half of its rows (`fold.HALVES`)."""

EVERY_UNIT = ("all", "every_unit")
"""The labels by which a summary names every unit, the seen ones included (a scope of its own beside the fold's
halves, for numbers that read no answer of IDTrack): they serve a number declared on both halves whose kind does not
rest on IDTrack."""

LIST = "results/paper/stated.tsv"
"""The list of every stated number, in this repository."""

LIST_COLUMNS = ("key", "file", "filter", "column", "reduce", "half", "kind", "unit", "paired", "judged", "format",
                "clause", "constant", "waits")
"""The columns of the list: what a number reads (its file, the filter of its rows or its JSON path, its column and
reduction), how it reads the fold (half, kind, the unit of its experiment, the keys it is paired with, the column of
its judged units), its format, the point of the rule that allows its half, for a constant of the design the constant
it reads, whole, and what a step is still to write for it (`Stated.waits`)."""


@dataclass(frozen=True)
class Kind:
    """A kind of stated number: the halves it may read, whether it rests on IDTrack's answers (and so reads the file an
    experiment declares sealed), and the point of the rule (docs/fold.md, "Which half each stated number reads") that
    allows it."""

    halves: tuple[str, ...]
    clause: str
    sealed_file: bool = False
    instrument_file: bool = False
    rests_on_idtrack: bool = False
    words: str = ""


KINDS = {
    "accuracy": Kind(("sealed",), "1", sealed_file=True, rests_on_idtrack=True,
                     words="an accuracy of IDTrack, or of a route the authors composed: the sealed half's alone"),
    "comparator": Kind(("sealed",), "3", sealed_file=True, rests_on_idtrack=True,
                       words="a route compared with IDTrack in the same sentence, panel or row: on the same sealed "
                             "units"),
    "alone": Kind(("both",), "3", words="another route stated alone: both halves"),
    "no_idtrack": Kind(("both", "none"), "4", words="a number with no answer of IDTrack: both halves"),
    "instrument": Kind(("both",), "4", instrument_file=True,
                       words="IDTrack as the measuring instrument: both halves, from a file declared an instrument's"),
    "case": Kind(("open",), "5", words="a case: of the open half, a count and never a rate"),
    "contest": Kind(("sealed",), "8", sealed_file=True, rests_on_idtrack=True,
                    words="a rule adopted by a contest, measured once on the sealed half"),
    "no_sealed": Kind(("open",), "7", words="an experiment with no sealed counterpart: the open half"),
    "spent": Kind(("open",), "fold log",
                  words="a number of IDTrack whose held-out units were seen: the open half, with no sealed "
                        "counterpart, a count and never a rate"),
    "organisms": Kind(("sealed", "both"), "the organisms held out", sealed_file=True, rests_on_idtrack=True,
                      words="the organisms on which nothing was developed: every unit is held out"),
    "design": Kind(("none",), "", words="a constant of the design, fixed before the opening"),
    "summary": Kind(("sealed", "none"), "2",
                    words="a count over the list's own numbers once the fold is opened: the halves set side by side "
                          "(`halves`), the scorecard's verdicts (`scorecard`)"),
}
"""Every kind of stated number."""

UNITS = {
    "authority_record": "the committee identifier as the committee writes it (HGNC:<n>, MGI:<n>); a gene of NCBI "
        "without one, NCBIGene:<id>",
    "connected": "the identifier string",
    "contests": "each truth's own unit: the sequence experiment's lineage, the committee identifier, the gene id of "
        "the recount's older release, the gene id of the expression experiment's earlier table",
    "crossmodal": "the identifier string, or the row's key where a row carries several identifiers (each task says "
        "which)",
    "expression_twice": "the gene id (unversioned) of the earlier compendium",
    "integration": "the series accession, as in the census; its twelve datasets are of the open half and it has no "
        "sealed counterpart",
    "joins": "the record experiment's: the smallest gene id of the lineage",
    "knowledge": "the truth's committee identifier (HGNC:<n>), else the entry's second identifier as written",
    "portal": "the smallest gene id of the lineage (the ids joined by any recorded gene event)",
    "practice": "the article, by its PMCID",
    "rebuild": "the smallest gene id of the lineage (the ids joined by gene-level links of the dump it reads)",
    "record": "the smallest gene id of the lineage (the ids joined by gene-level recorded links)",
    "recount": "the gene id (unversioned) of the older release",
    "reliability": "each truth's own unit, as in the contests, applied when the truth is read",
    "sequence": "the smallest gene id of the lineage",
    "survey": "the series accession; for the rows of an instance's two lists, the row's gene id",
    "tools": "for an Ensembl gene id the smallest gene id of its lineage; any other string, the string",
    "uc_gwas": "the paper, by its PubMed id (a unit is also held out when its associations were added after 2020)",
    "uc_lists": "a deposit by its series accession (a content shared by several series is sealed when any of them "
        "is); a vendor's list by the checksum of its whole list; a published table by its file's checksum",
    "uc_lncrna": "the paper, PMID:<n>",
    "uc_models": "the source of the questions: a deposit by its GEO accession or the vendor's dataset name, a model "
        "by its name",
    "vocabularies": "the identifier string; for IDTrack's own dating of a list, the list (list_id)",
}
"""The unit of each experiment's fold, as docs/fold.md's table "The unit of each experiment" states it, word for word
(a test holds the two equal)."""


@dataclass(frozen=True)
class Stated:
    """One number the paper states, declared before it is read.

    `file` is a published path (`results/experiments/<experiment>/<path>`), the path of a sealed file once the fold is
    opened (`results/experiments/sealed/<experiment>/<path>`), another file of this repository, or `design:<name>` for
    a constant of the paper's code. `path` is the selection inside it (`values.Source`): for a table its `where`,
    `column`, `reduce`, `divide_by`; for JSON a list of keys."""

    key: str
    file: str
    path: Any
    fmt: Format
    half: str
    kind: str
    paired: tuple[str, ...] = ()
    judged: str = ""
    note: str = ""
    root: str = "repository"
    waits: str = ""

    @property
    def experiment(self) -> str:
        """The experiment whose file the number reads ('' for a file of no experiment)."""
        if self.file.startswith(sources.SEALED_PREFIX):
            return self.file[len(sources.SEALED_PREFIX):].partition("/")[0]
        if self.file.startswith(sources.PREFIX):
            return self.file[len(sources.PREFIX):].partition("/")[0]
        return ""

    @property
    def rel(self) -> str:
        """The file's path inside its experiment's folder."""
        for prefix in (sources.SEALED_PREFIX, sources.PREFIX):
            if self.file.startswith(prefix):
                return self.file[len(prefix):].partition("/")[2]
        return ""

    @property
    def unit(self) -> str:
        return UNITS.get(self.experiment, "") if self.half != "none" else ""

    @property
    def where(self) -> dict[str, Any]:
        return dict(self.path.get("where") or {}) if isinstance(self.path, dict) else {}

    def row(self, repository: Path | None = None) -> dict[str, str]:
        """The stated number's row of the list (`LIST_COLUMNS`); a constant of the design is read from `repository`."""
        p = self.path if isinstance(self.path, dict) else {"keys": self.path}
        filt = {k: v for k, v in p.items() if k not in ("column", "reduce")}
        return {"key": self.key, "file": self.file,
                "filter": json.dumps(filt, sort_keys=True, separators=(",", ":")) if filt else "",
                "column": json.dumps(p.get("column"), separators=(",", ":")) if isinstance(p.get("column"), list)
                else str(p.get("column") or ""),
                "reduce": str(p.get("reduce") or ""), "half": self.half, "kind": self.kind, "unit": self.unit,
                "paired": ",".join(sorted(self.paired)), "judged": self.judged,
                "format": json.dumps(self.fmt.spec(), sort_keys=True, separators=(",", ":")),
                "clause": KINDS[self.kind].clause if self.kind in KINDS else "",
                "constant": self._constant(repository), "waits": self.waits}

    def _constant(self, repository: Path | None) -> str:
        """The constant of the design the number reads, whole ('' where its module does not hold it yet, which
        `problems` refuses)."""
        if self.kind != "design" or repository is None or not self.file.endswith(".py") or not self.path:
            return ""
        from idtrack_reproducibility.paper.values import read_source

        try:
            whole = read_source(Path(repository) / self.file, [self.path[0]])
        except (KeyError, FileNotFoundError):
            return ""
        return json.dumps(whole, sort_keys=True, separators=(",", ":"))


def _declared(experiment: str, name: str) -> tuple[str, ...]:
    import importlib

    try:
        steps = importlib.import_module(f"idtrack_reproducibility.experiments.{experiment}.steps")
    except ModuleNotFoundError:
        return ()
    got = getattr(steps, name, ())
    return tuple(got)


def _matches(declared: tuple[str, ...], rel: str) -> bool:
    return any(sources._pattern(p).fullmatch(rel) for p in declared)


def is_record(experiment: str, rel: str) -> bool:
    """Whether the experiment's sealed file `rel` is a record (`SEALED_RECORDS`): kept in the data root when the fold
    is opened, and read by no number, figure or table of the paper. The version's label is put in both paths first, so
    that a placeholder matches no more than its own part of a name."""
    return any(sources._pattern(p.replace("{label}", sources.LABEL)).fullmatch(rel.replace("{label}", sources.LABEL))
               for p in _declared(experiment, "SEALED_RECORDS"))


def reads_package(experiment: str, rel: str, units: dict | None = None) -> bool | None:
    """Whether the step that writes the experiment's file `rel` reads IDTrack's answers, itself or through a step it
    waits for (`spine.reads_package`); None where no declared step writes it."""
    from idtrack_reproducibility.experiments import spine

    us = units if units is not None else spine.units()
    found = None
    for u in us.values():
        if u.experiment != experiment:
            continue
        for w in u.step.writes:
            if sources._pattern(spine.fill(w, u, symbolic=True)).fullmatch(rel) or \
                    sources._pattern(w).fullmatch(rel):
                if spine.reads_package(u, us):
                    return True
                found = False
    return found


_HALF_LABELS = HALVES[:3] + EVERY_UNIT


def half_of(value: Any) -> str | None:
    """The half a filter's value names: a half label (`open`, `sealed`, `both`, `all`, `every_unit`), or the half that
    begins a qualified one (`sealed_strict`, the stricter row of the sealed half); None for any other value (a column
    such as `scope` that holds `within` or `across`)."""
    if isinstance(value, (list, dict)):
        return json.dumps(value)
    v = str(value)
    if v in _HALF_LABELS:
        return v
    head = v.split("_", 1)[0]
    return head if head in HALVES[:3] else None


def half_column(s: Stated) -> str | None:
    """The column of the filter that names the half (`HALF_COLUMNS`, a value `half_of` reads as a half), or None."""
    cols = [c for c in HALF_COLUMNS if c in s.where and half_of(s.where[c]) is not None]
    return cols[0] if cols else None


def selected_half(s: Stated) -> str | None:
    """The half the number's path selects: the value of its filter's half column (`HALF_COLUMNS`, read by `half_of`),
    or for a JSON path the step that names a half (`open`, `sealed`, `both`, `all`, `every_unit`, or a key ending
    `_<half>` or `:<half>`); None where it selects none."""
    col = half_column(s)
    if col is not None:
        return half_of(s.where[col])
    steps = s.path if isinstance(s.path, list) else (s.path or {}).get("keys") if isinstance(s.path, dict) else None
    if steps and all(isinstance(x, list) for x in steps):  # several paths: the half of the first
        steps = steps[0]
    if isinstance(steps, list):
        for step in steps:
            if isinstance(step, str):
                for h in _HALF_LABELS:
                    if step == h or step.endswith(("_" + h, ":" + h)):
                        return h
    return None


def is_rate(fmt: Format) -> bool:
    """Whether a format prints a rate: a share, a difference of shares in points, an interval or a held number, or a
    share in words (its reciprocal or its complement)."""
    if fmt.kind in ("percent", "interval", "held") or (fmt.kind == "number" and fmt.scale == 100):
        return True
    if fmt.kind == "word":
        return fmt.style in ("reciprocal", "complement")
    return fmt.inner is not None and fmt.inner.kind == "percent"


def pair_of(file: str) -> str:
    """The published path of a file and of its sealed twin, the same for both (`sealed_twin.twin_path`)."""
    if file.startswith(sources.SEALED_PREFIX):
        exp, _, rel = file[len(sources.SEALED_PREFIX):].partition("/")
        for ext in (".tsv.gz", ".parquet", ".tsv", ".jsonl", ".json", ".csv"):
            if rel.endswith("_sealed" + ext):
                return f"{sources.PREFIX}{exp}/{rel[:-len('_sealed' + ext)]}{ext}"
        return f"{sources.PREFIX}{exp}/{rel}"
    return file


def _twin_declared(experiment: str, rel: str) -> bool:
    """Whether the experiment declares the sealed twin of its published file `rel` (`sealed_twin.twin_path`)."""
    from idtrack_reproducibility.experiments.sealed_twin import twin_path

    return bool(rel) and _matches(_declared(experiment, "SEALED"), twin_path(rel))


def problems(declared: list[Stated], units: dict | None = None) -> list[str]:
    """What the rule refuses in the declarations (module docstring): one line per refusal."""
    if units is None:
        from idtrack_reproducibility.experiments import spine

        units = spine.units()
    out = []
    by_key: dict[str, Stated] = {}
    for s in declared:
        if not KEY.match(s.key):
            out.append(f"{s.key}: not a key")
        if s.key in by_key:
            out.append(f"{s.key}: declared twice")
        by_key[s.key] = s
    for s in declared:
        k = KINDS.get(s.kind)
        if k is None:
            out.append(f"{s.key}: no kind {s.kind!r} (one of {', '.join(KINDS)})")
            continue
        if s.half not in HALVES:
            out.append(f"{s.key}: no half {s.half!r}")
            continue
        if s.half not in k.halves:
            out.append(f"{s.key}: a number of the kind {s.kind} reads {' or '.join(k.halves)}, not {s.half}")
        if s.kind == "design" and s.file.endswith(".py") and s.path and not s._constant(REPOSITORY):
            out.append(f"{s.key}: {s.file} holds no constant {s.path[0]!r} assigned a literal")
        exp, rel = s.experiment, s.rel
        sealed_path = s.file.startswith(sources.SEALED_PREFIX)
        if k.sealed_file and not sealed_path and not (s.kind == "comparator" and _twin_declared(exp, rel)):
            out.append(f"{s.key}: a number of the kind {s.kind} reads the file its experiment declares sealed "
                       f"({sources.SEALED_PREFIX}<experiment>/<path>), not {s.file}")
        if sealed_path and not _matches(_declared(exp, "SEALED"), rel) and not s.waits:
            out.append(f"{s.key}: {exp} declares no sealed file {rel}")
        if sealed_path and is_record(exp, rel):
            out.append(f"{s.key}: {rel} is a record of the sealed half (SEALED_RECORDS), kept in the data root: a "
                       "stated number reads a table the opening publishes")
        if sealed_path and not k.sealed_file:
            out.append(f"{s.key}: a number of the kind {s.kind} reads no sealed file")
        if k.instrument_file and not _matches(_declared(exp, "INSTRUMENT"), rel):
            out.append(f"{s.key}: a number of IDTrack as the instrument reads a file its experiment declares an "
                       f"instrument's measure (INSTRUMENT), not {rel or s.file}")
        if exp and not sealed_path and rel:
            reads = reads_package(exp, rel, units)
            if reads is None and not s.waits:
                out.append(f"{s.key}: no step of {exp} declares that it writes {rel}")
            elif reads and s.kind not in ("alone", "no_idtrack", "instrument", "case", "no_sealed", "spent") and not \
                    (s.kind == "comparator" and _twin_declared(exp, rel)):
                out.append(f"{s.key}: {rel} is written by a step that reads IDTrack's answers: an accuracy of "
                           f"IDTrack reads the sealed file, unless its kind allows another half")
            elif reads is False and k.rests_on_idtrack:
                out.append(f"{s.key}: {rel} is written by no step that reads IDTrack's answers, so it holds no "
                           f"number of the kind {s.kind}")
        selected = selected_half(s)
        allowed = {s.half} | (set(EVERY_UNIT) if s.half == "both" and not k.rests_on_idtrack else set())
        if s.half in ("sealed", "open", "both") and exp:
            if selected is None:
                if k.rests_on_idtrack or sealed_path:
                    out.append(f"{s.key}: a number of the kind {s.kind} names its half in its filter "
                               f"({', '.join(HALF_COLUMNS)}, or a step of its JSON path)")
            elif selected not in allowed:
                out.append(f"{s.key}: its filter selects the half {selected!r}, not the half it declares, {s.half}")
        if s.half == "none" and selected is not None:
            out.append(f"{s.key}: it reads no half, but its filter selects {selected!r}")
        rate = is_rate(s.fmt)
        if s.half == "sealed" and rate:
            if not s.judged:
                out.append(f"{s.key}: a rate of the sealed half names the column of its judged units")
            if s.fmt.kind not in ("held", "word"):
                out.append(f"{s.key}: a rate of the sealed half is printed by the small rule (values.held)")
        if s.kind in ("spent", "case", "no_sealed") and rate:
            out.append(f"{s.key}: a number of the kind {s.kind} is a count, never a rate")
        if s.kind == "comparator" and not s.paired:
            out.append(f"{s.key}: a route compared with IDTrack names the keys it is compared with")
        for p in s.paired:
            q = by_key.get(p)
            if q is None:
                out.append(f"{s.key}: paired with {p}, which is not declared")
            elif s.kind in ("accuracy", "comparator") and (q.experiment != s.experiment or q.half != s.half):
                out.append(f"{s.key}: paired with {p}, which reads {q.experiment or q.file} on {q.half}: a comparison "
                           f"is drawn on the same units, of one experiment's fold and one half")
    return out


def list_rows(declared: list[Stated], repository: Path | None = None) -> list[dict[str, str]]:
    """The rows of the list, sorted by key (a constant of the design read from `repository`)."""
    return [s.row(repository) for s in sorted(declared, key=lambda s: s.key)]


def _text(rows: list[dict[str, str]]) -> str:
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=LIST_COLUMNS, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue()


def digest(declared: list[Stated], repository: Path | None = None) -> str:
    """The SHA-256 of the list's text."""
    return hashlib.sha256(_text(list_rows(declared, repository)).encode()).hexdigest()


def write_list(declared: list[Stated], repository: Path) -> tuple[Path, str]:
    """Write the list (`LIST`) into the repository; return its path and digest."""
    path = Path(repository) / LIST
    path.parent.mkdir(parents=True, exist_ok=True)
    text = _text(list_rows(declared, repository))
    path.write_text(text, encoding="utf-8")
    return path, hashlib.sha256(text.encode()).hexdigest()


def check_list(declared: list[Stated], repository: Path) -> list[str]:
    """Where the stored list differs from the declarations (a key added, removed or declared otherwise, or a text that
    `write_list` does not write from them) or from the SHA-256 the fold's log lists last, and a row `listed` after the
    opening."""
    path = Path(repository) / LIST
    if not path.exists():
        return [f"{LIST} does not exist: write it (idtrack-repro paper list)"]
    with open(path, newline="", encoding="utf-8") as fh:
        stored = {r["key"]: r for r in csv.DictReader(fh, delimiter="\t")}
    now = {r["key"]: r for r in list_rows(declared, repository)}
    out = [f"{k}: declared, not on the stored list" for k in sorted(set(now) - set(stored))]
    out += [f"{k}: on the stored list, no longer declared" for k in sorted(set(stored) - set(now))]
    for k in sorted(set(now) & set(stored)):
        diff = [c for c in LIST_COLUMNS if now[k][c] != stored[k].get(c, "")]
        if diff:
            out.append(f"{k}: declared otherwise than the stored list ({', '.join(diff)})")
    if not out and path.read_text(encoding="utf-8") != _text(list_rows(declared, repository)):
        out.append(f"{LIST}: not the text `idtrack-repro paper list` writes from the declarations (edited by hand)")
    logged = listed(repository)
    if logged is not None and logged != hashlib.sha256(path.read_bytes()).hexdigest():
        out.append(f"{LIST}: its SHA-256 is not the one the fold's log lists last "
                   f"({FOLD_LOG}, a row `listed`{', none yet' if not logged else ''})")
    out += [f"{FOLD_LOG}:{i}: a row `listed` after the opening (the list is fixed once a sealed half is opened)"
            for i in listed_after_opening(repository)]
    return out


FOLD_LOG = "results/experiments/fold_log.tsv"
"""The fold's dated log (`experiments.spine.FOLD_LOG`), in which the list's SHA-256 is logged before the opening."""


def listed(repository: Path) -> str | None:
    """The SHA-256 the fold's log gives the list in its last row `listed` ('' where it has none); None where the
    repository holds no log."""
    path = Path(repository) / FOLD_LOG
    if not path.exists():
        return None
    with open(path, newline="", encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["event"] == "listed"]
    found = re.findall(r"\b[0-9a-f]{64}\b", rows[-1]["what"]) if rows else []
    return found[-1] if found else ""


def _log(repository: Path) -> list[dict[str, str]]:
    path = Path(repository) / FOLD_LOG
    if not path.exists():
        return []
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def opened(repository: Path) -> bool:
    """Whether the fold's log records the opening of a sealed half (a row `opened`)."""
    return any(r["event"] == "opened" for r in _log(repository))


def listed_after_opening(repository: Path) -> list[int]:
    """The lines of the fold's log (the header is line 1) that list the list of stated numbers after its first row
    `opened`: once a sealed half is opened, the list is fixed (docs/fold.md, clause 12)."""
    rows = _log(repository)
    first = next((i for i, r in enumerate(rows) if r["event"] == "opened"), None)
    if first is None:
        return []
    return [i + 2 for i, r in enumerate(rows) if i > first and r["event"] == "listed"]


def difference(sealed: tuple[float, float, float], opened: tuple[float, float, float]) -> tuple[float, float, float]:
    """Sealed minus open with its 95 % interval, from each half's estimate and interval [estimate, low, high]: the
    method of variance estimates recovered from the two intervals (Newcombe 1998; Zou and Donner 2008), which holds
    for two halves drawn on disjoint units and needs no outcome beyond the two summaries' own intervals."""
    s, sl, sh = sealed
    o, ol, oh = opened
    d = s - o
    return d, d - ((s - sl) ** 2 + (oh - o) ** 2) ** 0.5, d + ((sh - s) ** 2 + (o - ol) ** 2) ** 0.5
