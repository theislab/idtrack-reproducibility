"""The independent recomputation of the stated numbers, as the paper reports it (docs/recomputation.md).

After the held-out half was opened, every stated number was computed again from the stored answers and tables by code
written apart from this package: the scripts of `recomputation/` at the repository's top, which import nothing of it
and which it never imports. Their record is one table per group of experiments, `recomputation/records/<group>.tsv`
(key, stated, recomputed, agrees, how, script), as the original run wrote it, and the split check's summary,
`recomputation/records/split.tsv`; what a reader needs beside a verdict (the size of a difference, the reason a number
was not recomputed) stands in `recomputation/notes.tsv`.

This module writes from them `results/paper/recomputed.tsv`, one row per key of the list in the list's order: the
stated value as the paper prints it (the registry's words; empty for a number the small rule does not print), the
recomputed value as the record gives it, the verdict (`agrees`, `differs`, `not recomputed`), the size of a difference,
the reason a key was not recomputed, and the script; it checks the stored table (`check`); and it writes the counts the
manuscript prints (`write_generated`: `generated/recomputed.tex`, one `\\setrecval{name}{text}` per count, and
`generated/recomputed.json`). It reads the records as text: it runs no script (`paper recomputed --run` calls
`recomputation/run.py` as a separate process).
"""
from __future__ import annotations

import csv
import io
import json
import subprocess
import sys
from pathlib import Path

from idtrack_reproducibility.paper import stated
from idtrack_reproducibility.paper import values as V

FILE = "results/paper/recomputed.tsv"
FOLDER = "recomputation"
RECORDS = f"{FOLDER}/records"
NOTES = f"{FOLDER}/notes.tsv"
SPLIT = f"{RECORDS}/split.tsv"
GROUPS = ("recount", "tools", "record", "crossmodal", "usecases", "survey", "fold")
"""The seven groups of experiments, each recomputed by its own scripts (`recomputation/<group>/`)."""
COLUMNS = ("key", "group", "stated", "recomputed", "verdict", "difference", "reason", "script")
VERDICTS = ("agrees", "differs", "not recomputed")
JSON = "recomputed.json"
TEX = "recomputed.tex"


def _tsv(path: Path) -> list[dict[str, str]]:
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def verdict(agrees: str) -> str | None:
    """The record's column `agrees` as a verdict: `yes ...` agrees, `no ...` differs, `not recomputed` as it stands;
    None for any other word."""
    word = agrees.strip()
    if word == "not recomputed":
        return word
    if word == "yes" or word.startswith("yes "):
        return "agrees"
    if word == "no" or word.startswith("no "):
        return "differs"
    return None


def records(repository: Path) -> tuple[dict[str, dict[str, str]], list[str]]:
    """key -> the record's row (with its group), and the problems: a key recorded twice, a verdict that is not one of
    the three. Rows of a record whose key is not on the list (the fold's rows of the halves' table) are kept here and
    left out of the table."""
    out, problems = {}, []
    for group in GROUPS:
        path = Path(repository) / RECORDS / f"{group}.tsv"
        if not path.exists():
            problems.append(f"{path.relative_to(repository)}: missing")
            continue
        for row in _tsv(path):
            key = row["key"]
            if key in out:
                problems.append(f"{key}: recorded by {out[key]['group']} and by {group}")
                continue
            if verdict(row["agrees"]) is None:
                problems.append(f"{key}: the record's verdict {row['agrees']!r} is none of yes, no, not recomputed")
            out[key] = {**row, "group": group, "script": row.get("script", "")}
    return out, problems


def notes(repository: Path) -> dict[str, dict[str, str]]:
    path = Path(repository) / NOTES
    return {r["key"]: r for r in _tsv(path)} if path.exists() else {}


def listed(repository: Path) -> list[str]:
    """The keys of the stored list, in its order."""
    return [r["key"] for r in _tsv(Path(repository) / stated.LIST)]


def printed(repository: Path, data: Path | None) -> dict[str, str]:
    """Every registered key's words as the paper prints them (`plain`)."""
    from idtrack_reproducibility.paper import numbers

    return {k: v.plain for k, v in numbers.registry(repository, data).values.items()}


def rows(repository: Path, data: Path | None = None,
         words: dict[str, str] | None = None) -> tuple[list[dict[str, str]], list[str]]:
    """The table's rows in the list's order, and the problems: a key of the list no record holds, a verdict of
    `differs` without its size or of `not recomputed` without its reason in the notes, a note on a key that agrees or
    on no key of the list."""
    recorded, problems = records(repository)
    note = notes(repository)
    words = printed(repository, data) if words is None else words
    keys = listed(repository)
    out = []
    for key in keys:
        r = recorded.get(key)
        if r is None:
            problems.append(f"{key}: on the list, in no record")
            continue
        v = verdict(r["agrees"]) or ""
        n = note.get(key, {})
        if v == "differs" and not n.get("difference"):
            problems.append(f"{key}: differs, and the notes give no size of the difference")
        if v == "not recomputed" and not n.get("reason"):
            problems.append(f"{key}: not recomputed, and the notes give no reason")
        if v == "agrees" and n:
            problems.append(f"{key}: agrees, and the notes hold a row for it")
        out.append({"key": key, "group": r["group"], "stated": words.get(key, ""), "recomputed": r["recomputed"],
                    "verdict": v, "difference": n.get("difference", ""), "reason": n.get("reason", ""),
                    "script": r["script"]})
    problems += [f"{k}: a note on a key that is not on the list" for k in sorted(set(note) - set(keys))]
    return out, problems


def text(table: list[dict[str, str]]) -> str:
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(table)
    return buf.getvalue()


def counts(table: list[dict[str, str]]) -> dict[str, int]:
    """The keys of the list, those recomputed, those that agree, those that differ, those not recomputed."""
    by = {v: sum(1 for r in table if r["verdict"] == v) for v in VERDICTS}
    return {"keys": len(table), "recomputed": by["agrees"] + by["differs"], "agree": by["agrees"],
            "differ": by["differs"], "not_recomputed": by["not recomputed"]}


def split_counts(repository: Path) -> dict[str, int]:
    """The split check's totals over its summary: the experiments, the files whose every row's half was compared
    with the hash, those rows, the rows whose half differs, the units in both halves."""
    s = _tsv(Path(repository) / SPLIT)
    total = lambda c: sum(int(r[c]) for r in s)
    return {"split_experiments": len(s), "split_files": total("files"), "split_rows": total("rows"),
            "split_differ": total("rows_half_differs_from_hash"), "split_both": total("units_in_both_halves")}


def write(repository: Path, data: Path | None = None) -> tuple[Path, dict[str, int]]:
    table, problems = rows(repository, data)
    if problems:
        raise ValueError("the recomputation's records do not make the table:\n" + "\n".join(problems))
    path = Path(repository) / FILE
    path.write_text(text(table), encoding="utf-8")
    return path, counts(table)


def check(repository: Path, data: Path | None = None) -> list[str]:
    """The stored table against the list and the records: every problem `rows` names, and a stored table that is
    missing or not the text this module writes (a key missing or twice, a stated value that is not the printed one,
    a hand edit). A repository without the list or the records gives one problem that names the file missing."""
    for needed in (Path(repository) / stated.LIST, Path(repository) / RECORDS):
        if not needed.exists():
            return [f"{FILE}: not checked, {needed.relative_to(repository)} missing"]
    table, problems = rows(repository, data)
    path = Path(repository) / FILE
    if not path.exists():
        return problems + [f"{FILE}: missing (`idtrack-repro paper recomputed`)"]
    stored = _tsv(path)
    seen = [r["key"] for r in stored]
    problems += [f"{FILE}: {k} twice" for k in sorted({k for k in seen if seen.count(k) > 1})]
    problems += [f"{FILE}: {k} missing" for k in sorted(set(listed(repository)) - set(seen))]
    want = {r["key"]: r for r in table}
    problems += [f"{FILE}: {r['key']}: stated {r['stated']!r}, the list prints {want[r['key']]['stated']!r}"
                 for r in stored if r["key"] in want and r["stated"] != want[r["key"]]["stated"]]
    if path.read_text(encoding="utf-8") != text(table):
        problems.append(f"{FILE}: not what `idtrack-repro paper recomputed` writes from the list and the records")
    return problems


def generated(repository: Path, data: Path | None = None) -> dict[str, dict]:
    """name -> {value, text}: the counts the manuscript prints (`\\recval{name}`), read from the stored table and the
    split check's summary."""
    table = _tsv(Path(repository) / FILE)
    numbers = counts(table) | split_counts(repository)
    return {k: {"value": v, "text": V.count()(v).tex} for k, v in numbers.items()}


def generated_files(repository: Path, data: Path | None = None) -> dict[str, str]:
    """The manuscript's two files, by name: `recomputed.tex` (`\\setrecval{name}{text}`, sorted) and `recomputed.json`."""
    g = generated(repository, data)
    tex = ["% Generated by `idtrack-repro paper recomputed --to` (idtrack-reproducibility, docs/recomputation.md):",
           "% the counts of the independent recomputation as \\setrecval{name}{text}. Never edited by hand."]
    tex += [f"\\setrecval{{{k}}}{{{g[k]['text']}}}" for k in sorted(g)]
    return {TEX: "\n".join(tex) + "\n", JSON: json.dumps(g, indent=1, sort_keys=True) + "\n"}


def write_generated(manuscript: Path, repository: Path, data: Path | None = None) -> list[Path]:
    """The manuscript's `generated/recomputed.tex` and `generated/recomputed.json`."""
    out = Path(manuscript) / "generated"
    out.mkdir(parents=True, exist_ok=True)
    files = generated_files(repository, data)
    for name, body in files.items():
        (out / name).write_text(body, encoding="utf-8")
    return [out / name for name in files]


def check_generated(manuscript: Path, repository: Path, data: Path | None = None) -> list[str]:
    """Each of the manuscript's two files that is written and is not what `write_generated` writes now."""
    out = Path(manuscript) / "generated"
    return [f"{out / name}: not what `idtrack-repro paper recomputed --to` writes"
            for name, body in generated_files(repository, data).items()
            if (out / name).exists() and (out / name).read_text(encoding="utf-8") != body]


def run(groups: list[str], out: Path, repository: Path, data: Path | None = None) -> int:
    """`recomputation/run.py` on the groups named, as a separate process, in the Python running this command."""
    cmd = [sys.executable, "-B", str(Path(repository) / FOLDER / "run.py"), *groups, "--out", str(out)]
    if data is not None:
        cmd += ["--data", str(data)]
    return subprocess.run(cmd).returncode
