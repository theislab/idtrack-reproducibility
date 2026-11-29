"""The name in every text of this repository a person reads: IDTrack in prose, ``idtrack`` only where it is code.

Read: every Markdown file of the repository (the README, the pages of ``docs/``, the published result pages); the
docstrings and the string constants of ``src/`` (the help and the messages the commands print, the texts they write
into the tables), and the fields of its tables (the maps of the known limitations); the comments and the string values
of the TOML files (``pyproject.toml``'s description, the configuration's example, ``results.toml``); the comments and
the ``name:`` of the YAML files (the workflow, its steps, the environments). A use of the name in lower case (or as
``Idtrack``) that is not code fails, with its file, line and text. What is data is not read: the published results
(``results/``, but for their pages), the manifests (``manifests/``) and the hunts' records (``hunts/``). Nor are the
judge's modules (``families.scorer.JUDGE_MODULES``): their bytes are part of the key of every stored scoring
(``scoring_key``), so a change of their text alone would make every scoring of the data root stale; they take the name
with the next change of the judge, which scores everything again anyway.

Code is defined once, by these rules:

* a code span (between backticks), a fenced block of Markdown, a link's target or a reference's definition, an HTML
  tag;
* an address or a path, and the name joined to another by ``.`` ``-`` ``_`` ``/`` ``[`` ``:`` or ``@``
  (``idtrack.API``, ``idtrack-repro``, ``idtrack_reproducibility``, ``idtrack[harmonize]``);
* a string constant, or a field of a table, without white space: a name, a key, a column or a path, never a sentence;
* Python's import statement in a string of code (``import idtrack; idtrack.API(...)``);
* a label of the data, wherever a module of ``src/`` or a field of its tables holds it: a string that a module
  compares a value with (``==``, ``!=``, ``in``; ``"idtrack wrong"``), and a string that a module and a table of
  ``src/`` both hold whole (a class the reading writes and its map matches, column ``when`` of G's map).
"""
from __future__ import annotations

import ast
import re
import subprocess
import tomllib
from pathlib import Path
from typing import Iterator, NamedTuple

import pytest

REPOSITORY = Path(__file__).resolve().parents[1]
#: The folders whose files are data, but for the pages among them.
DATA = ("results/", "manifests/", "hunts/")

#: The name as a word of prose: not inside a word and not joined to another name (a dot or a colon after it joins only
#: when a word follows: ``idtrack.API``, but not the end of a sentence).
BARE = re.compile(r"(?<![\w.\-/:@])[Ii]dtrack(?![\w\-/\[@])(?![.:]\w)")
ADDRESS = re.compile(r"\b(?:https?|ftp|git\+https?)://\S+|\bwww\.\S+|\bgithub\.com/\S+")
CODE_SPAN = re.compile(r"(`+)[\s\S]*?\1")
#: Python's import statement, at the start of a line or after a ``;`` (a command's source: ``python -c "import ..."``).
IMPORT = re.compile(r"(?:^|(?<=;)|(?<=\"))[ \t]*(?:import|from)[ \t]+idtrack\b(?!')", re.MULTILINE)
MARKDOWN_FENCE = re.compile(r"^[ \t]*(```+|~~~+)[\s\S]*?^[ \t]*\1[^\n]*$", re.MULTILINE)
MARKDOWN_TARGET = re.compile(r"\]\([^)\n]*\)|^[ \t]*\[[^\]\n]+\]:.*$|<[A-Za-z/!][^>\n]*>", re.MULTILINE)


class Bare(NamedTuple):
    """One prose use of the lower-case name."""

    file: str
    line: int
    text: str


def _blank(match: re.Match[str] | str) -> str:
    """Blank a match out, keeping its line breaks, so that line numbers stay."""
    text = match if isinstance(match, str) else match.group(0)
    return re.sub(r"[^\n]", " ", text)


def bare_lines(prose: str, original: str) -> Iterator[tuple[int, str]]:
    """Yield the line (from 0) and the original line's text of each bare name of a text whose code is blanked."""
    lines = original.split("\n")
    for match in BARE.finditer(ADDRESS.sub(_blank, prose)):
        line = prose.count("\n", 0, match.start())
        yield line, lines[line].strip()


def markdown_prose(text: str) -> str:
    """A Markdown text with its code blanked out: fences, code spans, links' targets, tags."""
    text = MARKDOWN_FENCE.sub(_blank, text)
    text = CODE_SPAN.sub(_blank, text)
    return MARKDOWN_TARGET.sub(_blank, text)


def message_prose(text: str) -> str:
    """A string constant with its code blanked out: a string or a table's field without white space, code spans."""
    if "\t" in text:  # a line of a table: each field by itself
        return "\t".join(message_prose(field) if field else field for field in text.split("\t"))
    if not re.search(r"\s", text):
        return _blank(text)  # a name, a key or a path
    return IMPORT.sub(_blank, CODE_SPAN.sub(_blank, text))


def _string_text(node: ast.expr) -> str | None:
    """The text of a string constant or an f-string (each replacement field written as ``{<its expression>}``)."""
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        return node.value
    if isinstance(node, ast.JoinedStr):
        parts = []
        for value in node.values:
            if isinstance(value, ast.Constant):
                parts.append(str(value.value))
            else:
                parts.append("{" + ast.unparse(value.value) + "}")  # type: ignore[attr-defined]
        return "".join(parts)
    return None


def compared(tree: ast.AST) -> set[str]:
    """The strings a module compares a value with (``==``, ``!=``, ``in``, ``not in``): labels of its data."""
    labels: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Compare):
            for operand in [node.left, *node.comparators]:
                items = operand.elts if isinstance(operand, (ast.Tuple, ast.List, ast.Set)) else [operand]
                labels |= {i.value for i in items if isinstance(i, ast.Constant) and isinstance(i.value, str)}
    return labels


def python_bare(file: str, source: str, labels: frozenset[str] = frozenset()) -> list[Bare]:
    """The bare names of a Python file's docstrings (read as Markdown) and string constants (read as messages), but
    for the labels (`compared`) of the file and of ``labels`` (those of the other modules)."""
    tree = ast.parse(source)
    found: list[Bare] = []
    documentation: set[int] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Expr) and isinstance(node.value, ast.Constant) and isinstance(node.value.value, str):
            documentation.add(id(node.value))
            text = node.value.value
            found += [Bare(file, node.value.lineno + n, t) for n, t in bare_lines(markdown_prose(text), text)]
    inside = {id(v) for node in ast.walk(tree) if isinstance(node, ast.JoinedStr) for v in node.values}
    labels = labels | compared(tree)
    for node in ast.walk(tree):
        if id(node) in documentation or id(node) in inside or not isinstance(node, ast.expr):
            continue
        text = _string_text(node)
        if text is not None and text not in labels:
            found += [Bare(file, node.lineno + n, t) for n, t in bare_lines(message_prose(text), text)]
    return found


def _strings(value: object) -> Iterator[str]:
    """Every string value of a parsed TOML document."""
    if isinstance(value, str):
        yield value
    elif isinstance(value, dict):
        for v in value.values():
            yield from _strings(v)
    elif isinstance(value, list):
        for v in value:
            yield from _strings(v)


def _comment(line: str) -> str:
    """The comment of a line of TOML or YAML (a ``#`` that opens the line or follows white space, outside quotes)."""
    quote = ""
    for i, ch in enumerate(line):
        if quote:
            quote = "" if ch == quote else quote
        elif ch in "'\"":
            quote = ch
        elif ch == "#" and (i == 0 or line[i - 1].isspace()):
            return line[i:]
    return ""


def toml_bare(file: str, source: str) -> list[Bare]:
    """The bare names of a TOML file's comments and string values (read as messages; found by the line they open)."""
    lines = source.split("\n")
    found = [Bare(file, n + 1, line.strip()) for n, line in enumerate(lines)
             for _ in BARE.finditer(ADDRESS.sub(_blank, CODE_SPAN.sub(_blank, _comment(line))))]
    for text in _strings(tomllib.loads(source)):
        for _, line_text in bare_lines(message_prose(text), text):
            number = next((n + 1 for n, line in enumerate(lines) if line_text in line), 0)
            found.append(Bare(file, number, line_text))
    return found


def yaml_bare(file: str, source: str) -> list[Bare]:
    """The bare names of a YAML file's comments and of its ``name:`` values."""
    found = []
    for n, line in enumerate(source.split("\n")):
        name = re.match(r"^\s*(?:-\s+)?name:\s*(.*)$", line)
        text = _comment(line) + " " + (name.group(1) if name else "")
        if BARE.search(ADDRESS.sub(_blank, CODE_SPAN.sub(_blank, text))):
            found.append(Bare(file, n + 1, line.strip()))
    return found


def _tracked(*patterns: str) -> list[str]:
    """The repository's tracked files of the patterns (``git ls-files``), or the files on disk outside a checkout."""
    try:
        out = subprocess.run(["git", "-C", str(REPOSITORY), "ls-files", "--", *patterns], check=True,
                             capture_output=True, text=True).stdout
        return sorted(set(out.split()))
    except (OSError, subprocess.CalledProcessError):
        return sorted({str(p.relative_to(REPOSITORY)) for pat in patterns for p in REPOSITORY.glob("**/" + pat)
                       if ".git" not in p.parts})


def judge_modules() -> tuple[str, ...]:
    """The modules whose bytes the key of a scoring holds (``JUDGE_MODULES`` of ``families/scorer.py``, read as text)."""
    tree = ast.parse((REPOSITORY / "src/idtrack_reproducibility/families/scorer.py").read_text(encoding="utf-8"))
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(getattr(t, "id", "") == "JUDGE_MODULES" for t in node.targets):
            return tuple(ast.literal_eval(node.value))
    raise AssertionError("families/scorer.py names no JUDGE_MODULES")


def repository_bare() -> list[Bare]:
    """Every bare name of the repository's texts."""
    found: list[Bare] = []
    read = lambda f: (REPOSITORY / f).read_text(encoding="utf-8")  # noqa: E731
    trees = [ast.parse(read(f)) for f in _tracked("*.py") if f.startswith("src/")]
    tables = [f for f in _tracked("*.tsv") if f.startswith("src/")]
    fields = {field for f in tables for line in read(f).split("\n") for field in line.split("\t")}
    constants = {n.value for t in trees for n in ast.walk(t) if isinstance(n, ast.Constant) and isinstance(n.value, str)}
    labels = frozenset(constants & fields).union(*(compared(t) for t in trees))
    judge = {f"src/idtrack_reproducibility/{m}" for m in judge_modules()}
    for file in _tracked("*.md", "*.py", "*.tsv", "*.toml", "*.yml", "*.yaml"):
        if file.endswith((".py", ".tsv")) and not file.startswith("src/") or file in judge:
            continue  # the tests are code; the tables outside src/ are data; the judge's bytes are a scoring's key
        if file.startswith(DATA) and not file.endswith(".md"):
            continue
        source = (REPOSITORY / file).read_text(encoding="utf-8")
        if file.endswith(".md"):
            found += [Bare(file, n + 1, t) for n, t in bare_lines(markdown_prose(source), source)]
        elif file.endswith(".py"):
            found += python_bare(file, source, labels)
        elif file.endswith(".tsv"):
            found += [Bare(file, n + 1, line.strip()) for n, line in enumerate(source.split("\n"))
                      if BARE.search(ADDRESS.sub(_blank, message_prose(
                          "\t".join("" if field in labels else field for field in line.split("\t")))))]
        elif file.endswith(".toml"):
            found += toml_bare(file, source)
        else:
            found += yaml_bare(file, source)
    return found


def test_the_name_is_idtrack_in_prose():
    found = repository_bare()
    assert not found, f"{len(found)} bare names:\n" + "\n".join(f"{b.file}:{b.line}: {b.text}" for b in found)


@pytest.mark.parametrize("text,bare", [
    ("IDTrack follows an identifier.", 0),
    ("idtrack follows an identifier.", 1),
    ("The answers of idtrack.", 1),
    ("Run `idtrack-repro check` with `idtrack` installed.", 0),
    ("the package idtrack-repro, the import idtrack.API, the extra idtrack[harmonize]", 0),
    ("the folder idtrack_reproducibility and github.com/theislab/idtrack", 0),
    ("see [IDTrack](https://idtrack.readthedocs.io/en/stable/) and <a href=\"idtrack\">", 0),
    ("```\nidtrack info graph.npz\n```\n", 0),
    ("Idtrack at the start of a sentence", 1),
])
def test_markdown_rule(text, bare):
    assert len(list(bare_lines(markdown_prose(text), text))) == bare


@pytest.mark.parametrize("source,bare", [
    ('"""A docstring of IDTrack."""\nx = "idtrack"\n', 0),
    ('"""What idtrack answers."""\n', 1),
    ('print(f"{n} lines of idtrack scored")\n', 1),
    ('help = "the tree (`idtrack` at a commit)"\n', 0),
    ('header = "dataset\\tidtrack\\toutcome\\n"\n', 0),
    ('code = "import idtrack; idtrack.API.build(org)"\n', 0),
    ('c = "idtrack wrong" if x else "both wrong"\nif c in ("idtrack wrong", "both wrong"): pass\n', 0),
    ('"""Truth read from idtrack\'s downloads, from idtrack."""\n', 2),
    ('row = "L-x\\tidtrack answers nothing\\n"\n', 1),
])
def test_python_rule(source, bare):
    assert len(python_bare("x.py", source)) == bare


def test_toml_and_yaml_rules():
    assert len(toml_bare("x.toml", '# the idtrack tree\ndescription = "Benchmarks of idtrack"\nn = "idtrack"\n')) == 2
    assert not toml_bare("x.toml", '# the IDTrack tree, `idtrack` at a commit\ncmd = "idtrack-repro check"\n')
    assert len(yaml_bare("x.yml", "name: idtrack tests\n  - name: Tests # of IDTrack\n")) == 1
