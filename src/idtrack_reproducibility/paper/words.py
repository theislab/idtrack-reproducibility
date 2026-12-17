"""The words of the design as the paper's tables print them (docs/paper.md, "Tables").

The design's constants (`design.SCORECARD_PRINTED`, `design.TASKS`, `design.TASK_ROUTES`, `design.JUDGE_WORDS`) were
written with the list of prespecified numbers, which prints the tasks whole, and they stay as they were written.
The paper's vocabulary is narrower than theirs: a standard is what an answer is scored against; a route other than
IDTrack matches, contains or looks up, and only IDTrack reads an identifier; a resource is named. Where the design
says otherwise, the writers of Extended Data Tables 1 and 2 (`scorecard.printed`, `tasks.records`) and Figure 8
print its words through `printed`, which replaces each phrase of `PRINTED` by the paper's, a verdict through
`verdict`, and the unit of a row's identical answers through `unit`. The mapping changes words alone: no key in
braces, no number that a key gives, no row and no order (tests/test_paper.py holds that every phrase of it stands in
the design, that no table prints one after it, and that the keys of every cell are the same with and without it).
"""
from __future__ import annotations

import re

__all__ = ["PRINTED", "UNITS", "VERDICTS", "printed", "unit", "verdict"]

PRINTED = (
    # what an answer is scored against
    ("truth:", "standard:"),
    # the situations and tasks as the text names them
    ("symbols of count tables deposited without ids", "count tables deposited with names alone"),
    ("deposited with symbols alone its gene ids back", "deposited with names alone its gene IDs back"),
    ("rows of the older list that meet their own gene's row", "rows of the older list that pair with their own "
                                                              "gene's row"),
    ("NCBI-era symbols unknown to HGNC's current file", "symbols of NCBI that HGNC's current file does not know"),
    ("human gene ids of earlier releases", "retired human gene IDs"),
    # the routes as they run
    ("changed symbols: its files in turn, then IDTrack", "changed symbols: HGNC's, then NCBI's files, then IDTrack"),
    ("the newest archived table", "the newest of the archived tables that list the name, followed along Ensembl's "
                                  "record"),
    ("the release's own file", "the reference's file, both tiers"),
    ("the portal's rule", "the portal's migration as run"),
    ("under a tenth state one", "no usual route; series that state a release by fixed patterns"),
    ("stated releases", "stated lists"),
    # a route counted on its own n, another population than the task's, says which; a resource is named
    ("where both lists carry ids", "where both lists carry IDs, over the whole older list"),
    ("a published guesser", "genevintage, both halves"),
    # the current release, not a day
    ("today's table", "the current table"),
    ("today's data", "current data"),
    ("today's genes", "current genes"),
    # a route other than IDTrack does not read
    ("that HGNC's current file reads", "that HGNC's current file contains"),
    ("read to NCBI's gene of their date", "matched to NCBI's gene of their date"),
    ("read by order against their own reference", "matched by order against their own reference"),
    ("exact matching does not read", "that exact matching does not get right"),
    ("read a gene named in an older paper", "look up a gene named in an older paper"),
    # a range includes a release
    ("the statement held", "the stated release included"),
    # the resources by their names
    ("Ensembl's history service", "Ensembl's REST service"),
    ("join a deposit to a portal's genes", "join a deposit to CELLxGENE Discover's genes"),
    ("move a portal's pinned release", "move CELLxGENE Discover's pinned release"),
    ("apply a classifier under a portal's names", "apply CellTypist under CELLxGENE Discover's names"),
    ("run a model's own tutorial", "run scGPT's own tutorial"),
    ("frozen and pooled lists", "fixed and pooled lists"),
    # plain forms and numerals
    ("that are no approved symbol today", "that are not current approved symbols"),
    ("at least twenty molecules in nine human libraries", "at least 20 molecules in 9 human libraries"),
    ("lines", "questions"),
    # an identifier's abbreviation in capitals
    ("gene ids", "gene IDs"),
    ("gene id", "gene ID"),
    ("protein ids", "protein IDs"),
    ("removed ids", "removed IDs"),
    ("retired id", "retired ID"),
    ("the id's release", "the ID's release"),
)
"""(the design's phrase, the phrase printed), each replaced wherever it stands as whole words; a phrase with an
apostrophe is written with the plain one, and matches the typographic one too."""

UNITS = {"retired": "IDs", "committee": "units"}
"""The unit of a row's identical answers (`design.SCORECARD_PRINTED`, `concordance`: the comparison's name and the
design's word for its unit), by the comparison's name, where the paper counts it otherwise than `printed` prints the
design's word: a line of retired gene IDs is one ID, queried from one release, and a line of symbols is a unit, a
symbol at a date, as Extended Data Table 1's note defines it."""

VERDICTS = {"between": "inconclusive"}
"""A verdict of the scorecard (`design.SCORECARD`, `verdicts`) as the paper prints it, where its word differs from the
design's: the stored scorecard and the table of analyses made after the opening keep the design's word."""

_PLAIN = str.maketrans({"’": "'"})
_RULES = tuple((re.compile(r"(?<![A-Za-z])" + re.escape(old) + r"(?![A-Za-z])"), new) for old, new in PRINTED)


def printed(words: str) -> str:
    """The design's words as a table prints them: each phrase of `PRINTED` replaced by the paper's (apostrophes
    plain, as the tables print them)."""
    out = words.translate(_PLAIN)
    for rule, new in _RULES:
        out = rule.sub(new, out)
    return out


def unit(name: str, word: str) -> str:
    """The unit of the identical answers of the comparison `name`, whose design's word is `word`, as a table prints
    it: its word in `UNITS`, else the design's word through `printed`."""
    return UNITS.get(name) or printed(word)


def verdict(word: str) -> str:
    """A verdict of the scorecard in the paper's words (`VERDICTS`); any other word as it is."""
    return VERDICTS.get(word, word)
