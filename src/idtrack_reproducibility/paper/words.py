"""The words of the design as the paper's tables print them (docs/paper.md, "Tables").

The design's constants (`design.SCORECARD_PRINTED`, `design.TASKS`, `design.TASK_ROUTES`, `design.JUDGE_WORDS`) were
written with the list of prespecified numbers, which prints the tasks whole, and they stay as they were written.
The paper's vocabulary is narrower than theirs: a standard is what an answer is scored against; a route other than
IDTrack matches, contains or looks up, and only IDTrack reads an identifier; a resource is named. Where the design
says otherwise, the writers of Extended Data Tables 1 and 2 (`scorecard.printed`, `tasks.records`) print its words
through `printed`, which replaces each phrase of `PRINTED` by the paper's. The mapping changes words alone: no key in
braces, no number that a key gives, no row and no order (tests/test_paper.py holds that every phrase of it stands in
the design, that no table prints one after it, and that the keys of every cell are the same with and without it).
"""
from __future__ import annotations

import re

__all__ = ["PRINTED", "printed"]

PRINTED = (
    # what an answer is scored against
    ("truth:", "standard:"),
    # a route other than IDTrack does not read
    ("that HGNC's current file reads", "that HGNC's current file contains"),
    ("read to NCBI's gene of their date", "matched to NCBI's gene of their date"),
    ("read by order against their own reference", "matched by order against their own reference"),
    ("exact matching does not read", "that exact matching does not get right"),
    ("read a gene named in an older paper", "look up a gene named in an older paper"),
    # a range includes a release
    ("the statement held", "the stated release included"),
    # the resources by their names
    ("a published guesser", "genevintage"),
    ("join a deposit to a portal's genes", "join a deposit to CELLxGENE Discover's genes"),
    ("move a portal's pinned release", "move CELLxGENE Discover's pinned release"),
    ("apply a classifier under a portal's names", "apply CellTypist under CELLxGENE Discover's names"),
    ("run a model's own tutorial", "run scGPT's own tutorial"),
    ("frozen and pooled lists", "fixed and pooled lists"),
    # plain forms and numerals
    ("that are no approved symbol today", "that are not approved symbols today"),
    ("at least twenty molecules in nine human libraries", "at least 20 molecules in 9 human libraries"),
    ("lines", "questions"),
)
"""(the design's phrase, the phrase printed), each replaced wherever it stands as whole words; a phrase with an
apostrophe is written with the plain one, and matches the typographic one too."""

_PLAIN = str.maketrans({"’": "'"})
_RULES = tuple((re.compile(r"(?<![A-Za-z])" + re.escape(old) + r"(?![A-Za-z])"), new) for old, new in PRINTED)


def printed(words: str) -> str:
    """The design's words as a table prints them: each phrase of `PRINTED` replaced by the paper's (apostrophes
    plain, as the tables print them)."""
    out = words.translate(_PLAIN)
    for rule, new in _RULES:
        out = rule.sub(new, out)
    return out
