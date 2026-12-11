"""The numbers that wait on a step still to be written (`stated.Stated.waits`).

Each is declared on the names the step is to write (its file, its columns, the values of its rows), so that the step
and the list meet on one name. A rule here names what is to be written and which declarations wait on it, read from
their file, columns and filter, never key by key where the declaration says it. A rule that matches no declaration is
an error (`mark`): when the step exists, its rule is struck in the same change. Once a sealed half is opened nothing
may wait (`numbers.unregistered`)."""
from __future__ import annotations

import dataclasses
import json
from collections.abc import Callable

from idtrack_reproducibility.paper import stated as S


RULES: tuple[tuple[str, Callable[[S.Stated], bool]], ...] = (
    # the paper's own stored cases
    ("the stored cases of Figure 1 written again (`idtrack-repro paper cases`): the half its rows are read on and the "
     "years of the lists' releases", lambda s: s.file.endswith("cases_fig1.json") and any(
         f in json.dumps(s.path) for f in ('"years"', '"read_half"'))),
)
"""What a step is still to write, and which declarations wait on it."""


def mark(declared: list[S.Stated]) -> list[S.Stated]:
    """The declarations with `waits` set by the first rule that matches each; an error where a rule matches none."""
    out, used = [], set()
    for s in declared:
        words = next((w for w, match in RULES if match(s)), "")
        used.add(words)
        out.append(dataclasses.replace(s, waits=words) if words else s)
    stale = [w for w, _ in RULES if w not in used]
    if stale:
        raise ValueError(f"a rule of what a step is still to write matches no declaration: {stale}")
    return out
