"""Figure 1 of the paper (registered, not drawn yet): IDTrack dates a gene list from its own identifiers and reads each
identifier where and when it was written, from one graph of every Ensembl release since 2007 and every database
Ensembl attached to its genes.

An empty sheet of the planned height (`figures.stub`) until the figure is drawn here; then `STUB` goes.
"""
from __future__ import annotations

from pathlib import Path

from idtrack_reproducibility.paper.figures import stub

__all__ = ["HEADLINE", "HEIGHT", "STUB", "draw"]

HEIGHT = 6.30
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
HEADLINE = ("IDTrack dates a gene list from its own identifiers and reads each identifier where and when it was "
            "written, from one graph of every Ensembl release since 2007 and every database Ensembl attached to its "
            "genes.")
STUB = True
"""The figure is registered and not drawn yet."""


def draw(repository: Path, data: Path | None = None):
    """The figure's sheet."""
    return stub("fig1_idea", HEIGHT, HEADLINE)
