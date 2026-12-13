"""Figure 2 of the paper (registered, not drawn yet): The gene lists of public single-cell data are years older than
their deposits, older with every year, and their release is rarely stated.

An empty sheet of the planned height (`figures.stub`) until the figure is drawn here; then `STUB` goes.
"""
from __future__ import annotations

from pathlib import Path

from idtrack_reproducibility.paper.figures import stub

__all__ = ["HEADLINE", "HEIGHT", "STUB", "draw"]

HEIGHT = 5.60
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
HEADLINE = ("The gene lists of public single-cell data are years older than their deposits, older with every year, "
            "and their release is rarely stated.")
STUB = True
"""The figure is registered and not drawn yet."""


def draw(repository: Path, data: Path | None = None):
    """The figure's sheet."""
    return stub("fig2_dates", HEIGHT, HEADLINE)
