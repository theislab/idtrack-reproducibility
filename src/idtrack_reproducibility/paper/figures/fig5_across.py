"""Figure 5 of the paper (registered, not drawn yet): One call reads a table of another data type from one of its
columns, and does what an expert's sources tried in turn do.

An empty sheet of the planned height (`figures.stub`) until the figure is drawn here; then `STUB` goes.
"""
from __future__ import annotations

from pathlib import Path

from idtrack_reproducibility.paper.figures import stub

__all__ = ["HEADLINE", "HEIGHT", "STUB", "draw"]

HEIGHT = 6.20
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
HEADLINE = ("One call reads a table of another data type from one of its columns, and does what an expert's sources "
            "tried in turn do.")
STUB = True
"""The figure is registered and not drawn yet."""


def draw(repository: Path, data: Path | None = None):
    """The figure's sheet."""
    return stub("fig5_across", HEIGHT, HEADLINE)
