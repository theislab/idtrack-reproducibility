"""Figure 4 of the paper (registered, not drawn yet): A name printed years ago is read against every release, with no
release given: to the gene its primers amplify, to the gene near its variant, to a signature that computes again.

An empty sheet of the planned height (`figures.stub`) until the figure is drawn here; then `STUB` goes.
"""
from __future__ import annotations

from pathlib import Path

from idtrack_reproducibility.paper.figures import stub

__all__ = ["HEADLINE", "HEIGHT", "STUB", "draw"]

HEIGHT = 5.30
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
HEADLINE = ("A name printed years ago is read against every release, with no release given: to the gene its primers "
            "amplify, to the gene near its variant, to a signature that computes again.")
STUB = True
"""The figure is registered and not drawn yet."""


def draw(repository: Path, data: Path | None = None):
    """The figure's sheet."""
    return stub("fig4_names", HEIGHT, HEADLINE)
