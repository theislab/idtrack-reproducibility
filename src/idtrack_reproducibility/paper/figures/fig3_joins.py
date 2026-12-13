"""Figure 3 of the paper (registered, not drawn yet): Two lists that share gene ids and an assembly join safely by gene
id; a join by symbol loses genes, and one call reads the symbols back.

An empty sheet of the planned height (`figures.stub`) until the figure is drawn here; then `STUB` goes.
"""
from __future__ import annotations

from pathlib import Path

from idtrack_reproducibility.paper.figures import stub

__all__ = ["HEADLINE", "HEIGHT", "STUB", "draw"]

HEIGHT = 6.00
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
HEADLINE = ("Two lists that share gene ids and an assembly join safely by gene id; a join by symbol loses genes, and "
            "one call reads the symbols back.")
STUB = True
"""The figure is registered and not drawn yet."""


def draw(repository: Path, data: Path | None = None):
    """The figure's sheet."""
    return stub("fig3_joins", HEIGHT, HEADLINE)
