"""Extended Data Figure 9 of the paper (registered, not drawn yet): The evidence cell by cell: the situations the call
answers with their counts and verdicts, the record of transcripts walked plainly, the record rebuilt from two gene
sets.

An empty sheet of the planned height (`figures.stub`) until the figure is drawn here; then `STUB` goes and `PANELS`
is the number of its lettered panels.
"""
from __future__ import annotations

from pathlib import Path

from idtrack_reproducibility.paper.figures import stub

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "STUB", "draw"]

HEIGHT = 6.00
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 0
"""The number of lettered panels (a, b, ... in order; 0 for a figure of one panel, which carries no letter)."""
HEADLINE = ("The evidence cell by cell: the situations the call answers with their counts and verdicts, the "
            "record of transcripts walked plainly, the record rebuilt from two gene sets.")
STUB = True
"""The figure is registered and not drawn yet."""


def draw(repository: Path, data: Path | None = None):
    """The figure's sheet."""
    return stub("ed9_cells", HEIGHT, HEADLINE)
