"""Extended Data Figure 8 of the paper (registered, not drawn yet): Retired gene ids in full: both forms of the judged
set, the routes by distance, region and tier, the split by successor, the weighted shares, the default call.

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
HEADLINE = ("Retired gene ids in full: both forms of the judged set, the routes by distance, region and tier, the "
            "split by successor, the weighted shares, the default call.")
STUB = True
"""The figure is registered and not drawn yet."""


def draw(repository: Path, data: Path | None = None):
    """The figure's sheet."""
    return stub("ed8_retired", HEIGHT, HEADLINE)
