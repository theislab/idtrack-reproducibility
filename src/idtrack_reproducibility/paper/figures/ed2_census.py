"""Extended Data Figure 2 of the paper (registered, not drawn yet): The census in full: the universe and what was
read, the forms of lists, the age by organism and by packaged reference, a second archive and bulk series.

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
HEADLINE = ("The census in full: the universe and what was read, the forms of lists, the age by organism and by "
            "packaged reference, a second archive and bulk series.")
STUB = True
"""The figure is registered and not drawn yet."""


def draw(repository: Path, data: Path | None = None):
    """The figure's sheet."""
    return stub("ed2_census", HEIGHT, HEADLINE)
