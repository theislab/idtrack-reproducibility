"""Figure 7 of the paper (registered, not drawn yet): A portal's pinned release, a classifier's features and a model's
vocabulary are gene lists with a date; one call reads data of another date into them.

An empty sheet of the planned height (`figures.stub`) until the figure is drawn here; then `STUB` goes.
"""
from __future__ import annotations

from pathlib import Path

from idtrack_reproducibility.paper.figures import stub

__all__ = ["HEADLINE", "HEIGHT", "STUB", "draw"]

HEIGHT = 5.40
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
HEADLINE = ("A portal's pinned release, a classifier's features and a model's vocabulary are gene lists with a date; "
            "one call reads data of another date into them.")
STUB = True
"""The figure is registered and not drawn yet."""


def draw(repository: Path, data: Path | None = None):
    """The figure's sheet."""
    return stub("fig7_use", HEIGHT, HEADLINE)
