"""Extended Data figure: every accuracy of IDTrack on the open half and on the sealed half (docs/fold.md, "Which half
each stated number reads", point 2).

One paired slope (`draw.slope`): each line is one accuracy of the list of stated numbers, from its value on the open
half to its value on the sealed half, read from the table of the halves (`paper.halves`, `halves.FILE`); the lines
whose interval of sealed minus open excludes zero are in ink and labelled with their key, the others in grey. Before
the fold is opened the sealed half is awaited and the panel is its frame.
"""
from __future__ import annotations

import csv
from pathlib import Path

from idtrack_reproducibility.paper import halves
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures import place, style
from idtrack_reproducibility.paper.figures.panels import framed

__all__ = ["draw"]

HEIGHT = 4.2
LEFT = style.MARGIN


def _records(repository: Path) -> list[dict[str, str]]:
    path = Path(repository) / halves.FILE
    if not path.is_file():
        return []
    with open(path, newline="", encoding="utf-8") as fh:
        return [r for r in csv.DictReader(fh, delimiter="\t") if r["difference"]]


def draw(repository: Path, data: Path | None = None):
    """The figure: one panel, placed by hand (inches from the sheet's lower left corner)."""
    fig = style.figure(HEIGHT)
    top = HEIGHT - 0.03
    y = D.heading(fig, "", "every accuracy of IDTrack on the open and on the sealed half of the development data",
                  LEFT, top, "each line: one number the paper states of IDTrack, its share on the open half and on "
                             "the sealed half;\nin ink: the numbers whose 95% interval of sealed minus open excludes "
                             "zero")
    box = (LEFT + 1.6, 0.25, 2.2, y - 0.4)
    rows = _records(repository)
    if not rows:
        framed(fig, *box, "the sealed half: the list's accuracies\nare read once the fold is opened",
               ylabel="share")
        return fig
    ax = place(fig, *box)
    items = [(r["key"], float(r["open_estimate"]), float(r["sealed_estimate"])) for r in rows]
    lead = [k for k, r in enumerate(rows) if r["differs"] == "1"]
    D.slope(ax, items, heads=("open half", "sealed half"), kinds=("idtrack", "idtrack"), dated=(True, True),
            lead=lead, decimals=1)
    return fig
