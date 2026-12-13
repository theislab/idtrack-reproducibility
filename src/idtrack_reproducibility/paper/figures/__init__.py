"""The paper's figures (docs/paper.md, "Figures").

Each figure is a module of this package with a function `draw(repository, data)` that draws the figure from stored
records (files of this repository, or of the data root where `data` is given) and returns it; `FIGURES` registers
each under the name its files take (`<name>.pdf`, `<name>.png`), the kind of figure it is (main, extended,
supplementary: the kind sets how tall it may be, `style.HEIGHT`) and how many lettered panels it has (a, b, ... in
order; none for a figure of one panel). Axes are placed by hand, in inches from the
figure's lower left corner (`place`), never by an automatic grid, so that the parts of every figure line up on the
same measures.

A figure whose module declares `STUB = True` is registered before it is drawn: its `draw` gives an empty sheet of the
planned height with the figure's name on it (`stub`), so that each figure is built in its own module and the
registry, the command and the tests already hold it; the test of panel letters passes over a stub.

    idtrack-repro paper figures [--only <name>] --to <folder>
"""
from __future__ import annotations

import importlib
import textwrap
from dataclasses import dataclass
from pathlib import Path

from idtrack_reproducibility.paper.figures import style

__all__ = ["FIGURES", "Figure", "blank", "place", "render", "stub"]


@dataclass(frozen=True)
class Figure:
    """A figure of the paper: its module (in this package), its kind ("main", "extended", "supplementary") and the
    number of its lettered panels (a, b, ... in order; 0 for a figure of one panel, which carries no letter)."""

    module: str
    kind: str
    panels: int


FIGURES = {
    "fig1_date": Figure("fig1_date", "main", 6),
    "fig2_safe": Figure("fig2_safe", "main", 6),
    "fig3_names": Figure("fig3_names", "main", 6),
    "fig4_record": Figure("fig4_record", "main", 7),
    "fig5_use": Figure("fig5_use", "main", 6),
    "fig1_idea": Figure("fig1_idea", "main", 5),
    "fig2_dates": Figure("fig2_dates", "main", 6),
    "fig3_joins": Figure("fig3_joins", "main", 7),
    "fig4_names": Figure("fig4_names", "main", 6),
    "fig5_across": Figure("fig5_across", "main", 6),
    "fig6_evidence": Figure("fig6_evidence", "main", 8),
    "fig7_use": Figure("fig7_use", "main", 6),
    "fig8_every": Figure("fig8_every", "main", 4),
    "sheet_vocabulary": Figure("sheet_vocabulary", "extended", 5),
    "sheet_objects": Figure("sheet_objects", "extended", 4),
    "ed_halves": Figure("ed_halves", "extended", 0),
}
"""The figures, by name, in the paper's order within each kind."""


def place(fig, left: float, bottom: float, width: float, height: float, **kw):
    """An axis whose box stands `left`, `bottom` inches from the figure's lower left corner, `width` by `height`
    inches."""
    w, h = fig.get_size_inches()
    return fig.add_axes((left / w, bottom / h, width / w, height / h), **kw)


def blank(fig, left: float, bottom: float, width: float, height: float, xlim=(0, 1), ylim=(0, 1)):
    """An axis without spines or ticks (a drawing's canvas) placed as `place` does, with the given data limits."""
    ax = place(fig, left, bottom, width, height)
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_axis_off()
    return ax


def stub(name: str, height: float, headline: str):
    """The empty sheet of a registered figure that is not drawn yet: `height` inches tall and as wide as the text,
    with its name and its planned headline at the top left."""
    fig = style.figure(height)
    w, h = fig.get_size_inches()
    fig.text(style.MARGIN / w, (height - 0.05) / h, name, fontsize=style.SIZE["title"], fontweight="bold",
             va="top", ha="left", color=style.INK)
    fig.text(style.MARGIN / w, (height - 0.25) / h, textwrap.fill(f"awaiting its panels: {headline}", 120),
             fontsize=style.SIZE["note"], va="top", ha="left", color=style.SECONDARY)
    return fig


def render(name: str, folder: str | Path, repository: str | Path, data: str | Path | None = None) -> Path:
    """Draw the figure `name` and write its PDF and PNG into `folder`."""
    if name not in FIGURES:
        raise ValueError(f"no figure {name!r} (one of {', '.join(FIGURES)})")
    entry = FIGURES[name]
    module = importlib.import_module(f"idtrack_reproducibility.paper.figures.{entry.module}")
    fig = module.draw(Path(repository), Path(data) if data else None)
    return style.save(fig, name, folder, entry.kind)
