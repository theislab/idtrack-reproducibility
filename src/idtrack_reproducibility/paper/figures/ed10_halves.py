"""Extended Data Figure 10 of the paper: the two halves side by side. Every accuracy of IDTrack that the paper states
and that has at least `values.SMALL` judged units in both halves, on the open half against the held-out half, read
from the table of the halves (`paper.halves`, `halves.FILE`, in this repository; `panels.halves_records`) and from the
keys `halves.*`. The points and the ordered differences are the forms of `panels.halves_scatter` and
`panels.halves_differences`.

Panels: a, every compared accuracy as one point, open half against held-out half, on the whole scale; b and c, the
same points near one and near zero, enlarged; d, the held-out half less the open half of each, with its 95 % interval
(`halves.difference_*`), ordered, those whose interval excludes zero in ink (`differs`), an interval cut at the frame
ending in an arrowhead, with the count of them among the distinct rows beside one in twenty of the distinct
rows (`DISTINCT`, rows of the table of analyses made after the opening); e, the compared accuracies of each
experiment, one square each, those that differ in ink, and beside them each accuracy's difference as a point on one
axis of points.

Before the table exists the panels are their frames.
"""
from __future__ import annotations

import textwrap
from pathlib import Path

from matplotlib.patches import Rectangle

from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import (Sources, framed, halves_differences, halves_records,
                                                           halves_scatter)

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "draw"]

HEIGHT = 5.38
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 5
"""The lettered panels, a to e."""
HEADLINE = "The two halves side by side: every accuracy of IDTrack on the open half against the held-out half."

W = style.WIDTH
LEFT = style.MARGIN + 0.015  # no glyph within 0.04 in of the trim
INDENT = LEFT + 0.16
GAP = 0.1
"""The space between two bands of panels (in)."""
REACH = 8.0
"""The differences of panel d are drawn within plus and minus this many points; an interval that reaches further is
cut at the frame, and the note says so."""
EXPERIMENTS = {
    "crossmodal": "tables of other data types",
    "sequence": "answers, by the old gene’s sequence",
    "recount": "the same reads, recounted",
    "connected": "other databases’ identifiers",
    "tools": "retired ids, beside Ensembl’s service",
    "uc_gwas": "genes of association papers",
    "authority_record": "symbols, by the authorities’ records",
    "contests": "answers, by what decides them",
    "reliability": "answers where the record ends",
    "uc_lncrna": "names printed with their primers",
    "portal": "a portal’s pinned release",
    "survey": "gene lists dating themselves",
}
"""The words of each experiment, as the main figures name what it measures."""
OTHER = "other experiments"
DISTINCT = "after.halves.distinct"
"""The rows of the table of analyses made after the opening on the compared numbers counted once (a number that
stands under a second key is one number): `DISTINCT` itself the distinct ones of those compared, `_differ` those of
them whose interval excludes zero, `_one_in_twenty` a twentieth of the distinct ones."""
COUNTED = ("{aftk:" + DISTINCT + "_differ} of {aftn:" + DISTINCT + "_differ}† distinct rows exclude zero; one in "
           "twenty would be {aft:" + DISTINCT + "_one_in_twenty}")
"""Panel d's title: of the distinct rows, those whose interval excludes zero, beside one in twenty of them."""
WRAP = 27
"""Panel e sets at most this many squares on a line; a longer row goes on under itself."""
SWING = 5.0
"""Panel e's strips run from minus to plus this many points."""


def _row1(fig, rows, top: float) -> float:
    """a, b, c: the points on the whole scale, near one and near zero."""
    size = small = 1.15
    a_left, b_left, c_left = LEFT, 1.75, 3.45
    note = "one point per accuracy; in ink, those that\ndiffer (d); hairline: equal halves"
    ya = D.heading(fig, "a", "every accuracy of IDTrack lies\nnear the line of equal halves", a_left, top, note)
    yb = D.heading(fig, "b", "near one, enlarged", b_left, top, "the accuracies of 90% or\nmore in both halves")
    yc = D.heading(fig, "c", "near zero, enlarged", c_left, top, "the shares and margins\nfrom −5% to 10%")
    plot_top = min(ya, yb, yc) - 0.08
    if not rows:
        framed(fig, a_left + 0.42, plot_top - size, size, size, "the table of the halves", "open half",
               "held-out half")
        return plot_top - size - 0.3
    halves_scatter(fig, rows, a_left + 0.42, plot_top - size, size, (-0.06, 1.0), (0.0, 0.5, 1.0),
                   ("0", "50%", "100%"))
    halves_scatter(fig, rows, b_left + 0.42, plot_top - small, small, (0.9, 1.0), (0.9, 0.95, 1.0),
                   ("90%", "95%", "100%"))
    halves_scatter(fig, rows, c_left + 0.42, plot_top - small, small, (-0.05, 0.1), (-0.05, 0.0, 0.05, 0.1),
                   ("−5%", "0", "5%", "10%"))
    return plot_top - size - 0.28


def _row2(fig, src: Sources, rows, top: float) -> float:
    """d: each difference with its interval, ordered."""
    title = src.words(COUNTED, bare="the differences between the halves")
    note = "\n".join(textwrap.wrap(
        f"held-out half minus open half, in points, with its 95% interval (an arrowhead where it is cut at "
        f"±{REACH:.0f}); in ink, those whose interval excludes zero; " + src.words(
            "{aftn:" + DISTINCT + "} rows are drawn, {aftk:" + DISTINCT + "}† of them distinct; ", bare="")
        + "the rows share items", 125))
    y = D.heading(fig, "d", title, LEFT, top, note)
    height = 0.95
    left, width = INDENT + 0.3, W - INDENT - 0.35
    if not rows:
        framed(fig, left, y - 0.06 - height, width, height, "the table of the halves", None, "points")
        return y - 0.06 - height - 0.1
    ax = place(fig, left, y - 0.06 - height, width, height)
    halves_differences(ax, rows, REACH, cut=2.0)
    ax.text(0.0, -0.06, "each accuracy, from the largest fall to the largest rise", transform=ax.transAxes,
            fontsize=style.SIZE["small"], color=style.SECONDARY, ha="left", va="top")
    return y - 0.06 - height - 0.16


def _row3(fig, rows, top: float) -> float:
    """e: the compared accuracies of each experiment: at the left one square each (in ink, those whose interval
    excludes zero; at most `WRAP` on a line), at the right each accuracy's difference, the held-out half less the
    open half, as a point on one axis of points for all experiments (within `SWING`, a difference past it as an
    arrowhead at the strip's end; the intervals are panel d's)."""
    y = D.heading(fig, "e", "the accuracies compared, by experiment", LEFT, top,
                  "one square per accuracy and, at the right, its difference (an arrowhead where it lies past "
                  f"±{SWING:.0f}); in ink, those whose interval excludes zero")
    groups: dict[str, list[tuple[bool, float]]] = {}
    for r in rows:
        groups.setdefault(EXPERIMENTS.get(r["experiment"], OTHER), []).append(
            (r["differs"] == "1", 100 * float(r["difference"])))
    order = sorted(groups, key=lambda g: (-len(groups[g]), g))
    pitch, size, step = 0.09, 0.036, 0.047
    lines = {g: max(1, -(-len(groups[g]) // WRAP)) for g in order}
    head, foot = 0.1, 0.22
    height = sum(lines.values()) * pitch + head + foot
    ax = blank(fig, 0.0, y - 0.04 - height, W, height, xlim=(0, W), ylim=(0, height))
    label_end, start = INDENT + 1.72, INDENT + 1.8
    s0, s1 = start + WRAP * step + 0.3, W - 0.2      # the strips' axis, inches

    def at(points: float) -> float:
        return s0 + (min(max(points, -SWING), SWING) + SWING) / (2 * SWING) * (s1 - s0)

    ax.text((s0 + s1) / 2, height - 0.03, "held-out minus open, points", fontsize=style.SIZE["small"],
            color=style.SECONDARY, ha="center", va="center")
    ax.plot([at(0)] * 2, [foot - 0.02, height - head + 0.01], color=style.SECONDARY, linewidth=style.LINE, zorder=1)
    yy = height - head
    for group in order:
        yc = yy - pitch / 2
        ax.text(label_end, yc, group, fontsize=style.SIZE["small"], color=style.INK, ha="right", va="center")
        for k, (marked, _) in enumerate(sorted(groups[group], key=lambda m: not m[0])):
            ax.add_patch(Rectangle((start + (k % WRAP) * step, yc - (k // WRAP) * pitch - size / 2), size, size,
                                   linewidth=0.0, zorder=3, facecolor=style.INK if marked else style.SPINES[1]))
        ax.plot([s0, s1], [yc, yc], color=style.HAIRLINE, linewidth=0.4, zorder=0)
        for marked, points in sorted(groups[group]):
            # a difference past the strip's end stands at the end as an arrowhead that points on, as in panel d
            form = "o" if abs(points) <= SWING else ("<" if points < 0 else ">")
            ax.plot([at(points)], [yc], marker=form, markersize=2.4 if marked else 1.9, linestyle="none",
                    markeredgewidth=0.0, color=style.INK if marked else style.MUTED, zorder=4 if marked else 3,
                    clip_on=False)
        yy -= lines[group] * pitch
    ax.plot([s0, s1], [foot - 0.02] * 2, color=style.SECONDARY, linewidth=style.LINE)
    for v in (-4, -2, 0, 2, 4):
        ax.plot([at(v)] * 2, [foot - 0.02, foot - 0.045], color=style.SECONDARY, linewidth=style.LINE)
        ax.text(at(v), foot - 0.06, f"{v:+d}".replace("+0", "0").replace("-", "−"), fontsize=style.SIZE["small"],
                ha="center", va="top", color=style.SECONDARY)
    return y - 0.04 - height


def draw(repository: Path, data: Path | None = None):
    """The sheet: three bands of panels, placed by hand in inches from the sheet's foot."""
    fig = style.figure(HEIGHT)
    src = Sources(repository, data)
    rows = halves_records(repository)
    top = HEIGHT - 0.055
    top = _row1(fig, rows, top) - GAP
    top = _row2(fig, src, rows, top) - GAP
    _row3(fig, rows, top)
    return fig
