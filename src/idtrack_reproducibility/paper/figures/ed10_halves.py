"""Extended Data Figure 10 of the paper: the two halves side by side. Every share or margin that the paper states
and that has at least `values.SMALL` judged units in both halves, on the open half against the held-out half, read
from the table of the halves (`paper.halves`, `halves.FILE`, in this repository; `panels.halves_records`). The points
and the ordered differences are the forms of `panels.halves_scatter` and `panels.halves_differences`.

Panels: a, every compared row as one point, open half against held-out half, on the whole scale, on the line of
equal halves; b and c, the same points at 90% or more and around zero, enlarged; d, the held-out half less the open
half of each, with its 95 % interval, ordered, those whose interval excludes zero in black (`differs`), an interval
cut at the frame ending in an arrowhead; its title counts them among the distinct rows, and its note sets one in
twenty of the distinct rows beside the count (`DISTINCT`, rows of the table of analyses made after the opening); e,
the compared rows of each experiment, one row per experiment: one square each on one line, those that differ in
black, and beside them each one's difference as a point on one axis of points.

Before the table exists the panels are their frames.
"""
from __future__ import annotations

from pathlib import Path

from matplotlib.patches import Rectangle

from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import (Sources, framed, halves_differences, halves_records,
                                                           halves_scatter)

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "draw"]

HEIGHT = 5.76
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 5
"""The lettered panels, a to e."""
HEADLINE = "The two halves side by side: every accuracy of IDTrack on the open half against the held-out half."

W = style.WIDTH
EDGE = 0.045
"""The sheet's margin on every side: nothing nearer the trim."""
LEFT = EDGE
INDENT = 0.16
"""Where a panel's title stands right of its letter (`draw.heading`)."""
AXIS = 0.47
"""The room of a plot's tick labels and axis title, left of the plot (in)."""
SQUARE = 1.11
"""The side of the plots of panels a to c (in)."""
BETWEEN = 0.1
"""The space between two of the panels a to c (in)."""
GAP = 0.14
"""The space between two bands of panels (in)."""
REACH = 8.0
"""The differences of panel d are drawn within plus and minus this many points; an interval that reaches further is
cut at the frame, and the note says so."""
EXPERIMENTS = {
    "crossmodal": "tables of other data types",
    "sequence": "answers, by sequence alignment",
    "recount": "the same reads, recounted",
    "connected": "other databases’ identifiers",
    "tools": "retired gene ids, beside Ensembl’s service",
    "uc_gwas": "names in association papers",
    "authority_record": "symbols, by the authorities’ records",
    "contests": "answers, by kind of evidence",
    "reliability": "where Ensembl’s gene history ends",
    "uc_lncrna": "names printed with primers",
    "portal": "CELLxGENE Discover’s change of release",
    "survey": "the dating of gene lists",
}
"""The words of each experiment, as the main figures name what it measures."""
OTHER = "other experiments"
DISTINCT = "after.halves.distinct"
"""The rows of the table of analyses made after the opening on the compared numbers counted once (a number that
stands under a second key is one number): `DISTINCT` itself the distinct ones of those compared, `_differ` those of
them whose interval excludes zero, `_one_in_twenty` a twentieth of the distinct ones."""
COUNTED = ("the intervals of {aftk:" + DISTINCT + "_differ} of {aftn:" + DISTINCT + "_differ}† differences between "
           "the halves exclude zero")
"""Panel d's title: of the distinct rows, those whose interval excludes zero. The one dagger of the sheet stands
here."""
CHANCE = ("{aftn:" + DISTINCT + "} rows drawn, {aftk:" + DISTINCT + "} distinct (1 in 20: {aft:" + DISTINCT
          + "_one_in_twenty})")
"""Panel d's note on the count of its title: the rows drawn, the distinct ones among them, and one in twenty of the
distinct ones."""
SWING = 5.0
"""Panel e's strips run from minus to plus this many points."""
STRIP = 1.2
"""The least length of panel e's strips (in): the squares of the largest experiment take what the row leaves."""
STEP = 0.036
"""The most two squares of panel e stand apart (in); they stand closer where the largest experiment needs it, and
every experiment's squares are on one line."""
EVEN = 1.959964
"""Panel e's title says that the held-out value is the lower about as often as the higher only where the rows that
rose and those that fell differ by no more than this many standard deviations of a fair coin's count."""


def _heading(fig, letter: str, title: str, left: float, right: float, top: float, note: str | None = None) -> float:
    """A panel's heading (`draw.heading`) with its title and note broken to the panel's width."""
    width = right - left - INDENT
    return D.heading(fig, letter, D.wrap(fig, title, width, "title", bold=True, vector=True), left, top,
                     D.wrap(fig, note, width, "note", vector=True) if note else None, indent=INDENT)


def _row1(fig, rows, top: float) -> float:
    """a, b, c on one band, their plots of one size on one foot: the points on the whole scale, at 90% or more and
    around zero; the black points are keyed in panel a's empty corner. Returns the foot of the band."""
    pitch = AXIS + SQUARE + BETWEEN
    lefts = [LEFT + k * pitch for k in range(3)]
    heads = (("a", "every share and margin lies near the line of equal halves"),
             ("b", "enlarged, the shares of 90% or more still lie near the line"),
             ("c", "enlarged, so do the shares and margins from −5% to 10%"))
    feet = [_heading(fig, letter, title, left, left + pitch - BETWEEN, top)
            for (letter, title), left in zip(heads, lefts)]
    bottom = min(feet) - 0.1 - SQUARE
    scales = (((-0.06, 1.0), (0.0, 0.5, 1.0), ("0", "50%", "100%")),
              ((0.9, 1.0), (0.9, 0.95, 1.0), ("90%", "95%", "100%")),
              ((-0.05, 0.1), (-0.05, 0.0, 0.05, 0.1), ("−5%", "0", "5%", "10%")))
    for k, (left, (limits, ticks, labels)) in enumerate(zip(lefts, scales)):
        if not rows:
            framed(fig, left + AXIS, bottom, SQUARE, SQUARE, "the table of the halves", "open half", "held-out half")
            continue
        ax = halves_scatter(fig, rows, left + AXIS, bottom, SQUARE, limits, ticks, labels)
        if k == 0:  # the key of the black points, in the empty corner under the line
            ax.plot([0.56], [0.2], marker="o", markersize=2.8, markeredgewidth=0.0, color=style.INK,
                    linestyle="none", transform=ax.transAxes, zorder=5)
            ax.text(0.61, 0.2, "the halves\ndiffer (d)", transform=ax.transAxes, fontsize=style.SIZE["note"],
                    color=style.SECONDARY, ha="left", va="center", linespacing=1.1)
    return bottom - 0.3


def _row2(fig, src: Sources, rows, top: float) -> float:
    """d: each difference with its interval, ordered, across the sheet. Returns the foot of the panel."""
    note = (f"bar, the 95% interval; black, it excludes zero; arrowhead, cut at ±{REACH:.0f}; "
            + src.words(CHANCE, bare="")).rstrip("; ")
    y = _heading(fig, "d", src.words(COUNTED, bare="the differences between the halves"), LEFT, W - EDGE, top, note)
    height = 0.98
    left = LEFT + INDENT + 0.46
    width = W - EDGE - 0.02 - left
    bottom = y - 0.07 - height
    if not rows:
        framed(fig, left, bottom, width, height, "the table of the halves", None, "held-out minus\nopen, points")
        return bottom - 0.16
    ax = place(fig, left, bottom, width, height)
    halves_differences(ax, rows, REACH, cut=2.0)
    ax.set_ylabel("held-out minus\nopen, points", labelpad=2, linespacing=1.1)
    D.axis_title(ax, 0.5, -0.07, "each share or margin, from the largest fall to the largest rise",
                 transform=ax.transAxes)
    return bottom - 0.16


def _balanced(rows) -> bool:
    """Whether the held-out value is the lower about as often as the higher: the rows that rose and those that fell
    differ by no more than `EVEN` standard deviations of a fair coin's count."""
    up = sum(float(r["difference"]) > 0 for r in rows)
    down = sum(float(r["difference"]) < 0 for r in rows)
    return bool(up + down) and abs(up - down) <= EVEN * (up + down) ** 0.5


def _row3(fig, rows, top: float) -> float:
    """e: the compared rows of each experiment, one row per experiment: its words, one square per share or margin on
    one line (in black, those whose interval excludes zero, first), and each one's difference, the held-out half
    less the open half, as a point on one axis of points for all experiments (within `SWING`, a difference past it
    as an arrowhead at the strip's end; the intervals are panel d's). The squares stand `STEP` apart, or closer
    where the largest experiment needs it to stay on its line. Returns the foot of the panel."""
    title = ("across the experiments, the held-out value is the lower about as often as the higher"
             if rows and _balanced(rows) else "the differences between the halves, by experiment")
    y = _heading(fig, "e", title, LEFT, W - EDGE, top,
                 "1 square and 1 point per share or margin; black, the interval excludes zero (d); arrowhead, past "
                 f"±{SWING:.0f}")
    groups: dict[str, list[tuple[bool, float]]] = {}
    for r in rows:
        groups.setdefault(EXPERIMENTS.get(r["experiment"], OTHER), []).append(
            (r["differs"] == "1", 100 * float(r["difference"])))
    order = sorted(groups, key=lambda g: (-len(groups[g]), g))
    pitch, head, foot = 0.116, 0.15, 0.2
    height = max(len(order), 1) * pitch + head + foot
    ax = blank(fig, 0.0, y - 0.03 - height, W, height, xlim=(0, W), ylim=(0, height))
    words = max([D.measure(fig, g, "label", vector=True) for g in order] or [0.0])
    label_end = LEFT + INDENT + words         # the right edge of an experiment's words
    start = label_end + 0.07                  # the first square
    s1 = W - EDGE - 0.1                       # the strips' axis, inches: its right end
    most = max([len(groups[g]) for g in order] or [1])
    step = min(STEP, (s1 - STRIP - 0.22 - start) / most)
    if step < 0.02:
        raise ValueError(f"{most} squares do not fit one line beside the experiment's words")
    size = 0.76 * step
    s0 = start + most * step + 0.22

    def at(points: float) -> float:
        return s0 + (min(max(points, -SWING), SWING) + SWING) / (2 * SWING) * (s1 - s0)

    ax.text((s0 + s1) / 2, height - head / 2, "held-out minus open half, points", fontsize=style.SIZE["small"],
            color=style.SECONDARY, ha="center", va="center")
    base = foot - 0.03
    ax.plot([at(0)] * 2, [base, height - head], color=style.SECONDARY, linewidth=style.LINE, zorder=1)
    yy = height - head
    for group in order:
        yc = yy - pitch / 2
        ax.text(label_end, yc, group, fontsize=style.SIZE["label"], color=style.INK, ha="right",
                va="center_baseline")
        for k, (marked, _) in enumerate(sorted(groups[group], key=lambda m: not m[0])):
            ax.add_patch(Rectangle((start + k * step, yc - size / 2), size, size, linewidth=0.0, zorder=3,
                                   facecolor=style.INK if marked else style.SPINES[1]))
        ax.plot([s0, s1], [yc, yc], color=style.HAIRLINE, linewidth=0.4, zorder=0)
        for marked, points in sorted(groups[group]):
            # a difference past the strip's end stands at the end as an arrowhead that points on, as in panel d
            form = "o" if abs(points) <= SWING else ("<" if points < 0 else ">")
            ax.plot([at(points)], [yc], marker=form, markersize=2.9 if marked else 2.2, linestyle="none",
                    markeredgewidth=0.0, color=style.INK if marked else style.MUTED, zorder=4 if marked else 3,
                    clip_on=False)
        yy -= pitch
    ax.plot([s0, s1], [base] * 2, color=style.SECONDARY, linewidth=style.LINE)
    for v in (-4, -2, 0, 2, 4):
        ax.plot([at(v)] * 2, [base, base - 0.025], color=style.SECONDARY, linewidth=style.LINE)
        ax.text(at(v), base - 0.04, f"{v:+d}".replace("+0", "0").replace("-", "−"), fontsize=style.SIZE["tick"],
                ha="center", va="top", color=style.SECONDARY)
    return y - 0.03 - height


@style.printed
def draw(repository: Path, data: Path | None = None):
    """The sheet: three bands of panels, placed by hand in inches from the sheet's foot, each under the one above
    it."""
    fig = style.figure(HEIGHT)
    fig.canvas.draw()  # a renderer, for the widths of words
    src = Sources(repository, data)
    rows = halves_records(repository)
    top = HEIGHT - 0.055
    top = _row1(fig, rows, top) - GAP
    top = _row2(fig, src, rows, top) - GAP
    foot = _row3(fig, rows, top)
    if foot < 0.0:
        raise ValueError(f"the sheet is {-foot:.2f} in too short for its panels")
    return fig
