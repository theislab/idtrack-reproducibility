"""Extended Data Figure 10 of the paper: the two halves side by side. Every accuracy of IDTrack that the paper states
and that has at least `values.SMALL` judged units in both halves, on the open half against the held-out half, read
from the table of the halves (`paper.halves`, `halves.FILE`, in this repository) and from the keys `halves.*`.

Panels: a, every compared accuracy as one point, open half against held-out half, on the whole scale; b and c, the
same points near one and near zero, enlarged; d, the held-out half less the open half of each, with its 95 % interval
(`halves.difference_*`), ordered, those whose interval excludes zero in ink (`differs`), with the count of them beside
the count expected by chance (`halves.differ`, `halves.compared`, `halves.expected`); e, the compared accuracies of
each experiment, one mark each, those that differ in ink.

Before the table exists the panels are their frames.
"""
from __future__ import annotations

import csv
import textwrap
from pathlib import Path

from matplotlib.patches import Rectangle

from idtrack_reproducibility.paper import halves
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources, framed

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "draw"]

HEIGHT = 5.36
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 5
"""The lettered panels, a to e."""
HEADLINE = "The two halves side by side: every accuracy of the call on the open half against the held-out half."

W = style.WIDTH
LEFT = style.MARGIN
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
    "authority_record": "symbols, by the committees’ records",
    "contests": "answers, by what decides them",
    "reliability": "answers where the record ends",
    "uc_lncrna": "names printed with their primers",
    "portal": "a portal’s pinned release",
    "survey": "gene lists dating themselves",
}
"""The words of each experiment, as the main figures name what it measures."""
OTHER = "other experiments"


def _records(repository: Path) -> list[dict[str, str]]:
    """The compared rows of the table of the halves: those with a difference (`differs` 0 or 1)."""
    path = Path(repository) / halves.FILE
    if not path.is_file():
        return []
    with open(path, newline="", encoding="utf-8") as fh:
        return [r for r in csv.DictReader(fh, delimiter="\t") if r["differs"] in ("0", "1")]


def _points(ax, rows: list[dict[str, str]], size: float = 2.8) -> None:
    """One point per accuracy, open half on x and held-out half on y; those that differ in ink, over the others."""
    for lead in (False, True):
        for r in rows:
            if (r["differs"] == "1") != lead:
                continue
            ax.plot([float(r["open_estimate"])], [float(r["sealed_estimate"])], marker="o", linestyle="none",
                    markersize=size if lead else size - 0.4, markeredgewidth=0.0, zorder=4 if lead else 3,
                    color=style.INK if lead else style.MUTED, clip_on=False)


def _scatter(fig, rows, left: float, bottom: float, size: float, limits: tuple[float, float],
             ticks: tuple[float, ...], labels: tuple[str, ...], axes_words: bool = True) -> None:
    ax = place(fig, left, bottom, size, size)
    ax.set_xlim(*limits)
    ax.set_ylim(*limits)
    ax.plot(limits, limits, color=style.HAIRLINE, linewidth=style.LINE, zorder=1)
    ax.set_xticks(ticks)
    ax.set_xticklabels(labels)
    ax.set_yticks(ticks)
    ax.set_yticklabels(labels)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    style.quiet(ax)
    if axes_words:
        ax.set_xlabel("open half", labelpad=2)
        ax.set_ylabel("held-out half", labelpad=2)
    shown = [r for r in rows if all(limits[0] <= float(r[c]) <= limits[1] for c in ("open_estimate",
                                                                                   "sealed_estimate"))]
    _points(ax, shown)


def _row1(fig, rows, top: float) -> float:
    """a, b, c: the points on the whole scale, near one and near zero."""
    size, small = 1.42, 1.0
    a_left, b_left, c_left = LEFT, 2.12, 3.62
    note = "each point one accuracy of IDTrack with at\nleast thirty items scored in each half; in ink,\nthe ones " \
           "that differ (d); hairline, equal halves"
    ya = D.heading(fig, "a", "every accuracy, open half against\nheld-out half", a_left, top, note)
    yb = D.heading(fig, "b", "near one, enlarged", b_left, top, "the accuracies at 90% or\nmore in both halves")
    yc = D.heading(fig, "c", "near zero, enlarged", c_left, top, "the shares and margins\nfrom −5% to 10%")
    plot_top = min(ya, yb, yc) - 0.08
    if not rows:
        framed(fig, a_left + 0.42, plot_top - size, size, size, "the table of the halves", "open half",
               "held-out half")
        return plot_top - size - 0.3
    _scatter(fig, rows, a_left + 0.42, plot_top - size, size, (-0.06, 1.0), (0.0, 0.5, 1.0), ("0", "50%", "100%"))
    _scatter(fig, rows, b_left + 0.4, plot_top - small, small, (0.9, 1.0), (0.9, 0.95, 1.0), ("90%", "95%", "100%"))
    _scatter(fig, rows, c_left + 0.4, plot_top - small, small, (-0.05, 0.1), (-0.05, 0.0, 0.05, 0.1),
             ("−5%", "0", "5%", "10%"))
    return plot_top - size - 0.28


def _row2(fig, src: Sources, rows, top: float) -> float:
    """d: each difference with its interval, ordered."""
    title = src.words("{halves.differ} of {halves.compared} differences exclude zero, where {halves.expected} "
                      "are expected by chance", bare="the differences between the halves")
    note = "\n".join(textwrap.wrap(
        "held-out half less open half, in points, with its 95% interval from the two halves’ own intervals, ordered; "
        "in ink, those whose interval excludes zero; a link of the network is held out when either of its proteins "
        f"is, so its two halves share proteins and its intervals are too narrow; intervals are cut at ±{REACH:.0f} "
        "points", 112))
    y = D.heading(fig, "d", title, LEFT, top, note)
    height = 0.95
    left, width = INDENT + 0.3, W - INDENT - 0.32
    if not rows:
        framed(fig, left, y - 0.06 - height, width, height, "the table of the halves", None, "points")
        return y - 0.06 - height - 0.1
    ax = place(fig, left, y - 0.06 - height, width, height)
    order = sorted(rows, key=lambda r: float(r["difference"]))
    ax.set_xlim(-1, len(order))
    ax.set_ylim(-REACH, REACH)
    ax.axhline(0.0, color=style.SECONDARY, linewidth=style.LINE, zorder=1)
    for k, r in enumerate(order):
        lead = r["differs"] == "1"
        lo, hi = (max(-REACH, min(REACH, 100 * float(r[c]))) for c in ("difference_low", "difference_high"))
        color = style.INK if lead else style.MUTED
        ax.plot([k, k], [lo, hi], color=color, linewidth=0.7 if lead else 0.5, zorder=3 if lead else 2,
                solid_capstyle="butt")
        ax.plot([k], [100 * float(r["difference"])], marker="o", markersize=2.4 if lead else 1.8, linestyle="none",
                markeredgewidth=0.0, color=color, zorder=4 if lead else 3)
    ax.set_xticks([])
    ax.set_yticks([-REACH, -4, 0, 4, REACH])
    ax.set_yticklabels([f"−{REACH:.0f}", "−4", "0", "+4", f"+{REACH:.0f}"])
    for side in ("top", "right", "bottom"):
        ax.spines[side].set_visible(False)
    style.quiet(ax)
    ax.set_ylabel("points", labelpad=2)
    ax.text(0.0, -0.06, "each accuracy, from the largest fall to the largest rise", transform=ax.transAxes,
            fontsize=style.SIZE["small"], color=style.SECONDARY, ha="left", va="top")
    return y - 0.06 - height - 0.16


def _row3(fig, rows, top: float) -> float:
    """e: the compared accuracies of each experiment, one mark each."""
    y = D.heading(fig, "e", "the accuracies compared, by experiment", LEFT, top,
                  "one square per accuracy; in ink, those that differ")
    groups: dict[str, list[bool]] = {}
    for r in rows:
        groups.setdefault(EXPERIMENTS.get(r["experiment"], OTHER), []).append(r["differs"] == "1")
    order = sorted(groups, key=lambda g: (-len(groups[g]), g))
    pitch, size, step = 0.072, 0.034, 0.045
    height = max(len(order), 1) * pitch + 0.02
    ax = blank(fig, 0.0, y - 0.04 - height, W, height, xlim=(0, W), ylim=(0, height))
    label_end, start = INDENT + 1.72, INDENT + 1.8
    for i, group in enumerate(order):
        yc = height - (i + 0.5) * pitch
        ax.text(label_end, yc, group, fontsize=style.SIZE["small"], color=style.INK, ha="right", va="center")
        marks = sorted(groups[group], reverse=True)
        for k, lead in enumerate(marks):
            ax.add_patch(Rectangle((start + k * step, yc - size / 2), size, size, linewidth=0.0, zorder=3,
                                   facecolor=style.INK if lead else style.SPINES[1]))
    return y - 0.04 - height


def draw(repository: Path, data: Path | None = None):
    """The sheet: three bands of panels, placed by hand in inches from the sheet's foot."""
    fig = style.figure(HEIGHT)
    src = Sources(repository, data)
    rows = _records(repository)
    top = HEIGHT - 0.04
    top = _row1(fig, rows, top) - GAP
    top = _row2(fig, src, rows, top) - GAP
    _row3(fig, rows, top)
    return fig
