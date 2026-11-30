"""A draft panel, not a result of the paper: how often Ensembl's ID History Converter is right, by how many releases
an identifier is older than release 115 (family G's `results/g/main/all/by_distance.tsv`).

The ID History Converter is the one service of family G that is asked the question of history itself (an identifier
of an old release, to be followed to the current one). For each organism the panel draws its share of right answers
per band of distance (among the lines the truth decides: an undetermined line counts in n, not in the share), one
mark per organism, labelled at its last point. The title states the finding with the numbers of `numbers.py`
(`draft.distance.*`), so that the figure and the prose read the same values.
"""
from __future__ import annotations

import csv
from pathlib import Path

from idtrack_reproducibility.paper import numbers
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as vocabulary

__all__ = ["draw"]

HEIGHT = 2.4


def _bands(rows: list[dict[str, str]]) -> list[str]:
    """The bands of distance in their order (`0-0`, `1-5`, ..., `31+`)."""
    return sorted({r["distance"] for r in rows}, key=lambda b: int(b.split("-")[0].rstrip("+")))


def _band_label(band: str) -> str:
    lo, _, hi = band.partition("-")
    if band.endswith("+"):
        return "\u2265" + band[:-1]
    return lo if lo == hi else f"{lo}\u2013{hi}"


def _names() -> dict[str, str]:
    """Each organism's short name, as IDTrack declares it (`idtrack.organisms.ALIASES`)."""
    from idtrack.organisms import ALIASES

    return {organism: names[0] for organism, names in ALIASES.items()}


def draw(repository: Path, data: Path | None = None):
    """The draft panel, drawn from the stored table."""
    with open(repository / numbers.G_BY_DISTANCE, newline="", encoding="utf-8") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["subject"] == numbers.SERVICE]
    values = numbers.registry(repository, data)
    bands = _bands(rows)
    organisms = sorted({r["organism"] for r in rows})
    names = _names()
    by = {(r["organism"], r["distance"]): r for r in rows}

    fig = style.figure(HEIGHT)
    head = blank(fig, 0.0, HEIGHT - 0.3, style.WIDTH, 0.3)
    current = values["draft.distance.current.lowest"].plain
    oldest = values["draft.distance.oldest.range"].plain
    head.text(0.0, 1.0, f"the ID History Converter is right for {current} of current identifiers,\n"
                        f"and for {oldest} of those {_band_label(bands[-1])[1:]} or more releases old",
              fontsize=style.SIZE["title"], fontweight="bold", va="top", ha="left", color=style.INK,
              linespacing=1.25)

    ax = place(fig, 0.5, 0.6, 3.85, 1.38)
    xs = range(len(bands))
    ends = []
    # the last band each organism reaches, so that its label stands at its own last point
    order = sorted(organisms, key=lambda o: -float(by[(o, [b for b in bands if (o, b) in by][-1])]["rate"]))
    for k, organism in enumerate(order):
        present = [(i, b) for i, b in zip(xs, bands) if (organism, b) in by and by[(organism, b)]["rate"] != ""]
        dodge = (k - (len(order) - 1) / 2) * 0.07
        px = [i + dodge for i, _ in present]
        py = [100 * float(by[(organism, b)]["rate"]) for _, b in present]
        ax.plot(px, py, color=style.SECONDARY, linewidth=style.THREAD["context"], zorder=2)
        ax.plot(px, py, linestyle="none", marker=style.SERIES_MARKS[k], markersize=3.3,
                markerfacecolor=style.SECONDARY, markeredgecolor=style.PAPER, markeredgewidth=0.4, zorder=3)
        ends.append((px[-1], py[-1], names.get(organism, organism.replace("_", " ")), present[-1][1] == bands[-1]))
    ax.set_xlim(-0.35, len(bands) - 0.55)
    ax.set_ylim(50, 104)
    ax.set_yticks([50, 60, 70, 80, 90, 100])
    ax.set_yticklabels([f"{t}%" for t in (50, 60, 70, 80, 90, 100)])
    ax.set_xticks(list(xs))
    ax.set_xticklabels([_band_label(b) for b in bands])
    ax.set_xlabel("releases between the identifier's release and release 115")
    ax.set_ylabel("right answers")
    style.quiet(ax, reference=100)
    ax.spines["left"].set_bounds(50, 100)
    # a series that reaches the last band is labelled at its right; one that ends before it, above its last point
    vocabulary.direct_labels(ax, [(x, y, t) for x, y, t, last in ends if last], dx=6.0, gap=7.2)
    for x, y, text, last in ends:
        if not last:
            ax.annotate(text, (x, y), xytext=(0, 4.5), textcoords="offset points", ha="center", va="bottom",
                        fontsize=style.SIZE["label"], color=style.INK, annotation_clip=False)

    note = blank(fig, 0.0, 0.0, style.WIDTH, 0.22)
    n = values["draft.distance.n.range"].plain
    note.text(0.0, 0.0, f"Draft panel. Family G, identifiers of families A and A* asked of Ensembl's ID History "
                        f"Converter; n = {n} lines per point;\na share counts the lines the truth decides.",
              fontsize=style.SIZE["note"], color=style.SECONDARY, va="bottom", ha="left", linespacing=1.3)
    return fig

