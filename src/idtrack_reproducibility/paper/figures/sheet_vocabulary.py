"""The reference sheet of the figures' language: every glyph, the release axis with a path drawn on it, the palette
with its meanings, the marks, the weights of line and the sizes of type, on one sheet of the text width.

The release axis is the human one of the releases it shows: the years under it are the months Ensembl published those
releases (`idtrack.releases`) and its assemblies the ones IDTrack's organism table gives each release
(`idtrack.organisms`). The path drawn on it is a schematic (its identifiers are letters), not a record.
"""
from __future__ import annotations

from pathlib import Path

from idtrack_reproducibility.paper.figures import blank, style
from idtrack_reproducibility.paper.figures import draw as vocabulary

__all__ = ["draw"]

HEIGHT = 6.25
ORGANISM = "homo_sapiens"
SHOWN = (*range(48, 57), *range(74, 83), *range(94, 98), *range(113, 116))
"""The releases the axis of panel b shows: four stretches, so that it breaks three times and crosses two changes of
assembly."""

MEANINGS = {
    "read": "the identifier a path starts from",
    "version": "Ensembl records the identifier's next version",
    "replacement": "Ensembl carries the identifier to another one",
    "split": "one identifier becomes several",
    "merge": "several identifiers become one",
    "retirement": "Ensembl records that the identifier ends",
    "inferred": "a link through an external identifier or name",
    "assembly": "a step into another genome assembly",
    "swap": "a name passes from one gene to another",
    "answer": "the Ensembl identifier a path ends at",
    "answer_external": "another database's identifier answered",
    "none": "the path ends without an identifier",
}
"""What each glyph says, as the sheet's second line under its name."""
HUE_WORDS = {"ink": "ink", "history": "blue", "event": "orange", "external": "green", "handoff": "magenta"}
ROLES = {
    "history": "a recorded link of an identifier's history (Ensembl's record), a replacement among them",
    "event": "a split or a merge, and a name passed to another gene",
    "external": "an external identifier or name, and a link inferred through one",
    "handoff": "a change of genome assembly",
}
GREYS = (("ink", style.INK, "text, the path followed, exact matching"),
         ("secondary", style.SECONDARY, "ticks, notes, a thread of the context, other tools"),
         ("muted", style.MUTED, "chance, anything unlinked"), ("hairline", style.HAIRLINE, "the one reference line"))


def _axis_context():
    """The years of the releases shown, and the assemblies that begin within them, from IDTrack's own tables."""
    from idtrack import organisms, releases

    dates = releases.release_dates()
    years = {r: dates[r].year for r in SHOWN if r in dates}
    names, changes = {}, []
    for r in SHOWN:
        names[r] = organisms.assembly_name(ORGANISM, organisms.primary_assembly(ORGANISM, r))
    first = names[SHOWN[0]]
    for prev, r in zip(SHOWN, SHOWN[1:]):
        if names[r] != names[prev]:
            changes.append((r, names[r]))
    return years, first, changes


def _heading(fig, letter: str, title: str, top: float) -> None:
    style.letter(fig, letter, 0.0, top)
    fig.text(0.17 / style.WIDTH, top / fig.get_figheight(), title, fontsize=style.SIZE["title"],
             fontweight="bold", va="top", ha="left", color=style.INK)


def _glyphs(fig, top: float) -> float:
    _heading(fig, "a", "one glyph for each thing that can happen to an identifier", top)
    rows, row = 6, 0.235
    height = rows * row
    ax = blank(fig, 0.0, top - 0.2 - height, style.WIDTH, height, xlim=(0, style.WIDTH), ylim=(0, height))
    column = style.WIDTH / 2
    for i, kind in enumerate(vocabulary.GLYPHS):
        col, r = divmod(i, rows)
        x = 0.2 + col * column
        y = height - (r + 0.5) * row
        vocabulary.glyph(ax, kind, x, y)
        name, meaning = vocabulary.GLYPHS[kind]
        ax.text(x + 0.22, y + 0.012, name, fontsize=style.SIZE["label"], va="bottom", ha="left", color=style.INK)
        ax.text(x + 0.22, y - 0.012, f"{HUE_WORDS[meaning]}: {MEANINGS[kind]}", fontsize=style.SIZE["note"],
                va="top", ha="left", color=style.SECONDARY)
    return top - 0.2 - height


def _path(fig, top: float) -> float:
    _heading(fig, "b", "the release axis, and a path drawn on it (a schematic)", top)
    years, first, changes = _axis_context()
    scale = vocabulary.Releases(SHOWN)
    x0, x1 = scale.span
    height = 1.12
    ax = blank(fig, 0.55, top - 0.2 - height, style.WIDTH - 0.6, height, xlim=(x0 - 0.2, x1 + 0.3),
               ylim=(-0.62, 2.9))
    axis_y, lanes = 0.0, {"A": 2.15, "B": 1.4, "C": 0.72}
    vocabulary.release_axis(ax, scale, axis_y, years=years, assemblies=changes, top=2.6)
    ax.annotate(first, (x0, 2.6), xytext=(0, 1.2), textcoords="offset points", ha="left", va="bottom",
                fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
    # identifier A: asked at 48, a new version, two changes of assembly, then a split into A and B
    vocabulary.thread(ax, scale, 48, 79, lanes["A"], "path", label="identifier A")
    vocabulary.knot(ax, "read", scale.x(48), lanes["A"])
    vocabulary.version(ax, scale, 50, lanes["A"], ".2")
    for release, _ in changes:
        vocabulary.assembly_change(ax, scale, release, lanes["A"])
    split_x = vocabulary.split(ax, scale, 80, lanes["A"], [lanes["A"], lanes["B"]], weights=["context", "path"])
    vocabulary.thread(ax, scale, split_x + 0.75, scale.between(96), lanes["A"], "context", x_is_column=True)
    vocabulary.retirement(ax, scale, 96, lanes["A"])
    # identifier B: from the split on, a new version, joined by identifier C, answered at 115
    vocabulary.thread(ax, scale, split_x + 0.75, scale.x(115), lanes["B"], "path", x_is_column=True)
    ax.annotate("identifier B", (split_x + 0.75, lanes["B"]), xytext=(2, -3.5), textcoords="offset points",
                ha="left", va="top", fontsize=style.SIZE["tick"], color=style.INK, annotation_clip=False)
    vocabulary.version(ax, scale, 95, lanes["B"], ".2")
    vocabulary.thread(ax, scale, scale.x(74), scale.between(114) - 0.5, lanes["C"], "context", label="identifier C",
                      x_is_column=True)
    vocabulary.merge(ax, scale, 114, [lanes["C"]], lanes["B"], weights=["context"])
    vocabulary.knot(ax, "answer", scale.x(115), lanes["B"])
    ax.annotate("the answer", (scale.x(115), lanes["B"]), xytext=(2.5, 4.2), textcoords="offset points",
                ha="right", va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY,
                annotation_clip=False)
    return top - 0.2 - height


def _palette(fig, top: float) -> float:
    _heading(fig, "c", "four hues, each with one meaning, on warm greys; text is never coloured", top)
    height = 1.12
    ax = blank(fig, 0.0, top - 0.2 - height, style.WIDTH, height, xlim=(0, style.WIDTH), ylim=(0, height))
    row = 0.2
    for i, (meaning, hue) in enumerate(style.HUES.items()):
        y = height - (i + 0.5) * row
        ax.add_patch(_rect(0.12, y - 0.07, 0.42, 0.14, style.TINTS[meaning]))
        ax.plot([0.16, 0.5], [y, y], color=style.INK, linewidth=style.THREAD["focus"], solid_capstyle="butt")
        vocabulary.knot(ax, {"history": "version", "event": "split", "external": "inferred", "handoff": "assembly"}[meaning],
                  0.33, y, size=4.6)
        ax.text(0.62, y, f"{HUE_WORDS[meaning]} {hue}", fontsize=style.SIZE["label"], va="center", ha="left",
                color=style.INK)
        ax.text(1.45, y, ROLES[meaning], fontsize=style.SIZE["note"], va="center", ha="left", color=style.SECONDARY)
    for k, (name, color, role) in enumerate(GREYS):
        x = 0.12 + (k % 2) * 2.55
        y = height - (4.35 + 0.62 * (k // 2)) * row
        ax.add_patch(_rect(x, y - 0.05, 0.1, 0.1, color, edge=style.HAIRLINE if color == style.HAIRLINE else None))
        ax.text(x + 0.16, y, f"{name}: {role}", fontsize=style.SIZE["note"], va="center", ha="left",
                color=style.SECONDARY)
    return top - 0.2 - height


def _rect(x, y, w, h, color, edge=None):
    from matplotlib.patches import Rectangle

    return Rectangle((x, y), w, h, facecolor=color, edgecolor=edge or "none", linewidth=style.LINE if edge else 0,
                     zorder=1)


def _marks(fig, top: float) -> None:
    face = style.face().removesuffix(" TT")
    _heading(fig, "d", f"marks, lines and type, in one face ({face})", top)
    height = 0.82
    ax = blank(fig, 0.0, top - 0.2 - height, style.WIDTH, height, xlim=(0, style.WIDTH), ylim=(0, height))
    words = {"idtrack": "IDTrack", "service": "an Ensembl service", "exact": "exact matching", "chance": "chance",
             "other": "another tool"}
    for i, (route, mark) in enumerate(style.MARKS.items()):
        y = height - 0.08 - i * 0.15
        ax.plot([0.2], [y], marker=mark, markersize=3.6, markerfacecolor=style.SECONDARY,
                markeredgecolor=style.PAPER, markeredgewidth=0.4, linestyle="none")
        ax.text(0.32, y, words[route], fontsize=style.SIZE["note"], va="center", ha="left", color=style.SECONDARY)
    lines = (("a thread of the context", style.THREAD["context"], style.SECONDARY),
             ("a thread in focus", style.THREAD["focus"], style.INK),
             ("the path followed", style.THREAD["path"], style.INK), ("axes and ticks", style.LINE, style.SECONDARY))
    for i, (name, lw, color) in enumerate(lines):
        y = height - 0.08 - i * 0.15
        ax.plot([1.55, 1.95], [y, y], color=color, linewidth=lw, solid_capstyle="butt")
        ax.text(2.05, y, f"{name}, {lw:g} pt", fontsize=style.SIZE["note"], va="center", ha="left",
                color=style.SECONDARY)
    samples = (("a panel letter", style.LETTER, "bold"), ("a panel's title", style.SIZE["title"], "bold"),
               ("an axis's label", style.SIZE["label"], "normal"), ("a tick's label", style.SIZE["tick"], "normal"),
               ("a note", style.SIZE["note"], "normal"), ("the smallest annotation", style.SIZE["small"], "normal"))
    for i, (name, size, weight) in enumerate(samples):
        y = height - 0.08 - i * 0.132
        ax.text(3.45, y, f"{name}, {size:g} pt", fontsize=size, fontweight=weight, va="center", ha="left",
                color=style.INK if weight == "bold" else style.SECONDARY)


def draw(repository: Path, data: Path | None = None):
    """The sheet."""
    fig = style.figure(HEIGHT)
    title = blank(fig, 0.0, HEIGHT - 0.22, style.WIDTH, 0.2)
    title.text(0.0, 1.0, "the figures' language: a release axis, a thread for each identifier, a glyph for each event",
               fontsize=style.SIZE["title"], fontweight="bold", va="top", ha="left", color=style.INK)
    top = HEIGHT - 0.36
    top = _glyphs(fig, top) - 0.14
    top = _path(fig, top) - 0.16
    top = _palette(fig, top) - 0.12
    _marks(fig, top)
    return fig
