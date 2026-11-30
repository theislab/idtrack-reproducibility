"""The first reference sheet of the figures' language: every glyph, the release axis with a path drawn on it, the
palette with its meanings, the marks, the weights of line, the sizes of type, and where hue fills (the grounds and
the ribbons), on one sheet of the text width. The objects and the forms of a panel are on the second sheet
(`sheet_objects`).

The release axis is the human one of the releases it shows: the years under it are the months Ensembl published those
releases (`idtrack.releases`) and its assemblies the ones IDTrack's organism table gives each release
(`idtrack.organisms`). The path drawn on it is a schematic (its identifiers are letters), not a record.
"""
from __future__ import annotations

from pathlib import Path

from idtrack_reproducibility.paper.figures import blank, style
from idtrack_reproducibility.paper.figures import draw as vocabulary

__all__ = ["draw"]

HEIGHT = 6.69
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
    "inferred": "a link through another database's identifier or a name",
    "assembly": "a step into another genome assembly",
    "swap": "a name passes from one gene to another",
    "answer": "the Ensembl identifier a path ends at",
    "answer_external": "another database's identifier answered",
    "none": "the path ends without an identifier",
}
"""What each glyph says, as the sheet's second line under its name."""
HUE_WORDS = {"ink": "ink", "history": "blue", "event": "orange", "external": "green", "handoff": "magenta"}
ROLES = {
    "history": "Ensembl's record: a recorded link of an identifier's history; an answer that rests on it",
    "event": "another gene: where an identifier or a name meets one; an answer on another gene",
    "external": "another database's identifier or a name (solid); a link through one (dashed, hatched)",
    "handoff": "a change of genome assembly",
}
GREYS = (("ink", style.INK, "text, a thread in focus, the answer"),
         ("secondary", style.SECONDARY, "ticks, notes, a thread of the context, a careful route"),
         ("muted", style.MUTED, "a route that reads no history, chance, anything unlinked"),
         ("hairline", style.HAIRLINE, "the one reference line"))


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
    style.letter(fig, letter, style.MARGIN, top)
    fig.text((0.17 + style.MARGIN) / style.WIDTH, top / fig.get_figheight(), title, fontsize=style.SIZE["title"],
             fontweight="bold", va="top", ha="left", color=style.INK)


def _glyphs(fig, top: float) -> float:
    _heading(fig, "a", "one glyph for each thing that can happen to an identifier", top)
    rows, row = 6, 0.2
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
    height = 1.0
    ax = blank(fig, 0.0, top - 0.2 - height, style.WIDTH, height, xlim=(0, style.WIDTH), ylim=(0, height))
    row = 0.182
    for i, (meaning, hue) in enumerate(style.HUES.items()):
        y = height - (i + 0.5) * row
        vocabulary.tinted(ax, 0.12, y - 0.07, 0.42, 0.14, meaning, ROLES[meaning])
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


def _marks(fig, top: float) -> float:
    face = style.face().removesuffix(" TT")
    _heading(fig, "d", f"marks, lines and type, in one face ({face}); a filled mark reads a list at its date", top)
    height = 0.8
    ax = blank(fig, 0.0, top - 0.2 - height, style.WIDTH, height, xlim=(0, style.WIDTH), ylim=(0, height))
    words = {"idtrack": "IDTrack", "careful": "a careful route", "usual": "the usual route", "chance": "chance",
             "other": "another route", "list": "a gene list (no route)"}
    for i, route in enumerate(style.MARKS):
        y = height - 0.07 - i * 0.132
        vocabulary.mark(ax, 0.16, y, route, True, 3.4)
        vocabulary.mark(ax, 0.28, y, route, False, 3.4)
        ax.text(0.38, y, words[route], fontsize=style.SIZE["note"], va="center", ha="left", color=style.SECONDARY)
    lines = (("a thread of the context", style.THREAD["context"], style.SECONDARY),
             ("a thread in focus", style.THREAD["focus"], style.INK),
             ("a path on a schematic axis", style.THREAD["path"], style.INK),
             ("a ribbon; a leading one", style.RIBBON["path"], style.HISTORY),
             ("axes and ticks", style.LINE, style.SECONDARY))
    for i, (name, lw, color) in enumerate(lines):
        y = height - 0.07 - i * 0.132
        ax.plot([1.72, 2.1], [y, y], color=color, linewidth=lw, solid_capstyle="butt")
        ax.text(2.18, y, f"{name}, {lw:g} pt" + (f"; {style.RIBBON['lead']:g} pt" if "ribbon" in name else ""),
                fontsize=style.SIZE["note"], va="center", ha="left", color=style.SECONDARY)
    ax.text(1.72, height - 0.07 - 5.4 * 0.132, "filled: the route reads the list at its date;\nopen: it does not",
            fontsize=style.SIZE["note"], va="center", ha="left", color=style.SECONDARY, linespacing=1.15)
    samples = (("a panel letter", style.LETTER, "bold"), ("a panel’s title", style.SIZE["title"], "bold"),
               ("an axis’s label", style.SIZE["label"], "normal"), ("a tick’s label", style.SIZE["tick"], "normal"),
               ("a note", style.SIZE["note"], "normal"), ("the smallest annotation", style.SIZE["small"], "normal"))
    for i, (name, size, weight) in enumerate(samples):
        y = height - 0.07 - i * 0.132
        ax.text(3.6, y, f"{name}, {size:g} pt", fontsize=size, fontweight=weight, va="center", ha="left",
                color=style.INK if weight == "bold" else style.SECONDARY)
    return top - 0.2 - height


def _grounds(fig, top: float) -> None:
    """The tints as grounds, and the ribbons: where hue fills."""
    _heading(fig, "e", "where hue fills: a tint is the ground of what its event happened to; a ribbon is the path "
                       "followed", top)
    height = 0.62
    ax = blank(fig, 0.0, top - 0.2 - height, style.WIDTH, height, xlim=(0, style.WIDTH), ylim=(0, height))
    grounds = (("record", "a new id in\nEnsembl’s record"), ("inferred", "a name, or another\ndatabase’s id"),
               ("another", "on another gene"), ("assembly", "another genome\nassembly"), ("grey", "no hue: a place,\nwhat is awaited"))
    for k, (meaning, words) in enumerate(grounds):
        x = 0.12 + k * 1.0
        vocabulary.tinted(ax, x, height - 0.3, 0.9, 0.27, meaning, words, rounding=0.03)
        ax.text(x + 0.06, height - 0.165, words, fontsize=style.SIZE["note"], va="center", ha="left",
                color=style.INK, linespacing=1.1)
    ax.text(0.12, height - 0.37, f"a ground stands {style.TINT_FLOOR:g} or more from white (OKLab x 100) and is never "
            "alone: a word or a mark on it says the same", fontsize=style.SIZE["note"], va="center", ha="left",
            color=style.SECONDARY)
    vocabulary.carried_key(ax, 0.12, 0.1, (("record", "Ensembl’s record"),
                                           ("inferred", "a name or another database’s\nidentifier; an inferred link"),
                                           ("another", "another gene"), ("assembly", "a change of genome\nassembly")),
                           (0.0, 1.2, 1.72, 1.02))


def draw(repository: Path, data: Path | None = None):
    """The sheet."""
    fig = style.figure(HEIGHT)
    title = blank(fig, 0.0, HEIGHT - 0.22, style.WIDTH, 0.2)
    title.text(style.MARGIN / style.WIDTH, 1.0,
               "the figures’ language: a release axis, a glyph for each event, four hues with one meaning each",
               fontsize=style.SIZE["title"], fontweight="bold", va="top", ha="left", color=style.INK)
    top = HEIGHT - 0.3
    top = _glyphs(fig, top) - 0.1
    top = _path(fig, top) - 0.2
    top = _palette(fig, top) - 0.02
    top = _marks(fig, top) - 0.08
    _grounds(fig, top)
    return fig
