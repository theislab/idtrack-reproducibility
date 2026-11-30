"""The second reference sheet of the figures' language: the objects and the forms. Things are objects and histories
are ribbons: a gene list is a page, a release a volume on the shelf, a date a stamp, an answer an open record; an
identifier's history is a ribbon on a lane, in the hue of what carries it. Every object and every form a panel may
take is drawn once, by the function that draws it in the figures (`draw`), on one sheet of the text width.

Everything on the sheet is a schematic: its identifiers are letters and its values are made for the drawing; the
shelf's years and assemblies alone are the human ones of the releases shown (IDTrack's own tables).
"""
from __future__ import annotations

from pathlib import Path

from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D

__all__ = ["draw"]

HEIGHT = 6.69
ORGANISM = "homo_sapiens"
FIRST, LAST = 96, 115
"""The releases of the sheet's shelf."""


def _heading(fig, letter: str, title: str, top: float) -> None:
    style.letter(fig, letter, style.MARGIN, top)
    fig.text((0.17 + style.MARGIN) / style.WIDTH, top / fig.get_figheight(), title, fontsize=style.SIZE["title"],
             fontweight="bold", va="top", ha="left", color=style.INK)


def _say(ax, x: float, y: float, text: str, size: str = "small", color: str = style.SECONDARY, ha: str = "left",
         va: str = "center", weight: str = "normal") -> None:
    ax.text(x, y, text, fontsize=style.SIZE[size], color=color, ha=ha, va=va, fontweight=weight, linespacing=1.1,
            zorder=8)


def _pages(fig, top: float) -> float:
    """A page, its rows, the join column, a ground under a row, a stamp."""
    _heading(fig, "a", "a gene list is a page; two pages are joined row by row; a date is a stamp", top)
    height = 0.86
    ax = blank(fig, 0.0, top - 0.18 - height, style.WIDTH, height, xlim=(0, style.WIDTH), ylim=(0, height))
    rows = (("identifier A", "name one", "name one", "right"), ("identifier B", "name two", "name 2", "lost"),
            ("identifier C", "name three", "name four", "another"), ("identifier D", "name four", "name three", "another"))
    width, x1, gap, foot, pitch = 1.2, 0.2, 0.5, 0.2, 0.085
    x2 = x1 + width + gap
    page_h = 0.2 + len(rows) * pitch + 0.04
    ys = [foot + page_h - 0.2 - (k + 0.5) * pitch for k in range(len(rows))]
    for x, column, words in ((x1, 1, "a list"), (x2, 2, "another list")):
        D.page(ax, x, foot, width, page_h)
        _say(ax, x + 0.05, foot + page_h - 0.07, words, "tick", style.INK, weight="bold")
        _say(ax, x + 0.05, foot + page_h - 0.15, "4 rows, no release stated")
        for k, row in enumerate(rows):
            if row[3] != "right":
                D.tinted(ax, x + 0.012, ys[k] - pitch / 2, width - 0.024, pitch,
                         "another" if row[3] == "another" else "external",
                         "the join’s arrow" if row[3] == "another" else "the name in bold", z=4)
            _say(ax, x + 0.05, ys[k], row[0])
            _say(ax, x + 0.68, ys[k], row[column], color=style.INK if row[3] != "right" else style.SECONDARY,
                 weight="bold" if row[3] != "right" else "normal")
    D.join(ax, x1 + width + 0.03, x2 - 0.03, ys, [r[3] for r in rows], [None, None, 3, 2])
    _say(ax, (x1 + width + x2) / 2, foot + page_h - 0.06, "by name\n1 of 4 meet", "note", style.INK, "center",
         weight="bold")
    D.stamp(ax, x2 + width - 0.2, foot - 0.09, "release 104", "2021", width=0.66, height=0.17, angle=-5)
    x = x2 + width + 0.3
    for k, (kind, words) in enumerate((("right", "the rows meet"), ("lost", "a row finds no partner"),
                                       ("another", "a row meets another gene’s row"))):
        y = foot + page_h - 0.1 - k * 0.14
        D.verdict(ax, kind, x, y, size=5.0)
        _say(ax, x + 0.1, y, words)
    _say(ax, x - 0.04, foot + page_h - 0.5, "a page: draw.page; its join: draw.join;\na ground under a row (a "
         "tint, never\nalone): draw.tinted; a stamp: draw.stamp", va="top")
    return top - 0.18 - height


def _shelf(fig, top: float):
    """The shelf, a list dating itself under it, and the lanes with the ribbons on the shelf's releases."""
    _heading(fig, "b", "a release is a volume on the shelf; a list dates itself; a history is a ribbon on a lane",
             top)
    height = 2.02
    ax = blank(fig, 0.0, top - 0.18 - height, style.WIDTH, height, xlim=(0, style.WIDTH), ylim=(0, height))
    years, first_name, changes = D.release_context(ORGANISM, list(range(FIRST, LAST + 1)))
    assemblies = {r: first_name for r in range(FIRST, LAST + 1)}
    board, tall = 1.5, 0.3
    centre = D.shelf(ax, 1.0, 3.7, board, FIRST, LAST, years, assemblies, height=tall,
                     raised={103: 0.06, 104: 0.06}, asked=LAST)

    def at(release: float) -> float:
        return centre[int(release)]

    half = centre[0] / 2
    x_end = at(LAST) + half
    _say(ax, 0.92, board + 0.15, "the shelf: draw.shelf\na volume: draw.volume", ha="right")
    _say(ax, x_end + 0.08, board + 0.2, "the release asked,\nin ink", color=style.INK)
    _say(ax, at(103) + half, board + tall + 0.13, "drawn out: the releases a list is dated to", ha="center")
    # a list dating itself
    xs = [at(r) for r in range(FIRST, LAST + 1)]
    values = [900, 700, 520, 380, 240, 110, 40, 0, 0, 60, 150, 260, 300, 420, 520, 610, 700, 760, 820, 900]
    D.dating_strip(ax, xs, values, board - 0.17, 0.1, max(values), 0.6 * centre[0], "none of 30,000 at 103–104")
    _say(ax, 0.92, board - 0.22, "ids not found (log):\ndraw.dating_strip", ha="right")
    # the lanes
    lanes = {"A": 1.02, "B": 0.84, "C": 0.66, "D": 0.48, "E": 0.3}
    for name, (a, b, born, ended) in {"A": (FIRST, LAST, False, False), "B": (FIRST, 109, False, False),
                                      "C": (100, LAST, True, False), "D": (FIRST, 110, False, True),
                                      "E": (FIRST, LAST, False, False)}.items():
        end = at(b) + half if name != "B" else at(109) - half
        D.lane(ax, at(a) - half, end, lanes[name], joints=[at(101) - half, at(107) - half] if name in "AE" else (),
               born=born, ended=ended)
        _say(ax, 0.92, lanes[name], f"gene id {name}", "note", style.INK, "right")
    D.bend(ax, at(109) - half, lanes["B"], at(110) + half, lanes["A"], color=style.LANE, width=style.RIBBON["lane"],
           z=2)
    # A: a name read at 104, carried by the record: the path the picture leads with
    D.ribbon(ax, [at(104)] * 2, [lanes["A"] + 0.012, lanes["A"] + 0.075], "inferred", "path", z=5)
    D.knot(ax, "inferred", at(104), lanes["A"] + 0.075, size=4.4, z=8)
    _say(ax, at(104) - 0.06, lanes["A"] + 0.07, "a name", "note", style.INK, "right")
    D.ribbon(ax, [at(104), x_end], [lanes["A"]] * 2, "record", "lead")
    D.knot(ax, "read", at(104), lanes["A"], size=6.4, z=9)
    D.knot(ax, "version", at(107) - half, lanes["A"], size=7.0, z=6)
    D.answer(ax, x_end, lanes["A"], "the gene", "its id")
    # B: an id that the record merges into A
    D.ribbon(ax, [at(104), at(109) - half], [lanes["B"]] * 2, "record", "path")
    D.bend(ax, at(109) - half, lanes["B"], at(110) + half, lanes["A"], "record", "path", z=4.2)
    D.knot(ax, "merge", at(110) + half, lanes["A"], size=6.6, z=7)
    D.knot(ax, "read", at(104), lanes["B"], size=5.8, z=9)
    _say(ax, at(105), lanes["B"] - 0.07, "two ids merge: the record carries the one to the other")
    # D to C: an id that ends, and an inferred link to the id its name goes on under
    D.ribbon(ax, [at(104), at(109)], [lanes["D"]] * 2, "record", "path")
    D.hop(ax, at(109), lanes["D"], at(110) + half, lanes["C"])
    D.ribbon(ax, [at(110) + half, x_end], [lanes["C"]] * 2, "record", "path")
    D.knot(ax, "read", at(104), lanes["D"], size=5.8, z=9)
    D.answer(ax, x_end, lanes["C"], "a gene", "its id")
    _say(ax, at(111) + 0.05, lanes["D"], "an inferred link")
    # E: an id that ends without a successor
    D.lane(ax, at(FIRST) - half, at(108) + half, lanes["E"], color=style.LANE, ended=True, z=2.2)
    ax.plot([at(108) + half + 0.03, x_end], [lanes["E"]] * 2, color=style.PAPER, linewidth=style.RIBBON["lane"] + 1,
            zorder=2.1, solid_capstyle="butt")
    D.ribbon(ax, [at(104), at(108) + half], [lanes["E"]] * 2, "record", "path")
    D.knot(ax, "retirement", at(108) + half, lanes["E"], size=6.6, z=7)
    D.knot(ax, "read", at(104), lanes["E"], size=5.8, z=9)
    _say(ax, at(108) + half + 0.07, lanes["E"], "ends: no successor")
    D.answer(ax, x_end, lanes["E"], None)
    ax.plot([at(104)] * 2, [lanes["E"], board - 0.03], color=style.SECONDARY, linewidth=style.LINE,
            dashes=(1.0, 1.6), zorder=1.6)
    for n, (x, y) in enumerate(((at(103) - 3 * half, board - 0.22), (at(104) + 0.14, lanes["A"]),
                                (at(112), lanes["A"]), (x_end + 0.82, lanes["A"])), start=1):
        D.numeral(ax, x, y, n)
    _say(ax, x_end + 0.08, 0.6, "a lane: draw.lane; a ribbon:\ndraw.ribbon, draw.bend, draw.hop;\nan "
         "answer: draw.answer", va="top")
    _say(ax, x_end + 0.08, 0.88, "a step: draw.numeral; the key\nunder the lanes: draw.carried_key")
    D.carried_key(ax, 0.07, 0.09, (("record", "Ensembl’s record"),
                                   ("inferred", "a name or another database’s\nidentifier; an inferred link"),
                                   ("another", "another gene"), ("assembly", "a change of genome\nassembly")),
                  (0.0, 1.2, 1.72, 1.02))
    return top - 0.18 - height


def _record(fig, top: float) -> float:
    """The open record, the four statements, a gene model with its molecules."""
    _heading(fig, "c", "an answer is an open record; it rests on statements; a gene model carries its molecules",
             top)
    height = 1.08
    ax = blank(fig, 0.0, top - 0.18 - height, style.WIDTH, height, xlim=(0, style.WIDTH), ylim=(0, height))
    cx, page_top = D.open_volume(ax, 0.1, 0.1, 1.5, 0.82)
    _say(ax, 0.16, page_top - 0.08, "release asked", va="center")
    _say(ax, 0.16, page_top - 0.23, "the gene", "title", style.INK, weight="bold")
    _say(ax, 0.16, page_top - 0.4, "its id\nits former name")
    _say(ax, cx + 0.06, page_top - 0.08, "this answer rests on")
    for k, (rests, words) in enumerate((("inferred", "a name"), ("record", "the record"))):
        y = page_top - 0.23 - k * 0.11
        D.ribbon(ax, [cx + 0.06, cx + 0.23], [y, y], rests, "path", z=5)
        _say(ax, cx + 0.29, y, words, color=style.INK)
    for k, words in enumerate(("its id elsewhere", "its transcript’s", "its protein’s")):
        y = page_top - 0.47 - k * 0.09
        D.knot(ax, "answer_external", cx + 0.09, y, size=4.6)
        _say(ax, cx + 0.15, y, words, color=style.INK)
    _say(ax, 0.1, 0.03, "draw.open_volume")
    # the four statements, large and as the label of a row
    x = 1.95
    _say(ax, x, height - 0.03, "the statements an answer can rest on\n(draw.statement): the old gene grey, "
         "the answer ink", va="top")
    for k, (kind, (words, _)) in enumerate(D.STATEMENTS.items()):
        y = height - 0.32 - k * 0.19
        D.statement(ax, kind, x + 0.2, y, size=1.0)
        D.statement(ax, kind, x + 0.56, y, size=0.62)
        _say(ax, x + 0.76, y, words.replace(" that was", "\nthat was"), "note", style.INK)
    # a gene model with its molecules
    gx = 3.98
    _say(ax, gx, height - 0.03 - 0.1, " ", va="top")
    exons_old = ((0, 900), (2600, 2900), (5200, 5500), (8200, 9400))
    exons_new = ((0, 900), (2600, 2900), (4100, 4300), (5200, 5500), (8200, 10000))
    D.gene_model(ax, gx, gx + 1.08, 0.56, 0, 9400, exons_old, "+", (0, 10400), color=style.MUTED, height=4.4)
    D.gene_model(ax, gx, gx + 1.08, 0.3, 0, 10000, exons_new, "+", (0, 10400), color=style.INK, height=4.4)
    beads, _ = D.molecules(ax, gx + 0.5, 0.68, 1700, 100, columns=12)
    _say(ax, gx + 0.5 + 0.33, 0.7, "1,700", color=style.INK)
    _say(ax, gx, 0.47, "an earlier release", va="center")
    _say(ax, gx, 0.21, "a later release", va="center")
    _say(ax, gx, 0.12, "draw.gene_model, to scale;\na bead: 100 molecules\n(draw.molecules)", va="top")
    return top - 0.18 - height


def _forms(fig, top: float) -> None:
    """The forms of a panel, each as a schematic without data."""
    _heading(fig, "d", "the forms of a panel (schematics, no data)", top)
    bottom, height = top - 1.62, 0.54
    ax = place(fig, 2.0, bottom + 0.78, 0.62, height)
    D.rows(ax, [
        D.Row("the usual route", "usual", 0.35, 0.06, dated=False, reading="today"),
        D.Row("a route that walks the record", "careful", 0.8, 0.12, dated=True, reading="dated", rests="record",
              statements=("record",), low=0.74, high=0.85),
        D.Row("IDTrack", "idtrack", 0.84, 0.12, dated=False, reading="every", bold=True,
              parts=((0.7, "record"), (0.14, "inferred")), statements=("record", "keys"), low=0.79, high=0.88)],
        limits=(0, 1), ticks=(0, 1), label_width=142, axis=False,
        columns={"value": (20, "right"), "harm": (44, "another\ngene")})
    D.fills(fig, 3.55, bottom + 1.42, (("record", "answers on Ensembl’s record"), ("inferred", "on an inferred link"),
                                      ("none", "a route that reads no history"),
                                      ("harm", "an answer on another gene")))
    fig.text(0.05 / style.WIDTH, (bottom + 0.7) / HEIGHT,
             "rows (draw.rows): before a label, the statements the route reads and the time it reads at; a bar’s fill "
             "is what its answers rest on;\nthe whisker, its interval; under the bar, the answers on another gene",
             fontsize=style.SIZE["small"], color=style.SECONDARY, va="top", ha="left", linespacing=1.1)
    low = bottom + 0.1
    ax = place(fig, 0.3, low, 1.3, 0.34)
    ax.set_ylim(-0.1, 2.2)
    ax.set_axis_off()
    scale = D.ground(ax, 100, 110, y=-0.1, organism=None, years=False, labels="none",
                     marked={104: "dated", 108: "stated"})
    D.tally(ax, scale, 0.0, {101: 1, 104: 2}, {102: 1, 104: 3, 105: 1}, 0.19)
    D.span(ax, scale, 102, 106, 1.6, color=style.MUTED, weight=0.7)
    D.mark(ax, scale.x(104), 1.6, "list", True, 3.0)
    ax.annotate("the ground: a list’s range and best\nrelease; a tally; a dated (ink) and a\nstated (open) volume",
                (scale.span[1], 1.1), xytext=(5, 0), textcoords="offset points", ha="left", va="center",
                fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False, linespacing=1.05)
    ax = place(fig, 3.05, low, 0.4, 0.34)
    D.series(ax, [0, 1, 2, 3], [0.7, 0.75, 0.72, 0.8], "idtrack", True, size=2.6)
    D.series(ax, [0, 1, 2, 3], [0.6, 0.5, 0.42, 0.35], "usual", False, size=2.6)
    ax.set_ylim(0, 1)
    ax.set_xticks([])
    ax.set_yticks([0, 1])
    ax.set_yticklabels(["0%", "100%"])
    style.quiet(ax)
    ax = blank(fig, 3.6, low, 0.9, 0.36, xlim=(0, 0.9), ylim=(0, 0.36))
    for i, row in enumerate((("right", "lost", "another"), ("right", "right", "another"),
                             ("right", "right", "right"))):
        ax.plot([0.02, 0.5], [0.3 - i * 0.11 - 0.055] * 2, color=style.HAIRLINE, linewidth=0.4)
        for j, kind in enumerate(row):
            D.verdict(ax, kind, 0.1 + j * 0.16, 0.3 - i * 0.11, size=4.6)
    ax.text(0.56, 0.18, "routes by\ncases:\ndraw.verdict", fontsize=style.SIZE["small"], color=style.SECONDARY,
            va="center", ha="left", linespacing=1.05)
    ax = place(fig, 4.6, low, 0.48, 0.34)
    ax.set_xticks([])
    ax.set_yticks([])
    D.awaiting(ax, "its\ntable")


def draw(repository: Path, data: Path | None = None):
    """The sheet."""
    fig = style.figure(HEIGHT)
    title = blank(fig, 0.0, HEIGHT - 0.22, style.WIDTH, 0.2)
    title.text(style.MARGIN / style.WIDTH, 1.0, "the figures’ language: things are objects, histories are ribbons",
               fontsize=style.SIZE["title"], fontweight="bold", va="top", ha="left", color=style.INK)
    top = HEIGHT - 0.3
    top = _pages(fig, top) - 0.06
    top = _shelf(fig, top) - 0.06
    top = _record(fig, top) - 0.06
    _forms(fig, top)
    return fig
