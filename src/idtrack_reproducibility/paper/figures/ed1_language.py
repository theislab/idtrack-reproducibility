"""Extended Data Figure 1 of the paper: how to read the figures. One sheet teaches the language the eight main
figures are drawn in, and only that: every glyph, hue, mark, object and form of a panel that they use, drawn by the
functions that draw it there (`draw`, `panels`), and nothing they do not use.

Everything on the sheet is a schematic: its genes are letters and its bars, points and lines are made for the
drawing; it prints no result. The releases and years of the shelf are the human releases as IDTrack's own table
dates them (`idtrack.releases`), with the change of genome assembly that IDTrack's organism table gives
(`draw.release_context`).

Panels: a, an identifier's history drawn on the shelf of releases (the glyphs of what happens to an identifier, the
lanes and ribbons, a list dating itself, the release asked); b, the four hues and the greys with the forms each takes
in a drawing and in a panel of data; c, the objects (a page and its join, a stamp, a volume, the open record, a card,
the four statements and their ties, a gene model with its molecules, the mark of a list); d, the marks of the
routes, the fill of a bar, the verdicts and the units; e, the forms of a panel; f, how a panel's words are read.
"""
from __future__ import annotations

from pathlib import Path

from matplotlib.patches import Polygon, Rectangle

from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "draw"]

HEIGHT = 6.69
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 6
"""The lettered panels, a to f."""
HEADLINE = "How to read the figures: the hues, the marks, the objects and the forms of a panel."

W = style.WIDTH
LEFT = style.MARGIN
ORGANISM = "homo_sapiens"
FIRST, LAST = 74, 95
"""The releases of the shelf of panel a: a stretch of the human releases that crosses a change of assembly."""
DATED = (78, 79)
"""The releases the schematic list of panel a is dated to (drawn out of the shelf)."""
TEXT = {"ha": "left", "va": "center", "linespacing": 1.12}


def _say(ax, x: float, y: float, text: str, size: str = "small", color: str = style.SECONDARY, z: float = 8,
         **kw) -> None:
    """Words on a blank axis in inches."""
    opts = {**TEXT, **kw}
    ax.text(x, y, text, fontsize=style.SIZE[size], color=color, zorder=z, **opts)


def _canvas(fig, top: float, height: float):
    """A blank axis in inches, the sheet's width, from `top` down `height`."""
    return blank(fig, 0.0, top - height, W, height, xlim=(0, W), ylim=(0, height))


def _tie(ax, x: float, y0: float, y1: float, size: float = 5.0, z: float = 7) -> None:
    """A tie in a drawing (Fig. 1): the squares of the genes it names, joined by a line in ink."""
    ax.plot([x, x], [y0, y1], color=style.INK, linewidth=0.9, zorder=z - 0.5, solid_capstyle="butt")
    for y in (y0, y1):
        D.knot(ax, "answer", x, y, size=size, z=z)


def _half(ax, x: float, y: float, size: float, fill: str = style.INK) -> None:
    """A tie as a unit or the end of a bar (Figs. 4e, 6e, 6h): a square open in ink, its lower left half filled."""
    h = size / 2
    ax.add_patch(Rectangle((x - h, y - h), size, size, facecolor=style.PAPER, edgecolor=fill, linewidth=0.5,
                           zorder=3))
    ax.add_patch(Polygon([(x - h, y - h), (x + h, y - h), (x - h, y + h)], closed=True, facecolor=fill,
                         edgecolor="none", zorder=3.1))


def _unit(ax, x: float, y: float, size: float, face: str, edge: str | None = None) -> None:
    ax.add_patch(Rectangle((x - size / 2, y - size / 2), size, size, facecolor=face, edgecolor=edge or face,
                           linewidth=0.5 if edge else 0.0, zorder=3))


# ---- a: the shelf and the lanes -----------------------------------------------------------------------------------


def _history(fig, top: float) -> float:
    title = "an identifier’s history is a ribbon on its lane, along the shelf of Ensembl’s releases"
    y = D.heading(fig, "a", title, LEFT, top, "a schematic: genes are letters; the releases and years are Ensembl’s")
    height = 1.62
    ax = _canvas(fig, y - 0.02, height)
    years, first_name, changes = D.release_context(ORGANISM, list(range(FIRST, LAST + 1)))
    assemblies = {}
    name = first_name
    for r in range(FIRST, LAST + 1):
        for at_release, new in changes:
            if r == at_release:
                name = new
        assemblies[r] = name
    left, right = 1.02, 3.52
    board = height - 0.36
    centre = D.shelf(ax, left, right, board, FIRST, LAST, years, assemblies, height=0.23,
                     raised={r: 0.04 for r in DATED}, asked=LAST)
    from idtrack_reproducibility.paper.figures.panels import Columns

    at = Columns(centre)
    x_end = at.end(LAST)
    _say(ax, x_end + 0.08, board + 0.17, "the release asked, in ink;\ndrawn out: the releases\nthe list is dated to")
    plate = at.plates[changes[0][0]] if changes else None
    # the list as a page, its stamp, and its dating strip under the shelf
    rows = (("id 1", "name 1"), ("id 2", "name 2"), ("id 3", "name 3"))
    D.listing(ax, 0.06, board - 0.06, 0.66, "a gene list", None, rows, pitch=0.058, top=0.12, foot=0.03,
              split=0.34)
    D.stamp(ax, 0.66, board - 0.05, f"release {DATED[0]}–{DATED[1]}", str(years[DATED[1]]), width=0.6, height=0.16,
            angle=-5)
    D.numeral(ax, 0.32, board - 0.05, 1)
    strip = board - 0.205
    xs = [at(r) for r in range(FIRST, LAST + 1)]
    profile = {r: 0 for r in DATED}
    values = [profile.get(r, 10 ** (0.9 + 0.22 * abs(r - 78.5))) for r in range(FIRST, LAST + 1)]
    D.dating_strip(ax, xs, values, strip, 0.075, max(values), 0.62 * at.half * 2)
    _say(ax, x_end + 0.08, strip + 0.035, "the list dates itself: at the gap\nevery id is found (bars: ids not\n"
         "found, logarithmic)")
    # the lanes
    pitch = 0.098
    y0 = strip - 0.1
    lanes = {k: y0 - i * pitch for i, k in enumerate("ABDEFGHX")}
    spans = {"A": (FIRST, LAST), "B": (FIRST, 87), "D": (FIRST, 83), "E": (FIRST, 86), "F": (87, LAST),
             "G": (FIRST, LAST), "H": (77, LAST), "X": (FIRST, LAST)}
    for gene, (a, b) in spans.items():
        D.lane(ax, at(a) - at.half, at.end(b), lanes[gene], joints=[at.step(85)] if gene == "A" else (),
               born=a > FIRST, ended=b < LAST)
    read = at(DATED[1])
    words = {"A": "one gene, two names", "B": "two ids merge", "D": "an id ends", "E": "a new id, same name",
             "G": "one name, two genes", "X": "another database"}
    for gene, text in words.items():
        _say(ax, 0.97, lanes[gene], text, "note", style.INK, ha="right")
    # A: read by its name at the list's release, a new version, carried to the release asked (the lead)
    D.ribbon(ax, [read, x_end], [lanes["A"]] * 2, "record", "lead", z=4)
    D.ribbon(ax, [read, read], [lanes["A"] + 0.012, lanes["A"] + 0.072], "inferred", "lane", z=5)
    D.knot(ax, "inferred", read, lanes["A"] + 0.072, size=4.4, z=8)
    D.knot(ax, "read", read, lanes["A"], size=6.6, z=9)
    D.knot(ax, "version", at.step(85), lanes["A"], size=8.0, z=6)
    _say(ax, read + 0.045, lanes["A"] + 0.07, "read by its name")
    _say(ax, at.step(85) + 0.04, lanes["A"] + 0.055, "a new version")
    D.numeral(ax, read, lanes["A"], 2, dx=-9.5)
    D.numeral(ax, at(91), lanes["A"], 3)
    # B: read by its id, carried by the record into A: a merge
    D.ribbon(ax, [read, at.step(88) - 2.2 * at.half], [lanes["B"]] * 2, "record", "path", z=4)
    D.bend(ax, at.step(88) - 2.2 * at.half, lanes["B"], at.step(88) + at.half, lanes["A"], "record", "path", z=4.2)
    D.knot(ax, "merge", at.step(88) + at.half, lanes["A"], size=6.6, z=7)
    D.knot(ax, "read", read, lanes["B"], size=6.0, z=9)
    _say(ax, at.step(88) + 0.1, lanes["B"] - 0.005, "merged into A: the record carries the id to another gene")
    # D: the record ends
    stop = at.end(83)
    D.ribbon(ax, [read, stop], [lanes["D"]] * 2, "record", "path", z=4)
    D.knot(ax, "read", read, lanes["D"], size=6.0, z=9)
    D.knot(ax, "retirement", stop, lanes["D"], size=7.0, z=7)
    _say(ax, stop + 0.06, lanes["D"], "ends: no successor recorded")
    # E to F: an inferred link through the name, to a new id
    hop_at = at(87)
    D.ribbon(ax, [read, hop_at - 2.6 * at.half], [lanes["E"]] * 2, "record", "path", z=4)
    D.hop(ax, hop_at - 2.6 * at.half, lanes["E"], hop_at + 0.6 * at.half, lanes["F"], "path")
    D.ribbon(ax, [hop_at + 0.6 * at.half, x_end], [lanes["F"]] * 2, "record", "path", z=4)
    D.knot(ax, "read", read, lanes["E"], size=6.0, z=9)
    _say(ax, hop_at + 0.12, lanes["E"] + 0.005, "an inferred link through the name: a dashed green ribbon")
    # G and H: one name on two genes; the name passes from G to H; the answer is a tie
    swap = at.step(90)
    D.ribbon(ax, [read, x_end], [lanes["G"]] * 2, "record", "path", z=4)
    D.ribbon(ax, [swap + 0.05, x_end], [lanes["H"]] * 2, "record", "path", z=4)
    D.ribbon(ax, [read, read], [lanes["G"] + 0.012, lanes["G"] + 0.066], "inferred", "lane", z=5)
    D.knot(ax, "inferred", read, lanes["G"] + 0.066, size=4.4, z=8)
    D.knot(ax, "read", read, lanes["G"], size=6.0, z=9)
    ax.annotate("", (swap + 0.05, lanes["H"] + 0.012), (swap - 0.12, lanes["G"] - 0.012),
                arrowprops={"arrowstyle": "-|>", "color": style.EVENT, "lw": 0.9, "mutation_scale": 5,
                            "shrinkA": 0, "shrinkB": 0, "connectionstyle": "arc3,rad=-0.25"}, zorder=7)
    _say(ax, swap - 0.16, lanes["G"] - 0.05, "the name passes to another gene", ha="right")
    # X: an identifier of another database, read through its protein and transcript to its gene
    attach = at(84)
    ax.plot([at(FIRST) - at.half, attach], [lanes["X"] + 0.05] * 2, color=style.EXTERNAL, linewidth=0.7,
            zorder=4, solid_capstyle="butt")
    D.knot(ax, "answer_external", attach, lanes["X"] + 0.05, size=4.6, z=8)
    ax.plot([attach, attach], [lanes["X"] + 0.05, lanes["X"]], color=style.EXTERNAL, linewidth=0.6, zorder=4)
    D.ribbon(ax, [attach, x_end], [lanes["X"]] * 2, "record", "path", z=4)
    D.knot(ax, "read", attach, lanes["X"], size=6.0, z=9)
    _say(ax, attach + 0.05, lanes["X"] + 0.05, "an accession, attached until 84 and in no table of 95")
    # the seam of the change of assembly down the lanes
    if plate is not None:
        ax.plot([plate, plate], [lanes["X"] - 0.05, board], color=style.HANDOFF, linewidth=0.6, zorder=3.5,
                dashes=(0.8, 1.2))
    # the answers at the release asked
    D.answer(ax, x_end, lanes["A"], "gene A", "its id", size=6.4)
    D.numeral(ax, x_end, lanes["A"], 4, dx=60)
    D.answer(ax, x_end, lanes["D"], None, size=6.0)
    D.answer(ax, x_end, lanes["F"], "gene F", "a new id", size=6.0)
    _tie(ax, x_end + 0.001, lanes["H"], lanes["G"], size=6.0)
    _say(ax, x_end + 0.08, (lanes["G"] + lanes["H"]) / 2, "a tie: genes G and H, both kept", "tick", style.INK)
    D.answer(ax, x_end, lanes["X"], "gene X", "its id", size=6.0)
    # the two guides: what exists, and what neither does
    column = at(92)
    ax.add_patch(Rectangle((column - at.half, lanes["X"] - 0.06), 2 * at.half, strip - 0.01 - lanes["X"] + 0.06,
                           facecolor=style.BAND, edgecolor="none", zorder=1))
    base = lanes["X"] - 0.11
    _say(ax, at(FIRST) - at.half, base, "an identifier history: one database through its releases", style="italic")
    _say(ax, column + at.half + 0.04, base, "a conversion table: two databases at one release", style="italic")
    _say(ax, 0.06, base - 0.1, "steps:  1 date the list   2 read each row at that date   3 follow its gene   "
         "4 answer, with what the answer rests on", "small", style.INK)
    return y - 0.02 - height


# ---- b: the hues ---------------------------------------------------------------------------------------------------


def _hues(fig, top: float) -> float:
    y = D.heading(fig, "b", "four hues, each with one meaning, on greys; text is never coloured", LEFT, top)
    pitch = 0.16
    height = 5 * pitch + 0.02
    ax = _canvas(fig, y - 0.01, height)
    rows = (
        ("blue", style.HISTORY, "Ensembl’s record: a recorded link, a path the\nrecord carries, an answer that rests on it"),
        ("green", style.EXTERNAL, "another database’s identifier or a name (solid);\na link inferred through one "
                                  "(dashed, hatched)"),
        ("orange", style.EVENT, "another gene: where an identifier or a name\nmeets one; an answer on another gene"),
        ("magenta", style.HANDOFF, "a change of genome assembly"),
        ("greys", style.SECONDARY, "no hue: text; a route that reads no history;\nwhat a route does not place"),
    )
    x_draw = 2.72
    for k, (word, colour, meaning) in enumerate(rows):
        yc = height - (k + 0.5) * pitch
        if word == "greys":
            for j, g in enumerate((style.INK, style.SECONDARY, style.MUTED, style.LANE)):
                ax.add_patch(Rectangle((0.1 + j * 0.045, yc - 0.03), 0.04, 0.06, facecolor=g, edgecolor="none"))
        else:
            ax.add_patch(Rectangle((0.1, yc - 0.03), 0.17, 0.06, facecolor=colour, edgecolor="none"))
        _say(ax, 0.33, yc, word, "label", style.INK)
        _say(ax, 0.86, yc, meaning, "note")
        x = x_draw
        if word == "blue":
            D.ribbon(ax, [x, x + 0.3], [yc, yc], "record", "path")
            D.knot(ax, "version", x + 0.15, yc, size=6.2, z=7)
            _say(ax, x + 0.34, yc, "a ribbon, a new version")
            x += 1.03
            ax.add_patch(Rectangle((x, yc - 0.028), 0.28, 0.056, facecolor=style.LANE, edgecolor="none"))
            ax.add_patch(Rectangle((x, yc - 0.028), 0.2, 0.056, facecolor=style.HISTORY, edgecolor="none"))
            _say(ax, x + 0.32, yc, "a bar")
            x += 0.56
            D.tinted(ax, x, yc - 0.045, 0.6, 0.09, "record", "a new id", rounding=0.02)
            _say(ax, x + 0.04, yc, "a new id", color=style.INK)
        elif word == "green":
            D.knot(ax, "answer_external", x + 0.03, yc, size=4.8)
            _say(ax, x + 0.08, yc, "an id")
            D.knot(ax, "inferred", x + 0.3, yc, size=4.8)
            _say(ax, x + 0.35, yc, "a name")
            x += 0.62
            D.hop(ax, x, yc + 0.025, x + 0.3, yc - 0.025, "path", size=4.2)
            _say(ax, x + 0.36, yc, "an inferred link")
            x += 0.97
            ax.add_patch(Rectangle((x, yc - 0.028), 0.28, 0.056, facecolor=style.LANE, edgecolor="none"))
            ax.add_patch(Rectangle((x, yc - 0.028), 0.2, 0.056, facecolor=style.ground("inferred"),
                                   edgecolor=style.EXTERNAL, hatch="//////", linewidth=0.5))
            _say(ax, x + 0.32, yc, "a bar")
            x += 0.56
            D.tinted(ax, x, yc - 0.045, 0.6, 0.09, "inferred", "a name", rounding=0.02)
            _say(ax, x + 0.04, yc, "a name", color=style.INK)
        elif word == "orange":
            D.knot(ax, "merge", x + 0.03, yc, size=6.0)
            ax.annotate("", (x + 0.3, yc - 0.03), (x + 0.12, yc + 0.03),
                        arrowprops={"arrowstyle": "-|>", "color": style.EVENT, "lw": 0.9, "mutation_scale": 5,
                                    "shrinkA": 0, "shrinkB": 0, "connectionstyle": "arc3,rad=-0.3"})
            _say(ax, x + 0.35, yc, "a merge; a name passed on")
            x += 1.03
            ax.add_patch(Rectangle((x, yc - 0.006), 0.28, 0.046, facecolor=style.LANE, edgecolor="none"))
            ax.add_patch(Rectangle((x, yc - 0.006), 0.2, 0.046, facecolor=style.SECONDARY, edgecolor="none"))
            ax.add_patch(Rectangle((x, yc - 0.035), 0.06, 0.022, facecolor=style.HARM, edgecolor="none"))
            _say(ax, x + 0.32, yc, "beneath")
            x += 0.56
            D.tinted(ax, x, yc - 0.045, 0.6, 0.09, "another", "another gene", rounding=0.02)
            _say(ax, x + 0.04, yc, "another gene", color=style.INK)
        elif word == "magenta":
            ax.plot([x + 0.03, x + 0.03], [yc - 0.05, yc + 0.05], color=style.HANDOFF, linewidth=0.6,
                    dashes=(0.8, 1.2))
            D.knot(ax, "assembly", x + 0.03, yc, size=5.0)
            _say(ax, x + 0.1, yc, "a change of assembly, on an axis or a lane")
            x += 1.59
            D.tinted(ax, x, yc - 0.045, 0.6, 0.09, "assembly", "another assembly", rounding=0.02)
            _say(ax, x + 0.04, yc, "another\nassembly", color=style.INK, linespacing=0.95)
        else:
            for j, (kind, words) in enumerate((("idtrack", "one call"), ("careful", "the careful route"),
                                               ("usual", "the usual route"))):
                xx = x + j * 0.62
                ax.add_patch(Rectangle((xx, yc - 0.028), 0.16, 0.056, facecolor=style.ROUTE_GREY[kind],
                                       edgecolor="none"))
                _say(ax, xx + 0.19, yc, words.replace(" route", "\nroute") if j else words,
                     color=style.INK if kind == "idtrack" else style.SECONDARY, linespacing=0.95)
            xx = x + 1.87
            ax.add_patch(Rectangle((xx, yc - 0.028), 0.16, 0.056, facecolor=style.LANE, edgecolor="none"))
            _say(ax, xx + 0.19, yc, "a track, a lane", )
    return y - 0.01 - height


# ---- c: the objects ------------------------------------------------------------------------------------------------


def _objects(fig, top: float) -> float:
    title = "things are objects: a list is a page, a release a volume, an answer an open record"
    y = D.heading(fig, "c", title, LEFT, top)
    height = 1.12
    ax = _canvas(fig, y - 0.01, height)
    # two pages joined row by row, and a stamp
    rows = (("id 1", "name 1", "name 1", "right"), ("id 2", "name 2", "name 2b", "lost"),
            ("id 3", "name 3", "name 4", "another"), ("id 4", "name 4", "name 3", "another"))
    grounds = {1: ("external", "the name in bold"), 2: ("another", "the crossed arrows"),
               3: ("another", "the crossed arrows")}
    width, x1, gap, foot = 0.6, 0.06, 0.3, 0.42
    x2 = x1 + width + gap
    ys = []
    for x, column, head in ((x1, 1, "a list"), (x2, 2, "another")):
        ys = D.listing(ax, x, foot, width, head, None, [(r[0], r[column]) for r in rows], pitch=0.07, top=0.12,
                       foot=0.03, split=0.27, grounds=grounds, bold=list(grounds))
    D.join(ax, x1 + width + 0.02, x2 - 0.02, ys, [r[3] for r in rows], [None, None, 3, 2], size=3.8)
    _say(ax, (x1 + width + x2) / 2, ys[0] + 0.085, "by name", "small", style.INK, ha="center", weight="bold")
    D.stamp(ax, x2 + width - 0.12, foot - 0.03, "release 98", "2019", width=0.5, height=0.15, angle=-5)
    _say(ax, x1, 0.2, "a page and its rows; two pages joined: met (■),\nlost (dashed square), another gene’s row "
                      "(orange\narrows); a ground says the same as its words;\na stamp: the release a list is "
                      "dated to", va="top")
    # volumes: a release, a source's table
    vx = 1.72
    for k, (label, fill, edge, text) in enumerate((("98", style.SPINES[0], style.SECONDARY, style.INK),
                                                   ("99", style.SPINES[1], style.SECONDARY, style.INK),
                                                   ("100", style.INK, style.INK, style.PAPER))):
        D.volume(ax, vx + k * 0.115, 0.6, 0.1, 0.36, label, fill=fill, edge=edge, text=text, bold=k == 2)
    D.sheet(ax, vx + 0.46, 0.73, width=10.0, height=13.0)
    D.sheet(ax, vx + 0.58, 0.73, width=10.0, height=13.0, marked=(1,), color=style.INK)
    _say(ax, vx, 0.47, "a volume: a release, or\na source’s table; in ink\nthe release asked; the mark\nof a "
                       "list: an upright sheet", va="top")
    # the open record
    ox = 2.65
    cx, page_top = D.open_volume(ax, ox, 0.52, 1.0, 0.5)
    _say(ax, ox + 0.04, page_top - 0.05, "release asked", "small")
    _say(ax, ox + 0.04, page_top - 0.15, "gene A", "label", style.INK, weight="bold")
    _say(ax, ox + 0.04, page_top - 0.26, "gene, transcript,\nprotein: their ids", "small")
    for k, (rests, words) in enumerate((("record", "the record"), ("inferred", "a name"))):
        yy = page_top - 0.08 - k * 0.09
        D.ribbon(ax, [cx + 0.04, cx + 0.15], [yy, yy], rests, "path", z=5)
        _say(ax, cx + 0.19, yy, words, color=style.INK)
    D.knot(ax, "answer_external", cx + 0.07, page_top - 0.3, size=4.4)
    _say(ax, cx + 0.13, page_top - 0.3, "in another\ndatabase", color=style.INK)
    _say(ax, ox, 0.47, "an answer: an open record of\nthe gene at the release asked\nand what the answer rests "
                       "on:\na path, a tie or nothing", va="top")
    # a card, the four statements and their ties
    sx = 3.83
    D.entry(ax, sx, 0.72, 0.36, 0.3)
    D.entry(ax, sx + 0.9, 0.72, 0.36, 0.3)
    D.knot(ax, "read", sx + 0.06, 0.96, size=4.4)
    _say(ax, sx + 0.1, 0.96, "old", color=style.INK)
    D.knot(ax, "answer", sx + 0.96, 0.96, size=4.4)
    _say(ax, sx + 1.0, 0.96, "asked", color=style.INK)
    for k, kind in enumerate(D.STATEMENTS):
        yy = 0.88 - k * 0.055
        D.tie(ax, kind, sx + 0.38, sx + 0.88, yy)
    _say(ax, sx + 1.3, 0.97, "a gene at one\nrelease: a card", va="top")
    for k, (kind, (words, _)) in enumerate(D.STATEMENTS.items()):
        yy = 0.55 - k * 0.11
        D.statement(ax, kind, sx + 0.12, yy, size=0.62)
        _say(ax, sx + 0.27, yy, words, color=style.INK)
    _say(ax, sx - 0.04, 0.12, "what an answer can rest on: four statements,\nas glyphs and as ties between two "
                              "cards", va="top")
    return y - 0.01 - height


# ---- d: marks, bars, verdicts, units ------------------------------------------------------------------------------


def _marks(fig, top: float, right: float) -> float:
    y = D.heading(fig, "d", "a route is a mark; a bar is filled by what\nits answers rest on", LEFT, top)
    height = 1.92
    ax = blank(fig, 0.0, y - 0.01 - height, right, height, xlim=(0, right), ylim=(0, height))
    # the marks of the routes, filled and open
    routes = (("usual", "the usual route: exact matching, today’s table, an updater"),
              ("careful", "the careful route: the sources an expert tries in turn"),
              ("idtrack", "one call of IDTrack: its row in bold"),
              ("other", "another route (by hand, a recipe)"))
    for k, (kind, words) in enumerate(routes):
        yy = height - 0.06 - k * 0.1
        D.mark(ax, 0.12, yy, kind, True, 3.6)
        D.mark(ax, 0.24, yy, kind, False, 3.6)
        _say(ax, 0.32, yy, words, "small", style.INK, weight="bold" if kind == "idtrack" else "normal")
    yy = height - 0.06 - 4 * 0.1
    _say(ax, 0.06, yy, "filled: the route reads the list at its date; open: no release given", "small")
    return_rows = yy - 0.13
    # a panel of rows: bars on their track, filled by what the answers rest on, orange beneath
    rax = place(fig, 0.82, y - 0.01 - height + return_rows - 0.38, 0.8, 0.36)
    items = [D.Row("usual", "usual", 0.55, None, dated=False, text=" "),
             D.Row("careful", "careful", 0.82, 0.02, dated=True, rests="record", text=" ", harm_text=" "),
             D.Row("one call", "idtrack", 0.86, 0.03, low=0.82, high=0.9, dated=False, bold=True, text=" ",
                   harm_text=" ", parts=((0.74, "record"), (0.12, "inferred")))]
    D.rows(rax, items, limits=(0, 1), axis=False, label_width=52, ceiling=(0.93, "the best any route can reach"),
           columns={"value": (4, ""), "harm": (6, "")})
    D.fills(fig, 1.72, y - 0.01 - height + return_rows + 0.0, (
        ("record", "rests on Ensembl’s record"), ("inferred", "on an inferred link"),
        ("none", "reads no history"), ("harm", "an answer on another gene")), pitch=0.0)
    # verdicts and ties
    vy = return_rows - 0.52
    cells = (("right", "the right gene"), ("lost", "lost; no gene"), ("another", "another gene"))
    x = 0.08
    for kind, words in cells:
        D.verdict(ax, kind, x, vy, size=4.8)
        _say(ax, x + 0.06, vy, words, color=style.INK)
        x += 0.12 + 0.042 * len(words)
    _tie(ax, x, vy - 0.025, vy + 0.025, size=3.6)
    _half(ax, x + 0.09, vy, 0.06)
    _say(ax, x + 0.15, vy, "a tie that holds it", color=style.INK)
    vy -= 0.11
    ax.plot([0.08, 0.08], [vy - 0.035, vy + 0.035], color=style.HISTORY, linewidth=1.3)
    D.knot(ax, "none", 0.12, vy, size=4.4)
    _say(ax, 0.17, vy, "the record ends", color=style.INK)
    ax.plot([0.66, 0.74], [vy, vy], color=style.MUTED, linewidth=1.0)
    _say(ax, 0.78, vy, "not run", color=style.INK)
    _say(ax, 1.12, vy, D.NOT_JUDGED + ": nothing could judge it (never a blank)", color=style.SECONDARY)
    # a unit chart
    uy = vy - 0.13
    groups = ((7, "ink"), (5, "record"), (3, "tie"), (2, "another"), (4, "open"), (9, "grey"))
    k = 0
    for count, how in groups:
        for _ in range(count):
            row, col = divmod(k, 10)
            ux, yy = 0.1 + col * 0.05, uy - row * 0.05
            if how == "tie":
                _half(ax, ux, yy, 0.036, style.HISTORY)
            else:
                face, edge = {"ink": (style.INK, None), "record": (style.HISTORY, None),
                              "another": (style.EVENT, None), "open": (style.PAPER, style.SECONDARY),
                              "grey": (style.SPINES[1], None)}[how]
                _unit(ax, ux, yy, 0.036, face, edge)
            k += 1
    _say(ax, 0.66, uy - 0.05, "a unit chart: one mark per thing, the counted in ink or\nin the hue of what "
                              "it rests on, half filled a tie, open\nlooked at and not of the count, grey the rest",
         "small")
    return y - 0.01 - height


# ---- e: the forms of a panel ------------------------------------------------------------------------------------


def _forms(fig, top: float, left: float) -> float:
    y = D.heading(fig, "e", "the forms of a panel (schematics, no data)", left, top)
    x0 = left + 0.16
    # paired rows on a logarithmic axis
    ax = place(fig, x0 + 0.62, y - 0.42, 1.2, 0.3)
    ax.set_xscale("log")
    ax.set_xlim(0.0008, 1.0)
    ax.set_ylim(0, 2)
    ax.set_xticks([0.001, 0.01, 0.1, 1.0])
    ax.set_xticklabels(["0.1%", "1%", "10%", "100%"])
    ax.minorticks_off()
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    style.quiet(ax)
    for yc, (u, c, i) in ((1.5, (0.4, 0.03, 0.012)), (0.5, (0.12, 0.004, 0.0008))):
        ax.plot([0.0008, 1.0], [yc, yc], color=style.HAIRLINE, linewidth=0.4, zorder=1)
        ax.plot([i, u], [yc, yc], color=style.SECONDARY, linewidth=style.THREAD["focus"], zorder=2)
        D.mark(ax, u, yc, "usual", False, 4.0)
        D.mark(ax, c, yc, "careful", True, 3.4)
        D.mark(ax, i, yc, "idtrack", True, 3.8)
    D._break_mark(ax, 0.00095, 0.5, style.SECONDARY)
    _paired_words = "rows, each in its own unit, on\na logarithmic axis; a zero stands\nat its foot, past //"
    fig.text(left / W + 0.0, (y - 0.12) / HEIGHT, _paired_words, fontsize=style.SIZE["small"], va="top",
             ha="left", color=style.SECONDARY, transform=fig.transFigure, linespacing=1.1)
    # a difference with its interval against a margin fixed beforehand
    ax = place(fig, x0 + 0.62, y - 0.85, 1.2, 0.26)
    ax.set_xlim(-6, 6)
    ax.set_ylim(0, 3)
    ax.add_patch(Rectangle((-2, 0), 4, 3, facecolor=style.BAND, edgecolor="none", zorder=0))
    ax.axvline(0, color=style.SECONDARY, linewidth=style.LINE, zorder=1)
    for yc, (est, lo, hi) in ((2.4, (1.5, 1.0, 2.0)), (1.5, (-0.6, -1.4, 0.1)), (0.6, (-4.0, -5.0, -3.2))):
        ax.plot([lo, hi], [yc, yc], color=style.INK, linewidth=0.7, zorder=3)
        D.mark(ax, est, yc, "idtrack", True, 3.4)
    ax.set_xticks([-4, 0, 4])
    ax.set_xticklabels(["−4", "0", "+4"])
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    style.quiet(ax)
    fig.text(left / W, (y - 0.55) / HEIGHT, "a difference in points with its\ninterval; grey band: the margin\n"
                                           "fixed beforehand", fontsize=style.SIZE["small"], va="top", ha="left",
             color=style.SECONDARY, linespacing=1.1)
    # a series and a paired slope
    ax = place(fig, left + 0.12, y - 1.36, 0.62, 0.3)
    D.series(ax, [0, 1, 2, 3, 4], [0.45, 0.42, 0.36, 0.33, 0.28], "usual", False, size=2.8)
    D.series(ax, [0, 1, 2, 3, 4], [0.8, 0.82, 0.79, 0.83, 0.81], "idtrack", True, size=2.8)
    ax.set_ylim(0, 1)
    ax.set_xticks([])
    ax.set_yticks([])
    style.quiet(ax)
    fig.text((left + 0.12) / W, (y - 1.4) / HEIGHT, "a series", fontsize=style.SIZE["small"], va="top",
             ha="left", color=style.SECONDARY)
    ax = place(fig, left + 1.0, y - 1.36, 0.5, 0.3)
    ax.set_ylim(0, 1)
    D.slope(ax, (("", 0.85, 0.2), ("", 0.2, 0.82)), heads=("older", "newer"), kinds=("usual", "usual"),
            dated=(False, False), lead=())
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    fig.text((left + 0.95) / W, (y - 1.46) / HEIGHT, "a paired slope", fontsize=style.SIZE["small"], va="top",
             ha="left", color=style.SECONDARY)
    # the ground: releases as a strip of volumes under an axis whose x is time
    ax = place(fig, left + 1.7, y - 1.3, 0.85, 0.22)
    ax.set_ylim(0, 1)
    ax.set_axis_off()
    scale = D.ground(ax, 88, 95, y=0.0, organism=ORGANISM, labels="all", marked={90: "dated", 93: "stated"})
    D.span(ax, scale, 89, 91, 0.6, color=style.SECONDARY)
    D.mark(ax, scale.x(90), 0.6, "list", True, 3.0)
    fig.text((left + 1.7) / W, (y - 1.58) / HEIGHT, "x is time: the releases as volumes,\nthe years under "
                                                     "them; drawn out:\ndated (ink), stated (open)",
             fontsize=style.SIZE["small"], va="top", ha="left", color=style.SECONDARY, linespacing=1.1)
    return y - 1.85


# ---- f: how a panel's words are read --------------------------------------------------------------------------------


def _reading(fig, top: float) -> float:
    y = D.heading(fig, "f", "how a panel is read: its heading, its numbers, its halves", LEFT, top)
    left, mid = LEFT + 0.16, 2.62
    lines_left = (
        ("the title", "states the finding; each number in it is read from the paper’s list of stated numbers"),
        ("the grey note", "names the truth (by recounting, by sequence, by place, by the primers, by the "
                          "committees’ records), n and how the units were chosen"),
        ("held-out", "the half of an experiment’s units scored once, on the frozen package; open half: the "
                     "half its rules were chosen on"),
    )
    lines_right = (
        ("after the opening", "a number the note marks so was computed after the held-out half was opened; it "
                              "is in Supplementary Table 3"),
        ("scales", "a bar starts at zero; an axis that does not says where it starts (//); a logarithmic axis "
                   "says so"),
        ("cases", "a named gene or series is a case chosen by its experiment’s rule, not a rate"),
    )
    for x, lines in ((left, lines_left), (mid, lines_right)):
        yy = y - 0.02
        for head, words in lines:
            fig.text(x / W, yy / HEIGHT, head, fontsize=style.SIZE["small"], fontweight="bold", va="top",
                     ha="left", color=style.INK)
            body = _wrap(words, 58)
            fig.text((x + 0.62) / W, yy / HEIGHT, body, fontsize=style.SIZE["small"], va="top", ha="left",
                     color=style.SECONDARY, linespacing=1.1)
            yy -= style.LEAD["small"] * (body.count("\n") + 1) + 0.025
    return yy


def _wrap(text: str, width: int) -> str:
    import textwrap

    return "\n".join(textwrap.wrap(text, width))


def draw(repository: Path, data: Path | None = None):
    """The sheet: panels placed by hand, in inches from the sheet's top."""
    fig = style.figure(HEIGHT)
    top = HEIGHT - 0.03
    top = _history(fig, top) - 0.06
    top = _hues(fig, top) - 0.06
    top = _objects(fig, top) - 0.05
    split = 2.5
    bottom_d = _marks(fig, top, split)
    bottom_e = _forms(fig, top, split + 0.05)
    _reading(fig, min(bottom_d, bottom_e) - 0.05)
    return fig
