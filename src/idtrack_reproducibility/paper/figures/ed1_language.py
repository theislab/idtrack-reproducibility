"""Extended Data Figure 1 of the paper: how to read the figures. One sheet teaches the language the eight main
figures are drawn in, and only that: the glyphs of what happens to an identifier, the four hues, the objects, the
marks of the routes and the forms of a panel, each drawn by the function that draws it there (`draw`, `panels`).

Everything on the sheet is a schematic: its genes are letters and its bars, points and lines are made for the
drawing; it prints no result. The releases, their years and the change of genome assembly of panel a are the human
releases as IDTrack's own tables give them (`draw.release_context`).

Panels: a, the method's four steps drawn on the shelf of releases and the lanes of the gene ids (the glyphs of what
happens to an identifier, a list dating itself, the release asked, the answers); b, the four hues and the greys, each
in a drawing and in a panel of data; c, the objects (two pages joined, the open record, two cards and the four
statements an answer can rest on, a source's tables, a gene model with its molecules); d, the marks of the routes,
the bars and the rule of what fills them (a route of several sources tried in turn in the careful route's grey),
the marks of what a route makes of a case and the word a verdict is, the ties and the marks of a count (in ink, the
subset a note names); e, the forms of a panel; f, how a panel's words are read.
"""
from __future__ import annotations

import textwrap
from pathlib import Path

from matplotlib.patches import Polygon, Rectangle

from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Columns

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "draw"]

HEIGHT = 6.69
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 6
"""The lettered panels, a to f."""
HEADLINE = "How to read the figures: the hues, the marks, the objects and the forms of a panel."

W = style.WIDTH
LEFT = style.MARGIN
INDENT = LEFT + 0.16
"""Where a panel's title and its drawing begin (the letter stands in the margin before it)."""
GAP = 0.075
"""The space between two bands of panels (in)."""
ORGANISM = "homo_sapiens"
FIRST, LAST = 74, 95
"""The releases of the shelf of panel a: a stretch of the human releases that crosses a change of assembly."""
DATED = (78, 79)
"""The releases the schematic list of panel a is dated to (drawn out of the shelf)."""
SPLIT = 2.56
"""Where panel e begins, beside panel d (in)."""


def _say(ax, x: float, y: float, text: str, size: str = "small", color: str = style.SECONDARY, z: float = 8,
         **kw) -> None:
    """Words on a blank axis whose units are inches."""
    opts = {"ha": "left", "va": "center", "linespacing": 1.1, **kw}
    ax.text(x, y, text, fontsize=style.SIZE[size], color=color, zorder=z, **opts)


def _wrap(text: str, width: int) -> str:
    return "\n".join(textwrap.wrap(text, width))


def _canvas(fig, top: float, height: float, left: float = 0.0, width: float = W):
    """A blank axis whose units are inches from its lower left corner, from `top` down `height`."""
    return blank(fig, left, top - height, width, height, xlim=(0, width), ylim=(0, height))


def _tie(ax, x: float, y: float, size: float, z: float = 7) -> None:
    """The one mark of a tie in every figure, centred on (x, y), `size` inches wide: the square of an answer, its
    lower left half filled (`draw.tied`)."""
    D.tied(ax, x - size / 2, y - size / 2, size, size, z=z)


def _entry(ax, x: float, y0: float, y1: float) -> None:
    """A name's entry onto a lane, from its square at `y1` to the lane at `y0`: solid, in the hue of what another
    database or a name supplies (a dashed green is an inferred link and nothing else)."""
    ax.plot([x, x], [y0, y1], color=style.EXTERNAL, linewidth=0.9, zorder=5, solid_capstyle="butt")


def _square(ax, x: float, y: float, size: float, face: str, edge: str | None = None) -> None:
    ax.add_patch(Rectangle((x - size / 2, y - size / 2), size, size, facecolor=face, edgecolor=edge or face,
                           linewidth=0.5 if edge else 0.0, zorder=3))


def _arrow(ax, start: tuple[float, float], end: tuple[float, float], bend: float = -0.25) -> None:
    """The arrow of a name that passes to another gene, in the hue of another gene."""
    ax.annotate("", end, start, arrowprops={"arrowstyle": "-|>", "color": style.EVENT, "lw": 0.9,
                                            "mutation_scale": 5, "shrinkA": 0, "shrinkB": 0,
                                            "connectionstyle": f"arc3,rad={bend}"}, zorder=7)


def _bar(ax, x: float, y: float, length: float, share: float, height: float, fill: str, hatch: bool = False) -> None:
    """A bar on its track, from zero (`x`) to `share` of `length`."""
    ax.add_patch(Rectangle((x, y - height / 2), length, height, facecolor=style.LANE, edgecolor="none", zorder=2))
    ax.add_patch(Rectangle((x, y - height / 2), share * length, height, facecolor=fill,
                           edgecolor=style.EXTERNAL if hatch else "none", hatch="//////" if hatch else None,
                           linewidth=0.5 if hatch else 0.0, zorder=3))



# ---- a: the four steps on the shelf and the lanes --------------------------------------------------------------------


def _history(fig, top: float) -> float:
    title = "1 date each list    2 read each row there    3 follow its gene    4 answer, with what it rests on"
    y = D.heading(fig, "a", title, LEFT, top, "a schematic: the genes are letters; the releases, their years and the "
                                             "change of genome assembly are Ensembl’s (human)")
    height = 1.8
    ax = _canvas(fig, y - 0.01, height)
    years, first_name, changes = D.release_context(ORGANISM, list(range(FIRST, LAST + 1)))
    assemblies, name = {}, first_name
    for r in range(FIRST, LAST + 1):
        name = dict(changes).get(r, name)
        assemblies[r] = name
    left, right = 1.04, 3.3
    board = height - 0.37
    at = Columns(D.shelf(ax, left, right, board, FIRST, LAST, years, assemblies, height=0.25,
                         raised={r: 0.04 for r in DATED}, asked=LAST))
    x_end = at.end(LAST)
    plate = at.plates.get(changes[0][0]) if changes else None
    if plate is not None:
        _say(ax, plate - 0.06, board + 0.335, first_name, ha="right")
        _say(ax, plate + 0.06, board + 0.335, changes[0][1])
    _say(ax, x_end + 0.1, board + 0.14, "in ink, the release asked; drawn out of the\nrow, the releases the list "
                                        "is dated to")
    # 1: the list as a page and the stamp of its date
    D.listing(ax, 0.04, board - 0.012, 0.84, "a gene list", None,
              (("id G", "name g"), ("id E", "name e"), ("id D", "name d")), pitch=0.074, top=0.13, foot=0.02,
              split=0.4)
    D.stamp(ax, 0.58, board - 0.18, f"release {DATED[0]}–{DATED[1]}",
            f"{years[DATED[0]]}–{str(years[DATED[1]])[2:]}", width=0.7, height=0.2, angle=0)
    D.numeral(ax, 0.17, board - 0.18, 1)
    # the list dating itself under the shelf
    strip = board - 0.27
    xs = [at(r) for r in range(FIRST, LAST + 1)]
    values = [0 if r in DATED else 10 ** (1.0 + 0.2 * abs(r - 78.5)) for r in range(FIRST, LAST + 1)]
    D.dating_strip(ax, xs, values, strip, 0.075, max(values), 1.2 * at.half)
    _say(ax, x_end + 0.1, strip + 0.035, "the list dates itself: bars, its ids a release\nlacks (log); at the gap, "
                                         "every id is found")
    read = at(DATED[1])
    # the lanes
    lanes = {"A": strip - 0.14, "G": strip - 0.27, "H": strip - 0.39, "E": strip - 0.51, "F": strip - 0.585,
             "D": strip - 0.72, "X": strip - 0.9}
    ax.plot([read, read], [lanes["D"], strip], color=style.MUTED, linewidth=0.5, dashes=(1.0, 1.4), zorder=1.5)
    for gene, words in (("A", "one gene, two names"), ("G", "one name, two genes"), ("E", "new id, same name"),
                        ("D", "an id ends"), ("X", "another database")):
        _say(ax, 0.98, lanes[gene], words, "note", style.INK, ha="right")
    spans = {"A": (FIRST, LAST), "G": (FIRST, LAST), "H": (FIRST, LAST), "E": (FIRST, 92), "F": (93, LAST),
             "D": (FIRST, 84), "X": (FIRST, LAST)}
    for gene, (a, b) in spans.items():
        D.lane(ax, at(a) - at.half, at.end(b), lanes[gene], joints=[at.step(85)] if gene == "A" else (),
               born=a > FIRST, ended=b < LAST)
    # A: read by its name, a new version on the way, answered by its gene under its new name
    D.ribbon(ax, [read, x_end], [lanes["A"]] * 2, "record", "lead", z=4)
    _entry(ax, read, lanes["A"] + 0.012, lanes["A"] + 0.072)
    D.knot(ax, "inferred", read, lanes["A"] + 0.072, size=4.4, z=8)
    _say(ax, read - 0.05, lanes["A"] + 0.072, "name a", "small", style.INK, ha="right", weight="bold")
    D.knot(ax, "read", read, lanes["A"], size=6.8, z=9)
    D.numeral(ax, read, lanes["A"], 2, dx=10)
    D.knot(ax, "version", at.step(85), lanes["A"], size=8.0, z=6)
    _say(ax, at.step(85) + 0.04, lanes["A"] + 0.065, "a new version")
    D.numeral(ax, at(91), lanes["A"], 3)
    D.answer(ax, x_end, lanes["A"], "a2", "id A", size=6.6)
    D.numeral(ax, x_end + 0.6, lanes["A"], 4)
    # G and H: one name on two genes; the name passes from G to H; the answer names both: a tie
    D.ribbon(ax, [read, x_end], [lanes["G"]] * 2, "record", "path", z=4)
    _entry(ax, read, lanes["G"] + 0.012, lanes["G"] + 0.064)
    D.knot(ax, "inferred", read, lanes["G"] + 0.064, size=4.4, z=8)
    _say(ax, read - 0.05, lanes["G"] + 0.064, "name g", "small", style.INK, ha="right", weight="bold")
    D.knot(ax, "read", read, lanes["G"], size=6.0, z=9)
    passes = at(88)
    D.ribbon(ax, [passes, x_end], [lanes["H"]] * 2, "record", "path", z=4)
    D.knot(ax, "inferred", passes, lanes["H"] + 0.05, size=4.4, z=8)
    _entry(ax, passes, lanes["H"], lanes["H"] + 0.05)
    _arrow(ax, (passes - 0.24, lanes["G"] - 0.033), (passes - 0.05, lanes["H"] + 0.045))
    D.bend(ax, at(LAST - 2), lanes["G"], x_end - 0.02, lanes["H"], "record", "path", z=4.3)
    _tie(ax, x_end, lanes["G"], 6.2 / 72)
    _say(ax, x_end + 0.09, lanes["G"], "g2 and g", "tick", style.INK, weight="bold")
    _say(ax, x_end + 0.62, lanes["G"], "a tie: id G, id H")
    # E: the id ends where a new id takes its name: an inferred link through the name
    hop = at(93)
    D.knot(ax, "read", read, lanes["E"], size=6.0, z=9)
    D.ribbon(ax, [read, hop - 2.6 * at.half], [lanes["E"]] * 2, "record", "path", z=4)
    D.hop(ax, hop - 2.6 * at.half, lanes["E"], hop - 0.2 * at.half, lanes["F"], "path")
    D.ribbon(ax, [hop - 0.2 * at.half, x_end], [lanes["F"]] * 2, "record", "path", z=4)
    _say(ax, hop - 2.6 * at.half - 0.06, lanes["F"] - 0.01, "an inferred link through the name", ha="right")
    D.answer(ax, x_end, lanes["F"], "e", "id F", size=6.0)
    # D: the record ends
    stop = at.end(84)
    D.knot(ax, "read", read, lanes["D"], size=6.0, z=9)
    D.ribbon(ax, [read, stop], [lanes["D"]] * 2, "record", "path", z=4)
    D.knot(ax, "retirement", stop, lanes["D"], size=7.0, z=7)
    _say(ax, stop + 0.07, lanes["D"], "ends: no successor recorded")
    D.answer(ax, x_end, lanes["D"], None, size=6.0)
    # X: an accession of another database, read at one release through its protein and transcript
    conversion = at(89)
    tag = lanes["X"] + 0.072
    ax.plot([at(FIRST) - at.half, conversion], [tag, tag], color=style.EXTERNAL, linewidth=0.7, zorder=4,
            solid_capstyle="butt")
    _say(ax, at(FIRST) + 0.02, tag, f"attached at releases {FIRST}–91", z=6,
         bbox={"facecolor": style.PAPER, "edgecolor": "none", "pad": 0.6})
    D.knot(ax, "answer_external", conversion, tag, size=4.8, z=8)
    _entry(ax, conversion, lanes["X"], tag)
    _say(ax, conversion + 0.06, tag, f"accession x, which no table of release {LAST} attaches")
    D.knot(ax, "read", conversion, lanes["X"], size=6.0, z=9)
    D.ribbon(ax, [conversion, x_end], [lanes["X"]] * 2, "record", "path", z=4)
    D.answer(ax, x_end, lanes["X"], "x", "id X", size=6.0)
    # the two sources that exist, and what neither does
    ax.add_patch(Rectangle((conversion - at.half, lanes["X"] - 0.05), 2 * at.half,
                           strip - lanes["X"] + 0.05, facecolor=style.BAND, edgecolor="none", zorder=1))
    guide = lanes["X"] - 0.1
    _say(ax, INDENT, guide, "an identifier history: one database through its releases", style="italic")
    _say(ax, conversion - at.half, guide, "a conversion table: two databases at one release", style="italic")
    key_y = guide - 0.11
    D.carried_key(ax, 0.04, key_y, (("record", "Ensembl’s record"), ("inferred", "an inferred link")), (0.0, 1.12))
    # what a name or another database supplies: solid green
    named = 2.38
    D.knot(ax, "inferred", named + 0.04, key_y, size=4.6, z=7)
    D.knot(ax, "answer_external", named + 0.16, key_y, size=4.6, z=7)
    ax.text(named + 0.24, key_y, "a name; another database’s id", fontsize=style.SIZE["tick"], ha="left",
            va="center", color=style.INK)
    D.carried_key(ax, named + 1.52, key_y, (("another", "another gene"),), (0.0,))
    return y - 0.01 - height


# ---- b: the hues -------------------------------------------------------------------------------------------------------


def _hues(fig, top: float) -> float:
    y = D.heading(fig, "b", "four hues, each with one meaning; all else is grey", LEFT, top)
    pitch = 0.12
    height = 0.1 + 5 * pitch
    ax = _canvas(fig, y - 0.01, height)
    draw_x, data_x = 2.46, 3.86
    head = height - 0.045
    _say(ax, 0.9, head, "what it means")
    _say(ax, draw_x, head, "in a drawing")
    _say(ax, data_x, head, "in a panel of data")
    rows = (("blue", style.HISTORY, "Ensembl’s record, and what rests on it"),
            ("green", style.EXTERNAL, "a name or a database"),
            ("orange", style.EVENT, "another gene"),
            ("magenta", style.HANDOFF, "a change of genome assembly"),
            ("greys", style.SECONDARY, "the routes, the lanes and tracks, the words"))
    for k, (word, colour, meaning) in enumerate(rows):
        yc = height - 0.1 - (k + 0.5) * pitch
        if word == "greys":
            for j, g in enumerate((style.INK, style.SECONDARY, style.MUTED, style.LANE)):
                ax.add_patch(Rectangle((INDENT + j * 0.042, yc - 0.028), 0.036, 0.056, facecolor=g,
                                       edgecolor="none"))
        else:
            ax.add_patch(Rectangle((INDENT, yc - 0.028), 0.16, 0.056, facecolor=colour, edgecolor="none"))
        _say(ax, INDENT + 0.22, yc, word, "label", style.INK)
        _say(ax, 0.9, yc, meaning, "note", style.INK)
        x, d = draw_x, data_x
        if word == "blue":
            D.ribbon(ax, [x, x + 0.3], [yc, yc], "record", "path")
            D.knot(ax, "version", x + 0.15, yc, size=6.2, z=7)
            _say(ax, x + 0.36, yc, "a path, a new version")
            _bar(ax, d, yc, 0.3, 0.7, 0.056, style.HISTORY)
            D.tinted(ax, d + 0.38, yc - 0.042, 0.86, 0.084, "record", "a recorded id", rounding=0.02)
            _say(ax, d + 0.42, yc, "a recorded id", color=style.INK)
        elif word == "green":
            D.knot(ax, "answer_external", x + 0.03, yc, size=4.8)
            D.knot(ax, "inferred", x + 0.13, yc, size=4.8)
            _say(ax, x + 0.19, yc, "an id; a name")
            D.hop(ax, x + 0.74, yc + 0.025, x + 1.0, yc - 0.025, "path", size=4.2)
            # one word between the dashed link of a drawing and the hatched bar of a panel of data: both are inferred
            _say(ax, (x + 1.03 + d) / 2, yc, "inferred", ha="center")
            _bar(ax, d, yc, 0.3, 0.7, 0.056, style.ground("inferred"), hatch=True)
            D.tinted(ax, d + 0.38, yc - 0.042, 0.86, 0.084, "inferred", "a name’s row, renamed", rounding=0.02)
            _say(ax, d + 0.42, yc, "a name’s row, renamed", color=style.INK)
        elif word == "orange":
            D.knot(ax, "merge", x + 0.03, yc, size=6.0)
            _say(ax, x + 0.09, yc, "a merge")
            _arrow(ax, (x + 0.47, yc + 0.03), (x + 0.68, yc - 0.03), bend=-0.3)
            _say(ax, x + 0.72, yc, "a name passed on")
            _bar(ax, d, yc + 0.012, 0.3, 0.7, 0.036, style.MUTED)
            ax.add_patch(Rectangle((d, yc - 0.028), 0.07, 0.016, facecolor=style.HARM, edgecolor="none", zorder=3))
            D.tinted(ax, d + 0.38, yc - 0.042, 0.86, 0.084, "another", "on another gene", rounding=0.02)
            _say(ax, d + 0.42, yc, "on another gene", color=style.INK)
        elif word == "magenta":
            ax.plot([x + 0.03, x + 0.03], [yc - 0.05, yc + 0.05], color=style.HANDOFF, linewidth=0.6,
                    dashes=(2.0, 1.6))
            D.knot(ax, "assembly", x + 0.03, yc, size=4.8)
            _say(ax, x + 0.1, yc, "on an axis, a shelf or a lane")
            D.tinted(ax, d + 0.38, yc - 0.042, 0.86, 0.084, "assembly", "another assembly", rounding=0.02)
            _say(ax, d + 0.42, yc, "another assembly", color=style.INK)
        else:
            D.lane(ax, x, x + 0.3, yc)
            D.knot(ax, "read", x + 0.1, yc, size=5.6, z=7)
            _say(ax, x + 0.36, yc, "a lane; a ring, read there")
            for j, (kind, words) in enumerate((("idtrack", "IDTrack"), ("careful", "careful"), ("usual", "usual"))):
                ax.add_patch(Rectangle((d + j * 0.42, yc - 0.028), 0.09, 0.056, facecolor=style.ROUTE_GREY[kind],
                                       edgecolor="none"))
                _say(ax, d + j * 0.42 + 0.12, yc, words, color=style.INK)
    return y - 0.01 - height


# ---- c: the objects ------------------------------------------------------------------------------------------------------


def _objects(fig, top: float) -> float:
    y = D.heading(fig, "c", "things are objects: a list is a page, a release or a source a volume, an answer an "
                            "open record", LEFT, top)
    height = 0.9
    ax = _canvas(fig, y - 0.01, height)
    # two pages joined by name
    rows = (("id 1", "name 1", "name 1", "right"), ("id 2", "name 2", "name 2b", "lost"),
            ("id 3", "name 3", "name 4", "another"), ("id 4", "name 4", "name 3", "another"))
    grounds = {1: ("inferred", "the names that differ, in bold"), 2: ("another", "the crossed orange arrows"),
               3: ("another", "the crossed orange arrows")}
    width, x1, gap = 0.56, INDENT, 0.36
    x2 = x1 + width + gap
    page_foot = height - 0.44
    ys = []
    for x, column, head in ((x1, 1, "one list"), (x2, 2, "another")):
        ys = D.listing(ax, x, page_foot, width, head, None, [(r[0], r[column]) for r in rows], pitch=0.072,
                       top=0.11, foot=0.025, split=0.24, grounds=grounds, bold=list(grounds))
    D.join(ax, x1 + width + 0.02, x2 - 0.02, ys, [r[3] for r in rows], [None, None, 3, 2], size=3.8)
    _say(ax, (x1 + width + x2) / 2, ys[0] + 0.085, "by name", "small", style.INK, ha="center", weight="bold")
    caption = page_foot - 0.06
    _say(ax, x1, caption, _wrap("a list is a page; joined by name, a row meets its partner, finds none (dashed) or "
                                "meets another gene’s row (orange)", 42), va="top")
    # the open record
    ox = 1.82
    cx, page_top = D.open_volume(ax, ox, page_foot + 0.02, 1.02, 0.36)
    _say(ax, ox + 0.04, page_top - 0.045, "release asked", "small")
    _say(ax, ox + 0.04, page_top - 0.135, "gene A", "label", style.INK, weight="bold")
    _say(ax, ox + 0.04, page_top - 0.225, "its ids", "small")
    for k, (rests, words) in enumerate((("record", "the record"), ("name", "a name"))):
        yy = page_top - 0.05 - k * 0.085
        if rests == "record":
            D.ribbon(ax, [cx + 0.05, cx + 0.15], [yy, yy], rests, "path", z=5)
        else:
            ax.plot([cx + 0.06, cx + 0.15], [yy, yy], color=style.EXTERNAL, linewidth=0.9, zorder=5,
                    solid_capstyle="butt")
            D.knot(ax, "inferred", cx + 0.06, yy, size=4.4, z=7)
        _say(ax, cx + 0.18, yy, words, color=style.INK)
    D.knot(ax, "answer_external", cx + 0.1, page_top - 0.22, size=4.4)
    _say(ax, cx + 0.18, page_top - 0.22, "other ids", color=style.INK)
    _say(ax, ox - 0.03, caption, _wrap("an answer is an open record: the gene at the release asked, and what the "
                                       "answer rests on", 32), va="top")
    # two cards, the ties between them, and the four statements
    sx, card = 3.0, 0.31
    far = sx + 1.0
    for x in (sx, far):
        D.entry(ax, x, height - 0.29, card, 0.27)
    D.knot(ax, "read", sx + 0.06, height - 0.07, size=4.4)
    _say(ax, sx + 0.1, height - 0.07, "then", color=style.INK)
    D.knot(ax, "answer", far + 0.06, height - 0.07, size=4.4)
    _say(ax, far + 0.095, height - 0.07, "asked", color=style.INK)
    for k, kind in enumerate(D.STATEMENTS):
        D.tie(ax, kind, sx + card + 0.02, far - 0.02, height - 0.085 - k * 0.05)
    for k, kind in enumerate(D.STATEMENTS):
        yy = height - 0.385 - k * 0.09
        D.statement(ax, kind, sx + 0.08, yy, size=0.5)
        _say(ax, sx + 0.2, yy, D.STATEMENTS[kind][0], color=style.INK)
    _say(ax, sx - 0.02, height - 0.725, "what an answer can rest on; the last two\nare the inferred links", va="top")
    # a source's tables, and a gene model with its molecules
    vx = 4.46
    for k in range(3):
        D.volume(ax, vx + k * 0.1, height - 0.32, 0.085, 0.3, fill=style.SPINES[k % 2])
    _say(ax, vx + 0.33, height - 0.17, "a source’s\ntables")
    D.gene_model(ax, vx, W - 0.04, 0.42, 100, 900, ((100, 180), (380, 430), (640, 900)), "+", (60, 940))
    D.molecules(ax, vx + 0.34, 0.46, 24, 1, columns=8)
    _say(ax, vx, 0.34, "a gene model and\nthe molecules\ncounted on it", va="top")
    return y - 0.01 - height


# ---- d: marks, bars, verdicts, ties and counts ------------------------------------------------------------------------


def _marks(fig, top: float, height: float) -> float:
    y = D.heading(fig, "d", "the marks, the bars, the verdicts", LEFT, top)
    width = SPLIT - 0.06
    ax = _canvas(fig, y - 0.01, height, width=width)
    bottom = y - 0.01 - height
    routes = ((("usual", False, "the usual route: exact matching, today’s table"),),
              (("careful", True, "the careful route: an expert’s sources in turn"),),
              (("idtrack", True, D.CALLED[True]), ("idtrack", False, D.CALLED[False].split(", ", 1)[1])),
              (("other", False, D.TRIANGLE[False]), ("other", True, D.TRIANGLE[True])),
              (("list", True, "a gene list (a deposit, a portal, a model),"), ("list", False, "its release not stated")))
    yy = height - 0.05
    for forms in routes:  # a mark's two forms stand on one line, each before its own words
        x = INDENT + 0.02
        for kind, dated, words in forms:
            D.mark(ax, x, yy, kind, dated, 3.6)
            text = ax.text(x + 0.07, yy, words, fontsize=style.SIZE["small"], color=style.INK, ha="left",
                           va="center", zorder=8, fontweight="bold" if kind == "idtrack" and dated else "normal")
            x += 0.07 + D.text_width(text) + 0.08
        yy -= 0.082
    yy += 0.07
    # bars on their tracks, filled by what their answers rest on; orange beneath; an interval; a dashed ceiling
    track, length = 0.66, 0.58
    bars = (("usual", "usual", 0.52, None, None, None), ("careful", "careful", 0.8, None, 0.05, None),
            ("IDTrack", "idtrack", 0.9, "parts", 0.02, (0.86, 0.93)))
    base = yy - 0.13
    for k, (label, kind, share, rests, harm, interval) in enumerate(bars):
        by = base - k * 0.125
        _say(ax, track - 0.12, by, label, "tick", style.INK, ha="right",
             weight="bold" if kind == "idtrack" else "normal")
        D.mark(ax, track - 0.06, by, kind, kind != "usual", 3.4)
        _bar(ax, track, by, length, share, 0.055, style.ROUTE_GREY[kind] if rests is None else style.HISTORY)
        if rests == "parts":
            D.successor(ax, track + 0.62 * length, by - 0.0275, 0.14 * length, 0.055, z=3.1)
            ax.add_patch(Rectangle((track + 0.76 * length, by - 0.0275), (share - 0.76) * length, 0.055,
                                   facecolor=style.ground("inferred"), edgecolor=style.EXTERNAL, hatch="//////",
                                   linewidth=0.5, zorder=3.2))
        if harm:
            ax.add_patch(Rectangle((track, by - 0.052), harm * length, 0.016, facecolor=style.HARM,
                                   edgecolor="none", zorder=3))
        if interval:
            a, b = (track + v * length for v in interval)
            ax.plot([a, b], [by, by], color=style.INK, linewidth=0.6, zorder=4)
            for v in (a, b):
                ax.plot([v, v], [by - 0.018, by + 0.018], color=style.INK, linewidth=0.6, zorder=4)
    ceiling = track + 0.96 * length
    ax.plot([ceiling, ceiling], [base - 0.3, base + 0.05], color=style.INK, linewidth=0.6, dashes=(2.0, 1.6),
            zorder=4)
    under = D.fills(fig, track + length + 0.1, bottom + base + 0.085, (("record", "Ensembl’s record"),
                                                                      ("successor", "the successor by transcripts"),
                                                                      ("inferred", "an inferred link"),
                                                                      ("several", "several sources in turn"),
                                                                      ("none", "reads no history"),
                                                                      ("harm", "another gene")),
                    pitch=0.2) - bottom
    _say(ax, INDENT, base - 0.335, "a whisker, a 95% interval; dashed,\na ceiling or a threshold to clear;\nbars "
                                   "start at zero", va="top")
    # the rule of bars, and where a bar starts
    note = under + 0.005
    _say(ax, INDENT, note, "a bar of what a route reads right is filled by what its answers rest on;\na bar of "
                           "what it misses, by the route’s grey, the share right beside it", va="top")
    # what a route makes of a case; a tie; what was not run; what a verdict is
    vy = note - 0.235
    x = INDENT
    for kind, words in (("right", "the right gene"), ("lost", "lost: no gene"), ("another", "another gene")):
        D.verdict(ax, kind, x + 0.02, vy, size=4.8)
        _say(ax, x + 0.08, vy, words, color=style.INK)
        x += 0.13 + 0.037 * len(words)
    _tie(ax, x + 0.02, vy, 0.06)
    _say(ax, x + 0.08, vy, "a tie that holds it", color=style.INK)
    vy -= 0.095
    D.knot(ax, "retirement", INDENT + 0.02, vy, size=6.0)
    D.knot(ax, "none", INDENT + 0.08, vy, size=4.4)
    _say(ax, INDENT + 0.14, vy, "the record ends", color=style.INK)
    ax.plot([INDENT + 0.7, INDENT + 0.8], [vy, vy], color=style.SECONDARY, linewidth=0.8)
    _say(ax, INDENT + 0.84, vy, "not run", color=style.INK)
    _say(ax, INDENT + 1.16, vy, f"a verdict is a word, as “{D.NOT_JUDGED}”", color=style.INK)
    # a count drawn one mark per thing
    uy = vy - 0.115
    groups = (("ink", 7), ("record", 5), ("tie", 3), ("another", 2), ("open", 4), ("light", 9))
    k = 0
    for how, count in groups:
        for _ in range(count):
            row, col = divmod(k, 10)
            ux, py = INDENT + 0.02 + col * 0.05, uy - row * 0.05
            if how == "tie":
                _tie(ax, ux, py, 0.036, z=3)
            else:
                face, edge = {"ink": (style.INK, None), "record": (style.HISTORY, None),
                              "another": (style.HARM, None), "open": (style.PAPER, style.INK),
                              "light": (style.SPINES[1], None)}[how]
                _square(ax, ux, py, 0.036, face, edge)
            k += 1
    _say(ax, INDENT + 0.56, uy - 0.05, "a count drawn one mark per thing: in ink, the subset the\nnote names, or "
                                       "in the hue of what it rests on; half filled,\na tie; open, one that fails "
                                       "what the others hold; grey, the rest")
    return bottom


# ---- e: the forms of a panel ------------------------------------------------------------------------------------------


def _forms(fig, top: float, height: float) -> float:
    left = SPLIT + 0.03
    y = D.heading(fig, "e", "the forms of a panel", left, top)
    x0 = left + 0.16
    width = W - x0
    ax = _canvas(fig, y - 0.01, height, left=x0, width=width)
    bottom = y - 0.01 - height
    gap = 0.12
    cw = (width - gap) / 2
    c2 = cw + gap
    tick = {"fontsize": style.SIZE["small"], "color": style.SECONDARY, "ha": "center", "va": "top"}

    def axis_line(xa: float, xb: float, yb: float) -> None:
        ax.plot([xa, xb], [yb, yb], color=style.SECONDARY, linewidth=style.LINE, zorder=2)

    def caption(x: float, yt: float, text: str) -> None:
        _say(ax, x, yt, text, va="top")

    # 1. paired rows on a logarithmic axis, a zero at the foot past a break
    yb = height - 0.3
    lo, hi = 0.24, cw - 0.06

    def lx(v: float) -> float:
        return lo + (v + 3) / 3 * (hi - lo)  # log10 from -3 to 0

    axis_line(0.0, cw, yb)
    for v, words in ((-3, "0.1%"), (-2, "1%"), (-1, "10%"), (0, "100%")):
        ax.plot([lx(v)] * 2, [yb, yb - 0.025], color=style.SECONDARY, linewidth=style.LINE)
        ax.text(lx(v), yb - 0.035, words, **tick)
    ax.plot([0.04] * 2, [yb, yb - 0.025], color=style.SECONDARY, linewidth=style.LINE)
    ax.text(0.04, yb - 0.035, "0", **tick)
    D.break_mark(ax, 0.12, yb, style.SECONDARY)
    for ry, (u, c, i) in ((yb + 0.2, (-0.3, -1.4, -1.9)), (yb + 0.09, (-0.9, -2.4, None))):
        ax.plot([0.0, cw], [ry, ry], color=style.HAIRLINE, linewidth=0.4, zorder=1)
        xi = lx(i) if i is not None else 0.04
        ax.plot([xi, lx(u)], [ry, ry], color=style.SECONDARY, linewidth=style.THREAD["focus"], zorder=2)
        D.mark(ax, lx(u), ry, "usual", False, 3.8)
        D.mark(ax, lx(c), ry, "careful", True, 3.4)
        D.mark(ax, xi, ry, "idtrack", True, 3.8)
    row1 = yb - 0.12
    caption(0.0, row1, "paired rows on a logarithmic axis;\na zero stands at its foot, past //")

    # 2. a difference in points with its interval, against a margin fixed beforehand
    def fx(v: float) -> float:
        return c2 + (v + 6) / 12 * cw

    ax.add_patch(Rectangle((fx(-2), yb), fx(2) - fx(-2), 0.26, facecolor=style.BAND, edgecolor="none", zorder=0))
    ax.plot([fx(0)] * 2, [yb, yb + 0.26], color=style.SECONDARY, linewidth=style.LINE, zorder=1)
    axis_line(c2, c2 + cw, yb)
    for v, words in ((0, "0"),):
        ax.plot([fx(v)] * 2, [yb, yb - 0.025], color=style.SECONDARY, linewidth=style.LINE)
        ax.text(fx(v), yb - 0.035, words, **tick)
    for ry, (est, a, b) in ((yb + 0.21, (1.5, 0.9, 2.2)), (yb + 0.13, (-0.5, -1.3, 0.2)),
                            (yb + 0.05, (-4.0, -5.0, -3.1))):
        ax.plot([fx(a), fx(b)], [ry, ry], color=style.INK, linewidth=0.7, zorder=3)
        D.mark(ax, fx(est), ry, "idtrack", True, 3.4)
    caption(c2, row1, "a difference in points, 95% interval;\ngrey, the margin fixed beforehand")
    # 3. a series on the releases: x is time, the releases a strip of volumes with their years
    floor = row1 - 0.47
    sax = place(fig, x0 + 0.04, bottom + floor, cw - 0.08, 0.15)
    sax.set_axis_off()
    sax.set_ylim(0, 1)
    scale = D.ground(sax, 88, 95, y=0.0, organism=ORGANISM, labels="all", marked={90: "dated", 93: "stated"})
    xs = [scale.x(r) for r in range(88, 96)]
    D.series(sax, xs, [0.9, 0.86, 0.88, 0.84, 0.87, 0.85, 0.88, 0.86], "idtrack", True, size=2.6)
    D.series(sax, xs, [0.62, 0.56, 0.5, 0.45, 0.4, 0.35, 0.3, 0.26], "usual", False, size=2.6)
    row2 = floor - 0.25
    caption(0.0, row2, "x is time: the releases as volumes;\nin ink a list’s date, open the stated")
    # 4. a paired slope: one line per route, from one list to the other
    sl, sr = c2 + 0.24, c2 + cw - 0.24
    for x, words in ((sl, "one list"), (sr, "the other")):
        ax.plot([x, x], [floor - 0.04, floor + 0.2], color=style.HAIRLINE, linewidth=0.5, zorder=1)
        ax.text(x, floor - 0.06, words, **tick)
    for kind, dated, a, b in (("usual", False, 0.2, 0.0), ("careful", True, 0.13, 0.13),
                              ("idtrack", True, 0.065, 0.075)):
        ax.plot([sl, sr], [floor + a, floor + b], color=style.ROUTE_GREY[kind], linewidth=style.THREAD["focus"],
                zorder=2)
        D.mark(ax, sl, floor + a, kind, dated, 3.4)
        D.mark(ax, sr, floor + b, kind, dated, 3.4)
    caption(c2, row2, "a paired slope: one line per route,\nfrom one list to the other")
    # 5. small multiples: one frame per organism, on shared axes
    base3 = row2 - 0.46
    frame = (cw - 0.1) / 3
    for k, organism in enumerate(("human", "mouse", "zebrafish")):
        f0 = k * (frame + 0.05)
        ax.plot([f0, f0, f0 + frame], [base3 + 0.17, base3, base3], color=style.SECONDARY, linewidth=style.LINE)
        ax.text(f0 + frame / 2, base3 + 0.22, organism, fontsize=style.SIZE["small"], color=style.INK,
                ha="center", va="center")
        for px, py in ((0.15, 0.08 + 0.02 * k), (0.5, 0.1 + 0.01 * k), (0.85, 0.13 - 0.03 * k)):
            D.mark(ax, f0 + px * frame, base3 + py, "idtrack", True, 2.8)
    caption(0.0, base3 - 0.04, "small multiples: one frame per\norganism or kind, on shared axes")
    # 6. an axis that does not start at zero says where it starts
    ax.plot([c2 + 0.2, c2 + cw], [base3, base3], color=style.SECONDARY, linewidth=style.LINE)
    ax.plot([c2 + 0.2, c2 + 0.2], [base3, base3 + 0.2], color=style.SECONDARY, linewidth=style.LINE)
    D.break_mark(ax, c2 + 0.2, base3 + 0.03, style.SECONDARY)
    for k, share in enumerate((0.45, 0.7, 0.9)):
        y_bar = base3 + 0.16 - k * 0.05
        ax.add_patch(Rectangle((c2 + 0.2, y_bar - 0.0175), (cw - 0.2) * share, 0.035, facecolor=style.HISTORY,
                               edgecolor="none", zorder=3))
    ax.text(c2 + 0.17, base3 + 0.03, "50%", fontsize=style.SIZE["small"], color=style.SECONDARY, ha="right",
            va="center")
    caption(c2, base3 - 0.04, "an axis that starts above zero\nbreaks (//) and says where it starts")
    return bottom


# ---- f: how a panel's words are read ------------------------------------------------------------------------------------


def _reading(fig, top: float) -> float:
    y = D.heading(fig, "f", "how a panel is read: its title states what it shows", LEFT, top)
    items = (
        (("the title", "what the panel shows, in words; its numbers are drawn beside the marks they count"),
         ("the note", "one grey line under the title, where it is needed")),
        (("the halves", "each experiment’s rules were fixed on its open half; its held-out half was scored once"),
         ("†", "a number computed after the held-out half was opened (Supplementary Table 3)")),
    )
    yy = y - 0.01
    for pair in items:
        lowest = yy
        for k, (head, words) in enumerate(pair):
            x = INDENT + k * 2.5
            fig.text(x / W, yy / HEIGHT, head, fontsize=style.SIZE["small"], fontweight="bold", va="top",
                     ha="left", color=style.INK)
            body = _wrap(words, 54)
            fig.text((x + 0.5) / W, yy / HEIGHT, body, fontsize=style.SIZE["small"], va="top", ha="left",
                     color=style.SECONDARY, linespacing=1.1)
            lowest = min(lowest, yy - style.LEAD["small"] * (body.count("\n") + 1))
        yy = lowest - 0.02
    return yy


def draw(repository: Path, data: Path | None = None):
    """The sheet: panels placed by hand, in inches from the sheet's foot."""
    fig = style.figure(HEIGHT)
    top = HEIGHT - 0.04
    top = _history(fig, top) - GAP
    top = _hues(fig, top) - GAP
    top = _objects(fig, top) - GAP
    bottom = min(_marks(fig, top, 1.76), _forms(fig, top, 1.76))
    _reading(fig, bottom - 1.2 * GAP)
    return fig
