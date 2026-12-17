"""Extended Data Figure 1 of the paper: how to read the figures. One sheet teaches the language the main figures
are drawn in, and only that: the method's four steps with the marks of what happens to an identifier, the four hues,
and the marks of the routes with what fills a bar, each drawn by the function that draws it in the main figures
(`fig1_idea`, `draw`).

Panels: a, the method's four steps on every row of the stored cases of Figure 1 (`fig1_idea.graph` with every group: one
gene under two names, one name on two genes, a new id under the same name, an id that ends, an identifier of another
database), under the two lists dating themselves, with the key of every mark of the lanes (`lanes_key`: a name read at
its list's date and another database's identifier, given no release, read at the last release that has it, keyed apart,
as the lanes draw them, and the successor by transcripts in the derived link's fill); b, the four hues and the greys,
each with its one meaning and as it is drawn, in a drawing and in a panel of data, the link that IDTrack derives from
Ensembl's record and the link it infers each on a line of its own under its hue; c, the marks of the routes, of the
release a list's developers state (the open box of Figure 2f and Extended Data Figure 3a) and of what a route makes of a
case, and three bars with the key of what fills a bar.

Panel a draws real rows of the two samples that Figure 1 opens on, read from the stored cases (`paper.cases`); the
bars of panel c are made for the drawing. The sheet prints no result.
"""
from __future__ import annotations

from pathlib import Path

from matplotlib.patches import Rectangle

from idtrack_reproducibility.paper import cases as C
from idtrack_reproducibility.paper.figures import blank, fig1_idea, style
from idtrack_reproducibility.paper.figures import draw as D

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "draw", "lanes_key"]

HEIGHT = 6.19
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 3
"""The lettered panels, a to c."""
HEADLINE = "How to read the figures: the four steps, the hues and the marks."

W = style.WIDTH
LEFT = style.MARGIN + 0.01
INDENT = LEFT + 0.16
"""Where a panel's title and its drawing begin (the letter stands in the margin before it)."""
RIGHT = W - style.MARGIN - 0.01
GAP = 0.13
"""The space between two panels (in)."""


def _say(ax, x: float, y: float, text: str, size: str = "small", color: str = style.INK, z: float = 8, **kw):
    """Words on a blank axis whose units are inches."""
    opts = {"ha": "left", "va": "center", "linespacing": 1.1, **kw}
    return ax.text(x, y, text, fontsize=style.SIZE[size], color=color, zorder=z, **opts)


def _canvas(fig, top: float, height: float):
    """A blank axis the width of the sheet whose units are inches from its lower left corner, from `top` down
    `height`."""
    return blank(fig, 0.0, top - height, W, height, xlim=(0, W), ylim=(0, height))


def _tie(ax, x: float, y: float, size: float, z: float = 7) -> None:
    """The one mark of a tie in every figure, centred on (x, y), `size` inches wide (`draw.tied`)."""
    D.tied(ax, x - size / 2, y - size / 2, size, size, z=z)


def _bar(ax, x: float, y: float, length: float, share: float, height: float, fill: str, hatch: bool = False) -> None:
    """A bar on its track, from zero (`x`) to `share` of `length`."""
    ax.add_patch(Rectangle((x, y - height / 2), length, height, facecolor=style.LANE, edgecolor="none", zorder=2))
    ax.add_patch(Rectangle((x, y - height / 2), share * length, height, facecolor=fill,
                           edgecolor=style.EXTERNAL if hatch else "none", hatch="//////" if hatch else None,
                           linewidth=0.5 if hatch else 0.0, zorder=3))


# ---- a: the four steps, on every row of Figure 1's cases ---------------------------------------------------------------


def _steps(fig, top: float) -> float:
    """Panel a: the line of the four steps (`fig1_idea.steps`) and Figure 1's drawing with every group of the stored
    cases (`fig1_idea.graph`), and under it the key of the lanes' marks (`lanes_key`). Returns the panel's foot."""
    c = C.load("fig1")
    y = D.heading(fig, "a", f"history travel in {len(fig1_idea.STEPS)} steps, on "
                            f"{len(fig1_idea.EVERY) + 1 if c is None else len(c['groups']) + 1} things that can "
                            "happen to a row", LEFT, top)
    y = fig1_idea.steps(fig, INDENT, y - 0.015)
    if c is None:
        ax = _canvas(fig, y - 0.02, 1.0)
        D.awaiting(ax, "the cases of the illustration (idtrack-repro paper cases)", frame=False)
        return y - 1.02
    needs = fig1_idea._heights(c, fig1_idea.EVERY)["height"]
    ax = _canvas(fig, y - 0.02, needs)
    fig1_idea.graph(ax, c, fig1_idea.EVERY)
    foot = y - 0.02 - needs
    room = KEY_LINES * (style.LEAD["small"] + 0.015) + 0.01
    key = _canvas(fig, foot, room)
    lanes_key(key, fig1_idea.EDGE, room - 0.5 * style.LEAD["small"] - 0.005, RIGHT)
    return foot - room


KEY_LINES = 3
"""The lines of panel a's key under the drawing (`lanes_key` breaks its entries over them)."""


def _ribbon_derived(ax, x: float, y: float, length: float) -> None:
    """A stretch of a path on the successor by transcripts, as a drawing draws it: a ribbon in the derived link's
    fill (`draw.successor`: pale blue with a blue outline), as thick as a path of Ensembl's record."""
    thick = style.RIBBON["path"] / 72
    D.successor(ax, x, y - thick / 2, length, thick, z=4)


def lanes_key(ax, x: float, y: float, right: float) -> int:
    """The key of panel a's lanes, from (x, y) on lines `style.LEAD["small"]` + 0.015 in apart, broken where an entry
    would pass `right`: each mark drawn as the lanes draw it (`fig1_idea.graph`), then its words. A name and another
    database's identifier are keyed apart, each with the mark at which the drawing reads it: a name at its list's
    date (the open square); the identifier of another database, which the drawing's case gives no release, at the
    last release that has it, as IDTrack reads any string given no release where the target release lacks it (the
    filled square). The key says that it was given no release, so that it is not read as a rule for an identifier
    of another database. Returns the number of lines drawn."""
    def band(at: float, says: str, knot: str) -> float:
        D.tinted(ax, at, y_ - 0.045, 0.2, 0.09, "external", says, z=3)
        D.knot(ax, knot, at + 0.1, y_, size=4.8, z=8)
        return 0.2

    def name(at: float) -> float:
        return band(at, "a name", "inferred")

    def other(at: float) -> float:
        return band(at, "another database’s ID", "answer_external")

    def record(at: float) -> float:
        D.ribbon(ax, [at, at + 0.2], [y_, y_], "record", "path", z=4)
        return 0.2

    def version(at: float) -> float:
        D.ribbon(ax, [at, at + 0.12], [y_, y_], "record", "path", z=4)
        D.knot(ax, "version", at + 0.06, y_, size=6.6, z=7)
        return 0.12

    def ends(at: float) -> float:
        D.ribbon(ax, [at, at + 0.12], [y_, y_], "record", "path", z=4)
        D.knot(ax, "retirement", at + 0.12, y_, size=7.0, z=7)
        return 0.13

    def derived(at: float) -> float:
        _ribbon_derived(ax, at, y_, 0.2)
        return 0.2

    def inferred(at: float) -> float:
        D.ribbon(ax, [at + 0.03, at + 0.21], [y_, y_], "inferred", "path", z=5)
        for end in (at + 0.03, at + 0.21):
            D.knot(ax, "inferred", end, y_, size=4.8, z=8)
        return 0.24

    def gene(at: float) -> float:
        D.knot(ax, "answer", at + 0.03, y_, size=6.4, z=7)
        return 0.06

    def tie(at: float) -> float:
        fig1_idea._tie(ax, at + 0.035, y_)
        return 0.07

    def none(at: float) -> float:
        D.knot(ax, "none", at + 0.035, y_, size=6.4, z=7)
        return 0.07

    items = ((name, "a name, read at its list’s date"),
             (other, "another database’s ID given no release, read at its last release"),
             (record, "Ensembl’s record"), (version, "a new version"), (ends, "the ID ends"),
             (derived, "the successor by transcripts"), (inferred, "an inferred link"), (gene, "a gene"),
             (tie, "a tie"), (none, "no gene"))
    at, y_, lines = x, y, 1
    for mark, words in items:
        long = D.measure(ax.figure, words, "small") + 0.32
        if at > x and at + long > right:
            at, y_, lines = x, y_ - style.LEAD["small"] - 0.015, lines + 1
        wide = mark(at)
        said = _say(ax, at + wide + 0.045, y_, words, color=style.INK, va="center_baseline")  # one baseline a line
        at += wide + 0.045 + D.text_width(said) + 0.15
    if lines > KEY_LINES:
        raise ValueError(f"panel a's key takes {lines} lines and has room for {KEY_LINES}: set KEY_LINES")
    return lines


# ---- b: the hues -------------------------------------------------------------------------------------------------------


def _hues(fig, top: float) -> float:
    """Panel b: each hue as a swatch with its word and its one meaning, then as it is drawn: in a drawing (a path
    and its knots) and in a panel of data (what fills a bar). Under blue and under green, on a line of their own, the
    link that IDTrack derives from Ensembl's record (the successor by transcripts) and the link it infers, each as a
    drawing draws it and as it fills a bar. Returns the panel's foot."""
    y = D.heading(fig, "b", "4 hues, each with one meaning; everything else is gray", LEFT, top)
    pitch = 0.15
    lines = 7  # the blue and the green rows take two each
    height = 0.14 + lines * pitch
    ax = _canvas(fig, y - 0.01, height)
    mean_x, draw_x, data_x = 0.88, 2.5, 3.92
    head = height - 0.06
    for x, words in ((mean_x, "its meaning"), (draw_x, "in a drawing"), (data_x, "in a panel of data")):
        _say(ax, x, head, words, color=style.SECONDARY)
    rows = (("blue", style.HISTORY, "Ensembl’s record"),
            ("green", style.EXTERNAL, "a name or another database’s ID"),
            ("orange", style.EVENT, "another gene"),
            ("magenta", style.HANDOFF, "a change of genome assembly"),
            ("grays", style.SECONDARY, "the routes, the tracks, the words"))
    line = 0
    for word, colour, meaning in rows:
        yc = height - 0.14 - (line + 0.5) * pitch
        line += 2 if word in ("blue", "green") else 1
        if word == "grays":
            for j, g in enumerate((style.INK, style.SECONDARY, style.MUTED, style.LANE)):
                ax.add_patch(Rectangle((INDENT + j * 0.042, yc - 0.03), 0.036, 0.06, facecolor=g, edgecolor="none"))
        else:
            ax.add_patch(Rectangle((INDENT, yc - 0.03), 0.16, 0.06, facecolor=colour, edgecolor="none"))
        _say(ax, INDENT + 0.22, yc, word, "label")
        _say(ax, mean_x, yc, meaning)
        x, d = draw_x, data_x
        lower = yc - pitch  # the second line of a hue: the link drawn in its tint
        if word == "blue":
            D.ribbon(ax, [x, x + 0.26], [yc, yc], "record", "path")
            D.knot(ax, "version", x + 0.13, yc, size=6.6, z=7)
            _say(ax, x + 0.32, yc, "a path, a new version")
            _bar(ax, d, yc, 0.16, 1.0, 0.06, style.HISTORY)
            _say(ax, d + 0.2, yc, "recorded")
            _ribbon_derived(ax, x, lower, 0.26)
            _say(ax, x + 0.32, lower, "a derived link")
            D.successor(ax, d, lower - 0.03, 0.16, 0.06, z=3.1)
            _say(ax, d + 0.2, lower, "derived")
        elif word == "green":
            D.tinted(ax, x, yc - 0.045, 0.26, 0.09, "external", "a name; another database’s ID", z=3)
            D.knot(ax, "inferred", x + 0.08, yc, size=4.8)
            D.knot(ax, "answer_external", x + 0.18, yc, size=4.8)
            _say(ax, x + 0.32, yc, "a name, an ID")
            D.hop(ax, x + 0.03, lower + 0.022, x + 0.23, lower - 0.022, "path", size=4.4)
            _say(ax, x + 0.32, lower, "an inferred link")
            _bar(ax, d, lower, 0.16, 1.0, 0.06, style.ground("inferred"), hatch=True)
            _say(ax, d + 0.2, lower, "inferred")
        elif word == "orange":
            ax.annotate("", (x + 0.24, yc - 0.025), (x + 0.03, yc + 0.03), zorder=7,
                        arrowprops={"arrowstyle": "-|>", "color": style.EVENT, "lw": 0.9, "mutation_scale": 5,
                                    "shrinkA": 0, "shrinkB": 0, "connectionstyle": "arc3,rad=-0.3"})
            _say(ax, x + 0.32, yc, "onto another gene’s row")
            _bar(ax, d, yc + 0.012, 0.16, 0.8, 0.04, style.MUTED)
            ax.add_patch(Rectangle((d, yc - 0.032), 0.05, 0.018, facecolor=style.HARM, edgecolor="none", zorder=3))
            _say(ax, d + 0.2, yc, "on another gene")
        elif word == "magenta":
            ax.plot([x + 0.05, x + 0.05], [yc - 0.055, yc + 0.055], color=style.HANDOFF, linewidth=0.6,
                    dashes=(2.0, 1.6))
            D.knot(ax, "assembly", x + 0.05, yc, size=5.0)
            _say(ax, x + 0.14, yc, "on an axis or a lane")
        else:
            D.lane(ax, x, x + 0.26, yc)
            _say(ax, x + 0.32, yc, "a lane, a track")
            for j, kind in enumerate(("idtrack", "careful", "usual")):
                ax.add_patch(Rectangle((d + j * 0.055, yc - 0.03), 0.05, 0.06, facecolor=style.ROUTE_GREY[kind],
                                       edgecolor="none"))
            _say(ax, d + 0.2, yc, "the 3 routes")
    return y - 0.01 - height


# ---- c: the marks of the routes, the verdicts and the bars -------------------------------------------------------------


def _marks(fig, top: float) -> float:
    """Panel c: at the left the marks of the routes (each form of a mark before its own words), the open box of the
    release a list's developers state (drawn over a list's row in Figure 2f and Extended Data Figure 3a), and the
    marks of what a route makes of a case; at the right three bars on their tracks, filled by the evidence of their
    answers, with an answer on another gene under a bar, an interval and a dashed threshold, and under them the key
    of the fills (`draw.fills`). Returns the panel's foot."""
    y = D.heading(fig, "c", "one mark for each route; a bar is filled by the evidence of its answers", LEFT, top)
    pitch = 0.128
    height = 0.05 + 10 * pitch
    ax = _canvas(fig, y - 0.01, height)
    bottom = y - 0.01 - height
    routes = ((("usual", False, "the usual route: exact matching, the current table", False),),
              (("careful", True, "the careful route: what an expert would assemble", False),),
              (("idtrack", True, D.CALLED[True], True),),
              (("idtrack", False, D.CALLED[False], False),),
              (("other", False, D.TRIANGLE[False], False), ("other", True, D.TRIANGLE[True], False)),
              (("list", False, "the release a list’s developers state", False),))
    yy = height - 0.07
    for forms in routes:  # a mark's two forms stand on one line, each before its own words
        x = INDENT + 0.04
        for kind, dated, words, bold in forms:
            D.mark(ax, x, yy, kind, dated, 3.8, color=style.INK if kind == "list" else None)
            text = _say(ax, x + 0.08, yy, words, fontweight="bold" if bold else "normal")
            x += 0.08 + D.text_width(text) + 0.14
        yy -= pitch
    # what a route makes of a case
    yy -= 0.5 * pitch
    _say(ax, INDENT, yy, "what a route makes of a case", color=style.SECONDARY)
    for line in ((("right", "the right gene"), ("lost", "no gene"), ("another", "another gene")),
                 (("tie", "a tie that includes the right gene"),)):
        yy -= pitch
        x = INDENT + 0.04
        for kind, words in line:
            if kind == "tie":
                _tie(ax, x, yy, 0.065)
            else:
                D.verdict(ax, kind, x, yy, size=5.2)
            text = _say(ax, x + 0.08, yy, words)
            x += 0.08 + D.text_width(text) + 0.14
    # three bars on their tracks, filled by the evidence of their answers
    label, track, length = 3.4, 3.52, 0.9
    bars = (("usual", "usual", 0.52, False, None, None), ("careful", "careful", 0.8, False, 0.05, None),
            ("IDTrack", "idtrack", 0.9, True, 0.02, (0.86, 0.93)))
    base = height - 0.07
    for k, (words, kind, share, parts, harm, interval) in enumerate(bars):
        by = base - k * 0.14
        _say(ax, label - 0.11, by, words, ha="right", fontweight="bold" if kind == "idtrack" else "normal")
        D.mark(ax, label - 0.04, by, kind, kind != "usual", 3.6)
        _bar(ax, track, by, length, 0.62 if parts else share, 0.06, style.HISTORY if parts else
             style.ROUTE_GREY[kind])
        if parts:
            D.successor(ax, track + 0.62 * length, by - 0.03, 0.14 * length, 0.06, z=3.1)
            ax.add_patch(Rectangle((track + 0.76 * length, by - 0.03), (share - 0.76) * length, 0.06,
                                   facecolor=style.ground("inferred"), edgecolor=style.EXTERNAL, hatch="//////",
                                   linewidth=0.5, zorder=3.2))
        if harm:
            ax.add_patch(Rectangle((track, by - 0.055), harm * length, 0.017, facecolor=style.HARM,
                                   edgecolor="none", zorder=3))
        if interval:
            a, b = (track + v * length for v in interval)
            ax.plot([a, b], [by, by], color=style.INK, linewidth=0.6, zorder=4)
            for v in (a, b):
                ax.plot([v, v], [by - 0.02, by + 0.02], color=style.INK, linewidth=0.6, zorder=4)
    ceiling = track + 0.96 * length
    ax.plot([ceiling, ceiling], [base - 0.36, base + 0.06], color=style.INK, linewidth=0.6, dashes=(2.0, 1.6),
            zorder=4)
    _say(ax, track + length + 0.06, base, "a whisker:", color=style.SECONDARY)
    _say(ax, track + length + 0.06, base - 0.11, "a 95% interval", color=style.SECONDARY)
    _say(ax, track + length + 0.06, base - 0.25, "dashed:", color=style.SECONDARY)
    _say(ax, track + length + 0.06, base - 0.36, "a threshold", color=style.SECONDARY)
    fills_top = bottom + base - 0.5
    D.fills(fig, 2.72, fills_top, (("record", "Ensembl’s gene history"),
                                   ("walked", "the events of transcripts and\ntranslations, walked plainly"),
                                   ("successor", "the successor by transcripts"), ("inferred", "an inferred link")))
    D.fills(fig, 4.2, fills_top, (("several", "the careful route"), ("none", "no history"),
                                  ("harm", "another gene")))
    return bottom


def draw(repository: Path, data: Path | None = None):
    """The sheet: panels placed by hand from the top down, in inches from the sheet's foot, at the sizes of a sheet
    read at the printed width (`style.printed`)."""
    with style.printed():
        fig = style.figure(HEIGHT)
        fig.canvas.draw()  # a renderer, for the widths of words
        top = HEIGHT - style.MARGIN - 0.01
        top = _steps(fig, top) - GAP
        top = _hues(fig, top) - GAP
        foot = _marks(fig, top)
        if foot < style.MARGIN:
            raise ValueError(f"the last panel ends {style.MARGIN - foot:.3f} in under the sheet: set HEIGHT")
        return fig
