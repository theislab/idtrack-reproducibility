"""The second reference sheet of the figures' language: the objects and the forms. Things are objects and histories
are ribbons: a gene list is a page, a release a volume on the shelf, a date a stamp, an answer an open record; an
identifier's history is a ribbon on a lane, in the hue of what carries it. Every object and every form a panel may
take is drawn once, by the function that draws it in the figures (`draw`, `panels`), on one sheet of the text
width.

Everything on the sheet is a schematic: its identifiers are letters and its values are made for the drawing; the
shelf's years alone are those of the releases shown (IDTrack's own table).
"""
from __future__ import annotations

from pathlib import Path

from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures import panels as P

__all__ = ["draw"]

HEIGHT = 6.69
ORGANISM = "homo_sapiens"
FIRST, LAST = 96, 115
"""The releases of the sheet's shelf."""
THREADS = {
    "ENSA": {"versions": [["ENSA.1", 96, 100], ["ENSA.2", 101, 106], ["ENSA.3", 107, 115]]},
    "ENSB": {"versions": [["ENSB.1", 96, 109]]},
    "ENSC": {"versions": [["ENSC.1", 100, 115]]},
    "ENSD": {"versions": [["ENSD.1", 96, 109]]},
    "ENSE": {"versions": [["ENSE.1", 96, 108]]},
}
"""The schematic's gene ids, as the stored cases hold a thread: its versions with their first and last release."""
READS = (
    {"gene": "ENSA", "by": "name", "read_at": 104, "to_release": 115, "status": "converted",
     "steps": [{"reason": "new_version", "from": "ENSA.2", "to": "ENSA.3", "old_release": 106, "new_release": 107}]},
    {"gene": "ENSB", "by": "id", "read_at": 104, "to_release": 115, "status": "converted",
     "steps": [{"reason": "merge", "from": "ENSB.1", "to": "ENSA.3", "old_release": 109, "new_release": 110}]},
    {"gene": "ENSD", "by": "id", "read_at": 104, "to_release": 115, "status": "converted",
     "steps": [{"reason": "bridge_near", "from": "ENSD.1", "to": "a name", "release": 109},
               {"reason": "bridge_far", "from": "a name", "to": "ENSC.1", "release": 110}]},
    {"gene": "ENSE", "by": "id", "read_at": 104, "to_release": 115, "status": "no_conversion", "steps": []},
)
"""The schematic's readings, as the stored cases hold one: the row's gene id, how it is read, where, and the steps
of its path (`panels.follow`)."""


def _heading(fig, letter: str, title: str, top: float) -> None:
    style.letter(fig, letter, style.MARGIN, top)
    fig.text((0.17 + style.MARGIN) / style.WIDTH, top / fig.get_figheight(), title, fontsize=style.SIZE["title"],
             fontweight="bold", va="top", ha="left", color=style.INK)


def _say(ax, x: float, y: float, text: str, size: str = "small", color: str = style.SECONDARY, ha: str = "left",
         va: str = "center", weight: str = "normal") -> None:
    ax.text(x, y, text, fontsize=style.SIZE[size], color=color, ha=ha, va=va, fontweight=weight, linespacing=1.1,
            zorder=8)


def _pages(fig, top: float) -> float:
    """A page with its rows, the join column, a ground under a row, a stamp."""
    _heading(fig, "a", "a gene list is a page; two pages are joined row by row; a date is a stamp", top)
    height = 0.72
    ax = blank(fig, 0.0, top - 0.18 - height, style.WIDTH, height, xlim=(0, style.WIDTH), ylim=(0, height))
    rows = (("identifier A", "name one", "name one", "right"), ("identifier B", "name two", "name 2", "lost"),
            ("identifier C", "name three", "name four", "another"),
            ("identifier D", "name four", "name three", "another"))
    width, x1, gap, foot = 1.2, 0.2, 0.5, 0.18
    x2 = x1 + width + gap
    grounds = {k: (("another", "the join’s arrow") if r[3] == "another" else ("external", "the name in bold"))
               for k, r in enumerate(rows) if r[3] != "right"}
    ys = []
    for x, column, words in ((x1, 1, "a list"), (x2, 2, "another list")):
        ys = D.listing(ax, x, foot, width, words, None, [(r[0], r[column]) for r in rows], pitch=0.08, top=0.13,
                       foot=0.04, split=0.66, grounds=grounds, bold=list(grounds))
    D.join(ax, x1 + width + 0.03, x2 - 0.03, ys, [r[3] for r in rows], [None, None, 3, 2])
    _say(ax, (x1 + width + x2) / 2, ys[0] + 0.07, "by name", "note", style.INK, "center", weight="bold")
    D.stamp(ax, x2 + width - 0.2, foot - 0.07, "release 104", "2021", width=0.66, height=0.16, angle=-4)
    x = x2 + width + 0.3
    for k, (kind, words) in enumerate((("right", "the rows meet"), ("lost", "a row finds no partner"),
                                       ("another", "a row meets another gene’s row"))):
        D.verdict(ax, kind, x, height - 0.1 - k * 0.13, size=5.0)
        _say(ax, x + 0.1, height - 0.1 - k * 0.13, words)
    _say(ax, x - 0.04, height - 0.45, "a page with its rows: draw.listing; the join:\ndraw.join; a ground under a "
         "row (a tint, never\nalone): draw.tinted; a stamp: draw.stamp", va="top")
    return top - 0.18 - height


def _shelf(fig, top: float):
    """The shelf, a list dating itself under it, and the lanes with the ribbons on the shelf's releases."""
    _heading(fig, "b", "a release is a volume on the shelf; a list dates itself; a history is a ribbon on a lane",
             top)
    height = 1.7
    ax = blank(fig, 0.0, top - 0.18 - height, style.WIDTH, height, xlim=(0, style.WIDTH), ylim=(0, height))
    years, first_name, _ = D.release_context(ORGANISM, list(range(FIRST, LAST + 1)))
    assemblies = {r: first_name for r in range(FIRST, LAST + 1)}
    board, tall = 1.29, 0.27
    at = P.Columns(D.shelf(ax, 1.0, 3.7, board, FIRST, LAST, years, assemblies, height=tall,
                           raised={103: 0.06, 104: 0.06}, asked=LAST))
    x_end = at.end(LAST)
    _say(ax, 0.92, board + 0.14, "the shelf: draw.shelf\na volume: draw.volume", ha="right")
    _say(ax, x_end + 0.08, board + 0.17, "the release asked, in ink;\ndrawn out: the releases\na list is dated to")
    # a list dating itself
    xs = [at(r) for r in range(FIRST, LAST + 1)]
    values = [900, 700, 520, 380, 240, 110, 40, 0, 0, 60, 150, 260, 300, 420, 520, 610, 700, 760, 820, 900]
    D.dating_strip(ax, xs, values, board - 0.27, 0.1, max(values), 0.62 * at.centre[0])
    _say(ax, 0.92, board - 0.22, "ids not found (log):\ndraw.dating_strip", ha="right")
    _say(ax, x_end + 0.08, board - 0.22, "0 of 30,000 at 103–104", "tick", style.INK)
    # the lanes and the readings on them
    lanes = {"ENSA": 0.86, "ENSB": 0.71, "ENSC": 0.56, "ENSD": 0.41, "ENSE": 0.26}
    for gene, y in lanes.items():
        P.lane_of(ax, at, THREADS[gene], y, FIRST, LAST)
        _say(ax, 0.92, y, f"gene id {gene[-1]}", "note", style.INK, "right")
    drawn: set = set()
    ends = [P.follow(ax, at, read, lanes, lead=k == 0, drawn=drawn) for k, read in enumerate(READS)]
    _say(ax, at(104) - 0.06, lanes["ENSA"] + 0.075, "a name", "tick", style.INK, "right")
    D.answer(ax, x_end, lanes["ENSA"], "the gene", "its id")
    D.answer(ax, x_end, lanes["ENSC"], "a gene", "its id")
    stop = at.end(108)
    D.ribbon(ax, [at(104), stop], [lanes["ENSE"]] * 2, "record", "path")
    D.knot(ax, "retirement", stop, lanes["ENSE"], size=7.0, z=7)
    D.answer(ax, x_end, lanes["ENSE"], None)
    assert ends == ["ENSA", "ENSA", "ENSC", None]
    _say(ax, at(105), lanes["ENSB"] - 0.075, "two ids merge", "tick")
    _say(ax, at(111) + 0.05, lanes["ENSD"], "an inferred link", "tick")
    _say(ax, stop + 0.07, lanes["ENSE"], "ends: no successor", "tick")
    ax.plot([at(104)] * 2, [lanes["ENSE"], board - 0.03], color=style.SECONDARY, linewidth=style.LINE,
            dashes=(1.0, 1.6), zorder=1.6)
    for n, (x, y) in enumerate(((at(102), board - 0.22), (at(104) + 0.14, lanes["ENSA"]),
                                (at(112), lanes["ENSA"]), (x_end + 0.78, lanes["ENSA"])), start=1):
        D.numeral(ax, x, y, n)
    _say(ax, x_end + 0.08, 0.71, "a lane: panels.lane_of; a reading\non the lanes: panels.follow")
    _say(ax, x_end + 0.08, 0.41, "an answer: draw.answer; a step:\ndraw.numeral; the key: draw.carried_key")
    D.carried_key(ax, 0.07, 0.08, (("record", "Ensembl’s record"), ("inferred", "a name, another database’s id"),
                                   ("another", "another gene"), ("assembly", "a change of assembly")),
                  (0.0, 1.2, 1.63, 0.95))
    return top - 0.18 - height


def _record(fig, top: float) -> float:
    """The open record, the four statements, a gene model with its molecules."""
    _heading(fig, "c", "an answer is an open record; it rests on statements; a gene model carries its molecules",
             top)
    height = 0.77
    ax = blank(fig, 0.0, top - 0.18 - height, style.WIDTH, height, xlim=(0, style.WIDTH), ylim=(0, height))
    cx, page_top = D.open_volume(ax, 0.1, 0.09, 1.5, 0.62)
    _say(ax, 0.16, page_top - 0.06, "release asked")
    _say(ax, 0.16, page_top - 0.19, "the gene", "title", style.INK, weight="bold")
    _say(ax, 0.16, page_top - 0.36, "gene     its id\nprotein  its id")
    _say(ax, cx + 0.06, page_top - 0.06, "this answer rests on")
    for k, (rests, words) in enumerate((("inferred", "a name"), ("record", "the record"))):
        y = page_top - 0.18 - k * 0.1
        D.ribbon(ax, [cx + 0.06, cx + 0.23], [y, y], rests, "path", z=5)
        _say(ax, cx + 0.29, y, words, color=style.INK)
    for k, words in enumerate(("its id elsewhere", "its protein’s")):
        y = page_top - 0.4 - k * 0.09
        D.knot(ax, "answer_external", cx + 0.09, y, size=4.6)
        _say(ax, cx + 0.15, y, words, color=style.INK)
    _say(ax, 0.1, 0.035, "draw.open_volume")
    x = 1.95
    _say(ax, x, height - 0.02, "the statements an answer can rest on\n(draw.statement): the old gene grey, "
         "the answer ink", va="top")
    for k, (kind, (words, _)) in enumerate(D.STATEMENTS.items()):
        y = height - 0.27 - k * 0.14
        D.statement(ax, kind, x + 0.2, y, size=0.95)
        D.statement(ax, kind, x + 0.56, y, size=0.62)
        _say(ax, x + 0.76, y, words.replace(" that was", "\nthat was"), "note", style.INK)
    gx = 3.98
    exons_old = ((0, 900), (2600, 2900), (5200, 5500), (8200, 9400))
    exons_new = ((0, 900), (2600, 2900), (4100, 4300), (5200, 5500), (8200, 10000))
    D.gene_model(ax, gx, gx + 1.08, 0.54, 0, 9400, exons_old, "+", (0, 10400), color=style.MUTED, height=4.4)
    D.gene_model(ax, gx, gx + 1.08, 0.33, 0, 10000, exons_new, "+", (0, 10400), color=style.INK, height=4.4)
    D.molecules(ax, gx + 0.5, 0.66, 1700, 100, columns=12)
    _say(ax, gx + 0.5 + 0.33, 0.68, "1,700", color=style.INK)
    _say(ax, gx, 0.45, "an earlier release")
    _say(ax, gx, 0.24, "a later release")
    _say(ax, gx, 0.16, "draw.gene_model, to scale;\na bead: 100 molecules", va="top")
    return top - 0.18 - height


def _forms(fig, top: float) -> None:
    """The forms of a panel, each as a schematic without data."""
    _heading(fig, "d", "the forms of a panel (schematics, no data)", top)
    w, h = style.WIDTH, HEIGHT
    t = top - 0.18

    def words(x: float, yy: float, text: str) -> None:
        fig.text(x / w, yy / h, text, fontsize=style.SIZE["small"], color=style.SECONDARY, va="top", ha="left",
                 linespacing=1.1)

    # rows on their track
    ax = place(fig, 1.95, t - 0.55, 0.6, 0.42)
    D.rows(ax, [
        D.Row("the usual route", "usual", 0.35, 0.06, dated=False, reading="today"),
        D.Row("a route that walks the record", "careful", 0.8, 0.12, dated=True, reading="dated", rests="record",
              statements=("record",), low=0.74, high=0.85),
        D.Row("IDTrack", "idtrack", 0.84, 0.12, dated=False, reading="every", bold=True,
              parts=((0.7, "record"), (0.14, "inferred")), statements=("record", "keys"), low=0.79, high=0.88)],
        limits=(0, 1), ticks=(0, 1), label_width=138, axis=False,
        columns={"value": (20, "right"), "harm": (44, "another\ngene")})
    D.fills(fig, 3.42, t - 0.02, (("record", "answers on Ensembl’s record"), ("inferred", "on an inferred link"),
                                  ("none", "a route that reads no history"),
                                  ("harm", "an answer on another gene")), pitch=0.1)
    words(0.05, t - 0.02, "rows (draw.rows): a bar’s fill is\nwhat its answers rest on")
    # paired rows on a logarithmic axis
    ax = place(fig, 1.6, t - 1.24, 0.95, 0.5)
    D.paired(ax, [
        D.Pair("a count table of names", "rows", 0.30, 0.004, "3,000", "40", between=0.03, harm="12",
               case=("an old name", "today’s name, its id")),
        D.Pair("old gene ids", "ids", 0.02, 0.0006, "200", "6", harm="0"),
        D.Pair("names in papers", "names", 0.12, None, "21", "")],
        limits=(0.0003, 0.6), ticks=(0.001, 0.01, 0.1), label_width=108, show_harm=True)
    words(0.05, t - 0.62, "paired rows on a log axis\n(draw.paired)")
    # a unit chart, and a labelled verdict matrix
    ax = blank(fig, 0.0, t - 1.93, w, 0.5, xlim=(0, w), ylim=(0, 0.5))
    D.units(ax, 0.1, 0.47, ((9, "ink", "counted"), (4, "record", "on the record"), (2, "inferred", "inferred"),
                            (1, "another", "another gene"), (44, "grey", "the rest")),
            columns=20, pitch=0.05, size=0.036, key_pitch=0.09)
    ax.text(0.1, 0.27, "a unit chart\n(draw.units)", fontsize=style.SIZE["small"], color=style.SECONDARY, va="top",
            ha="left", linespacing=1.1)
    D.verdicts(ax, 3.05, 0.45, ("one case", "another"), (("by gene id", "usual", False),
                                                         ("the record", "careful", True),
                                                         ("IDTrack", "idtrack", True)),
               (("right", "lost"), ("right", "another"), ("right", None)),
               counts=(("3,897", None), ("3,897", "323"), ("3,897", None)), dx=0.52, dy=0.105)
    ax.text(w - 0.05, 0.02, "a verdict matrix (draw.verdicts)", fontsize=style.SIZE["small"],
            color=style.SECONDARY, va="center", ha="right")
    # small multiples on one release axis, a paired slope, a series, an awaited panel
    base = t - 2.33
    axes, scale = P.multiples(fig, 0.3, base, 1.4, (0.16, 0.16), 100, 110, gap=0.04,
                              ylims=((0.0, 1.0), (0.0, 1.0)), labels="none", years=False,
                              marked={104: "dated", 108: "stated"})
    D.tally(axes[0], scale, 0.0, {101: 1, 104: 2}, {102: 1, 104: 3, 105: 1}, 0.19)
    D.tally(axes[1], scale, 0.0, {103: 2, 106: 1}, {104: 1, 107: 2}, 0.24)
    D.span(axes[1], scale, 102, 106, 0.85, color=style.MUTED, weight=0.7)
    D.mark(axes[1], scale.x(104), 0.85, "list", True, 3.0)
    words(1.78, base + 0.3, "small multiples on\none release axis\n(panels.multiples)")
    ax = place(fig, 3.15, base + 0.1, 0.62, 0.22)
    ax.set_ylim(0, 1)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    D.slope(ax, (("a list", 0.35, 0.8), ("", 0.5, 0.72), ("", 0.2, 0.6), ("", 0.62, 0.9)),
            heads=("usual", "IDTrack"), lead=(0,))
    words(2.72, base + 0.46, "a paired slope (draw.slope)")
    ax = place(fig, 4.1, base + 0.03, 0.3, 0.26)
    D.series(ax, [0, 1, 2, 3], [0.7, 0.75, 0.72, 0.8], "idtrack", True, size=2.4)
    D.series(ax, [0, 1, 2, 3], [0.6, 0.5, 0.42, 0.35], "usual", False, size=2.4)
    ax.set_ylim(0, 1)
    ax.set_xticks([])
    ax.set_yticks([])
    style.quiet(ax)
    ax = place(fig, 4.58, base + 0.03, 0.5, 0.3)
    ax.set_xticks([])
    ax.set_yticks([])
    D.awaiting(ax, "its\ntable")


def draw(repository: Path, data: Path | None = None):
    """The sheet."""
    fig = style.figure(HEIGHT)
    title = blank(fig, 0.0, HEIGHT - 0.22, style.WIDTH, 0.2)
    title.text(style.MARGIN / style.WIDTH, 1.0, "the figures’ language: things are objects, histories are ribbons",
               fontsize=style.SIZE["title"], fontweight="bold", va="top", ha="left", color=style.INK)
    top = HEIGHT - 0.25
    top = _pages(fig, top) - 0.03
    top = _shelf(fig, top) - 0.03
    top = _record(fig, top) - 0.03
    _forms(fig, top)
    return fig
