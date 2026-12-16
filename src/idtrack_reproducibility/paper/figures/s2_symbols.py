"""Supplementary Figure 2 of the paper: symbols against the nomenclature authorities’ records (HGNC for human, MGI
for mouse), by year and by class, the points by which an authority’s own table is ahead taken apart, and changed
symbols of every kind by route.

The symbols are those the authorities’ dated files gave a gene, followed from the Ensembl release current at the
file’s date to the target release (docs/experiments/authority_record.md, task `symbols`), held out; the standard is
the authority’s gene at the target release. IDTrack’s routes on the held-out half lie in the sealed twin of the summary
(`results/experiments/sealed/authority_record/results/summary_symbols_<organism>_sealed.tsv`), every other route on
every half in the published summary (`results/experiments/authority_record/results/summary_symbols_<organism>.tsv`,
column `half`); both are drawn on the held-out half.

- a, the changed symbols the authority knows: each route’s share right, IDTrack’s and the authority’s own table’s
  shares right and on another gene as numbers, and the table less IDTrack in points, taken apart into ties that
  include the authority’s gene, no answer and another gene (`margin`; stated keys and rows of the table of analyses
  made after the opening);
- b, the changed symbols by the year of the dated file that gave them (`years`; table `year`);
- c, by class: the symbols that did not change, those the authority knows by the source of the standard, the names
  the authority does not know, and the symbols whose standard is no gene, by the share answered with a gene
  (`classes`; tables `stratum`, `committee_knows`, `one_database`, `no_gene`);
- d, changed symbols of every kind by route, with the files tried in turn and IDTrack after them (`changed`; rows
  of the table of analyses made after the opening).

The routes’ marks are keyed once, in panel a. Every printed number is a stated key, a row of the table of analyses
made after the opening or a cell of a stored table the panel draws; a panel that prints a row of that table carries
one dagger, at its title. The task `retired` (`summary_retired_*`) is not drawn: there the authority’s current file is
the standard, so its table is not compared, and the retired gene ids are judged in Figure 6.
"""
from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

from matplotlib.patches import Rectangle

from idtrack_reproducibility.paper.figures import blank, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "draw"]

HEIGHT = 6.66
"""The sheet’s height in inches; the width is the text’s (`style.WIDTH`)."""
PANELS = 4
"""The number of lettered panels (a to d)."""
HEADLINE = "Symbols against the authorities’ records: by year, by class, and the points behind taken apart."

EDGE = 0.045
"""The sheet's margin on every side: nothing nearer the trim."""
LEFT = EDGE
RIGHT = style.WIDTH - EDGE
INDENT = 0.16
"""Where a panel's title and its contents stand right of its letter (`draw.heading`)."""
OPEN = "results/experiments/authority_record/results/summary_symbols_{organism}.tsv"
SEALED = "results/experiments/sealed/authority_record/results/summary_symbols_{organism}_sealed.tsv"
ORGANISMS = (("homo_sapiens", "human"), ("mus_musculus", "mouse"))
CALL, TABLE = "idtrack_inferred", "updater"
ROUTES = ((TABLE, "careful", True, "the authority’s own table (HGNC, MGI)"),
          (CALL, "idtrack", True, "IDTrack"),
          ("release_aware", "other", True, "the release’s table, then Ensembl’s gene history"),
          ("exact_symbol", "usual", False, "exact matching of today’s symbols"))
"""The routes of panels a to c: the route of the summaries, the kind of its mark, whether it takes the symbol at its
date (a filled mark) and its words. The authority’s own table is its current file and exact matching the target
release’s table, both of today; the authority’s table is filled as the careful route of the kind is everywhere in
the paper."""
IN_TURN = ("release_aware", "release_walk", "files", "files_then_idtrack")
"""The routes that try several sources in turn: each is drawn in the careful route's grey, its mark the triangle of
another route named in the panel."""


def _grey(route: str, kind: str) -> str:
    """The grey of a route: the careful route's for a route of several sources tried in turn, else its kind's."""
    return style.ROUTE_GREY["careful"] if route in IN_TURN else style.ROUTE_GREY[kind]


LEAST = 30
"""The fewest lines of a class of symbols whose standard is no gene that panel c draws (the scorecard’s least number
of judged units)."""


def _path(template: str, organism: str) -> str:
    return template.replace("{organism}", organism)


def _float(text: str | None) -> float | None:
    return float(text) if text not in (None, "", "nan", "None") else None


def _row(src: Sources, organism: str, table: str, group: str, route: str, against: str = "") -> dict[str, str]:
    """The held-out row of one route in one cell: IDTrack’s from the sealed twin, every other route’s from the
    published summary."""
    path = _path(SEALED if route.startswith("idtrack") else OPEN, organism)
    found = [r for r in src.table(path, table=table, group=group, route=route, half="sealed", reading="truth")
             if r["against"] == against]
    if len(found) != 1:
        raise ValueError(f"{path}: {len(found)} rows hold {table}/{group}/{route}/{against}")
    return found[0]


class Scale:
    """A share axis drawn on a blank axis in inches: `x0` its zero, `width` its length, `limit` the value at its
    end, `start` the value at its zero."""

    def __init__(self, x0: float, width: float, limit: float = 1.0, start: float = 0.0) -> None:
        self.x0, self.width, self.limit, self.start = x0, width, limit, start

    def __call__(self, value: float) -> float:
        return self.x0 + self.width * (min(max(value, self.start), self.limit) - self.start) / (self.limit - self.start)

    @property
    def x1(self) -> float:
        return self.x0 + self.width


def _words(ax, x: float, y: float, text: str, color: str = style.INK, bold: bool = False, ha: str = "left",
           va: str = "center_baseline", size: str = "label", **kw):
    """Words on a blank axis in inches, in one size (`style.SIZE`), told apart by weight and grey."""
    return ax.text(x, y, text, fontsize=style.SIZE[size], ha=ha, va=va, color=color,
                   fontweight="bold" if bold else "normal", linespacing=1.12, **kw)


def _axis(ax, at: Scale, y: float, ticks: Sequence[float], label: str | None = None, form=None) -> float:
    """The scale’s axis at height `y`: a line, its ticks and their labels, and its label under them; returns the
    height under it."""
    form = form or D.percent
    ax.plot([at.x0, at.x1], [y, y], color=style.SECONDARY, linewidth=style.LINE, zorder=3, solid_capstyle="butt")
    for t in ticks:
        ax.plot([at(t)] * 2, [y, y - 0.028], color=style.SECONDARY, linewidth=style.LINE, zorder=3)
        _words(ax, at(t), y - 0.04, form(t), style.SECONDARY, ha="center", va="top", size="tick")
    y -= 0.04 + style.LEAD["tick"]
    if label:
        D.axis_title(ax, (at.x0 + at.x1) / 2, y, label)
        y -= style.LEAD[style.AXIS_TITLE]
    return y


def _guide(ax, at: Scale, y: float) -> None:
    """The hairline a row of marks lies on, the length of its axis."""
    ax.plot([at.x0, at.x1], [y, y], color=style.HAIRLINE, linewidth=0.4, zorder=1, solid_capstyle="butt")


def _whisker(ax, x0: float, x1: float, y: float, color: str = style.INK, z: int = 4) -> None:
    ax.plot([x0, x1], [y, y], color=color, linewidth=style.LINE, zorder=z, solid_capstyle="butt")
    for x in (x0, x1):
        ax.plot([x, x], [y - 0.014, y + 0.014], color=color, linewidth=style.LINE, zorder=z, solid_capstyle="butt")


def _route_mark(ax, x: float, y: float, route: str, kind: str, dated: bool, size: float = 3.4) -> None:
    """A route's mark in its grey; IDTrack's stands over the others."""
    D.mark(ax, x, y, kind, dated, size + (0.5 if kind == "usual" else 0.0), color=_grey(route, kind),
           z=7 if kind == "idtrack" else 6)


def _routes_key(ax, x: float, y: float, routes=ROUTES, gap: float = 0.14) -> None:
    """The key of the marks of `routes`, for the sheet: one line from (x, y)."""
    for route, kind, dated, words in routes:
        _route_mark(ax, x + 0.03, y + 0.004, route, kind, dated)
        t = _words(ax, x + 0.09, y, words, bold=kind == "idtrack")
        x += 0.09 + _width(ax.figure, t) + gap


def _width(fig, text) -> float:
    """The width of a drawn text in inches."""
    return text.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi


def _heading(fig, letter: str, title: str, top: float, note: str | None = None) -> float:
    """A panel's heading (`draw.heading`), its title and its note broken to the sheet's width."""
    width = RIGHT - LEFT - INDENT
    return D.heading(fig, letter, D.wrap(fig, title, width, "title", bold=True, vector=True), LEFT, top,
                     D.wrap(fig, note, width, "note", vector=True) if note else None, indent=INDENT)


# ---- a: the symbols the authority knows -----------------------------------------------------------------------------


def margin(fig, src: Sources, top: float, bottom: float) -> None:
    """Panel a: on the held-out changed symbols to which the authority’s current file gives a gene, each route’s
    share right as a mark (human and mouse), IDTrack’s and the authority’s own table’s shares right and on another
    gene as numbers under their marks, and the table less IDTrack, paired, in points: for human the stated margin
    taken apart into ties that include the authority’s gene, no answer and another gene net (rows of the table of
    analyses made after the opening), for mouse its paired difference as a mark. The title gives IDTrack's share in
    both organisms, and says that about half of the margin is ties only where the human interval lies above zero and
    the ties make two fifths to three fifths of it. The routes' marks are keyed here for the sheet."""
    points = [100.0 * v for v in src.values.values["authority_record.committee_margin_points"].raw[:3]]
    ties = src.after("after.authority_record.committee_margin.ties").value
    rows = {(organism, route): _row(src, organism, "committee_knows", "all", route)
            for organism, _ in ORGANISMS for route in (CALL, TABLE)}
    mouse = D.percent(float(rows["mus_musculus", CALL]["right"]), 1)
    title = src.words("IDTrack is right for {valc:authority_record.idtrack_share}% (human) and " + mouse + " (mouse) "
                      "of changed symbols their authority knows",
                      bare="changed symbols their authority knows: IDTrack beside the authority’s own table")
    if points[1] > 0 and 0.4 <= ties / points[0] <= 0.6:
        title += "; about half of the gap to the authority’s table is ties that include its gene"
    y = _heading(fig, "a", title + "†", top)
    h = y - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, h, xlim=(0, style.WIDTH), ylim=(0, h))
    label_x = LEFT + INDENT
    yy = h - 0.085
    _routes_key(ax, label_x, yy, ROUTES[:3])
    share = Scale(0.66, 1.2)
    cols = (2.26, 2.62, 3.04, 3.4)      # the right edges of the four columns of numbers
    pts = Scale(3.68, 0.96, 12.0, 0.0)
    head = yy - 0.15
    _routes_key(ax, label_x, head, ROUTES[3:])
    for x, words in (((cols[0] + cols[1]) / 2 + 0.02, "right gene"), ((cols[2] + cols[3]) / 2 + 0.02, "another gene")):
        _words(ax, x - 0.15, head, words, style.SECONDARY, ha="center")
    _words(ax, pts.x0, head, "own table minus IDTrack,", style.SECONDARY)
    _words(ax, pts.x0, head - 0.12, "points (95% CI)", style.SECONDARY)
    for k, x in enumerate(cols):
        route, kind, dated, _ = ROUTES[1] if k % 2 == 0 else ROUTES[0]
        _route_mark(ax, x - 0.13, head - 0.116, route, kind, dated)
    yy = head - 0.3
    parts = (("ties", "ties that include its gene", style.MUTED),
             ("no_answer", "no answer", style.LANE),
             ("another_gene_net", "another gene, net", style.HARM))
    for organism, name in ORGANISMS:
        _words(ax, label_x, yy, name)
        _guide(ax, share, yy)
        for route, kind, dated, _ in ROUTES:
            r = _row(src, organism, "committee_knows", "all", route)
            _route_mark(ax, share(float(r["right"])), yy, route, kind, dated, 3.8)
        human = organism == "homo_sapiens"
        # the numbers: the stated keys where the paper states them (human), else the stored summary's
        cells = ((src.words("{valc:authority_record.idtrack_share}%"),
                  src.words("{valc:authority_record.committee_share}%"),
                  src.words("{valc:table1.symbols.idtrack_wrong_share}%"),
                  src.words("{valc:table1.symbols.committee_wrong_share}%")) if human else
                 tuple(D.percent(float(rows[organism, route][column]), 1)
                       for column in ("right", "wrong") for route in (CALL, TABLE)))
        for k, (x, text) in enumerate(zip(cols, cells)):
            _words(ax, x, yy, text, bold=k % 2 == 0, ha="right")
        if human:
            x = pts(0.0)
            for part, _, colour in parts:
                v = src.after(f"after.authority_record.committee_margin.{part}").value
                ax.add_patch(Rectangle((x, yy - 0.04), pts(v) - pts(0.0), 0.05, facecolor=colour,
                                       edgecolor="none", zorder=2))
                x += pts(v) - pts(0.0)
            _whisker(ax, pts(points[1]), pts(points[2]), yy + 0.045)
            _words(ax, pts(points[2]) + 0.05, yy, src.words(
                "{valc:authority_record.committee_margin_points} ({vallow:authority_record.committee_margin_points}"
                " to {valhigh:authority_record.committee_margin_points})"))
        else:
            r = _row(src, organism, "committee_knows_paired", "all", CALL, TABLE)
            v, lo, hi = (-100.0 * float(r[c]) for c in ("difference", "difference_hi", "difference_lo"))
            _whisker(ax, pts(lo), pts(hi), yy, style.ROUTE_GREY["careful"], z=5)
            D.mark(ax, pts(v), yy, "careful", True, 3.8, z=7)
            # the mouse row's values as the stored summary gives them (no stated key holds them)
            _words(ax, pts(lo) - 0.05, yy, f"{v:.1f} ({lo:.1f} to {hi:.1f})", ha="right")
        yy -= 0.2
    low = _axis(ax, share, yy + 0.085, (0.0, 0.5, 1.0), "matched to the right gene")
    _axis(ax, pts, yy + 0.085, (0.0, 4.0, 8.0, 12.0), None, form=lambda t: f"{t:.0f}")
    # the parts of the human margin, keyed under the axis of points, flush right
    yk = low + style.LEAD[style.AXIS_TITLE] - 0.036
    x = RIGHT
    for part, words, colour in reversed(parts):
        t = _words(ax, x, yk, f"{words} " + src.words(f"{{aft:after.authority_record.committee_margin.{part}}}"),
                   ha="right")
        x -= _width(fig, t) + 0.035
        ax.add_patch(Rectangle((x - 0.08, yk - 0.022), 0.08, 0.05, facecolor=colour, edgecolor="none"))
        x -= 0.08 + 0.1


# ---- b: by year -----------------------------------------------------------------------------------------------------


def years(fig, src: Sources, top: float, bottom: float) -> None:
    """Panel b: the held-out changed symbols by the year of the dated file that gave them (its first file of the
    year), each route’s share right as a line of marks, human and mouse; the standard’s source changes for human in
    2020 (HGNC’s archive from 2020-07-01, NCBI’s packaged table before), drawn as a hairline that the note names."""
    series = {}
    for organism, _ in ORGANISMS:
        for route, *_ in ROUTES:
            rows = [r for r in src.table(_path(SEALED if route == CALL else OPEN, organism), table="year",
                                         route=route, half="sealed", reading="truth") if r["group"].isdigit()]
            series[organism, route] = sorted(rows, key=lambda r: int(r["group"]))
    # the title's claims, each checked on the drawn series: IDTrack's least share in any year, and the first year in
    # which exact matching of today's symbols is right for a fifth or more in either organism
    least = min(float(r["right"]) for (_, route), rows in series.items() if route == CALL for r in rows)
    fifth = min((int(r["group"]) for (_, route), rows in series.items() if route == "exact_symbol" for r in rows
                 if float(r["right"]) >= 0.2), default=None)
    title = "changed symbols by the year of the file that gave them"
    if least >= 0.5 and fifth is not None:
        title = ("in every year’s files, IDTrack is right for 50% or more of the changed symbols; exact matching "
                 f"of today’s symbols, for under 20% in any file before {fifth}")
    y = _heading(fig, "b", title, top,
                 "hairline (human): the standard changes from NCBI’s packaged table to HGNC’s archive")
    h = y - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, h, xlim=(0, style.WIDTH), ylim=(0, h))
    base, plot_h = 0.3, h - 0.47
    cells = ((ORGANISMS[0], 0.62, 1.96), (ORGANISMS[1], 2.98, 1.96))
    first, last = 2008, 2026

    def y_of(share: float) -> float:
        return base + plot_h * share

    for (organism, name), x0, w in cells:
        def x_of(year: float, x0=x0, w=w) -> float:
            return x0 + w * (year - first) / (last - first)

        _words(ax, x0 + w, h - 0.07, name, ha="right")
        ax.plot([x0 - 0.04, x0 + w + 0.04], [base, base], color=style.SECONDARY, linewidth=style.LINE)
        ax.plot([x0 - 0.04] * 2, [base, y_of(1.0)], color=style.SECONDARY, linewidth=style.LINE)
        for t in (0.0, 0.5, 1.0):
            ax.plot([x0 - 0.065, x0 - 0.04], [y_of(t)] * 2, color=style.SECONDARY, linewidth=style.LINE)
            _words(ax, x0 - 0.08, y_of(t), D.percent(t), style.SECONDARY, ha="right", va="center", size="tick")
        for year in (2008, 2014, 2020, 2026):
            ax.plot([x_of(year)] * 2, [base, base - 0.025], color=style.SECONDARY, linewidth=style.LINE)
            _words(ax, x_of(year), base - 0.035, str(year), style.SECONDARY, ha="center", va="top", size="tick")
        if organism == "homo_sapiens":
            ax.plot([x_of(2019.5)] * 2, [base, y_of(1.0)], color=style.HAIRLINE, linewidth=style.LINE, zorder=1)
        for route, kind, dated, _ in ROUTES:
            rows = series[organism, route]
            xs = [x_of(int(r["group"])) for r in rows]
            ys = [y_of(float(r["right"])) for r in rows]
            ax.plot(xs, ys, color=_grey(route, kind), linewidth=0.9 if kind == "idtrack" else 0.6,
                    zorder=5 if kind == "idtrack" else 3)
            for x, r in zip(xs, rows):
                lo, hi = _float(r["right_lo"]), _float(r["right_hi"])
                if lo is not None and hi is not None:
                    ax.plot([x, x], [y_of(lo), y_of(hi)], color=_grey(route, kind), linewidth=style.LINE,
                            zorder=4)
            for x, yv in zip(xs, ys):
                _route_mark(ax, x, yv, route, kind, dated, 2.6)
    D.axis_title(ax, LEFT + INDENT, h - 0.07, "matched to the right gene", ha="left", va="center_baseline")
    D.axis_title(ax, style.WIDTH / 2, base - 0.035 - style.LEAD["tick"], "year of the dated file")


# ---- c: by class ----------------------------------------------------------------------------------------------------


CLASSES = (
    ("stratum", "unchanged", "unchanged"),
    ("committee_knows", "hgnc_archive", "changed, known (HGNC’s archive)"),
    ("committee_knows", "ncbi_bioc", "changed, known (NCBI’s table)"),
    ("one_database", "all", "changed, unknown to the authority"),
)
"""The rows of panel c’s left half: the summary’s table and group, and the words (in brackets, the source of the
standard)."""
NONE = (("discontinued", "gene discontinued"), ("no_ensembl_gene", "not an Ensembl gene"),
        ("gene_not_at_target", "not at the target release"), ("withdrawn", "withdrawn"),
        ("merged", "merged, without a gene"))
"""The classes of symbols whose standard is no gene, in the summary’s words (`truth_cls`) and the panel’s."""


def classes(fig, src: Sources, top: float, bottom: float) -> None:
    """Panel c: on the left, each route’s share right by class of symbol, human and mouse (a class the organism’s
    standard does not include is not drawn), IDTrack's share on the names the authority does not know (its current
    file gives them no gene) printed right of its mark, as its stated key; on the right, the symbols whose standard
    is no gene (a class of at least `LEAST` lines in the organism), each route’s share answered with a gene. The
    title gives IDTrack's share on the names the authority does not know and calls it its lowest only where it is the
    lowest of the classes in human."""
    human = {c: float(_row(src, "homo_sapiens", t, g, CALL)["right"]) for t, g, c in CLASSES}
    least = min(human, key=human.get) == CLASSES[-1][2]
    title = src.words("IDTrack is right for {valc:authority_record.one_database_idtrack_share}% of changed names "
                      "unknown to the authority" + (", its lowest class" if least else ""),
                      bare="by class of symbol")
    y = _heading(fig, "c", title, top,
                 "in brackets, the source of the standard; right, the symbols whose standard is no gene")
    h = y - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, h, xlim=(0, style.WIDTH), ylim=(0, h))
    label_x = LEFT + INDENT
    share = Scale(2.06, 0.84)
    answered = Scale(4.13, 0.84)
    yy = h - 0.085
    pitch = 0.122
    for organism, name in ORGANISMS:
        _words(ax, label_x, yy, name, style.SECONDARY)
        ry = yy
        for table, group, words in CLASSES:
            if not src.table(_path(OPEN, organism), table=table, group=group, half="sealed", reading="truth"):
                continue
            yy -= pitch
            _words(ax, share.x0 - 0.08, yy, words, ha="right")
            _guide(ax, share, yy)
            for route, kind, dated, _ in ROUTES:
                r = _row(src, organism, table, group, route)
                _route_mark(ax, share(float(r["right"])), yy, route, kind, dated, 3.2)
            if organism == "homo_sapiens" and table == "one_database":
                _words(ax, share(human[words]) + 0.06, yy, src.words(
                    "{valc:authority_record.one_database_idtrack_share}%"), bold=True,
                    bbox={"facecolor": style.PAPER, "edgecolor": "none", "pad": 0.5})
        for cls, words in NONE:
            rows = {route: _row_none(src, organism, cls, route) for route, *_ in ROUTES}
            lines = {route: (r[0] + r[1]) if r else 0 for route, r in rows.items()}
            if min(lines.values()) < LEAST:
                continue
            ry -= pitch
            _words(ax, answered.x0 - 0.08, ry, words, ha="right")
            _guide(ax, answered, ry)
            for route, kind, dated, _ in ROUTES:
                a, u = rows[route]
                _route_mark(ax, answered(a / (a + u)), ry, route, kind, dated, 3.2)
        yy = min(yy, ry) - 0.14
    _axis(ax, share, yy + 0.06, (0.0, 0.5, 1.0), "matched to the right gene")
    _axis(ax, answered, yy + 0.06, (0.0, 0.5, 1.0), "answered with a gene")


def _row_none(src: Sources, organism: str, cls: str, route: str) -> tuple[int, int] | None:
    """The lines of one class whose standard is no gene that a route answers and leaves unanswered, held out."""
    path = _path(SEALED if route == CALL else OPEN, organism)
    found = src.table(path, table="no_gene", group=cls, route=route, half="sealed", reading="truth")
    if len(found) != 1:
        return None
    return int(float(found[0]["answered"])), int(float(found[0]["unanswered"]))


# ---- d: changed symbols of every kind, by route ---------------------------------------------------------------------


CHANGED = (("exact", "usual", False, "exact matching of today’s symbols", None),
           ("release_walk", "other", True, "the release’s table, then Ensembl’s gene history", "record"),
           ("ncbi_table", "other", True, "NCBI’s gene table", None),
           ("committee", "careful", True, "the authority’s own table", None),
           ("idtrack", "idtrack", True, "IDTrack", "record"),
           ("files", "other", True, "the files in turn: the authority’s, then NCBI’s", None),
           ("files_then_idtrack", "other", True, "the files in turn, then IDTrack where they give no gene", "files"))
"""The routes of panel d: the name of their row of the table of analyses made after the opening
(`after.authority_record.changed.<name>_right`), the kind of mark, whether filled (an open triangle is only a join
by gene id, so every triangle here is filled), the words, and what the route's answers rest on, which fills its bar
as every sheet fills one: "record", Ensembl's record (blue); None, no history of Ensembl's (the route's grey,
`_grey`: the careful route's for a table of an authority and for several files tried in turn); "files", the files
in turn up to their own share (their grey) and Ensembl's record for what IDTrack adds where they give no gene."""


def changed(fig, src: Sources, top: float, bottom: float) -> None:
    """Panel d: the held-out lines of changed symbols of every kind (the authorities’, NCBI’s, others’), each route’s
    share right as a bar from zero with its number (rows of the table of analyses made after the opening), filled by
    what its answers rest on, and the files in turn then IDTrack less the files in turn, paired, in points: the part
    of the last bar in the blue of Ensembl's record. The title says the files then IDTrack are right for the most
    only where its share is the largest and its paired interval over the files lies above zero."""
    shares = {name: src.after(f"after.authority_record.changed.{name}_right").value for name, *_ in CHANGED}
    if shares["files_then_idtrack"] < shares["files"]:
        raise ValueError("the files in turn, then IDTrack, are right for fewer than the files in turn")
    over = src.after("after.authority_record.changed.files_then_idtrack_minus_files")
    most = max(shares, key=shares.get) == "files_then_idtrack" and over.low is not None and over.low > 0
    lines = "{aftn:after.authority_record.changed.idtrack_right}†"
    title = (f"of all {lines} changed symbols, the files in turn, then IDTrack where they give no gene, are right for "
             "the most: {aft:after.authority_record.changed.files_then_idtrack_right}"
             if most else f"all {lines} changed symbols, by route")
    y = _heading(fig, "d", src.words(title), top,
                 "blue: answers that rest on Ensembl’s record")
    h = y - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, h, xlim=(0, style.WIDTH), ylim=(0, h))
    label_x = LEFT + INDENT
    at = Scale(2.88, 1.72)
    yy = h - 0.1
    for name, kind, dated, words, rests in CHANGED:
        bold = kind == "idtrack"
        _route_mark(ax, label_x + 0.03, yy + 0.004, name, kind, dated)
        _words(ax, label_x + 0.09, yy, words, bold=bold)
        ax.add_patch(Rectangle((at.x0, yy - 0.034), at.width, 0.068, facecolor=style.LANE, edgecolor="none",
                               zorder=1))
        own = shares["files"] if rests == "files" else shares[name]  # what rests on the route's own sources
        ax.add_patch(Rectangle((at.x0, yy - 0.034), at(own) - at.x0, 0.068, edgecolor="none", zorder=2,
                               facecolor=style.HISTORY if rests == "record" else _grey(name, kind)))
        if rests == "files":  # what IDTrack adds where the files give no gene rests on Ensembl's record
            ax.add_patch(Rectangle((at(own), yy - 0.034), at(shares[name]) - at(own), 0.068,
                                   facecolor=style.HISTORY, edgecolor="none", zorder=2))
        _words(ax, at.x1 + 0.06, yy, src.words(f"{{aft:after.authority_record.changed.{name}_right}}"), bold=bold)
        if rests == "files":
            yy -= 0.118
            _words(ax, label_x + 0.09, yy, src.words(
                "+{aft:after.authority_record.changed.files_then_idtrack_minus_files} "
                "({aftlow:after.authority_record.changed.files_then_idtrack_minus_files} to "
                "{afthigh:after.authority_record.changed.files_then_idtrack_minus_files}) points over the files "
                "in turn (the blue part)"), style.SECONDARY)
        yy -= 0.126
    _axis(ax, at, yy + 0.075, (0.0, 0.25, 0.5, 0.75, 1.0), "matched to the right gene")


# ---- the sheet ------------------------------------------------------------------------------------------------------


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet’s lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    fig.canvas.draw()  # a renderer, for the widths of words
    top = HEIGHT - EDGE
    a, b, c, gap = 1.5, 1.6, 1.76, 0.08
    margin(fig, src, top, top - a)
    years(fig, src, top - a - gap, top - a - b)
    classes(fig, src, top - a - b - gap, top - a - b - c)
    changed(fig, src, top - a - b - c - gap, 0.0)
    return fig
