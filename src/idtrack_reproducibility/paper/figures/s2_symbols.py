"""Supplementary Figure 2 of the paper: symbols against the committees’ records, by year and by class, the points by
which the committee’s own checker is ahead taken apart, and changed symbols of every kind by route.

The symbols are those the committees’ dated files gave a gene, read from the Ensembl release current at the file’s
date to the target (docs/experiments/authority_record.md, task `symbols`), held out; the truth is the committee’s gene
at the target. IDTrack’s routes on the held-out half lie in the sealed twin of the summary
(`results/experiments/sealed/authority_record/results/summary_symbols_<organism>_sealed.tsv`), every other route on
every half in the published summary (`results/experiments/authority_record/results/summary_symbols_<organism>.tsv`,
column `half`); both are read on the held-out half.

- a, the symbols the committee knows: each route’s share right, and the checker less one call in points, taken apart
  into ties that hold the committee’s gene, no answer and another gene (`margin`; stated keys and rows 4.4 of the
  table of analyses made after the opening);
- b, the changed symbols by the year of the dated file that gave them (`years`; table `year`);
- c, by class: the symbols that did not change, those the committee knows by the era of the truth, the names only
  one database used, and the symbols whose truth is no gene, by the share answered (`classes`; tables `stratum`,
  `committee_knows`, `one_database`, `no_gene`);
- d, changed symbols of every kind by route, with the files tried in turn and one call after them (`changed`; rows
  4.6).

Every printed number is a stated key or a row of the table of analyses made after the opening; every other number is
a mark drawn from the stored tables. The task `retired` (`summary_retired_*`) is not drawn: there the committee’s
current file is the truth, so its checker is not compared, and the retired gene ids are judged in Figure 6.
"""
from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

from matplotlib.patches import Rectangle

from idtrack_reproducibility.paper.figures import blank, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "draw"]

HEIGHT = 6.28
"""The sheet’s height in inches; the width is the text’s (`style.WIDTH`)."""
PANELS = 4
"""The number of lettered panels (a to d)."""
HEADLINE = "Symbols against the authorities’ records: by year, by class, and the points behind taken apart."

LEFT = style.MARGIN + 0.015  # no glyph within 0.04 in of the trim
OPEN = "results/experiments/authority_record/results/summary_symbols_{organism}.tsv"
SEALED = "results/experiments/sealed/authority_record/results/summary_symbols_{organism}_sealed.tsv"
ORGANISMS = (("homo_sapiens", "human"), ("mus_musculus", "mouse"))
CALL = "idtrack_inferred"
ROUTES = (("updater", "careful", True, "the authority’s own table"),
          (CALL, "idtrack", True, "IDTrack"),
          ("release_aware", "other", True, "the release’s table, then Ensembl’s record"),
          ("exact_symbol", "usual", False, "exact matching of the symbol today"))
"""The routes of panels a to c: the route of the summaries, the kind of its mark, whether it reads the symbol at its
date (a filled mark) and its words. The committee’s checker reads its current file and exact matching the target’s
table, both of today; the checker is filled as the careful route of the kind is everywhere in the paper."""
IN_TURN = ("release_aware", "release_walk", "files", "files_then_idtrack")
"""The routes that try several sources in turn: each is drawn in the careful route's grey, its mark the triangle of
another route named in the panel."""


def _grey(route: str, kind: str) -> str:
    """The grey of a route: the careful route's for a route of several sources tried in turn, else its kind's."""
    return style.ROUTE_GREY["careful"] if route in IN_TURN else style.ROUTE_GREY[kind]


LEAST = 30
"""(Written "thirty" in the panel’s note.) The fewest lines of a class of symbols whose truth is no gene that panel c draws (the scorecard’s least number of
judged units)."""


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


def _axis(ax, at: Scale, y: float, ticks: Sequence[float], label: str | None = None, form=None) -> float:
    """The scale’s axis at height `y`: a line, its ticks and their labels, and its label under them; returns the
    height under it."""
    form = form or D.percent
    ax.plot([at.x0, at.x1], [y, y], color=style.INK, linewidth=style.LINE, zorder=3, solid_capstyle="butt")
    for t in ticks:
        ax.plot([at(t)] * 2, [y, y - 0.03], color=style.INK, linewidth=style.LINE, zorder=3)
        ax.text(at(t), y - 0.045, form(t), fontsize=style.SIZE["tick"], ha="center", va="top", color=style.INK)
    y -= 0.045 + style.LEAD["tick"]
    if label:
        D.axis_title(ax, (at.x0 + at.x1) / 2, y, label)
        y -= style.LEAD[style.AXIS_TITLE]
    return y


def _track(ax, at: Scale, y: float) -> None:
    """The hairline a row of marks lies on, the length of its axis."""
    ax.plot([at.x0, at.x1], [y, y], color=style.HAIRLINE, linewidth=style.LINE, zorder=1, solid_capstyle="butt")


def _whisker(ax, x0: float, x1: float, y: float, color: str = style.INK, z: int = 4) -> None:
    ax.plot([x0, x1], [y, y], color=color, linewidth=style.LINE, zorder=z, solid_capstyle="butt")
    for x in (x0, x1):
        ax.plot([x, x], [y - 0.014, y + 0.014], color=color, linewidth=style.LINE, zorder=z, solid_capstyle="butt")


def _routes_key(ax, x: float, y: float, gap: float = 0.16) -> None:
    """The key of the routes’ marks on one line from (x, y)."""
    for route, kind, dated, words in ROUTES:
        D.mark(ax, x + 0.03, y, kind, dated, 3.9 if kind == "usual" else 3.4, color=_grey(route, kind))
        t = ax.text(x + 0.09, y, words, fontsize=style.SIZE["small"], ha="left", va="center_baseline",
                    color=style.INK, fontweight="bold" if kind == "idtrack" else "normal")
        x += 0.09 + _width(ax.figure, t) + gap


def _width(fig, text) -> float:
    """The width of a drawn text in inches."""
    return text.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi


# ---- a: the symbols the committee knows ---------------------------------------------------------------------------


def margin(fig, src: Sources, top: float, bottom: float) -> None:
    """Panel a: on the held-out changed symbols that the committee’s current file reads to a gene, each route’s share
    right as a mark (human and mouse), and the checker less one call, paired, in points: for human the stated margin
    taken apart into ties that hold the committee’s gene, no answer and another gene net (rows 4.4), for mouse its
    paired difference as a mark. The title says the checker is ahead only where the human interval lies above zero,
    and that about half of the margin is ties only where the ties make two fifths to three fifths of it."""
    points = [100.0 * v for v in src.values.values["authority_record.committee_margin_points"].raw[:3]]
    ahead = points[1] > 0
    ties = src.after("after.authority_record.committee_margin.ties").value
    title = src.words("on the symbols the nomenclature authority knows, IDTrack reads {valc:authority_record.idtrack_share}%",
                      bare="on the symbols the nomenclature authority knows, IDTrack beside the authority’s own table")
    if ahead and 0.4 <= ties / points[0] <= 0.6:
        title += (";\nabout half of what it leaves to the authority’s own table is ties that hold the "
                  "authority’s gene")
    y = D.heading(fig, "a", title, LEFT, top, "changed symbols that the authority’s current file reads to a gene")
    h = y - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, h, xlim=(0, style.WIDTH), ylim=(0, h))
    label_x = LEFT + 0.16
    yy = h - 0.07
    _routes_key(ax, label_x, yy, gap=0.13)
    share = Scale(0.62, 1.45)
    pts = Scale(3.62, 1.4, 12.0, 0.0)
    head = yy - 0.17
    ax.text(share.x1 + 0.36, head, "on another gene", fontsize=style.SIZE["small"], ha="left", va="center_baseline",
            color=style.SECONDARY)
    ax.text(pts.x0, head, "the table minus IDTrack, points (95% CI)", fontsize=style.SIZE["small"], ha="left",
            va="center_baseline", color=style.SECONDARY)
    yy = head - 0.21
    parts = (("ties", "ties that hold its gene", style.MUTED),
             ("no_answer", "no answer", style.LANE),
             ("another_gene_net", "another gene, net", style.HARM))
    rows = []
    for organism, name in ORGANISMS:
        ax.text(label_x, yy, name, fontsize=style.SIZE["tick"], ha="left", va="center_baseline", color=style.INK)
        _track(ax, share, yy)
        _track(ax, pts, yy)
        for route, kind, dated, _ in ROUTES:
            r = _row(src, organism, "committee_knows", "all", route)
            D.mark(ax, share(float(r["right"])), yy, kind, dated, 4.3 if kind == "usual" else 3.8,
                   color=_grey(route, kind), z=7 if kind == "idtrack" else 6)
        if organism == "homo_sapiens":
            ax.text(share(src.values.values["authority_record.idtrack_share"].raw[0]) - 0.03, yy + 0.075,
                    src.words("{valc:authority_record.idtrack_share}%"), fontsize=style.SIZE["small"], ha="right",
                    va="baseline", color=style.INK, fontweight="bold")
            ax.text(share(src.values.values["authority_record.committee_share"].raw[0]) + 0.01, yy + 0.075,
                    src.words("{valc:authority_record.committee_share}%"), fontsize=style.SIZE["small"],
                    ha="left", va="baseline", color=style.INK)
            ax.text(share.x1 + 0.36, yy, src.words(
                "IDTrack {valc:table1.symbols.idtrack_wrong_share}%,\nthe table "
                "{valc:table1.symbols.committee_wrong_share}%"), fontsize=style.SIZE["small"], ha="left",
                va="center", color=style.INK, linespacing=1.1)
            x = pts(0.0)
            for part, _, colour in parts:
                v = src.after(f"after.authority_record.committee_margin.{part}").value
                ax.add_patch(Rectangle((x, yy - 0.035), pts(v) - pts(0.0), 0.07, facecolor=colour,
                                       edgecolor="none", zorder=2))
                x += pts(v) - pts(0.0)
            _whisker(ax, pts(points[1]), pts(points[2]), yy + 0.065)
            ax.text(pts(points[2]) + 0.05, yy + 0.065, src.words(
                "{valc:authority_record.committee_margin_points} ({vallow:authority_record.committee_margin_points}"
                " to {valhigh:authority_record.committee_margin_points})"), fontsize=style.SIZE["small"],
                ha="left", va="center_baseline", color=style.INK)
        else:
            r = _row(src, organism, "committee_knows_paired", "all", CALL, "updater")
            v, lo, hi = (-100.0 * float(r[c]) for c in ("difference", "difference_hi", "difference_lo"))
            _whisker(ax, pts(lo), pts(hi), yy, style.ROUTE_GREY["careful"], z=5)
            D.mark(ax, pts(v), yy, "careful", True, 3.8, z=7)
            # the mouse row's values as the stored summary gives them (no stated key holds them)
            ax.text(pts(hi), yy + 0.065, f"{v:.1f} ({lo:.1f} to {hi:.1f})", fontsize=style.SIZE["small"], ha="right",
                    va="center_baseline", color=style.INK)
            mine = {route: float(_row(src, organism, "committee_knows", "all", route)["right"])
                    for route in (CALL, "updater")}
            ax.text(share(mine[CALL]) - 0.03, yy + 0.075, D.percent(mine[CALL], 1), fontsize=style.SIZE["small"],
                    ha="right", va="baseline", color=style.INK, fontweight="bold")
            ax.text(share(mine["updater"]) + 0.01, yy + 0.075, D.percent(mine["updater"], 1),
                    fontsize=style.SIZE["small"], ha="left", va="baseline", color=style.INK)
            wrong = {route: 100.0 * float(_row(src, organism, "committee_knows", "all", route)["wrong"])
                     for route in (CALL, "updater")}
            ax.text(share.x1 + 0.36, yy, f"IDTrack {wrong[CALL]:.1f}%,\nthe table {wrong['updater']:.1f}%",
                    fontsize=style.SIZE["small"], ha="left", va="center", color=style.INK, linespacing=1.1)
        rows.append(yy)
        yy -= 0.24
    low = _axis(ax, share, yy + 0.1, (0.0, 0.25, 0.5, 0.75, 1.0), "share read right")
    _axis(ax, pts, yy + 0.1, (0.0, 4.0, 8.0, 12.0), None, form=lambda t: f"{t:.0f}")
    yk = low - 0.02
    x = pts.x0 - 1.2
    for part, words, colour in parts:
        ax.add_patch(Rectangle((x, yk - 0.022), 0.08, 0.044, facecolor=colour, edgecolor="none"))
        t = ax.text(x + 0.11, yk, f"{words} " + src.words(f"{{aft:after.authority_record.committee_margin.{part}}}†"),
                    fontsize=style.SIZE["small"], ha="left", va="center_baseline", color=style.INK)
        x += 0.11 + _width(fig, t) + 0.08


# ---- b: by year -----------------------------------------------------------------------------------------------------


def years(fig, src: Sources, top: float, bottom: float) -> None:
    """Panel b: the held-out changed symbols by the year of the dated file that gave them (its first file of the
    year), each route’s share right as a line of marks, human and mouse; the truth’s source changes for human in 2020
    (HGNC’s archive from 2020-07-01, NCBI’s packaged table before), drawn as a hairline."""
    series = {}
    for organism, _ in ORGANISMS:
        for route, *_ in ROUTES:
            rows = [r for r in src.table(_path(SEALED if route == CALL else OPEN, organism), table="year",
                                         route=route, half="sealed", reading="truth") if r["group"].isdigit()]
            series[organism, route] = sorted(rows, key=lambda r: int(r["group"]))
    # the title's claims, each checked on the drawn series: IDTrack's least share in any year, and the first year in
    # which exact matching of today's symbols reads a fifth or more in either organism
    least = min(float(r["right"]) for (_, route), rows in series.items() if route == CALL for r in rows)
    fifth = min((int(r["group"]) for (_, route), rows in series.items() if route == "exact_symbol" for r in rows
                 if float(r["right"]) >= 0.2), default=None)
    title = "changed symbols by the year of the file that gave them"
    if least >= 0.5 and fifth is not None:
        title = (f"IDTrack reads half or more of the changed symbols of every year’s files; exact\nmatching "
                 f"today reads under a fifth of those of any file before {fifth}")
    y = D.heading(fig, "b", title, LEFT, top,
                  "hairline: the truth turns from NCBI’s table to HGNC’s archive (human)")
    h = y - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, h, xlim=(0, style.WIDTH), ylim=(0, h))
    base, plot_h = 0.3, h - 0.42
    cells = ((ORGANISMS[0], 0.55, 2.03), (ORGANISMS[1], 3.0, 2.0))
    first, last = 2008, 2026

    def y_of(share: float) -> float:
        return base + plot_h * share

    for (organism, name), x0, w in cells:
        def x_of(year: int, x0=x0, w=w) -> float:
            return x0 + w * (year - first) / (last - first)

        ax.text(x0 + w / 2, h - 0.01, name, fontsize=style.SIZE["tick"], ha="center", va="top", color=style.INK)
        ax.plot([x0 - 0.04, x0 + w + 0.04], [base, base], color=style.INK, linewidth=style.LINE)
        ax.plot([x0 - 0.04] * 2, [base, y_of(1.0)], color=style.INK, linewidth=style.LINE)
        for t in (0.0, 0.5, 1.0):
            ax.plot([x0 - 0.065, x0 - 0.04], [y_of(t)] * 2, color=style.INK, linewidth=style.LINE)
            ax.text(x0 - 0.08, y_of(t), D.percent(t), fontsize=style.SIZE["small"], ha="right", va="center",
                    color=style.INK)
        for year in (2008, 2014, 2020, 2026):
            ax.plot([x_of(year)] * 2, [base, base - 0.025], color=style.INK, linewidth=style.LINE)
            ax.text(x_of(year), base - 0.035, str(year), fontsize=style.SIZE["small"], ha="center", va="top",
                    color=style.INK)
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
                D.mark(ax, x, yv, kind, dated, 3.0 if kind == "usual" else 2.6, color=_grey(route, kind), z=7 if kind == "idtrack" else 6)
    D.axis_title(ax, LEFT + 0.12, base + plot_h / 2, "share read right", va="center", rotation=90)
    D.axis_title(ax, style.WIDTH / 2, base - 0.035 - style.LEAD["small"], "year of the dated file")


# ---- c: by class ----------------------------------------------------------------------------------------------------


CLASSES = (
    ("stratum", "unchanged", "unchanged"),
    ("committee_knows", "hgnc_archive", "changed; the authority knows it, HGNC’s archive"),
    ("committee_knows", "ncbi_bioc", "changed; the authority knows it, NCBI’s table"),
    ("one_database", "all", "changed; unknown to the authority"),
)
"""The rows of panel c’s left half: the summary’s table and group, and the words."""
NONE = (("discontinued", "gene discontinued"), ("no_ensembl_gene", "no Ensembl gene"),
        ("gene_not_at_target", "not at the release asked for"), ("withdrawn", "withdrawn"),
        ("merged", "merged, no gene"))
"""The classes of symbols whose truth is no gene, in the summary’s words (`truth_cls`) and the panel’s."""


def classes(fig, src: Sources, top: float, bottom: float) -> None:
    """Panel c: on the left, each route’s share right by class of symbol, human and mouse (a class the organism’s
    truth does not hold is not drawn), the one call’s share on the names unknown to the authority (its current file
    reads no gene for them) printed as its stated key; on the right, the symbols whose truth is no gene (a class of at least `LEAST` lines in the
    organism), each route’s share answered with a gene. The title says the names unknown to the authority are read
    least only where one call’s share on them is its lowest of the classes in human."""
    human = {c: float(_row(src, "homo_sapiens", t, g, CALL)["right"]) for t, g, c in CLASSES}
    least = min(human, key=human.get) == CLASSES[-1][2]
    title = ("by class: the names unknown to the authority are read least" if least else
             "by class of symbol")
    y = D.heading(fig, "c", title, LEFT, top, "right: the symbols whose truth is no gene")
    h = y - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, h, xlim=(0, style.WIDTH), ylim=(0, h))
    label_x = LEFT + 0.16
    share = Scale(2.0, 1.0)
    answered = Scale(4.04, 0.86)
    yy = h - 0.07
    pitch = 0.112
    low_left = low_right = yy
    for organism, name in ORGANISMS:
        ax.text(label_x, yy, name, fontsize=style.SIZE["tick"], ha="left", va="center_baseline",
                color=style.SECONDARY)
        ry = yy
        for table, group, words in CLASSES:
            if not src.table(_path(OPEN, organism), table=table, group=group, half="sealed", reading="truth"):
                continue
            yy -= pitch
            ax.text(share.x0 - 0.08, yy, words, fontsize=style.SIZE["small"], ha="right", va="center_baseline",
                    color=style.INK)
            _track(ax, share, yy)
            for route, kind, dated, _ in ROUTES:
                r = _row(src, organism, table, group, route)
                D.mark(ax, share(float(r["right"])), yy, kind, dated, 3.6 if kind == "usual" else 3.2,
                       color=_grey(route, kind), z=7 if kind == "idtrack" else 6)
            if organism == "homo_sapiens" and table == "one_database":
                ax.text(share(human[words]), yy + 0.055, src.words("{valc:authority_record.one_database_idtrack_share}%"),
                        fontsize=style.SIZE["small"], ha="center", va="baseline", color=style.INK, fontweight="bold")
        for cls, words in NONE:
            rows = {route: _row_none(src, organism, cls, route) for route, *_ in ROUTES}
            lines = {route: (r[0] + r[1]) if r else 0 for route, r in rows.items()}
            if min(lines.values()) < LEAST:
                continue
            ry -= pitch
            ax.text(answered.x0 - 0.06, ry, words, fontsize=style.SIZE["small"], ha="right", va="center_baseline",
                    color=style.INK)
            _track(ax, answered, ry)
            for route, kind, dated, _ in ROUTES:
                a, u = rows[route]
                D.mark(ax, answered(a / (a + u)), ry, kind, dated, 3.6 if kind == "usual" else 3.2,
                       color=_grey(route, kind), z=7 if kind == "idtrack" else 6)
        yy = min(yy, ry) - 0.1
        low_left, low_right = yy, yy
    _axis(ax, share, yy + 0.02, (0.0, 0.5, 1.0), "share read right")
    _axis(ax, answered, yy + 0.02, (0.0, 0.5, 1.0), "share answered with a gene")


def _row_none(src: Sources, organism: str, cls: str, route: str) -> tuple[int, int] | None:
    """The lines of one class whose truth is no gene that a route answers and leaves unanswered, held out."""
    path = _path(SEALED if route == CALL else OPEN, organism)
    found = src.table(path, table="no_gene", group=cls, route=route, half="sealed", reading="truth")
    if len(found) != 1:
        return None
    return int(float(found[0]["answered"])), int(float(found[0]["unanswered"]))


# ---- d: changed symbols of every kind, by route ---------------------------------------------------------------------


CHANGED = (("exact", "usual", False, "exact matching of the symbol today", None),
           ("release_walk", "other", True, "the release’s table, then Ensembl’s record", "record"),
           ("ncbi_table", "other", True, "NCBI’s gene table as a checker", None),
           ("committee", "careful", True, "the authority’s own table", None),
           ("idtrack", "idtrack", True, "IDTrack", "record"),
           ("files", "other", True, "the files in turn: the authority’s table, NCBI’s files and table", None),
           ("files_then_idtrack", "other", True, "the files in turn, then IDTrack where they give none", "files"))
"""The routes of panel d: the name of their row of the table of analyses made after the opening
(`after.authority_record.changed.<name>_right`), the kind of mark, whether filled (an open triangle is only a join
by gene id, so every triangle here is filled), the words, and what the route's answers rest on, which fills its bar
as every sheet fills one: "record", Ensembl's record (blue); None, no history of Ensembl's (the route's grey,
`_grey`: the careful route's for a table of an authority and for several files tried in turn); "files", the files
in turn up to their own share (their grey) and Ensembl's record for what IDTrack adds where they give no gene."""


def changed(fig, src: Sources, top: float, bottom: float) -> None:
    """Panel d: the held-out lines of changed symbols of every kind (the committee’s, NCBI’s, others’), each route’s
    share right as a bar with its number (rows 4.6), filled by what its answers rest on, and the files in turn then
    one call less the files in turn, paired, in points: the part of the last bar in the hue of Ensembl's record. The
    title says the files then one call read the most only where its share is the largest and
    its paired interval over the files lies above zero."""
    shares = {name: src.after(f"after.authority_record.changed.{name}_right").value for name, *_ in CHANGED}
    if shares["files_then_idtrack"] < shares["files"]:
        raise ValueError("the files in turn, then IDTrack, read fewer right than the files in turn")
    over = src.after("after.authority_record.changed.files_then_idtrack_minus_files")
    most = max(shares, key=shares.get) == "files_then_idtrack" and over.low is not None and over.low > 0
    title = ("changed symbols of every kind: the files in turn, then IDTrack where they give none, read the most"
             if most else "changed symbols of every kind, by route")
    y = D.heading(fig, "d", title, LEFT, top,
                  src.words("{aftn:after.authority_record.changed.idtrack_right}† questions on changed symbols, the "
                            "authorities’, NCBI’s and others’",
                            bare="questions on changed symbols, the authorities’, NCBI’s and others’"))
    h = y - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, h, xlim=(0, style.WIDTH), ylim=(0, h))
    label_x = LEFT + 0.16
    at = Scale(2.75, 1.8)
    yy = h - 0.09
    for name, kind, dated, words, rests in CHANGED:
        bold = kind == "idtrack"
        D.mark(ax, label_x + 0.025, yy, kind, dated, 3.9 if kind == "usual" else 3.4, color=_grey(name, kind))
        ax.text(label_x + 0.085, yy, words, fontsize=style.SIZE["tick"], ha="left", va="center_baseline",
                color=style.INK, fontweight="bold" if bold else "normal")
        ax.add_patch(Rectangle((at.x0, yy - 0.032), at.width, 0.064, facecolor=style.LANE, edgecolor="none",
                               zorder=1))
        own = shares["files"] if rests == "files" else shares[name]  # what rests on the route's own sources
        ax.add_patch(Rectangle((at.x0, yy - 0.032), at(own) - at.x0, 0.064, edgecolor="none", zorder=2,
                               facecolor=style.HISTORY if rests == "record" else _grey(name, kind)))
        if rests == "files":  # what IDTrack adds where the files give no gene rests on Ensembl's record
            ax.add_patch(Rectangle((at(own), yy - 0.032), at(shares[name]) - at(own), 0.064,
                                   facecolor=style.HISTORY, edgecolor="none", zorder=2))
        ax.text(at.x1 + 0.05, yy, src.words(f"{{aft:after.authority_record.changed.{name}_right}}†"),
                fontsize=style.SIZE["tick"], ha="left", va="center_baseline", color=style.INK,
                fontweight="bold" if bold else "normal")
        if rests == "files":
            yy -= 0.11
            ax.text(label_x + 0.085, yy, src.words(
                "+{aft:after.authority_record.changed.files_then_idtrack_minus_files}† "
                "({aftlow:after.authority_record.changed.files_then_idtrack_minus_files} to "
                "{afthigh:after.authority_record.changed.files_then_idtrack_minus_files}) points over the files "
                "in turn (in blue)"), fontsize=style.SIZE["small"], ha="left", va="center_baseline",
                color=style.SECONDARY)
        yy -= 0.122
    _axis(ax, at, yy + 0.07, (0.0, 0.25, 0.5, 0.75, 1.0), "share read right")


# ---- the sheet ------------------------------------------------------------------------------------------------------


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet’s lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    top = HEIGHT - 0.045
    a, b, c = 1.6, 1.42, 1.58
    margin(fig, src, top, top - a)
    years(fig, src, top - a - 0.08, top - a - b)
    classes(fig, src, top - a - b - 0.08, top - a - b - c)
    changed(fig, src, top - a - b - c - 0.08, 0.0)
    return fig
