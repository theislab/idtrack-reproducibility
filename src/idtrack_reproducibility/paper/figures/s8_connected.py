"""Supplementary Figure 8 of the paper: NCBI gene ids and UniProt accessions that Ensembl no longer attaches to a
gene, by route, by the era of the identifier and by what the database's own record says.

The identifiers are those that some Ensembl release attached to a gene and the last release does not
(docs/experiments/connected.md), held out; the standard is the database’s own record, then a protein's sequence, and
an NCBI gene id is judged a second time by place in panel c. A route's accuracy is drawn as what the sheet prints
beside it: the share matched to the right gene, the route's mark on an axis of that share with its 95% interval (the
shares of accessions lie near all, so an axis does not start at zero and is marked as broken). The share on another
gene stands apart from it, as a number (panel a) or in orange on an axis of its own (panel b).

- a, every route on the held-out identifiers, and for human the database’s own history file first and the file
  followed by IDTrack (`routes`; the scored summaries and rows of the table of analyses made after the opening);
- b, by the era of the identifier’s last attachment: the share right over the share on another gene (`eras`;
  `summary_by_era_*`);
- c, by what the database’s own record says of the identifier, and an NCBI gene id judged a second time by place
  (`records`; `summary_by_record_*`, `second_reading_*`);
- d, identifiers their database withdrew or deleted, answered with the gene last attached (`declared`), and under
  them the probe sets of an expression array whose NCBI gene id is discontinued, one square each (`probe_sets`; the
  experiment `crossmodal`);
- e, a check: at the last release IDTrack returns the table’s own genes (`controls`; `controls/<label>/counts_*`).

IDTrack is given no release (an open circle); the careful route is the table of the identifier's last release, then
Ensembl's gene history (a square); the routes through the database's own history file, scored after the opening, are
other routes named in the panel (the filled triangle, `draw.TRIANGLE`), so that the square stays the careful route
fixed beforehand. Every printed number is a stated key, a row of the table of analyses made after the opening or a
cell of a stored table the panel draws.
"""
from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

from matplotlib.patches import Rectangle

from idtrack_reproducibility.paper.figures import blank, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "draw"]

HEIGHT = 7.0
"""The sheet’s height in inches; the width is the text’s (`style.WIDTH`)."""
PANELS = 5
"""The number of lettered panels (a to e)."""
HEADLINE = "NCBI gene IDs and UniProt accessions by the era of the identifier and by what the record says."

EDGE = 0.045
"""The sheet's margin on every side: nothing nearer the trim."""
LEFT = EDGE
RIGHT = style.WIDTH - EDGE
INDENT = 0.16
"""Where a panel's title and its contents stand right of its letter (`draw.heading`)."""
SCORE = "results/experiments/sealed/connected/derived/score/"
SUMMARY = SCORE + "summary_{organism}_idtrack-{label}_sealed.tsv"
ERA = SCORE + "summary_by_era_{organism}_idtrack-{label}_sealed.tsv"
RECORD = SCORE + "summary_by_record_{organism}_idtrack-{label}_sealed.tsv"
SECOND = SCORE + "second_reading_{organism}_idtrack-{label}_sealed.tsv"
CONTROLS = "results/experiments/sealed/connected/derived/controls/{label}/counts_{organism}_sealed.tsv"
ORGANISMS = (("homo_sapiens", "human"), ("mus_musculus", "mouse"))
KINDS = (("ncbi_gene", "NCBI gene IDs", "connected.ncbi", "table1.ncbi"),
         ("uniprot_unreviewed", "UniProt accessions, unreviewed", "connected.uniprot_unreviewed", "table1.protein"))
"""The two kinds of the scorecard drawn here: the family of the experiment, its words, the prefix of its rows in the
table of analyses made after the opening and the prefix of its stated keys."""
CALL, CAREFUL = "idtrack_inferred", "release_walk"
ROUTES = ((CALL, "idtrack", False), (CAREFUL, "careful", True))
"""The two routes of panels b to d: the route of the summaries, the kind of its mark and whether the mark is filled
(IDTrack is given no release: open)."""


def _path(template: str, organism: str) -> str:
    return template.replace("{organism}", organism)


def _float(text: str | None) -> float | None:
    return float(text) if text not in (None, "", "nan", "None") else None


def _ends(text: str) -> tuple[float | None, float | None]:
    """An interval stored as "low-high" in one cell."""
    if not text or text == "nan-nan":
        return None, None
    low, _, high = text.partition("-")
    return _float(low), _float(high)


@dataclass
class Share:
    """What a route matches to the right gene, as a mark draws it: the share right (`value`) with its interval, and
    the share on another gene (`other`); `text` and `other_text` what the panel prints of them."""

    value: float
    low: float | None = None
    high: float | None = None
    other: float | None = None
    text: str = ""
    other_text: str = ""


def _share(row: dict[str, str], interval: str = "right_bootstrap") -> Share:
    """A route’s row of a scored summary: its share right with its interval, its share on another gene."""
    low, high = _ends(row[interval])
    return Share(_float(row["right_share"]), low, high, _float(row["other_gene_share"]))


def _one(src: Sources, path: str, **where) -> dict[str, str]:
    found = src.table(path, **where)
    if len(found) != 1:
        raise ValueError(f"{path}: {len(found)} rows hold {where}")
    return found[0]


# ---- the drawing of a share -----------------------------------------------------------------------------------------


class Scale:
    """A share axis drawn on a blank axis in inches: `x0` its left end, `width` its length, `start` and `limit` the
    shares at its ends. A share outside them is an error: no mark is drawn off its value."""

    def __init__(self, x0: float, width: float, limit: float = 1.0, start: float = 0.0) -> None:
        self.x0, self.width, self.limit, self.start = x0, width, limit, start

    def __call__(self, share: float) -> float:
        if not self.start - 1e-9 <= share <= self.limit + 1e-9:
            raise ValueError(f"the share {share} lies off its axis ({self.start} to {self.limit})")
        return self.x0 + self.width * (share - self.start) / (self.limit - self.start)

    @property
    def x1(self) -> float:
        return self.x0 + self.width


def _words(ax, x: float, y: float, text: str, color: str = style.INK, bold: bool = False, ha: str = "left",
           va: str = "center_baseline", size: str = "label", **kw):
    """Words on a blank axis in inches, in one size (`style.SIZE`), told apart by weight and grey."""
    return ax.text(x, y, text, fontsize=style.SIZE[size], ha=ha, va=va, color=color,
                   fontweight="bold" if bold else "normal", linespacing=1.12, **kw)


def _axis(ax, at: Scale, y: float, ticks: Sequence[float], label: str | None = None, decimals: int = 0) -> float:
    """The scale’s axis at height `y`: a line, its ticks and their labels, a break at its left end where it does not
    start at zero, and its label under them; returns the height under it."""
    ax.plot([at.x0, at.x1], [y, y], color=style.SECONDARY, linewidth=style.LINE, zorder=3, solid_capstyle="butt")
    if at.start > 0:
        D.break_mark(ax, at.x0 + 0.045, y, rise=0.026)
    for t in ticks:
        ax.plot([at(t)] * 2, [y, y - 0.028], color=style.SECONDARY, linewidth=style.LINE, zorder=3)
        _words(ax, at(t), y - 0.04, D.percent(t, decimals), style.SECONDARY, ha="center", va="top", size="tick")
    y -= 0.04 + style.LEAD["tick"]
    if label:
        D.axis_title(ax, (at.x0 + at.x1) / 2, y, label)
        y -= style.LEAD[style.AXIS_TITLE]
    return y


def _grey(kind: str) -> str:
    """The grey of a route's mark: its kind's, and the careful route's for a route of several sources tried in turn
    (the filled triangle of another route, named beside it)."""
    return style.ROUTE_GREY["careful" if kind == "other" else kind]


def _dot(ax, at: Scale, y: float, share: Share, kind: str, dated: bool, size: float = 3.5) -> None:
    """A route's share right on its axis: the route's mark at the share, its interval a line with end ticks."""
    grey = _grey(kind)
    if share.low is not None and share.high is not None:
        ax.plot([at(share.low), at(share.high)], [y, y], color=grey, linewidth=style.LINE, zorder=4,
                solid_capstyle="butt")
        for end in (share.low, share.high):
            ax.plot([at(end)] * 2, [y - 0.014, y + 0.014], color=grey, linewidth=style.LINE, zorder=4,
                    solid_capstyle="butt")
    D.mark(ax, at(share.value), y, kind, dated, size, z=7 if kind == "idtrack" else 6, color=grey)


def _guide(ax, at: Scale, y: float) -> None:
    """The hairline of a row, the length of its axis."""
    ax.plot([at.x0, at.x1], [y, y], color=style.HAIRLINE, linewidth=0.4, zorder=1, solid_capstyle="butt")


def _label(ax, x: float, y: float, kind: str, words: str, dated: bool, bold: bool = False) -> None:
    """A row’s label: the route’s mark, then its words."""
    D.mark(ax, x + 0.03, y + 0.004, kind, dated, 3.6, z=6, color=_grey(kind))
    _words(ax, x + 0.085, y, words, bold=bold)


def _width(fig, text) -> float:
    """The width of a drawn text in inches."""
    return text.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi


def _heading(fig, letter: str, title: str, left: float, right: float, top: float, note: str | None = None) -> float:
    """A panel's heading (`draw.heading`), its title and its note broken to the panel's width."""
    width = right - left - INDENT
    return D.heading(fig, letter, D.wrap(fig, title, width, "title", bold=True, vector=True), left, top,
                     D.wrap(fig, note, width, "note", vector=True) if note else None, indent=INDENT)


# ---- a: every route, with the database’s own history file -----------------------------------------------------------


def _after_share(src: Sources, name: str, other: str) -> Share:
    """A route scored after the opening: its share right with its interval and its share on another gene, each
    printed from its row."""
    right, wrong = src.after(name), src.after(other)
    return Share(right.value, right.low, right.high, wrong.value, src.words(f"{{aft:{name}}}"),
                 src.words(f"{{aft:{other}}}"))


def _route_shares(src: Sources, family: str, after: str, keys: str, organism: str) -> list[tuple]:
    """The rows of panel a for one kind and organism: (kind of route, filled, words, bold, share)."""
    path = _path(SUMMARY, organism)
    call = _share(_one(src, path, family=family, stratum="main", route=CALL, fold="sealed"))
    careful = _share(_one(src, path, family=family, stratum="main", route=CAREFUL, fold="sealed"))
    # every row prints its values: the stated keys where the paper states them (human), else the stored summary's
    for share in (call, careful):
        share.text = D.percent(share.value, 1)
        share.other_text = D.percent(share.other, 1) if share.other is not None else ""
    rows = [("idtrack", False, "IDTrack", True, call), ("careful", True, "the careful route", False, careful)]
    if organism != "homo_sapiens":
        return rows
    call.text = src.words(f"{{valc:{keys}.idtrack_inferred_share}}%")
    call.other_text = src.words(f"{{aft:after.{after}.idtrack_another_gene}}")
    careful.text = src.words(f"{{valc:{keys}.release_walk_share}}%")
    return rows + [
        ("other", True, "its history file first", False,
         _after_share(src, f"after.{after}.history_first_right", f"after.{after}.history_first_another_gene")),
        ("other", True, "the file, then IDTrack", False,
         _after_share(src, f"after.{after}.history_then_idtrack_right",
                      f"after.{after}.history_then_idtrack_another_gene"))]


def _ahead(src: Sources, after: str) -> bool:
    """Whether the file taken first is ahead of IDTrack: the interval of IDTrack less the file lies below zero."""
    row = src.after(f"after.{after}.idtrack_minus_history_first")
    return row.high is not None and row.high < 0


def routes(fig, src: Sources, top: float, bottom: float) -> None:
    """Panel a: for each kind (NCBI gene ids; unreviewed UniProt accessions) and organism, each route’s share right
    on the held-out identifiers, as its mark with its interval on an axis of that share, the share printed beside
    it and, in a second column, its share on another gene; for human, the database’s own history file first and the
    file followed by IDTrack where the file gives no gene (rows of the table of analyses made after the opening).
    The title says the file followed by IDTrack is right for the most only where the file is ahead of IDTrack and the
    file followed by IDTrack ahead of both, in both kinds."""
    ahead = all(_ahead(src, after) for _, _, after, _ in KINDS)
    most = all(src.after(f"after.{a}.history_then_idtrack_minus_history_first").low > 0
               and src.after(f"after.{a}.history_then_idtrack_right").value
               > src.values.values[f"{k}.idtrack_inferred_share"].raw[0] for _, _, a, k in KINDS)
    title = ("a database’s own history file, then IDTrack where the file gives no gene, is right for the most "
             "identifiers that Ensembl no longer attaches to a gene" if ahead and most
             else "every route, with the database’s own history file first")
    y = _heading(fig, "a", title, LEFT, RIGHT, top,
                 "open circle, IDTrack given no release; the careful route: the table of the identifier’s last "
                 "release, then Ensembl’s gene history; files (human): NCBI’s gene_history, UniProt’s sec_ac.txt; "
                 "whiskers, 95% CI")
    h = y - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, h, xlim=(0, style.WIDTH), ylim=(0, h))
    label_x = LEFT + INDENT
    route_x = label_x + 0.42
    blocks = ((1.86, 0.74), (3.56, 0.74))
    cols = (0.36, 0.72)
    limits = {"ncbi_gene": (0.4, 0.8, (0.4, 0.6, 0.8)), "uniprot_unreviewed": (0.95, 1.0, (0.96, 0.98, 1.0))}
    head_y = h - 0.09
    pitch, gap = 0.116, 0.05
    for (family, words, after, keys), (x0, width) in zip(KINDS, blocks):
        start, limit, ticks = limits[family]
        at = Scale(x0, width, limit, start)
        _words(ax, x0, head_y, words, bold=True)
        _words(ax, x0, head_y - 0.125, "right gene", style.SECONDARY)
        _words(ax, at.x1 + cols[1], head_y - 0.125, "another gene", style.SECONDARY, ha="right")
        yy = head_y - 0.125 - 0.02
        for organism, name in ORGANISMS:
            yy -= gap if organism != ORGANISMS[0][0] else 0.0
            for i, (kind, dated, words_, bold, share) in enumerate(_route_shares(src, family, after, keys, organism)):
                yy -= pitch
                if family == KINDS[0][0]:
                    if i == 0:
                        _words(ax, label_x, yy, name, style.SECONDARY)
                    _label(ax, route_x, yy, kind, words_, dated, bold)
                _guide(ax, at, yy)
                _dot(ax, at, yy, share, kind, dated)
                _words(ax, at.x1 + cols[0], yy, share.text, bold=bold, ha="right")
                _words(ax, at.x1 + cols[1], yy, share.other_text, ha="right")
        _axis(ax, at, yy - 0.085, ticks)


# ---- b: by the era of the last attachment ---------------------------------------------------------------------------


ERAS = ("48-54", "55-75", "76-100", "101-115")
"""The eras of an identifier’s last attachment as the experiment writes them (`connected.score.era`: the first and
the last release; the first two carry the assembly’s name after them)."""


def eras(fig, src: Sources, top: float, bottom: float) -> None:
    """Panel b: small multiples, one per kind and organism, by the era of the identifier’s last attachment (a
    stretch of Ensembl releases, its first release at its left tick and the last release at the right end). Above,
    the share right: IDTrack (circle) beside the careful route (square), each with its interval. Under it, on an
    axis of its own, the share on another gene, in orange, each route in its own mark. Each kind has its own scales.
    The title says IDTrack is right for more only where it is so in every era of every plot."""
    cells = [(k, o) for k in KINDS for o in ORGANISMS]
    shares = {}
    for (family, _, _, _), (organism, _) in cells:
        rows = src.table(_path(ERA, organism), family=family, fold="sealed")
        for era in ERAS:
            for route, _, _ in ROUTES:
                found = [r for r in rows if r["era"].split(" ")[0] == era and r["route"] == route]
                if len(found) != 1:
                    raise ValueError(f"{organism} {family} {era} {route}: {len(found)} rows")
                shares[family, organism, era, route] = _share(found[0])
    more = all(shares[f, o, e, CALL].value > shares[f, o, e, CAREFUL].value for (f, o, e, r) in shares if r == CALL)
    title = ("in every era, IDTrack is right for more identifiers than the careful route" if more
             else "by the era of the identifier’s last attachment")
    y = _heading(fig, "b", title, LEFT, RIGHT, top)
    h = y - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, h, xlim=(0, style.WIDTH), ylim=(0, h))
    cell_w = 0.8
    starts = (0.86, 1.86, 3.22, 4.22)
    strip_base, strip_h = 0.29, 0.2
    base = strip_base + strip_h + 0.13
    plot_h = h - 0.17 - base
    # the share right (its axis's start and end, its ticks) and the share on another gene (its end), by kind
    limits = {"ncbi_gene": ((0.0, 1.0, (0.0, 0.5, 1.0)), 0.5),
              "uniprot_unreviewed": ((0.88, 1.0, (0.9, 0.95, 1.0)), 0.03)}
    for i, ((family, words, _, _), (organism, name)) in enumerate(cells):
        x0 = starts[i]
        (start, limit, ticks), most = limits[family]

        def y_of(share: float, start=start, limit=limit) -> float:
            if not start - 1e-9 <= share <= limit + 1e-9:
                raise ValueError(f"the share {share} lies off its axis ({start} to {limit})")
            return base + plot_h * (share - start) / (limit - start)

        def y_other(share: float, most=most) -> float:
            if share > most + 1e-9:
                raise ValueError(f"the share on another gene {share} lies off its axis (0 to {most})")
            return strip_base + strip_h * share / most

        _words(ax, x0 + cell_w / 2, h - 0.055, f"{words.split(' ')[0]}, {name}", ha="center")
        for foot in (base, strip_base):
            ax.plot([x0, x0 + cell_w], [foot, foot], color=style.SECONDARY, linewidth=style.LINE,
                    solid_capstyle="butt")
        if i % 2 == 0:
            spine = x0 - 0.03
            ax.plot([spine, spine], [base, y_of(limit)], color=style.SECONDARY, linewidth=style.LINE)
            if start > 0:
                D.break_mark(ax, spine, base + 0.035, rise=0.012)
            for t in ticks:
                ax.plot([spine - 0.025, spine], [y_of(t)] * 2, color=style.SECONDARY, linewidth=style.LINE)
                _words(ax, spine - 0.04, y_of(t), D.percent(t), style.SECONDARY, ha="right", va="center",
                       size="tick")
            ax.plot([spine, spine], [strip_base, y_other(most)], color=style.SECONDARY, linewidth=style.LINE)
            for t in (0.0, most):
                ax.plot([spine - 0.025, spine], [y_other(t)] * 2, color=style.SECONDARY, linewidth=style.LINE)
                _words(ax, spine - 0.04, y_other(t), D.percent(t), style.SECONDARY, ha="right", va="center",
                       size="tick")
        step = cell_w / len(ERAS)
        for j, era in enumerate(ERAS):
            edge = x0 + step * j
            ax.plot([edge, edge], [strip_base, strip_base - 0.025], color=style.SECONDARY, linewidth=style.LINE)
            _words(ax, edge, strip_base - 0.035, era.split("-")[0], style.SECONDARY, ha="center", va="top",
                   size="tick")
        ax.plot([x0 + cell_w] * 2, [strip_base, strip_base - 0.025], color=style.SECONDARY, linewidth=style.LINE)
        _words(ax, x0 + cell_w, strip_base - 0.035, ERAS[-1].split("-")[1], style.SECONDARY, ha="center", va="top",
               size="tick")
        for route, kind, dated in reversed(ROUTES):
            dx = 0.03 if kind == "idtrack" else -0.03
            xs, ys, os_ = [], [], []
            for j, era in enumerate(ERAS):
                share = shares[family, organism, era, route]
                x = x0 + step * (j + 0.5) + dx
                if share.low is not None and share.high is not None:
                    ax.plot([x, x], [y_of(share.low), y_of(share.high)], color=style.ROUTE_GREY[kind],
                            linewidth=style.LINE, zorder=4, solid_capstyle="butt")
                xs.append(x)
                ys.append(y_of(share.value))
                os_.append(y_other(share.other or 0.0))
            ax.plot(xs, ys, color=style.ROUTE_GREY[kind], linewidth=0.7, zorder=3)
            ax.plot(xs, os_, color=style.HARM, linewidth=0.6, zorder=3)
            for x, yv, ov in zip(xs, ys, os_):
                D.mark(ax, x, yv, kind, dated, 3.4, z=7 if kind == "idtrack" else 6)
                D.mark(ax, x, ov, kind, dated, 2.8, z=7 if kind == "idtrack" else 6, color=style.HARM)
    _words(ax, LEFT + INDENT, base + plot_h / 2, "right\ngene", style.SECONDARY, va="center")
    _words(ax, LEFT + INDENT, strip_base + strip_h / 2, "another\ngene", style.SECONDARY, va="center")
    D.axis_title(ax, (starts[0] + starts[-1] + cell_w) / 2, strip_base - 0.04 - style.LEAD["tick"],
                 "Ensembl release of the identifier’s last attachment to a gene")


# ---- c: by what the record says -------------------------------------------------------------------------------------


RECORDS = (
    ("ncbi_gene", "NCBI gene IDs", (
        ("NCBI keeps the ID (standard: NCBI’s pairing)", RECORD,
         {"record_status": "current", "truth_source": "record"}),
        ("NCBI replaced it (its history, then its pairing)", RECORD,
         {"record_status": "replaced", "truth_source": "record"}),
        ("either, judged by the place of NCBI’s gene", SECOND, {"second_truth": "place_of_ncbi_gene"}),
    )),
    ("uniprot_unreviewed", "UniProt accessions, unreviewed", (
        ("a secondary accession (its primary’s genes)", RECORD,
         {"record_status": "secondary", "truth_source": "record"}),
        ("a primary entry without a gene (its sequence)", RECORD,
         {"record_status": "primary", "truth_source": "sequence"}),
    )),
)
"""The rows of panel c: for each kind, what the database’s own record says of the identifier, with the standard that
judges it in brackets, the table that scores it and the rows that hold it."""


def records(fig, src: Sources, top: float, bottom: float) -> None:
    """Panel c: for each kind, the held-out identifiers by what the database’s own record says of them, one row per
    class: IDTrack's mark over the careful route's on an axis of the share right, each with its interval, and the two
    shares printed beside them, human and mouse; the NCBI gene ids are judged a second time by the place of NCBI’s
    gene. Under the NCBI gene ids, IDTrack's share on another gene for the ids NCBI keeps (stated keys). The title
    says IDTrack is right for more only where it is so in every class of both organisms."""
    found = {}
    for family, _, rows_ in RECORDS:
        for _, template, where in rows_:
            for organism, _ in ORGANISMS:
                for route, _, _ in ROUTES:
                    row = _one(src, _path(template, organism), family=family, route=route, fold="sealed", **where)
                    found[family, template, tuple(sorted(where.items())), organism, route] = _share(
                        row, "right_bootstrap" if "right_bootstrap" in row else "right_wilson")
    more = all(m.value > found[k[:4] + (CAREFUL,)].value for k, m in found.items() if k[4] == CALL)
    title = ("in every class of the database’s own record, IDTrack is right for more identifiers than the careful "
             "route" if more else "by what the database’s own record says of the identifier")
    y = _heading(fig, "c", title, LEFT, RIGHT, top)
    h = y - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, h, xlim=(0, style.WIDTH), ylim=(0, h))
    label_x = LEFT + INDENT
    columns = {"homo_sapiens": 2.42, "mus_musculus": 3.86}
    width, cols = 0.58, (0.33, 0.66)
    limits = {"ncbi_gene": (0.3, 0.8, (0.4, 0.6, 0.8)), "uniprot_unreviewed": (0.95, 1.0, (0.96, 1.0))}
    yy = h - 0.09
    pitch, lift = 0.136, 0.024
    for k, (family, words, rows) in enumerate(RECORDS):
        start, limit, ticks = limits[family]
        _words(ax, label_x, yy, words, bold=True)
        if k == 0:
            for organism, name in ORGANISMS:
                at = Scale(columns[organism], width, limit, start)
                _words(ax, at.x0, yy, name, style.SECONDARY)
                for (_, kind, dated), col in zip(ROUTES, cols):
                    D.mark(ax, at.x1 + col - 0.1, yy + 0.004, kind, dated, 3.4, z=6)
        yy -= 0.01
        for words_, template, where in rows:
            yy -= pitch
            _words(ax, label_x + 0.07, yy, words_)
            for organism, _ in ORGANISMS:
                at = Scale(columns[organism], width, limit, start)
                _guide(ax, at, yy)
                for (route, kind, dated), col, dy in zip(ROUTES, cols, (lift, -lift)):
                    share = found[family, template, tuple(sorted(where.items())), organism, route]
                    _dot(ax, at, yy + dy, share, kind, dated, size=3.0)
                    _words(ax, at.x1 + col, yy, D.percent(share.value, 1), bold=kind == "idtrack", ha="right")
        low = yy
        for organism, _ in ORGANISMS:
            low = _axis(ax, Scale(columns[organism], width, limit, start), yy - 0.09, ticks)
        if family == "ncbi_gene":
            _words(ax, label_x + 0.07, yy - 0.1, D.wrap(fig, src.words(
                "IDTrack on another gene, of the IDs NCBI keeps: "
                "{valc:connected.ncbi_another_gene_human_share}% (human), "
                "{valc:connected.ncbi_another_gene_mouse_share}% (mouse)"), 2.0, "label", vector=True),
                style.SECONDARY, va="top")
            low = min(low, yy - 0.1 - 2 * style.LEAD["label"])
        yy = low - 0.085
    D.axis_title(ax, (columns["homo_sapiens"] + columns["mus_musculus"] + width) / 2, yy + 0.085,
                 "matched to the right gene")


# ---- d: identifiers their database withdrew or deleted --------------------------------------------------------------


def declared(fig, src: Sources, top: float, bottom: float, right: float) -> float:
    """Panel d: the held-out identifiers that their database discontinued (NCBI) or deleted (UniProt), whose standard is
    no gene: the share each route answers with a gene, as a bar from zero in the blue of Ensembl's record, which
    both routes' answers rest on (the gene the identifier's last release attached, followed along the record), the
    route told by its mark; human and mouse; IDTrack's shares in human are rows of the table of analyses made
    after the opening. Returns the height under its axis."""
    y = _heading(fig, "d", "IDTrack answers a discontinued or deleted identifier with the gene last attached", LEFT,
                 right, top)
    h = y - bottom
    ax = blank(fig, 0.0, bottom, right, h, xlim=(0, right), ylim=(0, h))
    label_x = LEFT + INDENT
    items = (("ncbi_gene", "withdrawn", "NCBI gene IDs,\ndiscontinued", "connected.ncbi.withdrawn_answered"),
             ("uniprot_unreviewed", "deleted", "UniProt accessions,\ndeleted",
              "connected.uniprot_unreviewed.deleted_answered"))
    at = Scale(1.6, 0.74)
    tall, lift = 0.05, 0.048
    yy = h - 0.035
    for family, status, words, row_name in items:
        yy -= 0.0 if family == "ncbi_gene" else 0.035
        for i, (organism, name) in enumerate(ORGANISMS):
            yy -= 0.19
            if i == 0:
                _words(ax, label_x, yy + lift, words, va="center")
            _words(ax, at.x0 - 0.12, yy, name, style.SECONDARY, ha="right")
            for (route, kind, dated), dy in zip(ROUTES, (lift, -lift)):
                row = _one(src, _path(RECORD, organism), family=family, route=route, fold="sealed",
                           record_status=status, truth_source="record_declared_none")
                share = _float(row["answered_truth_none_share"])
                yb = yy + dy
                ax.add_patch(Rectangle((at.x0, yb - tall / 2), at.width, tall, facecolor=style.LANE,
                                       edgecolor="none", zorder=1))
                ax.add_patch(Rectangle((at.x0, yb - tall / 2), at(share) - at.x0, tall, facecolor=style.HISTORY,
                                       edgecolor="none", zorder=2))
                D.mark(ax, at.x0 - 0.05, yb, kind, dated, 2.8, z=6)
                # each bar its share: IDTrack's in human as the table of analyses made after the opening states it
                text = (src.words(f"{{aft:after.{row_name}}}") if organism == "homo_sapiens" and kind == "idtrack"
                        else D.percent(share, 1))
                _words(ax, at.x1 + 0.34, yb, text, bold=kind == "idtrack", ha="right")
    low = _axis(ax, at, yy - 0.095, (0.0, 0.5, 1.0), "answered with a gene")
    return bottom + low


def probe_sets(fig, src: Sources, top: float, bottom: float, right: float) -> None:
    """Panel d, under its bars: the held-out probe sets of an expression array whose NCBI gene id is discontinued
    (the experiment `crossmodal`), one square each: those IDTrack answers with the right gene by the probes' own
    sequences (blue: an answer through Ensembl's gene history) and with another gene (orange), those it answers that
    the probes do not judge (grey) and those it does not answer (light). The counts of what it answers, of what the
    probes judge and of what is on another gene are rows of the table of analyses made after the opening."""
    h = top - bottom
    ax = blank(fig, 0.0, bottom, right, h, xlim=(0, right), ylim=(0, h))
    x = LEFT + INDENT
    lead = style.LEAD["label"]
    _words(ax, x, h - 0.045, src.words(
        "an array’s {crossmodal.withdrawn_probe_sets} probe sets with a discontinued NCBI gene ID:"))
    _words(ax, x, h - 0.045 - lead, src.words(
        "IDTrack answers {aftk:after.crossmodal.withdrawn.idtrack.answered}, the probes’ sequences judge "
        "{aftk:after.crossmodal.withdrawn.idtrack.judged}"))
    names = ("answered", "judged", "another")
    total, right_ = src.raw("crossmodal.withdrawn_probe_sets"), src.raw("crossmodal.withdrawn_right")
    answered, judged, another = (src.after(f"after.crossmodal.withdrawn.idtrack.{n}").value
                                 if f"after.crossmodal.withdrawn.idtrack.{n}" in src.after_rows else None
                                 for n in names)
    if None in (total, right_, answered, judged, another):
        return
    groups = [(int(right_), "record", ""), (int(another), "another", ""),
              (int(judged) - int(right_) - int(another), "light", ""), (int(answered) - int(judged), "grey", ""),
              (int(total) - int(answered), "light", "")]
    columns, pitch = 96, 0.0285
    chart_top = h - 0.045 - lead - 0.075
    D.units(ax, x, chart_top, [g for g in groups if g[0] > 0], columns=columns, pitch=pitch, size=0.0215, key=None)
    ky = chart_top - -(-int(total) // columns) * pitch - 0.075
    keys = (("record", "{crossmodal.withdrawn_right}", "right"),
            ("another", "{aftk:after.crossmodal.withdrawn.idtrack.another}", "on another gene"),
            ("grey", "", "answered, not judged"), ("light", "", "not answered"))
    kx = x
    for how, value, words in keys:
        D.units(ax, kx, ky + 0.024, [(1, how, "")], columns=1, pitch=0.048, size=0.048, key=None)
        kx += 0.07
        if value:
            kx += _width(fig, _words(ax, kx, ky, src.words(value), bold=True)) + 0.03
        kx += _width(fig, _words(ax, kx, ky, words)) + 0.1


# ---- e: a check -----------------------------------------------------------------------------------------------------


def controls(fig, src: Sources, top: float, bottom: float, left: float) -> None:
    """Panel e: every identifier of the 5 databases that the last release’s table pairs with a gene, given to
    IDTrack at that release: the share whose genes are the table’s own (in the blue of Ensembl's record, which the
    answers rest on; the count a stated key), the share where the table’s other genes lie on patches or haplotypes,
    which IDTrack sets aside by its documented rule (grey), and any other difference in orange (none is drawn where
    there is none, and its key then gives a nought, or each organism's count where there is one). A round trip
    through the table the graph was built from: a check, not an accuracy."""
    y = _heading(fig, "e", "at the last release, IDTrack returns the table’s own genes", left, RIGHT, top,
                 "identifiers of 5 databases that the last release’s table pairs with a gene")
    h = y - bottom
    w = RIGHT - left
    ax = blank(fig, left, bottom, w, h, xlim=(0, w), ylim=(0, h))
    lx = INDENT
    x0, x1 = lx + 0.46, w
    yy = h - 0.2
    others = {}
    for organism, name in ORGANISMS:
        rows = src.table(_path(CONTROLS, organism), fold="sealed", mode="inferred")
        same = sum(int(r["identical"]) for r in rows)
        aside = sum(int(r["table_genes_on_alternative_loci"]) for r in rows)
        other = sum(int(r[c]) for r in rows for c in ("one_of_several", "tie_beyond_table", "other_gene",
                                                       "unanswered", "not_in_graph"))
        total = sum(int(r["total"]) for r in rows)
        if same + aside + other != total:
            raise ValueError(f"{organism}: the classes of the controls do not add up")
        key = "human" if organism == "homo_sapiens" else "mouse"
        others[name] = other
        _words(ax, lx, yy, name)
        _words(ax, x0, yy + 0.085, src.words(f"{{connected.table_identical_{key}_ids}}") + " identifiers",
               va="baseline")
        lo, tall, span = yy - 0.032, 0.07, x1 - x0
        ax.add_patch(Rectangle((x0, lo), span * same / total, tall, facecolor=style.HISTORY, edgecolor="none",
                               zorder=2))
        if aside:
            ax.add_patch(Rectangle((x0 + span * same / total, lo), span * aside / total, tall,
                                   facecolor=style.MUTED, edgecolor="none", zorder=2))
        if other:
            ax.add_patch(Rectangle((x0 + span * (same + aside) / total, lo), span * other / total, tall,
                                   facecolor=style.HARM, edgecolor="none", zorder=2))
        yy -= 0.26
    yy += 0.08
    ax.add_patch(Rectangle((x0, yy - 0.03), 0.1, 0.06, facecolor=style.MUTED, edgecolor="none"))
    _words(ax, x0 + 0.15, yy + 0.04, "set aside by rule: the table’s\nother genes lie on patches", style.SECONDARY,
           va="top")
    yy -= 2 * style.LEAD["label"] + 0.06
    ax.add_patch(Rectangle((x0, yy - 0.03), 0.1, 0.06, facecolor=style.HARM, edgecolor="none"))
    told = ("0" if not any(others.values())
            else ", ".join(f"{D.count(n)} in {name}" for name, n in others.items()))
    _words(ax, x0 + 0.15, yy, f"any other answer: {told}", style.SECONDARY)


# ---- the sheet ------------------------------------------------------------------------------------------------------


@style.printed
def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet’s lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    fig.canvas.draw()  # a renderer, for the widths of words
    top = HEIGHT - EDGE
    a, b, c, gap = 1.7, 1.33, 1.84, 0.08
    routes(fig, src, top, top - a)
    eras(fig, src, top - a - gap, top - a - b)
    records(fig, src, top - a - b - gap, top - a - b - c)
    split = 2.86
    d_top = top - a - b - c - gap
    under = declared(fig, src, d_top, 0.0, split)
    probe_sets(fig, src, under - 0.04, EDGE, split)
    controls(fig, src, d_top, 0.0, split + 0.1)
    return fig
