"""Supplementary Figure 1 of the paper: NCBI gene ids and UniProt accessions by the era of the identifier and by what
the record says.

The identifiers are those that some Ensembl release attached to a gene and the last release attaches to none
(docs/experiments/connected.md), held out; the truth is the database’s own record, then the sequence (and the place
for NCBI gene ids). Every bar is the share not read right (a complement from zero, since the shares of accessions lie
near all), with the share on another gene as a thin orange bar under it.

- a, every route on the held-out identifiers, the database’s own history file read first beside them (`routes`;
  the scored summaries and the table of analyses made after the opening, rows 4.1 and 4.2);
- b, by the era of the identifier’s last attachment (`eras`; `summary_by_era_*`);
- c, by what the database’s own record says of the identifier, and an NCBI gene id judged again by place
  (`records`; `summary_by_record_*`, `second_reading_*`);
- d, identifiers their database withdrew or deleted, answered with the gene last attached (`declared`; rows 4.3),
  and under them the probe sets of an expression array whose NCBI gene id is discontinued, as things: what IDTrack
  answers, what the probes judge, and what is right or on another gene (`probe_sets`; the experiment `crossmodal`,
  rows 7.1);
- e, the check of the reading: at the last release one call returns the table’s own genes (`controls`;
  `controls/<label>/counts_*`).

Human and mouse stand side by side; only human has the rows read after the opening and printed numbers. Every
printed number is a stated key or a row of the table of analyses made after the opening; every other number is a
mark drawn from the stored tables.
"""
from __future__ import annotations

from collections.abc import Callable, Sequence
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
HEADLINE = "NCBI gene ids and UniProt accessions by the era of the identifier and by what the record says."

LEFT = style.MARGIN + 0.015  # no glyph within 0.04 in of the trim
SCORE = "results/experiments/sealed/connected/derived/score/"
SUMMARY = SCORE + "summary_{organism}_idtrack-{label}_sealed.tsv"
ERA = SCORE + "summary_by_era_{organism}_idtrack-{label}_sealed.tsv"
RECORD = SCORE + "summary_by_record_{organism}_idtrack-{label}_sealed.tsv"
SECOND = SCORE + "second_reading_{organism}_idtrack-{label}_sealed.tsv"
CONTROLS = "results/experiments/sealed/connected/derived/controls/{label}/counts_{organism}_sealed.tsv"
ORGANISMS = (("homo_sapiens", "human"), ("mus_musculus", "mouse"))
KINDS = (("ncbi_gene", "NCBI gene ids", "connected.ncbi", "table1.ncbi"),
         ("uniprot_unreviewed", "UniProt accessions, unreviewed", "connected.uniprot_unreviewed", "table1.protein"))
"""The two kinds of the scorecard read here: the family of the experiment, its words, the prefix of its rows in the
table of analyses made after the opening and the prefix of its stated keys."""
CALL, CAREFUL = "idtrack_inferred", "release_walk"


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
class Miss:
    """What a route does not read right, as a bar draws it: the share not read right (`value`) with its interval,
    the share on another gene (`harm`); `text` and `harm_text` what the panel prints beside them (stated keys and
    rows only)."""

    value: float
    low: float | None = None
    high: float | None = None
    harm: float | None = None
    text: str = ""
    harm_text: str = ""


def _miss(row: dict[str, str], interval: str = "right_bootstrap") -> Miss:
    """A route’s row of a scored summary as a miss: one less the share right (its interval turned)."""
    right = _float(row["right_share"])
    low, high = _ends(row[interval])
    return Miss(1.0 - right, None if high is None else 1.0 - high, None if low is None else 1.0 - low,
                _float(row["other_gene_share"]))


def _one(src: Sources, path: str, **where) -> dict[str, str]:
    found = src.table(path, **where)
    if len(found) != 1:
        raise ValueError(f"{path}: {len(found)} rows hold {where}")
    return found[0]


# ---- the drawing of a miss ------------------------------------------------------------------------------------------


class Scale:
    """A share axis drawn on a blank axis in inches: `x0` its zero, `width` its length, `limit` the share at its
    end."""

    def __init__(self, x0: float, width: float, limit: float) -> None:
        self.x0, self.width, self.limit = x0, width, limit

    def __call__(self, share: float) -> float:
        return self.x0 + self.width * min(share, self.limit) / self.limit

    @property
    def x1(self) -> float:
        return self.x0 + self.width


def _bar(ax, at: Scale, y: float, miss: Miss, kind: str, tall: float = 0.046, track: bool = True,
         fill: str | None = None) -> None:
    """One route’s bar at height `y` (its centre) on its scale: the pale track the length of the axis, the bar from
    zero in the route’s grey (what is not read right rests on nothing) or, for a bar of answers, in `fill`, the hue
    of what the answers rest on; its interval as a whisker over it and the share on another gene as a thin orange
    bar under it."""
    top, bottom = y + tall * 0.62, y - tall * 0.38
    if track:
        ax.add_patch(Rectangle((at.x0, bottom), at.width, top - bottom, facecolor=style.LANE, edgecolor="none",
                               zorder=1))
    ax.add_patch(Rectangle((at.x0, bottom), at(miss.value) - at.x0, top - bottom,
                           facecolor=fill or style.ROUTE_GREY[kind], edgecolor="none", zorder=2))
    if miss.low is not None and miss.high is not None:
        yy = top + 0.012
        ax.plot([at(miss.low), at(miss.high)], [yy, yy], color=style.INK, linewidth=style.LINE, zorder=4,
                solid_capstyle="butt")
        for end in (miss.low, miss.high):
            ax.plot([at(end)] * 2, [yy - 0.012, yy + 0.012], color=style.INK, linewidth=style.LINE, zorder=4,
                    solid_capstyle="butt")
    if miss.harm:
        ax.add_patch(Rectangle((at.x0, bottom - 0.022), max(at(miss.harm) - at.x0, 0.004), 0.016,
                               facecolor=style.HARM, edgecolor="none", zorder=2))


def _axis(ax, at: Scale, y: float, ticks: Sequence[float], label: str | None = None, decimals: int = 0) -> float:
    """The scale’s axis at height `y`: a line, its ticks and their labels, and its label under them; returns the
    height under it."""
    ax.plot([at.x0, at.x1], [y, y], color=style.INK, linewidth=style.LINE, zorder=3, solid_capstyle="butt")
    for t in ticks:
        ax.plot([at(t)] * 2, [y, y - 0.03], color=style.INK, linewidth=style.LINE, zorder=3)
        ax.text(at(t), y - 0.045, D.percent(t, decimals), fontsize=style.SIZE["tick"], ha="center", va="top",
                color=style.INK)
    y -= 0.045 + style.LEAD["tick"]
    if label:
        D.axis_title(ax, (at.x0 + at.x1) / 2, y, label)
        y -= style.LEAD[style.AXIS_TITLE]
    return y


def _label(ax, x: float, y: float, kind: str | None, words: str, bold: bool = False, size: str = "label",
           dated: bool | None = True, color: str = style.INK) -> None:
    """A row’s label: the route’s mark, then its words."""
    if kind:
        D.mark(ax, x + 0.025, y, kind, dated, 3.9 if kind == "usual" else 3.4, z=6)
    ax.text(x + (0.07 if kind else 0.0), y, words, fontsize=style.SIZE[size], ha="left", va="center_baseline",
            color=color, fontweight="bold" if bold else "normal")


def _right(ax, x: float, y: float, text: str, color: str = style.INK, size: str = "tick", bold: bool = False) -> None:
    if text:
        ax.text(x, y, text, fontsize=style.SIZE[size], ha="right", va="center_baseline", color=color,
                fontweight="bold" if bold else "normal")


def _key(ax, x: float, y: float, pitch: float = 0.085) -> None:
    """The key of the bars, one item a line from (x, y) down: a bar of what is not read right, the thin orange bar
    of an answer on another gene, the whisker of the interval."""
    size = style.SIZE["small"]
    ax.add_patch(Rectangle((x, y - 0.018), 0.16, 0.036, facecolor=style.MUTED, edgecolor="none"))
    ax.text(x + 0.21, y, "not read right", fontsize=size, ha="left", va="center_baseline", color=style.INK)
    y -= pitch
    ax.add_patch(Rectangle((x, y - 0.008), 0.16, 0.016, facecolor=style.HARM, edgecolor="none"))
    ax.text(x + 0.21, y, "of it, on another gene", fontsize=size, ha="left", va="center_baseline", color=style.INK)
    y -= pitch
    ax.plot([x, x + 0.16], [y, y], color=style.INK, linewidth=style.LINE)
    for end in (x, x + 0.16):
        ax.plot([end, end], [y - 0.012, y + 0.012], color=style.INK, linewidth=style.LINE)
    ax.text(x + 0.21, y, "95% CI", fontsize=size, ha="left", va="center_baseline", color=style.INK)


def _width(fig, text) -> float:
    """The width of a drawn text in inches."""
    return text.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi


# ---- a: every route, with the database’s own history file -------------------------------------------------------


def _after_miss(src: Sources, name: str, harm: str | None) -> Miss:
    """A route read after the opening, as a miss: one less its share right (its interval turned), its share on
    another gene, both printed from their rows."""
    right = src.after(name)
    other = src.after(harm) if harm else None
    return Miss(1.0 - right.value, 1.0 - right.high if right.high is not None else None,
                1.0 - right.low if right.low is not None else None, other.value if other else None,
                src.words(f"{{aft:{name}}}†"), src.words(f"{{aft:{harm}}}†") if harm else "")


def _route_misses(src: Sources, family: str, after: str, keys: str, organism: str) -> list[tuple]:
    """The rows of panel a for one kind and organism: (kind of route, words, bold, miss)."""
    path = _path(SUMMARY, organism)
    call = _miss(_one(src, path, family=family, stratum="main", route=CALL, fold="sealed"))
    careful = _miss(_one(src, path, family=family, stratum="main", route=CAREFUL, fold="sealed"))
    # every bar prints its values: the stated keys where the paper states them (human), else the stored summary's
    for miss in (call, careful):
        miss.text = D.percent(1.0 - miss.value, 1)
        miss.harm_text = D.percent(miss.harm, 1) if miss.harm is not None else ""
    if organism != "homo_sapiens":
        return [("idtrack", "IDTrack", True, call), ("careful", "the careful route", False, careful)]
    call.text = src.words(f"{{valc:{keys}.idtrack_inferred_share}}%")
    call.harm_text = src.words(f"{{aft:after.{after}.idtrack_another_gene}}†")
    careful.text = src.words(f"{{valc:{keys}.release_walk_share}}%")
    return [("idtrack", "IDTrack", True, call), ("careful", "the careful route", False, careful),
            ("careful", "the history file, read first", False,
             _after_miss(src, f"after.{after}.history_first_right", f"after.{after}.history_first_another_gene")),
            ("other", "the file, then IDTrack", False,
             _after_miss(src, f"after.{after}.history_then_idtrack_right",
                         f"after.{after}.history_then_idtrack_another_gene"))]


def _ahead(src: Sources, after: str) -> bool:
    """Whether the file read first is ahead of one call: the interval of the call less the file lies below zero."""
    row = src.after(f"after.{after}.idtrack_minus_history_first")
    return row.high is not None and row.high < 0


def routes(fig, src: Sources, top: float, bottom: float) -> None:
    """Panel a: for each kind (NCBI gene ids; unreviewed UniProt accessions) and organism, each route’s share not
    read right on the held-out identifiers, with its share on another gene; for human, the database’s own history
    file read first and the file then one call where it is silent (rows of the table of analyses made after the
    opening). The title says the file is ahead of one call only where both intervals of the call less the file lie
    below zero, and that the file then one call reads most only where it reads more than both in both kinds."""
    ahead = all(_ahead(src, after) for _, _, after, _ in KINDS)
    most = all(src.after(f"after.{a}.history_then_idtrack_minus_history_first").low > 0
               and src.after(f"after.{a}.history_then_idtrack_right").value
               > src.values.values[f"{k}.idtrack_inferred_share"].raw[0] for _, _, a, k in KINDS)
    title = ("the database’s own history file, then IDTrack where the file is silent,\nreads the most "
             "identifiers that Ensembl’s table of today no longer attaches" if ahead and most
             else "every route, with the database’s own history file read first")
    y = D.heading(fig, "a", title, LEFT, top)
    h = y - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, h, xlim=(0, style.WIDTH), ylim=(0, h))
    label_x = LEFT + 0.16
    blocks = ((1.6, 0.86), (3.42, 0.86))
    cols = (0.34, 0.8)
    limits = {"ncbi_gene": (0.6, (0.0, 0.2, 0.4, 0.6)), "uniprot_unreviewed": (0.05, (0.0, 0.02, 0.04))}
    head_y = h - 0.06
    pitch, gap = 0.12, 0.105
    for (family, words, after, keys), (x0, width) in zip(KINDS, blocks):
        limit, ticks = limits[family]
        at = Scale(x0, width, limit)
        ax.text(x0, head_y, words, fontsize=style.SIZE["label"], ha="left", va="center_baseline", color=style.INK,
                fontweight="bold")
        yy = head_y - 0.03
        for organism, name in ORGANISMS:
            yy -= gap
            if family == KINDS[0][0]:
                ax.text(label_x, yy, name, fontsize=style.SIZE["note"], ha="left", va="center_baseline",
                        color=style.SECONDARY)
            if organism == "homo_sapiens":
                _right(ax, at.x1 + cols[0], yy, "read right", style.INK, "small")
                _right(ax, at.x1 + cols[1], yy, "another gene", style.INK, "small")
            for kind, words_, bold, miss in _route_misses(src, family, after, keys, organism):
                yy -= pitch
                if family == KINDS[0][0]:
                    _label(ax, label_x, yy, kind, words_, bold, dated=kind != "idtrack")
                _bar(ax, at, yy, miss, kind)
                _right(ax, at.x1 + cols[0], yy, miss.text, bold=bold)
                _right(ax, at.x1 + cols[1], yy, miss.harm_text)
        _axis(ax, at, yy - 0.07, ticks, "share not read right")
    _key(ax, label_x + 0.02, yy - 0.115, pitch=0.075)


# ---- b: by the era of the last attachment ---------------------------------------------------------------------------


ERAS = ("48-54", "55-75", "76-100", "101-115")
"""The eras of an identifier’s last attachment as the experiment writes them (`connected.score.era`: the first and
the last release; the first two carry the assembly’s name after them)."""


def eras(fig, src: Sources, top: float, bottom: float) -> None:
    """Panel b: small multiples, one per kind and organism, of the share not read right by the era of the
    identifier’s last attachment (a stretch of Ensembl releases, its first release at its left tick and the last
    release read at the right end), one call (circle) beside the careful route (square), each with its interval,
    the share on another gene as a thin orange bar from zero under each mark."""
    cells = [(k, o) for k in KINDS for o in ORGANISMS]
    misses = {}
    for (family, _, _, _), (organism, _) in cells:
        rows = src.table(_path(ERA, organism), family=family, fold="sealed")
        for era in ERAS:
            for route in (CAREFUL, CALL):
                found = [r for r in rows if r["era"].split(" ")[0] == era and r["route"] == route]
                if len(found) != 1:
                    raise ValueError(f"{organism} {family} {era} {route}: {len(found)} rows")
                misses[family, organism, era, route] = _miss(found[0])
    fewer = all(misses[f, o, e, CALL].value < misses[f, o, e, CAREFUL].value for (f, o, e, r) in misses if r == CALL)
    title = ("in every era of the last attachment, IDTrack misses fewer identifiers than the careful route" if fewer
             else "by the era of the identifier’s last attachment")
    y = D.heading(fig, "b", title, LEFT, top,
                  "each kind on its own scale; in human, releases 48 to 54 are of NCBI36, 55 to 75 of GRCh37")
    h = y - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, h, xlim=(0, style.WIDTH), ylim=(0, h))
    cell_w = 0.96
    starts = (0.48, 1.6, 2.96, 4.08)
    base, plot_h = 0.25, h - 0.43
    limits = {"ncbi_gene": (0.8, (0.0, 0.4, 0.8)), "uniprot_unreviewed": (0.11, (0.0, 0.05, 0.1))}
    for i, ((family, words, _, _), (organism, name)) in enumerate(cells):
        x0 = starts[i]
        limit, ticks = limits[family]

        def y_of(share: float, limit=limit) -> float:
            return base + plot_h * min(share, limit) / limit

        ax.text(x0 + cell_w / 2, h - 0.01, f"{words.split(',')[0]}, {name}", fontsize=style.SIZE["tick"],
                ha="center", va="top", color=style.INK)
        ax.plot([x0, x0 + cell_w], [base, base], color=style.INK, linewidth=style.LINE, solid_capstyle="butt")
        if i % 2 == 0:
            ax.plot([x0 - 0.03, x0 - 0.03], [base, y_of(limit)], color=style.INK, linewidth=style.LINE)
            for t in ticks:
                ax.plot([x0 - 0.055, x0 - 0.03], [y_of(t)] * 2, color=style.INK, linewidth=style.LINE)
                ax.text(x0 - 0.07, y_of(t), D.percent(t), fontsize=style.SIZE["small"], ha="right", va="center",
                        color=style.INK)
        step = cell_w / len(ERAS)
        for j, era in enumerate(ERAS):
            edge = x0 + step * j
            ax.plot([edge, edge], [base, base - 0.025], color=style.INK, linewidth=style.LINE)
            ax.text(edge, base - 0.035, era.split("-")[0], fontsize=style.SIZE["small"], ha="center", va="top",
                    color=style.INK)
        ax.plot([x0 + cell_w] * 2, [base, base - 0.025], color=style.INK, linewidth=style.LINE)
        ax.text(x0 + cell_w, base - 0.035, ERAS[-1].split("-")[1], fontsize=style.SIZE["small"], ha="center",
                va="top", color=style.INK)
        for route, kind, dx in ((CAREFUL, "careful", -0.033), (CALL, "idtrack", 0.033)):
            xs, ys = [], []
            for j, era in enumerate(ERAS):
                miss = misses[family, organism, era, route]
                x = x0 + step * (j + 0.5) + dx
                if miss.harm:
                    ax.add_patch(Rectangle((x - 0.006, base), 0.012, y_of(miss.harm) - base, facecolor=style.HARM,
                                           edgecolor="none", zorder=2))
                if miss.low is not None and miss.high is not None:
                    ax.plot([x, x], [y_of(miss.low), y_of(miss.high)], color=style.ROUTE_GREY[kind],
                            linewidth=style.LINE, zorder=4, solid_capstyle="butt")
                xs.append(x)
                ys.append(y_of(miss.value))
            ax.plot(xs, ys, color=style.ROUTE_GREY[kind], linewidth=0.7, zorder=3)
            for x, yv in zip(xs, ys):
                D.mark(ax, x, yv, kind, kind != "idtrack", 3.4, z=6)
    D.axis_title(ax, LEFT + 0.16, base + plot_h / 2, "share not read right", va="center", rotation=90)
    D.axis_title(ax, style.WIDTH / 2, base - 0.12, "Ensembl releases of the last attachment, by era")


# ---- c: by what the record says ---------------------------------------------------------------------------------------


RECORDS = (
    ("ncbi_gene", "NCBI gene ids", (
        ("NCBI keeps the id; truth: NCBI’s own pairing", RECORD, {"record_status": "current", "truth_source": "record"}),
        ("NCBI replaced the id; truth: its history, then\nNCBI’s pairing", RECORD,
         {"record_status": "replaced", "truth_source": "record"}),
        ("either, judged again by the place of NCBI’s gene", SECOND, {"second_truth": "place_of_ncbi_gene"}),
    )),
    ("uniprot_unreviewed", "UniProt accessions, unreviewed", (
        ("a secondary accession; truth: its primary’s genes", RECORD,
         {"record_status": "secondary", "truth_source": "record"}),
        ("a primary entry its record pairs with no gene;\ntruth: its sequence", RECORD,
         {"record_status": "primary", "truth_source": "sequence"}),
    )),
)
"""The rows of panel c: for each kind, what the database’s own record says of the identifier, in words, the table
that scores it and the rows that hold it."""


def records(fig, src: Sources, top: float, bottom: float) -> None:
    """Panel c: for each kind, the held-out identifiers by what the database’s own record says of them, one call’s
    bar over the careful route’s, human and mouse; the living NCBI gene ids whose truth is NCBI’s own pairing print
    the call’s share on another gene (stated keys), and are judged again by the place of NCBI’s gene."""
    found = {}
    for family, _, rows_ in RECORDS:
        for _, template, where in rows_:
            for organism, _ in ORGANISMS:
                for route in (CALL, CAREFUL):
                    row = _one(src, _path(template, organism), family=family, route=route, fold="sealed", **where)
                    found[family, template, tuple(sorted(where.items())), organism, route] = _miss(
                        row, "right_bootstrap" if "right_bootstrap" in row else "right_wilson")
    fewer = all(m.value < found[k[:4] + (CAREFUL,)].value for k, m in found.items() if k[4] == CALL)
    title = ("by what the database’s own record says: in every class, IDTrack misses fewer than the careful route"
             if fewer else "by what the database’s own record says of the identifier")
    y = D.heading(fig, "c", title, LEFT, top, "the identifiers whose truth names a gene; each kind on its own scale")
    h = y - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, h, xlim=(0, style.WIDTH), ylim=(0, h))
    label_x = LEFT + 0.16
    columns = {"homo_sapiens": 2.27, "mus_musculus": 3.76}
    width = 0.8
    limits = {"ncbi_gene": (0.65, (0.0, 0.2, 0.4, 0.6)), "uniprot_unreviewed": (0.06, (0.0, 0.02, 0.04, 0.06))}
    yy = h - 0.1
    pitch = 0.18
    for k, (family, words, rows) in enumerate(RECORDS):
        limit, ticks = limits[family]
        yy -= 0.0 if k == 0 else 0.05
        ax.text(label_x, yy, words, fontsize=style.SIZE["label"], ha="left", va="center_baseline", color=style.INK,
                fontweight="bold")
        if k == 0:
            for organism, name in ORGANISMS:
                ax.text(columns[organism], yy, name, fontsize=style.SIZE["note"], ha="left", va="center_baseline",
                        color=style.SECONDARY)
                _right(ax, columns[organism] + width + 0.33, yy, "read right", style.INK, "small")
        yy -= 0.02
        for i, (words_, template, where) in enumerate(rows):
            yy -= pitch + (0.13 if i > 0 and family == "ncbi_gene" and rows[i - 1][2].get("record_status") == "current"
                           else 0.0)
            current = family == "ncbi_gene" and where.get("record_status") == "current"
            ax.text(label_x + 0.07, yy + (0.04 if current else 0.0), words_, fontsize=style.SIZE["tick"], ha="left",
                    va="center", color=style.INK, linespacing=1.05)
            if current:
                ax.text(label_x + 0.07, yy - 0.012, src.words(
                    "IDTrack on another gene: {valc:connected.ncbi_another_gene_human_share}% in human,\n"
                    "{valc:connected.ncbi_another_gene_mouse_share}% in mouse"), fontsize=style.SIZE["small"],
                    ha="left", va="top", color=style.SECONDARY, linespacing=1.15)
            for organism, _ in ORGANISMS:
                at = Scale(columns[organism], width, limit)
                for route, kind, dy in ((CALL, "idtrack", 0.045), (CAREFUL, "careful", -0.045)):
                    miss = found[family, template, tuple(sorted(where.items())), organism, route]
                    _bar(ax, at, yy + dy, miss, kind, tall=0.03)
                    D.mark(ax, at.x0 - 0.045, yy + dy + 0.004, kind, kind != "idtrack", 2.8, z=6)
                    _right(ax, at.x1 + 0.33, yy + dy, D.percent(1.0 - miss.value, 1), size="small",
                           bold=kind == "idtrack")
        low = yy
        for organism, _ in ORGANISMS:
            low = _axis(ax, Scale(columns[organism], width, limit), yy - 0.075, ticks)
        yy = low
    D.axis_title(ax, (columns["homo_sapiens"] + columns["mus_musculus"] + width) / 2, yy + 0.005,
                 "share not read right")


# ---- d: where the database says none -------------------------------------------------------------------------------


def declared(fig, src: Sources, top: float, bottom: float, right: float) -> None:
    """Panel d: the held-out identifiers that their database withdrew (NCBI) or deleted (UniProt), whose truth is no
    gene: the share each route answers with a gene, the bar in the hue of Ensembl's record, which both routes'
    answers rest on (the gene the identifier's last release attached, followed along the record), the route told by
    its mark; human and mouse; the call’s counts in human are rows of the table of analyses made after the opening
    (4.3)."""
    y = D.heading(fig, "d", "where the database says none, IDTrack\nanswers with the gene last attached", LEFT, top,
                  "identifiers their database withdrew or deleted")
    h = y - bottom
    ax = blank(fig, 0.0, bottom, right, h, xlim=(0, right), ylim=(0, h))
    label_x = LEFT + 0.16
    items = (("ncbi_gene", "withdrawn", "NCBI gene ids withdrawn", "connected.ncbi.withdrawn_answered"),
             ("uniprot_unreviewed", "deleted", "UniProt accessions deleted",
              "connected.uniprot_unreviewed.deleted_answered"))
    at = Scale(1.12, 0.98, 1.0)
    yy = h - 0.015
    for family, status, words, row_name in items:
        yy -= 0.07 if family == "ncbi_gene" else 0.13
        ax.text(label_x, yy, words, fontsize=style.SIZE["tick"], ha="left", va="center_baseline", color=style.INK)
        for organism, name in ORGANISMS:
            yy -= 0.155 if organism == "homo_sapiens" else 0.175
            ax.text(label_x + 0.07, yy, name, fontsize=style.SIZE["small"], ha="left", va="center_baseline",
                    color=style.SECONDARY)
            for route, kind, dy in ((CALL, "idtrack", 0.0435), (CAREFUL, "careful", -0.0435)):
                row = _one(src, _path(RECORD, organism), family=family, route=route, fold="sealed",
                           record_status=status, truth_source="record_declared_none")
                share = _float(row["answered_truth_none_share"])
                _bar(ax, at, yy + dy, Miss(share), kind, tall=0.028, fill=style.HISTORY)
                D.mark(ax, at.x0 - 0.04, yy + dy + 0.004, kind, kind != "idtrack", 2.6, z=6)
                # each bar its share: IDTrack's in human as the table of analyses after the opening states it
                text = (src.words(f"{{aft:after.{row_name}}}†") if organism == "homo_sapiens" and kind == "idtrack"
                        else D.percent(share, 1))
                _right(ax, at.x1 + 0.4, yy + dy, text, size="small", bold=kind == "idtrack")
    _axis(ax, at, yy - 0.08, (0.0, 0.5, 1.0), "share answered with a gene")


def probe_sets(fig, src: Sources, top: float, bottom: float, right: float) -> None:
    """Panel d, under its bars: the held-out probe sets of the most used expression array whose NCBI gene id is
    discontinued (the experiment `crossmodal`), as things, one square each: those IDTrack answers right by the
    probes' own sequences (blue: read through Ensembl's gene history) and on another gene (orange), those it answers
    that the probes do not judge (grey) and those it does not answer (light). The counts of what it answers, of what
    the probes judge and of what is on another gene are rows of the table of analyses made after the opening (7.1,
    †)."""
    h = top - bottom
    ax = blank(fig, 0.0, bottom, right, h, xlim=(0, right), ylim=(0, h))
    x = LEFT + 0.16
    small = style.SIZE["small"]
    ax.text(x, h - 0.035, src.words("{crossmodal.withdrawn_probe_sets} probe sets of an array carry a discontinued "
                                    "NCBI gene id"), fontsize=small, fontweight="bold", ha="left",
            va="center_baseline", color=style.INK)
    ax.text(x, h - 0.12, src.words("IDTrack answers {aftk:after.crossmodal.withdrawn.idtrack.answered}†; the probes "
                                   "decide {aftk:after.crossmodal.withdrawn.idtrack.judged}† of them"),
            fontsize=small, ha="left", va="center_baseline", color=style.INK)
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
    columns, pitch = 88, 0.0285
    chart_top = h - 0.175
    D.units(ax, x, chart_top, [g for g in groups if g[0] > 0], columns=columns, pitch=pitch, size=0.0215, key=None)
    ky = chart_top - -(-int(total) // columns) * pitch - 0.055
    keys = (("record", "{crossmodal.withdrawn_right}", "right"),
            ("another", "{aftk:after.crossmodal.withdrawn.idtrack.another}†", "on another gene"),
            ("grey", "", "answered, not judged"), ("light", "", "not answered"))
    kx = x
    for how, value, words in keys:
        D.units(ax, kx, ky + 0.02, [(1, how, "")], columns=1, pitch=0.04, size=0.04, key=None)
        kx += 0.06
        if value:
            label = ax.text(kx, ky, src.words(value), fontsize=small, fontweight="bold", ha="left", va="center",
                            color=style.INK)
            kx += _width(fig, label) + 0.025
        label = ax.text(kx, ky, words, fontsize=small, ha="left", va="center", color=style.INK)
        kx += _width(fig, label) + 0.1


# ---- e: the check of the reading -------------------------------------------------------------------------------------


def controls(fig, src: Sources, top: float, bottom: float, left: float) -> None:
    """Panel e: every identifier of the five databases that the last release’s table pairs with a gene, read by one
    call at that release: the share whose genes are the table’s own (in the hue of Ensembl's record, which the
    answers rest on; the count a stated key), the share where
    the table’s other genes lie on patches or haplotypes, which the call sets aside by its documented rule (grey),
    and any other difference in orange (none is drawn where there is none, and its key then says so, with each
    organism's count where there is one). A round trip through the table the
    graph was built from: a check, not an accuracy."""
    y = D.heading(fig, "e", "a check: at the last release, IDTrack\nreturns the table’s own genes", left, top,
                  "identifiers of five databases that the last release’s\ntable pairs with a gene")
    h = y - bottom
    w = style.WIDTH - left
    ax = blank(fig, left, bottom, w, h, xlim=(0, w), ylim=(0, h))
    lx = 0.16
    x0, x1 = lx + 0.42, w - 0.04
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
        ax.text(lx, yy, name, fontsize=style.SIZE["tick"], ha="left", va="center_baseline", color=style.INK)
        ax.text(x0, yy + 0.075, src.words(f"{{connected.table_identical_{key}_ids}}") + " identifiers whose genes "
                "are the table’s own", fontsize=style.SIZE["small"], ha="left", va="baseline", color=style.INK)
        lo, tall, span = yy - 0.032, 0.07, x1 - x0
        ax.add_patch(Rectangle((x0, lo), span * same / total, tall, facecolor=style.HISTORY, edgecolor="none",
                               zorder=2))
        if aside:
            ax.add_patch(Rectangle((x0 + span * same / total, lo), span * aside / total, tall,
                                   facecolor=style.MUTED, edgecolor="none", zorder=2))
        if other:
            ax.add_patch(Rectangle((x0 + span * (same + aside) / total, lo), span * other / total, tall,
                                   facecolor=style.HARM, edgecolor="none", zorder=2))
        yy -= 0.22
    yy += 0.07
    ax.add_patch(Rectangle((x0, yy - 0.025), 0.1, 0.05, facecolor=style.MUTED, edgecolor="none"))
    ax.text(x0 + 0.14, yy + 0.03, "the table’s other genes on patches, set\naside by IDTrack’s documented rule",
            fontsize=style.SIZE["small"], ha="left", va="top", color=style.SECONDARY, linespacing=1.1)
    yy -= 0.2
    ax.add_patch(Rectangle((x0, yy - 0.025), 0.1, 0.05, facecolor=style.HARM, edgecolor="none"))
    told = ("none" if not any(others.values())
            else ", ".join(f"{D.count(n)} in {name}" for name, n in others.items()))
    ax.text(x0 + 0.14, yy + 0.03, f"any other answer: {told}",
            fontsize=style.SIZE["small"], ha="left", va="top", color=style.SECONDARY, linespacing=1.1)


# ---- the sheet ------------------------------------------------------------------------------------------------------


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet’s lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    top = HEIGHT - 0.045
    a, b, c = 1.58, 1.16, 2.12
    routes(fig, src, top, top - a)
    eras(fig, src, top - a - 0.08, top - a - b)
    records(fig, src, top - a - b - 0.08, top - a - b - c)
    split = 2.75
    foot = 0.47  # panel d's bars stand over its probe sets
    declared(fig, src, top - a - b - c - 0.08, foot, split)
    probe_sets(fig, src, foot - 0.03, 0.03, split)
    controls(fig, src, top - a - b - c - 0.08, 0.0, split)
    return fig
