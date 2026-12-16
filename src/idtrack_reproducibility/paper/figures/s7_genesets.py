"""Supplementary Figure 7 of the paper: gene lists matched years after they were written, and what a symbol updater
does to them.

On the published lists of the experiment `knowledge` (docs/experiments/knowledge.md):

- a, published lists by the year they were written: the entries each route does not match to their gene, and
  IDTrack's answers on another gene (`lists`);
- b, marker entries by the year of the paper each cites (`markers`);
- c, entries that each symbol updater, the committee's file and the careful route answer with another gene: one
  approved symbol the most used updater turns into another gene's, as two cards; the approved symbols counted on
  those every route decides, with IDTrack's count beside them, its answers that carry the symbol asked on a second
  gene record the pale part of its bar; and four published lists, on which IDTrack is not counted in this panel
  (`rewritten`);
- d, gene sets whose genes did not change since 2017, matched whole (`genesets`);
- e, a subtype signature's calls on two cohorts when the join of its symbols changes (`signature`);
- across the foot, the key of the routes' marks and of the orange of an answer on another gene.

Marks: the usual route (exact matching, a symbol updater) an open diamond, the careful route a filled square, IDTrack
a circle, open where it is given no release and filled where it is given the release at the entry's date; the
committee's file, which is none of these, stands under its words alone (a tick where the routes are marks on one
line).

Every standard is one IDTrack did not write: the committee's identifier for an approved symbol, the identifier
written beside each symbol for the other lists. The halves follow the paper's rule (docs/fold.md, "Which half each
stated number reads"): a panel that sets a route beside IDTrack takes every route on the held-out half (panels a, b
and d); a panel without an answer of IDTrack takes both halves (panels c and e, the routes without IDTrack), save the
one answer of IDTrack panel c draws, the approved symbols it answers with another gene, rows of the table of analyses
made after the opening on both halves.

Every bar carries its value, from the experiment's published tables: a share of entries, sets or tumors as a whole
percentage ("<1%" for a share under half a percent), a count of entries in panel c, a count of sets in panel d.
Where a row of the table of analyses made after the opening holds a number (`CENSUS_AFTER`, `SECOND_RECORD`, `REST`,
`SETS_AFTER`), the panel prints the row's and checks that the row counts what the bar draws; a dagger marks them once:
at panel c's title, and at the one such row of panel d.
"""
from __future__ import annotations

from collections.abc import Mapping
from pathlib import Path

from matplotlib.patches import BoxStyle, FancyArrowPatch, FancyBboxPatch, Rectangle
from matplotlib.transforms import offset_copy

from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources

__all__ = ["CALL", "CENSUS_AFTER", "EXACT", "HEADLINE", "HEIGHT", "LISTS", "PANELS", "REST", "SAME_SYMBOL",
           "SECOND_RECORD", "SETS_AFTER", "THIRD", "UPDATER", "approved_count", "approved_rows",
           "approved_second_record", "draw", "genesets", "lists", "markers", "rewritten", "second_record",
           "sets_rows", "signature"]

HEIGHT = 6.9
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 5
"""The number of lettered panels (a to e)."""
HEADLINE = ("Gene lists matched years after they were written: what exact matching misses, what symbol updaters "
            "rewrite, and what IDTrack matches.")
INDENT = 0.16
"""Where a panel's title stands right of its letter (`draw.heading`)."""

RATES = "results/experiments/sealed/knowledge/scores/{label}/rates_sealed.tsv"
GENESETS = "results/experiments/sealed/knowledge/scores/{label}/genesets_sealed.tsv"
PAM50 = "results/experiments/sealed/knowledge/scores/{label}/pam50_summary_sealed.tsv"
CHANGED = "results/experiments/knowledge/scores/{label}/tables/census_changed_by_updaters.tsv"

# The lists of panel a, oldest first, with the year each was written: the dates the experiment gives each list's
# entries (`experiments/knowledge/tables.py`: the signatures' publications, `SIGNATURE_DATES`; the cell-cycle lists'
# publication, `CC_DATE`, and their update; the versions of PanglaoDB and MSigDB; the committee's set of today).
LISTS = (("signature_gene70", "70-gene signature", "2002"),
         ("signature_oncotypedx", "21-gene signature", "2004"),
         ("signature_pam50", "PAM50", "2009"),
         ("cc_genes_2016", "cell-cycle lists", "2016"),
         ("msigdb_6.0", "MSigDB 6.0", "2017"),
         ("cc_genes_updated_2019", "cell-cycle, updated", "2019"),
         ("panglaodb", "PanglaoDB", "2020"),
         ("msigdb_2026.2.Hs", "MSigDB 2026.2", "2026"),
         ("census_hgnc", "approved symbols", "today"))

# The routes, as the experiment's tables name them: (route, words, kind of mark, dated, bold). The kinds are the
# paper's: the usual route a diamond (exact matching and the symbol updaters, each named), the careful route a square,
# IDTrack a circle, open where it is given no release and filled where it is given the release at the entry's date. A
# route that is none of these (the committee's file) has no kind: it stands under its words alone.
EXACT = ("exact", "exact matching", "usual", False, False)
UPDATER = ("seurat_today", "Seurat’s UpdateSymbolList", "usual", False, False)
UPDATER_SHORT = ("seurat_today", "Seurat’s updater", "usual", False, False)
UPDATER_2019 = ("seurat_2019", "the same, its rule of 2019", "usual", False, False)
SECOND = ("limma_table", "limma’s aliases", "usual", False, False)
THIRD = ("hgnchelper", "HGNChelper", "usual", False, False)
COMMITTEE = ("committee", "HGNC’s file", None, True, False)
CAREFUL = ("release_aware", "table of its date, walked", "careful", True, False)
CALL = ("idtrack_none", "IDTrack", "idtrack", False, True)
CALL_DATED = ("idtrack_date", "IDTrack, at its date", "idtrack", True, True)

HELD_OUT, BOTH = "sealed", "both"
"""The halves: a panel with IDTrack takes every route on the held-out half, a panel without it both halves."""


def _share(v: float) -> str:
    """A bar's share as printed: a whole percentage, "<1%" under half a percent, "0" at none."""
    return "0" if v == 0 else "<1%" if v < 0.005 else D.percent(v)


COLUMN = 0.36
"""The room (in) of a column of values right of a panel's axis."""
SEEN = 0.02
"""The least share of answers on another gene that panel b names in its note: a thinner bar is a sliver of under a
hundredth of an inch on b's narrow tracks."""


def _grey(kind: str | None) -> str:
    """The grey of a route's bar and mark: its kind's, and for a route without a kind that of any other route."""
    return style.ROUTE_GREY[kind or "other"]


def _title(fig, letter: str, words: str, left: float, right: float, top: float) -> float:
    """A panel's heading (`draw.heading`), its title broken to the panel's width. Returns the height under it."""
    return D.heading(fig, letter, D.wrap(fig, words, right - left - INDENT - 0.01, "title", True, vector=True), left,
                     top, indent=INDENT)


def _column(ax, y: float, text: str, head: bool = False, color: str | None = None, at: float = COLUMN,
            bold: bool = False) -> None:
    """A value in a column right of the axis at row `y` (right-aligned `at` inches right of the axis), or the
    column's head in grey over it (bottom-aligned at `y`); in `color` where given."""
    ax.annotate(text, (1.0, y), xycoords=("axes fraction", "data"), xytext=(at * 72 - 2, 0),
                textcoords="offset points", ha="right", va="bottom" if head else "center",
                fontsize=style.SIZE["small"], color=color or (style.SECONDARY if head else style.INK),
                annotation_clip=False, linespacing=1.0, fontweight="bold" if bold else "normal")


def _value(ax, x: float, y: float, text: str, dx: float = 2.5, color: str = style.INK) -> None:
    """A bar's value, `dx` points right of (x, y) in the axis's data."""
    ax.annotate(text, (x, y), xytext=(dx, 0), textcoords="offset points", ha="left", va="center",
                fontsize=style.SIZE["small"], color=color, annotation_clip=False)


def _one(src: Sources, path: str, **where) -> dict[str, str]:
    """The one row of a stored table that holds `where`."""
    found = src.table(path, **where)
    if len(found) != 1:
        raise ValueError(f"{path}: {len(found)} rows hold {where}")
    return found[0]


def _rate(src: Sources, collection: str, route: str, fold: str, kind: str = "all",
          stratum: str = "all") -> dict[str, str]:
    """A route's row of the knowledge experiment's rates on one half."""
    return _one(src, RATES, collection=collection, route=route, fold=fold, stratum_kind=kind, stratum=stratum)


def _route_mark(ax, x: float, y: float, kind: str | None, dated: bool, size: float = 3.3, **kw) -> None:
    """A route's mark at (x, y); for a route without a kind, a short upright tick in the muted grey."""
    if kind is None:
        ax.plot([x], [y], marker="|", markersize=size + 2.4, markeredgewidth=0.9, linestyle="none", zorder=6,
                color=style.SECONDARY, clip_on=False, **kw)
        return
    D.mark(ax, x, y, kind, dated, size, **kw)


def _key(fig, ax, x: float, y: float, routes, right: float, pitch: float) -> float:
    """A key of route marks on a blank axis in inches, from (x, y), wrapped before `right`: each route its mark and
    its words, bold for IDTrack. Returns the height of its last line."""
    at = x
    for _, words, kind, dated, bold in routes:
        wide = D.measure(fig, words, "small", bold)
        if at > x and at + 0.09 + wide > right:
            at, y = x, y - pitch
        _route_mark(ax, at + 0.03, y, kind, dated, 3.0)
        ax.text(at + 0.09, y, words, fontsize=style.SIZE["small"], ha="left", va="center", color=style.INK,
                fontweight="bold" if bold else "normal")
        at += 0.09 + wide + 0.12
    return y


def _axis(ax, limits, ticks, words=None, xlabel: str | None = None) -> None:
    """An x axis of shares from zero, with its ticks as percentages (or as `words`) and no y axis."""
    ax.set_xlim(*limits)
    ax.set_xticks(list(ticks))
    ax.set_xticklabels(list(words) if words is not None else [D.percent(t) for t in ticks])
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    style.quiet(ax)
    if xlabel:
        ax.set_xlabel(xlabel, labelpad=1.5)


def _bar(ax, y: float, value: float, kind: str | None, harm: float | None = None, low: float | None = None,
         high: float | None = None, track: float | None = None, tall: float = 0.44) -> None:
    """A bar from zero on its pale track at row `y` (data units), in its route's grey: what a route does not match
    rests on nothing; under it, a thin orange bar of its answers on another gene, on the same scale."""
    down = 1.0 if ax.yaxis_inverted() else -1.0  # the direction of "under" in the axis's data
    mid = y - down * tall * 0.12
    bottom = mid - tall / 2
    if track is not None:
        ax.add_patch(Rectangle((0, bottom), track, tall, facecolor=style.LANE, edgecolor="none", zorder=1))
    ax.add_patch(Rectangle((0, bottom), value, tall, facecolor=_grey(kind), edgecolor="none", zorder=2))
    if low is not None and high is not None:
        ax.plot([low, high], [mid, mid], color=style.INK, linewidth=style.LINE, zorder=4, solid_capstyle="butt")
        for end in (low, high):
            ax.plot([end, end], [mid - tall * 0.2, mid + tall * 0.2], color=style.INK, linewidth=style.LINE,
                    zorder=4, solid_capstyle="butt")
    if harm:
        edge = mid + down * (tall / 2 + tall * 0.08)
        ax.add_patch(Rectangle((0, min(edge, edge + down * tall * 0.3)), harm, tall * 0.3, facecolor=style.HARM,
                               edgecolor="none", zorder=2))


def _labels(fig, ax, ys, routes, *, subs=None) -> None:
    """Row labels left of an axis: each route's words, right-aligned, its mark before the axis (none for a route
    without a kind: its words keep their place); a grey line under a label where `subs` gives one."""
    t = ax.get_yaxis_transform()
    for k, (y, (_, words, kind, dated, bold)) in enumerate(zip(ys, routes)):
        if kind:
            mark_t = offset_copy(t, fig=fig, x=-5.5, y=0, units="points")
            ax.plot([0], [y], marker=style.MARKS[kind], markersize=3.2, linestyle="none", transform=mark_t,
                    clip_on=False, zorder=6, markerfacecolor=style.PAPER if dated is False else _grey(kind),
                    markeredgecolor=_grey(kind), markeredgewidth=0.7 if dated is False else 0.0)
        sub = subs[k] if subs else None
        ax.annotate(words, (0, y), xycoords=t, xytext=(-11, 3.6 if sub else 0), textcoords="offset points",
                    ha="right", va="center", fontsize=style.SIZE["small"], color=style.INK,
                    fontweight="bold" if bold else "normal", annotation_clip=False)
        if sub:
            ax.annotate(sub, (0, y), xycoords=t, xytext=(-11, -4.0), textcoords="offset points", ha="right",
                        va="center", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)


# ---- a: published lists by the year they were written -----------------------------------------------------------

OLD = 2019
"""Panel a's title speaks of the lists written before this year (the lists that were years old when matched)."""
FEWEST = 30
"""The fewest judged units of the held-out half under which a share is not drawn (docs/fold.md, "Which half each
stated number reads", point 6): a list with fewer is left out of panel a."""


def lists(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Panel a: each published list a row, oldest first, the routes as marks at the share of its entries each does
    not match to their gene (the held-out half); under a row in orange, and in the column beside it, IDTrack's
    answers on another gene."""
    routes = (EXACT, COMMITTEE, CAREFUL, CALL)
    try:
        table = {c: {r[0]: _rate(src, c, r[0], HELD_OUT, "common") for r in routes} for c, _, _ in LISTS}
    except sources.Awaited:
        table = None
    shown = LISTS if table is None else tuple(
        x for x in LISTS if all(int(row["judged_units"]) >= FEWEST for row in table[x[0]].values()))
    # the title's words hold where, in every list shown written before OLD, IDTrack leaves at most half of what
    # exact matching leaves unmatched
    old = [c for c, _, year in shown if year.isdigit() and int(year) < OLD]
    most = table is not None and old and all(
        1 - float(table[c][CALL[0]]["right_share"]) <= 0.5 * (1 - float(table[c][EXACT[0]]["right_share"]))
        for c in old)
    title = ("of lists written years ago, IDTrack matches most of what exact matching misses" if most else
             "published lists, by the year they were written")
    y = _title(fig, "a", title, left, right, top)
    lead = style.LEAD["small"]
    key_h = 3 * lead + 0.02
    key_ax = blank(fig, left, y - key_h, right - left, key_h, xlim=(0, right - left), ylim=(0, key_h))
    _key(fig, key_ax, INDENT, 2.5 * lead + 0.005, routes, right - left - 0.02, lead)
    key_ax.add_patch(Rectangle((INDENT, 0.5 * lead - 0.012), 0.1, 0.024, facecolor=style.HARM, edgecolor="none"))
    key_ax.text(INDENT + 0.14, 0.5 * lead, "IDTrack on another gene", fontsize=style.SIZE["small"], ha="left",
                va="center", color=style.INK)
    label_w, column = 1.2, 0.34
    plot_top, plot_bottom = y - key_h - 0.16, bottom + 0.3
    ax = place(fig, left + label_w, plot_bottom, right - left - label_w - column, plot_top - plot_bottom)
    most_missed = 0.2 if table is None else max(
        1.0 - float(row["right_share"]) for c, _, _ in shown for row in table[c].values())
    limit = (int(most_missed / 0.05) + 1) * 0.05 + 0.01  # room past the last mark
    _axis(ax, (0, limit), tuple(t / 10 for t in range(int(limit * 10) + 1)),
          xlabel="entries not matched to their gene")
    ax.set_ylim(len(shown) - 0.5, -0.6)
    if table is None:
        D.awaiting(ax, "the experiment’s rates")
        return
    t = ax.get_yaxis_transform()
    for k, (collection, words, year) in enumerate(shown):
        rows = table[collection]
        values = {r: 1.0 - float(rows[r]["right_share"]) for r in rows}
        ax.plot([0, max(values.values())], [k, k], color=style.HAIRLINE, linewidth=style.LINE, zorder=1)
        harm = float(rows[CALL[0]]["wrong_share"])
        if harm:
            ax.add_patch(Rectangle((0, k + 0.2), harm, 0.14, facecolor=style.HARM, edgecolor="none", zorder=2))
        _column(ax, k, _share(harm), at=column)
        for route, _, kind, dated, _ in routes:
            _route_mark(ax, values[route], k, kind, dated, 3.6 if kind == "usual" else 3.3)
        ax.annotate(words, (0, k), xycoords=t, xytext=(-5, 0), textcoords="offset points", ha="right",
                    va="center", fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)
        ax.annotate(year, (0, k), xycoords=t, xytext=(-label_w * 72 + 2, 0), textcoords="offset points",
                    ha="left", va="center", fontsize=style.SIZE["small"], color=style.SECONDARY,
                    annotation_clip=False)
    _column(ax, -0.62, "another gene", head=True, at=column)


# ---- b: marker entries by the year of the paper each cites ------------------------------------------------------

BANDS = (("until_2010", "until 2010"), ("2011_2015", "2011–2015"), ("since_2016", "since 2016"))


def markers(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Panel b: the entries of a marker collection not matched to their gene, by the year of the paper each entry
    cites and by route, each share in a column beside its bar. The title states the shares of the bars it names:
    exact matching's in the oldest and in the newest band, from the rows the bars draw (the held-out half). The note
    names the orange bars, and each of them that is wider than a sliver (`SEEN`) with its share."""
    routes = (EXACT, UPDATER_SHORT, COMMITTEE, CAREFUL, CALL, CALL_DATED)
    try:
        table = {s: [_rate(src, "cellmarker2", r[0], HELD_OUT, "year", s) for r in routes] for s, _ in BANDS}
        old, recent = (_share(1.0 - float(table[band][0]["right_share"])) for band in (BANDS[0][0], BANDS[-1][0]))
        title = f"exact matching misses {old} of marker entries of papers until 2010 and {recent} of those since 2016"
        wide = [f"{_share(float(row['wrong_share']))} for {route[1]}, {words}" for s, words in BANDS
                for row, route in zip(table[s], routes) if float(row["wrong_share"]) >= SEEN]
        note = "CellMarker 2.0; orange: another gene" + (f" ({'; '.join(wide)})" if wide else "")
    except sources.Awaited:
        table, note = None, "CellMarker 2.0; orange: another gene"
        title = "exact matching misses more marker entries of older papers"
    y = _title(fig, "b", title, left, right, top)
    y = D.note(fig, D.wrap(fig, note, right - left - INDENT, "small", vector=True), left + INDENT, y - 0.012, "small")
    label_w, value_w, gap = 1.28, 0.27, 0.06
    width = (right - left - label_w - 3 * value_w - 2 * gap) / 3
    most = 0.7 if table is None else max(1.0 - float(row["right_lo"]) for rows_ in table.values() for row in rows_)
    limit = (int(most * 10) + 1) / 10  # the tracks' end: the tenth past the longest whisker
    plot_top, plot_bottom = y - 0.17, bottom + 0.3
    ys = list(range(len(routes)))
    for b, (stratum, words) in enumerate(BANDS):
        x0 = left + label_w + b * (width + value_w + gap)
        ax = place(fig, x0, plot_bottom, width, plot_top - plot_bottom)
        _axis(ax, (0, limit), (0, limit), words=("0", D.percent(limit)))
        ax.set_ylim(len(routes) - 0.45, -0.6)
        ax.text(0.0, -0.62, words, fontsize=style.SIZE["small"], color=style.SECONDARY, ha="left", va="bottom")
        if table is None:
            D.awaiting(ax, "the experiment’s rates")
            continue
        for k, (row, route) in enumerate(zip(table[stratum], routes)):
            miss, harm = 1.0 - float(row["right_share"]), float(row["wrong_share"])
            _bar(ax, k, miss, route[2], harm=harm, track=limit, low=1.0 - float(row["right_hi"]),
                 high=1.0 - float(row["right_lo"]))
            _column(ax, k, _share(miss), at=value_w, bold=route[4] and route is CALL)
        if b == 0:
            _labels(fig, ax, ys, routes)
        if b == 1:
            ax.set_xlabel("entries not matched to their gene", labelpad=1.5)


# ---- c: entries answered with another gene, list by list ---------------------------------------------------------

REWRITTEN = (("census_hgnc", "approved\nsymbols"), ("msigdb_2026.2.Hs", "MSigDB\n2026.2"),
             ("panglaodb", "PanglaoDB\n2020"), ("cellmarker2", "CellMarker\n2.0"), ("msigdb_6.0", "MSigDB\n6.0"))
CENSUS = "census_hgnc"
"""The approved symbols: their column counts every route on the symbols that every route decides (the stratum
`common` of the experiment's rates), so that the walk, which decides fewer, and IDTrack stand on the same symbols."""
CENSUS_AFTER = {"seurat_today": "after.knowledge.approved_another_gene.updater",
                "hgnchelper": "after.knowledge.approved_another_gene.hgnchelper",
                "idtrack_none": "after.knowledge.approved_another_gene.idtrack"}
"""The rows of the table of analyses made after the opening that count the same symbols, printed at their bars."""
SECOND_RECORD = {"idtrack_none": "after.knowledge.approved_another_gene.idtrack.same_name"}
"""The rows of the table of analyses made after the opening that count, of a route's approved symbols answered with
another gene, those whose answer carries the symbol asked on a second gene record (the committee's gene and the
answer are two gene records of the target release, and both carry the symbol as their name). The rule is one for
every route: such an answer is drawn pale (`second_record`). The experiment's lines hold such answers for IDTrack
alone: every other route's answers with another gene carry another symbol, so its bar is solid whole."""
REST = {"idtrack_none": "after.knowledge.approved_another_gene.idtrack.rest.others"}
"""A row of the table of analyses made after the opening whose n is the rest of a route's approved symbols answered
with another gene: those whose answer does not carry the symbol asked (the solid part of its bar)."""
SAME_SYMBOL = "the symbol asked, on a second gene record"
"""The words of the pale part of a bar of answers with another gene."""
SETS_AFTER = {"hgnchelper": ("after.knowledge.genesets.hgnchelper.not_whole",
                             "after.knowledge.genesets.hgnchelper.another_gene")}
"""The rows of the table of analyses made after the opening that hold a route's gene sets: the share not matched
whole and the sets that gain another gene, printed at its bars in place of the experiment's own numbers."""
ELSEWHERE = "IDTrack on these lists: a and b (held-out half)"
"""What stands in IDTrack's row under the published lists of panel c, which counts both halves: its answers on those
lists are stated on the held-out half, where panels a and b draw them."""


def approved_rows(src: Sources, routes) -> list[dict[str, str]]:
    """Each route's row of the approved symbols that every route decides (`CENSUS`), both halves."""
    return [_rate(src, CENSUS, r[0], BOTH, "common", "all") for r in routes]


def approved_count(src: Sources, route: str, row: Mapping[str, str]) -> str:
    """The approved symbols `route` answers with another gene, as printed: the row of the table of analyses made
    after the opening where one counts them (`CENSUS_AFTER`; it must count what `row` of the experiment's rates
    does); else the rates' own count."""
    if route not in CENSUS_AFTER:
        return D.count(int(row["harm"]))
    after = src.after(CENSUS_AFTER[route])
    if (int(after.k), int(after.n)) != (int(row["harm"]), int(row["n"])):
        raise ValueError(f"{route}: {row['harm']} of {row['n']} drawn, the after-opening row {after.k} of {after.n}")
    return src.words(f"{{aftk:{CENSUS_AFTER[route]}}}")


def approved_second_record(src: Sources, route: str, row: Mapping[str, str]) -> int:
    """Of the approved symbols `route` answers with another gene (`row` of the experiment's rates), those whose
    answer carries the symbol asked on a second gene record (`SECOND_RECORD`; none where no row counts any). Where
    the table also holds the rest (`REST`), the two must add up to the bar."""
    if route not in SECOND_RECORD:
        return 0
    after = src.after(SECOND_RECORD[route])
    if int(after.n) != int(row["harm"]):
        raise ValueError(f"{route}: {SECOND_RECORD[route]} counts among {after.n} answers, the bar draws "
                         f"{row['harm']}")
    if route in REST and int(src.after(REST[route]).n) + int(after.k) != int(row["harm"]):
        raise ValueError(f"{route}: {REST[route]} and {SECOND_RECORD[route]} do not add up to {row['harm']}")
    return int(after.k)


def second_record(ax, x0: float, x1: float, bottom: float, height: float):
    """The pale part of a bar of answers with another gene, from `x0` to `x1` in the axis's data: the answers that
    carry the symbol asked on a second gene record, in the tint of another gene within its hue's outline."""
    return D.tinted(ax, x0, bottom, x1 - x0, height, "another", SAME_SYMBOL, z=2, edge=style.HARM)


def _gene_card(ax, x: float, y: float, width: float, height: float, symbol: str, band: str,
               meaning: str | None) -> None:
    """A gene as a small card centred at height `y`: its symbol in bold and its chromosome band in grey, on the
    ground of what happened to it (another gene's: the tint of another gene) or on white."""
    if meaning:
        D.tinted(ax, x, y - height / 2, width, height, meaning, "another gene", rounding=0.03, z=1)
    else:
        ax.add_patch(FancyBboxPatch((x, y - height / 2), width, height, boxstyle=BoxStyle(
            "Round", pad=0.0, rounding_size=0.03), facecolor=style.PAPER, edgecolor=style.MUTED,
            linewidth=style.LINE, zorder=1))
    ax.text(x + width / 2, y + 0.052, symbol, fontsize=style.SIZE["label"], fontweight="bold", ha="center",
            va="center", color=style.INK, zorder=3)
    ax.text(x + width / 2, y - 0.058, band, fontsize=style.SIZE["small"], ha="center", va="center",
            color=style.SECONDARY, zorder=3)


def _parse_gene(text: str) -> tuple[str, str]:
    """A gene as the knowledge experiment writes it, `SYMBOL (HGNC:n; band; chr...)`: its symbol and its band."""
    symbol, _, rest = text.partition(" (")
    parts = [p.strip() for p in rest.rstrip(")").split(";")]
    return symbol, (parts[1] if len(parts) > 1 else "")


def _case(fig, src: Sources, left: float, right: float, bottom: float, height: float) -> None:
    """One approved symbol the updater replaces, and the other gene whose symbol it writes, as two cards; beside
    them what the case is one of, over every approved symbol (stated keys)."""
    ax = blank(fig, left, bottom, right - left, height, xlim=(0, right - left), ylim=(0, height))
    try:
        case = _one(src, CHANGED, case="1", fold="open", updater=UPDATER[0])
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    (was, was_band), (now, now_band) = _parse_gene(case["its_gene"]), _parse_gene(case["returned"])
    cy, cw, ch = height / 2, 0.56, height - 0.02
    x1 = cw + 0.5
    _gene_card(ax, 0.0, cy, cw, ch, was, was_band, None)
    _gene_card(ax, x1, cy, cw, ch, now, now_band, "another")
    ax.add_patch(FancyArrowPatch((cw + 0.03, cy - 0.05), (x1 - 0.03, cy - 0.05), arrowstyle="-|>", mutation_scale=5,
                                 color=style.EVENT, linewidth=0.9, zorder=2, shrinkA=0, shrinkB=0))
    ax.text((cw + x1) / 2, cy - 0.02, "rewrites", fontsize=style.SIZE["small"], ha="center", va="bottom",
            color=style.INK)
    words = src.words(f"one of the {{knowledge.updater_swapped}} of all {{knowledge.approved_symbols}} approved "
                      f"symbols that the updater turns into another gene’s; {{knowledge.case_gene_sets}} gene sets "
                      f"include {was}", bare=f"an approved symbol that the updater turns into another gene’s")
    ax.text(x1 + cw + 0.1, cy, D.wrap(fig, words, right - left - x1 - cw - 0.12, "small", vector=True),
            fontsize=style.SIZE["small"], ha="left", va="center", color=style.SECONDARY, linespacing=1.1)


def rewritten(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Panel c: the entries each route answers with another gene, a bar of their share of the list and their count
    after it, list by list (both halves): the approved symbols every route decides, with IDTrack's row (its answers
    that carry the symbol asked on a second gene record the pale part of its bar, counted beside the rest), and four
    published lists, set apart, under which IDTrack's row says where its answers on them are drawn. Over the rows,
    one approved symbol the updater rewrites as another gene's (`_case`)."""
    routes = (UPDATER, UPDATER_2019, SECOND, THIRD, COMMITTEE, CAREFUL, CALL)
    try:
        rows = {(c, r[0]): _rate(src, c, r[0], BOTH) for c, _ in REWRITTEN if c != CENSUS for r in routes if r != CALL}
        rows.update({(CENSUS, r[0]): row for r, row in zip(routes, approved_rows(src, routes))})
    except sources.Awaited:
        rows = None
    counted, helper, call, pale = (CENSUS_AFTER[UPDATER[0]], CENSUS_AFTER[THIRD[0]], CENSUS_AFTER[CALL[0]],
                                   SECOND_RECORD[CALL[0]])
    title = ("of the {aftn:" + counted + "} approved symbols that every route decides, Seurat’s UpdateSymbolList "
             "turns {aftk:" + counted + "}† into another gene’s symbol and HGNChelper {aftk:" + helper + "}; IDTrack, "
             "given no release, returns another gene id for {aftk:" + call + "}, {aftk:" + pale + "} of them under "
             "the symbol asked")
    y = _title(fig, "c", src.words(title, bare="symbol updaters turn approved symbols into other genes’ symbols"),
               left, right, top)
    case_h = 0.27
    _case(fig, src, left + INDENT, right, y - 0.03 - case_h, case_h)
    label_w, apart, gap = 1.42, 0.2, 0.1
    width = (right - left - label_w - apart - (len(REWRITTEN) - 2) * gap) / len(REWRITTEN)
    plot_top, plot_bottom = y - 0.03 - case_h - 0.3, bottom + 0.3
    ys = list(range(len(routes)))
    limit = 0.06
    axes = []
    for b, (collection, words) in enumerate(REWRITTEN):
        x0 = left + label_w + b * width + (apart + (b - 1) * gap if b else 0.0)
        ax = place(fig, x0, plot_bottom, width, plot_top - plot_bottom)
        axes.append(ax)
        _axis(ax, (0, limit), (0, 0.04), words=("0", "4%"))
        ax.set_ylim(len(routes) - 0.5, -0.6)
        ax.text(0.0, -0.62, words, fontsize=style.SIZE["small"], color=style.SECONDARY, ha="left", va="bottom",
                linespacing=1.0)
        if rows is None:
            D.awaiting(ax, "the experiment’s rates")
            continue
        for k, route in enumerate(routes):
            if (collection, route[0]) not in rows:  # IDTrack is counted on the approved symbols alone
                continue
            row = rows[(collection, route[0])]
            harm = float(row["harm_share"])
            ax.add_patch(Rectangle((0, k - 0.22), limit, 0.44, facecolor=style.LANE, edgecolor="none", zorder=1))
            second = approved_second_record(src, route[0], row) if collection == CENSUS else 0
            pale_share = second / int(row["n"])
            ax.add_patch(Rectangle((0, k - 0.22), harm - pale_share, 0.44, facecolor=style.HARM, edgecolor="none",
                                   zorder=2))
            if pale_share:
                second_record(ax, harm - pale_share, harm, k - 0.22, 0.44)
            hi = 0.0
            if row["harm_boot_lo"] and harm:
                lo, hi = float(row["harm_boot_lo"]), float(row["harm_boot_hi"])
                ax.plot([lo, hi], [k, k], color=style.INK, linewidth=style.LINE, zorder=4, solid_capstyle="butt")
            shown = approved_count(src, route[0], row) if collection == CENSUS else D.count(int(row["harm"]))
            if second:  # the solid part and the pale part, each counted
                shown = src.words("{aftn:" + REST[route[0]] + "} + {aftk:" + SECOND_RECORD[route[0]] + "}")
            _value(ax, max(harm, hi), k, shown)
        if b == 0:
            _labels(fig, ax, ys, routes)
    if rows is None:
        return
    # IDTrack's row under the published lists, which this panel counts on both halves: where its answers are drawn
    k = routes.index(CALL)
    over = blank(fig, left + label_w + width + apart, plot_bottom, right - left - label_w - width - apart,
                 plot_top - plot_bottom, ylim=axes[1].get_ylim())
    over.text(0.0, k, ELSEWHERE, fontsize=style.SIZE["small"], ha="left", va="center", color=style.SECONDARY)
    # the pale part of IDTrack's bar, named under the approved symbols; the axes' one label under the lists
    D.axis_title(fig, right, plot_bottom - 0.17, "answered with another gene: share of the list’s entries (bar), "
                 "entries (number)", ha="right", transform=fig.dpi_scale_trans)
    kax = blank(fig, left, bottom, label_w + width, 0.14, xlim=(0, label_w + width), ylim=(0, 0.14))
    second_record(kax, INDENT, INDENT + 0.12, 0.04, 0.06)
    kax.text(INDENT + 0.16, 0.07, "pale: the symbol asked,\non a second gene record", fontsize=style.SIZE["small"],
             ha="left", va="center", color=style.SECONDARY, linespacing=1.0)


# ---- d: gene sets matched whole ---------------------------------------------------------------------------------

SETS = (EXACT, UPDATER_SHORT, UPDATER_2019, SECOND, THIRD, CAREFUL, CALL)
"""The routes of panel d, in its order."""


def sets_rows(src: Sources, routes=SETS) -> list[dict[str, str]]:
    """Each route's row of the gene sets' scores on the held-out members."""
    return [_one(src, GENESETS, route=r[0], members_half="sealed") for r in routes]


def genesets(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Panel d: the gene sets of a collection of 2017 that each route does not match whole, as rows: a bar of the
    share of sets, its value in a column beside it; under the bar in orange the sets that gain another gene, their
    count in a second column. A route whose numbers are rows of the table of analyses made after the opening
    (`SETS_AFTER`) carries a dagger at its label."""
    try:
        rows = sets_rows(src)
    except sources.Awaited:
        rows = None
    # the title's words hold where exact matching matches fewer sets whole than IDTrack, and the widely used
    # updater leaves more sets with another gene than exact matching does
    holds = rows is not None and float(rows[0]["kept_share"]) < float(rows[-1]["kept_share"]) and \
        int(rows[1]["with_wrong_gene"]) > int(rows[0]["with_wrong_gene"])
    title = ("gene sets unchanged since 2017 lose members to exact matching and gain other genes from Seurat’s "
             "updater" if holds else "gene sets of 2017, matched in 2026")
    y = _title(fig, "d", title, left, right, top)
    routes = tuple((r[0], r[1] + ("†" if r[0] in SETS_AFTER else ""), *r[2:]) for r in SETS)
    label_w, share_w, sets_w = 1.42, 0.3, 0.42
    ax = place(fig, left + label_w, bottom + 0.3, right - left - label_w - share_w - sets_w, y - 0.27 - bottom - 0.3)
    _axis(ax, (0, 1.0), (0, 1.0), words=("0", "100%"))
    ax.set_ylim(len(routes) - 0.5, -0.6)
    if rows is None:
        D.awaiting(ax, "the gene sets’ scores")
        return
    for k, (row, route) in enumerate(zip(rows, routes)):
        sets = float(row["sets"])
        miss = 1.0 - float(row["kept_share"])
        share, gain = _share(miss), D.count(int(row["with_wrong_gene"]))
        if route[0] in SETS_AFTER:  # through the rows of the table of analyses, which must hold what is drawn
            not_whole, another = (src.after(name) for name in SETS_AFTER[route[0]])
            if (int(not_whole.k), int(not_whole.n), int(another.k), int(another.n)) != (
                    int(row["sets"]) - int(row["kept"]), int(row["sets"]), int(row["with_wrong_gene"]),
                    int(row["sets"])):
                raise ValueError(f"{route[0]}: the gene sets drawn are not those the table of analyses states")
            share = _share(float(not_whole.value))
            gain = src.words("{aftk:" + SETS_AFTER[route[0]][1] + "}")
        _bar(ax, k, miss, route[2], harm=float(row["with_wrong_gene"]) / sets, track=1.0)
        _column(ax, k, share, at=share_w, bold=route[4])
        _column(ax, k, gain, at=share_w + sets_w, bold=route[4])
    _column(ax, -0.62, "sets with\nanother gene", head=True, at=share_w + sets_w)
    kept = {int(r["sets"]) for r in rows}  # the sets every route's share is of
    ax.set_xlabel(f"of {D.count(kept.pop())} sets, not matched whole" if len(kept) == 1 else "sets not matched whole",
                  labelpad=1.5)
    _labels(fig, ax, list(range(len(routes))), routes)


# ---- e: a subtype signature's calls ------------------------------------------------------------------------------

COHORTS = (("nkis", "NKI"), ("vdxs", "VDX"))
UNSCORED = "IDTrack is not scored here: too few of the signature’s symbols are held out"
"""Why panel e has no row of IDTrack: the panel takes both halves, IDTrack's answers are stated on the held-out half
alone, and fewer than the least number of held-out symbols a share is stated on are of this signature."""


def signature(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Panel e: the tumors of two cohorts that a subtype classifier, held fixed, reassigns when the join of its
    symbols changes, by route (both halves), each share in a column beside its bar; under a route's words the
    symbols it does not join; under the rows, why IDTrack has none (`UNSCORED`)."""
    routes = (EXACT, UPDATER_SHORT, UPDATER_2019, CAREFUL)
    try:
        rows = {c: [_one(src, PAM50, cohort=c, route=r[0], fold=BOTH) for r in routes] for c, _ in COHORTS}
    except sources.Awaited:
        rows = None
    # the title's words hold where a route that loses a symbol of the signature reassigns tumors in a cohort
    holds = rows is not None and any(
        rows[c][k]["lost"] and float(rows[c][k]["reassigned_share"]) > 0 for c, _ in COHORTS
        for k in range(len(routes)))
    title = ("a subtype signature reassigns tumors when one of its symbols is lost or rewritten" if holds else
             "a subtype signature’s calls, by the join of its symbols")
    y = _title(fig, "e", title, left, right, top)
    note = D.wrap(fig, UNSCORED, right - left - INDENT, "small", vector=True)
    note_h = style.LEAD["small"] * (note.count("\n") + 1)
    label_w, tag_w, value_w = 1.3, 0.3, 0.3
    plot_top, plot_bottom = y - 0.08, bottom + note_h + 0.34
    ax = place(fig, left + label_w + tag_w, plot_bottom, right - left - label_w - tag_w - value_w,
               plot_top - plot_bottom)
    _axis(ax, (0, 0.2), (0, 0.1, 0.2), words=("0", "10%", "20%"), xlabel="tumors reassigned")
    ax.set_ylim(len(routes) - 0.45, -0.55)
    if rows is None:
        D.awaiting(ax, "the signature’s calls")
        return
    t = ax.get_yaxis_transform()
    for k, route in enumerate(routes):
        # the symbols of the signature the route does not join, in either cohort, under its words
        lost = []
        for c, _ in COHORTS:
            lost += [s_ for s_ in rows[c][k]["lost"].split("|") if s_ and s_ not in lost]
        for words, dy, color in ((route[1], -0.21, style.INK), (f"{', '.join(lost)} not joined" if lost else "",
                                                                0.21, style.SECONDARY)):
            ax.annotate(words, (0, k + dy), xycoords=t, xytext=(-tag_w * 72 - 11, 0), textcoords="offset points",
                        ha="right", va="center", fontsize=style.SIZE["small"], color=color, annotation_clip=False)
        ax.plot([0], [k - 0.21], marker=style.MARKS[route[2]], markersize=3.2, linestyle="none", clip_on=False,
                transform=offset_copy(t, fig=fig, x=-tag_w * 72 - 5.5, y=0, units="points"), zorder=6,
                markerfacecolor=style.PAPER if route[3] is False else _grey(route[2]),
                markeredgecolor=_grey(route[2]), markeredgewidth=0.7 if route[3] is False else 0.0)
        for (cohort, tag), dy in zip(COHORTS, (-0.21, 0.21)):  # a cohort a bar, named before it
            row = rows[cohort][k]
            share = float(row["reassigned_share"])
            ax.annotate(tag, (0, k + dy), xycoords=t, xytext=(-3, 0), textcoords="offset points", ha="right",
                        va="center", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
            _bar(ax, k + dy + 0.03, share, route[2], low=float(row["lo"]), high=float(row["hi"]), track=0.2,
                 tall=0.26)
            _column(ax, k + dy, _share(share), at=value_w)
    D.note(fig, note, left + INDENT, bottom + note_h + 0.01, "small")


@style.printed
def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner), set in the sizes of print;
    the key of the routes' marks across its foot."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    left, right = 0.045, style.WIDTH - 0.05
    foot = _foot(fig, 0.02, left + 0.03) + 0.04
    lists(fig, src, top=HEIGHT - 0.04, bottom=4.76, left=left, right=2.2)
    markers(fig, src, top=HEIGHT - 0.04, bottom=4.76, left=2.3, right=right)
    rewritten(fig, src, top=4.66, bottom=2.3, left=left, right=right)
    genesets(fig, src, top=2.2, bottom=foot, left=left, right=2.62)
    signature(fig, src, top=2.2, bottom=foot, left=2.72, right=right)
    return fig


def _foot(fig, bottom: float, left: float) -> float:
    """The key of the sheet's marks across its foot at `bottom` (inches), on one line: the usual route's open
    diamond, the careful route's filled square, IDTrack's circle, open where it is given no release and filled where
    it is given the release at the entry's date, and the orange of an answer on another gene. Returns the height of
    its top."""
    items = (("usual", False, "the usual route"), ("careful", True, "the careful route"),
             ("idtrack", False, "IDTrack, given no release"), ("idtrack", True, "IDTrack, at the entry’s date"),
             (None, None, "another gene"))
    h = style.LEAD["small"] + 0.02
    ax = blank(fig, 0.0, bottom, style.WIDTH, h, xlim=(0, style.WIDTH), ylim=(0, h))
    x, y = left, h / 2
    for kind, dated, words in items:
        if kind is None:
            ax.add_patch(Rectangle((x - 0.03, y - 0.012), 0.1, 0.024, facecolor=style.HARM, edgecolor="none"))
            x += 0.04
        else:
            D.mark(ax, x, y, kind, dated, 3.6)
        t = ax.text(x + 0.075, y, words, fontsize=style.SIZE["small"], ha="left", va="center", color=style.INK)
        x += 0.075 + D.text_width(t) + 0.12
    if x - 0.12 > style.WIDTH - style.MARGIN:
        raise ValueError("the key of the marks does not fit the sheet's width in one line")
    return bottom + h
