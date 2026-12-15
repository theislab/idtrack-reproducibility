"""Supplementary Figure 7 of the paper: gene lists read years after they were written.

The figure takes apart what Figure 3e summarizes, on the published lists of the experiment `knowledge`
(docs/experiments/knowledge.md):

- a, published lists by the year they were written: the entries each route does not read right (`lists`);
- b, marker entries by the year of the paper each cites (`markers`);
- c, entries that each symbol updater, the committee's file and the careful route turn into another gene's, list by
  list, the approved symbols counted on those every route decides, with IDTrack's count beside them; the title
  counts on those symbols too, and the note gives the stated count over every approved symbol; of a bar of the
  approved symbols, the answers that carry the symbol asked on a second gene record are its pale part, named in the
  note (`rewritten`; Fig. 3 reads three of the approved symbols' rows through `approved_rows`, `approved_count`,
  `approved_second_record` and `second_record`);
- d, gene sets whose genes did not change since 2017, read back whole (`genesets`; its rows are drawn by
  `sets_read_back`, which Fig. 3 calls for four of the routes);
- e, a subtype signature's calls on two cohorts when the join of its symbols changes (`signature`).

Every truth is one IDTrack did not write: the committee's identifier for an approved symbol, the identifier written
beside each symbol for the other lists. The halves follow the paper's rule (docs/fold.md, "Which half each stated
number reads"): a panel that sets a route beside IDTrack reads every route on the held-out half (panels a, b and
d); a panel without an answer of IDTrack reads both halves (panels c and e, the usual routes alone), save the one
answer of IDTrack panel c draws, the approved symbols it answers with another gene, a row of the table of analyses
made after the opening on both halves (marked †).

Every bar carries its value, read from the experiment's published tables: a share of entries, sets or tumors as a
whole percentage ("<1%" for a share under half a percent), a count of entries in panel c, a count of sets in panel d.
Where a row of the table of analyses made after the opening holds a number (`CENSUS_AFTER`, `SECOND_RECORD`,
`SETS_AFTER`), the panel prints the row's, marked †, and checks that the row counts what the bar draws.
"""
from __future__ import annotations

from collections.abc import Mapping
from pathlib import Path

from matplotlib.patches import Rectangle
from matplotlib.transforms import offset_copy

from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources

__all__ = ["CALL", "CENSUS_AFTER", "COLUMN", "EXACT", "HEADLINE", "HEIGHT", "LISTS", "PANELS", "SAME_SYMBOL",
           "SECOND_RECORD", "SETS_AFTER", "THIRD", "UPDATER", "approved_count", "approved_rows",
           "approved_second_record", "draw", "genesets", "lists", "markers", "rewritten", "second_record",
           "sets_read_back", "sets_rows", "signature"]

HEIGHT = 6.15
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 5
"""The number of lettered panels (a to e)."""
HEADLINE = ("Gene lists read years after they were written: what exact matching misses, what symbol updaters "
            "rewrite, and what IDTrack reads back.")

RATES = "results/experiments/sealed/knowledge/scores/{label}/rates_sealed.tsv"
GENESETS = "results/experiments/sealed/knowledge/scores/{label}/genesets_sealed.tsv"
PAM50 = "results/experiments/sealed/knowledge/scores/{label}/pam50_summary_sealed.tsv"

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
# IDTrack a circle, any other route an inverted triangle; filled where the route reads the list at its date (IDTrack
# without a release open, from the release at the entry's date filled). A triangle is open only for a join by gene id,
# so HGNC's file, another route named in the panel, takes the filled one.
EXACT = ("exact", "exact matching", "usual", False, False)
UPDATER = ("seurat_today", "Seurat’s UpdateSymbolList", "usual", False, False)
UPDATER_2019 = ("seurat_2019", "the same, its rule of 2019", "usual", False, False)
SECOND = ("limma_table", "limma’s aliases", "usual", False, False)
THIRD = ("hgnchelper", "HGNChelper", "usual", False, False)
COMMITTEE = ("committee", "HGNC’s file", "other", True, False)
CAREFUL = ("release_aware", "the table of its date, walked", "careful", True, False)
CALL = ("idtrack_none", "IDTrack", "idtrack", False, True)
CALL_DATED = ("idtrack_date", "IDTrack at its date", "idtrack", True, True)

HELD_OUT, BOTH = "sealed", "both"
"""The halves: a panel with IDTrack reads every route on the held-out half, a panel without it both halves."""


def _share(v: float) -> str:
    """A bar's share as printed: a whole percentage, "<1%" under half a percent, "0" at none."""
    return "0" if v == 0 else "<1%" if v < 0.005 else D.percent(v)


COLUMN = 0.36
"""The room (in) of a column of values right of a panel's axis (the orange bars' values of panels a and d)."""
SEEN = 0.02
"""The least share of answers on another gene whose thin orange bar panel b gives its value: a thinner bar is a
sliver of under a hundredth of an inch on b's narrow tracks."""


def _column(ax, y: float, text: str, head: bool = False, color: str | None = None) -> None:
    """A value in the column right of the axis at row `y` (right-aligned at the column's edge), or the column's head
    in grey over it (bottom-aligned at `y`); in `color` where given."""
    ax.annotate(text, (1.0, y), xycoords=("axes fraction", "data"), xytext=(COLUMN * 72 - 4, 0),
                textcoords="offset points", ha="right", va="bottom" if head else "center",
                fontsize=style.SIZE["small"], color=color or (style.SECONDARY if head else style.INK),
                annotation_clip=False, linespacing=1.0)


def _value(ax, x: float, y: float, text: str, dx: float = 2.5, color: str = style.INK) -> None:
    """A bar's value, `dx` points right of (x, y) in the axis's data, in the smallest type."""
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


def _width(fig, text) -> float:
    """The width of a drawn text in inches."""
    return text.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi


def _route_mark(ax, x: float, y: float, kind: str, dated: bool, size: float = 3.3) -> None:
    """A route's mark at (x, y) of a blank axis in inches."""
    D.mark(ax, x, y, kind, dated, size)


def _key(fig, ax, x: float, y: float, routes, right: float, pitch: float = 0.105) -> float:
    """A key of route marks on a blank axis in inches, from (x, y), wrapped before `right`: each route its mark and
    its words, bold for IDTrack. Returns the height of its last line."""
    at = x
    for _, words, kind, dated, bold in routes:
        probe = ax.text(0, -10, words, fontsize=style.SIZE["small"], fontweight="bold" if bold else "normal")
        wide = _width(fig, probe)
        probe.remove()
        if at > x and at + 0.08 + wide > right:
            at, y = x, y - pitch
        _route_mark(ax, at + 0.03, y, kind, dated, 3.0)
        ax.text(at + 0.085, y, words, fontsize=style.SIZE["small"], ha="left", va="center", color=style.INK,
                fontweight="bold" if bold else "normal")
        at += 0.085 + wide + 0.1
    return y


def _axis(ax, limits, ticks, xlabel: str | None = None, labels: bool = True) -> None:
    """An x axis of shares from zero, with its ticks as percentages and no y axis."""
    ax.set_xlim(*limits)
    ax.set_xticks(list(ticks))
    ax.set_xticklabels([D.percent(t) for t in ticks] if labels else [])
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    style.quiet(ax)
    if xlabel:
        ax.set_xlabel(xlabel, labelpad=1.5)


def _bar(ax, y: float, value: float, kind: str, harm: float | None = None, low: float | None = None,
         high: float | None = None, track: float | None = None, tall: float = 0.4, text: str | None = None,
         harm_text: str | None = None, column: float | None = None) -> None:
    """A bar from zero on its pale track at row `y` (data units), in its route's grey: what a route does not read
    right rests on nothing; under it, a thin orange bar of its answers on another gene, on the same scale. `text`
    is the bar's value, printed after the bar and its whisker (or at `column`, in the axis's data, where given),
    `harm_text` the orange bar's, under it."""
    down = 1.0 if ax.yaxis_inverted() else -1.0  # the direction of "under" in the axis's data
    mid = y - down * tall * 0.15
    bottom = mid - tall / 2
    if track is not None:
        ax.add_patch(Rectangle((0, bottom), track, tall, facecolor=style.LANE, edgecolor="none", zorder=1))
    ax.add_patch(Rectangle((0, bottom), value, tall, facecolor=style.ROUTE_GREY[kind], edgecolor="none", zorder=2))
    if low is not None and high is not None:
        ax.plot([low, high], [mid, mid], color=style.INK, linewidth=style.LINE, zorder=4, solid_capstyle="butt")
        for end in (low, high):
            ax.plot([end, end], [mid - tall * 0.2, mid + tall * 0.2], color=style.INK, linewidth=style.LINE,
                    zorder=4, solid_capstyle="butt")
    if harm:
        edge = mid + down * (tall / 2 + tall * 0.08)
        ax.add_patch(Rectangle((0, min(edge, edge + down * tall * 0.3)), harm, tall * 0.3, facecolor=style.HARM,
                               edgecolor="none", zorder=2))
    if text is not None:
        at = column if column is not None else max(value, high or 0.0)
        _value(ax, at, mid, text)
        if harm and harm_text is not None:
            # in the orange bar's hue and set under its share, so it reads as the orange bar's value
            _value(ax, at if column is not None else max(at, harm), mid + down * tall * 1.15, harm_text,
                   color=style.HARM)


def _labels(fig, ax, ys, routes, *, room: float, subs=None, heads=None) -> None:
    """Row labels left of an axis (`room` inches of it): each route's words, right-aligned, its mark before the
    axis; a grey line under a label where `subs` gives one; a grey head over a row where `heads` gives one."""
    t = ax.get_yaxis_transform()
    for k, (y, (_, words, kind, dated, bold)) in enumerate(zip(ys, routes)):
        mark_t = offset_copy(t, fig=fig, x=-5.5, y=0, units="points")
        ax.plot([0], [y], marker=style.MARKS[kind], markersize=3.2, linestyle="none", transform=mark_t,
                clip_on=False, zorder=6, markerfacecolor=style.PAPER if dated is False else style.ROUTE_GREY[kind],
                markeredgecolor=style.ROUTE_GREY[kind], markeredgewidth=0.7 if dated is False else 0.0)
        sub = subs[k] if subs else None
        ax.annotate(words, (0, y), xycoords=t, xytext=(-11, 2.6 if sub else 0), textcoords="offset points",
                    ha="right", va="center", fontsize=style.SIZE["label"], color=style.INK,
                    fontweight="bold" if bold else "normal", annotation_clip=False)
        if sub:
            ax.annotate(sub, (0, y), xycoords=t, xytext=(-11, -3.6), textcoords="offset points", ha="right",
                        va="center", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
        if heads and heads[k]:
            ax.annotate(heads[k], (0, y), xycoords=t, xytext=(-room * 72 + 2, 8.6), textcoords="offset points",
                        ha="left", va="center", fontsize=style.SIZE["note"], color=style.SECONDARY,
                        annotation_clip=False)


# ---- a: published lists by the year they were written -----------------------------------------------------------

OLD = 2019
"""Panel a's title speaks of the lists written before this year (the lists that were years old when read)."""
FEWEST = 30
"""The fewest judged units of the held-out half under which a share is not drawn (docs/fold.md, "Which half each
stated number reads", point 6): a list with fewer is left out of panel a."""


def lists(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    routes = (EXACT, COMMITTEE, CAREFUL, CALL)
    try:
        table = {c: {r[0]: _rate(src, c, r[0], HELD_OUT, "common") for r in routes} for c, _, _ in LISTS}
    except sources.Awaited:
        table = None
    shown = LISTS if table is None else tuple(
        x for x in LISTS if all(int(row["judged_units"]) >= FEWEST for row in table[x[0]].values()))
    # the title's words hold where, in every list shown written before OLD, IDTrack leaves at most half of what
    # exact matching leaves not read right
    old = [c for c, _, year in shown if year.isdigit() and int(year) < OLD]
    most = table is not None and old and all(
        1 - float(table[c][CALL[0]]["right_share"]) <= 0.5 * (1 - float(table[c][EXACT[0]]["right_share"]))
        for c in old)
    title = ("of lists written years ago, IDTrack reads\nmost of what exact matching misses" if most else
             "published lists, by the year they\nwere written")
    y = D.heading(fig, "a", title, left, top, "orange: IDTrack’s answers on another gene")
    key_ax = blank(fig, left, y - 0.24, right - left, 0.24, xlim=(0, right - left), ylim=(0, 0.24))
    _key(fig, key_ax, 0.16, 0.17, routes, right - left - 0.02)
    label_w = 1.12
    plot_top, plot_bottom = y - 0.3, bottom + 0.3
    ax = place(fig, left + label_w, plot_bottom, right - left - label_w - COLUMN, plot_top - plot_bottom)
    most_missed = 0.2 if table is None else max(
        1.0 - float(row["right_share"]) for c, _, _ in shown for row in table[c].values())
    limit = (int(most_missed / 0.05) + 1) * 0.05 + 0.01  # room past the last mark
    _axis(ax, (0, limit), tuple(t / 10 for t in range(int(limit * 10) + 1)), "entries not read right")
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
            ax.add_patch(Rectangle((0, k + 0.17), harm, 0.12, facecolor=style.HARM, edgecolor="none", zorder=2))
        _column(ax, k, _share(harm))
        for route, _, kind, dated, _ in routes:
            D.mark(ax, values[route], k, kind, dated, 3.6 if kind == "usual" else 3.3)
        ax.annotate(words, (0, k), xycoords=t, xytext=(-5, 0), textcoords="offset points", ha="right",
                    va="center", fontsize=style.SIZE["label"], color=style.INK, annotation_clip=False)
        ax.annotate(year, (0, k), xycoords=t, xytext=(-label_w * 72 + 2, 0), textcoords="offset points",
                    ha="left", va="center", fontsize=style.SIZE["tick"], color=style.SECONDARY,
                    annotation_clip=False)
    _column(ax, -0.62, "another\ngene", head=True)


# ---- b: marker entries by the year of the paper each cites ------------------------------------------------------

BANDS = (("until_2010", "until 2010"), ("2011_2015", "2011–2015"), ("since_2016", "since 2016"))


def markers(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Panel b: the entries of a marker collection not read right, by the year of the paper each entry cites and by
    route. The title states the shares of the bars it names: exact matching's in the oldest and in the newest band,
    read from the rows the bars draw (the held-out half)."""
    routes = (EXACT, UPDATER, COMMITTEE, CAREFUL, CALL, CALL_DATED)
    try:
        old, recent = (_share(1.0 - float(_rate(src, "cellmarker2", EXACT[0], HELD_OUT, "year", band)["right_share"]))
                       for band in (BANDS[0][0], BANDS[-1][0]))
        title = (f"exact matching misses {old} of marker entries\nof papers until 2010 and {recent} of those "
                 "since 2016")
    except sources.Awaited:
        title = "exact matching misses more marker\nentries of older papers"
    y = D.heading(fig, "b", title, left, top, "CellMarker 2.0, by the year of the paper each entry cites")
    label_w, gap, room = 1.32, 0.04, 0.17
    width = (right - left - label_w - 2 * gap - 3 * room) / 3
    plot_top, plot_bottom = y - 0.2, bottom + 0.3
    ys = list(range(len(routes)))
    for b, (stratum, words) in enumerate(BANDS):
        x0 = left + label_w + b * (width + gap + room)
        ax = place(fig, x0, plot_bottom, width, plot_top - plot_bottom)
        _axis(ax, (0, 0.7), (0, 0.5), "not read right" if b == 1 else None)
        ax.set_xticks([0.25], minor=True)
        ax.tick_params(axis="x", which="minor", length=1.4, width=style.LINE)
        ax.set_ylim(len(routes) - 0.45, -0.75)
        ax.text(0.0, -0.72, words, fontsize=style.SIZE["note"], color=style.SECONDARY, ha="left", va="bottom")
        try:
            rows = [_rate(src, "cellmarker2", r[0], HELD_OUT, "year", stratum) for r in routes]
        except sources.Awaited as e:
            D.awaiting(ax, e.what)
            continue
        for k, (row, route) in enumerate(zip(rows, routes)):
            miss, harm = 1.0 - float(row["right_share"]), float(row["wrong_share"])
            _bar(ax, k, miss, route[2], harm=harm, track=0.7, low=1.0 - float(row["right_hi"]),
                 high=1.0 - float(row["right_lo"]), text=_share(miss), harm_text=_share(harm) if harm >= SEEN else None, column=0.7)
        if b == 0:
            _labels(fig, ax, ys, routes, room=label_w)


# ---- c: entries rewritten into another gene's, list by list ------------------------------------------------------

REWRITTEN = (("census_hgnc", "approved symbols"), ("msigdb_2026.2.Hs", "MSigDB 2026.2"),
             ("panglaodb", "PanglaoDB 2020"), ("cellmarker2", "CellMarker 2.0"), ("msigdb_6.0", "MSigDB 6.0"))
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
answer are two gene records of the release asked for, and both carry the symbol as their name). The rule is one for
every route: such an answer is drawn pale (`second_record`). The experiment's lines hold such answers for IDTrack
alone: every other route's answers with another gene carry another symbol, so its bar is solid whole."""
SAME_SYMBOL = "the symbol asked, on a second gene record"
"""The words of the pale part of a bar of answers with another gene."""
SETS_AFTER = {"hgnchelper": ("after.knowledge.genesets.hgnchelper.not_whole",
                             "after.knowledge.genesets.hgnchelper.another_gene")}
"""The rows of the table of analyses made after the opening that hold a route's gene sets: the share not read back
whole and the sets that gain another gene, printed at its bars in place of the experiment's own numbers."""


def approved_rows(src: Sources, routes) -> list[dict[str, str]]:
    """Each route's row of the approved symbols that every route decides (`CENSUS`), both halves."""
    return [_rate(src, CENSUS, r[0], BOTH, "common", "all") for r in routes]


def approved_count(src: Sources, route: str, row: Mapping[str, str], mark: bool = True) -> str:
    """The approved symbols `route` answers with another gene, as printed: the row of the table of analyses made
    after the opening where one counts them (`CENSUS_AFTER`; it must count what `row` of the experiment's rates
    does), with its dagger unless the caller marks the whole column (`mark` False); else the rates' own count."""
    if route not in CENSUS_AFTER:
        return D.count(int(row["harm"]))
    after = src.after(CENSUS_AFTER[route])
    if (int(after.k), int(after.n)) != (int(row["harm"]), int(row["n"])):
        raise ValueError(f"{route}: {row['harm']} of {row['n']} drawn, the after-opening row {after.k} of {after.n}")
    return src.words(f"{{aftk:{CENSUS_AFTER[route]}}}" + ("†" if mark else ""))


def approved_second_record(src: Sources, route: str, row: Mapping[str, str]) -> int:
    """Of the approved symbols `route` answers with another gene (`row` of the experiment's rates), those whose
    answer carries the symbol asked on a second gene record (`SECOND_RECORD`; none where no row counts any)."""
    if route not in SECOND_RECORD:
        return 0
    after = src.after(SECOND_RECORD[route])
    if int(after.n) != int(row["harm"]):
        raise ValueError(f"{route}: {SECOND_RECORD[route]} counts among {after.n} answers, the bar draws "
                         f"{row['harm']}")
    return int(after.k)


def second_record(ax, x0: float, x1: float, bottom: float, height: float):
    """The pale part of a bar of answers with another gene, from `x0` to `x1` in the axis's data: the answers that
    carry the symbol asked on a second gene record, in the tint of another gene within its hue's outline."""
    return D.tinted(ax, x0, bottom, x1 - x0, height, "another", SAME_SYMBOL, z=2, edge=style.HARM)


def rewritten(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    routes = (UPDATER, UPDATER_2019, SECOND, THIRD, COMMITTEE, CAREFUL, CALL)
    try:
        rows = {(c, r[0]): _rate(src, c, r[0], BOTH) for c, _ in REWRITTEN if c != CENSUS for r in routes if r != CALL}
        rows.update({(CENSUS, r[0]): row for r, row in zip(routes, approved_rows(src, routes))})
    except sources.Awaited:
        rows = None
    every = rows is not None and all(float(rows[(c, UPDATER[0])]["harm"]) > 0 for c, _ in REWRITTEN)
    counted = CENSUS_AFTER[UPDATER[0]]
    title = ("Seurat’s UpdateSymbolList turns {aftk:" + counted + "}† of the {aftn:" + counted + "} approved symbols "
             "every route decides into\nother genes’ symbols, and rewrites entries of every list here")
    if not every:
        title = title.split(", and")[0]
    pale = SECOND_RECORD[CALL[0]]
    y = D.heading(fig, "c", src.words(title, bare="symbol updaters turn approved symbols into other genes’ symbols"),
                  left, top, D.wrap(fig, src.words(
                      "numbers: entries answered with another gene; of all {knowledge.approved_symbols} symbols, "
                      "{knowledge.updater_swapped}; pale, {aftk:" + pale + "}†: " + SAME_SYMBOL,
                      bare="numbers: entries answered with another gene; pale: " + SAME_SYMBOL),
                      right - left - 0.17, "note", vector=True))
    label_w, gap = 1.62, 0.2
    width = (right - left - label_w - (len(REWRITTEN) - 1) * gap) / len(REWRITTEN)
    plot_top, plot_bottom = y - 0.2, bottom + 0.3
    ys = list(range(len(routes)))
    limit = 0.05
    for b, (collection, words) in enumerate(REWRITTEN):
        x0 = left + label_w + b * (width + gap)
        ax = place(fig, x0, plot_bottom, width, plot_top - plot_bottom)
        _axis(ax, (0, limit), (0, 0.04), "answered with another gene" if b == 2 else None)
        ax.set_xticks([0.02], minor=True)
        ax.tick_params(axis="x", which="minor", length=1.4, width=style.LINE)
        ax.set_ylim(len(routes) - 0.5, -0.75)
        ax.text(0.0, -0.72, words, fontsize=style.SIZE["note"], color=style.SECONDARY, ha="left", va="bottom")
        if rows is None:
            D.awaiting(ax, "the experiment’s rates")
            continue
        for k, route in enumerate(routes):
            if (collection, route[0]) not in rows:  # IDTrack is counted on the approved symbols alone
                continue
            row = rows[(collection, route[0])]
            harm = float(row["harm_share"])
            ax.add_patch(Rectangle((0, k - 0.2), limit, 0.4, facecolor=style.LANE, edgecolor="none", zorder=1))
            pale_share = (approved_second_record(src, route[0], row) / int(row["n"])) if collection == CENSUS else 0.0
            ax.add_patch(Rectangle((0, k - 0.2), harm - pale_share, 0.4, facecolor=style.HARM, edgecolor="none",
                                   zorder=2))
            if pale_share:
                second_record(ax, harm - pale_share, harm, k - 0.2, 0.4)
            hi = 0.0
            if row["harm_boot_lo"] and harm:
                lo, hi = float(row["harm_boot_lo"]), float(row["harm_boot_hi"])
                ax.plot([lo, hi], [k, k], color=style.INK, linewidth=style.LINE, zorder=4, solid_capstyle="butt")
            shown = approved_count(src, route[0], row) if collection == CENSUS else D.count(int(row["harm"]))
            _value(ax, max(harm, hi), k, shown)
        if b == 0:
            _labels(fig, ax, ys, routes, room=label_w)


# ---- d: gene sets read back whole -------------------------------------------------------------------------------

SETS = (EXACT, UPDATER, UPDATER_2019, SECOND, THIRD, CAREFUL, CALL)
"""The routes of panel d, in its order."""


def sets_rows(src: Sources, routes=SETS) -> list[dict[str, str]]:
    """Each route's row of the gene sets' scores on the held-out members."""
    return [_one(src, GENESETS, route=r[0], members_half="sealed") for r in routes]


def sets_read_back(fig, src: Sources, routes, left: float, right: float, top: float, bottom: float, *,
                   label_w: float, xlabel: str = "sets not read back whole", keyed: bool = False) -> None:
    """The gene sets of a collection of 2017 that each of `routes` does not read back whole, as rows between `top`
    and `bottom`: a bar of the share of sets (its value after it), under it in orange the sets that gain another
    gene, their count in a column of its own (with `keyed`, the column's head and counts in the orange bars' hue,
    for a panel whose heading does not say what the orange bars are). The labels take `label_w` inches from `left`.
    The panel d of this figure, and the strip of Fig. 3 that shows three of these routes."""
    ax = place(fig, left + label_w, bottom, right - left - label_w - COLUMN - 0.06, top - bottom)
    _axis(ax, (0, 1.0), (0, 0.5, 1.0), xlabel)
    ax.set_ylim(len(routes) - 0.5, -0.6)
    try:
        rows = sets_rows(src, routes)
    except sources.Awaited:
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
            share = _share(float(not_whole.value)) + "†"
            gain = src.words("{aftk:" + SETS_AFTER[route[0]][1] + "}†")
        _bar(ax, k, miss, route[2], harm=float(row["with_wrong_gene"]) / sets, track=1.0, text=share)
        _column(ax, k, gain, color=style.HARM if keyed else None)
    _column(ax, -0.62, "sets with\nanother gene", head=True, color=style.HARM if keyed else None)
    _labels(fig, ax, list(range(len(routes))), routes, room=label_w)


def genesets(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Panel d: its heading, and the routes as rows (`sets_read_back`)."""
    try:
        rows = sets_rows(src)
    except sources.Awaited:
        rows = None
    # the title's words hold where exact matching reads fewer sets back whole than IDTrack, and the widely used
    # updater leaves more sets with another gene than exact matching does
    holds = rows is not None and float(rows[0]["kept_share"]) < float(rows[-1]["kept_share"]) and \
        int(rows[1]["with_wrong_gene"]) > int(rows[0]["with_wrong_gene"])
    title = ("gene sets unchanged since 2017 lose\nmembers to exact matching and gain\nother genes from Seurat’s "
             "updater" if holds else "gene sets of 2017, read back in 2026")
    y = D.heading(fig, "d", title, left, top, "orange: the sets that gain another gene")
    sets_read_back(fig, src, SETS, left, right, y - 0.2, bottom + 0.3, label_w=1.45)


# ---- e: a subtype signature's calls ------------------------------------------------------------------------------

COHORTS = (("nkis", "NKI cohort"), ("vdxs", "VDX cohort"))


def signature(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    routes = (EXACT, UPDATER, UPDATER_2019, CAREFUL)
    try:
        rows = {c: [_one(src, PAM50, cohort=c, route=r[0], fold=BOTH) for r in routes] for c, _ in COHORTS}
    except sources.Awaited:
        rows = None
    # the title's words hold where a route that loses a symbol of the signature reassigns tumors in a cohort
    holds = rows is not None and any(
        rows[c][k]["lost"] and float(rows[c][k]["reassigned_share"]) > 0 for c, _ in COHORTS
        for k in range(len(routes)))
    title = ("a subtype signature reassigns tumors\nwhen a symbol of it is lost or rewritten" if holds else
             "a subtype signature’s calls, by the\njoin of its symbols")
    y = D.heading(fig, "e", title, left, top, "the classifier held fixed; only the join of\nits symbols varies")
    label_w, gap = 1.4, 0.12
    width = (right - left - label_w - gap) / 2
    plot_top, plot_bottom = y - 0.2, bottom + 0.3
    ys = list(range(len(routes)))
    # the symbols of the signature each route does not join, in either cohort, under its label
    subs = None
    if rows is not None:
        subs = []
        for k in range(len(routes)):
            lost = []
            for c, _ in COHORTS:
                lost += [s for s in rows[c][k]["lost"].split("|") if s and s not in lost]
            subs.append(f"{', '.join(lost)} not joined" if lost else None)
    for b, (cohort, words) in enumerate(COHORTS):
        ax = place(fig, left + label_w + b * (width + gap), plot_bottom, width, plot_top - plot_bottom)
        _axis(ax, (0, 0.2), (0, 0.1), None)
        ax.set_xticks([0.05, 0.15], minor=True)
        ax.tick_params(axis="x", which="minor", length=1.4, width=style.LINE)
        ax.set_ylim(len(routes) - 0.5, -0.75)
        ax.text(0.0, -0.72, words, fontsize=style.SIZE["note"], color=style.SECONDARY, ha="left", va="bottom")
        if rows is None:
            D.awaiting(ax, "the signature’s calls")
            continue
        for k, (row, route) in enumerate(zip(rows[cohort], routes)):
            share = float(row["reassigned_share"])
            _bar(ax, k, share, route[2], low=float(row["lo"]), high=float(row["hi"]), track=0.2,
                 text=_share(share))
        if b == 0:
            _labels(fig, ax, ys, routes, room=label_w, subs=subs)
    D.axis_title(fig, left + label_w + width + gap / 2, plot_bottom - 0.17, "tumors reassigned",
                 transform=fig.dpi_scale_trans)


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    left, right, middle = 0.045, style.WIDTH - 0.05, 2.5
    lists(fig, src, top=HEIGHT - 0.06, bottom=4.0, left=left, right=2.36)
    markers(fig, src, top=HEIGHT - 0.06, bottom=4.0, left=2.42, right=right - 0.05)
    rewritten(fig, src, top=3.9, bottom=2.07, left=left, right=right)
    genesets(fig, src, top=1.97, bottom=0.0, left=left, right=middle - 0.06)
    signature(fig, src, top=1.97, bottom=0.0, left=middle + 0.04, right=right)
    return fig
