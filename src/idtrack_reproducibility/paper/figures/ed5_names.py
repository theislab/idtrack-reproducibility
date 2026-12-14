"""Extended Data Figure 5 of the paper: names in full. What main Figure 4 summarizes, route by route: names printed
with their primers by kind of name, by place and by a second truth; association names by the year of the paper for
every route, and by each source of the recipe alone and tried in turn; each held-out signature by every route, with
the one that only a dated reading finds again; the signatures of both halves.

- a, names printed with their primers, read by each route, in four small multiples: clone-based names,
  accession-based names, names whose genes lie on the primary assembly, and every name judged by the gene id the
  paper prints beside it (`primers`);
- b, reported names of association papers that are no approved symbol today, by the year of the paper, one small
  multiple for each route, with the names of each year under them (`years`);
- c, the same names read by each of the recipe's five sources alone, by the five tried in turn and by IDTrack
  (`recipe`);
- d, each held-out published signature by every route: computed whole, and its published association found again,
  the signatures aligned in columns; the signature that only a reading at the paper's release finds again named
  (`signatures`);
- e, the signatures written with a clone-based name over both halves, aligned in columns (`halves`).

Sources: the experiments `uc_lncrna` and `uc_gwas` (docs/experiments), their held-out tables under `sealed/`; the
open half's signatures from the published headline of `uc_lncrna`; the rows of the table of analyses made after the
opening (`results/paper/after_opening.tsv`) where a panel prints one.
"""
from __future__ import annotations

from pathlib import Path

from matplotlib.patches import Rectangle
from matplotlib.transforms import ScaledTranslation

from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "draw", "halves", "primers", "recipe", "signatures", "years"]

HEIGHT = 6.30
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 5
"""The number of lettered panels (a to e)."""
HEADLINE = ("Names in full: names printed with their primers by kind, by place and by a second truth; association "
            "names by year for every route and by each source of the recipe; each published signature by every "
            "route.")
LEFT = 0.045
RIGHT = style.WIDTH - 0.05
"""The sheet's edges of drawing (inches): 0.04 in or more of margin on every side."""

PRIMERS = "results/experiments/sealed/uc_lncrna/scores/{label}/headline_sealed.tsv"
YEARS = "results/experiments/sealed/uc_gwas/scores/{label}/years_sealed.tsv"
RATES = "results/experiments/sealed/uc_gwas/scores/{label}/rates_sealed.tsv"
SCORES = "results/experiments/sealed/uc_lncrna/signatures/{label}/scores_sealed.tsv"
HEADLINE_SEALED = "results/experiments/sealed/uc_lncrna/signatures/{label}/headline_sealed.tsv"
HEADLINE_OPEN = "results/experiments/uc_lncrna/signatures/{label}/headline.tsv"
SUMMARY = "results/experiments/sealed/uc_lncrna/signatures/{label}/summary_sealed.tsv"

WITHOUT = "cited"
"""The choice's stratum of a signature written with no clone-based name (the experiment's class `cited`); every other
stratum (`clone`, `cited|clone`) is of a signature written with one: the classes `clone` and `cited_and_clone` that
the stated keys `uc_lncrna.signatures*` read together. The counts of each group are checked against the experiment's
summary, which classes the signatures by its own rule."""
WORSE_P = 0.05
"""A signature's published association is found again where its high-risk half has worse overall survival at a
log-rank p below this (the experiment's rule, `uc_lncrna.report.signature_counts`)."""


def _number(text: str | None) -> float:
    return float(text) if text not in ("", "nan", "None", None) else 0.0


def _one(rows: list[dict], what: str) -> dict:
    if len(rows) != 1:
        raise ValueError(f"{len(rows)} rows of {what}")
    return rows[0]


def _bar(ax, yc: float, share: float, low: float, high: float, harm: float, kind: str, rests: str | None,
         tie: float = 0.0, h: float = 0.34) -> None:
    """One route's row on an axis whose x is a share (0 to 1) and whose rows are one unit tall: the pale track, the
    bar from zero filled by what its answers rest on (blue for Ensembl's record, else the route's grey), a tie that
    holds the right gene after it as the mark of a tie (`draw.tied`: the box half filled on its diagonal), the
    interval as a whisker over the bar and the answers on another gene as a thin orange bar under it."""
    ax.add_patch(Rectangle((0, yc - h / 2), 1, h, facecolor=style.LANE, edgecolor="none", zorder=1))
    ax.add_patch(Rectangle((0, yc - h / 2), share, h, zorder=2, edgecolor="none",
                           facecolor=style.HISTORY if rests == "record" else style.ROUTE_GREY[kind]))
    if tie > 0:  # a tie that holds the right gene: the box half filled on its diagonal, in the hue of the record
        D.tied(ax, share, yc - h / 2, tie, h, color=style.HISTORY, z=2)
    if high > low:
        ax.plot([low, high], [yc + 0.06] * 2, color=style.INK, linewidth=style.LINE, zorder=4, solid_capstyle="butt")
        for end in (low, high):
            ax.plot([end, end], [yc - 0.02, yc + 0.14], color=style.INK, linewidth=style.LINE, zorder=4,
                    solid_capstyle="butt")
    if harm > 0:
        ax.add_patch(Rectangle((0, yc - h / 2 - 0.16), harm, 0.13, facecolor=style.HARM, edgecolor="none", zorder=2))


def _label(ax, x: float, yc: float, words: str, sub: str | None, kind: str, dated: bool, bold: bool = False,
           dx: float = -3.0, room: float = 0.0) -> None:
    """A route's label left of (x, yc) of `ax`: its mark `dx` points left of the point, its words left of the mark
    (`room` points further, for a numeral between them) and, under them, its second line in grey."""
    shift = ax.transData + ScaledTranslation((dx - 1.5) / 72, 0, ax.figure.dpi_scale_trans)
    D.mark(ax, x, yc, kind, dated, 3.2, transform=shift)
    ax.annotate(words, (x, yc + (0.17 if sub else 0.0)), xytext=(dx - 6.0 - room, 0), textcoords="offset points",
                ha="right", va="center", fontsize=style.SIZE["small"], color=style.INK,
                fontweight="bold" if bold else "normal", annotation_clip=False)
    if sub:
        ax.annotate(sub, (x, yc - 0.2), xytext=(dx - 6.0 - room, 0), textcoords="offset points", ha="right",
                    va="center",
                    fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)


# ---- a: names printed with their primers -----------------------------------------------------------------------------

PRIMER_ROUTES = (  # words, kind, dated, route, what its answers rest on
    ("Ensembl’s table of today", "usual", False, "exact_target", None),
    ("HGNC’s table", "usual", False, "hgnc", None),
    ("NCBI’s table", "usual", False, "ncbi", None),
    ("the archive of the release the paper states", "other", True, "stated", "record"),
    ("the archive a year before the paper", "other", True, "era", "record"),
    ("the newest archive listing the name", "careful", True, "newest", "record"),
    ("by hand in the archives†", "other", True, "by_hand", "record"),
    ("IDTrack, no release given", "idtrack", False, "idtrack_undated", "record"),
    ("IDTrack, dated from the paper’s names", "idtrack", True, "idtrack_self_dated", "record"))
PRIMER_MULTIPLES = (("clone-based\nnames", "primer", "kind=clone"),
                    ("accession-based\nnames", "primer", "kind=accession"),
                    ("genes on the\nprimary assembly", "primer", "region=primary"),
                    ("every name, by the\nprinted gene id", "printed", "all"))


def primers(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Small multiples of the held-out names that papers print with their primers, one for each kind of name, one
    for the names whose genes lie on the primary assembly, one for every name judged by the gene id the paper prints
    beside it: each route's share read to the right gene from zero, with its interval and its value (the experiment's
    table), a tie that holds the gene after it as the mark of a tie and the names read as another gene in orange
    under it."""
    y = D.heading(fig, "a", "given no release, IDTrack matches as many printed names to their gene as the newest\n"
                  "archive, in every kind of name and by either truth", left, top, src.words(
                      "held-out names of {uc_lncrna.primers_papers} papers; whiskers: 95% intervals over papers",
                      bare="held-out names; whiskers: 95% intervals over papers"))
    _fill_key(fig, left + 0.16, y - 0.03, (("record", "the right gene, through Ensembl’s gene history"),
                                           ("grey", "by a table of today"), ("tie", "a tie that holds it†"),
                                           ("harm", "another gene")))
    y -= 0.11
    label_w, gap = 1.62, 0.12
    width = (right - left - label_w - gap * (len(PRIMER_MULTIPLES) - 1)) / len(PRIMER_MULTIPLES)
    plot_top, base = y - 0.27, bottom + 0.1
    track = 0.76  # the share's track takes this much of a multiple's width, its printed value the rest
    n = len(PRIMER_ROUTES)
    for j, (head, truth, stratum) in enumerate(PRIMER_MULTIPLES):
        x0 = left + label_w + j * (width + gap)
        ax = place(fig, x0, base, width, plot_top - base)
        ax.set_xlim(0, 1 / track)
        ax.set_ylim(0, n)
        ax.set_axis_off()
        ax.annotate(head, (0, n), xytext=(0, 2.0), textcoords="offset points", ha="left", va="bottom",
                    fontsize=style.SIZE["small"], fontweight="bold", color=style.INK, annotation_clip=False,
                    linespacing=1.05)
        try:
            for i, (words, kind, dated, route, rests) in enumerate(PRIMER_ROUTES):
                yc = n - i - 0.5
                row = _one(src.table(PRIMERS, fold="sealed", truth=truth, stratum=stratum, route=route),
                           f"{PRIMERS} {truth} {stratum} {route}")
                total = _number(row["n"])
                _bar(ax, yc, _number(row["right_share"]), _number(row["right_lo"]), _number(row["right_hi"]),
                     _number(row["wrong_share"]), kind, rests, tie=_number(row["tie"]) / total if total else 0.0)
                lead = route == "idtrack_undated"  # the title's route; the dated reading in plain type
                ax.text(1 / track, yc, D.percent(_number(row["right_share"])), fontsize=style.SIZE["small"],
                        ha="right", va="center", color=style.INK, fontweight="bold" if lead else "normal")
                if j == 0:
                    _label(ax, 0, yc, words, None, kind, dated, bold=lead)
        except sources.Awaited as e:
            D.awaiting(ax, e.what, frame=False)
            return
        _ticks(ax, (0, 1))


def _fill_key(fig, left: float, top: float, items) -> None:
    """A key in one line, its top at (`left`, `top`) inches: for each (fill, words) a small bar of that fill
    ("record": the hue of Ensembl's record; "grey": the usual route's grey; "tie": the mark of a tie in it; "harm":
    the thin orange bar of an answer on another gene) and its words."""
    ax = blank(fig, left, top - 0.08, style.WIDTH - left - 0.05, 0.08, xlim=(0, style.WIDTH - left - 0.05),
               ylim=(0, 0.08))
    x, yc = 0.0, 0.04
    for how, words in items:
        if how in ("record", "grey"):
            ax.add_patch(Rectangle((x, yc - 0.025), 0.13, 0.05, edgecolor="none",
                                   facecolor=style.HISTORY if how == "record" else style.ROUTE_GREY["usual"]))
        elif how == "tie":
            D.tied(ax, x, yc - 0.025, 0.13, 0.05, color=style.HISTORY)
        else:
            ax.add_patch(Rectangle((x, yc - 0.01), 0.13, 0.02, facecolor=style.HARM, edgecolor="none"))
        t = ax.text(x + 0.17, yc, words, fontsize=style.SIZE["small"], ha="left", va="center", color=style.SECONDARY)
        x += 0.17 + t.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi + 0.16


def _ticks(ax, at=(0, 0.5, 1)) -> None:
    """The ends (and the middle) of a share axis from zero, written under it inside its own width, so that small
    multiples set side by side keep their numbers apart."""
    for t, ha in ((t, {0: "left", 1: "right"}.get(t, "center")) for t in at):
        ax.annotate(D.percent(t), (t, 0), xytext=(0, -1.5), textcoords="offset points", ha=ha, va="top",
                    fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)


# ---- b: association names by the year of the paper, every route ------------------------------------------------------

YEAR_ROUTES = (  # words, kind, dated, route, what its answers rest on, the stated key of its share over every year
    ("HGNC’s\ntable", "usual", False, "committee", None, "uc_gwas.committee_share"),
    ("the table of the\npaper’s release", "other", True, "release_aware", "record", None),
    ("the recipe of\nfive sources", "careful", True, "composite", None, "uc_gwas.recipe_share"),
    ("IDTrack, given\nthe paper’s date", "idtrack", True, "idtrack_date", "record", "uc_gwas.idtrack_share"),
    ("IDTrack,\nno release given", "idtrack", False, "idtrack_none", "record", "uc_gwas.idtrack_undated_share"),
    ("IDTrack, dated from\nthe paper’s names", "idtrack", True, "idtrack_self", "record", None))


def years(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Small multiples, one a route: the share of held-out names read to a gene within a megabase of its lead
    variant, by the year of the paper, with each year's interval, and the route's share over every year as a dashed
    line (its value printed at the right where a stated key holds it); under the first column the names of each
    year, to scale."""
    y = D.heading(fig, "b", src.words("IDTrack matches names of every year alike to a gene near\n"
                                      "its lead variant: {valc:uc_gwas.idtrack_share}%; the recipe of five sources "
                                      "{valc:uc_gwas.recipe_share}%",
                                      bare="association names by the year of the paper, every route"), left, top,
                  src.words("{uc_gwas.names} held-out names of {uc_gwas.papers} papers; whiskers: 95% intervals;\n"
                            "dashed: the share over every year, printed after the route",
                            bare="held-out names; whiskers: 95% intervals;\ndashed: the share over every year"))
    columns, rows_n = 3, 2
    tick_w, gap_x, gap_y = 0.26, 0.1, 0.3
    strip_h = 0.13
    width = (right - left - tick_w - gap_x * (columns - 1)) / columns
    grid_bottom = bottom + strip_h + 0.16
    height = (y - 0.25 - grid_bottom - gap_y * (rows_n - 1)) / rows_n
    first = last = None
    counts: dict[int, float] = {}
    for k, (words, kind, dated, route, rests, key) in enumerate(YEAR_ROUTES):
        r, c = divmod(k, columns)
        x0 = left + tick_w + c * (width + gap_x)
        y0 = grid_bottom + (rows_n - 1 - r) * (height + gap_y)
        ax = place(fig, x0, y0, width, height)
        ax.set_ylim(0, 1.0)
        ax.set_yticks([0, 0.5, 1.0])
        ax.set_yticklabels([D.percent(t) for t in (0, 0.5, 1.0)] if c == 0 else [])
        style.quiet(ax)
        ax.tick_params(labelsize=style.SIZE["small"], pad=1.2)
        try:
            rows = sorted(src.table(YEARS, route=route, truth="right_1mb", scope="sealed"),
                          key=lambda row: int(row["year"]))
            over = _one(src.table(RATES, route=route, scope="sealed", subset="changed"), f"{RATES} {route}")
        except sources.Awaited as e:
            D.awaiting(ax, e.what)
            continue
        xs = [int(row["year"]) for row in rows]
        first, last = min(xs), max(xs)
        counts = {int(row["year"]): _number(row["units"]) for row in rows}
        share = _number(over["right_1mb_share"])
        ax.plot([first - 0.6, last + 0.6], [share, share], color=style.SECONDARY, linewidth=style.LINE, zorder=1,
                dashes=(2.0, 1.6))
        D.series(ax, xs, [_number(row["share"]) for row in rows], kind, dated, low=[_number(row["lo"]) for row in rows],
                 high=[_number(row["hi"]) for row in rows], size=2.3,
                 weight="focus" if kind == "idtrack" else "context")  # a route's mark in its grey, never a hue
        ax.set_xlim(first - 0.6, last + 0.6)
        ax.set_xticks([t for t in (2008, 2012, 2016, 2020) if first <= t <= last])
        ax.set_xticklabels([str(t) for t in ax.get_xticks()] if r == rows_n - 1 else [])
        head = words + (src.words(f": {{valc:{key}}}%", bare="") if key else "")
        ax.annotate(head, (first - 0.6, 1.0), xytext=(0, 3.0), textcoords="offset points", ha="left", va="bottom",
                    fontsize=style.SIZE["small"], color=style.INK, fontweight="bold" if kind == "idtrack" else "normal",
                    annotation_clip=False, linespacing=1.05)
    if not counts:
        return
    # the names of each year, to scale, under the first column: what each year's point rests on
    ax = blank(fig, left + tick_w, bottom, width, strip_h, xlim=(first - 0.6, last + 0.6),
               ylim=(0, max(counts.values())))
    for year, units in counts.items():
        ax.add_patch(Rectangle((year - 0.36, 0), 0.72, units, facecolor=style.MUTED, edgecolor="none"))
    ax.annotate("names of each year, to scale", (last + 0.6, 0), xytext=(4.0, 0), textcoords="offset points",
                ha="left", va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)


# ---- c: the recipe's sources, each alone and tried in turn -----------------------------------------------------------

RECIPE_ROUTES = (  # step, words, kind, dated, route, what its answers rest on, the stated key of its share
    (1, "an Ensembl gene id, walked", "other", True, "ensembl_id", "record", None),
    (2, "HGNC’s table", "usual", False, "committee", None, "uc_gwas.committee_share"),
    (3, "a placeholder, by NCBI’s history", "other", True, "loc_ncbi", None, None),
    (4, "the table of the paper’s release", "other", True, "release_aware", "record", None),
    (5, "the nearest archived table", "other", True, "archive_nearest", "record", None),
    (None, "the five tried in turn", "careful", True, "composite", None, "uc_gwas.recipe_share"),
    (None, "IDTrack, given the paper’s date", "idtrack", True, "idtrack_date", "record", "uc_gwas.idtrack_share"))


def recipe(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The held-out association names read by each of the recipe's five sources alone, numbered in the order the
    recipe tries them, by the five tried in turn and by IDTrack: the share within a megabase of its lead variant
    from zero, with its interval, and the names read to a gene far from it in orange under the bar. The shares
    printed are stated keys."""
    y = D.heading(fig, "c", "IDTrack alone matches nearly as many\nas the five sources tried in turn;\neach source "
                  "alone falls short", left, top,
                  "the names of b; orange: far from the variant")
    label_w, value_w = 1.3, 0.27
    box = (left + label_w, bottom + 0.1, right - left - label_w - value_w, y - 0.04 - bottom - 0.1)
    ax = place(fig, *box)
    n = len(RECIPE_ROUTES)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, n)
    ax.set_axis_off()
    try:
        for i, (step, words, kind, dated, route, rests, key) in enumerate(RECIPE_ROUTES):
            yc = n - i - 0.5
            row = _one(src.table(RATES, route=route, scope="sealed", subset="changed"), f"{RATES} {route}")
            _bar(ax, yc, _number(row["right_1mb_share"]), _number(row["right_1mb_lo"]), _number(row["right_1mb_hi"]),
                 _number(row["far_share"]), kind, rests)
            bold = kind == "idtrack"
            _label(ax, 0, yc, words, None, kind, dated, bold=bold, room=12.0 if step else 0.0)
            if step:  # the order the recipe tries the source in, a plain number in grey (not the method's steps)
                ax.annotate(str(step), (0, yc), xytext=(-15.0, 0), textcoords="offset points", ha="center",
                            va="center", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
            shown = src.words(f"{{valc:{key}}}%", bare="") if key else D.percent(_number(row["right_1mb_share"]), 1)
            if shown:
                ax.annotate(shown, (1, yc), xytext=(value_w * 72, 0),
                            textcoords="offset points", ha="right", va="center", fontsize=style.SIZE["small"],
                            color=style.INK, fontweight="bold" if bold else "normal", annotation_clip=False)
            if step is None and i and RECIPE_ROUTES[i - 1][0]:  # a hairline between the sources and what tries them
                ax.plot([-label_w / box[2], 1 + value_w / box[2]], [yc + 0.5] * 2, color=style.HAIRLINE,
                        linewidth=style.LINE, clip_on=False, zorder=0)
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    _ticks(ax, (0, 1))


# ---- d, e: published signatures, one column a signature --------------------------------------------------------------


def _signature(ax, x: float, y: float, state: str, color: str, size: float = 3.0) -> None:
    """One published signature as a glyph at (x, y) of a blank axis in inches, `size` points wide: "again", computed
    whole and its published association found again (a filled square); "whole", computed whole (an outlined
    square); "short", not computed whole (a small square of the light grey)."""
    s = size / 72
    if state == "short":
        k = 0.6 * s
        ax.add_patch(Rectangle((x - k / 2, y - k / 2), k, k, facecolor=style.SPINES[1], edgecolor="none", zorder=3))
        return
    if state not in ("whole", "again"):
        raise ValueError(f"no state {state!r} of a signature")
    inset = 0.3 / 72
    ax.add_patch(Rectangle((x - s / 2 + inset, y - s / 2 + inset), s - 2 * inset, s - 2 * inset,
                           facecolor=color if state == "again" else style.PAPER, edgecolor=color, linewidth=0.6,
                           zorder=3))


def _again(row: dict) -> bool:
    """The published association found again: the high-risk half has worse overall survival (hazard ratio of the
    halves above 1) at a log-rank p below `WORSE_P`."""
    return row.get("hr_median") not in ("", None) and _number(row["hr_median"]) > 1 \
        and _number(row["p_logrank"]) < WORSE_P


def _state(row: dict | None) -> str:
    if row is None or row["complete"] != "1":
        return "short"
    return "again" if _again(row) else "whole"


def _check(src: Sources, fold: str, groups: dict[str, list[str]], states: dict, routes) -> None:
    """The groups and the counts of a half, held against the experiment's summary of its signatures."""
    sizes = {WITHOUT: len(groups[WITHOUT]), "clone": len(groups["clone"])}
    for route in routes:
        rows = src.table(SUMMARY, fold=fold, route=route)
        if not rows:
            continue
        for group, strata in ((WITHOUT, ("cited",)), ("clone", ("clone", "cited_and_clone"))):
            part = [r for r in rows if r["stratum"] in strata]
            n = sum(int(r["signatures"]) for r in part)
            whole = sum(int(r["whole"]) for r in part)
            again = sum(int(r["worse_whole"]) for r in part)
            got = [states[(u, route)] for u in groups[group]]
            if (n, whole, again) != (sizes[group], sum(s != "short" for s in got), got.count("again")):
                raise ValueError(f"the signatures of the {fold} half, {group}, {route}: the summary counts "
                                 f"{(n, whole, again)}, the rows {(sizes[group], len(got) - got.count('short'))}")


SIGNATURE_ROUTES = (  # words, kind, dated, route, the hue of what its answers rest on
    ("the matrix’s own names", "usual", False, "exact_v36", style.ROUTE_GREY["usual"]),
    ("HGNC’s table", "usual", False, "hgnc", style.ROUTE_GREY["usual"]),
    ("HGNC’s updater", "usual", False, "two_line", style.ROUTE_GREY["usual"]),
    ("the archive of the release stated", "other", True, "stated", style.HISTORY),
    ("the archive a year before the paper", "other", True, "era", style.HISTORY),
    ("the newest archive listing the name", "careful", True, "newest", style.HISTORY),
    ("by hand in the archives†", "other", True, "by_hand", style.HISTORY),
    ("the release stated, else by hand", "other", True, "release_aware", style.HISTORY),
    ("IDTrack, no release given", "idtrack", False, "idtrack_undated", style.HISTORY),
    ("IDTrack, recorded links only", "idtrack", False, "idtrack_recorded", style.HISTORY),
    ("IDTrack, dated from the paper’s names", "idtrack", True, "idtrack_self_dated", style.HISTORY),
    ("IDTrack at the release stated", "idtrack", True, "idtrack_given", style.HISTORY))


def _counter_case(units: list[str], rows: dict) -> tuple[str, str] | None:
    """The held-out signature that IDTrack computes whole both without a release and dated from the paper's own
    names, and whose published association only the dated reading finds again; with the term the two readings read
    as different genes: (unit, words)."""
    for unit in units:
        undated, dated = rows.get((unit, "idtrack_undated")), rows.get((unit, "idtrack_self_dated"))
        if not (undated and dated and _state(undated) == "whole" and _state(dated) == "again"):
            continue
        terms = next((r["missing"].split("|") for (u, _), r in rows.items()
                      if u == unit and r["found"] == "0" and r["missing"]), None)
        a, b = undated["gene_names_v36"].split("|"), dated["gene_names_v36"].split("|")
        if terms and len(terms) == len(a) == len(b):
            moved = [(t, x, y) for t, x, y in zip(terms, a, b) if x != y]
            if len(moved) == 1:
                term, x, y = moved[0]
                return unit, (f"banded ({dated['project']}): given no release, IDTrack reads {term} as {x}; "
                              f"read at the\npaper’s release, it is {y}, and the association is found again")
        return unit, (f"banded ({dated['project']}): its association is found again only where its names are\n"
                      f"read at the paper’s release")
    return None


def signatures(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """A matrix of the held-out published signatures (columns, the two groups apart) by every route (rows): in each
    cell the signature's glyph, computed whole (outlined) or with its published association found again (filled),
    in the hue of what the route's answers rest on; the signature that IDTrack computes whole with no release given
    and finds again only when the paper's own names date it is banded and named under the matrix."""
    y = D.heading(fig, "d", src.words(
        "given no release, IDTrack computes {uc_lncrna.signatures_idtrack} of {uc_lncrna.signatures} signatures "
        "with a\nclone-based name whole; their own names, {uc_lncrna.signatures_usual}",
        bare="each held-out signature by every route"), left, top, "held-out published signatures, each a column")
    h = y - bottom - 0.03
    ax = blank(fig, left, bottom, right - left, h, xlim=(0, right - left), ylim=(0, h))
    try:
        chosen = {r["unit"]: r for r in src.table(HEADLINE_SEALED, fold="sealed", route="idtrack_undated")}
        rows = {(r["unit"], r["route"]): r for r in src.table(SCORES, fold="sealed")}
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    groups = {"clone": sorted(u for u, r in chosen.items() if r["stratum"] != WITHOUT),
              WITHOUT: sorted(u for u, r in chosen.items() if r["stratum"] == WITHOUT)}
    states = {(u, route): _state(rows.get((u, route))) for u in chosen for *_, route, _ in SIGNATURE_ROUTES}
    _check(src, "sealed", groups, states, [route for *_, route, _ in SIGNATURE_ROUTES])
    case = _counter_case(groups["clone"] + groups[WITHOUT], rows)
    label_w, pitch, row_h, group_gap = 1.34, 0.087, 0.094, 0.1
    xs, x = {}, label_w + 0.06
    heads = []
    for group, words in (("clone", "clone-based name"), (WITHOUT, "without one")):
        start = x
        for u in groups[group]:
            xs[u] = x + pitch / 2
            x += pitch
        heads.append((start, x, words))
        x += group_gap
    top_y = h - 0.36
    for start, end, words in heads:  # the groups' heads over their columns, and each column's cohort
        ax.text(start, h - 0.01, words, fontsize=style.SIZE["small"], ha="left", va="top", color=style.SECONDARY)
        ax.plot([start, end - 0.01], [h - 0.11] * 2, color=style.HAIRLINE, linewidth=style.LINE)
    for u, cx in xs.items():
        ax.text(cx, top_y + 0.04, chosen[u]["project"], fontsize=style.SIZE["small"], ha="center", va="bottom",
                rotation=90, color=style.SECONDARY)
    if case:
        cx = xs[case[0]]
        ax.add_patch(Rectangle((cx - pitch / 2, top_y - len(SIGNATURE_ROUTES) * row_h - 0.01), pitch,
                               len(SIGNATURE_ROUTES) * row_h + 0.27, facecolor=style.BAND, edgecolor="none",
                               zorder=0))
    for i, (words, kind, dated, route, color) in enumerate(SIGNATURE_ROUTES):
        yc = top_y - (i + 0.5) * row_h
        bold = route == "idtrack_undated"
        ax.text(label_w - 0.06, yc, words, fontsize=style.SIZE["small"], ha="right", va="center", color=style.INK,
                fontweight="bold" if bold else "normal")
        D.mark(ax, label_w - 0.02, yc, kind, dated, 3.0)
        for u, cx in xs.items():
            _signature(ax, cx, yc, states[(u, route)], color, size=3.6)
    yy = top_y - len(SIGNATURE_ROUTES) * row_h - 0.06
    unscored = [u for u in xs if chosen[u].get("unscored")]
    for u in unscored:  # a signature whose paper prints no coefficients is computed whole, not scored
        _ring(ax, xs[u], yy + 0.02)
    # the key of the glyphs, in the room over the routes' labels
    key = [("whole", "computed whole"), ("again", "association found again"), ("short", "not computed whole")]
    ky, step = top_y + 0.31, 0.09
    for k, (state, words) in enumerate(key):
        _signature(ax, 0.03, ky - k * step, state, style.SECONDARY, size=3.6)  # the form; the hue is the rows' own
        ax.text(0.08, ky - k * step, words, fontsize=style.SIZE["small"], ha="left", va="center",
                color=style.SECONDARY)
    if unscored:
        _ring(ax, 0.03, ky - len(key) * step)
        ax.text(0.08, ky - len(key) * step, "under a column: no coefficients printed", fontsize=style.SIZE["small"],
                ha="left", va="center", color=style.SECONDARY)
    if case:
        ax.text(0.0, yy - 0.08, case[1], fontsize=style.SIZE["small"], ha="left", va="top", color=style.INK,
                linespacing=1.15)


def _ring(ax, x: float, y: float) -> None:
    """The mark under a signature's column whose paper prints no coefficients: a small open ring."""
    ax.plot([x], [y], marker="o", markersize=2.2, markerfacecolor=style.PAPER, markeredgecolor=style.SECONDARY,
            markeredgewidth=0.5, linestyle="none")


HALVES_ROUTES = (  # words, kind, dated, route, the hue of what its answers rest on, the row of the table after the
    # opening that counts it (None: no row counts it; its glyphs are drawn, no number)
    ("own names", "usual", False, "exact_v36", style.ROUTE_GREY["usual"], None),
    ("newest archive", "careful", True, "newest", style.HISTORY, "newest"),
    ("by hand", "other", True, "by_hand", style.HISTORY, "by_hand"),
    ("IDTrack", "idtrack", False, "idtrack_undated", style.HISTORY, "idtrack_undated"))


def halves(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The published signatures written with a clone-based name of both halves, one column each, aligned across the
    routes; the counts printed are rows of the table of analyses made after the opening."""
    y = D.heading(fig, "e", src.words(
        "over both halves, IDTrack\ncomputes {aftk:after.uc_lncrna.signatures_both.idtrack_undated.whole} of "
        "{aftn:after.uc_lncrna.signatures_both.idtrack_undated.whole}† signatures\nwith a clone-based name whole",
        bare="over both halves, signatures\nwritten with a clone-based\nname, computed again"), left, top,
        "one column a signature")
    h = y - bottom - 0.03
    ax = blank(fig, left, bottom, right - left, h, xlim=(0, right - left), ylim=(0, h))
    try:
        open_ = {(r["unit"], r["route"]): r for r in src.table(HEADLINE_OPEN, fold="open")}
        sealed = {(r["unit"], r["route"]): r for r in src.table(HEADLINE_SEALED, fold="sealed")}
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    halves_ = []
    for words, rows in (("open half", open_), ("held-out half", sealed)):
        units = sorted({u for (u, route), r in rows.items() if route == "idtrack_undated" and r["stratum"] != WITHOUT})
        halves_.append((words, units, rows))
    label_w, pitch, row_h, gap = 0.58, 0.048, 0.26, 0.06
    col_whole, col_again = right - left - 0.2, right - left - 0.01
    xs, x, spans = [], label_w + 0.05, []
    for words, units, rows in halves_:
        start = x
        for u in units:
            xs.append((u, rows, x + pitch / 2))
            x += pitch
        spans.append((start, x, words))
        x += gap
    top_y = h - 0.12
    ax.text(col_again, top_y + 0.06, "whole, found†", fontsize=style.SIZE["small"], ha="right", va="center",
            color=style.SECONDARY)
    for i, (words, kind, dated, route, color, after) in enumerate(HALVES_ROUTES):
        yc = top_y - (i + 0.5) * row_h
        bold = kind == "idtrack"
        ax.text(label_w - 0.06, yc, words, fontsize=style.SIZE["small"], ha="right", va="center", color=style.INK,
                fontweight="bold" if bold else "normal")
        D.mark(ax, label_w - 0.02, yc, kind, dated, 3.0)
        got = []
        for u, rows, cx in xs:
            state = _state(rows.get((u, route)))
            got.append(state)
            _signature(ax, cx, yc, state, color, size=3.1)
        if after:
            name = f"after.uc_lncrna.signatures_both.{after}"
            whole, again = src.after(f"{name}.whole"), src.after(f"{name}.found_again")
            if (whole.k, again.k, whole.n) != (len(got) - got.count("short"), got.count("again"), len(got)):
                raise ValueError(f"{name}: the table after the opening counts {whole.k}, {again.k} of {whole.n}; "
                                 f"the signatures' rows {len(got) - got.count('short')}, {got.count('again')} of "
                                 f"{len(got)}")
            for col, text in ((col_whole, f"{{aftk:{name}.whole}}"), (col_again, f"{{aftk:{name}.found_again}}")):
                ax.text(col, yc, src.words(text), fontsize=style.SIZE["small"], ha="right", va="center",
                        color=style.INK, fontweight="bold" if bold else "normal")
    yy = top_y - len(HALVES_ROUTES) * row_h - 0.02
    for start, end, words in spans:  # which half each column is of
        ax.plot([start + 0.01, end - 0.01], [yy] * 2, color=style.SECONDARY, linewidth=style.LINE)
        for edge in (start + 0.01, end - 0.01):
            ax.plot([edge, edge], [yy, yy + 0.025], color=style.SECONDARY, linewidth=style.LINE)
        ax.text((start + end) / 2, yy - 0.025, words, fontsize=style.SIZE["small"], ha="center", va="top",
                color=style.SECONDARY)


# ---- the sheet -------------------------------------------------------------------------------------------------------


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    primers(fig, src, top=HEIGHT - 0.045, bottom=4.53, left=LEFT, right=RIGHT)
    years(fig, src, top=4.40, bottom=2.43, left=LEFT, right=3.08)
    recipe(fig, src, top=4.40, bottom=2.43, left=3.16, right=RIGHT)
    signatures(fig, src, top=2.30, bottom=0.03, left=LEFT, right=3.25)
    halves(fig, src, top=2.30, bottom=0.03, left=3.33, right=RIGHT)
    return fig
