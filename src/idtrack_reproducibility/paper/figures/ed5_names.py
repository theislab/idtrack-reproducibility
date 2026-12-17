"""Extended Data Figure 5 of the paper: names in full. What main Figure 4 summarizes, route by route.

- a, names printed with their primers, matched by each route, in four small multiples: clone-based names,
  accession-based names, names whose genes lie on the primary assembly, and every name judged by the gene id the
  paper prints beside it (`primers`);
- b, reported names of association papers that are no current approved symbol, by the year of the paper: one strip
  for each route on one axis of years, the route's share over every year beside it and the names of each year under
  the strips (`years`);
- c, the same names by what each of the recipe's five sources alone, the five tried in turn and IDTrack answer (a
  gene near the variant, a tie, a gene far from it, no gene, each counted); the papers whose every clone-based name
  gets a gene; and the names by kind of name, the three routes' shares on one axis with their values in columns
  (`recipe`, `kinds`);
- d, each held-out published signature by every route: every name matched, and its published association reproduced,
  the signatures aligned in columns; the signature whose association one name decides is banded and named; a cross
  under the column of a signature whose paper prints no coefficients (`signatures`);
- e, the signatures written with a clone-based name over both halves, aligned in columns (`halves`);
- f, the names that named several genes, matched given no release and dated from the paper's own names, and the
  releases a paper's names fit beside those a whole list fits (`reused`);
- across the foot, the key of the routes' marks, the filled triangle's among them (`draw.TRIANGLE`), on two lines.

Marks: the usual route an open diamond, the careful route a filled square, IDTrack a circle, filled where it is given
a date or a release and open where it is given none; in a, d and e another route beside the careful one (an archive of
one release, a search by hand) a filled triangle, named by its words; in b and c a source alone stands under its words
alone, as in Fig. 4. The glyphs of the signatures and their keys are drawn in the hue the rows draw them.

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
from idtrack_reproducibility.paper.figures.fig4_names import RECIPE_ROUTES, share_bar, share_ticks
from idtrack_reproducibility.paper.figures.panels import Sources

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "counter_case", "draw", "halves", "kinds", "primers", "recipe", "reused",
           "signatures", "years"]

HEIGHT = 6.69
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 6
"""The number of lettered panels (a to f)."""
HEADLINE = ("Names in full: names printed with their primers by kind, by place and by the printed gene ID; "
            "association names by year for every route, by each source of the recipe and by kind of name; each "
            "published signature by every route; the dating of a paper's few names.")
LEFT = 0.045
RIGHT = style.WIDTH - 0.05
"""The sheet's edges of drawing (inches): 0.04 in or more of margin on every side."""
INDENT = 0.16
"""Where a panel's title stands right of its letter (`draw.heading`)."""

PRIMERS = "results/experiments/sealed/uc_lncrna/scores/{label}/headline_sealed.tsv"
DATED = "results/experiments/sealed/uc_lncrna/scores/{label}/dated_sealed.tsv"
YEARS = "results/experiments/sealed/uc_gwas/scores/{label}/years_sealed.tsv"
RATES = "results/experiments/sealed/uc_gwas/scores/{label}/rates_sealed.tsv"
PAPERS = "results/experiments/sealed/uc_gwas/scores/{label}/papers_sealed.tsv"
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
"""A signature's published association is reproduced where its high-risk half has worse overall survival at a
log-rank p below this (the experiment's rule, `uc_lncrna.report.signature_counts`)."""
MARKED = ("usual", "careful", "other", "idtrack")
"""The kinds of route that carry a mark on this sheet ("other": another route beside the careful one, the filled
triangle); a route of no kind stands under its words alone, and panel c's sources alone carry no mark (`recipe`)."""


def _number(text: str | None) -> float:
    return float(text) if text not in ("", "nan", "None", None) else 0.0


def _one(rows: list[dict], what: str) -> dict:
    if len(rows) != 1:
        raise ValueError(f"{len(rows)} rows of {what}")
    return rows[0]


def _title(fig, letter: str, words: str, left: float, right: float, top: float) -> float:
    """A panel's heading (`draw.heading`), its title broken to the panel's width. Returns the height under it."""
    return D.heading(fig, letter, D.wrap(fig, words, right - left - INDENT - 0.01, "title", True, vector=True), left,
                     top, indent=INDENT)


def _grey(kind: str | None) -> str:
    """The kind whose grey fills a bar that rests on no record (`share_bar`): a route without a mark takes the grey
    of any other route."""
    return kind if kind in MARKED else "other"


def _label(ax, x: float, yc: float, words: str, kind: str | None, dated: bool, bold: bool = False,
           at: float = -11.0, sub: str | None = None) -> None:
    """A route's label left of the data point (x, yc) of `ax`: its words flush right `at` points left of the point
    and, where the route is the usual route, the careful route or IDTrack (`MARKED`), its mark between the words and
    the point; a route of another kind keeps the mark's place empty, so that every label ends on one line. `sub` is a
    second line under the words."""
    if kind in MARKED:
        D.mark(ax, x, yc, kind, dated, 3.2,
               transform=ax.transData + ScaledTranslation(-5.5 / 72, 0, ax.figure.dpi_scale_trans))
    ax.annotate(words + (f"\n{sub}" if sub else ""), (x, yc), xytext=(at, 0), textcoords="offset points", ha="right",
                va="center", fontsize=style.SIZE["small"], color=style.INK, fontweight="bold" if bold else "normal",
                annotation_clip=False, linespacing=1.05)


# ---- a: names printed with their primers -----------------------------------------------------------------------------

PRIMER_ROUTES = (  # words, kind, dated, route, what its answers rest on
    ("Ensembl’s current table", "usual", False, "exact_target", None),
    ("HGNC’s table", "usual", False, "hgnc", None),
    ("NCBI’s table", "usual", False, "ncbi", None),
    ("the archive of the stated release", "other", True, "stated", "record"),
    ("the archive a year before the paper", "other", True, "era", "record"),
    ("the newest archived table", "careful", True, "newest", "record"),
    ("by hand", "other", True, "by_hand", "record"),
    ("IDTrack, given no release", "idtrack", False, "idtrack_undated", "record"),
    ("IDTrack, dated by the paper’s names", "idtrack", True, "idtrack_self_dated", "record"))
PRIMER_MULTIPLES = (("clone-based\nnames", "primer", "kind=clone"),
                    ("accession-based\nnames", "primer", "kind=accession"),
                    ("on the primary\nassembly", "primer", "region=primary"),
                    ("by the printed\ngene ID", "printed", "all"))
"""The four sets of names of panel a: its head (the names it judges, or the standard that judges every name), the
standard as the experiment's table names it, and the stratum."""


def primers(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Small multiples of the held-out names that papers print with their primers, one for each kind of name, one
    for the names whose genes lie on the primary assembly, one for every name judged by the gene id the paper prints
    beside it, each headed by the names it judges (n, the same for every route): each route's share matched to the
    right gene from zero, with its interval and its value (the experiment's table), a tie that includes the gene
    after it as the mark of a tie and the names matched to another gene in orange under it."""
    y = _title(fig, "a", "given no release, IDTrack matches as many printed names to their gene as the newest "
               "archived table, for every kind of name and by either standard", left, right, top)
    y = _fill_key(fig, left + INDENT, y - 0.03, right, (("record", "right, by Ensembl’s gene history"),
                                                         ("grey", "right, by a current table"),
                                                         ("tie", "a tie that includes it"),
                                                         ("harm", "another gene")))
    label_w, gap = 1.66, 0.09
    width = (right - left - label_w - gap * (len(PRIMER_MULTIPLES) - 1)) / len(PRIMER_MULTIPLES)
    plot_top, base = y - 0.28, bottom + 0.13
    track = 0.66  # the share's track takes this much of a multiple's width, its printed value the rest
    n = len(PRIMER_ROUTES)
    for j, (head, truth, stratum) in enumerate(PRIMER_MULTIPLES):
        x0 = left + label_w + j * (width + gap)
        ax = place(fig, x0, base, width, plot_top - base)
        ax.set_xlim(0, 1 / track)
        ax.set_ylim(0, n)
        ax.set_axis_off()
        try:  # the names the column judges, one n for every route
            judged = {_number(row["n"]) for row in src.table(PRIMERS, fold="sealed", truth=truth, stratum=stratum)}
        except sources.Awaited:
            judged = set()
        if len(judged) == 1:
            head = f"{head}, n = {D.count(judged.pop())}"
        ax.annotate(head, (0, n), xytext=(0, 2.5), textcoords="offset points", ha="left", va="bottom",
                    fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False, linespacing=1.05)
        try:
            for i, (words, kind, dated, route, rests) in enumerate(PRIMER_ROUTES):
                yc = n - i - 0.5
                row = _one(src.table(PRIMERS, fold="sealed", truth=truth, stratum=stratum, route=route),
                           f"{PRIMERS} {truth} {stratum} {route}")
                total = _number(row["n"])
                share_bar(ax, yc, _number(row["right_share"]), _number(row["right_lo"]), _number(row["right_hi"]),
                          _number(row["wrong_share"]), _grey(kind), rests,
                          tie=_number(row["tie"]) / total if total else 0.0)
                lead = route == "idtrack_undated"  # the title's route; the dated call in plain type
                ax.text(1 / track, yc, D.percent(_number(row["right_share"])), fontsize=style.SIZE["small"],
                        ha="right", va="center", color=style.INK, fontweight="bold" if lead else "normal")
                if j == 0:
                    _label(ax, 0, yc, words, kind, dated, bold=lead)
        except sources.Awaited as e:
            D.awaiting(ax, e.what, frame=False)
            return
        share_ticks(ax, (0, 1))


def _fill_key(fig, left: float, top: float, right: float, items) -> float:
    """A key in one line, its top at (`left`, `top`) inches and its end before `right`: for each (fill, words) a small
    bar of that fill ("record": the hue of Ensembl's record; "grey": the usual route's grey; "tie": the mark of a tie
    in it; "harm": the thin orange bar of an answer on another gene) and its words. Returns the height under it."""
    lead = style.LEAD["small"]
    ax = blank(fig, left, top - lead, right - left, lead, xlim=(0, right - left), ylim=(0, lead))
    x, yc = 0.0, lead / 2
    for how, words in items:
        if how in ("record", "grey"):
            ax.add_patch(Rectangle((x, yc - 0.028), 0.12, 0.056, edgecolor="none",
                                   facecolor=style.HISTORY if how == "record" else style.ROUTE_GREY["usual"]))
        elif how == "tie":
            D.tied(ax, x, yc - 0.028, 0.12, 0.056, color=style.HISTORY)
        else:
            ax.add_patch(Rectangle((x, yc - 0.012), 0.12, 0.024, facecolor=style.HARM, edgecolor="none"))
        t = ax.text(x + 0.15, yc, words, fontsize=style.SIZE["small"], ha="left", va="center", color=style.SECONDARY)
        x += 0.15 + D.text_width(t) + 0.13
    if x - 0.13 > right - left:
        raise ValueError("the key of the fills does not fit its line")
    return top - lead


# ---- b: association names by the year of the paper, every route ------------------------------------------------------

YEAR_ROUTES = (  # words, kind, dated, route, what its answers rest on, the stated key of its share over every year
    ("HGNC’s table", "usual", False, "committee", None, "uc_gwas.committee_share"),
    ("the table of the\npaper’s release", None, True, "release_aware", "record", None),
    ("five sources\ntried in turn", "careful", True, "composite", None, "uc_gwas.recipe_share"),
    ("IDTrack, given\nthe paper’s date", "idtrack", True, "idtrack_date", "record", "uc_gwas.idtrack_share"),
    ("IDTrack, given\nno release", "idtrack", False, "idtrack_none", "record", "uc_gwas.idtrack_undated_share"),
    ("IDTrack, dated by\nthe paper’s names", "idtrack", True, "idtrack_self", "record", None))


def years(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """One strip a route, the strips on one axis of years: the share of held-out names matched to a gene within a
    megabase of its lead variant, by the year of the paper, each strip from 0 to 100% between two hairlines, with each
    year's interval, and the route's share over every year as a dashed line, its value beside the strip (the stated
    key where one holds it, else the experiment's table that the line is drawn from); under the strips the names of
    each year, to scale."""
    y = _title(fig, "b", "IDTrack matches names of every year alike; HGNC’s table, fewer over time", left, right,
               top)
    label_w, tick_w, value_w = 0.96, 0.28, 0.38
    x0 = left + label_w + tick_w
    width = right - x0 - value_w
    names_h, axis_h, head_h = 0.13, 0.15, 0.14
    grid_top, grid_bottom = y - head_h, bottom + names_h + 0.03 + axis_h
    pitch = (grid_top - grid_bottom) / len(YEAR_ROUTES)
    tall = pitch - 0.045
    heads = blank(fig, left, grid_top, right - left, head_h, xlim=(0, right - left), ylim=(0, head_h))
    heads.text(x0 - left + width, 0.03, "matched near its lead variant", fontsize=style.SIZE["small"], ha="right",
               va="bottom", color=style.SECONDARY)
    heads.text(right - left, 0.03, "all years", fontsize=style.SIZE["small"], ha="right", va="bottom",
               color=style.SECONDARY)
    first = last = None
    counts: dict[int, float] = {}
    for k, (words, kind, dated, route, rests, key) in enumerate(YEAR_ROUTES):
        y0 = grid_top - (k + 1) * pitch + 0.0225
        ax = place(fig, x0, y0, width, tall)
        ax.set_ylim(0, 1.0)
        ax.set_axis_off()
        bold = kind == "idtrack"
        # the route's words and its mark, left of the room of the strip's scale
        ax.annotate(words, (0, 0.5), xycoords=("axes fraction", "data"), xytext=(-tick_w * 72 - 9.0, 0),
                    textcoords="offset points", ha="right", va="center", fontsize=style.SIZE["small"],
                    color=style.INK, fontweight="bold" if bold else "normal", annotation_clip=False,
                    linespacing=1.05)
        if kind in MARKED:
            D.mark(ax, 0, 0.5, kind, dated, 3.2, transform=ax.get_yaxis_transform() + ScaledTranslation(
                -tick_w - 4.0 / 72, 0, fig.dpi_scale_trans))
        try:
            rows = sorted(src.table(YEARS, route=route, truth="right_1mb", scope="sealed"),
                          key=lambda row: int(row["year"]))
            over = _one(src.table(RATES, route=route, scope="sealed", subset="changed"), f"{RATES} {route}")
        except sources.Awaited as e:
            D.awaiting(ax, e.what, frame=False)
            continue
        xs = [int(row["year"]) for row in rows]
        first, last = min(xs), max(xs)
        counts = {int(row["year"]): _number(row["units"]) for row in rows}
        share = _number(over["right_1mb_share"])
        ax.set_xlim(first - 0.6, last + 0.6)
        for level in (0.0, 1.0):  # the strip's own 0 and 100%
            ax.plot([first - 0.6, last + 0.6], [level] * 2, color=style.HAIRLINE, linewidth=style.LINE, zorder=0,
                    clip_on=False)
        ax.plot([first - 0.6, last + 0.6], [share, share], color=style.SECONDARY, linewidth=style.LINE, zorder=1,
                dashes=(2.0, 1.6))
        ys = [_number(row["share"]) for row in rows]
        low, high = [_number(row["lo"]) for row in rows], [_number(row["hi"]) for row in rows]
        if kind in MARKED:  # a route's mark in its grey, never a hue
            D.series(ax, xs, ys, kind, dated, low=low, high=high, size=2.0,
                     weight="focus" if kind == "idtrack" else "context")
        else:  # a route without a mark: its line and its intervals
            ax.plot(xs, ys, color=style.MUTED, linewidth=style.THREAD["context"], zorder=3, solid_capstyle="round")
            for x, a, b in zip(xs, low, high):
                ax.plot([x, x], [a, b], color=style.MUTED, linewidth=style.LINE, zorder=2, solid_capstyle="butt")
        for artist in ax.lines:
            artist.set_clip_on(False)
        value = src.words(f"{{valc:{key}}}%", bare="") if key else D.percent(share, 1)
        ax.annotate(value, (1, 0.5), xycoords="axes fraction", xytext=(value_w * 72, 0), textcoords="offset points",
                    ha="right", va="center", fontsize=style.SIZE["small"], color=style.INK,
                    fontweight="bold" if bold else "normal", annotation_clip=False)
        if k == 0:  # the strips' scale, written once
            for level, words_, va in ((1.0, D.percent(1.0), "top"), (0.0, "0", "bottom")):
                ax.annotate(words_, (0, level), xycoords=("axes fraction", "data"), xytext=(-2.5, 0),
                            textcoords="offset points", ha="right", va=va, fontsize=style.SIZE["small"],
                            color=style.SECONDARY, annotation_clip=False)
        if k == len(YEAR_ROUTES) - 1:  # the years, under the last strip
            for t in (2008, 2014, 2020):
                if first <= t <= last:
                    ax.plot([t, t], [0, -0.07], color=style.SECONDARY, linewidth=style.LINE, clip_on=False)
                    ax.annotate(str(t), (t, 0), xytext=(0, -3.5), textcoords="offset points", ha="center", va="top",
                                fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
    if not counts:
        return
    # the names of each year, to scale, under the years: what each year's point rests on
    ax = blank(fig, x0, bottom, width, names_h, xlim=(first - 0.6, last + 0.6), ylim=(0, max(counts.values())))
    for year, units in counts.items():
        ax.add_patch(Rectangle((year - 0.36, 0), 0.72, units, facecolor=style.MUTED, edgecolor="none"))
    stated = src.raw("uc_gwas.names")
    words = (src.words("{uc_gwas.names} names, by year") if stated and float(stated) == sum(counts.values())
             else "names of each year")
    ax.annotate(words, (0, 0), xycoords="axes fraction", xytext=(-4.0, 0), textcoords="offset points", ha="right",
                va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)


# ---- c: the recipe's sources, each alone and tried in turn; the names by kind ----------------------------------------

OUTCOMES = (("right_1mb", "near", 0.32), ("tie", "a tie", 0.26), ("far", "far", 0.24), ("none", "no gene", 0.38))
"""The outcomes panel c counts, in the order of its columns: the column of the experiment's table, its head and the
column's width (inches), each number flush right in its own."""
REST_C = "the rest: off the primary assembly"
"""The words over panel c's labels that name its one outcome without a column (the experiment's `no_place`: no gene
answered on the primary assembly), so that the columns and the rest make a row's names."""
SOURCES = {"ensembl_id": "an Ensembl gene ID", "committee": "HGNC’s table", "loc_ncbi": "NCBI’s history",
           "release_aware": "the paper’s release", "archive_nearest": "the nearest archive",
           "composite": "the five in turn", "idtrack_date": "IDTrack"}
"""The words of panel c's rows, by the route of `RECIPE_ROUTES`: each of the recipe's sources, the five tried in turn
and IDTrack, given the paper's date."""
KINDS = (("clone-based", "clone"), ("accessions", "accession"), ("cDNA names", "cdna"), ("NCBI placeholders", "loc"))
"""The kinds of name of panel c: its words and the experiment's name of it."""
KIND_ROUTES = (("usual", False, "committee"), ("careful", True, "composite"), ("idtrack", True, "idtrack_date"))
"""The routes of the names by kind, in the order of their columns: the kind of mark, its fill and the route (HGNC's
table, the five sources tried in turn, IDTrack given the paper's date: the marks of the rows over them)."""
LABEL_C = 1.08
"""The room (inches) of panel c's labels, from the panel's left edge to its one axis of shares: the order the recipe
tries a source in, the row's words and its mark."""
WORDS_C = 0.11
"""Where the words of a row of panel c begin, right of the panel's left edge (inches)."""


def _left(ax, y: float, words: str, at: float, **kw) -> None:
    """Words of panel c flush left `at` inches right of the panel's left edge, at height `y` of the axis of shares."""
    kw.setdefault("color", style.INK)
    ax.annotate(words, (0, y), xytext=((at - LABEL_C) * 72, 0), textcoords="offset points", ha="left", va="center",
                fontsize=style.SIZE["small"], annotation_clip=False, **kw)


def recipe(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The held-out association names by what each route answers, a route a row (the recipe's five sources alone,
    numbered in the order the recipe tries them, the five tried in turn, IDTrack), its words in a column of their
    own: the names matched to a gene within a megabase of their lead variant as a bar from zero with its interval,
    filled by what the answers rest on, and the names matched to a gene far from the variant in orange under it;
    beside the bar each outcome counted (the experiment's table: near; a tie, an answer of several genes; far; no
    gene; a route's few answers off the primary assembly are no column). Under the rows, the papers whose every
    clone-based name is matched, and the same names by kind of name on the rows' own axis (`kinds`)."""
    y = _title(fig, "c", "each source alone falls below the five tried in turn and below IDTrack", left, right, top)
    columns_w = sum(width for *_, width in OUTCOMES)
    x0 = left + LABEL_C
    bar_w = right - x0 - columns_w
    n = len(RECIPE_ROUTES)
    kinds_h = 0.115 * len(KINDS) + 0.27  # the names by kind, with their head and the axis's numbers
    papers_h = 0.25
    rows_bottom = bottom + kinds_h + papers_h + 0.09
    ax = place(fig, x0, rows_bottom, bar_w, y - 0.14 - rows_bottom)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, n)
    ax.set_axis_off()
    ends, at = [], 0.0
    for *_, width in OUTCOMES:
        at += width
        ends.append(at * 72)
    try:
        for i, (step, _, _, kind, dated, route, rests, _) in enumerate(RECIPE_ROUTES):
            yc = n - i - 0.5
            row = _one(src.table(RATES, route=route, scope="sealed", subset="changed"), f"{RATES} {route}")
            share_bar(ax, yc, _number(row["right_1mb_share"]), _number(row["right_1mb_lo"]),
                      _number(row["right_1mb_hi"]), _number(row["far_share"]), _grey(kind), rests, h=0.4)
            bold = kind == "idtrack"
            _left(ax, yc, SOURCES[route], WORDS_C, fontweight="bold" if bold else "normal")
            if kind in MARKED and kind != "other":  # a source alone is told by its number and words, as in Fig. 4c
                D.mark(ax, 0, yc, kind, dated, 3.2,
                       transform=ax.transData + ScaledTranslation(-5.5 / 72, 0, fig.dpi_scale_trans))
            if step:  # the order the recipe tries the source in, a plain number in grey at the head of its row
                _left(ax, yc, str(step), 0.01, color=style.SECONDARY)
            for (column, _, _), end in zip(OUTCOMES, ends):
                ax.annotate(D.count(int(row[column])), (1, yc), xytext=(end, 0), textcoords="offset points",
                            ha="right", va="center", fontsize=style.SIZE["small"], color=style.INK,
                            fontweight="bold" if bold else "normal", annotation_clip=False)
            if step is None and i and RECIPE_ROUTES[i - 1][0]:  # a hairline between the sources and what tries them
                ax.plot([-LABEL_C / bar_w, 1 + columns_w / bar_w], [yc + 0.5] * 2, color=style.HAIRLINE,
                        linewidth=style.LINE, clip_on=False, zorder=0)
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    for (_, head, _), end in zip(OUTCOMES, ends):
        ax.annotate(head, (1, n), xytext=(end, 2.0), textcoords="offset points", ha="right", va="bottom",
                    fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
    # the one outcome with no column, so that a row's columns and this make its names: a gene off the primary assembly
    ax.annotate(REST_C, (0, n), xytext=((WORDS_C - LABEL_C) * 72, 2.0), textcoords="offset points", ha="left",
                va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
    ax.plot([0, 1], [0, 0], color=style.SECONDARY, linewidth=style.LINE, clip_on=False, zorder=3)
    _papers(fig, src, bottom + kinds_h + 0.04, left, right, papers_h)
    kinds(fig, src, bottom, left, right, x0, bar_w, kinds_h)


def _papers(fig, src: Sources, bottom: float, left: float, right: float, height: float) -> None:
    """The papers whose every clone-based name gets a gene (an answer of one gene or several, placed or not: the
    experiment's `every_unit_answered`), by IDTrack and by HGNC's table, as two lines of words with the routes' marks
    (stated keys; the experiment's table of papers holds the same counts)."""
    ax = blank(fig, left, bottom, right - left, height, xlim=(0, right - left), ylim=(0, height))
    try:
        papers = int(src.table(PAPERS, route="idtrack_date", scope="sealed", subset="changed_kind_clone")[0]["papers"])
        got = {route: int(src.table(PAPERS, route=route, scope="sealed", subset="changed_kind_clone")[0][
            "every_unit_answered"]) for route in ("idtrack_date", "committee")}
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    stated = [src.raw(key) for key in ("uc_gwas.papers_clone_based", "uc_gwas.papers_all_read_idtrack",
                                       "uc_gwas.papers_all_read_today")]
    if None not in stated and [int(v) for v in stated] != [papers, got["idtrack_date"], got["committee"]]:
        raise ValueError(f"the papers drawn {papers, got} are not those the stated keys count {stated}")
    lead = style.LEAD["small"]
    ax.text(0.01, height - lead / 2, "papers whose every clone-based name gets a gene:", fontsize=style.SIZE["small"],
            ha="left", va="center", color=style.INK, fontweight="bold")
    x, yc = WORDS_C, height - 1.5 * lead - 0.01
    for kind, dated, words in (("idtrack", True, "IDTrack, {uc_gwas.papers_all_read_idtrack} of "
                                "{uc_gwas.papers_clone_based}"),
                               ("usual", False, "HGNC’s table, {uc_gwas.papers_all_read_today}")):
        D.mark(ax, x + 0.03, yc, kind, dated, 3.2)
        t = ax.text(x + 0.1, yc, src.words(words, bare=words.split(",")[0]), fontsize=style.SIZE["small"],
                    ha="left", va="center", color=style.INK, fontweight="bold" if kind == "idtrack" else "normal")
        x += 0.1 + D.text_width(t) + 0.16


def kinds(fig, src: Sources, bottom: float, left: float, right: float, x0: float, width: float,
          height: float) -> None:
    """The same names by kind of name, a kind a row on the axis of shares of the rows over it (from `x0`, `width`
    inches wide): the three routes' marks at their shares, the names of the kind counted and each route's share in a
    column of its own under its mark. Every number is a row of the table of analyses made after the opening."""
    n = len(KINDS)
    row_h = 0.115
    base = bottom + 0.14
    ax = place(fig, x0, base, width, n * row_h)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, n)
    ax.set_axis_off()
    room = right - x0 - width
    names_w = 0.27
    column = (room - names_w) / len(KIND_ROUTES)
    ends = [(names_w + (j + 1) * column) * 72 for j in range(len(KIND_ROUTES))]
    names_end = names_w * 72
    head_y = n + 0.55
    _left(ax, head_y, "by kind of name", 0.01, fontweight="bold")
    ax.annotate("names", (1, head_y), xytext=(names_end, 0), textcoords="offset points", ha="right", va="center",
                fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
    for (kind, dated, _), end in zip(KIND_ROUTES, ends):
        D.mark(ax, 1, head_y, kind, dated, 3.2,
               transform=ax.transData + ScaledTranslation(end / 72 - 0.12, 0, fig.dpi_scale_trans))
    for i, (words, kind_) in enumerate(KINDS):
        yc = n - i - 0.5
        _left(ax, yc, words, WORDS_C)
        ax.annotate(src.words(f"{{aftn:after.uc_gwas.{kind_}.idtrack_date}}"), (1, yc), xytext=(names_end, 0),
                    textcoords="offset points", ha="right", va="center", fontsize=style.SIZE["small"],
                    color=style.SECONDARY, annotation_clip=False)
        got = [src.after(f"after.uc_gwas.{kind_}.{route}") for *_, route in KIND_ROUTES]
        ax.plot([min(g.value for g in got), max(g.value for g in got)], [yc, yc], color=style.HAIRLINE,
                linewidth=style.LINE, zorder=1)
        for j, ((kind, dated, route), g, end) in enumerate(zip(KIND_ROUTES, got, ends)):
            D.mark(ax, g.value, yc, kind, dated, 3.0, z=4 + j)
            text = src.words(f"{{aft:after.uc_gwas.{kind_}.{route}}}")
            if text.endswith("%") and "." not in text:  # one decimal, as its neighbours print
                text = f"{100 * g.value:.1f}%"
            ax.annotate(text, (1, yc), xytext=(end, 0), textcoords="offset points", ha="right", va="center",
                        fontsize=style.SIZE["small"], color=style.INK,
                        fontweight="bold" if kind == "idtrack" else "normal", annotation_clip=False)
    ax.plot([0, 1], [0, 0], color=style.SECONDARY, linewidth=style.LINE, clip_on=False, zorder=3)
    for t in (0, 1):
        ax.plot([t, t], [0, -0.2], color=style.SECONDARY, linewidth=style.LINE, clip_on=False)
    # the one axis of the bars over it and of these marks, named once under it
    ax.annotate("share near the variant, 0 to 100%", (1, 0), xytext=(0, -3.5), textcoords="offset points",
                ha="right", va="top", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)


# ---- d, e: published signatures, one column a signature --------------------------------------------------------------


def _signature(ax, x: float, y: float, state: str, color: str, size: float = 3.0) -> None:
    """One published signature as a glyph at (x, y) of a blank axis in inches, `size` points wide: "again", every
    name matched and its published association reproduced (a filled square); "whole", every name matched (an outlined
    square); "short", not every name matched (a small square of the light grey)."""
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
    """The published association reproduced: the high-risk half has worse overall survival (hazard ratio of the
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
    ("archive of the stated release", "other", True, "stated", style.HISTORY),
    ("archive a year before the paper", "other", True, "era", style.HISTORY),
    ("newest archived table", "careful", True, "newest", style.HISTORY),
    ("by hand", "other", True, "by_hand", style.HISTORY),
    ("stated release, else by hand", "other", True, "release_aware", style.HISTORY),
    ("IDTrack, given no release", "idtrack", False, "idtrack_undated", style.HISTORY),
    ("IDTrack, no inferred links", "idtrack", False, "idtrack_recorded", style.HISTORY),
    ("IDTrack, dated by its names", "idtrack", True, "idtrack_self_dated", style.HISTORY),
    ("IDTrack, at the stated release", "idtrack", True, "idtrack_given", style.HISTORY))


def counter_case(units: list[str], rows: dict) -> tuple[str, str, str | None, str | None, str | None] | None:
    """The held-out signature of which IDTrack matches every name both without a release and dated from the paper's own
    names, and whose published association only the dated reading reproduces: (unit, its cohort, the one name the two
    readings give to different genes, the gene given no release, the gene at the date of the paper's names); the last
    three None where the two readings differ in no single name."""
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
                return unit, dated["project"], *moved[0]
        return unit, dated["project"], None, None, None
    return None


def _counter_case(units: list[str], rows: dict) -> tuple[str, str] | None:
    """`counter_case` in the words written under the matrix: (unit, words)."""
    case = counter_case(units, rows)
    if case is None:
        return None
    unit, project, term, x, y = case
    if term:
        return unit, (f"banded ({project}): given no release, {term} is matched to {x}; dated by its paper’s "
                      f"names, to {y}, and the association is reproduced")
    return unit, (f"banded ({project}): its association is reproduced only where its names are\n"
                  f"matched at the date of the paper’s names")


def signatures(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """A matrix of the held-out published signatures (columns, the two groups apart) by every route (rows): in each
    cell the signature's glyph, every name matched (outlined) or with its published association reproduced (filled),
    in the hue of what the route's answers rest on; the signature of which IDTrack matches every name with no release
    given and whose association it reproduces only when the paper's own names date it is banded and named under the
    matrix. The key of the glyphs draws them in the hue of Ensembl's record, as most rows do; a signature whose paper
    prints no coefficients has a cross under its column, keyed in words (never a route's mark)."""
    y = _title(fig, "d", src.words(
        "IDTrack matches every name in {uc_lncrna.signatures_idtrack} of {uc_lncrna.signatures} signatures with a "
        "clone-based name; the matrix’s own names, in {uc_lncrna.signatures_usual}",
        bare="each held-out signature by every route"), left, right, top)
    h = y - bottom - 0.02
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
    label_w, group_gap = 1.5, 0.09
    pitch = (right - left - label_w - 0.05 - group_gap - 0.01) / len(chosen)
    note_h = (0.03 + style.LEAD["small"] * 3) if case else 0.0
    xs, x = {}, label_w + 0.05
    heads = []
    for group, words in (("clone", "clone-based"), (WITHOUT, "other names")):
        start = x
        for u in groups[group]:
            xs[u] = x + pitch / 2
            x += pitch
        heads.append((start, x, words))
        x += group_gap
    top_y = h - 0.42
    row_h = (top_y - note_h - 0.1) / len(SIGNATURE_ROUTES)
    for start, end, words in heads:  # the groups' heads over their columns, and each column's cohort
        ax.text(start, h - 0.005, words, fontsize=style.SIZE["small"], ha="left", va="top", color=style.SECONDARY)
        ax.plot([start, end - 0.01], [h - 0.12] * 2, color=style.HAIRLINE, linewidth=style.LINE)
    for u, cx in xs.items():
        ax.text(cx, top_y + 0.02, chosen[u]["project"], fontsize=style.SIZE["small"], ha="center", va="bottom",
                rotation=90, color=style.SECONDARY)
    if case:
        cx = xs[case[0]]
        ax.add_patch(Rectangle((cx - pitch / 2, top_y - len(SIGNATURE_ROUTES) * row_h - 0.01), pitch,
                               len(SIGNATURE_ROUTES) * row_h + 0.29, facecolor=style.BAND, edgecolor="none",
                               zorder=0))
    for i, (words, kind, dated, route, color) in enumerate(SIGNATURE_ROUTES):
        yc = top_y - (i + 0.5) * row_h
        bold = route == "idtrack_undated"
        ax.text(label_w - 0.1, yc, words, fontsize=style.SIZE["small"], ha="right", va="center", color=style.INK,
                fontweight="bold" if bold else "normal")
        if kind in MARKED:
            D.mark(ax, label_w - 0.04, yc, kind, dated, 3.0)
        for u, cx in xs.items():
            _signature(ax, cx, yc, states[(u, route)], color, size=4.2)
    yy = top_y - len(SIGNATURE_ROUTES) * row_h - 0.04
    unscored = [u for u in xs if chosen[u].get("unscored")]
    for u in unscored:  # a signature whose paper prints no coefficients: every name matched, no score computed
        _cross(ax, xs[u], yy)
    # the key of the glyphs, in the room over the routes' labels, in the hue most rows draw them in
    key = [("whole", "every name matched"), ("again", "association reproduced"),
           ("short", "not every name matched")]
    ky, step = h - 0.06, style.LEAD["small"]
    for k, (state, words) in enumerate(key):
        _signature(ax, 0.03, ky - k * step, state, style.HISTORY, size=3.9)
        ax.text(0.09, ky - k * step, words, fontsize=style.SIZE["small"], ha="left", va="center",
                color=style.SECONDARY)
    if unscored:
        _cross(ax, 0.03, ky - len(key) * step)
        ax.text(0.09, ky - len(key) * step, "no coefficients printed", fontsize=style.SIZE["small"], ha="left",
                va="center", color=style.SECONDARY)
    if case:
        words = case[1]
        if max(D.measure(fig, line, "small", vector=True) for line in words.split("\n")) > right - left:
            words = D.wrap(fig, words.replace("\n", " "), right - left, "small", vector=True)
        ax.text(0.0, note_h - 0.02, words, fontsize=style.SIZE["small"], ha="left", va="top", color=style.INK,
                linespacing=1.12)


def _cross(ax, x: float, y: float) -> None:
    """The mark under a signature's column whose paper prints no coefficients: a small cross, a mark no route uses
    (the open circle is IDTrack given no release)."""
    ax.plot([x], [y], marker="x", markersize=2.6, markeredgecolor=style.SECONDARY, markeredgewidth=0.6,
            linestyle="none")


HALVES_ROUTES = (  # words, kind, dated, route, the hue of what its answers rest on, the row of the table after the
    # opening that counts it (None: no row counts it; its glyphs are drawn, no number)
    ("own names", "usual", False, "exact_v36", style.ROUTE_GREY["usual"], None),
    ("newest archive", "careful", True, "newest", style.HISTORY, "newest"),
    ("by hand", "other", True, "by_hand", style.HISTORY, "by_hand"),
    ("IDTrack", "idtrack", False, "idtrack_undated", style.HISTORY, "idtrack_undated"))


def halves(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The published signatures written with a clone-based name of both halves, one column each, aligned across the
    routes; beside them two counts, each under the glyph it counts (every name matched; the published association
    reproduced; the glyphs in the hue most rows draw them in), rows of the table of analyses made after the
    opening."""
    y = _title(fig, "e", src.words(
        "IDTrack matches every name in {aftk:after.uc_lncrna.signatures_both.idtrack_undated.whole} of "
        "{aftn:after.uc_lncrna.signatures_both.idtrack_undated.whole} signatures",
        bare="signatures written with a clone-based name, both halves"), left, right, top)
    h = y - bottom - 0.02
    ax = blank(fig, left, bottom, right - left, h, xlim=(0, right - left), ylim=(0, h))
    try:
        open_ = {(r["unit"], r["route"]): r for r in src.table(HEADLINE_OPEN, fold="open")}
        sealed = {(r["unit"], r["route"]): r for r in src.table(HEADLINE_SEALED, fold="sealed")}
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    halves_ = []
    for words, rows in (("open", open_), ("held-out", sealed)):
        units = sorted({u for (u, route), r in rows.items() if route == "idtrack_undated" and r["stratum"] != WITHOUT})
        halves_.append((words, units, rows))
    label_w, gap, count_w = 0.8, 0.06, 0.16
    col_whole, col_again = right - left - count_w - 0.01, right - left - 0.01
    count = sum(len(units) for _, units, _ in halves_)
    pitch = (col_whole - count_w + 0.02 - label_w - gap) / count
    xs, x, spans = [], label_w, []
    for words, units, rows in halves_:
        start = x
        for u in units:
            xs.append((u, rows, x + pitch / 2))
            x += pitch
        spans.append((start, x, words))
        x += gap
    foot_h, head_h = 0.16, 0.1
    row_h = (h - head_h - foot_h) / len(HALVES_ROUTES)
    top_y = h - head_h
    for col, state in ((col_whole, "whole"), (col_again, "again")):  # each count under the glyph it counts
        _signature(ax, col - 0.05, top_y + 0.04, state, style.HISTORY, size=3.9)
    for i, (words, kind, dated, route, color, after) in enumerate(HALVES_ROUTES):
        yc = top_y - (i + 0.5) * row_h
        bold = kind == "idtrack"
        ax.text(label_w - 0.12, yc, words, fontsize=style.SIZE["small"], ha="right", va="center", color=style.INK,
                fontweight="bold" if bold else "normal")
        if kind in MARKED:
            D.mark(ax, label_w - 0.06, yc, kind, dated, 3.0)
        got = []
        for u, rows, cx in xs:
            state = _state(rows.get((u, route)))
            got.append(state)
            _signature(ax, cx, yc, state, color, size=min(3.9, pitch * 72 - 0.5))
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
    yy = foot_h - 0.035
    for start, end, words in spans:  # which half each column is of
        ax.plot([start + 0.01, end - 0.01], [yy] * 2, color=style.SECONDARY, linewidth=style.LINE)
        for edge in (start + 0.01, end - 0.01):
            ax.plot([edge, edge], [yy, yy + 0.025], color=style.SECONDARY, linewidth=style.LINE)
        ax.text((start + end) / 2, yy - 0.015, words, fontsize=style.SIZE["small"], ha="center", va="top",
                color=style.SECONDARY)
    ax.text(label_w - 0.12, yy - 0.015, "half", fontsize=style.SIZE["small"], ha="right", va="top",
            color=style.SECONDARY)


# ---- f: what a paper's few names can tell ----------------------------------------------------------------------------

BAND = "after.uc_lncrna.band_width_median"
"""The row of the table of analyses made after the opening that holds the median width, in releases, of the range a
paper's names date to."""
WHOLE_LIST = 2.0
"""The releases a whole list fits, drawn at its widest: one or two."""


def _segment(ax, x: float, y: float, width: float, height: float, how: str) -> None:
    """A part of a bar of names from (x, y): matched to the primers' gene on Ensembl's record (blue), a tie that
    includes the primers' gene (the mark of a tie, `draw.tied`: the box open, its lower left half filled), another
    gene (orange)."""
    if how == "tie":
        D.tied(ax, x, y, width, height, color=style.HISTORY, z=3)
        return
    ax.add_patch(Rectangle((x, y), width, height, facecolor={"right": style.HISTORY, "another": style.EVENT}[how],
                           edgecolor="none", zorder=3))


def reused(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The held-out names that named several genes, matched with no release given and dated from the paper's own
    names: each call a bar of the names, its parts the names matched to the primers' gene, the ties that include it
    and the names matched to another gene, each part counted over it; over them why a paper's names date loosely:
    the releases they fit (the median width of the range a paper's names date to, which the title states) beside the
    one or two releases a whole list fits, as two bars on one scale of releases. The width and the counts of ties and
    of names matched to another gene are rows of the table of analyses made after the opening."""
    y = _title(fig, "f", src.words("a paper’s few names fit {aft:" + BAND + "} releases",
                                   bare="a paper’s few names date loosely"), left, right, top)
    h = y - bottom - 0.01
    w = right - left
    ax = blank(fig, left, bottom, w, h, xlim=(0, w), ylim=(0, h))
    try:
        row = src.table(DATED, fold="sealed", truth="primer", lines="reused")[0]
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    calls = (("given no\nrelease", "idtrack", False, (
                  ("right", int(row["undated_right"]), "{uc_lncrna.primers_reused_undated_right}"),
                  ("another", int(row["undated_wrong"]), "{aftk:after.uc_lncrna.reused_undated_another}"))),
             ("dated by\nits names", "idtrack", True, (
                  ("right", int(row["dated_right"]), "{uc_lncrna.primers_reused_dated_right}"),
                  ("tie", int(row["dated_tie"]), "{aftk:after.uc_lncrna.reused_dated_tie}"),
                  ("another", int(row["dated_wrong"]), "{aftk:after.uc_lncrna.reused_dated_another}"))))
    lead = style.LEAD["small"]
    # why the paper's own names date loosely: the releases they fit, beside those a whole list fits
    yy = h
    if BAND in src.after_rows:
        median = src.after(BAND).value
        bars = (("a paper’s names", median, src.words(f"{{aft:{BAND}}}"), style.MUTED),
                ("a whole list", WHOLE_LIST, "1 or 2", style.INK))  # one or two releases: drawn at its widest
        bx = max(D.measure(fig, words, "small") for words, *_ in bars) + 0.06
        room = w - bx - D.measure(fig, bars[0][2], "small") - 0.06
        unit = room / max(length for _, length, _, _ in bars)
        for k, (words, length, value, face) in enumerate(bars):
            yc = yy - lead / 2 - k * lead
            ax.text(0, yc, words, fontsize=style.SIZE["small"], ha="left", va="center", color=style.INK)
            ax.add_patch(Rectangle((bx, yc - 0.026), length * unit, 0.052, facecolor=face, edgecolor="none",
                                   zorder=2))
            ax.text(bx + length * unit + 0.04, yc, value, fontsize=style.SIZE["small"], ha="left", va="center",
                    color=style.INK)
        yy -= 2 * lead + 0.05
    # the names that named several genes, by each call
    label_w = 0.62
    bar_w = w - label_w - 0.02
    ax.text(0, yy, src.words("{uc_lncrna.primers_reused_names} names that named several genes:",
                             bare="names that named several genes:"), fontsize=style.SIZE["small"], ha="left",
            va="top", color=style.INK, fontweight="bold")
    yy -= lead
    for words, kind, dated, parts in calls:
        total = sum(count for _, count, _ in parts)
        yb = yy - lead - 0.08  # the bar's foot, under the line of its counts
        D.mark(ax, label_w - 0.05, yb + 0.04, kind, dated, 3.2)
        ax.text(label_w - 0.11, yb + 0.055, words, fontsize=style.SIZE["small"], ha="right", va="center",
                color=style.INK, linespacing=1.0)
        x = label_w
        for how, count, text in parts:
            wide = bar_w * count / total
            _segment(ax, x, yb, wide - 0.012, 0.08, how)
            ax.text(x + (wide - 0.012) / 2, yb + 0.09, src.words(text), fontsize=style.SIZE["small"], ha="center",
                    va="bottom", color=style.INK)
            x += wide
        yy = yb - 0.035
    # the key of the bars' parts
    x, yc = 0.0, yy - lead / 2
    for how, words in (("right", "the primers’ gene"), ("another", "another gene")):
        _segment(ax, x, yc - 0.03, 0.1, 0.06, how)
        t = ax.text(x + 0.13, yc, words, fontsize=style.SIZE["small"], ha="left", va="center", color=style.SECONDARY)
        x += 0.13 + D.text_width(t) + 0.1
    yc -= lead
    _segment(ax, 0.0, yc - 0.03, 0.1, 0.06, "tie")
    ax.text(0.13, yc, "a tie that includes the primers’ gene", fontsize=style.SIZE["small"], ha="left", va="center",
            color=style.SECONDARY)


# ---- the sheet -------------------------------------------------------------------------------------------------------


@style.printed
def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner), set in the sizes of print;
    the key of the routes' marks across its foot."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    foot = D.marks_key(fig, 0.02, (("usual", False, "the usual route"), ("careful", True, "the careful route"),
                                   ("other", True, D.TRIANGLE[True]), ("idtrack", True, D.CALLED[True]),
                                   ("idtrack", False, D.CALLED[False])), LEFT + 0.03) + 0.03
    split, column = 2.38, 3.29
    primers(fig, src, top=HEIGHT - 0.04, bottom=4.93, left=LEFT, right=RIGHT)
    years(fig, src, top=4.86, bottom=2.66, left=LEFT, right=split)
    recipe(fig, src, top=4.86, bottom=2.66, left=split + 0.1, right=RIGHT)
    signatures(fig, src, top=2.57, bottom=foot, left=LEFT, right=column - 0.08)
    halves(fig, src, top=2.57, bottom=1.62, left=column, right=RIGHT)
    reused(fig, src, top=1.55, bottom=foot, left=column, right=RIGHT)
    return fig
