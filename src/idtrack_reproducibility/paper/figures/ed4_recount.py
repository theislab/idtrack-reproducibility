"""Extended Data Figure 4 of the paper: the same reads counted again, in every library and every pair of releases.

It carries what the recount's panel of Fig. 3 summarizes, library by library and release by release, the genes whose
id is kept while their molecules moved (one of them is the third case of Fig. 3a), and what a join by name loses in
the units of an analysis:

- a, human, every counted release joined to the target: each route's molecules not on the right gene and on another
  gene, pooled over the human libraries, and IDTrack minus the walk of both tiers with its interval (`by_release`);
- b, the same for mouse (`by_release`);
- between them and the libraries, the key of the sheet's marks (`marks_key`);
- c, every library and each organism's pool, within one assembly and across its change: each route's molecules not
  on the right gene (`libraries`);
- d, on the same libraries: genes whose id the later release keeps while their molecules moved to another id, the
  molecules the walk of both tiers and IDTrack put on another gene (`kept_id`);
- e, such genes as cases: the locus of one of them at two releases with each route's verdict, the detected genes of
  one library that a join by gene id puts on another gene, and IDTrack's answers for such genes over the nine human
  libraries (`kept_cases`);
- f, the second rule of assignment (half the read in the gene's span) beside the first (half in its exons)
  (`second_rule`);
- g, retired ids where Ensembl's record ends, by the class of their place on the newer assembly (`retired`);
- h, in the units of an analysis: the cluster markers and the detected genes of one library that a join by name
  loses (`in_units`).

Marks: the join by gene id an open triangle; the walk by hand of both tiers of Ensembl's record (its gene history,
then its events of transcripts and translations: the careful route) a filled square; in panel f the overlap of gene
models, another route named there, a filled triangle; IDTrack a filled circle, given the older release of each pair;
the best any relabeling can reach a dashed line or a short upright stroke. Orange is
a molecule, a gene or an id on another gene. The sheet is set in the sizes of print (`style.printed`).

Source: the experiment `recount` (the standard: the same reads counted at both releases; docs/experiments/recount.md),
the stored case of the locus (`cases_fig2.json`) and the table of analyses made after the held-out half was opened.
Every share is the held-out half's; the comparators'
rows are in the published intervals, IDTrack's in their sealed twins.
"""
from __future__ import annotations

from collections import defaultdict
from pathlib import Path

from matplotlib.patches import Rectangle

from idtrack_reproducibility.paper import cases as C
from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper.figures import blank, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources
from idtrack_reproducibility.target import TARGET

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "draw"]

HEIGHT = 6.69
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 8
"""The number of lettered panels."""
HEADLINE = ("Counted again, every library: molecules on the right gene and on another gene by route, the genes whose "
            "ID is kept while their molecules moved, the second rule of assignment, retired IDs by their place, and "
            "the markers and genes a join by name loses.")

INTERVALS = "results/experiments/recount/tables/{label}/intervals.tsv"
INTERVALS_HELD = "results/experiments/sealed/recount/tables/{label}/intervals_sealed.tsv"
PAIRED_HELD = "results/experiments/sealed/recount/tables/{label}/intervals_paired_sealed.tsv"
RETIRED = "results/experiments/sealed/recount/retired/{label}/homo_sapiens_by_place_class_sealed.tsv"
SCORES = f"results/experiments/recount/truth/pbmc_1k_v3/exon50/93_{TARGET}/scores_{{label}}.tsv"
"""The scores of the one library of Fig. 3, release 93 joined to the target: its row of the cluster markers."""

HUMAN = ("pbmc_1k_v3", "500_PBMC_3p_LT_Chromium_X", "pbmc3k", "pbmc_10k_v3", "human_brain_3k",
         "10k_PBMC_3p_nextgem_Chromium_X", "5k_pbmc_v3", "pbmc_10k_protein_v3", "5k_pbmc_protein_v3_nextgem")
MOUSE = ("neuron_1k_v3", "heart_1k_v3")
"""The libraries in the order the experiment counted them (`experiments.recount.sources.LIBRARIES`)."""
SHOWN = {"pbmc_1k_v3": "blood 1k, 2018", "500_PBMC_3p_LT_Chromium_X": "blood 500, 2021",
         "pbmc3k": "blood 3k, 2016", "pbmc_10k_v3": "blood 10k, 2018", "human_brain_3k": "brain nuclei 3k, 2021",
         "10k_PBMC_3p_nextgem_Chromium_X": "blood 10k, 2021", "5k_pbmc_v3": "blood 5k, 2019",
         "pbmc_10k_protein_v3": "blood 10k, 2018, +protein", "5k_pbmc_protein_v3_nextgem": "blood 5k, 2020, +protein",
         "neuron_1k_v3": "brain neurons 1k, 2018", "heart_1k_v3": "heart 1k, 2018"}
"""Each library as a reader tells it: tissue, cells (thousands), the year 10x Genomics published it, and whether
antibodies were counted beside the genes."""
WITHIN = {"homo_sapiens": 93, "mus_musculus": 104}
ACROSS = {"homo_sapiens": 75, "mus_musculus": 102}
"""The older release of the pair within one assembly and across its change, each joined to the target: human 93
(GRCh38), the scorecard's pair, and 75 (GRCh37); mouse 104, the first release on GRCm39, and 102, the last on
GRCm38."""
KEPT = 93
"""The older release of the pair of the kept ids: 93 for both organisms, across the change of assembly for mouse."""

ROUTES = (("exact_id", "a join by gene ID", "other", False),
          ("release_aware_tiers", D.TIERS[0], "careful", True),
          ("idtrack", "IDTrack", "idtrack", True))
"""The routes of the panels by release and by library: the recount's route, its words, its kind and its fill. The
join by gene id is the open triangle (it is given no release); the careful route a filled square; IDTrack a filled
circle (it was given the older release of each pair)."""
SIZES = {"other": 3.9, "careful": 3.0, "idtrack": 2.3, "usual": 3.4}
"""Each kind's mark size (points) where marks may coincide: drawn largest first, so that a mark on another stays
seen around it (the triangle open, the square filled, IDTrack's circle on a ring of the paper)."""
BEST = "best relabeling"
GAP = 0.05
"""The room (inches) between a panel's title and what it draws."""
AXIS = 0.17
"""The room (inches) of a value axis under the rows: its rule, its ticks and their numbers. What it plots is named
over the rows, at the head of the rows' words."""
PITCH = 0.09
"""The pitch (inches) of a row of the sheet's tables of rows: a line of the smallest type, set close."""
MISSED = "molecules not on the right gene"
"""What the axes of panels a to c and f plot, in the direction of their numbers."""


def _idtrack() -> str:
    return f"idtrack_{sources.LABEL}"


def _shares(src: Sources, library: str, part: str = "main", rule: str = "exon50") -> dict[tuple[str, int], dict]:
    """Every route's held-out row of one library (or pool) and part, by (route, older release), each pair joined to
    the target: the comparators' from the published intervals, IDTrack's from their sealed twin."""
    out = {}
    for path in (INTERVALS, INTERVALS_HELD):
        for row in src.table(path, library=library, rule=rule, part=part, fold="sealed", b=str(TARGET)):
            if (path == INTERVALS_HELD) == row["route"].startswith("idtrack"):
                route = "idtrack" if row["route"] == _idtrack() else row["route"]
                out[(route, int(row["a"]))] = row
    return out


def _wrong(row: dict) -> float:
    return 1 - float(row["right_share"])


def _text(ax, x, y, words, color=style.INK, size="small", **kw):
    kw.setdefault("ha", "left")
    kw.setdefault("va", "center")
    return ax.text(x, y, words, fontsize=style.SIZE[size], color=color, linespacing=1.12, **kw)


def _title(fig, letter: str, words: str, left: float, right: float, top: float, note: str | None = None) -> float:
    """A panel's heading with its title, and its note, broken to the panel's width. Returns the height under it."""
    room = right - left - 0.17
    return D.heading(fig, letter, D.wrap(fig, words, room, "title", True, vector=True), left, top,
                     D.wrap(fig, note, room, "note", vector=True) if note else None)


def _axis(ax, x0: float, x1: float, y: float, ticks, at, words) -> None:
    """A value axis on a blank axis in inches: a rule from x0 to x1 at y, ticks at `at(t)` for each of `ticks` and
    their words under them. What the axis plots stands over the rows, at the head of the rows' words."""
    ax.plot([x0, x1], [y, y], color=style.SECONDARY, linewidth=style.LINE, solid_capstyle="butt", zorder=2)
    for t, w in zip(ticks, words):
        ax.plot([at(t)] * 2, [y, y - 0.025], color=style.SECONDARY, linewidth=style.LINE, zorder=2)
        _text(ax, at(t), y - 0.035, w, color=style.SECONDARY, ha="center", va="top")


def _pct(t: float) -> str:
    return "0" if t == 0 else D.percent(t, 0 if round(t * 100, 6) == int(round(t * 100)) else 1)


def _mark(ax, x: float, y: float, kind: str, dated: bool, color: str | None = None, z: float = 6.0,
          size: float | None = None) -> None:
    """A route's mark where marks may coincide: IDTrack's circle on a ring of the paper, so that it stays apart
    from a mark under it."""
    size = size or SIZES[kind]
    if kind == "idtrack":
        ax.plot([x], [y], marker="o", markersize=size + 1.3, linestyle="none", zorder=z - 0.01, clip_on=False,
                markerfacecolor=style.PAPER, markeredgecolor="none")
    D.mark(ax, x, y, kind, dated, size, color=color, z=z)


def _series(ax, xs, ys, kind: str, dated: bool, color: str | None = None, z: float = 6.0,
            weight: str = "context") -> None:
    """A route's values along the release axis: a line in the route's grey and its mark at every point."""
    grey = color or style.ROUTE_GREY[kind]
    ax.plot(xs, ys, color=grey, linewidth=style.THREAD[weight], zorder=3, solid_capstyle="round")
    for x, y in zip(xs, ys):
        _mark(ax, x, y, kind, dated, color=color, z=z)


def _best(ax, x: float, y: float, tall: float, color: str = style.SECONDARY, z: float = 5) -> None:
    """The best any relabeling can reach, on a row: a short upright stroke at (x, y), `tall` inches."""
    ax.plot([x, x], [y - tall / 2, y + tall / 2], color=color, linewidth=0.8, zorder=z)


def _head(ax, x: float, top: float, words: str, across: bool, color: str = style.SECONDARY, **kw) -> None:
    """A column's head in grey, its top at `top`; a column across the change of assembly carries that change's
    glyph before its words."""
    if across:
        D.knot(ax, "assembly", x + 0.035, top - 0.05, size=4.0)
        x += 0.09
    _text(ax, x, top, words, color=color, va="top", **kw)


def _canvas(fig, left: float, bottom: float, width: float, height: float):
    return blank(fig, left, bottom, width, height, xlim=(0, width), ylim=(0, height))


def marks_key(fig, left: float, right: float, middle: float) -> None:
    """The key of the sheet's marks in one line at height `middle` (inches) from `left`: the three routes of panels a
    to d, the best any relabeling can reach in its two forms (a dashed line along the releases, an upright stroke on a
    row), and the open diamond of a change of genome assembly."""
    ax = _canvas(fig, left, middle - 0.06, right - left, 0.12)
    x, y = 0.0, 0.06
    for _, words, kind, dated in ROUTES:
        _mark(ax, x + 0.04, y, kind, dated)
        t = _text(ax, x + 0.1, y, words, color=style.SECONDARY)
        x += 0.1 + D.text_width(t) + 0.12
    ax.plot([x, x + 0.11], [y, y], color=style.SECONDARY, linewidth=style.LINE, dashes=(2.0, 1.6))
    _best(ax, x + 0.16, y, 0.07)
    t = _text(ax, x + 0.21, y, BEST, color=style.SECONDARY)
    x += 0.21 + D.text_width(t) + 0.12
    D.knot(ax, "assembly", x + 0.04, y, size=4.2)
    t = _text(ax, x + 0.11, y, "a change of assembly", color=style.SECONDARY)
    if x + 0.11 + D.text_width(t) > right - left:
        raise ValueError("the key of the marks does not fit the sheet's width in one line")


# ---- a, b: every counted release ----------------------------------------------------------------------------------

def by_release(fig, src: Sources, letter: str, organism: str, top: float, bottom: float, left: float,
               right: float) -> None:
    """One organism's pooled libraries, every counted release joined to the target, as three strips on one release
    axis, each named inside its upper right corner: the molecules not on the right gene (the routes and the best
    relabeling), those on another gene (orange), and IDTrack minus the walk of both tiers in points of the
    molecules on the right gene, with its interval (named so, since the strips over it count the molecules not on
    it)."""
    human = organism == "homo_sapiens"
    if human:
        title = "human: the older the release, the more molecules leave their gene"
        note = src.words("IDTrack minus " + D.TIERS[1] + ": {valc:recount.pooled.within_margin} points from 93, "
                         "{valc:recount.pooled.across_margin} from 75", bare="")
    else:
        title = f"mouse: IDTrack is the same as {D.TIERS[1]} or ahead, as in human"
        note = "both keep molecules a join by gene ID loses"
    y = _title(fig, letter, title, left, right, top, note or None)
    first = ACROSS[organism] if human else 84
    ax = blank(fig, left + 0.32, bottom + 0.24, right - left - 0.34, y - GAP - bottom - 0.24, ylim=(0, 1))
    try:
        rows = _shares(src, f"all_{organism}")
        paired = {int(r["a"]): r for r in src.table(PAIRED_HELD, library=f"all_{organism}", route=_idtrack(),
                                                    rule="exon50", part="main", fold="sealed", b=str(TARGET),
                                                    baseline="release_aware_tiers", endpoint="right")}
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    scale = D.ground(ax, first, TARGET, y=0.0, organism=None, labels="fives", marked={TARGET: "dated"})
    _, _, changes = D.release_context(organism, list(range(first, TARGET + 1)))
    for release, _ in changes:  # the change of assembly: its dashed hairline and its diamond on the axis (the key)
        ax.plot([scale.between(release)] * 2, [0.0, 1.0], color=style.MUTED, linewidth=style.LINE,
                dashes=(2.0, 1.6), zorder=1)
        D.knot(ax, "assembly", scale.between(release), 0.0, size=4.2)
    releases = sorted({a for (_, a) in rows})
    x0, x1 = scale.span
    xs = [scale.x(a) for a in releases]

    def strip(words, base, height, ticks, hi=None, shown=None):
        lo, hi = ticks[0], hi if hi is not None else ticks[-1]

        def at(v):
            return base + height * (v - lo) / (hi - lo)
        for t in ticks:
            ax.plot([x0, x1], [at(t)] * 2, color=style.SECONDARY if t == 0 and lo < 0 else style.HAIRLINE,
                    linewidth=style.LINE, zorder=0)
            if shown is not None and t not in shown:
                continue
            ax.annotate(_pct(t) if lo >= 0 else ("0" if t == 0 else f"{100 * t:+.1f}".replace("-", "−")),
                        (x0, at(t)), xytext=(-2, 0), textcoords="offset points", ha="right", va="center",
                        fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
        ax.annotate(words, (x1, at(hi)), xytext=(0, 1.0), textcoords="offset points", ha="right", va="top",
                    fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
        return at

    # not on the right gene, the routes and the best relabeling
    at = strip(MISSED, 0.58, 0.41, (0, 0.01, 0.02), hi=0.027)
    ax.plot(xs, [at(_wrong(rows[("oracle", a)])) for a in releases], color=style.SECONDARY, linewidth=style.LINE,
            dashes=(2.0, 1.6), zorder=3)
    for k, (route, _, kind, dated) in enumerate(ROUTES):
        _series(ax, xs, [at(_wrong(rows[(route, a)])) for a in releases], kind, dated, z=6 + 0.1 * k,
                weight="focus" if kind == "idtrack" else "context")
    # on another gene
    at = strip("on another gene", 0.32, 0.2, (0, 0.001, 0.002), hi=0.003, shown=(0, 0.002))
    for route, _, kind, dated in ROUTES:  # the open triangle over the square, so that it stays open where they meet
        _series(ax, xs, [at(float(rows[(route, a)]["another_gene_share"])) for a in releases], kind, dated,
                color=style.HARM, z={"other": 6.15, "careful": 6.0, "idtrack": 6.3}[kind])
    # IDTrack minus the walk of both tiers, on the right gene, with its interval
    at = strip(f"IDTrack minus {D.TIERS[1]}, points on the right gene", 0.02, 0.22, (-0.001, 0, 0.002), hi=0.003,
               shown=(0, 0.002))
    for a in releases:
        r = paired[a]
        x = scale.x(a)
        ax.plot([x, x], [at(float(r["low"])), at(float(r["high"]))], color=style.INK, linewidth=0.8, zorder=4,
                solid_capstyle="butt")
        _mark(ax, x, at(float(r["difference"])), "idtrack", True, size=2.2)


# ---- c, d: every library ----------------------------------------------------------------------------------------

LIBRARY_ROWS = (("all_homo_sapiens", "human, pooled"), *((lib, None) for lib in HUMAN),
                ("all_mus_musculus", "mouse, pooled"), *((lib, None) for lib in MOUSE))
"""The rows of panels c and d: each organism's libraries pooled (in bold), then each library."""
HEADS = 0.24
"""The room (inches) of the columns' heads over the rows of panels c and d: two lines."""


def _library_ys(top: float) -> tuple[list[tuple[str, str, bool, float]], float]:
    """The rows' heights from `top` down (inches of an axis whose data units are inches), `PITCH` apart, the mouse's
    set off by a third of a row: (library, words, pooled, y); and the height under the last."""
    out, y = [], top - PITCH / 2
    for lib, words in LIBRARY_ROWS:
        if lib == "all_mus_musculus":
            y -= 0.35 * PITCH
        out.append((lib, words or SHOWN[lib], words is not None, y))
        y -= PITCH
    return out, y + PITCH / 2


LIBRARIES_HEIGHT = HEADS + PITCH * (len(LIBRARY_ROWS) + 0.35) + AXIS
"""The height (inches) of panels c and d under their titles: the columns' heads, the rows and the axis."""
LABEL_C = 1.16
"""The room (inches) of the libraries' words of panel c."""


def libraries(fig, src: Sources, top: float, left: float, right: float) -> None:
    """Every library and each organism's pool as rows from `top` down: each route's mark at its molecules not on the
    right gene, and the best relabeling as an upright stroke, in two columns of their own scale: within one assembly
    and across its change."""
    w, h = right - left, LIBRARIES_HEIGHT
    ax = _canvas(fig, left, top - h, w, h)
    try:
        shares = {lib: _shares(src, lib) for lib, _ in LIBRARY_ROWS}
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    gap = 0.14
    col_w = (w - LABEL_C - gap - 0.08) / 2
    cols = ((LABEL_C, "one assembly,\nfrom 93 (mouse 104)", WITHIN, (0, 0.01, 0.02), False),
            (LABEL_C + col_w + gap, "across a change,\nfrom 75 (mouse 102)", ACROSS, (0, 0.02, 0.04), True))
    rows, foot = _library_ys(h - HEADS)
    for lib, words, pooled, yl in rows:
        _text(ax, 0 if pooled else 0.06, yl, words, fontweight="bold" if pooled else "normal")
    _text(ax, 0, h, "molecules not on\nthe right gene:", color=style.SECONDARY, va="top")  # what the columns plot
    for x0, head, pairs, ticks, across in cols:
        def at(v, x0=x0, hi=ticks[-1]):
            return x0 + col_w * v / hi
        _head(ax, x0, h, head, across)
        for t_ in ticks[1:]:
            ax.plot([at(t_)] * 2, [foot - 0.01, h - HEADS + 0.01], color=style.HAIRLINE, linewidth=style.LINE,
                    zorder=0)
        _axis(ax, x0, x0 + col_w, foot - 0.01, ticks, at, [_pct(t_) for t_ in ticks])
        for lib, _, pooled, yl in rows:
            got = shares[lib]
            a = pairs["mus_musculus" if lib in MOUSE or lib == "all_mus_musculus" else "homo_sapiens"]
            _best(ax, at(_wrong(got[("oracle", a)])), yl, 0.6 * PITCH)
            for k, (route, _, kind, dated) in enumerate(ROUTES):
                _mark(ax, at(_wrong(got[(route, a)])), yl, kind, dated, z=6 + 0.1 * k)


def kept_id(fig, src: Sources, top: float, left: float, right: float) -> None:
    """Per library (the rows of panel c, from `top` down), the molecules of the genes of a kept id that the walk of
    both tiers and IDTrack put on another gene, from release `KEPT` (the head over the bars names it, since panel c's
    heads beside it name other releases for mouse): a thin orange bar each, the route's mark at its end, both values
    in their columns."""
    w, h = right - left, LIBRARIES_HEIGHT
    ax = _canvas(fig, left, top - h, w, h)
    try:
        shares = {lib: _shares(src, lib, part="kept_id_moved") for lib, _ in LIBRARY_ROWS}
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    columns = 0.98
    x0, x1 = 0.02, w - columns - 0.08

    def at(v):
        return x0 + (x1 - x0) * v
    rows, foot = _library_ys(h - HEADS)  # the rows of panel c, named by its words
    record_x, idtrack_x = w - columns + 0.42, w - 0.02
    _text(ax, x0, h - HEADS + 0.03, f"another gene, from {KEPT}:", color=style.SECONDARY,
          va="bottom")  # what the bars plot, and from which release
    for (_, words, kind, dated), x in ((ROUTES[1], record_x), (ROUTES[2], idtrack_x)):
        words = D.TIERS[1] if kind == "careful" else words
        t = _text(ax, x, h - HEADS + 0.03, words, color=style.INK if kind == "idtrack" else style.SECONDARY,
                  ha="right", va="bottom", fontweight="bold" if kind == "idtrack" else "normal")
        _mark(ax, x - D.text_width(t) - 0.07, h - HEADS + 0.075, kind, dated)
    for t in (0.5, 1.0):
        ax.plot([at(t)] * 2, [foot - 0.01, h - HEADS + 0.01], color=style.HAIRLINE, linewidth=style.LINE, zorder=0)
    for lib, _, pooled, yl in rows:
        values = []
        for (route, _, kind, dated), dy in ((ROUTES[1], 0.2), (ROUTES[2], -0.2)):
            v = float(shares[lib][(route, KEPT)]["another_gene_share"])
            values.append(v)
            yb = yl + dy * PITCH
            ax.add_patch(Rectangle((x0, yb - 0.007), at(v) - x0, 0.014, facecolor=style.HARM, edgecolor="none",
                                   zorder=3))
            D.mark(ax, at(v), yb, kind, dated, 2.6 if kind == "careful" else 2.4)
        weight = "bold" if pooled else "normal"
        _text(ax, record_x, yl, D.percent(values[0], 1), ha="right", fontweight=weight)
        _text(ax, idtrack_x, yl, D.percent(values[1], 1), ha="right", fontweight="bold")
    _axis(ax, x0, x1, foot - 0.01, (0, 0.5, 1.0), at, ["0", "50%", "100%"])


# ---- e: the genes whose id is kept while their molecules moved, as cases ----------------------------------------

def _unit(ax, x: float, y: float, size: float, how: str) -> None:
    """One unit of a unit chart centred at (x, y): "another" (orange: on another gene) or "tie" (the tie's mark: half
    filled in ink, a tie that includes the right gene beside another)."""
    h = size / 2
    if how == "tie":
        D.tied(ax, x - h, y - h, size, size)
        return
    ax.add_patch(Rectangle((x - h, y - h), size, size, facecolor=style.HARM, edgecolor=style.HARM, linewidth=0.5,
                           zorder=4))


CASES_HEIGHT = 0.72
"""The height (inches) of panel e under its title: three rows of a gene at a release, each of two lines."""


def kept_cases(fig, src: Sources, top: float, bottom: float) -> None:
    """Left, the locus of one gene of a kept id of one library at two releases (`cases_fig2.json`): its models, its
    molecules and each route's verdict on them. Right, as units: the held-out detected genes of that library that a
    join by gene id puts on another gene, by what the walk of both tiers and IDTrack return for them; over the nine
    human libraries, IDTrack's answers for every detected gene of the class (a kept id whose molecules moved); and
    under them, over every gene of the class, detected or not, IDTrack's ties and how many include the molecules'
    gene. Every gene of the right block is held out, which its lines say (the locus at the left is of the open
    half); its numbers are analyses after the held-out half was opened."""
    left = style.MARGIN + 0.02
    nine = "after.recount.libraries_kept_id"
    every = "after.recount.libraries_kept_id_every_gene"
    y = _title(fig, "e", src.words(
        "IDTrack marks {aftk:" + nine + ".idtrack.tie_with_gene} of {aftn:" + nine +
        ".idtrack.tie_with_gene} detected genes of a kept ID whose molecules moved",
        bare="IDTrack marks with a tie the genes of a kept ID whose molecules moved"), left, style.WIDTH - 0.04, top)
    height = y - GAP - bottom
    ax = _canvas(fig, 0.0, bottom, style.WIDTH, height)
    cases = C.load("fig2")
    locus = next((c for c in (cases or {}).get("loci", {}).get("cases", []) if c["kind"] == "id_kept"), None)
    if locus is None:
        D.awaiting(ax, "the cases of the illustrations (idtrack-repro paper cases)", frame=False)
        return
    loci = cases["loci"]
    lead = style.LEAD["small"]
    # the locus card: the gene at both releases, its molecules, and each route's verdict
    x0, x1 = 0.17, 2.84
    D.tinted(ax, x0, 0.0, x1 - x0, height, "event", "kept ID, molecules on another gene", rounding=0.03, z=0)
    models = [locus["a"]] + list(locus["b"])
    span = (min(m["start"] for m in models), max(m["end"] for m in models))
    pad = 0.03 * (span[1] - span[0])
    span = (span[0] - pad, span[1] + pad)
    m0, m1 = x0 + 0.98, x0 + 1.26
    takes = {g["gene"]: g["molecules"] for g in locus["goes_to"]}
    later = sorted(locus["b"], key=lambda m: -takes.get(m["gene"], 0))
    rows = [(locus["a"], loci["a"], locus["molecules"], style.MUTED)] + [
        (m, loci["b"], takes.get(m["gene"], 0), style.INK) for m in later]
    pitch = (height - 0.04) / len(rows)
    ys = [height - 0.02 - (k + 0.5) * pitch for k in range(len(rows))]
    for (model, release, n, color), yy in zip(rows, ys):
        D.gene_model(ax, m0, m1, yy, model["start"], model["end"], model["exons"], model["strand"], span,
                     color=color, height=3.6)
        _text(ax, x0 + 0.05, yy + 0.47 * lead, f"{model['name']}, release {release}", fontweight="bold")
        _text(ax, x0 + 0.05, yy - 0.47 * lead, model["gene"], color=style.SECONDARY)
        if n:
            D.molecules(ax, m1 + 0.1, yy + 0.03, n, 100, columns=4, dx=2.6, dy=2.2)
            _text(ax, m1 + 0.04, yy - 0.045, D.count(n))
        else:
            _text(ax, m1 + 0.04, yy, "none", color=style.SECONDARY)
    vx = x0 + 1.66
    routes = (("exact_id", "gene ID"), ("exact_symbol", "name"), ("idtrack", "IDTrack"),
              ("overlap", "gene models"))
    vp = (height - 0.06) / len(routes)
    for k, (route, words) in enumerate(routes):
        vy = height - 0.03 - (k + 0.5) * vp
        v = locus["routes"][route]
        if v["verdict"] == "right":
            D.verdict(ax, "right", vx, vy, size=4.4)
            text = "its gene"
        elif v["another_gene"]:
            D.verdict(ax, "another", vx, vy, size=4.4)
            text = "another gene"
        elif ";" in v["answer"]:
            _unit(ax, vx, vy, 0.062, "tie")
            text = "a tie of both"
        else:
            D.verdict(ax, "lost", vx, vy, size=4.4)
            text = "lost"
        _text(ax, vx + 0.07, vy, f"{words}: {text}", fontweight="bold" if route == "idtrack" else "normal")
    # right of the card: one library's misplaced genes by route, then the nine libraries' genes by IDTrack
    ux = x1 + 0.1
    size, step, label_w = 0.042, 0.05, 0.47
    rec = src.after("after.recount.pilot_misplaced.record.another_gene")
    tie = src.after("after.recount.pilot_misplaced.idtrack.tie_with_gene")
    kept = src.after("after.recount.pilot_misplaced.idtrack.another_gene")
    tie9 = src.after(nine + ".idtrack.tie_with_gene")
    kept9 = src.after(nine + ".idtrack.another_gene")
    line = height / 7.2
    at = [height - (k + 0.5) * line for k in range(8)]

    def units(yy: float, words: str, bold: bool, groups, per_row: int = 10 ** 6) -> float:
        _text(ax, ux, yy, words, fontweight="bold" if bold else "normal")
        k = 0
        for how, n in groups:
            for _ in range(int(n)):
                row, col = divmod(k, per_row)
                _unit(ax, ux + label_w + 0.025 + col * step, yy - row * step, size, how)
                k += 1
        return ux + label_w + 0.03 + min(k, per_row) * step

    _text(ax, ux, at[0], src.words("1 library, {recount.kept_id_genes} held-out genes misplaced by gene ID",
                                   bare="1 library, the held-out genes misplaced by gene ID"), color=style.SECONDARY)
    end = units(at[1], D.TIERS[1], False, (("another", rec.k),))
    _text(ax, end, at[1], src.words("{aftk:after.recount.pilot_misplaced.record.another_gene}"))
    end = units(at[2], "IDTrack", True, (("tie", tie.k), ("another", kept.k)))
    _text(ax, end, at[2], src.words("{aftk:after.recount.pilot_misplaced.idtrack.tie_with_gene} ties"),
          fontweight="bold")
    _text(ax, ux, at[3], src.words("9 libraries, {aftn:" + nine + ".idtrack.tie_with_gene} held-out genes of a kept "
                                   "ID"), color=style.SECONDARY)
    end = units(at[4] + 0.2 * line, "IDTrack", True, (("tie", tie9.k), ("another", kept9.k)), per_row=25)
    _text(ax, end, at[4] + 0.2 * line - step / 2, src.words("{aftk:" + nine + ".idtrack.tie_with_gene} ties"),
          fontweight="bold")
    _text(ax, ux, at[5] - 0.15 * line, src.words("all {aftn:" + every + ".idtrack_ties}, detected or not: {aftk:" +
                                                 every + ".idtrack_ties} ties,"))
    _text(ax, ux, at[6] - 0.15 * line, src.words("{aftk:" + every + ".idtrack_ties_with_gene} include the "
                                                 "molecules’ gene"))


# ---- f: the second rule of assignment ---------------------------------------------------------------------------

SECOND = (("exact_symbol", "by name", "usual", False), ("hgnchelper", "HGNChelper", "usual", False),
          ("exact_id", "by gene ID", "other", False), ("overlap", "by gene models", "other", True),
          ("release_aware_tiers", D.TIERS[1], "careful", True), ("idtrack", "IDTrack", "idtrack", True),
          ("oracle", BEST, None, None))
"""The routes of the panel of the second rule, in the order of the recount's panel of Fig. 3 (the overlap of gene
models as Fig. 3a draws it). The walk of both tiers is the careful route (the filled square); the overlap of gene
models, another route named in the panel, takes the filled triangle."""
PALE = style.HAIRLINE
"""The second rule's marks: each route's mark in the palest grey."""


def _size(kind: str, dated: bool) -> float:
    """A mark's size (points) in panel f: a filled square or triangle a little larger than an open mark or a circle,
    so that the filled marks read at the same weight."""
    return 2.9 if dated and kind in ("careful", "other") else 2.6


def second_rule(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The human libraries pooled, each route a row in two columns (within one assembly, across its change): its
    molecules not on the right gene by the first rule of assignment (half the read in the gene's exons: dark) and by
    the second (half in its span: pale), joined by a hairline. The two rules are keyed by a dark and a pale swatch,
    never by a route's mark."""
    y = _title(fig, "f", "a second assignment rule keeps the routes in the same order", left, right, top)
    w = right - left
    ax = _canvas(fig, left, bottom, w, y - bottom)
    h = y - bottom
    try:
        rules = {rule: _shares(src, "all_homo_sapiens", rule=rule) for rule in ("exon50", "genebody50")}
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    # the key of the two rules: a dark and a pale swatch
    ky = h - 0.07
    ax.add_patch(Rectangle((0.16, ky - 0.022), 0.09, 0.044, facecolor=style.SECONDARY, edgecolor="none"))
    t = _text(ax, 0.29, ky, "half the read in the gene’s exons", color=style.SECONDARY)
    kx = 0.29 + D.text_width(t) + 0.12
    ax.add_patch(Rectangle((kx, ky - 0.022), 0.09, 0.044, facecolor=PALE, edgecolor="none"))
    _text(ax, kx + 0.13, ky, "in its span", color=style.SECONDARY)
    label_w, gap = 0.9, 0.13
    col_w = (w - label_w - gap - 0.08) / 2
    rows_top = h - 0.14 - 0.24
    _text(ax, 0, rows_top + 0.235, "human, pooled: not\non the right gene", color=style.SECONDARY, va="top")
    rows_bottom = rows_top - PITCH * len(SECOND)
    ys = [rows_top - PITCH * (k + 0.5) for k in range(len(SECOND))]
    for (_, words, kind, _), yl in zip(SECOND, ys):
        _text(ax, 0.16, yl, words, fontweight="bold" if kind == "idtrack" else "normal")
    cols = ((label_w, "one assembly,\nfrom 93", 93, False),
            (label_w + col_w + gap, "a change,\nfrom 75", 75, True))
    hi = 0.08
    for x0, head, a, across in cols:
        def at(v, x0=x0):
            return x0 + col_w * v / hi
        _head(ax, x0, rows_top + 0.235, head, across)
        for t in (0.04, 0.08):
            ax.plot([at(t)] * 2, [rows_bottom - 0.01, rows_top + 0.01], color=style.HAIRLINE, linewidth=style.LINE,
                    zorder=0)
        _axis(ax, x0, x0 + col_w, rows_bottom - 0.01, (0, 0.04, 0.08), at, ["0", "4%", "8%"])
        for (route, _, kind, dated), yl in zip(SECOND, ys):
            first = at(_wrong(rules["exon50"][(route, a)]))
            second = at(_wrong(rules["genebody50"][(route, a)]))
            ax.plot([first, second], [yl, yl], color=style.HAIRLINE, linewidth=0.8, zorder=2, solid_capstyle="butt")
            if kind:
                D.mark(ax, second, yl, kind, dated, _size(kind, dated), color=PALE, z=4)
                D.mark(ax, first, yl, kind, dated, _size(kind, dated))
            else:
                _best(ax, second, yl, 0.6 * PITCH, PALE, z=4)
                _best(ax, first, yl, 0.6 * PITCH, z=4)
    for (_, _, kind, dated), yl in zip(SECOND, ys):
        if kind:
            D.mark(ax, 0.06, yl, kind, dated, _size(kind, dated))
        else:
            _best(ax, 0.06, yl, 0.6 * PITCH)


# ---- g: retired ids by the class of their place -----------------------------------------------------------------

CLASSES = (("one", "one gene"), ("dominant", "one has most"), ("below_share", "one, under half"),
           ("several", "several genes"), ("none", "no gene"), ("unmapped", "no place"))
"""The classes of a retired id's place on the newer assembly (`families/d/place.py`), in words: its exons carried
over by the chain overlap one gene with half of their bases, several genes of which one has most, one gene with
less than half, several of which none has most, no gene; or the chain gives them no place."""
NAMERS = (("place", "place", "careful"), ("sequence", "sequence", "careful"), ("idtrack", "IDTrack", "idtrack"))
"""The three that name a gene for a retired id: its place and its sequence (the careful route's two instruments,
a bar in its grey) and IDTrack, whose answers where the record ends rest on inferred links (hatched green): the
place of the careful route names the gene that holds at least half of the old gene's exon bases carried onto the newer
assembly (the classes one gene and one has most; any overlap only sorts an id into its class), IDTrack answers only
where an inferred link names a gene, which the panel's note says, since it is why IDTrack names fewer."""


def retired(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Retired human gene ids where Ensembl's record ends, by the class of their place on the newer assembly, judged
    by the molecules: per class its ids, and those for which the gene at the place, the gene of the sequence and
    IDTrack name the right gene, a small bar each (orange: another gene named) with its count."""
    y = _title(fig, "g", "IDTrack finds genes of retired IDs that their old place cannot name", left, right, top,
               "place: half of the old exons; IDTrack: an inferred link")
    w, h = right - left, y - bottom
    ax = _canvas(fig, left, bottom, w, h)
    try:
        found = src.table(RETIRED, fold="sealed", group="record_ends")
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    total: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    for r in found:
        for column in ("units_judged", *(f"{n}_{part}" for n, _, _ in NAMERS for part in ("names", "top"))):
            total[r["place_class"]][column] += int(r[column])
    label_w, count_w, gap = 0.8, 0.25, 0.11
    col_w = (w - label_w - count_w - 3 * gap - 0.02) / 3
    rows_top = h - 0.26
    xs = [label_w + count_w + gap * (k + 1) + col_w * k for k in range(3)]
    bar_room = col_w - 0.21
    heads = rows_top + 0.05  # the baseline of the columns' heads
    _text(ax, 0, heads, "at the old place", color=style.SECONDARY, va="baseline")
    _text(ax, label_w + count_w - 0.02, heads, "IDs", color=style.SECONDARY, ha="right", va="baseline")
    _text(ax, xs[0], heads + style.LEAD["small"], "names the right gene:", color=style.SECONDARY, va="baseline")
    for (_, words, kind), x0 in zip(NAMERS, xs):
        _text(ax, x0, heads, words, color=style.INK if kind == "idtrack" else style.SECONDARY,
              fontweight="bold" if kind == "idtrack" else "normal", va="baseline")
    bar, pitch = 0.05, 0.1
    for k, (cls, words) in enumerate(CLASSES):
        yl = rows_top - pitch * (k + 0.5 + (k >= 2))
        if k == 2:
            _text(ax, 0, yl + 0.92 * pitch, "no single gene", color=style.SECONDARY)
        _text(ax, 0.06, yl, words)
        units = total[cls]["units_judged"]
        _text(ax, label_w + count_w - 0.02, yl, D.count(units), color=style.SECONDARY, ha="right")
        for (name, _, kind), x0 in zip(NAMERS, xs):
            ax.add_patch(Rectangle((x0, yl - bar / 2), bar_room, bar, facecolor=style.LANE, edgecolor="none",
                                   zorder=1))
            right_n = total[cls][f"{name}_top"]
            right_share = right_n / units if units else 0.0
            other = (total[cls][f"{name}_names"] - right_n) / units if units else 0.0
            if kind == "idtrack":
                ax.add_patch(Rectangle((x0, yl - bar / 2), bar_room * right_share, bar,
                                       facecolor=style.ground("inferred"), edgecolor=style.EXTERNAL, hatch="//////",
                                       linewidth=0.5 if right_share else 0.0, zorder=3))
            else:
                ax.add_patch(Rectangle((x0, yl - bar / 2), bar_room * right_share, bar,
                                       facecolor=style.ROUTE_GREY[kind], edgecolor="none", zorder=3))
            if other > 0:
                ax.add_patch(Rectangle((x0 + bar_room * right_share, yl - bar / 2 - 0.004), bar_room * other, 0.018,
                                       facecolor=style.HARM, edgecolor="none", zorder=4))
            _text(ax, x0 + col_w, yl, D.count(right_n), ha="right",
                  fontweight="bold" if kind == "idtrack" else "normal")


# ---- h: in the units of an analysis --------------------------------------------------------------------------------

def in_units(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """In the units of an analysis, a strip across the sheet: the cluster markers of one library joined by name, one
    mark each (found, in the usual route's grey; lost, the dashed open square of a loss; no single gene at the target
    release), each kind named beside them, and the detected genes a join by name and a join by gene id lose, as
    counts with their marks."""
    y = _title(fig, "h", src.words(
        "a join by name loses {recount.symbol_lost_markers} of {recount.cluster_markers} cluster markers and "
        "{recount.symbol_lost_genes} of {recount.detected_genes} detected genes",
        bare="a join by name loses cluster markers and detected genes"), left, right, top)
    w, h = right - left, y - bottom
    ax = blank(fig, left, bottom, w, h, xlim=(0, w), ylim=(0, h))
    try:
        found = src.table(SCORES, fold="both", part="markers", route="exact_symbol")
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    if len(found) != 1:
        raise ValueError(f"{SCORES}: {len(found)} rows hold the markers joined by name")
    markers = found[0]
    n, kept = int(markers["genes"]), int(markers["verdict_right"])
    lost, nowhere = int(markers["verdict_lost"]), int(markers["verdict_no_gene_at_b"])
    if kept + lost + nowhere != n:
        raise ValueError("the markers' verdicts do not add up to the markers")
    lines, pitch, size = 2, 0.064, 0.05
    x0, yy = 0.16, h - 0.04
    ys = [yy - 0.04 - k * style.LEAD["small"] for k in range(2)]
    edge, _ = D.units(ax, x0, yy, [(kept, "grey", ""), (lost, "lost", ""), (nowhere, "light", "")],
                      columns=-(-n // lines), pitch=pitch, size=size, key=None)
    # each kind of mark, named beside the marks, in one line; under it, the detected genes lost, with their marks
    kx = edge + 0.12
    for how, words in (("grey", "found"), ("lost", "lost"), ("light", f"no single gene at release {TARGET}")):
        D.units(ax, kx, ys[0] + size / 2, [(1, how, "")], columns=1, pitch=size, size=size, key=None)
        t = _text(ax, kx + size + 0.03, ys[0], words)
        kx += size + 0.03 + D.text_width(t) + 0.11
    gx = edge + 0.12
    t = _text(ax, gx, ys[1], "detected genes lost:", color=style.SECONDARY)
    gx += D.text_width(t) + 0.1
    for kind, words, key in (("usual", "by name", "recount.symbol_lost_genes"),
                             ("other", "by gene ID", "recount.id_lost_genes")):
        D.mark(ax, gx + 0.03, ys[1], kind, False, 3.0)
        t = _text(ax, gx + 0.1, ys[1], words)
        gx += 0.1 + D.text_width(t) + 0.05
        t = _text(ax, gx, ys[1], src.words("{" + key + "}"), fontweight="bold")
        gx += D.text_width(t) + 0.14


@style.printed
def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner), in the sizes of print."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    fig.canvas.draw()  # a renderer, for the widths of words
    right = style.WIDTH - 0.04
    left = style.MARGIN + 0.02
    top = HEIGHT - 0.045
    ab = 5.02  # the foot of panels a and b
    by_release(fig, src, "a", "homo_sapiens", top=top, bottom=ab, left=left, right=2.52)
    by_release(fig, src, "b", "mus_musculus", top=top, bottom=ab, left=2.66, right=right)
    marks_key(fig, left + 0.16, right, ab - 0.075)
    # c and d: the libraries, d on the rows of c
    split = 3.0
    after = "after.recount.libraries_kept_id_every_gene"
    top_cd = ab - 0.19
    n = src.raw("recount.libraries_within_word")
    y_c = _title(fig, "c", f"in all {D.count(n)} libraries, IDTrack and {D.TIERS[1]} keep more molecules than a join "
                 "by gene ID" if n else f"in every library, IDTrack and {D.TIERS[1]} keep more molecules than a "
                 "join by gene ID", left, split - 0.05, top_cd)
    y_d = _title(fig, "d", src.words(
        "human kept IDs whose molecules moved: " + D.TIERS[1] + " misplace {aft:" + after +
        ".record_molecules_another_gene}, IDTrack {aft:" + after + ".idtrack_molecules_another_gene}",
        bare="kept IDs whose molecules moved: " + D.TIERS[1] + " misplace more of them than IDTrack"),
        split + 0.08, right, top_cd)
    rows_top = min(y_c - HEADS - 0.02, y_d - 0.13) + HEADS
    libraries(fig, src, top=rows_top, left=left, right=split - 0.02)
    kept_id(fig, src, top=rows_top, left=split + 0.08, right=right)
    top_e = rows_top - LIBRARIES_HEIGHT - 0.06
    foot_e = top_e - style.LEAD["title"] - GAP - CASES_HEIGHT
    kept_cases(fig, src, top=top_e, bottom=foot_e)
    top_fg, foot_fg = foot_e - 0.08, 0.45
    second_rule(fig, src, top=top_fg, bottom=foot_fg, left=left, right=2.36)
    retired(fig, src, top=top_fg, bottom=foot_fg, left=2.5, right=right)
    in_units(fig, src, top=0.40, bottom=0.03, left=left, right=right)
    return fig
