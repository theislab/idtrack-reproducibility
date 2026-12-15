"""Extended Data Figure 4 of the paper: the same reads counted again, in every library and every pair of releases.

It carries what Fig. 3c summarizes, library by library and release by release, the genes whose id is kept while
their molecules moved (one of them is the third case of Fig. 3a), and what a join by name loses in the units of an
analysis:

- a, human, every counted release joined to the target: each route's molecules not on the right gene and on another
  gene, pooled over the human libraries, and IDTrack less Ensembl's record with its interval (`by_release`);
- b, the same for mouse (`by_release`);
- c, every library and each organism's pool, within one assembly and across its change: each route's molecules not
  on the right gene (`libraries`);
- d, on the same libraries: genes whose id the later release keeps while their molecules moved to another id, the
  molecules the record and IDTrack put on another gene (`kept_id`);
- e, such genes as cases: the locus of one of them at two releases with each route's verdict, the detected genes of
  one library that exact matching by gene id puts on another gene, and IDTrack's answers for such genes over the
  nine human libraries (`kept_cases`);
- f, the second rule of assignment (half the read in the gene's span) beside the first (half in its exons)
  (`second_rule`);
- g, retired ids where Ensembl's record ends, by the class of their place on the newer assembly, with a note of why
  IDTrack names fewer than the place does (`retired`);
- h, in the units of an analysis: the cluster markers and the detected genes of one library that a join by name
  loses (`in_units`).

Marks: the join by gene id a triangle, open (no release is read); Ensembl's record (the careful route) a filled
square; IDTrack a filled circle, given the older release of each pair (Supplementary Methods, the recount).

Source: the experiment `recount` (truth: by recounting; docs/experiments/recount.md), the stored case of the locus
(`cases_fig2.json`) and the table of analyses made after the held-out half was opened (its numbers carry a dagger).
Every share is the held-out half's; the comparators' rows are in the published intervals, IDTrack's in their sealed
twins.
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
            "id is kept while their molecules moved, the second rule of assignment, retired ids by their place, and "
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
"""Each library as a reader tells it: tissue, cells (thousands), the year the vendor published it, and whether
antibodies were counted beside the genes."""
WITHIN = {"homo_sapiens": 93, "mus_musculus": 104}
ACROSS = {"homo_sapiens": 75, "mus_musculus": 102}
"""The older release of the pair within one assembly and across its change, each joined to the target: human 93
(GRCh38), the scorecard's pair, and 75 (GRCh37); mouse 104, the first release on GRCm39, and 102, the last on
GRCm38."""
KEPT = 93
"""The older release of the pair of the kept ids: 93 for both organisms, across the change of assembly for mouse."""

ROUTES = (("exact_id", "by gene id", "other", False),
          ("release_aware_tiers", D.TIERS[0], "careful", True),
          ("idtrack", "IDTrack", "idtrack", True))
"""The routes of the panels by release and by library: the recount's route, its words, its kind and its fill. The
join by gene id is the paper's triangle (another route, open: it reads no release); the careful route a filled
square; IDTrack a filled circle (it was given the older release of each pair)."""
SIZES = {"other": 3.9, "careful": 3.0, "idtrack": 2.3, "usual": 3.4}
"""Each kind's mark size (points) where marks may coincide: drawn largest first, so that a mark on another stays
seen around it (the triangle open, the square filled, IDTrack's circle on a ring of the paper)."""
BEST = "best relabeling"
GAP = 0.08
"""The room (inches) between a panel's title and what it draws."""
HEADS = 0.25
"""The room (inches) of the columns' heads over the rows."""
AXIS = 0.27
"""The room (inches) of a value axis with its label under the rows."""
NOTE = "small"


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
    return ax.text(x, y, words, fontsize=style.SIZE[size], color=color, linespacing=1.15, **kw)


def _axis(ax, x0: float, x1: float, y: float, ticks, at, words, label: str | None = None,
          colour: str = style.SECONDARY) -> None:
    """A value axis on a blank axis in inches: a rule from x0 to x1 at y, ticks at `at(t)` for each of `ticks`, their
    words under them and the axis's label under those."""
    ax.plot([x0, x1], [y, y], color=style.SECONDARY, linewidth=style.LINE, solid_capstyle="butt", zorder=2)
    for t, w in zip(ticks, words):
        ax.plot([at(t)] * 2, [y, y - 0.025], color=style.SECONDARY, linewidth=style.LINE, zorder=2)
        _text(ax, at(t), y - 0.04, w, color=style.SECONDARY, ha="center", va="top")
    if label:
        D.axis_title(ax, (x0 + x1) / 2, y - 0.135, label, linespacing=1.15).set_color(colour)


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


def _key(ax, x: float, y: float, entries, fig) -> float:
    """The routes' marks in one line from (x, y) of `ax` (data units: inches): each (kind, dated, words) its mark and
    its words, a kind of None a dashed line (the best relabeling). Returns the x after it."""
    for kind, dated, words in entries:
        if kind:
            _mark(ax, x + 0.03, y, kind, dated)
        else:
            ax.plot([x - 0.01, x + 0.07], [y, y], color=style.SECONDARY, linewidth=style.LINE, dashes=(2.0, 1.6))
        t = _text(ax, x + 0.09, y, words, color=style.SECONDARY)
        x += 0.09 + t.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi + 0.13
    return x


def _head(ax, x: float, top: float, words: str, across: bool, color: str = style.SECONDARY, **kw) -> None:
    """A column's head in grey, its top at `top`; a column across the change of assembly carries that change's
    glyph before its words."""
    if across:
        D.knot(ax, "assembly", x + 0.03, top - 0.04, size=4.0)
        x += 0.08
    _text(ax, x, top, words, color=color, va="top", **kw)


def _canvas(fig, left: float, bottom: float, width: float, height: float):
    return blank(fig, left, bottom, width, height, xlim=(0, width), ylim=(0, height))


# ---- a, b: every counted release ----------------------------------------------------------------------------------

def by_release(fig, src: Sources, letter: str, organism: str, top: float, bottom: float, left: float,
               right: float, key: bool) -> None:
    human = organism == "homo_sapiens"
    if human:
        title = src.words(
            "human: the older the release, the more molecules\nleave their gene; IDTrack is level with both"
            "\ntiers from 93 ({valc:recount.pooled.within_margin} points), ahead from 75 "
            "({valc:recount.pooled.across_margin})",
            bare="human: the older the release, the more molecules\nleave their gene; IDTrack is level with "
                 "both\ntiers within one assembly and ahead of them across")
    else:
        title = (f"mouse: IDTrack is level with {D.TIERS[1]} or\nahead; both keep molecules a join by gene id\n"
                 "loses across the change of assembly")
    y = D.heading(fig, letter, title, left, top)
    y -= 0.05
    if key:
        kx = _canvas(fig, left, y - 0.1, style.WIDTH - left - 0.04, 0.1)
        _key(kx, 0.16, 0.05, [(kind, dated, words) for _, words, kind, dated in ROUTES] + [(None, None, BEST)], fig)
    y -= 0.12
    first = ACROSS[organism] if human else 84
    ax = blank(fig, left + 0.36, bottom + 0.25, right - left - 0.4, y - 0.13 - bottom - 0.25, ylim=(0, 1))
    try:
        rows = _shares(src, f"all_{organism}")
        paired = {int(r["a"]): r for r in src.table(PAIRED_HELD, library=f"all_{organism}", route=_idtrack(),
                                                    rule="exon50", part="main", fold="sealed", b=str(TARGET),
                                                    baseline="release_aware_tiers", endpoint="right")}
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    scale = D.ground(ax, first, TARGET, y=0.0, organism=organism, labels="fives", top=1.0,
                     marked={TARGET: "dated"})
    releases = sorted({a for (_, a) in rows})
    x0, x1 = scale.span
    xs = [scale.x(a) for a in releases]

    def strip(words, base, height, ticks, colour=None, hi=None, shown=None):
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
        ax.annotate(words, (x1, at(hi)), xytext=(0, 1.6), textcoords="offset points", ha="right",
                    va="bottom", fontsize=style.SIZE["small"], color=colour or style.SECONDARY, annotation_clip=False)
        return at

    # not on the right gene, the routes and the best relabeling
    at = strip("not on the right gene", 0.6, 0.26, (0, 0.01, 0.02), hi=0.024)
    ax.plot(xs, [at(_wrong(rows[("oracle", a)])) for a in releases], color=style.SECONDARY, linewidth=style.LINE,
            dashes=(2.0, 1.6), zorder=3)
    for k, (route, _, kind, dated) in enumerate(ROUTES):
        _series(ax, xs, [at(_wrong(rows[(route, a)])) for a in releases], kind, dated, z=6 + 0.1 * k,
                weight="focus" if kind == "idtrack" else "context")
    # on another gene
    at = strip("on another gene", 0.33, 0.12, (0, 0.001, 0.002), style.HARM, shown=(0, 0.002))
    for route, _, kind, dated in ROUTES:  # the open triangle over the square, so that it stays open where they meet
        _series(ax, xs, [at(float(rows[(route, a)]["another_gene_share"])) for a in releases], kind, dated,
                color=style.HARM, z={"other": 6.15, "careful": 6.0, "idtrack": 6.3}[kind])
    # IDTrack less the record, on the right gene, with its interval
    at = strip(f"IDTrack minus {D.TIERS[1]}, points on the right gene", 0.02, 0.16, (-0.001, 0, 0.002),
               hi=0.0024, shown=(0, 0.002))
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


def _library_ys(top: float, bottom: float) -> tuple[list[tuple[str, str, bool, float]], float]:
    """The rows' heights (inches of an axis whose data units are inches): (library, words, pooled, y)."""
    pitch = (top - bottom) / (len(LIBRARY_ROWS) + 0.4)
    out, y = [], top - pitch / 2
    for lib, words in LIBRARY_ROWS:
        if lib == "all_mus_musculus":
            y -= 0.4 * pitch
        out.append((lib, words or SHOWN[lib], words is not None, y))
        y -= pitch
    return out, pitch


def _labels(ax, rows, pitch: float, width: float) -> None:
    """The libraries' words, the pooled rows in bold, each organism's rows on a band of alternate rows."""
    for k, (lib, words, pooled, yl) in enumerate(rows):
        _text(ax, 0 if pooled else 0.06, yl, words, fontweight="bold" if pooled else "normal")


LABEL_C = 1.0
"""The room (inches) of the libraries' words of panel c."""
LABEL_D = 0.02
"""The room (inches) left of panel d's bars: its rows are panel c's, read from c's words."""


def libraries(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    w, h = right - left, top - bottom
    ax = _canvas(fig, left, bottom, w, h)
    try:
        shares = {lib: _shares(src, lib) for lib, _ in LIBRARY_ROWS}
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    gap = 0.12
    col_w = (w - LABEL_C - gap - 0.06) / 2
    cols = ((LABEL_C, "within one assembly,\nfrom 93 (mouse: 104)", WITHIN, (0, 0.01, 0.02), False),
            (LABEL_C + col_w + gap, "across the change,\nfrom 75 (mouse: 102)", ACROSS, (0, 0.02, 0.04), True))
    rows, pitch = _library_ys(h - HEADS, AXIS)
    _labels(ax, rows, pitch, w)
    ax.plot([0.03, 0.03], [h - 0.09, h - 0.03], color=style.SECONDARY, linewidth=0.8)
    _text(ax, 0.08, h - 0.06, BEST, color=style.SECONDARY)
    for x0, head, pairs, ticks, across in cols:
        def at(v, x0=x0, hi=ticks[-1]):
            return x0 + col_w * v / hi
        _head(ax, x0, h, head, across)
        for t_ in ticks[1:]:
            ax.plot([at(t_)] * 2, [AXIS - 0.04, h - HEADS + 0.02], color=style.HAIRLINE, linewidth=style.LINE,
                    zorder=0)
        _axis(ax, x0, x0 + col_w, AXIS - 0.04, ticks, at, [_pct(t_) for t_ in ticks], "not on the right gene")
        for lib, _, pooled, yl in rows:
            got = shares[lib]
            a = pairs["mus_musculus" if lib in MOUSE or lib == "all_mus_musculus" else "homo_sapiens"]
            best = at(_wrong(got[("oracle", a)]))
            ax.plot([best, best], [yl - 0.3 * pitch, yl + 0.3 * pitch], color=style.SECONDARY, linewidth=0.8,
                    zorder=5)
            for k, (route, _, kind, dated) in enumerate(ROUTES):
                _mark(ax, at(_wrong(got[(route, a)])), yl, kind, dated, z=6 + 0.1 * k)


def kept_id(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Per library, the molecules of the kept-id genes that the record and IDTrack put on another gene: a thin
    orange bar each, the route's mark at its end, both values in their columns."""
    w, h = right - left, top - bottom
    ax = _canvas(fig, left, bottom, w, h)
    try:
        shares = {lib: _shares(src, lib, part="kept_id_moved") for lib, _ in LIBRARY_ROWS}
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    columns = 0.74
    x0, x1 = LABEL_D, w - columns - 0.08

    def at(v):
        return x0 + (x1 - x0) * v
    rows, pitch = _library_ys(h - HEADS, AXIS)  # the rows of panel c, read from its words
    record_x, idtrack_x = w - columns + 0.3, w - 0.02
    renderer = fig.canvas.get_renderer()
    for (_, words, kind, dated), x in ((ROUTES[1], record_x), (ROUTES[2], idtrack_x)):
        words = D.TIERS[1] if kind == "careful" else words
        t = _text(ax, x, h - HEADS + 0.03, words, color=style.INK if kind == "idtrack" else style.SECONDARY,
                  ha="right", va="bottom", fontweight="bold" if kind == "idtrack" else "normal")
        _mark(ax, x - t.get_window_extent(renderer).width / fig.dpi - 0.05, h - HEADS + 0.068, kind, dated)
    for t in (0.5, 1.0):
        ax.plot([at(t)] * 2, [AXIS - 0.04, h - HEADS + 0.02], color=style.HAIRLINE, linewidth=style.LINE, zorder=0)
    for lib, _, pooled, yl in rows:
        values = []
        for (route, _, kind, dated), dy in ((ROUTES[1], 0.2), (ROUTES[2], -0.2)):
            v = float(shares[lib][(route, KEPT)]["another_gene_share"])
            values.append(v)
            yb = yl + dy * pitch
            ax.add_patch(Rectangle((x0, yb - 0.007), at(v) - x0, 0.014, facecolor=style.HARM, edgecolor="none",
                                   zorder=3))
            D.mark(ax, at(v), yb, kind, dated, 2.6 if kind == "careful" else 2.4)
        weight = "bold" if pooled else "normal"
        _text(ax, record_x, yl, D.percent(values[0], 1), ha="right", fontweight=weight)
        _text(ax, idtrack_x, yl, D.percent(values[1], 1), ha="right", fontweight="bold")
    _axis(ax, x0, x1, AXIS - 0.04, (0, 0.5, 1.0), at, ["0", "50%", "100%"], "molecules on another gene",
          colour=style.HARM)


# ---- e: the genes whose id is kept while their molecules moved, as cases ----------------------------------------

def _unit(ax, x: float, y: float, size: float, how: str) -> None:
    """One unit of a unit chart centred at (x, y): "another" (orange: on another gene) or "tie" (the tie's mark: half
    filled in ink, a tie that holds the right gene beside another)."""
    h = size / 2
    if how == "tie":
        D.tied(ax, x - h, y - h, size, size)
        return
    ax.add_patch(Rectangle((x - h, y - h), size, size, facecolor=style.HARM, edgecolor=style.HARM, linewidth=0.5,
                           zorder=4))


def kept_cases(fig, src: Sources, top: float, bottom: float) -> None:
    """Left, the locus of one kept-id gene of one library at two releases (`cases_fig2.json`): its models, its
    molecules and each route's verdict on them. Middle, the held-out detected genes of that library that exact
    matching by gene id puts on another gene, as units, by what Ensembl's record walked and IDTrack return for them.
    Right, over the nine human libraries, IDTrack's answers for every detected gene of the class (a kept id whose
    molecules moved), as units, and under them, over every gene of the class, detected or not, IDTrack's ties and how
    many hold the molecules' gene (analyses after the held-out half was opened)."""
    left = style.MARGIN + 0.02
    nine = "after.recount.libraries_kept_id"
    y = D.heading(fig, "e", src.words(
        "in nine human libraries, IDTrack marks {aftk:" + nine + ".idtrack.tie_with_gene}† of {aftn:" + nine +
        ".idtrack.tie_with_gene} detected genes of a kept id whose molecules moved",
        bare="IDTrack marks with a tie the genes of a kept id whose molecules moved"), left, top)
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
    x0, x1 = 0.17, 2.47
    D.tinted(ax, x0, 0.0, x1 - x0, height, "event", "kept id, molecules on another gene", rounding=0.03, z=0)
    models = [locus["a"]] + list(locus["b"])
    span = (min(m["start"] for m in models), max(m["end"] for m in models))
    pad = 0.03 * (span[1] - span[0])
    span = (span[0] - pad, span[1] + pad)
    m0, m1 = x0 + 0.74, x0 + 1.07
    takes = {g["gene"]: g["molecules"] for g in locus["goes_to"]}
    later = sorted(locus["b"], key=lambda m: -takes.get(m["gene"], 0))
    rows = [(locus["a"], loci["a"], locus["molecules"], style.MUTED)] + [
        (m, loci["b"], takes.get(m["gene"], 0), style.INK) for m in later]
    pitch = (height - 0.06) / len(rows)
    ys = [height - 0.03 - (k + 0.5) * pitch for k in range(len(rows))]
    for (model, release, n, color), yy in zip(rows, ys):
        D.gene_model(ax, m0, m1, yy, model["start"], model["end"], model["exons"], model["strand"], span,
                     color=color, height=3.6)
        _text(ax, x0 + 0.05, yy + lead / 2, f"{model['name']}, release {release}", fontweight="bold")
        _text(ax, x0 + 0.05, yy - lead / 2, model["gene"], color=style.SECONDARY)
        if n:
            D.molecules(ax, m1 + 0.08, yy - 0.03, n, 100, columns=4, dx=2.6, dy=2.2)
            _text(ax, m1 + 0.16, yy - 0.005, D.count(n))
        else:
            _text(ax, m1 + 0.04, yy - 0.005, "none", color=style.SECONDARY)
    vx = x0 + 1.47
    routes = (("exact_id", "gene id"), ("exact_symbol", "name"), ("idtrack", "IDTrack"),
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
    # the misplaced genes of the library, as units
    ux = 2.56
    size, step = 0.042, 0.054
    rec = src.after("after.recount.pilot_misplaced.record.another_gene")
    tie = src.after("after.recount.pilot_misplaced.idtrack.tie_with_gene")
    kept = src.after("after.recount.pilot_misplaced.idtrack.another_gene")
    _text(ax, ux, height - 0.01, src.words(
        "one library: {recount.kept_id_genes} of {fig2.unseen.detected} detected\ngenes that the join puts on "
        "another gene",
        bare="one library: the detected genes that\nthe join puts on another gene"), color=style.SECONDARY,
        va="top")
    uy1, uy2 = height - 0.34, height - 0.55
    _text(ax, ux, uy1 + 0.085, D.TIERS[1])
    for k in range(int(rec.k)):
        _unit(ax, ux + 0.022 + k * step, uy1, size, "another")
    end = ux + 0.022 + int(rec.n) * step - 0.01
    _text(ax, end, uy1, src.words("{aftk:after.recount.pilot_misplaced.record.another_gene}† the kept id"))
    _text(ax, ux, uy2 + 0.085, "IDTrack", fontweight="bold")
    for k in range(int(tie.k)):
        _unit(ax, ux + 0.022 + k * step, uy2, size, "tie")
    for k in range(int(kept.k)):
        _unit(ax, ux + 0.022 + (int(tie.k) + k) * step, uy2, size, "another")
    _text(ax, end, uy2 + lead / 2, src.words("{aftk:after.recount.pilot_misplaced.idtrack.tie_with_gene}† ties with "
                                             "its gene"))
    _text(ax, end, uy2 - lead / 2, src.words("{aftk:after.recount.pilot_misplaced.idtrack.another_gene}† the kept "
                                             "id"))
    # the nine libraries: IDTrack's answer for every such gene, as units, and its ties
    bx = 4.12
    tie9 = src.after(nine + ".idtrack.tie_with_gene")
    kept9 = src.after(nine + ".idtrack.another_gene")
    _text(ax, bx, height - 0.01, "nine libraries: IDTrack’s\nanswers for such genes", color=style.SECONDARY,
          va="top")
    per_row, s9, st9 = 17, 0.045, 0.055  # large enough that a tie's half fill prints, within the sheet's margin
    units = ["tie"] * int(tie9.k) + ["another"] * int(kept9.k)
    for k, how in enumerate(units):
        row, col = divmod(k, per_row)
        _unit(ax, bx + 0.02 + col * st9, height - 0.25 - row * st9, s9, how)
    rows9 = (len(units) - 1) // per_row + 1
    # under them, every such gene, detected or not: IDTrack's ties and those that hold the molecules' gene
    _text(ax, bx, height - 0.25 - (rows9 - 1) * st9 - s9 / 2 - 0.035, src.words(
        "of all {aftn:after.recount.libraries_kept_id_every_gene.idtrack_ties}, detected or not,\n"
        "IDTrack ties {aftk:after.recount.libraries_kept_id_every_gene.idtrack_ties}†; "
        "{aftk:after.recount.libraries_kept_id_every_gene.idtrack_ties_with_gene}† hold\nthe molecules’ gene"),
        color=style.INK, va="top")


# ---- f: the second rule of assignment ---------------------------------------------------------------------------

SECOND = (("exact_symbol", "by name", "usual", False), ("hgnchelper", "HGNChelper", "usual", False),
          ("exact_id", "by gene id", "other", False), ("overlap", "by gene models", "careful", True),
          ("release_aware_tiers", D.TIERS[1], "careful", True), ("idtrack", "IDTrack", "idtrack", True),
          ("oracle", BEST, None, None))
"""The routes of the panel of the second rule, in the order of Fig. 3c (the overlap of gene models as Fig. 3a
draws it)."""


PALE = style.HAIRLINE
"""The second rule's marks: each route's mark in the palest grey."""


def second_rule(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    y = D.heading(fig, "f", "with half the read in the gene’s span, more\nmolecules leave their gene, in the same "
                  "order", left, top, "human, pooled; dark: half the read in its exons; pale: in its span")
    w, h = right - left, y - GAP - bottom
    ax = _canvas(fig, left, bottom, w, h)
    try:
        rules = {rule: _shares(src, "all_homo_sapiens", rule=rule) for rule in ("exon50", "genebody50")}
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    label_w, gap = 0.76, 0.12
    col_w = (w - label_w - gap - 0.08) / 2
    rows_top, rows_bottom = h - HEADS, AXIS
    pitch = (rows_top - rows_bottom) / len(SECOND)
    ys = [rows_top - pitch * (k + 0.5) for k in range(len(SECOND))]
    for (_, words, kind, _), yl in zip(SECOND, ys):
        _text(ax, 0.16, yl, words, fontweight="bold" if kind == "idtrack" else "normal")
    cols = ((label_w, f"within one assembly,\n93 to {TARGET}", 93, False),
            (label_w + col_w + gap, f"across the change of\nassembly, 75 to {TARGET}", 75, True))
    hi = 0.08
    for x0, head, a, across in cols:
        def at(v, x0=x0):
            return x0 + col_w * v / hi
        _head(ax, x0, h, head, across)
        for t in (0.02, 0.04, 0.06, 0.08):
            ax.plot([at(t)] * 2, [rows_bottom - 0.04, rows_top + 0.02], color=style.HAIRLINE, linewidth=style.LINE,
                    zorder=0)
        _axis(ax, x0, x0 + col_w, rows_bottom - 0.04, (0, 0.04, 0.08), at, ["0", "4%", "8%"],
              "not on the right gene")
        for (route, _, kind, dated), yl in zip(SECOND, ys):
            first = at(_wrong(rules["exon50"][(route, a)]))
            second = at(_wrong(rules["genebody50"][(route, a)]))
            ax.plot([first, second], [yl, yl], color=style.HAIRLINE, linewidth=0.8, zorder=2, solid_capstyle="butt")
            if kind:
                D.mark(ax, second, yl, kind, dated, 2.9 if kind == "careful" else 2.6, color=PALE, z=4)
                D.mark(ax, first, yl, kind, dated, 2.9 if kind == "careful" else 2.6)
            else:
                for x, colour in ((second, PALE), (first, style.SECONDARY)):
                    ax.plot([x, x], [yl - 0.3 * pitch, yl + 0.3 * pitch], color=colour, linewidth=0.8, zorder=4)
    for (_, _, kind, dated), yl in zip(SECOND, ys):
        if kind:
            D.mark(ax, 0.06, yl, kind, dated, 2.9 if kind == "careful" else 2.6)
        else:
            ax.plot([0.06, 0.06], [yl - 0.3 * pitch, yl + 0.3 * pitch], color=style.SECONDARY, linewidth=0.8)


# ---- g: retired ids by the class of their place -----------------------------------------------------------------

CLASSES = (("one", "one gene"), ("dominant", "one gene holds most"), ("below_share", "one gene, under half"),
           ("several", "several genes"), ("none", "no gene"), ("unmapped", "no place"))
"""The classes of a retired id's place on the newer assembly (`families/d/place.py`), in words: its exons carried
over by the chain overlap one gene with half of their bases, several genes of which one holds most, one gene with
less than half, several of which none holds most, no gene; or the chain gives them no place."""
NAMERS = (("place", "its place", "careful"), ("sequence", "its sequence", "careful"),
          ("idtrack", "IDTrack", "idtrack"))
"""The three that name a gene for a retired id: its place and its sequence (the careful route's two instruments,
a bar in its grey) and IDTrack, whose answers where the record ends rest on inferred links (hatched green): the
place of the careful route is any overlap of the old gene's exons carried onto the newer assembly, IDTrack answers
only where an inferred link holds, which the panel's note says, since it is why IDTrack names fewer."""


def retired(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    # why IDTrack names fewer than the place does: the place is any overlap, IDTrack's answer here an inferred link
    y = D.heading(fig, "g", "retired ids where the record ends: IDTrack\nalso names the gene where no one gene\n"
                  "holds the old place", left, top,
                  "its place: any overlap; IDTrack: an inferred link alone")
    w, h = right - left, y - GAP - bottom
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
    label_w, count_w, gap = 0.82, 0.3, 0.09
    col_w = (w - label_w - count_w - 3 * gap - 0.02) / 3
    rows_top, rows_bottom = h - HEADS, 0.09
    pitch = (rows_top - rows_bottom) / (len(CLASSES) + 1)
    xs = [label_w + count_w + gap * (k + 1) + col_w * k for k in range(3)]
    bar_room = col_w - 0.2
    _head(ax, 0, h, "at the old place", False)
    _head(ax, label_w + count_w - 0.02, h, "ids", False, ha="right")
    for (_, words, kind), x0 in zip(NAMERS, xs):
        _head(ax, x0, h, f"right by\n{words}", False, color=style.INK if kind == "idtrack" else style.SECONDARY,
              fontweight="bold" if kind == "idtrack" else "normal")
    bar = 0.05
    for k, (cls, words) in enumerate(CLASSES):
        yl = rows_top - pitch * (k + 0.5 + (k >= 2))
        if k == 2:
            _text(ax, 0, yl + pitch, "no one gene", color=style.SECONDARY)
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
    """In the units of an analysis, a strip across the sheet: the cluster markers of one library joined by symbol,
    one mark each (reached, in the usual route's grey; lost, the dashed open square of a loss; no single gene at the
    release asked for), each kind named beside them, and the detected genes a join by symbol and a join by gene id
    lose, as counts with their marks."""
    y = D.heading(fig, "h", src.words(
        "a join by name loses {recount.symbol_lost_markers} of {recount.cluster_markers} cluster markers and "
        "{recount.symbol_lost_genes} of {recount.detected_genes} detected genes",
        bare="a join by name loses cluster markers and detected genes"), left, top)
    w, h = right - left, y - bottom
    ax = blank(fig, left, bottom, w, h, xlim=(0, w), ylim=(0, h))
    try:
        found = src.table(SCORES, fold="both", part="markers", route="exact_symbol")
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    if len(found) != 1:
        raise ValueError(f"{SCORES}: {len(found)} rows hold the markers joined by symbol")
    markers = found[0]
    n, kept = int(markers["genes"]), int(markers["verdict_right"])
    lost, nowhere = int(markers["verdict_lost"]), int(markers["verdict_no_gene_at_b"])
    if kept + lost + nowhere != n:
        raise ValueError("the markers' verdicts do not add up to the markers")
    lines, pitch, size = 3, 0.075, 0.058
    x0, yy = 0.16, h - 0.015
    ys = [yy - (k + 0.5) * pitch for k in range(lines)]
    edge, _ = D.units(ax, x0, yy, [(kept, "grey", ""), (lost, "lost", ""), (nowhere, "light", "")],
                      columns=-(-n // lines), pitch=pitch, size=size, key=None)
    # each kind of mark, named beside the marks
    kx = edge + 0.12
    for ky, (how, words) in zip(ys, (("grey", "reached"),
                                     ("lost", src.words("lost: {recount.symbol_lost_markers}", bare="lost")),
                                     ("light", f"no single gene at {TARGET}"))):
        D.units(ax, kx, ky + size / 2, [(1, how, "")], columns=1, pitch=size, size=size, key=None)
        _text(ax, kx + size + 0.04, ky, words)
    # the detected genes lost, as counts with their marks
    gx = kx + 1.45
    _text(ax, gx, ys[0], src.words("detected genes lost, of {recount.detected_genes}", bare="detected genes lost"),
          color=style.SECONDARY)
    for ry, (kind, words, key) in zip(ys[1:], (("usual", "by name", "recount.symbol_lost_genes"),
                                               ("other", "by gene id", "recount.id_lost_genes"))):
        D.mark(ax, gx + 0.03, ry, kind, False, 3.0)
        _text(ax, gx + 0.1, ry, words)
        _text(ax, gx + 0.95, ry, src.words("{" + key + "}"), fontweight="bold", ha="right")


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    right = style.WIDTH - 0.04
    left = style.MARGIN + 0.02
    lift = 0.05  # the last strip stands clear of the sheet's bottom edge: every panel under a and b is lifted
    by_release(fig, src, "a", "homo_sapiens", top=HEIGHT - 0.055, bottom=4.87 + lift, left=left, right=2.58,
               key=True)
    by_release(fig, src, "b", "mus_musculus", top=HEIGHT - 0.055, bottom=4.87 + lift, left=2.68, right=right,
               key=False)
    # c and d: the libraries, each panel with its own words of the rows
    split = 2.95
    after = "after.recount.libraries_kept_id_every_gene"
    top_cd = 4.79 + lift
    y_c = D.heading(fig, "c", src.words(
        "in all {recount.libraries_within_word} libraries, IDTrack and " + D.TIERS[1] + "\nkeep more molecules than a "
        "join by gene id",
        bare="in every library, IDTrack and " + D.TIERS[1] + "\nkeep more molecules on their gene than\na join by gene id"),
        left, top_cd)
    y_d = D.heading(fig, "d", src.words(
        "where an id is kept while its\nmolecules moved, " + D.TIERS[1] + "\nmisplace {aft:" + after +
        ".record_molecules_another_gene}†, IDTrack {aft:" + after + ".idtrack_molecules_another_gene}†",
        bare="where an id is kept while its\nmolecules moved, " + D.TIERS[1] + "\nmisplace more of them than IDTrack"),
        split + 0.1, top_cd)
    plot_top = min(y_c, y_d) - GAP
    libraries(fig, src, top=plot_top, bottom=2.82 + lift, left=left, right=split)
    kept_id(fig, src, top=plot_top, bottom=2.82 + lift, left=split + 0.1, right=right)
    kept_cases(fig, src, top=2.78 + lift, bottom=1.94 + lift)
    second_rule(fig, src, top=1.88 + lift, bottom=0.42 + lift, left=left, right=2.5)
    retired(fig, src, top=1.88 + lift, bottom=0.42 + lift, left=2.6, right=right)
    in_units(fig, src, top=0.38 + lift, bottom=0.015 + lift, left=left, right=right)
    return fig
