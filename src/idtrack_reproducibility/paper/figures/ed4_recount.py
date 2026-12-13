"""Extended Data Figure 4 of the paper: the same reads counted again, in every library and every pair of releases.

It carries what Fig. 3c and Fig. 6h summarize, library by library and release by release:

- a, human, every counted release joined to the target: each route's molecules not on the right gene and on another
  gene, pooled over the human libraries, and one call less Ensembl's record with its interval (`by_release`);
- b, the same for mouse (`by_release`);
- c, every library, within one assembly and across its change: each route's molecules not on the right gene
  (`libraries`);
- d, the second rule of assignment (half the read in the gene's span) beside the first (half in its exons)
  (`second_rule`);
- e, genes whose id the later release keeps while their molecules moved to another id, library by library
  (`kept_id`);
- f, retired ids where Ensembl's record ends, by the class of their place on the newer assembly (`retired`).

Source: the experiment `recount` (truth: by recounting; docs/experiments/recount.md). Every share is the held-out
half's; the comparators' rows are in the published intervals, IDTrack's in their sealed twins.
"""
from __future__ import annotations

from collections import defaultdict
from pathlib import Path

from matplotlib.patches import Rectangle

from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper.figures import blank, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources
from idtrack_reproducibility.target import TARGET

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "draw"]

HEIGHT = 6.69
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 6
"""The number of lettered panels."""
HEADLINE = ("Counted again, every library: molecules on the right gene and on another gene by route, the second "
            "rule of assignment, mouse, retired ids by the class of their place.")

INTERVALS = "results/experiments/recount/tables/{label}/intervals.tsv"
INTERVALS_HELD = "results/experiments/sealed/recount/tables/{label}/intervals_sealed.tsv"
PAIRED_HELD = "results/experiments/sealed/recount/tables/{label}/intervals_paired_sealed.tsv"
RETIRED = "results/experiments/sealed/recount/retired/{label}/homo_sapiens_by_place_class_sealed.tsv"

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
"""The older release of the pair of the kept ids (Fig. 6h): 93 for both organisms, across the change of assembly for
mouse."""

ROUTES = (("exact_id", "by gene id", "usual", False), ("release_aware_tiers", "Ensembl’s record", "careful", True),
          ("idtrack", "one call", "idtrack", True))
"""The routes of the panels by release and by library: the recount's route, its words, its kind (the mark: a
diamond for the usual route, a square for the careful one, a circle for one call) and its fill (filled where the
route reads the list at its release)."""
BEST = "best relabeling"
GAP = 0.1
"""The room (inches) between a panel's note and what it draws."""
HEADS = 0.24
"""The room (inches) of the columns' heads over the rows."""
AXIS = 0.3
"""The room (inches) of a value axis with its label under the rows."""
LABEL_W = 1.0
"""The room (inches) of the libraries' words left of panel c."""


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


def _text(ax, x, y, words, color=style.INK, **kw):
    kw.setdefault("ha", "left")
    kw.setdefault("va", "center")
    return ax.text(x, y, words, fontsize=style.SIZE["small"], color=color, linespacing=1.0, **kw)


def _axis(ax, x0: float, x1: float, y: float, ticks, at, words, label: str | None = None,
          colour: str = style.SECONDARY) -> None:
    """A value axis on a blank axis in inches: a rule from x0 to x1 at y, ticks at `at(t)` for each of `ticks`, their
    words under them and the axis's label under those."""
    ax.plot([x0, x1], [y, y], color=style.SECONDARY, linewidth=style.LINE, solid_capstyle="butt", zorder=2)
    for t, w in zip(ticks, words):
        ax.plot([at(t)] * 2, [y, y - 0.025], color=style.SECONDARY, linewidth=style.LINE, zorder=2)
        _text(ax, at(t), y - 0.04, w, color=style.SECONDARY, ha="center", va="top")
    if label:
        _text(ax, (x0 + x1) / 2, y - 0.13, label, color=colour, ha="center", va="top")


def _pct(t: float) -> str:
    return "0" if t == 0 else D.percent(t, 0 if round(t * 100, 6) == int(round(t * 100)) else 1)


def _assembly(ax, x: float, y: float) -> None:
    """The glyph of a change of genome assembly (an open diamond in its hue) at (x, y) of a blank axis."""
    D.knot(ax, "assembly", x, y, size=4.0)


def _key(fig, left: float, y: float, entries, ax=None) -> None:
    """The routes' marks in one line from (`left`, `y`) inches (of the sheet, or of `ax` where its data units are
    inches): each (kind, dated, words) its mark and its words, a kind of None a dashed line (the best
    relabeling)."""
    if ax is None:
        ax = blank(fig, left, y - 0.05, style.WIDTH - left - 0.02, 0.1, xlim=(0, style.WIDTH - left - 0.02),
                   ylim=(-0.05, 0.05))
        left, y = 0.0, 0.0
    x = left + 0.03
    for kind, dated, words in entries:
        if kind:
            D.mark(ax, x, y, kind, dated, 3.0 if kind == "careful" else 2.7)
        else:
            ax.plot([x - 0.04, x + 0.04], [y, y], color=style.SECONDARY, linewidth=style.LINE, dashes=(2.0, 1.6))
        t = _text(ax, x + 0.06, y, words, color=style.SECONDARY)
        x += 0.06 + t.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi + 0.12


def _head(ax, x: float, top: float, words: str, across: bool) -> None:
    """A column's head in grey, its top at `top`; a column across the change of assembly carries that change's
    glyph before its words."""
    if across:
        _assembly(ax, x + 0.03, top - 0.035)
        x += 0.08
    _text(ax, x, top, words, color=style.SECONDARY, va="top")


# ---- a, b: every counted release ----------------------------------------------------------------------------------

def by_release(fig, src: Sources, letter: str, organism: str, top: float, bottom: float, left: float,
               right: float, key: bool) -> None:
    human = organism == "homo_sapiens"
    if human:
        title = src.words(
            "human: the older the release, the more molecules\nleave their gene; one call is level with Ensembl’s "
            "record\nfrom 93 ({valc:recount.pooled.within_margin} points) and ahead of it from 75 "
            "({valc:recount.pooled.across_margin})",
            bare="human: the older the release, the more molecules\nleave their gene; one call is level with "
                 "Ensembl’s\nrecord within one assembly and ahead of it across")
    else:
        title = ("mouse: one call is level with Ensembl’s record\nor ahead of it; both keep molecules that a "
                 "join\nby gene id loses across the change of assembly")
    pool = "nine human libraries" if human else "two mouse libraries"
    y = D.heading(fig, letter, title, left, top,
                  f"truth: by recounting; held-out molecules of the {pool},\npooled; each release joined to "
                  f"{TARGET}" if human else
                  "truth: by recounting; held-out molecules of the two mouse\nlibraries, pooled; each release joined "
                  f"to {TARGET}; marks as in a")
    y -= 0.03
    if key:
        _key(fig, left + 0.16, y - 0.05, [(kind, dated, words) for _, words, kind, dated in ROUTES]
             + [(None, None, BEST)])
    y -= 0.12
    first = ACROSS[organism] if human else 84
    ax = blank(fig, left + 0.36, bottom + 0.24, right - left - 0.38, y - 0.1 - bottom - 0.24, ylim=(0, 1))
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
        ax.annotate(words, (x1, at(ticks[-1])), xytext=(0, 1.2), textcoords="offset points", ha="right",
                    va="bottom", fontsize=style.SIZE["small"], color=colour or style.SECONDARY, annotation_clip=False)
        return at

    # not on the right gene, the routes and the best relabeling
    at = strip("not on the right gene", 0.57, 0.33, (0, 0.01, 0.02), hi=0.024)
    ax.plot(xs, [at(_wrong(rows[("oracle", a)])) for a in releases], color=style.SECONDARY, linewidth=style.LINE,
            dashes=(2.0, 1.6), zorder=3)
    for route, _, kind, dated in ROUTES:
        D.series(ax, xs, [at(_wrong(rows[(route, a)])) for a in releases], kind, dated,
                 size=2.9 if kind == "careful" else 2.6, weight="focus" if kind == "idtrack" else "context")
    # on another gene
    at = strip("on another gene", 0.32, 0.11, (0, 0.002), style.HARM)
    for route, _, kind, dated in ROUTES:
        D.series(ax, xs, [at(float(rows[(route, a)]["another_gene_share"])) for a in releases], kind, dated,
                 color=style.HARM, size=2.9 if kind == "careful" else 2.4, weight="context")
    # one call less the record, on the right gene, with its interval
    at = strip("one call less Ensembl’s record, points on the right gene", 0.05, 0.15, (-0.001, 0, 0.002),
               hi=0.0024, shown=(0, 0.002))
    for a in releases:
        r = paired[a]
        x = scale.x(a)
        ax.plot([x, x], [at(float(r["low"])), at(float(r["high"]))], color=style.INK, linewidth=0.8, zorder=4,
                solid_capstyle="butt")
        D.mark(ax, x, at(float(r["difference"])), "idtrack", True, 2.4)


# ---- c, d: every library ----------------------------------------------------------------------------------------

LIBRARY_ROWS = (("all_homo_sapiens", "the nine human libraries"), *((lib, None) for lib in HUMAN),
                ("all_mus_musculus", "the two mouse libraries"), *((lib, None) for lib in MOUSE))
"""The rows that panels c and d share: each organism's libraries pooled (in bold), then each library."""


def _library_ys(top: float, bottom: float) -> tuple[list[tuple[str, str, bool, float]], float]:
    """The shared rows' heights (inches of an axis whose data units are inches): (library, words, pooled, y)."""
    pitch = (top - bottom) / (len(LIBRARY_ROWS) + 0.4)
    out, y = [], top - pitch / 2
    for k, (lib, words) in enumerate(LIBRARY_ROWS):
        if lib == "all_mus_musculus":
            y -= 0.4 * pitch
        out.append((lib, words or SHOWN[lib], words is not None, y))
        y -= pitch
    return out, pitch


def libraries(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    w, h = right - left, top - bottom
    ax = blank(fig, left, bottom, w, h, xlim=(0, w), ylim=(0, h))
    try:
        shares = {lib: _shares(src, lib) for lib, _ in LIBRARY_ROWS}
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    label_w, gap = LABEL_W, 0.1
    col_w = (w - label_w - gap - 0.02) / 2
    cols = ((label_w, "within one assembly,\nfrom 93 (mouse: 104)", WITHIN, (0, 0.01, 0.02), False),
            (label_w + col_w + gap, "across the change,\nfrom 75 (mouse: 102)", ACROSS, (0, 0.02, 0.04), True))
    rows, pitch = _library_ys(h - HEADS, AXIS)
    for lib, words, pooled, yl in rows:
        _text(ax, 0 if pooled else 0.06, yl, words, fontweight="bold" if pooled else "normal")
    for x0, head, pairs, ticks, across in cols:
        def at(v, x0=x0, hi=ticks[-1]):
            return x0 + col_w * v / hi
        _head(ax, x0, h, head, across)
        for t_ in ticks[1:]:
            ax.plot([at(t_)] * 2, [AXIS - 0.04, h - HEADS], color=style.HAIRLINE, linewidth=style.LINE, zorder=0)
        _axis(ax, x0, x0 + col_w, AXIS - 0.04, ticks, at, [_pct(t_) for t_ in ticks], "not on the right gene")
        for lib, _, pooled, yl in rows:
            got = shares[lib]
            a = pairs["mus_musculus" if lib in MOUSE or lib == "all_mus_musculus" else "homo_sapiens"]
            best = at(_wrong(got[("oracle", a)]))
            ax.plot([best, best], [yl - 0.32 * pitch, yl + 0.32 * pitch], color=style.SECONDARY, linewidth=0.8,
                    zorder=7)
            for route, _, kind, dated in ROUTES:
                D.mark(ax, at(_wrong(got[(route, a)])), yl, kind, dated, 3.3 if kind == "careful" else 2.7,
                       z=6 if kind == "idtrack" else 5)


def kept_id(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    w, h = right - left, top - bottom
    ax = blank(fig, left, bottom, w, h, xlim=(0, w), ylim=(0, h))
    try:
        shares = {lib: _shares(src, lib, part="kept_id_moved") for lib, _ in LIBRARY_ROWS}
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    x0, x1 = 0.04, w - 0.1

    def at(v):
        return x0 + (x1 - x0) * v
    rows, pitch = _library_ys(h - HEADS, AXIS)
    _head(ax, x0, h, f"the genes whose id {TARGET} keeps while their molecules moved, {KEPT} to {TARGET}:", False)
    _key(fig, x0 - 0.03, h - 0.125, [(kind, dated, words) for _, words, kind, dated in ROUTES[1:]], ax=ax)
    for t in (0.5, 1.0):
        ax.plot([at(t)] * 2, [AXIS - 0.04, h - HEADS], color=style.HAIRLINE, linewidth=style.LINE, zorder=0)
    for lib, _, pooled, yl in rows:
        for (route, _, kind, dated), dy in ((ROUTES[1], 0.19), (ROUTES[2], -0.19)):
            v = float(shares[lib][(route, KEPT)]["another_gene_share"])
            yb = yl + dy * pitch
            ax.add_patch(Rectangle((x0, yb - 0.008), at(v) - x0, 0.016, facecolor=style.HARM, edgecolor="none",
                                   zorder=3))
            D.mark(ax, at(v), yb, kind, dated, 2.9 if kind == "careful" else 2.6)
    _axis(ax, x0, x1, AXIS - 0.04, (0, 0.5, 1.0), at, ["0", "50%", "100%"], "molecules on another gene",
          colour=style.HARM)


# ---- e: the second rule of assignment ---------------------------------------------------------------------------

SECOND = (("exact_symbol", "by symbol", "usual", False), ("hgnchelper", "a symbol updater", "usual", False),
          ("exact_id", "by gene id", "usual", False), ("overlap", "by gene models", "careful", True),
          ("release_aware_tiers", "Ensembl’s record", "careful", True), ("idtrack", "one call", "idtrack", True),
          ("oracle", BEST, None, None))
"""The routes of the panel of the second rule, in the order of Fig. 3c (the overlap of gene models as Fig. 3a
draws it)."""


PALE = style.HAIRLINE
"""The second rule's marks: each route's mark in the palest grey."""


def second_rule(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    y = D.heading(fig, "e", "with half the read in the gene’s span, more\nmolecules leave their gene; the routes "
                  "keep\ntheir order", left, top,
                  "truth: by recounting under each rule; held-out molecules of\nthe nine human libraries, pooled; "
                  "dark: half the read in\nthe gene’s exons (the first rule), pale: in the gene’s span")
    w, h = right - left, y - GAP - bottom
    ax = blank(fig, left, bottom, w, h, xlim=(0, w), ylim=(0, h))
    try:
        rules = {rule: _shares(src, "all_homo_sapiens", rule=rule) for rule in ("exon50", "genebody50")}
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    label_w, gap = 0.74, 0.12
    col_w = (w - label_w - gap - 0.04) / 2
    rows_top, rows_bottom = h - HEADS, AXIS
    pitch = (rows_top - rows_bottom) / len(SECOND)
    ys = [rows_top - pitch * (k + 0.5) for k in range(len(SECOND))]
    for (_, words, kind, _), yl in zip(SECOND, ys):
        _text(ax, 0, yl, words, fontweight="bold" if kind == "idtrack" else "normal")
    cols = ((label_w, f"within one assembly,\n93 to {TARGET}", 93, False),
            (label_w + col_w + gap, f"across the change of\nassembly, 75 to {TARGET}", 75, True))
    hi = 0.08
    for x0, head, a, across in cols:
        def at(v, x0=x0):
            return x0 + col_w * v / hi
        _head(ax, x0, h, head, across)
        for t in (0.02, 0.04, 0.06, 0.08):
            ax.plot([at(t)] * 2, [rows_bottom - 0.04, rows_top], color=style.HAIRLINE, linewidth=style.LINE, zorder=0)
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


# ---- f: retired ids by the class of their place -----------------------------------------------------------------

CLASSES = (("one", "one gene"), ("dominant", "one gene holds most"), ("below_share", "one gene, under half"),
           ("several", "several genes"), ("none", "no gene"), ("unmapped", "no place"))
"""The classes of a retired id's place on the newer assembly (`families/d/place.py`), in words: its exons carried
over by the chain overlap one gene with half of their bases, several genes of which one holds most, one gene with
less than half, several of which none holds most, no gene; or the chain gives them no place."""
NAMERS = (("place", "its place", "careful"), ("sequence", "its sequence", "careful"),
          ("idtrack", "one call", "idtrack"))


def retired(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    y = D.heading(fig, "f", "retired ids where the record ends: where one\ngene lies at the old place, place and "
                  "sequence\nname it, one call less often", left, top,
                  f"truth: the gene that receives most of the molecules; human,\n75 to {TARGET}; held-out ids, "
                  "each once in each of nine libraries;\nbar: names that gene, orange: names another")
    w, h = right - left, y - GAP - bottom
    ax = blank(fig, left, bottom, w, h, xlim=(0, w), ylim=(0, h))
    try:
        found = src.table(RETIRED, fold="sealed", group="record_ends")
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    total: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    for r in found:
        for column in ("units_judged", *(f"{n}_{part}" for n, _, _ in NAMERS for part in ("names", "top"))):
            total[r["place_class"]][column] += int(r[column])
    label_w, count_w, gap = 0.78, 0.3, 0.1
    col_w = (w - label_w - count_w - 3 * gap - 0.14) / 3
    rows_top, rows_bottom = h - HEADS, AXIS
    pitch = (rows_top - rows_bottom) / (len(CLASSES) + 1)
    most = max(total[c]["units_judged"] for c, _ in CLASSES)
    count_max = 200 * -(-most // 200)
    xs = [label_w + count_w + gap * (k + 1) + col_w * k for k in range(3)]
    _head(ax, 0, h, "at the old place", False)
    _head(ax, label_w, h, "ids", False)
    for (_, words, _), x0 in zip(NAMERS, xs):
        _head(ax, x0, h, f"named by\n{words}", False)
    bar = 0.05
    for k, (cls, words) in enumerate(CLASSES):
        yl = rows_top - pitch * (k + 0.5 + (k >= 2))
        if k == 2:
            _text(ax, 0, yl + pitch, "no one gene", color=style.SECONDARY)
        _text(ax, 0.06, yl, words)
        units = total[cls]["units_judged"]
        ax.add_patch(Rectangle((label_w, yl - bar / 2), count_w * units / count_max, bar, facecolor=style.MUTED,
                               edgecolor="none", zorder=3))
        for (name, _, kind), x0 in zip(NAMERS, xs):
            ax.add_patch(Rectangle((x0, yl - bar / 2), col_w, bar, facecolor=style.TINTS["grey"], edgecolor="none",
                                   zorder=1))
            if not units:
                continue
            right_share = total[cls][f"{name}_top"] / units
            other = (total[cls][f"{name}_names"] - total[cls][f"{name}_top"]) / units
            ax.add_patch(Rectangle((x0, yl - bar / 2), col_w * right_share, bar, facecolor=style.ROUTE_GREY[kind],
                                   edgecolor="none", zorder=3))
            if other > 0:
                ax.add_patch(Rectangle((x0 + col_w * right_share, yl - bar / 2), col_w * other, 0.016,
                                       facecolor=style.HARM, edgecolor="none", zorder=4))
    _axis(ax, label_w, label_w + count_w, rows_bottom - 0.04, (0, count_max),
          lambda t: label_w + count_w * t / count_max, ["0", f"{count_max:,}"])
    for x0 in xs:
        _axis(ax, x0, x0 + col_w, rows_bottom - 0.04, (0, 1), lambda t, x0=x0: x0 + col_w * t, ["", "100%"])
    _text(ax, xs[1] + col_w / 2, rows_bottom - 0.17, "of the class’s ids", color=style.SECONDARY, ha="center",
          va="top")


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    right = style.WIDTH - 0.02
    left = style.MARGIN
    by_release(fig, src, "a", "homo_sapiens", top=HEIGHT - 0.03, bottom=4.62, left=left, right=2.62, key=True)
    by_release(fig, src, "b", "mus_musculus", top=HEIGHT - 0.03, bottom=4.62, left=2.7, right=right, key=False)
    # c and d share the libraries' rows: c's words, then its two columns, then d's
    split = 2.64
    after = "after.recount.libraries_kept_id_every_gene"
    y_c = D.heading(fig, "c", src.words(
        "in each of the {recount.libraries_within_word} libraries, one call and the\nrecord keep more molecules "
        "on their gene\nthan a join by gene id",
        bare="in every library, one call and the record\nkeep more molecules on their gene than\na join by gene id"),
        left, 4.5, f"truth: by recounting; held-out molecules of each library,\neach release joined to {TARGET}; "
                   "tick: the best relabeling")
    y_d = D.heading(fig, "d", src.words(
        "where the id is kept but its molecules moved,\nthe record puts {aft:" + after +
        ".record_molecules_another_gene} of them on another\ngene, one call {aft:" + after +
        ".idtrack_molecules_another_gene}",
        bare="where the id is kept but its molecules moved,\nthe record puts more of them on another\ngene than "
             "one call"),
        split + 0.08, 4.5, "truth: by recounting; held-out molecules; analysis after\nthe "
                           "held-out half was opened (Supplementary Table 3)")
    plot_top = min(y_c, y_d) - GAP
    libraries(fig, src, top=plot_top, bottom=2.24, left=left, right=split)
    kept_id(fig, src, top=plot_top, bottom=2.24, left=split + 0.08, right=right)
    second_rule(fig, src, top=2.12, bottom=0.0, left=left, right=2.5)
    retired(fig, src, top=2.12, bottom=0.0, left=2.58, right=right)
    return fig
