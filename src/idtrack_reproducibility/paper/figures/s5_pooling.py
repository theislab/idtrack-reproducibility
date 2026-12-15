"""Supplementary Figure 5: pooling public datasets of one tissue, pair by pair. For one pair of datasets a join by gene
id loses the fewest genes; the harmonizer is for pooling many; the classifier trained on the pooled datasets is
not moved by the join; and one deposit of names alone, joined to a portal's genes, keeps every cell-type marker.

- a, every pair of the datasets by route: the genes each route loses from the pair's shared space and the rows it
  joins to two genes, every pair as a dot, the mean over pairs with its interval, and the same routes over all the
  datasets pooled (`pairs`);
- b, the pairs by the releases between their two datasets: the genes each route loses (`distance`);
- c, the downstream classifier: for each dataset held out in turn, the share of its cells a classifier trained on the
  others labels as their authors did, and that share in the harmonizer's space less in the join by name's
  (`classifier`);
- d, one deposit of names alone joined to the gene list of a portal: its cell-type markers, a row per cell type in
  two blocks side by side, each marker reached by name and by IDTrack or by IDTrack alone (`one_table`).

Sources: the experiment `integration` (docs/experiments/integration.md): its tables `pairs.tsv`, `downstream.tsv` and
the datasets' releases; it reads the open half only and has no held-out counterpart, so every number panels a to c
print is a row of the table of analyses made after the opening (`results/paper/after_opening.tsv`, part 5.8, row
8.5). Panel d reads the experiment `uc_lists` (docs/experiments/uc_lists.md): the markers of one deposit of the open
half, and the stated keys `uc_lists.portal_markers` and `uc_lists.portal_name_markers`.
"""
from __future__ import annotations

from pathlib import Path

from matplotlib.patches import Rectangle

from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper import values as V
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources, framed

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "classifier", "distance", "draw", "one_table", "pairs"]

HEIGHT = 5.42
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 4
"""The number of lettered panels."""
HEADLINE = ("Pooling public datasets of one tissue, pair by pair: for one pair a join by gene id loses the fewest "
            "genes, the classifier trained on the pooled datasets is not moved by the join, and one deposit joined "
            "to a portal's genes keeps every cell-type marker.")
LEFT = style.MARGIN + 0.012
"""The sheet's left edge of type: the least margin and a little more, so that no glyph stands within 0.04 in of
the trim."""
RIGHT = style.WIDTH - style.MARGIN - 0.012
INDENT = 0.16
"""Where a panel's title stands right of its letter (`draw.heading`)."""

PAIRS = "results/experiments/integration/scored_{label}/pairs.tsv"
UNMAPPED = 0.05
"""Panel c: a held-out dataset labeled right by name less often than this has labels the shared classes do not take
in (its bar is empty), and the bar says so in words."""
DOWNSTREAM = "results/experiments/integration/scored_{label}/downstream.tsv"
DATASETS = "results/experiments/integration/derived/datasets/datasets.tsv"
PORTAL = "results/experiments/uc_lists/derived/endtoend/{label}/GSE163837/markers.tsv"
"""The cell-type markers of one deposit of names alone joined to a portal's gene list (the experiment `uc_lists`)."""
ROUTES = (("name", "usual", False, "by name"),
          ("id", "other", False, "by gene id"),
          ("release_aware", "careful", True, "Ensembl’s gene history walked"),
          ("idtrack", "idtrack", True, "IDTrack’s harmonizer"),
          ("idtrack_names", "idtrack", True, "the harmonizer, names alone"))
"""The routes of the pairs (the experiment's names): the join by name (the usual route), the join by gene id, each
dataset's table of its own release with Ensembl's gene history walked (the careful route), IDTrack's harmonizer in
one call, and the same call given the datasets' names alone (each dataset dated by its names). Each is (route, kind
of mark, whether it reads a dataset at its release, words)."""
FOOT = 0.42
"""Where a count of zero stands on a logarithmic axis of counts: a foot left of 1, cut from it by a break."""


# ---- what the panels share ----------------------------------------------------------------------------------------


def _width(fig, text: str, size: str, bold: bool = False) -> float:
    """The width in inches of `text` set at `size` (`style.SIZE`)."""
    t = fig.text(0, 0, text, fontsize=style.SIZE[size], fontweight="bold" if bold else "normal")
    wide = t.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi
    t.remove()
    return wide


def _wrap(fig, text: str, width: float, size: str, bold: bool = False) -> str:
    """`text` broken into lines no wider than `width` inches at `size`, at spaces (a line break in `text` is kept)."""
    out = []
    for paragraph in text.split("\n"):
        line = ""
        for word in paragraph.split(" "):
            trial = f"{line} {word}".strip()
            if line and _width(fig, trial, size, bold) > width:
                out.append(line)
                line = word
            else:
                line = trial
        out.append(line)
    return "\n".join(out)


def _heading(fig, letter: str, title: str, left: float, right: float, top: float, note: str | None = None) -> float:
    """A panel's heading (`draw.heading`) with its title and note broken to the panel's width."""
    width = right - left - INDENT
    return D.heading(fig, letter, _wrap(fig, title, width, "title", bold=True), left, top,
                     _wrap(fig, note, width, "note") if note else None, indent=INDENT)


def _text(ax, x: float, y: float, text: str, size: str = "tick", color: str = style.INK, **kw):
    kw.setdefault("ha", "left")
    kw.setdefault("va", "center")
    return ax.text(x, y, text, fontsize=style.SIZE[size], color=color, linespacing=1.1, clip_on=False, **kw)


def _counts_axis(ax, top: float, ticks: tuple[float, ...], label: str | None = None) -> None:
    """A logarithmic x axis of counts from the foot (a count of zero, `FOOT`) to `top`, the foot cut from 1 by a
    break, ticks at `ticks` (0 is the foot)."""
    ax.set_xscale("log")
    ax.set_xlim(FOOT * 0.8, top)
    ax.minorticks_off()
    at = [FOOT if t == 0 else t for t in ticks]
    ax.set_xticks(at)
    ax.set_xticklabels([D.count(t) for t in ticks])
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    style.quiet(ax)
    if label:
        ax.set_xlabel(label, labelpad=2)
    # the break between the foot and 1, on the axis's line
    gap = (FOOT * 1.0) ** 0.5
    t = ax.get_xaxis_transform()
    ax.add_patch(Rectangle((gap * 0.9, -0.02), gap * 0.22, 0.04, transform=t, facecolor=style.PAPER, edgecolor="none",
                           zorder=5, clip_on=False))
    for dx in (0.93, 1.07):
        ax.plot([gap * dx * 0.97, gap * dx * 1.03], [-0.025, 0.025], transform=t, color=style.SECONDARY,
                linewidth=0.6, zorder=6, clip_on=False, solid_capstyle="butt")


def _at(value: float) -> float:
    """A count's place on a logarithmic axis of counts: a zero at the foot."""
    return FOOT if value <= 0 else value


def _jitter(i: int, spread: float) -> float:
    """A fixed small offset for the i-th of many dots of one row, so that equal values are seen as many."""
    return ((i * 0.6180339887) % 1.0 - 0.5) * spread


# ---- a. every pair of the datasets by route -----------------------------------------------------------------------


def pairs(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """Rows of routes: the genes each loses from every pair's shared space (a dot per pair, the mean with its
    interval), the mean printed, the genes lost over all the datasets pooled printed beside it, and the rows joined to
    two genes per pair (orange)."""
    table = src.table(PAIRS)
    lost = {r: src.after(f"after.integration.pairs.{r}.lost") for r, *_ in ROUTES}
    wrong = {r: src.after(f"after.integration.pairs.{r}.wrong") for r, *_ in ROUTES}
    for route, *_ in ROUTES:  # the rows the panel prints are the means of the pairs it draws
        mine = [float(p["lost"]) for p in table if p["route"] == route]
        if abs(sum(mine) / len(mine) - lost[route].value) > 1e-3 or len(mine) != lost[route].n:
            raise ValueError(f"{route}: the pairs drawn are not those the table of analyses states")
    pooled = {r: src.after(f"after.integration.all_twelve.{r}.lost") for r, *_ in ROUTES}
    fewest = min(pooled, key=lambda r: pooled[r].value)
    if fewest == "idtrack" and max(lost, key=lambda r: lost[r].value) == "name":
        title = ("a join by name loses {aft:after.integration.pairs.name.lost}† genes from a pair of datasets on "
                 "average; all twelve pooled, IDTrack’s harmonizer loses the fewest, "
                 "{aftk:after.integration.all_twelve.idtrack.lost}†")
    else:
        title = "the genes each route loses from a pair of datasets, and its keys on two genes"
    y = _heading(fig, "a", src.words(title), left, right, top, src.words(
        "dots: the {aftn:after.integration.pairs.id.lost} pairs; mark and line: their mean with its 95% interval"))

    x0 = left + INDENT
    labels = 1.16
    a_left, a_right = x0 + labels, 3.02
    mean_at, pooled_at = 3.42, 3.86
    w_left, w_right, w_mean = 4.02, 4.76, RIGHT - 0.02
    heads = 0.16
    rows_top, rows_bottom = y - 0.08 - heads, bottom + 0.3
    n = len(ROUTES)
    ax = place(fig, a_left, rows_bottom, a_right - a_left, rows_top - rows_bottom)
    wx = place(fig, w_left, rows_bottom, w_right - w_left, rows_top - rows_bottom)
    for axis in (ax, wx):
        axis.set_ylim(0, n)
    _counts_axis(ax, 30000, (0, 1, 10, 100, 1000, 10000), "genes lost, per pair")
    _counts_axis(wx, 1500, (0, 1, 10, 100), "keys on two genes, per pair")
    canvas = blank(fig, 0, rows_bottom, style.WIDTH, rows_top - rows_bottom, xlim=(0, style.WIDTH), ylim=(0, n))

    for i, (route, kind, dated, words) in enumerate(ROUTES):
        yc = n - i - 0.5
        bold = route == "idtrack"
        mine = [p for p in table if p["route"] == route]
        for j, p in enumerate(mine):
            ax.plot([_at(float(p["lost"]))], [yc + _jitter(j, 0.5)], marker="o", markersize=1.7, linestyle="none",
                    markerfacecolor=style.MUTED, markeredgecolor=style.PAPER, markeredgewidth=0.25, zorder=3,
                    clip_on=False)
            wx.plot([_at(float(p["wrong"]))], [yc + _jitter(j, 0.5)], marker="o", markersize=1.7, linestyle="none",
                    markerfacecolor=style.HARM, markeredgecolor=style.PAPER, markeredgewidth=0.25, zorder=3,
                    clip_on=False)
        grey = style.ROUTE_GREY[kind]
        row = lost[route]
        ax.plot([_at(row.low), _at(row.high)], [yc] * 2, color=grey, linewidth=style.THREAD["focus"], zorder=4,
                solid_capstyle="butt")
        D.mark(ax, _at(row.value), yc, kind, dated, 3.8, z=6)
        harm = wrong[route]
        wx.plot([_at(harm.low), _at(harm.high)], [yc] * 2, color=style.HARM, linewidth=style.THREAD["focus"],
                zorder=4, solid_capstyle="butt")
        D.mark(wx, _at(harm.value), yc, kind, dated, 3.8, color=style.HARM, z=6)
        # the label with the route's mark before it
        D.mark(canvas, a_left - 0.07, yc, kind, dated, 3.3)
        _text(canvas, a_left - 0.14, yc, words, "tick", ha="right", fontweight="bold" if bold else "normal")
        # the printed numbers: the mean per pair, the genes lost over all the datasets pooled, the rows on two genes
        _text(canvas, mean_at, yc, src.words(f"{{aft:after.integration.pairs.{route}.lost}}"), "tick", ha="right",
              fontweight="bold" if bold else "normal")
        _text(canvas, pooled_at, yc, src.words(f"{{aftk:after.integration.all_twelve.{route}.lost}}"), "tick",
              ha="right")
        _text(canvas, w_mean, yc, src.words(f"{{aft:after.integration.pairs.{route}.wrong}}"), "tick", ha="right",
              fontweight="bold" if bold else "normal")
    for x, words in ((mean_at, "mean,\nper pair†"), (pooled_at, "all twelve\npooled†"), (w_mean, "mean,\nper pair†")):
        _text(canvas, x, n + 0.08, words, "small", style.SECONDARY, ha="right", va="bottom")


# ---- b. the pairs by the releases between them --------------------------------------------------------------------


def distance(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """The genes each route loses from a pair, by the releases between the pair's two datasets: the mean of the pairs
    at each distance as the route's mark on its line, their least to most as a thin line; the pairs under the axis as
    squares, one per pair."""
    y = _heading(fig, "b", "the further apart a pair’s releases, the more genes a join by name loses; the other "
                 "routes lose few at any distance", left, right, top,
                 "mark: the mean of the pairs at one distance; line: their least to most; squares: the pairs")
    table = src.table(PAIRS)
    distances = sorted({int(p["distance"]) for p in table})
    x0 = left + INDENT + 0.34
    plot_right = right - 0.90
    under = 0.3
    base = bottom + under + 0.14
    ax = place(fig, x0, base, plot_right - x0, y - 0.1 - base)
    ax.set_yscale("log")
    ax.set_ylim(FOOT * 0.8, 30000)
    ax.minorticks_off()
    ax.set_yticks([FOOT, 1, 10, 100, 1000, 10000])
    ax.set_yticklabels(["0", "1", "10", "100", "1,000", "10,000"])
    column = {d: i for i, d in enumerate(distances)}  # one column for each distance the pairs hold
    ax.set_xlim(-0.6, len(distances) - 0.4)
    ax.set_xticks(range(len(distances)))
    ax.set_xticklabels([str(d) for d in distances])
    style.quiet(ax)
    ax.set_ylabel("genes lost", labelpad=2)
    gap = FOOT ** 0.5
    t = ax.get_yaxis_transform()
    ax.add_patch(Rectangle((-0.02, gap * 0.9), 0.04, gap * 0.22, transform=t, facecolor=style.PAPER,
                           edgecolor="none", zorder=5, clip_on=False))
    labels = []
    for route, kind, dated, words in ROUTES[:4]:
        mine = [p for p in table if p["route"] == route]
        xs, means = [], []
        for d in distances:
            here = [float(p["lost"]) for p in mine if int(p["distance"]) == d]
            lo, hi = min(here), max(here)
            if hi > lo:
                ax.plot([column[d]] * 2, [_at(lo), _at(hi)], color=style.ROUTE_GREY[kind], linewidth=style.LINE,
                        zorder=2)
            xs.append(column[d])
            means.append(_at(sum(here) / len(here)))
        D.series(ax, xs, means, kind, dated, size=3.0, weight="path" if kind == "idtrack" else "focus")
        labels.append((xs[-1], means[-1], words))
    D.direct_labels(ax, labels, dx=7.5, gap=6.4, size=style.SIZE["small"])  # clear of the last marks
    # the pairs, one square each, under the axis at their distance
    counts = {d: sum(1 for p in table if p["route"] == "id" and int(p["distance"]) == d) for d in distances}
    sq = blank(fig, x0, bottom + 0.03, plot_right - x0, under - 0.02, xlim=ax.get_xlim(), ylim=(0, under - 0.02))
    per_row, pitch = 4, 0.032
    unit = pitch * (ax.get_xlim()[1] - ax.get_xlim()[0]) / (plot_right - x0)
    for d, k in counts.items():
        for j in range(k):
            r, c = divmod(j, per_row)
            sq.add_patch(Rectangle((column[d] + (c - (per_row - 1) / 2) * unit - unit * 0.36,
                                    under - 0.04 - r * pitch - pitch * 0.72), unit * 0.72, pitch * 0.72,
                                   facecolor=style.MUTED, edgecolor="none"))
    _text(sq, ax.get_xlim()[0], under - 0.06, "pairs", "small", style.SECONDARY, ha="right")
    _text(sq, sum(ax.get_xlim()) / 2, 0.015, "releases between the two datasets", "small", style.SECONDARY,
          ha="center", va="bottom")


# ---- c. the downstream classifier ---------------------------------------------------------------------------------


def classifier(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """For each dataset held out in turn: the share of its cells labeled as their authors did in the join by name's
    space (a bar), and that share in the harmonizer's space less in the join by name's, in points (a dot per seed,
    the mean as a mark); under them the mean over the held-out datasets with its interval, printed. A dataset whose
    cells the join by name's space labels right under `UNMAPPED` of the time is one whose authors' labels the shared
    classes do not take in: its empty bar says so in words, for the legend to explain."""
    row = "after.integration.classifier_harmonizer_minus_name"
    y = _heading(fig, "c", src.words(
        "a cell-type classifier labels cells alike in the harmonizer’s space and by name, each dataset held out "
        "in turn: {aft:" + row + "}† points"), left, right, top,
        "bar: labeled as their authors did, by name; dots: three seeds")
    runs = src.table(DOWNSTREAM)
    release = {r["series"]: int(r["release"]) for r in src.table(DATASETS)}
    held = sorted({r["held_out"] for r in runs}, key=lambda s: (release[s], s))
    if len(held) != src.after(row).n:
        raise ValueError("the held-out datasets drawn are not those the table of analyses states")

    def score(dataset: str, route: str, seed: str | None = None) -> list[float]:
        return [float(r["score"]) for r in runs if r["held_out"] == dataset and r["route"] == route
                and (seed is None or r["seed"] == seed)]

    n = len(held) + 1.4
    x0 = left + INDENT
    names_w = 0.74
    bar_left, bar_w = x0 + names_w, 0.42
    d_left, d_right = bar_left + bar_w + 0.3, right - 0.08
    rows_top, rows_bottom = y - 0.24, bottom + 0.3
    bars = place(fig, bar_left, rows_bottom, bar_w, rows_top - rows_bottom)
    diff = place(fig, d_left, rows_bottom, d_right - d_left, rows_top - rows_bottom)
    canvas = blank(fig, x0, rows_bottom, d_right - x0, rows_top - rows_bottom, xlim=(0, d_right - x0), ylim=(0, n))
    for axis in (bars, diff):
        axis.set_ylim(0, n)
        axis.spines["left"].set_visible(False)
        axis.tick_params(axis="y", left=False, labelleft=False)
        style.quiet(axis)
    bars.set_xlim(0, 1)
    bars.set_xticks([0, 1])
    bars.set_xticklabels(["0", "100%"])
    bars.set_xlabel("labeled right", labelpad=2)
    lo_d, hi_d = -4.0, 8.0
    diff.set_xlim(lo_d, hi_d)
    diff.set_xticks([-4, 0, 4, 8])
    diff.set_xticklabels(["−4", "0", "4", "8"])
    diff.set_xlabel("harmonizer minus name, points", labelpad=2)
    diff.plot([0, 0], [0, n], color=style.HAIRLINE, linewidth=style.LINE, zorder=1)
    _text(canvas, 0, n + 0.15, "held out", "small", style.SECONDARY, va="bottom")
    _text(canvas, names_w - 0.04, n + 0.15, "release", "small", style.SECONDARY, va="bottom", ha="right")
    for i, dataset in enumerate(held):
        yc = n - i - 0.5
        _text(canvas, 0, yc, dataset, "small")
        _text(canvas, names_w - 0.04, yc, str(release[dataset]), "small", style.SECONDARY, ha="right")
        by_name = sum(score(dataset, "name")) / len(score(dataset, "name"))
        bars.add_patch(Rectangle((0, yc - 0.28), 1, 0.56, facecolor=style.LANE, edgecolor="none", zorder=1))
        bars.add_patch(Rectangle((0, yc - 0.28), by_name, 0.56, facecolor=style.ROUTE_GREY["usual"],
                                 edgecolor="none", zorder=2))
        if by_name < UNMAPPED:
            _text(bars, 0.04, yc, "unmapped", "small", style.SECONDARY)
        seeds = sorted({r["seed"] for r in runs if r["held_out"] == dataset})
        per_seed = [100 * (score(dataset, "idtrack", s)[0] - score(dataset, "name", s)[0]) for s in seeds]
        for j, v in enumerate(per_seed):
            diff.plot([v], [yc + (j - 1) * 0.18], marker="o", markersize=1.8, linestyle="none",
                      markerfacecolor=style.MUTED, markeredgecolor="none", zorder=3)
        D.mark(diff, sum(per_seed) / len(per_seed), yc, "idtrack", True, 3.4)
    # the mean over the held-out datasets, with its interval
    mean = src.after(row)
    yc = 0.55
    diff.plot([0, 0], [0, 0.0], color=style.HAIRLINE)
    canvas.plot([0, d_right - x0], [1.15, 1.15], color=style.HAIRLINE, linewidth=style.LINE)
    diff.plot([mean.low, mean.high], [yc] * 2, color=style.INK, linewidth=style.THREAD["focus"], zorder=4,
              solid_capstyle="butt")
    D.mark(diff, mean.value, yc, "idtrack", True, 4.2)
    _text(canvas, 0, yc, src.words("mean: {aft:" + row + "}† points ({aftlow:" + row + "} to {afthigh:" + row +
                                   "})"), "small", fontweight="bold")


# ---- d. one deposit joined to a portal's genes --------------------------------------------------------------------


BLOCKS = 2
"""The blocks of cell types of panel d, side by side."""


def one_table(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """The cell-type markers of one deposit of names alone, joined to a portal's gene list: one mark per marker, a
    row per cell type in the deposit's order and its markers by rank, in ink where IDTrack alone reaches the marker's
    gene and in grey where the name reaches it too (an open mark is a loss in every panel, so a gain is never drawn
    open). The cell types stand in `BLOCKS` blocks side by side, the first of them in the first block, so that the
    marks fill the band; the heading and the key stand left of them."""
    markers = src.table(PORTAL, fold="open")
    words = _wrap(fig, src.words("every one of {uc_lists.portal_markers} cell-type markers of one deposit reaches "
                                 "its gene", bare="every cell-type marker of one deposit reaches its gene"),
                  1.75, "title", bold=True)
    y = D.heading(fig, "d", words, left, top, f"a row per cell type, in {V.WORDS[BLOCKS]} blocks", indent=INDENT)
    kinds = list(dict.fromkeys(r["label"] for r in markers))
    pitch, size = 0.068, 0.053
    w, h = right - left, top - bottom
    ax = blank(fig, left, bottom, w, h, xlim=(0, w), ylim=(0, h))
    per_block = -(-len(kinds) // BLOCKS)  # cell types in a block
    ranks = max(int(r["rank"]) for r in markers)
    block_w = ranks * pitch + 0.14  # a block's marks and the room before the next
    x0, y0 = w - BLOCKS * block_w + 0.14, h - 0.05

    def unit(px: float, py: float, alone: bool) -> None:
        ax.add_patch(Rectangle((px - size / 2, py - size / 2), size, size, zorder=3,
                               facecolor=style.INK if alone else style.MUTED, edgecolor="none"))

    for r in markers:
        if r["idtrack_undated"] != "right":
            raise ValueError("a marker IDTrack does not read: the panel's title no longer holds")
        (block, row), col = divmod(kinds.index(r["label"]), per_block), int(r["rank"]) - 1
        unit(x0 + block * block_w + (col + 0.5) * pitch, y0 - (row + 0.5) * pitch, r["exact_pin"] != "right")
    for k, (alone, said) in enumerate(((False, src.words("by name ({uc_lists.portal_name_markers}) and IDTrack",
                                                         bare="by name and IDTrack")),
                                       (True, "by IDTrack alone"))):
        ky = y - bottom - 0.12 - k * 0.12
        unit(INDENT + size / 2, ky, alone)
        _text(ax, INDENT + size + 0.04, ky, said, "note")


# ---- the sheet ----------------------------------------------------------------------------------------------------


def _or_awaited(fig, letter: str, box: tuple[float, float, float, float], what: str, panel, *args) -> None:
    """Draw a panel (`panel(fig, *args)`); where a table it reads is awaited (`sources.Awaited`), take back what it drew
    and draw its letter and its frame, saying what it awaits (`panels.framed`). `box` is (left, right, top, bottom)."""
    left, right, top, bottom = box
    before = (list(fig.axes), list(fig.texts), list(fig.artists), list(fig.patches))
    try:
        panel(fig, *args)
    except sources.Awaited:
        for ax in [a for a in fig.axes if a not in before[0]]:
            ax.remove()
        for kept, now in zip(before[1:], (fig.texts, fig.artists, fig.patches)):
            for artist in [a for a in now if a not in kept]:
                artist.remove()
        style.letter(fig, letter, left, top + 0.012)
        framed(fig, left + INDENT, bottom + 0.2, right - left - INDENT - 0.05, top - bottom - 0.45, what)


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    fig.canvas.draw()  # a renderer, for the widths of words
    top = HEIGHT - 0.05
    foot = 0.82  # the last band, of panel d; the bands over it stand on it
    middle = foot + 2.50
    split = 2.62
    _or_awaited(fig, "a", (LEFT, RIGHT, top, middle + 0.08), "the pairs of datasets", pairs, src, LEFT, RIGHT, top,
                middle + 0.08)
    _or_awaited(fig, "b", (LEFT, split - 0.06, middle, foot), "the pairs of datasets", distance, src, LEFT,
                split - 0.06, middle, foot)
    _or_awaited(fig, "c", (split, RIGHT, middle, foot), "the classifier’s runs", classifier, src, split, RIGHT,
                middle, foot)
    _or_awaited(fig, "d", (LEFT, RIGHT, foot - 0.08, 0.03), "the markers of one deposit", one_table, src, LEFT,
                RIGHT, foot - 0.08, 0.03)
    return fig
