"""Supplementary Figure 2: expression measured twice. The same samples counted at two releases of the annotation give
each gene of the earlier table its own row in the later one, by the expression the two rows share; that standard
judges the routes that join the two tables, over every held-out gene, by what became of the gene's id and name, and
by decile of expression.

- a, every held-out gene with a partner: the genes each route does not join to their own row on a logarithmic axis,
  those it puts in another gene's row in orange, and the share joined to their own row in a column (`routes`; its
  rows are drawn by `measured_twice`);
- b, by what the later table did to the gene: its id dropped, renamed, a new version, unchanged; each route's bar the
  share joined to the gene's own row, filled by what the answers rest on, with the key of the fills (`kinds`);
- c, by decile of expression, each route's line named at its end (`deciles`);
- d, the standard itself by decile of expression: the share of its controls it leaves unmatched and of the genes
  nearby it accepts (`controls`).

The sheet is set in the sizes of print (`style.printed`). Sources: the experiment `expression_twice`
(docs/experiments/expression_twice.md): `rates.tsv` (the routes that take no answer of IDTrack, on every half) and its
held-out twin `rates_sealed.tsv` (IDTrack and the two sources tried in turn on the held-out half), and
`instrument.tsv` (the standard's controls, both halves). The shares panel a prints are rows of the table of analyses
made after the held-out half was opened (`results/paper/after_opening.tsv`, part 5.8, row 8.7).
"""
from __future__ import annotations

from pathlib import Path

from matplotlib.patches import Rectangle

from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources, framed

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "ROUTES", "deciles", "draw", "kinds", "measured_twice", "routes",
           "controls"]

HEIGHT = 6.7
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 4
"""The number of lettered panels."""
HEADLINE = ("Expression measured twice: a gene's own row in a later table, found by its expression, judges the "
            "routes over every held-out gene, by what became of the gene and by decile of expression.")
LEFT = style.MARGIN + 0.012
"""The sheet's left edge of type: the least margin and a little more, so that no glyph stands within 0.04 in of
the trim."""
RIGHT = style.WIDTH - style.MARGIN - 0.012
INDENT = 0.16
"""Where a panel's title stands right of its letter (`draw.heading`)."""

RATES = "results/experiments/expression_twice/score/idtrack-{label}/rates.tsv"
SEALED = "results/experiments/sealed/expression_twice/score/idtrack-{label}/rates_sealed.tsv"
INSTRUMENT = "results/experiments/expression_twice/score/instrument.tsv"
ROUTES = (("sym", "usual", False, "by name", None),
          ("id", "other", False, "by gene ID", None),
          ("recipe", "other", True, "sources tried in turn", "gene ID, else the updated name"),
          ("walk_tiers", "careful", True, D.TIERS[0], None),
          ("idtrack", "idtrack", True, "IDTrack", None))
"""The routes (the experiment's names): the join by name (the usual route), by gene id without its version, the two
sources tried in turn (the gene id, else the name after HGNC's updater), Ensembl's gene history and the successor by
transcripts walked from the earlier table's release, and IDTrack given both releases. Each is (route, kind of mark,
whether it is given the table's release, words, a second line). The rows of the table of analyses name them
`right.<route>`. After its first naming in panel a, the walk of both tiers is named by `AFTER`. The filled square
is the walk of both tiers alone, the careful route of the paper's joins (Fig. 3); the sources tried in turn, beside
it, take the filled triangle (`draw.TRIANGLE`: another route, named in the panel), here and in Fig. 3e, which draws
its marks from these routes."""
AFTER = {"walk_tiers": f"{D.TIERS[1]}, by hand"}
"""A route's name in panels b and c, once panel a has named it in full."""
KINDS = (("absent", "ID dropped"), ("renamed", "renamed"), ("new_version", "a new version"),
         ("unchanged", "unchanged"))
"""What the later table did to a gene of the earlier one (the experiment's names, and the words)."""
PLOT_TOP = {"c": 0.56, "d": 0.86}
"""How far under the top of each panel of the last band its plot begins: under its title, and for panel d under its
note; the two plots stand on one foot."""
RECORDED = "idtrack_strict"
"""IDTrack on recorded links alone: the part of IDTrack's bar that rests on Ensembl's record."""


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


def _rates(src: Sources) -> dict[tuple[str, str, str], dict[str, str]]:
    """The held-out half's rates, {(route, stratum, decile): row}: IDTrack's routes and the sources in turn from the
    held-out twin, every other route from the published table."""
    found: dict[tuple[str, str, str], dict[str, str]] = {}
    for path in (RATES, SEALED):
        for r in src.table(path, fold="sealed"):
            found[(r["route"], r["stratum"], r["decile"])] = r
    return found


def _missed(row: dict[str, str]) -> float:
    """The share of the genes with a partner that a route does not join to their own partner (1 less the share
    right)."""
    return 1.0 - float(row["right_share"])


def _share_axis(ax, low: float, high: float, ticks: tuple[float, ...], axis: str = "x") -> None:
    """A logarithmic axis of shares from `low` to `high`, labelled as percentages."""
    labels = [D.percent(t, 1 if t < 0.01 else 0) for t in ticks]
    if axis == "x":
        ax.set_xscale("log")
        ax.set_xlim(low, high)
        ax.set_xticks(list(ticks))
        ax.set_xticklabels(labels)
    else:
        ax.set_yscale("log")
        ax.set_ylim(low, high)
        ax.set_yticks(list(ticks))
        ax.set_yticklabels(labels)
    ax.minorticks_off()


# ---- a. every held-out gene with a partner ------------------------------------------------------------------------

ANOTHER_ROW = "in another gene’s row"
"""The words of the orange on this sheet: a gene joined to another gene's row."""


def measured_twice(fig, src: Sources, left: float, right: float, top: float, bottom: float, *, labels: float,
                   values: float) -> None:
    """The routes as rows between `top` and `bottom`, on a logarithmic axis of the share of genes not joined to their
    own partner: the route's mark with its interval, under it an orange mark at the share put in another gene's row,
    and the share joined to their own row printed in a column (a row of the table of analyses made after the
    opening). A route's mark and words stand in the `labels` inches left of the axis, its second line under them;
    the column of values takes `values` inches before `right`. The orange is keyed once, in the plot's empty lower
    right."""
    rates = _rates(src)
    a_left, a_right = left + labels, right - values
    value_at = right - 0.02
    n = len(ROUTES)
    ax = place(fig, a_left, bottom, a_right - a_left, top - bottom)
    ax.set_ylim(0, n)
    _share_axis(ax, 0.0008, 0.6, (0.001, 0.01, 0.1))
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    style.quiet(ax)
    ax.set_xlabel("genes not joined to their own row (log scale)", labelpad=2)
    canvas = blank(fig, 0, bottom, style.WIDTH, top - bottom, xlim=(0, style.WIDTH), ylim=(0, n))
    for i, (route, kind, dated, named, sub) in enumerate(ROUTES):
        row = rates[(route, "all", "all")]
        after = src.after(f"after.expression_twice.right.{route}")
        if int(row["right"]) != after.k or int(row["decided"]) != after.n:
            raise ValueError(f"{route}: the table drawn is not the one the table of analyses states")
        yc = n - i - 0.5
        weight = "bold" if route == "idtrack" else "normal"
        grey = style.ROUTE_GREY[kind]
        line = yc + 0.08
        ax.plot([1 - float(row["right_hi"]), 1 - float(row["right_lo"])], [line] * 2, color=grey,
                linewidth=style.THREAD["focus"], zorder=3, solid_capstyle="butt")
        ax.plot([0.0008, _missed(row)], [line] * 2, color=style.HAIRLINE, linewidth=style.LINE, zorder=1)
        D.mark(ax, _missed(row), line, kind, dated, 3.8, z=6)
        D.mark(ax, float(row["wrong_share"]), line - 0.3, kind, dated, 2.6, color=style.HARM, z=6)
        D.mark(canvas, a_left - 0.07, yc, kind, dated, 3.3)
        _text(canvas, a_left - 0.14, yc + (0.2 if sub else 0.0), named, "label", ha="right", fontweight=weight)
        if sub:
            _text(canvas, a_left - 0.14, yc - 0.24, sub, "small", style.SECONDARY, ha="right")
        _text(canvas, value_at, yc, src.words(f"{{aft:after.expression_twice.right.{route}}}"), "label", ha="right",
              fontweight=weight)
    _text(canvas, value_at, n + 0.06, "joined to\ntheir own row", "small", style.SECONDARY, ha="right", va="bottom")
    # the orange, keyed where no row's mark stands: right of the marks of the lower rows
    ax.plot([0.985], [0.9 / n], marker="o", markersize=2.6, linestyle="none", color=style.HARM,
            transform=ax.transAxes, clip_on=False, zorder=6)
    ax.text(0.965, 0.9 / n, ANOTHER_ROW, transform=ax.transAxes, fontsize=style.SIZE["small"],
            color=style.SECONDARY, ha="right", va="center")


def routes(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """Panel a: its heading, and the routes as rows (`measured_twice`)."""
    _rates(src)  # where the rates are awaited, the panel says so before it draws a word
    y = _heading(fig, "a", src.words(
        "IDTrack joins {aft:after.expression_twice.right.idtrack} of genes measured twice to their own row; a join by "
        "name, {aft:after.expression_twice.right.sym}"), left, right, top, src.words(
        "GTEx samples counted at two releases; IDTrack minus the sources tried in turn, "
        "{aft:after.expression_twice.idtrack_minus_recipe} points ({aftlow:after.expression_twice.idtrack_minus_recipe}"
        " to {afthigh:after.expression_twice.idtrack_minus_recipe})"))
    measured_twice(fig, src, left + INDENT, right, y - 0.3, bottom + 0.34, labels=1.42, values=0.72)


# ---- b. by what the later table did to the gene -------------------------------------------------------------------


def _bar(ax, yc: float, row: dict[str, str], recorded: dict[str, str] | None, kind: str, rests: str | None) -> None:
    """One route's bar from zero on its track: the share joined to the gene's own row, filled by what the answers rest
    on (blue for both tiers of Ensembl's record; IDTrack's part beyond them hatched green, its genes printed after the
    whisker; the route's grey for a route that follows no history), its Wilson interval as a whisker, and the share
    in another gene's row as a thin orange bar under it."""
    share = float(row["right_share"])
    top_, low_ = yc + 0.3, yc - 0.1
    ax.add_patch(Rectangle((0, low_), 1, top_ - low_, facecolor=style.LANE, edgecolor="none", zorder=1))
    if recorded is not None:
        part = min(float(recorded["right"]) / float(row["decided"]), share) if float(row["decided"]) else 0.0
        ax.add_patch(Rectangle((0, low_), part, top_ - low_, facecolor=style.HISTORY, edgecolor="none", zorder=3))
        if share > part:
            ax.add_patch(Rectangle((part, low_), share - part, top_ - low_, facecolor=style.ground("inferred"),
                                   edgecolor=style.EXTERNAL, hatch="//////", linewidth=0.5, zorder=3))
            # the genes joined by an inferred link, printed after the whisker
            inferred = int(row["right"]) - int(recorded["right"])
            if inferred > 0:
                ax.text(float(row["right_hi"]) + 0.03, yc + 0.1, f"+{D.count(inferred)}", fontsize=style.SIZE["small"],
                        color=style.SECONDARY, ha="left", va="center", zorder=5)
    else:
        ax.add_patch(Rectangle((0, low_), share, top_ - low_, zorder=3, edgecolor="none",
                               facecolor=style.HISTORY if rests == "record" else style.ROUTE_GREY[kind]))
    lo, hi = float(row["right_lo"]), float(row["right_hi"])
    ax.plot([lo, hi], [yc + 0.1] * 2, color=style.INK, linewidth=style.LINE, zorder=4, solid_capstyle="butt")
    for end in (lo, hi):
        ax.plot([end, end], [yc + 0.02, yc + 0.18], color=style.INK, linewidth=style.LINE, zorder=4)
    wrong = float(row["wrong_share"])
    if wrong > 0:
        ax.add_patch(Rectangle((0, yc - 0.31), wrong, 0.17, facecolor=style.HARM, edgecolor="none", zorder=2))


FILLS = (("record", "both tiers of Ensembl’s record"), ("inferred", "an inferred link (+ its genes)"),
         ("harm", ANOTHER_ROW))
"""The key of panel b's fills, in one line under its title: the blue of both tiers of Ensembl's record (its gene
history and the successor by transcripts), the hatched green of an inferred link, and the thin orange bar."""


def _fills(fig, left: float, y: float, items=FILLS) -> None:
    """The key of a bar's fills in one line from (`left`, `y`) inches (the line's middle): each of `items` (kind,
    words) a swatch as `_bar` fills it and its words in grey."""
    w, h = fig.get_size_inches()
    x = left
    for kind, words in items:
        tall = 0.03 if kind == "harm" else 0.07
        face = {"record": style.HISTORY, "harm": style.HARM, "inferred": style.ground("inferred")}[kind]
        fig.add_artist(Rectangle((x / w, (y - tall / 2) / h), 0.16 / w, tall / h, transform=fig.transFigure,
                                 facecolor=face, edgecolor=style.EXTERNAL if kind == "inferred" else "none",
                                 linewidth=0.5 if kind == "inferred" else 0.0,
                                 hatch="//////" if kind == "inferred" else None))
        fig.text((x + 0.21) / w, y / h, words, fontsize=style.SIZE["note"], color=style.SECONDARY, ha="left",
                 va="center")
        x += 0.21 + _width(fig, words, "note") + 0.2


def kinds(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """Small multiples, one for each thing the later table did to a gene, each the routes as bars of the share joined
    to the gene's own row, from zero; under the title, the key of the fills."""
    rates = _rates(src)
    absent = {route: float(rates[(route, "absent", "all")]["right_share"]) for route, *_ in ROUTES}
    renamed = float(rates[("sym", "renamed", "all")]["right_share"])
    if max(absent, key=absent.get) == "idtrack" and renamed < 0.05:
        title = ("where the later table dropped a gene’s ID, IDTrack joins the most genes to their own row; a "
                 "renamed gene is lost by name")
    else:
        title = "the share joined to the gene’s own row, by what the later table did to the gene"
    y = _heading(fig, "b", title, left, right, top)
    x0 = left + INDENT
    _fills(fig, x0, y - 0.075)
    labels = 1.02
    gap = 0.2
    width = (right - 0.1 - x0 - labels - gap * (len(KINDS) - 1)) / len(KINDS)
    n = len(ROUTES)
    rows_top, rows_bottom = y - 0.36, bottom + 0.34
    canvas = blank(fig, 0, rows_bottom, style.WIDTH, rows_top - rows_bottom, xlim=(0, style.WIDTH), ylim=(0, n))
    for i, (route, kind, dated, words, _) in enumerate(ROUTES):
        yc = n - i - 0.5
        D.mark(canvas, x0 + labels - 0.07, yc, kind, dated, 3.3)
        _text(canvas, x0 + labels - 0.14, yc, AFTER.get(route, words), "tick", ha="right",
              fontweight="bold" if route == "idtrack" else "normal")
    for k, (stratum, words) in enumerate(KINDS):
        bx = x0 + labels + k * (width + gap)
        ax = place(fig, bx, rows_bottom, width, rows_top - rows_bottom)
        ax.set_xlim(0, 1)
        ax.set_ylim(0, n)
        ax.set_xticks([0, 0.5, 1])
        ax.set_xticklabels(["0", "50%", "100%"])
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", left=False, labelleft=False)
        style.quiet(ax)
        _text(ax, 0, n + 0.2, words, "small", style.INK, va="baseline")
        for i, (route, kind, dated, _, _) in enumerate(ROUTES):
            row = rates[(route, stratum, "all")]
            recorded = rates[(RECORDED, stratum, "all")] if route == "idtrack" else None
            _bar(ax, n - i - 0.5, row, recorded, kind, "record" if route == "walk_tiers" else None)
    D.axis_title(fig, x0 + labels + (right - 0.1 - x0 - labels) / 2, rows_bottom - 0.2,
                 "genes joined to their own row", transform=fig.dpi_scale_trans)


# ---- c. by decile of expression -----------------------------------------------------------------------------------


def _end_labels(ax, points, gap: float = 7.6, dx: float = 5.0, floor: float = 4.0) -> None:
    """Each line named at its last point (x, y, words), `dx` points right of it, the names moved apart to `gap`
    points and, together, up where the lowest would stand under `floor` points over the axis's foot, each led to its
    point by a hairline where it moved."""
    to_pt = ax.transData.transform
    scale = 72 / ax.figure.dpi
    base = ax.get_window_extent().y0 * scale
    want = [to_pt((x, y))[1] * scale for x, y, _ in points]
    got = D.apart(want, gap)
    lift = max(0.0, base + floor - min(got))
    for (x, y, text), a, b in zip(points, want, got):
        offset = b + lift - a
        ax.annotate(text, (x, y), xytext=(dx, offset), textcoords="offset points", ha="left", va="center",
                    fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)
        if abs(offset) > 0.8:
            ax.annotate("", (x, y), xytext=(dx - 1.0, offset), textcoords="offset points",
                        arrowprops={"arrowstyle": "-", "color": style.HAIRLINE, "lw": style.LINE, "shrinkA": 0.0,
                                    "shrinkB": 2.2}, annotation_clip=False)


def deciles(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """A series per route over the ten deciles of expression: the share of the decile's genes not joined to their own
    row, on a logarithmic axis, each route named at its line's end."""
    rates = _rates(src)
    _heading(fig, "c", "a join by name misses more genes the lower their expression; the other routes miss few "
                 "in every decile", left, right, top)
    tenths = sorted({int(d) for (_, s, d) in rates if s == "all" and d != "all"})
    x0 = left + INDENT + 0.42
    plot_right = right - 1.0
    base = bottom + 0.34
    ax = place(fig, x0, base, plot_right - x0, top - PLOT_TOP["c"] - base)
    _share_axis(ax, 0.00012, 1.0, (0.001, 0.01, 0.1, 1.0), axis="y")
    ax.set_xlim(0.5, len(tenths) + 0.5)
    ax.set_xticks(tenths)
    ax.set_xticklabels([str(t) for t in tenths])
    style.quiet(ax)
    ax.set_ylabel("genes not joined to their own row", labelpad=2)
    ax.set_xlabel("decile of expression, lowest to highest", labelpad=2)
    labels = []
    for route, kind, dated, words, _ in ROUTES:
        values = [_missed(rates[(route, "all", str(t))]) for t in tenths]
        if min(values) <= 0:
            raise ValueError(f"{route}: a share of zero cannot stand on the logarithmic axis")
        D.series(ax, tenths, values, kind, dated, size=2.8, weight="path" if kind == "idtrack" else "focus")
        labels.append((tenths[-1], values[-1], AFTER.get(route, words)))
    fig.canvas.draw()  # the axis in its place, for the names' heights
    _end_labels(ax, labels)


# ---- d. the standard by decile of expression ----------------------------------------------------------------------


def controls(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """Two series over the deciles of expression: the share of the controls (genes whose id, version and model are the
    same in both tables) that the standard leaves without their own row, and the share of the genes near a gene (its
    paralogs, antisense, neighbouring and overlapping genes) that it accepts as the gene's row."""
    _heading(fig, "d", "by expression, few controls go unmatched and few nearby genes are accepted", left,
             right, top, "controls: same ID, version and model in both tables; nearby: paralogs, antisense genes, "
             "neighbors")
    found = {(r["set"], r["group"]): r for r in src.table(INSTRUMENT, by="decile")}
    tenths = sorted({int(g) for (_, g) in found})
    x0 = left + INDENT + 0.2
    plot_right = right - 0.74
    base = bottom + 0.34
    ax = place(fig, x0, base, plot_right - x0, top - PLOT_TOP["d"] - base)
    ax.set_xlim(0.5, len(tenths) + 0.5)
    ax.set_xticks(tenths)
    ax.set_xticklabels([str(t) for t in tenths])
    ax.set_ylim(0, 0.05)
    ax.set_yticks([0, 0.02, 0.04])
    ax.set_yticklabels(["0", "2%", "4%"])
    style.quiet(ax)
    ax.set_xlabel("decile of expression", labelpad=2)
    labels = []
    for kind_, words, color in (("control", "controls\nunmatched", style.SECONDARY),
                                ("hard_all", "nearby genes\naccepted", style.MUTED)):
        values = [float(found[(kind_, str(t))]["share"]) for t in tenths]
        lows = [float(found[(kind_, str(t))]["lo"]) for t in tenths]
        highs = [float(found[(kind_, str(t))]["hi"]) for t in tenths]
        for x, a, b in zip(tenths, lows, highs):
            ax.plot([x, x], [a, b], color=color, linewidth=style.LINE, zorder=2, solid_capstyle="butt")
        ax.plot(tenths, values, color=color, linewidth=style.THREAD["focus"], zorder=3, marker="o", markersize=2.2,
                markerfacecolor=color, markeredgecolor=style.PAPER, markeredgewidth=0.3, solid_capstyle="round")
        labels.append((tenths[-1], values[-1], words))
    fig.canvas.draw()
    _end_labels(ax, labels, gap=16.0, floor=8.0)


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


@style.printed
def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner), in the sizes of print."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    fig.canvas.draw()  # a renderer, for the widths of words
    top = HEIGHT - 0.05
    first, second = 4.42, 2.62
    split = 2.98
    _or_awaited(fig, "a", (LEFT, RIGHT, top, first + 0.1), "the routes’ rates", routes, src, LEFT, RIGHT, top,
                first + 0.1)
    _or_awaited(fig, "b", (LEFT, RIGHT, first, second + 0.1), "the routes’ rates", kinds, src, LEFT, RIGHT, first,
                second + 0.1)
    _or_awaited(fig, "c", (LEFT, split - 0.06, second, 0.0), "the routes’ rates", deciles, src, LEFT, split - 0.06,
                second, 0.0)
    _or_awaited(fig, "d", (split, RIGHT, second, 0.0), "the standard’s controls", controls, src, split, RIGHT, second, 0.0)
    return fig
