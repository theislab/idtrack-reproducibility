"""Supplementary Figure 6: expression measured twice. The same samples counted at two releases of the annotation give
each gene of the earlier table its own row in the later one, by the expression they share; the routes that join the
two tables are judged by it, over every held-out gene, by what became of the gene's id and symbol, and by decile of
expression.

- a, every held-out gene with a partner: the genes each route does not join to their own partner, and those it puts
  in another gene's row (`routes`; its rows are drawn by `measured_twice`, which Fig. 3 calls for the same routes);
- b, by what the later table did to the gene: its id gone from it, renamed, a new version, unchanged (`kinds`);
- c, by decile of expression (`deciles`);
- d, the truth itself by decile of expression: the share of its control it misses and of the genes nearby it accepts
  (`truth`).

Sources: the experiment `expression_twice` (docs/experiments/expression_twice.md): `rates.tsv` (the routes that read
no answer of IDTrack, on every half) and its held-out twin `rates_sealed.tsv` (IDTrack and the two sources tried in
turn on the held-out half), and `instrument.tsv` (the truth's controls, both halves). The numbers printed are rows of
the table of analyses made after the opening (`results/paper/after_opening.tsv`, part 5.8, row 8.7).
"""
from __future__ import annotations

from pathlib import Path

from matplotlib.patches import Rectangle

from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources, framed

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "ROUTES", "deciles", "draw", "kinds", "measured_twice", "routes",
           "truth"]

HEIGHT = 5.25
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
          ("id", "other", False, "by gene id", None),
          ("recipe", "careful", True, "sources tried in turn", "gene id, else the updated name"),
          ("walk_tiers", "careful", True, "Ensembl’s gene history walked", "with the successor by transcripts"),
          ("idtrack", "idtrack", True, "IDTrack", None))
"""The routes (the experiment's names): the join by symbol (the usual route), by gene id without its version, the
two sources tried in turn (the gene id, else the symbol after the committee's updater), Ensembl's gene history and
the successor by transcripts walked from the earlier table's release, and IDTrack given both releases. Each is (route, kind of mark, whether it reads the
table at its release, words, a second line). The rows of the table of analyses name them `right.<route>`. After its
first naming in panel a, the walk of both tiers is named by `AFTER`."""
AFTER = {"walk_tiers": f"{D.TIERS[1]} walked"}
"""A route's name in panels b and c, once panel a has named it in full."""
KINDS = (("absent", "id not in the later table"), ("renamed", "renamed"), ("new_version", "a new version"),
         ("unchanged", "unchanged"))
"""What the later table did to a gene of the earlier one (the experiment's names, and the words)."""
PLOT_TOP = 0.60
"""How far under the top of a panel of the last band its plot begins: the same for both, so that they align."""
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


def measured_twice(fig, src: Sources, left: float, right: float, top: float, bottom: float, *,
                   labels: float | None, values: float = 0.62, words: dict[str, str] | None = None,
                   xlabel: str = "genes not joined to their own row (logarithmic)",
                   head: str = "joined right†") -> None:
    """The routes as rows between `top` and `bottom`, on a logarithmic axis of the share of genes not joined to their
    own partner: the route's mark with its interval, an orange mark at the share put in another gene's row, and the
    share joined right printed in a column under `head` (a row of the table of analyses made after the opening).
    With `labels` (inches from `left`) a route's words stand left of its row, its second line under them, and the
    column of values takes `values` inches before `right`; without (`None`: a narrow panel) the axis runs from
    `left` to `right`, a route's mark, its words and its value stand on a line over its row, and the orange mark
    stands on the row's own line, so that a row's marks are nearer to its words than to the next row's. `words` gives a
    route other words than `ROUTES` does. The panel a of this figure, and the panel of Fig. 3 that shows these
    routes."""
    rates = _rates(src)
    beside = labels is not None
    a_left, a_right = (left + labels, right - values) if beside else (left + 0.05, right - 0.05)
    value_at = right - 0.02
    n = len(ROUTES)
    ax = place(fig, a_left, bottom, a_right - a_left, top - bottom)
    ax.set_ylim(0, n)
    _share_axis(ax, 0.0008, 0.6, (0.001, 0.01, 0.1))
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    style.quiet(ax)
    ax.set_xlabel(xlabel, labelpad=2)
    canvas = blank(fig, 0, bottom, style.WIDTH, top - bottom, xlim=(0, style.WIDTH), ylim=(0, n))
    for i, (route, kind, dated, named, sub) in enumerate(ROUTES):
        row = rates[(route, "all", "all")]
        after = src.after(f"after.expression_twice.right.{route}")
        if int(row["right"]) != after.k or int(row["decided"]) != after.n:
            raise ValueError(f"{route}: the table drawn is not the one the table of analyses states")
        yc = n - i - 0.5
        bold = route == "idtrack"
        weight = "bold" if bold else "normal"
        grey = style.ROUTE_GREY[kind]
        named = (words or {}).get(route, named)
        value = src.words(f"{{aft:after.expression_twice.right.{route}}}")
        line = yc if beside else yc - 0.14  # the row's own line: under its words where they stand over it
        ax.plot([1 - float(row["right_hi"]), 1 - float(row["right_lo"])], [line] * 2, color=grey,
                linewidth=style.THREAD["focus"], zorder=3, solid_capstyle="butt")
        ax.plot([0.0008, _missed(row)], [line] * 2, color=style.HAIRLINE, linewidth=style.LINE, zorder=1)
        D.mark(ax, _missed(row), line, kind, dated, 3.8, z=6)
        # the genes joined to another gene's row: under the row's line, or on it where the panel is narrow
        D.mark(ax, float(row["wrong_share"]), line - (0.26 if beside else 0.0), kind, dated, 2.6,
               color=style.HARM, z=6)
        if beside:
            D.mark(canvas, a_left - 0.07, yc, kind, dated, 3.3)
            ly = yc + (0.25 if sub else 0.0)
            _text(canvas, a_left - 0.14, ly, named, "tick", ha="right", fontweight=weight)
            if sub:
                _text(canvas, a_left - 0.14, yc - 0.3, sub, "small", style.SECONDARY, ha="right")
            _text(canvas, value_at, yc, value, "tick", ha="right", fontweight=weight)
        else:
            D.mark(canvas, a_left + 0.03, yc + 0.28, kind, dated, 3.3)
            _text(canvas, a_left + 0.1, yc + 0.28, named, "tick", fontweight=weight)
            _text(canvas, value_at, yc + 0.28, value, "tick", ha="right", fontweight=weight)
    _text(canvas, value_at, n + 0.06, head, "small", style.SECONDARY, ha="right", va="bottom")


def routes(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """Panel a: its heading, and the routes as rows (`measured_twice`)."""
    _rates(src)  # where the rates are awaited, the panel says so before it draws a word
    y = _heading(fig, "a", src.words(
        "IDTrack joins {aft:after.expression_twice.right.idtrack}† of genes measured twice to their own row; a join by "
        "name {aft:after.expression_twice.right.sym}†"), left, right, top, src.words(
        "GTEx’s samples counted at two releases; IDTrack minus the sources tried in turn "
        "{aft:after.expression_twice.idtrack_minus_recipe}† points ({aftlow:after.expression_twice.idtrack_minus_recipe}"
        " to {afthigh:after.expression_twice.idtrack_minus_recipe}); orange: in another gene’s row"))
    measured_twice(fig, src, left + INDENT, right, y - 0.2, bottom + 0.3, labels=1.30)


# ---- b. by what the later table did to the gene -------------------------------------------------------------------


def _bar(ax, yc: float, row: dict[str, str], recorded: dict[str, str] | None, kind: str, rests: str | None) -> None:
    """One route's bar from zero on its track: the share joined right, filled by what the answers rest on (blue for
    Ensembl's record; IDTrack's part beyond its recorded links hatched green, its genes printed after the whisker; the
    route's grey for a route that reads no history), its Wilson interval as a whisker, and the share in another gene's row as a thin orange bar under it."""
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


def kinds(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """Small multiples, one for each thing the later table did to a gene, each the routes as bars of the share joined
    to the gene's own row, from zero."""
    rates = _rates(src)
    absent = {route: float(rates[(route, "absent", "all")]["right_share"]) for route, *_ in ROUTES}
    renamed = float(rates[("sym", "renamed", "all")]["right_share"])
    if max(absent, key=absent.get) == "idtrack" and renamed < 0.05:
        title = ("where the later table dropped a gene’s id, IDTrack joins the most genes to their own row; a "
                 "renamed gene is lost by name")
    else:
        title = "the share joined to the gene’s own row, by what the later table did to the gene"
    y = _heading(fig, "b", title, left, right, top,
                 "blue: derived from Ensembl’s recorded events; hatched green: an inferred link (+ its genes); "
                 "orange: in another gene’s row")
    x0 = left + INDENT
    labels = 1.0
    gap = 0.2
    width = (right - 0.14 - x0 - labels - gap * (len(KINDS) - 1)) / len(KINDS)
    n = len(ROUTES)
    rows_top, rows_bottom = y - 0.16, bottom + 0.24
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
        _text(ax, 0, n + 0.12, words, "small", style.INK, va="bottom")
        for i, (route, kind, dated, _, _) in enumerate(ROUTES):
            row = rates[(route, stratum, "all")]
            recorded = rates[(RECORDED, stratum, "all")] if route == "idtrack" else None
            _bar(ax, n - i - 0.5, row, recorded, kind, "record" if route == "walk_tiers" else None)


# ---- c. by decile of expression -----------------------------------------------------------------------------------


def deciles(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """A series per route over the ten deciles of expression: the share of the decile's genes not joined to their own
    row, on a logarithmic axis."""
    rates = _rates(src)
    _heading(fig, "c", "a join by name misses more genes the lower their expression; the other routes miss few "
                 "in every decile", left, right, top)
    tenths = sorted({int(d) for (_, s, d) in rates if s == "all" and d != "all"})
    x0 = left + INDENT + 0.38
    plot_right = right - 0.95
    base = bottom + 0.3
    ax = place(fig, x0, base, plot_right - x0, top - PLOT_TOP - base)
    _share_axis(ax, 0.00012, 1.0, (0.001, 0.01, 0.1, 1.0), axis="y")
    ax.set_xlim(0.5, len(tenths) + 0.5)
    ax.set_xticks(tenths)
    ax.set_xticklabels([str(t) for t in tenths])
    style.quiet(ax)
    ax.set_ylabel("not joined to their own row", labelpad=2)
    ax.set_xlabel("decile of expression, lowest to highest", labelpad=2)
    labels = []
    for route, kind, dated, words, _ in ROUTES:
        values = [_missed(rates[(route, "all", str(t))]) for t in tenths]
        if min(values) <= 0:
            raise ValueError(f"{route}: a share of zero cannot stand on the logarithmic axis")
        D.series(ax, tenths, values, kind, dated, size=2.8, weight="path" if kind == "idtrack" else "focus")
        labels.append((tenths[-1], values[-1], AFTER.get(route, words)))
    D.direct_labels(ax, labels, dx=4.0, gap=6.2, size=style.SIZE["small"])


# ---- d. the truth by decile of expression -------------------------------------------------------------------------


def truth(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """Two series over the deciles of expression: the share of the control (genes whose id, version and model are the
    same in both tables) that the truth leaves without its own row, and the share of the genes near a gene (its
    paralogs, antisense, neighbouring and overlapping genes) that it accepts as the gene's row."""
    _heading(fig, "d", "the truth misses few of its control and accepts few nearby genes in any decile", left,
             right, top, "control: same id, version and model in both tables; nearby: paralogs, antisense genes, "
             "neighbors")
    found = {(r["set"], r["group"]): r for r in src.table(INSTRUMENT, by="decile")}
    tenths = sorted({int(g) for (_, g) in found})
    x0 = left + INDENT + 0.3
    plot_right = right - 0.62
    base = bottom + 0.3
    ax = place(fig, x0, base, plot_right - x0, top - PLOT_TOP - base)
    ax.set_xlim(0.5, len(tenths) + 0.5)
    ax.set_xticks(tenths)
    ax.set_xticklabels([str(t) for t in tenths])
    ax.set_ylim(0, 0.05)
    ax.set_yticks([0, 0.02, 0.04])
    ax.set_yticklabels(["0", "2%", "4%"])
    style.quiet(ax)
    ax.set_xlabel("decile of expression", labelpad=2)
    labels = []
    for kind_, words, color in (("control", "control missed", style.SECONDARY),
                                ("hard_all", "nearby accepted", style.MUTED)):
        values = [float(found[(kind_, str(t))]["share"]) for t in tenths]
        lows = [float(found[(kind_, str(t))]["lo"]) for t in tenths]
        highs = [float(found[(kind_, str(t))]["hi"]) for t in tenths]
        for x, a, b in zip(tenths, lows, highs):
            ax.plot([x, x], [a, b], color=color, linewidth=style.LINE, zorder=2, solid_capstyle="butt")
        ax.plot(tenths, values, color=color, linewidth=style.THREAD["focus"], zorder=3, marker="o", markersize=2.2,
                markerfacecolor=color, markeredgecolor=style.PAPER, markeredgewidth=0.3, solid_capstyle="round")
        labels.append((tenths[-1], values[-1], words))
    D.direct_labels(ax, labels, dx=4.0, gap=6.2, size=style.SIZE["small"])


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
    first, second = 3.40, 1.90
    split = 3.05
    _or_awaited(fig, "a", (LEFT, RIGHT, top, first + 0.08), "the routes’ rates", routes, src, LEFT, RIGHT, top,
                first + 0.08)
    _or_awaited(fig, "b", (LEFT, RIGHT, first, second + 0.08), "the routes’ rates", kinds, src, LEFT, RIGHT, first,
                second + 0.08)
    _or_awaited(fig, "c", (LEFT, split - 0.06, second, 0.0), "the routes’ rates", deciles, src, LEFT, split - 0.06,
                second, 0.0)
    _or_awaited(fig, "d", (split, RIGHT, second, 0.0), "the truth’s controls", truth, src, split, RIGHT, second, 0.0)
    return fig
