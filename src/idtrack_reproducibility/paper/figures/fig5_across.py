"""Figure 5 of the paper: from one column, tables of other data types join to current genes.

IDTrack matches a table of another data type from one of its columns, and does what an expert's sources tried in
turn do.

- a, the opener: one row of a legacy tumor matrix, the row the experiment's rule picks, by three routes (the usual
  route, a join by name; the careful route, the sources tried in turn; IDTrack from the ID column), each on a line
  that ends on the gene it gives and on the correlation of the row with that gene across the same tumors
  (`opening`; `crossmodal/scores/{label}/cases.tsv`);
- b, the sheet's largest panel: nine kinds of table, three routes, two outcomes side by side: the rows each route
  leaves without their gene on a logarithmic axis, and the rows it puts on another gene (`nine_tables`), under the
  sheet's key of the routes' marks (`marks_key`) and the direction in which both axes read better;
- c, IDTrack less the careful route, one mark per table of the nine kinds on one axis that is compressed beyond the
  scorecard's margin, the margin tinted, each table marked by its verdict as Extended Data Figure 6a marks it
  (`forest`, `VERDICT_INK`);
- d, the rows only IDTrack answers, where no source of the careful route names a gene: how often right, by kind of
  table (`graph_only`).

The three panels of data share one column of their rows' names (`LABELS`, `PLOT`). The sheet is set in the sizes of
print (`style.printed`): nothing under 6.5 pt, a panel's title 8 pt.

The readers of the experiment's tables and the words of its tables (`rates`, `paired_tables`, `table_verdict`,
`table_words`, `table_label`, `open_mark`) are shared with Extended Data Figure 6, which draws every table by name
and, as its panel e, the most used expression array against Ensembl's own mapping of its probe sets.

IDTrack's circle is open where the call is the default one, given no release (docs/experiments/crossmodal.md, "The
default call"), and filled where the call dates the table itself (the chromatin scores, matched at the table's
date: `idtrack_dated`, the call `keys/use.py` states for that task); the careful route's square is filled and the
usual route's diamond open.

Every mark is read from the experiment `crossmodal`'s published tables (the held-out half from their sealed twins);
every number printed is a stated key or a row of the table of analyses made after the opening (docs/paper.md).
"""
from __future__ import annotations

import math
import re
from pathlib import Path

from matplotlib.patches import Rectangle

from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper import values as V
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources
from idtrack_reproducibility.paper.keys.use import NETWORK_TABLE, PAIRED_ROUTES

__all__ = ["BETTER", "CAREFUL", "HEADLINE", "HEIGHT", "KINDS", "LABELS", "LEVEL", "PAIRED", "PLOT", "RATES",
           "RATES_OPEN", "SEALED", "STUDIES", "VERDICT_INK", "draw", "forest", "graph_only", "marks_key", "nine_tables",
           "open_mark", "opening", "outcomes", "paired_tables", "rates", "slug", "table_label", "table_verdict",
           "table_words"]

HEIGHT = 6.45
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
HEADLINE = ("IDTrack matches a table of another data type from one of its columns, and does what an expert's "
            "sources tried in turn do.")
PANELS = 4
"""The lettered panels, a to d."""
EDGE = 0.045
"""The sheet's margin on every side: nothing nearer the trim."""
LEFT = EDGE
RIGHT = style.WIDTH - EDGE
DATED = False
"""How IDTrack's headline calls of this figure were made: the default call, given no release (its circle open)."""
SELF_DATED = ("chromatin",)
"""The tasks whose stated reading dates the table itself (`idtrack_dated`; its circle filled)."""


def _dated(task: str) -> bool:
    """Whether IDTrack's reading of a task was given a date: filled where it dates the table itself."""
    return task in SELF_DATED or DATED

OPEN = "results/experiments/crossmodal/scores/{label}"
SEALED = "results/experiments/sealed/crossmodal/scores/{label}"
CASES = f"{OPEN}/cases.tsv"
RATES_OPEN = f"{OPEN}/rates.tsv"
"""The routes that ask nothing of IDTrack (the usual ones, each source alone) are scored on both halves here."""
RATES = f"{SEALED}/rates_sealed.tsv"
PAIRED = f"{SEALED}/paired_sealed.tsv"
EDGES_OPEN = f"{OPEN}/network/edges.tsv"
EDGES = f"{SEALED}/network/edges_sealed.tsv"
CALLS_OPEN = f"{OPEN}/pqtl/calls.tsv"
CALLS = f"{SEALED}/pqtl/calls_sealed.tsv"
STUDIES = "results/experiments/crossmodal/tables/mutations/studies.tsv"
PLATFORMS = "results/experiments/crossmodal/tables/arrays/platforms.tsv"


# ---- reading ---------------------------------------------------------------------------------------------------


def _held(src: Sources, key: str) -> tuple[float, float, float] | None:
    """A held number's estimate and interval, [estimate, low, high] (Wilson's where a bootstrap has no spread)."""
    raw = src.raw(key)
    if raw is None or raw[0] is None:
        return None
    raw = V.no_spread(raw)
    return float(raw[0]), float(raw[1]), float(raw[2])


def _central(src: Sources, key: str) -> float | None:
    """A key's central value as its words print it (`{valc:key}`), as a number: what a title's condition reads."""
    value = src.values.values.get(key)
    if value is None:
        return None
    return float(V.parts(value.format, value.raw)["c"].plain.replace("−", "-").replace(",", ""))


def rates(src: Sources, task: str, routes: tuple[str, ...], table: str = "all") -> dict[str, dict]:
    """{route: row} of the held-out rows (per row) of one table of a task: the routes that ask IDTrack from the
    sealed twin, the others from the published table, where they are scored on both halves."""
    out = {}
    for path in (RATES_OPEN, RATES):
        for r in src.table(path, task=task, table=table, half="sealed", per="row", route=list(routes)):
            out[r["route"]] = r
    return out


# ---- small drawings of this figure ------------------------------------------------------------------------------


def _t(ax, x, y, text, size="small", **kw):
    """Words at (x, y) of an axis (inches on a blank axis), left and centred by default."""
    kw.setdefault("color", style.INK)
    kw.setdefault("ha", "left")
    kw.setdefault("va", "center")
    return ax.text(x, y, text, fontsize=style.SIZE[size], zorder=kw.pop("zorder", 6), **kw)


def _orange(ax, x, y, side=0.035):
    """A small square in the hue of another gene centred on (x, y) of an axis in inches: an answer on another
    gene."""
    ax.add_patch(Rectangle((x - side / 2, y - side / 2), side, side, facecolor=style.HARM, edgecolor="none",
                           zorder=7))


def _band(ax, x0, x1, y, height, says):
    """The releases a table's identifiers cannot tell apart, on a strip: a grey ground and the ink span over it
    (`draw.span`'s mark, on a strip of its own)."""
    D.tinted(ax, x0, y - height / 2, x1 - x0, height, "grey", says, z=1)
    ax.plot([x0, x1], [y, y], color=style.INK, linewidth=1.6, solid_capstyle="butt", zorder=3)


def _arrow(ax, x0, x1, y, color=style.MUTED):
    """A thin arrow from x0 to x1 at height y: the next source tried where the one before names no gene."""
    ax.annotate("", (x1, y), (x0, y), arrowprops={"arrowstyle": "-|>", "color": color, "lw": style.LINE,
                                                  "mutation_scale": 4.5, "shrinkA": 0, "shrinkB": 0},
                annotation_clip=False)


# ---- a: the opener ----------------------------------------------------------------------------------------------


CAREFUL = ("NCBI", "Ensembl", "HGNC", "name")
"""The careful route's sources for the legacy matrix as panel a names them, in the order tried (the experiment's
`legacy` order `ncbi_record>ensembl_release>committee>symbol_exact`): NCBI's record of the ID, Ensembl's
cross-references of the target release, HGNC's checker, and the row's name as a gene name of that release."""


def opening(fig, src: Sources, top: float, bottom: float) -> None:
    """The opener: one row of the legacy tumor matrix, the row the experiment's rule picks (IDTrack right where the
    sources in turn name another gene; `cases.tsv`, task `legacy`, rule `idtrack_right_coalesced_another`, of the
    open half), matched by the three routes to the release the matrix was quantified again at, each route on a line
    of its own from the row: the usual route, a join by name, which ends on no gene; the careful route, the sources
    tried in turn (NCBI's record of the ID, Ensembl's table of that release, HGNC's file and the name itself, each
    tried where the one before names no gene), which ends on another gene; IDTrack, given no release as the task's call
    is (`DATED`), which enters the graph at the id and is carried by Ensembl's record to the target release. Each
    route's line ends on the gene it gives, and at the right, on the same line, on the correlation of the row with that
    gene across the same tumors (from 0 to 1; IDTrack's printed). The page holds only what the matrix holds: its size,
    its head and the row."""
    from idtrack_reproducibility.experiments.crossmodal.legacy.routes import TARGET

    title = "one row of a legacy tumor matrix, three routes: only IDTrack matches it to its gene"
    top = D.heading(fig, "a", D.wrap(fig, title, RIGHT - LEFT - 0.17, "title", True, vector=True), LEFT, top) - 0.03
    height = top - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, height, xlim=(0, style.WIDTH), ylim=(0, height))
    case = src.table(CASES, task="legacy", rule="idtrack_right_coalesced_another", half="open")[0]
    symbol, gene_id = case["row"].split("|")
    lead = style.LEAD["small"]

    # the three routes' lines, and the row they leave
    lanes = {"usual": height - 0.32, "careful": height - 0.66, "idtrack": height - 1.03}
    px, pw = LEFT + 0.02, 1.27
    p_top = height - 0.1
    yr = p_top - 0.56
    p_bottom = yr - 0.11
    D.page(ax, px, p_bottom, pw, p_top - p_bottom, z=3)
    _t(ax, px + 0.05, p_top - 0.1, "a legacy tumor matrix", fontweight="bold", va="center_baseline")
    _t(ax, px + 0.05, p_top - 0.1 - lead, src.words("{crossmodal.legacy_rows} rows, {crossmodal.legacy_tumors} "
                                                     "tumors"), color=style.SECONDARY, va="center_baseline")
    ax.plot([px + 0.04, px + pw - 0.04], [p_top - 0.29] * 2, color=style.HAIRLINE, linewidth=style.LINE, zorder=5)
    _t(ax, px + 0.05, p_top - 0.37, "symbol|NCBI gene ID", color=style.SECONDARY, va="center_baseline")
    ax.add_patch(Rectangle((px + 0.02, yr - 0.07), pw - 0.04, 0.14, facecolor="none", edgecolor=style.INK,
                           linewidth=0.8, zorder=6))
    name = _t(ax, px + 0.055, yr, symbol, "label", fontweight="bold", va="center_baseline")
    # the column's separator as a stroke of the capitals' height, the same room on both its sides
    bar = px + 0.055 + D.text_width(name) + 0.014
    ax.plot([bar, bar], [yr - 0.032, yr + 0.034], color=style.INK, linewidth=0.5, zorder=6, solid_capstyle="butt")
    _t(ax, bar + 0.024, yr, gene_id, "label", va="center_baseline")

    x_from, x_lane, x_end = px + pw - 0.02, 1.6, 3.3
    x_gene = x_end + 0.13
    words = {"usual": "the usual route: a join by name", "careful": "the careful route: sources tried in turn",
             "idtrack": "IDTrack, from the ID column"}
    _t(ax, x_gene, height - 0.05, f"target release {TARGET}", fontweight="bold", va="center_baseline")
    for kind, y in lanes.items():
        if kind == "idtrack":  # an identifier of another database, read into the graph
            D.bend(ax, x_from, yr, x_lane + 0.1, y, color=style.EXTERNAL, width=1.0, z=3)
        else:
            D.bend(ax, x_from, yr, x_lane, y, color=style.SECONDARY, width=style.THREAD["context"], z=3)
        D.mark(ax, x_lane + 0.07, y + 0.125, kind, kind == "careful", 3.8)
        _t(ax, x_lane + 0.14, y + 0.125, words[kind], fontweight="bold" if kind == "idtrack" else "normal",
           va="center_baseline")
    # the usual route: the symbol meets no gene of the release
    y = lanes["usual"]
    ax.plot([x_lane, x_end - 0.04], [y, y], color=style.SECONDARY, linewidth=style.THREAD["focus"], zorder=3)
    D.answer(ax, x_end + 0.04, y, None, dx=6.5)
    # the careful route: four sources, each tried where the one before names no gene (`CAREFUL`)
    y = lanes["careful"]
    ax.plot([x_lane, x_end - 0.03], [y, y], color=style.SECONDARY, linewidth=style.THREAD["focus"], zorder=3)
    pitch = 0.42
    for k, words_ in enumerate(CAREFUL):
        vx_ = x_lane + 0.3 + k * pitch
        D.volume(ax, vx_ - 0.035, y - 0.06, 0.07, 0.12, fill=style.SPINES[0], z=4)
        _t(ax, vx_, y - 0.085, words_, color=style.SECONDARY, va="top", ha="center")
        if k:
            _arrow(ax, vx_ - pitch + 0.075, vx_ - 0.07, y + 0.035)
    _orange(ax, x_end + 0.04, y, 0.05)
    _t(ax, x_gene, y + 0.045, case["coalesced"], va="center_baseline")
    _t(ax, x_gene, y - 0.065, "another gene", color=style.SECONDARY, va="center_baseline")
    # IDTrack, given no release: the id read into the graph, carried by Ensembl's record to the target release
    y = lanes["idtrack"]
    entry = x_lane + 0.1
    D.lane(ax, entry, x_end - 0.02, y, born=True)
    D.ribbon(ax, [entry, x_end - 0.02], [y, y], "record", "lead", z=4)
    D.knot(ax, "read", entry, y, size=6.0, z=9)
    D.knot(ax, "answer", x_end + 0.04, y, size=6.4, z=8)
    _t(ax, (entry + x_end) / 2, y - 0.105, "carried by Ensembl’s record", color=style.SECONDARY, ha="center",
       va="center_baseline")
    _t(ax, x_gene, y + 0.045, case["idtrack"], fontweight="bold", va="center_baseline")
    _t(ax, x_gene, y - 0.065, "the row’s gene", color=style.SECONDARY, va="center_baseline")

    # what the tumors say of each gene given: the correlation of the row with it, on the route's own line
    cx0, cx1 = 4.42, RIGHT - 0.1
    _t(ax, RIGHT, height - 0.05, "correlation across", color=style.SECONDARY, ha="right", va="center_baseline")
    _t(ax, RIGHT, height - 0.05 - lead, "the same tumors", color=style.SECONDARY, ha="right", va="center_baseline")
    rho = {"careful": float(case["rho_coalesced"]), "idtrack": float(case["rho_idtrack"])}
    foot = lanes["idtrack"] - 0.085
    for end, text in ((cx0, "0"), (cx1, "1")):
        ax.plot([end, end], [foot, lanes["careful"] + 0.07], color=style.HAIRLINE, linewidth=style.LINE, zorder=1)
        _t(ax, end, foot - 0.02, text, color=style.SECONDARY, ha="center", va="top")
    for kind, value in rho.items():
        y = lanes[kind]
        ax.plot([cx0, cx1], [y, y], color=style.HAIRLINE, linewidth=style.LINE, zorder=2)
        x = cx0 + value * (cx1 - cx0)
        if kind == "careful":
            _orange(ax, x, y, 0.045)
        else:
            D.mark(ax, x, y, "idtrack", DATED, 3.8)
            _t(ax, x - 0.07, y + 0.01, src.words("{crossmodal.case_rho_dated}"), fontweight="bold", ha="right",
               va="center_baseline").set_bbox({"facecolor": style.PAPER, "edgecolor": "none", "pad": 0.6})


# ---- b: nine kinds of table, three routes, two outcomes ---------------------------------------------------------


KINDS = (("legacy tumor matrix", "legacy"), ("expression array", "arrays"), ("guide library", "guides"),
         ("chromatin scores", "chromatin"), ("protein network", "network"), ("proteomic platform", "pqtl"),
         ("mutation tables", "mutations"), ("proteomes", "proteomes"), ("antibody panel", "antibodies"))
"""The nine kinds of table, in the order of panels b and c: words, and the task of the experiment. The reading of
IDTrack, the table and the usual route of each are those the text states (`paper.keys.use.PAIRED_ROUTES`)."""
ROUTES = ("usual", "careful", "idtrack")
"""The three routes of panels b and c, by the kind of their mark."""
STATED = {
    "legacy": ("legacy_judged_rows", ("legacy_symbol_lost", "legacy_turn_lost", "legacy_idtrack_lost"),
               (None, "legacy_turn_contradicted", "legacy_idtrack_contradicted")),
    "arrays": ("array_probe_sets", ("array_symbol_lost", "array_turn_lost", "array_idtrack_lost"), (None,) * 3),
    "guides": ("guides_labels", ("guides_symbol_lost", "guides_turn_lost", "guides_idtrack_lost"), (None,) * 3),
    "chromatin": ("chromatin_genes", ("chromatin_name_lost", "chromatin_turn_lost", "chromatin_idtrack_lost"),
                  (None, "chromatin_turn_another", "chromatin_idtrack_another")),
    "network": (None, ("network_id_lost", None, "network_idtrack_lost"),
                ("network_id_another", None, "network_idtrack_another")),
    "pqtl": ("pqtl_associations", ("pqtl_label_lost", None, "pqtl_idtrack_lost"), (None,) * 3)}
"""The stated keys (`crossmodal.<key>`) that count a kind's rows: the rows judged, then per route (`ROUTES`) the rows
left without their gene and the rows on another gene. Where a key states a count its mark stands at it; every other
mark is read from the experiment's tables."""


def outcomes(src: Sources) -> list[tuple[str, str, dict[str, list]]]:
    """Per kind of table (words, task), for each route (`ROUTES`) its two outcomes as shares of the table's rows:
    the rows left without their gene, and the rows on another gene (a pair of shares where a stated key gives a
    span). The network is counted in its links and the proteomic platform in its associations (`EDGES`, `CALLS`),
    every other kind in the rows of the experiment's rates; the three kinds of several tables are pooled over them."""
    edges = {r["route"]: r for path in (EDGES_OPEN, EDGES) for r in src.table(path, table=NETWORK_TABLE,
                                                                              half="sealed")}
    calls = {r["route"]: r for path in (CALLS_OPEN, CALLS) for r in src.table(path, half="sealed")}
    out = []
    for words, task in KINDS:
        reading, table, (turn, usual, *_) = PAIRED_ROUTES[task]
        routes = dict(zip(ROUTES, (usual, turn, reading)))
        if task == "network":
            base = {k: edges.get(r) for k, r in routes.items()}
            units = next((float(r["links"]) for r in base.values() if r), None)
            cell = {k: [float(r["lost"]) / units, float(r["another"]) / units] if r else [None, None]
                    for k, r in base.items()}
        elif task == "pqtl":
            base = {k: calls.get(r) for k, r in routes.items()}
            units = next((float(r["rows"]) for r in base.values() if r), None)
            cell = {k: [float(r["no_call"]) / units, float(r["other"]) / units] if r else [None, None]
                    for k, r in base.items()}
        else:
            got = rates(src, task, tuple(routes.values()), table)
            units = next((float(r["units"]) for r in got.values()), None)
            cell = {k: [float(got[r]["none"]) / units, float(got[r]["another"]) / units] if r in got else [None, None]
                    for k, r in routes.items()}
        of, lost, another = STATED.get(task, (None, (None,) * 3, (None,) * 3))
        stated_units = src.raw(f"crossmodal.{of}") if of else None
        units = float(stated_units) if stated_units else units
        for kind, lost_key, another_key in zip(ROUTES, lost, another):
            for at, key in ((0, lost_key), (1, another_key)):
                value = src.raw(f"crossmodal.{key}") if key else None
                if value is None or not units:
                    continue
                cell[kind][at] = (tuple(float(v) / units for v in value) if isinstance(value, (list, tuple))
                                  else float(value) / units)
        out.append((words, task, cell))
    return out


def open_mark(ax, x: float, y: float, kind: str, filled: bool, size: float, color: str | None = None,
              z: float = 5) -> None:
    """A route's mark (`draw.mark`); an open mark is drawn as its outline alone, so that a mark it lies on (the
    careful route's square under IDTrack's circle) shows through it."""
    if filled:
        D.mark(ax, x, y, kind, True, size, color=color, z=z)
        return
    grey = color or style.ROUTE_GREY[kind]
    ax.plot([x], [y], marker=style.MARKS[kind], markersize=size, linestyle="none", zorder=z, clip_on=False,
            markerfacecolor="none", markeredgecolor=grey, markeredgewidth=0.7)


RISE = 0.27
"""How far a mark of panel b's right frame stands off its row's line, where the marks are set apart in height, in
rows."""
NEAR = 0.07
"""How near (inches along panel b's left axis) the careful route's square and IDTrack's circle may stand on one
line: nearer, the square stands a little over the line and the circle a little under it."""
LABELS = 1.34
"""Where the labels of the rows of panels b, c and d end (inches from the sheet's left edge), and `PLOT`, where their
plots begin: the three panels share the column of their rows' names."""
PLOT = 1.43
SPLIT = 3.46
"""Where the left plot of panel b and the plot of panel d end."""


BETTER = "fewer is better"
"""The direction in which both plots of panel b read better: fewer rows left without their gene, fewer on another."""


def marks_key(fig, y: float, dated: bool) -> None:
    """The sheet's key of the routes' marks, in one line centred at height `y` (inches from the sheet's bottom): the
    usual route an open diamond, the careful route a filled square, IDTrack's circle open where given no release
    and, with `dated`, filled where it dates the table itself."""
    kax = blank(fig, LEFT, y - 0.06, RIGHT - LEFT, 0.12, xlim=(0, RIGHT - LEFT), ylim=(0, 0.12))
    key = [("usual", False, "the usual route"), ("careful", True, "the careful route"),
           ("idtrack", False, "IDTrack, given no release")]
    if dated:
        key.append(("idtrack", True, "IDTrack, dated"))
    kx = 0.17
    for kind, filled, words in key:
        D.mark(kax, kx + 0.035, 0.06, kind, filled, 3.8)
        text = _t(kax, kx + 0.1, 0.06, words, fontweight="bold" if kind == "idtrack" else "normal",
                  va="center_baseline")
        kx += 0.1 + D.text_width(text) + 0.2


def nine_tables(fig, src: Sources, top: float, bottom: float) -> None:
    """Nine kinds of table, each a row on a band of its own (every second band grey, across both plots), the three
    routes on two axes side by side, each named over its plot: at the left the share of the table's rows each route
    leaves without their gene, on a logarithmic axis whose zero stands apart (the usual route an open diamond, the
    careful route a filled square, IDTrack an open circle where given no release and filled where it dates the table
    itself; the first and the last joined; the three marks on the row's line, and where the square and the circle
    would stand nearer than `NEAR` the square a little over the line and the circle a little under it); at the right,
    in orange, the share each puts on another gene, from zero, the three marks of a row apart in height, since there
    three often stand at one share (for the chromatin scores' careful route, the range over the orders in which its
    sources are tried, named in place). At the right end of the key's line, the direction in which both plots read
    better (`BETTER`). The title's words "most of the rows the usual route loses" stand only
    where, in every kind, IDTrack leaves fewer than half as many rows without their gene as the usual route (then it
    gives a gene to more than half of the rows that route loses, whichever rows IDTrack itself loses)."""
    try:
        rows = outcomes(src)
    except sources.Awaited as e:
        y = D.heading(fig, "b", "nine kinds of table, three routes: the rows each leaves without their gene", LEFT,
                      top)
        D.awaiting(blank(fig, LEFT, bottom, RIGHT - LEFT, y - bottom), e.what)
        return
    lost = [(cell["usual"][0], cell["idtrack"][0]) for _, _, cell in rows]
    if all(usual is not None and call is not None and 2 * call < usual for usual, call in lost):
        title = "in every kind of table IDTrack gives a gene to most rows the usual route loses"
    else:
        title = "nine kinds of table, three routes: the rows each leaves without their gene"
    y = D.heading(fig, "b", D.wrap(fig, title, RIGHT - LEFT - 0.17, "title", True, vector=True), LEFT, top)
    marks_key(fig, y - 0.075, any(_dated(task) for _, task, _ in rows))
    n = len(rows)
    plot_top, plot_bottom = y - 0.3, bottom + 0.16
    x0, x1, x2, x3 = PLOT, SPLIT, 3.78, RIGHT - 0.08
    # the direction in which both plots read better, at the right end of the key's line
    cue = blank(fig, x2, y - 0.135, x3 - x2, 0.12, xlim=(0, x3 - x2), ylim=(0, 0.12))
    _t(cue, x3 - x2, 0.06, BETTER, color=style.SECONDARY, ha="right", va="center_baseline")
    ax = place(fig, x0, plot_bottom, x1 - x0, plot_top - plot_bottom)
    hx = place(fig, x2, plot_bottom, x3 - x2, plot_top - plot_bottom)
    zero, ticks = 2.5e-5, (1e-4, 1e-3, 1e-2, 1e-1, 1.0)
    ax.set_xscale("log")
    ax.set_xlim(zero, 1.0)
    ax.set_xticks([zero, *ticks])
    ax.set_xticklabels(["0", "0.01", "0.1", "1", "10", "100%"])
    ax.minorticks_off()
    hx.set_xlim(0, 0.04)
    hx.set_xticks([0, 0.02, 0.04])
    hx.set_xticklabels(["0", "2", "4%"])
    floor = -0.12  # room under the last row, so that no mark stands on the axis
    for a, words in ((ax, "rows left without their gene (logarithmic)"), (hx, "rows on another gene")):
        a.set_ylim(floor, n)
        a.spines["left"].set_visible(False)
        a.tick_params(axis="y", left=False, labelleft=False)
        style.quiet(a)
        D.axis_title(a, 0.0, 1.0, words, xycoords="axes fraction", ha="left", va="bottom", xytext=(0, 2.5),
                     textcoords="offset points")
    D.break_mark(ax, zero * 1.75, floor)

    def where(v: float) -> float:
        return zero if v <= 0 else max(v, zero)

    def along(v: float) -> float:
        """Where a share stands along the left axis, in inches."""
        return (x1 - x0) * (math.log10(where(v)) - math.log10(zero)) / -math.log10(zero)

    for k, (words, task, cell) in enumerate(rows):
        yc = n - k - 0.5
        filled = {"usual": False, "careful": True, "idtrack": _dated(task)}
        for a in (ax, hx):
            if k % 2 == 0:
                a.add_patch(Rectangle((a.get_xlim()[0], yc - 0.5), a.get_xlim()[1] - a.get_xlim()[0], 1.0,
                                      facecolor=style.TINTS["grey"], edgecolor="none", zorder=0.2))
            a.plot([*a.get_xlim()], [yc, yc], color=style.HAIRLINE, linewidth=0.4, zorder=0.5)
        ax.annotate(words, (zero, yc), xytext=(-72 * (PLOT - LABELS), 0), textcoords="offset points", ha="right",
                    va="center", fontsize=style.SIZE["label"], color=style.INK, annotation_clip=False)
        ends = [cell[kind][0] for kind in ("usual", "idtrack") if cell[kind][0] is not None]
        if len(ends) == 2:
            ax.plot([where(ends[0]), where(ends[1])], [yc, yc], color=style.SECONDARY,
                    linewidth=style.THREAD["focus"], zorder=2, solid_capstyle="butt")
        turn, call = cell["careful"][0], cell["idtrack"][0]
        near = turn is not None and call is not None and abs(along(turn) - along(call)) < NEAR
        lift = {"usual": 0.0, "careful": 0.17 if near else 0.0, "idtrack": -0.17 if near else 0.0}
        # at the right the usual route's diamond stands on the line, the square over it and IDTrack's circle under
        # it, so that three at one share all show
        for kind, size, z, dy in (("usual", 4.6, 4, 0.0), ("careful", 4.4, 5, RISE), ("idtrack", 3.9, 7, -RISE)):
            if cell[kind][0] is not None:
                D.mark(ax, where(cell[kind][0]), yc + lift[kind], kind, filled[kind], size, z=z)
            value = cell[kind][1]
            if value is None:
                continue
            if isinstance(value, tuple):  # a range: the share lies between its ends
                hx.plot([value[0], value[1]], [yc + dy, yc + dy], color=style.HARM, linewidth=0.9,
                        solid_capstyle="butt", zorder=4)
                for end in value:
                    hx.plot([end, end], [yc + dy - 0.15, yc + dy + 0.15], color=style.HARM, linewidth=0.9, zorder=4)
                hx.annotate("by source order", (max(value), yc + dy), xytext=(4, 0),
                            textcoords="offset points", ha="left", va="center", fontsize=style.SIZE["small"],
                            color=style.SECONDARY, annotation_clip=False)
            else:
                open_mark(hx, value, yc + dy, kind, filled[kind], {"usual": 3.6, "careful": 2.7, "idtrack": 3.0}[kind],
                          color=style.HARM, z=z)


# ---- c: IDTrack less the careful route, table by table --------------------------------------------------------


VERDICT_INK = {"ahead": style.INK, "within": style.MUTED, "few": style.MUTED, "behind": style.INK,
               "between": style.INK}
"""The ink of a table's mark by the scorecard's verdict (`table_verdict`), one convention for panel c and Extended
Data Figure 6a: ink where the table is ahead (its interval above zero) or behind or inconclusive (its interval
passes the margin's lower edge), grey where it is within the margin or too small for a verdict."""
LEVEL = "after.crossmodal.verdict.level_or_ahead_of_judged"
"""The row of the table of analyses after the opening that counts, of the tables with a verdict, those within the
margin or ahead."""


def paired_tables(src: Sources) -> list[dict]:
    """The held-out paired differences of IDTrack's default reading less the sources tried in turn on rows right,
    one row per table of the nine tasks (`PAIRED`; the pooled row of a task aside)."""
    return [r for r in src.table(PAIRED, half="sealed", idtrack="idtrack", other="coalesced") if r["table"] != "all"]


def table_verdict(row: dict) -> str:
    """The scorecard's verdict of one table (`paper.scorecard.verdict`, at the scorecard's margin, on the interval
    over the fold's units), as the table of analyses made after the opening judges it."""
    from idtrack_reproducibility.paper import scorecard

    return scorecard.verdict((float(row["right_diff"]), float(row["right_diff_low_unit"]),
                              float(row["right_diff_high_unit"])), int(row["judged_units"]))


def slug(text: str) -> str:
    """A table's name as a row's name of the table of analyses made after the opening writes it (lower case, every
    run of other characters than letters and digits one underscore)."""
    return re.sub(r"[^a-z0-9]+", "_", text.lower()).strip("_")


ORGANISMS = {"homo_sapiens": "human", "mus_musculus": "mouse", "macaca_mulatta": "rhesus",
             "macaca_fascicularis": "cynomolgus", "sus_scrofa": "pig"}
"""The organisms of the tables, by the words the paper's figures use."""
GENOMES = {"hg": "human", "mm": "mouse"}
"""The organism of a genome assembly's short name (`hg38`, `mm10`), as the chromatin annotations name theirs."""
LIBRARIES = {"avana": "Avana, human", "brunello": "Brunello, human", "brie": "Brie, mouse",
             "geckov2_human": "GeCKO v2, human", "geckov2_mouse": "GeCKO v2, mouse"}
"""The guide libraries by their published names; the tables name them in lower case."""
SINGLE = {"legacy": "legacy tumor matrix", "pqtl": "proteomic platform", "antibodies": "antibody panel"}
"""The tasks of one table each, by their words in panel b."""


def table_words(src: Sources) -> dict[tuple[str, str], str]:
    """{(task, table): the table's words} for the tables named from a table of their own: a study by its year and
    source, an array by its maker and organism."""
    out: dict[tuple[str, str], str] = {}
    for r in src.table(STUDIES):  # a study by its year and its source, as the portal names it: "2015 TCGA"
        source = r["name"].split("(")[-1].split(",")[0].strip() if "(" in r["name"] else r["study"]
        out[("mutations", r["study"])] = f"{r['year']} {source}"
    for r in src.table(PLATFORMS, chosen="1"):  # an array by its maker and organism: "Affymetrix, mouse"
        maker = re.sub(r"^\[[^]]*\]\s*", "", r["title"]).split()[0]
        out[("arrays", r["platform"])] = f"{maker}, {ORGANISMS.get(r['organism'], r['organism'])}"
    return out


def table_label(words: dict, task: str, table: str, siblings: list[str]) -> str:
    """The words of one table of a task (`siblings`: the task's tables, which a deposit's several tables are told
    apart among)."""
    if (task, table) in words:
        return words[(task, table)]
    if task in SINGLE:
        return SINGLE[task]
    if task == "network":
        version, organism = table.split(":")
        return f"{version} {ORGANISMS.get(organism, organism)}"
    if task == "guides":
        return LIBRARIES.get(table, table)
    if task == "chromatin":
        m = re.match(r"geneAnno([A-Za-z]+)(\d+)$", table)
        if m:
            genome = (m.group(1) + m.group(2)).lower()
            return f"{GENOMES.get(m.group(1).lower(), genome)}, {genome}"
    if task == "proteomes":  # a deposit by its accession; its several tables by the first word their files differ in
        accession, _, file = table.partition(":")
        others = [s.partition(":")[2] for s in siblings if s != table and s.partition(":")[0] == accession]
        if not others:
            return accession
        mine = [w for w in re.split(r"_+", file) if w]
        for k, word in enumerate(mine):
            if any(k >= len([w for w in re.split(r"_+", o) if w]) or [w for w in re.split(r"_+", o) if w][k] != word
                   for o in others):
                return f"{accession} {word}"
        return accession
    return table


def _swarm(xs: list[float], apart: float, step: float) -> list[float]:
    """Heights for marks at `xs` (inches along a row) so that no two stand nearer than `apart`: each mark, from the
    left, takes the height nearest the row's middle (0, one `step` up, one down, two up ...) that is free."""
    placed: list[tuple[float, float]] = []
    out = [0.0] * len(xs)
    for i in sorted(range(len(xs)), key=lambda j: xs[j]):
        level = 0
        while True:
            dy = step * ((level + 1) // 2) * (1 if level % 2 else -1)
            if all((xs[i] - px) ** 2 + (dy - py) ** 2 >= apart ** 2 for px, py in placed):
                break
            level += 1
        placed.append((xs[i], dy))
        out[i] = dy
    return out


FOLD = 24.0
"""How many times panel c's axis is compressed beyond the margin: a point there takes a twenty-fourth of the room
of a point within it."""
REACH = (-16.0, 40.0)
"""The ends of panel c's axis, in points."""


def _folded(margin: float, width: float):
    """Panel c's axis: points to inches along a plot `width` inches wide, linear within the margin and compressed
    `FOLD` times beyond it, from `REACH`'s lower end to its upper."""
    lo, hi = REACH
    unit = width / (2 * margin + ((-margin - lo) + (hi - margin)) / FOLD)  # inches per point within the margin
    left = (-margin - lo) / FOLD * unit

    def at(v: float) -> float:
        v = min(max(v, lo), hi)
        if v < -margin:
            return left - (-margin - v) / FOLD * unit
        if v > margin:
            return left + 2 * margin * unit + (v - margin) / FOLD * unit
        return left + (v + margin) * unit

    return at


def forest(fig, src: Sources, top: float, bottom: float) -> None:
    """IDTrack less the careful route, in points of held-out rows right: one open circle per table (IDTrack given no
    release), the tables of a kind on one row (the kinds in panel b's order, their names in its column), a table at
    the same place as another set beside it, on one axis for all: linear within the scorecard's margin, which is
    tinted, and compressed beyond it (`FOLD`), each change of scale a break on the axis. By the scorecard's verdict
    (`VERDICT_INK`, as Extended Data Figure 6a marks it) a table that is ahead is in ink and one within the margin
    grey; a table that is behind or inconclusive is in ink with its 95% interval, which shows why, and is named under
    its kind with its difference (a row of the table of analyses made after the opening). In each kind the table
    furthest ahead beyond the margin is named beside its mark, so that a gain is read as a loss is. The title's count
    (`LEVEL`) stands only where it is the count of the tables drawn as ahead or within."""
    margin = float(src.raw("scorecard.margin_points") or 2)
    try:
        tabs = paired_tables(src)
        words = table_words(src)
    except sources.Awaited as e:
        y = D.heading(fig, "c", "IDTrack against the careful route, table by table", LEFT, top)
        D.awaiting(blank(fig, LEFT, bottom, RIGHT - LEFT, y - bottom), e.what)
        return
    verdicts = [table_verdict(r) for r in tabs]
    level = src.after(LEVEL) if LEVEL in src.after_rows else None
    held = sum(v in ("ahead", "within") for v in verdicts)
    if level is not None and level.k == held and level.n == sum(v != "few" for v in verdicts):
        title = src.words(f"IDTrack is within the margin or ahead on {{aftk:{LEVEL}}} of the {{aftn:{LEVEL}}} tables "
                          "with a verdict")
    else:
        title = "IDTrack against the careful route, table by table"
    y = D.heading(fig, "c", D.wrap(fig, title, RIGHT - LEFT - 0.17, "title", True, vector=True), LEFT, top)
    plot_top, plot_bottom = y - 0.16, bottom + 0.15
    x0, x1 = PLOT, RIGHT - 0.08
    width, height = x1 - x0, plot_top - plot_bottom
    ax = blank(fig, x0, plot_bottom, width, height, xlim=(0, width), ylim=(0, height))
    at = _folded(margin, width)
    D.tinted(ax, at(-margin), 0, at(margin) - at(-margin), height, "grey", "the margin of the scorecard", z=0)
    ax.plot([at(0), at(0)], [0, height], color=style.SECONDARY, linewidth=style.LINE, zorder=1)
    # the axis: its rule, the ticks within the margin and beyond it, and a break at each change of scale
    ax.plot([0, width], [0, 0], color=style.SECONDARY, linewidth=style.LINE, zorder=4, clip_on=False)
    for v in (-15, -margin, -1, 0, 1, margin, 10, 20, 40):
        ax.plot([at(v)] * 2, [0, -0.03], color=style.SECONDARY, linewidth=style.LINE, zorder=4, clip_on=False)
        ax.text(at(v), -0.045, f"{v:g}".replace("-", "−"), fontsize=style.SIZE["tick"], color=style.SECONDARY,
                ha="center", va="top")
    for v in (-margin, margin):
        D.break_mark(ax, at(v) + (-0.055 if v < 0 else 0.055), 0.0, rise=0.022)
    head = height + 0.065  # the line over the plot: what the axis measures, and the marks' key
    D.axis_title(ax, LEFT + 0.17 - PLOT, head, "IDTrack minus the careful route, points", ha="left",
                 va="center_baseline")
    kx = width
    for colour, whisker, text in ((VERDICT_INK["behind"], True, "behind or inconclusive (95% CI)"),
                                  (VERDICT_INK["within"], False, "within the margin"),
                                  (VERDICT_INK["ahead"], False, "ahead")):
        t = ax.text(kx, head, text, fontsize=style.SIZE["small"], color=style.SECONDARY, ha="right",
                    va="center_baseline")
        kx -= D.text_width(t) + (0.13 if whisker else 0.075)
        if whisker:
            ax.plot([kx - 0.07, kx + 0.07], [head] * 2, color=colour, linewidth=0.7, zorder=5, clip_on=False)
            for end in (kx - 0.07, kx + 0.07):
                ax.plot([end, end], [head - 0.025, head + 0.025], color=colour, linewidth=0.7, zorder=5,
                        clip_on=False)
        D.mark(ax, kx, head, "idtrack", DATED, 3.0, color=colour)
        kx -= 0.26 if whisker else 0.2
    # each kind's tables as a swarm about the middle of its row; a row is as tall as its swarm and its names ask
    size = 1.9
    apart, step = 0.031, 0.031  # wider than a mark with its edge, so that the marks about zero do not chain
    lead = style.LEAD["small"]
    swarms = []
    for kind_words, task in KINDS:
        mine = [(r, v) for r, v in zip(tabs, verdicts) if r["task"] == task]
        offsets = _swarm([at(100 * float(r["right_diff"])) for r, _ in mine], apart, step)
        named = [r for r, v in mine if v not in ("ahead", "within", "few")]
        # a row is no shorter than the lines of its name: its kind, and under it each table named
        reach = max([abs(o) for o in offsets] + [(style.LEAD["label"] + lead * len(named)) / 2 - 0.022])
        swarms.append((kind_words, task, mine, offsets, named, reach))
    need = sum(2 * s[-1] + 0.04 for s in swarms)
    spare = (height - need) / len(swarms)
    if spare < 0:
        raise ValueError(f"the rows of the tables ask {need:.2f} in and the panel's plot is {height:.2f} in tall")
    yy = height
    for k, (kind_words, task, mine, offsets, named, reach) in enumerate(swarms):
        tall = 2 * reach + 0.04 + spare
        yc = yy - tall / 2
        if k:
            ax.plot([0, width], [yy, yy], color=style.PAPER, linewidth=1.0, zorder=0.6)
        yy -= tall
        siblings = [r["table"] for r, _ in mine]
        lines = [(kind_words, "label")]
        for r in named:  # the tables that are behind or inconclusive, by name, under their kind
            name = f"after.crossmodal.behind.{task}.{slug(r['table'])}"
            value = src.words(f" {{aft:{name}}}") if name in src.after_rows else ""
            lines.append((table_label(words, task, r["table"], siblings) + value, "small"))
        for j, (text, size_) in enumerate(lines):
            ax.text(LABELS - PLOT, yc + lead * ((len(lines) - 1) / 2 - j), text, fontsize=style.SIZE[size_],
                    color=style.INK, ha="right", va="center")
        beyond = [r for r, v in mine if 100 * float(r["right_diff"]) > margin and v == "ahead"]
        furthest = max(beyond, key=lambda r: float(r["right_diff"])) if beyond else None
        for (r, verdict), dy in zip(mine, offsets):
            x = at(100 * float(r["right_diff"]))
            grey = VERDICT_INK[verdict] == style.MUTED
            D.mark(ax, x, yc + dy, "idtrack", DATED, size, z=4 if grey else 6, color=VERDICT_INK[verdict])
            if r in named:  # its interval, which passes the margin's edge
                ends = [at(100 * float(r["right_diff_low_unit"])), at(100 * float(r["right_diff_high_unit"]))]
                ax.plot(ends, [yc + dy] * 2, color=style.INK, linewidth=0.7, zorder=5, solid_capstyle="butt")
                for end in ends:
                    ax.plot([end, end], [yc + dy - 0.025, yc + dy + 0.025], color=style.INK, linewidth=0.7,
                            zorder=5, solid_capstyle="butt")
            elif r is furthest:  # named at the right of its mark, or at its left where the plot ends
                label = table_label(words, task, r["table"], siblings)
                fits = x + 0.06 + D.measure(fig, label, "small") <= width
                ax.text(x + (0.06 if fits else -0.06), yc + dy, label, fontsize=style.SIZE["small"],
                        color=style.INK, ha="left" if fits else "right", va="center", zorder=7)


# ---- d: what only IDTrack answers ---------------------------------------------------------------------------------


GRAPH_ONLY = ("guides", "arrays", "network", "chromatin", "mutations", "legacy", "proteomes")
"""The kinds of table of panel d, by the task of `crossmodal.graph_only_<task>_right_share`, each under its name of
panel b (`KINDS`)."""


def graph_only(fig, src: Sources, top: float, bottom: float) -> None:
    """The rows only IDTrack answers, where no source of the careful route names a gene: how often such answers are
    right, by kind of table, under the names of panel b and on its left plot's width, on an axis from zero named
    over the plot (IDTrack's circle, filled where the call dated the table, with its 95% interval on a hairline; at
    the right the share and the rows scored, the n of the share's key). The title names the lowest and the highest
    share drawn."""
    names = {task: words for words, task in KINDS}
    rows = []
    for task in GRAPH_ONLY:
        key = f"crossmodal.graph_only_{task}_right_share"
        held = _held(src, key)
        if held is not None:
            rows.append((names[task], *held, src.words(f"{{valc:{key}}}%"), src.words(f"{{valn:{key}}}"),
                         _dated(task), key))
    if rows:
        low_key, high_key = min(rows, key=lambda r: r[1])[-1], max(rows, key=lambda r: r[1])[-1]
        title = src.words(f"where no source answers, IDTrack is right for {{valc:{low_key}}}% to "
                          f"{{valc:{high_key}}}% of rows, by kind")
    else:
        title = "the rows only IDTrack answers: how often right, by kind of table"
    y = D.heading(fig, "d", D.wrap(fig, title, RIGHT - LEFT - 0.17, "title", True, vector=True), LEFT, top)
    plot_top, plot_bottom = y - 0.15, bottom + 0.15
    ax = place(fig, PLOT, plot_bottom, SPLIT - PLOT, plot_top - plot_bottom)
    n = len(rows)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, max(n, 1))
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    ax.set_xticks([0, 0.5, 1])
    ax.set_xticklabels(["0", "50", "100%"])
    style.quiet(ax)
    c_value, c_rows = 72 * 0.5, 72 * 1.25  # the columns of the share and of the rows scored, in points
    D.axis_title(ax, 0.0, 1.0, "answers right", xycoords="axes fraction", ha="left", va="bottom", xytext=(0, 2.5),
                 textcoords="offset points")
    for k, (label, est, low, high, text, judged, dated, _) in enumerate(rows):
        yc = n - k - 0.5
        ax.plot([0, 1], [yc, yc], color=style.HAIRLINE, linewidth=0.4, zorder=1)
        ax.plot([low, high], [yc, yc], color=style.INK, linewidth=0.7, zorder=3, solid_capstyle="butt")
        for end in (low, high):  # ticked ends: an interval narrower than its mark is seen
            ax.plot([end, end], [yc - 0.22, yc + 0.22], color=style.INK, linewidth=0.5, zorder=3,
                    solid_capstyle="butt")
        D.mark(ax, est, yc, "idtrack", dated, 3.2)
        ax.annotate(label, (0, yc), xytext=(-72 * (PLOT - LABELS), 0), textcoords="offset points", ha="right",
                    va="center", fontsize=style.SIZE["label"], color=style.INK, annotation_clip=False)
        ax.annotate(text, (1, yc), xytext=(c_value, 0), textcoords="offset points", ha="right", va="center",
                    fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)
        ax.annotate(judged, (1, yc), xytext=(c_rows, 0), textcoords="offset points", ha="right", va="center",
                    fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
    if rows:
        D.axis_title(ax, 1.0, 1.0, "rows scored", xycoords="axes fraction", ha="right", va="bottom",
                     xytext=(c_rows, 2.5), textcoords="offset points")


# ---- the sheet -------------------------------------------------------------------------------------------------


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner), in the sizes of print
    (`style.printed`)."""
    src = Sources(repository, data)
    with style.printed():
        fig = style.figure(HEIGHT)
        opening(fig, src, top=HEIGHT - 0.04, bottom=5.07)
        nine_tables(fig, src, top=5.005, bottom=3.275)
        forest(fig, src, top=3.22, bottom=1.255)
        graph_only(fig, src, top=1.2, bottom=EDGE)
    return fig
