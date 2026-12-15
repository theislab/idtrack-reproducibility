"""Figure 5 of the paper: from one column, tables of other data types join to today's genes.

IDTrack reads a table of another data type from one of its columns, and does what an expert's sources tried in turn
do.

- a, the opener: one row of a legacy tumor matrix, the row the experiment's rule picks, read by three routes (a join
  by name; the sources tried in turn; IDTrack from the id column), the correlation of the row's tumors with what
  two of them answer, and four tables dating themselves (`opening`; `crossmodal/scores/{label}/cases.tsv`,
  `dating.tsv`);
- b, nine kinds of table, three routes, two outcomes side by side: the rows each route leaves without their gene on
  a logarithmic axis, and the rows it puts on another gene (`nine_tables`);
- c, IDTrack less the sources in turn, one mark per table of the nine kinds, with the margin tinted (`forest`);
- d, the most used expression array against Ensembl's own mapping of its probe sets (`array`);
- e, the rows only IDTrack answers, where no source tried in turn names a gene: how often right, by table
  (`graph_only`).

The readers of the experiment's tables and the words of its tables (`rates`, `paired_tables`, `table_verdict`,
`table_words`, `table_label`, `open_mark`) are shared with Extended Data Figure 6, which draws every table by name.

IDTrack's circle is open where the call is the default one, given no release (docs/experiments/crossmodal.md, "The
default call"), and filled where the call dates the table itself (the chromatin scores, read at the table's date:
`idtrack_dated`, the reading `keys/use.py` states for that task); the careful route's square is filled and the usual
route's diamond open.

Every mark is read from the experiment `crossmodal`'s published tables (the held-out half from their sealed twins);
every number printed is a stated key or a row of the table of analyses made after the opening (docs/paper.md).
"""
from __future__ import annotations

import re
from pathlib import Path

from matplotlib.patches import Rectangle

from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper import values as V
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources
from idtrack_reproducibility.paper.keys.use import NETWORK_TABLE, PAIRED_ROUTES

__all__ = ["HEADLINE", "HEIGHT", "KINDS", "LEVEL", "PAIRED", "RATES", "RATES_OPEN", "SEALED", "STUDIES", "array",
           "draw", "forest", "graph_only", "nine_tables", "open_mark", "opening", "outcomes", "paired_tables",
           "rates", "slug", "table_label", "table_verdict", "table_words"]

HEIGHT = 6.45
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
HEADLINE = ("IDTrack reads a table of another data type from one of its columns, and does what an expert's sources "
            "tried in turn do.")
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


def opening(fig, src: Sources, top: float, bottom: float) -> None:
    """The opener: one row of the legacy tumor matrix, the row the experiment's rule picks (IDTrack right where the
    sources in turn name another gene; `cases.tsv`, task `legacy`, rule `idtrack_right_coalesced_another`, of the
    open half), read by the three routes to the release the matrix was quantified again at: a join by name, which
    ends; the sources tried in turn (NCBI's record of the id, Ensembl's table of that release, HGNC's file),
    which end on another gene; IDTrack, which enters the graph at the id, at the releases the matrix dates to, and
    is carried to the release asked. Under the page, the correlation of the row's tumors with the two genes
    answered; at the right, four tables dating themselves (`dating.tsv`, through their stated keys)."""
    from idtrack_reproducibility.experiments.crossmodal.legacy.routes import TARGET

    top = D.heading(fig, "a", "one row of a legacy matrix, three routes: only IDTrack reaches the tumors’ gene",
                    LEFT, top) - 0.02
    height = top - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, height, xlim=(0, style.WIDTH), ylim=(0, height))
    case = src.table(CASES, task="legacy", rule="idtrack_right_coalesced_another", half="open")[0]
    symbol, gene_id = case["row"].split("|")

    # the page of the matrix: its rows drawn as lines, the chosen row written and framed
    px, pw, py = 0.2, 1.12, 0.5
    ph = height - 0.02 - py
    D.page(ax, px, py, pw, ph, z=3)
    top_ = py + ph
    _t(ax, px + 0.05, top_ - 0.075, "a legacy tumor matrix", "tick", fontweight="bold")
    _t(ax, px + 0.05, top_ - 0.165, src.words("{crossmodal.legacy_rows} rows, {crossmodal.legacy_tumors} tumors"),
       color=style.SECONDARY)
    ax.plot([px + 0.04, px + pw - 0.04], [top_ - 0.215] * 2, color=style.HAIRLINE, linewidth=style.LINE, zorder=5)
    _t(ax, px + 0.05, top_ - 0.26, "symbol|NCBI gene id", color=style.SECONDARY)
    vx = px + 0.8
    _t(ax, vx, top_ - 0.26, "tumors", color=style.SECONDARY)
    pitch = 0.1
    rows = [top_ - 0.35 - k * pitch for k in range(5)]
    chosen = 2
    for k, y in enumerate(rows):
        if k != chosen:
            ax.plot([px + 0.05, px + 0.05 + (0.5, 0.36, 0, 0.44, 0.4, 0.52)[k]], [y, y], color=style.MUTED,
                    linewidth=0.6, zorder=5)
        for j in range(3):
            ax.plot([vx + j * 0.08, vx + j * 0.08 + 0.05], [y, y], color=style.INK if k == chosen else
                    style.SPINES[1], linewidth=0.9 if k == chosen else 0.6, zorder=5)
    yr = rows[chosen]
    ax.add_patch(Rectangle((px + 0.015, yr - pitch / 2), pw - 0.03, pitch, facecolor="none", edgecolor=style.INK,
                           linewidth=0.8, zorder=6))
    name = _t(ax, px + 0.05, yr, symbol, "tick", fontweight="bold", va="center_baseline")
    # the column's separator as a stroke of the capitals' height, the same room on both its sides, clear of the
    # row's outline
    bar = px + 0.05 + D.text_width(name) + 0.013
    ax.plot([bar, bar], [yr - 0.028, yr + 0.03], color=style.INK, linewidth=0.5, zorder=6, solid_capstyle="butt")
    _t(ax, bar + 0.022, yr, gene_id, "tick", va="center_baseline")

    # the correlation of the row's tumors with each gene answered, under the page
    _t(ax, px, 0.38, src.words("its tumors correlate {crossmodal.case_rho_dated} with\nthe gene IDTrack matches it "
                               "to"), va="center", linespacing=1.15)
    cx0, cx1, cy = px + 0.08, px + pw - 0.08, 0.14
    ax.plot([cx0, cx1], [cy, cy], color=style.SECONDARY, linewidth=style.LINE, zorder=3)
    _t(ax, cx0 - 0.03, cy, "0", color=style.SECONDARY, ha="right")
    _t(ax, cx1 + 0.03, cy, "1", color=style.SECONDARY)
    rho_turn, rho_call = float(case["rho_coalesced"]), float(case["rho_idtrack"])
    xt, xc = cx0 + rho_turn * (cx1 - cx0), cx0 + rho_call * (cx1 - cx0)
    _orange(ax, xt, cy, 0.032)
    D.mark(ax, xc, cy, "idtrack", DATED, 3.6)
    _t(ax, xt - 0.02, cy - 0.07, "the sources’", color=style.SECONDARY)
    _t(ax, xc + 0.02, cy - 0.07, "IDTrack’s", color=style.SECONDARY, ha="right")

    # three routes, from the row to the release asked
    x_from, x_lane, x_end = px + pw - 0.015, 1.55, 2.97
    lanes = {"usual": height - 0.25, "careful": height - 0.54, "idtrack": 0.29}
    words = {"usual": "a join by name", "careful": "the sources tried in turn",
             "idtrack": "IDTrack, from the id column"}
    _t(ax, x_lane - 0.03, height - 0.045, "to the release asked for", "note", fontweight="bold",
       va="center_baseline")
    low, high = src.raw("crossmodal.legacy_dated_release") or (None, None)
    first, last = 74, TARGET
    s0, s1 = x_lane + 0.1, x_end - 0.05

    def at(release: float) -> float:
        return s0 + (release - first + 0.5) * (s1 - s0) / (last - first + 1)

    entry = at(low if low is not None else first)
    for kind, y in lanes.items():
        if kind == "idtrack":  # an identifier of another database, read into the graph at the matrix's date
            D.bend(ax, x_from, yr, entry, y, color=style.EXTERNAL, width=1.0, z=3)
        else:
            D.bend(ax, x_from, yr, x_lane + 0.05, y, color=style.SECONDARY, width=style.THREAD["context"], z=3)
        D.mark(ax, x_lane + 0.22, y + 0.105, kind, kind == "careful", 3.6)
        _t(ax, x_lane + 0.28, y + 0.105, words[kind], "tick", fontweight="bold" if kind == "idtrack" else "normal",
           va="center_baseline")
    # the usual route: the symbol meets no gene of the release
    y = lanes["usual"]
    ax.plot([x_lane + 0.05, x_lane + 0.62], [y, y], color=style.SECONDARY, linewidth=style.THREAD["focus"], zorder=3)
    D.answer(ax, x_lane + 0.66, y, None)
    # the sources tried in turn: three volumes, each tried where the one before names no gene
    y = lanes["careful"]
    ax.plot([x_lane + 0.05, x_end - 0.03], [y, y], color=style.SECONDARY, linewidth=style.THREAD["focus"], zorder=3)
    tried = ("NCBI", "Ensembl", "HGNC")
    for k, words_ in enumerate(tried):
        vx_ = x_lane + 0.3 + k * 0.5
        D.volume(ax, vx_ - 0.035, y - 0.06, 0.07, 0.12, fill=style.SPINES[0], z=4)
        _t(ax, vx_, y - 0.11, words_, color=style.SECONDARY, va="top", ha="center")
        if k:
            _arrow(ax, vx_ - 0.42, vx_ - 0.07, y + 0.035)
    _orange(ax, x_end + 0.02, y, 0.045)
    _t(ax, x_end + 0.075, y + 0.035, case["coalesced"], va="center_baseline")
    _t(ax, x_end + 0.075, y - 0.055, "another gene", color=style.SECONDARY, va="center_baseline")
    # IDTrack: the id read at the releases the matrix dates to, carried by the record to the release asked
    y = lanes["idtrack"]
    rule_y = y - 0.1
    ax.plot([s0, s1], [rule_y, rule_y], color=style.SECONDARY, linewidth=style.LINE, zorder=3)
    if low is not None:
        D.tinted(ax, at(low) - 0.5 * (at(1) - at(0)), rule_y, at(high) - at(low) + (at(1) - at(0)), 0.17, "grey",
                 "the releases the matrix dates to", z=1)
        _t(ax, (at(low) + at(high)) / 2, rule_y - 0.058, src.words("{crossmodal.legacy_dated_release}, where "
                                                                     "its ids fit"), color=style.SECONDARY,
           ha="center")
    ax.plot([at(last)] * 2, [rule_y, rule_y - 0.014], color=style.SECONDARY, linewidth=style.LINE)
    _t(ax, at(last), rule_y - 0.058, "asked", color=style.SECONDARY, ha="center")
    D.lane(ax, entry, at(last), y, born=True)
    D.ribbon(ax, [entry, at(last)], [y, y], "record", "lead", z=4)
    D.knot(ax, "read", entry, y, size=6.0, z=9)
    D.knot(ax, "answer", x_end + 0.02, y, size=6.4, z=8)
    _t(ax, x_end + 0.075, y + 0.035, case["idtrack"], fontweight="bold", va="center_baseline")
    _t(ax, x_end + 0.075, y - 0.055, "the tumors’ gene", color=style.SECONDARY, va="center_baseline")

    # four tables dating themselves, on one row of releases
    sx0, sx1, lx = 4.38, 4.86, 3.83
    lo_r, hi_r = 72, 100

    def ax_x(release: float) -> float:
        return sx0 + (release - lo_r) * (sx1 - sx0) / (hi_r - lo_r)

    _t(ax, lx, height - 0.045, "each table dates itself", "note", fontweight="bold", va="center_baseline")
    _t(ax, lx, height - 0.14, "from its own identifiers", color=style.SECONDARY, va="center_baseline")
    strips = (("chromatin scores", "crossmodal.dated_chromatin_release", None),
              ("guides", "crossmodal.dated_guides_release", None),
              ("protein network", "crossmodal.dated_network_low", "crossmodal.dated_network_high"),
              ("legacy matrix", "crossmodal.legacy_dated_release", None))
    for k, (words_, key, key_high) in enumerate(strips):
        yy = height - 0.31 - k * 0.18
        _t(ax, lx, yy, words_, va="center_baseline")
        ax.plot([sx0, sx1], [yy, yy], color=style.HAIRLINE, linewidth=0.6, zorder=2)
        a = src.raw(key)
        if a is None:
            continue
        lo_b, hi_b = (a, src.raw(key_high)) if key_high else (a[0], a[1])
        _band(ax, ax_x(lo_b - 0.5), ax_x(hi_b + 0.5), yy, 0.1, "the releases a table dates to")
        _t(ax, sx1 + 0.04, yy, src.words(f"{{{key}}}–{{{key_high}}}" if key_high else f"{{{key}}}"),
           fontweight="bold", va="center_baseline")
    base = height - 0.31 - 3 * 0.18 - 0.1
    ax.plot([sx0, sx1], [base, base], color=style.SECONDARY, linewidth=style.LINE)
    for r in (75, 85, 95):
        ax.plot([ax_x(r)] * 2, [base, base - 0.02], color=style.SECONDARY, linewidth=style.LINE)
        _t(ax, ax_x(r), base - 0.055, str(r), color=style.SECONDARY, ha="center")
    D.axis_title(ax, sx0 - 0.04, base - 0.055, "release", ha="right", va="center")


# ---- b: nine kinds of table, three routes, two outcomes ---------------------------------------------------------


KINDS = (("legacy tumor matrix", "legacy"), ("expression array", "arrays"), ("guides of a screen", "guides"),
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


RISE = 0.35
"""How far a mark of panel b's right frame stands off its row's line, where the marks are set apart in height, in
rows."""


def nine_tables(fig, src: Sources, top: float, bottom: float) -> None:
    """Nine kinds of table, each a row, the three routes on two axes side by side: at the left the share of the
    table's rows each route leaves without their gene, on a logarithmic axis whose zero stands apart (the usual
    route an open diamond, the sources tried in turn a filled square, IDTrack an open circle where given no release
    and filled where it dates the table itself; the first and the last joined; the three marks on the row's line,
    the square the wider and under IDTrack's circle, so that a square at the same share shows its corners about the
    circle); at the right, in orange, the share each puts on another gene, from zero, the three marks of a row
    apart in height, since there three often stand at one share (for the chromatin scores' sources in turn, the span
    over the three orders in which they are tried, named in place). The title's words "most of the rows the usual
    join loses" stand only where, in every table, IDTrack leaves fewer than half as many rows without their gene as
    the usual route (then it gives a gene to more than half of the rows that route loses, whichever rows IDTrack
    itself loses)."""
    try:
        rows = outcomes(src)
    except sources.Awaited as e:
        y = D.heading(fig, "b", "nine kinds of table, three routes: the rows each leaves without their gene", LEFT,
                      top)
        D.awaiting(blank(fig, LEFT, bottom, RIGHT - LEFT, y - bottom), e.what)
        return
    lost = [(cell["usual"][0], cell["idtrack"][0]) for _, _, cell in rows]
    if all(usual is not None and call is not None and 2 * call < usual for usual, call in lost):
        title = "in every table IDTrack gives a gene to most of the rows the usual join loses"
    else:
        title = "nine kinds of table, three routes: the rows each leaves without their gene"
    y = D.heading(fig, "b", title, LEFT, top)
    # the routes' marks, named once in a line
    kax = blank(fig, LEFT, y - 0.125, RIGHT - LEFT, 0.11, xlim=(0, RIGHT - LEFT), ylim=(0, 0.11))
    key = [("usual", False, "the usual join"), ("careful", True, "the sources tried in turn"),
           ("idtrack", DATED, "IDTrack")]
    if any(_dated(task) != DATED for _, task, _ in rows):
        key.append(("idtrack", True, "IDTrack, at the table’s date"))
    kx = 0.16
    for kind, filled, words in key:
        D.mark(kax, kx + 0.035, 0.055, kind, filled, 3.6)
        text = _t(kax, kx + 0.09, 0.055, words, fontweight="bold" if words == "IDTrack" else "normal")
        kx += 0.09 + D.text_width(text) + 0.16
    n = len(rows)
    plot_top, plot_bottom = y - 0.17, bottom + 0.3
    x0, x1, x2, x3 = 1.4, 3.42, 3.76, RIGHT - 0.06
    ax = place(fig, x0, plot_bottom, x1 - x0, plot_top - plot_bottom)
    hx = place(fig, x2, plot_bottom, x3 - x2, plot_top - plot_bottom)
    zero, ticks = 2.5e-5, (1e-4, 1e-3, 1e-2, 1e-1, 1.0)
    ax.set_xscale("log")
    ax.set_xlim(zero, 1.0)
    ax.set_xticks([zero, *ticks])
    ax.set_xticklabels(["0", "0.01%", "0.1%", "1%", "10%", "100%"])
    ax.minorticks_off()
    ax.set_xlabel("rows left without their gene", labelpad=1.5)
    hx.set_xlim(0, 0.04)
    hx.set_xticks([0, 0.02, 0.04])
    hx.set_xticklabels(["0%", "2%", "4%"])
    hx.set_xlabel("rows on another gene", labelpad=1.5)
    for a in (ax, hx):
        a.set_ylim(0, n)
        a.spines["left"].set_visible(False)
        a.tick_params(axis="y", left=False, labelleft=False)
        style.quiet(a)
    D.break_mark(ax, zero * 1.75, 0.0)
    for t in ticks[:-1]:  # the decades, so that a mark is read against its neighbours
        ax.plot([t, t], [0, n], color=style.HAIRLINE, linewidth=0.3, zorder=0.4)

    def where(v: float) -> float:
        return zero if v <= 0 else max(v, zero)

    for k, (words, task, cell) in enumerate(rows):
        yc = n - k - 0.5
        filled = {"usual": False, "careful": True, "idtrack": _dated(task)}
        for a in (ax, hx):
            a.plot([*a.get_xlim()], [yc, yc], color=style.HAIRLINE, linewidth=0.4, zorder=0.5)
        ax.annotate(words, (zero, yc), xytext=(-9, 0), textcoords="offset points", ha="right", va="center",
                    fontsize=style.SIZE["label"], color=style.INK, annotation_clip=False)
        ends = [cell[kind][0] for kind in ("usual", "idtrack") if cell[kind][0] is not None]
        if len(ends) == 2:
            ax.plot([where(ends[0]), where(ends[1])], [yc, yc], color=style.SECONDARY,
                    linewidth=style.THREAD["focus"], zorder=2, solid_capstyle="butt")
        # at the left the three marks stand on the row's line; at the right the usual join's diamond stands on the
        # line, the square over it and IDTrack's circle under it, so that three at one share all show
        for kind, size, z, dy in (("usual", 4.4, 4, 0.0), ("careful", 4.5, 5, RISE), ("idtrack", 3.5, 7, -RISE)):
            if cell[kind][0] is not None:
                D.mark(ax, where(cell[kind][0]), yc, kind, filled[kind], size, z=z)
            value = cell[kind][1]
            if value is None:
                continue
            if isinstance(value, tuple):  # a span: the share lies between its ends
                hx.plot([value[0], value[1]], [yc + dy, yc + dy], color=style.HARM, linewidth=0.9,
                        solid_capstyle="butt", zorder=4)
                for end in value:
                    hx.plot([end, end], [yc + dy - 0.17, yc + dy + 0.17], color=style.HARM, linewidth=0.9, zorder=4)
                hx.annotate("by sources’ order", (max(value), yc + dy), xytext=(4, 0), textcoords="offset points",
                            ha="left", va="center", fontsize=style.SIZE["small"], color=style.SECONDARY,
                            annotation_clip=False)
            else:
                open_mark(hx, value, yc + dy, kind, filled[kind], {"usual": 3.4, "careful": 2.5, "idtrack": 2.8}[kind],
                          color=style.HARM, z=z)


# ---- c: IDTrack less the sources in turn, table by table --------------------------------------------------------


LEVEL = "after.crossmodal.verdict.level_or_ahead_of_judged"
"""The row of the table of analyses after the opening that counts, of the tables with a verdict, those within the
margin or ahead."""
FRAME = (-2.5, 2.5)
"""The frame of panel c, in points: a table beyond it is an arrow at its end."""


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


def forest(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """IDTrack less the sources tried in turn, in points of held-out rows read right: one mark per table, the tables
    of a kind on one row (the kinds in panel b's order), a table at the same place as another set beside it; the
    scorecard's margin tinted; a table beyond the frame an arrow beside its end, the arrows under one head. The
    tables within the margin or ahead by the scorecard's rule are grey; every other table with a verdict is in ink
    and named under its kind, beside its mark, with its difference (a row of the table of analyses made after the
    opening, †) and, inside the frame, its interval, which shows why it is not within the margin. The title's count
    (`LEVEL`, †) stands only where it is the count of the grey tables that have a verdict."""
    margin = src.raw("scorecard.margin_points") or 2
    try:
        tabs = paired_tables(src)
        words = table_words(src)
    except sources.Awaited as e:
        y = D.heading(fig, "c", "IDTrack against the sources tried in turn, table by table", left, top)
        D.awaiting(blank(fig, left, bottom, right - left, y - bottom), e.what)
        return
    verdicts = [table_verdict(r) for r in tabs]
    level = src.after(LEVEL) if LEVEL in src.after_rows else None
    held = sum(v in ("ahead", "within") for v in verdicts)
    if level is not None and level.k == held and level.n == sum(v != "few" for v in verdicts):
        title = src.words(f"IDTrack is within the margin or ahead on {{aftk:{LEVEL}}}† of the {{aftn:{LEVEL}}} "
                          "tables with a verdict")
    else:
        title = "IDTrack against the sources tried in turn, table by table"
    y = D.heading(fig, "c", D.wrap(fig, title, right - left - 0.17, "title", True, vector=True), left, top)
    label_w, name_w = 1.27, 0.2
    plot_top, plot_bottom = y - 0.17, bottom + 0.27
    width, height = right - left - label_w - name_w, plot_top - plot_bottom
    ax = place(fig, left + label_w, plot_bottom, width, height)
    lo, hi = FRAME
    ax.set_xlim(lo, hi)
    ax.set_ylim(0, height)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    style.quiet(ax)
    ax.set_xticks([-2, 0, 2])
    ax.set_xticklabels(["−2", "0", "2"])
    ax.set_xlabel("points, IDTrack minus the sources in turn", labelpad=1.5)
    D.tinted(ax, -margin, 0, 2 * margin, height, "grey", "the margin of the scorecard", z=0)
    ax.plot([0, 0], [0, height], color=style.SECONDARY, linewidth=style.LINE, zorder=1)
    ax.annotate(src.words("margin ±{scorecard.margin_points}"), (0, height), xytext=(0, 1.5),
                textcoords="offset points", ha="center", va="bottom", fontsize=style.SIZE["small"],
                color=style.SECONDARY, annotation_clip=False)
    # each kind's tables as a swarm about the middle of its row; a row is as tall as its swarm asks
    inch = width / (hi - lo)
    size = 1.8
    apart, step = 0.039, 0.039  # wider than a mark with its edge, so that the marks about zero do not chain
    swarms = []
    for kind_words, task in KINDS:
        mine = [(r, v) for r, v in zip(tabs, verdicts) if r["task"] == task]
        named = [r for r, v in mine if v not in ("ahead", "within", "few")]
        within = [(r, v) for r, v in mine if lo <= 100 * float(r["right_diff"]) <= hi]
        beyond = {end: [(r, v) for r, v in mine if (100 * float(r["right_diff"]) < lo if end == lo
                                                    else 100 * float(r["right_diff"]) > hi)] for end in (lo, hi)}
        offsets = _swarm([100 * float(r["right_diff"]) * inch for r, _ in within], apart, step)
        reach = max([abs(o) for o in offsets] + [step * (len(b) // 2) for b in beyond.values()]
                    + [0.1 * len(named)])  # a row with named tables stands clear of its neighbours' labels
        swarms.append((kind_words, task, mine, within, offsets, beyond, named, reach))
    spare = (height - sum(2 * s[-1] + 0.03 for s in swarms)) / len(swarms)
    if spare < 0:
        raise ValueError("the rows of the tables do not fit the panel's height")
    yy = height
    line = 7.0  # points between the lines of a row's label
    for kind_words, task, mine, within, offsets, beyond, named, reach in swarms:
        tall = 2 * reach + 0.03 + spare
        yc = yy - tall / 2
        if yy < height:
            ax.plot([lo, hi], [yy, yy], color=style.PAPER, linewidth=0.8, zorder=0.6)
        yy -= tall
        siblings = [r["table"] for r, _ in mine]
        lines = [kind_words]
        for r in named:  # the tables that are neither within the margin nor ahead, by name, under their kind
            name = f"after.crossmodal.behind.{task}.{slug(r['table'])}"
            value = src.words(f" {{aft:{name}}}†") if name in src.after_rows else ""
            lines.append(table_label(words, task, r["table"], siblings) + value)
        for k, text in enumerate(lines):
            ax.annotate(text, (lo - 0.48, yc), xytext=(-2, line * ((len(lines) - 1) / 2 - k)),
                        textcoords="offset points", ha="right", va="center", fontsize=style.SIZE["small"],
                        color=style.INK, annotation_clip=False)
        for (r, verdict), dy in zip(within, offsets):
            apart_ = verdict not in ("ahead", "within", "few")
            D.mark(ax, 100 * float(r["right_diff"]), yc + dy, "idtrack", DATED, size + (0.6 if apart_ else 0.0),
                   color=style.INK if apart_ else style.MUTED, z=6 if apart_ else 4)
            if apart_:  # its interval, which passes the margin's edge
                ends = [max(lo, 100 * float(r["right_diff_low_unit"])), min(hi, 100 * float(r["right_diff_high_unit"]))]
                ax.plot(ends, [yc + dy] * 2, color=style.INK, linewidth=0.7, zorder=5, solid_capstyle="butt")
                for end in ends:
                    if lo < end < hi:
                        ax.plot([end, end], [yc + dy - 0.025, yc + dy + 0.025], color=style.INK, linewidth=0.7,
                                zorder=5, solid_capstyle="butt")
        for end, group in beyond.items():
            for k, (r, verdict) in enumerate(group):  # a table beyond the frame: an arrow at the frame's end
                apart_ = verdict not in ("ahead", "within", "few")
                dy = step * ((k + 1) // 2) * (1 if k % 2 else -1)
                tail, tip = (end - 0.07, end - 0.4) if end == lo else (end + 0.07, end + 0.4)
                ax.annotate("", (tip, yc + dy), (tail, yc + dy), annotation_clip=False,
                            arrowprops={"arrowstyle": "-|>", "color": style.INK if apart_ else style.MUTED,
                                        "lw": 0.7, "mutation_scale": 4.5, "shrinkA": 0, "shrinkB": 0})
    if any(group for *_, beyond, _, _ in swarms for group in beyond.values()):  # the arrows, under one head
        ax.annotate("beyond the frame", (hi + 0.4, height), xytext=(0, 1.5), textcoords="offset points", ha="right",
                    va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)


# ---- d: against a source's own mapping ---------------------------------------------------------------------------


def array(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """On the most used expression array, named under the title, IDTrack less Ensembl's own
    mapping of its probe sets, in points: right (IDTrack's circle) and on another gene (IDTrack's circle in
    orange), each with its interval, as panel c draws a difference. The title states both: the gain in probe sets
    right and the cost in probe sets on another gene."""
    key_right = "crossmodal.paired.arrays.ensembl_probeset.right"
    key_another = "crossmodal.paired.arrays.ensembl_probeset.another"
    gain = _central(src, key_right)
    if gain is not None and gain > 0:
        title = src.words(f"against Ensembl’s mapping, {{valc:{key_right}}} points more right and "
                          f"{{valc:{key_another}}} more on another gene")
    else:
        title = "against Ensembl’s own mapping of the array’s probe sets"
    y = D.heading(fig, "d", D.wrap(fig, title, right - left - 0.17, "title", True, vector=True), left, top,
                  "the most used expression array")
    pair_h = 0.3
    pair_top = y - 0.08
    ax = place(fig, left + 0.72, pair_top - pair_h, right - left - 0.72 - 0.3, pair_h)
    ax.set_xlim(0, 3)
    ax.set_ylim(0, 2)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    ax.set_xticks([0, 1, 2, 3])
    ax.set_xticklabels(["0", "1", "2", "3"])
    style.quiet(ax)
    ax.set_xlabel("points, IDTrack minus Ensembl’s", labelpad=1.0)
    ax.plot([0, 0], [0, 2], color=style.SECONDARY, linewidth=style.LINE, zorder=1)
    for k, (words, key, colour) in enumerate((("right", key_right, style.INK),
                                              ("another gene", key_another, style.HARM))):
        yc = 1.45 - 0.95 * k
        held = _held(src, key)
        ax.annotate(words, (0, yc), xytext=(-4, 0), textcoords="offset points", ha="right", va="center",
                    fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)
        if held is None:
            continue
        est, low, high = (100 * v for v in held)
        # a difference: its interval with ticked ends and IDTrack's circle at its estimate, in orange for the
        # answers on another gene
        ax.plot([0, 3], [yc] * 2, color=style.HAIRLINE, linewidth=0.6, zorder=1)
        ax.plot([low, high], [yc] * 2, color=colour, linewidth=0.9, zorder=3, solid_capstyle="butt")
        for end in (low, high):
            ax.plot([end, end], [yc - 0.2, yc + 0.2], color=colour, linewidth=0.7, zorder=3)
        D.mark(ax, est, yc, "idtrack", DATED, 3.3, color=colour)
        ax.annotate(src.words(f"{{valc:{key}}}"), (3, yc), xytext=(3, 0), textcoords="offset points", ha="left",
                    va="center", fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)


# ---- e: what only the graph reads --------------------------------------------------------------------------------


GRAPH_ONLY = (("guides", "guides"), ("arrays", "arrays"), ("network", "network"), ("chromatin", "chromatin"),
              ("mutations", "mutations"), ("legacy matrix", "legacy"), ("proteomes", "proteomes"))
"""The tables of panel e: words, and the task of `crossmodal.graph_only_<task>_right_share`."""


def graph_only(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The rows only IDTrack answers, where no source tried in turn names a gene: how often such answers are right,
    by table, on an axis from zero (IDTrack's circle, filled where the reading was dated, and its interval on a pale
    track; at the right the share and the answers judged, the n of the share's key). The title names the lowest and
    the highest share drawn."""
    rows = []
    for words, task in GRAPH_ONLY:
        key = f"crossmodal.graph_only_{task}_right_share"
        held = _held(src, key)
        if held is not None:
            rows.append((words, *held, src.words(f"{{valc:{key}}}%"), src.words(f"{{valn:{key}}}"), _dated(task),
                         key))
    if rows:
        low_key, high_key = min(rows, key=lambda r: r[1])[-1], max(rows, key=lambda r: r[1])[-1]
        title = src.words(f"answers only IDTrack gives: {{valc:{low_key}}}% to {{valc:{high_key}}}% right, by "
                          "table")
    else:
        title = "the rows only IDTrack answers: how often right, by table"
    y = D.heading(fig, "e", D.wrap(fig, title, right - left - 0.17, "title", True, vector=True), left, top)
    ax = place(fig, left + 0.72, bottom + 0.17, right - left - 0.72 - 0.62, y - 0.14 - bottom - 0.17)
    n = len(rows)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, max(n, 1))
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    ax.set_xticks([0, 0.5, 1])
    ax.set_xticklabels(["0%", "50%", "100%"])
    style.quiet(ax)
    for k, (label, est, low, high, text, judged, dated, _) in enumerate(rows):
        yc = n - k - 0.5
        ax.plot([0, 1], [yc, yc], color=style.LANE, linewidth=2.4, solid_capstyle="butt", zorder=1)
        ax.plot([low, high], [yc, yc], color=style.INK, linewidth=0.7, zorder=3, solid_capstyle="butt")
        for end in (low, high):  # ticked ends, as panel d draws an interval: one narrower than its mark is seen
            ax.plot([end, end], [yc - 0.2, yc + 0.2], color=style.INK, linewidth=0.5, zorder=3,
                    solid_capstyle="butt")
        D.mark(ax, est, yc, "idtrack", dated, 2.8)
        ax.annotate(label, (0, yc), xytext=(-4, 0), textcoords="offset points", ha="right", va="center",
                    fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)
        ax.annotate(text, (1, yc), xytext=(23, 0), textcoords="offset points", ha="right", va="center",
                    fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)
        ax.annotate(judged, (1, yc), xytext=(44, 0), textcoords="offset points", ha="right", va="center",
                    fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
    if rows:
        ax.annotate("judged", (1, n), xytext=(44, 1.5), textcoords="offset points", ha="right", va="bottom",
                    fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)


# ---- the sheet -------------------------------------------------------------------------------------------------


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    opening(fig, src, top=HEIGHT - 0.03, bottom=4.94)
    nine_tables(fig, src, top=4.86, bottom=2.74)
    split = 3.28
    forest(fig, src, top=2.64, bottom=EDGE, left=LEFT, right=split - 0.06)
    array(fig, src, top=2.64, bottom=1.62, left=split, right=RIGHT)
    graph_only(fig, src, top=1.5, bottom=EDGE, left=split, right=RIGHT)
    return fig
