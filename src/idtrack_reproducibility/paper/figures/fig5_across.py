"""Figure 5 of the paper: from one column, tables of other data types join to today's genes.

IDTrack reads a table of another data type from one of its columns, and does what an expert's sources tried in turn
do.

- a, the opener: one row of a legacy tumor matrix, the row the experiment's rule picks, read by three routes (a join
  by name; the sources tried in turn; IDTrack from the id column), the correlation of the row's tumors with what
  two of them answer, and four tables dating themselves (`opening`; `crossmodal/scores/{label}/cases.tsv`,
  `dating.tsv`);
- b, six tables, three routes: rows left without their gene on one logarithmic axis (`six_tables`);
- c, what the same tumors say of the legacy matrix's rows (`tumors`);
- d, IDTrack less the sources in turn, table by table, with the margin tinted (`forest`);
- e, the most used expression array against Ensembl's own mapping of its probe sets (`array`);
- f, the rows only IDTrack answers, where no source tried in turn names a gene: how many, how often right, and the
  probe sets whose NCBI gene id is discontinued (`graph_only`).

IDTrack's circle is open where the call is the default one, given no release (docs/experiments/crossmodal.md, "The
default call"), and filled where the call dates the table itself (the chromatin scores, read at the table's date:
`idtrack_dated`, the reading `keys/use.py` states for that task); the careful route's square is filled and the usual
route's diamond open.

Every mark is read from the experiment `crossmodal`'s published tables (the held-out half from their sealed twins);
every number printed is a stated key or a row of the table of analyses made after the opening (docs/paper.md).
"""
from __future__ import annotations

from pathlib import Path

from matplotlib.patches import Rectangle

from idtrack_reproducibility.paper import values as V
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources

__all__ = ["HEADLINE", "HEIGHT", "array", "draw", "forest", "graph_only", "opening", "six_tables", "tumors"]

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

CASES = "results/experiments/crossmodal/scores/{label}/cases.tsv"
EDGES = "results/experiments/sealed/crossmodal/scores/{label}/network/edges_sealed.tsv"
CALLS = "results/experiments/sealed/crossmodal/scores/{label}/pqtl/calls_sealed.tsv"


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
    _t(ax, px + 0.05 + D.text_width(name) + 0.004, yr, f"|{gene_id}", "tick", va="center_baseline")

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
        _t(ax, (at(low) + at(high)) / 2, rule_y - 0.05, src.words("{crossmodal.legacy_dated_release}, where "
                                                                    "its ids fit"), color=style.SECONDARY,
           ha="center")
    ax.plot([at(last)] * 2, [rule_y, rule_y - 0.02], color=style.SECONDARY, linewidth=style.LINE)
    _t(ax, at(last), rule_y - 0.05, "asked", color=style.SECONDARY, ha="center")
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


# ---- b: six tables, three routes --------------------------------------------------------------------------------


def six_tables(fig, src: Sources, top: float, bottom: float) -> None:
    """Six tables of other data types, each a row on one logarithmic axis of rows left without their gene: the usual
    route (an open diamond), the sources tried in turn (a filled square), IDTrack (an open circle where given no
    release, filled where it dates the table itself), the first and the last joined; under a mark, in orange, its
    answers on another gene where a stated key counts them (for the chromatin scores, the span of the count over the
    three orders in which the sources are tried). Where the sources in turn have no stated count (the network, the
    platform), their count is read from the experiment's published table (`EDGES`, `CALLS`). The title's words
    "most of the rows the usual join loses" stand only where, in every table, IDTrack leaves fewer than half as many
    rows without their gene as the usual route (then it gives a gene to more than half of the rows that route loses,
    whichever rows IDTrack itself loses)."""
    edges = {r["route"]: r for r in src.table(EDGES, table="v11.0:homo_sapiens", half="sealed")}
    calls = {r["route"]: r for r in src.table(CALLS, half="sealed")}

    def raw(k):
        return src.raw(f"crossmodal.{k}")

    items = (
        ("legacy tumor matrix", "{crossmodal.legacy_judged_rows} judged rows", raw("legacy_symbol_lost"),
         raw("legacy_turn_lost"), raw("legacy_idtrack_lost"), True, ()),
        ("expression array", "{crossmodal.array_probe_sets} probe sets", raw("array_symbol_lost"),
         raw("array_turn_lost"), raw("array_idtrack_lost"), True, ()),
        ("guides of a screen", "{crossmodal.guides_labels} labels", raw("guides_symbol_lost"),
         raw("guides_turn_lost"), raw("guides_idtrack_lost"), True, ()),
        ("chromatin scores", "{crossmodal.chromatin_genes} genes", raw("chromatin_name_lost"),
         raw("chromatin_turn_lost"), raw("chromatin_idtrack_lost"), True,
         (("careful", raw("chromatin_turn_another"), "{crossmodal.chromatin_turn_another}"),
          ("idtrack", raw("chromatin_idtrack_another"), "{crossmodal.chromatin_idtrack_another}"))),
        ("protein network", "{valn:crossmodal.network_idtrack_kept_share} strongest links",
         raw("network_id_lost"), int(edges["coalesced"]["lost"]), raw("network_idtrack_lost"), True,
         (("usual", raw("network_id_another"), "{crossmodal.network_id_another}"),
          ("idtrack", raw("network_idtrack_another"), "{crossmodal.network_idtrack_another}"))),
        ("proteomic platform", "{crossmodal.pqtl_associations} associations", raw("pqtl_label_lost"),
         int(calls["coalesced"]["no_call"]), raw("pqtl_idtrack_lost"), True, ()),
    )
    tasks = ("legacy", "arrays", "guides", "chromatin", "network", "pqtl")
    if all(usual is not None and call is not None and 2 * call < usual for _, _, usual, _, call, _, _ in items):
        title = "in every table IDTrack gives a gene to most of the rows the usual join loses"
    else:
        title = "six tables, three routes: the rows each leaves without their gene"
    y = D.heading(fig, "b", title, LEFT, top)
    usual_by = ("by name", "by name", "by name", "by name", "by protein id", "by label")
    left, right = 1.6, 3.55
    head = 0.2
    ax = place(fig, left, bottom + 0.33, right - left, y - bottom - 0.33 - head)
    lo, hi = 2.0, 40000.0
    n = len(items)
    ax.set_xscale("log")
    ax.set_xlim(lo, hi)
    ax.set_ylim(0, n)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    ticks = (10, 100, 1000, 10000)
    ax.set_xticks([lo, *ticks])
    ax.set_xticklabels(["0", *[D.count(t) for t in ticks]])
    ax.minorticks_off()
    ax.set_xlabel("rows left without their gene (logarithmic axis)", labelpad=1.5)
    style.quiet(ax)
    D.break_mark(ax, lo * 1.3, 0.0)
    cols = {"usual": 36.0, "careful": 74.0, "idtrack": 110.0}
    heads = {"usual": "usual", "careful": "in turn", "idtrack": "IDTrack"}
    for kind, at in cols.items():
        label = ax.annotate(heads[kind], (hi, n), xytext=(at, 9.0), textcoords="offset points", ha="right",
                            va="center", fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False,
                            fontweight="bold" if kind == "idtrack" else "normal")
        wide = D.text_width(label) * 72
        D.mark(ax, 0, 0, kind, {"usual": False, "careful": True, "idtrack": DATED}[kind], 3.4,
               transform=D._points(ax, hi, n) + _shift(fig, at - wide - 4.0, 9.0))
    # under the heads, the key of orange and of IDTrack's filled circle
    key = ax.annotate("on another gene", (hi, n), xytext=(cols["idtrack"], 1.5), textcoords="offset points",
                      ha="right", va="center", fontsize=style.SIZE["small"], color=style.SECONDARY,
                      annotation_clip=False)
    at = cols["idtrack"] - D.text_width(key) * 72 - 4.5
    # (the swatch's right edge at `at`; the dated key's words end 9 points left of it)
    ax.add_patch(Rectangle((at - 3.0, 0.0), 3.0, 3.0, transform=D._points(ax, hi, n), facecolor=style.HARM,
                           edgecolor="none", zorder=5, clip_on=False))
    key = ax.annotate("at the table’s date", (hi, n), xytext=(at - 9.0, 1.5), textcoords="offset points",
                      ha="right", va="center", fontsize=style.SIZE["small"], color=style.SECONDARY,
                      annotation_clip=False)
    D.mark(ax, 0, 0, "idtrack", True, 3.4,
           transform=D._points(ax, hi, n) + _shift(fig, at - 9.0 - D.text_width(key) * 72 - 4.8, 1.5))

    def where(v):
        return lo if v <= 0 else v

    for k, (label, sub, usual, turn, call, turn_printed, harms) in enumerate(items):
        dated = _dated(tasks[k])
        yc = n - k - 0.38
        ax.plot([lo, hi], [yc, yc], color=style.HAIRLINE, linewidth=0.4, zorder=1)
        ax.annotate(label, (lo, yc), xytext=(-10, 2.9), textcoords="offset points", ha="right", va="center",
                    fontsize=style.SIZE["label"], color=style.INK, annotation_clip=False)
        ax.annotate(src.words(sub) + "; usual: " + usual_by[k], (lo, yc), xytext=(-10, -3.8),
                    textcoords="offset points", ha="right", va="center", fontsize=style.SIZE["small"],
                    color=style.SECONDARY, annotation_clip=False)
        ax.plot([where(usual), where(call)], [yc, yc], color=style.SECONDARY, linewidth=style.THREAD["focus"],
                zorder=2, solid_capstyle="butt")
        D.mark(ax, where(usual), yc, "usual", False, 4.4)
        D.mark(ax, where(turn), yc, "careful", True, 3.8)
        D.mark(ax, where(call), yc, "idtrack", dated, 4.0, z=7)
        for value, kind in ((usual, "usual"), (turn if turn_printed else None, "careful"), (call, "idtrack")):
            if value is not None:
                ax.annotate(D.count(value), (hi, yc), xytext=(cols[kind], 0), textcoords="offset points",
                            ha="right", va="center", fontsize=style.SIZE["tick"], color=style.INK,
                            fontweight="bold" if kind == "idtrack" else "normal", annotation_clip=False)
        for kind, value, words in harms:  # answers on another gene: the route's mark in orange, under its own
            yy = yc - (0.34 if kind == "careful" else 0.5)
            filled = {"usual": False, "careful": True, "idtrack": dated}[kind]
            if isinstance(value, (list, tuple)):  # a span: the count lies between its ends
                ax.plot([value[0], value[1]], [yy, yy], color=style.HARM, linewidth=0.8, solid_capstyle="butt",
                        zorder=4)
                for end in value:
                    ax.plot([end, end], [yy - 0.1, yy + 0.1], color=style.HARM, linewidth=0.8, zorder=4)
            else:
                D.mark(ax, value, yy, kind, filled, 3.0, color=style.HARM)
            yt = yc - 0.46
            if isinstance(value, (list, tuple)):  # a span over the orders in which the sources are tried
                printed = src.words(words).replace("–", " to ") + " by order"
            else:
                printed = src.words(words)
            text = ax.annotate(printed, (hi, yt), xytext=(cols[kind], 0), textcoords="offset points",
                               ha="right", va="center", fontsize=style.SIZE["small"], color=style.INK,
                               annotation_clip=False)
            wide = D.text_width(text) * 72
            D.mark(ax, 0, 0, kind, filled, 2.6, color=style.HARM,
                   transform=D._points(ax, hi, yt) + _shift(fig, cols[kind] - wide - 5.0, 0.0))
    D.note(fig, src.words("the network’s links kept on the right gene: by its protein ids "
                          "{valc:crossmodal.network_id_kept_share}%, by its own alias file "
                          "{valc:crossmodal.network_alias_kept_share}%, by IDTrack "
                          "{valc:crossmodal.network_idtrack_kept_share}%"), LEFT + 0.16, bottom + 0.075, "small")


def _shift(fig, dx: float, dy: float):
    """A shift of `dx`, `dy` points, added to a transform."""
    from matplotlib.transforms import ScaledTranslation

    return ScaledTranslation(dx / 72, dy / 72, fig.dpi_scale_trans)


# ---- c: what the same tumors say ---------------------------------------------------------------------------------


def tumors(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The legacy matrix's judged rows that the correlation with the matrix quantified again supports, per route,
    from zero (IDTrack's bar in blue, keyed as rows read through Ensembl's gene history); in orange beneath, the rows it contradicts where a stated key counts them (the
    sources in turn, IDTrack; the join by name's cell says it is not counted)."""
    y = D.heading(fig, "c", D.wrap(fig, src.words(
        "the tumors support {crossmodal.legacy_idtrack_supported} of the legacy matrix’s rows as IDTrack reads them"),
        right - left - 0.17, "title", True, vector=True), left, top)

    def raw(k):
        return src.raw(f"crossmodal.{k}")

    items = [D.Row("usual", "usual", raw("legacy_symbol_supported"), dated=False,
                   text=D.count(raw("legacy_symbol_supported"))),
             D.Row("in turn", "careful", raw("legacy_turn_supported"), raw("legacy_turn_contradicted"),
                   dated=True, text=D.count(raw("legacy_turn_supported")),
                   harm_text=D.count(raw("legacy_turn_contradicted"))),
             D.Row("IDTrack", "idtrack", raw("legacy_idtrack_supported"), raw("legacy_idtrack_contradicted"),
                   dated=DATED, bold=True, rests="record", text=D.count(raw("legacy_idtrack_supported")),
                   harm_text=D.count(raw("legacy_idtrack_contradicted")))]
    # what the blue of IDTrack's bar says: its rows are read through Ensembl's gene history (the hue's one meaning)
    key = blank(fig, left + 0.16, y - 0.13, right - left - 0.16, 0.1, xlim=(0, right - left - 0.16), ylim=(0, 0.1))
    key.add_patch(Rectangle((0.0, 0.02), 0.09, 0.06, facecolor=style.HISTORY, edgecolor="none"))
    key.text(0.13, 0.05, "rows read through Ensembl’s gene history", fontsize=style.SIZE["small"], ha="left",
             va="center", color=style.SECONDARY)
    ax = place(fig, left + 0.5, bottom + 0.32, right - left - 0.5 - 0.8, min(0.7, y - bottom - 0.6))
    heights = D.rows(ax, items, limits=(0, 10000), as_percent=False, ticks=(0, 10000), label_width=35,
           columns={"value": (25, "supported"), "harm": (57, "contradicted")})
    ax.set_xticklabels(["0", "10,000"])
    ax.set_xlabel(src.words("rows supported, of {crossmodal.legacy_judged_rows}"), labelpad=1.5)
    for row, yc in zip(items, heights):  # the contradicted rows' count, keyed in orange beside it
        if not row.harm_text:  # no stated count of the join by name's contradicted rows: the cell says so
            ax.annotate("not counted", (10000, yc), xytext=(57, 0), textcoords="offset points", ha="right",
                        va="center", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
        else:
            probe = ax.annotate(row.harm_text, (0, 0), fontsize=style.SIZE["tick"])
            wide = D.text_width(probe) * 72
            probe.remove()
            ax.add_patch(Rectangle((57 - wide - 5.6, -1.4), 2.8, 2.8, transform=D._points(ax, 10000, yc),
                                   facecolor=style.HARM, edgecolor="none", zorder=5, clip_on=False))


# ---- d: IDTrack less the sources in turn -------------------------------------------------------------------------


FOREST = (("legacy matrix", "legacy"), ("expression array", "arrays"), ("guides", "guides"),
          ("chromatin", "chromatin"), ("protein network", "network"), ("proteomes", "proteomes"),
          ("proteomic platform", "pqtl"))
"""The tables of the forest: words, and the task of the stated paired key `crossmodal.paired.<task>.coalesced.right`."""
BEHIND = (("mouse array", "after.crossmodal.behind.arrays.gpl1261"),
          ("mouse chromatin", "after.crossmodal.behind.chromatin.geneannomm10"),
          ("macaque network", "after.crossmodal.behind.network.v11_5_macaca_fascicularis"))
"""The three tables in which IDTrack is behind (rows of the table of analyses after the opening)."""
LEVEL = "after.crossmodal.verdict.level_or_ahead_of_judged"
"""The row of the table of analyses after the opening that counts, of the tables with a verdict, those within the
margin or ahead."""


def _forest(ax, rows, limits, margin, says):
    """A forest with a tinted margin, on an axis of points from `limits[0]` to `limits[1]`: one row per (label, est,
    low, high, text, rule_before, dated), the first at the top, its estimate IDTrack's circle (filled where the
    reading was dated) with its interval and its value at the right; the band from minus to plus `margin` on the
    grey ground (`says`: the words on it), and zero marked. An estimate off the axis is an arrow at the axis's end
    with its value in the column of values. Returns the rows' heights."""
    lo, hi = limits
    gap = 0.5
    total = len(rows) + sum(gap for r in rows if r[5])
    ax.set_xlim(lo, hi)
    ax.set_ylim(0, total)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    style.quiet(ax)
    D.tinted(ax, -margin, 0, 2 * margin, total, "grey", says, z=0)
    ax.plot([0, 0], [0, total], color=style.SECONDARY, linewidth=style.LINE, zorder=1)
    ys, y = [], total
    for label, est, low, high, text, rule, dated in rows:
        if rule:
            y -= gap
            ax.plot([lo, hi], [y + gap / 2] * 2, color=style.SECONDARY, linewidth=0.4, zorder=2)
        y -= 1.0
        yc = y + 0.5
        ys.append(yc)
        ax.annotate(label, (lo, yc), xytext=(-4, 0), textcoords="offset points", ha="right", va="center",
                    fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)
        if est is None:
            continue
        if est < lo:
            ax.annotate("", (lo, yc), (lo + 0.5, yc), arrowprops={"arrowstyle": "-|>", "color": style.INK, "lw": 0.7,
                                                                  "mutation_scale": 5, "shrinkA": 0, "shrinkB": 0},
                        annotation_clip=False)
            ax.annotate(text, (hi, yc), xytext=(17, 0), textcoords="offset points", ha="right", va="center",
                        fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)
            continue
        ax.plot([max(low, lo), min(high, hi)], [yc, yc], color=style.INK, linewidth=0.9, zorder=3,
                solid_capstyle="butt")
        for end in (low, high):  # the interval's ends, so that it shows beyond the mark
            if lo <= end <= hi:
                ax.plot([end, end], [yc - 0.22, yc + 0.22], color=style.INK, linewidth=0.7, zorder=3)
        D.mark(ax, est, yc, "idtrack", dated, 2.6)
        ax.annotate(text, (hi, yc), xytext=(17, 0), textcoords="offset points", ha="right", va="center",
                    fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)
    return ys


def forest(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """IDTrack less the sources tried in turn, in points of rows read right, per table, each with its interval (its
    ends ticked, so that it shows beyond the mark); the scorecard's margin tinted; beneath the seven stated tables,
    three further tables (†), the farthest behind among them. The title states what the stated tables show, and
    stands only where all of them lie within the margin; the grey line counts, of the tables of every task with a
    verdict, those within the margin or ahead (`LEVEL`, †, drawn whole in Extended Data Fig. 6a), where the farthest
    table behind is among those drawn; else a title without a claim."""
    keys = [f"crossmodal.paired.{task}.coalesced.right" for _, task in FOREST]
    central = [_central(src, k) for k in keys]
    margin = src.raw("scorecard.margin_points")
    # every table behind (its interval wholly below zero), of every task: the farthest is named
    behind = {name: row for name, row in ((n, src.after(n)) for n in src.after_rows
                                          if n.startswith("after.crossmodal.behind.")) if row.value is not None}
    worst = min(behind, key=lambda name: behind[name].value) if behind else None
    level = src.after(LEVEL)
    counted = {7: "seven", 6: "six", 5: "five", 4: "four", 3: "three"}
    note = None
    if margin == 2 and all(c is not None and abs(c) <= margin for c in central) and len(FOREST) in counted:
        title = f"IDTrack is within the margin\non all {counted[len(FOREST)]} kinds of table"
        if level.k is not None and worst is not None and worst in {name for _, name in BEHIND}:
            note = src.words(f"{{aftk:{LEVEL}}}† of the {{aftn:{LEVEL}}} tables with a verdict within the margin or "
                             "ahead (Extended Data Fig. 6a)", bare="")
    else:
        title = "against an expert’s sources tried in turn, table by table"
    y = D.heading(fig, "d", title if "\n" in title else D.wrap(fig, title, right - left - 0.17, "title", True,
                                                                vector=True), left, top,
                  D.wrap(fig, note, right - left - 0.17, "small") if note else None)
    rows = []
    for (words, _), key in zip(FOREST, keys):
        held = _held(src, key)
        est, low, high = (100 * v for v in held) if held else (None, None, None)
        rows.append((words, est, low, high, src.words(f"{{valc:{key}}}"), False, _dated(key.split(".")[2])))
    for k, (words, name) in enumerate(BEHIND):
        row = src.after(name)
        rows.append((words, row.value, row.low, row.high, src.words(f"{{aft:{name}}}†"), k == 0,
                     _dated(name.split(".")[3])))
    ax = place(fig, left + 0.84, bottom + 0.25, right - left - 0.84 - 0.3, y - 0.15 - bottom - 0.25)
    _forest(ax, rows, (-2.5, 2.5), margin or 2, "the margin of the scorecard")
    ax.set_xticks([-2, 0, 2])
    ax.set_xticklabels(["−2", "0", "2"])
    ax.set_xlabel("points, IDTrack minus the sources in turn", labelpad=1.5)
    ax.annotate(src.words("margin ±{scorecard.margin_points}"), (0, ax.get_ylim()[1]), xytext=(0, 1.5),
                textcoords="offset points", ha="center", va="bottom", fontsize=style.SIZE["small"],
                color=style.SECONDARY, annotation_clip=False)


# ---- e: against a source's own mapping ---------------------------------------------------------------------------


def array(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """On the most used expression array, IDTrack less Ensembl's own mapping of its probe sets, in points: right
    (IDTrack's circle) and on another gene (an orange square), each with its interval, as panel d draws a
    difference; under them the probe sets each route
    reads right. The title states both: the gain in probe sets right and the cost in probe sets on another gene."""
    key_right = "crossmodal.paired.arrays.ensembl_probeset.right"
    key_another = "crossmodal.paired.arrays.ensembl_probeset.another"
    gain = _central(src, key_right)
    if gain is not None and gain > 0:
        title = src.words(f"against Ensembl’s mapping, {{valc:{key_right}}} points more right and "
                          f"{{valc:{key_another}}} more on another gene")
    else:
        title = "against Ensembl’s own mapping of the array’s probe sets"
    y = D.heading(fig, "e", D.wrap(fig, title, right - left - 0.17, "title", True, vector=True), left, top,
                  D.wrap(fig, src.words("the most used expression array, in {crossmodal.array_samples} public "
                                        "samples"), right - left - 0.17, "small", vector=True))
    pair_h = 0.28
    pair_top = y - 0.1
    ax = place(fig, left + 0.58, pair_top - pair_h, right - left - 0.58 - 0.36, pair_h)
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
        # a difference, drawn as panel d draws one: its interval with ticked ends, IDTrack's circle at its estimate,
        # and the answers on another gene in orange, a square as in panels a to c
        ax.plot([0, 3], [yc] * 2, color=style.HAIRLINE, linewidth=0.6, zorder=1)
        ax.plot([low, high], [yc] * 2, color=colour, linewidth=0.9, zorder=3, solid_capstyle="butt")
        for end in (low, high):
            ax.plot([end, end], [yc - 0.2, yc + 0.2], color=colour, linewidth=0.7, zorder=3)
        if k == 0:
            D.mark(ax, est, yc, "idtrack", DATED, 3.3)
        else:
            ax.add_patch(Rectangle((-1.6, -1.6), 3.2, 3.2, transform=D._points(ax, est, yc), facecolor=style.HARM,
                                   edgecolor="none", zorder=5, clip_on=False))
        ax.annotate(src.words(f"{{valc:{key}}}"), (3, yc), xytext=(3, 0), textcoords="offset points", ha="left",
                    va="center", fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)
    # the probe sets each route reads right, as counts
    raw = lambda k: src.raw(f"crossmodal.{k}")  # noqa: E731
    box_top = pair_top - pair_h - 0.27
    ax2 = blank(fig, left, bottom, right - left, box_top - bottom, xlim=(0, right - left),
                ylim=(0, box_top - bottom))
    h = box_top - bottom
    _t(ax2, 0.16, h - 0.04, src.words("probe sets read right, of {crossmodal.array_probe_sets}"))
    for k, (words, kind, key) in enumerate((("the labels’ names", "usual", "array_symbol_right"),
                                            ("the sources in turn", "careful", "array_turn_right"),
                                            ("IDTrack", "idtrack", "array_idtrack_right"))):
        yy = h - 0.15 - k * 0.1
        strong = "bold" if kind == "idtrack" else "normal"
        D.mark(ax2, 0.22, yy, kind, {"usual": False, "careful": True, "idtrack": DATED}[kind], 3.3)
        _t(ax2, 0.3, yy, words, fontweight=strong)
        _t(ax2, 1.32, yy, D.count(raw(key)), "tick", ha="right", fontweight=strong)


# ---- f: what only the graph reads --------------------------------------------------------------------------------


GRAPH_ONLY = (("guides", "guides"), ("arrays", "arrays"), ("network", "network"), ("chromatin", "chromatin"),
              ("mutations", "mutations"), ("legacy matrix", "legacy"), ("proteomes", "proteomes"))
"""The tables of the middle of panel f: words, and the task of `crossmodal.graph_only_<task>_right_share`."""


def _points_right(ax, rows, x_value, x_n):
    """Shares with their intervals, one per row from the top, on an axis from 0 to 1 (IDTrack's circle, filled where
    the reading was dated, and its interval on a pale track; the label at the left, the share and the judged units
    at the right, all in small type)."""
    n = len(rows)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, n)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    ax.set_xticks([0, 0.5, 1])
    ax.set_xticklabels(["0%", "50%", "100%"])
    style.quiet(ax)
    for k, (label, est, low, high, text, judged, dated) in enumerate(rows):
        yc = n - k - 0.5
        ax.plot([0, 1], [yc, yc], color=style.LANE, linewidth=2.4, solid_capstyle="butt", zorder=1)
        ax.plot([low, high], [yc, yc], color=style.INK, linewidth=0.7, zorder=3, solid_capstyle="butt")
        D.mark(ax, est, yc, "idtrack", dated, 3.0)
        for x, words, ha in ((-4, label, "right"), (x_value, text, "right"), (x_n, judged, "right")):
            ax.annotate(words, (0 if x < 0 else 1, yc), xytext=(x, 0), textcoords="offset points", ha=ha,
                        va="center", fontsize=style.SIZE["small"], color=style.INK if x != x_n else style.SECONDARY,
                        annotation_clip=False)


def graph_only(fig, src: Sources, top: float, bottom: float) -> None:
    """The rows only IDTrack answers, where no source tried in turn names a gene: their share of the legacy matrix's
    rows, on an axis from zero to 5 % (a blue bar); how often such answers are right, by table; and, as things, the
    probe sets of discontinued NCBI gene ids, with what IDTrack answers, what the probes judge, and what is right or
    on another gene (counts after the opening, †). The title's words "under one in a hundred" stand only where
    the upper end of the share's interval is under 1 %."""
    share = _held(src, "crossmodal.graph_only_rows_share")
    if share is not None and share[2] < 0.01:
        title = "rows only IDTrack answers, no source in turn naming a gene: under one in a hundred, each marked"
    else:
        title = "rows only IDTrack answers, no source in turn naming a gene: few, each marked"
    y = D.heading(fig, "f", D.wrap(fig, title, RIGHT - LEFT - 0.17, "title", True, vector=True), LEFT, top)
    plot_top = y - 0.05
    # left: the share of the legacy matrix's rows only IDTrack answers, one bar
    D.note(fig, "rows of the legacy matrix\nthat only IDTrack answers", LEFT + 0.16, plot_top, "small",
           color=style.INK)
    ax = place(fig, LEFT + 0.2, plot_top - 0.52, 0.7, 0.12)
    ax.set_xlim(0, 0.05)
    ax.set_ylim(0, 1)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    ax.set_xticks([0, 0.05])
    ax.set_xticklabels(["0%", "5%"])
    style.quiet(ax)
    if share is not None:
        est, low, high = share
        ax.add_patch(Rectangle((0, 0.15), 0.05, 0.7, facecolor=style.LANE, edgecolor="none", zorder=1))
        ax.add_patch(Rectangle((0, 0.15), est, 0.7, facecolor=style.HISTORY, edgecolor="none", zorder=2))
        ax.plot([low, high], [0.5, 0.5], color=style.PAPER, linewidth=1.8, zorder=3, solid_capstyle="butt")
        ax.plot([low, high], [0.5, 0.5], color=style.INK, linewidth=style.LINE, zorder=4)
        for end in (low, high):
            ax.plot([end, end], [0.3, 0.7], color=style.INK, linewidth=style.LINE, zorder=4)
        ax.annotate(src.words("{valc:crossmodal.graph_only_rows_share}%"), (est, 0.5), xytext=(10, 0),
                    textcoords="offset points", ha="left", va="center", fontsize=style.SIZE["tick"],
                    fontweight="bold", color=style.INK, zorder=5)
    D.note(fig, src.words("95% CI {vallow:crossmodal.graph_only_rows_share}–"
                          "{valhigh:crossmodal.graph_only_rows_share}%"), LEFT + 0.16, plot_top - 0.27, "small")
    # middle: such answers right, by table
    rows = []
    for words, task in GRAPH_ONLY:
        key = f"crossmodal.graph_only_{task}_right_share"
        held = _held(src, key)
        if held is not None:
            rows.append((words, *held, src.words(f"{{valc:{key}}}%"), src.words(f"{{valn:{key}}}"), _dated(task)))
    mid_left, mid_right = 1.66, 2.62
    ax = place(fig, mid_left, bottom + 0.24, mid_right - mid_left, plot_top - bottom - 0.24 - 0.09)
    _points_right(ax, rows, 24, 48)
    ax.annotate("right", (1, len(rows)), xytext=(24, 2), textcoords="offset points", ha="right", va="bottom",
                fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
    ax.annotate("judged", (1, len(rows)), xytext=(48, 2), textcoords="offset points", ha="right", va="bottom",
                fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
    ax.set_xlabel("such answers that are right, by table", labelpad=1.5)
    # right: the probe sets whose NCBI gene id is discontinued, as things
    rx = 3.38
    h = plot_top - bottom
    ax = blank(fig, rx, bottom, RIGHT - rx, h, xlim=(0, RIGHT - rx), ylim=(0, h))
    _t(ax, 0.0, h - 0.04, src.words("{crossmodal.withdrawn_probe_sets} probe sets of discontinued NCBI gene ids"),
       fontweight="bold", va="center_baseline")
    _t(ax, 0.0, h - 0.13, src.words("IDTrack answers {aftk:after.crossmodal.withdrawn.idtrack.answered}†; the probes "
                                    "decide {aftk:after.crossmodal.withdrawn.idtrack.judged}† of them"),
       va="center_baseline")
    total, right = src.raw("crossmodal.withdrawn_probe_sets"), src.raw("crossmodal.withdrawn_right")
    answered = src.after("after.crossmodal.withdrawn.idtrack.answered").value
    judged = src.after("after.crossmodal.withdrawn.idtrack.judged").value
    another = src.after("after.crossmodal.withdrawn.idtrack.another").value
    if None in (total, right, answered, judged, another):
        return
    groups = [(int(right), "record", ""), (int(another), "another", ""),
              (int(judged) - int(right) - int(another), "light", ""), (int(answered) - int(judged), "grey", ""),
              (int(total) - int(answered), "light", "")]
    columns, pitch = 52, 0.0305
    chart_top = h - 0.2
    D.units(ax, 0.0, chart_top, [g for g in groups if g[0] > 0], columns=columns, pitch=pitch, size=0.023, key=None)
    ky = chart_top - -(-int(total) // columns) * pitch - 0.06
    keys = (("record", "{crossmodal.withdrawn_right}", "right"),
            ("another", "{aftk:after.crossmodal.withdrawn.idtrack.another}†", "on another gene"),
            ("grey", "", "answered, not judged"), ("light", "", "not answered"))
    for k, (how, value, words) in enumerate(keys):
        kx, yy = ((0.0, ky), (0.45, ky), (0.0, ky - 0.085), (0.85, ky - 0.085))[k]
        D.units(ax, kx, yy + 0.02, [(1, how, "")], columns=1, pitch=0.04, size=0.04, key=None)
        at = kx + 0.06
        if value:
            label = _t(ax, at, yy, src.words(value), fontweight="bold")
            at += D.text_width(label) + 0.025
        _t(ax, at, yy, words)


# ---- the sheet -------------------------------------------------------------------------------------------------


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    opening(fig, src, top=HEIGHT - 0.03, bottom=4.94)
    six_tables(fig, src, top=4.86, bottom=3.03)
    tumors(fig, src, top=2.95, bottom=1.25, left=LEFT, right=1.665)
    forest(fig, src, top=2.95, bottom=1.25, left=1.705, right=3.385)
    array(fig, src, top=2.95, bottom=1.25, left=3.425, right=RIGHT)
    graph_only(fig, src, top=1.17, bottom=EDGE)
    return fig
