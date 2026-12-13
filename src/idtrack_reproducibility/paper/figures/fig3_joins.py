"""Figure 3 of the paper: which join is safe, and what a join by name costs.

- a, the opener: the same reads of one library counted at two releases, and two of its genes as loci, each with
  what a join by gene id, by symbol, IDTrack and the overlap of gene models make of its molecules (`opening`; the
  stored cases of `paper.cases`, `cases_fig2.json`);
- b, two lists some years apart: the share of protein-coding genes a join keeps, by the years between the lists,
  and across the change of assembly, with the genes a join by symbol puts in a wrong row (`apart`);
- c, the same reads counted again: each route's molecules not on the right gene, in one library and over every
  human library (`counted`);
- d, in the reader's units: the cluster markers and detected genes a join by symbol loses (`units`);
- e, the usual repair: approved symbols a symbol updater turns into other genes' (`repair`);
- f, a count table deposited with symbols alone gets its gene ids back (`table_back`);
- g, one deposit joined to a portal's genes (`one_table`);
- across the foot, the key of the routes' marks (`marks_key`).

Sources: the experiments `record` (joins of every pair of human releases), `recount` (truth: by recounting),
`knowledge` (truth: by the committee's record) and `uc_lists` (truth: the row's own gene id), docs/experiments.
"""
from __future__ import annotations

from pathlib import Path

from matplotlib.patches import BoxStyle, FancyArrowPatch, FancyBboxPatch, Rectangle

from idtrack_reproducibility.paper import cases as C
from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures import panels
from idtrack_reproducibility.paper.figures.panels import Sources
from idtrack_reproducibility.target import TARGET

__all__ = ["HEADLINE", "HEIGHT", "apart", "counted", "draw", "marks_key", "one_table", "opening", "repair",
           "table_back", "units"]

HEIGHT = 6.25
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
HEADLINE = ("Two lists that share gene ids and an assembly join safely by gene id; a join by symbol loses genes, and "
            "IDTrack reads the symbols back.")
LEFT = style.MARGIN

SAFETY = "results/experiments/record/homo_sapiens/facts_{label}_joins_safety.tsv"
SAFETY_HELD = "results/experiments/sealed/record/homo_sapiens/facts_{label}_joins_safety_sealed.tsv"
JOINS = "results/experiments/record/homo_sapiens/facts_{label}_joins_table.tsv"
SCORES = f"results/experiments/recount/truth/pbmc_1k_v3/exon50/93_{TARGET}/scores_{{label}}.tsv"
INTERVALS = "results/experiments/recount/tables/{label}/intervals.tsv"
INTERVALS_HELD = "results/experiments/sealed/recount/tables/{label}/intervals_sealed.tsv"
RATES = "results/experiments/knowledge/scores/{label}/rates.tsv"
CHANGED = "results/experiments/knowledge/scores/{label}/tables/census_changed_by_updaters.tsv"
POOLED = "results/experiments/sealed/uc_lists/derived/scores/{label}/pooled_sealed.tsv"
PORTAL = "results/experiments/uc_lists/derived/endtoend/{label}/GSE163837/"


def _idtrack() -> str:
    """The route of the version of IDTrack the paper states, as the recount's tables name it."""
    return f"idtrack_{sources.LABEL}"


def _one(src: Sources, path: str, **where) -> dict[str, str]:
    """The one row of a stored table that holds `where`."""
    found = src.table(path, **where)
    if len(found) != 1:
        raise ValueError(f"{path}: {len(found)} rows hold {where}")
    return found[0]


# ---- a: the opener --------------------------------------------------------------------------------------------

WHAT = {"renamed": ("renamed, the same id", "external"), "new_id": ("a new id, the same name", "history")}
"""What happened to a gene between the two releases, as its card says it: its words and the meaning of the hue of
its ground (a symbol is a name; a new id is a step of Ensembl's record)."""
ROUTES = (("exact_id", "by gene id", "other", False), ("exact_symbol", "by symbol", "usual", False),
          ("idtrack", "IDTrack", "idtrack", True), ("overlap", "by gene models", "careful", True))
"""The joins whose verdict stands under each locus: the stored case's route, its words, its kind, its reading."""
PER = 100
"""The molecules one bead of a pile stands for."""


def _locus(ax, case: dict, x0: float, x1: float, top: float, rows: tuple[float, float], verdict_ys) -> None:
    """One gene at the two releases between x0 and x1, on a card in the tint of what happened to it: its model at
    the older release (grey) with the library's molecules piled over it, the model at the newer release (ink) of
    the gene that takes those molecules, what changed in bold, and under them each join's verdict."""
    words, meaning = WHAT[case["kind"]]
    bottom = verdict_ys[-1] - 0.07
    D.tinted(ax, x0, bottom, x1 - x0, top - bottom, meaning, words, rounding=0.04, z=0)
    ax.text(x0 + 0.07, top - 0.035, words, fontsize=style.SIZE["label"], fontweight="bold", ha="left", va="top",
            color=style.INK)
    takes = {g["gene"]: g["molecules"] for g in case["goes_to"]}
    later = [m for m in case["b"] if takes.get(m["gene"], 0)]
    if len(later) != 1:
        raise ValueError("the opener draws a gene whose molecules go to one gene at the newer release")
    a, b = case["a"], later[0]
    span = (min(a["start"], b["start"]), max(a["end"], b["end"]))
    pad = 0.03 * (span[1] - span[0])
    span = (span[0] - pad, span[1] + pad)
    left, right = x0 + 0.09, x1 - 0.09

    def one(model: dict, y: float, n: int, color: str, name_bold: bool, id_bold: bool) -> None:
        ends = D.gene_model(ax, left, right, y, model["start"], model["end"], model["exons"], model["strand"], span,
                            color=color, height=4.6)
        ax.text(left, y + 0.055, model["name"], fontsize=style.SIZE["tick"],
                fontweight="bold" if name_bold else "normal", ha="left", va="bottom", color=style.INK)
        ax.text(right, y + 0.055, model["gene"], fontsize=style.SIZE["small"], ha="right", va="bottom",
                color=style.INK if id_bold else style.SECONDARY, fontweight="bold" if id_bold else "normal")
        centre = min(max((ends[0] + ends[1]) / 2, left + 0.5), right - 0.5)
        D.molecules(ax, centre, y + 0.2, n, PER, columns=14)

    renamed, new_id = b["name"] != a["name"], b["gene"] != a["gene"]
    one(a, rows[0], case["molecules"], style.MUTED, renamed, new_id)
    one(b, rows[1], takes[b["gene"]], style.INK, renamed, new_id)
    moved = sum(k for g, k in case["transcripts_held"].items() if g != case["gene"])
    ax.text(left, verdict_ys[0] + 0.1,
            "its transcripts stay under its id" if not moved else "its transcripts are under the new id",
            fontsize=style.SIZE["small"], ha="left", va="center", color=style.SECONDARY)
    for (route, _, _, _), y in zip(ROUTES, verdict_ys):
        v = case["routes"][route]
        x = x0 + 0.13
        if v["verdict"] == "right":
            D.verdict(ax, "right", x, y, size=5.0)
            text = "on the right gene"
        elif v["another_gene"]:
            D.verdict(ax, "another", x, y, size=5.0)
            text = "on another gene"
        else:
            D.verdict(ax, "lost", x, y, size=5.4)
            text = "lost"
        ax.text(x + 0.08, y, text, fontsize=style.SIZE["tick"], ha="left", va="center_baseline", color=style.INK,
                fontweight="bold" if v["verdict"] != "right" else "normal")


def opening(fig, src: Sources, top: float, bottom: float) -> None:
    """The opener: the same reads of one library counted against two releases of the annotation, and two of its
    genes drawn at both releases with their molecules (one renamed, one given a new id), with what each join makes
    of those molecules (`paper.cases`, read from the experiment `recount`)."""
    cases = C.load("fig2")
    y = D.heading(fig, "a", "the same reads counted at a new release: a renamed gene is lost by symbol, a new id by "
                  "gene id", LEFT, top, f"boxes, a gene’s exons merged over its transcripts; a bead, {PER} molecules")
    height = y - 0.02 - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, height, xlim=(0, style.WIDTH), ylim=(0, height))
    if cases is None:
        D.awaiting(ax, "the cases of the illustrations (idtrack-repro paper cases)", frame=False)
        return
    loci = cases["loci"]
    shown = [c for c in loci["cases"] if c["kind"] in WHAT]
    a, b = loci["a"], loci["b"]
    years, _, _ = D.release_context("homo_sapiens", [a, b])
    top_y = height - 0.005
    rows = (top_y - 0.45, top_y - 0.8)
    verdict_ys = [top_y - 1.02 - k * 0.088 for k in range(len(ROUTES))]
    margin, gap = 1.24, 0.08
    width = (style.WIDTH - margin - 0.03 - gap * (len(shown) - 1)) / len(shown)
    # the left column: the same reads, counted at each release; the joins, named once for every card
    middle = (rows[0] + rows[1]) / 2 + 0.08
    panels.reads(ax, 0.27, middle)
    ax.text(0.27, middle - 0.08, "the same reads", fontsize=style.SIZE["small"], ha="center", va="top",
            color=style.SECONDARY)
    for release, y_row, label_y in ((a, rows[0], rows[0] + 0.13), (b, rows[1], rows[1] + 0.13)):
        ax.annotate("", (0.6, label_y - 0.02), (0.5, middle + (0.04 if y_row == rows[0] else -0.04)),
                    arrowprops={"arrowstyle": "-|>", "color": style.SECONDARY, "lw": style.LINE,
                                "mutation_scale": 4.5, "shrinkA": 0, "shrinkB": 0})
        ax.text(margin - 0.08, label_y, f"release {release}", fontsize=style.SIZE["tick"], ha="right",
                va="center", color=style.INK, fontweight="bold")
        ax.text(margin - 0.08, label_y - 0.095, f"{years[release]}" + (", current" if release == b else ""),
                fontsize=style.SIZE["small"], ha="right", va="center", color=style.SECONDARY)
    ax.text(margin - 0.08, verdict_ys[0] + 0.1, "its molecules, joined", fontsize=style.SIZE["small"],
            ha="right", va="center", color=style.SECONDARY)
    for (_, words, kind, dated), y_v in zip(ROUTES, verdict_ys):
        ax.text(margin - 0.17, y_v, words, fontsize=style.SIZE["tick"], ha="right", va="center_baseline",
                color=style.INK, fontweight="bold" if kind == "idtrack" else "normal")
        D.mark(ax, margin - 0.1, y_v, kind, dated, 3.0)
    for k, case in enumerate(shown):
        x0 = margin + k * (width + gap)
        _locus(ax, case, x0, x0 + width, top_y, rows, verdict_ys)


# ---- b: two lists some years apart ------------------------------------------------------------------------------

SERIES = (("symbol", "usual", False, "by symbol"), ("id", "other", False, "by gene id"),
          ("idtrack", "idtrack", True, "IDTrack"))
"""The joins of panel b: the route as the record's tables name it, its kind, its fill and its words: the join by
symbol the usual route's open diamond, the join by gene id the open triangle of a join by gene id, IDTrack, given
the release of each list, a filled circle."""
KEPT = (0.78, 1.0)
"""The ends of panel b's axis of the genes kept: it starts above zero, and says so with a break."""


def apart(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The share of protein-coding genes a join keeps, by the years between two lists and across the change of
    assembly, on an axis of the genes kept that starts above zero (broken); under it, on a scale of its own, the
    genes a join by symbol puts in a wrong row."""
    y = D.heading(fig, "b", src.words(
        "five years apart, a join by\ngene id keeps {joins.id_kept_share} of\nprotein-coding genes and a\njoin "
        "by symbol {joins.symbol_kept_share}",
        bare="five years apart, a join by gene\nid keeps more protein-coding\ngenes than a join by symbol"),
        left, top, src.words("{record.symbols_passed} symbols have passed from one\ngene to another since 2007",
                             bare="symbols pass from one gene to another"))
    x_in, w_in = left + 0.36, 0.55
    x_ac = x_in + w_in + 0.08
    strip_h, gap = 0.22, 0.07
    plot_bottom, plot_top = bottom + 0.3, y - 0.1
    main_bottom = plot_bottom + strip_h + gap
    ax = place(fig, x_in, main_bottom, w_in, plot_top - main_bottom)
    across = place(fig, x_ac, main_bottom, right - x_ac, plot_top - main_bottom)
    wrong_ax = place(fig, x_in, plot_bottom, w_in, strip_h)
    wrong_across = place(fig, x_ac, plot_bottom, right - x_ac, strip_h)
    for a in (ax, across):
        a.set_ylim(*KEPT)
        style.quiet(a)
    for a in (wrong_ax, wrong_across):
        a.set_ylim(0, 0.02)
        style.quiet(a)
    ax.set_yticks([0.8, 0.9, 1.0])
    ax.set_yticklabels([D.percent(t) for t in (0.8, 0.9, 1.0)])
    ax.set_ylabel("genes kept", labelpad=1.5)
    D.break_mark(ax, 3.4, KEPT[0] + 0.004)
    for a in (ax, wrong_ax):
        a.set_xlim(3.4, 11.6)
        a.set_xticks([5, 10])
    ax.tick_params(axis="x", labelbottom=False)
    wrong_ax.set_xlabel("years apart", labelpad=1.5)
    wrong_ax.set_yticks([0, 0.02])
    wrong_ax.set_yticklabels(["0", "2%"])
    wrong_ax.set_ylabel("in a wrong\nrow", labelpad=1.5, linespacing=1.0, color=style.HARM)
    try:
        rows = {}
        for route, _, _, _ in SERIES:
            found = src.table(SAFETY_HELD if route == "idtrack" else SAFETY, gene_set="protein_coding", fold="both",
                              route=route)
            rows[route] = sorted(found, key=lambda r: int(r["years"]))
        table = {r["route"]: r for r in src.table(JOINS, basis="every_pair", list="all", assembly_change="1",
                                                    gene_set="protein_coding", fold="both")}
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    for route, kind, dated, _ in SERIES:
        D.series(ax, [int(r["years"]) for r in rows[route]], [float(r["kept_median"]) for r in rows[route]],
                 kind, dated, size=3.1)
    wrong = rows["symbol"]
    wrong_ax.plot([int(r["years"]) for r in wrong], [float(r["wrong_median"]) for r in wrong], color=style.HARM,
                  linewidth=0.9, zorder=4, solid_capstyle="round")
    # the key, where the series leave room: the lower left of the plot
    t = D._points(ax, 3.4, KEPT[0])
    for k, (_, kind, dated, words) in enumerate(reversed(SERIES)):
        yk = 4.0 + k * 7.0
        ax.plot([4.0], [yk], marker=style.MARKS[kind], markersize=3.1 if kind != "usual" else 3.4,
                linestyle="none", transform=t, clip_on=False, zorder=6,
                markerfacecolor=style.PAPER if dated is False else style.ROUTE_GREY[kind],
                markeredgecolor=style.ROUTE_GREY[kind], markeredgewidth=0.7 if dated is False else 0.0)
        ax.annotate(words, (3.4, KEPT[0]), xytext=(9.0, yk), textcoords="offset points", ha="left", va="center",
                    fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)
    # across the change of assembly: every pair of releases on the two assemblies
    for a, low, high in ((across, *KEPT), (wrong_across, 0, 0.02)):
        D.tinted(a, -0.5, low, 1.0, high - low, "assembly", "across the change of assembly", z=0)
        a.set_xlim(-0.5, 0.5)
        a.set_xticks([])
        a.spines["left"].set_visible(False)
        a.tick_params(axis="y", left=False, labelleft=False)
    wrong_across.set_xlabel("across the change\nof assembly", labelpad=1.5, linespacing=1.0)
    id_kept = float(table["id"]["kept_gene_record_share"])
    symbol_kept = (float(table["symbol"]["kept_gene_record_share"])
                   + float(table["symbol"]["kept_transcript_record_share"]))
    wrong_share = float(table["symbol"]["wrong_by_record_share"])
    x = -0.33
    D.mark(across, x, symbol_kept, "usual", False, 3.6)
    D.mark(across, x, id_kept, "other", False, 3.3)
    wrong_across.plot([x - 0.1, x + 0.1], [wrong_share] * 2, color=style.HARM, linewidth=0.9,
                      solid_capstyle="round", zorder=4)
    for a, value, words in ((across, symbol_kept, "{valc:joins.across_symbol_kept_share}%"),
                            (across, id_kept, "{valc:joins.across_id_kept_share}%"),
                            (wrong_across, wrong_share, "{joins.across_symbol_wrong_share}")):
        a.annotate(src.words(words, bare=""), (x, value), xytext=(5.0, 0), textcoords="offset points",
                   ha="left", va="center", fontsize=style.SIZE["small"], color=style.INK, linespacing=1.0,
                   annotation_clip=False)


# ---- c: the same reads, counted again ---------------------------------------------------------------------------

def _recount_row(src: Sources, path: str, library: str, a: str, route: str) -> dict[str, str]:
    return _one(src, path, library=library, rule="exon50", a=a, b=str(TARGET), fold="sealed", part="main",
                route=route)


def counted(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    y = D.heading(fig, "c", src.words(
        "by symbol {valc:recount.within_symbol}% of molecules\nreach the right gene, by IDTrack\n"
        "{valc:recount.within_idtrack}%",
        bare="by symbol fewer molecules reach the\nright gene than by IDTrack"), left, top)
    label_w, columns_w = 0.9, 0.78
    ax = place(fig, left + label_w, bottom + 0.3, right - left - label_w - columns_w, y - bottom - 0.52)
    pilot = (("exact_symbol", "by symbol", "usual", False, "recount.within_symbol", None),
             ("hgnchelper", "a symbol updater", "usual", False, None, None),
             ("exact_id", "by gene id", "other", False, "recount.within_exact_id", None),
             ("release_aware_tiers", "Ensembl’s record", "careful", True, "recount.within_record_tiers",
              "recount.within_record_another_gene"),
             (_idtrack(), "IDTrack", "idtrack", True, "recount.within_idtrack", "recount.within_another_gene"))
    pooled = (("93", "IDTrack", "idtrack", "recount.pooled.within_idtrack",
               "every human library, within one assembly"),
              ("93", "Ensembl’s record", "careful", "recount.pooled.within_record_tiers", None),
              ("75", "IDTrack", "idtrack", "recount.pooled.across_idtrack", "across the change of assembly"),
              ("75", "Ensembl’s record", "careful", "recount.pooled.across_record_tiers", None))

    def row_of(row, words, kind, dated, key, head, harm_key=None) -> D.Row:
        """A route's row: its bar the molecules not on the right gene, its printed value those on it (the stated
        key, or the table's share in the format of its neighbours), under the bar in orange those on another gene
        with their share printed beside."""
        right, another = float(row["right_share"]), float(row["another_gene_share"])
        return D.Row(words, kind, 1 - right, another, 1 - float(row["right_share_high"]),
                     1 - float(row["right_share_low"]), dated=dated,
                     text=src.words("{valc:" + key + "}%") if key else D.percent(right, 2),
                     harm_text=src.words("{valc:" + harm_key + "}%") if harm_key else D.percent(another, 2),
                     bold=kind == "idtrack", head=head)

    try:
        items = [row_of(_recount_row(src, INTERVALS_HELD if route == _idtrack() else INTERVALS, "pbmc_1k_v3", "93",
                                     route), words, kind, dated, key, "one library" if k == 0 else None, harm_key)
                 for k, (route, words, kind, dated, key, harm_key) in enumerate(pilot)]
        best = _recount_row(src, INTERVALS, "pbmc_1k_v3", "93", "oracle")
        for a, words, kind, key, head in pooled:
            route = _idtrack() if kind == "idtrack" else "release_aware_tiers"
            items.append(row_of(_recount_row(src, INTERVALS_HELD if kind == "idtrack" else INTERVALS,
                                             "all_homo_sapiens", a, route), words, kind, True, key, head))
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    ys = D.rows(ax, items, limits=(0, 0.03), ticks=(0, 0.01, 0.02, 0.03), decimals=0,
                label_width=label_w * 72 - 2,
                columns={"value": (27.0, "right\ngene"), "harm": (56.0, "another\ngene")})
    # the axis says what the bars draw, in the weight of the columns' heads that say what the numbers count
    ax.set_xlabel("not on the right gene", fontsize=style.SIZE["small"], color=style.SECONDARY, labelpad=1.5)
    # the most any relabeling places, over the rows of the one library, named at its head
    ceiling = 1 - float(best["right_share"])
    ax.plot([ceiling, ceiling], [ys[4] - 0.5, ys[0] + 0.5], color=style.SECONDARY, linewidth=style.LINE,
            zorder=5, dashes=(2.0, 1.6))
    ax.annotate(src.words("best relabeling {valc:recount.within_best}%", bare="best relabeling"),
                (ceiling, ys[0] + 0.62), xytext=(-1.0, 0), textcoords="offset points", ha="left", va="bottom",
                fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)


# ---- d: in the reader's units ---------------------------------------------------------------------------------

def _key(fig, ax, x: float, y: float, entries) -> None:
    """A key of unit marks in one line from (x, y) on a blank axis in inches: each (how, words) a unit and its
    words (`draw.units`' marks)."""
    for how, words in entries:
        D.units(ax, x, y + 0.02, [(1, how, "")], columns=1, pitch=0.04, size=0.036, key=None)
        t = ax.text(x + 0.07, y, words, fontsize=style.SIZE["small"], ha="left", va="center", color=style.INK)
        x += 0.07 + D.text_width(t) + 0.1


def _fills(fig, ax, x: float, y: float, lines) -> None:
    """The key of the fills of the figure's bars, compact, on a blank axis in inches from (x, y): per line, each
    (kind, words) a small swatch as `draw.rows` fills a bar ("record", "none", "harm") and its words. `draw.fills`
    draws the same key one item a line."""
    face = {"record": style.HISTORY, "none": style.MUTED, "harm": style.HARM}
    for k, items in enumerate(lines):
        xx, yy = x, y - k * style.LEAD["small"]
        for kind, words in items:
            tall = 0.022 if kind == "harm" else 0.05
            ax.add_patch(Rectangle((xx, yy - tall / 2), 0.1, tall, facecolor=face[kind], edgecolor="none", zorder=3))
            t = ax.text(xx + 0.13, yy, words, fontsize=style.SIZE["small"], ha="left", va="center",
                        color=style.SECONDARY)
            xx += 0.13 + D.text_width(t) + 0.08


def units(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """In the reader's units: the cluster markers of one library joined by symbol, one mark each (reached, lost, no
    single gene at the release of today), and the detected genes a join by symbol and a join by gene id lose, as
    counts with their marks."""
    y = D.heading(fig, "d", src.words(
        "a join by symbol loses\n{recount.symbol_lost_markers} of {recount.cluster_markers} cluster markers\nand "
        "{recount.symbol_lost_genes} of {recount.detected_genes} genes",
        bare="a join by symbol loses\ncluster markers and\ndetected genes"), left, top)
    w, h = right - left, y - bottom
    ax = blank(fig, left, bottom, w, h, xlim=(0, w), ylim=(0, h))
    try:
        markers = _one(src, SCORES, fold="both", part="markers", route="exact_symbol")
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    n, kept = int(markers["genes"]), int(markers["verdict_right"])
    lost, nowhere = int(markers["verdict_lost"]), int(markers["verdict_no_gene_at_b"])
    if kept + lost + nowhere != n:
        raise ValueError("the markers' verdicts do not add up to the markers")
    x0, yy = 0.16, h - 0.12
    ax.text(x0, yy, "cluster markers, by symbol", fontsize=style.SIZE["small"], ha="left", va="center",
            color=style.SECONDARY)
    _, foot = D.units(ax, x0, yy - 0.1, [(kept, "ink", ""), (lost, "open", ""), (nowhere, "light", "")],
                      columns=14, pitch=0.068, size=0.054, key=None)
    _key(fig, ax, x0, foot - 0.08, (("ink", "reached"),
                                    ("open", src.words("lost: {recount.symbol_lost_markers}", bare="lost"))))
    _key(fig, ax, x0, foot - 0.18, (("light", f"no single gene at {TARGET}"),))
    # the detected genes lost, as counts with their marks
    yy = foot - 0.45
    ax.text(x0, yy, src.words("detected genes lost, of {recount.detected_genes}", bare="detected genes lost"),
            fontsize=style.SIZE["small"], ha="left", va="center", color=style.SECONDARY)
    for k, (kind, words, key) in enumerate((("usual", "by symbol", "recount.symbol_lost_genes"),
                                            ("other", "by gene id", "recount.id_lost_genes"))):
        ry = yy - 0.16 - k * 0.17
        D.mark(ax, x0 + 0.04, ry, kind, False, 3.6)
        ax.text(x0 + 0.12, ry, words, fontsize=style.SIZE["label"], ha="left", va="center", color=style.INK)
        ax.text(w - 0.06, ry, src.words("{" + key + "}"), fontsize=style.SIZE["label"], ha="right", va="center",
                color=style.INK, fontweight="bold")


# ---- e: the usual repair --------------------------------------------------------------------------------------

def _gene_card(ax, x: float, y: float, width: float, symbol: str, band: str, meaning: str | None) -> None:
    """A gene as a small card: its symbol in bold and its chromosome band in grey, on the ground of what happened
    to it (another gene's: the tint of another gene) or on white."""
    if meaning:
        D.tinted(ax, x, y - 0.115, width, 0.23, meaning, "another gene", rounding=0.03, z=1)
    else:
        ax.add_patch(FancyBboxPatch((x, y - 0.115), width, 0.23, boxstyle=BoxStyle("Round", pad=0.0,
                                    rounding_size=0.03), facecolor=style.PAPER, edgecolor=style.MUTED,
                                    linewidth=style.LINE, zorder=1))
    ax.text(x + width / 2, y + 0.035, symbol, fontsize=style.SIZE["label"], fontweight="bold", ha="center",
            va="center", color=style.INK, zorder=3)
    ax.text(x + width / 2, y - 0.06, band, fontsize=style.SIZE["small"], ha="center", va="center",
            color=style.SECONDARY, zorder=3)


def _parse_gene(text: str) -> tuple[str, str]:
    """A gene as the knowledge experiment writes it, `SYMBOL (HGNC:n; band; chr...)`: its symbol and its band."""
    symbol, _, rest = text.partition(" (")
    parts = [p.strip() for p in rest.rstrip(")").split(";")]
    return symbol, (parts[1] if len(parts) > 1 else "")


def repair(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    y = D.heading(fig, "e", src.words(
        "a widely used symbol\nupdater turns {knowledge.updater_swapped} of {knowledge.approved_symbols}\n"
        "approved symbols into\nother genes’",
        bare="a widely used symbol updater\nturns approved symbols into\nother genes’"), left, top)
    w, h = right - left, y - bottom
    ax = blank(fig, left, bottom, w, h, xlim=(0, w), ylim=(0, h))
    try:
        case = _one(src, CHANGED, case="1", fold="open", updater="seurat_today")
        cell = _one(src, RATES, collection="cc_genes_updated_2019", route="exact", fold="both", stratum_kind="all",
                    stratum="all")
        another = _one(src, RATES, collection="cc_genes_updated_2019", route="exact", fold="both",
                       stratum_kind="cls", stratum="another_gene")
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    # the case: the approved symbol the updater replaces, and the other gene whose symbol it writes
    (was, was_band), (now, now_band) = _parse_gene(case["its_gene"]), _parse_gene(case["returned"])
    cy, cw, x0 = h - 0.2, 0.5, 0.16
    x1 = w - cw - 0.03
    _gene_card(ax, x0, cy, cw, was, was_band, None)
    _gene_card(ax, x1, cy, cw, now, now_band, "another")
    ax.add_patch(FancyArrowPatch((x0 + cw + 0.03, cy), (x1 - 0.03, cy), arrowstyle="-|>", mutation_scale=5,
                                 color=style.EVENT, linewidth=0.9, zorder=2, shrinkA=0, shrinkB=0))
    ax.text((x0 + cw + x1) / 2, cy + 0.03, "rewrites", fontsize=style.SIZE["small"], ha="center", va="bottom",
            color=style.INK)
    ax.text(x0, cy - 0.155, src.words(f"{{knowledge.case_gene_sets}} gene sets of one collection\nhold {was}, "
                                      "the symbol it replaces", bare=f"gene sets of one collection hold {was}"),
            fontsize=style.SIZE["small"], ha="left", va="top", color=style.SECONDARY, linespacing=1.1)
    # its rules and a second updater: approved symbols turned into another gene's
    label_w = 0.95
    rows_ax = place(fig, left + label_w, bottom + cy - 0.8, w - label_w - 0.3, 0.34)
    D.rows(rows_ax, [D.Row("its rule today", "usual", None, int(src.estimate("knowledge.updater_swapped")),
                           dated=False, harm_text=src.words("{knowledge.updater_swapped}")),
                     D.Row("its rule of 2019", "usual", None, int(src.estimate("knowledge.updater_swapped_2019")),
                           dated=False, harm_text=src.words("{knowledge.updater_swapped_2019}")),
                     D.Row("a second updater", "usual", None, int(src.estimate("knowledge.updater_second_swapped")),
                           dated=False, harm_text=src.words("{knowledge.updater_second_swapped}"))],
           limits=(0, 700), as_percent=False, axis=False, label_width=label_w * 72 - 2,
           columns={"harm": (19.0, "symbols")})
    # the cell-cycle list it ships
    sy = cy - 0.87
    ax.text(x0, sy, src.words("in the cell-cycle list it ships, {knowledge.cellcycle_swapped_word}\npositions "
                              "carry another gene’s symbol", bare="the cell-cycle list it ships"),
            fontsize=style.SIZE["small"], ha="left", va="top", color=style.INK, linespacing=1.1)
    n, k = int(cell["n"]), int(another["n"])
    D.units(ax, x0, sy - 0.2, [(k, "another", ""), (n - k, "light", "")], columns=33, pitch=0.04, size=0.031,
            key=None)


# ---- f: a count table gets its gene ids back ------------------------------------------------------------------

def table_back(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    y = D.heading(fig, "f", "IDTrack gives a count table deposited\nwith symbols alone its gene ids back",
                  left, top)
    label_w, columns_w = 0.88, 0.68
    plot_bottom = bottom + 0.42
    ax = place(fig, left + label_w, plot_bottom, right - left - label_w - columns_w, y - plot_bottom - 0.17)
    blocks = (("homo_sapiens", "human", ("uc_lists.unread_updater_share", "uc_lists.unread_release_file_share",
                                          "uc_lists.unread_idtrack_share"),
               (None, "uc_lists.release_file_another_human", "uc_lists.idtrack_another_human")),
              ("mus_musculus", "mouse", ("uc_lists.unread_updater_share_mouse",
                                         "uc_lists.unread_release_file_share_mouse",
                                         "uc_lists.unread_idtrack_share_mouse"),
               (None, "uc_lists.release_file_another_mouse", "uc_lists.idtrack_another_mouse")))
    routes = (("updater_target", "a symbol updater", "usual", False, None),
              ("table_right_tiers", "the release’s file", "careful", True, "record"),
              ("idtrack_selfdated", "IDTrack", "idtrack", True, "record"))
    items, harms = [], []
    try:
        for organism, words, keys, harm_keys in blocks:
            for k, ((route, label, kind, dated, rests), key, harm_key) in enumerate(zip(routes, keys, harm_keys)):
                row = _one(src, POOLED, input="deposit_order", organism=organism, fold="sealed", route=route)
                wrong = sum(int(r["wrong"]) for r in src.table(POOLED, input=("deposit_order", "deposit_set"),
                                                                organism=organism, fold="sealed", route=route))
                harms.append((wrong, src.words("{" + harm_key + "}") if harm_key else D.count(wrong)))
                head = src.words(f"{words}: of {{valn:{keys[2]}}} rows exact matching misses", bare=words) if k == 0 else None
                items.append(D.Row(label, kind, float(row["at_issue_share"]), None, float(row["at_issue_lo"]),
                                   float(row["at_issue_hi"]), dated=dated, text=src.words("{valk:" + key + "}"),
                                   bold=kind == "idtrack", rests=rests, head=head))
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    ys = D.rows(ax, items, limits=(0, 1), ticks=(0, 1), xlabel="",
                label_width=label_w * 72 - 2, columns={"value": (25.0, "read\nright")})
    # rows on another gene: a small orange bar on a scale of its own, the count where it is stated
    most = max(w for w, _ in harms) or 1
    ax.annotate("another\ngene", (1, len(items) + 0.72 * 2), xytext=(31.0, 2.5), textcoords="offset points",
                ha="left", va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY,
                annotation_clip=False, linespacing=1.0)
    for yc, (wrong, text) in zip(ys, harms):
        length = 11.0 * wrong / most
        if wrong:
            ax.add_patch(Rectangle((31.0, -1.4), length, 2.8, transform=D._points(ax, 1, yc), facecolor=style.HARM,
                                   edgecolor="none", zorder=3, clip_on=False))
        if text is not None:
            ax.annotate(text, (1, yc), xytext=(31.0 + (length + 1.5 if wrong else 0.0), 0),
                        textcoords="offset points", ha="left", va="center", fontsize=style.SIZE["tick"],
                        color=style.INK, annotation_clip=False)
    key = blank(fig, left, bottom + 0.1, right - left, 0.1, xlim=(0, right - left), ylim=(0, 0.1))
    _fills(fig, key, 0.16, 0.05, ((("record", "a bar in blue rests on Ensembl’s record"),),))


# ---- g: one deposit joined to a portal's genes -----------------------------------------------------------------

def one_table(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    y = D.heading(fig, "g", src.words(
        "every one of {uc_lists.portal_markers} cell-type\nmarkers of one deposit\nreaches its gene",
        bare="every cell-type marker of\none deposit reaches its gene"), left, top,
        "a row per cell type")
    w, h = right - left, y - bottom
    ax = blank(fig, left, bottom, w, h, xlim=(0, w), ylim=(0, h))
    try:
        markers = src.table(PORTAL + "markers.tsv", fold="open")
        name = _one(src, PORTAL + "summary.tsv", fold="open", route="exact_pin")
        call = _one(src, PORTAL + "summary.tsv", fold="open", route="idtrack_undated")
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    # the markers: one row per cell type, in the deposit's order, its markers by rank
    kinds = list(dict.fromkeys(r["label"] for r in markers))
    per = max(int(r["rank"]) for r in markers)
    pitch, size = 0.037, 0.028
    x0, y0 = 0.16, h - 0.02

    def unit(px: float, py: float, alone: bool) -> None:
        """A marker: in ink where IDTrack alone reaches it, in grey where the name reaches it too (an open mark is a
        loss in every panel, so a gain is never drawn open)."""
        ax.add_patch(Rectangle((px - size / 2, py - size / 2), size, size, zorder=3,
                               facecolor=style.INK if alone else style.MUTED, edgecolor="none"))

    for r in markers:
        if r["idtrack_undated"] != "right":
            raise ValueError("a marker IDTrack does not read: the panel's title no longer holds")
        row, col = kinds.index(r["label"]), int(r["rank"]) - 1
        unit(x0 + (col + 0.5) * pitch, y0 - (row + 0.5) * pitch, r["exact_pin"] != "right")
    foot = y0 - len(kinds) * pitch
    kx = x0 + per * pitch + 0.08
    for k, (lost, words) in enumerate(((False, src.words("reached by\nname ({uc_lists.portal_name_markers})\nand IDTrack",
                                                         bare="reached by\nname and\nIDTrack")),
                                       (True, "by IDTrack\nalone"))):
        ky = y0 - 0.04 - k * 0.34
        unit(kx, ky, lost)
        ax.text(kx + 0.045, ky + 0.03, words, fontsize=style.SIZE["small"], ha="left", va="top", color=style.INK,
                linespacing=1.05)
    # the molecules: not on the right gene, by name and by IDTrack, on a logarithmic axis
    total = float(name["molecules"])
    off = {"name": 1 - float(name["molecules_right"]) / total, "call": 1 - float(call["molecules_right"]) / total}
    lax = place(fig, left + 0.2, bottom + 0.3, w - 0.36, 0.12)
    lax.set_xscale("log")
    lax.set_xlim(0.001, 0.1)
    lax.set_ylim(0, 1)
    lax.set_xticks([0.001, 0.01, 0.1])
    lax.set_xticklabels([D.percent(t, 1) if t < 0.01 else D.percent(t) for t in (0.001, 0.01, 0.1)])
    lax.minorticks_off()
    lax.spines["left"].set_visible(False)
    lax.tick_params(axis="y", left=False, labelleft=False)
    style.quiet(lax)
    lax.set_xlabel("molecules not on the right gene", labelpad=1.5)
    lax.plot([off["call"], off["name"]], [0.35, 0.35], color=style.SECONDARY, linewidth=style.THREAD["focus"],
             zorder=2)
    for key, kind, words in (("name", "usual", "by name"), ("call", "idtrack", "IDTrack")):
        D.mark(lax, off[key], 0.35, kind, False, 4.0 if kind == "usual" else 3.8, z=6)
        lax.annotate(words, (off[key], 0.35), xytext=(0, 4.0), textcoords="offset points", ha="center",
                     va="bottom", fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False,
                     fontweight="bold" if kind == "idtrack" else "normal")
    ax.text(x0, foot - 0.05, src.words("of {uc_lists.portal_molecules} molecules on the\nright gene: by name "
                                "{uc_lists.portal_name_molecules_right},\nby IDTrack "
                                "{uc_lists.portal_idtrack_molecules_right}", bare="molecules on the right gene"),
            fontsize=style.SIZE["small"], ha="left", va="top", color=style.INK, linespacing=1.1)


def marks_key(fig, bottom: float) -> float:
    """The key of the routes' marks, in one line across the sheet with its foot at `bottom` (inches): the usual
    route's open diamond, the careful route's filled square, the open triangle of a join by gene id, and IDTrack's
    circle, filled where it was given the list's date or a release and open where it was given none. Returns the
    height of its top."""
    h = style.LEAD["note"] + 0.02
    ax = blank(fig, 0.0, bottom, style.WIDTH, h, xlim=(0, style.WIDTH), ylim=(0, h))
    x, y = LEFT + 0.16, h / 2
    for kind, dated, words in (("usual", False, "the usual route"), ("careful", True, "the careful route"),
                               ("other", False, "a join by gene id"),
                               ("idtrack", True, "IDTrack, given the list’s date or a release"),
                               ("idtrack", False, "IDTrack, given none")):
        D.mark(ax, x, y, kind, dated, 3.6)
        t = ax.text(x + 0.075, y, words, fontsize=style.SIZE["note"], ha="left", va="center", color=style.INK)
        x += 0.075 + D.text_width(t) + 0.17
    return bottom + h


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner); the key of the routes'
    marks across its foot."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    foot = marks_key(fig, bottom=0.0) + 0.04
    opening(fig, src, top=HEIGHT - 0.03, bottom=4.62)
    apart(fig, src, top=4.52, bottom=2.3, left=LEFT, right=1.62)
    counted(fig, src, top=4.52, bottom=2.3, left=1.68, right=3.86)
    units(fig, src, top=4.52, bottom=2.3, left=3.9, right=style.WIDTH - 0.02)
    repair(fig, src, top=2.24, bottom=foot, left=LEFT, right=1.56)
    table_back(fig, src, top=2.24, bottom=foot, left=1.6, right=3.6)
    one_table(fig, src, top=2.24, bottom=foot, left=3.64, right=style.WIDTH - 0.02)
    return fig
