"""Figure 3 of the paper: which join is safe, and what a join by name costs.

- a, the opener: the same reads of one library counted at two releases, and three of its genes as loci, each with
  what a join by gene id, by symbol and IDTrack make of its molecules: one renamed, one given a new id, one whose id
  is kept while its molecules moved (`opening`; the stored cases of `paper.cases`, `cases_fig2.json`);
- b, two lists some years apart: the share of protein-coding genes a join keeps, by the years between the lists
  (with the join by gene id within each assembly by distance) and across the change of assembly (with IDTrack on
  held-out lineages beside the join by gene id and Ensembl's gene history walked), and the genes a join by symbol
  puts in a wrong row (`apart`);
- c, the same reads counted again: each route's molecules not on the right gene, in one library and over every
  human library (`counted`);
- d, a second truth, expression measured twice: the genes each route does not join to their own row between two
  tables of the same samples counted at two releases (`twice`; the rows are drawn by
  `s6_expression.measured_twice`, which draws them for Supplementary Fig. 6 too);
- e, a symbol updater: approved symbols the updater a widely used toolkit ships turns into other genes', and the gene
  sets of a collection of 2017 that are not read back whole (`repair`; the sets are drawn by
  `s7_genesets.sets_read_back`, which draws every route of them for Supplementary Fig. 7);
- f, a list of names alone gets its gene ids back, dated by its own names and given no release: on the held-out
  human deposits, and on the census's shared references with their gene ids hidden (`table_back`);
- across the foot, the key of the routes' marks and of the orange of an answer on another gene (`marks_key`).

Sources: the experiments `record` (joins of every pair of human releases), `recount` (truth: by recounting),
`expression_twice` (truth: the expression two tables share), `knowledge` (truth: by the committee's record) and
`uc_lists` (truth: the row's own gene id), docs/experiments; and the table of analyses made after the held-out half
was opened (its numbers carry a dagger).
"""
from __future__ import annotations

from pathlib import Path

from matplotlib.patches import BoxStyle, FancyArrowPatch, FancyBboxPatch, Rectangle
from matplotlib.transforms import ScaledTranslation

from idtrack_reproducibility.paper import cases as C
from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper import values as V
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures import panels, s6_expression, s7_genesets
from idtrack_reproducibility.paper.figures.panels import Sources
from idtrack_reproducibility.target import TARGET

__all__ = ["HEADLINE", "HEIGHT", "ORANGE", "apart", "counted", "draw", "marks_key", "opening", "repair", "table_back",
           "twice"]

HEIGHT = 6.25
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
HEADLINE = ("Since release 76, two lists join safely by gene id; a join by name loses genes, and IDTrack reads the "
            "names back.")
LEFT = style.MARGIN

SAFETY = "results/experiments/record/homo_sapiens/facts_{label}_joins_safety.tsv"
SAFETY_HELD = "results/experiments/sealed/record/homo_sapiens/facts_{label}_joins_safety_sealed.tsv"
JOINS = "results/experiments/record/homo_sapiens/facts_{label}_joins_table.tsv"
INTERVALS = "results/experiments/recount/tables/{label}/intervals.tsv"
INTERVALS_HELD = "results/experiments/sealed/recount/tables/{label}/intervals_sealed.tsv"
CHANGED = "results/experiments/knowledge/scores/{label}/tables/census_changed_by_updaters.tsv"
POOLED = "results/experiments/sealed/uc_lists/derived/scores/{label}/pooled_sealed.tsv"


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

WHAT = {"renamed": ("renamed, the same id", "external"), "new_id": ("a new id, the same name", "history"),
        "id_kept": ("id kept, molecules moved", "event")}
"""What happened to a gene between the two releases, as its card says it: its words and the meaning of the hue of
its ground (a symbol is a name; a new id is a step of Ensembl's record; molecules under a kept id are on another
gene)."""
ROUTES = (("exact_id", "by gene id", "other", False), ("exact_symbol", "by name", "usual", False),
          ("idtrack", "IDTrack", "idtrack", True))
"""The joins whose verdict stands under each locus: the stored case's route, its words, its kind, its reading (the
two keys a join can use, and IDTrack)."""
PER = 100
"""The molecules one bead of a pile stands for."""
TIES = "after.recount.libraries_kept_id.idtrack.tie_with_gene"
"""The row of the table of analyses made after the opening that counts, over the human libraries, the genes whose id
is kept while their molecules moved and for which IDTrack returns a tie that holds the molecules' gene."""


def _locus(ax, src: Sources, case: dict, x0: float, x1: float, top: float, rows: tuple[float, float],
           verdict_ys) -> None:
    """One gene at the two releases between x0 and x1, on a card in the tint of what happened to it: its model at
    the older release (grey) with the library's molecules piled over it, the model at the newer release (ink) of
    the gene that takes those molecules, what misleads a join in bold (the name that changed, the id that changed,
    the id that stayed on a model without molecules, drawn under the gene that took them with its name, in bold
    where the join by name answers that model: the release gives one name to both), and under them each join's
    verdict; where IDTrack's answer is a tie, the count of such genes for which it is one."""
    words, meaning = WHAT[case["kind"]]
    bottom = verdict_ys[-1] - 0.155
    D.tinted(ax, x0, bottom, x1 - x0, top - bottom, meaning, words, rounding=0.04, z=0)
    ax.text(x0 + 0.07, top - 0.035, words, fontsize=style.SIZE["label"], fontweight="bold", ha="left", va="top",
            color=style.INK)
    takes = {g["gene"]: g["molecules"] for g in case["goes_to"]}
    later = [m for m in case["b"] if takes.get(m["gene"], 0)]
    if len(later) != 1:
        raise ValueError("the opener draws a gene whose molecules go to one gene at the newer release")
    a, b = case["a"], later[0]
    stayed = [m for m in case["b"] if m["gene"] == a["gene"] and m is not b]  # the old id, on another model
    models = [a, b, *stayed]
    span = (min(m["start"] for m in models), max(m["end"] for m in models))
    pad = 0.03 * (span[1] - span[0])
    span = (span[0] - pad, span[1] + pad)
    left, right = x0 + 0.08, x1 - 0.08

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
    one(b, rows[1], takes[b["gene"]], style.INK, renamed, new_id and not stayed)
    for model in stayed:  # the id that stayed: its model at the newer release, which holds none of the molecules
        if takes.get(model["gene"], 0):
            raise ValueError("the opener draws a kept id whose model holds none of the molecules")
        y = rows[1] - 0.125
        ends = D.gene_model(ax, left, right, y, model["start"], model["end"], model["exons"], model["strand"], span,
                            color=style.INK, height=3.4)
        named = case["routes"]["exact_symbol"]["answer"] == model["gene"]  # the join by name answers this model
        ax.text(ends[1] + 0.03, y, model["name"], fontsize=style.SIZE["small"], ha="left", va="center_baseline",
                color=style.INK, fontweight="bold" if named else "normal")
        ax.text(right, y, model["gene"], fontsize=style.SIZE["small"], ha="right", va="center_baseline",
                color=style.INK, fontweight="bold")
    for (route, _, _, _), y in zip(ROUTES, verdict_ys):
        v = case["routes"][route]
        x = x0 + 0.12
        if v["verdict"] == "right":
            D.verdict(ax, "right", x, y, size=5.0)
            text = "on the right gene"
        elif v["another_gene"]:
            D.verdict(ax, "another", x, y, size=5.0)
            text = "on another gene"
        elif ";" in (v["answer"] or ""):  # several genes: a tie, which holds the molecules' gene beside the kept id
            D.tied(ax, x - 0.03, y - 0.03, 0.06, 0.06)
            text = "a marked tie"
            ax.text(x + 0.08, y - 0.092, src.words("in {aftk:" + TIES + "}† of {aftn:" + TIES + "} such genes"),
                    fontsize=style.SIZE["small"], ha="left", va="center_baseline", color=style.SECONDARY)
        else:
            D.verdict(ax, "lost", x, y, size=5.4)
            text = "lost"
        ax.text(x + 0.08, y, text, fontsize=style.SIZE["tick"], ha="left", va="center_baseline", color=style.INK,
                fontweight="bold" if v["verdict"] != "right" else "normal")


def opening(fig, src: Sources, top: float, bottom: float) -> None:
    """The opener: the same reads of one library counted against two releases of the annotation, and three of its
    genes drawn at both releases with their molecules (one renamed, one given a new id, one whose id is kept while
    its molecules moved to another gene), with what each join makes of those molecules (`paper.cases`, read from the
    experiment `recount`)."""
    cases = C.load("fig2")
    y = D.heading(fig, "a", "the same reads, two releases: a name fails, an id fails, or only the reads know", LEFT,
                  top)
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
    verdict_ys = [top_y - 1.075 - k * 0.088 for k in range(len(ROUTES))]
    margin, gap = 1.14, 0.07
    width = (style.WIDTH - margin - 0.03 - gap * (len(shown) - 1)) / len(shown)
    # the left column: what a bead is, the same reads counted at each release, and the joins, named once
    scale = ax.text(margin - 0.08, top_y - 0.085, f"{PER} molecules", fontsize=style.SIZE["small"], ha="right",
                    va="center_baseline", color=style.SECONDARY)
    D.molecules(ax, margin - 0.08 - D.text_width(scale) - 0.05, top_y - 0.067, PER, PER)
    middle = (rows[0] + rows[1]) / 2 + 0.08
    panels.reads(ax, 0.27, middle)
    ax.text(0.27, middle - 0.08, "the same\nreads", fontsize=style.SIZE["small"], ha="center", va="top",
            color=style.SECONDARY, linespacing=1.0)
    for release, y_row, label_y in ((a, rows[0], rows[0] + 0.13), (b, rows[1], rows[1] + 0.13)):
        ax.annotate("", (0.57, label_y - 0.02), (0.48, middle + (0.04 if y_row == rows[0] else -0.04)),
                    arrowprops={"arrowstyle": "-|>", "color": style.SECONDARY, "lw": style.LINE,
                                "mutation_scale": 4.5, "shrinkA": 0, "shrinkB": 0})
        ax.text(margin - 0.08, label_y, f"release {release}", fontsize=style.SIZE["tick"], ha="right",
                va="center", color=style.INK, fontweight="bold")
        ax.text(margin - 0.08, label_y - 0.095, f"{years[release]}", fontsize=style.SIZE["small"], ha="right",
                va="center", color=style.SECONDARY)
    for (_, words, kind, dated), y_v in zip(ROUTES, verdict_ys):
        ax.text(margin - 0.17, y_v, words, fontsize=style.SIZE["tick"], ha="right", va="center_baseline",
                color=style.INK, fontweight="bold" if kind == "idtrack" else "normal")
        D.mark(ax, margin - 0.1, y_v, kind, dated, 3.0)
    for k, case in enumerate(shown):
        x0 = margin + k * (width + gap)
        _locus(ax, src, case, x0, x0 + width, top_y, rows, verdict_ys)


# ---- b: two lists some years apart ------------------------------------------------------------------------------

SERIES = (("symbol", "usual", False, 0.0), ("id", "other", False, -1.9), ("idtrack", "idtrack", True, 1.9))
"""The joins of panel b: the route as the record's tables name it, its kind, its fill and the points its marks
stand left or right of their year: the join by symbol the usual route's open diamond, the join by gene id the open
triangle of a join by gene id, IDTrack, given the release of each list, a filled circle; the two last keep nearly
the same share, so their marks stand side by side. Panel a names the three marks beside its verdicts and the
sheet's key at its foot."""
KEPT = (0.78, 1.0)
"""The ends of panel b's axis of the genes kept: it starts above zero, and says so with a break."""
PAIRS = "results/experiments/joins/homo_sapiens/{label}/pairs.tsv.gz"
"""Every pair of human releases joined, route by route (the experiment `joins`): the stratum of the join by gene id
by assembly is read from it."""
DISTANCES = ((1.0, 2.0), (3.0, 4.0), (4.0, 5.5))
"""The distances (years apart, both ends included) over which panel b's stratum takes the median of the pairs of
releases that lie on one assembly."""
ACROSS_HELD = (("record", "id", "other", False, "by gene id"),
               ("record", "release_aware", "careful", True, "gene history"),
               ("sealed", "idtrack", "idtrack", True, "IDTrack"))
"""Across the change of assembly, on the held-out lineages of the pairs IDTrack was asked (`paired`): the table
(the record's published one or its sealed twin), the route, its kind, its fill and its words. IDTrack's share is
what it keeps by Ensembl's gene history, by the successor by transcripts and by the identical place."""
JOINS_HELD = "results/experiments/sealed/record/homo_sapiens/facts_{label}_joins_table_sealed.tsv"


def _by_assembly(src: Sources) -> dict[str, list[tuple[float, float]]]:
    """The median share of protein-coding genes a join by gene id keeps between two releases of one assembly, by
    the assembly (named by IDTrack for each release) and the distance (`DISTANCES`): {assembly: [(the distance's
    middle, the median), ...]}, from the pairs of the experiment `joins` (every gene id of the list, both halves)."""
    from idtrack import organisms

    rows = src.table(PAIRS, route="id", gene_set="protein_coding", list="all", stratum="all:all")
    names: dict[int, str] = {}

    def assembly(release: int) -> str:
        if release not in names:
            names[release] = organisms.assembly_name("homo_sapiens", organisms.primary_assembly("homo_sapiens",
                                                                                                release))
        return names[release]

    shares: dict[str, list[tuple[float, float]]] = {}
    for r in rows:
        if not r["years_apart"]:
            continue
        a, b = assembly(int(r["r1"])), assembly(int(r["r2"]))
        if a == b:
            shares.setdefault(a, []).append((float(r["years_apart"]), int(r["kept"]) / int(r["asked"])))
    out = {}
    for name, pairs in shares.items():
        points = []
        for low, high in DISTANCES:
            within = sorted(v for y, v in pairs if low <= y <= high)
            if within:
                n = len(within)
                middle = within[n // 2] if n % 2 else (within[n // 2 - 1] + within[n // 2]) / 2
                points.append(((low + high) / 2, middle))
        if len(points) == len(DISTANCES):
            out[name] = points
    return out


def apart(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The share of protein-coding genes a join keeps, by the years between two lists (the stated series five and
    ten years apart, and the join by gene id within each assembly by distance) and across the change of assembly
    (every pair; and on held-out lineages, IDTrack beside the join by gene id and Ensembl's gene history walked), on
    an axis of the genes kept that starts above zero (broken); under the stated series, on a scale of its own, the
    genes a join by symbol puts in a wrong row (orange, with the join's mark). The careful route's square of the
    held-out lineages is named under its column. The numbers of the stratum and of the held-out lineages are
    analyses after the opening, marked † once on the panel."""
    y = D.heading(fig, "b", D.wrap(fig, src.words(
        "five years apart, gene ids keep {joins.id_kept_share} of protein-coding genes, names "
        "{joins.symbol_kept_share}",
        bare="five years apart, gene ids keep more protein-coding genes than names"),
        right - left - 0.17, "title", True, vector=True), left, top)
    x_in, w_in = left + 0.38, 0.34
    x_by, w_by = x_in + w_in + 0.04, 0.34
    x_ac = x_by + w_by + 0.09  # the change of assembly stands apart, a plot of its own
    w_ac = right - x_ac
    strip_h, gap = 0.2, 0.07
    plot_bottom, plot_top = bottom + 0.3, y - 0.2
    main_bottom = plot_bottom + strip_h + gap
    ax = place(fig, x_in, main_bottom, w_in, plot_top - main_bottom)
    across = place(fig, x_ac, main_bottom, w_ac, plot_top - main_bottom)
    wrong_ax = place(fig, x_in, plot_bottom, w_in, strip_h)
    # the stratum by assembly: the axis reaches down to the strips' axis, its scale of the genes kept as the others'
    unit = (KEPT[1] - KEPT[0]) / (plot_top - main_bottom)
    by = place(fig, x_by, plot_bottom, w_by, plot_top - plot_bottom)
    by.set_ylim(KEPT[0] - (main_bottom - plot_bottom) * unit, KEPT[1])
    for a in (ax, across):
        a.set_ylim(*KEPT)
    for a in (ax, across, by):
        style.quiet(a)
    wrong_ax.set_ylim(0, 0.02)
    style.quiet(wrong_ax)
    ax.set_yticks([0.8, 0.9, 1.0])
    ax.set_yticklabels([D.percent(t) for t in (0.8, 0.9, 1.0)])
    ax.set_ylabel("genes kept", labelpad=1.5)
    D.break_mark(ax, 2.8, KEPT[0] + 0.004)
    for a in (ax, wrong_ax):
        a.set_xlim(2.8, 11.6)
        a.set_xticks([5, 10])
    ax.tick_params(axis="x", labelbottom=False)
    D.axis_title(fig, x_in + (w_in + 0.05 + w_by) / 2, plot_bottom - 0.17, "years apart",
                 transform=fig.dpi_scale_trans)
    wrong_ax.set_yticks([0, 0.02])
    wrong_ax.set_yticklabels(["0", "2%"])
    wrong_ax.set_ylabel("in a wrong\nrow", labelpad=1.5, linespacing=1.0)
    by.set_xlim(0.6, 5.6)
    by.set_xticks([1, 3, 5])
    by.spines["left"].set_visible(False)
    by.tick_params(axis="y", left=False, labelleft=False)
    try:
        rows = {}
        for route, _, _, _ in SERIES:
            found = src.table(SAFETY_HELD if route == "idtrack" else SAFETY, gene_set="protein_coding", fold="both",
                              route=route)
            rows[route] = sorted(found, key=lambda r: int(r["years"]))
        table = {r["route"]: r for r in src.table(JOINS, basis="every_pair", list="all", assembly_change="1",
                                                    gene_set="protein_coding", fold="both")}
        held = {}
        for which, route, _, _, _ in ACROSS_HELD:
            held[route] = _one(src, JOINS if which == "record" else JOINS_HELD, basis="paired", list="all",
                               assembly_change="1", gene_set="protein_coding", fold="sealed", route=route)
        eras = _by_assembly(src)
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    # the stated series, five and ten years apart, and the two points the title names
    for route, kind, dated, aside in SERIES:
        at = ax.transData + ScaledTranslation(aside / 72, 0, fig.dpi_scale_trans)
        xs, ys = [int(r["years"]) for r in rows[route]], [float(r["kept_median"]) for r in rows[route]]
        ax.plot(xs, ys, color=style.ROUTE_GREY[kind], linewidth=style.THREAD["focus"], zorder=3,
                solid_capstyle="round", transform=at)
        for x, share in zip(xs, ys):
            ax.plot([x], [share], marker=style.MARKS[kind], markersize=3.1 + 1.1, linestyle="none", zorder=5,
                    markerfacecolor=style.PAPER, markeredgecolor="none", transform=at)
            D.mark(ax, x, share, kind, dated, 3.1, transform=at)
    # each printed share over its own mark, where nothing else is drawn (the join by gene id's above the plot)
    for route, key_, dy, va in (("id", "joins.id_kept_share", 3.0, "bottom"),
                                ("symbol", "joins.symbol_kept_share", 3.5, "bottom")):
        five = next(r for r in rows[route] if int(r["years"]) == 5)
        ax.annotate(src.words("{" + key_ + "}", bare=""), (5, float(five["kept_median"])), xytext=(-3.0, dy),
                    textcoords="offset points", ha="left", va=va, fontsize=style.SIZE["small"],
                    color=style.INK, fontweight="bold", annotation_clip=False)
    wrong = rows["symbol"]
    wrong_ax.plot([int(r["years"]) for r in wrong], [float(r["wrong_median"]) for r in wrong], color=style.HARM,
                  linewidth=0.9, zorder=4, solid_capstyle="round")
    for r in wrong:  # the join's own mark, in the hue of an answer on another gene
        D.mark(wrong_ax, int(r["years"]), float(r["wrong_median"]), "usual", False, 2.6, color=style.HARM)
    five = next(r for r in wrong if int(r["years"]) == 5)
    wrong_ax.annotate(src.words("{joins.symbol_wrong_share}", bare=""), (5, float(five["wrong_median"])),
                      xytext=(3.0, 3.5), textcoords="offset points", ha="left", va="bottom",
                      fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)
    # by assembly: the join by gene id within each assembly, by distance (an analysis after the opening)
    by.annotate("by gene id, on\none assembly†", (3.1, KEPT[1]), xytext=(0, 2.0), textcoords="offset points",
                ha="center", va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY, linespacing=1.0,
                annotation_clip=False)
    for name, points in eras.items():
        xs, ys = [p[0] for p in points], [p[1] for p in points]
        D.series(by, xs, ys, "other", False, size=2.8)
        loses = ys[-1] < 0.95  # an assembly on which a join by gene id loses genes within a few years
        if loses:  # its last share and its name under its last point, flush with the plot's right edge
            end = by.get_xlim()[1]
            by.annotate(D.percent(ys[-1], 1), (end, ys[-1]), xytext=(0, -3.5), textcoords="offset points",
                        ha="right", va="top", fontsize=style.SIZE["small"], color=style.INK,
                        annotation_clip=False)
            by.annotate(name, (end, ys[-1]), xytext=(0, -9.5), textcoords="offset points", ha="right",
                        va="top", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
        else:
            by.annotate(name, (by.get_xlim()[1], ys[-1]), xytext=(0, -3.0), textcoords="offset points",
                        ha="right", va="top", fontsize=style.SIZE["small"], color=style.SECONDARY,
                        annotation_clip=False)
    # across the change of assembly: every pair of releases on the two assemblies, and the held-out lineages of the
    # pairs IDTrack was asked, each in a column of its own
    split = 0.34  # inches: every pair to the left, the held-out lineages to the right
    D.tinted(across, 0.0, KEPT[0], w_ac, KEPT[1] - KEPT[0], "assembly", "across the change of assembly", z=0)
    across.set_xlim(0.0, w_ac)
    across.set_xticks([])
    across.spines["left"].set_visible(False)
    across.tick_params(axis="y", left=False, labelleft=False)
    across.plot([split, split], list(KEPT), color=style.PAPER, linewidth=1.0, zorder=0.5)
    D.axis_title(fig, x_ac + w_ac / 2, plot_bottom - 0.035, "across the change\nof assembly", linespacing=1.0,
                 transform=fig.dpi_scale_trans)
    for x, words in ((split / 2, "every\npair"), ((split + w_ac) / 2, "held-out\nlineages†")):
        across.annotate(words, (x, KEPT[1]), xytext=(0, 2.0), textcoords="offset points", ha="center",
                        va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY, linespacing=1.0,
                        annotation_clip=False)
    id_kept = float(table["id"]["kept_gene_record_share"])
    symbol_kept = (float(table["symbol"]["kept_gene_record_share"])
                   + float(table["symbol"]["kept_transcript_record_share"]))
    x = split / 2  # each mark in the middle of its column, its share under it (over it at the axis's foot)
    D.mark(across, x, symbol_kept, "usual", False, 3.6)
    D.mark(across, x, id_kept, "other", False, 3.3)
    for value, words, dy, va in ((symbol_kept, "{valc:joins.across_symbol_kept_share}%", 3.6, "bottom"),
                                 (id_kept, "{valc:joins.across_id_kept_share}%", -3.6, "top")):
        across.annotate(src.words(words, bare=""), (x, value), xytext=(0, dy), textcoords="offset points",
                        ha="center", va=va, fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)
    # the held-out lineages: the three marks side by side, apart; under them, in the column's empty lower part, each
    # mark again with its share, from the highest down, so that every share stands beside its own mark
    values = []
    for _, route, kind, dated, _ in ACROSS_HELD:
        r = held[route]
        share = float(r["kept_gene_record_share"])
        if route == "idtrack":
            share += float(r["kept_transcript_record_share"]) + float(r["matched_without_record_same_place_share"])
        values.append((share, kind, dated))
    column = w_ac - split
    for k, (share, kind, dated) in enumerate(values):
        D.mark(across, split + column * (0.4 + 0.24 * k), share, kind, dated, 3.3 if kind != "careful" else 3.0,
               z=6 + k)
    # the shares in a white box of their own at the column's foot, read as a key, not as marks on the axis
    box_top = KEPT[0] + 0.33 * unit
    across.add_patch(FancyBboxPatch((split + 0.02, KEPT[0] + 0.02 * unit), column - 0.04, 0.31 * unit,
                                    boxstyle=BoxStyle("Round", pad=0.0, rounding_size=0.012), facecolor=style.PAPER,
                                    edgecolor="none", zorder=3, mutation_aspect=unit))
    for k, (share, kind, dated) in enumerate(sorted(values, key=lambda v: -v[0])):
        yk = box_top - (0.065 + 0.09 * k) * unit  # inches under the box's top, in the axis's units
        D.mark(across, split + 0.06, yk, kind, dated, 3.3 if kind != "careful" else 3.0)
        across.annotate(f"{100 * share:.1f}%", (split + 0.06, yk), xytext=(4.0, 0), textcoords="offset points",
                        ha="left", va="center", fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False,
                        fontweight="bold" if kind == "idtrack" else "normal")
    # the careful route's square, which no other place of the sheet names for this join: its words under its column
    (_, _, kind, dated, words), = [r for r in ACROSS_HELD if r[2] == "careful"]
    named = across.annotate(words, (w_ac, KEPT[0]), xytext=(0, -4.5), textcoords="offset points", ha="right",
                            va="top", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
    D.mark(across, w_ac - D.text_width(named) - 0.055, KEPT[0], kind, dated, 3.0,
           transform=across.transData + ScaledTranslation(0, -7.4 / 72, fig.dpi_scale_trans))


# ---- c: the same reads, counted again ---------------------------------------------------------------------------

def _recount_row(src: Sources, path: str, library: str, a: str, route: str) -> dict[str, str]:
    return _one(src, path, library=library, rule="exon50", a=a, b=str(TARGET), fold="sealed", part="main",
                route=route)


def whiskers(ax, items, ys) -> None:
    """Every row's whisker (`draw.rows`) drawn again with a white edge under its ink, so that it shows on an ink or
    a blue bar as on the pale track."""
    for r, yc in zip(items, ys):
        if r.low is None or r.high is None:
            continue
        ax.plot([r.low, r.high], [yc + 0.10] * 2, color=style.PAPER, linewidth=1.7, zorder=3.6,
                solid_capstyle="butt")
        for end in (r.low, r.high):
            ax.plot([end, end], [yc + 0.0, yc + 0.2], color=style.PAPER, linewidth=1.5, zorder=3.6,
                    solid_capstyle="butt")


def counted(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    y = D.heading(fig, "c", src.words(
        "joined by name, {valc:recount.within_symbol}% of\nmolecules reach the right gene;\nread by IDTrack, "
        "{valc:recount.within_idtrack}%",
        bare="joined by name, fewer molecules\nreach the right gene than read\nby IDTrack"), left, top)
    # why the bars draw what is missed while the numbers print what is right, and the words of both tiers
    y = D.note(fig, D.wrap(fig, f"bars, the few molecules missed; {D.TIERS[1]}, {D.TIERS[0]}", right - left - 0.16, "small", vector=True),
               left + 0.16, y - 0.012, "small")
    label_w, columns_w = 0.78, 0.7
    ax = place(fig, left + label_w, bottom + 0.3, right - left - label_w - columns_w, y - bottom - 0.5)
    tiers = D.TIERS[1]
    pilot = (("exact_symbol", "by name", "usual", False, "recount.within_symbol", None),
             ("hgnchelper", "HGNChelper", "usual", False, None, None),
             ("exact_id", "by gene id", "other", False, "recount.within_exact_id", None),
             ("release_aware_tiers", tiers, "careful", True, "recount.within_record_tiers",
              "recount.within_record_another_gene"),
             (_idtrack(), "IDTrack", "idtrack", True, "recount.within_idtrack", "recount.within_another_gene"))
    pooled = (("93", "IDTrack", "idtrack", "recount.pooled.within_idtrack",
               "every human library, on GRCh38"),
              ("93", tiers, "careful", "recount.pooled.within_record_tiers", None),
              ("75", "IDTrack", "idtrack", "recount.pooled.across_idtrack", "across the change of assembly"),
              ("75", tiers, "careful", "recount.pooled.across_record_tiers", None))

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
    ys = D.rows(ax, items, limits=(0, 0.045), ticks=(0, 0.02, 0.04), decimals=0,
                label_width=label_w * 72 - 2,
                columns={"value": (25.0, "right\ngene"), "harm": (49.0, "another\ngene")})
    whiskers(ax, items, ys)
    # the axis says what the bars draw, in the weight of the columns' heads that say what the numbers count
    ax.set_xlabel("not on the right gene", labelpad=1.5)
    # the most any relabeling places, over the rows of the one library, named at its head
    ceiling = 1 - float(best["right_share"])
    ax.plot([ceiling, ceiling], [ys[4] - 0.5, ys[0] + 0.5], color=style.SECONDARY, linewidth=style.LINE,
            zorder=5, dashes=(2.0, 1.6))
    ax.annotate(src.words("best relabeling {valc:recount.within_best}%", bare="best relabeling"),
                (ceiling, ys[0] + 0.62), xytext=(-1.0, 0), textcoords="offset points", ha="left", va="bottom",
                fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)


# ---- d: a second truth, expression measured twice ----------------------------------------------------------------

TWICE = {"recipe": "id, else name", "walk_tiers": D.TIERS[1]}
"""The words of two routes of panel d where they differ from the supplementary figure's: the two sources tried in
turn (the gene id, else the updated name), and the walk of both tiers as panel c names it."""


def twice(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """A second truth: the samples of one consortium counted at two releases give each gene of the earlier table its
    own row in the later one by the expression they share. The routes as rows on a logarithmic axis of the genes not
    joined to their own row, the share joined right printed (`s6_expression.measured_twice`, the first panel of
    Supplementary Fig. 6); every number is a row of the table of analyses made after the opening."""
    y = D.heading(fig, "d", D.wrap(fig, src.words(
        "a second truth, expression: names join {aft:after.expression_twice.right.sym}†, IDTrack "
        "{aft:after.expression_twice.right.idtrack}†"), right - left - 0.17, "title", True, vector=True), left, top,
        D.wrap(fig, "GTEx’s samples, counted at two releases", right - left - 0.17, "note", vector=True))
    rows_top, rows_bottom = y - 0.2, bottom + 0.3
    try:
        s6_expression.measured_twice(fig, src, left + 0.1, right, rows_top, rows_bottom, labels=None, words=TWICE,
                                     xlabel="not joined to their own row")
    except sources.Awaited as e:
        D.awaiting(place(fig, left + 0.16, rows_bottom, right - left - 0.2, rows_top - rows_bottom), e.what)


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


SETS = (s7_genesets.EXACT, (s7_genesets.UPDATER[0], "Seurat’s updater", *s7_genesets.UPDATER[2:]), s7_genesets.CALL)
"""The routes of panel e's gene sets, as the supplementary figure names them (the updater in the panel's own short
words): exact matching, the updater of the panel's title, and IDTrack."""
COLLECTION = "msigdb_6.0"
"""The collection of the gene sets, as the supplementary figure lists it with the year it was written."""


def repair(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """A symbol updater's own fault: one approved symbol the updater rewrites as another gene's, as two cards; the
    approved symbols its rules and a second updater so rewrite; and, of a collection of gene sets of 2017, the sets
    each route does not read back whole, with the sets that gain another gene
    (`s7_genesets.sets_read_back`, the panel of Supplementary Fig. 7 that draws every route)."""
    y = D.heading(fig, "e", D.wrap(fig, src.words(
        "Seurat’s updater would rewrite {knowledge.updater_swapped} of {knowledge.approved_symbols} approved "
        "symbols as other genes’", bare="Seurat’s updater would rewrite approved symbols as other genes’"),
        right - left - 0.17, "title", True, vector=True), left, top)
    w, h = right - left, y - bottom
    ax = blank(fig, left, bottom, w, h, xlim=(0, w), ylim=(0, h))
    try:
        case = _one(src, CHANGED, case="1", fold="open", updater="seurat_today")
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    # the case: the approved symbol the updater replaces, and the other gene whose symbol it writes
    (was, was_band), (now, now_band) = _parse_gene(case["its_gene"]), _parse_gene(case["returned"])
    cy, cw, x0 = h - 0.2, 0.5, 0.16
    x1 = x0 + cw + 0.28
    _gene_card(ax, x0, cy, cw, was, was_band, None)
    _gene_card(ax, x1, cy, cw, now, now_band, "another")
    ax.add_patch(FancyArrowPatch((x0 + cw + 0.03, cy), (x1 - 0.03, cy), arrowstyle="-|>", mutation_scale=5,
                                 color=style.EVENT, linewidth=0.9, zorder=2, shrinkA=0, shrinkB=0))
    ax.text((x0 + cw + x1) / 2, cy + 0.03, "rewrites", fontsize=style.SIZE["small"], ha="center", va="bottom",
            color=style.INK)
    ax.text(x1 + cw + 0.08, cy, src.words(f"{{knowledge.case_gene_sets}} gene sets\nhold {was}", bare=""),
            fontsize=style.SIZE["small"], ha="left", va="center", color=style.SECONDARY, linespacing=1.1)
    # its rules and a second updater: approved symbols turned into another gene's
    label_w, column = 0.95, s7_genesets.COLUMN + 0.06
    rows_ax = place(fig, left + label_w, bottom + cy - 0.66, w - label_w - column, 0.39)
    D.rows(rows_ax, [D.Row("its rule today", "usual", None, int(src.estimate("knowledge.updater_swapped")),
                           dated=False, harm_text=src.words("{knowledge.updater_swapped}")),
                     D.Row("its rule of 2019", "usual", None, int(src.estimate("knowledge.updater_swapped_2019")),
                           dated=False, harm_text=src.words("{knowledge.updater_swapped_2019}")),
                     D.Row("limma’s aliases", "usual", None, int(src.estimate("knowledge.updater_second_swapped")),
                           dated=False, harm_text=src.words("{knowledge.updater_second_swapped}"))],
           limits=(0, 700), as_percent=False, axis=False, label_width=label_w * 72 - 2,
           columns={"harm": (s7_genesets.COLUMN * 72 - 4, "symbols")})
    # the gene sets of a collection of 2017: those a route does not read back whole, and those that gain another gene
    year = next(written for name, _, written in s7_genesets.LISTS if name == COLLECTION)
    try:
        sets = {int(r["sets"]) for r in s7_genesets.sets_rows(src, SETS)}
    except sources.Awaited:
        sets = set()
    of = f"of {D.count(sets.pop())} " if len(sets) == 1 else ""  # the sets every route's share is of
    s7_genesets.sets_read_back(fig, src, SETS, left, right, bottom + cy - 0.93, bottom + 0.3, label_w=label_w,
                               xlabel=f"{of}gene sets of {year}, not read back whole", keyed=True)


# ---- f: a list of names alone gets its gene ids back -------------------------------------------------------------

SHARED = "after.uc_lists.shared_references"
"""The rows of the table of analyses made after the opening that hold the census's shared references read with their
gene ids hidden: `<SHARED>.all.<route>.right_weighted`, the share of rows read right, each reference weighted by
the series that carry it, with its interval over references."""
DEPOSITS = (("updater_target", "HGNC’s updater", "usual", False, None, "uc_lists.unread_updater_share"),
            ("table_right_tiers", "the release’s file", "careful", True, "record",
             "uc_lists.unread_release_file_share"),
            ("idtrack_selfdated", "IDTrack", "idtrack", True, "record", "uc_lists.unread_idtrack_share"),
            ("idtrack_undated", "given no release", "idtrack", False, "record", None))
"""The routes of the deposits: the route as the pooled table names it, its words, its kind, whether it reads the
list at its date, what its answers rest on, and the stated key of the rows it reads right."""
REFERENCES = (("exact_target", "exact matching", "usual", False, None),
              ("table_right_tiers", "the release’s file", "careful", True, "record"),
              ("idtrack_selfdated", "IDTrack", "idtrack", True, "record"),
              ("idtrack_undated", "given no release", "idtrack", False, "record"))
"""The routes of the shared references: the route as the rows name it, its words, its kind, whether it reads the
list at its date, and what its answers rest on."""
ANOTHER = {"idtrack_selfdated": "{uc_lists.idtrack_another_human}",
           "idtrack_undated": "{aftk:after.uc_lists.rows.human.idtrack_undated.wrong}†"}
"""The deposits' rows on another gene that the paper states, by route: a stated key, and a row of the table of
analyses made after the opening (†)."""
ROWS = "uc_lists.table_idtrack_dated_share"
"""The stated key whose n is every row of the held-out human deposits read by order: the rows among which the column
of rows on another gene counts, exact matching's misses or not."""


def _interval(low: float, high: float, units: int) -> tuple[float | None, float | None]:
    """A row's interval where it is taken over at least `values.SMALL` units; over fewer, none is drawn."""
    return (low, high) if units >= V.SMALL else (None, None)


def table_back(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """A list of names alone, given its gene ids back, in two blocks of rows on one axis. First, the rows of the
    held-out human deposits that exact matching misses, read right by each route (bars from zero, filled by what the
    answers rest on), with each route's rows on another gene in a column of their own, which counts among all the
    deposits' rows and says so at its head (`ROWS`): HGNC's updater, the release's file through both tiers, IDTrack
    dating the list by its own names and IDTrack given no release. Second, the same test on the census's shared
    references with their gene ids hidden, named by the share of dated series that carry one of them: the share of
    rows read right, each reference weighted by the series that carry it, by exact matching and the same three routes
    (rows of the table of analyses made after the opening, each marked †); the column of the rows on another gene
    holds a dash there, where the panel counts none. A row carries its interval where the interval is taken over at
    least `values.SMALL` units (`_interval`): the references' rows do, over the references; the deposits' rows, over
    the deposits, do not."""
    title = src.words("deposits of names alone get their gene ids back, and so do {aftk:" + SHARED +
                      ".references_tested}† shared references")
    y = D.heading(fig, "f", D.wrap(fig, title, right - left - 0.17, "title", True, vector=True), left, top)
    label_w, columns_w = 0.88, 0.97
    plot_bottom = bottom + 0.2
    ax = place(fig, left + label_w, plot_bottom, right - left - label_w - columns_w, y - plot_bottom - 0.17)
    items, harms, counted_in = [], [], set()
    try:
        for k, (route, label, kind, dated, rests, key) in enumerate(DEPOSITS):
            row = _one(src, POOLED, input="deposit_order", organism="homo_sapiens", fold="sealed", route=route)
            wrong = int(row["wrong"])
            harms.append((wrong, src.words(ANOTHER[route]) if route in ANOTHER else D.count(wrong)))
            text = src.words("{valk:" + key + "}") if key else D.count(int(row["at_issue_right"]))
            head = src.words("held-out human deposits, of {valn:uc_lists.unread_idtrack_share} rows exact matching "
                             "misses", bare="held-out human deposits, rows exact matching misses")
            low, high = _interval(float(row["at_issue_lo"]), float(row["at_issue_hi"]), int(row["judged_units"]))
            counted_in.add(D.count(int(row["n"])))
            items.append(D.Row(label, kind, float(row["at_issue_share"]), None, low, high, dated=dated, text=text,
                               bold=kind == "idtrack" and dated, rests=rests, head=head if k == 0 else None))
        of_all = src.words("{valn:" + ROWS + "}")
        if counted_in != {of_all}:
            raise ValueError(f"the deposits' routes count among {sorted(counted_in)} rows, the column's head says "
                             f"{of_all}")
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    references = int(src.after(SHARED + ".references_tested").value)
    for k, (route, label, kind, dated, rests) in enumerate(REFERENCES):
        name = f"{SHARED}.all.{route}.right_weighted"
        after = src.after(name)
        low, high = _interval(after.low, after.high, references)
        harms.append((0, "–"))  # not counted here: a dash, where an empty cell would read as none
        items.append(D.Row(label, kind, after.value, None, low, high, dated=dated,
                           text=src.words("{aft:" + name + "}†"), bold=kind == "idtrack" and dated, rests=rests,
                           head=src.words("the references of {aft:" + SHARED + ".series_covered}† of dated series, "
                                          "gene ids hidden") if k == 0 else None))
    ys = D.rows(ax, items, limits=(0, 1), ticks=(0, 1), label_width=label_w * 72 - 2,
                columns={"value": (27.0, "read\nright")})
    whiskers(ax, items, ys)
    # the deposits' rows on another gene, among all their rows: a small orange bar on a scale of its own, and the
    # count
    most = max(w for w, _ in harms) or 1
    ax.annotate(f"another\ngene, of all\n{of_all} rows", (1, len(items) + 0.72 * 2), xytext=(33.0, 2.5),
                textcoords="offset points", ha="left", va="bottom", fontsize=style.SIZE["small"],
                color=style.SECONDARY, annotation_clip=False, linespacing=1.0)
    for yc, (wrong, text) in zip(ys, harms):
        length = 9.0 * wrong / most
        if wrong:
            ax.add_patch(Rectangle((33.0, -1.4), max(length, 0.8), 2.8, transform=D._points(ax, 1, yc),
                                   facecolor=style.HARM, edgecolor="none", zorder=3, clip_on=False))
        if text is not None:
            ax.annotate(text, (1, yc), xytext=(33.0 + (max(length, 0.8) + 1.5 if wrong else 0.0), 0),
                        textcoords="offset points", ha="left", va="center", fontsize=style.SIZE["tick"],
                        color=style.SECONDARY if text == "–" else style.INK, annotation_clip=False)


ORANGE = "on another gene"
"""The words of the hue of harm in the sheet's key: every orange mark, bar and line of the sheet is an answer on
another gene (molecules, genes, symbols, sets or rows put there)."""


def marks_key(fig, bottom: float) -> float:
    """The key of the sheet's marks across its foot at `bottom` (inches), on one line, set as `draw.marks_key` sets
    one: the usual route's open diamond, the careful route's filled square, the open triangle of a join by gene id
    (`draw.TRIANGLE`), IDTrack's circle (`draw.CALLED`), filled where it was given the list's date or a release and
    open, right beside it, where it was given none, and the orange of an answer on another gene (`ORANGE`). Returns
    the height of its top."""
    given, none = D.CALLED[True], D.CALLED[False]
    if not none.startswith("IDTrack, "):
        raise ValueError("the open circle's words do not begin with IDTrack's name")
    items = (("usual", False, "the usual route", 0.085), ("careful", True, "the careful route", 0.085),
             ("other", False, D.TRIANGLE[False], 0.085), ("idtrack", True, given, 0.06),
             ("idtrack", False, none[len("IDTrack, "):], 0.085), (None, None, ORANGE, 0.0))
    h = style.LEAD["note"] + 0.02
    ax = blank(fig, 0.0, bottom, style.WIDTH, h, xlim=(0, style.WIDTH), ylim=(0, h))
    x, y = LEFT + 0.03, h / 2
    for kind, dated, words, gap in items:
        if kind is None:
            D.verdict(ax, "another", x, y, size=4.6)
        else:
            D.mark(ax, x, y, kind, dated, 3.6)
        t = ax.text(x + 0.075, y, words, fontsize=style.SIZE["note"], ha="left", va="center", color=style.INK)
        x += 0.075 + D.text_width(t) + gap
    if x > style.WIDTH - style.MARGIN:
        raise ValueError("the key of the marks does not fit the sheet's width in one line")
    return bottom + h


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner); the key of the routes'
    marks across its foot."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    foot = marks_key(fig, bottom=0.0) + 0.04
    opening(fig, src, top=HEIGHT - 0.03, bottom=4.64)
    apart(fig, src, top=4.54, bottom=2.3, left=LEFT, right=1.92)
    counted(fig, src, top=4.54, bottom=2.3, left=1.99, right=3.89)
    twice(fig, src, top=4.54, bottom=2.3, left=3.94, right=style.WIDTH - 0.02)
    repair(fig, src, top=2.24, bottom=foot, left=LEFT, right=2.3)
    table_back(fig, src, top=2.24, bottom=foot, left=2.38, right=style.WIDTH - 0.02)
    return fig
