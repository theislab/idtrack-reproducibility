"""Figure 3 of the paper: which join is safe, and what a join by name costs.

- a, the opener: the same reads of one library counted at two releases, and three of its genes as loci, each with
  what a join by gene id, by symbol and IDTrack make of its molecules: one renamed, one given a new id, one whose id
  is kept while its molecules moved (`opening`; the stored cases of `paper.cases`, `cases_fig2.json`);
- b, two lists some years apart, as two plots on one axis of the protein-coding genes a join keeps: on one assembly
  by the years between the lists (with the one pair of releases on the older assembly that a join by gene id keeps
  the fewest genes of, and the genes a join by symbol puts in a wrong row), and across the change of assembly on
  held-out lineages (the join by symbol, the join by gene id, Ensembl's gene history walked and IDTrack) (`apart`);
- c, the same reads counted again: each route's molecules not on the right gene, in one library and over every
  human library (`counted`);
- d, a second truth, expression measured twice: the genes each route does not join to their own row between two
  tables of the same samples counted at two releases (`twice`; the rows are drawn by
  `s6_expression.measured_twice`, which draws them for Supplementary Fig. 6 too);
- e, a symbol updater: one approved symbol the updater a widely used toolkit ships turns into another gene's; on the
  approved symbols every route decides, those that updater, a second updater and IDTrack answer with another gene,
  a bar's pale part the answers that carry the symbol asked on a second gene record;
  and the gene sets of a collection of 2017 that are not read back whole (`repair`; the sets are drawn by
  `s7_genesets.sets_read_back`, which draws every route of them for Supplementary Fig. 7);
- f, a list of names alone gets its gene ids back, dated by its own names and given no release: on the held-out
  human deposits, counted with their distinct gene lists, and on the census's shared references with their gene ids
  hidden, each block with its rows on another gene (`table_back`);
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

SERIES = (("symbol", "usual", False, 0.0, "by name"), ("id", "other", False, -1.9, "by gene id"),
          ("idtrack", "idtrack", True, 1.9, "IDTrack"))
"""The joins of panel b's first plot: the route as the record's tables name it, its kind, its fill, the points its
marks stand left or right of their year and its words, set beside its last mark: the join by symbol the usual
route's open diamond, the join by gene id the open triangle of a join by gene id, IDTrack, given the release of each
list, a filled circle; the two last keep nearly the same share, so their marks stand side by side."""
KEPT = (0.78, 1.0)
"""The ends of panel b's axis of the genes kept: it starts above zero, and says so with a break."""
OLDER = "after.joins.id_kept_bin"
"""The rows of the table of analyses made after the opening on the pairs of releases that the stated share kept by
gene id pools: `<OLDER>.least` the least share kept, that of the one pair on the older assembly, and
`<OLDER>.years_least` the years between its two releases."""
OLDER_PAIR = ("GRCh37", 55, 75)
"""The pair of releases of `<OLDER>.least`, as its definition names it: the assembly, the older and the newer
release (the panel checks them against the definition before it prints them)."""
ACROSS = (("symbol", "usual", False, "by name", 0), ("id", "other", False, "by gene id", 0),
          ("release_aware", "careful", True, "gene history", 1), ("idtrack", "idtrack", True, "IDTrack", 1))
"""Across the change of assembly, on the held-out lineages of the pairs IDTrack was asked: the route as the rows
`after.joins.across_sealed.<route>` of the table of analyses made after the opening name it, its kind, its fill, its
words and the column its mark stands in (the joins by a key in the first, the two that follow the gene history in
the second, so that two marks at nearly one share stand side by side). IDTrack's share is what it keeps by Ensembl's
gene history, by the successor by transcripts and by the identical place."""
ACROSS_ROWS = "after.joins.across_sealed"


def _older_pair(src: Sources) -> tuple[float, float]:
    """The pair of releases on the older assembly that a join by gene id keeps the fewest genes of: the years
    between its releases and the share kept (`OLDER`), its releases checked against the row's definition."""
    assembly, older, newer = OLDER_PAIR
    said = src.after_rows[f"{OLDER}.least"].definition
    if f"of release {older} ({assembly}) to {newer}" not in said:
        raise ValueError(f"{OLDER}.least is not the pair of releases {older} and {newer} on {assembly}: {said}")
    return float(src.after(f"{OLDER}.years_least").value), float(src.after(f"{OLDER}.least").value)


def apart(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The share of protein-coding genes a join keeps, as two plots on one axis of the genes kept, which starts above
    zero (broken). Left, on one assembly, by the years between the two lists: the stated series five and ten years
    apart, each route named beside its last mark, and under them, alone, the pair of releases on the older assembly
    that a join by gene id keeps the fewest genes of; under the plot, on a scale of its own, the genes a join by
    symbol puts in a wrong row (orange, with the join's mark). Right, on the ground of an assembly, across the change
    of assembly on the held-out lineages: every route's mark at its share, in two columns (`ACROSS`), each named with
    its share beside it. The older pair's share and the shares across the change
    are analyses after the opening, marked † at the pair's share and once over the second plot."""
    y = D.heading(fig, "b", D.wrap(fig, src.words(
        "five years apart, gene ids keep {joins.id_kept_share} of protein-coding genes, names "
        "{joins.symbol_kept_share}",
        bare="five years apart, gene ids keep more protein-coding genes than names"),
        right - left - 0.17, "title", True, vector=True), left, top)
    x_in, w_in, names_w = left + 0.38, 0.27, 0.37  # the first plot, and the room of the routes' words right of it
    x_ac = x_in + w_in + names_w + 0.04  # the change of assembly, a plot of its own
    w_ac = right - x_ac
    strip_h, gap = 0.2, 0.07
    plot_bottom, plot_top = bottom + 0.3, y - 0.2
    main_bottom = plot_bottom + strip_h + gap
    ax = place(fig, x_in, main_bottom, w_in, plot_top - main_bottom)
    across = place(fig, x_ac, main_bottom, w_ac, plot_top - main_bottom)
    wrong_ax = place(fig, x_in, plot_bottom, w_in, strip_h)
    for a in (ax, across):
        a.set_ylim(*KEPT)
        style.quiet(a)
    wrong_ax.set_ylim(0, 0.02)
    style.quiet(wrong_ax)
    ax.set_yticks([0.8, 0.9, 1.0])
    ax.set_yticklabels([D.percent(t) for t in (0.8, 0.9, 1.0)])
    ax.set_ylabel("genes kept", labelpad=1.5)
    D.break_mark(ax, 2.8, KEPT[0] + 0.004)
    for a in (ax, wrong_ax):
        a.set_xlim(2.8, 10.6)
        a.set_xticks([5, 10])
    ax.tick_params(axis="x", labelbottom=False)
    D.axis_title(fig, x_in - 0.03, plot_bottom - 0.17, "years apart,\non one assembly", ha="left", linespacing=1.0,
                 transform=fig.dpi_scale_trans)
    wrong_ax.set_yticks([0, 0.02])
    wrong_ax.set_yticklabels(["0", "2%"])
    wrong_ax.set_ylabel("in a wrong\nrow", labelpad=1.5, linespacing=1.0)
    try:
        rows = {}
        for route, _, _, _, _ in SERIES:
            found = src.table(SAFETY_HELD if route == "idtrack" else SAFETY, gene_set="protein_coding", fold="both",
                              route=route)
            rows[route] = sorted(found, key=lambda r: int(r["years"]))
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    per_point = 72 * (plot_top - main_bottom) / (KEPT[1] - KEPT[0])  # points of the page to one share of the axis
    # the stated series, five and ten years apart, each route's words beside its last mark
    ends = []
    for route, kind, dated, aside, words in SERIES:
        at = ax.transData + ScaledTranslation(aside / 72, 0, fig.dpi_scale_trans)
        xs, ys = [int(r["years"]) for r in rows[route]], [float(r["kept_median"]) for r in rows[route]]
        ax.plot(xs, ys, color=style.ROUTE_GREY[kind], linewidth=style.THREAD["focus"], zorder=3,
                solid_capstyle="round", transform=at)
        for x, share in zip(xs, ys):
            ax.plot([x], [share], marker=style.MARKS[kind], markersize=3.1 + 1.1, linestyle="none", zorder=5,
                    markerfacecolor=style.PAPER, markeredgecolor="none", transform=at)
            D.mark(ax, x, share, kind, dated, 3.1, transform=at)
        ends.append((xs[-1], ys[-1], words, kind))
    heights = D.apart([share * per_point for _, share, _, _ in ends], 6.0)
    for (x, share, words, kind), at in zip(ends, heights):
        ax.annotate(words, (x, share), xytext=(6.0, at - share * per_point), textcoords="offset points", ha="left",
                    va="center", fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False,
                    fontweight="bold" if kind == "idtrack" else "normal")
    # each share the title names over its own mark
    for route, key_, dy in (("id", "joins.id_kept_share", 3.0), ("symbol", "joins.symbol_kept_share", 3.5)):
        five = next(r for r in rows[route] if int(r["years"]) == 5)
        ax.annotate(src.words("{" + key_ + "}", bare=""), (5, float(five["kept_median"])), xytext=(-3.0, dy),
                    textcoords="offset points", ha="left", va="bottom", fontsize=style.SIZE["small"],
                    color=style.INK, fontweight="bold", annotation_clip=False)
    # the pair of releases on the older assembly, which a join by gene id keeps the fewest genes of: alone, named
    assembly, older, newer = OLDER_PAIR
    years, least = _older_pair(src)
    D.mark(ax, years, least, "other", False, 3.1)
    ax.annotate(src.words("{aft:" + OLDER + ".least}†") + f" by gene id\non {assembly},\nreleases {older} to {newer}",
                (2.8, least), xytext=(2.0, -4.5), textcoords="offset points", ha="left", va="top",
                fontsize=style.SIZE["small"], color=style.INK, linespacing=1.05, annotation_clip=False)
    wrong = rows["symbol"]
    wrong_ax.plot([int(r["years"]) for r in wrong], [float(r["wrong_median"]) for r in wrong], color=style.HARM,
                  linewidth=0.9, zorder=4, solid_capstyle="round")
    for r in wrong:  # the join's own mark, in the hue of an answer on another gene
        D.mark(wrong_ax, int(r["years"]), float(r["wrong_median"]), "usual", False, 2.6, color=style.HARM)
    five = next(r for r in wrong if int(r["years"]) == 5)
    wrong_ax.annotate(src.words("{joins.symbol_wrong_share}", bare=""), (5, float(five["wrong_median"])),
                      xytext=(3.0, 3.5), textcoords="offset points", ha="left", va="bottom",
                      fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)
    # across the change of assembly, on the held-out lineages: the routes' marks side by side on the ground of an
    # assembly, each named with its share beside it, the words moved apart where two shares are near
    D.tinted(across, 0.0, KEPT[0], w_ac, KEPT[1] - KEPT[0], "assembly", "across the change of assembly", z=0)
    across.set_xlim(0.0, w_ac)
    across.set_xticks([])
    across.spines["left"].set_visible(False)
    across.tick_params(axis="y", left=False, labelleft=False)
    across.annotate("held-out lineages†", (w_ac / 2, KEPT[1]), xytext=(0, 2.0), textcoords="offset points",
                    ha="center", va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY,
                    annotation_clip=False)
    D.axis_title(fig, x_ac + w_ac / 2, main_bottom - 0.035, "across the change\nof assembly", linespacing=1.0,
                 transform=fig.dpi_scale_trans)
    shares = [float(src.after(f"{ACROSS_ROWS}.{route}").value) for route, *_ in ACROSS]
    heights = D.apart([share * per_point for share in shares], 6.2)
    first, step = 0.065, 0.07  # inches: the first column from the ground's left edge, and from it to the second
    words_at = first + step + 0.06
    for (route, kind, dated, words, column), share, at in zip(ACROSS, shares, heights):
        D.mark(across, first + step * column, share, kind, dated, 3.3 if kind != "careful" else 3.0)
        weight = "bold" if kind == "idtrack" else "normal"
        for x, text in ((words_at, src.words("{aft:" + ACROSS_ROWS + "." + route + "}")), (words_at + 0.215, words)):
            across.annotate(text, (x, share), xytext=(0, at - share * per_point), textcoords="offset points",
                            ha="left", va="center", fontsize=style.SIZE["small"], color=style.INK,
                            fontweight=weight, annotation_clip=False)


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


WALK = "a walk by hand of Ensembl’s gene history and of its events of transcripts and translations"
"""What the sheet's "both tiers" (`draw.TIERS`) is, said once, in panel c's note: the walk by hand reads the gene
history Ensembl records and, in its second tier, Ensembl's events of transcripts and translations, taking every gene
of the later release that such an event reaches (the successor by transcripts, IDTrack's vote of one gene, is
another rule)."""


def counted(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    y = D.heading(fig, "c", src.words(
        "joined by name, {valc:recount.within_symbol}% of\nmolecules reach the right gene;\nread by IDTrack, "
        "{valc:recount.within_idtrack}%",
        bare="joined by name, fewer molecules\nreach the right gene than read\nby IDTrack"), left, top)
    # why the bars draw what is missed while the numbers print what is right, and what the walk of both tiers is
    y = D.note(fig, D.wrap(fig, f"bars, the few missed; {D.TIERS[1]}, {WALK}", right - left - 0.16, "small",
                           vector=True), left + 0.16, y - 0.012, "small")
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
                columns={"value": (25.0, "on the\nright gene"), "harm": (49.0, "another\ngene")})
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
    joined to their own row, the share joined right printed under the head of panel c's numbers
    (`s6_expression.measured_twice`, the first panel of Supplementary Fig. 6); every number is a row of the table of
    analyses made after the opening."""
    y = D.heading(fig, "d", D.wrap(fig, src.words(
        "a second truth, expression: names join {aft:after.expression_twice.right.sym}†, IDTrack "
        "{aft:after.expression_twice.right.idtrack}†"), right - left - 0.17, "title", True, vector=True), left, top,
        D.wrap(fig, "GTEx’s samples, counted at two releases", right - left - 0.17, "note", vector=True))
    rows_top, rows_bottom = y - 0.2, bottom + 0.3
    try:
        s6_expression.measured_twice(fig, src, left + 0.1, right, rows_top, rows_bottom, labels=None, words=TWICE,
                                     xlabel="not joined to their own row", head="on the right gene†")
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


UPDATER = (s7_genesets.UPDATER[0], "Seurat’s updater", *s7_genesets.UPDATER[2:])
"""The updater of the panel's title, as the supplementary figure names it, in the panel's own short words."""
SETS = (s7_genesets.EXACT, UPDATER, s7_genesets.THIRD, s7_genesets.CALL)
"""The routes of panel e's gene sets, as the supplementary figure names them: exact matching, the updater of the
panel's title, a second updater that rewrites no approved symbol, and IDTrack."""
DECIDED = (UPDATER, s7_genesets.THIRD, s7_genesets.CALL)
"""The routes whose approved symbols answered with another gene the panel counts, on the symbols every route decides
(`s7_genesets.approved_rows`)."""
COLLECTION = "msigdb_6.0"
"""The collection of the gene sets, as the supplementary figure lists it with the year it was written."""
PITCH = 0.11
"""The height (inches) of a row of panel e."""


def repair(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """A symbol updater's own fault: one approved symbol the updater rewrites as another gene's, as two cards, one of
    those the title counts; on the approved symbols every route decides, those the updater, a second updater and
    IDTrack answer with another gene, each bar solid for the answers that carry another symbol and pale for those
    that carry the symbol asked on a second gene record (`s7_genesets.second_record`; the pale part is counted and
    named under the block), every number a row of the table of analyses made after the opening, marked † once at the
    block's head; and,
    of a collection of gene sets of 2017, the sets each route does not read back whole, with the sets that gain
    another gene (`s7_genesets.sets_read_back`, the panel of Supplementary Fig. 7 that draws every route)."""
    y = D.heading(fig, "e", D.wrap(fig, src.words(
        "Seurat’s updater would rewrite {knowledge.updater_swapped} of {knowledge.approved_symbols} approved "
        "symbols as other genes’", bare="Seurat’s updater would rewrite approved symbols as other genes’"),
        right - left - 0.17, "title", True, vector=True), left, top)
    w, h = right - left, y - bottom
    ax = blank(fig, left, bottom, w, h, xlim=(0, w), ylim=(0, h))
    try:
        case = _one(src, CHANGED, case="1", fold="open", updater="seurat_today")
        decided = s7_genesets.approved_rows(src, DECIDED)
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
    ax.text(x1 + cw + 0.08, cy + 0.03, src.words(f"one of the {{knowledge.updater_swapped}};\n"
                                          f"{{knowledge.case_gene_sets}} gene sets\nhold {was}", bare=""),
            fontsize=style.SIZE["small"], ha="left", va="center", color=style.SECONDARY, linespacing=1.1)
    # on the approved symbols every route decides: those each route answers with another gene
    label_w, column = 0.95, s7_genesets.COLUMN + 0.06
    rows_top = cy - 0.235
    rows_h = PITCH * (len(DECIDED) + 0.72)
    rows_ax = place(fig, left + label_w, bottom + rows_top - rows_h, w - label_w - column, rows_h)
    symbols = {int(r["n"]) for r in decided}
    if len(symbols) != 1:
        raise ValueError(f"the routes decide {sorted(symbols)} approved symbols, not the same ones")
    head = src.words("of the {aftn:" + s7_genesets.CENSUS_AFTER[s7_genesets.CALL[0]] + "} that every route "
                     "decides†")
    pale = [s7_genesets.approved_second_record(src, route[0], row) for route, row in zip(DECIDED, decided)]
    ys = D.rows(rows_ax, [D.Row(words, kind, None, int(row["harm"]) - second, dated=dated, bold=bold,
                                harm_text=s7_genesets.approved_count(src, route, row, mark=False),
                                head=head if k == 0 else None)
                          for k, ((route, words, kind, dated, bold), row, second)
                          in enumerate(zip(DECIDED, decided, pale))],
                limits=(0, 300), as_percent=False, axis=False, label_width=label_w * 72 - 2,
                columns={"harm": (s7_genesets.COLUMN * 72 - 4, "")})
    for yc, row, second in zip(ys, decided, pale):  # the answers that carry the symbol asked: the bar's pale part
        if second:
            s7_genesets.second_record(rows_ax, int(row["harm"]) - second, int(row["harm"]), yc - 0.16, 0.32)
    # the column's head on one line, over the block's own head
    rows_ax.annotate("another gene", (1, len(DECIDED) + 0.72), xycoords=("axes fraction", "data"),
                     xytext=(s7_genesets.COLUMN * 72 - 4, 2.5), textcoords="offset points", ha="right", va="bottom",
                     fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
    # the pale part named under the block, with its count where one route alone has one
    with_pale = [route[0] for route, second in zip(DECIDED, pale) if second]
    if with_pale:
        count = "{aftk:" + s7_genesets.SECOND_RECORD[with_pale[0]] + "}" if len(with_pale) == 1 else ""
        ax.text(w - 0.06 - 4 / 72, rows_top - rows_h - 0.01,
                src.words(f"pale, {count}: {s7_genesets.SAME_SYMBOL}" if count else
                          f"pale: {s7_genesets.SAME_SYMBOL}"),
                fontsize=style.SIZE["small"], ha="right", va="top", color=style.SECONDARY)
    # the gene sets of a collection of 2017: those a route does not read back whole, and those that gain another gene
    year = next(written for name, _, written in s7_genesets.LISTS if name == COLLECTION)
    try:
        sets = {int(r["sets"]) for r in s7_genesets.sets_rows(src, SETS)}
    except sources.Awaited:
        sets = set()
    of = f"of {D.count(sets.pop())} " if len(sets) == 1 else ""  # the sets every route's share is of
    s7_genesets.sets_read_back(fig, src, SETS, left, right, bottom + rows_top - rows_h - 0.26,
                               bottom + 0.3, label_w=label_w,
                               xlabel=f"{of}gene sets of {year}, not read back whole", keyed=True)


# ---- f: a list of names alone gets its gene ids back -------------------------------------------------------------

SHARED = "after.uc_lists.shared_references"
"""The rows of the table of analyses made after the opening that hold the census's shared references read with their
gene ids hidden: `<SHARED>.all.<route>.right_weighted`, the share of rows read right, each reference weighted by
the series that carry it, with its interval over references."""
SHARED_ANOTHER = SHARED + ".all.{route}.another_gene"
"""The row of the table of analyses made after the opening that counts a route's rows of the shared references put on
another gene, among every scored row of the references (its n)."""
DEPOSITS = (("updater_target", "our updater", "usual", False, None, "uc_lists.unread_updater_share",
             "built on HGNC’s file"),
            ("table_right_tiers", "the release’s file", "careful", True, "record",
             "uc_lists.unread_release_file_share", None),
            ("idtrack_selfdated", "IDTrack", "idtrack", True, "record", "uc_lists.unread_idtrack_share", None),
            ("idtrack_undated", "given no release", "idtrack", False, "record", None, None))
"""The routes of the deposits: the route as the pooled table names it, its words, its kind, whether it reads the
list at its date, what its answers rest on, the stated key of the rows it reads right, and a second line under its
words (the updater is one we built on the committee's file, no product of the committee)."""
LISTS = "results/experiments/sealed/uc_lists/derived/scores/{label}/table_sealed.tsv"
"""The deposits of `POOLED` one by one, route by route: the panel counts the deposits and their distinct gene lists
from it."""


DISTINCT = "after.uc_lists.distinct_lists.lists"
"""The row of the table of analyses made after the opening that counts the distinct gene lists of the deposits (lists
equal gene id for gene id in order, counted once): the panel's count must be its count."""


def _deposits(src: Sources) -> tuple[int, int]:
    """The held-out human deposits read by order, and their distinct gene lists: two deposits whose rows every route
    scores alike (the same rows, right, on another gene and missed by exact matching, route by route) carry one
    list."""
    scored: dict[str, set] = {}
    for r in src.table(LISTS, input="deposit_order", organism="homo_sapiens", fold="sealed"):
        scored.setdefault(r["content"], set()).add((r["route"], r["n"], r["right"], r["wrong"], r["at_issue_n"],
                                                    r["at_issue_right"]))
    deposits, lists = len(scored), len({frozenset(v) for v in scored.values()})
    stated = src.after(DISTINCT)
    if (lists, deposits) != (int(stated.k), int(stated.n)):
        raise ValueError(f"{lists} distinct lists of {deposits} deposits counted, {DISTINCT} states {stated.k} of "
                         f"{stated.n}")
    return deposits, lists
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
    held-out human deposits that exact matching misses (the deposits and their distinct gene lists counted over
    the block, `_deposits`), read right by each route (bars from zero, filled by what the answers rest on), with each
    route's rows on another gene in a column of their own, which counts among all the deposits' rows and says so at
    its head (`ROWS`): an updater built on the committee's file, the release's file through both tiers, IDTrack dating
    the list by its own names and IDTrack given no release. Second, the same test on the census's shared
    references with their gene ids hidden, named by the share of dated series that carry one of them: the share of
    rows read right, each reference weighted by the series that carry it, by exact matching and the same three routes
    (rows of the table of analyses made after the opening, marked † once, at the block's head); the column of the
    rows on another gene counts them there among every scored row of the references (`SHARED_ANOTHER`, its count
    of rows at the block's head), a dash where a route has no such row. Each block's orange bars are on a scale of
    their own. A row carries its interval where the
    interval is taken over at least `values.SMALL` units (`_interval`): the references' rows do, over the references;
    the deposits' rows, over the deposits, do not."""
    title = src.words("deposits of names alone get their gene ids back, and so do {aftk:" + SHARED +
                      ".references_tested}† shared references")
    y = D.heading(fig, "f", D.wrap(fig, title, right - left - 0.17, "title", True, vector=True), left, top)
    label_w, columns_w = 0.88, 0.97
    plot_bottom = bottom + 0.2
    ax = place(fig, left + label_w, plot_bottom, right - left - label_w - columns_w, y - plot_bottom - 0.17)
    items, harms, counted_in = [], [], set()
    try:
        deposits, lists = _deposits(src)
        for k, (route, label, kind, dated, rests, key, sub_) in enumerate(DEPOSITS):
            row = _one(src, POOLED, input="deposit_order", organism="homo_sapiens", fold="sealed", route=route)
            wrong = int(row["wrong"])
            harms.append((wrong, src.words(ANOTHER[route]) if route in ANOTHER else D.count(wrong)))
            text = src.words("{valk:" + key + "}") if key else D.count(int(row["at_issue_right"]))
            head = src.words(f"{V.WORDS[lists]} distinct gene lists; of {{valn:uc_lists.unread_idtrack_share}} "
                             "rows exact matching misses",
                             bare=f"{V.WORDS[lists]} distinct gene lists; rows exact matching misses")
            low, high = _interval(float(row["at_issue_lo"]), float(row["at_issue_hi"]), int(row["judged_units"]))
            counted_in.add(D.count(int(row["n"])))
            if int(row["judged_units"]) != deposits:
                raise ValueError(f"{route}: {row['judged_units']} deposits pooled, {deposits} in the deposits' table")
            items.append(D.Row(label, kind, float(row["at_issue_share"]), None, low, high, dated=dated, text=text,
                               bold=kind == "idtrack" and dated, rests=rests, head=head if k == 0 else None,
                               sub=sub_))
        of_all = src.words("{valn:" + ROWS + "}")
        if counted_in != {of_all}:
            raise ValueError(f"the deposits' routes count among {sorted(counted_in)} rows, the column's head says "
                             f"{of_all}")
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    references = int(src.after(SHARED + ".references_tested").value)
    upper = len(harms)  # the deposits' block; the references' block follows, its rows on another gene on their own n
    scored: dict[float, str] = {}  # the references' scored rows: their count, and a row that counts among them
    for k, (route, label, kind, dated, rests) in enumerate(REFERENCES):
        name = f"{SHARED}.all.{route}.right_weighted"
        after = src.after(name)
        low, high = _interval(after.low, after.high, references)
        another = SHARED_ANOTHER.format(route=route)
        if another in src.after_rows:
            row = src.after(another)
            scored.setdefault(row.n, another)
            harms.append((int(row.k), src.words("{aftk:" + another + "}")))
        else:
            harms.append((0, "–"))  # not counted: a dash, where an empty cell would read as none
        items.append(D.Row(label, kind, after.value, None, low, high, dated=dated,
                           text=src.words("{aft:" + name + "}"), bold=kind == "idtrack" and dated, rests=rests,
                           head=src.words("the references of {aft:" + SHARED + ".series_covered} of dated series, "
                                          "gene ids hidden†") if k == 0 else None))
    ys = D.rows(ax, items, limits=(0, 1), ticks=(0, 1), label_width=label_w * 72 - 2,
                columns={"value": (27.0, "read\nright")})
    whiskers(ax, items, ys)
    # over the first block's head, flush with it: the deposits and their distinct gene lists
    ax.annotate(f"{V.WORDS[deposits]} held-out human deposits,",
                (0, len(items) + 0.72 * 2), xytext=(-(label_w * 72 - 2), -1.5), textcoords="offset points", ha="left",
                va="bottom", fontsize=style.SIZE["note"], color=style.SECONDARY, annotation_clip=False)
    # the deposits' rows on another gene, among all their rows: a small orange bar on a scale of its own, and the
    # count; the references' rows the same, on a scale of their own, among their own scored rows
    if len(scored) > 1:
        raise ValueError(f"the references' routes count their rows on another gene among {sorted(scored)} rows")
    most = [max(w for w, _ in harms[:upper]) or 1, max(w for w, _ in harms[upper:]) or 1]
    ax.annotate(f"another\ngene, of all\n{of_all} rows", (1, len(items) + 0.72 * 2), xytext=(33.0, 2.5),
                textcoords="offset points", ha="left", va="bottom", fontsize=style.SIZE["small"],
                color=style.SECONDARY, annotation_clip=False, linespacing=1.0)
    if scored:  # the references' scored rows, on the line of their block's head, in the column
        ax.annotate(src.words("of {aftn:" + next(iter(scored.values())) + "}\nrows"), (1, ys[upper] + 0.8),
                    xytext=(33.0, 0), textcoords="offset points", ha="left", va="center",
                    fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False, linespacing=1.0)
    for k, (yc, (wrong, text)) in enumerate(zip(ys, harms)):
        length = 9.0 * wrong / most[k >= upper]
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
