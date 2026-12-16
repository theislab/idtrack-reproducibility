"""Figure 3 of the paper: the same reads counted twice show what names lose, what gene ids keep, and where even a
kept id is the wrong key; from names alone IDTrack gives the gene ids back.

- a, the drawing: the reads of one library counted at two releases, and three of its genes as loci, each with what a
  join by gene id, a join by name and IDTrack make of its molecules: one renamed, one given a new id, one whose id is
  kept while its molecules moved (`opening`; the stored cases of `paper.cases`, `cases_fig2.json`);
- b, two gene lists some years apart: the protein-coding genes each join keeps on one assembly, five and ten years
  apart, and across the change of assembly on the held-out lineages, so named on the sheet (`apart`);
- c, the sheet's centre: the recount. Each route's molecules on the right gene, in one library, over every human
  library and across the change of assembly, under the most that any relabeling can place (`counted`);
- d, the genes whose id is kept while their molecules moved: the molecules a walk of both tiers and IDTrack leave on
  another gene, the human libraries pooled, each library a pale tick, and the genes whose tie includes the gene
  that received their molecules (`kept`; the rows of Extended Data Fig. 4d);
- e, expression measured twice: the genes each route joins to their own row between two tables of the same samples
  counted at two releases (`twice`; the rows of Supplementary Fig. 2a);
- f, a list of names alone given its gene ids back: on the census's shared references with their gene ids hidden, and
  on the held-out human deposits of names alone, each with its rows on another gene, with and without a date
  (`table_back`);
- across the foot, what "both tiers" means (`GLOSS`), and the key of the routes' marks and of the orange of an
  answer on another gene (`marks_key`).

Sources: the experiments `record` (joins of every pair of human releases), `recount` (the standard: the same reads
counted again), `expression_twice` (the standard: the expression two tables share) and `uc_lists` (the standard: the
row's own gene id), docs/experiments; and the table of analyses made after the held-out half was opened.
"""
from __future__ import annotations

from pathlib import Path

from matplotlib.patches import Rectangle
from matplotlib.transforms import ScaledTranslation

from idtrack_reproducibility.paper import cases as C
from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper import values as V
from idtrack_reproducibility.paper.figures import blank, ed4_recount, place, s2_expression, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures import panels
from idtrack_reproducibility.paper.figures.panels import Sources
from idtrack_reproducibility.target import TARGET

__all__ = ["GLOSS", "HEADLINE", "HEIGHT", "ORANGE", "TIES", "apart", "counted", "draw", "gloss", "kept", "marks_key",
           "opening", "table_back", "twice"]

HEIGHT = 6.45
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
HEADLINE = ("The same reads counted twice show what names lose, what gene IDs keep, and where even a kept ID is the "
            "wrong key; from names alone IDTrack gives the gene IDs back.")
LEFT = style.MARGIN
RIGHT = style.WIDTH - style.MARGIN
INDENT = 0.16
"""Where a panel's title stands right of its letter (`draw.heading`)."""
WALK = D.TIERS[1]
"""The careful route of the recount and of the expression measured twice, as its rows name it ("both tiers"): a walk
by hand of Ensembl's gene history and then of its events of transcripts and translations, from the older release."""

SAFETY = "results/experiments/record/homo_sapiens/facts_{label}_joins_safety.tsv"
SAFETY_HELD = "results/experiments/sealed/record/homo_sapiens/facts_{label}_joins_safety_sealed.tsv"
INTERVALS = "results/experiments/recount/tables/{label}/intervals.tsv"
INTERVALS_HELD = "results/experiments/sealed/recount/tables/{label}/intervals_sealed.tsv"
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


def _title(fig, text: str, left: float, right: float) -> str:
    """A panel's title broken to the room right of its letter."""
    return D.wrap(fig, text, right - left - INDENT, "title", True, vector=True)


# ---- a: the drawing ---------------------------------------------------------------------------------------------

WHAT = {"renamed": ("renamed, same ID", "external"), "new_id": ("new ID, same name", "history"),
        "id_kept": ("ID kept, molecules moved", "event")}
"""What happened to a gene between the two releases, as its card says it: its words and the meaning of the hue of
its ground (a symbol is a name; a new id is a step of Ensembl's record; molecules under a kept id are on another
gene)."""
ROUTES = (("exact_id", "by gene ID", "other", False), ("exact_symbol", "by name", "usual", False),
          ("idtrack", "IDTrack", "idtrack", True))
"""The joins whose verdict stands under each locus: the stored case's route, its words, its kind, its fill (the
two keys a join can use, and IDTrack)."""
PER = 100
"""The molecules one bead of a pile stands for."""
VERDICT = 0.108
"""The pitch (inches) of a row of verdicts."""


def _locus(ax, case: dict, x0: float, x1: float, top: float, rows: tuple[float, float], verdict_ys) -> None:
    """One gene at the two releases between x0 and x1, on a card in the tint of what happened to it: its model at
    the older release (grey) with the library's molecules piled over it, the model at the newer release (black) of
    the gene that takes those molecules, what misleads a join in bold (the name that changed, the id that changed,
    the id that stayed on a model without molecules, drawn under the gene that took them with its name, in bold
    where the join by name answers that model: the release gives one name to both), and under them each join's
    verdict."""
    words, meaning = WHAT[case["kind"]]
    bottom = verdict_ys[-1] - 0.075
    D.tinted(ax, x0, bottom, x1 - x0, top - bottom, meaning, words, rounding=0.04, z=0)
    ax.text(x0 + 0.07, top - 0.04, words, fontsize=style.SIZE["label"], fontweight="bold", ha="left", va="top",
            color=style.INK)
    takes = {g["gene"]: g["molecules"] for g in case["goes_to"]}
    later = [m for m in case["b"] if takes.get(m["gene"], 0)]
    if len(later) != 1:
        raise ValueError("the drawing shows a gene whose molecules go to one gene at the newer release")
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
        ax.text(left, y + 0.05, model["name"], fontsize=style.SIZE["tick"],
                fontweight="bold" if name_bold else "normal", ha="left", va="bottom", color=style.INK)
        ax.text(right, y + 0.05, model["gene"], fontsize=style.SIZE["small"], ha="right", va="bottom",
                color=style.INK if id_bold else style.SECONDARY, fontweight="bold" if id_bold else "normal")
        centre = min(max((ends[0] + ends[1]) / 2, left + 0.48), right - 0.48)
        D.molecules(ax, centre, y + 0.185, n, PER, columns=20)

    renamed, new_id = b["name"] != a["name"], b["gene"] != a["gene"]
    one(a, rows[0], case["molecules"], style.MUTED, renamed, new_id)
    one(b, rows[1], takes[b["gene"]], style.INK, renamed, new_id and not stayed)
    for model in stayed:  # the id that stayed: its model at the newer release, which holds none of the molecules
        if takes.get(model["gene"], 0):
            raise ValueError("the drawing shows a kept id whose model holds none of the molecules")
        y = rows[1] - 0.095
        D.gene_model(ax, left, right, y, model["start"], model["end"], model["exons"], model["strand"], span,
                     color=style.INK, height=3.4)
        named = case["routes"]["exact_symbol"]["answer"] == model["gene"]  # the join by name answers this model
        ax.text(left, y - 0.1, model["name"], fontsize=style.SIZE["tick"], ha="left", va="center_baseline",
                color=style.INK, fontweight="bold" if named else "normal")
        ax.text(right, y - 0.1, model["gene"], fontsize=style.SIZE["small"], ha="right", va="center_baseline",
                color=style.INK, fontweight="bold")
    for (route, _, _, _), y in zip(ROUTES, verdict_ys):
        v = case["routes"][route]
        x = x0 + 0.12
        if v["verdict"] == "right":
            D.verdict(ax, "right", x, y, size=5.0)
            text = "right"
        elif v["another_gene"]:
            D.verdict(ax, "another", x, y, size=5.0)
            text = "another gene"
        elif ";" in (v["answer"] or ""):  # several genes: a tie, which names the molecules' gene beside the kept id
            D.tied(ax, x - 0.03, y - 0.03, 0.06, 0.06)
            text = "a marked tie"
        else:
            D.verdict(ax, "lost", x, y, size=5.4)
            text = "lost"
        ax.text(x + 0.08, y, text, fontsize=style.SIZE["tick"], ha="left", va="center_baseline", color=style.INK,
                fontweight="bold" if v["verdict"] != "right" else "normal")


def opening(fig, src: Sources, top: float, bottom: float) -> None:
    """The drawing: the same reads of one library counted against two releases of the annotation, and three of its
    genes drawn at both releases with their molecules (one renamed, one given a new id, one whose id is kept while
    its molecules moved to another gene), with what each join makes of those molecules (`paper.cases`, read from the
    experiment `recount`)."""
    y = D.heading(fig, "a", "counted from the same reads at two releases, each join fails on a different gene", LEFT,
                  top)
    height = y - 0.03 - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, height, xlim=(0, style.WIDTH), ylim=(0, height))
    cases = C.load("fig2")
    if cases is None:
        D.awaiting(ax, "the cases of the illustrations (idtrack-repro paper cases)", frame=False)
        return
    loci = cases["loci"]
    shown = [c for c in loci["cases"] if c["kind"] in WHAT]
    a, b = loci["a"], loci["b"]
    years, _, _ = D.release_context("homo_sapiens", [a, b])
    top_y = height - 0.005
    rows = (top_y - 0.43, top_y - 0.75)
    verdict_ys = [top_y - 1.085 - k * VERDICT for k in range(len(ROUTES))]
    margin, gap = 1.1, 0.06
    width = (RIGHT - margin - gap * (len(shown) - 1)) / len(shown)
    # the left column: what a bead is, the same reads counted at each release, and the joins, named once
    scale = ax.text(margin - 0.08, top_y - 0.09, f"{PER} molecules", fontsize=style.SIZE["small"], ha="right",
                    va="center_baseline", color=style.SECONDARY)
    D.molecules(ax, margin - 0.08 - D.text_width(scale) - 0.05, top_y - 0.07, PER, PER)
    middle = (rows[0] + rows[1]) / 2 + 0.09
    panels.reads(ax, 0.24, middle)
    ax.text(0.24, middle - 0.07, "the same\nreads", fontsize=style.SIZE["small"], ha="center", va="top",
            color=style.SECONDARY, linespacing=1.0)
    for release, y_row in ((a, rows[0]), (b, rows[1])):
        label_y = y_row + 0.14
        ax.annotate("", (0.5, label_y - 0.02), (0.43, middle + (0.04 if y_row == rows[0] else -0.04)),
                    arrowprops={"arrowstyle": "-|>", "color": style.SECONDARY, "lw": style.LINE,
                                "mutation_scale": 4.5, "shrinkA": 0, "shrinkB": 0})
        ax.text(margin - 0.08, label_y, f"release {release}", fontsize=style.SIZE["tick"], ha="right",
                va="center", color=style.INK, fontweight="bold")
        ax.text(margin - 0.08, label_y - 0.105, f"{years[release]}", fontsize=style.SIZE["small"], ha="right",
                va="center", color=style.SECONDARY)
    for (_, words, kind, dated), y_v in zip(ROUTES, verdict_ys):
        ax.text(margin - 0.17, y_v, words, fontsize=style.SIZE["tick"], ha="right", va="center_baseline",
                color=style.INK, fontweight="bold" if kind == "idtrack" else "normal")
        D.mark(ax, margin - 0.1, y_v, kind, dated, 3.2)
    for k, case in enumerate(shown):
        x0 = margin + k * (width + gap)
        _locus(ax, case, x0, x0 + width, top_y, rows, verdict_ys)


# ---- b: two gene lists some years apart -------------------------------------------------------------------------

SERIES = (("symbol", "usual", False, 0.0), ("id", "other", False, -1.9), ("idtrack", "idtrack", True, 1.9))
"""The joins of panel b on one assembly: the route as the record's tables name it, its kind, its fill and the points
its marks stand left or right of their place: the join by name the usual route's open diamond, the join by gene id the
open triangle, IDTrack, given the release of each list, a filled circle; the two last keep nearly the same share, so
their marks stand side by side."""
KEPT = (0.78, 1.0)
"""The ends of panel b's axis of the genes kept: it starts above zero, and says so with a break."""
ACROSS = (("idtrack", "idtrack", True, "IDTrack", 1.9), ("release_aware", "careful", True, "gene history", -1.9),
          ("id", "other", False, "by gene ID", 0.0), ("symbol", "usual", False, "by name", 0.0))
"""Across the change of assembly, on the held-out lineages of the pairs IDTrack was asked: the route as the rows
`after.joins.across_sealed.<route>` of the table of analyses made after the opening name it, its kind, its fill, its
words and the points its mark stands beside its place. IDTrack's share is what it keeps by Ensembl's gene history, by
the successor by transcripts and by the identical place."""
ACROSS_ROWS = "after.joins.across_sealed"


def apart(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The share of protein-coding genes a join keeps, on one axis that starts above zero (broken): on one assembly,
    five and ten years apart, each route a line with its marks, the two shares of the title over their marks; and,
    set apart at the right, across the change of assembly on the held-out lineages (rows of the table of analyses
    made after the opening), each route's mark with its share and its name, which
    name the marks of the whole panel, under the words that name that population. The genes a join by name puts in
    another gene's row five years apart are three lines of words beside the orange of another gene."""
    try:
        rows = {}
        for route, _, _, _ in SERIES:
            found = src.table(SAFETY_HELD if route == "idtrack" else SAFETY, gene_set="protein_coding", fold="both",
                              route=route)
            rows[route] = sorted(found, key=lambda r: int(r["years"]))
        awaited = None
    except sources.Awaited as e:
        awaited = e.what
    first = f"{int(rows['symbol'][0]['years'])} years" if awaited is None else "some years"  # the title's distance
    y = D.heading(fig, "b", _title(fig, src.words(
        first + " apart, gene IDs keep {joins.id_kept_share} of protein-coding genes, names "
        "{joins.symbol_kept_share}",
        bare=first + " apart, gene IDs keep more protein-coding genes than names"), left, right), left, top)
    x_in, plot_w = left + 0.42, 0.76
    plot_bottom, plot_top = bottom + 0.36, y - 0.14
    ax = place(fig, x_in, plot_bottom, plot_w, plot_top - plot_bottom)
    ax.set_ylim(*KEPT)
    ax.set_xlim(-0.4, 2.3)
    style.quiet(ax)
    ax.set_yticks([0.8, 0.9, 1.0])
    ax.set_yticklabels([D.percent(t) for t in (0.8, 0.9, 1.0)])
    ax.set_ylabel("genes kept", labelpad=1.5)
    ax.spines["bottom"].set_bounds(-0.4, 1.4)
    D.break_mark(ax, -0.4, KEPT[0] + 0.004)
    if awaited is not None:
        ax.set_xticks([])
        D.awaiting(ax, awaited)
        return
    years = [int(r["years"]) for r in rows["symbol"]]
    at_x = {year: float(k) for k, year in enumerate(years)}
    across_x = len(years) - 0.1
    ax.set_xticks([*at_x.values()])
    ax.set_xticklabels([str(year) for year in years])
    D.axis_title(fig, x_in + plot_w * (0.4 + (len(years) - 1) / 2) / 2.7, plot_bottom - 0.14,
                 "years apart,\none assembly", linespacing=1.0, transform=fig.dpi_scale_trans)
    D.axis_title(fig, x_in + plot_w * (0.4 + across_x) / 2.7 + 0.12, plot_bottom - 0.035,
                 "across assemblies,\nheld-out lineages",
                 linespacing=1.0, transform=fig.dpi_scale_trans, ha="left")
    # on one assembly: each route a line through its years
    for route, kind, dated, aside in SERIES:
        at = ax.transData + ScaledTranslation(aside / 72, 0, fig.dpi_scale_trans)
        xs, ys = [at_x[int(r["years"])] for r in rows[route]], [float(r["kept_median"]) for r in rows[route]]
        ax.plot(xs, ys, color=style.ROUTE_GREY[kind], linewidth=style.THREAD["focus"], zorder=3,
                solid_capstyle="round", transform=at)
        for x, share in zip(xs, ys):
            ax.plot([x], [share], marker=style.MARKS[kind], markersize=3.3 + 1.1, linestyle="none", zorder=5,
                    markerfacecolor=style.PAPER, markeredgecolor="none", transform=at)
            D.mark(ax, x, share, kind, dated, 3.3, transform=at)
    for route, key_, dy, va in (("id", "joins.id_kept_share", -4.0, "top"), ("symbol", "joins.symbol_kept_share",
                                                                             -4.5, "top")):
        five = rows[route][0]  # each share the title names, under its own mark
        ax.annotate(src.words("{" + key_ + "}", bare=""), (at_x[int(five["years"])], float(five["kept_median"])),
                    xytext=(-5.0, dy), textcoords="offset points", ha="left", va=va, fontsize=style.SIZE["small"],
                    color=style.INK, fontweight="bold", annotation_clip=False)
    # the genes a join by name puts in another gene's row, five years apart: the orange of another gene and its words
    wrong = src.words("{joins.symbol_wrong_share}", bare="")
    if wrong:
        D.verdict(ax, "another", -0.22, 0.832, size=4.6)
        ax.text(-0.07, 0.832, f"{wrong} in\nanother\ngene’s row", fontsize=style.SIZE["small"], ha="left",
                va="center", color=style.INK, linespacing=1.18)
    # across the change of assembly, on the held-out lineages: each route's mark, its share and its name
    per_point = 72 * (plot_top - plot_bottom) / (KEPT[1] - KEPT[0])  # points of the page to one share of the axis
    shares = [float(src.after(f"{ACROSS_ROWS}.{route}").value) for route, *_ in ACROSS]
    heights = D.apart([share * per_point for share in shares], 7.6)
    D.knot(ax, "assembly", across_x, KEPT[0], size=4.4)
    for (route, kind, dated, words, aside), share, at in zip(ACROSS, shares, heights):
        D.mark(ax, across_x, share, kind, dated, 3.4 if kind != "careful" else 3.1,
               transform=ax.transData + ScaledTranslation(aside / 72, 0, fig.dpi_scale_trans))
        weight = "bold" if kind == "idtrack" else "normal"
        value = ax.annotate(src.words("{aft:" + ACROSS_ROWS + "." + route + "}"), (across_x, share),
                            xytext=(7.5, at - share * per_point), textcoords="offset points", ha="left", va="center",
                            fontsize=style.SIZE["small"], color=style.INK, fontweight=weight, annotation_clip=False)
        ax.annotate(words, (across_x, share), xytext=(7.5 + D.text_width(value) * 72 + 2.5, at - share * per_point),
                    textcoords="offset points", ha="left", va="center", fontsize=style.SIZE["small"],
                    color=style.INK, fontweight=weight, annotation_clip=False)


# ---- c: the same reads, counted again ---------------------------------------------------------------------------

def _recount_row(src: Sources, path: str, library: str, a: str, route: str) -> dict[str, str]:
    return _one(src, path, library=library, rule="exon50", a=a, b=str(TARGET), fold="sealed", part="main",
                route=route)


RIGHT_GENE = (0.966, 0.994)
"""The ends of panel c's axis of the molecules on the right gene: it starts above zero, and says so with a break."""


def counted(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The recount: each route's molecules on the right gene, its mark on an axis that starts above zero (broken)
    with its interval, the share printed in a column of its own and the molecules on another gene in a second one;
    over the rows of the one library, the most that any relabeling of the rows can place, as a dashed line. Under
    them the careful route and IDTrack over every human library, within one assembly and across its change."""
    y = D.heading(fig, "c", _title(fig, src.words(
        "by name, {valc:recount.within_symbol}% of molecules reach the right gene; by IDTrack, "
        "{valc:recount.within_idtrack}% of a possible {valc:recount.within_best}%",
        bare="joined by name, fewer molecules reach the right gene than by IDTrack, which places nearly all that "
        "any relabeling can"), left, right), left, top)
    label_w, columns_w = 1.14, 0.9
    ax = place(fig, left + label_w, bottom + 0.3, right - left - label_w - columns_w, y - bottom - 0.56)
    pilot = (("exact_symbol", "by name", "usual", False, "recount.within_symbol", None),
             ("exact_id", "by gene ID", "other", False, "recount.within_exact_id", None),
             ("release_aware_tiers", WALK, "careful", True, "recount.within_record_tiers",
              "recount.within_record_another_gene"),
             (_idtrack(), "IDTrack", "idtrack", True, "recount.within_idtrack", "recount.within_another_gene"))
    pooled = (("93", WALK, "careful", "recount.pooled.within_record_tiers", "every human library"),
              ("93", "IDTrack", "idtrack", "recount.pooled.within_idtrack", None),
              ("75", WALK, "careful", "recount.pooled.across_record_tiers", "across assemblies"),
              ("75", "IDTrack", "idtrack", "recount.pooled.across_idtrack", None))

    def row_of(row, words, kind, dated, key, head, harm_key=None) -> D.Row:
        """A route's row: its mark at the molecules on the right gene with their interval, the share printed (the
        stated key) and beside it the share on another gene."""
        share, another = float(row["right_share"]), float(row["another_gene_share"])
        return D.Row(words, kind, share, None, float(row["right_share_low"]), float(row["right_share_high"]),
                     dated=dated, text=src.words("{valc:" + key + "}%", bare=D.percent(share, 2)),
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
    ys = D.rows(ax, items, limits=RIGHT_GENE, ticks=(0.97, 0.98, 0.99), zero=False, label_width=label_w * 72 - 2,
                columns={"value": (30.0, "the right\ngene"), "harm": (61.0, "another\ngene")},
                xlabel="molecules on the right gene")
    ax.xaxis.labelpad = 1.5
    # the most any relabeling places, over the rows of the one library, named at its head
    ceiling = float(best["right_share"])
    ax.plot([ceiling, ceiling], [ys[len(pilot) - 1] - 0.5, ys[0] + 0.5], color=style.SECONDARY, linewidth=style.LINE,
            zorder=5, dashes=(2.0, 1.6))
    ax.annotate(src.words("best possible, {valc:recount.within_best}%", bare="best possible"),
                (ceiling, ys[0] + 0.56), xytext=(3.0, 0), textcoords="offset points", ha="right", va="bottom",
                fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)


# ---- d: a kept id whose molecules moved --------------------------------------------------------------------------

KEPT_ID = "after.recount.libraries_kept_id_every_gene"
"""The rows of the table of analyses made after the opening on the genes of the human libraries whose id the later
release keeps while their molecules moved to another gene: `<KEPT_ID>.record_molecules_another_gene` and
`<KEPT_ID>.idtrack_molecules_another_gene`, the share of such molecules that the walk of both tiers and IDTrack leave
on another gene, the libraries pooled."""
TIES = "after.recount.libraries_kept_id.idtrack.tie_with_gene"
"""The row of the table of analyses made after the opening that counts, of the genes of the human libraries whose ID
is kept while their molecules moved, those that IDTrack answers with a tie that includes the gene that received the
molecules: panel d's line under its title."""
KEPT_ROUTES = (("release_aware_tiers", WALK, "careful", "record"), ("idtrack", "IDTrack", "idtrack", "idtrack"))
"""The routes of panel d: the recount's route, its words, its kind, and its name in the rows `KEPT_ID`."""


def kept(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Where an id is kept while its molecules moved: the share of such molecules each route leaves on another gene (the
    kept id), over the human libraries pooled: a bar in the orange of another gene on its track, the route's mark at its
    end and the share beside it (a row of the table of analyses made after the opening), and each library a pale tick
    across the bar (the rows of Extended Data Fig. 4d, which prints them with mouse). Under the title, the genes of
    this kind that a library detects whose tie of IDTrack includes the gene that received their molecules (`TIES`)."""
    names = {route: f"{KEPT_ID}.{name}_molecules_another_gene" for route, _, _, name in KEPT_ROUTES}
    y = D.heading(fig, "d", _title(fig, src.words(
        "where an ID is kept but its molecules moved, both tiers misplace {aft:" + names["release_aware_tiers"] +
        "}, IDTrack {aft:" + names["idtrack"] + "}"),
        left, right), left, top, src.words("{aftk:" + TIES + "} of {aftn:" + TIES + "} tied with the receiving gene"))
    x0, plot_bottom = left + INDENT, bottom + 0.42
    ax = place(fig, x0, plot_bottom, right - x0 - 0.03, min(0.56, y - plot_bottom - 0.06))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, len(KEPT_ROUTES))
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    ax.set_xticks([0, 0.5, 1])
    ax.set_xticklabels([D.percent(t) for t in (0, 0.5, 1)])
    style.quiet(ax)
    try:
        pool = ed4_recount._shares(src, "all_homo_sapiens", part="kept_id_moved")
        each = [ed4_recount._shares(src, lib, part="kept_id_moved") for lib in ed4_recount.HUMAN]
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    ax.set_xlabel(f"molecules on another gene\n(ticks: {len(each)} human libraries)", labelpad=1.5,
                  linespacing=1.1)
    for k, (route, words, kind, _) in enumerate(KEPT_ROUTES):
        yc = len(KEPT_ROUTES) - k - 0.5
        share = float(src.after(names[route]).value)
        pooled = float(pool[(route, ed4_recount.KEPT)]["another_gene_share"])
        if abs(share - pooled) > 5e-4:
            raise ValueError(f"{names[route]} is {share}, the pooled libraries' row {pooled}")
        low, high = yc - 0.36, yc - 0.12
        ax.add_patch(Rectangle((0, low), 1, high - low, facecolor=style.LANE, edgecolor="none", zorder=1))
        ax.add_patch(Rectangle((0, low), share, high - low, facecolor=style.HARM, edgecolor="none", zorder=2))
        for got in each:  # each library: a tick across the bar
            v = float(got[(route, ed4_recount.KEPT)]["another_gene_share"])
            ax.plot([v, v], [low - 0.04, high + 0.04], color=style.PAPER, linewidth=1.5, zorder=3,
                    solid_capstyle="butt")
            ax.plot([v, v], [low - 0.04, high + 0.04], color=style.INK, linewidth=0.5, zorder=4,
                    solid_capstyle="butt")
        bold = "bold" if kind == "idtrack" else "normal"
        D.mark(ax, 0, yc + 0.22, kind, True, 3.4, transform=ax.transData + ScaledTranslation(3.0 / 72, 0,
                                                                                         fig.dpi_scale_trans))
        ax.annotate(words, (0, yc + 0.22), xytext=(8.5, 0), textcoords="offset points", ha="left", va="center",
                    fontsize=style.SIZE["label"], color=style.INK, fontweight=bold, annotation_clip=False)
        ax.annotate(src.words("{aft:" + names[route] + "}"), (1, yc + 0.22), xytext=(0, 0),
                    textcoords="offset points", ha="right", va="center", fontsize=style.SIZE["label"],
                    color=style.INK, fontweight=bold, annotation_clip=False)


# ---- e: expression measured twice --------------------------------------------------------------------------------

TWICE = {"sym": "by name", "id": "by gene ID", "recipe": "gene ID, else name", "walk_tiers": WALK,
         "idtrack": "IDTrack"}
"""The routes of panel e in its own words (the routes and their marks are `s2_expression.ROUTES`): the join by name,
by gene id, the two sources tried in turn (the gene id, else the name after HGNC's updater), the walk of both tiers
and IDTrack given both releases."""
OWN_ROW = (0.6, 1.0)
"""The ends of panel e's axis of the genes joined to their own row: it starts above zero, and says so with a
break."""


def twice(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Expression measured twice: the samples of one consortium counted at two releases give each gene of the earlier
    table its own row in the later one by the expression they share. Each route's mark at the share of genes it joins
    to their own row, on an axis that starts above zero (broken), with the share printed beside it; every number is a
    row of the table of analyses made after the opening."""
    y = D.heading(fig, "e", _title(fig, src.words(
        "GTEx, counted at two releases: names join {aft:after.expression_twice.right.sym} of genes to their own row, "
        "IDTrack {aft:after.expression_twice.right.idtrack}"), left, right), left, top)
    label_w, columns_w = 1.14, 0.42
    ax = place(fig, left + label_w, bottom + 0.3, right - left - label_w - columns_w, y - bottom - 0.36)
    ax.set_yticks([])
    try:
        rates = s2_expression._rates(src)
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    items = []
    for route, kind, dated, _, _ in s2_expression.ROUTES:
        row, name = rates[(route, "all", "all")], f"after.expression_twice.right.{route}"
        after = src.after(name)
        if int(row["right"]) != after.k or int(row["decided"]) != after.n:
            raise ValueError(f"{route}: the table drawn is not the one the table of analyses states")
        items.append(D.Row(TWICE[route], kind, after.value, None, after.low, after.high, dated=dated,
                           text=src.words("{aft:" + name + "}"), bold=kind == "idtrack"))
    D.rows(ax, items, limits=OWN_ROW, ticks=(0.7, 0.8, 0.9, 1.0), zero=False, label_width=label_w * 72 - 2,
           columns={"value": (value_at := columns_w * 72 - 2, "")}, xlabel="genes joined to their own row")
    ax.xaxis.labelpad = 1.5
    del value_at


# ---- f: a list of names alone gets its gene ids back -------------------------------------------------------------

SHARED = "after.uc_lists.shared_references"
"""The rows of the table of analyses made after the opening on the census's shared references matched with their
gene ids hidden: `<SHARED>.all.<route>.right_weighted`, the share of rows given their own gene id, each reference
weighted by the series that carry it, with its interval over references; `<SHARED>.all.<route>.another_gene`, the
route's rows put on another gene, among every scored row of the references (its n)."""
REFERENCES = (("exact_target", "exact matching", "usual", False, None),
              ("table_right_tiers", "reference’s file", "careful", True, "record"),
              ("idtrack_selfdated", "IDTrack", "idtrack", True, "record"),
              ("idtrack_undated", "given no release", "idtrack", False, "record"))
"""The routes of the shared references: the route as the rows name it, its words, its kind, whether it is given the
list's date (IDTrack: dates the list from its own names), and what its answers rest on."""
DEPOSITS = (("updater_target", "HGNC-based updater", "usual", False, None, "uc_lists.unread_updater_share", None),
            ("table_right_tiers", "reference’s file", "careful", True, "record",
             "uc_lists.unread_release_file_share", "{uc_lists.release_file_another_human}"),
            ("idtrack_selfdated", "IDTrack", "idtrack", True, "record", "uc_lists.unread_idtrack_share",
             "{uc_lists.idtrack_another_human}"),
            ("idtrack_undated", "given no release", "idtrack", False, "record", None,
             "{aftk:after.uc_lists.rows.human.idtrack_undated.wrong}"))
"""The routes of the deposits: the route as the pooled table names it, its words, its kind, whether it is given the
list's date, what its answers rest on, the stated key of the rows it gives their gene id, and its rows on another
gene as the paper states them (a stated key, or a row of the table of analyses made after the opening; None: the
count of the pooled table)."""
LISTS = "results/experiments/sealed/uc_lists/derived/scores/{label}/table_sealed.tsv"
"""The deposits of `POOLED` one by one, route by route: the panel counts the deposits and their distinct gene lists
from it."""
DISTINCT = "after.uc_lists.distinct_lists.lists"
"""The row of the table of analyses made after the opening that counts the distinct gene lists of the deposits (lists
equal gene id for gene id in order, counted once): the panel's count must be its count."""
ROWS = "uc_lists.table_idtrack_dated_share"
"""The stated key whose n is every row of the held-out human deposits: the rows among which the column of rows on
another gene counts."""
ANOTHER = 1.02
"""The room (inches) of the deposits' rows on another gene, from the 36 points that part it from the column of values
to the sheet's edge: the orange bar, its count, the bracket of IDTrack's two rows and its words."""


def _deposits(src: Sources) -> tuple[int, int]:
    """The held-out human deposits matched by order, and their distinct gene lists: two deposits whose rows every
    route scores alike (the same rows, right, on another gene and missed by exact matching, route by route) carry one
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


def _interval(low: float, high: float, units: int) -> tuple[float | None, float | None]:
    """A row's interval where it is taken over at least `values.SMALL` units; over fewer, none is drawn."""
    return (low, high) if units >= V.SMALL else (None, None)


def whiskers(ax, items, ys) -> None:
    """Every row's whisker (`draw.rows`) drawn again with a white edge under it, so that it shows on a blue bar as
    on the pale track."""
    for r, yc in zip(items, ys):
        if r.low is None or r.high is None:
            continue
        ax.plot([r.low, r.high], [yc + 0.10] * 2, color=style.PAPER, linewidth=1.7, zorder=3.6,
                solid_capstyle="butt")
        for end in (r.low, r.high):
            ax.plot([end, end], [yc + 0.0, yc + 0.2], color=style.PAPER, linewidth=1.5, zorder=3.6,
                    solid_capstyle="butt")


def _block(fig, box, items, head: str, value_head: str, label_w: float):
    """One block of panel f in `box` (left, bottom, width, height of its bars, inches): the routes as rows
    (`draw.rows`: a bar from zero on its track, filled by what the answers rest on, its interval where it has one,
    its value in a column), and `head` over them, flush left. Returns the axis and the rows' heights."""
    ax = place(fig, *box)
    ys = D.rows(ax, items, limits=(0, 1), ticks=(0, 1), label_width=label_w * 72 - 2, axis=False,
                columns={"value": (30.0, value_head)})
    whiskers(ax, items, ys)
    ax.annotate(head, (0, len(items)), xytext=(-(label_w * 72 - 2), 17.5), textcoords="offset points", ha="left",
                va="bottom", fontsize=style.SIZE["note"], color=style.SECONDARY, annotation_clip=False,
                linespacing=1.1)
    return ax, ys


def table_back(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """A list of names alone, given its gene ids back, in two blocks side by side, each the routes as rows with the rows
    given their own gene id as a bar from zero. Left, the census's shared references with their gene ids hidden: the
    share of rows, each reference weighted by the series that carry it, with its interval over references, by exact
    matching, the reference's file through both tiers, IDTrack dating each list from its own names and IDTrack given no
    release (rows of the table of analyses made after the opening). Right, the held-out human deposits of names alone
    (the deposits and their distinct gene lists counted in the block's head, `_deposits`): of the rows that exact
    matching misses, those each route gives their gene id (an updater built on HGNC's file in the place of exact
    matching), and in a column of their own, among all the deposits' rows, those it puts on another gene, as a bar in
    the orange of another gene with its count; the two rows of IDTrack are joined by a bracket that says what parts
    them, the dating of the list (the count without a date is a row of the table of analyses made after the opening)."""
    y = D.heading(fig, "f", _title(fig, src.words(
        "names alone: IDTrack gives {aft:" + SHARED + ".all.idtrack_selfdated.right_weighted} of rows their gene "
        "ID, exact matching {aft:" + SHARED + ".all.exact_target.right_weighted}"), left, right), left, top)
    label_w, label_w2, value_w = 0.97, 1.08, 0.46  # the room of each block's labels: the second names an updater
    bar_w, bar_w2 = 0.5, 0.4
    plot_bottom, rows_h = bottom + 0.02, 4 * 0.125
    # ---- the census's shared references, their gene ids hidden
    references = int(src.after(SHARED + ".references_tested").value)
    items = []
    for route, label, kind, dated, rests in REFERENCES:
        name = f"{SHARED}.all.{route}.right_weighted"
        after = src.after(name)
        low, high = _interval(after.low, after.high, references)
        items.append(D.Row(label, kind, after.value, None, low, high, dated=dated,
                           text=src.words("{aft:" + name + "}"), bold=kind == "idtrack" and dated, rests=rests))
    head = src.words("{aftk:" + SHARED + ".references_tested} shared references of {aft:" + SHARED +
                     ".series_covered}\nof dated series, gene IDs hidden")
    _block(fig, (left + label_w, plot_bottom, bar_w, rows_h), items, head, "gene ID\nright", label_w)
    # ---- the held-out human deposits of names alone
    box = (right - ANOTHER - 0.5 - bar_w2, plot_bottom, bar_w2, rows_h)
    items, harms, counted_in = [], [], set()
    try:
        deposits, lists = _deposits(src)
        for route, label, kind, dated, rests, key, another in DEPOSITS:
            row = _one(src, POOLED, input="deposit_order", organism="homo_sapiens", fold="sealed", route=route)
            wrong = int(row["wrong"])
            harms.append((wrong, src.words(another, bare=D.count(wrong)) if another else D.count(wrong)))
            text = src.words("{valk:" + key + "}", bare="") if key else D.count(int(row["at_issue_right"]))
            counted_in.add(D.count(int(row["n"])))
            if int(row["judged_units"]) != deposits:
                raise ValueError(f"{route}: {row['judged_units']} deposits pooled, {deposits} in the deposits' table")
            low, high = _interval(float(row["at_issue_lo"]), float(row["at_issue_hi"]), int(row["judged_units"]))
            items.append(D.Row(label, kind, float(row["at_issue_share"]), None, low, high, dated=dated, text=text,
                               bold=kind == "idtrack" and dated, rests=rests))
        of_all = src.words("{valn:" + ROWS + "}", bare="")
        if of_all and counted_in != {of_all}:
            raise ValueError(f"the deposits' routes count among {sorted(counted_in)} rows, the column's head says "
                             f"{of_all}")
    except sources.Awaited as e:
        D.awaiting(place(fig, *box), e.what)
        return
    head = src.words(f"{deposits} held-out deposits, {lists} gene lists:\nthe "
                     "{valn:uc_lists.unread_idtrack_share} rows that exact matching misses",
                     bare=f"{deposits} held-out deposits, {lists} gene lists:\nthe rows that exact matching misses")
    ax, ys = _block(fig, box, items, head, "gene ID\nright", label_w2)
    # the rows on another gene, among all the deposits' rows: a bar on a scale of its own, and the count
    at = 36.0
    ax.annotate(f"another gene,\nof {next(iter(counted_in))}", (1, len(items)), xytext=(at, 2.5),
                textcoords="offset points", ha="left", va="bottom", fontsize=style.SIZE["small"],
                color=style.SECONDARY, annotation_clip=False, linespacing=1.0)
    most = max(count for count, _ in harms) or 1
    ends = []
    for yc, (count, words) in zip(ys, harms):
        length = max(12.0 * count / most, 0.8) if count else 0.0
        if count:
            ax.add_patch(Rectangle((at, -1.7), length, 3.4, transform=D._points(ax, 1, yc), facecolor=style.HARM,
                                   edgecolor="none", zorder=3, clip_on=False))
        t = ax.annotate(words, (1, yc), xytext=(at + length + (1.8 if count else 0.0), 0),
                        textcoords="offset points", ha="left", va="center", fontsize=style.SIZE["tick"],
                        color=style.INK, annotation_clip=False)
        ends.append(at + length + 1.8 + D.text_width(t) * 72)
    # what parts IDTrack's two rows: the dating of the list, on a bracket right of their counts
    dated = [k for k, (route, *_) in enumerate(DEPOSITS) if route.startswith("idtrack")]
    if len(dated) == 2:
        unit = (ax.transData.transform((0, 1))[1] - ax.transData.transform((0, 0))[1]) * 72 / fig.dpi
        edge = max(ends[k] for k in dated) + 4.5
        hi, lo = ys[dated[0]] * unit, ys[dated[1]] * unit
        D._line(ax, [edge - 2.5, edge, edge, edge - 2.5], [hi, hi, lo, lo], D._points(ax, 1, 0), style.SECONDARY,
                style.LINE, z=4)
        ax.annotate("dating\nthe list", (1, (ys[dated[0]] + ys[dated[1]]) / 2), xytext=(edge + 3.0, 0),
                    textcoords="offset points", ha="left", va="center", fontsize=style.SIZE["small"],
                    color=style.INK, annotation_clip=False, linespacing=1.0)


ORANGE = "another gene"
"""The words of the orange in the sheet's key: every orange mark and bar of the sheet is an answer on another gene
(molecules, genes or rows put there)."""


GLOSS = (f"{WALK}: Ensembl’s gene history, then its events of transcripts and translations, walked by hand")
"""The sheet's one gloss of the careful walk its panels c, d and e name by two words, on a line over the key of the
marks."""


def gloss(fig, bottom: float) -> float:
    """`GLOSS` on one line across the sheet whose foot is `bottom` (inches). Returns the height of its top."""
    h = style.LEAD["note"]
    ax = blank(fig, 0.0, bottom, style.WIDTH, h, xlim=(0, style.WIDTH), ylim=(0, h))
    said = ax.text(LEFT + 0.03, h / 2, GLOSS, fontsize=style.SIZE["note"], ha="left", va="center",
                   color=style.SECONDARY)
    if D.text_width(said) > RIGHT - LEFT - 0.03:
        raise ValueError("the gloss of both tiers does not fit the sheet's width in one line")
    return bottom + h


def marks_key(fig, bottom: float) -> float:
    """The key of the sheet's marks across its foot at `bottom` (inches), on one line: the usual route's open diamond,
    the careful route's filled square, the open triangle of a join by gene id, IDTrack's circle, filled where it was
    given the list's release or dated the list itself ("dated") and open where it was given no release, and the orange of an
    answer on another gene (`ORANGE`). Returns the height of its top."""
    items = (("usual", False, "usual route"), ("careful", True, "careful route"),
             ("other", False, "join by gene ID"), ("idtrack", True, "IDTrack, dated"),
             ("idtrack", False, "IDTrack, given no release"), (None, None, ORANGE))
    h = style.LEAD["note"] + 0.02
    ax = blank(fig, 0.0, bottom, style.WIDTH, h, xlim=(0, style.WIDTH), ylim=(0, h))
    widths = [0.075 + D.measure(fig, words, "note") for _, _, words in items]
    gap = (RIGHT - LEFT - 0.06 - sum(widths)) / (len(items) - 1)
    if gap < 0.05:
        raise ValueError("the key of the marks does not fit the sheet's width in one line")
    x, y = LEFT + 0.03, h / 2
    for (kind, dated, words), wide in zip(items, widths):
        if kind is None:
            D.verdict(ax, "another", x, y, size=4.6)
        else:
            D.mark(ax, x, y, kind, dated, 3.6)
        ax.text(x + 0.075, y, words, fontsize=style.SIZE["note"], ha="left", va="center", color=style.INK)
        x += wide + gap
    return bottom + h


@style.printed
def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner): the drawing across the
    top; under it the recount, the widest, beside the genes kept by years apart; then the kept IDs and the expression
    measured twice; the names alone across the foot, over the gloss of both tiers and the key of the routes'
    marks."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    foot = gloss(fig, marks_key(fig, bottom=0.01)) + 0.02
    split = 2.05
    opening(fig, src, top=HEIGHT - 0.03, bottom=4.88)
    apart(fig, src, top=4.78, bottom=3.02, left=LEFT, right=split)
    counted(fig, src, top=4.78, bottom=2.8, left=split + 0.12, right=RIGHT)
    kept(fig, src, top=2.88, bottom=1.5, left=LEFT, right=split)
    twice(fig, src, top=2.68, bottom=1.5, left=split + 0.12, right=RIGHT)
    table_back(fig, src, top=1.46, bottom=foot + 0.03, left=LEFT, right=RIGHT)
    return fig
