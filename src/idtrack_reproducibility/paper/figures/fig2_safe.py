"""Figure 2: which join is safe: gene ids within one assembly; not symbols, and not the usual repair.

- a, recounted reads within one assembly: each route's share of molecules on the right gene (`within`);
- b, the same across the change of assembly (`across`; awaited);
- c, what a join by symbol loses (`symbol_loss`);
- d, the usual repair: approved symbols that an updater turns into another gene's symbol (`repair`);
- e, what no relabelling sees, and what relabelling costs (`unseen`).

Sources: the experiments `recount` (truth: by recounting) and `knowledge` (truth: by the committee's record),
docs/experiments.
"""
from __future__ import annotations

from pathlib import Path

from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures import place, style
from idtrack_reproducibility.paper.figures import panels
from idtrack_reproducibility.paper.figures.panels import Route, Sources, framed, routes_panel

__all__ = ["across", "draw", "opening", "repair", "symbol_loss", "unseen", "within"]

HEIGHT = 6.38
LEFT = style.MARGIN
RECOUNT = "results/experiments/recount/truth/pbmc_1k_v3/genome_sjunion/exon50/93_115/scores.tsv"
"""The pilot's library, releases 93 and 115 of one assembly (docs/experiments/recount.md)."""
RATES = "results/experiments/knowledge/scores/{label}/rates.tsv"
OPEN = {"fold": "open"}
ROUTES = (
    Route("overlap of gene models", "careful", {"route": "overlap"}, dated=True),
    Route("IDTrack", "idtrack", {"route": "idtrack"}, dated=True, bold=True),
    Route("Ensembl’s record, three tiers", "careful", {"route": "release_aware_tiers"}, dated=True),
    Route("a two-line recipe", "careful", {"route": "hybrid_hgnchelper"}, dated=False),
    Route("exact matching by gene id", "usual", {"route": "exact_id"}, dated=False, band=True),
    Route("a symbol updater", "usual", {"route": "hgnchelper"}, dated=False),
    Route("exact matching by symbol", "usual", {"route": "exact_symbol"}, dated=False, band=True),
)
"""The routes of panels a and b, best first."""


def within(fig, src: Sources, top: float, bottom: float, right: float) -> None:
    y = D.heading(fig, "b", src.words(
        "within one assembly a join by gene id is nearly safe: it places\n{fig2.within.exact_id} of molecules "
        "on the right gene; a join by symbol, {fig2.within.symbol}"), LEFT, top,
        src.words("truth: by recounting, the same reads counted at releases 93 and 115;\n{fig2.within.molecules} "
                  "molecules of one library (the pilot); awaiting: six libraries"))
    best = src.values.values.get("fig2.within.best")
    routes_panel(fig, src, (LEFT, bottom + 0.27, right - LEFT, y - bottom - 0.42), RECOUNT, ROUTES,
                 awaited="the recount of the pilot’s library", base=OPEN, value="right_share",
                 harm="another_gene_share", complement=True, label_width=1.42, columns_width=0.82,
                 decimals=2, limits=(0, 0.04), ticks=(0, 0.02, 0.04), xlabel="molecules not on the right gene",
                 ceiling=(1 - best.raw, "the least possible") if best else None,
                 columns={"value": (30, "not on the\nright gene"), "harm": (58, "on another\ngene")})


def across(fig, src: Sources, top: float, bottom: float, left: float) -> None:
    y = D.heading(fig, "c", src.words(
        "across the change of\nassembly: {fig2.across.exact_id} by gene\nid, {fig2.across.record} by the record"),
        left, top, "truth: by recounting, GRCh37 against\nGRCh38; the routes of b, in their order")
    framed(fig, left + 0.2, bottom + 0.27, style.WIDTH - left - 0.3, y - bottom - 0.42,
           "the recount across assemblies\n(six libraries; experiment recount)", "molecules on the right gene")


def symbol_loss(fig, src: Sources, top: float, bottom: float) -> None:
    y = D.heading(fig, "d", src.words(
        "a join by symbol loses {fig2.symbol.lost} of {fig2.symbol.detected} detected genes, and more the older "
        "the list"), LEFT, top,
        "truth: by recounting (detected genes, cluster markers), by the row’s own gene id (a count table),\nby "
        "the entry’s second identifier (a marker database)")
    values = src.values.values
    ax = place(fig, LEFT + 1.55, bottom + 0.2, 0.75, y - bottom - 0.3)
    have = "fig2.symbol.lost" in values
    lost, n = (values["fig2.symbol.lost"].raw, values["fig2.symbol.detected"].raw) if have else (None, None)
    D.rows(ax, [
        D.Row("detected genes", "usual", lost / n if have else None, dated=False,
              text=f"{D.count(lost)} of {D.count(n)}" if have else "awaiting", sub="one library, lost"),
        D.Row("cluster markers", "usual", None, dated=False, text="awaiting", sub="one library, lost"),
        D.Row("rows of a count table", "usual", None, dated=False, text="awaiting", sub="symbols only, not read")],
        limits=(0, 0.1), columns={"value": (52, "by exact symbol")}, label_width=110, axis=False)
    framed(fig, 3.35, bottom + 0.27, style.WIDTH - 3.35 - 0.1, y - bottom - 0.37,
           "a marker database’s entries not read,\nby the year of the paper", "year of the paper",
           "entries not read")


def repair(fig, src: Sources, top: float, bottom: float, right: float) -> None:
    y = D.heading(fig, "e", src.words(
        "the usual repair harms: a widely used updater turns\n{fig2.repair.today} approved symbols into another "
        "gene’s symbol"), LEFT, top,
        src.words("truth: by the committee’s record; {fig2.repair.symbols} approved human symbols,\neach given "
                  "to each updater as it is"))
    routes = (Route("the most used toolkit’s updater", "usual", {"route": "seurat_today"}, dated=False),
              Route("the same, by its rule of 2019", "usual", {"route": "seurat_2019"}, dated=False),
              Route("a second updater", "usual", {"route": "limma_table"}, dated=False),
              Route("a third updater", "usual", {"route": "hgnchelper"}, dated=False))
    routes_panel(fig, src, (LEFT, y - 0.78, right - LEFT, 0.62), RATES, routes, awaited="the experiment knowledge",
                 base={"collection": "census_hgnc", "fold": "both", "stratum_kind": "all", "stratum": "all"},
                 value=None, harm="wrong", harm_of="n", label_width=1.5, columns_width=0.5, as_percent=True,
                 decimals=1, limits=(0, 0.016), axis=False, columns={"harm": (26, "symbols")})
    D.note(fig, "awaiting: the toolkit’s shipped cell-cycle list, the genes it\nhas carried under another "
                "gene’s symbol since 2019", LEFT + 0.16, y - 0.86)


def unseen(fig, src: Sources, top: float, bottom: float, left: float) -> None:
    y = D.heading(fig, "f", src.words(
        "{fig2.unseen.genes} detected genes kept their id while\ntheir molecules moved: wrong under every\n"
        "relabelling by id"), left, top,
        src.words("truth: by recounting; of {fig2.symbol.detected} detected genes"))
    routes = (Route("exact matching by gene id", "usual", {"route": "exact_id"}, dated=False),
              Route("Ensembl’s record, three tiers", "careful", {"route": "release_aware_tiers"}, dated=True),
              Route("IDTrack", "idtrack", {"route": "idtrack"}, dated=True),
              Route("overlap of gene models", "careful", {"route": "overlap"}, dated=True))
    routes_panel(fig, src, (left, y - 0.74, style.WIDTH - left - 0.05, 0.6), RECOUNT, routes,
                 awaited="the recount of the pilot’s library", base=OPEN, value=None, harm="detected_misplaced",
                 harm_of="detected_genes", label_width=1.4, columns_width=0.42, limits=(0, 0.009), axis=False,
                 columns={"harm": (22, "genes")})
    D.note(fig, "awaiting: what relabelling costs against recounting\n(seconds against core hours, and the share of "
                "what\nrecounting gives)", left + 0.16, y - 0.82)


def opening(fig, src: Sources, top: float, bottom: float) -> None:
    panels.opener(fig, "a", "the same reads, counted at two releases, say where every molecule belongs",
                  "how a join is judged here: by recounting, a truth that no table of identifiers wrote", top,
                  bottom, (
                      (panels.reads, "the same reads", "one library, aligned once\nto one assembly"),
                      (panels.lists, "counted at two releases", "each molecule’s gene at the\nolder and "
                                                                "at the newer release"),
                      (panels.strand, "each route relabels\nthe older list", "by gene id, by symbol,\nalong "
                                                                              "Ensembl’s record"),
                      (lambda ax, x, y: D.knot(ax, "answer", x, y, size=6.0), "molecules on the right gene",
                       "and, in orange, those a route\nputs on another gene")))


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    opening(fig, src, top=HEIGHT - 0.03, bottom=5.45)
    within(fig, src, top=5.4, bottom=3.36, right=3.42)
    across(fig, src, top=5.4, bottom=3.36, left=3.6)
    symbol_loss(fig, src, top=3.26, bottom=1.88)
    repair(fig, src, top=1.78, bottom=0.0, right=2.7)
    unseen(fig, src, top=1.78, bottom=0.0, left=2.85)
    return fig
