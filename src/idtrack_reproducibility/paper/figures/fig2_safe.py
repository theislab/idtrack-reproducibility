"""Figure 2: which join is safe: gene ids within one assembly; not symbols, and not the usual repair.

- a, the opener: three real genes at two releases with their molecules, and what each route of joining does with
  them (`opening`; the stored cases of `paper.cases`);
- b, recounted reads within one assembly: each route's share of molecules on the right gene (`within`);
- c, the same across the change of assembly (`across`; awaited);
- d, what a join by symbol loses (`symbol_loss`);
- e, the usual repair: approved symbols that an updater turns into another gene's symbol (`repair`);
- f, what no relabelling sees, and what relabelling costs (`unseen`).

Sources: the experiments `recount` (truth: by recounting) and `knowledge` (truth: by the committee's record),
docs/experiments.
"""
from __future__ import annotations

from pathlib import Path

from idtrack_reproducibility.paper import cases as C
from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper import values as V
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures.panels import Route, Sources, framed, routes_panel
from idtrack_reproducibility.target import TARGET

__all__ = ["across", "draw", "idtrack", "opening", "repair", "routes", "symbol_loss", "unseen", "within"]

HEIGHT = 6.45
LEFT = style.MARGIN
RECOUNT = f"results/experiments/recount/truth/pbmc_1k_v3/exon50/93_{TARGET}/scores_{{label}}.tsv"
"""The pilot's library, release 93 and the target release of one assembly (docs/experiments/recount.md)."""
RATES = "results/experiments/knowledge/scores/{label}/rates.tsv"
OPEN = {"fold": "open", "part": "main"}
"""The open half, outside the pseudoautosomal regions (the experiment's headline part)."""


def idtrack(src: Sources) -> dict[str, str]:
    """The row of IDTrack's route in the recount's scores: named by the label of the version of IDTrack the paper
    states (`sources.LABEL`)."""
    return {"route": f"idtrack_{sources.LABEL}"}


def routes(src: Sources) -> tuple[Route, ...]:
    """The routes of panels a and b, best first."""
    return (
        Route("overlap of gene models", "careful", {"route": "overlap"}, dated=True),
        Route("IDTrack", "idtrack", idtrack(src), dated=True, bold=True),
        Route("Ensembl’s record, three tiers", "careful", {"route": "release_aware_tiers"}, dated=True),
        Route("a two-line recipe", "careful", {"route": "hybrid_hgnchelper"}, dated=False),
        Route("exact matching by gene id", "usual", {"route": "exact_id"}, dated=False, band=True),
        Route("a symbol updater", "usual", {"route": "hgnchelper"}, dated=False),
        Route("exact matching by symbol", "usual", {"route": "exact_symbol"}, dated=False, band=True),
    )


def within(fig, src: Sources, top: float, bottom: float, right: float) -> None:
    y = D.heading(fig, "b", src.words(
        "within one assembly a join by gene id is nearly safe: it places\n{fig2.within.exact_id} of molecules "
        "on the right gene; a join by symbol, {fig2.within.symbol}",
        bare="within one assembly a join by gene id is nearly safe;\na join by symbol is not"), LEFT, top,
        src.words(f"truth: by recounting, the same reads counted at releases 93 and {TARGET};\n"
                  "{fig2.within.molecules} molecules of one library (the pilot); awaiting: six libraries",
                  bare=f"truth: by recounting, the same reads counted at releases 93 and {TARGET};\none library (the "
                       "pilot); awaiting: six libraries"))
    # the ceiling's share right, a held number of the sealed half: its estimate, where it is registered
    best = src.values.values.get("fig2.within.best")
    best_share = V.estimate(best.raw) if best else None
    routes_panel(fig, src, (LEFT, bottom + 0.27, right - LEFT, y - bottom - 0.42), RECOUNT, routes(src),
                 awaited="the recount of the pilot’s library", base=OPEN, value="right_share",
                 harm="another_gene_share", complement=True, label_width=1.42, columns_width=0.82,
                 decimals=2, limits=(0, 0.04), ticks=(0, 0.02, 0.04), xlabel="molecules not on the right gene",
                 ceiling=(1 - best_share, "the least possible") if best_share is not None else None,
                 columns={"value": (30, "not on the\nright gene"), "harm": (58, "on another\ngene")})


def across(fig, src: Sources, top: float, bottom: float, left: float) -> None:
    y = D.heading(fig, "c", src.words(
        "across the change of\nassembly: {fig2.across.exact_id} by gene\nid, {fig2.across.record} by the record",
        bare="across the change of\nassembly, by gene id\nand by the record"),
        left, top, "truth: by recounting, GRCh37 against\nGRCh38; the routes of b, in their order")
    framed(fig, left + 0.2, bottom + 0.27, style.WIDTH - left - 0.3, y - bottom - 0.42,
           "the recount across assemblies\n(six libraries; experiment recount)", "molecules on the right gene")


def symbol_loss(fig, src: Sources, top: float, bottom: float) -> None:
    y = D.heading(fig, "d", src.words(
        "a join by symbol loses {fig2.symbol.lost} of {fig2.symbol.detected} detected genes, and more the older "
        "the list", bare="a join by symbol loses detected genes, and more the older the list"), LEFT, top,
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
        "gene’s symbol",
        bare="the usual repair harms: a widely used updater turns\napproved symbols into another gene’s symbol"),
        LEFT, top,
        src.words("truth: by the committee’s record; {fig2.repair.symbols} approved human symbols,\neach given "
                  "to each updater as it is",
                      bare="truth: by the committee’s record; approved human symbols,\neach given "
                           "to each updater as it is"))
    updaters = (Route("the most used toolkit’s updater", "usual", {"route": "seurat_today"}, dated=False),
                Route("the same, by its rule of 2019", "usual", {"route": "seurat_2019"}, dated=False),
                Route("a second updater", "usual", {"route": "limma_table"}, dated=False),
                Route("a third updater", "usual", {"route": "hgnchelper"}, dated=False))
    routes_panel(fig, src, (LEFT, y - 0.78, right - LEFT, 0.62), RATES, updaters, awaited="the experiment knowledge",
                 base={"collection": "census_hgnc", "fold": "both", "stratum_kind": "all", "stratum": "all"},
                 value=None, harm="wrong", harm_of="n", label_width=1.5, columns_width=0.5, as_percent=True,
                 decimals=1, limits=(0, 0.016), axis=False, columns={"harm": (26, "symbols")})
    D.note(fig, "awaiting: the toolkit’s shipped cell-cycle list, the genes it\nhas carried under another "
                "gene’s symbol since 2019", LEFT + 0.16, y - 0.86)


def unseen(fig, src: Sources, top: float, bottom: float, left: float) -> None:
    y = D.heading(fig, "f", src.words(
        "{fig2.unseen.genes} detected genes kept their id while\ntheir molecules moved: wrong under every\n"
        "relabelling by id", bare="detected genes kept their id while\ntheir molecules moved: wrong under every\n"
        "relabelling by id"), left, top,
        src.words("truth: by recounting; of {fig2.symbol.detected} detected genes", bare="truth: by recounting; "
                  "detected genes"))
    four = (Route("exact matching by gene id", "usual", {"route": "exact_id"}, dated=False),
            Route("Ensembl’s record, three tiers", "careful", {"route": "release_aware_tiers"}, dated=True),
            Route("IDTrack", "idtrack", idtrack(src), dated=True),
            Route("overlap of gene models", "careful", {"route": "overlap"}, dated=True))
    routes_panel(fig, src, (left, y - 0.74, style.WIDTH - left - 0.05, 0.6), RECOUNT, four,
                 awaited="the recount of the pilot’s library", base=OPEN, value=None, harm="detected_misplaced",
                 harm_of="detected_genes", label_width=1.4, columns_width=0.42, limits=(0, 0.009), axis=False,
                 columns={"harm": (22, "genes")})
    D.note(fig, "awaiting: what relabelling costs against recounting\n(seconds against core hours)",
           left + 0.16, y - 0.8)


WHAT = {"renamed": ("renamed, the same id", "external"), "new_id": ("a new id, the same name", "history"),
        "id_kept": ("id kept, transcripts moved", "event")}
"""What happens to a gene between two releases, as the opener draws it: its words and the meaning of the hue of
its card's ground (a name is another database's; a new id is in Ensembl's record; the gene's molecules stand on
another gene)."""
VERDICTS = (("exact_id", "by gene id", "usual"), ("exact_symbol", "by symbol", "usual"),
            ("idtrack", "IDTrack", "idtrack"), (None, "the next version", "idtrack"),
            ("overlap", "by gene models", "careful"))
"""The routes whose verdict stands under each locus: the table's route (None: awaited), its words, its kind."""
PER = 100
"""The molecules one bead of a pile stands for."""


def _locus(ax, case: dict, x0: float, x1: float, top: float, rows: tuple[float, float, float],
           verdict_ys) -> None:
    """One gene at two releases between x0 and x1, on a card in the tint of what happened to it: its model at the
    older release (grey) with the library's molecules piled over it, the models at the newer release (ink) of the
    genes that take those molecules (and of the gene that kept the id), and under them the verdict of each route
    of joining on those molecules, with its count."""
    words, meaning = WHAT[case["kind"]]
    D.tinted(ax, x0, verdict_ys[-1] - 0.07, x1 - x0, top - verdict_ys[-1] + 0.07, meaning, words, rounding=0.04,
             z=0)
    ax.text(x0 + 0.06, top - 0.035, words, fontsize=style.SIZE["tick"], fontweight="bold", ha="left", va="top",
            color=style.INK)
    models = [case["a"]] + case["b"]
    span = (min(m["start"] for m in models), max(m["end"] for m in models))
    pad = 0.03 * (span[1] - span[0])
    span = (span[0] - pad, span[1] + pad)
    left, right = x0 + 0.08, x1 - 0.08
    takes = {g["gene"]: g["molecules"] for g in case["goes_to"]}

    def one(model: dict, y: float, n: int | None, color: str) -> None:
        ends = D.gene_model(ax, left, right, y, model["start"], model["end"], model["exons"], model["strand"], span,
                            color=color, height=4.4)
        ax.text(left, y + 0.05, model["name"], fontsize=style.SIZE["tick"], fontweight="bold", ha="left",
                va="bottom", color=style.INK)
        ax.text(right, y + 0.05, model["gene"], fontsize=style.SIZE["small"], ha="right", va="bottom",
                color=style.SECONDARY)
        if n:
            centre = min(max((ends[0] + ends[1]) / 2, left + 0.62), right - 0.62)
            beads, _ = D.molecules(ax, centre, y + 0.17, n, PER, columns=12)
            ax.text(centre + min(beads, 12) * 3.3 / 144 + 0.04, y + 0.165, D.count(n),
                    fontsize=style.SIZE["small"], ha="left", va="bottom", color=style.INK)
        elif n is not None:
            ax.text(ends[1] + 0.06, y, "no molecule", fontsize=style.SIZE["small"], ha="left", va="center",
                    color=style.INK)

    one(case["a"], rows[0], case["molecules"], style.MUTED)
    later = sorted(case["b"], key=lambda m: -takes.get(m["gene"], 0))
    for model, y in zip(later, rows[1:]):
        one(model, y, takes.get(model["gene"], 0), style.INK)
    n, held = case["a"]["transcripts"], case["transcripts_held"]
    moved = sum(k for g, k in held.items() if g != case["gene"])
    ax.text(x0 + 0.08, verdict_ys[0] + 0.115,
            f"all {n} transcripts stay under the id" if not moved else
            (f"all {n} transcripts are under the new id" if moved == n else
             f"{moved} of {n} transcripts are under the new id"),
            fontsize=style.SIZE["small"], ha="left", va="center_baseline", color=style.SECONDARY)
    for (route, _, _), y in zip(VERDICTS, verdict_ys):
        x = x0 + 0.12
        if route is None:
            ax.text(x + 0.09, y, "awaiting", fontsize=style.SIZE["small"], ha="left", va="center_baseline",
                    color=style.SECONDARY)
            continue
        v = case["routes"][route]
        if v["verdict"] == "right":
            D.verdict(ax, "right", x, y, size=5.0)
            text = f"{D.count(v['right'])} on the right gene"
        elif v["another_gene"]:
            D.verdict(ax, "another", x, y, size=5.0)
            text = f"{D.count(v['another_gene'])} on another gene"
        else:
            D.verdict(ax, "lost", x, y, size=5.4)
            text = "lost"
        ax.text(x + 0.09, y, text, fontsize=style.SIZE["small"], ha="left", va="center_baseline", color=style.INK)


def opening(fig, src: Sources, top: float, bottom: float) -> None:
    """The opener: the same reads counted against two releases of the annotation. Three real genes of one
    library, each drawn at both releases with its molecules: one renamed, one given a new id, one whose id was
    kept while its transcripts moved to a new id; under each, what a join by gene id, by symbol, IDTrack and the
    overlap of gene models do with its molecules (`paper.cases`, read from the experiment `recount`)."""
    cases = C.load("fig2")
    note = "how a join is judged here: by recounting, a truth that no table of identifiers wrote"
    if cases:
        loci = cases["loci"]
        note += (f";\nthree genes of one library (the open half), each at both releases: boxes, its exons "
                 f"merged over its transcripts; a bead, {PER} molecules")
    y = D.heading(fig, "a", "the same reads, counted at two releases, say where every molecule belongs", LEFT, top,
                  note)
    height = y - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, height, xlim=(0, style.WIDTH), ylim=(0, height))
    if cases is None:
        D.awaiting(ax, "the cases of the illustrations (idtrack-repro paper cases)", frame=False)
        return
    a, b = loci["a"], loci["b"]
    years, _, _ = D.release_context("homo_sapiens", [a, b])
    top_y = height - 0.02
    rows = (top_y - 0.44, top_y - 0.78, top_y - 1.06)
    verdict_ys = [top_y - 1.28 - k * 0.086 for k in range(len(VERDICTS))]
    margin, gap = 0.74, 0.07
    width = (style.WIDTH - margin - 0.04 - 2 * gap) / 3
    for release, y_row in ((a, rows[0]), (b, rows[1])):
        ax.text(margin - 0.08, y_row + 0.07, f"release {release}", fontsize=style.SIZE["tick"], ha="right",
                va="center", color=style.INK, fontweight="bold")
        ax.text(margin - 0.08, y_row - 0.02, str(years[release]), fontsize=style.SIZE["small"], ha="right",
                va="center", color=style.SECONDARY)
    ax.text(margin - 0.08, rows[0] + 0.19, "the same reads", fontsize=style.SIZE["small"], ha="right",
            va="center", color=style.SECONDARY)
    ax.text(margin - 0.08, verdict_ys[0] + 0.14, "its molecules,\njoined", fontsize=style.SIZE["small"],
            ha="right", va="center", color=style.SECONDARY, linespacing=1.05)
    for (_, words, kind), y_v in zip(VERDICTS, verdict_ys):
        ax.text(margin - 0.16, y_v, words, fontsize=style.SIZE["small"], ha="right", va="center_baseline",
                color=style.INK, fontweight="bold" if kind == "idtrack" else "normal")
        D.mark(ax, margin - 0.1, y_v, kind, kind != "usual", 2.8)
    for k, case in enumerate(loci["cases"]):
        x0 = margin + k * (width + gap)
        _locus(ax, case, x0, x0 + width, top_y, rows, verdict_ys)


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    opening(fig, src, top=HEIGHT - 0.03, bottom=4.42)
    within(fig, src, top=4.38, bottom=2.72, right=3.42)
    across(fig, src, top=4.38, bottom=2.72, left=3.6)
    symbol_loss(fig, src, top=2.64, bottom=1.56)
    repair(fig, src, top=1.48, bottom=0.0, right=2.7)
    unseen(fig, src, top=1.48, bottom=0.0, left=2.85)
    return fig
