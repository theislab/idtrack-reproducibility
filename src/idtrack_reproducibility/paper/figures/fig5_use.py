"""Figure 5: in use: what fixed gene lists do not receive, and what did not move.

- a, a portal's change of pinned release: the removed gene ids, and how many each route restores (`portal`);
- b, a model's own tutorial: perturbation targets padded by exact matching (`tutorial`; awaited);
- c, a classifier's default model under the portal's names (`classifier`; awaited);
- d, the counts a symbol-keyed model does not receive, by the year of the dataset (`counts`);
- e, what a join can and cannot change: every null, once (`nulls`; awaited).

Sources: the experiments `portal` and `vocabularies` (docs/experiments); `uc_models` is awaited.
"""
from __future__ import annotations

from pathlib import Path

from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures import place, style
from idtrack_reproducibility.paper.figures import panels
from idtrack_reproducibility.paper.figures.panels import Route, Sources, framed, route_rows

__all__ = ["classifier", "counts", "draw", "nulls", "opening", "portal", "tutorial"]

HEIGHT = 6.25
LEFT = style.MARGIN
POLICIES = "results/experiments/portal/scored_{label}/policies.tsv"
INPUTS = "results/experiments/vocabularies/derived/scores/inputs.tsv"
MIGRATION = {"migration": "schema_7_0", "organism": "homo_sapiens", "region": "primary"}
DATASETS = (("2016", "tenx_hg19_110"), ("2018", "tenx_grch38_300"), ("2021", "tenx_grch38_2020a"))
"""The vendor's datasets of panel d, by the year of their list."""
MODELS = (("scGPT", "scgpt_vocab"), ("scFoundation", "scfoundation"), ("UCE", "uce"), ("CellFM", "cellfm"))


def portal(fig, src: Sources, top: float, bottom: float) -> None:
    y = D.heading(fig, "b", src.words(
        "a portal’s change of pinned release removed {fig5.portal.removed} human gene ids; the record had "
        "merged {fig5.portal.merged} of them\ninto a gene the datasets already held, and walking it restores "
        "{fig5.portal.walk} of {fig5.portal.judged}",
            bare="a portal’s change of pinned release removed human gene ids; the "
                 "record had merged some of them\ninto a gene the datasets already "
                 "held, and walking it restores them"), LEFT, top,
        "truth: by place, the old gene model against the genes of the new release; restored: the removed id’s "
        "counts given to the right gene")
    routes = (Route("the portal’s own rule", "usual", {"policy": "portal"}, False),
              Route("exact matching by symbol", "usual", {"policy": "symbol_exact"}, False),
              Route("Ensembl’s record, gene tier", "careful", {"policy": "sum_recorded"}, True, rests="record",
                    statements=("record",)),
              Route("Ensembl’s record, three tiers", "careful", {"policy": "sum_recorded_tiers"}, True,
                    rests="record", statements=("record", "content")),
              Route("IDTrack, recorded links", "idtrack", {"policy": "idtrack_recorded"}, True),
              Route("IDTrack", "idtrack", {"policy": "idtrack_inferred"}, True, bold=True,
                    statements=("record", "keys")))
    box = (LEFT, bottom + 0.27, 3.6, y - bottom - 0.42)
    how = {"limits": (0, 1), "ticks": (0, 0.5, 1), "xlabel": "removed gene ids restored to the right gene",
           "columns": {"value": (40, "restored"), "harm": (62, "another\ngene")}}
    try:
        items = route_rows(src, POLICIES, routes, base={**MIGRATION, "half": "open"}, value="right_by_place",
                           harm="other_gene_at_place", of="ids")
    except sources.Awaited:
        framed(fig, box[0] + 1.95, box[1], box[2] - 1.95 - 0.9, box[3], "the experiment portal", how["xlabel"])
        return
    # a bar's fill is what its answers rest on, whichever route gave them: the routes that walk Ensembl's record
    # in its hue, and IDTrack's bar composed of the part that recorded links alone restore and what its inferred
    # links add to it, hatched in the hue of an inference
    recorded, whole = items[-2], items[-1]
    whole.parts = ((recorded.value, "record"), (max(whole.value - recorded.value, 0.0), "inferred"))
    whole.sub = f"{recorded.text.split(' of ')[0]} by recorded links alone"
    del items[-2]
    ax = place(fig, box[0] + 1.95, box[1], box[2] - 1.95 - 0.9, box[3])
    D.rows(ax, items, label_width=1.95 * 72 - 2, **how)
    D.fills(fig, 3.85, y - 0.62, (("record", "answers that rest on\nEnsembl’s record"),
                                  ("inferred", "on an inferred link"),
                                  ("none", "a route that reads no history"),
                                  ("harm", "an answer on another gene")))
    D.note(fig, "awaiting: what each route changes\nin the datasets’ counts (the share of\nnon-zero entries "
                "that move)", 3.85, y - 0.2)


def tutorial(fig, src: Sources, top: float, bottom: float, right: float) -> None:
    y = D.heading(fig, "c", src.words(
        "a model’s own tutorial:\n{fig5.tutorial.padded} of {fig5.tutorial.targets} perturbation\ntargets "
        "are padded by\nexact matching",
        bare="a model’s own tutorial:\nperturbation targets\nare padded by\nexact matching"), LEFT, top,
        "the targets the model’s vocabulary\ndoes not hold, by route")
    framed(fig, LEFT + 0.16, bottom + 0.27, right - LEFT - 0.26, y - bottom - 0.37,
           "the model’s tutorial\n(experiment uc_models)", "targets the model receives")


def classifier(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    y = D.heading(fig, "d", src.words(
        "a classifier’s default\nmodel under the portal’s\nnames: {fig5.classifier.absent} of "
        "{fig5.classifier.genes}\ngenes absent",
        bare="a classifier’s default\nmodel under the portal’s\nnames: genes absent"), left, top,
        "the model’s genes and their weight,\nby route")
    framed(fig, left + 0.16, bottom + 0.27, right - left - 0.26, y - bottom - 0.37,
           "the classifier’s genes\n(experiment uc_models)", "weight of the model received")


def counts(fig, src: Sources, top: float, bottom: float, left: float) -> None:
    y = D.heading(fig, "e", src.words(
        "a symbol-keyed model does not receive\n{fig5.counts.old} of a 2016 dataset’s counts\nthat the "
        "record would put back",
            bare="a symbol-keyed model does not receive\npart of a 2016 dataset’s "
                 "counts\nthat the record would put back"),
        left, top, "each row: one model’s vocabulary; grey: counts under\nnames it does not hold; blue: the "
                   "part Ensembl’s\nrecord, walked, puts back")
    width = style.WIDTH - left - 0.05
    ax = place(fig, left + 0.8, bottom + 0.1, width - 0.8 - 0.8, y - bottom - 0.24)
    items = []
    try:
        for year, dataset in DATASETS:
            for k, (words, vocab) in enumerate(MODELS):
                found = src.table(INPUTS, vocab=vocab, dataset=dataset, reference="walk", half="both")
                if not found:
                    continue
                lost, back = float(found[0]["dropped_counts_share"]), float(found[0]["restorable_counts_share"])
                items.append(D.Row(words, None, lost, parts=((back, "record"),), text=D.percent(lost, 1),
                                   n=D.percent(back, 1), head=f"a dataset of {year}" if k == 0 else None))  # noqa: E501
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    D.rows(ax, items, limits=(0, 0.15), axis=False, label_width=56,
           columns={"value": (24, "not\nreceived"), "n": (54, "put\nback")})


def nulls(fig, src: Sources, top: float, bottom: float) -> None:
    y = D.heading(fig, "f", "what a join can and cannot change: every null, once", LEFT, top,
                  "a classifier’s accuracy against its control’s spread; cell-cycle phases; a purity "
                  "score; a tumour subtype: each result under the usual route\nand under a careful one, on the "
                  "result’s own scale")
    framed(fig, LEFT + 1.6, bottom + 0.27, style.WIDTH - LEFT - 1.9, y - bottom - 0.37,
           "the analyses repeated under a careful route (experiments uc_models, uc_lists, practice)",
           "difference from the result under the usual route, in the control’s spreads")


def opening(fig, src: Sources, top: float, bottom: float) -> None:
    panels.opener(fig, "a", "a fixed gene list meets a list of another date",
                  "a portal’s pinned release, a model’s vocabulary, a classifier’s genes: each frozen at "
                  "one release, each joined to data of others", top, bottom, (
                      (lambda ax, x, y: D.sheet(ax, x, y, width=10.0, height=12.5, marked=(0, 2, 4)), "a fixed list",
                       "frozen at the release\nit was made at"),
                      (panels.lists, "meets a dataset", "whose gene list is of\nanother release"),
                      (lambda ax, x, y: D.knot(ax, "none", x, y, size=7.0), "what it does not receive",
                       "counts under names the\nfixed list does not hold"),
                      (panels.strand, "restored along the record", "each name read at its date\nand carried to "
                                                                   "the fixed list’s")))


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    opening(fig, src, top=HEIGHT - 0.03, bottom=5.32)
    portal(fig, src, top=5.27, bottom=3.5)
    tutorial(fig, src, top=3.4, bottom=1.25, right=1.45)
    classifier(fig, src, top=3.4, bottom=1.25, left=1.52, right=2.98)
    counts(fig, src, top=3.4, bottom=1.25, left=3.05)
    nulls(fig, src, top=1.15, bottom=0.0)
    return fig
