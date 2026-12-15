"""Figure 7: where gene lists are frozen or pooled. A portal's pinned release, a classifier's features and a model's
vocabulary are gene lists with a date; IDTrack reads data of another date into them.

- a, a frozen list on the shelf: three frozen lists pinned at their releases, data of other releases arriving, and
  what the usual route and IDTrack make of one real case at each pin (`opening`);
- b, a portal's change of pinned release: the removed gene ids by what Ensembl's record says of them, the non-zero
  values they held by the same classes, and the ids each route restores to the right gene (`portal`);
- c, pooling public datasets of one tissue, in two halves: all twelve pooled, dataset by dataset (the genes the pool
  loses by name, by gene id and by IDTrack's harmonizer as each dataset joins, and the named protein-coding and
  variable genes each loses), then a pair of datasets read from their names alone and from their gene ids (the mean
  over every pair) (`pooling`);
- d, a cell-type classifier under a portal's names: its absent weight and the absent features each route finds a
  name of the portal for, and under them the cells labeled as their authors did, as two differences: the reading at
  the deposit's release over exact matching, and IDTrack given no release over the reading at the deposit's stated
  or dated release (`classifier`);
- e, a model's own perturbation tutorial: its padded targets, the targets each route reads into the vocabulary
  (IDTrack's bar split as in panels b and d: its recorded links alone read as many, so it is the blue of Ensembl's
  record), and the model's output, named as the correlation of the predicted change, with the targets read and with
  the padding, and the conditions in which it is lower with the targets read (`tutorial`);
- f, symbol-keyed model vocabularies: the counts of three datasets they do not receive, and the part Ensembl's
  record puts back (`counts`).

The key at the sheet's foot names, on one line, the routes' marks and the hatched green of an inferred link.

Sources: the experiments `portal`, `integration`, `uc_models` and `vocabularies` (docs/experiments); the numbers
of panel c, the values of panel b's second bar, IDTrack's row of the labels of panel d, the conditions of panel e
and the named case of panel a are rows of the table of analyses made after the opening
(`results/paper/after_opening.tsv`).
"""
from __future__ import annotations

from pathlib import Path

from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Columns, Sources, framed
from idtrack_reproducibility.target import TARGET

__all__ = ["HEADLINE", "HEIGHT", "classifier", "counts", "draw", "opening", "pooling", "portal", "tutorial"]

HEIGHT = 6.22
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
HEADLINE = ("A portal's pinned release, a classifier's features and a model's vocabulary are gene lists with a date; "
            "IDTrack reads data of another date into them.")
EDGE = 0.045
"""The sheet's margin on every side: nothing nearer the trim."""
LEFT = EDGE
RIGHT = style.WIDTH - EDGE
INDENT = 0.16
"""Where a panel's title stands right of its letter (`draw.heading`)."""

CASES = "results/experiments/portal/scored_{label}/named_cases.tsv"
CLASSES = "results/experiments/portal/derived/classes.tsv"
POLICIES = "results/experiments/sealed/portal/scored_{label}/policies_sealed.tsv"
PORTAL = {"migration": "schema_7_0", "organism": "homo_sapiens", "region": "primary"}
"""The portal's change of pinned release that the paper states (the keys `portal.*`)."""
SPACE = "results/experiments/integration/scored_{label}/space.tsv"
PAIRS_TABLE = "results/experiments/integration/scored_{label}/pairs.tsv"
"""Every pair of the twelve datasets, by route: the genes it loses (the points of panel c's second half)."""
MODELS = "results/experiments/uc_models/derived/tables/{label}/portal_models.tsv"
POOLED = "results/experiments/sealed/uc_models/derived/tables/{label}/portal_pooled_sealed.tsv"
DEFAULT_MODEL = "Immune_All_Low"
"""The classifier's default model, the one the keys `uc_models.classifier_absent` and its companions read."""
LABELS = "after.uc_models.labels.idtrack_undated.minus_reference"
"""The row of the table of analyses made after the opening under panel d: the cells labeled as their authors did by
IDTrack given no release less the reading at the release the deposit states, else the release its list dates to, in
points, over the deposits both read.
Supplementary Figure 4c draws another call, IDTrack given the release (`s4_models.ONE_CALL`), and states both."""
LOWER = "after.uc_models.tutorial_conditions_lower"
"""The row of the table of analyses made after the opening under panel e's two correlations: the tutorial's test
conditions in which the output with the targets read is lower than with them padded, of the conditions."""
DEPOSITS = ("results/experiments/uc_models/derived/tables/{label}/classify_routes.tsv",
            "results/experiments/sealed/uc_models/derived/tables/{label}/classify_routes_sealed.tsv")
"""The classifier's labels deposit by deposit, by route: the open half's table and the held-out half's (the points
under panel d)."""
TARGETS = "results/experiments/uc_models/derived/tables/{label}/finetune_inputs_targets.tsv"
ROUTES = "results/experiments/uc_models/derived/tables/{label}/perturb_routes.tsv"
"""The tutorial's screen read by every route: the targets each feeds the model (`targets_fed`)."""
VOCABULARIES = "results/experiments/vocabularies/derived/scores/table.tsv"
TUTORIAL_VOCABULARY = "scgpt_vocab_mirror"
"""The vocabulary the tutorial's model loads (its list in the vocabularies experiment)."""
INPUTS = "results/experiments/vocabularies/derived/scores/inputs.tsv"
DATASETS = (("2016", "tenx_hg19_110"), ("2018", "tenx_grch38_300"), ("2021", "tenx_grch38_2020a"))
"""The vendor's datasets of panel f, by the year of their list (the vocabularies experiment's roster)."""
VOCABS = (("scGPT", "scgpt_vocab"), ("scFoundation", "scfoundation"), ("UCE", "uce"), ("CellFM", "cellfm"))
"""The four symbol-keyed vocabularies the keys `vocabularies.counts_*` read."""


# ---- what the panels share ----------------------------------------------------------------------------------------


def _one(rows: list[dict[str, str]], what: str) -> dict[str, str]:
    if len(rows) != 1:
        raise ValueError(f"{what}: {len(rows)} rows, not one")
    return rows[0]


def _heading(fig, letter: str, title: str, left: float, right: float, top: float, note: str | None = None) -> float:
    """A panel's heading (`draw.heading`) with its title and note broken to the panel's width."""
    width = right - left - INDENT
    return D.heading(fig, letter, D.wrap(fig, title, width, "title", bold=True), left, top,
                     D.wrap(fig, note, width, "note") if note else None, indent=INDENT)


def _text(ax, x: float, y: float, text: str, size: str = "tick", color: str = style.INK, **kw):
    """Words on an axis. With `va` "center_baseline", on an axis whose y runs in inches, the words stand on a
    baseline half a capital's height under y, whatever their letters: the words of one row share one baseline."""
    kw.setdefault("ha", "left")
    kw.setdefault("va", "center")
    if kw["va"] == "center_baseline":
        kw["va"], y = "baseline", y - 0.36 * style.SIZE[size] / 72
    return ax.text(x, y, text, fontsize=style.SIZE[size], color=color, linespacing=1.1, **kw)


def _merge(ax, x: float, y: float) -> None:
    """A merge that Ensembl's record states, at (x, y) on the ribbon of the record: the mark of a merge as the key
    sheet declares it (`draw.knot`), on a disc of the paper's white, so that it stands clear of the ribbon under
    it."""
    ax.plot([x], [y], marker="o", markersize=7.4, linestyle="none", markerfacecolor=style.PAPER,
            markeredgecolor="none", zorder=8.5)
    D.knot(ax, "merge", x, y, size=6.0, z=9)


# ---- a. a frozen list on the shelf -------------------------------------------------------------------------------


def opening(fig, src: Sources, top: float, bottom: float) -> None:
    """Three frozen lists pinned on one shelf of releases, which ends at the release every figure's answers are
    asked to; for each, on two lines, what the usual route makes of one real case at the pin (a grey thread to a
    dashed open square) and what IDTrack makes of it (the ribbon of Ensembl's record to the answer; the merge that
    the record states is the key sheet's mark of a merge, named). Each pin's dotted line starts under the years, so that
    they read clear."""
    top = _heading(fig, "a", "each frozen list loses an identifier of another date that IDTrack reads", LEFT, RIGHT,
                   top) + 0.04
    height = top - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, height, xlim=(0, style.WIDTH), ylim=(0, height))

    # the cases, read from the stored tables
    symbol = src.after("after.portal.case_symbol").value
    merged_into = src.after("after.portal.case_merged_into").value
    case = _one(src.table(CASES, **PORTAL, name=symbol, record_class="merged_into_present"), f"the case {symbol}")
    old_pin, new_pin, last = int(case["old_release"]), int(case["new_release"]), int(case["last_release"])
    model = _one(src.table(MODELS, model=DEFAULT_MODEL), DEFAULT_MODEL)
    features_at = int(model["dated_release"])
    vocabulary_at = int(_one(src.table(VOCABULARIES, list_id=TUTORIAL_VOCABULARY), TUTORIAL_VOCABULARY)["stated"])
    padded = [r for r in src.table(TARGETS, fold="open") if r["padded_exact"] == "yes" and r["padded_read"] == "no"]
    target = max(padded, key=lambda r: (int(r["cells"]), r["target"]))  # the padded target with most perturbed cells

    # the shelf: from a little before the earliest pin to the release the answers of every figure are asked to
    first, final = min(features_at, vocabulary_at, old_pin) - 3, TARGET
    shown = list(range(first, final + 1))
    years, assembly, changes = D.release_context("homo_sapiens", shown)
    names = {r: assembly for r in shown}
    for release, name in changes:
        names.update({r: name for r in shown if r >= release})
    x0, x1, board = 1.64, 3.8, height - 0.26
    at = Columns(D.shelf(ax, x0, x1, board, first, final, years, names, height=0.16,
                         raised={new_pin: 0.03, features_at: 0.03, vocabulary_at: 0.03}))
    half = at.half
    _text(ax, x0 - 0.09, board + 0.1, "Ensembl’s releases;", "note", style.SECONDARY, ha="right")
    _text(ax, x0 - 0.09, board + 0.1 - style.LEAD["note"], "frozen lists drawn out", "note", style.SECONDARY,
          ha="right")
    # the key of the two lines of each row
    kx, ky = x1 + 0.12, board + 0.13
    ax.plot([kx, kx + 0.16], [ky, ky], color=style.MUTED, linewidth=style.THREAD["context"], zorder=3)
    D.knot(ax, "none", kx + 0.16, ky, size=5.2)
    _text(ax, kx + 0.24, ky, "the usual route", "small", style.SECONDARY)
    ky -= 0.1
    D.ribbon(ax, [kx, kx + 0.16], [ky, ky], "record", "path", z=4)
    D.knot(ax, "answer", kx + 0.16, ky, size=5.6, z=7)
    _text(ax, kx + 0.24, ky, "IDTrack, on Ensembl’s record", "small", style.SECONDARY)

    gap = 0.106  # between the usual route's thread and IDTrack's ribbon: 1.2 times the type, and more

    def pin(release: int, y: float) -> None:
        ax.plot([at(release)] * 2, [board - 0.17, y], color=style.SECONDARY, linewidth=style.LINE, zorder=1,
                dashes=(1.0, 1.4))

    def usual(start: float, end: float, y: float, words: str) -> None:
        ax.plot([start, end], [y, y], color=style.MUTED, linewidth=style.THREAD["context"], zorder=2)
        D.knot(ax, "none", end, y, size=5.6, z=7)
        _text(ax, end + 0.07, y, words, "tick", style.SECONDARY)

    def called(x: float, y: float, name: str, identifier: str | None = None) -> None:
        D.knot(ax, "answer", x, y, size=6.2, z=8)
        t = _text(ax, x + 0.07, y, name, "tick", fontweight="bold")
        if identifier:
            wide = D.text_width(t)
            _text(ax, x + 0.07 + wide + 0.04, y, identifier, "small", style.SECONDARY)

    def label(y: float, bold: str, sub: str) -> None:
        _text(ax, LEFT + INDENT, y + 0.05, bold, "label", fontweight="bold")
        _text(ax, LEFT + INDENT, y + 0.0, sub, "small", style.SECONDARY, va="top")

    # a portal's pinned release: the gene id of the case, merged by the record into another gene the new pin holds
    y = board - 0.29
    label(y, "a portal’s pinned release", src.words(
        f"{symbol}’s gene id: {{aft:after.portal.case_nonzero}}† non-zero\nvalues in "
        "{aft:after.portal.case_datasets}† datasets"))
    upper, lower = y + gap / 2, y - gap / 2
    page_x = at(old_pin) - 0.13
    D.sheet(ax, page_x, y, width=8.0, height=10.0, lines=3)
    usual(page_x + 0.06, at(new_pin), upper, "removed")
    beneath = lower - 0.075  # the lane of the gene the record merges it into
    D.lane(ax, at(old_pin) - half, at.end(last), lower, ended=True)
    D.lane(ax, at(old_pin - 2) - half, at(last), beneath)
    D.bend(ax, at(last), beneath, at.step(last + 1), lower, color=style.LANE, width=style.RIBBON["lane"], z=1.5)
    D.lane(ax, at.step(last + 1), at.end(new_pin), lower)
    D.ribbon(ax, [at(old_pin), at(new_pin)], [lower] * 2, "record", "path", z=4)
    D.knot(ax, "read", at(old_pin), lower, size=6.0, z=9)
    _merge(ax, at.step(last + 1), lower)
    _text(ax, at.step(last + 1) + 0.04, beneath - 0.004, "merge", "small", style.EVENT)
    _text(ax, at(old_pin - 2) - half - 0.03, beneath, merged_into, "small", style.SECONDARY, ha="right")
    _text(ax, page_x - 0.08, y, symbol, "small", style.SECONDARY, ha="right")
    called(at(new_pin), lower, merged_into, case["record_successors_target"])
    pin(new_pin, upper + 0.03)

    # a classifier's features, frozen at the release its genes date to, read into the portal's names
    y = board - 0.575
    label(y, "a classifier’s features", "its default model’s genes, under\nthe portal’s names")
    upper, lower = y + gap / 2, y - gap / 2
    usual(at(features_at) + 0.05, at(new_pin), upper, "not found")
    D.lane(ax, at(features_at) - half, at.end(new_pin), lower, born=True)
    D.ribbon(ax, [at(features_at), at(new_pin)], [lower] * 2, "record", "path", z=4)
    D.knot(ax, "read", at(features_at), lower, size=6.0, z=9)
    called(at(new_pin), lower, "a name of the portal")
    pin(features_at, lower)

    # a model's vocabulary, frozen at its release, met by the screen of its own tutorial, of an older release
    y = board - 0.86
    label(y, "a model’s vocabulary", f"{target['target']}, perturbed in the model’s\nown tutorial")
    upper, lower = y + gap / 2, y - gap / 2
    start = at(first) - half  # the shelf's left end: the screen is older, so its lane comes in across a break
    page_x = start - 0.08
    D.sheet(ax, page_x, y, width=8.0, height=10.0, lines=3)
    usual(page_x + 0.06, at(vocabulary_at), upper, "padded")
    D.lane(ax, start, at.end(vocabulary_at), lower)
    D.ribbon(ax, [start + 0.125, at(vocabulary_at)], [lower] * 2, "record", "path", z=4)
    D.break_mark(ax, start + 0.04, lower, lw=0.6, rise=0.03)
    D.knot(ax, "read", start + 0.125, lower, size=6.0, z=9)
    called(at(vocabulary_at), lower, target["read"])
    pin(vocabulary_at, upper + 0.03)


# ---- b. a portal's change of pinned release -----------------------------------------------------------------------


def _units(ax, xs, y: float, spread: float = 0.0) -> None:
    """The units a mean is taken over, each a small grey point at its own value on the row at height y (inches):
    where they are many, set a little above and below the row in turn (`spread`), so that points at one value show
    as more than one. The mean is the route's mark, drawn over them by the panel."""
    xs = sorted(xs)
    ys = [y + spread * ((k % 3) - 1) for k in range(len(xs))]
    ax.plot(xs, ys, marker="o", markersize=1.5, linestyle="none", markerfacecolor=style.MUTED,
            markeredgecolor="none", zorder=2.5)


def _linked(n: float) -> str:
    """The words under IDTrack's name in a panel of rows: how many of its answers rest on an inferred link, a part
    of its bar too thin to show."""
    return f"{D.count(n)} by an inferred link"


def _classes(ax, parts: tuple[float, float, float, float], y: float, tall: float = 0.06) -> None:
    """The removed ids of panel b as one bar at height y of a canvas whose x runs from 0 to 1, by what Ensembl's
    record says of them: `parts` are the part merged into a gene still present, the whole part with a successor in the
    gene history (solid blue, the merged part left of a white line), the part with a successor only by transcripts
    (its one fill) and the total; the rest, with none, is grey."""
    merged, gene, second, total = parts
    ax.add_patch(Rectangle((0, y - tall / 2), gene / total, tall, facecolor=style.HISTORY, edgecolor="none", zorder=3))
    ax.plot([merged / total] * 2, [y - tall / 2, y + tall / 2], color=style.PAPER, linewidth=0.6, zorder=4)
    D.successor(ax, gene / total, y - tall / 2, second / total, tall)
    ax.add_patch(Rectangle(((gene + second) / total, y - tall / 2), 1 - (gene + second) / total, tall,
                           facecolor=style.MUTED, edgecolor="none", zorder=3))


def portal(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """A portal's change of pinned release. The title: the removed ids IDTrack restores to the right gene, of those
    judged. Under it the removed ids as one bar by what Ensembl's record says of them: a successor in the gene history
    (solid blue; the part merged into a gene still present named under it, the rest right of a white line), a
    successor only by transcripts (its one fill), none (grey), the two thin parts named with their counts under the
    bar; under that a second bar of the same classes by the non-zero values the ids held in the portal's data, its
    total and its merged part rows of the table of analyses made after the opening; then each route's ids restored,
    of the judged, at the weight of panel d's rows, each bar split as the tally is: what the walk of Ensembl's gene
    history restores (blue), what the successor by transcripts adds (its one fill), what an inferred link adds
    (green: an end too thin to show its hatch, so its count stands in words under the route's name). The answers on
    another gene are a column of counts, a nought where a route has none."""
    y = _heading(fig, "b", src.words(
        "IDTrack restores {portal.idtrack_restored} of {portal.judged} gene ids removed by a portal’s change of "
        "release"), left, right, top)
    # the removed ids by what the record says of them (both halves): a bar of the ids, a bar of the values they held
    classes = src.table(CLASSES, **PORTAL, half="both")

    def parts(column: str) -> tuple[float, float, float, float]:
        def of(keep) -> float:
            return sum(float(r[column]) for r in classes if keep(r["record_class"]))

        return (of(lambda c: c == "merged_into_present"), of(lambda c: not c.startswith(("no_successor", "tx_"))),
                of(lambda c: c.startswith("tx_")), of(lambda c: True))

    ids, values = parts("ids"), parts("census_nnz")
    held, under = (src.after(f"after.portal.removed_nonzero.{word}") for word in ("all", "merged_into_present"))
    if ids[3] != float(classes[0]["of"]) or (values[3], values[0]) != (held.value, under.value):
        raise ValueError("the classes of the removed ids do not add up to their count and to the values they held")
    merged, gene, second, total = ids
    x0 = left + INDENT
    width = right - x0 - 0.02
    lead = style.LEAD["small"]
    tall = 0.2 + 3 * lead + 0.34
    tally = blank(fig, x0, y - 0.02 - tall, width, tall, xlim=(0, 1), ylim=(-tall, 0))
    _text(tally, 0, -0.045, src.words("the {portal.removed} removed ids"), "small", style.SECONDARY,
          va="center_baseline")
    _classes(tally, ids, -0.13)
    under_bar = -0.13 - 0.03 - 0.03
    _text(tally, 0, under_bar, src.words("merged into a gene still present: {portal.merged}"), "small", va="top")
    _text(tally, 1, under_bar, "none", "small", style.SECONDARY, ha="right", va="top")
    # the two thin parts, named under the bar, each with a leader to its part
    for k, (x_mid, n, words) in enumerate((
            ((merged + gene) / 2 / total, gene - merged, "another successor in the gene history"),
            ((gene + second / 2) / total, second, "only the successor by transcripts"))):
        yk = under_bar - (k + 1.5) * lead
        tally.plot([x_mid, x_mid, x_mid - 0.02], [-0.165, yk, yk], color=style.SECONDARY, linewidth=0.4, zorder=2,
                   clip_on=False)
        _text(tally, x_mid - 0.025, yk, f"{words}: {D.count(n)}", "small", style.SECONDARY, ha="right",
              va="center")
    # the same classes by the non-zero values the ids held
    y2 = under_bar - 3 * lead - 0.075
    _text(tally, 0, y2, src.words("their {aft:after.portal.removed_nonzero.all}† non-zero values"), "small",
          style.SECONDARY, va="center_baseline")
    _classes(tally, values, y2 - 0.085)
    _text(tally, 0, y2 - 0.085 - 0.06, src.words(
        "under the merged ids: {aft:after.portal.removed_nonzero.merged_into_present}†"), "small", va="top")

    # the routes: ids restored to the right gene, of the judged
    found = {r["policy"]: r for r in src.table(POLICIES, **PORTAL, half="sealed")}
    judged = float(found["idtrack_inferred"]["ids"])

    def count(policy: str, column: str = "right_by_place") -> float:
        return float(found[policy][column])

    def ends(policy: str) -> dict[str, float]:
        return {"low": count(policy, "right_by_place_lo") * judged, "high": count(policy, "right_by_place_hi") * judged}

    # the bars split by what restores: Ensembl's gene history walked alone, then what the successor by transcripts
    # adds, then (IDTrack) what an inferred link adds
    gene, tiers, recorded = count("sum_recorded"), count("sum_recorded_tiers"), count("idtrack_recorded")
    if not gene <= tiers <= recorded:
        raise ValueError("the walk of the gene history restores more than both tiers or IDTrack's recorded links")
    def another(policy: str) -> float:
        return count(policy, "other_gene_at_place") + count(policy, "elsewhere")

    linked = count("idtrack_inferred") - recorded
    items = [
        D.Row("the portal’s own rule", "usual", count("portal"), dated=False, harm=another("portal"),
              text=src.words("{portal.rule_restored}"), **ends("portal")),
        D.Row(D.TIERS[0].replace(" by hand", "\nby hand"), "careful", tiers, dated=True,
              harm=another("sum_recorded_tiers"),
              parts=((gene, "record"), (tiers - gene, "successor")), text=src.words("{portal.walk_restored}"),
              **ends("sum_recorded_tiers")),
        D.Row("IDTrack", "idtrack", count("idtrack_inferred"), bold=True, dated=True,
              sub=_linked(linked) if linked > 0 else None,
              parts=((gene, "record"), (recorded - gene, "successor"), (linked, "inferred")),
              harm=another("idtrack_inferred"),
              text=src.words("{portal.idtrack_restored}"), harm_text=src.words("{portal.idtrack_another_gene}"),
              **ends("idtrack_inferred")),
    ]
    labels = 0.98
    # the rows at the weight of panel d's, under the two bars, to the panel's foot
    rows_top = y - 0.02 - tall - 0.26
    rows_bottom = max(bottom + 0.2, rows_top - 0.66)
    ax = place(fig, x0 + labels, rows_bottom, right - x0 - labels - 0.56, rows_top - rows_bottom)
    D.rows(ax, items, limits=(0, judged), as_percent=False, ticks=(0, 600), label_width=labels * 72 - 4,
           columns={"value": (20, src.words("restored,\nof {portal.judged}")), "harm": (40, "another\ngene")})


# ---- c. pooling public datasets of one tissue ---------------------------------------------------------------------


ROUTES_C = (("name", "usual", False, "by name"), ("id", "other", False, "by gene id"),
            ("idtrack", "idtrack", True, "IDTrack"))
"""The routes of panel c's pool step by step: the join by name (the usual route), the join by gene id, and IDTrack's
harmonizer, given each dataset's release."""
LOST_SHARES = (("lost_pc", "protein-coding"), ("lost_hvg", "variable"))
"""The columns beside the pool: the named protein-coding genes and the variable genes each route loses (rows 8.8 of
the table of analyses made after the opening), by the words of their heads."""
PAIRS = (("from names alone", (("name", "usual", False, "by name"), ("idtrack_names", "idtrack", True, "IDTrack"))),
         ("from gene ids", (("id", "other", False, "by gene id"), ("idtrack", "idtrack", True, "IDTrack"))))
"""Panel c's second half, a pair of datasets: read from their names alone (IDTrack dating each list by itself), then
from their gene ids (IDTrack's harmonizer given each dataset's release), each route's mean over the pairs."""
LOW_TOP = 100.0
"""The top of the lower part of the pool's axis (genes lost): the join by gene id and the harmonizer stand under it,
the join by name, about a hundred times higher, on the upper part across the axis's break."""


def _axis_break(fig, x: float, y: float) -> None:
    """The break of a vertical axis at (x, y) inches of the sheet: two short strokes slanted across the spine."""
    w, h = fig.get_size_inches()
    for dy in (-0.012, 0.012):
        fig.add_artist(Line2D([(x - 0.03) / w, (x + 0.03) / w], [(y + dy - 0.012) / h, (y + dy + 0.012) / h],
                              transform=fig.transFigure, color=style.SECONDARY, linewidth=style.LINE))


def pooling(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """Pooling twelve public datasets of one tissue, in two halves. The title: the genes the pool of all twelve loses
    by name, by gene id and by IDTrack's harmonizer, of all it holds. First half, all twelve pooled: the pool step
    by step for the three routes, the genes lost as each dataset joins in order of release (from two datasets, the
    first pool, as the words beside the pages say), on an axis broken between the join by name and the other two, so
    that where the harmonizer passes the join by gene id is seen; the datasets as pages under it; beside it the named
    protein-coding and the variable genes each route loses. Second half, a pair of datasets (the mean over every
    pair, with its interval): read from their names alone, the join by name against IDTrack, then from their gene
    ids, the join by gene id against IDTrack's harmonizer; genes lost on a logarithmic axis, and the keys joined to
    two genes. Every number is an analysis after the opening: one dagger, on the grey line."""
    lost = "after.integration.all_twelve.{}.lost"
    title = src.words("pooled, twelve datasets lose {aftk:" + lost.format("name") + "} of {aftn:"
                      + lost.format("name") + "} genes by name, {aftk:" + lost.format("id") + "} by gene id and "
                      "{aftk:" + lost.format("idtrack") + "} by IDTrack’s harmonizer")
    y = _heading(fig, "c", title, left, right, top, "twelve public datasets of human blood, open half†")
    x0 = left + INDENT
    # ---- first half: all twelve pooled, the pool step by step
    D.note(fig, "dataset by dataset", x0, y - 0.035, size="note", color=style.INK)
    space = src.table(SPACE, order="release")
    order = sorted({(int(r["k"]), r["added"], int(r["added_release"])) for r in space})
    ks = [k for k, _, _ in order]
    plot_left, plot_w = x0 + 0.36, 0.8
    chart_top = y - 0.2
    base = chart_top - 0.6
    upper_h, gap = 0.13, 0.09
    low = place(fig, plot_left, base, plot_w, chart_top - base - upper_h - gap)
    high = place(fig, plot_left, chart_top - upper_h, plot_w, upper_h)
    series = {route: sorted((int(r["k"]), float(r["lost"])) for r in space if r["route"] == route and int(r["k"]) >= 2)
              for route, _, _, _ in ROUTES_C}
    name_values = [v for _, v in series["name"]]
    lo_name = 1000.0 * (min(name_values) // 1000)
    for ax in (low, high):
        ax.set_xlim(0.5, max(ks) + 0.5)
        ax.set_xticks([])
        ax.spines["bottom"].set_visible(False)
        ax.minorticks_off()
        style.quiet(ax)
    low.set_ylim(0, LOW_TOP)
    low.set_yticks([0, 50, 100])
    high.set_ylim(lo_name - 300, lo_name + 1100)
    high.set_yticks([lo_name])
    high.set_yticklabels([D.count(lo_name)])
    low.set_ylabel("genes lost", labelpad=2)
    _axis_break(fig, plot_left, chart_top - upper_h - gap / 2)
    labels = []
    for route, kind, dated, words in ROUTES_C:
        xs, ys = [k for k, _ in series[route]], [v for _, v in series[route]]
        ax = high if route == "name" else low
        if route != "name" and max(ys) > LOW_TOP:
            raise ValueError(f"{route}: {max(ys)} genes lost stand above the lower part of the axis")
        D.series(ax, xs, ys, kind, dated, size=2.6)
        row = lost.format(route)
        if route == "name":
            ax.annotate(src.words(f"{words} {{aftk:{row}}}"), (xs[-1], ys[-1]), xytext=(4.0, 0),
                        textcoords="offset points", ha="left", va="center", fontsize=style.SIZE["small"],
                        color=style.INK, annotation_clip=False)
        else:
            labels.append((xs[-1], ys[-1], src.words(f"{words} {{aftk:{row}}}")))
    D.direct_labels(low, labels, dx=4.0, gap=6.6, size=style.SIZE["small"])
    # the datasets as pages under the axis, in the order they are added, each group with its release
    under = blank(fig, plot_left, base - 0.31, plot_w, 0.3, xlim=(0.5, max(ks) + 0.5), ylim=(0, 0.3))
    groups: dict[int, list[int]] = {}
    for k, _, release in order:
        D.sheet(under, k, 0.25, width=3.6, height=5.6, lines=2)
        groups.setdefault(release, []).append(k)
    for release, members in groups.items():
        a, b = min(members), max(members)
        under.plot([a - 0.3, a - 0.3, b + 0.3, b + 0.3], [0.19, 0.17, 0.17, 0.19], color=style.MUTED,
                   linewidth=0.4)
        _text(under, (a + b) / 2, 0.16, str(release), "small", style.SECONDARY, ha="center", va="top")
    D.axis_title(under, 0.5 - 0.3, 0.16, "release", ha="right", linespacing=1.1)
    # twelve pages and eleven points: the first dataset alone is no pool
    _text(under, max(ks) + 0.5 + 0.06 / plot_w * max(ks), 0.25, "a pool begins at two", "small", style.SECONDARY)
    # beside the chart: the named protein-coding genes and the variable genes each route loses
    vx = right - 0.02
    block = 0.9
    vax = blank(fig, vx - block, base, block, chart_top - base, xlim=(0, block), ylim=(0, chart_top - base))
    hh = chart_top - base
    lead = style.LEAD["small"]
    columns = (block - 0.42, block)
    _text(vax, block, hh - 0.01, "genes lost, of", "small", style.SECONDARY, ha="right", va="top")
    for (column, words), cx in zip(LOST_SHARES, columns):
        n_key = "after.integration.all_twelve.name." + column
        _text(vax, cx, hh - 0.01 - lead, words, "small", style.SECONDARY, ha="right", va="top")
        _text(vax, cx, hh - 0.01 - 2 * lead, src.words("{aftn:" + n_key + "}"), "small", style.SECONDARY,
              ha="right", va="top")
    for k, (route, kind, dated, _) in enumerate(ROUTES_C):
        yy = hh - 0.03 - 3 * lead - (k + 0.5) * 0.1
        D.mark(vax, 0.04, yy, kind, dated, 3.0)
        for (column, _), cx in zip(LOST_SHARES, columns):
            _text(vax, cx, yy, src.words("{aftk:after.integration.all_twelve." + route + "." + column + "}"),
                  "small", ha="right", fontweight="bold" if kind == "idtrack" else "normal")

    # ---- second half: a pair of datasets, the mean over every pair
    half = base - 0.34
    D.note(fig, src.words("a pair of datasets: {aftn:after.integration.pairs.idtrack.lost} pairs and their mean"),
           x0, half, size="note", color=style.INK)
    pair_top = half - style.LEAD["note"]
    room = pair_top - bottom
    pax = blank(fig, x0, bottom, right - x0, room, xlim=(0, right - x0), ylim=(0, room))
    width = right - x0
    a0, a1 = 1.02, 1.62
    c_lost, c_two = 1.94, width - 0.02

    def at(v: float) -> float:
        import math
        return a0 + (math.log10(max(v, 1.0)) - 0.0) / 4.0 * (a1 - a0)

    _text(pax, c_lost, room - 0.01, "genes lost", "small", style.SECONDARY, ha="right", va="top")
    _text(pax, c_two, room - 0.01, "keys on two genes", "small", style.SECONDARY, ha="right", va="top")
    yy = room - 0.05 - style.LEAD["small"]
    pitch = 0.1
    for group, routes in PAIRS:
        _text(pax, 0.0, yy, group, "small", style.SECONDARY)
        for route, kind, dated, words in routes:
            row = f"after.integration.pairs.{route}"
            r = src.after(row + ".lost")
            bold = {"fontweight": "bold"} if kind == "idtrack" else {}
            _text(pax, a0 - 0.1, yy, words, "small", ha="right", **bold)
            pax.plot([a0, a1], [yy, yy], color=style.HAIRLINE, linewidth=0.4, zorder=1)
            lost = [float(p["lost"]) for p in src.table(PAIRS_TABLE, route=route)]
            if len(lost) != int(r.n) or abs(sum(lost) / len(lost) - r.value) > 1e-3:
                raise ValueError(f"the pairs of the route {route} are not those of its mean")
            _units(pax, [at(v) for v in lost], yy, spread=0.014)
            D.mark(pax, at(r.value), yy, kind, dated, 3.0)
            _text(pax, c_lost, yy, src.words("{aft:" + row + ".lost}"), "small", ha="right", **bold)
            _text(pax, c_two, yy, src.words("{aft:" + row + ".wrong}"), "small", ha="right", **bold)
            yy -= pitch
    foot = yy + pitch / 2 - 0.01
    pax.plot([a0, a1], [foot, foot], color=style.SECONDARY, linewidth=style.LINE, zorder=3)
    for v, words in ((1, "1"), (10, ""), (100, "100"), (1000, ""), (10000, "10,000")):
        pax.plot([at(v)] * 2, [foot, foot - 0.025], color=style.SECONDARY, linewidth=style.LINE)
        if words:
            _text(pax, at(v), foot - 0.035, words, "small", style.SECONDARY, ha="center", va="top")
    D.axis_title(pax, a0 - 0.1, foot - 0.035, "(log)", ha="right", linespacing=1.1)


# ---- d. a classifier under a portal's names ----------------------------------------------------------------------


def _labeled(fig, src: Sources, left: float, right: float, top: float) -> None:
    """Under panel d's rows, the cells the classifier labels as their authors did, as two differences in points on
    one axis with a line at zero: the reading at the release a deposit states over exact matching (the gain: a
    stated key), then IDTrack given no release over the reading at the deposit's stated or dated release (`LABELS`,
    a row of the table of analyses made after the opening: level with it), its label on two lines. Each is a mean
    over a few deposits, so each deposit is a small grey point (`DEPOSITS`, the deposits seen before the freeze left
    out, as the means leave them out) and the mean the route's mark, without an interval. Each difference is named
    by the marks and the words of its two routes; the open circle is IDTrack given no release. A stroke marks zero
    in each row; where a row's mark stands on zero the stroke ends under the mark."""
    width = right - left
    tall = 0.63
    ax = blank(fig, left, top - tall, width, tall, xlim=(0, width), ylim=(-tall, 0))
    gain = src.raw("uc_models.accuracy_careful_minus_exact")  # a share and its interval: points when times 100
    gain = gain and [100 * float(v) for v in gain]
    level = src.after(LABELS)
    a0, a1, c_val = 0.2, width - 0.48, width - 0.01
    lo, hi = -2.0, 7.5
    # deposit by deposit: the share of cells labeled right by each route, of the deposits not seen before the freeze
    share: dict[str, dict[str, float]] = {}
    reference: dict[str, str] = {}
    for path in DEPOSITS:
        for r in src.table(path, reading="cell", level="lineage", seen="0"):
            if r["share_right"]:
                share.setdefault(r["unit"], {})[r["route"]] = float(r["share_right"])
                reference[r["unit"]] = r["reference"]

    def over(route: str, against) -> list[float]:
        return [100 * (of[route] - of[against(u)]) for u, of in sorted(share.items())
                if route in of and against(u) in of]

    deposits = (over("release_stated", lambda u: "exact"), over("idtrack_inferred:undated", reference.get))
    for points, mean in zip(deposits, (gain and gain[0], level.value)):
        if mean is not None and (abs(sum(points) / len(points) - mean) > 6e-3
                                 or not lo <= min(points) <= max(points) <= hi):
            raise ValueError("the deposits under panel d are not those of their mean, or stand outside the axis")

    def at(v: float) -> float:
        return a0 + (v - lo) / (hi - lo) * (a1 - a0)

    def named(y: float, pieces) -> None:
        x = 0.0
        for piece in pieces:
            if isinstance(piece, tuple):
                D.mark(ax, x + 0.04, y + 0.004, *piece, 2.8)
                x += 0.095
            else:
                x += D.text_width(_text(ax, x, y, piece, "small", va="center_baseline")) + 0.05

    _text(ax, 0, -0.04, "cells labeled as their authors did", "small", style.SECONDARY, va="center_baseline")
    _text(ax, c_val, -0.04, "points", "small", style.SECONDARY, ha="right", va="center_baseline")
    # each row: its label's lines (the height of each and its pieces), the height of its line of points
    rows = ((((-0.145, (("careful", True), "deposit’s release over", ("usual", False), "exact matching")),), -0.235,
             "careful", True, gain and gain[0], src.words("{valc:uc_models.accuracy_careful_minus_exact}", bare="")),
            (((-0.335, (("idtrack", False), "IDTrack, no release, over")),
              (-0.42, (("careful", True), "the deposit’s stated or dated release"))), -0.5,
             "idtrack", False, level.value, src.words("{aft:" + LABELS + "}†")))
    for (labels, y, kind, dated, value, text), points in zip(rows, deposits):
        for y_label, pieces in labels:
            named(y_label, pieces)
        ax.plot([a0, a1], [y] * 2, color=style.HAIRLINE, linewidth=0.4, zorder=1)
        if value is not None:
            _units(ax, [at(v) for v in points], y)
            D.mark(ax, at(value), y, kind, dated, 3.0)
        _text(ax, c_val, y, text, "small", ha="right", va="center_baseline",
              fontweight="bold" if kind == "idtrack" else "normal")
    foot = rows[-1][1] - 0.045
    for _, y, _, _, value, _ in rows:  # no difference: a stroke at zero in each row, clear of a mark that stands on it
        on_zero = value is not None and abs(at(value) - at(0)) < 0.04
        ax.plot([at(0)] * 2, [y - 0.045, y + (-0.034 if on_zero else 0.035)], color=style.INK,
                linewidth=style.LINE, zorder=1.5)
    ax.plot([a0, a1], [foot, foot], color=style.SECONDARY, linewidth=style.LINE, zorder=3)
    for v, words in ((0, "0"), (5, "5")):
        ax.plot([at(v)] * 2, [foot, foot - 0.025], color=style.SECONDARY, linewidth=style.LINE)
        _text(ax, at(v), foot - 0.035, words, "small", style.SECONDARY, ha="center", va="top")


def classifier(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    y = _heading(fig, "d", src.words(
        "a classifier finds no portal name for {uc_models.classifier_absent} of its "
        "{uc_models.classifier_genes} genes"), left, right, top)
    # the default model's weight, the absent share open
    model = _one(src.table(MODELS, model=DEFAULT_MODEL), DEFAULT_MODEL)
    absent = float(model["absent_weight_share"])
    x0 = left + INDENT
    wax = blank(fig, x0, y - 0.24, right - x0 - 0.04, 0.2, xlim=(0, 1), ylim=(0, 0.2))
    wax.add_patch(Rectangle((0, 0.03), 1 - absent, 0.05, facecolor=style.MUTED, edgecolor="none"))
    wax.add_patch(Rectangle((1 - absent, 0.03), absent, 0.05, facecolor=style.PAPER, edgecolor=style.SECONDARY,
                            linewidth=0.5))
    _text(wax, 0, 0.14, "the default model’s weight", "small", style.SECONDARY)
    _text(wax, 1, 0.14, src.words("absent {uc_models.classifier_weight_share}", bare="absent"), "small",
          style.SECONDARY, ha="right")

    pooled = {r["route"]: r for r in src.table(POOLED, organism="homo_sapiens", fold="sealed")}

    def held(key: str, route: str, label: str, kind: str, **kw) -> D.Row:
        row = pooled[route]
        return D.Row(label, kind, float(row["share"]), text=src.words("{valk:" + key + "}"), **kw)

    def named(route: str) -> float:
        return float(pooled[route]["reached"])

    recorded = float(pooled["idtrack_recorded:given"]["share"])
    whole = float(pooled["idtrack_inferred:given"]["share"])
    items = [
        held("uc_models.classifier_updater_back_share", "updater", "an updater", "usual", dated=False),
        held("uc_models.classifier_release_back_share", "release_dated", "dated release", "careful", dated=True,
             rests="record"),
        held("uc_models.classifier_archives_back_share", "release_latest", "every release", "careful", dated=True,
             rests="record"),
        held("uc_models.classifier_idtrack_back_share", "idtrack_inferred:given", "IDTrack", "idtrack", dated=True,
             bold=True, parts=((recorded, "record"), (whole - recorded, "inferred")),
             sub=_linked(named("idtrack_inferred:given") - named("idtrack_recorded:given"))),
    ]
    labels = 0.78
    strip = bottom + 0.6  # the top of the strip of the labels
    rows_top, rows_bottom = y - 0.44, strip + 0.2
    ax = place(fig, x0 + labels, rows_bottom, right - x0 - labels - 0.36, rows_top - rows_bottom)
    D.rows(ax, items, limits=(0, 1), ticks=(0, 1), label_width=labels * 72 - 3,
           columns={"value": (25, src.words("held-out models’ absent\nfeatures named, of "
                                            "{valn:uc_models.classifier_idtrack_back_share}"))})
    _labeled(fig, src, x0, right, strip + 0.04)  # raised a little: its second row's label takes two lines


# ---- e. a model's own tutorial ------------------------------------------------------------------------------------


def tutorial(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    y = _heading(fig, "e", src.words(
        "a model’s own tutorial leaves {uc_models.tutorial_padded} of its {uc_models.tutorial_targets} perturbed "
        "genes outside its vocabulary"), left, right, top)
    x0 = left + INDENT
    width = right - x0 - 0.02
    targets = src.table(TARGETS, fold="open")
    n_padded = sum(r["padded_exact"] == "yes" for r in targets)
    columns = 22
    pitch = min(0.07, width / columns)
    tall = -(-len(targets) // columns) * pitch  # the height of the unit chart: its rows
    ux = blank(fig, x0, y - 0.1 - tall, width, tall + 0.08, xlim=(0, width), ylim=(0, tall + 0.08))
    _text(ux, 0, tall + 0.05, "its perturbed genes; dashed: padded", "small", style.SECONDARY)
    # one square per gene: in ink, given a token; padded, the dashed open square of what is lost (`draw.units`)
    D.units(ux, 0.0, tall, [(len(targets) - n_padded, "ink", ""), (n_padded, "lost", "")], columns=columns,
            pitch=pitch, size=pitch * 0.72, key=None)
    # the perturbed cells, those whose target is padded open
    cells = float(src.raw("uc_models.tutorial_cells"))
    cells_padded = float(src.raw("uc_models.tutorial_cells_padded"))
    y_cells = y - 0.1 - tall - 0.24
    cx = blank(fig, x0, y_cells, width, 0.2, xlim=(0, 1), ylim=(0, 0.2))
    cx.add_patch(Rectangle((0, 0.12), 1 - cells_padded / cells, 0.05, facecolor=style.INK, edgecolor="none"))
    cx.add_patch(Rectangle((1 - cells_padded / cells, 0.12), cells_padded / cells, 0.05, facecolor=style.PAPER,
                           edgecolor=style.INK, linewidth=0.6, linestyle=(0, (1.2, 0.9))))
    _text(cx, 0, 0.05, src.words("perturbed cells; dashed: {uc_models.tutorial_cells_padded} of "
                                 "{uc_models.tutorial_cells}"), "small", style.SECONDARY)
    total = float(src.raw("uc_models.tutorial_targets"))
    # IDTrack's bar by what its answers rest on, as in panels b and d: the targets its recorded links read, then
    # what an inferred link adds
    fed = {r["route"]: float(r["targets_fed"]) for r in src.table(ROUTES, fold="open")}
    recorded, whole = fed["idtrack_recorded:given"], fed["idtrack_inferred:given"]
    if not recorded <= whole == float(src.raw("uc_models.tutorial_restored_idtrack")):
        raise ValueError("the targets IDTrack reads are not those of its recorded links and what a link adds")
    items = [
        D.Row("a two-line recipe", "careful", float(src.raw("uc_models.tutorial_restored_recipe")),
              rests=None, text=src.words("{uc_models.tutorial_restored_recipe}"), dated=True),
        D.Row("IDTrack", "idtrack", whole, bold=True, text=src.words("{uc_models.tutorial_restored_idtrack}"),
              dated=True, parts=((recorded, "record"),) + (((whole - recorded, "inferred"),) if whole > recorded
                                                           else ())),
    ]
    labels = 0.82
    rows_top = y_cells - 0.22
    ax = place(fig, x0 + labels, rows_top - 0.38, right - x0 - labels - 0.3, 0.38)
    D.rows(ax, items, limits=(0, total), as_percent=False, axis=False, label_width=labels * 72 - 3,
           columns={"value": (20, "read")})
    # the model's output on the conditions concerned, with the targets read and with the padding: what it is on one
    # line, the two values under it
    out = blank(fig, x0, max(bottom + 0.3, rows_top - 0.38 - 0.42), width, 0.24, xlim=(0, width), ylim=(0, 0.24))
    _text(out, 0, 0.18, "model output, correlation of predicted change:", "small", style.SECONDARY,
          va="center_baseline")
    x = 0.0
    for key, kind, dated, words in (("uc_models.tutorial_output_read", "idtrack", True, "targets read"),
                                    ("uc_models.tutorial_output_exact", "usual", False, "padded")):
        D.mark(out, x + 0.035, 0.064, kind, dated, 3.0)
        x += 0.09 + D.text_width(_text(out, x + 0.09, 0.06, src.words(f"{words} {{{key}}}"), "small",
                                       va="center_baseline")) + 0.1
    # under them, the test conditions in which the output with the targets read is the lower (a row of the table of
    # analyses made after the opening), under the words of that arm
    _text(out, 0.09, -0.05, src.words(f"lower in {{aftk:{LOWER}}} of {{aftn:{LOWER}}} conditions†"), "small",
          va="center_baseline")


# ---- f. symbol-keyed vocabularies ---------------------------------------------------------------------------------


def counts(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    y = _heading(fig, "f", src.words(
        "symbol-keyed vocabularies miss up to {valhigh:vocabularies.counts_missed_later}% of a dataset’s counts"),
        left, right, top)
    x0 = left + INDENT
    labels = 0.52
    span = right - x0 - labels - 0.02
    pitch = span / 3
    rows_top, rows_bottom = y - 0.27, bottom + 0.48
    most = src.raw("vocabularies.counts_missed_later")  # a span: its upper end is the share the title names
    named = 0
    for c, (year, dataset) in enumerate(DATASETS):
        ax = place(fig, x0 + labels + c * pitch + 0.02, rows_bottom, pitch - 0.07, rows_top - rows_bottom)
        ax.set_xlim(0, 0.15)
        ax.set_ylim(0, len(VOCABS))
        ax.spines["left"].set_visible(False)
        ax.set_yticks([])
        ax.set_xticks([0, 0.1])
        ax.set_xticklabels(["0" if c == 0 else "", "10%"])  # zero once: the three axes' labels stand apart
        style.quiet(ax)
        ax.set_title(year, fontsize=style.SIZE["tick"], color=style.INK, pad=2, loc="left")
        for k, (words, vocab) in enumerate(VOCABS):
            found = _one(src.table(INPUTS, vocab=vocab, dataset=dataset, reference="walk", half="both"),
                         f"{vocab} {dataset}")
            lost, back = float(found["dropped_counts_share"]), float(found["restorable_counts_share"])
            yc = len(VOCABS) - k - 0.5
            ax.add_patch(Rectangle((0, yc - 0.22), 0.15, 0.44, facecolor=style.LANE, edgecolor="none", zorder=1))
            ax.add_patch(Rectangle((0, yc - 0.22), lost, 0.44, facecolor=style.ROUTE_GREY["usual"], edgecolor="none",
                                   zorder=3))
            ax.add_patch(Rectangle((0, yc - 0.22), back, 0.44, facecolor=style.HISTORY, edgecolor="none", zorder=4))
            if most is not None and c and abs(lost - float(most[1])) < 5e-7:  # the bar of the title's share
                named += 1
                ax.annotate(src.words("{valhigh:vocabularies.counts_missed_later}%"), (lost, yc + 0.22),
                            xytext=(0, 1.5), textcoords="offset points", ha="right", va="bottom",
                            fontsize=style.SIZE["small"], color=style.INK, fontweight="bold", annotation_clip=False)
            if c == 0:
                ax.annotate(words, (0, yc), xytext=(-4, 0), textcoords="offset points", ha="right", va="center",
                            fontsize=style.SIZE["tick"], color=style.INK, annotation_clip=False)
    if most is not None and named != 1:
        raise ValueError(f"the share of counts the title names is the bar of {named} datasets, not of one")
    D.note(fig, "the vendor’s datasets, by year:", x0, rows_top + 0.2, size="small")
    # the key of the two parts of a bar
    w, h = fig.get_size_inches()
    ky = rows_bottom - 0.2
    for k, (face, edge, words) in enumerate((
            (style.ROUTE_GREY["usual"], "none", "not received"),
            (style.HISTORY, "none", src.words("put back by Ensembl’s record:\n{vocabularies.counts_back_old} "
                                              "in 2016, {vocabularies.counts_back_later} later",
                                              bare="put back by Ensembl’s record")))):
        fig.add_artist(Rectangle((x0 / w, (ky - 0.03 - k * 0.11) / h), 0.14 / w, 0.06 / h, transform=fig.transFigure,
                                 facecolor=face, edgecolor=edge, linewidth=0.5))
        fig.text((x0 + 0.19) / w, (ky + 0.03 - k * 0.11) / h, words, fontsize=style.SIZE["small"],
                 color=style.SECONDARY, va="top", ha="left", linespacing=1.1)


# ---- the sheet ----------------------------------------------------------------------------------------------------


def _or_awaited(fig, letter: str, box: tuple[float, float, float, float], what: str, panel, *args) -> None:
    """Draw a panel (`panel(fig, *args)`); where a table it reads is awaited (`sources.Awaited`), take back what it drew
    and draw its letter and its frame, saying what it awaits (`panels.framed`). `box` is (left, right, top, bottom)."""
    left, right, top, bottom = box
    before = (list(fig.axes), list(fig.texts), list(fig.artists), list(fig.patches))
    try:
        panel(fig, *args)
    except sources.Awaited:
        for ax in [a for a in fig.axes if a not in before[0]]:
            ax.remove()
        for kept, now in zip(before[1:], (fig.texts, fig.artists, fig.patches)):
            for artist in [a for a in now if a not in kept]:
                artist.remove()
        style.letter(fig, letter, left, top + 0.012)
        framed(fig, left + INDENT, bottom + 0.2, right - left - INDENT - 0.05, top - bottom - 0.45, what)


def _foot_key(fig, top: float) -> None:
    """The sheet's key at its foot, on one line: the routes' marks (the triangle of panel c's join by gene id and
    the open circle of panel d's call given no release among them). The blue of Ensembl's record is named where it
    stands, in panels a and f, the orange of another gene in panel b, and the answers that rest on an inferred link
    in words in panels b and d, where their part of a bar is too thin to show a hatch."""
    w, h = fig.get_size_inches()
    ax = blank(fig, 0.0, 0.0, w, top, xlim=(0, w), ylim=(0, top))
    x, y, gap = LEFT + 0.05, top - 0.06, 0.125
    for kind, dated, words in (("usual", False, "the usual route"), ("careful", True, "the careful route"),
                               ("other", False, D.TRIANGLE[False]), ("idtrack", True, D.CALLED[True]),
                               ("idtrack", False, D.CALLED[False].split(", ", 1)[1])):
        D.mark(ax, x, y, kind, dated, 3.2)
        t = _text(ax, x + 0.075, y, words, "small", style.SECONDARY, va="center_baseline")
        x += 0.075 + D.text_width(t) + gap


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    fig.canvas.draw()  # a renderer, for the widths of words
    top, a_bottom, b_bottom, foot = HEIGHT - 0.06, 4.8, 2.5, 0.2
    split = 2.2
    _or_awaited(fig, "a", (LEFT, RIGHT, top, a_bottom), "the cases of the frozen lists", opening, src, top,
                a_bottom)
    _or_awaited(fig, "b", (LEFT, split, a_bottom - 0.08, b_bottom), "the portal’s removed ids", portal, src, LEFT,
                split, a_bottom - 0.08, b_bottom)
    _or_awaited(fig, "c", (split + 0.06, RIGHT, a_bottom - 0.08, b_bottom), "the pooled datasets", pooling, src,
                split + 0.06, RIGHT, a_bottom - 0.08, b_bottom)
    _or_awaited(fig, "d", (LEFT, 1.755, b_bottom - 0.08, foot), "the classifier’s genes", classifier, src, LEFT,
                1.755, b_bottom - 0.08, foot)
    _or_awaited(fig, "e", (1.795, 3.495, b_bottom - 0.08, foot), "the model’s tutorial", tutorial, src, 1.795,
                3.495, b_bottom - 0.08, foot)
    _or_awaited(fig, "f", (3.535, RIGHT, b_bottom - 0.08, foot), "the vocabularies’ counts", counts, src, 3.535,
                RIGHT, b_bottom - 0.08, foot)
    _foot_key(fig, foot - 0.03)
    return fig
