"""Figure 7: a fixed or pooled gene list loses data of another date, and IDTrack brings it back.

- a, three fixed gene lists on one shelf of releases, each named with the release it is fixed at (CELLxGENE Discover's
  pinned release, CellTypist's features, scGPT's vocabulary), and for each one real identifier of another date: what
  the usual route makes of it (a grey thread to a dashed open square) and what IDTrack makes of it (the ribbon of
  Ensembl's record to the answer) (`opening`);
- b, CELLxGENE Discover's change of pinned release: the title states the non-zero values the removed gene ids had and
  the held-out ids IDTrack restores; the removed ids and their values as two bars by what Ensembl's record says of
  them, and the held-out ids each route restores to the right gene (`portal`);
- c, 12 public datasets pooled: a table of the genes the pool loses by name, by gene id and with IDTrack, of all the
  genes it shares and of its 2,000 variable genes, over the genes a pair of the datasets loses by the releases
  between its two datasets, each route a line, and one line of the means over every pair (`pooling`);
- d, CellTypist under CELLxGENE Discover's names: the absent features of its held-out models that each route gives
  a name, and beside them, one row per deposit, the cells labeled as their authors did by exact matching and by
  IDTrack given no release, each less the matching at the deposit's own release (`classifier`; the deposits'
  differences are `s4_models.deposit_points`, which Supplementary Fig. 4c draws with their names);
- e, scGPT's own perturbation tutorial: its perturbed genes, those outside its vocabulary dashed; the targets each
  route finds a token for; and the model's output per condition with the targets padded and with them found
  (`tutorial`; the conditions are `s4_models.conditions`, which Supplementary Fig. 4d draws by seed).

The key at the sheet's foot names the routes' marks; panel b names the fills of its bars.

Sources: the experiments `portal`, `integration` and `uc_models` (docs/experiments); the numbers of panel c, the
values of panel b, IDTrack's difference in panel d, the conditions of panel e and the named case of panel a are rows
of the table of analyses made after the opening (`results/paper/after_opening.tsv`).
"""
from __future__ import annotations

from pathlib import Path

from matplotlib.patches import Rectangle

from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures import s4_models
from idtrack_reproducibility.paper.figures.panels import Columns, Sources, framed
from idtrack_reproducibility.target import TARGET

__all__ = ["HEADLINE", "HEIGHT", "classifier", "draw", "opening", "pooling", "portal", "tutorial"]

HEIGHT = 6.45
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
HEADLINE = "A fixed or pooled gene list loses data of another date; IDTrack brings it back."
EDGE = 0.045
"""The sheet's margin on every side: nothing nearer the trim."""
LEFT = EDGE
RIGHT = style.WIDTH - EDGE
INDENT = 0.16
"""Where a panel's title stands right of its letter (`draw.heading`)."""
PORTAL_NAME = "CELLxGENE Discover"
CLASSIFIER_NAME = "CellTypist"
MODEL_NAME = "scGPT"

CASES = "results/experiments/portal/scored_{label}/named_cases.tsv"
CLASSES = "results/experiments/portal/derived/classes.tsv"
POLICIES = "results/experiments/sealed/portal/scored_{label}/policies_sealed.tsv"
PORTAL = {"migration": "schema_7_0", "organism": "homo_sapiens", "region": "primary"}
"""The portal's change of pinned release that the paper states (the keys `portal.*`)."""
PAIRS_TABLE = "results/experiments/integration/scored_{label}/pairs.tsv"
"""Every pair of the 12 datasets, by route: the releases between its two datasets and the genes it loses."""
MODELS = "results/experiments/uc_models/derived/tables/{label}/portal_models.tsv"
POOLED = "results/experiments/sealed/uc_models/derived/tables/{label}/portal_pooled_sealed.tsv"
DEFAULT_MODEL = "Immune_All_Low"
"""The classifier's default model, the one the keys `uc_models.classifier_absent` and its companions read."""
UNDATED = "idtrack_inferred:undated"
"""The call of IDTrack that panel d draws deposit by deposit: given no release."""
LABELS = "after.uc_models.labels.idtrack_undated.minus_reference"
"""The row of the table of analyses made after the opening under panel d: the cells labeled as their authors did by
IDTrack given no release less the matching at the release the deposit states, else the release its list dates to, in
points, over the deposits both label. Supplementary Figure 4c draws another call, IDTrack given the release
(`s4_models.ONE_CALL`), and states both."""
LOWER = "after.uc_models.tutorial_conditions_lower"
"""The row of the table of analyses made after the opening under panel e's plot: the tutorial's test conditions in
which the output with the targets found is lower than with them padded, of the conditions."""
TARGETS = "results/experiments/uc_models/derived/tables/{label}/finetune_inputs_targets.tsv"
ROUTES = "results/experiments/uc_models/derived/tables/{label}/perturb_routes.tsv"
"""The tutorial's screen by every route: the targets each feeds the model (`targets_fed`)."""
VOCABULARIES = "results/experiments/vocabularies/derived/scores/table.tsv"
TUTORIAL_VOCABULARY = "scgpt_vocab_mirror"
"""The vocabulary the tutorial's model loads (its list in the vocabularies experiment)."""
KEY = (("usual", False, "usual route"), ("careful", True, "careful route"), ("other", False, "join by gene id"),
       ("idtrack", True, "IDTrack, dated"), ("idtrack", False, "IDTrack, given no release"))
"""The sheet's key: every mark of a route that the sheet draws, with its words."""


# ---- what the panels share ----------------------------------------------------------------------------------------


def _one(rows: list[dict[str, str]], what: str) -> dict[str, str]:
    if len(rows) != 1:
        raise ValueError(f"{what}: {len(rows)} rows, not one")
    return rows[0]


def _heading(fig, letter: str, title: str, left: float, right: float, top: float, note: str | None = None) -> float:
    """A panel's heading (`draw.heading`) with its title and note broken to the panel's width."""
    width = right - left - INDENT
    return D.heading(fig, letter, D.wrap(fig, title, width, "title", bold=True, vector=True), left, top,
                     D.wrap(fig, note, width, "note", vector=True) if note else None, indent=INDENT)


def _text(ax, x: float, y: float, text: str, size: str = "tick", color: str = style.INK, **kw):
    """Words on an axis. With `va` "center_baseline", on an axis whose y runs in inches, the words stand on a
    baseline half a capital's height under y, whatever their letters: the words of one row share one baseline."""
    kw.setdefault("ha", "left")
    kw.setdefault("va", "center")
    if kw["va"] == "center_baseline":
        kw["va"], y = "baseline", y - 0.36 * style.SIZE[size] / 72
    return ax.text(x, y, text, fontsize=style.SIZE[size], color=color, linespacing=1.12, **kw)


# ---- a. three fixed lists on the shelf ----------------------------------------------------------------------------


def _merged(ax, x: float, y: float) -> None:
    """A merge that Ensembl's gene history records, at (x, y) on the ribbon of the record: a disc in the record's
    blue on a disc of the paper's white, so that it stands clear of the ribbon under it. Orange is kept for an answer
    on another gene, which a recorded merge is not."""
    for size, face in ((7.6, style.PAPER), (5.0, style.HISTORY)):
        ax.plot([x], [y], marker="o", markersize=size, linestyle="none", markerfacecolor=face,
                markeredgecolor="none", zorder=8.5 if face == style.PAPER else 9)


def opening(fig, src: Sources, top: float, bottom: float) -> None:
    """Three fixed gene lists on one shelf of releases, which ends at the target release of every figure, the volume
    of each list's release drawn out and numbered; for each, on two lines, what the usual route makes of one real
    case (a grey thread to a dashed open square, with its word) and what IDTrack makes of it (the ribbon of Ensembl's
    record to the answer). The portal's case is a gene id that the gene history merges into a gene of the new
    release, with the values and datasets it had; the classifier's, the genes of its default model without a name
    of the portal; the model's, the perturbed gene of its own tutorial with most cells among those it pads."""
    y = _heading(fig, "a", "a fixed gene list loses identifiers of another date; IDTrack brings them back†", LEFT,
                 RIGHT, top)
    height = y - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, height, xlim=(0, style.WIDTH), ylim=(0, height))

    # the cases, from the stored tables
    symbol = src.after("after.portal.case_symbol").value
    merged_into = src.after("after.portal.case_merged_into").value
    case = _one(src.table(CASES, **PORTAL, name=symbol, record_class="merged_into_present"), f"the case {symbol}")
    old_pin, new_pin, last = int(case["old_release"]), int(case["new_release"]), int(case["last_release"])
    model = _one(src.table(MODELS, model=DEFAULT_MODEL), DEFAULT_MODEL)
    features_at = int(model["dated_release"])
    vocabulary_at = int(_one(src.table(VOCABULARIES, list_id=TUTORIAL_VOCABULARY), TUTORIAL_VOCABULARY)["stated"])
    padded = [r for r in src.table(TARGETS, fold="open") if r["padded_exact"] == "yes" and r["padded_read"] == "no"]
    target = max(padded, key=lambda r: (int(r["cells"]), r["target"]))  # the padded target with most perturbed cells

    # the shelf: from a little before the earliest fixed list to the target release
    first, final = min(features_at, vocabulary_at, old_pin) - 3, TARGET
    shown = list(range(first, final + 1))
    years, assembly, changes = D.release_context("homo_sapiens", shown)
    names = {r: assembly for r in shown}
    for release, name in changes:
        names.update({r: name for r in shown if r >= release})
    x0, x1, board = 1.78, 3.46, height - 0.25
    fixed = {new_pin: 0.03, features_at: 0.03, vocabulary_at: 0.03}
    at = Columns(D.shelf(ax, x0, x1, board, first, final, years, names, height=0.2, raised=fixed, labelled=fixed,
                         wide=0.105))
    half = at.half
    _text(ax, x0 - 0.1, board + 0.1, "Ensembl releases", "note", style.SECONDARY, ha="right")
    # the key of the two lines of each row
    kx, ky = x1 + 0.2, board + 0.155
    ax.plot([kx, kx + 0.17], [ky, ky], color=style.MUTED, linewidth=style.THREAD["context"], zorder=3)
    D.knot(ax, "none", kx + 0.17, ky, size=5.6)
    _text(ax, kx + 0.26, ky, "the usual route", "note", style.SECONDARY)
    ky -= 0.125
    D.ribbon(ax, [kx, kx + 0.17], [ky, ky], "record", "path", z=4)
    D.knot(ax, "answer", kx + 0.17, ky, size=5.8, z=7)
    _text(ax, kx + 0.26, ky, "IDTrack, by Ensembl’s record", "note", style.SECONDARY)

    gap = 0.125  # between the usual route's thread and IDTrack's ribbon: a line of type and a little more

    def pin(release: int, y_: float) -> None:
        ax.plot([at(release)] * 2, [board - 0.2, y_], color=style.SECONDARY, linewidth=style.LINE, zorder=1,
                dashes=(1.0, 1.4))

    def usual(start: float, end: float, y_: float, words: str) -> None:
        ax.plot([start, end], [y_, y_], color=style.MUTED, linewidth=style.THREAD["context"], zorder=2)
        D.knot(ax, "none", end, y_, size=5.8, z=7)
        _text(ax, end + 0.08, y_, words, "tick", style.SECONDARY)

    def called(x: float, y_: float, name: str) -> None:
        D.knot(ax, "answer", x, y_, size=6.2, z=8)
        _text(ax, x + 0.08, y_, name, "tick", fontweight="bold")

    def label(y_: float, bold: str, sub: str = "") -> None:
        _text(ax, LEFT + INDENT, y_ + (gap / 2 if sub else 0.0), bold, "label", fontweight="bold")
        if sub:
            _text(ax, LEFT + INDENT, y_ - gap / 2, sub, "note", style.SECONDARY)

    # CELLxGENE Discover's pinned release: a gene id that the gene history merges into a gene the new release has
    yy = board - 0.38
    label(yy, PORTAL_NAME, src.words(
        f"{symbol}: {{aft:after.portal.case_nonzero}} values in {{aft:after.portal.case_datasets}} datasets"))
    upper, lower = yy + gap / 2, yy - gap / 2
    start = at(old_pin)
    usual(start, at(new_pin), upper, "removed")
    D.lane(ax, start - half, at.end(new_pin), lower)
    D.ribbon(ax, [start, at(new_pin)], [lower] * 2, "record", "path", z=4)
    D.knot(ax, "read", start, lower, size=6.0, z=9)
    _merged(ax, at.step(last + 1), lower)
    _text(ax, start - half - 0.05, lower, f"{symbol}, merged", "tick", ha="right",
          bbox={"facecolor": style.PAPER, "edgecolor": "none", "pad": 0.6})
    called(at(new_pin), lower, merged_into)
    pin(new_pin, upper + 0.035)

    # CellTypist's features, of the release its genes date to, looked up under the portal's names
    yy -= 0.31
    label(yy, CLASSIFIER_NAME)
    upper, lower = yy + gap / 2, yy - gap / 2
    usual(at(features_at), at(new_pin), upper, src.words(
        "{uc_models.classifier_absent} of {uc_models.classifier_genes} genes not found", bare="not found"))
    D.lane(ax, at(features_at) - half, at.end(new_pin), lower, born=True)
    D.ribbon(ax, [at(features_at), at(new_pin)], [lower] * 2, "record", "path", z=4)
    D.knot(ax, "read", at(features_at), lower, size=6.0, z=9)
    called(at(new_pin), lower, "the portal’s name")
    pin(features_at, lower + 0.045)

    # scGPT's vocabulary, of its release, met by the screen of its own tutorial, which is older
    yy -= 0.31
    label(yy, MODEL_NAME)
    upper, lower = yy + gap / 2, yy - gap / 2
    start = at(first) - half  # the shelf's left end: the screen is older, so its lane comes in across a break
    usual(start + 0.125, at(vocabulary_at), upper, "padded")
    D.lane(ax, start, at.end(vocabulary_at), lower)
    D.ribbon(ax, [start + 0.125, at(vocabulary_at)], [lower] * 2, "record", "path", z=4)
    D.break_mark(ax, start + 0.04, lower, lw=0.6, rise=0.03)
    D.knot(ax, "read", start + 0.125, lower, size=6.0, z=9)
    _text(ax, start - 0.05, lower, target["target"], "tick", ha="right")
    called(at(vocabulary_at), lower, target["read"])
    pin(vocabulary_at, upper + 0.035)


# ---- b. a portal's change of pinned release -----------------------------------------------------------------------


def _linked(n: float) -> str:
    """The words under IDTrack's name in a panel of rows: how many of its answers rest on an inferred link, a part
    of its bar too thin to show."""
    return f"{D.count(n)} by inferred links"


def _classes(ax, parts: tuple[float, float, float, float], y: float, tall: float = 0.07) -> None:
    """The removed ids of panel b as one bar at height y of a canvas whose x runs from 0 to 1, by what Ensembl's
    record says of them: `parts` are the part merged into a gene still present, the whole part with a successor in the
    gene history (solid blue, the merged part left of a white line), the part with a successor only by transcripts
    (its one fill) and the total; the rest, without a successor, is grey."""
    merged, gene, second, total = parts
    ax.add_patch(Rectangle((0, y - tall / 2), gene / total, tall, facecolor=style.HISTORY, edgecolor="none", zorder=3))
    ax.plot([merged / total] * 2, [y - tall / 2, y + tall / 2], color=style.PAPER, linewidth=0.6, zorder=4)
    D.successor(ax, gene / total, y - tall / 2, second / total, tall)
    ax.add_patch(Rectangle(((gene + second) / total, y - tall / 2), 1 - (gene + second) / total, tall,
                           facecolor=style.MUTED, edgecolor="none", zorder=3))


def portal(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """CELLxGENE Discover's change of pinned release. The title: the non-zero values the removed gene ids had in the
    portal's data (a row of the table of analyses made after the opening) and the held-out removed ids IDTrack
    restores to the right gene, of those judged. Under it the removed ids as one bar by what Ensembl's record says of
    them: a successor in the gene history (solid blue; the part merged into a gene still present named under it,
    left of a white line), a successor only by transcripts (its one fill), none (grey); a second bar of the same
    classes by the values the ids had, its merged part named under it; the key of the three fills; then each route's
    ids restored, of the judged, each bar split as the tally is: what Ensembl's gene history restores (blue), what
    the successor by transcripts adds (its one fill), what an inferred link adds (hatched green: an end too thin to
    show its hatch, so its count stands in words under the route's name). The answers on another gene are a column
    of counts, a nought where a route has none."""
    y = _heading(fig, "b", src.words(
        "the portal’s change of release removed gene ids with {aft:after.portal.removed_nonzero.all}† values; "
        "IDTrack restores {portal.idtrack_restored} of {portal.judged}"), left, right, top)
    # the removed ids by what the record says of them (both halves): a bar of the ids, a bar of their values
    classes = src.table(CLASSES, **PORTAL, half="both")

    def parts(column: str) -> tuple[float, float, float, float]:
        def of(keep) -> float:
            return sum(float(r[column]) for r in classes if keep(r["record_class"]))

        return (of(lambda c: c == "merged_into_present"), of(lambda c: not c.startswith(("no_successor", "tx_"))),
                of(lambda c: c.startswith("tx_")), of(lambda c: True))

    ids, values = parts("ids"), parts("census_nnz")
    had, under = (src.after(f"after.portal.removed_nonzero.{word}") for word in ("all", "merged_into_present"))
    if ids[3] != float(classes[0]["of"]) or (values[3], values[0]) != (had.value, under.value):
        raise ValueError("the classes of the removed ids do not add up to their count and to their values")
    x0 = left + INDENT
    width = right - x0 - 0.04
    lead = style.LEAD["note"]
    tall = 2 * (lead + 0.1 + lead) + 0.1
    tally = blank(fig, x0, y - 0.03 - tall, width, tall, xlim=(0, 1), ylim=(-tall, 0))
    yy = -0.05
    for head, parts_, words in (
            (src.words("{portal.removed} removed gene ids"), ids,
             src.words("{portal.merged} merged into a gene still present")),
            ("their values", values,
             src.words("{aft:after.portal.removed_nonzero.merged_into_present} under the merged ids"))):
        _text(tally, 0, yy, head, "note", style.SECONDARY, va="center_baseline")
        _classes(tally, parts_, yy - 0.1)
        _text(tally, 0, yy - 0.1 - 0.05 - lead / 2, words, "note", va="center_baseline")
        yy -= 2 * lead + 0.15
    # the key of the three fills, on two lines
    w, h = fig.get_size_inches()
    ky = y - 0.03 - tall - 0.03
    for kx, k, face, edge, words in ((0.0, 0, style.HISTORY, "none", "Ensembl’s gene history"),
                                     (1.34, 0, style.MUTED, "none", "no successor"),
                                     (0.0, 1, style.SUCCESSOR["facecolor"], style.SUCCESSOR["edgecolor"],
                                      "the successor by transcripts")):
        yk = ky - k * (lead + 0.015)
        fig.add_artist(Rectangle(((x0 + kx) / w, (yk - 0.035) / h), 0.15 / w, 0.07 / h, transform=fig.transFigure,
                                 facecolor=face, edgecolor=edge, linewidth=0.0 if edge == "none" else 0.5))
        fig.text((x0 + kx + 0.2) / w, yk / h, words, fontsize=style.SIZE["note"], color=style.SECONDARY,
                 va="center_baseline", ha="left")
    y = ky - 2 * lead - 0.02

    # the routes: held-out ids restored to the right gene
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
        D.Row("the portal’s rule", "usual", count("portal"), dated=False, harm=another("portal"),
              text=src.words("{portal.rule_restored}"), **ends("portal")),
        D.Row("both tiers by hand", "careful", tiers, dated=True, harm=another("sum_recorded_tiers"),
              parts=((gene, "record"), (tiers - gene, "successor")), text=src.words("{portal.walk_restored}"),
              **ends("sum_recorded_tiers")),
        D.Row("IDTrack", "idtrack", count("idtrack_inferred"), bold=True, dated=True,
              sub=_linked(linked) if linked > 0 else None,
              parts=((gene, "record"), (recorded - gene, "successor"), (linked, "inferred")),
              harm=another("idtrack_inferred"),
              text=src.words("{portal.idtrack_restored}"), harm_text=src.words("{portal.idtrack_another_gene}"),
              **ends("idtrack_inferred")),
    ]
    labels = 1.02
    rows_top = y - 0.27
    rows_bottom = max(bottom + 0.02, rows_top - 0.7)
    ax = place(fig, x0 + labels, rows_bottom, right - x0 - labels - 0.74, rows_top - rows_bottom)
    D.rows(ax, items, limits=(0, judged), as_percent=False, axis=False, label_width=labels * 72 - 4,
           columns={"value": (23, "restored"), "harm": (50, "another\ngene")})
    D.note(fig, "held-out ids", x0, rows_top + 0.03 + style.LEAD["note"], color=style.SECONDARY)


# ---- c. pooling public datasets of one tissue ---------------------------------------------------------------------


ROUTES_C = (("name", "usual", False, "by name"), ("id", "other", False, "by gene id"),
            ("idtrack", "idtrack", True, "IDTrack"))
"""The routes of panel c: the join by name (the usual route), the join by gene id, and IDTrack's harmonizer, given
each dataset's release."""
LOST = (("lost", "of all {n}"), ("lost_hvg", "of {n} variable"))
"""The columns of panel c's table: the genes the pool of every dataset loses, of all it shares and of its variable
genes (rows of the table of analyses made after the opening), with the words of their heads."""
FOOT = 0.25
"""Where a count of zero stands on the logarithmic axis of genes lost: a foot under 1, cut from it by a break."""


def pooling(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """Pooling 12 public datasets of one tissue. The title: the genes the pool of all of them loses by name, by gene
    id and with IDTrack's harmonizer, of all it shares. Under it a table of the three routes by two counts, the genes
    lost of all the pool shares and of its variable genes. Then the pairs of the datasets by the releases between
    their two datasets: for each route the mean of the genes a pair loses at each distance (the rows
    `after.integration.span_<distance>.<route>.lost`, checked against the pairs' table), on a linear axis of
    releases and a logarithmic axis of genes whose zero stands apart under a break; and one line of the means over
    every pair. Every number is an analysis after the opening: one dagger, in the title."""
    lost = "after.integration.all_twelve.{}.lost"
    y = _heading(fig, "c", src.words(
        "pooled by name, {aftn:after.integration.all_twelve.name.molecules_right} public datasets of human blood "
        "lose {aftk:" + lost.format("name") + "}† of {aftn:" + lost.format("name") + "} genes; by gene id {aftk:"
        + lost.format("id") + "}, with IDTrack {aftk:" + lost.format("idtrack") + "}"), left, right, top)
    x0 = left + INDENT
    width = right - x0
    # ---- the table: the genes the pool of all the datasets loses
    lead = 0.125
    tall = 4 * lead
    table = blank(fig, x0, y - 0.05 - tall, width, tall, xlim=(0, width), ylim=(-tall, 0))
    columns = (width - 1.08, width - 0.04)
    _text(table, 0.0, -lead / 2, "genes lost", "note", style.SECONDARY, va="center_baseline")
    for (column, words), cx in zip(LOST, columns):
        n = src.words("{aftn:after.integration.all_twelve.name." + column + "}")
        _text(table, cx, -lead / 2, words.format(n=n), "note", style.SECONDARY, ha="right", va="center_baseline")
    table.plot([0, width - 0.04], [-lead + 0.012] * 2, color=style.HAIRLINE, linewidth=style.LINE)
    for k, (route, kind, dated, words) in enumerate(ROUTES_C):
        yy = -(k + 1.5) * lead
        bold = {"fontweight": "bold"} if kind == "idtrack" else {}
        D.mark(table, 0.045, yy, kind, dated, 3.4)
        _text(table, 0.13, yy, words, "label", va="center_baseline", **bold)
        for (column, _), cx in zip(LOST, columns):
            _text(table, cx, yy, src.words("{aftk:after.integration.all_twelve." + route + "." + column + "}"),
                  "label", ha="right", va="center_baseline", **bold)

    # ---- the pairs of datasets, by the releases between their two datasets
    pairs = src.table(PAIRS_TABLE)
    distances = sorted({int(p["distance"]) for p in pairs})
    plot_left, plot_right = x0 + 0.42, right - 0.56
    plot_top, base = y - 0.05 - tall - 0.14, bottom + 0.52
    ax = place(fig, plot_left, base, plot_right - plot_left, plot_top - base)
    ax.set_yscale("log")
    ax.set_ylim(FOOT * 0.7, 30000)
    ax.minorticks_off()
    ax.set_yticks([FOOT, 1, 10, 100, 1000, 10000])
    ax.set_yticklabels(["0", "", "", "100", "", "10,000"])
    ax.set_xlim(-1.5, max(distances) + 1.5)
    ax.set_xticks([0, 10, 20])
    ax.set_xticks([5, 15, 25], minor=True)
    ax.tick_params(axis="x", which="minor", length=1.6, width=style.LINE)
    style.quiet(ax)
    ax.set_ylabel("genes lost per pair", labelpad=1)
    ax.set_xlabel("releases between the pair’s datasets", labelpad=1.5)
    # the break between a count of zero and 1, on the axis's line
    t = ax.get_yaxis_transform()
    middle = FOOT ** 0.5
    ax.add_patch(Rectangle((-0.03, middle * 0.88), 0.06, middle * 0.26, transform=t, facecolor=style.PAPER,
                           edgecolor="none", zorder=5, clip_on=False))
    for f in (0.9, 1.1):
        ax.plot([-0.035, 0.035], [middle * f * 0.93, middle * f * 1.07], transform=t, color=style.SECONDARY,
                linewidth=style.LINE, zorder=6, clip_on=False, solid_capstyle="butt")
    labels = []
    for route, kind, dated, words in ROUTES_C:
        means = []
        for d in distances:
            here = [float(p["lost"]) for p in pairs if p["route"] == route and int(p["distance"]) == d]
            mean = sum(here) / len(here)
            stored = src.after(f"after.integration.span_{d}.{route}.lost")
            if abs(mean - stored.value) > 1e-6 or len(here) != stored.n:
                raise ValueError(f"{route}, {d} releases apart: the pairs drawn are not those of the stored mean")
            means.append(FOOT if mean <= 0 else mean)
        D.series(ax, distances, means, kind, dated, size=3.0, weight="path" if kind == "idtrack" else "focus")
        labels.append((distances[-1], means[-1], words))
    D.direct_labels(ax, labels, dx=6.0, gap=8.0, size=style.SIZE["label"])
    row = "after.integration.pairs.{}.lost"
    D.note(fig, src.words("mean of {aftn:" + row.format("id") + "} pairs: by name {aft:" + row.format("name")
                          + "},\nby gene id {aft:" + row.format("id") + "}, IDTrack {aft:" + row.format("idtrack")
                          + "}"), x0, bottom + 2 * style.LEAD["note"] + 0.01, color=style.SECONDARY)


# ---- d. CellTypist under the portal's names -----------------------------------------------------------------------


def classifier(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """CellTypist under CELLxGENE Discover's names. The title: the genes of its default model without a name of the
    portal, and the cells it labels as their authors did when its features are matched at the release a deposit
    states, over exact matching (a stated key). Left, the absent features of the held-out models that each route
    gives a name of the portal, as bars filled by what the names rest on. Right, one row per deposit (those not
    seen before the freeze that IDTrack given no release labels): the cells labeled as their authors did by exact
    matching (the usual route's diamond) and by IDTrack given no release (the open circle), each less the matching
    at the deposit's own release (the line at zero, the careful route's square at its head), in points; under the
    axis IDTrack's mean difference (`LABELS`, a row of the table of analyses made after the opening)."""
    y = _heading(fig, "d", src.words(
        "{uc_models.classifier_absent} of " + CLASSIFIER_NAME + "’s {uc_models.classifier_genes} genes have no "
        + PORTAL_NAME + " name; matched at the deposit’s release, it labels "
        "{valc:uc_models.accuracy_careful_minus_exact} points more cells as their authors did†"), left, right, top)
    x0 = left + INDENT
    split = x0 + 1.56
    pooled = {r["route"]: r for r in src.table(POOLED, organism="homo_sapiens", fold="sealed")}

    def held(key: str, route: str, label: str, kind: str, **kw) -> D.Row:
        row = pooled[route]
        return D.Row(label, kind, float(row["share"]), text=src.words("{valk:" + key + "}"), **kw)

    recorded = float(pooled["idtrack_recorded:given"]["share"])
    whole = float(pooled["idtrack_inferred:given"]["share"])
    items = [
        held("uc_models.classifier_updater_back_share", "updater", "an updater", "usual", dated=False),
        held("uc_models.classifier_release_back_share", "release_dated", "its own release", "careful", dated=True,
             rests="record"),
        held("uc_models.classifier_archives_back_share", "release_latest", "every release", "careful", dated=True,
             rests="record"),
        held("uc_models.classifier_idtrack_back_share", "idtrack_inferred:given", "IDTrack", "idtrack", dated=True,
             bold=True, parts=((recorded, "record"), (whole - recorded, "inferred"))),
    ]
    head = D.note(fig, src.words("absent features named, of {valn:uc_models.classifier_idtrack_back_share}"), x0,
                  y - 0.04, color=style.SECONDARY)
    labels = 0.86
    rows_top, rows_bottom = head - 0.16, bottom + 0.3
    ax = place(fig, x0 + labels, rows_bottom, split - x0 - labels - 0.34, rows_top - rows_bottom)
    D.rows(ax, items, limits=(0, 1), axis=False, label_width=labels * 72 - 3, columns={"value": (23, "")})

    # ---- the cells labeled as their authors did, deposit by deposit
    units, points, reference = s4_models.deposit_points(src, UNDATED, ("exact", UNDATED))
    level = src.after(LABELS)
    mine = [points[u][UNDATED] for u in units]
    if len(units) != level.n or abs(sum(mine) / len(mine) - level.value) > 6e-3:
        raise ValueError("the deposits under panel d are not those of IDTrack's mean difference")
    gain = src.raw("uc_models.accuracy_careful_minus_exact")
    stated = [-points[u]["exact"] for u in units if reference[u] == s4_models.STATED and "exact" in points[u]]
    if gain is not None and (abs(sum(stated) / len(stated) - 100 * float(gain[0])) > 6e-3
                             or len(stated) != int(src.raw("uc_models.accuracy_careful_deposits"))):
        raise ValueError("the deposits under panel d are not those of the title's difference")
    px0 = split + 0.12
    D.note(fig, "cells labeled, points from\nthe deposit’s release", px0, y - 0.04, color=style.SECONDARY)
    pitch = 0.076
    plot_top = y - 0.04 - 2 * style.LEAD["note"] - 0.1
    plot_bottom = plot_top - pitch * len(units)
    pax = place(fig, px0 + 0.08, plot_bottom, right - px0 - 0.16, plot_top - plot_bottom)
    lo, hi = -8.0, 6.0
    drawn = [v for p in points.values() for v in p.values()]
    if not lo < min(drawn) <= max(drawn) < hi:
        raise ValueError("a deposit's difference stands outside panel d's axis")
    pax.set_xlim(lo, hi)
    pax.set_ylim(0, len(units))
    pax.set_xticks([-5, 0, 5])
    pax.set_xticklabels(["−5", "0", "+5"])
    pax.spines["left"].set_visible(False)
    pax.set_yticks([])
    style.quiet(pax)
    pax.plot([0, 0], [0, len(units) + 0.75], color=style.SECONDARY, linewidth=style.LINE, zorder=1, clip_on=False)
    D.mark(pax, 0, len(units) + 0.75, "careful", True, 3.2)
    order = sorted(units, key=lambda u: points[u].get("exact", 0.0))
    for k, u in enumerate(order):
        yc = k + 0.5
        pax.plot([lo, hi], [yc, yc], color=style.HAIRLINE, linewidth=0.4, zorder=0)
        if "exact" in points[u]:
            D.mark(pax, points[u]["exact"], yc, "usual", False, 3.3, z=5)
        D.mark(pax, points[u][UNDATED], yc, "idtrack", False, 3.0, z=6)
    # the two marks, named under the axis, and IDTrack's mean difference
    lead = style.LEAD["note"]
    key_top = plot_bottom - 0.2
    key = blank(fig, px0, key_top - 2 * lead, right - px0, 2 * lead, xlim=(0, right - px0), ylim=(-2 * lead, 0))
    D.mark(key, 0.04, -0.5 * lead, "usual", False, 3.3)
    _text(key, 0.11, -0.5 * lead, "exact matching", "note", va="center_baseline")
    D.mark(key, 0.04, -1.5 * lead, "idtrack", False, 3.0)
    _text(key, 0.11, -1.5 * lead, src.words("IDTrack, mean {aft:" + LABELS + "}"), "note",
          va="center_baseline")


# ---- e. scGPT's own tutorial --------------------------------------------------------------------------------------


def tutorial(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """scGPT's own perturbation tutorial. The title: its perturbed genes outside its vocabulary and those IDTrack
    finds a token for. Under it one square per perturbed gene, a padded one the dashed open square of what is lost,
    with the perturbed cells of the padded genes in words; the targets each route finds a token for, as two counts;
    and the model's output (the correlation of the predicted change of the most changed genes) in each test condition
    whose target the tutorial pads, with the target padded and with it found, joined by a line, the conditions of
    the three seeds on one axis; beside the plot, the conditions in which the output is lower with the target found
    (`LOWER`, a row of the table of analyses made after the opening)."""
    y = _heading(fig, "e", src.words(
        MODEL_NAME + "’s own tutorial pads {uc_models.tutorial_padded} of its {uc_models.tutorial_targets} "
        "perturbed genes; IDTrack finds {uc_models.tutorial_restored_idtrack} in its vocabulary†"), left, right, top)
    x0 = left + INDENT
    width = right - x0 - 0.02
    targets = src.table(TARGETS, fold="open")
    n_padded = sum(r["padded_exact"] == "yes" for r in targets)
    columns = 29
    pitch = min(0.066, width / columns)
    tall = -(-len(targets) // columns) * pitch  # the height of the unit chart: its rows
    ux = blank(fig, x0, y - 0.05 - tall, width, tall, xlim=(0, width), ylim=(0, tall))
    # one square per gene: in ink, given a token; padded, the dashed open square of what is lost (`draw.units`)
    D.units(ux, 0.0, tall, [(len(targets) - n_padded, "ink", ""), (n_padded, "lost", "")], columns=columns,
            pitch=pitch, size=pitch * 0.72, key=None)
    y = D.note(fig, src.words("dashed: padded; {uc_models.tutorial_cells_padded} of {uc_models.tutorial_cells} "
                              "cells", bare="dashed: padded"), x0, y - 0.05 - tall - 0.03, color=style.SECONDARY)
    # the targets each route finds a token for
    fed = {r["route"]: float(r["targets_fed"]) for r in src.table(ROUTES, fold="open")}
    if fed["idtrack_inferred:given"] != float(src.raw("uc_models.tutorial_restored_idtrack")):
        raise ValueError("the targets IDTrack finds are not those of its stated key")
    lead = 0.125
    tall = 3 * lead + style.LEAD["note"]
    tx = blank(fig, x0, y - 0.03 - tall, width, tall, xlim=(0, width), ylim=(-tall, 0))
    _text(tx, 0.0, -lead / 2, "targets in the vocabulary", "note", style.SECONDARY, va="center_baseline")
    cx = width - 0.02
    D.mark(tx, 0.045, -1.5 * lead, "careful", True, 3.3)
    _text(tx, 0.13, -1.5 * lead, "gene id at its release,", "label", va="center_baseline")
    _text(tx, 0.13, -1.5 * lead - style.LEAD["note"], "then an updater", "label", va="center_baseline")
    _text(tx, cx, -1.5 * lead, src.words("{uc_models.tutorial_restored_recipe}"), "label", ha="right",
          va="center_baseline")
    yy = -2.5 * lead - style.LEAD["note"]
    D.mark(tx, 0.045, yy, "idtrack", True, 3.3)
    _text(tx, 0.13, yy, "IDTrack", "label", va="center_baseline", fontweight="bold")
    _text(tx, cx, yy, src.words("{uc_models.tutorial_restored_idtrack}"), "label", ha="right", va="center_baseline",
          fontweight="bold")
    # the model's output, condition by condition: the target padded, the target found
    pairs = [pair for items in s4_models.conditions(src).values() for pair in items]
    lower = src.after(LOWER)
    if sum(b < a for _, a, b in pairs) != lower.k or len(pairs) != lower.n:
        raise ValueError("the conditions drawn are not those of the row of conditions with a lower output")
    plot_top, base = y - 0.03 - tall - 0.14, bottom + 0.16
    ax = place(fig, x0 + 0.3, base, 0.62, plot_top - base)
    ax.set_xlim(-0.35, 1.35)
    lowest = min(min(a, b) for _, a, b in pairs)
    if lowest < 0.7:
        raise ValueError("a condition's output falls under the axis")
    ax.set_ylim(0.7, 1.0)
    ax.set_yticks([0.7, 0.8, 0.9, 1.0])
    ax.set_yticklabels(["0.7", "", "", "1"])
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["padded", "found"])
    ax.spines["bottom"].set_visible(False)
    ax.tick_params(axis="x", length=0)
    style.quiet(ax)
    for _, a, b in pairs:
        ax.plot([0, 1], [a, b], color=style.INK if b < a else style.MUTED, linewidth=style.THREAD["context"],
                zorder=3, solid_capstyle="round")
        D.mark(ax, 0, a, "usual", False, 2.8)
        D.mark(ax, 1, b, "idtrack", True, 2.8)
    nx = x0 + 0.3 + 0.62 + 0.14
    D.note(fig, D.wrap(fig, src.words(
        "output, the correlation of predicted change: lower in {aftk:" + LOWER + "} of {aftn:" + LOWER
        + "} conditions"), right - nx, "note", vector=True), nx, plot_top + 0.03, color=style.SECONDARY)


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


@style.printed
def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner): a across the sheet; b and
    c, the larger, under it; d and e over the key of the routes' marks at the sheet's foot."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    fig.canvas.draw()  # a renderer, for the widths of words
    top, a_bottom, b_bottom, foot = HEIGHT - 0.05, 4.86, 2.38, 0.2
    split, low_split = 2.42, 3.06
    _or_awaited(fig, "a", (LEFT, RIGHT, top, a_bottom), "the cases of the fixed lists", opening, src, top,
                a_bottom)
    _or_awaited(fig, "b", (LEFT, split, a_bottom - 0.08, b_bottom), "the portal’s removed ids", portal, src, LEFT,
                split, a_bottom - 0.08, b_bottom)
    _or_awaited(fig, "c", (split + 0.1, RIGHT, a_bottom - 0.08, b_bottom), "the pooled datasets", pooling, src,
                split + 0.1, RIGHT, a_bottom - 0.08, b_bottom)
    _or_awaited(fig, "d", (LEFT, low_split, b_bottom - 0.08, foot), "the classifier’s genes", classifier, src, LEFT,
                low_split, b_bottom - 0.08, foot)
    _or_awaited(fig, "e", (low_split + 0.1, RIGHT, b_bottom - 0.08, foot), "the model’s tutorial", tutorial, src,
                low_split + 0.1, RIGHT, b_bottom - 0.08, foot)
    D.marks_key(fig, EDGE, KEY, LEFT + INDENT + 0.03)
    return fig
