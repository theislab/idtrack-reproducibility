"""Figure 7: where gene lists are frozen or pooled. A portal's pinned release, a classifier's features and a model's
vocabulary are gene lists with a date; one call reads data of another date into them.

- a, a frozen list on the shelf: three frozen lists pinned at their releases, data of other releases arriving, and
  what the usual route and one call make of one real case at each pin (`opening`);
- b, a portal's change of pinned release: the removed gene ids by what Ensembl's record says of them, and the ids
  each route restores to the right gene (`portal`);
- c, pooling public datasets of one tissue: the genes lost from the shared space as datasets are added, and for one
  pair of datasets (`pooling`);
- d, a cell-type classifier under a portal's names: its absent weight and the absent features each route finds a
  name of the portal for (`classifier`);
- e, a model's own perturbation tutorial: its padded targets, the targets each route reads into the vocabulary, and
  the model's output with the targets read and with the padding (`tutorial`);
- f, symbol-keyed model vocabularies: the counts of three datasets they do not receive, and the part Ensembl's
  record puts back (`counts`).

Sources: the experiments `portal`, `integration`, `uc_models` and `vocabularies` (docs/experiments); the numbers
of panel c and the named case of panel a are rows of the table of analyses made after the opening
(`results/paper/after_opening.tsv`).
"""
from __future__ import annotations

from pathlib import Path

from matplotlib.patches import Rectangle

from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Columns, Sources, framed

__all__ = ["HEADLINE", "HEIGHT", "classifier", "counts", "draw", "opening", "pooling", "portal", "share_words",
           "tutorial"]

HEIGHT = 5.40
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
HEADLINE = ("A portal's pinned release, a classifier's features and a model's vocabulary are gene lists with a date; "
            "one call reads data of another date into them.")
LEFT = style.MARGIN
RIGHT = style.WIDTH - style.MARGIN
INDENT = 0.16
"""Where a panel's title stands right of its letter (`draw.heading`)."""

CASES = "results/experiments/portal/scored_{label}/named_cases.tsv"
CLASSES = "results/experiments/portal/derived/classes.tsv"
POLICIES = "results/experiments/sealed/portal/scored_{label}/policies_sealed.tsv"
PORTAL = {"migration": "schema_7_0", "organism": "homo_sapiens", "region": "primary"}
"""The portal's change of pinned release that the paper states (the keys `portal.*`)."""
SPACE = "results/experiments/integration/scored_{label}/space.tsv"
MODELS = "results/experiments/uc_models/derived/tables/{label}/portal_models.tsv"
POOLED = "results/experiments/sealed/uc_models/derived/tables/{label}/portal_pooled_sealed.tsv"
DEFAULT_MODEL = "Immune_All_Low"
"""The classifier's default model, the one the keys `uc_models.classifier_absent` and its companions read."""
TARGETS = "results/experiments/uc_models/derived/tables/{label}/finetune_inputs_targets.tsv"
VOCABULARIES = "results/experiments/vocabularies/derived/scores/table.tsv"
TUTORIAL_VOCABULARY = "scgpt_vocab_mirror"
"""The vocabulary the tutorial's model loads (its list in the vocabularies experiment)."""
INPUTS = "results/experiments/vocabularies/derived/scores/inputs.tsv"
DATASETS = (("2016", "tenx_hg19_110"), ("2018", "tenx_grch38_300"), ("2021", "tenx_grch38_2020a"))
"""The vendor's datasets of panel f, by the year of their list (the vocabularies experiment's roster)."""
VOCABS = (("scGPT", "scgpt_vocab"), ("scFoundation", "scfoundation"), ("UCE", "uce"), ("CellFM", "cellfm"))
"""The four symbol-keyed vocabularies the keys `vocabularies.counts_*` read."""
FRACTIONS = ((1 / 2, "half"), (1 / 3, "a third"), (1 / 4, "a quarter"), (1 / 5, "a fifth"), (2 / 3, "two thirds"),
             (3 / 4, "three quarters"))
"""The words a title may use for a share, each standing only where the share lies within `NEAR` of it."""
NEAR = 0.02


# ---- what the panels share ----------------------------------------------------------------------------------------


def share_words(k: float, n: float) -> str | None:
    """The words for the share k of n (`FRACTIONS`) where it lies within `NEAR` of one of them, else None: the
    condition under which a title says "a third" instead of the count."""
    share = k / n
    for value, words in FRACTIONS:
        if abs(share - value) <= NEAR:
            return words
    return None


def _one(rows: list[dict[str, str]], what: str) -> dict[str, str]:
    if len(rows) != 1:
        raise ValueError(f"{what}: {len(rows)} rows, not one")
    return rows[0]


def _raw(src: Sources, key: str):
    """The raw number of a stated key (`values.Value.raw`)."""
    registered = getattr(src.values, "values", src.values)
    return registered[key].raw


def _width(fig, text: str, size: str, bold: bool = False) -> float:
    """The width in inches of `text` set at `size` (`style.SIZE`)."""
    t = fig.text(0, 0, text, fontsize=style.SIZE[size], fontweight="bold" if bold else "normal")
    wide = t.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi
    t.remove()
    return wide


def _wrap(fig, text: str, width: float, size: str, bold: bool = False) -> str:
    """`text` broken into lines no wider than `width` inches at `size`, at spaces (a line break in `text` is kept)."""
    out = []
    for paragraph in text.split("\n"):
        line = ""
        for word in paragraph.split(" "):
            trial = f"{line} {word}".strip()
            if line and _width(fig, trial, size, bold) > width:
                out.append(line)
                line = word
            else:
                line = trial
        out.append(line)
    return "\n".join(out)


def _heading(fig, letter: str, title: str, left: float, right: float, top: float, note: str | None = None) -> float:
    """A panel's heading (`draw.heading`) with its title and note broken to the panel's width."""
    width = right - left - INDENT
    return D.heading(fig, letter, _wrap(fig, title, width, "title", bold=True), left, top,
                     _wrap(fig, note, width, "note") if note else None, indent=INDENT)


def _text(ax, x: float, y: float, text: str, size: str = "tick", color: str = style.INK, **kw):
    kw.setdefault("ha", "left")
    kw.setdefault("va", "center")
    return ax.text(x, y, text, fontsize=style.SIZE[size], color=color, linespacing=1.1, **kw)


def _break(ax, x: float, y: float) -> None:
    """Two slanted strokes across a line at (x, y): releases left out."""
    for dx in (-0.012, 0.012):
        ax.plot([x + dx - 0.012, x + dx + 0.012], [y - 0.03, y + 0.03], color=style.SECONDARY, linewidth=0.6,
                zorder=6, solid_capstyle="butt")


# ---- a. a frozen list on the shelf -------------------------------------------------------------------------------


def opening(fig, src: Sources, top: float, bottom: float) -> None:
    """Three frozen lists pinned on one shelf of releases; for each, on two lines, what the usual route makes of one
    real case at the pin (a grey thread to a dashed open square) and what one call makes of it (the ribbon of
    Ensembl's record to the answer)."""
    style.letter(fig, "a", LEFT, top + 0.012)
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

    # the shelf: from a little before the earliest pin to one release after the latest
    first, final = min(features_at, vocabulary_at, old_pin) - 3, max(new_pin, old_pin) + 1
    shown = list(range(first, final + 1))
    years, assembly, changes = D.release_context("homo_sapiens", shown)
    names = {r: assembly for r in shown}
    for release, name in changes:
        names.update({r: name for r in shown if r >= release})
    x0, x1, board = 1.64, 4.06, 0.89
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
    _text(ax, kx + 0.24, ky, "one call of IDTrack", "small", style.SECONDARY)
    ky -= 0.1
    D.knot(ax, "merge", kx + 0.08, ky, size=6.0)
    _text(ax, kx + 0.24, ky, "a merge in the record", "small", style.SECONDARY)

    gap = 0.092  # between the usual route's thread and the ribbon of one call

    def pin(release: int, y: float) -> None:
        ax.plot([at(release)] * 2, [board - 0.03, y], color=style.SECONDARY, linewidth=style.LINE, zorder=1,
                dashes=(1.0, 1.4))

    def usual(start: float, end: float, y: float, words: str) -> None:
        ax.plot([start, end], [y, y], color=style.MUTED, linewidth=style.THREAD["context"], zorder=2)
        D.knot(ax, "none", end, y, size=5.6, z=7)
        _text(ax, end + 0.07, y, words, "tick", style.SECONDARY)

    def called(x: float, y: float, name: str, identifier: str | None = None) -> None:
        D.knot(ax, "answer", x, y, size=6.2, z=8)
        t = _text(ax, x + 0.07, y, name, "tick", fontweight="bold")
        if identifier:
            wide = t.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi
            _text(ax, x + 0.07 + wide + 0.04, y, identifier, "small", style.SECONDARY)

    def label(y: float, bold: str, sub: str) -> None:
        _text(ax, LEFT + INDENT, y + 0.05, bold, "label", fontweight="bold")
        _text(ax, LEFT + INDENT, y + 0.0, sub, "small", style.SECONDARY, va="top")

    # a portal's pinned release: the gene id of the case, merged by the record into another gene the new pin holds
    y = 0.64
    label(y, "a portal’s pinned release", src.words(
        f"{symbol}’s gene id: {{aft:after.portal.case_nonzero}} non-zero values\nin "
        "{aft:after.portal.case_datasets} datasets of the portal before the change"))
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
    D.knot(ax, "merge", at.step(last + 1), lower, size=6.6, z=7)
    _text(ax, at(old_pin - 2) - half - 0.03, beneath, merged_into, "small", style.SECONDARY, ha="right")
    _text(ax, page_x - 0.08, y, symbol, "small", style.SECONDARY, ha="right")
    called(at(new_pin), lower, merged_into, case["record_successors_target"])
    pin(new_pin, upper + 0.03)

    # a classifier's features, frozen at the release its genes date to, read into the portal's names
    y = 0.385
    label(y, "a classifier’s features", "its default model’s genes, under\nthe portal’s names")
    upper, lower = y + gap / 2, y - gap / 2
    usual(at(features_at) + 0.05, at(new_pin), upper, "not found")
    D.lane(ax, at(features_at) - half, at.end(new_pin), lower, born=True)
    D.ribbon(ax, [at(features_at), at(new_pin)], [lower] * 2, "record", "path", z=4)
    D.knot(ax, "read", at(features_at), lower, size=6.0, z=9)
    called(at(new_pin), lower, "a name of the portal")
    pin(features_at, lower)

    # a model's vocabulary, frozen at its release, met by the screen of its own tutorial, of an older release
    y = 0.13
    label(y, "a model’s vocabulary", f"{target['target']}, a perturbed gene of the\nmodel’s own tutorial")
    upper, lower = y + gap / 2, y - gap / 2
    page_x = at(first) - half - 0.02
    D.sheet(ax, page_x, y, width=8.0, height=10.0, lines=3)
    usual(page_x + 0.06, at(vocabulary_at), upper, "padded")
    D.lane(ax, at(first) - half + 0.06, at.end(vocabulary_at), lower)
    D.ribbon(ax, [at(first) - half + 0.06, at(vocabulary_at)], [lower] * 2, "record", "path", z=4)
    _break(ax, at(first) - half + 0.03, lower)
    D.knot(ax, "read", at(first) - half + 0.06, lower, size=6.0, z=9)
    called(at(vocabulary_at), lower, target["read"])
    pin(vocabulary_at, upper + 0.03)

    # where the portal's case comes from
    start = at(vocabulary_at) + 0.5
    _text(ax, start, y, _wrap(fig, "the case of the portal: of the removed ids the record merged into a gene still "
                                   "present, the one with most non-zero values; an analysis after the held-out half "
                                   "was opened (Supplementary Table 3)", RIGHT - start - 0.06, "small"), "small",
          style.SECONDARY)


# ---- b. a portal's change of pinned release -----------------------------------------------------------------------


def _fills_line(fig, left: float, y: float) -> None:
    """The key of a bar's fills in one line from (`left`, `y`) inches: Ensembl's record, an inferred link, a route
    that reads no history, an answer on another gene (as `draw.fills` draws them, laid out in one line)."""
    w, h = fig.get_size_inches()
    x = left
    for kind, words in (("record", "Ensembl’s record"), ("inferred", "an inferred link"),
                        ("harm", "another gene")):
        box_h = 0.03 if kind == "harm" else 0.06
        face = {"record": style.HISTORY, "harm": style.HARM, "none": style.MUTED,
                "inferred": style.ground("inferred")}[kind]
        fig.add_artist(Rectangle((x / w, (y - box_h / 2) / h), 0.12 / w, box_h / h, transform=fig.transFigure,
                                 linewidth=0.0 if kind != "inferred" else 0.5, facecolor=face,
                                 edgecolor=style.EXTERNAL if kind == "inferred" else "none",
                                 hatch="//////" if kind == "inferred" else None))
        fig.text((x + 0.16) / w, y / h, words, fontsize=style.SIZE["small"], color=style.SECONDARY, va="center",
                 ha="left")
        x += 0.16 + _width(fig, words, "small") + 0.12


def portal(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    y = _heading(fig, "b", src.words(
        "of {portal.removed} gene ids a portal’s change of release removed, Ensembl’s record had merged "
        "{portal.merged} into genes still present; one call restores {portal.idtrack_restored} of {portal.judged}"),
        left, right, top,
        "held-out removed human ids that can be judged by place; truth: by place, the old gene model against the "
        "genes of the new release")
    # the removed ids by what the record says of them (both halves), as one bar of the ids
    classes = src.table(CLASSES, **PORTAL, half="both")
    total = float(classes[0]["of"])
    merged = sum(float(r["ids"]) for r in classes if r["record_class"] == "merged_into_present")
    other = sum(float(r["ids"]) for r in classes if not r["record_class"].startswith("no_successor")) - merged
    none = total - merged - other
    x0 = left + INDENT
    width = right - x0 - 0.02
    tally = blank(fig, x0, y - 0.33, width, 0.3, xlim=(0, total), ylim=(-0.16, 0.14))
    tally.add_patch(Rectangle((0, -0.03), merged, 0.06, facecolor=style.HISTORY, edgecolor="none", zorder=3))
    D.tinted(tally, merged, -0.03, other, 0.06, "record", "another successor the record names")
    tally.add_patch(Rectangle((merged + other, -0.03), none, 0.06, facecolor=style.MUTED, edgecolor="none",
                              zorder=3))
    _text(tally, 0, 0.065, "the removed ids, by what Ensembl’s record says of them", "note", style.SECONDARY,
          va="bottom")
    _text(tally, 0, -0.06, "merged into a gene still present", "small", va="top")
    _text(tally, total, -0.06, "another successor; none", "small", style.SECONDARY, ha="right", va="top")

    # the routes: ids restored to the right gene, of the judged
    found = {r["policy"]: r for r in src.table(POLICIES, **PORTAL, half="sealed")}
    judged = float(found["idtrack_inferred"]["ids"])

    def count(policy: str, column: str = "right_by_place") -> float:
        return float(found[policy][column])

    def ends(policy: str) -> dict[str, float]:
        return {"low": count(policy, "right_by_place_lo") * judged, "high": count(policy, "right_by_place_hi") * judged}

    recorded = count("idtrack_recorded")
    items = [
        D.Row("the portal’s own rule", "usual", count("portal"), dated=False,
              text=src.words("{portal.rule_restored}"), **ends("portal")),
        D.Row("Ensembl’s record", "careful", count("sum_recorded_tiers"), rests="record", dated=True,
              sub="walked, both tiers, from the pin", text=src.words("{portal.walk_restored}"),
              **ends("sum_recorded_tiers")),
        D.Row("one call of IDTrack", "idtrack", count("idtrack_inferred"), bold=True, dated=True,
              parts=((recorded, "record"), (count("idtrack_inferred") - recorded, "inferred")),
              harm=count("idtrack_inferred", "other_gene_at_place") + count("idtrack_inferred", "elsewhere"),
              text=src.words("{portal.idtrack_restored}"), harm_text=src.words("{portal.idtrack_another_gene}"),
              **ends("idtrack_inferred")),
    ]
    labels = 1.08
    rows_top, rows_bottom = y - 0.52, bottom + 0.26
    ax = place(fig, x0 + labels, rows_bottom, right - x0 - labels - 0.6, rows_top - rows_bottom)
    D.rows(ax, items, limits=(0, judged), as_percent=False, ticks=(0, 300, 600), label_width=labels * 72 - 4,
           columns={"value": (20, src.words("restored,\nof {portal.judged}")), "harm": (40, "another\ngene")})
    _fills_line(fig, x0, bottom + 0.04)


# ---- c. pooling public datasets of one tissue ---------------------------------------------------------------------


ROUTES_C = (("name", "usual", False, "by name"), ("id", "other", False, "by gene id"),
            ("release_aware", "careful", True, "record walked"), ("idtrack", "idtrack", True, "IDTrack"))
"""The routes of panel c: the join by name (the usual route), by gene id, Ensembl's record walked from each
dataset's dated release (the careful route), and IDTrack's harmonizer."""


def pooling(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    name_lost = src.after("after.integration.all_twelve.name.lost")
    words = share_words(name_lost.k, name_lost.n)
    title = (f"pooling public datasets of one tissue by name loses {words} of the genes from the shared space"
             if words else "pooling public datasets of one tissue by name loses {aftk:after.integration.all_twelve."
                           "name.lost} of {aftn:after.integration.all_twelve.name.lost} genes from the shared space")
    y = _heading(fig, "c", src.words(title), left, right, top, src.words(
        "the open half only; truth: each row’s own gene id read by Ensembl’s record; every number of this panel is "
        "an analysis after the held-out half was opened (Supplementary Table 3); a classifier trained on the pooled "
        "space is unmoved ({aft:after.integration.classifier_harmonizer_minus_name} points, "
        "{aftlow:after.integration.classifier_harmonizer_minus_name} to "
        "{afthigh:after.integration.classifier_harmonizer_minus_name})"))
    space = src.table(SPACE, order="release")
    order = sorted({(int(r["k"]), r["added"], int(r["added_release"])) for r in space})
    ks = [k for k, _, _ in order]
    lo, hi = 8.0, 30000.0
    plot_left, plot_w = left + INDENT + 0.36, 0.9
    base = bottom + 0.34
    ax = place(fig, plot_left, base, plot_w, y - base - 0.1)
    ax.set_yscale("log")
    ax.set_ylim(lo, hi)
    ax.set_xlim(0.5, max(ks) + 0.5)
    ax.set_yticks([10, 100, 1000, 10000])
    ax.set_yticklabels(["10", "100", "1,000", "10,000"])
    ax.minorticks_off()
    ax.set_xticks([])
    ax.spines["bottom"].set_visible(False)
    style.quiet(ax)
    ax.set_ylabel("genes lost", fontsize=style.SIZE["small"], labelpad=2)
    labels = []
    for route, kind, dated, words in ROUTES_C:
        mine = sorted((int(r["k"]), float(r["lost"])) for r in space if r["route"] == route and int(r["k"]) >= 2)
        xs, ys = [k for k, _ in mine], [v for _, v in mine]
        if min(ys) <= 0:
            raise ValueError(f"{route}: a loss of zero cannot stand on the logarithmic axis")
        D.series(ax, xs, ys, kind, dated, size=2.6, weight="path" if kind == "idtrack" else "focus")
        row = f"after.integration.all_twelve.{route}.lost"
        number = "{aftk:" + row + "} of {aftn:" + row + "}" if route == "name" else "{aftk:" + row + "}"
        if route == "name":  # the one line far above the others: its words over it
            ax.annotate(src.words(f"{words} {number}"), (xs[0], ys[0]), xytext=(-2, 4), textcoords="offset points",
                        ha="left", va="bottom", fontsize=style.SIZE["small"], color=style.INK)
        else:
            labels.append((xs[-1], ys[-1], src.words(f"{words} {number}")))
    D.direct_labels(ax, labels, dx=4.0, gap=6.4, size=style.SIZE["small"])
    # the datasets as pages under the axis, in the order they are added, each group with its release
    under = blank(fig, plot_left, bottom + 0.02, plot_w, 0.3, xlim=(0.5, max(ks) + 0.5), ylim=(0, 0.3))
    groups: dict[int, list[int]] = {}
    for k, _, release in order:
        D.sheet(under, k, 0.25, width=4.6, height=6.2, lines=2)
        groups.setdefault(release, []).append(k)
    for release, members in groups.items():
        a, b = min(members), max(members)
        under.plot([a - 0.3, a - 0.3, b + 0.3, b + 0.3], [0.19, 0.17, 0.17, 0.19], color=style.MUTED,
                   linewidth=0.4)
        _text(under, (a + b) / 2, 0.16, str(release), "small", style.SECONDARY, ha="center", va="top")
    _text(under, 0.5 - 0.3, 0.16, "release", "small", style.SECONDARY, ha="right", va="top")
    _text(under, 0.5, 0.03, "datasets pooled, in order of their release", "small", style.SECONDARY)

    # one pair of datasets: the harmonizer against the join by gene id
    px = right - 0.34
    pair = place(fig, px, base, 0.16, y - base - 0.1)
    pair.set_yscale("log")
    pair.set_ylim(lo, hi)
    pair.set_xlim(-0.5, 0.5)
    pair.set_axis_off()
    for route, kind, dated in (("idtrack", "idtrack", True), ("id", "other", False)):
        row = src.after(f"after.integration.pairs.{route}.lost")
        pair.plot([0, 0], [row.low, row.high], color=style.ROUTE_GREY[kind], linewidth=style.LINE, zorder=2)
        D.mark(pair, 0, row.value, kind, dated, 3.4, z=6)
        pair.annotate(src.words(f"{{aft:after.integration.pairs.{route}.lost}}"), (0, row.value), xytext=(4, 0),
                      textcoords="offset points", ha="left", va="center", fontsize=style.SIZE["small"],
                      color=style.INK, annotation_clip=False)
    pair.text(0.5, hi * 2.6, "for two datasets\nthat share gene ids\nand an assembly,\njoin by gene id", ha="right",
              va="top", fontsize=style.SIZE["small"], color=style.INK, linespacing=1.1)


# ---- d. a classifier under a portal's names ----------------------------------------------------------------------


def classifier(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    y = _heading(fig, "d", src.words(
        "a cell-type classifier cannot find {uc_models.classifier_absent} of its {uc_models.classifier_genes} genes "
        "under a portal’s names, {uc_models.classifier_weight_share} of its weight"), left, right, top, src.words(
        "held-out models; a name found is not a gene judged right; {uc_models.classifier_clone_based} of the absent "
        "are clone-based names; the routes’ labels differ by a fraction of a point and are not ranked"))
    # the default model's weight, the absent share open
    model = _one(src.table(MODELS, model=DEFAULT_MODEL), DEFAULT_MODEL)
    absent = float(model["absent_weight_share"])
    x0 = left + INDENT
    wax = blank(fig, x0, y - 0.24, right - x0 - 0.04, 0.2, xlim=(0, 1), ylim=(0, 0.2))
    wax.add_patch(Rectangle((0, 0.03), 1 - absent, 0.05, facecolor=style.MUTED, edgecolor="none"))
    wax.add_patch(Rectangle((1 - absent, 0.03), absent, 0.05, facecolor=style.PAPER, edgecolor=style.SECONDARY,
                            linewidth=0.5))
    _text(wax, 0, 0.14, "the default model’s weight", "small", style.SECONDARY)
    _text(wax, 1, 0.14, "absent", "small", style.SECONDARY, ha="right")

    pooled = {r["route"]: r for r in src.table(POOLED, organism="homo_sapiens", fold="sealed")}

    def held(key: str, route: str, label: str, kind: str, **kw) -> D.Row:
        row = pooled[route]
        return D.Row(label, kind, float(row["share"]), low=float(row["lower"]), high=float(row["upper"]),
                     text=src.words("{valk:" + key + "}"), **kw)

    recorded = float(pooled["idtrack_recorded:given"]["share"])
    whole = float(pooled["idtrack_inferred:given"]["share"])
    items = [
        held("uc_models.classifier_updater_back_share", "updater", "an updater", "usual", dated=False),
        held("uc_models.classifier_release_back_share", "release_dated", "dated release", "other", dated=True,
             rests="record"),
        held("uc_models.classifier_archives_back_share", "release_latest", "every release", "careful", dated=True,
             rests="record"),
        held("uc_models.classifier_idtrack_back_share", "idtrack_inferred:given", "one call", "idtrack", dated=True,
             bold=True, parts=((recorded, "record"), (whole - recorded, "inferred"))),
    ]
    labels = 0.78
    rows_top, rows_bottom = y - 0.4, bottom + 0.6
    ax = place(fig, x0 + labels, rows_bottom, right - x0 - labels - 0.36, rows_top - rows_bottom)
    D.rows(ax, items, limits=(0, 1), ticks=(0, 0.5, 1), label_width=labels * 72 - 3,
           xlabel="absent features, a name found",
           columns={"value": (25, src.words("of {valn:uc_models.classifier_idtrack_back_share}"))})
    ax.xaxis.label.set_fontsize(style.SIZE["small"])
    # the labels, read under the release a deposit states, against exact matching
    D.note(fig, _wrap(fig, src.words(
        "labels: read under the release a deposit states, {valc:uc_models.accuracy_careful_minus_exact} points "
        "({vallow:uc_models.accuracy_careful_minus_exact} to {valhigh:uc_models.accuracy_careful_minus_exact}) more "
        "cells as their authors labeled them than with exact matching ({uc_models.accuracy_careful_deposits} "
        "deposits)"), right - x0, "small"), x0, bottom + 0.3, size="small", color=style.INK)


# ---- e. a model's own tutorial ------------------------------------------------------------------------------------


def tutorial(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    y = _heading(fig, "e", src.words(
        "a model’s own tutorial leaves {uc_models.tutorial_padded} of its {uc_models.tutorial_targets} perturbed "
        "genes outside its vocabulary"), left, right, top, src.words(
        "open half; reading the targets did not improve the model’s output ({uc_models.tutorial_output_difference}; "
        "lower in {aftk:after.uc_models.tutorial_conditions_lower} of "
        "{aftn:after.uc_models.tutorial_conditions_lower} conditions: analysis after the held-out half was opened, "
        "Supplementary Table 3)"))
    x0 = left + INDENT
    width = right - x0 - 0.02
    targets = src.table(TARGETS, fold="open")
    n_padded = sum(r["padded_exact"] == "yes" for r in targets)
    columns = 29
    pitch = min(0.05, width / columns)
    ux = blank(fig, x0, y - 0.25, width, 0.22, xlim=(0, width), ylim=(0, 0.22))
    _text(ux, 0, 0.2, "the tutorial’s perturbed genes; open: padded", "small", style.SECONDARY)
    D.units(ux, 0.0, 0.16, ((len(targets) - n_padded, "ink", "given a token"), (n_padded, "open", "padded")),
            columns=columns, pitch=pitch, size=pitch * 0.72, key=None)
    # the perturbed cells, those whose target is padded open
    cells = float(_raw(src, "uc_models.tutorial_cells"))
    cells_padded = float(_raw(src, "uc_models.tutorial_cells_padded"))
    cx = blank(fig, x0, y - 0.46, width, 0.2, xlim=(0, 1), ylim=(0, 0.2))
    cx.add_patch(Rectangle((0, 0.12), 1 - cells_padded / cells, 0.05, facecolor=style.INK, edgecolor="none"))
    cx.add_patch(Rectangle((1 - cells_padded / cells, 0.12), cells_padded / cells, 0.05, facecolor=style.PAPER,
                           edgecolor=style.SECONDARY, linewidth=0.5))
    _text(cx, 0, 0.05, src.words("perturbed cells; open: {uc_models.tutorial_cells_padded} of "
                                 "{uc_models.tutorial_cells}"), "small", style.SECONDARY)
    total = float(_raw(src, "uc_models.tutorial_targets"))
    items = [
        D.Row("a two-line recipe", "other", float(_raw(src, "uc_models.tutorial_restored_recipe")),
              rests=None, text=src.words("{uc_models.tutorial_restored_recipe}"), dated=True),
        D.Row("one call", "idtrack", float(_raw(src, "uc_models.tutorial_restored_idtrack")), rests="record",
              bold=True, text=src.words("{uc_models.tutorial_restored_idtrack}"), dated=True),
    ]
    labels = 0.82
    rows_top = y - 0.6
    ax = place(fig, x0 + labels, rows_top - 0.24, right - x0 - labels - 0.3, 0.24)
    D.rows(ax, items, limits=(0, total), as_percent=False, axis=False, label_width=labels * 72 - 3,
           columns={"value": (20, "read")})
    # the model's output on the conditions concerned, with the targets read and with the padding, on one axis
    out = place(fig, x0 + 0.1, rows_top - 0.47, right - x0 - 0.72, 0.1)
    out.set_xlim(0, 1)
    out.set_ylim(0, 1)
    out.spines["left"].set_visible(False)
    out.set_yticks([])
    out.set_xticks([0, 0.5, 1])
    out.set_xticklabels(["0", "0.5", "1"])
    style.quiet(out)
    out.set_xlabel(src.words("the model’s output: the correlation of\nthe predicted change, "
                             "{uc_models.tutorial_output_conditions} conditions"), fontsize=style.SIZE["small"],
                   labelpad=1, loc="left")
    for key, kind, dated, words, side in (("uc_models.tutorial_output_read", "idtrack", True, "targets read", -1),
                                          ("uc_models.tutorial_output_exact", "usual", False, "padded", 1)):
        value = float(_raw(src, key))
        D.mark(out, value, 0.3, kind, dated, 3.6)
        out.annotate(src.words(f"{words} {{{key}}}"), (value, 0.3), xytext=(side * 2, 6),
                     textcoords="offset points", ha="right" if side < 0 else "left", va="bottom",
                     fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)


# ---- f. symbol-keyed vocabularies ---------------------------------------------------------------------------------


def counts(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    y = _heading(fig, "f", src.words(
        "symbol-keyed model vocabularies do not receive {vocabularies.counts_missed_old} of the counts of a dataset "
        "of 2016"), left, right, top,
        "open bar: the counts under names a vocabulary does not hold; blue: the part Ensembl’s record, walked, puts "
        "back")
    x0 = left + INDENT
    labels = 0.52
    span = right - x0 - labels - 0.02
    pitch = span / 3
    rows_top, rows_bottom = y - 0.27, bottom + 0.62
    for c, (year, dataset) in enumerate(DATASETS):
        ax = place(fig, x0 + labels + c * pitch + 0.02, rows_bottom, pitch - 0.07, rows_top - rows_bottom)
        ax.set_xlim(0, 0.15)
        ax.set_ylim(0, len(VOCABS))
        ax.spines["left"].set_visible(False)
        ax.set_yticks([])
        ax.set_xticks([0, 0.1])
        ax.set_xticklabels(["", "10%"])
        style.quiet(ax)
        ax.set_title(year, fontsize=style.SIZE["tick"], color=style.INK, pad=2, loc="left")
        for k, (words, vocab) in enumerate(VOCABS):
            found = _one(src.table(INPUTS, vocab=vocab, dataset=dataset, reference="walk", half="both"),
                         f"{vocab} {dataset}")
            lost, back = float(found["dropped_counts_share"]), float(found["restorable_counts_share"])
            yc = len(VOCABS) - k - 0.5
            ax.add_patch(Rectangle((0, yc - 0.22), 0.15, 0.44, facecolor=style.LANE, edgecolor="none", zorder=1))
            ax.add_patch(Rectangle((0, yc - 0.22), back, 0.44, facecolor=style.HISTORY, edgecolor="none", zorder=3))
            ax.add_patch(Rectangle((0, yc - 0.22), lost, 0.44, facecolor="none", edgecolor=style.INK,
                                   linewidth=0.5, zorder=4))
            if c == 0:
                ax.annotate(words, (0, yc), xytext=(-4, 0), textcoords="offset points", ha="right", va="center",
                            fontsize=style.SIZE["tick"], color=style.INK, annotation_clip=False)
    D.note(fig, "the vendor’s datasets, by year:", x0, rows_top + 0.2, size="small")
    # the ranges, once per group of datasets
    D.note(fig, src.words("2016: {vocabularies.counts_missed_old} not received,\n{vocabularies.counts_back_old} "
                          "put back\n2018 and 2021: {vocabularies.counts_missed_later} not\nreceived, "
                          "{vocabularies.counts_back_later} put back"), x0, rows_bottom - 0.2, size="small",
           color=style.INK)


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


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    fig.canvas.draw()  # a renderer, for the widths of words
    _or_awaited(fig, "a", (LEFT, RIGHT, HEIGHT - 0.03, 4.25), "the cases of the frozen lists", opening, src,
                HEIGHT - 0.03, 4.25)
    _or_awaited(fig, "b", (LEFT, 2.70, 4.17, 2.36), "the portal’s removed ids", portal, src, LEFT, 2.70, 4.17,
                2.36)
    _or_awaited(fig, "c", (2.76, RIGHT, 4.17, 2.36), "the pooled datasets", pooling, src, 2.76, RIGHT, 4.17, 2.36)
    _or_awaited(fig, "d", (LEFT, 1.93, 2.26, 0.0), "the classifier’s genes", classifier, src, LEFT, 1.93, 2.26, 0.0)
    _or_awaited(fig, "e", (1.99, 3.63, 2.26, 0.0), "the model’s tutorial", tutorial, src, 1.99, 3.63, 2.26, 0.0)
    _or_awaited(fig, "f", (3.69, RIGHT, 2.26, 0.0), "the vocabularies’ counts", counts, src, 3.69, RIGHT, 2.26, 0.0)
    return fig
