"""Supplementary Figure 7 of the paper: CellTypist's models, scGPT's tutorial and four vocabularies keyed by symbol,
against gene lists of another date.

- a, the weight of each of CellTypist's models on the features that CELLxGENE Discover's names lack (`weights`);
- b, per held-out human model, the absent features for which IDTrack finds a name of the portal, less the tables
  of every release, the newest archive listing each name (`reach`);
- c, per deposit, the share of cells the classifier labels as their authors did, each route less the matching at the
  release the deposit states; the call of IDTrack drawn is the one given that release, and the note states beside
  its difference that of the call given no release, which Figure 7d draws, each difference with the deposits it
  rests on, sorted populations and GEO series (`labels`; the deposits' differences are `deposit_points`, their
  kinds `_label_units`);
- d, across the sheet, scGPT's own perturbation tutorial: its perturbed genes, those exact matching pads dashed, and
  the targets the careful route and IDTrack find a token for (`targets`);
- e, the tutorial's three seeds and each condition whose target exact matching pads: the model's output with the
  target padded and with the target found, and under the seeds the differences pooled, with the interval over
  targets and the Student's t interval over the seeds, and the control (`outputs`; the conditions are
  `conditions`);
- f, four vocabularies keyed by symbol: the counts of three datasets that each does not receive, and the part that
  Ensembl's record restores (`vocabularies`).

Sources: the experiments `uc_models` (docs/experiments/uc_models.md), its tables of models, routes and the tutorial's
screen and fine-tuning, and `vocabularies`. Panel a holds no answer of IDTrack (both halves); panel b is of the
held-out models; panels c and e draw per deposit and per condition what the rows of the table of analyses made after
the opening summarize, and print only those rows and the stated keys `uc_models.*`; panel d prints the stated keys
`uc_models.tutorial_*`; panel f prints the stated keys `vocabularies.*`.
"""
from __future__ import annotations

from pathlib import Path

from matplotlib.patches import Rectangle

from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources, framed

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "STATED", "conditions", "deposit_points", "draw", "outputs", "targets",
           "vocabularies"]

HEIGHT = 7.0
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 6
"""The lettered panels a to f."""
HEADLINE = ("CellTypist's models, scGPT's tutorial and four vocabularies against gene lists of another date: the "
            "absent weight of each model, the labels per deposit and route, the tutorial's targets and its output "
            "per seed and condition, and the counts that vocabularies keyed by symbol miss.")
LEFT = style.MARGIN + 0.012
"""The sheet's left edge of type: the least margin and a little more, so that no glyph stands within 0.04 in of
the trim."""
RIGHT = style.WIDTH - style.MARGIN - 0.012
INDENT = 0.16
"""Where a panel's title stands right of its letter (`draw.heading`)."""

TABLES = "results/experiments/uc_models/derived/tables/{label}/"
SEALED = "results/experiments/sealed/uc_models/derived/tables/{label}/"
MODELS = TABLES + "portal_models.tsv"
MODELS_HELD = SEALED + "portal_models_sealed.tsv"
ROUTES = TABLES + "classify_routes.tsv"
ROUTES_HELD = SEALED + "classify_routes_sealed.tsv"
CONDITIONS = SEALED + "finetune_conditions.tsv"
TARGETS = TABLES + "finetune_inputs_targets.tsv"
"""The tutorial's perturbed genes, one row each, with whether exact matching, its own rule, pads it
(`padded_exact`)."""
SCREEN = TABLES + "perturb_routes.tsv"
"""The tutorial's screen by every route: the targets each feeds the model (`targets_fed`)."""
LOWER = "after.uc_models.tutorial_conditions_lower"
"""The row of the table of analyses made after the opening that panel e's title states: the tutorial's test
conditions in which the output with the targets found is lower than with them padded, of the conditions."""
DEFAULT_MODEL = "Immune_All_Low"
"""The classifier's default model (the model its documentation loads first)."""
ORGANISMS = (("homo_sapiens", "human"), ("mus_musculus", "mouse"))
EVERY_RELEASE = "release_latest"
"""The route of the tables of every release (each name read at the newest release whose table lists it, then walked
to the portal's release): the careful route of the task, and the comparison of the after-opening rows
`after.uc_models.reach_models_*`."""
ONE_CALL = "idtrack_inferred:given"
"""The call of IDTrack that panel c draws: given the release the deposit states (else the release its list dates
to). Its difference from the reading at that release is the row `GIVEN`; the call given no release, which Figure 7d
draws, is the row `UNDATED`."""
GIVEN = "after.uc_models.labels_idtrack_minus_reference"
UNDATED = "after.uc_models.labels.idtrack_undated.minus_reference"
LABEL_ROUTES = (("exact", "usual", False, "exact matching", 3.6), ("updater", "usual", False, "an updater", 2.2),
                (ONE_CALL, "idtrack", True, "IDTrack, given the release", 3.2))
"""The routes of panel c beside its reference: (route, kind of mark, dated, words, the mark's size). Exact matching
and an updater are both the usual route and carry its diamond, as on every sheet (Figure 7d); on this one axis the
updater's is the smaller."""
VOCABULARY_INPUTS = "results/experiments/vocabularies/derived/scores/inputs.tsv"
DATASETS = (("2016", "tenx_hg19_110"), ("2018", "tenx_grch38_300"), ("2021", "tenx_grch38_2020a"))
"""The 10x Genomics datasets of panel f, by the year of their list (the vocabularies experiment's roster)."""
VOCABS = (("scGPT", "scgpt_vocab"), ("scFoundation", "scfoundation"), ("UCE", "uce"), ("CellFM", "cellfm"))
"""The four vocabularies keyed by symbol that the keys `vocabularies.counts_*` are of."""
METRIC = "pearson_de_delta"
"""The tutorial's endpoint fixed before the run: the correlation of the predicted change of the most changed genes."""


# ---- what the panels share ----------------------------------------------------------------------------------------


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
    return ax.text(x, y, text, fontsize=style.SIZE[size], color=color, linespacing=1.12, **kw)


def _one(rows: list[dict[str, str]], what: str) -> dict[str, str]:
    if len(rows) != 1:
        raise ValueError(f"{what}: {len(rows)} rows, not one")
    return rows[0]


def _axis(ax, *, y: bool = False) -> None:
    """A quiet axis with one drawn spine: the bottom one, or the left one where `y`."""
    ax.spines["left" if not y else "bottom"].set_visible(False)
    if y:
        ax.set_xticks([])
    else:
        ax.set_yticks([])
    ax.patch.set_visible(False)
    style.quiet(ax)


def _spread(ys: list[float], gap: float) -> list[float]:
    """Positions for labels at `ys` (in the same units as `gap`) so that no two stand closer than `gap`: each label
    stays at its point where it can, a run of crowded labels is centred on the run's points."""
    order = sorted(range(len(ys)), key=lambda i: ys[i])
    placed = [ys[i] for i in order]
    for _ in range(50):
        moved = False
        for k in range(1, len(placed)):
            if placed[k] - placed[k - 1] < gap - 1e-9:
                middle = (placed[k] + placed[k - 1]) / 2
                placed[k - 1], placed[k] = middle - gap / 2, middle + gap / 2
                moved = True
        if not moved:
            break
    out = [0.0] * len(ys)
    for i, y in zip(order, placed):
        out[i] = y
    return out


def _name(name: str) -> str:
    """A model's or a deposit's name as set: its underscores as spaces, two words run together parted where a
    capital begins the second, a token of one letter and a cluster of differentiation (`cd` and a number) in
    capitals."""
    import re

    words = re.sub(r"(?<=[a-z])(?=[A-Z][a-z])", " ", name.replace("_", " ")).split(" ")
    return " ".join(w.upper() if len(w) == 1 or (w[:2] == "cd" and w[2:].isdigit()) else w for w in words)


def _tall(fig, title: str, note: str, width: float) -> float:
    """The height a heading takes (`draw.heading`, its title and note broken to `width` inches)."""
    lines = _wrap(fig, title, width - INDENT, "title", bold=True).count("\n") + 1
    notes = _wrap(fig, note, width - INDENT, "note").count("\n") + 1
    return style.LEAD["title"] * lines + 0.012 + style.LEAD["note"] * notes


# ---- a. the weight a portal's names cannot find, model by model ---------------------------------------------------


def weights(fig, src: Sources, top: float) -> float:
    y = _heading(fig, "a", src.words(
        "the features that CELLxGENE Discover’s names lack carry a median "
        "{uc_models.classifier_median_weight_share} of the weight of CellTypist’s {uc_models.classifier_models} "
        "human models, up to {uc_models.classifier_max_weight_share}"), LEFT, RIGHT, top, src.words(
        "the portal’s names lack {uc_models.classifier_absent} of the default model’s {uc_models.classifier_genes} "
        "genes, {uc_models.classifier_weight_share} of its weight; {uc_models.classifier_clone_based} have clone-based "
        "names"))
    models = {organism: sorted(src.table(MODELS, organism=organism), key=lambda r: -float(r["absent_weight_share"]))
              for organism, _ in ORGANISMS}
    n = sum(len(m) for m in models.values())
    gap = 3
    x0 = LEFT + INDENT + 0.3
    width = RIGHT - x0 - 0.02
    height = 0.42
    plot_top = y - 0.22
    ax = place(fig, x0, plot_top - height, width, height)
    ax.set_xlim(-0.8, n + gap - 0.2)
    ax.set_ylim(0, 0.4)
    ax.set_yticks([0, 0.1, 0.2, 0.3, 0.4])
    ax.set_yticklabels(["0", "10", "20", "30", "40%"])
    _axis(ax, y=True)
    ax.spines["bottom"].set_visible(True)
    ax.tick_params(axis="x", length=0)
    if max(float(r["absent_weight_share"]) for m in models.values() for r in m) > 0.4:
        raise ValueError("a model's absent weight passes the axis")
    x = 0.0
    for organism, words in ORGANISMS:
        rows = models[organism]
        start = x
        for row in rows:
            share = float(row["absent_weight_share"])
            default = row["model"] == DEFAULT_MODEL
            ax.add_patch(Rectangle((x - 0.36, 0), 0.72, share, facecolor=style.INK if default else style.MUTED,
                                   edgecolor="none", zorder=3))
            if default:
                ax.annotate("the default model", (x, share), xytext=(0, 4), textcoords="offset points",
                            ha="center", va="bottom", fontsize=style.SIZE["small"], color=style.INK,
                            arrowprops=dict(arrowstyle="-", color=style.INK, linewidth=style.LINE,
                                            shrinkA=0, shrinkB=1), annotation_clip=False)
            x += 1
        if organism == "homo_sapiens":
            top_model = rows[0]
            ax.annotate(_name(top_model["model"]), (start, float(top_model["absent_weight_share"])),
                        xytext=(4, -1), textcoords="offset points", ha="left", va="top",
                        fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
            median = float(src.values.values["uc_models.classifier_median_weight_share"].raw)
            ax.plot([start - 0.5, x - 0.5], [median] * 2, color=style.INK, linewidth=style.LINE,
                    dashes=(2, 1.5), zorder=4)
            ax.annotate("median, human", (x - 0.5, median), xytext=(0, 1.5), textcoords="offset points",
                        ha="right", va="bottom", fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)
        ax.annotate(f"{words} models", ((start + x - 1) / 2, 0), xytext=(0, -3),
                    textcoords="offset points", ha="center", va="top", fontsize=style.SIZE["small"],
                    color=style.SECONDARY, annotation_clip=False)
        x += gap
    ax.set_xticks([])
    D.axis_title(fig, LEFT + INDENT - 0.02, plot_top + 0.16, "weight on absent features", ha="left",
                 transform=fig.dpi_scale_trans, linespacing=1.18)
    return plot_top - height - 0.15


# ---- b. what IDTrack finds beyond the tables of every release, per held-out model -------------------------------


def _reach_words(src: Sources) -> tuple[str, str]:
    title = src.words(
        "IDTrack finds the portal’s name for more absent features than the tables of every release in "
        "{aftk:after.uc_models.reach_models_more} of {aftn:after.uc_models.reach_models_more} human models")
    note = src.words(
        "fewer in {aftk:after.uc_models.reach_models_fewer}, as many in {aftk:after.uc_models.reach_models_level}")
    return title, note


def reach(fig, src: Sources, top: float, left: float, right: float, start: float) -> float:
    """Panel b, its rows from `start` (inches) down."""
    more, fewer, level = (src.after(f"after.uc_models.reach_models_{w}") for w in ("more", "fewer", "level"))
    title, note = _reach_words(src)
    _heading(fig, "b", title, left, right, top, note)
    y = start
    rows = src.table(MODELS_HELD, organism="homo_sapiens", fold="sealed", seen="0")
    diff = {r["model"]: int(r[f"reached_{ONE_CALL}"]) - int(r[f"reached_{EVERY_RELEASE}"]) for r in rows}
    counted = (sum(d > 0 for d in diff.values()), sum(d < 0 for d in diff.values()),
               sum(d == 0 for d in diff.values()))
    if counted != (more.k, fewer.k, level.k) or len(rows) != more.n:
        raise ValueError(f"the models drawn count {counted} of {len(rows)}, the after-opening rows "
                         f"{(more.k, fewer.k, level.k)} of {more.n}")
    order = sorted(diff, key=lambda m: (diff[m], m))
    labels = 1.42
    x0 = left + INDENT + labels
    pitch = 0.09
    plot_top = y
    height = pitch * len(order)
    ax = place(fig, x0, plot_top - height, right - x0 - 0.06, height)
    most = max(diff.values())
    least = min(diff.values())
    span = (min(-5, least - 1), max(75, most + 2))
    ax.set_xlim(*span)
    ax.set_ylim(0, len(order))
    ax.set_xticks([0, 25, 50, 75])
    _axis(ax)
    ax.axvline(0, color=style.HAIRLINE, linewidth=style.LINE, zorder=1)
    for k, model in enumerate(order):
        yc = k + 0.5
        d = diff[model]
        ax.plot([0, d], [yc, yc], color=style.INK, linewidth=style.THREAD["context"], zorder=3,
                solid_capstyle="butt")
        D.mark(ax, d, yc, "idtrack", True, 2.6)
        ax.annotate(_name(model), (span[0], yc), xytext=(-3, 0), textcoords="offset points", ha="right",
                    va="center", fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)
    ax.set_xlabel("features named, IDTrack minus\nthe newest archive listing each name", labelpad=1, ha="right", x=1.0)
    return plot_top - height - 0.42


# ---- c. the labels per deposit, each route against the release the deposit states --------------------------------


STATED = "release_stated"
"""A deposit's reference where it states its release: the matching at that release (else the release its list dates
to)."""


def deposit_points(src: Sources, call: str, routes: tuple[str, ...]):
    """The deposits not seen before the freeze that `call` (a call of IDTrack, a route of the experiment's tables)
    labels, in both halves: their names in order, for each the cells every route of `routes` labels as their authors
    did less those of the deposit's reference (the matching at the release it states, else at the release its list
    dates to), in points, and each deposit's reference. Figure 7d draws them for the call given no release."""
    found: dict[tuple[str, str], dict[str, str]] = {}
    for path in (ROUTES, ROUTES_HELD):
        for row in src.table(path, reading="cell", level="lineage", seen="0"):
            if row["share_right"]:
                found.setdefault((row["unit"], row["route"]), row)
    units = sorted(u for u, route in found if route == call)
    reference = {u: found[(u, call)]["reference"] for u in units}
    points = {u: {route: 100 * (float(found[(u, route)]["share_right"])
                                - float(found[(u, reference[u])]["share_right"]))
                  for route in routes if (u, route) in found} for u in units}
    return units, points, reference


def _label_units(src: Sources) -> tuple[int, int]:
    """The deposits panel c draws, as (sorted populations of 10x Genomics, GEO series): the populations are the
    deposits the careful route's stated difference rests on, so their count must be that key's."""
    drawn, _, _ = deposit_points(src, ONE_CALL, (ONE_CALL,))
    series = sum(u.startswith("GSE") for u in drawn)
    populations = len(drawn) - series
    if populations != int(src.raw("uc_models.accuracy_careful_deposits")):
        raise ValueError(f"{populations} populations drawn, the careful route's difference rests on "
                         f"{src.raw('uc_models.accuracy_careful_deposits')}")
    return populations, series


def _labels_words(src: Sources) -> tuple[str, str]:
    populations, series = _label_units(src)
    return ("with IDTrack’s matches, CellTypist labels cells as well as with matching at the deposit’s release",
            src.words(
                f"IDTrack minus the line: given the release {{aft:{GIVEN}}} ({{aftlow:{GIVEN}}} to "
                f"{{afthigh:{GIVEN}}}), given no release {{aft:{UNDATED}}} ({{aftlow:{UNDATED}}} to "
                f"{{afthigh:{UNDATED}}}); {populations} sorted populations and {series} GEO series. The line minus "
                "exact matching: {valc:uc_models.accuracy_careful_minus_exact} "
                "({vallow:uc_models.accuracy_careful_minus_exact} to {valhigh:uc_models.accuracy_careful_minus_exact})"
                f"; the {populations} populations"))


def labels(fig, src: Sources, top: float, left: float, right: float, start: float) -> float:
    """Panel c, its rows from `start` (inches) down."""
    title, note = _labels_words(src)
    _heading(fig, "c", title, left, right, top, note)
    y = start
    drawn, points, _ = deposit_points(src, ONE_CALL, tuple(route for route, *_ in LABEL_ROUTES))
    after = src.after(GIVEN)
    if len(drawn) != after.n:
        raise ValueError(f"{len(drawn)} deposits drawn, the after-opening row counts {after.n}")
    groups = ((None, [u for u in drawn if u.startswith("GSE")] + [u for u in drawn if not u.startswith("GSE")]),)
    width_labels = 0.86
    x0 = left + INDENT + width_labels
    pitch = 0.128
    plot_top = y
    rows_n = sum(len(g) for _, g in groups)
    height = pitch * rows_n + 0.03
    ax = place(fig, x0, plot_top - height, right - x0 - 0.04, height)
    values = [v for p in points.values() for v in p.values()]
    span = (min(-8, min(values) - 0.5), max(6, max(values) + 0.5))
    ax.set_xlim(*span)
    ax.set_ylim(0, height)
    ax.set_xticks([-5, 0, 5])
    ax.set_xticklabels(["−5", "0", "+5"])
    _axis(ax)
    ax.axvline(0, color=style.INK, linewidth=style.LINE, zorder=1)
    yy = height
    yy -= 0.015
    for _, members in groups:
        for u in members:
            yy -= pitch
            yc = yy + pitch / 2
            ax.plot(span, [yc, yc], color=style.LANE, linewidth=style.THREAD["context"], zorder=0)
            for route, kind, dated, _, size in LABEL_ROUTES:
                if route in points[u]:
                    D.mark(ax, points[u][route], yc, kind, dated, size, z=7 if route == ONE_CALL else 6)
            ax.annotate(_name(u), (span[0], yc), xytext=(-3, 0), textcoords="offset points", ha="right",
                        va="center", fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)
    ax.set_xlabel("cells labeled as their authors did, points from\nthe line: matching at the deposit’s release",
                  labelpad=1, x=0.32)
    # the routes' marks
    lead = style.LEAD["small"]
    key = blank(fig, left + INDENT, plot_top - height - 0.44 - 2 * lead, right - left - INDENT, 2 * lead,
                xlim=(0, right - left - INDENT), ylim=(0, 2 * lead))
    x, line = 0.0, 1.5
    for route, kind, dated, words, size in LABEL_ROUTES:
        if kind == "idtrack":
            x, line = 0.0, 0.5
        D.mark(key, x + 0.04, line * lead, kind, dated, size)
        _text(key, x + 0.11, line * lead, words, "small", style.SECONDARY)
        x += 0.11 + _width(fig, words, "small") + 0.14
    return plot_top - height - 0.44 - 2 * lead


# ---- d. the tutorial's targets ---------------------------------------------------------------------------------


def _targets_title(src: Sources) -> str:
    return src.words("scGPT’s tutorial pads {uc_models.tutorial_padded} of its {uc_models.tutorial_targets} "
                     "target genes; read by IDTrack, {uc_models.tutorial_restored_idtrack} are in the vocabulary")


TARGET_COLUMNS = 36
"""The squares of a row of panel d's unit chart, one per perturbed gene."""
CAREFUL_WORDS = "by gene ID, else the updater’s symbol"
"""Panel d's words for the careful route of the tutorial's task, the two-line recipe (`two_line`): the gene ID in the
vocabulary's table, else the updater's symbol."""


def targets(fig, src: Sources, top: float, left: float, right: float) -> float:
    """Panel d, across the sheet: scGPT's own perturbation tutorial. The title: its perturbed genes that exact matching,
    the tutorial's own rule, pads (leaves outside the vocabulary) and those inside the vocabulary once IDTrack has
    read them. Under it, left, one square per perturbed gene, a padded one the dashed open square of what is lost
    (`draw.units`), with the perturbed cells of the padded genes in words; right, the targets inside the vocabulary
    after the careful route fixed for the task (the gene ID in the vocabulary's table, else the updater's symbol: the
    two-line recipe) and after IDTrack, as two counts. Returns the height under the panel."""
    y = _heading(fig, "d", _targets_title(src), left, right, top)
    x0 = left + INDENT
    genes = src.table(TARGETS, fold="open")
    padded = sum(r["padded_exact"] == "yes" for r in genes)
    stated = (src.raw("uc_models.tutorial_padded"), src.raw("uc_models.tutorial_targets"))
    if None not in stated and (padded, len(genes)) != tuple(float(v) for v in stated):
        raise ValueError("the perturbed genes drawn are not those of the stated keys")
    pitch = 0.066
    wide = TARGET_COLUMNS * pitch
    tall = -(-len(genes) // TARGET_COLUMNS) * pitch  # the height of the unit chart: its rows
    chart_top = y - 0.06
    ux = blank(fig, x0, chart_top - tall, wide, tall, xlim=(0, wide), ylim=(0, tall))
    # one square per gene: in ink, given a token; padded, the dashed open square of what is lost (`draw.units`)
    D.units(ux, 0.0, tall, [(len(genes) - padded, "ink", ""), (padded, "lost", "")], columns=TARGET_COLUMNS,
            pitch=pitch, size=pitch * 0.72, key=None)
    under = D.note(fig, src.words("dashed: padded; {uc_models.tutorial_cells_padded} of {uc_models.tutorial_cells} "
                                  "cells", bare="dashed: padded"), x0, chart_top - tall - 0.035, color=style.SECONDARY)
    # the targets inside the vocabulary after each route, right of the squares
    fed = {r["route"]: float(r["targets_fed"]) for r in src.table(SCREEN, fold="open")}
    for route, key in (("idtrack_inferred:given", "uc_models.tutorial_restored_idtrack"),
                       ("two_line", "uc_models.tutorial_restored_recipe")):
        stated = src.raw(key)
        if stated is not None and fed[route] != float(stated):
            raise ValueError(f"the targets the route {route} finds are not those of the stated key {key}")
    lead = style.LEAD["label"] + 0.004
    tx0 = x0 + wide + 0.3
    block = blank(fig, tx0, chart_top - 3 * lead, right - tx0, 3 * lead, xlim=(0, right - tx0), ylim=(-3 * lead, 0))
    _text(block, 0.0, -lead / 2, "targets in the vocabulary", "note", style.SECONDARY)
    cx = right - tx0 - 0.02
    for k, (kind, words, key, bold) in enumerate(
            (("careful", CAREFUL_WORDS, "uc_models.tutorial_restored_recipe", False),
             ("idtrack", "IDTrack", "uc_models.tutorial_restored_idtrack", True))):
        yy = -(k + 1.5) * lead
        weight = {"fontweight": "bold"} if bold else {}
        D.mark(block, 0.045, yy, kind, True, 3.3)
        _text(block, 0.13, yy, words, "label", **weight)
        _text(block, cx, yy, src.words("{" + key + "}"), "label", ha="right", **weight)
    if _width(fig, CAREFUL_WORDS, "label") + 0.13 + 0.3 > right - tx0:
        raise ValueError("the careful route's words of panel d run into its count")
    return min(under, chart_top - 3 * lead)


# ---- e. the tutorial: every seed and condition ---------------------------------------------------------------------


def conditions(src: Sources) -> dict[str, list[tuple[str, float, float]]]:
    """Per seed, each condition whose target exact matching pads: (target, the output with the targets padded, with
    them read), from the tutorial's conditions; each seed's mean difference is checked against its after-opening
    row."""
    rows = src.table(CONDITIONS)
    exact = {(r["seed"], r["condition"]): r for r in rows if r["arm"] == "exact" and r["padded_exact"] == "yes"}
    read = {(r["seed"], r["condition"]): r for r in rows if r["arm"] == "read"}
    out: dict[str, list[tuple[str, float, float]]] = {}
    for (seed, condition), row in sorted(exact.items()):
        if (seed, condition) not in read:
            raise ValueError(f"seed {seed}, {condition}: no output with the targets read")
        out.setdefault(seed, []).append((row["target"], float(row[METRIC]),
                                         float(read[(seed, condition)][METRIC])))
    for seed, items in out.items():
        mean = sum(b - a for _, a, b in items) / len(items)
        stored = src.after(f"after.uc_models.tutorial_difference_seed_{seed}")
        if abs(mean - stored.value) > 5e-4 or len(items) != stored.n:
            raise ValueError(f"seed {seed}: the conditions drawn give {mean:.4f} over {len(items)}, the "
                             f"after-opening row {stored.value} over {stored.n}")
    return out


def outputs(fig, src: Sources, top: float, left: float, right: float) -> float:
    """Panel e: per seed, each condition whose target the tutorial pads, its output with the target padded and with
    the target found by IDTrack, joined by a line and named at its end; over each seed its mean difference. The
    title: the conditions in which the output is lower with the target found than with it padded (`LOWER`, checked
    against the conditions drawn). Under the seeds, in words, the difference pooled over these conditions with its
    interval over targets and the Student's t interval over the seeds, and the control, the conditions whose targets
    both runs feed."""
    pairs = conditions(src)
    lower = src.after(LOWER)
    drawn_lower = sum(b < a for items in pairs.values() for _, a, b in items)
    if drawn_lower != lower.k or sum(len(v) for v in pairs.values()) != lower.n:
        raise ValueError(f"{drawn_lower} conditions drawn lower, the after-opening row {lower.k} of {lower.n}")
    y = _heading(fig, "e", src.words(
        "scGPT’s output is lower with the targets IDTrack finds than with the padding in {aftk:" + LOWER
        + "} of {aftn:" + LOWER + "} conditions"), left, right, top,
        "output: the correlation of the predicted change of the most changed genes")
    seeds = sorted(pairs)
    x0 = left + INDENT + 0.26
    gap = 0.08
    col_w = (right - x0 - gap * (len(seeds) - 1)) / len(seeds)
    height = 0.62
    plot_top = y - 0.21
    bottom = plot_top - height
    lowest = min(min(a, b) for items in pairs.values() for _, a, b in items)
    if lowest < 0.7:
        raise ValueError("a condition's output falls under the axis")
    for c, seed in enumerate(seeds):
        ax = place(fig, x0 + c * (col_w + gap), bottom, col_w, height)
        ax.set_xlim(-0.33, 1.97)
        ax.set_ylim(0.7, 1.0)
        ax.set_yticks([0.7, 0.8, 0.9, 1.0])
        ax.set_yticklabels(["0.7", "0.8", "0.9", "1"] if c == 0 else [])
        ax.set_xticks([0, 1])
        ax.set_xticklabels(["padded", "found"])
        ax.spines["bottom"].set_visible(False)
        ax.patch.set_visible(False)
        style.quiet(ax)
        ax.tick_params(axis="x", length=0)
        if c:
            ax.spines["left"].set_visible(False)
            ax.tick_params(axis="y", length=0)
        items = pairs[seed]
        for _, a, b in items:
            ax.plot([0, 1], [a, b], color=style.INK if b < a else style.SECONDARY,
                    linewidth=style.THREAD["context"], zorder=3, solid_capstyle="round")
            D.mark(ax, 0, a, "usual", False, 2.8)
            D.mark(ax, 1, b, "idtrack", True, 2.8)
        placed = _spread([b for _, _, b in items], 0.3 * style.LEAD["small"] / height)
        for (target, _, b), yl in zip(items, placed):
            ax.annotate(target, (1, b), xytext=(1.16, yl), textcoords="data", ha="left", va="center",
                        fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False,
                        arrowprops=dict(arrowstyle="-", color=style.HAIRLINE, linewidth=0.4, shrinkA=0,
                                        shrinkB=1.5) if abs(yl - b) > 0.004 else None)
        _text(ax, -0.3, 1.03, src.words(f"seed {seed}: {{aft:after.uc_models.tutorial_difference_seed_{seed}}}"),
              "small", style.INK, va="bottom")
    # the differences pooled, and the control, in words under the seeds
    seeds_t = _ends(src, "after.uc_models.tutorial_difference_mean_of_seeds")
    control = src.after("after.uc_models.tutorial_fed_both_difference")
    c_ends = _ends(src, "after.uc_models.tutorial_fed_both_difference")
    width = right - left - INDENT
    words = _wrap(fig, src.words(
        "found minus padded, these conditions: {aft:after.uc_models.tutorial_difference_pooled_conditions} "
        "({aftlow:after.uc_models.tutorial_difference_pooled_conditions} to "
        "{afthigh:after.uc_models.tutorial_difference_pooled_conditions}) over targets; "
        f"{seeds_t[0]} to {seeds_t[1]} over seeds, Student’s t\n"
        "targets fed in both runs: " + _decimals(control.value, 3) + f" ({c_ends[0]} to {c_ends[1]})"), width,
        "note")
    return D.note(fig, words, left + INDENT, bottom - 0.17)


# ---- f. vocabularies keyed by symbol -------------------------------------------------------------------------------


def vocabularies(fig, src: Sources, top: float, left: float, right: float) -> float:
    """Panel f: for each of four vocabularies keyed by symbol (rows) and three 10x Genomics datasets (columns, by the
    year of their list), the share of the dataset's counts that the vocabulary does not receive, as a bar from zero
    on its track, and over its start, in the blue of Ensembl's record, the part that the record restores. The bar of
    the title's share is named with it."""
    y = _heading(fig, "f", src.words(
        "vocabularies keyed by symbol miss up to {valhigh:vocabularies.counts_missed_later}% of a dataset’s counts"),
        left, right, top, "10x Genomics datasets, by the year of their list")
    x0 = left + INDENT
    labels = 0.66
    span = right - x0 - labels - 0.02
    pitch = span / len(DATASETS)
    rows_top = y - 0.22
    rows_bottom = rows_top - 0.19 * len(VOCABS)
    most = src.raw("vocabularies.counts_missed_later")  # a span: its upper end is the share the title names
    named = 0
    for c, (year, dataset) in enumerate(DATASETS):
        ax = place(fig, x0 + labels + c * pitch + 0.02, rows_bottom, pitch - 0.08, rows_top - rows_bottom)
        ax.set_xlim(0, 0.16)
        ax.set_ylim(0, len(VOCABS))
        ax.spines["left"].set_visible(False)
        ax.set_yticks([])
        ax.set_xticks([0, 0.1])
        ax.set_xticklabels(["0", "10%"])
        style.quiet(ax)
        ax.set_title(year, fontsize=style.SIZE["tick"], color=style.INK, pad=2, loc="left", fontweight="normal")
        for k, (words, vocab) in enumerate(VOCABS):
            found = _one(src.table(VOCABULARY_INPUTS, vocab=vocab, dataset=dataset, reference="walk", half="both"),
                         f"{vocab} {dataset}")
            lost, back = float(found["dropped_counts_share"]), float(found["restorable_counts_share"])
            if lost > 0.16:
                raise ValueError(f"{vocab}, {dataset}: the share of counts missed passes the axis")
            yc = len(VOCABS) - k - 0.5
            ax.add_patch(Rectangle((0, yc - 0.21), 0.16, 0.42, facecolor=style.LANE, edgecolor="none", zorder=1))
            ax.add_patch(Rectangle((0, yc - 0.21), lost, 0.42, facecolor=style.ROUTE_GREY["usual"], edgecolor="none",
                                   zorder=3))
            ax.add_patch(Rectangle((0, yc - 0.21), back, 0.42, facecolor=style.HISTORY, edgecolor="none", zorder=4))
            if most is not None and c and abs(lost - float(most[1])) < 5e-7:  # the bar of the title's share
                named += 1
                ax.annotate(src.words("{valhigh:vocabularies.counts_missed_later}%"), (0.16, yc + 0.21),
                            xytext=(0, 0.5), textcoords="offset points", ha="right", va="bottom",
                            fontsize=style.SIZE["small"], color=style.INK, fontweight="bold", annotation_clip=False)
            if c == 0:
                ax.annotate(words, (0, yc), xytext=(-4, 0), textcoords="offset points", ha="right", va="center",
                            fontsize=style.SIZE["tick"], color=style.INK, annotation_clip=False)
    if most is not None and named != 1:
        raise ValueError(f"the share of counts the title names is the bar of {named} datasets, not of one")
    return D.fills(fig, x0, rows_bottom - 0.22, (("none", "counts not received"),
                                                 ("record", "of them, restored by Ensembl’s record")))


def _ends(src: Sources, stem: str) -> tuple[str, str]:
    """The two rows `<stem>_t_low` and `<stem>_t_high` of the table of analyses made after the opening, the ends of
    one interval, as the text prints them (`after.printed.end_rows`: one precision, rounded outwards), in plain type."""
    from idtrack_reproducibility.paper.after import printed

    rows = [src.after_rows[stem + e] for e in printed.ENDS]
    ends = printed.end_rows(rows)
    return tuple(printed.printed(r, plain=True, end=ends[r.name])["text"] for r in rows)


def _decimals(value: float, places: int) -> str:
    """A value at the decimals of its neighbours, with a typographic minus; a value that rounds to zero is 0."""
    text = f"{value:.{places}f}"
    if float(text) == 0:
        text = f"{0:.{places}f}"
    return text.replace("-", "−")


# ---- the sheet ----------------------------------------------------------------------------------------------------


def _or_awaited(fig, letter: str, box: tuple[float, float, float, float], what: str, panel, *args) -> float:
    """Draw a panel (`panel(fig, *args)`); where a table it reads is awaited (`sources.Awaited`), take back what it drew
    and draw its letter and its frame, saying what it awaits (`panels.framed`). `box` is (left, right, top, bottom).
    Returns the height under the panel."""
    left, right, top, bottom = box
    before = (list(fig.axes), list(fig.texts), list(fig.artists), list(fig.patches))
    try:
        return panel(fig, *args)
    except sources.Awaited:
        for ax in [a for a in fig.axes if a not in before[0]]:
            ax.remove()
        for kept, now in zip(before[1:], (fig.texts, fig.artists, fig.patches)):
            for artist in [a for a in now if a not in kept]:
                artist.remove()
        style.letter(fig, letter, left, top + 0.012)
        framed(fig, left + INDENT, bottom + 0.2, right - left - INDENT - 0.05, top - bottom - 0.45, what)
        return bottom


NOMINAL = (1.3, 3.2, 0.6, 2.0)
"""The heights the rows of panels take (a; b and c; d; e and f), in inches, for the frame of a panel whose table is
awaited."""
GAP = 0.08
"""The room between one panel's lowest line and the next panel's title."""
SPLIT = 2.56
"""Where panel c starts, inches from the sheet's left edge."""
LOW_SPLIT = 3.0
"""Where panel f starts."""


@style.printed
def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand from the top (inches from the sheet's lower left corner): each row of
    panels returns the height under its lowest line and the next stands `GAP` under it: a; b and c; d, across the
    sheet; e and f."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    fig.canvas.draw()  # a renderer, for the widths of words
    top = HEIGHT - 0.045
    top = _or_awaited(fig, "a", (LEFT, RIGHT, top, top - NOMINAL[0]), "the models’ absent weight", weights, src,
                      top) - GAP
    try:  # each panel's rows start under its own heading
        starts = (top - 0.08 - _tall(fig, *_reach_words(src), SPLIT - 0.1 - LEFT),
                  top - 0.08 - _tall(fig, *_labels_words(src), RIGHT - SPLIT))
    except sources.Awaited:
        starts = (top - 0.9, top - 0.9)
    under_b = _or_awaited(fig, "b", (LEFT, SPLIT - 0.1, top, top - NOMINAL[1]), "the held-out models’ reach",
                          reach, src, top, LEFT, SPLIT - 0.1, starts[0])
    under_c = _or_awaited(fig, "c", (SPLIT, RIGHT, top, top - NOMINAL[1]), "the labels per deposit", labels, src,
                          top, SPLIT, RIGHT, starts[1])
    top = min(under_b, under_c) - GAP
    top = _or_awaited(fig, "d", (LEFT, RIGHT, top, top - NOMINAL[2]), "the tutorial’s targets", targets, src, top,
                      LEFT, RIGHT) - GAP
    under_e = _or_awaited(fig, "e", (LEFT, LOW_SPLIT - 0.1, top, top - NOMINAL[3]), "the tutorial’s seeds", outputs,
                          src, top, LEFT, LOW_SPLIT - 0.1)
    under_f = _or_awaited(fig, "f", (LOW_SPLIT, RIGHT, top, top - NOMINAL[3]), "the vocabularies’ counts",
                          vocabularies, src, top, LOW_SPLIT, RIGHT)
    if min(under_e, under_f) < style.MARGIN:
        raise ValueError(f"the panels run {style.MARGIN - min(under_e, under_f):.2f} in under the sheet")
    return fig
