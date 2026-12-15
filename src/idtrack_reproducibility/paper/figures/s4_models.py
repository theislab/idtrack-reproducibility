"""Supplementary Figure 4 of the paper: a cell-type classifier's models and a foundation model's tutorial, read
against the gene lists of a portal and of the model itself.

- a, the weight of each of the classifier's models on the features a portal's names cannot find (`weights`);
- b, per held-out human model, the absent features IDTrack finds a portal's name for, less the tables of every
  release (`reach`);
- c, per deposit, the share of cells the classifier labels as their authors did, each route less the route under the
  release the deposit states; the call of IDTrack drawn is the one given that release, and the note states beside
  its difference that of the call given no release, which Figure 7d draws, each difference with the deposits it
  rests on (`labels`);
- d, the tutorial's three seeds and each condition whose target exact matching pads: the model's output with the
  targets padded and with the targets read, and the differences pooled, with the interval over targets and the
  Student's t interval over the seeds (`tutorial`).

Sources: the experiment `uc_models` (docs/experiments/uc_models.md), its tables of models, routes and the tutorial's
fine-tuning. Panel a reads no answer of IDTrack (both halves); panel b reads the held-out models; panels c and d read
per deposit and per condition what the after-opening rows of the table of analyses made after the opening summarize,
and print only those rows and the stated keys `uc_models.*`.
"""
from __future__ import annotations

from pathlib import Path

from matplotlib.patches import Rectangle

from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources, framed

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "draw"]

HEIGHT = 6.62
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 4
"""The lettered panels a to d."""
HEADLINE = ("Models: the absent weight of each model of the classifier, the labels per deposit and route, the "
            "tutorial's seeds and conditions.")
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
DEFAULT_MODEL = "Immune_All_Low"
"""The classifier's default model (the model its documentation loads first)."""
ORGANISMS = (("homo_sapiens", "human"), ("mus_musculus", "mouse"))
EVERY_RELEASE = "release_latest"
"""The route of the tables of every release (the classifier's names looked up in every release's table, the latest
naming kept): the comparison of the after-opening rows `after.uc_models.reach_models_*`."""
ONE_CALL = "idtrack_inferred:given"
"""The call of IDTrack that panel c draws: given the release the deposit states (else the release its list dates
to). Its difference from the reading at that release is the row `GIVEN`; the call given no release, which Figure 7d
draws, is the row `UNDATED`."""
GIVEN = "after.uc_models.labels_idtrack_minus_reference"
UNDATED = "after.uc_models.labels.idtrack_undated.minus_reference"
LABEL_ROUTES = (("exact", "usual", False, "exact matching", 3.4), ("updater", "usual", False, "an updater", 2.1),
                (ONE_CALL, "idtrack", True, "IDTrack, given the release", 3.2))
"""The routes of panel c beside its reference: (route, kind of mark, dated, words, the mark's size). Exact matching
and an updater are both the usual route and carry its diamond, as on every sheet (Figure 7d); on this one axis the
updater's is the smaller."""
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
    return ax.text(x, y, text, fontsize=style.SIZE[size], color=color, linespacing=1.1, **kw)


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
    """A model's or a deposit's name as set: its underscores as spaces, a token of one letter and a cluster of
    differentiation (`cd` and a number) in capitals."""
    words = name.replace("_", " ").split(" ")
    return " ".join(w.upper() if len(w) == 1 or (w[:2] == "cd" and w[2:].isdigit()) else w for w in words)


def _tall(fig, title: str, note: str, width: float) -> float:
    """The height a heading takes (`draw.heading`, its title and note broken to `width` inches)."""
    lines = _wrap(fig, title, width - INDENT, "title", bold=True).count("\n") + 1
    notes = _wrap(fig, note, width - INDENT, "note").count("\n") + 1
    return style.LEAD["title"] * lines + 0.012 + style.LEAD["note"] * notes


# ---- a. the weight a portal's names cannot find, model by model ---------------------------------------------------


def weights(fig, src: Sources, top: float) -> float:
    y = _heading(fig, "a", src.words(
        "the features a portal’s names cannot find carry a median {uc_models.classifier_median_weight_share} of the "
        "weight of a classifier’s {uc_models.classifier_models} human models, up to "
        "{uc_models.classifier_max_weight_share}"), LEFT, RIGHT, top, src.words(
        "the default model cannot find {uc_models.classifier_absent} of its "
        "{uc_models.classifier_genes} genes, {uc_models.classifier_weight_share} of its weight, "
        "{uc_models.classifier_clone_based} of them clone-based names"))
    models = {organism: sorted(src.table(MODELS, organism=organism), key=lambda r: -float(r["absent_weight_share"]))
              for organism, _ in ORGANISMS}
    n = sum(len(m) for m in models.values())
    gap = 3
    x0 = LEFT + INDENT + 0.3
    width = RIGHT - x0 - 0.02
    height = 0.66
    plot_top = y - 0.27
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
                ax.annotate("the default model", (x, share), xytext=(0, 9), textcoords="offset points",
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
            ax.annotate("median of the human models", (x - 0.5, median), xytext=(0, 1.5), textcoords="offset points",
                        ha="right", va="bottom", fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)
        ax.annotate(f"{words}: each bar a model", ((start + x - 1) / 2, 0), xytext=(0, -3),
                    textcoords="offset points", ha="center", va="top", fontsize=style.SIZE["small"],
                    color=style.SECONDARY, annotation_clip=False)
        x += gap
    ax.set_xticks([])
    D.axis_title(fig, LEFT + INDENT - 0.02, plot_top + 0.17, "weight on absent features", ha="left",
                 transform=fig.dpi_scale_trans, linespacing=1.18)
    return plot_top - height - 0.14


# ---- b. what IDTrack finds beyond the tables of every release, per held-out model -------------------------------


def _reach_words(src: Sources) -> tuple[str, str]:
    return src.words(
        "IDTrack finds a portal’s name for more absent features than the tables of every release in "
        "{aftk:after.uc_models.reach_models_more}† of {aftn:after.uc_models.reach_models_more} human models"), src.words(
        "fewer in {aftk:after.uc_models.reach_models_fewer}†, as many in {aftk:after.uc_models.reach_models_level}†")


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
    labels = 1.02
    x0 = left + INDENT + labels
    pitch = 0.087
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
    ax.set_xlabel("absent features named, IDTrack minus every release", labelpad=1)
    return plot_top - height - 0.3


# ---- c. the labels per deposit, each route against the release the deposit states --------------------------------


def _labels_words(src: Sources) -> tuple[str, str]:
    return src.words(
        "IDTrack labels cells as well as reading under the release a deposit states, which labels "
        "{valc:uc_models.accuracy_careful_minus_exact} points more as their authors did than exact matching"), src.words(
        f"IDTrack given the release, minus the line {{aft:{GIVEN}}}† ({{aftlow:{GIVEN}}} to {{afthigh:{GIVEN}}}), "
        f"{{aftn:{GIVEN}}} deposits; given no release {{aft:{UNDATED}}}† ({{aftlow:{UNDATED}}} to "
        f"{{afthigh:{UNDATED}}}), {{aftn:{UNDATED}}} deposits; the line minus exact matching "
        "{valc:uc_models.accuracy_careful_minus_exact} ({vallow:uc_models.accuracy_careful_minus_exact} to "
        "{valhigh:uc_models.accuracy_careful_minus_exact}), {uc_models.accuracy_careful_deposits} deposits")


def labels(fig, src: Sources, top: float, left: float, right: float, start: float) -> float:
    """Panel c, its rows from `start` (inches) down."""
    title, note = _labels_words(src)
    _heading(fig, "c", title, left, right, top, note)
    y = start
    found: dict[tuple[str, str], dict[str, str]] = {}
    for path in (ROUTES, ROUTES_HELD):
        for row in src.table(path, reading="cell", level="lineage", seen="0"):
            found.setdefault((row["unit"], row["route"]), row)
    units = sorted({u for u, _ in found})
    drawn = [u for u in units if (u, ONE_CALL) in found]
    after = src.after(GIVEN)
    if len(drawn) != after.n:
        raise ValueError(f"{len(drawn)} deposits drawn, the after-opening row counts {after.n}")
    half = {u: found[(u, ONE_CALL)]["fold"] for u in drawn}
    groups = ((None, [u for u in drawn if half[u] == "open"] + [u for u in drawn if half[u] == "sealed"]),)
    points = {}
    for u in drawn:
        reference = float(found[(u, found[(u, ONE_CALL)]["reference"])]["share_right"])
        points[u] = {route: 100 * (float(found[(u, route)]["share_right"]) - reference)
                     for route, *_ in LABEL_ROUTES if (u, route) in found}
    width_labels = 0.72
    x0 = left + INDENT + width_labels
    pitch = 0.135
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
    ax.set_xlabel("cells labeled as the authors did, points from the line", labelpad=1)
    # the routes' marks
    key = blank(fig, left + INDENT, plot_top - height - 0.36, right - left - INDENT, 0.1,
                xlim=(0, right - left - INDENT), ylim=(0, 0.1))
    x = 0.0
    for route, kind, dated, words, size in LABEL_ROUTES:
        D.mark(key, x + 0.04, 0.05, kind, dated, size)
        _text(key, x + 0.1, 0.05, words, "small", style.SECONDARY)
        x += 0.1 + _width(fig, words, "small") + 0.12
    return plot_top - height - 0.36


# ---- d. the tutorial: every seed and condition ---------------------------------------------------------------------


def _pairs(src: Sources) -> dict[str, list[tuple[str, float, float]]]:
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


def tutorial(fig, src: Sources, top: float) -> float:
    pairs = _pairs(src)
    every_seed = all(src.after(f"after.uc_models.tutorial_difference_seed_{seed}").value < 0 for seed in pairs)
    lower = src.after("after.uc_models.tutorial_conditions_lower")
    drawn_lower = sum(b < a for items in pairs.values() for _, a, b in items)
    if drawn_lower != lower.k or sum(len(v) for v in pairs.values()) != lower.n:
        raise ValueError(f"{drawn_lower} conditions drawn lower, the after-opening row {lower.k} of {lower.n}")
    title = "the tutorial’s padded targets, read by IDTrack: the model’s output per condition and seed"
    y = _heading(fig, "d", src.words(title), LEFT, RIGHT, top, src.words(
        "output: the correlation of the predicted change of the most changed genes; lower once read in "
        "{aftk:after.uc_models.tutorial_conditions_lower}† of {aftn:after.uc_models.tutorial_conditions_lower}"
        + (", and on average in each seed" if every_seed else "")))
    seeds = sorted(pairs)
    x0 = LEFT + INDENT + 0.24
    forest_w = 1.95
    forest_labels = 1.02
    gap = 0.12
    col_w = (RIGHT - x0 - forest_w - 0.3 - gap * (len(seeds) - 1)) / len(seeds)
    height = 1.22
    plot_top = y - 0.22
    bottom = plot_top - height
    lowest = min(min(a, b) for items in pairs.values() for _, a, b in items)
    if lowest < 0.7:
        raise ValueError("a condition's output falls under the axis")
    for c, seed in enumerate(seeds):
        ax = place(fig, x0 + c * (col_w + gap), bottom, col_w, height)
        ax.set_xlim(-0.25, 1.95)
        ax.set_ylim(0.7, 1.0)
        ax.set_yticks([0.7, 0.8, 0.9, 1.0])
        ax.set_yticklabels(["0.7", "0.8", "0.9", "1"] if c == 0 else [])
        ax.set_xticks([0, 1])
        ax.set_xticklabels(["padded", "IDTrack"], fontsize=style.SIZE["small"])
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
        placed = _spread([b for _, _, b in items], 0.3 * 0.092 / height)
        for (target, _, b), yl in zip(items, placed):
            ax.annotate(target, (1, b), xytext=(1.12, yl), textcoords="data", ha="left", va="center",
                        fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False,
                        arrowprops=dict(arrowstyle="-", color=style.HAIRLINE, linewidth=0.4, shrinkA=0,
                                        shrinkB=1.5) if abs(yl - b) > 0.004 else None)
        _text(ax, -0.25, 1.0, src.words(f"seed {seed}: {{aft:after.uc_models.tutorial_difference_seed_{seed}}}†"),
              "small", style.INK, va="bottom")
    D.axis_title(fig, LEFT + INDENT - 0.02, plot_top + 0.14, "output", ha="left", transform=fig.dpi_scale_trans,
                 linespacing=1.18)
    # the differences pooled, and the control
    fx = RIGHT - forest_w + forest_labels
    forest = place(fig, fx, bottom, forest_w - forest_labels - 0.04, height - 0.2)
    forest.set_xlim(-0.15, 0.05)
    forest.set_ylim(0, 2)
    forest.set_xticks([-0.1, 0])
    forest.set_xticklabels(["−0.1", "0"])
    _axis(forest)
    forest.axvline(0, color=style.INK, linewidth=style.LINE, zorder=1)
    _text(forest, -0.15, 2.15, "IDTrack minus padded", "small", style.SECONDARY, va="bottom")
    pooled = src.after("after.uc_models.tutorial_difference_pooled_conditions")
    seeds_t = _ends(src, "after.uc_models.tutorial_difference_mean_of_seeds")
    control = src.after("after.uc_models.tutorial_fed_both_difference")
    c_low, c_high = (src.after(f"after.uc_models.tutorial_fed_both_difference_t_{end}") for end in ("low", "high"))
    c_ends = _ends(src, "after.uc_models.tutorial_fed_both_difference")
    for yc, value, low, high, words in (
            (1.45, pooled.value, pooled.low, pooled.high, src.words(
                "the conditions drawn\n{aft:after.uc_models.tutorial_difference_pooled_conditions}† "
                "({aftlow:after.uc_models.tutorial_difference_pooled_conditions} to "
                "{afthigh:after.uc_models.tutorial_difference_pooled_conditions})\nover targets; "
                f"{seeds_t[0]} to {seeds_t[1]}†\nover seeds, "
                "Student’s t")),
            (0.45, control.value, c_low.value, c_high.value, src.words(
                "targets both arms feed\n" + _decimals(control.value, 3) + "† "
                f"({c_ends[0]} to {c_ends[1]})"))):
        forest.plot([low, high], [yc, yc], color=style.INK, linewidth=style.THREAD["focus"], zorder=3,
                    solid_capstyle="butt")
        D.mark(forest, value, yc, "idtrack", True, 3.0)
        forest.annotate(words, (-0.15, yc), xytext=(-4, 0), textcoords="offset points", ha="right", va="center",
                        fontsize=style.SIZE["small"], color=style.INK, linespacing=1.1, annotation_clip=False)
    return bottom - 0.2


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


NOMINAL = (1.5, 2.7, 2.0)
"""The heights the rows of panels take (a; b and c; d), in inches, for the frame of a panel whose table is awaited."""
GAP = 0.1
"""The room between one panel's lowest line and the next panel's title."""
SPLIT = 2.6
"""Where panel c starts, inches from the sheet's left edge."""


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand from the top (inches from the sheet's lower left corner): each panel
    returns the height under its lowest line and the next stands `GAP` under it."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    fig.canvas.draw()  # a renderer, for the widths of words
    top = HEIGHT - 0.045
    top = _or_awaited(fig, "a", (LEFT, RIGHT, top, top - NOMINAL[0]), "the models’ absent weight", weights, src,
                      top) - GAP
    try:
        start = top - 0.1 - max(_tall(fig, *_reach_words(src), SPLIT - 0.08 - LEFT),
                                _tall(fig, *_labels_words(src), RIGHT - SPLIT))
    except sources.Awaited:
        start = top - 0.9
    under_b = _or_awaited(fig, "b", (LEFT, SPLIT - 0.08, top, top - NOMINAL[1]), "the held-out models’ reach",
                          reach, src, top, LEFT, SPLIT - 0.08, start)
    under_c = _or_awaited(fig, "c", (SPLIT, RIGHT, top, top - NOMINAL[1]), "the labels per deposit", labels, src,
                          top, SPLIT, RIGHT, start + 0.06)
    top = min(under_b, under_c) - GAP
    top = _or_awaited(fig, "d", (LEFT, RIGHT, top, top - NOMINAL[2]), "the tutorial’s seeds", tutorial, src,
                      top) - GAP
    if top + GAP < style.MARGIN:
        raise ValueError(f"the panels run {style.MARGIN - top - GAP:.2f} in under the sheet")
    return fig
