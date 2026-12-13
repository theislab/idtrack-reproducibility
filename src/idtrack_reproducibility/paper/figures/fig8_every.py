"""Figure 8: one call for every kind of identifier.

- a, ten kinds meet at one gene: the open record of RACK1 at the release asked, with the identifiers of the ten kinds
  of the scorecard that Ensembl attaches to its gene, transcript and protein, filled where the stored record holds
  them (`record`; the stored cases of `paper.cases`, figure 1);
- b, sixteen real tasks, each in its own unit: for each task the share that the usual route, the careful route and
  one call miss, on one logarithmic axis (`tasks`; the rows are `TASKS`);
- c, the scorecard: for each kind of identifier the call's share and the careful route's, their paired difference
  against the margin fixed beforehand and the verdict, with the database's own history file where it was read
  after the opening (`scorecard`; `results/paper/scorecard.tsv`);
- d, what one call does not read, with its size (`unread`).

Every printed number is a stated key or a row of the table of analyses made after the opening; every mark is
placed from them or from the stored scorecard. Sources: the experiments `uc_lists`, `survey`, `uc_lncrna`,
`uc_gwas`, `crossmodal`, `portal`, `uc_models`, `recount`, `tools`, `connected`, `authority_record`, `knowledge`
(docs/experiments), through the registry and `results/paper/`.
"""
from __future__ import annotations

import csv
import math
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

from matplotlib.patches import Rectangle

from idtrack_reproducibility.paper import cases as C
from idtrack_reproducibility.paper import values as V
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures import blank, style
from idtrack_reproducibility.paper.figures.panels import Columns, Sources, follow, lane_of

__all__ = ["HEADLINE", "HEIGHT", "TASKS", "Task", "Way", "draw", "record", "scorecard", "tasks", "unread"]

HEIGHT = 6.20
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
HEADLINE = ("One call reads ten kinds of identifier, through time and across databases, and shows for every answer "
            "its path, its tie or its silence; no single source reads across them.")
LEFT = style.MARGIN
SCORECARD = "results/paper/scorecard.tsv"
"""The scorecard as `idtrack-repro paper scorecard` writes it (docs/paper.md, "The scorecard")."""

MARK_ONLY = "mark only"
NO_MARK = "no mark"


# ---- b: the sixteen tasks ------------------------------------------------------------------------------------------


@dataclass(frozen=True)
class Way:
    """One route of a task: its words (`words`, which may hold a key in braces) and what places its mark (`key`):
    a stated key, or "<key> of <n>" (a count with its own n: a stated key, or `aftn:<row>` of the table of analyses
    made after the opening), or `MARK_ONLY` (the mark stands; the task prints no number for it, and `place` names the
    keys "<k> of <n>" its mark is placed from), or `NO_MARK` (no mark; `words` say what stands in its place). `lost`:
    the key counts what the route misses (rows lost), not what it reaches."""

    words: str
    key: str
    lost: bool = False
    place: str = ""


@dataclass(frozen=True)
class Task:
    """One real task of panel b, as Extended Data Table 2 prints it: its group, the task in words, its unit, its n
    (words with keys in braces), and its three routes: the usual route, the careful route and one call. `label` is
    the task on the sheet, in one line, and `noun` the unit after its n at the right of its row."""

    group: str
    task: str
    unit: str
    n: str
    usual: Way
    careful: Way
    call: Way
    label: str
    noun: str


TASKS: tuple[Task, ...] = (
    Task("through time", "join two samples of one public series",
         "rows of the older list that meet their own gene’s row", "{uc_lists.instance_names_alone_rows}",
         Way("by name", "uc_lists.instance_names_alone_name_rows"),
         Way("by gene id, where both lists carry ids", MARK_ONLY,
             place="survey.instance_id_met of survey.instance_rows"),
         Way("from the names alone", "uc_lists.instance_names_alone_own_rows"),
         "join two samples of one series", "rows"),
    Task("through time", "know which release a deposit used",
         "lists of series that state a release, the statement held", "{valn:survey.idtrack_check_held}",
         Way("{valc:survey.stated_share}% of series state one", NO_MARK),
         Way("a published guesser", "survey.guessers_held of aftn:after.survey.lists_held_by_overlap"),
         Way("IDTrack’s dating of the list", "survey.idtrack_check_held"),
         "know a deposit’s release", "stated releases"),
    Task("through time", "read a gene named in an older paper", "names with primers",
         "{uc_lncrna.primers_names}",
         Way("today’s table", "fig3.primers.today"),
         Way("the newest archived table", "uc_lncrna.primers_newest_right"),
         Way("one call, given no release", "uc_lncrna.primers_idtrack_right"),
         "read a gene in an older paper", "names"),
    Task("through time", "take the reported genes of association papers",
         "names within a megabase of the lead variant", "{uc_gwas.names}",
         Way("the committee’s checker", "uc_gwas.committee_share"),
         Way("a recipe of five sources tried in turn", "uc_gwas.recipe_share"),
         Way("one call, given the paper’s date", "uc_gwas.idtrack_share"),
         "take association papers’ genes", "names"),
    Task("through time", "give a count table its gene ids back", "rows exact matching does not read",
         "{valn:uc_lists.unread_idtrack_share}",
         Way("a symbol updater", "uc_lists.unread_updater_share"),
         Way("the release’s own file", "uc_lists.unread_release_file_share"),
         Way("one call, the list dated by itself", "uc_lists.unread_idtrack_share"),
         "give a count table its gene ids", "rows"),
    Task("through time", "join a deposit to a portal’s genes", "cell-type markers", "{uc_lists.portal_markers}",
         Way("by name", "uc_lists.portal_name_markers"),
         Way("", NO_MARK),
         Way("one call", "uc_lists.portal_idtrack_markers"),
         "join a deposit to a portal", "markers"),
    Task("through time", "compute a published signature again", "signatures with a clone-based name",
         "{uc_lncrna.signatures}",
         Way("their own names", "uc_lncrna.signatures_usual"),
         Way("the newest archived table", "uc_lncrna.signatures_newest"),
         Way("one call", "uc_lncrna.signatures_idtrack"),
         "compute a published signature", "signatures"),
    Task("across databases and data types", "join a legacy tumor matrix to its re-quantified matrix", "rows lost",
         "{crossmodal.legacy_judged_rows}",
         Way("a join by symbol", "crossmodal.legacy_symbol_lost", lost=True),
         Way("the sources tried in turn", "crossmodal.legacy_turn_lost", lost=True),
         Way("one call", "crossmodal.legacy_idtrack_lost", lost=True),
         "join a legacy tumor matrix", "rows"),
    Task("across databases and data types", "join an expression array’s labels to today’s genes", "probe sets lost",
         "{crossmodal.array_probe_sets}",
         Way("the labels’ symbols", "crossmodal.array_symbol_lost", lost=True),
         Way("the sources tried in turn", "crossmodal.array_turn_lost", lost=True),
         Way("one call", "crossmodal.array_idtrack_lost", lost=True),
         "join an expression array", "probe sets"),
    Task("across databases and data types", "join a guide library to today’s genes", "labels lost",
         "{crossmodal.guides_labels}",
         Way("a join by symbol", "crossmodal.guides_symbol_lost", lost=True),
         Way("the sources tried in turn", "crossmodal.guides_turn_lost", lost=True),
         Way("one call", "crossmodal.guides_idtrack_lost", lost=True),
         "join a guide library", "labels"),
    Task("across databases and data types", "join chromatin gene scores to RNA", "genes lost",
         "{crossmodal.chromatin_genes}",
         Way("a join by name", "crossmodal.chromatin_name_lost", lost=True),
         Way("the sources tried in turn", "crossmodal.chromatin_turn_lost", lost=True),
         Way("one call", "crossmodal.chromatin_idtrack_lost", lost=True),
         "join chromatin scores to RNA", "genes"),
    Task("across databases and data types", "lay a protein network over today’s genes",
         "strongest links kept on the right gene", "{valn:crossmodal.network_idtrack_kept_share}",
         Way("a join by the network’s protein ids", "crossmodal.network_id_kept_share"),
         Way("the network’s alias file", "crossmodal.network_alias_kept_share"),
         Way("one call", "crossmodal.network_idtrack_kept_share"),
         "lay a protein network on genes", "links"),
    Task("across databases and data types", "join a platform’s protein associations to genes", "associations lost",
         "{crossmodal.pqtl_associations}",
         Way("the platform’s labels", "crossmodal.pqtl_label_lost", lost=True),
         Way("", NO_MARK),
         Way("one call", "crossmodal.pqtl_idtrack_lost", lost=True),
         "join protein associations", "associations"),
    Task("frozen and pooled lists", "move a portal’s pinned release", "removed ids restored", "{portal.judged}",
         Way("the portal’s rule", "portal.rule_restored"),
         Way("Ensembl’s record walked", "portal.walk_restored"),
         Way("one call", "portal.idtrack_restored"),
         "move a portal’s pinned release", "removed ids"),
    Task("frozen and pooled lists", "apply a classifier under a portal’s names",
         "absent features for which a name is found", "{valn:uc_models.classifier_idtrack_back_share}",
         Way("a symbol updater", "uc_models.classifier_updater_back_share"),
         Way("the tables of every release", "uc_models.classifier_archives_back_share"),
         Way("one call", "uc_models.classifier_idtrack_back_share"),
         "apply a classifier to a portal", "absent features"),
    Task("frozen and pooled lists", "run a model’s own tutorial", "perturbed genes inside the vocabulary",
         "{uc_models.tutorial_targets}",
         Way("exact matching: all but {uc_models.tutorial_padded}", "uc_models.tutorial_padded", lost=True),
         Way("a two-line recipe", "uc_models.tutorial_restored_recipe"),
         Way("one call", "uc_models.tutorial_restored_idtrack"),
         "run a model’s own tutorial", "targets"),
)
"""The sixteen real tasks of panel b, in the plan's order (manuscript notes/FIGURE_PLAN.md, Figure 8b), each with its
unit, its n and the key that places each route's mark: the rows of Extended Data Table 2 are made from the same
constant."""


def _raw(src: Sources, key: str):
    value = src.values.values.get(key)
    return None if value is None else value


def _count(src: Sources, ref: str) -> float | None:
    """A count named by `ref`: a stated key's number (a held share's n), or `aftn:<row>`, the n of a row of the
    table of analyses made after the opening."""
    if ref.startswith("aftn:"):
        return src.after(ref[5:]).n
    value = _raw(src, ref)
    if value is None:
        return None
    if isinstance(value.raw, (list, tuple)):
        return float(value.raw[5]) if len(value.raw) == 8 and value.raw[5] else None
    return float(value.raw)


def _reached(src: Sources, key: str) -> tuple[float, float] | None:
    """(k, n) of a key: a held share's counts of the held-out half where it holds them, else its estimate as a share
    of one; a count is returned as (count, None), its n given by the task."""
    value = _raw(src, key)
    if value is None:
        return None
    raw, kind = value.raw, value.format.kind
    if kind == "held":
        if len(raw) == 8 and raw[5]:
            return float(raw[4]), float(raw[5])
        return float(raw[0]), 1.0
    if kind == "interval":
        return float(raw[0]), 1.0
    if kind == "percent":
        return float(raw), 1.0
    return float(raw), None


def missed(src: Sources, task: Task, way: Way) -> float | None:
    """The share of the task's unit that a route misses (does not read right, loses, or leaves outside), from the
    parts of its key: k of n where the key holds them, else its count over the task's n; None where the route has no
    mark or its key is not registered."""
    key = way.place if way.key == MARK_ONLY else way.key
    if key == NO_MARK or not key:
        return None
    if " of " in key:
        k_ref, n_ref = key.split(" of ")
        k, n = _count(src, k_ref), _count(src, n_ref)
        if k is None or not n:
            return None
        return 1.0 - k / n
    got = _reached(src, key)
    if got is None:
        return None
    k, n = got
    if n is None:
        n = _count(src, task.n.strip("{}").split(":")[-1])
        if not n:
            return None
    share = k / n
    return share if way.lost else 1.0 - share


LOG = (0.0005, 1.0)
"""The ends of panel b's axis: a twentieth of a percent to all; a share of zero stands on the foot left of it."""
TICKS = (0.001, 0.01, 0.1, 1.0)


def tasks(fig, src: Sources, top: float, bottom: float, left: float) -> None:
    """Panel b: per task one row on a logarithmic axis of what each route misses, the usual route (an open
    diamond), the careful route (a grey square) and one call (an ink dot), joined by a line; at the right the
    task's unit and its n. No sum and no mean over tasks."""
    y = D.heading(fig, "b", src.words("{scorecard.tasks} real tasks: from the usual route to one call",
                                      bare="real tasks: from the usual route to one call"), left, top,
                  "each task in its own unit; held-out outcomes where the task has them;\n"
                  "each careful route is named in Extended Data Table 2 with what it takes")
    width = style.WIDTH - left
    ax = blank(fig, left, bottom, width, y - bottom, xlim=(0, width), ylim=(0, y - bottom))
    height = y - bottom
    x0, x1 = 1.28, 2.42                                  # the axis, inches from the panel's left
    foot = x0 - 0.1                                      # where a share of zero stands
    span = math.log10(LOG[1]) - math.log10(LOG[0])

    def at(share: float) -> float:
        if share <= 0:
            return foot
        return x0 + (math.log10(min(max(share, LOG[0]), LOG[1])) - math.log10(LOG[0])) / span * (x1 - x0)

    ky = height - 0.05
    _key(ax, 0.16, ky, (("usual", False, "the usual route"), ("careful", True, "the careful route"),
                        ("idtrack", True, "one call")))
    ax.text(x1 + 0.09, ky, "n, in the task’s unit", fontsize=style.SIZE["small"], ha="left", va="center_baseline",
            color=style.SECONDARY)
    axis_y = 0.2
    top_rows = height - 0.11
    groups = [g for i, g in enumerate(t.group for t in TASKS) if i == 0 or TASKS[i - 1].group != g]
    head = 0.125
    pitch = (top_rows - axis_y - 0.04 - head * len(groups)) / len(TASKS)
    yy = top_rows
    last = None
    for task in TASKS:
        if task.group != last:
            yy -= head
            ax.text(0.0, yy + 0.04, task.group, fontsize=style.SIZE["note"], ha="left", va="center_baseline",
                    color=style.SECONDARY)
            ax.plot([0.0, width - 0.02], [yy + 0.1] * 2, color=style.HAIRLINE, linewidth=style.LINE, zorder=0)
            last = task.group
        yy -= pitch
        yc = yy + pitch / 2
        ax.plot([foot, x1], [yc, yc], color=style.HAIRLINE, linewidth=0.4, zorder=1)
        ax.text(foot - 0.07, yc, task.label, fontsize=style.SIZE["small"], ha="right", va="center_baseline",
                color=style.INK)
        shares = {name: missed(src, task, getattr(task, name)) for name in ("usual", "careful", "call")}
        placed = [at(v) for v in shares.values() if v is not None]
        if len(placed) > 1:
            ax.plot([min(placed), max(placed)], [yc, yc], color=style.SECONDARY, linewidth=style.THREAD["focus"],
                    zorder=2, solid_capstyle="butt")
        if any(v is not None and v <= 0 for v in shares.values()):
            _break(ax, foot + 0.05, yc)
        if shares["usual"] is None and task.usual.key == NO_MARK and task.usual.words:
            ax.text(x0 - 0.02, yc, src.words(task.usual.words, bare="few series state one"),
                    fontsize=style.SIZE["small"],
                    ha="left", va="center_baseline", color=style.SECONDARY,
                    bbox={"facecolor": style.PAPER, "edgecolor": "none", "pad": 0.4})
        for name, kind, dated, size in (("careful", "careful", True, 3.5), ("usual", "usual", False, 4.1),
                                        ("call", "idtrack", True, 3.8)):
            v = shares[name]
            if v is not None:
                D.mark(ax, at(v), yc, kind, dated, size, z=6 if name != "call" else 7)
        ax.text(x1 + 0.09, yc, f"{src.words(task.n, bare='n')} {task.noun}", fontsize=style.SIZE["small"],
                ha="left", va="center_baseline", color=style.INK)
    # the axis
    ax.plot([x0, x1], [axis_y, axis_y], color=style.SECONDARY, linewidth=style.LINE)
    for t in TICKS:
        ax.plot([at(t)] * 2, [axis_y, axis_y - 0.025], color=style.SECONDARY, linewidth=style.LINE)
        ax.text(at(t), axis_y - 0.04, D.percent(t, 0) if t >= 0.01 else D.percent(t, 1),
                fontsize=style.SIZE["tick"], ha="center", va="top", color=style.SECONDARY)
    ax.plot([foot] * 2, [axis_y, axis_y - 0.025], color=style.SECONDARY, linewidth=style.LINE)
    ax.text(foot, axis_y - 0.04, "0", fontsize=style.SIZE["tick"], ha="center", va="top", color=style.SECONDARY)
    _break(ax, foot + 0.05, axis_y)
    ax.text((foot + x1) / 2, axis_y - 0.15, "share missed: not read right, lost or left out (logarithmic)",
            fontsize=style.SIZE["small"], ha="center", va="top", color=style.INK)


def _width(fig, text) -> float:
    """The width of a drawn text in inches."""
    return text.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi


def _break(ax, x: float, y: float) -> None:
    """Two slanted strokes across a line at (x, y) inches: the axis is broken between a share of zero and its
    first tick."""
    for dx in (-0.012, 0.012):
        ax.plot([x + dx - 0.012, x + dx + 0.012], [y - 0.028, y + 0.028], color=style.SECONDARY,
                linewidth=style.LINE, zorder=6, solid_capstyle="butt")


def _key(ax, x: float, y: float, items, size: str = "small", gap: float = 0.1) -> float:
    """A key of route marks in one line from (x, y) inches: for each (kind, dated, words) the mark and its words;
    returns the x after the last."""
    fig = ax.figure
    for kind, dated, words in items:
        D.mark(ax, x, y, kind, dated, 3.9 if kind == "usual" else 3.5)
        t = ax.text(x + (0.065 if kind == "usual" else 0.05), y, words, fontsize=style.SIZE[size], ha="left",
                    va="center_baseline",
                    color=style.INK, fontweight="bold" if kind == "idtrack" else "normal")
        x += 0.05 + _width(fig, t) + gap
    return x


# ---- c: the scorecard -----------------------------------------------------------------------------------------------


KINDS = {
    "recount.pooled.within_idtrack": ("Ensembl gene ids within one assembly",
                                      "Ensembl’s record walked through its tiers"),
    "recount.pooled.across_idtrack": ("Ensembl gene ids across a change of assembly", "the same, across the change"),
    "tools.idtrack_recorded_share": ("retired gene ids", "Ensembl’s history service followed to its end"),
    "table1.protein.idtrack_inferred_share": ("UniProt accessions, unreviewed entries",
                                              "the table of the accession’s own release, then Ensembl’s record"),
    "authority_record.idtrack_share": ("symbols the nomenclature committee knows", "the committee’s own checker"),
    "uc_gwas.idtrack_share": ("names in association papers", "a recipe of five sources tried in turn"),
    "uc_lncrna.primers_idtrack_share": ("names printed with primers", "the newest archived table"),
    "authority_record.one_database_idtrack_share": ("names that only one database used", "none on the list"),
    "uc_lists.table_idtrack_dated_share": ("the symbols of a count table",
                                           "the archived table of the release the deposit dates to"),
    "table1.ncbi.idtrack_inferred_share": ("NCBI gene ids", "the table of the id’s own release, then Ensembl’s record"),
}
"""The kinds of the scorecard, by the key of the call's share (the scorecard's `idtrack_key`): the kind and its
careful route in the paper's words (manuscript notes/FIGURE_PLAN.md, Figure 8c)."""

TURNED = {"authority_record.committee_margin_points"}
"""Differences stated as the careful route less the call: printed as stated, drawn on the call's side (negative)."""

FILE_ROWS = {
    "table1.protein.idtrack_inferred_share": "connected.uniprot_unreviewed",
    "table1.ncbi.idtrack_inferred_share": "connected.ncbi",
}
"""The kinds under which the database's own history file was read after the opening: the rows' prefix in the
table of analyses made after the opening."""

DIFF = (-0.09, 0.10)
"""The ends of the axis of differences (shares: −9 to +10 points)."""

WORDS = ("no", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten", "eleven", "twelve")


def _word(n: int) -> str:
    return WORDS[n] if 0 <= n < len(WORDS) else str(n)


def scorecard_rows(repository: Path) -> list[dict[str, str]]:
    """The rows of the stored scorecard, in its order."""
    with open(repository / SCORECARD, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def tally(src: Sources, rows: Sequence[dict[str, str]]) -> str:
    """The tally line's counts, counted from the verdict keys (`scorecard.verdict.<key>`) and written in words; the
    kinds with no verdict are the scorecard's rows that have no verdict key."""
    verdicts = [src.values.values[f"scorecard.verdict.{r['idtrack_key']}"].raw for r in rows
                if f"scorecard.verdict.{r['idtrack_key']}" in src.values.values]
    parts = []
    for verdict, words in (("ahead", "ahead in {}"), ("within", "within the margin in {}"),
                           ("between", "between in {}"), ("behind", "behind in {}")):
        k = sum(v == verdict for v in verdicts)
        if k or verdict != "between":
            parts.append(words.format(_word(k)))
    parts.append(f"no verdict for {_word(len(rows) - len(verdicts))}")
    return ", ".join(parts)


def _number(text: str) -> float | None:
    return float(text) if text not in ("", "nan", "None") else None


def scorecard(fig, src: Sources, top: float, bottom: float) -> None:
    """Panel c: the scorecard as a drawn table, one row per kind in the scorecard's order: the kind and its careful
    route; the call's share (circle) and the careful route's (square) on a share axis from zero; their paired
    difference with its interval on an axis of points with the margin tinted (`_forest`); the verdict in words.
    Under NCBI gene ids and UniProt accessions, two thin rows of the analysis after the opening: the database's own
    history file read first, and the file followed by the call where it is silent."""
    rows = scorecard_rows(src.repository)
    title = src.words("each careful route reads one kind of identifier; one call reads all {scorecard.kinds}",
                      bare="each careful route reads one kind of identifier; one call reads all of them")
    y = D.heading(fig, "c", title, LEFT, top)
    margin_words = src.words("{scorecard.margin_points}", bare="a")
    y = D.note(fig, f"against the careful route of each kind, with a margin of {margin_words} points fixed "
                    f"beforehand:\n{tally(src, rows)}", LEFT + 0.16, y - 0.012, color=style.INK)
    y = D.note(fig, src.words(
        "{scorecard.kinds_judged} kinds have a careful route, a paired difference and thirty judged units; "
        "held-out;\n† an analysis after the held-out half was opened (Supplementary Table 3)",
        bare="the kinds with a careful route, a paired difference and thirty judged units; held-out;\n† an "
             "analysis after the held-out half was opened (Supplementary Table 3)"), LEFT + 0.16, y)
    height = y - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, height, xlim=(0, style.WIDTH), ylim=(0, height))
    margin = _number(rows[0]["margin"]) or 0.02
    kx = LEFT + 0.16                      # the kind and its careful route
    s0, s1 = 2.32, 2.76                   # the share axis, 0 to 100 %
    d0, d1 = 2.95, 3.78                   # the axis of differences
    tx = 4.52                             # the right edge of the difference's words
    vx = 4.6                              # the verdict

    def share_x(v: float) -> float:
        return s0 + v * (s1 - s0)

    def diff_x(v: float) -> float:
        return d0 + (min(max(v, DIFF[0]), DIFF[1]) - DIFF[0]) / (DIFF[1] - DIFF[0]) * (d1 - d0)

    heads_y = height - 0.07
    for x, words, ha in ((kx, "kind of identifier, and its careful route", "left"),
                         ((s0 + s1) / 2, "share read right", "center"),
                         (d0, "one call less the careful route, points (95% CI)", "left"),
                         (vx, "verdict", "left")):
        ax.text(x, heads_y, words, fontsize=style.SIZE["small"], ha=ha, va="center_baseline",
                color=style.SECONDARY)
    axis_y, first = 0.2, heads_y - 0.045
    thin = sum(2 for r in rows if r["idtrack_key"] in FILE_ROWS)
    unit = (first - axis_y - 0.01) / (len(rows) + 0.56 * thin)
    D.tinted(ax, diff_x(-margin), axis_y, diff_x(margin) - diff_x(-margin), first - axis_y, "grey",
             f"the margin, ±{margin_words} points", z=0)
    ax.plot([diff_x(0)] * 2, [axis_y, first], color=style.SECONDARY, linewidth=style.LINE, zorder=1)
    yy = first
    values = src.values.values

    def two(y_: float, upper: str, lower: str, size: str = "tick") -> None:
        """A cell of the difference's column: its value, and under it in grey what the value is."""
        ax.text(tx, y_ + 0.03, upper, fontsize=style.SIZE[size], ha="right", va="center_baseline", color=style.INK)
        ax.text(tx, y_ - 0.052, lower, fontsize=style.SIZE["small"], ha="right", va="center_baseline",
                color=style.SECONDARY)

    for r in rows:
        key = r["idtrack_key"]
        kind, careful = KINDS.get(key, (r["kind"], r["comparator"] or "none on the list"))
        yy -= unit
        yc = yy + unit / 2
        ax.text(kx, yc + 0.03, kind, fontsize=style.SIZE["tick"], ha="left", va="center_baseline", color=style.INK)
        ax.text(kx, yc - 0.052, careful, fontsize=style.SIZE["small"], ha="left", va="center_baseline",
                color=style.SECONDARY)
        call, other = _number(r["idtrack"]), _number(r["careful"])
        ax.plot([s0, s1], [yc, yc], color=style.HAIRLINE, linewidth=0.4, zorder=1)
        if other is not None:
            D.mark(ax, share_x(other), yc, "careful", True, 3.3, z=5)
        if call is not None:
            D.mark(ax, share_x(call), yc, "idtrack", True, 3.5, z=6)
        diff = _number(r["difference"])
        if diff is not None and r["difference_key"]:
            _forest(ax, diff_x, yc, diff, _number(r["difference_low"]), _number(r["difference_high"]), "idtrack")
            dk = r["difference_key"]
            text = src.words(f"{{valc:{dk}}} ({{vallow:{dk}}} to {{valhigh:{dk}}})", bare="")
            if dk in TURNED:
                two(yc, text, "the checker less one call")
            else:
                ax.text(tx, yc, text, fontsize=style.SIZE["tick"], ha="right", va="center_baseline",
                        color=style.INK)
        elif key == "uc_lists.table_idtrack_dated_share":
            ck = r["comparator_key"]
            two(yc, src.words(f"{{valk:{key}}} and {{valk:{ck}}}", bare=""),
                src.words(f"of {{valn:{key}}} rows, one call first", bare=""), size="small")
        else:
            two(yc, src.words(f"{{valc:{key}}}% ({{vallow:{key}}} to {{valhigh:{key}}})", bare=""),
                "read right by one call")
        vkey = f"scorecard.verdict.{key}"
        if vkey in values:
            ax.text(vx, yc, values[vkey].plain, fontsize=style.SIZE["tick"], ha="left", va="center_baseline",
                    color=style.INK, fontweight="bold")
        else:
            words = "no verdict"
            if r["verdict"] == "few":
                words += f":\n{_word(int(float(r['units'])))} deposits"
            ax.text(vx, yc, words, fontsize=style.SIZE["small"], ha="left", va="center", color=style.SECONDARY,
                    linespacing=1.0)
        if key in FILE_ROWS:
            prefix = f"after.{FILE_ROWS[key]}"
            for row, words, mark, diff_row, diff_words in (
                    (f"{prefix}.history_first_right", "† the database’s own history file, read first", "careful",
                     f"{prefix}.idtrack_minus_history_first", ""),
                    (f"{prefix}.history_then_idtrack_right", "† the file, then one call where it is silent", "other",
                     f"{prefix}.history_then_idtrack_minus_history_first", "over the file: ")):
                yy -= 0.56 * unit
                yt = yy + 0.28 * unit
                ax.text(kx + 0.1, yt, words, fontsize=style.SIZE["small"], ha="left", va="center_baseline",
                        color=style.SECONDARY)
                got, d = src.after(row), src.after(diff_row)
                ax.plot([s0, s1], [yt, yt], color=style.HAIRLINE, linewidth=0.3, zorder=1)
                D.mark(ax, share_x(got.value), yt, mark, True, 2.9, z=5, color=style.SECONDARY)
                _forest(ax, diff_x, yt, d.value / 100, d.low / 100, d.high / 100, mark, thin=True)
                ax.text(tx, yt, src.words(f"{diff_words}{{aft:{diff_row}}} ({{aftlow:{diff_row}}} to "
                                          f"{{afthigh:{diff_row}}})"),
                        fontsize=style.SIZE["small"], ha="right", va="center_baseline", color=style.SECONDARY)
    # the two axes, and under them the key of their marks
    ax.plot([s0, s1], [axis_y, axis_y], color=style.SECONDARY, linewidth=style.LINE)
    for v in (0.0, 0.5, 1.0):
        ax.plot([share_x(v)] * 2, [axis_y, axis_y - 0.025], color=style.SECONDARY, linewidth=style.LINE)
        ax.text(share_x(v), axis_y - 0.035, D.percent(v), fontsize=style.SIZE["small"], ha="center", va="top",
                color=style.SECONDARY)
    ax.plot([d0, d1], [axis_y, axis_y], color=style.SECONDARY, linewidth=style.LINE)
    for v in (-0.08, -0.04, 0.0, 0.04, 0.08):
        ax.plot([diff_x(v)] * 2, [axis_y, axis_y - 0.025], color=style.SECONDARY, linewidth=style.LINE)
        ax.text(diff_x(v), axis_y - 0.035, f"{round(v * 100):+d}".replace("+0", "0").replace("-", "−"),
                fontsize=style.SIZE["small"], ha="center", va="top", color=style.SECONDARY)
    ky = 0.04
    x = _key(ax, kx + 0.04, ky, (("idtrack", True, "one call"), ("careful", True, "the careful route"),
                                 ("other", True, "† the file, then one call")))
    D.tinted(ax, x + 0.02, ky - 0.03, 0.14, 0.06, "grey", "the margin, in words beside it", z=0)
    ax.text(x + 0.2, ky, f"the margin of ±{margin_words} points fixed beforehand", fontsize=style.SIZE["small"],
            ha="left", va="center_baseline", color=style.INK)


def _forest(ax, x_of, y: float, value: float, low: float | None, high: float | None, kind: str,
            thin: bool = False) -> None:
    """One row of a forest on an axis of differences (`x_of`: a difference of shares to inches): the interval as a
    line with end ticks and the estimate as the route's mark; the axis's tinted margin is drawn once by the panel.
    A form the shared modules lack (a forest row with a tinted margin)."""
    colour = style.SECONDARY if thin else style.INK
    if low is not None and high is not None:
        a, b = x_of(low), x_of(high)
        ax.plot([a, b], [y, y], color=colour, linewidth=style.LINE if thin else 0.8, zorder=4, solid_capstyle="butt")
        for end in (a, b):
            ax.plot([end, end], [y - 0.016, y + 0.016], color=colour, linewidth=style.LINE, zorder=4)
    D.mark(ax, x_of(value), y, kind, True, 2.9 if thin else 3.5, z=6, color=colour)


# ---- d: what one call does not read ---------------------------------------------------------------------------------


def unread(fig, src: Sources, top: float, bottom: float, right: float) -> None:
    """Panel d: five short rows, each a bar from zero with its number and a grey line that says what it counts:
    names that only one database used, read right, with NCBI's own files on NCBI's placeholder names as a square;
    identifiers their database withdrew, answered with the gene they were last attached to (hatched: an answer
    where the database says none); approved symbols answered with another gene record of the same name; a mouse
    table keyed by NCBI gene ids, behind the sources tried in turn."""
    y = D.heading(fig, "d", "what one call does not read", LEFT, top,
                  "analysis after the held-out half was opened\n(Supplementary Table 3), except the first bar")
    height = y - bottom
    ax = blank(fig, 0.0, bottom, right, height, xlim=(0, right), ylim=(0, height))
    lx, b0, b1, tx = LEFT + 0.16, LEFT + 0.16, 0.62, right - 0.01
    one = src.values.values.get("authority_record.one_database_idtrack_share")
    loc = src.after("after.authority_record.one_database.loc.ncbi_files_right")
    ncbi = src.after("after.connected.ncbi.withdrawn_answered")
    uniprot = src.after("after.connected.uniprot_unreviewed.deleted_answered")
    symbols = src.after("after.knowledge.approved_another_gene.idtrack")
    mouse = src.after("after.crossmodal.behind.arrays.gpl1261")
    items = (
        ("names only one database used", "read right; ■ NCBI’s files " + src.words(
            "{aft:after.authority_record.one_database.loc.ncbi_files_right}"), "ink",
         V.estimate(one.raw) if one else None, loc.value,
         src.words("{valc:authority_record.one_database_idtrack_share}%", bare="")),
        ("NCBI gene ids NCBI withdrew", "answered with the gene last attached", "hatch", ncbi.value, None,
         src.words("{aftk:after.connected.ncbi.withdrawn_answered} of {aftn:after.connected.ncbi.withdrawn_answered}")),
        ("UniProt accessions deleted", "hatched: the database says none", "hatch", uniprot.value, None,
         src.words("{aftk:after.connected.uniprot_unreviewed.deleted_answered} of "
                   "{aftn:after.connected.uniprot_unreviewed.deleted_answered}")),
        ("approved symbols", "answered with another gene’s record", "harm", symbols.k / symbols.n, None,
         src.words("{aftk:after.knowledge.approved_another_gene.idtrack} of "
                   "{aftn:after.knowledge.approved_another_gene.idtrack}")),
        ("a mouse array keyed by NCBI ids", "behind the sources tried in turn", "grey", abs(mouse.value) / 100, None,
         src.words("{aft:after.crossmodal.behind.arrays.gpl1261} points")),
    )
    pitch = (height - 0.02) / len(items)
    yy = height - 0.01
    for label, sub, fill, share, square, text in items:
        yy -= pitch
        yc = yy + pitch / 2 + 0.04
        ax.text(lx, yc, label, fontsize=style.SIZE["small"], ha="left", va="center_baseline", color=style.INK)
        ax.text(tx, yc, text, fontsize=style.SIZE["small"], ha="right", va="center_baseline", color=style.INK)
        yb = yc - 0.075
        ax.text(b1 + 0.05, yb, sub, fontsize=style.SIZE["small"], ha="left", va="center_baseline",
                color=style.SECONDARY)
        lo, hi = yb - 0.008, yb + 0.03
        mid = (lo + hi) / 2
        ax.add_patch(Rectangle((b0, lo), b1 - b0, hi - lo, facecolor=style.LANE, edgecolor="none", zorder=1))
        w = share * (b1 - b0) if share is not None else 0.0
        if fill == "hatch":
            ax.add_patch(Rectangle((b0, lo), w, hi - lo, facecolor=style.PAPER, edgecolor=style.SECONDARY,
                                   hatch="//////", linewidth=0.4, zorder=2))
        elif fill == "harm":
            ax.add_patch(Rectangle((b0, mid - 0.012), max(w, 0.004), 0.024, facecolor=style.HARM,
                                   edgecolor="none", zorder=2))
        elif share is not None:
            ax.add_patch(Rectangle((b0, lo), w, hi - lo, zorder=2, edgecolor="none",
                                   facecolor=style.INK if fill == "ink" else style.MUTED))
        if square is not None:
            D.mark(ax, b0 + square * (b1 - b0), mid, "careful", True, 3.3, z=5)


# ---- a: ten kinds meet at one gene ----------------------------------------------------------------------------------


ENTRIES = (
    ("gene", "Ensembl gene id", "ensembl", "gene"),
    ("gene", "", "ensembl", "older"),
    ("gene", "a retired gene id", "ensembl", None),
    ("gene", "the committee’s symbol", "external", "symbol"),
    ("gene", "a count table’s symbol", "external", "table"),
    ("gene", "a name in an association paper", "external", None),
    ("gene", "a name printed with primers", "external", None),
    ("gene", "a name one database used", "external", None),
    ("gene", "NCBI gene id", "external", "NCBI gene"),
    ("transcript", "RefSeq", "external", "RefSeq"),
    ("protein", "UniProt accession", "external", "UniProt"),
)
"""The entries of the open record of panel a, in order: its level (gene, transcript, protein), its words, whose it
is (Ensembl's, or another database's or a name: green) and where the stored case fills it (None: a kind of the
scorecard that the stored record does not hold, drawn open). The ten kinds of the scorecard are the entries of the
gene and the protein (the second, the gene id on the older assembly, is named by that assembly); RefSeq, at the
transcript, is the step by which Ensembl reaches the protein."""


def record(fig, src: Sources, top: float, bottom: float, right: float) -> None:
    """Panel a, a drawing: RACK1's lane through the releases, the row of the older list read by its name at its
    release and carried by Ensembl's record to the release asked, and under its answer the open record of the gene
    with the identifiers of the ten kinds of the scorecard, each at the level where Ensembl attaches it, filled from
    the stored record (`paper.cases`, figure 1: its thread, its reading and the field `levels`)."""
    style.letter(fig, "a", LEFT, top + 0.012)
    height = top - bottom
    ax = blank(fig, 0.0, bottom, right, height, xlim=(0, right), ylim=(0, height))
    cases = C.load("fig1")
    if cases is None:
        D.awaiting(ax, "the cases of the illustrations (idtrack-repro paper cases)", frame=False)
        return
    rec = cases["record"]
    gene = rec["gene"].split(".")[0]
    thread = cases["threads"][gene]
    first, last = cases["shelf"]
    years = {int(k): v[0] for k, v in cases["years"].items()}
    assemblies = {int(k): v for k, v in cases["assemblies"].items()}
    lx0, lx1 = 0.22, right - 0.12
    pitch = (lx1 - lx0) / (last - first + 1)
    at = Columns({0: pitch, **{r: lx0 + (r - first + 0.5) * pitch for r in range(first, last + 1)}})
    ly = height - 0.19
    lane_of(ax, at, thread, ly, first, last)
    change = min((r for r in assemblies if r > first and assemblies[r] != assemblies[r - 1]), default=None)
    if change is not None:
        x = at.step(change)
        ax.plot([x, x], [ly - 0.05, ly + 0.05], color=style.HANDOFF, linewidth=style.LINE, dashes=(1.6, 1.2),
                zorder=3)
        D.knot(ax, "assembly", x, ly + 0.075, size=4.0, z=8)
    read = next(r for g in cases["groups"] if g["kind"] == "two_names" for r in g["reads"] if r["list"] == 0)
    follow(ax, at, read, {gene: ly}, lead=False, last=last)
    D.knot(ax, "answer", at(last), ly, size=5.6, z=9)
    old_name = read["asked"]
    ax.text(at(read["read_at"]) + 0.05, ly + 0.075, old_name, fontsize=style.SIZE["small"], ha="left",
            va="center_baseline", color=style.INK, fontweight="bold")
    ax.text(at(last) + 0.01, ly + 0.075, rec["name"], fontsize=style.SIZE["small"], ha="right",
            va="center_baseline", color=style.INK, fontweight="bold")
    under = ly - 0.05
    for release, dx, ha in ((first, 0.0, "center"), (read["read_at"], 0.0, "center"), (last, -0.035, "right")):
        ax.text(at(release) + dx, under, f"{release}", fontsize=style.SIZE["small"], ha=ha, va="top",
                color=style.SECONDARY)
    ax.text((at(read["read_at"]) + at(last)) / 2 - 0.05, under, "Ensembl’s releases", fontsize=style.SIZE["small"],
            ha="center", va="top", color=style.SECONDARY)
    # the open record under the answer
    ex0, ex1, etop = 0.04, right - 0.03, ly - 0.16
    D.entry(ax, ex0, 0.03, ex1 - ex0, etop - 0.03)
    ax.annotate("", (at(last), etop + 0.004), (at(last), ly - 0.035),
                arrowprops={"arrowstyle": "-|>", "color": style.INK, "lw": style.LINE, "mutation_scale": 4.5,
                            "shrinkA": 0, "shrinkB": 0})
    ax.text(ex0 + 0.06, etop - 0.03, rec["name"], fontsize=style.SIZE["title"], ha="left", va="top",
            color=style.INK, fontweight="bold", zorder=5)
    ax.text(ex1 - 0.05, etop - 0.035, f"release {rec['release']}, {years.get(rec['release'], '')}",
            fontsize=style.SIZE["small"], ha="right", va="top", color=style.SECONDARY, zorder=5)
    ax.text(ex0 + 0.06, etop - 0.14, "ten kinds of identifier meet at its gene;\nopen: a kind its stored record "
            "does not hold", fontsize=style.SIZE["small"], ha="left", va="top", color=style.SECONDARY, zorder=5,
            linespacing=1.0)
    levels = {lv["database"]: lv for lv in rec["levels"]}
    older = next(((v, a) for v, a, _ in thread["versions"] if assemblies.get(a) != assemblies.get(last)), None)
    filled = {"gene": rec["gene"], "older": older[0] if older else None, "symbol": rec["name"], "table": old_name,
              **{db: ", ".join(lv["ids"]) for db, lv in levels.items()}}
    ensembl = {"transcript": levels.get("RefSeq", {}).get("ensembl"),
               "protein": levels.get("UniProt", {}).get("ensembl")}
    lines: list[tuple] = []
    for level, words, whose, fill in ENTRIES:
        if not lines or lines[-1][0] != level:
            lines.append((level, None, None, None))
        lines.append((level, words, whose, fill))
    rows_top, rows_bottom = etop - 0.33, 0.085
    step = (rows_top - rows_bottom) / (len(lines) - 1)
    gx, wx, ix = ex0 + 0.13, ex0 + 0.18, ex1 - 0.05
    spine = ex0 + 0.075
    ends: dict[str, list[float]] = {}
    for k, (level, words, whose, fill) in enumerate(lines):
        yc = rows_top - k * step
        ends.setdefault(level, []).append(yc)
        if words is None:  # the level's head: the level and Ensembl's id there
            ax.text(gx - 0.035, yc, level, fontsize=style.SIZE["small"], ha="left", va="center_baseline",
                    color=style.SECONDARY, fontstyle="italic", zorder=6)
            if ensembl.get(level):
                ax.text(ix, yc, ensembl[level], fontsize=style.SIZE["small"], ha="right", va="center_baseline",
                        color=style.SECONDARY, zorder=6)
            continue
        ax.plot([spine, gx - 0.025], [yc, yc], color=style.SECONDARY, linewidth=style.LINE, zorder=5)
        value = filled.get(fill) if fill else None
        hue = style.EXTERNAL if whose == "external" else style.INK
        h = 0.02
        ax.add_patch(Rectangle((gx - h, yc - h), 2 * h, 2 * h, facecolor=hue if value else style.PAPER,
                               edgecolor=hue, linewidth=0.6, zorder=6))
        if fill == "older" and older:
            # the gene id on the older assembly: the assembly's glyph and name stand for the kind's words
            D.knot(ax, "assembly", wx + 0.03, yc + 0.012, size=3.8, z=8)
            words = f"on {assemblies.get(older[1], '')}"
            ax.text(wx + 0.075, yc, words, fontsize=style.SIZE["small"], ha="left", va="center_baseline",
                    color=style.INK, zorder=6)
        else:
            ax.text(wx, yc, words, fontsize=style.SIZE["small"], ha="left", va="center_baseline",
                    color=style.INK if value else style.SECONDARY, zorder=6)
        if value:
            ax.text(ix, yc, value, fontsize=style.SIZE["small"], ha="right", va="center_baseline", color=style.INK,
                    fontweight="bold", zorder=6)
    for ys in ends.values():
        ax.plot([spine, spine], [max(ys) + 0.02, min(ys)], color=style.INK, linewidth=1.4, solid_capstyle="butt",
                zorder=5)


# ---- the sheet ------------------------------------------------------------------------------------------------------


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    band = 3.02                               # the top of the scorecard
    split = HEIGHT - 1.92                     # between a and d
    record(fig, src, top=HEIGHT - 0.03, bottom=split, right=1.78)  # drawn in the order of their letters
    tasks(fig, src, top=HEIGHT - 0.03, bottom=band + 0.07, left=1.88)
    scorecard(fig, src, top=band, bottom=0.0)
    unread(fig, src, top=split - 0.06, bottom=band + 0.07, right=1.78)
    return fig
