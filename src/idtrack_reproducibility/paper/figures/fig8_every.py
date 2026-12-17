"""Figure 8: one call against the routes an expert would assemble.

- a, 16 tasks, each in its own unit, under a drawn key of the three routes (the usual route, the current table; the
  careful route, another search for each task; IDTrack, its graph of every release, its circle filled or open by how
  the call was made): for each task the share that each route misses, on one logarithmic axis (`tasks`; the rows are
  `paper.tasks.TASKS`, from `design.TASK_ROUTES`, under the short names of `SHORT`), a route counted on another
  population than the task's n with that population beside its mark;
- b, the scorecard: its title counts the situations in which IDTrack is within the margin of the careful route or
  ahead, of those with a verdict, and says so where it holds of every situation judged by data. The situations with
  a verdict stand in two groups by what judges their answers, data or a database's own record
  (`design.SCORECARD_PRINTED`, `judge`): for each IDTrack's share and the careful route's in two columns, their
  paired difference against the margin, drawn as its rule reads (a dashed line at its lower edge and the line at
  zero, `fig5_across.margin_line`), and the verdict. Under them, in blocks of their own, the two situations without
  a verdict, and the comparisons made after the held-out half was opened in which a database's own history file
  comes first and IDTrack follows where the file gives no gene, each with the gain over the file alone
  (`scorecard`; `results/paper/scorecard.tsv`).

IDTrack's circle is filled where the call was given the list's release or date (by the caller, or dated by the call
itself from the whole list) and open where it was given none (the printed scorecard's `call`, `TASK_DATED`); the
careful route's square is always filled and the usual route's diamond always open, each keyed in the words of
`draw.CALLED`; a route beside the careful route that was not fixed beforehand is the filled triangle, named where it
stands (`draw.TRIANGLE`). The marks are named once, in panel a's key. The two halves side by side are Extended Data
Figure 11's. The design's words (a situation, its careful route, a task's unit) are printed as Extended Data Tables 1
and 2 print them (`paper.words.printed`).

Every printed number is a stated key, a row of the table of analyses made after the opening, or, for panel b's
differences, the stored scorecard's cell as Extended Data Table 1 prints it (`table_difference`); every mark is placed
from them or from the stored scorecard. Sources: the experiments `uc_lists`, `survey`,
`uc_lncrna`, `uc_gwas`, `crossmodal`, `portal`, `uc_models`, `recount`, `tools`, `connected`, `authority_record`,
`knowledge` (docs/experiments), through the registry and `results/paper/`.
"""
from __future__ import annotations

import csv
import math
from collections.abc import Sequence
from pathlib import Path

from idtrack_reproducibility.paper import design, numbers
from idtrack_reproducibility.paper import words as W
from idtrack_reproducibility.paper import scorecard as ed_table
from idtrack_reproducibility.paper import values as V
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures import blank, style
from idtrack_reproducibility.paper.figures.fig5_across import margin_line
from idtrack_reproducibility.paper.figures.panels import Sources
from idtrack_reproducibility.paper.tasks import NO_MARK, TASKS, missed

__all__ = ["HEADLINE", "HEIGHT", "draw", "scorecard", "tasks"]

HEIGHT = 6.45
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
HEADLINE = ("One call against the routes an expert would assemble: IDTrack is within the margin or ahead in six of the "
            "eight situations that have a verdict, and behind in two.")
EDGE = 0.045
"""The sheet's margin on every side: nothing nearer the trim."""
LEFT = EDGE
RIGHT = style.WIDTH - EDGE
SCORECARD = "results/paper/scorecard.tsv"
"""The scorecard as `idtrack-repro paper scorecard` writes it (docs/paper.md, "The scorecard")."""
RELEASE_FILE = "after.uc_lists.rows.human.table_right_tiers.right"
"""The row of the table of analyses made after the opening with the rows of the held-out human count tables that the
file of the deposit's release matches to the right gene when each gene is followed through both tiers: panel b
prints it beside the careful route of the count tables fixed beforehand (the file through the gene history alone,
the scorecard's comparator), as another route named in the panel (the filled triangle)."""

# ---- a: the 16 tasks ------------------------------------------------------------------------------------------------


LOG = (0.0005, 1.0)
"""The ends of panel a's axis: a twentieth of a percent to all; a share of zero stands on the foot left of it."""
TICKS = (0.001, 0.01, 0.1, 1.0)

TASK_DATED = {
    "uc_lists.instance_names_alone_own_rows": True,
    "survey.idtrack_check_held": True,
    "uc_lncrna.primers_idtrack_right": False,
    "uc_gwas.idtrack_share": True,
    "uc_lists.unread_idtrack_share": True,
    "uc_lists.portal_idtrack_markers": False,
    "uc_lncrna.signatures_idtrack": False,
    "crossmodal.legacy_idtrack_lost": False,
    "crossmodal.array_idtrack_lost": False,
    "crossmodal.guides_idtrack_lost": False,
    "crossmodal.chromatin_idtrack_lost": True,
    "crossmodal.network_idtrack_kept_share": False,
    "crossmodal.pqtl_idtrack_lost": False,
    "portal.idtrack_restored": True,
    "uc_models.classifier_idtrack_back_share": True,
    "uc_models.tutorial_restored_idtrack": True,
}
"""How IDTrack's call of each task was made, by the key of its number (`design.TASK_ROUTES`, the call's `key`): True
where it was given the list's release or date, or dated the whole list itself; False where it was given none. From
each key's route in `results/paper/stated.tsv` and the experiment's document (docs/experiments): the names of the two
samples alone, each list dated by itself (`survey`, `idtrack_names_only`); the dating of a list (`survey`); the names
printed with primers given no release (`uc_lncrna`); association papers' names given the paper's date (`uc_gwas`);
the count table dated by itself (`uc_lists`, `idtrack_selfdated`); the portal's markers and the published signatures
undated (`idtrack_undated`); the tables of other data types with no release (`crossmodal`, "The default call"), the
chromatin scores at the table's own date (`idtrack_dated`, the call the key states); the portal from the old pinned
release (`portal`); the classifier and the tutorial at the stated or dated release (`uc_models`,
`idtrack_inferred:given`)."""

SHORT = {
    "uc_lists.instance_names_alone_own_rows": "2 samples of one series",
    "survey.idtrack_check_held": "disagreement with a stated release",
    "uc_lncrna.primers_idtrack_right": "names with primers",
    "uc_gwas.idtrack_share": "association papers’ names",
    "uc_lists.unread_idtrack_share": "names-only count tables",
    "uc_lists.portal_idtrack_markers": "a deposit’s markers",
    "uc_lncrna.signatures_idtrack": "published signatures",
    "crossmodal.legacy_idtrack_lost": "legacy tumor matrix",
    "crossmodal.array_idtrack_lost": "expression array",
    "crossmodal.guides_idtrack_lost": "guide library",
    "crossmodal.chromatin_idtrack_lost": "chromatin scores",
    "crossmodal.network_idtrack_kept_share": "protein network",
    "crossmodal.pqtl_idtrack_lost": "proteomic platform",
    "portal.idtrack_restored": "portal’s change of release",
    "uc_models.classifier_idtrack_back_share": "CellTypist’s features",
    "uc_models.tutorial_restored_idtrack": "scGPT’s tutorial",
}
"""Each task's name on the sheet, by the key of its call (`design.TASK_ROUTES`): the thing joined or matched, in a
few words; Extended Data Table 2 gives the task in full."""
CAREFUL_SAID = {"uc_lists.unread_idtrack_share": "both tiers"}
"""The words printed before a task's careful route where it walks otherwise than the careful route of the same items
elsewhere: the count tables' file is walked here through both tiers, where panel b's careful route of the count
tables walks the gene history alone (Figure 3f and panel b draw this walk as the filled triangle)."""
GROUPS = {"through time": "through time", "across databases and data types": "across\ndatabases and\ndata types",
          "frozen and pooled lists": "fixed and\npooled lists"}
"""The groups of the tasks (`design.TASKS`) as set beside their first rows, broken to the column's width."""
PUBLISHED_TOOL = ("survey.guessers_held", "genevintage")
"""The task that has no usual route and no route of an expert's making: its careful route is a published tool for
estimating a release, drawn with the careful route's square as `design.TASK_ROUTES` sets it in that column, and named
beside it (the key counts that tool's answers)."""
RECOVERS = 0.5
"""The title's claim: wherever a task has the usual route's mark, IDTrack misses less than this part of what the usual
route misses; the panel is not drawn where a row breaks it."""


def _volumes(ax, x: float, y: float, n: int, dark: Sequence[int] = (), pitch: float = 0.062, tall: float = 0.15,
             apart: float = 0.0) -> float:
    """A row of `n` small volumes of the shelf from x, standing on y, those of `dark` in black; `apart` sets them
    off from one another as separate sources. Returns the row's right edge."""
    for i in range(n):
        left = x + i * (pitch + apart)
        D.volume(ax, left, y, pitch - 0.012, tall, fill=style.INK if i in dark else style.SPINES[i % 2],
                 edge=style.INK if i in dark else style.SECONDARY)
    return x + n * (pitch + apart) - apart


def _routes_key(ax, left: float, top: float, right: float) -> float:
    """The three routes, each drawn once as the key of its mark: a line from an identifier, which carries no mark
    of its own (the open ring is IDTrack given no release, in the key under the drawing), to a gene. The usual route
    looks it up in the current table, the last volume of the shelf, and often finds no gene (the dashed open square);
    the careful route tries sources in turn, a different set for each task; IDTrack follows Ensembl's
    record through every release in one call (the ribbon of the record). Under each drawing its mark and its name,
    and under the name what the route is; under IDTrack's, its two circles in the words of `draw.CALLED`, one line
    each. Returns the height under the key."""
    cells = (("usual", left, 1.3), ("careful", left + 1.42, 1.5), ("idtrack", left + 3.04, right - left - 3.04))
    y = top - 0.1
    lead = style.LEAD["note"]
    for kind, x, _ in cells:
        if kind == "usual":
            end = _volumes(ax, x + 0.22, y - 0.075, 7, dark=(6,))
            ax.plot([x + 0.02, end + 0.16], [y, y], color=style.MUTED, linewidth=style.THREAD["context"], zorder=2)
            D.knot(ax, "none", end + 0.16, y, size=5.6, z=7)
        elif kind == "careful":
            ax.plot([x + 0.02, x + 0.22], [y, y], color=style.SECONDARY, linewidth=style.THREAD["context"], zorder=2)
            end = x + 0.22
            for k in range(3):
                end = _volumes(ax, end, y - 0.075, 2, dark=(0, 1) if k == 2 else (), apart=0.0)
                if k < 2:
                    ax.annotate("", (end + 0.11, y), (end + 0.02, y), arrowprops={
                        "arrowstyle": "-|>", "color": style.SECONDARY, "linewidth": style.LINE,
                        "mutation_scale": 5, "shrinkA": 0, "shrinkB": 0})
                    end += 0.13
            ax.plot([end, end + 0.16], [y, y], color=style.SECONDARY, linewidth=style.THREAD["context"], zorder=2)
            D.knot(ax, "answer", end + 0.16, y, size=5.6, z=7)
        else:
            end = _volumes(ax, x + 0.22, y - 0.075, 12)
            D.ribbon(ax, [x + 0.02, end + 0.16], [y, y], "record", "path", z=4)
            D.knot(ax, "answer", end + 0.16, y, size=5.8, z=7)
    y -= 0.075 + 0.03 + lead / 2
    for kind, x, _ in cells:
        if kind == "idtrack":
            for k, dated in enumerate((True, False)):
                _key(ax, x + 0.04, y - k * lead, (("idtrack", dated, D.CALLED[dated]),))
            continue
        _key(ax, x + 0.04, y, ((kind, kind == "careful", f"{kind} route"),))
        words = {"usual": "the current table", "careful": "another search for each task"}[kind]
        ax.text(x + 0.11, y - lead, words, fontsize=style.SIZE["note"], ha="left", va="center_baseline",
                color=style.SECONDARY)
    return y - 1.5 * lead - 0.07


def _key(ax, x: float, y: float, items, size: str = "note", gap: float = 0.14) -> float:
    """A key of route marks in one line from (x, y) inches: for each (kind, dated, words) the mark and its words;
    returns the x after the last."""
    for kind, dated, words in items:
        D.mark(ax, x, y, kind, dated, 3.9 if kind == "usual" else 3.5)
        t = ax.text(x + (0.07 if kind == "usual" else 0.055), y, words, fontsize=style.SIZE[size], ha="left",
                    va="center_baseline", color=style.INK, fontweight="bold")
        x += 0.055 + D.text_width(t) + gap
    return x


def _population(way) -> str:
    """The population a route is counted on where it is not the task's n (`Way.own_n`), as a template of its number:
    the n of its "<k> of <n>" (a stated key, or the n of a row of the table of analyses made after the opening)."""
    n = way.counted.split(" of ", 1)[1]
    return "{" + n + "}"


def tasks(fig, src: Sources, top: float, bottom: float, left: float) -> None:
    """Panel a: under the drawn key of the three routes, per task one row on a logarithmic axis of what each route
    misses: the usual route (an open diamond), the careful route (a grey square) and IDTrack (a black circle, filled or
    open by how its call was made, `TASK_DATED`), the marks counted on the task's n joined by a line; at the right the
    task's n in its unit. No sum and no mean over tasks. The title says that wherever a usual route exists IDTrack
    misses less than half as many items, computed from the rows: in every task that has the usual route's mark IDTrack
    misses under `RECOVERS` of what that route misses, and the panel is not drawn where a row breaks it. A route counted
    on another population than the task's n (`Way.own_n`: the careful routes of the first two tasks) stands off the
    line, that population printed before the row's first mark; a careful route that walks otherwise than the same items'
    route elsewhere has its words printed before its mark (`CAREFUL_SAID`). The task without a usual route sets IDTrack
    against a published tool, drawn with the careful route's square and named there (`PUBLISHED_TOOL`). Where the square
    and the circle of a row would hide each other they stand over and under the row's line; a share of zero stands apart
    at the left, past a break that is clear of its mark. The groups' names stand in a column of their own beside their
    first rows."""
    shares_by_task = [{name: missed(src, t, getattr(t, name)) for name in ("usual", "careful", "call")} for t in TASKS]
    pairs = [(t.call.key, v["usual"], v["call"]) for t, v in zip(TASKS, shares_by_task)
             if v["usual"] is not None and v["call"] is not None]
    broken = [key for key, usual, call in pairs if not call < RECOVERS * usual]
    if not pairs or broken:
        raise ValueError("Figure 8a's title says that wherever a usual route exists IDTrack misses less than half as "
                         f"many items; the rows break it: {', '.join(broken) or 'no task has both marks'}")
    title = "wherever a usual route exists, IDTrack misses less than half as many items"
    y = D.heading(fig, "a", D.wrap(fig, title, style.WIDTH - left - 0.2, "title", True, vector=True), left, top)
    width = style.WIDTH - left - EDGE
    ax = blank(fig, left, bottom, width, y - bottom, xlim=(0, width), ylim=(0, y - bottom))
    height = y - bottom
    top_rows = _routes_key(ax, 0.16, height - 0.04, width)
    x0, x1 = 2.28, 4.0                                   # the axis, inches from the panel's left
    foot = x0 - 0.17                                     # where a share of zero stands
    gap = foot + 0.085                                   # the break between zero and the axis, clear of a mark
    near = 0.035                                         # two marks nearer than this stand over each other
    span = math.log10(LOG[1]) - math.log10(LOG[0])

    def at(share: float) -> float:
        if share <= 0:
            return foot
        return x0 + (math.log10(min(max(share, LOG[0]), LOG[1])) - math.log10(LOG[0])) / span * (x1 - x0)

    axis_y = 0.2
    groups = [g for i, g in enumerate(t.group for t in TASKS) if i == 0 or TASKS[i - 1].group != g]
    between = 0.045
    pitch = (top_rows - axis_y - 0.03 - between * (len(groups) - 1)) / len(TASKS)
    yy = top_rows
    ax.plot([0.16, width], [yy + 0.02] * 2, color=style.HAIRLINE, linewidth=style.LINE, zorder=0)
    last = None
    for task, shares in zip(TASKS, shares_by_task):
        if task.group != last:
            if last is not None:
                yy -= between
                ax.plot([0.16, width], [yy + between / 2] * 2, color=style.HAIRLINE, linewidth=style.LINE, zorder=0)
            ax.text(0.16, yy - pitch / 2 + 0.052, GROUPS.get(task.group, task.group), fontsize=style.SIZE["note"],
                    ha="left", va="top", color=style.SECONDARY, linespacing=1.12)
            last = task.group
        yy -= pitch
        yc = yy + pitch / 2
        ax.plot([foot, x1], [yc, yc], color=style.HAIRLINE, linewidth=0.4, zorder=1)
        ax.text(foot - 0.09, yc, SHORT.get(task.call.key, task.label), fontsize=style.SIZE["tick"], ha="right",
                va="center_baseline", color=style.INK)
        placed = [at(v) for v in shares.values() if v is not None]
        # the line joins only the marks counted on the task's n: a route counted on another population stands apart
        joined = [at(v) for name, v in shares.items()
                  if v is not None and not (name != "call" and getattr(task, name).own_n)]
        if len(joined) > 1:
            ax.plot([min(joined), max(joined)], [yc, yc], color=style.SECONDARY, linewidth=style.THREAD["focus"],
                    zorder=2, solid_capstyle="butt")
        if any(v is not None and v <= 0 for v in shares.values()):
            D.break_mark(ax, gap, yc, rise=0.028)
        tool = shares["usual"] is None and task.usual.key == NO_MARK and PUBLISHED_TOOL[0] in task.careful.key
        # a route counted on another population than the task's n: that population, before the row's first mark
        # (and the published tool's name, where the careful route is one)
        own = [way for way in (task.usual, task.careful) if way.own_n]
        if own:
            n_words = src.words(_population(own[0]), bare="")
            said = ", ".join(w for w in (PUBLISHED_TOOL[1] if tool else "",
                                         f"on {n_words} {W.printed(task.noun)}" if n_words else "") if w)
            if said:
                ax.text(min(placed) - 0.08, yc, said, fontsize=style.SIZE["note"], ha="right", va="center_baseline",
                        color=style.SECONDARY, bbox={"facecolor": style.PAPER, "edgecolor": "none", "pad": 0.4})
        elif task.call.key in CAREFUL_SAID and shares["careful"] is not None:
            ax.text(at(shares["careful"]) - 0.08, yc, CAREFUL_SAID[task.call.key], fontsize=style.SIZE["note"],
                    ha="right", va="center_baseline", color=style.SECONDARY,
                    bbox={"facecolor": style.PAPER, "edgecolor": "none", "pad": 0.4})
        # where the careful route's square and IDTrack's circle would hide each other, the square stands a little
        # over the row's line and the circle a little under it
        both = shares["careful"] is not None and shares["call"] is not None
        lift = 0.017 if both and abs(at(shares["careful"]) - at(shares["call"])) < near else 0.0
        for name, kind, dated, size, dy in (("careful", "careful", True, 3.5, lift), ("usual", "usual", False, 4.1, 0),
                                            ("call", "idtrack", TASK_DATED.get(task.call.key, True), 3.8, -lift)):
            v = shares[name]
            if v is None:
                continue
            D.mark(ax, at(v), yc + dy, kind, dated, size, z=6 if name != "call" else 7)
        ax.text(x1 + 0.12, yc, f"{src.words(task.n, bare='n')} {W.printed(task.noun)}",
                fontsize=style.SIZE["tick"], ha="left", va="center_baseline", color=style.INK)
    # the axis
    ax.plot([x0, x1], [axis_y, axis_y], color=style.SECONDARY, linewidth=style.LINE)
    for t in TICKS:
        ax.plot([at(t)] * 2, [axis_y, axis_y - 0.025], color=style.SECONDARY, linewidth=style.LINE)
        ax.text(at(t), axis_y - 0.04, D.percent(t, 0) if t >= 0.01 else D.percent(t, 1),
                fontsize=style.SIZE["tick"], ha="center", va="top", color=style.SECONDARY)
    ax.plot([foot] * 2, [axis_y, axis_y - 0.025], color=style.SECONDARY, linewidth=style.LINE)
    ax.text(foot, axis_y - 0.04, "0", fontsize=style.SIZE["tick"], ha="center", va="top", color=style.SECONDARY)
    D.break_mark(ax, gap, axis_y, rise=0.028)
    ax.text(foot - 0.09, axis_y - 0.04, "share missed, log scale", fontsize=style.SIZE[style.AXIS_TITLE],
            ha="right", va="top", color=style.SECONDARY)


# ---- b: the scorecard -----------------------------------------------------------------------------------------------


JUDGES = (("data", "judged by data"), ("record", "judged by a database’s own record"))
"""The two groups of the scorecard, by what judges a situation's answers (`design.SCORECARD_PRINTED`, `judge`), each
with its heading."""
NO_VERDICT = ("none", "few")
"""The stored verdicts of a situation that has none: no careful route was fixed, or too few units are judged."""

SITUATION = {
    "tools.idtrack_recorded_share": "retired gene IDs (IDTrack without inferred links)",
    "table1.protein.idtrack_inferred_share": "unreviewed UniProt accessions no longer attached",
    "authority_record.idtrack_share": "symbols that HGNC knows",
    "uc_lists.table_idtrack_dated_share": "count tables deposited with names alone",
    "table1.ncbi.idtrack_inferred_share": "NCBI gene IDs no longer attached",
}
"""A situation's words on the sheet where they differ from the printed scorecard's (`design.SCORECARD_PRINTED`,
`kind`), by the key of IDTrack's share: the authority by its name, the call without inferred links said in the row,
the identifiers of other databases as those an Ensembl release once attached and the last release no longer
attaches, the count tables as the text names them."""
CAREFUL = {
    "recount.pooled.within_idtrack": D.TIERS[0],
    "recount.pooled.across_idtrack": "the same walk, across the change",
    "tools.idtrack_recorded_share": "the REST service, followed to its end",
    "table1.protein.idtrack_inferred_share": "its release’s table, then Ensembl’s gene history",
    "authority_record.idtrack_share": "HGNC’s own table",
    "uc_gwas.idtrack_share": "5 sources tried in turn",
    "uc_lncrna.primers_idtrack_share": "the newest archived table",
    "authority_record.one_database_idtrack_share": "no careful route",
    "uc_lists.table_idtrack_dated_share": "the reference’s file, through the gene history alone",
    "table1.ncbi.idtrack_inferred_share": "its release’s table, then Ensembl’s gene history",
}
"""The careful route of each situation in the panel's words, by the key of IDTrack's share (the scorecard's
`idtrack_key`): the printed scorecard's route (`design.SCORECARD_PRINTED`, `careful`) at the length of a row, Ensembl's
REST service by the name the paper gives it after its first mention. The walk of both tiers is named in full in the row
that first walks it (`draw.TIERS`). The count tables' is the route
fixed beforehand, the reference's file through the gene history alone (the scorecard's comparator); the same file
through both tiers stands beside it (`RELEASE_FILE`)."""
FILES = (
    ("table1.protein.idtrack_inferred_share", "unreviewed UniProt accessions no longer attached",
     "history_first_right", "history_then_idtrack_right", "history_then_idtrack_minus_history_first"),
    ("table1.ncbi.idtrack_inferred_share", "NCBI gene IDs no longer attached", "history_first_right",
     "history_then_idtrack_right", "history_then_idtrack_minus_history_first"),
    ("authority_record.idtrack_share", "every changed symbol (HGNC’s, then NCBI’s files)", "files_right",
     "files_then_idtrack_right", "files_then_idtrack_minus_files"),
)
"""The comparisons made after the held-out half was opened in which a database's own history file comes first and
IDTrack follows where the file gives no gene: for each the situation it belongs to (the key of IDTrack's share,
whose printed entry or `CHANGED` names the rows' prefix in the table of analyses made after the opening), its
words, and the rows of the file's share, of the file followed by IDTrack, and of the gain."""
CHANGED = {"authority_record.idtrack_share": "after.authority_record.changed"}
"""The prefix of the rows of a comparison of `FILES` whose situation's printed entry names no history file: the
changed symbols of every kind, another population than the situation's."""

DIFF = (-0.105, 0.105)
"""The ends of the axis of differences (shares: −10.5 to +10.5 points), which holds every interval drawn."""
TICKS_DIFF = (-0.1, -0.05, 0.0, 0.05, 0.1)
"""The ticks of the axis of differences under the situations with a verdict; the axis of the gains over a history
file takes those from zero."""
ITEMS = {"within": "gene", "across": "gene"}
"""The item of a situation whose share of identical answers is printed (`identical`), where it is not the situation's
unit, by the word of its row of the table of analyses made after the opening (`design.SCORECARD_PRINTED`,
`concordance`): the recount's are genes, each weighted by its molecules."""
NOTHING = 0.0005
"""An interval of a difference rounds to nothing where both its ends are nearer zero than half of the last printed
place (a twentieth of a point): the cell then prints the share of identical answers, as Extended Data Table 1 does
(`identical`)."""

FEW = "–"
"""What a share prints for a situation judged on fewer than `values.SMALL` held-out items."""


def table_difference(r: dict[str, str]) -> str:
    """A situation's paired difference, IDTrack less the careful route, with its interval, as Extended Data Table 1
    prints it: its cell of `paper.scorecard.printed`, made by the table's formats (one decimal, two where an end of the
    interval lies within a tenth of a point of zero), in plain type, the ends of the interval joined by "to" as the
    sheet's other intervals are. Empty where the table prints none."""
    def cell(fields: tuple[str, str, str], fmt):
        def made(row: dict[str, str]) -> str:
            if not all(row.get(f) for f in fields):
                return ""
            inner = fmt(row) if callable(fmt) and not isinstance(fmt, V.Format) else fmt
            return V.interval(inner)([float(row[f]) for f in fields]).plain
        return made

    cells = {"idtrack": cell(("idtrack", "idtrack_low", "idtrack_high"), V.percent(1)),
             "careful": cell(("careful", "careful_low", "careful_high"), V.percent(1)),
             "difference": cell(("difference", "difference_low", "difference_high"), numbers._difference_places)}
    text = next(x["difference"] for x in ed_table.printed([r], cells) if "difference" in x)
    if not text:
        return ""
    estimate, interval = text.split(" (", 1)
    low, high = interval.rstrip(")").split("\u2013")
    return f"{estimate} ({low} to {high})"


def identical(src: Sources, key: str) -> str:
    """The share of a situation's items to which IDTrack and the careful route give the identical answer, in the
    cell's words: the row of the table of analyses made after the opening that the printed scorecard names for the
    situation (`design.SCORECARD_PRINTED`, `concordance`), as Extended Data Table 1 prints it; where the items are
    the situation's genes (`ITEMS`), said as the agreement of the two routes by gene."""
    word = printed()[key]["concordance"][0]
    said = f"agreement by {ITEMS[word]}" if word in ITEMS else "identical answers"
    return src.words(f"{said}: {{aft:after.scorecard.concordance.{word}.identical}}")


def printed() -> dict[str, dict]:
    """The rows of the printed scorecard (`design.SCORECARD_PRINTED`), by the key of IDTrack's share."""
    return {row["idtrack"]: row for row in design.SCORECARD_PRINTED}


def scorecard_rows(repository: Path) -> list[dict[str, str]]:
    """The rows of the stored scorecard, in its order."""
    with open(repository / SCORECARD, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def ordered(rows: Sequence[dict[str, str]]) -> list[dict[str, str]]:
    """The scorecard's rows by what judges them (`JUDGES`), each group in the scorecard's order."""
    words = printed()
    place = {name: k for k, (name, _) in enumerate(JUDGES)}
    return sorted(rows, key=lambda r: place[words[r["idtrack_key"]]["judge"]])


def _number(text: str) -> float | None:
    return float(text) if text not in ("", "nan", "None") else None


def release_file(src: Sources) -> tuple[int, int] | None:
    """The rows of the held-out human count tables that the release's own file reads right when it is followed
    through both tiers, and the rows asked (the row `RELEASE_FILE` of the table of analyses made after the opening:
    the deposits read by order, the held-out half); None where the table has no such row."""
    if RELEASE_FILE not in src.after_rows:
        return None
    row = src.after(RELEASE_FILE)
    return int(row.k), int(row.n)


def _share(src: Sources, key: str, value: float | None) -> str:
    """A share as the column prints it, in percent without the sign: the stated key's own print where it has one,
    else the stored scorecard's share to the same place."""
    if value is None:
        return ""
    try:
        text = src.words(f"{{valc:{key}}}", bare="") if key else ""
    except KeyError:
        text = ""
    return text or D.percent(value, 1).rstrip("%")


def _prefix(key: str) -> str:
    """The prefix of the rows of a comparison of `FILES` in the table of analyses made after the opening."""
    files = printed()[key].get("files")
    return files[0] if files else CHANGED[key]


def scorecard(fig, src: Sources, top: float, bottom: float) -> None:
    """Panel b: the scorecard as a drawn table. The title counts, of the situations with a verdict, those in which
    IDTrack is within the margin of the careful route or ahead (the stated counts of the stored scorecard's
    verdicts), and where every situation judged by data is among them, says so with their number (the rows drawn
    under that heading). The situations with a verdict stand in two groups, by what judges their answers
    (`JUDGES`), one row each (`ordered`): the situation and under it in grey its careful route; IDTrack's share
    (circle, filled or open by how its call was made, the printed scorecard's `call`) and the careful route's (square)
    in two columns; their paired difference with its interval on an axis of points (`TICKS_DIFF`) with the margin
    drawn as the scorecard's rule reads, one-sided: a dashed line at its lower edge and the line at zero
    (`fig5_across.margin_line`), keyed under the axis; and under the verdict in words (`words.verdict`), as fixed,
    the difference as Extended Data Table 1 prints it (`table_difference`). Where the interval of a difference rounds
    to nothing (`NOTHING`) that cell prints the share of identical answers (`identical`).

    Under them, a block of the situations without a verdict, each with what stands in place of one: the count
    tables, judged on fewer than `values.SMALL` deposits, with the rows IDTrack matches to the right gene, the rows
    the careful route fixed beforehand matches (the release's own file through the gene history alone, the square)
    and beside it the same file through both tiers (`release_file`, a row of the table of analyses made after the
    opening, the filled triangle named in place); the names only one database used, with IDTrack's share and its
    interval. Then a block of the comparisons of `FILES`: the file's share, the share of the file followed by
    IDTrack, and the gain as a tick with its interval on an axis of points of its own, on the scale of the
    differences above it. The title's count was fixed before the held-out half was opened; the grouping by what
    judges a situation was made after."""
    rows = ordered(scorecard_rows(src.repository))
    words = printed()
    margin_words = src.words("{scorecard.margin_points}", bare="")
    counted = [src.raw(k) for k in ("scorecard.kinds_within_margin", "scorecard.kinds_judged")]
    title = (f"within {margin_words} points of the careful route or ahead in {int(counted[0])} of "
             f"{int(counted[1])} situations" if margin_words and None not in counted
             else "every situation against its careful route")
    # where every situation judged by data is within the margin or ahead, the title says so, counted from the rows
    by_data = [r for r in rows if r["verdict"] not in NO_VERDICT and words[r["idtrack_key"]]["judge"] == JUDGES[0][0]]
    if margin_words and None not in counted and by_data and all(r["verdict"] in ("within", "ahead") for r in by_data):
        title += f", in all {len(by_data)} {JUDGES[0][1]}"
    y = D.heading(fig, "b", D.wrap(fig, title, style.WIDTH - LEFT - 0.2, "title", True, vector=True), LEFT, top)
    height = y - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, height, xlim=(0, style.WIDTH), ylim=(0, height))
    margin = _number(rows[0]["margin"]) or 0.02
    kx = LEFT + 0.16                      # the situation and its careful route
    m1, s1 = 2.58, 2.86                   # IDTrack's share: its mark, and the right edge of its number
    m2, s2 = 3.0, 3.28                    # the careful route's
    d0, d1 = 3.44, 4.3                    # the axis of differences
    vx, tx = 4.4, RIGHT                   # the verdict; the right edge of the difference's words
    note, tick = style.SIZE["note"], style.SIZE["tick"]
    up, down = 0.05, 0.056                # a situation's two lines, over and under the middle of its row

    def diff_x(v: float) -> float:
        return d0 + (min(max(v, DIFF[0]), DIFF[1]) - DIFF[0]) / (DIFF[1] - DIFF[0]) * (d1 - d0)

    def say(x: float, y_: float, text: str, grey: bool = False, ha: str = "left", **kw):
        return ax.text(x, y_, text, fontsize=note if grey else tick, ha=ha, va="center_baseline",
                       color=style.SECONDARY if grey else style.INK, **kw)

    def share(x_mark: float, x_right: float, y_: float, kind: str, dated: bool, text: str):
        """A share: the route's mark and its number."""
        if text:
            D.mark(ax, x_mark, y_, kind, dated, 3.3, z=5)
            say(x_right, y_, text, ha="right")

    def axis(y_: float, ticks: Sequence[float]) -> None:
        """The axis of points at height `y_`, from its first tick to its last, with its tick labels under it."""
        ax.plot([diff_x(ticks[0]) - 0.03, diff_x(ticks[-1]) + 0.03], [y_, y_], color=style.SECONDARY,
                linewidth=style.LINE)
        for v in ticks:
            ax.plot([diff_x(v)] * 2, [y_, y_ - 0.025], color=style.SECONDARY, linewidth=style.LINE)
            ax.text(diff_x(v), y_ - 0.035, f"{round(v * 100):+d}".replace("+0", "0").replace("-", "−"),
                    fontsize=note, ha="center", va="top", color=style.SECONDARY)

    judged = [r for r in rows if r["verdict"] not in NO_VERDICT]
    unjudged = [r for r in rows if r["verdict"] in NO_VERDICT]
    values = src.values.values
    pitch, head, thin = 0.212, 0.13, 0.12
    # ---- the heads
    yy = height - 0.07
    say(kx, yy, "situation, with its careful route", grey=True)
    say(s1, yy, "IDTrack", grey=True, ha="right")
    say(s2, yy, "careful", grey=True, ha="right")
    say(m1 - 0.12, yy, "right, %:", grey=True, ha="right")
    say(d0, yy, "IDTrack − careful, points", grey=True)
    say(tx, yy, "verdict", grey=True, ha="right")
    yy -= 0.07
    rule = yy
    band_foot = rule - head * len(JUDGES) - pitch * len(judged) - 0.015 * len(JUDGES)
    margin_line(ax, diff_x(-margin), band_foot, rule, z=1)
    # ---- the situations with a verdict
    judge = None
    for r in judged:
        key = r["idtrack_key"]
        if words[key]["judge"] != judge:
            judge = words[key]["judge"]
            yy -= 0.015 if judge != JUDGES[0][0] else 0.0
            ax.plot([LEFT, RIGHT], [yy] * 2, color=style.SECONDARY, linewidth=style.LINE, zorder=2)
            yy -= head
            say(LEFT + 0.02, yy + head / 2 - 0.004, next(h for name, h in JUDGES if name == judge),
                fontweight="bold", bbox={"facecolor": style.PAPER, "edgecolor": "none", "pad": 0.6}, zorder=3)
        dated = words[key]["call"] != "none"
        yy -= pitch
        yc = yy + pitch / 2
        say(kx, yc + up, SITUATION.get(key) or W.printed(words[key]["kind"]).replace("'", "’"))
        say(kx, yc - down, CAREFUL.get(key) or W.printed(words[key]["careful"]).replace("'", "’"), grey=True)
        share(m1, s1, yc + up, "idtrack", dated, _share(src, key, _number(r["idtrack"])))
        share(m2, s2, yc + up, "careful", True, _share(src, r["comparator_key"], _number(r["careful"])))
        diff = _number(r["difference"])
        low, high = _number(r["difference_low"]), _number(r["difference_high"])
        _forest(ax, diff_x, yc + up, diff, low, high, "idtrack", dated=dated)
        nothing = low is not None and high is not None and max(abs(low), abs(high)) < NOTHING
        say(tx, yc - down, identical(src, key) if nothing else table_difference(r), grey=True, ha="right")
        say(vx, yc + up, W.verdict(values[f"scorecard.verdict.{key}"].plain if f"scorecard.verdict.{key}" in values
                                   else r["verdict"]), fontweight="bold")
    ax.plot([diff_x(0)] * 2, [band_foot, rule], color=style.SECONDARY, linewidth=style.LINE, zorder=1)
    yy -= 0.015
    axis(yy, TICKS_DIFF)
    ky = yy - 0.035 - 0.5 * note / 72
    t = say(d0 - 0.12, ky, f"the margin, {margin_words} points", grey=True, ha="right")
    margin_line(ax, d0 - 0.12 - D.text_width(t) - 0.08, ky - 0.045, ky + 0.045, z=1)
    yy -= 0.19
    ax.plot([LEFT, RIGHT], [yy] * 2, color=style.SECONDARY, linewidth=style.LINE, zorder=2)
    # ---- the situations without a verdict
    file_right = release_file(src)
    yy -= head
    say(LEFT + 0.02, yy + head / 2 - 0.004, "no verdict", fontweight="bold")
    for r in unjudged:
        key = r["idtrack_key"]
        dated = words[key]["call"] != "none"
        yy -= pitch
        yc = yy + pitch / 2
        say(kx, yc + up, SITUATION.get(key) or W.printed(words[key]["kind"]).replace("'", "’"))
        say(kx, yc - down, CAREFUL.get(key) or W.printed(words[key]["careful"]).replace("'", "’")
            or "no careful route", grey=True)
        if ed_table.few(r) and file_right:  # on so few deposits no rate is printed: the rows counted, every route
            fixed = r["comparator_key"]
            for n_key in (key, fixed):
                if D.count(file_right[1]) != src.words(f"{{valn:{n_key}}}", bare=D.count(file_right[1])):
                    raise ValueError(f"{RELEASE_FILE}: the reference's file and {n_key} are not counted on the same "
                                     "rows")
            D.mark(ax, m1, yc + up, "idtrack", dated, 3.3, z=5)
            say(m1 + 0.07, yc + up, src.words(f"{{valk:{key}}} of {{valn:{key}}} rows", bare=""))
            say(tx, yc + up, f"{int(float(r['units']))} deposits: too few", grey=True, ha="right")
            # the route fixed beforehand (the square) and, beside it, the same file through both tiers (a triangle)
            D.mark(ax, m1, yc - down, "careful", True, 3.3, z=5)
            t = say(m1 + 0.07, yc - down, src.words(f"{{valk:{fixed}}}", bare=""), grey=True)
            beside = m1 + 0.07 + D.text_width(t) + 0.17
            D.mark(ax, beside, yc - down, "other", True, 3.6, z=5)
            say(beside + 0.07, yc - down, f"{D.count(file_right[0])}, through {D.TIERS[1]}", grey=True)
        else:
            share(m1, s1, yc + up, "idtrack", dated, _share(src, key, _number(r["idtrack"])))
            say(s1 + 0.07, yc + up, src.words(f"({{vallow:{key}}} to {{valhigh:{key}}})", bare=""), grey=True)
    yy -= 0.015
    ax.plot([LEFT, RIGHT], [yy] * 2, color=style.SECONDARY, linewidth=style.LINE, zorder=2)
    # ---- a database's own history file first, then IDTrack
    yy -= head
    say(LEFT + 0.02, yy + head / 2 - 0.004, "a database’s own history file, then IDTrack", fontweight="bold")
    say(s1, yy + head / 2 - 0.004, "the file", grey=True, ha="right")
    say(s2 + 0.06, yy + head / 2 - 0.004, "+ IDTrack", grey=True, ha="right")
    say(d0, yy + head / 2 - 0.004, "gain over the file, points", grey=True)
    block_top = yy
    for key, label, file_row, then_row, gain_row in FILES:
        prefix = _prefix(key)
        yy -= thin
        yt = yy + thin / 2
        say(kx, yt, label)
        say(s1, yt, src.words(f"{{aft:{prefix}.{file_row}}}").rstrip("%"), ha="right")
        say(s2, yt, src.words(f"{{aft:{prefix}.{then_row}}}").rstrip("%"), ha="right")
        d = src.after(f"{prefix}.{gain_row}")
        a, b = diff_x(d.low / 100), diff_x(d.high / 100)
        ax.plot([a, b], [yt, yt], color=style.INK, linewidth=0.8, zorder=4, solid_capstyle="butt")
        ax.plot([diff_x(d.value / 100)] * 2, [yt - 0.03, yt + 0.03], color=style.INK, linewidth=1.4, zorder=5,
                solid_capstyle="butt")
        say(tx, yt, src.words(f"+{{aft:{prefix}.{gain_row}}} ({{aftlow:{prefix}.{gain_row}}} to "
                              f"{{afthigh:{prefix}.{gain_row}}})"), grey=True, ha="right")
    ax.plot([diff_x(0)] * 2, [yy, block_top], color=style.SECONDARY, linewidth=style.LINE, zorder=1)
    axis(yy - 0.02, tuple(v for v in TICKS_DIFF if v >= 0))


def _forest(ax, x_of, y: float, value: float, low: float | None, high: float | None, kind: str,
            dated: bool = True) -> None:
    """One row of a forest on an axis of differences (`x_of`: a difference of shares to inches): the interval as a
    line with end ticks and the estimate as the route's mark; the margin's line is drawn once by the panel. A form the
    shared modules lack (a forest row against the margin's line)."""
    if low is not None and high is not None:
        a, b = x_of(low), x_of(high)
        ax.plot([a, b], [y, y], color=style.INK, linewidth=0.8, zorder=4, solid_capstyle="butt")
        for end in (a, b):
            ax.plot([end, end], [y - 0.016, y + 0.016], color=style.INK, linewidth=style.LINE, zorder=4)
    D.mark(ax, x_of(value), y, kind, dated, 3.5, z=6)


# ---- the sheet ------------------------------------------------------------------------------------------------------


@style.printed
def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner), in the order of their
    letters: a, the tasks under the key of the routes, across the sheet; b, the scorecard, across the sheet under it
    with the larger part of the height."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    fig.canvas.draw()  # a renderer, for the widths of words
    top = HEIGHT - 0.05
    band = top - 2.74                         # the top of the scorecard
    tasks(fig, src, top=top, bottom=band + 0.08, left=LEFT)
    scorecard(fig, src, top=band, bottom=EDGE)
    return fig
