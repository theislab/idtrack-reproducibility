"""Figure 8: IDTrack in every situation in which data carry a gene identifier.

- a, ten situations meet at one gene: the open record of RACK1 at the release asked, with the identifiers of the ten
  situations of the scorecard that Ensembl attaches to its gene and protein, filled where the stored record holds
  them, and RefSeq, the step by which Ensembl reaches the protein (`record`; the stored cases of `paper.cases`,
  figure 1);
- b, sixteen real tasks, each in its own unit: for each task the share that the usual route, the careful route and
  IDTrack miss, on one logarithmic axis (`tasks`; the rows are `paper.tasks.TASKS`, from `design.TASK_ROUTES`);
- c, the scorecard: for each situation IDTrack's share and the careful route's, their paired difference against the
  margin fixed beforehand and the verdict, with the database's own history file where it was read after the opening
  (`scorecard`; `results/paper/scorecard.tsv`);
- d, where IDTrack falls short of a source, or answers where the database says none, with the size of each
  (`unread`).

IDTrack's circle is filled where the call was given the list's release or date (by the caller, or dated by the call
itself from the whole list) and open where it was given none (`DATED`, `TASK_DATED`); the careful route's square is
always filled and the usual route's diamond always open.

Every printed number is a stated key or a row of the table of analyses made after the opening; every mark is
placed from them or from the stored scorecard. Sources: the experiments `uc_lists`, `survey`, `uc_lncrna`,
`uc_gwas`, `crossmodal`, `portal`, `uc_models`, `recount`, `tools`, `connected`, `authority_record`, `knowledge`
(docs/experiments), through the registry and `results/paper/`.
"""
from __future__ import annotations

import csv
import math
from collections.abc import Sequence
from pathlib import Path

from matplotlib.patches import Rectangle

from idtrack_reproducibility.paper import cases as C
from idtrack_reproducibility.paper import values as V
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures import blank, style
from idtrack_reproducibility.paper.figures.panels import Columns, Sources, follow, lane_of
from idtrack_reproducibility.paper.tasks import NO_MARK, TASKS, missed

__all__ = ["HEADLINE", "HEIGHT", "draw", "record", "scorecard", "tasks", "unread"]

HEIGHT = 6.45
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
HEADLINE = ("IDTrack reads ten situations in which data carry a gene identifier, through time and across databases, "
            "and shows for every answer its path, its tie or its silence; no single source reads across them.")
EDGE = 0.045
"""The sheet's margin on every side: nothing nearer the trim."""
LEFT = EDGE
SCORECARD = "results/paper/scorecard.tsv"
"""The scorecard as `idtrack-repro paper scorecard` writes it (docs/paper.md, "The scorecard")."""

# ---- b: the sixteen tasks ------------------------------------------------------------------------------------------


LOG = (0.0005, 1.0)
"""The ends of panel b's axis: a twentieth of a percent to all; a share of zero stands on the foot left of it."""
TICKS = (0.001, 0.01, 0.1, 1.0)

TASK_DATED = {
    "uc_lists.instance_names_alone_own_rows": False,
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
samples read alone (`uc_lists`, `idtrack_names_only`); the dating of a list (`survey`); the names printed with primers
given no release (`uc_lncrna`); association papers' names given the paper's date (`uc_gwas`); the count table dated by
itself (`uc_lists`, `idtrack_selfdated`); the portal's markers and the published signatures undated (`idtrack_undated`);
the tables of other data types with no release (`crossmodal`, "The default call"), the chromatin scores read at
the table's own date (`idtrack_dated`, the reading the key states); the portal from the old pin
(`portal`); the classifier and the tutorial at the stated or dated release (`uc_models`, `idtrack_inferred:given`)."""


def tasks(fig, src: Sources, top: float, bottom: float, left: float) -> None:
    """Panel b: per task one row on a logarithmic axis of what each route misses, the usual route (an open
    diamond), the careful route (a grey square) and IDTrack (an ink circle, filled or open by how its call was made,
    `TASK_DATED`), joined by a line; at the right the task's unit and its n. No sum and no mean over tasks. The title
    says that IDTrack misses less than the usual route only where it does so in every task that has the usual
    route's mark."""
    shares_by_task = [{name: missed(src, t, getattr(t, name)) for name in ("usual", "careful", "call")} for t in TASKS]
    fewer = all(v["usual"] is None or v["call"] is None or v["call"] < v["usual"] for v in shares_by_task)
    title = ("{scorecard.tasks} real tasks: in each, IDTrack misses a fraction of what the usual route misses"
             if fewer else "{scorecard.tasks} real tasks: from the usual route to IDTrack")
    y = D.heading(fig, "b", D.wrap(fig, src.words(title, bare=title.replace("{scorecard.tasks} r", "r")),
                                   style.WIDTH - left - 0.2, "title", True, vector=True), left, top)
    width = style.WIDTH - left - EDGE
    ax = blank(fig, left, bottom, width, y - bottom, xlim=(0, width), ylim=(0, y - bottom))
    height = y - bottom
    x0, x1 = 1.28, 2.42                                  # the axis, inches from the panel's left
    foot = x0 - 0.1                                      # where a share of zero stands
    span = math.log10(LOG[1]) - math.log10(LOG[0])

    def at(share: float) -> float:
        if share <= 0:
            return foot
        return x0 + (math.log10(min(max(share, LOG[0]), LOG[1])) - math.log10(LOG[0])) / span * (x1 - x0)

    ky = height - 0.075
    _key(ax, 0.16, ky, (("usual", False, "the usual route"), ("careful", True, "the careful route"),
                        ("idtrack", True, "IDTrack, at the list’s date"),
                        ("idtrack", False, "no release given")))
    axis_y = 0.2
    top_rows = height - 0.11
    groups = [g for i, g in enumerate(t.group for t in TASKS) if i == 0 or TASKS[i - 1].group != g]
    head = 0.14
    pitch = (top_rows - axis_y - 0.04 - head * len(groups)) / len(TASKS)
    yy = top_rows
    last = None
    for task, shares in zip(TASKS, shares_by_task):
        if task.group != last:
            yy -= head
            ax.text(0.0, yy + 0.045, task.group, fontsize=style.SIZE["note"], ha="left", va="center_baseline",
                    color=style.SECONDARY)
            if last is None:
                ax.text(x1 + 0.09, yy + 0.045, "n, in the task’s unit", fontsize=style.SIZE["small"], ha="left",
                        va="center_baseline", color=style.SECONDARY)
            ax.plot([0.0, width], [yy + 0.115] * 2, color=style.HAIRLINE, linewidth=style.LINE, zorder=0)
            last = task.group
        yy -= pitch
        yc = yy + pitch / 2
        ax.plot([foot, x1], [yc, yc], color=style.HAIRLINE, linewidth=0.4, zorder=1)
        ax.text(foot - 0.07, yc, task.label, fontsize=style.SIZE["small"], ha="right", va="center_baseline",
                color=style.INK)
        placed = [at(v) for v in shares.values() if v is not None]
        if len(placed) > 1:
            ax.plot([min(placed), max(placed)], [yc, yc], color=style.SECONDARY, linewidth=style.THREAD["focus"],
                    zorder=2, solid_capstyle="butt")
        if any(v is not None and v <= 0 for v in shares.values()):
            D.break_mark(ax, foot + 0.05, yc, rise=0.028)
        if shares["usual"] is None and task.usual.key == NO_MARK and task.usual.words:
            ax.text(x0 - 0.02, yc, src.words(task.usual.words, bare="few series state one"),
                    fontsize=style.SIZE["small"],
                    ha="left", va="center_baseline", color=style.SECONDARY,
                    bbox={"facecolor": style.PAPER, "edgecolor": "none", "pad": 0.4})
        for name, kind, dated, size in (("careful", "careful", True, 3.5), ("usual", "usual", False, 4.1),
                                        ("call", "idtrack", TASK_DATED.get(task.call.key, True), 3.8)):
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
    D.break_mark(ax, foot + 0.05, axis_y, rise=0.028)
    ax.text((foot + x1) / 2, axis_y - 0.15, "share missed: not read right, lost or left out (logarithmic)",
            fontsize=style.SIZE["small"], ha="center", va="top", color=style.INK)


def _key(ax, x: float, y: float, items, size: str = "small", gap: float = 0.1) -> float:
    """A key of route marks in one line from (x, y) inches: for each (kind, dated, words) the mark and its words;
    returns the x after the last."""
    for kind, dated, words in items:
        D.mark(ax, x, y, kind, dated, 3.9 if kind == "usual" else 3.5)
        t = ax.text(x + (0.065 if kind == "usual" else 0.05), y, words, fontsize=style.SIZE[size], ha="left",
                    va="center_baseline",
                    color=style.INK, fontweight="bold" if kind == "idtrack" and dated else "normal")
        x += 0.05 + D.text_width(t) + gap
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
"""The situations of the scorecard, by the key of IDTrack's share (the scorecard's `idtrack_key`): the situation and
its careful route in the paper's words (manuscript notes/FIGURE_PLAN.md, Figure 8c)."""

DATED = {
    "recount.pooled.within_idtrack": True,
    "recount.pooled.across_idtrack": True,
    "tools.idtrack_recorded_share": True,
    "table1.protein.idtrack_inferred_share": False,
    "authority_record.idtrack_share": True,
    "uc_gwas.idtrack_share": True,
    "uc_lncrna.primers_idtrack_share": False,
    "authority_record.one_database_idtrack_share": True,
    "uc_lists.table_idtrack_dated_share": True,
    "table1.ncbi.idtrack_inferred_share": False,
}
"""How IDTrack's call of each situation was made, by the key of its share: True where it was given the release (the
recount, from the older release; the retired gene ids, each question with its own releases; the symbols of a date,
from the release current at the file's date, `authority_record`; the association papers' names, from the paper's
date) or dated the whole list itself (the count table, `idtrack_selfdated`); False where it was given none (the
unreviewed UniProt accessions and the NCBI gene ids, `connected`; the names printed with primers, `uc_lncrna`)."""

TURNED = {"authority_record.committee_margin_points"}
"""Differences stated as the careful route less the call: printed turned, as IDTrack less the careful route, like
their neighbours (the stated value, interval and all, with its sign changed), and drawn on IDTrack's side."""

FILE_ROWS = {
    "table1.protein.idtrack_inferred_share": "connected.uniprot_unreviewed",
    "table1.ncbi.idtrack_inferred_share": "connected.ncbi",
}
"""The situations under which the database's own history file was read after the opening: the rows' prefix in the
table of analyses made after the opening."""

DIFF = (-0.09, 0.10)
"""The ends of the axis of differences (shares: −9 to +10 points)."""

WORDS = ("no", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten", "eleven", "twelve")


def _word(n: int) -> str:
    return WORDS[n] if 0 <= n < len(WORDS) else str(n)


def _turned(text: str) -> str:
    """A printed number with its sign changed: "6.0" as "−6.0", "−0.5" as "0.5"; an empty text stays empty."""
    text = text.strip()
    if not text:
        return text
    if text[0] in "−-":
        return text[1:]
    return "−" + text


def scorecard_rows(repository: Path) -> list[dict[str, str]]:
    """The rows of the stored scorecard, in its order."""
    with open(repository / SCORECARD, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def tally(src: Sources, rows: Sequence[dict[str, str]]) -> tuple[int, int]:
    """The situations within the margin or ahead, and the situations with a verdict, counted from the verdict keys
    (`scorecard.verdict.<key>`)."""
    verdicts = [src.values.values[f"scorecard.verdict.{r['idtrack_key']}"].raw for r in rows
                if f"scorecard.verdict.{r['idtrack_key']}" in src.values.values]
    return sum(v in ("ahead", "within") for v in verdicts), len(verdicts)


def _number(text: str) -> float | None:
    return float(text) if text not in ("", "nan", "None") else None


def scorecard(fig, src: Sources, top: float, bottom: float) -> None:
    """Panel c: the scorecard as a drawn table, one row per situation in the scorecard's order: the situation and its
    careful route; IDTrack's share (circle, filled or open by how its call was made, `DATED`) and the careful route's
    (square) on a share axis from zero; their paired difference with its interval on an axis of points with the
    margin tinted (`_forest`); the verdict in words. Under NCBI gene ids and UniProt accessions, two thin rows of the
    analysis after the opening (†): the database's own history file read first, and the file followed by IDTrack
    where it is silent."""
    rows = scorecard_rows(src.repository)
    level, judged = tally(src, rows)
    count = src.words("{scorecard.kinds}", bare="")
    title = (f"IDTrack reads all {count} situations, each otherwise served by its own careful route; it is within the "
             f"margin of that route or ahead of it in {_word(level)} of {_word(judged)}" if judged and count
             else "IDTrack reads every situation, each otherwise served by its own careful route")
    y = D.heading(fig, "c", D.wrap(fig, title, style.WIDTH - LEFT - 0.2, "title", True, vector=True), LEFT, top)
    margin_words = src.words("{scorecard.margin_points}", bare="a")
    height = y - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, height, xlim=(0, style.WIDTH), ylim=(0, height))
    margin = _number(rows[0]["margin"]) or 0.02
    kx = LEFT + 0.16                      # the situation and its careful route
    s0, s1 = 2.32, 2.76                   # the share axis, 0 to 100 %
    d0, d1 = 2.95, 3.78                   # the axis of differences
    tx = 4.52                             # the right edge of the difference's words
    vx = 4.6                              # the verdict

    def share_x(v: float) -> float:
        return s0 + v * (s1 - s0)

    def diff_x(v: float) -> float:
        return d0 + (min(max(v, DIFF[0]), DIFF[1]) - DIFF[0]) / (DIFF[1] - DIFF[0]) * (d1 - d0)

    heads_y = height - 0.08
    for x, words, ha in ((kx, "situation, and its careful route", "left"),
                         ((s0 + s1) / 2, "share read right", "center"),
                         (d0, "IDTrack less the careful route, points (95% CI)", "left"),
                         (vx, "verdict", "left")):
        ax.text(x, heads_y, words, fontsize=style.SIZE["small"], ha=ha, va="center_baseline",
                color=style.SECONDARY)
    axis_y, first = 0.24, heads_y - 0.05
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
        dated = DATED.get(key, True)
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
            D.mark(ax, share_x(call), yc, "idtrack", dated, 3.5, z=6)
        diff = _number(r["difference"])
        if diff is not None and r["difference_key"]:
            _forest(ax, diff_x, yc, diff, _number(r["difference_low"]), _number(r["difference_high"]), "idtrack",
                    dated=dated)
            dk = r["difference_key"]
            if dk in TURNED:
                c, lo, hi = (src.words(f"{{{part}:{dk}}}", bare="") for part in ("valc", "vallow", "valhigh"))
                text = f"{_turned(c)} ({_turned(hi)} to {_turned(lo)})" if c else ""
            else:
                text = src.words(f"{{valc:{dk}}} ({{vallow:{dk}}} to {{valhigh:{dk}}})", bare="")
            ax.text(tx, yc, text, fontsize=style.SIZE["tick"], ha="right", va="center_baseline", color=style.INK)
        elif key == "uc_lists.table_idtrack_dated_share":
            ck = r["comparator_key"]
            two(yc, src.words(f"{{valk:{key}}} and {{valk:{ck}}}", bare=""),
                src.words(f"of {{valn:{key}}} rows, IDTrack first", bare=""), size="small")
        else:
            two(yc, src.words(f"{{valc:{key}}}% ({{vallow:{key}}} to {{valhigh:{key}}})", bare=""),
                "read right by IDTrack")
        vkey = f"scorecard.verdict.{key}"
        if vkey in values:
            ax.text(vx, yc, values[vkey].plain, fontsize=style.SIZE["tick"], ha="left", va="center_baseline",
                    color=style.INK, fontweight="bold")
        else:
            words = "no verdict"
            if r["verdict"] == "few":
                words += f":\n{_word(int(float(r['units'])))} deposits"
            ax.text(vx, yc, words, fontsize=style.SIZE["small"], ha="left", va="center", color=style.SECONDARY,
                    linespacing=1.15)
        if key in FILE_ROWS:
            prefix = f"after.{FILE_ROWS[key]}"
            for row, words, mark, diff_row, diff_words in (
                    (f"{prefix}.history_first_right", "† the database’s own history file, read first", "careful",
                     f"{prefix}.idtrack_minus_history_first", ""),
                    (f"{prefix}.history_then_idtrack_right", "† the file, then IDTrack where it is silent", "other",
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
    ky = 0.035
    x = _key(ax, kx + 0.04, ky, (("idtrack", True, "IDTrack, at the list’s date"), ("idtrack", False,
                                 "no release given"), ("careful", True, "the careful route"),
                                 ("other", True, "† the file, then IDTrack")))
    D.tinted(ax, x + 0.02, ky - 0.03, 0.14, 0.06, "grey", "the margin, in words beside it", z=0)
    ax.text(x + 0.2, ky, f"the margin, ±{margin_words} points, fixed beforehand", fontsize=style.SIZE["small"],
            ha="left", va="center_baseline", color=style.INK)


def _forest(ax, x_of, y: float, value: float, low: float | None, high: float | None, kind: str,
            thin: bool = False, dated: bool = True) -> None:
    """One row of a forest on an axis of differences (`x_of`: a difference of shares to inches): the interval as a
    line with end ticks and the estimate as the route's mark; the axis's tinted margin is drawn once by the panel.
    A form the shared modules lack (a forest row with a tinted margin)."""
    colour = style.SECONDARY if thin else style.INK
    if low is not None and high is not None:
        a, b = x_of(low), x_of(high)
        ax.plot([a, b], [y, y], color=colour, linewidth=style.LINE if thin else 0.8, zorder=4, solid_capstyle="butt")
        for end in (a, b):
            ax.plot([end, end], [y - 0.016, y + 0.016], color=colour, linewidth=style.LINE, zorder=4)
    D.mark(ax, x_of(value), y, kind, dated, 2.9 if thin else 3.5, z=6, color=colour)


# ---- d: where IDTrack falls short, or answers where the database says none -------------------------------------


def unread(fig, src: Sources, top: float, bottom: float) -> None:
    """Panel d, across the sheet: five rows, each a bar from zero with its number and a grey line that says what it
    counts: names that only one database used, read right, with NCBI's own files on NCBI's placeholder names as a
    square; identifiers their database withdrew or deleted, answered with the gene they were last attached to
    (hatched: an answer where the database says none); approved symbols answered with another gene record of the
    same name; a mouse table keyed by NCBI gene ids, behind the sources tried in turn. Every bar but the first is an
    analysis after the opening (†)."""
    y = D.heading(fig, "d", "where IDTrack falls short of a source, or answers where the database says none", LEFT,
                  top)
    height = y - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, height, xlim=(0, style.WIDTH), ylim=(0, height))
    lx, b0, b1, tx, gx = LEFT + 0.16, 1.62, 2.62, 3.36, 3.44
    one = src.values.values.get("authority_record.one_database_idtrack_share")
    loc = src.after("after.authority_record.one_database.loc.ncbi_files_right")
    ncbi = src.after("after.connected.ncbi.withdrawn_answered")
    uniprot = src.after("after.connected.uniprot_unreviewed.deleted_answered")
    symbols = src.after("after.knowledge.approved_another_gene.idtrack")
    mouse = src.after("after.crossmodal.behind.arrays.gpl1261")
    items = (
        ("names that only one database used", "read right; ■ NCBI’s own files " + src.words(
            "{aft:after.authority_record.one_database.loc.ncbi_files_right}†"), "record",
         V.estimate(one.raw) if one else None, loc.value,
         src.words("{valc:authority_record.one_database_idtrack_share}%", bare="")),
        ("NCBI gene ids NCBI withdrew", "answered with the gene last attached", "hatch", ncbi.value,
         None, src.words("{aftk:after.connected.ncbi.withdrawn_answered} of "
                         "{aftn:after.connected.ncbi.withdrawn_answered}†")),
        ("UniProt accessions UniProt deleted", "answered with the gene last attached", "hatch",
         uniprot.value, None,
         src.words("{aftk:after.connected.uniprot_unreviewed.deleted_answered} of "
                   "{aftn:after.connected.uniprot_unreviewed.deleted_answered}†")),
        ("approved symbols", "answered with another gene’s record", "harm", symbols.k / symbols.n,
         None, src.words("{aftk:after.knowledge.approved_another_gene.idtrack} of "
                         "{aftn:after.knowledge.approved_another_gene.idtrack}†")),
        ("a mouse array keyed by NCBI gene ids", "behind the sources tried in turn", "grey",
         abs(mouse.value) / 100, None, src.words("{aft:after.crossmodal.behind.arrays.gpl1261} points†")),
    )
    key_h = 0.11
    pitch = (height - key_h - 0.02) / len(items)
    yy = height - 0.02
    for label, sub, fill, share, square, text in items:
        yy -= pitch
        yc = yy + pitch / 2
        ax.text(lx, yc, label, fontsize=style.SIZE["small"], ha="left", va="center_baseline", color=style.INK)
        ax.text(tx, yc, text, fontsize=style.SIZE["small"], ha="right", va="center_baseline", color=style.INK)
        ax.text(gx, yc, sub, fontsize=style.SIZE["small"], ha="left", va="center_baseline", color=style.SECONDARY)
        lo, hi = yc - 0.012, yc + 0.034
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
                                   facecolor=style.HISTORY if fill == "record" else style.MUTED))
        if square is not None:
            D.mark(ax, b0 + square * (b1 - b0), mid, "careful", True, 3.3, z=5)
    # the key of the fills, on one line under the rows
    ky = 0.04
    x = lx
    for fill, words in (("record", "IDTrack’s answers read right"), ("hatch", "answered where the database says none"),
                        ("harm", "another gene"), ("grey", "points behind")):
        if fill == "hatch":
            ax.add_patch(Rectangle((x, ky - 0.018), 0.12, 0.04, facecolor=style.PAPER, edgecolor=style.SECONDARY,
                                   hatch="//////", linewidth=0.4, zorder=2))
        elif fill == "harm":
            ax.add_patch(Rectangle((x, ky - 0.01), 0.12, 0.024, facecolor=style.HARM, edgecolor="none", zorder=2))
        else:
            ax.add_patch(Rectangle((x, ky - 0.018), 0.12, 0.04, edgecolor="none", zorder=2,
                                   facecolor=style.HISTORY if fill == "record" else style.MUTED))
        t = ax.text(x + 0.16, ky, words, fontsize=style.SIZE["small"], ha="left", va="center_baseline",
                    color=style.SECONDARY)
        x += 0.16 + D.text_width(t) + 0.14


# ---- a: ten situations meet at one gene ------------------------------------------------------------------------------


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
    ("transcript", "RefSeq", "step", "RefSeq"),
    ("protein", "UniProt accession", "external", "UniProt"),
)
"""The entries of the open record of panel a, in order: its level (gene, transcript, protein), its words, whose it
is (Ensembl's, or another database's or a name: green; "step": no situation of the scorecard, drawn without a
square) and where the stored case fills it (None: a situation of the scorecard of which the stored record holds no
identifier, drawn open). The ten situations of the scorecard are the entries of the gene and the protein (the second,
the gene id on the older assembly, is named by that assembly); RefSeq, at the transcript, is the step by which Ensembl
reaches the protein."""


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
    ax.text(at(last) - 0.06, ly + 0.075, rec["name"], fontsize=style.SIZE["small"], ha="right",
            va="center_baseline", color=style.INK, fontweight="bold")
    under = ly - 0.05
    for release, dx, ha in ((first, 0.0, "center"), (read["read_at"], 0.0, "center"), (last, -0.035, "right")):
        ax.text(at(release) + dx, under, f"{release}", fontsize=style.SIZE["small"], ha=ha, va="top",
                color=style.SECONDARY)
    ax.text((at(read["read_at"]) + at(last)) / 2 - 0.05, under, "Ensembl’s releases", fontsize=style.SIZE["small"],
            ha="center", va="top", color=style.SECONDARY)
    # the open record under the answer
    ex0, ex1, etop = EDGE + 0.012, right - 0.03, ly - 0.16
    D.entry(ax, ex0, 0.03, ex1 - ex0, etop - 0.03)
    ax.annotate("", (at(last), etop + 0.004), (at(last), ly - 0.035),
                arrowprops={"arrowstyle": "-|>", "color": style.INK, "lw": style.LINE, "mutation_scale": 4.5,
                            "shrinkA": 0, "shrinkB": 0})
    ax.text(ex0 + 0.06, etop - 0.03, rec["name"], fontsize=style.SIZE["title"], ha="left", va="top",
            color=style.INK, fontweight="bold", zorder=5)
    ax.text(ex1 - 0.05, etop - 0.035, f"release {rec['release']}, {years.get(rec['release'], '')}",
            fontsize=style.SIZE["small"], ha="right", va="top", color=style.SECONDARY, zorder=5)
    ax.text(ex0 + 0.06, etop - 0.15, "ten situations meet at its gene;\nopen: none in the stored record",
            fontsize=style.SIZE["small"], ha="left", va="top", color=style.SECONDARY, zorder=5, linespacing=1.2)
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
    rows_top, rows_bottom = etop - 0.37, 0.1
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
        value = filled.get(fill) if fill else None
        if whose == "step":
            # no situation of its own: the step to the protein, a line without a square, in grey
            ax.plot([spine, gx + 0.02], [yc, yc], color=style.SECONDARY, linewidth=style.LINE, zorder=5)
            ax.text(wx, yc, words, fontsize=style.SIZE["small"], ha="left", va="center_baseline",
                    color=style.SECONDARY, zorder=6)
            if value:
                ax.text(ix, yc, value, fontsize=style.SIZE["small"], ha="right", va="center_baseline",
                        color=style.SECONDARY, zorder=6)
            continue
        ax.plot([spine, gx - 0.025], [yc, yc], color=style.SECONDARY, linewidth=style.LINE, zorder=5)
        hue = style.EXTERNAL if whose == "external" else style.INK
        h = 0.02
        ax.add_patch(Rectangle((gx - h, yc - h), 2 * h, 2 * h, facecolor=hue if value else style.PAPER,
                               edgecolor=hue, linewidth=0.6, zorder=6))
        if fill == "older" and older:
            # the gene id on the older assembly: the assembly's glyph and name stand for the situation's words
            D.knot(ax, "assembly", wx + 0.045, yc + 0.012, size=3.8, z=8)
            words = f"on {assemblies.get(older[1], '')}"
            ax.text(wx + 0.095, yc, words, fontsize=style.SIZE["small"], ha="left", va="center_baseline",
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
    """The figure, its panels placed by hand (inches from the sheet's lower left corner), in the order of their
    letters: a and b side by side, c across the sheet under them, d across the sheet at its foot."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    fig.canvas.draw()  # a renderer, for the widths of words
    top = HEIGHT - 0.06
    band = 3.93                               # the top of the scorecard
    foot = 0.86                               # the top of panel d
    record(fig, src, top=top, bottom=band + 0.1, right=1.78)
    tasks(fig, src, top=top, bottom=band + 0.08, left=1.88)
    scorecard(fig, src, top=band, bottom=foot + 0.08)
    unread(fig, src, top=foot, bottom=0.05)
    return fig
