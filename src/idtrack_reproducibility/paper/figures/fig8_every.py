"""Figure 8: IDTrack in every situation in which data carry a gene identifier.

- a, the two halves (`halves`): every accuracy of IDTrack that the paper states, on the open half against the
  held-out half, one point each (`panels.halves_scatter`), and under it the held-out half less the open half of each,
  ordered, with the count of those whose interval excludes zero beside the count expected by chance
  (`panels.halves_differences`; the table of the halves, `results/paper/halves.tsv`); Extended Data Figure 10 draws
  the same forms enlarged;
- b, sixteen tasks, each in its own unit: for each task the share that the usual route, the careful route and
  IDTrack miss, on one logarithmic axis (`tasks`; the rows are `paper.tasks.TASKS`, from `design.TASK_ROUTES`);
- c, the scorecard by what judges a situation's answers, data or a database's own record
  (`design.SCORECARD_PRINTED`, `judge`), the sheet's centre: for each situation IDTrack's share over the careful
  route's, their paired difference against the margin fixed beforehand and the verdict; under a situation whose
  database's own file was read after the opening, that file read first and the file followed by IDTrack
  (`scorecard`; `results/paper/scorecard.tsv`; for the count tables the release's own file through both tiers,
  `RELEASE_FILE`).

IDTrack's circle is filled where the call was given the list's release or date (by the caller, or dated by the call
itself from the whole list) and open where it was given none (the printed scorecard's `call`, `TASK_DATED`); the
careful route's square is always filled and the usual route's diamond always open. The marks are named once, in
panel b's key.

Every printed number is a stated key, a row of the table of analyses made after the opening, or, for panel c's
differences, the stored scorecard's cell as Extended Data Table 1 prints it (`table_difference`); every mark is placed
from them, from the stored scorecard or from the table of the halves. Sources: the experiments `uc_lists`, `survey`,
`uc_lncrna`, `uc_gwas`, `crossmodal`, `portal`, `uc_models`, `recount`, `tools`, `connected`, `authority_record`,
`knowledge` (docs/experiments), through the registry and `results/paper/`.
"""
from __future__ import annotations

import csv
import math
from collections.abc import Sequence
from pathlib import Path

from idtrack_reproducibility.paper import design, numbers
from idtrack_reproducibility.paper import scorecard as ed_table
from idtrack_reproducibility.paper import values as V
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures.panels import (Sources, framed, halves_differences, halves_records,
                                                           halves_scatter)
from idtrack_reproducibility.paper.tasks import NO_MARK, TASKS, missed

__all__ = ["HEADLINE", "HEIGHT", "draw", "halves", "scorecard", "tasks"]

HEIGHT = 6.20
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
HEADLINE = ("IDTrack reads a gene identifier in each of ten situations, through time and across databases: where "
            "data judge, it is within the margin of the careful route or ahead; where a database's own record "
            "judges, that database's own source is first and IDTrack adds to it.")
EDGE = 0.045
"""The sheet's margin on every side: nothing nearer the trim."""
LEFT = EDGE
SCORECARD = "results/paper/scorecard.tsv"
"""The scorecard as `idtrack-repro paper scorecard` writes it (docs/paper.md, "The scorecard")."""
RELEASE_FILE = "after.uc_lists.rows.human.table_right_tiers.right"
"""The row of the table of analyses made after the opening that holds the rows of the held-out human count tables
that the file of the deposit's release reads right when each gene is followed through both tiers: panel c prints it,
with the table's mark, as the careful route of the count tables."""
RECORDED = "(recorded links)"
"""What panel c says at IDTrack's mark in a row whose call was made with inferred links off (the printed
scorecard's `recorded`)."""

# ---- b: the sixteen tasks ------------------------------------------------------------------------------------------


LOG = (0.0005, 1.0)
"""The ends of panel b's axis: a twentieth of a percent to all; a share of zero stands on the foot left of it."""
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
samples read alone, each list dated by itself (`survey`, `idtrack_names_only`); the dating of a list (`survey`); the names printed with primers
given no release (`uc_lncrna`); association papers' names given the paper's date (`uc_gwas`); the count table dated by
itself (`uc_lists`, `idtrack_selfdated`); the portal's markers and the published signatures undated (`idtrack_undated`);
the tables of other data types with no release (`crossmodal`, "The default call"), the chromatin scores read at
the table's own date (`idtrack_dated`, the reading the key states); the portal from the old pin
(`portal`); the classifier and the tutorial at the stated or dated release (`uc_models`, `idtrack_inferred:given`)."""


def tasks(fig, src: Sources, top: float, bottom: float, left: float) -> None:
    """Panel b: per task one row on a logarithmic axis of what each route misses, the usual route (an open
    diamond), the careful route (a grey square) and IDTrack (an ink circle, filled or open by how its call was made,
    `TASK_DATED`), joined by a line; at the right the task's unit and its n. No sum and no mean over tasks. The title
    speaks for both calls of IDTrack, and says that it misses less than the usual route only where it does so in
    every task that has the usual route's mark. A task without a usual route's mark names its careful route in the
    row, in the design's words. Where the square and the circle of a row would hide each other they stand over and
    under the row's line; a share of zero stands apart at the left, past a break that is clear of its mark."""
    shares_by_task = [{name: missed(src, t, getattr(t, name)) for name in ("usual", "careful", "call")} for t in TASKS]
    fewer = all(v["usual"] is None or v["call"] is None or v["call"] < v["usual"] for v in shares_by_task)
    title = ("{scorecard.tasks} tasks: given a release or none, IDTrack misses a fraction of what the usual route "
             "misses" if fewer else "{scorecard.tasks} tasks: from the usual route to IDTrack")
    y = D.heading(fig, "b", D.wrap(fig, src.words(title, bare=title.replace("{scorecard.tasks} t", "t")),
                                   style.WIDTH - left - 0.2, "title", True, vector=True), left, top)
    width = style.WIDTH - left - EDGE
    ax = blank(fig, left, bottom, width, y - bottom, xlim=(0, width), ylim=(0, y - bottom))
    height = y - bottom
    x0, x1 = 1.31, 2.33                                  # the axis, inches from the panel's left
    foot = x0 - 0.14                                     # where a share of zero stands
    gap = foot + 0.085                                   # the break between zero and the axis, clear of a mark
    near = 0.035                                         # two marks nearer than this stand over each other
    span = math.log10(LOG[1]) - math.log10(LOG[0])

    def at(share: float) -> float:
        if share <= 0:
            return foot
        return x0 + (math.log10(min(max(share, LOG[0]), LOG[1])) - math.log10(LOG[0])) / span * (x1 - x0)

    ky = height - 0.075
    _key(ax, 0.03, ky, (("usual", False, "usual route"), ("careful", True, "careful route"),
                        ("idtrack", True, D.CALLED[True]), ("idtrack", False, D.CALLED[False].split(", ", 1)[1])),
         gap=0.085)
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
                ax.text(x1 + 0.09, yy + 0.045, "n, in the task’s unit", fontsize=style.SIZE["note"], ha="left",
                        va="center_baseline", color=style.SECONDARY)
            ax.plot([0.0, width], [yy + 0.115] * 2, color=style.HAIRLINE, linewidth=style.LINE, zorder=0)
            last = task.group
        yy -= pitch
        yc = yy + pitch / 2
        ax.plot([foot, x1], [yc, yc], color=style.HAIRLINE, linewidth=0.4, zorder=1)
        ax.text(foot - 0.07, yc, task.label, fontsize=style.SIZE["note"], ha="right", va="center_baseline",
                color=style.INK)
        placed = [at(v) for v in shares.values() if v is not None]
        if len(placed) > 1:
            ax.plot([min(placed), max(placed)], [yc, yc], color=style.SECONDARY, linewidth=style.THREAD["focus"],
                    zorder=2, solid_capstyle="butt")
        if any(v is not None and v <= 0 for v in shares.values()):
            D.break_mark(ax, gap, yc, rise=0.028)
        if shares["usual"] is None and task.usual.key == NO_MARK and task.careful.words:
            # no usual route: the careful one is named, in words alone that end before the row's first mark, so
            # that no mark stands off its value
            before = min((at(v) for v in shares.values() if v is not None), default=x1)
            ax.text(before - 0.065, yc, "against " + src.words(task.careful.words), fontsize=style.SIZE["small"],
                    ha="right", va="center_baseline", color=style.SECONDARY,
                    bbox={"facecolor": style.PAPER, "edgecolor": "none", "pad": 0.4})
        # where the careful route's square and IDTrack's circle would hide each other, the square stands a little
        # over the row's line and the circle a little under it
        both = shares["careful"] is not None and shares["call"] is not None
        lift = 0.017 if both and abs(at(shares["careful"]) - at(shares["call"])) < near else 0.0
        for name, kind, dated, size, dy in (("careful", "careful", True, 3.5, lift), ("usual", "usual", False, 4.1, 0),
                                            ("call", "idtrack", TASK_DATED.get(task.call.key, True), 3.8, -lift)):
            v = shares[name]
            if v is not None:
                D.mark(ax, at(v), yc + dy, kind, dated, size, z=6 if name != "call" else 7)
        ax.text(x1 + 0.09, yc, f"{src.words(task.n, bare='n')} {task.noun}", fontsize=style.SIZE["note"],
                ha="left", va="center_baseline", color=style.INK)
    # the axis
    ax.plot([x0, x1], [axis_y, axis_y], color=style.SECONDARY, linewidth=style.LINE)
    for t in TICKS:
        ax.plot([at(t)] * 2, [axis_y, axis_y - 0.025], color=style.SECONDARY, linewidth=style.LINE)
        ax.text(at(t), axis_y - 0.04, D.percent(t, 0) if t >= 0.01 else D.percent(t, 1),
                fontsize=style.SIZE["tick"], ha="center", va="top", color=style.SECONDARY)
    ax.plot([foot] * 2, [axis_y, axis_y - 0.025], color=style.SECONDARY, linewidth=style.LINE)
    ax.text(foot, axis_y - 0.04, "0", fontsize=style.SIZE["tick"], ha="center", va="top", color=style.SECONDARY)
    D.break_mark(ax, gap, axis_y, rise=0.028)
    D.axis_title(ax, (foot + x1) / 2, axis_y - 0.15, "share missed, log scale: not read right, lost or left out")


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


JUDGES = (("data", "judged by data", ""),
          ("record", "judged by a database’s own record", ": its source is first, and IDTrack adds to it"))
"""The two groups of the scorecard, by what judges a situation's answers (`design.SCORECARD_PRINTED`, `judge`), in
the order of the panel's claim, each with its heading and with what the heading adds where the rows hold the panel's
claim (`claim`; the first group's claim is the panel's title)."""
NO_VERDICT = ("none", "few")
"""The stored verdicts of a situation that has none: no careful route was fixed, or too few units are judged."""

CAREFUL = {
    "recount.pooled.within_idtrack": D.TIERS[0],
    "recount.pooled.across_idtrack": "the same, across the change",
    "tools.idtrack_recorded_share": "Ensembl’s history service followed to its end",
    "table1.protein.idtrack_inferred_share": "the table of its own release, then Ensembl’s gene history",
    "authority_record.idtrack_share": "HGNC’s own table",
    "uc_gwas.idtrack_share": "a recipe of five sources tried in turn",
    "uc_lncrna.primers_idtrack_share": "the newest archived table",
    "authority_record.one_database_idtrack_share": "no careful route",
    "uc_lists.table_idtrack_dated_share": f"the release’s file, through {D.TIERS[1]}",
    "table1.ncbi.idtrack_inferred_share": "the table of its own release, then Ensembl’s gene history",
}
"""The careful route of each situation in the panel's words, by the key of IDTrack's share (the scorecard's
`idtrack_key`): the printed scorecard's route (`design.SCORECARD_PRINTED`, `careful`) at the length of a row. The
situation's own words are the printed scorecard's (`kind`), in panel a as in panel c. The walk of both tiers is named
in full in the row that first walks them (`draw.TIERS`) and by its two words after."""

ADDED = {"authority_record.idtrack_share": ("after.authority_record.changed", "changed symbols")}
"""The situations whose own source was followed by IDTrack on a part of their lines after the opening: the rows'
prefix in the table of analyses made after the opening, and the part in words (the row says its part: it is another
population than the situation's)."""

DIFF = (-0.09, 0.10)
"""The ends of the axis of differences (shares: −9 to +10 points)."""
NOTHING = 0.0005
"""An interval of a difference rounds to nothing where both its ends are nearer zero than half of the last printed
place (a twentieth of a point): the cell then prints the share of identical answers, as Extended Data Table 1 does
(`identical`)."""

WORDS = ("no", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten", "eleven", "twelve")


def _word(n: int) -> str:
    return WORDS[n] if 0 <= n < len(WORDS) else str(n)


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
    situation (`design.SCORECARD_PRINTED`, `concordance`), as Extended Data Table 1 prints it."""
    word = printed()[key]["concordance"][0]
    return src.words(f"{{aft:after.scorecard.concordance.{word}.identical}}† identical answers")


def printed() -> dict[str, dict]:
    """The rows of the printed scorecard (`design.SCORECARD_PRINTED`), by the key of IDTrack's share."""
    return {row["idtrack"]: row for row in design.SCORECARD_PRINTED}


def scorecard_rows(repository: Path) -> list[dict[str, str]]:
    """The rows of the stored scorecard, in its order."""
    with open(repository / SCORECARD, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def ordered(rows: Sequence[dict[str, str]]) -> list[dict[str, str]]:
    """The scorecard's rows by what judges them (`JUDGES`): in each group the situations with a verdict, then those
    without, each part in the scorecard's order."""
    words = printed()
    place = {name: k for k, (name, _, _) in enumerate(JUDGES)}
    return sorted(rows, key=lambda r: (place[words[r["idtrack_key"]]["judge"]], r["verdict"] in NO_VERDICT))


def later(key: str) -> list[tuple[str, str, str, str, str]]:
    """The thin rows under a situation, of the analysis made after the opening: for each its words, its mark, the
    row of its share, the row of its paired difference and the words before the difference. Under a situation whose
    database's own history file was read (the printed scorecard's `files`): the file read first (the square of a
    source; the difference is IDTrack less the file) and the file followed by IDTrack where the file gives no gene (the
    filled triangle of another route, named by the row). Under a situation of `ADDED`: its own files followed by
    IDTrack, on the part of its lines that the row names."""
    row = printed()[key]
    thin = []
    if row.get("files"):
        prefix, file = row["files"]
        thin += [(f"† {file.replace(chr(39), '’')}, read first", "careful", f"{prefix}.history_first_right",
                  f"{prefix}.idtrack_minus_history_first", ""),
                 ("† the file, then IDTrack where it gives no gene", "other", f"{prefix}.history_then_idtrack_right",
                  f"{prefix}.history_then_idtrack_minus_history_first", "adds ")]
    if key in ADDED:
        prefix, part = ADDED[key]
        thin.append((f"† {part}: its files in turn, then IDTrack", "other", f"{prefix}.files_then_idtrack_right",
                     f"{prefix}.files_then_idtrack_minus_files", "adds "))
    return thin


def claim(src: Sources, rows: Sequence[dict[str, str]]) -> bool:
    """Whether the rows hold the panel's claim. Where data judge, every situation with a verdict is within the margin
    or ahead. Where a database's own record judges, IDTrack is behind that database's own source in every situation
    with a verdict (its careful route, or its history file where that was read: the whole interval under zero), and
    every thin row of the source followed by IDTrack is over the source alone (the whole interval over zero)."""
    words = printed()
    judged = [r for r in rows if r["verdict"] not in NO_VERDICT]
    by = {name: [r for r in judged if words[r["idtrack_key"]]["judge"] == name] for name, _, _ in JUDGES}
    if not by["data"] or not by["record"] or not all(r["verdict"] in ("ahead", "within") for r in by["data"]):
        return False
    for r in by["record"]:
        thin = later(r["idtrack_key"])
        first = [src.after(diff).high / 100 for _, mark, _, diff, _ in thin if mark == "careful"]
        if (first[0] if first else _number(r["difference_high"]) or 0.0) >= 0:
            return False
        if any(src.after(diff).low <= 0 for _, mark, _, diff, _ in thin if mark == "other"):
            return False
    return True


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


def scorecard(fig, src: Sources, top: float, bottom: float) -> None:
    """Panel c: the scorecard as a drawn table in two groups, by what judges a situation's answers (`JUDGES`), one
    row per situation (`ordered`): the situation and under it its careful route; IDTrack's share (circle, filled or
    open by how its call was made, the printed scorecard's `call`; before the circle `RECORDED` where the call was
    made with inferred links off) over the careful route's (square), as numbers;
    their paired difference with its interval on an axis of points with the margin tinted and named at the axis's
    foot, where the triangle of the thin rows is named too (`_forest`), its value as Extended Data Table 1 prints
    it (`table_difference`); the verdict in words. Where
    the interval of a difference rounds to nothing (`NOTHING`) the cell prints the share of identical answers
    (`identical`). The row of the count tables, which has no paired difference, prints the rows read right by the
    release's own file through both tiers (`release_file`, a row of the table of analyses made after the opening,
    marked † at its share and at its count) and by IDTrack. Under a situation, the thin rows of the
    analysis after the opening (†; `later`), each with its mark where its share stands. Where the rows hold the
    panel's claim (`claim`) the title states it for the situations that data judge and the second group's heading
    for those that a database's own record judges."""
    rows = ordered(scorecard_rows(src.repository))
    words = printed()
    margin_words = src.words("{scorecard.margin_points}", bare="")
    holds = bool(margin_words) and claim(src, rows)
    title = (f"where data judge, IDTrack is within {margin_words} points of the careful route or ahead" if holds
             else "every situation against its careful route, by what judges its answers")
    y = D.heading(fig, "c", D.wrap(fig, title, style.WIDTH - LEFT - 0.2, "title", True, vector=True), LEFT, top)
    height = y - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, height, xlim=(0, style.WIDTH), ylim=(0, height))
    margin = _number(rows[0]["margin"]) or 0.02
    kx = LEFT + 0.16                      # the situation and its careful route
    mx, sx = 2.55, 2.81                   # the shares: the route's mark, and the right edge of its number
    d0, d1 = 2.95, 3.66                   # the axis of differences
    tx = 4.54                             # the right edge of the difference's words
    vx = 4.62                             # the verdict

    def diff_x(v: float) -> float:
        return d0 + (min(max(v, DIFF[0]), DIFF[1]) - DIFF[0]) / (DIFF[1] - DIFF[0]) * (d1 - d0)

    heads_y = height - 0.08
    for x, head, ha in ((kx, "situation and its careful route", "left"),
                        (sx, "read right, %", "right"),
                        (d0, "IDTrack minus the careful route, points", "left"),
                        (vx, "verdict", "left")):
        ax.text(x, heads_y, head, fontsize=style.SIZE["note"], ha=ha, va="center_baseline", color=style.SECONDARY)
    axis_y, first = 0.125, heads_y - 0.06
    thin_rows = {r["idtrack_key"]: later(r["idtrack_key"]) for r in rows}
    thin, apart, group = 0.5, 0.1, 0.56   # in rows: a thin row, the space around a situation's thin rows, a heading
    units = (len(rows) + sum(thin * len(t) + 2 * apart for t in thin_rows.values() if t) + group * len(JUDGES))
    unit = (first - axis_y - 0.01) / units
    rule = first - 0.012                  # the rule under the heads: the margin and the zero line end at it
    D.tinted(ax, diff_x(-margin), axis_y, diff_x(margin) - diff_x(-margin), rule - axis_y, "grey",
             f"the margin, ±{margin_words} points", z=0)
    ax.plot([diff_x(0)] * 2, [axis_y, rule], color=style.SECONDARY, linewidth=style.LINE, zorder=1)
    yy = first
    values = src.values.values
    file_right = release_file(src)

    def two(y_: float, upper: str, lower: str) -> None:
        """A cell of the difference's column: its value, and under it in grey what the value is."""
        ax.text(tx, y_ + 0.034, upper, fontsize=style.SIZE["tick"], ha="right", va="center_baseline", color=style.INK)
        ax.text(tx, y_ - 0.057, lower, fontsize=style.SIZE["note"], ha="right", va="center_baseline",
                color=style.SECONDARY)

    def share(y_: float, kind: str, dated: bool, text: str, strong: bool, size: float, after: bool = False,
              call: str = "") -> None:
        """A share of the column: the route's mark and its number; `after`, the mark of the table of analyses made
        after the opening, hung right of the number so that the column's digits stay in line; `call`, words on how
        the call was made, before the route's mark."""
        if text:
            D.mark(ax, mx, y_, kind, dated, size, z=5, color=None if strong else style.SECONDARY)
            ax.text(sx, y_, text, fontsize=style.SIZE["tick" if strong else "note"], ha="right",
                    va="center_baseline", color=style.INK if strong else style.SECONDARY)
            if after:
                ax.text(sx, y_, "†", fontsize=style.SIZE["tick" if strong else "note"], ha="left",
                        va="center_baseline", color=style.INK if strong else style.SECONDARY)
            if call:
                ax.text(mx - 0.075, y_, call, fontsize=style.SIZE["note"], ha="right", va="center_baseline",
                        color=style.SECONDARY)

    judge = None
    for r in rows:
        key = r["idtrack_key"]
        if words[key]["judge"] != judge:
            judge = words[key]["judge"]
            yy -= group * unit
            ax.plot([LEFT, style.WIDTH - EDGE], [yy + group * unit - 0.012] * 2, color=style.SECONDARY,
                    linewidth=style.LINE, zorder=2)
            head, adds = next((h, a) for name, h, a in JUDGES if name == judge)
            ax.text(LEFT + 0.02, yy + 0.4 * group * unit, head + (adds if holds else ""),
                    fontsize=style.SIZE["tick"], ha="left", va="center_baseline", color=style.INK,
                    fontweight="bold", bbox={"facecolor": style.PAPER, "edgecolor": "none", "pad": 0.6}, zorder=3)
        kind = words[key]["kind"].replace("'", "’")
        careful = CAREFUL.get(key) or words[key]["careful"].replace("'", "’") or "no careful route"
        dated = words[key]["call"] != "none"
        yy -= unit
        yc = yy + unit / 2
        ax.text(kx, yc + 0.034, kind, fontsize=style.SIZE["tick"], ha="left", va="center_baseline", color=style.INK)
        ax.text(kx, yc - 0.057, careful, fontsize=style.SIZE["note"], ha="left", va="center_baseline",
                color=style.SECONDARY)
        call, other = _number(r["idtrack"]), _number(r["careful"])
        other_key = r["comparator_key"]
        marked = key == "uc_lists.table_idtrack_dated_share" and bool(file_right)
        if marked:
            other, other_key = file_right[0] / file_right[1], ""
        share(yc + 0.034, "idtrack", dated, _share(src, key, call), True, 3.3,
              call=RECORDED if words[key].get("recorded") else "")
        share(yc - 0.057, "careful", True, _share(src, other_key, other), False, 3.0, after=marked)
        diff = _number(r["difference"])
        if diff is not None and r["difference_key"]:
            low, high = _number(r["difference_low"]), _number(r["difference_high"])
            _forest(ax, diff_x, yc, diff, low, high, "idtrack", dated=dated)
            if low is not None and high is not None and max(abs(low), abs(high)) < NOTHING:
                text = identical(src, key)
            else:
                text = table_difference(r)
            ax.text(tx, yc, text, fontsize=style.SIZE["tick"], ha="right", va="center_baseline", color=style.INK)
        elif key == "uc_lists.table_idtrack_dated_share" and file_right:
            if D.count(file_right[1]) != src.words(f"{{valn:{key}}}", bare=D.count(file_right[1])):
                raise ValueError(f"{RELEASE_FILE}: the release's file and IDTrack are not counted on the same rows")
            two(yc, src.words(f"{{valk:{key}}} and {D.count(file_right[0])}†", bare=""),
                src.words(f"of {{valn:{key}}} rows", bare=""))
        else:
            two(yc, src.words(f"({{vallow:{key}}} to {{valhigh:{key}}})", bare=""), "IDTrack’s 95% interval")
        vkey = f"scorecard.verdict.{key}"
        if vkey in values:
            ax.text(vx, yc, values[vkey].plain, fontsize=style.SIZE["tick"], ha="left", va="center_baseline",
                    color=style.INK, fontweight="bold")
        else:
            verdict = "no verdict"
            if r["verdict"] == "few":
                verdict += f":\n{_word(int(float(r['units'])))} deposits"
            ax.text(vx, yc, verdict, fontsize=style.SIZE["note"], ha="left", va="center", color=style.SECONDARY,
                    linespacing=1.15)
        if thin_rows[key]:
            yy -= apart * unit
            for label, mark, share_row, diff_row, diff_words in thin_rows[key]:
                yy -= thin * unit
                yt = yy + thin * unit / 2
                ax.text(kx + 0.1, yt, label, fontsize=style.SIZE["note"], ha="left", va="center_baseline",
                        color=style.SECONDARY)
                d = src.after(diff_row)
                share(yt, mark, True, src.words(f"{{aft:{share_row}}}").rstrip("%"), False, 2.9)
                _forest(ax, diff_x, yt, d.value / 100, d.low / 100, d.high / 100, mark, thin=True)
                ax.text(tx, yt, src.words(f"{diff_words}{{aft:{diff_row}}} ({{aftlow:{diff_row}}} to "
                                          f"{{afthigh:{diff_row}}})"),
                        fontsize=style.SIZE["note"], ha="right", va="center_baseline", color=style.SECONDARY)
            yy -= apart * unit
    # the axis of differences, and beside it the margin's name
    ax.plot([d0, d1], [axis_y, axis_y], color=style.SECONDARY, linewidth=style.LINE)
    for v in (-0.08, -0.04, 0.0, 0.04, 0.08):
        ax.plot([diff_x(v)] * 2, [axis_y, axis_y - 0.025], color=style.SECONDARY, linewidth=style.LINE)
        ax.text(diff_x(v), axis_y - 0.035, f"{round(v * 100):+d}".replace("+0", "0").replace("-", "−"),
                fontsize=style.SIZE["note"], ha="center", va="top", color=style.SECONDARY)
    ky = axis_y - 0.07
    D.tinted(ax, d1 + 0.12, ky - 0.03, 0.14, 0.06, "grey", "the margin, in words beside it", z=0)
    ax.text(d1 + 0.3, ky, f"the margin, ±{margin_words} points", fontsize=style.SIZE["note"], ha="left",
            va="center_baseline", color=style.SECONDARY)
    if any(mark == "other" for t in thin_rows.values() for _, mark, _, _, _ in t):  # the thin rows' triangle
        t = ax.text(d0 - 0.12, ky, "a source, then IDTrack", fontsize=style.SIZE["note"], ha="right",
                    va="center_baseline", color=style.SECONDARY)
        D.mark(ax, d0 - 0.12 - D.text_width(t) - 0.06, ky, "other", True, 2.9, z=5, color=style.SECONDARY)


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


# ---- a: the two halves -----------------------------------------------------------------------------------------------


REACH = 8.0
"""The differences of panel a are drawn within plus and minus this many points; an interval that reaches further is
cut at the frame."""


def halves(fig, src: Sources, top: float, bottom: float, right: float) -> None:
    """Panel a: every accuracy of IDTrack that the paper states and that both halves can estimate, as one point,
    the open half against the held-out half, with the line of equal halves; in ink the accuracies whose difference
    excludes zero; words in the plot's free corner say what a point is, since a difference of two routes can lie
    under zero. Under it the held-out half less the open half of each, with its interval, ordered, an interval cut
    at the frame marked by an arrowhead past it, and over that strip, after the ink mark itself, the count of the
    differences that exclude zero beside the count expected by chance. Before the table of the halves exists, the
    frame."""
    rows = halves_records(src.repository)
    y = D.heading(fig, "a", "the held-out half agrees\nwith the open half", LEFT, top)
    ax_left, size = LEFT + 0.47, right - LEFT - 0.52
    if not rows:
        framed(fig, ax_left, y - 0.08 - size, size, size, "the table of the halves", "open half", "held-out half")
        return
    plot = halves_scatter(fig, rows, ax_left, y - 0.08 - size, size, (-0.06, 1.0), (0.0, 0.5, 1.0),
                          ("0", "50%", "100%"), mark=2.6)
    plot.text(0.04, 0.99, "a point: an accuracy, %,\nor a difference of\nroutes, points", transform=plot.transAxes,
              ha="left", va="top", fontsize=style.SIZE["small"], color=style.SECONDARY, linespacing=1.12)
    line = y - 0.08 - size - 0.38
    key = blank(fig, LEFT + 0.16, line - style.LEAD["note"], 0.1, style.LEAD["note"], xlim=(0, 1), ylim=(0, 1))
    key.plot([0.3], [0.52], marker="o", markersize=2.6, linestyle="none", markeredgewidth=0.0, color=style.INK)
    strip_top = D.note(fig, src.words(
        "{halves.differ} of {halves.compared} differences exclude\nzero; {halves.expected} expected by chance",
        bare="the differences that exclude zero"), LEFT + 0.16 + 0.085, line, color=style.INK) - 0.04
    strip = place(fig, ax_left, bottom + 0.05, size, strip_top - bottom - 0.07)
    halves_differences(strip, rows, REACH, weights=(0.55, 0.3), marks=(1.7, 0.9), ticks=(-REACH, 0, REACH),
                       pad=4.0, cut=1.5)
    strip.set_ylabel("held-out minus\nopen, points", labelpad=2, linespacing=1.1)


# ---- the sheet ------------------------------------------------------------------------------------------------------


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner), in the order of their
    letters: a and b side by side, c, the centre, across the sheet under them."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    fig.canvas.draw()  # a renderer, for the widths of words
    top = HEIGHT - 0.06
    band = top - 2.81                         # the top of the scorecard
    halves(fig, src, top=top, bottom=band + 0.1, right=1.72)
    tasks(fig, src, top=top, bottom=band + 0.08, left=1.88)
    scorecard(fig, src, top=band, bottom=EDGE)
    return fig
