"""Part 5.17 of the table of analyses made after the opening: the comparison with 15 tools and services (family G,
docs/families/g.md) summed up as the paper's text states it.

Family G gives other tools and services IDTrack's inputs in five organisms and scores every line against Ensembl's
tables of the identifier's own release; it has no held-out half, so its rows read every line (`both`). A comparison
is one scored row of G's published table (`supplementary.TOOLS`) in the form `best` (the reading of the input each
tool is asked in): a tool, a task and an organism, with at least one kept line and a rate. Its tool agrees less often
than IDTrack when the tool's rate is below that of IDTrack's answer on the same kept lines, as often when they are
equal, more often when it is above; the rate is the exact test's (`rate_all`), the lenient test's (`rate_best`, beside
`idtrack_rate_best`) or, for IDTrack, that of its listing of every gene (`idtrack_rate_all`) instead of its answer. A
rate sets aside the lines on which the standard cannot decide the answer; `agreement` computes the exact test's rate of
either side from its counts, those lines set aside or counted as not right (`undecided_not_right`).

- 17.1: the answers judged, and the comparisons by the tool's standing beside IDTrack's answer by the exact test, by
  the lenient test and beside IDTrack's listing, with the largest margin by which a tool is ahead of the listing; on
  old Ensembl gene IDs (task a), the comparisons in which the tool agrees more often by the exact test when each
  side's undecided lines count as not right;
- 17.2: on names and other databases' identifiers (tasks c, d and e, `NAMES_IDS`), the comparisons in which the tool
  agrees less often, by both tests, beside the listing and with each side's undecided lines counted as not right, and
  per task the median of the tools' rates and of IDTrack's answer's on the same lines, the median of their paired
  differences and the smallest of them;
- 17.3: the reading of the disagreements (`supplementary.READING`, one row per tool and task with lines read where
  the tool is wrong, Ensembl REST's lookup by symbol a row apart from its other calls), per task of `NAMES_IDS`: the
  rows whose largest group of what the tool did is a question it does not claim to answer, and those whose largest is
  truly wrong, with each group's median share.
"""

from __future__ import annotations

import csv
import io
import statistics

from idtrack_reproducibility.paper.after.base import Row
from idtrack_reproducibility.paper.after.common import REPOSITORY, count, points, row

PART = "5.17"
EXPERIMENT = "g"
HALF = "both"
NAMES_IDS = ("c", "d", "e")
"""The tasks of names and other databases' identifiers: c a symbol or name, d a previous symbol, an alias or a
synonym, e an identifier of another database (`supplementary.TASK_WORDS`)."""
NOT_CLAIMED, TRULY_WRONG = "not a question the tool claims", "truly wrong"
"""The two groups of the reading that part 17.3 counts (`supplementary.READING_GROUPS`)."""
WORDS = {"c": "symbols and names", "d": "previous symbols, aliases and synonyms",
         "e": "identifiers of other databases"}


def comparisons(tool_task: str) -> list[dict]:
    """The scored rows of G's published table in the form `best`: one per tool, task and organism with a kept line
    and a rate."""
    return [r for r in csv.DictReader(io.StringIO(tool_task), delimiter="\t")
            if r["form"] == "best" and r["kept"] and int(r["kept"]) and r["rate_all"]]


def agreement(r: dict, side: str, undecided_not_right: bool = False) -> float | None:
    """The agreement by the exact test of one side of a comparison `r`, from its counts: the tool's (`side` `"tool"`:
    `<outcome>_all`) or that of IDTrack's answer on the same kept lines (`"idtrack"`: `idtrack_<outcome>_answer`).
    Right over right, wrong and error, the lines on which the standard cannot decide the answer (undetermined) set
    aside, or, with `undecided_not_right`, counted as not right; rounded to four decimals as G's table stores a rate,
    so that without `undecided_not_right` it is the table's own `rate_all` or `idtrack_rate_answer`. None without a
    line to count."""
    column = {"tool": "{}_all", "idtrack": "idtrack_{}_answer"}[side]
    lines = {x: int(r[column.format(x)]) for x in ("right", "wrong", "undetermined", "error")}
    den = lines["right"] + lines["wrong"] + lines["error"] + (lines["undetermined"] if undecided_not_right else 0)
    return round(lines["right"] / den, 4) if den else None


def _undecided_not_right(r: dict) -> tuple[float | None, float | None]:
    """(the tool's, IDTrack's answer's) agreement by the exact test on a comparison `r`, each side's undetermined lines
    counted as not right (`agreement`)."""
    return agreement(r, "tool", True), agreement(r, "idtrack", True)


def _standing(rows_: list[dict], tool, idtrack=None) -> tuple[int, int, int]:
    """(behind, level, ahead): the comparisons whose tool's rate is below, equal to or above IDTrack's: the rates of
    the columns `tool` and `idtrack`, or the pair a function `tool` of the row gives (`idtrack` None)."""
    pairs = [tool(r) if callable(tool) else (float(r[tool]), float(r[idtrack])) for r in rows_]
    return (sum(a < b for a, b in pairs), sum(a == b for a, b in pairs), sum(a > b for a, b in pairs))


def summarize(tool_task: str, reading: str, source: str, reading_source: str,
              groups: tuple[str, ...]) -> list[Row]:
    """The part's rows from the text of G's published table, of its reading of the disagreements and the reading's
    groups in their order (`supplementary.READING_GROUPS`; a tool whose two largest groups are equal counts under the
    first)."""
    rows_ = comparisons(tool_task)
    n = len(rows_)
    scope = (f"of the {n} comparisons of family G (a tool, a task and an organism, in the form best, with a kept line "
             "and a rate; every line, G having no held-out half)")
    out = []
    judged = sum(int(r[c] or 0) for r in rows_ for c in ("right_all", "wrong_all", "error_all"))
    out.append(row(PART, "17.1", "after.g.answers_judged", EXPERIMENT, HALF, "count", judged,
                   f"the tools' answers judged by the exact test (right, wrong or failed), summed {scope}", source))
    behind, level, ahead = _standing(rows_, "rate_all", "idtrack_rate_answer")
    for name, k, words in (("behind", behind, "less often than"), ("level", level, "as often as"),
                           ("ahead", ahead, "more often than")):
        out.append(count(PART, "17.1", f"after.g.comparisons.{name}", EXPERIMENT, HALF, k, n,
                         f"{scope[3:]}: those whose tool agrees with Ensembl's tables by "
                         f"the exact test {words} IDTrack's answer on the same kept lines", source))
    level_rows = [r for r in rows_ if float(r["rate_all"]) == float(r["idtrack_rate_answer"])]
    out.append(count(PART, "17.1", "after.g.comparisons.level_current", EXPERIMENT, HALF,
                     sum(r["task"] == "b" for r in level_rows), len(level_rows),
                     "the comparisons whose tool agrees by the exact test as often as IDTrack's answer: those of task "
                     "b (an Ensembl gene ID of release 115)", source))
    behind_l, _, ahead_l = _standing(rows_, "rate_best", "idtrack_rate_best")
    for name, k, words in (("behind_lenient", behind_l, "less often than"),
                           ("ahead_lenient", ahead_l, "more often than")):
        out.append(count(PART, "17.1", f"after.g.comparisons.{name}", EXPERIMENT, HALF, k, n,
                         f"{scope[3:]}: those whose tool agrees by the lenient test {words} IDTrack's answer by the "
                         "lenient test on the same kept lines", source))
    _, _, ahead_list = _standing(rows_, "rate_all", "idtrack_rate_all")
    out.append(count(PART, "17.1", "after.g.comparisons.ahead_listing", EXPERIMENT, HALF, ahead_list, n,
                     f"{scope[3:]}: those whose tool agrees by the exact test more often than IDTrack's listing of "
                     "every gene, in place of its answer, on the same kept lines", source))
    margins = [float(r["rate_all"]) - float(r["idtrack_rate_all"]) for r in rows_]
    out.append(row(PART, "17.1", "after.g.comparisons.ahead_listing_points", EXPERIMENT, HALF, "points",
                   points(max(margins + [0.0])),
                   f"the largest margin, {scope}, by which a tool's agreement by the exact test is above that of "
                   "IDTrack's listing on the same kept lines, in percentage points (0 where none is above)", source))
    undecided = ("each side's lines that the standard cannot decide counted as not right, as Extended Data Fig. 8 "
                 "counts them")
    old_ids = [r for r in rows_ if r["task"] == "a"]
    out.append(count(PART, "17.1", "after.g.task_a.undecided_not_right.tool_ahead", EXPERIMENT, HALF,
                     _standing(old_ids, _undecided_not_right)[2], len(old_ids),
                     f"the {len(old_ids)} comparisons of task a (an Ensembl gene ID of an earlier release, to its gene "
                     "of release 115): those whose tool agrees with Ensembl's tables by the exact test more often "
                     f"than IDTrack's answer on the same kept lines, {undecided}", source))
    named = [r for r in rows_ if r["task"] in NAMES_IDS]
    for name, tool, idtrack, words in (
            ("behind", "rate_all", "idtrack_rate_answer", "by the exact test less often than IDTrack's answer"),
            ("behind_lenient", "rate_best", "idtrack_rate_best",
             "by the lenient test less often than IDTrack's answer by the lenient test"),
            ("behind_listing", "rate_all", "idtrack_rate_all",
             "by the exact test less often than IDTrack's listing of every gene")):
        out.append(count(PART, "17.2", f"after.g.names_ids.{name}", EXPERIMENT, HALF,
                         _standing(named, tool, idtrack)[0], len(named),
                         f"the {len(named)} comparisons of tasks c, d and e (symbols and names; previous symbols, "
                         f"aliases and synonyms; identifiers of other databases): those whose tool agrees {words} "
                         "on the same kept lines", source))
    out.append(count(PART, "17.2", "after.g.names_ids.undecided_not_right.behind", EXPERIMENT, HALF,
                     _standing(named, _undecided_not_right)[0], len(named),
                     f"the {len(named)} comparisons of tasks c, d and e (symbols and names; previous symbols, aliases "
                     "and synonyms; identifiers of other databases): those whose tool agrees by the exact test less "
                     f"often than IDTrack's answer on the same kept lines, {undecided}", source))
    for task in NAMES_IDS:
        mine = [r for r in rows_ if r["task"] == task]
        tools = [float(r["rate_all"]) for r in mine]
        ours = [float(r["idtrack_rate_answer"]) for r in mine]
        diffs = [b - a for a, b in zip(tools, ours)]
        over = f"over the {len(mine)} comparisons of task {task} ({WORDS[task]}) in the five organisms"
        out.append(row(PART, "17.2", f"after.g.task_{task}.tool_median", EXPERIMENT, HALF, "share",
                       statistics.median(tools), f"the median, {over}, of the tool's agreement by the exact test",
                       source))
        out.append(row(PART, "17.2", f"after.g.task_{task}.idtrack_median", EXPERIMENT, HALF, "share",
                       statistics.median(ours), f"the median, {over}, of the agreement of IDTrack's answer by the "
                       "exact test on the tool's kept lines", source))
        out.append(row(PART, "17.2", f"after.g.task_{task}.points_median", EXPERIMENT, HALF, "points",
                       points(statistics.median(diffs)), f"the median, {over}, of the agreement of IDTrack's answer "
                       "less the tool's, on the tool's kept lines, in percentage points", source))
        out.append(row(PART, "17.2", f"after.g.task_{task}.points_least", EXPERIMENT, HALF, "points",
                       points(min(diffs)), f"the smallest, {over}, of the agreement of IDTrack's answer less the "
                       "tool's, on the tool's kept lines, in percentage points", source))
    read = [r for r in csv.DictReader(io.StringIO(reading), delimiter="\t") if int(r["tool_wrong_sampled"])]
    for task in NAMES_IDS:
        mine = [r for r in read if r["task"] == task]
        largest = [max(groups, key=lambda g, r=r: float(r[g])) for r in mine]
        tools_read = (f"the {len(mine)} rows of the reading (each tool; Ensembl REST's lookup by symbol apart from its "
                      "other calls) with lines read where the tool's answer differs from IDTrack's and disagrees "
                      f"with the standard, in task {task} ({WORDS[task]}), every organism together")
        for slug, group in (("not_claimed", NOT_CLAIMED), ("truly_wrong", TRULY_WRONG)):
            out.append(count(PART, "17.3", f"after.g.reading_{task}.{slug}_largest", EXPERIMENT, HALF,
                             sum(g == group for g in largest), len(mine),
                             f"of {tools_read}, those whose largest group of what the tool did on those lines is "
                             f"'{group}'", reading_source))
            out.append(row(PART, "17.3", f"after.g.reading_{task}.{slug}_median", EXPERIMENT, HALF, "share",
                           statistics.median(float(r[group]) for r in mine),
                           f"the median, over {tools_read}, of the weighted share of those lines in the group "
                           f"'{group}'", reading_source))
    return out


def rows() -> list[Row]:
    from idtrack_reproducibility.paper.supplementary import READING, READING_GROUPS, TOOLS

    return summarize((REPOSITORY / TOOLS).read_text(encoding="utf-8"),
                     (REPOSITORY / READING).read_text(encoding="utf-8"), TOOLS, READING, READING_GROUPS)
