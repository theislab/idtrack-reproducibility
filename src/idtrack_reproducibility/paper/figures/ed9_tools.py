"""Extended Data Figure 9 of the paper: IDTrack beside 15 tools and services on the same lines (family G,
docs/families/g.md). Every tool is given IDTrack's inputs and judged, like IDTrack, by its agreement with Ensembl's
tables of each identifier's own release, from which IDTrack's graph is built.

- a, the design, drawn (`design`): a page of the five tasks (`TASKS`, in the few words of `SHORT`; the legend gives
  `supplementary.TASK_WORDS`) in the organisms of `supplementary.ORGANISMS`; IDTrack, which reads its graph of every
  release, and the tools, each at the target release where it keeps an instance of it, else at the release it serves (`draw.when`);
  every response stored and scored offline; the standard, Ensembl's tables of the line's release R carried along
  Ensembl's record to the target release (`families.g.sets.TARGET`). Under it the rule of an equal standard and the
  extent: the tools over the network and those run here (by the table's column `tier`, counted by `tools`), the
  lines each kind was sent (`sets.N_WEB`, `sets.N_LOCAL`), the answers judged and the comparisons (rows
  `after.g.answers_judged` and the n of `after.g.comparisons.behind`);
- b, every comparison (`pairs`): a tool in one task and organism, scored in the form best (`comparisons`), as a pair
  joined by a line, the tool's agreement by the exact test (`rate_all`) on the left and that of IDTrack's answer on
  the same kept lines (`idtrack_rate_answer`) on the right, one small multiple per task on one axis, each with its
  count of comparisons; the title counts them by the tool's standing (rows `after.g.comparisons.behind`, `.level`,
  `.ahead`);
- c, the size of the difference (`differences`): IDTrack's answer less the tool, in points, one dot per comparison
  on a strip per task, each organism on a line of its own (`supplementary.ORGANISMS`, top to bottom), the median of
  the task's comparisons a bar; beside the tasks of names and other databases' identifiers (`NAMES_IDS`) the medians
  of the tools' agreement and of IDTrack's on the same lines (rows `after.g.task_<t>.tool_median`,
  `.idtrack_median`); the title the least and the largest of the tasks' medians of the difference
  (`.points_median`), its words checked against `after.g.names_ids.behind` (every comparison of those tasks);
- d, what each tool serves (`asked`): per subject, a box for each organism, filled where the table holds a row
  of it (`served`), then per task a bar of the share of the task's lines in those organisms that it serves
  (`shares_asked`); IDTrack's row whole;
- e, why the tools disagree (`reasons`): per subject and task of `NAMES_IDS`, a bar of the sampled lines where the
  tool's answer differs from IDTrack's and disagrees with Ensembl's tables (the reading of `families.g.reading`),
  every organism together, split by what the tool did (the weighted shares of the four groups of
  `supplementary.READING_GROUPS`, filled by `GROUPS`, worded by `WORDS`), and right of it IDTrack's mark on a short
  rule at the share of the sampled lines where IDTrack's answer differs from the tool's and disagrees that a limitation in
  the package's documentation states (`idtrack_known_limitation`; none where no such line was read); its title is
  checked against the rows `after.g.reading_<t>.not_claimed_median` and `.truly_wrong_median`. The key of its fills
  and of the mark runs across the sheet's foot.

The rows of d and e are the subjects of the table (`families.g.report.SUBJECT_NAMES`, printed as
`supplementary._tool` prints them), IDTrack first, the tools queried over the network next and those run here last,
each kind in the order of the names; a subject whose printed name is another's followed by more words (Ensembl
REST's lookup by symbol) is an endpoint of that tool, counted with it and set under it by the rest of its name.

Sources, all in this repository: family G's published tables `results/g/v0.2.0/all/tool_task.tsv`
(`supplementary.TOOLS`, Supplementary Table 4a) and `reading_summary.tsv` (`supplementary.READING`, Supplementary
Table 4b); the rows `after.g.*` of `results/paper/after_opening.tsv` (part 5.17); the design's constants of
`families.g.sets`. Every number the sheet prints is such a row, a constant of the design or a count of the tables'
rows by the rules above; the rest is drawn.
"""
from __future__ import annotations

import csv
import statistics
from collections import defaultdict
from pathlib import Path

from matplotlib.patches import Rectangle

from idtrack_reproducibility.paper.figures import blank, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "asked", "comparisons", "design", "differences", "draw", "name", "pairs",
           "reasons", "served", "shares_asked", "subjects", "tools"]

HEIGHT = 6.36
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 5
"""The lettered panels, a to e."""
HEADLINE = ("IDTrack beside the tools and services of family G on the same lines: the design, every comparison's "
            "agreement with Ensembl's tables beside IDTrack's answer, the size of the differences, what each tool "
            "serves and why the tools disagree.")

W = style.WIDTH
EDGE = 0.045
"""The sheet's margin on every side: nothing nearer the trim."""
RIGHT = W - 0.05
INDENT = 0.16
"""Where a panel's title stands right of its letter (`draw.heading`)."""
GAP = 0.13
"""The space between two bands of panels (in)."""
PITCH = 0.102
"""The pitch of the rows of d and e (in)."""
BOX = (0.036, 0.044)
"""The side of an organism's box in d and the step from one to the next (in)."""
CELL = (0.175, 0.14)
"""The width of a task's cell in d and of its bar (in)."""

TASKS = ("a", "b", "c", "d", "e")
"""The tasks of the comparison, in their order (`supplementary.TASK_WORDS`)."""
NAMES_IDS = ("c", "d", "e")
"""The tasks of names and other databases' identifiers, which part 5.17 sums up (`part17_comparison.NAMES_IDS`)."""
SHORT = {"a": "earlier gene IDs", "b": "current gene IDs", "c": "symbols and names",
         "d": "previous symbols, aliases", "e": "other databases’ IDs"}
"""A task in the few words the sheet has room for; the legend gives `supplementary.TASK_WORDS`."""
TIERS = (("web", "over the network"), ("local", "run locally"))
"""The two kinds of subject by the table's column `tier`, in the order their rows stand, with their words."""
GROUPS = {"truly wrong": {"facecolor": style.SECONDARY, "edgecolor": "none", "linewidth": 0.0},
          "right under another reading": {"facecolor": style.MUTED, "edgecolor": "none", "linewidth": 0.0},
          "not a question the tool claims": {"facecolor": style.SPINES[0], "edgecolor": "none", "linewidth": 0.0},
          "the service failed": {"facecolor": style.PAPER, "edgecolor": style.SECONDARY, "linewidth": 0.5}}
"""The fill of each group of the reading (`supplementary.READING_GROUPS`), from the darkest, another gene or none
where Ensembl's tables of the tool's release name the standard's gene, to the open box of a response that failed:
greys, the colour of the tools."""
WORDS = {"truly wrong": "other or no gene"}
"""A group of the reading as the sheet words it, where not by its name in `supplementary.READING_GROUPS`: as
Supplementary Table 4 heads it."""
TOOL = "other"
"""The kind of a tool's mark (`style.MARKS`): the filled triangle of another route, named in the panel."""
SPELLED = ("no", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine")


# ---- the tables ------------------------------------------------------------------------------------------------------


def _table(repository: Path, path: str) -> list[dict[str, str]]:
    """The rows of the repository's published table `path` (tab-separated)."""
    with open(Path(repository) / path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def comparisons(repository: Path) -> list[dict[str, str]]:
    """The comparisons: the scored rows of family G's published table in the form best, one per tool, task and
    organism (`after.part17_comparison.comparisons`, the rows part 5.17 counts)."""
    from idtrack_reproducibility.paper.after.part17_comparison import comparisons as scored
    from idtrack_reproducibility.paper.supplementary import TOOLS

    return scored((Path(repository) / TOOLS).read_text(encoding="utf-8"))


def name(subject: str) -> str:
    """A subject's printed name, as `supplementary._tool` prints it, in the sheet's type."""
    from idtrack_reproducibility.families.g.report import SUBJECT_NAMES

    return SUBJECT_NAMES.get(subject, subject).replace("`", "").replace("\\*", "*").replace("'", "’")


def subjects(repository: Path) -> list[tuple[str, str]]:
    """(subject, tier) of every subject of the published table in the form best, the tools over the network first
    (`TIERS`), each kind in the order of the printed names, so that an endpoint follows its tool."""
    from idtrack_reproducibility.paper.supplementary import TOOLS

    tier = {r["subject"]: r["tier"] for r in _table(repository, TOOLS) if r["form"] == "best"}
    order = [t for t, _ in TIERS]
    unknown = sorted(set(tier.values()) - set(order))
    if unknown:
        raise ValueError(f"{TOOLS}: tiers the sheet does not word: {unknown}")
    return sorted(tier.items(), key=lambda st: (order.index(st[1]), name(st[0]).lower()))


def _tool_of(n: str, names: list[str]) -> str | None:
    """The tool whose endpoint the printed name `n` is (its name followed by more words), else None."""
    return next((o for o in names if o != n and n.startswith(o + " ")), None)


def tools(names: list[str]) -> list[str]:
    """The tools among subjects' printed names: a name that is another's followed by more words is an endpoint of
    that tool, counted with it."""
    return [n for n in names if not _tool_of(n, names)]


def shares_asked(repository: Path) -> dict[tuple[str, str], float]:
    """{(subject, task): the share of the task's lines the subject serves}, over the organisms it serves
    (the rows of the table in the form best): lines less those it cannot pose, over lines. The column `lines` holds
    no line its source family has withdrawn (`excluded`, counted apart), so the share is (lines - not_supported) /
    lines."""
    from idtrack_reproducibility.paper.supplementary import TOOLS

    counts: dict[tuple[str, str], list[int]] = defaultdict(lambda: [0, 0])
    for r in _table(repository, TOOLS):
        if r["form"] == "best":
            c = counts[(r["subject"], r["task"])]
            c[0] += int(r["lines"]) - int(r["not_supported"] or 0)
            c[1] += int(r["lines"])
    return {k: a / n for k, (a, n) in counts.items() if n}


def served(repository: Path) -> dict[str, set[str]]:
    """{subject: the organisms the table holds a row of, in the form best}."""
    from idtrack_reproducibility.paper.supplementary import TOOLS

    out: dict[str, set[str]] = defaultdict(set)
    for r in _table(repository, TOOLS):
        if r["form"] == "best":
            out[r["subject"]].add(r["organism"])
    return out


def _spelled(n: int) -> str:
    return SPELLED[n] if 0 <= n < len(SPELLED) else D.count(n)


# ---- private helpers: headings, text, arrows -------------------------------------------------------------------------


def _heading(fig, letter: str, title: str, left: float, right: float, top: float, note: str | None = None) -> float:
    """A panel's heading (`draw.heading`) with its title and note broken to the panel's width."""
    width = right - left - INDENT
    return D.heading(fig, letter, D.wrap(fig, title, width, "title", bold=True, vector=True), left, top,
                     D.wrap(fig, note, width, "note", vector=True) if note else None, indent=INDENT)


def _heading_height(fig, title: str, left: float, right: float, note: str | None = None) -> float:
    """The height of the heading `_heading` would draw."""
    width = right - left - INDENT
    h = style.LEAD["title"] * (D.wrap(fig, title, width, "title", bold=True, vector=True).count("\n") + 1)
    if note:
        h += 0.012 + style.LEAD["note"] * (D.wrap(fig, note, width, "note", vector=True).count("\n") + 1)
    return h


def _t(ax, x: float, y: float, text: str, size: str = "small", color: str = style.INK, ha: str = "left",
       va: str = "center", bold: bool = False, **kw):
    kw.setdefault("zorder", 6)
    return ax.text(x, y, text, fontsize=style.SIZE[size], color=color, ha=ha, va=va,
                   fontweight="bold" if bold else "normal", linespacing=1.2, **kw)


def _lines(text: str) -> int:
    return text.count("\n") + 1


def _arrow(ax, a: tuple[float, float], b: tuple[float, float], rad: float = 0.0) -> None:
    ax.annotate("", b, a, zorder=5, annotation_clip=False,
                arrowprops={"arrowstyle": "-|>", "color": style.SECONDARY, "lw": 0.6, "mutation_scale": 5,
                            "shrinkA": 0, "shrinkB": 0, "connectionstyle": f"arc3,rad={rad}"})


# ---- a: the design, drawn --------------------------------------------------------------------------------------------


def design(fig, ax, src: Sources, top: float) -> float:
    """The design as a drawing, left to right: the lines of the five tasks; IDTrack, reading its graph of every
    release, and the tools, each at the target release where it keeps one, else at the release it serves (`draw.when`); the store of the
    responses; the standard, Ensembl's tables of the line's release R carried along Ensembl's record to the target.
    Under it the rule of an equal standard and the extent. Returns the height of its foot."""
    from idtrack_reproducibility.families.g import sets
    from idtrack_reproducibility.paper.supplementary import ORGANISMS

    kinds = subjects(src.repository)
    every = tools([name(s) for s, _ in kinds])
    by_tier = {t: tools([name(s) for s, k in kinds if k == t]) for t, _ in TIERS}
    lead = style.LEAD["small"]
    y = _heading(fig, "a", f"the benchmark’s lines go to IDTrack and to {len(every)} tools and services, and every answer is "
                 "judged against Ensembl’s tables of the line’s own release", EDGE, RIGHT, top)
    # the lines: a page of the five tasks
    x0 = EDGE + INDENT
    words = max(D.measure(fig, SHORT[t], "small", vector=True) for t in TASKS)
    pw, ph = 0.16 + words + 0.1, 0.09 + lead * len(TASKS)
    ptop = y - 0.075
    yc = ptop - ph / 2
    D.page(ax, x0, ptop - ph, pw, ph, corner=0.07)
    for k, task in enumerate(TASKS):
        ly = ptop - 0.045 - lead * (k + 0.5)
        _t(ax, x0 + 0.065, ly, task, bold=True)
        _t(ax, x0 + 0.16, ly, SHORT[task])
    feet = [ptop - ph - 0.035 - lead]
    _t(ax, x0, ptop - ph - 0.035, f"in {_spelled(len(ORGANISMS))} organisms", color=style.SECONDARY, va="top")
    # the standard, set first at the right: the tables of the line's release R, carried along Ensembl's record
    standard = D.wrap(fig, "the standard: Ensembl’s tables of the line’s release R", 1.02,
                      "small", vector=True)
    tx = RIGHT - 1.02
    vw, vh = 0.085, 0.3
    far = tx + 0.6
    D.volume(ax, tx, yc - vh / 2, vw, vh, label="R")
    D.volume(ax, far, yc - vh / 2, vw, vh, label=str(sets.TARGET), fill=style.INK, text=style.PAPER, bold=True)
    ax.plot([tx + vw, far], [yc + 0.04] * 2, color=style.HISTORY, linewidth=style.RIBBON["lane"],
            solid_capstyle="butt", zorder=2)
    _t(ax, (tx + vw + far) / 2, yc + vh / 2 + 0.03, "Ensembl’s record", color=style.SECONDARY, ha="center",
       va="bottom")
    _t(ax, tx, yc - 0.21, standard, va="top")
    feet.append(yc - 0.21 - lead * _lines(standard))
    # the store of the responses, left of it
    stored = D.wrap(fig, "every response stored, then scored offline", 0.8, "small", vector=True)
    sx = tx - 0.1 - 0.8
    bx = sx + 0.1
    for k in range(3):
        D.page(ax, bx + 0.035 * k, yc - 0.1 - 0.035 * k, 0.2, 0.26, corner=0.05, z=3 + k)
    _arrow(ax, (bx + 0.32, yc), (tx - 0.05, yc))
    _t(ax, sx, yc - 0.21, stored, color=style.SECONDARY, va="top")
    feet.append(yc - 0.21 - lead * _lines(stored))
    # the two routes, between the lines and the store
    rx = x0 + pw + 0.33
    yu, yl = yc + 0.17, yc - 0.12
    _arrow(ax, (x0 + pw + 0.04, yc + 0.03), (rx - 0.08, yu), rad=-0.3)
    _arrow(ax, (x0 + pw + 0.04, yc - 0.03), (rx - 0.08, yl), rad=0.3)
    half = 15.0 / 72 / 2  # half a shelf of `draw.when`
    D.mark(ax, rx, yu, "idtrack", True, 3.8)
    _t(ax, rx + 0.07, yu, "IDTrack", "label", bold=True)
    wx = rx + 0.07 + D.measure(fig, "IDTrack", "label", bold=True, vector=True) + 0.06 + half
    D.when(ax, "every", wx, yu)
    ends = [wx + half]
    _t(ax, rx + 0.07, yu - 0.075, "its graph of every release", color=style.SECONDARY, va="top")
    D.mark(ax, rx, yl, TOOL, True, 3.8)
    _t(ax, rx + 0.07, yl, "the tools", "label", bold=True)
    wx = rx + 0.07 + D.measure(fig, "the tools", "label", bold=True, vector=True) + 0.06 + half
    D.when(ax, "today", wx, yl)
    D.when(ax, "dated", wx + 2 * half + 0.06, yl)
    ends.append(wx + 3 * half + 0.06)
    reads = D.wrap(fig, "each at the target release where it keeps one", sx - 0.06 - rx - 0.07, "small",
                   vector=True)
    _t(ax, rx + 0.07, yl - 0.075, reads, color=style.SECONDARY, va="top")
    feet.append(yl - 0.075 - lead * _lines(reads))
    _arrow(ax, (ends[0] + 0.05, yu), (bx - 0.05, yc + 0.07), rad=-0.15)
    _arrow(ax, (ends[1] + 0.05, yl), (bx - 0.05, yc - 0.05), rad=0.15)
    # the rule of an equal standard and the extent
    extent = src.words(
        "the standard is carried to the target release; a tool is judged only where the standard reads alike at "
        "its release. "
        f"{len(by_tier['web'])} tools over the network were sent {D.count(sets.N_WEB)} lines of each of an organism’s "
        "four sets, "
        f"{len(by_tier['local'])} run locally {D.count(sets.N_LOCAL)}: "
        "{aft:after.g.answers_judged} answers judged in {aftn:after.g.comparisons.behind} comparisons")
    extent = D.wrap(fig, extent, RIGHT - x0, "small", vector=True)
    fy = min(feet) - 0.07
    _t(ax, x0, fy, extent, va="top")
    return fy - lead * _lines(extent)


# ---- b: every comparison as a pair -----------------------------------------------------------------------------------


def _title_b(src: Sources) -> str:
    more = "" if not int(src.after("after.g.comparisons.ahead").k or 0) else \
        ", more often in {aftk:after.g.comparisons.ahead}"
    return src.words("the tool agrees less often than IDTrack’s answer in {aftk:after.g.comparisons.behind} of "
                     "{aftn:after.g.comparisons.behind} comparisons, as often in {aftk:after.g.comparisons.level}"
                     + more)


def pairs(fig, ax, src: Sources, rows: list[dict[str, str]], left: float, right: float, top: float, body: float,
          bottom: float) -> None:
    """One small multiple per task on one axis of agreement: each comparison a line from the tool's agreement by the
    exact test (left, the tool's mark) to that of IDTrack's answer on the same kept lines (right, IDTrack's circle);
    under each its count of comparisons, and the key of the marks under them all."""
    _heading(fig, "b", _title_b(src), left, right, top)
    lead = style.LEAD["small"]
    axis_w, gap = 0.36, 0.07
    each = (right - left - axis_w - gap * (len(TASKS) - 1)) / len(TASKS)
    y1 = body - 0.15
    y0 = bottom + 0.04 + lead * 2 + 0.06

    def at(v: float) -> float:
        return y0 + v * (y1 - y0)

    by_task = defaultdict(list)
    for r in rows:
        by_task[r["task"]].append(r)
    for k, task in enumerate(TASKS):
        x0 = left + axis_w + k * (each + gap)
        xa, xb = x0 + 0.07, x0 + each - 0.07
        for v in (0.0, 0.5, 1.0):
            ax.plot([x0, x0 + each], [at(v)] * 2, color=style.HAIRLINE, linewidth=style.LINE, zorder=1)
        mine = sorted(by_task.get(task, []), key=lambda r: float(r["rate_all"]))
        for r in mine:
            ax.plot([xa, xb], [at(float(r["rate_all"])), at(float(r["idtrack_rate_answer"]))], color=style.MUTED,
                    linewidth=0.35, zorder=2, solid_capstyle="round")
        for r in mine:
            D.mark(ax, xa, at(float(r["rate_all"])), TOOL, True, 2.7, z=4)
        for r in mine:
            D.mark(ax, xb, at(float(r["idtrack_rate_answer"])), "idtrack", True, 2.7, z=5)
        _t(ax, x0 + each / 2, y1 + 0.06, task, "label", ha="center", va="bottom", bold=True)
        _t(ax, x0 + each / 2, y0 - 0.04, f"n = {D.count(len(mine))}", color=style.SECONDARY, ha="center",
           va="top")
    for v, words in ((0.0, "0"), (0.5, "50"), (1.0, "100%")):
        _t(ax, left + axis_w - 0.03, at(v), words, "tick", style.SECONDARY, ha="right")
    D.axis_title(ax, left, (y0 + y1) / 2, "agreement, exact test", rotation=90, ha="left", va="center")
    ky = bottom + 0.04 + lead / 2
    x = left + axis_w
    for kind, words in ((TOOL, "the tool"), ("idtrack", "IDTrack’s answer on the same lines")):
        D.mark(ax, x + 0.03, ky, kind, True, 3.4)
        t = _t(ax, x + 0.09, ky, words, color=style.SECONDARY)
        x += 0.09 + D.text_width(t) + 0.14


# ---- c: the size of the difference -----------------------------------------------------------------------------------


def _title_c(src: Sources) -> str:
    medians = sorted(NAMES_IDS, key=lambda t: src.after(f"after.g.task_{t}.points_median").value)
    every = src.after("after.g.names_ids.behind")
    if every.k != every.n:
        raise ValueError("the title of c no longer holds: a tool agrees as often as IDTrack's answer, or more often, "
                         "in a comparison of names or other databases' identifiers")
    return src.words("on names and other databases’ IDs, IDTrack’s answer is ahead in all "
                     "{aftn:after.g.names_ids.behind}, by median differences of "
                     f"{{aft:after.g.task_{medians[0]}.points_median}} to "
                     f"{{aft:after.g.task_{medians[-1]}.points_median}} points")


def differences(fig, ax, src: Sources, rows: list[dict[str, str]], left: float, right: float, top: float,
                body: float, bottom: float) -> None:
    """IDTrack's answer less the tool, in points, one dot per comparison on a strip per task, each organism on a line
    of its own (`supplementary.ORGANISMS`, top to bottom), the median a bar; beside the tasks of names and other
    databases' identifiers the medians of part 5.17: the tools' agreement and IDTrack's on the same lines."""
    from idtrack_reproducibility.paper.supplementary import ORGANISMS

    _heading(fig, "c", _title_c(src), left, right, top)
    lead = style.LEAD["small"]
    ours_x = right
    tools_x = ours_x - D.measure(fig, "IDTrack", "small", vector=True) - 0.1
    s0 = left + 0.13
    s1 = tools_x - D.measure(fig, "100.0%", "small", vector=True) - 0.12
    head_y = body - 0.02
    _t(ax, tools_x, head_y - lead, "tools", color=style.SECONDARY, ha="right", va="top")
    _t(ax, ours_x, head_y - lead, "IDTrack", color=style.SECONDARY, ha="right", va="top")
    _t(ax, (tools_x - D.measure(fig, "100.0%", "small", vector=True) + ours_x) / 2, head_y, "medians",
       color=style.SECONDARY, ha="center", va="top")
    ky = head_y - lead * 1.5
    ax.plot([s0 + 0.03], [ky], marker="o", markersize=2.0, markeredgewidth=0.0, color=style.MUTED,
            linestyle="none", zorder=3)
    t = _t(ax, s0 + 0.08, ky, "a comparison", color=style.SECONDARY)
    x = s0 + 0.08 + D.text_width(t) + 0.14
    ax.plot([x, x], [ky - 0.04, ky + 0.04], color=style.INK, linewidth=1.1, solid_capstyle="butt", zorder=4)
    _t(ax, x + 0.05, ky, "the median", color=style.SECONDARY)
    y1 = head_y - 2 * lead - 0.02
    y0 = bottom + 0.04 + lead * 2 + 0.07
    pitch = (y1 - y0) / len(TASKS)
    diffs = {t: [100 * (float(r["idtrack_rate_answer"]) - float(r["rate_all"])) for r in rows if r["task"] == t]
             for t in TASKS}
    lo = 10.0 * (min([0.0] + [d for v in diffs.values() for d in v]) // 10)  # a tool ahead: the axis opens left
    hi = 100.0

    def at(p: float) -> float:
        return s0 + (p - lo) / (hi - lo) * (s1 - s0)

    organisms = [o for o, _ in ORGANISMS]
    step = min(0.032, pitch * 0.16)
    for k, task in enumerate(TASKS):
        yc = y1 - (k + 0.5) * pitch
        _t(ax, left, yc, task, "label", bold=True)
        ax.plot([at(lo), at(hi)], [yc, yc], color=style.HAIRLINE, linewidth=style.LINE, zorder=1)
        for r in (r for r in rows if r["task"] == task):
            d = 100 * (float(r["idtrack_rate_answer"]) - float(r["rate_all"]))
            line = organisms.index(r["organism"]) if r["organism"] in organisms else len(organisms) // 2
            ax.plot([at(d)], [yc + (len(organisms) // 2 - line) * step], marker="o", markersize=2.0,
                    markeredgewidth=0.0, color=style.MUTED, linestyle="none", zorder=3, clip_on=False)
        if diffs[task]:
            m = statistics.median(diffs[task])
            ax.plot([at(m)] * 2, [yc - pitch * 0.4, yc + pitch * 0.4], color=style.INK, linewidth=1.1, zorder=4,
                    solid_capstyle="butt")
        if task in NAMES_IDS:
            _t(ax, tools_x, yc, src.words("{aft:after.g.task_" + task + ".tool_median}"), ha="right")
            _t(ax, ours_x, yc, src.words("{aft:after.g.task_" + task + ".idtrack_median}"), ha="right", bold=True)
    base = y0 - 0.02
    ax.plot([at(lo), at(hi)], [base, base], color=style.SECONDARY, linewidth=style.LINE, zorder=2)
    for v in (v for v in range(-100, 101, 25) if lo <= v <= hi):
        ax.plot([at(v)] * 2, [base, base - 0.025], color=style.SECONDARY, linewidth=style.LINE, zorder=2)
        _t(ax, at(v), base - 0.035, str(v), "tick", style.SECONDARY, ha="center", va="top")
    D.axis_title(ax, (at(lo) + at(hi)) / 2, bottom + 0.04 + lead / 2, "IDTrack’s answer less the tool, points",
                 va="center")


# ---- d and e: each tool, what it serves and why it disagrees ----------------------------------------------------------


def asked(fig, ax, src: Sources, ys: dict[str, float], x0: float, head: float) -> float:
    """Per subject, five boxes for the organisms (`supplementary.ORGANISMS`), filled for those it serves, then per
    task a bar on a pale track of the share of the task's lines it serves (`shares_asked`); IDTrack's row
    whole, in ink. Returns its right edge."""
    from idtrack_reproducibility.paper.supplementary import ORGANISMS

    shares = shares_asked(src.repository)
    serves = served(src.repository)
    box, step = BOX
    _t(ax, x0 + step * (len(ORGANISMS) - 1) + box, head, "organisms", color=style.SECONDARY, ha="right",
       va="bottom")
    for subject, yc in ys.items():
        for k, (organism, _) in enumerate(ORGANISMS):
            mine = subject == "idtrack" or organism in serves.get(subject, ())
            ax.add_patch(Rectangle((x0 + k * step, yc - box / 2), box, box, linewidth=0.0, zorder=2,
                                   facecolor=(style.INK if subject == "idtrack" else style.MUTED) if mine
                                   else style.LANE))
    cell, bar = CELL
    cx0 = x0 + step * (len(ORGANISMS) - 1) + box + 0.08
    for k, task in enumerate(TASKS):
        cx = cx0 + k * cell
        _t(ax, cx + bar / 2, head, task, "label", ha="center", va="bottom", bold=True)
        for subject, yc in ys.items():
            share = 1.0 if subject == "idtrack" else shares.get((subject, task), 0.0)
            ax.add_patch(Rectangle((cx, yc - 0.024), bar, 0.048, facecolor=style.LANE, edgecolor="none", zorder=1))
            if share > 0:
                ax.add_patch(Rectangle((cx, yc - 0.024), bar * share, 0.048, edgecolor="none", zorder=2,
                                       facecolor=style.INK if subject == "idtrack" else style.MUTED))
    return cx0 + (len(TASKS) - 1) * cell + bar


def _title_e(src: Sources) -> str:
    """The title of e, its statement checked against the rows of part 5.17: where the tool disagrees, more than
    half of the median tool's lines are questions it does not claim on symbols and names and on other databases'
    identifiers (c, e), and another gene or none (the group truly wrong) on previous symbols and aliases (d)."""
    claimed = [src.after(f"after.g.reading_{t}.not_claimed_median").value for t in ("c", "e")]
    wrong = src.after("after.g.reading_d.truly_wrong_median").value
    if min(claimed) <= 0.5 or wrong <= 0.5:
        raise ValueError("the title of e no longer holds: the median shares of part 5.17 are "
                         f"{claimed} (not claimed, c and e) and {wrong} (truly wrong, d)")
    return ("where the tool disagrees, mostly on questions it does not claim; on aliases, mostly with another "
            "gene or none")


def _header(fig, task: str, cell: float) -> str:
    """The words over a column of e: the task's few words (`SHORT`), broken to the column's bar and rule, so that
    a word space at least parts them from the next column's letter."""
    return D.wrap(fig, SHORT[task], cell - 0.2, "small", vector=True)


def reasons(fig, ax, src: Sources, ys: dict[str, float], left: float, right: float, head: float) -> None:
    """Per subject and task of names and other databases' identifiers, a bar of the sampled lines where the tool's
    answer differs from IDTrack's and disagrees with Ensembl's tables, split by what the tool did (`GROUPS`, weighted
    shares); right of it IDTrack's mark on a short rule at the share of the sampled lines where IDTrack's answer
    differs from the tool's and disagrees that a limitation in the package's documentation states. The columns' headings
    hang from `head`."""
    from idtrack_reproducibility.paper.supplementary import READING, READING_GROUPS

    read = {(r["subject"], r["task"]): r for r in _table(src.repository, READING)}
    cell = (right - left) / len(NAMES_IDS)
    rule = 0.16
    bar = cell - rule - 0.14
    for k, task in enumerate(NAMES_IDS):
        cx = left + k * cell
        _t(ax, cx, head, task, "label", va="top", bold=True)
        _t(ax, cx + 0.085, head, _header(fig, task, cell), va="top")
        for subject, yc in ys.items():
            r = read.get((subject, task))
            if r is None:
                continue
            if int(r["tool_wrong_sampled"] or 0):
                at = cx
                for group in READING_GROUPS:
                    share = float(r[group] or 0)
                    if share > 0:
                        ax.add_patch(Rectangle((at, yc - 0.03), share * bar, 0.06, zorder=2, **GROUPS[group]))
                    at += share * bar
            if int(r["idtrack_wrong_sampled"] or 0) and r["idtrack_known_limitation"]:
                rx = cx + bar + 0.06
                ax.plot([rx, rx + rule], [yc, yc], color=style.HAIRLINE, linewidth=0.8, zorder=1,
                        solid_capstyle="butt")
                D.mark(ax, rx + float(r["idtrack_known_limitation"]) * rule, yc, "idtrack", True, 2.7)


def tools_band(fig, ax, src: Sources, top: float) -> float:
    """Panels d and e on the rows of the subjects (`subjects`): IDTrack's row first, then the tools over the network
    and those run here, each kind marked at the left; d's cells left, e's right, and the key of e's fills and marks
    at the foot. Returns the height of its foot."""
    from idtrack_reproducibility.paper.supplementary import READING_GROUPS

    kinds = subjects(src.repository)
    names = {s: name(s) for s, _ in kinds}
    every = list(names.values())
    printed = {s: n[len(_tool_of(n, every)) + 1:] if _tool_of(n, every) else n for s, n in names.items()}
    indent = {s: 0.07 if printed[s] != names[s] else 0.0 for s in names}
    lead = style.LEAD["small"]
    xn = EDGE + 0.17
    label_w = max(D.measure(fig, printed[s], "small", vector=True) + indent[s] for s in names)
    label_w = max(label_w, D.measure(fig, "IDTrack", "small", bold=True, vector=True))
    x_org = xn + label_w + 0.08
    d_right = x_org + BOX[1] * 4 + BOX[0] + 0.08 + CELL[0] * (len(TASKS) - 1) + CELL[1]
    e_left = d_right + 0.15
    title_d = "IDTrack is queried with every line, a tool with the lines it serves"
    note_d = "the organisms it serves; per task, the share of their lines that it serves"
    title_e = _title_e(src)
    h_d = _heading_height(fig, title_d, EDGE, d_right, note_d)
    h_e = _heading_height(fig, title_e, e_left, RIGHT)
    _heading(fig, "d", title_d, EDGE, d_right, top, note_d)
    _heading(fig, "e", title_e, e_left, RIGHT, top)
    cell = (RIGHT - e_left) / len(NAMES_IDS)
    lines_e = max(_lines(_header(fig, t, cell)) for t in NAMES_IDS)
    head = min(top - h_d - 0.05 - lead, top - h_e - 0.05 - lead * lines_e)  # the foot of the columns' headings
    ys: dict[str, float] = {"idtrack": head - 0.05 - PITCH / 2}
    _t(ax, xn, ys["idtrack"], "IDTrack", bold=True)
    yy = ys["idtrack"] - 0.03
    for tier, words in TIERS:
        first = None
        for subject, kind in kinds:
            if kind != tier:
                continue
            yy -= PITCH
            ys[subject] = yy
            first = first if first is not None else yy
            _t(ax, xn + indent[subject], yy, printed[subject])
        if first is None:
            continue
        x = EDGE + 0.06
        ax.plot([x + 0.05, x + 0.05], [yy - PITCH * 0.4, first + PITCH * 0.4], color=style.HAIRLINE,
                linewidth=0.6, zorder=1, solid_capstyle="butt")
        _t(ax, x, (yy + first) / 2, words, color=style.SECONDARY, ha="center", rotation=90)
        yy -= 0.03
    asked(fig, ax, src, ys, x_org, head)
    reasons(fig, ax, src, ys, e_left, RIGHT, head + lead * lines_e)
    # the key of e, across the sheet: its fills on one line, IDTrack's mark on the next
    ky = yy - 0.05 - lead / 2
    x = EDGE
    for group in READING_GROUPS:
        ax.add_patch(Rectangle((x, ky - 0.03), 0.1, 0.06, zorder=2, **GROUPS[group]))
        words = WORDS.get(group, group)
        _t(ax, x + 0.14, ky, words, color=style.SECONDARY)
        x += 0.14 + D.measure(fig, words, "small", vector=True) + 0.14
    if x - 0.14 > RIGHT:
        raise ValueError("the key of e does not fit the sheet's width")
    ky -= lead
    D.mark(ax, EDGE + 0.05, ky, "idtrack", True, 2.7)
    _t(ax, EDGE + 0.14, ky, "IDTrack, where it disagrees: the share that a limitation in its documentation "
       "states, 0 to 100% along the rule", color=style.SECONDARY)
    return ky - lead / 2


# ---- the sheet -------------------------------------------------------------------------------------------------------


@style.printed
def draw(repository: Path, data: Path | None = None):
    """The sheet: three bands of panels, placed by hand in inches from the sheet's foot, each under the one above
    it; b and c share their band, d and e their rows."""
    fig = style.figure(HEIGHT)
    fig.canvas.draw()  # a renderer, for the widths of words
    src = Sources(repository, data)
    ax = blank(fig, 0.0, 0.0, W, HEIGHT, xlim=(0, W), ylim=(0, HEIGHT))
    rows = comparisons(repository)
    top = HEIGHT - 0.055
    foot = design(fig, ax, src, top)
    split = 2.72
    top = foot - GAP
    body = top - max(_heading_height(fig, _title_b(src), EDGE, split - 0.1),
                     _heading_height(fig, _title_c(src), split + 0.06, RIGHT)) - 0.04
    bottom = body - 1.22
    pairs(fig, ax, src, rows, EDGE, split - 0.1, top, body, bottom)
    differences(fig, ax, src, rows, split + 0.06, RIGHT, top, body, bottom)
    foot = tools_band(fig, ax, src, bottom - GAP)
    if foot < style.MARGIN:
        raise ValueError(f"the last panel ends {style.MARGIN - foot:.3f} in under the sheet: set HEIGHT")
    return fig
