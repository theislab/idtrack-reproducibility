"""Figure 1: an identifier written at any release, in any database, is read to its gene; every gene list has a
date; public data rarely state it; a whole list tells it.

Six panels on one sheet, in the front's order; the three that are measured on releases stand on one shelf strip
(the ground of the paper's figures), so that a list dating itself, the deposits' lists and the lists that data are
joined to are read on the same releases:

- a, the overview: the shelf of releases, two pages written at two of them and joined by name, each list dating
  itself, the rows followed on their lanes to the release asked with an identifier of another database among them,
  and the open record of the first answer (`overview`, `illustration`; the stored cases of `paper.cases`);
- b, the instance: the two samples of the overview joined by name, by gene id and read at each list's release
  (`instance`);
- c, what deposits state (`stated`);
- d, a list dates itself: the identifiers of one list that are not found at each release, and what the dating has
  been checked against (`dates`);
- e, the deposits' lists on the shelf, by year of deposit (`census`);
- f, the lists that data are joined to, on the same shelf (`joined`).

Each panel is a function of its own that takes the figure, the place of its heading and of its plot, and the
sources, so that the composition (`draw`) can change without a panel's code. Sources: the survey's records and the
dated lists of the experiment `vocabularies` (docs/experiments), read by their published paths (`paper.sources`).
"""
from __future__ import annotations

import math
from pathlib import Path

from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path as MPath

from idtrack_reproducibility.paper import cases as C
from idtrack_reproducibility.paper import numbers, sources
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources, median_interval, wilson

__all__ = ["census", "dates", "draw", "illustration", "instance", "joined", "overview", "stated"]

HEIGHT = 6.45
LEFT = style.MARGIN
AX0, AX1 = 2.05, 4.98
"""The shelf's column of the sheet (inches): panels d, e and f draw on it."""
FIRST, LAST = 74, 115
"""The releases the shared axis shows."""
RECORDS = "results/experiments/survey/records/"
JOINED = numbers.VOCABULARIES + "table.tsv"
ORGANISMS = ("homo_sapiens", "mus_musculus", "sus_scrofa", "macaca_mulatta")
LANES = (("resources", ("resource",)), ("gene-set collections", ("collection",)),
         ("references, atlases, pins", ("vendor_reference", "reference", "atlas", "portal_pin",
                                        "portal_release")),
         ("classifiers", ("classifier",)), ("model vocabularies", ("model", "model_dictionary", "model_table")))
"""The lanes of panel f: their words and the classes of list (the table's `cls`) each holds."""


# ---- b: the instance --------------------------------------------------------------------------------------------


def instance(fig, src: Sources, top: float, bottom: float, right: float) -> None:
    """The two samples of the overview: how many rows of the older list meet a row of the newer one when the lists
    are joined by name, by gene id, and when each row is read at its list's release and asked at the other's (from
    the stored cases: the two lists themselves); and, awaited, each name's molecules in the two samples with the
    largest differences (the survey's instance table)."""
    cases = C.load("fig1")
    y = D.heading(fig, "b", src.words(
        "one public series, two references: {fig1.instance.same} of its\n{fig1.instance.top} largest differences "
        "are one gene under two names",
        bare="one public series, two references: its largest\ndifferences are one gene under two names"),
        LEFT, top, src.words(
        "the two samples of a, the one series of {fig1.a.series.several} whose lists date to different releases",
        bare="the two samples of a"))
    label, columns = 0.98, 0.9
    x0, width = LEFT + 0.1 + label, right - LEFT - 0.1 - label - columns
    band = place(fig, LEFT + 0.16, bottom + 0.0, right - LEFT - 0.2, 0.11)
    band.set_axis_off()
    D.awaiting(band, "each name’s molecules in the two samples (the survey’s instance table)"[:0] +
               "each name’s molecules in both samples (the survey’s instance table)", frame=False)
    ax = place(fig, x0, bottom + 0.14, width, y - bottom - 0.31)
    if cases is None:
        D.awaiting(ax, "the cases of the illustration")
        return
    whole = cases["page"]["whole"]
    n = cases["page"]["lists"][0]["rows"]
    read = whole["without_partner_asked_at_the_newer_release"]
    by_id = whole["shared_ids"]
    D.rows(ax, [
        D.Row("joined by name", "usual", whole["by_name"]["right"] / n, dated=False,
              harm=whole["by_name"]["another_row_of_the_older_list"] / n,
              text=D.count(whole["by_name"]["right"]),
              harm_text=D.count(whole["by_name"]["another_row_of_the_older_list"])),
        D.Row("joined by gene id", "usual", by_id / n, dated=False, text=D.count(by_id)),
        D.Row("read by IDTrack", "idtrack", (by_id + read["meet"]) / n, dated=True, bold=True,
              text=D.count(by_id + read["meet"]),
              parts=(((by_id + read["meet_on_the_record"]) / n, "record"),
                     (read["meet_on_an_inferred_link"] / n, "inferred")))],
        limits=(0, 1), columns={"value": (31, f"of {D.count(n)}\nrows meet"), "harm": (60, "another\ngene")},
        label_width=label * 72 - 2, axis=False)


# ---- c: what deposits state -------------------------------------------------------------------------------------


def stated(fig, src: Sources, top: float, bottom: float, left: float) -> None:
    """What the sampled deposits state of their annotation, as rows of counts, with the interval of the share that
    states a release (the sample is small: the census replaces it)."""
    y = D.heading(fig, "c", src.words(
        "{fig1.stated.share} of public series state the\nannotation release of their gene list",
        bare="few public series state the\nannotation release of their gene list"), left, top)
    values = src.values.values
    label = 0.98
    width = style.WIDTH - left - label - 0.5
    ax = place(fig, left + label, y - 0.36, width, 0.3)
    if "fig1.stated.series" not in values:
        D.awaiting(ax, "the survey’s summary")
        return
    n = values["fig1.census.sampled"].raw
    a, b = values["fig1.stated.series"].raw, values["fig1.stated.assembly"].raw
    low, high = wilson(a, n)
    D.rows(ax, [D.Row("a release", "list", a / n, dated=True, text=D.count(a), low=low, high=high, bold=True),
                D.Row("an assembly only", "list", b / n, dated=False, text=D.count(b)),
                D.Row("neither", "list", (n - a - b) / n, dated=False, text=D.count(n - a - b))],
           limits=(0, 0.75), columns={"value": (22, "series")}, label_width=66, axis=False)
    D.note(fig, src.words(
        "of {fig1.census.sampled} sampled series, read by patterns; a release:\n"
        f"95% CI {D.percent(low)} to {D.percent(high)} (Wilson); the share is weighted\n"
        "to {fig1.census.universe} series; awaiting: the census"), left + 0.16, y - 0.4)


# ---- d: a list dates itself -------------------------------------------------------------------------------------


def _floor(n: int) -> float:
    """The height of a count on the panel's scale: its common logarithm, and a floor under 1 for no identifier."""
    return math.log10(n) if n > 0 else -0.8


def dates(fig, src: Sources, top: float, bottom: float) -> None:
    """One deposit's list against every release: how many of its identifiers are not found at each (gene ids in
    ink, symbols in the hue of names), on the shelf strip with the release its identifiers tell drawn out in ink
    and the release its deposit states drawn out open; beside it what the dating has been checked against, and
    which side is right where a stated release and the dated list disagree."""
    values = src.values.values
    y = D.heading(fig, "d", src.words(
        "a whole list tells its date: all {fig1.dates.ids} gene ids exist at release {fig1.dates.best}, not at the "
        "stated {fig1.dates.stated}",
        bare="a whole list tells its date: its gene ids all exist at one release"), LEFT, top)
    # what the dating is checked against, as rows under the title
    checks = []
    if "fig1.dating.holds" in values:
        k, n = values["fig1.dating.holds"].raw, values["fig1.dating.checked"].raw
        checks.append(D.Row("lists in use", "list", k / n, dated=True, text=f"{k} of {n}"))
    if "fig1.stated.held" in values:
        k, n = values["fig1.stated.held"].raw, values["fig1.stated.checked"].raw
        low, high = wilson(k, n)
        checks.append(D.Row("deposits", "list", k / n, dated=True, text=f"{k} of {n}", low=low, high=high))
    D.note(fig, "the dated range holds the release stated for", LEFT + 0.16, y - 0.012)
    rows_ax = place(fig, LEFT + 0.98, y - 0.31, 0.24, 0.19)
    if checks:
        D.rows(rows_ax, checks, limits=(0, 1), columns={"value": (27, "")}, label_width=60, axis=False)
    else:
        rows_ax.set_axis_off()
    ax = place(fig, AX0, bottom + 0.075, AX1 - AX0, y - bottom - 0.26)
    ax.set_ylim(-1.35, 4.1)
    ax.spines["bottom"].set_visible(False)
    ax.tick_params(axis="x", bottom=False, labelbottom=False)
    ax.set_yticks([-0.8, 2, 4])
    ax.set_yticklabels(["0", "100", "10,000"])
    ax.spines["left"].set_bounds(-0.8, 4)
    style.quiet(ax)
    try:
        case = src.json(numbers.SURVEY, "validation", "disagreements", 0)
        apart = [d for d in src.json(numbers.SURVEY, "validation", "disagreements") if d["kind"] == "ids"]
        row = [r for r in src.jsonl(RECORDS + "datings_mus_musculus.jsonl") if r["series"] == case["series"]][0]
    except sources.Awaited as e:
        D.ground(ax, FIRST, LAST, y=-1.35, organism=None, labels="none")
        D.awaiting(ax, e.what)
        return
    best, stated_at = case["best"], case["stated"][0]
    scale = D.ground(ax, FIRST, LAST, y=-1.35, organism=None, labels="none",
                     marked={best: "dated", stated_at: "stated"})
    D._break_mark(ax, scale.span[0], -0.4, style.SECONDARY)
    for kind, color, shape, words in (("symbols", style.EXTERNAL, "careful", "names"),
                                      ("ids", style.INK, "idtrack", "gene ids")):
        counts = {int(r): int(n) for r, n in row[f"{kind}_counts"].items()}
        releases = [r for r in range(FIRST, LAST + 1) if r in counts]
        missing = [row[f"{kind}_n"] - counts[r] for r in releases]
        D.series(ax, [scale.x(r) for r in releases], [_floor(m) for m in missing], shape, color=color, size=1.9,
                 weight="context")
        at = releases.index(109)
        ax.annotate(words, (scale.x(109), _floor(missing[at])), xytext=(0, 3.0 if kind == "symbols" else -3.0),
                    textcoords="offset points", ha="center", va="bottom" if kind == "symbols" else "top",
                    fontsize=style.SIZE["tick"], color=style.INK, annotation_clip=False)
    for release, text, side in ((best, f"dated: release {best}", "right"),
                                (stated_at, f"stated: release {stated_at}", "left")):
        x = scale.x(release)
        ax.plot([x, x], [-1.35, 4.1], color=style.SECONDARY, linewidth=style.LINE, zorder=1)
        ax.annotate(text, (x, 4.1), xytext=(0, 1.2), textcoords="offset points", ha=side, va="bottom",
                    fontsize=style.SIZE["note"], color=style.INK, annotation_clip=False)
    ax.annotate("every gene id found", (scale.x(best), -0.8), xytext=(-5, 0), textcoords="offset points",
                ha="right", va="center", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
    lacking = apart and all(d["count_best"] > max(d["count_at_stated"].values()) for d in apart)
    fig.text(AX0 / style.WIDTH, (y - 0.012) / HEIGHT,
             "one deposit’s identifiers that are not found at each release (a mouse series)",
             fontsize=style.SIZE["note"], color=style.SECONDARY, ha="left", va="top")
    D.note(fig, (f"the {len(apart)} lists that disagree hold gene ids\nthe stated release lacks; " if lacking
                 else "") + "awaiting: census\nseries, blind; two release guessers", LEFT + 0.16, y - 0.325)


# ---- e: the deposits' lists on the release axis -----------------------------------------------------------------


def _newest_by_year():
    """For each year, the newest Ensembl release published by its end (IDTrack's table of release dates)."""
    from idtrack import releases

    dates = releases.release_dates()
    return lambda year: max((r for r, d in dates.items() if d.year <= year and FIRST <= r <= LAST), default=FIRST)


def _months(release: int, deposited: str) -> int:
    """Months from a release's date to a deposit's date (`pdat`, year/month/day)."""
    from idtrack import releases

    d = releases.release_dates()[release]
    year, month = int(deposited[:4]), int(deposited[5:7])
    return (year - d.year) * 12 + month - d.month


def census(fig, src: Sources, top: float, bottom: float) -> None:
    """The releases of the deposits' gene lists by year of deposit: in each year's row a bar at every release, as
    tall as that release's share of the year's series (solid: the deposits that state a release; open: those that
    state none). The grey ground of a row is the releases that did not exist by the end of that year, so that a
    bar's distance from it is the age of the lists."""
    y = D.heading(fig, "e", src.words(
        "the median list is\n{fig1.census.age.median} months older\nthan its deposit",
        bare="public lists are years\nolder than their deposits"), LEFT, top)
    years = list(range(2018, 2027))
    ax = place(fig, AX0, bottom + 0.2, AX1 - AX0, top - bottom - 0.27)
    ax.set_ylim(-0.6, len(years) + 0.05)
    ax.set_axis_off()
    scale = D.ground(ax, FIRST, LAST, y=-0.6, organism=None)
    newest = _newest_by_year()
    row_of = {year: len(years) - 1 - i for i, year in enumerate(years)}
    for year, yy in row_of.items():
        edge = scale.x(newest(year)) + 0.5
        if edge < scale.span[1]:
            ax.add_patch(Rectangle((edge, yy), scale.span[1] - edge, 1.0, facecolor=style.TINTS["grey"],
                                   edgecolor="none", zorder=0))
        ax.plot([scale.span[0], scale.span[1]], [yy, yy], color=style.HAIRLINE, linewidth=0.4, zorder=1)
        if (year - years[0]) % 4 == 0:
            ax.annotate(str(year), (scale.span[0], yy + 0.42), xytext=(-5, 0), textcoords="offset points",
                        ha="right", va="center", fontsize=style.SIZE["small"], color=style.SECONDARY,
                        annotation_clip=False)
    ax.annotate("releases not yet published", (scale.span[1], row_of[2018] + 0.45), xytext=(-4, 0),
                textcoords="offset points", ha="right", va="center", fontsize=style.SIZE["small"],
                color=style.SECONDARY, annotation_clip=False)
    try:
        deposits = {r["accession"]: r for r in src.jsonl(RECORDS + "pilot_sample.jsonl")}
        states = {r["accession"]: bool(r.get("stated")) for r in src.jsonl(RECORDS + "stated.jsonl")}
        first = {}
        for organism in ORGANISMS:
            for r in src.jsonl(RECORDS + f"datings_{organism}.jsonl"):
                first.setdefault(r["series"], r)  # one list per series: the first in the records' order
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        D.note(fig, "each year’s series by the release\nof their list", LEFT + 0.16, y - 0.012)
        return
    by_year: dict[int, list] = {}
    ages = []
    for series, r in first.items():
        if r.get("ids_best") is not None and series in deposits:
            by_year.setdefault(int(deposits[series]["pdat"][:4]), []).append(r)
            ages.append(_months(r["ids_best"], deposits[series]["pdat"]))
    for year, lists in by_year.items():
        solid: dict[int, int] = {}
        hollow: dict[int, int] = {}
        for r in lists:
            into = solid if states.get(r["series"], False) else hollow
            into[r["ids_best"]] = into.get(r["ids_best"], 0) + 1
        D.tally(ax, scale, row_of[year], solid, hollow, 0.88 / len(lists))
    # the age of a list, shown once: from the commonest release of a year's lists to the newest release of the year
    shown_year = max((yr for yr in by_year if scale.x(newest(yr)) + 0.5 < scale.span[1]), default=None)
    if shown_year is not None:
        releases_of = [r["ids_best"] for r in by_year[shown_year]]
        mode = max(set(releases_of), key=releases_of.count)
        a, b, yy = scale.x(mode) + 0.55, scale.x(newest(shown_year)) + 0.5, row_of[shown_year] + 0.62
        ax.plot([a, b], [yy, yy], color=style.INK, linewidth=style.LINE, zorder=4, solid_capstyle="butt")
        for x in (a, b):
            ax.plot([x, x], [yy - 0.16, yy + 0.16], color=style.INK, linewidth=style.LINE, zorder=4)
        ax.annotate("the age of these lists", ((a + b) / 2, yy), xytext=(0, 1.2), textcoords="offset points",
                    ha="center", va="bottom", fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)
    interval = ""
    values = src.values.values
    if ages and "fig1.census.age.median" in values and sorted(ages)[len(ages) // 2] == \
            values["fig1.census.age.median"].raw and len(ages) % 2 == 1:
        low, high = median_interval(ages)
        interval = f" (95% CI {low} to {high} months)"
    D.note(fig, src.words(
        "each year’s series by the release of their list;\nsolid: stated; {fig1.census.dated} series" +
        interval), LEFT + 0.16, y - 0.012)


# ---- f: what data are joined to ---------------------------------------------------------------------------------

NAME_ROOM = 13
"""The columns a name on the panel takes beside its mark."""
NAME_ROWS = 2
"""The rows under a named list that keep the room of its name, so that two names never touch."""


def _range(text: str) -> tuple[int, int]:
    low, _, high = text.partition("-")
    return int(low), int(high or low)


def _short(name: str) -> str:
    """A list's name as the panel writes it: its first two words, the second left out where it is a file's name."""
    first, second = (name.split() + [""])[:2]
    return first if len(second) > 12 else f"{first} {second}".strip()


def _pack(lists: list[dict]) -> list[list[dict]]:
    """The lists of a lane in as few rows as their ranges allow: each list in the first row whose last range ends
    two releases before its own begins. A list that is named keeps the room of its name in its row and in the row
    under it, so that two names never stand in neighbouring rows."""
    out: list[list[dict]] = []
    for r in sorted(lists, key=lambda r: (r["low"], r["high"])):
        for k, line in enumerate(out):
            if not line or line[-1]["until"] + 2 < r["low"]:
                break
        else:
            k = len(out)
            out.append([])
        r["until"] = r["high"] + (NAME_ROOM if r["named"] else 0)
        out[k].append(r)
        for below in range(1, NAME_ROWS + 1) if r["named"] else ():
            if k + below == len(out):
                out.append([])
            out[k + below].append({"until": r["until"], "phantom": True})
    return [[r for r in line if not r.get("phantom")] for line in out]


def joined(fig, src: Sources, top: float, bottom: float) -> None:
    """The lists that data are joined to, each as the range of releases its identifiers fit and a page mark at its
    best release, in lanes by kind of list, on the shelf strip of panels d and e; the oldest list of each lane is
    named (the list its lane's "oldest" number is read from); the releases of the earlier genome assembly stand on
    the tint of a change of assembly."""
    y = D.heading(fig, "f", src.words(
        "what data are joined to was written up to {fig1.joined.oldest} years before the current release",
        bare="what data are joined to was written years before the current release"),
        LEFT, top, src.words(
        "{fig1.joined.dated} of {fig1.joined.lists} lists in use, dated by their own identifiers; line: the "
        "releases a list fits; mark: its best release (filled: stated); named: the oldest", bare=""))
    ax = place(fig, AX0, bottom + 0.25, AX1 - AX0, y - bottom - 0.38)
    ax.set_axis_off()
    try:
        table = [r for r in src.table(JOINED, status="read") if r["dated_range"]]
    except sources.Awaited as e:
        ax.set_ylim(0, 1)
        D.ground(ax, FIRST, LAST, y=0.0)
        D.awaiting(ax, e.what, frame=False)
        return
    for r in table:
        r["low"], r["high"] = _range(r["dated_range"])
        r["best"] = int(r["best_releases"].split()[0])
        r["named"] = False
    members_of = [(words, [r for r in table if r["cls"] in classes]) for words, classes in LANES]
    for _, members in members_of:  # the oldest list of each lane is named
        if members:
            max(members, key=lambda r: float(r["years_from_115"]))["named"] = True
    lanes = [(words, _pack(members)) for words, members in members_of]
    pitch, gap, least = 1.0, 0.6, 5.2
    heights = [max(len(lines) * pitch, least) for _, lines in lanes]
    total = sum(heights) + gap * (len(lanes) - 1)
    ax.set_ylim(-1.7, total + 0.3)
    scale = D.ground(ax, FIRST, LAST, y=-1.7, organism="homo_sapiens", top=total + 0.3)
    _, _, changes = D.release_context("homo_sapiens", list(range(FIRST, LAST + 1)))
    if changes:  # the releases of the assembly before: a change of assembly away from every later list
        D.tinted(ax, scale.span[0], -1.7, scale.between(changes[0][0]) - scale.span[0], total + 2.0, "assembly",
                 "the diamond of a change of assembly and the assemblies’ names", z=0)
    yy = total
    for (words, lines), tall in zip(lanes, heights):
        lane_top = yy
        yy -= (tall - len(lines) * pitch) / 2
        for line in lines:
            yy -= pitch
            for r in line:
                low, high = max(r["low"], FIRST), min(r["high"], LAST)
                D.span(ax, scale, low, high, yy + 0.5, color=style.MUTED, weight=0.7)
                D.mark(ax, scale.x(min(max(r["best"], FIRST), LAST)), yy + 0.5, "list",
                       r["stated_kind"] in ("stated", "pin"), 1.9)
                if r["named"]:
                    ax.annotate(_short(r["name"]), (scale.x(high), yy + 0.5), xytext=(4.5, 0),
                                textcoords="offset points", ha="left", va="center", fontsize=style.SIZE["small"],
                                color=style.SECONDARY, annotation_clip=False)
        yy = lane_top - tall
        middle = (lane_top + yy) / 2
        members = [r for line in lines for r in line]
        oldest = max(float(r["years_from_115"]) for r in members)
        for text, dx, size, color in ((words, -68, "note", style.INK),
                                      (D.count(len(members)), -46, "note", style.SECONDARY),
                                      (f"{oldest:.1f}", -8, "note", style.SECONDARY)):
            ax.annotate(text, (scale.span[0], middle), xytext=(dx, 0), textcoords="offset points", ha="right",
                        va="center", fontsize=style.SIZE[size], color=color, annotation_clip=False,
                        linespacing=1.05)
        yy -= gap
        if yy > -gap:
            ax.plot(scale.span, [yy + gap / 2] * 2, color=style.HAIRLINE, linewidth=0.4, zorder=0)
    for text, dx in (("lists", -46), ("years before", -8)):
        ax.annotate(text, (scale.span[0], total), xytext=(dx, 2), textcoords="offset points", ha="right",
                    va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False,
                    linespacing=1.05)


# ---- a: the overview ---------------------------------------------------------------------------------------------

GEOMETRY = {"key": 0.09, "lanes": 0.22, "pitch": 0.108, "single": 0.165, "crossing": 0.185, "group_gap": 0.018,
            "strip": 0.072, "strip_gap": 0.022, "years": 0.15, "volume": 0.27, "lift": 0.06, "stamps": 0.19,
            "row": 0.066, "head": 0.17}
"""The overview's measures (inches): the key's height, the foot of the lowest lane, the lanes' pitch, the room of a
group of one lane and of an identifier of another database, the room between two groups of lanes, the height of a row of the dating strip and the room between its rows, the room of the
years under the shelf, a volume's height and the lift of a volume drawn out, the room of the stamps between the
shelf and the pages, a page's row and its head."""
SHELF_X = (0.88, 3.88)
"""The shelf's left and right ends on the sheet (inches)."""


def _event_words(ax, text: str, x: float, y: float, ha: str = "left", dy: float = 0.0) -> None:
    ax.text(x, y + dy, text, fontsize=style.SIZE["small"], color=style.SECONDARY, ha=ha, va="center", zorder=8,
            bbox={"facecolor": style.PAPER, "edgecolor": "none", "pad": 0.4})


def _lane_of(ax, at, thread: dict, y: float, first: int, last: int, until: float | None = None) -> None:
    """A gene id's lane on the shelf's releases, cut where it takes a new version."""
    runs = thread["versions"]
    a, b = runs[0][1], runs[-1][2]
    half = at(0) / 2
    joints = [(at(start - 1) + at(start)) / 2 for _, start, _ in runs[1:] if -start not in at.plates]
    D.lane(ax, at(a) - half, until if until is not None else at(b) + half, y, joints=joints, born=a > first,
           ended=b < last and until is None)


def _reading(ax, at, read: dict, lanes: dict, lead: bool, drawn: set, half: float) -> str | None:
    """One row read at its list's release and followed to the release asked: the ring, the green entry of a name,
    the ribbon on the lanes with a tick at each new version, the hop of an inferred link, the end where the record
    has no successor. Returns the gene id it ends on (None: no gene)."""
    weight = "lead" if lead else "path"
    gene, x = read["gene"], at(read["read_at"])
    asked = at(read["to_release"]) + half

    def along(g: str, a: float, b: float) -> None:
        key = (g, round(a, 3), round(b, 3))
        covered = any(k[0] == g and k[1] <= a + 1e-6 and k[2] >= b - 1e-6 for k in drawn)
        if b > a and not covered:
            drawn.add(key)
            D.ribbon(ax, [a, b], [lanes[g]] * 2, "record", weight, z=4)

    if read["by"] == "name":  # a name, read at one release: its green entry onto the gene's lane
        y = lanes[gene]
        up = 0.075 if lead else 0.062
        D.ribbon(ax, [x, x], [y + 0.012, y + up], "inferred", "path", z=5)
        D.knot(ax, "inferred", x, y + up, size=4.4, z=8)
    D.knot(ax, "read", x, lanes[gene], size=6.4 if lead else 5.8, z=9)
    if read["status"] != "converted":
        return None
    for step in read["steps"]:
        reason = step["reason"]
        if reason == "new_version":
            D.knot(ax, "version", (at(step["old_release"]) + at(step["new_release"])) / 2, lanes[gene],
                   size=7.0 if lead else 6.2, z=6)
        elif reason in ("merge", "replaced", "split") and C._base(step["to"]) != gene:
            to, edge = C._base(step["to"]), (at(step["old_release"]) + at(step["new_release"])) / 2
            along(gene, x, edge - 2.2 * half)
            D.bend(ax, edge - 2.2 * half, lanes[gene], edge + half, lanes[to], "record", weight, z=4.2)
            D.knot(ax, "merge" if reason == "merge" else "replacement", edge + half, lanes[to], size=6.6, z=7)
            gene, x = to, edge + half
        elif reason == "bridge_far":  # the far end of an inferred link: from the gene left to the gene met
            to, here = C._base(step["to"]), at(step["release"])
            along(gene, x, here - 2.6 * half)
            D.hop(ax, here - 2.6 * half, lanes[gene], here - 0.2 * half, lanes[to], weight)
            gene, x = to, here - 0.2 * half
    along(gene, x, asked)
    return gene


def illustration(ax, c: dict, values) -> float:
    """The overview, on a blank axis in inches: two pages of gene lists as they were deposited, joined by name; the
    shelf of Ensembl's releases with the releases each page is dated to drawn out of it; under the shelf each list
    dating itself; under that the lanes of the genes whose rows are followed, each group one thing that happens to
    a row on its way to the release asked, with an identifier of another database among them; and the open record
    of the first answer. Every identifier, name, release, year and count is read from the stored cases
    (`paper.cases`). Returns the height the drawing takes."""
    g = GEOMETRY
    page, rows = c["page"], c["page"]["rows"]
    older, newer = page["lists"]
    first, last = c["shelf"]
    years = {int(r): ym[0] for r, ym in c["years"].items()}
    assemblies = {int(r): name for r, name in c["assemblies"].items()}
    threads = c["threads"]
    groups = list(c["groups"])
    crossings = c["crossings"]

    # ---- the heights, from the foot up
    slots = [max(len(grp["lanes"]) * g["pitch"], g["single"]) for grp in groups] + [g["crossing"]] * len(crossings)
    lanes_top = g["lanes"] + sum(slots) + g["group_gap"] * (len(slots) - 1)
    strip_tops = [lanes_top + 0.04 + 2 * g["strip"] + g["strip_gap"], lanes_top + 0.04 + g["strip"]]
    board = strip_tops[0] + g["years"]
    foot = board + g["volume"] + g["lift"] + g["stamps"]
    page_h = g["head"] + len(rows) * g["row"] + 0.045
    height = foot + page_h + 0.02

    # ---- the shelf
    lift = {r: g["lift"] for lst in (older, newer) for r in range(lst["low"], lst["high"] + 1)}
    centre = D.shelf(ax, SHELF_X[0], SHELF_X[1], board, first, last, years, assemblies, height=g["volume"],
                     raised=lift, asked=last)

    def at(release: float) -> float:
        return centre[int(release)]

    at.plates = {k: v for k, v in centre.items() if k < 0}
    half = at(0) / 2
    x_end = at(last) + half
    for release, x in at.plates.items():
        names = assemblies[-release - 1], assemblies[-release]
        for name, side, ha in ((names[0], -1, "right"), (names[1], 1, "left")):
            ax.text(x + side * 0.05, board + g["volume"] + 0.065, name, fontsize=style.SIZE["small"], ha=ha,
                    va="center", color=style.SECONDARY)
        ax.plot([x, x], [g["lanes"] - 0.05, board - 0.03], color=style.HANDOFF, linewidth=style.LINE,
                dashes=(2.0, 1.6), zorder=1.5)  # the seam: one change of assembly across everything under it
    ax.text(SHELF_X[0] - 0.09, board + 0.15, "when: Ensembl’s\nreleases, each\nan edition of\nthe catalog",
            linespacing=1.12, fontsize=style.SIZE["tick"], ha="right", va="center", color=style.INK)
    ax.text(x_end + 0.07, board + 0.16, f"the release asked:\n{last}, {years[last]}", fontsize=style.SIZE["tick"],
            ha="left", va="center", color=style.INK, linespacing=1.12)

    # ---- the two pages, and how their rows join by name
    width, gap, x1 = 1.32, 0.44, 0.05
    x2 = x1 + width + gap
    ys = [foot + page_h - g["head"] - (k + 0.5) * g["row"] for k in range(len(rows))]
    row_of = {r["gene"]: k for k, r in enumerate(rows)}
    for x, lst, side in ((x1, older, "older"), (x2, newer, "newer")):
        D.page(ax, x, foot, width, page_h)
        ax.text(x + 0.045, foot + page_h - 0.025, f"sample {lst['sample']}", fontsize=style.SIZE["tick"],
                fontweight="bold", va="top", ha="left", color=style.INK, zorder=5)
        lines_ = [r[side]["line"] for r in rows]
        ax.text(x + 0.045, foot + page_h - 0.1,
                f"lines {D.count(lines_[0])}–{D.count(lines_[-1])} of {D.count(lst['rows'])}",
                fontsize=style.SIZE["small"], va="top", ha="left", color=style.SECONDARY, zorder=5)
        ax.plot([x + 0.04, x + width - 0.04], [foot + page_h - g["head"] + 0.008] * 2, color=style.HAIRLINE,
                linewidth=style.LINE, zorder=5)
        for k, r in enumerate(rows):
            differs = r["older"]["name"] != r["newer"]["name"]
            if differs:  # the ground of a row whose name differs: a name, or a name on another gene's row
                another = r["by_name"] == "another"
                D.tinted(ax, x + 0.012, ys[k] - g["row"] / 2, width - 0.024, g["row"],
                         "another" if another else "external",
                         "the crossing arrows of the join" if another else "the name in bold, lost by the join",
                         z=4)
            if r["gene"] == page["gene"]:
                ax.add_patch(Rectangle((x + 0.012, ys[k] - g["row"] / 2), width - 0.024, g["row"],
                                       facecolor="none", edgecolor=style.INK, linewidth=0.8, zorder=6))
            ax.text(x + 0.045, ys[k], r["gene"], fontsize=style.SIZE["small"], va="center_baseline", ha="left",
                    color=style.SECONDARY, zorder=5)
            ax.text(x + 0.815, ys[k], r[side]["name"], fontsize=style.SIZE["small"], va="center_baseline",
                    ha="left", color=style.INK if differs else style.SECONDARY, zorder=5,
                    fontweight="bold" if differs else "normal")
    xa, xb = x1 + width + 0.03, x2 - 0.03
    window = page["window"]
    ax.text((xa + xb) / 2, foot + page_h - 0.01, f"by name\n{window['by_name_right']} of {window['rows']} meet",
            fontsize=style.SIZE["note"], ha="center", va="top", color=style.INK, linespacing=1.08,
            fontweight="bold", zorder=6)
    D.join(ax, xa, xb, ys, [r["by_name"] for r in rows],
           [row_of.get(r["name_goes_to"]) for r in rows])

    # ---- each page is dated: the stamp, the volumes drawn out, and under the shelf the list dating itself
    xs = [at(r) for r in range(first, last + 1)]
    most = max(max(lst["not_found"].values()) for lst in (older, newer))
    for k, (lst, shift) in enumerate(((older, 0.12), (newer, 0.26))):
        span = f"{lst['low']}–{lst['high']}" if lst["high"] > lst["low"] else str(lst["low"])
        a_year, b_year = years[lst["low"]], years[lst["high"]]
        when = f"{a_year}–{str(b_year)[2:]}" if a_year != b_year else str(b_year)
        target = (at(lst["low"]) + at(lst["high"])) / 2
        D.stamp(ax, target + shift, foot - 0.092, f"release {span}", when, width=0.72, height=0.165, angle=-4)
        if k == 0:
            D.numeral(ax, target + shift - 0.36, foot - 0.04, 1, dx=-3.0)
        values_ = [lst["not_found"][str(r)] for r in range(first, last + 1)]
        D.dating_strip(ax, xs, values_, strip_tops[k], g["strip"], most, 0.6 * at(0),
                       f"none of {D.count(lst['ids'])} at {span}")
        ax.text(SHELF_X[0] - 0.08, strip_tops[k] - g["strip"] / 2,
                f"list {k + 1}: ids not found" if k == 0 else f"list {k + 1} (log scale)",
                fontsize=style.SIZE["small"], ha="right", va="center", color=style.INK)

    # ---- the lanes: one gene id each, the rows followed on them, and what each passes
    y = lanes_top
    lanes: dict[str, float] = {}
    label_x = SHELF_X[0] - 0.09
    answers: list[tuple[float, str | None, str | None]] = []
    drawn: set = set()
    lead_y = None
    for k, (grp, slot) in enumerate(zip(groups, slots)):
        n = len(grp["lanes"])
        top_lane = y - (slot - (n - 1) * g["pitch"]) / 2 - (0.03 if n == 1 else 0.0)
        for i, gene in enumerate(grp["lanes"]):
            lanes[gene] = top_lane - i * g["pitch"]
        middle = top_lane - (n - 1) * g["pitch"] / 2
        ax.text(label_x, middle + (0.04 if k else 0.0), grp["words"], fontsize=style.SIZE["note"], ha="right",
                va="center", color=style.INK)
        if k:  # how many rows of the list are of this kind (the first group's count stands in panel b)
            ax.text(label_x, middle - 0.045,
                    f"{D.count(grp['rows_of_kind'])} " + {"two_genes": "names", }.get(grp["kind"], "rows"),
                    fontsize=style.SIZE["small"], ha="right", va="center", color=style.SECONDARY)
        # the lanes
        ends_at: dict[str, float] = {}
        for read in grp["reads"]:
            for step in read["steps"]:
                if step["reason"] == "bridge_near":
                    ends_at[C._base(step["from"])] = at(step["release"]) + half
        for gene in grp["lanes"]:
            _lane_of(ax, at, threads[gene], lanes[gene], first, last)
        ended: dict[str, str | None] = {}
        for i, read in enumerate(grp["reads"]):
            lead = k == 0
            end = _reading(ax, at, read, lanes, lead, drawn, half)
            ended[read["gene"]] = end
            runs = threads[read["gene"]]["versions"]
            if end is None:  # the record ends: the ribbon runs to the id's last release, and stops
                stop = at(runs[-1][2]) + half
                key = (read["gene"], "end")
                if key not in drawn:
                    drawn.add(key)
                    D.ribbon(ax, [at(read["read_at"]), stop], [lanes[read["gene"]]] * 2, "record", "path", z=4)
                    D.knot(ax, "retirement", stop, lanes[read["gene"]], size=6.6, z=7)
                    _event_words(ax, f"ends at release {runs[-1][2]}: no successor recorded", stop + 0.07,
                                 lanes[read["gene"]])
        for gene in grp["lanes"]:
            reached = [e for e in ended.values()]
            name_now = [nm for nm, a_, b_ in threads[gene]["names"] if a_ <= last <= b_]
            if gene in reached:
                answers.append((lanes[gene], name_now[0] if name_now else gene, gene))
            elif None in reached and gene in ended:
                answers.append((lanes[gene], None, None))
        # the names at the rings, and the words of what happens
        named: set = set()
        for read in grp["reads"]:
            gene, x = read["gene"], at(read["read_at"])
            key = (gene, read["name"])
            if key in named:
                continue
            named.add(key)
            right = read["list"] == 1 and k == 0
            if k == 0:  # the path the picture leads with: its names over the lane
                ax.text(x + (0.06 if right else -0.06), lanes[gene] + 0.065, read["name"],
                        fontsize=style.SIZE["tick"], fontweight="bold", ha="left" if right else "right",
                        va="center", color=style.INK, zorder=8)
            else:  # else on the lane, beside the ring
                ax.text(x + (0.065 if right else -0.065), lanes[gene], read["name"], fontsize=style.SIZE["tick"],
                        ha="left" if right else "right", va="center", color=style.INK, zorder=8,
                        bbox={"facecolor": style.PAPER, "edgecolor": "none", "pad": 0.5})
        if grp["kind"] == "two_genes":  # the name passes from the one gene to the other
            one, other = grp["lanes"][0], grp["lanes"][1]
            moved = [b_ + 1 for nm, a_, b_ in threads[one]["names"] if nm == grp["reads"][0]["name"]][0]
            x = (at(moved - 1) + at(moved)) / 2
            a_, b_ = (x - 0.13, lanes[one] - 0.028), (x - 0.02, lanes[other] + 0.04)
            ax.plot([a_[0], b_[0]], [a_[1], b_[1]], color=style.EVENT, linewidth=1.1, zorder=6,
                    solid_capstyle="butt")
            angle = math.degrees(math.atan2(b_[1] - a_[1], b_[0] - a_[0]))
            D._arrow_head(ax, D._points(ax, b_[0] + 0.012, b_[1] - 0.007), 0, 0, angle, style.EVENT, 3.8, 7)
            _event_words(ax, "name passes to another gene", x - 0.1, lanes[other], ha="right")
        if grp["kind"] == "by_name":
            step = [s for s in grp["reads"][0]["steps"] if s["reason"] == "bridge_far"][0]
            _event_words(ax, "an inferred link: the name goes on under a new gene id",
                         at(step["release"]) - 3.4 * half, lanes[grp["lanes"][1]], ha="right")
        if k == 0:
            lead_y = lanes[grp["lanes"][0]]
        y -= slot + g["group_gap"]

    # ---- an identifier of another database, read to its gene
    for cross in crossings:
        gene = cross["gene"]
        ly = y - g["crossing"] + 0.05
        lanes[gene] = ly
        ax.text(label_x, ly + 0.075, cross["words"], fontsize=style.SIZE["note"], ha="right", va="center",
                color=style.INK)
        _lane_of(ax, at, threads[gene], ly, first, last)
        x = at(cross["read_at"])
        tag_y = ly + 0.1
        # the identifier's own life: attached to the gene at these releases, in no table of the release asked
        ax.plot([at(first) - half, x], [tag_y, tag_y], color=style.EXTERNAL, linewidth=0.7, zorder=3,
                solid_capstyle="butt")
        D.ribbon(ax, [x, x], [ly + 0.012, tag_y], "inferred", "path", z=5)
        D.knot(ax, "answer_external", x, tag_y, size=5.2, z=8)
        D.knot(ax, "read", x, ly, size=5.8, z=9)
        levels = [s for s in cross["steps"] if s["reason"] == "entry"]
        database = "UniProt" if "niprot" in cross["database"] else cross["database"]
        ax.text(x - 0.07, tag_y + 0.002, f"{database} {cross['identifier']}", fontsize=style.SIZE["tick"],
                ha="right", va="center", color=style.INK, zorder=8,
                bbox={"facecolor": style.PAPER, "edgecolor": "none", "pad": 0.5})
        _event_words(ax, f"at releases {cross['first_release']}–{cross['last_release']}; in no table of {last}",
                     x - 0.07 - 0.66, tag_y, ha="right")
        _event_words(ax, "read through its " + ("protein and transcript" if len(levels) == 3 else "record"),
                     x + 0.07, tag_y)
        for step in cross["steps"]:
            if step["reason"] == "new_version":
                D.knot(ax, "version", (at(step["old_release"]) + at(step["new_release"])) / 2, ly, size=6.2, z=6)
        D.ribbon(ax, [x, x_end], [ly, ly], "record", "path", z=4)
        answers.append((ly, cross["out"]["symbol"][0] if cross["out"].get("symbol") else gene, gene))
        ax.text(label_x, ly - 0.01,
                f"{D.count(cross['identifiers_of_its_kind'])} such", fontsize=style.SIZE["small"], ha="right",
                va="center", color=style.SECONDARY)
        y -= g["crossing"] + g["group_gap"]

    # ---- where each list reads its lanes: a hairline from its volumes down to the lowest lane it reads
    for lst, k in ((older, 0), (newer, 1)):
        read_ys = [lanes[r["gene"]] for grp in groups for r in grp["reads"] if r["list"] == k]
        x = at(lst["read_at"])
        ax.plot([x, x], [min(read_ys), board - 0.03], color=style.SECONDARY, linewidth=style.LINE,
                dashes=(1.0, 1.6), zorder=1.6)

    # ---- the answers at the release asked, and the open record of the first
    for ly, name, gene in answers:
        D.answer(ax, x_end, ly, name, gene)
    rec = c["record"]
    bx = x2 + width + 0.15
    bw = style.WIDTH - bx - 0.06
    cx, top = D.open_volume(ax, bx, foot - 0.2, bw, page_h + 0.17)
    lx, ly = bx + 0.05, top - 0.04
    name_then = [nm for nm, a_, b_ in threads[C._base(rec["gene"])]["names"] if a_ <= rec["read_at"] <= b_][0]
    until = [b_ for nm, a_, b_ in threads[C._base(rec["gene"])]["names"] if nm == name_then][0]
    ax.text(lx, ly, f"release {rec['release']} · {years[rec['release']]}", fontsize=style.SIZE["small"],
            color=style.SECONDARY, ha="left", va="top", zorder=5)
    ax.text(lx, ly - 0.085, rec["name"], fontsize=style.SIZE["title"] + 1.0, fontweight="bold", color=style.INK,
            ha="left", va="top", zorder=5)
    ax.text(lx, ly - 0.215, f"{name_then} until release {until}", fontsize=style.SIZE["small"], color=style.INK,
            ha="left", va="top", zorder=5)
    rx = cx + 0.06
    # what the answer rests on, drawn as the ribbons themselves
    ax.text(rx, ly, "this answer rests on", fontsize=style.SIZE["small"], color=style.SECONDARY, ha="left",
            va="top", zorder=5)
    for k, (rests, words) in enumerate((("inferred", f"the name {rec['asked']}"), ("record", "Ensembl’s record"))):
        yy = ly - 0.14 - k * 0.1
        D.ribbon(ax, [rx, rx + 0.17], [yy, yy], rests, "path", z=5)
        if rests == "record":
            D.knot(ax, "version", rx + 0.085, yy, size=6.2, z=7)
        else:
            for px in (rx, rx + 0.17):
                D.knot(ax, "inferred", px, yy, size=4.2, z=7)
        ax.text(rx + 0.225, yy, words, fontsize=style.SIZE["small"], color=style.INK, ha="left", va="center",
                zorder=5)
    # what and where: the gene, a transcript and a protein of it, in Ensembl (the left page) and in another
    # database (the right page)
    grid_y = ly - 0.345
    for x_, text in ((lx, "what · where: Ensembl"), (rx, "where: another database")):
        ax.text(x_, grid_y, text, fontsize=style.SIZE["small"], color=style.MUTED, ha="left",
                va="center_baseline", zorder=5, fontstyle="italic")
    for k, level in enumerate(rec["levels"]):
        yy = grid_y - 0.082 - k * 0.136
        if k == 0:  # one rule under the heads of the two columns
            ax.plot([lx, cx - 0.045], [yy + 0.04] * 2, color=style.HAIRLINE, linewidth=0.4, zorder=5)
            ax.plot([rx, bx + bw - 0.05], [yy + 0.04] * 2, color=style.HAIRLINE, linewidth=0.4, zorder=5)
        ax.text(lx, yy, level["level"], fontsize=style.SIZE["small"], color=style.SECONDARY, ha="left",
                va="center_baseline", zorder=5)
        ax.text(lx, yy - 0.066, C._base(level["ensembl"]) if level["ensembl"] else "",
                fontsize=style.SIZE["small"], color=style.INK, ha="left", va="center_baseline", zorder=5)
        if level["ids"]:
            D.knot(ax, "answer_external", rx + 0.03, yy - 0.066 + 0.022, size=4.6)
            ax.text(rx + 0.09, yy - 0.066, f"{level['database']} {level['ids'][0]}", fontsize=style.SIZE["small"],
                    color=style.INK, ha="left", va="center_baseline", zorder=5)
    arrow_x = style.WIDTH - 0.11
    ax.annotate("", (arrow_x, foot - 0.23), (arrow_x, lead_y + 0.07),
                arrowprops={"arrowstyle": "-|>", "color": style.INK, "lw": style.LINE, "mutation_scale": 5,
                            "shrinkA": 0, "shrinkB": 0}, zorder=5)

    # ---- the four steps, standing on the things they name
    D.numeral(ax, at(older["read_at"]) + 0.14, lead_y, 2)
    D.numeral(ax, at(103), lead_y, 3)
    D.numeral(ax, arrow_x, board + 0.12, 4)
    D.carried_key(ax, 0.07, g["key"],
                  (("record", "Ensembl’s record"), ("inferred", "a name or another database’s\nidentifier; an "
                                                                "inferred link"),
                   ("another", "another gene"), ("assembly", "a change of genome\nassembly (Fig. 2c)")),
                  (0.0, 1.2, 1.72, 1.02))
    return height


STEPS = ("date each list", "read each row there", "follow its gene", "answer, with what it rests on")
"""The method's four steps, as the overview numbers them."""


def overview(fig, src: Sources, top: float, bottom: float) -> None:
    """The overview: the releases on the shelf, two pages written at two of them, the rows followed on their lanes
    to the release asked, an identifier of another database among them, and the open record (`illustration`), on
    the two samples of panel b."""
    cases = C.load("fig1")
    note = "  ".join(f"{k + 1} {text}" for k, text in enumerate(STEPS))
    if cases and not cases["page"]["stated"]["releases"]:
        note += " · two samples of a series that states no release"
    y = D.heading(fig, "a", "IDTrack reads an identifier written at any release, in any database, to its gene "
                            "and out again", LEFT, top, note)
    ax = blank(fig, 0.0, bottom, style.WIDTH, y - bottom, xlim=(0, style.WIDTH), ylim=(0, y - bottom))
    if cases is None:
        D.awaiting(ax, "the cases of the illustration (idtrack-repro paper cases)", frame=False)
        return
    needs = illustration(ax, cases, src.values)
    if needs > y - bottom + 1e-6:
        raise ValueError(f"the overview needs {needs:.2f} in and has {y - bottom:.2f}")


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    overview(fig, src, top=HEIGHT - 0.03, bottom=3.31)
    instance(fig, src, top=3.28, bottom=2.41, right=2.86)
    stated(fig, src, top=3.28, bottom=2.41, left=2.98)
    dates(fig, src, top=2.37, bottom=1.67)
    census(fig, src, top=1.63, bottom=1.07)
    joined(fig, src, top=1.03, bottom=0.0)
    return fig
