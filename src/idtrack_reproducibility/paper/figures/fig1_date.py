"""Figure 1: an identifier written at any release, in any database, is read to its gene; every gene list has a
date; public data rarely state it; a whole list tells it.

Six panels on one sheet, in the front's order; the three that are measured on releases stand in one column of the
sheet, the last two on one shelf strip, so that a list dating itself, the deposits' lists and the lists that data are
joined to are read on the same releases:

- a, the overview: the shelf of releases, two pages written at two of them and joined by name, each list dating
  itself, the rows followed on their lanes to the release asked with an identifier of another database among them,
  and the open record of the first answer (`overview`, `illustration`; the stored cases of `paper.cases`);
- b, the instance: the two samples of the overview joined by name, by gene id and read at each list's release
  (`instance`);
- c, what deposits state, as a unit chart of the sampled series (`stated`);
- d, a list dates itself: the identifiers of one list that are not found at each release, and what the dating has
  been checked against (`dates`);
- e and f, one band on one release axis: the deposits' lists by year of deposit (`census`) over the lists that
  data are joined to (`joined`), placed by `band`.

A dated list is a band of releases; where a panel places a list at one release, it is the band's newest
(`experiments/bands.py`).

Each panel is a function of its own that takes the figure, the place of its heading and of its plot, and the
sources, so that the composition (`draw`) can change without a panel's code. Sources: the survey's records and the
dated lists of the experiment `vocabularies` (docs/experiments), read by their published paths (`paper.sources`).
"""
from __future__ import annotations

import math
from pathlib import Path

from matplotlib.patches import Rectangle

from idtrack_reproducibility import words as W
from idtrack_reproducibility.experiments import bands as B
from idtrack_reproducibility.paper import cases as C
from idtrack_reproducibility.paper import numbers, sources
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures import panels as P
from idtrack_reproducibility.paper.figures.panels import Sources, median_interval, wilson
from idtrack_reproducibility.target import TARGET

__all__ = ["band", "census", "dates", "draw", "illustration", "instance", "joined", "overview", "stated"]

HEIGHT = 6.45
LEFT = style.MARGIN
AX0, AX1 = 2.05, 4.98
"""The shelf's column of the sheet (inches): panels d, e and f draw on it."""
FIRST, LAST = 74, TARGET
"""The releases the shared axis shows."""
RECORDS = "results/experiments/survey/records/"
OPENED_RECORDS = sources.SEALED_PREFIX + "survey/records/"
"""Where the survey's sealed files lie once the fold is opened (`idtrack-repro experiments publish --sealed`)."""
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
    the stored cases: the two lists themselves). A row that meets another gene's row is judged by the rows' own
    gene ids: for a row whose own id the newer list does not hold, these two lists hold no truth, and the panel
    says how many such rows IDTrack joins without judging them. Awaited: each name's molecules in the two samples
    with the largest differences (the survey's instance table)."""
    cases = C.load("fig1")
    y = D.heading(fig, "b", src.words(
        "one public series, two references: {fig1.instance.same} of its\n{fig1.instance.top} largest differences "
        "are one gene under two names",
        bare="one public series, two references: its largest\ndifferences are one gene under two names"),
        LEFT, top)
    label, columns = 0.98, 0.8
    x0, width = LEFT + 0.1 + label, right - LEFT - 0.1 - label - columns
    strip = place(fig, LEFT + 0.16, bottom, right - LEFT - 0.2, 0.1)
    strip.set_axis_off()
    D.awaiting(strip, "each name’s molecules (the survey’s instance table)", frame=False)
    ax = place(fig, x0, bottom + 0.13, width, 0.46)
    if cases is None:
        D.awaiting(ax, "the cases of the illustration")
        return
    whole = cases["page"]["whole"]
    n = cases["page"]["lists"][0]["rows"]
    read = whole["without_partner_asked_at_the_newer_release"]
    judged = whole["read_and_asked_at_the_newer_release"]
    by_id = whole["shared_ids"]
    meets = judged["on_the_own_id"] + judged["not_judged_meet"]
    inferred = read["meet_on_an_inferred_link"] + judged["on_the_own_id_by_an_inferred_link"]
    D.rows(ax, [
        D.Row("joined by name", "usual", whole["by_name"]["right"] / n, dated=False,
              harm=whole["by_name"]["another_row_of_the_older_list"] / n,
              text=D.count(whole["by_name"]["right"]),
              harm_text=D.count(whole["by_name"]["another_row_of_the_older_list"])),
        D.Row("joined by gene id", "usual", by_id / n, dated=False, text=D.count(by_id), harm_text="0"),
        D.Row("read by IDTrack", "idtrack", meets / n, dated=True, bold=True, text=D.count(meets),
              harm_text=D.count(judged["on_another_row"]),
              sub=f"{D.count(judged['not_judged_meet'])} of its rows {D.NOT_JUDGED}",
              parts=(((meets - inferred) / n, "record"), (inferred / n, "inferred")))],
        limits=(0, 1), columns={"value": (35, f"of {D.count(n)} rows"), "harm": (66, "other gene")},
        label_width=label * 72 - 2, axis=False)


# ---- c: what deposits state -------------------------------------------------------------------------------------


def stated(fig, src: Sources, top: float, bottom: float, left: float) -> None:
    """What the sampled deposits state of their annotation, as a unit chart: one mark for each sampled series, in
    ink those that state a release, in the two greys those that state an assembly only and those that state
    neither, each with its count; and the interval of the share that states a release (the sample is small: the
    census replaces it)."""
    y = D.heading(fig, "c", src.words(
        "{fig1.stated.share} of public series state the\nannotation release of their gene list",
        bare="few public series state the\nannotation release of their gene list"), left, top)
    values = src.values.values
    ax = blank(fig, left, bottom, style.WIDTH - left, y - bottom, xlim=(0, style.WIDTH - left),
               ylim=(0, y - bottom))
    if "fig1.stated.series" not in values:
        D.awaiting(ax, "the survey’s summary", frame=False)
        return
    n = values["fig1.census.sampled"].raw
    a, b = values["fig1.stated.series"].raw, values["fig1.stated.assembly"].raw
    low, high = wilson(a, n)
    height = y - bottom
    right, foot = D.units(ax, 0.16, height - 0.03, ((a, "ink", "state a release"), (b, "grey", "assembly only"),
                                                    (n - a - b, "light", "neither")),
                          columns=24, pitch=0.045, size=0.035, sheet=True, key_pitch=0.12)
    ax.text(0.16, foot - 0.03, f"one mark a series ({D.count(n)}); a release: 95% CI {D.percent(low)} to "
            f"{D.percent(high)}", fontsize=style.SIZE["note"], color=style.SECONDARY, ha="left", va="top")


# ---- d: a list dates itself -------------------------------------------------------------------------------------


def _floor(n: int) -> float:
    """The height of a count on the panel's scale: its common logarithm, and a floor under 1 for no identifier."""
    return math.log10(n) if n > 0 else -0.8


def dates(fig, src: Sources, top: float, bottom: float) -> None:
    """One deposit's list against every release: how many of its identifiers are not found at each (gene ids in
    ink, names in the hue of names), on the shelf strip with the band its identifiers tell (the releases they fit
    best, its oldest to its newest) drawn out in ink and the release its deposit states drawn out open; beside it
    what the dating has been checked against, as unit charts (each list one mark, in ink where the dated range holds
    the release stated for it), and which side is right where a stated release and the dated list disagree: the
    count at the band's newest release against the counts at the stated release (awaiting where the stored summary
    does not hold that count)."""
    values = src.values.values
    y = D.heading(fig, "d", src.words(
        "a whole list tells its date: all {fig1.dates.ids} gene ids exist at release {fig1.dates.newest}, not at "
        "the stated {fig1.dates.stated}",
        bare="a whole list tells its date: its gene ids all exist at one release"), LEFT, top)
    # what the dating is checked against: one mark per list
    side = blank(fig, 0.0, bottom, AX0 - 0.3, y - bottom, xlim=(0, AX0 - 0.3), ylim=(0, y - bottom))
    h = y - bottom
    side.text(LEFT + 0.16, h - 0.05, "the dated range holds the stated release", fontsize=style.SIZE["note"],
              color=style.SECONDARY, ha="left", va="center")
    at = h - 0.13
    if "fig1.dating.holds" in values:
        k, n = values["fig1.dating.holds"].raw, values["fig1.dating.checked"].raw
        _, foot = D.units(side, LEFT + 0.16, at, ((k, "ink", f"of {n} lists in use"),) +
                          (((n - k, "open", "do not"),) if n > k else ()), columns=12, pitch=0.05, size=0.036,
                          sheet=True)
        at = foot - 0.06
    try:
        apart = [d for d in src.json(numbers.SURVEY, "validation", "disagreements") if d["kind"] == "ids"]
    except sources.Awaited:
        apart = []
    if "fig1.stated.held" in values:
        k, n = values["fig1.stated.held"].raw, values["fig1.stated.checked"].raw
        counted = apart and all(d.get("count_at_newest") is not None for d in apart)
        lacking = counted and len(apart) == n - k and \
            all(d["count_at_newest"] > max(d["count_at_stated"].values()) for d in apart)
        _, foot = D.units(side, LEFT + 0.16, at, ((k, "ink", f"of {n} deposits"), (n - k, "open", "")),
                          columns=12, pitch=0.05, size=0.036, sheet=True, key=None)
        number = side.text(LEFT + 0.16 + 12 * 0.05 + 0.16, at - 0.025, str(k), fontsize=style.SIZE["tick"],
                           fontweight="bold", color=style.INK, ha="left", va="center")
        wide = number.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi
        side.text(LEFT + 0.16 + 12 * 0.05 + 0.16 + wide + 0.035, at - 0.025, f"of {n} deposits",
                  fontsize=style.SIZE["tick"], color=style.INK, ha="left", va="center")
        if lacking:
            side.text(LEFT + 0.16, foot - 0.03, f"the {n - k} others hold gene ids that the\nstated release lacks",
                      fontsize=style.SIZE["note"], color=style.SECONDARY, ha="left", va="top", linespacing=1.18)
            foot -= 0.19
        elif apart and not counted:
            side.text(LEFT + 0.16, foot - 0.03, "awaiting: the counts at the dated band",
                      fontsize=style.SIZE["note"], color=style.SECONDARY, ha="left", va="top")
            foot -= 0.12
        at = foot - 0.05
    side.text(LEFT + 0.16, at - 0.02, "awaiting: blind, on the census; two guessers", fontsize=style.SIZE["note"],
              color=style.SECONDARY, ha="left", va="top")
    ax = place(fig, AX0, bottom + 0.085, AX1 - AX0, y - bottom - 0.3)
    ax.set_ylim(-1.35, 4.1)
    ax.spines["bottom"].set_visible(False)
    ax.tick_params(axis="x", bottom=False, labelbottom=False)
    ax.set_yticks([-0.8, 2, 4])
    ax.set_yticklabels(["0", "100", "10,000"])
    ax.spines["left"].set_bounds(-0.8, 4)
    style.quiet(ax)
    try:
        case = src.json(numbers.SURVEY, "validation", "disagreements", 0)
        row = [r for r in _series_datings(src, "mus_musculus") if r["series"] == case["series"]][0]
    except sources.Awaited as e:
        D.ground(ax, FIRST, LAST, y=-1.35, organism=None, labels="none")
        D.awaiting(ax, e.what)
        return
    low, high, stated_at = case["band_lo"], case["band_hi"], case["stated"][0]
    scale = D.ground(ax, FIRST, LAST, y=-1.35, organism=None, labels="none",
                     marked={**{r: "dated" for r in range(low, high + 1)}, stated_at: "stated"})
    D._break_mark(ax, scale.span[0], -0.4, style.SECONDARY)
    for kind, color, shape, words in (("symbols", style.EXTERNAL, "careful", "names"),
                                      ("ids", style.INK, "idtrack", "gene ids")):
        counts = {int(r): int(n) for r, n in row[f"{kind}_counts"].items()}
        releases = [r for r in range(FIRST, LAST + 1) if r in counts]
        missing = [row[f"{kind}_n"] - counts[r] for r in releases]
        D.series(ax, [scale.x(r) for r in releases], [_floor(m) for m in missing], shape, color=color, size=2.3,
                 weight="focus")
        at_ = releases.index(109)
        ax.annotate(words, (scale.x(109), _floor(missing[at_])), xytext=(0, 3.4 if kind == "symbols" else -3.4),
                    textcoords="offset points", ha="center", va="bottom" if kind == "symbols" else "top",
                    fontsize=style.SIZE["tick"], color=style.INK, annotation_clip=False)
    dated = f"dated: release {low}" if low == high else f"dated: releases {low}–{high}"
    # the band: a line at its oldest and at its newest release (one line where it is one release wide), and every
    # release of it marked on the strip
    for release, text, ha in ((low, dated, "right"), (high, None, "right"),
                              (stated_at, f"stated: release {stated_at}", "left")):
        x = scale.x(release)
        ax.plot([x, x], [-1.35, 4.1], color=style.SECONDARY, linewidth=style.LINE, zorder=1)
        if text:
            ax.annotate(text, (x, 4.1), xytext=(0, 1.2), textcoords="offset points", ha=ha, va="bottom",
                        fontsize=style.SIZE["tick"], color=style.INK, annotation_clip=False)
    ids = {int(r): int(n) for r, n in row["ids_counts"].items()}
    if ids.get(high) == row["ids_n"]:
        ax.annotate("every gene id found", (scale.x(low), -0.8), xytext=(-5, 0), textcoords="offset points",
                    ha="right", va="center", fontsize=style.SIZE["small"], color=style.SECONDARY,
                    annotation_clip=False)
    fig.text(AX0 / style.WIDTH, (y - 0.012) / HEIGHT, "identifiers not found (a mouse series)",
             fontsize=style.SIZE["note"], color=style.SECONDARY, ha="left", va="top")


# ---- e and f: one band on one release axis ----------------------------------------------------------------------


def _series_datings(src: Sources, organism: str) -> list[dict]:
    """IDTrack's dating of each pilot list of `organism`: the lists of the published half (`series_datings_<organism>`),
    then those of the series held out from the sealed twin once the fold is opened; before the opening the twin is
    awaited and the published half is drawn alone."""
    rows = src.jsonl(RECORDS + f"series_datings_{organism}.jsonl")
    try:
        rows += src.jsonl(OPENED_RECORDS + f"series_datings_{organism}_sealed.jsonl")
    except sources.Awaited:
        pass
    return rows


def _newest_by_year():
    """For each year, the newest Ensembl release published by its end (IDTrack's table of release dates)."""
    from idtrack import releases

    dates = releases.release_dates()
    return lambda year: max((r for r, d in dates.items() if d.year <= year and FIRST <= r <= LAST), default=FIRST)


def _months(release: int, deposited: str) -> int:
    """Months from a release's date to a deposit's date (`pdat`, year/month/day)."""
    from idtrack import releases

    return B.age_months(release, deposited, releases.release_dates())


def census(fig, src: Sources, ax, scale, top: float, bottom: float) -> None:
    """The releases of the deposits' gene lists by year of deposit, drawn on `ax` (its x the band's releases): one
    list per series placed at the newest release of its ids' band; in each year's row a bar at every release, as tall
    as that release's share of the year's series (solid: the deposits that state a release; open: those that state
    none). The grey ground of a row is the releases that did
    not exist by the end of that year, so that a bar's distance from it is the age of the lists. The heading stands
    at the left of the band, from `top`."""
    y = D.heading(fig, "e", src.words(
        "the median list is\n{fig1.census.age.median} months older\nthan its deposit",
        bare="public lists are years\nolder than their deposits"), LEFT, top)
    years = list(range(2018, 2027))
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
            for r in _series_datings(src, organism):
                first.setdefault(r["series"], r)  # one list per series: the first in the records' order
    except sources.Awaited as e:
        ax.text(0.5, 0.5, f"awaiting: {e.what}", transform=ax.transAxes, ha="center", va="center",
                fontsize=style.SIZE["note"], color=style.SECONDARY)
        return
    by_year: dict[int, list] = {}
    ages = []
    for series, r in first.items():
        if r.get("ids_band") and series in deposits:
            by_year.setdefault(int(deposits[series]["pdat"][:4]), []).append(r)
            age = _months(B.newest(r["ids_band"]), deposits[series]["pdat"])
            if age is not None:
                ages.append(age)
    for year, lists in by_year.items():
        solid: dict[int, int] = {}
        hollow: dict[int, int] = {}
        for r in lists:
            into = solid if states.get(r["series"], False) else hollow
            at = B.newest(r["ids_band"])
            into[at] = into.get(at, 0) + 1
        D.tally(ax, scale, row_of[year], solid, hollow, 0.88 / len(lists))
    # the age of a list, shown once: from the commonest release of a year's lists to the newest release of the year
    shown_year = max((yr for yr in by_year if scale.x(newest(yr)) + 0.5 < scale.span[1]), default=None)
    if shown_year is not None:
        releases_of = [B.newest(r["ids_band"]) for r in by_year[shown_year]]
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
        interval = f"; 95% CI {low} to {high} months"
    D.note(fig, src.words("{fig1.census.dated} series" + interval, bare="series by year of deposit"),
           LEFT + 0.16, y - 0.012)


NAME_ROOM = 13
"""The columns a name on the panel takes beside its mark."""
NAME_ROWS = 4
"""The rows under a named list that keep the room of its name, so that a name stands on no other list's line."""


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


def joined(fig, src: Sources, ax, scale, top: float) -> None:
    """The lists that data are joined to, drawn on `ax` (its x the band's releases, standing on the shelf strip):
    each list as the range of releases its identifiers fit and a page mark at the range's newest release (filled
    where its makers state one), in lanes by kind of list; the oldest list of each lane is named (the list its lane's
    "oldest" number is read from), in a room that no other list's line enters. The heading stands in one line over
    the lanes, from `top`."""
    D.heading(fig, "f", src.words(
        "what data are joined to was written up to {fig1.joined.oldest} years before the current release",
        bare="what data are joined to was written years before the current release"), LEFT, top)
    try:
        table = [r for r in src.table(JOINED, reads=("years_from_target",), status="read") if r["dated_range"]]
    except sources.Awaited as e:
        ax.text(0.5, 0.5, f"awaiting: {e.what}", transform=ax.transAxes, ha="center", va="center",
                fontsize=style.SIZE["note"], color=style.SECONDARY)
        return
    for r in table:
        r["low"], r["high"] = _range(r["dated_range"])
        r["named"] = False
    members_of = [(words, [r for r in table if r["cls"] in classes]) for words, classes in LANES]
    for _, members in members_of:  # the oldest list of each lane is named
        if members:
            max(members, key=lambda r: float(r["years_from_target"]))["named"] = True
    lanes = [(words, _pack(members)) for words, members in members_of]
    pitch, gap, least = 1.0, 0.8, 6.0
    heights = [max(len(lines) * pitch, least) for _, lines in lanes]
    total = sum(heights) + gap * (len(lanes) - 1)
    low = ax.get_ylim()[0]
    unit = (ax.get_ylim()[1] - low) / (total + 0.3)

    def at(v: float) -> float:
        return low + v * unit

    yy = total
    for (words, lines), tall in zip(lanes, heights):
        lane_top = yy
        for k, line in enumerate(lines):
            here = lane_top - (k + 0.5) * pitch
            for r in line:
                a, b = max(r["low"], FIRST), min(r["high"], LAST)
                D.span(ax, scale, a, b, at(here), color=style.MUTED, weight=0.7)
                D.mark(ax, scale.x(min(max(r["high"], FIRST), LAST)), at(here), "list",
                       r["stated_kind"] in ("stated", "pin"), 1.9)
                if r["named"]:
                    ax.annotate(_short(r["name"]), (scale.x(b), at(lane_top)), xytext=(4.5, -0.5),
                                textcoords="offset points", ha="left", va="top", fontsize=style.SIZE["small"],
                                color=style.INK, annotation_clip=False)
        yy = lane_top - tall
        middle = at((lane_top + yy) / 2)
        members = [r for line in lines for r in line]
        oldest = max(float(r["years_from_target"]) for r in members)
        for text, dx, color in ((words, -70, style.INK), (D.count(len(members)), -44, style.SECONDARY),
                                (f"{oldest:.1f}", -8, style.SECONDARY)):
            ax.annotate(text, (scale.span[0], middle), xytext=(dx, 0), textcoords="offset points", ha="right",
                        va="center", fontsize=style.SIZE["tick"], color=color, annotation_clip=False)
        yy -= gap
        if yy > -gap:
            ax.plot(scale.span, [at(yy + gap / 2)] * 2, color=style.HAIRLINE, linewidth=0.4, zorder=0)
    for text, dx in (("lists", -44), ("years before", -8)):
        ax.annotate(text, (scale.span[0], at(total)), xytext=(dx, 2.5), textcoords="offset points", ha="right",
                    va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)


def band(fig, src: Sources, top: float, bottom: float) -> None:
    """Panels e and f as one band on one release axis: the deposits' lists by year of deposit over the lists that
    data are joined to, in the same columns, on one shelf strip. The change of genome assembly runs through both
    as one seam, the releases of the earlier assembly on its tint, with the assemblies' names over the band and the
    diamond on the strip."""
    e_tall, f_tall, between = 0.36, 0.56, 0.27
    f_bottom = bottom + 0.27
    (ax_e, ax_f), scale = P.multiples(fig, AX0, f_bottom, AX1 - AX0, (e_tall, f_tall), FIRST, LAST, gap=between,
                                      ylims=((0.0, 9.05), (0.0, 1.0)))
    census(fig, src, ax_e, scale, top, bottom)
    joined(fig, src, ax_f, scale, f_bottom + f_tall + between - 0.045)
    _, before, changes = D.release_context("homo_sapiens", list(range(FIRST, LAST + 1)))
    for release, name in changes:
        edge = scale.between(release)
        for ax in (ax_e, ax_f):
            lo, hi = ax.get_ylim()
            D.tinted(ax, scale.span[0], lo, edge - scale.span[0], hi - lo, "assembly",
                     "the assemblies’ names over the band and the diamond on the strip", z=0)
            ax.plot([edge, edge], [lo, hi], color=style.HANDOFF, linewidth=style.LINE, dashes=(2.0, 1.6), zorder=1)
        D.knot(ax_f, "assembly", edge, 0.0, size=4.2)
        ax_e.annotate(before, (edge, 9.05), xytext=(-1.5, 1.2), textcoords="offset points", ha="right",
                      va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
        ax_e.annotate(name, (edge, 9.05), xytext=(1.5, 1.2), textcoords="offset points", ha="left", va="bottom",
                      fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)


# ---- a: the overview ---------------------------------------------------------------------------------------------

GEOMETRY = {"key": 0.07, "lanes": 0.17, "pitch": 0.108, "single": 0.15, "crossing": 0.18, "group_gap": 0.016,
            "strip": 0.09, "strip_gap": 0.03, "years": 0.13, "volume": 0.27, "lift": 0.06, "stamps": 0.16,
            "row": 0.064, "head": 0.115}
"""The overview's measures (inches): the key's height, the foot of the lowest lane, the lanes' pitch, the room of a
group of one lane and of an identifier of another database, the room between two groups of lanes, the height of a
row of the dating strip and the room between its rows, the room of the years under the shelf, a volume's height
and the lift of a volume drawn out, the room of the stamps between the shelf and the pages, a page's row and its
head."""
SHELF_X = (0.88, 3.88)
"""The shelf's left and right ends on the sheet (inches)."""
PAGE = {"width": 1.25, "gap": 0.4, "left": 0.04, "split": 0.725}
"""The pages' measures (inches): a page's width, the room of the join between two pages, the first page's left
edge, where a row's name begins."""


def _event_words(ax, text: str, x: float, y: float, ha: str = "left") -> None:
    ax.text(x, y, text, fontsize=style.SIZE["tick"], color=style.SECONDARY, ha=ha, va="center", zorder=8,
            bbox={"facecolor": style.PAPER, "edgecolor": "none", "pad": 0.4})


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
    strip_bases = [lanes_top + 0.06 + g["strip"] + g["strip_gap"], lanes_top + 0.06]
    board = strip_bases[0] + g["strip"] + g["years"]
    foot = board + g["volume"] + g["lift"] + g["stamps"]
    page_h = g["head"] + len(rows) * g["row"] + 0.045
    height = foot + page_h + 0.02

    # ---- the shelf
    lift = {r: g["lift"] for lst in (older, newer) for r in range(lst["low"], lst["high"] + 1)}
    at = P.Columns(D.shelf(ax, SHELF_X[0], SHELF_X[1], board, first, last, years, assemblies, height=g["volume"],
                           raised=lift, asked=last))
    x_end = at.end(last)
    for release, x in at.plates.items():
        for name, side, ha in ((assemblies[release - 1], -1, "right"), (assemblies[release], 1, "left")):
            ax.text(x + side * 0.05, board + g["volume"] + 0.065, name, fontsize=style.SIZE["small"], ha=ha,
                    va="center", color=style.SECONDARY)
        ax.plot([x, x], [g["lanes"] - 0.03, board - 0.03], color=style.HANDOFF, linewidth=style.LINE,
                dashes=(2.0, 1.6), zorder=1.5)  # the seam: one change of assembly across everything under it
    ax.text(SHELF_X[0] - 0.09, board + 0.15, "when: Ensembl’s\nreleases, each\nan edition of\nthe catalog",
            linespacing=1.12, fontsize=style.SIZE["tick"], ha="right", va="center", color=style.INK)
    ax.text(x_end + 0.07, board + 0.16, f"the release asked:\n{last}, {years[last]}", fontsize=style.SIZE["tick"],
            ha="left", va="center", color=style.INK, linespacing=1.12)

    # ---- the two pages, and how their rows join by name
    width, x1 = PAGE["width"], PAGE["left"]
    x2 = x1 + width + PAGE["gap"]
    row_of = {r["gene"]: k for k, r in enumerate(rows)}
    differ = [k for k, r in enumerate(rows) if r["older"]["name"] != r["newer"]["name"]]
    grounds = {k: (("another", "the crossing arrows of the join") if rows[k]["by_name"] == "another" else
                   ("external", "the name in bold, lost by the join")) for k in differ}
    ys: list[float] = []
    for x, lst, side in ((x1, older, "older"), (x2, newer, "newer")):
        ys = D.listing(ax, x, foot, width, f"sample {lst['sample']}", None,
                       [(r["gene"], r[side]["name"]) for r in rows], pitch=g["row"], top=g["head"],
                       split=PAGE["split"], grounds=grounds, framed=[row_of[page["gene"]]], bold=differ)
    xa, xb = x1 + width + 0.03, x2 - 0.03
    window = page["window"]
    # the join's key, in the room of the pages' own heads (how many of the rows meet is read off the marks)
    ax.text((xa + xb) / 2, ys[0] + g["row"] * 0.62, "by name", fontsize=style.SIZE["note"], ha="center",
            va="bottom", color=style.INK, fontweight="bold", zorder=6)
    D.join(ax, xa, xb, ys, [r["by_name"] for r in rows], [row_of.get(r["name_goes_to"]) for r in rows])

    # ---- each page is dated: the stamp, the volumes drawn out, and under the shelf the list dating itself
    xs = [at(r) for r in range(first, last + 1)]
    counted = [v for lst in (older, newer) for v in lst["not_found"].values() if v]
    for k, (lst, shift) in enumerate(((older, 0.12), (newer, 0.26))):
        span = f"{lst['low']}–{lst['high']}" if lst["high"] > lst["low"] else str(lst["low"])
        a_year, b_year = years[lst["low"]], years[lst["high"]]
        when = f"{a_year}–{str(b_year)[2:]}" if a_year != b_year else str(b_year)
        target = (at(lst["low"]) + at(lst["high"])) / 2
        D.stamp(ax, target + shift, foot - 0.088, f"release {span}", when, width=0.72, height=0.16, angle=-4)
        if k == 0:
            D.numeral(ax, target + shift - 0.36, foot - 0.04, 1, dx=-3.0)
        D.dating_strip(ax, xs, [lst["not_found"][str(r)] for r in range(first, last + 1)], strip_bases[k],
                       g["strip"], max(counted), 0.62 * at.centre[0], least=min(counted))
        ax.text(SHELF_X[0] - 0.09, strip_bases[k] + g["strip"] / 2, f"list {k + 1}", fontsize=style.SIZE["tick"],
                ha="right", va="center", color=style.INK)
        ax.text(x_end + 0.07, strip_bases[k] + g["strip"] / 2, f"0 of {D.count(lst['ids'])} at {span}",
                fontsize=style.SIZE["tick"], ha="left", va="center", color=style.INK)
    ax.text(SHELF_X[0] - 0.42, strip_bases[1] + g["strip"] + g["strip_gap"] / 2, "ids not\nfound\n(log)",
            fontsize=style.SIZE["small"], ha="right", va="center", color=style.SECONDARY, linespacing=1.05)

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
        for gene in grp["lanes"]:
            P.lane_of(ax, at, threads[gene], lanes[gene], first, last)
        ended: dict[str, str | None] = {}
        for read in grp["reads"]:
            end = P.follow(ax, at, read, lanes, lead=k == 0, drawn=drawn)
            ended[read["gene"]] = end
            runs = threads[read["gene"]]["versions"]
            if end is None and (read["gene"], "end") not in drawn:
                # the record ends: the ribbon runs to the id's last release, and stops
                drawn.add((read["gene"], "end"))
                stop = at.end(runs[-1][2])
                D.ribbon(ax, [at(read["read_at"]), stop], [lanes[read["gene"]]] * 2, "record", "path", z=4)
                D.knot(ax, "retirement", stop, lanes[read["gene"]], size=7.0, z=7)
                _event_words(ax, f"ends at {runs[-1][2]}: no successor recorded", stop + 0.07,
                             lanes[read["gene"]])
        for gene in grp["lanes"]:
            name_now = [nm for nm, a_, b_ in threads[gene]["names"] if a_ <= last <= b_]
            if gene in ended.values():
                answers.append((lanes[gene], name_now[0] if name_now else gene, gene))
            elif None in ended.values() and gene in ended:
                answers.append((lanes[gene], None, None))
        # the names at the rings, and the words of what happens
        named: set = set()
        for read in grp["reads"]:
            gene, x = read["gene"], at(read["read_at"])
            if (gene, read["name"]) in named:
                continue
            named.add((gene, read["name"]))
            right = read["list"] == 1 and k == 0
            if k == 0:  # the path the picture leads with: its names over the lane
                ax.text(x + (0.06 if right else -0.06), lanes[gene] + 0.07, read["name"],
                        fontsize=style.SIZE["tick"], fontweight="bold", ha="left" if right else "right",
                        va="center", color=style.INK, zorder=8)
            else:  # else on the lane, beside the ring
                ax.text(x - 0.065, lanes[gene], read["name"], fontsize=style.SIZE["tick"], ha="right",
                        va="center", color=style.INK, zorder=8,
                        bbox={"facecolor": style.PAPER, "edgecolor": "none", "pad": 0.5})
        if grp["kind"] == "two_genes":  # the name passes from the one gene to the other
            one, other = grp["lanes"][0], grp["lanes"][1]
            moved = [b_ + 1 for nm, a_, b_ in threads[one]["names"] if nm == grp["reads"][0]["name"]][0]
            x = at.step(moved)
            a_, b_ = (x - 0.13, lanes[one] - 0.03), (x - 0.02, lanes[other] + 0.042)
            ax.plot([a_[0], b_[0]], [a_[1], b_[1]], color=style.EVENT, linewidth=1.3, zorder=6,
                    solid_capstyle="butt")
            angle = math.degrees(math.atan2(b_[1] - a_[1], b_[0] - a_[0]))
            D._arrow_head(ax, D._points(ax, b_[0] + 0.014, b_[1] - 0.008), 0, 0, angle, style.EVENT, 4.2, 7)
            _event_words(ax, "passes to another gene", x - 0.1, lanes[other], ha="right")
        if grp["kind"] == "by_name":
            step = [s for s in grp["reads"][0]["steps"] if W.step_reason(s["reason"]) == "shared_identifier_in"][0]
            _event_words(ax, "an inferred link through the name", at(step["release"]) - 3.4 * at.half,
                         lanes[grp["lanes"][1]], ha="right")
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
        ax.text(label_x, ly - 0.01, f"{D.count(cross['identifiers_of_its_kind'])} such",
                fontsize=style.SIZE["small"], ha="right", va="center", color=style.SECONDARY)
        P.lane_of(ax, at, threads[gene], ly, first, last)
        x = at(cross["read_at"])
        tag_y = ly + 0.1
        # the identifier's own life: attached to the gene at these releases, in no table of the release asked
        ax.plot([at(first) - at.half, x], [tag_y, tag_y], color=style.EXTERNAL, linewidth=0.7, zorder=3,
                solid_capstyle="butt")
        D.ribbon(ax, [x, x], [ly + 0.012, tag_y], "inferred", "lane", z=5)
        D.knot(ax, "answer_external", x, tag_y, size=5.2, z=8)
        D.knot(ax, "read", x, ly, size=6.0, z=9)
        levels = [s for s in cross["steps"] if s["reason"] == "entry"]
        database = "UniProt" if "niprot" in cross["database"] else cross["database"]
        ax.text(x - 0.07, tag_y + 0.002, f"{database} {cross['identifier']}", fontsize=style.SIZE["tick"],
                ha="right", va="center", color=style.INK, zorder=8,
                bbox={"facecolor": style.PAPER, "edgecolor": "none", "pad": 0.5})
        _event_words(ax, f"attached {cross['first_release']}–{cross['last_release']}, in no table of {last}",
                     x - 0.07 - 0.74, tag_y, ha="right")
        _event_words(ax, "through its " + ("protein and transcript" if len(levels) == 3 else "record"),
                     x + 0.07, tag_y)
        for step in cross["steps"]:
            if step["reason"] == "new_version":
                D.knot(ax, "version", at.step(step["new_release"]), ly, size=6.6, z=6)
        D.ribbon(ax, [x, x_end], [ly, ly], "record", "path", z=4)
        answers.append((ly, cross["out"]["symbol"][0] if cross["out"].get("symbol") else gene, gene))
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
    bx = x2 + width + 0.1
    bw = style.WIDTH - bx - 0.06
    cx, top = D.open_volume(ax, bx, foot - 0.15, bw, page_h + 0.13)
    lx, ly = bx + 0.045, top - 0.035
    name_then = [nm for nm, a_, b_ in threads[P.base_id(rec["gene"])]["names"] if a_ <= rec["read_at"] <= b_][0]
    until = [b_ for nm, a_, b_ in threads[P.base_id(rec["gene"])]["names"] if nm == name_then][0]
    ax.text(lx, ly, f"release {rec['release']} · {years[rec['release']]}", fontsize=style.SIZE["small"],
            color=style.SECONDARY, ha="left", va="top", zorder=5)
    ax.text(lx, ly - 0.085, rec["name"], fontsize=style.SIZE["title"] + 1.0, fontweight="bold", color=style.INK,
            ha="left", va="top", zorder=5)
    ax.text(lx, ly - 0.215, f"{name_then} until release {until}", fontsize=style.SIZE["small"], color=style.INK,
            ha="left", va="top", zorder=5)
    rx = cx + 0.055
    # what the answer rests on, drawn as the ribbons themselves
    ax.text(rx, ly, "this answer rests on", fontsize=style.SIZE["tick"], color=style.SECONDARY, ha="left",
            va="top", zorder=5)
    for k, (rests, words) in enumerate((("inferred", f"the name {rec['asked']}"), ("record", "Ensembl’s record"))):
        yy = ly - 0.15 - k * 0.105
        D.ribbon(ax, [rx, rx + 0.17], [yy, yy], rests, "path", z=5)
        if rests == "record":
            D.knot(ax, "version", rx + 0.085, yy, size=6.6, z=7)
        else:
            for px in (rx, rx + 0.17):
                D.knot(ax, "inferred", px, yy, size=4.2, z=7)
        ax.text(rx + 0.225, yy, words, fontsize=style.SIZE["tick"], color=style.INK, ha="left", va="center",
                zorder=5)
    # what and where: the gene, a transcript and a protein of it, in Ensembl (the left page) and in another
    # database (the right page); one line for each: the level, then its identifier
    grid_y = ly - 0.375
    ids_x = cx - 0.04 - 0.615
    for x_, text in ((lx, "what"), (ids_x, "where: Ensembl"), (rx, "where: another database")):
        ax.text(x_, grid_y, text, fontsize=style.SIZE["small"], color=style.MUTED, ha="left",
                va="center_baseline", zorder=5, fontstyle="italic")
    ax.plot([lx, cx - 0.04], [grid_y - 0.042] * 2, color=style.HAIRLINE, linewidth=0.4, zorder=5)
    ax.plot([rx, bx + bw - 0.045], [grid_y - 0.042] * 2, color=style.HAIRLINE, linewidth=0.4, zorder=5)
    for k, level in enumerate(rec["levels"]):
        yy = grid_y - 0.1 - k * 0.092
        ax.text(lx, yy, level["level"], fontsize=style.SIZE["small"], color=style.SECONDARY, ha="left",
                va="center_baseline", zorder=5)
        ax.text(ids_x, yy, P.base_id(level["ensembl"]) if level["ensembl"] else D.NOT_JUDGED,
                fontsize=style.SIZE["small"], color=style.INK, ha="left", va="center_baseline", zorder=5)
        if level["ids"]:
            D.knot(ax, "answer_external", rx + 0.03, yy + 0.014, size=4.6)
            ax.text(rx + 0.09, yy, f"{level['database']} {level['ids'][0]}", fontsize=style.SIZE["tick"],
                    color=style.INK, ha="left", va="center_baseline", zorder=5)
    arrow_x = style.WIDTH - 0.11
    ax.annotate("", (arrow_x, foot - 0.18), (arrow_x, lead_y + 0.07),
                arrowprops={"arrowstyle": "-|>", "color": style.INK, "lw": style.LINE, "mutation_scale": 5,
                            "shrinkA": 0, "shrinkB": 0}, zorder=5)

    # ---- the four steps, standing on the things they name
    D.numeral(ax, at(older["read_at"]) + 0.14, lead_y, 2)
    D.numeral(ax, at(103), lead_y, 3)
    D.numeral(ax, arrow_x, board + 0.02, 4)
    D.carried_key(ax, 0.07, g["key"],
                  (("record", "Ensembl’s record"), ("inferred", "a name, another database’s id"),
                   ("another", "another gene"), ("assembly", "a change of assembly")),
                  (0.0, 1.2, 1.63, 0.95))
    return height


STEPS = ("date each list", "read each row there", "follow its gene", "answer, with what it rests on")
"""The method's four steps, as the overview numbers them."""


def overview(fig, src: Sources, top: float, bottom: float) -> None:
    """The overview: the releases on the shelf, two pages written at two of them, the rows followed on their lanes
    to the release asked, an identifier of another database among them, and the open record (`illustration`), on
    the two samples of panel b."""
    cases = C.load("fig1")
    y = D.heading(fig, "a", "IDTrack reads an identifier written at any release, in any database, to its gene "
                            "and out again", LEFT, top)
    y = D.note(fig, "    ".join(f"{k + 1} {text}" for k, text in enumerate(STEPS)), LEFT + 0.16, y - 0.012,
               size="tick")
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
    overview(fig, src, top=HEIGHT - 0.03, bottom=3.46)
    instance(fig, src, top=3.4, bottom=2.5, right=2.78)
    stated(fig, src, top=3.4, bottom=2.5, left=2.92)
    dates(fig, src, top=2.44, bottom=1.6)
    band(fig, src, top=1.54, bottom=0.0)
    return fig
