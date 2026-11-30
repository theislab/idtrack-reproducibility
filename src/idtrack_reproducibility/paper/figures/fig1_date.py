"""Figure 1: every gene list has a date; public data rarely state it; a whole list tells it.

Six panels on one sheet, three of them on one shelf of releases (the ground of the paper's figures), so that a list
dating itself, the deposits' lists and the lists that data are joined to are read on the same releases:

- a, the overview: the editions of the gene catalog, two pages copied from two of them, and the pages' genes
  followed to the edition asked (`overview`, `editions`; the stored cases of `paper.cases`);
- b, the instance: two samples of one public series whose gene lists are of two releases (`instance`);
- c, a list dates itself: the identifiers of one list that are not found at each release (`dates`);
- d, what deposits state (`stated`);
- e, the deposits' lists on the shelf, by year of deposit (`census`);
- f, the lists that data are joined to, on the same shelf (`joined`).

Each panel is a function of its own that takes the figure, the place of its heading and of its plot, and the
sources, so that the composition (`draw`) can change without a panel's code. Sources: the survey's records and the
dated lists of the experiment `vocabularies` (docs/experiments), read by their published paths (`paper.sources`).
"""
from __future__ import annotations

import math
from collections.abc import Sequence
from pathlib import Path

from matplotlib.patches import Circle, Rectangle

from idtrack_reproducibility.paper import cases as C
from idtrack_reproducibility.paper import numbers, sources
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources

__all__ = ["census", "dates", "draw", "editions", "instance", "joined", "overview", "stated"]

HEIGHT = 6.45
LEFT = style.MARGIN
AX0, AX1 = 2.05, 4.98
"""The shelf's column of the sheet (inches): panels c, e and f draw on it."""
FIRST, LAST = 74, 115
"""The releases the shared axis shows."""
RECORDS = "results/experiments/survey/records/"
JOINED = numbers.VOCABULARIES + "table.tsv"
ORGANISMS = ("homo_sapiens", "mus_musculus", "sus_scrofa", "macaca_mulatta")
LANES = (("resources", ("resource",)), ("gene-set collections", ("collection",)),
         ("references, atlases, pins", ("vendor_reference", "reference", "atlas", "portal_pin",
                                        "portal_release")),
         ("classifiers", ("classifier",)), ("model vocabularies", ("model", "model_dictionary", "model_table")))
"""The lanes of panel e: their words and the classes of list (the table's `cls`) each holds."""


# ---- b: the instance --------------------------------------------------------------------------------------------


def instance(fig, src: Sources, top: float, bottom: float, right: float) -> None:
    """Two samples of one series: the largest differences between the samples by name, each name's molecules in
    the one and in the other, and the same rows joined by gene id (awaited: the experiment `uc_lists`). The two
    samples are those of the overview's pages."""
    y = D.heading(fig, "b", src.words(
        "one public series, two\nreferences: {fig1.instance.same} of its {fig1.instance.top}\nlargest "
        "differences are one\ngene under two names"), LEFT, top,
        "the two samples of a, by symbol and by id")
    x0, width = LEFT + 0.16, right - LEFT - 0.3
    ax = place(fig, x0, bottom + 0.14, width, y - bottom - 0.2)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    style.quiet(ax)
    D.awaiting(ax, "the names with the largest\ndifferences (experiment uc_lists)")
    for x, text, ha in ((x0, "molecules in sample 1", "left"), (x0 + width, "in sample 2", "right")):
        fig.text(x / style.WIDTH, (bottom + 0.11) / HEIGHT, text, ha=ha, va="top", fontsize=style.SIZE["tick"],
                 color=style.INK)


# ---- c: a list dates itself -------------------------------------------------------------------------------------


def _floor(n: int) -> float:
    """The height of a count on the panel's scale: its common logarithm, and a floor under 1 for no identifier."""
    return math.log10(n) if n > 0 else -0.8


def dates(fig, src: Sources, top: float, bottom: float, left: float) -> None:
    """One deposit's list against every edition: how many of its identifiers are not found at each (gene ids in
    ink, symbols in the hue of names), with the release its deposit states and the release its identifiers tell.
    Its shelf is the one of the panels under it."""
    values = src.values.values
    held = [values[k].plain for k in ("fig1.dating.holds", "fig1.dating.checked") if k in values]
    y = D.heading(fig, "c", src.words(
        "a whole list tells its date: all {fig1.dates.ids} gene ids\nexist at release {fig1.dates.best}, not at "
        "the stated {fig1.dates.stated}"), left, top,
        "one deposit’s identifiers that are not found at each release (a mouse series);\n" +
        (f"makers’ statements lie in the dated range of {held[0]} of {held[1]} lists; " if len(held) == 2 else "") +
        "awaiting: the census, blind")
    ax = place(fig, AX0, bottom + 0.075, AX1 - AX0, y - bottom - 0.17)
    ax.set_ylim(-1.35, 4.1)
    ax.spines["bottom"].set_visible(False)
    ax.tick_params(axis="x", bottom=False, labelbottom=False)
    ax.set_yticks([-0.8, 2, 4])
    ax.set_yticklabels(["0", "100", "10,000"])
    ax.spines["left"].set_bounds(-0.8, 4)
    style.quiet(ax)
    scale = D.ground(ax, FIRST, LAST, y=-1.35, organism=None, labels="none")
    D._break_mark(ax, scale.span[0], -0.4, style.SECONDARY)
    try:
        case = src.json(numbers.SURVEY, "validation", "disagreements", 0)
        row = [r for r in src.jsonl(RECORDS + "datings_mus_musculus.jsonl") if r["series"] == case["series"]][0]
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    for kind, color, shape, words in (("symbols", style.EXTERNAL, "careful", "symbols"),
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
    best, stated_at = case["best"], case["stated"][0]
    for release, text, side in ((best, f"dated: release {best}", "right"),
                                (stated_at, f"stated: release {stated_at}", "left")):
        x = scale.x(release)
        ax.plot([x, x], [-1.35, 4.1], color=style.SECONDARY, linewidth=style.LINE, zorder=1)
        ax.annotate(text, (x, 4.1), xytext=(0, 1.2), textcoords="offset points", ha=side, va="bottom",
                    fontsize=style.SIZE["note"], color=style.INK, annotation_clip=False)
        # the edition itself, drawn out of the shelf: in ink the one the list is dated to, open the one stated
        w = 0.84
        ax.add_patch(Rectangle((x - w / 2, 0), w, 1, transform=ax.get_xaxis_transform(), zorder=4, clip_on=False,
                               facecolor="none", edgecolor="none"))
        t = D._points(ax, x, -1.35)
        unit = (ax.transData.transform((1, 0))[0] - ax.transData.transform((0, 0))[0]) * 72 / fig.dpi
        ax.add_patch(Rectangle((-w * unit / 2, -D.SPINE - 1.2), w * unit, D.SPINE + 2.4, transform=t, zorder=4,
                               clip_on=False, facecolor=style.INK if release == best else style.PAPER,
                               edgecolor=style.INK, linewidth=0.6))
    ax.annotate("every gene id found", (scale.x(best), -0.8), xytext=(-5, 0), textcoords="offset points",
                ha="right", va="center", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)


# ---- d: what deposits state -------------------------------------------------------------------------------------


def stated(fig, src: Sources, top: float, bottom: float, right: float) -> None:
    """What the sampled deposits state of their annotation, as rows of counts, and how often a stated release fits
    the list."""
    y = D.heading(fig, "d", src.words(
        "{fig1.stated.share} of public series state\n"
        "the annotation release of\n"
        "their gene list"), LEFT, top)
    values = src.values.values
    label = 0.98
    width = right - LEFT - label - 0.36
    ax = place(fig, LEFT + label, y - 0.4, width, 0.27)
    if "fig1.stated.series" not in values:
        D.awaiting(ax, "the survey's summary")
        return
    n = values["fig1.census.sampled"].raw
    a, b = values["fig1.stated.series"].raw, values["fig1.stated.assembly"].raw
    D.note(fig, "the deposit states", LEFT + 0.16, y - 0.02)
    D.rows(ax, [D.Row("a release", "list", a / n, dated=True, text=D.count(a)),
                D.Row("an assembly only", "list", b / n, dated=False, text=D.count(b)),
                D.Row("neither", "list", (n - a - b) / n, dated=False, text=D.count(n - a - b))],
           limits=(0, 0.75), columns={"value": (21, "series")}, label_width=62, axis=False)
    y2 = D.note(fig, src.words(
        "{fig1.census.sampled} sampled series, read by patterns;\n"
        "share weighted to {fig1.census.universe} series"), LEFT + 0.16, y - 0.42)
    held, checked = values["fig1.stated.held"].raw, values["fig1.stated.checked"].raw
    ax2 = place(fig, LEFT + label, y2 - 0.21, width, 0.19)
    D.rows(ax2, [D.Row("agree in", "list", held / checked, dated=True, text=f"{held} of {checked}",
                       head="a stated release, and the dated list (c)")],
           limits=(0, 1.5), columns={"value": (21, "")}, label_width=62, axis=False)


# ---- d: the deposits' lists on the release axis -----------------------------------------------------------------


def _newest_by_year():
    """For each year, the newest Ensembl release published by its end (IDTrack's table of release dates)."""
    from idtrack import releases

    dates = releases.release_dates()
    return lambda year: max((r for r, d in dates.items() if d.year <= year and FIRST <= r <= LAST), default=FIRST)


def census(fig, src: Sources, top: float, bottom: float, left: float) -> None:
    """The releases of the deposits' gene lists by year of deposit: in each year's row a bar at every release, as
    tall as that release's share of the year's series (solid: the deposits that state a release; open: those that
    state none). The grey ground of a row is the releases that did not exist by the end of that year, so that a
    bar's distance from it is the age of the lists."""
    y = D.heading(fig, "e", src.words(
        "the median list is {fig1.census.age.median} months older than its deposit"), left, top,
        "each year’s series by the release of their list; solid: the deposit states a release")
    years = list(range(2018, 2027))
    ax = place(fig, AX0, bottom + 0.27, AX1 - AX0, y - bottom - 0.36)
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
        ax.annotate(str(year), (scale.span[0], yy + 0.42), xytext=(-5, 0), textcoords="offset points", ha="right",
                    va="center", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
    ax.annotate(src.words("{fig1.census.dated} series"), (scale.span[1], len(years)), xytext=(7, 1.5),
                textcoords="offset points", ha="right",
                va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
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
        return
    by_year: dict[int, list] = {}
    for series, r in first.items():
        if r.get("ids_best") is not None and series in deposits:
            by_year.setdefault(int(deposits[series]["pdat"][:4]), []).append(r)
    for year, lists in by_year.items():
        solid: dict[int, int] = {}
        hollow: dict[int, int] = {}
        for r in lists:
            into = solid if states.get(r["series"], False) else hollow
            into[r["ids_best"]] = into.get(r["ids_best"], 0) + 1
        D.tally(ax, scale, row_of[year], solid, hollow, 0.88 / len(lists))
        ax.annotate(D.count(len(lists)), (scale.span[1], row_of[year] + 0.42), xytext=(7, 0),
                    textcoords="offset points", ha="right", va="center", fontsize=style.SIZE["small"],
                    color=style.SECONDARY, annotation_clip=False)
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


# ---- e: what data are joined to ---------------------------------------------------------------------------------

NAMED_BEFORE = 81
"""A list whose range ends before this release is named on the panel (the oldest lists in use)."""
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
    """The lists that data are joined to, each as the range of releases its identifiers fit and a mark at its best
    release, in lanes by kind of list, on the axis of panels b and d."""
    y = D.heading(fig, "f", src.words(
        "what data are joined to was written up to {fig1.joined.oldest} years before the current release"),
        LEFT, top, src.words(
        "{fig1.joined.dated} of {fig1.joined.lists} lists in use, dated by their own identifiers; line: the "
        "releases a list fits; mark: its best release, filled where its makers state one"))
    ax = place(fig, AX0, bottom + 0.27, AX1 - AX0, y - bottom - 0.43)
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
        r["named"] = r["high"] < NAMED_BEFORE
    lanes = [(words, _pack([r for r in table if r["cls"] in classes])) for words, classes in LANES]
    pitch, gap = 1.0, 1.0
    total = sum(len(lines) * pitch for _, lines in lanes) + gap * (len(lanes) - 1)
    ax.set_ylim(-1.7, total + 0.3)
    scale = D.ground(ax, FIRST, LAST, y=-1.7, organism="homo_sapiens", top=total + 0.3)
    _, _, changes = D.release_context("homo_sapiens", list(range(FIRST, LAST + 1)))
    if changes:  # the releases of the assembly before: a change of assembly away from every later list
        ax.add_patch(Rectangle((scale.span[0], -1.7), scale.between(changes[0][0]) - scale.span[0], total + 2.0,
                               facecolor=style.TINTS["handoff"], edgecolor="none", zorder=0))
    yy = total
    for words, lines in lanes:
        lane_top = yy
        for line in lines:
            yy -= pitch
            for r in line:
                low, high = max(r["low"], FIRST), min(r["high"], LAST)
                D.span(ax, scale, low, high, yy + 0.5, color=style.MUTED, weight=0.7)
                D.mark(ax, scale.x(min(max(r["best"], FIRST), LAST)), yy + 0.5, "list",
                       r["stated_kind"] in ("stated", "pin"), 2.2)
                if r["named"]:
                    ax.annotate(_short(r["name"]), (scale.x(high), yy + 0.5), xytext=(4.5, 0),
                                textcoords="offset points", ha="left", va="center", fontsize=style.SIZE["small"],
                                color=style.SECONDARY, annotation_clip=False)
        middle = (lane_top + yy) / 2
        members = [r for line in lines for r in line]
        oldest = max(float(r["years_from_115"]) for r in members)
        for text, dx, size, color in ((words, -62, "tick", style.INK),
                                      (D.count(len(members)), -36, "tick", style.SECONDARY),
                                      (f"{oldest:.1f}", -8, "tick", style.SECONDARY)):
            ax.annotate(text, (scale.span[0], middle), xytext=(dx, 0), textcoords="offset points", ha="right",
                        va="center", fontsize=style.SIZE[size], color=color, annotation_clip=False,
                        linespacing=1.05)
        yy -= gap
        if yy > -gap:
            ax.plot(scale.span, [yy + gap / 2] * 2, color=style.HAIRLINE, linewidth=0.4, zorder=0)
    for text, dx in (("lists", -36), ("oldest, years\nbefore 115", -8)):
        ax.annotate(text, (scale.span[0], total), xytext=(dx, 2), textcoords="offset points", ha="right",
                    va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False,
                    linespacing=1.05)


# ---- the sheet --------------------------------------------------------------------------------------------------


def _disc(ax, x: float, y: float, n: int) -> None:
    """A step's numeral on the drawing: a disc in ink with the number knocked out."""
    ax.add_patch(Circle((x, y), 0.052, facecolor=style.INK, edgecolor="none", zorder=9))
    ax.text(x, y - 0.002, str(n), fontsize=style.SIZE["tick"], fontweight="bold", color=style.PAPER, ha="center",
            va="center_baseline", zorder=10)


def _lane(ax, at, thread: dict, y: float, read: int | None, path: bool, bold: str | None,
          versions: bool = False, passing: Sequence[int] = ()) -> None:
    """A gene's entries through the editions, under the shelf: its thread (thin before the edition it is read at,
    heavier from there on: the path's weight with `path`), a tick of the record where its version changes, the
    diamond where the genome assembly changes, and its names over the thread, each two set against the edition
    at which the one gives way to the other, with the open square of an external name between them (none at the
    editions of `passing`, where the figure draws the name passing to another gene); the name `bold` in bold."""
    runs = thread["versions"]
    first, last = runs[0][1], runs[-1][2]
    x0, x1 = at(first) - at(0) / 2 + 0.01, at(last)
    cut = at(read) if read else x1
    ax.plot([x0, cut], [y, y], color=style.SECONDARY, linewidth=style.THREAD["context"], zorder=3,
            solid_capstyle="butt")
    if read:
        ax.plot([cut, x1], [y, y], color=style.INK, zorder=4, solid_capstyle="butt",
                linewidth=style.THREAD["path" if path else "focus"])
    for version, start, _ in runs[1:]:
        x = (at(start - 1) + at(start)) / 2
        if -start in at.plates:
            D.knot(ax, "assembly", at.plates[-start], y, size=4.6)
            continue
        D.knot(ax, "version", x, y, size=4.6)
        if versions and (read is None or start > read - 4):
            ax.text(x, y + 0.042, "." + version.split(".")[1], fontsize=style.SIZE["small"], ha="center",
                    va="bottom", color=style.SECONDARY)
    if read and path:  # what carries the entry from the edition it is read at: Ensembl's record
        ax.add_patch(Rectangle((cut, y - 0.033), x1 - cut, 0.066, facecolor=style.TINTS["history"],
                               edgecolor="none", zorder=1))
    up = -0.118 if versions else 0.045
    names = thread["names"]
    for k, (name, start, end) in enumerate(names):
        edge = (at(start - 1) + at(start)) / 2 if k else (at(end) + at(end + 1)) / 2
        ax.text(edge + (0.055 if k else -0.055), y + up, name or "no name", fontsize=style.SIZE["small"],
                ha="left" if k else "right", va="bottom", color=style.INK if name else style.MUTED, zorder=6,
                fontweight="bold" if name and name == bold else "normal",
                bbox={"facecolor": style.PAPER, "edgecolor": "none", "pad": 0.5})
        if k and start not in passing:
            D.knot(ax, "inferred", edge, y + up + 0.034, size=4.0, z=7)


def editions(ax, c: dict, height: float) -> None:
    """The overview, on a blank axis in inches `height` tall: two pages of gene lists as they were deposited, the
    shelf of the editions of the gene catalog with the editions the pages were copied from drawn out of it, the
    entries of the pages' genes through the editions under the shelf, and the edition asked lying open at the
    gene's entry. Every identifier, name, release and year is read from the stored cases (`paper.cases`)."""
    page, rows = c["page"], c["page"]["rows"]
    older, newer = page["lists"]
    first, last = c["shelf"]
    years = {int(r): ym[0] for r, ym in c["years"].items()}
    assemblies = {int(r): name for r, name in c["assemblies"].items()}
    lane_b, lane_a, lane_1, board, tall = 0.24, 0.42, 0.7, 1.01, 0.34
    foot = board + tall + 0.25
    pitch_rows, head = 0.077, 0.2
    page_h = head + len(rows) * pitch_rows + 0.06
    width, gap, x1 = 1.26, 0.46, 0.07
    x2 = x1 + width + gap
    # ---- the shelf
    lift = {r: 0.07 for lst in (older, newer) for r in range(lst["low"], lst["high"] + 1)}
    happens: dict[int, list[str]] = {}
    passes_at = {p["release"] for p in c["passes"]}
    for thread in c["threads"].values():
        for runs, meaning in ((thread["versions"], "history"), (thread["names"], "external")):
            for _, start, _ in runs[1:]:
                if assemblies.get(start) != assemblies.get(start - 1):
                    continue  # the plate between the two assemblies says it
                what = "event" if meaning == "external" and start in passes_at else meaning
                if what not in happens.setdefault(start, []):
                    happens[start].append(what)
    centre = D.shelf(ax, 0.58, 4.36, board, first, last, years, assemblies, height=tall, raised=lift, asked=last,
                     labels=happens)

    def at(release: float) -> float:
        return centre[int(release)]

    at.plates = {k: v for k, v in centre.items() if k < 0}
    for release, x in at.plates.items():
        names = assemblies[-release - 1], assemblies[-release]
        for name, side, ha in ((names[0], -1, "right"), (names[1], 1, "left")):
            ax.text(x + side * 0.045, board + tall + 0.06, name, fontsize=style.SIZE["small"], ha=ha, va="center",
                    color=style.SECONDARY)
    ax.text(0.5, board + 0.17, "Ensembl’s\ncatalog of\ngenes: each\nrelease is\nan edition", linespacing=1.1,
            fontsize=style.SIZE["note"], ha="right", va="center", color=style.INK)
    ax.text(at(last) + 0.085, board + 0.19, "the edition\nasked: here,\ntoday’s", fontsize=style.SIZE["note"],
            ha="left", va="center", color=style.INK, linespacing=1.1)
    # ---- the two pages, and how their rows join by name
    ys = [foot + page_h - head - (k + 0.5) * pitch_rows for k in range(len(rows))]
    row_of = {r["gene"]: k for k, r in enumerate(rows)}
    for x, lst, side in ((x1, older, "older"), (x2, newer, "newer")):
        D.page(ax, x, foot, width, page_h)
        ax.text(x + 0.05, foot + page_h - 0.03, f"sample {lst['sample']}", fontsize=style.SIZE["note"],
                fontweight="bold", va="top", ha="left", color=style.INK, zorder=5)
        ax.text(x + 0.05, foot + page_h - 0.105, f"{D.count(lst['rows'])} rows" +
                ("" if page["stated"]["releases"] else ", no edition stated"),
                fontsize=style.SIZE["small"], va="top", ha="left", color=style.SECONDARY, zorder=5)
        ax.plot([x + 0.04, x + width - 0.04], [foot + page_h - head + 0.012] * 2, color=style.HAIRLINE,
                linewidth=style.LINE, zorder=5)
        for k, r in enumerate(rows):
            differs = r["older"]["name"] != r["newer"]["name"]
            if differs:  # the ground of a row whose name differs: a name that changed, or that passed on
                ground = style.TINTS["event" if r["by_name"] == "another" else "external"]
                ax.add_patch(Rectangle((x + 0.012, ys[k] - pitch_rows / 2), width - 0.024, pitch_rows,
                                       facecolor=ground, edgecolor="none", zorder=4))
            if r["gene"] == page["gene"]:
                ax.add_patch(Rectangle((x + 0.012, ys[k] - pitch_rows / 2), width - 0.024, pitch_rows,
                                       facecolor="none", edgecolor=style.INK, linewidth=0.7, zorder=6))
            ax.text(x + 0.05, ys[k], r["gene"], fontsize=style.SIZE["small"], va="center_baseline", ha="left",
                    color=style.SECONDARY, zorder=5)
            ax.text(x + 0.74, ys[k], r[side]["name"], fontsize=style.SIZE["small"], va="center_baseline",
                    ha="left", color=style.INK if differs else style.SECONDARY, zorder=5,
                    fontweight="bold" if differs else "normal")
    xa, xb = x1 + width + 0.03, x2 - 0.03
    mid = (xa + xb) / 2
    met = sum(r["by_name"] == "right" for r in rows)
    ax.text(mid, foot + page_h - 0.03, f"by name\n{met} of {len(rows)} meet", fontsize=style.SIZE["small"],
            ha="center", va="top", color=style.INK, linespacing=1.05)
    for k, r in enumerate(rows):
        if r["by_name"] == "right":
            ax.plot([xa, xb], [ys[k]] * 2, color=style.SECONDARY, linewidth=style.THREAD["context"], zorder=3)
            D.knot(ax, "answer", mid, ys[k], size=4.2)
        elif r["by_name"] == "lost":
            ax.plot([xa, mid - 0.04], [ys[k]] * 2, color=style.SECONDARY, linewidth=style.THREAD["context"],
                    zorder=3)
            D.knot(ax, "none", mid, ys[k], size=4.6)
        else:
            to = ys[row_of[r["name_goes_to"]]]
            D._curve(ax, xa, ys[k], xb - 0.03, to, color=style.EVENT, lw=0.9, z=4)
            D._arrow_head(ax, D._points(ax, xb, to), 0, 0, 0, style.EVENT, 3.4, 6)
    # ---- each page is dated: the stamp, and the editions drawn out of the shelf
    for lst, shift in ((older, -0.14), (newer, 0.14)):
        span = f"{lst['low']}–{lst['high']}" if lst["high"] > lst["low"] else str(lst["low"])
        target = (at(lst["low"]) + at(lst["high"])) / 2
        D.stamp(ax, target + shift, foot - 0.055, f"edition {span}", width=0.66, height=0.15, angle=-4)
        ax.annotate("", (target, board + tall + 0.08), (target, foot - 0.13),
                    arrowprops={"arrowstyle": "-|>", "color": style.INK, "lw": style.LINE, "mutation_scale": 5,
                                "shrinkA": 0, "shrinkB": 0}, zorder=5)
    # ---- the entries of the pages' genes through the editions
    threads = c["threads"]
    gene = page["gene"]
    passed = {p["name"]: p for p in c["passes"]}
    followed = rows[row_of[c["passes"][-1]["from"]]]["older"]["name"] if c["passes"] else None
    read_a, read_b = older["high"], newer["high"]
    _lane(ax, at, threads[gene], lane_1, read_a, True, None, versions=True)
    x_end = at(last)
    words = [(lane_1, f"{gene},\nfrom either page")]
    if followed:
        one = passed[followed]
        _lane(ax, at, threads[one["from"]], lane_a, read_a, True, followed, passing=(one["release"],))
        _lane(ax, at, threads[one["to"]], lane_b, read_b, False, followed, passing=(one["release"],))
        x = (at(one["release"] - 1) + at(one["release"])) / 2
        for dx, y_from, y_to in ((-0.022, lane_a, lane_b), (0.022, lane_b, lane_a)):
            sign = 1 if y_to > y_from else -1
            ax.plot([x + dx, x + dx], [y_from + sign * 0.02, y_to - sign * 0.05], color=style.EVENT, linewidth=0.9,
                    zorder=5, solid_capstyle="butt")
            D._arrow_head(ax, D._points(ax, x + dx, y_to - sign * 0.022), 0, 0, 90 * sign, style.EVENT, 3.4, 6)
        D.knot(ax, "answer", x_end, lane_a, size=6.0, z=7)
        ax.add_patch(Rectangle((-2.2, -2.2), 4.4, 4.4, transform=D._points(ax, x_end, lane_b),
                               facecolor=style.HARM, edgecolor="none", zorder=7, clip_on=False))
        words += [(lane_a, f"{one['from']}:\nthe page’s gene"), (lane_b, f"{one['to']}:\nanother gene")]
    for release, lowest, on in ((read_a, lane_a if followed else lane_1, (lane_1, lane_a)),
                                (read_b, lane_b if followed else lane_1, (lane_1, lane_b))):
        x = at(release)
        ax.plot([x, x], [board - 0.2, lowest], color=style.EXTERNAL, linewidth=style.THREAD["focus"],
                dashes=(2.2, 1.4), zorder=2)
        for y in on if followed else (lane_1,):
            D.knot(ax, "read", x, y, size=5.6, z=7)
    D.knot(ax, "answer", x_end, lane_1, size=6.0, z=7)
    for y, text in words:
        ax.text(x_end + 0.085, y, text, fontsize=style.SIZE["small"], ha="left", va="center", color=style.INK,
                linespacing=1.08)
    ax.text(0.5, lane_1 + 0.02, "one gene,\ntwo names", fontsize=style.SIZE["note"], ha="right", va="center",
            color=style.INK, linespacing=1.1)
    if followed:
        ax.text(0.5, (lane_a + lane_b) / 2 + 0.02, "one name,\ntwo genes", fontsize=style.SIZE["note"],
                ha="right", va="center", color=style.INK, linespacing=1.1)
    # ---- the edition asked, open at the gene's entry
    bx, bw = x2 + width + 0.2, style.WIDTH - (x2 + width + 0.2) - 0.07
    cx, top = D.open_volume(ax, bx, foot + 0.02, bw, page_h - 0.05)
    entry = c["entries"][0]
    year = years[entry["release"]]
    place = c["place"]
    lx, ly = bx + 0.075, top - 0.055
    name_now = threads[gene]["names"][-1][0]
    name_then = [n for n, a, b in threads[gene]["names"] if a <= read_a <= b][0]
    for text, size, weight, color, lead in (
            (f"edition {entry['release']}, {year}", "small", "normal", style.SECONDARY, 0.11),
            (name_now, "title", "bold", style.INK, 0.125),
            (entry["gene"], "small", "normal", style.INK, 0.1),
            (f"chromosome {place['region']},", "small", "normal", style.SECONDARY, 0.078),
            (f"{place['start']:,} to", "small", "normal", style.SECONDARY, 0.078),
            (f"{place['end']:,}", "small", "normal", style.SECONDARY, 0.11),
            (f"{name_then} until edition {threads[gene]['names'][0][2]}", "small", "normal", style.INK, 0.08)):
        ax.text(lx, ly, text, fontsize=style.SIZE[size], fontweight=weight, color=color, ha="left", va="top",
                zorder=5)
        ly -= lead
    rx, ry = cx + 0.07, top - 0.055
    ax.text(rx, ry, "its records elsewhere", fontsize=style.SIZE["small"], color=style.SECONDARY, ha="left",
            va="top", zorder=5)
    ry -= 0.125
    for database, ids in entry["ids"].items():
        if database == "symbol" or not ids:
            continue
        D.knot(ax, "answer_external", rx + 0.03, ry, size=4.6)
        ax.text(rx + 0.09, ry, f"{database} {ids[0]}", fontsize=style.SIZE["small"], color=style.INK, ha="left",
                va="center_baseline", zorder=5)
        ry -= 0.08
    ry -= 0.035
    ax.text(rx, ry, "this answer rests on", fontsize=style.SIZE["small"], color=style.SECONDARY, ha="left",
            va="center_baseline", zorder=5)
    recorded = sum(1 for s in c["path"]["steps"] if s["kind"] == "history")
    ry -= 0.12
    D.glyph(ax, "inferred", rx + 0.07, ry, size=3.4, width=11)
    ax.text(rx + 0.19, ry, f"a name, read at\nedition {c['path']['read_at']}", fontsize=style.SIZE["small"],
            color=style.INK, ha="left", va="center", linespacing=1.05, zorder=5)
    ry -= 0.155
    D.glyph(ax, "version", rx + 0.07, ry, size=4.6, width=11)
    ax.text(rx + 0.19, ry, f"{recorded} new versions in\nEnsembl’s record", fontsize=style.SIZE["small"],
            color=style.INK, ha="left", va="center", linespacing=1.05, zorder=5)
    ax.annotate("", (x_end, foot + 0.005), (x_end, board + tall + 0.05),
                arrowprops={"arrowstyle": "-|>", "color": style.INK, "lw": style.LINE, "mutation_scale": 5,
                            "shrinkA": 0, "shrinkB": 0}, zorder=5)
    # ---- the four steps, and what an answer rests on
    _disc(ax, (at(older["low"]) + at(older["high"])) / 2 - 0.56, foot - 0.07, 1)
    _disc(ax, at(read_a) - 0.12, lane_1, 2)
    _disc(ax, at(105), lane_1, 3)
    _disc(ax, x_end + 0.1, foot - 0.07, 4)
    ax.text(0.07, 0.06, "an answer rests on", fontsize=style.SIZE["note"], fontweight="bold", ha="left",
            va="center", color=style.INK)
    for x, kind, text in ((1.04, "version", "Ensembl’s record"), (1.87, "inferred", "an inference through a name"),
                          (3.04, "assembly", "a change of assembly"),
                          (3.97, "swap", "a name passed to another gene")):
        D.glyph(ax, kind, x, 0.06, size=3.8, width=12)
        ax.text(x + 0.12, 0.06, text, fontsize=style.SIZE["small"], ha="left", va="center", color=style.INK)


STEPS = ("date each list by its own identifiers", "open that edition", "follow each entry through the later "
         "editions", "answer, with what it rests on")
"""The method's four steps, as the overview numbers them."""


def overview(fig, src: Sources, top: float, bottom: float) -> None:
    """The overview: the editions of the gene catalog, two pages copied from two of them, and one gene followed
    from its page to the edition asked (`editions`), on the two samples of panel b."""
    cases = C.load()
    note = "   ".join(f"{k + 1}  {text}" for k, text in enumerate(STEPS))
    if cases:
        page = cases["page"]
        lines = [r["older"]["line"] for r in page["rows"]]
        states = ", ".join(page["stated"]["assemblies"]) or "no assembly"
        by_id = sum(r["by_id"] == "right" for r in page["rows"])
        note += (f"\ntwo samples of series {page['series']} (its deposit states {states}, no release); rows "
                 f"{D.count(lines[0])} to {D.count(lines[-1])} of the older list; by gene id {by_id} of "
                 f"{len(lines)} meet")
    y = D.heading(fig, "a", "every gene list has a date: IDTrack dates a list and reads each identifier at that "
                            "date", LEFT, top, note)
    ax = blank(fig, 0.0, bottom, style.WIDTH, y - bottom, xlim=(0, style.WIDTH), ylim=(0, y - bottom))
    if cases is None:
        D.awaiting(ax, "the cases of the illustrations (idtrack-repro paper cases)", frame=False)
        return
    editions(ax, cases, y - bottom)


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    overview(fig, src, top=HEIGHT - 0.03, bottom=3.62)
    instance(fig, src, top=3.58, bottom=2.62, right=1.82)
    dates(fig, src, top=3.58, bottom=2.62, left=1.86)
    stated(fig, src, top=2.58, bottom=1.4, right=1.72)
    census(fig, src, top=2.58, bottom=1.4, left=1.74)
    joined(fig, src, top=1.36, bottom=0.0)
    return fig
