"""Figure 1: every gene list has a date; public data rarely state it; a whole list tells it.

Five panels on one sheet, three of them on one release axis (the ground of the paper's figures), so that a list
dating itself, the deposits' lists and the lists that data are joined to are read on the same releases:

- a, the instance: two samples of one public series whose gene lists are of two releases (`instance`);
- b, a list dates itself: the identifiers of one list that are not found at each release (`dates`);
- c, what deposits state (`stated`);
- d, the deposits' lists on the release axis, by year of deposit (`census`);
- e, the lists that data are joined to, on the same axis (`joined`).

Each panel is a function of its own that takes the figure, the place of its heading and of its plot, and the
sources, so that the composition (`draw`) can change without a panel's code. Sources: the survey's records and the
dated lists of the experiment `vocabularies` (docs/experiments), read by their published paths (`paper.sources`).
"""
from __future__ import annotations

import math
from pathlib import Path

from matplotlib.patches import Rectangle

from idtrack_reproducibility.paper import numbers, sources
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources

__all__ = ["census", "dates", "draw", "instance", "joined", "overview", "stated"]

HEIGHT = 6.45
LEFT = style.MARGIN
AX0, AX1 = 2.05, 4.98
"""The release axis's column of the sheet (inches): panels b, d and e draw on it."""
FIRST, LAST = 74, 115
"""The releases the shared axis shows."""
RECORDS = "results/experiments/survey/records/"
JOINED = numbers.VOCABULARIES + "table.tsv"
ORGANISMS = ("homo_sapiens", "mus_musculus", "sus_scrofa", "macaca_mulatta")
LANES = (("resources", ("resource",)), ("gene-set collections", ("collection",)),
         ("references, atlases\nand portals' pins", ("vendor_reference", "reference", "atlas", "portal_pin",
                                                    "portal_release")),
         ("classifiers", ("classifier",)), ("model vocabularies", ("model", "model_dictionary", "model_table")))
"""The lanes of panel e: their words and the classes of list (the table's `cls`) each holds."""


# ---- a: the instance --------------------------------------------------------------------------------------------


def instance(fig, src: Sources, top: float, bottom: float) -> None:
    """Two samples of one series: their two gene lists on the release axis (from the survey's datings), and the
    largest differences between the samples by name, each name's molecules in the one and in the other (awaited:
    the experiment `uc_lists`)."""
    try:
        pair = src.json(numbers.SURVEY, "dating", "within_series", "disagreeing", 0)
    except sources.Awaited:
        pair = None
    y = D.heading(fig, "b", src.words(
        "one public series, two references: {fig1.instance.same} of its {fig1.instance.top} largest differences "
        "are one gene under two names"), LEFT, top,
        (f"series {pair['series']}: " if pair else "") + "two samples joined by symbol, and the same two joined by "
        "gene id; their lists are dated by their gene ids (c)")
    # the mirror: each name's molecules in sample 1 (to the left) and in sample 2 (to the right)
    plot_bottom, plot_top = bottom + 0.2, y - 0.1
    x0, half = LEFT + 0.5, 1.7
    names = style.WIDTH - 0.12 - x0 - 2 * half
    left = place(fig, x0, plot_bottom, half, plot_top - plot_bottom)
    right = place(fig, x0 + half + names, plot_bottom, half, plot_top - plot_bottom)
    for ax, label, flip in ((left, "molecules in sample 1", True), (right, "molecules in sample 2", False)):
        ax.set_xlim((1, 0) if flip else (0, 1))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
        ax.set_xlabel(label)
        style.quiet(ax)
    fig.text((x0 + half + names / 2) / style.WIDTH, (plot_top + 0.02) / HEIGHT, "name in each list",
             ha="center", va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY)
    fig.text((x0 + half + names / 2) / style.WIDTH, ((plot_top + plot_bottom) / 2 - 0.03) / HEIGHT,
             "the names with the largest\ndifferences, one row each", ha="center",
             va="center", fontsize=style.SIZE["small"], color=style.MUTED, linespacing=1.12)
    D.awaiting(left, "each name’s molecules in the two samples\n(experiment uc_lists)")
    D.awaiting(right, "the same rows, joined by gene id\n(experiment uc_lists)")


# ---- b: a list dates itself -------------------------------------------------------------------------------------


def _floor(n: int) -> float:
    """The height of a count on the panel's scale: its common logarithm, and a floor under 1 for no identifier."""
    return math.log10(n) if n > 0 else -0.8


def dates(fig, src: Sources, top: float, bottom: float) -> None:
    """One deposit's list against every release: how many of its identifiers are not found at each (gene ids in ink,
    symbols in the hue of names), with the release its deposit states and the release its identifiers tell; beside
    it, how often the dated range holds a release that the list's makers state."""
    y = D.heading(fig, "c", src.words(
        "a whole list tells its date:\n"
        "all {fig1.dates.ids} gene ids exist at\n"
        "release {fig1.dates.best}, not at the stated {fig1.dates.stated}"), LEFT, top)
    values = src.values.values
    # the validation of dating, as rows
    y = D.note(fig, "its dated range holds a stated release for", LEFT + 0.16, y - 0.03)
    rows_ax = place(fig, LEFT + 1.12, y - 0.4, 0.16, 0.33)
    held = [values[k].raw for k in ("fig1.dating.holds", "fig1.dating.checked") if k in values]
    D.rows(rows_ax, [
        D.Row("makers’ statements", "list", held[0] / held[1] if len(held) == 2 else None, dated=True,
              text=f"{held[0]} of {held[1]}" if len(held) == 2 else "awaiting"),
        D.Row("census series, blind", "list", None, dated=True, text="awaiting"),
        D.Row("two release guessers", "other", None, text="awaiting")],
        limits=(0, 1), columns={"value": (27, "")}, label_width=78, axis=False)
    # the profile
    ax = place(fig, AX0, bottom + 0.27, AX1 - AX0, top - bottom - 0.49)
    ax.set_ylim(-1.35, 4.1)
    ax.spines["bottom"].set_visible(False)
    ax.tick_params(axis="x", bottom=False, labelbottom=False)
    ax.set_yticks([-0.8, 0, 2, 4])
    ax.set_yticklabels(["0", "1", "100", "10,000"])
    ax.spines["left"].set_bounds(-0.8, 4)
    style.quiet(ax)
    scale = D.ground(ax, FIRST, LAST, y=-1.35, organism=None)
    D._break_mark(ax, scale.span[0], -0.4, style.SECONDARY)
    ax.annotate("identifiers of one deposit’s list that are not found at each release (a mouse series)",
                (scale.span[0], 4.1), xytext=(-22, 11), textcoords="offset points", ha="left", va="bottom",
                fontsize=style.SIZE["label"], color=style.INK, annotation_clip=False)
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
        at = releases.index(112)
        ax.annotate(words, (scale.x(112), _floor(missing[at])), xytext=(0, 3.5 if kind == "symbols" else -3.5),
                    textcoords="offset points", ha="center", va="bottom" if kind == "symbols" else "top",
                    fontsize=style.SIZE["tick"], color=style.INK, annotation_clip=False)
    best, stated_at = case["best"], case["stated"][0]
    for release, text, side in ((best, f"dated: release {best}", "right"),
                                (stated_at, f"stated: release {stated_at}", "left")):
        x = scale.x(release)
        ax.plot([x, x], [-1.35, 4.1], color=style.SECONDARY, linewidth=style.LINE, zorder=1)
        ax.annotate(text, (x, 4.1), xytext=(0, 1.2), textcoords="offset points", ha=side, va="bottom",
                    fontsize=style.SIZE["note"], color=style.INK, annotation_clip=False)
    ax.annotate("every gene id found", (scale.x(best), -0.8), xytext=(-5, 0), textcoords="offset points",
                ha="right", va="center", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)


# ---- c: what deposits state -------------------------------------------------------------------------------------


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
    ax = place(fig, LEFT + label, y - 0.5, width, 0.38)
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
        "share weighted to {fig1.census.universe} series"), LEFT + 0.16, y - 0.54)
    held, checked = values["fig1.stated.held"].raw, values["fig1.stated.checked"].raw
    y3 = D.note(fig, "a stated release, and the dated list (c)", LEFT + 0.16, y2 - 0.04)
    ax2 = place(fig, LEFT + label, y3 - 0.17, width, 0.13)
    D.rows(ax2, [D.Row("agree in", "list", held / checked, dated=True, text=f"{held} of {checked}")],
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
        src.words("the series of each year by the release of their list ({fig1.census.dated} of "
                  "{fig1.census.sampled} sampled hold gene ids);\nsolid: the deposit states a release; open: "
                  "it states none; awaiting: the census"))
    years = list(range(2018, 2027))
    ax = place(fig, AX0, bottom + 0.27, AX1 - AX0, y - bottom - 0.33)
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
    ax.annotate("series", (scale.span[1], len(years)), xytext=(7, 1.5), textcoords="offset points", ha="right",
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
                    textcoords="offset points", ha="right", va="center", fontsize=style.SIZE["tick"],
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
        if r["named"]:
            if k + 1 == len(out):
                out.append([])
            out[k + 1].append({"until": r["until"], "phantom": True})
    return [[r for r in line if not r.get("phantom")] for line in out]


def joined(fig, src: Sources, top: float, bottom: float) -> None:
    """The lists that data are joined to, each as the range of releases its identifiers fit and a mark at its best
    release, in lanes by kind of list, on the axis of panels b and d."""
    y = D.heading(fig, "f", src.words(
        "what data are joined to was written up to {fig1.joined.oldest} years before the current release"),
        LEFT, top, src.words(
        "{fig1.joined.dated} of {fig1.joined.lists} lists in use, dated by their own identifiers; line: the "
        "releases a list fits; mark: its best release, filled where its makers state one"))
    ax = place(fig, AX0, bottom + 0.27, AX1 - AX0, y - bottom - 0.45)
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
    yy = total
    for words, lines in lanes:
        lane_top = yy
        for line in lines:
            yy -= pitch
            for r in line:
                low, high = max(r["low"], FIRST), min(r["high"], LAST)
                D.span(ax, scale, low, high, yy + 0.5, color=style.MUTED, weight=0.7)
                D.mark(ax, scale.x(min(max(r["best"], FIRST), LAST)), yy + 0.5, "list",
                       r["stated_kind"] in ("stated", "pin"), 2.6)
                if r["named"]:
                    ax.annotate(_short(r["name"]), (scale.x(high), yy + 0.5), xytext=(4.5, 0),
                                textcoords="offset points", ha="left", va="center", fontsize=style.SIZE["small"],
                                color=style.SECONDARY, annotation_clip=False)
        middle = (lane_top + yy) / 2
        members = [r for line in lines for r in line]
        oldest = max(float(r["years_from_115"]) for r in members)
        for text, dx, size, color in ((words, -62, "label", style.INK),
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


def overview(fig, src: Sources, top: float, bottom: float) -> None:
    """The overview: the space an identifier lives in and a path through it (`draw.space`), its two lists at the
    releases that the survey dates the two samples of panel b to."""
    y = D.heading(fig, "a", "every gene list has a date: IDTrack dates a list and reads each identifier at that "
                            "date", LEFT, top,
                  "the space an identifier lives in, and a path through it (a schematic); the two lists stand at "
                  "the releases of the two samples of b")
    ax = blank(fig, 0.0, bottom, style.WIDTH, y - bottom, xlim=(0, style.WIDTH), ylim=(0, y - bottom))
    try:
        pair = src.json(numbers.SURVEY, "dating", "within_series", "disagreeing", 0)
        lists = tuple((low, high) for _, low, high in (pair["lists"][0], pair["lists"][2]))
    except sources.Awaited:
        lists = ((84, 84), (93, 93))
    D.space(ax, lists=lists)


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    overview(fig, src, top=HEIGHT - 0.03, bottom=4.74)
    instance(fig, src, top=4.7, bottom=3.95)
    dates(fig, src, top=3.91, bottom=3.03)
    stated(fig, src, top=2.99, bottom=1.63, right=1.72)
    census(fig, src, top=2.99, bottom=1.63, left=1.74)
    joined(fig, src, top=1.59, bottom=0.0)
    return fig
