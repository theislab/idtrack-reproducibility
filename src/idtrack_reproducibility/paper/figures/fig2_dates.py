"""Figure 2: the dates of public data. The gene lists of public single-cell data are years older than their
deposits, older with every year, and their release is rarely stated.

Six panels on one sheet:

- a, from a release to a deposit (`journey`): a drawn time line from an Ensembl release, through the vendor's
  packaged references made from releases and an experiment counted on one, to the submission and the first public
  date, with the census's medians drawn as spans under it; at the right the real case, the deposit of Figure 1c
  seen whole: it states one release, its list dates itself to another, and the packaged reference is, id for id,
  that list;
- b, what deposits give of their release, as read (`stated`): every series of the universe as a unit chart, one mark
  for a fixed number of series, in three groups (state the release, name a reference from which it follows, give no
  means to know it), each with its share of the series, rows of the table of analyses made after the opening;
- c, the age of the lists by year of deposit (`census`): for each year a row of the releases its series' lists date
  to, the newest release of each year as a stepped line, and the median age at submission as a bar beside the row;
  the year in which the median fell is marked at the reference its lists moved to;
- d, how narrowly a whole list dates (`widths`): the widths of the dated ranges, on a logarithmic count;
- e, statements against lists (`statements`): the stated releases a series' own list contradicts, the shared
  reference that settles them, series that mix releases and series deposited with symbols alone;
- f, the lists that data are joined to (`joined`): each list as its range of releases, one row a list in order of
  date, the oldest of each kind named.

Each panel is a function that takes the figure, the sources and the panel's place, so that the composition (`draw`)
can change without a panel's code. Sources: the census of the experiment `survey` (its analysis and its table of
dated series) and the dated lists of the experiment `vocabularies` (docs/experiments), read by their published
paths (`paper.sources`). The dating these panels draw is the dating by overlap, the census's instrument; no panel
reads an outcome of IDTrack.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from pathlib import Path

from matplotlib.patches import FancyArrowPatch, Rectangle

from idtrack_reproducibility.paper import numbers, sources
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.ed3_dating import LABELS, ORGANISM_WORDS
from idtrack_reproducibility.paper.figures.panels import Sources
from idtrack_reproducibility.paper.keys import dating as K
from idtrack_reproducibility.target import TARGET

__all__ = ["HEADLINE", "HEIGHT", "census", "draw", "journey", "joined", "stated", "statements", "widths"]

HEIGHT = 5.60
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
HEADLINE = ("The gene lists of public single-cell data are years older than their deposits, older with every year, "
            "and their release is rarely stated.")
LEFT = style.MARGIN
SERIES_TABLE = numbers.published("survey", "records/census/figure1_series.tsv")
"""Every series dated by overlap, one row per series and organism: its first public date, its release, its band."""
PILOT_DATINGS = numbers.published("survey", "records/series_datings_{organism}.jsonl")
"""The lists of the survey's pilot of the open half with their counts at every release: where the stated case's
list is drawn dating itself."""
LANES = (("references and resources", ("resource", "vendor_reference", "reference", "atlas", "portal_pin",
                                       "portal_release")),
         ("gene sets and classifiers", ("collection", "classifier")),
         ("model vocabularies", ("model", "model_dictionary", "model_table")))
"""The kinds of list of panel f: their words and the classes of list (the table's `cls`) each holds. The panel names
the oldest list of each kind."""
MIXED_KEY = "vocabularies.mixed_ids"
"""The key whose row of `dating/overlap.tsv` panel f draws as two spans joined by a hairline: the vocabulary whose
identifiers fit no single release. The figure takes the row from the key's own source, so that it names no list."""
PER_MARK = 100
"""Series per mark of panel b's unit chart."""
AFTER_YEAR = "after.survey.age_by_year.{year}"
"""The row of the table of analyses made after the opening that holds one year's median age, where the table has
one: panel c marks that year's number."""
SAME_CASE = "the deposit of Fig. 1c, whole"
"""Panel a's real case is the deposit whose list Figure 1c dates (the keys' `CASE`): said once, under the case."""


def _release_dates():
    from idtrack import releases

    return releases.release_dates()


def _arrow(ax, a: tuple[float, float], b: tuple[float, float], color: str = style.SECONDARY) -> None:
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=4.5, color=color, linewidth=style.LINE,
                                 shrinkA=0, shrinkB=0, zorder=5))


def _text(ax, x: float, y: float, text: str, size: str = "small", color: str = style.SECONDARY, **kw):
    kw.setdefault("ha", "left")
    kw.setdefault("va", "center")
    return ax.text(x, y, text, fontsize=style.SIZE[size], color=color, linespacing=1.12, **kw)


# ---- a: from a release to a deposit ----------------------------------------------------------------------------


def _case(src: Sources) -> tuple[dict, dict, dict | None, dict]:
    """The stated case (the keys' `CASE`): its record of the census's checks against stated releases, its list's
    counts at every release (the pilot's dating of the open half, which holds the same list), the packaged
    reference that is its list id for id (the one packaged reference of its organism and band with as many genes
    as the list has ids; None where not exactly one), and its row of the table of dated series."""
    record = [r for r in src.json(K.CENSUS, "validation_overlap", "disagreements")
              if all(r.get(k) == v for k, v in K.CASE.items())]
    if len(record) != 1:
        raise ValueError(f"the stated case {K.CASE} is not one record of the census's checks")
    record = record[0]
    rows = [r for r in src.jsonl(PILOT_DATINGS.replace("{organism}", record["organism"]))
            if r["series"] == record["series"] and r["list"] == record["list"]]
    if len(rows) != 1 or rows[0]["ids_n"] != record["counts"]["ids"]["n"]:
        raise ValueError("the stated case's list is not one list of the pilot's dating with the census's ids")
    band = [record["band_lo"], record["band_hi"]]
    same = [p for p in src.json(K.CENSUS, "front", "packaged_references", "top")
            if p["organism"] == record["organism"] and p["band"] == band and p["genes"] == record["counts"]["ids"]["n"]]
    series = [r for r in src.table(SERIES_TABLE, series=record["series"]) if r["organism"] == record["organism"]]
    return record, rows[0], same[0] if len(same) == 1 else None, series[0]


def journey(fig, src: Sources, top: float, bottom: float) -> None:
    """From a release to a deposit, drawn: an Ensembl release as a volume, the vendor's packaged references made
    from releases (the largest, each as wide as the series that carry it), an experiment counted on one, its
    submission and its first public date, on one time line in months from the release. Under the line the census's
    medians as spans from the release: to the submission, to the first public date, and (thin) the same for series
    on the vendor's newest packaged reference of their day, which is measured to the first public date. At the
    right the real case: a deposit that states one release, its list dating itself to another, and the packaged
    reference that is its list id for id."""
    h = top - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, h, xlim=(0, style.WIDTH), ylim=(0, h))
    D.heading(fig, "a", src.words("a list is a median of {valc:survey.age_median_months} months old when "
                                  "submitted, {survey.age_public_months} when public",
                                  bare="a list is years old when submitted, and older when public"), LEFT,
              top + 0.012)
    v = src.values.values
    to_sub = v["survey.age_median_months"].raw[0]
    to_public = v["survey.age_public_months"].raw
    newest = v["survey.age_newest_reference_months"].raw[0]
    x0, per, end = 0.42, 0.032, 72  # month 0, inches a month, the line's last month

    def at(months: float) -> float:
        return x0 + months * per

    # ---- the time line, in months from the release
    axis_y = 0.565
    ax.plot([at(0), at(end)], [axis_y, axis_y], color=style.SECONDARY, linewidth=style.LINE, zorder=3)
    for m in range(0, end + 1, 12):
        ax.plot([at(m), at(m)], [axis_y, axis_y - 0.025], color=style.SECONDARY, linewidth=style.LINE, zorder=3)
        _text(ax, at(m), axis_y - 0.035, f"{m} months" if m == end else str(m), "small",
              ha="left" if m == end else "center", va="top")
    # ---- the medians, as spans from the release
    spans = ((to_sub, 0.39, 2.6, style.INK, src.words("{valc:survey.age_median_months} months to the submission")),
             (to_public, 0.27, 2.6, style.MUTED, src.words("{survey.age_public_months} to the first public date")),
             (newest, 0.15, 0.9, style.SECONDARY,
              src.words("{valc:survey.age_newest_reference_months} on the vendor’s newest packaged reference\n"
                        "of the day, to the first public date")))
    for months, y, weight, color, words in spans:
        ax.plot([at(0), at(months)], [y, y], color=color, linewidth=weight, solid_capstyle="butt", zorder=4)
        ax.plot([at(months)] * 2, [y - 0.035, y + 0.035], color=color, linewidth=style.LINE, zorder=4)
        two = "\n" in words
        _text(ax, at(months) + 0.04, y + (0.04 if two else 0.0), words, "small", color=style.INK,
              va="top" if two else "center")
    _text(ax, at(0) - 0.06, 0.27, "median\nfrom the\nrelease", "small", ha="right")

    # ---- the objects, on the line
    row, tall = 0.95, 0.2  # the foot of the objects and their height
    cap = 0.9  # the top of the captions
    # an Ensembl release: a volume drawn out of a few on a board
    for k, dx in enumerate((-0.1, -0.06, -0.02, 0.02, 0.06)):
        raised = k == 2
        D.volume(ax, at(0) + dx - 0.018, row + (0.04 if raised else 0.0), 0.036, tall, None,
                 fill=style.INK if raised else style.SPINES[k % 2], edge=style.INK if raised else style.SECONDARY)
    ax.add_patch(Rectangle((at(0) - 0.13, row - 0.015), 0.26, 0.015, facecolor=style.SPINES[1],
                           edgecolor=style.SECONDARY, linewidth=style.LINE, zorder=2))
    ax.plot([at(0)] * 2, [axis_y, cap - 0.17], color=style.SECONDARY, linewidth=style.LINE, dashes=(1.0, 1.4),
            zorder=2)
    _text(ax, at(0), cap, "an Ensembl\nrelease", "small", color=style.INK, ha="center", va="top")
    # the vendor's packaged references: the largest, each as wide as the series that carry it
    top_refs = src.json(K.CENSUS, "front", "packaged_references", "top")[:6]
    most = max(p["series"] for p in top_refs)
    left = at(0) + 0.42
    x = left
    for k, p in enumerate(top_refs):
        w = 0.15 * p["series"] / most
        D.volume(ax, x, row, w, tall, str(p["band"][-1]) if w > 0.045 else None, fill=style.SPINES[k % 2])
        x += w + 0.012
    ax.add_patch(Rectangle((left - 0.02, row - 0.015), x - left + 0.033, 0.015, facecolor=style.SPINES[1],
                           edgecolor=style.SECONDARY, linewidth=style.LINE, zorder=2))
    organisms = list(dict.fromkeys(ORGANISM_WORDS.get(p["organism"], "") for p in top_refs))
    both = f"({', '.join(organisms)}); " if len(organisms) > 1 and all(organisms) else ""
    _text(ax, (left + x) / 2, cap, "the vendor’s packaged\nreferences, each by the\nrelease it is made from\n"
          f"{both}width: series", "small", color=style.INK, ha="center", va="top")
    _arrow(ax, (at(0) + 0.15, row + tall / 2), (left - 0.04, row + tall / 2))
    # an experiment counted on one: a page
    px = x + 0.47
    _arrow(ax, (x + 0.04, row + tall / 2), (px - 0.13, row + tall / 2))
    D.page(ax, px - 0.09, row - 0.01, 0.18, tall + 0.02, corner=0.05)
    for k in range(4):
        ax.plot([px - 0.06, px - 0.06 + (0.09, 0.12, 0.07, 0.1)[k]], [row + tall - 0.05 - k * 0.04] * 2,
                color=style.MUTED, linewidth=0.6, zorder=4)
    _text(ax, px, cap, "an experiment\ncounted on one", "small", color=style.INK, ha="center", va="top")
    # its submission and its first public date, where the medians put them
    for months in (to_sub, to_public):
        ax.plot([at(months)] * 2, [axis_y, row + 0.02], color=style.SECONDARY, linewidth=style.LINE,
                dashes=(1.0, 1.4), zorder=2)
    D.stamp(ax, at(to_sub) + 0.17, row + 0.13, "submitted", width=0.6, height=0.155, angle=0)
    D.stamp(ax, at(to_public) + 0.12, row - 0.055, "public", width=0.44, height=0.155, angle=0)

    # ---- the real case
    try:
        record, dating, package, series = _case(src)
    except (sources.Awaited, ValueError) as e:
        _text(ax, 3.7, h / 2, f"awaiting: the stated case ({e})", "note")
        return
    years = {r: d.year for r, d in _release_dates().items()}
    cx, cw = 3.56, 0.62
    D.page(ax, cx, 0.62, cw, 0.6, corner=0.07)
    _text(ax, cx + 0.05, 1.145, record["series"], "tick", color=style.INK, fontweight="bold")
    organism = record["organism"].replace("_", " ").capitalize()
    _text(ax, cx + 0.05, 1.05, organism, "small", fontstyle="italic")
    _text(ax, cx + 0.05, 0.96, f"public {series['pdat'][:7]}", "small")
    for k in range(2):
        ax.plot([cx + 0.05, cx + 0.05 + (0.4, 0.32)[k]], [0.91 - k * 0.05] * 2, color=style.MUTED,
                linewidth=0.6, zorder=4)
    D.stamp(ax, cx + 0.31, 0.7, src.words("release {fig1.dates.stated}"), "stated", width=0.6, height=0.21,
            angle=0)
    # its list dating itself, under the page
    shown = list(range(record["band_hi"] - 7, record["band_hi"] + 8))
    counts = {int(r): int(n) for r, n in dating["ids_counts"].items()}
    missing = [dating["ids_n"] - counts[r] for r in shown]
    pitch = cw / len(shown)
    xs = [cx + (k + 0.5) * pitch for k in range(len(shown))]
    base, strip = 0.4, 0.12
    D.dating_strip(ax, xs, missing, base, strip, max(missing), 0.7 * pitch)
    sx = xs[shown.index(record["stated"])]
    ax.plot([sx, sx], [base - 0.01, base + strip + 0.02], color=style.INK, linewidth=style.LINE,
            dashes=(1.0, 1.2), zorder=5)
    for release in (record["band_hi"], record["stated"]):
        _text(ax, xs[shown.index(release)], base - 0.03, str(release), "small", color=style.INK, ha="center",
              va="top", fontweight="bold" if release == record["band_hi"] else "normal")
    D.axis_title(ax, cx - 0.04, base + strip / 2, "ids not\nfound (log)", ha="right", va="center", linespacing=1.12)
    _text(ax, cx + cw + 0.07, base + strip / 2 + 0.01,
          src.words("every id found at {survey.case_best};\n{survey.case_fewer} missing at the\nstated "
                    "{fig1.dates.stated}"), "small", color=style.INK)
    _text(ax, cx, 0.12, SAME_CASE, "small")
    # the packaged reference that is the list, id for id
    if package is not None:
        vx = cx + cw + 0.17
        _text(ax, vx - 0.08, 0.92, "=", "title", color=style.INK, ha="center")
        D.volume(ax, vx, 0.64, 0.075, 0.54, str(package["band"][-1]), fill=style.INK, edge=style.INK,
                 text=style.PAPER, bold=True)
        name = package["named_by_deposits"][0][0] if package["named_by_deposits"] else None
        release = package["band"][-1]
        words = "the vendor’s\npackaged reference" + (f"\n{name}," if name else ",") + \
            f"\nmade from release\n{release} ({years[release]}):\n" + src.words("the same\n{fig1.dates.ids} ids")
        _text(ax, vx + 0.12, 1.21, words, "small", color=style.INK, va="top")


# ---- b: what deposits state ------------------------------------------------------------------------------------


def _marks(counts: list[int], per: int) -> list[int]:
    """Marks of `per` units each for each of `counts`, by the largest remainder, so that they sum to the marks of the
    whole."""
    whole = round(sum(counts) / per)
    floors = [c // per for c in counts]
    order = sorted(range(len(counts)), key=lambda i: -(counts[i] / per - floors[i]))
    for i in order[: whole - sum(floors)]:
        floors[i] += 1
    return floors


UNSTATED = "after.survey.unstated_entries.universe.{group}"
"""The rows of the table of analyses made after the opening that give the census's series as read, by what their
entries give of their release (the entries in which the patterns found none read by hand): panel b's three groups."""
STATED_GROUPS = (("states_release", "ink", ("state the release",)),
                 ("names_reference", "grey", ("name a reference", "from which it follows")),
                 ("no_means", "light", ("give no means to know it",)))
"""Panel b's groups: the row's group, the unit's fill (`draw.UNITS`) and its words, line by line."""


def stated(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """What the deposits of every public single-cell series give of their release, as read, as a unit chart, one
    mark for `PER_MARK` series: in ink those that state the release, in grey those that name a reference from which
    it follows, in light grey those that give no means to know it (`STATED_GROUPS`). The shares are rows of the table
    of analyses made after the opening (`UNSTATED`: the census's patterns with the entries in which they found no
    release read by hand), each group's marks its share of the universe's series (`survey.universe`, the rows' n),
    rounded so that the three sum to the universe's marks. Each group is named once with its mark, its share (†) and its words; the
    title gives the share with no means with its interval."""
    share = UNSTATED.format(group="no_means")
    title = D.wrap(fig, src.words(
        "{aft:" + share + "}† ({aftlow:" + share + "} to {afthigh:" + share + "}) of {survey.universe} public "
        "single-cell series give no means to know their release", bare=""), right - left - 0.17, "title", True,
        vector=True)
    y = D.heading(fig, "b", title or "most public single-cell series give\nno means to know the release\nof their "
                  "annotation", left, top)
    y = D.note(fig, f"one mark for {PER_MARK} series", left + 0.16, y - 0.012)
    ax = blank(fig, left, bottom, right - left, y - bottom, xlim=(0, right - left), ylim=(0, y - bottom))
    rows = [src.after(UNSTATED.format(group=group)) for group, _, _ in STATED_GROUPS]
    universe = rows[0].n  # the universe's series (`survey.universe`), the rows' own n
    if any(r.n != universe for r in rows):
        raise ValueError("panel b's rows do not share the universe's series")
    marks = _marks([round(r.value * universe) for r in rows], PER_MARK)
    h = y - bottom
    cols = 28
    _, foot = D.units(ax, 0.16, h - 0.04, [(m, how, "") for m, (_, how, _) in zip(marks, STATED_GROUPS)],
                      columns=cols, pitch=0.048, size=0.036, sheet=True, key=None)
    yy = foot - 0.085
    for (group, how, words) in STATED_GROUPS:
        D.units(ax, 0.16, yy + 0.024, [(1, how, "")], columns=1, pitch=0.048, size=0.036, sheet=True, key=None)
        t = _text(ax, 0.24, yy, src.words("{aft:" + UNSTATED.format(group=group) + "}†"), "tick", color=style.INK,
                  fontweight="bold")
        x = 0.24 + D.text_width(t) + 0.035
        _text(ax, x, yy, words[0], "tick", color=style.INK)
        for more in words[1:]:
            yy -= 0.095
            _text(ax, 0.24, yy, more, "tick", color=style.INK)
        yy -= 0.1


# ---- c: the age of the lists, by year of deposit ---------------------------------------------------------------


def census(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The releases the census's lists date to, by year of deposit (the year of the first public date): for each
    year a row with a bar at every release, as tall as that release's share of the year's dated series, and the
    newest release published by the end of the year as a stepped line, with the releases not yet published on a
    grey ground: the horizontal gap from a year's bars to its step is the age of its lists (the bars and the step
    are said once, over the rows). Beside each row the median age at submission as a bar from zero; a year's
    median that the table of analyses made after the opening holds carries the mark. Where the median fell in one year only, the title
    says so, and the row of that year names what its lists moved to: the release that gained the largest share of
    the year's lists, where it is one that the vendor's packaged references are made from."""
    medians = src.json(K.CENSUS, "age", "to_submission_by_year")
    aged = [(int(year), m["median"]) for year, m in sorted(medians.items()) if m.get("median") is not None]
    falls = [year for (_, before), (year, now) in zip(aged, aged[1:]) if now < before]
    fall = falls[0] if len(falls) == 1 else None
    y = D.heading(fig, "c", src.words(
        "the lists grow older by {survey.age_growth_months} months with every year\nof deposit"
        + (f", with one fall, in {fall}" if fall else ""),
        bare="the lists grow older with every year\nof deposit"), left, top)
    y = D.note(fig, src.words(
        "{survey.series_dated} dated series; {survey.packaged_share} carry one of "
        "{survey.packaged_references} shared references",
        bare="series with a dated whole list"), left + 0.16, y - 0.012)
    rows = src.table(SERIES_TABLE, reads=("pdat", "release", "release_mixed"))
    by_year: dict[int, Counter] = defaultdict(Counter)
    for r in rows:
        release = r["release"] or r["release_mixed"]
        if release:
            by_year[int(r["pdat"][:4])][int(release)] += 1
    years = sorted(by_year)
    first = min(min(c) for c in by_year.values())
    last = TARGET
    bars_w = 0.62
    ax_left, ax_right = left + 0.42, right - bars_w - 0.1
    axis_bottom = bottom + 0.26
    ax = place(fig, ax_left, axis_bottom, ax_right - ax_left, y - 0.2 - axis_bottom)
    ax.set_axis_off()
    n = len(years)
    ax.set_ylim(0, n + 0.15)
    scale = D.ground(ax, first, last, y=0.0, organism=None, labels="fives")
    dates = _release_dates()
    newest = {yr: max(r for r, d in dates.items() if d.year <= yr and first <= r <= last) for yr in years}
    step_x, step_y = [], []
    for k, year in enumerate(years):
        base = n - 1 - k
        edge = scale.x(newest[year]) + 0.5
        if edge < scale.span[1]:
            ax.add_patch(Rectangle((edge, base), scale.span[1] - edge, 1.0, facecolor=style.TINTS["grey"],
                                   edgecolor="none", zorder=0))
        step_x += [edge, edge]
        step_y += [base + 1.0, base]
        ax.plot(scale.span, [base, base], color=style.HAIRLINE, linewidth=0.4, zorder=1)
        total = sum(by_year[year].values())
        for release, count in by_year[year].items():
            share = count / total
            ax.add_patch(Rectangle((scale.x(release) - 0.36, base), 0.72, 0.92 * share, facecolor=style.INK,
                                   edgecolor="none", zorder=3))
        ax.annotate(str(year), (scale.span[0], base + 0.4), xytext=(-4, 0), textcoords="offset points",
                    ha="right", va="center", fontsize=style.SIZE["small"], color=style.SECONDARY,
                    annotation_clip=False)
    ax.plot(step_x, step_y, color=style.INK, linewidth=0.9, zorder=4, solid_joinstyle="miter")
    D.axis_title(ax, scale.span[0], n + 0.15, "public in", xytext=(-4, 1.5), textcoords="offset points", ha="right",
                 va="bottom", annotation_clip=False)
    # how to read a row: the bars' words over the rows' left end, and the step's where the step begins
    ax.annotate("bars: the releases\na year’s lists date to", (scale.span[0], n + 0.15), xytext=(3, 1.5),
                textcoords="offset points", ha="left", va="bottom", fontsize=style.SIZE["small"],
                color=style.SECONDARY, annotation_clip=False, linespacing=1.05)
    ax.annotate("the newest release\nby the year’s end", (step_x[0], n + 0.15), xytext=(-2, 1.5),
                textcoords="offset points", ha="left", va="bottom", fontsize=style.SIZE["small"],
                color=style.SECONDARY, annotation_clip=False, linespacing=1.05)
    # the age of one row, shown once on the first row: from the release most of its lists date to, to its step;
    # its words on the grey ground of the releases not yet published
    first_year = years[0]
    mode = by_year[first_year].most_common(1)[0][0]
    a, b, yy = scale.x(mode) + 0.45, scale.x(newest[first_year]) + 0.5, n - 0.5
    if b - a > 3:
        ax.plot([a, b], [yy, yy], color=style.INK, linewidth=style.LINE, zorder=5, solid_capstyle="butt")
        for x in (a, b):
            ax.plot([x, x], [yy - 0.18, yy + 0.18], color=style.INK, linewidth=style.LINE, zorder=5)
        ax.annotate("the age of these lists", (b, yy), xytext=(3, 0), textcoords="offset points",
                    ha="left", va="center", fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)
    # the grey ground, named once, on the row under the first
    if n > 1 and scale.span[1] - (scale.x(newest[years[1]]) + 0.5) > 8:
        ax.annotate("not yet published", (scale.x(newest[years[1]]) + 0.5, n - 1.5), xytext=(3, 0),
                    textcoords="offset points", ha="left", va="center", fontsize=style.SIZE["small"],
                    color=style.SECONDARY, annotation_clip=False)
    # the year of the fall: the reference its lists moved to, named left of that release's bar and over the others
    if fall in by_year and fall - 1 in by_year:
        share = {yr: {r: c / sum(by_year[yr].values()) for r, c in by_year[yr].items()} for yr in (fall - 1, fall)}
        moved = max(share[fall], key=lambda r: share[fall][r] - share[fall - 1].get(r, 0.0))
        packaged = {p["band"][-1] for p in src.json(K.CENSUS, "front", "packaged_references", "top")}
        lower = max((v for r, v in share[fall].items() if r < moved), default=0.0)
        if moved in packaged and 0.92 * lower < 0.42:
            ax.annotate("the vendor’s new reference", (scale.x(moved) - 0.45, n - 1 - years.index(fall) + 0.69),
                        xytext=(-1.5, 0), textcoords="offset points", ha="right", va="center",
                        fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)
    # the median age at submission, a bar from zero beside each row
    bx = place(fig, right - bars_w, axis_bottom, bars_w, y - 0.2 - axis_bottom)
    bx.set_ylim(0, n + 0.15)
    bx.set_xlim(0, 84)
    style.quiet(bx)
    bx.spines["left"].set_visible(False)
    bx.spines["bottom"].set_bounds(0, 72)
    bx.tick_params(axis="y", left=False, labelleft=False)
    bx.set_xticks([0, 24, 48, 72])
    bx.tick_params(axis="x", labelsize=style.SIZE["small"], length=2, pad=1.5, colors=style.SECONDARY)
    for k, year in enumerate(years):
        base = n - 1 - k
        m = medians.get(str(year), {}).get("median")
        if m is None:
            continue
        bx.add_patch(Rectangle((0, base + 0.22), 72, 0.5, facecolor=style.LANE, edgecolor="none", zorder=1))
        bx.add_patch(Rectangle((0, base + 0.22), m, 0.5, facecolor=style.SECONDARY, edgecolor="none", zorder=2))
        mark = "†" if AFTER_YEAR.format(year=year) in src.after_rows else ""
        bx.annotate(f"{m:.0f}{mark}", (m, base + 0.47), xytext=(1.5, 0), textcoords="offset points", ha="left",
                    va="center", fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False,
                    bbox={"facecolor": style.LANE if m < 66 else style.PAPER, "edgecolor": "none", "pad": 0.2})
    D.axis_title(bx, 72, n + 0.15, "median age at\nsubmission, months", xytext=(0, 2), textcoords="offset points",
                 ha="right", va="bottom", annotation_clip=False, linespacing=1.05)


# ---- d: how narrowly a whole list dates ------------------------------------------------------------------------


def widths(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The widths of the dated ranges of whole lists, in releases, on a logarithmic count (the counts span four
    orders; the point is the first two bars), the one and two releases wide in ink; and apart, on the same scale,
    the lists read and not dated (in other databases' identifiers, of other organisms or unreadable), in light
    grey."""
    y = D.heading(fig, "d", src.words(
        "{survey.width_within_two_lists} of {survey.width_dated_lists} whole\nlists date to one or\ntwo releases",
        bare="nearly every whole list dates\nto one or two releases"), left, top)
    counts = {int(k): int(v) for k, v in src.json(K.CENSUS, "partial", "whole", "width_counts").items()}
    not_dated = src.json(K.CENSUS, "front", "not_dated")
    wide = src.values.values["survey.width_wide_releases"].raw
    ax_left, foot = left + 0.4, bottom + 0.28
    apart = 0.3
    height = y - 0.2 - foot
    ax = place(fig, ax_left, foot, right - ax_left - apart - 0.08, height)
    side = place(fig, right - apart, foot, apart - 0.02, height)
    for a in (ax, side):
        style.quiet(a)
        a.set_yscale("log")
        a.set_ylim(0.7, 1e5)
        a.minorticks_off()
        a.tick_params(labelsize=style.SIZE["small"], length=2, pad=1.5, colors=style.SECONDARY)
    ax.set_xlim(0.3, wide - 0.4)
    for w, c in counts.items():
        ax.bar(w, c - 0.7, width=0.78, bottom=0.7, color=style.INK if w <= 2 else style.MUTED, linewidth=0, zorder=3)
    ax.set_xticks([1, 5, 10, 15, 20])
    ax.set_xticklabels(["1", "5", "10", "15", "20"])
    ax.set_yticks([1, 10, 100, 1000, 10000])
    ax.set_yticklabels(["1", "10", "100", "1,000", "10,000"])
    ax.set_xlabel("width (releases)", labelpad=1.5)
    ax.set_ylabel("whole lists (log)", labelpad=1.5)
    side.spines["left"].set_visible(False)
    side.tick_params(axis="y", left=False, labelleft=False)
    side.set_xlim(-0.8, 0.8)
    side.set_xticks([0])
    side.set_xticklabels(["not\ndated"], linespacing=1.0)
    side.bar(0, not_dated["lists"] - 0.7, width=0.9, bottom=0.7, color=style.SPINES[1], edgecolor=style.SECONDARY,
             linewidth=0.4, zorder=3)
    side.annotate(src.words("{survey.not_dated_lists}\nof {survey.not_dated_of_lists}\nlists read,\nnot dated"),
                  (0, not_dated["lists"]), xytext=(0, 2), textcoords="offset points", ha="center", va="bottom",
                  fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False, linespacing=1.02)


# ---- e: statements against lists ------------------------------------------------------------------------------


def statements(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Four strips, each a share as a bar from zero on its track, its count of its own denominator printed over it
    and what the denominator counts under that: the stated releases of series with a dated list that the series' own
    list contradicts; the cases of a list that contradicts a release its deposit states in which the list is, id for
    id, a shared reference (a list counts once for each stated release); the series with several dated lists that
    mix releases; the series deposited with symbols alone."""
    y = D.heading(fig, "e", src.words(
        "one stated release in {survey.contradicted_in_word} is\ncontradicted by the series’\nown list",
        bare="stated releases are often\ncontradicted by the series’\nown list"), left, top)
    v = src.values.values
    items = (("contradicted by the list", "of stated releases with a dated list",
              "survey.contradicted_series", "survey.contradicted_stated"),
             ("are a shared reference", "of lists that contradict a stated release",
              "survey.arbiter_lists", "survey.arbiter_contradicted_lists"),
             ("the lists mix releases", "of series with several dated lists",
              "survey.mixed_series_count", "survey.mixed_series_of"),
             ("with names alone", "of series with a deposited list",
              "survey.symbols_only_series", "survey.symbols_only_of"))
    h = y - bottom
    ax = blank(fig, left, bottom, right - left, h, xlim=(0, right - left), ylim=(0, h))
    x0, x1 = 0.16, right - left - 0.02
    pitch = (h - 0.06) / len(items)
    for k, (part, whole, num, den) in enumerate(items):
        yy = h - 0.1 - k * pitch
        t = _text(ax, x0, yy, src.words("{" + num + "} of {" + den + "}"), "tick", color=style.INK,
                  fontweight="bold")
        _text(ax, x0 + D.text_width(t) + 0.035, yy, part, "small", color=style.INK)
        share = v[num].raw / v[den].raw
        by = yy - 0.105
        ax.add_patch(Rectangle((x0, by), x1 - x0, 0.06, facecolor=style.LANE, edgecolor="none", zorder=1))
        ax.add_patch(Rectangle((x0, by), (x1 - x0) * share, 0.06, facecolor=style.INK, edgecolor="none", zorder=2))
        _text(ax, x0, by - 0.05, whole, "small")


# ---- f: the lists that data are joined to ----------------------------------------------------------------------


def _range(text: str) -> tuple[int, int]:
    low, _, high = text.partition("-")
    return int(low), int(high or low)


def _free(scale, rows: list[tuple[float, dict]], y: float, reach: float) -> float:
    """The x right of every span of the rows that stand within `reach` of the height `y`."""
    return max(scale.x(r["high"]) + 0.17 for here, r in rows if abs(here - y) <= reach)


def joined(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The lists that data are joined to, one row a list in order of date (the newest release its identifiers fit,
    then the oldest): each as the range of releases its identifiers fit; the lists written six or more years before
    the current release in ink, the others in grey, six years before it a dashed line beside them; the oldest
    list's years over the rows. The oldest list of each kind (`LANES`) is named beside its row, clear of the
    other rows' spans, with a hairline to its row where its name stands lower. The vocabulary whose identifiers fit
    no single release is drawn at its best range and at the release that, with it, holds nearly all its ids,
    joined by a hairline."""
    y = D.heading(fig, "f", src.words(
        "{vocabularies.six_years_or_more} of {vocabularies.lists_dated} references, gene sets\nand model vocabularies "
        "in use were\nwritten six or more years ago",
        bare="references, gene sets and model\nvocabularies in use were written\nyears ago"), left, top)
    y = D.note(fig, "one line a list: the releases its identifiers fit", left + 0.16, y - 0.012)
    table = [r for r in src.table(K.TABLE, reads=("years_from_target", "cls", "dated_range", "name"), status="read")
             if r["dated_range"]]
    for r in table:
        r["low"], r["high"] = _range(r["dated_range"])
    where = src.values.values[MIXED_KEY].source.path["where"]
    pair = src.table(K.OVERLAP, **where)[0]
    mixed = where["list_id"]
    second = max(int(x) for x in pair["union2_pair"].split())
    table.sort(key=lambda r: (r["high"], r["low"], r["list_id"] != mixed, r["list_id"]))
    first, last = min(r["low"] for r in table), TARGET
    ax_left, foot = left + 0.16, bottom + 0.17
    ax = place(fig, ax_left, foot, right - ax_left - 0.02, y - 0.04 - foot)
    ax.set_axis_off()
    n, head = len(table), 6.4
    ax.set_ylim(-0.7, n + head)
    scale = D.ground(ax, first, last, y=-0.7, organism=None, labels="none", years=False)
    for r in (r for r in scale.shown if r % 10 == 0):  # every tenth release, as the shelf is labelled
        ax.annotate(str(r), (scale.x(r), -0.7), xytext=(0, -D.SPINE - 1.6), textcoords="offset points",
                    ha="center", va="top", fontsize=style.SIZE["small"], color=style.SECONDARY,
                    annotation_clip=False)
    D.axis_title(ax, scale.span[0], -0.7, "release", xytext=(-2, -D.SPINE - 1.6), textcoords="offset points",
                 ha="right", annotation_clip=False)
    rows = [(n - 0.5 - k, r) for k, r in enumerate(table)]
    old = [here for here, r in rows if float(r["years_from_target"]) >= 6]
    for here, r in rows:
        color = style.INK if float(r["years_from_target"]) >= 6 else style.MUTED
        D.span(ax, scale, r["low"], r["high"], here, color=color, weight=0.9)
        if r["list_id"] == mixed:
            D.span(ax, scale, second, second, here, color=color, weight=0.9)
            ax.plot([scale.x(r["high"]) + 0.17, scale.x(second) - 0.17], [here, here], color=color,
                    linewidth=0.3, zorder=3)
    # six years before the current release: a dashed line beside the rows it parts
    dates = _release_dates()
    six = max(r for r, d in dates.items() if (dates[last].year - d.year) * 12 + dates[last].month - d.month >= 72)
    edge = scale.x(six) + 0.5
    reach = min(old) + 2.6 if old else n
    ax.plot([edge, edge], [-0.7, reach], color=style.SECONDARY, linewidth=style.LINE, dashes=(2.0, 1.6), zorder=1)
    ax.annotate("six years ago", (edge, reach - 1.4), xytext=(2.5, 0), textcoords="offset points",
                ha="left", va="center", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
    # the oldest list's age, as a span from its newest release to the release of today
    oldest = max(table, key=lambda r: float(r["years_from_target"]))
    a, b, dim = scale.x(oldest["high"]), scale.x(last) + 0.5, n + 2.2
    ax.plot([a, b], [dim, dim], color=style.INK, linewidth=style.LINE, zorder=4, solid_capstyle="butt")
    for x in (a, b):
        ax.plot([x, x], [dim - 0.5, dim + 0.5], color=style.INK, linewidth=style.LINE, zorder=4)
    ax.annotate(src.words("the oldest, {vocabularies.oldest_years} years"), ((a + b) / 2, dim), xytext=(0, 1.2),
                textcoords="offset points", ha="center", va="bottom", fontsize=style.SIZE["small"],
                color=style.INK, annotation_clip=False,
                bbox={"facecolor": style.PAPER, "edgecolor": "none", "pad": 0.3})
    # the oldest list of each kind, named: beside its row where the rows near it leave room, else lower
    per_inch = (n + head + 0.7) / (y - 0.04 - foot)       # rows in an inch
    tall = style.LEAD["small"] * per_inch                  # a line of the names, in rows
    wide = (scale.span[1] - scale.span[0]) / (right - ax_left - 0.02)  # releases in an inch
    named = [next((row for row in rows if row[1]["cls"] in classes), None) for _, classes in LANES]
    at = None
    for here, r in sorted((row for row in named if row), key=lambda row: -row[0]):
        at = here if at is None else min(here, at - tall)
        ends = [(here, r)] + ([(here, {"high": second})] if r["list_id"] == mixed else [])
        x = _free(scale, rows + ends, at, tall / 2 + 0.6) + 1.0
        words = LABELS.get(r["list_id"]) or r["name"].split(" (")[0]
        if x + D.measure(fig, words, "small", vector=True) * wide > scale.span[1]:
            raise ValueError(f"panel f: no room beside its row for the name {words!r}")
        ax.text(x, at, words, fontsize=style.SIZE["small"], ha="left", va="center", color=style.INK, zorder=5)
        end = max(scale.x(e["high"]) for _, e in ends) + 0.17
        if at < here - 0.3 or x - end > 2.0:
            ax.plot([end + 0.4, x - 0.5], [here, at], color=style.SECONDARY, linewidth=0.3, zorder=2)


# ---- the sheet -------------------------------------------------------------------------------------------------


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    journey(fig, src, top=HEIGHT - 0.045, bottom=4.25)
    stated(fig, src, top=4.13, bottom=2.0, left=LEFT, right=1.66)
    census(fig, src, top=4.13, bottom=2.0, left=1.76, right=style.WIDTH - 0.04)
    widths(fig, src, top=1.92, bottom=0.04, left=LEFT, right=1.5)
    statements(fig, src, top=1.92, bottom=0.04, left=1.56, right=3.2)
    joined(fig, src, top=1.92, bottom=0.04, left=3.26, right=style.WIDTH - 0.03)
    return fig
