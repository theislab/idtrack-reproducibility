"""Figure 2: the dates of public data. The gene lists of public single-cell data are years older than their
deposits, older with every year, and their release is rarely stated.

Seven panels on one sheet:

- a, from a release to a deposit (`journey`): a drawn time line from an Ensembl release, through the vendor's
  packaged references made from releases and an experiment counted on one, to the submission and the first public
  date, with the census's medians drawn as spans under it;
- b, two series taken at random (`pairs`): the share of pairs of dated human series that are of different releases,
  and the genes a join of such a pair loses on average, by name and by gene id (rows of the table of analyses made
  after the opening);
- c, what deposits give of their release, as read (`stated`): every series of the universe as a unit chart, one mark
  for a fixed number of series, in three groups (state the release, name a reference from which it follows, give no
  means to know it), each with its share of the series, rows of the table of analyses made after the opening;
- d, the age of the lists by year of deposit (`census`), the sheet's centre: for each year a row of the releases its
  series' lists date to, the newest release of each year as a stepped line, and the median age at submission as a
  bar beside the row; the year in which the median fell is marked at the reference its lists moved to;
- e, statements against lists (`statements`): the stated releases a series' own list contradicts, the contradicting
  lists named as a vendor's package whose package is of the release the list dates to, series that mix releases and
  series deposited with symbols alone;
- f, each contradicted statement (`contradicted`): the release stated against the release the list dates to, with
  the releases of the vendor's packaged references (the form of `panels.stated_against_dated`, which Extended Data
  Figure 3 draws with its key);
- g, the lists that data are joined to (`joined`): each list as its range of releases, one row a list in order of
  date, the oldest of each kind named, and on the row of a list whose makers publish a release that release as an
  open box.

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

from idtrack_reproducibility.paper import numbers
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.ed3_dating import (EARLY, LABELS, runs, stated_releases,
                                                               vendor_releases)
from idtrack_reproducibility.paper.figures.panels import Sources, series_mark, stated_against_dated
from idtrack_reproducibility.paper.keys import dating as K
from idtrack_reproducibility.target import TARGET

__all__ = ["HEADLINE", "HEIGHT", "census", "contradicted", "draw", "journey", "joined", "pairs", "stated",
           "statements"]

HEIGHT = 5.60
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
HEADLINE = ("The gene lists of public single-cell data are years older than their deposits, older with every year, "
            "and their release is rarely stated.")
LEFT = style.MARGIN
SERIES_TABLE = numbers.published("survey", "records/census/figure1_series.tsv")
"""Every series dated by overlap, one row per series and organism: its first public date, its release, its band."""
LANES = (("references and resources", ("resource", "vendor_reference", "reference", "atlas", "portal_pin",
                                       "portal_release")),
         ("gene sets and classifiers", ("collection", "classifier")),
         ("model vocabularies", ("model", "model_dictionary", "model_table")))
"""The kinds of list of panel g: their words and the classes of list (the table's `cls`) each holds. The panel names
the oldest list of each kind."""
MIXED_KEY = "vocabularies.mixed_ids"
"""The key whose row of `dating/overlap.tsv` panel g draws as two spans joined by a hairline: the vocabulary whose
identifiers fit no single release. The figure takes the row from the key's own source, so that it names no list."""
PER_MARK = 100
"""Series per mark of panel c's unit chart."""
AFTER_YEAR = "after.survey.age_by_public_year.{year}"
"""The rows of the table of analyses made after the opening that hold, for the dated series that became public in a
year, the median age of their list at submission: the right column of panel d, marked once at its head."""
PAIRS = "after.survey.series_pairs.human"
"""The rows of the table of analyses made after the opening on two dated human series taken at random: panel b."""
ARBITER = "after.survey.arbiter.agrees"
"""The row of the table of analyses made after the opening that counts, of the contradicting lists that deposits
name as a vendor's package, those whose package is of a release the list's range holds: panel e's second strip."""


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


def journey(fig, src: Sources, top: float, bottom: float, right: float) -> None:
    """From a release to a deposit, drawn: an Ensembl release as a volume, the vendor's packaged references made
    from releases (the largest, of mouse and of human, each as wide as the series that carry it and, where its
    spine is wide enough, with the release it is made from), an experiment counted on one, its
    submission and its first public date, on one time line in months from the release. Under the line the census's
    medians as spans from the release: to the submission, to the first public date, and (thin) the same for series
    on the vendor's newest packaged reference of their day, which is measured to the first public date; one word
    left of the spans says that they are medians."""
    h = top - bottom
    ax = blank(fig, 0.0, bottom, right, h, xlim=(0, right), ylim=(0, h))
    D.heading(fig, "a", src.words("a list is a median of {valc:survey.age_median_months} months old when submitted",
                                  bare="a list is years old when submitted"), LEFT, top)
    v = src.values.values
    to_sub = v["survey.age_median_months"].raw[0]
    to_public = v["survey.age_public_months"].raw
    newest = v["survey.age_newest_reference_months"].raw[0]
    x0, per, end = 0.36, 0.032, 72  # month 0, inches a month, the line's last month

    def at(months: float) -> float:
        return x0 + months * per

    # ---- the time line, in months from the release
    axis_y = 0.36
    ax.plot([at(0), at(end)], [axis_y, axis_y], color=style.SECONDARY, linewidth=style.LINE, zorder=3)
    for m in range(0, end + 1, 12):
        ax.plot([at(m), at(m)], [axis_y, axis_y - 0.025], color=style.SECONDARY, linewidth=style.LINE, zorder=3)
        _text(ax, at(m), axis_y - 0.035, f"{m} months" if m == end else str(m), "small",
              ha="left" if m == end else "center", va="top")
    # ---- the medians, as spans from the release
    spans = ((to_sub, 0.195, 2.6, style.INK, src.words("{valc:survey.age_median_months} months")),
             (to_public, 0.115, 2.6, style.MUTED, src.words("{survey.age_public_months} months")),
             (newest, 0.035, 0.9, style.SECONDARY,
              src.words("{valc:survey.age_newest_reference_months} on the vendor’s newest reference, when public")))
    for months, y, weight, color, words in spans:
        ax.plot([at(0), at(months)], [y, y], color=color, linewidth=weight, solid_capstyle="butt", zorder=4)
        ax.plot([at(months)] * 2, [y - 0.03, y + 0.03], color=color, linewidth=style.LINE, zorder=4)
        _text(ax, at(months) + 0.04, y, words, "small", color=style.INK)
    _text(ax, at(0) - 0.05, spans[1][1], "median", "small", ha="right")  # what the three spans are

    # ---- the objects, on the line
    row, tall = 0.7, 0.18  # the foot of the objects and their height
    cap = row - 0.05  # the top of the captions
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
    top_refs = sorted(src.json(K.CENSUS, "front", "packaged_references", "top")[:6],
                      key=lambda p: (p["band"][-1], -p["series"]))  # the largest six, in the order of time
    most = max(p["series"] for p in top_refs)
    left = at(0) + 0.42
    x = left
    for k, p in enumerate(top_refs):
        w = 0.15 * p["series"] / most
        D.volume(ax, x, row, w, tall, str(p["band"][-1]) if w > 0.06 else None, fill=style.SPINES[k % 2])
        x += w + 0.012
    ax.add_patch(Rectangle((left - 0.02, row - 0.015), x - left + 0.033, 0.015, facecolor=style.SPINES[1],
                           edgecolor=style.SECONDARY, linewidth=style.LINE, zorder=2))
    _text(ax, (left + x) / 2, cap, "the vendor’s mouse and\nhuman references, by\nrelease; width, series",
          "small", color=style.INK, ha="center", va="top")
    _arrow(ax, (at(0) + 0.15, row + tall / 2), (left - 0.04, row + tall / 2))
    # an experiment counted on one: a page
    px = x + 0.47
    _arrow(ax, (x + 0.04, row + tall / 2), (px - 0.13, row + tall / 2))
    D.page(ax, px - 0.09, row - 0.01, 0.18, tall + 0.02, corner=0.05)
    for k in range(4):
        ax.plot([px - 0.06, px - 0.06 + (0.09, 0.12, 0.07, 0.1)[k]], [row + tall - 0.05 - k * 0.04] * 2,
                color=style.MUTED, linewidth=0.6, zorder=4)
    _text(ax, px, cap, "an experiment", "small", color=style.INK, ha="center", va="top")
    # its submission and its first public date, where the medians put them
    for months in (to_sub, to_public):
        ax.plot([at(months)] * 2, [axis_y, row + 0.02], color=style.SECONDARY, linewidth=style.LINE,
                dashes=(1.0, 1.4), zorder=2)
    D.stamp(ax, at(to_sub) + 0.17, row + 0.13, "submitted", width=0.6, height=0.155, angle=0)
    D.stamp(ax, at(to_public) + 0.12, row - 0.055, "public", width=0.44, height=0.155, angle=0)


# ---- b: two series taken at random -------------------------------------------------------------------------------


def pairs(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Two dated human series taken at random (rows of the table of analyses made after the opening, `PAIRS`): on
    one scale from zero, the genes that a join of the two lists loses on average over every pair, by name (the usual
    route's open diamond; in a darker grey from zero the named protein-coding genes among them) and by gene id (the
    open triangle of a join by gene id), each with its number. The title states the two numbers drawn; the note
    under it gives the share of such pairs that are of different releases."""
    lost = "{aft:" + PAIRS + ".expected.%s}†"
    title = D.wrap(fig, src.words(f"joined by name, two human series lose {lost % 'name_lost_all'} genes; by gene "
                                  f"id, {lost % 'id_lost_all'}"), right - left - 0.17, "title", True, vector=True)
    y = D.heading(fig, "b", title, left, top)
    w, h = right - left, y - bottom
    ax = blank(fig, left, bottom, w, h, xlim=(0, w), ylim=(0, h))
    name, coding, by_id = (src.after(f"{PAIRS}.expected.{part}") for part in
                           ("name_lost_all", "name_lost_pc", "id_lost_all"))
    x0 = 0.16
    _text(ax, x0, h - 0.055, src.words("on average over all pairs;\n{aft:" + PAIRS + ".differ}† of pairs differ in "
                                       "release"), "note", va="top")
    b0, b1 = x0 + 0.56, w - 0.36  # the bars' zero and the end of the longest
    rows = (("usual", "by name", name, "name_lost_all", h - 0.36), ("other", "by gene id", by_id, "id_lost_all",
                                                                   h - 0.62))
    for kind, words, row, part, yy in rows:
        D.mark(ax, x0 + 0.04, yy, kind, False, 3.6)
        _text(ax, x0 + 0.12, yy, words, "tick", color=style.INK)
        end = b0 + (b1 - b0) * row.value / name.value
        ax.add_patch(Rectangle((b0, yy - 0.04), end - b0, 0.08, facecolor=style.ROUTE_GREY[kind], edgecolor="none",
                               zorder=2))
        _text(ax, end + 0.035, yy, src.words("{aft:" + f"{PAIRS}.expected.{part}" + "}†"), "tick", color=style.INK,
              fontweight="bold")
    yy = rows[0][-1]
    ax.add_patch(Rectangle((b0, yy - 0.04), (b1 - b0) * coding.value / name.value, 0.08, facecolor=style.INK,
                           edgecolor="none", zorder=3))
    _text(ax, b0, yy - 0.11, src.words("{aft:" + PAIRS + ".expected.name_lost_pc}† named protein-coding"), "small",
          color=style.INK)


# ---- c: what deposits state ------------------------------------------------------------------------------------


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
entries give of their release (the entries in which the patterns found none read by hand): panel c's three groups."""
STATED_GROUPS = (("states_release", "ink", "state the release"),
                 ("names_reference", "grey", "name a reference"),
                 ("no_means", "light", "give no means"))
"""Panel c's groups: the row's group, the unit's fill (`draw.UNITS`) and its words."""


def stated(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """What the deposits of every public single-cell series give of their release, as read, as a unit chart, one
    mark for `PER_MARK` series: in ink those that state the release, in grey those that name a reference from which
    it follows, in light grey those that give no means to know it (`STATED_GROUPS`). The shares are rows of the table
    of analyses made after the opening (`UNSTATED`: the census's patterns with the entries in which they found no
    release read by hand), each group's marks its share of the universe's series (`survey.universe`, the rows' n),
    rounded so that the three sum to the universe's marks. The chart is as wide as the panel and its marks as large
    as its height allows; each group is named once with its mark, its share (†) and its words; the title gives the
    share with no means."""
    share = UNSTATED.format(group="no_means")
    title = D.wrap(fig, src.words(
        "{aft:" + share + "}† of {survey.universe} series give no means to know their release", bare=""),
        right - left - 0.17, "title", True, vector=True)
    y = D.heading(fig, "c", title or "most series give no means\nto know their release", left, top)
    y = D.note(fig, f"one mark, {PER_MARK} single-cell series", left + 0.16, y - 0.012)
    ax = blank(fig, left, bottom, right - left, y - bottom, xlim=(0, right - left), ylim=(0, y - bottom))
    rows = [src.after(UNSTATED.format(group=group)) for group, _, _ in STATED_GROUPS]
    universe = rows[0].n  # the universe's series (`survey.universe`), the rows' own n
    if any(r.n != universe for r in rows):
        raise ValueError("panel c's rows do not share the universe's series")
    marks = _marks([round(r.value * universe) for r in rows], PER_MARK)
    h = y - bottom
    key_pitch = 0.105
    room, wide = h - 0.04 - 0.07 - key_pitch * len(STATED_GROUPS), right - left - 0.16 - 0.02
    # the fewest columns whose rows fit the room: the largest marks that fill the panel
    cols = next(c for c in range(8, sum(marks) + 1) if -(-sum(marks) // c) * (wide / c) <= room)
    pitch = wide / cols
    _, foot = D.units(ax, 0.16, h - 0.04, [(m, how, "") for m, (_, how, _) in zip(marks, STATED_GROUPS)],
                      columns=cols, pitch=pitch, size=0.75 * pitch, sheet=True, key=None)
    yy = foot - 0.085
    for (group, how, words) in STATED_GROUPS:
        D.units(ax, 0.16, yy + 0.024, [(1, how, "")], columns=1, pitch=0.048, size=0.036, sheet=True, key=None)
        t = _text(ax, 0.24, yy, src.words("{aft:" + UNSTATED.format(group=group) + "}†"), "tick", color=style.INK,
                  fontweight="bold")
        _text(ax, 0.24 + D.text_width(t) + 0.035, yy, words, "tick", color=style.INK)
        yy -= key_pitch


# ---- d: the age of the lists, by year of deposit ---------------------------------------------------------------


def census(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The releases the census's lists date to, by year of deposit (the year of the first public date, named over
    the years): for each year a row with a bar at every release, as tall as that release's share of the year's
    dated series, and the
    newest release published by the end of the year as a stepped line, with the releases not yet published on a
    grey ground: the horizontal gap from a year's bars to its step is the age of its lists (the bars and the step
    are said once, over the rows). Beside each row the median age at submission as a bar from zero with its number
    at the bar's end, each a row of the table of analyses made after the opening (`AFTER_YEAR`), whose mark stands
    once, at the column's head. Where the median fell in one
    year only, the row of that year names what its lists moved to: the release that gained the largest share of the
    year's lists, where it is one that the vendor's packaged references are made from."""
    stem = AFTER_YEAR.format(year="")
    medians = {int(name[len(stem):]): src.after(name).value for name in src.after_rows if name.startswith(stem)}
    aged = sorted(medians.items())
    falls = [year for (_, before), (year, now) in zip(aged, aged[1:]) if now < before]
    fall = falls[0] if len(falls) == 1 else None
    y = D.heading(fig, "d", src.words(
        "the lists grow older by {valc:survey.age_growth_months} months with every year of deposit",
        bare="the lists grow older with every year of deposit"), left, top)
    y = D.note(fig, src.words(
        "{survey.series_dated} dated series; {valc:survey.packaged_share}% carry one of "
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
    ax_left, ax_right = left + 0.42, right - bars_w - 0.17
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
    # how to read a row: the bars' words over the rows' left end, and the step's where the step begins
    D.axis_title(ax, scale.span[0], n + 0.15, "public in", xytext=(-4, 1.5), textcoords="offset points", ha="right",
                 va="bottom", annotation_clip=False)
    ax.annotate("lists, by release", (scale.span[0], n + 0.15), xytext=(3, 1.5),
                textcoords="offset points", ha="left", va="bottom", fontsize=style.SIZE["small"],
                color=style.SECONDARY, annotation_clip=False)
    ax.annotate("the newest release", (step_x[0], n + 0.15), xytext=(-2, 1.5),
                textcoords="offset points", ha="left", va="bottom", fontsize=style.SIZE["small"],
                color=style.SECONDARY, annotation_clip=False)
    # the age of one row, shown once on the first row: from the release most of its lists date to, to its step;
    # its words on the grey ground of the releases not yet published
    first_year = years[0]
    mode = by_year[first_year].most_common(1)[0][0]
    a, b, yy = scale.x(mode) + 0.45, scale.x(newest[first_year]) + 0.5, n - 0.5
    if b - a > 3:
        ax.plot([a, b], [yy, yy], color=style.INK, linewidth=style.LINE, zorder=5, solid_capstyle="butt")
        for x in (a, b):
            ax.plot([x, x], [yy - 0.18, yy + 0.18], color=style.INK, linewidth=style.LINE, zorder=5)
        ax.annotate("their age", (b, yy), xytext=(3, 0), textcoords="offset points",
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
        m = medians.get(year)
        if m is None:
            continue
        bx.add_patch(Rectangle((0, base + 0.22), m, 0.5, facecolor=style.SECONDARY, edgecolor="none", zorder=2))
        bx.annotate(f"{m:.0f}", (m, base + 0.47), xytext=(1.5, 0), textcoords="offset points", ha="left",
                    va="center", fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)
    D.axis_title(bx, 84, n + 0.15, "median age at\nsubmission, months" + ("†" if medians else ""), xytext=(0, 1.5),
                 textcoords="offset points", ha="right", va="bottom", annotation_clip=False, linespacing=1.05)


# ---- e: statements against lists ------------------------------------------------------------------------------


def statements(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Five strips, each a share as a bar from zero on its track, its count of its own denominator printed over it
    and what the denominator counts under that: the stated releases of series with a dated list that the series' own
    list contradicts; of the contradicting lists that deposits name as a vendor's package, those whose package is
    of the release the list dates to (`ARBITER`, a row of the table of analyses made after the opening); of the
    whole lists the census dated, those whose range is one or two releases wide (this strip reads as one sentence
    across its bar); the series with several dated lists that mix releases; the series deposited with symbols
    alone. The title says what the five counts show together: a statement is contradicted one time in five and
    the list is then right, a whole list dates sharply, one series can hold lists of several releases, and for
    some series the names are all there is."""
    y = D.heading(fig, "e", "a deposit’s release\nhas to be read from\nits lists, list by list", left, top)
    v = src.values.values
    agrees = src.after(ARBITER)
    items = (("contradicted", "stated releases with a dated list",
              src.words("{survey.contradicted_series} of {survey.contradicted_stated}"),
              v["survey.contradicted_series"].raw / v["survey.contradicted_stated"].raw),
             ("dated right", "contradicting lists of a vendor package",
              src.words("{aftk:" + ARBITER + "} of {aftn:" + ARBITER + "}†"), agrees.k / agrees.n),
             ("whole lists", "date to one or two releases",
              src.words("{survey.width_within_two_lists} of {survey.width_dated_lists}"),
              v["survey.width_within_two_lists"].raw / v["survey.width_dated_lists"].raw),
             ("mix releases", "series with several dated lists",
              src.words("{survey.mixed_series_count} of {survey.mixed_series_of}"),
              v["survey.mixed_series_count"].raw / v["survey.mixed_series_of"].raw),
             ("names alone", "series with a deposited list",
              src.words("{survey.symbols_only_series} of {survey.symbols_only_of}"),
              v["survey.symbols_only_series"].raw / v["survey.symbols_only_of"].raw))
    h = y - bottom
    ax = blank(fig, left, bottom, right - left, h, xlim=(0, right - left), ylim=(0, h))
    x0, x1 = 0.16, right - left - 0.02
    pitch = (h - 0.06) / len(items)
    for k, (part, whole, counts, share) in enumerate(items):
        yy = h - 0.1 - k * pitch
        t = _text(ax, x0, yy, counts, "tick", color=style.INK, fontweight="bold")
        _text(ax, x0 + D.text_width(t) + 0.035, yy, part, "small", color=style.INK)
        by = yy - 0.105
        ax.add_patch(Rectangle((x0, by), x1 - x0, 0.06, facecolor=style.LANE, edgecolor="none", zorder=1))
        ax.add_patch(Rectangle((x0, by), (x1 - x0) * share, 0.06, facecolor=style.INK, edgecolor="none", zorder=2))
        _text(ax, x0, by - 0.05, whole, "small")


# ---- f: each contradicted statement ------------------------------------------------------------------------------


def contradicted(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Each contradicted statement, the release stated against the release the list dates to (the last release of
    its range; the ranges' strokes are left to Extended Data Figure 3), with the releases of the vendor's packaged
    references as hairlines named over the plot (`panels.stated_against_dated`) and the line of agreement named
    beside its foot; under the title one line that names the marks: their area by two sizes, and the filled mark of a
    deposit that names a vendor's package."""
    record = src.json(K.CENSUS, "validation_overlap", "disagreements")
    vendor = vendor_releases(src.repository)
    y = D.heading(fig, "f", "the contradicting lists gather at\nthe vendor’s releases", left, top)
    key_h = 0.13
    ax_left, foot = left + 0.4, bottom + 0.27
    scale = 0.8
    wide, tall = right - ax_left - 0.05, y - key_h - 0.14 - foot
    ax, biggest = stated_against_dated(fig, record, vendor, ax_left, foot, wide, tall, last=TARGET, early=EARLY,
                                       scale=scale, agree=None, ranges=False, clear=2.0)
    low, high = ax.get_xlim()
    floor = ax.get_ylim()[0]
    ax.text(floor + 6.6, floor + 7.5, "agree", ha="right", va="center", fontsize=style.SIZE["small"],
            color=style.SECONDARY)  # the word at its line, under the first marks
    ax.annotate("the vendor’s releases", ((sum(vendor) / len(vendor) - low) / (high - low), 1.0),
                xycoords="axes fraction", xytext=(0, 1.5), textcoords="offset points", ha="center", va="bottom",
                fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
    w = right - left
    key = blank(fig, left, y - key_h, w, key_h, xlim=(0, w), ylim=(0, key_h))
    x, yy = 0.19, key_h / 2 - 0.01
    shown = [n for n in (1, 50) if n <= biggest]
    for n in shown:
        key.plot([x], [yy], marker="o", markersize=series_mark(n, biggest, scale), linestyle="none",
                 markerfacecolor=style.PAPER, markeredgecolor=style.INK, markeredgewidth=0.4)
        x += 0.09
    t = _text(key, x - 0.02, yy, " and ".join(D.count(n) for n in shown) + " series", color=style.INK)
    x += D.text_width(t) + 0.08
    key.plot([x], [yy], marker="o", markersize=series_mark(shown[0], biggest, scale) + 1.6, linestyle="none",
             markerfacecolor=style.MUTED, markeredgecolor=style.INK, markeredgewidth=0.35)
    _text(key, x + 0.055, yy, "vendor’s package named", color=style.INK)


# ---- g: the lists that data are joined to ----------------------------------------------------------------------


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
    joined by a hairline. On the row of a list whose makers publish its release (or pin a version from which it
    follows, or name an assembly) that release is an open box, as Extended Data Figure 3 draws it list by list
    (`ed3_dating.published`), lower than its row so that the boxes of neighbouring rows stand apart. Under the
    title a key of two lines: the ink and the grey of a range (older and newer than the dashed line of six years
    ago), and the box with the count of the boxes that their rows' ranges hold."""
    y = D.heading(fig, "g", src.words(
        "{vocabularies.six_years_or_more} of {vocabularies.lists_dated} lists in use were\nwritten six or more years "
        "ago", bare="lists in use were written\nyears ago"), left, top)
    # the key of the rows' marks, two lines under the title: the two greys of a range, and the makers' box
    kw, kh = right - left - 0.16, 2 * style.LEAD["note"]
    key = blank(fig, left + 0.16, y - 0.012 - kh, kw, kh, xlim=(0, kw), ylim=(0, kh))
    upper, lower = 0.75 * kh, 0.25 * kh
    x = 0.0
    for color, words in ((style.INK, "older"), (style.MUTED, "newer")):
        key.plot([x, x + 0.11], [upper, upper], color=color, linewidth=1.6, solid_capstyle="butt")
        t = _text(key, x + 0.14, upper, words, va="center_baseline")
        x += 0.14 + D.text_width(t) + 0.1
    key.add_patch(Rectangle((0.02, lower - 0.022), 0.07, 0.044, facecolor="none", edgecolor=style.INK,
                            linewidth=0.4))
    _text(key, 0.14, lower, src.words("makers’ release, in the range for {fig1.dating.holds} of "
                                      "{fig1.dating.checked}", bare="makers’ release"), va="center_baseline")
    y -= 0.012 + kh
    table = [r for r in src.table(K.TABLE, reads=("years_from_target", "cls", "dated_range", "name", "stated",
                                                  "stated_in_range"), status="read") if r["dated_range"]]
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
    D.axis_title(ax, scale.x(min(r for r in scale.shown if r % 10 == 0)), -0.7, "release",
                 xytext=(-7, -D.SPINE - 1.6), textcoords="offset points", ha="right", annotation_clip=False)
    rows = [(n - 0.5 - k, r) for k, r in enumerate(table)]
    old = [here for here, r in rows if float(r["years_from_target"]) >= 6]
    for here, r in rows:
        color = style.INK if float(r["years_from_target"]) >= 6 else style.MUTED
        D.span(ax, scale, r["low"], r["high"], here, color=color, weight=0.9)
        if r["list_id"] == mixed:
            D.span(ax, scale, second, second, here, color=color, weight=0.9)
            ax.plot([scale.x(r["high"]) + 0.17, scale.x(second) - 0.17], [here, here], color=color,
                    linewidth=0.3, zorder=3)
        if r["stated_in_range"] in ("yes", "no"):  # the release its makers publish: an open box on its row
            for group in runs(stated_releases(r["stated"], first)[0]):
                xa, xb = scale.x(group[0]) - 0.4, scale.x(group[-1]) + 0.4
                ax.add_patch(Rectangle((xa, here - 0.3), xb - xa, 0.6, facecolor="none", edgecolor=style.INK,
                                       linewidth=0.3, zorder=5, clip_on=False))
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
    """The figure, its panels placed by hand (inches from the sheet's lower left corner) on three rows and three
    columns of shared edges: a and b; c and d, the centre, over two columns; e, f and g."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    fig.canvas.draw()  # a renderer, for the widths of words
    right = style.WIDTH - 0.03
    one, two = 1.48, 3.38      # the right edges of the first and the second column
    gap = 0.1
    journey(fig, src, top=HEIGHT - 0.045, bottom=4.455, right=two)
    pairs(fig, src, top=HEIGHT - 0.045, bottom=4.455, left=two + gap, right=right)
    stated(fig, src, top=4.34, bottom=2.14, left=LEFT, right=one)
    census(fig, src, top=4.34, bottom=2.14, left=one + gap, right=right - 0.01)
    statements(fig, src, top=2.03, bottom=0.04, left=LEFT, right=one)
    contradicted(fig, src, top=2.03, bottom=0.04, left=one + gap, right=two)
    joined(fig, src, top=2.03, bottom=0.04, left=two + gap, right=right)
    return fig
