"""Figure 2: the dates of public data. The gene lists of public single-cell data are years older than their
deposits, older with every year, and their release is rarely stated.

Six panels on one sheet:

- a, from a release to a deposit (`journey`), the sheet's schematic: an Ensembl release as a volume at month zero
  of one time line, and from it the census's three median ages as aligned spans, each ending in the sheet of a
  deposit: to the submission, to the first public date, and to the first public date for series on the newest 10x
  Genomics reference of their day;
- b, every pair of dated human series (`pairs`): the genes a join of two dated human series loses, averaged over
  every pair, by name (with the named protein-coding genes among them) and by gene ID, and the share of pairs that are
  of different releases (rows of the table of analyses made after the opening);
- c, what deposits give of their release, as read (`stated`): every series of the universe as one proportional bar in
  three parts (state the release, name a reference from which it follows, neither), rows of the table of analyses
  made after the opening;
- d, the age of the lists by year of deposit (`census`), the sheet's centre: for each year a row of the releases its
  series' lists date to, the newest release of each year as a stepped line, and the median age at submission as a
  bar beside the row; the releases of the 10x Genomics references stand out of the release axis;
- e, IDTrack's dating against genevintage (`ed3_dating.estimators`, drawn as Extended Data Figure 3f draws every
  route): on the stated lists of human and mouse that every tool answered, the lists whose answer includes the stated
  release, at most two releases wide and at any width, for genevintage and for IDTrack's own dating;
- f, the lists that data are joined to (`in_use`): each list as its range of releases, one row a list in order of
  date, the best known named beside their rows, and on the row of a list whose developers publish a release that release
  as an open box.

Each panel is a function that takes the figure, the sources and the panel's place, so that the composition (`draw`)
can change without a panel's code. Sources: the census of the experiment `survey` (its analysis and its table of
dated series) and the dated lists of the experiment `vocabularies` (docs/experiments), read by their published
paths (`paper.sources`). The dating panels a, b, d and f draw is the dating by overlap, the census's test; panel e
sets IDTrack's own dating of the stated lists (rows of the table of analyses made after the opening) beside
genevintage's, read from the census's analysis.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from pathlib import Path

from matplotlib.patches import Rectangle

from idtrack_reproducibility.paper import numbers
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.ed3_dating import (LABELS, estimators, runs, stated_releases,
                                                               vendor_releases)
from idtrack_reproducibility.paper.figures.panels import Sources
from idtrack_reproducibility.paper.keys import dating as K
from idtrack_reproducibility.target import TARGET

__all__ = ["HEADLINE", "HEIGHT", "census", "draw", "in_use", "journey", "pairs", "stated"]

HEIGHT = 6.40
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
HEADLINE = ("The gene lists of public single-cell data are years older than their deposits, older with every year, "
            "and their release is rarely stated.")
LEFT = style.MARGIN
INDENT = 0.16
"""A panel's title and its drawing stand this far right of its letter (inches)."""
SERIES_TABLE = numbers.published("survey", "records/census/figure1_series.tsv")
"""Every series dated by overlap, one row per series and organism: its first public date, its release, its band."""
NAMED = {"gf_v1": 0, "gtex_v8": 1, "celltypist_immune_low": -1, "scgpt_vocab": 1, "cxg_pin_5.0_hs": -1, "hpa_v23": -1}
"""The lists of panel f that are named beside their rows: a resource, a classifier, model vocabularies and a pinned
reference that many analyses join data to, spread over the panel's years; each with the side of its row its name
stands on (1: the right; -1: the left; 0: over the row, for the first)."""
SHORT = {"gf_v1": "Geneformer V1", "celltypist_immune_low": "CellTypist", "scgpt_vocab": "scGPT",
         "hpa_v23": "Human Protein Atlas v23", "cxg_pin_5.0_hs": "CELLxGENE schema 5.0"}
"""Panel f's names where they are shorter than Extended Data Fig. 3a's (`ed3_dating.LABELS`): every word of each is
a word of the list's name in the table (checked when drawn)."""
MIXED_KEY = "vocabularies.mixed_ids"
"""The key whose row of `dating/overlap.tsv` panel f draws as two spans joined by a hairline: the vocabulary whose
identifiers fit no single release. The figure takes the row from the key's own source, so that it names no list."""
AFTER_YEAR = "after.survey.age_by_public_year.{year}"
"""The rows of the table of analyses made after the opening that hold, for the dated series that became public in a
year, the median age of their list at submission: the right column of panel d."""
PAIRS = "after.survey.series_pairs.human"
"""The rows of the table of analyses made after the opening on two dated human series taken at random: panel b."""


def _release_dates():
    from idtrack import releases

    return releases.release_dates()


def _text(ax, x: float, y: float, text: str, size: str = "small", color: str = style.SECONDARY, **kw):
    kw.setdefault("ha", "left")
    kw.setdefault("va", "center")
    return ax.text(x, y, text, fontsize=style.SIZE[size], color=color, linespacing=1.12, **kw)


def _title(fig, letter: str, text: str, left: float, top: float, right: float) -> float:
    """A panel's heading with its title broken to the panel's width. Returns the height under it."""
    return D.heading(fig, letter, D.wrap(fig, text, right - left - INDENT, "title", True, vector=True), left, top)


# ---- a: from a release to a deposit ----------------------------------------------------------------------------


def journey(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """From a release to a deposit, drawn on one time line in months from the release: an Ensembl release as a
    volume at month zero, and from its line the census's three median ages as aligned spans, each ending in the
    sheet of a deposit with its months and its words: to the submission (black), to the first public date (grey),
    and to the first public date for the series on the newest 10x Genomics reference of their day (thin), each said
    in full."""
    y = _title(fig, "a", src.words("a gene list is a median of {valc:survey.age_median_months} months old when its "
                                   "data are submitted", bare="a gene list is years old when its data are submitted"),
               left, top, right)
    h = y - bottom
    ax = blank(fig, left, bottom, right - left, h, xlim=(0, right - left), ylim=(0, h))
    v = src.values.values
    to_sub = v["survey.age_median_months"].raw[0]
    to_public = v["survey.age_public_months"].raw
    newest = v["survey.age_newest_reference_months"].raw[0]
    x0, end, per = INDENT + 0.2, 72, 0.019  # month zero, the line's last month, inches a month

    def at(months: float) -> float:
        return x0 + months * per

    axis_y = 0.25
    ax.plot([at(0), at(end)], [axis_y, axis_y], color=style.SECONDARY, linewidth=style.LINE, zorder=3)
    for m in range(0, end + 1, 12):
        ax.plot([at(m), at(m)], [axis_y, axis_y - 0.025], color=style.SECONDARY, linewidth=style.LINE, zorder=3)
        if m % 24 == 0:
            _text(ax, at(m), axis_y - 0.04, str(m), ha="center", va="top")
    _text(ax, at(end) + 0.1, axis_y - 0.04, "months since the release", va="top")
    rows = ((to_sub, 2.8, style.INK, "to submission", src.words("{valc:survey.age_median_months}")),
            (to_public, 2.8, style.MUTED, "to the public date", src.words("{survey.age_public_months}")),
            (newest, 1.0, style.SECONDARY, "to the public date, newest 10x reference",
             src.words("{valc:survey.age_newest_reference_months}")))
    pitch = 0.18
    ys = [axis_y + 0.11 + (len(rows) - 1 - k) * pitch for k in range(len(rows))]
    # the release: a volume at month zero, its line down through the three spans to the axis
    ax.plot([at(0)] * 2, [axis_y, ys[0] + 0.06], color=style.SECONDARY, linewidth=style.LINE, dashes=(1.0, 1.4),
            zorder=2)
    for k, dx in enumerate((-0.123, -0.082, -0.041)):
        D.volume(ax, at(0) + dx - 0.018, ys[0] - 0.07, 0.036, 0.16, None,
                 fill=style.INK if k == 2 else style.SPINES[k % 2], edge=style.INK if k == 2 else style.SECONDARY)
    for yy, (months, weight, color, words, number) in zip(ys, rows):
        ax.plot([at(0), at(months)], [yy, yy], color=color, linewidth=weight, solid_capstyle="butt", zorder=4)
        D.sheet(ax, at(months) + 0.06, yy, width=6.0, height=8.0, lines=0)
        t = _text(ax, at(months) + 0.14, yy, number, "label", style.INK, fontweight="bold")
        _text(ax, at(months) + 0.14 + D.text_width(t) + 0.05, yy, words, color=style.INK)


# ---- b: every pair of dated series --------------------------------------------------------------------------------


def pairs(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Two dated human series (rows of the table of analyses made after the opening, `PAIRS`): on one scale from zero,
    the genes that a join of the two lists loses on average over every pair, by name (the usual route's open diamond; in
    black from zero the named protein-coding genes among them, labelled under the bar) and by gene id (the open triangle
    of a join by gene id), each with its number; and under them what the numbers are, with the share of such pairs that
    are of different releases."""
    y = _title(fig, "b", "by name, pairs of dated human series lose thousands of genes", left, top, right)
    w, h = right - left, y - bottom
    ax = blank(fig, left, bottom, w, h, xlim=(0, w), ylim=(0, h))
    name, coding, by_id = (src.after(f"{PAIRS}.expected.{part}") for part in
                           ("name_lost_all", "name_lost_pc", "id_lost_all"))
    x0 = INDENT
    b0, b1 = x0 + 0.78, w - 0.38  # the bars' zero and the end of the longest
    rows = (("usual", "by name", name, "name_lost_all", h - 0.11), ("other", "by gene ID", by_id, "id_lost_all",
                                                                  h - 0.44))
    for kind, words, row, part, yy in rows:
        D.mark(ax, x0 + 0.04, yy, kind, False, 3.6)
        _text(ax, x0 + 0.12, yy, words, "label", style.INK)
        end = b0 + (b1 - b0) * row.value / name.value
        ax.add_patch(Rectangle((b0, yy - 0.045), end - b0, 0.09, facecolor=style.ROUTE_GREY[kind], edgecolor="none",
                               zorder=2))
        _text(ax, end + 0.04, yy, src.words("{aft:" + f"{PAIRS}.expected.{part}" + "}"), "label", style.INK,
              fontweight="bold")
    yy = rows[0][-1]
    cut = b0 + (b1 - b0) * coding.value / name.value
    ax.add_patch(Rectangle((b0, yy - 0.045), cut - b0, 0.09, facecolor=style.INK, edgecolor="none", zorder=3))
    mid = (b0 + cut) / 2
    ax.plot([mid, mid], [yy - 0.045, yy - 0.105], color=style.INK, linewidth=style.LINE, zorder=3)
    _text(ax, w - 0.02, yy - 0.165, src.words("{aft:" + PAIRS + ".expected.name_lost_pc} named protein-coding"),
          color=style.INK, ha="right")
    _text(ax, x0, 0.02, src.words("mean genes lost, over every pair;\n{aft:" + PAIRS + ".differ} of pairs differ in "
                                  "release"), va="bottom")


# ---- c: what deposits state ------------------------------------------------------------------------------------

UNSTATED = "after.survey.unstated_entries.universe.{group}"
"""The rows of the table of analyses made after the opening that give the census's series as read, by what their
entries give of their release (the entries in which the patterns found none read by hand): panel c's three groups."""
STATED_GROUPS = (("states_release", style.INK, "state the release"),
                 ("names_reference", style.MUTED, "name a reference"),
                 ("no_means", style.SPINES[0], "neither"))
"""Panel c's groups: the row's group, its part's fill and its words."""


def stated(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """What the deposits of every public single-cell series give of their release, as read, as one proportional bar
    the width of the sheet: in black the series that state the release, in grey those that name a reference from
    which it follows, in light grey those that do neither (`STATED_GROUPS`). The shares are rows of the table of
    analyses made after the opening (`UNSTATED`: the census's patterns with the entries in which they found no
    release read by hand), each over the universe's series (`survey.universe`, the rows'
    n); each part is named with its share, the first and the last over the bar and the second under it."""
    share = UNSTATED.format(group="no_means")
    y = D.heading(fig, "c", src.words("{aft:" + share + "} of {survey.universe} series state neither a release nor a "
                                      "reference", bare="most series state neither a release nor a reference"),
                  left, top)
    h = y - bottom
    ax = blank(fig, left, bottom, right - left, h, xlim=(0, right - left), ylim=(0, h))
    rows = [src.after(UNSTATED.format(group=group)) for group, _, _ in STATED_GROUPS]
    if any(r.n != rows[0].n for r in rows) or abs(sum(r.value for r in rows) - 1.0) > 1e-6:
        raise ValueError("panel c's rows are not three parts of the universe's series")
    x, x1, by, tall = INDENT, right - left - 0.01, h - 0.245, 0.085
    for k, (row, (group, fill, words)) in enumerate(zip(rows, STATED_GROUPS)):
        wide = (x1 - INDENT) * row.value
        ax.add_patch(Rectangle((x, by), wide, tall, facecolor=fill, edgecolor="none", zorder=2))
        said = src.words("{aft:" + UNSTATED.format(group=group) + "}")
        over = k != 1
        ty = by + tall + 0.065 if over else by - 0.07
        tx = x + (wide / 2 - 0.4 if k == 2 else 0.0)  # the last part's words stand over its middle
        if k < 2:
            ax.plot([x + 0.005] * 2, [by + tall, by + tall + 0.02] if over else [by - 0.02, by],
                    color=style.SECONDARY, linewidth=style.LINE, zorder=3)
        t = _text(ax, tx, ty, said, "label", style.INK, fontweight="bold")
        _text(ax, tx + D.text_width(t) + 0.04, ty, words, "label", style.INK)
        x += wide


# ---- d: the age of the lists, by year of deposit ---------------------------------------------------------------


def census(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The releases the census's lists date to, by year of deposit (the year of the first public date, named over
    the years): for each year a row with a bar at every release, as tall as that release's share of the year's
    dated series, and the newest release published by the end of the year as a stepped line, with the releases not
    yet published on a grey ground: the horizontal gap from a year's bars to its step is the age of its lists (the
    bars and the step are said once, over the rows, and the age once, on the first row). Beside each row the median
    age at submission as a bar from zero with its number at the bar's end, each a row of the table of analyses made
    after the opening (`AFTER_YEAR`). The releases that the 10x Genomics references are made from stand out of the
    axis in black, so that the columns the lists gather in, and the year they move from one to the next, are told by
    their place."""
    stem = AFTER_YEAR.format(year="")
    medians = {int(name[len(stem):]): src.after(name).value for name in src.after_rows if name.startswith(stem)}
    y = D.heading(fig, "d", src.words(
        "the age at submission grows by {valc:survey.age_growth_months} months a year",
        bare="the age at submission grows with the year of publication"), left, top)
    y = D.note(fig, "black on the axis: the releases of 10x references", left + INDENT, y - 0.012)
    rows = src.table(SERIES_TABLE, reads=("pdat", "release", "release_mixed"))
    by_year: dict[int, Counter] = defaultdict(Counter)
    for r in rows:
        release = r["release"] or r["release_mixed"]
        if release:
            by_year[int(r["pdat"][:4])][int(release)] += 1
    years = sorted(by_year)
    first = min(min(c) for c in by_year.values())
    last = TARGET
    bars_w = 1.0
    ax_left, ax_right = left + 0.47, right - bars_w - 0.2
    axis_bottom = bottom + 0.2
    ax = place(fig, ax_left, axis_bottom, ax_right - ax_left, y - 0.19 - axis_bottom)
    ax.set_axis_off()
    n = len(years)
    ax.set_ylim(0, n + 0.15)
    vendor = {r: "dated" for r in vendor_releases(src.repository) if first <= r <= last}
    scale = D.ground(ax, first, last, y=0.0, organism=None, labels="fives", years=False, marked=vendor)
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
                    ha="right", va="center", fontsize=style.SIZE["small"], color=style.INK,
                    annotation_clip=False)
    ax.plot(step_x, step_y, color=style.INK, linewidth=0.9, zorder=4, solid_joinstyle="miter")
    # how to read a row: the bars' words over the rows' left end, and the step's where the step begins
    over = {"xytext": (0, 2.0), "textcoords": "offset points", "va": "bottom", "fontsize": style.SIZE["small"],
            "color": style.SECONDARY, "annotation_clip": False}
    ax.annotate("public in", (scale.span[0], n + 0.15), ha="right", **{**over, "xytext": (-4, 2.0)})
    ax.annotate("the year’s lists, by release", (scale.span[0], n + 0.15), ha="left",
                **{**over, "xytext": (3, 2.0)})
    ax.annotate("the newest release", (step_x[0], n + 0.15), ha="left", **{**over, "xytext": (-2, 2.0)})
    # the age of one row by the end of its public year, shown once on the first row: from the release most of its
    # lists date to, to its step (the newest release by that year’s end)
    first_year = years[0]
    mode = by_year[first_year].most_common(1)[0][0]
    a, b, yy = scale.x(mode) + 0.45, scale.x(newest[first_year]) + 0.5, n - 0.5
    if b - a > 3:
        ax.plot([a, b], [yy, yy], color=style.INK, linewidth=style.LINE, zorder=5, solid_capstyle="butt")
        for x in (a, b):
            ax.plot([x, x], [yy - 0.18, yy + 0.18], color=style.INK, linewidth=style.LINE, zorder=5)
        ax.annotate("age by the year’s end", (scale.x(mode) - 0.5, yy), xytext=(-1.5, 0), textcoords="offset points",
                    ha="right", va="center_baseline", fontsize=style.SIZE["small"], color=style.INK,
                    annotation_clip=False, bbox={"facecolor": style.PAPER, "edgecolor": "none", "pad": 0.3})
    # the grey ground, named once, on the row under the first
    if n > 1 and scale.span[1] - (scale.x(newest[years[1]]) + 0.5) > 8:
        ax.annotate("not yet published", (scale.x(newest[years[1]]) + 0.5, n - 1.5), xytext=(3, 0),
                    textcoords="offset points", ha="left", va="center", fontsize=style.SIZE["small"],
                    color=style.SECONDARY, annotation_clip=False)
    # the median age at submission, a bar from zero beside each row
    bx = place(fig, right - bars_w, axis_bottom, bars_w, y - 0.19 - axis_bottom)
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
        bx.add_patch(Rectangle((0, base + 0.16), m, 0.6, facecolor=style.SECONDARY, edgecolor="none", zorder=2))
        bx.annotate(f"{m:.0f}", (m, base + 0.46), xytext=(2.0, 0), textcoords="offset points", ha="left",
                    va="center", fontsize=style.SIZE["label"], fontweight="bold", color=style.INK,
                    annotation_clip=False)
    D.axis_title(bx, 0, n + 0.15, "median age at\nsubmission, months", xytext=(0, 2.0),
                 textcoords="offset points", ha="left", va="bottom", annotation_clip=False, linespacing=1.05)


# ---- f: the lists that data are joined to ----------------------------------------------------------------------


def _range(text: str) -> tuple[int, int]:
    low, _, high = text.partition("-")
    return int(low), int(high or low)


def _name(row: dict) -> str:
    """A named list's words on panel f: its short form (`SHORT`) or Extended Data Fig. 3a's (`ed3_dating.LABELS`),
    else its name up to its first bracket; a short form is refused where it has a word the list's name lacks."""
    label = SHORT.get(row["list_id"]) or LABELS.get(row["list_id"]) or row["name"].split(" (")[0]
    held = row["name"].lower()
    for word in label.replace(",", " ").split():
        if word.lower() not in held:
            raise ValueError(f"the name {label!r} of {row['list_id']} has a word its list's name lacks: {word!r}")
    return label


def in_use(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The lists that data are joined to, one row a list in order of date (the newest release its identifiers fit,
    then the oldest): each as the range of releases its identifiers fit; the lists written 6 or more years before the
    current release in black, the others in grey; 6 years before it is a dashed line from over the rows down to the
    last of the older lists, named at its top. The lists of `NAMED` are named beside their own rows, at the side
    `NAMED` gives, in room that no other row, name or line takes, with a short leader only where a name does not
    stand level with its row and close to it (the first row's name stands over it). The vocabulary whose
    identifiers fit no single release is drawn at its best range and at the release that, with it, holds nearly all
    its ids, joined by a hairline. On the row of a list whose developers publish its release (or pin a version from
    which it follows, or name an assembly) that release is an open box, as Extended Data Figure 3 draws it list by
    list (`ed3_dating.published`). Under the title one line of key: the box, with the count of the boxes that lie in
    their rows' ranges."""
    y = _title(fig, "f", src.words(
        "{vocabularies.six_years_or_more} of {vocabularies.lists_dated} gene lists in use are 6 or more years old",
        bare="gene lists in use are years old"), left, top, right)
    kw, kh = right - left - INDENT, style.LEAD["small"] + 0.02
    key = blank(fig, left + INDENT, y - kh, kw, kh, xlim=(0, kw), ylim=(0, kh))
    key.add_patch(Rectangle((0.02, kh / 2 - 0.028), 0.08, 0.056, facecolor="none", edgecolor=style.INK,
                            linewidth=0.5))
    _text(key, 0.14, kh / 2, src.words("developers’ release: in the range for {fig1.dating.holds} of "
                                       "{fig1.dating.checked}", bare="the developers’ release"), color=style.INK)
    y -= kh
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
    ax_left, foot = left + INDENT, bottom + 0.19
    ax_w, ax_h = right - ax_left - 0.03, y - 0.05 - foot
    ax = place(fig, ax_left, foot, ax_w, ax_h)
    ax.set_axis_off()
    n = len(table)
    head = n + 6.0  # the room over the first row, for its name and the dashed line's
    ax.set_ylim(-0.7, head)
    scale = D.ground(ax, first, last, y=-0.7, organism=None, labels="none", years=False)
    for r in (r for r in scale.shown if r % 10 == 0):  # every tenth release, as the shelf is labelled
        ax.annotate(str(r), (scale.x(r), -0.7), xytext=(0, -D.SPINE - 1.6), textcoords="offset points",
                    ha="center", va="top", fontsize=style.SIZE["small"], color=style.SECONDARY,
                    annotation_clip=False)
    D.axis_title(ax, scale.x(min(r for r in scale.shown if r % 10 == 0)), -0.7, "release",
                 xytext=(-8, -D.SPINE - 1.6), textcoords="offset points", ha="right", annotation_clip=False)
    rows = [(n - 0.5 - k, r) for k, r in enumerate(table)]
    ends: dict[float, tuple[float, float]] = {}  # a row's first and last drawn release
    for here, r in rows:
        color = style.INK if float(r["years_from_target"]) >= 6 else style.MUTED
        D.span(ax, scale, r["low"], r["high"], here, color=color, weight=1.0)
        lo, hi = scale.x(r["low"]) - 0.17, scale.x(r["high"]) + 0.17
        if r["list_id"] == mixed:
            D.span(ax, scale, second, second, here, color=color, weight=1.0)
            ax.plot([hi, scale.x(second) - 0.17], [here, here], color=color, linewidth=0.3, zorder=3)
            hi = scale.x(second) + 0.17
        if r["stated_in_range"] in ("yes", "no"):  # the release its developers publish: an open box on its row
            for group in runs(stated_releases(r["stated"], first)[0]):
                xa, xb = scale.x(group[0]) - 0.4, scale.x(group[-1]) + 0.4
                ax.add_patch(Rectangle((xa, here - 0.3), xb - xa, 0.6, facecolor="none", edgecolor=style.INK,
                                       linewidth=0.3, zorder=5, clip_on=False))
                lo, hi = min(lo, xa), max(hi, xb)
        ends[here] = (lo, hi)
    # 6 years before the current release: a dashed line from over the rows down to the last list older than that,
    # named at its top, where nothing else is drawn
    dates = _release_dates()
    six = max(r for r, d in dates.items() if (dates[last].year - d.year) * 12 + dates[last].month - d.month >= 72)
    edge = scale.x(six) + 0.5
    old = [here for here, r in rows if float(r["years_from_target"]) >= 6]
    line_foot = min(old) - 0.5 if old else -0.7
    ax.plot([edge, edge], [line_foot, head], color=style.SECONDARY, linewidth=style.LINE, dashes=(2.0, 1.6),
            zorder=1)
    ax.annotate("6 years ago", (edge, head), xytext=(3.0, -1.0), textcoords="offset points", ha="left", va="top",
                fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
    # the named lists, each beside its own row in room that nothing else takes
    per_inch = (head + 0.7) / ax_h                           # rows in an inch
    wide = (scale.span[1] - scale.span[0]) / ax_w            # releases in an inch
    clear = 0.055 * per_inch                                 # from a name's middle to the nearest row it keeps off
    named = [(here, r) for here, r in rows if r["list_id"] in NAMED]
    if len(named) != len(NAMED):
        raise ValueError("panel f: a list to name is not among the dated lists")
    taken: list[tuple[float, float, float]] = []  # the names placed: first release, last release, height

    def crossed(x0: float, y0: float, x1: float, y1: float, own: float) -> bool:
        """Whether a leader from (x0, y0) to (x1, y1) meets the range or the box of a row that is not its own."""
        for k in range(21):
            x, y = x0 + (x1 - x0) * k / 20, y0 + (y1 - y0) * k / 20
            if any(h != own and abs(h - y) < 0.6 and lo - 0.2 <= x <= hi + 0.2 for h, (lo, hi) in ends.items()):
                return True
        return False

    def beside(here: float, r: dict, side: int) -> tuple[float, float] | None:
        """Where a name stands beside its row: its near end (the start of a name at the right, the end of one at the
        left) and its height, the nearest to the row's own of those at which the name keeps `clear` off every other
        row, off the dashed line and off the names placed, stays on the axis, and is led to its row by a leader of
        at most 5 releases that meets no other row; None where there is none within two rows."""
        long = D.measure(fig, _name(r), "small", vector=True) * wide
        for step in (0.0, 0.5, 1.0, 1.5, 2.0):
            for at in ((here,) if not step else (here - side * step, here + side * step)):
                # a name's capitals stand higher over its middle than its foot stands under it
                reach = [ends[h] for h, _ in rows if 0.3 - clear <= h - at <= clear + 0.4] + [ends[here]]
                x = max(hi for _, hi in reach) + 1.2 if side == 1 else min(lo for lo, _ in reach) - 1.2
                a, b = (x, x + long) if side == 1 else (x - long, x)
                if a < scale.span[0] + 0.3 or b > scale.span[1] - 0.3:
                    continue
                if at + clear > line_foot and a - 0.8 < edge < b + 0.8:
                    continue
                if any(a < tb + 1.0 and ta < b + 1.0 and abs(at - th) < 2 * clear for ta, tb, th in taken):
                    continue
                bar = ends[here][1] + 0.3 if side == 1 else ends[here][0] - 0.3
                if abs(x - bar) > 5.0 or crossed(bar, here, x - 0.4 * side, at, here):
                    continue
                taken.append((a, b, at))
                return x, at
        return None

    for here, r in named:
        side = NAMED[r["list_id"]]
        if side == 0:  # the first row's name stands over it, with no leader
            if here != rows[0][0]:
                raise ValueError("panel f: only the first row is named over itself")
            x, at = scale.span[0] + 0.3, here + clear + 0.4
            taken.append((x, x + D.measure(fig, _name(r), "small", vector=True) * wide, at))
            ax.text(x, at, _name(r), fontsize=style.SIZE["small"], ha="left", va="center", color=style.INK, zorder=5)
            continue
        found = beside(here, r, side)
        if found is None:
            raise ValueError(f"panel f: no room beside its row for the name {_name(r)!r}")
        x, at = found
        bar = ends[here][1] + 0.3 if side == 1 else ends[here][0] - 0.3
        if at != here or abs(x - bar) > 2.0:  # a name level with its row and close to it needs no leader
            ax.plot([bar, x - 0.4 * side], [here, at], color=style.SECONDARY, linewidth=0.3, zorder=2)
        ax.text(x, at, _name(r), fontsize=style.SIZE["small"], ha="left" if side == 1 else "right", va="center",
                color=style.INK, zorder=5)


# ---- the sheet -------------------------------------------------------------------------------------------------


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner) on four rows: a and b; c,
    the width of the sheet; d, the centre, the width of the sheet; e and f. Drawn at the sizes of a sheet read at
    the printed width (`style.printed`)."""
    with style.printed():
        src = Sources(repository, data)
        fig = style.figure(HEIGHT)
        fig.canvas.draw()  # a renderer, for the widths of words
        right = style.WIDTH - 0.03
        top = HEIGHT - 0.04
        split = 2.78
        journey(fig, src, top=top, bottom=top - 1.14, left=LEFT, right=split + 0.34)
        pairs(fig, src, top=top, bottom=top - 1.14, left=split + 0.44, right=right)
        c_top = top - 1.14 - 0.11
        stated(fig, src, top=c_top, bottom=c_top - 0.5, left=LEFT, right=right)
        d_top = c_top - 0.5 - 0.1
        d_bottom = 2.13
        census(fig, src, top=d_top, bottom=d_bottom, left=LEFT, right=right - 0.01)
        estimators(fig, src, top=d_bottom - 0.11, bottom=0.04, left=LEFT, right=split + 0.06, letter="e",
                   against="genevintage")
        in_use(fig, src, top=d_bottom - 0.11, bottom=0.04, left=split + 0.18, right=right)
        return fig
