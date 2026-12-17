"""Extended Data Figure 2: the census in full. What Figure 2 summarizes of the census of public single-cell series,
drawn whole: what was examined and read, the forms of the lists, the age of the lists by organism, by shared
reference and against the newest 10x Genomics reference of the day, and the same census on a second archive and on
bulk series.

Eight panels on one sheet:

- a, what was read (`read`): the series of the universe by how their gene list can be reached, and under them, on
  the same scale, the series whose list can be reached, those that gave a list that could be read and those dated by
  a whole list; then, on a scale of their own, the lists read by what became of each;
- b, the series whose list can be reached, by year of deposit (`reach`);
- c, the forms of the lists (`forms`): series and lists by the identifiers a list carries, on a logarithmic count;
- d, e, f, the age of the lists on one axis of months: by organism (`organisms`); by shared reference, with the
  series that carry each and the share of dated series they cover together (`references`); and against the newest
  10x Genomics reference of the day (`vendor`); the marks of an age are keyed once, on a line under the three
  (`_age_key`);
- g, what three collections state and how old their lists are (`collections`): the census, a second archive's own
  single-cell studies and a seeded sample of bulk series;
- h, the releases the dated series of the three collections date to (`releases`), as small multiples on one axis of
  releases.

Sources: the census of the experiment `survey` (its analysis, `records/census/analysis_idtrack-{label}.json`, and its
table of dated series, `records/census/figure1_series.tsv`; docs/experiments/survey.md), read by their published
paths (`paper.sources`), and the census's own table of the vendor's packaged references (`survey.stated`). The dating
these panels draw is the dating by overlap, the census's instrument, which reads no answer of IDTrack and counts both
halves; the held-out twin of the analysis holds only IDTrack's own dating and its checks, which no panel of this
figure draws. A number printed is a stated key, or a count or a share of the census's record (the parts of panel a's
bars; in g the sizes of the collections and the two shares and the age that are not the census's own); every other
quantity is drawn.
"""
from __future__ import annotations

import re
import statistics
from pathlib import Path

from matplotlib.patches import Rectangle

from idtrack_reproducibility.paper import numbers
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources, median_interval, multiples, wilson
from idtrack_reproducibility.paper.keys import dating as K

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "draw"]

HEIGHT = 6.66
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 8
"""The number of lettered panels (a to h)."""
HEADLINE = ("The census in full: what was read, the forms of the lists, the age of the lists by organism, by "
            "shared reference and against the newest 10x Genomics reference, and the census on a second archive and "
            "on bulk series.")

_SERIES_TABLE = numbers.published("survey", "records/census/figure1_series.tsv")
"""Every series dated by overlap, one row per series and organism: its first public date, its release, the packaged
reference its lists are and its age in months to the first public date."""
_ORGANISMS = (("homo_sapiens", "human"), ("mus_musculus", "mouse"), ("sus_scrofa", "pig"),
              ("macaca_mulatta", "rhesus"), ("macaca_fascicularis", "cynomolgus"))
_REACH = (("alone", "ink", "a list of its own"), ("range", "dark", "in a matrix file"),
          ("table", "light", "only in a dense table"), ("none", "open", "no list"))
"""The reach of a series' list (the census's `reach`; docs/experiments/survey.md, "The frame"): its fill and words."""
_FORMS = (("ids_and_symbols", "gene IDs and names"), ("symbols_only", "names alone"),
          ("another_catalog", "other databases’ IDs"), ("ids_only", "gene IDs alone"),
          ("unread", "not parsed"))
"""The forms of a list (`front.forms_by_series`, `front.forms_lists`), in the order drawn."""
_LEFT, _MID, _RIGHT = 0.045, 1.83, style.WIDTH - 0.05
"""The sheet's left edge, the start of the right column and its right edge (inches): 0.04 in or more of margin."""
_INDENT = 0.16
"""A panel's title and its drawing stand this far right of its letter."""
_AGE = (-30.0, 132.0)
"""The months the age axis of panels d to g spans: a list can date to a release later than its series' first public
date (a series made public before the reference it was counted on), so the axis starts before zero."""
_SERIES_AXIS = (10.0, 10000.0)
"""The counts of series that the logarithmic axis of panels d to f spans."""
_SHOWN = 20
"""The shared references panel e draws: the largest, in the order they cover the dated series."""
_FILL = {"ink": style.INK, "dark": style.SECONDARY, "grey": style.MUTED, "light": style.SPINES[1],
         "open": style.PAPER}


def _text(ax, x: float, y: float, text: str, size: str = "small", color: str = style.SECONDARY, **kw):
    kw.setdefault("ha", "left")
    kw.setdefault("va", "center")
    return ax.text(x, y, text, fontsize=style.SIZE[size], color=color, linespacing=1.12, **kw)


def _width(ax, artist) -> float:
    """The width in inches of a drawn text."""
    return artist.get_window_extent(ax.figure.canvas.get_renderer()).width / ax.figure.dpi


def _box(ax, x: float, y: float, width: float, height: float, how: str, z: float = 3) -> None:
    """A segment of a bar on a blank axis in inches, filled as `how` says (`_FILL`; open: a grey outline)."""
    ax.add_patch(Rectangle((x, y), width, height, facecolor=_FILL[how],
                           edgecolor=style.SECONDARY if how == "open" else "none",
                           linewidth=0.5 if how == "open" else 0.0, zorder=z))


def _title(fig, letter: str, text: str, left: float, top: float, right: float, note: str | None = None) -> float:
    """A panel's heading with its title broken to the panel's width. Returns the height under it."""
    title = D.wrap(fig, text, right - left - _INDENT, "title", True, vector=True)
    return D.heading(fig, letter, title, left, top, note)


def _organism(name: str) -> str:
    return dict(_ORGANISMS).get(name, name.replace("_", " "))


# ---- a: what was read ------------------------------------------------------------------------------------------


def read(fig, src: Sources, top: float, bottom: float) -> None:
    """The series of the universe by the reach of their list, each part with its count and its words over it; under
    them, on the same scale of series, three bars from the left: the series whose list can be reached, those that
    gave a list that could be read, and those dated by a whole list, each with its count and its words at its end;
    then, on a scale of their own, the lists read from them by what became of each, keyed under the bar."""
    census = src.json(K.CENSUS)
    reach_, nd = census["reach"], census["front"]["not_dated"]
    y = D.heading(fig, "a", src.words("of {survey.universe} public single-cell series, {survey.series_dated} are "
                                      "dated by a whole gene list"), _LEFT, top)
    h = y - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, h, xlim=(0, style.WIDTH), ylim=(0, h))
    x0, x1, bar = _LEFT + _INDENT, _RIGHT, 0.075
    universe = reach_["universe"]
    per_series = (x1 - x0) / universe

    # the series of the universe by the reach of their list, the words over each part
    y1 = h - 0.2
    x = x0
    edges = []
    for key, how, words in _REACH:
        w = reach_["counts"][key] * per_series
        _box(ax, x, y1, w, bar, how)
        edges.append((x, x + w, D.count(reach_["counts"][key]), words))
        x += w
    for k, (a, b, count, words) in enumerate(edges):
        last = k == len(edges) - 1
        ty = y1 + bar + 0.06
        if last:  # the last part's words end at the bar's right end
            t = _text(ax, b, ty, words, ha="right")
            _text(ax, b - _width(ax, t) - 0.035, ty, count, color=style.INK, ha="right")
        else:
            at = a + (0.01 if k < 2 else 0.12)
            t = _text(ax, at, ty, count, color=style.INK)
            _text(ax, at + _width(ax, t) + 0.035, ty, words)
    # on the same scale: the series whose list can be reached, those read, those dated
    reached = reach_["counts"]["alone"] + reach_["counts"]["range"]
    flow = ((reached, f"{D.count(reached)} with a list that can be reached"),
            (src.raw("survey.symbols_only_of"), src.words("{survey.symbols_only_of} gave a list that could be parsed",
                                                          bare="gave a list that could be parsed")),
            (census["dated_series"], src.words("{survey.series_dated} dated by a whole list")))
    for k, (n, words) in enumerate(flow):
        yy = y1 - (k + 1) * 0.115
        if n is None:
            continue
        _box(ax, x0, yy, n * per_series, bar, "ink")
        _text(ax, x0 + n * per_series + 0.05, yy + bar / 2, words, color=style.INK)

    # the lists read from the series whose list can be reached, by what became of each, on their own scale
    y2 = y1 - 3 * 0.115 - 0.23
    of = nd["of"]
    per_list = (x1 - x0) / of
    whole = census["partial"]["whole"]["lists"]
    parts = (("ink", whole, src.words("{survey.width_dated_lists} whole, dated")),
             ("dark", nd["partial"], f"{D.count(nd['partial'])} partial, not used"),
             ("grey", nd["grch37"], f"{D.count(nd['grch37'])} of GRCh37, kept at release 75"),
             ("open", nd["lists"], src.words("{survey.not_dated_lists} not dated")))
    if sum(n for _, n, _ in parts) != of:
        raise ValueError("the census's lists read do not add up: whole, partial, GRCh37's and not dated")
    _text(ax, x0, y2 + bar + 0.06, src.words("the {survey.not_dated_of_lists} gene lists examined"),
          color=style.INK)
    x = x0
    for how, n, _ in parts:
        _box(ax, x, y2, n * per_list, bar, how)
        x += n * per_list
    x = x0
    for how, _, words in parts:
        _box(ax, x, y2 - 0.1, 0.06, 0.06, how)
        t = _text(ax, x + 0.085, y2 - 0.07, words, color=style.INK)
        x += 0.085 + _width(ax, t) + 0.13
    if y2 - 0.12 < 0:
        raise ValueError(f"panel a needs {0.12 - y2:.3f} in more")


# ---- b: the series whose list can be reached, by year -----------------------------------------------------------


def reach(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """For each year of the first public date with at least `least` series, the share of its series whose gene list
    can be reached (a list of its own or inside a matrix file), with its Wilson interval."""
    least = 100
    by_year = {int(y): v for y, v in src.json(K.CENSUS, "reach", "reachable_by_year").items() if v["n"] >= least}
    y = _title(fig, "b", "a growing share of series deposit a gene list that can be reached", left, top, right)
    ax = place(fig, left + 0.42, bottom + 0.17, right - left - 0.46, y - 0.07 - bottom - 0.17)
    years = sorted(by_year)
    for yr in years:
        v = by_year[yr]
        ax.add_patch(Rectangle((yr - 0.36, 0), 0.72, 1.0, facecolor=style.LANE, edgecolor="none", zorder=1))
        ax.add_patch(Rectangle((yr - 0.36, 0), 0.72, v["share"], facecolor=style.INK, edgecolor="none", zorder=2))
        lo, hi = wilson(v["k"], v["n"])
        ax.plot([yr, yr], [lo, hi], color=style.MUTED, linewidth=style.LINE, zorder=3)
    ax.set_xlim(years[0] - 0.6, years[-1] + 0.6)
    ax.set_ylim(0, 1)
    ax.set_yticks([0, 0.5, 1.0])
    ax.set_yticklabels(["0%", "50%", "100%"])
    ax.set_xticks([yr for yr in years if yr % 4 == years[-1] % 4])
    style.quiet(ax)
    ax.tick_params(labelsize=style.SIZE["small"], pad=1.2)


# ---- c: the forms of the lists ---------------------------------------------------------------------------------


def forms(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The series with a list read and their lists, by the identifiers a list carries, on a logarithmic count: the
    series as a black dot, the lists as a grey one, each on its row's hairline."""
    by_series = src.json(K.CENSUS, "front", "forms_by_series")
    by_list = src.json(K.CENSUS, "front", "forms_lists")
    y = _title(fig, "c", src.words("{survey.symbols_only_series} of {survey.symbols_only_of} series with a parsed "
                                   "list deposit names alone", bare="the forms of the deposited gene lists"),
               left, top, right)
    label = 1.08
    ax = place(fig, left + label, bottom + 0.29, right - left - label - 0.08, y - 0.04 - bottom - 0.29)
    ax.set_xscale("log")
    ax.set_xlim(0.6, 100000)
    ax.set_ylim(len(_FORMS), 0)
    for k, (key, words) in enumerate(_FORMS):
        yc = k + 0.5
        ax.plot([0.6, 100000], [yc, yc], color=style.HAIRLINE, linewidth=0.4, zorder=1)
        ax.plot([max(by_list.get(key, 0), 1)], [yc], marker="o", markersize=3.6, linestyle="none", zorder=3,
                markerfacecolor=style.MUTED, markeredgecolor="none", clip_on=False)
        ax.plot([max(by_series[key]["all"]["k"], 1)], [yc], marker="o", markersize=3.6, linestyle="none", zorder=4,
                markerfacecolor=style.INK, markeredgecolor="none", clip_on=False)
        ax.annotate(words, (0.6, yc), xytext=(-4, 0), textcoords="offset points", ha="right", va="center",
                    fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    ax.set_xticks([1, 100, 10000])
    ax.set_xticklabels(["1", "", "10,000"])
    ax.minorticks_off()
    style.quiet(ax)
    ax.tick_params(labelsize=style.SIZE["small"], pad=1.2)
    key = blank(fig, left, bottom, right - left, 0.11, xlim=(0, right - left), ylim=(0, 0.11))
    x = _INDENT + 0.04
    for color, words in ((style.INK, "series"), (style.MUTED, "their lists (log scale)")):
        key.plot([x], [0.055], marker="o", markersize=3.6, linestyle="none", markerfacecolor=color,
                 markeredgecolor="none")
        t = _text(key, x + 0.06, 0.055, words)
        x += 0.06 + _width(key, t) + 0.12


# ---- d, e, f: the age of the lists, on one axis of months ------------------------------------------------------


class _Columns:
    """Where an age panel's columns stand (inches from the sheet's left edge): the sub-labels' left edge, the labels'
    right edge, the axis of series (logarithmic), the cumulative share (None where the panel has none) and the age
    in months."""

    def __init__(self, left: float, label: float, series: tuple[float, float], cumulative, age) -> None:
        self.left, self.label, self.series, self.cumulative, self.age = left, label, series, cumulative, age


_WIDE = _Columns(_MID + _INDENT, _MID + 1.86, (_MID + 1.93, _MID + 2.3), (_MID + 2.39, _MID + 2.66),
                 (_MID + 2.76, _RIGHT - 0.03))
"""The columns of panel e, in the right column."""
_PLAIN = _Columns(_WIDE.left, _WIDE.label, _WIDE.series, None, _WIDE.age)
"""The columns of panel f: panel e's, without the cumulative share."""
_NARROW = _Columns(_LEFT + _INDENT, _LEFT + 0.78, (_LEFT + 0.84, _LEFT + 1.22), None, (_LEFT + 1.3, _MID - 0.14))
"""The columns of panel d, in the left column."""


def _age_rows(fig, rows: list[dict], top: float, bottom: float, c: _Columns, *, every: float,
              heads: tuple[str, str, str] | None = None, ticks: tuple[int, ...] = (0, 48, 96)) -> tuple:
    """The rows of an age panel from `top` to `bottom`: each row's label (and its grey sub-label in a column of its
    own, at the panel's left edge), its series as a dot on a logarithmic count (black, or grey), its cumulative
    share (where the columns have one) and its age as the median (a tick) with its 95 % interval (a thick black
    line) and a grey line from the tenth to the ninetieth percentile; `every`, the median of every dated series, a
    dashed hairline. `heads` are the words over the three columns; `ticks` the months the age axis names. Returns
    the axes (series, cumulative, age)."""
    n = len(rows)
    h = top - bottom
    sa = place(fig, c.series[0], bottom, c.series[1] - c.series[0], h)
    sa.set_xscale("log")
    sa.set_xlim(_SERIES_AXIS[0] * 0.6, _SERIES_AXIS[1] * 1.6)
    aa = place(fig, c.age[0], bottom, c.age[1] - c.age[0], h)
    aa.set_xlim(*_AGE)
    ca = place(fig, c.cumulative[0], bottom, c.cumulative[1] - c.cumulative[0], h) if c.cumulative else None
    axes = [a for a in (sa, ca, aa) if a is not None]
    for ax in axes:
        ax.set_ylim(n, 0)
    if ca is not None:
        ca.set_xlim(0, 1)
    for k, r in enumerate(rows):
        yc = k + 0.5
        filled = r.get("filled", True)
        sa.annotate(r["label"], (c.label / style.WIDTH, yc), xycoords=("figure fraction", "data"), ha="right",
                    va="center", fontsize=style.SIZE["small"], color=style.INK if filled else style.SECONDARY,
                    annotation_clip=False)
        if r.get("sub"):
            sa.annotate(r["sub"], (c.left / style.WIDTH, yc), xycoords=("figure fraction", "data"), ha="left",
                        va="center", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
        sa.plot(sa.get_xlim(), [yc, yc], color=style.HAIRLINE, linewidth=0.4, zorder=1)
        sa.plot([max(r["series"], _SERIES_AXIS[0])], [yc], marker="o", markersize=3.4, linestyle="none", zorder=3,
                markerfacecolor=style.INK if filled else style.MUTED, markeredgecolor="none", clip_on=False)
        if ca is not None:
            ca.add_patch(Rectangle((0, yc - 0.3), 1, 0.6, facecolor=style.LANE, edgecolor="none", zorder=1))
            ca.add_patch(Rectangle((0, yc - 0.3), r["cumulative"], 0.6, facecolor=style.MUTED, edgecolor="none",
                                   zorder=2))
        if r.get("p10") is not None:
            aa.plot([r["p10"], r["p90"]], [yc, yc], color=style.MUTED, linewidth=1.0, zorder=2,
                    solid_capstyle="butt")
        if r.get("median") is not None:
            aa.plot([r["lo"], r["hi"]], [yc, yc], color=style.INK, linewidth=2.2, zorder=3, solid_capstyle="butt")
            aa.plot([r["median"]] * 2, [yc - 0.36, yc + 0.36], color=style.INK, linewidth=0.9, zorder=4,
                    solid_capstyle="butt")
            if r.get("print"):
                aa.annotate(r["print"], (r["p10"], yc), xytext=(-2.5, 0), textcoords="offset points", ha="right",
                            va="center", fontsize=style.SIZE["small"], fontweight="bold", color=style.INK,
                            annotation_clip=False)
    aa.plot([every, every], [0, n], color=style.SECONDARY, linewidth=style.LINE, dashes=(2.0, 1.6), zorder=1)
    aa.plot([0, 0], [0, n], color=style.HAIRLINE, linewidth=style.LINE, zorder=0)
    if ca is not None:
        ca.plot([0.5, 0.5], [0, n], color=style.PAPER, linewidth=style.LINE, zorder=3)
    for ax in axes:
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", left=False, labelleft=False)
        style.quiet(ax)
    sa.set_xticks([10, 1000])
    sa.set_xticklabels(["10", "1,000"])
    sa.minorticks_off()
    aa.set_xticks(list(ticks))
    if ca is not None:
        ca.set_xticks([0, 1.0])
        ca.set_xticklabels(["0", "100%"])
    for ax in axes:
        ax.tick_params(axis="x", labelsize=style.SIZE["small"], pad=1.2)
    if heads:
        for ax, words in zip((sa, ca, aa), heads):
            if ax is not None:
                ax.annotate(words, (0.5, 1.0), xycoords="axes fraction", xytext=(0, 1.5), textcoords="offset points",
                            ha="center", va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY)
    return sa, ca, aa


def _forest(summary: dict) -> dict:
    return dict(median=summary["median"], lo=summary["lo"], hi=summary["hi"], p10=summary["p10"],
                p90=summary["p90"])


def _age_key(fig, src: Sources, bottom: float) -> None:
    """The marks of an age at the first public date (panels d to g), keyed on one line the width of the sheet whose foot
    is `bottom`: the median's tick, the thick black line of its 95 % interval, the grey line from the tenth to the
    ninetieth percentile, and the dashed line of every dated series' median."""
    tall = style.LEAD["small"]
    ax = blank(fig, 0.0, bottom, style.WIDTH, tall, xlim=(0, style.WIDTH), ylim=(0, tall))
    y = tall / 2
    x = _LEFT + _INDENT
    t = _text(ax, x, y, "age at the public date, d to g:")
    x += _width(ax, t) + 0.1
    ax.plot([x, x], [y - 0.04, y + 0.04], color=style.INK, linewidth=0.9)
    t = _text(ax, x + 0.05, y, "median", color=style.INK)
    x += 0.05 + _width(ax, t) + 0.14
    ax.plot([x, x + 0.16], [y, y], color=style.INK, linewidth=2.2, solid_capstyle="butt")
    t = _text(ax, x + 0.21, y, "95% CI", color=style.INK)
    x += 0.21 + _width(ax, t) + 0.14
    ax.plot([x, x + 0.16], [y, y], color=style.MUTED, linewidth=1.0, solid_capstyle="butt")
    t = _text(ax, x + 0.21, y, "10th to 90th percentile", color=style.INK)
    x += 0.21 + _width(ax, t) + 0.14
    ax.plot([x + 0.03, x + 0.03], [y - 0.045, y + 0.045], color=style.SECONDARY, linewidth=style.LINE,
            dashes=(2.0, 1.6))
    _text(ax, x + 0.09, y, src.words("all dated series, {survey.age_public_months} months", bare="all dated series"),
          color=style.INK)


def organisms(fig, src: Sources, top: float, bottom: float) -> None:
    """The age of the dated series' lists in each organism, with the series dated in it."""
    by = src.json(K.CENSUS, "age", "by_organism")
    every = src.json(K.CENSUS, "age", "all", "median")
    y = _title(fig, "d", "lists are years old in every organism", _LEFT, top, _MID - 0.1)
    rows = [dict(label=words, series=by[key]["n"], **_forest(by[key])) for key, words in _ORGANISMS if key in by]
    _age_rows(fig, rows, y - 0.16, bottom + 0.17, _NARROW, every=every, heads=("series", "", "age, months"),
              ticks=(0, 96))


def _vendor_release(name: str, organism: str) -> int | None:
    """The Ensembl release of the vendor's packaged reference that `name` (a deposit's words) names for `organism`,
    by the census's own patterns and the vendor's table (`survey.stated`: the patterns of a vendor's reference, and
    the release each package was made from); None where it names none of that organism."""
    from idtrack_reproducibility.experiments.survey import analysis, stated

    for key, pattern in stated.PATTERNS:
        if key not in analysis.REFERENCE_PATTERNS:
            continue
        found = pattern.search(name)
        if not found:
            continue
        genome = found.groupdict().get("genome")
        releases = {r for o, assembly, r in stated.VENDOR.get(found.group("package"), ())
                    if o == organism and (genome is None or assembly.lower() == genome.lower())}
        return releases.pop() if len(releases) == 1 else None
    return None


def references(fig, src: Sources, top: float, bottom: float) -> None:
    """The shared references in the order they cover the dated series (`coverage.top`, the first `_SHOWN` that the
    table of deposits' names holds): each with the name its deposits give it most often, its organism and release,
    the series that carry it, the share of dated series that it and the references above it cover, and the age of
    the series whose dated list it is; a reference the table of deposits' names (`front.packaged_references.top`,
    the largest by series) does not hold is not drawn. A reference's dot and its name are black where its deposits
    name it most often as the 10x Genomics reference of its own organism and release (the census's arbiter's rule),
    and grey otherwise (never the open circle, which marks IDTrack given no release)."""
    cover = src.json(K.CENSUS, "coverage")
    named = src.json(K.CENSUS, "front", "packaged_references", "top")
    ages: dict[str, list[int]] = {}
    for r in src.table(_SERIES_TABLE, reads=("reference_key", "age_months")):
        if r["age_months"]:
            ages.setdefault(r["reference_key"], []).append(int(r["age_months"]))
    y = _title(fig, "e", src.words("{valc:survey.packaged_share}% of dated series carry one of "
                                   "{survey.packaged_references} shared references",
                                   bare="the shared references, by the series that carry them"), _MID, top, _RIGHT,
               "the largest, by the series they cover; black: named most often as its\n"
               "release’s 10x Genomics reference; a name repeated: distinct gene sets")
    rows = []
    for ref in cover["top"]:
        same = [p for p in named if p["organism"] == ref["organism"] and p["band"] == ref["band"]
                and p["genes"] == ref["genes"] and p["series"] == ref["series"]]
        if len(same) != 1:  # the table of names holds the largest references by series, not by cover
            continue
        name = same[0]["named_by_deposits"][0][0] if same[0]["named_by_deposits"] else None
        if name:  # the vendor's folder of a package (refdata-gex-GRCh38-2020-A) is the package (GRCh38-2020-A)
            name = re.sub(r"^refdata-(?:cellranger-|gex-)", "", name)
        band = ref["band"]
        release = _vendor_release(name, ref["organism"]) if name else None
        filled = release is not None and band[0] <= release <= band[1]
        vals = sorted(ages.get(ref["key"], []))
        row = dict(label=name or "named by none", series=ref["series"], filled=filled,
                   sub=f"{_organism(ref['organism'])}, " + (str(band[0]) if band[0] == band[1] else
                                                             f"{band[0]}–{band[1]}"),
                   cumulative=ref["cumulative_share"])
        if len(vals) >= 10:
            lo, hi = median_interval(vals)
            q = statistics.quantiles(vals, n=10, method="inclusive")
            row.update(median=statistics.median(vals), lo=lo, hi=hi, p10=q[0], p90=q[-1])
        rows.append(row)
    _age_rows(fig, rows[:_SHOWN], y - 0.16, bottom + 0.17, _WIDE, every=src.json(K.CENSUS, "age", "all", "median"),
              heads=("series (log)", "covered", "age, months"))


def vendor(fig, src: Sources, top: float, bottom: float) -> None:
    """The dated series by the release their list dates to, against the 10x Genomics references: the release of the
    newest reference of their day, of an older one, or a release that no such reference was made from; the series in
    each and the age of their lists."""
    lag = src.json(K.CENSUS, "age", "vendor_lag")
    y = _title(fig, "f", src.words("on the newest 10x reference of their day, lists are still "
                                   "{valc:survey.age_newest_reference_months} months old",
                                   bare="the age against the newest 10x reference of the day"), _MID, top, _RIGHT)
    rows = [dict(label=src.words("the day’s newest 10x reference ({aft:after.survey.vendor_lag.at_newest_vendor})"),
                 series=lag["at_newest_vendor"]["k"], print=src.words("{valc:survey.age_newest_reference_months}"),
                 **_forest(lag["age_at_newest"])),
            dict(label=src.words("an older 10x reference ({aft:after.survey.vendor_lag.at_older_vendor})"),
                 series=lag["at_older_vendor"]["k"], **_forest(lag["age_at_older"])),
            dict(label=src.words("no 10x reference ({aft:after.survey.vendor_lag.not_vendor})"),
                 series=lag["not_vendor"]["k"], **_forest(lag["age_not_vendor"]))]
    _age_rows(fig, rows, y - 0.05, bottom + 0.17, _PLAIN, every=src.json(K.CENSUS, "age", "all", "median"),
              heads=("series (log)", "", "age, months"))


# ---- g, h: a second archive and bulk series --------------------------------------------------------------------


def collections(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The census, a second archive's own single-cell studies and a seeded sample of bulk series, each with its number
    of series or studies: the share that states the release by the census's fixed patterns (with its interval) and
    the age of the dated lists at the first public date (the median with its interval and the tenth to ninetieth
    percentile; not measured for the second archive). Under the title, the census's share by a sample of its entries
    read by hand (the share Figure 2c draws), so that the share by fixed patterns is not read for it."""
    census = src.json(K.CENSUS)
    ae, bulk = census["arrayexpress"], census["bulk"]
    states = census["front"]["statements"]["states_release"]["all"]
    y = _title(fig, "g", "few series state the release in each of 3 collections", left, top, right,
               src.words("the census: {aft:after.survey.unstated_entries.universe.states_release} by a sample read "
                         "by hand"))
    rows = [("GEO, single-cell", src.words("the census, {survey.universe}", bare="the census"), states,
             census["age"]["all"]),
            ("ArrayExpress", f"{D.count(ae['stated']['n'])} single-cell", ae["stated"], None),
            ("GEO, bulk", f"a sample of {D.count(bulk['states_release']['n'])}", bulk["states_release"], bulk["age"])]
    label = 1.02
    gap = 0.12
    width = (right - left - label - gap - 0.05) / 2
    h = y - 0.27 - bottom - 0.17
    st = place(fig, left + label, bottom + 0.17, width, h)
    ag = place(fig, left + label + width + gap, bottom + 0.17, width, h)
    st.set_xlim(0, 0.3)
    ag.set_xlim(_AGE[0], 150)
    n = len(rows)
    for ax in (st, ag):
        ax.set_ylim(n, 0)
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", left=False, labelleft=False)
        style.quiet(ax)
    st.set_xticks([0, 0.15, 0.3])
    st.set_xticklabels(["0", "15", "30%"])
    ag.set_xticks([0, 48, 96])
    for ax in (st, ag):
        ax.tick_params(axis="x", labelsize=style.SIZE["small"], pad=1.2)
    for ax, words in ((st, "state the release\n(by patterns alone)"), (ag, "age, months")):
        ax.annotate(words, (0.5, 1.0), xycoords="axes fraction", xytext=(0, 1.5), textcoords="offset points",
                    ha="center", va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY, linespacing=1.05)
    ag.plot([0, 0], [0, n], color=style.HAIRLINE, linewidth=style.LINE, zorder=0)
    for k, (words, sub, share, age) in enumerate(rows):
        yc = k + 0.5
        st.annotate(words, (0, yc - 0.2), xytext=(-4, 0), textcoords="offset points", ha="right", va="center",
                    fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)
        st.annotate(sub, (0, yc + 0.22), xytext=(-4, 0), textcoords="offset points", ha="right", va="center",
                    fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
        st.add_patch(Rectangle((0, yc - 0.24), 0.3, 0.48, facecolor=style.LANE, edgecolor="none", zorder=1))
        st.add_patch(Rectangle((0, yc - 0.24), share["share"], 0.48, facecolor=style.INK, edgecolor="none",
                               zorder=2))
        st.plot([share["lo"], share["hi"]], [yc] * 2, color=style.MUTED, linewidth=style.LINE, zorder=3)
        # the census's share by its row of the table of analyses, in bold; the two others as the census's record
        # gives them, to the same decimal
        st.annotate(src.words("{aft:after.survey.states_release_share}") if k == 0 else D.percent(share["share"], 1),
                    (share["hi"], yc), xytext=(2.5, 0), textcoords="offset points", ha="left", va="center",
                    fontsize=style.SIZE["small"], fontweight="bold" if k == 0 else "normal", color=style.INK,
                    annotation_clip=False)
        if age is None:
            ag.annotate("not measured", (0, yc), xytext=(2, 0), textcoords="offset points", ha="left", va="center",
                        fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
            continue
        ag.plot([age["p10"], age["p90"]], [yc] * 2, color=style.MUTED, linewidth=1.0, zorder=2,
                solid_capstyle="butt")
        ag.plot([age["lo"], age["hi"]], [yc] * 2, color=style.INK, linewidth=2.2, zorder=3, solid_capstyle="butt")
        ag.plot([age["median"]] * 2, [yc - 0.3, yc + 0.3], color=style.INK, linewidth=0.9, zorder=4)
        ag.annotate(src.words("{survey.age_public_months}") if k == 0 else f"{age['median']:.0f}",
                    (age["p90"], yc), xytext=(2.5, 0), textcoords="offset points", ha="left", va="center",
                    fontsize=style.SIZE["small"], fontweight="bold" if k == 0 else "normal", color=style.INK,
                    annotation_clip=False)


def releases(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """For each collection, the share of its dated series at each release their lists date to (a series at the
    newest release of its range; a series whose lists' ranges do not meet at the newest of them), each row scaled to
    its largest bar, as small multiples on one axis of releases."""
    census = src.json(K.CENSUS)
    rows = [("GEO, single-cell", {int(r): v["series"] for r, v in census["age"]["by_release"].items()}),
            ("ArrayExpress, single-cell", {int(r): n for r, n in census["arrayexpress"]["releases"].items()}),
            ("GEO, bulk", {int(r): n for r, n in census["bulk"]["releases"].items()})]
    first = min(min(c) for _, c in rows)
    last = max(max(c) for _, c in rows)
    y = _title(fig, "h", "single-cell lists gather at a few releases; bulk lists spread over all", left, top, right,
               "dated series by release; each row scaled to its tallest bar")
    heights = [0.2] * len(rows)
    axes, scale = multiples(fig, left + 0.5, bottom + 0.29, right - left - 0.56, heights, first, last,
                            gap=0.07, organism=None, labels="ends", years=False)
    for ax, (words, counts) in zip(axes, rows):
        total = sum(counts.values())
        most = max(counts.values()) / total
        for release, n in counts.items():
            ax.add_patch(Rectangle((scale.x(release) - 0.36, 0), 0.72, (n / total) / most * 0.86,
                                   facecolor=style.INK, edgecolor="none", zorder=3))
        ax.text(scale.x(first) - 0.4, 0.98, words, fontsize=style.SIZE["small"], color=style.INK, ha="left",
                va="top")
    D.axis_title(axes[-1], scale.x(first) - 0.5, 0.0, "release", xytext=(-6, -D.SPINE - 1.6),
                 textcoords="offset points", ha="right", annotation_clip=False)


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner): a over the width of the
    sheet; b, c and d in the left column beside e and f in the right; the key of the ages; g and h. Drawn at the
    sizes of a sheet read at the printed width (`style.printed`)."""
    with style.printed():
        src = Sources(repository, data)
        fig = style.figure(HEIGHT)
        fig.canvas.draw()  # a renderer, for the widths of words
        a_bottom = HEIGHT - 0.045 - 1.05
        read(fig, src, top=HEIGHT - 0.045, bottom=a_bottom)
        top = a_bottom - 0.1
        foot = 1.78  # the foot of the two columns, over the key of the ages
        reach(fig, src, top=top, bottom=top - 1.17, left=_LEFT, right=_MID - 0.1)
        forms(fig, src, top=top - 1.27, bottom=top - 2.44, left=_LEFT, right=_MID - 0.1)
        organisms(fig, src, top=top - 2.54, bottom=foot)
        references(fig, src, top=top, bottom=foot + 0.87)
        vendor(fig, src, top=foot + 0.77, bottom=foot)
        _age_key(fig, src, foot - 0.15)
        collections(fig, src, top=foot - 0.24, bottom=0.04, left=_LEFT, right=2.42)
        releases(fig, src, top=foot - 0.24, bottom=0.04, left=2.56, right=_RIGHT)
        _no_faint_type(fig)
        return fig


def _no_faint_type(fig) -> None:
    """Type is never set in the faintest grey: any text drawn in the muted grey (the years under a shelf) takes the
    grey of the notes."""
    from matplotlib.colors import to_hex
    from matplotlib.text import Text

    for t in fig.findobj(Text):
        if to_hex(t.get_color()) == style.MUTED:
            t.set_color(style.SECONDARY)
