"""Extended Data Figure 2: the census in full. What Figure 2 summarizes of the census of public single-cell series,
drawn whole: what was examined and read, the forms of the lists, the age of the lists by organism, by packaged
reference and against the vendor's newest reference of the day, and the same census on a second archive and on bulk
series.

Eight panels on one sheet:

- a, what was read (`read`): every series of the universe by how its gene list can be reached, the lists read from
  it by what became of each, and the series dated by their whole lists, as three bars joined where one feeds the
  next;
- b, the series whose list could be read, by year of deposit (`reach`);
- c, the forms of the lists (`forms`): series and lists by the identifiers they carry, on a logarithmic count;
- d, e, f, the age of the lists on one axis of months: by organism (`organisms`), by packaged reference, with the
  series that carry each and the share of dated series they cover together (`references`), and against the vendor's
  newest packaged reference of the day (`vendor`);
- g, what three collections state and how old their lists are (`collections`): the census, a second archive's
  single-cell studies and a seeded sample of bulk series;
- h, the releases the dated series of the three collections date to (`releases`), as small multiples on one shelf.

Sources: the census of the experiment `survey` (its analysis, `records/census/analysis_idtrack-{label}.json`, and its
table of dated series, `records/census/figure1_series.tsv`; docs/experiments/survey.md), read by their published
paths (`paper.sources`). The dating these panels draw is the dating by overlap, the census's instrument, which reads
no answer of IDTrack and counts both halves; the held-out twin of the analysis holds only IDTrack's own dating and its
checks, which no panel of this figure draws. A number printed is a stated key; every other quantity is drawn.
"""
from __future__ import annotations

import math
import statistics
from pathlib import Path

from matplotlib.patches import Polygon, Rectangle

from idtrack_reproducibility.paper import numbers
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources, median_interval, multiples, wilson
from idtrack_reproducibility.paper.keys import dating as K

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "draw"]

HEIGHT = 6.62
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 8
"""The number of lettered panels (a to h)."""
HEADLINE = ("The census in full: what was read, the forms of the lists, the age of the lists by organism, by "
            "packaged reference and against the vendor's newest reference, and the census on a second archive and on "
            "bulk series.")
PUBLISHED = True
"""Every table the figure reads is in the repository: it draws whole without the data root, awaiting nothing."""

_SERIES_TABLE = numbers.published("survey", "records/census/figure1_series.tsv")
"""Every series dated by overlap, one row per series and organism: its first public date, its release, the packaged
reference its lists are and its age in months to the first public date."""
_ORGANISMS = (("homo_sapiens", "human"), ("mus_musculus", "mouse"), ("sus_scrofa", "pig"),
              ("macaca_mulatta", "rhesus macaque"), ("macaca_fascicularis", "cynomolgus macaque"))
_REACH = (("alone", "ink", "a list of its own"), ("range", "dark", "a list inside a matrix file"),
          ("table", "light", "genes only in a dense table"), ("none", "open", "no gene list"))
"""The reach of a series' list (the census's `reach`, docs/experiments/survey.md, "The frame"): its words and fill."""
_FORMS = (("ids_and_symbols", "gene ids and symbols"), ("symbols_only", "symbols alone"),
          ("another_catalog", "another database's identifiers"), ("ids_only", "gene ids alone"),
          ("unread", "not read"))
"""The forms of a list (`front.forms_by_series`, `front.forms_lists`), in the order drawn."""
_LEFT, _MID, _RIGHT = style.MARGIN, 2.16, style.WIDTH - 0.03
"""The sheet's left edge, the start of the right column and its right edge (inches)."""
_AGE = (-30.0, 132.0)
"""The months that the age axis of panels d to f spans: a list can date to a release later than its series' first
public date (a series updated after it was made public), so the axis starts before zero."""
_SERIES_AXIS = (10.0, 10000.0)
"""The counts of series that the logarithmic axis of panels d to f spans."""
_WHITE_ON = {"ink": style.INK, "dark": style.SECONDARY, "grey": style.MUTED, "light": style.SPINES[1],
             "open": style.PAPER}


def _text(ax, x: float, y: float, text: str, size: str = "small", color: str = style.SECONDARY, **kw):
    kw.setdefault("ha", "left")
    kw.setdefault("va", "center")
    return ax.text(x, y, text, fontsize=style.SIZE[size], color=color, linespacing=1.12, **kw)


def _width(ax, artist) -> float:
    """The width in inches of a drawn text."""
    return artist.get_window_extent(ax.figure.canvas.get_renderer()).width / ax.figure.dpi


def _box(ax, x: float, y: float, width: float, height: float, how: str, z: float = 3) -> None:
    """A segment of a bar on a blank axis in inches, filled as `how` says (`_WHITE_ON`; open: a grey outline)."""
    ax.add_patch(Rectangle((x, y), width, height, facecolor=_WHITE_ON[how],
                           edgecolor=style.SECONDARY if how == "open" else "none",
                           linewidth=0.5 if how == "open" else 0.0, zorder=z))


def _organism(name: str) -> str:
    return dict(_ORGANISMS).get(name, name.replace("_", " "))


# ---- a: what was read ------------------------------------------------------------------------------------------


def read(fig, src: Sources, top: float, bottom: float) -> None:
    """The series of the universe by the reach of their list, the lists read from those whose list can be reached by
    what became of each, and the series dated by their whole lists: three bars, the first and the last on one scale
    of series, the middle on its own scale of lists, joined where one feeds the next."""
    census = src.json(K.CENSUS)
    reach, nd = census["reach"], census["front"]["not_dated"]
    y = D.heading(fig, "a", src.words("{survey.universe} public single-cell series examined, {survey.not_dated_of_lists}"
                                      " gene lists read from them, {survey.series_dated} series dated by their whole"
                                      " lists"), _LEFT, top,
                  "every series of a query for single-cell work on 30 November 2026; up to three lists a series, one per "
                  "sample; a list is whole when it holds nine in ten protein-coding genes of the release it fits best")
    h = y - 0.04 - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, h, xlim=(0, style.WIDTH), ylim=(0, h))
    x0, x1, bar = 0.78, style.WIDTH - 0.06, 0.085
    universe = reach["universe"]
    per_series = (x1 - x0) / universe

    # the series of the universe by reach
    y1 = h - 0.1
    _text(ax, x0 - 0.06, y1 + bar / 2, "series", "label", style.INK, ha="right")
    x = x0
    segments = []
    for key, how, words in _REACH:
        w = reach["counts"][key] * per_series
        _box(ax, x, y1, w, bar, how)
        segments.append((x, w, words))
        x += w
    for sx, w, words in segments:
        _text(ax, sx + 0.015, y1 + bar + 0.055, words, "small", style.SECONDARY, va="center")
    reachable = (reach["counts"]["alone"] + reach["counts"]["range"]) * per_series

    # the lists read from the series whose list can be reached
    y2 = y1 - 0.34
    of = nd["of"]
    per_list = (x1 - x0) / of
    whole = census["partial"]["whole"]["lists"]
    parts = (("whole", whole, "ink"), ("partial", nd["partial"], "dark"), ("grch37", nd["grch37"], "grey"),
             ("not dated", nd["lists"], "open"))
    if sum(n for _, n, _ in parts) != of:
        raise ValueError("the census's lists read do not add up: whole, partial, GRCh37's and not dated")
    ax.add_patch(Polygon([(x0, y1), (x0 + reachable, y1), (x1, y2 + bar), (x0, y2 + bar)], closed=True,
                         facecolor=style.BAND, edgecolor="none", zorder=1))
    _text(ax, x0 + reachable + 0.05, (y1 + y2 + bar) / 2 - 0.01, "read from the series whose list can be reached",
          "small", style.SECONDARY)
    _text(ax, x0 - 0.06, y2 + bar / 2, "lists", "label", style.INK, ha="right")
    x, at = x0, {}
    for name, n, how in parts:
        w = n * per_list
        _box(ax, x, y2, w, bar, how)
        at[name] = (x, w)
        x += w
    # the lists' words under the bar: the whole lists at their start, the three small parts from the right end
    wx, ww = at["whole"]
    _text(ax, wx + 0.015, y2 - 0.065, src.words("{survey.width_dated_lists} whole lists, dated"), "small", style.INK)
    rx = x1
    words = {"partial": "partial: dated, not used", "grch37": "GRCh37's, frozen",
             "not dated": src.words("{survey.not_dated_lists} not dated: other databases' identifiers, other "
                                    "organisms, unreadable")}
    ty = y2 - 0.065
    for name in ("not dated", "grch37", "partial"):
        sx, w = at[name]
        t = _text(ax, rx, ty, words[name], "small", style.SECONDARY, ha="right")
        ax.plot([sx + w / 2] * 2, [y2, ty + 0.035], color=style.MUTED, linewidth=style.LINE, zorder=2)
        rx -= _width(ax, t) + 0.12
        ty -= 0.0
    # the series dated by their whole lists, on the series' scale
    y3 = y2 - 0.3
    dated = census["dated_series"]
    ax.add_patch(Polygon([(wx, y2), (wx + ww, y2), (x0 + dated * per_series, y3 + bar), (x0, y3 + bar)], closed=True,
                         facecolor=style.BAND, edgecolor="none", zorder=1))
    _text(ax, x0 - 0.06, y3 + bar / 2, "series", "label", style.INK, ha="right")
    _box(ax, x0, y3, dated * per_series, bar, "ink")
    _text(ax, x0 + dated * per_series + 0.05, y3 + bar / 2,
          src.words("{survey.series_dated} series dated by their whole lists (same scale as the series above)"),
          "small", style.INK)


# ---- b: the series whose list could be read, by year --------------------------------------------------------------


def reach(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """For each year of the first public date with at least `least` series, the share of its series whose gene list
    can be reached (a list of its own or inside a matrix file), with its Wilson interval."""
    least = 100
    by_year = {int(y): v for y, v in src.json(K.CENSUS, "reach", "reachable_by_year").items() if v["n"] >= least}
    y = D.heading(fig, "b", "the series whose gene list can be read,\nby year of deposit", left, top,
                  f"a list of its own or inside a matrix file; years with\n{least} series or more; 95% interval (Wilson)")
    ax = place(fig, left + 0.3, bottom + 0.17, right - left - 0.36, y - 0.08 - bottom - 0.17)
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
    ax.set_xticks([yr for yr in years if yr % 2 == 0])
    ax.tick_params(axis="x", labelsize=style.SIZE["small"])
    style.quiet(ax)


# ---- c: the forms of the lists ---------------------------------------------------------------------------------


def forms(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The series with a list read and their lists, by the identifiers a list carries, on a logarithmic count: the
    series as an ink bar, the lists as a grey bar under it."""
    by_series = src.json(K.CENSUS, "front", "forms_by_series")
    by_list = src.json(K.CENSUS, "front", "forms_lists")
    y = D.heading(fig, "c", "the forms of the deposited gene lists", left, top,
                  src.words("{survey.symbols_only_of} series with a list read (ink), and their lists\n(grey); "
                            "logarithmic count"))
    label = 1.02
    ax = place(fig, left + label, bottom + 0.15, right - left - label - 0.06, y - 0.06 - bottom - 0.15)
    ax.set_xscale("log")
    ax.set_xlim(1, 100000)
    ax.set_ylim(len(_FORMS), 0)
    for k, (key, words) in enumerate(_FORMS):
        yc = k + 0.5
        ax.add_patch(Rectangle((1, yc - 0.34), 100000, 0.5, facecolor=style.LANE, edgecolor="none", zorder=1))
        series = by_series[key]["all"]["k"]
        ax.add_patch(Rectangle((1, yc - 0.34), max(series, 1) - 1, 0.5, facecolor=style.INK, edgecolor="none",
                               zorder=2))
        lists = by_list.get(key, 0)
        ax.add_patch(Rectangle((1, yc + 0.2), max(lists, 1) - 1, 0.2, facecolor=style.MUTED, edgecolor="none",
                               zorder=2))
        ax.annotate(words, (1, yc), xytext=(-4, 0), textcoords="offset points", ha="right", va="center",
                    fontsize=style.SIZE["tick"], color=style.INK, annotation_clip=False)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    ax.set_xticks([1, 10, 100, 1000, 10000, 100000])
    ax.set_xticklabels(["1", "10", "100", "1,000", "10,000", ""])
    ax.minorticks_off()
    style.quiet(ax)


# ---- d, e, f: the age of the lists, on one axis of months ------------------------------------------------------


class _Columns:
    """The columns that panels d, e and f share in the right column (inches): the labels' right edge, the axis of
    series (logarithmic), the cumulative share (panel e alone) and the age in months."""

    label = _MID + 1.0
    series = (_MID + 1.06, _MID + 1.62)
    cumulative = (_MID + 1.74, _MID + 2.12)
    age = (_MID + 2.25, _RIGHT)


def _age_rows(fig, rows: list[dict], top: float, bottom: float, *, cumulative: bool = False, ticks: bool = True,
              heads: bool = False, every: float | None = None):
    """The rows of an age panel from `top` to `bottom`: each row's label (and its grey sub-label), its series as a
    bar on a logarithmic count (filled or open), its cumulative share (with `cumulative`) and its age as the median
    (a tick) with its 95 % interval and a grey line from the tenth to the ninetieth percentile. `every` draws the
    median of every dated series as a dashed hairline. Returns the axes (series, cumulative, age)."""
    c = _Columns
    n = len(rows)
    h = top - bottom
    pitch = h / n
    sa = place(fig, c.series[0], bottom, c.series[1] - c.series[0], h)
    sa.set_xscale("log")
    sa.set_xlim(*_SERIES_AXIS)
    sa.set_ylim(n, 0)
    aa = place(fig, c.age[0], bottom, c.age[1] - c.age[0], h)
    aa.set_xlim(*_AGE)
    aa.set_ylim(n, 0)
    ca = None
    if cumulative:
        ca = place(fig, c.cumulative[0], bottom, c.cumulative[1] - c.cumulative[0], h)
        ca.set_xlim(0, 1)
        ca.set_ylim(n, 0)
    for k, r in enumerate(rows):
        yc = k + 0.5
        sa.annotate(r["label"], (_SERIES_AXIS[0], yc - (0.13 if r.get("sub") and pitch > 0.13 else 0)),
                    xytext=(-4, 0), textcoords="offset points", ha="right", va="center",
                    fontsize=style.SIZE["tick" if pitch > 0.1 else "small"], color=style.INK, annotation_clip=False,
                    fontweight="bold" if r.get("bold") else "normal")
        if r.get("sub"):
            sa.annotate(r["sub"], (_SERIES_AXIS[0], yc + 0.22 if pitch > 0.13 else yc),
                        xytext=(-4 if pitch > 0.13 else -48, 0), textcoords="offset points", ha="right",
                        va="center", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
        sa.add_patch(Rectangle((_SERIES_AXIS[0], yc - 0.28), _SERIES_AXIS[1], 0.56, facecolor=style.LANE,
                               edgecolor="none", zorder=1))
        filled = r.get("filled", True)
        sa.add_patch(Rectangle((_SERIES_AXIS[0], yc - 0.28), max(r["series"], _SERIES_AXIS[0]) - _SERIES_AXIS[0],
                               0.56, facecolor=style.INK if filled else style.PAPER,
                               edgecolor=style.INK if not filled else "none", linewidth=0.5, zorder=2))
        if ca is not None and r.get("cumulative") is not None:
            ca.add_patch(Rectangle((0, yc - 0.28), 1, 0.56, facecolor=style.LANE, edgecolor="none", zorder=1))
            ca.add_patch(Rectangle((0, yc - 0.28), r["cumulative"], 0.56, facecolor=style.MUTED, edgecolor="none",
                                   zorder=2))
        if r.get("p10") is not None:
            aa.plot([r["p10"], r["p90"]], [yc, yc], color=style.MUTED, linewidth=1.1, zorder=2, solid_capstyle="butt")
        if r.get("median") is not None:
            if r.get("lo") is not None:
                aa.plot([r["lo"], r["hi"]], [yc, yc], color=style.INK, linewidth=2.2, zorder=3,
                        solid_capstyle="butt")
            aa.plot([r["median"]] * 2, [yc - 0.34, yc + 0.34], color=style.INK, linewidth=1.0, zorder=4,
                    solid_capstyle="butt")
            if r.get("print"):
                aa.annotate(r["print"], (r["hi"] if r.get("hi") is not None else r["median"], yc), xytext=(3, 0),
                            textcoords="offset points", ha="left", va="center", fontsize=style.SIZE["small"],
                            fontweight="bold", color=style.INK, annotation_clip=False)
        elif r.get("missing"):
            aa.annotate(r["missing"], (0, yc), ha="left", va="center", fontsize=style.SIZE["small"],
                        color=style.SECONDARY, annotation_clip=False)
    if every is not None:
        aa.plot([every, every], [0, n], color=style.SECONDARY, linewidth=style.LINE, dashes=(2.0, 1.6), zorder=1)
    aa.plot([0, 0], [0, n], color=style.HAIRLINE, linewidth=style.LINE, zorder=0)
    for ax in (sa, aa) + ((ca,) if ca is not None else ()):
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", left=False, labelleft=False)
        style.quiet(ax)
        if not ticks:
            ax.tick_params(axis="x", labelbottom=False)
    sa.set_xticks([10, 100, 1000, 10000])
    sa.set_xticklabels(["10", "", "1,000", ""])
    sa.minorticks_off()
    aa.set_xticks([0, 24, 48, 72, 96, 120])
    if ca is not None:
        ca.set_xticks([0, 0.5, 1.0])
        ca.set_xticklabels(["0%", "50%", "100%"])
    for ax in (sa, aa) + ((ca,) if ca is not None else ()):
        ax.tick_params(axis="x", labelsize=style.SIZE["small"], pad=1.2)
    return sa, ca, aa


def _forest(summary: dict) -> dict:
    return dict(median=summary["median"], lo=summary["lo"], hi=summary["hi"], p10=summary["p10"],
                p90=summary["p90"])


def organisms(fig, src: Sources, top: float, bottom: float) -> None:
    """The age of the dated series' lists in each organism, with the series dated in it."""
    by = src.json(K.CENSUS, "age", "by_organism")
    every = src.json(K.CENSUS, "age", "all", "median")
    y = D.heading(fig, "d", "the age of the lists by organism", _MID, top,
                  src.words("series dated (logarithmic) and the age of their lists at the first public date;\n"
                            "dashed: every dated series, {survey.age_public_months} months"))
    rows = [dict(label=words, series=by[key]["n"], **_forest(by[key])) for key, words in _ORGANISMS if key in by]
    _age_rows(fig, rows, y - 0.05, bottom, every=every)


def _named(top_refs: list[dict], ref: dict) -> str | None:
    """The name of a packaged reference that deposits give most often (`front.packaged_references`), matched to a
    reference of the coverage (`coverage.top`) by organism, range and size; None where no deposit names it."""
    same = [p for p in top_refs if p["organism"] == ref["organism"] and p["band"] == ref["band"]
            and p["genes"] == ref["genes"] and p["series"] == ref["series"]]
    return same[0]["named_by_deposits"][0][0] if len(same) == 1 and same[0]["named_by_deposits"] else None


def references(fig, src: Sources, top: float, bottom: float) -> None:
    """The packaged references in the order they cover the dated series (`coverage.top`): each with the name its
    deposits give it most often (open where none names it), its organism and release, the series that carry it, the
    share of dated series it and the references above it cover, and the age of the series whose dated list is it."""
    cover = src.json(K.CENSUS, "coverage")
    named = src.json(K.CENSUS, "front", "packaged_references", "top")
    ages: dict[str, list[int]] = {}
    for r in src.table(_SERIES_TABLE, reads=("reference_key", "age_months")):
        if r["age_months"]:
            ages.setdefault(r["reference_key"], []).append(int(r["age_months"]))
    y = D.heading(fig, "e", "the packaged references, by the series that carry them", _MID, top,
                  src.words("{survey.packaged_share} of dated series carry one of {survey.packaged_references}; the "
                            "largest, each\nwith the share of dated series it and those above cover; filled: named by "
                            "its\ndeposits as a vendor's package; age: the series whose dated list it is"))
    rows = []
    for ref in cover["top"]:
        name = _named(named, ref)
        band = ref["band"]
        release = str(band[0]) if band[0] == band[1] else f"{band[0]}–{band[1]}"
        vals = sorted(ages.get(ref["key"], []))
        row = dict(label=name or "no vendor's name", sub=f"{_organism(ref['organism'])}, {release}",
                   series=ref["series"], filled=name is not None, cumulative=ref["cumulative_share"])
        if len(vals) >= 10:
            lo, hi = median_interval(vals)
            q = statistics.quantiles(vals, n=10, method="inclusive")
            row.update(median=statistics.median(vals), lo=lo, hi=hi, p10=q[0], p90=q[-1])
        rows.append(row)
    sa, ca, aa = _age_rows(fig, rows, y - 0.14, bottom, cumulative=True)
    for ax, words in ((sa, "series"), (ca, "cumulative"), (aa, "age, months")):
        ax.annotate(words, (0.5, 1.0), xycoords="axes fraction", xytext=(0, 1.5), textcoords="offset points",
                    ha="center", va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY)


def vendor(fig, src: Sources, top: float, bottom: float) -> None:
    """The dated series by the vendor's packaged reference their list is: the newest of their day, an older one, or
    none; the series in each and the age of their lists."""
    lag = src.json(K.CENSUS, "age", "vendor_lag")
    every = src.json(K.CENSUS, "age", "all", "median")
    y = D.heading(fig, "f", "the age against the vendor's newest reference of the day", _MID, top,
                  "the newest packaged reference the vendor had published by the series' first public date")
    rows = [dict(label="the newest of the day", series=lag["at_newest_vendor"]["k"],
                 print=src.words("{valc:survey.age_newest_reference_months}"), **_forest(lag["age_at_newest"])),
            dict(label="an older one", series=lag["at_older_vendor"]["k"], **_forest(lag["age_at_older"])),
            dict(label=src.words("none ({valc:survey.age_no_vendor_share}%)"), series=lag["not_vendor"]["k"],
                 **_forest(lag["age_not_vendor"]))]
    _age_rows(fig, rows, y - 0.05, bottom, every=every)


# ---- g, h: a second archive and bulk series --------------------------------------------------------------------


def collections(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The census, a second archive's single-cell studies and a seeded sample of bulk series: the share that states
    the release (with its interval) and the median age of the dated lists at the first public date (with its
    interval)."""
    census = src.json(K.CENSUS)
    ae, bulk = census["arrayexpress"], census["bulk"]
    states = census["front"]["statements"]["states_release"]["all"]
    y = D.heading(fig, "g", "what three collections state, and how old\ntheir lists are", left, top,
                  "bulk: a seeded sample of two thousand GEO series of\nexpression profiling by sequencing; 95% "
                  "intervals")
    rows = [("GEO, single-cell", "the census", states, census["age"]["all"]),
            ("ArrayExpress, single-cell", "its own studies", ae["stated"], None),
            ("GEO, bulk RNA-seq", "a sample", bulk["states_release"], bulk["age"])]
    label = 0.98
    gap = 0.12
    width = (right - left - label - gap) / 2
    h = y - 0.2 - bottom - 0.15
    sx = left + label
    st = place(fig, sx, bottom + 0.15, width, h)
    ag = place(fig, sx + width + gap, bottom + 0.15, width, h)
    st.set_xlim(0, 0.3)
    ag.set_xlim(0, 84)
    n = len(rows)
    for ax in (st, ag):
        ax.set_ylim(n, 0)
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", left=False, labelleft=False)
        style.quiet(ax)
        ax.tick_params(axis="x", labelsize=style.SIZE["small"], pad=1.2)
    st.set_xticks([0, 0.1, 0.2, 0.3])
    st.set_xticklabels(["0%", "10%", "20%", "30%"])
    ag.set_xticks([0, 24, 48, 72])
    for ax, words in ((st, "state the release"), (ag, "age, months")):
        ax.annotate(words, (0.5, 1.0), xycoords="axes fraction", xytext=(0, 2.0), textcoords="offset points",
                    ha="center", va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY)
    for k, (words, sub, share, age) in enumerate(rows):
        yc = k + 0.5
        st.annotate(words, (0, yc - 0.14), xytext=(-4, 0), textcoords="offset points", ha="right", va="center",
                    fontsize=style.SIZE["tick"], color=style.INK, annotation_clip=False)
        st.annotate(sub, (0, yc + 0.2), xytext=(-4, 0), textcoords="offset points", ha="right", va="center",
                    fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
        st.add_patch(Rectangle((0, yc - 0.22), 0.3, 0.44, facecolor=style.LANE, edgecolor="none", zorder=1))
        st.add_patch(Rectangle((0, yc - 0.22), share["share"], 0.44, facecolor=style.INK, edgecolor="none",
                               zorder=2))
        st.plot([share["lo"], share["hi"]], [yc] * 2, color=style.MUTED, linewidth=style.LINE, zorder=3)
        if k == 0:
            st.annotate(src.words("{valc:survey.stated_share}%"), (share["hi"], yc), xytext=(2.5, 0),
                        textcoords="offset points", ha="left", va="center", fontsize=style.SIZE["small"],
                        fontweight="bold", color=style.INK, annotation_clip=False)
        if age is None:
            ag.annotate("not measured", (0, yc), xytext=(2, 0), textcoords="offset points", ha="left", va="center",
                        fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
            continue
        ag.plot([age["lo"], age["hi"]], [yc] * 2, color=style.INK, linewidth=2.2, zorder=3, solid_capstyle="butt")
        ag.plot([age["median"]] * 2, [yc - 0.3, yc + 0.3], color=style.INK, linewidth=1.0, zorder=4)
        if k == 0:
            ag.annotate(src.words("{survey.age_public_months}"), (age["hi"], yc), xytext=(2.5, 0),
                        textcoords="offset points", ha="left", va="center", fontsize=style.SIZE["small"],
                        fontweight="bold", color=style.INK, annotation_clip=False)


def releases(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """For each collection, the share of its dated series at each release their lists date to (a series at the
    newest release of its range; a series whose lists' ranges do not meet at the newest of them), each row scaled to
    its largest bar, as small multiples on one shelf of releases."""
    census = src.json(K.CENSUS)
    rows = [("GEO, single-cell", {int(r): v["series"] for r, v in census["age"]["by_release"].items()}),
            ("ArrayExpress, single-cell", {int(r): n for r, n in census["arrayexpress"]["releases"].items()}),
            ("GEO, bulk RNA-seq", {int(r): n for r, n in census["bulk"]["releases"].items()})]
    first = min(min(c) for _, c in rows)
    last = max(max(c) for _, c in rows)
    y = D.heading(fig, "h", "the releases the dated lists date to, in the three collections", left, top,
                  "share of each collection's dated series at each release, each row scaled to its largest bar")
    label = 0.0
    heights = [0.22] * len(rows)
    axes, scale = multiples(fig, left + label, bottom + 0.16, right - left - label, heights, first, last, gap=0.1,
                            ylims=[(0.0, 1.0)] * len(rows), organism=None, labels="fives")
    for ax, (words, counts) in zip(axes, rows):
        total = sum(counts.values())
        most = max(counts.values()) / total
        for release, n in counts.items():
            ax.add_patch(Rectangle((scale.x(release) - 0.36, 0), 0.72, (n / total) / most * 0.92,
                                   facecolor=style.INK, edgecolor="none", zorder=3))
        ax.text(scale.x(first) - 0.4, 0.95, words, fontsize=style.SIZE["small"], color=style.SECONDARY,
                ha="left", va="top")


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    read(fig, src, top=HEIGHT - 0.045, bottom=5.38)
    reach(fig, src, top=5.28, bottom=3.62, left=_LEFT, right=_MID - 0.1)
    forms(fig, src, top=3.5, bottom=1.72, left=_LEFT, right=_MID - 0.1)
    organisms(fig, src, top=5.28, bottom=4.56)
    references(fig, src, top=4.42, bottom=2.42)
    vendor(fig, src, top=2.28, bottom=1.86)
    collections(fig, src, top=1.66, bottom=0.04, left=_LEFT, right=_MID - 0.1)
    releases(fig, src, top=1.66, bottom=0.04, left=_MID, right=_RIGHT)
    return fig
