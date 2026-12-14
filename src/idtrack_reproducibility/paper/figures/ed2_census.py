"""Extended Data Figure 2: the census in full. What Figure 2 summarizes of the census of public single-cell series,
drawn whole: what was examined and read, the forms of the lists, the age of the lists by organism, by packaged
reference and against the vendor's newest reference of the day, and the same census on a second archive and on bulk
series.

Eight panels on one sheet:

- a, what was read (`read`): every series of the universe by how its gene list can be reached, the lists read from
  the series whose list can be reached by what became of each, and the series dated by their whole lists, as three
  bars joined where one feeds the next;
- b, the series whose list can be read, by year of deposit (`reach`);
- c, the forms of the lists (`forms`): series and lists by the identifiers a list carries, on a logarithmic count;
- d, e, f, the age of the lists on one axis of months: by organism (`organisms`); by packaged reference, with the
  series that carry each and the share of dated series they cover together (`references`); and against the vendor's
  newest packaged reference of the day (`vendor`);
- g, what three collections state and how old their lists are (`collections`): the census, a second archive's own
  single-cell studies and a seeded sample of bulk series;
- h, the releases the dated series of the three collections date to (`releases`), as small multiples on one shelf.

Sources: the census of the experiment `survey` (its analysis, `records/census/analysis_idtrack-{label}.json`, and its
table of dated series, `records/census/figure1_series.tsv`; docs/experiments/survey.md), read by their published
paths (`paper.sources`), and the census's own table of the vendor's packaged references (`survey.stated`). The dating
these panels draw is the dating by overlap, the census's instrument, which reads no answer of IDTrack and counts both
halves; the held-out twin of the analysis holds only IDTrack's own dating and its checks, which no panel of this
figure draws. A number printed is a stated key; every other quantity is drawn.
"""
from __future__ import annotations

import re
import statistics
from pathlib import Path

from matplotlib.patches import Polygon, Rectangle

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
            "packaged reference and against the vendor's newest reference, and the census on a second archive and on "
            "bulk series.")

_SERIES_TABLE = numbers.published("survey", "records/census/figure1_series.tsv")
"""Every series dated by overlap, one row per series and organism: its first public date, its release, the packaged
reference its lists are and its age in months to the first public date."""
_ORGANISMS = (("homo_sapiens", "human"), ("mus_musculus", "mouse"), ("sus_scrofa", "pig"),
              ("macaca_mulatta", "rhesus macaque"), ("macaca_fascicularis", "cynomolgus macaque"))
_REACH = (("alone", "ink", "a list of its own"), ("range", "dark", "in a matrix file"),
          ("table", "light", "genes only in a dense table"), ("none", "open", "no gene list"))
"""The reach of a series' list (the census's `reach`; docs/experiments/survey.md, "The frame"): its fill and words."""
_FORMS = (("ids_and_symbols", "gene ids and names"), ("symbols_only", "names alone"),
          ("another_catalog", "other databases’ identifiers"), ("ids_only", "gene ids alone"),
          ("unread", "not read"))
"""The forms of a list (`front.forms_by_series`, `front.forms_lists`), in the order drawn."""
_LEFT, _MID, _RIGHT = 0.045, 2.05, style.WIDTH - 0.05
"""The sheet's left edge, the start of the right column and its right edge (inches): 0.04 in or more of margin."""
_AGE = (-30.0, 132.0)
"""The months the age axis of panels d to g spans: a list can date to a release later than its series' first public
date (a series made public before the reference it was counted on), so the axis starts before zero."""
_SERIES_AXIS = (10.0, 10000.0)
"""The counts of series that the logarithmic axis of panels d to f spans."""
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


def _key(ax, x: float, y: float, items, gap: float = 0.1) -> float:
    """A key in one line from (x, y): for each (fill, words) a small box of that fill and its words. Returns the
    right end."""
    for how, words in items:
        _box(ax, x, y - 0.03, 0.06, 0.06, how)
        t = _text(ax, x + 0.085, y, words, "small", style.INK)
        x += 0.085 + _width(ax, t) + gap
    return x


def _organism(name: str) -> str:
    return dict(_ORGANISMS).get(name, name.replace("_", " "))


# ---- a: what was read ------------------------------------------------------------------------------------------


def read(fig, src: Sources, top: float, bottom: float) -> None:
    """The series of the universe by the reach of their list, the lists read from those whose list can be reached by
    what became of each, and the series dated by their whole lists: three bars, the first and the last on one scale
    of series, the middle on its own scale of lists, joined where one feeds the next."""
    census = src.json(K.CENSUS)
    reach_, nd = census["reach"], census["front"]["not_dated"]
    y = D.heading(fig, "a", src.words("{survey.universe} public single-cell series examined, "
                                      "{survey.not_dated_of_lists} gene lists read from them,\n{survey.series_dated} "
                                      "series dated by their whole lists"), _LEFT, top,
                  "whole: a list that holds nine in ten of the protein-coding genes of the release it fits best")
    h = y - 0.03 - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, h, xlim=(0, style.WIDTH), ylim=(0, h))
    x0, x1, bar = 0.5, _RIGHT, 0.085
    universe = reach_["universe"]
    per_series = (x1 - x0) / universe

    # the series of the universe by the reach of their list, the words over each part
    y1 = h - 0.185
    _text(ax, x0 - 0.05, y1 + bar / 2, "series", "label", style.INK, ha="right")
    x = x0
    for key, how, words in _REACH:
        w = reach_["counts"][key] * per_series
        _box(ax, x, y1, w, bar, how)
        if key == _REACH[-1][0]:  # the last part's words end at the bar's right end
            t = _text(ax, x1, y1 + bar + 0.05, words, "small", style.SECONDARY, ha="right")
            _text(ax, x1 - _width(ax, t) - 0.035, y1 + bar + 0.05, D.count(reach_["counts"][key]), "small",
                  style.INK, ha="right")
        else:
            t = _text(ax, x + 0.01, y1 + bar + 0.05, D.count(reach_["counts"][key]), "small", style.INK)
            _text(ax, x + 0.01 + _width(ax, t) + 0.035, y1 + bar + 0.05, words, "small", style.SECONDARY)
        x += w
    reachable = (reach_["counts"]["alone"] + reach_["counts"]["range"]) * per_series

    # the lists read from the series whose list can be reached, by what became of each
    y2 = y1 - 0.25
    of = nd["of"]
    per_list = (x1 - x0) / of
    whole = census["partial"]["whole"]["lists"]
    parts = (("ink", whole, src.words("{survey.width_dated_lists} whole, dated")),
             ("dark", nd["partial"], f"{D.count(nd['partial'])} partial: dated, not used"),
             ("grey", nd["grch37"], f"{D.count(nd['grch37'])} GRCh37’s: frozen at 75"),
             ("open", nd["lists"], src.words("{survey.not_dated_lists} not dated")))
    if sum(n for _, n, _ in parts) != of:
        raise ValueError("the census's lists read do not add up: whole, partial, GRCh37's and not dated")
    ax.add_patch(Polygon([(x0, y1), (x0 + reachable, y1), (x1, y2 + bar), (x0, y2 + bar)], closed=True,
                         facecolor=style.BAND, edgecolor="none", zorder=1))
    reached = reach_["counts"]["alone"] + reach_["counts"]["range"]
    _text(ax, x0 + 0.06, y1 - 0.06, src.words(
        f"read from the {D.count(reached)} series whose list can be reached; {{survey.symbols_only_of}} of them "
        "gave a list that could be read (c)", bare="read from the series whose list can be reached"), "small",
          style.SECONDARY, va="top")
    _text(ax, x0 - 0.05, y2 + bar / 2, "lists", "label", style.INK, ha="right")
    x = x0
    for how, n, _ in parts:
        _box(ax, x, y2, n * per_list, bar, how)
        x += n * per_list
    _key(ax, x0, y2 - 0.07, [(how, words) for how, _, words in parts[:3]])
    last = _text(ax, x1, y2 - 0.07, parts[3][2], "small", style.INK, ha="right")
    _box(ax, x1 - _width(ax, last) - 0.1, y2 - 0.1, 0.06, 0.06, parts[3][0])
    _text(ax, x1, y2 - 0.07 - style.LEAD["small"], "of other databases or organisms, or unreadable", "small",
          style.SECONDARY, ha="right")

    # the series dated by their whole lists, on the series' scale
    under = y2 - 0.07 - style.LEAD["small"] - 0.05  # under the key's two lines
    y3 = under - 0.15
    if y3 < 0.005:
        raise ValueError(f"panel a needs {0.005 - y3:.3f} in more")
    dated = census["dated_series"]
    ax.add_patch(Polygon([(x0, under), (x0 + whole * per_list, under), (x0 + dated * per_series, y3 + bar),
                          (x0, y3 + bar)], closed=True, facecolor=style.BAND, edgecolor="none", zorder=1))
    _text(ax, x0 - 0.05, y3 + bar / 2, "series", "label", style.INK, ha="right")
    _box(ax, x0, y3, dated * per_series, bar, "ink")
    _text(ax, x0 + dated * per_series + 0.05, y3 + bar / 2,
          src.words("{survey.series_dated} dated by their whole lists, on the scale of the series above"),
          "small", style.INK)


# ---- b: the series whose list can be read, by year --------------------------------------------------------------


def reach(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """For each year of the first public date with at least `least` series, the share of its series whose gene list
    can be reached (a list of its own or inside a matrix file), with its Wilson interval."""
    least = 100
    by_year = {int(y): v for y, v in src.json(K.CENSUS, "reach", "reachable_by_year").items() if v["n"] >= least}
    y = D.heading(fig, "b", "year by year, more series deposit a\ngene list that can be read", left, top,
                  "a list of its own or in a matrix file;\n95% intervals")
    ax = place(fig, left + 0.3, bottom + 0.13, right - left - 0.32, y - 0.07 - bottom - 0.13)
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
    ax.set_xticks([yr for yr in years if yr % 3 == 2026 % 3])
    style.quiet(ax)
    ax.tick_params(labelsize=style.SIZE["small"], pad=1.2)


# ---- c: the forms of the lists ---------------------------------------------------------------------------------


def forms(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The series with a list read and their lists, by the identifiers a list carries, on a logarithmic count: the
    series as an ink bar, the lists as a grey bar under it."""
    by_series = src.json(K.CENSUS, "front", "forms_by_series")
    by_list = src.json(K.CENSUS, "front", "forms_lists")
    y = D.heading(fig, "c", src.words("{survey.symbols_only_series} of {survey.symbols_only_of} series with a "
                                      "list read\ndeposit names alone",
                                      bare="the forms of the deposited gene lists"), left, top,
                  "series (ink) and their lists (grey)")
    label = 1.2
    ax = place(fig, left + label, bottom + 0.13, right - left - label - 0.04, y - 0.06 - bottom - 0.13)
    ax.set_xscale("log")
    ax.set_xlim(1, 100000)
    ax.set_ylim(len(_FORMS), 0)
    for k, (key, words) in enumerate(_FORMS):
        yc = k + 0.5
        ax.add_patch(Rectangle((1, yc - 0.36), 100000, 0.46, facecolor=style.LANE, edgecolor="none", zorder=1))
        series = by_series[key]["all"]["k"]
        ax.add_patch(Rectangle((1, yc - 0.36), max(series, 1) - 1, 0.46, facecolor=style.INK, edgecolor="none",
                               zorder=2))
        lists = by_list.get(key, 0)
        ax.add_patch(Rectangle((1, yc + 0.14), max(lists, 1) - 1, 0.2, facecolor=style.MUTED, edgecolor="none",
                               zorder=2))
        ax.annotate(words, (1, yc - 0.06), xytext=(-4, 0), textcoords="offset points", ha="right", va="center",
                    fontsize=style.SIZE["tick"], color=style.INK, annotation_clip=False)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    ax.set_xticks([1, 100, 10000])
    ax.set_xticklabels(["1", "100", "10,000"])
    ax.set_xlim(1, 100000)
    ax.minorticks_off()
    style.quiet(ax)
    ax.tick_params(labelsize=style.SIZE["small"], pad=1.2)
    ax.set_xlabel("count, logarithmic", labelpad=0.8)


# ---- d, e, f: the age of the lists, on one axis of months ------------------------------------------------------


class _Columns:
    """Where an age panel's columns stand (inches from the sheet's left edge): the sub-labels' left edge, the labels'
    right edge, the axis of series (logarithmic), the cumulative share (None where the panel has none) and the age
    in months."""

    def __init__(self, left: float, label: float, series: tuple[float, float], cumulative, age) -> None:
        self.left, self.label, self.series, self.cumulative, self.age = left, label, series, cumulative, age


_WIDE = _Columns(_MID, _MID + 1.12, (_MID + 1.17, _MID + 1.6), (_MID + 1.7, _MID + 2.02), (_MID + 2.13, _RIGHT))
"""The columns of panel e, in the right column."""
_PLAIN = _Columns(_WIDE.left, _WIDE.label, _WIDE.series, None, _WIDE.age)
"""The columns of panel f: panel e's, without the cumulative share."""
_NARROW = _Columns(_LEFT, _LEFT + 0.88, (_LEFT + 0.92, _LEFT + 1.32), None, (_LEFT + 1.42, _MID - 0.12))
"""The columns of panel d, in the left column."""


def _age_rows(fig, rows: list[dict], top: float, bottom: float, c: _Columns, *, every: float,
              heads: bool = False) -> tuple:
    """The rows of an age panel from `top` to `bottom`: each row's label (and its grey sub-label in a column of its
    own, at the right column's left edge), its series as a bar on a logarithmic count (filled, or open), its
    cumulative share (where the columns have one) and its age as the median (a tick) with its 95 % interval (a thick ink line)
    and a grey line from the tenth to the ninetieth percentile; `every`, the median of every dated series, a dashed
    hairline. With `heads` the columns' heads stand over them. Returns the axes (series, cumulative, age)."""
    n = len(rows)
    h = top - bottom
    pitch = h / n
    size = "tick" if pitch >= 0.1 else "small"
    sa = place(fig, c.series[0], bottom, c.series[1] - c.series[0], h)
    sa.set_xscale("log")
    sa.set_xlim(*_SERIES_AXIS)
    aa = place(fig, c.age[0], bottom, c.age[1] - c.age[0], h)
    aa.set_xlim(*_AGE)
    ca = place(fig, c.cumulative[0], bottom, c.cumulative[1] - c.cumulative[0], h) if c.cumulative else None
    axes = [a for a in (sa, ca, aa) if a is not None]
    for ax in axes:
        ax.set_ylim(n, 0)
    if ca is not None:
        ca.set_xlim(0, 1)
    thick = 0.56 if pitch >= 0.1 else 0.62
    for k, r in enumerate(rows):
        yc = k + 0.5
        sa.annotate(r["label"], (_SERIES_AXIS[0], yc), xytext=(-4, 0), textcoords="offset points", ha="right",
                    va="center", fontsize=style.SIZE[size], color=style.INK if r.get("filled", True) else
                    style.SECONDARY, annotation_clip=False)
        if r.get("sub"):
            sa.annotate(r["sub"], (c.left / style.WIDTH, yc), xycoords=("figure fraction", "data"), ha="left", va="center",
                        fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
        sa.add_patch(Rectangle((_SERIES_AXIS[0], yc - thick / 2), _SERIES_AXIS[1], thick, facecolor=style.LANE,
                               edgecolor="none", zorder=1))
        filled = r.get("filled", True)
        sa.add_patch(Rectangle((_SERIES_AXIS[0], yc - thick / 2),
                               max(r["series"], _SERIES_AXIS[0]) - _SERIES_AXIS[0], thick,
                               facecolor=style.INK if filled else style.PAPER, edgecolor=style.INK,
                               linewidth=0.0 if filled else 0.5, zorder=2))
        if ca is not None:
            ca.add_patch(Rectangle((0, yc - thick / 2), 1, thick, facecolor=style.LANE, edgecolor="none", zorder=1))
            ca.add_patch(Rectangle((0, yc - thick / 2), r["cumulative"], thick, facecolor=style.MUTED,
                                   edgecolor="none", zorder=2))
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
    sa.set_xticks([10, 100, 1000, 10000])
    sa.set_xticklabels(["10", "", "1,000", ""])
    sa.minorticks_off()
    aa.set_xticks([0, 24, 48, 72, 96, 120] if c.age[1] - c.age[0] > 0.7 else [0, 48, 96])
    if ca is not None:
        ca.set_xticks([0, 0.5, 1.0])
        ca.set_xticklabels(["0", "", "100%"])
    for ax in axes:
        ax.tick_params(axis="x", labelsize=style.SIZE["small"], pad=1.2)
    if heads:
        for ax, words in ((sa, "series, logarithmic"), (ca, "covered"), (aa, "age, months")):
            if ax is not None:
                ax.annotate(words, (0.5, 1.0), xycoords="axes fraction", xytext=(0, 1.5), textcoords="offset points",
                            ha="center", va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY)
    return sa, ca, aa


def _forest(summary: dict) -> dict:
    return dict(median=summary["median"], lo=summary["lo"], hi=summary["hi"], p10=summary["p10"],
                p90=summary["p90"])


def organisms(fig, src: Sources, top: float, bottom: float) -> None:
    """The age of the dated series' lists in each organism, with the series dated in it."""
    by = src.json(K.CENSUS, "age", "by_organism")
    every = src.json(K.CENSUS, "age", "all", "median")
    y = D.heading(fig, "d", "in every organism, lists are years old", _LEFT, top,
                  src.words("median (tick), 95% interval (ink), tenth to ninetieth\npercentile (grey); dashed: "
                            "all series, {survey.age_public_months} months"))
    rows = [dict(label=words, series=by[key]["n"], **_forest(by[key])) for key, words in _ORGANISMS if key in by]
    _age_rows(fig, rows, y - 0.15, bottom, _NARROW, every=every, heads=True)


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
    """The packaged references in the order they cover the dated series (`coverage.top`): each with the name its
    deposits give it most often, its organism and release, the series that carry it, the share of dated series that
    it and the references above it cover, and the age of the series whose dated list it is; a reference the table of
    deposits' names (`front.packaged_references.top`, the largest by series) does not hold is not drawn. A reference
    is filled
    where its deposits name it most often as the vendor's package of its own organism and release (the census's
    arbiter's rule), open otherwise."""
    cover = src.json(K.CENSUS, "coverage")
    named = src.json(K.CENSUS, "front", "packaged_references", "top")
    ages: dict[str, list[int]] = {}
    for r in src.table(_SERIES_TABLE, reads=("reference_key", "age_months")):
        if r["age_months"]:
            ages.setdefault(r["reference_key"], []).append(int(r["age_months"]))
    y = D.heading(fig, "e", src.words("{valc:survey.packaged_share}% of dated series carry one of "
                                      "{survey.packaged_references} shared\nreferences; the largest, in the order "
                                      "they cover them",
                                      bare="the shared references, by the series that carry them"), _MID, top,
                  "filled: named most often as the vendor’s package of its release;\na name given twice: two sets "
                  "of genes that deposits call by one name")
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
    _age_rows(fig, rows, y - 0.15, bottom, _WIDE, every=src.json(K.CENSUS, "age", "all", "median"), heads=True)


def vendor(fig, src: Sources, top: float, bottom: float) -> None:
    """The dated series by the release their list dates to, against the vendor's packaged references: the release of
    the newest package of their day, of an older one, or a release the vendor never packaged; the series in each
    and the age of their lists."""
    lag = src.json(K.CENSUS, "age", "vendor_lag")
    y = D.heading(fig, "f", src.words("even at the vendor’s newest reference of the day,\nlists are "
                                      "{valc:survey.age_newest_reference_months} months old",
                                      bare="the age against the vendor’s newest reference of the day"), _MID, top,
                  "the series’ release against the vendor’s packages of its first public date")
    rows = [dict(label="the newest of the day", series=lag["at_newest_vendor"]["k"],
                 print=src.words("{valc:survey.age_newest_reference_months}"), **_forest(lag["age_at_newest"])),
            dict(label="an older one", series=lag["at_older_vendor"]["k"], **_forest(lag["age_at_older"])),
            dict(label=src.words("never packaged ({valc:survey.age_no_vendor_share}%)"),
                 series=lag["not_vendor"]["k"], **_forest(lag["age_not_vendor"]))]
    _age_rows(fig, rows, y - 0.05, bottom, _PLAIN, every=src.json(K.CENSUS, "age", "all", "median"))


# ---- g, h: a second archive and bulk series --------------------------------------------------------------------


def collections(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The census, a second archive's own single-cell studies and a seeded sample of bulk series: the share that
    states the release (with its interval) and the age of the dated lists at the first public date (the median with
    its interval and the tenth to ninetieth percentile; not measured for the second archive)."""
    census = src.json(K.CENSUS)
    ae, bulk = census["arrayexpress"], census["bulk"]
    states = census["front"]["statements"]["states_release"]["all"]
    y = D.heading(fig, "g", "few series state the release in\nthree collections; lists are years old",
                  left, top, "95% intervals; age as in d")
    rows = [("GEO, single-cell", "the census", states, census["age"]["all"]),
            ("ArrayExpress", "single-cell studies", ae["stated"], None),
            ("GEO, bulk", "a sample", bulk["states_release"], bulk["age"])]
    label = 0.86
    gap = 0.1
    width = (right - left - label - gap) / 2
    h = y - 0.16 - bottom - 0.13
    st = place(fig, left + label, bottom + 0.13, width - 0.06, h)
    ag = place(fig, left + label + width + gap - 0.06, bottom + 0.13, width + 0.06, h)
    st.set_xlim(0, 0.3)
    ag.set_xlim(_AGE[0], 140)
    n = len(rows)
    for ax in (st, ag):
        ax.set_ylim(n, 0)
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", left=False, labelleft=False)
        style.quiet(ax)
    st.set_xticks([0, 0.1, 0.2, 0.3])
    st.set_xticklabels(["0", "10", "20", "30%"])
    ag.set_xticks([0, 48, 96])
    for ax in (st, ag):
        ax.tick_params(axis="x", labelsize=style.SIZE["small"], pad=1.2)
    for ax, words in ((st, "state the release"), (ag, "age, months")):
        ax.annotate(words, (0.5, 1.0), xycoords="axes fraction", xytext=(0, 1.5), textcoords="offset points",
                    ha="center", va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY)
    ag.plot([0, 0], [0, n], color=style.HAIRLINE, linewidth=style.LINE, zorder=0)
    for k, (words, sub, share, age) in enumerate(rows):
        yc = k + 0.5
        st.annotate(words, (0, yc - 0.15), xytext=(-4, 0), textcoords="offset points", ha="right", va="center",
                    fontsize=style.SIZE["tick"], color=style.INK, annotation_clip=False)
        st.annotate(sub, (0, yc + 0.2), xytext=(-4, 0), textcoords="offset points", ha="right", va="center",
                    fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
        st.add_patch(Rectangle((0, yc - 0.24), 0.3, 0.48, facecolor=style.LANE, edgecolor="none", zorder=1))
        st.add_patch(Rectangle((0, yc - 0.24), share["share"], 0.48, facecolor=style.INK, edgecolor="none",
                               zorder=2))
        st.plot([share["lo"], share["hi"]], [yc] * 2, color=style.MUTED, linewidth=style.LINE, zorder=3)
        # the census's share by its stated key, in bold; the two others as the census's record gives them
        st.annotate(src.words("{valc:survey.stated_share}%") if k == 0 else D.percent(share["share"], 0),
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
    its largest bar, as small multiples on one shelf of releases."""
    census = src.json(K.CENSUS)
    rows = [("GEO, single-cell", {int(r): v["series"] for r, v in census["age"]["by_release"].items()}),
            ("ArrayExpress, single-cell", {int(r): n for r, n in census["arrayexpress"]["releases"].items()}),
            ("GEO, bulk", {int(r): n for r, n in census["bulk"]["releases"].items()})]
    first = min(min(c) for _, c in rows)
    last = max(max(c) for _, c in rows)
    y = D.heading(fig, "h", "single-cell lists gather at a few vendors’ releases;\nbulk lists spread over "
                                 "every release", left, top,
                  "each collection’s dated series by release, each row scaled to its largest bar")
    heights = [0.23] * len(rows)
    axes, scale = multiples(fig, left, bottom + 0.27, right - left - 0.1, heights, first, last, gap=0.08,
                            organism=None, labels="fives")
    for ax, (words, counts) in zip(axes, rows):
        total = sum(counts.values())
        most = max(counts.values()) / total
        for release, n in counts.items():
            ax.add_patch(Rectangle((scale.x(release) - 0.36, 0), 0.72, (n / total) / most * 0.86,
                                   facecolor=style.INK, edgecolor="none", zorder=3))
        ax.text(scale.x(first) - 0.4, 0.98, words, fontsize=style.SIZE["small"], color=style.SECONDARY,
                ha="left", va="top")


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    read(fig, src, top=HEIGHT - 0.045, bottom=5.33)
    reach(fig, src, top=5.24, bottom=4.12, left=_LEFT, right=_MID - 0.1)
    forms(fig, src, top=4.0, bottom=2.86, left=_LEFT, right=_MID - 0.1)
    organisms(fig, src, top=2.74, bottom=1.76)
    references(fig, src, top=5.24, bottom=2.62)
    vendor(fig, src, top=2.5, bottom=1.76)
    collections(fig, src, top=1.6, bottom=0.04, left=_LEFT, right=_MID - 0.1)
    releases(fig, src, top=1.6, bottom=0.04, left=_MID, right=_RIGHT)
    _no_faint_type(fig)
    axis_titles(fig)
    return fig


def _no_faint_type(fig) -> None:
    """Type is never set in the faintest grey: any text drawn in the muted grey (the years under a shelf) takes the
    grey of the notes."""
    from matplotlib.colors import to_hex
    from matplotlib.text import Text

    for t in fig.findobj(Text):
        if to_hex(t.get_color()) == style.MUTED:
            t.set_color(style.SECONDARY)


def axis_titles(fig) -> None:
    """Every axis title of the sheet in one size and one grey, a step under the labels of rows."""
    for a in fig.axes:
        for label in (a.xaxis.label, a.yaxis.label):
            if label.get_text():
                label.set_fontsize(style.SIZE["note"])
                label.set_color(style.SECONDARY)
