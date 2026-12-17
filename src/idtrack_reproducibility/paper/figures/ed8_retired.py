"""Extended Data Figure 8: retired gene ids in full. The held-out retired human gene IDs of the comparison with
Ensembl's REST service (Figure 6e), in detail: what each route answers that is not right,
by kind; the two forms of the set on which IDTrack is judged; the same shares weighted to every retired id; the
split by whether the gene history records a successor; the routes by distance, region and tier of the record; and the
default call with inferred links.

- a, both forms of the judged set: the IDs each route does not get right, by kind, beside the readings of
  Ensembl's ID History Converter computed from its table (`forms`);
- b, the shares of the sample of hard cases beside the same shares weighted to every retired id (`weighted`);
- c, the split by whether Ensembl's gene record names a successor, and what the call names where it names none
  (`split`);
- d, e, f, the routes by the distance in releases, by the region the id stood in and by the tier of Ensembl's record
  that names a successor (`groups`);
- g, the default call with inferred links: what it answers beyond the gene record, by what each answer rests on
  (`default`).

Sources: the experiment `tools` (docs/experiments/tools.md), its held-out tables under
`results/experiments/sealed/tools/tables/`, and the table of analyses made after the held-out half was opened
(`results/paper/after_opening.tsv`). The routes drawn are those of Figure 6e; a table of merged releases and the
converter's branches are not drawn.
"""
from __future__ import annotations

from pathlib import Path

from matplotlib.patches import Polygon, Rectangle
from matplotlib.textpath import TextToPath

from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper.figures import blank, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "default", "draw", "forms", "groups", "split", "weighted"]

HEIGHT = 6.06
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 7
"""The number of lettered panels (a to g)."""
HEADLINE = ("Retired gene IDs in full: both forms of the judged set, the routes by distance, region and tier, the "
            "split by successor, the weighted shares, the default call.")
W = style.WIDTH
EDGE = 0.045
"""The least margin (in) of the sheet's ink on every side: a panel's letter and its last column stand this far in."""
NOTE = "small"
"""The size of the panels' notes: the smallest type, as in Figure 6."""

TABLES = "results/experiments/sealed/tools/tables/"
FOLLOWED = TABLES + "followed_sealed.tsv"
BY = {"distance": (TABLES + "followed_by_distance_sealed.tsv", "dist_bin"),
      "region": (TABLES + "followed_by_region_sealed.tsv", "region"),
      "tier": (TABLES + "followed_by_tier_sealed.tsv", "tier"),
      "successor": (TABLES + "followed_by_successor_sealed.tsv", "successor")}
SAMPLE = {"organism": "homo_sapiens", "subset": "a1+astar", "half": "sealed"}
"""The held-out retired human gene IDs (the rows the keys `tools.*` read; the tables that split them by block are
read in the block `history`, the old ids)."""
RECORDED = f"idtrack_{sources.LABEL}_recorded"
DEFAULT = f"idtrack_{sources.LABEL}_inferred"

ROUTES = (("REST service, followed", "careful", "rest_followed"),
          ("IDTrack", "idtrack", RECORDED),
          ("REST service, queried once", "usual", "rest_one"))
"""The routes of Figure 6e, in its order: Ensembl's REST service followed to the end of every chain (a careful
route), IDTrack on recorded links, the REST service queried once (what is usually done). Each ID is queried with its
own releases, so IDTrack's circle is filled; the careful route's square is filled and the usual route's diamond open,
as everywhere (`filled`)."""


def filled(kind: str) -> bool:
    """Whether a route's mark is filled: every route but the usual one, whose diamond is always open."""
    return kind != "usual"
GROUPS = {
    "distance": (("1-5", "1–5"), ("6-15", "6–15"), ("16-30", "16–30"), ("31+", "31 or more")),
    "region": (("primary", "primary assembly"), ("patch", "patch or haplotype"),
               ("not in the release's GTF", "not in its release’s annotation")),
    "tier": (("gene", "the gene history"), ("transcript", "only the events of transcripts and translations"),
             ("none", "neither names one")),
}
"""The groups each small multiple draws, by the table's own value and the words printed: the tier "transcript" is
Ensembl's events of transcripts and translations walked plainly, where the gene history names none (`score.py`), not
IDTrack's successor by transcripts. The tier of the record of translations names a successor for a single ID;
it is left out and the note says so."""
SCALE = {"distance": (0.15, (0, 0.05, 0.10, 0.15), ("0", "5", "10", "15%")),
         "region": (0.5, (0, 0.25, 0.5), ("0", "25", "50%")),
         "tier": (0.8, (0, 0.4, 0.8), ("0", "40", "80%"))}
"""Each small multiple's axis of IDs not right: its end, ticks and labels (from zero; the largest share
of each table lies within its end)."""
FEW = 0.02
"""A group that holds less than this share of the IDs says "few IDs" under its words (its count is no
stated number and is not printed)."""


# ---- private helpers: text measured and broken, a panel's canvas in inches, bars ------------------------------------


def _width(fig, text: str, size: str, bold: bool = False) -> float:
    """The width in inches of one line of `text` as the sheet sets it: the larger of the font's own advance (what the
    PDF sets) and the width the raster renderer gives (what the PNG sets)."""
    t = fig.text(0, 0, text, fontsize=style.SIZE[size], fontweight="bold" if bold else "normal")
    raster = t.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi
    font = t.get_fontproperties()
    t.remove()
    vector = TextToPath().get_text_width_height_descent(text, font, ismath=False)[0] / 72
    return max(raster, vector)


def _wrap(fig, text: str, width: float, size: str, bold: bool = False) -> str:
    """`text` broken into lines no wider than `width` inches (greedy, at spaces; a break already in it is kept)."""
    out = []
    for para in text.split("\n"):
        line = ""
        for word in para.split(" "):
            trial = f"{line} {word}" if line else word
            if line and _width(fig, trial, size, bold) > width:
                out.append(line)
                line = word
            else:
                line = trial
        out.append(line)
    return "\n".join(out)


def _head(fig, letter: str, title: str, left: float, right: float, top: float, note: str | None = None) -> float:
    """A panel's heading (`draw.heading`) with its title and note broken to the panel's width; returns the height
    under it."""
    room = right - left - 0.16 - 0.01
    y = D.heading(fig, letter, _wrap(fig, title, room, "title", True), left, top)
    if note:
        y = D.note(fig, _wrap(fig, note, room, NOTE), left + 0.16, y - 0.012, size=NOTE)
    return y


def _canvas(fig, left: float, bottom: float, width: float, height: float):
    """A blank axis whose data units are inches from its own lower left corner."""
    return blank(fig, left, bottom, width, height, xlim=(0, width), ylim=(0, height))


def _t(ax, x: float, y: float, text: str, size: str = "small", color: str = style.INK, ha: str = "left",
       va: str = "center", bold: bool = False, z: float = 6):
    return ax.text(x, y, text, fontsize=style.SIZE[size], color=color, ha=ha, va=va,
                   fontweight="bold" if bold else "normal", zorder=z, linespacing=1.12)


FILLS = {"record": {"facecolor": style.HISTORY, "edgecolor": "none"},
         "second": style.SUCCESSOR,
         "inferred": {"facecolor": style.ground("inferred"), "edgecolor": style.EXTERNAL, "hatch": "//////",
                      "linewidth": 0.5},
         "harm": {"facecolor": style.HARM, "edgecolor": "none"},
         "track": {"facecolor": style.LANE, "edgecolor": "none"},
         "grey": {"facecolor": style.MUTED, "edgecolor": "none"},
         "ink": {"facecolor": style.INK, "edgecolor": "none"},
         "undecided": {"facecolor": style.PAPER, "edgecolor": style.SECONDARY, "linewidth": 0.5}}
"""A bar's fills: "record" (solid blue: Ensembl's gene history), "second" (the tint of the record with a blue edge:
the successor by transcripts, the record's second tier), "inferred" (hatched green on its tint: an inferred link),
"harm" (orange: another gene), "track" (an axis's pale track), "grey" (more genes than the truth), "ink", and
"undecided" (open: an ID the truth cannot decide, counted as not right)."""


def _bar(ax, x: float, y: float, length: float, height: float, fill: str, z: float = 3) -> None:
    """A bar from (x, y - height / 2) to the right, in one of `FILLS`."""
    if length <= 0:
        return
    if fill == "second":
        D.successor(ax, x, y - height / 2, length, height, z=z)
        return
    ax.add_patch(Rectangle((x, y - height / 2), length, height, zorder=z, **FILLS[fill]))


def _tied(ax, x0: float, x1: float, y: float, height: float) -> None:
    """A bar of ties: open in ink, its lower left half filled (the half-filled mark of a tie)."""
    ax.add_patch(Rectangle((x0, y - height / 2), x1 - x0, height, facecolor=style.PAPER, edgecolor=style.INK,
                           linewidth=0.5, zorder=3))
    ax.add_patch(Polygon([(x0, y - height / 2), (x1, y - height / 2), (x0, y + height / 2)], closed=True,
                         facecolor=style.INK, edgecolor="none", zorder=3))


def _scale(x0: float, x1: float, lo: float = 0.0, hi: float = 1.0):
    return lambda v: x0 + (v - lo) / (hi - lo) * (x1 - x0)


def _axis(ax, x0: float, x1: float, y: float, ticks, labels, lo: float = 0.0, hi: float = 1.0) -> None:
    """A horizontal axis on a canvas: its rule from x0 to x1 at height y, ticks at `ticks` with their labels under
    them."""
    ax.plot([x0, x1], [y, y], color=style.SECONDARY, linewidth=style.LINE, zorder=4, solid_capstyle="butt")
    for v, text in zip(ticks, labels):
        x = x0 + (v - lo) / (hi - lo) * (x1 - x0)
        ax.plot([x, x], [y, y - 0.025], color=style.SECONDARY, linewidth=style.LINE, zorder=4)
        _t(ax, x, y - 0.035, text, "small", style.SECONDARY, ha="center", va="top")


def _interval(ax, xs, y: float, color: str = style.INK) -> None:
    ax.plot(xs, [y, y], color=color, linewidth=style.LINE, zorder=5, solid_capstyle="butt")
    for x in xs:
        ax.plot([x, x], [y - 0.013, y + 0.013], color=color, linewidth=style.LINE, zorder=5)


def _pct(src: Sources, key: str) -> str:
    """A share key's central value as a percentage, for a column of values."""
    return src.words("{valc:" + key + "}%", bare="")


def _rates(src: Sources, path: str, **where) -> dict[str, dict]:
    """{route: row} of one of the experiment's held-out tables, for the sample's rows and `where`."""
    return {r["route"]: r for r in src.table(path, **SAMPLE, **where)}


def _not_right(row: dict) -> list[tuple[float, str]]:
    """The IDs a route does not get right, as shares of the row's IDs in the order the bars stack them:
    the truth cannot decide (counted as not right), more genes than the truth, a part of the truth's genes, nothing
    where the truth names a gene, another gene."""
    lines = float(row["lines"])
    return [(float(row["undetermined"]) / lines, "undecided"), (float(row["wrong_more"]) / lines, "grey"),
            (float(row["wrong_incomplete"]) / lines, "grey"), (float(row["wrong_nothing"]) / lines, "grey"),
            (float(row["wrong_other"]) / lines, "harm")]


def _stack(ax, x, y: float, parts, height: float) -> None:
    """The parts of a bar of IDs not right, from zero on the scale `x`, each in its fill."""
    at = 0.0
    for share, fill in parts:
        if share > 0:
            _bar(ax, x(at), y, x(at + share) - x(at), height, fill, z=3.5)
        at += share


def _kinds_key(ax, x: float, y: float, gap: float = 0.1) -> float:
    """The key of the parts of a bar of IDs not right, on one line from (x, y); returns its right end."""
    for fill, words in (("undecided", "undecided by the history"), ("grey", "more or fewer genes"),
                        ("harm", "another gene")):
        _bar(ax, x, y, 0.1, 0.04, fill)
        _t(ax, x + 0.13, y, words, color=style.SECONDARY)
        x += 0.13 + _width(ax.figure, words, "small") + gap
    return x - gap


def _difference(src: Sources, name: str, points: bool = True) -> str:
    """An after-opening row of a difference in points, with its interval, as a column prints it."""
    unit = " points" if points else ""
    return src.words("{aft:" + name + "}" + unit + " ({aftlow:" + name + "} to {afthigh:" + name + "})")


def _routes_key(ax, x: float, y: float, gap: float = 0.1) -> float:
    """The key of the routes' marks, on one line from (x, y); returns its right end."""
    for words, kind, _ in ROUTES:
        D.mark(ax, x + 0.03, y, kind, filled(kind), 3.0)
        _t(ax, x + 0.08, y, words, color=style.SECONDARY, bold=kind == "idtrack")
        x += 0.08 + _width(ax.figure, words, "small", kind == "idtrack") + gap
    return x - gap


def _row_label(ax, x: float, y: float, words: str, kind: str, bold: bool | None = None) -> None:
    """A route's words, flush right at x, and its mark after them (`filled`)."""
    _t(ax, x, y, words, ha="right", bold=kind == "idtrack" if bold is None else bold)
    D.mark(ax, x + 0.05, y, kind, filled(kind), 3.0)


# ---- a: both forms of the judged set -----------------------------------------------------------------------------


def forms(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """The held-out retired human gene IDs, for Ensembl's REST service followed to its end, for the two
    readings of Ensembl's ID History Converter computed from its table (every current id of the id's tree of
    successors; the best-scored branch: the web tool was not run), and for IDTrack on recorded links judged by its
    answer and by its listing of every gene a statement names: the IDs each does not get right as a bar from
    zero split by kind (the truth cannot decide, more or fewer genes than the truth, another gene), its share right,
    and its counts of more genes and of another gene (the Converter's from the same table); under the axis, IDTrack
    less each reading of the Converter, in points, with its interval."""
    y = _head(fig, "a", src.words(
        "on retired human gene IDs, IDTrack is right for {valc:tools.idtrack_recorded_share}% by its answer and "
        "{valc:tools.idtrack_recorded_share_listing}% by its listing",
        bare="on retired human gene IDs, IDTrack by its answer and by its listing"), left, right, top)
    width = right - left
    height = y - bottom
    ax = _canvas(fig, left, bottom, width, height)
    try:
        rates = _rates(src, FOLLOWED, block="history")
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    label, b0, b1 = 0.82, 0.93, 1.53
    c_right, c_more, c_other = 1.86, 2.18, width - 0.02
    x = _scale(b0, b1, 0.0, 0.15)
    pitch = 0.084
    lead = style.LEAD["small"]
    h1 = height - 0.09
    _kinds_key(ax, 0.17, h1, gap=0.07)
    h2 = h1 - 2 * lead - 0.03
    _t(ax, (b0 + b1) / 2, h2, "not right", color=style.SECONDARY, ha="center")
    _t(ax, c_right, h2, "right", color=style.SECONDARY, ha="right")
    _t(ax, c_more, h2 + lead / 2, "more\ngenes", color=style.SECONDARY, ha="right")
    _t(ax, c_other, h2 + lead / 2, "another\ngene", color=style.SECONDARY, ha="right")
    rows = (("REST service, followed", "careful", True, "rest_followed", "tools.service_followed",
             "tools.service_followed_share"),
            ("Converter: all", "other", True, "converter_all", None, "tools.converter_all_share"),
            ("its best branch", "other", True, "converter_best", None, "tools.converter_best_share"),
            ("IDTrack: its answer", "idtrack", True, RECORDED, "tools.idtrack_recorded",
             "tools.idtrack_recorded_share"),
            ("its listing", "idtrack", True, f"{RECORDED}_listing", "tools.idtrack_recorded",
             "tools.idtrack_recorded_share_listing"))
    ys = [h2 - 0.05 - (k + 0.5) * pitch for k in range(len(rows))]
    for (words, kind, _, route, stem, share), yy in zip(rows, ys):
        bold = route == RECORDED
        suffix = "_listing" if route.endswith("_listing") else ""
        _row_label(ax, label, yy, words, kind, bold)
        _bar(ax, b0, yy, b1 - b0, 0.044, "track", z=1)
        _stack(ax, x, yy, _not_right(rates[route]), 0.044)
        _t(ax, c_right, yy, _pct(src, share), ha="right", bold=bold)
        if stem is None:  # the Converter's readings: the counts of its row of the same table
            more, other = D.count(float(rates[route]["wrong_more"])), D.count(float(rates[route]["wrong_other"]))
        else:
            more = src.words("{" + stem + "_more_genes" + suffix + "}", bare="")
            other = src.words("{" + stem + "_another_gene" + suffix + "}", bare="")
        _t(ax, c_more, yy, more, ha="right", bold=bold)
        _t(ax, c_other, yy, other, ha="right", bold=bold)
    foot = ys[-1] - pitch / 2 - 0.005
    _axis(ax, b0, b1, foot, (0, 0.05, 0.1, 0.15), ("0", "5", "10", "15%"), hi=0.15)
    _t(ax, 0.17, foot - 0.17, _wrap(fig, src.words(
        "the Converter’s table, by a rule of ours; IDTrack minus it: "
        "all {valc:tools.converter_all_margin} points ({vallow:tools.converter_all_margin} to "
        "{valhigh:tools.converter_all_margin}), best branch {valc:tools.converter_best_margin} "
        "({vallow:tools.converter_best_margin} to {valhigh:tools.converter_best_margin})",
        bare="the Converter’s table, by a rule of ours"), width - 0.19, "small"), color=style.SECONDARY, va="top")


# ---- b: weighted to every retired id ---------------------------------------------------------------------------------


def weighted(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """The same three routes on the sample of hard cases (the stated shares) and weighted to every human gene id
    retired at the release queried (an analysis after the held-out half was opened): the IDs each does not get
    right as a bar from zero with its interval, its share right, and IDTrack less the REST service followed in
    points."""
    y = _head(fig, "b", src.words(
        "weighted to every retired human gene ID,\nIDTrack is right for {aft:after.tools.weighted.idtrack_right} "
        "of the IDs"), left, right, top)
    width = right - left
    height = y - bottom
    ax = _canvas(fig, left, bottom, width, height)
    try:
        rates = _rates(src, FOLLOWED, block="history")
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    label, b0, b1, c_right, c_less = 0.95, 1.06, 1.47, 1.72, width - 0.02
    end = 0.15
    x = _scale(b0, b1, 0.0, end)
    pitch = 0.08
    lead = style.LEAD["small"]
    h1 = height - 0.16
    _t(ax, (b0 + b1) / 2, h1, "not right", color=style.SECONDARY, ha="center")
    _t(ax, c_right, h1, "right", color=style.SECONDARY, ha="right")
    _t(ax, c_less, h1 + lead / 2, "IDTrack minus the\nREST service, points", color=style.SECONDARY, ha="right")
    weights = {"rest_followed": "after.tools.weighted.followed_right", RECORDED: "after.tools.weighted.idtrack_right",
               "rest_one": "after.tools.weighted.once_right"}
    stated = {"rest_followed": "tools.service_followed_share", RECORDED: "tools.idtrack_recorded_share",
              "rest_one": "tools.service_once_share"}
    yy = h1 - 0.03
    for head, which in (("a sample of hard cases", "stated"), ("weighted to every retired ID", "weighted")):
        yy -= lead
        _t(ax, 0.17, yy, head, color=style.SECONDARY)
        yy -= 0.01
        for words, kind, route in ROUTES:
            yy -= pitch
            bold = kind == "idtrack"
            _row_label(ax, label, yy, words, kind)
            _bar(ax, b0, yy, b1 - b0, 0.044, "track", z=1)
            if which == "stated":
                r = rates[route]
                share, low, high = (float(r["rate_und_wrong"]), float(r["boot_low_und_wrong"]),
                                    float(r["boot_high_und_wrong"]))
                text = _pct(src, stated[route])
            else:
                row = src.after(weights[route])
                share, low, high = float(row.value), float(row.low), float(row.high)
                text = src.words("{aft:" + weights[route] + "}")
            _bar(ax, b0, yy, x(1 - share) - b0, 0.044, "ink" if bold else "grey")
            _interval(ax, [x(1 - high), x(1 - low)], yy, style.INK if not bold else style.SECONDARY)
            _t(ax, c_right, yy, text, ha="right", bold=bold)
            if bold:
                less = (src.words("{valc:table1.retired_ids.margin} ({vallow:table1.retired_ids.margin} to "
                                  "{valhigh:table1.retired_ids.margin})", bare="")
                        if which == "stated" else _difference(src, "after.tools.weighted.idtrack_minus_followed",
                                                              points=False))
                _t(ax, c_less, yy, less, ha="right")
        yy -= 0.02
    _axis(ax, b0, b1, yy + 0.02 - pitch / 2, (0, 0.05, 0.1, 0.15), ("0", "5", "10", "15%"), hi=end)


# ---- c: the split by whether the gene record names a successor ------------------------------------------------------


def split(fig, src: Sources, top: float, bottom: float) -> None:
    """The same IDs split by whether Ensembl's gene record names a successor (analyses after the held-out half was
    opened). Left, where it names one: per route the IDs not right by kind, and the IDs right; the paired difference
    of IDTrack less the REST service followed. Right, where it names none: the IDs not right by kind, and the IDs
    answered with nothing. Under them, what the call names where the gene record names none, by the statement each
    answer rests on and by the truth's verdict (the answers from the gene history rest on its events added after the
    release the standard is drawn on, as the panel's note says; Supplementary Note 5), and the IDs right where the
    truth decides between genes."""
    left, right = EDGE, W - style.MARGIN
    diff = src.after("after.tools.successor.idtrack_minus_followed")
    named = src.after("after.tools.no_successor.idtrack_names_gene")
    transcripts = src.after("after.tools.no_successor.idtrack_names_gene.transcript_tier")
    differ = "score alike" if diff.low <= 0 <= diff.high else "differ"
    most = "most" if 2 * transcripts.k > named.k else "some"
    y = _head(fig, "c", src.words(
        f"where the gene history records a successor, IDTrack and the REST service followed {differ}; where it "
        "does not, IDTrack names a gene for {aftk:after.tools.no_successor.idtrack_names_gene} IDs, "
        f"{most} through the successor by transcripts"), left, right, top)
    height = y - bottom
    ax = _canvas(fig, 0.0, bottom, W, height)
    try:
        rates = {(r["successor"], r["route"]): r for r in src.table(BY["successor"][0], block="history", **SAMPLE)}
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    lead = style.LEAD["small"]
    pitch = 0.08
    routes = (("REST service, followed", "careful", "rest_followed", "followed"),
              ("walk of the gene history", "careful", "walk", "walk"),
              ("IDTrack", "idtrack", RECORDED, "idtrack"),
              ("REST service, queried once", "usual", "rest_one", "once"))
    blocks = (("has a successor", 0.0, "the gene history records a successor", "right",
               "after.tools.successor.{}_right", 0.1, (0, 0.05, 0.1), ("0", "5", "10%")),
              ("no successor", 2.62, "the gene history records no successor", "no answer",
               "after.tools.no_successor.{}_nothing", 0.15, (0, 0.05, 0.1, 0.15), ("0", "5", "10", "15%")))
    h1 = height - 0.09
    h2 = h1 - lead - 0.01
    ys = [h2 - 0.045 - (k + 0.5) * pitch for k in range(len(routes))]
    foot = ys[-1] - pitch / 2 - 0.005
    for successor, x0, head, column, row_name, end, ticks, labels in blocks:
        label, b0, b1, c_val = x0 + 0.98, x0 + 1.09, x0 + 1.89, x0 + 2.44
        x = _scale(b0, b1, 0.0, end)
        n = src.after(row_name.format("followed")).n
        _t(ax, x0 + 0.17, h1, head, bold=True)
        _t(ax, (b0 + b1) / 2, h2, "not right", color=style.SECONDARY, ha="center")
        _t(ax, c_val, h2, column, color=style.SECONDARY, ha="right")
        for (words, kind, route, stem), yy in zip(routes, ys):
            bold = kind == "idtrack"
            _row_label(ax, label, yy, words, kind)
            _bar(ax, b0, yy, b1 - b0, 0.044, "track", z=1)
            _stack(ax, x, yy, _not_right(rates[(successor, route)]), 0.044)
            _t(ax, c_val, yy, src.words("{aftk:" + row_name.format(stem) + "}"), ha="right", bold=bold)
        _axis(ax, b0, b1, foot, ticks, labels, hi=end)
        _t(ax, c_val, foot - 0.035, "of " + D.count(n), color=style.SECONDARY, ha="right", va="top")
    under = foot - 0.17
    # left: the paired difference where the gene record names a successor, and where the truth decides
    _t(ax, 0.17, under, src.words(
        "IDTrack minus the REST service followed: {aft:after.tools.successor.idtrack_minus_followed} points "
        "({aftlow:after.tools.successor.idtrack_minus_followed} to "
        "{afthigh:after.tools.successor.idtrack_minus_followed})\nwhere the gene history decides between "
        "genes:\nIDTrack {aftk:after.tools.decided.idtrack_right} of {aftn:after.tools.decided.idtrack_right}"
        ", the REST service {aftk:after.tools.decided.followed_right} of {aftn:after.tools.decided.followed_right}"),
       color=style.SECONDARY, va="top")
    # right: what the call names where the gene record names none
    sx0, sx1 = 2.62 + 0.17, W - 0.05
    _t(ax, sx0, under, src.words("the {aftk:after.tools.no_successor.idtrack_names_gene} IDs IDTrack answers, "
                                 "from Ensembl’s recorded events:"),
       color=style.SECONDARY,
       va="top")
    sy = under - lead - 0.045
    parts = ("after.tools.no_successor.idtrack_names_gene.transcript_tier",
             "after.tools.no_successor.idtrack_names_gene.gene_tier",
             "after.tools.no_successor.idtrack_names_gene.id_not_in_annotation")
    scale = (sx1 - sx0) / float(named.k)
    at = sx0
    for k, name in enumerate(parts):
        size = float(src.after(name).k) * scale
        _bar(ax, at, sy, size, 0.04, "second" if name.endswith("transcript_tier") else "record")
        if k:
            ax.plot([at, at], [sy - 0.02, sy + 0.02], color=style.PAPER, linewidth=0.8, zorder=4)
        at += size
    _t(ax, sx0, sy - 0.04, _wrap(fig, src.words(
        "{aftk:after.tools.no_successor.idtrack_names_gene.transcript_tier} by the successor by transcripts, "
        "{aftk:after.tools.no_successor.idtrack_names_gene.gene_tier} by gene history added after the standard’s "
        "release, "
        "{aftk:after.tools.no_successor.idtrack_names_gene.id_not_in_annotation} for an ID that its release’s "
        "annotation lacks; by the gene history, {aftk:after.tools.no_successor.idtrack_names_gene.undetermined} "
        "are undecided and {aftk:after.tools.no_successor.idtrack_names_gene.another_gene} on another gene"),
        sx1 - sx0, "small"),
       color=style.SECONDARY, va="top")


# ---- d, e, f: the routes by distance, region and tier -----------------------------------------------------------------


def _finding(src: Sources, by: str, plain: str) -> str:
    """The title of one small multiple: a finding its own table bears out, else `plain`. Distance: the REST service
    queried once misses the most of every mark at the farthest distance, so that it misses most often there. Region:
    every route misses the most where the id is not in its release's annotation. Tier: where only the second tier,
    Ensembl's events of transcripts and translations, names one, the truth cannot decide more than half of IDTrack's
    answers (on recorded links), so that most are not right."""
    path, column = BY[by]
    try:
        rows = {(r[column], r["route"]): r for r in src.table(path, **SAMPLE, **(
            {"block": "history"} if by != "tier" else {}))}
        miss = {k: 1 - float(r["rate_und_wrong"]) for k, r in rows.items()
                if k[0] in dict(GROUPS[by]) and k[1] in {route for _, _, route in ROUTES}}
        if by == "distance":
            far = GROUPS[by][-1][0]
            if max(miss, key=miss.get) == (far, "rest_one"):
                return "the REST service queried once misses most often at 31 or more releases"
        elif by == "region":
            absent = GROUPS[by][-1][0]
            if all(miss[(absent, route)] == max(miss[(g, route)] for g, _ in GROUPS[by]) for _, _, route in ROUTES):
                return "every route misses most often where the ID is not in its annotation"
        elif by == "tier":
            r = rows[("transcript", RECORDED)]
            if float(r["undetermined"]) > float(r["lines"]) / 2 and miss[("transcript", RECORDED)] > 0.5:
                return "where only the second tier names one, the gene history cannot decide most of IDTrack’s answers"
    except (sources.Awaited, KeyError, ValueError):
        pass
    return plain


def groups(fig, src: Sources, by: str, left: float, right: float, top: float, bottom: float) -> None:
    """One small multiple under its heading: the held-out IDs grouped by `by` (the distance in releases, the
    region of the id at its release, the tier of Ensembl's record that names a successor), and in each group, per
    route of Figure 6e, the share of the group's IDs it does not get right, a mark on a hairline from zero; a group
    that holds few of the IDs says so under its words. No interval is drawn: the IDs of one
    lineage go together. The distances are named by an axis title along the groups; under the tiers' axis, the one
    gloss of the sheet's shorthand "the second tier" (the title's)."""
    width = right - left
    ax = _canvas(fig, left, bottom, width, top - bottom)
    path, column = BY[by]
    try:
        rates = {(r[column], r["route"]): r for r in src.table(path, **SAMPLE, **(
            {"block": "history"} if by != "tier" else {}))}
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    end, ticks, labels = SCALE[by]
    label, a0, a1 = 0.68, 0.76, width - 0.1
    x = _scale(a0, a1, 0.0, end)
    sub, gap = 0.058, 0.042
    yy = top - bottom - 0.01
    total = sum(float(rates[(g, "rest_followed")]["lines"]) for g, _ in GROUPS[by])
    for value, words in GROUPS[by]:
        group_top = yy
        wrapped = _wrap(fig, words, label - 0.04, "small")
        if float(rates[(value, "rest_followed")]["lines"]) < FEW * total:
            wrapped += "\n(few IDs)"
        _t(ax, label, yy - 1.5 * sub, wrapped, ha="right")
        for k, (_, kind, route) in enumerate(ROUTES):
            ry = group_top - (k + 0.5) * sub
            ax.plot([a0, a1], [ry, ry], color=style.HAIRLINE, linewidth=style.LINE, zorder=1)
            D.mark(ax, x(1 - float(rates[(value, route)]["rate_und_wrong"])), ry, kind, filled(kind), 3.0)
        yy -= 3 * sub + gap
    foot = yy + gap - 0.005
    ax.plot([a0, a0], [foot, top - bottom - 0.01], color=style.SECONDARY, linewidth=style.LINE, zorder=2)
    _axis(ax, a0, a1, foot, ticks, labels, hi=end)
    _t(ax, (a0 + a1) / 2, foot - 0.125, "not right", color=style.SECONDARY, ha="center", va="top")
    if by == "distance":  # what the groups' numbers count, along them
        ax.text(0.1, (foot + top - bottom - 0.01) / 2, "distance (releases)", fontsize=style.SIZE["small"],
                color=style.SECONDARY, ha="center", va="center", rotation=90)
    elif by == "tier":  # the title's shorthand, glossed once on the sheet
        _t(ax, 0.05, foot - 0.125 - 1.5 * style.LEAD["small"], _wrap(
            fig, "the second tier: Ensembl’s events of transcripts and translations, walked plainly", width - 0.08,
            "small"), color=style.SECONDARY, va="top")


# ---- g: the default call with inferred links --------------------------------------------------------------------------


def default(fig, src: Sources, top: float, bottom: float) -> None:
    """IDTrack on recorded links beside the default call, with inferred links, on the same IDs: the IDs each does
    not get right by kind, its share right and its IDs on another gene; then the answers
    the default call gives beyond the gene history, by what each rests on: the successor by transcripts (the
    second tier's tint with a blue edge),
    the identical place and a shared identifier (inferred links, hatched green), ties (half
    filled; a stored tie keeps no note of what it rests on). Analyses after the held-out half was opened."""
    left, right = EDGE, W - style.MARGIN
    y = _head(fig, "g", src.words(
        "with inferred links, its default, IDTrack answers {aftk:after.tools.default.beyond_record} IDs "
        "beyond Ensembl’s gene history; judged by that history, it is right for {aft:after.tools.default.right}"),
        left, right, top, "the gene history cannot credit an inferred link; Fig. 6d judges them by sequence")
    height = y - bottom - 0.04
    ax = _canvas(fig, 0.0, bottom, W, height)
    try:
        rates = _rates(src, FOLLOWED, block="history")
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    lead = style.LEAD["small"]
    pitch = 0.088
    label, b0, b1, c_right, c_other = 1.07, 1.18, 1.78, 2.10, 2.50
    end = 0.15
    x = _scale(b0, b1, 0.0, end)
    h1 = height - 0.1
    _t(ax, (b0 + b1) / 2, h1, "not right", color=style.SECONDARY, ha="center")
    _t(ax, c_right, h1, "right", color=style.SECONDARY, ha="right")
    _t(ax, c_other, h1 + lead / 2, "another\ngene", color=style.SECONDARY, ha="right")
    rows = (("without inferred links", RECORDED, _pct(src, "tools.idtrack_recorded_share"),
             src.words("{tools.idtrack_recorded_another_gene}", bare="")),
            ("with inferred links", DEFAULT, src.words("{aft:after.tools.default.right}"),
             src.words("{aftk:after.tools.default.another_gene}")))
    ys = [h1 - 0.05 - (k + 0.5) * pitch for k in range(len(rows))]
    for (words, route, right_text, other_text), yy in zip(rows, ys):
        _row_label(ax, label, yy, "IDTrack, " + words, "idtrack")
        _bar(ax, b0, yy, b1 - b0, 0.044, "track", z=1)
        _stack(ax, x, yy, _not_right(rates[route]), 0.044)
        _t(ax, c_right, yy, right_text, ha="right", bold=True)
        _t(ax, c_other, yy, other_text, ha="right", bold=True)
    foot = ys[-1] - pitch / 2 - 0.005
    _axis(ax, b0, b1, foot, (0, 0.05, 0.1, 0.15), ("0", "5", "10", "15%"), hi=end)
    _kinds_key(ax, 0.17, foot - 0.2, gap=0.07)
    # the answers beyond the gene record, by what each rests on
    beyond = src.after("after.tools.default.beyond_record")
    parts = (("after.tools.default.beyond_record.transcript_record", "second", D.STATEMENTS["content"][0]),
             ("after.tools.default.beyond_record.same_coordinates", "inferred", D.STATEMENTS["place"][0]),
             ("after.tools.default.beyond_record.shared_identifier", "inferred",
              D.STATEMENTS["keys"][0]),
             ("after.tools.default.beyond_record.tie", "tie", "ties"))
    sx0, sx1 = 2.72, W - 0.05
    say = _wrap(fig, "the evidence of each answer beyond the gene history", sx1 - sx0, "small")
    _t(ax, sx0, h1 + lead / 2, say, color=style.SECONDARY, va="top")
    sy = h1 + lead / 2 - (say.count("\n") + 1) * lead - 0.07 - lead
    scale = (sx1 - sx0) / float(beyond.k)
    at = sx0
    spans = []
    for name, fill, words in parts:
        k = float(src.after(name).k)
        if fill == "tie":
            _tied(ax, at, at + k * scale, sy, 0.06)
        else:
            _bar(ax, at, sy, k * scale, 0.06, fill)
        spans.append((at, at + k * scale, name, words))
        at += k * scale
    # each part's count and words beside it: under the bar, or over it for a part too narrow for its words
    lead2 = style.LEAD["small"]
    for k, (a, b, name, words) in enumerate(spans):
        over = k == 1
        last = k == len(spans) - 1
        tx, ha = (b, "right") if last else (a, "left")
        ty = sy + 0.04 + lead2 if over else sy - 0.045
        text = src.words("{aftk:" + name + "}") + " " + words
        _t(ax, tx, ty, _wrap(fig, text, 0.95 if over else (0.55 if last else 0.85), "small"), ha=ha, va="top",
           color=style.SECONDARY)
        if over:
            ax.plot([a + 0.004] * 2, [sy + 0.03, ty - lead2 + 0.01], color=style.SECONDARY, linewidth=0.4, zorder=2)
    # how the count of the title is made of the counts of panel c, where the rows add up to it
    named, by_history, only = (src.after(f"after.tools.{name}") for name in (
        "no_successor.idtrack_names_gene", "no_successor.idtrack_names_gene.gene_tier",
        "default.beyond_recorded_links"))
    if named.k - by_history.k + only.k == beyond.k:
        sums = ("{aftk:after.tools.default.beyond_record} = the {aftk:after.tools.no_successor.idtrack_names_gene} of "
                "c, less the {aftk:after.tools.no_successor.idtrack_names_gene.gene_tier} that the gene history "
                "gives, plus {aftk:after.tools.default.beyond_recorded_links} answered only with inferred links")
    else:
        sums = ("with inferred links IDTrack names a gene for {aftk:after.tools.default.beyond_recorded_links} "
                "IDs more than without them")
    _t(ax, sx0, sy - 0.045 - 2.25 * lead2, _wrap(fig, src.words(sums), sx1 - sx0, "small"), color=style.SECONDARY,
       va="top")


# ---- the sheet ------------------------------------------------------------------------------------------------------


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    top = HEIGHT - 0.055
    forms(fig, src, left=EDGE, right=2.56, top=top, bottom=top - 1.42)
    weighted(fig, src, left=2.62, right=W - style.MARGIN, top=top, bottom=top - 1.42)
    split(fig, src, top=top - 1.5, bottom=top - 2.84)
    gt = top - 2.94
    third = (W - EDGE) / 3
    heads = (("d", "distance", "by the distance in releases to the target release", None),
             ("e", "region", "by where the ID stood at its release", None),
             ("f", "tier", "by the kind of evidence that names a successor", None))
    unders = [_head(fig, letter, _finding(src, by, title), EDGE + k * third, EDGE + (k + 1) * third - 0.04, gt, note)
              for k, (letter, by, title, note) in enumerate(heads)]
    canvas_top = min(unders) - 0.03
    canvas_bottom = canvas_top - 1.1
    for k, (_, by, _, _) in enumerate(heads):
        groups(fig, src, by, left=EDGE + k * third, right=EDGE + (k + 1) * third - 0.04,
               top=canvas_top, bottom=canvas_bottom)
    key = _canvas(fig, 0.0, canvas_bottom - 0.19, W, 0.2)
    _routes_key(key, 0.19, 0.1)
    default(fig, src, top=canvas_bottom - 0.25, bottom=0.02)
    return fig
