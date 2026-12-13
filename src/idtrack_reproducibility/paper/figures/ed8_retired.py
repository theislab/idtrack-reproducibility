"""Extended Data Figure 8: retired gene ids in full. The held-out questions on retired human gene ids of the
comparison with Ensembl's own history service (Figure 6f), taken apart: what each route answers that is not right,
by kind; the two forms of the set on which one call is judged; the same shares weighted to every retired id; the
split by whether the gene record names a successor; the routes by distance, region and tier of the record; and the
default call with inferred links.

- a, both forms of the judged set: the questions each route does not read right, by kind (`forms`);
- b, the shares of the sample of hard cases beside the same shares weighted to every retired id (`weighted`);
- c, the split by whether Ensembl's gene record names a successor, and what the call names where it names none
  (`split`);
- d, e, f, the routes by the distance in releases, by the region the id stood in and by the tier of Ensembl's record
  that names a successor (`groups`);
- g, the default call with inferred links: what it answers beyond the gene record, by what each answer rests on
  (`default`).

Sources: the experiment `tools` (docs/experiments/tools.md), its held-out tables under
`results/experiments/sealed/tools/tables/`, and the table of analyses made after the held-out half was opened
(`results/paper/after_opening.tsv`). The routes drawn are those of Figure 6f; a table of merged releases and the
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

HEIGHT = 6.50
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 7
"""The number of lettered panels (a to g)."""
HEADLINE = ("Retired gene ids in full: both forms of the judged set, the routes by distance, region and tier, the "
            "split by successor, the weighted shares, the default call.")
W = style.WIDTH
NOTE = "small"
"""The size of the panels' notes: the smallest type, as in Figure 6."""

TABLES = "results/experiments/sealed/tools/tables/"
FOLLOWED = TABLES + "followed_sealed.tsv"
BY = {"distance": (TABLES + "followed_by_distance_sealed.tsv", "dist_bin"),
      "region": (TABLES + "followed_by_region_sealed.tsv", "region"),
      "tier": (TABLES + "followed_by_tier_sealed.tsv", "tier"),
      "successor": (TABLES + "followed_by_successor_sealed.tsv", "successor")}
SAMPLE = {"organism": "homo_sapiens", "subset": "a1+astar", "half": "sealed"}
"""The held-out questions on retired human gene ids (the rows the keys `tools.*` read; the tables that split them by
block are read in the block `history`, the old ids)."""
RECORDED = f"idtrack_{sources.LABEL}_recorded"
DEFAULT = f"idtrack_{sources.LABEL}_inferred"

ROUTES = (("service, to its end", "careful", "rest_followed"),
          ("one call", "idtrack", RECORDED),
          ("service, asked once", "usual", "rest_one"))
"""The routes of Figure 6f, in its order: Ensembl's service followed to the end of every chain (a careful route), one
call on recorded links, the service asked once (what is usually done)."""
GROUPS = {
    "distance": (("1-5", "1–5"), ("6-15", "6–15"), ("16-30", "16–30"), ("31+", "31 or more")),
    "region": (("primary", "primary assembly"), ("patch", "patch or haplotype"),
               ("not in the release's GTF", "not in its release’s annotation")),
    "tier": (("gene", "the gene record"), ("transcript", "the record of transcripts"), ("none", "no tier")),
}
"""The groups each small multiple draws, by the table's own value and the words printed. The tier of the record of
translations names a successor for a single question; it is left out and the note says so."""
SCALE = {"distance": (0.15, (0, 0.05, 0.10, 0.15), ("0", "5", "10", "15%")),
         "region": (0.5, (0, 0.25, 0.5), ("0", "25", "50%")),
         "tier": (0.8, (0, 0.4, 0.8), ("0", "40", "80%"))}
"""Each small multiple's axis of questions not read right: its end, ticks and labels (from zero; the largest share
of each table lies within its end)."""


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
         "inferred": {"facecolor": style.ground("inferred"), "edgecolor": style.EXTERNAL, "hatch": "//////",
                      "linewidth": 0.5},
         "harm": {"facecolor": style.HARM, "edgecolor": "none"},
         "track": {"facecolor": style.LANE, "edgecolor": "none"},
         "grey": {"facecolor": style.MUTED, "edgecolor": "none"},
         "ink": {"facecolor": style.INK, "edgecolor": "none"},
         "undecided": {"facecolor": style.PAPER, "edgecolor": style.SECONDARY, "linewidth": 0.5}}
"""A bar's fills: "record" (solid blue: Ensembl's record), "inferred" (hatched green on its tint: an inferred link),
"harm" (orange: another gene), "track" (an axis's pale track), "grey" (more genes than the truth), "ink", and
"undecided" (open: a question the truth cannot decide, counted as not right)."""


def _bar(ax, x: float, y: float, length: float, height: float, fill: str, z: float = 3) -> None:
    """A bar from (x, y - height / 2) to the right, in one of `FILLS`."""
    if length <= 0:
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
    """The questions a route does not read right, as shares of the row's questions in the order the bars stack them:
    the truth cannot decide (counted as not right), more genes than the truth, a part of the truth's genes, nothing
    where the truth names a gene, another gene."""
    lines = float(row["lines"])
    return [(float(row["undetermined"]) / lines, "undecided"), (float(row["wrong_more"]) / lines, "grey"),
            (float(row["wrong_incomplete"]) / lines, "grey"), (float(row["wrong_nothing"]) / lines, "grey"),
            (float(row["wrong_other"]) / lines, "harm")]


def _stack(ax, x, y: float, parts, height: float) -> None:
    """The parts of a bar of questions not read right, from zero on the scale `x`, each in its fill."""
    at = 0.0
    for share, fill in parts:
        if share > 0:
            _bar(ax, x(at), y, x(at + share) - x(at), height, fill, z=3.5)
        at += share


def _kinds_key(ax, x: float, y: float, gap: float = 0.1) -> float:
    """The key of the parts of a bar of questions not read right, on one line from (x, y); returns its right end."""
    for fill, words in (("undecided", "the truth cannot decide"), ("grey", "more genes than the truth"),
                        ("harm", "another gene")):
        _bar(ax, x, y, 0.1, 0.04, fill)
        _t(ax, x + 0.13, y, words, color=style.SECONDARY)
        x += 0.13 + _width(ax.figure, words, "small") + gap
    return x - gap


def _difference(src: Sources, name: str, points: bool = True) -> str:
    """An after-opening row of a difference in points, with its interval, as a column prints it."""
    unit = " points" if points else ""
    return src.words("{aft:" + name + "}" + unit + " ({aftlow:" + name + "} to {afthigh:" + name + "})")


# ---- a: both forms of the judged set -----------------------------------------------------------------------------


def forms(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """The held-out questions on retired human gene ids, for Ensembl's service followed to its end and for one call
    on recorded links judged by its answer and by its listing of every gene a statement names: the questions each
    does not read right as a bar from zero split by kind (the truth cannot decide, more genes than the truth, another
    gene), its share right, and its counts of more genes and of another gene."""
    y = _head(fig, "a", src.words(
        "both forms of the judged set: one call reads {valc:tools.idtrack_recorded_share}% by its answer and "
        "{valc:tools.idtrack_recorded_share_listing}% by its listing",
        bare="both forms of the judged set: one call by its answer and by its listing"), left, right, top, src.words(
        "{tools.old_ids} held-out questions on retired human gene ids, a sample of hard cases; truth: Ensembl’s gene "
        "record, no gene where it names no successor; the call was judged by its listing of every gene a statement "
        "names until the day before the held-out half was opened, then, after its rates under the listing had been "
        "read over both halves, by its answer",
        bare="held-out questions on retired human gene ids, a sample of hard cases"))
    width = right - left
    height = y - bottom - 0.02
    ax = _canvas(fig, left, bottom, width, height)
    try:
        rates = _rates(src, FOLLOWED, block="history")
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    label, mk, b0, b1 = 0.74, 0.79, 0.86, 1.46
    c_right, c_more, c_other = 1.80, 2.13, width - 0.02
    x = _scale(b0, b1, 0.0, 0.1)
    pitch = 0.088
    lead = style.LEAD["small"]
    h1 = height - 0.035
    _kinds_key(ax, 0.04, h1)
    h2 = h1 - lead - 0.035
    _t(ax, (b0 + b1) / 2, h2, "not read right", color=style.SECONDARY, ha="center")
    _t(ax, c_right, h2, "right", color=style.SECONDARY, ha="right")
    _t(ax, c_more, h2, "more genes", color=style.SECONDARY, ha="right")
    _t(ax, c_other, h2, "another gene", color=style.SECONDARY, ha="right")
    rows = (("service, to its end", "careful", True, "rest_followed", "tools.service_followed",
             "tools.service_followed_share"),
            ("one call: its answer", "idtrack", True, RECORDED, "tools.idtrack_recorded",
             "tools.idtrack_recorded_share"),
            ("its listing", "idtrack", False, f"{RECORDED}_listing", "tools.idtrack_recorded",
             "tools.idtrack_recorded_share_listing"))
    ys = [h2 - 0.035 - (k + 0.5) * pitch for k in range(len(rows))]
    for (words, kind, filled, route, stem, share), yy in zip(rows, ys):
        bold = route == RECORDED
        suffix = "_listing" if route.endswith("_listing") else ""
        _t(ax, label, yy, words, ha="right", bold=bold)
        D.mark(ax, mk, yy, kind, filled, 3.0)
        _bar(ax, b0, yy, b1 - b0, 0.044, "track", z=1)
        _stack(ax, x, yy, _not_right(rates[route]), 0.044)
        _t(ax, c_right, yy, _pct(src, share), ha="right", bold=bold)
        _t(ax, c_more, yy, src.words("{" + stem + "_more_genes" + suffix + "}", bare=""), ha="right", bold=bold)
        _t(ax, c_other, yy, src.words("{" + stem + "_another_gene" + suffix + "}", bare=""), ha="right", bold=bold)
    _axis(ax, b0, b1, ys[-1] - pitch / 2 - 0.005, (0, 0.05, 0.1), ("0", "5", "10%"))


# ---- b: weighted to every retired id ---------------------------------------------------------------------------------


def weighted(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """The same three routes on the sample of hard cases (the stated shares) and weighted to every human gene id
    retired at the release asked (an analysis after the held-out half was opened): the questions each does not read
    right as a bar from zero with its interval, its share right, and one call less the service followed in points."""
    y = _head(fig, "b", src.words(
        "weighted to every retired human gene id, one call reads {aft:after.tools.weighted.idtrack_right} and the "
        "service followed {aft:after.tools.weighted.followed_right}"), left, right, top,
        "held-out questions on ids retired at the release asked, each weighted by the share of all such ids its "
        "class of the sample holds (the questions drawn as hard cases hold no class and are left out); intervals: a "
        "bootstrap over lineages; the weighted shares are an analysis after the held-out half was opened "
        "(Supplementary Table 3)")
    width = right - left
    height = y - bottom - 0.02
    ax = _canvas(fig, left, bottom, width, height)
    try:
        rates = _rates(src, FOLLOWED, block="history")
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    label, mk, b0, b1, c_right, c_less = 0.74, 0.79, 0.86, 1.36, 1.67, width - 0.02
    x = _scale(b0, b1, 0.0, 0.1)
    pitch = 0.08
    lead = style.LEAD["small"]
    h1 = height - 0.035
    _t(ax, (b0 + b1) / 2, h1, "not read right", color=style.SECONDARY, ha="center")
    _t(ax, c_right, h1, "right", color=style.SECONDARY, ha="right")
    _t(ax, c_less, h1, "one call less the service", color=style.SECONDARY, ha="right")
    weights = {"rest_followed": "after.tools.weighted.followed_right", RECORDED: "after.tools.weighted.idtrack_right",
               "rest_one": "after.tools.weighted.once_right"}
    stated = {"rest_followed": "tools.service_followed_share", RECORDED: "tools.idtrack_recorded_share",
              "rest_one": "tools.service_once_share"}
    yy = h1 - 0.02
    blocks = (("a sample of hard cases", "stated"), ("weighted to every retired id", "weighted"))
    for head, which in blocks:
        yy -= lead
        _t(ax, 0.04, yy, head, color=style.SECONDARY)
        yy -= 0.02
        for words, kind, route in ROUTES:
            yy -= pitch
            bold = kind == "idtrack"
            _t(ax, label, yy, words, ha="right", bold=bold)
            D.mark(ax, mk, yy, kind, True, 3.0)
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
            _interval(ax, [x(1 - high), x(1 - low)], yy, style.SECONDARY if bold else style.INK)
            _t(ax, c_right, yy, text, ha="right", bold=bold)
            if bold:
                less = (src.words("{valc:table1.retired_ids.margin} ({vallow:table1.retired_ids.margin} to "
                                  "{valhigh:table1.retired_ids.margin})", bare="")
                        if which == "stated" else _difference(src, "after.tools.weighted.idtrack_minus_followed",
                                                              points=False))
                _t(ax, c_less, yy, less, ha="right", bold=True)
        yy -= 0.03
    foot = yy + 0.03 - pitch / 2
    _axis(ax, b0, b1, foot, (0, 0.05, 0.1), ("0", "5", "10%"))
    _t(ax, c_less, foot - 0.035, "points", color=style.SECONDARY, ha="right", va="top")


# ---- c: the split by whether the gene record names a successor ------------------------------------------------------


def split(fig, src: Sources, top: float, bottom: float) -> None:
    """The same questions split by whether Ensembl's gene record names a successor (analyses after the held-out half
    was opened). Left, where it names one: per route the questions not read right by kind, and the questions read
    right; the paired difference of one call less the service followed. Right, where it names none: the questions
    not read right by kind, and the questions answered with nothing. Under them, what the call names where the gene
    record names none, by the statement each answer rests on and by the truth's verdict, and the share right where
    the truth decides between genes."""
    left, right = style.MARGIN, W
    level = (src.after("after.tools.successor.idtrack_minus_followed").low <= 0
             <= src.after("after.tools.successor.idtrack_minus_followed").high)
    y = _head(fig, "c", src.words(
        "where the gene record names a successor, one call and the service followed are "
        + ("level" if level else "apart") + "; where it names none, the call names a gene for "
        "{aftk:after.tools.no_successor.idtrack_names_gene} questions, most from Ensembl’s record of transcripts"),
        left, right, top,
        "the questions of a split by Ensembl’s gene record; truth as in a; a walk of the gene record’s events answers "
        "as the service followed does; analyses after the held-out half was opened (Supplementary Table 3)")
    height = y - bottom - 0.02
    ax = _canvas(fig, 0.0, bottom, W, height)
    try:
        rates = {(r["successor"], r["route"]): r for r in src.table(BY["successor"][0], block="history", **SAMPLE)}
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    lead = style.LEAD["small"]
    pitch = 0.08
    routes = (("service, to its end", "careful", "rest_followed", "followed"),
              ("walk of the gene record", "careful", "walk", "walk"),
              ("one call", "idtrack", RECORDED, "idtrack"),
              ("service, asked once", "usual", "rest_one", "once"))
    blocks = (("has a successor", 0.0, "the gene record names a successor", "right",
               "after.tools.successor.{}_right", 0.1, (0, 0.05, 0.1), ("0", "5", "10%")),
              ("no successor", 2.62, "the gene record names none", "nothing",
               "after.tools.no_successor.{}_nothing", 0.15, (0, 0.05, 0.1, 0.15), ("0", "5", "10", "15%")))
    h1 = height - 0.035
    h2 = h1 - lead
    ys = [h2 - 0.035 - (k + 0.5) * pitch for k in range(len(routes))]
    foot = ys[-1] - pitch / 2 - 0.005
    for successor, x0, head, column, row_name, end, ticks, labels in blocks:
        label, mk, b0, b1, c_val = x0 + 0.92, x0 + 0.97, x0 + 1.04, x0 + 1.84, x0 + 2.40
        x = _scale(b0, b1, 0.0, end)
        n = src.after(row_name.format("followed")).n
        _t(ax, x0 + 0.04, h1, head, bold=True)
        _t(ax, (b0 + b1) / 2, h2, "not read right", color=style.SECONDARY, ha="center")
        _t(ax, c_val, h2, column, color=style.SECONDARY, ha="right")
        for (words, kind, route, stem), yy in zip(routes, ys):
            bold = kind == "idtrack"
            _t(ax, label, yy, words, ha="right", bold=bold)
            D.mark(ax, mk, yy, kind, True, 3.0)
            _bar(ax, b0, yy, b1 - b0, 0.044, "track", z=1)
            _stack(ax, x, yy, _not_right(rates[(successor, route)]), 0.044)
            _t(ax, c_val, yy, src.words("{aftk:" + row_name.format(stem) + "}"), ha="right", bold=bold)
        _axis(ax, b0, b1, foot, ticks, labels, hi=end)
        _t(ax, c_val, foot - 0.035, "of " + D.count(n), color=style.SECONDARY, ha="right", va="top")
    # the paired difference where the record names a successor, between the service's row and the call's
    yb, yc = ys[0], ys[2]
    bx = 0.97 + 0.035
    ax.plot([bx, bx + 0.015, bx + 0.015, bx], [yb, yb, yc, yc], color=style.SECONDARY, linewidth=style.LINE, zorder=4)
    _t(ax, 0.04, (yb + yc) / 2 - 0.004, src.words(
        "the call less\nthe service:\n{aft:after.tools.successor.idtrack_minus_followed} points\n"
        "({aftlow:after.tools.successor.idtrack_minus_followed} to "
        "{afthigh:after.tools.successor.idtrack_minus_followed})"), color=style.SECONDARY, va="center")
    # what the call names where the gene record names none
    named = src.after("after.tools.no_successor.idtrack_names_gene")
    parts = (("after.tools.no_successor.idtrack_names_gene.transcript_tier", "record",
              "Ensembl’s record of transcripts"),
             ("after.tools.no_successor.idtrack_names_gene.gene_tier", "record", "the gene record, as a walk reads it"),
             ("after.tools.no_successor.idtrack_names_gene.id_not_in_annotation", "grey",
              "an id its annotation file lacks"))
    sx0, sx1 = 2.62 + 0.04, W - 0.03
    sy = foot - 0.2
    _t(ax, sx0, sy + 0.07, src.words("the {aftk:after.tools.no_successor.idtrack_names_gene} questions on which the "
                                     "call names a gene, by what the answer rests on:"), color=style.SECONDARY)
    scale = (sx1 - sx0) / float(named.k)
    at = sx0
    for name, fill, words in parts:
        k = float(src.after(name).k)
        if fill == "record":
            _bar(ax, at, sy, k * scale, 0.05, "record")
        else:
            _bar(ax, at, sy, k * scale, 0.05, "undecided")
        at += k * scale
    _t(ax, sx0, sy - 0.07, src.words(
        "{aftk:after.tools.no_successor.idtrack_names_gene.transcript_tier} the record of transcripts ("
        "{aftk:after.tools.no_successor.idtrack_names_gene.transcript_tier.equal_to_walk} as a walk of it reaches), "
        "{aftk:after.tools.no_successor.idtrack_names_gene.gene_tier} the gene record as a walk reads it, "
        "{aftk:after.tools.no_successor.idtrack_names_gene.id_not_in_annotation} an id its annotation file lacks; "
        "the truth: {aftk:after.tools.no_successor.idtrack_names_gene.undetermined} cannot decide, "
        "{aftk:after.tools.no_successor.idtrack_names_gene.another_gene} another gene"), color=style.SECONDARY,
       va="top")
    _t(ax, 0.04, sy - 0.07, src.words(
        "where the truth decides between genes, right: one call {aftk:after.tools.decided.idtrack_right} of "
        "{aftn:after.tools.decided.idtrack_right}, the service {aftk:after.tools.decided.followed_right} of "
        "{aftn:after.tools.decided.followed_right}"), color=style.SECONDARY, va="top")


# ---- d, e, f: the routes by distance, region and tier -----------------------------------------------------------------


def groups(fig, src: Sources, letter: str, by: str, title: str, note: str, left: float, right: float, top: float,
           bottom: float) -> None:
    """One small multiple: the held-out questions grouped by `by` (the distance in releases, the region of the id
    at its release, the tier of Ensembl's record that names a successor), and in each group, per route of Figure 6f,
    the share of the group's questions it does not read right, a mark on a hairline from zero. The groups' sizes are
    drawn as thin grey bars beside their words; no interval is drawn (the questions of one lineage go together)."""
    y = _head(fig, letter, title, left, right, top, note)
    width = right - left
    height = y - bottom - 0.02
    ax = _canvas(fig, left, bottom, width, height)
    path, column = BY[by]
    try:
        rates = {(r[column], r["route"]): r for r in src.table(path, **SAMPLE, **(
            {"block": "history"} if by != "tier" else {}))}
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    end, ticks, labels = SCALE[by]
    label, a0, a1 = 0.66, 0.74, width - 0.06
    x = _scale(a0, a1, 0.0, end)
    sub = 0.062
    gap = 0.04
    yy = height - 0.02
    total = sum(float(rates[(g, "rest_followed")]["lines"]) for g, _ in GROUPS[by])
    for value, words in GROUPS[by]:
        group_top = yy
        mid = yy - 1.5 * sub
        _t(ax, label - 0.03, mid + 0.01, _wrap(fig, words, label - 0.07, "small"), ha="right")
        share = float(rates[(value, "rest_followed")]["lines"]) / total
        _bar(ax, label - 0.03 - 0.25 * share, mid - 0.075 if "\n" in _wrap(fig, words, label - 0.07, "small")
             else mid - 0.05, 0.25 * share, 0.014, "grey")
        for k, (_, kind, route) in enumerate(ROUTES):
            ry = group_top - (k + 0.5) * sub
            ax.plot([a0, a1], [ry, ry], color=style.HAIRLINE, linewidth=style.LINE, zorder=1)
            r = rates[(value, route)]
            miss = 1 - float(r["rate_und_wrong"])
            D.mark(ax, x(miss), ry, kind, True, 3.0)
        yy -= 3 * sub + gap
    foot = yy + gap - 0.005
    ax.plot([a0, a0], [foot, height - 0.02], color=style.SECONDARY, linewidth=style.LINE, zorder=2)
    _axis(ax, a0, a1, foot, ticks, labels, hi=end)


# ---- g: the default call with inferred links --------------------------------------------------------------------------


def default(fig, src: Sources, top: float, bottom: float) -> None:
    """One call on recorded links beside the default call, with inferred links, on the same questions: the
    questions each does not read right by kind, its share right and its questions on another gene; then the answers
    the default call gives beyond the gene record, by what each rests on: Ensembl's record of transcripts (blue),
    the identical place and an identifier another database shares (inferred links, hatched green), ties (half
    filled; a stored tie keeps no note of what it rests on). Analyses after the held-out half was opened."""
    left, right = style.MARGIN, W
    y = _head(fig, "g", src.words(
        "with inferred links, the default call answers {aftk:after.tools.default.beyond_record} questions beyond "
        "Ensembl’s gene record; by that record’s truth it reads {aft:after.tools.default.right}"), left, right, top,
        "the questions of a; truth as in a, by which a gene named where the gene record names none is not right: "
        "the inferred links are judged by sequence in Fig. 6d; analyses after the held-out half was opened "
        "(Supplementary Table 3)")
    height = y - bottom - 0.02
    ax = _canvas(fig, 0.0, bottom, W, height)
    try:
        rates = _rates(src, FOLLOWED, block="history")
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    lead = style.LEAD["small"]
    pitch = 0.088
    label, mk, b0, b1, c_right, c_other = 0.95, 1.0, 1.07, 1.67, 2.01, 2.46
    x = _scale(b0, b1, 0.0, 0.15)
    h1 = height - 0.035
    _t(ax, (b0 + b1) / 2, h1, "not read right", color=style.SECONDARY, ha="center")
    _t(ax, c_right, h1, "right", color=style.SECONDARY, ha="right")
    _t(ax, c_other, h1, "another gene", color=style.SECONDARY, ha="right")
    rows = (("recorded links only", RECORDED, _pct(src, "tools.idtrack_recorded_share"),
             src.words("{tools.idtrack_recorded_another_gene}", bare="")),
            ("with inferred links", DEFAULT, src.words("{aft:after.tools.default.right}"),
             src.words("{aftk:after.tools.default.another_gene}")))
    ys = [h1 - 0.035 - (k + 0.5) * pitch for k in range(len(rows))]
    for (words, route, right_text, other_text), yy in zip(rows, ys):
        _t(ax, label, yy, "one call, " + words, ha="right", bold=True)
        D.mark(ax, mk, yy, "idtrack", True, 3.0)
        _bar(ax, b0, yy, b1 - b0, 0.044, "track", z=1)
        _stack(ax, x, yy, _not_right(rates[route]), 0.044)
        _t(ax, c_right, yy, right_text, ha="right", bold=True)
        _t(ax, c_other, yy, other_text, ha="right", bold=True)
    _axis(ax, b0, b1, ys[-1] - pitch / 2 - 0.005, (0, 0.05, 0.1, 0.15), ("0", "5", "10", "15%"))
    # the answers beyond the gene record, by what each rests on
    beyond = src.after("after.tools.default.beyond_record")
    parts = (("after.tools.default.beyond_record.transcript_record", "record", "Ensembl’s record of transcripts"),
             ("after.tools.default.beyond_record.same_coordinates", "inferred", "the identical place"),
             ("after.tools.default.beyond_record.shared_identifier", "inferred",
              "an identifier another database shares"),
             ("after.tools.default.beyond_record.tie", "tie", "ties"))
    sx0, sx1 = 2.68, W - 0.03
    _t(ax, sx0, h1, src.words("the {aftk:after.tools.default.beyond_record} answers beyond the gene record, by what "
                              "each rests on"), color=style.SECONDARY)
    sy = h1 - 0.11
    scale = (sx1 - sx0) / float(beyond.k)
    at = sx0
    marks = []
    for name, fill, words in parts:
        k = float(src.after(name).k)
        if fill == "tie":
            _tied(ax, at, at + k * scale, sy, 0.06)
        else:
            _bar(ax, at, sy, k * scale, 0.06, fill)
        marks.append((at + k * scale / 2, name, words))
        at += k * scale
    ly = sy - 0.08
    for k, (mx, name, words) in enumerate(marks):
        tx = max(mx, sx0) if k < len(marks) - 1 else sx1
        ha = "center" if 0 < k < len(marks) - 1 else ("left" if k == 0 else "right")
        tx = sx0 if k == 0 else tx
        _t(ax, tx, ly, src.words("{aftk:" + name + "}"), ha=ha, va="top", bold=True)
        _t(ax, tx, ly - lead, _wrap(fig, words, 0.62, "small"), ha=ha, va="top", color=style.SECONDARY)
    _t(ax, sx0, ly - 3.2 * lead, src.words(
        "on {aftk:after.tools.default.beyond_recorded_links} questions the default call names a gene where recorded "
        "links alone give none"), color=style.SECONDARY, va="top")


# ---- the sheet ------------------------------------------------------------------------------------------------------


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    top = HEIGHT - 0.04
    forms(fig, src, left=style.MARGIN, right=2.56, top=top, bottom=top - 1.52)
    weighted(fig, src, left=2.62, right=W, top=top, bottom=top - 1.52)
    split(fig, src, top=top - 1.6, bottom=top - 3.05)
    gt = top - 3.13
    third = (W - style.MARGIN) / 3
    for k, (letter, by, title, note) in enumerate((
            ("d", "distance", "by the distance in releases from the id’s release to the release asked",
             "questions not read right in each group; the grey bars: the groups’ sizes"),
            ("e", "region", "by where the id stood at its release",
             "questions not read right in each group; no interval: the questions of one lineage go together"),
            ("f", "tier", "by the tier of Ensembl’s record that names a successor",
             "the record of translations alone names one for a single question, not drawn"))):
        groups(fig, src, letter, by, title, note, left=style.MARGIN + k * third, right=style.MARGIN + (k + 1) * third,
               top=gt, bottom=gt - 1.45)
    default(fig, src, top=gt - 1.53, bottom=0.02)
    return fig
