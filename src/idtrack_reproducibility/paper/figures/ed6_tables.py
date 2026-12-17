"""Extended Data Figure 6 of the paper: every table of nine kinds. It names the tables that Figure 5c draws as marks
(IDTrack beside an expert's sources tried in turn), each with its interval, and draws in full the three kinds of
table that Figure 5b draws as one row each. The readers of the experiment's tables, the tables' words and the
scorecard's verdict of a table are Figure 5's (`fig5_across`).

- a, IDTrack less the sources tried in turn in each of the seventy tables of nine kinds (the experiment's nine
  tasks), by kind, the tables where
  IDTrack is behind named with their values (`tables`; `paired_sealed.tsv`, and the rows 7.2, 7.3 and 7.6 of the
  table of analyses made after the opening);
- b, the mutation tables, study by study and by what a row carries, three routes (`mutations`; `rates.tsv` and its
  sealed twin, `mutations/breakdown_sealed.tsv`, `tables/mutations/studies.tsv`, and the rows 7.5);
- c, the proteomes, pooled over their deposits, four routes (`proteomes`);
- d, an antibody panel's labels, one square each, three routes (`antibodies`);
- e, the most used expression array against Ensembl's own mapping of its probe sets (`array`).

Every mark is read from the experiment `crossmodal`'s published tables (the held-out half from their sealed twins);
every number printed is a stated key or a row of the table of analyses made after the opening (docs/paper.md).
"""
from __future__ import annotations

import math
import re
from pathlib import Path

from matplotlib.lines import Line2D
from matplotlib.transforms import Affine2D, ScaledTranslation

from idtrack_reproducibility.paper import values as V
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.fig5_across import (
    LEVEL,
    SEALED,
    STUDIES,
    VERDICT_INK,
    VERDICT_WORDS,
    margin_line,
    open_mark,
    paired_tables,
    rates,
    slug,
    table_label,
    table_verdict,
    table_words,
    verdict_mark,
)
from idtrack_reproducibility.paper.figures.panels import Sources

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "antibodies", "array", "draw", "mutations", "proteomes", "tables"]

HEIGHT = 6.69
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 5
"""The number of lettered panels."""
HEADLINE = ("Every table of nine kinds: IDTrack minus the sources tried in turn for each table, mutations by study, "
            "proteomes, an antibody panel and an array against Ensembl's own mapping.")
EDGE = 0.045
"""The least margin (in) of the sheet's ink on every side: a panel's letter and its last column stand this far in."""
LEFT = EDGE

BREAKDOWN = f"{SEALED}/mutations/breakdown_sealed.tsv"


# ---- reading ---------------------------------------------------------------------------------------------------


def _central(src: Sources, key: str) -> float | None:
    """A key's central value as its words print it (`{valc:key}`), as a number: what a title's condition reads."""
    value = src.values.values.get(key)
    if value is None:
        return None
    return float(V.parts(value.format, value.raw)["c"].plain.replace("−", "-").replace(",", ""))


def _after(src: Sources, name: str):
    """A row of the table of analyses made after the opening by name, or None where the table has no such row."""
    return src.after(name) if name in src.after_rows else None


# ---- small drawings of this figure ------------------------------------------------------------------------------


def _t(ax, x, y, text, size="small", **kw):
    """Words at (x, y) of an axis, left and centred by default."""
    kw.setdefault("color", style.INK)
    kw.setdefault("ha", "left")
    kw.setdefault("va", "center")
    return ax.text(x, y, text, fontsize=style.SIZE[size], zorder=kw.pop("zorder", 6), **kw)


def _at(ax, x, y, text, dx, size="small", **kw):
    """Words `dx` points right of the data point (x, y), centred on it."""
    kw.setdefault("color", style.INK)
    kw.setdefault("ha", "left")
    kw.setdefault("va", "center")
    return ax.annotate(text, (x, y), xytext=(dx, 0), textcoords="offset points", fontsize=style.SIZE[size],
                       annotation_clip=False, **kw)


def _points(ax, x: float, y: float):
    """A transform in points whose origin is the data point (x, y) of `ax`."""
    return Affine2D().scale(1 / 72) + ax.figure.dpi_scale_trans + ScaledTranslation(x, y, ax.transData)


def _strokes(ax, x: float, y: float) -> None:
    """Two slanted strokes across the axis at (x, y): where its scale changes."""
    t = _points(ax, x, y)
    for dx in (-1.1, 1.1):
        ax.add_line(Line2D([dx - 1.0, dx + 1.0], [-2.2, 2.2], transform=t, color=style.SECONDARY,
                           linewidth=style.LINE, zorder=6, clip_on=False))


def _units(ax, x: float, y: float, groups, columns: int, pitch: float, size: float) -> None:
    """A unit chart (`draw.units`, no key) whose ties are drawn as the one mark of a tie, the square half filled on
    its diagonal (`draw.tied`): the groups (count, how) laid row by row from the top left corner (x, y)."""
    k = 0
    for count, how in groups:
        for _ in range(count):
            row, col = divmod(k, columns)
            px, py = x + (col + 0.5) * pitch, y - (row + 0.5) * pitch
            if how == "tie":
                D.tied(ax, px - size / 2, py - size / 2, size, size, z=3)
            else:
                D.units(ax, px - pitch / 2, py + pitch / 2, [(1, how, "")], columns=1, pitch=pitch, size=size,
                        key=None)
            k += 1


def _decimal(value: float) -> str:
    """A difference in points to one decimal, as its neighbours in panel a print theirs, with a true minus sign."""
    return f"{value:.1f}".replace("-", "\u2212")


def _lower(name: str) -> str:
    """A study's name in lower case, as the panel writes it, but a single capital letter, which abbreviates a name of
    its own (the B of B-cell), keeps its case."""
    return re.sub(r"[A-Za-z]+", lambda m: m.group() if len(m.group()) == 1 and m.group().isupper()
                  else m.group().lower(), name)


def _plain(ax) -> None:
    """An axis with its bottom spine only, no y ticks."""
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    style.quiet(ax)


# ---- a: every table of nine tasks --------------------------------------------------------------------------------


INNER = (-2.5, 3.0)
"""The stretch of the axis of panel a drawn at full scale, in points; beyond it the axis is compressed."""
FOLD = 8.0
"""How much the axis of panel a is compressed beyond `INNER`."""
OUTER = (-17.5, 41.0)
"""The ends of the axis of panel a, in points."""
COLUMNS = ((("network", "a protein network, by version and organism"), ("arrays", "expression arrays"),
            ("guides", "guide libraries"), ("chromatin", "chromatin gene scores"),
            (("legacy", "pqtl", "antibodies"), "one table each")),
           (("mutations", "mutation tables, by year and source of the study"), ("proteomes", "proteomes, by deposit")))
"""The two columns of panel a: per block the task (or the tasks of one table each) and its head."""


def _fold(x: float) -> float:
    """A difference in points as its place on the axis of panel a: itself within `INNER`, compressed `FOLD`-fold
    beyond it."""
    lo, hi = INNER
    if x < lo:
        return lo + (x - lo) / FOLD
    if x > hi:
        return hi + (x - hi) / FOLD
    return x


def _column(fig, src: Sources, blocks, rows, words, behind, box, pitch, head_left, margin) -> None:
    """One column of panel a in `box` (left, bottom, width, height of its axis, inches): per block its head (from
    `head_left` inches) and one row per table, the tables in the order of their difference; the margin fixed
    beforehand drawn as the scorecard's rule reads it, one-sided, a dashed line `margin` points behind
    (`margin_line`), beside the line at zero, with dotted lines at one point either side; each table's mark (an
    upright tick, `verdict_mark`), interval and name in the ink of its verdict as Figure 5c marks it (`VERDICT_INK`:
    ahead, or behind or inconclusive, in black; within the margin grey); a table whose interval lies below zero
    (`behind`: the names of the rows of the table of analyses made after the opening) with its value at the right; a
    table with no verdict (under thirty judged units) says so (`VERDICT_WORDS`)."""
    left, bottom, width, height = box
    ax = place(fig, left, bottom, width, height)
    lo, hi = _fold(OUTER[0]), _fold(OUTER[1])
    top = height / pitch
    ax.set_xlim(lo, hi)
    ax.set_ylim(0, top)
    _plain(ax)
    ticks = (-15, -2, -1, 0, 1, 2, 10, 20, 40)
    ax.set_xticks([_fold(t) for t in ticks])
    ax.set_xticklabels([str(t).replace("-", "−") for t in ticks])
    for x in INNER:
        _strokes(ax, x, 0.0)
    y = top
    for tasks, head in blocks:
        tasks = tasks if isinstance(tasks, tuple) else (tasks,)
        y -= HEAD
        _at(ax, lo, y + 0.62, head, -(left - head_left) * 72, "note", color=style.SECONDARY)
        mine = sorted((r for r in rows if r["task"] in tasks), key=lambda r: -float(r["right_diff"]))
        siblings = [r["table"] for r in rows if r["task"] in tasks]
        margin_line(ax, -margin, y - len(mine), y)
        ax.plot([0, 0], [y - len(mine), y], color=style.SECONDARY, linewidth=0.35, zorder=1)
        for one in (-1, 1):
            ax.plot([one, one], [y - len(mine), y], color=style.SECONDARY, linewidth=0.4, zorder=1,
                    dashes=(0.8, 1.4))
        for r in mine:
            y -= 1.0
            yc = y + 0.5
            name = f"after.crossmodal.behind.{r['task']}.{slug(r['table'])}"
            colour = VERDICT_INK[table_verdict(r)]
            ink = colour == style.INK
            est = 100 * float(r["right_diff"])
            low, high = 100 * float(r["right_diff_low_unit"]), 100 * float(r["right_diff_high_unit"])
            ax.plot([lo, hi], [yc, yc], color=style.HAIRLINE, linewidth=0.3, zorder=0.5)
            ax.plot([_fold(low), _fold(high)], [yc, yc], color=colour, linewidth=0.6, zorder=3,
                    solid_capstyle="butt")
            verdict_mark(ax, _fold(est), yc, table_verdict(r), z=4)
            _at(ax, lo, yc, table_label(words, r["task"], r["table"], siblings), -4, "small", ha="right",
                color=style.INK if ink else style.SECONDARY)
            if name in behind:
                _at(ax, hi, yc, _decimal(float(src.after(name).value)), 3, "small",
                    color=style.INK if ink else style.SECONDARY)
            elif table_verdict(r) == "few":  # under thirty judged units: drawn, with no verdict, said in its lane
                _at(ax, margin, yc, VERDICT_WORDS["few"], 3, "small", color=style.SECONDARY,
                    bbox=dict(facecolor=style.PAPER, edgecolor="none", pad=0.6))


HEAD = 1.15
"""The height of a block's head in panel a, in rows."""


def tables(fig, src: Sources, top: float, bottom: float) -> None:
    """IDTrack less the sources tried in turn, in points of held-out rows read right, in each table of the nine
    tasks with its interval over the table's units (the experiment's own), the tables of a task in the order of their
    difference. The margin fixed beforehand is a dashed line at its lower edge, as the scorecard's rule reads it,
    one point either side dotted; each table is an upright tick in the ink of its verdict, as Figure 5c marks it
    (`verdict_mark`, `VERDICT_INK`), and the tables whose interval lies wholly below zero (the
    rows 7.3 of the table of analyses made after the opening, by their names) carry their values; the axis is drawn at
    full scale from −2.5 to 3 points and compressed eightfold beyond, so that every table stands at its value. The title
    counts, of the tables with a verdict by the scorecard's rule, those within the margin or ahead (row 7.6, as Figure
    5c states it)."""
    one = "after.crossmodal.tables_within_1"
    below = "after.crossmodal.tables_below_zero"
    margin = src.raw("scorecard.margin_points") or 2
    rows = paired_tables(src)
    # the title's count is Figure 5c's, and stands only where it is the count of the tables drawn
    verdicts = [table_verdict(r) for r in rows]
    level = src.after(LEVEL) if LEVEL in src.after_rows else None
    if level is not None and (level.k, level.n) == (sum(v in ("ahead", "within") for v in verdicts),
                                                    sum(v != "few" for v in verdicts)):
        title = src.words(f"across nine kinds of table, IDTrack is within the margin or ahead on {{aftk:{LEVEL}}} "
                          f"of the {{aftn:{LEVEL}}} with a verdict")
    else:
        title = "across nine kinds of table, IDTrack against the sources tried in turn, table by table"
    y = D.heading(fig, "a", title, LEFT, top)
    y = D.note(fig, src.words(f"dashed: the margin, {{scorecard.margin_points}} points behind; dotted: one point, "
                              f"within it {{aftk:{one}}} tables; black: ahead, or behind or inconclusive; grey: "
                              f"within;\nvalues: the {{aftk:{below}}} whose interval lies below zero; axis: points, "
                              f"IDTrack minus the careful route, compressed {FOLD:g} times beyond its breaks"),
               LEFT + 0.16, y - 0.012, "note")
    behind = {n for n in src.after_rows if n.startswith("after.crossmodal.behind.")}
    words = table_words(src)
    plot_top, plot_bottom = y - 0.05, bottom + 0.18
    counts = []
    for blocks in COLUMNS:
        tasks = {t for tt, _ in blocks for t in (tt if isinstance(tt, tuple) else (tt,))}
        counts.append(sum(1 for r in rows if r["task"] in tasks) + HEAD * len(blocks))
    pitch = (plot_top - plot_bottom) / max(counts)
    half = style.WIDTH / 2
    for k, blocks in enumerate(COLUMNS):
        x0 = (0.0 if k == 0 else half) + 0.86
        _column(fig, src, blocks, rows, words, behind, (x0, plot_bottom, half - 0.86 - 0.31, plot_top - plot_bottom),
                pitch, (LEFT if k == 0 else half) + 0.03, margin)


# ---- b: the mutation tables ---------------------------------------------------------------------------------------


MUTATION_ROUTES = (("usual", "symbol_exact", False, "a join by name"),
                   ("careful", "coalesced", True, "sources tried in turn"), ("idtrack", "idtrack", False, "IDTrack"))
"""The three routes of the mutation tables: kind of mark, route of the tables, filled, words. The usual route's
diamond is open and the careful route's square filled, as everywhere; IDTrack's circle is open, as it was given no
release (`docs/experiments/crossmodal.md`, "IDTrack is called as a user calls it")."""


def _key(ax, x: float, y: float, items, gap: float = 0.1) -> float:
    """A key in one line on a blank axis in inches: per item a route's mark (kind, filled, colour) and its words;
    returns the right end."""
    renderer = ax.figure.canvas.get_renderer()
    for kind, filled, colour, words in items:
        D.mark(ax, x + 0.03, y, kind, filled, 3.0, color=colour)
        text = _t(ax, x + 0.075, y, words, fontweight="bold" if kind == "idtrack" and colour is None else "normal")
        x += 0.075 + text.get_window_extent(renderer).width / ax.figure.dpi + gap
    return x


def mutations(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The mutation tables study by study: held-out rows read right by the usual route (the row's symbol), the sources
    tried in turn and IDTrack, on an axis from 60 % (every share lies above it), and beside it, on a scale of its own,
    the rows each puts on another gene; under a rule the same rows by what a row carries (a symbol only or an NCBI gene
    id), the two routes the table of analyses made after the opening compares, with their values, under each group's
    rows and studies the rows the standard decides (the shares' denominator); IDTrack's open circle on the paper's
    colour, so that it reads as open over the square. The title's words stand only where IDTrack is ahead on the rows
    with a symbol only and behind on those with an NCBI gene id, as the printed values read; IDTrack's value is in bold
    only where it is the higher."""
    names = {kind: {r: f"after.crossmodal.mutations_right.{kind}.{r}" for r in ("coalesced", "idtrack")}
             for kind in ("symbol_only", "ncbi_id")}
    printed = {k: {r: float(src.words(f"{{aft:{n}}}").rstrip("%")) if _after(src, n) else None
                   for r, n in v.items()} for k, v in names.items()}
    s, n = printed["symbol_only"], printed["ncbi_id"]
    if None not in (*s.values(), *n.values()) and s["idtrack"] > s["coalesced"] and n["idtrack"] < n["coalesced"]:
        title = "mutation tables: IDTrack matches more of the\nrows that carry a name only to their gene"
    else:
        title = "mutation tables, study by study and by\nwhat a row carries"
    y = D.heading(fig, "b", title, left, top)
    studies = {r["study"]: r for r in src.table(STUDIES)}
    order = sorted(studies, key=lambda s_: int(studies[s_]["year"]), reverse=True)
    by_study = {s_: rates(src, "mutations", tuple(r for _, r, _, _ in MUTATION_ROUTES), s_) for s_ in order}
    kinds = {v: {x["route"]: x for x in src.table(BREAKDOWN, by="carries", value=v, half="sealed")}
             for v in ("symbol", "id")}
    x_axis, axis_w, gap, harm_w = left + 1.59, 0.62, 0.21, 0.27
    label_x = left + 0.16
    # the key, in one line under the note
    kax = blank(fig, left, y - 0.15, right - left, 0.12, xlim=(0, right - left), ylim=(0, 0.12))
    end = _key(kax, 0.16, 0.06, [(k, f, None, w) for k, _, f, w in MUTATION_ROUTES])
    _key(kax, end + 0.05, 0.06, [(k, f, style.HARM, "") for k, _, f, _ in MUTATION_ROUTES[:-1]]
         + [("idtrack", False, style.HARM, "on another gene")], gap=0.0)
    block = 3.1  # three lines in the column of names: the rows, their count, each route's share
    n_rows = len(order) + 0.8 + 2 * block  # the last line of the names' column stands over the axis
    plot_top, plot_bottom = y - 0.19, bottom + 0.5
    ax = place(fig, x_axis, plot_bottom, axis_w, plot_top - plot_bottom)
    hx = place(fig, x_axis + axis_w + gap, plot_bottom, harm_w, plot_top - plot_bottom)
    lo, hi = 0.6, 1.0
    for a, lim, ticks, labels, words in ((ax, (lo, hi), (0.6, 0.7, 0.8, 0.9, 1.0), ("60%", "", "80%", "", "100%"),
                                          "rows right"),
                                         (hx, (0.0, 0.1), (0.0, 0.05, 0.1), ("0%", "", "10%"), "another gene")):
        a.set_xlim(*lim)
        a.set_ylim(0, n_rows)
        _plain(a)
        a.set_xticks(ticks)
        a.set_xticklabels(labels)
        # the orange scale's words end at its axis's end, clear of panel d's marks
        a.set_xlabel(words, labelpad=1.5, loc="right" if a is hx else "center")
    _strokes(ax, lo, 0.0)
    to_label = -(x_axis - label_x) * 72

    def track(yc: float) -> None:
        for a in (ax, hx):
            a.plot([*a.get_xlim()], [yc, yc], color=style.HAIRLINE, linewidth=0.3, zorder=0.5)

    y = n_rows
    for s_ in order:
        y -= 1.0
        yc = y + 0.5
        st = studies[s_]
        _at(ax, lo, yc, st["year"], to_label, "small", color=style.SECONDARY)
        _at(ax, lo, yc, _lower(st["name"].split("(")[0].strip()), to_label + 17, "small")
        got = by_study[s_]
        shares = {kind: float(got[route]["right_share"]) for kind, route, _, _ in MUTATION_ROUTES if route in got}
        track(yc)
        if shares:
            ax.plot([min(shares.values()), max(shares.values())], [yc, yc], color=style.SECONDARY,
                    linewidth=style.LINE, zorder=2)
        for kind, route, filled, _ in MUTATION_ROUTES:
            if route not in got:
                continue
            z = 5 if kind == "idtrack" else 4
            open_mark(ax, shares[kind], yc, kind, filled, 3.4 if kind == "usual" else 3.1, z=z,
                      ground=kind == "idtrack")
            open_mark(hx, float(got[route]["another_share"]), yc, kind, filled, 2.6, color=style.HARM, z=z,
                      ground=kind == "idtrack")
    # under the rule: the rows by what they carry, the two routes the after table compares
    y -= 0.4
    ax.plot([lo, hi], [y, y], color=style.SECONDARY, linewidth=0.4, zorder=2)
    y -= 0.4
    for kind, value, words in (("symbol_only", "symbol", "a name only"), ("ncbi_id", "id", "an NCBI gene ID")):
        y -= block
        yc = y + block - 0.6
        _at(ax, lo, yc, f"rows with {words}", to_label, "small")
        decided = names[kind]["idtrack"]  # the rows that the standard decides, as IDTrack's share counts them
        _at(ax, lo, yc - 1.05, src.words(f"{{aftk:after.crossmodal.mutations_rows.{kind}}} rows of "
                                         f"{{aftk:after.crossmodal.mutations_studies.{kind}}} studies, "
                                         f"{{aftn:{decided}}} decided"),
            to_label, "small", color=style.SECONDARY)
        track(yc)
        row = kinds.get(value, {})
        marks = [(row[r], kind_, r) for kind_, r, _, _ in MUTATION_ROUTES[1:] if r in row]
        if not marks:
            continue
        xs = {r: float(x["right_share"]) for x, _, r in marks}
        ax.plot([min(xs.values()), max(xs.values())], [yc, yc], color=style.SECONDARY, linewidth=style.LINE, zorder=2)
        at = to_label  # the values, each after its route's mark, in the column of the rows' names: clear of the axis
        for x, kind_, r in sorted(marks, key=lambda m: xs[m[2]]):
            filled = dict((k, f) for k, _, f, _ in MUTATION_ROUTES)[kind_]
            mine = kind_ == "idtrack"
            ax.plot([float(x["right_low"]), float(x["right_high"])], [yc, yc], color=style.ROUTE_GREY[kind_],
                    linewidth=0.9, zorder=3, solid_capstyle="butt")
            open_mark(ax, xs[r], yc, kind_, filled, 3.1, z=5 if mine else 4, ground=mine)
            open_mark(hx, float(x["another"]) / float(x["units"]), yc, kind_, filled, 2.6, color=style.HARM,
                      z=5 if mine else 4, ground=mine)
            D.mark(ax, lo, yc - 2.1, kind_, filled, 2.6, z=5,
                   transform=ax.transData + ScaledTranslation((at + 3.0) / 72, 0, fig.dpi_scale_trans))
            value = _at(ax, lo, yc - 2.1, src.words(f"{{aft:{names[kind][r]}}}"), at + 8.0, "small",
                        fontweight="bold" if mine and xs[r] >= max(xs.values()) else "normal")
            at += 8.0 + D.text_width(value) * 72 + 8.0
    over = "after.crossmodal.mutations_paired_over_studies"
    key = "crossmodal.paired.mutations.coalesced.right"
    D.note(fig, src.words(f"IDTrack minus the sources tried in turn: {{valc:{key}}} points ({{vallow:{key}}} to "
                          f"{{valhigh:{key}}}) over rows,\n95% CI {{aftlow:{over}}} to {{afthigh:{over}}} "
                          f"over the {{aftn:{over}}} studies"), label_x, bottom + 0.2, "small", color=style.INK)


# ---- c: the proteomes ---------------------------------------------------------------------------------------------


PROTEOME_ROUTES = (("first gene name", "usual", "name_exact", False),
                   ("current UniProt", "other", "uniprot_today", True),
                   ("sources tried in turn", "careful", "coalesced", True),
                   ("IDTrack", "idtrack", "idtrack", False))
"""The routes of panel c: words, kind of mark, route of the tables, filled."""


def proteomes(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The proteomes' held-out protein groups, pooled over the deposits: per route the share not read right, from
    zero, and in orange beneath the share on another gene; at the right IDTrack less each route, in points, on rows
    right and on another gene (the stated paired keys). The axis ends at its last labelled tick, the first ten
    percent at or beyond every route's interval, so that no track runs past its scale. The title's number stands
    only where it is above zero."""
    key = "crossmodal.paired.proteomes.name_exact.right"
    gain = _central(src, key)
    if gain is not None and gain > 0:
        title = src.words(f"proteomes: IDTrack matches {{valc:{key}}} points more\ngroups to their gene than their "
                          "first name")
    else:
        title = "proteomes: IDTrack against the\nprotein groups’ own names"
    y = D.heading(fig, "c", title, left, top)
    got = rates(src, "proteomes", tuple(r for _, _, r, _ in PROTEOME_ROUTES))
    items = []
    for words, kind, route, filled in PROTEOME_ROUTES:
        r = got.get(route)
        mine = route == "idtrack"
        keys = (f"crossmodal.paired.proteomes.{route}.right", f"crossmodal.paired.proteomes.{route}.another")
        items.append(D.Row(words, kind, 1 - float(r["right_share"]) if r else None,
                           float(r["another_share"]) if r else None,
                           low=1 - float(r["right_high"]) if r else None, high=1 - float(r["right_low"]) if r else None,
                           dated=filled, bold=mine,
                           text=" " if mine else src.words(f"{{valc:{keys[0]}}}"),
                           harm_text=" " if mine else src.words(f"{{valc:{keys[1]}}}")))
    plot_top = y - 0.31
    ax = place(fig, left + 1.08, bottom + 0.3, right - left - 1.08 - 0.66, plot_top - bottom - 0.3)
    reach = max((1 - float(r["right_low"]) for r in got.values()), default=0.2)
    end = max(1, math.ceil(round(10 * reach, 9))) / 10
    D.rows(ax, items, limits=(0, end), ticks=[k / 10 for k in range(round(10 * end) + 1)], label_width=76,
           columns={"value": (24, "right"), "harm": (46, "another\ngene")})
    ax.set_xlabel("not right; orange: on another gene", labelpad=1.5)
    ax.annotate("IDTrack minus it, points", (end, ax.get_ylim()[1]), xytext=(46, 15), textcoords="offset points",
                ha="right", va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)


# ---- d: an antibody panel -----------------------------------------------------------------------------------------


ANTIBODY_ROUTES = (("a join by name", "usual", "name_exact", False),
                   ("sources tried in turn", "careful", "coalesced", True),
                   ("IDTrack", "idtrack", "idtrack", False))
"""The routes of panel d: words, kind of mark, route of the tables, filled."""
CLASSES = (("right", "ink", "right"), ("tie", "tie", "a tie"), ("another", "another", "another gene"),
           ("none", "light", "no gene"))
"""The classes of an answer, drawn as units: the column of the rates, how the unit is drawn, words."""


def antibodies(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """An antibody panel's held-out labels as things, one square per label and route: right in ink, a tie as the
    square half filled on its diagonal, another gene in orange, no gene light; at the right IDTrack less the route, in
    points (the stated paired keys). The title's number stands only where it is above zero."""
    key = "crossmodal.paired.antibodies.name_exact.right"
    gain = _central(src, key)
    if gain is not None and gain > 0:
        title = src.words(f"antibodies: IDTrack matches {{valc:{key}}} points more\nlabels to their gene than a "
                          "join by name")
    else:
        title = "an antibody panel’s labels,\nby route"
    y = D.heading(fig, "d", title, left, top)
    got = rates(src, "antibodies", tuple(r for _, _, r, _ in ANTIBODY_ROUTES))
    h = y - bottom
    ax = blank(fig, left, bottom, right - left, h, xlim=(0, right - left), ylim=(0, h))
    columns, pitch, size = 33, 0.037, 0.029
    x0 = 0.84
    xv = right - left - 0.05
    yy = h - 0.2
    _t(ax, xv, yy + 0.015, "IDTrack\nminus it", ha="right", va="bottom", color=style.SECONDARY, linespacing=1.0)
    for words, kind, route, filled in ANTIBODY_ROUTES:
        r = got.get(route)
        mid = yy - 1.5 * pitch
        D.mark(ax, 0.07, mid, kind, filled, 3.2)
        _t(ax, 0.14, mid, words, fontweight="bold" if kind == "idtrack" else "normal")
        if r is not None:
            _units(ax, x0, yy, [(int(r[c]), how) for c, how, _ in CLASSES if int(r[c])], columns, pitch, size)
        if kind != "idtrack":
            _t(ax, xv, mid, src.words(f"{{valc:crossmodal.paired.antibodies.{route}.right}}"), "tick", ha="right")
        yy -= 3 * pitch + 0.045
    kx, ky = 0.16, yy - 0.015
    renderer = fig.canvas.get_renderer()
    for _, how, words in CLASSES:
        _units(ax, kx, ky + size / 2, [(1, how)], 1, size, size)
        label = _t(ax, kx + size + 0.03, ky, words)
        kx += size + 0.03 + label.get_window_extent(renderer).width / fig.dpi + 0.1


# ---- e: an array against a source's own mapping ---------------------------------------------------------------------


def array(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """On the most used expression array, IDTrack less Ensembl's own mapping of its probe sets, in points: right
    (IDTrack's open circle, the call given no release) and on another gene (the circle in orange), each with its
    interval and its value, as panel a draws a difference. The title states both: the gain in probe sets right and
    the cost in probe sets on another gene."""
    key_right = "crossmodal.paired.arrays.ensembl_probeset.right"
    key_another = "crossmodal.paired.arrays.ensembl_probeset.another"
    gain = _central(src, key_right)
    if gain is not None and gain > 0:
        title = src.words(f"an array: against Ensembl’s own mapping,\n{{valc:{key_right}}} points more right, "
                          f"{{valc:{key_another}}} on another gene")
    else:
        title = "an array: IDTrack against Ensembl’s\nown mapping of its probe sets"
    y = D.heading(fig, "e", title, left, top)
    pair_h = min(0.26, y - 0.04 - bottom - 0.27)
    ax = place(fig, left + 0.84, y - 0.04 - pair_h, right - left - 0.84 - 0.34, pair_h)
    ax.set_xlim(0, 3)
    ax.set_ylim(0, 2)
    _plain(ax)
    ax.set_xticks([0, 1, 2, 3])
    ax.set_xticklabels(["0", "1", "2", "3"])
    ax.set_xlabel("points, IDTrack minus Ensembl’s mapping", labelpad=1.0)
    ax.plot([0, 0], [0, 2], color=style.SECONDARY, linewidth=style.LINE, zorder=1)
    for k, (words, key, colour) in enumerate((("right", key_right, style.INK),
                                              ("on another gene", key_another, style.HARM))):
        yc = 1.5 - k
        value = src.values.values.get(key)
        _at(ax, 0, yc, words, -4, "small", ha="right")
        if value is None or value.raw[0] is None:
            continue
        est, low, high = (100 * float(v) for v in V.no_spread(value.raw)[:3])
        ax.plot([0, 3], [yc] * 2, color=style.HAIRLINE, linewidth=0.3, zorder=0.5)
        ax.plot([low, high], [yc] * 2, color=colour, linewidth=0.9, zorder=3, solid_capstyle="butt")
        for end in (low, high):
            ax.plot([end, end], [yc - 0.2, yc + 0.2], color=colour, linewidth=0.7, zorder=3)
        D.mark(ax, est, yc, "idtrack", False, 3.1, color=colour)
        _at(ax, 3, yc, src.words(f"{{valc:{key}}}"), 3, "small")


# ---- the sheet -------------------------------------------------------------------------------------------------


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    tables(fig, src, top=HEIGHT - 0.045, bottom=3.15)
    split = 2.78
    mutations(fig, src, top=3.07, bottom=0.04, left=LEFT, right=split - 0.05)
    proteomes(fig, src, top=3.07, bottom=1.84, left=split, right=style.WIDTH - EDGE + 0.01)
    antibodies(fig, src, top=1.8, bottom=0.85, left=split, right=style.WIDTH - EDGE + 0.01)
    array(fig, src, top=0.81, bottom=0.04, left=split, right=style.WIDTH - EDGE + 0.01)
    return fig
