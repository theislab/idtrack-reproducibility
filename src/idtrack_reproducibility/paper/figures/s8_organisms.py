"""Supplementary Figure 8 of the paper: joins of two releases' gene lists in five organisms.

The figure takes the join of Figure 3b to every organism of the record experiment (docs/experiments/joins.md), on
the pairs of releases IDTrack was asked and on the held-out half for every route (the paper's rule: a route set
beside one call is read on the same held-out units, docs/fold.md, "Which half each stated number reads"):

- a, within one assembly: the genes each key does not keep, by the years between the two releases (`within`);
- b, the same across a change of assembly (`across`);
- c, the genes each key puts in a wrong row by the record, within one assembly and across a change of it (`wrong`);
- d, across a change of assembly, the genes IDTrack keeps beyond a join by gene id, by what carries them
  (`beyond`).

Panels a and b read IDTrack's margins pair by pair (`facts_<label>_joins_margin_sealed.tsv`: one call and every
other route on the same genes of each pair) with the release dates of the record's table of events; panels c and d
read the paper's table of joins on the pairs IDTrack was asked (`basis` paired).
"""
from __future__ import annotations

from collections import defaultdict
from datetime import date
from pathlib import Path
from statistics import median

from matplotlib.patches import Rectangle

from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "across", "beyond", "draw", "within", "wrong"]

HEIGHT = 5.58
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 4
"""The number of lettered panels (a to d)."""
HEADLINE = ("Joins of two releases in five organisms: a join by gene id keeps genes within one assembly and loses "
            "them across a change of it; a join by name loses more and puts genes in wrong rows.")

ORGANISMS = (("homo_sapiens", "human"), ("mus_musculus", "mouse"), ("sus_scrofa", "pig"),
             ("macaca_mulatta", "rhesus macaque"), ("macaca_fascicularis", "cynomolgus macaque"))
MARGIN = "results/experiments/sealed/record/{organism}/facts_{{label}}_joins_margin_sealed.tsv"
EVENTS = "results/experiments/record/{organism}/events_per_release.tsv"
TABLE = "results/experiments/record/{organism}/facts_{{label}}_joins_table.tsv"
TABLE_HELD = "results/experiments/sealed/record/{organism}/facts_{{label}}_joins_table_sealed.tsv"
HALF = "sealed"
"""Every route on the held-out half."""
GENES = "protein_coding"
"""The genes of the lists: protein-coding genes, as Figure 3b."""

# The keys, as the record's tables name them: (route, words, kind of mark, dated, bold). The marks are Figure 3b's:
# the join by symbol the usual route's open diamond, the join by gene id the open triangle of a join by gene id,
# IDTrack a filled circle (it reads each list from its older release); the symbol after an updater, a usual route
# too, the open diamond with a dot (`UPDATED_MARK`).
SYMBOL = ("symbol", "by name", "usual", False, False)
UPDATED = ("upd_limma", "updated by limma", "updated", False, False)
GENE_ID = ("id", "by gene id", "other", False, False)
CALL = ("idtrack", "IDTrack", "idtrack", True, True)
UPDATED_MARK = "updated"
"""The mark of the symbol after an updater: the usual route's open diamond with a dot at its centre, so that it is
told from the plain join by symbol by its form as well as by its place."""

STEP = 3
"""Panels a and b pool the pairs of releases in bins of this many years apart."""
FEWEST = 5
"""A bin of panels a and b is drawn where it holds at least this many pairs of releases."""
YEARS = {False: 12, True: 18}
"""The x axis of panels a (within one assembly, where no bin lies past twelve years) and b, in years apart."""
TOP = {False: 0.45, True: 0.6}
"""The y axis of panels a and b: genes not kept, from zero; panel a's plots are as much shorter as its axis, so that
a share takes the same height in both."""


def _table(src: Sources, path: str, organism: str, **where) -> list[dict[str, str]]:
    return src.table(path.format(organism=organism), **where)


def _one(src: Sources, path: str, organism: str, **where) -> dict[str, str]:
    """The one row of an organism's stored table that holds `where`."""
    found = _table(src, path, organism, **where)
    if len(found) != 1:
        raise ValueError(f"{path} ({organism}): {len(found)} rows hold {where}")
    return found[0]


def _width(fig, text) -> float:
    """The width of a drawn text in inches."""
    return text.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi


def _key(fig, ax, x: float, y: float, entries, right: float, pitch: float = 0.105) -> float:
    """A key on a blank axis in inches, from (x, y), wrapped before `right`: each entry a route's mark (or a short
    line of a colour, for an entry whose kind is a colour) and its words, bold for IDTrack."""
    at = x
    for _, words, kind, dated, bold in entries:
        probe = ax.text(0, -10, words, fontsize=style.SIZE["small"], fontweight="bold" if bold else "normal")
        wide = _width(fig, probe)
        probe.remove()
        if at > x and at + 0.08 + wide > right:
            at, y = x, y - pitch
        if kind == UPDATED_MARK:
            _updated(ax, at + 0.03, y, 3.0)
        elif kind in style.MARKS:
            D.mark(ax, at + 0.03, y, kind, dated, 3.0)
        else:
            _part(ax, at, y - 0.024, 0.06, 0.048, kind)
        ax.text(at + 0.085, y, words, fontsize=style.SIZE["small"], ha="left", va="center", color=style.INK,
                fontweight="bold" if bold else "normal")
        at += 0.085 + wide + 0.12
    return y


def _updated(ax, x: float, y: float, size: float) -> None:
    """The mark of the symbol after an updater (`UPDATED_MARK`) at (x, y)."""
    D.mark(ax, x, y, "usual", False, size)
    ax.plot([x], [y], marker="o", markersize=size * 0.3, linestyle="none", color=style.ROUTE_GREY["usual"],
            markeredgewidth=0.0, zorder=7, clip_on=False)


def _part(ax, x: float, y: float, width: float, height: float, rests: str, z: float = 2) -> None:
    """A part of a bar of genes kept, filled by what carries them: Ensembl's gene history solid blue, the successor by
    transcripts (the record's second tier) in the record's tint with a blue edge, an identical place with no record
    hatched green on its tint (an inferred link)."""
    if rests == "record":
        ax.add_patch(Rectangle((x, y), width, height, facecolor=style.HISTORY, edgecolor=style.PAPER, linewidth=0.3,
                               zorder=z))
    elif rests == "transcripts":
        part = Rectangle((x, y), width, height, facecolor=style.ground("record"), edgecolor=style.HISTORY,
                         linewidth=0.5, zorder=z)
        part.set_gid("ground:record:the successor by transcripts")
        ax.add_patch(part)
    else:
        ax.add_patch(Rectangle((x, y), width, height, facecolor=style.ground("inferred"), edgecolor=style.EXTERNAL,
                               linewidth=0.5, hatch="//////", zorder=z))


def _percent_axis(axis, ticks, labels: bool = True) -> None:
    """An axis of shares with its ticks as percentages (or no tick labels)."""
    axis.set_ticks(list(ticks))
    axis.set_ticklabels([D.percent(t) for t in ticks] if labels else [])


def _dates(src: Sources, organism: str) -> dict[int, date]:
    """Each release's date and assembly from the record's table of events (a release without a date is left out)."""
    found = {}
    for row in _table(src, EVENTS, organism):
        if row["date"]:
            found[int(row["release"])] = (date.fromisoformat(row["date"]), row["assembly"])
    return found


def _by_years(src: Sources, organism: str) -> dict[bool, dict[str, list[tuple[float, float]]]]:
    """For pairs within one assembly (False) and across a change of it (True): each key's genes not kept, as the
    median over the pairs of each bin of years apart, at the bin's middle, for the bins with enough pairs."""
    known = _dates(src, organism)
    pairs = defaultdict(dict)
    for row in _table(src, MARGIN, organism, fold=HALF, gene_set=GENES):
        r1, r2 = int(row["r1"]), int(row["r2"])
        if r1 not in known or r2 not in known:
            continue
        asked = int(row["asked"])
        pair = pairs[(r1, r2)]
        pair[row["versus"]] = 1.0 - int(row["kept_other"]) / asked
        pair[CALL[0]] = 1.0 - int(row["kept_idtrack"]) / asked
    bins = defaultdict(lambda: defaultdict(list))
    for (r1, r2), lost in pairs.items():
        (d1, a1), (d2, a2) = known[r1], known[r2]
        years = (d2 - d1).days / 365.25
        b = int(years // STEP)
        for route, value in lost.items():
            bins[(a1 != a2, b)][route].append(value)
    out = {False: defaultdict(list), True: defaultdict(list)}
    for (changed, b), routes in sorted(bins.items(), key=lambda kv: kv[0][1]):
        if len(routes[CALL[0]]) < FEWEST:
            continue
        for route, values in routes.items():
            out[changed][route].append((b * STEP + STEP / 2, median(values)))
    return out


def _small(fig, src: Sources, top: float, bottom: float, left: float, right: float, changed: bool, read) -> None:
    """A row of five small axes, one per organism: each key's genes not kept by years apart."""
    gap = 0.1
    y_room = 0.36
    width = (right - left - y_room - 4 * gap) / 5
    for k, (organism, words) in enumerate(ORGANISMS):
        ax = place(fig, left + y_room + k * (width + gap), bottom + 0.3, width, top - bottom - 0.3)
        style.quiet(ax)
        ax.set_xlim(0, YEARS[changed])
        ax.set_ylim(0, TOP[changed])
        ax.set_xticks([t for t in (0, 5, 10, 15) if t <= YEARS[changed]])
        _percent_axis(ax.yaxis, [t for t in (0, 0.2, 0.4, 0.6) if t <= TOP[changed]], labels=k == 0)
        if k == 0:
            ax.set_ylabel("genes not kept", fontsize=style.SIZE["small"], color=style.SECONDARY, labelpad=1.5)
        else:
            ax.tick_params(axis="y", labelleft=False)
        if k == 2:
            ax.set_xlabel("years apart", fontsize=style.SIZE["small"], color=style.SECONDARY, labelpad=1.5)
        if changed:
            D.tinted(ax, 0, 0, YEARS[changed], TOP[changed], "assembly", "across a change of assembly", z=0)
        ax.text(0.0, TOP[changed] * 1.03, words, fontsize=style.SIZE["note"], color=style.SECONDARY, ha="left",
                va="bottom", clip_on=False)
        if read is None:
            D.awaiting(ax, "the joins’ margins")
            continue
        series = read[organism][changed]
        for route, _, kind, dated, _ in (SYMBOL, GENE_ID, CALL):
            points = series.get(route, [])
            if points:
                D.series(ax, [p[0] for p in points], [p[1] for p in points], kind, dated, size=2.8)


def _read_years(src: Sources):
    try:
        return {organism: _by_years(src, organism) for organism, _ in ORGANISMS}
    except sources.Awaited:
        return None


# ---- a: within one assembly -------------------------------------------------------------------------------------

def within(fig, src: Sources, top: float, bottom: float, left: float, right: float, read=None) -> None:
    holds = read is not None and all(
        dict(read[o][False][GENE_ID[0]])[x] < dict(read[o][False][SYMBOL[0]])[x]
        for o, _ in ORGANISMS for x, _ in read[o][False][GENE_ID[0]])
    title = ("within one assembly, a join by gene id loses fewer genes than a join by name\nat every distance, "
             "in all five organisms" if holds else "within one assembly: genes not kept, by years apart")
    y = D.heading(fig, "a", title, left, top)
    key_ax = blank(fig, left, y - 0.13, right - left, 0.13, xlim=(0, right - left), ylim=(0, 0.13))
    _key(fig, key_ax, 0.36, 0.065, (SYMBOL, GENE_ID, CALL), right - left)
    _small(fig, src, y - 0.27, bottom, left, right, False, read)


# ---- b: across a change of assembly -----------------------------------------------------------------------------

def across(fig, src: Sources, top: float, bottom: float, left: float, right: float, read=None) -> None:
    holds = read is not None and all(
        dict(read[o][True][CALL[0]])[x] < dict(read[o][True][GENE_ID[0]])[x]
        for o, _ in ORGANISMS for x, _ in read[o][True][CALL[0]])
    title = ("across a change of assembly, a join by gene id loses genes in every organism;\nIDTrack keeps more of "
             "them at every distance" if holds else "across a change of assembly: genes not kept, by years apart")
    y = D.heading(fig, "b", title, left, top, None)
    _small(fig, src, y - 0.15, bottom, left, right, True, read)


# ---- c: genes in a wrong row, by key ----------------------------------------------------------------------------

def _joins(src: Sources, organism: str, changed: bool) -> dict[str, dict[str, str]]:
    """The paper's table of joins of an organism on the pairs IDTrack was asked, held-out half, by route."""
    where = dict(basis="paired", list="all", assembly_change="1" if changed else "0", gene_set=GENES, fold=HALF)
    rows = {r["route"]: r for r in _table(src, TABLE, organism, **where)}
    rows.update({r["route"]: r for r in _table(src, TABLE_HELD, organism, **where)})
    return rows


def wrong(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    keys = (SYMBOL, UPDATED, GENE_ID, CALL)
    try:
        table = {(o, c): _joins(src, o, c) for o, _ in ORGANISMS for c in (False, True)}
    except sources.Awaited:
        table = None

    def share(o, c, route):
        row = table[(o, c)].get(route)
        return None if row is None else float(row["wrong_by_record_share"])

    holds = table is not None and all(
        share(o, c, SYMBOL[0]) > share(o, c, CALL[0])
        and (share(o, c, UPDATED[0]) is None or share(o, c, UPDATED[0]) > share(o, c, SYMBOL[0]))
        for o, _ in ORGANISMS for c in (False, True))
    title = ("a join by name puts genes in a\nwrong row; an updated name puts\nmore there, IDTrack fewer" if holds
             else "genes in a wrong row, by key")
    y = D.heading(fig, "c", title, left, top)
    key_ax = blank(fig, left, y - 0.24, right - left, 0.24, xlim=(0, right - left), ylim=(0, 0.24))
    _key(fig, key_ax, 0.02, 0.17, keys, right - left - 0.02)
    label_w, gap = 0.62, 0.1
    width = (right - left - label_w - gap) / 2
    plot_top, plot_bottom = y - 0.26, bottom + 0.3
    limit = 0.025
    for b, (changed, words) in enumerate(((False, "within one assembly"), (True, "across a change"))):
        ax = place(fig, left + label_w + b * (width + gap), plot_bottom, width, plot_top - plot_bottom)
        ax.set_xlim(0, limit)
        _percent_axis(ax.xaxis, (0, 0.01, 0.02))
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", left=False, labelleft=False)
        style.quiet(ax)
        ax.set_ylim(len(ORGANISMS) - 0.5, -0.8)
        if changed:
            D.tinted(ax, 0, -0.8, limit, len(ORGANISMS) + 0.3, "assembly", "across a change", z=0)
        ax.text(0.0, -0.75, words, fontsize=style.SIZE["note"], color=style.SECONDARY, ha="left", va="bottom")
        if b == 0:
            ax.set_xlabel("in a wrong row", fontsize=style.SIZE["small"], color=style.SECONDARY, labelpad=1.5,
                          loc="left")
        if table is None:
            D.awaiting(ax, "the table of joins")
            continue
        t = ax.get_yaxis_transform()
        for k, (organism, name) in enumerate(ORGANISMS):
            values = [(share(organism, changed, r[0]), r) for r in keys]
            values = [(v, r) for v, r in values if v is not None]
            ax.plot([0, max(v for v, _ in values)], [k, k], color=style.HAIRLINE, linewidth=style.LINE, zorder=1)
            for v, (_, _, kind, dated, _) in values:
                if kind == UPDATED_MARK:
                    _updated(ax, v, k, 3.3)
                else:
                    D.mark(ax, v, k, kind, dated, 3.3 if kind == "usual" else 3.0)
            if b == 0:
                ax.annotate(name.replace(" macaque", "\nmacaque"), (0, k), xycoords=t, xytext=(-4, 0),
                            textcoords="offset points", ha="right", va="center", fontsize=style.SIZE["note"],
                            color=style.INK, annotation_clip=False, linespacing=0.95)


# ---- d: what IDTrack keeps beyond a join by gene id --------------------------------------------------------------

CARRIED = (("gene", "the gene history", "record"),
           ("kept_transcript_record_share", "the successor by transcripts", "transcripts"),
           ("matched_without_record_same_place_share", "its place alone", "inferred"))
"""What carries a gene IDTrack keeps and a join by gene id does not, with its fill (`_part`): the gene-level record
walked past the id a join by gene id reads (IDTrack's genes kept by the gene-level record beyond the join's), the
successor by transcripts from the transcript- and translation-level record (the second tier: pale blue with a blue
edge), and the gene's place where no record names a partner (an inferred link: hatched green)."""


def beyond(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    try:
        table = {o: _joins(src, o, True) for o, _ in ORGANISMS}
    except sources.Awaited:
        table = None

    def parts(o):
        call, by_id = table[o][CALL[0]], table[o][GENE_ID[0]]
        gene = float(call["kept_gene_record_share"]) - float(by_id["kept_gene_record_share"])
        return [gene] + [float(call[c]) for c, _, _ in CARRIED[1:]]

    holds = table is not None and all(min(parts(o)) >= 0 and sum(parts(o)) > 0 for o, _ in ORGANISMS)
    title = ("across a change of assembly, IDTrack\nkeeps genes a join by gene id loses,\nin all five organisms"
             if holds else "across a change of assembly: what\nIDTrack keeps beyond a join by gene id")
    y = D.heading(fig, "d", title, left, top)
    key_ax = blank(fig, left, y - 0.24, right - left, 0.24, xlim=(0, right - left), ylim=(0, 0.24))
    _key(fig, key_ax, 0.02, 0.17, [(None, words, colour, None, False) for _, words, colour in CARRIED],
         right - left - 0.02)
    label_w = 0.62
    plot_top, plot_bottom = y - 0.26, bottom + 0.3
    ax = place(fig, left + label_w, plot_bottom, right - left - label_w - 0.1, plot_top - plot_bottom)
    limit = 0.1
    ax.set_xlim(0, limit)
    _percent_axis(ax.xaxis, (0, 0.05, 0.1))
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    style.quiet(ax)
    ax.set_ylim(len(ORGANISMS) - 0.5, -0.8)
    ax.set_xlabel("genes kept beyond a join by gene id", fontsize=style.SIZE["small"], color=style.SECONDARY,
                  labelpad=1.5)
    if table is None or not holds:
        D.awaiting(ax, "the table of joins")
        return
    t = ax.get_yaxis_transform()
    for k, (organism, name) in enumerate(ORGANISMS):
        at = 0.0
        for value, (_, _, rests) in zip(parts(organism), CARRIED):
            if value > 0:
                _part(ax, at, k - 0.22, value, 0.44, rests)
            at += value
        ax.annotate(name.replace(" macaque", "\nmacaque"), (0, k), xycoords=t, xytext=(-4, 0),
                    textcoords="offset points", ha="right", va="center", fontsize=style.SIZE["note"],
                    color=style.INK, annotation_clip=False, linespacing=0.95)


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    left, right, middle = 0.045, style.WIDTH - 0.05, 2.5
    read = _read_years(src)
    within(fig, src, top=HEIGHT - 0.06, bottom=HEIGHT - 1.48, left=left, right=right, read=read)
    across(fig, src, top=HEIGHT - 1.58, bottom=HEIGHT - 3.13, left=left, right=right, read=read)
    wrong(fig, src, top=HEIGHT - 3.23, bottom=0.0, left=left, right=middle - 0.06)
    beyond(fig, src, top=HEIGHT - 3.23, bottom=0.0, left=middle + 0.04, right=right)
    return fig
