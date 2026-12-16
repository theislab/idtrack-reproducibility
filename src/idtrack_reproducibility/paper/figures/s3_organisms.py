"""Supplementary Figure 3 of the paper: joins of two releases' gene lists in five organisms.

The figure takes the join of Figure 3b to every organism of the record experiment (docs/experiments/joins.md), on
the pairs of releases IDTrack was asked and on the held-out half for every route (the paper's rule: a route set
beside one call is read on the same held-out units, docs/fold.md, "Which half each stated number reads"):

- a, within one assembly: the genes each key does not keep, by the years between the two releases (`within`);
- b, the same across a change of assembly, on the same two scales (`across`);
- c, the genes each key puts in a wrong row by the record, within one assembly and across a change of it (`wrong`);
  the row of an organism for which the updater has no table says so;
- d, across a change of assembly, the genes IDTrack keeps beyond a join by gene id, by the kind of evidence that
  carries them (`beyond`).

Panel a's key names the marks of panels a and b; panel c's key names its own four, and panel d's its three fills.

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

HEIGHT = 6.3
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 4
"""The number of lettered panels (a to d)."""
HEADLINE = ("Joins of two releases in five organisms: a join by gene ID keeps genes within one assembly and loses "
            "them across a change of it; a join by name loses more and puts genes in wrong rows.")

ORGANISMS = (("homo_sapiens", "human"), ("mus_musculus", "mouse"), ("sus_scrofa", "pig"),
             ("macaca_mulatta", "rhesus"), ("macaca_fascicularis", "cynomolgus"))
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
SYMBOL = ("symbol", "a join by name", "usual", False, False)
UPDATED = ("upd_limma", "by name, updated with limma", "updated", False, False)
GENE_ID = ("id", "a join by gene ID", "other", False, False)
CALL = ("idtrack", "IDTrack", "idtrack", True, True)
UPDATED_MARK = "updated"
"""The mark of the symbol after an updater: the usual route's open diamond with a dot at its centre, so that it is
told from the plain join by symbol by its form as well as by its place."""

STEP = 3
"""Panels a and b pool the pairs of releases in bins of this many years apart."""
FEWEST = 5
"""A bin of panels a and b is drawn where it holds at least this many pairs of releases."""
YEARS = 18
"""The x axis of panels a and b, in years apart: one scale for both."""
TOP = 0.6
"""The y axis of panels a and b: genes not kept, from zero; one scale for both."""
LEFT, RIGHT = 0.045, style.WIDTH - 0.05
"""The sheet's edges of type."""
INDENT = 0.16
"""Where a panel's title stands right of its letter (`draw.heading`)."""
NAMES = 0.7
"""The room (in) of the organisms' names left of the rows of panels c and d."""


def _table(src: Sources, path: str, organism: str, **where) -> list[dict[str, str]]:
    return src.table(path.format(organism=organism), **where)


def _heading(fig, letter: str, title: str, left: float, right: float, top: float) -> float:
    """A panel's heading (`draw.heading`) with its title broken to the panel's width."""
    return D.heading(fig, letter, D.wrap(fig, title, right - left - INDENT, "title", bold=True, vector=True), left,
                     top, indent=INDENT)


def _key(fig, left: float, right: float, top: float, entries) -> float:
    """A key in lines from (`left`, `top`) inches, a new line where the next entry would pass `right`: each entry a
    route's mark (or a swatch of a bar's fill, for an entry whose kind is a fill of `_part`) and its words, bold for
    IDTrack. Returns the height under its last line."""
    pitch = style.LEAD["small"] + 0.012
    lines, line, at = [], [], left
    for _, words, kind, dated, bold in entries:
        wide = 0.1 + D.measure(fig, words, "small", bold, vector=True)
        if line and at + wide > right:
            lines.append(line)
            line, at = [], left
        line.append((at, words, kind, dated, bold))
        at += wide + 0.13
    lines.append(line)
    tall = pitch * len(lines)
    ax = blank(fig, 0.0, top - tall, style.WIDTH, tall, xlim=(0, style.WIDTH), ylim=(top - tall, top))
    for k, line in enumerate(lines):
        y = top - (k + 0.5) * pitch
        for at, words, kind, dated, bold in line:
            if kind == UPDATED_MARK:
                _updated(ax, at + 0.035, y, 3.2)
            elif kind in style.MARKS:
                D.mark(ax, at + 0.035, y, kind, dated, 3.2)
            else:
                _part(ax, at, y - 0.028, 0.075, 0.056, kind)
            ax.text(at + 0.1, y, words, fontsize=style.SIZE["small"], ha="left", va="center_baseline",
                    color=style.INK, fontweight="bold" if bold else "normal")
    return top - tall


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
        D.successor(ax, x, y, width, height, z=z)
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


def _small(fig, top: float, bottom: float, left: float, right: float, changed: bool, read) -> None:
    """A row of five small axes, one per organism, on the scales `YEARS` and `TOP`: each key's genes not kept by
    years apart, within one assembly or (`changed`) across a change of it. The organism's name stands over each."""
    gap = 0.1
    y_room = 0.4
    width = (right - left - y_room - 4 * gap) / 5
    for k, (organism, words) in enumerate(ORGANISMS):
        ax = place(fig, left + y_room + k * (width + gap), bottom + 0.34, width, top - bottom - 0.34)
        style.quiet(ax)
        ax.set_xlim(0, YEARS)
        ax.set_ylim(0, TOP)
        ax.set_xticks([0, 5, 10, 15])
        _percent_axis(ax.yaxis, (0, 0.2, 0.4, 0.6), labels=k == 0)
        if k == 0:
            ax.set_ylabel("genes not kept", labelpad=1.5)
        else:
            ax.tick_params(axis="y", labelleft=False)
        if k == 2:
            ax.set_xlabel("years between the 2 releases", labelpad=1.5)
        ax.text(0.0, TOP * 1.03, words, fontsize=style.SIZE["note"], color=style.SECONDARY, ha="left",
                va="bottom", clip_on=False)
        if read is None:
            D.awaiting(ax, "the joins’\nmargins")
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

ROW = 1.52
"""The height (in) of a row of small axes of panels a and b, with its names over it and its axis under it."""


def within(fig, src: Sources, top: float, left: float, right: float, read=None) -> float:
    """Panel a, with the key of the three marks of panels a and b under its title. Returns the height under it."""
    holds = read is not None and all(
        dict(read[o][False][GENE_ID[0]])[x] < dict(read[o][False][SYMBOL[0]])[x]
        for o, _ in ORGANISMS for x, _ in read[o][False][GENE_ID[0]])
    title = (f"within one assembly, a join by gene ID loses fewer genes than a join by name at every distance, in "
             f"all {len(ORGANISMS)} organisms" if holds else "within one assembly: genes not kept, by years apart")
    y = _heading(fig, "a", title, left, right, top)
    y = _key(fig, left + INDENT, right, y - 0.03, (SYMBOL, GENE_ID, CALL))
    _small(fig, y - 0.16, y - 0.16 - ROW + 0.16, left, right, False, read)
    return y - ROW


# ---- b: across a change of assembly -----------------------------------------------------------------------------

def across(fig, src: Sources, top: float, left: float, right: float, read=None) -> float:
    """Panel b, on panel a's scales and with its marks. Returns the height under it."""
    holds = read is not None and all(
        dict(read[o][True][CALL[0]])[x] < dict(read[o][True][GENE_ID[0]])[x]
        for o, _ in ORGANISMS for x, _ in read[o][True][CALL[0]])
    title = ("across a change of assembly, a join by gene ID loses genes in every organism; IDTrack keeps more of "
             "them at every distance" if holds else "across a change of assembly: genes not kept, by years apart")
    y = _heading(fig, "b", title, left, right, top)
    _small(fig, y - 0.19, y - 0.19 - ROW + 0.16, left, right, True, read)
    return y - 0.03 - ROW


# ---- c: genes in a wrong row, by key ----------------------------------------------------------------------------

def _joins(src: Sources, organism: str, changed: bool) -> dict[str, dict[str, str]]:
    """The paper's table of joins of an organism on the pairs IDTrack was asked, held-out half, by route."""
    where = dict(basis="paired", list="all", assembly_change="1" if changed else "0", gene_set=GENES, fold=HALF)
    rows = {r["route"]: r for r in _table(src, TABLE, organism, **where)}
    rows.update({r["route"]: r for r in _table(src, TABLE_HELD, organism, **where)})
    return rows


def wrong(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Panel c: for each organism one row in each of two plots (within one assembly; across a change of it, its
    head with the glyph of a change of assembly), each key's mark at the share of genes it puts in a wrong row. An
    organism for which the updater has no table carries the words in its row instead of the updater's mark."""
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
    title = ("a join by name puts genes in a wrong row; an updated name puts more there, IDTrack fewer" if holds
             else "genes in a wrong row, by key")
    y = _heading(fig, "c", title, left, right, top)
    y = _key(fig, left + INDENT, right, y - 0.03, keys)
    gap = 0.12
    width = (right - 0.04 - left - NAMES - gap) / 2
    plot_top, plot_bottom = y - 0.33, bottom + 0.34
    limit = 0.025
    for b, (changed, words) in enumerate(((False, "within one\nassembly"), (True, "across a\nchange"))):
        ax = place(fig, left + NAMES + b * (width + gap), plot_bottom, width, plot_top - plot_bottom)
        ax.set_xlim(0, limit)
        _percent_axis(ax.xaxis, (0, 0.01, 0.02))
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", left=False, labelleft=False)
        style.quiet(ax)
        ax.set_ylim(len(ORGANISMS) - 0.5, -0.5)
        at = 0.0
        if changed:  # the glyph of a change of assembly before the head's words, at the height of their lower line
            to_px, lift = ax.transData.transform, 6.6 * fig.dpi / 72
            x_, y_ = ax.transData.inverted().transform(to_px((0.0, -0.5)) + (3.0 * fig.dpi / 72, lift))
            D.knot(ax, "assembly", x_, y_, size=4.6)
            at = 8.0
        ax.annotate(words, (0.0, -0.5), xytext=(at, 3.0), textcoords="offset points", fontsize=style.SIZE["note"],
                    color=style.SECONDARY, ha="left", va="bottom", linespacing=1.05, annotation_clip=False)
        if table is None:
            D.awaiting(ax, "the table\nof joins")
            continue
        t = ax.get_yaxis_transform()
        for k, (organism, name) in enumerate(ORGANISMS):
            values = [(share(organism, changed, r[0]), r) for r in keys]
            absent = [r for v, r in values if v is None]
            values = [(v, r) for v, r in values if v is not None]
            most = max(v for v, _ in values)
            ax.plot([0, most], [k, k], color=style.HAIRLINE, linewidth=style.LINE, zorder=1)
            for v, (_, _, kind, dated, _) in values:
                if kind == UPDATED_MARK:
                    _updated(ax, v, k, 3.3)
                else:
                    D.mark(ax, v, k, kind, dated, 3.3 if kind == "usual" else 3.0)
            if absent == [UPDATED]:  # no table of the updater for this organism: said in its row, not left a gap
                ax.annotate("no limma table", (most, k), xytext=(6, 0), textcoords="offset points", ha="left",
                            va="center_baseline", fontsize=style.SIZE["small"], color=style.SECONDARY,
                            annotation_clip=False)
            elif absent:
                raise ValueError(f"{organism}: no row of {[r[0] for r in absent]} in the table of joins")
            if b == 0:
                ax.annotate(name, (0, k), xycoords=t, xytext=(-5, 0),
                            textcoords="offset points", ha="right", va="center_baseline",
                            fontsize=style.SIZE["note"], color=style.INK, annotation_clip=False)
    w, h = fig.get_size_inches()
    fig.text((left + NAMES + width + gap / 2) / w, (plot_bottom - 0.17) / h, "genes in a wrong row",
             fontsize=style.SIZE[style.AXIS_TITLE], color=style.SECONDARY, ha="center", va="top")


# ---- d: what IDTrack keeps beyond a join by gene id --------------------------------------------------------------

CARRIED = (("gene", D.STATEMENTS["record"][0], "record"),
           ("kept_transcript_record_share", D.STATEMENTS["content"][0], "transcripts"),
           ("matched_without_record_same_place_share", D.STATEMENTS["place"][0], "inferred"))
"""The kind of evidence that carries a gene IDTrack keeps and a join by gene id does not, with its fill (`_part`):
Ensembl's gene history walked past the id a join by gene id uses (IDTrack's genes kept by the gene history beyond
the join's), the successor by transcripts (pale blue with a blue edge), and the identical place where the record
names no partner (an inferred link: hatched green)."""


def beyond(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Panel d: for each organism one bar of the genes IDTrack keeps and a join by gene id does not, across a change
    of assembly, its parts by the kind of evidence that carries them (`CARRIED`), keyed under the title."""
    try:
        table = {o: _joins(src, o, True) for o, _ in ORGANISMS}
    except sources.Awaited:
        table = None

    def parts(o):
        call, by_id = table[o][CALL[0]], table[o][GENE_ID[0]]
        gene = float(call["kept_gene_record_share"]) - float(by_id["kept_gene_record_share"])
        return [gene] + [float(call[c]) for c, _, _ in CARRIED[1:]]

    holds = table is not None and all(min(parts(o)) >= 0 and sum(parts(o)) > 0 for o, _ in ORGANISMS)
    title = (f"across a change of assembly, IDTrack keeps genes that a join by gene ID loses, in all "
             f"{len(ORGANISMS)} organisms" if holds
             else "across a change of assembly: genes IDTrack keeps beyond a join by gene ID")
    y = _heading(fig, "d", title, left, right, top)
    y = _key(fig, left + INDENT, right, y - 0.03, [(None, words, fill, None, False) for _, words, fill in CARRIED])
    plot_top, plot_bottom = y - 0.1, bottom + 0.34
    ax = place(fig, left + NAMES, plot_bottom, right - left - NAMES - 0.12, plot_top - plot_bottom)
    limit = 0.1
    ax.set_xlim(0, limit)
    _percent_axis(ax.xaxis, (0, 0.05, 0.1))
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    style.quiet(ax)
    ax.set_ylim(len(ORGANISMS) - 0.5, -0.5)
    ax.set_xlabel("genes kept beyond a join by gene ID", labelpad=1.5)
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
        ax.annotate(name, (0, k), xycoords=t, xytext=(-5, 0),
                    textcoords="offset points", ha="right", va="center_baseline", fontsize=style.SIZE["note"],
                    color=style.INK, annotation_clip=False)


@style.printed
def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner): a and b across the sheet,
    one under the other on the same scales; c and d side by side under them."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    fig.canvas.draw()  # a renderer, for the widths of words
    middle = 2.56
    read = _read_years(src)
    y = within(fig, src, HEIGHT - 0.06, LEFT, RIGHT, read=read)
    y = across(fig, src, y - 0.12, LEFT, RIGHT, read=read)
    wrong(fig, src, top=y - 0.14, bottom=0.05, left=LEFT, right=middle - 0.08)
    beyond(fig, src, top=y - 0.14, bottom=0.05, left=middle + 0.06, right=RIGHT)
    return fig
