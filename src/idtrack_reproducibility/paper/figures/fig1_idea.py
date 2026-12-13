"""Figure 1 of the paper: IDTrack dates a gene list from its own identifiers and reads each identifier where and when
it was written, from one graph of every Ensembl release since 2007 and every database Ensembl attached to its genes.

Five panels on one sheet, the overview over two rows of two, and a key of the marks at the foot:

- a, the overview: two pages of one public series as deposited, joined by name, each stamped with the releases it is
  dated to; the shelf of releases with those releases drawn out of it and each list dating itself under it; the rows
  followed on their lanes to the release asked (one gene under two names, one name on two genes, a new id under the
  same name, an id that ends, an identifier of another database); the open record of the first answer, with the three
  things a call returns (`overview`, `illustration`; the stored cases of `paper.cases`);
- b, the opening example: one named gene under its two names and as one gene id, the fifty largest fold differences
  between the two samples by two rankings and by gene id, and the rows that meet, each as a share of its own rows: the
  two lists joined by gene id and by name, and read by IDTrack from the names alone (`instance`);
- c, a list dates itself: one deposit's identifiers not found at each release, and what the dating was checked
  against (`dates`);
- d, seven situations: one stored case of each, under the usual route, the careful route and IDTrack, with what the
  careful route is for each (`who_reads`);
- e, one call: the call as the documentation writes it for a whole list, and what reading a whole list costs
  (`one_call`);
- the key of the marks every panel of the sheet uses (`marks_key`): the routes, how IDTrack was called, the outcomes.

Each panel is a function that takes the figure, the sources and its place in inches; `draw` places them from the top
down. Every identifier, name, release and count drawn is read from the stored cases or the published tables
(`paper.sources`); every number printed is a stated key read through the registry.
"""
from __future__ import annotations

import math
from pathlib import Path

from matplotlib.patches import Rectangle

from idtrack_reproducibility import words as W
from idtrack_reproducibility.paper import cases as C
from idtrack_reproducibility.paper import numbers, sources
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures import panels as P
from idtrack_reproducibility.paper.figures.panels import Sources

__all__ = ["HEADLINE", "HEIGHT", "dates", "draw", "illustration", "instance", "marks_key", "one_call", "overview",
           "who_reads"]

HEIGHT = 6.45
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
HEADLINE = ("IDTrack dates a gene list from its own identifiers and reads each identifier where and when it was "
            "written, from one graph of every Ensembl release since 2007 and every database Ensembl attached to its "
            "genes.")
LEFT = style.MARGIN + 0.01
RIGHT = style.WIDTH - style.MARGIN - 0.01
RECORDS = "results/experiments/survey/records/"
INSTANCE = RECORDS + f"census/instance_{C.FIG1['series']}.json"
"""The survey's record of the opening example: the two samples' molecules under each name (panel b)."""
EXAMPLES = "results/experiments/uc_lists/derived/scores/{label}/examples.tsv"
LNCRNA = "results/experiments/uc_lncrna/scores/{label}/cases.tsv"
CROSSMODAL = "results/experiments/crossmodal/scores/{label}/cases.tsv"
"""The case tables panel d reads its rows from, each by the table's own rule and rank."""


def _label(path: str) -> str:
    return path.replace("{label}", sources.LABEL)


def tie(ax, x: float, y: float, size: float = 5.6, z: float = 7) -> None:
    """The mark of a tie, the answer that names several genes, centred on (x, y) of an axis in inches: the square of
    an answer half filled on its diagonal (`draw.tied`), `size` points tall. The one mark of a tie in every panel."""
    h = size / 72
    D.tied(ax, x - h / 2, y - h / 2, h, h, z=z)


# ---- a: the overview ---------------------------------------------------------------------------------------------

GEOMETRY = {"key": 0.125, "key_pitch": 0.098, "guides": 0.275, "pitch": 0.098, "single": 0.145, "pair": 0.195,
            "crossing": 0.24, "group_gap": 0.01, "strip": 0.06, "strip_gap": 0.02, "years": 0.135, "volume": 0.21,
            "lift": 0.04, "stamps": 0.17, "row": 0.086, "head": 0.112, "page_foot": 0.105}
"""The overview's measures (inches): the height of the key's upper line and the pitch of its two lines, the foot of
the lowest lane (the guides' words and the key under it), the lanes' pitch within a group, the room of a group of one
lane, of two lanes and of an identifier of another database, the room between two groups, the height of a row of the
dating strip and the room between its rows, the room of the years under the shelf, a volume's height and the lift of
a volume drawn out, the room between the volumes and the pages (the stamps stand in it, half on their page), a page's
row, its head, and the blank foot of a page that its stamp is set on."""
SHELF_X = (1.0, 3.9)
"""The shelf's left and right ends on the sheet (inches)."""
PAGE = {"width": 1.25, "gap": 0.34, "left": 0.04, "split": 0.725}
"""The pages' measures (inches): a page's width, the room of the join between two pages, the first page's left
edge, where a row's name begins."""
SHOWN = slice(2, -1)
"""The rows of the stored window that the pages show: a contiguous excerpt of it, from the row the picture leads with,
that still holds every way a row joins by name (meets, finds none, meets another gene's row)."""
STEPS = ("date each list", "read each row there", "follow its gene", "answer, with what it rests on")
"""The method's four steps, as the overview numbers them."""
GUIDES = ("an identifier history: one database through its releases",
          "a conversion table: two databases at one release")
"""The two faint guides of the overview: what exists, along one lane and along one column of the shelf."""
RETURNS = ("a path", "a tie", "nothing")
"""The three things a call returns, as the open record letters them."""
COUNTS = {"two_names": ("{fig1.a.whole.two_names}", "in these lists"),
          "two_genes": ("{fig1.a.whole.two_genes}", "in these lists"),
          "by_name": ("{fig1.a.kind.inferred}", "rows of list 1"),
          "ends": ("{fig1.a.kind.none}", "rows of list 1")}
"""The count under each group's words, and of what it counts (`paper.keys.dating`: gene ids that the two lists write
under two names; names that the two lists write on two gene ids; rows of the older list read on an inferred link;
rows of the older list with no gene to answer with)."""


def _event_words(ax, text: str, x: float, y: float, ha: str = "left", size: str = "tick") -> None:
    ax.text(x, y, text, fontsize=style.SIZE[size], color=style.SECONDARY, ha=ha, va="center", zorder=8,
            bbox={"facecolor": style.PAPER, "edgecolor": "none", "pad": 0.4})


def _entry(ax, x: float, y0: float, y1: float, z: float = 5) -> None:
    """A name's or another database's identifier's entry onto a lane, from its square at `y1` down to the lane at
    `y0`: a solid stroke in the external hue (what a name or another database supplies; a dashed green is an inferred
    link and nothing else)."""
    ax.plot([x, x], [y0, y1], color=style.EXTERNAL, linewidth=0.9, zorder=z, solid_capstyle="butt")


def _follow(ax, at: P.Columns, read: dict, lanes: dict, *, lead: bool = False, drawn: set | None = None):
    """One row read at its list's release and followed to the release asked, as `panels.follow` draws it, the entry
    of a row read by its name drawn as what it is: the name, a source, entering the gene's lane by a solid stroke."""
    drawn = drawn if drawn is not None else set()
    weight = "lead" if lead else "path"
    gene, x = read["gene"], at(read["read_at"])
    asked = at.end(read["to_release"])

    def along(g: str, a: float, b: float) -> None:
        covered = any(k[0] == g and k[1] <= a + 1e-6 and k[2] >= b - 1e-6 for k in drawn)
        if b > a and not covered:
            drawn.add((g, round(a, 3), round(b, 3)))
            D.ribbon(ax, [a, b], [lanes[g]] * 2, "record", weight, z=4)

    if read["by"] != "id":
        y = lanes[gene]
        up = 0.08 if lead else 0.066
        _entry(ax, x, y + 0.012, y + up)
        D.knot(ax, "inferred", x, y + up, size=4.4, z=8)
    D.knot(ax, "read", x, lanes[gene], size=6.8 if lead else 6.0, z=9)
    if read["status"] == "tie":
        along(gene, x, asked)
        tied = [gene]
        for step in read["steps"]:
            to = P.base_id(step["to"])
            if W.step_reason(step["reason"]) == "new_version":
                D.knot(ax, "version", at.step(step["new_release"]), lanes[gene], size=8.0 if lead else 6.6, z=6)
            elif step["kind"] != "entry" and to != gene and to in lanes:
                tied.append(to)
        for other in tied[1:]:
            D.bend(ax, at(read["to_release"] - 2), lanes[gene], asked - 0.02, lanes[other], "record", weight, z=4.3)
        return P.Tie(tied)
    if read["status"] != "converted":
        return None
    for step in read["steps"]:
        reason = W.step_reason(step["reason"])
        if reason == "new_version":
            D.knot(ax, "version", at.step(step["new_release"]), lanes[gene], size=8.0 if lead else 6.6, z=6)
        elif reason in ("merge", "replaced", "split") and P.base_id(step["to"]) != gene:
            to, edge = P.base_id(step["to"]), at.step(step["new_release"])
            along(gene, x, edge - 2.2 * at.half)
            D.bend(ax, edge - 2.2 * at.half, lanes[gene], edge + at.half, lanes[to], "record", weight, z=4.2)
            D.knot(ax, "merge" if reason == "merge" else "replacement", edge + at.half, lanes[to], size=6.6, z=7)
            gene, x = to, edge + at.half
        elif reason == "shared_identifier_in":
            to, here = P.base_id(step["to"]), at(step["release"])
            along(gene, x, here - 2.6 * at.half)
            D.hop(ax, here - 2.6 * at.half, lanes[gene], here - 0.2 * at.half, lanes[to], weight)
            gene, x = to, here - 0.2 * at.half
    along(gene, x, asked)
    return gene


def _key_a(ax, y_top: float, pitch: float) -> None:
    """The overview's key, drawn as the drawing itself, in two lines from `y_top` (inches): a gene id's lane, grey
    before the release its list reads it at (the ring); Ensembl's record with the tick of a new version; an inferred
    link (the dashed green ribbon, and nothing else); what a name or another database supplies (solid green: the
    small open square with a dot, a name; the small filled square, another database's identifier); another gene (the
    arrow in orange); a change of assembly (the plate's diamond)."""
    col = (0.06, 1.78, 3.42)
    size = style.SIZE["note"]
    y1, y2 = y_top, y_top - pitch

    def words(x: float, y: float, text: str) -> None:
        ax.text(x, y, text, fontsize=size, ha="left", va="center", color=style.INK)

    # line 1: the lane and the ring; Ensembl's record and its tick; an inferred link
    x = col[0]
    D.lane(ax, x, x + 0.2, y1)
    D.knot(ax, "read", x + 0.2, y1, size=6.0, z=7)
    words(x + 0.27, y1, "a gene id; ring: where its list reads it")
    x = col[1]
    D.ribbon(ax, [x, x + 0.26], [y1, y1], "record", "path", z=5)
    D.knot(ax, "version", x + 0.13, y1, size=6.2, z=7)
    words(x + 0.31, y1, "Ensembl’s record; tick: a new version")
    x = col[2]
    D.ribbon(ax, [x + 0.02, x + 0.24], [y1, y1], "inferred", "path", z=5)
    words(x + 0.31, y1, "an inferred link")
    # line 2: a name and another database's id; another gene; a change of assembly
    x = col[0]
    D.knot(ax, "inferred", x + 0.04, y2, size=4.6, z=7)
    D.knot(ax, "answer_external", x + 0.15, y2, size=4.6, z=7)
    words(x + 0.22, y2, "a name; another database’s id")
    x = col[1]
    ax.plot([x + 0.02, x + 0.2], [y2, y2], color=style.EVENT, linewidth=1.1, zorder=5, solid_capstyle="butt")
    D._arrow_head(ax, D._points(ax, x + 0.25, y2), 0, 0, 0, style.EVENT, 3.6, 6)
    words(x + 0.31, y2, "another gene")
    x = col[2]
    ax.plot([x, x + 0.26], [y2, y2], color=style.LANE, linewidth=style.RIBBON["lane"], zorder=4,
            solid_capstyle="butt")
    ax.plot([x + 0.13] * 2, [y2 - 0.05, y2 + 0.05], color=style.HANDOFF, linewidth=style.LINE, zorder=5,
            dashes=(2.0, 1.6))
    D.knot(ax, "assembly", x + 0.13, y2, size=4.6, z=7)
    words(x + 0.31, y2, "a change of assembly")


def _heights(c: dict) -> tuple:
    """The overview's heights from its foot up (`GEOMETRY`): the groups' slots, the top of the lanes, the bases of
    the two dating strips, the shelf's board, the pages' foot, a page's height and the drawing's whole height."""
    g = GEOMETRY
    slots = [g["pair"] if len(grp["lanes"]) > 1 else g["single"] for grp in c["groups"]] + \
        [g["crossing"]] * len(c["crossings"])
    lanes_top = g["guides"] + sum(slots) + g["group_gap"] * (len(slots) - 1)
    strip_bases = [lanes_top + 0.05 + g["strip"] + g["strip_gap"], lanes_top + 0.05]
    board = strip_bases[0] + g["strip"] + g["years"]
    foot = board + g["volume"] + g["lift"] + g["stamps"]
    page_h = g["head"] + len(c["page"]["rows"][SHOWN]) * g["row"] + g["page_foot"]
    return slots, lanes_top, strip_bases, board, foot, page_h, foot + page_h + 0.03


def illustration(ax, c: dict, src: Sources) -> float:
    """The overview, on a blank axis in inches: two pages of gene lists as they were deposited, joined by name, each
    stamped with the releases it is dated to; the shelf of Ensembl's releases with those releases drawn out of it;
    under the shelf each list dating itself; under that the lanes of the genes whose rows are followed, each group
    one thing that happens to a row on its way to the release asked, with an identifier of another database among
    them; two faint guides, one along that identifier's lane and one down the column of the release it is read at,
    for what exists (an identifier history; a conversion table); and the open record of the first answer with the
    three things a call returns. Every identifier, name, release, year and count is read from the stored cases
    (`paper.cases`) or the registry. Returns the height the drawing takes."""
    g = GEOMETRY
    page = c["page"]
    rows = page["rows"][SHOWN]
    older, newer = page["lists"]
    first, last = c["shelf"]
    years = {int(r): ym[0] for r, ym in c["years"].items()}
    assemblies = {int(r): name for r, name in c["assemblies"].items()}
    threads = c["threads"]
    groups = list(c["groups"])
    crossings = c["crossings"]

    # ---- the heights, from the foot up
    slots, lanes_top, strip_bases, board, foot, page_h, height = _heights(c)

    # ---- the shelf
    lift = {r: g["lift"] for lst in (older, newer) for r in range(lst["low"], lst["high"] + 1)}
    at = P.Columns(D.shelf(ax, SHELF_X[0], SHELF_X[1], board, first, last, years, assemblies, height=g["volume"],
                           raised=lift, asked=last))
    x_end = at.end(last)
    # the years the shelf leaves unnamed (a year of one or two volumes), named in two figures under their bracket
    for year in sorted(set(years.values())):
        mine = [r for r in range(first, last + 1) if years[r] == year]
        a_, b_ = at(mine[0]) - at.half, at(mine[-1]) + at.half
        if b_ - a_ - 0.022 <= 0.15 and mine[-1] != last:
            ax.text((a_ + b_) / 2, board - 0.072, f"’{str(year)[2:]}", fontsize=style.SIZE["small"], ha="center",
                    va="top", color=style.SECONDARY)
    years_low = board - 0.072 - 0.075  # under the years' row: what a vertical line crossing it skips
    for release, x in at.plates.items():
        for name, side, ha in ((assemblies[release - 1], -1, "right"), (assemblies[release], 1, "left")):
            ax.text(x + side * 0.05, board + g["volume"] + 0.045, name, fontsize=style.SIZE["small"], ha=ha,
                    va="center", color=style.SECONDARY)
        for a_, b_ in ((g["guides"] - 0.03, years_low), (board - 0.045, board - 0.03)):
            ax.plot([x, x], [a_, b_], color=style.HANDOFF, linewidth=style.LINE, dashes=(2.0, 1.6), zorder=1.5)
    ax.text(SHELF_X[0] - 0.17, board + 0.07, "when: Ensembl’s\nreleases, each an\nedition of the catalog",
            linespacing=1.25, fontsize=style.SIZE["tick"], ha="right", va="center", color=style.INK)
    ax.text(x_end + 0.07, board + 0.13, f"the release asked:\n{last}, {years[last]}", fontsize=style.SIZE["tick"],
            ha="left", va="center", color=style.INK, linespacing=1.25)

    # ---- the two pages, and how their rows join by name
    width, x1 = PAGE["width"], PAGE["left"]
    x2 = x1 + width + PAGE["gap"]
    row_of = {r["gene"]: k for k, r in enumerate(rows)}
    differ = [k for k, r in enumerate(rows) if r["older"]["name"] != r["newer"]["name"]]
    grounds = {k: (("another", "the crossing arrows of the join") if rows[k]["by_name"] == "another" else
                   ("external", "the name in bold, lost by the join")) for k in differ}
    ys: list[float] = []
    for x, lst, side in ((x1, older, "older"), (x2, newer, "newer")):
        ys = D.listing(ax, x, foot, width, f"sample {lst['sample']}", None,
                       [(r["gene"], r[side]["name"]) for r in rows], pitch=g["row"], top=g["head"],
                       foot=g["page_foot"], split=PAGE["split"], grounds=grounds, framed=[row_of[page["gene"]]],
                       bold=differ)
    xa, xb = x1 + width + 0.03, x2 - 0.03
    ax.text((xa + xb) / 2, ys[0] + g["row"] * 0.7, "by name", fontsize=style.SIZE["note"], ha="center",
            va="bottom", color=style.INK, fontweight="bold", zorder=6)
    D.join(ax, xa, xb, ys, [r["by_name"] for r in rows], [row_of.get(r["name_goes_to"]) for r in rows])

    # ---- each page is dated: its stamp, set straight on its foot; the volumes drawn out; each list dating itself
    xs = [at(r) for r in range(first, last + 1)]
    counted = [v for lst in (older, newer) for v in lst["not_found"].values() if v]
    for k, (lst, x) in enumerate(((older, x1), (newer, x2))):
        span = f"{lst['low']}–{lst['high']}" if lst["high"] > lst["low"] else str(lst["low"])
        a_year, b_year = years[lst["low"]], years[lst["high"]]
        when = f"{a_year}–{str(b_year)[2:]}" if a_year != b_year else str(b_year)
        sx = x + width - 0.44
        D.stamp(ax, sx, foot - 0.012, f"release {span}", when, width=0.7, height=0.2, angle=0)
        if k == 0:
            D.numeral(ax, sx - 0.35, foot - 0.012, 1, dx=-5.0)
        D.dating_strip(ax, xs, [lst["not_found"][str(r)] for r in range(first, last + 1)], strip_bases[k],
                       g["strip"], max(counted), 0.62 * at.centre[0], least=min(counted), ring=4.0)
        ax.text(SHELF_X[0] - 0.09, strip_bases[k] + g["strip"] / 2, f"list {k + 1}", fontsize=style.SIZE["tick"],
                ha="right", va="center", color=style.INK)
        ax.text(x_end + 0.07, strip_bases[k] + g["strip"] / 2, f"0 of {D.count(lst['ids'])} at {span}",
                fontsize=style.SIZE["tick"], ha="left", va="center", color=style.INK)
    ax.text(SHELF_X[0] - 0.36, strip_bases[1] + g["strip"] + g["strip_gap"] / 2, "ids not\nfound (log)",
            fontsize=style.SIZE["small"], ha="right", va="center", color=style.SECONDARY, linespacing=1.3)

    # ---- the lanes: one gene id each, the rows followed on them, and what each passes
    y = lanes_top
    lanes: dict[str, float] = {}
    label_x = SHELF_X[0] - 0.09
    answers: list[tuple[float, str | None, str | None]] = []
    tie_at: dict[float, list[str]] = {}
    drawn: set = set()
    lead_y = None
    for k, (grp, slot) in enumerate(zip(groups, slots)):
        n = len(grp["lanes"])
        top_lane = y - (slot - (n - 1) * g["pitch"]) / 2
        for i, gene in enumerate(grp["lanes"]):
            lanes[gene] = top_lane - i * g["pitch"]
        middle = top_lane - (n - 1) * g["pitch"] / 2
        ax.text(label_x, middle + 0.047, grp["words"], fontsize=style.SIZE["note"], ha="right", va="center",
                color=style.INK)
        key, unit = COUNTS[grp["kind"]]
        ax.text(label_x, middle - 0.047, src.words(f"{key} {unit}", bare=unit), fontsize=style.SIZE["small"],
                ha="right", va="center", color=style.SECONDARY)
        for gene in grp["lanes"]:
            P.lane_of(ax, at, threads[gene], lanes[gene], first, last)
        ended: dict[str, str | None] = {}
        tied: list[str] = []
        for read in grp["reads"]:
            end = _follow(ax, at, read, lanes, lead=k == 0, drawn=drawn)
            if isinstance(end, P.Tie):
                tied = list(end)
                continue
            ended[read["gene"]] = end
            runs = threads[read["gene"]]["versions"]
            if end is None and (read["gene"], "end") not in drawn:
                # the record ends: the ribbon runs to the id's last release, and stops
                drawn.add((read["gene"], "end"))
                stop = at.end(runs[-1][2])
                D.ribbon(ax, [at(read["read_at"]), stop], [lanes[read["gene"]]] * 2, "record", "path", z=4)
                D.knot(ax, "retirement", stop, lanes[read["gene"]], size=7.0, z=7)
                _event_words(ax, f"ends at {runs[-1][2]}: no successor recorded", stop + 0.07,
                             lanes[read["gene"]])
        for gene in grp["lanes"]:
            name_now = [nm for nm, a_, b_ in threads[gene]["names"] if a_ <= last <= b_]
            if gene in ended.values() or gene in tied:
                answers.append((lanes[gene], name_now[0] if name_now else gene, gene))
            elif None in ended.values() and gene in ended:
                answers.append((lanes[gene], None, None))
        if len(tied) > 1:
            tie_at[lanes[tied[0]]] = [[nm for nm, a_, b_ in threads[t]["names"] if a_ <= last <= b_][0]
                                      for t in tied]
        # the names at the rings
        named: set = set()
        for read in grp["reads"]:
            gene, x = read["gene"], at(read["read_at"])
            if (gene, read["name"]) in named:
                continue
            named.add((gene, read["name"]))
            right = read["list"] == 1 and k == 0
            if k == 0:  # the path the picture leads with: its names over the lane
                ax.text(x + (0.06 if right else -0.06), lanes[gene] + 0.068, read["name"],
                        fontsize=style.SIZE["tick"], fontweight="bold", ha="left" if right else "right",
                        va="center", color=style.INK, zorder=8)
            else:  # else on the lane, beside the ring
                ax.text(x - 0.065, lanes[gene], read["name"], fontsize=style.SIZE["tick"], ha="right",
                        va="center", color=style.INK, zorder=8,
                        bbox={"facecolor": style.PAPER, "edgecolor": "none", "pad": 0.5})
        if grp["kind"] == "two_genes":  # the name passes from the one gene to the other: the arrow of another gene
            one, other = grp["lanes"][0], grp["lanes"][1]
            moved = [b_ + 1 for nm, a_, b_ in threads[one]["names"] if nm == grp["reads"][0]["name"]][0]
            x = at.step(moved)
            a_, b_ = (x - 0.12, lanes[one] - 0.028), (x - 0.02, lanes[other] + 0.04)
            ax.plot([a_[0], b_[0]], [a_[1], b_[1]], color=style.EVENT, linewidth=1.3, zorder=6,
                    solid_capstyle="butt")
            angle = math.degrees(math.atan2(b_[1] - a_[1], b_[0] - a_[0]))
            D._arrow_head(ax, D._points(ax, b_[0] + 0.014, b_[1] - 0.008), 0, 0, angle, style.EVENT, 4.2, 7)
        if grp["kind"] == "by_name":
            step = [s for s in grp["reads"][0]["steps"] if W.step_reason(s["reason"]) == "shared_identifier_in"][0]
            _event_words(ax, "an inferred link through the name", at(step["release"]) - 3.4 * at.half,
                         lanes[grp["lanes"][1]], ha="right")
        if k == 0:
            lead_y = lanes[grp["lanes"][0]]
        y -= slot + g["group_gap"]

    # ---- an identifier of another database, read to its gene; the two guides cross where it is read
    guide = None
    for cross in crossings:
        gene = cross["gene"]
        ly = y - g["crossing"] + 0.05
        lanes[gene] = ly
        x = at(cross["read_at"])
        guide = (ly, x)
        tag_y = ly + 0.13
        middle = (ly + tag_y) / 2
        ax.text(label_x, middle + 0.047, cross["words"], fontsize=style.SIZE["note"], ha="right", va="center",
                color=style.INK)
        ax.text(label_x, middle - 0.047, src.words("{fig1.a.crossing.kind} in human", bare="in human"),
                fontsize=style.SIZE["small"], ha="right", va="center", color=style.SECONDARY)
        P.lane_of(ax, at, threads[gene], ly, first, last)
        # the identifier's own life: attached to the gene at these releases, in no table of the release asked
        ax.plot([at(first) - at.half, x], [tag_y, tag_y], color=style.EXTERNAL, linewidth=0.7, zorder=3,
                solid_capstyle="butt")
        _entry(ax, x, ly + 0.012, tag_y)
        D.knot(ax, "answer_external", x, tag_y, size=5.2, z=8)
        D.knot(ax, "read", x, ly, size=6.0, z=9)
        database = "UniProt" if "niprot" in cross["database"] else cross["database"]
        label = ax.text(x - 0.07, tag_y + 0.002, f"{database} {cross['identifier']}", fontsize=style.SIZE["tick"],
                        ha="right", va="center", color=style.INK, zorder=8, fontweight="bold",
                        bbox={"facecolor": style.PAPER, "edgecolor": "none", "pad": 0.6})
        _event_words(ax, f"attached at releases {cross['first_release']}–{cross['last_release']}",
                     x - 0.07 - D.text_width(label) - 0.06, tag_y, ha="right")
        ax.text(x + 0.07, tag_y, "an accession Ensembl’s tables\nof today no longer attach",
                fontsize=style.SIZE["tick"], color=style.SECONDARY, ha="left", va="center", zorder=8,
                linespacing=1.15)
        for step in cross["steps"]:
            if step["reason"] == "new_version":
                D.knot(ax, "version", at.step(step["new_release"]), ly, size=6.6, z=6)
        D.ribbon(ax, [x, x_end], [ly, ly], "record", "path", z=4)
        answers.append((ly, cross["out"]["symbol"][0] if cross["out"].get("symbol") else gene, gene))
        y -= g["crossing"] + g["group_gap"]

    # ---- the two faint guides: along the lane of the identifier of another database (an identifier history),
    # and down the column of the release it is read at (a conversion table); its ribbon crosses both
    if guide is not None:
        ly, x = guide
        guide_y = ly - 0.088
        ax.add_patch(Rectangle((at(first) - at.half, ly - 0.034), x_end - at(first) + at.half, 0.068,
                               facecolor=style.TINTS["grey"], edgecolor="none", zorder=0.5))
        ax.add_patch(Rectangle((x - at.half, guide_y - 0.035), 2 * at.half, years_low - guide_y + 0.035,
                               facecolor=style.TINTS["grey"], edgecolor="none", zorder=0.5))
        ax.text(at(first) - at.half, guide_y, GUIDES[0], fontsize=style.SIZE["small"], ha="left",
                va="center", color=style.SECONDARY, fontstyle="italic")
        ax.text(x + at.half + 0.04, guide_y, GUIDES[1], fontsize=style.SIZE["small"], ha="left",
                va="center", color=style.SECONDARY, fontstyle="italic")

    # ---- where each list reads its lanes: a hairline from its volumes down to the lowest lane it reads, broken
    # where it would cross the years
    for lst, k in ((older, 0), (newer, 1)):
        read_ys = [lanes[r["gene"]] for grp in groups for r in grp["reads"] if r["list"] == k]
        x = at(lst["read_at"])
        for a_, b_ in ((min(read_ys), years_low), (board - 0.045, board - 0.03)):
            ax.plot([x, x], [a_, b_], color=style.SECONDARY, linewidth=style.LINE, dashes=(1.0, 1.6), zorder=1.6)

    # ---- the answers at the release asked: a tie's one mark, both its genes named beside it
    for ly, name, gene in answers:
        if ly in tie_at:
            tie(ax, x_end, ly, size=6.4)
            ax.annotate(" and ".join(tie_at[ly]), (x_end, ly), xytext=(6.5, 0), textcoords="offset points",
                        ha="left", va="center", fontsize=style.SIZE["tick"], color=style.INK, fontweight="bold",
                        annotation_clip=False)
        else:
            D.answer(ax, x_end, ly, name, gene)

    # ---- the open record of the first answer
    rec = c["record"]
    bx = x2 + width + 0.11
    bw = style.WIDTH - bx - 0.07
    cx, top = D.open_volume(ax, bx, foot - 0.17, bw, page_h + 0.15)
    lx, ly = bx + 0.05, top - 0.035
    name_then = [nm for nm, a_, b_ in threads[P.base_id(rec["gene"])]["names"] if a_ <= rec["read_at"] <= b_][0]
    until = [b_ for nm, a_, b_ in threads[P.base_id(rec["gene"])]["names"] if nm == name_then][0]
    ax.text(lx, ly, f"release {rec['release']} · {years[rec['release']]}", fontsize=style.SIZE["small"],
            color=style.SECONDARY, ha="left", va="top", zorder=5)
    ax.text(lx, ly - 0.095, rec["name"], fontsize=style.SIZE["title"] + 1.0, fontweight="bold", color=style.INK,
            ha="left", va="top", zorder=5)
    ax.text(lx, ly - 0.235, f"{name_then} until release {until}", fontsize=style.SIZE["small"], color=style.INK,
            ha="left", va="top", zorder=5)
    rx = cx + 0.055
    # what a call returns, lettered with its marks: this answer is the first
    _returns(ax, rx, ly - 0.035, bx + bw - 0.04)
    # what this answer rests on, drawn as the ribbons themselves: the name it was read by (a source) and the record
    ax.text(rx, ly - 0.095, "this path rests on", fontsize=style.SIZE["small"], color=style.SECONDARY, ha="left",
            va="top", zorder=5)
    for k, (rests, words) in enumerate((("name", f"the name {rec['asked']}"), ("record", "Ensembl’s record"))):
        yy = ly - 0.2 - k * 0.082
        if rests == "record":
            D.ribbon(ax, [rx, rx + 0.16], [yy, yy], "record", "path", z=5)
            D.knot(ax, "version", rx + 0.08, yy, size=6.2, z=7)
        else:
            ax.plot([rx + 0.02, rx + 0.16], [yy, yy], color=style.EXTERNAL, linewidth=0.9, zorder=5,
                    solid_capstyle="butt")
            D.knot(ax, "inferred", rx + 0.02, yy, size=4.6, z=7)
        ax.text(rx + 0.21, yy, words, fontsize=style.SIZE["small"], color=style.INK, ha="left", va="center",
                zorder=5)
    # what and where: the gene, a transcript and a protein of it, in Ensembl (the left page) and in another
    # database (the right page); one line for each: the level, then its identifier
    grid_y = ly - 0.4
    ids_x = lx + 0.35
    for x_, text in ((lx, "what"), (ids_x, "where: Ensembl"), (rx, "where: another database")):
        ax.text(x_, grid_y, text, fontsize=style.SIZE["small"], color=style.SECONDARY, ha="left",
                va="baseline", zorder=5, fontstyle="italic")
    ax.plot([lx, cx - 0.045], [grid_y - 0.03] * 2, color=style.HAIRLINE, linewidth=0.4, zorder=5)
    ax.plot([rx, bx + bw - 0.045], [grid_y - 0.03] * 2, color=style.HAIRLINE, linewidth=0.4, zorder=5)
    for k, level in enumerate(rec["levels"]):
        yy = grid_y - 0.095 - k * 0.082
        ax.text(lx, yy, level["level"], fontsize=style.SIZE["small"], color=style.SECONDARY, ha="left",
                va="baseline", zorder=5)
        ax.text(ids_x, yy, P.base_id(level["ensembl"]) if level["ensembl"] else D.NOT_JUDGED,
                fontsize=style.SIZE["small"], color=style.INK, ha="left", va="baseline", zorder=5)
        if level["ids"]:
            D.knot(ax, "answer_external", rx + 0.03, yy + 0.022, size=4.4)
            ax.text(rx + 0.085, yy, f"{level['database']} {level['ids'][0]}", fontsize=style.SIZE["tick"],
                    color=style.INK, ha="left", va="baseline", zorder=5)
    arrow_x = style.WIDTH - 0.11
    ax.annotate("", (arrow_x, foot - 0.13), (arrow_x, lead_y + 0.07),
                arrowprops={"arrowstyle": "-|>", "color": style.INK, "lw": style.LINE, "mutation_scale": 5,
                            "shrinkA": 0, "shrinkB": 0}, zorder=5)

    # ---- the four steps, standing on the things they name
    D.numeral(ax, at(older["read_at"]) + 0.14, lead_y, 2)
    D.numeral(ax, at(103), lead_y, 3)
    D.numeral(ax, arrow_x, board + 0.02, 4)
    _key_a(ax, g["key"], g["key_pitch"])
    return height


def _returns(ax, x: float, y: float, right: float) -> None:
    """What a call returns, in one line on the open record from (x, y) to `right`: a path (the square of an
    answer), a tie (`tie`), nothing (the dashed open square), each with its mark as the lanes draw it."""
    marks = []
    at = x
    for k, words in enumerate(RETURNS):
        mark_x = at + 0.022
        marks.append(mark_x)
        text = ax.text(mark_x + 0.05, y, words, fontsize=style.SIZE["small"], color=style.INK, ha="left",
                       va="center", zorder=6, fontweight="bold" if k == 0 else "normal")
        at = mark_x + 0.05 + D.text_width(text) + 0.035
    if at - 0.035 > right:
        raise ValueError("what a call returns does not fit on the open record")
    D.knot(ax, "answer", marks[0], y, size=4.6, z=7)
    tie(ax, marks[1], y, size=4.6)
    D.knot(ax, "none", marks[2], y, size=4.8, z=7)


def overview(fig, src: Sources, top: float) -> float:
    """The overview, on the two samples of panel b: its title is its finding, its second line the four steps the
    drawing numbers, and under it the series (`illustration`). Returns the height of the sheet under it."""
    cases = C.load("fig1")
    y = D.heading(fig, "a", src.words(
        "IDTrack dates each list from its own ids and reads every row to its gene of today"), LEFT, top)
    y = D.note(fig, "    ".join(f"{k + 1} {text}" for k, text in enumerate(STEPS)), LEFT + 0.16, y - 0.012,
               size="tick", color=style.INK)
    series = cases["page"]["series"] if cases else "one series"
    y = D.note(fig, src.words(f"two samples of series {series}, counted {{survey.instance_years_apart_word}} years "
                              "apart; the usual join is by name, and {survey.symbols_only_series} of "
                              "{survey.symbols_only_of} series deposit names alone",
                              bare=f"two samples of series {series}, joined by name"),
               LEFT + 0.16, y + 0.002)
    if cases is None:
        ax = blank(fig, 0.0, y - 2.6, style.WIDTH, 2.6, xlim=(0, style.WIDTH), ylim=(0, 2.6))
        D.awaiting(ax, "the cases of the illustration (idtrack-repro paper cases)", frame=False)
        return y - 2.6
    needs = _heights(cases)[-1]
    ax = blank(fig, 0.0, y - needs, style.WIDTH, needs, xlim=(0, style.WIDTH), ylim=(0, needs))
    illustration(ax, cases, src)
    return y - needs


# ---- b: the opening example -----------------------------------------------------------------------------------


def _slope(ax, x0: float, x1: float, base: float, tall: float, older: float, newer: float, names: tuple[str, str],
           texts: tuple[str, str]) -> None:
    """One gene's molecules in the two samples, on a blank axis in inches, on a linear scale from zero (`base`) to
    `tall` above it for the larger count: under its older name (in the older sample only), under its newer name (in
    the newer sample only) and as one gene id. A name absent from a sample is an open mark on the foot, without a
    numeral; the gene id's line is the level one, in ink, its two counts beside its ends. Each line is a join's
    reading: by name the usual route's diamond, by gene id the triangle of a join by gene id."""
    most = max(older, newer)

    def h(v: float) -> float:
        return base + tall * v / most

    ax.plot([x0 - 0.06, x1 + 0.06], [base, base], color=style.SECONDARY, linewidth=style.LINE, zorder=1)
    ax.text(x0 - 0.08, base, "0", fontsize=style.SIZE["small"], color=style.SECONDARY, ha="right", va="center")
    for x, words in ((x0, "older"), (x1, "newer")):
        ax.text(x, base - 0.04, words, fontsize=style.SIZE["small"], color=style.SECONDARY, ha="center", va="top")
    for (a, b), words, (lx, ha) in (((older, 0.0), names[0], (0.3, "right")),
                                    ((0.0, newer), names[1], (0.7, "left"))):
        ax.plot([x0, x1], [h(a), h(b)], color=style.MUTED, linewidth=style.THREAD["focus"], zorder=2,
                solid_capstyle="round")
        for x, v in ((x0, a), (x1, b)):
            D.mark(ax, x, h(v), "usual", False, 3.4, color=style.MUTED)
        at = x0 + lx * (x1 - x0)
        ax.text(at + (-0.02 if ha == "right" else 0.02), h(a + (b - a) * lx) - 0.012, words,
                fontsize=style.SIZE["small"], color=style.SECONDARY, ha=ha, va="top")
    ax.plot([x0, x1], [h(older), h(newer)], color=style.INK, linewidth=style.THREAD["path"], zorder=3,
            solid_capstyle="round")
    for x, v in ((x0, older), (x1, newer)):
        D.mark(ax, x, h(v), "other", False, 4.0, color=style.INK)
    ax.text(x0 - 0.06, h(older), texts[0], fontsize=style.SIZE["small"], fontweight="bold", color=style.INK,
            ha="right", va="center")
    ax.text(x1 + 0.06, h(newer), texts[1], fontsize=style.SIZE["small"], fontweight="bold", color=style.INK,
            ha="left", va="center")
    ax.text((x0 + x1) / 2 + 0.03, h((older + newer) / 2) + 0.03, "one gene id", fontsize=style.SIZE["small"],
            color=style.INK, ha="center", va="bottom")


def _ranks(ax, x: float, y: float, kinds: list[str], pitch: float, size: float) -> float:
    """One row of a unit chart in rank order from (x, y): one square per name of a ranking, the largest first, in
    the hue or grey of `kinds` ("name": one gene under two names, in the hue of names; "grey"; "light"). Returns the
    row's right end."""
    face = {"name": style.EXTERNAL, "grey": style.MUTED, "light": style.SPINES[1]}
    for k, kind in enumerate(kinds):
        ax.add_patch(Rectangle((x + k * pitch, y - size / 2), size, size, facecolor=face[kind], edgecolor="none",
                               zorder=3))
    return x + (len(kinds) - 1) * pitch + size


B_ROWS = 0.42
"""The height of panel b's rows that meet (inches)."""


def instance(fig, src: Sources, top: float, left: float, right: float) -> float:
    """The opening example, from the survey's record of its two samples: left, the named gene's molecules under its
    two names and as one gene id (`_slope`); right, the fifty largest fold differences between the samples joined
    by name, one square per name in rank order, by fold and by molecules per million (green: one gene under two
    names), and the fifty by fold joined by gene id (grey: the difference remains); under both, the rows that meet,
    each as a share of its own rows: the older list joined to the newer by gene id and by name (orange: another
    gene's row), and the rows IDTrack reads from the names alone, with the names' own pairing on the same rows.
    Returns the panel's foot."""
    y = D.heading(fig, "b", src.words(
        "joined by name, {uc_lists.instance_same_gene} of the {uc_lists.instance_top} largest fold differences "
        "between\ntwo samples are one gene under two names",
        bare="joined by name, most of the largest fold differences between\ntwo samples are one gene under two "
             "names"), left, top)
    c = C.load("fig1")
    try:
        record = src.json(INSTANCE)
    except sources.Awaited as e:
        D.awaiting(blank(fig, left, y - 1.0, right - left, 1.0), e.what)
        return y - 1.0
    fold = record["measures"]["log2_ratio"]["top"]
    absolute = record["measures"]["per_million_difference"]["top"]
    first = [(n, r) for n, r in fold.items() if r["rank"] == 1][0]
    new_name, old_name = first[0], first[1]["other_names"][0]
    panel_top = y - 0.035
    tall = 0.48
    # the slope, left: the named gene under two names and as one gene id
    sl = blank(fig, left, panel_top - tall, 1.12, tall, xlim=(0, 1.12), ylim=(0, tall))
    sl.text(0.16, tall - 0.005, "molecules", fontsize=style.SIZE["small"], color=style.SECONDARY, ha="left",
            va="top")
    _slope(sl, 0.47, 0.83, 0.1, 0.23, fold[old_name]["molecules"]["older"], fold[new_name]["molecules"]["newer"],
           (old_name, new_name), (src.words("{uc_lists.instance_old_name_molecules}"),
                                  src.words("{uc_lists.instance_new_name_molecules}")))
    # the units, right: three rankings of fifty, in rank order
    ux = left + 1.16
    ax = blank(fig, ux, panel_top - tall, right - ux, tall, xlim=(0, right - ux), ylim=(0, tall))
    ax.text(0.0, tall - 0.005, src.words("the {uc_lists.instance_top} largest fold differences, rank 1 first"),
            fontsize=style.SIZE["small"], color=style.SECONDARY, ha="left", va="top")
    by_rank = lambda top_: [r for _, r in sorted(top_.items(), key=lambda kv: kv[1]["rank"])]  # noqa: E731
    rows_ = (("{uc_lists.instance_same_gene}", "one gene under two names",
              [("name" if r["one_gene_two_names"] else "grey") for r in by_rank(fold)]),
             ("{uc_lists.instance_same_gene_absolute}", "the same, ranked by molecules per million",
              [("name" if r["one_gene_two_names"] else "grey") for r in by_rank(absolute)]),
             ("{uc_lists.instance_remain_by_id}", "still differ when joined by gene id",
              [("grey" if r["remains_by_id"] else "light") for r in by_rank(fold)]))
    pitch, size = 0.0262, 0.0185
    yy = tall - 0.118
    for key, words, kinds in rows_:
        number = ax.text(0.0, yy, src.words(key), fontsize=style.SIZE["tick"], fontweight="bold", color=style.INK,
                         ha="left", va="center")
        ax.text(D.text_width(number) + 0.04, yy, words, fontsize=style.SIZE["small"], color=style.INK, ha="left",
                va="center")
        _ranks(ax, 0.0, yy - 0.062, kinds, pitch, size)
        yy -= 0.13
    # under both: the rows that meet, each as a share of its own rows
    if c is None:
        return panel_top - tall
    page = c["page"]
    whole, n_older = page["whole"], page["lists"][0]["rows"]
    alone = record["idtrack_names_only"]
    judged = alone["judged_units"]
    own = alone["rows_older_to_newer"]["meet_same_gene"]
    another = alone["rows_older_to_newer"]["meet_on_another_genes_row"]
    by_name_half = record["whole_lists"]["older_to_newer"]["by_name"]["meet_same_gene"]["open"]
    rows_top = panel_top - tall - 0.13
    rows_ax = place(fig, left + 1.38, rows_top - B_ROWS, 0.42, B_ROWS)
    of = lambda k, n: src.words(f"{{{k}}} of {{{n}}}")  # noqa: E731
    ys = D.rows(rows_ax, [
        D.Row("joined by gene id", "other", whole["shared_ids"] / n_older, dated=False,
              text=of("survey.instance_id_met", "survey.instance_rows"), harm_text="none"),
        D.Row("joined by name", "usual", whole["by_name"]["right"] / n_older, dated=False,
              harm=whole["by_name"]["another_row_of_the_older_list"] / n_older,
              text=of("survey.instance_name_met", "survey.instance_rows"),
              harm_text=of("survey.instance_name_another", "survey.instance_rows")),
        D.Row("IDTrack, from the names", "idtrack", own / judged, dated=False, bold=True, rests="record",
              harm=another / judged,
              sub=of("uc_lists.instance_names_alone_name_rows", "uc_lists.instance_names_alone_rows").join(
                  ("by name: ", "")),
              text=of("uc_lists.instance_names_alone_own_rows", "uc_lists.instance_names_alone_rows"),
              harm_text=of("uc_lists.instance_names_alone_another", "uc_lists.instance_names_alone_rows"))],
        limits=(0, 1), columns={"value": (60, "own gene’s row"), "harm": (108, "another gene’s row")},
        label_width=1.22 * 72, axis=False)
    # the names' own pairing on IDTrack's rows: the usual route's mark on IDTrack's track
    D.mark(rows_ax, by_name_half / judged, ys[2] + 0.1, "usual", False, 3.6, z=7)
    return rows_top - B_ROWS


# ---- c: a list dates itself -------------------------------------------------------------------------------------

FIRST, LAST = C.SHELF
"""The releases panel c's strip shows: the shelf of the figure's cases (`cases.SHELF`)."""


def _floor(n: int) -> float:
    """The height of a count on the panel's scale: its common logarithm, and a floor under 1 for no identifier."""
    return math.log10(n) if n > 0 else -0.8


def dates(fig, src: Sources, top: float, left: float, right: float) -> float:
    """One deposit's list against every release: how many of its identifiers are not found at each (gene ids in
    ink, names in the hue of names), on a logarithmic axis with a floor for none under a drawn break, on the release
    axis with the release its identifiers tell drawn out in ink and the release its deposit states drawn out open;
    under it what the dating was checked against, each check one row with its count. Returns the panel's foot."""
    y = D.heading(fig, "c", src.words(
        "a whole list tells its own date:\nall {fig1.dates.ids} gene ids exist at release\n{survey.case_best}, "
        "{survey.case_fewer} fewer at the stated {fig1.dates.stated}",
        bare="a whole list tells its own date:\nits gene ids all exist at one release"), left, top)
    ax0 = left + 0.46
    plot_top, plot_bottom = y - 0.16, y - 0.62
    ax = place(fig, ax0, plot_bottom, right - ax0 - 0.04, plot_top - plot_bottom)
    ax.set_ylim(-1.35, 5.4)
    ax.spines["bottom"].set_visible(False)
    ax.tick_params(axis="x", bottom=False, labelbottom=False)
    ax.set_yticks([-0.8, 2, 4])
    ax.set_yticklabels(["0", "100", "10,000"])
    ax.spines["left"].set_bounds(-0.8, 4)
    style.quiet(ax)
    ax.set_ylabel("not found (log)", fontsize=style.SIZE["small"], color=style.SECONDARY, labelpad=2)
    try:
        case = [d for d in src.json(numbers.SURVEY, "validation", "disagreements") if d["kind"] == "ids"][0]
        row = [r for r in src.jsonl(RECORDS + "series_datings_mus_musculus.jsonl")
               if r["series"] == case["series"]][0]
    except (sources.Awaited, IndexError) as e:
        D.ground(ax, FIRST, LAST, y=-1.35, organism=None, labels="fives", years=False)
        D.awaiting(ax, getattr(e, "what", "the survey’s case"))
        return plot_bottom - 0.2
    low, high, stated_at = case["band_lo"], case["band_hi"], case["stated"][0]
    scale = D.ground(ax, FIRST, LAST, y=-1.35, organism=None, labels="fives", years=False,
                     marked={**{r: "dated" for r in range(low, high + 1)}, stated_at: "stated"})
    D.break_mark(ax, scale.span[0], -0.4)
    for kind, color, shape in (("symbols", style.EXTERNAL, "careful"), ("ids", style.INK, "idtrack")):
        counts = {int(r): int(n) for r, n in row[f"{kind}_counts"].items()}
        releases = [r for r in range(FIRST, LAST + 1) if r in counts]
        missing = [row[f"{kind}_n"] - counts[r] for r in releases]
        D.series(ax, [scale.x(r) for r in releases], [_floor(m) for m in missing], shape, color=color, size=2.0,
                 weight="focus")
        if kind == "symbols":
            ax.annotate("names", (scale.x(releases[-1]), _floor(missing[-1])), xytext=(0, 3.2),
                        textcoords="offset points", ha="right", va="bottom", fontsize=style.SIZE["tick"],
                        color=style.INK, annotation_clip=False)
        else:
            ax.annotate("gene ids", (scale.x(releases[-1]), _floor(missing[-1])), xytext=(0, -3.2),
                        textcoords="offset points", ha="right", va="top", fontsize=style.SIZE["tick"],
                        color=style.INK, annotation_clip=False)
    dated = f"dated: {low}" if low == high else f"dated: {low}–{high}"
    for release, text, ha in ((low, dated, "right"), (high, None, "right"),
                              (stated_at, f"stated: {stated_at}", "left")):
        x = scale.x(release)
        ax.plot([x, x], [-1.35, 5.4], color=style.SECONDARY, linewidth=style.LINE, zorder=1)
        if text:
            ax.annotate(text, (x, 5.4), xytext=(-1.5 if ha == "right" else 1.5, 1.5), textcoords="offset points",
                        ha=ha, va="bottom", fontsize=style.SIZE["tick"], color=style.INK, annotation_clip=False)
    # what the dating was checked against: each check a row, its count right (under its words where the line has
    # no room for both); a row's own detail under it
    yy = plot_bottom - 0.21
    D.note(fig, "the dated range holds the stated release", left + 0.16, yy, size="small")
    yy -= style.LEAD["small"] + 0.03
    for words, value, sub in (
            ("lists whose makers publish it", "{fig1.dating.holds} of {fig1.dating.checked}",
             "{vocabularies.dating_narrow} within three releases"),
            ("public series, by overlap", "{survey.blind_held} of {survey.blind_checked}", None),
            ("held-out series, by IDTrack",
             "{valc:survey.idtrack_check_held}% ({vallow:survey.idtrack_check_held}–"
             "{valhigh:survey.idtrack_check_held}%)", None)):
        D.note(fig, words, left + 0.16, yy, color=style.INK)
        room = right - 0.01 - (left + 0.16) - D.measure(fig, words, "note", vector=True)
        shown = src.words(value)
        if D.measure(fig, shown, "note", bold=True, vector=True) + 0.08 > room:
            yy -= style.LEAD["note"]
        fig.text((right - 0.01) / style.WIDTH, yy / fig.get_figheight(), shown,
                 fontsize=style.SIZE["note"], fontweight="bold", color=style.INK, ha="right", va="top")
        yy -= style.LEAD["note"]
        if sub:
            yy = D.note(fig, src.words(sub), left + 0.26, yy + 0.006, size="small")
        yy -= 0.025
    return yy


# ---- d: seven situations ---------------------------------------------------------------------------------------------

CASE_ROWS = (
    ("one gene under two names", "a join by gene id"),
    ("a symbol of a table without ids", "the table of the list’s own release"),
    ("a clone-based name in papers", "every archived table, by hand"),
    ("an NCBI id of a tumor matrix", "NCBI, the committee’s file,\nEnsembl’s table of its release"),
    ("a probe set of an array, by its\nplatform’s NCBI id", "the same three sources"),
    ("a UniProt accession Ensembl’s\ntables no longer attach", None),
    ("a gene id that ends", None))
"""The situations of panel d's seven rows, in order, and what the careful route is for each (None: not run there)."""
CALLED = (True, True, False, False, False, False, True)
"""How IDTrack was called on each row of panel d, as each case's experiment calls it: given the list's date or a
release (the opening example's rows, read at their list's release; a count table deposited with symbols, dated by
the call from the whole list) or given none (names printed with primers; the identifier columns of other data
types; another database's accession)."""


def _verdict(truth: str, answer: str) -> str:
    """A route's verdict on a case from its answer (gene ids, several separated by "|" or ","; empty: none) and the
    truth: "right" (the one gene), "tie" (several, the right one among them), "another" or "lost"."""
    got = [P.base_id(a) for a in answer.replace(",", "|").split("|") if a] if answer else []
    if not got:
        return "lost"
    if truth in got:
        return "right" if len(got) == 1 else "tie"
    return "another"


def _cases(src: Sources) -> list[dict]:
    """The seven rows of panel d, each read from a stored case and chosen by that table's own rule and rank: its
    identifier and what the usual route, the careful route and IDTrack make of it (a verdict, or None where the
    route was not run on it)."""
    c = C.load("fig1")
    if c is None:
        raise sources.Awaited("the cases of the illustration")
    out = []
    row = [r for r in c["page"]["rows"] if r["gene"] == c["chosen"]["gene"]][0]
    two = [g for g in c["groups"] if g["kind"] == "two_names"][0]
    out.append({"id": row["older"]["name"], "usual": row["by_name"], "careful": row["by_id"],
                "call": "right" if all(r["status"] == "converted" for r in two["reads"]) else "lost"})
    ex = [r for r in src.table(_label(EXAMPLES)) if r["kind"] == "careful_too"][0]
    out.append({"id": ex["token"], "usual": _verdict(ex["truth_target"], ex["exact_target"]),
                "careful": _verdict(ex["truth_target"], ex["table_hand"]),
                "call": _verdict(ex["truth_target"], ex["idtrack_selfdated"])})
    ln = [r for r in src.table(_label(LNCRNA)) if r["rule"] == "only_history" and r["rank"] == "1"][0]
    truth = ln["primer_genes"]
    out.append({"id": ln["name"], "usual": _verdict(truth, ln["exact_target"]),
                "careful": _verdict(truth, ln["by_hand"]), "call": _verdict(truth, ln["idtrack_undated"])})
    cm = src.table(_label(CROSSMODAL))
    for task, rule in (("legacy", "idtrack_right_coalesced_another"), ("arrays", "coalesced_right_idtrack_not")):
        r = [r for r in cm if r["task"] == task and r["rule"] == rule][0]
        usual = r["usual"].split("=", 1)[-1]
        out.append({"id": r["row"] if task == "arrays" else r["id"], "named": r["name"],
                    "usual": _verdict(r["truth"], usual), "careful": _verdict(r["truth"], r["coalesced"]),
                    "call": _verdict(r["truth"], r["idtrack"])})
    cross = c["crossings"][0]
    out.append({"id": cross["identifier"], "usual": "right" if cross["in_a_table_of_the_release_asked"] else "lost",
                "careful": None, "call": "right" if cross["status"] == "converted" else "lost"})
    ends = [g for g in c["groups"] if g["kind"] == "ends"][0]
    read = ends["reads"][0]
    held = c["threads"][read["gene"]]["versions"][-1][2] >= c["shelf"][1]  # its id is in the release asked
    out.append({"id": read["gene"], "usual": "right" if held else "lost", "careful": None,
                "call": "no gene" if not read["answer"] else "right"})
    return out


def _cell(ax, kind: str | None, x: float, y: float) -> None:
    """A cell of panel d: a verdict (`draw.verdict`), a tie (`tie`), "no gene" (the end of the record: its bar and
    the dashed open square), or a short grey dash where the route was not run on the case."""
    if kind is None:
        ax.plot([x - 0.03, x + 0.03], [y, y], color=style.SECONDARY, linewidth=0.8, solid_capstyle="butt", zorder=5)
    elif kind == "tie":
        tie(ax, x, y, size=4.8)
    elif kind == "no gene":
        D.knot(ax, "retirement", x - 0.04, y, size=6.0)
        D.knot(ax, "none", x + 0.012, y, size=4.8)
    else:
        D.verdict(ax, kind, x, y, size=4.8)


def who_reads(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Seven situations: one named case of each as a row, three verdict columns (the usual route, the careful route,
    IDTrack, its circle beside each verdict saying how it was called) and a fourth column of words that says what
    the careful route is for each case. Each row is one stored case of an experiment, chosen by its table's rule; a
    row is as tall as its words."""
    y = D.heading(fig, "d", "IDTrack reads seven situations that otherwise need a source each", left, top)
    ax = blank(fig, left, bottom, right - left, y - bottom, xlim=(0, right - left), ylim=(0, y - bottom))
    try:
        rows = _cases(src)
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    h = y - bottom
    cols = {"usual": 1.37, "careful": 1.63, "call": 1.91}
    words_x = 2.08
    head_y = h - 0.06
    for name, text in (("usual", "usual"), ("careful", "careful"), ("call", "IDTrack")):
        ax.text(cols[name], head_y, text, fontsize=style.SIZE["small"], ha="center", va="center", color=style.INK,
                fontweight="bold" if name == "call" else "normal")
    ax.text(words_x, head_y, "the careful route", fontsize=style.SIZE["small"], ha="left", va="center",
            color=style.SECONDARY)
    ax.text(0.16, head_y, "case", fontsize=style.SIZE["small"], ha="left", va="center", color=style.SECONDARY)
    rows_top = head_y - 0.055
    line = style.LEAD["small"]
    lines = [1 + kind_words.count("\n") for kind_words, _ in CASE_ROWS]
    need = [0.088 + n * line + 0.008 for n in lines]
    spare = max(0.0, (rows_top - 0.005 - sum(need)) / len(rows))
    rule_end = right - left - 0.08
    ax.plot([0.16, rule_end], [rows_top] * 2, color=style.HAIRLINE, linewidth=0.4, zorder=1)
    yt = rows_top
    for k, (row, (kind_words, careful_words), called) in enumerate(zip(rows, CASE_ROWS, CALLED)):
        pitch = need[k] + spare
        yc = yt - pitch / 2
        ident = row["id"] + (f" ({row['named']})" if row.get("named") else "")
        top_line = yc + (0.1 + lines[k] * line) / 2 - 0.05
        ax.text(0.16, top_line, ident, fontsize=style.SIZE["tick"], fontweight="bold", ha="left",
                va="center_baseline", color=style.INK)
        ax.text(0.16, top_line - 0.055, kind_words, fontsize=style.SIZE["small"], ha="left", va="top",
                color=style.SECONDARY, linespacing=1.25)
        for name in ("usual", "careful"):
            _cell(ax, row[name], cols[name], yc)
        D.mark(ax, cols["call"] - 0.05, yc, "idtrack", called, 3.6)
        _cell(ax, row["call"], cols["call"] + 0.035, yc)
        if careful_words:
            ax.text(words_x, yc, careful_words, fontsize=style.SIZE["small"], ha="left", va="center",
                    color=style.INK, linespacing=1.25)
        else:
            ax.text(words_x, yc, "not run", fontsize=style.SIZE["small"], ha="left", va="center",
                    color=style.SECONDARY)
        yt -= pitch
        if k < len(rows) - 1:
            ax.plot([0.16, rule_end], [yt] * 2, color=style.HAIRLINE, linewidth=0.3, zorder=1)


# ---- e: one call ----------------------------------------------------------------------------------------------------

CODE = (("load the graph", ('api = API.fetch("human")',)),
        ("the list’s date", ("api.date_list(genes)",)),
        ("read every identifier at it", ("api.convert_many(genes,", '    from_release="infer")')))
"""The call as the documentation writes it for a whole list: the lines of the package's own interface that panel e
prints, each under its words."""


def one_call(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> float:
    """One call: the call as the documentation writes it for a whole list (load the graph, the list's date, read
    every identifier at it), and what reading a whole list costs, in its title. Returns the foot of the code."""
    y = D.heading(fig, "e", src.words(
        "a whole list of {cost.strings} gene ids\nagainst {cost.releases} releases: {cost.seconds} seconds\non one "
        "core", bare="a whole list against every release,\nin seconds on one core"), left, top)
    y = D.note(fig, "timed with no release given", left + 0.16, y - 0.01)
    x0, w = left + 0.16, right - left - 0.16
    words_pitch, code_pitch, gap = 0.082, 0.094, 0.02
    box_h = len(CODE) * words_pitch + sum(len(code) for _, code in CODE) * code_pitch + (len(CODE) - 1) * gap + 0.06
    code_top = y - 0.05
    ax = blank(fig, x0, code_top - box_h, w, box_h, xlim=(0, w), ylim=(0, box_h))
    ax.add_patch(Rectangle((0, 0), w, box_h, facecolor=style.BAND, edgecolor="none", zorder=0))
    yy = box_h - 0.05
    for words, code in CODE:
        ax.text(0.05, yy, words, fontsize=style.SIZE["small"], color=style.SECONDARY, ha="left", va="center")
        yy -= words_pitch
        for text in code:
            ax.text(0.05, yy, text, fontsize=style.SIZE["tick"], color=style.INK, ha="left", va="center",
                    fontweight="bold")
            yy -= code_pitch
        yy -= gap
    return code_top - box_h


# ---- the key of the sheet's marks -------------------------------------------------------------------------------

def marks_key(fig, bottom: float) -> float:
    """The key of the marks every panel of the sheet draws, in two lines across the sheet with their foot at
    `bottom` (inches): the routes (the usual route's open diamond, the careful route's filled square, the open
    triangle of a join by gene id, IDTrack's circle filled where it reads the list at its date and open where it was
    given no release) and the outcomes (the right gene, a tie that holds it, another gene, lost, the end of the
    record, not run). Returns the height of its top."""
    pitch = style.LEAD["note"] + 0.012
    h = 2 * pitch
    ax = blank(fig, 0.0, bottom, style.WIDTH, h, xlim=(0, style.WIDTH), ylim=(0, h))
    size = style.SIZE["note"]

    def line(y: float, entries) -> None:
        x = LEFT + 0.16
        for draw_mark, text, room in entries:
            draw_mark(x, y)
            t = ax.text(x + room, y, text, fontsize=size, ha="left", va="center", color=style.INK)
            x += room + D.text_width(t) + 0.17

    def ends(a: float, b: float) -> None:
        D.knot(ax, "retirement", a - 0.01, b, size=6.0)
        D.knot(ax, "none", a + 0.04, b, size=4.8)

    def dash(a: float, b: float) -> None:
        ax.plot([a - 0.03, a + 0.03], [b, b], color=style.SECONDARY, linewidth=0.8, solid_capstyle="butt")

    line(h - pitch / 2, (
        (lambda a, b: D.mark(ax, a, b, "usual", False, 3.6), "the usual route", 0.075),
        (lambda a, b: D.mark(ax, a, b, "careful", True, 3.6), "the careful route", 0.075),
        (lambda a, b: D.mark(ax, a, b, "other", False, 3.8), "a join by gene id", 0.075),
        (lambda a, b: D.mark(ax, a, b, "idtrack", True, 3.6), "IDTrack, at the list’s date", 0.075),
        (lambda a, b: D.mark(ax, a, b, "idtrack", False, 3.6), "IDTrack, given no release", 0.075)))
    line(pitch / 2, (
        (lambda a, b: D.verdict(ax, "right", a, b, size=4.8), "the right gene", 0.075),
        (lambda a, b: tie(ax, a, b, size=4.8), "a tie that holds it", 0.075),
        (lambda a, b: D.verdict(ax, "another", a, b, size=4.8), "another gene", 0.075),
        (lambda a, b: D.verdict(ax, "lost", a, b, size=4.8), "lost: no gene", 0.075),
        (ends, "the record ends", 0.11),
        (dash, "not run", 0.075)))
    return bottom + h


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand from the top down (inches from the sheet's lower left corner): the
    overview across the sheet; under it a left column (b over d) and a right column (c over e); the key of the
    sheet's marks across its foot."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    under_a = overview(fig, src, top=HEIGHT - style.MARGIN - 0.01)
    split = 3.3
    top = under_a - 0.06
    foot = marks_key(fig, bottom=style.MARGIN) + 0.03
    # the panels are drawn in the order of their letters, so that a reader of the PDF's text meets them so
    b_foot = instance(fig, src, top=top, left=LEFT, right=split)
    c_foot = dates(fig, src, top=top, left=split + 0.04, right=RIGHT)
    who_reads(fig, src, top=b_foot - 0.05, bottom=foot, left=LEFT, right=split)
    one_call(fig, src, top=c_foot - 0.03, bottom=foot, left=split + 0.04, right=RIGHT)
    return fig
