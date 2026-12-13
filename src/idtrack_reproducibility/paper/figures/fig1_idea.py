"""Figure 1 of the paper: IDTrack dates a gene list from its own identifiers and reads each identifier where and when
it was written, from one graph of every Ensembl release since 2007 and every database Ensembl attached to its genes.

Five panels on one sheet, the overview over two rows of two:

- a, the overview: two pages of one public series as deposited, joined by name; the shelf of releases with the
  releases each page is dated to drawn out of it and each list dating itself under it; the rows followed on their
  lanes to the release asked (one gene under two names, one name on two genes, a new id under the same name, an id
  that ends, an identifier of another database); the open record of the first answer, with the three things a call
  returns (`overview`, `illustration`; the stored cases of `paper.cases`);
- b, the opening example: one named gene under its two names and as one gene id, the fifty largest differences
  between the two samples by two measures and by gene id, and the two lists joined by gene id, by name and read by
  one call from the names alone (`instance`);
- c, a list dates itself: one deposit's identifiers not found at each release, and what the dating was checked
  against (`dates`);
- d, who reads which case: seven stored cases, one of each kind, under the usual route, the careful route and one
  call, with what the careful route is for each (`who_reads`);
- e, one call: the call as written, what goes in and what comes out, and what reading a whole list costs
  (`one_call`).

Each panel is a function that takes the figure, the sources and its place in inches; `draw` places them. Every
identifier, name, release and count drawn is read from the stored cases or the published tables (`paper.sources`);
every number printed is a stated key read through the registry.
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

__all__ = ["HEADLINE", "HEIGHT", "PUBLISHED_ONLY", "dates", "draw", "illustration", "instance", "one_call",
           "overview", "who_reads"]

HEIGHT = 6.30
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
HEADLINE = ("IDTrack dates a gene list from its own identifiers and reads each identifier where and when it was "
            "written, from one graph of every Ensembl release since 2007 and every database Ensembl attached to its "
            "genes.")
PUBLISHED_ONLY = True
"""Every value and table the figure reads is published in the repository: it draws whole without the data root, so
it shows nothing awaited."""
LEFT = style.MARGIN
RECORDS = "results/experiments/survey/records/"
INSTANCE = RECORDS + "census/instance_GSE139249.json"
"""The survey's record of the opening example: the two samples' molecules under each name (panel b)."""
UNDATED = "results/experiments/recount/undated_call/{label}.tsv"
"""The cost of one call without a release (panel e)."""
EXAMPLES = "results/experiments/uc_lists/derived/scores/{label}/examples.tsv"
LNCRNA = "results/experiments/uc_lncrna/scores/{label}/cases.tsv"
CROSSMODAL = "results/experiments/crossmodal/scores/{label}/cases.tsv"
"""The case tables panel d reads its rows from, each by the table's own rule and rank."""


def _label(path: str) -> str:
    return path.replace("{label}", sources.LABEL)


def _width(fig, artist) -> float:
    """The width of a drawn text in inches."""
    return artist.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi


def tie(ax, x: float, y0: float, y1: float, size: float = 5.6, z: float = 7) -> None:
    """The mark of a tie, the answer that names several genes: their squares at (x, y0) and (x, y1), joined by a
    line in ink. The same mark stands for a tie in every panel of the figure."""
    ax.plot([x, x], [y0, y1], color=style.INK, linewidth=0.9, zorder=z - 0.5, solid_capstyle="butt")
    for y in (y0, y1):
        D.knot(ax, "answer", x, y, size=size, z=z)


# ---- a: the overview ---------------------------------------------------------------------------------------------

GEOMETRY = {"key": 0.045, "guides": 0.185, "pitch": 0.1, "single": 0.13, "crossing": 0.17, "group_gap": 0.014,
            "strip": 0.068, "strip_gap": 0.02, "years": 0.1, "volume": 0.25, "lift": 0.045, "stamps": 0.16,
            "row": 0.062, "head": 0.115}
"""The overview's measures (inches): the key's height, the foot of the lowest lane (the guides' words and the key
under it), the lanes' pitch, the room of a group of one lane and of an identifier of another database, the room
between two groups of lanes, the height of a row of the dating strip and the room between its rows, the room of the
years under the shelf, a volume's height and the lift of a volume drawn out, the room of the stamps between the
shelf and the pages, a page's row and its head."""
SHELF_X = (0.88, 3.88)
"""The shelf's left and right ends on the sheet (inches)."""
PAGE = {"width": 1.25, "gap": 0.4, "left": 0.04, "split": 0.725}
"""The pages' measures (inches): a page's width, the room of the join between two pages, the first page's left
edge, where a row's name begins."""
STEPS = ("date each list", "read each row there", "follow its gene", "answer, with what it rests on")
"""The method's four steps, as the overview numbers them."""
GUIDES = ("an identifier history: one database through its releases",
          "a conversion table: two databases at one release")
"""The two faint guides of the overview: what exists, along one lane and along one column of the shelf."""
RETURNS = ("a path", "a tie", "nothing")
"""The three things a call returns, as the open record letters them."""


def _event_words(ax, text: str, x: float, y: float, ha: str = "left") -> None:
    ax.text(x, y, text, fontsize=style.SIZE["tick"], color=style.SECONDARY, ha=ha, va="center", zorder=8,
            bbox={"facecolor": style.PAPER, "edgecolor": "none", "pad": 0.4})


def _follow_tie(ax, at: P.Columns, read: dict, lanes: dict, x_end: float) -> list[str]:
    """A row whose reading is a tie: the ring and the green entry of its name (`panels.follow` draws them), then
    Ensembl's record along its own lane to the release asked, a tick at each new version, and where a step names a
    further gene (the gene that holds its transcripts), a passage of the record into that gene's lane at the
    release asked. Returns the gene ids of the tie, in the order of the lanes."""
    gene, x = read["gene"], at(read["read_at"])
    y = lanes[gene]
    D.ribbon(ax, [x, x_end], [y, y], "record", "path", z=4)
    others = []
    for step in read["steps"]:
        reason = W.step_reason(step["reason"])
        if reason == "new_version":
            D.knot(ax, "version", at.step(step["new_release"]), y, size=6.6, z=6)
        elif step["kind"] != "entry" and P.base_id(step["to"]) != gene and P.base_id(step["to"]) in lanes:
            others.append(P.base_id(step["to"]))
    for other in others:
        x0 = at(read["to_release"] - 2)
        D.bend(ax, x0, y, x_end - 0.02, lanes[other], "record", "path", z=4.3)
    return [gene] + others


def illustration(ax, c: dict, src: Sources) -> float:
    """The overview, on a blank axis in inches: two pages of gene lists as they were deposited, joined by name; the
    shelf of Ensembl's releases with the releases each page is dated to drawn out of it; under the shelf each list
    dating itself; under that the lanes of the genes whose rows are followed, each group one thing that happens to
    a row on its way to the release asked, with an identifier of another database among them; two faint guides,
    one along that identifier's lane and one down the column of the release it is read at, for what exists (an
    identifier history; a conversion table); and the open record of the first answer with the three things a call
    returns. Every identifier, name, release, year and count is read from the stored cases (`paper.cases`) or the
    registry. Returns the height the drawing takes."""
    g = GEOMETRY
    page, rows = c["page"], c["page"]["rows"]
    older, newer = page["lists"]
    first, last = c["shelf"]
    years = {int(r): ym[0] for r, ym in c["years"].items()}
    assemblies = {int(r): name for r, name in c["assemblies"].items()}
    threads = c["threads"]
    groups = list(c["groups"])
    crossings = c["crossings"]

    # ---- the heights, from the foot up
    slots = [max(len(grp["lanes"]) * g["pitch"], g["single"]) for grp in groups] + [g["crossing"]] * len(crossings)
    lanes_top = g["guides"] + sum(slots) + g["group_gap"] * (len(slots) - 1)
    strip_bases = [lanes_top + 0.05 + g["strip"] + g["strip_gap"], lanes_top + 0.05]
    board = strip_bases[0] + g["strip"] + g["years"]
    foot = board + g["volume"] + g["lift"] + g["stamps"]
    page_h = g["head"] + len(rows) * g["row"] + 0.04
    height = foot + page_h + 0.005

    # ---- the shelf
    lift = {r: g["lift"] for lst in (older, newer) for r in range(lst["low"], lst["high"] + 1)}
    at = P.Columns(D.shelf(ax, SHELF_X[0], SHELF_X[1], board, first, last, years, assemblies, height=g["volume"],
                           raised=lift, asked=last))
    x_end = at.end(last)
    for release, x in at.plates.items():
        for name, side, ha in ((assemblies[release - 1], -1, "right"), (assemblies[release], 1, "left")):
            ax.text(x + side * 0.05, board + g["volume"] + 0.045, name, fontsize=style.SIZE["small"], ha=ha,
                    va="center", color=style.SECONDARY)
        ax.plot([x, x], [g["guides"] - 0.03, board - 0.03], color=style.HANDOFF, linewidth=style.LINE,
                dashes=(2.0, 1.6), zorder=1.5)  # the seam: one change of assembly across everything under it
    ax.text(SHELF_X[0] - 0.17, board + 0.1, "when: Ensembl’s\nreleases, each\nan edition of\nthe catalog",
            linespacing=1.1, fontsize=style.SIZE["tick"], ha="right", va="center", color=style.INK)
    ax.text(x_end + 0.07, board + 0.13, f"the release asked:\n{last}, {years[last]}", fontsize=style.SIZE["tick"],
            ha="left", va="center", color=style.INK, linespacing=1.1)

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
                       split=PAGE["split"], grounds=grounds, framed=[row_of[page["gene"]]], bold=differ)
    xa, xb = x1 + width + 0.03, x2 - 0.03
    ax.text((xa + xb) / 2, ys[0] + g["row"] * 0.62, "by name", fontsize=style.SIZE["note"], ha="center",
            va="bottom", color=style.INK, fontweight="bold", zorder=6)
    D.join(ax, xa, xb, ys, [r["by_name"] for r in rows], [row_of.get(r["name_goes_to"]) for r in rows])

    # ---- each page is dated: the stamp, the volumes drawn out, and under the shelf the list dating itself
    xs = [at(r) for r in range(first, last + 1)]
    counted = [v for lst in (older, newer) for v in lst["not_found"].values() if v]
    for k, (lst, shift) in enumerate(((older, 0.12), (newer, 0.26))):
        span = f"{lst['low']}–{lst['high']}" if lst["high"] > lst["low"] else str(lst["low"])
        a_year, b_year = years[lst["low"]], years[lst["high"]]
        when = f"{a_year}–{str(b_year)[2:]}" if a_year != b_year else str(b_year)
        target = (at(lst["low"]) + at(lst["high"])) / 2
        D.stamp(ax, target + shift, foot - 0.072, f"release {span}", when, width=0.7, height=0.15, angle=-4)
        if k == 0:
            D.numeral(ax, target + shift - 0.35, foot - 0.03, 1, dx=-3.0)
        D.dating_strip(ax, xs, [lst["not_found"][str(r)] for r in range(first, last + 1)], strip_bases[k],
                       g["strip"], max(counted), 0.62 * at.centre[0], least=min(counted), ring=4.0)
        ax.text(SHELF_X[0] - 0.09, strip_bases[k] + g["strip"] / 2, f"list {k + 1}", fontsize=style.SIZE["tick"],
                ha="right", va="center", color=style.INK)
        ax.text(x_end + 0.07, strip_bases[k] + g["strip"] / 2, f"0 of {D.count(lst['ids'])} at {span}",
                fontsize=style.SIZE["tick"], ha="left", va="center", color=style.INK)
    ax.text(SHELF_X[0] - 0.42, strip_bases[1] + g["strip"] + g["strip_gap"] / 2, "ids not\nfound\n(log)",
            fontsize=style.SIZE["small"], ha="right", va="center", color=style.SECONDARY, linespacing=1.02)

    # ---- the lanes: one gene id each, the rows followed on them, and what each passes
    y = lanes_top
    lanes: dict[str, float] = {}
    label_x = SHELF_X[0] - 0.09
    answers: list[tuple[float, str | None, str | None]] = []
    ties: list[tuple[float, float]] = []
    drawn: set = set()
    lead_y = None
    counts = {"two_names": "{fig1.a.whole.two_names}", "two_genes": "{fig1.a.whole.two_genes}",
              "by_name": "{fig1.a.kind.inferred}", "ends": "{fig1.a.kind.none}"}
    for k, (grp, slot) in enumerate(zip(groups, slots)):
        n = len(grp["lanes"])
        top_lane = y - (slot - (n - 1) * g["pitch"]) / 2 - (0.02 if n == 1 and k > 0 else 0.0)
        for i, gene in enumerate(grp["lanes"]):
            lanes[gene] = top_lane - i * g["pitch"]
        middle = top_lane - (n - 1) * g["pitch"] / 2
        ax.text(label_x, middle + 0.038, grp["words"], fontsize=style.SIZE["note"], ha="right", va="center",
                color=style.INK)
        unit = {"two_genes": "names"}.get(grp["kind"], "rows")
        ax.text(label_x, middle - 0.045, src.words(f"{counts[grp['kind']]} {unit}", bare=unit),
                fontsize=style.SIZE["small"], ha="right", va="center", color=style.SECONDARY)
        for gene in grp["lanes"]:
            P.lane_of(ax, at, threads[gene], lanes[gene], first, last)
        ended: dict[str, str | None] = {}
        tied: list[str] = []
        for read in grp["reads"]:
            end = P.follow(ax, at, read, lanes, lead=k == 0, drawn=drawn)
            if read["status"] == "tie":
                tied = _follow_tie(ax, at, read, lanes, x_end)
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
            ties.append((lanes[tied[0]], lanes[tied[-1]]))
        # the names at the rings, and the words of what happens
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
        if grp["kind"] == "two_genes":  # the name passes from the one gene to the other
            one, other = grp["lanes"][0], grp["lanes"][1]
            moved = [b_ + 1 for nm, a_, b_ in threads[one]["names"] if nm == grp["reads"][0]["name"]][0]
            x = at.step(moved)
            a_, b_ = (x - 0.12, lanes[one] - 0.028), (x - 0.02, lanes[other] + 0.04)
            ax.plot([a_[0], b_[0]], [a_[1], b_[1]], color=style.EVENT, linewidth=1.3, zorder=6,
                    solid_capstyle="butt")
            angle = math.degrees(math.atan2(b_[1] - a_[1], b_[0] - a_[0]))
            D._arrow_head(ax, D._points(ax, b_[0] + 0.014, b_[1] - 0.008), 0, 0, angle, style.EVENT, 4.2, 7)
            _event_words(ax, "passes to another gene", x - 0.1, lanes[other], ha="right")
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
        ly = y - g["crossing"] + 0.045
        lanes[gene] = ly
        x = at(cross["read_at"])
        guide = (ly, x)
        ax.text(label_x, ly + 0.052, cross["words"], fontsize=style.SIZE["note"], ha="right", va="center",
                color=style.INK)
        ax.text(label_x, ly - 0.03, src.words("{fig1.a.crossing.kind} such", bare="such"),
                fontsize=style.SIZE["small"], ha="right", va="center", color=style.SECONDARY)
        P.lane_of(ax, at, threads[gene], ly, first, last)
        tag_y = ly + 0.088
        # the identifier's own life: attached to the gene at these releases, in no table of the release asked
        ax.plot([at(first) - at.half, x], [tag_y, tag_y], color=style.EXTERNAL, linewidth=0.7, zorder=3,
                solid_capstyle="butt")
        D.ribbon(ax, [x, x], [ly + 0.012, tag_y], "inferred", "lane", z=5)
        D.knot(ax, "answer_external", x, tag_y, size=5.2, z=8)
        D.knot(ax, "read", x, ly, size=6.0, z=9)
        levels = [s for s in cross["steps"] if s["reason"] == "entry"]
        database = "UniProt" if "niprot" in cross["database"] else cross["database"]
        label = ax.text(x - 0.07, tag_y + 0.002, f"{database} {cross['identifier']}", fontsize=style.SIZE["tick"],
                        ha="right", va="center", color=style.INK, zorder=8,
                        bbox={"facecolor": style.PAPER, "edgecolor": "none", "pad": 0.5})
        _event_words(ax, f"attached {cross['first_release']}–{cross['last_release']}, in no table of {last}",
                     x - 0.07 - _width(ax.figure, label) - 0.05, tag_y, ha="right")
        _event_words(ax, "through its " + ("protein and transcript" if len(levels) == 3 else "record"),
                     x + 0.07, tag_y)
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
        guide_y = ly - 0.083
        ax.add_patch(Rectangle((at(first) - at.half, ly - 0.034), x_end - at(first) + at.half, 0.068,
                               facecolor=style.TINTS["grey"], edgecolor="none", zorder=0.5))
        ax.add_patch(Rectangle((x - at.half, guide_y - 0.035), 2 * at.half, board - 0.03 - guide_y + 0.035,
                               facecolor=style.TINTS["grey"], edgecolor="none", zorder=0.5))
        ax.text(at(first) - at.half, guide_y, GUIDES[0], fontsize=style.SIZE["small"], ha="left",
                va="center", color=style.SECONDARY, fontstyle="italic")
        ax.text(x + at.half + 0.04, guide_y, GUIDES[1], fontsize=style.SIZE["small"], ha="left",
                va="center", color=style.SECONDARY, fontstyle="italic")

    # ---- where each list reads its lanes: a hairline from its volumes down to the lowest lane it reads
    for lst, k in ((older, 0), (newer, 1)):
        read_ys = [lanes[r["gene"]] for grp in groups for r in grp["reads"] if r["list"] == k]
        x = at(lst["read_at"])
        ax.plot([x, x], [min(read_ys), board - 0.03], color=style.SECONDARY, linewidth=style.LINE,
                dashes=(1.0, 1.6), zorder=1.6)

    # ---- the answers at the release asked, the ties joined, and the open record of the first
    for ly, name, gene in answers:
        D.answer(ax, x_end, ly, name, gene)
    for y0, y1 in ties:
        tie(ax, x_end, y0, y1, size=6.4)
    rec = c["record"]
    bx = x2 + width + 0.1
    bw = style.WIDTH - bx - 0.06
    cx, top = D.open_volume(ax, bx, foot - 0.12, bw, page_h + 0.1)
    lx, ly = bx + 0.045, top - 0.03
    name_then = [nm for nm, a_, b_ in threads[P.base_id(rec["gene"])]["names"] if a_ <= rec["read_at"] <= b_][0]
    until = [b_ for nm, a_, b_ in threads[P.base_id(rec["gene"])]["names"] if nm == name_then][0]
    ax.text(lx, ly, f"release {rec['release']} · {years[rec['release']]}", fontsize=style.SIZE["small"],
            color=style.SECONDARY, ha="left", va="top", zorder=5)
    ax.text(lx, ly - 0.08, rec["name"], fontsize=style.SIZE["title"] + 1.0, fontweight="bold", color=style.INK,
            ha="left", va="top", zorder=5)
    ax.text(lx, ly - 0.205, f"{name_then} until release {until}", fontsize=style.SIZE["small"], color=style.INK,
            ha="left", va="top", zorder=5)
    rx = cx + 0.05
    # what a call returns, lettered with its marks: this answer is the first
    _returns(ax, rx, ly - 0.035, bx + bw - 0.04)
    # what this answer rests on, drawn as the ribbons themselves
    ax.text(rx, ly - 0.085, "this path rests on", fontsize=style.SIZE["small"], color=style.SECONDARY, ha="left",
            va="top", zorder=5)
    for k, (rests, words) in enumerate((("inferred", f"the name {rec['asked']}"), ("record", "Ensembl’s record"))):
        yy = ly - 0.19 - k * 0.08
        D.ribbon(ax, [rx, rx + 0.16], [yy, yy], rests, "path", z=5)
        if rests == "record":
            D.knot(ax, "version", rx + 0.08, yy, size=6.2, z=7)
        else:
            for px in (rx, rx + 0.16):
                D.knot(ax, "inferred", px, yy, size=4.0, z=7)
        ax.text(rx + 0.21, yy, words, fontsize=style.SIZE["tick"], color=style.INK, ha="left", va="center",
                zorder=5)
    # what and where: the gene, a transcript and a protein of it, in Ensembl (the left page) and in another
    # database (the right page); one line for each: the level, then its identifier
    grid_y = ly - 0.34
    ids_x = cx - 0.04 - 0.615
    for x_, text in ((lx, "what"), (ids_x, "where: Ensembl"), (rx, "where: another database")):
        ax.text(x_, grid_y, text, fontsize=style.SIZE["small"], color=style.MUTED, ha="left",
                va="center_baseline", zorder=5, fontstyle="italic")
    ax.plot([lx, cx - 0.04], [grid_y - 0.04] * 2, color=style.HAIRLINE, linewidth=0.4, zorder=5)
    ax.plot([rx, bx + bw - 0.045], [grid_y - 0.04] * 2, color=style.HAIRLINE, linewidth=0.4, zorder=5)
    for k, level in enumerate(rec["levels"]):
        yy = grid_y - 0.088 - k * 0.08
        ax.text(lx, yy, level["level"], fontsize=style.SIZE["small"], color=style.SECONDARY, ha="left",
                va="center_baseline", zorder=5)
        ax.text(ids_x, yy, P.base_id(level["ensembl"]) if level["ensembl"] else D.NOT_JUDGED,
                fontsize=style.SIZE["small"], color=style.INK, ha="left", va="center_baseline", zorder=5)
        if level["ids"]:
            D.knot(ax, "answer_external", rx + 0.03, yy + 0.014, size=4.4)
            ax.text(rx + 0.085, yy, f"{level['database']} {level['ids'][0]}", fontsize=style.SIZE["tick"],
                    color=style.INK, ha="left", va="center_baseline", zorder=5)
    arrow_x = style.WIDTH - 0.11
    ax.annotate("", (arrow_x, foot - 0.16), (arrow_x, lead_y + 0.07),
                arrowprops={"arrowstyle": "-|>", "color": style.INK, "lw": style.LINE, "mutation_scale": 5,
                            "shrinkA": 0, "shrinkB": 0}, zorder=5)

    # ---- the four steps, standing on the things they name
    D.numeral(ax, at(older["read_at"]) + 0.14, lead_y, 2)
    D.numeral(ax, at(103), lead_y, 3)
    D.numeral(ax, arrow_x, board + 0.02, 4)
    D.carried_key(ax, 0.07, g["key"],
                  (("record", "Ensembl’s record"), ("inferred", "a name, another database’s id"),
                   ("another", "another gene"), ("assembly", "a change of assembly")),
                  (0.0, 1.2, 1.63, 0.95))
    return height


def _returns(ax, x: float, y: float, right: float) -> None:
    """What a call returns, in one line on the open record from (x, y) to `right`: a path (the square of an
    answer), a tie (`tie`), nothing (the dashed open square), each with its mark as the lanes draw it."""
    fig = ax.figure
    marks = []
    at = x
    for k, words in enumerate(RETURNS):
        mark_x = at + 0.022
        marks.append(mark_x)
        text = ax.text(mark_x + 0.038, y, words, fontsize=style.SIZE["small"], color=style.INK, ha="left",
                       va="center", zorder=6, fontweight="bold" if k == 0 else "normal")
        at = mark_x + 0.038 + _width(fig, text) + 0.035
    if at - 0.035 > right:
        raise ValueError("what a call returns does not fit on the open record")
    D.knot(ax, "answer", marks[0], y, size=4.4, z=7)
    tie(ax, marks[1], y - 0.022, y + 0.022, size=3.4)
    D.knot(ax, "none", marks[2], y, size=4.6, z=7)


def overview(fig, src: Sources, top: float, bottom: float) -> None:
    """The overview, on the two samples of panel b: no title; its sub-heading is the four steps the drawing numbers,
    and under it the series, labelled as the chosen example it is (`illustration`)."""
    cases = C.load("fig1")
    style.letter(fig, "a", LEFT, top + 0.012)
    y = D.note(fig, "    ".join(f"{k + 1} {text}" for k, text in enumerate(STEPS)), LEFT + 0.16, top + 0.008,
               size="tick", color=style.INK)
    series = cases["page"]["series"] if cases else "one series"
    y = D.note(fig, src.words(f"series {series}, a chosen example: one of {{survey.mixed_series_count}} series whose "
                              "samples were counted at different releases",
                              bare=f"series {series}, a chosen example"), LEFT + 0.16, y + 0.004)
    ax = blank(fig, 0.0, bottom, style.WIDTH, y - bottom, xlim=(0, style.WIDTH), ylim=(0, y - bottom))
    if cases is None:
        D.awaiting(ax, "the cases of the illustration (idtrack-repro paper cases)", frame=False)
        return
    needs = illustration(ax, cases, src)
    if needs > y - bottom + 1e-6:
        raise ValueError(f"the overview needs {needs:.2f} in and has {y - bottom:.2f}")


# ---- b: the opening example -----------------------------------------------------------------------------------


def _slope(ax, x0: float, x1: float, base: float, tall: float, older: float, newer: float, names: tuple[str, str],
           texts: tuple[str, str]) -> None:
    """One gene's molecules in the two samples, on a blank axis in inches, on a linear scale from zero (`base`) to
    `tall` above it for the larger count: under its older name (in the older sample only), under its newer name (in
    the newer sample only) and as one gene id. A name absent from a sample is an open mark on the foot, without a
    numeral; the gene id's line is the level one, in ink, its two counts beside its ends. Each line is a join's
    reading, so each end is the usual route's mark."""
    most = max(older, newer)

    def h(v: float) -> float:
        return base + tall * v / most

    ax.plot([x0 - 0.06, x1 + 0.06], [base, base], color=style.SECONDARY, linewidth=style.LINE, zorder=1)
    ax.text(x0 - 0.08, base, "0", fontsize=style.SIZE["small"], color=style.SECONDARY, ha="right", va="center")
    for x, words in ((x0, "older"), (x1, "newer")):
        ax.text(x, base - 0.035, words, fontsize=style.SIZE["small"], color=style.SECONDARY, ha="center", va="top")
    for (a, b), words, (lx, ha) in (((older, 0.0), names[0], (0.3, "right")),
                                    ((0.0, newer), names[1], (0.7, "left"))):
        ax.plot([x0, x1], [h(a), h(b)], color=style.MUTED, linewidth=style.THREAD["focus"], zorder=2,
                solid_capstyle="round")
        for x, v in ((x0, a), (x1, b)):
            D.mark(ax, x, h(v), "usual", v > 0, 3.4, color=style.MUTED)
        at = x0 + lx * (x1 - x0)
        ax.text(at + (-0.02 if ha == "right" else 0.02), h(a + (b - a) * lx) - 0.01, words,
                fontsize=style.SIZE["small"], color=style.SECONDARY, ha=ha, va="top")
    ax.plot([x0, x1], [h(older), h(newer)], color=style.INK, linewidth=style.THREAD["path"], zorder=3,
            solid_capstyle="round")
    for x, v in ((x0, older), (x1, newer)):
        D.mark(ax, x, h(v), "usual", True, 3.6, color=style.INK)
    ax.text(x0 - 0.05, h(older), texts[0], fontsize=style.SIZE["small"], fontweight="bold", color=style.INK,
            ha="right", va="center")
    ax.text(x1 + 0.05, h(newer), texts[1], fontsize=style.SIZE["small"], fontweight="bold", color=style.INK,
            ha="left", va="center")
    ax.text((x0 + x1) / 2, h((older + newer) / 2) + 0.025, "one gene id", fontsize=style.SIZE["small"],
            color=style.INK, ha="center", va="bottom")


def _ranks(ax, x: float, y: float, kinds: list[str], pitch: float, size: float) -> float:
    """One row of a unit chart in rank order from (x, y): one square per name of a ranking, the largest first, in
    the hue or grey of `kinds` ("another": orange; "grey"; "light"). Returns the row's right end."""
    face = {"another": style.EVENT, "grey": style.MUTED, "light": style.SPINES[1]}
    for k, kind in enumerate(kinds):
        ax.add_patch(Rectangle((x + k * pitch, y - size / 2), size, size, facecolor=face[kind], edgecolor="none",
                               zorder=3))
    return x + (len(kinds) - 1) * pitch + size


def instance(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The opening example, from the survey's record of its two samples: left, the named gene's molecules under its
    two names and as one gene id (`_slope`); right, the fifty largest differences between the samples joined by
    name, one square per name in rank order, by fold and by molecules per million (orange: one gene under two names),
    and the fifty by fold joined by gene id (grey: the difference remains); under both, the rows of the older list
    that meet a row of the newer one by gene id and by name (orange: another gene's row), and the rows one call
    reads from the names alone on the open half."""
    y = D.heading(fig, "b", src.words(
        "joined by name, {uc_lists.instance_same_gene} of the {uc_lists.instance_top} largest\ndifferences between "
        "two samples are one gene\nunder two names",
        bare="joined by name, most of the largest differences\nbetween two samples are one gene under two names"),
        left, top)
    c = C.load("fig1")
    try:
        record = src.json(INSTANCE)
    except sources.Awaited as e:
        D.awaiting(blank(fig, left, bottom, right - left, y - bottom), e.what)
        return
    least = record["min_molecules_for_log2_ratio"]
    y = D.note(fig, "one public series, chosen as an example; two samples of different\ndonors; names with at "
                    f"least {least} molecules in one sample", left + 0.16, y - 0.012)
    fold = record["measures"]["log2_ratio"]["top"]
    absolute = record["measures"]["per_million_difference"]["top"]
    first = [(n, r) for n, r in fold.items() if r["rank"] == 1][0]
    new_name, old_name = first[0], first[1]["other_names"][0]
    panel_top = y - 0.03
    # the slope, left: the named gene under two names and as one gene id
    sl = blank(fig, left, panel_top - 0.54, 1.12, 0.54, xlim=(0, 1.12), ylim=(0, 0.54))
    sl.text(0.16, 0.535, "molecules", fontsize=style.SIZE["small"], color=style.SECONDARY, ha="left",
            va="top")
    _slope(sl, 0.47, 0.83, 0.1, 0.28, fold[old_name]["molecules"]["older"], fold[new_name]["molecules"]["newer"],
           (old_name, new_name), (src.words("{uc_lists.instance_old_name_molecules}"),
                                  src.words("{uc_lists.instance_new_name_molecules}")))
    # the units, right: three rankings of fifty, in rank order
    ux = left + 1.14
    ax = blank(fig, ux, panel_top - 0.54, right - ux, 0.54, xlim=(0, right - ux), ylim=(0, 0.54))
    ax.text(0.0, 0.535, src.words("the {uc_lists.instance_top} largest differences, rank 1 first"),
            fontsize=style.SIZE["small"], color=style.SECONDARY, ha="left", va="top")
    by_rank = lambda top_: [r for _, r in sorted(top_.items(), key=lambda kv: kv[1]["rank"])]  # noqa: E731
    rows_ = (("{uc_lists.instance_same_gene}", "one gene, two names, ranked by fold",
              [("another" if r["one_gene_two_names"] else "grey") for r in by_rank(fold)]),
             ("{uc_lists.instance_same_gene_absolute}", "the same, by molecules per million",
              [("another" if r["one_gene_two_names"] else "grey") for r in by_rank(absolute)]),
             ("{uc_lists.instance_remain_by_id}", "of those by fold remain, joined by gene id",
              [("grey" if r["remains_by_id"] else "light") for r in by_rank(fold)]))
    pitch, size = 0.0262, 0.0185
    yy = 0.415
    for key, words, kinds in rows_:
        number = ax.text(0.0, yy, src.words(key), fontsize=style.SIZE["tick"], fontweight="bold", color=style.INK,
                         ha="left", va="center")
        ax.text(_width(fig, number) + 0.035, yy, words, fontsize=style.SIZE["small"], color=style.INK, ha="left",
                va="center")
        _ranks(ax, 0.0, yy - 0.062, kinds, pitch, size)
        yy -= 0.15
    # under both: the rows of the older list, joined three ways
    if c is None:
        return
    page = c["page"]
    whole, n_older = page["whole"], page["lists"][0]["rows"]
    alone = record["idtrack_names_only"]
    judged = alone["judged_units"]
    own = alone["rows_older_to_newer"]["meet_same_gene"]
    another = alone["rows_older_to_newer"]["meet_on_another_genes_row"]
    rows_top = panel_top - 0.62
    rows_ax = place(fig, left + 1.12, bottom + 0.2, 0.56, rows_top - bottom - 0.2)
    D.rows(rows_ax, [
        D.Row("joined by gene id", "usual", whole["shared_ids"] / n_older, dated=False,
              text=src.words("{survey.instance_id_met}"), harm_text="none"),
        D.Row("joined by name", "usual", whole["by_name"]["right"] / n_older, dated=False,
              harm=whole["by_name"]["another_row_of_the_older_list"] / n_older,
              text=src.words("{survey.instance_name_met}"), harm_text=src.words("{survey.instance_name_another}")),
        D.Row("one call", "idtrack", own / judged, dated=True, bold=True, rests="record", harm=another / judged,
              text=src.words("{uc_lists.instance_names_alone_own_rows}"),
              harm_text=src.words("{uc_lists.instance_names_alone_another}"))],
        limits=(0, 1),
        columns={"value": (28, "rows met"), "harm": (56, "other gene")},
        label_width=0.96 * 72, axis=False)
    note = src.words("rows met: of the older list’s {survey.instance_rows}; one call "
                     "reads the names alone on the open half: {uc_lists.instance_names_alone_own_rows} of "
                     "{uc_lists.instance_names_alone_rows}, where the names pair "
                     "{uc_lists.instance_names_alone_name_rows}")
    lines = _wrap(fig, note, right - left - 0.18, style.SIZE["small"])
    if len(lines) > 2:
        raise ValueError(f"the note under panel b's rows takes {len(lines)} lines")
    D.note(fig, "\n".join(lines), left + 0.16, bottom + 0.005 + len(lines) * style.LEAD["small"], size="small")


# ---- c: a list dates itself -------------------------------------------------------------------------------------

FIRST, LAST = 74, 116
"""The releases panel c's strip shows."""


def _floor(n: int) -> float:
    """The height of a count on the panel's scale: its common logarithm, and a floor under 1 for no identifier."""
    return math.log10(n) if n > 0 else -0.8


def dates(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """One deposit's list against every release: how many of its identifiers are not found at each (gene ids in
    ink, names in the hue of names), on a logarithmic axis with a floor for none under a drawn break, on the shelf
    strip with the release its identifiers tell drawn out in ink and the release its deposit states drawn out open;
    under it what the dating was checked against, in three rows."""
    y = D.heading(fig, "c", src.words(
        "a whole list tells its own date: all {fig1.dates.ids} gene ids\nof one deposit exist at release "
        "{survey.case_best}, {survey.case_fewer} fewer\nat the stated {fig1.dates.stated}",
        bare="a whole list tells its own date: its gene ids\nall exist at one release"), left, top)
    note = src.words("one mouse series; below, agreement with stated releases, not an accuracy; in one series in "
                     "{survey.contradicted_in_word} a list contradicts them (Fig. 2e)",
                     bare="one mouse series; below, agreement with stated releases, not an accuracy")
    lines = _wrap(fig, note, right - left - 0.18, style.SIZE["note"])
    if len(lines) > 2:
        raise ValueError(f"the note of panel c takes {len(lines)} lines")
    y = D.note(fig, "\n".join(lines), left + 0.16, y - 0.012)
    ax0 = left + 0.55
    plot_top, plot_bottom = y - 0.13, y - 0.63
    ax = place(fig, ax0, plot_bottom, right - ax0 - 0.04, plot_top - plot_bottom)
    ax.set_ylim(-1.35, 4.1)
    ax.spines["bottom"].set_visible(False)
    ax.tick_params(axis="x", bottom=False, labelbottom=False)
    ax.set_yticks([-0.8, 2, 4])
    ax.set_yticklabels(["0", "100", "10,000"])
    ax.spines["left"].set_bounds(-0.8, 4)
    style.quiet(ax)
    ax.set_ylabel("not found", fontsize=style.SIZE["small"], color=style.SECONDARY, labelpad=2)
    try:
        case = [d for d in src.json(numbers.SURVEY, "validation", "disagreements") if d["kind"] == "ids"][0]
        row = [r for r in src.jsonl(RECORDS + "series_datings_mus_musculus.jsonl")
               if r["series"] == case["series"]][0]
    except (sources.Awaited, IndexError) as e:
        D.ground(ax, FIRST, LAST, y=-1.35, organism=None, labels="none")
        D.awaiting(ax, getattr(e, "what", "the survey’s case"))
        return
    low, high, stated_at = case["band_lo"], case["band_hi"], case["stated"][0]
    scale = D.ground(ax, FIRST, LAST, y=-1.35, organism=None, labels="none",
                     marked={**{r: "dated" for r in range(low, high + 1)}, stated_at: "stated"})
    D._break_mark(ax, scale.span[0], -0.4, style.SECONDARY)
    for kind, color, shape, words in (("symbols", style.EXTERNAL, "careful", "names"),
                                      ("ids", style.INK, "idtrack", "gene ids")):
        counts = {int(r): int(n) for r, n in row[f"{kind}_counts"].items()}
        releases = [r for r in range(FIRST, LAST + 1) if r in counts]
        missing = [row[f"{kind}_n"] - counts[r] for r in releases]
        D.series(ax, [scale.x(r) for r in releases], [_floor(m) for m in missing], shape, color=color, size=2.0,
                 weight="focus")
        at_ = releases.index(109)
        ax.annotate(words, (scale.x(109), _floor(missing[at_])), xytext=(0, 3.0 if kind == "symbols" else -3.0),
                    textcoords="offset points", ha="center", va="bottom" if kind == "symbols" else "top",
                    fontsize=style.SIZE["tick"], color=style.INK, annotation_clip=False)
    dated = f"dated: {low}" if low == high else f"dated: {low}–{high}"
    for release, text, ha in ((low, dated, "right"), (high, None, "right"),
                              (stated_at, f"stated: {stated_at}", "left")):
        x = scale.x(release)
        ax.plot([x, x], [-1.35, 4.1], color=style.SECONDARY, linewidth=style.LINE, zorder=1)
        if text:
            ax.annotate(text, (x, 4.1), xytext=(-1.5 if ha == "right" else 1.5, 1.0), textcoords="offset points",
                        ha=ha, va="bottom", fontsize=style.SIZE["tick"], color=style.INK, annotation_clip=False)
    ids = {int(r): int(n) for r, n in row["ids_counts"].items()}
    if ids.get(high) == row["ids_n"]:
        ax.annotate("every gene id found", (scale.x(low), -0.8), xytext=(-5, 0), textcoords="offset points",
                    ha="right", va="center", fontsize=style.SIZE["small"], color=style.SECONDARY,
                    annotation_clip=False)
    # what the dating was checked against, in three rows: what was checked, and how much of it the range holds
    yy = plot_bottom - 0.09
    D.note(fig, "the dated range holds the release", left + 0.16, yy, size="small")
    yy -= style.LEAD["small"] + 0.01
    for words, value, sub in (
            ("lists whose makers publish their release", "{fig1.dating.holds} of {fig1.dating.checked}",
             "within three releases for {vocabularies.dating_narrow}"),
            ("releases that public series state", "{survey.blind_held} of {survey.blind_checked}", None),
            ("IDTrack’s own dating, held-out series", "{survey.idtrack_check_held}", None)):
        D.note(fig, words, left + 0.16, yy, color=style.INK)
        fig.text((right - 0.01) / style.WIDTH, yy / HEIGHT, src.words(value), fontsize=style.SIZE["note"],
                 fontweight="bold", color=style.INK, ha="right", va="top")
        yy -= style.LEAD["note"]
        if sub:
            yy = D.note(fig, src.words(sub), left + 0.16, yy + 0.008, size="small")
        yy -= 0.012

# ---- d: who reads which case ---------------------------------------------------------------------------------------

CASE_ROWS = (
    ("one gene under two names", "join by gene id, where both lists carry ids"),
    ("a symbol of a table without ids", "the archived table of the list’s own release"),
    ("a clone-based name in papers", "every archived table, searched by hand"),
    ("an NCBI id of a tumour matrix", "NCBI’s record, Ensembl’s table of its release, "
                                           "HGNC’s file"),
    ("a probe set of an expression array", "the same three sources"),
    ("a UniProt id today’s tables lack", None),
    ("a gene id that ends", None))
"""The kinds of panel d's seven rows, in order, and what the careful route is for each (None: not run there)."""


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
    identifier and what the usual route, the careful route and one call make of it (a verdict, or None where the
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
                "call": _verdict(ex["truth_target"], ex["idtrack_undated"])})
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
        ax.plot([x - 0.03, x + 0.03], [y, y], color=style.MUTED, linewidth=0.8, solid_capstyle="butt", zorder=5)
    elif kind == "tie":
        tie(ax, x, y - 0.024, y + 0.024, size=3.8)
    elif kind == "no gene":
        D.knot(ax, "retirement", x - 0.04, y, size=6.0)
        D.knot(ax, "none", x + 0.012, y, size=4.8)
    else:
        D.verdict(ax, kind, x, y, size=4.8)


CELLS = (("right", "the right gene"), ("lost", "lost"), ("another", "another gene"),
         ("tie", "a tie that holds it"), ("no gene", "record ends"), (None, "not run"))
"""The cells of panel d with their words, as its key names them."""


def who_reads(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Who reads which case: seven named cases as rows, three verdict columns (the usual route, the careful route,
    one call) and a fourth column of words that says what the careful route is for each case. No rate: each row is
    one stored case of an experiment, chosen by its table's rule."""
    y = D.heading(fig, "d", "what each kind of identifier otherwise needs its own source for,\none call reads",
                  left, top)
    y = D.note(fig, "seven named cases, one of each kind, chosen by each experiment’s rule;\nno rate: the rates are "
                    "in Figs. 3 to 8", left + 0.16, y - 0.012)
    ax = blank(fig, left, bottom, right - left, y - bottom, xlim=(0, right - left), ylim=(0, y - bottom))
    try:
        rows = _cases(src)
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    h = y - bottom
    cols = {"usual": 1.32, "careful": 1.61, "call": 1.92}
    words_x = 2.15
    head_y = h - 0.035
    for name, kind, dated, text in (("usual", "usual", False, "usual"), ("careful", "careful", True, "careful"),
                                    ("call", "idtrack", True, "one call")):
        D.mark(ax, cols[name], head_y, kind, dated, 3.4)
        ax.text(cols[name], head_y - 0.065, text, fontsize=style.SIZE["small"], ha="center", va="center",
                color=style.INK, fontweight="bold" if name == "call" else "normal")
    ax.text(words_x, head_y - 0.065, "the careful route", fontsize=style.SIZE["small"], ha="left", va="center",
            color=style.SECONDARY)
    ax.text(0.16, head_y - 0.065, "case", fontsize=style.SIZE["small"], ha="left", va="center",
            color=style.SECONDARY)
    key_y = 0.04
    rows_top, rows_bottom = head_y - 0.095, key_y + 0.055
    pitch = (rows_top - rows_bottom) / len(rows)
    width = right - left - words_x - 0.01
    for k, (row, (kind_words, careful_words)) in enumerate(zip(rows, CASE_ROWS)):
        yc = rows_top - (k + 0.5) * pitch
        if k == 0:
            ax.plot([0.16, right - left - 0.01], [yc + pitch / 2] * 2, color=style.HAIRLINE, linewidth=0.4,
                    zorder=1)
        ident = row["id"] + (f" ({row['named']})" if row.get("named") else "")
        ax.text(0.16, yc + 0.034, ident, fontsize=style.SIZE["tick"], fontweight="bold", ha="left", va="center",
                color=style.INK)
        ax.text(0.16, yc - 0.04, kind_words, fontsize=style.SIZE["small"], ha="left", va="center",
                color=style.SECONDARY)
        for name in ("usual", "careful", "call"):
            _cell(ax, row[name], cols[name], yc)
        text = careful_words if careful_words else "not run on this case"
        lines = _wrap(fig, text, width, style.SIZE["small"])
        if len(lines) > 2:
            raise ValueError(f"the careful route of row {k + 1} takes {len(lines)} lines")
        ax.text(words_x, yc, "\n".join(lines), fontsize=style.SIZE["small"], ha="left", va="center",
                color=style.INK if careful_words else style.MUTED, linespacing=1.05)
    ax.plot([0.16, right - left - 0.01], [rows_bottom] * 2, color=style.HAIRLINE, linewidth=0.4, zorder=1)
    at = 0.2
    for kind, words in CELLS:
        _cell(ax, kind, at + (0.03 if kind == "no gene" else 0.0), key_y)
        t = ax.text(at + (0.09 if kind == "no gene" else 0.05), key_y, words, fontsize=style.SIZE["small"],
                    ha="left", va="center", color=style.SECONDARY)
        at += (0.09 if kind == "no gene" else 0.05) + _width(fig, t) + 0.075
    if at - 0.075 > right - left:
        raise ValueError("the key of panel d runs past its column")


def _wrap(fig, text: str, width: float, size: float) -> list[str]:
    """`text` broken into lines no wider than `width` inches at `size` points, at spaces."""
    probe = fig.text(0, 0, "", fontsize=size)
    lines: list[str] = []
    for word in text.split(" "):
        trial = (lines[-1] + " " + word) if lines else word
        probe.set_text(trial)
        if lines and _width(fig, probe) <= width:
            lines[-1] = trial
        elif not lines:
            lines.append(word)
        else:
            lines.append(word)
    probe.remove()
    return lines


# ---- e: one call ----------------------------------------------------------------------------------------------------

CODE = (('api = API.fetch("human")', "load the graph"),
        ("api.date_list(genes)", "date the list"),
        ("api.convert_many(genes)", "read every identifier, no release given"))
"""The call as written: the three lines of the package's own interface that panel e prints, with their words."""


def one_call(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """One call: the three lines of code (load the graph, date the list, convert), what goes in (identifiers of any
    release and database, the ones panel a reads) and what comes out (the gene at the release asked with its path, a
    tie, nothing), each with its mark of panel a; and the releases the timed call read every identifier against
    (the stored table of its cost)."""
    y = D.heading(fig, "e", src.words(
        "a whole list of {cost.strings}\nstrings against {cost.releases} releases:\n{cost.seconds} seconds on one core",
        bare="a whole list against every\nrelease, in seconds on one core"), left, top)
    y = D.note(fig, "without a network; no other tool was timed", left + 0.16, y - 0.012)
    ax = blank(fig, left, bottom, right - left, y - bottom, xlim=(0, right - left), ylim=(0, y - bottom))
    h = y - bottom
    x0, w = 0.16, right - left - 0.16
    # the call as written
    code_top = h - 0.04
    pitch = 0.163
    ax.add_patch(Rectangle((x0, code_top - len(CODE) * pitch - 0.03), w, len(CODE) * pitch + 0.045,
                           facecolor=style.BAND, edgecolor="none", zorder=0))
    for k, (code, words) in enumerate(CODE):
        yy = code_top - k * pitch
        ax.text(x0 + 0.04, yy - 0.045, words, fontsize=style.SIZE["small"], color=style.SECONDARY, ha="left",
                va="center")
        ax.text(x0 + 0.04, yy - 0.127, code, fontsize=style.SIZE["tick"], color=style.INK, ha="left", va="center",
                fontweight="bold")
    c = C.load("fig1")
    try:
        cost = src.table(_label(UNDATED), cores="1")[0]
    except (sources.Awaited, IndexError):
        cost = None
    # the releases every identifier is read against: one volume each, the release asked in ink
    yy = code_top - len(CODE) * pitch - 0.1
    if cost is not None:
        a, b, asked = int(cost["first_release"]), int(cost["last_release"]), int(cost["to_release"])
        step = w / (b - a + 1)
        for k in range(b - a + 1):
            ax.add_patch(Rectangle((x0 + k * step, yy - 0.025), step * 0.72, 0.05 + (0.012 if a + k == asked else 0.0),
                                   facecolor=style.INK if a + k == asked else style.SPINES[1], edgecolor="none",
                                   zorder=3))
        ax.text(x0, yy - 0.04, str(a), fontsize=style.SIZE["small"], color=style.SECONDARY, ha="left", va="top")
        ax.text(x0 + w, yy - 0.04, str(b), fontsize=style.SIZE["small"], color=style.SECONDARY, ha="right",
                va="top")
        ax.text(x0 + w / 2, yy - 0.04, "every identifier read at every release", fontsize=style.SIZE["small"],
                color=style.SECONDARY, ha="center", va="top")
        yy -= 0.2
    if c is None:
        return
    # what goes in (identifiers of any release and database, as panel a reads them) and what comes out
    in_x, out_x = x0 + 0.03, x0 + 0.88
    for x, words in ((in_x, "in"), (out_x, "out")):
        ax.text(x - 0.03, yy, words, fontsize=style.SIZE["small"], fontweight="bold", color=style.INK, ha="left",
                va="center")
    ax.annotate("", (out_x - 0.08, yy), (in_x + 0.12, yy),
                arrowprops={"arrowstyle": "-|>", "color": style.SECONDARY, "lw": style.LINE, "mutation_scale": 5,
                            "shrinkA": 0, "shrinkB": 0})
    two = [g for g in c["groups"] if g["kind"] == "two_names"][0]["reads"][0]
    ends = [g for g in c["groups"] if g["kind"] == "ends"][0]["reads"][0]
    line = 0.1
    for k, (text, kind) in enumerate(((two["asked"], "inferred"), (ends["gene"], "read"),
                                      (c["crossings"][0]["identifier"], "answer_external"))):
        at = yy - (k + 1) * line
        D.knot(ax, kind, in_x, at, size=4.6 if kind == "read" else 4.2)
        ax.text(in_x + 0.045, at, text, fontsize=style.SIZE["small"], color=style.INK, ha="left", va="center")
    rec = c["record"]
    at = yy - line
    D.knot(ax, "answer", out_x, at, size=4.8)
    ax.text(out_x + 0.045, at, f"{rec['name']} at {rec['release']}", fontsize=style.SIZE["small"], color=style.INK,
            ha="left", va="center", fontweight="bold")
    at -= line
    D.ribbon(ax, [out_x - 0.02, out_x + 0.1], [at, at], "record", "path", z=5)
    D.knot(ax, "version", out_x + 0.04, at, size=5.4, z=7)
    ax.text(out_x + 0.135, at, "its path", fontsize=style.SIZE["small"], color=style.INK, ha="left", va="center")
    at -= line
    tie(ax, out_x, at - 0.022, at + 0.022, size=3.8)
    ax.text(out_x + 0.045, at, "a tie", fontsize=style.SIZE["small"], color=style.INK, ha="left", va="center")
    at -= line
    D.knot(ax, "none", out_x, at, size=4.8)
    ax.text(out_x + 0.045, at, "nothing", fontsize=style.SIZE["small"], color=style.INK, ha="left", va="center")

def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    overview(fig, src, top=HEIGHT - 0.03, bottom=3.6)
    instance(fig, src, top=3.54, bottom=1.84, left=LEFT, right=2.5)
    dates(fig, src, top=3.54, bottom=1.84, left=2.6, right=style.WIDTH - 0.03)
    who_reads(fig, src, top=1.76, bottom=0.03, left=LEFT, right=3.3)
    one_call(fig, src, top=1.76, bottom=0.03, left=3.4, right=style.WIDTH - 0.03)
    return fig
