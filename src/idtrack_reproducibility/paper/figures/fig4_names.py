"""Figure 4 of the paper: a name no current table lists is matched from the name alone, and the date can decide a
published result.

- a, a name in a paper, on the releases: the name a rule of the experiment picks first, with its primer pair, the
  releases at which it named its gene, the record followed to the target release, where no table lists the name, and
  the primer pair on the gene it amplifies; under it, in the same drawing, a name that named several genes at
  different releases, with the lane of the gene its primers amplify and IDTrack's answer, without a reading that
  the table of cases does not give (`opening`);
- b, the sheet's centre: names printed with their primers, matched by current tables, the newest archived table that
  lists the name (the careful route), a search by hand through the archives (another route, the filled triangle) and
  IDTrack given no release (`primers`);
- c, reported names of association papers that are not current approved symbols: the share matched to a gene near the
  paper's lead variant by the year of the paper, each line named beside it, the names of each year over the plot
  under their count, and by each of the five sources alone, the five tried in turn and IDTrack, with the names each
  matches to a gene far from the variant counted, under column heads that name their units (`places`,
  `recipe_rows`); the title's claim, IDTrack within the scorecard's margin of the five tried in turn, is checked
  against the stated keys;
- d, published signatures written with a clone-based name: the one signature whose published association is
  reproduced or not by the gene one of its names is matched to, and the signatures of both halves, one square each,
  by the matrix's own names, the newest archived table and IDTrack given no release (`decides`; the rows of Extended
  Data Fig. 5d, e);
- across the foot, the key of the routes' marks, on two lines (`marks_key`).

`RECIPE_ROUTES`, `share_bar` and `share_ticks` also draw Extended Data Fig. 5, which shows the same names in full.

Sources: the experiments `uc_lncrna` and `uc_gwas` (docs/experiments), their held-out tables under `sealed/`; the
cases of panel a from `uc_lncrna`'s table of cases (open half); the rows of the table of analyses made after the
opening (`results/paper/after_opening.tsv`) where a panel prints one.
"""
from __future__ import annotations

from pathlib import Path

from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, Polygon, Rectangle
from matplotlib.transforms import Affine2D, ScaledTranslation

from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources, framed
from idtrack_reproducibility.target import TARGET

__all__ = ["HEADLINE", "HEIGHT", "KEY", "RECIPE_ROUTES", "decides", "draw", "marks_key", "opening", "places",
           "primers", "recipe_rows", "route_label", "share_axis", "share_bar", "share_ticks"]

HEIGHT = 5.9
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
HEADLINE = ("A name no current table lists is matched from the name alone, and the date can decide a published "
            "result.")
LEFT = style.MARGIN
RIGHT = style.WIDTH - style.MARGIN
INDENT = 0.16
"""Where a panel's title stands right of its letter (`draw.heading`)."""
SPLIT = 2.98
"""Where the sheet's two columns part under panel a (inches): the primers' panel over the signatures at its left, the
association names at its right."""
GUTTER = 0.14
"""The room between the two columns."""

CASES = "results/experiments/uc_lncrna/scores/{label}/cases.tsv"
PRIMERS = "results/experiments/sealed/uc_lncrna/scores/{label}/headline_sealed.tsv"
YEARS = "results/experiments/sealed/uc_gwas/scores/{label}/years_sealed.tsv"
RATES = "results/experiments/sealed/uc_gwas/scores/{label}/rates_sealed.tsv"
TREND = "results/experiments/sealed/uc_gwas/scores/{label}/trend_sealed.tsv"


def _number(text: str | None) -> float:
    return float(text) if text not in ("", "nan", "None", None) else 0.0


def _one(rows: list[dict], what: str) -> dict:
    if len(rows) != 1:
        raise ValueError(f"{len(rows)} rows of {what}")
    return rows[0]


def _title(fig, text: str, left: float, right: float) -> str:
    """A panel's title broken to the room right of its letter."""
    return D.wrap(fig, text, right - left - INDENT, "title", True, vector=True)


# ---- a: a name in a paper, on the releases -------------------------------------------------------------------------


def _readings(text: str) -> list[tuple[str, int, int]]:
    """The column `readings` of the table of cases: each gene the name named, with the first and last release."""
    out = []
    for part in filter(None, (p.strip() for p in text.split(";"))):
        gene, _, span = part.partition("@")
        a, _, b = span.partition("-")
        out.append((gene, int(a), int(b or a)))
    return out


def _pt(ax, x: float, y: float):
    """A transform in points whose origin is the data point (x, y) of `ax`."""
    return Affine2D().scale(1 / 72) + ax.figure.dpi_scale_trans + ScaledTranslation(x, y, ax.transData)


def _primer_pair(ax, x: float, y: float, length: float = 5.0, gap: float = 3.5, color: str = style.INK,
                 dx: float = 0.0, dy: float = 0.0) -> float:
    """A primer pair drawn from the data point (x, y), set off by `dx`, `dy` points: a forward primer (a half arrow
    pointing right) and, `gap` further, a reverse one (pointing left, a hair lower), the drawing of a pair that
    amplifies what lies between them. Returns its width in points."""
    t = Affine2D().translate(dx, dy) + _pt(ax, x, y)
    for x0, sign, off in ((0.0, 1, 0.8), (2 * length + gap, -1, -0.8)):
        x1 = x0 + sign * length
        ax.add_line(Line2D([x0, x1, x1 - sign * 1.6], [off, off, off + 1.3 * sign], transform=t, color=color,
                           linewidth=0.8, solid_capstyle="butt", solid_joinstyle="miter", zorder=8, clip_on=False))
    return 2 * length + gap


def opening(fig, src: Sources, top: float, bottom: float) -> None:
    """The name as a paper prints it, with its primer pair; the releases at which the name named a gene, the record
    followed to the target release, where no table lists the name, and the primer pair again on the gene it
    amplifies; under it, in the same drawing, a name that named several genes at different releases: its row with
    each gene it named, the releases at which it named the gene its primers amplify edged in the green of a name,
    and that gene's lane to the answer (drawn answered only where IDTrack, given no release, answers that gene: the
    case's column `idtrack_undated`). The first name is read, as IDTrack given no release reads a name, at the last
    release at which it named a gene, and followed from there by Ensembl's record; the drawing is checked to hold:
    the case's answer is the gene the name named last. The table of cases gives the genes a name named, not every
    form in which a release holds it (a synonym), so the second name's lane carries no reading and its row claims
    nothing of the current table: IDTrack's answer stands at the lane's end."""
    y = D.heading(fig, "a", "a name no current table lists is followed to the gene its primers amplify", LEFT, top)
    height = y - 0.02 - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, height, xlim=(0, style.WIDTH), ylim=(0, height))
    try:
        case = src.table(CASES, rule="only_history", rank="1", fold="open")[0]
        other = src.table(CASES, rule="reused", rank="1", fold="open")[0]
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    name, primer_gene = case["name"], case["primer_genes"]
    named, others = _readings(case["readings"]), _readings(other["readings"])
    y1, y2, up, axis_y = height - 0.3, 0.4, 0.115, 0.23
    # ---- the name as a paper prints it, with its primer pair: a plain sheet, nothing written on it but these
    px, pw, corner = 0.08, 0.95, 0.07
    py, ph = y1 - 0.2, 0.48
    ax.add_patch(Polygon([(px, py), (px + pw, py), (px + pw, py + ph - corner), (px + pw - corner, py + ph),
                          (px, py + ph)], closed=True, facecolor=style.PAPER, edgecolor=style.SECONDARY,
                         linewidth=0.6, zorder=3, joinstyle="round"))
    ax.plot([px + pw - corner, px + pw - corner, px + pw], [py + ph, py + ph - corner, py + ph - corner],
            color=style.SECONDARY, linewidth=0.5, zorder=4)
    ax.text(px + 0.07, py + ph - 0.16, name, fontsize=style.SIZE["label"], fontweight="bold", ha="left", va="center",
            color=style.INK, zorder=6)
    _primer_pair(ax, px + 0.08, py + 0.13)
    ax.text(px + 0.3, py + 0.13, "its primers", fontsize=style.SIZE["small"], ha="left", va="center",
            color=style.SECONDARY, zorder=6)
    ax.text(px, py - 0.04, src.words("in {uc_lncrna.case_papers} papers", bare="in papers"),
            fontsize=style.SIZE["small"], ha="left", va="top", color=style.SECONDARY)

    # ---- the releases, each one column, from the release before the first at which either name named a gene
    lx0, lx1 = 1.66, RIGHT - 1.3
    first_release = min(r for _, r, _ in named + others) - 1
    last_release = TARGET
    gene, read = named[-1][0], named[-1][2]  # the gene the first name named last, and its last release
    if case.get("idtrack_undated") != gene:
        raise ValueError(f"{name}: IDTrack, given no release, answers {case.get('idtrack_undated') or 'nothing'}, not "
                         f"{gene}, the gene the name named last: panel a draws the name read at its last release")
    lanes = blank(fig, lx0, bottom, lx1 - lx0, height, ylim=(0, height))
    scale = D.ground(lanes, first_release, last_release, y=axis_y, organism=None, labels="none", years=False)
    x = scale.x
    end = x(last_release) + 0.5
    year_of, _, _ = D.release_context("homo_sapiens", list(range(first_release, last_release + 1)))
    for r in range(first_release, last_release + 1):  # every tenth release with its year, and the target release,
        # which stands free: a tenth release nearer to it than 8 releases is not written
        if (r % 10 == 0 and last_release - r >= 8) or r == last_release:
            lanes.annotate(f"{r}\n{year_of[r]}", (x(r), axis_y), xytext=(0, -D.SPINE - 1.6),
                           textcoords="offset points", ha="center", va="top", fontsize=style.SIZE["small"],
                           color=style.SECONDARY, annotation_clip=False, linespacing=1.05)
    lanes.annotate("release", (x(first_release), axis_y), xytext=(-4.0, -D.SPINE - 1.6), textcoords="offset points",
                   ha="right", va="top", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
    # the target release: its volume in black, drawn out of the shelf upwards
    per_point = (lanes.transData.transform((1, 0))[0] - lanes.transData.transform((0, 0))[0]) * 72 / fig.dpi
    lanes.add_patch(Rectangle((-0.42 * per_point, -D.SPINE), 0.84 * per_point, D.SPINE + 2.4,
                              transform=D._points(lanes, x(last_release), axis_y), facecolor=style.INK,
                              edgecolor=style.INK, linewidth=0.6, zorder=4, clip_on=False))

    # ---- the first name: the releases at which it named its gene, the record followed, no current table
    a = named[0][1]
    D.lane(lanes, x(a) - 0.5, end, y1, born=True)
    for _, ra, rb in named:  # the name on the tint of a name, over the releases at which it named its gene
        D.tinted(lanes, x(ra) - 0.5, y1 + up - 0.055, rb - ra + 1, 0.11, "external", name, z=3)
        lanes.text((x(ra) + x(rb)) / 2, y1 + up, name, fontsize=style.SIZE["small"], fontweight="bold",
                   ha="center", va="center", color=style.INK, zorder=6)
        lanes.text((x(ra) + x(rb)) / 2, y1 + up + 0.07, f"releases {ra}–{rb}", fontsize=style.SIZE["small"],
                   ha="center", va="bottom", color=style.SECONDARY)
    D.ribbon(lanes, [x(read), end], [y1, y1], "record", "lead", z=4)
    D.knot(lanes, "read", x(read), y1, size=6.8, z=9)
    lanes.text((x(read) + end) / 2, y1 - 0.06, "Ensembl’s record", fontsize=style.SIZE["small"], ha="center",
               va="top", color=style.SECONDARY)
    D.knot(lanes, "none", x(last_release), y1 + up, size=5.4, z=8)  # the current table: no such name
    lanes.annotate("in no current table", (end, y1 + up), xytext=(7.0, 0), textcoords="offset points", ha="left",
                   va="center", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
    D.answer(lanes, end, y1, gene, dx=7.0, size=6.4)
    if gene == primer_gene:  # the primers beside the gene they amplify
        _primers_after(lanes, end, y1, gene)

    # ---- a name that named several genes at different releases, in the same drawing: the name's row over the lane
    # of the gene its primers amplify
    oname, ogene = other["name"], other["primer_genes"]
    lanes.text(x(first_release) - 1.2, y2 + up, oname, fontsize=style.SIZE["small"], fontweight="bold", ha="right",
               va="center", color=style.INK)
    per_in = (lanes.get_xlim()[1] - lanes.get_xlim()[0]) / (lx1 - lx0)
    held = [(ra, rb) for g, ra, rb in others if g == ogene]
    for g, ra, rb in others:
        mine = g == ogene
        D.tinted(lanes, x(ra) - 0.5, y2 + up - 0.055, rb - ra + 1, 0.11, "external" if mine else "another",
                 oname if mine else f"{oname} on {g}", z=3)
        if mine:  # the primers' gene: its span edged in the name's green (a span of one release is told from its
            # neighbour)
            lanes.add_patch(Rectangle((x(ra) - 0.5, y2 + up - 0.055), rb - ra + 1, 0.11, facecolor="none",
                                      edgecolor=style.EXTERNAL, linewidth=0.9, zorder=3.4))
        else:  # each other gene's id over its span (from its start where the id is the wider)
            label = lanes.annotate(g, ((x(ra) + x(rb)) / 2, y2 + up), xytext=(0, 8.0), textcoords="offset points",
                                   ha="center", va="center", fontsize=style.SIZE["small"], annotation_clip=False,
                                   color=style.SECONDARY)
            if D.text_width(label) * per_in > rb - ra + 1:
                label.set_ha("left")
                label.xy = (x(ra) - 0.5, y2 + up)
    lanes.annotate(f"named {len(others)} genes", (end, y2 + up), xytext=(7.0, 0), textcoords="offset points",
                   ha="left", va="center", fontsize=style.SIZE["small"], color=style.SECONDARY,
                   annotation_clip=False)
    if held:  # the lane of the primers' gene, from the first release at which the name named it, with IDTrack's
        # answer only where IDTrack, given no release, answers that gene (the case's column `idtrack_undated`)
        first = held[0][0]
        D.lane(lanes, x(first) - 0.5, end, y2, born=True)
        if other.get("idtrack_undated") == ogene:
            D.answer(lanes, end, y2, ogene, dx=7.0, size=6.4)
        else:
            lanes.annotate(ogene, (end, y2), xytext=(7.0, 0), textcoords="offset points", ha="left", va="center",
                           fontsize=style.SIZE["tick"], annotation_clip=False, color=style.INK)
        _primers_after(lanes, end, y2, ogene)


def _primers_after(ax, x: float, y: float, gene: str) -> None:
    """The primer pair after a gene's id where an answer stands (`draw.answer` at (x, y) with the id 7 points to its
    right): the primers amplify this gene."""
    wide = D.measure(ax.figure, gene, "tick", True) * 72
    _primer_pair(ax, x, y, dx=7.0 + wide + 4.0)


# ---- b: names printed with their primers --------------------------------------------------------------------------


def primers(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Route rows on the held-out names that papers print with their primers: the names matched to their primers'
    gene, from zero, filled by what the answers rest on, and the answers on another gene under each bar; the counts
    printed are stated keys or, for the search by hand, a row of the table of analyses made after the opening. The
    newest archived table is the experiment's careful route (the filled square); the search by hand, a route beside
    it, has the filled triangle of another route named in the panel (`draw.TRIANGLE`)."""
    y = D.heading(fig, "b", _title(fig, src.words(
        "given no release, IDTrack matches {uc_lncrna.primers_idtrack_right} of {uc_lncrna.primers_names} printed "
        "names to their primers’ gene; HGNC’s table, {uc_lncrna.primers_committee_right}",
        bare="given no release, IDTrack matches printed names to their primers’ gene"), left, right), left, top)
    routes = (  # words, kind, dated, route, the counts printed (right, another gene: a stated key, a row of the
        # table of analyses made after the opening, or the count of the route's row), what the answers rest on
        ("Ensembl’s current table", "usual", False, "exact_target", ("{valk:fig3.primers.today}", None), None),
        ("HGNC’s table", "usual", False, "hgnc", ("{uc_lncrna.primers_committee_right}", None), None),
        ("newest archived table", "careful", True, "newest",
         ("{uc_lncrna.primers_newest_right}", "{uc_lncrna.primers_newest_wrong}"), "record"),
        ("by hand", "other", True, "by_hand", ("{aftk:after.uc_lncrna.by_hand_right}", None), "record"),
        ("IDTrack", "idtrack", False, "idtrack_undated",
         ("{uc_lncrna.primers_idtrack_right}", "{uc_lncrna.primers_idtrack_wrong}"), "record"))
    label_w, cols_w = 1.52, 0.72
    box = (left + label_w, bottom + 0.3, right - left - label_w - cols_w, y - bottom - 0.56)
    try:
        items = []
        for words, kind, dated, route, (right_text, harm_text), rests in routes:
            found = src.table(PRIMERS, fold="sealed", truth="primer", stratum="all", route=route)
            if len(found) != 1:
                raise ValueError(f"{PRIMERS}: {len(found)} rows of the route {route}")
            row = found[0]
            wrong = D.count(int(row["wrong"]))
            low, high = _number(row["right_lo"]), _number(row["right_hi"])
            if high <= low:  # an interval of no width is no whisker
                low = high = None
            items.append(D.Row(words, kind, _number(row["right_share"]), _number(row["wrong_share"]), low, high,
                               dated=dated, text=src.words(right_text, bare=D.count(int(row["right"]))),
                               harm_text=src.words(harm_text, bare=wrong) if harm_text else wrong,
                               bold=kind == "idtrack", rests=rests))
    except sources.Awaited as e:
        framed(fig, *box, e.what, "names matched to their primers’ gene")
        return
    ax = place(fig, *box)
    ys = D.rows(ax, items, limits=(0, 1), ticks=(0, 0.5, 1), label_width=label_w * 72 - 2,
                columns={"value": (20.0, "right\ngene"), "harm": (48.0, "another\ngene")},
                xlabel="names matched to their primers’ gene")
    ax.xaxis.labelpad = 1.5
    whiskers(ax, items, ys)


def whiskers(ax, items, ys) -> None:
    """Every row's whisker (`draw.rows`) drawn again with a white edge under it, so that it shows on a blue bar as
    on the pale track."""
    for r, yc in zip(items, ys):
        if r.low is None or r.high is None:
            continue
        ax.plot([r.low, r.high], [yc + 0.10] * 2, color=style.PAPER, linewidth=1.7, zorder=3.6,
                solid_capstyle="butt")
        for end in (r.low, r.high):
            ax.plot([end, end], [yc + 0.0, yc + 0.2], color=style.PAPER, linewidth=1.5, zorder=3.6,
                    solid_capstyle="butt")


# ---- c: names in association papers, by year and by source ---------------------------------------------------------


def share_bar(ax, yc: float, share: float, low: float, high: float, harm: float, kind: str, rests: str | None,
              tie: float = 0.0, h: float = 0.34) -> None:
    """One route's row on an axis whose x is a share (0 to 1) and whose rows are one unit tall: the pale track, the
    bar from zero filled by what its answers rest on (blue for Ensembl's record, else the route's grey), a tie that
    includes the right gene after it as the mark of a tie (`draw.tied`: the box half filled on its diagonal), the
    interval as a whisker over the bar and the answers on another gene as a thin orange bar under it."""
    ax.add_patch(Rectangle((0, yc - h / 2), 1, h, facecolor=style.LANE, edgecolor="none", zorder=1))
    ax.add_patch(Rectangle((0, yc - h / 2), share, h, zorder=2, edgecolor="none",
                           facecolor=style.HISTORY if rests == "record" else style.ROUTE_GREY[kind]))
    if tie > 0:  # a tie that includes the right gene: the box half filled on its diagonal, in the hue of the record
        D.tied(ax, share, yc - h / 2, tie, h, color=style.HISTORY, z=2)
    if high > low:
        ax.plot([low, high], [yc + 0.06] * 2, color=style.INK, linewidth=style.LINE, zorder=4, solid_capstyle="butt")
        for end in (low, high):
            ax.plot([end, end], [yc - 0.02, yc + 0.14], color=style.INK, linewidth=style.LINE, zorder=4,
                    solid_capstyle="butt")
    if harm > 0:
        ax.add_patch(Rectangle((0, yc - h / 2 - 0.16), harm, 0.13, facecolor=style.HARM, edgecolor="none", zorder=2))


def route_label(ax, x: float, yc: float, words: str, sub: str | None, kind: str, dated: bool, bold: bool = False,
                dx: float = -3.0, room: float = 0.0, mark: bool = True) -> None:
    """A route's label left of (x, yc) of `ax`: its mark `dx` points left of the point (none without `mark`: a row
    that is told by its words alone), its words left of the mark (`room` points further, for a numeral between them)
    and, under them, its second line in grey."""
    if mark:
        shift = ax.transData + ScaledTranslation((dx - 1.5) / 72, 0, ax.figure.dpi_scale_trans)
        D.mark(ax, x, yc, kind, dated, 3.2, transform=shift)
    ax.annotate(words, (x, yc + (0.17 if sub else 0.0)), xytext=(dx - 6.0 - room, 0), textcoords="offset points",
                ha="right", va="center", fontsize=style.SIZE["small"], color=style.INK,
                fontweight="bold" if bold else "normal", annotation_clip=False)
    if sub:
        ax.annotate(sub, (x, yc - 0.2), xytext=(dx - 6.0 - room, 0), textcoords="offset points", ha="right",
                    va="center",
                    fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)


def share_ticks(ax, at=(0, 0.5, 1), under: float = 1.5) -> None:
    """The ends (and the middle) of a share axis from zero, written `under` points under it inside its own width, so
    that small multiples set side by side keep their numbers apart."""
    for t, ha in ((t, {0: "left", 1: "right"}.get(t, "center")) for t in at):
        ax.annotate(D.percent(t), (t, 0), xytext=(0, -under), textcoords="offset points", ha=ha, va="top",
                    fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)


RECIPE_ROUTES = (  # step, words in full, words in short, kind, dated, route, what its answers rest on, the stated
    # key of its share
    (1, "an Ensembl gene ID, walked", "an Ensembl gene ID", "other", True, "ensembl_id", "record", None),
    (2, "HGNC’s table", "HGNC’s table", "usual", False, "committee", None, "uc_gwas.committee_share"),
    (3, "a placeholder, by NCBI’s history", "NCBI’s history", "other", True, "loc_ncbi", None, None),
    (4, "the table of the paper’s release", "the paper’s release", "other", True, "release_aware", "record", None),
    (5, "the nearest archived table", "the nearest archive", "other", True, "archive_nearest", "record", None),
    (None, "the five tried in turn", "the 5 tried in turn", "careful", True, "composite", None,
     "uc_gwas.recipe_share"),
    (None, "IDTrack, given the paper’s date", "IDTrack", "idtrack", True, "idtrack_date", "record",
     "uc_gwas.idtrack_share"))
"""The rows of `recipe_rows`: the five sources in the order they are tried, the five tried in turn, IDTrack."""


def share_axis(ax, labels: bool = True) -> None:
    """The axis of a share from zero as panel b draws its own: the rule under the rows from 0 to 100% with ticks at
    its ends and its middle, their numbers under them (`labels`: none where a neighbour carries them)."""
    ax.set_axis_on()
    for side in ("left", "top", "right"):
        ax.spines[side].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    ax.set_xticks([0, 0.5, 1])
    ax.set_xticklabels([D.percent(t) for t in (0, 0.5, 1)] if labels else [])
    style.quiet(ax)
    ax.spines["left"].set_visible(False)
    ax.spines["bottom"].set_bounds(0, 1)


def recipe_rows(fig, src: Sources, box: tuple[float, float, float, float], label_w: float, value_w: float,
                count_w: float) -> None:
    """The held-out association names matched by each of the five sources alone, by the five tried in turn and by
    IDTrack, as rows of an axis in `box` (left, bottom, width, height, inches; the labels `label_w` inches left of
    it, in their short words, a single source told by its words alone, without a mark): the share within a megabase
    of its lead variant from zero, with its interval, on a ruled axis (`share_axis`), and the names matched to a gene
    far from it in orange under the bar. Right of the bars two columns, each under its head of two lines, what it
    counts and its unit (`HEADS`): the share near (`value_w` inches wide; a stated key where one states it, else the
    share of the experiment's table; IDTrack's in bold) and the names far, counted (`count_w` inches; the
    experiment's table), since their bar is too short to be seen."""
    ax = place(fig, *box)
    n = len(RECIPE_ROUTES)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, n)
    ax.set_axis_off()
    try:
        for i, (step, _, words, kind, dated, route, rests, key) in enumerate(RECIPE_ROUTES):
            yc = n - i - 0.5
            row = _one(src.table(RATES, route=route, scope="sealed", subset="changed"), f"{RATES} {route}")
            share_bar(ax, yc, _number(row["right_1mb_share"]), _number(row["right_1mb_lo"]),
                      _number(row["right_1mb_hi"]), _number(row["far_share"]), kind, rests)
            bold = kind == "idtrack"
            route_label(ax, 0, yc, words, None, kind, dated, bold=bold, mark=kind != "other",
                        room=0.0 if kind != "other" else -6.0)
            shown = src.words(f"{{valc:{key}}}%", bare="") if key else D.percent(_number(row["right_1mb_share"]), 1)
            for text, at, weight in ((shown, value_w, "bold" if bold else "normal"),
                                     (D.count(int(row["far"])), value_w + count_w, "normal")):
                if text:
                    ax.annotate(text, (1, yc), xytext=(at * 72, 0), textcoords="offset points", ha="right",
                                va="center", fontsize=style.SIZE["small"], color=style.INK, fontweight=weight,
                                annotation_clip=False)
            if step is None and i and RECIPE_ROUTES[i - 1][0]:  # a hairline between the sources and what tries them
                ax.plot([-(label_w - 0.08) / box[2], 1 + (value_w + count_w) / box[2]], [yc + 0.5] * 2,
                        color=style.HAIRLINE,
                        linewidth=style.LINE, clip_on=False, zorder=0)
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    for head, at in zip(HEADS, (value_w, value_w + count_w)):
        ax.annotate(head, (1, n), xytext=(at * 72, 1.0), textcoords="offset points", ha="right", va="bottom",
                    fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
    share_axis(ax)
    ax.set_xticks([0, 1])
    ax.set_xticklabels([D.percent(0), D.percent(1)])
    # the orange under a bar, named at the head of its column, beside its first line: a gene far from the variant
    ax.add_patch(Rectangle((-1.2, -1.5), 3.0, 3.0, facecolor=style.HARM, edgecolor="none", clip_on=False,
                           transform=D._points(ax, 1, n) + ScaledTranslation(
                               (value_w + count_w) - D.measure(fig, HEADS[1].split("\n")[0], "small") - 0.06,
                               (5.0 + 1.2 * style.SIZE["small"]) / 72, fig.dpi_scale_trans)))


HEADS = ("near\nshare", "far\nnames")
"""The heads of `recipe_rows`' two columns, each what it counts over its unit: the share of the names matched within a
megabase of the paper's lead variant, and the count of the names matched farther."""
SOURCES = sum(1 for step, *_ in RECIPE_ROUTES if step)
"""How many sources the careful route of the association names tries in turn."""
LINES = (("committee", "usual", False, "HGNC’s table"),
         ("composite", "careful", True, f"{SOURCES} sources tried in turn"),
         ("idtrack_date", "idtrack", True, "IDTrack"))
"""The routes of panel c's lines by year: the route as the experiment names it, its kind, its fill, and the words
set beside its line."""


def places(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The share of held-out names matched to a gene near the paper's lead variant: by the year of the paper, for
    HGNC's table (with its fitted slope), the five sources tried in turn and IDTrack, each line named beside it, the
    names of each year to scale over the plot; under it, the same names by each of the five sources alone, by the
    five tried in turn and by IDTrack, with the names each matches to a gene far from the variant counted
    (`recipe_rows`). The title says IDTrack is within the scorecard's margin of the five tried in turn: the
    scorecard's verdict on the task reads so and the paired difference's interval lies inside the margin on both
    sides (`_within_margin`); the sheet does not draw where they do not."""
    _within_margin(src)
    y = D.heading(fig, "c", _title(fig, src.words(
        "IDTrack is within {scorecard.margin_points} percentage points of " + f"{SOURCES} sources tried in turn; "
        "HGNC’s table falls",
        bare=f"IDTrack is within the margin of {SOURCES} sources tried in turn; HGNC’s table falls"), left, right),
        left, top)
    rows_h, strip_h, clear = 7 * 0.128, 0.11, 0.06
    plot_left = left + 0.44
    width = right - plot_left - 0.04
    rows_bottom = bottom + 0.2
    base = rows_bottom + rows_h + 0.52
    plot_top = y - 0.1 - style.LEAD["small"] - strip_h - clear  # the strip's words over it, the strip, the plot
    ax = place(fig, plot_left, base, width, plot_top - base)
    ax.set_ylim(0, 1.0)
    ax.set_yticks([0, 0.5, 1.0])
    ax.set_yticklabels([D.percent(t) for t in (0, 0.5, 1.0)])
    ax.set_ylabel("matched near its lead variant", labelpad=1.5)
    style.quiet(ax)
    try:
        for route, kind, dated, _ in LINES:
            rows = sorted(src.table(YEARS, route=route, truth="right_1mb", scope="sealed"),
                          key=lambda r: int(r["year"]))
            xs, ys = [int(r["year"]) for r in rows], [_number(r["share"]) for r in rows]
            if route == "committee":  # the least-squares line of the names' outcomes on the year passes through
                # their mean year and the share over every year, with the stored slope
                trend = src.table(TREND, route=route, truth="right_1mb", scope="sealed")[0]
                units = [_number(r["units"]) for r in rows]
                mean_year = sum(u * x for u, x in zip(units, xs)) / sum(units)
                share = sum(_number(r["right"]) for r in rows) / sum(units)
                slope = _number(trend["slope"])
                x0, x1 = int(trend["first_year"]), int(trend["last_year"])
                ax.plot([x0, x1], [share + slope * (x0 - mean_year), share + slope * (x1 - mean_year)],
                        color=style.SECONDARY, linewidth=0.8, zorder=2.5, solid_capstyle="butt")
            # the five sources' and IDTrack's lines lie close: each is set a sixth of a year to its side, enough to
            # tell the two marks of a year apart and too little to be taken for a delay
            dodge = {"composite": -0.16, "idtrack_date": 0.16}.get(route, 0.0)
            D.series(ax, [x + dodge for x in xs], ys, kind, dated, size=2.8,
                     weight="focus" if kind == "idtrack" else "context")
        ax.set_xlim(min(xs) - 0.6, max(xs) + 0.6)
        ax.set_xticks([t for t in (2006, 2011, 2016, 2021) if min(xs) <= t <= max(xs)])
        ax.set_xlabel("year of the paper", labelpad=1.0)
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    # each line named beside it, in the room it leaves: the two upper lines over them, HGNC's table, with its
    # fitted slope, under its own
    slope_words = src.words("{valc:uc_gwas.committee_trend_points} points a year", bare="")
    for (route, kind, dated, words), (year, fy) in zip(LINES, ((min(xs) + 2.2, 0.2), (min(xs) + 3.0, 0.985),
                                                               (min(xs) + 3.0, 0.905))):
        if route == "committee" and slope_words:
            words = f"{words}:\n{slope_words}"
        ax.text(year, fy, words, fontsize=style.SIZE["small"], ha="left", va="top" if fy > 0.5 else "center",
                color=style.INK, fontweight="bold" if kind == "idtrack" else "normal", linespacing=1.1)
        D.mark(ax, year, fy - 0.04 if fy > 0.5 else fy + (0.028 if "\n" in words else 0.0), kind, dated, 3.0,
               transform=ax.transData + ScaledTranslation(-5.0 / 72, 0, fig.dpi_scale_trans))
    # the names of each year, to scale, over the plot and clear of its 100% line: what each year's point rests on
    counts = {int(r["year"]): _number(r["units"]) for r in rows}
    sx = blank(fig, plot_left, plot_top + clear, width, strip_h, xlim=ax.get_xlim(),
               ylim=(0, max(counts.values())))
    for year, units_ in counts.items():
        sx.add_patch(Rectangle((year - 0.36, 0), 0.72, units_, facecolor=style.MUTED, edgecolor="none"))
    # the strip's scale over it: the names it holds, where the stated count of the names is the sum of its years
    stated = src.raw("uc_gwas.names")
    words = (src.words("{uc_gwas.names} names not current, by year") if stated and float(stated) == sum(
        counts.values()) else "names not current, by year")
    sx.annotate(words, (sx.get_xlim()[0], max(counts.values())), xytext=(0, 1.5), textcoords="offset points",
                ha="left", va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
    # ---- by source: each of the five alone, the five in turn, IDTrack
    label_w, value_w, count_w = 0.98, 0.34, 0.31
    recipe_rows(fig, src, (left + label_w, rows_bottom, right - left - label_w - value_w - count_w, rows_h),
                label_w, value_w, count_w)


def _within_margin(src: Sources) -> None:
    """Panel c's title says IDTrack is within the scorecard's margin of the five sources tried in turn: an error unless
    the scorecard's verdict on the task reads "within" and the paired difference of IDTrack and the five (a stated
    key, a share) has its interval inside the margin (percentage points) on both sides. Nothing is checked where the
    keys are awaited (the title is then the sentence without its numbers)."""
    verdict, margin = src.raw("scorecard.verdict.uc_gwas.idtrack_share"), src.raw("scorecard.margin_points")
    difference = src.raw("uc_gwas.margin_points")
    if verdict is None or margin is None or difference is None:
        return
    low, high = difference[1], difference[2]
    if verdict != "within" or not -margin / 100 < low <= high < margin / 100:
        raise ValueError(f"panel c's title says IDTrack is within {margin} points of the sources tried in turn; the "
                         f"verdict is {verdict!r} and the difference's interval {low:.4f} to {high:.4f}")


# ---- d: a published signature, and the name that decides it --------------------------------------------------------

BOTH = "after.uc_lncrna.signatures_both"
"""The rows of the table of analyses made after the opening on the published signatures of both halves written with a
clone-based name: `<BOTH>.<route>.whole`, those of which a route finds every gene (k of n)."""
DECIDED_ROUTES = (("own names", "usual", False, "exact_v36", style.ROUTE_GREY["usual"], None),
                  ("newest archived table", "careful", True, "newest", style.HISTORY, "newest"),
                  ("IDTrack", "idtrack", False, "idtrack_undated", style.HISTORY, "idtrack_undated"))
"""The routes of panel d's signatures: words, kind, fill, the route as the experiment names it, the hue of what its
answers rest on, and its name in the rows `BOTH` (None: no row counts it; its squares are drawn, no number)."""


def decides(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Published signatures written with a clone-based name. Over, the one held-out signature of which IDTrack finds
    every gene with and without a date and whose published association only the dated call reproduces
    (`ed5_names.counter_case`): the one name the two calls match to different genes, each gene, and what becomes of
    the association. Under, the signatures of both halves, one square each (filled: every name matched and the
    published association reproduced; outlined: every name matched; small and grey: not every name matched), by the
    matrix's own names, the newest archived table and IDTrack given no release, with the count of those of which
    every name is matched (rows of the table of analyses made after the opening); the signature of the case is
    banded; a signature whose paper prints no coefficients (no score computed) has a cross under its column, keyed
    beside the line that counts the squares. The squares' key draws its squares in the blue the rows draw them in."""
    from idtrack_reproducibility.paper.figures import ed5_names as E

    whole = f"{BOTH}.idtrack_undated.whole"
    y = D.heading(fig, "d", _title(fig, src.words(
        "one name decides whether a published signature reproduces its association; IDTrack returns a match for "
        "every name in {aftk:" + whole + "} of {aftn:" + whole + "} signatures with a clone-based name"), left, right),
        left, top)
    h = y - bottom - 0.04
    w = right - left
    ax = blank(fig, left, bottom, w, h, xlim=(0, w), ylim=(0, h))
    try:
        scores = {(r["unit"], r["route"]): r for r in src.table(E.SCORES, fold="sealed")}
        open_ = {(r["unit"], r["route"]): r for r in src.table(E.HEADLINE_OPEN, fold="open")}
        sealed = {(r["unit"], r["route"]): r for r in src.table(E.HEADLINE_SEALED, fold="sealed")}
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    units = [(u, rows) for rows in (open_, sealed) for u in sorted(
        {u for (u, route), r in rows.items() if route == "idtrack_undated" and r["stratum"] != E.WITHOUT})]
    case = E.counter_case([u for u, rows in units if rows is sealed], scores)
    # ---- the case: one name, two genes, two fates of the published association
    x0 = INDENT
    cols = (x0, x0 + 0.84, x0 + 1.58, x0 + 2.22)
    top_y = h - 0.02
    if case and case[2]:
        unit, _, term, undated, dated = case
        cohort = sealed[(unit, "idtrack_undated")].get("published_cohort") or case[1]
        for x, head in zip(cols, ("one name", "IDTrack", "its gene", "association")):
            ax.text(x, top_y, head, fontsize=style.SIZE["small"], ha="left", va="top", color=style.SECONDARY)
        ys = (top_y - 0.2, top_y - 0.36)
        mid = (ys[0] + ys[1]) / 2
        tag = ax.text(cols[0] + 0.03, mid, term, fontsize=style.SIZE["tick"], fontweight="bold", ha="left",
                      va="center", color=style.INK, zorder=4)
        wide = D.text_width(tag)
        D.tinted(ax, cols[0], mid - 0.075, wide + 0.06, 0.15, "external", term, rounding=0.02, z=2)
        ax.text(cols[0], mid - 0.11, f"of {cohort}", fontsize=style.SIZE["small"], ha="left", va="top",
                color=style.SECONDARY)
        for yc, kind, filled, words, gene, state, fate in (
                (ys[0], "idtrack", False, "no release", undated, "whole", "not reproduced"),
                (ys[1], "idtrack", True, "names dated", dated, "again", "reproduced")):
            ax.add_patch(FancyArrowPatch((cols[0] + wide + 0.075, mid), (cols[1] - 0.02, yc), arrowstyle="-",
                                         color=style.SECONDARY, linewidth=style.LINE, zorder=1, shrinkA=0,
                                         shrinkB=0))
            D.mark(ax, cols[1] + 0.04, yc, kind, filled, 3.4)
            ax.text(cols[1] + 0.11, yc, words, fontsize=style.SIZE["tick"], ha="left", va="center",
                    color=style.INK)
            ax.text(cols[2], yc, gene, fontsize=style.SIZE["tick"], ha="left", va="center", color=style.INK,
                    fontweight="bold")
            E._signature(ax, cols[3] + 0.04, yc, state, style.HISTORY, size=4.6)
            ax.text(cols[3] + 0.12, yc, fate, fontsize=style.SIZE["tick"], ha="left", va="center", color=style.INK)
        chart_top = ys[1] - 0.2
    else:
        chart_top = top_y
    # ---- the signatures of both halves, one square each, by three routes
    label_w, pitch, row_h = 1.08, 0.092, 0.135
    grid_x = x0 + label_w
    said = ax.text(x0, chart_top, f"{len(units)} signatures, one square each", fontsize=style.SIZE["small"],
                   ha="left", va="top", color=style.SECONDARY)
    count_x = grid_x + len(units) * pitch + 0.42
    every = ax.text(count_x, chart_top, "every name", fontsize=style.SIZE["small"], ha="right", va="top",
                    color=style.SECONDARY)
    unscored = [k for k, (u, rows) in enumerate(units) if (rows.get((u, "idtrack_undated")) or {}).get("unscored")]
    if unscored:  # a signature whose paper prints no coefficients, keyed on the line of the squares' count
        at = x0 + D.text_width(said) + 0.16
        E._cross(ax, at, chart_top - 0.035)
        cross = ax.text(at + 0.06, chart_top, "no coefficients", fontsize=style.SIZE["small"], ha="left",
                        va="top", color=style.SECONDARY)
        if at + 0.06 + D.text_width(cross) > count_x - D.text_width(every) - 0.06:
            raise ValueError("panel d's key of the cross runs into the head of the counts")
    rows_top = chart_top - 0.16
    if case:  # the signature of the case: a band behind its column
        k = [u for u, _ in units].index(case[0])
        ax.add_patch(Rectangle((grid_x + k * pitch, rows_top - len(DECIDED_ROUTES) * row_h), pitch,
                               len(DECIDED_ROUTES) * row_h, facecolor=style.BAND, edgecolor="none", zorder=0))
    for i, (words, kind, dated, route, color, after) in enumerate(DECIDED_ROUTES):
        yc = rows_top - (i + 0.5) * row_h
        bold = "bold" if kind == "idtrack" else "normal"
        ax.text(grid_x - 0.17, yc, words, fontsize=style.SIZE["label"], ha="right", va="center", color=style.INK,
                fontweight=bold)
        D.mark(ax, grid_x - 0.08, yc, kind, dated, 3.3)
        got = [E._state(rows.get((u, route))) for u, rows in units]
        for k, state in enumerate(got):
            E._signature(ax, grid_x + (k + 0.5) * pitch, yc, state, color, size=4.4)
        if after:
            count = src.after(f"{BOTH}.{after}.whole")
            if (count.k, count.n) != (len(got) - got.count("short"), len(got)):
                raise ValueError(f"{BOTH}.{after}.whole counts {count.k} of {count.n}; the signatures' rows "
                                 f"{len(got) - got.count('short')} of {len(got)}")
            ax.text(count_x, yc, src.words(f"{{aftk:{BOTH}.{after}.whole}} of {{aftn:{BOTH}.{after}.whole}}"),
                    fontsize=style.SIZE["tick"], ha="right", va="center", color=style.INK, fontweight=bold)
    for k in unscored:  # every name matched, no score computed: a cross under the column
        E._cross(ax, grid_x + (k + 0.5) * pitch, rows_top - (len(DECIDED_ROUTES) - 0.5) * row_h - 0.085)
    # the key of the squares, in the blue the rows draw them in
    ky = rows_top - len(DECIDED_ROUTES) * row_h - 0.1
    x = x0
    for state, words in (("again", "association reproduced"), ("whole", "every name matched"),
                         ("short", "not every name")):
        E._signature(ax, x + 0.04, ky, state, style.HISTORY, size=4.4)
        t = ax.text(x + 0.11, ky, words, fontsize=style.SIZE["small"], ha="left", va="center",
                    color=style.SECONDARY)
        x += 0.11 + D.text_width(t) + 0.08  # the last word ends left of the counts' right edge


# ---- the sheet -------------------------------------------------------------------------------------------------------


KEY = ((("usual", False, "usual route"), ("careful", True, "careful route"), ("other", True, D.TRIANGLE[True]),
        (None, None, "another gene")),
       (("idtrack", True, D.CALLED[True]), ("idtrack", False, D.CALLED[False])))
"""The key's two lines: the routes' marks (the usual route's open diamond, the careful route's filled square, the
filled triangle of another route named in the panel) and the orange of an answer on another gene; then IDTrack's
circle, filled where it was given a date or a release (the paper's date, or the date of its names) and open where it
was given none (`draw.CALLED`)."""


def marks_key(fig, bottom: float) -> float:
    """The key of the routes' marks across the sheet with its foot at `bottom` (inches; `draw.marks_key`), its two
    lines (`KEY`) set from the sheet's left edge. Returns the height of its top."""
    h = 2 * style.LEAD["note"] + 0.02
    ax = blank(fig, 0.0, bottom, style.WIDTH, h, xlim=(0, style.WIDTH), ylim=(0, h))
    gap = 0.16
    for i, line in enumerate(KEY):
        x, y = LEFT + 0.03, h - 0.01 - (i + 0.5) * style.LEAD["note"]
        for kind, dated, words in line:
            if kind is None:
                D.verdict(ax, "another", x, y, size=4.6)
            else:
                D.mark(ax, x, y, kind, dated, 3.6)
            ax.text(x + 0.075, y, words, fontsize=style.SIZE["note"], ha="left", va="center", color=style.INK)
            x += 0.075 + D.measure(fig, words, "note") + gap
        if x - gap > RIGHT:
            raise ValueError("a line of the key of the marks does not fit the sheet's width")
    return bottom + h


@style.printed
def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner) on two columns under panel
    a: the primers' panel, the sheet's centre, over the signatures at the left; the association names down the
    right. The key of the routes' marks runs across its foot, on two lines."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    foot = marks_key(fig, bottom=0.01) + 0.07
    opening(fig, src, top=HEIGHT - 0.03, bottom=4.58)
    primers(fig, src, top=4.48, bottom=2.42, left=LEFT, right=SPLIT)
    places(fig, src, top=4.48, bottom=foot, left=SPLIT + GUTTER, right=RIGHT)
    decides(fig, src, top=2.3, bottom=foot, left=LEFT, right=SPLIT)
    return fig
