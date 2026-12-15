"""Figure 4 of the paper: names older than today's tables. A name printed years ago is read against every release,
with no release given: to the gene its primers amplify and to the gene near its variant.

- a, a name in a paper, on the shelf: the name a rule of the experiment picks first, its page with its primer pair, the
  releases at which it named its gene, the record followed to the release asked, and today's table, which holds no
  such name; under it, in the same drawing, a name that named several genes at different releases, with the lane
  of the gene its primers amplify and its answer (`opening`);
- b, the figure's centre: names printed with their primers, read by today's tables, the newest archived table that
  lists the name, a search by hand through the archives and IDTrack (`primers`);
- c, the names among them that named several genes, read without a release and dated from the paper's own names,
  and the releases a paper's names fit beside those a whole list fits (`reused`);
- d, reported names of association papers that are no approved symbol today: by the year of the paper, and by each
  of the recipe's five sources alone, the five tried in turn and IDTrack, with the names each reads to a gene far
  from the variant counted (`places`, `recipe_rows`);
- e, the same names by kind of name, and the papers whose every clone-based name is read (`kinds`; the axis of a
  share under d's rows and under e, `share_axis`);
- across the foot, the key of the routes' marks (`marks_key`). A number of the table of analyses made after the
  opening is marked † on the sheet.

`RECIPE_ROUTES`, `share_bar`, `share_axis`, `route_label` and `share_ticks` also draw Extended Data Fig. 5, which
shows the same names in full.

Sources: the experiments `uc_lncrna` and `uc_gwas` (docs/experiments), their held-out tables under `sealed/`; the
cases of panel a from `uc_lncrna`'s table of cases (open half); the rows of the table of analyses made after the
opening (`results/paper/after_opening.tsv`) where a panel prints one.
"""
from __future__ import annotations

from pathlib import Path

from matplotlib.lines import Line2D
from matplotlib.patches import Polygon, Rectangle
from matplotlib.transforms import Affine2D, ScaledTranslation

from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources, framed
from idtrack_reproducibility.target import TARGET

__all__ = ["HEADLINE", "HEIGHT", "RECIPE_ROUTES", "draw", "kinds", "marks_key", "opening", "places", "primers",
           "recipe_rows", "reused", "route_label", "share_axis", "share_bar", "share_ticks"]

HEIGHT = 5.95
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
HEADLINE = ("A name printed years ago is read against every release, with no release given: to the gene its primers "
            "amplify and to the gene near its variant.")
LEFT = style.MARGIN
RIGHT = style.WIDTH - style.MARGIN
SPLIT = 3.02
"""Where the sheet's two columns part under panel a (inches): the primers' panel and the kinds of name at its left,
the names that named several genes and the association names by year and source at its right."""
GUTTER = 0.12
"""The room between the two columns."""

CASES = "results/experiments/uc_lncrna/scores/{label}/cases.tsv"
PRIMERS = "results/experiments/sealed/uc_lncrna/scores/{label}/headline_sealed.tsv"
DATED = "results/experiments/sealed/uc_lncrna/scores/{label}/dated_sealed.tsv"
YEARS = "results/experiments/sealed/uc_gwas/scores/{label}/years_sealed.tsv"
RATES = "results/experiments/sealed/uc_gwas/scores/{label}/rates_sealed.tsv"
TREND = "results/experiments/sealed/uc_gwas/scores/{label}/trend_sealed.tsv"

NINE_IN_TEN = 0.85
"""Panel e's title says "nine times in ten" only where the printed rows of IDTrack for clone-based names and for
accessions are both at least this share (the condition the figure's plan writes at the panel)."""
COUNTED = {2: "two", 3: "three", 4: "four", 5: "five"}
"""A small count in words, as the sheet writes it."""


def _number(text: str | None) -> float:
    return float(text) if text not in ("", "nan", "None", None) else 0.0


def _one(rows: list[dict], what: str) -> dict:
    if len(rows) != 1:
        raise ValueError(f"{len(rows)} rows of {what}")
    return rows[0]


# ---- a: a name in a paper, on the shelf ----------------------------------------------------------------------------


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


def _primer_pair(ax, x: float, y: float, length: float = 5.0, gap: float = 3.5, color: str = style.INK) -> float:
    """A primer pair drawn from the data point (x, y), in points: a forward primer (a half arrow pointing right)
    and, `gap` further, a reverse one (pointing left, a hair lower), the drawing of a pair that amplifies what lies
    between them. Returns its width in points."""
    t = _pt(ax, x, y)
    for x0, sign, dy in ((0.0, 1, 0.8), (2 * length + gap, -1, -0.8)):
        x1 = x0 + sign * length
        ax.add_line(Line2D([x0, x1, x1 - sign * 1.6], [dy, dy, dy + 1.3 * sign], transform=t, color=color,
                           linewidth=0.8, solid_capstyle="butt", solid_joinstyle="miter", zorder=6, clip_on=False))
    return 2 * length + gap


def opening(fig, src: Sources, top: float, bottom: float) -> None:
    """The paper's page with the name and its primer pair; the releases at which the name named a gene, the record
    followed to the release asked, and today's table, which holds no such name; under it, in the same drawing, a
    name that named several genes at different releases: its row with each gene it named, and the lane of the gene
    its primers amplify with the record followed to the answer (drawn as followed and answered only where IDTrack,
    given no release, answers that gene: the case's column `idtrack_undated`)."""
    y = D.heading(fig, "a", "a name that no table of today holds is followed along Ensembl’s record to the gene "
                  "its primers amplify", LEFT, top)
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
    # ---- the page of a paper: the name, bold, with its primer pair
    px, py, pw, ph = 0.2, 0.16, 0.74, height - 0.18
    D.page(ax, px, py, pw, ph, corner=0.09)
    for k, share in enumerate((0.62, 0.86, 0.7)):
        ax.plot([px + 0.07, px + 0.07 + share * (pw - 0.17)], [py + ph - 0.1 - k * 0.05] * 2, color=style.HAIRLINE,
                linewidth=1.2, solid_capstyle="butt", zorder=5)
    ny = py + ph - 0.36
    ax.text(px + 0.07, ny, name, fontsize=style.SIZE["label"], fontweight="bold", ha="left", va="center",
            color=style.INK, zorder=6)
    _primer_pair(ax, px + 0.08, ny - 0.12)
    ax.text(px + 0.3, ny - 0.12, "its primers", fontsize=style.SIZE["small"], ha="left", va="center",
            color=style.SECONDARY, zorder=6)
    for k, share in enumerate((0.8, 0.5)):
        ax.plot([px + 0.07, px + 0.07 + share * (pw - 0.17)], [py + 0.16 - k * 0.05] * 2, color=style.HAIRLINE,
                linewidth=1.2, solid_capstyle="butt", zorder=5)
    ax.text(px + 0.02, py - 0.04, src.words("printed by {uc_lncrna.case_papers} papers", bare="printed by papers"),
            fontsize=style.SIZE["small"], ha="left", va="top", color=style.SECONDARY)

    # ---- the releases, each one column, from the release before the first at which either name named a gene
    lx0, lx1 = 1.42, RIGHT - 1.04
    first_release = min(r for _, r, _ in named + others) - 1
    last_release = TARGET
    lanes = blank(fig, lx0, bottom, lx1 - lx0, height, ylim=(0, height))
    axis_y = 0.19
    scale = D.ground(lanes, first_release, last_release, y=axis_y, organism=None, labels="fives")
    x = scale.x
    end = x(last_release) + 0.5
    # today's release: its volume in ink, drawn out of the shelf upwards, clear of the numbers under the shelf
    per_point = (lanes.transData.transform((1, 0))[0] - lanes.transData.transform((0, 0))[0]) * 72 / fig.dpi
    lanes.add_patch(Rectangle((-0.42 * per_point, -D.SPINE), 0.84 * per_point, D.SPINE + 2.4,
                              transform=D._points(lanes, x(last_release), axis_y), facecolor=style.INK,
                              edgecolor=style.INK, linewidth=0.6, zorder=4, clip_on=False))
    lanes.annotate(f"today’s table, release {last_release}", (x(last_release), axis_y),
                   xytext=(5.5, -D.SPINE / 2), textcoords="offset points", ha="left", va="center",
                   fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)

    # ---- the first name: the releases at which it named its gene, the record followed, today's table empty
    y1, up = height - 0.26, 0.1
    gene = named[-1][0]
    a, b = named[0][1], named[-1][2]
    D.lane(lanes, x(a) - 0.5, end, y1, born=True)
    for _, ra, rb in named:  # the name on the tint of a name, over the releases at which it named its gene
        D.tinted(lanes, x(ra) - 0.5, y1 + up - 0.045, rb - ra + 1, 0.09, "external", name, z=3)
        lanes.text((x(ra) + x(rb)) / 2, y1 + up, name, fontsize=style.SIZE["small"], fontweight="bold",
                   ha="center", va="center", color=style.INK, zorder=6)
        lanes.text((x(ra) + x(rb)) / 2, y1 + up + 0.06, f"releases {ra}–{rb}", fontsize=style.SIZE["small"],
                   ha="center", va="bottom", color=style.SECONDARY)
    lanes.text(x(a) - 1.2, y1 + up, "the name", fontsize=style.SIZE["small"], ha="right", va="center",
               color=style.SECONDARY)
    lanes.text(x(a) - 1.2, y1, "its gene", fontsize=style.SIZE["small"], ha="right", va="center",
               color=style.SECONDARY)
    D.ribbon(lanes, [x(b), end], [y1, y1], "record", "lead", z=4)
    D.knot(lanes, "read", x(b), y1, size=6.8, z=9)
    lanes.text((x(b) + end) / 2, y1 - 0.07, "Ensembl’s record", fontsize=style.SIZE["small"], ha="center",
               va="top", color=style.SECONDARY)
    D.knot(lanes, "none", x(last_release), y1 + up, size=5.4, z=8)  # today's table: no such name
    lanes.annotate("not in today’s table", (end, y1 + up), xytext=(7.0, 0), textcoords="offset points", ha="left",
                   va="center", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
    D.answer(lanes, end, y1, gene, dx=7.0, size=6.4)
    if gene == primer_gene:
        lanes.annotate("the gene its primers amplify", (end, y1), xytext=(7.0, -4.5), textcoords="offset points",
                       ha="left", va="top", fontsize=style.SIZE["small"], color=style.SECONDARY,
                       annotation_clip=False, linespacing=1.1)

    # ---- a name that named several genes at different releases (panel c counts such names), in the same drawing:
    # the name's row over the lane of the gene its primers amplify
    y2 = 0.37
    oname, ogene = other["name"], other["primer_genes"]
    lanes.text(x(first_release) - 1.2, y2 + up, oname, fontsize=style.SIZE["small"], fontweight="bold", ha="right",
               va="center", color=style.INK)
    per_in = (lanes.get_xlim()[1] - lanes.get_xlim()[0]) / (lx1 - lx0)
    held = [(ra, rb) for g, ra, rb in others if g == ogene]
    for g, ra, rb in others:
        mine = g == ogene
        D.tinted(lanes, x(ra) - 0.5, y2 + up - 0.045, rb - ra + 1, 0.09, "external" if mine else "another",
                 oname if mine else f"{oname} on {g}", z=3)
        if mine:  # the primers' gene: its span edged in the name's green (a span of one release is told from its
            # neighbour)
            lanes.add_patch(Rectangle((x(ra) - 0.5, y2 + up - 0.045), rb - ra + 1, 0.09, facecolor="none",
                                      edgecolor=style.EXTERNAL, linewidth=0.7, zorder=3.4))
        else:  # each other gene's id over its span (from its start where the id is the wider)
            label = lanes.annotate(g, ((x(ra) + x(rb)) / 2, y2 + up), xytext=(0, 6.2), textcoords="offset points",
                                   ha="center", va="center", fontsize=style.SIZE["small"], annotation_clip=False,
                                   color=style.SECONDARY)
            if D.text_width(label) * per_in > rb - ra + 1:
                label.set_ha("left")
                label.xy = (x(ra) - 0.5, y2 + up)
    D.knot(lanes, "none", x(last_release), y2 + up, size=5.4, z=8)
    lanes.annotate(f"named {COUNTED.get(len(others), 'several')} genes", (end, y2 + up), xytext=(7.0, 0),
                   textcoords="offset points", ha="left", va="center", fontsize=style.SIZE["small"],
                   color=style.SECONDARY, annotation_clip=False)
    if held:  # the lane of the primers' gene, from the first release at which the name named it; the record
        # followed from the last such release to the release asked only where IDTrack, given no release, answers
        # that gene (the case's column `idtrack_undated`)
        first, last = held[0][0], held[-1][1]
        D.lane(lanes, x(first) - 0.5, end, y2, born=True)
        if other.get("idtrack_undated") == ogene:
            D.ribbon(lanes, [x(last), end], [y2, y2], "record", "lead", z=4)
            D.knot(lanes, "read", x(last), y2, size=6.8, z=9)
            D.answer(lanes, end, y2, ogene, dx=7.0, size=6.4)
        else:
            lanes.annotate(ogene, (end, y2), xytext=(7.0, 0), textcoords="offset points", ha="left", va="center",
                           fontsize=style.SIZE["tick"], annotation_clip=False, color=style.INK)
        lanes.annotate("its primers’ gene", (end, y2), xytext=(7.0, -4.5), textcoords="offset points", ha="left",
                       va="top", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)


# ---- b: names printed with their primers --------------------------------------------------------------------------


def primers(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Route rows on the held-out names that papers print with their primers: names read right, from zero, filled by
    what the answers rest on, and the answers on another gene under each bar; the counts printed are stated keys or a
    row of the table of analyses made after the opening."""
    y = D.heading(fig, "b", D.wrap(fig, src.words(
        "given no release, IDTrack matches {uc_lncrna.primers_idtrack_right} of {uc_lncrna.primers_names} printed "
        "names to their primers’ gene",
        bare="given no release, IDTrack matches printed names to their primers’ gene"),
        right - left - 0.17, "title", True, vector=True), left, top)
    routes = (  # words, sub, kind, dated, route, the counts printed (right, another gene: a stated key, a row of the
        # table of analyses made after the opening marked †, or the count of the route's row), what the answers rest on
        ("Ensembl’s table", "of today", "usual", False, "exact_target", ("{valk:fig3.primers.today}", None), None),
        ("HGNC’s table", None, "usual", False, "hgnc", ("{uc_lncrna.primers_committee_right}", None), None),
        ("newest archive", "listing the name", "careful", True, "newest",
         ("{uc_lncrna.primers_newest_right}", "{uc_lncrna.primers_newest_wrong}"), "record"),
        ("by hand", "in the archives", "other", True, "by_hand",
         ("{aftk:after.uc_lncrna.by_hand_right}†", "after"), "record"),
        ("IDTrack", None, "idtrack", False, "idtrack_undated",
         ("{uc_lncrna.primers_idtrack_right}", "{uc_lncrna.primers_idtrack_wrong}"), "record"))
    label_w, cols_w = 0.9, 0.62
    box = (left + label_w, bottom + 0.25, right - left - label_w - cols_w, y - bottom - 0.51)
    try:
        items = []
        for words, sub, kind, dated, route, (right_text, harm_text), rests in routes:
            found = src.table(PRIMERS, fold="sealed", truth="primer", stratum="all", route=route)
            if len(found) != 1:
                raise ValueError(f"{PRIMERS}: {len(found)} rows of the route {route}")
            row = found[0]
            wrong = D.count(int(row["wrong"]))
            harm_words = {None: wrong, "after": wrong + "†"}.get(harm_text) or src.words(harm_text)
            low, high = _number(row["right_lo"]), _number(row["right_hi"])
            if high <= low:  # an interval of no width is no whisker
                low = high = None
            items.append(D.Row(words, kind, _number(row["right_share"]), _number(row["wrong_share"]), low, high,
                               dated=dated,
                               text=src.words(right_text), harm_text=harm_words, bold=kind == "idtrack",
                               rests=rests))
    except sources.Awaited as e:
        framed(fig, *box, e.what, "names matched to the primers’ gene")
        return
    ax = place(fig, *box)
    ys = D.rows(ax, items, limits=(0, 1), ticks=(0, 0.5, 1), label_width=label_w * 72 - 2,
                columns={"value": (18.0, "right\ngene"), "harm": (42.0, "another\ngene")},
                xlabel="names matched to their primers’ gene")
    ax.xaxis.labelpad = 1.0
    whiskers(ax, items, ys)
    for (_, sub, *_), yc in zip(routes, ys):  # a label's second line, close under it whatever the rows' height
        if sub:
            ax.annotate(sub, (0, yc), xytext=(-11.0, -7.6), textcoords="offset points", ha="right", va="center",
                        fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)


def whiskers(ax, items, ys) -> None:
    """Every row's whisker (`draw.rows`) drawn again with a white edge under its ink, so that it shows on a blue
    bar as on the pale track."""
    for r, yc in zip(items, ys):
        if r.low is None or r.high is None:
            continue
        ax.plot([r.low, r.high], [yc + 0.10] * 2, color=style.PAPER, linewidth=1.7, zorder=3.6,
                solid_capstyle="butt")
        for end in (r.low, r.high):
            ax.plot([end, end], [yc + 0.0, yc + 0.2], color=style.PAPER, linewidth=1.5, zorder=3.6,
                    solid_capstyle="butt")


# ---- c: what a few names can tell ------------------------------------------------------------------------------------


def _unit(ax, x: float, y: float, how: str, size: float) -> None:
    """One name of a unit chart at (x, y) inches: read to the primers' gene on Ensembl's record (blue), a tie that
    holds the primers' gene (the mark of a tie, `draw.tied`: the square open, its lower left half filled; its edge
    thin, so that the open half shows at print size), another gene (orange)."""
    if how == "tie":
        ax.add_patch(Rectangle((x - size / 2, y - size / 2), size, size, facecolor=style.PAPER,
                               edgecolor=style.HISTORY, linewidth=0.35, zorder=3))
        ax.add_patch(Polygon([(x - size / 2, y - size / 2), (x + size / 2, y - size / 2),
                              (x - size / 2, y + size / 2)], closed=True, facecolor=style.HISTORY, edgecolor="none",
                             zorder=4))
        return
    face = {"right": style.HISTORY, "another": style.EVENT}[how]
    ax.add_patch(Rectangle((x - size / 2, y - size / 2), size, size, facecolor=face, edgecolor=face, linewidth=0.0,
                           zorder=3))


def reused(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Two unit charts of the held-out names that named several genes, read with no release given and dated from the
    paper's own names, each kind of answer on rows of its own with its count beside it (a second cue to the hue);
    under them why a paper's names date loosely: the releases they fit (the median width of the band a paper's names
    date to, a row of the table of analyses made after the opening) beside the one or two releases a whole list
    fits, as two bars on one scale of releases. A number of that table is marked †."""
    y = D.heading(fig, "c", D.wrap(fig, src.words(
        "names that named several genes:\n{uc_lncrna.primers_reused_undated_right} of "
        "{uc_lncrna.primers_reused_names} matched",
        bare="names that named several genes, matched to the primers’ gene"), right - left - 0.17, "title", True,
        vector=True), left, top)
    h = y - bottom - 0.05
    ax = blank(fig, left, bottom, right - left, h, xlim=(0, right - left), ylim=(0, h))
    try:
        row = src.table(DATED, fold="sealed", truth="primer", lines="reused")[0]
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    charts = (("given no release", (
                  ("right", int(row["undated_right"]), "{uc_lncrna.primers_reused_undated_right}", "right"),
                  ("another", int(row["undated_wrong"]), "{aftk:after.uc_lncrna.reused_undated_another}†",
                   "another gene"))),
              ("dated from the paper’s own names", (
                  ("right", int(row["dated_right"]), "{uc_lncrna.primers_reused_dated_right}", "right"),
                  ("tie", int(row["dated_tie"]), "{aftk:after.uc_lncrna.reused_dated_tie}†", "a tie that holds it"),
                  ("another", int(row["dated_wrong"]), "{aftk:after.uc_lncrna.reused_dated_another}†",
                   "another gene"))))
    columns, pitch, size = 21, 0.049, 0.042
    x0 = 0.16
    kx = x0 + columns * pitch + 0.06
    yy = h
    for head, groups in charts:
        ax.text(x0, yy, head, fontsize=style.SIZE["small"], fontweight="bold", ha="left", va="top", color=style.INK)
        yy -= 0.12
        for how, count, text, words in groups:
            lines = (count - 1) // columns + 1
            for k in range(count):
                r, c = divmod(k, columns)
                _unit(ax, x0 + (c + 0.5) * pitch, yy - (r + 0.5) * pitch, how, size)
            ax.text(kx, yy - 0.5 * pitch, f"{src.words(text)} {words}", fontsize=style.SIZE["small"], ha="left",
                    va="center", color=style.INK)
            yy -= max(lines * pitch, 0.075) + 0.026
        yy -= 0.05
    # why the paper's own names date loosely: the releases they fit, beside those a whole list fits
    name = "after.uc_lncrna.band_width_median"
    if name not in src.after_rows:
        return
    median = src.after(name).value
    bars = (("a paper’s names", median, src.words(f"fit {{aft:{name}}}† releases"), style.MUTED),
            ("a whole list", 2.0, "one or two", style.INK))  # one or two releases: drawn at its widest
    bx = x0 + max(D.measure(fig, words, "small") for words, *_ in bars) + 0.06
    room = (right - left) - bx - max(D.measure(fig, value, "small") for _, _, value, _ in bars) - 0.07
    unit = room / max(length for _, length, _, _ in bars)
    for k, (words, length, value, face) in enumerate(bars):
        yc = yy - 0.035 - k * 0.092
        ax.text(x0, yc, words, fontsize=style.SIZE["small"], ha="left", va="center", color=style.INK)
        ax.add_patch(Rectangle((bx, yc - 0.024), length * unit, 0.048, facecolor=face, edgecolor="none", zorder=2))
        ax.text(bx + length * unit + 0.04, yc, value, fontsize=style.SIZE["small"], ha="left", va="center",
                color=style.INK)


# ---- d: names in association papers, by year and by source ---------------------------------------------------------


def share_bar(ax, yc: float, share: float, low: float, high: float, harm: float, kind: str, rests: str | None,
              tie: float = 0.0, h: float = 0.34) -> None:
    """One route's row on an axis whose x is a share (0 to 1) and whose rows are one unit tall: the pale track, the
    bar from zero filled by what its answers rest on (blue for Ensembl's record, else the route's grey), a tie that
    holds the right gene after it as the mark of a tie (`draw.tied`: the box half filled on its diagonal), the
    interval as a whisker over the bar and the answers on another gene as a thin orange bar under it."""
    ax.add_patch(Rectangle((0, yc - h / 2), 1, h, facecolor=style.LANE, edgecolor="none", zorder=1))
    ax.add_patch(Rectangle((0, yc - h / 2), share, h, zorder=2, edgecolor="none",
                           facecolor=style.HISTORY if rests == "record" else style.ROUTE_GREY[kind]))
    if tie > 0:  # a tie that holds the right gene: the box half filled on its diagonal, in the hue of the record
        D.tied(ax, share, yc - h / 2, tie, h, color=style.HISTORY, z=2)
    if high > low:
        ax.plot([low, high], [yc + 0.06] * 2, color=style.INK, linewidth=style.LINE, zorder=4, solid_capstyle="butt")
        for end in (low, high):
            ax.plot([end, end], [yc - 0.02, yc + 0.14], color=style.INK, linewidth=style.LINE, zorder=4,
                    solid_capstyle="butt")
    if harm > 0:
        ax.add_patch(Rectangle((0, yc - h / 2 - 0.16), harm, 0.13, facecolor=style.HARM, edgecolor="none", zorder=2))


def route_label(ax, x: float, yc: float, words: str, sub: str | None, kind: str, dated: bool, bold: bool = False,
                dx: float = -3.0, room: float = 0.0) -> None:
    """A route's label left of (x, yc) of `ax`: its mark `dx` points left of the point, its words left of the mark
    (`room` points further, for a numeral between them) and, under them, its second line in grey."""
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
    (1, "an Ensembl gene id, walked", "an Ensembl gene id", "other", True, "ensembl_id", "record", None),
    (2, "HGNC’s table", "HGNC’s table", "usual", False, "committee", None, "uc_gwas.committee_share"),
    (3, "a placeholder, by NCBI’s history", "NCBI’s history", "other", True, "loc_ncbi", None, None),
    (4, "the table of the paper’s release", "the paper’s release", "other", True, "release_aware", "record", None),
    (5, "the nearest archived table", "the nearest archive", "other", True, "archive_nearest", "record", None),
    (None, "the five tried in turn", "the five in turn", "careful", True, "composite", None, "uc_gwas.recipe_share"),
    (None, "IDTrack, given the paper’s date", "IDTrack", "idtrack", True, "idtrack_date", "record",
     "uc_gwas.idtrack_share"))
"""The rows of `recipe_rows`: the recipe's five sources in the order it tries them, the five tried in turn, IDTrack."""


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
    """The held-out association names read by each of the recipe's five sources alone, by the five tried in turn and
    by IDTrack, as rows of an axis in `box` (left, bottom, width, height, inches; the labels `label_w` inches left of
    it, in their short words): the share within a megabase of its lead variant from zero, with its interval, on a
    ruled axis (`share_axis`), and the names read to a gene far from it in orange under the bar. Right of the bars
    two columns, each under its head: the share near (`value_w` inches wide; a stated key where one states it, else
    the share of the experiment's table) and the names far, counted (`count_w` inches; the experiment's table), since
    their bar is too short to be read."""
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
            route_label(ax, 0, yc, words, None, kind, dated, bold=bold)
            shown = src.words(f"{{valc:{key}}}%", bare="") if key else D.percent(_number(row["right_1mb_share"]), 1)
            for text, at in ((shown, value_w), (D.count(int(row["far"])), value_w + count_w)):
                if text:
                    ax.annotate(text, (1, yc), xytext=(at * 72, 0), textcoords="offset points", ha="right",
                                va="center", fontsize=style.SIZE["small"], color=style.INK,
                                fontweight="bold" if bold else "normal", annotation_clip=False)
            if step is None and i and RECIPE_ROUTES[i - 1][0]:  # a hairline between the sources and what tries them
                ax.plot([-label_w / box[2], 1 + (value_w + count_w) / box[2]], [yc + 0.5] * 2, color=style.HAIRLINE,
                        linewidth=style.LINE, clip_on=False, zorder=0)
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    for head, at in (("near", value_w), ("far", value_w + count_w)):
        ax.annotate(head, (1, n), xytext=(at * 72, 1.0), textcoords="offset points", ha="right", va="bottom",
                    fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
    share_axis(ax)


def places(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The share of held-out names read to a gene near the paper's lead variant: by the year of the paper, for the
    committee's checker (with its fitted slope), the recipe of five sources and IDTrack, the names of each year to
    scale over the plot; under it, the same names by each of the recipe's five sources alone, by the five tried in
    turn and by IDTrack, with the names each reads to a gene far from the variant counted (`recipe_rows`)."""
    y = D.heading(fig, "d", D.wrap(fig, src.words(
        "IDTrack matches {valc:uc_gwas.idtrack_share}% of names that are no approved symbol; five sources in turn "
        "{valc:uc_gwas.recipe_share}%",
        bare="IDTrack matches names that are no approved symbol as five sources tried in turn do"),
        right - left - 0.17, "title", True, vector=True), left, top)
    rows_h, strip_h, clear = 1.04, 0.11, 0.07
    plot_left = left + 0.42
    width = right - plot_left - 0.05
    base = bottom + rows_h + 0.41
    plot_top = y - 0.05 - strip_h - clear
    ax = place(fig, plot_left, base, width, plot_top - base)
    ax.set_ylim(0, 1.0)
    ax.set_yticks([0, 0.5, 1.0])
    ax.set_yticklabels([D.percent(t) for t in (0, 0.5, 1.0)])
    ax.set_ylabel("matched near its lead variant", labelpad=1.5)
    style.quiet(ax)
    routes = (("committee", "usual", False), ("composite", "careful", True), ("idtrack_date", "idtrack", True))
    try:
        for route, kind, dated in routes:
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
                # the slope, in the room under the line, led to it from where the route's own points lie
                # farthest above the line, so that the leader crosses none of them
                def over(year: float) -> float:
                    k = max(j for j, x in enumerate(xs) if x <= year)
                    part = (year - xs[k]) / (xs[k + 1] - xs[k])
                    return ys[k] + part * (ys[k + 1] - ys[k]) - (share + slope * (year - mean_year))

                at = max((x + 0.5 for x in xs[2:len(xs) // 2]), key=over)
                on = share + slope * (at - mean_year)
                ax.annotate(src.words("{valc:uc_gwas.committee_trend_points} points a year",
                                      bare="the fitted slope"), (at, on), xytext=(4.0, -17.0),
                            textcoords="offset points", ha="right", va="top", fontsize=style.SIZE["small"],
                            color=style.INK, arrowprops={"arrowstyle": "-", "color": style.SECONDARY,
                                                         "lw": style.LINE, "shrinkA": 1.0, "shrinkB": 0.0,
                                                         "relpos": (0.9, 1.0)})
            # the recipe's and IDTrack's lines lie close: each is set a sixth of a year to its side, enough to tell
            # the two marks of a year apart and too little to read as a delay
            dodge = {"composite": -0.16, "idtrack_date": 0.16}.get(route, 0.0)
            D.series(ax, [x + dodge for x in xs], ys, kind, dated, size=2.6,
                     weight="focus" if kind == "idtrack" else "context")
        ax.set_xlim(min(xs) - 0.6, max(xs) + 0.6)
        ax.set_xticks([t for t in (2006, 2010, 2014, 2018, 2021) if min(xs) <= t <= max(xs)])
        ax.set_xlabel("year of the paper", labelpad=0.5)
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    # the names of each year, to scale, over the plot and clear of its 100% line: what each year's point rests on
    counts = {int(r["year"]): _number(r["units"]) for r in rows}
    sx = blank(fig, plot_left, plot_top + clear, width, strip_h, xlim=ax.get_xlim(),
               ylim=(0, max(counts.values())))
    for year, units_ in counts.items():
        sx.add_patch(Rectangle((year - 0.36, 0), 0.72, units_, facecolor=style.MUTED, edgecolor="none"))
    # the strip's scale: the names it holds, where the stated count of the names is the sum of its years
    stated = src.raw("uc_gwas.names")
    words = (src.words("{uc_gwas.names} names, by year") if stated and float(stated) == sum(counts.values())
             else "names per year")
    sx.annotate(words, (min(xs) + 0.6, 0), xytext=(0, 1.5), textcoords="offset points", ha="left",
                va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
    # ---- by source: each of the recipe's five alone, the five in turn, IDTrack
    label_w, value_w, count_w = 0.95, 0.27, 0.2
    recipe_rows(fig, src, (left + label_w, bottom + 0.22, right - left - label_w - value_w - count_w, rows_h - 0.22),
                label_w, value_w, count_w)
    # the thin orange bar under a row, named once: the names read to a gene far from the variant, which the last
    # column counts
    kax = blank(fig, left, bottom, label_w, 0.2, xlim=(0, label_w), ylim=(0, 0.2))
    kax.add_patch(Rectangle((0.02, 0.085), 0.09, 0.03, facecolor=style.HARM, edgecolor="none"))
    kax.text(0.14, 0.1, "far from the variant", fontsize=style.SIZE["small"], ha="left", va="center",
             color=style.SECONDARY)


# ---- e: by the kind of name ------------------------------------------------------------------------------------------


def kinds(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Small multiples, one a kind of name: three marks on a share axis from zero (the committee's checker, the
    recipe of five sources, IDTrack), each value read from the table of analyses made after the opening (the title
    marked †) and printed inside its track; under them the papers whose every clone-based name is read, by IDTrack
    and by the committee's checker."""
    printed = [float(src.words(f"{{aft:{n}}}").rstrip("%")) / 100 for n in
               ("after.uc_gwas.clone.idtrack_date", "after.uc_gwas.accession.idtrack_date")]
    words = ("are matched to a gene near the variant nine times in ten" if all(p >= NINE_IN_TEN for p in printed)
             else "matched to a gene near the variant")
    y = D.heading(fig, "e", D.wrap(fig, "clone-based names and accessions " + words + "†", right - left - 0.17,
                                   "title", True, vector=True), left, top, "the names of d")
    multiples = (("clone-based", "clone"), ("accessions", "accession"), ("cDNA names", "cdna"),
                 ("NCBI placeholders", "loc"))
    routes = (("HGNC’s table", None, "usual", False, "committee"),
              ("the five in turn", None, "careful", True, "composite"),
              ("IDTrack", None, "idtrack", True, "idtrack_date"))
    label_w, gap = 0.6, 0.05
    width = (right - left - label_w) / len(multiples)
    block_h = 0.5
    plot_top = y - 0.25
    base = bottom + block_h + 0.2
    track = width - gap
    pad = 0.07  # the track runs this share past 0 and 100%, so that a mark at an end stands inside it
    for j, (head, kind_) in enumerate(multiples):
        x0 = left + label_w + j * width
        ax = place(fig, x0, base, track, plot_top - base)
        ax.set_xlim(-pad, 1 + pad)
        ax.set_ylim(0, len(routes))
        share_axis(ax, labels=False)  # each axis its ends, written inside its own width: neighbours stay apart
        share_ticks(ax, (0, 1), under=4.0)
        ax.annotate(head, (-pad, len(routes)), xytext=(0, 10.5), textcoords="offset points", ha="left", va="bottom",
                    fontsize=style.SIZE["small"], fontweight="bold", color=style.INK, annotation_clip=False)
        ax.annotate(src.words(f"{{aftn:after.uc_gwas.{kind_}.idtrack_date}}"),
                    (-pad, len(routes)), xytext=(0, 3.0), textcoords="offset points",
                    ha="left", va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY,
                    annotation_clip=False)
        for i, (words, sub, kind, dated, route) in enumerate(routes):
            yc = len(routes) - i - 0.5
            got = src.after(f"after.uc_gwas.{kind_}.{route}")
            ax.add_patch(Rectangle((-pad, yc - 0.27), 1 + 2 * pad, 0.54, facecolor=style.LANE, edgecolor="none",
                                   zorder=1))
            low, high = got.low if got.low is not None else got.value, got.high if got.high is not None else got.value
            # the interval with ends taller than the mark, so that an interval narrower than its mark is seen
            ax.plot([low, high], [yc, yc], color=style.INK, linewidth=style.LINE, zorder=3)
            for end in (low, high):
                ax.plot([end, end], [yc - 0.135, yc + 0.135], color=style.INK, linewidth=0.45, zorder=3,
                        solid_capstyle="butt")
            D.mark(ax, got.value, yc, kind, dated, 3.0)
            text = src.words(f"{{aft:after.uc_gwas.{kind_}.{route}}}")
            if text.endswith("%") and "." not in text:  # one decimal, as its neighbours print
                text = f"{100 * got.value:.1f}%"
            bold = kind == "idtrack"
            # the value inside its track: at its start, left of the interval, where it has room, else at its end,
            # right of the interval, else at its start over the track's ground
            need = (D.measure(fig, text, "small", bold) + 0.07) / track * (1 + 2 * pad) - pad
            at_end = min(low, got.value) < need and 1 - max(high, got.value) >= need
            ax.annotate(text, (1.0 + pad if at_end else -pad, yc), xytext=(-1.5 if at_end else 1.5, 0),
                        textcoords="offset points", ha="right" if at_end else "left", va="center_baseline",
                        fontsize=style.SIZE["small"], color=style.INK, fontweight="bold" if bold else "normal",
                        annotation_clip=False, zorder=5)
            if j == 0:
                ax.annotate(words, (-pad, yc + (0.16 if sub else 0.0)), xytext=(-4.0, 0), textcoords="offset points",
                            ha="right", va="center", fontsize=style.SIZE["small"], color=style.INK,
                            annotation_clip=False, fontweight="bold" if kind == "idtrack" else "normal")
                if sub:
                    ax.annotate(sub, (-pad, yc - 0.16), xytext=(-4.0, 0), textcoords="offset points", ha="right",
                                va="center", fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)
    # ---- under them: the papers whose every clone-based name is read
    ax = blank(fig, left, bottom, right - left, block_h, xlim=(0, right - left), ylim=(0, block_h))
    ax.text(0.16, block_h, "papers whose clone-based names are all read",
            fontsize=style.SIZE["small"], fontweight="bold", ha="left", va="top", color=style.INK)
    path = "results/experiments/sealed/uc_gwas/scores/{label}/papers_sealed.tsv"
    try:
        papers = int(src.table(path, route="idtrack_date", scope="sealed", subset="changed_kind_clone")[0]["papers"])
        rows = (("IDTrack", "idtrack", True, "idtrack_date", "{uc_gwas.papers_all_read_idtrack}"),
                ("HGNC’s table", "usual", False, "committee", "{uc_gwas.papers_all_read_today}"))
        bar_x = 0.16 + D.measure(fig, rows[1][0], "small") + 0.17
        bar_w = (right - left) - bar_x - 0.62
        for i, (words, kind, dated, route, text) in enumerate(rows):
            got = int(src.table(path, route=route, scope="sealed", subset="changed_kind_clone")[0][
                "every_unit_answered"])
            yc = block_h - 0.21 - i * 0.16
            bold = "bold" if kind == "idtrack" else "normal"
            ax.text(0.16, yc, words, fontsize=style.SIZE["small"], ha="left", va="center", color=style.INK,
                    fontweight=bold)
            D.mark(ax, bar_x - 0.05, yc, kind, dated, 3.2)
            ax.add_patch(Rectangle((bar_x, yc - 0.03), bar_w, 0.06, facecolor=style.LANE, edgecolor="none"))
            ax.add_patch(Rectangle((bar_x, yc - 0.03), bar_w * got / papers, 0.06,
                                   facecolor=style.HISTORY if kind == "idtrack" else style.ROUTE_GREY[kind],
                                   edgecolor="none"))
            ax.text(bar_x + bar_w + 0.06, yc, src.words(f"{text} of {{uc_gwas.papers_clone_based}}"),
                    fontsize=style.SIZE["small"], ha="left", va="center", color=style.INK, fontweight=bold)
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)


# ---- the sheet -------------------------------------------------------------------------------------------------------


def marks_key(fig, bottom: float) -> float:
    """The key of the routes' marks across the sheet with its foot at `bottom` (inches; `draw.marks_key`, one line
    or two): the usual route's open diamond, the careful route's filled square, the filled triangle of another route
    named in its panel (`draw.TRIANGLE`), and IDTrack's circle (`draw.CALLED`), filled where it was given the paper's
    date and open where it was given no release. Returns the height of its top."""
    return D.marks_key(fig, bottom, (("usual", False, "the usual route"), ("careful", True, "the careful route"),
                                     ("other", True, "another route"),
                                     ("idtrack", True, "IDTrack, at the paper’s date"),
                                     ("idtrack", False, D.CALLED[False])), LEFT + 0.05)


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner) on two columns under panel
    a: the primers' panel, the figure's centre, over the kinds of name at the left; the names that named several
    genes over the association names at the right. The key of the routes' marks runs across its foot."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    foot = marks_key(fig, bottom=0.0) + 0.06
    opening(fig, src, top=HEIGHT - 0.03, bottom=4.74)
    primers(fig, src, top=4.64, bottom=2.52, left=LEFT, right=SPLIT)
    reused(fig, src, top=4.64, bottom=3.12, left=SPLIT + GUTTER, right=RIGHT)
    places(fig, src, top=3.04, bottom=foot, left=SPLIT + GUTTER, right=RIGHT)
    kinds(fig, src, top=2.40, bottom=foot, left=LEFT, right=SPLIT)
    return fig
