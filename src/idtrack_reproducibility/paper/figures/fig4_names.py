"""Figure 4 of the paper: names older than today's tables. A name printed years ago is read against every release,
with no release given: to the gene its primers amplify, to the gene near its variant, to a signature that computes
again.

- a, a name in a paper, on the shelf: the name a rule of the experiment picks first, its page with its primer pair, the
  releases at which it named its gene, the record followed to the release asked, and today's table, which holds no
  such name; under it a name that named three genes at different releases (`opening`);
- b, names printed with their primers, read by today's tables, the newest archived table that lists the name, a
  search by hand through the archives and IDTrack (`primers`);
- c, reported names of association papers that are no approved symbol today, by the year of the paper, and over
  every year (`places`);
- d, published signatures computed again, one glyph a signature with two states: computed whole, and the published
  association found again (`signatures`);
- e, what a few names can tell: names that named several genes, read without a release and dated from the paper's
  own names (`reused`);
- f, association names by kind of name (`kinds`);
- across the foot, the key of the routes' marks (`marks_key`). A number of the table of analyses made after the
  opening is marked † on the sheet.

Sources: the experiments `uc_lncrna` and `uc_gwas` (docs/experiments), their held-out tables under `sealed/`; the
case of panel a from `uc_lncrna`'s table of cases (open half); the rows of the table of analyses made after the
opening (`results/paper/after_opening.tsv`) where a panel prints one.
"""
from __future__ import annotations

from pathlib import Path

from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.transforms import Affine2D, ScaledTranslation

from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources, framed
from idtrack_reproducibility.target import TARGET

__all__ = ["HEADLINE", "HEIGHT", "draw", "kinds", "marks_key", "opening", "places", "primers", "reused",
           "signatures"]

HEIGHT = 5.95
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
HEADLINE = ("A name printed years ago is read against every release, with no release given: to the gene its primers "
            "amplify, to the gene near its variant, to a signature that computes again.")
LEFT = style.MARGIN
RIGHT = style.WIDTH - style.MARGIN

CASES = "results/experiments/uc_lncrna/scores/{label}/cases.tsv"
PRIMERS = "results/experiments/sealed/uc_lncrna/scores/{label}/headline_sealed.tsv"
DATED = "results/experiments/sealed/uc_lncrna/scores/{label}/dated_sealed.tsv"
SIGNATURES = "results/experiments/sealed/uc_lncrna/signatures/{label}/summary_sealed.tsv"
YEARS = "results/experiments/sealed/uc_gwas/scores/{label}/years_sealed.tsv"
RATES = "results/experiments/sealed/uc_gwas/scores/{label}/rates_sealed.tsv"
TREND = "results/experiments/sealed/uc_gwas/scores/{label}/trend_sealed.tsv"

NINE_IN_TEN = 0.85
"""Panel f's title says "nine times in ten" only where the printed rows of IDTrack for clone-based names and for
accessions are both at least this share (the condition the figure's plan writes at the panel)."""
CLONE = ("clone", "cited_and_clone")
"""The classes of signature written with a clone-based name (the experiment's `signature_class`): panel d's first
group, as the stated keys `uc_lncrna.signatures*` read them."""


def _number(text: str) -> float:
    return float(text) if text not in ("", "nan", "None") else 0.0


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
    followed to the release asked, and today's table, which holds no such name; under it, a name that named three
    genes at different releases."""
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
    scale = D.ground(lanes, first_release, last_release, y=axis_y, organism=None, labels="fives",
                     marked={last_release: "dated"})
    x = scale.x
    end = x(last_release) + 0.5
    lanes.annotate(f"today’s table,\nrelease {last_release}", (x(last_release), axis_y), xytext=(5.5, -1.0),
                   textcoords="offset points", ha="left", va="top", fontsize=style.SIZE["small"],
                   color=style.SECONDARY, annotation_clip=False, linespacing=1.1)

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

    # ---- a name that named three genes at different releases (panel e counts such names)
    y2 = 0.43
    oname, ogene = other["name"], other["primer_genes"]
    lanes.plot([x(first_release) - 0.5, end], [y2, y2], color=style.HAIRLINE, linewidth=style.LINE, zorder=1)
    lanes.text(x(first_release) - 1.2, y2, oname, fontsize=style.SIZE["small"], fontweight="bold", ha="right",
               va="center", color=style.INK)
    per_in = (lanes.get_xlim()[1] - lanes.get_xlim()[0]) / (lx1 - lx0)
    for g, ra, rb in others:
        mine = g == ogene
        D.tinted(lanes, x(ra) - 0.5, y2 - 0.045, rb - ra + 1, 0.09, "external" if mine else "another",
                 oname if mine else f"{oname} on {g}", z=3)
        # each other gene's id over its span (from its start where the id is the wider); the primers' gene's id
        # under its span, joined to it by a tick, and followed by the pair
        if mine:
            label = lanes.annotate(g, (x(ra) - 0.5, y2), xytext=(0, -9.0), textcoords="offset points", ha="left",
                                   va="center", fontsize=style.SIZE["small"], annotation_clip=False, color=style.INK,
                                   fontweight="bold")
            lanes.plot([(x(ra) + x(rb)) / 2] * 2, [y2 - 0.045, y2 - 9.0 / 72 + 0.035], color=style.INK,
                       linewidth=0.5, zorder=4, solid_capstyle="butt")
            _primer_pair(lanes, x(ra) - 0.5 + (D.text_width(label) + 0.04) * per_in, y2 - 9.0 / 72)
        else:
            label = lanes.annotate(g, ((x(ra) + x(rb)) / 2, y2), xytext=(0, 6.2), textcoords="offset points",
                                   ha="center", va="center", fontsize=style.SIZE["small"], annotation_clip=False,
                                   color=style.SECONDARY)
            if D.text_width(label) * per_in > rb - ra + 1:
                label.set_ha("left")
                label.xy = (x(ra) - 0.5, y2)
    D.knot(lanes, "none", x(last_release), y2, size=5.4, z=8)
    lanes.annotate("a name that named three\ngenes at different releases", (end, y2), xytext=(7.0, 0),
                   textcoords="offset points", ha="left", va="center", fontsize=style.SIZE["small"],
                   color=style.SECONDARY, annotation_clip=False, linespacing=1.1)


# ---- b: names printed with their primers --------------------------------------------------------------------------


def primers(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Route rows on the held-out names that papers print with their primers: names read right, from zero, filled by
    what the answers rest on, and the answers on another gene under each bar; the counts printed are stated keys or a
    row of the table of analyses made after the opening."""
    y = D.heading(fig, "b", src.words(
        "IDTrack matches {uc_lncrna.primers_idtrack_right} of {uc_lncrna.primers_names}\nnames printed with primers "
        "to the\nprimers’ gene, given no release",
        bare="IDTrack matches names printed\nwith primers to the primers’\ngene, given no release"),
        left, top)
    routes = (  # words, sub, kind, dated, route, the counts printed (right, another gene: a stated key, a row of the
        # table of analyses made after the opening marked †, or the count of the route's row), what the answers rest on
        ("Ensembl’s table", "of today", "usual", False, "exact_target", ("{valk:fig3.primers.today}", None), None),
        ("HGNC’s table", None, "usual", False, "hgnc", ("{uc_lncrna.primers_committee_right}", None), None),
        ("newest archive", "listing the name", "careful", True, "newest",
         ("{uc_lncrna.primers_newest_right}", "{uc_lncrna.primers_newest_wrong}"), "record"),
        ("by hand", "in the archives", "other", True, "by_hand",
         ("{aftk:after.uc_lncrna.by_hand_right}†", "after"), "record"),
        ("IDTrack", "given no release", "idtrack", False, "idtrack_undated",
         ("{uc_lncrna.primers_idtrack_right}", "{uc_lncrna.primers_idtrack_wrong}"), "record"))
    label_w, cols_w = 0.8, 0.56
    box = (left + label_w, bottom + 0.3, right - left - label_w - cols_w, y - bottom - 0.6)
    try:
        items = []
        for words, sub, kind, dated, route, (right_text, harm_text), rests in routes:
            found = src.table(PRIMERS, fold="sealed", truth="primer", stratum="all", route=route)
            if len(found) != 1:
                raise ValueError(f"{PRIMERS}: {len(found)} rows of the route {route}")
            row = found[0]
            wrong = D.count(int(row["wrong"]))
            harm_words = {None: wrong, "after": wrong + "†"}.get(harm_text) or src.words(harm_text)
            items.append(D.Row(words, kind, _number(row["right_share"]), _number(row["wrong_share"]),
                               _number(row["right_lo"]), _number(row["right_hi"]), dated=dated, sub=sub,
                               text=src.words(right_text), harm_text=harm_words, bold=kind == "idtrack",
                               rests=rests))
    except sources.Awaited as e:
        framed(fig, *box, e.what, "names matched to the primers’ gene")
        return
    ax = place(fig, *box)
    ys = D.rows(ax, items, limits=(0, 1), ticks=(0, 1), label_width=label_w * 72 - 2,
                columns={"value": (17.0, "right\ngene"), "harm": (40.0, "another\ngene")})
    whiskers(ax, items, ys)
    ax.set_xlabel("matched to the primers’ gene", labelpad=2.5)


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


# ---- c: names in association papers --------------------------------------------------------------------------------


def places(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The share of held-out names read to a gene near the paper's lead variant, by the year of the paper, for the
    committee's checker (with its fitted slope), the recipe of five sources and IDTrack; under it the three shares
    over every year, with the names each of the two reads far from the variant where the other does not."""
    y = D.heading(fig, "c", src.words(
        "IDTrack matches {valc:uc_gwas.idtrack_share}% of names\nthat are no approved symbol to a\ngene near its "
        "lead variant,\nHGNC’s table {valc:uc_gwas.committee_share}%",
        bare="IDTrack matches more names that\nare no approved symbol to a gene\nnear its lead variant than HGNC’s "
             "table"),
        left, top)
    rows_h = 0.6
    plot_left = left + 0.27
    series_bottom = bottom + rows_h + 0.25
    ax = place(fig, plot_left, series_bottom, right - plot_left - 0.04, y - series_bottom - 0.07)
    ax.set_ylim(0, 1.0)
    ax.set_yticks([0, 0.5, 1.0])
    ax.set_yticklabels([D.percent(t) for t in (0, 0.5, 1.0)])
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
                at = (x0 + 2 * x1) / 3
                ax.annotate(src.words("{valc:uc_gwas.committee_trend_points} points a year",
                                      bare="the fitted slope"),
                            (at, share + slope * (at - mean_year)), xytext=(0, -9.0), textcoords="offset points",
                            ha="center", va="top", fontsize=style.SIZE["small"], color=style.INK)
            # the recipe's and IDTrack's lines lie close: each is set a fifth of a year to its side, so that both
            # show at print size
            dodge = {"composite": -0.2, "idtrack_date": 0.2}.get(route, 0.0)
            D.series(ax, [x + dodge for x in xs], ys, kind, dated, size=2.6,
                     weight="focus" if kind == "idtrack" else "context")
        first = rows[0]  # the first year holds few names: its count stands beside its points
        ax.annotate(f"{first['year']}: {D.count(int(first['units']))} names", (int(first["year"]) + 0.5, 1.0),
                    xytext=(2.0, -0.5), textcoords="offset points", ha="left", va="top",
                    fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
        ax.set_xlim(min(xs) - 0.6, max(xs) + 0.6)
        ax.set_xticks([t for t in (2006, 2010, 2014, 2018, 2021) if min(xs) <= t <= max(xs)])
        ax.set_xlabel("year of the paper", labelpad=0.5)
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    # ---- over every year: the three shares with their intervals; under the two that read beyond the committee,
    # the names each reads to a gene far from the variant where the other reads the right gene or none
    over = (("HGNC’s table", "usual", False, "committee", "uc_gwas.committee_share", None),
            ("a recipe of five sources", "careful", True, "composite", "uc_gwas.recipe_share",
             "{uc_gwas.recipe_far}"),
            ("IDTrack", "idtrack", True, "idtrack_date", "uc_gwas.idtrack_share", "{uc_gwas.idtrack_far}"))
    label_w, bar_w = 0.86, 0.3
    rx = blank(fig, left, bottom, right - left, rows_h, xlim=(0, right - left), ylim=(0, rows_h))
    pitch = (rows_h - 0.1) / len(over)
    rx.text(label_w, rows_h, "over every year", fontsize=style.SIZE["small"], ha="left", va="top",
            color=style.SECONDARY)
    biggest = max(_number(src.words(f).replace(",", "")) for *_, f in over if f) or 1.0
    for i, (words, kind, dated, route, key, far) in enumerate(over):
        yc = rows_h - 0.1 - (i + 0.35) * pitch
        row = src.table(RATES, route=route, scope="sealed", subset="changed")[0]
        share, low, high = (_number(row[c]) for c in ("right_1mb_share", "right_1mb_lo", "right_1mb_hi"))
        bold = "bold" if kind == "idtrack" else "normal"
        first, _, second = words.partition("\n")  # a second line of the label stands where a count stands below
        rx.text(label_w - 0.12, yc, first, fontsize=style.SIZE["small"], ha="right", va="center", color=style.INK,
                fontweight=bold)
        if second:
            rx.text(label_w - 0.12, yc - 0.068, second, fontsize=style.SIZE["small"], ha="right", va="center",
                    color=style.INK, fontweight=bold)
        D.mark(rx, label_w - 0.055, yc, kind, dated, 3.3)
        rx.add_patch(Rectangle((label_w, yc - 0.03), bar_w, 0.06, facecolor=style.LANE, edgecolor="none", zorder=1))
        rx.add_patch(Rectangle((label_w, yc - 0.03), bar_w * share, 0.06, zorder=2, edgecolor="none",
                               facecolor=style.HISTORY if kind == "idtrack" else style.ROUTE_GREY[kind]))
        rx.plot([label_w + bar_w * low, label_w + bar_w * high], [yc + 0.005] * 2, color=style.PAPER,
                linewidth=1.3, zorder=2.6, solid_capstyle="butt")  # a white edge, so that it shows on the bar
        rx.plot([label_w + bar_w * low, label_w + bar_w * high], [yc + 0.005] * 2, color=style.INK,
                linewidth=style.LINE, zorder=3)
        rx.text(label_w + bar_w + 0.04, yc, src.words(f"{{valc:{key}}}% ({{vallow:{key}}}–{{valhigh:{key}}})",
                                                      bare=""),
                fontsize=style.SIZE["small"], ha="left", va="center", color=style.INK, fontweight=bold)
        if far:  # under the bar, on a scale of its own (a count); the count under the row's label
            count = _number(src.words(far).replace(",", ""))
            rx.add_patch(Rectangle((label_w, yc - 0.062), max(0.006, 0.14 * count / biggest), 0.02,
                                   facecolor=style.HARM, edgecolor="none", zorder=2))
            rx.text(label_w - 0.12, yc - 0.068, src.words(far) + " far from the variant",
                    fontsize=style.SIZE["small"], ha="right", va="center", color=style.SECONDARY)


# ---- d: published signatures computed again --------------------------------------------------------------------------


def _signature(ax, x: float, y: float, state: str, color: str, size: float = 3.0) -> None:
    """One published signature as a glyph at (x, y) of a blank axis in inches, `size` points wide, in one of its
    two states or neither: "again", computed whole and its published association found again (a filled square);
    "whole", computed whole (an outlined square); "short", not computed whole (a small square of the light grey)."""
    s = size / 72
    if state == "short":
        k = 0.6 * s
        ax.add_patch(Rectangle((x - k / 2, y - k / 2), k, k, facecolor=style.SPINES[1], edgecolor="none", zorder=3))
        return
    if state not in ("whole", "again"):
        raise ValueError(f"no state {state!r} of a signature")
    inset = 0.3 / 72  # the outline is drawn inside the glyph's square, so that both states are one size
    ax.add_patch(Rectangle((x - s / 2 + inset, y - s / 2 + inset), s - 2 * inset, s - 2 * inset,
                           facecolor=color if state == "again" else style.PAPER, edgecolor=color, linewidth=0.6,
                           zorder=3))


def signatures(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Two groups of signature glyphs, one glyph a held-out signature, per route: computed whole (outlined) and the
    published association found again (filled), in the hue of what the route's answers rest on; the counts printed
    are stated keys, or the count of the route's rows where no key states it."""
    title = src.words(
        "IDTrack computes {uc_lncrna.signatures_idtrack} of {uc_lncrna.signatures} signatures whole, the newest "
        "archive {uc_lncrna.signatures_newest}; found again: "
        "{uc_lncrna.signatures_idtrack_reproduced} and {uc_lncrna.signatures_newest_reproduced}",
        bare="signatures out of reach of their own names are computed whole again")
    y = D.heading(fig, "d", D.wrap(fig, title, right - left - 0.17, "title", True, vector=True), left, top)
    h = y - bottom - 0.03
    ax = blank(fig, left, bottom, right - left, h, xlim=(0, right - left), ylim=(0, h))
    groups = (
        (CLONE, "{uc_lncrna.signatures} with a clone-based name", "with a clone-based name", (
            ("the matrix’s names", "usual", "exact_v36", "{uc_lncrna.signatures_usual}", None),
            ("HGNC’s table", "usual", "hgnc", "{uc_lncrna.signatures_committee}",
             "{uc_lncrna.signatures_committee_reproduced}"),
            ("newest archive", "careful", "newest", "{uc_lncrna.signatures_newest}",
             "{uc_lncrna.signatures_newest_reproduced}"),
            ("IDTrack", "idtrack", "idtrack_undated", "{uc_lncrna.signatures_idtrack}",
             "{uc_lncrna.signatures_idtrack_reproduced}"))),
        ("cited", "{uc_lncrna.signatures_sealed_n} without such a name", "without such a name", (
            ("the matrix’s names", "usual", "exact_v36", "{uc_lncrna.signatures_sealed_usual}",
             "{uc_lncrna.signatures_sealed_usual_reproduced}"),
            ("IDTrack", "idtrack", "idtrack_undated", "{uc_lncrna.signatures_sealed_idtrack}",
             "{uc_lncrna.signatures_sealed_idtrack_reproduced}"))))
    rests = {"exact_v36": style.ROUTE_GREY["usual"], "hgnc": style.ROUTE_GREY["usual"], "newest": style.HISTORY,
             "idtrack_undated": style.HISTORY}  # the hue of what the answers rest on; a route that reads no
    # history in its grey
    x_mark, x0, pitch, row = 0.6, 0.65, 0.045, 0.155
    col_whole, col_again = right - left - 0.27, right - left - 0.02
    yy = h - 0.01
    for col, words in ((col_whole, "whole"), (col_again, "found\nagain")):
        ax.text(col, yy, words, fontsize=style.SIZE["small"], ha="right", va="top", color=style.SECONDARY,
                linespacing=1.0)
    yy -= 0.17
    try:
        for strata, head, bare, routes in groups:
            ax.text(0.0, yy, src.words(head, bare=bare), fontsize=style.SIZE["small"], ha="left", va="center",
                    color=style.SECONDARY)
            yy -= 0.13
            for words, kind, route, whole_text, again_text in routes:
                rows = src.table(SIGNATURES, fold="sealed", route=route, stratum=strata)
                n = sum(int(r["signatures"]) for r in rows)
                whole = sum(int(r["whole"]) for r in rows)
                again = sum(int(r["worse_whole"]) for r in rows)
                bold = "bold" if kind == "idtrack" else "normal"
                ax.text(x_mark - 0.06, yy, words, fontsize=style.SIZE["small"], ha="right", va="center",
                        color=style.INK, fontweight=bold)
                D.mark(ax, x_mark, yy, kind, kind == "careful", 3.1)
                for k in range(n):
                    state = "again" if k < again else ("whole" if k < whole else "short")
                    _signature(ax, x0 + (k + 0.5) * pitch, yy, state, rests[route])
                ax.text(col_whole, yy, src.words(whole_text), fontsize=style.SIZE["small"], ha="right",
                        va="center", color=style.INK, fontweight=bold)
                ax.text(col_again, yy, src.words(again_text) if again_text else D.count(again),
                        fontsize=style.SIZE["small"], ha="right", va="center", color=style.INK, fontweight=bold)
                yy -= row
            yy -= 0.04
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    # the key of the two states
    for k, (state, words) in enumerate((("whole", "computed whole"), ("again", "association found again"))):
        ky = yy - 0.02 - k * 0.095
        _signature(ax, 0.04, ky, state, style.SECONDARY)  # the key says the form; the hue is the rows' own
        ax.text(0.1, ky, words, fontsize=style.SIZE["small"], ha="left", va="center", color=style.SECONDARY)


# ---- e: what a few names can tell ------------------------------------------------------------------------------------


def _unit(ax, x: float, y: float, how: str, size: float) -> None:
    """One name of a unit chart at (x, y) inches: read to the primers' gene on Ensembl's record (blue), a tie that
    holds the primers' gene (the square half filled), another gene (orange)."""
    if how == "tie":
        D.tied(ax, x - size / 2, y - size / 2, size, size, style.HISTORY, z=3, fill_z=4)
        return
    face = {"right": style.HISTORY, "another": style.EVENT}[how]
    ax.add_patch(Rectangle((x - size / 2, y - size / 2), size, size, facecolor=face, edgecolor=face, linewidth=0.0,
                           zorder=3))


def reused(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Two unit charts of the held-out names that named several genes, read with no release given and dated from the
    paper's own names, each kind of answer on rows of its own with its count beside it (a second cue to the hue);
    under them the width of the range a paper's names date to, beside a whole list's, on a ruler of releases. A
    number of the table of analyses made after the opening is marked †."""
    y = D.heading(fig, "e", src.words(
        "given no release, {uc_lncrna.primers_reused_undated_right} of {uc_lncrna.primers_reused_names} names\nthat "
        "named several genes are\nmatched to the primers’ gene",
        bare="given no release, names that named\nseveral genes are matched to the\nprimers’ gene"), left, top,
        "dated from a paper’s few names, most\nof the others are ties that hold it")
    h = y - bottom - 0.03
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
    columns, pitch, size = 19, 0.042, 0.033
    kx = 0.02 + columns * pitch + 0.06
    yy = h - 0.01
    for head, groups in charts:
        ax.text(0.0, yy, head, fontsize=style.SIZE["small"], fontweight="bold", ha="left", va="top", color=style.INK)
        yy -= 0.1
        for how, count, text, words in groups:
            lines = (count - 1) // columns + 1
            for k in range(count):
                r, c = divmod(k, columns)
                _unit(ax, 0.02 + (c + 0.5) * pitch, yy - (r + 0.5) * pitch, how, size)
            ax.text(kx, yy - 0.5 * pitch, f"{src.words(text)} {words}", fontsize=style.SIZE["small"], ha="left",
                    va="center", color=style.INK)
            yy -= max(lines * pitch, 0.075) + 0.012
        yy -= 0.05
    # the width a paper's names date to, beside a whole list's: two bars on one axis of releases
    median = src.after("after.uc_lncrna.band_width_median").value
    whole = 2  # a whole list dates to one or two releases: the class the survey counts (Fig. 2d), drawn at its widest
    top_release = 10 * (int(median) // 10 + 1)
    x0 = 0.62
    unit = (right - left - x0 - 0.3) / top_release
    ry = max(0.2, yy - 0.12)  # the axis, under the blocks it belongs to
    bars = ((src.words("{aft:after.uc_lncrna.band_width_median}†", bare=""), "a paper’s names", median, style.BAND),
            ("1–2", "a whole list", whole, style.INK))
    for k, (value, words, length, face) in enumerate(bars):
        yc = ry + 0.15 - k * 0.085
        ax.add_patch(Rectangle((x0, yc - 0.028), length * unit, 0.056, facecolor=face, edgecolor="none", zorder=2))
        ax.text(x0 - 0.05, yc, words, fontsize=style.SIZE["small"], ha="right", va="center", color=style.INK)
        if value:
            ax.text(x0 + length * unit + 0.04, yc, value, fontsize=style.SIZE["small"], ha="left", va="center",
                    color=style.INK)
    ax.plot([x0, x0 + top_release * unit], [ry, ry], color=style.SECONDARY, linewidth=style.LINE)
    for t in range(0, top_release + 1, 10):
        ax.plot([x0 + t * unit] * 2, [ry, ry - 0.025], color=style.SECONDARY, linewidth=style.LINE)
        ax.text(x0 + t * unit, ry - 0.04, str(t), fontsize=style.SIZE["tick"], ha="center", va="top",
                color=style.SECONDARY)
    D.axis_title(ax, x0 + top_release * unit / 2, ry - 0.13, "releases the names fit")


# ---- f: by the kind of name ------------------------------------------------------------------------------------------


def kinds(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Small multiples, one a kind of name: three marks on a share axis from zero (the committee's checker, the
    recipe of five sources, IDTrack), each value read from the table of analyses made after the opening (the title
    marked †) and printed inside its track; under them the papers whose every clone-based name is read, by IDTrack
    and by the committee's checker."""
    printed = [float(src.words(f"{{aft:{n}}}").rstrip("%")) / 100 for n in
               ("after.uc_gwas.clone.idtrack_date", "after.uc_gwas.accession.idtrack_date")]
    words = "are read nine times in ten" if all(p >= NINE_IN_TEN for p in printed) else "are read by IDTrack"
    y = D.heading(fig, "f", "clone-based names and accessions, which HGNC’s table\ndoes not hold, "
                  + words + "†", left, top)
    multiples = (("clone-based", "clone"), ("accessions", "accession"), ("cDNA names", "cdna"),
                 ("NCBI placeholders", "loc"))
    routes = (("HGNC’s table", None, "usual", False, "committee"),
              ("the recipe of", "five sources", "careful", True, "composite"),
              ("IDTrack", None, "idtrack", True, "idtrack_date"))
    label_w, gap = 0.5, 0.05
    width = (right - left - label_w) / len(multiples)
    block_h = 0.5
    plot_top = y - 0.3
    base = bottom + block_h + 0.16
    track = width - gap
    for j, (head, kind_) in enumerate(multiples):
        x0 = left + label_w + j * width
        ax = place(fig, x0, base, track, plot_top - base)
        ax.set_xlim(0, 1)
        ax.set_ylim(0, len(routes))
        ax.set_axis_off()
        ax.annotate(head, (0, len(routes)), xytext=(0, 10.5), textcoords="offset points", ha="left", va="bottom",
                    fontsize=style.SIZE["small"], fontweight="bold", color=style.INK, annotation_clip=False)
        ax.annotate(src.words(f"{{aftn:after.uc_gwas.{kind_}.idtrack_date}}"),
                    (0, len(routes)), xytext=(0, 3.0), textcoords="offset points",
                    ha="left", va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY,
                    annotation_clip=False)
        for i, (words, sub, kind, dated, route) in enumerate(routes):
            yc = len(routes) - i - 0.5
            got = src.after(f"after.uc_gwas.{kind_}.{route}")
            ax.add_patch(Rectangle((0, yc - 0.24), 1, 0.48, facecolor=style.LANE, edgecolor="none", zorder=1))
            low, high = got.low if got.low is not None else got.value, got.high if got.high is not None else got.value
            ax.plot([low, high], [yc, yc], color=style.INK, linewidth=style.LINE, zorder=3)
            D.mark(ax, got.value, yc, kind, dated, 3.6)
            text = src.words(f"{{aft:after.uc_gwas.{kind_}.{route}}}")
            if text.endswith("%") and "." not in text:  # one decimal, as its neighbours print
                text = f"{100 * got.value:.1f}%"
            bold = kind == "idtrack"
            # the value inside its track: at its start, left of the interval, where it has room, else at its end,
            # right of the interval, else at its start over the track's ground
            need = (D.measure(fig, text, "small", bold) + 0.06) / track
            at_end = low < need and 1 - max(high, got.value) >= need
            ax.annotate(text, (1.0 if at_end else 0.0, yc), xytext=(-1.5 if at_end else 1.5, 0),
                        textcoords="offset points", ha="right" if at_end else "left", va="center_baseline",
                        fontsize=style.SIZE["small"], color=style.INK, fontweight="bold" if bold else "normal",
                        annotation_clip=False, zorder=5)
            if j == 0:
                ax.annotate(words, (0, yc + (0.16 if sub else 0.0)), xytext=(-4.0, 0), textcoords="offset points",
                            ha="right", va="center", fontsize=style.SIZE["small"], color=style.INK,
                            annotation_clip=False, fontweight="bold" if kind == "idtrack" else "normal")
                if sub:
                    ax.annotate(sub, (0, yc - 0.16), xytext=(-4.0, 0), textcoords="offset points", ha="right",
                                va="center", fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)
        if j == 0:  # the four axes share one scale: its ends are written once
            for t in (0, 1):
                ax.annotate(D.percent(t), (t, 0), xytext=(0, -1.5), textcoords="offset points",
                            ha="left" if t == 0 else "right", va="top", fontsize=style.SIZE["small"],
                            color=style.SECONDARY, annotation_clip=False)
    # ---- under them: the papers whose every clone-based name is read
    ax = blank(fig, left, bottom, right - left, block_h, xlim=(0, right - left), ylim=(0, block_h))
    ax.text(0.16, block_h, "papers that report a clone-based name, every such name read",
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
    """The key of the routes' marks, in one line across the sheet with its foot at `bottom` (inches): the usual
    route's open diamond, the careful route's filled square, the triangle of another route named in its panel, and
    IDTrack's circle, filled where it was given the paper's date and open where it was given no release. Returns the
    height of its top."""
    h = style.LEAD["note"] + 0.02
    ax = blank(fig, 0.0, bottom, style.WIDTH, h, xlim=(0, style.WIDTH), ylim=(0, h))
    x, y = LEFT + 0.05, h / 2
    for kind, dated, words in (("usual", False, "the usual route"), ("careful", True, "the careful route"),
                               ("other", True, "a route named in its panel"),
                               ("idtrack", True, "IDTrack, given the paper’s date"),
                               ("idtrack", False, "IDTrack, given no release")):
        D.mark(ax, x, y, kind, dated, 3.6)
        t = ax.text(x + 0.075, y, words, fontsize=style.SIZE["note"], ha="left", va="center", color=style.INK)
        x += 0.075 + D.text_width(t) + 0.11
    if x - 0.11 > style.WIDTH - style.MARGIN:
        raise ValueError("the key of the marks does not fit the sheet's width")
    return bottom + h


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner); the key of the routes'
    marks across its foot."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    foot = marks_key(fig, bottom=0.0) + 0.05
    opening(fig, src, top=HEIGHT - 0.03, bottom=4.7)
    primers(fig, src, top=4.6, bottom=2.5, left=LEFT, right=1.72)
    places(fig, src, top=4.6, bottom=2.5, left=1.78, right=3.56)
    signatures(fig, src, top=4.6, bottom=2.5, left=3.62, right=RIGHT)
    reused(fig, src, top=2.42, bottom=foot, left=LEFT, right=1.72)
    kinds(fig, src, top=2.42, bottom=foot, left=1.82, right=RIGHT)
    return fig
