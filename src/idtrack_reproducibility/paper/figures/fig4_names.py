"""Figure 4 of the paper: names older than today's tables. A name printed years ago is read against every release,
with no release given: to the gene its primers amplify, to the gene near its variant, to a signature that computes
again.

- a, a name in a paper, on the shelf: the name a rule of the experiment picks first, its page with its primer pair, the
  releases at which it named its gene, the record followed to the release asked, and today's table, which holds no
  such name; under it a name that named three genes at different releases (`opening`);
- b, names printed with their primers, read by today's tables, the newest archived table that lists the name, a
  search by hand through the archives and one call (`primers`);
- c, reported names of association papers that are no approved symbol today, by the year of the paper, and over
  every year (`places`);
- d, published signatures computed again, one glyph a signature with two states: computed whole, and the published
  association found again (`signatures`);
- e, what a few names can tell: names that named several genes, read without a release and dated from the paper's
  own names (`reused`);
- f, association names by kind of name (`kinds`).

Sources: the experiments `uc_lncrna` and `uc_gwas` (docs/experiments), their held-out tables under `sealed/`; the
case of panel a from `uc_lncrna`'s table of cases (open half); the rows of the table of analyses made after the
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

__all__ = ["HEADLINE", "HEIGHT", "draw", "kinds", "opening", "places", "primers", "reused", "signatures"]

HEIGHT = 5.30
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
"""Panel f's title says "nine times in ten" only where the printed rows of one call for clone-based names and for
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
    style.letter(fig, "a", LEFT, top + 0.012)
    height = top - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, height, xlim=(0, style.WIDTH), ylim=(0, height))
    try:
        case = src.table(CASES, rule="only_history", rank="1", fold="open")[0]
        other = src.table(CASES, rule="reused", rank="1", fold="open")[0]
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    name, primer_gene = case["name"], case["primer_genes"]
    named, others = _readings(case["readings"]), _readings(other["readings"])
    renderer = fig.canvas.get_renderer()

    def wide(text) -> float:  # a drawn text's width in inches
        return text.get_window_extent(renderer).width / fig.dpi

    # ---- the page of a paper: the name, bold, with its primer pair
    px, py, pw, ph = 0.2, 0.2, 0.74, height - 0.24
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
    lx0, lx1 = 1.5, RIGHT - 1.04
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
    y1, up = height - 0.33, 0.1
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
    y2 = 0.45
    oname, ogene = other["name"], other["primer_genes"]
    lanes.plot([x(first_release) - 0.5, end], [y2, y2], color=style.HAIRLINE, linewidth=style.LINE, zorder=1)
    lanes.text(x(first_release) - 1.2, y2, oname, fontsize=style.SIZE["small"], fontweight="bold", ha="right",
               va="center", color=style.INK)
    for k, (g, ra, rb) in enumerate(others):
        mine = g == ogene
        D.tinted(lanes, x(ra) - 0.5, y2 - 0.045, rb - ra + 1, 0.09, "external" if mine else "another",
                 oname if mine else f"{oname} on {g}", z=3)
        below = k % 2 == 0
        label = lanes.annotate(g, (x(ra) - 0.5, y2), xytext=(0 if below else 3.0, -6.2 if below else 6.2),
                               textcoords="offset points",
                               ha="left", va="center", fontsize=style.SIZE["small"], annotation_clip=False,
                               color=style.INK if mine else style.SECONDARY, fontweight="bold" if mine else "normal")
        if mine:  # the primers' gene: the pair drawn after its id
            per_in = (lanes.get_xlim()[1] - lanes.get_xlim()[0]) / (lx1 - lx0)
            _primer_pair(lanes, x(ra) - 0.5 + (wide(label) + 0.04) * per_in, y2 - 6.2 / 72)
        if k:
            D.knot(lanes, "swap", x(ra) - 0.5, y2 + 0.075, size=5.0, z=8)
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
        "of {uc_lncrna.primers_names} names that papers print\nwith primers, one call reads "
        "{uc_lncrna.primers_idtrack_right}\nto the gene the primers amplify,\nwith no release given",
        bare="names that papers print with\nprimers, read to the gene the\nprimers amplify, with no release "
             "given"), left, top, src.words(
            "held-out names of {uc_lncrna.primers_papers} papers; truth: the\ngene the printed primers amplify; "
            "the row\nby hand is an analysis after the held-out\nhalf was opened (Supplementary Table 3)",
            bare="held-out names; truth: the gene the printed\nprimers amplify; the row by hand is an analysis\n"
                 "after the held-out half was opened\n(Supplementary Table 3)"))
    routes = (  # words, sub, kind, dated, route, the counts printed (right, another gene), what the answers rest on
        ("Ensembl’s table", "of today", "usual", False, "exact_target", ("{valk:fig3.primers.today}", None), None),
        ("the committee’s", "table", "usual", False, "hgnc", ("{uc_lncrna.primers_committee_right}", None), None),
        ("newest archive", "listing the name", "careful", False, "newest",
         ("{uc_lncrna.primers_newest_right}", "{uc_lncrna.primers_newest_wrong}"), "record"),
        ("by hand", "in the archives", "other", True, "by_hand",
         ("{aftk:after.uc_lncrna.by_hand_right}", None), "record"),
        ("one call", "no release given", "idtrack", False, "idtrack_undated",
         ("{uc_lncrna.primers_idtrack_right}", "{uc_lncrna.primers_idtrack_wrong}"), "record"))
    label_w, cols_w = 0.8, 0.4
    box = (left + label_w, bottom + 0.22, right - left - label_w - cols_w, y - bottom - 0.42)
    try:
        items, unkeyed = [], []
        for words, sub, kind, dated, route, (right_text, harm_text), rests in routes:
            found = src.table(PRIMERS, fold="sealed", truth="primer", stratum="all", route=route)
            if len(found) != 1:
                raise ValueError(f"{PRIMERS}: {len(found)} rows of the route {route}")
            row = found[0]
            harm = _number(row["wrong_share"])
            unkeyed.append(harm if harm_text is None else None)
            items.append(D.Row(words, kind, _number(row["right_share"]), harm if harm_text else None,
                               _number(row["right_lo"]), _number(row["right_hi"]), dated=dated, sub=sub,
                               text=src.words(right_text), harm_text=src.words(harm_text) if harm_text else None,
                               bold=kind == "idtrack", rests=rests))
    except sources.Awaited as e:
        framed(fig, *box, e.what, "names read to the primers’ gene")
        return
    ax = place(fig, *box)
    ys = D.rows(ax, items, limits=(0, 1), ticks=(0, 0.5, 1), xlabel="read to the primers’ gene",
                label_width=label_w * 72 - 2, columns={"value": (12.0, "right"), "harm": (27.0, "another\ngene")})
    for yc, harm in zip(ys, unkeyed):  # an answer on another gene that no key counts: drawn, not printed
        if harm:
            ax.add_patch(Rectangle((0.0, yc - 0.31), harm, 0.17, facecolor=style.HARM, edgecolor="none", zorder=2))


# ---- c: names in association papers --------------------------------------------------------------------------------


def places(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The share of held-out names read to a gene near the paper's lead variant, by the year of the paper, for the
    committee's checker (with its fitted slope), the recipe of five sources and one call; under it the three shares
    over every year, with the names each of the two reads far from the variant where the other does not."""
    y = D.heading(fig, "c", src.words(
        "of reported names that are no\napproved symbol today, the\ncommittee’s checker reads "
        "{valc:uc_gwas.committee_share}%\nand one call {valc:uc_gwas.idtrack_share}%",
        bare="reported names that are no approved\nsymbol today: the committee’s checker\nand one call"),
        left, top, src.words(
            "{uc_gwas.names} held-out names of {uc_gwas.papers} papers; truth:\na gene within a megabase of the "
            "lead variant;\none call less the recipe: {valc:uc_gwas.margin_points} points\n(95% CI "
            "{vallow:uc_gwas.margin_points} to {valhigh:uc_gwas.margin_points})",
            bare="held-out names of papers; truth: a gene\nwithin a megabase of the lead variant"))
    rows_h = 0.52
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
            D.series(ax, xs, ys, kind, dated, size=2.6, weight="focus" if kind == "idtrack" else "context")
        ax.set_xlim(min(xs) - 0.6, max(xs) + 0.6)
        ax.set_xticks([t for t in (2006, 2010, 2014, 2018, 2021) if min(xs) <= t <= max(xs)])
        ax.set_xlabel("year of the paper", labelpad=0.5, fontsize=style.SIZE["tick"])
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    # ---- over every year: the three shares with their intervals; under the two that read beyond the committee,
    # the names each reads to a gene far from the variant where the other reads the right gene or none
    over = (("the committee’s checker", "usual", False, "committee", "uc_gwas.committee_share", None),
            ("a recipe of five sources", "careful", True, "composite", "uc_gwas.recipe_share",
             "{uc_gwas.recipe_far}"),
            ("one call", "idtrack", True, "idtrack_date", "uc_gwas.idtrack_share", "{uc_gwas.idtrack_far}"))
    label_w, bar_w = 0.86, 0.36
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
        rx.text(label_w - 0.1, yc, words, fontsize=style.SIZE["small"], ha="right", va="center", color=style.INK,
                fontweight=bold)
        D.mark(rx, label_w - 0.05, yc, kind, dated, 3.3)
        rx.add_patch(Rectangle((label_w, yc - 0.03), bar_w, 0.06, facecolor=style.LANE, edgecolor="none", zorder=1))
        rx.add_patch(Rectangle((label_w, yc - 0.03), bar_w * share, 0.06, zorder=2, edgecolor="none",
                               facecolor=style.HISTORY if kind == "idtrack" else style.ROUTE_GREY[kind]))
        rx.plot([label_w + bar_w * low, label_w + bar_w * high], [yc + 0.005] * 2, color=style.INK,
                linewidth=style.LINE, zorder=3)
        rx.text(label_w + bar_w + 0.04, yc, src.words(f"{{valc:{key}}}% ({{vallow:{key}}}–{{valhigh:{key}}})",
                                                      bare=""),
                fontsize=style.SIZE["small"], ha="left", va="center", color=style.INK, fontweight=bold)
        if far:  # under the bar, on a scale of its own (a count); the count under the row's label
            count = _number(src.words(far).replace(",", ""))
            rx.add_patch(Rectangle((label_w, yc - 0.062), max(0.006, 0.14 * count / biggest), 0.02,
                                   facecolor=style.HARM, edgecolor="none", zorder=2))
            rx.text(label_w - 0.1, yc - 0.068, src.words(far) + " far from the variant",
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
    are stated keys."""
    y = D.heading(fig, "d", "signatures that their\nown names no longer\ncompute are computed\nwhole again", left,
                  top, "held-out published signatures;\nnone is completed through an\ninferred link")
    h = y - bottom - 0.03
    ax = blank(fig, left, bottom, right - left, h, xlim=(0, right - left), ylim=(0, h))
    groups = (
        (CLONE, "{uc_lncrna.signatures} with a clone-based name", "with a clone-based name", (
            ("the matrix’s", "own names", "usual", "exact_v36", "{uc_lncrna.signatures_usual}", None),
            ("the committee’s", "table", "usual", "hgnc", "{uc_lncrna.signatures_committee}",
             "{uc_lncrna.signatures_committee_reproduced}"),
            ("newest", "archive", "careful", "newest", "{uc_lncrna.signatures_newest}",
             "{uc_lncrna.signatures_newest_reproduced}"),
            ("one call", None, "idtrack", "idtrack_undated", "{uc_lncrna.signatures_idtrack}",
             "{uc_lncrna.signatures_idtrack_reproduced}"))),
        ("cited", "{uc_lncrna.signatures_sealed_n} without such a name", "without such a name", (
            ("the matrix’s", "own names", "usual", "exact_v36", "{uc_lncrna.signatures_sealed_usual}",
             "{uc_lncrna.signatures_sealed_usual_reproduced}"),
            ("one call", None, "idtrack", "idtrack_undated", "{uc_lncrna.signatures_sealed_idtrack}",
             "{uc_lncrna.signatures_sealed_idtrack_reproduced}"))))
    rests = {"exact_v36": style.INK, "hgnc": style.INK, "newest": style.HISTORY, "idtrack_undated": style.HISTORY}
    x_mark, x0, pitch, row = 0.55, 0.6, 0.055, 0.14
    col_whole, col_again = right - left - 0.2, right - left - 0.01
    yy = h - 0.01
    ax.text(col_whole, yy - 0.05, "whole", fontsize=style.SIZE["small"], ha="right", va="center",
            color=style.SECONDARY)
    ax.text(col_again, yy - 0.05, "again", fontsize=style.SIZE["small"], ha="right", va="center",
            color=style.SECONDARY)
    try:
        for strata, head, bare, routes in groups:
            yy -= 0.05
            ax.text(0.0, yy, src.words(head, bare=bare), fontsize=style.SIZE["small"], ha="left", va="center",
                    color=style.SECONDARY)
            yy -= 0.115
            for words, sub, kind, route, whole_text, again_text in routes:
                rows = src.table(SIGNATURES, fold="sealed", route=route, stratum=strata)
                n = sum(int(r["signatures"]) for r in rows)
                whole = sum(int(r["whole"]) for r in rows)
                again = sum(int(r["worse_whole"]) for r in rows)
                bold = "bold" if kind == "idtrack" else "normal"
                ax.text(x_mark - 0.06, yy + (0.033 if sub else 0.0), words, fontsize=style.SIZE["small"],
                        ha="right", va="center", color=style.INK, fontweight=bold)
                if sub:
                    ax.text(x_mark - 0.06, yy - 0.036, sub, fontsize=style.SIZE["small"], ha="right", va="center",
                            color=style.INK)
                D.mark(ax, x_mark, yy, kind, False, 3.1)
                for k in range(n):
                    state = "again" if k < again else ("whole" if k < whole else "short")
                    _signature(ax, x0 + (k + 0.5) * pitch, yy, state, rests[route])
                ax.text(col_whole, yy, src.words(whole_text), fontsize=style.SIZE["small"], ha="right",
                        va="center", color=style.INK, fontweight=bold)
                if again_text:
                    ax.text(col_again, yy, src.words(again_text), fontsize=style.SIZE["small"], ha="right",
                            va="center", color=style.INK, fontweight=bold)
                yy -= row
            yy -= 0.015
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    # the key of the two states
    for k, (state, words) in enumerate((("whole", "computed whole"), ("again", "association found again"))):
        ky = 0.13 - k * 0.09
        _signature(ax, 0.04, ky, state, style.INK)
        ax.text(0.1, ky, words, fontsize=style.SIZE["small"], ha="left", va="center", color=style.SECONDARY)


# ---- e: what a few names can tell ------------------------------------------------------------------------------------


def _unit(ax, x: float, y: float, how: str, size: float) -> None:
    """One name of a unit chart at (x, y) inches: read to the primers' gene on Ensembl's record (blue), a tie that
    holds the primers' gene (the square half filled), another gene (orange)."""
    face = {"right": style.HISTORY, "tie": style.PAPER, "another": style.EVENT}[how]
    edge = style.EVENT if how == "another" else style.HISTORY
    ax.add_patch(Rectangle((x - size / 2, y - size / 2), size, size, facecolor=face, edgecolor=edge,
                           linewidth=0.5 if how == "tie" else 0.0, zorder=3))
    if how == "tie":
        ax.add_patch(Polygon([(x - size / 2, y - size / 2), (x + size / 2, y - size / 2),
                              (x - size / 2, y + size / 2)], closed=True, facecolor=style.HISTORY, edgecolor="none",
                             zorder=4))


def reused(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Two unit charts of the held-out names that named several genes: read with no release given, and dated from
    the paper's own names; under them the width of the range a paper's names date to, beside a whole list's."""
    y = D.heading(fig, "e", src.words(
        "given no release, {uc_lncrna.primers_reused_undated_right} of {uc_lncrna.primers_reused_names} names\nthat "
        "named several genes are\nread to the primers’ gene",
        bare="given no release, names that named\nseveral genes are read to the\nprimers’ gene"), left, top,
        "held-out names; a whole list dates to one\nor two releases (Fig. 2d), a paper’s few\nnames do not; the "
        "counts of ties and of\nother genes are an analysis after the\nheld-out half was opened (Supplementary\n"
        "Table 3)")
    h = y - bottom - 0.03
    ax = blank(fig, left, bottom, right - left, h, xlim=(0, right - left), ylim=(0, h))
    try:
        row = src.table(DATED, fold="sealed", truth="primer", lines="reused")[0]
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    charts = (("given no release", (
                  ("right", int(row["undated_right"]), "{uc_lncrna.primers_reused_undated_right}", "right"),
                  ("another", int(row["undated_wrong"]), "{aftk:after.uc_lncrna.reused_undated_another}",
                   "another gene"))),
              ("dated from the paper’s own names", (
                  ("right", int(row["dated_right"]), "{uc_lncrna.primers_reused_dated_right}", "right"),
                  ("tie", int(row["dated_tie"]), "{aftk:after.uc_lncrna.reused_dated_tie}", "a tie that holds it"),
                  ("another", int(row["dated_wrong"]), "{aftk:after.uc_lncrna.reused_dated_another}",
                   "another gene"))))
    columns, pitch, size = 19, 0.037, 0.028
    yy = h - 0.01
    for head, groups in charts:
        ax.text(0.0, yy, head, fontsize=style.SIZE["small"], fontweight="bold", ha="left", va="top", color=style.INK)
        yy -= 0.09
        k = 0
        for how, count, _, _ in groups:
            for _ in range(count):
                r, c = divmod(k, columns)
                _unit(ax, 0.02 + (c + 0.5) * pitch, yy - (r + 0.5) * pitch, how, size)
                k += 1
        kx = 0.02 + columns * pitch + 0.07
        for i, (how, _, text, words) in enumerate(groups):
            ky = yy - (i + 0.5) * 0.07 + (0.0 if len(groups) == 3 else -0.02)
            _unit(ax, kx, ky, how, size * 0.9)
            ax.text(kx + 0.04, ky, f"{src.words(text)} {words}", fontsize=style.SIZE["small"], ha="left",
                    va="center", color=style.INK)
        yy -= max(((k - 1) // columns + 1) * pitch, 0.07 * len(groups)) + 0.04
    # the width a paper's names date to, beside a whole list's, on releases drawn one column each, to scale
    median = src.after("after.uc_lncrna.band_width_median").value
    span = int(median) + 5  # the releases drawn: the median band, the gap and a whole list's two releases
    x0 = 0.03
    unit = (right - left - x0 - 0.01) / span
    ry = 0.035
    ax.plot([x0, x0 + span * unit], [ry, ry], color=style.SECONDARY, linewidth=style.LINE)
    for k in range(span + 1):
        ax.plot([x0 + k * unit] * 2, [ry, ry - 0.014], color=style.MUTED, linewidth=0.3)
    ax.add_patch(Rectangle((x0, ry + 0.006), median * unit, 0.075, facecolor=style.BAND, edgecolor="none",
                           zorder=1))
    whole = 2  # a whole list dates to one or two releases: the class the survey counts (Fig. 2d), drawn at its widest
    ax.add_patch(Rectangle((x0 + (span - whole) * unit, ry + 0.006), whole * unit, 0.075, facecolor=style.INK,
                           edgecolor="none", zorder=2))
    ax.text(x0 + 0.03, ry + 0.044, src.words(
        "a paper’s names fit a median of {aft:after.uc_lncrna.band_width_median} releases",
        bare="a paper’s names fit many releases"), fontsize=style.SIZE["small"], ha="left", va="center",
        color=style.INK, zorder=3)
    ax.text(x0 + span * unit, ry + 0.095, "a whole list", fontsize=style.SIZE["small"], ha="right", va="bottom",
            color=style.INK)


# ---- f: by the kind of name ------------------------------------------------------------------------------------------


def kinds(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Small multiples, one a kind of name: three marks on a share axis from zero (the committee's checker, the
    recipe of five sources, one call), each value read from the table of analyses made after the opening; at the
    right the papers whose every clone-based name is read, by one call and by the committee's checker."""
    printed = [float(src.words(f"{{aft:{n}}}").rstrip("%")) / 100 for n in
               ("after.uc_gwas.clone.idtrack_date", "after.uc_gwas.accession.idtrack_date")]
    words = "are read nine times in ten" if all(p >= NINE_IN_TEN for p in printed) else "are read by one call"
    y = D.heading(fig, "f", "clone-based names and accessions, which the committee’s table\ndoes not hold, "
                  + words, left, top,
                  "held-out names by kind, with their number; truth: a gene within a megabase of the lead\nvariant; "
                  "the recipe: five sources tried in turn, each for the names its maker wrote;\nanalysis after the "
                  "held-out half was opened (Supplementary Table 3)")
    multiples = (("clone-based", "names", "clone"), ("accessions", None, "accession"), ("cDNA", "names", "cdna"),
                 ("NCBI’s", "placeholders", "loc"))
    routes = (("the committee’s", "checker", "usual", False, "committee"),
              ("the recipe of", "five sources", "careful", True, "composite"),
              ("one call", None, "idtrack", True, "idtrack_date"))
    label_w, block_w, gap = 0.57, 0.86, 0.14
    width = (right - left - label_w - block_w - gap) / len(multiples)
    plot_top = y - 0.33
    base = bottom + 0.12
    for j, (head, head2, kind_) in enumerate(multiples):
        x0 = left + label_w + j * width
        ax = place(fig, x0, base, width - 0.05, plot_top - base)
        ax.set_xlim(0, 1)
        ax.set_ylim(0, len(routes))
        ax.set_axis_off()
        ax.annotate(head + (f"\n{head2}" if head2 else ""), (0, len(routes)), xytext=(0, 9.0),
                    textcoords="offset points", ha="left", va="bottom", fontsize=style.SIZE["small"],
                    fontweight="bold", color=style.INK, annotation_clip=False, linespacing=1.05)
        ax.annotate(src.words(f"{{aftn:after.uc_gwas.{kind_}.idtrack_date}}"),
                    (0, len(routes)), xytext=(0, 2.5), textcoords="offset points",
                    ha="left", va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY,
                    annotation_clip=False)
        for i, (words, sub, kind, dated, route) in enumerate(routes):
            yc = len(routes) - i - 0.5
            got = src.after(f"after.uc_gwas.{kind_}.{route}")
            ax.add_patch(Rectangle((0, yc - 0.22), 1, 0.44, facecolor=style.LANE, edgecolor="none", zorder=1))
            low, high = got.low if got.low is not None else got.value, got.high if got.high is not None else got.value
            ax.plot([low, high], [yc, yc], color=style.INK, linewidth=style.LINE, zorder=3)
            D.mark(ax, got.value, yc, kind, dated, 3.6)
            text = src.words(f"{{aft:after.uc_gwas.{kind_}.{route}}}")
            # the value stands at the track's start, left of its interval, where it has room (5.2 pt type: about 28
            # characters an inch), else right of the interval
            inside = low * (width - 0.05) >= len(text) / 28 + 0.07
            ax.annotate(text, (0.0 if inside else high, yc),
                        xytext=(1.5 if inside else 3.5, 0), textcoords="offset points", ha="left",
                        va="center_baseline", fontsize=style.SIZE["small"],
                        color=style.INK, fontweight="bold" if kind == "idtrack" else "normal", annotation_clip=False,
                        zorder=5)
            if j == 0:
                ax.annotate(words, (0, yc + (0.15 if sub else 0.0)), xytext=(-4.0, 0), textcoords="offset points",
                            ha="right", va="center", fontsize=style.SIZE["small"], color=style.INK,
                            annotation_clip=False, fontweight="bold" if kind == "idtrack" else "normal")
                if sub:
                    ax.annotate(sub, (0, yc - 0.15), xytext=(-4.0, 0), textcoords="offset points", ha="right",
                                va="center", fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)
        for t in (0, 1):
            if j == 0:  # the four axes share one scale: its ends are written once
                ax.annotate(D.percent(t), (t, 0), xytext=(0, -1.5), textcoords="offset points", ha="center",
                            va="top", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
    # ---- at the right: the papers whose every clone-based name is read
    bx = right - block_w
    hy = plot_top - bottom + 0.3
    ax = blank(fig, bx, bottom, block_w, hy, xlim=(0, block_w), ylim=(0, hy))
    ax.text(0.0, hy, "papers that report a\nclone-based name,\nevery such name read", fontsize=style.SIZE["small"],
            fontweight="bold", ha="left", va="top", color=style.INK, linespacing=1.05)
    path = "results/experiments/sealed/uc_gwas/scores/{label}/papers_sealed.tsv"
    try:
        papers = int(src.table(path, route="idtrack_date", scope="sealed", subset="changed_kind_clone")[0]["papers"])
        rows = (("one call", "idtrack", True, "idtrack_date", "{uc_gwas.papers_all_read_idtrack}"),
                ("the committee’s checker", "usual", False, "committee", "{uc_gwas.papers_all_read_today}"))
        for i, (words, kind, dated, route, text) in enumerate(rows):
            got = int(src.table(path, route=route, scope="sealed", subset="changed_kind_clone")[0][
                "every_unit_answered"])
            yc = hy - 0.45 - i * 0.24
            bold = "bold" if kind == "idtrack" else "normal"
            D.mark(ax, 0.03, yc, kind, dated, 3.2)
            ax.text(0.08, yc, words, fontsize=style.SIZE["small"], ha="left", va="center", color=style.INK,
                    fontweight=bold)
            bar_w = block_w - 0.38
            ax.add_patch(Rectangle((0.0, yc - 0.1), bar_w, 0.045, facecolor=style.LANE, edgecolor="none"))
            ax.add_patch(Rectangle((0.0, yc - 0.1), bar_w * got / papers, 0.045,
                                   facecolor=style.HISTORY if kind == "idtrack" else style.ROUTE_GREY[kind],
                                   edgecolor="none"))
            ax.text(block_w, yc - 0.078, src.words(f"{text} of {{uc_gwas.papers_clone_based}}"),
                    fontsize=style.SIZE["small"], ha="right", va="center", color=style.INK, fontweight=bold)
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)


# ---- the sheet -------------------------------------------------------------------------------------------------------


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    opening(fig, src, top=HEIGHT - 0.03, bottom=4.16)
    primers(fig, src, top=4.08, bottom=1.9, left=LEFT, right=1.66)
    places(fig, src, top=4.08, bottom=1.9, left=1.73, right=3.56)
    signatures(fig, src, top=4.08, bottom=1.9, left=3.62, right=RIGHT)
    reused(fig, src, top=1.82, bottom=0.03, left=LEFT, right=1.72)
    kinds(fig, src, top=1.82, bottom=0.03, left=1.82, right=RIGHT)
    return fig
