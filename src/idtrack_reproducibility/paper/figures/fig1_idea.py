"""Figure 1 of the paper, in four panels that read from the top down: a problem, an idea, the problem repaired and
four more tests of the same call.

- a, the problem (`problem`): two samples of one public series as their gene lists were deposited, each headed with
  the releases it is dated to, joined by name; what the join makes of one gene (its molecules under one name in the
  older sample and under another in the newer, each absent from the other) and, under it, the gene's one row once the
  two lists are joined by gene id; and the fifty largest fold differences between the two samples in rank order, each
  name with its molecules in the older sample over it and in the newer under it, the two names of one gene joined by
  an arc where both are among the fifty (`pages`, `joined`, `ranking`);
- b, the idea (`idea`), the sheet's schematic: the method's four steps, numbered over the drawing and on it; a plain
  axis of Ensembl's releases with the releases of the two lists drawn out of it; under it the two lists dating
  themselves; under that three things that happen to a row, each on the lane of its gene id (one gene under two
  names, which runs into the card of its answer; one name on two genes, whose older reading ends in a tie; an
  identifier of another database), each lane under the band of a name or of another database's identifier that lies
  over the releases at which Ensembl attached it to the gene, the successor by transcripts in the derived link's fill
  (`graph`, `card`);
- c, the problem repaired (`repaired`): its title the count IDTrack pairs from the names alone; the call as one line,
  under it the two ways to run it (the Python package, the web app), and the rows of the older sample paired with
  their own gene's row in the newer by a join by name, by IDTrack from the names alone and by a join by gene id;
- d, IDTrack in four more tests (`elsewhere`): four rows of numbers of later figures, each the usual route beside
  IDTrack, IDTrack's in large numerals, and in the first row, under the usual route, the join by gene ID; its title
  says what is true of all four, that the number on the right, IDTrack's, is the better.

Each panel is a function that takes the figure, the sources and its place in inches; `draw` places them from the top
down. Every identifier, name, release and year drawn is read from the stored cases (`paper.cases`) or from the
survey's records (the two samples); every number printed is a stated key read through the registry or a row of the
table of analyses made after the opening.
"""
from __future__ import annotations

from pathlib import Path

from matplotlib.patches import Arc, Polygon, Rectangle

from idtrack_reproducibility import words as W
from idtrack_reproducibility.paper import cases as C
from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper.figures import blank, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures import panels as P
from idtrack_reproducibility.paper.figures.panels import Sources, framed

__all__ = ["DRAWN", "EVERY", "HEADLINE", "HEIGHT", "STEPS", "card", "dating_profile", "draw", "elsewhere", "graph",
           "idea", "joined", "lanes_key", "pages", "plain_axis", "problem", "ranking", "repaired", "steps"]

HEIGHT = 6.31
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
HEADLINE = ("Joined by name, two gene lists of different dates turn renamed genes into differences; IDTrack dates "
            "each list from its own identifiers and follows every identifier through Ensembl's releases to the gene "
            "of the target release.")
LEFT = style.MARGIN + 0.01
RIGHT = style.WIDTH - style.MARGIN - 0.01
INDENT = 0.16
"""A panel's title and the left edge of its drawing stand this far right of its letter (inches)."""
EDGE = LEFT + INDENT
"""The shared left edge of the titles and the drawings."""
RECORDS = "results/experiments/survey/records/"
INSTANCE = RECORDS + f"census/instance_{C.FIG1['series']}.json"
"""The survey's record of the two samples: the molecules under each name of the ranking (panel a)."""
STEPS = ("date each list", "read each row at its date", "follow its gene", "answer, with the evidence")
"""The method's four steps, in the words of panel b's line of numerals (Extended Data Fig. 1a draws the same four on
a schematic)."""


def _say(src: Sources, template: str) -> str:
    """`template` with its stated numbers (`Sources.words`); a number that is not registered is awaited
    (`sources.Awaited`), so that its panel says so instead of printing a blank."""
    keys = D._KEY.findall(template) + [key for part, key in D._PART.findall(template) if part in D.VALUE_PARTS]
    for key in keys:
        if key not in src.values.values:
            raise sources.Awaited(f"the stated number {key}")
    return src.words(template)


def _t(ax, x: float, y: float, text: str, size: str = "small", color: str = style.SECONDARY, **kw):
    """Words on a blank axis in inches, in a size of the style."""
    kw.setdefault("ha", "left")
    kw.setdefault("va", "center")
    kw.setdefault("zorder", 6)
    return ax.text(x, y, text, fontsize=style.SIZE[size], color=color, linespacing=1.12, **kw)


def _tie(ax, x: float, y: float, size: float = 5.6, z: float = 7) -> None:
    """The mark of a tie, an answer that names several genes, centred on (x, y) of an axis in inches (`draw.tied`),
    `size` points tall."""
    h = size / 72
    D.tied(ax, x - h / 2, y - h / 2, h, h, z=z)


def _arrow(ax, x0: float, y0: float, x1: float, y1: float, color: str = style.INK) -> None:
    ax.annotate("", (x1, y1), (x0, y0), zorder=6, annotation_clip=False,
                arrowprops={"arrowstyle": "-|>", "color": color, "lw": 0.7, "mutation_scale": 5.5, "shrinkA": 0,
                            "shrinkB": 0})


def _sheet(ax, x: float, y: float, width: float, height: float, corner: float = 0.07, z: float = 3) -> None:
    """A gene list as a plain sheet with a folded corner, its lower left corner at (x, y): an outline, no shadow."""
    outline = [(x, y), (x + width, y), (x + width, y + height - corner), (x + width - corner, y + height),
               (x, y + height)]
    ax.add_patch(Polygon(outline, closed=True, facecolor=style.PAPER, edgecolor=style.SECONDARY, linewidth=0.6,
                         zorder=z, joinstyle="round"))
    ax.plot([x + width - corner, x + width - corner, x + width], [y + height, y + height - corner,
                                                                  y + height - corner], color=style.SECONDARY,
            linewidth=0.5, zorder=z + 0.1)


# ---- a: the problem --------------------------------------------------------------------------------------------

PAGE = {"width": 1.54, "gap": 0.42, "row": 0.108, "head": 0.275, "foot": 0.03, "split": 0.875, "inset": 0.022}
"""The pages' measures (inches): a page's width, the room of the join between two pages, a row, the head (the list's
words and the releases it is dated to), the blank foot, where a row's name begins, and how far within the page's
edge a row's ground and the frame of the row the paper opens on stand."""
CARD = {"row": 0.128, "head": 0.115, "older": 0.82, "newer": 1.2}
"""The joined rows' measures (inches): a row, the line of a heading, and the right edges of the two samples' columns
from the card's left edge."""
COMB = {"gutter": 0.62, "bar": 0.185, "names": 0.705, "unit": 0.046, "arcs": 0.215, "least": 0.026}
"""The ranking's measures (inches): the room of the rows' labels at its left, the height of the tallest bar, the
band of the names, a rank's square, the room of the arcs under the squares and the depth of an arc between two
neighbours."""


def _rows(c: dict) -> list[dict]:
    """The rows the pages show: from the row the paper opens on, the rows of the stored window whose name differs
    between the two lists (a row that joins by name is not drawn)."""
    page = c["page"]
    start = [k for k, r in enumerate(page["rows"]) if r["gene"] == page["gene"]][0]
    return [r for r in page["rows"][start:] if r["older"]["name"] != r["newer"]["name"]]


def pages(ax, c: dict, top: float) -> tuple[float, float, float]:
    """Two pages of one series as deposited, on a blank axis in inches, their top at `top`: the rows of the stored
    window whose name differs (`_rows`), each list headed with its words and the releases it is dated to, the join by
    name between them (`draw.join`). A row lies on the ground of what the join makes of it (lost; on another gene's
    row), and the row the paper opens on in a frame. Returns the right edge of the second page, the pages' foot and
    the height of the opening row."""
    g = PAGE
    page = c["page"]
    rows = _rows(c)
    years = {int(r): ym[0] for r, ym in c["years"].items()}
    x1 = EDGE
    x2 = x1 + g["width"] + g["gap"]
    row_of = {r["gene"]: k for k, r in enumerate(rows)}
    height = g["head"] + len(rows) * g["row"] + g["foot"]
    base = top - height
    ys = [top - g["head"] - (k + 0.5) * g["row"] for k in range(len(rows))]
    for x, lst, side, words in ((x1, page["lists"][0], "older", "older list"),
                                (x2, page["lists"][1], "newer", "newer list")):
        _sheet(ax, x, base, g["width"], height)
        span = f"{lst['low']}–{lst['high']}" if lst["high"] > lst["low"] else str(lst["low"])
        a_year, b_year = years[lst["low"]], years[lst["high"]]
        when = f"{a_year}–{str(b_year)[2:]}" if a_year != b_year else str(b_year)
        _t(ax, x + 0.045, top - 0.075, words, "label", style.INK, fontweight="bold")
        _t(ax, x + 0.045, top - 0.19, f"release {span}, {when}")
        ax.plot([x + 0.04, x + g["width"] - 0.04], [top - g["head"] + 0.012] * 2, color=style.HAIRLINE,
                linewidth=style.LINE, zorder=5)
        for k, r in enumerate(rows):
            meaning, says = (("another", "the crossing arrows of the join") if r["by_name"] == "another" else
                             ("external", "the name in bold, lost by the join"))
            D.tinted(ax, x + g["inset"], ys[k] - g["row"] / 2, g["width"] - 2 * g["inset"], g["row"], meaning, says,
                     z=4)
            _t(ax, x + 0.045, ys[k], r["gene"], va="center_baseline")
            _t(ax, x + g["split"], ys[k], r[side]["name"], color=style.INK, fontweight="bold", va="center_baseline")
        lead = ys[row_of[page["gene"]]]
        ax.add_patch(Rectangle((x + g["inset"], lead - g["row"] / 2), g["width"] - 2 * g["inset"], g["row"],
                               facecolor="none", edgecolor=style.INK, linewidth=0.8, zorder=6))
    xa, xb = x1 + g["width"] + 0.03, x2 - 0.03
    D.join(ax, xa, xb, ys, [r["by_name"] for r in rows], [row_of.get(r["name_goes_to"]) for r in rows])
    _t(ax, (xa + xb) / 2, top - 0.19, "by name", color=style.INK, ha="center", fontweight="bold")
    return x2 + g["width"], base, ys[row_of[page["gene"]]]


def _card(ax, x: float, top: float, width: float, rows: list[tuple[str, str | None, str | None]],
          ground: tuple[str, str] | None) -> float:
    """A few rows of a count matrix as a box whose top left corner is (x, top) (`CARD`): each of `rows` (name, the
    count in the older sample, the count in the newer; None: the name is absent from that sample, the dashed open
    square of nothing). `ground` tints the rows (meaning, the words that say the same: `draw.tinted`). Returns the
    box's foot."""
    g = CARD
    height = len(rows) * g["row"] + 0.02
    ax.add_patch(Rectangle((x, top - height), width, height, facecolor=style.PAPER, edgecolor=style.SECONDARY,
                           linewidth=0.6, zorder=3))
    for k, (name, older, newer) in enumerate(rows):
        yc = top - 0.01 - (k + 0.5) * g["row"]
        if ground:
            D.tinted(ax, x + 0.012, yc - g["row"] / 2, width - 0.024, g["row"], ground[0], ground[1], z=4)
        _t(ax, x + 0.05, yc, name, "label", style.INK, fontweight="bold", va="center_baseline")
        for at, text in ((g["older"], older), (g["newer"], newer)):
            if text is None:
                D.knot(ax, "none", x + at - 0.04, yc, size=5.6, z=6)
            else:
                _t(ax, x + at, yc, text, "label", style.INK, ha="right", va="center_baseline")
    return top - height


def _lead(record: dict) -> tuple[str, str]:
    """The two names of the gene at the top of the ranking: the older list's and the newer list's."""
    fold = record["measures"]["log2_ratio"]["top"]
    new_name, first = [(n, r) for n, r in fold.items() if r["rank"] == 1][0]
    return first["other_names"][0], new_name


def _agree(src: Sources, record: dict) -> None:
    """Refuse to draw where the record of the two samples is not what the stated numbers of the panel count: the
    names of the ranking, those that are one gene under two names, and the molecules under the first gene's two
    names."""
    fold = record["measures"]["log2_ratio"]["top"]
    old_name, new_name = _lead(record)
    if old_name not in fold:
        raise ValueError(f"{old_name}: the older name of the first gene is not in the ranking")
    drawn = {"uc_lists.instance_top": len(fold),
             "uc_lists.instance_same_gene": sum(1 for r in fold.values() if r["one_gene_two_names"]),
             "uc_lists.instance_old_name_molecules": fold[old_name]["molecules"]["older"],
             "uc_lists.instance_new_name_molecules": fold[new_name]["molecules"]["newer"]}
    for key, value in drawn.items():
        if src.raw(key) is not None and src.raw(key) != value:
            raise ValueError(f"{key}: the record of the two samples holds {value}, the stated number {src.raw(key)}")


def joined(ax, src: Sources, record: dict, x: float, top: float, foot: float) -> float:
    """What each join makes of one gene, in the sheet's right column from `x`, between `top` and `foot`: under the
    two samples' column heads, the gene at the top of the ranking joined by name (its older name and its newer one,
    each with its molecules in the one sample and absent from the other) and, under it, joined by gene id (one row,
    its molecules in both samples in the same two columns). Returns the height of the middle of the first box."""
    g = CARD
    old_name, new_name = _lead(record)
    older, newer = (_say(src, "{uc_lists.instance_%s_name_molecules}" % side) for side in ("old", "new"))
    width = RIGHT - x
    need = 3 * g["head"] + 3 * g["row"] + 0.04
    y = top - max(0.0, (top - foot - need) / 2)
    _t(ax, x + 0.05, y - g["head"] / 2, "molecules")
    for at, words in ((g["older"], "older"), (g["newer"], "newer")):
        _t(ax, x + at, y - g["head"] / 2, words, ha="right")
    y -= g["head"]
    _t(ax, x, y - g["head"] / 2, "joined by name", color=style.INK)
    y -= g["head"]
    middle = y - 0.01 - g["row"]
    y = _card(ax, x, y, width, [(old_name, older, None), (new_name, None, newer)],
              ("external", "the two names of one gene, in bold"))
    _t(ax, x, y - g["head"] / 2 - 0.005, "joined by gene ID", color=style.INK)
    _card(ax, x, y - g["head"] - 0.005, width, [(new_name, older, newer)], None)
    return middle


def ranking(ax, record: dict, left: float, right: float) -> None:
    """The largest fold differences between the two samples joined by name, in rank order from the left, on a blank
    axis in inches whose foot is the foot of the arcs: each name written up its column in a band, its molecules in
    the older sample as a bar over the band and in the newer sample as a bar under it, on one linear scale whose
    one tick stands at the left of the upper bars; under the bars one square per rank; under the squares an arc
    between the two names of one gene where the ranking holds both, as deep as the two stand apart, so that an arc
    within another never meets it. A name that is one gene under two names (a renamed gene's row) is in the hue of
    names, the row of any other gene in grey: the two are keyed, with the arc, in the empty room over the right-hand
    bars."""
    g = COMB
    fold = record["measures"]["log2_ratio"]["top"]
    names = sorted(fold, key=lambda n: fold[n]["rank"])
    x0 = left + g["gutter"]
    pitch = (right - x0) / len(names)
    wide = 0.62 * pitch
    most = max(max(r["molecules"].values()) for r in fold.values())
    unit_y = g["arcs"] + g["unit"] / 2
    low = unit_y + g["unit"] / 2 + 0.03 + g["bar"]  # the foot of the names' band
    high = low + g["names"]
    at = {name: x0 + (k + 0.5) * pitch for k, name in enumerate(names)}
    for name in names:
        r = fold[name]
        renamed = r["one_gene_two_names"]
        hue = style.EXTERNAL if renamed else style.MUTED
        x = at[name]
        for value, base, sign in ((r["molecules"]["older"], high, 1), (r["molecules"]["newer"], low, -1)):
            tall = g["bar"] * value / most
            if tall > 0:
                ax.add_patch(Rectangle((x - wide / 2, base if sign > 0 else base - tall), wide, tall,
                                       facecolor=hue, edgecolor="none", zorder=3))
        ax.text(x, (low + high) / 2, name, rotation=90, fontsize=style.SIZE["small"], ha="center", va="center",
                color=style.INK if renamed else style.SECONDARY, zorder=4,
                fontweight="bold" if r["rank"] <= 2 else "normal")
        ax.add_patch(Rectangle((x - g["unit"] / 2, unit_y - g["unit"] / 2), g["unit"], g["unit"], facecolor=hue,
                               edgecolor="none", zorder=3))
    for base in (low, high):
        ax.plot([x0, right], [base, base], color=style.SECONDARY, linewidth=0.4, zorder=2)
    pairs = sorted({tuple(sorted((name, other), key=lambda n: fold[n]["rank"])) for name in names
                    for other in fold[name]["other_names"] if fold[name]["one_gene_two_names"] and other in fold})
    widest = max(at[b] - at[a] for a, b in pairs)
    foot = unit_y - g["unit"] / 2 - 0.012
    for a, b in pairs:
        reach = at[b] - at[a]
        depth = g["least"] + (g["arcs"] - 0.02 - g["least"]) * (reach - pitch) / (widest - pitch)
        ax.add_patch(Arc(((at[a] + at[b]) / 2, foot), reach, 2 * depth, theta1=180, theta2=360,
                         edgecolor=style.INK, linewidth=0.5, zorder=2))
    # the rows' words and the scale's one tick, in the gutter
    _t(ax, left + 0.05, (low + high) / 2, "molecules", rotation=90, ha="center")
    for y, words in ((high + 0.05, "older list"), (low - 0.055, "newer list")):
        _t(ax, x0 - 0.05, y, words, color=style.INK, ha="right")
    tick = 10 ** (len(str(int(most))) - 1)
    ty = high + g["bar"] * tick / most
    ax.plot([x0 - 0.035, x0], [ty, ty], color=style.SECONDARY, linewidth=style.LINE, zorder=2)
    ax.plot([x0, x0], [high, ty], color=style.SECONDARY, linewidth=style.LINE, zorder=2)
    _t(ax, x0 - 0.05, ty, D.count(tick), ha="right")
    # the key: the two hues of a bar and the arc, over the right-hand bars
    ky = high + g["bar"] - 0.03
    said = _t(ax, right, ky, "one gene’s two names", color=style.INK, ha="right")
    x = right - D.text_width(said) - 0.035
    ax.add_patch(Arc((x - 0.05, ky + 0.025), 0.1, 0.09, theta1=180, theta2=360, edgecolor=style.INK, linewidth=0.5,
                     zorder=2))
    x -= 0.2
    for hue, words in ((style.MUTED, "other genes"), (style.EXTERNAL, "renamed genes")):
        said = _t(ax, x, ky, words, color=style.INK, ha="right")
        x -= D.text_width(said) + 0.035
        ax.add_patch(Rectangle((x - 0.06, ky - 0.03), 0.06, 0.06, facecolor=hue, edgecolor="none", zorder=3))
        x -= 0.06 + 0.13


def problem(fig, src: Sources, top: float) -> float:
    """Panel a: the two pages joined by name, the rows each join makes of one gene, and the ranking of the largest
    fold differences; its title counts rows, of which several can be one gene's. Returns the panel's foot."""
    y = D.heading(fig, "a", _say(src, "renamed genes account for {uc_lists.instance_same_gene} of the "
                                      "{uc_lists.instance_top} rows with the largest fold differences"), LEFT, top)
    c = C.load("fig1")
    if c is None:
        raise sources.Awaited("the cases of the illustration (idtrack-repro paper cases)")
    record = src.json(INSTANCE)
    _agree(src, record)
    upper = PAGE["head"] + len(_rows(c)) * PAGE["row"] + PAGE["foot"] + 0.025
    ax = blank(fig, 0.0, y - 0.02 - upper, style.WIDTH, upper, xlim=(0, style.WIDTH), ylim=(0, upper))
    edge, foot, lead = pages(ax, c, upper)
    column = edge + 0.17
    middle = joined(ax, src, record, column, upper + 0.01, foot)
    _arrow(ax, edge + 0.035, middle, column - 0.03, middle)
    g = COMB
    lower = g["arcs"] + g["unit"] + 0.03 + 2 * g["bar"] + g["names"] + 0.01
    bottom = y - 0.02 - upper - 0.075 - lower
    comb = blank(fig, 0.0, bottom, style.WIDTH, lower, xlim=(0, style.WIDTH), ylim=(0, lower))
    ranking(comb, record, EDGE, RIGHT - 0.01)
    return bottom


# ---- b: the idea ------------------------------------------------------------------------------------------------

GEOMETRY = {"foot": 0.03, "key": 0.26, "band": 0.118, "band_tall": 0.1, "inner": 0.05, "gap": 0.085, "over": 0.075,
            "strip": 0.105, "strip_gap": 0.04, "labels": 0.3, "names": 0.13}
"""The drawing's measures (inches), from its foot up: the room under the lowest lane, and of the two lines of key
under it where the drawing has one (`graph`, `key`); how high over its lane the band of a name lies and how tall it
is; the room between a lane and the band of a second lane under it; the room between two groups of lanes; the room
between the highest band and the lowest dating strip; the height of a list's dating strip and the room between the
two lists'; the room of the axis's labels (the releases named, the years) between the upper strip and the axis's
rule; and the room of the assemblies' names over the rule."""
SHELF_X = (1.15, 3.3)
"""The release axis's left and right ends on the sheet (inches): left of it the words of each row, right of it the
answers and the card."""
ANSWERS = 3.47
"""The left edge of the answers and of the card (inches)."""
DRAWN = ("two_names", "two_genes")
"""The groups of the stored cases that panel b draws, each one thing that happens to a row (one gene under two
names; one name on two genes); with them, the first identifier of another database (`crossings`)."""
EVERY = ("two_names", "two_genes", "by_name", "ends")
"""Every group of the stored cases, in their order: `DRAWN` and two more (a new id under the same name, which is
followed by an inferred link; an id that ends, which has no gene to answer with). Extended Data Fig. 1a draws them
all with this module's drawing (`graph`)."""


def plain_axis(ax, x0: float, x1: float, y: float, first: int, last: int, years: dict[int, int],
               assemblies: dict[int, str], *, raised: tuple[int, ...] = (), asked: int | None = None,
               named: tuple[tuple[int, int], ...] = (), every: int = 2) -> P.Columns:
    """A plain axis of Ensembl's releases on a blank axis in inches, from `x0` to `x1` at height `y`: a rule, and
    under it one small volume per release, the volumes of one year in one grey (`style.SPINES`); the volumes of
    `raised` (the releases a list is dated to) and of `asked` (the target release) stand out of the row in black;
    under the volumes the releases of `named` (each a first and a last release, written "a–b" or "a") and the target
    release, and under those every `every`-th year in full (none where `every` is 0); a change of genome assembly is the open diamond on the
    rule, with the two assemblies' names at its sides. Returns the columns (`panels.Columns`) on which lanes and
    dating strips are drawn."""
    shown = list(range(first, last + 1))
    pitch = (x1 - x0) / len(shown)
    centre = {r: x0 + (k + 0.5) * pitch for k, r in enumerate(shown)}
    centre[0] = pitch
    at = P.Columns(centre)
    order = sorted(set(years.values()))
    tall = 0.055
    ax.plot([x0 - 0.02, x1 + 0.02], [y, y], color=style.SECONDARY, linewidth=style.LINE, zorder=3)
    for r in shown:
        strong = r in raised or r == asked
        ax.add_patch(Rectangle((at(r) - 0.42 * pitch, y - tall - (0.022 if strong else 0.0)), 0.84 * pitch,
                               tall + (0.044 if strong else 0.0) - 0.004,
                               facecolor=style.INK if strong else style.SPINES[order.index(years[r]) % 2],
                               edgecolor="none", zorder=4 if strong else 2))
    labels = [(a, b, f"{a}–{b}" if b > a else str(a)) for a, b in named]
    if asked is not None:
        labels.append((asked, asked, str(asked)))
    for a, b, words in labels:
        _t(ax, (at(a) + at(b)) / 2, y - tall - 0.035, words, color=style.INK, ha="center", va="top",
           fontweight="bold" if a == asked else "normal")
    before = None
    for year in order if every else ():  # every `every`-th year, where it keeps clear of the year named before it
        mine = [r for r in shown if years[r] == year]
        x = (at(mine[0]) + at(mine[-1])) / 2
        if year % every == 0 and (before is None or x - before >= 0.3):
            _t(ax, x, y - tall - 0.145, str(year), ha="center", va="top")
            before = x
    for r in shown[1:]:
        if assemblies[r] != assemblies[r - 1]:
            x = at.step(r)
            D.knot(ax, "assembly", x, y, size=4.6, z=7)
            _t(ax, x - 0.06, y + 0.075, assemblies[r - 1], ha="right")
            _t(ax, x + 0.06, y + 0.075, assemblies[r])
    return at


def dating_profile(ax, at: P.Columns, releases: list[int], missing: list[int], base: float, height: float,
                   ink: tuple[int, ...] = ()) -> None:
    """A list dating itself, on a rule at height `base` under a release axis (`plain_axis`): at each release a bar as
    tall as the logarithm of the list's identifiers that the release does not hold, between the least and the most
    that are counted (`height` for the most); the releases that hold every identifier are a gap on a grey ground the
    height of the strip. The releases of `ink` have their bar in black (a release a deposit states)."""
    import math

    some = [v for v in missing if v]
    floor = math.log10(min(some)) - 0.35
    top = math.log10(max(some)) - floor
    found = [r for r, v in zip(releases, missing) if not v]
    wide = 0.62 * at.centre[0]
    if found:
        ax.add_patch(Rectangle((at(min(found)) - at.half, base), at(max(found)) - at(min(found)) + 2 * at.half,
                               height, facecolor=style.BAND, edgecolor="none", zorder=1))
    ax.plot([at(releases[0]) - at.half, at.end(releases[-1])], [base, base], color=style.SECONDARY, linewidth=0.4,
            zorder=3)
    for r, v in zip(releases, missing):
        if v:
            tall = height * max(math.log10(v) - floor, 0.08 * top) / top
            ax.add_patch(Rectangle((at(r) - wide / 2, base), wide, tall, edgecolor="none", zorder=2,
                                   facecolor=style.INK if r in ink else style.MUTED))


def _heights(c: dict, drawn: tuple[str, ...] = DRAWN, key: bool = False) -> dict:
    """The drawing's heights from its foot up (`GEOMETRY`): the height of the lane of each group of `drawn` and of
    the identifier of another database under them (the two lanes of one name on two genes one under the other), the
    top of the lanes, the bases of the two lists' dating strips, the axis's rule and the drawing's whole height.
    With `key`, the lines of the key lie under the lowest lane."""
    g = GEOMETRY
    over = g["band"] + g["band_tall"] / 2  # from a lane to the top of the band over it
    kinds = [grp["kind"] for grp in c["groups"] if grp["kind"] in drawn] + ["crossing"]
    lanes: dict = {}
    top = g["foot"] + (g["key"] if key else 0.0)
    for kind in reversed(kinds):
        y = top + (g["gap"] if lanes else 0.0) + 0.03
        if kind == "two_genes":
            upper = y + over + g["inner"] + 0.03
            lanes[kind], top = (upper, y), upper + over
        else:
            lanes[kind], top = y, y + over
    lanes_top = top + 0.012
    strips = [lanes_top + g["over"] + g["strip"] + g["strip_gap"], lanes_top + g["over"]]
    rule = strips[0] + g["strip"] + g["labels"]
    return {"lanes": lanes, "lanes_top": lanes_top, "strips": strips, "rule": rule, "height": rule + g["names"]}


def _band(ax, at: P.Columns, shelf: tuple[int, int], a: int, b: int, y: float, text: str, lead: bool = False,
          reads: tuple[int, ...] = ()) -> None:
    """The band of a name or of another database's identifier over a gene's lane, at height y: the tint of a name
    from the release `a` to the release `b` between which Ensembl attached it to the gene (cut at the axis's ends),
    `text` written at its left end, or after the first of the releases it is read at (`reads`) where it has no room
    before it."""
    tall = GEOMETRY["band_tall"] + (0.012 if lead else 0.0)
    x0, x1 = at(max(a, shelf[0])) - at.half, at.end(min(b, shelf[1]))
    D.tinted(ax, x0 + 0.006, y - tall / 2, x1 - x0 - 0.012, tall, "external", text, z=3)
    words = _t(ax, x0 + 0.035, y - 0.002, text, "label" if lead else "small", style.INK, fontweight="bold",
               va="center_baseline")
    marks = sorted(at(r) for r in reads if a <= r <= b)
    if marks and x0 + 0.035 + D.text_width(words) > marks[0] - 0.045:
        words.set_x(marks[0] + 0.055)


def _versions(ax, at: P.Columns, steps_: list, y: float, lead: bool = False) -> None:
    """The tick of each new version a reading passes on its lane."""
    for step in steps_:
        if W.step_reason(step["reason"]) == "new_version":
            D.knot(ax, "version", at.step(step["new_release"]), y, size=8.0 if lead else 6.6, z=6)


def _entry(ax, at: P.Columns, release: int, y: float, band_y: float, kind: str = "inferred") -> None:
    """A name or another database's identifier read at one release: its mark on its band (the open square of a
    name, the filled square of another database's identifier) and the solid green entry down to the gene's lane,
    where the blue ribbon of Ensembl's record begins."""
    x = at(release)
    P.entry(ax, x, y, band_y)
    D.knot(ax, kind, x, band_y, size=4.8, z=8)


def _answer(ax, x: float, y: float, name: str | None, words: str | None = None, tied: bool = False) -> None:
    """An answer at the target release, at the end of its lane: its mark at (x, y) (the square of an answer, the
    mark of a tie, the dashed square of no gene) and, at the left edge of the answers (`ANSWERS`), the gene's name
    in bold ("no gene" in grey where there is none), then in grey what the answer is (`words`)."""
    if tied:
        _tie(ax, x, y)
    else:
        D.knot(ax, "answer" if name else "none", x, y, size=6.4, z=7)
    if name is None:
        _t(ax, ANSWERS, y, "no gene")
        return
    label = _t(ax, ANSWERS, y, name, color=style.INK, fontweight="bold")
    if words:
        _t(ax, ANSWERS + D.text_width(label) + 0.05, y, words)


def _derived_bend(ax, x0: float, y0: float, x1: float, y1: float, z: float = 4.3) -> None:
    """The successor by transcripts leaving one lane for another, as an S-curve from (x0, y0) to (x1, y1) as thick as
    a path of Ensembl's record (`draw.bend`), in the derived link's one fill (`style.SUCCESSOR`: pale blue with a
    blue outline), over a casing of paper."""
    thick, edge = style.RIBBON["path"], style.SUCCESSOR["linewidth"]
    D.bend(ax, x0, y0, x1, y1, z=z - 0.1, color=style.PAPER, width=thick + 1.6)
    D.bend(ax, x0, y0, x1, y1, z=z, color=style.SUCCESSOR["edgecolor"], width=thick)
    D.bend(ax, x0, y0, x1, y1, z=z + 0.05, color=style.SUCCESSOR["facecolor"], width=thick - 2 * edge)


def lanes_key(ax, x: float, y: float, right: float) -> None:
    """The key of the lanes' marks, from (x, y) on lines `style.LEAD["small"]` apart, broken where an entry would
    pass `right`: each mark drawn as the lanes draw it, then its words."""
    def band(at: float) -> float:
        D.tinted(ax, at, y_ - 0.045, 0.2, 0.09, "external", "a name or another database’s ID", z=3)
        D.knot(ax, "inferred", at + 0.1, y_, size=4.8, z=8)
        return 0.2

    def record(at: float) -> float:
        D.ribbon(ax, [at, at + 0.2], [y_, y_], "record", "path", z=4)
        return 0.2

    def version(at: float) -> float:
        D.ribbon(ax, [at, at + 0.12], [y_, y_], "record", "path", z=4)
        D.knot(ax, "version", at + 0.06, y_, size=6.6, z=7)
        return 0.12

    def ends(at: float) -> float:
        D.ribbon(ax, [at, at + 0.12], [y_, y_], "record", "path", z=4)
        D.knot(ax, "retirement", at + 0.12, y_, size=7.0, z=7)
        return 0.13

    def inferred(at: float) -> float:
        D.ribbon(ax, [at + 0.03, at + 0.21], [y_, y_], "inferred", "path", z=5)
        for end in (at + 0.03, at + 0.21):
            D.knot(ax, "inferred", end, y_, size=4.8, z=8)
        return 0.24

    def gene(at: float) -> float:
        D.knot(ax, "answer", at + 0.03, y_, size=6.4, z=7)
        return 0.06

    def tie(at: float) -> float:
        _tie(ax, at + 0.035, y_)
        return 0.07

    def none(at: float) -> float:
        D.knot(ax, "none", at + 0.035, y_, size=6.4, z=7)
        return 0.07

    items = ((band, "a name or another database’s ID, read at its list’s date"), (record, "Ensembl’s record"),
             (version, "a new version"), (ends, "the ID ends"), (inferred, "an inferred link"), (gene, "a gene"),
             (tie, "a tie"), (none, "no gene"))
    at, y_ = x, y
    for mark, words in items:
        long = D.measure(ax.figure, words, "small") + 0.32
        if at > x and at + long > right:
            at, y_ = x, y_ - style.LEAD["small"] - 0.015
        wide = mark(at)
        said = _t(ax, at + wide + 0.045, y_, words, color=style.INK)
        at += wide + 0.045 + D.text_width(said) + 0.15


def card(ax, c: dict, x: float, y: float, width: float, height: float) -> None:
    """The first answer as a card with its lower left corner at (x, y): the gene of the target release, with its
    release, its year and its gene id; under a rule the evidence of the answer, drawn as the lanes draw it (the name
    the row was read by, Ensembl's record, and the tick of a new version), which is also the key of the lanes' two
    hues."""
    rec = c["record"]
    years = {int(r): ym[0] for r, ym in c["years"].items()}
    ax.add_patch(Rectangle((x, y), width, height, facecolor=style.PAPER, edgecolor=style.INK, linewidth=0.7,
                           zorder=3))
    lx, top = x + 0.08, y + height
    _t(ax, lx, top - 0.085, f"release {rec['release']}, {years[rec['release']]}")
    ax.text(lx, top - 0.26, rec["name"], fontsize=style.SIZE["title"] + 3.0, fontweight="bold", color=style.INK,
            ha="left", va="center", zorder=5)
    _t(ax, lx, top - 0.425, P.base_id(rec["gene"]), color=style.INK)
    rule = top - 0.51
    ax.plot([lx, x + width - 0.08], [rule, rule], color=style.HAIRLINE, linewidth=style.LINE, zorder=5)
    for yy, (rests, words) in zip((rule - 0.085, rule - 0.2, rule - 0.315),
                                  (("name", f"the name {rec['asked']}"), ("record", "Ensembl’s record"),
                                   ("version", "a new version"))):
        if rests == "record":
            D.ribbon(ax, [lx, lx + 0.18], [yy, yy], "record", "path", z=5)
        elif rests == "version":
            D.ribbon(ax, [lx + 0.05, lx + 0.13], [yy, yy], "record", "path", z=5)
            D.knot(ax, "version", lx + 0.09, yy, size=7.4, z=7)
        else:
            ax.plot([lx + 0.03, lx + 0.18], [yy, yy], color=style.EXTERNAL, linewidth=0.9, zorder=5,
                    solid_capstyle="butt")
            D.knot(ax, "inferred", lx + 0.03, yy, size=4.8, z=7)
        _t(ax, lx + 0.24, yy, words, color=style.INK)


def graph(ax, c: dict, drawn: tuple[str, ...] = DRAWN, key: bool = False) -> None:
    """The idea as one drawing, on a blank axis in inches: a plain axis of Ensembl's releases (`plain_axis`) with the
    releases of the two lists drawn out of it and named, and the target release; under it the two lists dating
    themselves (`dating_profile`, each on its own logarithmic scale); under that the lanes of the gene ids followed,
    one group of `drawn` for each thing that happens to a row, each lane with the band of a name (or of another
    database's identifier) over the releases at which Ensembl attached it to the gene. A row is read where its
    list's date (a dotted line down from its strip) meets the band, and followed along Ensembl's record to the
    target release. One gene under two names runs into the card of its answer (`card`); one name on two genes ends,
    for the older list's row, in a tie of the lane's own gene and the gene that holds its transcripts (the successor
    by transcripts passes into that gene's lane in the derived link's fill, `_derived_bend`, and the one mark of the
    tie stands at the end of the row's own lane); an id that
    ends where a new id takes its name is followed by an inferred link, which leaves the lane within the id's last
    release for the name's band and comes down on the lane of the gene that carries the name there; an id that ends
    without a successor has no gene; an identifier of another database is read at the last release that attaches
    it. The four numerals stand on the things the line over the drawing names (`steps`); the card's lines of
    evidence key the lanes' two hues and the tick of a new version, and with `key` every mark of the lanes is named
    in two lines at the drawing's foot (`lanes_key`)."""
    g = GEOMETRY
    page = c["page"]
    older, newer = page["lists"]
    first, last = c["shelf"]
    years = {int(r): ym[0] for r, ym in c["years"].items()}
    assemblies = {int(r): name for r, name in c["assemblies"].items()}
    threads = c["threads"]
    groups = [grp for grp in c["groups"] if grp["kind"] in drawn]
    if c["groups"][0]["kind"] != "two_names" or len(groups) != len(drawn):
        raise ValueError("the stored cases do not hold the rows the drawing follows, the opening row first")
    h = _heights(c, drawn, key)
    rule = h["rule"]
    shelf = (first, last)
    lanes = h["lanes"]

    def name_at(gene: str, release: int) -> str:
        return [nm for nm, a_, b_ in threads[gene]["names"] if a_ <= release <= b_][0]

    # ---- the axis of releases, and each list dating itself under it
    dated = tuple(r for lst in (older, newer) for r in range(lst["low"], lst["high"] + 1))
    at = plain_axis(ax, SHELF_X[0], SHELF_X[1], rule, first, last, years, assemblies, raised=dated, asked=last,
                    named=tuple((lst["low"], lst["high"]) for lst in (older, newer)))
    x_end = at.end(last)
    since = c["made_with"]["graph"]["releases"][0]
    if since < first:
        D.break_mark(ax, SHELF_X[0] - 0.07, rule, lw=0.6, rise=0.035)
    _t(ax, EDGE, rule - 0.1, "Ensembl releases", "label", style.INK)
    _t(ax, EDGE, rule - 0.225, "IDs missing (log)")
    releases = list(range(first, last + 1))
    for k, (lst, words) in enumerate(((older, "older list"), (newer, "newer list"))):
        base = h["strips"][k]
        dating_profile(ax, at, releases, [lst["not_found"][str(r)] for r in releases], base, g["strip"])
        _t(ax, EDGE, base + g["strip"] / 2, words, "label", style.INK)
    D.numeral(ax, at(older["low"]) - at.half - 0.07, h["strips"][0] + g["strip"] / 2, 1)

    read_ys: dict[int, list[float]] = {0: [], 1: []}
    lead_y = lanes["two_names"]
    for grp in groups:
        kind, reads = grp["kind"], grp["reads"]
        if kind == "two_names":  # one gene id, the band of each of its names; each list reads it by its name
            y = lanes[kind]
            gene, band_y = grp["lanes"][0], y + g["band"]
            _t(ax, EDGE, (band_y + y) / 2, grp["words"], "label", style.INK)
            P.lane_of(ax, at, threads[gene], y, first, last)
            for nm, a_, b_ in threads[gene]["names"]:
                if nm:
                    _band(ax, at, shelf, a_, b_, band_y, nm, True,
                          tuple(r["read_at"] for r in reads if r["name"] == nm))
            D.ribbon(ax, [at(min(r["read_at"] for r in reads)), x_end], [y, y], "record", "lead", z=4)
            _versions(ax, at, reads[0]["steps"], y, True)
            for r in reads:
                _entry(ax, at, r["read_at"], y, band_y)
                read_ys[r["list"]].append(y)
            D.knot(ax, "answer", x_end, y, size=7.0, z=7)
            D.numeral(ax, at(reads[0]["read_at"]), y, 2, dx=-9.5)
            D.numeral(ax, at(reads[1]["read_at"] + 11), y, 3)
        elif kind == "two_genes":  # each list reads the name on the gene that carried it then; the older ends in a tie
            ys = dict(zip(grp["lanes"], lanes[kind]))
            asked = reads[0]["name"]
            _t(ax, EDGE, (lanes[kind][0] + g["band"] + lanes[kind][1]) / 2, grp["words"], "label", style.INK)
            for gene, ly in ys.items():
                P.lane_of(ax, at, threads[gene], ly, first, last)
                for nm, a_, b_ in threads[gene]["names"]:
                    if nm == asked:
                        _band(ax, at, shelf, a_, b_, ly + g["band"], nm,
                              reads=tuple(r["read_at"] for r in reads if r["gene"] == gene))
            for r in reads:
                ly = ys[r["gene"]]
                D.ribbon(ax, [at(r["read_at"]), x_end], [ly, ly], "record", "path", z=4)
                _versions(ax, at, r["steps"], ly)
                _entry(ax, at, r["read_at"], ly, ly + g["band"])
                read_ys[r["list"]].append(ly)
                others = [P.base_id(s["to"]) for s in r["steps"] if s["kind"] not in ("entry", "history")
                          and P.base_id(s["to"]) in ys and P.base_id(s["to"]) != r["gene"]]
                if r["status"] == "tie":  # the lane's own gene and the gene that holds its transcripts: one mark
                    for other in others:
                        _derived_bend(ax, x_end - 0.4, ly, x_end - 0.13, ys[other], z=4.3)
                    _answer(ax, x_end, ly, ", ".join(name_at(t, last) for t in [r["gene"], *others]), "a tie",
                            tied=True)
                else:
                    _answer(ax, x_end, ly, name_at(r["gene"], last))
        elif kind == "by_name":  # the id ends; the name it shared is carried by a new id: an inferred link
            y = lanes[kind]
            band_y, old = y + g["band"], grp["lanes"][0]
            _t(ax, EDGE, (band_y + y) / 2, grp["words"], "label", style.INK)
            out = [s for s in reads[0]["steps"] if W.step_reason(s["reason"]) == "shared_identifier_out"][0]
            into = [s for s in reads[0]["steps"] if W.step_reason(s["reason"]) == "shared_identifier_in"][0]
            new = P.base_id(into["to"])
            if out["release"] != threads[old]["versions"][-1][2]:
                raise ValueError(f"{old}: the inferred link does not leave at the id's last release")
            P.lane_of(ax, at, threads[old], y, first, last)
            P.lane_of(ax, at, threads[new], y, first, last)
            a_ = min(a for gene in (old, new) for nm, a, b in threads[gene]["names"] if nm == out["to"])
            b_ = max(b for gene in (old, new) for nm, a, b in threads[gene]["names"] if nm == out["to"])
            _band(ax, at, shelf, a_, b_, band_y, out["to"], reads=tuple(r["read_at"] for r in reads))
            stop, x_in = at.end(out["release"]), min(at(into["release"]), x_end - 0.03)
            x_out = stop - 0.05  # the link leaves within the id's last release, clear of the bar of its end
            D.ribbon(ax, [at(min(r["read_at"] for r in reads)), stop], [y, y], "record", "path", z=4)
            D.knot(ax, "retirement", stop, y, size=7.0, z=7)
            D.ribbon(ax, [x_out, x_out, x_in, x_in], [y + 0.03, band_y, band_y, y + 0.03], "inferred", "path", z=5)
            for x in (x_out, x_in):
                D.knot(ax, "inferred", x, band_y, size=4.8, z=8)
            for r in reads:
                _entry(ax, at, r["read_at"], y, band_y)
                read_ys[r["list"]].append(y)
            _answer(ax, x_end, y, name_at(new, last), "by an inferred link")
        elif kind == "ends":  # the id ends and the record names no successor: no gene
            y = lanes[kind]
            gene, band_y = grp["lanes"][0], y + g["band"]
            _t(ax, EDGE, (band_y + y) / 2, grp["words"], "label", style.INK)
            P.lane_of(ax, at, threads[gene], y, first, last)
            for nm, a_, b_ in threads[gene]["names"]:
                if nm:
                    _band(ax, at, shelf, a_, b_, band_y, nm, reads=tuple(r["read_at"] for r in reads))
            stop = at.end(threads[gene]["versions"][-1][2])
            D.ribbon(ax, [at(min(r["read_at"] for r in reads)), stop], [y, y], "record", "path", z=4)
            D.knot(ax, "retirement", stop, y, size=7.0, z=7)
            for r in reads:
                _entry(ax, at, r["read_at"], y, band_y)
                read_ys[r["list"]].append(y)
            ax.plot([stop + 0.05, x_end - 0.06], [y, y], color=style.MUTED, linewidth=0.5, dashes=(0.8, 2.4),
                    zorder=3)
            _answer(ax, x_end, y, None)
        else:
            raise ValueError(f"{kind}: a group of the stored cases that the drawing has no lane for")

    # ---- an identifier of another database: its band over the releases at which Ensembl attached it to the gene
    cross, y = c["crossings"][0], lanes["crossing"]
    gene, band_y = cross["gene"], y + g["band"]
    _t(ax, EDGE, (band_y + y) / 2, cross["words"], "label", style.INK)
    P.lane_of(ax, at, threads[gene], y, first, last)
    database = "UniProt" if "niprot" in cross["database"] else cross["database"]
    _band(ax, at, shelf, cross["first_release"], cross["last_release"], band_y, f"{database} {cross['identifier']}",
          reads=(cross["read_at"],))
    D.ribbon(ax, [at(cross["read_at"]), x_end], [y, y], "record", "path", z=4)
    _versions(ax, at, cross["steps"], y)
    _entry(ax, at, cross["read_at"], y, band_y, "answer_external")
    _answer(ax, x_end, y, cross["out"]["symbol"][0] if cross["out"].get("symbol") else gene)

    # ---- where each list reads its lanes: a dotted line from its own strip down to the lowest lane it reads
    for lst, k in ((older, 0), (newer, 1)):
        x = at(lst["read_at"])
        ax.plot([x, x], [min(read_ys[k]), h["strips"][k]], color=style.SECONDARY, linewidth=style.LINE,
                dashes=(1.0, 1.6), zorder=1.6)

    # ---- the card of the first answer, into which its lane runs; the key, where the drawing has one
    bottom = lead_y - 0.2
    top = h["strips"][0] + g["strip"] + 0.2
    card(ax, c, ANSWERS, bottom, RIGHT - 0.01 - ANSWERS, top - bottom)
    _arrow(ax, x_end + 0.05, lead_y, ANSWERS - 0.008, lead_y)
    D.numeral(ax, RIGHT - 0.01 - 0.1, top - 0.1, 4)
    if key:
        lanes_key(ax, EDGE, g["foot"] + style.LEAD["small"] + 0.07, RIGHT)


def steps(fig, left: float, top: float, words: tuple[str, ...] = STEPS) -> float:
    """The method's steps on one line whose top left corner is (`left`, `top`) inches: each its numeral
    (`draw.numeral`) and its words. Returns the height under the line."""
    tall = style.LEAD["small"] + 0.02
    ax = blank(fig, 0.0, top - tall, style.WIDTH, tall, xlim=(0, style.WIDTH), ylim=(0, tall))
    x = left + 0.055
    for k, text in enumerate(words):
        D.numeral(ax, x, tall / 2, k + 1)
        said = _t(ax, x + 0.085, tall / 2, text, color=style.INK)
        x += 0.085 + D.text_width(said) + 0.2
    return top - tall


def idea(fig, src: Sources, top: float) -> float:
    """Panel b: its title, the line of the four steps (`steps`) and the drawing (`graph`). Returns the panel's
    foot."""
    c = C.load("fig1")
    if c is None:
        raise sources.Awaited("the cases of the illustration (idtrack-repro paper cases)")
    held = c["made_with"]["graph"]["releases"]
    if src.raw("cost.releases") not in (None, held[1] - held[0] + 1):
        raise ValueError("the releases a call reads against are not the releases of the stored cases' graph")
    y = D.heading(fig, "b", "history travel: IDTrack dates each list and follows each ID to the chosen release",
                  LEFT, top)
    y = steps(fig, EDGE, y - 0.015)
    needs = _heights(c)["height"]
    ax = blank(fig, 0.0, y - 0.02 - needs, style.WIDTH, needs, xlim=(0, style.WIDTH), ylim=(0, needs))
    graph(ax, c)
    return y - 0.02 - needs


# ---- c: the problem repaired ---------------------------------------------------------------------------------------

TITLE_C = ("IDTrack pairs {uc_lists.instance_names_alone_own_rows} of {uc_lists.instance_names_alone_rows} rows\n"
           "with their own gene, from names alone")
"""Panel c's title, its result: the rows of the older sample that IDTrack, given their names alone, pairs with their
own gene's row in the newer, of the rows it reads (`SAMPLES`, `SAMPLES_OF`)."""
CALL = 'api.convert_many(ids, from_release="infer")'
"""The call of the package's own interface that dates a whole list from its own identifiers and reads it there."""
WAYS = "Python: `pip install idtrack` · browser: idtrack.app"
"""The two ways to run the call, on one line under it: the package as it installs (the command, code, between
backticks, which the sheet does not draw), and the web app's address."""
SAMPLES = (
    ("joined by name", "usual", False, "{uc_lists.instance_names_alone_name_rows}"),
    ("IDTrack, from names alone", "idtrack", True, "{uc_lists.instance_names_alone_own_rows}"),
    ("joined by gene ID", "other", False, "{aftk:after.survey.instance_open.by_id_meet}"),
)
"""The rows of the older sample that pair with their own gene's row in the newer, of `SAMPLES_OF`, by three routes:
a join by name, IDTrack given the names alone, and a join by the gene ids that both lists carry. Each with its
words, the kind of its mark (`style.MARKS`), whether the mark is filled, and its count as the figures' words write
it: a stated number, or a row of the table of analyses made after the opening."""
SAMPLES_OF = "{uc_lists.instance_names_alone_rows}"
"""The rows of the older sample that `SAMPLES` counts in."""


def _count(src: Sources, template: str) -> float:
    """The number that a count's words print, for the length of its bar."""
    return float(_say(src, template).replace(",", ""))


def repaired(fig, src: Sources, top: float, left: float, right: float) -> float:
    """Panel c, the opening example closed: its title the result (`TITLE_C`); the call as the package writes it, in
    one line on a grey ground, and under it the two ways to run it (`WAYS`); then the rows of the older sample that
    pair with their own gene's row in the newer by three routes (`SAMPLES`), each a bar on a track the length of all
    the rows, its mark before its words and its count after the bar; and under them what the counts are of. Returns
    the panel's foot."""
    edge = left + INDENT
    y = D.heading(fig, "c", _say(src, TITLE_C), left, top)
    tall = 0.97
    ax = blank(fig, 0.0, y - tall, style.WIDTH, tall, xlim=(0, style.WIDTH), ylim=(0, tall))
    ax.add_patch(Rectangle((edge, tall - 0.22), right - edge, 0.17, facecolor=style.LANE, edgecolor="none",
                           zorder=1))
    call = _t(ax, (edge + right) / 2, tall - 0.135, CALL, color=style.INK, ha="center", fontweight="bold")
    ways = _t(ax, (edge + right) / 2, tall - 0.3, WAYS.replace("`", ""), color=style.INK, ha="center")
    if max(D.text_width(call), D.text_width(ways)) > right - edge - 0.02:
        raise ValueError("the call or the ways to run it do not fit the call's ground")
    value_x = right - 0.07
    bar1 = value_x - 0.42
    bar0 = bar1 - 0.3
    of = _count(src, SAMPLES_OF)
    for k, (words, kind, filled, count) in enumerate(SAMPLES):
        yy = tall - 0.45 - k * 0.135
        D.mark(ax, edge + 0.04, yy, kind, filled, 3.6 if kind != "other" else 3.3)
        _t(ax, edge + 0.11, yy, words, "label", style.INK, fontweight="bold" if kind == "idtrack" else "normal")
        ax.add_patch(Rectangle((bar0, yy - 0.03), bar1 - bar0, 0.06, facecolor=style.LANE, edgecolor="none",
                               zorder=1))
        ax.add_patch(Rectangle((bar0, yy - 0.03), (bar1 - bar0) * _count(src, count) / of, 0.06, edgecolor="none",
                               facecolor=style.HISTORY if kind == "idtrack" else style.ROUTE_GREY[kind], zorder=2))
        _t(ax, value_x, yy, _say(src, count), "label", style.INK, ha="right",
           fontweight="bold" if kind == "idtrack" else "normal")
    _t(ax, edge, tall - 0.45 - len(SAMPLES) * 0.135 - 0.005,
       _say(src, "rows paired with their own gene, of " + SAMPLES_OF))
    return y - tall


# ---- d: four more tests ---------------------------------------------------------------------------------------------

SHARED = "after.uc_lists.shared_references"
"""The rows of the table of analyses made after the opening that hold the census's shared references read with their
gene ids hidden: `<SHARED>.all.<route>.right_weighted`, the share of rows read to their own gene, each reference
weighted by the series that carry it; `<SHARED>.references_tested`, the references read."""
PAIRS = (
    ("molecules on the right gene", "by name and by gene ID;\nof a possible {valc:recount.within_best}%",
     ("usual", False, "{valc:recount.within_symbol}%"),
     ("other", False, "{valc:recount.within_exact_id}%"),
     ("idtrack", True, "{valc:recount.within_idtrack}%")),
    ("gene IDs from names alone", "exact matching; {aftk:" + SHARED + ".references_tested} references",
     ("usual", False, "{aft:" + SHARED + ".all.exact_target.right_weighted}"),
     ("idtrack", True, "{aft:" + SHARED + ".all.idtrack_selfdated.right_weighted}")),
    ("names printed with primers", "HGNC’s table; {uc_lncrna.primers_names} names",
     ("usual", False, "{uc_lncrna.primers_committee_right}"),
     ("idtrack", False, "{uc_lncrna.primers_idtrack_right}")),
    ("IDs CELLxGENE Discover removed", "the portal’s migration; {portal.judged} IDs",
     ("usual", False, "{portal.rule_restored}"),
     ("idtrack", True, "{portal.idtrack_restored}")),
)
"""Four rows of numbers of later figures, in the order of the figures that show them (3c, 3f, 4b and 7b), each the
usual route beside IDTrack: each its words; in grey the routes of the numbers before IDTrack's and what the numbers
count in (on two lines where a row has a third number); then the numbers, each with the kind of its mark, whether
the mark is filled (IDTrack at the list's date or release; open: given no release) and the number as the figures'
words write it (a stated key, or a row of the table of analyses made after the opening), IDTrack's last. In order:
the molecules of the recounted library's held-out genes placed on the right gene (exact matching by name, and by gene
ID, the triangle of a join by gene ID: IDTrack converts the library's gene IDs; IDTrack given the library's release),
with the most that any relabeling can place; the rows of the census's shared references, read with their gene ids
hidden, that are given their own gene ID (exact matching to the current table; IDTrack dating each list by itself);
names that papers print with primers, matched to the gene the primers amplify (HGNC's table; IDTrack given no
release); gene ids that a portal's change of release removed, restored to the right gene (the portal's migration as
run; IDTrack given the portal's release)."""
KEY = (("usual", False, "the usual route"), ("idtrack", True, D.CALLED[True]), ("idtrack", False, D.CALLED[False]),
       ("other", False, D.TRIANGLE[False]))
"""The marks of panels c and d, keyed on one line under them, IDTrack's circle and the triangle in the words every
sheet keys them with (`draw.CALLED`, `draw.TRIANGLE`)."""


def elsewhere(fig, src: Sources, top: float, left: float, right: float) -> float:
    """Panel d: the rows of numbers of `PAIRS`, each on two lines (three where its grey words take two): its words,
    and in grey the routes of the numbers before IDTrack's with what the numbers count in; at the right the numbers,
    each after its mark: IDTrack's in large bold numerals in the last column, the others in the column before it, one
    above the other where a row has two. Returns the panel's foot."""
    edge = left + INDENT
    y = D.heading(fig, "d", "IDTrack does better than the usual route\nin four more tests", left, top)
    pitch, line = 0.25, style.LEAD["small"]
    heights = [pitch + line * sub.count("\n") for _, sub, *_ in PAIRS]
    tall = 0.04 + sum(heights)
    ax = blank(fig, 0.0, y - tall, style.WIDTH, tall, xlim=(0, style.WIDTH), ylim=(0, tall))
    second = right - 0.03
    first = second - 0.6
    yy = tall - 0.085
    for k, (words, sub, *numbers) in enumerate(PAIRS):
        _t(ax, edge, yy, words, "label", style.INK)
        for j, part in enumerate(sub.split("\n")):
            _t(ax, edge, yy - 0.118 - j * line, _say(src, part))
        if k:
            ax.plot([edge, right], [yy + 0.085] * 2, color=style.HAIRLINE, linewidth=style.LINE, zorder=1)
        *before, after = numbers
        levels = [yy - 0.05] if len(before) == 1 else [yy - j * 0.118 for j in range(len(before))]
        placed = [(first, at, number, 7.5, False) for at, number in zip(levels, before)]
        placed.append((second, sum(levels) / len(levels), after, 9.5, True))
        for x, at, (kind, filled, number), size, bold in placed:
            said = ax.text(x, at, _say(src, number), fontsize=size, ha="right", va="center",
                           color=style.INK if bold else style.SECONDARY, fontweight="bold" if bold else "normal",
                           zorder=6)
            D.mark(ax, x - D.text_width(said) - 0.06, at, kind, filled, 3.8 if bold else 3.4)
        yy -= heights[k]
    return y - tall


def _marks_key(fig, bottom: float, left: float) -> None:
    """The marks of panels c and d (`KEY`) on one line whose foot is `bottom`, from `left`."""
    tall = style.LEAD["small"]
    ax = blank(fig, 0.0, bottom, style.WIDTH, tall, xlim=(0, style.WIDTH), ylim=(0, tall))
    x = left + 0.04
    for kind, filled, words in KEY:
        D.mark(ax, x, tall / 2, kind, filled, 3.6 if kind != "other" else 3.3)
        said = _t(ax, x + 0.07, tall / 2, words, color=style.INK)
        x += 0.07 + D.text_width(said) + 0.13


# ---- the sheet ----------------------------------------------------------------------------------------------------


def _or_awaited(fig, letter: str, box: tuple[float, float, float, float], what: str, panel, *args):
    """Draw a panel (`panel(fig, *args)`) and return what it returns; where something it reads is awaited
    (`sources.Awaited`), take back what it drew and draw its letter and its frame in `box` (top, bottom, left,
    right), saying what it awaits (`panels.framed`), and return the frame's foot."""
    top, bottom, left, right = box
    before = (list(fig.axes), list(fig.texts), list(fig.artists), list(fig.patches))
    try:
        return panel(fig, *args)
    except sources.Awaited:
        for ax in [a for a in fig.axes if a not in before[0]]:
            ax.remove()
        for kept, now in zip(before[1:], (fig.texts, fig.artists, fig.patches)):
            for artist in [a for a in now if a not in kept]:
                artist.remove()
        style.letter(fig, letter, left, top + 0.012)
        framed(fig, left + INDENT, bottom + 0.1, right - left - INDENT, top - bottom - 0.2, what)
        return bottom


def draw(repository: Path, data: Path | None = None):
    """The figure, its four panels placed by hand from the top down (inches from the sheet's lower left corner), at
    the sizes of a sheet read at the printed width (`style.printed`)."""
    with style.printed():
        src = Sources(repository, data)
        fig = style.figure(HEIGHT)
        fig.canvas.draw()  # a renderer, for the widths of words
        top = HEIGHT - style.MARGIN - 0.01
        a_foot = _or_awaited(fig, "a", (top, top - 2.4, LEFT, RIGHT), "the two samples of the opening example",
                             problem, src, top)
        b_top = a_foot - 0.1
        b_foot = _or_awaited(fig, "b", (b_top, b_top - 2.25, LEFT, RIGHT), "the graph of the opening example", idea,
                             src, b_top)
        c_top = b_foot - 0.12
        middle = 2.44
        key = style.MARGIN + 0.02
        c_foot = _or_awaited(fig, "c", (c_top, key + 0.2, LEFT, middle - 0.1), "the opening example closed",
                             repaired, src, c_top, LEFT, middle - 0.02)
        d_foot = _or_awaited(fig, "d", (c_top, key + 0.2, middle + 0.06, RIGHT), "four more tests",
                             elsewhere, src, c_top, middle + 0.06, RIGHT)
        _marks_key(fig, key, EDGE)
        if min(c_foot, d_foot) < key + style.LEAD["small"]:
            raise ValueError(f"the last panels end {key + style.LEAD['small'] - min(c_foot, d_foot):.3f} in under "
                             "the key of the marks: set HEIGHT")
        return fig
