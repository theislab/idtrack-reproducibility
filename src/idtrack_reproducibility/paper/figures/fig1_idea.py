"""Figure 1 of the paper, in three parts that read from the top down: a problem, an idea and what the idea returns.

- a, the problem (`problem`): two samples of one public series, which is named between them, as their gene lists
  were deposited, each stamped with the releases it is dated to, joined by name; what the join makes of one gene
  (its molecules under one name in the older sample and under another in the newer, each absent from the other);
  and the fifty largest fold differences between the two samples in rank order, each name with its molecules in the
  older sample over it and in the newer under it, the two names of one gene joined by an arc where both are among
  the fifty (`pages`, `joined`, `ranking`);
- b, the idea (`idea`): the shelf of Ensembl's releases with the releases of the two lists drawn out of it; under it
  three lists dating themselves, a deposit that states another release than its gene ids tell, set apart, and the
  two samples (`deposit`); under that the lanes of the gene ids followed, one group for each thing that happens to
  a row, each lane under the band of a name (or of another database's identifier) that lies over the releases at
  which Ensembl attached it to the gene, a row read where its list's date meets the band or the lane and followed
  to the release asked for, the lanes' marks named in one line of key at the drawing's foot (`KEY`); at the right
  what each reading answers (a gene, a tie, no gene), the first answer as a card with what it rests on and the
  gene's identifiers in other databases (`graph`, `card`);
- c, what one call returns (`payoff`): at the left three situations of the paper with what the usual route reads
  of each and what IDTrack reads, the first the census's shared references read from their names alone, under a
  key of the panel's four marks (`gains`); at the right, under the row of panel a and the card of panel b, the
  call as one line, the row of panel a as it reads once both names are read to their gene, and the rows of the
  older sample that pair with their own gene's row by IDTrack from the names alone, by name and by gene id
  (`restored`).

Each panel is a function that takes the figure, the sources and its place in inches; `draw` places them from the top
down, and the right-hand parts of the three share one left edge (`COLUMN`). Every identifier, name, release and year
drawn is read from the stored cases (`paper.cases`) or from the survey's records (the two samples; the deposit);
every number printed is a stated key read through the registry or a row of the table of analyses made after the
opening, which carries a dagger.
"""
from __future__ import annotations

from pathlib import Path

from matplotlib.patches import Arc, Rectangle

from idtrack_reproducibility import words as W
from idtrack_reproducibility.paper import cases as C
from idtrack_reproducibility.paper import numbers, sources
from idtrack_reproducibility.paper.figures import blank, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures import panels as P
from idtrack_reproducibility.paper.figures.panels import Sources, framed

__all__ = ["HEADLINE", "HEIGHT", "card", "deposit", "draw", "gains", "graph", "idea", "joined", "pages", "payoff",
           "problem", "ranking", "restored"]

HEIGHT = 6.45
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
HEADLINE = ("Joined by name, two gene lists of different dates turn renamed genes into differences; IDTrack dates "
            "each list from its own identifiers and follows every identifier through Ensembl's releases to the gene "
            "of the release asked for.")
LEFT = style.MARGIN + 0.01
RIGHT = style.WIDTH - style.MARGIN - 0.01
INDENT = 0.16
"""A panel's title and the left edge of its drawing stand this far right of its letter (inches)."""
EDGE = LEFT + INDENT
"""The shared left edge of the titles and the drawings."""
COLUMN = 3.36
"""The left edge of the sheet's right column: the joined rows of panel a, the card and the answers of panel b, the
call and the example of panel c."""
RECORDS = "results/experiments/survey/records/"
INSTANCE = RECORDS + f"census/instance_{C.FIG1['series']}.json"
"""The survey's record of the two samples: the molecules under each name of the ranking (panel a)."""
ORGANISM = {"homo_sapiens": "human", "mus_musculus": "mouse"}
"""An organism in a word, for a list that is not of the organism whose shelf the sheet draws."""


def _say(src: Sources, template: str) -> str:
    """`template` with its stated numbers (`Sources.words`); a number that is not registered is awaited
    (`sources.Awaited`), so that its panel says so instead of printing a blank."""
    keys = D._KEY.findall(template) + [key for part, key in D._PART.findall(template) if part in D.VALUE_PARTS]
    for key in keys:
        if key not in src.values.values:
            raise sources.Awaited(f"the stated number {key}")
    return src.words(template)


def _tie(ax, x: float, y: float, size: float = 5.4, z: float = 7) -> None:
    """The mark of a tie, an answer that names several genes, centred on (x, y) of an axis in inches (`draw.tied`),
    `size` points tall."""
    h = size / 72
    D.tied(ax, x - h / 2, y - h / 2, h, h, z=z)


def _arrow(ax, x0: float, y0: float, x1: float, y1: float, color: str = style.INK) -> None:
    ax.annotate("", (x1, y1), (x0, y0), zorder=6, annotation_clip=False,
                arrowprops={"arrowstyle": "-|>", "color": color, "lw": 0.7, "mutation_scale": 5.5, "shrinkA": 0,
                            "shrinkB": 0})


# ---- a: the problem --------------------------------------------------------------------------------------------

PAGE = {"width": 1.26, "gap": 0.34, "row": 0.086, "head": 0.112, "foot": 0.105, "split": 0.715, "base": 0.115,
        "inset": 0.026}
"""The pages' measures (inches): a page's width, the room of the join between two pages, a row, the head, the blank
foot that a page's stamp is set on, where a row's name begins, the height of the pages' lower edge, and how far
within the page's edge a row's ground and the frame of the row the paper opens on stand."""
SHOWN = slice(2, -1)
"""The rows of the stored window that the pages show: a contiguous excerpt of it, from the row the paper opens on,
that holds every way a row joins by name (meets, finds none, meets another gene's row)."""
MATRIX = {"width": 1.74, "row": 0.13, "head": 0.105, "older": 1.0, "newer": 1.6}
"""The joined rows' measures (inches): the page's width, a row, the head, and the right edges of the
two samples' columns from the page's left edge."""
COMB = {"gutter": 0.44, "bar": 0.19, "names": 0.6, "unit": 0.046, "arcs": 0.25, "least": 0.026}
"""The ranking's measures (inches): the room of the rows' labels at its left, the height of the tallest bar, the
band of the names, a rank's square, the room of the arcs under the squares and the depth of an arc between two
neighbours."""


def pages(ax, c: dict, src: Sources) -> tuple[float, float]:
    """Two pages of one series as deposited, on a blank axis in inches: the rows of the stored window (`SHOWN`),
    each list's accession and its count of rows on its head, the join by name between them (`draw.join`), each
    page stamped with the releases it is dated to, and under the join the series that both samples are of. A row
    whose name differs between the two lists lies on a ground, and the row the paper opens on in a frame, both
    within the page's edge (`PAGE`). Returns the right edge of the second page and the height of the middle of the
    pages."""
    g = PAGE
    page = c["page"]
    rows = page["rows"][SHOWN]
    years = {int(r): ym[0] for r, ym in c["years"].items()}
    x1 = EDGE
    x2 = x1 + g["width"] + g["gap"]
    row_of = {r["gene"]: k for k, r in enumerate(rows)}
    differ = [k for k, r in enumerate(rows) if r["older"]["name"] != r["newer"]["name"]]
    grounds = {k: (("another", "the crossing arrows of the join") if rows[k]["by_name"] == "another" else
                   ("external", "the name in bold, lost by the join")) for k in differ}
    ys: list[float] = []
    height = g["head"] + len(rows) * g["row"] + g["foot"]
    for x, lst, side, key in ((x1, page["lists"][0], "older", "fig1.a.older.rows"),
                              (x2, page["lists"][1], "newer", "fig1.a.newer.rows")):
        ys = D.listing(ax, x, g["base"], g["width"], lst["sample"], None,
                       [(r["gene"], r[side]["name"]) for r in rows], pitch=g["row"], top=g["head"], foot=g["foot"],
                       split=g["split"], bold=differ)
        for k, (meaning, says) in grounds.items():
            D.tinted(ax, x + g["inset"], ys[k] - g["row"] / 2, g["width"] - 2 * g["inset"], g["row"], meaning, says,
                     z=4)
        ax.add_patch(Rectangle((x + g["inset"], ys[row_of[page["gene"]]] - g["row"] / 2),
                               g["width"] - 2 * g["inset"], g["row"], facecolor="none", edgecolor=style.INK,
                               linewidth=0.8, zorder=6))
        ax.text(x + g["width"] - 0.11, g["base"] + height - 0.025, _say(src, f"{{{key}}} rows"),
                fontsize=style.SIZE["small"], color=style.SECONDARY, ha="right", va="top", zorder=5)
        span = f"{lst['low']}–{lst['high']}" if lst["high"] > lst["low"] else str(lst["low"])
        a_year, b_year = years[lst["low"]], years[lst["high"]]
        when = f"{a_year}–{str(b_year)[2:]}" if a_year != b_year else str(b_year)
        D.stamp(ax, x + g["width"] / 2, g["base"] - 0.005, f"release {span}", when, width=0.72, height=0.2, angle=0)
    xa, xb = x1 + g["width"] + 0.03, x2 - 0.03
    D.join(ax, xa, xb, ys, [r["by_name"] for r in rows], [row_of.get(r["name_goes_to"]) for r in rows])
    ax.text((xa + xb) / 2, g["base"] + height - g["head"] / 2 - 0.004, "by name", fontsize=style.SIZE["small"],
            ha="center", va="center", color=style.INK, fontweight="bold", zorder=6)
    ax.text((xa + xb) / 2, g["base"] - 0.062, f"series {page['series']}", fontsize=style.SIZE["small"],
            ha="center", va="center", color=style.SECONDARY, zorder=6)
    return x2 + g["width"], g["base"] + height / 2


def _matrix(ax, x: float, y: float, rows: list[tuple[str, str | None, str | None, str | None]],
            ground: str | None, says: str, width: float | None = None, unit: str | None = None) -> float:
    """A few rows of a count matrix as a page with its lower left corner at (x, y) (`MATRIX`): under the two samples'
    column heads each of `rows` (name, a grey line under it or None, the count in the older sample, the count in the
    newer; None: the name is absent from that sample, the dashed open square of nothing). `ground` tints the rows
    (`draw.tinted`, with `says`); `width` is the page's where it is not `MATRIX`'s; `unit` is written at the left of
    the head. Returns the page's height."""
    g = dict(MATRIX)
    if width is not None:  # a narrower page: the two columns keep their distance from its right edge
        g.update(older=g["older"] - g["width"] + width, newer=g["newer"] - g["width"] + width, width=width)
    tall = [g["row"] + (0.07 if sub else 0.0) for _, sub, _, _ in rows]
    height = g["head"] + sum(tall) + 0.03
    D.page(ax, x, y, g["width"], height, corner=0.07)
    top = y + height
    if unit:
        ax.text(x + 0.05, top - 0.03, unit, fontsize=style.SIZE["small"], color=style.SECONDARY, ha="left",
                va="top", zorder=5)
    for at, words in ((g["older"], "older"), (g["newer"], "newer")):
        ax.text(x + at, top - 0.03, words, fontsize=style.SIZE["small"], color=style.SECONDARY, ha="right",
                va="top", zorder=5)
    ax.plot([x + 0.04, x + g["width"] - 0.04], [top - g["head"] + 0.004] * 2, color=style.HAIRLINE,
            linewidth=style.LINE, zorder=5)
    yt = top - g["head"]
    for (name, sub, older, newer), h in zip(rows, tall):
        if ground:
            D.tinted(ax, x + 0.012, yt - h, g["width"] - 0.024, h, ground, says, z=4)
        yc = yt - g["row"] / 2
        ax.text(x + 0.05, yc, name, fontsize=style.SIZE["title"], fontweight="bold", color=style.INK, ha="left",
                va="center_baseline", zorder=5)
        if sub:
            ax.text(x + 0.05, yc - 0.095, sub, fontsize=style.SIZE["small"], color=style.SECONDARY, ha="left",
                    va="center_baseline", zorder=5)
        for at, text in ((g["older"], older), (g["newer"], newer)):
            if text is None:
                D.knot(ax, "none", x + at - 0.035, yc, size=5.4, z=6)
            else:
                ax.text(x + at, yc, text, fontsize=style.SIZE["title"], color=style.INK, ha="right",
                        va="center_baseline", zorder=5)
        yt -= h
    return height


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


def joined(ax, src: Sources, record: dict, middle: float) -> None:
    """What the join by name makes of one gene, as a third page beside the two (`_matrix`): the gene at the top of
    the ranking under its older name and under its newer one, each with its molecules in the one sample and absent
    from the other."""
    old_name, new_name = _lead(record)
    rows = [(old_name, None, _say(src, "{uc_lists.instance_old_name_molecules}"), None),
            (new_name, None, None, _say(src, "{uc_lists.instance_new_name_molecules}"))]
    height = MATRIX["head"] + 2 * MATRIX["row"] + 0.03
    _matrix(ax, COLUMN, middle - height / 2, rows, "external", "the two names of one gene, in bold",
            unit="molecules")


def ranking(ax, record: dict, left: float, right: float) -> None:
    """The largest fold differences between the two samples joined by name, in rank order from the left, on a blank
    axis in inches whose foot is the foot of the arcs: each name written up its column in a band, its molecules in
    the older sample as a bar over the band and in the newer sample as a bar under it, on one linear scale; under
    the bars one square per rank; under the squares an arc between the two names of one gene where the ranking holds
    both, as deep as the two stand apart, so that an arc within another never meets it; a line under the first arcs
    says what an arc is (a square in the hue of names without one has its other name outside the ranking). A name
    that is one gene under two names is in the hue of names, any other in grey."""
    g = COMB
    fold = record["measures"]["log2_ratio"]["top"]
    names = sorted(fold, key=lambda n: fold[n]["rank"])
    x0 = left + g["gutter"]
    pitch = (right - x0) / len(names)
    wide = 0.62 * pitch
    most = max(max(r["molecules"].values()) for r in fold.values())
    unit_y = g["arcs"] + g["unit"] / 2
    low = unit_y + g["unit"] / 2 + 0.035 + g["bar"]  # the foot of the names' band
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
    ax.add_patch(Arc((left + 0.045, 0.075), 0.09, 0.09, theta1=180, theta2=360, edgecolor=style.INK, linewidth=0.5,
                     zorder=2))
    ax.text(left + 0.115, 0.045, f"both names among the {len(names)}", fontsize=style.SIZE["small"],
            color=style.SECONDARY, ha="left", va="center")
    for y, words in ((high + g["bar"] / 2, "molecules,\nolder"), (low - g["bar"] / 2, "newer")):
        ax.text(left, y, words, fontsize=style.SIZE["small"], color=style.SECONDARY, ha="left", va="center",
                linespacing=1.05)


def problem(fig, src: Sources, top: float) -> float:
    """Panel a: the two pages joined by name, the rows the join makes of one gene, and the ranking of the largest
    fold differences. Returns the panel's foot."""
    y = D.heading(fig, "a", _say(src, "joined by name, {uc_lists.instance_same_gene} of the {uc_lists.instance_top} "
                                      "largest fold differences are one gene under two names"), LEFT, top)
    c = C.load("fig1")
    if c is None:
        raise sources.Awaited("the cases of the illustration (idtrack-repro paper cases)")
    record = src.json(INSTANCE)
    _agree(src, record)
    upper = PAGE["base"] + PAGE["head"] + len(c["page"]["rows"][SHOWN]) * PAGE["row"] + PAGE["foot"] + 0.02
    ax = blank(fig, 0.0, y - 0.02 - upper, style.WIDTH, upper, xlim=(0, style.WIDTH), ylim=(0, upper))
    edge, middle = pages(ax, c, src)
    joined(ax, src, record, middle)
    _arrow(ax, edge + 0.07, middle, COLUMN - 0.05, middle)
    g = COMB
    lower = g["arcs"] + g["unit"] + 0.035 + 2 * g["bar"] + g["names"] + 0.02
    foot = y - 0.02 - upper - 0.06 - lower
    comb = blank(fig, 0.0, foot, style.WIDTH, lower, xlim=(0, style.WIDTH), ylim=(0, lower))
    ranking(comb, record, EDGE, RIGHT - 0.01)
    return foot


# ---- b: the idea ------------------------------------------------------------------------------------------------

GEOMETRY = {"foot": 0.035, "key": 0.09, "band": 0.112, "band_tall": 0.08, "inner": 0.045, "gap": 0.085, "over": 0.075,
            "strip": 0.1, "strip_gap": 0.035, "apart": 0.055, "said": 0.095, "ring": 3.0, "years": 0.15,
            "volume": 0.21, "lift": 0.04, "names": 0.1, "spine": 0.07, "seam": 0.011, "every": 5, "clear": 2}
"""The drawing's measures (inches), from its foot up: the room under the key of the lanes' marks and the room of that
key's line under the lowest lane; how high over its lane the band of a name lies and how tall it is; the room
between a lane and the band of a second lane under it; the room between two groups of lanes; the room between the
highest band and the lowest dating strip; the height of a list's dating strip and the room between the two samples';
the room that sets the deposit's strip apart from them and, over it, the room of the line that says what the
deposit's strip shows; the size of a strip's ring (points: two rings of neighbouring releases stand apart); the room
of the years under the shelf; a volume's height and the lift of a volume drawn out; the room of the assemblies'
names over the shelf; the width of a volume whose spine carries its number and the room between two such neighbours;
and which releases' spines do beside those the drawing names (every fifth that stands more than `clear` releases
from one of them)."""
TIED = 0.12
"""How far before the end of a lane the mark of a tie stands where another reading ends on that lane (inches): a
stretch of the lane lies between the two marks, so that each reads."""
KEY = (("read", "where a row is read"), ("version", "new version"), ("retirement", "id ends"),
       ("inferred", "inferred link"), ("tie", "tie"))
"""The key of the lanes' marks, one line at the drawing's foot: each mark as the lanes draw it, and its words."""
SHELF_X = (1.05, 3.2)
"""The shelf's left and right ends on the sheet (inches): left of it the words of each row, right of it the sheet's
right column (`COLUMN`)."""


def _heights(c: dict) -> dict:
    """The drawing's heights from its foot up (`GEOMETRY`): the height of each group's lane (of its upper lane
    where one name is on two genes, and how far under it the lower one lies), the top of the lanes, the bases of the
    two samples' dating strips, the line that says what the deposit's strip shows, the base of that strip, the
    shelf's board and the drawing's whole height. Under the lowest lane lies the line of the key (`_key`)."""
    g = GEOMETRY
    kinds = [grp["kind"] for grp in c["groups"]] + ["crossing"] * len(c["crossings"])
    under = 0.03 + g["inner"] + g["band_tall"] / 2 + g["band"]
    over = [g["band"] + g["band_tall"] / 2 + (0.012 if k == 0 else 0.0) for k in range(len(kinds))]
    slots = [up + 0.03 + (under if kind == "two_genes" else 0.0) for up, kind in zip(over, kinds)]
    lanes_top = g["foot"] + g["key"] + sum(slots) + g["gap"] * (len(slots) - 1)
    lanes, y = [], lanes_top
    for up, slot in zip(over, slots):
        lanes.append(y - up)
        y -= slot + g["gap"]
    strips = [lanes_top + g["over"] + g["strip"] + g["strip_gap"], lanes_top + g["over"]]
    stated = strips[0] + g["strip"] + g["apart"] + g["said"]
    said = stated - g["said"] / 2 - 0.004
    board = stated + g["strip"] + g["years"]
    return {"lanes": lanes, "under": under, "lanes_top": lanes_top, "strips": strips, "said": said, "stated": stated,
            "board": board, "height": board + g["volume"] + g["lift"] + g["names"]}


def _spines(ax, at: P.Columns, years: dict[int, int], board: float, numbered: set[int], lift: dict[int, float],
            asked: int) -> None:
    """The volumes whose spines carry their numbers, drawn over the shelf's row (`draw.volume`): a volume of the row
    is narrower than a number is tall, so each of these is `GEOMETRY["spine"]` wide and stands in front of its
    neighbours, centred on its column (two neighbours side by side over the middle of their two columns), and its
    number is set on the middle of the spine by its figures, which have no descender. In the shelf's own colours: a
    release that a list is dated to (`lift`) drawn out in the secondary grey, the release asked for in ink, any
    other in its year's grey."""
    g = GEOMETRY
    order = sorted(set(years.values()))
    runs: list[list[int]] = []
    for r in sorted(numbered):
        if runs and runs[-1][-1] == r - 1:
            runs[-1].append(r)
        else:
            runs.append([r])
    for run in runs:
        left = (at(run[0]) + at(run[-1])) / 2 - (len(run) * g["spine"] + (len(run) - 1) * g["seam"]) / 2
        for k, r in enumerate(run):
            strong = r in lift or r == asked
            x, y = left + k * (g["spine"] + g["seam"]), board + lift.get(r, 0.0)
            tall = g["volume"] + (0.03 if r == asked else 0.0)
            fill = style.INK if r == asked else (style.SECONDARY if r in lift else
                                                 style.SPINES[order.index(years[r]) % 2])
            D.volume(ax, x, y, g["spine"], tall, fill=fill, edge=style.INK if strong else style.SECONDARY,
                     text=style.PAPER if strong else style.INK, z=4.5 if r in lift else 3.5)
            ax.text(x + g["spine"] / 2, y + 0.47 * tall, str(r), rotation=90, rotation_mode="anchor", ha="center",
                    va="center_baseline", fontsize=style.SIZE["small"], color=style.PAPER if strong else style.INK,
                    fontweight="bold" if strong else "normal", zorder=4.8 if r in lift else 3.8)


def _band(ax, at: P.Columns, shelf: tuple[int, int], a: int, b: int, y: float, text: str, lead: bool = False,
          reads: tuple[int, ...] = (), label: bool = True) -> None:
    """The band of a name or of another database's identifier over a gene's lane, at height y: the tint of a name
    from the release `a` to the release `b` between which Ensembl attached it to the gene (cut at the shelf's ends),
    `text` written at its left end, or after the first of the releases it is read at (`reads`) where it has no room
    before it."""
    tall = GEOMETRY["band_tall"] + (0.016 if lead else 0.0)
    x0, x1 = at(max(a, shelf[0])) - at.half, at.end(min(b, shelf[1]))
    D.tinted(ax, x0 + 0.006, y - tall / 2, x1 - x0 - 0.012, tall, "external", text, z=3)
    if not label:
        return
    words = ax.text(x0 + 0.035, y - 0.002, text, fontsize=style.SIZE["label" if lead else "note"],
                    fontweight="bold", color=style.INK, ha="left", va="center_baseline", zorder=6)
    marks = sorted(at(r) for r in reads if a <= r <= b)
    if marks and x0 + 0.035 + D.text_width(words) > marks[0] - 0.045:
        words.set_x(marks[0] + 0.055)


def _versions(ax, at: P.Columns, steps: list, y: float, lead: bool = False) -> None:
    """The tick of each new version a reading passes on its lane."""
    for step in steps:
        if W.step_reason(step["reason"]) == "new_version":
            D.knot(ax, "version", at.step(step["new_release"]), y, size=8.0 if lead else 6.6, z=6)


def _entry(ax, at: P.Columns, release: int, y: float, band_y: float, kind: str = "inferred",
           lead: bool = False) -> None:
    """A name or another database's identifier read at one release: its mark on its band (the open square of a
    name, the filled square of another database's identifier), the solid green entry down to the gene's lane, and
    the ring where the lane is read."""
    x = at(release)
    P.entry(ax, x, y + 0.012, band_y)
    D.knot(ax, kind, x, band_y, size=4.6, z=8)
    D.knot(ax, "read", x, y, size=6.8 if lead else 6.0, z=9)


def _key(ax, x: float, y: float) -> None:
    """The key of the lanes' marks (`KEY`) on one line from x at height y: each mark drawn as the lanes draw it (the
    ring where a row is read; the tick of a new version and the bar of an id's end, each on a stretch of Ensembl's
    record; the dashed link between its two open squares; the mark of a tie), then its words in the sheet's
    smallest grey type."""
    for kind, words in KEY:
        if kind == "read":
            D.knot(ax, "read", x + 0.035, y, size=6.0, z=9)
            wide = 0.07
        elif kind == "tie":
            _tie(ax, x + 0.0375, y)
            wide = 0.075
        elif kind == "inferred":
            D.ribbon(ax, [x + 0.03, x + 0.19], [y, y], "inferred", "path", z=5)
            for end in (x + 0.03, x + 0.19):
                D.knot(ax, "inferred", end, y, size=4.6, z=8)
            wide = 0.22
        else:
            D.ribbon(ax, [x, x + 0.12], [y, y], "record", "path", z=4)
            tick = kind == "version"
            D.knot(ax, kind, x + (0.06 if tick else 0.12), y, size=6.6 if tick else 7.0, z=7)
            wide = 0.12 if tick else 0.13
        said = ax.text(x + wide + 0.04, y, words, fontsize=style.SIZE["small"], color=style.SECONDARY, ha="left",
                       va="center")
        x += wide + 0.04 + D.text_width(said) + 0.12


def _answer(ax, x: float, y: float, name: str | None, gene: str | None = None, words: str | None = None,
            tied: bool = False) -> None:
    """An answer at the release asked for, at the end of its lane: its mark at (x, y) (the square of an answer, the
    mark of a tie, the dashed square of no gene) and, at the left edge of the sheet's right column, the gene's name
    in bold ("no gene" where there is none), then in grey its gene id and what the answer is (`words`; for a tie,
    the gene it is tied with)."""
    if tied:
        _tie(ax, x, y)
    else:
        D.knot(ax, "answer" if name else "none", x, y, size=6.4, z=7)
    if name is None:
        ax.text(COLUMN, y, "no gene", fontsize=style.SIZE["tick"], color=style.SECONDARY, ha="left", va="center")
        return
    label = ax.text(COLUMN, y, name, fontsize=style.SIZE["tick"], fontweight="bold",
                    color=style.INK, ha="left", va="center")
    left = COLUMN + D.text_width(label) + 0.045
    for text in (gene, words):
        if text:
            more = ax.text(left, y, text, fontsize=style.SIZE["small"], color=style.SECONDARY, ha="left",
                           va="center")
            left += D.text_width(more) + 0.06


def deposit(src: Sources, first: int, last: int) -> dict:
    """The deposit whose gene ids tell another release than its entry states, from the survey's records: its series,
    its organism, the release it states, the releases that hold every one of its gene ids, and how many of them each
    release from `first` to `last` does not hold. It is the case of the stated numbers `survey.case_best`,
    `survey.case_fewer` and `fig1.dates.stated`, and a record that is not theirs is refused."""
    try:
        case = [d for d in src.json(numbers.SURVEY, "validation", "disagreements") if d["kind"] == "ids"][0]
        row = [r for r in src.jsonl(RECORDS + f"series_datings_{case['organism']}.jsonl")
               if r["series"] == case["series"]][0]
    except IndexError:
        raise sources.Awaited("the survey’s case of a stated release") from None
    held = {int(r): int(n) for r, n in row["ids_counts"].items()}
    missing = {r: row["ids_n"] - held[r] for r in range(first, last + 1)}
    stated = case["stated"][0]
    for key, value in (("survey.case_best", case["band_lo"]), ("fig1.dates.stated", stated),
                       ("survey.case_fewer", missing[stated])):
        if src.raw(key) is not None and src.raw(key) != value:
            raise ValueError(f"{key}: the survey's case holds {value}, the stated number {src.raw(key)}")
    if case["band_lo"] != case["band_hi"] or missing[case["band_lo"]]:
        raise ValueError(f"{case['series']}: not one release that holds every gene id")
    return {"series": case["series"], "organism": case["organism"], "stated": stated, "best": case["band_lo"],
            "missing": missing}


def card(ax, c: dict, x: float, y: float, width: float, height: float) -> None:
    """The first answer as a card with its lower left corner at (x, y) (`draw.entry`): the gene of the release asked
    for, with its release, its year and its gene id; under a rule two columns, each under its own head: at the
    left what the answer rests on, drawn as the lanes draw it (the name the row was read by, and Ensembl's record
    with the tick of a new version), and at the right the gene's identifiers in other databases, each after the
    filled square of another database's identifier. The room the card has beyond its lines is shared by its two
    edges and the two sides of its rule."""
    rec = c["record"]
    years = {int(r): ym[0] for r, ym in c["years"].items()}
    shown = [level for level in rec["levels"] if level["ids"]]
    pad, head, pitch = 0.07, 0.385, 0.118
    lines = max(3, len(shown) + 1)
    air = max(height - 0.1 - head - lines * pitch, 0.0) / 4
    D.entry(ax, x, y, width, height)
    lx = x + pad
    top = y + height - 0.05 - air
    ax.text(lx, top, f"release {rec['release']}, {years[rec['release']]}", fontsize=style.SIZE["small"],
            color=style.SECONDARY, ha="left", va="top", zorder=5)
    ax.text(lx, top - 0.09, rec["name"], fontsize=style.SIZE["title"] + 3.0, fontweight="bold", color=style.INK,
            ha="left", va="top", zorder=5)
    ax.text(lx, top - 0.275, P.base_id(rec["gene"]), fontsize=style.SIZE["small"], color=style.INK, ha="left",
            va="top", zorder=5)
    rule = top - head - air
    ax.plot([lx, x + width - pad], [rule, rule], color=style.HAIRLINE, linewidth=style.LINE, zorder=5)
    rows = [rule - air - (k + 0.5) * pitch for k in range(lines)]
    for x, words in ((lx, "rests on"), (lx + 0.845, "other databases")):
        ax.text(x, rows[0], words, fontsize=style.SIZE["small"], color=style.SECONDARY, ha="left", va="center",
                zorder=5, fontstyle="italic")
    for yy, (rests, words) in zip(rows[1:], (("name", f"name {rec['asked']}"), ("record", "Ensembl’s record"))):
        if rests == "record":
            D.ribbon(ax, [lx, lx + 0.17], [yy, yy], "record", "path", z=5)
            D.knot(ax, "version", lx + 0.085, yy, size=6.2, z=7)
        else:
            ax.plot([lx + 0.03, lx + 0.17], [yy, yy], color=style.EXTERNAL, linewidth=0.9, zorder=5,
                    solid_capstyle="butt")
            D.knot(ax, "inferred", lx + 0.03, yy, size=4.6, z=7)
        ax.text(lx + 0.22, yy, words, fontsize=style.SIZE["small"], color=style.INK, ha="left", va="center",
                zorder=5)
    for yy, level in zip(rows[1:], shown):
        D.knot(ax, "answer_external", lx + 0.87, yy, size=4.6, z=7)
        ax.text(lx + 0.925, yy, f"{level['database']} {level['ids'][0]}", fontsize=style.SIZE["small"],
                color=style.INK, ha="left", va="center", zorder=5)


def graph(ax, c: dict, src: Sources) -> None:
    """The idea as one drawing, on a blank axis in inches: the shelf of Ensembl's releases with the releases of the
    two lists drawn out of it and the release asked for in ink, the numbers of these and of every fifth release
    clear of them on their spines (`_spines`), every second year named in full under the board; under it three
    lists dating themselves (`draw.dating_strip`, each on its own logarithmic scale), first a deposit that states a
    release (`deposit`; a deposit of another organism than the shelf's says which beside its accession): the
    release that holds every one of its gene ids under a ring, the release it states as a bar in ink, each named
    close under the strip in one phrase with what it holds of the list; then, set apart, the two samples. Under
    that the lanes of the gene ids followed, one group for each thing that happens to a row, in the stored cases'
    words, each lane with the band of a name (or of another database's identifier) over the releases at which
    Ensembl attached it to the gene. A row is read where its list's date (a dotted line down from
    its strip) meets the band or the lane, and followed along Ensembl's record to the release asked for; the lanes'
    marks are named once, in one line of key at the drawing's foot (`_key`); a link inferred through a shared
    name leaves the lane, within the id's last release, for the name's band and comes down on the lane of the gene
    that carries the name there. At the release asked for stands what each reading answers (`_answer`): a gene with
    its id; a tie, its mark at the end of the lane of each of its genes (on the other gene's lane a stretch of the
    lane before that lane's own answer, `TIED`), with the id of the lane's gene and the name of the gene it is tied
    with; no gene; and for the row the paper opens on the card of the answer (`card`)."""
    g = GEOMETRY
    page = c["page"]
    older, newer = page["lists"]
    first, last = c["shelf"]
    years = {int(r): ym[0] for r, ym in c["years"].items()}
    assemblies = {int(r): name for r, name in c["assemblies"].items()}
    threads = c["threads"]
    groups = c["groups"]
    if groups[0]["kind"] != "two_names":
        raise ValueError("the first group of the stored cases is not the row the paper opens on")
    h = _heights(c)
    board = h["board"]

    def name_at(gene: str, release: int) -> str:
        return [nm for nm, a_, b_ in threads[gene]["names"] if a_ <= release <= b_][0]

    # ---- the shelf
    lift = {r: g["lift"] for lst in (older, newer) for r in range(lst["low"], lst["high"] + 1)}
    named = set(lift) | {last}
    spines = named | {r for r in range(first, last + 1)
                      if r % g["every"] == 0 and min(abs(r - n) for n in named) > g["clear"]}
    own = len(ax.texts)
    at = P.Columns(D.shelf(ax, SHELF_X[0], SHELF_X[1], board, first, last, years, assemblies, height=g["volume"],
                           raised=lift, asked=last, labelled=()))
    for words in list(ax.texts)[own:]:  # the shelf names the years it has room for: here every second, in full
        words.remove()
    _spines(ax, at, years, board, spines, lift, last)
    x_end = at.end(last)
    for year in sorted(set(years.values())):
        if (years[last] - year) % 2 == 0:
            mine = [r for r in range(first, last + 1) if years[r] == year]
            ax.text((at(mine[0]) + at(mine[-1])) / 2, board - 0.072, str(year), fontsize=style.SIZE["small"],
                    ha="center", va="top", color=style.SECONDARY)
    for release, x in at.plates.items():
        for name, side, ha in ((assemblies[release - 1], -1, "right"), (assemblies[release], 1, "left")):
            ax.text(x + side * 0.05, board + g["volume"] + 0.07, name, fontsize=style.SIZE["small"], ha=ha,
                    va="center", color=style.SECONDARY)
    since = c["made_with"]["graph"]["releases"][0]
    ax.text(EDGE, board + g["volume"] / 2 + 0.035, f"Ensembl releases\n{since}–{last}", linespacing=1.25,
            fontsize=style.SIZE["tick"], ha="left", va="center", color=style.INK)
    if since < first:
        D.break_mark(ax, SHELF_X[0] - 0.075, board - 0.015, lw=0.6, rise=0.035)

    # ---- each list dates itself: a deposit that states a release, then the two samples
    xs = [at(r) for r in range(first, last + 1)]
    told = deposit(src, first, last)
    name = told["series"]
    if told["organism"] != page["organism"]:  # a deposit of another organism under this shelf says which
        name += ", " + ORGANISM[told["organism"]]
    dated = [(name, [told["missing"][r] for r in range(first, last + 1)], h["stated"])]
    dated += [(lst["sample"], [lst["not_found"][str(r)] for r in range(first, last + 1)], h["strips"][k])
              for k, lst in enumerate((older, newer))]
    bars = len(ax.patches)
    for name, values, base in dated:
        some = [v for v in values if v]
        D.dating_strip(ax, xs, values, base, g["strip"], max(some), 0.62 * at.centre[0], least=min(some),
                       ring=g["ring"])
        D.sheet(ax, SHELF_X[0] - 0.075, base + g["strip"] / 2, width=5.0, height=6.6, lines=3)
        ax.text(EDGE, base + g["strip"] / 2, name, fontsize=style.SIZE["small"], ha="left", va="center",
                color=style.INK)
    ax.text(EDGE, h["stated"] + g["strip"] + 0.065, "ids missing (log)", fontsize=style.SIZE["tick"], ha="left",
            va="center", color=style.INK)
    for bar in ax.patches[bars:]:  # the release the deposit states: its bar in ink
        if isinstance(bar, Rectangle) and bar.get_y() == h["stated"] and bar.get_width() < at.centre[0] \
                and abs(bar.get_x() + bar.get_width() / 2 - at(told["stated"])) < 1e-6:
            bar.set_facecolor(style.INK)
    for release, name, words, side in (
            (told["best"], _say(src, "dated {survey.case_best}:"), "all found", -1),
            (told["stated"], _say(src, "stated {fig1.dates.stated}:"), _say(src, "{survey.case_fewer} missing"), 1)):
        ax.plot([at(release)] * 2, [h["stated"] - 0.004, h["said"] - 0.032], color=style.INK, linewidth=0.5,
                zorder=3, solid_capstyle="butt")
        x = at(release) + side * 0.025  # one phrase at the line's side: the release in bold, then what it holds
        for text, bold in ((words, False), (name, True)) if side < 0 else ((name, True), (words, False)):
            part = ax.text(x, h["said"], text, fontsize=style.SIZE["small"], ha="right" if side < 0 else "left",
                           va="center", color=style.INK, fontweight="bold" if bold else "normal")
            x += side * (D.text_width(part) + 0.02)

    # ---- the lanes: a gene id each, the band of a name over it, the rows read and followed on them
    read_ys: dict[int, list[float]] = {0: [], 1: []}
    shelf = (first, last)
    for k, (grp, y) in enumerate(zip(groups, h["lanes"])):
        kind, reads = grp["kind"], grp["reads"]
        lead = k == 0
        weight = "lead" if lead else "path"
        band_y = y + g["band"]
        low = y - (h["under"] if kind == "two_genes" else 0.0)
        ax.text(EDGE, (band_y + low) / 2, grp["words"], fontsize=style.SIZE["tick"], ha="left", va="center",
                color=style.INK)
        for read in reads:
            read_ys[read["list"]].append(y - (h["under"] * grp["lanes"].index(read["gene"])
                                              if kind == "two_genes" else 0.0))
        start = at(min(r["read_at"] for r in reads))
        if kind == "two_names":  # one gene id, the band of each of its names; each list reads it by its name
            gene = grp["lanes"][0]
            P.lane_of(ax, at, threads[gene], y, first, last)
            for nm, a_, b_ in threads[gene]["names"]:
                if nm:
                    _band(ax, at, shelf, a_, b_, band_y, nm, lead,
                          tuple(r["read_at"] for r in reads if r["name"] == nm))
            D.ribbon(ax, [start, x_end], [y, y], "record", weight, z=4)
            _versions(ax, at, reads[0]["steps"], y, lead)
            for r in reads:
                _entry(ax, at, r["read_at"], y, band_y, lead=lead)
            D.knot(ax, "answer", x_end, y, size=7.0, z=7)
        elif kind == "two_genes":  # one name on two gene ids: each list reads it on the gene that carried it then
            ys = {gene: y - i * h["under"] for i, gene in enumerate(grp["lanes"])}
            asked = reads[0]["name"]
            for gene, ly in ys.items():
                P.lane_of(ax, at, threads[gene], ly, first, last)
                for nm, a_, b_ in threads[gene]["names"]:
                    if nm == asked:
                        _band(ax, at, shelf, a_, b_, ly + g["band"], nm,
                              reads=tuple(r["read_at"] for r in reads if r["gene"] == gene))
            for r in reads:
                ly = ys[r["gene"]]
                D.ribbon(ax, [at(r["read_at"]), x_end], [ly, ly], "record", weight, z=4)
                _versions(ax, at, r["steps"], ly)
                _entry(ax, at, r["read_at"], ly, ly + g["band"])
                others = [P.base_id(s["to"]) for s in r["steps"] if s["kind"] not in ("entry", "history")
                          and P.base_id(s["to"]) in ys and P.base_id(s["to"]) != r["gene"]]
                if r["status"] == "tie":  # a tie: the lane's own gene and the gene that holds its transcripts, the
                    for other in others:  # mark of a tie at the end of each, before the other lane's own answer
                        D.bend(ax, x_end - 0.32, ly, x_end - TIED - 0.025, ys[other], "record", weight, z=4.3)
                        _tie(ax, x_end - TIED, ys[other], z=7.5)
                    _answer(ax, x_end, ly, name_at(r["gene"], last), r["gene"],
                            "tie with " + ", ".join(name_at(t, last) for t in others), tied=True)
                else:
                    _answer(ax, x_end, ly, name_at(r["gene"], last), r["gene"])
        elif kind == "by_name":  # the id ends; the name it shared is carried by a new id: an inferred link
            old = grp["lanes"][0]
            out = [s for s in reads[0]["steps"] if W.step_reason(s["reason"]) == "shared_identifier_out"][0]
            into = [s for s in reads[0]["steps"] if W.step_reason(s["reason"]) == "shared_identifier_in"][0]
            new = P.base_id(into["to"])
            if out["release"] != threads[old]["versions"][-1][2]:
                raise ValueError(f"{old}: the inferred link does not leave at the id's last release")
            for gene in (old, new):
                P.lane_of(ax, at, threads[gene], y, first, last)
                for nm, a_, b_ in threads[gene]["names"]:
                    if nm == out["to"]:
                        _band(ax, at, shelf, a_, b_, band_y, nm, label=gene == old)
            stop, x_in = at.end(out["release"]), min(at(into["release"]), x_end - 0.03)
            x_out = stop - 0.05  # the link leaves within the id's last release, clear of the bar of its end
            D.ribbon(ax, [start, stop], [y, y], "record", weight, z=4)
            D.knot(ax, "retirement", stop, y, size=7.0, z=7)
            D.ribbon(ax, [x_out, x_out, x_in, x_in], [y + 0.03, band_y, band_y, y + 0.03], "inferred", weight, z=5)
            for x in (x_out, x_in):
                D.knot(ax, "inferred", x, band_y, size=4.6, z=8)
            for r in reads:
                D.knot(ax, "read", at(r["read_at"]), y, size=6.0, z=9)
            _answer(ax, x_end, y, name_at(new, last), new, "inferred link")
        elif kind == "ends":  # the id ends and the record names no successor: no gene
            gene = grp["lanes"][0]
            P.lane_of(ax, at, threads[gene], y, first, last)
            for nm, a_, b_ in threads[gene]["names"]:
                if nm:
                    _band(ax, at, shelf, a_, b_, band_y, nm)
            stop = at.end(threads[gene]["versions"][-1][2])
            D.ribbon(ax, [start, stop], [y, y], "record", weight, z=4)
            D.knot(ax, "retirement", stop, y, size=7.0, z=7)
            for r in reads:
                D.knot(ax, "read", at(r["read_at"]), y, size=6.0, z=9)
            ax.plot([stop + 0.05, x_end - 0.06], [y, y], color=style.MUTED, linewidth=0.5, dashes=(0.8, 2.4),
                    zorder=3)
            _answer(ax, x_end, y, None)
        else:
            raise ValueError(f"{kind}: a group of the stored cases that the drawing has no lane for")

    # ---- an identifier of another database: its band over the releases at which Ensembl attached it to the gene
    for cross, y in zip(c["crossings"], h["lanes"][len(groups):]):
        gene, band_y = cross["gene"], y + g["band"]
        ax.text(EDGE, (band_y + y) / 2, cross["words"], fontsize=style.SIZE["tick"], ha="left", va="center",
                color=style.INK)
        P.lane_of(ax, at, threads[gene], y, first, last)
        database = "UniProt" if "niprot" in cross["database"] else cross["database"]
        _band(ax, at, shelf, cross["first_release"], cross["last_release"], band_y,
              f"{database} {cross['identifier']}", reads=(cross["read_at"],))
        D.ribbon(ax, [at(cross["read_at"]), x_end], [y, y], "record", "path", z=4)
        _versions(ax, at, cross["steps"], y)
        _entry(ax, at, cross["read_at"], y, band_y, "answer_external")
        _answer(ax, x_end, y, cross["out"]["symbol"][0] if cross["out"].get("symbol") else gene, gene)

    # ---- where each list reads its lanes: a dotted line from its own strip down to the lowest lane it reads, and
    # a tick under its volumes
    for lst, k in ((older, 0), (newer, 1)):
        x = at(lst["read_at"])
        for a_, b_ in ((min(read_ys[k]), h["strips"][k] + g["strip"]), (board - 0.045, board - 0.03)):
            ax.plot([x, x], [a_, b_], color=style.SECONDARY, linewidth=style.LINE, dashes=(1.0, 1.6), zorder=1.6)

    # ---- the key of the lanes' marks, and the card of the first answer, where its lane arrives
    _key(ax, EDGE, g["foot"] + 0.005)
    lead_y = h["lanes"][0]
    bottom = lead_y - 0.085
    card(ax, c, COLUMN, bottom, RIGHT - 0.01 - COLUMN, board + g["volume"] + g["lift"] - bottom)
    _arrow(ax, x_end + 0.045, lead_y, COLUMN - 0.01, lead_y)


def idea(fig, src: Sources, top: float) -> float:
    """Panel b: its title, with the number of releases the graph holds, and the drawing (`graph`). Returns the
    panel's foot."""
    c = C.load("fig1")
    if c is None:
        raise sources.Awaited("the cases of the illustration (idtrack-repro paper cases)")
    held = c["made_with"]["graph"]["releases"]
    if src.raw("cost.releases") not in (None, held[1] - held[0] + 1):
        raise ValueError("the releases a call reads against are not the releases of the stored cases' graph")
    y = D.heading(fig, "b", _say(src, "IDTrack: one graph of {cost.releases} releases dates each list and follows "
                                      "each id to today’s gene"), LEFT, top)
    needs = _heights(c)["height"]
    ax = blank(fig, 0.0, y - 0.03 - needs, style.WIDTH, needs, xlim=(0, style.WIDTH), ylim=(0, needs))
    graph(ax, c, src)
    return y - 0.03 - needs


# ---- c: what one call returns ----------------------------------------------------------------------------------------

CALL = 'api.convert_many(ids, from_release="infer")'
"""The call of the package's own interface that dates a whole list from its own identifiers and reads it there."""
EXAMPLE = {"words": 0.68, "bar": 0.52, "line": 0.094}
"""The opening example at the right of panel c (inches), from the left edge of the sheet's right column: the room
of a line's words, the length of a bar's track and the lines' pitch."""
SAMPLES = (
    ("IDTrack, from names", "idtrack", True, "{uc_lists.instance_names_alone_own_rows}"),
    ("by name", "usual", False, "{uc_lists.instance_names_alone_name_rows}"),
    ("by gene id", "other", False, "{aftk:after.survey.instance_open.by_id_meet}"),
)
"""The rows of the older sample that pair with their own gene's row in the newer, of `SAMPLES_OF`, by three routes:
IDTrack given the names alone, a join by name, and a join by the gene ids that both lists carry. Each with its
words, the kind of its mark (`style.MARKS`), whether the mark is filled, and its count as the figures' words write
it: a stated number, or a row of the table of analyses made after the opening, which carries the dagger."""
SAMPLES_OF = "{uc_lists.instance_names_alone_rows}"
"""The rows of the older sample that `SAMPLES` counts in."""
SHARED = "after.uc_lists.shared_references"
"""The rows of the table of analyses made after the opening that hold the census's shared references read with their
gene ids hidden: `<SHARED>.all.<route>.right_weighted`, the share of rows read to their own gene, each reference
weighted by the series that carry it; `<SHARED>.series_covered`, the share of the census's dated series that carry
one of these references."""
GAINS = (
    ("gene ids from names alone", True, "{aft:" + SHARED + ".all.idtrack_selfdated.right_weighted}", None,
     "exact matching", "{aft:" + SHARED + ".all.exact_target.right_weighted}",
     "on the references of {aft:" + SHARED + ".series_covered}† of dated series"),
    ("names printed with primers", False, "{uc_lncrna.primers_idtrack_right}", "{uc_lncrna.primers_names}",
     "HGNC’s table", "{uc_lncrna.primers_committee_right}", None),
    ("gene ids a portal removed", True, "{portal.idtrack_restored}", "{portal.judged}",
     "its rule", "{portal.rule_restored}", None),
)
"""Three situations of the paper, each with its words, whether IDTrack reads it at the list's date or release (a
filled circle) or was given none (an open one), what IDTrack reads and of how many, the usual route's words and
what it reads, and the words of what the numbers are of where they are not the count of all. A number is a stated
key or a part of one (`values.parts`), or a row of the table of analyses made after the opening (a share, with no
count of all; it carries the dagger), written as the figures' words write it. In order: the rows of the census's
shared references, read with their gene ids hidden, that are given their own gene id from the names alone (IDTrack
dating each list by itself; exact matching to today's table), with the share of dated series that carry one of
these references; names that papers print with primers, matched to the gene the primers amplify; gene ids that a
portal's change of release removed, restored to the right gene."""
ROWS = {"words": 1.1, "bar": 0.66, "value": 0.36, "line": 0.094}
"""The situations' rows (inches): the room of their words, the length of a bar's track, the room of a count and the
pitch of a situation's two lines."""


def _count(src: Sources, template: str) -> float:
    """The number that a count's words print, for the length of its bar."""
    return float(_say(src, template).replace(",", ""))


def _bar(ax, src: Sources, x: float, y: float, length: float, count: str, of: str | None, fill: str, value_x: float,
         bold: bool) -> bool:
    """One route's line at height y: a track `length` long from x, on it the bar of `count` in `of` (both as the
    figures' words write them; with no `of`, `count` is a row of the table of analyses made after the opening that
    holds a share) in `fill`, the number right-aligned at `value_x`, and a dagger after it where it is a row of that
    table. Returns whether it carries the dagger."""
    ax.add_patch(Rectangle((x, y - 0.026), length, 0.052, facecolor=style.LANE, edgecolor="none", zorder=1))
    after = count.startswith("{aft")
    if of is None:
        row = src.after(D._PART.fullmatch(count).group(2))
        if row.unit != "share":
            raise ValueError(f"{count}: a row that is no share is given no count of all")
        share = float(row.value)
    else:
        share = _count(src, count) / _count(src, of)
    if share > 0:
        ax.add_patch(Rectangle((x, y - 0.026), length * share, 0.052, facecolor=fill, edgecolor="none", zorder=2))
    ax.text(value_x, y, _say(src, count), fontsize=style.SIZE["tick"], ha="right", va="center", color=style.INK,
            fontweight="bold" if bold else "normal")
    if after:
        ax.text(value_x + 0.005, y + 0.012, "†", fontsize=style.SIZE["small"], ha="left", va="center",
                color=style.INK)
    return after


def gains(ax, src: Sources, top: float, foot: float) -> None:
    """Three situations as rows, on a blank axis in inches between `top` and `foot` (`GAINS`, `ROWS`), their words
    at the sheet's shared left edge: for each, on one line its words, IDTrack's circle and its bar (in the hue of
    Ensembl's record) with its count in bold and the count of all; on the line under it the usual route's words,
    its open diamond and its bar in the route's grey with its count. Each bar lies on a track the length of all (of
    every row, where the numbers are shares); right of the numbers stands what they are of. The panel's marks are
    named once, on one line from the shared left edge over the first row, in the words of the sheets' keys
    (`draw.CALLED`, `draw.TRIANGLE`): IDTrack's circle, its open circle with IDTrack's name again where it was given
    no release, the usual route's diamond and the open triangle of a join by gene id (a route of the example at the
    right); the last line stands at height `foot`."""
    g = ROWS
    mark_x = EDGE + g["words"] + 0.05
    bar0 = mark_x + 0.07
    value_x = bar0 + g["bar"] + g["value"]
    x = EDGE + 0.025
    for kind, filled, words in (("idtrack", True, "IDTrack"), ("idtrack", False, D.CALLED[False]),
                                ("usual", False, "the usual route"), ("other", False, D.TRIANGLE[False])):
        D.mark(ax, x, top, kind, filled, 3.4 if kind != "other" else 3.1)
        said = ax.text(x + 0.06, top, words, fontsize=style.SIZE["small"], color=style.INK, ha="left", va="center",
                       fontweight="bold" if filled else "normal")
        x += 0.06 + D.text_width(said) + 0.13
    y = top - 0.15
    lines = sum(3 if where else 2 for *_, where in GAINS)
    gap = (y - foot - (lines - len(GAINS)) * g["line"]) / (len(GAINS) - 1)  # the room between two situations
    for words, dated, idtrack, of, usual, usual_count, where in GAINS:
        marked = False
        for k, (text, kind, filled, count, fill) in enumerate((
                (words, "idtrack", dated, idtrack, style.HISTORY),
                (usual, "usual", False, usual_count, style.ROUTE_GREY["usual"]))):
            yy = y - k * g["line"]
            ax.text(EDGE, yy, text, fontsize=style.SIZE["tick" if k == 0 else "small"], ha="left", va="center",
                    color=style.INK if k == 0 else style.SECONDARY)
            D.mark(ax, mark_x, yy, kind, filled, 3.4)
            marked = _bar(ax, src, bar0, yy, g["bar"], count, of, fill, value_x, bold=k == 0) or marked
        ax.text(value_x + (0.075 if marked else 0.04), y, "of " + _say(src, of) if of else "of rows",
                fontsize=style.SIZE["small"], ha="left", va="center", color=style.SECONDARY)
        if where:  # on which lists: a third line, under the two bars
            ax.text(bar0, y - 2 * g["line"], _say(src, where), fontsize=style.SIZE["small"], ha="left",
                    va="center", color=style.SECONDARY)
        y -= ((2 if where else 1) * g["line"]) + gap


def restored(ax, src: Sources, c: dict, top: float) -> float:
    """The opening example closed, on a blank axis in inches, in the sheet's right column under the row of panel a
    and the card of panel b: the call as the package writes it, in one line on a grey ground whose top is `top`; an
    arrow, with the words that the two lists are then joined by the gene ids the call returns; the gene's one row
    with its molecules in both samples (`_matrix`), under the name and the gene id of the release asked for; and
    under it the rows of the older sample that pair with their own gene's row in the newer by three routes
    (`SAMPLES`). Returns the height of the last line."""
    g = EXAMPLE
    x0 = COLUMN
    width = RIGHT - 0.01 - x0
    ax.add_patch(Rectangle((x0, top - 0.165), width, 0.165, facecolor=style.LANE, edgecolor="none", zorder=1))
    call = ax.text(x0 + width / 2, top - 0.0825, CALL, fontsize=style.SIZE["note"], fontweight="bold",
                   color=style.INK, ha="center", va="center", zorder=3)
    if D.text_width(call) > width - 0.02:
        raise ValueError("the call does not fit its ground")
    rec = c["record"]
    rows = [(rec["name"], P.base_id(rec["gene"]), _say(src, "{uc_lists.instance_old_name_molecules}"),
             _say(src, "{uc_lists.instance_new_name_molecules}"))]
    height = MATRIX["head"] + MATRIX["row"] + 0.07 + 0.03
    page = top - 0.165 - 0.13 - height
    _matrix(ax, x0, page, rows, None, "", width=width)
    _arrow(ax, x0 + width / 2, top - 0.185, x0 + width / 2, page + height + 0.025)
    ax.text(x0 + width / 2 + 0.05, top - 0.165 - 0.07, "joined by id", fontsize=style.SIZE["small"], ha="left",
            va="center", color=style.SECONDARY)
    said = page - 0.1
    lines = [said - 0.1 - k * g["line"] for k in range(len(SAMPLES))]
    ax.text(x0, said, _say(src, "rows paired with their own gene, of " + SAMPLES_OF),
            fontsize=style.SIZE["small"], ha="left", va="center", color=style.SECONDARY)
    mark_x = x0 + g["words"] + 0.05
    value_x = RIGHT - 0.06
    for y, (words, kind, filled, count) in zip(lines, SAMPLES):
        ax.text(x0, y, words, fontsize=style.SIZE["small"], ha="left", va="center", color=style.INK)
        D.mark(ax, mark_x, y, kind, filled, 3.4 if kind != "other" else 3.1)
        _bar(ax, src, mark_x + 0.07, y, g["bar"], count, SAMPLES_OF,
             style.HISTORY if kind == "idtrack" else style.ROUTE_GREY[kind], value_x, bold=kind == "idtrack")
    return lines[-1]


def payoff(fig, src: Sources, top: float) -> float:
    """Panel c: its title with the call beside it; the key of its marks and three situations at the left (`gains`);
    the opening example closed at the right (`restored`). Returns the panel's foot."""
    c = C.load("fig1")
    if c is None:
        raise sources.Awaited("the cases of the illustration (idtrack-repro paper cases)")
    y = D.heading(fig, "c", "one call restores most of what the usual routes lose", LEFT, top)
    tall = 1.3
    ax = blank(fig, 0.0, top + 0.02 - tall, style.WIDTH, tall, xlim=(0, style.WIDTH), ylim=(0, tall))
    foot = restored(ax, src, c, tall - 0.005)
    gains(ax, src, tall - 0.02 - (top - y) - 0.07, foot)
    return top + 0.02 - tall + foot - 0.04


# ---- the sheet ----------------------------------------------------------------------------------------------------


def _or_awaited(fig, letter: str, box: tuple[float, float], what: str, panel, *args):
    """Draw a panel (`panel(fig, *args)`) and return what it returns; where something it reads is awaited
    (`sources.Awaited`), take back what it drew and draw its letter and its frame from `box` (top, bottom), saying
    what it awaits (`panels.framed`), and return the frame's foot."""
    top, bottom = box
    before = (list(fig.axes), list(fig.texts), list(fig.artists), list(fig.patches))
    try:
        return panel(fig, *args)
    except sources.Awaited:
        for ax in [a for a in fig.axes if a not in before[0]]:
            ax.remove()
        for kept, now in zip(before[1:], (fig.texts, fig.artists, fig.patches)):
            for artist in [a for a in now if a not in kept]:
                artist.remove()
        style.letter(fig, letter, LEFT, top + 0.012)
        framed(fig, EDGE, bottom + 0.1, RIGHT - EDGE, top - bottom - 0.2, what)
        return bottom


def draw(repository: Path, data: Path | None = None):
    """The figure, its three panels placed by hand from the top down (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    fig.canvas.draw()  # a renderer, for the widths of words
    top = HEIGHT - style.MARGIN - 0.01
    a_foot = _or_awaited(fig, "a", (top, top - 2.31), "the two samples of the opening example", problem, src, top)
    b_top = a_foot - 0.09
    b_foot = _or_awaited(fig, "b", (b_top, b_top - 2.82), "the graph of the opening example", idea, src, b_top)
    c_top = b_foot - 0.11
    foot = _or_awaited(fig, "c", (c_top, style.MARGIN), "what one call returns", payoff, src, c_top)
    if foot < 0:
        raise ValueError(f"the last panel ends {-foot:.3f} in under the sheet: set HEIGHT")
    return fig
