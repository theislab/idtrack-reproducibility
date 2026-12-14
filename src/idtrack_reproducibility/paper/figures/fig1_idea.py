"""Figure 1 of the paper, in three parts that read from the top down: a problem, an idea and what the idea returns.

- a, the problem (`problem`): two samples of one public series as their gene lists were deposited, each stamped with
  the releases it is dated to, joined by name; what the join makes of one gene (its molecules under one name in the
  older sample and under another in the newer, each absent from the other); and the fifty largest fold differences
  between the two samples in rank order, each name with its molecules in the older sample over it and in the newer
  under it, the two names of one gene joined by an arc (`pages`, `joined`, `ranking`);
- b, the idea (`idea`): the shelf of Ensembl's releases with the releases of the two lists drawn out of it; under it
  three lists dating themselves, a deposit that states another release than its gene ids tell and the two samples
  (`deposit`); under that the lanes of the rows followed from each list's release to the release asked for, one
  group for each thing that happens to a row on the way, and an identifier of another database among them; at the
  right what each reading answers (a gene, a tie, no gene), the first answer as a card with what it rests on
  (`graph`, `card`);
- c, what one call returns (`payoff`): at the left three situations of the paper with what the usual route reads
  of each and what IDTrack reads (`gains`); at the right, under the row of panel a and the card of panel b, the call
  as one line, the row of panel a as it reads once both names are read to their gene, and the rows of the older
  sample that pair with their own gene's row by IDTrack from the names alone, by name and by gene id (`restored`).

Each panel is a function that takes the figure, the sources and its place in inches; `draw` places them from the top
down. Every identifier, name, release and year drawn is read from the stored cases (`paper.cases`) or from the
survey's records (the two samples; the deposit); every number printed is a stated key read through the registry or
a row of the table of analyses made after the opening, which carries a dagger.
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

HEIGHT = 6.04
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
RECORDS = "results/experiments/survey/records/"
INSTANCE = RECORDS + f"census/instance_{C.FIG1['series']}.json"
"""The survey's record of the two samples: the molecules under each name of the ranking (panel a)."""


def _say(src: Sources, template: str) -> str:
    """`template` with its stated numbers (`Sources.words`); a number that is not registered is awaited
    (`sources.Awaited`), so that its panel says so instead of printing a blank."""
    keys = D._KEY.findall(template) + [key for part, key in D._PART.findall(template) if part in D.VALUE_PARTS]
    for key in keys:
        if key not in src.values.values:
            raise sources.Awaited(f"the stated number {key}")
    return src.words(template)


def _tie(ax, x: float, y: float, size: float = 6.4, z: float = 7) -> None:
    """The mark of a tie, an answer that names several genes, centred on (x, y) of an axis in inches (`draw.tied`),
    `size` points tall."""
    h = size / 72
    D.tied(ax, x - h / 2, y - h / 2, h, h, z=z)


def _arrow(ax, x0: float, y0: float, x1: float, y1: float, color: str = style.INK) -> None:
    ax.annotate("", (x1, y1), (x0, y0), zorder=6, annotation_clip=False,
                arrowprops={"arrowstyle": "-|>", "color": color, "lw": 0.7, "mutation_scale": 5.5, "shrinkA": 0,
                            "shrinkB": 0})


# ---- a: the problem --------------------------------------------------------------------------------------------

PAGE = {"width": 1.22, "gap": 0.36, "row": 0.086, "head": 0.112, "foot": 0.105, "split": 0.715, "base": 0.115}
"""The pages' measures (inches): a page's width, the room of the join between two pages, a row, the head, the blank
foot that a page's stamp is set on, where a row's name begins, and the height of the pages' lower edge."""
SHOWN = slice(2, -1)
"""The rows of the stored window that the pages show: a contiguous excerpt of it, from the row the paper opens on,
that holds every way a row joins by name (meets, finds none, meets another gene's row)."""
MATRIX = {"left": 3.36, "width": 1.74, "row": 0.13, "head": 0.105, "older": 1.0, "newer": 1.6}
"""The joined rows' measures (inches): the page's left edge and width, a row, the head, and the right edges of the
two samples' columns from the page's left edge."""
COMB = {"gutter": 0.44, "bar": 0.19, "names": 0.6, "unit": 0.046, "arcs": 0.21}
"""The ranking's measures (inches): the room of the rows' labels at its left, the height of the tallest bar, the
band of the names, a rank's square and the room of the arcs under the squares."""


def pages(ax, c: dict, src: Sources) -> tuple[float, float]:
    """Two pages of one series as deposited, on a blank axis in inches: the rows of the stored window (`SHOWN`),
    each list's accession and its count of rows on its head, the join by name between them (`draw.join`), and each
    page stamped with the releases it is dated to. Returns the right edge of the second page and the height of the
    middle of the pages."""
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
                       split=g["split"], grounds=grounds, framed=[row_of[page["gene"]]], bold=differ)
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
    _matrix(ax, MATRIX["left"], middle - height / 2, rows, "external", "the two names of one gene, in bold",
            unit="molecules")


def ranking(ax, record: dict, left: float, right: float) -> None:
    """The largest fold differences between the two samples joined by name, in rank order from the left, on a blank
    axis in inches whose foot is the foot of the arcs: each name written up its column in a band, its molecules in
    the older sample as a bar over the band and in the newer sample as a bar under it, on one linear scale; under
    the bars one square per rank; under the squares an arc between the two names of one gene where the ranking holds
    both. A name that is one gene under two names is in the hue of names, any other in grey."""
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
        depth = 0.03 + (g["arcs"] - 0.05) * (reach / widest) ** 0.6
        ax.add_patch(Arc(((at[a] + at[b]) / 2, foot), reach, 2 * depth, theta1=180, theta2=360,
                         edgecolor=style.INK, linewidth=0.5, zorder=2))
    for y, words in ((high + g["bar"] / 2, "older"), (low - g["bar"] / 2, "newer"), (foot - 0.075, "same\ngene")):
        ax.text(left, y, words, fontsize=style.SIZE["small"], color=style.SECONDARY, ha="left", va="center",
                linespacing=1.15)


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
    _arrow(ax, edge + 0.07, middle, MATRIX["left"] - 0.05, middle)
    g = COMB
    lower = g["arcs"] + g["unit"] + 0.035 + 2 * g["bar"] + g["names"] + 0.02
    foot = y - 0.02 - upper - 0.06 - lower
    comb = blank(fig, 0.0, foot, style.WIDTH, lower, xlim=(0, style.WIDTH), ylim=(0, lower))
    ranking(comb, record, EDGE, RIGHT - 0.01)
    return foot


# ---- b: the idea ------------------------------------------------------------------------------------------------

GEOMETRY = {"foot": 0.03, "crossing": 0.25, "single": 0.14, "pair": 0.24, "tie_pitch": 0.14, "pitch": 0.1,
            "lead": 0.21, "gap": 0.045, "strip": 0.1, "strip_gap": 0.035, "said": 0.1, "years": 0.15, "volume": 0.21,
            "lift": 0.04, "names": 0.1, "spine": 0.076, "every": 5}
"""The drawing's measures (inches), from its foot up: the room under the lowest lane; the room of an identifier of
another database, of a group of one lane and of two; the pitch of the two lanes of a tie (a name's entry stands
between them) and of any other two; the room of the lane the picture leads with; the room between two groups; the
height of a list's dating strip, the room between two and the room of the line that says what the deposit's strip
shows; the room of the years under the shelf; a volume's height
and the lift of a volume drawn out; the room of the assemblies' names over the shelf; the width of a volume whose
spine carries its number; and which releases' spines do beside those the drawing names (every fifth)."""
SHELF_X = (1.09, 3.72)
"""The shelf's left and right ends on the sheet (inches)."""
CARD = {"left": 3.88, "pad": 0.05}
"""The answer card's left edge, and its padding (inches)."""


def _heights(c: dict) -> dict:
    """The drawing's heights from its foot up (`GEOMETRY`): each group's top, the top of the lanes, the bases of the
    two samples' dating strips, the line that says what the deposit's strip shows, the base of that strip, the
    shelf's board and the drawing's whole height."""
    g = GEOMETRY
    slots = [g["lead"]] + [g["pair"] if len(grp["lanes"]) > 1 else g["single"] for grp in c["groups"][1:]] + \
        [g["crossing"]] * len(c["crossings"])
    lanes_top = g["foot"] + sum(slots) + g["gap"] * (len(slots) - 1)
    strips = [lanes_top + 0.06 + g["strip"] + g["strip_gap"], lanes_top + 0.06]
    said = strips[0] + g["strip"] + g["said"] / 2 + 0.01
    stated = strips[0] + g["strip"] + g["said"] + 0.02
    board = stated + g["strip"] + g["years"]
    return {"slots": slots, "lanes_top": lanes_top, "strips": strips, "said": said, "stated": stated, "board": board,
            "height": board + g["volume"] + g["lift"] + g["names"]}


def _name_at(ax, x: float, y: float, name: str, bold: bool = False) -> None:
    """A name beside the square of its entry onto a lane (left of it, over the lane)."""
    ax.text(x - 0.04, y, name, fontsize=style.SIZE["tick" if bold else "small"], ha="right", va="center",
            color=style.INK, zorder=8, fontweight="bold" if bold else "normal")


def _id_at(ax, x: float, y: float, name: str) -> None:
    """The name of a row read by its gene id, on the lane left of the ring."""
    ax.text(x - 0.06, y, name, fontsize=style.SIZE["small"], ha="right", va="center", color=style.INK, zorder=8,
            bbox={"facecolor": style.PAPER, "edgecolor": "none", "pad": 0.5})


def _carried(ax, at: P.Columns, reads: list, lanes: dict, threads: dict) -> str:
    """Rows read by a gene id that Ensembl retired and whose name goes on under a new id: the ring where each list
    reads the lane, the ribbon of Ensembl's record to the id's last release with the bar of a retirement, and from
    there the dashed green ribbon of an inferred link, down to the lane of the gene that carries the same name at the
    release asked for and along it, between the two open squares of a name. Returns that gene's id."""
    first = reads[0]
    gene = first["gene"]
    out = [s for s in first["steps"] if W.step_reason(s["reason"]) == "shared_identifier_out"][0]
    into = [s for s in first["steps"] if W.step_reason(s["reason"]) == "shared_identifier_in"][0]
    to = P.base_id(into["to"])
    if out["release"] != threads[gene]["versions"][-1][2]:
        raise ValueError(f"{gene}: the inferred link does not leave at the id's last release")
    y0, y1 = lanes[gene], lanes[to]
    stop = at.end(out["release"])
    D.ribbon(ax, [at(first["read_at"]), stop], [y0, y0], "record", "path", z=4)
    D.knot(ax, "retirement", stop, y0, size=7.0, z=7)
    a, b, end = stop + 0.05, stop + 0.05 + 5 * at.half, at(into["release"]) - 0.2 * at.half
    xm = (a + b) / 2
    path = D.Path([(a, y0), (xm, y0), (xm, y1), (b, y1), (end, y1)],
                  [D.Path.MOVETO, D.Path.CURVE4, D.Path.CURVE4, D.Path.CURVE4, D.Path.LINETO])
    D._ribbon(ax, path, "inferred", style.RIBBON["path"], 4.2, True)
    for px, py in ((a, y0), (end, y1)):
        D.knot(ax, "inferred", px, py, size=4.8, z=8)
    for read in reads:
        D.knot(ax, "read", at(read["read_at"]), y0, size=6.0, z=9)
    return to


def deposit(src: Sources, first: int, last: int) -> dict:
    """The deposit whose gene ids tell another release than its entry states, from the survey's records: its series,
    the release it states, the releases that hold every one of its gene ids, and how many of them each release from
    `first` to `last` does not hold. It is the case of the stated numbers `survey.case_best`, `survey.case_fewer` and
    `fig1.dates.stated`, and a record that is not theirs is refused."""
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
    return {"series": case["series"], "stated": stated, "best": case["band_lo"], "missing": missing}


def card(ax, c: dict, x: float, y: float, width: float, height: float) -> None:
    """The first answer as a card with its lower left corner at (x, y) (`draw.entry`): the gene of the release asked
    for, with its release, its year and its gene id; what the answer rests on, drawn as the lanes draw it (the name
    the row was read by, and Ensembl's record with the tick of a new version); and the gene's identifiers in other
    databases, each after the filled square of another database's identifier. The three parts share the card's
    height."""
    rec = c["record"]
    years = {int(r): ym[0] for r, ym in c["years"].items()}
    shown = [level for level in rec["levels"] if level["ids"]]
    pitch = 0.098
    needs = 0.36 + (0.14 + 2 * pitch) + (0.06 + len(shown) * pitch)
    air = max(height - needs, 0.0) / 3.4
    D.entry(ax, x, y, width, height)
    lx = x + CARD["pad"]
    top = y + height - 0.045 - air / 2
    ax.text(lx, top, f"release {rec['release']}, {years[rec['release']]}", fontsize=style.SIZE["small"],
            color=style.SECONDARY, ha="left", va="top", zorder=5)
    ax.text(lx, top - 0.085, rec["name"], fontsize=style.SIZE["title"] + 1.0, fontweight="bold", color=style.INK,
            ha="left", va="top", zorder=5)
    ax.text(lx, top - 0.215, P.base_id(rec["gene"]), fontsize=style.SIZE["small"], color=style.INK, ha="left",
            va="top", zorder=5)
    rule = top - 0.315 - air
    ax.plot([lx, x + width - CARD["pad"]], [rule, rule], color=style.HAIRLINE, linewidth=style.LINE, zorder=5)
    ax.text(lx, rule - 0.03, "rests on", fontsize=style.SIZE["small"], color=style.SECONDARY, ha="left", va="top",
            zorder=5, fontstyle="italic")
    for k, (rests, words) in enumerate((("name", f"name {rec['asked']}"), ("record", "Ensembl’s record"))):
        yy = rule - 0.16 - k * pitch
        if rests == "record":
            D.ribbon(ax, [lx, lx + 0.17], [yy, yy], "record", "path", z=5)
            D.knot(ax, "version", lx + 0.085, yy, size=6.2, z=7)
        else:
            ax.plot([lx + 0.03, lx + 0.17], [yy, yy], color=style.EXTERNAL, linewidth=0.9, zorder=5,
                    solid_capstyle="butt")
            D.knot(ax, "inferred", lx + 0.03, yy, size=4.6, z=7)
        ax.text(lx + 0.22, yy, words, fontsize=style.SIZE["small"], color=style.INK, ha="left", va="center",
                zorder=5)
    rule -= 0.14 + 2 * pitch - 0.03 + air
    ax.plot([lx, x + width - CARD["pad"]], [rule, rule], color=style.HAIRLINE, linewidth=style.LINE, zorder=5)
    for k, level in enumerate(shown):
        yy = rule - 0.075 - k * pitch
        D.knot(ax, "answer_external", lx + 0.03, yy, size=4.6, z=7)
        ax.text(lx + 0.085, yy, f"{level['database']} {level['ids'][0]}", fontsize=style.SIZE["small"],
                color=style.INK, ha="left", va="center", zorder=5)


def graph(ax, c: dict, src: Sources) -> None:
    """The idea as one drawing, on a blank axis in inches: the shelf of Ensembl's releases with the releases of the
    two lists drawn out of it and the release asked for in ink; under it three lists dating themselves
    (`draw.dating_strip`, each on its own logarithmic scale), first a deposit that states a release (`deposit`), with
    the release that holds every one of its gene ids and what the stated one lacks said under its strip, then the two
    samples; under that the lanes of the rows followed, one group for each thing that happens to a row, in the
    stored cases' words, and an identifier of another database read onto its gene's lane; a hairline from each
    sample's strip down the lanes it reads; and at the release asked for what each reading answers: a gene with its
    id, a tie with both its genes, no gene, and for the row the paper opens on the card of the answer (`card`)."""
    g = GEOMETRY
    page = c["page"]
    older, newer = page["lists"]
    first, last = c["shelf"]
    years = {int(r): ym[0] for r, ym in c["years"].items()}
    assemblies = {int(r): name for r, name in c["assemblies"].items()}
    threads = c["threads"]
    h = _heights(c)
    board = h["board"]

    # ---- the shelf
    lift = {r: g["lift"] for lst in (older, newer) for r in range(lst["low"], lst["high"] + 1)}
    named = set(lift) | {last}
    spines = named | {r for r in range(first, last + 1) if r % g["every"] == 0 and not {r - 1, r + 1} & named}
    at = P.Columns(D.shelf(ax, SHELF_X[0], SHELF_X[1], board, first, last, years, assemblies, height=g["volume"],
                           raised=lift, asked=last, labelled=spines, wide=g["spine"]))
    x_end = at.end(last)
    for year in sorted(set(years.values())):  # a year of one or two volumes, named in two figures
        mine = [r for r in range(first, last + 1) if years[r] == year]
        a_, b_ = at(mine[0]) - at.half, at(mine[-1]) + at.half
        if b_ - a_ - 0.022 <= 0.15 and mine[-1] != last:
            ax.text((a_ + b_) / 2, board - 0.072, f"’{str(year)[2:]}", fontsize=style.SIZE["small"], ha="center",
                    va="top", color=style.SECONDARY)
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
    dated = [(told["series"], [told["missing"][r] for r in range(first, last + 1)], h["stated"])]
    dated += [(lst["sample"], [lst["not_found"][str(r)] for r in range(first, last + 1)], h["strips"][k])
              for k, lst in enumerate((older, newer))]
    for name, values, base in dated:
        some = [v for v in values if v]
        D.dating_strip(ax, xs, values, base, g["strip"], max(some), 0.62 * at.centre[0], least=min(some), ring=4.0)
        D.sheet(ax, SHELF_X[0] - 0.075, base + g["strip"] / 2, width=5.0, height=6.6, lines=3)
        ax.text(EDGE, base + g["strip"] / 2, name, fontsize=style.SIZE["small"], ha="left", va="center",
                color=style.INK)
    ax.text(EDGE, h["stated"] + g["strip"] + 0.065, "ids not found (log)", fontsize=style.SIZE["tick"], ha="left",
            va="center", color=style.INK)
    for release, words, ha in (
            (told["best"], _say(src, "all found at {survey.case_best}"), "right"),
            (told["stated"], _say(src, "{survey.case_fewer} missing at stated {fig1.dates.stated}"), "left")):
        ax.plot([at(release)] * 2, [h["stated"] - 0.006, h["said"] + 0.036], color=style.INK, linewidth=0.5,
                zorder=3, solid_capstyle="butt")
        ax.text(at(release) + (at.half if ha == "right" else -at.half), h["said"], words,
                fontsize=style.SIZE["small"], ha=ha, va="center", color=style.INK)

    # ---- the lanes
    lanes: dict[str, float] = {}
    answers: list[tuple[float, str | None, str | None]] = []
    tie_at: dict[float, list[str]] = {}
    drawn: set = set()
    read_ys: dict[int, list[float]] = {0: [], 1: []}
    y = h["lanes_top"]
    lead_y = 0.0
    for k, (grp, slot) in enumerate(zip(c["groups"], h["slots"])):
        n = len(grp["lanes"])
        pitch = g["tie_pitch"] if grp["kind"] == "two_genes" else g["pitch"]
        if k == 0:
            top_lane = y - slot + 0.07
        else:
            top_lane = y - (slot - (n - 1) * pitch) / 2 - (0.03 if grp["kind"] == "two_genes" else 0.0)
        for i, gene in enumerate(grp["lanes"]):
            lanes[gene] = top_lane - i * pitch
        middle = top_lane - (n - 1) * pitch / 2
        ax.text(EDGE, middle, grp["words"], fontsize=style.SIZE["tick"], ha="left", va="center",
                color=style.INK)
        for gene in grp["lanes"]:
            P.lane_of(ax, at, threads[gene], lanes[gene], first, last)
        for read in grp["reads"]:
            read_ys[read["list"]].append(lanes[read["gene"]])
        if grp["kind"] == "by_name":
            to = _carried(ax, at, grp["reads"], lanes, threads)
            _id_at(ax, at(grp["reads"][0]["read_at"]), lanes[grp["lanes"][0]], grp["reads"][0]["name"])
            name_now = [nm for nm, a_, b_ in threads[to]["names"] if a_ <= last <= b_][0]
            answers.append((lanes[to], name_now, to))
            ax.text(at(threads[to]["versions"][0][1]) + 6 * at.half, lanes[grp["lanes"][0]], "inferred link",
                    fontsize=style.SIZE["small"], color=style.SECONDARY, ha="left", va="center", zorder=8)
            y -= slot + g["gap"]
            continue
        ended: dict[str, str | None] = {}
        tied: list[str] = []
        for read in grp["reads"]:
            end = P.follow(ax, at, read, lanes, lead=k == 0, drawn=drawn)
            if isinstance(end, P.Tie):
                tied = list(end)
                continue
            ended[read["gene"]] = end
            runs = threads[read["gene"]]["versions"]
            if end is None and (read["gene"], "end") not in drawn:  # the record ends: the ribbon stops with the id
                drawn.add((read["gene"], "end"))
                stop = at.end(runs[-1][2])
                D.ribbon(ax, [at(read["read_at"]), stop], [lanes[read["gene"]]] * 2, "record", "path", z=4)
                D.knot(ax, "retirement", stop, lanes[read["gene"]], size=7.0, z=7)
                ax.plot([stop + 0.05, x_end - 0.06], [lanes[read["gene"]]] * 2, color=style.MUTED, linewidth=0.5,
                        dashes=(0.8, 2.4), zorder=3)
        for gene in grp["lanes"]:
            name_now = [nm for nm, a_, b_ in threads[gene]["names"] if a_ <= last <= b_]
            if gene in tied[:1]:
                tie_at[lanes[gene]] = [[nm for nm, a_, b_ in threads[t]["names"] if a_ <= last <= b_][0]
                                       for t in tied]
                answers.append((lanes[gene], None, gene))
            elif gene in ended.values() or gene in tied:
                answers.append((lanes[gene], name_now[0] if name_now else gene, gene))
            elif None in ended.values() and gene in ended:
                answers.append((lanes[gene], None, None))
        # the names: of a row read by name beside the square of its entry, of a row read by its id on the lane
        seen: set = set()
        for read in grp["reads"]:
            gene, x = read["gene"], at(read["read_at"])
            if (gene, read["name"]) in seen:
                continue
            seen.add((gene, read["name"]))
            if read["by"] != "id":
                _name_at(ax, x, lanes[gene] + (0.08 if k == 0 else 0.066), read["name"], bold=k == 0)
            else:
                _id_at(ax, x, lanes[gene], read["name"])
        if grp["kind"] == "two_genes":  # the name passes from the one gene to the other: the arrow of another gene
            name = grp["reads"][0]["name"]
            upper, lower = grp["lanes"][:2]
            taken = [a_ for nm, a_, b_ in threads[lower]["names"] if nm == name][0]
            xa = at.step(taken)
            D._curve(ax, xa - 0.09, lanes[upper] - 0.035, xa - 0.005, lanes[lower] + 0.05, color=style.EVENT, lw=1.0,
                     z=6)
            D._arrow_head(ax, D._points(ax, xa, lanes[lower] + 0.034), 0, 0, -62, style.EVENT, 3.6, 7)
        if k == 0:
            lead_y = lanes[grp["lanes"][0]]
        y -= slot + g["gap"]

    # ---- an identifier of another database, read onto its gene's lane
    for cross in c["crossings"]:
        gene = cross["gene"]
        ly = y - g["crossing"] + 0.05
        lanes[gene] = ly
        x = at(cross["read_at"])
        tag_y = ly + 0.135
        ax.text(EDGE, (ly + tag_y) / 2, cross["words"], fontsize=style.SIZE["tick"], ha="left", va="center",
                color=style.INK)
        P.lane_of(ax, at, threads[gene], ly, first, last)
        ax.plot([at(first) - at.half, x], [tag_y, tag_y], color=style.EXTERNAL, linewidth=0.7, zorder=3,
                solid_capstyle="butt")
        P.entry(ax, x, ly + 0.012, tag_y)
        D.knot(ax, "answer_external", x, tag_y, size=5.2, z=8)
        D.knot(ax, "read", x, ly, size=6.0, z=9)
        database = "UniProt" if "niprot" in cross["database"] else cross["database"]
        label = ax.text(x - 0.07, tag_y + 0.002, f"{database} {cross['identifier']}", fontsize=style.SIZE["small"],
                        ha="right", va="center", color=style.INK, zorder=8, fontweight="bold",
                        bbox={"facecolor": style.PAPER, "edgecolor": "none", "pad": 0.6})
        ax.text(x - 0.07 - D.text_width(label) - 0.07, tag_y,
                f"releases {cross['first_release']}–{cross['last_release']}", fontsize=style.SIZE["small"],
                color=style.SECONDARY, ha="right", va="center", zorder=8,
                bbox={"facecolor": style.PAPER, "edgecolor": "none", "pad": 0.6})
        for step in cross["steps"]:
            if step["reason"] == "new_version":
                D.knot(ax, "version", at.step(step["new_release"]), ly, size=6.6, z=6)
        D.ribbon(ax, [x, x_end], [ly, ly], "record", "path", z=4)
        answers.append((ly, cross["out"]["symbol"][0] if cross["out"].get("symbol") else gene, gene))
        y -= g["crossing"] + g["gap"]

    # ---- where each list reads its lanes: a hairline from its own strip down to the lowest lane it reads, and
    # a tick under its volumes
    for lst, k in ((older, 0), (newer, 1)):
        x = at(lst["read_at"])
        for a_, b_ in ((min(read_ys[k]), h["strips"][k] + g["strip"]), (board - 0.045, board - 0.03)):
            ax.plot([x, x], [a_, b_], color=style.SECONDARY, linewidth=style.LINE, dashes=(1.0, 1.6), zorder=1.6)

    # ---- the answers at the release asked for
    for ly, name, gene in answers:
        if ly in tie_at:
            _tie(ax, x_end, ly)
            label = ax.annotate(", ".join(tie_at[ly]), (x_end, ly), xytext=(6.5, 0), textcoords="offset points",
                                ha="left", va="center", fontsize=style.SIZE["tick"], color=style.INK,
                                fontweight="bold", annotation_clip=False)
            ax.annotate("tie", (x_end, ly), xytext=(6.5 + D.text_width(label) * 72 + 3.0, 0),
                        textcoords="offset points", ha="left", va="center", fontsize=style.SIZE["small"],
                        color=style.SECONDARY, annotation_clip=False)
        elif ly == lead_y:
            D.knot(ax, "answer", x_end, ly, size=6.4, z=7)
        else:
            D.answer(ax, x_end, ly, name, gene)

    # ---- the card of the first answer, where its lane arrives
    bottom = lead_y - 0.085
    card(ax, c, CARD["left"], bottom, RIGHT - 0.01 - CARD["left"], h["height"] - 0.02 - bottom)
    _arrow(ax, x_end + 0.045, lead_y, CARD["left"] - 0.01, lead_y)


def idea(fig, src: Sources, top: float) -> float:
    """Panel b: its title, with the number of releases the graph holds, and the drawing (`graph`). Returns the
    panel's foot."""
    c = C.load("fig1")
    if c is None:
        raise sources.Awaited("the cases of the illustration (idtrack-repro paper cases)")
    held = c["made_with"]["graph"]["releases"]
    if src.raw("cost.releases") not in (None, held[1] - held[0] + 1):
        raise ValueError("the releases a call reads against are not the releases of the stored cases' graph")
    y = D.heading(fig, "b", _say(src, "one graph of {cost.releases} releases dates each list and follows each id "
                                      "to today’s gene"), LEFT, top)
    needs = _heights(c)["height"]
    ax = blank(fig, 0.0, y - 0.03 - needs, style.WIDTH, needs, xlim=(0, style.WIDTH), ylim=(0, needs))
    graph(ax, c, src)
    return y - 0.03 - needs


# ---- c: what one call returns ----------------------------------------------------------------------------------------

CALL = 'api.convert_many(genes, from_release="infer")'
"""The call of the package's own interface that dates a whole list from its own identifiers and reads it there."""
EXAMPLE = {"left": 3.19, "words": 0.5, "bar": 0.88, "line": 0.094}
"""The opening example at the right of panel c (inches): the left edge of the call's ground, of the row and of the
three lines under it, the room of a line's words, the length of a bar's track and the lines' pitch."""
SAMPLES = (
    ("names alone", "idtrack", True, "{uc_lists.instance_names_alone_own_rows}", False),
    ("by name", "usual", False, "{uc_lists.instance_names_alone_name_rows}", True),
    ("by gene id", "other", False, "{aftk:after.survey.instance_open.by_id_meet}", True),
)
"""The rows of the older sample that pair with their own gene's row in the newer, of `SAMPLES_OF`, by three routes:
IDTrack given the names alone, a join by name, and a join by the gene ids that both lists carry. Each with its
words, the kind of its mark (`style.MARKS`), whether the mark is filled, its count as the figures' words write it,
and whether the count was computed after the held-out half was opened (the dagger)."""
SAMPLES_OF = "{uc_lists.instance_names_alone_rows}"
"""The rows of the older sample that `SAMPLES` counts in."""
GAINS = (
    ("names exact matching misses", True, "{valk:uc_lists.unread_idtrack_share}",
     "{valn:uc_lists.unread_idtrack_share}", "an updater", "{valk:uc_lists.unread_updater_share}"),
    ("names printed with primers", False, "{uc_lncrna.primers_idtrack_right}", "{uc_lncrna.primers_names}",
     "HGNC’s table", "{uc_lncrna.primers_committee_right}"),
    ("gene ids a portal removed", True, "{portal.idtrack_restored}", "{portal.judged}",
     "its rule", "{portal.rule_restored}"),
)
"""Three situations of the paper, each with its words, whether IDTrack reads it at the list's date or release (a
filled circle) or was given none (an open one), what IDTrack reads and of how many, the usual route's words and
what it reads; a count is a stated key or a part of one (`values.parts`), written as the figures' words write it.
In order: rows of count tables deposited with names alone that exact matching misses; names that papers print with
primers, matched to the gene the primers amplify; gene ids that a portal's change of release removed, restored to
the right gene."""
ROWS = {"words": 1.17, "bar": 0.75, "value": 0.36, "line": 0.094}
"""The situations' rows (inches): the room of their words, the length of a bar's track, the room of a count and the
pitch of a situation's two lines."""


def _count(src: Sources, template: str) -> float:
    """The number that a count's words print, for the length of its bar."""
    return float(_say(src, template).replace(",", ""))


def _bar(ax, src: Sources, x: float, y: float, length: float, count: str, of: str, fill: str, value_x: float,
         bold: bool, after: bool = False) -> None:
    """One route's line at height y: a track `length` long from x, on it the bar of `count` in `of` (both as the
    figures' words write them) in `fill`, the count right-aligned at `value_x`, and a dagger after it where it was
    computed after the opening."""
    ax.add_patch(Rectangle((x, y - 0.026), length, 0.052, facecolor=style.LANE, edgecolor="none", zorder=1))
    share = _count(src, count) / _count(src, of)
    if share > 0:
        ax.add_patch(Rectangle((x, y - 0.026), length * share, 0.052, facecolor=fill, edgecolor="none", zorder=2))
    ax.text(value_x, y, _say(src, count), fontsize=style.SIZE["tick"], ha="right", va="center", color=style.INK,
            fontweight="bold" if bold else "normal")
    if after:
        ax.text(value_x + 0.005, y + 0.012, "†", fontsize=style.SIZE["small"], ha="left", va="center",
                color=style.INK)


def gains(ax, src: Sources, top: float, foot: float) -> None:
    """Three situations as rows, on a blank axis in inches between `top` and `foot` (`GAINS`, `ROWS`), their words
    at the sheet's shared left edge: for each, on one line its words, IDTrack's circle and its bar (in the hue of
    Ensembl's record) with its count in bold and the count of all; on the line under it the usual route's words,
    its open diamond and its bar in the route's grey with its count. Each bar lies on a track the length of all;
    the two marks are named once, over the first row; the last line stands at height `foot`."""
    g = ROWS
    mark_x = EDGE + g["words"] + 0.05
    bar0 = mark_x + 0.07
    value_x = bar0 + g["bar"] + g["value"]
    for x, kind, words in ((bar0 + 0.02, "idtrack", "IDTrack"), (bar0 + 0.5, "usual", "usual route")):
        D.mark(ax, x, top, kind, kind == "idtrack", 3.4)
        ax.text(x + 0.06, top, words, fontsize=style.SIZE["small"], color=style.INK, ha="left", va="center",
                fontweight="bold" if kind == "idtrack" else "normal")
    y = top - 0.15
    pitch = (y - g["line"] - foot) / (len(GAINS) - 1)
    for words, dated, idtrack, of, usual, usual_count in GAINS:
        for k, (text, kind, filled, count, fill) in enumerate((
                (words, "idtrack", dated, idtrack, style.HISTORY),
                (usual, "usual", False, usual_count, style.ROUTE_GREY["usual"]))):
            yy = y - k * g["line"]
            ax.text(EDGE, yy, text, fontsize=style.SIZE["tick" if k == 0 else "small"], ha="left", va="center",
                    color=style.INK if k == 0 else style.SECONDARY)
            D.mark(ax, mark_x, yy, kind, filled, 3.4)
            _bar(ax, src, bar0, yy, g["bar"], count, of, fill, value_x, bold=k == 0)
        ax.text(value_x + 0.04, y, "of " + _say(src, of), fontsize=style.SIZE["small"], ha="left", va="center",
                color=style.SECONDARY)
        y -= pitch


def restored(ax, src: Sources, c: dict, top: float) -> float:
    """The opening example closed, on a blank axis in inches, in the sheet's right column under the row of panel a
    and the card of panel b: the call as the package writes it, in one line on a grey ground whose top is `top`; an
    arrow; the gene's one row with its molecules in both samples (`_matrix`), under the name and the gene id of the
    release asked for; and under it the rows of the older sample that pair with their own gene's row in the newer by
    three routes (`SAMPLES`). Returns the height of the last line."""
    g = EXAMPLE
    x0 = g["left"]
    width = RIGHT - 0.01 - x0
    ax.add_patch(Rectangle((x0, top - 0.165), width, 0.165, facecolor=style.LANE, edgecolor="none", zorder=1))
    ax.text(x0 + width / 2, top - 0.0825, CALL, fontsize=style.SIZE["note"], fontweight="bold", color=style.INK,
            ha="center", va="center", zorder=3)
    rec = c["record"]
    rows = [(rec["name"], P.base_id(rec["gene"]), _say(src, "{uc_lists.instance_old_name_molecules}"),
             _say(src, "{uc_lists.instance_new_name_molecules}"))]
    height = MATRIX["head"] + MATRIX["row"] + 0.07 + 0.03
    page = top - 0.165 - 0.13 - height
    _matrix(ax, x0, page, rows, None, "", width=width)
    _arrow(ax, x0 + width / 2, top - 0.185, x0 + width / 2, page + height + 0.025)
    said = page - 0.1
    lines = [said - 0.1 - k * g["line"] for k in range(len(SAMPLES))]
    ax.text(x0, said, _say(src, "rows paired with their own gene, of " + SAMPLES_OF),
            fontsize=style.SIZE["small"], ha="left", va="center", color=style.SECONDARY)
    mark_x = x0 + g["words"] + 0.05
    value_x = RIGHT - 0.06
    for y, (words, kind, filled, count, after) in zip(lines, SAMPLES):
        ax.text(x0, y, words, fontsize=style.SIZE["small"], ha="left", va="center", color=style.INK)
        D.mark(ax, mark_x, y, kind, filled, 3.4 if kind != "other" else 3.1)
        _bar(ax, src, mark_x + 0.07, y, g["bar"], count, SAMPLES_OF,
             style.HISTORY if kind == "idtrack" else style.ROUTE_GREY[kind], value_x, bold=kind == "idtrack",
             after=after)
    return lines[-1]


def payoff(fig, src: Sources, top: float) -> float:
    """Panel c: its title with the call beside it; three situations at the left (`gains`); the opening example
    closed at the right (`restored`). Returns the panel's foot."""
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
    a_foot = _or_awaited(fig, "a", (top, top - 2.27), "the two samples of the opening example", problem, src, top)
    b_top = a_foot - 0.1
    b_foot = _or_awaited(fig, "b", (b_top, b_top - 2.45), "the graph of the opening example", idea, src, b_top)
    c_top = b_foot - 0.1
    foot = _or_awaited(fig, "c", (c_top, style.MARGIN), "what one call returns", payoff, src, c_top)
    if foot < 0:
        raise ValueError(f"the last panel ends {-foot:.3f} in under the sheet: set HEIGHT")
    return fig
