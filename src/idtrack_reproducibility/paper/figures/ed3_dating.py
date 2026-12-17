"""Extended Data Figure 3: dating checked. What Figure 1b and Figure 2e and f summarize, laid out whole: the lists in
use whose developers publish their release, each with its range; the stated releases of public series by the width of
the range their list is dated to, and each contradicted one against the release its list is dated to; the series
contradicted, counted once; IDTrack's own dating beside the census's dating by overlap on the held-out lists; two
published tools that estimate a release on the same lists; and one deposit whose gene IDs tell another release than its
entry states.

Seven panels on one sheet:

- a, lists whose developers publish their release (`published`): each list in use whose developers publish a release,
  pin a version or name an assembly, as the range of releases its identifiers fit, with the release it states as an open
  box on its row; in black the ranges at most three releases wide; grouped by kind of list, in two columns;
- b, by the width of the range (`widths`): the stated releases of public series that lie in the range of their list
  and those that their list contradicts, by the width of that range, on a logarithmic count;
- c, each contradicted statement (`contradictions`): the release a series states against the release its list is
  dated to, one mark for each stated release and range, its area the series, filled where the deposit names a 10x
  Genomics reference, with the releases of those references as hairlines and, beside the plot, the series at each
  dated release;
- d, the series counted once (`once`): every series that states a release or names a 10x Genomics reference and
  has a dated whole list, as one bar in nested grades of contradiction (rows of the table of analyses made after the
  opening);
- e, IDTrack's own dating (`own_dating`): on the held-out lists, the share of stated releases that IDTrack's dating
  includes beside the share the dating by overlap includes, over every list, by length of list and by what the
  deposit names;
- f, two published tools (`estimators`): every route on the stated lists of human and mouse that each of them
  answered: the lists whose answer includes the stated release, at most two releases wide and at any width, and the
  median number of releases the answer spans (Figure 2e draws genevintage and IDTrack's own dating in the same
  form);
- g, one deposit (`deposit_example`): a deposit that states a release, dating itself: the release that holds every
  one of its gene ids, and the release it states with the ids missing there.

The dating checked is the census's dating by overlap and, in panel e, IDTrack's own dating on the held-out lists (the
sealed twin of the census's analysis, published since the held-out half was opened). What is shown is agreement with
statements, never an accuracy: one stated release in five is contradicted by the series' own list. Every table read
is in the repository.
"""
from __future__ import annotations

import csv
from collections import Counter, defaultdict
from pathlib import Path

from matplotlib.patches import Rectangle
from matplotlib.transforms import ScaledTranslation

from idtrack_reproducibility.paper import numbers, sources
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.fig1_idea import dating_profile, plain_axis
from idtrack_reproducibility.paper.figures.panels import Sources, series_mark, stated_against_dated
from idtrack_reproducibility.paper.keys import dating as K
from idtrack_reproducibility.target import TARGET

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "contradictions", "deposit", "deposit_example", "draw", "estimators",
           "once", "own_dating", "published", "runs", "stated_releases", "vendor_releases", "widths"]

HEIGHT = 6.68
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 7
"""The number of lettered panels (a to g)."""
HEADLINE = ("Dating checked: the lists whose developers publish a release, the stated lists by width of range and "
            "length of list, two published tools that estimate a release, the series contradicted, and one deposit "
            "dating itself.")
LEFT = 0.045
RIGHT = style.WIDTH - 0.05
"""The sheet's edges of drawing (inches): 0.04 in or more of margin on every side."""
INDENT = 0.16
"""A panel's title and note stand this far right of its letter."""

VENDOR_TABLE = "src/idtrack_reproducibility/experiments/survey/stated.tsv"
"""The census's table of statements, fixed before scoring: its `vendor` rows give the Ensembl release of each of the
vendor's packaged references (panel c's hairlines)."""
RECORDS = "results/experiments/survey/records/"
"""The survey's records: the datings of the series of each organism (panel g)."""
NARROW = 3
"""Panel a: a range at most this many releases wide is drawn in black, as the experiment `vocabularies` calls a list
dated (`design.toml`, `dated_width`: the definition behind `vocabularies.dating_narrow`)."""
WITHIN = 2
"""Panel b: one or two releases, the width the census calls narrow (`survey.width_within_two_lists`)."""
EARLY = 64
"""Panel c: a stated release before this one stands in one column at the left of the axis, past a break."""
FROM = 0.4
"""Panel e: the share at which its axis starts (every value and interval lies above it, checked when drawn)."""

LANES = ((("vendor_reference",), ("portal_pin", "portal_release"), ("atlas", "reference", "collection")),
         (("resource",), ("model", "model_table")))
"""Panel a's two columns, each of groups of rows: the classes of list (the table's `cls`) a group holds. In order:
10x Genomics references; the pinned references of CELLxGENE Discover; an atlas, a reference and gene sets;
resources; model vocabularies."""

LABELS = {
    "tenx_hg19_110": "10x hg19 reference", "tenx_grch38_300": "10x GRCh38-3.0.0 reference",
    "tenx_grch38_2020a": "10x GRCh38-2020-A reference", "tenx_flex_probes": "10x Flex human probe set",
    "cxg_pin_3.1_hs": "CELLxGENE schema 3.1, human", "cxg_pin_3.1_mm": "CELLxGENE schema 3.1, mouse",
    "cxg_pin_5.0_hs": "CELLxGENE schema 5.0, human", "cxg_pin_5.0_mm": "CELLxGENE schema 5.0, mouse",
    "cxg_pin_7.0_hs": "CELLxGENE schema 7.0, human", "cxg_pin_7.0_mm": "CELLxGENE schema 7.0, mouse",
    "census_lts_2023-12-15": "Census LTS 2023-12-15", "census_lts_2025-01-30": "Census LTS 2025-01-30",
    "census_lts_2025-11-08": "Census LTS 2025-11-08",
    "hlca_scarches": "HLCA scArches reference", "allen_wmb": "Allen whole mouse brain atlas",
    "msigdb_7.0": "MSigDB 7.0", "msigdb_2023.2.Hs": "MSigDB 2023.2.Hs", "msigdb_2026.1.Hs": "MSigDB 2026.1.Hs",
    "gtex_v8": "GTEx v8", "gtex_v10": "GTEx v10", "gtex_v11": "GTEx v11",
    "recount3_g026": "recount3 G026", "recount3_g029": "recount3 G029", "gdc_v22": "GDC v22",
    "gnomad_v2": "gnomAD v2.1.1 constraint", "gnomad_v4": "gnomAD v4.1 constraint",
    "hpa_v19": "Human Protein Atlas v19", "hpa_v23": "Human Protein Atlas v23", "hpa_v26": "Human Protein Atlas 26.0",
    "scgpt_vocab": "scGPT vocabulary", "scgpt_vocab_mirror": "scGPT checkpoint vocabulary",
    "scgpt_gene_info": "scGPT gene_info.csv", "nicheformer": "Nicheformer vocabulary",
    "nicheformer_model_h5ad": "Nicheformer model.h5ad", "tahoe_x1": "Tahoe-x1 vocabulary",
    "transcriptformer_sapiens": "TranscriptFormer TF-Sapiens",
}
"""Panel a's row labels: a shorter form of each list's name in the table (`name`), every word of which the name holds
(checked when drawn: `_label`) but the organism's common name, added where one list is published for two."""
ORGANISM_WORDS = {"homo_sapiens": "human", "mus_musculus": "mouse"}
"""The organisms' common names a label of panel a may add to the words of a list's name."""

HELD = (("stated_in_set_within", "≤ 2", "range at most\n2 releases"), ("stated_in_answer_set", "any", "any\nrange"))
"""Panel f's two counts of a route's answers that include the stated release, by the field of the census's analysis:
the answers at most `WITHIN` releases wide (the dark bar), and the answers of any width (the pale bar past it), each
with the head of its column of numbers: short here, where the note under the title glosses it, and in full in Figure
2e."""
OWN = "after.survey.guessers_lists.idtrack_holds"
"""The rows of the table of analyses made after the opening on IDTrack's own dating of panel f's lists: `OWN` the
lists whose range dated by IDTrack includes a stated release, `OWN` with `_within` those whose range is also at most
`WITHIN` releases wide."""
TOOLS = (("genevintage, IDs", "careful", "genevintage"),
         ("cbGenes, IDs", "other", "cbgenes_ids"),
         ("cbGenes, names", "other", "cbgenes_symbols"),
         ("dating by overlap", "other", "overlap"))
"""Panel f's rows: words, mark (`style.MARKS`) and the route's name in the census's analysis. The published tool
that Figure 8 sets beside IDTrack as the careful route of its task carries that route's square here too; the others
are routes named in their panel, the filled triangle."""

ROW = 0.28
"""The height of a row of panel f where it is drawn for one route beside IDTrack (Figure 2e), in inches."""

LENGTHS = (("10000-24999", "10,000 to 24,999 IDs"), ("25000-39999", "25,000 to 39,999 IDs"),
           ("40000-more", "40,000 IDs or more"))
"""Panel e's bins of length of list (identifiers), as the census's analysis names them, and their words."""


# ---- shared private helpers ------------------------------------------------------------------------------------


def _text(ax, x: float, y: float, text: str, size: str = "small", color: str = style.SECONDARY, **kw):
    kw.setdefault("ha", "left")
    kw.setdefault("va", "center")
    return ax.text(x, y, text, fontsize=style.SIZE[size], color=color, linespacing=1.12, **kw)


def _width(ax, artist) -> float:
    """The width in inches of a drawn text."""
    return artist.get_window_extent(ax.figure.canvas.get_renderer()).width / ax.figure.dpi


def _title(fig, letter: str, text: str, left: float, top: float, right: float, note: str | None = None) -> float:
    """A panel's heading with its title broken to the panel's width. Returns the height under it."""
    title = D.wrap(fig, text, right - left - INDENT, "title", True, vector=True)
    return D.heading(fig, letter, title, left, top, note)


def _shift(fig, points: float):
    """A shift of `points` to the right, to add to an axis's data transform."""
    return ScaledTranslation(points / 72, 0, fig.dpi_scale_trans)


def _axis(ax, xlabel: str) -> None:
    """A quiet axis with small grey ticks and its x label."""
    style.quiet(ax)
    ax.tick_params(labelsize=style.SIZE["small"], length=2, pad=1.5, colors=style.SECONDARY)
    ax.set_xlabel(xlabel, labelpad=1.5)


def _rowless(ax) -> None:
    """An axis of labelled rows: no left spine and no y ticks."""
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)


def _label_left(ax, x: float, y: float, words: str, points: float = 3.0, **kw) -> None:
    """A row's label, right-aligned `points` left of (x, y) in data."""
    kw.setdefault("color", style.INK)
    ax.annotate(words, (x, y), xytext=(-points, 0), textcoords="offset points", ha="right", va="center",
                fontsize=style.SIZE["small"], annotation_clip=False, **kw)


# ---- a: lists whose developers publish their release ------------------------------------------------------------


def _range(text: str) -> tuple[int, int]:
    low, _, high = text.partition("-")
    return int(low), int(high or low)


def _label(row: dict, organism: str) -> str:
    """The row's label (`LABELS`), every word of which the list's name holds, but the organism's common name; a list
    without a label is named by its name up to its first bracket."""
    label = LABELS.get(row["list_id"])
    if label is None:
        return row["name"].split(" (")[0]
    name = row["name"].lower()
    for w in label.replace(",", " ").split():
        if w.lower() not in name and w != ORGANISM_WORDS.get(organism):
            raise ValueError(f"the label {label!r} of {row['list_id']} has a word its name lacks: {w!r}")
    return label


def stated_releases(text: str, first: int) -> tuple[list[int], str | None]:
    """The releases on the axis a statement names, and the words drawn beside a statement of an assembly: every
    release of GRCh37 the axis shows, from `first` to 75 (the last release on GRCh37)."""
    if text == "GRCh37":
        return list(range(first, 76)), "GRCh37"
    return [int(x) for x in text.replace("and", " ").split() if x.isdigit()], None


def runs(releases: list[int]) -> list[list[int]]:
    """Consecutive releases grouped: one box over each run."""
    out: list[list[int]] = []
    for r in sorted(releases):
        if out and r == out[-1][-1] + 1:
            out[-1].append(r)
        else:
            out.append([r])
    return out


def published(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The lists in use whose developers publish their release (or pin a version from which it follows, or name an
    assembly): each as the range of releases its identifiers fit (black where at most `NARROW` releases wide), with
    the release it states as an open box over its row, grouped by kind of list (`LANES`; a wider step between two
    groups), in two columns on one scale of rows."""
    y = D.heading(fig, "a", src.words(
        "the dated range includes the release of all {fig1.dating.checked} lists whose developers publish one",
        bare="the dated range includes the release of every list whose developers publish one"), left, top,
        src.words(f"bar: the releases a list’s IDs fit, black where at most {NARROW} wide "
                  "({vocabularies.dating_narrow} lists); box: the release its developers state"))
    if src.raw("fig1.dating.holds") != src.raw("fig1.dating.checked"):
        raise ValueError("panel a's title says that every stated release lies in its list's range, and one does not")
    table = [r for r in src.table(K.TABLE, reads=("stated_in_range", "dated_range", "cls", "name"))
             if r["stated_in_range"] in ("yes", "no")]
    organism = {r["list_id"]: r["organism"] for r in src.table(K.OVERLAP, reads=("organism",))}
    for r in table:
        r["low"], r["high"] = _range(r["dated_range"])
    placed = [r["list_id"] for column in LANES for classes in column for r in table if r["cls"] in classes]
    if sorted(placed) != sorted(r["list_id"] for r in table):
        raise ValueError(f"lists in no group, or in two, of panel a: {sorted(placed)}")
    first = min(r["low"] for r in table)
    step, label_w, gap = 0.6, 1.4, 0.2
    col_w = (right - 0.07 - left - INDENT - gap) / 2
    foot = bottom + 0.2
    columns = []
    for column in LANES:
        groups = []
        for classes in column:
            groups.append(sorted((r for r in table if r["cls"] in classes),
                                 key=lambda r: (stated_releases(r["stated"], first)[0][-1], r["low"], r["list_id"])))
        columns.append(groups)
    units = max(sum(len(rows) for rows in groups) + step * (len(groups) - 1) for groups in columns)
    for c, groups in enumerate(columns):
        x0 = left + INDENT + c * (col_w + gap)
        ax = place(fig, x0 + label_w, foot, col_w - label_w, y - 0.03 - foot)
        ax.set_axis_off()
        ax.set_ylim(-0.4, units)
        scale = D.ground(ax, first, TARGET, y=-0.4, organism=None, labels="none", years=False)
        for r in (r for r in scale.shown if r % 10 == 0):
            ax.annotate(str(r), (scale.x(r), -0.4), xytext=(0, -D.SPINE - 1.6), textcoords="offset points",
                        ha="center", va="top", fontsize=style.SIZE["small"], color=style.SECONDARY,
                        annotation_clip=False)
        yy = units
        for k, rows in enumerate(groups):
            yy -= step if k else 0.0
            for r in rows:
                yy -= 1
                here = yy + 0.5
                ax.plot(scale.span, [here, here], color=style.HAIRLINE, linewidth=0.3, zorder=1)
                _label_left(ax, scale.span[0], here, _label(r, organism[r["list_id"]]), 2.5)
                narrow = r["high"] - r["low"] + 1 <= NARROW
                D.span(ax, scale, r["low"], r["high"], here, color=style.INK if narrow else style.MUTED, weight=2.2)
                releases, words_ = stated_releases(r["stated"], first)
                for group in runs(releases):
                    xa, xb = scale.x(group[0]) - 0.45, scale.x(group[-1]) + 0.45
                    ax.add_patch(Rectangle((xa, here - 0.36), xb - xa, 0.72, facecolor="none", edgecolor=style.INK,
                                           linewidth=0.6, zorder=5, clip_on=False))
                if words_:
                    ax.annotate(words_, (scale.x(max(r["high"], releases[-1])) + 0.5, here), xytext=(1.5, 0),
                                textcoords="offset points", ha="left", va="center", fontsize=style.SIZE["small"],
                                color=style.SECONDARY, annotation_clip=False)
        D.axis_title(ax, scale.span[0], -0.4, "release", xytext=(-3, -D.SPINE - 1.6), textcoords="offset points",
                     ha="right", annotation_clip=False)


# ---- b: by the width of the range ------------------------------------------------------------------------------


def widths(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The stated releases of public series that lie in the range of their list and those that their list
    contradicts (a list once for each release its series states), by the width of the range the list is dated to,
    side by side on a logarithmic count of these comparisons. The title says that a contradicting list is dated as narrowly as one that
    agrees where the share of contradicted checks whose range is at most `WITHIN` releases wide is no more than five
    points below that of the others; else it says what is drawn."""
    blind = src.json(K.CENSUS, "front", "blind_check", "all")
    hits = {int(k): v for k, v in blind["width_of_hits"].items()}
    misses = {int(k): v for k, v in blind["width_of_misses"].items()}
    narrow = [sum(v for k, v in d.items() if k <= WITHIN) / sum(d.values()) for d in (hits, misses)]
    title = ("a list that contradicts its statement is dated as narrowly as one that agrees"
             if narrow[1] >= narrow[0] - 0.05 else "stated releases in the range and outside it, by the range’s width")
    y = _title(fig, "b", title, left, top, right, src.words(
        "{survey.blind_checked} comparisons of a list with a stated release"))
    ax_left, foot = left + 0.56, bottom + 0.3
    ax = place(fig, ax_left, foot, right - ax_left - 0.05, y - 0.06 - foot)
    _axis(ax, "width of the range (releases)")
    ax.set_yscale("log")
    ax.set_ylim(0.7, 3e4)
    ax.minorticks_off()
    wide = max(max(hits), max(misses))
    ax.set_xlim(0.3, wide + 0.7)
    for w, c in hits.items():
        ax.bar(w - 0.21, c - 0.7, width=0.4, bottom=0.7, color=style.INK, linewidth=0, zorder=3)
    for w, c in misses.items():
        ax.bar(w + 0.21, c - 0.7, width=0.4, bottom=0.7, facecolor=style.PAPER, edgecolor=style.INK, linewidth=0.5,
               zorder=3)
    ax.set_xticks([1, 5, 10, 15, 20])
    ax.set_yticks([1, 100, 10000])
    ax.set_yticklabels(["1", "100", "10,000"])
    ax.set_ylabel("comparisons", labelpad=1.5)
    for k, (face, words) in enumerate(((style.INK, src.words("{survey.blind_held} in the list’s range")),
                                       (style.PAPER, "contradicted by the list"))):
        yy = 0.9 - k * 0.15
        ax.add_patch(Rectangle((0.3, yy - 0.045), 0.035, 0.09, transform=ax.transAxes, facecolor=face,
                               edgecolor=style.INK, linewidth=0.5, clip_on=False))
        _text(ax, 0.37, yy, words, color=style.INK, transform=ax.transAxes)


# ---- c: each contradicted statement ----------------------------------------------------------------------------


def vendor_releases(repository: Path) -> list[int]:
    """The Ensembl releases of the vendor's packaged references, from the census's table of statements."""
    with open(repository / VENDOR_TABLE, newline="") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["kind"] == "vendor"]
    return sorted({int(r["ensembl_release"]) for r in rows})


def contradictions(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Each contradicted statement (a series' stated release that the range of one of its lists does not include):
    the release stated against the release its list is dated to, with the releases of the 10x Genomics references as
    hairlines (the form of `panels.stated_against_dated`). Each mark carries the tick of its list's range; at the right,
    on the plot's own axis of releases, the series at each release that a list is dated to, in black at a release of
    those references; and under the plot, left of the axis's title and apart from every mark, the key of the marks'
    areas. A stated release before `EARLY` stands in one column at the left, past a break of the axis."""
    record = src.json(K.CENSUS, "validation_overlap", "disagreements")
    vendor = vendor_releases(src.repository)
    y = _title(fig, "c", "contradicted lists gather at the releases of 10x Genomics references", left, top, right, src.words(
        "{survey.contradicted_series} of {survey.contradicted_stated} stated releases; tick: the list’s range;\n"
        "filled: a 10x reference named; grey lines: their releases"))
    side_w = 0.42
    ax_left, foot = left + 0.5, bottom + 0.3
    h = y - 0.06 - foot
    ax, biggest = stated_against_dated(fig, record, vendor, ax_left, foot, right - ax_left - side_w - 0.1, h,
                                       last=TARGET, early=EARLY, scale=0.75, agree=None)
    ax.set_ylabel("release dated to", labelpad=1.5)
    floor = ax.get_ylim()[0]
    ax.text(floor + 0.8, floor + 12.5, "agree", ha="left", va="center", fontsize=style.SIZE["small"],
            color=style.SECONDARY)
    # the key of the marks' areas, under the plot at its left, on the line of the axis's title: each mark before the
    # series it stands for, outside the plot so that no key mark is read as a statement
    shown = [n for n in (1, 10, 50) if n <= biggest]
    line = foot - 0.2
    title_at = ax_left + (right - ax_left - side_w - 0.1) / 2 - D.measure(fig, ax.get_xlabel(),
                                                                         ax.xaxis.label.get_fontsize()) / 2
    key = blank(fig, left, line - 0.06, title_at - left, 0.12, xlim=(left, title_at), ylim=(-0.06, 0.06))
    t = _text(key, left + 0.02, 0, "series")
    x = left + 0.02 + _width(key, t) + 0.06
    for n in shown:
        size = series_mark(n, biggest, 0.75)
        x += size / 144
        key.plot([x], [0], marker="o", markersize=size, linestyle="none", markerfacecolor=style.PAPER,
                 markeredgecolor=style.INK, markeredgewidth=0.4, clip_on=False)
        t = _text(key, x + size / 144 + 0.02, 0, D.count(n))
        x += size / 144 + 0.02 + _width(key, t) + 0.06
    if x - 0.06 > title_at - 0.05:
        raise ValueError(f"panel c's key of the areas runs {x - 0.06 - title_at + 0.05:.3f} in into the axis's title")
    # the series at each dated release
    groups: dict[tuple, set] = defaultdict(set)
    for r in record:
        groups[(r["stated"], r["band_lo"], r["band_hi"], r["reference"].startswith("vendor:"))].add(r["series"])
    dated: Counter = Counter()
    for (_, _, hi, _), series in groups.items():
        dated[hi] += len(series)
    side = place(fig, right - side_w, foot, side_w - 0.05, h)
    side.set_ylim(*ax.get_ylim())
    most = max(dated.values())
    side.set_xlim(0, most * 1.04)
    for release, n in dated.items():
        side.add_patch(Rectangle((0, release - 0.4), n, 0.8, edgecolor="none", zorder=2,
                                 facecolor=style.INK if release in vendor else style.MUTED))
    style.quiet(side)
    side.tick_params(axis="y", left=False, labelleft=False)
    side.spines["left"].set_color(style.HAIRLINE)
    step = 10 ** (len(str(most)) - 1)
    side.set_xticks([0, most // step * step])
    side.tick_params(axis="x", labelsize=style.SIZE["small"], length=2, pad=1.5, colors=style.SECONDARY)
    side.set_xlabel("series", fontsize=style.SIZE["small"], color=style.SECONDARY, labelpad=1.5)


# ---- d: the series counted once ---------------------------------------------------------------------------------


def once(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Every series that states a release and has a dated whole list, counted once, as one bar the width of the sheet
    in nested grades: no stated release in the range of any of its lists (black); besides them, a list that
    includes none of its stated releases (dark grey); besides both, a stated release outside the range of one of its
    lists (grey); the rest, every stated release in the range of every list (the track). Rows of the table of
    analyses made after the opening; the three grades must nest over one set of series.
    Under the bar each grade is named with its count, the grades it adds to before it."""
    every = src.after("after.survey.series_contradicted_by_every_list")
    none_ = src.after("after.survey.series_with_a_list_holding_none")
    one = src.after("after.survey.series_contradicted")
    if not (every.n == none_.n == one.n and every.k <= none_.k <= one.k):
        raise ValueError("the three counts of contradicted series are not nested over one set of series")
    y = D.heading(fig, "d", src.words(
        "their lists contradict {aftk:after.survey.series_contradicted} of {aftn:after.survey.series_contradicted} "
        "series that state a release or name a 10x reference"), left, top)
    h = y - bottom
    w = right - left
    ax = blank(fig, left, bottom, w, h, xlim=(0, w), ylim=(0, h))
    x0, x1, by, tall = INDENT, w - 0.01, h - 0.1, 0.075
    per = (x1 - x0) / one.n
    fills = (style.INK, style.SECONDARY, style.MUTED)
    ax.add_patch(Rectangle((x0, by), x1 - x0, tall, facecolor=style.LANE, edgecolor="none", zorder=1))
    edges = [0.0, every.k, none_.k, one.k]
    for k, fill in enumerate(fills):
        ax.add_patch(Rectangle((x0 + edges[k] * per, by), (edges[k + 1] - edges[k]) * per, tall, facecolor=fill,
                               edgecolor="none", zorder=2))
    lines = (("{aftk:after.survey.series_contradicted_by_every_list}", "no stated release in the range of any list"),
             ("{aftk:after.survey.series_with_a_list_holding_none}", "a list that includes no stated release"),
             ("{aftk:after.survey.series_contradicted}", "a stated release outside the range of a list"))
    x, yy = x0, by - 0.085
    for k, (count, words) in enumerate(lines):
        long = 0.065 * (k + 1) + D.measure(fig, src.words(count) + " " + words, "small") + 0.3
        if x > x0 and x + long > x1:
            x, yy = x0, yy - style.LEAD["small"]
        for j in range(k + 1):
            ax.add_patch(Rectangle((x + j * 0.065, yy - 0.028), 0.055, 0.056, facecolor=fills[j], edgecolor="none",
                                   zorder=3))
        t = _text(ax, x + 0.065 * (k + 1) + 0.03, yy, src.words(count), color=style.INK, fontweight="bold")
        t2 = _text(ax, x + 0.065 * (k + 1) + 0.03 + _width(ax, t) + 0.04, yy, words, color=style.INK)
        x += 0.065 * (k + 1) + 0.03 + _width(ax, t) + 0.04 + _width(ax, t2) + 0.2


# ---- e: IDTrack's own dating beside the dating by overlap ---------------------------------------------------------


def own_dating(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """On the held-out lists of series that state a release, the share of stated releases that IDTrack's own dating
    includes (circle) beside the share the dating by overlap includes (inverted triangle), each with its interval (a
    bootstrap over series), over every list, by length of list and by what the deposit names (a wider step between
    the groups), on an axis from `FROM` (every value and interval lies above it, checked)."""
    own = src.json(K.CENSUS_SEALED, "validation_idtrack_sealed")
    over = src.json(K.CENSUS, "validation_overlap_sealed")
    groups = [[("every held-out list", own["lists_held"], over["lists_held"])],
              [(words, own["by_length"][b], over["by_length"][b]) for b, words in LENGTHS],
              [("names a 10x reference", own["vendor_references"]["lists_held"],
                over["vendor_references"]["lists_held"]),
               ("an Ensembl or GENCODE release", own["other_references"]["lists_held"],
                over["other_references"]["lists_held"])]]
    if min(s["lo"] for rows in groups for _, a, b in rows for s in (a, b)) < FROM:
        raise ValueError(f"a share of panel e lies under the axis's start at {FROM:.0%}")
    y = _title(fig, "e", src.words("IDTrack’s dating includes the stated release for "
                                   "{valc:survey.idtrack_check_held}% of held-out lists"), left, top, right)
    label_w = 1.38
    ax_left, foot = left + INDENT + label_w, bottom + 0.3
    key_h = style.LEAD["small"]
    ax = place(fig, ax_left, foot, right - ax_left - 0.1, y - key_h - 0.03 - foot)
    step = 0.3
    n_rows = sum(len(rows) for rows in groups) + step * (len(groups) - 1)
    ax.set_ylim(-0.3, n_rows)
    ax.set_xlim(FROM, 1.0)
    _axis(ax, "lists, stated release included")
    _rowless(ax)
    ticks = [FROM, (FROM + 1) / 2, 1.0]
    ax.set_xticks(ticks)
    ax.set_xticklabels([f"{t:.0%}" for t in ticks])
    D.break_mark(ax, FROM + 0.03, ax.get_ylim()[0])  # the axis starts at FROM, not at zero
    yy = n_rows
    for k, rows in enumerate(groups):
        yy -= step if k else 0.0
        for words, a, b in rows:
            yy -= 1.0
            here = yy + 0.5
            ax.plot([FROM, 1.0], [here, here], color=style.HAIRLINE, linewidth=0.3, zorder=1)
            _label_left(ax, FROM, here, words, fontweight="bold" if k == 0 else "normal")
            for share, kind, dy in ((a, "idtrack", 0.19), (b, "other", -0.19)):
                ax.plot([share["lo"], share["hi"]], [here + dy] * 2, color=style.ROUTE_GREY[kind],
                        linewidth=style.LINE, zorder=3, solid_capstyle="butt")
                D.mark(ax, share["share"], here + dy, kind, True, 3.2)
    key = blank(fig, left + INDENT, y - key_h, right - left - INDENT, key_h, xlim=(0, right - left - INDENT),
                ylim=(0, key_h))
    D.mark(key, 0.04, key_h / 2, "idtrack", True, 3.4)
    t = _text(key, 0.1, key_h / 2, "IDTrack’s dating", color=style.INK, fontweight="bold")
    x = 0.1 + _width(key, t) + 0.14
    D.mark(key, x, key_h / 2, "other", True, 3.4)
    _text(key, x + 0.06, key_h / 2, "dating by overlap", color=style.INK)


# ---- f: two published tools that estimate a release ----------------------------------------------------------------


def estimators(fig, src: Sources, top: float, bottom: float, left: float, right: float, letter: str = "f",
               against: str | None = None) -> None:
    """Every route on the same stated lists (human and mouse, both halves, the lists that every route answered): the
    lists whose answer includes the stated release, by two counts (`HELD`): an answer at most `WITHIN` releases
    wide, as a dark bar from zero with its interval over series, and an answer of any width, as a pale bar past it;
    the two counts stand in two headed columns right of the track, and in a third, under its own head, the median
    number of releases a route's answer spans (a printed number: the first to ninth decile of every route but one
    lies under a mark of any size this column allows). The title gives the pair of IDTrack's dating and genevintage at
    any width, as the text cites it; the pair at most `WITHIN` releases wide stands in its column. IDTrack's own
    dating of the same lists (`OWN`, rows of the table of analyses made after the opening): where its two counts are
    those of the dating by overlap, that row is named for both, carries both marks and is drawn in IDTrack's grey, as
    Figure 2e draws IDTrack's dating; its width is the dating by overlap's, as no width of IDTrack's own dating is
    stored. Where they differ, IDTrack's dating has a row of its own, without a width.

    With `against` (Figure 2e, under the panel letter `letter`), only that route of `TOOLS` is drawn, beside a row of
    IDTrack's own dating (`OWN`), without the column of widths, with the heads of the columns in full, under a title
    that gives both counts of the two: at most `WITHIN` releases wide in the title, at any width in the line under
    it."""
    common = src.json(K.CENSUS, "guessers_common_by_half", "both", "all_organisms", "common", "all")
    narrow, any_width = ({route: common[route][field] for _, _, route in TOOLS} for field, _, _ in HELD)
    own = ([src.after(OWN + part) for part in ("_within", "")]
           if all(OWN + part in src.after_rows for part in ("_within", "")) else [])
    if own and any(int(o.n) != held["overlap"]["n"] for o, held in zip(own, (narrow, any_width))):
        raise ValueError(f"{OWN}: IDTrack's dating and the routes are not counted on the same lists")
    same = bool(own) and all(int(o.k) == held["overlap"]["k"] for o, held in zip(own, (narrow, any_width)))
    if against is not None:
        if not own:
            raise sources.Awaited(f"the table of analyses made after the opening: {OWN}")
        named = [words for words, _, route in TOOLS if route == against][0].split(",")[0]
        rows = [(named, kind, route, None) for _, kind, route in TOOLS if route == against]
        rows.append(("IDTrack", "idtrack", None, None))
        heads = [long for _, _, long in HELD]
        y = _title(fig, letter, src.words(
            f"at most {WITHIN} releases wide, IDTrack’s dating includes the stated release for "
            "{aftk:" + OWN + "_within} of {aftn:" + OWN + "_within} lists, "
            f"{named}’s for {D.count(narrow[against]['k'])}"), left, top, right,
            src.words("at any width (pale), {aftk:" + OWN + "} and " + D.count(any_width[against]["k"])))
    else:
        rows = [(words, kind, route, None) for words, kind, route in TOOLS]
        if same:  # one row for the two datings, with both marks, in IDTrack's grey
            rows[-1] = ("IDTrack, overlap", "other", "overlap", "idtrack")
        elif own:
            rows.append(("IDTrack’s dating", "idtrack", None, None))
        heads = [short for _, short, _ in HELD] + ["width"]
        which = "IDTrack’s dating" if same else "the dating by overlap"
        y = _title(fig, letter, f"{which} includes the stated release for {D.count(any_width['overlap']['k'])} of "
                                f"{D.count(any_width['overlap']['n'])} lists; genevintage, "
                                f"{D.count(any_width['genevintage']['k'])}", left, top, right,
                   f"by the answer’s width: at most {WITHIN} releases (dark), any (pale)")
    label_w, cols = (0.72, 0.66) if against else (1.0, 0.99)
    n = len(rows)
    ax_left, foot = left + INDENT + label_w, bottom + 0.3
    bar_w = right - ax_left - cols - 0.02
    height = y - 0.15 - foot
    if against:  # rows of `ROW` inches, in the middle of the panel's room
        room = height
        height = min(room, n * ROW)
        foot += (room - height) / 2
    ax = place(fig, ax_left, foot, bar_w, height)
    _axis(ax, "lists")
    ax.set_ylim(0, n)
    _rowless(ax)
    ax.set_xlim(0, 1)
    ax.set_xticks([0, 1.0])
    ax.set_xticklabels(["0", "100%"])
    # the heads of the columns of counts (and of the answers' width), on one line over the rows
    over = ax.get_xaxis_transform()
    column = [cols / len(heads) * 72 * (k + 1) + 1.0 for k in range(len(heads))]  # right edges, points past the track
    for words, dx in zip(heads, column):
        ax.annotate(words, (1.0, 1.0), xycoords=over, xytext=(dx, 2.0), textcoords="offset points", ha="right",
                    va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False,
                    linespacing=1.05)
    for k, (words, kind, route, second) in enumerate(rows):
        here = n - k - 0.5
        if route is None:  # IDTrack's own dating, from its two rows; no width is stored for it
            share, wide = ({"share": o.value, "k": int(o.k), "lo": o.low, "hi": o.high} for o in own)
            spread = None
        else:
            share, wide, spread = narrow[route], any_width[route], common[route]["answer_set_median"]
        grey = style.ROUTE_GREY["idtrack" if second == "idtrack" else kind]
        ax.add_patch(Rectangle((0, here - 0.22), 1.0, 0.44, facecolor=style.LANE, edgecolor="none", zorder=1))
        ax.add_patch(Rectangle((0, here - 0.22), wide["share"], 0.44, facecolor=style.SPINES[1], edgecolor="none",
                               zorder=1.5))
        ax.add_patch(Rectangle((0, here - 0.22), share["share"], 0.44, facecolor=grey, edgecolor="none", zorder=2))
        if "lo" in share:
            ax.plot([share["lo"], share["hi"]], [here] * 2, color=style.PAPER, linewidth=1.7, zorder=3.6,
                    solid_capstyle="butt")
            ax.plot([share["lo"], share["hi"]], [here] * 2, color=style.INK, linewidth=style.LINE, zorder=4,
                    solid_capstyle="butt")
        # the two counts, in two columns right of the track
        for held, dx in zip((share, wide), column):
            ax.annotate(D.count(held["k"]), (1.0, here), xytext=(dx, 0), textcoords="offset points", ha="right",
                        va="center", fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False,
                        fontweight="bold" if route in ("overlap", None) else "normal")
        _label_left(ax, 0, here, words, 18 if second else 11)
        D.mark(ax, 0, here, kind, True, 3.4, transform=ax.transData + _shift(fig, -5.0))
        if second:
            D.mark(ax, 0, here, second, True, 3.4, transform=ax.transData + _shift(fig, -12.0))
        if spread is not None and not against:  # the median width, in the third column
            ax.annotate(D.count(spread["median"]), (1.0, here), xytext=(column[2], 0), textcoords="offset points",
                        ha="right", va="center", fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)


# ---- g: one deposit dating itself ------------------------------------------------------------------------------------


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


def deposit_example(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """One deposit that states a release, dating itself (`deposit`), on a plain axis of its organism's releases
    (`fig1_idea.plain_axis`, `fig1_idea.dating_profile`): at each release a bar as tall as the logarithm of the
    deposit's gene ids that the release does not hold; the release that holds them all is the gap, on a grey ground;
    the bar of the release its entry states is black. The two releases are named under the axis, and at the right
    each is said with what it holds of the list."""
    first, last = 74, TARGET
    y = D.heading(fig, "g", src.words(
        "a deposit states release {fig1.dates.stated}; every one of its gene IDs is found at release "
        "{survey.case_best}", bare="a deposit that states one release can hold the gene IDs of another"), left, top)
    h = y - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, h, xlim=(0, style.WIDTH), ylim=(0, h))
    try:
        told = deposit(src, first, last)
    except sources.Awaited as awaited:
        D.awaiting(ax, str(awaited), frame=False)
        return
    shown = list(range(first, last + 1))
    years, first_name, changes = D.release_context(told["organism"], shown)
    assemblies, name = {}, first_name
    for r in shown:
        name = dict(changes).get(r, name)
        assemblies[r] = name
    x0, x1 = left + INDENT + 1.3, 3.6
    rule = h - 0.13
    at = plain_axis(ax, x0, x1, rule, first, last, years, assemblies, raised=(told["best"],),
                    named=((told["best"], told["best"]), (told["stated"], told["stated"])), every=0)
    base = rule - 0.055 - 0.035 - style.LEAD["small"] - 0.115
    dating_profile(ax, at, shown, [told["missing"][r] for r in shown], base, 0.1, ink=(told["stated"],))
    words = told["series"] + ", " + ORGANISM_WORDS.get(told["organism"], told["organism"].replace("_", " "))
    _text(ax, left + INDENT, rule - 0.1, words, color=style.INK)
    _text(ax, left + INDENT, base + 0.05, "IDs missing (log)")
    for yy, bold, rest in ((rule - 0.1, src.words("dated {survey.case_best}:"), "every ID found"),
                           (base + 0.05, src.words("stated {fig1.dates.stated}:"),
                            src.words("{survey.case_fewer} IDs missing"))):
        t = _text(ax, x1 + 0.12, yy, bold, color=style.INK, fontweight="bold")
        _text(ax, x1 + 0.12 + _width(ax, t) + 0.04, yy, rest, color=style.INK)


# ---- the sheet -------------------------------------------------------------------------------------------------


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner), at the sizes of a sheet
    read at the printed width (`style.printed`)."""
    with style.printed():
        src = Sources(repository, data)
        fig = style.figure(HEIGHT)
        fig.canvas.draw()  # a renderer, for the widths of words
        middle = 2.4
        published(fig, src, top=HEIGHT - 0.045, bottom=4.4, left=LEFT, right=RIGHT)
        widths(fig, src, top=4.31, bottom=2.74, left=LEFT, right=middle - 0.1)
        contradictions(fig, src, top=4.31, bottom=2.74, left=middle, right=RIGHT)
        once(fig, src, top=2.65, bottom=2.2, left=LEFT, right=RIGHT)
        own_dating(fig, src, top=2.14, bottom=0.68, left=LEFT, right=2.26)
        estimators(fig, src, top=2.14, bottom=0.68, left=2.34, right=RIGHT)
        deposit_example(fig, src, top=0.6, bottom=0.03, left=LEFT, right=RIGHT)
        return fig
