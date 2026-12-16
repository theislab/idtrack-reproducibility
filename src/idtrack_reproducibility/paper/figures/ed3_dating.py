"""Extended Data Figure 3: dating checked. What Figure 1c and Figure 2d and e summarize, laid out whole: the lists in
use whose makers publish their release, each with its range; the stated releases of public series by the width of the
range their list dates to, and each contradicted one against the release its list dates to; the series contradicted,
counted once; IDTrack's own dating beside the range by overlap on the held-out lists; and the published guessers on the
same lists.

Six panels on one sheet:

- a, lists whose makers publish their release (`published`): each list in use whose makers publish a release, pin a
  version or name an assembly, as the range of releases its identifiers fit, with the release it states as an open box
  on its row; in ink the ranges at most three releases wide; in lanes by kind of list, in two columns;
- b, by the width of the range (`widths`): the stated releases of public series held and contradicted by their list,
  by the width of the range the list dates to, on a logarithmic count;
- c, each contradicted statement (`contradictions`): the release a series states against the release its list dates
  to, one mark for each stated release and range, its area the series, filled where the deposit names a vendor's
  packaged reference, with the releases of those references as hairlines;
- d, the series counted once (`once`): every series that states a release and has a dated whole list, one mark for
  ten series, in nested grades of contradiction (rows of the table of analyses made after the opening);
- e, IDTrack's own dating (`own_dating`): on the held-out lists, the share of stated releases that IDTrack's own
  dating holds beside the share the range by overlap holds, over every list, by length of list and by what the
  deposit names;
- f, the published guessers (`guessers`): every route on the stated lists of human and mouse that each of them
  answered: at one width for every route, the share whose answer is at most two releases wide and holds the stated
  release, and how many releases the answer spans.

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

from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources, series_mark, stated_against_dated
from idtrack_reproducibility.paper.keys import dating as K
from idtrack_reproducibility.target import TARGET

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "contradictions", "draw", "guessers", "once", "own_dating",
           "published", "runs", "stated_releases", "vendor_releases", "widths"]

HEIGHT = 6.68
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 6
"""The number of lettered panels (a to f)."""
HEADLINE = ("Dating checked: the lists whose makers publish a release, the stated lists by width of range and "
            "length of list, the published guessers, the series contradicted.")
LEFT = 0.045
RIGHT = style.WIDTH - 0.05
"""The sheet's edges of drawing (inches): 0.04 in or more of margin on every side."""
INDENT = 0.16
"""A panel's title and note stand this far right of its letter."""

VENDOR_TABLE = "src/idtrack_reproducibility/experiments/survey/stated.tsv"
"""The census's table of statements, fixed before scoring: its `vendor` rows give the Ensembl release of each of the
vendor's packaged references (panel c's hairlines)."""
NARROW = 3
"""Panel a: a range at most this many releases wide is drawn in ink, as the experiment `vocabularies` calls a list
dated (`design.toml`, `dated_width`: the definition behind `vocabularies.dating_narrow`)."""
WITHIN = 2
"""Panel b: one or two releases, the width the census calls narrow (`survey.width_within_two_lists`)."""
PER_MARK = 10
"""Panel d: series per mark of the unit chart."""
EARLY = 64
FROM = 0.4
"""Panel e: the share at which its axis starts (every value and interval lies above it, checked when drawn)."""
"""Panel c: a stated release before this one stands in one column at the left of the axis, past a break."""

LANES = ((("vendors’ packaged references", ("vendor_reference",)),
          ("a portal’s pinned references", ("portal_pin", "portal_release")),
          ("an atlas, a reference, gene sets", ("atlas", "reference", "collection"))),
         (("resources", ("resource",)),
          ("model vocabularies", ("model", "model_table"))))
"""Panel a's two columns, each of lanes: the words of a lane and the classes of list (the table's `cls`) it holds."""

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

HELD = (("stated_in_set_within", "at most\ntwo wide†"), ("stated_in_answer_set", "any\nwidth"))
"""Panel f's two counts of a route's answers that hold the stated release, by the field of the census's analysis:
the answers at most `WITHIN` releases wide (the dark bar), and the answers of any width (the pale bar past it), each
with the head of its column of numbers."""
OWN = "after.survey.guessers_lists.idtrack_holds"
"""The rows of the table of analyses made after the opening on IDTrack's own dating of panel f's lists: `OWN` the
lists whose range dated by IDTrack holds a stated release, `OWN` with `_within` those whose range is also at most
`WITHIN` releases wide."""
GUESSERS = (("genevintage, by gene ids", "careful", "genevintage"),
            ("cbGenes, by gene ids", "other", "cbgenes_ids"),
            ("cbGenes, by names", "other", "cbgenes_symbols"),
            ("the range by overlap", "other", "overlap"))
"""Panel f's rows: words, mark (`style.MARKS`) and the route's name in the census's analysis. The published
guesser that Figure 8 sets beside IDTrack as the careful route of its task carries that route's square here too; the
others are routes named in their panel, the filled triangle."""

LENGTHS = (("10000-24999", "10,000 to 24,999"), ("25000-39999", "25,000 to 39,999"), ("40000-more", "40,000 or more"))
"""Panel e's bins of length of list (identifiers), as the census's analysis names them, and their words."""


# ---- shared private helpers ------------------------------------------------------------------------------------


def _text(ax, x: float, y: float, text: str, size: str = "small", color: str = style.SECONDARY, **kw):
    kw.setdefault("ha", "left")
    kw.setdefault("va", "center")
    return ax.text(x, y, text, fontsize=style.SIZE[size], color=color, linespacing=1.12, **kw)


def _width(ax, artist) -> float:
    """The width in inches of a drawn text."""
    return artist.get_window_extent(ax.figure.canvas.get_renderer()).width / ax.figure.dpi


def _word(n: int) -> str:
    """A whole number from one to ten in words (a parameter of a method, never a result)."""
    return ("zero", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten")[n]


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


# ---- a: lists whose makers publish their release ---------------------------------------------------------------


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
    """The lists in use whose makers publish their release (or pin a version from which it follows, or name an
    assembly): each as the range of releases its identifiers fit (ink where at most `NARROW` releases wide), with the
    release it states as an open box over its row, in lanes by kind of list, in two columns on one scale of rows."""
    y = D.heading(fig, "a", src.words(
        "the dated range holds the release for {fig1.dating.holds} of {fig1.dating.checked} lists whose makers publish "
        "it", bare="the dated range holds the release of every list whose makers publish it"), left, top)
    y = D.note(fig, src.words(
        f"the range of releases each list’s identifiers fit, in ink where at most {_word(NARROW)} releases wide "
        "({vocabularies.dating_narrow} lists); open box: the release stated"), left + INDENT, y - 0.012)
    table = [r for r in src.table(K.TABLE, reads=("stated_in_range", "dated_range", "cls", "name"))
             if r["stated_in_range"] in ("yes", "no")]
    organism = {r["list_id"]: r["organism"] for r in src.table(K.OVERLAP, reads=("organism",))}
    for r in table:
        r["low"], r["high"] = _range(r["dated_range"])
    placed = [r["list_id"] for column in LANES for _, classes in column for r in table if r["cls"] in classes]
    if sorted(placed) != sorted(r["list_id"] for r in table):
        raise ValueError(f"lists in no lane, or in two, of panel a: {sorted(placed)}")
    first = min(r["low"] for r in table)
    head, label_w, gap = 1.4, 1.22, 0.2
    col_w = (right - 0.07 - left - INDENT - gap) / 2
    foot = bottom + 0.2
    columns = []
    for column in LANES:
        lanes = []
        for words, classes in column:
            rows = sorted((r for r in table if r["cls"] in classes),
                          key=lambda r: (stated_releases(r["stated"], first)[0][-1], r["low"], r["list_id"]))
            lanes.append((words, rows))
        columns.append(lanes)
    units = max(sum(head + len(rows) for _, rows in lanes) for lanes in columns)
    for c, lanes in enumerate(columns):
        x0 = left + INDENT + c * (col_w + gap)
        ax = place(fig, x0 + label_w, foot, col_w - label_w, y - 0.03 - foot)
        ax.set_axis_off()
        ax.set_ylim(-0.4, units)
        scale = D.ground(ax, first, TARGET, y=-0.4, organism=None, labels="ends", years=False)
        yy = units
        for words, rows in lanes:
            yy -= head
            ax.annotate(words, (scale.span[0], yy + 0.45), xytext=(-label_w * 72, 0), textcoords="offset points",
                        ha="left", va="center", fontsize=style.SIZE["small"], color=style.SECONDARY,
                        fontstyle="italic", annotation_clip=False)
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
    """The stated releases of public series held and contradicted by their list (a list once for each release its
    series states), by the width of the range the list dates to, side by side on a logarithmic count. The title says
    that a contradicting list dates as narrowly as one that holds its statement where the share of contradicted
    checks whose range is at most `WITHIN` releases wide is no more than five points below that of the held ones;
    else it says what is drawn."""
    blind = src.json(K.CENSUS, "front", "blind_check", "all")
    hits = {int(k): v for k, v in blind["width_of_hits"].items()}
    misses = {int(k): v for k, v in blind["width_of_misses"].items()}
    narrow = [sum(v for k, v in d.items() if k <= WITHIN) / sum(d.values()) for d in (hits, misses)]
    title = ("a list that contradicts its statement dates\nas narrowly as one that holds it"
             if narrow[1] >= narrow[0] - 0.05 else "stated releases held and contradicted,\nby the width of the range")
    y = D.heading(fig, "b", title, left, top)
    y = D.note(fig, src.words("{survey.blind_held} of {survey.blind_checked} stated releases of public series\nlie in "
                              "the range of their list"), left + INDENT, y - 0.012)
    ax_left, foot = left + 0.5, bottom + 0.26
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
    ax.set_yticks([1, 10, 100, 1000, 10000])
    ax.set_yticklabels(["1", "10", "100", "1,000", "10,000"])
    ax.set_ylabel("stated releases", labelpad=1.5)
    for k, (face, words) in enumerate(((style.INK, "the range holds the release"),
                                       (style.PAPER, "the list contradicts it"))):
        yy = 0.9 - k * 0.11
        ax.add_patch(Rectangle((0.36, yy - 0.03), 0.03, 0.06, transform=ax.transAxes, facecolor=face,
                               edgecolor=style.INK, linewidth=0.5, clip_on=False))
        _text(ax, 0.42, yy, words, color=style.INK, transform=ax.transAxes)


# ---- c: each contradicted statement ----------------------------------------------------------------------------


def vendor_releases(repository: Path) -> list[int]:
    """The Ensembl releases of the vendor's packaged references, from the census's table of statements."""
    with open(repository / VENDOR_TABLE, newline="") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["kind"] == "vendor"]
    return sorted({int(r["ensembl_release"]) for r in rows})


def contradictions(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Each contradicted statement (a series' stated release that the range of one of its lists does not hold): the
    release stated against the release its list dates to, with the releases of the vendor's packaged references as
    hairlines (the form of `panels.stated_against_dated`, which Figure 2 draws smaller and without the ranges). The
    fuller form: each mark carries the stroke of its list's range; at the right, on the plot's own axis of
    releases, the series at each release that a list dates to, in ink at a release of the vendor's packaged
    references, so that the gathering of the title is counted; and inside the plot's empty corner the key of the
    marks' areas. A stated release before `EARLY` stands in one column at the left, past a break of the axis."""
    record = src.json(K.CENSUS, "validation_overlap", "disagreements")
    vendor = vendor_releases(src.repository)
    y = D.heading(fig, "c", "against the release they state, contradicted\nlists gather at the vendor’s releases",
                  left, top)
    y = D.note(fig, src.words(
        "{survey.contradicted_series} stated releases outside the range of their list; stroke: the\nrange; filled: "
        "a vendor’s package named; bars: the series at each\ndated release, in ink at a vendor’s release (grey "
        "lines)"), left + INDENT, y - 0.012)
    side_w = 0.4
    ax_left, foot = left + 0.48, bottom + 0.27
    h = y - 0.07 - foot
    ax, biggest = stated_against_dated(fig, record, vendor, ax_left, foot, right - ax_left - side_w - 0.1, h,
                                       last=TARGET, early=EARLY)
    # the key of the marks' areas, in the plot's empty lower right corner
    shown = [n for n in (1, 10, 50) if n <= biggest]
    for k, n in enumerate(shown):
        at = (0.66 + 0.07 * k + 0.025 * k * k, 0.075)
        ax.plot([at[0]], [at[1]], marker="o", markersize=series_mark(n, biggest), linestyle="none", zorder=6,
                markerfacecolor=style.PAPER, markeredgecolor=style.INK, markeredgewidth=0.4,
                transform=ax.transAxes)
    ax.text(0.635, 0.075, "series: " + ", ".join(D.count(n) for n in shown), transform=ax.transAxes, ha="right",
            va="center", fontsize=style.SIZE["small"], color=style.SECONDARY,
            bbox={"facecolor": style.PAPER, "edgecolor": "none", "pad": 0.5}, zorder=5)
    # the series at each dated release
    groups: dict[tuple, set] = defaultdict(set)
    for r in record:
        groups[(r["stated"], r["band_lo"], r["band_hi"], r["reference"].startswith("vendor:"))].add(r["series"])
    dated: Counter = Counter()
    for (_, _, hi, _), series in groups.items():
        dated[hi] += len(series)
    side = place(fig, right - side_w, foot, side_w - 0.04, h)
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


def _marks(counts: list[int], per: int) -> list[int]:
    """Counts in marks of `per` each, by the largest remainder, so that the marks add up to the rounded total."""
    exact = [c / per for c in counts]
    marks = [int(e) for e in exact]
    for i in sorted(range(len(exact)), key=lambda i: -(exact[i] - marks[i]))[:round(sum(exact)) - sum(marks)]:
        marks[i] += 1
    return marks


def once(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Every series that states a release and has a dated whole list, counted once, as a unit chart of `PER_MARK`
    series a mark in nested grades: no stated release in the range of any of its lists (ink); besides them, a list
    that holds none of its stated releases (dark grey); besides both, a stated release outside the range of one of
    its lists (light grey); the rest, every stated release in the range of every list (open). Rows of the table of
    analyses made after the opening; the three grades must nest over one set of series."""
    every = src.after("after.survey.series_contradicted_by_every_list")
    none_ = src.after("after.survey.series_with_a_list_holding_none")
    one = src.after("after.survey.series_contradicted")
    if not (every.n == none_.n == one.n and every.k <= none_.k <= one.k):
        raise ValueError("the three counts of contradicted series are not nested over one set of series")
    y = D.heading(fig, "d", src.words(
        "counted once, {aftk:after.survey.series_contradicted} of {aftn:after.survey.series_contradicted}† series that "
        "state a release are contradicted by a list of their own ({aft:after.survey.series_contradicted}†)"),
        left, top)
    y = D.note(fig, f"series that state a release and have a dated whole list; one mark for {PER_MARK} series",
               left + INDENT, y - 0.012)
    counts = [int(every.k), int(none_.k - every.k), int(one.k - none_.k), int(one.n - one.k)]
    marks = _marks(counts, PER_MARK)
    columns, pitch, size = 56, 0.045, 0.034
    rows = -(-sum(marks) // columns)
    h = y - 0.04 - bottom
    ax = blank(fig, left + INDENT, bottom, right - left - INDENT, h, xlim=(0, right - left - INDENT), ylim=(0, h))
    D.units(ax, 0.0, h, [(m, how, "") for m, how in zip(marks, ("ink", "grey", "light", "open"))],
            columns=columns, pitch=pitch, size=size, key=None)
    kx = columns * pitch + 0.16
    fills = {"ink": style.INK, "grey": style.MUTED, "light": style.SPINES[1]}
    lines = ((("ink",), "{aftk:after.survey.series_contradicted_by_every_list}†",
              "no stated release in the range of any of its lists"),
             (("ink", "grey"), "{aftk:after.survey.series_with_a_list_holding_none}†",
              "a list that holds none of its stated releases"),
             (("ink", "grey", "light"), "{aftk:after.survey.series_contradicted}†",
              "a stated release outside the range of one of its lists"))
    pitch_key = max(rows * pitch / len(lines), style.LEAD["small"])
    for k, (hows, count, words) in enumerate(lines):
        yy = h - (k + 0.5) * pitch_key
        for j, how in enumerate(hows):
            ax.add_patch(Rectangle((kx + j * pitch, yy - size / 2), size, size, facecolor=fills[how],
                                   edgecolor="none", zorder=3))
        t = _text(ax, kx + 0.16, yy, src.words(count), color=style.INK, fontweight="bold")
        _text(ax, kx + 0.16 + _width(ax, t) + 0.04, yy, words, color=style.INK)


# ---- e: IDTrack's own dating beside the range by overlap ---------------------------------------------------------


def own_dating(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """On the held-out lists of series that state a release, the share of stated releases that IDTrack's own dating
    holds (circle) beside the share the range by overlap holds (inverted triangle), each with its interval (a
    bootstrap over series), over every list, by length of list and by what the deposit names, on an axis from `FROM`
    (every value and interval lies above it, checked). The title adds "as the range by overlap does" where the
    overlap's share over every list lies inside IDTrack's interval."""
    own = src.json(K.CENSUS_SEALED, "validation_idtrack_sealed")
    over = src.json(K.CENSUS, "validation_overlap_sealed")
    groups = [(None, [("every held-out list", own["lists_held"], over["lists_held"])]),
              ("by length of list (identifiers)",
               [(words, own["by_length"][b], over["by_length"][b]) for b, words in LENGTHS]),
              ("by what the deposit names",
               [("a vendor’s packaged reference", own["vendor_references"]["lists_held"],
                 over["vendor_references"]["lists_held"]),
                ("an Ensembl or GENCODE release", own["other_references"]["lists_held"],
                 over["other_references"]["lists_held"])])]
    if min(s["lo"] for _, rows in groups for _, a, b in rows for s in (a, b)) < FROM:
        raise ValueError(f"a share of panel e lies under the axis's start at {FROM:.0%}")
    every = own["lists_held"]
    level = every["lo"] <= over["lists_held"]["share"] <= every["hi"]
    y = D.heading(fig, "e", src.words("IDTrack’s own dating holds {valc:survey.idtrack_check_held}% of held-out\n"
                                      "stated releases" + (", as the range by overlap does" if level else "")),
                  left, top)
    y -= 0.05
    label_w = 1.0
    ax_left, foot = left + INDENT + label_w, bottom + 0.26
    key_h = 0.1
    ax = place(fig, ax_left, foot, right - ax_left - 0.06, y - key_h - 0.04 - foot)
    n_rows = sum(len(rows) for _, rows in groups) + sum(0.9 for h, _ in groups if h)
    ax.set_ylim(-0.3, n_rows)
    ax.set_xlim(FROM, 1.0)
    _axis(ax, "stated releases held")
    _rowless(ax)
    ticks = [t / 10 for t in range(round(FROM * 10), 11, 2)]
    ax.set_xticks(ticks)
    ax.set_xticklabels([f"{t:.0%}" for t in ticks])
    D.break_mark(ax, FROM + 0.025, ax.get_ylim()[0])  # the axis starts at FROM, not at zero
    yy = n_rows
    for head, rows in groups:
        if head:
            yy -= 0.9
            ax.annotate(head, (FROM, yy + 0.4), xytext=(-label_w * 72, 0), textcoords="offset points", ha="left",
                        va="center", fontsize=style.SIZE["small"], color=style.SECONDARY, fontstyle="italic",
                        annotation_clip=False)
        for words, a, b in rows:
            yy -= 1.0
            here = yy + 0.5
            ax.plot([FROM, 1.0], [here, here], color=style.HAIRLINE, linewidth=0.3, zorder=1)
            _label_left(ax, FROM, here, words, fontweight="bold" if head is None else "normal")
            for share, kind, dy in ((a, "idtrack", 0.17), (b, "other", -0.17)):
                ax.plot([share["lo"], share["hi"]], [here + dy] * 2, color=style.ROUTE_GREY[kind],
                        linewidth=style.LINE, zorder=3, solid_capstyle="butt")
                D.mark(ax, share["share"], here + dy, kind, True, 3.2)
    key = blank(fig, left + INDENT, y - key_h, right - left - INDENT, key_h, xlim=(0, right - left - INDENT),
                ylim=(0, key_h))
    D.mark(key, 0.04, key_h / 2, "idtrack", True, 3.2)
    t = _text(key, 0.09, key_h / 2, "IDTrack’s own dating", color=style.INK, fontweight="bold")
    x = 0.09 + _width(key, t) + 0.1
    D.mark(key, x, key_h / 2, "other", True, 3.2)
    _text(key, x + 0.05, key_h / 2, "the range by overlap", color=style.INK)


# ---- f: the published guessers ---------------------------------------------------------------------------------


def guessers(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Every route on the same stated lists (human and mouse, both halves, the lists that every route answered): the
    lists whose answer holds the stated release, by two counts (`HELD`): an answer at most `WITHIN` releases wide,
    as a dark bar from zero with its interval over series, and an answer of any width, as a pale bar past it; the
    two counts stand in two headed columns right of the track. At the right, under its own head, how many releases
    each route's answer spans: its median with the 10th to 90th percentile, on a logarithmic axis of releases. The
    title gives the pair of the range by overlap and genevintage at any width, as the text cites it; the pair at
    most `WITHIN` releases wide stands in its column. IDTrack's own dating of the same lists (`OWN`): where its two
    counts are those of the range by overlap, that row is named for both, carries both marks, and the title says
    so; where they differ, IDTrack's dating has a row of its own, without a width."""
    common = src.json(K.CENSUS, "guessers_common_by_half", "both", "all_organisms", "common", "all")
    narrow, any_width = ({route: common[route][field] for _, _, route in GUESSERS} for field, _ in HELD)
    own = ([src.after(OWN + part) for part in ("_within", "")]
           if all(OWN + part in src.after_rows for part in ("_within", "")) else [])
    if own and any(int(o.n) != held["overlap"]["n"] for o, held in zip(own, (narrow, any_width))):
        raise ValueError(f"{OWN}: IDTrack's dating and the routes are not counted on the same lists")
    same = bool(own) and all(int(o.k) == held["overlap"]["k"] for o, held in zip(own, (narrow, any_width)))
    rows = [(words, kind, route, None) for words, kind, route in GUESSERS]
    if same:  # one row for the two datings, with both marks
        rows[-1] = ("the range by overlap and\nIDTrack’s own dating†", "other", "overlap", "idtrack")
    elif own:
        rows.append(("IDTrack’s own dating†", "idtrack", None, None))
    if same:
        title = (f"IDTrack’s own dating and the range by overlap\neach hold {D.count(any_width['overlap']['k'])}† of "
                 f"{D.count(any_width['overlap']['n'])} stated releases,\ngenevintage "
                 f"{D.count(any_width['genevintage']['k'])}")
    else:
        title = (f"the range by overlap holds {D.count(any_width['overlap']['k'])}† of "
                 f"{D.count(any_width['overlap']['n'])}\nstated releases, genevintage "
                 f"{D.count(any_width['genevintage']['k'])}")
    y = D.heading(fig, "f", title, left, top)
    y = D.note(fig, "human and mouse lists that every route answered; held: an answer\nthat contains the stated "
                    f"release; dark: at most {_word(WITHIN)} releases wide†", left + INDENT, y - 0.012)
    label_w, side_w, gap, cols = 0.9, 0.42, 0.1, 0.58
    ax_left, foot = left + INDENT + label_w, bottom + 0.26
    bar_w = right - ax_left - side_w - gap - cols
    height = y - 0.2 - foot
    ax = place(fig, ax_left, foot, bar_w, height)
    side = place(fig, right - side_w, foot, side_w - 0.03, height)
    n = len(rows)
    _axis(ax, "lists held")
    _axis(side, "releases")
    side.set_xlabel("")
    for a in (ax, side):
        a.set_ylim(0, n)
        _rowless(a)
    ax.set_xlim(0, 1)
    ax.set_xticks([0, 1.0])
    ax.set_xticklabels(["0%", "100%"])
    side.set_xscale("log")
    side.set_xlim(0.8, 80)
    side.minorticks_off()
    side.set_xticks([1, 8, 64])
    side.set_xticklabels(["1", "8", "64"])
    # the heads of the two columns of counts and of the answers' width, on one line over the rows
    heads = ax.get_xaxis_transform()
    column = [3.0 + 0.5 * cols * 72 * (k + 1) - 2.0 for k in range(len(HELD))]  # right edges, points past the track
    for (_, words), dx in zip(HELD, column):
        ax.annotate(words, (1.0, 1.0), xycoords=heads, xytext=(dx, 2.0), textcoords="offset points", ha="right",
                    va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY, linespacing=1.05,
                    annotation_clip=False)
    side.annotate("width,\nreleases", (1.0, 1.0), xycoords="axes fraction", xytext=(0, 2.0),
                  textcoords="offset points", ha="right", va="bottom", fontsize=style.SIZE["small"],
                  color=style.SECONDARY, linespacing=1.05, annotation_clip=False)
    for k, (words, kind, route, second) in enumerate(rows):
        here = n - k - 0.5
        if route is None:  # IDTrack's own dating, from its two rows; no width is stored for it
            share, wide = ({"share": o.value, "k": int(o.k), "lo": o.low, "hi": o.high} for o in own)
            spread = None
        else:
            share, wide, spread = narrow[route], any_width[route], common[route]["answer_set_median"]
        grey = style.ROUTE_GREY[kind]
        ax.add_patch(Rectangle((0, here - 0.2), 1.0, 0.4, facecolor=style.LANE, edgecolor="none", zorder=1))
        ax.add_patch(Rectangle((0, here - 0.2), wide["share"], 0.4, facecolor=style.SPINES[1], edgecolor="none",
                               zorder=1.5))
        ax.add_patch(Rectangle((0, here - 0.2), share["share"], 0.4, facecolor=grey, edgecolor="none", zorder=2))
        if "lo" in share:
            ax.plot([share["lo"], share["hi"]], [here] * 2, color=style.PAPER, linewidth=1.7, zorder=3.6,
                    solid_capstyle="butt")
            ax.plot([share["lo"], share["hi"]], [here] * 2, color=style.INK, linewidth=style.LINE, zorder=4,
                    solid_capstyle="butt")
        # the two counts held, in ink, in two columns right of the track
        for held, dx in zip((share, wide), column):
            ax.annotate(D.count(held["k"]), (1.0, here), xytext=(dx, 0), textcoords="offset points", ha="right",
                        va="center", fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False,
                        fontweight="bold" if route in ("overlap", None) else "normal")
        _label_left(ax, 0, here, words, 17 if second else 11, linespacing=1.05)
        D.mark(ax, 0, here, kind, True, 3.2, transform=ax.transData + _shift(fig, -5.0))
        if second:
            D.mark(ax, 0, here, second, True, 3.2, transform=ax.transData + _shift(fig, -11.0))
        if spread is not None:
            side.plot([spread["p10"], spread["p90"]], [here] * 2, color=grey, linewidth=0.9, zorder=3,
                      solid_capstyle="butt")
            D.mark(side, spread["median"], here, kind, True, 3.2)


# ---- the sheet -------------------------------------------------------------------------------------------------


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    with style.printed():
        src = Sources(repository, data)
        fig = style.figure(HEIGHT)
        middle = 2.56
        published(fig, src, top=HEIGHT - 0.045, bottom=4.28, left=LEFT, right=RIGHT)
        widths(fig, src, top=4.17, bottom=2.36, left=LEFT, right=middle - 0.08)
        contradictions(fig, src, top=4.17, bottom=2.36, left=middle, right=RIGHT)
        once(fig, src, top=2.28, bottom=1.74, left=LEFT, right=RIGHT)
        own_dating(fig, src, top=1.66, bottom=0.02, left=LEFT, right=middle - 0.08)
        guessers(fig, src, top=1.66, bottom=0.02, left=middle, right=RIGHT)
        return fig
