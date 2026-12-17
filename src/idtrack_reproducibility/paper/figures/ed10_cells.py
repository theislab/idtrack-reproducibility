"""Extended Data Figure 10: the evidence group by group, drawn whole: every group of the held-out answers that the
call gives by its two kinds of evidence where Ensembl's gene history records no successor, each with the standard
that judges it and its verdict at the threshold fixed beforehand, every class of place pooled on a band, and the
human answers that the sequence of the old gene judges; Ensembl's transcript events walked plainly next to the call
on the same retired ids, of which Figure 6c draws the first two blocks; and the record rebuilt from the gene models
of two releases.

- a, the two kinds of evidence the call answers by, group by group: the successor by transcripts where the gene
  history records no successor and the identical place where the record ends, by relation of the assemblies,
  organism, class of the holder's place and standard; a point with its Wilson interval and the verdict at the
  threshold for every group of at least thirty judged answers, its count for a smaller one, every class of place
  pooled on a band; under them the human answers within one assembly that the sequence judges, by the evidence that
  decides them, with their answers right of those scored (`_groups`);
- b, the human retired ids that only Ensembl's transcript events carry on across a change of assembly: what the
  plain walk of those events names, whether the call answers or gives no answer, and what its answers are; the title
  counts the call's answers, those exactly the old sequence's gene and those on another gene (`_walked`);
- c, on the same IDs, the share right where the sequence names one gene: the plain walk next to the call
  (`_judged`, which draws `fig6_evidence.plain_walk` with every block);
- d, every human release step rebuilt from the gene models of its two releases, against the successions the gene's
  own record names (`_rebuilt`);
- e, Ensembl's events of transcripts and translations walked plainly, scored as a rule of the rebuild, by organism
  (`_second_tier`).

Sources: the experiments `contests`, `rebuild` (docs/experiments) and the table of analyses made after the held-out
half was opened (`results/paper/after_opening.tsv`, rows 5.6 and 5.8), whose rows of 5.8 the sequence experiment's
stored answers give.
"""
from __future__ import annotations

import math
from pathlib import Path

from matplotlib.patches import PathPatch, Polygon, Rectangle
from matplotlib.path import Path as Outline
from matplotlib.textpath import TextToPath

from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper import values as V
from idtrack_reproducibility.paper.figures import blank, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.fig6_evidence import WALK_BLOCKS, plain_walk
from idtrack_reproducibility.paper.figures.panels import Sources
from idtrack_reproducibility.target import TARGET

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "draw"]

HEIGHT = 6.69
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 5
"""The number of lettered panels (a to e)."""
HEADLINE = ("The evidence group by group: IDTrack's two kinds of evidence with their counts and verdicts, the record "
            "of transcripts walked plainly compared with IDTrack, the record rebuilt from two gene sets.")
_W = style.WIDTH
_NOTE = "small"
"""The size of the panels' notes."""

_CONTEST = "results/experiments/sealed/contests/{label}/outcomes/{contest}_{relation}_sealed.tsv"
_STEPS = "results/experiments/rebuild/products/{organism}/scores/by_step.tsv"
_OUTCOMES = "results/experiments/rebuild/products/{organism}/scores/outcomes.tsv"
_REBUILT = (("human", "homo_sapiens"), ("mouse", "mus_musculus"), ("pig", "sus_scrofa"))
"""The organisms whose release steps the rebuild reads, in the paper's order."""
_T2 = "after.sequence.tier2_"
"""The prefix of the rows of the table of analyses made after the opening on the record of transcripts (row 5.8)."""
_H = ".homo_sapiens"


# ---- private helpers: text measured and broken, a canvas in inches, bars, marks --------------------------------------


def _width(fig, text: str, size: str, bold: bool = False) -> float:
    """The width in inches of one line of `text` as the sheet sets it: the larger of the font's own advance (what
    the PDF sets) and the width the raster renderer gives (what the PNG sets)."""
    t = fig.text(0, 0, text, fontsize=style.SIZE[size], fontweight="bold" if bold else "normal")
    raster = t.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi
    font = t.get_fontproperties()
    t.remove()
    return max(raster, TextToPath().get_text_width_height_descent(text, font, ismath=False)[0] / 72)


def _wrap(fig, text: str, width: float, size: str, bold: bool = False) -> str:
    """`text` broken into lines no wider than `width` inches (greedy, at spaces; a break already in it is kept)."""
    out = []
    for para in text.split("\n"):
        line = ""
        for word in para.split(" "):
            trial = f"{line} {word}" if line else word
            if line and _width(fig, trial, size, bold) > width:
                out.append(line)
                line = word
            else:
                line = trial
        out.append(line)
    return "\n".join(out)


def _head(fig, letter: str, title: str, left: float, right: float, top: float, note: str | None = None) -> float:
    """A panel's heading (`draw.heading`) with its title and note broken to the panel's width; returns the height
    under it."""
    room = right - left - 0.16 - 0.01
    y = D.heading(fig, letter, _wrap(fig, title, room, "title", True), left, top)
    if note:
        y = D.note(fig, _wrap(fig, note, room, _NOTE), left + 0.16, y - 0.012, size=_NOTE)
    return y


def _canvas(fig, left: float, bottom: float, width: float, height: float):
    """A blank axis whose data units are inches from its own lower left corner."""
    return blank(fig, left, bottom, width, height, xlim=(0, width), ylim=(0, height))


def _t(ax, x: float, y: float, text: str, size: str = "small", color: str = style.INK, ha: str = "left",
       va: str = "center", bold: bool = False, z: float = 6):
    return ax.text(x, y, text, fontsize=style.SIZE[size], color=color, ha=ha, va=va,
                   fontweight="bold" if bold else "normal", zorder=z, linespacing=1.12)


def _scale(x0: float, x1: float, lo: float = 0.0, hi: float = 1.0):
    return lambda v: x0 + (v - lo) / (hi - lo) * (x1 - x0)


def _axis(ax, x0: float, x1: float, y: float, ticks, labels, lo: float = 0.0, hi: float = 1.0,
          broken: bool = False) -> None:
    """A horizontal axis on a canvas: its rule from x0 to x1 at height y, ticks at `ticks` with their labels under
    them; `broken` marks an axis that does not start at zero."""
    ax.plot([x0, x1], [y, y], color=style.SECONDARY, linewidth=style.LINE, zorder=4, solid_capstyle="butt")
    for v, text in zip(ticks, labels):
        x = x0 + (v - lo) / (hi - lo) * (x1 - x0)
        ax.plot([x, x], [y, y - 0.025], color=style.SECONDARY, linewidth=style.LINE, zorder=4)
        _t(ax, x, y - 0.035, text, "small", style.SECONDARY, ha="center", va="top")
    if broken:
        for dx in (-0.009, 0.009):
            ax.plot([x0 + 0.025 + dx - 0.008, x0 + 0.025 + dx + 0.008], [y - 0.017, y + 0.017], color=style.SECONDARY,
                    linewidth=style.LINE, zorder=5)


def _interval(ax, xs, y: float, color: str = style.INK) -> None:
    ax.plot(xs, [y, y], color=color, linewidth=style.LINE, zorder=5, solid_capstyle="butt")
    for x in xs:
        ax.plot([x, x], [y - 0.013, y + 0.013], color=color, linewidth=style.LINE, zorder=5)


def _box(ax, x: float, y0: float, y1: float, width: float, how: str) -> None:
    """One part of a stacked column from y0 to y1: "record" solid blue (an answer of Ensembl's record that holds the
    "ink" (the call's answer that is exactly the gene), "tie" (half filled: a tie that holds it), "copy" the lane's
    grey, "part" the muted grey (an answer that holds part of the gene), "another" orange (another gene), "nogene" an open box with an orange edge (a gene
    named where the old sequence lies in no gene), "answered" an open box in ink, "silent" a dashed open box (no
    answer)."""
    if y1 - y0 <= 0:
        return
    kw = {"record": {"facecolor": style.HISTORY, "edgecolor": "none"},
          "ink": {"facecolor": style.INK, "edgecolor": "none"},
          "tie": {"facecolor": style.PAPER, "edgecolor": style.INK, "linewidth": 0.5},
          "copy": {"facecolor": style.LANE, "edgecolor": "none"},
          "part": {"facecolor": style.MUTED, "edgecolor": "none"},
          "another": {"facecolor": style.HARM, "edgecolor": "none"},
          "nogene": {"facecolor": style.PAPER, "edgecolor": style.HARM, "linewidth": 0.7},
          "answered": {"facecolor": style.PAPER, "edgecolor": style.INK, "linewidth": 0.6},
          "silent": {"facecolor": style.PAPER, "edgecolor": style.INK, "linewidth": 0.6,
                     "linestyle": (0, (1.6, 1.1))}}[how]
    ax.add_patch(Rectangle((x, y0), width, y1 - y0, zorder=4, **kw))
    if how == "tie":
        ax.add_patch(Polygon([(x, y0), (x + width, y0), (x, y1)], closed=True, facecolor=style.INK,
                             edgecolor="none", zorder=4))


def _flow(ax, x0: float, y0a: float, y0b: float, x1: float, y1a: float, y1b: float, color: str = style.LANE) -> None:
    """A ribbon from the span y0a..y0b at x0 to the span y1a..y1b at x1, its edges smooth curves."""
    xm = (x0 + x1) / 2
    verts = [(x0, y0a), (xm, y0a), (xm, y1a), (x1, y1a), (x1, y1b), (xm, y1b), (xm, y0b), (x0, y0b), (x0, y0a)]
    codes = [Outline.MOVETO, Outline.CURVE4, Outline.CURVE4, Outline.CURVE4, Outline.LINETO, Outline.CURVE4,
             Outline.CURVE4, Outline.CURVE4, Outline.CLOSEPOLY]
    ax.add_patch(PathPatch(Outline(verts, codes), facecolor=color, edgecolor="none", zorder=2))


def _row(src: Sources, name: str):
    """A row of the table of analyses made after the opening, or None where the stored table lacks it."""
    try:
        return src.after(name)
    except KeyError:
        return None


# ---- a: the two kinds of evidence the call answers by, group by group -------------------------------------------


_GROUPS = (
    ("content", D.STATEMENTS["content"][0] + ", where the gene history records no successor", (
        ("within one assembly, human", "content_where_record_silent", "same", "homo_sapiens", (
            ("every class of place", "committees", "pooled", "after.contests.holder.homo_sapiens.within"),
            ("identical place", "committees", "identical", None),
            ("half of each", "committees", "half", None),
            ("overlapping", "committees", "overlap", None),
            ("overlapping", "molecules", "overlap", None))),
        ("through a change, human", "content_where_record_silent", "chain", "homo_sapiens", (
            ("every class of place", "committees", "pooled", "after.contests.holder.homo_sapiens.across"),
            ("identical place", "committees", "identical", None),
            ("half of each", "committees", "half", None),
            ("overlapping", "committees", "overlap", None),
            ("overlapping", "molecules", "overlap", None),
            ("not comparable", "committees", "few", "after.contests.holder.homo_sapiens.across.not_comparable"))),
        ("through a change, mouse", "content_where_record_silent", "chain", "mus_musculus", (
            ("every class of place", "committees", "pooled", "after.contests.holder.mus_musculus.across"),
            ("identical place", "committees", "few", "after.contests.holder.mus_musculus.across.identical"),
            ("half of each", "committees", "half", None),
            ("overlapping", "committees", "overlap", None),
            ("not comparable", "committees", "few", "after.contests.holder.mus_musculus.across.not_comparable"))))),
    ("place", D.STATEMENTS["place"][0] + ", where the record ends", (
        ("through a change, human", "identical_place", "chain", "homo_sapiens", (
            ("identical place", "committees", "place_where_record_silent", None),)),
        ("through a change, mouse", "identical_place", "chain", "mus_musculus", (
            ("identical place", "committees", "place_where_record_silent", None),)),
        ("within one assembly, human", "identical_place", "same", "homo_sapiens", (
            ("identical place", "committees", "few", "fig4.situations.ends.same"),)))))
"""Panel a's rows: per kind of evidence (the statement that decides it, its words), per relation of the assemblies and
organism (the words, the contest, its relation, the organism), each row: the class of the holder's place in words,
the truth, and either the class of the contest's table (a group with its verdict at the bar), "pooled" with the row
of the table of analyses made after the opening that pools the classes, or "few" with the row or the stated key that
counts a group under thirty judged answers. The class where the holder lies apart from the old gene's place, which
the call does not answer by the holder, is left out; so are the groups judged by the molecules under thirty judged
answers, which neither list counts."""
_BY_KIND = "results/experiments/sealed/reliability/{label}/tables/reliability_by_kind_sealed.tsv"
_SEQUENCE = (("content", "engine.holder", D.STATEMENTS["content"][0]),
             ("shared_identifier", "engine.record_ends.shared_identifier", D.STATEMENTS["keys"][0]))
"""The held-out human answers within one assembly that the sequence of the old gene judges (the reliability of
answers' table by what decides an answer): what decides them, the stated key of their share right (whose answers
right of those scored the column prints, as it does for every group above), and the name of that kind of evidence.
They are no group of the two kinds of evidence, and so carry no verdict."""
_SITUATION = {"content_where_record_silent": "content", "identical_place": "ends"}
"""The word of each contest in the names of the rows of the table of analyses made after the opening (row 5.6)."""


def _groups(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """Every group of the held-out answers the call gives by its two kinds of evidence where the gene history
    records no successor (the successor by transcripts; the identical place), by relation, organism, class of place
    and truth: a
    point with its Wilson interval on an axis from 50 % with the bar fixed beforehand, the answers right of those
    judged, and the verdict at the bar in words (a group of at least thirty judged answers); a smaller group as its
    count; every class of place pooled on a band; under the axis, what each verdict means."""
    cells = "after.contests.situations_cells_"
    y = _head(fig, "a", src.words(
        f"where the gene history records no successor, of the {{aftn:{cells}holds}} groups of answers by IDTrack’s "
        f"two kinds of evidence, {{aftk:{cells}holds}} meet the threshold fixed beforehand, {{aftk:{cells}short}} are "
        f"inconclusive and {{aftk:{cells}fails}} falls below it",
        bare="IDTrack’s two kinds of evidence where the gene history records no successor, group by group, against "
             "the threshold fixed beforehand"), left, right, top,
              f"a point with its 95% interval and a verdict where a group has at least {_JUDGED} scored answers, "
              "else its count; on a band, every class of place together")
    width = right - left
    height = y - bottom
    ax = _canvas(fig, left, bottom, width, height)
    c1, c2, c3, a0, a1 = 1.06, 1.88, 1.94, 2.70, 4.00
    c_kn, c_mark = 4.47, 4.57
    x = _scale(a0, a1, 0.5, 1.0)
    pitch, gap = 0.087, 0.03
    head = height - 0.185
    for at, words, ha in ((c1, "relation,\norganism", "right"), (c2, "its place against\nthe old gene’s", "right"),
                          (c3, "judged by", "left"), (c_kn, "right of scored", "right"),
                          (c_mark, "verdict", "left")):
        _t(ax, at, head, words, color=style.SECONDARY, ha=ha, va="bottom")
    bar = float(src.values.values["contests.bar"].raw) if "contests.bar" in src.values.values else None
    if bar is not None:
        _t(ax, x(bar) - 0.03, head, f"threshold fixed beforehand, {D.percent(bar, 0)}", color=style.SECONDARY,
           ha="right", va="bottom")
    yy = head - 0.02
    first_row = None
    try:
        for kind, words, blocks in _GROUPS:
            yy -= 0.09
            D.statement(ax, kind, 0.09, yy, size=0.42)
            _t(ax, 0.2, yy, words, "label", va="center_baseline")
            for b, (block, contest, relation, organism, rows) in enumerate(blocks):
                table = src.table(_CONTEST.format(label=sources.LABEL, contest=contest, relation=relation),
                                  organism=organism, half="sealed")
                for k, (place, truth, cls, name) in enumerate(rows):
                    yy -= pitch + (0.006 if b == 0 and k == 0 else 0.0)
                    first_row = first_row if first_row is not None else yy + pitch / 2
                    if k == 0:
                        _t(ax, c1, yy, block, color=style.SECONDARY, ha="right", va="center_baseline")
                    _t(ax, c2, yy, place, ha="right", va="center_baseline", bold=cls == "pooled")
                    _t(ax, c3, yy, _TRUTH[truth], color=style.SECONDARY, va="center_baseline")
                    _groups_row(ax, src, x, yy, pitch, (c2 - 0.78, c_kn + 0.03), (a0, a1), (c_kn, c_mark),
                                table, contest, relation, organism, truth, cls, name)
                yy -= gap if b < len(blocks) - 1 else 0.0
            yy -= 0.01
        # under the groups: the human answers within one assembly that the sequence of the old gene judges
        by_kind = {(r["decided_by"], r["relation"], r["truth"]): r
                   for r in src.table(_BY_KIND, organism="homo_sapiens", half="sealed")}
        yy -= 0.105
        _t(ax, 0.2, yy, src.words(f"judged by the sequence, outside the {{aftn:{cells}holds}} groups: human, within "
                                  "one assembly"), "label", va="center_baseline")
        for decided, key, words in _SEQUENCE:
            row = by_kind[(decided, "same", "sequence")]
            yy -= pitch
            _t(ax, c2, yy, words, ha="right", va="center_baseline")
            _t(ax, c3, yy, _TRUTH["sequence"], color=style.SECONDARY, va="center_baseline")
            ax.add_patch(Rectangle((a0, yy - 0.022), a1 - a0, 0.044, facecolor=style.LANE, edgecolor="none",
                                   zorder=1))
            _interval(ax, [x(max(float(row["lineage_low"]), 0.5)), x(float(row["lineage_high"]))], yy)
            D.mark(ax, x(float(row["share"])), yy, "idtrack", True, 3.0)
            _t(ax, c_kn, yy, src.words("{valk:" + key + "} of {valn:" + key + "}", bare=""), ha="right",
               va="center_baseline")
    except (sources.Awaited, IndexError, KeyError) as e:
        D.awaiting(ax, getattr(e, "what", str(e)), frame=False)
        return
    foot = yy - pitch / 2 - 0.012
    if bar is not None:
        bx = x(bar)
        ax.plot([bx, bx], [foot, head + 0.07], color=style.SECONDARY, linewidth=style.LINE, dashes=(2.0, 1.6),
                zorder=2)
    _axis(ax, a0, a1, foot, (0.5, 0.75, 1.0), ("50", "75", "100%"), lo=0.5, hi=1.0, broken=True)
    # what each verdict means, beside the axis
    ky = foot - 0.06
    for i, words in enumerate((f"{_VERDICT['holds']}: the interval’s lower end at the threshold or above",
                               f"{_VERDICT['short']}: the interval spans the threshold",
                               f"{_VERDICT['fails']}: the interval’s upper end under the threshold")):
        _t(ax, 0.06, ky - i * style.LEAD["small"], words, color=style.SECONDARY, va="center_baseline")


_TRUTH = {"committees": "the authority’s record", "molecules": "the recount", "sequence": "the sequence"}
"""The words of each standard (docs/experiments/contests.md): the nomenclature committee's record, the molecules of
one library counted again at both releases, or the sequence of the old gene."""
_VERDICT = {"holds": "meets it", "short": "inconclusive", "fails": "below it"}
"""A group's verdict at the threshold, by the word of the table of analyses made after the opening, in the sheet's
words: the lower end of its interval at the threshold or above; the interval spans it; its upper end under it."""
_JUDGED = V.SMALL
"""The judged answers a group needs for a verdict (the small rule of the paper's numbers, `values.SMALL`)."""


def _groups_row(ax, src: Sources, x, yy: float, pitch: float, band: tuple[float, float], axis: tuple[float, float],
                cols: tuple[float, float], table, contest: str, relation: str, organism: str, truth: str,
                cls: str, name: str | None) -> None:
    """One row of panel a: a group with its verdict, every class pooled, or a group under thirty judged answers."""
    a0, a1 = axis
    c_kn, c_mark = cols
    if cls == "pooled":
        ax.add_patch(Rectangle((band[0], yy - pitch / 2 + 0.004), band[1] - band[0], pitch - 0.008,
                               facecolor=style.BAND, edgecolor="none", zorder=0))
    ax.add_patch(Rectangle((a0, yy - 0.022), a1 - a0, 0.044, facecolor=style.LANE, edgecolor="none", zorder=1))
    if cls == "few":
        if name.startswith("after."):
            text = src.words("{aftk:" + name + "} of {aftn:" + name + "}, too few for a verdict")
        else:
            text = src.words("{valk:" + name + "} of {valn:" + name + "}, too few for a verdict",
                             bare="too few for a verdict")
        few = _t(ax, a0 + 0.04, yy, text, color=style.SECONDARY, va="center_baseline", z=4.5)
        few.set_bbox({"facecolor": style.LANE, "edgecolor": "none", "pad": 0.2})
        return
    if cls == "pooled":
        row = src.after(name)
        share, lo, hi = row.value, row.low, row.high
    else:
        name = f"after.contests.situations.{_SITUATION[contest]}.{relation}.{cls}.{organism}.{truth}"
        row = src.after(name)
        mine = [r for r in table if r["cls"] == cls and r["truth"] == truth]
        if len(mine) != 1:
            raise IndexError(f"{contest} {relation} {organism} {cls} {truth}: {len(mine)} rows")
        share, lo, hi = float(mine[0]["share"]), float(mine[0]["low"]), float(mine[0]["high"])
    _interval(ax, [x(max(lo, 0.5)), x(hi)], yy)
    D.mark(ax, x(share), yy, "idtrack", True, 3.0)
    _t(ax, c_kn, yy, src.words("{aftk:" + name + "} of {aftn:" + name + "}"), ha="right", va="center_baseline",
       bold=cls == "pooled")
    if cls != "pooled":
        how = str(row.value)
        _t(ax, c_mark, yy, _VERDICT[how], va="center_baseline", color=style.INK)


# ---- b: Ensembl's transcript events walked plainly, and what the call does on the same ids ---------------------


def _walked(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """The human retired ids, across a change of assembly, that the gene history leaves without a successor and for
    which a plain walk of Ensembl's transcript events names one: what the walk names (left column; its successors that
    include the old sequence's gene count together, alone or in a tie, the instrument's verdict `same`), whether the
    call answers them or is silent (middle) and what its answers are (right), as ribbons between three stacks. The title
    counts the call's answers first: how many of the ids it answers, and of them those exactly the old sequence's gene
    and those on another gene."""
    y = _head(fig, "b", src.words(
        f"IDTrack answers {{aftk:{_T2}walk_idtrack_answers{_H}}} of {{aftn:{_T2}walk_idtrack_answers{_H}}} human IDs "
        "that only Ensembl’s transcript events carry on, naming exactly the old sequence’s gene for "
        f"{{aftk:{_T2}idtrack_answered_exact{_H}}} and another gene for {{aftk:{_T2}idtrack_answered_elsewhere{_H}}}"),
        left, right, top,
        "human IDs retired across a change of assembly for which the gene history records no successor and "
        "Ensembl’s transcript events name one")
    width, height = right - left, y - bottom - 0.02
    ax = _canvas(fig, left, bottom, width, height)
    n = {k: _row(src, f"{_T2}{k}{_H}") for k in (
        "walk_right", "walk_part", "walk_touch", "walk_elsewhere", "walk_no_gene", "walk_idtrack_answers",
        "walk_on_answered_right", "walk_on_answered_part", "walk_on_answered_touch", "walk_on_answered_elsewhere",
        "walk_on_answered_no_gene", "idtrack_silent_walk_right", "idtrack_silent_walk_part",
        "idtrack_silent_walk_touch", "idtrack_silent_walk_elsewhere", "idtrack_silent_walk_no_gene",
        "idtrack_answered_exact", "idtrack_answered_tie", "idtrack_answered_copy", "idtrack_answered_part",
        "idtrack_answered_touch", "idtrack_answered_elsewhere", "idtrack_answered_no_gene")}
    if any(v is None for v in n.values()):
        D.awaiting(ax, "the table of analyses made after the opening, row 5.8", frame=False)
        return
    k = {name: int(round(r.k)) for name, r in n.items()}
    total = int(round(n["walk_right"].n))
    xl, xm, xr, bw = 0.98, 1.60, 2.14, 0.07
    top_y, gap = height - 0.21, 0.03
    unit = (top_y - 0.02 - 3 * gap) / total
    for at, words in ((xl, "the plain walk\nnames"), (xm, "IDTrack"), (xr, "IDTrack\nnames")):
        _t(ax, at + bw / 2, height - 0.02, words, color=style.SECONDARY, ha="center", va="top")

    def stack(parts, x0, start, gaps=True):
        spans, at = {}, start
        for key, count in parts:
            spans[key] = (at - count * unit, at)
            at -= count * unit + (gap if gaps else 0.0)
        return spans

    walk = (("right", k["walk_right"]), ("part", k["walk_part"] + k["walk_touch"]),
            ("elsewhere", k["walk_elsewhere"]), ("no_gene", k["walk_no_gene"]))
    left_spans = stack(walk, xl, top_y)
    middle = (("answered", k["walk_idtrack_answers"]), ("silent", total - k["walk_idtrack_answers"]))
    mid_spans = stack(middle, xm, top_y - 0.5 * gap)
    # ribbons from each of the walk's outcomes to the call's answers and silence, in the order of the stacks
    to = {"answered": {"right": k["walk_on_answered_right"],
                       "part": k["walk_on_answered_part"] + k["walk_on_answered_touch"],
                       "elsewhere": k["walk_on_answered_elsewhere"], "no_gene": k["walk_on_answered_no_gene"]},
          "silent": {"right": k["idtrack_silent_walk_right"],
                     "part": k["idtrack_silent_walk_part"] + k["idtrack_silent_walk_touch"],
                     "elsewhere": k["idtrack_silent_walk_elsewhere"], "no_gene": k["idtrack_silent_walk_no_gene"]}}
    for side in ("answered", "silent"):
        if sum(to[side].values()) != dict(middle)[side]:
            raise ValueError(f"the ribbons into {side} do not add up")
    out_at = {key: span[1] for key, span in left_spans.items()}
    in_at = {key: span[1] for key, span in mid_spans.items()}
    for key, _ in walk:
        for side in ("answered", "silent"):
            c = to[side][key] * unit
            if c <= 0:
                continue
            strong = (key, side) in (("right", "silent"), ("no_gene", "silent"))
            _flow(ax, xl + bw, out_at[key], out_at[key] - c, xm, in_at[side], in_at[side] - c,
                  color=style.SPINES[1] if strong else style.LANE)
            out_at[key] -= c
            in_at[side] -= c
    for key, how in (("right", "ink"), ("part", "part"), ("elsewhere", "another"), ("no_gene", "nogene")):
        _box(ax, xl, *left_spans[key], bw, how)
    for key, how in (("answered", "answered"), ("silent", "silent")):
        _box(ax, xm, *mid_spans[key], bw, how)
    answers = (("exact", k["idtrack_answered_exact"], "ink"), ("tie", k["idtrack_answered_tie"], "tie"),
               ("copy", k["idtrack_answered_copy"], "copy"),
               ("part", k["idtrack_answered_part"] + k["idtrack_answered_touch"], "part"),
               ("elsewhere", k["idtrack_answered_elsewhere"], "another"),
               ("no_gene", k["idtrack_answered_no_gene"], "nogene"))
    a0, a1 = mid_spans["answered"]
    right_spans = stack([(key, c) for key, c, _ in answers], xr, a1 + 0.0, gaps=False)
    _flow(ax, xm + bw, a1, a0, xr, a1, a0)
    for key, _, how in answers:
        _box(ax, xr, *right_spans[key], bw, how)
    # the words of each part, with its count from the table of analyses made after the opening
    lead = style.LEAD["small"]
    rows = {"right": f"the gene or a tie with it  {{aftk:{_T2}walk_right{_H}}}",
            "part": f"part of it {{aftk:{_T2}walk_part{_H}}}, touching {{aftk:{_T2}walk_touch{_H}}}",
            "elsewhere": f"another gene  {{aftk:{_T2}walk_elsewhere{_H}}}",
            "no_gene": f"a gene where the old\nsequence lies in none  {{aftk:{_T2}walk_no_gene{_H}}}"}
    for key, words in rows.items():
        a, b = left_spans[key]
        lines = src.words(words).split("\n")
        mid = (a + b) / 2 + (len(lines) - 1) * lead / 2
        for i, line in enumerate(lines):
            _t(ax, xl - 0.03, mid - i * lead, line, ha="right")
    a, b = mid_spans["answered"]
    _t(ax, xm + bw / 2, b + 0.012, src.words(f"answers {{aftk:{_T2}walk_idtrack_answers{_H}}}"), ha="center",
       va="bottom", bold=True)
    a, b = mid_spans["silent"]
    _t(ax, xm + bw + 0.04, (a + b) / 2 + style.LEAD["small"] / 2, "no answer", bold=True)
    _t(ax, xm + bw + 0.04, (a + b) / 2 - style.LEAD["small"] / 2,
       src.words(f"{{aftn:{_T2}idtrack_silent_walk_right{_H}}}"), bold=True)
    # what the silence leaves: the ids the walk reads right, and those whose sequence lies in no gene
    s0, s1 = mid_spans["silent"]
    unit_s = (s1 - s0) / max(1, dict(middle)["silent"])
    r = k["idtrack_silent_walk_right"] * unit_s
    _t(ax, xm - 0.03, s1 - r / 2, src.words(f"the gene {{aftk:{_T2}idtrack_silent_walk_right{_H}}}"),
       color=style.SECONDARY, ha="right")
    ng = k["idtrack_silent_walk_no_gene"] * unit_s
    _t(ax, xm - 0.03, s0 + ng / 2, src.words(f"no gene {{aftk:{_T2}idtrack_silent_walk_no_gene{_H}}}"),
       color=style.SECONDARY, ha="right")
    # and between them the rest, which the walk reads to another gene, to part of the gene or touching it: one word
    # (the legend gives the three counts), short enough to clear the words of the walk's own column
    _t(ax, xm - 0.03, (s1 - r + s0 + ng) / 2, "other", color=style.SECONDARY, ha="right")
    labels = (("exact", f"exactly the gene  {{aftk:{_T2}idtrack_answered_exact{_H}}}"),
              ("tie", f"a tie that includes it  {{aftk:{_T2}idtrack_answered_tie{_H}}}"),
              ("copy", f"one of equal copies  {{aftk:{_T2}idtrack_answered_copy{_H}}}"),
              ("part", f"part of it {{aftk:{_T2}idtrack_answered_part{_H}}}, touching "
                       f"{{aftk:{_T2}idtrack_answered_touch{_H}}}"),
              ("elsewhere", f"another gene  {{aftk:{_T2}idtrack_answered_elsewhere{_H}}}"),
              ("no_gene", f"a gene where none lies  {{aftk:{_T2}idtrack_answered_no_gene{_H}}}"))
    centres = [(sum(right_spans[key]) / 2) for key, _ in labels]
    placed = D.apart(centres, lead)
    for (key, words), want, at in zip(labels, centres, placed):
        _t(ax, xr + bw + 0.06, at, src.words(words))
        if abs(at - want) > 0.004:
            ax.plot([xr + bw + 0.005, xr + bw + 0.05], [want, at], color=style.MUTED, linewidth=0.4, zorder=3)


# ---- c: on the same ids, the share right where the sequence names one gene ---------------------------------------


def _judged(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """On the ids of panel b judged where the sequence names one gene (a tie of k genes that holds it counting
    1/k): the plain walk of Ensembl's transcript events and the call, on every id, on those the call answers, on
    its answers decided by the successor by transcripts and on its answers equal to the walk's. The panel of
    Figure 6c (`fig6_evidence.plain_walk`) with every block."""
    plain_walk(fig, src, left, right, top, bottom, letter="c", blocks=WALK_BLOCKS, silent=False,
               note="the IDs of b where the sequence names one gene", size=_NOTE, inset=0.05)


# ---- d: the release steps rebuilt from two gene sets -----------------------------------------------------------------


def _rebuilt(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """Every human release step: the retired gene ids of the primary assembly that the gene history carries on (solid
    blue, on a logarithmic axis), and beside it those of them that the rules of place and transcripts find again from
    the two releases' gene models alone (grey); the last ten steps, which the title counts, on a
    band."""
    y = _head(fig, "d", src.words(
        "rebuilt from the gene models of two releases alone, the recorded successor of {rebuild.rebuilt_found} of "
        "the {rebuild.rebuilt_recorded} IDs retired with one in the last 10 human steps is found again",
        bare="rebuilt from the gene models of two releases alone, the recorded successors of the IDs retired in the "
             "last 10 human steps are found again"), left, right, top,
        "each step: the retired human IDs the gene history carries on (blue; logarithmic axis) and "
        "those found again from the two releases’ gene models (gray)")
    width, height = right - left, y - bottom
    ax = blank(fig, left + 0.34, bottom + 0.27, width - 0.38, height - 0.27 - 0.17)
    try:
        steps = src.table(_STEPS.format(organism="homo_sapiens"), fold="both")
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    first = min(int(r["old_release"]) for r in steps)
    top_count = max(int(r["primary_ids_with_tier1"]) for r in steps)
    ceiling = math.log10(10 ** math.ceil(math.log10(top_count)))
    ax.set_ylim(-0.12, ceiling + 0.25)
    scale = D.ground(ax, first, TARGET, y=-0.12, organism="homo_sapiens", labels="fives", top=ceiling + 0.12)
    lo, hi = scale.between(TARGET - 9) - 0.5, scale.x(TARGET) + 0.5
    ax.add_patch(Rectangle((lo, -0.12), hi - lo, ceiling + 0.12, facecolor=style.BAND, edgecolor="none", zorder=0))
    ax.annotate("the last 10 steps", ((lo + hi) / 2, ceiling + 0.12), xytext=(0, 1.0), textcoords="offset points",
                ha="center", va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY,
                annotation_clip=False)
    for v in range(0, int(ceiling) + 1):
        ax.plot([scale.span[0], scale.span[1]], [v, v], color=style.HAIRLINE, linewidth=0.3, zorder=0)
        ax.annotate(D.count(10 ** v), (scale.span[0], v), xytext=(-2.5, 0), textcoords="offset points", ha="right",
                    va="center", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
    for r in steps:
        n, found = int(r["primary_ids_with_tier1"]), int(r["primary_ids_found"])
        if n <= 0:
            continue
        xc, w = scale.between(int(r["new_release"])), 0.36
        h = math.log10(n) if n > 1 else 0.06
        ax.add_patch(Rectangle((xc - w, 0), w, h, facecolor=style.HISTORY, edgecolor="none", zorder=3))
        if found:
            hf = math.log10(found) if found > 1 else 0.06
            ax.add_patch(Rectangle((xc, 0), w, hf, facecolor=style.SECONDARY, edgecolor="none", zorder=3))
    ax.annotate("IDs", (scale.span[0], ceiling + 0.12), xytext=(-2.5, 1.0), textcoords="offset points", ha="right",
                va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)


# ---- e: the events of transcripts and translations walked plainly, as a rule of the rebuild, by organism -----


def _walk(ax, x: float, y: float, length: float) -> None:
    """A bar of Ensembl's events of transcripts and translations walked plainly: the record's mid tint
    (`draw.walked`)."""
    D.walked(ax, x, y - 0.03, length, 0.06)


def _second_tier(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """Ensembl's events of transcripts and translations walked plainly to every gene they reach, scored as a rule of
    the rebuild (its rule `record_tier2`), within one assembly, by organism: the share of retired IDs without a
    successor in the gene history that the walk gives one, and the share of IDs with one for which it reaches a
    successor of the gene history (both in the record's mid tint, `draw.walked`), each value past the end of its
    track. It is the plain walk of the record, not IDTrack's successor by transcripts."""
    y = _head(fig, "e", src.words(
        "where the gene history records no successor, walking the events of transcripts and translations names one "
        "for {rebuild.tier2_human_share} of human IDs",
        bare="where the gene history records no successor, the events of transcripts and translations walked "
             "plainly: human IDs given one"),
        left, right, top,
        "retired gene IDs within one assembly, walked plainly")
    width, height = right - left, y - bottom
    ax = _canvas(fig, left, bottom, width, height)
    rows = []
    try:
        for words, organism in _REBUILT:
            r = src.table(_OUTCOMES.format(organism=organism), stratum="primary_within", rule="record_tier2",
                          fold="both")[0]
            rows.append((words, organism, float(r["proposes"]), float(r["recorded_found"])))
    except (sources.Awaited, IndexError) as e:
        D.awaiting(ax, getattr(e, "what", str(e)), frame=False)
        return
    label_r, b0, b1, p0, p1 = 0.40, 0.44, 0.94, 1.18, 1.66
    xb = _scale(b0, b1, 0.0, 0.3)
    xp = _scale(p0, p1, 0.0, 1.0)
    head = height - 0.03
    lines = 0
    for at, text in ((b0, "no successor in the\ngene history:\ngiven one"),
                     (p0, "a successor in the\ngene history:\nnames one of them")):
        lines = max(lines, text.count("\n") + 1)
        _t(ax, at, head, text, color=style.SECONDARY, va="top")
    yy = head - lines * style.LEAD["small"] - 0.02
    pitch = min(0.22, (yy - 0.2) / len(rows))
    for words, organism, proposes, agree in rows:
        yy -= pitch
        _t(ax, label_r, yy, words, "label", ha="right", va="center_baseline")
        ax.add_patch(Rectangle((b0, yy - 0.03), b1 - b0, 0.06, facecolor=style.LANE, edgecolor="none", zorder=1))
        _walk(ax, b0, yy, xb(proposes) - b0)
        ax.add_patch(Rectangle((p0, yy - 0.03), p1 - p0, 0.06, facecolor=style.LANE, edgecolor="none", zorder=1))
        _walk(ax, p0, yy, xp(agree) - p0)
        if organism == "homo_sapiens":
            _t(ax, b1 + 0.03, yy, src.words("{rebuild.tier2_human_share}", bare=""))
            _t(ax, p1 + 0.03, yy, src.words("{rebuild.tier2_agree_share}", bare=""))
        else:  # the other organisms' shares as the rebuild's table gives them (no stated key holds them)
            _t(ax, b1 + 0.03, yy, D.percent(proposes, 0))
            _t(ax, p1 + 0.03, yy, D.percent(agree, 1))
    foot = yy - 0.06
    _axis(ax, b0, b1, foot, (0.0, 0.1, 0.2, 0.3), ("0", "10", "20", "30%"), lo=0.0, hi=0.3)
    _axis(ax, p0, p1, foot, (0.0, 0.5, 1.0), ("0", "50", "100%"), lo=0.0, hi=1.0)


# ---- the sheet ------------------------------------------------------------------------------------------------------


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    m = style.MARGIN + 0.015  # no glyph within 0.04 in of the trim
    _groups(fig, src, left=m, right=_W - m, top=HEIGHT - 0.045, bottom=3.5)
    _walked(fig, src, left=m, right=3.12, top=3.42, bottom=1.75)
    _judged(fig, src, left=3.20, right=_W - m, top=3.42, bottom=1.51)
    _rebuilt(fig, src, left=m, right=3.12, top=1.67, bottom=0.04)
    _second_tier(fig, src, left=3.20, right=_W - m, top=1.39, bottom=0.04)
    return fig
