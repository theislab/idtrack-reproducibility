"""Extended Data Figure 9: the evidence group by group. What Figure 6g summarizes, drawn whole: every group of the
held-out answers that the call gives in the two situations it answers where Ensembl's record is silent, each with
the truth that judges it and its verdict at the bar fixed beforehand; Ensembl's record of transcripts walked plainly
beside the call on the same retired ids; and the record rebuilt from the gene models of two releases.

- a, the situations the call answers, group by group: the holder of the gene's transcripts where the record is
  silent and the identical place where the record ends, by relation of the assemblies, organism, class of the
  holder's place and truth; a point with its Wilson interval and the verdict at the bar for every group of thirty
  judged answers, its count for a smaller one, every class of place pooled on a band (`_groups`);
- b, the human retired ids that only the record of transcripts carries on across a change of assembly: what the
  plain walk of that record names, whether the call answers or stays silent, and what its answers are (`_walked`);
- c, on the same ids, the share right where the sequence names one gene: the plain walk beside the call (`_judged`);
- d, every human release step rebuilt from the gene models of its two releases, against the successions the gene's
  own record names (`_rebuilt`);
- e, the record of transcripts scored as a rule of the rebuild, by organism (`_second_tier`).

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
from idtrack_reproducibility.paper.figures import blank, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources
from idtrack_reproducibility.target import TARGET

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "draw"]

HEIGHT = 6.62
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 5
"""The number of lettered panels (a to e)."""
HEADLINE = ("The evidence group by group: the situations the call answers with their counts and verdicts, the record "
            "of transcripts walked plainly beside the call, the record rebuilt from two gene sets.")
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


def _verdict(ax, x: float, y: float, size: float, how: str) -> None:
    """The mark of a group's verdict at the bar, as Figure 6g draws it: "holds" a filled square in ink, "short" an
    open one, "fails" a square in the hue of another gene."""
    h = size / 2
    face = {"holds": style.INK, "short": style.PAPER, "fails": style.HARM}[how]
    ax.add_patch(Rectangle((x - h, y - h), size, size, facecolor=face,
                           edgecolor=style.INK if how == "short" else face, linewidth=0.5, zorder=4))


def _box(ax, x: float, y0: float, y1: float, width: float, how: str, says: str = "") -> None:
    """One part of a stacked column from y0 to y1: "record" solid blue (an answer of Ensembl's record that holds the
    gene), "record_part" the tint of the record with its edge (an answer of the record that holds part of it),
    "ink" (the call's answer that is exactly the gene), "tie" (half filled: a tie that holds it), "copy" the lane's
    grey, "part" the muted grey, "another" orange (another gene), "nogene" an open box with an orange edge (a gene
    named where the old sequence lies in no gene), "answered" an open box in ink, "silent" a dashed open box (no
    answer)."""
    if y1 - y0 <= 0:
        return
    kw = {"record": {"facecolor": style.HISTORY, "edgecolor": "none"},
          "record_part": {"facecolor": style.ground("record"), "edgecolor": style.HISTORY, "linewidth": 0.5},
          "ink": {"facecolor": style.INK, "edgecolor": "none"},
          "tie": {"facecolor": style.PAPER, "edgecolor": style.INK, "linewidth": 0.5},
          "copy": {"facecolor": style.LANE, "edgecolor": "none"},
          "part": {"facecolor": style.MUTED, "edgecolor": "none"},
          "another": {"facecolor": style.HARM, "edgecolor": "none"},
          "nogene": {"facecolor": style.PAPER, "edgecolor": style.HARM, "linewidth": 0.7},
          "answered": {"facecolor": style.PAPER, "edgecolor": style.INK, "linewidth": 0.6},
          "silent": {"facecolor": style.PAPER, "edgecolor": style.INK, "linewidth": 0.6,
                     "linestyle": (0, (1.6, 1.1))}}[how]
    patch = Rectangle((x, y0), width, y1 - y0, zorder=4, **kw)
    if how == "record_part":
        patch.set_gid(f"ground:record:{says}")
    ax.add_patch(patch)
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


# ---- a: the situations the call answers, group by group --------------------------------------------------------


_GROUPS = (
    ("content", "the holder of the gene’s transcripts, where the record is silent", (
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
    ("place", "the identical place, where the record ends", (
        ("through a change, human", "identical_place", "chain", "homo_sapiens", (
            ("identical place", "committees", "place_where_record_silent", None),)),
        ("through a change, mouse", "identical_place", "chain", "mus_musculus", (
            ("identical place", "committees", "place_where_record_silent", None),)),
        ("within one assembly, human", "identical_place", "same", "homo_sapiens", (
            ("identical place", "committees", "few", "fig4.situations.ends.same"),)))))
"""Panel a's rows: per situation (the statement that decides it, its words), per relation of the assemblies and
organism (the words, the contest, its relation, the organism), each row: the class of the holder's place in words,
the truth, and either the class of the contest's table (a group with its verdict at the bar), "pooled" with the row
of the table of analyses made after the opening that pools the classes, or "few" with the row or the stated key that
counts a group under thirty judged answers. The class where the holder lies apart from the old gene's place, which
the call does not answer by the holder, is left out; so are the groups judged by the molecules under thirty judged
answers, which neither list counts."""
_SITUATION = {"content_where_record_silent": "content", "identical_place": "ends"}
"""The word of each contest in the names of the rows of the table of analyses made after the opening (row 5.6)."""


def _groups(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """Every group of the held-out answers the call gives in the two situations it answers where the record is
    silent (the holder of the gene's transcripts; the identical place), by relation, organism, class of place and
    truth: a point with its Wilson interval on an axis from 50 % with the bar fixed beforehand, the answers right of
    those judged, and the verdict at the bar (a group of thirty judged answers); a smaller group as its count; every
    class of place pooled on a band."""
    cells = "after.contests.situations_cells_"
    y = _head(fig, "a", src.words(
        f"in the two situations the call answers where the record is silent, {{aftk:{cells}holds}} of the "
        f"{{aftn:{cells}holds}} groups of answers hold at the bar fixed beforehand, {{aftk:{cells}short}} fall short "
        f"of it and {{aftk:{cells}fails}} fails",
        bare="the two situations the call answers where the record is silent, group by group, against the bar "
             "fixed beforehand"), left, right, top,
              "held-out answers of human and mouse; a row is one class of the holder’s place judged by one truth; a "
              "point with its Wilson 95% interval and a verdict where the group has thirty judged answers, else its "
              "count alone; on a band, every class of place together; where the holder lies apart from the old "
              "gene’s place the call does not answer by it, so that class is not drawn; analysis after the held-out "
              "half was opened (Supplementary Table 3)")
    width = right - left
    height = y - bottom
    ax = _canvas(fig, left, bottom, width, height)
    c1, c2, c3, a0, a1 = 1.06, 1.88, 1.94, 2.70, 4.00
    c_kn, c_mark = 4.47, 4.57
    x = _scale(a0, a1, 0.5, 1.0)
    pitch, gap = 0.074, 0.028
    head = height - 0.185
    for at, words, ha in ((c1, "relation,\norganism", "right"), (c2, "its place against\nthe old gene’s", "right"),
                          (c3, "judged by", "left"), (c_kn, "right of judged", "right"),
                          (c_mark - 0.03, "at the bar", "left")):
        _t(ax, at, head, words, color=style.SECONDARY, ha=ha, va="bottom")
    bar = float(src.values.values["contests.bar"].raw) if "contests.bar" in src.values.values else None
    if bar is not None:
        _t(ax, x(bar) - 0.03, head, src.words("the bar fixed beforehand, {contests.bar}", bare="the bar"),
           color=style.SECONDARY, ha="right", va="bottom")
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
    except (sources.Awaited, IndexError, KeyError) as e:
        D.awaiting(ax, getattr(e, "what", str(e)), frame=False)
        return
    foot = yy - pitch / 2 - 0.012
    if bar is not None:
        bx = x(bar)
        ax.plot([bx, bx], [foot, head + 0.07], color=style.SECONDARY, linewidth=style.LINE, dashes=(2.0, 1.6),
                zorder=2)
    _axis(ax, a0, a1, foot, (0.5, 0.75, 1.0), ("50", "75", "100%"), lo=0.5, hi=1.0, broken=True)
    # the key of the verdicts, beside the axis
    ky = foot - 0.06
    for i, (how, words) in enumerate((("holds", "holds: the interval’s lower end at the bar or above"),
                                      ("short", "short of it: the interval spans the bar"),
                                      ("fails", "fails: the interval’s upper end under the bar"))):
        _verdict(ax, 0.06, ky - i * style.LEAD["small"], 0.046, how)
        _t(ax, 0.11, ky - i * style.LEAD["small"], words, color=style.SECONDARY, va="center_baseline")


_TRUTH = {"committees": "the committee’s record", "molecules": "recounting"}
"""The words of each truth (docs/experiments/contests.md): the nomenclature committee's record, or the molecules of
one library counted again at both releases."""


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
        _verdict(ax, c_mark + 0.025, yy, 0.046, how)
        _t(ax, c_mark + 0.07, yy, {"holds": "holds", "short": "short of it", "fails": "fails"}[how],
           va="center_baseline", color=style.HARM if how == "fails" else style.INK)


# ---- b: the record of transcripts walked plainly, and what the call does on the same ids ------------------------


def _walked(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """The human retired ids, across a change of assembly, that the gene's own record leaves without a successor and
    for which a walk of the record of transcripts names one: what the walk names (left column), whether the call
    answers them or is silent (middle) and what its answers are (right), as ribbons between three stacks."""
    y = _head(fig, "b", src.words(
        "walked plainly, Ensembl’s record of transcripts names the gene of the old sequence for "
        f"{{aftk:{_T2}walk_right{_H}}} of {{aftn:{_T2}walk_right{_H}}} human ids; one call answers "
        f"{{aftk:{_T2}walk_idtrack_answers{_H}}} of them"), left, right, top,
        "retired human gene ids across a change of assembly that the gene’s own record leaves without a successor "
        "and that its record of transcripts carries on; both halves; truth: the old gene’s transcripts aligned to "
        "today’s genome; analysis after the held-out half was opened (Supplementary Table 3)")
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
    for at, words in ((xl, "the record walked\nnames"), (xm, "one call"), (xr, "the call\nnames")):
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
    for key, how, says in (("right", "record", ""), ("part", "record_part", "part of the gene"),
                           ("elsewhere", "another", ""), ("no_gene", "nogene", "")):
        _box(ax, xl, *left_spans[key], bw, how, says)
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
    rows = {"right": f"the gene  {{aftk:{_T2}walk_right{_H}}}",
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
    _t(ax, xm + bw + 0.04, (a + b) / 2 + style.LEAD["small"] / 2,
       src.words(f"silent {{aftn:{_T2}idtrack_silent_walk_right{_H}}}"), bold=True)
    _t(ax, xm + bw + 0.04, (a + b) / 2 - style.LEAD["small"] / 2, "no answer", color=style.SECONDARY)
    # what the silence leaves: the ids the walk reads right, and those whose sequence lies in no gene
    s0, s1 = mid_spans["silent"]
    unit_s = (s1 - s0) / max(1, dict(middle)["silent"])
    r = k["idtrack_silent_walk_right"] * unit_s
    _t(ax, xm - 0.03, s1 - r / 2, src.words(f"the gene {{aftk:{_T2}idtrack_silent_walk_right{_H}}}"),
       color=style.SECONDARY, ha="right")
    ng = k["idtrack_silent_walk_no_gene"] * unit_s
    _t(ax, xm - 0.03, s0 + ng / 2, src.words(f"no gene {{aftk:{_T2}idtrack_silent_walk_no_gene{_H}}}"),
       color=style.SECONDARY, ha="right")
    labels = (("exact", f"exactly the gene  {{aftk:{_T2}idtrack_answered_exact{_H}}}"),
              ("tie", f"a tie holding it  {{aftk:{_T2}idtrack_answered_tie{_H}}}"),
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
    1/k): the plain walk of the record of transcripts and the call, on every id, on those the call answers, on its
    answers decided by the holder of the transcripts and on its answers equal to the walk's."""
    rule = "after.sequence.tier2_rule.both."
    y = _head(fig, "c", src.words(
        f"where the call answers, it is right for {{aft:{rule}answered_idtrack_right{_H}}}, the plain walk for "
        f"{{aft:{rule}answered_walk_right{_H}}}"), left, right, top,
        "the ids of b, judged where the sequence names one gene; a tie of k genes that holds it counts 1/k; Wilson "
        "95% intervals; analysis after the held-out half was opened (Supplementary Table 3)")
    width, height = right - left, y - bottom
    ax = _canvas(fig, left, bottom, width, height)
    rows = (("every id, answered or not", "lines", None), ("where the call answers", "answered", "answered"),
            ("where the holder decides its answer", "holder", "holder"),
            ("where its answer is the walk’s", "equal", "equal"))
    nums = {}
    for _, key, _ in rows:
        nums[key] = (_row(src, f"{rule}{key}_walk_right{_H}"), _row(src, f"{rule}{key}_idtrack_right{_H}")
                     if key != "lines" else None)
    if nums["lines"][0] is None:
        D.awaiting(ax, "the table of analyses made after the opening, row 5.8", frame=False)
        return
    a0, a1 = 0.05, width - 0.42
    c_val = width - 0.0
    x = _scale(a0, a1, 0.5, 1.0)
    lead = style.LEAD["small"]
    key_y = height - 0.04
    for i, (kind, words) in enumerate((("careful", "the record of transcripts walked"), ("idtrack", "one call"))):
        D.mark(ax, a0 + 0.03, key_y - i * lead, kind, True, 3.0)
        _t(ax, a0 + 0.08, key_y - i * lead, words, color=style.SECONDARY, va="center_baseline")
    head = key_y - lead - 0.04
    pitch = (head - 0.12) / len(rows)
    yy = head
    for words, key, _ in rows:
        walk, call = nums[key]
        _t(ax, a0, yy - 0.01, src.words(f"{words}, {{aftn:{rule}{key}_walk_right{_H}}} judged"), va="top",
           bold=key == "answered")
        lane = yy - 0.01 - lead - 0.07
        ax.add_patch(Rectangle((a0, lane - 0.07), a1 - a0, 0.14, facecolor=style.LANE, edgecolor="none", zorder=1))
        last = lane - 0.07
        for r, kind, dy in ((walk, "careful", 0.036), (call, "idtrack", -0.036)):
            if r is None:
                continue
            _interval(ax, [x(max(r.low, 0.5)), x(r.high)], lane + dy, style.ROUTE_GREY[kind])
            D.mark(ax, x(r.value), lane + dy, kind, True, 3.0)
            name = f"{rule}{key}_{'walk' if kind == 'careful' else 'idtrack'}_right{_H}"
            _t(ax, c_val, lane + dy, src.words("{aft:" + name + "}"), ha="right", va="center_baseline",
               bold=kind == "idtrack", color=style.INK if kind == "idtrack" else style.SECONDARY)
        yy -= pitch
    foot = last - 0.01
    _axis(ax, a0, a1, foot, (0.5, 0.75, 1.0), ("50", "75", "100%"), lo=0.5, hi=1.0, broken=True)


# ---- d: the release steps rebuilt from two gene sets -----------------------------------------------------------------


def _rebuilt(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """Every human release step: the retired gene ids of the primary assembly that the gene's own record carries on
    (a blue outline, on a logarithmic axis), and those of them that the rules of place and transcripts find again
    from the two releases' gene models alone (grey inside it); the last ten steps, which the title counts, on a
    band."""
    y = _head(fig, "d", src.words(
        "rebuilt from the gene models of two releases alone, {rebuild.rebuilt_found} of {rebuild.rebuilt_recorded} "
        "successions recorded in the last ten human steps are found again",
        bare="rebuilt from the gene models of two releases alone, the successions recorded in the last ten human "
             "steps are found again"), left, right, top,
        "each step: the retired human gene ids that the gene’s own record carries on (blue outline; a logarithmic "
        "axis) and those of them found again from the two releases’ gene models (gray); within one assembly "
        "Ensembl’s own mapping also reads the overlap of exons, so this agreement is not independent of place; "
        "both halves; the band: the last ten steps")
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
    ax.annotate("the last ten steps", ((lo + hi) / 2, ceiling + 0.12), xytext=(0, 1.0), textcoords="offset points",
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
        xc, w = scale.between(int(r["new_release"])), 0.62
        h = math.log10(n) if n > 1 else 0.06
        ax.add_patch(Rectangle((xc - w / 2, 0), w, h, facecolor=style.PAPER, edgecolor=style.HISTORY,
                               linewidth=0.6, zorder=3))
        if found:
            hf = math.log10(found) if found > 1 else 0.06
            ax.add_patch(Rectangle((xc - w / 2 + 0.14, 0), w - 0.28, hf, facecolor=style.SECONDARY,
                                   edgecolor="none", zorder=4))
    ax.annotate("ids", (scale.span[0], ceiling + 0.12), xytext=(-2.5, 1.0), textcoords="offset points", ha="right",
                va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)


# ---- e: the record of transcripts as a rule of the rebuild, by organism ---------------------------------------------


def _second_tier(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """The record of transcripts scored as a rule of the rebuild, within one assembly, by organism: the share of
    retired ids without a successor in the gene's own record that it gives one (a blue bar), and the share of ids
    with one for which it names a successor of the gene's own record (a point)."""
    y = _head(fig, "e", src.words(
        "the record of transcripts gives a successor to {rebuild.tier2_human_share} of the human ids the gene’s own "
        "record leaves without one",
        bare="the record of transcripts gives a successor to human ids the gene’s own record leaves without one"),
        left, right, top,
        "retired gene ids within one assembly, every step; both halves")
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
    label_r, b0, b1, p0, p1 = 0.40, 0.44, 0.98, 1.16, 1.70
    xb = _scale(b0, b1, 0.0, 0.3)
    xp = _scale(p0, p1, 0.0, 1.0)
    head = height - 0.03
    lines = 0
    for at, words in ((b0, "left without a successor by the gene’s own record: given one"),
                      (p0, "carried on by the gene’s own record: given one of its successors")):
        text = _wrap(fig, words, b1 - b0 + 0.06, "small")
        lines = max(lines, text.count("\n") + 1)
        _t(ax, at, head, text, color=style.SECONDARY, va="top")
    yy = head - lines * style.LEAD["small"] - 0.02
    pitch = min(0.15, (yy - 0.2) / len(rows))
    for words, organism, proposes, agree in rows:
        yy -= pitch
        _t(ax, label_r, yy, words, "label", ha="right", va="center_baseline")
        ax.add_patch(Rectangle((b0, yy - 0.03), b1 - b0, 0.06, facecolor=style.LANE, edgecolor="none", zorder=1))
        ax.add_patch(Rectangle((b0, yy - 0.03), xb(proposes) - b0, 0.06, facecolor=style.HISTORY, edgecolor="none",
                               zorder=3))
        ax.add_patch(Rectangle((p0, yy - 0.03), p1 - p0, 0.06, facecolor=style.LANE, edgecolor="none", zorder=1))
        ax.add_patch(Rectangle((p0, yy - 0.03), xp(agree) - p0, 0.06, facecolor=style.HISTORY, edgecolor="none",
                               zorder=3))
        if organism == "homo_sapiens":
            _t(ax, xb(proposes) + 0.03, yy, src.words("{rebuild.tier2_human_share}", bare=""))
            _t(ax, p1 + 0.03, yy, src.words("{rebuild.tier2_agree_share}", bare=""))
    foot = yy - 0.06
    _axis(ax, b0, b1, foot, (0.0, 0.1, 0.2, 0.3), ("0", "10", "20", "30%"), lo=0.0, hi=0.3)
    _axis(ax, p0, p1, foot, (0.0, 0.5, 1.0), ("0", "50", "100%"), lo=0.0, hi=1.0)


# ---- the sheet ------------------------------------------------------------------------------------------------------


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    m = style.MARGIN
    _groups(fig, src, left=m, right=_W - m, top=HEIGHT - 0.03, bottom=3.79)
    _walked(fig, src, left=m, right=3.12, top=3.72, bottom=1.94)
    _judged(fig, src, left=3.20, right=_W - m, top=3.72, bottom=1.94)
    _rebuilt(fig, src, left=m, right=3.12, top=1.86, bottom=0.02)
    _second_tier(fig, src, left=3.20, right=_W - m, top=1.86, bottom=0.02)
    return fig
