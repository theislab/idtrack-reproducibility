"""Extended Data Figure 7 of the paper: Ensembl's record judged by sequence in twelve organisms, and the controls of
the test that judges it. It carries what Figure 6d summarizes, what the sequence says of the replacements that
Ensembl's gene history names, and the organisms on which nothing was developed, next to the controls that decide
whether each is assessed.

- a, recorded successors that include the gene of the old sequence, by Ensembl's score of the link, across
  assemblies and within one, in every organism, the title's range over the organisms on which the rules were
  developed (`score`);
- b, the record's two tiers: what each names, the events of transcripts and translations walked plainly, and how
  often what they name is the gene of the old sequence (`tiers`);
- c, the criteria of the test: the retired ids with no recorded successor, and the controls' sensitivity and
  specificity for every pair of releases, with the least of each fixed beforehand, and the verdict on all of them
  (`controls`);
- d, the control that decided each organism whose controls did not pass (`missed`);
- e, where the record ends through a change of assembly that Ensembl's chain files join: the gene at the old gene's
  place compared with IDTrack, on held-out lineages (`chain`);
- f, where Ensembl's gene history names possible replacements, in the five organisms development read: how often
  they include the gene of the old sequence, and how often every one of them is that gene (`named`);
- g, the organisms on which nothing was developed: IDTrack's inferred answers judged by sequence under rules fixed
  beforehand, with the verdict of each (`further`).

Sources: the experiment `sequence` (docs/experiments/sequence.md: `item4_a_calibration.tsv`, `item4_b_tiers.tsv`,
`item4_controls.tsv`, `item4_gate0.tsv`, and the held-out `item4_c_chain_sealed.tsv` and
`item4_c_precision_sealed.tsv`), and the table of analyses made after the held-out half was opened
(`results/paper/after_opening.tsv`, part 5.5).
"""
from __future__ import annotations

import math
from pathlib import Path

from matplotlib.patches import Rectangle
from matplotlib.textpath import TextToPath

from idtrack_reproducibility.experiments.sequence.summary import GATES
from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper import values as V
from idtrack_reproducibility.paper.figures import blank, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources
from idtrack_reproducibility.paper.keys.record import ORGANISM_BAR, ORGANISM_JUDGED

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "chain", "controls", "draw", "further", "missed", "named", "score",
           "tiers"]

HEIGHT = 6.69
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
UNDER = HEIGHT - 0.44
"""Where the rows of panels a and b begin, under the taller of their headings."""
ROW1 = UNDER - 1.68
ROW2 = ROW1 - 0.01 - 1.80
ROW3 = ROW2 - 0.08 - 1.30
"""The heights (inches from the sheet's bottom) at which the first band of panels (a, b), the second (c) and the
third (d, e) end; the fourth (f, g) runs to the sheet's foot."""
SPLIT = 2.38
"""Where panel f ends; panel g begins a gutter to its right."""
PANELS = 7
"""The number of lettered panels (a to g)."""
HEADLINE = ("Ensembl's record judged by sequence in twelve organisms: by the score of the recorded link, the two tiers "
            "of the record, the test's controls, the chain through assemblies, the replacements the gene "
            "history names, the organisms on which nothing was developed.")
W = style.WIDTH
EDGE = 0.045
"""The least margin (in) of the sheet's ink on every side: a panel's letter and its last column stand this far in."""
PITCH = 0.094
"""The pitch (in) of the organisms' rows of panels a to c: at least 1.2 times the type of their names (`ORGANISM`)."""
ORGANISM = "note"
"""The size of an organism's name in a row."""
NOTE = "small"
"""The size of the panels' notes."""

SUMMARY = "results/experiments/sequence/products/full/summary_{label}/"
SEALED_SUMMARY = "results/experiments/sealed/sequence/products/full/summary_{label}/"
CALIBRATION = SUMMARY + "item4_a_calibration.tsv"
TIERS = SUMMARY + "item4_b_tiers.tsv"
CONTROLS = SUMMARY + "item4_controls.tsv"
GATE0 = SUMMARY + "item4_gate0.tsv"
CHAIN = SEALED_SUMMARY + "item4_c_chain_sealed.tsv"
PRECISION = SEALED_SUMMARY + "item4_c_precision_sealed.tsv"

DEVELOPED = (("human", "homo_sapiens"), ("mouse", "mus_musculus"), ("pig", "sus_scrofa"),
             ("rhesus", "macaca_mulatta"), ("cynomolgus", "macaca_fascicularis"))
"""The five organisms development read, in the paper's order, by the words their keys use."""
FURTHER = (("chimpanzee", "pan_troglodytes"), ("mouse lemur", "microcebus_murinus"), ("gorilla", "gorilla_gorilla"),
           ("rat", "rattus_norvegicus"), ("marmoset", "callithrix_jacchus"), ("rabbit", "oryctolagus_cuniculus"))
"""The six organisms on which nothing was developed, in the plan's order (panel g's)."""
APART = ("zebrafish", "danio_rerio")
"""Zebrafish, assessed separately: a row of its own under a rule."""
GROUPS = (DEVELOPED, FURTHER, (APART,))
HIGH, LOW = "0.9", "below_0.9"
"""The calibration's tenth of the highest scores and its pooled row of the tenths below it."""
NOT_ASSESSED = "not assessed"
"""An organism whose controls did not pass, or with too few scored answers: it is given no verdict."""
MEETS, BELOW = "meets it", "below it"
"""The verdict of an organism at the threshold fixed beforehand, in panel g's words: the lower end of its interval
at the threshold or above; its upper end under it."""
GROUP_WORDS = {"lncrna": "long non-coding RNA genes", "pseudogene": "pseudogenes", "small_rna": "small RNA genes",
               "protein_coding": "protein-coding genes", "ig_tr": "immunoglobulin and T-cell receptor segments",
               "other": "genes of other biotypes"}
"""The words of the experiment's biotype groups (docs/experiments/sequence.md, "The units")."""


# ---- private helpers: text measured and broken, a canvas in inches, bars, axes ----------------------------------------


def _width(fig, text: str, size: str, bold: bool = False) -> float:
    """The width in inches of one line of `text` as the sheet sets it: the larger of the vector and raster widths."""
    t = fig.text(0, 0, text, fontsize=style.SIZE[size], fontweight="bold" if bold else "normal")
    raster = t.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi
    font = t.get_fontproperties()
    t.remove()
    return max(raster, TextToPath().get_text_width_height_descent(text, font, ismath=False)[0] / 72)


def _wrap(fig, text: str, width: float, size: str, bold: bool = False) -> str:
    """`text` broken into lines no wider than `width` inches (greedy, at spaces)."""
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
    """A panel's heading with its title and note broken to the panel's width; returns the height under it."""
    room = min(right, W - EDGE) - left - 0.16 - 0.03
    y = D.heading(fig, letter, _wrap(fig, title, room, "title", True), left, top)
    if note:
        y = D.note(fig, _wrap(fig, note, room, NOTE), left + 0.16, y - 0.012, size=NOTE)
    return y


def _canvas(fig, left: float, bottom: float, width: float, height: float):
    """A blank axis whose data units are inches from its own lower left corner."""
    return blank(fig, left, bottom, width, height, xlim=(0, width), ylim=(0, height))


def _t(ax, x: float, y: float, text: str, size: str = "small", color: str = style.INK, ha: str = "left",
       va: str = "center", bold: bool = False, z: float = 6):
    return ax.text(x, y, text, fontsize=style.SIZE[size], color=color, ha=ha, va=va,
                   fontweight="bold" if bold else "normal", zorder=z, linespacing=1.12)


def _bar(ax, x: float, y: float, length: float, height: float, fill: str, z: float = 3, says: str = "") -> None:
    """A bar from (x, y - height / 2) to the right: "record" (solid blue), "walked" (the record's mid tint: Ensembl's
    events of transcripts and translations walked plainly, `draw.walked`), "second" (the tint of the record with a
    blue edge: IDTrack's successor by transcripts; `says` names it), "inferred" (hatched green on its tint), "grey" (a
    route that reads no history), "harm" (orange), "track" (an axis's pale track) or "ink"."""
    if length <= 0:
        return
    if fill == "walked":
        D.walked(ax, x, y - height / 2, length, height, z=z)
        return
    if fill == "second":
        D.successor(ax, x, y - height / 2, length, height, z=z).set_gid(
            f"ground:record:{says or 'the successor by transcripts'}")
        return
    kw = {"record": {"facecolor": style.HISTORY, "edgecolor": "none"},
          "inferred": {"facecolor": style.ground("inferred"), "edgecolor": style.EXTERNAL, "hatch": "//////",
                       "linewidth": 0.5},
          "grey": {"facecolor": style.MUTED, "edgecolor": "none"},
          "harm": {"facecolor": style.HARM, "edgecolor": "none"},
          "track": {"facecolor": style.LANE, "edgecolor": "none"},
          "ink": {"facecolor": style.INK, "edgecolor": "none"}}[fill]
    ax.add_patch(Rectangle((x, y - height / 2), length, height, zorder=z, **kw))


def _scale(x0: float, x1: float, lo: float = 0.0, hi: float = 1.0):
    return lambda v: x0 + (v - lo) / (hi - lo) * (x1 - x0)


def _log(x0: float, x1: float, lo: float, hi: float):
    return lambda v: x0 + (math.log10(v) - math.log10(lo)) / (math.log10(hi) - math.log10(lo)) * (x1 - x0)


def _axis(ax, x0: float, x1: float, y: float, ticks, labels, at=None) -> None:
    """A horizontal axis on a canvas: its rule from x0 to x1 at height y, ticks at `at(tick)` with their labels."""
    ax.plot([x0, x1], [y, y], color=style.SECONDARY, linewidth=style.LINE, zorder=4, solid_capstyle="butt")
    for v, text in zip(ticks, labels):
        x = at(v)
        ax.plot([x, x], [y, y - 0.022], color=style.SECONDARY, linewidth=style.LINE, zorder=4)
        _t(ax, x, y - 0.03, text, "small", style.SECONDARY, ha="center", va="top")


def _break(ax, x: float, y: float) -> None:
    """Two slanted strokes on an axis at x: the axis does not run on from there."""
    for dx in (-0.009, 0.009):
        ax.plot([x + dx - 0.008, x + dx + 0.008], [y - 0.017, y + 0.017], color=style.SECONDARY,
                linewidth=style.LINE, zorder=5)


def _whisker(ax, x0: float, x1: float, y: float, color: str = style.INK) -> None:
    ax.plot([x0, x1], [y, y], color=color, linewidth=style.LINE, zorder=5, solid_capstyle="butt")
    for x in (x0, x1):
        ax.plot([x, x], [y - 0.01, y + 0.01], color=color, linewidth=style.LINE, zorder=5)


def _dotted(ax, x0: float, x1: float, y: float) -> None:
    """A dotted track: a cell with too few lineages to draw a share."""
    ax.plot([x0, x1], [y, y], color=style.MUTED, linewidth=0.6, dashes=(0.6, 1.4), zorder=2)


def _bar_line(ax, x: float, y0: float, y1: float) -> None:
    """A criterion or a threshold fixed beforehand, as a dashed line."""
    ax.plot([x, x], [y0, y1], color=style.SECONDARY, linewidth=style.LINE, dashes=(2.0, 1.6), zorder=2)


def _tick(ax, x: float, y: float, height: float, color: str, width: float = 0.6, z: float = 5) -> None:
    ax.plot([x, x], [y - height / 2, y + height / 2], color=color, linewidth=width, zorder=z,
            solid_capstyle="butt")


def _check(ax, x: float, y: float) -> None:
    """The tick of a gate passed."""
    ax.plot([x, x + 0.02, x + 0.06], [y, y - 0.017, y + 0.02], color=style.INK, linewidth=0.7, zorder=5,
            solid_capstyle="round", solid_joinstyle="round")


def _listed(items) -> str:
    return items[0] if len(items) == 1 else ", ".join(items[:-1]) + " and " + items[-1]


def _pct(src: Sources, key: str) -> str:
    return src.words("{valc:" + key + "}%", bare="")


def _organism_rows(top: float, pitch: float, gap: float) -> list[tuple[str, str, float]]:
    """(word, organism, y) of the twelve organisms in their three groups, from `top` down, a gap between groups."""
    out, y = [], top
    for g, group in enumerate(GROUPS):
        if g:
            y -= gap
        for word, org in group:
            out.append((word, org, y - pitch / 2))
            y -= pitch
    return out


def _groups_ruled(ax, rows, pitch: float, gap: float, x0: float, x1: float) -> None:
    """A hairline between the three groups of organisms."""
    for k in (len(DEVELOPED), len(DEVELOPED) + len(FURTHER)):
        y = rows[k][2] + pitch / 2 + gap / 2
        ax.plot([x0, x1], [y, y], color=style.HAIRLINE, linewidth=style.LINE, zorder=1)


def _labels(ax, rows, x: float, bold=()) -> None:
    for word, org, y in rows:
        _t(ax, x, y, word, ORGANISM, ha="right", bold=org in bold)


# ---- a: by the score of the recorded link ------------------------------------------------------------------------------


def score(fig, src: Sources, left: float, right: float, top: float, bottom: float, under: float) -> None:
    """Retired ids with recorded links, by the highest score Ensembl gives one of their successors: the share whose
    successors include the gene of the old sequence, scored 0.9 or more (a thick blue bar) and below 0.9 (a thin blue
    bar under it), each with its interval over lineages, through a change of assembly and within one; a cell of fewer
    than thirty lineages is a dotted track; an organism with no such ids has no track, and one whose retired ids
    have recorded successors (the gene history's, panel b's table) but none scored by sequence says so. The title
    names the organisms its range is over, as panel b's does; the columns' heads are one line each, so that the rows
    stand level with panel b's under a title of as many lines."""
    try:
        rows = {(r["organism"], r["scope"], r["decile"]): r for r in src.table(CALIBRATION, scope=("across", "within"),
                                                                                decile=(HIGH, LOW))}
        recorded = {(r["organism"], r["scope"]): int(r["record_gene"])
                    for r in src.table(TIERS, scope=("across", "within"))}
    except sources.Awaited as e:
        D.heading(fig, "a", "recorded successors by Ensembl's score", left, top, f"awaiting: {e.what}")
        return
    high = {w: src.values.values[f"sequence.high_right_{w}"].raw for w, _ in DEVELOPED
            if f"sequence.high_right_{w}" in src.values.values}
    if len(high) == len(DEVELOPED):
        lo, hi = min(high, key=high.get), max(high, key=high.get)
        title = src.words(f"across assemblies, in the {len(DEVELOPED)} organisms on which the rules were developed, "
                          f"successors scored 0.9 or more include the old sequence’s gene for "
                          f"{{sequence.high_right_{lo}}} ({lo}) to {{sequence.high_right_{hi}}} ({hi}) of IDs")
    else:
        title = "recorded successors that include the gene of the old sequence, by Ensembl’s score of the link"
    _head(fig, "a", title, left, right, top)
    width, height = right - left, under - bottom  # the rows level with panel b's, under a title of as many lines
    ax = _canvas(fig, left, bottom, width, height)
    label, blocks = 0.66, ((0.72, 1.44, "across", "across assemblies"), (1.58, 2.30, "within", "within one assembly"))
    pitch, gap = PITCH, 0.035
    head = height - 0.09
    for x0, x1, _, words in blocks:
        _t(ax, (x0 + x1) / 2, head - 0.045, words, color=style.SECONDARY, ha="center", va="center_baseline")
    rows_ = _organism_rows(head - 0.1, pitch, gap)
    _labels(ax, rows_, label)
    _groups_ruled(ax, rows_, pitch, gap, 0.05, width - 0.05)
    for _, org, yy in rows_:
        for x0, x1, scope, _ in blocks:
            x = _scale(x0, x1)
            cells = [rows.get((org, scope, d)) for d in (HIGH, LOW)]
            if not any(c and int(c["ids"]) for c in cells):
                words = "none scored" if recorded.get((org, scope)) else "no such IDs"
                _t(ax, (x0 + x1) / 2, yy, words, color=style.SECONDARY, ha="center")
                continue
            for cell, dy, thick in ((cells[0], 0.011, 0.026), (cells[1], -0.017, 0.011)):
                if not cell or not int(cell["ids"]):
                    continue
                if int(cell["id_lineages"]) < V.SMALL:
                    _dotted(ax, x0, x1, yy + dy)
                    continue
                _bar(ax, x0, yy + dy, x1 - x0, thick + 0.006, "track", z=1)
                _bar(ax, x0, yy + dy, x(float(cell["include_exact"])) - x0, thick, "record")
                _whisker(ax, x(float(cell["include_lower"])), x(float(cell["include_upper"])), yy + dy)
    foot = rows_[-1][2] - pitch / 2 - 0.004
    for x0, x1, _, _ in blocks:
        _axis(ax, x0, x1, foot, (0, 0.5, 1), ("0", "50", "100%"), at=_scale(x0, x1))
    ky = foot - 0.15
    _bar(ax, 0.12, ky, 0.14, 0.026, "record")
    _t(ax, 0.30, ky, "scored 0.9 or more", color=style.SECONDARY)
    _bar(ax, 1.08, ky, 0.14, 0.011, "record")
    _t(ax, 1.26, ky, "below 0.9", color=style.SECONDARY)
    _dotted(ax, 1.72, 1.86, ky)
    _t(ax, 1.90, ky, f"under {V.SMALL} lineages", color=style.SECONDARY)


# ---- b: the two tiers of the record ----------------------------------------------------------------------------------


def tiers(fig, src: Sources, left: float, right: float, top: float, bottom: float, under: float) -> None:
    """Retired IDs across a change of assembly: the share for which Ensembl's gene history names a successor (solid
    blue), for which only Ensembl's events of transcripts and translations, walked plainly to every gene they reach,
    name one (the record's mid tint, `draw.walked`), and for which neither does (the pale track); next to it, judged
    by sequence, the share of those for which the walk names the gene of the old sequence, with its interval. The key
    stands on two lines under the axes."""
    try:
        rows = {r["organism"]: r for r in src.table(TIERS, scope="across")}
    except sources.Awaited as e:
        D.heading(fig, "b", D.TWO_TIERS, left, top, f"awaiting: {e.what}")
        return
    _head(fig, "b", src.words(
        f"across assemblies, in the {len(DEVELOPED)} organisms on which the rules were developed, a walk of the "
        "events of transcripts and translations gives {sequence.tier2_names_range_share} more IDs a successor, right "
        "for {sequence.tier2_right_range_share}",
        bare=f"{D.TWO_TIERS}, judged by sequence"), left, right, top)
    # the rows level with panel a's: the title takes a line more than a's, the columns' heads one line each
    width, height = right - left, under - bottom
    ax = _canvas(fig, left, bottom, width, height)
    label, s0, s1, j0, j1 = 0.66, 0.72, 1.40, 1.56, 2.38
    pitch, gap = PITCH, 0.035
    head = height - 0.09
    _t(ax, (s0 + s1) / 2, head - 0.045, "names a successor", color=style.SECONDARY, ha="center")
    _t(ax, (j0 + j1) / 2, head - 0.045, "the gene of the old sequence", color=style.SECONDARY, ha="center")
    rows_ = _organism_rows(head - 0.1, pitch, gap)
    _labels(ax, rows_, label)
    _groups_ruled(ax, rows_, pitch, gap, 0.05, width - 0.05)
    xs, xj = _scale(s0, s1), _scale(j0, j1)
    for _, org, yy in rows_:
        r = rows.get(org)
        if not r:
            continue
        n = int(r["retired"])
        gene, second = int(r["record_gene"]) / n, int(r["record_transcript_or_translation"]) / n
        _bar(ax, s0, yy, s1 - s0, 0.04, "track", z=1)
        _bar(ax, s0, yy, xs(gene) - s0, 0.04, "record")
        _bar(ax, xs(gene), yy, xs(gene + second) - xs(gene), 0.04, "walked")
        if int(r["second_tier_judged"] or 0) < V.SMALL:
            _dotted(ax, j0, j1, yy)
            continue
        _bar(ax, j0, yy, j1 - j0, 0.04, "track", z=1)
        _bar(ax, j0, yy, xj(float(r["second_tier_exact"])) - j0, 0.03, "walked")
        _whisker(ax, xj(float(r["second_tier_exact_lower"])), xj(float(r["second_tier_exact_upper"])), yy)
    foot = rows_[-1][2] - pitch / 2 - 0.004
    _axis(ax, s0, s1, foot, (0, 0.5, 1), ("0", "50", "100%"), at=xs)
    _axis(ax, j0, j1, foot, (0, 0.5, 1), ("0", "50", "100%"), at=xj)
    ky = foot - 0.15
    _bar(ax, 0.12, ky, 0.14, 0.03, "record")
    _t(ax, 0.30, ky, "Ensembl’s gene history", color=style.SECONDARY)
    ky -= style.LEAD["small"] + 0.01
    _bar(ax, 0.12, ky, 0.14, 0.03, "walked")
    _t(ax, 0.30, ky, "only the events of transcripts and translations, walked plainly", color=style.SECONDARY)


# ---- c: the test's gates and controls ----------------------------------------------------------------------------


def controls(fig, src: Sources, top: float, bottom: float) -> None:
    """The criteria, organism by organism: the retired ids with no recorded successor on a logarithmic axis with the
    least number fixed beforehand (gate 0 of the experiment's tables); the controls' sensitivity on their own gene and
    specificity against the hard negatives, one grey mark per pair of releases and the lowest in black, with the least
    of each fixed beforehand (gate 1); the lowest values and the verdict for the organisms on which nothing was
    developed, under the head "all criteria" (the three dashed lines). Each dashed line is named by its number, read
    from the experiment's constants (`GATES`). The stub of the sensitivity's axis at zero is drawn only for an organism
    with a control below the axis's first tick."""
    left, right = EDGE, W
    try:
        ctl = src.table(CONTROLS)
        gate0 = {r["organism"]: r for r in src.table(GATE0)}
    except sources.Awaited as e:
        D.heading(fig, "c", "the test’s controls", left, top, f"awaiting: {e.what}")
        return
    floor = GATES["gate0"]["retired_no_successor"]
    sens_bar, spec_bar = GATES["gate1"]["sens_same"], GATES["gate1"]["hard_spec_right"]
    by_org: dict[str, list[dict]] = {}
    for r in ctl:
        by_org.setdefault(r["organism"], []).append(r)
    lowest = {o: (min(float(r["sens_same"]) for r in rr), min(float(r["hard_spec_right"]) for r in rr))
              for o, rr in by_org.items()}
    passed = {o: int(gate0[o]["retired_no_successor"]) >= floor and lowest[o][0] >= sens_bar
              and lowest[o][1] >= spec_bar for o in lowest}
    every0 = all(int(r["retired_no_successor"]) >= floor for r in gate0.values())
    below = [w for w, o in FURTHER + (APART,) if lowest[o][0] < sens_bar]
    title = ((f"every organism has at least {D.count(floor)} retired IDs with no successor in either tier; "
              if every0 else "")
             + (f"the sensitivity of the test on its controls falls below {D.percent(sens_bar, 0)} in "
                f"{_listed(below)}" if below else "the test’s controls pass in every organism"))
    y = _head(fig, "c", title, left, right, top,
              "one grey mark per pair of releases, the lowest in black; dashed: the criteria, fixed beforehand")
    height = y - bottom
    ax = _canvas(fig, 0.0, bottom, W, height)
    label = 0.84
    g0, g1 = 0.92, 1.72
    z0, s0, s1, sv = 1.90, 2.04, 3.04, 3.36
    p0, p1, pv = 3.48, 4.02, 4.32
    cv = 4.42
    gx = _log(g0, g1, 1e2, 1e5)
    sx = _scale(s0, s1, 0.8, 1.0)
    px = _scale(p0, p1, 0.975, 1.0)
    pitch, gap = PITCH, 0.035
    head = height - 0.05
    _t(ax, (g0 + g1) / 2, head, "no successor in either tier", color=style.SECONDARY, ha="center")
    _t(ax, gx(floor), head - 0.09, f"at least {D.count(floor)}", color=style.SECONDARY, ha="center")
    _t(ax, sx(sens_bar), head - 0.09, f"at least {D.percent(sens_bar, 0)}", color=style.SECONDARY, ha="center")
    _t(ax, px(spec_bar) - 0.03, head - 0.09, f"at least {D.percent(spec_bar, 0)}", color=style.SECONDARY)
    _t(ax, (z0 + s1) / 2, head, "sensitivity: the control’s own gene", color=style.SECONDARY, ha="center")
    _t(ax, sv, head - 0.09, "lowest", color=style.SECONDARY, ha="right")
    _t(ax, (p0 + p1) / 2, head, "specificity: hard negatives", color=style.SECONDARY, ha="center")
    _t(ax, pv, head - 0.09, "lowest", color=style.SECONDARY, ha="right")
    _t(ax, cv, head, "all criteria", color=style.SECONDARY)
    rows_ = _organism_rows(head - 0.14, pitch, gap)
    judged = {o for _, o in FURTHER} | {APART[1]}
    _labels(ax, rows_, label)
    _groups_ruled(ax, rows_, pitch, gap, 0.16, W - 0.06)
    top_y, foot = rows_[0][2] + pitch / 2 + 0.01, rows_[-1][2] - pitch / 2 - 0.004
    _bar_line(ax, gx(floor), foot, top_y)
    _bar_line(ax, sx(sens_bar), foot, top_y)
    _bar_line(ax, px(spec_bar), foot, top_y)
    for _, org, yy in rows_:
        _bar(ax, g0, yy, g1 - g0, 0.036, "track", z=1)
        if any(float(r["sens_same"]) < 0.8 for r in by_org[org]):  # a control below the axis's first tick
            _bar(ax, z0 - 0.03, yy, 0.06, 0.036, "track", z=1)
        _bar(ax, s0, yy, s1 - s0, 0.036, "track", z=1)
        _bar(ax, p0, yy, p1 - p0, 0.036, "track", z=1)
        if org in gate0:
            _tick(ax, gx(int(gate0[org]["retired_no_successor"])), yy, 0.05, style.INK, 1.1)
        low_s, low_p = lowest[org]
        for r in by_org[org]:
            s, p = float(r["sens_same"]), float(r["hard_spec_right"])
            _tick(ax, sx(s) if s >= 0.8 else z0, yy, 0.032, style.MUTED, 0.6, z=4)
            _tick(ax, px(p), yy, 0.032, style.MUTED, 0.6, z=4)
        _tick(ax, sx(low_s) if low_s >= 0.8 else z0, yy, 0.05, style.INK, 1.1)
        _tick(ax, px(low_p), yy, 0.05, style.INK, 1.1)
        if org in judged:
            _t(ax, sv, yy, src.words("{organisms." + org + ".gate1_sensitivity}", bare=""), ha="right")
            # the specificity as a percentage, as the sensitivity beside it: the key's own number, to its places
            specificity = src.raw(f"organisms.{org}.gate1_specificity")
            _t(ax, pv, yy, "" if specificity is None else D.percent(float(specificity), 1), ha="right")
            if passed[org]:
                _check(ax, cv + 0.01, yy)
                _t(ax, cv + 0.10, yy, "assessed")
            else:
                _t(ax, cv, yy, NOT_ASSESSED, color=style.SECONDARY)
    for k, words in enumerate(("organisms on", "which the rules", "were developed:", "no criterion")):
        _t(ax, cv, rows_[k][2], words, color=style.SECONDARY)
    _axis(ax, g0, g1, foot, (1e2, 1e3, 1e4, 1e5), ("100", "1,000", "10,000", ""), at=gx)
    _axis(ax, z0, s1, foot, (0.0,), ("0",), at=lambda v: z0)
    _axis(ax, s0, s1, foot, (0.8, 0.9, 1.0), ("80", "90", "100%"), at=sx)
    _break(ax, (z0 + s0) / 2, foot)
    _axis(ax, p0, p1, foot, (0.98, 1.0), ("98", "100%"), at=px)


# ---- d: the control that decided each organism not assessed --------------------------------------------------------------


def missed(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """For each organism on which nothing was developed whose controls did not pass: the pair of releases of its
    lowest control, that control's sensitivity, and the group of genes with the most controls whose own gene the
    test does not name there, drawn as the share of those controls (ink) among all of them (grey), under the head
    "missed: the largest group" (the count is of the controls missed, not of the group's controls); for an
    organism whose lowest control names no gene of the later release at all, what the test could not read
    (rows of the table of analyses made after the held-out half was opened)."""
    try:
        ctl = src.table(CONTROLS)
    except sources.Awaited as e:
        D.heading(fig, "d", "where the controls did not pass", left, top, f"awaiting: {e.what}")
        return
    sens_bar = GATES["gate1"]["sens_same"]
    lowest: dict[str, float] = {}
    for r in ctl:
        lowest[r["organism"]] = min(lowest.get(r["organism"], 1.0), float(r["sens_same"]))
    failing = [(w, o) for w, o in FURTHER + (APART,) if lowest.get(o, 1.0) < sens_bar]
    y = _head(fig, "d", f"in {_listed([w for w, _ in failing])}, one pair of releases decides that the organism is "
                        "not assessed", left, right, top)
    width, height = right - left, y - bottom
    ax = _canvas(fig, left, bottom, width, height)
    # a small table: the organism, its lowest control's pair of releases and sensitivity, and the group of genes with
    # the most controls the test misses there (the bar: that group's share of all it misses)
    x_org, x_pair, x_sens, b0, b1 = 0.16, 0.62, 1.3, 1.38, 1.62
    lead = style.LEAD["small"]
    head = height - 0.08
    _t(ax, x_pair, head, "releases", color=style.SECONDARY)
    _t(ax, x_sens, head, "sensitivity", color=style.SECONDARY, ha="right")
    _t(ax, b0, head, "missed: the largest group", color=style.SECONDARY)
    ax.plot([x_org, width - 0.02], [head - 0.06] * 2, color=style.HAIRLINE, linewidth=style.LINE, zorder=1)
    yy = head - 0.06 - 0.085
    for word, org in failing:
        pair = str(src.after(f"after.sequence.control_lowest_pair.{org}").value)
        group = src.after(f"after.sequence.control_missed_group.{org}")
        _t(ax, x_org, yy, word, "tick", bold=True)
        _t(ax, x_pair, yy, src.words(f"{{aft:after.sequence.control_lowest_pair.{org}}}"))
        sensitivity = float(src.after(f"after.sequence.control_lowest_sensitivity.{org}").value)
        _t(ax, x_sens, yy, f"{100 * sensitivity:.1f}%", ha="right")  # one decimal, as its neighbours
        _bar(ax, b0, yy, b1 - b0, 0.03, "grey")
        _bar(ax, b0, yy, (b1 - b0) * float(group.k) / float(group.n), 0.03, "ink")
        _t(ax, b1 + 0.04, yy, src.words(f"{{aftk:after.sequence.control_missed_group.{org}}} of "
                                        f"{{aftn:after.sequence.control_missed_group.{org}}}"))
        _t(ax, b0, yy - lead, GROUP_WORDS.get(group.value, group.value), color=style.SECONDARY)
        yy -= lead
        none, off = f"after.sequence.control_no_gene.{org}", f"after.sequence.models_off_genome.{org}"
        if none in src.after_rows and off in src.after_rows:
            later = pair.split(" to ")[-1]
            note = _wrap(fig, src.words(f"{word}, release {later}: {{aft:{off}}} gene models lie on sequences "
                                        "that the genome file lacks, a fault of the test, not of the "
                                        "record"),
                         width - x_org - 0.04, "small")
            _t(ax, x_org, yy - lead - 0.01, note, color=style.SECONDARY, va="top")
            yy -= (note.count("\n") + 1) * lead + 0.01
        yy -= 0.095


# ---- e: the chain through assemblies -----------------------------------------------------------------------------------


def chain(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """Held-out retired IDs where neither Ensembl's gene history nor its events of transcripts and translations
    record a successor and whose assembly Ensembl's chain files join to the current one, with one gene by sequence:
    the share IDTrack names that gene for (the right gene: one definition with Figure 6d and the text), its bar split by
    what the answer rests on (an inferred link, hatched green: the precision table's exact inferred answers across
    assemblies, of the same IDs; IDTrack's successor by transcripts, its pale fill, which decides the rest by the
    transcripts' own IDs kept at later releases), and the share the rule on gene models (the old gene's model carried by
    the chain onto the current gene models) names exactly that gene (the grey of a route that reads no history), each
    with its interval."""
    try:
        rows = {r["organism"]: r for r in src.table(CHAIN, fold="sealed", organism=("homo_sapiens", "mus_musculus"))}
        exact = {r["organism"]: r for r in src.table(PRECISION, fold="sealed", scope="across",
                                                     organism=("homo_sapiens", "mus_musculus"))}
    except sources.Awaited as e:
        D.heading(fig, "e", "through the chain between assemblies", left, top, f"awaiting: {e.what}")
        return
    y = _head(fig, "e", src.words(
        "where the record ends across assemblies, IDTrack names the right gene for "
        "{valc:sequence.place_idtrack_human_share}% of human and {valc:sequence.place_idtrack_mouse_share}% of mouse "
        "IDs", bare="where the record ends across assemblies: IDTrack and the old gene model"),
        left, right, top)
    width, height = right - left, y - bottom
    ax = _canvas(fig, left, bottom, width, height)
    label, a0, a1, cv = 1.08, 1.18, 2.12, width - 0.05
    x = _scale(a0, a1)
    head = height - 0.04
    _t(ax, cv, head, "right", color=style.SECONDARY, ha="right")
    yy = head - 0.02
    for word, org in (("human", "homo_sapiens"), ("mouse", "mus_musculus")):
        r = rows.get(org)
        for n, (route, kind, fill, key, prefix) in enumerate((
                ("IDTrack", "idtrack", "inferred", f"sequence.place_idtrack_{word}_share", "idtrack"),
                ("the old gene model, by the chain", "other", "grey", f"sequence.place_right_{word}_share", "place"))):
            yy -= 0.09
            if not n:
                _t(ax, 0.04, yy, word, "tick", bold=True)
            _t(ax, label - 0.08, yy, route, "small", ha="right", bold=kind == "idtrack")
            D.mark(ax, label - 0.03, yy, kind, True, 3.0)
            _bar(ax, a0, yy, a1 - a0, 0.044, "track", z=1)
            if not r:
                continue
            share = float(r[f"{prefix}_reaches_share"])
            if prefix == "idtrack" and org in exact and int(exact[org]["one_gene"]) == int(r["one_gene"]):
                by_link = min(float(exact[org]["idtrack_exact"]) / float(r["one_gene"]), share)
                _bar(ax, a0, yy, x(share - by_link) - a0, 0.03, "second",
                     says="the successor by transcripts (kept transcript IDs)")
                _bar(ax, x(share - by_link), yy, x(by_link) - a0, 0.03, "inferred")
            else:
                _bar(ax, a0, yy, x(share) - a0, 0.03, fill)
            _whisker(ax, x(float(r[f"{prefix}_reaches_lower"])), x(float(r[f"{prefix}_reaches_upper"])), yy)
            _t(ax, cv, yy, _pct(src, key), ha="right", bold=kind == "idtrack")
        yy -= 0.03
    foot = yy - 0.05
    _axis(ax, a0, a1, foot, (0, 0.5, 1), ("0", "50", "100%"), at=x)
    ky = foot - 0.155
    _bar(ax, 0.06, ky, 0.13, 0.03, "second", says="the successor by transcripts (kept transcript IDs)")
    t = _t(ax, 0.23, ky, "the successor by transcripts (kept transcript IDs)", color=style.SECONDARY)
    kx = 0.23 + D.text_width(t) + 0.15
    _bar(ax, kx, ky, 0.13, 0.03, "inferred")
    _t(ax, kx + 0.17, ky, "an inferred link", color=style.SECONDARY)


# ---- f: where the record names possible replacements -----------------------------------------------------------------


WITHIN = {"human": "first", "mouse": "second", "pig": "third"}
"""The words of the keys of the share within one assembly, by organism (the organisms whose record has such ids)."""


def named(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """Where Ensembl's gene history names possible replacements, judged by the sequence of the old gene, in the five
    organisms development read: through a change of assembly, the share of retired ids whose possible replacements
    include the gene of the old sequence and the share whose every possible replacement is that gene or holds part
    of the old sequence (the wider verdict: a fifth of the aligned bases or of its own exon bases), each a solid
    blue bar with its interval and its value; within one assembly, the first share as a column of values, for the
    organisms whose record has such ids."""
    y = _head(fig, "f", src.words(
        "Ensembl’s possible replacements include the right gene for {sequence.contains_across_human_share} of "
        "human IDs across assemblies", bare="Ensembl’s possible replacements include the right gene"),
        left, right, top)
    width, height = right - left, y - bottom
    ax = _canvas(fig, left, bottom, width, height)
    try:
        rows = {(r["organism"], r["scope"]): r for r in src.table(CALIBRATION, decile="all")}
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    label, long, value = 0.62, 0.30, 0.25  # the middle column's values end clear of the last column's words
    columns = ((0.68, "across", "include", "include the\nright gene", "sequence.contains_across_{}_share", None),
               (1.30, "across", "every", "all hold part of\nthe old sequence", "sequence.only_across_{}_share", None))
    within = width - 0.02  # the right edge of the column of values within one assembly
    h1 = height - 0.03
    h2 = h1 - 1.5 * style.LEAD[NOTE] - 0.03  # the centre of the two lines of a column's head
    x0, x1 = columns[0][0], columns[1][0] + long + value
    _t(ax, (x0 + x1) / 2, h1, "through a change of assembly", color=style.SECONDARY, ha="center",
       va="center_baseline")
    ax.plot([x0, x1], [h1 - 0.05, h1 - 0.05], color=style.HAIRLINE, linewidth=style.LINE, zorder=2)
    for x0, _, _, words, _, _ in columns:
        _t(ax, x0, h2, words, color=style.SECONDARY)
    _t(ax, within, h1, "within one", color=style.SECONDARY, ha="right", va="center_baseline")
    _t(ax, within, h2, columns[0][3], color=style.SECONDARY, ha="right")
    yy = h2 - style.LEAD[NOTE] / 2 - 0.035
    for word, org in DEVELOPED:
        yy -= PITCH
        _t(ax, label, yy, word, ORGANISM, ha="right", va="center_baseline")
        for x0, scope, column, _, key, _ in columns:
            row = rows.get((org, scope))
            if not row:
                _t(ax, x0 + long / 2, yy, "no such IDs", color=style.SECONDARY, ha="center", va="center_baseline")
                continue
            x = _scale(x0, x0 + long)
            _bar(ax, x0, yy + 0.012, long, 0.044, "track", z=1)
            _bar(ax, x0, yy + 0.012, x(float(row[f"{column}_exact" if column == "include" else "every_right"])) - x0,
                 0.03, "record")
            _whisker(ax, x(float(row[f"{column}_lower"])), x(float(row[f"{column}_upper"])), yy + 0.012)
            _t(ax, x0 + long + value, yy, _pct(src, key.format(word)), ha="right", va="center_baseline")
        if rows.get((org, "within")) and word in WITHIN:
            _t(ax, within, yy, _pct(src, f"sequence.contains_within_{WITHIN[word]}_share"), ha="right",
               va="center_baseline")
        else:
            _t(ax, within, yy, "no such IDs", color=style.SECONDARY, ha="right", va="center_baseline")
    foot = yy - PITCH / 2 - 0.012
    for x0, *_ in columns:
        _axis(ax, x0, x0 + long, foot, (0, 1), ("0", "100%"), at=_scale(x0, x0 + long))


# ---- g: the organisms on which nothing was developed ----------------------------------------------------------------


def further(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """The six organisms on which nothing was developed, and zebrafish separately under a rule, next to the controls
    of panel c that decide whether each is assessed: the share of IDTrack's inferred answers that are exactly the
    sequence's gene, a point with its interval on an axis from 50 % with the threshold fixed beforehand (in grey, with the
    organism's name, where the controls did not pass); the verdict by the rules fixed beforehand, computed here
    from the same table; of the answers that are ties, how many include the sequence's gene (an analysis after the
    held-out half was opened); the share of answers on another gene. The title names the organisms that meet the
    threshold and those that fall below it."""
    try:
        prec = {r["organism"]: r for r in src.table(PRECISION, scope="all", fold="both")}
    except sources.Awaited as e:
        D.heading(fig, "g", "organisms on which nothing was developed", left, top, f"awaiting: {e.what}")
        return
    verdict = {}
    for _, org in FURTHER:
        p = prec[org]
        if p["gate"] != "passed" or int(p["idtrack_answers_inferred_units"]) < ORGANISM_JUDGED:
            verdict[org] = NOT_ASSESSED
        elif float(p["idtrack_exact_lower"]) >= ORGANISM_BAR:
            verdict[org] = MEETS
        elif float(p["idtrack_exact_upper"]) < ORGANISM_BAR:
            verdict[org] = BELOW
        else:
            verdict[org] = "inconclusive"
    verdict[APART[1]] = "assessed separately"
    hold = [w for w, o in FURTHER if verdict[o] == MEETS]
    fail = [w for w, o in FURTHER if verdict[o] == BELOW]
    outcomes = [f"{_listed(hold)} {'meets' if len(hold) == 1 else 'meet'} the threshold"] if hold else []
    if fail:
        outcomes.append(f"{_listed(fail)} {'falls' if len(fail) == 1 else 'fall'} below it")
    y = _head(fig, "g", f"on {len(FURTHER)} further organisms, "
              + (_listed(outcomes) if outcomes else "none is assessed"), left, right, top)
    width, height = right - left, y - bottom
    ax = _canvas(fig, left, bottom, width, height)
    label, a0, a1, c_val, c_verdict = 0.63, 0.69, 1.01, 1.26, 1.305
    c_ties, c_harm = width - 0.30, width - 0.02
    x = _scale(a0, a1, 0.5, 1.0)
    lead = style.LEAD[NOTE]
    h1 = height - 0.03
    h2 = h1 - lead

    def word(x_, y_, text, size=NOTE, **kw):
        return _t(ax, x_, y_, text, size, va="center_baseline", **kw)

    word(a0, h1, "inferred answers", color=style.SECONDARY)
    word(a0, h2, "exactly right", color=style.SECONDARY)
    word(c_verdict, h2, "verdict", color=style.SECONDARY)
    word(c_ties, h1, "ties that", color=style.SECONDARY, ha="right")
    word(c_ties, h2, "include its gene", color=style.SECONDARY, ha="right")
    word(c_harm, h1, "another", color=style.SECONDARY, ha="right")
    word(c_harm, h2, "gene", color=style.SECONDARY, ha="right")
    start = h2 - 0.045
    ys = [start - (k + 0.5) * PITCH for k in range(len(FURTHER))]
    ys.append(ys[-1] - PITCH - 0.03)
    rule_y = ys[-2] - PITCH / 2 - 0.015
    ax.plot([0.16, width], [rule_y, rule_y], color=style.HAIRLINE, linewidth=style.LINE, zorder=1)
    foot = ys[-1] - PITCH / 2 - 0.004
    _bar_line(ax, x(ORGANISM_BAR), foot, start + 0.005)
    for (name, org), yy in zip(list(FURTHER) + [APART], ys):
        p = prec[org]
        decided = verdict[org] in (MEETS, BELOW)
        passed = p["gate"] == "passed"
        ink = style.INK if passed else style.MUTED
        word(label, yy, name, ORGANISM, ha="right", bold=decided, color=style.INK if passed else style.SECONDARY)
        _bar(ax, a0, yy + 0.012, a1 - a0, 0.044, "track", z=1)
        _whisker(ax, x(float(p["idtrack_exact_lower"])), x(float(p["idtrack_exact_upper"])), yy + 0.012, color=ink)
        D.mark(ax, x(float(p["idtrack_exact_share"])), yy + 0.012, "idtrack", True, 3.0, color=ink)
        word(c_val, yy, _pct(src, f"organisms.{org}.primary_share"), ha="right")
        word(c_verdict, yy, verdict[org], bold=decided, color=style.INK if decided else style.SECONDARY)
        word(c_ties, yy, src.words("{aftk:after.sequence.ties_hold_gene." + org + "} of "
                                   "{aftn:after.sequence.ties_hold_gene." + org + "}"), ha="right")
        word(c_harm, yy, _pct(src, f"organisms.{org}.another_gene_share"), ha="right")
    _axis(ax, a0, a1, foot, (0.5, 0.75, 1.0), ("50", "", "100%"), at=x)
    _break(ax, a0 - 0.024, foot)
    _t(ax, a1 + 0.16, foot - 0.03, f"dashed: the threshold, {D.percent(ORGANISM_BAR, 0)}", NOTE,
       style.SECONDARY, va="top")


# ---- the sheet ----------------------------------------------------------------------------------------------------------


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    score(fig, src, left=EDGE, right=2.52, top=HEIGHT - 0.055, bottom=ROW1, under=UNDER)
    tiers(fig, src, left=2.60, right=W - 0.02, top=HEIGHT - 0.055, bottom=ROW1, under=UNDER)
    controls(fig, src, top=ROW1 - 0.01, bottom=ROW2)
    missed(fig, src, left=EDGE, right=2.40, top=ROW2 - 0.08, bottom=ROW3)
    chain(fig, src, left=2.48, right=W, top=ROW2 - 0.08, bottom=ROW3)
    named(fig, src, left=EDGE, right=SPLIT, top=ROW3 - 0.06, bottom=0.02)
    further(fig, src, left=SPLIT + 0.07, right=W - EDGE, top=ROW3 - 0.06, bottom=0.02)
    return fig
