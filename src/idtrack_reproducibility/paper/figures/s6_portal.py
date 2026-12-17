"""Supplementary Figure 6 of the paper: the two changes of pinned release of CELLxGENE Discover, in both organisms.
What the removed gene ids were by Ensembl's record, what every policy makes of them, and the ids that held the most
data.

- a, all removed ids of each change and organism by what Ensembl's record says of them, and the same classes by
  their share of the portal's non-zero values (`classes`);
- b, every policy on the held-out removed ids of each change and organism: the ids restored to the gene at their
  place, and those put on another gene (`policies`); under it the key of the routes' marks and of the bars' fills;
- c, the cases the experiment's rule names, in the open half: the removed ids with the most non-zero values, and
  what the portal, the walk of both tiers and IDTrack made of each (`cases`).

Sources: the experiment `portal` (docs/experiments/portal.md): `derived/classes.tsv` (both halves; it holds no
answer of IDTrack), the held-out twin of the policies' table, and the open half's named cases. Only the change the
paper states (human, to release 114) prints numbers, its stated keys `portal.*`; the other changes and organisms
are drawn as marks.
"""
from __future__ import annotations

from pathlib import Path

from matplotlib.patches import Polygon, Rectangle
from matplotlib.transforms import Affine2D, ScaledTranslation

from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources, framed

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "draw"]

HEIGHT = 6.8
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 3
"""The lettered panels a to c."""
HEADLINE = ("CELLxGENE Discover: both changes of pinned release, both organisms, every policy, the classes of the "
            "removed IDs.")
LEFT = style.MARGIN + 0.012
"""The sheet's left edge of type: the least margin and a little more, so that no glyph stands within 0.04 in of
the trim."""
RIGHT = style.WIDTH - style.MARGIN - 0.012
INDENT = 0.16
"""Where a panel's title stands right of its letter (`draw.heading`)."""

CLASSES = "results/experiments/portal/derived/classes.tsv"
POLICIES = "results/experiments/sealed/portal/scored_{label}/policies_sealed.tsv"
CASES = "results/experiments/portal/scored_{label}/named_cases.tsv"
CHANGES = (("schema_7_0", "homo_sapiens"), ("schema_7_0", "mus_musculus"), ("schema_5_0", "homo_sapiens"),
           ("schema_5_0", "mus_musculus"))
"""The portal's two changes of pinned release (the experiment's migrations) by organism, in the order drawn: the
change the paper states first."""
ORGANISM = {"homo_sapiens": "human", "mus_musculus": "mouse"}

PORTAL = "CELLxGENE Discover"
"""The portal, named where the sheet first speaks of it; after that it is the portal."""

CLASS_GROUPS = (
    ("merged", "merged into a gene still present", ("merged_into_present",)),
    ("successor", "another successor in Ensembl’s gene history", ("replaced", "split", "successor_not_in_pin")),
    ("second", "a successor in the events of transcripts and translations only",
     ("tx_merged_into_present", "tx_replaced", "tx_split", "tx_successor_not_in_pin")),
    ("place_one", "without a successor: 1 gene at its place", ("no_successor_place_one",)),
    ("place_other", "without a successor or a single gene at its place",
     ("no_successor_place_several", "no_successor_place_partial", "no_successor_place_none")),
)
"""The record's classes of a removed ID (`classes.tsv`, `record_class`), gathered as the panel draws them: the gene
history's merge into a gene the old pin held, its other successors, a successor that the events of transcripts and
translations walked plainly name where the gene history records none (the record's second tier, not IDTrack's
successor by transcripts), and, where neither names a successor, the genes of the new pin at the old ID's place."""

POLICY_ROWS = (
    ("portal", "the portal’s migration, as run", "usual", None, False),
    ("remove", "every ID removed", "other", None, False),
    ("two_file", "its stated rule, applied again", "other", None, False),
    ("two_file_any", "the same, the gene need not be new", "other", None, False),
    ("symbol_exact", "by gene ID, then by exact name", "other", None, False),
    ("sum_recorded", "a walk of the gene history by hand", "careful", "record", False),
    ("sum_recorded_tiers", D.TIERS[0], "careful", "record", False),
    ("idtrack_recorded", "IDTrack, without inferred links", "idtrack", "record", False),
    ("idtrack_inferred", "IDTrack", "idtrack", None, True),
)
"""The policies of the experiment (`score`), in the order drawn: (policy, words, kind of route, what its answers
rest on, bold). The first is what the portal did (its curators removed the ids and renamed a few by a table); the
third and fourth apply the rule the portal states for a rename to the gene tables of the two pinned releases. A bar
of a route that walks both tiers is split into what the gene history's walk restores (blue) and the rest, which the
plain walk of the events of transcripts and translations adds (`draw.walked`); IDTrack's bar into what the gene
history's walk restores, what its successor by transcripts adds (`draw.successor`) and its inferred part
(`idtrack_recorded` is the recorded part), the inferred IDs printed after it."""

ROUTE_MARKS = (("usual", False, "the usual route"), ("other", True, "another rule"),
               ("careful", True, "the careful route, a walk by hand"), ("idtrack", True, "IDTrack"))
"""The marks of panel b's rows, as its key names them."""

CASE_ROUTES = (("portal", "usual", False, "the\nportal"), ("sum_recorded_tiers", "careful", True, "both\ntiers"),
               ("idtrack_inferred", "idtrack", True, "IDTrack"))
"""The routes of panel c: what the portal did, Ensembl's record walked in both tiers from the pin, IDTrack."""
RULES = (("most_cells_successor_in_pin", "the gene history records a successor in the new release"),
         ("most_cells_no_successor", "it records none there"))
"""The experiment's two rules of named cases (`named_cases.tsv`, `rule`), each the five ids with the most non-zero
values among its kind: the ids for which Ensembl's gene history names a successor that the new pinned release
holds, and those for which it names none there."""


# ---- what the panels share ----------------------------------------------------------------------------------------


def _width(fig, text: str, size: str, bold: bool = False) -> float:
    """The width in inches of `text` set at `size` (`style.SIZE`)."""
    t = fig.text(0, 0, text, fontsize=style.SIZE[size], fontweight="bold" if bold else "normal")
    wide = t.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi
    t.remove()
    return wide


def _wrap(fig, text: str, width: float, size: str, bold: bool = False) -> str:
    """`text` broken into lines no wider than `width` inches at `size`, at spaces (a line break in `text` is kept)."""
    out = []
    for paragraph in text.split("\n"):
        line = ""
        for word in paragraph.split(" "):
            trial = f"{line} {word}".strip()
            if line and _width(fig, trial, size, bold) > width:
                out.append(line)
                line = word
            else:
                line = trial
        out.append(line)
    return "\n".join(out)


def _heading(fig, letter: str, title: str, left: float, right: float, top: float, note: str | None = None) -> float:
    """A panel's heading (`draw.heading`) with its title and note broken to the panel's width."""
    width = right - left - INDENT
    return D.heading(fig, letter, _wrap(fig, title, width, "title", bold=True), left, top,
                     _wrap(fig, note, width, "note") if note else None, indent=INDENT)


def _text(ax, x: float, y: float, text: str, size: str = "tick", color: str = style.INK, **kw):
    kw.setdefault("ha", "left")
    kw.setdefault("va", "center")
    return ax.text(x, y, text, fontsize=style.SIZE[size], color=color, linespacing=1.1, **kw)


def _releases(src: Sources) -> dict[str, tuple[int, int]]:
    """Each change's old and new pinned release, read from the named cases' table (its columns `old_release`,
    `new_release`), so that no release is typed."""
    out: dict[str, set[tuple[int, int]]] = {}
    for row in src.table(CASES):
        out.setdefault(row["migration"], set()).add((int(row["old_release"]), int(row["new_release"])))
    for migration, pins in out.items():
        if len(pins) != 1:
            raise ValueError(f"{migration}: the named cases name {len(pins)} pairs of pins")
    return {migration: next(iter(pins)) for migration, pins in out.items()}


def _change(releases: dict[str, tuple[int, int]], migration: str, organism: str) -> str:
    old, new = releases[migration]
    return f"{ORGANISM[organism]}, {old} to {new}"


def _swatch(ax, x: float, y: float, width: float, height: float, group: str) -> None:
    """A segment of a removed ids' class (`CLASS_GROUPS`), its lower left corner at (x, y): the gene history's merge
    solid blue, its other successors solid blue after a white line, a successor only by the events of transcripts or
    translations, walked plainly, in the record's mid tint (`draw.walked`), one gene at the place in the muted grey,
    none or several in the light grey of a track."""
    if group == "successor":
        ax.add_patch(Rectangle((x, y), width, height, facecolor=style.HISTORY, edgecolor="none", zorder=3))
        ax.plot([x, x], [y, y + height], color=style.PAPER, linewidth=0.8, zorder=4, solid_capstyle="butt")
        return
    if group == "second":
        D.walked(ax, x, y, width, height)
        return
    face = {"merged": style.HISTORY, "place_one": style.MUTED, "place_other": style.SPINES[1]}[group]
    ax.add_patch(Rectangle((x, y), width, height, facecolor=face, edgecolor="none", zorder=3))


def _key(fig, left: float, right: float, top: float, items) -> float:
    """A key in lines from (`left`, `top`) inches: each item (a function that draws its swatch on an axis in inches at
    (x, y), its words) after the one before, a new line where the next would pass `right`. Returns the height under
    its last line."""
    pitch = style.LEAD["small"] + 0.014
    lines, line, x = [], [], left
    for draw_swatch, words in items:
        wide = 0.17 + _width(fig, words, "small")
        if line and x + wide > right:
            lines.append(line)
            line, x = [], left
        line.append((x, draw_swatch, words))
        x += wide + 0.13
    lines.append(line)
    ax = blank(fig, left, top - pitch * len(lines), right - left, pitch * len(lines),
               xlim=(left, right), ylim=(top - pitch * len(lines), top))
    for k, line in enumerate(lines):
        y = top - (k + 0.5) * pitch
        for x0, draw_swatch, words in line:
            draw_swatch(ax, x0, y)
            _text(ax, x0 + 0.17, y, words, "small", style.SECONDARY, va="center_baseline")
    return top - pitch * len(lines)


def _mark(kind: str, dated: bool):
    """The swatch of a route's mark for `_key`."""

    def swatch(ax, x: float, y: float) -> None:
        D.mark(ax, x + 0.09, y, kind, dated, 3.4)

    return swatch


def _fill(kind: str):
    """The swatch of a bar's fill for `_key`: Ensembl's record, an inferred link, a route that reads no history, an
    answer on another gene (as `draw.fills` draws them)."""

    def swatch(ax, x: float, y: float) -> None:
        h = 0.03 if kind == "harm" else 0.06
        face = {"record": style.HISTORY, "harm": style.HARM, "none": style.MUTED,
                "inferred": style.ground("inferred")}[kind]
        ax.add_patch(Rectangle((x, y - h / 2), 0.12, h, facecolor=face,
                               edgecolor=style.EXTERNAL if kind == "inferred" else "none",
                               hatch="//////" if kind == "inferred" else None,
                               linewidth=0.5 if kind == "inferred" else 0.0, zorder=3))

    return swatch


# ---- a. the removed ids by what Ensembl's record says of them ----------------------------------------------------


def classes(fig, src: Sources, top: float) -> float:
    releases = _releases(src)
    y = _heading(fig, "a", src.words(
        f"{PORTAL}’s move of its pinned release to Ensembl {releases['schema_7_0'][1]} removed {{portal.removed}} "
        "human gene IDs; Ensembl’s gene history had merged {portal.merged} into genes still present"),
        LEFT, RIGHT, top)
    rows = {change: [r for r in src.table(CLASSES, migration=change[0], organism=change[1], region="primary",
                                          half="both")] for change in CHANGES}
    labels = 1.06
    x0 = LEFT + INDENT + labels
    count_w, gap, share_w = 2.02, 0.3, 1.36
    plot_top = y - 0.07
    pitch = 0.142
    plot_h = pitch * len(CHANGES)
    plot_bottom = plot_top - plot_h
    most = max(float(next(iter(found))["of"]) for found in rows.values())
    ids = place(fig, x0, plot_bottom, count_w, plot_h)
    ids.set_xlim(0, 1300)
    ids.set_ylim(0, len(CHANGES))
    ids.set_xticks([0, 500, 1000])
    ids.set_xticklabels(["0", "500", "1,000"])
    ids.spines["left"].set_visible(False)
    ids.set_yticks([])
    style.quiet(ids)
    ids.set_xlabel("all removed IDs", labelpad=1)
    if most > 1300:
        raise ValueError("a change removed more ids than the axis holds")
    weights = place(fig, x0 + count_w + gap, plot_bottom, share_w, plot_h)
    weights.set_xlim(0, 1)
    weights.set_ylim(0, len(CHANGES))
    weights.set_xticks([0, 0.5, 1])
    weights.set_xticklabels(["0%", "50%", "100%"])
    weights.spines["left"].set_visible(False)
    weights.set_yticks([])
    style.quiet(weights)
    weights.set_xlabel("share of their non-zero values", labelpad=1)
    for k, change in enumerate(CHANGES):
        yc = len(CHANGES) - k - 0.5
        found = rows[change]
        total = float(found[0]["of"])
        by_group = {group: [r for r in found if r["record_class"] in members] for group, _, members in CLASS_GROUPS}
        known = {r["record_class"] for group in by_group.values() for r in group}
        if known != {r["record_class"] for r in found}:
            raise ValueError(f"{change}: a class the panel does not group: "
                             f"{sorted({r['record_class'] for r in found} - known)}")
        start_ids = start_share = 0.0
        for group, _, _ in CLASS_GROUPS:
            n = sum(float(r["ids"]) for r in by_group[group])
            share = sum(float(r["census_nnz_share"]) for r in by_group[group])
            if n:
                _swatch(ids, start_ids, yc - 0.3, n, 0.6, group)
                _swatch(weights, start_share, yc - 0.3, share, 0.6, group)
            start_ids += n
            start_share += share
        if abs(start_ids - total) > 0.5:
            raise ValueError(f"{change}: the classes count {start_ids:g} ids of {total:g}")
        ids.annotate(_change(releases, *change), (0, yc), xytext=(-5, 0), textcoords="offset points", ha="right",
                     va="center_baseline", fontsize=style.SIZE["tick"], color=style.INK, annotation_clip=False,
                     fontweight="bold" if k == 0 else "normal")
    return _key(fig, LEFT + INDENT, RIGHT, plot_bottom - 0.3,
                [((lambda group: (lambda ax, x, yy: (_swatch(ax, x, yy - 0.03, 0.045, 0.06, "merged"),
                                                    _swatch(ax, x + 0.045, yy - 0.03, 0.085, 0.06, group))
                   if group == "successor" else _swatch(ax, x, yy - 0.03, 0.13, 0.06, group)))(group), words)
                 for group, words, _ in CLASS_GROUPS])


# ---- b. every policy, both changes, both organisms ---------------------------------------------------------------


def _bars(ax, items, track: tuple[float, float] = (0.0, 1.0)) -> None:
    """Rows of bars on `ax` (ylim 0 to len(items)), the first at the top, as `draw.rows` draws its bars but without
    columns of values: each a bar from zero on a pale track, filled by what its answers rest on (`parts`, else
    `rests`, else the route's grey), its interval as a whisker, and an answer on another gene as a thin orange bar
    under it. `items` are (value, low, high, harm, parts, rests, kind)."""
    n = len(items)
    for k, (value, low, high, harm, parts, rests, kind) in enumerate(items):
        yc = n - k - 0.5
        top, bottom = yc + 0.30, yc - 0.10
        ax.add_patch(Rectangle((track[0], bottom), track[1] - track[0], top - bottom, facecolor=style.LANE,
                               edgecolor="none", zorder=1))
        drawn = parts or (((value, rests),) if rests else ())
        D.bar_parts(ax, drawn, bottom, top)
        if not drawn:
            ax.add_patch(Rectangle((0.0, bottom), value, top - bottom, facecolor=style.ROUTE_GREY[kind],
                                   edgecolor="none", zorder=2))
        if low is not None and high is not None and high > low:
            ax.plot([low, high], [yc + 0.10] * 2, color=style.INK, linewidth=style.LINE, zorder=4,
                    solid_capstyle="butt")
            for end in (low, high):
                ax.plot([end, end], [yc + 0.02, yc + 0.18], color=style.INK, linewidth=style.LINE, zorder=4,
                        solid_capstyle="butt")
        if harm:
            ax.add_patch(Rectangle((0.0, yc - 0.31), harm, 0.17, facecolor=style.HARM, edgecolor="none", zorder=2))


def policies(fig, src: Sources, top: float) -> float:
    releases = _releases(src)
    y = _heading(fig, "b", src.words(
        "IDTrack restores {portal.idtrack_restored} of {portal.judged} held-out human IDs to the gene at their "
        "place, " + D.TIERS[0] + " {portal.walk_restored}, and the portal’s own migration {portal.rule_restored}"),
        LEFT, RIGHT, top, src.words(
        "IDTrack minus the walk, {valc:portal.idtrack_minus_walk} points "
        "({vallow:portal.idtrack_minus_walk} to {valhigh:portal.idtrack_minus_walk}); on another gene, "
        "IDTrack {portal.idtrack_another_gene}, the walk {portal.walk_another_gene}"))
    labels = 1.66
    x0 = LEFT + INDENT + labels
    gap = 0.15
    width = (RIGHT - 0.1 - x0 - gap * (len(CHANGES) - 1)) / len(CHANGES)
    head = 2 * style.LEAD["small"] + 0.02
    plot_top = y - 0.05 - head
    plot_bottom = plot_top - 0.112 * len(POLICY_ROWS)
    found = {change: {r["policy"]: r for r in src.table(POLICIES, migration=change[0], organism=change[1],
                                                         region="primary", half="sealed")} for change in CHANGES}
    for c, change in enumerate(CHANGES):
        rows = found[change]
        missing = [p for p, *_ in POLICY_ROWS if p not in rows]
        if missing:
            raise ValueError(f"{change}: no policy {missing}")
        ax = place(fig, x0 + c * (width + gap), plot_bottom, width, plot_top - plot_bottom)
        ax.set_xlim(0, 1)
        ax.set_ylim(0, len(POLICY_ROWS))
        ax.set_xticks([0, 0.5, 1])
        ax.set_xticklabels(["0", "50", "100"])
        ax.spines["left"].set_visible(False)
        ax.set_yticks([])
        ax.patch.set_visible(False)
        style.quiet(ax)
        items = []
        for policy, _, kind, rests, _ in POLICY_ROWS:
            row = rows[policy]
            n = float(row["ids"])
            right = float(row["right_by_place"]) / n
            harm = (float(row["other_gene_at_place"]) + float(row["elsewhere"])) / n
            parts = ()
            gene = float(rows["sum_recorded"]["right_by_place"]) / n
            if policy in ("sum_recorded_tiers", "idtrack_recorded", "idtrack_inferred"):
                recorded = float(rows["idtrack_recorded" if policy != "sum_recorded_tiers" else policy]
                                 ["right_by_place"]) / n
                if gene > recorded:
                    raise ValueError(f"{change}: the walk of the gene history restores more than {policy}")
                # the walk of both tiers adds the plain walk of the second tier; IDTrack, its successor by transcripts
                second = "walked" if policy == "sum_recorded_tiers" else "successor"
                parts = ((gene, "record"), (recorded - gene, second))
                if policy == "idtrack_inferred":
                    parts += ((right - recorded, "inferred"),)
            items.append((right, float(row["right_by_place_lo"]), float(row["right_by_place_hi"]), harm, parts,
                          rests, kind))
        _bars(ax, items)
        # the ids IDTrack restores by an inferred link, printed after its whisker, clear of the whisker's cap
        inferred = float(rows["idtrack_inferred"]["right_by_place"]) - float(rows["idtrack_recorded"]["right_by_place"])
        ax.annotate(f"+{D.count(inferred)}", (float(rows["idtrack_inferred"]["right_by_place_hi"]), 0.5),
                    xytext=(3.0, 0), textcoords="offset points", fontsize=style.SIZE["small"],
                    color=style.SECONDARY, ha="left", va="center_baseline", annotation_clip=False)
        _text(ax, 0, len(POLICY_ROWS) + 0.2, _change(releases, *change).replace(", ", "\n"), "small",
              style.INK, va="bottom", fontweight="bold" if c == 0 else "normal")
        if c == 0:
            for k, (policy, words, kind, _, bold) in enumerate(POLICY_ROWS):
                yc = len(POLICY_ROWS) - k - 0.5
                D.mark(ax, -5.5, 0, kind, policy != "portal", 3.2, transform=_points(ax, 0, yc))
                ax.annotate(words, (0, yc), xytext=(-11, 0), textcoords="offset points", ha="right",
                            va="center_baseline", fontsize=style.SIZE["tick"], color=style.INK,
                            fontweight="bold" if bold else "normal", annotation_clip=False)
    w, h = fig.get_size_inches()
    fig.text((x0 + RIGHT - 0.1) / 2 / w, (plot_bottom - 0.17) / h,
             "held-out removed IDs restored to the gene at their place (%)", fontsize=style.SIZE[style.AXIS_TITLE],
             color=style.SECONDARY, ha="center", va="top")
    y = _key(fig, LEFT + INDENT, RIGHT, plot_bottom - 0.33, [(_mark(kind, dated), words)
                                                             for kind, dated, words in ROUTE_MARKS])
    return _key(fig, LEFT + INDENT, RIGHT, y,
         [(_fill("record"), D.STATEMENTS["record"][0]),
          (lambda ax, x, yy: D.walked(ax, x, yy - 0.03, 0.12, 0.06),
           "the events of transcripts and translations, walked"),
          (lambda ax, x, yy: D.successor(ax, x, yy - 0.03, 0.12, 0.06),
           D.STATEMENTS["content"][0]),
          (_fill("inferred"), "an inferred link (+n, its IDs)"),
          (_fill("none"), "a route without Ensembl’s history"), (_fill("harm"), "another gene")])


def _points(ax, x: float, y: float):
    """A transform in points whose origin is the data point (x, y) of `ax` (as `draw` places its glyphs)."""
    return Affine2D().scale(1 / 72) + ax.figure.dpi_scale_trans + ScaledTranslation(x, y, ax.transData)


# ---- c. the named cases ---------------------------------------------------------------------------------------------


def _tie(ax, x: float, y: float, size: float) -> None:
    """A tie at (x, y) in points of `size`: a square open in ink, its lower left half filled (the mark of a tie, an
    answer of several genes, which the standard, the gene at the old id's place, counts as no answer)."""
    h = size / 2
    t = _points(ax, x, y)
    ax.add_patch(Rectangle((-h, -h), size, size, transform=t, facecolor=style.PAPER, edgecolor=style.INK,
                           linewidth=0.5, zorder=6, clip_on=False))
    ax.add_patch(Polygon([(-h, -h), (h, -h), (-h, h)], closed=True, transform=t, facecolor=style.INK,
                         edgecolor="none", zorder=6, clip_on=False))


def _cell(row: dict[str, str], policy: str) -> str | None:
    """A route's verdict on a named case: right, lost, another (`draw.VERDICTS`), "tie" where the route answered
    several genes, None where the standard judges nothing (more or fewer than one gene at the old id's place)."""
    judge = row[f"{policy}_judge"]
    if judge == "right_by_place":
        return "right"
    if judge in ("other_gene_at_place", "elsewhere"):
        return "another"
    if judge in ("at_place_undecided", "none_right"):
        return None
    if judge != "lost":
        raise ValueError(f"{row['feature_id']}: no verdict for {judge!r}")
    tied = (policy.startswith("idtrack") and row[f"{policy}_status"].startswith("tie")) or \
        (policy.startswith("sum_recorded") and not row[f"{policy}_answer"]
         and "|" in row["record_successors_target"])
    return "tie" if tied else "lost"


def _cases_title(shown: list[dict[str, str]]) -> str:
    """Panel c's title, chosen from the cases drawn: where every case the portal's rule renames is on the gene at its
    place by that rule and no other is, and every case Ensembl's gene history merged is on the gene at its place by
    the record walked and by IDTrack, the title says so; else it says what is drawn."""
    renamed = [r for r in shown if r["portal_action"] == "renamed"]
    merged = [r for r in shown if r["record_class"] == "merged_into_present"]
    by_rule = all(_cell(r, "portal") == "right" for r in renamed) and \
        not any(_cell(r, "portal") == "right" for r in shown if r not in renamed)
    by_record = all(_cell(r, p) == "right" for r in merged for p in ("sum_recorded_tiers", "idtrack_inferred"))
    head = "the removed IDs with the most data (open half)"
    if renamed and merged and by_rule and by_record:
        return (f"{head}: the portal restores the ones its rule renames; {D.TIERS[0]} and IDTrack restore the "
                "merged ones")
    return f"{head}, and what the portal, {D.TIERS[0]} and IDTrack made of each"


def cases(fig, src: Sources, top: float) -> float:
    releases = _releases(src)
    new = releases["schema_7_0"][1]
    shown = [r for r in src.table(CASES, migration="schema_7_0", fold="open") if r["organism"] in ORGANISM]
    y = _heading(fig, "c", _cases_title(shown), LEFT, RIGHT, top)
    block = (RIGHT - LEFT - INDENT - 0.1) / 2
    blocks = (("homo_sapiens", LEFT + INDENT), ("mus_musculus", LEFT + INDENT + block + 0.1))
    pitch = 0.104
    heads = 0.15
    name_w, bar_w, step = 0.82, 0.5, 0.32
    plot_top = y - 0.36
    for organism, x0 in blocks:
        found = [r for r in shown if r["organism"] == organism]
        groups = [(words, sorted([r for r in found if r["rule"] == rule], key=lambda r: int(r["rank"])))
                  for rule, words in RULES]
        n_rows = sum(len(g) for _, g in groups)
        height = n_rows * pitch + heads * len(groups)
        ax = blank(fig, x0, plot_top - height, block, height, xlim=(0, block), ylim=(0, height))
        bars = place(fig, x0 + name_w + 0.04, plot_top - height, bar_w, height)
        bars.set_xlim(0, 25)
        bars.set_ylim(0, height)
        bars.set_xticks([0, 10, 20])
        bars.spines["left"].set_visible(False)
        bars.patch.set_visible(False)
        bars.set_yticks([])
        style.quiet(bars)
        columns = [name_w + 0.04 + bar_w + 0.2 + k * step for k in range(len(CASE_ROUTES))]
        _text(ax, 0, height + 0.2, f"{ORGANISM[organism]}, to release {new}", "tick", va="bottom",
              fontweight="bold")
        for (_, kind, dated, words), cx in zip(CASE_ROUTES, columns):
            _text(ax, cx, height + 0.07, words, "small", style.SECONDARY, ha="center", va="bottom")
            D.mark(ax, cx, height + 0.02, kind, dated, 2.8)
        yy = height
        for words, rows in groups:
            yy -= heads
            _text(ax, 0, yy + 0.055, words, "small", style.SECONDARY, va="center_baseline")
            for row in rows:
                yy -= pitch
                yc = yy + pitch / 2
                name = row["name"] or row["feature_id"]
                _text(ax, name_w, yc, name, "small", style.INK, ha="right", va="center_baseline")
                value = float(row["census_nnz"]) / 1e6
                if value > 25:
                    raise ValueError(f"{name}: more non-zero values than the axis holds")
                bars.add_patch(Rectangle((0, yc - pitch * 0.3), 25, pitch * 0.6, facecolor=style.LANE,
                                         edgecolor="none", zorder=1))
                bars.add_patch(Rectangle((0, yc - pitch * 0.3), value, pitch * 0.6, facecolor=style.MUTED,
                                         edgecolor="none", zorder=2))
                for (policy, _, _, _), cx in zip(CASE_ROUTES, columns):
                    verdict = _cell(row, policy)
                    if verdict is None:
                        continue
                    if verdict == "tie":
                        _tie(ax, cx, yc, 4.0)
                    else:
                        D.verdict(ax, verdict, cx, yc, size=4.6)
                if all(_cell(row, policy) is None for policy, *_ in CASE_ROUTES):
                    _text(ax, (columns[0] + columns[-1]) / 2, yc, D.NOT_JUDGED, "small", style.SECONDARY,
                          ha="center", va="center_baseline")
        lowest = plot_top - height
        w, h = fig.get_size_inches()
        fig.text((x0 + name_w + 0.04 + bar_w / 2) / w, (lowest - 0.17) / h, "non-zero values (millions)",
                 fontsize=style.SIZE[style.AXIS_TITLE], color=style.SECONDARY, ha="center", va="top")
    # the verdicts' key, on one line under both blocks: the verdicts drawn, and what is not judged
    used = {_cell(r, policy) for r in shown for policy, *_ in CASE_ROUTES}
    bottom = lowest - 0.46
    left = LEFT + INDENT
    key = blank(fig, left, bottom, RIGHT - left, 0.12, xlim=(0, RIGHT - left), ylim=(0, 0.12))
    x = 0.0
    for verdict, draw_mark, words in (
            ("right", lambda a, xx: D.verdict(a, "right", xx, 0.06, 4.6), "on the gene at its place"),
            ("lost", lambda a, xx: D.verdict(a, "lost", xx, 0.06, 4.6), "lost"),
            ("tie", lambda a, xx: _tie(a, xx, 0.06, 4.0), "a tie"),
            ("another", lambda a, xx: D.verdict(a, "another", xx, 0.06, 4.6), "on another gene")):
        if verdict not in used:
            continue
        draw_mark(key, x + 0.04)
        _text(key, x + 0.11, 0.06, words, "small", style.SECONDARY, va="center_baseline")
        x += 0.11 + _width(fig, words, "small") + 0.14
    if None in used:
        _text(key, x + 0.06, 0.06, f"{D.NOT_JUDGED}: more or fewer than 1 gene at the old ID’s place", "small",
              style.SECONDARY, va="center_baseline")
    return bottom


# ---- the sheet ----------------------------------------------------------------------------------------------------


def _or_awaited(fig, letter: str, box: tuple[float, float, float, float], what: str, panel, *args) -> float:
    """Draw a panel (`panel(fig, *args)`); where a table it reads is awaited (`sources.Awaited`), take back what it drew
    and draw its letter and its frame, saying what it awaits (`panels.framed`). `box` is (left, right, top, bottom).
    Returns the height under the panel."""
    left, right, top, bottom = box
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
        framed(fig, left + INDENT, bottom + 0.2, right - left - INDENT - 0.05, top - bottom - 0.45, what)
        return bottom


NOMINAL = (1.6, 2.5, 2.35)
"""The heights the panels a to c take (inches), for the frame of a panel whose table is awaited."""
GAP = 0.17
"""The room between one panel's lowest line and the next panel's title."""


@style.printed
def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand from the top (inches from the sheet's lower left corner): each panel
    returns the height under its lowest line and the next stands `GAP` under it."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    fig.canvas.draw()  # a renderer, for the widths of words
    top = HEIGHT - 0.045
    for letter, what, panel, nominal in (("a", "the removed IDs’ classes", classes, NOMINAL[0]),
                                         ("b", "the policies on the held-out IDs", policies, NOMINAL[1]),
                                         ("c", "the named cases", cases, NOMINAL[2])):
        top = _or_awaited(fig, letter, (LEFT, RIGHT, top, top - nominal), what, panel, src, top) - GAP
    if top + GAP < style.MARGIN:
        raise ValueError(f"the panels run {style.MARGIN - top - GAP:.2f} in under the sheet")
    return fig
