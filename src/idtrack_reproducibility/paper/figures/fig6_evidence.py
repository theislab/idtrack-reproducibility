"""Figure 6: what each answer rests on. Every answer shows what it rests on, and both kinds of evidence, Ensembl's
record and an inferred link, are judged by the sequence of the old gene.

- a, the opener: one old gene id and the gene of the release asked, with the statement that answers (Ensembl's
  gene history) and the three facts that bear it out, one row for each of the four kinds of statement an answer can
  rest on, and a retired id that only the successor by transcripts carries on (`opening`);
- b, what became of the human gene ids of the graph's first release, as one bar (`fates`);
- c, where only Ensembl's transcript events carry a retired id on: the events walked plainly beside IDTrack, judged
  by sequence, and the ids whose old sequence lies in no gene (`plain_walk`, which Extended Data Figure 9c draws
  with every block);
- d, where the record ends: what an inferred link names, judged by sequence (`ends`);
- e, retired gene ids beside Ensembl's own service, split by whether the gene history names a successor (`service`);
- f, the evidence kind by kind, each with its truth (`kinds`).

The sheet is one argument in two parts: what an answer shows (a, b), and how right each kind of evidence is (c to f).
The organisms on which nothing was developed are Extended Data Figure 7g (`ed7_sequence.further`), beside the
controls that decide whether an organism is judged.

IDTrack's circle is filled throughout: every call here is asked from the release at which the old id was listed.

Sources: the experiments `record`, `sequence`, `tools`, `contests`, `reliability` and `recount` (docs/experiments),
the stored cases of Figures 2 and 4 (`paper.cases`), and the table of analyses made after the held-out half was
opened (`results/paper/after_opening.tsv`).
"""
from __future__ import annotations

from pathlib import Path

from matplotlib.patches import Rectangle

from idtrack_reproducibility.paper import cases as C
from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper.figures import blank, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources
from idtrack_reproducibility.paper.keys.record import ORGANISM_JUDGED
from idtrack_reproducibility.target import TARGET

__all__ = ["HEADLINE", "HEIGHT", "OPEN", "PANELS", "WALK_BLOCKS", "draw", "ends", "fates", "kinds", "opening",
           "plain_walk", "service"]

HEIGHT = 6.10
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 6
"""The lettered panels, a to f."""
HEADLINE = ("Every answer shows what it rests on, and both kinds of evidence, Ensembl's record and an inferred link, "
            "are judged by the sequence of the old gene.")
W = style.WIDTH
EDGE = 0.045
"""The sheet's margin on every side: nothing nearer the trim."""
NOTE = "note"
"""The size of the panels' words and notes (5.6 pt): the sheet's smallest type."""

SUMMARY = "results/experiments/sequence/products/full/summary_{label}/"
SEALED_SUMMARY = "results/experiments/sealed/sequence/products/full/summary_{label}/"
CASES = SUMMARY + "item4_cases.tsv"
PRECISION = SEALED_SUMMARY + "item4_c_precision_sealed.tsv"
RECORD_ENDS = SEALED_SUMMARY + "item4_c_record_ends_sealed.tsv"
COHORTS = "results/experiments/record/homo_sapiens/facts_{label}_cohorts.tsv"
FOLLOWED = "results/experiments/sealed/tools/tables/followed_sealed.tsv"
BY_KIND = "results/experiments/sealed/reliability/{label}/tables/reliability_by_kind_sealed.tsv"
CONTEST = "results/experiments/sealed/contests/{label}/outcomes/{contest}_{relation}_sealed.tsv"
HOLDER = "after.contests.holder.homo_sapiens."
"""The prefix of the rows of the table of analyses made after the opening that pool, over every class of place, the
held-out human answers decided by the successor by transcripts (the bands of Extended Data Figure 9a)."""
T2 = "after.sequence.tier2_"
"""The prefix of the rows of the table of analyses made after the opening on the record of transcripts."""
WALK = T2 + "rule.both."
"""The prefix of the rows that judge the plain walk of Ensembl's transcript events and IDTrack on the same ids."""
HUMAN = ".homo_sapiens"
WALK_BLOCKS = (("every id, answered or not", "lines"), ("where IDTrack answers", "answered"),
               ("where the successor by transcripts decides", "holder"), ("where its answer is the walk’s", "equal"))
"""The blocks of the plain walk beside IDTrack (`plain_walk`): the words of each and the word of its rows. Figure 6c
draws the first two, Extended Data Figure 9c all four."""
OPEN = {"silent": {"facecolor": style.PAPER, "edgecolor": style.INK, "linewidth": 0.6, "linestyle": (0, (1.6, 1.1))}}
"""The open box of a count of ids left without an answer (a dashed edge in ink)."""

DEVELOPED = (("human", "homo_sapiens"), ("mouse", "mus_musculus"), ("pig", "sus_scrofa"),
             ("rhesus", "macaca_mulatta"), ("cynomolgus", "macaca_fascicularis"))
"""The five organisms development read, in the paper's order, by the words their keys use."""
SAMPLE = {"organism": "homo_sapiens", "subset": "a1+astar", "block": "history", "half": "sealed"}
"""The held-out questions on retired human gene ids of the comparison with other tools (the rows the keys read)."""
BREAK = 0.045
"""How far the rule of an axis that does not start at zero runs on to the left of its first tick, for its break."""
PAST = 0.025
"""How far a track runs on past the end of an axis whose points stand near that end, so that a point at the end
stands on the track."""
INSET = 0.035
"""How far right of a card's left edge the words of panel a's cards begin."""


# ---- private helpers: text measured and broken, a panel's canvas in inches, bars and units ----------------------


def _head(fig, letter: str, title: str, left: float, right: float, top: float, note: str | None = None,
          size: str = NOTE) -> float:
    """A panel's heading (`draw.heading`) with its title and note broken to the panel's width; returns the height
    under it."""
    room = right - left - 0.16 - 0.01
    y = D.heading(fig, letter, D.wrap(fig, title, room, "title", True, vector=True), left, top)
    if note:
        y = D.note(fig, D.wrap(fig, note, room, size, vector=True), left + 0.16, y - 0.012, size=size)
    return y


def _canvas(fig, left: float, bottom: float, width: float, height: float):
    """A blank axis whose data units are inches from its own lower left corner."""
    return blank(fig, left, bottom, width, height, xlim=(0, width), ylim=(0, height))


def _t(ax, x: float, y: float, text: str, size: str = NOTE, color: str = style.INK, ha: str = "left",
       va: str = "center", bold: bool = False, z: float = 6):
    """Words on a canvas whose units are inches. With `va` "center_baseline" the words stand on a baseline half a
    capital's height under y, whatever their letters: the words of one row share one baseline."""
    if va == "center_baseline":
        va, y = "baseline", y - 0.36 * style.SIZE[size] / 72
    return ax.text(x, y, text, fontsize=style.SIZE[size], color=color, ha=ha, va=va,
                   fontweight="bold" if bold else "normal", zorder=z, linespacing=1.12)


def _bar(ax, x: float, y: float, length: float, height: float, fill: str, z: float = 3) -> None:
    """A bar from (x, y - height / 2) to the right: "record" (solid blue: Ensembl's gene history), "derived" (the one
    fill of the successor by transcripts, pale blue with a blue edge: a derived link), "inferred" (hatched
    green on its tint: an inferred link), "harm" (orange: another gene), "track" (an axis's pale track), "grey" (a
    route that reads no history, or the part not read right), "ink", or the open box of a count of ids left
    without an answer (`OPEN`)."""
    if length <= 0:
        return
    if fill == "derived":
        D.successor(ax, x, y - height / 2, length, height, z=z).set_gid("ground:record:derived link")
        return
    kw = {"record": {"facecolor": style.HISTORY, "edgecolor": "none"},
          "inferred": {"facecolor": style.ground("inferred"), "edgecolor": style.EXTERNAL, "hatch": "//////",
                       "linewidth": 0.5},
          "harm": {"facecolor": style.HARM, "edgecolor": "none"},
          "track": {"facecolor": style.LANE, "edgecolor": "none"},
          "grey": {"facecolor": style.MUTED, "edgecolor": "none"},
          "ink": {"facecolor": style.INK, "edgecolor": "none"}, **OPEN}[fill]
    ax.add_patch(Rectangle((x, y - height / 2), length, height, zorder=z, **kw))


def _scale(x0: float, x1: float, lo: float = 0.0, hi: float = 1.0):
    return lambda v: x0 + (v - lo) / (hi - lo) * (x1 - x0)


def _axis(ax, x0: float, x1: float, y: float, ticks, labels, lo: float = 0.0, hi: float = 1.0,
          broken: bool = False, size: str = NOTE) -> None:
    """A horizontal axis on a canvas: its rule from x0 to x1 at height y, ticks at `ticks` with their labels under
    them; `broken` marks an axis that does not start at zero: its rule runs on a little to the left of its first tick,
    and the break stands there."""
    ax.plot([x0 - (BREAK if broken else 0.0), x1], [y, y], color=style.SECONDARY, linewidth=style.LINE, zorder=4,
            solid_capstyle="butt", clip_on=False)
    for v, text in zip(ticks, labels):
        x = x0 + (v - lo) / (hi - lo) * (x1 - x0)
        ax.plot([x, x], [y, y - 0.025], color=style.SECONDARY, linewidth=style.LINE, zorder=4)
        _t(ax, x, y - 0.035, text, size, style.SECONDARY, ha="center", va="top")
    if broken:
        for dx in (-0.009, 0.009):
            ax.plot([x0 - 0.024 + dx - 0.008, x0 - 0.024 + dx + 0.008], [y - 0.017, y + 0.017], color=style.SECONDARY,
                    linewidth=style.LINE, zorder=5, clip_on=False)


def _interval(ax, xs, y: float, color: str = style.INK) -> None:
    ax.plot(xs, [y, y], color=color, linewidth=style.LINE, zorder=5, solid_capstyle="butt")
    for x in xs:
        ax.plot([x, x], [y - 0.013, y + 0.013], color=color, linewidth=style.LINE, zorder=5)


def _pct(src: Sources, key: str) -> str:
    """A share key's central value as a percentage, for a column of values."""
    return src.words("{valc:" + key + "}%", bare="")


# ---- a: the opener ---------------------------------------------------------------------------------------------------


def _card(ax, x: float, bottom: float, width: float, top: float, name: str, answer: bool) -> float:
    """A gene at one release as a card (`draw.entry`): its name in bold after the mark of the identifier asked (an
    open ring) or of the answer (a filled square). Returns the height of the rule under the card's head."""
    D.entry(ax, x, bottom, width, top - bottom, z=3)
    D.knot(ax, "answer" if answer else "read", x + 0.07, top - 0.06, size=4.6, z=6)
    _t(ax, x + 0.13, top - 0.06, name, "tick", bold=True)
    ax.plot([x + 0.04, x + width - 0.04], [top - 0.115] * 2, color=style.HAIRLINE, linewidth=style.LINE, zorder=5)
    return top - 0.115


def _cell(ax, x: float, y: float, lines, size: str = "small") -> None:
    """One or two lines of text in a card's band, centred on the band's height y."""
    if len(lines) == 1:
        _t(ax, x, y, lines[0], size)
    else:
        half = style.LEAD[size] / 2
        _t(ax, x, y + half, lines[0], size)
        _t(ax, x, y - half, lines[1], size)


STATEMENTS = tuple((kind, words) for kind, (words, _) in D.STATEMENTS.items())
"""The four kinds of statement an answer can rest on, in the paper's words (`draw.STATEMENTS`): the two tiers of the
record (Ensembl's gene history; the successor by transcripts, IDTrack's derivation from Ensembl's events of
transcripts and translations), the identical place and a shared identifier."""
ICON = 0.9
"""The size of a statement's glyph in panels a and f (`draw.statement`: about 21 by 11 points): large enough to read
as a picture at print size."""


def _place(old: dict, new: dict, covered: int) -> tuple[str, str]:
    """What the place of an old gene is to the place of the gene of the release asked, and its words. `identical`:
    the same region, strand, first and last base, the one relation that is the statement of the identical place
    (`draw.STATEMENTS`). Any other relation is a fact of position: `inside` (every base of the old gene lies in the
    new one, whose ends are others) or `shared` (the two share bases)."""
    if (old["region"], old["strand"]) != (new["region"], new["strand"]) or not covered:
        raise ValueError("the two genes of the worked example share no base")
    if (old["start"], old["end"]) == (new["start"], new["end"]):
        return "identical", D.STATEMENTS["place"][0]
    if new["start"] <= old["start"] and old["end"] <= new["end"]:
        return "inside", "inside the new gene"
    return "shared", "overlaps the new gene"


def _to_scale(ax, x0: float, x1: float, y: float, old: dict, new: dict, height: float = 0.115) -> None:
    """Two genes' places to scale from x0 to x1 about the height y, in the marks of the statement of place
    (`draw.statement`): the old gene in the muted grey over the gene of the release asked in ink, the old gene's
    first and last base carried down by dotted lines. A fact of position, drawn where a statement's glyph stands."""
    first, last = min(old["start"], new["start"]), max(old["end"], new["end"])
    x = _scale(x0, x1, first, last + 1)
    bar = 0.3 * height
    for gene, yy, color in ((old, y + height / 2 - bar, style.MUTED), (new, y - height / 2, style.INK)):
        ax.add_patch(Rectangle((x(gene["start"]), yy), x(gene["end"] + 1) - x(gene["start"]), bar, facecolor=color,
                               edgecolor="none", zorder=5))
    for base in (old["start"], old["end"] + 1):
        line, = ax.plot([x(base)] * 2, [y - height / 2 - 0.012, y + height / 2 + 0.012], color=style.INK,
                        linewidth=0.5, zorder=6)
        line.set_dashes((1.0, 0.9))


def _tier(ax, kind: str, x0: float, x1: float, y: float) -> None:
    """What ties two cards in a row of panel a, from x0 to x1 at height y: Ensembl's gene history a solid blue
    ribbon, the link that answers; the successor by transcripts its one fill (`draw.successor`) on a band of the
    paper's white; an identifier of another database that both genes carry, a green line between the filled green
    squares of that identifier (a fact that bears the answer out: no link is inferred here, so nothing is
    hatched)."""
    if kind == "record":
        D.ribbon(ax, [x0, x1], [y, y], "record", "path", z=4)
    elif kind == "content":
        h, gap = style.RIBBON["path"] / 72, 0.016
        # the paper's white over and under the bar, so that its pale fill reads on a row of the record's tint as it
        # does in the key
        ax.add_patch(Rectangle((x0, y - h / 2 - gap), x1 - x0, h + 2 * gap, facecolor=style.PAPER, edgecolor="none",
                               zorder=3.9))
        D.successor(ax, x0, y - h / 2, x1 - x0, h, z=4)
    elif kind == "keys":
        ax.plot([x0 + 0.03, x1 - 0.03], [y, y], color=style.EXTERNAL, linewidth=1.1, zorder=4, solid_capstyle="butt")
        for xk in (x0 + 0.03, x1 - 0.03):
            D.knot(ax, "answer_external", xk, y, size=4.2, z=6)
    else:
        raise ValueError(f"no tie of {kind!r}")


RIGHT_COLUMN = 3.36
"""Where the right column of the first band begins (inches from the sheet's left edge): the second example of panel a
and, under it, panel b's title."""


def opening(fig, src: Sources, top: float, bottom: float) -> float:
    """Every answer shows what it rests on. Left: a gene id of an earlier release and the gene of the release asked,
    as two cards and four rows, one for each kind of statement an answer can rest on, each with its glyph at a size
    that reads (`ICON`; `cases_fig4.json`). The first row is the statement that answers: Ensembl's gene history, with
    its replacement and score, and the solid blue ribbon of the recorded link from card to card. The three rows
    under it are facts that bear the answer out, bracketed and named so at the left: the gene holds the old gene's
    transcripts (the fill of the successor by transcripts between the cards); the old gene's place as it is to the new
    one's (`_place`: the two genes to scale where a glyph stands, or the glyph of the identical place where the two
    are identical; a fact of position, with no tie); both genes carry the same identifiers of other databases (a
    green line between the squares of that identifier). Right, apart by a gutter: a retired id whose gene history
    names no successor and whose transcript the successor by transcripts carries on to a gene of today (the first
    case of its class in the sequence experiment's table of named cases). Returns the height (inches from the
    sheet's bottom) under the right example, where panel b begins."""
    y = _head(fig, "a", "Ensembl’s gene history names the successor, and three facts bear it out", EDGE, W - EDGE,
              top)
    height = y - bottom
    ax = _canvas(fig, 0.0, bottom, W, height)
    cases = C.load("fig4")
    try:
        case = src.table(CASES, organism="homo_sapiens", case="A_second_tier_only", rank="1")[0]
    except (sources.Awaited, IndexError):
        case = None
    if cases is None or case is None:
        D.awaiting(ax, "the cases of the illustrations (idtrack-repro paper cases)", frame=False)
        return bottom + height - 0.7
    st = cases["statements"]
    last = int(case["last_release"])
    years, _, _ = D.release_context("homo_sapiens", sorted({st["a"], st["b"], last, TARGET}))
    line1 = height - 0.05
    lead = style.LEAD["note"]
    # left: the statement that answers and the three facts that bear it out
    # the two cards, each as wide as its gene id asks, and between them the room of a glyph and the longest fact
    xa, wa, xb, wb = 0.17, 0.88, 2.33, 0.85
    for x, cw, release in ((xa, wa, st["a"]), (xb, wb, st["b"])):
        _t(ax, x + cw / 2, line1, f"release {release}, {years[release]}", "note", color=style.SECONDARY,
           ha="center")
    card_top, card_bottom = line1 - 0.065, 0.02
    new = st["answer"]
    rule = _card(ax, xa, card_bottom, wa, card_top, st["place"]["old"]["name"], answer=False)
    _card(ax, xb, card_bottom, wb, card_top, st["place"]["new"]["name"], answer=True)
    pitch = (rule - card_bottom - 0.012) / 4
    ys = [rule - 0.006 - (k + 0.5) * pitch for k in range(4)]
    replaced = [s for s in st["record"]["steps"] if s["reason"] == "replaced"]
    held = st["content"]["held_by"].get(new.split(".")[0], 0)
    covered = st["place"]["covered_by"].get(new.split(".")[0], 0)
    n_tx = st["content"]["transcripts"]

    def place(side: str):
        p = st["place"][side]
        return f"chromosome {p['region']}", f"{p['start'] / 1e6:.2f}–{p['end'] / 1e6:.2f} Mb"

    def keys(side: str):
        k = st["keys"][side]
        return "NCBI gene " + ", ".join(k["NCBI gene"]), "UniProt " + ", ".join(k["UniProt"])

    for x, side, gene, content in ((xa, "old", st["old"], f"its {n_tx} transcripts"),
                                   (xb, "new", new, f"holds {held} of them")):
        for yy, lines in zip(ys, ((gene,), (content,), place(side), keys(side))):
            _cell(ax, x + INSET, yy, lines, "note")
    bases = st["place"]["bases_of_old"]
    relation, placed = _place(st["place"]["old"], st["place"]["new"], covered)
    heads = dict(STATEMENTS, place=placed)
    facts = {"record": f"replaced at {replaced[0]['new_release']}, score {replaced[0]['score']:g}" if replaced
             else "the same id",
             "content": None,
             "place": f"all {D.count(bases)} bases" if covered == bases else
             f"{D.count(covered)} of {D.count(bases)} bases",
             "keys": "held by both genes"}
    m0, m1 = xa + wa, xb
    icon_x, words_x = m0 + 0.15, m0 + 0.305  # the glyph's centre, and where a row's words begin
    half = ICON * 11 / 72
    for kind, yy in zip(heads, ys):
        head, meaning = heads[kind], D.STATEMENTS[kind][1]
        D.tinted(ax, xa + 0.02, yy - pitch / 2 + 0.006, xb + wb - xa - 0.04, pitch - 0.012,
                 "grey" if meaning == "ink" else meaning, head, rounding=0.02, z=3.5)
        fact = facts[kind]
        upper = yy + pitch / 2 - 0.075  # the height of the row's first line of words
        centre = upper - lead / 2  # the centre of its two lines, and of its glyph
        if kind == "place":  # a fact of position: no tie between the cards
            if relation == "identical":
                D.statement(ax, kind, icon_x, centre, size=ICON)
            else:
                _to_scale(ax, icon_x - half, icon_x + half, centre, st["place"]["old"], st["place"]["new"])
        else:
            _tier(ax, kind, m0, m1, yy - pitch / 2 + 0.055)
            D.statement(ax, kind, icon_x, centre, size=ICON)
        head = D.wrap(fig, head, m1 - words_x - 0.01, NOTE, bold=True, vector=True)
        _t(ax, words_x, centre if "\n" in head else upper, head, "note", bold=True)
        if fact:
            _t(ax, words_x, upper - lead, fact, "note", color=style.SECONDARY)
    # the first row answers; the three under it bear the answer out: named at the left of the old gene's card
    bx = xa - 0.035
    for words, rows_, color in (("answers", ys[:1], style.HISTORY), ("bear it out", ys[1:], style.SECONDARY)):
        b_top, b_bottom = max(rows_) + pitch / 2 - 0.014, min(rows_) - pitch / 2 + 0.014
        ax.plot([bx + 0.022, bx, bx, bx + 0.022], [b_top, b_top, b_bottom, b_bottom], color=color, linewidth=0.7,
                zorder=5, solid_joinstyle="miter")
        ax.text(bx - 0.04, (b_top + b_bottom) / 2, words, rotation=90, fontsize=style.SIZE["note"], color=color,
                ha="center", va="center", zorder=6)
    # right, apart by a gutter: where the gene history is silent, the successor by transcripts carries the id on
    cw2, cw3 = 0.75, 0.76  # the widths of the old gene's card and of today's
    xc, xd = RIGHT_COLUMN, W - EDGE - cw3
    _t(ax, (xc + xd + cw3) / 2, line1, "where the gene history names no successor", "note", bold=True, ha="center")
    line2 = line1 - lead - 0.005
    for x, cw, release in ((xc, cw2, last), (xd, cw3, TARGET)):
        _t(ax, x + cw / 2, line2, f"release {release}, {years[release]}", "note", color=style.SECONDARY,
           ha="center")
    top2 = line2 - 0.065
    pitch2 = 0.27
    bottom2 = top2 - 0.115 - 2 * pitch2 - 0.012
    rule2 = _card(ax, xc, bottom2, cw2, top2, case["old_name"] or case["gene_id"], answer=False)
    _card(ax, xd, bottom2, cw3, top2, case["name_at_target"], answer=True)
    ys2 = [rule2 - 0.006 - (k + 0.5) * pitch2 for k in range(2)]
    n2 = int(case["transcripts"])
    for x, lines in ((xc, ((case["gene_id"],), (f"its {n2} transcript" + ("" if n2 == 1 else "s"),))),
                     (xd, ((case["gene_at_target"],), ("holds it" if n2 == 1 else "holds them",)))):
        for yy, text in zip(ys2, lines):
            _cell(ax, x + INSET, yy, text, "note")
    m2, m3 = xc + cw2, xd
    for kind, yy in zip(("record", "content"), ys2):
        D.tinted(ax, xc + 0.02, yy - pitch2 / 2 + 0.006, xd + cw3 - xc - 0.04, pitch2 - 0.012, "history",
                 dict(STATEMENTS)[kind], rounding=0.02, z=3.5)
        D.statement(ax, kind, (m2 + m3) / 2, yy + 0.055, size=0.72)
    # the gene history's line leaves the old gene and ends in nothing found, short of the gene of today
    yy = ys2[0] - 0.075
    ax.plot([m2, m2 + 0.11], [yy, yy], color=style.INK, linewidth=style.THREAD["focus"], zorder=4,
            solid_capstyle="butt")
    D.knot(ax, "none", m2 + 0.155, yy, size=5.0, z=6)
    _tier(ax, "content", m2, m3, ys2[1] - 0.075)
    return bottom + bottom2


# ---- b: the fates of the gene ids of the first release ----------------------------------------------------------------


def fates(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """What became of every human gene id of the graph's first release, today, as one bar: unchanged (the pale grey
    of a track); carried on by Ensembl's record to another id, by the gene history (blue) or only by the derived
    successor, the successor by transcripts (its one fill), named with their points on two lines over a bracket of
    their width; ended with no recorded successor (one open box, named under a bracket of its width), the part of
    them with a gene at their place today hatched green inside that box."""
    try:
        rows = src.table(COHORTS, cohort="first", unit="gene_id", stratum="all")
    except sources.Awaited as e:
        D.heading(fig, "b", "what became of the gene ids", left, top, f"awaiting: {e.what}")
        return
    share = {r["fate"]: float(r["share"]) for r in rows}
    first = int(rows[0]["release"])
    years, _, _ = D.release_context("homo_sapiens", [first, TARGET])
    y = _head(fig, "b", src.words(
        f"{{record.fates_ended_share}} of human ids of {years[first]} end with no successor in either tier",
        bare=f"what became of the human gene ids of {years[first]}"), left, right, top)
    x0 = left + 0.16
    width, height = right - x0, y - bottom
    ax = _canvas(fig, x0, bottom, width, height)
    gene, second = share["replaced_gene_record"], share["replaced_by_transcript_record"]
    same, ended = share["same"], share["no_recorded_successor"]
    there = share["no_recorded_successor:gene_there"]
    x = _scale(0.0, width)
    tall = 0.11
    line = height - 0.095  # the carried part, named on two lines over the bar
    yb = line - 0.12 - tall
    mid = yb + tall / 2
    ax.add_patch(Rectangle((0.0, yb), x(same), tall, facecolor=style.LANE, edgecolor="none", zorder=3))
    carried = Rectangle((x(same), yb), x(gene), tall, facecolor=style.HISTORY, edgecolor="none", zorder=3)
    carried.set_gid("ground:record:gene history")
    ax.add_patch(carried)
    D.successor(ax, x(same + gene), yb, x(second), tall, z=3).set_gid("ground:record:transcripts")
    c0, c1 = x(same), x(same + gene + second)  # where the carried part begins, and where the ended part does
    ax.add_patch(Rectangle((c1, yb), width - c1, tall, facecolor=style.PAPER, edgecolor="none", zorder=3))
    # of the ended, those with a gene at their place today: the left of their box
    there_part = Rectangle((c1, yb), x(there), tall, facecolor=style.ground("inferred"), edgecolor=style.EXTERNAL,
                           hatch="//////", linewidth=0.5, zorder=3.2)
    there_part.set_gid("ground:inferred:with a gene at their place")
    ax.add_patch(there_part)
    ax.add_patch(Rectangle((c1, yb), width - c1, tall, facecolor="none", edgecolor=style.SECONDARY, linewidth=0.5,
                           zorder=3.4))
    _t(ax, 0.04, mid, src.words("unchanged {record.fates_unchanged_share}", bare="unchanged"), "small",
       va="center_baseline")
    # the record's part, named with its two tiers over a bracket of its width
    over, below = yb + tall + 0.024, yb - 0.024
    ax.plot([c0, c0, c1, c1], [over - 0.014, over, over, over - 0.014], color=style.SECONDARY, linewidth=0.5,
            zorder=4, solid_joinstyle="miter")
    _t(ax, width, line, src.words(
        "carried on {record.fates_carried_share}: {record.fates_gene_tier_points} by the gene history,\n"
        "{record.fates_second_tier_points} by the derived successor",
        bare="carried on: by the gene history,\nby the derived successor"), "small", ha="right", va="center")
    # the ended part, named under a bracket of its width
    ax.plot([c1, c1, width, width], [below + 0.014, below, below, below + 0.014], color=style.SECONDARY,
            linewidth=0.5, zorder=4, solid_joinstyle="miter", clip_on=False)
    _t(ax, width, below - 0.05, src.words(
        "ended {record.fates_ended_share}: {record.fates_ended_gene_at_place_points} with a gene at their place",
        bare="ended: most with a gene at their place"), "small", ha="right", va="center_baseline")


# ---- c: Ensembl's transcript events walked plainly, beside IDTrack --------------------------------------------------


def plain_walk(fig, src: Sources, left: float, right: float, top: float, bottom: float, *, letter: str = "c",
               blocks=WALK_BLOCKS[:2], silent: bool = True,
               note: str = "retired human ids; plain walk: Ensembl’s transcript events alone",
               size: str = NOTE, inset: float = 0.16) -> None:
    """The retired human ids, across a change of assembly, that the gene history leaves without a successor and
    Ensembl's transcript events carry on, judged where the sequence names one gene (a tie of k genes that holds it
    counting 1/k): the plain walk of those events (a dark square) and IDTrack (a circle), each a point with its
    interval on an axis from 50 %, in one lane for each of `blocks` (`WALK_BLOCKS`: every id, answered or not, where
    each route's line also says for how many ids it names exactly the sequence's gene; the ids IDTrack answers; its
    answers decided by the successor by transcripts; its answers equal to the walk's). With `silent`,
    under the axis, the ids whose old sequence lies in no gene of today as two bars of their count: the walk names
    a gene for every one of them (orange, a gene where none lies), IDTrack for a few (orange), and is silent on the
    rest (a dashed open box). Every number is a row of the table of analyses made after the opening. `letter` is the
    panel's letter, `note` the grey line under its title, which names the ids and says what the plain walk is, `size`
    the size of its words, `inset` how far right of the letter its drawing begins."""
    y = _head(fig, letter, src.words(
        f"where IDTrack answers, it is right for {{aft:{WALK}answered_idtrack_right{HUMAN}}}†; the plain walk, "
        f"{{aft:{WALK}answered_walk_right{HUMAN}}}†"), left, right, top, note, "small")
    x0 = left + inset
    width, height = right - x0, y - bottom
    ax = _canvas(fig, x0, bottom, width, height)
    lead = style.LEAD[size]
    a0, a1, c_val = 0.0, width - 0.44, width - 0.02
    x = _scale(a0, a1, 0.5, 1.0)
    key_y = height - 0.055
    kx = a0
    for kind, words in (("careful", "the plain walk"), ("idtrack", "IDTrack")):
        D.mark(ax, kx + 0.03, key_y, kind, True, 3.0)
        t = _t(ax, kx + 0.08, key_y, words, size, style.SECONDARY, va="center_baseline")
        kx += 0.08 + D.text_width(t) + 0.14
    _t(ax, c_val, key_y, "right†", size, style.SECONDARY, ha="right", va="center_baseline")
    under = 0.13 + ((lead + 0.31) if silent else 0.0)  # the axis's labels, and the bars of the silent ids
    marks = [2 for _ in blocks]
    room = key_y - 0.085 - under - len(blocks) * (lead + 0.014 + 0.022)  # for the routes' marks and the gaps
    slot = min(0.096, (room - 0.03 * len(blocks)) / sum(marks))  # the room of one route's mark in a lane
    lanes = [slot * k + 0.022 for k in marks]
    gap = min(0.085, (room - slot * sum(marks)) / len(blocks))
    yy = key_y - 0.085 + gap
    lane_bottom = yy
    for (words, key), tall in zip(blocks, lanes):
        yy -= gap
        routes = (("careful", "walk"), ("idtrack", "idtrack"))
        _t(ax, a0, yy, src.words(f"{words}, {{aftn:{WALK}{key}_walk_right{HUMAN}}} judged"), size, va="top",
           bold=key == "answered")
        lane_top = yy - lead - 0.014
        lane_bottom = lane_top - tall
        ax.add_patch(Rectangle((a0, lane_bottom), a1 - a0, tall, facecolor=style.LANE, edgecolor="none", zorder=1))
        for k, (kind, route) in enumerate(routes):
            name = f"{WALK}{key}_{route}_right{HUMAN}"
            r = src.after(name)
            ry = lane_top - 0.011 - slot * (k + 0.5)
            _interval(ax, [x(max(r.low, 0.5)), x(r.high)], ry, style.ROUTE_GREY[kind])
            D.mark(ax, x(r.value), ry, kind, True, 3.2)
            _t(ax, c_val, ry, src.words("{aft:" + name + "}"), size, ha="right", va="center_baseline",
               bold=kind == "idtrack", color=style.INK if kind == "idtrack" else style.SECONDARY)
            if key == "lines":  # over every id, also the ids for which the route names exactly the sequence's gene
                exact = f"{WALK}{key}_{route}_exact{HUMAN}"
                _t(ax, a1 - 0.04, ry, src.words("exactly, {aftk:" + exact + "} of {aftn:" + exact + "}†"), size,
                   ha="right", va="center_baseline", color=style.INK if kind == "idtrack" else style.SECONDARY)
        yy = lane_bottom
    foot = lane_bottom - 0.01
    _axis(ax, a0, a1, foot, (0.5, 0.75, 1.0), ("50", "75", "100%"), lo=0.5, hi=1.0, broken=True, size=size)
    if not silent:
        return
    # the ids whose old sequence lies in no gene of today: a gene named by the walk, and by IDTrack
    none, quiet, named = (src.after(f"{T2}{word}{HUMAN}")
                          for word in ("walk_no_gene", "idtrack_silent_walk_no_gene", "idtrack_answered_no_gene"))
    n, n_quiet, n_named = (int(round(r.k)) for r in (none, quiet, named))
    if n_quiet + n_named != n:
        raise ValueError(f"of {n} ids whose old sequence lies in no gene, IDTrack answers {n_named} and is silent on "
                         f"{n_quiet}")
    yy = foot - 0.035 - lead - 0.055
    _t(ax, a0, yy, src.words(f"old sequence in no gene of today, {{aftk:{T2}walk_no_gene{HUMAN}}}†"), size, va="top")
    b0 = a0 + 0.1
    unit = 0.46 * (a1 - a0) / n
    y_walk = yy - lead - 0.014 - 0.05
    y_call = y_walk - 0.11
    D.mark(ax, a0 + 0.03, y_walk, "careful", True, 3.0)
    _bar(ax, b0, y_walk, n * unit, 0.06, "harm")
    _t(ax, b0 + n * unit + 0.06, y_walk, "names a gene for all", size, style.SECONDARY, va="center_baseline")
    D.mark(ax, a0 + 0.03, y_call, "idtrack", True, 3.0)
    _bar(ax, b0, y_call, n_named * unit, 0.06, "harm")
    _bar(ax, b0 + n_named * unit + 0.012, y_call, n_quiet * unit - 0.012, 0.06, "silent")
    _t(ax, b0 + n * unit + 0.06, y_call, src.words(f"silent on {{aftk:{T2}idtrack_silent_walk_no_gene{HUMAN}}}"),
       size, va="center_baseline", bold=True)


# ---- d: where the record ends ------------------------------------------------------------------------------------------


LINKS = (("by a shared identifier", "after.sequence.shared_identifier_exact.homo_sapiens",
          "{{aft:{0}}} of {{aftn:{0}}}†"),
         ("by the identical place", "after.sequence.place_exact.homo_sapiens", "{{aftk:{0}}} of {{aftn:{0}}}†"))
"""The two inferred links of panel d's human row, each judged apart by the sequence (rows of the table of analyses
made after the opening): its words, its row and how the row is printed."""


def ends(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """Where neither Ensembl's gene history nor the successor by transcripts names a successor, on held-out
    lineages: per organism, of the ids whose old sequence lies in exactly one gene of today, the share IDTrack
    answers with that gene (the right gene: one definition with Extended Data Figure 7e and the text), its bar split
    by what the answer rests on (a derived link, the fill of the successor by transcripts, which decides these
    answers by the transcripts' own ids kept at later releases; an inferred link, hatched green: both named in the
    key under the column's head); of its inferred answers,
    the share that agrees with that gene (a circle with its interval on an axis from 50 %, and its value); the share
    of the ids it answers with another gene; and, of the ids whose sequence lies in no gene, the share it leaves
    unanswered. Under the human row, the two inferred links that the sequence judges apart (analyses after the
    opening, one dagger each). The title is what the panel draws for human."""
    y = _head(fig, "d", src.words(
        "where the record ends, {valc:sequence.inferred_right_human_share}% of IDTrack’s inferred human answers "
        "agree with the sequence", bare="where the record ends, IDTrack’s inferred answers agree with the sequence"),
        left, right, top)
    width = right - left
    height = y - bottom
    ax = _canvas(fig, left, bottom, width, height)
    try:
        reach = {r["organism"]: r for r in src.table(RECORD_ENDS, scope="all", fold="sealed")}
        prec = {r["organism"]: r for r in src.table(PRECISION, scope="all", fold="sealed")}
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    label, a0, a1 = 0.58, 0.63, 1.06
    c1 = a1 + 0.26
    b0, b1 = c1 + 0.065, c1 + 0.405
    c2 = c1 + 0.68
    c4 = width - 0.02
    c3 = c4 - 0.35
    xa, xb = _scale(a0, a1), _scale(b0, b1, 0.5, 1.0)
    lead = style.LEAD[NOTE]
    h1 = height - 0.05
    h2 = h1 - lead
    _t(ax, c1, h1, "right gene", color=style.SECONDARY, ha="right", va="center_baseline")
    kx = c1  # the key of a bar's two parts, set from the column's right end
    for fill, words, wide in (("inferred", "inferred link", 0.1), ("derived", "derived link", 0.08)):
        t = _t(ax, kx, h2, words, color=style.SECONDARY, ha="right", va="center_baseline")
        kx -= D.text_width(t) + 0.03 + wide
        _bar(ax, kx, h2, wide, 0.04, fill)
        kx -= 0.055
    _t(ax, c2, h1, "inferred answers", color=style.SECONDARY, ha="right", va="center_baseline")
    _t(ax, c2, h2, "that agree", color=style.SECONDARY, ha="right", va="center_baseline")
    _t(ax, c3, h1, "another", color=style.SECONDARY, ha="right", va="center_baseline")
    _t(ax, c3, h2, "gene", color=style.SECONDARY, ha="right", va="center_baseline")
    _t(ax, c4, h1, "no gene:", color=style.SECONDARY, ha="right", va="center_baseline")
    _t(ax, c4, h2, "silent", color=style.SECONDARY, ha="right", va="center_baseline")
    pitch, sub = 0.148, 0.112
    yy = h2 - 0.045
    for word, org in DEVELOPED:
        yy -= pitch / 2
        _t(ax, label, yy, word, "tick", ha="right", va="center_baseline")
        _bar(ax, a0, yy, a1 - a0, 0.056, "track", z=1)
        _bar(ax, b0, yy, b1 - b0 + PAST, 0.056, "track", z=1)
        e, p = reach.get(org), prec.get(org)
        if e:
            # the right answers split by what they rest on: an inferred link (the precision table's exact inferred
            # answers, of the same ids) and, the rest of them, a derived link: the successor by transcripts decides
            # them, by the old gene's transcripts' own ids kept at later releases
            right_share = float(e["idtrack_reaches"])
            by_link = min(float(p["idtrack_exact"]) / float(p["one_gene"]), right_share) if p else 0.0
            _bar(ax, a0, yy, xa(right_share - by_link) - a0, 0.04, "derived")
            _bar(ax, xa(right_share - by_link), yy, xa(by_link) - a0, 0.04, "inferred")
            _t(ax, c1, yy, _pct(src, f"sequence.inferred_answers_{word}_share"), ha="right", va="center_baseline")
            _t(ax, c3, yy, _pct(src, f"sequence.inferred_another_gene_{word}_share"), ha="right",
               va="center_baseline")
        if p:
            _interval(ax, [xb(max(float(p["idtrack_exact_lower"]), 0.5)), xb(float(p["idtrack_exact_upper"]))], yy)
            D.mark(ax, xb(float(p["idtrack_exact_share"])), yy, "idtrack", True, 3.0)
            _t(ax, c2, yy, _pct(src, f"sequence.inferred_right_{word}_share"), ha="right", va="center_baseline")
            _t(ax, c4, yy, _pct(src, f"sequence.inferred_no_gene_{word}_share"), ha="right", va="center_baseline")
        yy -= pitch / 2
        if org != "homo_sapiens":
            continue
        for words, name, form in LINKS:  # the two inferred links of the human row, judged apart
            r = src.after(name)
            yy -= sub / 2
            _t(ax, b0 - 0.05, yy, words, "small", style.SECONDARY, ha="right", va="center_baseline")
            _bar(ax, b0, yy, b1 - b0 + PAST, 0.04, "track", z=1)
            _interval(ax, [xb(max(r.low, 0.5)), xb(r.high)], yy, style.SECONDARY)
            D.mark(ax, xb(r.value), yy, "idtrack", True, 2.3, color=style.SECONDARY)
            _t(ax, b1 + 0.085, yy, src.words(form.format(name)), "small", style.SECONDARY, va="center_baseline")
            yy -= sub / 2
        yy -= 0.012
    foot = yy - 0.008
    _axis(ax, a0, a1, foot, (0, 1), ("0", "100%"))
    _axis(ax, b0, b1, foot, (0.5, 1.0), ("50", "100%"), lo=0.5, hi=1.0, broken=True)


# ---- e: retired gene ids beside Ensembl's own service ----------------------------------------------------------------


def service(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """Retired human gene ids, the held-out questions of the comparison with other tools, judged by Ensembl's gene
    history: Ensembl's service followed to its end, IDTrack without inferred links, the service asked once, each by
    its mark, in three blocks of bars. First, over lineages (a question that is not determined counting as not
    right), the share each route does not read right (a complement from zero) with its share right, and the paired
    difference between the first two beside their values. Then the lines of the same questions, split by whether the
    gene history names a successor (an analysis after the opening, †; lineages and lines do not add up to one
    another): where it names one, the lines each route reads right, as bars of all those lines in the blue of
    Ensembl's record; where it names none, each route's bar of all those lines, filled for the lines it answers and
    an open dashed box for those it answers with nothing, the count of the latter in the column, and the count the
    title names written in IDTrack's box. The title is the agreement where the gene history names a successor and
    what IDTrack adds where it names none."""
    y = _head(fig, "e", src.words(
        "where the gene history names a successor, IDTrack and Ensembl’s service agree; where none, IDTrack names "
        "a gene for {aftk:after.tools.no_successor.idtrack_names_gene}†",
        bare="IDTrack without inferred links beside Ensembl’s service followed to its end"), left, right, top)
    width = right - left
    height = y - bottom
    ax = _canvas(fig, left, bottom, width, height)
    try:
        rates = {r["route"]: r for r in src.table(FOLLOWED, **SAMPLE)}
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    idtrack = f"idtrack_{sources.LABEL}_recorded"
    routes = (("service, to its end", "careful", "rest_followed", "tools.service_followed_share", "followed"),
              ("IDTrack, without\ninferred links", "idtrack", idtrack, "tools.idtrack_recorded_share", "idtrack"),
              ("service, asked once", "usual", "rest_one", "tools.service_once_share", "once"))
    label, mk, b0, b1, c_val = 0.92, 0.985, 1.06, 2.2, width - 0.02
    lead = style.LEAD[NOTE]

    def said(x: float, yy: float, words: str, **kw):
        return _t(ax, x, yy, words, va="center_baseline", **kw)

    # ---- over lineages: not right (a bar from zero) and right, with the paired difference of the first two
    pitch = 0.185
    t1 = b0 + 0.5  # the end of the first block's axis, of 10 %
    x = _scale(b0, t1, 0.0, 0.1)
    h1 = height - 0.06
    said(0.16, h1, "lineages, by Ensembl’s gene history", color=style.SECONDARY)
    said((b0 + t1) / 2, h1 - lead, "not right", color=style.SECONDARY, ha="center")
    c1 = t1 + 0.4
    said(c1, h1 - lead, "right", color=style.SECONDARY, ha="right")
    ys = [h1 - lead - 0.03 - (k + 0.5) * pitch for k in range(len(routes))]
    for yy, (words, kind, route, key, _) in zip(ys, routes):
        bold = kind == "idtrack"
        _t(ax, label, yy, words, ha="right", bold=bold)
        D.mark(ax, mk, yy, kind, kind != "usual", 3.2)
        _bar(ax, b0, yy, t1 - b0, 0.07, "track", z=1)
        _bar(ax, b0, yy, min(x(1 - float(rates[route]["rate_und_wrong"])), t1) - b0, 0.07,
             "ink" if bold else "grey")
        said(c1, yy, _pct(src, key), ha="right", bold=bold)
    # the paired difference between the service followed and IDTrack, beside their values
    bx = c1 + 0.05
    ax.plot([bx, bx + 0.025, bx + 0.025, bx], [ys[0], ys[0], ys[1], ys[1]], color=style.SECONDARY,
            linewidth=style.LINE, zorder=4)
    ym = (ys[0] + ys[1]) / 2
    said(bx + 0.06, ym + lead / 2, src.words("{valc:table1.retired_ids.margin} points", bare=""),
         color=style.SECONDARY)
    said(bx + 0.06, ym - lead / 2, src.words("({vallow:table1.retired_ids.margin} to "
                                             "{valhigh:table1.retired_ids.margin})", bare=""),
         color=style.SECONDARY)
    foot = ys[-1] - pitch / 2 + 0.02
    _axis(ax, b0, t1, foot, (0, 0.05, 0.1), ("0", "5", "10%"), lo=0.0, hi=0.1)

    # ---- over lines, by whether the gene history names a successor: the routes by their marks
    def block(top_: float, words: str, head: str, rows_, silent: bool) -> float:
        """A block of three bars of all the lines of `words`, the routes by their marks in the order of the first
        block; `rows_` gives each route's (filled part, the rest, what is printed, what is written in its box).
        With `silent` the rest is the open box of the lines a route answers with nothing; without, the bar is the
        lines read right, in the blue of Ensembl's record on a track. Returns the height under the block."""
        step, tall = 0.135, 0.095
        said(c_val, top_, head, color=style.SECONDARY, ha="right")
        centres = [top_ - 0.045 - (k + 0.5) * step for k in range(len(routes))]
        _t(ax, label, centres[1], words, ha="right", color=style.SECONDARY)
        for yy, (_, kind, *_), (filled, open_, printed, written) in zip(centres, routes, rows_):
            bold = kind == "idtrack"
            D.mark(ax, mk, yy, kind, kind != "usual", 3.2)
            length = (b1 - b0) * filled / (filled + open_)
            if silent:
                _bar(ax, b0, yy, length, tall, "ink" if bold else "grey")
                _bar(ax, b0 + length + 0.012, yy, b1 - b0 - length - 0.012, tall, "silent")
                if written:
                    said(b0 + length + 0.04, yy, written, bold=True)
            else:
                _bar(ax, b0, yy, b1 - b0, tall, "track", z=1)
                _bar(ax, b0, yy, length, tall, "record")
            said(c_val, yy, printed, ha="right", bold=bold)
        return centres[-1] - step / 2

    def lines(name: str) -> tuple[float, float]:
        r = src.after(name)
        return float(r.k), float(r.n)

    one = [lines(f"after.tools.successor.{word}_right") for *_, word in routes]
    none = [lines(f"after.tools.no_successor.{word}_nothing") for *_, word in routes]
    named, _ = lines("after.tools.no_successor.idtrack_names_gene")
    if named != none[1][1] - none[1][0]:
        raise ValueError("the lines IDTrack names a gene for are not those it does not answer with nothing")
    under = block(foot - 0.2, src.words(
        "the gene history\nnames a successor:\n{aftn:after.tools.successor.idtrack_right} lines†"), "right",
        [(k, n - k, src.words("{aftk:after.tools.successor." + word + "_right}"), "")
         for (k, n), (*_, word) in zip(one, routes)], silent=False)
    block(under - 0.085, src.words(
        "the gene history\nnames none:\n{aftn:after.tools.no_successor.walk_nothing} lines†"), "nothing",
        [(n - k, k, src.words("{aftk:after.tools.no_successor." + word + "_nothing}"),
          src.words("names a gene for {aftk:after.tools.no_successor.idtrack_names_gene}†")
          if word == "idtrack" else "") for (k, n), (*_, word) in zip(none, routes)], silent=True)


# ---- f: the evidence, kind by kind ----------------------------------------------------------------------------------


TRUTH_WORDS = {"committees": "authorities"}
"""The words a truth of panel f is named by on the sheet, where they differ from its name in the tables."""
SCOPES = (("within", "within one assembly"), ("across", "through a change of assembly"))
"""The two relations of the assemblies of the bands of the successor by transcripts (`HOLDER`), in the paper's
words."""


def kinds(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """IDTrack's held-out human answers grouped by what decides them, each with its truth named at the row's right: a
    point with its interval on an axis from 50 % with the bar of the contests; where fewer than thirty units judge a
    row, no point: "too few" in its place and its count in the column of values. Each kind of evidence heads its
    rows, with its statement's glyph at the size of panel a's (`ICON`); a truth of the nomenclature authorities'
    records is named "authorities". The answers
    decided by the successor by transcripts and judged by the authorities are drawn over every class of place
    together, the bands of Extended Data Figure 9a (rows of the table of analyses made after the opening, †), and the
    title states the band that holds at the bar: one whose interval's lower end is at the bar or above."""
    bar = src.raw("contests.bar")
    bands = {scope: src.after(HOLDER + scope) for scope, _ in SCOPES}
    held = [(scope, words) for scope, words in SCOPES if bar is None or bands[scope].low >= float(bar)] or \
        [SCOPES[0]]
    y = _head(fig, "f", src.words("the successor by transcripts is right for " + " and ".join(
        f"{{aftk:{HOLDER}{scope}}}† of {{aftn:{HOLDER}{scope}}} answers {words}" for scope, words in held)),
        left, right, top)
    width = right - left
    height = y - bottom - 0.02
    ax = _canvas(fig, left, bottom, width, height)

    def contest(name: str, relation: str, cls: str):
        return src.table(CONTEST.format(label=sources.LABEL, contest=name, relation=relation),
                         organism="homo_sapiens", truth="committees", half="sealed", cls=cls)[0]

    try:
        by_kind = {(r["decided_by"], r["relation"], r["truth"]): r
                   for r in src.table(BY_KIND, organism="homo_sapiens", half="sealed")}
        groups = (
            ("content", D.STATEMENTS["content"][0], (
                ("within one", bands["within"], HOLDER + "within", "committees"),
                ("through a change", bands["across"], HOLDER + "across", "committees"),
                ("within one", by_kind[("content", "same", "sequence")], "engine.holder", "sequence"))),
            ("place", D.STATEMENTS["place"][0], (
                ("through a change", contest("identical_place", "chain", "place_where_record_silent"),
                 "fig4.situations.ends.chain", "committees"),
                ("within one", contest("identical_place", "same", "place_where_record_silent"),
                 "fig4.situations.ends.same", "committees"))),
            ("keys", D.STATEMENTS["keys"][0], (
                ("within one", by_kind[("shared_identifier", "same", "sequence")],
                 "engine.record_ends.shared_identifier", "sequence"),)))
    except (sources.Awaited, IndexError, KeyError) as e:
        D.awaiting(ax, getattr(e, "what", str(e)), frame=False)
        return
    g0, label, a0, a1, c_val, c_judge = 0.35, 0.81, 0.87, 1.31, 1.37, width - 0.02
    x = _scale(a0, a1, 0.5, 1.0)
    head = height - 0.05
    lines = sum(1 + len(rows) for _, _, rows in groups)
    pitch = min(0.17, (head - 0.03 - 0.17) / (lines + 0.6 * (len(groups) - 1)))
    _t(ax, label, head, "assembly", color=style.SECONDARY, ha="right", va="center_baseline")
    _t(ax, c_judge, head, "judged by", color=style.SECONDARY, ha="right", va="center_baseline")
    yy = head - 0.03
    spans = []  # of each group, the heights between which its rows stand: the bar's line runs along them
    for n, (kind, words, rows) in enumerate(groups):
        yy -= pitch * (1.6 if n else 1.0)
        D.statement(ax, kind, 0.17, yy + 0.012, size=ICON)
        _t(ax, g0, yy, words, va="center_baseline", bold=True)
        spans.append((yy - pitch * 0.55, yy - pitch * (len(rows) + 0.45)))
        for row_words, row, key, truth in rows:
            yy -= pitch
            _t(ax, label, yy, row_words, ha="right", va="center_baseline")
            if key.startswith("after."):  # a band: a row of the table of analyses made after the opening
                units, share, low, high = int(row.n), row.value, row.low, row.high
                value = src.words("{aft:" + key + "}†")
            else:
                units = int(float(row.get("judged_units") or 0))
                lo_col, hi_col = ("lineage_low", "lineage_high") if truth == "sequence" else ("low", "high")
                if units >= ORGANISM_JUDGED:
                    share, low, high = float(row["share"]), float(row[lo_col]), float(row[hi_col])
                    value = _pct(src, key)
            if units >= ORGANISM_JUDGED:
                _bar(ax, a0, yy + 0.012, a1 - a0 + PAST, 0.044, "track", z=1)
                _interval(ax, [x(max(low, 0.5)), x(high)], yy + 0.012)
                D.mark(ax, x(share), yy + 0.012, "idtrack", True, 3.0)
                _t(ax, c_val, yy, value, va="center_baseline")
            else:  # no track and no point: the words stand left of the bar's line, the count where a share would
                _t(ax, a0, yy, "too few", color=style.SECONDARY, va="center_baseline")
                _t(ax, c_val, yy, src.words("{valk:" + key + "} of {valn:" + key + "}", bare=""),
                   color=style.SECONDARY, va="center_baseline")
            _t(ax, c_judge, yy, TRUTH_WORDS.get(truth, truth), color=style.SECONDARY, ha="right",
               va="center_baseline")
    foot = yy - pitch / 2 + 0.012
    if bar is not None:
        bx = x(float(bar))
        for upper, lower in spans:
            ax.plot([bx, bx], [lower, upper], color=style.SECONDARY, linewidth=style.LINE, dashes=(2.0, 1.6),
                    zorder=2)
        _t(ax, bx, head, f"the bar, {D.percent(float(bar), 0)}", color=style.SECONDARY, ha="center",
           va="center_baseline")
    _axis(ax, a0, a1, foot, (0.5, 0.75, 1.0), ("50", "75", "100%"), lo=0.5, hi=1.0, broken=True)


# ---- the sheet ------------------------------------------------------------------------------------------------------


ROW1, ROW2 = 4.20, 2.40
"""The heights (inches from the sheet's bottom) at which the first band (a, with b under its right example) and the
second (c, d) end; the third (e, f) runs to the sheet's foot."""
SPLIT = 2.3
"""Where panel c ends; panel d begins a gutter to its right."""
THIRD = 2.84
"""Where panel e ends; panel f begins a gutter to its right."""
GUTTER = 0.08


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    fig.canvas.draw()  # a renderer, for the widths of words
    under = opening(fig, src, top=HEIGHT - 0.06, bottom=ROW1)
    fates(fig, src, left=RIGHT_COLUMN - 0.14, right=W - EDGE, top=under - 0.075, bottom=ROW1)
    plain_walk(fig, src, left=EDGE, right=SPLIT, top=ROW1 - GUTTER, bottom=ROW2)
    ends(fig, src, left=SPLIT + GUTTER, right=W - EDGE, top=ROW1 - GUTTER, bottom=ROW2)
    service(fig, src, left=EDGE, right=THIRD, top=ROW2 - GUTTER, bottom=EDGE)
    kinds(fig, src, left=THIRD + GUTTER, right=W - EDGE, top=ROW2 - GUTTER, bottom=EDGE)
    return fig
