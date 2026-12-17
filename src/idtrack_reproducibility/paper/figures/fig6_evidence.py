"""Figure 6: every answer shows its evidence, and each kind of evidence was tested. Both kinds of answer, one from
Ensembl's record and one from an inferred link, are judged by the sequence of the old gene.

- a, the opener and the sheet's largest panel: one old gene id and the gene of the target release, with the evidence
  that answers (Ensembl's gene history) and the three further kinds of evidence that support it, one row for each of
  the four kinds, and beside them a retired id that only the successor by transcripts carries on (`opening`);
- b, what became of the human gene IDs of the graph's first release, as one bar of the sheet's width, the part that
  only Ensembl's events of transcripts and translations carry on in the fill of a plain walk of them, the part of the
  ended ones with a current gene at their place hatched in grey (a fact of the genome, not a link) (`fates`);
- c, where only Ensembl's transcript events carry a retired id on: the events walked plainly beside IDTrack, judged
  by sequence, the block of the ids IDTrack answers first, the share right (partial credit for ties) and the ids
  named exactly right under separate headings, and the ids whose old sequence lies in no gene (`plain_walk`, which
  Extended Data Figure 10c draws with every block);
- d, where the record ends: what IDTrack names, judged by sequence, in three groups that each name their own
  denominator (the old sequence in one gene, the inferred answers, the old sequence in no gene), its right answers
  split into the successor by transcripts (by transcripts that kept their IDs) and inferred links; under the human
  row, the two inferred links judged apart by the sequence, and the identical place across a change of assembly
  judged by HGNC's record, the human nomenclature committee's (`ends`);
- e, retired gene IDs compared with Ensembl's REST service, split by whether the gene history records a successor,
  IDTrack's answers where it records none in the fills of what they rest on, as Extended Data Figure 8c draws them
  (`service`).

The sheet is one argument in two parts: what an answer shows (a, b), and how right each kind of evidence is (c to e).
The evidence group by group at the threshold fixed beforehand is Extended Data Figure 10a; the shares over lineages
of the routes of panel e are Extended Data Figure 8b and Figure 8b; the organisms on which nothing was developed
are Extended Data Figure 7g (`ed7_sequence.further`), beside the controls that decide whether an organism is
judged. The sheet is set in the sizes of print (`style.printed`): nothing under 6.5 pt, a panel's title 8 pt.

IDTrack's circle is filled throughout: every call here is asked from the release at which the old id was listed.

Sources: the experiments `record`, `sequence` and `tools` (docs/experiments), the stored cases of Figure 4
(`paper.cases`), and the table of analyses made after the held-out half was opened
(`results/paper/after_opening.tsv`).
"""
from __future__ import annotations

from pathlib import Path

from matplotlib.patches import Rectangle

from idtrack_reproducibility.paper import cases as C
from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper.figures import blank, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources
from idtrack_reproducibility.target import TARGET

__all__ = ["HEADLINE", "HEIGHT", "NAMED", "NAMED_PARTS", "OPEN", "PANELS", "WALK_BLOCKS", "draw", "ends", "fates",
           "opening", "plain_walk", "service"]

HEIGHT = 6.1
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 5
"""The lettered panels, a to e."""
HEADLINE = ("Every answer shows its evidence, and both kinds of answer, one from Ensembl's record and one from an "
            "inferred link, are judged by the sequence of the old gene.")
W = style.WIDTH
EDGE = 0.045
"""The sheet's margin on every side: nothing nearer the trim."""
NOTE = "note"
"""The size of the panels' words and notes: the sheet's smallest type."""

SUMMARY = "results/experiments/sequence/products/full/summary_{label}/"
SEALED_SUMMARY = "results/experiments/sealed/sequence/products/full/summary_{label}/"
CASES = SUMMARY + "item4_cases.tsv"
PRECISION = SEALED_SUMMARY + "item4_c_precision_sealed.tsv"
RECORD_ENDS = SEALED_SUMMARY + "item4_c_record_ends_sealed.tsv"
COHORTS = "results/experiments/record/homo_sapiens/facts_{label}_cohorts.tsv"
T2 = "after.sequence.tier2_"
"""The prefix of the rows of the table of analyses made after the opening on Ensembl's events of transcripts."""
WALK = T2 + "rule.both."
"""The prefix of the rows that judge the plain walk of Ensembl's transcript events and IDTrack on the same ids."""
HUMAN = ".homo_sapiens"
WALK_BLOCKS = (("where IDTrack answers", "answered"), ("every ID, answered or not", "lines"),
               ("where the successor by transcripts decides", "holder"), ("where its answer is the walk’s", "equal"))
"""The blocks of the plain walk beside IDTrack (`plain_walk`): the words of each and the word of its rows, the ids
IDTrack answers first. Figure 6c draws the first two, Extended Data Figure 10c all four."""
OPEN = {"silent": {"facecolor": style.PAPER, "edgecolor": style.INK, "linewidth": 0.6, "linestyle": (0, (1.6, 1.1))}}
"""The open box of a count of ids given no answer (a dashed edge in ink)."""

DEVELOPED = (("human", "homo_sapiens"), ("mouse", "mus_musculus"), ("pig", "sus_scrofa"),
             ("rhesus", "macaca_mulatta"), ("cynomolgus", "macaca_fascicularis"))
"""The five organisms development read, in the paper's order, by the words their keys use."""
BREAK = 0.045
"""How far the rule of an axis that does not start at zero runs on to the left of its first tick, for its break."""
PAST = 0.025
"""How far a hairline runs on past the end of an axis whose points stand near that end, so that a point at the end
stands on it."""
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
    """A gene at one release as a card (`draw.entry`): its name in bold, after the filled square of the answer on
    the card of the gene that answers; the card of the old gene carries no mark (the open ring is IDTrack given no
    release, and this call is given one). Returns the height of the rule under the card's head."""
    D.entry(ax, x, bottom, width, top - bottom, z=3)
    if answer:
        D.knot(ax, "answer", x + 0.07, top - 0.06, size=4.6, z=6)
    _t(ax, x + (0.13 if answer else INSET), top - 0.06, name, "tick", bold=True)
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
"""The four kinds of evidence an answer can rest on, in the paper's words (`draw.STATEMENTS`): the two tiers of the
record (Ensembl's gene history; the successor by transcripts, IDTrack's derivation from Ensembl's events of
transcripts and translations), the identical place and a shared identifier."""
ICON = 0.9
"""The size of a glyph of a kind of evidence in panel a (`draw.statement`: about 21 by 11 points): large enough to
read as a picture at print size."""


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


RIGHT_COLUMN = 3.69
"""Where the second example of panel a begins (inches from the sheet's left edge)."""
ROW = 0.32
"""The pitch of the four rows of panel a's cards: two lines of words and the tie under them."""
BETWEEN = 0.13
"""The room between the row that answers and the rows that support it, for the words that say so."""


def opening(fig, src: Sources, top: float, bottom: float) -> None:
    """Every answer shows its evidence. Left: a gene id of an earlier release and the gene of the target release, as
    two cards and four rows, one for each kind of evidence, each with its glyph at a size that reads (`ICON`;
    `cases_fig4.json`). The first row, under the words "answered by", is the evidence that answers: Ensembl's gene
    history, with its replacement and score, and the solid blue ribbon of the recorded link from card to card. The
    three rows under the words "supported by" are the further kinds of evidence, which agree: the gene holds the old
    gene's transcripts (the fill of the successor by transcripts between the cards); the old gene's place as it is to
    the new one's (`_place`: the two genes to scale where a glyph stands, or the glyph of the identical place where
    the two are identical; a fact of position, with no tie); both genes carry the same identifiers of other
    databases (a green line between the squares of that identifier). Right, apart by a gutter: a retired ID for
    which the gene history records no successor and whose transcript the successor by transcripts carries on to a
    current gene (the first case of its class in the sequence experiment's table of named cases), as two lines from the
    id: the gene history's, which ends on no gene, and the successor's, in its one fill, which ends on the gene."""
    y = _head(fig, "a", "Ensembl’s gene history names the successor; its transcripts, place and identifiers agree",
              EDGE, W - EDGE, top)
    height = y - bottom
    ax = _canvas(fig, 0.0, bottom, W, height)
    cases = C.load("fig4")
    try:
        case = src.table(CASES, organism="homo_sapiens", case="A_second_tier_only", rank="1")[0]
    except (sources.Awaited, IndexError):
        case = None
    if cases is None or case is None:
        D.awaiting(ax, "the cases of the illustrations (idtrack-repro paper cases)", frame=False)
        return
    st = cases["statements"]
    last = int(case["last_release"])
    years, _, _ = D.release_context("homo_sapiens", sorted({st["a"], st["b"], last, TARGET}))
    line1 = height - 0.07
    lead = style.LEAD["note"]
    # left: the evidence that answers and the three kinds that support it
    # the two cards, each as wide as its gene id asks, and between them the room of a glyph and the longest words
    xa, wa, wb = EDGE + 0.01, 1.02, 0.97
    xb = RIGHT_COLUMN - 0.14 - wb
    for x, cw, release in ((xa, wa, st["a"]), (xb, wb, st["b"])):
        _t(ax, x + cw / 2, line1, f"release {release}, {years[release]}", "note", color=style.SECONDARY,
           ha="center", va="center_baseline")
    card_top = line1 - 0.075
    first = card_top - 0.115 - 0.012 - ROW / 2  # under the rule of a card's head
    ys = [first] + [first - BETWEEN - (k + 1) * ROW for k in range(3)]
    card_bottom = ys[-1] - ROW / 2 - 0.012
    new = st["answer"]
    _card(ax, xa, card_bottom, wa, card_top, st["place"]["old"]["name"], answer=False)
    _card(ax, xb, card_bottom, wb, card_top, st["place"]["new"]["name"], answer=True)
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
    # the fourth row is the identifiers of other databases that both genes carry, evidence that bears the answer
    # out; "a shared identifier" names the kind of evidence that is tried only where the other three name no gene
    heads = dict(STATEMENTS, place=placed, keys="other databases’ IDs")
    facts = {"record": f"replaced at {replaced[0]['new_release']}, score {replaced[0]['score']:g}" if replaced
             else "the same ID",
             "content": None,
             "place": f"all {D.count(bases)} bases" if covered == bases else
             f"{D.count(covered)} of {D.count(bases)} bases",
             "keys": "carried by both genes"}
    m0, m1 = xa + wa, xb
    icon_x, words_x = m0 + 0.17, m0 + 0.34  # the glyph's centre, and where a row's words begin
    half = ICON * 11 / 72
    for kind, yy in zip(heads, ys):
        head, meaning = heads[kind], D.STATEMENTS[kind][1]
        D.tinted(ax, xa + 0.02, yy - ROW / 2 + 0.006, xb + wb - xa - 0.04, ROW - 0.012,
                 "grey" if meaning == "ink" else meaning, head, rounding=0.02, z=3.5)
        fact = facts[kind]
        upper = yy + ROW / 2 - 0.085  # the height of the row's first line of words, the tie under the second
        centre = upper - lead / 2  # the centre of its two lines, and of its glyph
        if kind == "place":  # a fact of position: no tie between the cards
            if relation == "identical":
                D.statement(ax, kind, icon_x, centre, size=ICON)
            else:
                _to_scale(ax, icon_x - half, icon_x + half, centre, st["place"]["old"], st["place"]["new"])
        else:
            _tier(ax, kind, m0, m1, yy - ROW / 2 + 0.036)
            D.statement(ax, kind, icon_x, centre + 0.01, size=ICON)
        head = D.wrap(fig, head, m1 - words_x - 0.01, NOTE, bold=True, vector=True)
        _t(ax, words_x, centre if "\n" in head else upper, head, "note", bold=True,
           va="center" if "\n" in head else "center_baseline")
        if fact:
            _t(ax, words_x, upper - lead, fact, "note", color=style.SECONDARY, va="center_baseline")
    # the first row answers and the three under it support the answer: said between the cards, over each
    mid = (m0 + m1) / 2
    _t(ax, mid, card_top - 0.06, "answered by", "note", style.SECONDARY, ha="center", va="center_baseline")
    _t(ax, mid, ys[0] - ROW / 2 - BETWEEN / 2, "supported by", "note", style.SECONDARY, ha="center",
       va="center_baseline")

    # right, separated by a gutter: where the gene history records no successor, the successor by transcripts carries
    # the id on; two lines from the id, each named over it
    xc, xr = RIGHT_COLUMN, W - EDGE
    n2 = int(case["transcripts"])
    y0 = line1
    _t(ax, xc, y0, "where the gene history", "note", bold=True, va="center_baseline")
    _t(ax, xc, y0 - lead, "records no successor", "note", bold=True, va="center_baseline")
    y_id = y0 - lead - 0.19
    _t(ax, xc + 0.12, y_id, case["old_name"] or case["gene_id"], "label", bold=True, va="center_baseline")
    if last != st["a"]:  # the releases are the cards' own: named again only where they differ
        _t(ax, xr, y_id, f"release {last}", "note", style.SECONDARY, ha="right", va="center_baseline")
    _t(ax, xc + 0.12, y_id - lead, case["gene_id"], "note", style.SECONDARY, va="center_baseline")
    stem = xc + 0.05
    lane_a, lane_b = y_id - lead - 0.3, y_id - lead - 0.66
    # the two lines leave the old id without a mark of their own: a stem from beside its name
    ax.plot([stem, stem], [y_id, lane_b], color=style.SECONDARY, linewidth=style.THREAD["context"], zorder=3,
            solid_capstyle="butt")
    x_lane, x_stop = stem + 0.07, xc + 0.42
    # the gene history's line leaves the old gene and ends on no gene
    _t(ax, x_lane, lane_a + 0.115, D.STATEMENTS["record"][0], "note", va="center_baseline")
    ax.plot([stem, x_stop], [lane_a, lane_a], color=style.INK, linewidth=style.THREAD["focus"], zorder=4,
            solid_capstyle="butt")
    D.knot(ax, "none", x_stop + 0.05, lane_a, size=5.2, z=6)
    _t(ax, x_stop + 0.13, lane_a, "no successor", "note", style.SECONDARY, va="center_baseline")
    # the successor by transcripts carries its transcript on to a current gene
    _t(ax, x_lane, lane_b + 0.115, D.STATEMENTS["content"][0], "note", va="center_baseline")
    ax.plot([stem, x_lane], [lane_b, lane_b], color=style.SECONDARY, linewidth=style.THREAD["context"], zorder=3)
    _tier(ax, "content", x_lane, x_stop, lane_b)
    D.knot(ax, "answer", x_stop + 0.05, lane_b, size=5.2, z=6)
    _t(ax, x_stop + 0.13, lane_b, case["name_at_target"], "label", bold=True, va="center_baseline")
    if TARGET != st["b"]:
        _t(ax, xr, lane_b, f"release {TARGET}", "note", style.SECONDARY, ha="right", va="center_baseline")
    _t(ax, x_stop + 0.13, lane_b - lead, case["gene_at_target"], "note", style.SECONDARY, va="center_baseline")
    _t(ax, x_stop + 0.13, lane_b - 2 * lead, "holds its transcript" if n2 == 1 else f"holds its {n2} transcripts",
       "note", style.SECONDARY, va="center_baseline")


# ---- b: the fates of the gene ids of the first release ---------------------------------------------------------------


def fates(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """What became of every human gene ID of the graph's first release at the target release, as one bar of the
    sheet's width: unchanged (grey, named on it); carried on to another ID by Ensembl's gene history (blue) or only
    by Ensembl's events of transcripts and translations walked plainly (the record's fate
    `replaced_by_transcript_record`, in the fill of such a walk, `draw.walked`), each a narrow part named over the bar
    at the end of a line that leads to it; ended with no successor (one open box under a bracket of its width, named
    under it), the part of them with a current gene at their place hatched grey inside that box and named beside the
    bracket's words. The hatching is grey: a current gene at an ID's place is a fact of the genome, not a link that
    IDTrack infers (whose fill is the hatched green of panel d)."""
    try:
        rows = src.table(COHORTS, cohort="first", unit="gene_id", stratum="all")
    except sources.Awaited as e:
        D.heading(fig, "b", "what became of the gene IDs", left, top, f"awaiting: {e.what}")
        return
    share = {r["fate"]: float(r["share"]) for r in rows}
    first = int(rows[0]["release"])
    years, _, _ = D.release_context("homo_sapiens", [first, TARGET])
    y = _head(fig, "b", src.words(
        f"{{record.fates_ended_share}} of the human gene IDs of {years[first]} ended with no successor",
        bare=f"what became of the human gene IDs of {years[first]}"), left, right, top)
    x0 = left + 0.16
    width, height = right - x0, y - bottom
    ax = _canvas(fig, x0, bottom, width, height)
    gene, second = share["replaced_gene_record"], share["replaced_by_transcript_record"]
    same, ended = share["same"], share["no_recorded_successor"]
    there = share["no_recorded_successor:gene_there"]
    x = _scale(0.0, width)
    lead = style.LEAD["note"]
    tall = 0.13
    yb = 0.02 + lead + 0.055  # the bar's foot, over the line of words under it
    mid = yb + tall / 2
    ax.add_patch(Rectangle((0.0, yb), x(same), tall, facecolor=style.LANE, edgecolor="none", zorder=3))
    carried = Rectangle((x(same), yb), x(gene), tall, facecolor=style.HISTORY, edgecolor="none", zorder=3)
    carried.set_gid("ground:record:gene history")
    ax.add_patch(carried)
    D.walked(ax, x(same + gene), yb, x(second), tall, z=3)
    c1 = x(same + gene + second)  # where the ended part begins
    ax.add_patch(Rectangle((c1, yb), width - c1, tall, facecolor=style.PAPER, edgecolor="none", zorder=3))
    # of the ended, those with a current gene at their place: the left of their box, hatched in grey
    there_part = Rectangle((c1, yb), x(there), tall, facecolor=style.ground("grey"), edgecolor=style.SECONDARY,
                           hatch="//////", linewidth=0.5, zorder=3.2)
    there_part.set_gid("ground:grey:with a current gene at their place")
    ax.add_patch(there_part)
    ax.add_patch(Rectangle((c1, yb), width - c1, tall, facecolor="none", edgecolor=style.SECONDARY, linewidth=0.5,
                           zorder=3.4))
    _t(ax, 0.05, mid, src.words("unchanged {record.fates_unchanged_share}", bare="unchanged"), "note",
       va="center_baseline")
    # the two narrow parts that Ensembl's record carries on, each named over the bar, a line leading to it
    over = yb + tall
    for k, (at, words) in enumerate((
            (x(same + gene / 2), src.words("carried on by Ensembl’s gene history {record.fates_gene_tier_points}%",
                                           bare="carried on by Ensembl’s gene history")),
            (x(same + gene + second / 2), src.words("by the events of transcripts and translations alone "
                                                    "{record.fates_second_tier_points}%",
                                                    bare="by the events of transcripts and translations alone")))):
        line = over + 0.075 + (1 - k) * lead
        ax.plot([at, at, x(same) - 0.05], [over + 0.008, line, line], color=style.SECONDARY, linewidth=0.5, zorder=4,
                solid_joinstyle="miter")
        _t(ax, x(same) - 0.08, line, words, "note", ha="right", va="center_baseline")
    # the ended part, named under a bracket of its width, and the hatched part of it beside those words
    below = yb - 0.024
    ax.plot([c1, c1, width, width], [below + 0.014, below, below, below + 0.014], color=style.SECONDARY,
            linewidth=0.5, zorder=4, solid_joinstyle="miter", clip_on=False)
    _t(ax, width, below - 0.065, src.words(
        "ended with no successor {record.fates_ended_share}; hatched, with a current gene at their place: "
        "{record.fates_ended_gene_at_place_points}% of all IDs",
        bare="ended with no successor; hatched, with a current gene at their place"), "note", ha="right",
       va="center_baseline")


# ---- c: Ensembl's transcript events walked plainly, beside IDTrack --------------------------------------------------


def plain_walk(fig, src: Sources, left: float, right: float, top: float, bottom: float, *, letter: str = "c",
               blocks=WALK_BLOCKS[:2], silent: bool = True, note: str | None = None, size: str = NOTE,
               inset: float = 0.16) -> None:
    """The retired human ids, across a change of assembly, for which the gene history names no successor and
    Ensembl's transcript events name one, judged where the sequence names one gene: the plain walk of those events
    (the careful route's square) and IDTrack (a filled circle), in one block of two lines for each of `blocks`
    (`WALK_BLOCKS`: the ids IDTrack answers; every id, answered or not; its answers decided by the successor by
    transcripts; its answers equal to the walk's). Under the first heading ("right, partial credit for ties"), each
    route's share right, a tie of k genes that includes the sequence's gene counting 1/k: a point with its interval
    on an axis from 50%, and its value; under the second ("exactly right"), the ids for which the route names exactly
    the sequence's gene, as a count of the block's ids. With `silent`, under the axis, the ids whose old sequence lies
    in no current gene as two bars of their count: the walk names a gene for every one of them (orange, a gene where
    none lies), IDTrack for a few (orange), and gives no gene for the rest (a dashed open box). Every number is a row
    of the table of analyses made after the opening. `letter` is the panel's letter, `note` a grey line under its
    title, `size` the size of its words, `inset` how far right of the letter its drawing begins. The key of the two
    marks says what the plain walk is."""
    y = _head(fig, letter, src.words(
        f"where IDTrack answers, it is right for {{aft:{WALK}answered_idtrack_right{HUMAN}}} of IDs and the plain "
        f"walk for {{aft:{WALK}answered_walk_right{HUMAN}}}"), left, right, top, note, "small")
    x0 = left + inset
    width, height = right - x0, y - bottom
    ax = _canvas(fig, x0, bottom, width, height)
    lead = style.LEAD[size]
    exact = max(D.measure(fig, src.words(f"{{aftk:{WALK}{key}_{route}_exact{HUMAN}}} of "
                                         f"{{aftn:{WALK}{key}_{route}_exact{HUMAN}}}"), size, vector=True)
                for _, key in blocks for route in ("walk", "idtrack"))
    heads = ("right, partial credit for ties", "exactly right")
    c_exact = width - 0.01  # the right end of the column of the ids named exactly
    c_val = c_exact - max(exact, D.measure(fig, heads[1], size, vector=True)) - 0.14  # and of the share right
    a0, a1 = 0.0, c_val - D.measure(fig, "100.0%", size, vector=True) - 0.07
    x = _scale(a0, a1, 0.5, 1.0)
    # the key of the two marks, which says what the plain walk is: on one line where the panel is wide enough
    key_y = height - 0.06
    key = (("careful", "the plain walk of transcript events"), ("idtrack", "IDTrack"))
    one_line = sum(0.09 + D.measure(fig, words, size, vector=True) for _, words in key) + 0.14 <= width
    kx = a0
    for k, (kind, words) in enumerate(key):
        ky = key_y if one_line else key_y - k * lead
        D.mark(ax, kx + 0.035, ky, kind, True, 3.2)
        t = _t(ax, kx + 0.09, ky, words, size, style.SECONDARY, va="center_baseline")
        kx += 0.09 + D.text_width(t) + 0.14 if one_line else 0.0
    head_y = key_y - (1 if one_line else 2) * lead - 0.03
    for at, words in zip((c_val, c_exact), heads):
        _t(ax, at, head_y, words, size, style.SECONDARY, ha="right", va="center_baseline")
    slot = lead * 1.05  # the room of one route's line
    yy = head_y - 0.045
    guides = []
    for words, key in blocks:
        yy -= lead * 0.55
        _t(ax, a0, yy, src.words(f"{words}, {{aftn:{WALK}{key}_walk_right{HUMAN}}} IDs"), size,
           va="center_baseline", bold=key == "answered")
        yy -= lead * 0.5
        for kind, route in (("careful", "walk"), ("idtrack", "idtrack")):
            name = f"{WALK}{key}_{route}_right{HUMAN}"
            r = src.after(name)
            ry = yy - slot / 2
            guides.append(ry)
            ax.plot([a0, a1 + PAST], [ry, ry], color=style.HAIRLINE, linewidth=0.4, zorder=1)
            _interval(ax, [x(max(r.low, 0.5)), x(r.high)], ry, style.ROUTE_GREY[kind])
            D.mark(ax, x(r.value), ry, kind, True, 3.3)
            ink = style.INK if kind == "idtrack" else style.SECONDARY
            _t(ax, c_val, ry, src.words("{aft:" + name + "}"), size, ha="right", va="center_baseline",
               bold=kind == "idtrack", color=ink)
            count = f"{WALK}{key}_{route}_exact{HUMAN}"
            _t(ax, c_exact, ry, src.words("{aftk:" + count + "} of {aftn:" + count + "}"), size, ha="right",
               va="center_baseline", color=ink)
            yy -= slot
        yy -= 0.02
    foot = yy - 0.005
    _axis(ax, a0, a1, foot, (0.5, 0.75, 1.0), ("50", "75", "100%"), lo=0.5, hi=1.0, broken=True, size=size)
    if not silent:
        return
    # the ids whose old sequence lies in no current gene: a gene named by the walk, and by IDTrack
    none, quiet, named = (src.after(f"{T2}{word}{HUMAN}")
                          for word in ("walk_no_gene", "idtrack_silent_walk_no_gene", "idtrack_answered_no_gene"))
    n, n_quiet, n_named = (int(round(r.k)) for r in (none, quiet, named))
    if n_quiet + n_named != n:
        raise ValueError(f"of {n} ids whose old sequence lies in no gene, IDTrack answers {n_named} and gives no "
                         f"gene for {n_quiet}")
    yy = foot - 0.035 - lead - 0.1
    _t(ax, a0, yy, src.words(f"old sequence in no current gene, {{aftk:{T2}walk_no_gene{HUMAN}}} IDs"), size,
       va="center_baseline")
    b0 = a0 + 0.1
    unit = 0.36 * width / n
    y_walk = yy - lead - 0.01
    y_call = y_walk - lead - 0.02
    D.mark(ax, a0 + 0.035, y_walk, "careful", True, 3.2)
    _bar(ax, b0, y_walk, n * unit, 0.065, "harm")
    _t(ax, b0 + n * unit + 0.06, y_walk, "names a gene for all", size, style.SECONDARY, va="center_baseline")
    D.mark(ax, a0 + 0.035, y_call, "idtrack", True, 3.2)
    _bar(ax, b0, y_call, n_named * unit, 0.065, "harm")
    _bar(ax, b0 + n_named * unit + 0.012, y_call, n_quiet * unit - 0.012, 0.065, "silent")
    _t(ax, b0 + n * unit + 0.06, y_call, src.words(f"gives no gene for {{aftk:{T2}idtrack_silent_walk_no_gene"
                                                    f"{HUMAN}}}"), size, va="center_baseline", bold=True)


# ---- d: where the record ends ----------------------------------------------------------------------------------------


LINKS = (("by a shared identifier", "after.sequence.shared_identifier_exact.homo_sapiens",
          "{{aft:{0}}} of {{aftn:{0}}}"),
         ("by the identical place", "after.sequence.place_exact.homo_sapiens", "{{aftk:{0}}} of {{aftn:{0}}}"),
         ("across assemblies, by HGNC’s record", "after.reliability.place_committees.homo_sapiens",
          "{{aftk:{0}}} of {{aftn:{0}}}"))
"""The inferred links of panel d's human row, each judged separately (rows of the table of analyses made after the
opening): its words, its row and how the row is printed. The first two are judged by the sequence, the column they
stand in (for the identical place an agreement, since the place and the sequence are not independent); the third is
IDTrack's own answers decided by the identical place across a change of assembly, judged by the nomenclature
committee's record (for human, HGNC's: `authority_record`), which is independent of the place."""


def ends(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """Where neither tier of Ensembl's record (the gene history, the events of transcripts and translations) carries
    an ID on, on held-out lineages, per organism, in three groups, each under a heading that names its own
    denominator. Of the IDs whose old sequence lies in exactly one current gene: the share IDTrack answers with that
    gene (the right gene: one definition with Extended Data Figure 7e and the text), its bar split by what the answer
    rests on (the successor by transcripts in its fill, which decides these answers by the transcripts' own IDs kept
    at later releases, not by a recorded event; an inferred link, hatched green: both named in the key under the
    plot), and the share it answers with another gene. Of its inferred answers: the share that agrees with that gene
    (a circle with its interval on an axis from 50%, and its value). Of the IDs whose old sequence lies in no gene:
    the share for which it gives no gene. Under the human row, the inferred links judged separately (`LINKS`; analyses
    after the opening). The title is what the panel draws for human, with the population of its number: the inferred
    answers where the old sequence lies in one gene. The heads of the second and third groups stand apart: the
    second's over its axis, the third's, the longer, right-aligned over its column."""
    y = _head(fig, "d", src.words(
        "where Ensembl’s record ends and the old sequence lies in one gene, "
        "{valc:sequence.inferred_right_human_share}% of IDTrack’s inferred human answers agree with it",
        bare="where Ensembl’s record ends and the old sequence lies in one gene, IDTrack’s inferred answers agree "
             "with it"), left, right, top)
    width = right - left
    height = y - bottom
    ax = _canvas(fig, left, bottom, width, height)
    try:
        reach = {r["organism"]: r for r in src.table(RECORD_ENDS, scope="all", fold="sealed")}
        prec = {r["organism"]: r for r in src.table(PRECISION, scope="all", fold="sealed")}
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    lead = style.LEAD[NOTE]
    value = D.measure(fig, "100.0%", NOTE, vector=True)
    label = 0.1 + D.measure(fig, "cynomolgus", "label", vector=True)
    a0 = label + 0.06
    c4 = width - 0.02  # the right ends of the four columns of values, from the right
    c3 = c4 - value - 0.19
    b1 = c3 - value - 0.05 - PAST
    b0 = b1 - 0.32
    c2 = b0 - 0.12
    c1 = c2 - D.measure(fig, "another", NOTE, vector=True) - 0.09
    a1 = c1 - value - 0.05
    xa, xb = _scale(a0, a1), _scale(b0, b1, 0.5, 1.0)
    # three groups, each named for its denominator over a rule of its width, and under it what each column counts
    h1 = height - 0.06
    h2, h3 = h1 - lead, h1 - 2 * lead - 0.035
    third = min(c3 + 0.1, c4 - D.measure(fig, "in no gene", NOTE, vector=True))  # the third group's rule under all
    # of its second line
    for x0, x1, at, first, second in ((a0, c2, None, "old sequence in one gene", None),
                                      (b0 - 0.04, c3, b1 + PAST, "inferred", "answers"),
                                      (third, c4, c4, "old sequence", "in no gene")):
        if second is None:
            _t(ax, (x0 + x1) / 2, h2, first, color=style.INK, ha="center", va="center_baseline")
        else:  # right-aligned at `at`: the second group's over its axis, clear of the third's longer words
            _t(ax, at, h1, first, color=style.INK, ha="right", va="center_baseline")
            _t(ax, at, h2, second, color=style.INK, ha="right", va="center_baseline")
        ax.plot([x0, x1], [h2 - 0.05] * 2, color=style.SECONDARY, linewidth=style.LINE, zorder=4)
    for x, words in ((c1, "right gene"), (c2, "another"), (c3, "agree"), (c4, "no answer")):
        _t(ax, x, h3 - 0.03, words, color=style.SECONDARY, ha="right", va="center_baseline")
    pitch, sub = 0.126, 0.11
    yy = h3 - 0.03 - 0.07
    for word, org in DEVELOPED:
        yy -= pitch / 2
        _t(ax, label, yy, word, "label", ha="right", va="center_baseline")
        ax.plot([a0, a1], [yy, yy], color=style.HAIRLINE, linewidth=0.4, zorder=1)
        ax.plot([b0, b1 + PAST], [yy, yy], color=style.HAIRLINE, linewidth=0.4, zorder=1)
        e, p = reach.get(org), prec.get(org)
        if e:
            # the right answers split by what they rest on: an inferred link (the precision table's exact inferred
            # answers, of the same ids) and, the rest of them, a derived link: the successor by transcripts decides
            # them, by the old gene's transcripts' own ids kept at later releases
            right_share = float(e["idtrack_reaches"])
            by_link = min(float(p["idtrack_exact"]) / float(p["one_gene"]), right_share) if p else 0.0
            _bar(ax, a0, yy, xa(right_share - by_link) - a0, 0.06, "derived")
            _bar(ax, xa(right_share - by_link), yy, xa(by_link) - a0, 0.06, "inferred")
            _t(ax, c1, yy, _pct(src, f"sequence.inferred_answers_{word}_share"), ha="right", va="center_baseline")
            _t(ax, c2, yy, _pct(src, f"sequence.inferred_another_gene_{word}_share"), ha="right",
               va="center_baseline")
        if p:
            _interval(ax, [xb(max(float(p["idtrack_exact_lower"]), 0.5)), xb(float(p["idtrack_exact_upper"]))], yy)
            D.mark(ax, xb(float(p["idtrack_exact_share"])), yy, "idtrack", True, 3.2)
            _t(ax, c3, yy, _pct(src, f"sequence.inferred_right_{word}_share"), ha="right", va="center_baseline",
               bold=org == "homo_sapiens")
            _t(ax, c4, yy, _pct(src, f"sequence.inferred_no_gene_{word}_share"), ha="right", va="center_baseline")
        yy -= pitch / 2
        if org != "homo_sapiens":
            continue
        for words, name, form in LINKS:  # the inferred links of the human row, judged separately
            r = src.after(name)
            yy -= sub / 2
            _t(ax, b0 - 0.07, yy, words, "small", style.SECONDARY, ha="right", va="center_baseline")
            ax.plot([b0, b1 + PAST], [yy, yy], color=style.HAIRLINE, linewidth=0.4, zorder=1)
            _interval(ax, [xb(max(r.low, 0.5)), xb(r.high)], yy, style.SECONDARY)
            D.mark(ax, xb(r.value), yy, "idtrack", True, 2.5, color=style.SECONDARY)
            _t(ax, b1 + PAST + 0.06, yy, src.words(form.format(name)), "small", style.SECONDARY,
               va="center_baseline")
            yy -= sub / 2
        yy -= 0.02
    foot = yy - 0.01
    _axis(ax, a0, a1, foot, (0, 1), ("0", "100%"))
    _axis(ax, b0, b1, foot, (0.5, 1.0), ("50", "100%"), lo=0.5, hi=1.0, broken=True)
    # the key of a bar's two parts, from the panel's left edge
    kx, ky = 0.0, foot - 0.035 - lead - 0.09
    for fill, words, wide in (("derived", "the successor by transcripts (kept transcript IDs)", 0.1),
                              ("inferred", "an inferred link", 0.12)):
        _bar(ax, kx, ky, wide, 0.055, fill)
        t = _t(ax, kx + wide + 0.04, ky, words, color=style.SECONDARY, va="center_baseline")
        kx += wide + 0.04 + D.text_width(t) + 0.14


# ---- e: retired gene ids beside Ensembl's REST service --------------------------------------------------------------

NAMED = "after.tools.no_successor.idtrack_names_gene"
"""The row of the IDs IDTrack names a gene for where the gene history records no successor; its parts by what the
answer rests on are `NAMED_PARTS`."""
NAMED_PARTS = ((".transcript_tier", "derived"), (".gene_tier", "record"), (".id_not_in_annotation", "record"))
"""The parts of `NAMED` and their fills, as Extended Data Figure 8c's strip draws them: the successor by transcripts in
its one fill; the gene history as a walk follows it and an ID its release's annotation lacks in the blue of Ensembl's
record, which panel e draws as one part (on its scale a part of a dozen IDs is thinner than a rule)."""
SEAM = 0.006
"""The hair of paper (inches) between the parts of IDTrack's bar in panel e, taken from the part before it, so that the
narrow part in the blue of the record reads apart from the successor's blue edge."""


def service(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """Retired human gene IDs, the held-out IDs of the comparison with other tools, judged by Ensembl's gene history
    and split by whether it records a successor (an analysis after the opening): Ensembl's REST service followed to
    its end (the careful route's square), the REST service queried once (the usual route's diamond) and IDTrack
    without inferred links (its circle, the last row, in bold), the rows named once at the left, in two blocks side by
    side on one scale, so that an ID is as long in one as in the other. Where the gene history records a successor:
    the IDs each route is right for, as a bar in the blue of Ensembl's record over the pale length of all those IDs,
    and their count. Where it records none: each route's bar of all those IDs, filled for the IDs it answers with a
    gene and an open dashed box for those it gives no answer, the count of the latter in the column; IDTrack's
    answers in the fills of what they rest on (`NAMED_PARTS`), the REST service's in grey (they are not split); the
    count the title names is written under IDTrack's filled part, outside the dashed box, at the end of a line that
    leads to it. The title says IDTrack is right about as often as the REST service followed to its end where the
    gene history records a successor (the paired difference's interval holds zero: the sheet does not draw where it
    does not), and what IDTrack adds where it records none."""
    difference = src.after("after.tools.successor.idtrack_minus_followed")
    if not difference.low <= 0 <= difference.high:
        raise ValueError("panel e's title says IDTrack is right about as often as the REST service followed to its "
                         f"end; their paired difference runs {difference.low} to {difference.high}")
    y = _head(fig, "e", src.words(
        "on IDs with a recorded successor, IDTrack is right about as often as Ensembl’s REST service followed to its "
        "end; on IDs without one, IDTrack names a gene for {aftk:" + NAMED + "}"), left, right, top)
    width = right - left
    height = y - bottom
    ax = _canvas(fig, left, bottom, width, height)
    routes = (("REST service, followed to its end", "careful", "followed"),
              ("REST service, queried once", "usual", "once"),
              ("IDTrack, without inferred links", "idtrack", "idtrack"))
    lead = style.LEAD[NOTE]

    def said(x: float, yy: float, words: str, **kw):
        return _t(ax, x, yy, words, va="center_baseline", **kw)

    def lines(name: str) -> tuple[float, float]:
        r = src.after(name)
        return float(r.k), float(r.n)

    one = [lines(f"after.tools.successor.{word}_right") for *_, word in routes]
    none = [lines(f"after.tools.no_successor.{word}_nothing") for *_, word in routes]
    named, _ = lines(NAMED)
    if named != none[2][1] - none[2][0]:
        raise ValueError("the IDs IDTrack names a gene for are not those it gives an answer")
    parts = [(lines(NAMED + part)[0], fill) for part, fill in NAMED_PARTS]
    if sum(k for k, _ in parts) != named:
        raise ValueError(f"the parts of {NAMED} by what they rest on do not sum to it")
    mk = 0.24  # the routes' marks, their names after them
    count = D.measure(fig, "0,000", NOTE, vector=True)
    b0 = mk + 0.09 + max(D.measure(fig, words, NOTE, bold=kind == "idtrack", vector=True)
                         for words, kind, _ in routes) + 0.12
    gap = 0.3  # between the two blocks
    unit = (width - 0.02 - b0 - 2 * (count + 0.06) - gap) / (one[0][1] + none[0][1])  # inches per ID
    e0 = b0 + one[0][1] * unit  # the end of the first block's bars
    v0 = e0 + 0.06 + count  # the right end of its counts
    b1 = v0 + gap
    e1 = b1 + none[0][1] * unit
    v1 = e1 + 0.06 + count
    head = height - 0.06
    said(b0, head, "the gene history records a successor", bold=True)
    said(b1, head, "it records none", bold=True)
    said(b0, head - lead - 0.01, src.words("{aftn:after.tools.successor.idtrack_right} IDs"), color=style.SECONDARY)
    said(b1, head - lead - 0.01, src.words("{aftn:after.tools.no_successor.idtrack_nothing} IDs"),
         color=style.SECONDARY)
    said(v0, head - lead - 0.01, "right", color=style.SECONDARY, ha="right")
    said(v1, head - lead - 0.01, "no answer", color=style.SECONDARY, ha="right")
    step, tall = 0.15, 0.085
    centres = [head - lead - 0.01 - 0.05 - (k + 0.5) * step for k in range(len(routes))]
    for yy, (words, kind, word), (k1, n1), (k0, n0) in zip(centres, routes, one, none):
        bold = kind == "idtrack"
        D.mark(ax, mk, yy, kind, kind != "usual", 3.4)
        said(mk + 0.09, yy, words, bold=bold)
        # where the gene history records a successor: the IDs the route is right for, of all of them
        _bar(ax, b0, yy, n1 * unit, tall, "track", z=1)
        _bar(ax, b0, yy, k1 * unit, tall, "record")
        said(v0, yy, src.words("{aftk:after.tools.successor." + word + "_right}"), ha="right", bold=bold)
        # where it records none: the IDs answered with a gene (IDTrack's in the fills of what they rest on), and the
        # open box of those given no answer
        answered = (n0 - k0) * unit
        if bold:  # the parts of one fill drawn as one, in the order of `NAMED_PARTS`, a hair of paper between them
            at = b1
            fills = list(dict.fromkeys(fill for _, fill in parts))
            for k, fill in enumerate(fills):
                size = sum(part for part, f in parts if f == fill) * unit
                _bar(ax, at, yy, size - (SEAM if k < len(fills) - 1 else 0.0), tall, fill)
                at += size
        else:
            _bar(ax, b1, yy, answered, tall, "grey")
        _bar(ax, b1 + answered + 0.012, yy, k0 * unit - 0.012, tall, "silent")
        said(v1, yy, src.words("{aftk:after.tools.no_successor." + word + "_nothing}"), ha="right", bold=bold)
    # what IDTrack adds, named under its filled part, outside the dashed box
    yy = centres[-1]
    at = b1 + named * unit / 2
    ax.plot([at, at, at + 0.07], [yy - tall / 2 - 0.008, yy - step * 0.78, yy - step * 0.78], color=style.INK,
            linewidth=0.5, zorder=5, solid_joinstyle="miter")
    said(at + 0.1, yy - step * 0.78, src.words("a gene for {aftk:" + NAMED + "}"), bold=True)


# ---- the sheet ------------------------------------------------------------------------------------------------------


ROW1, ROW2, ROW3 = 4.15, 3.35, 1.2
"""The heights (inches from the sheet's bottom) at which the first band (a), the second (b) and the third (c, d)
end; the fourth (e) runs to the sheet's foot."""
SPLIT = 1.94
"""Where panel c ends; panel d begins a gutter to its right."""
GUTTER = 0.08


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner), in the sizes of print
    (`style.printed`)."""
    src = Sources(repository, data)
    with style.printed():
        fig = style.figure(HEIGHT)
        fig.canvas.draw()  # a renderer, for the widths of words
        opening(fig, src, top=HEIGHT - 0.06, bottom=ROW1)
        fates(fig, src, left=EDGE, right=W - EDGE, top=ROW1 - GUTTER, bottom=ROW2)
        plain_walk(fig, src, left=EDGE, right=SPLIT, top=ROW2 - GUTTER, bottom=ROW3)
        ends(fig, src, left=SPLIT + GUTTER + 0.025, right=W - EDGE, top=ROW2 - GUTTER, bottom=ROW3)
        service(fig, src, left=EDGE, right=W - EDGE, top=ROW3 - GUTTER, bottom=EDGE)
    return fig
