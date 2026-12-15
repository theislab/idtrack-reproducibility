"""Figure 6: what each answer rests on. Every answer shows what it rests on, and both kinds of evidence, Ensembl's
record and an inferred link, are judged by the sequence of the old gene.

- a, the opener: one old gene id and the gene of the release asked, with what is true of the pair for each of the
  four kinds of statement an answer can rest on, and a retired id that only the successor by transcripts carries on
  (`opening`);
- b, what became of the human gene ids of the graph's first release, as one bar (`fates`);
- c, where only Ensembl's transcript events carry a retired id on: the events walked plainly beside IDTrack, judged
  by sequence, and the ids whose old sequence lies in no gene (`plain_walk`, which Extended Data Figure 9c draws
  with every block);
- d, where the record ends: what an inferred link names, judged by sequence (`ends`);
- e, the organisms on which nothing was developed, judged by rules fixed beforehand (`organisms`);
- f, retired gene ids beside Ensembl's own service, split by whether the gene history names a successor (`service`);
- g, the evidence kind by kind, each with its truth (`kinds`).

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
from idtrack_reproducibility.paper.keys.record import ORGANISM_BAR, ORGANISM_JUDGED
from idtrack_reproducibility.target import TARGET

__all__ = ["HEADLINE", "HEIGHT", "OPEN", "PANELS", "WALK_BLOCKS", "draw", "ends", "fates", "kinds", "opening",
           "organisms", "plain_walk", "service"]

HEIGHT = 6.10
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 7
"""The lettered panels, a to g."""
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
FURTHER = (("chimpanzee", "pan_troglodytes"), ("mouse lemur", "microcebus_murinus"), ("gorilla", "gorilla_gorilla"),
           ("rat", "rattus_norvegicus"), ("marmoset", "callithrix_jacchus"), ("rabbit", "oryctolagus_cuniculus"))
"""The six organisms on which nothing was developed, in the plan's order; zebrafish, held out for the rules of place
and judged apart, stands under a rule of its own (`APART`)."""
APART = ("zebrafish", "danio_rerio")
SAMPLE = {"organism": "homo_sapiens", "subset": "a1+astar", "block": "history", "half": "sealed"}
"""The held-out questions on retired human gene ids of the comparison with other tools (the rows the keys read)."""
NUMBER_WORDS = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six", 7: "seven"}
PITCH = 0.1
"""The pitch of a row whose label is in the size of ticks: 1.2 times the type, and a little more."""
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
    """A bar from (x, y - height / 2) to the right: "record" (solid blue: Ensembl's record), "inferred" (hatched
    green on its tint: an inferred link), "harm" (orange: another gene), "track" (an axis's pale track), "grey" (a
    route that reads no history, or the part not read right), "ink", or the open box of a count of ids left
    without an answer (`OPEN`)."""
    if length <= 0:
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


def _check(ax, x: float, y: float, color: str = style.INK) -> None:
    """The tick of a control passed, its foot at x."""
    ax.plot([x, x + 0.02, x + 0.06], [y, y - 0.017, y + 0.02], color=color, linewidth=0.7, zorder=5,
            solid_capstyle="round", solid_joinstyle="round")


def _pct(src: Sources, key: str) -> str:
    """A share key's central value as a percentage, for a column of values."""
    return src.words("{valc:" + key + "}%", bare="")


def _listed(items) -> str:
    return items[0] if len(items) == 1 else ", ".join(items[:-1]) + " and " + items[-1]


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


INFERRED = ("place", "keys")
"""The two statements that are inferred links: the identical place and a shared identifier."""


def _place(old: dict, new: dict, covered: int) -> tuple[str, str]:
    """What the place of an old gene is to the place of the gene of the release asked, and its words. `identical`:
    the same region, strand, first and last base, the one relation that is the statement of the identical place
    (`draw.STATEMENTS`) and an inferred link. Any other relation is a fact of position and no link: `inside` (every
    base of the old gene lies in the new one, whose ends are others) or `shared` (the two share bases)."""
    if (old["region"], old["strand"]) != (new["region"], new["strand"]) or not covered:
        raise ValueError("the two genes of the worked example share no base")
    if (old["start"], old["end"]) == (new["start"], new["end"]):
        return "identical", D.STATEMENTS["place"][0]
    if new["start"] <= old["start"] and old["end"] <= new["end"]:
        return "inside", "inside the new gene"
    return "shared", "overlaps the new gene"


def _to_scale(ax, x0: float, x1: float, y: float, old: dict, new: dict, height: float = 0.044) -> None:
    """Two genes' places to scale from x0 to x1 at height y, in the marks of the statement of place
    (`draw.statement`): the old gene in the muted grey over the gene of the release asked in ink, the old gene's
    first and last base carried down by dotted lines. A fact of position, and no link: it touches neither card."""
    first, last = min(old["start"], new["start"]), max(old["end"], new["end"])
    x = _scale(x0, x1, first, last + 1)
    bar = 0.36 * height
    for gene, yy, color in ((old, y + height / 2 - bar, style.MUTED), (new, y - height / 2, style.INK)):
        ax.add_patch(Rectangle((x(gene["start"]), yy), x(gene["end"] + 1) - x(gene["start"]), bar, facecolor=color,
                               edgecolor="none", zorder=4))
    for base in (old["start"], old["end"] + 1):
        line, = ax.plot([x(base)] * 2, [y - height / 2 - 0.008, y + height / 2 + 0.008], color=style.INK,
                        linewidth=0.5, zorder=5)
        line.set_dashes((1.0, 0.9))


def _inferred(ax, x0: float, x1: float, y: float, height: float = 0.034, says: str = "an inferred link"):
    """An inferred link from x0 to x1 at height y: a band hatched in green on its tint, as every sheet draws one."""
    band = Rectangle((x0, y - height / 2), x1 - x0, height, facecolor=style.ground("inferred"),
                     edgecolor=style.EXTERNAL, hatch="//////", linewidth=0.5, zorder=4)
    band.set_gid(f"ground:inferred:{says}")
    ax.add_patch(band)
    return band


def _tier(ax, kind: str, x0: float, x1: float, y: float) -> None:
    """The tie of a statement between two cards, from x0 to x1 at height y: Ensembl's gene history a solid blue
    ribbon; the successor by transcripts its one fill (`draw.successor`) on a band of the paper's white; the two
    inferred links, the identical place and a shared identifier, a hatched green band (`_inferred`), the shared
    identifier's between the filled green squares of another database's identifier."""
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
        # the identifier another database gives both genes is a source (filled green squares); the link through it
        # is inferred (hatched)
        _inferred(ax, x0 + 0.03, x1 - 0.03, y, says=D.STATEMENTS["keys"][0])
        for xk in (x0 + 0.03, x1 - 0.03):
            D.knot(ax, "answer_external", xk, y, size=3.8, z=6)
    else:
        _inferred(ax, x0, x1, y, says=D.STATEMENTS["place"][0])


RIGHT_COLUMN = 3.28
"""Where the right column of the first band begins (inches from the sheet's left edge): the second example of panel a
and, under it, panel b's title."""


def opening(fig, src: Sources, top: float, bottom: float) -> float:
    """Every answer names what it rests on. Left: a gene id of an earlier release and the gene of the release asked,
    as two cards and four rows of what is true of the pair, one for each kind of statement an answer can rest on
    (Ensembl's gene history with its replacement and score, the successor by transcripts, the place, a shared
    identifier; `cases_fig4.json`), each named where it stands. The third row says what the old gene's place is to
    the new one's (`_place`): where the two are identical it is the statement of the identical place, an inferred
    link, bracketed with the fourth row and named so at the left; where they are not, it is a fact of position,
    drawn to scale between the cards (`_to_scale`), and the fourth row alone is named an inferred link. Right, apart
    by a gutter: a retired id whose gene history names no successor and whose transcript the successor by
    transcripts carries on to a gene of today (the first case of its class in the sequence experiment's table of
    named cases). Returns the height (inches from the sheet's bottom) under the right example, where panel b
    begins."""
    y = _head(fig, "a", "four statements about one retired gene id agree on its successor", EDGE, W - EDGE, top)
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
    # left: four statements, one answer
    # the two cards, each as wide as its gene id asks, and between them the room of the longest fact
    xa, wa, xb, wb = 0.17, 0.88, 2.23, 0.85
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
    inferred = tuple(kind for kind in INFERRED if kind != "place" or relation == "identical")
    heads = dict(STATEMENTS, place=placed)
    facts = {"record": f"replaced at {replaced[0]['new_release']}, score {replaced[0]['score']:g}" if replaced
             else "the same id",
             "content": None,
             "place": f"all {D.count(bases)} bases" if covered == bases else
             f"{D.count(covered)} of {D.count(bases)} bases",
             "keys": "both its own, today too" if len(inferred) > 1 else "an inferred link"}
    m0, m1 = xa + wa, xb
    for kind, yy in zip(heads, ys):
        head, meaning = heads[kind], D.STATEMENTS[kind][1]
        D.tinted(ax, xa + 0.02, yy - pitch / 2 + 0.006, xb + wb - xa - 0.04, pitch - 0.012,
                 "grey" if meaning == "ink" else meaning, head, rounding=0.02, z=3.5)
        fact = facts[kind]
        low = yy - pitch / 2 + 0.034
        upper = yy + pitch / 2 - 0.05
        if kind == "place" and relation != "identical":  # a fact of position: the two genes to scale, and no tie
            _to_scale(ax, m0 + 0.185, m1 - 0.06, low, st["place"]["old"], st["place"]["new"])
        else:
            _tier(ax, kind, m0, m1, low)
            D.statement(ax, kind, m0 + 0.085, upper - (0.022 if fact else 0.0), size=0.5)
        head = D.wrap(fig, head, m1 - m0 - 0.215, NOTE, bold=True, vector=True)
        _t(ax, m0 + 0.185, upper - (style.LEAD["note"] / 2 if "\n" in head else 0.0), head, "note", bold=True)
        if fact:
            named = kind == "keys" and len(inferred) == 1  # the one inferred link, named in its own row
            _t(ax, m0 + 0.185, upper - style.LEAD["note"], fact, "note",
               color=style.EXTERNAL if named else style.SECONDARY)
    if len(inferred) > 1:  # the two inferred links, bracketed and named at the left of the old gene's card
        between = [yy for kind, yy in zip(heads, ys) if kind in inferred]
        b_top, b_bottom = max(between) + pitch / 2 - 0.012, min(between) - pitch / 2 + 0.012
        bx = xa - 0.035
        ax.plot([bx + 0.022, bx, bx, bx + 0.022], [b_top, b_top, b_bottom, b_bottom], color=style.EXTERNAL,
                linewidth=0.7, zorder=5, solid_joinstyle="miter")
        ax.text(bx - 0.035, (b_top + b_bottom) / 2, "inferred links", rotation=90, fontsize=style.SIZE["note"],
                color=style.EXTERNAL, ha="center", va="center", zorder=6)
    # right, apart by a gutter: where the gene history is silent, the successor by transcripts carries the id on
    cw2, cw3 = 0.76, 0.78  # the widths of the old gene's card and of today's
    xc, xd = RIGHT_COLUMN, W - EDGE - cw3
    _t(ax, (xc + xd + cw3) / 2, line1, "where the gene history names no successor", "note", bold=True, ha="center")
    line2 = line1 - style.LEAD["note"] - 0.005
    for x, cw, release in ((xc, cw2, last), (xd, cw3, TARGET)):
        _t(ax, x + cw / 2, line2, f"release {release}, {years[release]}", "note", color=style.SECONDARY,
           ha="center")
    top2 = line2 - 0.065
    pitch2 = 0.195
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
        D.statement(ax, kind, (m2 + m3) / 2, yy + 0.048, size=0.42)
    # the gene history's line leaves the old gene and ends in nothing found, short of the gene of today
    yy = ys2[0] - 0.05
    ax.plot([m2, m2 + 0.11], [yy, yy], color=style.INK, linewidth=style.THREAD["focus"], zorder=4,
            solid_capstyle="butt")
    D.knot(ax, "none", m2 + 0.155, yy, size=5.0, z=6)
    _tier(ax, "content", m2, m3, ys2[1] - 0.05)
    return bottom + bottom2


# ---- b: the fates of the gene ids of the first release ----------------------------------------------------------------


def fates(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """What became of every human gene id of the graph's first release, today, as one bar: unchanged (the pale grey
    of a track); carried on by Ensembl's record to another id, by the gene history (blue) or only by the successor
    by transcripts (its one fill), named with their points over a bracket of their width; ended with no recorded
    successor (one open box, named under a bracket of its width), the part of them with a gene at their place today
    hatched green inside that box."""
    try:
        rows = src.table(COHORTS, cohort="first", unit="gene_id", stratum="all")
    except sources.Awaited as e:
        D.heading(fig, "b", "what became of the gene ids", left, top, f"awaiting: {e.what}")
        return
    share = {r["fate"]: float(r["share"]) for r in rows}
    first = int(rows[0]["release"])
    years, _, _ = D.release_context("homo_sapiens", [first, TARGET])
    y = _head(fig, "b", src.words(
        f"{{record.fates_ended_share}} of human ids of {years[first]} end with no recorded successor",
        bare=f"what became of the human gene ids of {years[first]}"), left, right, top)
    x0 = left + 0.16
    width, height = right - x0, y - bottom
    ax = _canvas(fig, x0, bottom, width, height)
    gene, second = share["replaced_gene_record"], share["replaced_by_transcript_record"]
    same, ended = share["same"], share["no_recorded_successor"]
    there = share["no_recorded_successor:gene_there"]
    x = _scale(0.0, width)
    tall = 0.11
    line = height - 0.055  # the carried part, named over the bar
    yb = line - 0.085 - tall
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
    _t(ax, min(width, c1 + 0.3), line, src.words(
        "carried on {record.fates_carried_share}: gene history {record.fates_gene_tier_points}, by transcripts "
        "{record.fates_second_tier_points}", bare="carried on: by the gene history, by transcripts"), "small",
       ha="right", va="center_baseline")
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
    interval on an axis from 50 %, in one lane for each of `blocks` (`WALK_BLOCKS`: every id; the ids IDTrack
    answers; its answers decided by the successor by transcripts; its answers equal to the walk's). With `silent`,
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
    marks = [1 if key == "lines" else 2 for _, key in blocks]
    room = key_y - 0.085 - under - len(blocks) * (lead + 0.014 + 0.022)  # for the routes' marks and the gaps
    slot = min(0.096, (room - 0.012 * len(blocks)) / sum(marks))  # the room of one route's mark in a lane
    lanes = [slot * k + 0.022 for k in marks]
    gap = min(0.085, (room - slot * sum(marks)) / len(blocks))
    yy = key_y - 0.085 + gap
    lane_bottom = yy
    for (words, key), tall in zip(blocks, lanes):
        yy -= gap
        routes = (("careful", "walk"),) if key == "lines" else (("careful", "walk"), ("idtrack", "idtrack"))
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
    by what the answer rests on (a recorded link, blue; an inferred link, hatched green: both named in the key under
    the column's head); of its inferred answers,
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
    for fill, words, wide in (("inferred", "inferred link", 0.1), ("record", "recorded link", 0.05)):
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
            # answers, of the same ids) and, the rest of them, a recorded link
            right_share = float(e["idtrack_reaches"])
            by_link = min(float(p["idtrack_exact"]) / float(p["one_gene"]), right_share) if p else 0.0
            _bar(ax, a0, yy, xa(right_share - by_link) - a0, 0.04, "record")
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


# ---- e: the organisms on which nothing was developed -------------------------------------------------------------------


def organisms(fig, src: Sources, top: float, bottom: float) -> None:
    """The six organisms on which nothing was developed, and zebrafish apart under a rule: the smallest sensitivity
    of the instrument's controls over the organism's steps, with a tick where the controls passed (in grey, without
    one, where they did not); the share of inferred answers that are exactly the sequence's gene with its
    interval (grey where the controls did not pass), on an axis from 50 % with the bar fixed beforehand; the verdict
    by the rules fixed beforehand, computed here from the same table; the share of answers that are ties, half
    filled, and how many of them hold the sequence's gene (an analysis after the held-out half was opened); the
    share on another gene (orange)."""
    left, right = EDGE, W - EDGE
    try:
        prec = {r["organism"]: r for r in src.table(PRECISION, scope="all", fold="both")}
    except sources.Awaited as e:
        D.heading(fig, "e", "organisms on which nothing was developed", left, top, f"awaiting: {e.what}")
        return
    verdict = {}
    for _, org in FURTHER:
        p = prec[org]
        if p["gate"] != "passed" or int(p["idtrack_answers_inferred_units"]) < ORGANISM_JUDGED:
            verdict[org] = D.NOT_JUDGED
        elif float(p["idtrack_exact_lower"]) >= ORGANISM_BAR:
            verdict[org] = "holds"
        elif float(p["idtrack_exact_upper"]) < ORGANISM_BAR:
            verdict[org] = "fails"
        else:
            verdict[org] = "between"
    verdict[APART[1]] = "judged apart"
    hold = [w for w, o in FURTHER if verdict[o] == "holds"]
    fail = [w for w, o in FURTHER if verdict[o] == "fails"]
    outcomes = [f"{_listed(hold)} {'holds' if len(hold) == 1 else 'hold'} at the bar"] if hold else []
    if fail:
        outcomes.append(f"{_listed(fail)} {'fails' if len(fail) == 1 else 'fail'}")
    title = f"on {NUMBER_WORDS[len(FURTHER)]} further organisms, " + (_listed(outcomes) if outcomes
                                                                      else "none is judged")
    y = _head(fig, "e", title, left, right, top)
    height = y - bottom - 0.01
    ax = _canvas(fig, 0.0, bottom, W, height)
    c_label, c_ctrl, a0, a1, c_val = 0.85, 1.12, 1.36, 2.58, 2.86
    c_verdict, t0, t1, c_ties, h0, c_harm = 2.96, 3.6, 3.9, 3.96, 4.5, W - EDGE - 0.01
    x = _scale(a0, a1, 0.5, 1.0)
    xt = _scale(t0, t1, 0.0, 0.4)
    head = height - 0.05

    def word(x_, y_, text, **kw):
        return _t(ax, x_, y_, text, va="center_baseline", **kw)

    word(c_ctrl + 0.095, head, "controls", color=style.SECONDARY, ha="right")
    word(a0, head, "inferred answers exactly right", color=style.SECONDARY)
    word(c_verdict, head, "verdict", color=style.SECONDARY)
    word(t0, head, "ties†, holding its gene", color=style.SECONDARY)
    word(c_harm, head, "another gene", color=style.SECONDARY, ha="right")
    pitch = PITCH
    start = head - 0.05
    ys = [start - (k + 0.5) * pitch for k in range(len(FURTHER))]
    ys.append(ys[-1] - pitch - 0.03)
    rule_y = ys[-2] - pitch / 2 - 0.015
    ax.plot([0.16, W - EDGE], [rule_y, rule_y], color=style.SECONDARY, linewidth=style.LINE, zorder=2)
    bar_x = x(ORGANISM_BAR)
    ax.plot([bar_x, bar_x], [ys[-1] - pitch / 2, start + 0.005], color=style.SECONDARY, linewidth=style.LINE,
            dashes=(2.0, 1.6), zorder=2)
    for (name, org), yy in zip(list(FURTHER) + [APART], ys):
        p = prec[org]
        decided = verdict[org] in ("holds", "fails")
        word(c_label, yy, name, size="tick", ha="right", bold=decided)
        passed = p["gate"] == "passed"
        word(c_ctrl, yy, src.words("{organisms." + org + ".gate1_sensitivity}", bare=""), ha="right",
             color=style.INK if passed else style.SECONDARY)
        if passed:
            _check(ax, c_ctrl + 0.035, yy)
        _bar(ax, a0, yy, a1 - a0, 0.044, "track", z=1)
        _interval(ax, [x(float(p["idtrack_exact_lower"])), x(float(p["idtrack_exact_upper"]))], yy,
                  color=style.INK if passed else style.MUTED)
        D.mark(ax, x(float(p["idtrack_exact_share"])), yy, "idtrack", True, 3.2,
               color=style.INK if passed else style.MUTED)
        word(c_val, yy, _pct(src, f"organisms.{org}.primary_share"), ha="right")
        word(c_verdict, yy, verdict[org], bold=decided, color=style.INK if decided else style.SECONDARY)
        ties = src.after(f"after.sequence.ties.{org}")
        _bar(ax, t0, yy, t1 - t0, 0.044, "track", z=1)
        D.tied(ax, t0, yy - 0.044 / 2, xt(float(ties.value)) - t0, 0.044, z=3)
        word(c_ties, yy, src.words("{aftk:after.sequence.ties_hold_gene." + org + "} of "
                                     "{aftn:after.sequence.ties_hold_gene." + org + "}"))
        _bar(ax, h0, yy, 0.22, 0.044, "track", z=1)
        _bar(ax, h0, yy, 0.22 * float(p["idtrack_other_gene_share"]) / 0.06, 0.044, "harm")
        word(c_harm, yy, _pct(src, f"organisms.{org}.another_gene_share"), ha="right")
    foot = ys[-1] - pitch / 2 - 0.005
    _axis(ax, a0, a1, foot, (0.5, 0.75, 1.0), ("50", "75", "100%"), lo=0.5, hi=1.0, broken=True)
    _axis(ax, t0, t1, foot, (0, 0.4), ("0", "40%"), lo=0.0, hi=0.4)
    _axis(ax, h0, h0 + 0.22, foot, (0, 0.06), ("0", "6%"), lo=0.0, hi=0.06)
    _t(ax, bar_x, foot - 0.035 - style.LEAD[NOTE] - 0.005, f"bar fixed beforehand, {D.percent(ORGANISM_BAR, 0)}",
       color=style.SECONDARY, ha="center", va="top")


# ---- f: retired gene ids beside Ensembl's own service ----------------------------------------------------------------


def service(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """Retired human gene ids, the held-out questions of the comparison with other tools, judged by Ensembl's gene
    history. Left, over lineages (a question that is not determined counting as not right), the share each route does
    not read right (a complement from zero) and its share right: Ensembl's service followed to its end, IDTrack on
    recorded links, the service asked once; the paired difference between the first two beside their rows. Right, the
    lines of the same questions split by whether the gene history names a successor (an analysis after the opening,
    †): where it names one, the lines each route reads right; where it names none, the lines each answers with
    nothing. The heads name the judge and the two units, lineages and lines, which do not add up to one another. The
    title is the agreement where the gene history names a successor and what IDTrack adds where it names none."""
    y = _head(fig, "f", src.words(
        "where the gene history names a successor, IDTrack and Ensembl’s service agree; where none, IDTrack names "
        "a gene for {aftk:after.tools.no_successor.idtrack_names_gene}†",
        bare="IDTrack on recorded links beside Ensembl’s service followed to its end"), left, right, top)
    width = right - left
    height = y - bottom
    ax = _canvas(fig, left, bottom, width, height)
    try:
        rates = {r["route"]: r for r in src.table(FOLLOWED, **SAMPLE)}
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    idtrack = f"idtrack_{sources.LABEL}_recorded"
    label, mk, b0, b1, c_none = 0.92, 0.98, 1.05, 1.42, width - 0.02
    c_all, c_one = b1 + 0.28, c_none - 0.57
    x = _scale(b0, b1, 0.0, 0.1)
    pitch = 1.4 * PITCH
    lead = style.LEAD[NOTE]
    h1 = height - 0.06
    h2 = h1 - lead
    _t(ax, c_all, h1, "lineages, by Ensembl’s gene history", color=style.SECONDARY, ha="right",
       va="center_baseline")
    _t(ax, c_none, h1, "the gene history names†", color=style.SECONDARY, ha="right", va="center_baseline")
    _t(ax, (b0 + b1) / 2, h2, "not right", color=style.SECONDARY, ha="center", va="center_baseline")
    _t(ax, c_all, h2, "right", color=style.SECONDARY, ha="right", va="center_baseline")
    _t(ax, c_one, h2, "one: right", color=style.SECONDARY, ha="right", va="center_baseline")
    _t(ax, c_none, h2, "none: nothing", color=style.SECONDARY, ha="right", va="center_baseline")
    y_service = h2 - 0.04 - pitch / 2
    y_call = y_service - 2.5 * pitch
    y_once = y_call - pitch
    routes = ((y_service, "service, to its end", "careful", "rest_followed", "tools.service_followed_share",
               "after.tools.successor.followed_right", "after.tools.no_successor.followed_nothing"),
              (y_call, "IDTrack, recorded links", "idtrack", idtrack, "tools.idtrack_recorded_share",
               "after.tools.successor.idtrack_right", "after.tools.no_successor.idtrack_nothing"),
              (y_once, "service, asked once", "usual", "rest_one", "tools.service_once_share",
               "after.tools.successor.once_right", "after.tools.no_successor.once_nothing"))
    for yy, words, kind, route, key, right_key, none_key in routes:
        bold = kind == "idtrack"
        _t(ax, label, yy, words, ha="right", va="center_baseline", bold=bold)
        D.mark(ax, mk, yy + 0.012, kind, kind != "usual", 3.0)
        _bar(ax, b0, yy + 0.012, b1 - b0, 0.044, "track", z=1)
        _bar(ax, b0, yy + 0.012, min(x(1 - float(rates[route]["rate_und_wrong"])), b1) - b0, 0.044,
             "ink" if bold else "grey")
        _t(ax, c_all, yy, _pct(src, key), ha="right", va="center_baseline", bold=bold)
        _t(ax, c_one, yy, src.words("{aftk:" + right_key + "}"), ha="right", va="center_baseline", bold=bold)
        _t(ax, c_none, yy, src.words("{aftk:" + none_key + "}"), ha="right", va="center_baseline", bold=bold)
    # the paired difference between the service followed and IDTrack, between their rows
    ax.plot([mk + 0.035, mk + 0.05, mk + 0.05, mk + 0.035],
            [y_service + 0.012, y_service + 0.012, y_call + 0.012, y_call + 0.012], color=style.SECONDARY,
            linewidth=style.LINE, zorder=4)
    ym = (y_service + y_call) / 2
    _t(ax, mk - 0.04, ym + lead / 2, src.words("{valc:table1.retired_ids.margin} points", bare=""),
       color=style.SECONDARY, ha="right", va="center_baseline")
    _t(ax, mk - 0.04, ym - lead / 2, src.words("({vallow:table1.retired_ids.margin} to "
                                               "{valhigh:table1.retired_ids.margin})", bare=""),
       color=style.SECONDARY, ha="right", va="center_baseline")
    foot = y_once - pitch / 2 - 0.01
    _axis(ax, b0, b1, foot, (0, 0.05, 0.1), ("0", "5", "10%"), lo=0.0, hi=0.1)
    _t(ax, c_one, foot - 0.035, src.words("of {aftn:after.tools.successor.idtrack_right} lines"),
       color=style.SECONDARY, ha="right", va="top")
    _t(ax, c_none, foot - 0.035, src.words("of {aftn:after.tools.no_successor.walk_nothing} lines"),
       color=style.SECONDARY, ha="right", va="top")


# ---- g: the evidence, kind by kind -------------------------------------------------------------------------------------


TRUTH_WORDS = {"committees": "authorities"}
"""The words a truth of panel g is named by on the sheet, where they differ from its name in the tables."""
SCOPES = (("within", "within one assembly"), ("across", "through a change of assembly"))
"""The two relations of the assemblies of the bands of the successor by transcripts (`HOLDER`), in the paper's
words."""


def kinds(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """IDTrack's held-out human answers grouped by what decides them, each with its truth named at the row's right: a
    point with its interval on an axis from 50 % with the bar of the contests; where fewer than thirty units judge a
    row, no point: "too few" in its place and its count in the column of values. Each kind of evidence heads its
    rows, with its statement; a truth of the nomenclature authorities' records is named "authorities". The answers
    decided by the successor by transcripts and judged by the authorities are drawn over every class of place
    together, the bands of Extended Data Figure 9a (rows of the table of analyses made after the opening, †), and the
    title states the band that holds at the bar: one whose interval's lower end is at the bar or above."""
    bar = src.raw("contests.bar")
    bands = {scope: src.after(HOLDER + scope) for scope, _ in SCOPES}
    held = [(scope, words) for scope, words in SCOPES if bar is None or bands[scope].low >= float(bar)] or \
        [SCOPES[0]]
    y = _head(fig, "g", src.words("the successor by transcripts is right for " + " and ".join(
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
    g0, label, a0, a1, c_val, c_judge = 0.22, 0.81, 0.88, 1.4, 1.46, width - 0.02
    x = _scale(a0, a1, 0.5, 1.0)
    pitch = PITCH * 1.15
    head = height - 0.05
    _t(ax, label, head, "assembly", color=style.SECONDARY, ha="right", va="center_baseline")
    _t(ax, c_judge, head, "judged by", color=style.SECONDARY, ha="right", va="center_baseline")
    yy = head - 0.03
    top_rows = yy
    for kind, words, rows in groups:
        yy -= pitch
        D.statement(ax, kind, 0.09, yy + 0.014, size=0.55)
        _t(ax, g0, yy, words, va="center_baseline")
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
        ax.plot([bx, bx], [foot, top_rows - 0.04], color=style.SECONDARY, linewidth=style.LINE, dashes=(2.0, 1.6),
                zorder=2)
        _t(ax, bx, head, f"the bar, {D.percent(float(bar), 0)}", color=style.SECONDARY, ha="center",
           va="center_baseline")
    _axis(ax, a0, a1, foot, (0.5, 0.75, 1.0), ("50", "75", "100%"), lo=0.5, hi=1.0, broken=True)


# ---- the sheet ------------------------------------------------------------------------------------------------------


ROW1, ROW2, ROW3 = 4.54, 2.87, 1.625
"""The heights (inches from the sheet's bottom) at which the first band (a, with b under its right example), the
second (c, d) and the third (e) end."""
SPLIT = 2.3
"""Where panel c ends; panel d begins a gutter to its right."""
GUTTER = 0.08


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    fig.canvas.draw()  # a renderer, for the widths of words
    under = opening(fig, src, top=HEIGHT - 0.06, bottom=ROW1)
    fates(fig, src, left=RIGHT_COLUMN - 0.16, right=W - EDGE, top=under - 0.075, bottom=ROW1)
    plain_walk(fig, src, left=EDGE, right=SPLIT, top=ROW1 - GUTTER, bottom=ROW2)
    ends(fig, src, left=SPLIT + GUTTER, right=W - EDGE, top=ROW1 - GUTTER, bottom=ROW2)
    organisms(fig, src, top=ROW2 - GUTTER, bottom=ROW3)
    service(fig, src, left=EDGE, right=EDGE + 2.74, top=ROW3 - GUTTER, bottom=EDGE)
    kinds(fig, src, left=EDGE + 2.8, right=W - EDGE, top=ROW3 - GUTTER, bottom=EDGE)
    return fig
