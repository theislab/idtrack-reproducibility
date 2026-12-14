"""Figure 6: what each answer rests on. Every answer shows what it rests on, and both kinds of evidence, Ensembl's
record and an inferred link, are judged by the sequence of the old gene.

- a, the opener: one old gene id and the gene of the release asked, tied by the four statements an answer can rest
  on, and a retired id that only the successor by transcripts carries on, with the key of the fills (`opening`);
- b, what became of the human gene ids of the graph's first release (`fates`);
- c, where Ensembl's gene history names possible replacements, judged by sequence (`named`);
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

from matplotlib.patches import PathPatch, Rectangle
from matplotlib.path import Path as Outline

from idtrack_reproducibility.paper import cases as C
from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper.figures import blank, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources
from idtrack_reproducibility.paper.keys.record import ORGANISM_BAR, ORGANISM_JUDGED
from idtrack_reproducibility.target import TARGET

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "draw", "ends", "fates", "kinds", "named", "opening", "organisms", "service"]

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
CALIBRATION = SUMMARY + "item4_a_calibration.tsv"
CONTROLS = SUMMARY + "item4_controls.tsv"
PRECISION = SEALED_SUMMARY + "item4_c_precision_sealed.tsv"
RECORD_ENDS = SEALED_SUMMARY + "item4_c_record_ends_sealed.tsv"
COHORTS = "results/experiments/record/homo_sapiens/facts_{label}_cohorts.tsv"
FOLLOWED = "results/experiments/sealed/tools/tables/followed_sealed.tsv"
BY_KIND = "results/experiments/sealed/reliability/{label}/tables/reliability_by_kind_sealed.tsv"
CONTEST = "results/experiments/sealed/contests/{label}/outcomes/{contest}_{relation}_sealed.tsv"

DEVELOPED = (("human", "homo_sapiens"), ("mouse", "mus_musculus"), ("pig", "sus_scrofa"),
             ("rhesus", "macaca_mulatta"), ("cynomolgus", "macaca_fascicularis"))
"""The five organisms development read, in the paper's order, by the words their keys use."""
WITHIN = {"human": "first", "mouse": "second", "pig": "third"}
"""The words of the keys of the share within one assembly, by organism (the organisms whose record has such ids)."""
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


def _turned(text: str) -> str:
    """A printed number with its sign changed: "−4.0" as "4.0"; an empty text stays empty."""
    text = text.strip()
    if not text:
        return text
    return text[1:] if text[0] in "−-" else "−" + text


# ---- private helpers: text measured and broken, a panel's canvas in inches, bars and units ----------------------


def _head(fig, letter: str, title: str, left: float, right: float, top: float, note: str | None = None) -> float:
    """A panel's heading (`draw.heading`) with its title and note broken to the panel's width; returns the height
    under it."""
    room = right - left - 0.16 - 0.01
    y = D.heading(fig, letter, D.wrap(fig, title, room, "title", True, vector=True), left, top)
    if note:
        y = D.note(fig, D.wrap(fig, note, room, NOTE, vector=True), left + 0.16, y - 0.012, size=NOTE)
    return y


def _canvas(fig, left: float, bottom: float, width: float, height: float):
    """A blank axis whose data units are inches from its own lower left corner."""
    return blank(fig, left, bottom, width, height, xlim=(0, width), ylim=(0, height))


def _t(ax, x: float, y: float, text: str, size: str = NOTE, color: str = style.INK, ha: str = "left",
       va: str = "center", bold: bool = False, z: float = 6):
    return ax.text(x, y, text, fontsize=style.SIZE[size], color=color, ha=ha, va=va,
                   fontweight="bold" if bold else "normal", zorder=z, linespacing=1.12)


def _s(ax, x: float, y: float, text: str, size: str = "small", color: str = style.INK, ha: str = "left",
       va: str = "center", bold: bool = False, z: float = 6):
    """`_t` in the smallest type: the words of the three narrow tables of b, c and d, which hold their columns in a
    third of the sheet's width."""
    return _t(ax, x, y, text, size, color, ha, va, bold, z)


def _bar(ax, x: float, y: float, length: float, height: float, fill: str, z: float = 3) -> None:
    """A bar from (x, y - height / 2) to the right: "record" (solid blue: Ensembl's record), "inferred" (hatched
    green on its tint: an inferred link), "harm" (orange: another gene), "track" (an axis's pale track), "grey" (a
    route that reads no history, or the part not read right), "ink", or "hollow" (an outline in the record's blue)."""
    if length <= 0:
        return
    kw = {"record": {"facecolor": style.HISTORY, "edgecolor": "none"},
          "inferred": {"facecolor": style.ground("inferred"), "edgecolor": style.EXTERNAL, "hatch": "//////",
                       "linewidth": 0.5},
          "harm": {"facecolor": style.HARM, "edgecolor": "none"},
          "track": {"facecolor": style.LANE, "edgecolor": "none"},
          "grey": {"facecolor": style.MUTED, "edgecolor": "none"},
          "ink": {"facecolor": style.INK, "edgecolor": "none"},
          "hollow": {"facecolor": style.PAPER, "edgecolor": style.HISTORY, "linewidth": 0.5}}[fill]
    ax.add_patch(Rectangle((x, y - height / 2), length, height, zorder=z, **kw))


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
        _t(ax, x, y - 0.035, text, NOTE, style.SECONDARY, ha="center", va="top")
    if broken:
        for dx in (-0.009, 0.009):
            ax.plot([x0 + 0.025 + dx - 0.008, x0 + 0.025 + dx + 0.008], [y - 0.017, y + 0.017], color=style.SECONDARY,
                    linewidth=style.LINE, zorder=5)


def _interval(ax, xs, y: float, color: str = style.INK) -> None:
    ax.plot(xs, [y, y], color=color, linewidth=style.LINE, zorder=5, solid_capstyle="butt")
    for x in xs:
        ax.plot([x, x], [y - 0.013, y + 0.013], color=color, linewidth=style.LINE, zorder=5)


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


TIERS = (("record", "Ensembl’s gene history"), ("content", "the successor by transcripts"),
         ("place", "the identical place"), ("keys", "a shared identifier"))
"""The four kinds of statement an answer can rest on, in the paper's words: the two tiers of the record (Ensembl's
gene history; the successor by transcripts, IDTrack's derivation from Ensembl's events of transcripts and
translations), the identical place and a shared identifier."""


INFERRED = ("place", "keys")
"""The two statements that are inferred links: the identical place and a shared identifier."""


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
        _inferred(ax, x0 + 0.03, x1 - 0.03, y, says="a shared identifier")
        for xk in (x0 + 0.03, x1 - 0.03):
            D.knot(ax, "answer_external", xk, y, size=3.8, z=6)
    else:
        _inferred(ax, x0, x1, y, says="the identical place")


def opening(fig, src: Sources, top: float, bottom: float) -> None:
    """Every answer names what it rests on. Left: a gene id of an earlier release and the gene of the release asked,
    as two cards tied by the four statements an answer can rest on (Ensembl's gene history with its replacement and
    score, the successor by transcripts, the identical place, a shared identifier; `cases_fig4.json`). Right, apart
    by a gutter: a retired id whose gene history names no successor and whose transcript the successor by
    transcripts carries on to a gene of today (the first case of its class in the sequence experiment's table of
    named cases). The third and fourth statements are the two inferred links, bracketed and named so at the left.
    Under the right example the key of what the ties draw: Ensembl's gene history, the successor by transcripts,
    another database's identifier (a filled green square: a source) and an inferred link (hatched green)."""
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
        return
    st = cases["statements"]
    last = int(case["last_release"])
    years, _, _ = D.release_context("homo_sapiens", sorted({st["a"], st["b"], last, TARGET}))
    line1 = height - 0.05
    # left: four statements, one answer
    cw, xa, xb = 0.85, 0.2, 2.18
    for x, release in ((xa, st["a"]), (xb, st["b"])):
        _t(ax, x + cw / 2, line1, f"release {release}, {years[release]}", "note", color=style.SECONDARY,
           ha="center")
    card_top, card_bottom = line1 - 0.065, 0.02
    new = st["answer"]
    rule = _card(ax, xa, card_bottom, cw, card_top, st["place"]["old"]["name"], answer=False)
    _card(ax, xb, card_bottom, cw, card_top, st["place"]["new"]["name"], answer=True)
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
            _cell(ax, x + 0.055, yy, lines, "note")
    facts = {"record": f"replaced at {replaced[0]['new_release']}, score {replaced[0]['score']:g}" if replaced
             else "the same id",
             "content": None,
             "place": f"{D.count(covered)} of {D.count(st['place']['bases_of_old'])} bases",
             "keys": "both its own, today too"}
    m0, m1 = xa + cw, xb
    for (kind, head), yy in zip(TIERS, ys):
        meaning = D.STATEMENTS[kind][1]
        D.tinted(ax, xa + 0.02, yy - pitch / 2 + 0.006, xb + cw - xa - 0.04, pitch - 0.012,
                 "grey" if meaning == "ink" else meaning, head, rounding=0.02, z=3.5)
        fact = facts[kind]
        low = yy - pitch / 2 + 0.034
        _tier(ax, kind, m0, m1, low)
        upper = yy + pitch / 2 - 0.05
        D.statement(ax, kind, m0 + 0.1, upper - (0.022 if fact else 0.0), size=0.5)
        head = D.wrap(fig, head, m1 - m0 - 0.23, NOTE, bold=True, vector=True)
        _t(ax, m0 + 0.2, upper - (style.LEAD["note"] / 2 if "\n" in head else 0.0), head, "note", bold=True)
        if fact:
            _t(ax, m0 + 0.2, upper - style.LEAD["note"], fact, "note", color=style.SECONDARY)
    # the two inferred links, bracketed and named at the left of the old gene's card
    inferred = [yy for (kind, _), yy in zip(TIERS, ys) if kind in INFERRED]
    b_top, b_bottom = max(inferred) + pitch / 2 - 0.012, min(inferred) - pitch / 2 + 0.012
    bx = xa - 0.035
    ax.plot([bx + 0.022, bx, bx, bx + 0.022], [b_top, b_top, b_bottom, b_bottom], color=style.EXTERNAL,
            linewidth=0.7, zorder=5, solid_joinstyle="miter")
    ax.text(bx - 0.035, (b_top + b_bottom) / 2, "inferred links", rotation=90, fontsize=style.SIZE["note"],
            color=style.EXTERNAL, ha="center", va="center", zorder=6)
    # right, apart by a gutter: where the gene history is silent, the successor by transcripts carries the id on
    cw2 = 0.79
    xc, xd = xb + cw + 0.15, W - EDGE - cw2
    _t(ax, (xc + xd + cw2) / 2, line1, "where the gene history names no successor", "note", bold=True, ha="center")
    line2 = line1 - style.LEAD["note"] - 0.005
    for x, release in ((xc, last), (xd, TARGET)):
        _t(ax, x + cw2 / 2, line2, f"release {release}, {years[release]}", "note", color=style.SECONDARY,
           ha="center")
    top2 = line2 - 0.065
    pitch2 = 0.175
    bottom2 = top2 - 0.115 - 2 * pitch2 - 0.012
    rule2 = _card(ax, xc, bottom2, cw2, top2, case["old_name"] or case["gene_id"], answer=False)
    _card(ax, xd, bottom2, cw2, top2, case["name_at_target"], answer=True)
    ys2 = [rule2 - 0.006 - (k + 0.5) * pitch2 for k in range(2)]
    n2 = int(case["transcripts"])
    for x, lines in ((xc, ((case["gene_id"],), (f"its {n2} transcript" + ("" if n2 == 1 else "s"),))),
                     (xd, ((case["gene_at_target"],), ("holds it" if n2 == 1 else "holds them",)))):
        for yy, text in zip(ys2, lines):
            _cell(ax, x + 0.045, yy, text, "note")
    m2, m3 = xc + cw2, xd
    for kind, yy in zip(("record", "content"), ys2):
        D.tinted(ax, xc + 0.02, yy - pitch2 / 2 + 0.006, xd + cw2 - xc - 0.04, pitch2 - 0.012, "history",
                 dict(TIERS)[kind], rounding=0.02, z=3.5)
        D.statement(ax, kind, (m2 + m3) / 2, yy + 0.04, size=0.42)
    yy = ys2[0] - 0.035
    ax.plot([m2, m2 + 0.08], [yy, yy], color=style.INK, linewidth=style.THREAD["focus"], zorder=4,
            solid_capstyle="butt")
    D.knot(ax, "none", m2 + 0.115, yy, size=4.2, z=6)
    _tier(ax, "content", m2, m3, ys2[1] - 0.035)
    # the key of the fills, in two columns under the right example
    ky = bottom2 - 0.08
    entries = (("record", "Ensembl’s gene history"), ("content", "the successor by transcripts"),
               ("source", "another database’s identifier"), ("inferred", "an inferred link"))
    for k, (fill, words) in enumerate(entries):
        x, yk = xc, ky - k * (style.LEAD["note"] + 0.012)
        if fill == "record":
            D.ribbon(ax, [x, x + 0.14], [yk, yk], "record", "path", z=4)
        elif fill == "content":
            _tier(ax, "content", x, x + 0.14, yk)
        elif fill == "inferred":
            _inferred(ax, x, x + 0.14, yk)
        else:
            D.knot(ax, "answer_external", x + 0.07, yk, size=3.8, z=6)
        _t(ax, x + 0.19, yk, words, "note", color=style.SECONDARY)


# ---- b: the fates of the gene ids of the first release ----------------------------------------------------------------


def _flow(ax, x0: float, y0a: float, y0b: float, x1: float, y1a: float, y1b: float, says: str = "", **kw) -> None:
    """A ribbon from the span y0a..y0b at x0 to the span y1a..y1b at x1, its edges smooth curves; a ribbon in a
    tint carries the words that say the same (`says`), as every ground does."""
    xm = (x0 + x1) / 2
    verts = [(x0, y0a), (xm, y0a), (xm, y1a), (x1, y1a), (x1, y1b), (xm, y1b), (xm, y0b), (x0, y0b), (x0, y0a)]
    codes = [Outline.MOVETO, Outline.CURVE4, Outline.CURVE4, Outline.CURVE4, Outline.LINETO, Outline.CURVE4,
             Outline.CURVE4, Outline.CURVE4, Outline.CLOSEPOLY]
    patch = PathPatch(Outline(verts, codes), **kw)
    if says:
        patch.set_gid(f"ground:record:{says}")
    ax.add_patch(patch)


def fates(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """What became of every human gene id of the graph's first release, today: unchanged (grey); carried on by
    Ensembl's record to another id (blue), by the gene's own record or only by the record of its transcripts and
    translations (the two drawn enlarged beside the stack); ended with no recorded successor (open), most with a gene
    at their place today (a hatched green edge). One stacked ribbon from the first release to the release asked."""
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
    height = y - bottom - 0.03
    ax = _canvas(fig, left, bottom, right - left, height)
    gene, second = share["replaced_gene_record"], share["replaced_by_transcript_record"]
    same, ended = share["same"], share["no_recorded_successor"]
    there = share["no_recorded_successor:gene_there"]
    xa, xb, bar, gap = 0.07, 0.4, 0.05, 0.045
    y1 = height - 0.11
    y0 = 0.01
    scale = y1 - y0 - 2 * gap
    for x, release in ((xa + bar / 2, first), (xb + bar / 2, TARGET)):
        _s(ax, x, height - 0.04, str(years[release]), color=style.SECONDARY, ha="center")
    parts = (("same", same), ("carried", gene + second), ("ended", ended))
    right_spans, at = {}, y1
    for name, v in parts:
        right_spans[name] = (at - v * scale, at)
        at -= v * scale + gap
    left_spans, at = {}, y1 - gap
    for name, v in parts:
        left_spans[name] = (at - v * scale, at)
        at -= v * scale
    ax.add_patch(Rectangle((xa, left_spans["ended"][0]), bar, scale, facecolor=style.SECONDARY, edgecolor="none",
                           zorder=4))
    look = {"same": {"facecolor": style.LANE, "edgecolor": "none"},
            "carried": {"facecolor": style.ground("record"), "edgecolor": "none"},
            "ended": {"facecolor": style.PAPER, "edgecolor": style.MUTED, "linewidth": 0.5}}
    for name, _ in parts:
        (la, lb), (ra, rb) = left_spans[name], right_spans[name]
        _flow(ax, xa + bar, lb, la, xb, rb, ra, says="carried on by the record" if name == "carried" else "",
              zorder=2, **look[name])
    ra, rb = right_spans["same"]
    ax.add_patch(Rectangle((xb, ra), bar, rb - ra, facecolor=style.MUTED, edgecolor="none", zorder=4))
    ca, cb = right_spans["carried"]
    ax.add_patch(Rectangle((xb, ca), bar, cb - ca, facecolor=style.HISTORY, edgecolor="none", zorder=4))
    ea, eb = right_spans["ended"]
    ax.add_patch(Rectangle((xb, ea), bar, eb - ea, facecolor=style.PAPER, edgecolor=style.SECONDARY, linewidth=0.5,
                           zorder=4))
    edge = Rectangle((xb + bar + 0.006, eb - there * scale), 0.03, there * scale, facecolor=style.ground("inferred"),
                     edgecolor=style.EXTERNAL, hatch="//////", linewidth=0.5, zorder=4)
    edge.set_gid("ground:inferred:with a gene at their place")
    ax.add_patch(edge)
    lx = xb + bar + 0.08
    lead = style.LEAD["small"]
    ly = rb - 0.03
    _s(ax, lx, ly, "unchanged")
    _s(ax, lx, ly - lead - 0.005, src.words("{record.fates_unchanged_share}", bare=""), "tick", bold=True)
    # the record's part, enlarged beside the stack, split by tier; the ended part beside its own
    ey = min(eb - 0.02, ea + 2 * lead + 0.02)
    ly -= 2 * lead + 0.04
    _s(ax, lx, ly, src.words("carried on, {record.fates_carried_share}", bare="carried on"))
    zt = ly - 0.07
    zb = max(zt - 0.22, ey + 0.07)
    split = zb + (zt - zb) * second / (gene + second)
    D.successor(ax, lx, zb, 0.035, split - zb, z=4).set_gid("ground:record:transcripts")
    gene_part = Rectangle((lx, split), 0.035, zt - split, facecolor=style.HISTORY, edgecolor=style.HISTORY,
                          linewidth=0.5, zorder=4)
    gene_part.set_gid("ground:record:gene history")
    ax.add_patch(gene_part)
    ax.plot([xb + bar, lx], [cb, zt], color=style.HISTORY, linewidth=0.4, zorder=3)
    ax.plot([xb + bar, lx], [ca, zb], color=style.HISTORY, linewidth=0.4, zorder=3)
    _s(ax, lx + 0.06, (split + zt) / 2, src.words("gene history {record.fates_gene_tier_points}", bare="gene history"),
       color=style.SECONDARY)
    _s(ax, lx + 0.06, (zb + split) / 2, src.words("by transcripts {record.fates_second_tier_points}",
                                                   bare="by transcripts"), color=style.SECONDARY)
    _s(ax, lx, ey, src.words("ended, {record.fates_ended_share};", bare="ended;"))
    _s(ax, lx, ey - lead, src.words("{record.fates_ended_gene_at_place_points} with a gene", bare="most with a gene"),
       color=style.SECONDARY)
    _s(ax, lx, ey - 2 * lead, "at their place", color=style.SECONDARY)


# ---- c: where the record names a successor --------------------------------------------------------------------------


def _rows(top: float, n: int, pitch: float) -> list[float]:
    return [top - (k + 0.5) * pitch for k in range(n)]


def named(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """Where Ensembl's gene history names possible replacements, judged by the sequence of the old gene: per
    organism, through a change of assembly, the share of retired ids whose possible replacements include the gene of
    the old sequence (a solid blue bar, with its value) and the share whose every possible replacement is that gene
    (its value alone); then the first share within one assembly, for the organisms whose record has such ids."""
    y = _head(fig, "c", src.words(
        "Ensembl’s possible replacements include the right gene for {sequence.contains_across_human_share} of "
        "human ids retired across assemblies", bare="Ensembl’s possible replacements include the right gene"),
        left, right, top)
    width = right - left
    height = y - bottom - 0.02
    ax = _canvas(fig, left, bottom, width, height)
    try:
        rows = {(r["organism"], r["scope"]): r for r in src.table(CALIBRATION, decile="all")}
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    label, a0, a1, c1, c2, c3 = 0.6, 0.64, 1.0, 1.27, 1.53, width - 0.02
    x = _scale(a0, a1)
    pitch = PITCH
    lead = style.LEAD["small"]
    h1 = height - 0.06
    h2, h3 = h1 - lead, h1 - 2 * lead
    _s(ax, c2, h1, "through a change of assembly", color=style.SECONDARY, ha="right")
    half = D.measure(fig, "00.0%", "small") / 2
    for c, (one, two) in ((c1, ("include", "it")), (c2, ("all are", "it"))):
        _s(ax, c - half, h2, one, color=style.SECONDARY, ha="center")
        _s(ax, c - half, h3, two, color=style.SECONDARY, ha="center")
    _s(ax, c3, h2, "within one", color=style.SECONDARY, ha="right")
    _s(ax, c3, h3, "assembly", color=style.SECONDARY, ha="right")
    ys = _rows(h3 - 0.055, len(DEVELOPED), pitch)
    for (word, org), yy in zip(DEVELOPED, ys):
        _s(ax, label, yy, word, "tick", ha="right", va="center_baseline")
        _bar(ax, a0, yy, a1 - a0, 0.05, "track", z=1)
        row = rows.get((org, "across"))
        if row:
            _bar(ax, a0, yy, x(float(row["include_exact"])) - a0, 0.05, "record")
            _s(ax, c1, yy, _pct(src, f"sequence.contains_across_{word}_share"), ha="right", va="center_baseline")
            _s(ax, c2, yy, _pct(src, f"sequence.only_across_{word}_share"), ha="right", va="center_baseline")
        if (org, "within") in rows and word in WITHIN:
            _s(ax, c3, yy, _pct(src, f"sequence.contains_within_{WITHIN[word]}_share"), ha="right",
               va="center_baseline")
        else:
            _s(ax, c3, yy, D.NOT_JUDGED, color=style.SECONDARY, ha="right", va="center_baseline")
    _axis(ax, a0, a1, ys[-1] - pitch / 2 - 0.005, (0, 1), ("0", "100%"))


# ---- d: where the record ends ------------------------------------------------------------------------------------------


def ends(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """Where neither Ensembl's gene history nor the successor by transcripts names a successor, on held-out
    lineages: per organism, of the ids whose old sequence lies in exactly one gene of today, the share IDTrack
    answers with that gene (the right gene: one definition with Extended Data Figure 7e and the text), its bar split
    by what the answer rests on (an inferred link, hatched green; a recorded link, blue), and the share it answers
    with another gene (orange, under it); of its inferred answers, the share that agrees with that gene (a circle
    with its interval, and its value); and, in a column of its own, of the ids whose sequence lies in no gene, the
    share it leaves unanswered (under the dashed open square of no gene). The title is what the panel draws for
    human; the grey line, the two links the sequence judges apart (analyses after the opening, one dagger)."""
    y = _head(fig, "d", src.words(
        "where the record ends, IDTrack names the right gene for {valc:sequence.inferred_answers_human_share}% of "
        "human ids; {valc:sequence.inferred_right_human_share}% of its inferred answers are right",
        bare="where the record ends, IDTrack names the right gene"), left, right, top,
        src.words("by a shared identifier, {aft:after.sequence.shared_identifier_exact.homo_sapiens} of "
                  "{aftn:after.sequence.shared_identifier_exact.homo_sapiens} exact; by identical place, "
                  "{aftk:after.sequence.place_exact.homo_sapiens} of {aftn:after.sequence.place_exact.homo_sapiens}"
                  " agree†", bare=""))
    width = right - left
    height = y - bottom - 0.02
    ax = _canvas(fig, left, bottom, width, height)
    try:
        reach = {r["organism"]: r for r in src.table(RECORD_ENDS, scope="all", fold="sealed")}
        prec = {r["organism"]: r for r in src.table(PRECISION, scope="all", fold="sealed")}
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    label, a0, a1, c1, c2, c3 = 0.6, 0.64, 0.92, 1.2, 1.49, width - 0.02
    x = _scale(a0, a1)
    pitch = PITCH
    lead = style.LEAD["small"]
    h1 = height - 0.045
    h2 = h1 - lead
    h3 = h2 - 0.01
    _s(ax, c1, h1, "right gene", color=style.SECONDARY, ha="right")
    _bar(ax, c1 - 0.2, h2 - 0.005, 0.05, 0.028, "record")
    _bar(ax, c1 - 0.15, h2 - 0.005, 0.15, 0.028, "inferred")
    _s(ax, c2, h1, "agree", color=style.SECONDARY, ha="right")
    D.mark(ax, c2 - 0.1, h2 - 0.005, "idtrack", True, 3.0)
    _s(ax, c3, h1, "no gene:", color=style.SECONDARY, ha="right")
    D.knot(ax, "none", c3 - D.measure(fig, "no gene:", "small") - 0.06, h1, size=3.4, z=6)
    _s(ax, c3, h2, "unanswered", color=style.SECONDARY, ha="right")
    ys = _rows(h3 - 0.04, len(DEVELOPED), pitch)
    for (word, org), yy in zip(DEVELOPED, ys):
        _s(ax, label, yy, word, "tick", ha="right", va="center_baseline")
        _bar(ax, a0, yy, a1 - a0, 0.05, "track", z=1)
        e, p = reach.get(org), prec.get(org)
        if e:
            # the right answers split by what they rest on: an inferred link (the precision table's exact inferred
            # answers, of the same ids) and, the rest of them, a recorded link
            right_share = float(e["idtrack_reaches"])
            by_link = min(float(p["idtrack_exact"]) / float(p["one_gene"]), right_share) if p else 0.0
            _bar(ax, a0, yy + 0.006, x(right_share - by_link) - a0, 0.028, "record")
            _bar(ax, x(right_share - by_link), yy + 0.006, x(by_link) - a0, 0.028, "inferred")
            _bar(ax, a0, yy - 0.017, max(x(float(e["idtrack_other_gene"])) - a0, 0.006), 0.01, "harm")
            _s(ax, c1, yy, _pct(src, f"sequence.inferred_answers_{word}_share"), ha="right", va="center_baseline")
        if p:
            _interval(ax, [x(float(p["idtrack_exact_lower"])), x(float(p["idtrack_exact_upper"]))], yy + 0.006)
            D.mark(ax, x(float(p["idtrack_exact_share"])), yy + 0.006, "idtrack", True, 2.6)
            _s(ax, c2, yy, _pct(src, f"sequence.inferred_right_{word}_share"), ha="right", va="center_baseline")
            _s(ax, c3, yy, _pct(src, f"sequence.inferred_no_gene_{word}_share"), ha="right", va="center_baseline")
    foot = ys[-1] - pitch / 2 - 0.005
    _axis(ax, a0, a1, foot, (0, 1), ("0", "100%"))
    ky = foot - 0.035 - lead / 2
    _bar(ax, a1 + 0.17, ky + lead / 2, 0.13, 0.012, "harm")
    _s(ax, a1 + 0.34, ky + lead / 2, "another gene,")
    _s(ax, a1 + 0.34, ky - lead / 2, src.words("human {valc:sequence.inferred_another_gene_human_share}%",
                                               bare="as drawn"))


# ---- e: the organisms on which nothing was developed -------------------------------------------------------------------


def organisms(fig, src: Sources, top: float, bottom: float) -> None:
    """The six organisms on which nothing was developed, and zebrafish apart under a rule: the instrument's control
    with a tick where it passed; the share of inferred answers that are exactly the sequence's gene with its interval,
    on an axis from 50 % with the bar fixed beforehand; the verdict by the rules fixed beforehand, computed here from
    the same table; the share of answers that are ties, half filled, and how many of them hold the sequence's gene (an
    analysis after the held-out half was opened); the share on another gene (orange)."""
    left, right = EDGE, W - EDGE
    try:
        prec = {r["organism"]: r for r in src.table(PRECISION, scope="all", fold="both")}
        controls = src.table(CONTROLS)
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
    unjudged = [w for w, o in FURTHER if verdict[o] == D.NOT_JUDGED]
    outcomes = [f"{_listed(hold)} {'holds' if len(hold) == 1 else 'hold'}"] if hold else []
    if fail:
        outcomes.append(f"{_listed(fail)} {'fails' if len(fail) == 1 else 'fail'}")
    if unjudged:
        outcomes.append(f"{NUMBER_WORDS[len(unjudged)]} {'is' if len(unjudged) == 1 else 'are'} not judged")
    title = (f"on {NUMBER_WORDS[len(FURTHER)]} further organisms, by rules fixed beforehand, "
             + (", ".join(outcomes[:-1]) + " and " + outcomes[-1] if len(outcomes) > 1 else outcomes[0]))
    y = _head(fig, "e", title, left, right, top)
    height = y - bottom - 0.01
    ax = _canvas(fig, 0.0, bottom, W, height)
    c_label, c_ctrl, a0, a1, c_val = 0.85, 1.18, 1.46, 2.58, 2.86
    c_verdict, t0, t1, c_ties, h0, c_harm = 2.94, 3.44, 3.74, 3.79, 4.64, W - EDGE - 0.01
    x = _scale(a0, a1, 0.5, 1.0)
    xt = _scale(t0, t1, 0.0, 0.4)
    head = height - 0.05
    _t(ax, c_ctrl + 0.04, head, "control", color=style.SECONDARY, ha="right")
    ax.plot([c_ctrl + 0.075, c_ctrl + 0.095, c_ctrl + 0.135], [head, head - 0.017, head + 0.02], color=style.SECONDARY,
            linewidth=0.7, zorder=5, solid_capstyle="round", solid_joinstyle="round")
    _t(ax, (a0 + a1) / 2, head, "inferred answers exactly right", color=style.SECONDARY, ha="center")
    _t(ax, c_verdict, head, "verdict", color=style.SECONDARY)
    _t(ax, t0, head, "ties†; those holding its gene", color=style.SECONDARY)
    _t(ax, c_harm, head, "another gene", color=style.SECONDARY, ha="right")
    pitch = PITCH
    start = head - 0.05
    ys = [start - (k + 0.5) * pitch for k in range(len(FURTHER))]
    ys.append(ys[-1] - pitch - 0.02)
    rule_y = ys[-2] - pitch / 2 - 0.01
    ax.plot([0.16, W - EDGE], [rule_y, rule_y], color=style.HAIRLINE, linewidth=style.LINE, zorder=2)
    bar_x = x(ORGANISM_BAR)
    ax.plot([bar_x, bar_x], [ys[-1] - pitch / 2, start + 0.01], color=style.SECONDARY, linewidth=style.LINE,
            dashes=(2.0, 1.6), zorder=2)
    sensitivity: dict[str, float] = {}
    for r in controls:
        sensitivity[r["organism"]] = min(sensitivity.get(r["organism"], 1.0), float(r["sens_same"]))
    for (word, org), yy in zip(list(FURTHER) + [APART], ys):
        p = prec[org]
        decided = verdict[org] in ("holds", "fails")
        _t(ax, c_label, yy, word, "tick", ha="right", bold=decided)
        passed = p["gate"] == "passed"
        _t(ax, c_ctrl + 0.04, yy, src.words("{organisms." + org + ".gate1_sensitivity}", bare=""), ha="right")
        if passed:
            ax.plot([c_ctrl + 0.075, c_ctrl + 0.095, c_ctrl + 0.135], [yy, yy - 0.017, yy + 0.02], color=style.INK,
                    linewidth=0.7, zorder=5, solid_capstyle="round", solid_joinstyle="round")
        _bar(ax, a0, yy, a1 - a0, 0.044, "track", z=1)
        _interval(ax, [x(float(p["idtrack_exact_lower"])), x(float(p["idtrack_exact_upper"]))], yy,
                  color=style.INK if passed else style.MUTED)
        D.mark(ax, x(float(p["idtrack_exact_share"])), yy, "idtrack", True, 3.2,
               color=style.INK if passed else style.MUTED)
        _t(ax, c_val, yy, _pct(src, f"organisms.{org}.primary_share"), ha="right")
        _t(ax, c_verdict, yy, verdict[org], bold=decided, color=style.INK if decided else style.SECONDARY)
        ties = src.after(f"after.sequence.ties.{org}")
        _bar(ax, t0, yy, t1 - t0, 0.044, "track", z=1)
        D.tied(ax, t0, yy - 0.044 / 2, xt(float(ties.value)) - t0, 0.044, z=3)
        _t(ax, c_ties, yy, src.words("{aft:after.sequence.ties." + org + "}; {aftk:after.sequence.ties_hold_gene."
                                     + org + "} of {aftn:after.sequence.ties_hold_gene." + org + "}"))
        _bar(ax, h0, yy, 0.22, 0.044, "track", z=1)
        _bar(ax, h0, yy, 0.22 * float(p["idtrack_other_gene_share"]) / 0.06, 0.044, "harm")
        _t(ax, c_harm, yy, _pct(src, f"organisms.{org}.another_gene_share"), ha="right")
    foot = ys[-1] - pitch / 2 - 0.005
    _axis(ax, a0, a1, foot, (0.5, 0.75, 1.0), ("50", "75", "100%"), lo=0.5, hi=1.0, broken=True)
    _axis(ax, t0, t1, foot, (0, 0.4), ("0", "40%"), lo=0.0, hi=0.4)
    _axis(ax, h0, h0 + 0.22, foot, (0, 0.06), ("0", "6%"), lo=0.0, hi=0.06)
    _t(ax, bar_x, foot - 0.035 - style.LEAD["small"] - 0.005, f"the bar, {D.percent(ORGANISM_BAR, 0)}",
       color=style.SECONDARY, ha="center", va="top")


# ---- f: retired gene ids beside Ensembl's own service ----------------------------------------------------------------


def service(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """Retired human gene ids, the held-out questions of the comparison with other tools. Left, the share each route
    does not read right (a complement from zero) and its share right: Ensembl's service followed to its end, IDTrack
    on recorded links (with its listing of every gene its statements name as a second mark, a vertical stroke), the
    service asked once; the paired difference between the first two beside their rows. Right, the same questions
    split by whether the gene history names a successor (an analysis after the opening, †): where it names one, the
    questions each route reads right; where it names none, the questions each answers with nothing. The title is
    the agreement where the gene history names a successor and what IDTrack adds where it names none; the paired
    difference stays drawn between its two rows."""
    title = src.words("where the gene history names a successor, IDTrack and Ensembl’s service agree: "
                      "{aftk:after.tools.successor.idtrack_right} and {aftk:after.tools.successor.followed_right} "
                      "of {aftn:after.tools.successor.idtrack_right} right; where none, IDTrack names a gene for "
                      "{aftk:after.tools.no_successor.idtrack_names_gene}",
                      bare="IDTrack on recorded links beside Ensembl’s service followed to its end")
    room = right - left - 0.17
    y = D.heading(fig, "f", D.wrap(fig, title, room, "title", True, vector=True), left, top)
    y = D.note(fig, src.words("{tools.old_ids} questions on retired human gene ids, split by what the gene history "
                              "names†", bare="questions on retired human gene ids"), left + 0.16, y - 0.012,
               size=NOTE)
    width = right - left
    height = y - bottom - 0.02
    ax = _canvas(fig, left, bottom, width, height)
    try:
        rates = {r["route"]: r for r in src.table(FOLLOWED, **SAMPLE)}
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    idtrack = f"idtrack_{sources.LABEL}_recorded"
    label, mk, b0, b1, c_all, c_one, c_none = 1.0, 1.06, 1.13, 1.52, 1.86, 2.24, width - 0.02
    x = _scale(b0, b1, 0.0, 0.1)
    pitch = 1.4 * PITCH
    lead = style.LEAD["small"]
    h1 = height - 0.06
    h2 = h1 - lead
    _t(ax, (c_one + c_none) / 2 - 0.12, h1, "the gene history names", color=style.SECONDARY, ha="center")
    _t(ax, (b0 + b1) / 2, h2, "not read right", color=style.SECONDARY, ha="center")
    _t(ax, c_all, h2, "right", color=style.SECONDARY, ha="right")
    _t(ax, c_one, h2, "one: right", color=style.SECONDARY, ha="right")
    _t(ax, c_none, h2, "none: nothing", color=style.SECONDARY, ha="right")
    y_service = h2 - 0.04 - pitch / 2
    y_call = y_service - 2.7 * pitch
    y_once = y_call - pitch
    routes = ((y_service, "service, to its end", "careful", "rest_followed", "tools.service_followed_share",
               "after.tools.successor.followed_right", "after.tools.no_successor.followed_nothing"),
              (y_call, "IDTrack, recorded links", "idtrack", idtrack, "tools.idtrack_recorded_share",
               "after.tools.successor.idtrack_right", "after.tools.no_successor.idtrack_nothing"),
              (y_once, "service, asked once", "usual", "rest_one", "tools.service_once_share",
               "after.tools.successor.once_right", "after.tools.no_successor.once_nothing"))
    for yy, words, kind, route, key, right_key, none_key in routes:
        bold = kind == "idtrack"
        _t(ax, label, yy, words, ha="right", bold=bold)
        D.mark(ax, mk, yy, kind, kind != "usual", 3.0)
        _bar(ax, b0, yy, b1 - b0, 0.044, "track", z=1)
        _bar(ax, b0, yy, min(x(1 - float(rates[route]["rate_und_wrong"])), b1) - b0, 0.044,
             "ink" if bold else "grey")
        _t(ax, c_all, yy, _pct(src, key), ha="right", bold=bold)
        _t(ax, c_one, yy, src.words("{aftk:" + right_key + "}"), ha="right", bold=bold)
        _t(ax, c_none, yy, src.words("{aftk:" + none_key + "}"), ha="right", bold=bold)
        if bold:
            # the listing of every gene its statements name, a stroke on the same row
            lx = x(1 - float(rates[f"{idtrack}_listing"]["rate_und_wrong"]))
            ax.plot([lx, lx], [yy - 0.034, yy + 0.034], color=style.INK, linewidth=1.1, zorder=6,
                    solid_capstyle="butt")
    # the paired difference between the service followed and IDTrack, between their rows
    ax.plot([mk + 0.035, mk + 0.05, mk + 0.05, mk + 0.035], [y_service, y_service, y_call, y_call],
            color=style.SECONDARY, linewidth=style.LINE, zorder=4)
    ym = (y_service + y_call) / 2
    _t(ax, mk - 0.04, ym + lead / 2, src.words("{valc:table1.retired_ids.margin} points", bare=""),
       color=style.SECONDARY, ha="right")
    _t(ax, mk - 0.04, ym - lead / 2, src.words("({vallow:table1.retired_ids.margin} to "
                                               "{valhigh:table1.retired_ids.margin})", bare=""),
       color=style.SECONDARY, ha="right")
    foot = y_once - pitch / 2 - 0.01
    _axis(ax, b0, b1, foot, (0, 0.05, 0.1), ("0", "5", "10%"), lo=0.0, hi=0.1)
    _t(ax, c_one, foot - 0.035, src.words("of {aftn:after.tools.successor.idtrack_right}"),
       color=style.SECONDARY, ha="right", va="top")
    _t(ax, c_none, foot - 0.035, src.words("of {aftn:after.tools.no_successor.walk_nothing}"),
       color=style.SECONDARY, ha="right", va="top")
    _t(ax, c_none, foot - 0.035 - lead, src.words(
        "{aftk:after.tools.no_successor.idtrack_names_gene.gene_tier} walked to a gene", bare=""),
       color=style.SECONDARY, ha="right", va="top")
    ky = foot - 0.035 - lead - 0.12
    ax.plot([0.08, 0.08], [ky - 0.034, ky + 0.034], color=style.INK, linewidth=1.1, zorder=6, solid_capstyle="butt")
    _t(ax, 0.14, ky, src.words("IDTrack, listing every gene its statements name: "
                               "{valc:tools.idtrack_recorded_share_listing}% right",
                               bare="IDTrack, listing every gene its statements name"),
       color=style.SECONDARY)


# ---- g: the evidence, kind by kind -------------------------------------------------------------------------------------


TRUTH_WORDS = {"committees": "authorities"}
"""The words a truth of panel g is named by on the sheet, where they differ from its name in the tables."""


def kinds(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """IDTrack's held-out human answers grouped by what decides them, each with its truth named at the row's right: a
    point with its interval on an axis from 50 % with the bar of the contests; where fewer than thirty units judge a
    row, its count. Each kind of evidence heads its rows, with its statement; a truth of the nomenclature
    authorities' records is named "authorities"."""
    y = _head(fig, "g", src.words(
        "where the successor by transcripts decides, answers are {valc:fig4.situations.content.same}% right by the "
        "nomenclature authorities’ records", bare="answers decided by the successor by transcripts, judged by the "
                                                  "nomenclature authorities’ records"), left, right, top)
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
            ("content", "the successor by transcripts", (
                ("within one", contest("content_where_record_silent", "same", "identical"),
                 "fig4.situations.content.same", "committees"),
                ("through a change", contest("content_where_record_silent", "chain", "identical"),
                 "fig4.situations.content.chain", "committees"),
                ("within one", by_kind[("content", "same", "sequence")], "engine.holder", "sequence"))),
            ("place", "the identical place", (
                ("through a change", contest("identical_place", "chain", "place_where_record_silent"),
                 "fig4.situations.ends.chain", "committees"),
                ("within one", contest("identical_place", "same", "place_where_record_silent"),
                 "fig4.situations.ends.same", "committees"))),
            ("keys", "a shared identifier", (
                ("within one", by_kind[("shared_identifier", "same", "sequence")],
                 "engine.record_ends.shared_identifier", "sequence"),)))
    except (sources.Awaited, IndexError, KeyError) as e:
        D.awaiting(ax, getattr(e, "what", str(e)), frame=False)
        return
    g0, label, a0, a1, c_val, c_judge = 0.22, 0.8, 0.86, 1.38, 1.445, width - 0.02
    x = _scale(a0, a1, 0.5, 1.0)
    pitch, gap = PITCH * 1.15, 0.0
    head = height - 0.05
    _t(ax, label, head, "assembly", color=style.SECONDARY, ha="right", va="center_baseline")
    _t(ax, c_judge, head, "judged by", color=style.SECONDARY, ha="right", va="center_baseline")
    yy = head - 0.03
    top_rows = yy
    for kind, words, rows in groups:
        yy -= pitch
        D.statement(ax, kind, 0.09, yy + 0.014, size=0.55)
        _t(ax, g0, yy, words, va="center_baseline")
        for k, (row_words, row, key, truth) in enumerate(rows):
            yy -= pitch
            _t(ax, label, yy, row_words, ha="right", va="center_baseline")
            _bar(ax, a0, yy + 0.012, a1 - a0, 0.044, "track", z=1)
            units = int(float(row.get("judged_units") or 0))
            if units >= ORGANISM_JUDGED:
                lo_col, hi_col = ("lineage_low", "lineage_high") if truth == "sequence" else ("low", "high")
                _interval(ax, [x(max(float(row[lo_col]), 0.5)), x(float(row[hi_col]))], yy + 0.012)
                D.mark(ax, x(float(row["share"])), yy + 0.012, "idtrack", True, 3.0)
                _t(ax, c_val, yy, _pct(src, key), va="center_baseline")
            else:
                few = _t(ax, a0 + 0.03, yy, src.words("{valk:" + key + "} of {valn:" + key + "}, too few",
                                                      bare="too few"), color=style.SECONDARY, z=4.5,
                         va="center_baseline")
                few.set_bbox({"facecolor": style.PAPER, "edgecolor": "none", "pad": 0.2})
            _t(ax, c_judge, yy, TRUTH_WORDS.get(truth, truth), color=style.SECONDARY, ha="right",
               va="center_baseline")
    foot = yy - pitch / 2 + 0.012
    bar = float(src.values.values["contests.bar"].raw) if "contests.bar" in src.values.values else None
    if bar is not None:
        bx = x(bar)
        ax.plot([bx, bx], [foot, top_rows - 0.04], color=style.SECONDARY, linewidth=style.LINE, dashes=(2.0, 1.6),
                zorder=2)
        _t(ax, bx, head, f"the bar, {D.percent(bar, 0)}", color=style.SECONDARY, ha="center",
           va="center_baseline")
    _axis(ax, a0, a1, foot, (0.5, 0.75, 1.0), ("50", "75", "100%"), lo=0.5, hi=1.0, broken=True)


# ---- the sheet ------------------------------------------------------------------------------------------------------


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    top = HEIGHT - 0.06
    opening(fig, src, top=top, bottom=4.68)
    fates(fig, src, left=EDGE, right=1.17, top=4.6, bottom=3.1)
    named(fig, src, left=1.21, right=3.12, top=4.6, bottom=3.1)
    ends(fig, src, left=3.16, right=W - EDGE, top=4.6, bottom=3.1)
    organisms(fig, src, top=3.02, bottom=1.77)
    service(fig, src, left=EDGE, right=EDGE + 2.9, top=1.69, bottom=EDGE)
    kinds(fig, src, left=EDGE + 2.94, right=W - EDGE, top=1.69, bottom=EDGE)
    return fig
