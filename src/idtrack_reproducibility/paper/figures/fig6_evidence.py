"""Figure 6: what each answer rests on. Every answer shows what it rests on, and both kinds of evidence, Ensembl's
record and an inferred link, are judged by the sequence of the old gene.

- a, the opener (no title): one old gene id and the gene of the release asked, tied by the four statements an answer
  can rest on, and a retired id that only Ensembl's record of transcripts carries on, with the key of the two kinds
  of evidence (`opening`);
- b, what became of the human gene ids of the graph's first release (`fates`);
- c, where Ensembl's record names a successor, judged by sequence (`named`);
- d, where the record ends: what an inferred link names, judged by sequence (`ends`);
- e, the organisms on which nothing was developed, judged by rules fixed beforehand (`organisms`);
- f, retired gene ids beside Ensembl's own service, split by whether the gene record names a successor (`service`);
- g, the evidence kind by kind, each with its truth (`kinds`);
- h, a class that no identifier sees: genes that kept their id while their molecules moved (`unseen`).

Sources: the experiments `record`, `sequence`, `tools`, `contests`, `reliability` and `recount` (docs/experiments),
the stored cases of Figures 2 and 4 (`paper.cases`), and the table of analyses made after the held-out half was
opened (`results/paper/after_opening.tsv`).
"""
from __future__ import annotations

from pathlib import Path

from matplotlib.patches import PathPatch, Polygon, Rectangle
from matplotlib.path import Path as Outline
from matplotlib.textpath import TextToPath

from idtrack_reproducibility.paper import cases as C
from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper.figures import blank, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources
from idtrack_reproducibility.paper.keys.record import ORGANISM_BAR, ORGANISM_JUDGED
from idtrack_reproducibility.target import TARGET

__all__ = ["HEADLINE", "HEIGHT", "draw", "ends", "fates", "kinds", "named", "opening", "organisms", "service",
           "unseen"]

HEIGHT = 6.45
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
HEADLINE = ("Every answer shows what it rests on, and both kinds of evidence, Ensembl's record and an inferred link, "
            "are judged by the sequence of the old gene.")
W = style.WIDTH
NOTE = "small"
"""The size of the panels' notes: the smallest type, so that eight panels and their notes fit one sheet."""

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


# ---- private helpers: text measured and broken, a panel's canvas in inches, bars and units ----------------------


def _width(fig, text: str, size: str, bold: bool = False) -> float:
    """The width in inches of one line of `text` as the sheet sets it: the larger of the font's own advance (what
    the PDF sets) and the width the raster renderer gives (what the PNG sets)."""
    weight = "bold" if bold else "normal"
    t = fig.text(0, 0, text, fontsize=style.SIZE[size], fontweight=weight)
    raster = t.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi
    font = t.get_fontproperties()
    t.remove()
    vector = TextToPath().get_text_width_height_descent(text, font, ismath=False)[0] / 72
    return max(raster, vector)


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
        y = D.note(fig, _wrap(fig, note, room, NOTE), left + 0.16, y - 0.012, size=NOTE)
    return y


def _canvas(fig, left: float, bottom: float, width: float, height: float):
    """A blank axis whose data units are inches from its own lower left corner."""
    return blank(fig, left, bottom, width, height, xlim=(0, width), ylim=(0, height))


def _t(ax, x: float, y: float, text: str, size: str = "small", color: str = style.INK, ha: str = "left",
       va: str = "center", bold: bool = False, z: float = 6):
    return ax.text(x, y, text, fontsize=style.SIZE[size], color=color, ha=ha, va=va,
                   fontweight="bold" if bold else "normal", zorder=z, linespacing=1.12)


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
        _t(ax, x, y - 0.035, text, "small", style.SECONDARY, ha="center", va="top")
    if broken:
        for dx in (-0.009, 0.009):
            ax.plot([x0 + 0.025 + dx - 0.008, x0 + 0.025 + dx + 0.008], [y - 0.017, y + 0.017], color=style.SECONDARY,
                    linewidth=style.LINE, zorder=5)


def _interval(ax, xs, y: float, color: str = style.INK) -> None:
    ax.plot(xs, [y, y], color=color, linewidth=style.LINE, zorder=5, solid_capstyle="butt")
    for x in xs:
        ax.plot([x, x], [y - 0.013, y + 0.013], color=color, linewidth=style.LINE, zorder=5)


def _unit(ax, x: float, y: float, size: float, how: str) -> None:
    """One unit of a unit chart centred at (x, y): "another" (orange: on another gene), "tie" (half filled in ink: a
    tie that holds the right gene beside another), "holds" (ink), "short" (open in ink) or "fails" (orange)."""
    h = size / 2
    if how == "tie":
        ax.add_patch(Rectangle((x - h, y - h), size, size, facecolor=style.PAPER, edgecolor=style.INK,
                               linewidth=0.5, zorder=4))
        ax.add_patch(Polygon([(x - h, y - h), (x + h, y - h), (x - h, y + h)], closed=True, facecolor=style.INK,
                             edgecolor="none", zorder=4))
        return
    face = {"another": style.HARM, "fails": style.HARM, "holds": style.INK, "short": style.PAPER}[how]
    ax.add_patch(Rectangle((x - h, y - h), size, size, facecolor=face, edgecolor=style.INK if how == "short" else face,
                           linewidth=0.5, zorder=4))


def _tied(ax, x0: float, x1: float, y: float, height: float) -> None:
    """A bar of ties: open in ink, its lower left half filled (the half-filled mark of a tie)."""
    ax.add_patch(Rectangle((x0, y - height / 2), x1 - x0, height, facecolor=style.PAPER, edgecolor=style.INK,
                           linewidth=0.5, zorder=3))
    ax.add_patch(Polygon([(x0, y - height / 2), (x1, y - height / 2), (x0, y + height / 2)], closed=True,
                         facecolor=style.INK, edgecolor="none", zorder=3))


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


def _cell(ax, x: float, y: float, lines) -> None:
    """One or two lines of small text in a card's band, centred on the band's height y."""
    if len(lines) == 1:
        _t(ax, x, y, lines[0])
    else:
        _t(ax, x, y + 0.042, lines[0])
        _t(ax, x, y - 0.042, lines[1])


def opening(fig, src: Sources, top: float, bottom: float) -> None:
    """The opener, without a title. Left: a gene id of an earlier release and the gene of the release asked, as two
    cards tied by the four statements an answer can rest on (Ensembl's gene record with its replacement and score,
    the gene that holds the old gene's transcripts, the gene at its place, the records of other databases that were
    its own; `cases_fig4.json`). Right: a retired id whose gene record names no successor and whose transcript
    Ensembl's record of transcripts carries on to a gene of today (the first case of its class in the sequence
    experiment's table of named cases): a recorded link, a solid blue ribbon. Under it the key of the two kinds of
    evidence by their fill."""
    style.letter(fig, "a", style.MARGIN, top + 0.012)
    height = top - bottom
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
    line1 = height - 0.045
    # left: four statements, one answer
    cw, xa, xb = 0.84, 0.19, 2.42
    mid = (xa + cw + xb) / 2
    _t(ax, mid, line1, "four statements, one answer", bold=True, ha="center")
    for x, release in ((xa, st["a"]), (xb, st["b"])):
        _t(ax, x + cw / 2, line1, f"release {release}, {years[release]}", color=style.SECONDARY, ha="center")
    card_top, card_bottom = height - 0.1, 0.02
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
        for y, lines in zip(ys, ((gene,), (content,), place(side), keys(side))):
            _cell(ax, x + 0.055, y, lines)
    facts = (("record", "Ensembl’s gene record",
              f"replaced at {replaced[0]['new_release']}, score {replaced[0]['score']:g}" if replaced
              else "the same id"),
             ("content", "holder of its transcripts", None),
             ("place", "the gene at its place", f"{D.count(covered)} of {D.count(st['place']['bases_of_old'])} bases"),
             ("keys", "other databases’ records", "both its own, today too"))
    m0, m1 = xa + cw, xb
    for (kind, head, fact), y in zip(facts, ys):
        meaning = D.STATEMENTS[kind][1]
        D.tinted(ax, xa + 0.02, y - pitch / 2 + 0.006, xb + cw - xa - 0.04, pitch - 0.012,
                 "grey" if meaning == "ink" else meaning, head, rounding=0.02, z=3.5)
        # a fact the cards already carry is not repeated: the content's tie of three strokes needs its room
        D.tie(ax, kind, m0, m1, y - (0.062 if fact else 0.045))
        D.statement(ax, kind, m0 + 0.1, y + (0.016 if fact else 0.02), size=0.5)
        _t(ax, m0 + 0.21, y + (0.047 if fact else 0.02), head, bold=True)
        if fact:
            _t(ax, m0 + 0.21, y - 0.017, fact, color=style.SECONDARY)
    # right: where the gene record is silent, the record of transcripts carries the id on
    cw2, xc, xd = 0.71, 3.34, 4.41
    _t(ax, (xc + xd + cw2) / 2, line1, "where the gene record is silent", bold=True, ha="center")
    line2 = line1 - style.LEAD["small"] - 0.01
    for x, release in ((xc, last), (xd, TARGET)):
        _t(ax, x + cw2 / 2, line2, f"release {release}, {years[release]}", color=style.SECONDARY, ha="center")
    top2 = line2 - 0.055
    pitch2 = pitch
    bottom2 = top2 - 0.115 - 2 * pitch2 - 0.012
    rule2 = _card(ax, xc, bottom2, cw2, top2, case["old_name"] or case["gene_id"], answer=False)
    _card(ax, xd, bottom2, cw2, top2, case["name_at_target"], answer=True)
    ys2 = [rule2 - 0.006 - (k + 0.5) * pitch2 for k in range(2)]
    n2 = int(case["transcripts"])
    for x, lines in ((xc, ((case["gene_id"],), (f"its {n2} transcript" + ("" if n2 == 1 else "s"),))),
                     (xd, ((case["gene_at_target"],), ("holds it" if n2 == 1 else "holds them",)))):
        for y, text in zip(ys2, lines):
            _cell(ax, x + 0.04, y, text)
    m2, m3 = xc + cw2, xd
    for kind, y in zip(("record", "content"), ys2):
        D.tinted(ax, xc + 0.02, y - pitch2 / 2 + 0.006, xd + cw2 - xc - 0.04, pitch2 - 0.012, "history",
                 D.STATEMENTS[kind][0], rounding=0.02, z=3.5)
        D.statement(ax, kind, (m2 + m3) / 2, y + 0.04, size=0.42)
    y = ys2[0] - 0.035
    ax.plot([m2, m2 + 0.1], [y, y], color=style.INK, linewidth=style.THREAD["focus"], zorder=4,
            solid_capstyle="butt")
    D.knot(ax, "none", m2 + 0.135, y, size=4.2, z=6)
    _t(ax, m2 + 0.17, y, "none")
    D.ribbon(ax, [m2, m3], [ys2[1] - 0.035] * 2, "record", "path", z=4)
    D.fills(fig, xc, bottom + bottom2 - 0.025,
            (("record", "Ensembl’s record, either tier"), ("inferred", "an inferred link")), pitch=0.12)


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
        f"of the human gene ids of {years[first]}, {{record.fates_ended_share}} end with no recorded successor",
        bare=f"what became of the human gene ids of {years[first]}"), left, right, top,
        "every human gene id of the first release of the graph; the parts in points of all of them")
    height = y - bottom - 0.03
    ax = _canvas(fig, left, bottom, right - left, height)
    gene, second = share["replaced_gene_record"], share["replaced_by_transcript_record"]
    same, ended = share["same"], share["no_recorded_successor"]
    there = share["no_recorded_successor:gene_there"]
    xa, xb, bar, gap = 0.04, 0.40, 0.05, 0.045
    y1 = height - 0.11
    y0 = 0.01
    scale = y1 - y0 - 2 * gap
    for x, release in ((xa + bar / 2, first), (xb + bar / 2, TARGET)):
        _t(ax, x, height - 0.04, str(years[release]), color=style.SECONDARY, ha="center")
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
    _t(ax, lx, ly, "unchanged")
    _t(ax, lx, ly - lead - 0.005, src.words("{record.fates_unchanged_share}", bare=""), "tick", bold=True)
    # the record's part, enlarged beside the stack, split by tier; the ended part beside its own
    ey = min(eb - 0.02, ea + 2 * lead + 0.02)
    ly -= 2 * lead + 0.04
    _t(ax, lx, ly, "carried on by the")
    _t(ax, lx, ly - lead, src.words("record, {record.fates_carried_share}", bare="record"))
    zt = ly - lead - 0.05
    zb = max(zt - 0.15, ey + 0.06)
    split = zb + (zt - zb) * second / (gene + second)
    for (a, b), fill, says in (((zb, split), style.ground("record"), "transcripts"),
                               ((split, zt), style.HISTORY, "gene record")):
        part = Rectangle((lx, a), 0.035, b - a, facecolor=fill, edgecolor=style.HISTORY, linewidth=0.5, zorder=4)
        part.set_gid(f"ground:record:{says}")
        ax.add_patch(part)
    ax.plot([xb + bar, lx], [cb, zt], color=style.HISTORY, linewidth=0.4, zorder=3)
    ax.plot([xb + bar, lx], [ca, zb], color=style.HISTORY, linewidth=0.4, zorder=3)
    _t(ax, lx + 0.06, (split + zt) / 2, src.words("gene record {record.fates_gene_tier_points}", bare="gene record"),
       color=style.SECONDARY)
    _t(ax, lx + 0.06, (zb + split) / 2, src.words("transcripts {record.fates_second_tier_points}",
                                                   bare="transcripts"), color=style.SECONDARY)
    _t(ax, lx, ey, src.words("ended, {record.fates_ended_share};", bare="ended;"))
    _t(ax, lx, ey - lead, src.words("{record.fates_ended_gene_at_place_points} with a gene", bare="most with a gene"),
       color=style.SECONDARY)
    _t(ax, lx, ey - 2 * lead, "at their place", color=style.SECONDARY)


# ---- c: where the record names a successor --------------------------------------------------------------------------


def _rows(top: float, n: int, pitch: float) -> list[float]:
    return [top - (k + 0.5) * pitch for k in range(n)]


def named(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """Where Ensembl's record names a successor, judged by the sequence of the old gene: per organism, through a
    change of assembly, the share of retired ids whose successors include the gene of the old sequence (a solid blue
    bar) and the share whose only successor is that gene (a thin blue outline under it), each with its value; then
    the first share within one assembly, for the organisms whose record has such ids."""
    y = _head(fig, "c", src.words(
        "where Ensembl’s record names a successor, the answer holds the gene of the old sequence for "
        "{sequence.contains_across_human_share} of retired human ids across a change of assembly",
        bare="where Ensembl’s record names a successor, the answer holds the gene of the old sequence"), left, right,
        top, src.words(
        "truth: the sequence of the old gene’s transcripts aligned to today’s genome; the gene’s own record names a "
        "successor for {sequence.record_names_gene_tier_human_share} of {sequence.record_names_human_retired} retired "
        "human ids", bare="truth: the sequence of the old gene’s transcripts aligned to today’s genome"))
    width = right - left
    height = y - bottom - 0.02
    ax = _canvas(fig, left, bottom, width, height)
    try:
        rows = {(r["organism"], r["scope"]): r for r in src.table(CALIBRATION, decile="all")}
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    label, a0, a1, c1, c2, c3 = 0.52, 0.57, 0.97, 1.21, 1.46, width - 0.02
    x = _scale(a0, a1)
    pitch = 0.078
    h1 = height - 0.035
    h2 = h1 - style.LEAD["small"]
    _t(ax, (a0 + c2) / 2 - 0.04, h1, "through a change of assembly", color=style.SECONDARY, ha="center")
    _t(ax, c3, h1, "within one", color=style.SECONDARY, ha="right")
    for c, words, fill, thick in ((c1, "include", "record", 0.02), (c2, "only it", "hollow", 0.014)):
        w = _width(fig, words, "small")
        _t(ax, c, h2, words, color=style.SECONDARY, ha="right")
        _bar(ax, c - w, h2 - 0.05, w, thick, fill)
    _t(ax, c3, h2, "assembly", color=style.SECONDARY, ha="right")
    ys = _rows(h2 - 0.07, len(DEVELOPED), pitch)
    for (word, org), yy in zip(DEVELOPED, ys):
        _t(ax, label, yy, word, "tick", ha="right")
        _bar(ax, a0, yy, a1 - a0, 0.05, "track", z=1)
        row = rows.get((org, "across"))
        if row:
            _bar(ax, a0, yy + 0.008, x(float(row["include_exact"])) - a0, 0.03, "record")
            _bar(ax, a0, yy - 0.017, x(float(row["every_right"])) - a0, 0.014, "hollow")
            _t(ax, c1, yy, _pct(src, f"sequence.contains_across_{word}_share"), ha="right")
            _t(ax, c2, yy, _pct(src, f"sequence.only_across_{word}_share"), ha="right")
        if (org, "within") in rows and word in WITHIN:
            _t(ax, c3, yy, _pct(src, f"sequence.contains_within_{WITHIN[word]}_share"), ha="right")
        else:
            _t(ax, c3, yy, D.NOT_JUDGED, color=style.SECONDARY, ha="right")
    _axis(ax, a0, a1, ys[-1] - pitch / 2 - 0.005, (0, 0.5, 1), ("0", "50", "100%"))


# ---- d: where the record ends ------------------------------------------------------------------------------------------


def ends(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """Where neither tier of Ensembl's record names a successor, on held-out lineages: per organism, of the ids whose
    old sequence lies in exactly one gene of today, the share the call answers with exactly that gene (a hatched green
    bar: an inferred link) and the share it answers with another gene (orange, under it); of its inferred answers,
    the share that is exactly that gene (a circle with its interval); and of the ids whose sequence lies in no gene,
    the share it leaves unanswered (the dashed open square of no gene)."""
    y = _head(fig, "d", src.words(
        "where the record ends, an inferred link names exactly the gene of the old sequence for "
        "{valc:sequence.inferred_right_human_share}% of its human answers",
        bare="where the record ends, an inferred link names the gene of the old sequence"), left, right, top,
        src.words(
        "held-out lineages; neither tier of the record names a successor for {sequence.ends_mouse_share} (mouse) to "
        "{sequence.ends_human_share} (human) of retired ids, and one gene of today holds the old sequence for "
        "{sequence.ends_one_gene_human_share} of the human ones",
        bare="held-out lineages, where neither tier of the record names a successor"))
    width = right - left
    height = y - bottom - 0.02
    ax = _canvas(fig, left, bottom, width, height)
    try:
        reach = {r["organism"]: r for r in src.table(RECORD_ENDS, scope="all", fold="sealed")}
        prec = {r["organism"]: r for r in src.table(PRECISION, scope="all", fold="sealed")}
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    label, a0, a1, c1, c2 = 0.52, 0.57, 1.13, 1.47, width - 0.02
    x = _scale(a0, a1)
    pitch = 0.078
    h1 = height - 0.035
    h2 = h1 - style.LEAD["small"]
    _t(ax, c1, h1, "answered", color=style.SECONDARY, ha="right")
    _bar(ax, c1 - 0.17, h2, 0.15, 0.028, "inferred")
    _t(ax, c2, h1, "right", color=style.SECONDARY, ha="right")
    D.mark(ax, c2 - 0.08, h2, "idtrack", True, 3.0)
    ys = _rows(h2 - 0.05, len(DEVELOPED), pitch)
    for (word, org), yy in zip(DEVELOPED, ys):
        _t(ax, label, yy, word, "tick", ha="right")
        _bar(ax, a0, yy, a1 - a0, 0.05, "track", z=1)
        e, p = reach.get(org), prec.get(org)
        if e:
            _bar(ax, a0, yy + 0.008, x(float(e["idtrack_reaches"])) - a0, 0.028, "inferred")
            _bar(ax, a0, yy - 0.016, max(x(float(e["idtrack_other_gene"])) - a0, 0.006), 0.01, "harm")
            _t(ax, c1, yy, _pct(src, f"sequence.inferred_answers_{word}_share"), ha="right")
        if p:
            _interval(ax, [x(float(p["idtrack_exact_lower"])), x(float(p["idtrack_exact_upper"]))], yy + 0.015)
            D.mark(ax, x(float(p["idtrack_exact_share"])), yy + 0.015, "idtrack", True, 2.6)
            D.knot(ax, "none", x(float(p["idtrack_silent_share"])), yy - 0.021, size=2.7, z=6)
            _t(ax, c2, yy, _pct(src, f"sequence.inferred_right_{word}_share"), ha="right")
    foot = ys[-1] - pitch / 2 - 0.005
    _axis(ax, a0, a1, foot, (0, 0.5, 1), ("0", "50", "100%"))
    ky = foot - 0.15
    _bar(ax, 0.06, ky, 0.13, 0.01, "harm")
    _t(ax, 0.22, ky, src.words("another gene, human {valc:sequence.inferred_another_gene_human_share}%",
                               bare="another gene"))
    D.knot(ax, "none", 0.125, ky - style.LEAD["small"], size=3.2, z=6)
    _t(ax, 0.22, ky - style.LEAD["small"], src.words(
        "no gene, left unanswered: human {valc:sequence.inferred_no_gene_human_share}%", bare="no gene, left unanswered"))


# ---- e: the organisms on which nothing was developed -------------------------------------------------------------------


def organisms(fig, src: Sources, top: float, bottom: float) -> None:
    """The six organisms on which nothing was developed, and zebrafish apart under a rule: the instrument's control
    with a tick where it passed; the share of inferred answers that are exactly the sequence's gene with its interval,
    on an axis from 50 % with the bar fixed beforehand; the verdict by the rules fixed beforehand, computed here from
    the same table; the share of answers that are ties, half filled, and how many of them hold the sequence's gene (an
    analysis after the held-out half was opened); the share on another gene (orange)."""
    left, right = style.MARGIN, W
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
    below = [w for w, o in FURTHER if float(prec[o]["idtrack_exact_share"]) < ORGANISM_BAR]
    title = (f"on {NUMBER_WORDS[len(FURTHER)]} further organisms, judged by rules fixed beforehand: "
             f"{_listed(hold)} {'holds' if len(hold) == 1 else 'hold'}")
    note = src.words(
        "{organisms.judged} judged, {organisms.hold} hold, {organisms.fail} " + ("fails" if len(fail) == 1 else "fail")
        + f" ({_listed(fail)}); the controls did not pass in {_listed(unjudged)}, whose shares are shown and not "
          f"judged; what lowers {_listed(below)} is ties, an analysis after the held-out half was opened "
          "(Supplementary Table 3)",
        bare=f"the controls did not pass in {_listed(unjudged)}, whose shares are shown and not judged")
    y = _head(fig, "e", title, left, right, top, note)
    height = y - bottom - 0.01
    ax = _canvas(fig, 0.0, bottom, W, height)
    c_label, c_ctrl, a0, a1, c_val = 0.85, 1.18, 1.46, 2.58, 2.86
    c_verdict, t0, t1, c_ties, h0, c_harm = 2.94, 3.44, 3.74, 3.79, 4.66, W - 0.03
    x = _scale(a0, a1, 0.5, 1.0)
    xt = _scale(t0, t1, 0.0, 0.4)
    head = height - 0.04
    _t(ax, c_ctrl + 0.02, head, "control", color=style.SECONDARY, ha="center")
    _t(ax, (a0 + a1) / 2, head, "inferred answers exactly right", color=style.SECONDARY, ha="center")
    _t(ax, c_verdict, head, "verdict", color=style.SECONDARY)
    _t(ax, t0, head, "ties; those holding its gene", color=style.SECONDARY)
    _t(ax, c_harm, head, "another gene", color=style.SECONDARY, ha="right")
    pitch = 0.068
    start = head - 0.045
    ys = [start - (k + 0.5) * pitch for k in range(len(FURTHER))]
    ys.append(ys[-1] - pitch - 0.02)
    rule_y = ys[-2] - pitch / 2 - 0.01
    ax.plot([0.16, W - 0.03], [rule_y, rule_y], color=style.HAIRLINE, linewidth=style.LINE, zorder=2)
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
        _tied(ax, t0, xt(float(ties.value)), yy, 0.044)
        _t(ax, c_ties, yy, src.words("{aft:after.sequence.ties." + org + "}; {aftk:after.sequence.ties_hold_gene."
                                     + org + "} of {aftn:after.sequence.ties_hold_gene." + org + "}"))
        _bar(ax, h0, yy, 0.22, 0.044, "track", z=1)
        _bar(ax, h0, yy, 0.22 * float(p["idtrack_other_gene_share"]) / 0.06, 0.044, "harm")
        _t(ax, c_harm, yy, _pct(src, f"organisms.{org}.another_gene_share"), ha="right")
    foot = ys[-1] - pitch / 2 - 0.005
    _axis(ax, a0, a1, foot, (0.5, 0.75, 1.0), ("50", "75", "100%"), lo=0.5, hi=1.0, broken=True)
    _axis(ax, t0, t1, foot, (0, 0.4), ("0", "40%"), lo=0.0, hi=0.4)
    _axis(ax, h0, h0 + 0.22, foot, (0, 0.06), ("0", "6%"), lo=0.0, hi=0.06)
    _t(ax, a0 - 0.06, foot - 0.06, "from 50%: every share lies above it", color=style.SECONDARY, ha="right")
    _t(ax, bar_x, foot - 0.06, "the bar", color=style.SECONDARY, ha="center")


# ---- f: retired gene ids beside Ensembl's own service ----------------------------------------------------------------


def service(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """Retired human gene ids, the held-out questions of the comparison with other tools. Left, the share each route
    does not read right (a complement from zero) and its share right: Ensembl's service followed to its end, one call
    on recorded links (with its listing of every gene a statement names as a second, open mark), the service asked
    once; the paired difference between the first two between their rows. Right, the same questions split by whether
    the gene record names a successor (an analysis after the held-out half was opened): where it names one, the
    questions each route reads right; where it names none, the questions a walk of the gene record and the call
    answer with nothing, and the questions on which the call names a gene, most from Ensembl's record of
    transcripts."""
    y = _head(fig, "f", src.words(
        "where the gene record names a successor, one call reads {aftk:after.tools.successor.idtrack_right} of "
        "{aftn:after.tools.successor.idtrack_right} retired gene ids right"), left, right, top, src.words(
        "{tools.old_ids} held-out questions on retired human gene ids, a sample of hard cases; truth: where the gene "
        "record names no successor, no gene; open mark: the set the call was judged on until the day before the "
        "held-out half was opened; the split is an analysis after it (Supplementary Table 3)",
        bare="held-out questions on retired human gene ids, a sample of hard cases"))
    width = right - left
    height = y - bottom - 0.02
    ax = _canvas(fig, left, bottom, width, height)
    try:
        rates = {r["route"]: r for r in src.table(FOLLOWED, **SAMPLE)}
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    idtrack = f"idtrack_{sources.LABEL}_recorded"
    label, mk, b0, b1, c_all, c_one, c_none = 0.78, 0.83, 0.90, 1.30, 1.56, 1.98, width - 0.02
    x = _scale(b0, b1, 0.0, 0.1)
    pitch = 0.08
    lead = style.LEAD["small"]
    h1 = height - 0.035
    h2 = h1 - lead
    _t(ax, (c_one + c_none) / 2 - 0.08, h1, "the gene record names", color=style.SECONDARY, ha="center")
    _t(ax, (b0 + b1) / 2, h2, "not read right", color=style.SECONDARY, ha="center")
    _t(ax, c_all, h2, "right", color=style.SECONDARY, ha="right")
    _t(ax, c_one, h2, "one: right", color=style.SECONDARY, ha="right")
    _t(ax, c_none, h2, "none: nothing", color=style.SECONDARY, ha="right")
    y_service = h2 - 0.035 - pitch / 2
    y_margin = y_service - pitch / 2 - lead
    y_call = y_margin - lead - pitch / 2
    y_once = y_call - pitch
    y_walk = y_once - pitch
    routes = ((y_service, "service, to its end", "careful", "rest_followed", "tools.service_followed_share",
               "after.tools.successor.followed_right"),
              (y_call, "one call", "idtrack", idtrack, "tools.idtrack_recorded_share",
               "after.tools.successor.idtrack_right"),
              (y_once, "service, asked once", "usual", "rest_one", "tools.service_once_share",
               "after.tools.successor.once_right"))
    for yy, words, kind, route, key, right_key in routes:
        bold = kind == "idtrack"
        _t(ax, label, yy, words, ha="right", bold=bold)
        D.mark(ax, mk, yy, kind, True, 3.0)
        _bar(ax, b0, yy, b1 - b0, 0.044, "track", z=1)
        _bar(ax, b0, yy, min(x(1 - float(rates[route]["rate_und_wrong"])), b1) - b0, 0.044,
             "ink" if bold else "grey")
        _t(ax, c_all, yy, _pct(src, key), ha="right", bold=bold)
        _t(ax, c_one, yy, src.words("{aftk:" + right_key + "}"), ha="right", bold=bold)
        if bold:
            listing = rates[f"{idtrack}_listing"]
            D.mark(ax, x(1 - float(listing["rate_und_wrong"])), yy, "idtrack", False, 3.2)
            _t(ax, c_none, yy, src.words("{aftk:after.tools.no_successor.idtrack_nothing}"), ha="right", bold=True)
    ax.plot([mk + 0.035, mk + 0.05, mk + 0.05, mk + 0.035], [y_service, y_service, y_call, y_call],
            color=style.SECONDARY, linewidth=style.LINE, zorder=4)
    _t(ax, mk - 0.04, y_margin + lead / 2, src.words("{valc:table1.retired_ids.margin} points, behind", bare="behind"),
       color=style.SECONDARY, ha="right")
    _t(ax, mk - 0.04, y_margin - lead / 2, src.words("({vallow:table1.retired_ids.margin} to "
                                                     "{valhigh:table1.retired_ids.margin})", bare=""),
       color=style.SECONDARY, ha="right")
    _t(ax, label, y_walk, "walk of the gene record", ha="right")
    D.mark(ax, mk, y_walk, "careful", True, 3.0)
    _t(ax, c_none, y_walk, src.words("{aftk:after.tools.no_successor.walk_nothing}"), ha="right")
    foot = y_walk - pitch / 2
    _axis(ax, b0, b1, foot, (0, 0.1), ("0", "10%"), lo=0.0, hi=0.1)
    _t(ax, c_one, foot - 0.035, src.words("of {aftn:after.tools.successor.idtrack_right}"),
       color=style.SECONDARY, ha="right", va="top")
    _t(ax, c_none, foot - 0.035, src.words("of {aftn:after.tools.no_successor.walk_nothing}"),
       color=style.SECONDARY, ha="right", va="top")
    n_none = int(src.after("after.tools.no_successor.walk_nothing").n)
    k_gene = int(src.after("after.tools.no_successor.idtrack_names_gene").k)
    cy = foot - 0.035 - lead - 0.05
    _bar(ax, 0.06, cy, 0.4 * k_gene / n_none, 0.03, "record")
    _t(ax, 0.06 + 0.4 * k_gene / n_none + 0.04, cy - lead / 2, src.words(
        "where the gene record names none, the call names a gene for\n"
        "{aftk:after.tools.no_successor.idtrack_names_gene}, {aftk:after.tools.no_successor.idtrack_names_gene."
        "transcript_tier} of them from Ensembl’s record of transcripts"))


# ---- g: the evidence, kind by kind -------------------------------------------------------------------------------------


def kinds(fig, src: Sources, left: float, right: float, top: float, bottom: float) -> None:
    """IDTrack's held-out human answers grouped by what decides them, each with its truth named at the row's right: a
    point with its interval on an axis from 50 % with the bar of the contests; where fewer than thirty units judge a
    row, its count. Under a rule the cells of human and mouse with thirty units, by verdict at the bar (an analysis
    after the held-out half was opened)."""
    y = _head(fig, "g", src.words(
        "answers decided by the holder of a gene’s transcripts are right for {valc:fig4.situations.content.same}%, judged "
        "by the committees’ records", bare="answers decided by the holder of a gene’s transcripts, judged by the "
                                           "committees’ records"), left, right, top,
        "held-out human answers; only the situations the call answers; the place and the shared identifier decide "
        "where the record ends; the row of cells is an analysis after the held-out half was opened (Supplementary "
        "Table 3)")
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
            ("content", "holder of transcripts", (
                ("within one", contest("content_where_record_silent", "same", "identical"),
                 "fig4.situations.content.same", "committees"),
                ("through a change", contest("content_where_record_silent", "chain", "identical"),
                 "fig4.situations.content.chain", "committees"),
                ("within one", by_kind[("content", "same", "sequence")], "engine.holder", "sequence"))),
            ("place", "identical place", (
                ("through a change", contest("identical_place", "chain", "place_where_record_silent"),
                 "fig4.situations.ends.chain", "committees"),
                ("within one", contest("identical_place", "same", "place_where_record_silent"),
                 "fig4.situations.ends.same", "committees"))),
            ("keys", "shared identifier", (
                ("within one", by_kind[("shared_identifier", "same", "sequence")],
                 "engine.record_ends.shared_identifier", "sequence"),)))
    except (sources.Awaited, IndexError, KeyError) as e:
        D.awaiting(ax, getattr(e, "what", str(e)), frame=False)
        return
    g0, label, a0, a1, c_val, c_judge = 0.16, 1.3, 1.36, 1.84, 1.87, width - 0.02
    x = _scale(a0, a1, 0.5, 1.0)
    pitch, gap = 0.068, 0.014
    head = height - 0.035
    _t(ax, label, head, "assembly", color=style.SECONDARY, ha="right")
    _t(ax, c_judge, head, "judged by", color=style.SECONDARY, ha="right")
    yy = head - 0.03
    top_rows = yy
    for kind, words, rows in groups:
        for k, (row_words, row, key, truth) in enumerate(rows):
            yy -= pitch
            if k == 0:
                D.statement(ax, kind, 0.07, yy, size=0.36)
                _t(ax, g0, yy, words, va="center_baseline")
            _t(ax, label, yy, row_words, ha="right", va="center_baseline")
            _bar(ax, a0, yy, a1 - a0, 0.044, "track", z=1)
            units = int(float(row.get("judged_units") or 0))
            if units >= ORGANISM_JUDGED:
                lo_col, hi_col = ("lineage_low", "lineage_high") if truth == "sequence" else ("low", "high")
                _interval(ax, [x(max(float(row[lo_col]), 0.5)), x(float(row[hi_col]))], yy)
                D.mark(ax, x(float(row["share"])), yy, "idtrack", True, 3.0)
                _t(ax, c_val, yy, _pct(src, key), va="center_baseline")
            else:
                few = _t(ax, a0 + 0.03, yy, src.words("{valk:" + key + "} of {valn:" + key + "}, too few",
                                                      bare="too few"), color=style.SECONDARY, z=4.5,
                         va="center_baseline")
                few.set_bbox({"facecolor": style.PAPER, "edgecolor": "none", "pad": 0.2})
            _t(ax, c_judge, yy, truth, color=style.SECONDARY, ha="right", va="center_baseline")
        yy -= gap
    foot = yy + gap - pitch / 2
    bar = float(src.values.values["contests.bar"].raw) if "contests.bar" in src.values.values else None
    if bar is not None:
        bx = x(bar)
        ax.plot([bx, bx], [foot, top_rows], color=style.SECONDARY, linewidth=style.LINE, dashes=(2.0, 1.6),
                zorder=2)
        _t(ax, bx, top_rows + 0.005, "the bar", color=style.SECONDARY, ha="center", va="bottom")
    _axis(ax, a0, a1, foot, (0.5, 0.75, 1.0), ("50", "75", "100%"), lo=0.5, hi=1.0, broken=True)
    cells = sorted(((row.value, name) for name, row in src.after_rows.items()
                    if name.startswith("after.contests.situations.") and name.count(".") >= 6),
                   key=lambda c: ({"holds": 0, "short": 1, "fails": 2}.get(c[0], 3), c[1]))
    cy = foot - 0.27
    ax.plot([0.04, width - 0.02], [cy + 0.14, cy + 0.14], color=style.HAIRLINE, linewidth=style.LINE, zorder=2)
    for k, (state, _) in enumerate(cells):
        _unit(ax, 0.06 + (k % 6) * 0.068, cy + 0.035 - (k // 6) * 0.068, 0.05, state)
    _t(ax, 0.5, cy, _wrap(fig, src.words(
        "of {aftn:after.contests.situations_cells_holds} cells of human and mouse with thirty judged answers, "
        "{aftk:after.contests.situations_cells_holds} hold at the bar, {aftk:after.contests.situations_cells_short} "
        "fall short of it, {aftk:after.contests.situations_cells_fails} fails: the holder at an overlapping place "
        "through a change, {aftk:after.contests.holder.homo_sapiens.across.overlap} of "
        "{aftn:after.contests.holder.homo_sapiens.across.overlap}"), width - 0.52, "small"))


# ---- h: a class that no identifier sees -------------------------------------------------------------------------------


def unseen(fig, src: Sources, top: float, bottom: float) -> None:
    """Genes whose id was kept while their molecules moved to another gene. Left, the locus of one such gene of one
    library at two releases (`cases_fig2.json`): its models, its molecules and each route's verdict on them. Middle,
    the held-out detected genes that exact matching by gene id puts on another gene, as units, by what Ensembl's
    record walked and the call return for them. Right, over nine human libraries, the share of such genes' molecules
    each puts on another gene (analyses after the held-out half was opened)."""
    left, right = style.MARGIN, W
    y = _head(fig, "h", src.words(
        "over nine human libraries, one call marks {aftk:after.recount.libraries_kept_id.idtrack.tie_with_gene} of "
        "{aftn:after.recount.libraries_kept_id.idtrack.tie_with_gene} genes that kept their id while their molecules "
        "moved"), left, right, top, src.words(
        "held-out detected genes of one library; a tie counts as not right, so neither route places any of the "
        "{recount.kept_id_genes} right ({recount.kept_id_idtrack_right}, {recount.kept_id_record_right}); analysis "
        "after the held-out half was opened (Supplementary Table 3)",
        bare="held-out detected genes of one library; a tie counts as not right"))
    height = y - bottom - 0.02
    ax = _canvas(fig, 0.0, bottom, W, height)
    cases = C.load("fig2")
    locus = next((c for c in (cases or {}).get("loci", {}).get("cases", []) if c["kind"] == "id_kept"), None)
    if locus is None:
        D.awaiting(ax, "the cases of the illustrations (idtrack-repro paper cases)", frame=False)
        return
    loci = cases["loci"]
    lead = style.LEAD["small"]
    # the locus card
    x0, x1 = 0.17, 2.56
    D.tinted(ax, x0, 0.0, x1 - x0, height, "event", "kept id, molecules on another gene", rounding=0.03, z=0)
    models = [locus["a"]] + list(locus["b"])
    span = (min(m["start"] for m in models), max(m["end"] for m in models))
    pad = 0.03 * (span[1] - span[0])
    span = (span[0] - pad, span[1] + pad)
    m0, m1 = x0 + 0.72, x0 + 1.14
    takes = {g["gene"]: g["molecules"] for g in locus["goes_to"]}
    later = sorted(locus["b"], key=lambda m: -takes.get(m["gene"], 0))
    rows = [(locus["a"], loci["a"], locus["molecules"], style.MUTED)] + [
        (m, loci["b"], takes.get(m["gene"], 0), style.INK) for m in later]
    pitch = (height - 0.04) / len(rows)
    ys = [height - 0.02 - (k + 0.5) * pitch for k in range(len(rows))]
    for (model, release, n, color), yy in zip(rows, ys):
        D.gene_model(ax, m0, m1, yy, model["start"], model["end"], model["exons"], model["strand"], span,
                     color=color, height=3.6)
        _t(ax, x0 + 0.05, yy + lead / 2, f"{model['name']}, release {release}", bold=True)
        _t(ax, x0 + 0.05, yy - lead / 2, model["gene"], color=style.SECONDARY)
        if n:
            D.molecules(ax, m1 + 0.08, yy - 0.03, n, 100, columns=4, dx=2.6, dy=2.2)
            _t(ax, m1 + 0.16, yy - 0.005, D.count(n))
        else:
            _t(ax, m1 + 0.04, yy - 0.005, "none", color=style.SECONDARY)
    vx = x0 + 1.56
    routes = (("exact_id", "gene id"), ("exact_symbol", "symbol"), ("idtrack", "one call"),
              ("overlap", "gene models"))
    vp = (height - 0.04) / len(routes)
    for k, (route, words) in enumerate(routes):
        vy = height - 0.02 - (k + 0.5) * vp
        v = locus["routes"][route]
        if v["verdict"] == "right":
            D.verdict(ax, "right", vx, vy, size=4.4)
            text = "its gene"
        elif v["another_gene"]:
            D.verdict(ax, "another", vx, vy, size=4.4)
            text = "another gene"
        elif ";" in v["answer"]:
            _unit(ax, vx, vy, 0.06, "tie")
            text = "a tie of both"
        else:
            D.verdict(ax, "lost", vx, vy, size=4.4)
            text = "lost"
        _t(ax, vx + 0.06, vy, f"{words}: {text}", bold=route == "idtrack")
    # the misplaced genes of the library, as units
    ux = 2.66
    size, step = 0.04, 0.05
    rec = src.after("after.recount.pilot_misplaced.record.another_gene")
    tie = src.after("after.recount.pilot_misplaced.idtrack.tie_with_gene")
    kept = src.after("after.recount.pilot_misplaced.idtrack.another_gene")
    _t(ax, ux, height - 0.03, src.words("the {recount.kept_id_genes} of {fig2.unseen.detected} detected genes that\n"
                                        "matching by gene id puts on another gene",
                                        bare="the detected genes that\nmatching by gene id puts on another gene"),
       color=style.SECONDARY, va="top")
    uy1, uy2 = height - 0.33, height - 0.53
    _t(ax, ux, uy1 + 0.075, "Ensembl’s record walked")
    for k in range(int(rec.k)):
        _unit(ax, ux + 0.02 + k * step, uy1, size, "another")
    end = ux + 0.02 + int(rec.n) * step
    _t(ax, end, uy1, src.words("{aftk:after.recount.pilot_misplaced.record.another_gene} the kept id"))
    _t(ax, ux, uy2 + 0.075, "one call", bold=True)
    for k in range(int(tie.k)):
        _unit(ax, ux + 0.02 + k * step, uy2, size, "tie")
    for k in range(int(kept.k)):
        _unit(ax, ux + 0.02 + (int(tie.k) + k) * step, uy2, size, "another")
    _t(ax, end, uy2 + lead / 2, src.words("{aftk:after.recount.pilot_misplaced.idtrack.tie_with_gene} ties with its "
                                          "gene"))
    _t(ax, end, uy2 - lead / 2, src.words("{aftk:after.recount.pilot_misplaced.idtrack.another_gene} the kept id"))
    # the molecules of such genes over nine libraries
    bx0, bx1 = 4.2, W - 0.03
    _t(ax, bx0, height - 0.03, "molecules on another gene", color=style.SECONDARY, va="top")
    x = _scale(bx0 + 0.32, bx1 - 0.3)
    for k, (words, kind, name) in enumerate((
            ("record", "careful", "after.recount.libraries_kept_id_every_gene.record_molecules_another_gene"),
            ("call", "idtrack", "after.recount.libraries_kept_id_every_gene.idtrack_molecules_another_gene"))):
        by = height - 0.18 - k * 0.11
        _t(ax, bx0 + 0.21, by, words, ha="right", bold=kind == "idtrack")
        D.mark(ax, bx0 + 0.26, by, kind, True, 3.0)
        _bar(ax, x(0), by, x(1) - x(0), 0.05, "track", z=1)
        _bar(ax, x(0), by, x(float(src.after(name).value)) - x(0), 0.05, "harm")
        _t(ax, x(1) + 0.03, by, src.words("{aft:" + name + "}"), bold=kind == "idtrack")
    _t(ax, bx0, height - 0.37, src.words(
        "of the ties it returns for\nsuch genes, "
        "{aftk:after.recount.libraries_kept_id_every_gene.idtrack_ties_with_gene} of "
        "{aftn:after.recount.libraries_kept_id_every_gene.idtrack_ties_with_gene}\nhold the molecules’ gene"),
       color=style.SECONDARY, va="top")


# ---- the sheet ------------------------------------------------------------------------------------------------------


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    opening(fig, src, top=6.42, bottom=5.50)
    fates(fig, src, left=style.MARGIN, right=1.33, top=5.43, bottom=3.77)
    named(fig, src, left=1.38, right=3.24, top=5.43, bottom=3.77)
    ends(fig, src, left=3.29, right=W, top=5.43, bottom=3.77)
    organisms(fig, src, top=3.69, bottom=2.70)
    service(fig, src, left=style.MARGIN, right=2.56, top=2.62, bottom=1.0)
    kinds(fig, src, left=2.62, right=W, top=2.62, bottom=1.0)
    unseen(fig, src, top=0.94, bottom=0.01)
    return fig
