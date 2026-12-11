"""Figure 4: Ensembl's identifier history, judged by sequence.

- a, the opener: one old gene id and the gene of the release asked, and the four kinds of statement that tie them
  (`opening`; the stored cases of `paper.cases`);
- b, recorded links right by sequence against Ensembl's mapping score (`score`; awaited);
- c, the record's second tier: transcript and translation events give a successor where the gene tier gives none
  (`second_tier`);
- d, where the record ends: identifiers without a recorded successor that have one gene by sequence (`ends`;
  awaited);
- e, three readings of one record on old gene ids (`readings`);
- f, a release step rebuilt from two gene sets alone, on the shelf of releases (`rebuilt`);
- g, the four situations of the next version's engine (`situations`; awaited).

Sources: the experiments `rebuild` and `tools` (docs/experiments); `sequence` is awaited.
"""
from __future__ import annotations

from pathlib import Path

from idtrack_reproducibility.paper import cases as C
from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures.panels import Route, Sources, framed, routes_panel
from idtrack_reproducibility.target import TARGET

__all__ = ["draw", "ends", "opening", "readings", "rebuilt", "score", "second_tier", "situations"]

HEIGHT = 6.45
LEFT = style.MARGIN
OUTCOMES = "results/experiments/rebuild/products/{organism}/scores/outcomes.tsv"
STEPS = "results/experiments/rebuild/products/homo_sapiens/scores/by_step.tsv"
FOLLOWED = "results/experiments/tools/tables/followed.tsv"
ORGANISMS = (("human", "homo_sapiens"), ("mouse", "mus_musculus"), ("pig", "sus_scrofa"))


def score(fig, src: Sources, top: float, bottom: float, right: float) -> None:
    y = D.heading(fig, "b", src.words(
        "Ensembl’s mapping score separates:\nrecorded links scored 0.99 or more are\nright by sequence in "
        "{fig4.score.high}",
        bare="Ensembl’s mapping score separates\nthe recorded links that are right\nby sequence"), LEFT, top,
        "truth: by sequence, across a change of assembly;\na rate per identifier, never per link; five organisms")
    framed(fig, LEFT + 0.42, bottom + 0.27, right - LEFT - 0.5, y - bottom - 0.37,
           "recorded links judged by sequence\n(experiment sequence)", "Ensembl’s mapping score of the link",
           "right by sequence")


def second_tier(fig, src: Sources, top: float, bottom: float, left: float) -> None:
    y = D.heading(fig, "c", src.words(
        "a second tier that tools do not read: transcript\nand translation events give a successor to "
        "{fig4.tier.human}\nof the human ids that the gene tier leaves without",
            bare="a second tier that tools do not read: transcript\nand translation "
                 "events give a successor to human ids\nthat the gene tier leaves "
                 "without"), left, top,
        "retired gene ids without a successor in the gene tier, within\none assembly; blue: an answer that rests "
        "on Ensembl’s record")
    ax = place(fig, left + 0.62, y - 0.56, style.WIDTH - left - 1.6, 0.36)
    items = []
    try:
        for words, organism in ORGANISMS:
            row = src.table(OUTCOMES.format(organism=organism), stratum="primary_within", rule="record_tier2",
                            fold="both")[0]
            share = float(row["proposes"])
            items.append(D.Row(words, None, share, parts=((share, "record"),), n=D.count(int(row["without_record"]))))
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    D.rows(ax, items, limits=(0, 0.3), axis=False, label_width=42,
           columns={"value": (22, "given a\nsuccessor"), "n": (58, "ids")})
    D.note(fig, src.words("where both tiers answer, the second names a successor\nof the first in "
                          "{fig4.tier.agree} of human ids",
                          bare="where both tiers answer, the second names a successor\nof the first"),
           left + 0.16, y - 0.6)


def ends(fig, src: Sources, top: float, bottom: float, right: float) -> None:
    y = D.heading(fig, "d", src.words(
        "where the record ends: {fig4.ends.human} of human ids\nwith no recorded successor have exactly\none "
        "gene by sequence",
        bare="where the record ends: human ids\nwith no recorded successor that have\nexactly one gene by "
             "sequence"), LEFT, top,
        "truth: by sequence; what an inferred link (green, dashed)\nand a rule on gene models name there, each "
        "with its\nanswers on another gene (orange)")
    framed(fig, LEFT + 1.1, bottom + 0.27, right - LEFT - 1.3, y - bottom - 0.37,
           "ids without a recorded successor,\njudged by sequence (experiment sequence)",
           "ids given the gene that sequence names")


def readings(fig, src: Sources, top: float, bottom: float, left: float) -> None:
    y = D.heading(fig, "e", src.words(
        "three readings of one record agree: followed\nto its end, Ensembl’s own service is right\nfor "
        "{fig4.readings.service} of old gene ids",
            bare="three readings of one record: followed\nto its end, Ensembl’s own "
                 "service\nagainst the record"), left, top,
        src.words("truth: Ensembl’s record; {fig4.readings.lines} old human gene ids",
                  bare="truth: Ensembl’s record; old human gene ids"))
    routes = (Route("IDTrack, recorded links", "idtrack", {"route": f"idtrack_{sources.LABEL}_recorded"}, False,
                    bold=True),
              Route("the record walked", "careful", {"route": "walk"}, False),
              Route("Ensembl’s service, to its end", "careful", {"route": "rest_followed"}, False),
              Route("Ensembl’s service, asked once", "usual", {"route": "rest_one"}, False),
              Route("a table of merged releases", "usual", {"route": "geneslator"}, False))
    routes_panel(fig, src, (left, bottom + 0.27, style.WIDTH - left - 0.05, y - bottom - 0.42), FOLLOWED, routes,
                 awaited="the experiment tools",
                 base={"organism": "homo_sapiens", "subset": "a1+astar", "block": "history", "half": "open"},
                 value="rate",
                 harm="wrong_other", harm_of="lines", label_width=1.3, columns_width=0.78, decimals=1,
                 limits=(0, 1), ticks=(0, 1), xlabel="old gene ids read right",
                 columns={"value": (26, "right"), "harm": (54, "another\ngene")})


def rebuilt(fig, src: Sources, top: float, bottom: float) -> None:
    y = D.heading(fig, "f", src.words(
        "after the last numbered release: a release step rebuilt from two gene sets alone finds "
        "{fig4.rebuilt.found} of {fig4.rebuilt.recorded}\nrecorded successions of the last ten human steps",
            bare="after the last numbered release: a release step rebuilt from two gene "
                 "sets alone against\nthe recorded successions of the last ten human "
                 "steps"),
        LEFT, top, "each bar: the retired gene ids of one step that have a recorded successor; solid: found "
                   "again from the two releases’ genes alone")
    ax = place(fig, 1.2, bottom + 0.27, style.WIDTH - 1.2 - 0.6, y - bottom - 0.36)
    ax.set_ylim(0, 1.15)
    ax.set_axis_off()
    scale = D.ground(ax, TARGET - 10, TARGET, y=0.0, organism=None, labels="all")
    try:
        steps = [r for r in src.table(STEPS, fold="both") if TARGET - 9 <= int(r["new_release"]) <= TARGET]
    except sources.Awaited as e:
        D.awaiting(ax, e.what, frame=False)
        return
    most = max(int(r["primary_ids_with_tier1"]) for r in steps)
    for r in steps:
        release, n, found = int(r["new_release"]), int(r["primary_ids_with_tier1"]), int(r["primary_ids_found"])
        D.tally(ax, scale, 0.04, {release: found}, {release: n - found}, 1.0 / most, width=0.5)
        ax.annotate(f"{found} of {n}" if n else "0", (scale.x(release), 0.04 + n / most), xytext=(0, 2),
                    textcoords="offset points", ha="center", va="bottom", fontsize=style.SIZE["small"],
                    color=style.SECONDARY, annotation_clip=False)
    ax.annotate("the step into\nthe release", (scale.span[0], 0.0), xytext=(-6, -3), textcoords="offset points",
                ha="right", va="top", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False,
                linespacing=1.05)


def _megabases(position: int) -> str:
    return f"{position / 1e6:.2f}"


def opening(fig, src: Sources, top: float, bottom: float) -> None:
    """The opener: what an answer can rest on. One old gene id and the gene of the release asked, as two cards
    of two releases, and between them the four kinds of statement that tie them, each read at the release asked:
    Ensembl's gene record, the genes that hold the old gene's transcripts, the gene at its place, the records of
    other databases that were its own (`paper.cases`: the record and the other databases' records through IDTrack,
    the transcripts and the places from the releases' gene sets). Each statement's drawing (`draw.statement`) returns
    as the label of a row."""
    cases = C.load("fig4")
    note = "one old gene id, asked at a later release; each statement is read at the release asked"
    if cases:
        st = cases["statements"]
        note = (f"a gene id of release {st['a']}, asked at release {st['b']}; three origins (Ensembl’s record, "
                "coordinates, other databases), which here name one gene")
    y = D.heading(fig, "a", "an answer can rest on four kinds of statement, each read at the release asked",
                  LEFT, top, note)
    height = y - bottom
    ax = blank(fig, 0.0, bottom, style.WIDTH, height, xlim=(0, style.WIDTH), ylim=(0, height))
    if cases is None:
        D.awaiting(ax, "the cases of the illustrations (idtrack-repro paper cases)", frame=False)
        return
    years, _, _ = D.release_context("homo_sapiens", [st["a"], st["b"]])
    old, new = st["old"], st["answer"]
    width, card_h = 1.36, height - 0.08
    xa, xb = 0.07, style.WIDTH - 0.07 - width
    pitch = (card_h - 0.2) / 4
    ys = [0.04 + card_h - 0.2 - (k + 0.5) * pitch for k in range(4)]
    replaced = [s for s in st["record"]["steps"] if s["reason"] == "replaced"]
    held = st["content"]["held_by"].get(new.split(".")[0], 0)
    covered = st["place"]["covered_by"].get(new.split(".")[0], 0)
    for x, release, gene, side in ((xa, st["a"], old, "old"), (xb, st["b"], new, "new")):
        D.entry(ax, x, 0.04, width, card_h)
        place = st["place"][side]
        keys = st["keys"][side]
        ax.text(x + 0.07, 0.04 + card_h - 0.045, place["name"], fontsize=style.SIZE["title"], fontweight="bold",
                ha="left", va="top", color=style.INK, zorder=5)
        ax.text(x + width - 0.07, 0.04 + card_h - 0.06, f"release {release}, {years[release]}",
                fontsize=style.SIZE["small"], ha="right", va="top", color=style.SECONDARY, zorder=5)
        ax.plot([x + 0.05, x + width - 0.05], [0.04 + card_h - 0.19] * 2, color=style.HAIRLINE,
                linewidth=style.LINE, zorder=5)
        n_tx = st["content"]["transcripts"] if side == "old" else None
        lines = (gene,
                 f"its {n_tx} transcripts" if n_tx else f"holds {held} of them",
                 f"chr {place['region']}: {_megabases(place['start'])}–{_megabases(place['end'])} Mb",
                 "NCBI gene " + ", ".join(keys["NCBI gene"]) + "; UniProt " + ", ".join(keys["UniProt"]))
        for k, text in enumerate(lines):
            ax.text(x + 0.07, ys[k], text, fontsize=style.SIZE["small"], ha="left", va="center_baseline",
                    color=style.INK, zorder=5)
    x0, x1 = xa + width, xb
    words = (("record", "Ensembl’s gene record",
              f"replaced at release {replaced[0]['new_release']}, mapping score {replaced[0]['score']:g}"
              if replaced else "the same id"),
             ("content", "the gene that holds its transcripts",
              f"{held} of {st['content']['transcripts']} transcripts"),
             ("place", "the gene at its place",
              f"{D.count(covered)} of its {D.count(st['place']['bases_of_old'])} bases"),
             ("keys", "other databases’ records that were its own", "both, the new gene’s own"))
    for (kind, head, fact), yy in zip(words, ys):
        # the ground of a statement's band, across both genes: the tint of its hue (grey for the place)
        meaning = D.STATEMENTS[kind][1]
        D.tinted(ax, xa + 0.03, yy - pitch / 2 + 0.012, xb + width - xa - 0.06, pitch - 0.024,
                 "grey" if meaning == "ink" else meaning, head, rounding=0.025, z=3.5)
        D.tie(ax, kind, x0, x1, yy - 0.02)
        D.statement(ax, kind, x0 + 0.24, yy + 0.085, size=0.95)
        ax.text(x0 + 0.47, yy + 0.085, head, fontsize=style.SIZE["tick"], fontweight="bold", ha="left",
                va="center_baseline", color=style.INK, zorder=5)
        ax.text(x0 + 0.47, yy - 0.105, fact, fontsize=style.SIZE["small"], ha="left", va="center_baseline",
                color=style.SECONDARY, zorder=5)


SITUATIONS = ((("split",), "the right copy among\nseveral recorded\nsuccessors"),
              (("content",), "the holder of a gene’s\ntranscripts at the\nrelease asked"),
              (("record", "content"), "an id kept while\nits gene’s content\nmoved to a new id"),
              (("place", "keys"), "an answer where\nthe record ends"))
"""The four situations in which the next version's engine is designed to name the right gene where a route through
the record names a set, another gene or nothing: each labelled by the drawings of the statements it turns on (the
opener's, alone or in pairs; the glyph of a split for the first)."""


def situations(fig, src: Sources, top: float, bottom: float) -> None:
    """The second half of the figure, awaited: for each of the four situations, the share of identifiers given the
    right gene by a route through the record and by the engine that reads every kind of evidence, on the sealed
    half of a truth the engine does not read."""
    y = D.heading(fig, "g", "where the record names a set, another gene or nothing: four situations, on data the "
                            "engine never read", LEFT, top)
    width = (style.WIDTH - LEFT - 0.05) / len(SITUATIONS)
    for k, (kind, words) in enumerate(SITUATIONS):  # kind: the drawings that label the situation
        left = LEFT + k * width
        ax = framed(fig, left + 0.05, bottom + 0.05, width - 0.1, y - bottom - 0.4,
                    "the engine of the next\nversion, sealed half")
        for i, one in enumerate(kind):
            at = ax.transData.inverted().transform(ax.transAxes.transform(
                (0.11 + i * 0.25 / (width - 0.1), 1.0 + 0.2 / (y - bottom - 0.4))))
            if one in D.STATEMENTS:
                D.statement(ax, one, *at, size=0.7)
            else:
                D.glyph(ax, one, *at, size=5.0, width=18)
        fig.text((left + 0.11 + 0.26 * len(kind)) / style.WIDTH, (y - 0.03) / HEIGHT, words,
                 fontsize=style.SIZE["small"], va="top", ha="left", color=style.INK, linespacing=1.1)


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    opening(fig, src, top=HEIGHT - 0.03, bottom=4.72)
    score(fig, src, top=4.67, bottom=3.38, right=2.55)
    second_tier(fig, src, top=4.67, bottom=3.38, left=2.68)
    ends(fig, src, top=3.33, bottom=1.92, right=2.55)
    readings(fig, src, top=3.33, bottom=1.92, left=2.68)
    rebuilt(fig, src, top=1.86, bottom=0.88)
    situations(fig, src, top=0.84, bottom=0.0)
    return fig
