"""Supplementary Figure 10: how published analyses that join public single-cell datasets state what they did with
genes. The survey of practice (docs/experiments/practice.md): open-access articles coded with a codebook fixed before
any article was examined, each article coded twice by coders blind to each other.

Five panels on one sheet. Panels a to d draw things, one square per article, every group of articles on one row
with its count at the row's end, from the experiment's published records (the first coding per article, checked
against its table of counts); a filled square is an article that states what the row names, an open one an article
that does not, and the key stands under panel a's title:

- a, how genes were matched (`matched`): every eligible article of the first coding, by what it says of how it
  matched the genes of its datasets;
- b, what the articles state of the release (`release`): the same articles by what they state of the annotation
  release their inputs were written at;
- c, the genes not shared (`unshared`): the same articles by what they did with the genes that not every dataset
  contains, then those that reported the loss with a number and those that named a tool that converts or updates
  identifiers;
- d, on the articles' own inputs (`inputs`): the articles whose inputs are public GEO series, as far as their lists
  could be retrieved, dated and joined, and in orange those whose join by name puts two different genes in one row;
- e, the two codings (`agreement`): Cohen's kappa of the two coders for each item the panels rest on, with its
  interval.

Every count of a title is a row of the experiment's table of counts; no article is named. Sources: the experiment
`practice`'s published records (`coded_r1.tsv`, the first coding per article; `records/{label}/headline.tsv` and
`headline_dated.tsv`, its tables of counts, which the panels check their own counts against; `agreement.json`, the
two codings compared).
"""
from __future__ import annotations

import json
from pathlib import Path

from idtrack_reproducibility.paper import numbers
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "agreement", "draw", "inputs", "matched", "release", "unshared"]

HEIGHT = 5.53
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 5
"""The number of lettered panels (a to e)."""
HEADLINE = ("How articles that join public single-cell datasets state how they matched genes and at which release "
            "their inputs were written.")

CODED = numbers.published("practice", "records/coded_r1.tsv")
"""The first coding, one row per article examined, with its codes."""
HEADLINE_TABLE = numbers.published("practice", "records/{label}/headline.tsv")
"""The first coding's counts, item by item (what the per-article codes are checked against)."""
DATED_TABLE = numbers.published("practice", "records/{label}/headline_dated.tsv")
"""What the articles' own rule did on their inputs, with IDTrack's dating of each input list as the instrument."""
AGREEMENT = numbers.published("practice", "records/agreement.json")
"""The two codings compared item by item (Cohen's kappa with its bootstrap interval)."""
ELIGIBLE = ("public_only", "own_and_public")
"""The eligibility codes of an article that joins two or more single-cell RNA datasets, one of them others'."""
HUMAN_MOUSE = ("human", "mouse")

PITCH = 0.036
"""The distance (in) between two squares of a row."""
MARK = 0.027
"""The side (in) of one square: one article."""
ROW = 0.118
"""The pitch (in) of the rows of squares, one line of type each."""
EDGE = 0.045
"""The sheet's margin on every side (in): nothing nearer the trim."""
LEFT = EDGE
RIGHT = style.WIDTH - EDGE
INDENT = 0.16
"""Where a panel's title stands right of its letter (`draw.heading`)."""
MID = 2.64
"""Where the right column of panels begins (in); the left column ends `GUTTER` before it."""
GUTTER = 0.14
LABELS = 1.4
"""The right edge of a row's words, from its panel's left (in): the squares of every panel start one step after it,
so that the rows of the panels over each other stand on one line."""
BAND = 0.2
"""The space between two bands of panels (in)."""
STATED, UNSTATED = "ink", "open"
"""The two squares of panels a to c (`draw.UNITS`): an article that states what its row names, and one that does
not."""


def _text(ax, x: float, y: float, text: str, size: str = "tick", color: str = style.INK, **kw):
    kw.setdefault("ha", "left")
    kw.setdefault("va", "center_baseline")
    return ax.text(x, y, text, fontsize=style.SIZE[size], color=color, linespacing=1.1, **kw)


def _heading(fig, letter: str, title: str, left: float, right: float, top: float, note: str | None = None) -> float:
    """A panel's heading (`draw.heading`) with its title and note broken to the panel's width."""
    width = right - left - INDENT
    return D.heading(fig, letter, D.wrap(fig, title, width, "title", bold=True, vector=True), left, top,
                     D.wrap(fig, note, width, "note", vector=True) if note else None, indent=INDENT)


def _canvas(fig, left: float, right: float, top: float):
    """A canvas in inches from the sheet's foot up to `top`, between `left` and `right`: a panel's rows are drawn
    from its top down, and the panel returns the foot of its last row."""
    return blank(fig, left, 0.0, right - left, top, xlim=(0, right - left), ylim=(0, top))


def _unit_rows(ax, top: float, rows) -> float:
    """Rows of squares on a canvas in inches, from `top` down: each row (words, count, how, head, of) is its words
    right-aligned at `LABELS`, `count` squares on one line after them in the drawing of `how` (`draw.UNITS`) and the
    count at the line's end, written "count of `of`" where `of` is given; a row with a `head` gets the head over it,
    flush with the panel's title, in grey. A row is never broken. Returns the foot of the last row."""
    y = top
    start = LABELS + 0.07
    for words, count, how, head, of in rows:
        if head:
            _text(ax, INDENT, y - ROW / 2, head, "note", style.SECONDARY)
            y -= ROW
        centre = y - ROW / 2
        _text(ax, LABELS, centre, words, "label", ha="right")
        if count:
            D.units(ax, start, centre + PITCH / 2, [(count, how, "")], columns=count, pitch=PITCH, size=MARK,
                    key=None)
        _text(ax, start + count * PITCH + 0.035, centre, D.count(count) + (f" of {D.count(of)}" if of else ""),
              "tick", style.SECONDARY)
        y -= ROW
    return y


def _key(ax, x: float, y: float, items) -> None:
    """The key of the squares on one line from (x, y): for each (how, words) one square and its words."""
    for how, words in items:
        D.units(ax, x, y + PITCH / 2, [(1, how, "")], columns=1, pitch=PITCH, size=MARK, key=None)
        x += PITCH + 0.03
        x += D.text_width(_text(ax, x, y, words, "note", style.SECONDARY)) + 0.11


def _articles(src: Sources) -> list[dict]:
    """The eligible articles of the first reading, each with its codes read from JSON where the table stores JSON."""
    out = []
    for r in src.table(CODED):
        if r["eligibility"] not in ELIGIBLE:
            continue
        r = dict(r)
        r["match"] = json.loads(r["match"])
        r["organisms"] = json.loads(r["organisms"])
        r["updater"] = json.loads(r["updater"])
        out.append(r)
    return out


def _counts(src: Sources) -> dict[str, tuple[int, int]]:
    """{what: (k, n)} of the first reading's table of counts."""
    return {r["what"]: (int(r["k"]), int(r["n"])) for r in src.table(HEADLINE_TABLE)}


def _check(name: str, mine: int, theirs: tuple[int, int]) -> None:
    if mine != theirs[0]:
        raise ValueError(f"{name}: {mine} articles by their codes, {theirs[0]} in the table of counts")


# ---- a: how genes were matched ---------------------------------------------------------------------------------


def matched(fig, src: Sources, top: float, left: float, right: float) -> float:
    """Every eligible article by what it says of how it matched genes: a rule stated (the reads counted again, an
    ortholog table, by name, by gene id or converted; for one join and not another), and none stated, told apart
    into those whose rule a named tool's documented default or the linked code implies and those for which neither
    does. The title counts the articles that state a rule (the table's own row). Under the title, the key of the
    squares of panels a to c. Returns the panel's foot."""
    arts = _articles(src)
    counts = _counts(src)
    n = len(arts)
    if n != counts["frame v2: read articles that are eligible"][0]:
        raise ValueError("the eligible articles of the coded table are not those of the table of counts")
    every = [a for a in arts if "not_stated" not in a["match"]]
    some = [a for a in arts if "not_stated" in a["match"] and len(a["match"]) > 1]
    silent = [a for a in arts if a["match"] == ["not_stated"]]
    implied = [a for a in silent
               if a["match_implied"] != "not_stated" or a["code_match"] not in ("not_read", "not_stated")]
    _check("match: not_stated", len(some) + len(silent), counts["match: not_stated"])
    stated = counts["matching rule stated (any code but not_stated)"]
    _check("matching rule stated", len(every) + len(some), stated)
    by = {c: sum(c in a["match"] for a in every) for c in ("recount", "orthologs", "symbol", "gene_id", "converted")}
    if sum(by.values()) != len(every):
        raise ValueError("an article states a rule the panel does not draw")
    y = _heading(fig, "a", f"only {D.count(stated[0])} of {D.count(stated[1])} articles that join public "
                           "single-cell datasets state how they matched genes", left, right, top)
    ax = _canvas(fig, left, right, y)
    t = _text(ax, INDENT, y - 0.075, "1 square per article:", "note", style.SECONDARY)
    _key(ax, INDENT + D.text_width(t) + 0.07, y - 0.075, ((STATED, "stated"), (UNSTATED, "not stated")))
    rows = [("reads counted again", by["recount"], STATED, "a rule stated", None),
            ("through an ortholog table", by["orthologs"], STATED, None, None),
            ("by name", by["symbol"], STATED, None, None),
            ("by gene ID, or converted", by["gene_id"] + by["converted"], STATED, None, None),
            ("for one join only", len(some), STATED, None, None),
            ("implied by a tool or the code", len(implied), UNSTATED, "no rule stated", None),
            ("not implied either", len(silent) - len(implied), UNSTATED, None, None)]
    return _unit_rows(ax, y - 0.16, rows)


# ---- b: what the articles state of the release -----------------------------------------------------------------


RELEASE = (("all_inputs", "for every input", STATED, "a release stated"),
           ("some_inputs", "for some inputs", STATED, None),
           ("output_only", "for its own processing only", STATED, None),
           ("assembly_only", "an assembly named", UNSTATED, "no release stated"),
           ("none", "no assembly named", UNSTATED, None))
"""The codes of the release stated, in the order drawn: their words, their squares, and the head of the group each
opens."""


def release(fig, src: Sources, top: float, left: float, right: float) -> float:
    """Every eligible article by what it states of the annotation release of its inputs (one code each). The title
    counts those that state it for every input, of all and of those that join human or mouse data (the table's own
    rows). Returns the panel's foot."""
    arts = _articles(src)
    counts = _counts(src)
    n = len(arts)
    by = {code: [a for a in arts if a["release_stated"] == code] for code, _, _, _ in RELEASE}
    if sum(len(v) for v in by.values()) != n:
        raise ValueError("an article has a code of the release the panel does not draw")
    for code, _, _, _ in RELEASE:
        _check(f"release stated: {code}", len(by[code]), counts[f"release stated: {code}"])
    hm = [a for a in arts if any(o in HUMAN_MOUSE for o in a["organisms"])]
    hm_every = [a for a in by["all_inputs"] if a in hm]
    human_mouse = counts["release stated: all_inputs (human or mouse data)"]
    _check("release stated: all_inputs (human or mouse data)", len(hm_every), human_mouse)
    if len(hm) != human_mouse[1]:
        raise ValueError("the articles with human or mouse data are not those of the table of counts")
    y = _heading(fig, "b", f"{D.count(len(by['all_inputs']))} of {D.count(n)} state the release of every input; "
                           f"of the {D.count(human_mouse[1])} with human or mouse data, "
                           f"{D.count(human_mouse[0])} do", left, right, top)
    ax = _canvas(fig, left, right, y)
    return _unit_rows(ax, y - 0.03, [(words, len(by[code]), how, head, None) for code, words, how, head in RELEASE])


# ---- c: the genes not shared, and the loss ---------------------------------------------------------------------


UNSHARED = (("intersection", "only the shared genes kept", STATED),
            ("selected_features", "selected features", STATED),
            ("union_zero", "missing genes set to zero", STATED),
            ("other", "another way", STATED),
            ("not_applicable", "does not apply: 1 gene list", "grey"),
            ("not_stated", "not stated", UNSTATED))
"""The codes of what was done with the genes not every dataset contains, in the order drawn (`other` gathers every
code the codebook writes as "other: <words>"); in grey, the articles to which the question does not apply."""


def unshared(fig, src: Sources, top: float, left: float, right: float) -> float:
    """Every eligible article by what it did with the genes that not every dataset contains (one code each), then, on
    two rows of their own, the articles that reported the loss with a number and those that named a tool that
    converts or updates identifiers, each of all eligible articles. The title counts the articles that do not say
    what they did and those that report the loss (the table's own rows).
    Returns the panel's foot."""
    arts = _articles(src)
    counts = _counts(src)
    n = len(arts)
    code = {a["pmcid"]: ("other" if a["unshared"].startswith("other") else a["unshared"]) for a in arts}
    by = {c: sum(v == c for v in code.values()) for c, _, _ in UNSHARED}
    if sum(by.values()) != n:
        raise ValueError("an article has a code of the genes not shared that the panel does not draw")
    for c, _, _ in UNSHARED:
        if c != "other":
            _check(f"genes not shared: {c}", by[c], counts[f"genes not shared: {c}"])
    loss = sum(a["loss_reported"] == "count" for a in arts)
    _check("loss reported with a number", loss, counts["loss reported with a number"])
    named = sum(bool(a["updater"]) for a in arts)
    _check("no updater or conversion service named", n - named, counts["no updater or conversion service named"])
    y = _heading(fig, "c", f"{D.count(by['not_stated'])} of {D.count(n)} do not say what became of genes not in "
                           f"every dataset, and {D.count(loss)} report the loss", left, right, top)
    ax = _canvas(fig, left, right, y)
    rows = [(words, by[c], how, None, None) for c, words, how in UNSHARED if by[c]]
    foot = _unit_rows(ax, y - 0.03, rows)
    return _unit_rows(ax, foot - 0.05, [("the loss given as a number", loss, STATED, None, n),
                                        ("an updater or converter named", named, STATED, None, n)])


# ---- d: on the articles' own inputs ----------------------------------------------------------------------------


STAGES = (("eligible articles naming two or more GEO series", "2 or more GEO series named"),
          ("of these, two or more lists reached", "2 or more lists retrieved"),
          ("of these, two or more lists of one organism joined", "lists of 1 organism joined"),
          ("of the joined, a symbol join that joins two genes in one row at least once", "of these, joined by name"))
"""The rows of the headline tables the funnel draws, in order (their `what`), and the panel's words for each."""


def inputs(fig, src: Sources, top: float, left: float, right: float) -> float:
    """Of the eligible articles, whose count the note gives, those that name two or more GEO series, those of which
    two or more lists were retrieved, those whose lists of one organism were joined (dated by IDTrack), those joined by
    name (where the lists write names), and in orange those whose join by name puts two different genes in one row
    at least once (two genes by Ensembl's gene tables, never by IDTrack). The title counts the last among the
    articles joined by name (the table's own row), and says that the join is the paper's, made on the lists as
    deposited, not the articles' own. Returns the panel's foot."""
    rows = {r["what"]: (int(r["k"]), int(r["n"])) for r in src.table(HEADLINE_TABLE) + src.table(DATED_TABLE)}
    eligible = rows["frame v2: read articles that are eligible"][0]
    geo, reached, joined, swapped = (rows[w] for w, _ in STAGES)
    if geo[1] != eligible or reached[1] != geo[0] or joined[1] != geo[0] or joined[0] > reached[0]:
        raise ValueError("the stages of the inputs do not follow each other in the headline tables")
    by_name = swapped[1]
    y = _heading(fig, "d", f"joined by us by name, the lists of {D.count(swapped[0])} of {D.count(by_name)} "
                           "articles put 2 genes in 1 row", left, right, top,
                 f"of {D.count(eligible)} eligible articles; lists as deposited, each dated by IDTrack; 2 "
                 "different genes by Ensembl’s gene tables")
    ax = _canvas(fig, left, right, y)
    out = [(STAGES[0][1], geo[0], STATED, None, None),
           (STAGES[1][1], reached[0], STATED, None, None),
           (STAGES[2][1], joined[0], STATED, None, None),
           (STAGES[3][1], by_name, STATED, None, None),
           ("2 different genes in 1 row", swapped[0], "another", None, None)]
    return _unit_rows(ax, y - 0.03, out)


# ---- e: the two codings ----------------------------------------------------------------------------------------


ITEMS = (("eligible", "eligible or not", "every article examined", "whether an article is eligible"),
         ("eligibility", "which of 7 eligibility codes", None, "the code of eligibility"),
         ("match_stated", "a matching rule stated or not", "articles both coders find eligible",
          "whether a matching rule is stated"),
         ("match", "the matching rule", None, "the matching rule"),
         ("match_told", "the rule, with tools’ defaults and code", None, "the rule implied by tools and code"),
         ("release_stated", "the release stated", None, "what is stated of the release"),
         ("unshared", "the genes not shared", None, "the genes not shared"),
         ("loss_reported", "the loss reported", None, "whether the loss is reported"),
         ("updater_named", "an updater or a converter named", None, "whether an updater is named"),
         ("from", "where the datasets came from", None, "where the datasets came from"))
"""The items of the codebook compared, in the order drawn: the key of `agreement.json`'s `items`, the words of its
row, the head of the group it opens, and its words in the title."""


def agreement(fig, src: Sources, top: float, left: float, right: float) -> float:
    """For each item, Cohen's kappa of the two codings with its percentile bootstrap interval, as a tick on a
    hairline from zero to one. The title is chosen from the kappas: where the two items panels a and b rest on (a
    rule stated, the release stated) both rank in the upper half of the items with a kappa of 0.6 or more, it says
    that the coders agree well on them, and the two rows are bold; else it names the item of the largest kappa.
    Returns the foot of the panel's axis title."""
    items = src.json(AGREEMENT, "items")
    ranked = sorted(ITEMS, key=lambda it: -items[it[0]]["kappa"])
    upper = {it[0] for it in ranked[: len(ranked) // 2]}
    if {"match_stated", "release_stated"} <= upper and min(items[k]["kappa"] for k in
                                                          ("match_stated", "release_stated")) >= 0.6:
        lead = {"match_stated", "release_stated"}
        title = "2 coders, blind to each other, agree well on whether a rule and a release are stated"
    else:
        lead = {ranked[0][0]}
        title = f"2 coders, blind to each other, agree best on {ranked[0][3]}"
    y = _heading(fig, "e", title, left, right, top, "tick, Cohen’s kappa; line, its 95% interval")
    label_room = 2.3
    heads = sum(1 for it in ITEMS if it[2])
    total = len(ITEMS) + heads
    tall = total * ROW
    ax = place(fig, left + label_room, y - 0.03 - tall, right - left - label_room - 0.1, tall)
    ax.set_ylim(0, total)
    ax.set_xlim(0, 1)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xticklabels(["0", "0.2", "0.4", "0.6", "0.8", "1"])
    ax.set_xlabel("Cohen’s kappa", labelpad=1.5)
    style.quiet(ax)
    yy = total
    for key, words, head, _ in ITEMS:
        if head:
            yy -= 1.0
            ax.annotate(head, (0, yy + 0.5), xytext=(-(label_room - INDENT) * 72, 0), textcoords="offset points",
                        ha="left", va="center_baseline", fontsize=style.SIZE["note"], color=style.SECONDARY,
                        annotation_clip=False)
        yy -= 1.0
        yc = yy + 0.5
        it = items[key]
        ax.plot([0, 1], [yc, yc], color=style.HAIRLINE, linewidth=0.4, solid_capstyle="butt", zorder=1)
        ax.plot([it["kappa_lo"], it["kappa_hi"]], [yc, yc], color=style.INK, linewidth=0.8, zorder=3,
                solid_capstyle="butt")
        ax.plot([it["kappa"]], [yc], marker="|", markersize=5.6, markeredgewidth=1.5, color=style.INK,
                linestyle="none", zorder=4, clip_on=False)
        ax.annotate(words, (0, yc), xytext=(-6, 0), textcoords="offset points", ha="right", va="center_baseline",
                    fontsize=style.SIZE["label"], color=style.INK, annotation_clip=False,
                    fontweight="bold" if key in lead else "normal")
    return y - 0.03 - tall - 0.27


@style.printed
def draw(repository: Path, data: Path | None = None):
    """The figure: two bands of two panels whose rows stand on the same lines, and the agreement across the sheet
    under them, placed by hand (inches from the sheet's lower left corner), each band under the taller panel of the
    band above it."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    fig.canvas.draw()  # a renderer, for the widths of words
    top = HEIGHT - 0.06
    foot = min(matched(fig, src, top, LEFT, MID - GUTTER), release(fig, src, top, MID, RIGHT))
    top = foot - BAND
    foot = min(unshared(fig, src, top, LEFT, MID - GUTTER), inputs(fig, src, top, MID, RIGHT))
    foot = agreement(fig, src, foot - BAND, LEFT, RIGHT)
    if foot < EDGE - 1e-6:
        raise ValueError(f"the sheet is {EDGE - foot:.2f} in too short for its panels")
    return fig
