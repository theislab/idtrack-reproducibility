"""Supplementary Figure 9: how published analyses that join public single-cell datasets state what they did with
genes. The survey of practice (docs/experiments/practice.md): open-access articles read with a codebook fixed before
any article was read, each article read twice by readers blind to each other.

Five panels on one sheet, each drawn as things (one mark per article), with no numeral: the survey's counts are in
neither the list of stated numbers nor the table of analyses made after the opening, so a panel draws them and prints
none (a tick of an axis is no result):

- a, how genes were matched (`matched`): every eligible article of the first reading, by what it says of how it
  matched the genes of its datasets;
- b, what the articles state of the release (`release`): the same articles by what they state of the annotation
  release their inputs were written at;
- c, the genes not shared (`unshared`): the same articles by what they did with the genes that not every dataset
  holds, and whether they reported the loss or named a tool that converts or updates identifiers;
- d, on the articles' own inputs (`inputs`): the articles whose inputs are public GEO series, as far as their lists
  could be read, dated and joined, and those whose join by symbol puts two different genes in one row;
- e, the two readings (`agreement`): Cohen's kappa of the two readers for each item the panels read, with its
  interval.

The words of a title that rest on the counts ("most", "few", "none", "some") are chosen by the code from them, by the
conditions written at each panel; no article is named. Sources: the experiment `practice`'s published records
(`coded_r1.tsv`, the first reading coded per article; `records/{label}/headline.tsv` and `headline_dated.tsv`, its
tables of counts, which the panels check their own counts against; `agreement.json`, the two readings compared).
"""
from __future__ import annotations

import json
from pathlib import Path

from idtrack_reproducibility.paper import numbers
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "agreement", "draw", "inputs", "matched", "release", "unshared"]

HEIGHT = 5.36
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 5
"""The number of lettered panels (a to e)."""
HEADLINE = ("How articles that join public single-cell datasets state how they matched genes and at which release "
            "their inputs were written.")

CODED = numbers.published("practice", "records/coded_r1.tsv")
"""The first reading, one row per article read, with its codes."""
HEADLINE_TABLE = numbers.published("practice", "records/{label}/headline.tsv")
"""The first reading's counts, item by item (what the per-article codes are checked against)."""
DATED_TABLE = numbers.published("practice", "records/{label}/headline_dated.tsv")
"""What the articles' own rule did on their inputs, with IDTrack's dating of each input list as the instrument."""
AGREEMENT = numbers.published("practice", "records/agreement.json")
"""The two readings compared item by item (Cohen's kappa with its bootstrap interval)."""
ELIGIBLE = ("public_only", "own_and_public")
"""The eligibility codes of an article that joins two or more single-cell RNA datasets, one of them others'."""
HUMAN_MOUSE = ("human", "mouse")

PITCH = 0.058
"""The distance (in) between two marks of a unit row."""
MARK = 0.043
"""The side (in) of one mark: one article."""
PER_LINE = 18
"""Marks on one line of a unit row before it wraps."""
LEFT = style.MARGIN
MID = 2.58
"""Where the right column of panels begins (in)."""


def _text(ax, x: float, y: float, text: str, size: str = "tick", color: str = style.INK, **kw):
    kw.setdefault("ha", "left")
    kw.setdefault("va", "center")
    return ax.text(x, y, text, fontsize=style.SIZE[size], color=color, linespacing=1.1, **kw)


def _unit_rows(ax, x_marks: float, top: float, rows, per_line: int = PER_LINE) -> float:
    """Rows of units on a blank axis in inches: each row (words, count, how, head) is its words right-aligned left of
    `x_marks` and `count` marks from there, `per_line` to a line (`draw.units`), in the drawing of `how`; a row with
    a `head` gets the head over it, flush left, in grey. No count is printed: the marks are the count. Returns the
    foot of the last row."""
    y = top
    for words, count, how, head in rows:
        if head:
            _text(ax, 0.02, y - 0.04, head, "small", style.SECONDARY)
            y -= 0.092
        lines = max(1, (count + per_line - 1) // per_line)
        centre = y - PITCH / 2
        if "\n" in words:
            _text(ax, x_marks - 0.06, y + 0.012, words, "tick", ha="right", va="top")
        else:
            _text(ax, x_marks - 0.06, centre, words, "tick", ha="right")
        if count:
            D.units(ax, x_marks, y, [(count, how, "")], columns=per_line, pitch=PITCH, size=MARK, key=None)
        else:
            ax.plot([x_marks + 0.004, x_marks + 0.05], [centre, centre], color=style.HAIRLINE,
                    linewidth=style.LINE, solid_capstyle="butt")
        tall = max(lines * PITCH, 0.092 * (words.count("\n") + 1))
        y -= tall + 0.014
    return y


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


def _most(share: float) -> str:
    """The word for a share of the articles: "most" over half, "half" at it, "many" from a quarter, else "some"."""
    return "most" if share > 0.5 else "half" if share == 0.5 else "many" if share >= 0.25 else "some"


def _few(share: float) -> str:
    """The word for a small share: "none" at zero, "almost none" under a tenth, "few" under a quarter."""
    return "none" if share == 0 else "almost none" if share < 0.1 else "few" if share < 0.25 else "some"


# ---- a: how genes were matched ---------------------------------------------------------------------------------


def matched(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Every eligible article by what it says of how it matched genes: a rule stated for every join (counted the
    reads again, an ortholog table, by name), stated for one join and not another, and not stated, told apart into
    those whose rule a named tool's documented default or the linked code tells and those whose rule nothing tells.
    The title's word ("most", ...) is chosen by `_most` from the share of articles that do not state their rule."""
    arts = _articles(src)
    counts = _counts(src)
    n = len(arts)
    if n != counts["frame v2: read articles that are eligible"][0]:
        raise ValueError("the eligible articles of the coded table are not those of the table of counts")
    every = [a for a in arts if "not_stated" not in a["match"]]
    some = [a for a in arts if "not_stated" in a["match"] and len(a["match"]) > 1]
    silent = [a for a in arts if a["match"] == ["not_stated"]]
    told = [a for a in silent
            if a["match_implied"] != "not_stated" or a["code_match"] not in ("not_read", "not_stated")]
    _check("match: not_stated", len(some) + len(silent), counts["match: not_stated"])
    by = {c: sum(c in a["match"] for a in every) for c in ("recount", "orthologs", "symbol", "gene_id", "converted")}
    if sum(by.values()) != len(every):
        raise ValueError("an article states a rule the panel does not draw")
    word = _most((len(some) + len(silent)) / n)
    y = D.heading(fig, "a", f"{word} articles that join public single-cell\ndatasets do not say how they matched "
                            "genes", left, top)
    y = D.note(fig, "eligible articles of a seeded sample of each year, 2019 to\n2026, as the first reader coded "
                    "them; one mark per article", left + 0.16, y - 0.012)
    ax = blank(fig, left, bottom, right - left, y - bottom, xlim=(0, right - left), ylim=(0, y - bottom))
    rows = [("counted the reads again", by["recount"], "ink", "a rule stated for every join"),
            ("through an ortholog table", by["orthologs"], "ink", None),
            ("by name", by["symbol"], "ink", None),
            ("by gene id, or converted", by["gene_id"] + by["converted"], "ink", None),
            ("stated for one join, not another", len(some), "grey", "not stated for every join"),
            ("told by a tool's default or the code", len(told), "light", None),
            ("told by nothing", len(silent) - len(told), "open", None)]
    _unit_rows(ax, 1.36, y - bottom - 0.04, rows)


# ---- b: what the articles state of the release -----------------------------------------------------------------


RELEASE = (("all_inputs", "for every input", "ink"), ("some_inputs", "for some inputs", "grey"),
           ("output_only", "for its own processing only", "grey"), ("assembly_only", "an assembly only", "light"),
           ("none", "nothing", "open"))
"""The codes of the release stated, in the order drawn: their words and their marks (in ink a statement of the
release for every input, as in Fig. 2b; open, nothing)."""


def release(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Every eligible article by what it states of the annotation release of its inputs (one code each), and beside
    the marks of those that state it for every input, whether any of them joins human or mouse data. The title's
    words are chosen from the counts: `_few` of the share that states it for every input, and "none of those that
    join human or mouse data" where none of them does."""
    arts = _articles(src)
    counts = _counts(src)
    n = len(arts)
    by = {code: [a for a in arts if a["release_stated"] == code] for code, _, _ in RELEASE}
    if sum(len(v) for v in by.values()) != n:
        raise ValueError("an article has a code of the release the panel does not draw")
    for code, _, _ in RELEASE:
        _check(f"release stated: {code}", len(by[code]), counts[f"release stated: {code}"])
    hm = [a for a in arts if any(o in HUMAN_MOUSE for o in a["organisms"])]
    hm_every = [a for a in by["all_inputs"] if a in hm]
    _check("release stated: all_inputs (human or mouse data)", len(hm_every),
           counts["release stated: all_inputs (human or mouse data)"])
    word = _few(len(by["all_inputs"]) / n)
    title = f"{word} state{'s' if word in ('none', 'almost none') else ''} the release of every input"
    if not hm_every:
        title += ",\nand none of those joining human or mouse data"
    y = D.heading(fig, "b", title, left, top)
    y = D.note(fig, "the same articles: what each states of the release its\ninputs' genes were written at",
               left + 0.16, y - 0.012)
    ax = blank(fig, left, bottom, right - left, y - bottom, xlim=(0, right - left), ylim=(0, y - bottom))
    rows = []
    for code, words, how in RELEASE:
        rows.append((words, len(by[code]), how, "the release is stated" if code == "all_inputs" else
                     "the release is not stated" if code == "assembly_only" else None))
    _unit_rows(ax, 1.36, y - bottom - 0.04, rows)


# ---- c: the genes not shared, and the loss ---------------------------------------------------------------------


UNSHARED = (("intersection", "only the genes all hold", "grey"),
            ("selected_features", "selected features", "grey"),
            ("union_zero", "the missing filled with zeros", "grey"),
            ("other", "another way", "grey"),
            ("not_applicable", "one list by construction", "light"),
            ("not_stated", "not stated", "open"))
"""The codes of what was done with the genes not every dataset holds, in the order drawn (`other` gathers every
code the codebook writes as "other: <words>")."""


def unshared(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Every eligible article by what it did with the genes that not every dataset holds (one code each), then
    whether it reported the loss with a number and whether it named a tool that converts or updates identifiers.
    The title's words: `_most` of the share that drops the genes not shared or does not say, `_few` of the share
    that reports the loss with a number."""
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
    dropped = (by["intersection"] + by["not_stated"]) / n
    title = (f"{_most(dropped)} keep only the shared genes or do\nnot say, and {_few(loss / n)} count what is "
             "lost")
    y = D.heading(fig, "c", title, left, top)
    y = D.note(fig, "the same articles: the genes that not every dataset holds", left + 0.16, y - 0.012)
    ax = blank(fig, left, bottom, right - left, y - bottom, xlim=(0, right - left), ylim=(0, y - bottom))
    rows = [(words, by[c], how, "of the genes not shared" if k == 0 else None)
            for k, (c, words, how) in enumerate(UNSHARED) if by[c]]
    rows += [("reported with a number", loss, "ink", "the loss"),
             ("not reported", n - loss, "open", None),
             ("named", named, "ink", "a symbol updater or a conversion service"),
             ("not named", n - named, "open", None)]
    _unit_rows(ax, 1.36, y - bottom - 0.04, rows)


# ---- d: on the articles' own inputs ----------------------------------------------------------------------------


STAGES = (("eligible articles naming two or more GEO series", "name two or more GEO series"),
          ("of these, two or more lists reached", "two or more of their lists read"),
          ("of these, two or more lists of one organism joined", "lists of one organism joined"),
          ("of the joined, a symbol join that joins two genes in one row at least once", "of these, joined by symbol"))
"""The rows of the headline tables the funnel draws, in order (their `what`), and the panel's words for each."""


def inputs(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The eligible articles, then those that name two or more GEO series, those of which two or more lists were
    read, those whose lists of one organism were joined (dated by IDTrack as the instrument), those joined by symbol
    (where the lists write symbols), and in orange those whose join by symbol puts two different genes in one row
    at least once (two genes by Ensembl's gene tables, never by IDTrack). The title's word is "most" where more
    than half of the articles joined by symbol do so, else "some"."""
    rows = {r["what"]: (int(r["k"]), int(r["n"])) for r in src.table(HEADLINE_TABLE) + src.table(DATED_TABLE)}
    eligible = rows["frame v2: read articles that are eligible"][0]
    geo, reached, joined, swapped = (rows[w] for w, _ in STAGES)
    if geo[1] != eligible or reached[1] != geo[0] or joined[1] != geo[0] or joined[0] > reached[0]:
        raise ValueError("the stages of the inputs do not follow each other in the headline tables")
    by_symbol = swapped[1]
    word = "most" if swapped[0] / by_symbol > 0.5 else "some"
    y = D.heading(fig, "d", f"on their own inputs, a join by symbol puts two\ndifferent genes in one row in {word} "
                            "articles", left, top)
    y = D.note(fig, "the inputs as deposited (one list per series), not\nnecessarily the matrices the articles used; "
                    "each list\ndated by IDTrack as the instrument; two genes by\nEnsembl's gene tables, not by "
                    "IDTrack", left + 0.16, y - 0.012)
    ax = blank(fig, left, bottom, right - left, y - bottom, xlim=(0, right - left), ylim=(0, y - bottom))
    out = [("eligible articles", eligible, "grey", None),
           (STAGES[0][1], geo[0], "grey", None),
           (STAGES[1][1], reached[0], "grey", None),
           (STAGES[2][1], joined[0], "grey", None),
           (STAGES[3][1], by_symbol, "grey", None),
           ("two genes in one row", swapped[0], "another", None)]
    _unit_rows(ax, 1.36, y - bottom - 0.04, out)


# ---- e: the two readings ---------------------------------------------------------------------------------------


ITEMS = (("eligible", "eligible or not", "every article read", "whether an article is eligible"),
         ("eligibility", "its code, of seven", None, "the code of eligibility"),
         ("match_stated", "a matching rule stated or not", "the articles both readers find eligible",
          "whether a matching rule is stated"),
         ("match", "the matching rule", None, "the matching rule"),
         ("match_told", "the rule, with tools' defaults and code", None, "the rule told by tools and code"),
         ("release_stated", "the release stated", None, "what is stated of the release"),
         ("unshared", "the genes not shared", None, "the genes not shared"),
         ("loss_reported", "the loss reported", None, "whether the loss is reported"),
         ("updater_named", "an updater or a converter named", None, "whether an updater is named"),
         ("from", "where the datasets came from", None, "where the datasets came from"))
"""The items of the codebook compared, in the order drawn: the key of `agreement.json`'s `items`, the words of its
row, the head of the group it opens, and its words in the title."""


def agreement(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """For each item, Cohen's kappa of the two readings with its percentile bootstrap interval, as a tick on a
    track from zero to one. The title is chosen from the kappas: where the two items panels a and b rest on (a rule
    stated, the release stated) both rank in the upper half of the items, it says that the readers agree most on
    them, and the two rows are bold; else it names the item of the largest kappa."""
    items = src.json(AGREEMENT, "items")
    ranked = sorted(ITEMS, key=lambda it: -items[it[0]]["kappa"])
    upper = {it[0] for it in ranked[: len(ranked) // 2]}
    if {"match_stated", "release_stated"} <= upper:
        lead = {"match_stated", "release_stated"}
        title = "two readers, blind to each other, agree most on whether a rule and a release are stated"
    else:
        lead = {ranked[0][0]}
        title = f"two readers, blind to each other, agree best on {ranked[0][3]}"
    y = D.heading(fig, "e", title, left, top)
    y = D.note(fig, "the second reader saw neither the first reading nor its report; Cohen's kappa with its 95% "
                    "interval\n(bootstrap over the articles); every disagreement was read a third time",
               left + 0.16, y - 0.012)
    label_room = 1.95
    ax = place(fig, left + label_room, bottom + 0.25, right - left - label_room - 0.12, y - bottom - 0.29)
    heads = sum(1 for it in ITEMS if it[2])
    total = len(ITEMS) + 1.1 * heads
    ax.set_ylim(0, total)
    ax.set_xlim(0, 1)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xticklabels(["0", "0.2", "0.4", "0.6", "0.8", "1"])
    ax.set_xlabel("Cohen's kappa", fontsize=style.SIZE["small"], labelpad=1.5, color=style.SECONDARY)
    style.quiet(ax)
    yy = total
    for key, words, head, _ in ITEMS:
        if head:
            yy -= 1.1
            ax.annotate(head, (0, yy + 0.5), xytext=(-label_room * 72 + 2, 0), textcoords="offset points",
                        ha="left", va="center", fontsize=style.SIZE["note"], color=style.SECONDARY,
                        annotation_clip=False)
        yy -= 1.0
        yc = yy + 0.5
        it = items[key]
        ax.plot([0, 1], [yc, yc], color=style.LANE, linewidth=2.2, solid_capstyle="butt", zorder=1)
        ax.plot([it["kappa_lo"], it["kappa_hi"]], [yc, yc], color=style.INK, linewidth=style.LINE, zorder=3,
                solid_capstyle="butt")
        ax.plot([it["kappa"]], [yc], marker="|", markersize=5.0, markeredgewidth=1.4, color=style.INK,
                linestyle="none", zorder=4, clip_on=False)
        ax.annotate(words, (0, yc), xytext=(-5, 0), textcoords="offset points", ha="right", va="center",
                    fontsize=style.SIZE["tick"], color=style.INK, annotation_clip=False,
                    fontweight="bold" if key in lead else "normal")


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    top = HEIGHT - 0.045
    matched(fig, src, top=top, bottom=3.83, left=LEFT, right=MID - 0.08)
    release(fig, src, top=top, bottom=3.83, left=MID, right=style.WIDTH - 0.03)
    unshared(fig, src, top=3.76, bottom=1.89, left=LEFT, right=MID - 0.08)
    inputs(fig, src, top=3.76, bottom=1.89, left=MID, right=style.WIDTH - 0.03)
    agreement(fig, src, top=1.83, bottom=0.04, left=LEFT, right=style.WIDTH - 0.03)
    return fig
