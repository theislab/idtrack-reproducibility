"""Figure 3: names older than today's tables are read against every release.

- a, names of long non-coding RNAs in papers, judged by the primers the papers print (`primers`);
- b, reported genes of association papers that no current table holds, judged by the place of each paper's top variant, and
  the same by the year of the paper (`places`);
- c, a count table of symbols alone given back its gene ids (`table_back`; awaited);
- d, the same names read by the tables of three consecutive releases (`one_table`; awaited);
- e, published signatures computed again on their cohort (`signatures`).

Sources: the experiments `uc_lncrna` and `uc_gwas` (docs/experiments); `uc_lists` is awaited.
"""
from __future__ import annotations

from pathlib import Path

from idtrack_reproducibility.paper import sources
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures import place, style
from idtrack_reproducibility.paper.figures import panels
from idtrack_reproducibility.paper.figures.panels import Route, Sources, framed, routes_panel

__all__ = ["draw", "one_table", "opening", "places", "primers", "signatures", "table_back"]

HEIGHT = 6.45
LEFT = style.MARGIN
PRIMERS = "results/experiments/uc_lncrna/scores/{label}/headline.tsv"
SIGNATURES = "results/experiments/uc_lncrna/signatures/{label}/headline.tsv"
PLACES = "results/experiments/uc_gwas/scores/{label}/rates.tsv"
YEARS = "results/experiments/uc_gwas/scores/{label}/years.tsv"


def primers(fig, src: Sources, top: float, bottom: float, right: float) -> None:
    y = D.heading(fig, "b", src.words(
        "names in papers: today’s table reads {fig3.primers.today},\nevery release of the record "
        "{fig3.primers.idtrack}",
            bare="names in papers: today’s table against\nevery release of the record"), LEFT, top,
        src.words("truth: by the primers each paper prints; {fig3.primers.names} names of long\nnon-coding RNAs "
                  "(one paper, one name); before each label: when the\nroute reads the name (today, at one "
                  "release, at every release)",
                      bare="truth: by the primers each paper prints; names of long\nnon-coding "
                           "RNAs (one paper, one name); before each label: when the\nroute reads "
                           "the name (today, at one release, at every release)"))
    routes = (Route("Ensembl’s current table", "usual", {"route": "exact_target"}, False, "today"),
              Route("the committee’s table", "usual", {"route": "hgnc"}, False, "today"),
              Route("the newest archived table", "careful", {"route": "newest"}, True, "dated",
                    sub="that holds the name"),
              Route("IDTrack, no release", "idtrack", {"route": "idtrack_undated"}, False, "every", bold=True),
              Route("IDTrack, the list dated", "idtrack", {"route": "idtrack_self_dated"}, True, "dated",
                    sub="by its own names"))  # noqa: E501
    routes_panel(fig, src, (LEFT, bottom + 0.27, right - LEFT, y - bottom - 0.42), PRIMERS, routes,
                 awaited="the experiment uc_lncrna", base={"truth": "primer", "stratum": "all", "fold": "open"},
                 value="right_share", harm="wrong_share", label_width=1.5, columns_width=0.64, decimals=0,
                 limits=(0, 1), ticks=(0, 1), xlabel="names read as the right gene",
                 columns={"value": (22, "right"), "harm": (48, "another\ngene")})


def places(fig, src: Sources, top: float, bottom: float, left: float) -> None:
    y = D.heading(fig, "c", src.words(
        "reported genes of {fig3.places.papers} papers: the\ncommittee’s checker reads "
        "{fig3.places.committee},\na careful recipe {fig3.places.recipe}, IDTrack {fig3.places.idtrack}",
            bare="reported genes of papers: the committee’s checker,\na careful recipe "
                 "and IDTrack"), left, top,
        src.words("truth: by place, the top variant of each paper;\n{fig3.places.names} names that no current "
                  "table holds",
                      bare="truth: by place, the top variant of each paper;\nnames that no "
                           "current table holds"))
    routes = (Route("the committee’s checker", "usual", {"route": "committee"}, False),
              Route("a recipe of five sources", "careful", {"route": "composite"}, True),
              Route("IDTrack, no release", "idtrack", {"route": "idtrack_none"}, False),
              Route("IDTrack, the paper’s date", "idtrack", {"route": "idtrack_date"}, True, bold=True))
    width = style.WIDTH - left - 0.05
    routes_panel(fig, src, (left, y - 0.76, width, 0.6), PLACES, routes, awaited="the experiment uc_gwas",
                 base={"scope": "open", "subset": "changed"}, value="right_1mb_share", harm="far_share",
                 label_width=1.2, columns_width=0.64, limits=(0, 1), axis=False,
                 columns={"value": (22, "right"), "harm": (48, "another\ngene")})
    # the same by the year of the paper
    ax = place(fig, left + 0.38, bottom + 0.27, width - 1.42, y - 0.98 - bottom - 0.27)
    ax.set_ylim(0.3, 1.0)
    ax.set_yticks([0.4, 0.6, 0.8, 1.0])
    ax.set_yticklabels([D.percent(t) for t in (0.4, 0.6, 0.8, 1.0)])
    ax.set_xlabel("year of the paper")
    style.quiet(ax)
    try:
        ends = []
        for route, kind, dated, words in (("committee", "usual", False, "the committee’s\nchecker"),
                                          ("composite", "careful", True, "a recipe of five"),
                                          ("idtrack_date", "idtrack", True, "IDTrack")):
            rows = sorted(src.table(YEARS, route=route, truth="right_1mb", scope="open"), key=lambda r: int(r["year"]))
            xs, ys = [int(r["year"]) for r in rows], [float(r["share"]) for r in rows]
            D.series(ax, xs, ys, kind, dated, size=2.6)
            ends.append((xs[-1], ys[-1], words))
        ax.set_xlim(2006.5, 2020.5)
        ax.set_xticks([2008, 2012, 2016, 2020])
        D.direct_labels(ax, ends, dx=5.0, gap=6.6, size=style.SIZE["tick"])
    except sources.Awaited as e:
        D.awaiting(ax, e.what)


def table_back(fig, src: Sources, top: float, bottom: float, right: float) -> None:
    y = D.heading(fig, "d", src.words(
        "a count table of symbols alone, given back\nits gene ids: {fig3.table.exact} by exact matching,\n"
        "{fig3.table.idtrack} read against every release",
        bare="a count table of symbols alone, given back\nits gene ids: by exact matching and\nread against "
             "every release"), LEFT, top,
        "truth: the row’s own gene id; exact matching, an updater, the archived\ntable of the right release, "
        "IDTrack without and with the list’s date")
    framed(fig, LEFT + 1.4, bottom + 0.27, right - LEFT - 1.9, y - bottom - 0.37,
           "the vendor’s lists and symbol-only\ndeposits (experiment uc_lists)", "rows given the right gene id")


def one_table(fig, src: Sources, top: float, bottom: float, left: float) -> None:
    y = D.heading(fig, "e", src.words(
        "why the release matters when one table is\nused: the same {fig3.one.names} names, read by the tables\n"
        "of three consecutive releases",
        bare="why the release matters when one table is\nused: the same names, read by the tables\nof three "
             "consecutive releases"), left, top,
        "truth: the names’ own gene ids; each table on the release\naxis, at the release it was written")
    ax = framed(fig, left + 0.3, bottom + 0.27, style.WIDTH - left - 0.4, y - bottom - 0.37,
                "the same names read at three\nreleases (experiment uc_lists)", None, "names read right")
    ax.spines["bottom"].set_visible(False)
    ax.set_ylim(-0.5, 1.0)
    D.ground(ax, 84, 92, y=0.0, organism=None, years=True, labels="all")


def signatures(fig, src: Sources, top: float, bottom: float) -> None:
    y = D.heading(fig, "f", src.words(
        "end to end: of {fig3.signatures.n} published prognostic signatures with a clone-based name, the usual "
        "route computes\nnone on today’s data, the newest archived table {fig3.signatures.newest}, IDTrack "
        "{fig3.signatures.idtrack}",
            bare="end to end: published prognostic signatures with a clone-based name, "
                 "computed on today’s data\nby the usual route, the newest archived "
                 "table and IDTrack"), LEFT, top,
        "each signature recomputed on its cohort with the names each route reads; computed: every gene of the "
        "signature found;\nreproduced: computed, and the published association found again")
    routes = (("the matrix’s own names", "usual", "exact_v36", False, "today"),
              ("the committee’s table", "usual", "hgnc", False, "today"),
              ("the newest archived table", "careful", "newest", True, "dated"),
              ("IDTrack, no release given", "idtrack", "idtrack_undated", False, "every"))
    ax = place(fig, LEFT + 1.75, bottom + 0.08, 1.6, y - bottom - 0.2)
    try:
        table = [r for r in src.table(SIGNATURES, fold="open") if r["stratum"] in ("clone", "cited|clone")]
    except sources.Awaited as e:
        D.awaiting(ax, e.what)
        return
    units = len({r["unit"] for r in table})
    items = []
    for words, kind, route, dated, reading in routes:
        mine = [r for r in table if r["route"] == route]
        whole = sum(int(r["complete"]) for r in mine)
        again = sum(1 for r in mine if int(r["complete"]) and r["hr_median"] and r["p_logrank"]
                    and float(r["hr_median"]) > 1 and float(r["p_logrank"]) < 0.05)
        items.append(D.Row(words, kind, whole / units, dated=dated, reading=reading, text=f"{whole} of {units}",
                           n=f"{again} of {units}", bold=kind == "idtrack"))
    D.rows(ax, items, limits=(0, 1), axis=False, label_width=124,
           columns={"value": (30, "computed"), "n": (78, "reproduced")})


def opening(fig, src: Sources, top: float, bottom: float) -> None:
    panels.opener(fig, "a", "an old name can be read today, at one release, or against every release",
                  "the three times at which a route reads a name; each returns as the mark before a row’s label",
                  top, bottom, (
                      (lambda ax, x, y: D.sheet(ax, x, y, width=10.0, height=12.5, marked=(2,)), "a name in a paper",
                       "written years ago, at a\nrelease nobody states"),
                      (lambda ax, x, y: D.when(ax, "today", x, y, width=30), "today’s table",
                       "holds the names in use\nnow, and no others"),
                      (lambda ax, x, y: D.when(ax, "dated", x, y, width=30), "one archived table",
                       "right where its release\nis the list’s own"),
                      (lambda ax, x, y: D.when(ax, "every", x, y, width=30), "every release",
                       "the name found where it\nwas used, then followed")))


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    opening(fig, src, top=HEIGHT - 0.03, bottom=5.52)
    primers(fig, src, top=5.47, bottom=3.6, right=2.75)
    places(fig, src, top=5.47, bottom=3.1, left=2.82)
    table_back(fig, src, top=3.52, bottom=1.5, right=2.75)
    one_table(fig, src, top=3.02, bottom=1.5, left=2.82)
    signatures(fig, src, top=1.42, bottom=0.0)
    return fig
