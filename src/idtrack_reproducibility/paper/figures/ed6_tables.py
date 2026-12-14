"""Extended Data Figure 6 of the paper: every table of nine tasks. It carries what Figure 5d summarizes (IDTrack
beside an expert's sources tried in turn, task by task) table by table, and the three tasks that Figure 5 draws in no
panel of their own.

- a, IDTrack less the sources tried in turn in each of the seventy tables of nine tasks, by task, the tables where
  IDTrack is behind named with their values (`tables`; `paired_sealed.tsv`, and the rows 7.2 and 7.3 of the table
  of analyses made after the opening);
- b, the mutation tables, study by study and by what a row carries, three routes (`mutations`; `rates.tsv` and its
  sealed twin, `mutations/breakdown_sealed.tsv`, `tables/mutations/studies.tsv`, and the rows 7.5);
- c, the proteomes, pooled over their deposits, four routes (`proteomes`);
- d, an antibody panel's labels, one square each, three routes (`antibodies`).

Every mark is read from the experiment `crossmodal`'s published tables (the held-out half from their sealed twins);
every number printed is a stated key or a row of the table of analyses made after the opening (docs/paper.md).
"""
from __future__ import annotations

import re
from pathlib import Path

from matplotlib.lines import Line2D
from matplotlib.transforms import Affine2D, ScaledTranslation

from idtrack_reproducibility.paper import values as V
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "antibodies", "draw", "mutations", "proteomes", "tables"]

HEIGHT = 6.69
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 4
"""The number of lettered panels."""
HEADLINE = ("Every table of nine tasks: IDTrack minus the sources in turn for each table, mutations by study, "
            "proteomes and antibody panels.")
EDGE = 0.045
"""The least margin (in) of the sheet's ink on every side: a panel's letter and its last column stand this far in."""
LEFT = EDGE
DAGGER = "\u2020"
"""The mark of a number of an analysis made after the held-out half was opened (the legends define it)."""

OPEN = "results/experiments/crossmodal/scores/{label}"
SEALED = "results/experiments/sealed/crossmodal/scores/{label}"
PAIRED = f"{SEALED}/paired_sealed.tsv"
RATES_OPEN = f"{OPEN}/rates.tsv"
"""The routes that ask nothing of IDTrack (the usual ones, each source alone) are scored on both halves here."""
RATES = f"{SEALED}/rates_sealed.tsv"
BREAKDOWN = f"{SEALED}/mutations/breakdown_sealed.tsv"
STUDIES = "results/experiments/crossmodal/tables/mutations/studies.tsv"
PLATFORMS = "results/experiments/crossmodal/tables/arrays/platforms.tsv"


# ---- reading ---------------------------------------------------------------------------------------------------


def _raw(src: Sources, key: str):
    """A registered key's raw number (None where it is not registered)."""
    value = src.values.values.get(key)
    return value.raw if value is not None else None


def _central(src: Sources, key: str) -> float | None:
    """A key's central value as its words print it (`{valc:key}`), as a number: what a title's condition reads."""
    value = src.values.values.get(key)
    if value is None:
        return None
    return float(V.parts(value.format, value.raw)["c"].plain.replace("−", "-").replace(",", ""))


def _after(src: Sources, name: str):
    """A row of the table of analyses made after the opening by name, or None where the table has no such row."""
    return src.after(name) if name in src.after_rows else None


def _slug(text: str) -> str:
    """A table's name as a row's name of the table of analyses made after the opening writes it (lower case, every
    run of other characters than letters and digits one underscore)."""
    return re.sub(r"[^a-z0-9]+", "_", text.lower()).strip("_")


def _rates(src: Sources, task: str, routes: tuple[str, ...], table: str = "all") -> dict[str, dict]:
    """{route: row} of the held-out rows (per row) of one table of a task: the routes that ask IDTrack from the
    sealed twin, the others from the published table, where they are scored on both halves."""
    out = {}
    for path in (RATES_OPEN, RATES):
        for r in src.table(path, task=task, table=table, half="sealed", per="row", route=list(routes)):
            out[r["route"]] = r
    return out


# ---- words of the tables ----------------------------------------------------------------------------------------


ORGANISMS = {"homo_sapiens": "human", "mus_musculus": "mouse", "macaca_mulatta": "rhesus",
             "macaca_fascicularis": "cynomolgus", "sus_scrofa": "pig"}
"""The organisms of the tables, by the words the paper's figures use."""
GENOMES = {"hg": "human", "mm": "mouse"}
"""The organism of a genome assembly's short name (`hg38`, `mm10`), as the chromatin annotations name theirs."""
LIBRARIES = {"avana": "Avana, human", "brunello": "Brunello, human", "brie": "Brie, mouse",
             "geckov2_human": "GeCKO v2, human", "geckov2_mouse": "GeCKO v2, mouse"}
"""The guide libraries by their published names; the tables name them in lower case."""
SINGLE = {"legacy": "legacy tumor matrix", "pqtl": "proteomic platform", "antibodies": "antibody panel"}
"""The tasks of one table each, by their words in Figure 5."""


def _words(src: Sources) -> dict[tuple[str, str], str]:
    """{(task, table): the table's words in a row of panel a}."""
    out: dict[tuple[str, str], str] = {}
    for r in src.table(STUDIES):  # a study by its year and its source, as the portal names it: "2015 TCGA"
        source = r["name"].split("(")[-1].split(",")[0].strip() if "(" in r["name"] else r["study"]
        out[("mutations", r["study"])] = f"{r['year']} {source}"
    for r in src.table(PLATFORMS, chosen="1"):  # an array by its maker and organism: "Affymetrix, mouse"
        maker = re.sub(r"^\[[^]]*\]\s*", "", r["title"]).split()[0]
        out[("arrays", r["platform"])] = f"{maker}, {ORGANISMS.get(r['organism'], r['organism'])}"
    return out


def _label(words: dict, task: str, table: str, siblings: list[str]) -> str:
    """The words of one table of a task (`siblings`: the task's tables, which a deposit's several tables are told
    apart among)."""
    if (task, table) in words:
        return words[(task, table)]
    if task in SINGLE:
        return SINGLE[task]
    if task == "network":
        version, organism = table.split(":")
        return f"{version} {ORGANISMS.get(organism, organism)}"
    if task == "guides":
        return LIBRARIES.get(table, table)
    if task == "chromatin":
        m = re.match(r"geneAnno([A-Za-z]+)(\d+)$", table)
        if m:
            genome = (m.group(1) + m.group(2)).lower()
            return f"{GENOMES.get(m.group(1).lower(), genome)}, {genome}"
    if task == "proteomes":  # a deposit by its accession; its several tables by the first word their files differ in
        accession, _, file = table.partition(":")
        others = [s.partition(":")[2] for s in siblings if s != table and s.partition(":")[0] == accession]
        if not others:
            return accession
        mine = [w for w in re.split(r"_+", file) if w]
        for k, word in enumerate(mine):
            if any(k >= len([w for w in re.split(r"_+", o) if w]) or [w for w in re.split(r"_+", o) if w][k] != word
                   for o in others):
                return f"{accession} {word}"
        return accession
    return table


# ---- small drawings of this figure ------------------------------------------------------------------------------


def _t(ax, x, y, text, size="small", **kw):
    """Words at (x, y) of an axis, left and centred by default."""
    kw.setdefault("color", style.INK)
    kw.setdefault("ha", "left")
    kw.setdefault("va", "center")
    return ax.text(x, y, text, fontsize=style.SIZE[size], zorder=kw.pop("zorder", 6), **kw)


def _at(ax, x, y, text, dx, size="small", **kw):
    """Words `dx` points right of the data point (x, y), centred on it."""
    kw.setdefault("color", style.INK)
    kw.setdefault("ha", "left")
    kw.setdefault("va", "center")
    return ax.annotate(text, (x, y), xytext=(dx, 0), textcoords="offset points", fontsize=style.SIZE[size],
                       annotation_clip=False, **kw)


def _points(ax, x: float, y: float):
    """A transform in points whose origin is the data point (x, y) of `ax`."""
    return Affine2D().scale(1 / 72) + ax.figure.dpi_scale_trans + ScaledTranslation(x, y, ax.transData)


def _strokes(ax, x: float, y: float) -> None:
    """Two slanted strokes across the axis at (x, y): where its scale changes."""
    t = _points(ax, x, y)
    for dx in (-1.1, 1.1):
        ax.add_line(Line2D([dx - 1.0, dx + 1.0], [-2.2, 2.2], transform=t, color=style.SECONDARY,
                           linewidth=style.LINE, zorder=6, clip_on=False))


def _units(ax, x: float, y: float, groups, columns: int, pitch: float, size: float) -> None:
    """A unit chart (`draw.units`, no key) whose ties are drawn as the one mark of a tie, the square half filled on
    its diagonal (`draw.tied`): the groups (count, how) laid row by row from the top left corner (x, y)."""
    k = 0
    for count, how in groups:
        for _ in range(count):
            row, col = divmod(k, columns)
            px, py = x + (col + 0.5) * pitch, y - (row + 0.5) * pitch
            if how == "tie":
                D.tied(ax, px - size / 2, py - size / 2, size, size, z=3)
            else:
                D.units(ax, px - pitch / 2, py + pitch / 2, [(1, how, "")], columns=1, pitch=pitch, size=size,
                        key=None)
            k += 1


def _decimal(value: float) -> str:
    """A difference in points to one decimal, as its neighbours in panel a print theirs, with a true minus sign."""
    return f"{value:.1f}".replace("-", "\u2212")


def _mark(ax, x: float, y: float, kind: str, filled: bool, size: float, color: str | None = None,
          z: float = 5) -> None:
    """A route's mark (`draw.mark`); an open mark is drawn as its outline alone, so that a mark it lies on (the
    careful route's square under IDTrack's circle) shows through it."""
    if filled:
        D.mark(ax, x, y, kind, True, size, color=color, z=z)
        return
    grey = color or style.ROUTE_GREY[kind]
    ax.plot([x], [y], marker=style.MARKS[kind], markersize=size, linestyle="none", zorder=z, clip_on=False,
            markerfacecolor="none", markeredgecolor=grey, markeredgewidth=0.7)


def _plain(ax) -> None:
    """An axis with its bottom spine only, no y ticks."""
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    style.quiet(ax)


# ---- a: every table of nine tasks --------------------------------------------------------------------------------


INNER = (-2.5, 3.0)
"""The stretch of the axis of panel a drawn at full scale, in points; beyond it the axis is compressed."""
FOLD = 8.0
"""How much the axis of panel a is compressed beyond `INNER`."""
OUTER = (-17.5, 41.0)
"""The ends of the axis of panel a, in points."""
COLUMNS = ((("network", "a protein network, by version and organism"), ("arrays", "expression arrays"),
            ("guides", "guide libraries"), ("chromatin", "chromatin gene scores"),
            (("legacy", "pqtl", "antibodies"), "one table each")),
           (("mutations", "mutation tables, by year and source of the study"), ("proteomes", "proteomes, by deposit")))
"""The two columns of panel a: per block the task (or the tasks of one table each) and its head."""


def _fold(x: float) -> float:
    """A difference in points as its place on the axis of panel a: itself within `INNER`, compressed `FOLD`-fold
    beyond it."""
    lo, hi = INNER
    if x < lo:
        return lo + (x - lo) / FOLD
    if x > hi:
        return hi + (x - hi) / FOLD
    return x


def _column(fig, src: Sources, blocks, rows, words, behind, box, pitch, head_left, margin) -> None:
    """One column of panel a in `box` (left, bottom, width, height of its axis, inches): per block its head (from
    `head_left` inches) and one row per table, the tables in the order of their difference, on the grey ground of
    the margin fixed beforehand (`margin` points either side), with dotted lines at one point; a table where IDTrack
    is behind (`behind`: the names of the rows of the table of analyses made after the opening) in ink with its
    value, the others in grey."""
    left, bottom, width, height = box
    ax = place(fig, left, bottom, width, height)
    lo, hi = _fold(OUTER[0]), _fold(OUTER[1])
    top = height / pitch
    ax.set_xlim(lo, hi)
    ax.set_ylim(0, top)
    _plain(ax)
    ticks = (-15, -2, -1, 0, 1, 2, 10, 20, 40)
    ax.set_xticks([_fold(t) for t in ticks])
    ax.set_xticklabels([str(t).replace("-", "−") for t in ticks])
    ax.set_xlabel("points, IDTrack minus the sources in turn", labelpad=1.5)
    for x in INNER:
        _strokes(ax, x, 0.0)
    y = top
    for tasks, head in blocks:
        tasks = tasks if isinstance(tasks, tuple) else (tasks,)
        y -= HEAD
        _at(ax, lo, y + 0.62, head, -(left - head_left) * 72, "note", color=style.SECONDARY)
        mine = sorted((r for r in rows if r["task"] in tasks), key=lambda r: -float(r["right_diff"]))
        siblings = [r["table"] for r in rows if r["task"] in tasks]
        D.tinted(ax, -margin, y - len(mine), 2 * margin, len(mine), "grey", "the margin of the scorecard", z=0)
        ax.plot([0, 0], [y - len(mine), y], color=style.SECONDARY, linewidth=style.LINE, zorder=1)
        for one in (-1, 1):
            ax.plot([one, one], [y - len(mine), y], color=style.SECONDARY, linewidth=0.4, zorder=1,
                    dashes=(0.8, 1.4))
        for r in mine:
            y -= 1.0
            yc = y + 0.5
            name = f"after.crossmodal.behind.{r['task']}.{_slug(r['table'])}"
            ink = name in behind
            colour = style.INK if ink else style.MUTED
            est = 100 * float(r["right_diff"])
            low, high = 100 * float(r["right_diff_low_unit"]), 100 * float(r["right_diff_high_unit"])
            ax.plot([lo, hi], [yc, yc], color=style.HAIRLINE, linewidth=0.3, zorder=0.5)
            ax.plot([_fold(low), _fold(high)], [yc, yc], color=colour, linewidth=0.6, zorder=3,
                    solid_capstyle="butt")
            D.mark(ax, _fold(est), yc, "idtrack", False, 2.6, color=colour, z=4)
            _at(ax, lo, yc, _label(words, r["task"], r["table"], siblings), -4, "small", ha="right",
                color=style.INK if ink else style.SECONDARY)
            if ink:
                _at(ax, hi, yc, _decimal(float(src.after(name).value)) + DAGGER, 3, "small")


HEAD = 1.3
"""The height of a block's head in panel a, in rows."""


def tables(fig, src: Sources, top: float, bottom: float) -> None:
    """IDTrack less the sources tried in turn, in points of held-out rows read right, in each table of the nine
    tasks with its interval over the table's units (the experiment's own), the tables of a task in the order of their
    difference. The band of the margin fixed beforehand is grey, one point either side dotted; the tables whose
    interval lies wholly below zero (the rows 7.3 of
    the table of analyses made after the opening, by their names) are in ink with their values; the axis is drawn
    at full scale from −2.5 to 3 points and compressed eightfold beyond, so that every table stands at its value."""
    within = "after.crossmodal.tables_within_2"
    one = "after.crossmodal.tables_within_1"
    below = "after.crossmodal.tables_below_zero"
    margin = src.raw("scorecard.margin_points") or 2
    y = D.heading(fig, "a", src.words(
        f"across nine tasks, IDTrack is within the margin of the sources tried in turn on {{aftk:{within}}}{DAGGER} "
        f"of {{aftn:{within}}} tables", bare="across nine tasks, IDTrack against the sources tried in turn, "
                                               "table by table"), LEFT, top)
    y = D.note(fig, src.words(f"grey ground: the margin, ±{{scorecard.margin_points}} points; dotted: one point, "
                              f"within it {{aftk:{one}}}{DAGGER}; in ink: the {{aftk:{below}}}{DAGGER} whose interval "
                              "lies below zero;\nthe axis is compressed eightfold beyond the strokes"),
               LEFT + 0.16, y - 0.012, "note")
    rows = src.table(PAIRED, half="sealed", idtrack="idtrack", other="coalesced")
    rows = [r for r in rows if r["table"] != "all"]
    behind = {n for n in src.after_rows if n.startswith("after.crossmodal.behind.")}
    words = _words(src)
    plot_top, plot_bottom = y - 0.05, bottom + 0.27
    counts = []
    for blocks in COLUMNS:
        tasks = {t for tt, _ in blocks for t in (tt if isinstance(tt, tuple) else (tt,))}
        counts.append(sum(1 for r in rows if r["task"] in tasks) + HEAD * len(blocks))
    pitch = (plot_top - plot_bottom) / max(counts)
    half = style.WIDTH / 2
    for k, blocks in enumerate(COLUMNS):
        x0 = (0.0 if k == 0 else half) + 0.86
        _column(fig, src, blocks, rows, words, behind, (x0, plot_bottom, half - 0.86 - 0.31, plot_top - plot_bottom),
                pitch, (LEFT if k == 0 else half) + 0.03, margin)


# ---- b: the mutation tables ---------------------------------------------------------------------------------------


MUTATION_ROUTES = (("usual", "symbol_exact", False, "a join by name"),
                   ("careful", "coalesced", True, "the sources in turn"), ("idtrack", "idtrack", False, "IDTrack"))
"""The three routes of the mutation tables: kind of mark, route of the tables, filled, words. The usual route's
diamond is open and the careful route's square filled, as everywhere; IDTrack's circle is open, as it was given no
release (`docs/experiments/crossmodal.md`, "IDTrack is called as a user calls it")."""


def _key(ax, x: float, y: float, items, gap: float = 0.1) -> float:
    """A key in one line on a blank axis in inches: per item a route's mark (kind, filled, colour) and its words;
    returns the right end."""
    renderer = ax.figure.canvas.get_renderer()
    for kind, filled, colour, words in items:
        D.mark(ax, x + 0.03, y, kind, filled, 3.0, color=colour)
        text = _t(ax, x + 0.075, y, words, fontweight="bold" if kind == "idtrack" and colour is None else "normal")
        x += 0.075 + text.get_window_extent(renderer).width / ax.figure.dpi + gap
    return x


def mutations(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The mutation tables study by study: held-out rows read right by the usual route (the row's symbol), the
    sources tried in turn and IDTrack, on an axis from 60 % (every share lies above it), and beside it, on a scale of
    its own, the rows each puts on another gene; under a rule the same rows by what a row carries (a symbol only or an
    NCBI gene id), the two routes the table of analyses made after the opening compares, with their values. The
    title's words stand only where IDTrack is ahead on the rows with a symbol only and behind on those with an NCBI
    gene id, as the printed values read; IDTrack's value is in bold only where it is the higher."""
    names = {kind: {r: f"after.crossmodal.mutations_right.{kind}.{r}" for r in ("coalesced", "idtrack")}
             for kind in ("symbol_only", "ncbi_id")}
    printed = {k: {r: float(src.words(f"{{aft:{n}}}").rstrip("%")) if _after(src, n) else None
                   for r, n in v.items()} for k, v in names.items()}
    s, n = printed["symbol_only"], printed["ncbi_id"]
    if None not in (*s.values(), *n.values()) and s["idtrack"] > s["coalesced"] and n["idtrack"] < n["coalesced"]:
        title = "mutation tables: IDTrack matches more of the\nrows that carry a name only to their gene"
    else:
        title = "mutation tables, study by study and by\nwhat a row carries"
    y = D.heading(fig, "b", title, left, top)
    studies = {r["study"]: r for r in src.table(STUDIES)}
    order = sorted(studies, key=lambda s_: int(studies[s_]["year"]), reverse=True)
    rates = {s_: _rates(src, "mutations", tuple(r for _, r, _, _ in MUTATION_ROUTES), s_) for s_ in order}
    kinds = {v: {x["route"]: x for x in src.table(BREAKDOWN, by="carries", value=v, half="sealed")}
             for v in ("symbol", "id")}
    x_axis, axis_w, gap, harm_w = left + 1.59, 0.62, 0.21, 0.27
    label_x = left + 0.16
    # the key, in one line under the note
    kax = blank(fig, left, y - 0.15, right - left, 0.12, xlim=(0, right - left), ylim=(0, 0.12))
    end = _key(kax, 0.16, 0.06, [(k, f, None, w) for k, _, f, w in MUTATION_ROUTES])
    _key(kax, end + 0.05, 0.06, [(k, f, style.HARM, "") for k, _, f, _ in MUTATION_ROUTES[:-1]]
         + [("idtrack", False, style.HARM, "on another gene")], gap=0.0)
    block = 2.1
    n_rows = len(order) + 0.8 + 2 * block + 0.35  # room under the last values, clear of the axis and its strokes
    plot_top, plot_bottom = y - 0.19, bottom + 0.5
    ax = place(fig, x_axis, plot_bottom, axis_w, plot_top - plot_bottom)
    hx = place(fig, x_axis + axis_w + gap, plot_bottom, harm_w, plot_top - plot_bottom)
    lo, hi = 0.6, 1.0
    for a, lim, ticks, labels, words in ((ax, (lo, hi), (0.6, 0.7, 0.8, 0.9, 1.0), ("60%", "", "80%", "", "100%"),
                                          "rows read right"),
                                         (hx, (0.0, 0.1), (0.0, 0.05, 0.1), ("0%", "", "10%"), "another gene")):
        a.set_xlim(*lim)
        a.set_ylim(0, n_rows)
        _plain(a)
        a.set_xticks(ticks)
        a.set_xticklabels(labels)
        # the orange scale's words end at its axis's end, clear of panel d's marks
        a.set_xlabel(words, labelpad=1.5, loc="right" if a is hx else "center")
    _strokes(ax, lo, 0.0)
    to_label = -(x_axis - label_x) * 72

    def track(yc: float) -> None:
        for a in (ax, hx):
            a.plot([*a.get_xlim()], [yc, yc], color=style.HAIRLINE, linewidth=0.3, zorder=0.5)

    y = n_rows
    for s_ in order:
        y -= 1.0
        yc = y + 0.5
        st = studies[s_]
        _at(ax, lo, yc, st["year"], to_label, "small", color=style.SECONDARY)
        _at(ax, lo, yc, st["name"].split("(")[0].strip().lower(), to_label + 17, "small")
        got = rates[s_]
        shares = {kind: float(got[route]["right_share"]) for kind, route, _, _ in MUTATION_ROUTES if route in got}
        track(yc)
        if shares:
            ax.plot([min(shares.values()), max(shares.values())], [yc, yc], color=style.SECONDARY,
                    linewidth=style.LINE, zorder=2)
        for kind, route, filled, _ in MUTATION_ROUTES:
            if route not in got:
                continue
            z = 5 if kind == "idtrack" else 4
            _mark(ax, shares[kind], yc, kind, filled, 3.4 if kind == "usual" else 3.1, z=z)
            _mark(hx, float(got[route]["another_share"]), yc, kind, filled, 2.6, color=style.HARM, z=z)
    # under the rule: the rows by what they carry, the two routes the after table compares
    y -= 0.4
    ax.plot([lo, hi], [y, y], color=style.SECONDARY, linewidth=0.4, zorder=2)
    y -= 0.4
    for kind, value, words in (("symbol_only", "symbol", "a name only"), ("ncbi_id", "id", "an NCBI gene id")):
        y -= block
        yc = y + block - 0.6
        _at(ax, lo, yc, f"rows with {words}", to_label, "small")
        _at(ax, lo, yc - 1.05, src.words(f"{{aftk:after.crossmodal.mutations_rows.{kind}}} rows of "
                                         f"{{aftk:after.crossmodal.mutations_studies.{kind}}} studies{DAGGER}"),
            to_label, "small", color=style.SECONDARY)
        track(yc)
        row = kinds.get(value, {})
        marks = [(row[r], kind_, r) for kind_, r, _, _ in MUTATION_ROUTES[1:] if r in row]
        if not marks:
            continue
        xs = {r: float(x["right_share"]) for x, _, r in marks}
        ax.plot([min(xs.values()), max(xs.values())], [yc, yc], color=style.SECONDARY, linewidth=style.LINE, zorder=2)
        leftmost = min(xs, key=xs.get)
        cursor = 0.0  # points left of the leftmost mark: the values, each after its route's mark, end there
        for x, kind_, r in sorted(marks, key=lambda m: -xs[m[2]]):
            filled = dict((k, f) for k, _, f, _ in MUTATION_ROUTES)[kind_]
            mine = kind_ == "idtrack"
            ax.plot([float(x["right_low"]), float(x["right_high"])], [yc, yc], color=style.ROUTE_GREY[kind_],
                    linewidth=0.9, zorder=3, solid_capstyle="butt")
            _mark(ax, xs[r], yc, kind_, filled, 3.1, z=5 if mine else 4)
            _mark(hx, float(x["another"]) / float(x["units"]), yc, kind_, filled, 2.6, color=style.HARM,
                  z=5 if mine else 4)
            # each value after its route's mark, side by side under the leftmost mark, clear of the orange scale
            value = _at(ax, xs[leftmost], yc - 1.05, src.words(f"{{aft:{names[kind][r]}}}") + DAGGER, cursor,
                        "small", ha="right", fontweight="bold" if mine and xs[r] >= max(xs.values()) else "normal")
            cursor -= D.text_width(value) * 72 + 4.0
            D.mark(ax, xs[leftmost], yc - 1.05, kind_, filled, 2.6, z=5,
                   transform=ax.transData + ScaledTranslation(cursor / 72, 0, fig.dpi_scale_trans))
            cursor -= 8.0
    over = "after.crossmodal.mutations_paired_over_studies"
    key = "crossmodal.paired.mutations.coalesced.right"
    D.note(fig, src.words(f"IDTrack minus the sources in turn: {{valc:{key}}} points ({{vallow:{key}}} to "
                          f"{{valhigh:{key}}}) over rows,\n{{aftlow:{over}}} to {{afthigh:{over}}}{DAGGER} over the "
                          f"{{aftn:{over}}} studies"), label_x, bottom + 0.2, "small", color=style.INK)


# ---- c: the proteomes ---------------------------------------------------------------------------------------------


PROTEOME_ROUTES = (("first gene name", "usual", "name_exact", False),
                   ("UniProt today", "other", "uniprot_today", True),
                   ("the sources in turn", "careful", "coalesced", True),
                   ("IDTrack", "idtrack", "idtrack", False))
"""The routes of panel c: words, kind of mark, route of the tables, filled."""


def proteomes(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """The proteomes' held-out protein groups, pooled over the deposits: per route the share not read right, from
    zero, and in orange beneath the share on another gene; at the right IDTrack less each route, in points, on rows
    right and on another gene (the stated paired keys). The title's number stands only where it is above zero."""
    key = "crossmodal.paired.proteomes.name_exact.right"
    gain = _central(src, key)
    if gain is not None and gain > 0:
        title = src.words(f"proteomes: IDTrack matches {{valc:{key}}} points more\ngroups to their gene than their "
                          "first name")
    else:
        title = "proteomes: IDTrack against the\nprotein groups’ own names"
    y = D.heading(fig, "c", title, left, top)
    got = _rates(src, "proteomes", tuple(r for _, _, r, _ in PROTEOME_ROUTES))
    items = []
    for words, kind, route, filled in PROTEOME_ROUTES:
        r = got.get(route)
        mine = route == "idtrack"
        keys = (f"crossmodal.paired.proteomes.{route}.right", f"crossmodal.paired.proteomes.{route}.another")
        items.append(D.Row(words, kind, 1 - float(r["right_share"]) if r else None,
                           float(r["another_share"]) if r else None,
                           low=1 - float(r["right_high"]) if r else None, high=1 - float(r["right_low"]) if r else None,
                           dated=filled, bold=mine,
                           text=" " if mine else src.words(f"{{valc:{keys[0]}}}"),
                           harm_text=" " if mine else src.words(f"{{valc:{keys[1]}}}")))
    plot_top = y - 0.36
    ax = place(fig, left + 1.08, bottom + 0.3, right - left - 1.08 - 0.66, plot_top - bottom - 0.3)
    D.rows(ax, items, limits=(0, 0.25), ticks=(0, 0.1, 0.2), label_width=76,
           columns={"value": (24, "right"), "harm": (46, "another\ngene")})
    ax.set_xlabel("not read right; orange: another gene", labelpad=1.5)
    ax.annotate("IDTrack minus it, points", (0.25, ax.get_ylim()[1]), xytext=(46, 15), textcoords="offset points",
                ha="right", va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)


# ---- d: an antibody panel -----------------------------------------------------------------------------------------


ANTIBODY_ROUTES = (("a join by name", "usual", "name_exact", False),
                   ("the sources in turn", "careful", "coalesced", True),
                   ("IDTrack", "idtrack", "idtrack", False))
"""The routes of panel d: words, kind of mark, route of the tables, filled."""
CLASSES = (("right", "ink", "right"), ("tie", "tie", "a tie"), ("another", "another", "another gene"),
           ("none", "light", "no gene"))
"""The classes of an answer, drawn as units: the column of the rates, how the unit is drawn, words."""


def antibodies(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """An antibody panel's held-out labels as things, one square per label and route: right in ink, a tie as the
    square half filled on its diagonal, another gene in orange, no gene light; at the right IDTrack less the route, in
    points (the stated paired keys). The title's number stands only where it is above zero."""
    key = "crossmodal.paired.antibodies.name_exact.right"
    gain = _central(src, key)
    if gain is not None and gain > 0:
        title = src.words(f"antibodies: IDTrack matches {{valc:{key}}} points more\nlabels to their gene than a "
                          "join by name")
    else:
        title = "an antibody panel’s labels,\nby route"
    y = D.heading(fig, "d", title, left, top, "one square per label")
    got = _rates(src, "antibodies", tuple(r for _, _, r, _ in ANTIBODY_ROUTES))
    h = y - bottom
    ax = blank(fig, left, bottom, right - left, h, xlim=(0, right - left), ylim=(0, h))
    columns, pitch, size = 33, 0.037, 0.029
    x0 = 0.84
    xv = right - left - 0.05
    yy = h - 0.16
    _t(ax, xv, yy + 0.015, "IDTrack\nminus it", ha="right", va="bottom", color=style.SECONDARY, linespacing=1.0)
    for words, kind, route, filled in ANTIBODY_ROUTES:
        r = got.get(route)
        mid = yy - 1.5 * pitch
        D.mark(ax, 0.07, mid, kind, filled, 3.2)
        _t(ax, 0.14, mid, words, fontweight="bold" if kind == "idtrack" else "normal")
        if r is not None:
            _units(ax, x0, yy, [(int(r[c]), how) for c, how, _ in CLASSES if int(r[c])], columns, pitch, size)
        if kind != "idtrack":
            _t(ax, xv, mid, src.words(f"{{valc:crossmodal.paired.antibodies.{route}.right}}"), "tick", ha="right")
        yy -= 3 * pitch + 0.06
    kx, ky = 0.16, yy - 0.03
    renderer = fig.canvas.get_renderer()
    for _, how, words in CLASSES:
        _units(ax, kx, ky + size / 2, [(1, how)], 1, size, size)
        label = _t(ax, kx + size + 0.03, ky, words)
        kx += size + 0.03 + label.get_window_extent(renderer).width / fig.dpi + 0.1


# ---- the sheet -------------------------------------------------------------------------------------------------


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    tables(fig, src, top=HEIGHT - 0.045, bottom=2.72)
    split = 2.78
    mutations(fig, src, top=2.62, bottom=0.04, left=LEFT, right=split - 0.05)
    proteomes(fig, src, top=2.62, bottom=1.28, left=split, right=style.WIDTH - EDGE + 0.01)
    antibodies(fig, src, top=1.2, bottom=0.04, left=split, right=style.WIDTH - EDGE + 0.01)
    return fig
