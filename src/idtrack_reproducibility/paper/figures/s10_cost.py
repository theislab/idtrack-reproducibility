"""Supplementary Figure 10: what IDTrack costs. The time and the memory of building a graph, of loading it and of one
conversion, for each organism whose graph IDTrack releases; and the time of one call on a whole gene list, by the size
of the list and by the releases a list is read at. No other tool was timed, and nothing is compared with IDTrack: each
cost is drawn as it was measured.

Four panels on one sheet:

- a, building a graph (`build`): for each organism, the time of the first build from Ensembl's tables and of a build
  with the derived tables stored, the peak memory of each, and the size of the graph file;
- b, loading a graph and asking it (`use`): for each organism, the time to load the graph file, the memory resident
  after the load, and the time of one conversion (the median, and the 99th percentile as a whisker);
- c, one call on a whole gene list (`call`): the seconds of one call on the whole gene list of a release, against
  the strings in the list, for every pair of releases of the recounted libraries, read by gene id with recorded
  links only, by gene id in the default call and by name; and the call without a release of Fig. 1e;
- d, a list read at a range of releases (`range_`): the seconds and the peak memory of one call on one batch read at
  ranges of releases of growing width.

Sources. Panels a, b and d read the tables IDTrack itself publishes of its costs (its documentation's page "Time and
Memory", `docs/performance/organisms.csv`, `organisms_other.csv` and `range.csv`, written by its
`tools/measure_performance.py`), in the checkout of IDTrack at the version the paper states that the experiments
read (`[experiments] idtrack_source` of the configuration; `experiments.spine.idtrack_source`): no experiment of this
repository measures a build. Without the data root they are awaited. Panel c reads the costs the experiment
`recount` publishes (`recount/tables/{label}/costs.tsv`, IDTrack's seconds for each pair's conversion;
`recount/undated_call/{label}.tsv`, the call without a release). A panel prints no numeral of its own: the axes carry
the measures, and the only numbers printed are the stated keys `cost.*`.
"""
from __future__ import annotations

import csv
import re
import textwrap
from pathlib import Path

from matplotlib.patches import Rectangle

from idtrack_reproducibility.paper import numbers, sources
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources, framed

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "build", "call", "draw", "range_", "use"]

HEIGHT = 4.66
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 4
"""The number of lettered panels (a to d)."""
HEADLINE = ("What IDTrack costs: the time and memory of building a graph, of loading it and of one call, by the size "
            "of the list.")

COSTS = numbers.published("recount", "tables/{label}/costs.tsv")
"""Every step's cost of the recount experiment, with IDTrack's seconds to convert each pair's gene list (`convert`)."""
UNDATED = numbers.published("recount", "undated_call/{label}.tsv")
"""One call of IDTrack without a release on a whole gene list, timed on one core."""
PERFORMANCE = "docs/performance"
"""Where IDTrack's checkout holds the tables of its page of time and memory."""
WAYS = (("idtrack_strict", "gene ids, recorded links only"), ("idtrack", "gene ids, the default call"),
        ("idtrack_symbol", "names, the default call"))
"""The three conversions of each pair of the recount experiment (its routes `idtrack_strict_<label>`, `idtrack_<label>`
and `idtrack_symbol_<label>`, docs/experiments/recount.md), in the order drawn, with their words."""
LEFT = style.MARGIN
LABELS = 0.78
"""The room (in) of the organisms' names left of panels a and b."""


def _text(ax, x: float, y: float, text: str, size: str = "small", color: str = style.SECONDARY, **kw):
    kw.setdefault("ha", "left")
    kw.setdefault("va", "center")
    return ax.text(x, y, text, fontsize=style.SIZE[size], color=color, linespacing=1.1, **kw)


# ---- IDTrack's own tables of its costs -------------------------------------------------------------------------


def _checkout(data: Path | None) -> Path:
    """IDTrack's checkout that the experiments read, holding its tables of costs; `sources.Awaited` without the data
    root or where the configuration names none."""
    if data is None:
        raise sources.Awaited("IDTrack's tables of its costs (its checkout, in the data root)")
    from idtrack_reproducibility.experiments import spine

    found = spine.idtrack_source(required=False)
    if not found or not (Path(found) / PERFORMANCE / "organisms.csv").is_file():
        raise sources.Awaited("IDTrack's tables of its costs (`[experiments] idtrack_source`)")
    version = re.search(r'^version = "([^"]+)"', (Path(found) / "pyproject.toml").read_text(), re.M)
    if not version or version.group(1) != sources.LABEL:
        raise ValueError(f"{found} is not IDTrack {sources.LABEL}, the version the paper states")
    return Path(found)


def _minutes(text: str) -> float:
    """A time of the page ("12 min", "1 h 35", "3 h 26") in minutes."""
    m = re.fullmatch(r"(\d+) min", text) or re.fullmatch(r"(\d+) h (\d+)", text)
    if not m:
        raise ValueError(f"no time of a build: {text!r}")
    return float(m.group(1)) if len(m.groups()) == 1 else 60 * float(m.group(1)) + float(m.group(2))


def _unit(text: str, unit: str) -> list[float]:
    """The numbers of a cell of the page in `unit` ("3.7 / 3.6 GB" -> [3.7, 3.6]; "512 MB" in GB -> [0.512])."""
    m = re.fullmatch(r"([\d.,]+)(?: / ([\d.,]+))? (\w+)", text)
    if not m:
        raise ValueError(f"no measure in {text!r}")
    scale = {("GB", "GB"): 1.0, ("MB", "GB"): 1e-3, ("MB", "MB"): 1.0, ("GB", "MB"): 1e3, ("s", "s"): 1.0,
             ("ms", "ms"): 1.0, ("s", "ms"): 1e3}[(m.group(3), unit)]
    return [float(g.replace(",", "")) * scale for g in m.groups()[:2] if g]


def _organisms(data: Path | None) -> list[dict]:
    """One record per organism of IDTrack's tables (`organisms.csv`, `organisms_other.csv`): its name and its costs,
    the first build first."""
    folder = _checkout(data) / PERFORMANCE
    out = []
    for name in ("organisms.csv", "organisms_other.csv"):
        with open(folder / name, newline="", encoding="utf-8") as fh:
            rows = list(csv.reader(fh))
        head, body = rows[0], {r[0]: r[1:] for r in rows[1:]}
        for k, organism in enumerate(head[1:]):
            cell = {what: values[k] for what, values in body.items()}
            first, stored = (_unit(cell["Peak memory of the build: first / with the derived tables stored"], "GB"))
            median, p99 = _unit(cell["Per conversion: median / 99th percentile"], "ms")
            out.append({"organism": organism.lower(),
                        "first": _minutes(cell["First build (Ensembl's tables on disk)"]) / 60,
                        "stored": _minutes(cell["Build with the derived tables stored"]) / 60,
                        "first_gb": first, "stored_gb": stored,
                        "file_mb": _unit(cell["Graph file"], "MB")[0],
                        "load_s": _unit(cell["Load of the graph file"], "s")[0],
                        "resident_gb": _unit(cell["Resident memory after the load"], "GB")[0],
                        "median_ms": median, "p99_ms": p99,
                        "slowest_ms": _unit(cell["Slowest conversion"], "ms")[0]})
    return sorted(out, key=lambda r: -r["first"])


def _range(data: Path | None) -> list[dict]:
    """The rows of IDTrack's table of a list read at ranges of releases (`range.csv`): the releases in the range, the
    seconds and the peak memory."""
    with open(_checkout(data) / PERFORMANCE / "range.csv", newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    return [{"releases": int(re.match(r"(\d+)", r["Releases in the range"]).group(1)),
             "seconds": _unit(r["Time"], "s")[0], "gb": _unit(r["Peak"], "GB")[0]} for r in rows]


def _range_items(data: Path | None) -> str:
    """The size of the batch read at ranges (a choice of the measure, `values.inc`), in words: "three thousand"."""
    text = (_checkout(data) / PERFORMANCE / "values.inc").read_text(encoding="utf-8")
    m = re.search(r"\|perf_range_items\| replace:: (\S+)", text)
    if not m:
        raise ValueError("IDTrack's page holds no size of the batch read at ranges")
    n = int(m.group(1).replace(",", ""))
    words = ("one", "two", "three", "four", "five", "six", "seven", "eight", "nine", "ten")
    if n % 1000 or not 1 <= n // 1000 <= len(words):
        raise ValueError(f"the batch read at ranges holds {n} identifiers, not a round thousand to write in words")
    return f"{words[n // 1000 - 1]} thousand"


# ---- a and b: one row per organism -----------------------------------------------------------------------------


def _bars(fig, left: float, bottom: float, width: float, height: float, items, limit: float, ticks, label: str,
          *, thin=None, whisker=None):
    """One column of panels a and b: for each organism (top first) a bar from zero on its track, `thin` a second
    value as a thin grey bar under it, `whisker` an upper value drawn as a whisker from the bar's end; the axis of
    `ticks` under the column, its `label` beneath."""
    ax = place(fig, left, bottom, width, height)
    n = len(items)
    ax.set_ylim(0, n)
    ax.set_xlim(0, limit)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    ax.set_xticks(list(ticks))
    ax.set_xticklabels([f"{t:g}" for t in ticks])
    ax.tick_params(axis="x", labelsize=style.SIZE["small"], pad=1.5)
    ax.set_xlabel(label, fontsize=style.SIZE["small"], labelpad=1.5, color=style.SECONDARY, linespacing=1.0)
    style.quiet(ax)
    for k, value in enumerate(items):
        yc = n - k - 0.5
        ax.add_patch(Rectangle((0, yc - 0.3), limit, 0.6, facecolor=style.LANE, edgecolor="none", zorder=1))
        ax.add_patch(Rectangle((0, yc - 0.05), value, 0.35, facecolor=style.INK, edgecolor="none", zorder=3))
        if thin is not None:
            ax.add_patch(Rectangle((0, yc - 0.3), thin[k], 0.17, facecolor=style.MUTED, edgecolor="none",
                                     zorder=3))
        if whisker is not None:
            ax.plot([value, whisker[k]], [yc + 0.125] * 2, color=style.INK, linewidth=style.LINE, zorder=4,
                    solid_capstyle="butt")
            ax.plot([whisker[k]] * 2, [yc + 0.0, yc + 0.25], color=style.INK, linewidth=style.LINE, zorder=4,
                    solid_capstyle="butt")
    return ax


def _spread(fig, left: float, bottom: float, width: float, height: float, rows) -> None:
    """The column of one conversion in panel b, on a logarithmic axis of milliseconds (the slowest conversion lies
    three orders above the median): for each organism a hairline from its median to its slowest conversion, a dot
    at the median, a tick at the 99th percentile and a bar across the slowest."""
    import math

    ax = place(fig, left, bottom, width, height)
    n = len(rows)
    lo = min(r["median_ms"] for r in rows) / 1.8
    hi = 10 ** math.ceil(math.log10(max(r["slowest_ms"] for r in rows)))
    ax.set_xscale("log")
    ax.set_xlim(lo, hi)
    ax.set_ylim(0, n)
    ax.minorticks_off()
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    ticks = [10.0 ** k for k in range(math.ceil(math.log10(lo)), round(math.log10(hi)) + 1)]
    ax.set_xticks(ticks)
    ax.set_xticklabels(["" if (len(ticks) - 1 - k) % 2 else f"{t / 1000:g} s" if t >= 1000 else f"{t:g} ms"
                        for k, t in enumerate(ticks)])
    ax.tick_params(axis="x", labelsize=style.SIZE["small"], pad=1.5)
    ax.set_xlabel("one conversion", fontsize=style.SIZE["small"], labelpad=1.5, color=style.SECONDARY)
    style.quiet(ax)
    for k, r in enumerate(rows):
        yc = n - k - 0.5
        ax.add_patch(Rectangle((lo, yc - 0.3), hi - lo, 0.6, facecolor=style.LANE, edgecolor="none", zorder=1))
        ax.plot([r["median_ms"], r["slowest_ms"]], [yc, yc], color=style.INK, linewidth=style.LINE, zorder=3,
                solid_capstyle="butt")
        ax.plot([r["median_ms"]], [yc], marker="o", markersize=2.8, color=style.INK, linestyle="none", zorder=4)
        ax.plot([r["p99_ms"]] * 2, [yc - 0.22, yc + 0.22], color=style.INK, linewidth=0.9, zorder=4,
                solid_capstyle="butt")
        ax.plot([r["slowest_ms"]] * 2, [yc - 0.3, yc + 0.3], color=style.INK, linewidth=1.4, zorder=4,
                solid_capstyle="butt")


def _names(fig, left: float, bottom: float, height: float, names) -> None:
    ax = blank(fig, left, bottom, LABELS, height, xlim=(0, LABELS), ylim=(0, len(names)))
    for k, name in enumerate(names):
        _text(ax, LABELS - 0.05, len(names) - k - 0.5, name, "tick", style.INK, ha="right")


def build(fig, src: Sources, top: float, bottom: float, left: float, right: float, rows) -> float:
    """Panel a: for each organism (`rows`, from `_organisms`) the first build's time in hours (ink) with the build's
    time with the derived tables stored (grey, under it), the peak memory of each likewise, and the graph file's
    size. The title's words are chosen from the times: the organisms whose first build takes an hour or more are
    named, and the rest take "under an hour"."""
    long_ = [r["organism"] for r in rows if r["first"] >= 1.0]
    if long_ and len(long_) < len(rows):
        named = " and ".join(long_) if len(long_) <= 2 else ", ".join(long_[:-1]) + " and " + long_[-1]
        title = "\n".join(textwrap.wrap(f"a graph is built once: hours for {named}, under an hour for the others",
                                         42))
    else:
        title = "a graph is built once for each organism"
    y = D.heading(fig, "a", title, left, top)
    y = D.note(fig, "two builds of each organism's graph from Ensembl's tables on\ndisk (the download not counted): "
                    "the first, which derives\nevery table, in ink; one with the derived tables stored, grey",
               left + 0.16, y - 0.012)
    return y


def use(fig, src: Sources, top: float, left: float, rows) -> float:
    """Panel b's heading: loading a graph and asking it. The title's words are chosen from the slowest load and the
    largest 99th percentile of one conversion: "seconds" for a load under a minute, "milliseconds" where the 99th
    percentile lies under a second (else "minutes", "seconds"), and the slowest conversion "over a second" where
    one takes a second or more, else "under a second"."""
    if rows:
        load = "seconds" if max(r["load_s"] for r in rows) < 60 else "minutes"
        one = "milliseconds" if max(r["p99_ms"] for r in rows) < 1000 else "seconds"
        slowest = max(r["slowest_ms"] for r in rows)
        slow = "over a second" if slowest >= 1000 else "under a second"
        title = "\n".join(textwrap.wrap(f"a graph loads in {load}; a conversion takes {one}, the slowest {slow}",
                                         44))
    else:
        title = "loading a graph and asking it"
    y = D.heading(fig, "b", title, left, top)
    y = D.note(fig, "the graph file loaded in a new process; the memory then\nresident; one conversion of each "
                    "of a seeded sample of\nthe graph's identifiers: dot the median, tick the 99th\npercentile, "
                    "bar the slowest", left + 0.16, y - 0.012)
    return y


def organisms_band(fig, src: Sources, top: float, bottom: float) -> None:
    """Panels a and b side by side on one set of rows, one per organism, the longest first build at the top."""
    mid = 2.62
    try:
        rows = _organisms(src.data)
    except sources.Awaited as e:
        build(fig, src, top, bottom, LEFT, mid - 0.06, [{"first": 0.0}])
        use(fig, src, top, mid, [])
        framed(fig, LEFT + LABELS, bottom + 0.3, style.WIDTH - LEFT - LABELS - 0.05, top - bottom - 0.9, e.what)
        return
    ya = build(fig, src, top, bottom, LEFT, mid - 0.06, rows)
    yb = use(fig, src, top, mid, rows)
    y = min(ya, yb) - 0.06
    axis_room = 0.27
    height = y - bottom - axis_room
    names = [r["organism"] for r in rows]
    _names(fig, LEFT, bottom + axis_room, height, names)
    x, gap = LEFT + LABELS, 0.09
    width = (mid - 0.1 - x - 2 * gap) / 3
    hours = max(r["first"] for r in rows)
    _bars(fig, x, bottom + axis_room, width, height, [r["first"] for r in rows], _ceiling(hours), _ticks(hours),
          "build (hours)", thin=[r["stored"] for r in rows])
    gb = max(r["first_gb"] for r in rows)
    _bars(fig, x + width + gap, bottom + axis_room, width, height, [r["first_gb"] for r in rows], _ceiling(gb),
          _ticks(gb), "peak memory (GB)", thin=[r["stored_gb"] for r in rows])
    mb = max(r["file_mb"] for r in rows)
    _bars(fig, x + 2 * (width + gap), bottom + axis_room, width, height, [r["file_mb"] for r in rows], _ceiling(mb),
          _ticks(mb), "graph file (MB)")
    x = mid + 0.16
    width = (style.WIDTH - 0.11 - x - 2 * gap) / 3
    s = max(r["load_s"] for r in rows)
    _bars(fig, x, bottom + axis_room, width, height, [r["load_s"] for r in rows], _ceiling(s), _ticks(s),
          "load (seconds)")
    gb = max(r["resident_gb"] for r in rows)
    _bars(fig, x + width + gap, bottom + axis_room, width, height, [r["resident_gb"] for r in rows], _ceiling(gb),
          _ticks(gb), "memory after the\nload (GB)")
    _spread(fig, x + 2 * (width + gap) + 0.06, bottom + axis_room, width - 0.06, height, rows)


def _step(top: float) -> float:
    """A round step of ticks for an axis from zero to about `top`: 1, 2 or 5 times a power of ten, three to five
    ticks."""
    import math

    power = 10 ** math.floor(math.log10(top))
    for m in (1, 2, 5, 10):
        if top / (m * power) <= 4:
            return m * power
    return 10 * power


def _ticks(top: float) -> list[float]:
    step = _step(top)
    return [k * step for k in range(int(top // step) + 2) if k * step <= _ceiling(top) + 1e-9]


def _ceiling(top: float) -> float:
    step = _step(top)
    import math

    return math.ceil(top / step - 1e-9) * step


# ---- c: one call on a whole gene list --------------------------------------------------------------------------


def _calls(src: Sources) -> dict[str, list[tuple[str, int, float]]]:
    """{way: [(organism, strings, seconds), ...]} of the recount experiment's conversions of a pair's gene list, each
    pair once (the costs table repeats a pair for every library of its organism, with the same seconds)."""
    out: dict[str, set] = {way: set() for way, _ in WAYS}
    pattern = re.compile(rf"(idtrack(?:_strict|_symbol)?)_{re.escape(sources.LABEL)}_(\d+)_(\d+)_(\d+)_genes")
    mouse = {r["library"] for r in src.table(COSTS, kind="align") if "GRCm" in r["what"]}
    for r in src.table(COSTS, kind="convert"):
        m = pattern.fullmatch(r["what"])
        if not m:
            continue
        organism = "mouse" if r["library"] in mouse else "human"
        if r["threads"] != "1":
            raise ValueError(f"{COSTS}: {r['what']} ran on {r['threads']} threads, not one")
        out[m.group(1)].add((organism, int(m.group(2)), int(m.group(3)), int(m.group(4)), float(r["wall_seconds"])))
    return {way: sorted((o, n, s) for o, _, _, n, s in v) for way, v in out.items()}


def call(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Panel c: three small multiples on one axis of seconds, one per way of reading (`WAYS`), each a point per pair
    of releases at the strings of its list (filled: the list's release given), human and mouse; in the middle one the
    call of Fig. 1e, with no release given (open). The title's word is chosen from the seconds: "seconds" where every
    call ends within a minute, "a few minutes" within five, else "minutes"."""
    try:
        calls = _calls(src)
        undated = src.table(UNDATED, cores="1")
    except sources.Awaited as e:
        D.heading(fig, "c", "one call on a whole gene list", left, top)
        framed(fig, left + 0.3, bottom + 0.3, right - left - 0.4, top - bottom - 0.8, e.what)
        return
    if len(undated) != 1:
        raise ValueError(f"{UNDATED}: {len(undated)} rows of one core")
    undated = undated[0]
    longest = max(s for v in calls.values() for _, _, s in v)
    word = "seconds" if longest <= 60 else "a few minutes" if longest <= 300 else "minutes"
    y = D.heading(fig, "c", f"one call reads a whole gene list in {word}\non one core, by gene id or by name",
                  left, top)
    y = D.note(fig, src.words(
        "the gene list of one release read at it and converted to a later\none, for each pair of releases the "
        "libraries were recounted at;\nopen: {cost.strings} gene ids with no release given, read against\n"
        "{cost.releases} releases in {cost.seconds} seconds (Fig. 1e)",
        bare="the gene list of one release read at it and converted to a later\none, for each pair of releases the "
             "libraries were recounted at;\nopen: one list with no release given, read against every release "
             "(Fig. 1e)"), left + 0.16, y - 0.012)
    seconds_top = _ceiling(max(longest, float(undated["seconds"])))
    strings = [n for v in calls.values() for _, n, _ in v] + [int(undated["strings"])]
    lo, hi = min(strings) / 1000, max(strings) / 1000
    pad = (hi - lo) * 0.12
    axis_left, gap = left + 0.42, 0.08
    width = (right - axis_left - 2 * gap) / 3
    foot = bottom + 0.3
    height = y - 0.2 - foot
    for k, (way, words) in enumerate(WAYS):
        ax = place(fig, axis_left + k * (width + gap), foot, width, height)
        ax.set_xlim(lo - pad, hi + pad)
        ax.set_ylim(0, seconds_top)
        style.quiet(ax)
        ax.tick_params(labelsize=style.SIZE["small"], pad=1.5)
        ax.set_yticks(_ticks(seconds_top))
        if k:
            ax.tick_params(axis="y", labelleft=False)
        else:
            ax.set_ylabel("seconds", fontsize=style.SIZE["small"], labelpad=1.5, color=style.SECONDARY)
        ax.set_xticks([t for t in (50, 60, 70, 80) if lo - pad <= t <= hi + pad])
        if k == 1:
            ax.set_xlabel("strings in the list (thousands)", fontsize=style.SIZE["small"], labelpad=1.5,
                          color=style.SECONDARY)
        ax.annotate(words, (0.5, 1.0), xycoords="axes fraction", xytext=(0, 3), textcoords="offset points",
                    ha="center", va="bottom", fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)
        for organism, n, s in calls[way]:
            ax.plot([n / 1000], [s], marker=style.MARKS["idtrack"], markersize=2.6, linestyle="none",
                    markerfacecolor=style.INK if organism == "human" else style.MUTED, markeredgewidth=0,
                    zorder=4, clip_on=False)
        if way == "idtrack":
            x0, y0 = int(undated["strings"]) / 1000, float(undated["seconds"])
            D.mark(ax, x0, y0, "idtrack", False, 4.2, z=6)
            ax.annotate("no release\ngiven", (x0, y0), xytext=(0, -6), textcoords="offset points", ha="center",
                        va="top", fontsize=style.SIZE["small"], color=style.SECONDARY, linespacing=1.0)
        if k == 0:
            for organism in ("human", "mouse"):
                points = [(n / 1000, s) for o, n, s in calls[way] if o == organism]
                if points:
                    x0 = min(p[0] for p in points)
                    y0 = max(p[1] for p in points)
                    _text(ax, x0, y0 + seconds_top * 0.07, organism, "small", style.SECONDARY, ha="left",
                          va="bottom")


# ---- d: a list read at a range of releases ---------------------------------------------------------------------


def range_(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Panel d: the seconds of one call on one batch read at ranges of releases of growing width, and its peak
    memory, from IDTrack's table. The title's words are chosen from the table: the time "grows with the releases"
    where it rises with every wider range, and the memory "stays" where its largest and smallest peaks lie within a
    tenth of each other."""
    try:
        rows = _range(src.data)
        items = _range_items(src.data)
    except sources.Awaited as e:
        D.heading(fig, "d", "a list read at a range of releases", left, top)
        framed(fig, left + 0.3, bottom + 0.3, right - left - 0.4, top - bottom - 0.8, e.what)
        return
    rows = sorted(rows, key=lambda r: r["releases"])
    grows = all(b["seconds"] > a["seconds"] for a, b in zip(rows, rows[1:]))
    flat = max(r["gb"] for r in rows) <= 1.1 * min(r["gb"] for r in rows)
    title = ("read at a range of releases, a list\ntakes time " +
             ("that grows with the releases,\nand no more memory" if grows and flat else
              "that grows with\nthe releases" if grows else "by the releases\nit is read at"))
    y = D.heading(fig, "d", title, left, top)
    y = D.note(fig, f"one call on {items} seeded human\nidentifiers, read at every release of a\n"
                    "range that ends at the last; a new process", left + 0.16, y - 0.012)
    foot = bottom + 0.3
    height = y - 0.2 - foot
    axis_left, gap = left + 0.42, 0.42
    width = (right - axis_left - gap) / 2
    widest = max(r["releases"] for r in rows)
    for k, (key, label, top_value) in enumerate((("seconds", "seconds", max(r["seconds"] for r in rows)),
                                                 ("gb", "peak memory (GB)", max(r["gb"] for r in rows)))):
        ax = place(fig, axis_left + k * (width + gap), foot, width, height)
        ax.set_xlim(0, widest * 1.06)
        ax.set_ylim(0, _ceiling(top_value * (1.0 if key == "seconds" else 1.6)))
        style.quiet(ax)
        ax.tick_params(labelsize=style.SIZE["small"], pad=1.5)
        ax.set_yticks(_ticks(ax.get_ylim()[1]))
        ax.set_xticks([1, 25, 50] if widest == 50 else [1, widest])
        ax.set_xlabel("releases in the range", fontsize=style.SIZE["small"], labelpad=1.5, color=style.SECONDARY)
        ax.set_ylabel(label, fontsize=style.SIZE["small"], labelpad=1.5, color=style.SECONDARY)
        D.series(ax, [r["releases"] for r in rows], [r[key] for r in rows], "idtrack", True, size=3.0)


def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner)."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    top = HEIGHT - 0.045
    organisms_band(fig, src, top=top, bottom=2.3)
    call(fig, src, top=2.2, bottom=0.04, left=LEFT, right=3.08)
    range_(fig, src, top=2.2, bottom=0.04, left=3.18, right=style.WIDTH - 0.12)
    return fig
