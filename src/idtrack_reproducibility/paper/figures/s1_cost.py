"""Supplementary Figure 1: what IDTrack costs. The time and the memory of building a graph, of loading it and of one
conversion, for each organism whose graph IDTrack releases; and the time of one call on a whole gene list, by the size
of the list and by the releases a list is read at. Each cost is drawn as it was measured.

Four panels on one sheet:

- a, building a graph (`build`): for each organism, the time of the first build from Ensembl's tables and of a build
  with the derived tables stored, the peak memory of each, and the size of the graph file;
- b, loading a graph and asking it (`use`): for each organism, the time to load the graph file, the memory resident
  after the load, and the time of one conversion (its median, its 99th percentile and the slowest, a cap);
- c, one call on a whole gene list (`call`): the seconds of one call on the whole gene list of a release, against
  the strings in the list, for every pair of releases of the recounted libraries, converted by gene id without
  inferred links, by gene id in the default call and by name; one call on a whole list given no release; the pair
  whose seconds the paper's text states (`RELABEL`) is named at its point;
- d, a list converted over a range of releases (`range_`): the seconds and the peak memory of one call on one batch
  tried at ranges of releases of growing width.

Sources. Panels a, b and d read the tables IDTrack itself publishes of its costs (its documentation's page "Time and
Memory", `docs/performance/organisms.csv`, `organisms_other.csv` and `range.csv`, written by its
`tools/measure_performance.py`), in the checkout of IDTrack at the version the paper states that the experiments
read (`[experiments] idtrack_source` of the configuration; `experiments.spine.idtrack_source`): no experiment of this
repository measures a build. Without the data root they are awaited. Panel c reads the costs the experiment
`recount` publishes (`recount/tables/{label}/costs.tsv`, IDTrack's seconds for each pair's conversion;
`recount/undated_call/{label}.tsv`, the call without a release). A panel prints no numeral of its own: the axes carry
the measures, and the only numbers printed are the stated keys `cost.*` and `recount.relabel_seconds`, and the size
of panel d's batch as IDTrack's page states it.
"""
from __future__ import annotations

import csv
import math
import re
from pathlib import Path

from matplotlib.patches import Rectangle

from idtrack_reproducibility.paper import numbers, sources
from idtrack_reproducibility.paper.figures import blank, place, style
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures.panels import Sources, framed

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "build", "call", "draw", "range_", "use"]

HEIGHT = 5.3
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
WAYS = (("idtrack_strict", "gene IDs, without inferred links"), ("idtrack", "gene IDs, by default"),
        ("idtrack_symbol", "names, by default"))
"""The three conversions of each pair of the recount experiment (its routes `idtrack_strict_<label>`, `idtrack_<label>`
and `idtrack_symbol_<label>`, docs/experiments/recount.md), in the order drawn, with their words."""
RELABEL = "recount.relabel_seconds"
"""The stated key of the seconds of one conversion that the paper's text names: the gene list of the first recounted
library, by gene id in the default call, between the two releases its declaration names (`RELABEL_PAIR` reads them)."""
LEFT = 0.045
"""The sheet's left margin (in): the panel letters' ink starts at least 0.04 in from the edge."""
RIGHT = style.WIDTH - 0.05
"""The sheet's right edge of type."""
INDENT = 0.16
"""Where a panel's title stands right of its letter (`draw.heading`)."""
LABELS = 0.74
"""The room (in) of the organisms' names left of panels a and b."""


def _text(ax, x: float, y: float, text: str, size: str = "small", color: str = style.SECONDARY, **kw):
    kw.setdefault("ha", "left")
    kw.setdefault("va", "center")
    return ax.text(x, y, text, fontsize=style.SIZE[size], color=color, linespacing=1.1, **kw)


def _heading(fig, letter: str, title: str, left: float, right: float, top: float, note: str | None = None) -> float:
    """A panel's heading (`draw.heading`) with its title and note broken to the panel's width."""
    width = right - left - INDENT
    return D.heading(fig, letter, D.wrap(fig, title, width, "title", bold=True, vector=True), left, top,
                     D.wrap(fig, note, width, "note", vector=True) if note else None, indent=INDENT)


# ---- IDTrack's own tables of its costs -------------------------------------------------------------------------


def _checkout(data: Path | None) -> Path:
    """IDTrack's checkout that the experiments read, holding its tables of costs; `sources.Awaited` without the data
    root or where the configuration names none."""
    if data is None:
        raise sources.Awaited("IDTrack's own tables of its costs")
    from idtrack_reproducibility.experiments import spine

    found = spine.idtrack_source(required=False)
    if not found or not (Path(found) / PERFORMANCE / "organisms.csv").is_file():
        raise sources.Awaited("IDTrack's own tables of its costs ([experiments] idtrack_source)")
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
    """The size of the batch tried at ranges (a choice of the measure, `values.inc`), as a count: "3,000"."""
    text = (_checkout(data) / PERFORMANCE / "values.inc").read_text(encoding="utf-8")
    m = re.search(r"\|perf_range_items\| replace:: (\S+)", text)
    if not m:
        raise ValueError("IDTrack's page holds no size of the batch read at ranges")
    return D.count(int(m.group(1).replace(",", "")))


# ---- a and b: one row per organism -----------------------------------------------------------------------------


def _labelled(ticks) -> list[str]:
    """The labels of an axis's ticks where the column is narrow: the first and the last, and the middle one where
    their number is odd; the other ticks stand unlabelled."""
    keep = {0, len(ticks) - 1} | ({len(ticks) // 2} if len(ticks) % 2 else set())
    return [f"{t:g}" if k in keep else "" for k, t in enumerate(ticks)]


def _bars(fig, left: float, bottom: float, width: float, height: float, items, limit: float, ticks, label: str,
          *, thin=None):
    """One column of panels a and b: for each organism (top first) a bar from zero on its track and `thin`, a second
    value, as a thin grey bar under it; the axis of `ticks` under the column, its `label` beneath."""
    ax = place(fig, left, bottom, width, height)
    n = len(items)
    ax.set_ylim(0, n)
    ax.set_xlim(0, limit)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    ax.set_xticks(list(ticks))
    ax.set_xticklabels(_labelled(list(ticks)))
    ax.tick_params(axis="x", pad=1.5)
    ax.set_xlabel(label, labelpad=1.5, linespacing=1.05)
    style.quiet(ax)
    for k, value in enumerate(items):
        yc = n - k - 0.5
        ax.add_patch(Rectangle((0, yc - 0.3), limit, 0.6, facecolor=style.LANE, edgecolor="none", zorder=1))
        ax.add_patch(Rectangle((0, yc - 0.05), value, 0.35, facecolor=style.INK, edgecolor="none", zorder=3))
        if thin is not None:
            ax.add_patch(Rectangle((0, yc - 0.3), thin[k], 0.17, facecolor=style.MUTED, edgecolor="none",
                                     zorder=3))
    return ax


def _spread(fig, left: float, bottom: float, width: float, height: float, rows) -> None:
    """The column of one conversion in panel b, on a logarithmic axis of milliseconds (the slowest conversion lies
    three orders above the median): for each organism a line from its median to its slowest conversion, a dot at
    the median, a tick at the 99th percentile and a cap across the slowest. The marks stand on the paper: a track
    is the ground of a bar from zero, and this axis has no zero. A tick stands at every power of ten; the first is
    labelled, and so is one second, which the title's words "over a second" or "under a second" are read against
    (the last tick too where a tick stands between it and one second)."""
    ax = place(fig, left, bottom, width, height)
    n = len(rows)
    lo = min(r["median_ms"] for r in rows) / 1.8
    hi = 10 ** math.ceil(math.log10(max(r["slowest_ms"] for r in rows)))
    ax.set_xscale("log")
    ax.set_xlim(lo, hi * 1.25)
    ax.set_ylim(0, n)
    ax.minorticks_off()
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    ticks = [10.0 ** k for k in range(math.ceil(math.log10(lo)), round(math.log10(hi)) + 1)]
    second = ticks.index(1000.0) if 1000.0 in ticks else None
    shown = {0} | ({second} if second is not None else set())
    if second is None or len(ticks) - 1 - second > 1:
        shown.add(len(ticks) - 1)
    ax.set_xticks(ticks)
    ax.set_xticklabels([(f"{t / 1000:g} s" if t >= 1000 else f"{t:g} ms") if k in shown else ""
                        for k, t in enumerate(ticks)])
    ax.tick_params(axis="x", pad=1.5)
    ax.set_xlabel("one conversion\n(log scale)", labelpad=1.5, linespacing=1.05)
    style.quiet(ax)
    for k, r in enumerate(rows):
        yc = n - k - 0.5
        ax.plot([r["median_ms"], r["slowest_ms"]], [yc, yc], color=style.INK, linewidth=style.LINE, zorder=3,
                solid_capstyle="butt")
        ax.plot([r["median_ms"]], [yc], marker="o", markersize=2.8, color=style.INK, linestyle="none", zorder=4)
        ax.plot([r["p99_ms"]] * 2, [yc - 0.2, yc + 0.2], color=style.INK, linewidth=0.9, zorder=4,
                solid_capstyle="butt")
        ax.plot([r["slowest_ms"]] * 2, [yc - 0.28, yc + 0.28], color=style.INK, linewidth=1.4, zorder=4,
                solid_capstyle="butt")


def _names(fig, left: float, bottom: float, height: float, names) -> None:
    ax = blank(fig, left, bottom, LABELS, height, xlim=(0, LABELS), ylim=(0, len(names)))
    for k, name in enumerate(names):
        _text(ax, LABELS - 0.05, len(names) - k - 0.5, name, "tick", style.INK, ha="right")


def build(fig, src: Sources, top: float, left: float, right: float, rows) -> float:
    """Panel a's heading: building a graph, once for each organism, and releasing it (IDTrack's versions list the
    graphs released with them, which a user fetches rather than builds). The title's words are chosen from the
    times: the organisms whose first build takes an hour or more are named, and the rest take "under an hour". The
    note says which bar is which build. Returns the height under it."""
    long_ = [r["organism"] for r in rows if r["first"] >= 1.0]
    if long_ and len(long_) < len(rows):
        named = " and ".join(long_) if len(long_) <= 2 else ", ".join(long_[:-1]) + " and " + long_[-1]
        title = f"a graph is built once and released: hours for {named}, under an hour for the others"
    else:
        title = "a graph is built once for each organism and released"
    return _heading(fig, "a", title, left, right, top,
                    "black, the first build, from Ensembl’s tables on disk; grey, a build with the derived "
                    "tables stored")


def use(fig, src: Sources, top: float, left: float, right: float, rows) -> float:
    """Panel b's heading: loading a graph and asking it. The title's words are chosen from the slowest load and the
    largest 99th percentile of one conversion: "seconds" for a load under a minute, "milliseconds" where the 99th
    percentile lies under a second (else "minutes", "seconds"), and the slowest conversion "over a second" where
    one takes a second or more, else "under a second". The note keys the three marks of one conversion."""
    if rows:
        load = "seconds" if max(r["load_s"] for r in rows) < 60 else "minutes"
        one = "milliseconds" if max(r["p99_ms"] for r in rows) < 1000 else "seconds"
        slowest = max(r["slowest_ms"] for r in rows)
        slow = "over a second" if slowest >= 1000 else "under a second"
        title = f"a graph loads in {load} and answers in {one}, the slowest {slow}"
    else:
        title = "loading a graph and asking it"
    return _heading(fig, "b", title, left, right, top,
                    "one conversion: dot, the median; tick, the 99th percentile; cap, the slowest")


def organisms_band(fig, src: Sources, top: float, bottom: float) -> None:
    """Panels a and b side by side on one set of rows, one per organism, the longest first build at the top."""
    mid = 2.6
    try:
        rows = _organisms(src.data)
    except sources.Awaited as e:
        build(fig, src, top, LEFT, mid - 0.08, [{"first": 0.0}])
        use(fig, src, top, mid, RIGHT, [])
        framed(fig, LEFT + LABELS, bottom + 0.3, RIGHT - LEFT - LABELS, top - bottom - 1.0, e.what)
        return
    ya = build(fig, src, top, LEFT, mid - 0.08, rows)
    yb = use(fig, src, top, mid, RIGHT, rows)
    y = min(ya, yb) - 0.07
    axis_room = 0.4
    height = y - bottom - axis_room
    names = [r["organism"] for r in rows]
    _names(fig, LEFT, bottom + axis_room, height, names)
    x, gap = LEFT + LABELS, 0.14
    width = (mid - 0.14 - x - 2 * gap) / 3
    hours = max(r["first"] for r in rows)
    _bars(fig, x, bottom + axis_room, width, height, [r["first"] for r in rows], _ceiling(hours), _ticks(hours),
          "build\n(hours)", thin=[r["stored"] for r in rows])
    gb = max(r["first_gb"] for r in rows)
    _bars(fig, x + width + gap, bottom + axis_room, width, height, [r["first_gb"] for r in rows], _ceiling(gb),
          _ticks(gb), "peak memory\n(GB)", thin=[r["stored_gb"] for r in rows])
    mb = max(r["file_mb"] for r in rows)
    _bars(fig, x + 2 * (width + gap), bottom + axis_room, width, height, [r["file_mb"] for r in rows], _ceiling(mb),
          _ticks(mb), "graph file\n(MB)")
    x = mid + INDENT
    width = (RIGHT - 0.1 - x - 2 * gap) / 3
    s = max(r["load_s"] for r in rows)
    _bars(fig, x, bottom + axis_room, width, height, [r["load_s"] for r in rows], _ceiling(s), _ticks(s),
          "load\n(seconds)")
    gb = max(r["resident_gb"] for r in rows)
    _bars(fig, x + width + gap, bottom + axis_room, width, height, [r["resident_gb"] for r in rows], _ceiling(gb),
          _ticks(gb), "memory after\nthe load (GB)")
    _spread(fig, x + 2 * (width + gap) + 0.04, bottom + axis_room, width - 0.04, height, rows)


def _step(top: float) -> float:
    """A round step of ticks for an axis from zero to about `top`: 1, 2 or 5 times a power of ten, three to five
    ticks."""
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
    return math.ceil(top / step - 1e-9) * step


# ---- c: one call on a whole gene list --------------------------------------------------------------------------


def _calls(src: Sources) -> dict[str, list[tuple[str, int, int, int, float]]]:
    """{way: [(organism, older release, newer release, strings, seconds), ...]} of the recount experiment's
    conversions of a pair's gene list, each pair once (the costs table repeats a pair for every library of its
    organism, with the same seconds)."""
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
    return {way: sorted(v) for way, v in out.items()}


def _relabel(src: Sources) -> tuple[str, int, int, int, float] | None:
    """The conversion whose seconds the paper's text states (`RELABEL`): its way of `WAYS`, its two releases, the
    strings of its list and its seconds, read from the key's own declaration (the library and the prefix of the step
    it names in the costs table) and its raw number; None where the key is not registered (its table awaited)."""
    seconds = src.raw(RELABEL)
    if seconds is None:
        return None
    where = next(d for d in numbers.declarations() if d.key == RELABEL).path["where"]
    prefix = where["what"]["prefix"].replace("{label}", sources.LABEL)
    steps = {r["what"] for r in src.table(COSTS, kind="convert", library=where["library"])
             if r["what"].startswith(prefix)}
    m = re.fullmatch(rf"(idtrack(?:_strict|_symbol)?)_{re.escape(sources.LABEL)}_(\d+)_(\d+)_(\d+)_genes",
                     next(iter(steps))) if len(steps) == 1 else None
    if not m:
        raise ValueError(f"{RELABEL}: its step {prefix!r} names no one conversion of a pair of releases")
    return m.group(1), int(m.group(2)), int(m.group(3)), int(m.group(4)), float(seconds)


def call(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Panel c: three small multiples on one axis of seconds, one per way of converting (`WAYS`), each a point per
    pair of releases at the strings of its list (filled: the list's release given), human in black and mouse in
    grey; in the middle one a call on a whole list with no release given (open), with its seconds, and a ring
    around the pair whose seconds the paper's text states (`RELABEL`), with its releases and seconds. The title's
    word is chosen from the seconds: "seconds" where every call ends within a minute, "a few minutes" within five,
    else "minutes"."""
    try:
        calls = _calls(src)
        undated = src.table(UNDATED, cores="1")
    except sources.Awaited as e:
        _heading(fig, "c", "IDTrack on a whole gene list", left, right, top)
        framed(fig, left + 0.3, bottom + 0.3, right - left - 0.4, top - bottom - 0.9, e.what)
        return
    if len(undated) != 1:
        raise ValueError(f"{UNDATED}: {len(undated)} rows of one core")
    undated = undated[0]
    longest = max(s for v in calls.values() for *_, s in v)
    word = "seconds" if longest <= 60 else "a few minutes" if longest <= 300 else "minutes"
    y = _heading(fig, "c", f"IDTrack converts a whole gene list in {word} on one core, by gene ID or by name",
                 left, right, top, src.words(
                     "filled, a list converted from its own release; open, {cost.strings} gene IDs given no "
                     "release, against {cost.releases} releases",
                     bare="filled, a list converted from its own release; open, a list given no release"))
    slowest = max(longest, float(undated["seconds"]))
    seconds_top = slowest * 1.08  # the axis ends just over the slowest call, its ticks at round seconds under it
    strings = [n for v in calls.values() for *_, n, _ in v] + [int(undated["strings"])]
    lo, hi = min(strings) / 1000, max(strings) / 1000
    pad = (hi - lo) * 0.12
    axis_left, gap = left + 0.46, 0.1
    width = (right - axis_left - 2 * gap) / 3
    foot = bottom + 0.33
    height = y - 0.32 - foot
    named = _relabel(src)
    for k, (way, words) in enumerate(WAYS):
        ax = place(fig, axis_left + k * (width + gap), foot, width, height)
        ax.set_xlim(lo - pad, hi + pad)
        ax.set_ylim(0, seconds_top)
        style.quiet(ax)
        ax.tick_params(pad=1.5)
        ax.set_yticks([t for t in _ticks(slowest) if t <= seconds_top])
        if k:
            ax.tick_params(axis="y", labelleft=False)
        else:
            ax.set_ylabel("seconds", labelpad=1.5)
        ax.set_xticks([t for t in (50, 60, 70, 80) if lo - pad <= t <= hi + pad])
        if k == 1:
            ax.set_xlabel("strings in the list (thousands)", labelpad=1.5)
        ax.annotate(words.replace(", ", ",\n", 1), (0.5, 1.0), xycoords="axes fraction", xytext=(0, 3),
                    textcoords="offset points", ha="center", va="bottom", fontsize=style.SIZE["small"],
                    color=style.INK, annotation_clip=False, linespacing=1.05)
        for organism, _, _, n, s in calls[way]:
            ax.plot([n / 1000], [s], marker=style.MARKS["idtrack"], markersize=2.6, linestyle="none",
                    markerfacecolor=style.INK if organism == "human" else style.MUTED, markeredgewidth=0,
                    zorder=4, clip_on=False)
        if way == "idtrack":
            x0, y0 = int(undated["strings"]) / 1000, float(undated["seconds"])
            D.mark(ax, x0, y0, "idtrack", False, 4.2, z=6)
            ax.annotate(src.words("no release:\n{cost.seconds} s", bare="no release\ngiven"), (x0, y0),
                        xytext=(0, -6), textcoords="offset points", ha="center", va="top",
                        fontsize=style.SIZE["small"], color=style.SECONDARY, linespacing=1.05)
        if named and named[0] == way:
            found = [(n / 1000, s) for _, r1, r2, n, s in calls[way] if (r1, r2, n) == named[1:4]]
            if len(found) != 1 or abs(found[0][1] - named[4]) > 1e-6:
                raise ValueError(f"{RELABEL}: its conversion is not one point of the panel")
            x0, y0 = found[0]
            ax.plot([x0], [y0], marker="o", markersize=5.4, linestyle="none", markerfacecolor="none",
                    markeredgecolor=style.INK, markeredgewidth=0.6, zorder=5, clip_on=False)
            ax.annotate(src.words(f"release {named[1]} to {named[2]}:\n{{{RELABEL}}} s"), (x0, y0),
                        xytext=(0.5, 0.7), textcoords="axes fraction", ha="center", va="bottom",
                        fontsize=style.SIZE["small"], color=style.SECONDARY, linespacing=1.05,
                        annotation_clip=False,
                        arrowprops={"arrowstyle": "-", "color": style.SECONDARY, "linewidth": 0.4,
                                    "shrinkA": 1.0, "shrinkB": 3.2})
        if k == 0:
            for organism in ("human", "mouse"):
                points = [(n / 1000, s) for o, _, _, n, s in calls[way] if o == organism]
                if points:
                    x0 = min(p[0] for p in points)
                    y0 = max(p[1] for p in points)
                    _text(ax, x0, y0 + seconds_top * 0.07, organism, "small", style.SECONDARY, ha="left",
                          va="bottom")


# ---- d: a list converted over a range of releases -----------------------------------------------------------------


def range_(fig, src: Sources, top: float, bottom: float, left: float, right: float) -> None:
    """Panel d: the seconds of one call on one batch tried at ranges of releases of growing width, and its peak
    memory, from IDTrack's table. The title's words are chosen from the table: "more time" where the time rises
    with every wider range, and "no more memory" where the largest and smallest peaks lie within a tenth of each
    other."""
    try:
        rows = _range(src.data)
        items = _range_items(src.data)
    except sources.Awaited as e:
        _heading(fig, "d", "a call over a range of releases", left, right, top)
        framed(fig, left + 0.3, bottom + 0.3, right - left - 0.4, top - bottom - 0.9,
               e.what.replace(" of ", "\nof ", 1))
        return
    rows = sorted(rows, key=lambda r: r["releases"])
    grows = all(b["seconds"] > a["seconds"] for a, b in zip(rows, rows[1:]))
    flat = max(r["gb"] for r in rows) <= 1.1 * min(r["gb"] for r in rows)
    title = ("over a wider range of releases, a call takes " +
             ("more time and no more memory" if grows and flat else
              "more time" if grows else "the time drawn"))
    y = _heading(fig, "d", title, left, right, top,
                 f"{items} human identifiers, each tried\nat every release of a range that\nends at the latest")
    foot = bottom + 0.33
    height = y - 0.12 - foot
    axis_left, gap = left + 0.46, 0.44
    width = (right - axis_left - gap) / 2
    widest = max(r["releases"] for r in rows)
    for k, (key, label, top_value) in enumerate((("seconds", "seconds", max(r["seconds"] for r in rows)),
                                                 ("gb", "peak memory (GB)", max(r["gb"] for r in rows)))):
        ax = place(fig, axis_left + k * (width + gap), foot, width, height)
        ax.set_xlim(0, widest * 1.06)
        ax.set_ylim(0, _ceiling(top_value * (1.0 if key == "seconds" else 1.6)))
        style.quiet(ax)
        ax.tick_params(pad=1.5)
        ax.set_yticks(_ticks(ax.get_ylim()[1]))
        ax.set_xticks([1, 25, 50] if widest == 50 else [1, widest])
        ax.set_ylabel(label, labelpad=1.5)
        D.series(ax, [r["releases"] for r in rows], [r[key] for r in rows], "idtrack", True, size=3.0)
    w, h = fig.get_size_inches()
    fig.text((axis_left + width + gap / 2) / w, (foot - 0.15) / h, "releases in the range",
             fontsize=style.SIZE[style.AXIS_TITLE], color=style.SECONDARY, ha="center", va="top")


@style.printed
def draw(repository: Path, data: Path | None = None):
    """The figure, its panels placed by hand (inches from the sheet's lower left corner): a and b across the sheet
    on one set of rows, c and d under them."""
    src = Sources(repository, data)
    fig = style.figure(HEIGHT)
    fig.canvas.draw()  # a renderer, for the widths of words
    top = HEIGHT - 0.06
    split = 2.6                        # the top of panels c and d
    organisms_band(fig, src, top=top, bottom=split + 0.14)
    call(fig, src, top=split, bottom=0.05, left=LEFT, right=3.14)
    range_(fig, src, top=split, bottom=0.05, left=3.3, right=RIGHT - 0.07)
    return fig
