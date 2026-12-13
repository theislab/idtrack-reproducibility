"""The visual vocabulary of the paper's figures (docs/paper.md, "The vocabulary"). Things are objects and
histories are ribbons.

The release axis is the web app's (idtrack-web `web/DESIGN.md`, "The figure grammar"), set for print: time runs left
to right, every release shown is one column of the same width (`Releases`), a stretch of releases left out is a
break (two slanted strokes) on the axis and on every thread that crosses it, and a change of genome assembly is a
dashed hairline with the assembly's name over it. Under the axis's rule each release stands as a small volume, the
volumes of one year in one grey (`release_axis`): the shelf of an illustration (`shelf`), in small.

The objects, each drawn by one function on a blank axis whose units are inches (`figures.blank`):

| object | what it is | drawn by |
| --- | --- | --- |
| a page | a gene list, with its rows, as a person or a pipeline wrote it | `page`; its rows joined to another page's: `join` |
| a stamp | the release a list is dated to | `stamp` |
| a volume, the shelf | one Ensembl release; the releases in a row, with their years and the plate between two genome assemblies | `volume`, `shelf` |
| the open record | an answer: the gene at the release asked, with what the answer rests on | `open_volume` |
| a lane | one gene id through the releases | `lane` |
| a ribbon | the path a reading follows on the lanes, in the hue of what carries it (`style.RESTS`) | `ribbon`, `bend`, `hop`, `answer`, `numeral`, `carried_key` |
| a gene model | a gene's exons on its span, to scale | `gene_model` |
| a molecule | one molecule counted on a gene (a pile of them: `molecules`) | `molecules` |
| a statement | one of the four kinds of statement an answer can rest on | `statement`, `tie` |
| a verdict | what a route makes of a case: right, lost, on another gene | `verdict` |
| a ground | the tint of a hue under the thing its event happened to, with the words that say the same | `tinted` |
| the dating strip | a list's identifiers that each release does not hold, hung under the shelf | `dating_strip` |

An identifier of the context is a thread: a line in ink at one of three weights (`style.THREAD`), with hue at its
knots; the path a picture follows is a ribbon on its lane, and the ribbon takes the hue. Each kind of step has its
own glyph in the hue of its meaning (`style`):

| glyph | what happens | hue |
| --- | --- | --- |
| an open ring | the identifier asked, at the release it is read at | ink |
| a tick across the thread | a new version | history |
| a tick across the curve from one thread to the next | a replacement | history |
| a disc where a thread forks | a split: the identifier meets other genes | event |
| a disc where threads join | a merge: the identifier meets another gene | event |
| a bar across the thread's end | a retirement: the identifier leaves Ensembl | history |
| a dashed curve between open squares with a dot, the name it passes through beside it | a link inferred through another database's identifier or a name | external |
| an open diamond on the thread | a change of genome assembly | handoff |
| an arrow from one thread to another, carrying a name | a name passes from one gene to another | event |
| a filled square | the answer (in the external hue where it is another database's identifier) | ink or external |
| a dashed open square | no identifier to answer with | ink |

Every glyph is drawn in points around a point of the axis's data (`knot`), so that it keeps its shape on any axis,
and each can also be drawn small on its own as the label of a row or a column (`glyph`). The steps that join
threads (`replacement`, `split`, `merge`, `inferred`, `swap`) draw their curves in data units between columns.

The forms a panel may take, each with its function (docs/paper.md, "The forms of a panel"):

| form | what it shows | drawn by |
| --- | --- | --- |
| a heading | the panel's letter, its bold title that states the finding with its number, a grey note under it | `heading`, `words`, `note` |
| rows | routes or things as rows: a bar from zero on a pale track, filled by what its answers rest on (or a mark on an axis marked as not from zero), an answer on another gene as a thin orange bar under it, values in aligned columns, the statements a route reads before its label | `rows`, `Row`, `fills` |
| the ground | a panel whose x is time: the release axis as a shelf with its years and assemblies, and on it marks, ranges, tallies and profiles | `ground`, `pile`, `span`, `tally` |
| a series | a route's values along an axis, its mark at every point, labelled at its end | `series`, `direct_labels` |
| the join column | the rows of two pages joined: met, lost, on another gene | `join` |
| the dating strip | a list dating itself: one bar per release, a ring where nothing is missing | `dating_strip` |
| the verdict matrix | routes by cases, one verdict each | `verdict` |
| a drawing | the objects above and the glyphs, drawn in the same code and returning as labels | `glyph`, `sheet`, `when`, `statement` |
| an awaited panel | the frame, the axes and the title of a panel whose table does not exist yet | `awaiting` |
"""
from __future__ import annotations

import re
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field

from matplotlib.lines import Line2D
from matplotlib.patches import BoxStyle, Circle, FancyBboxPatch, PathPatch, Polygon, Rectangle
from matplotlib.path import Path
from matplotlib.textpath import TextToPath
from matplotlib.transforms import Affine2D, ScaledTranslation

from idtrack_reproducibility.paper import values as V
from idtrack_reproducibility.paper.figures import style

__all__ = ["GLYPHS", "KNOT", "NOT_JUDGED", "Pair", "Releases", "Row", "STATEMENTS", "UNITS", "VERDICTS", "answer",
           "apart", "assembly_change", "break_mark", "listing", "measure", "paired", "slope", "text_width", "tied",
           "units", "verdicts", "wrap",
           "awaiting", "bend", "carried_key", "dating_strip", "direct_labels", "entry", "fills", "gene_model",
           "glyph", "ground", "heading", "hop", "inferred", "ink", "join", "knot", "lane", "mark", "merge",
           "molecules", "note", "numeral", "open_volume", "page", "percent", "pile", "release_axis",
           "release_context", "replacement", "retirement", "ribbon", "rows", "rule", "series", "sheet", "shelf",
           "span", "split", "stamp", "statement", "swap", "tally", "thread", "tie", "tinted", "verdict", "version",
           "volume", "when", "words"]

KNOT = 5.0
"""The height of a knot on a thread (pt)."""
SPINE = 4.6
"""The height (pt) of a volume of the shelf under the release axis: each release shown is one."""
YEAR_ROOM = 16.0
"""The least distance (pt) between the centres of two years under the release axis; a year that would stand
closer to the one before it is left out (the next year shown says where time has got to)."""
GLYPHS = {
    "read": ("the identifier asked", "ink"),
    "version": ("a new version", "history"),
    "replacement": ("a replacement", "history"),
    "split": ("a split: other genes", "event"),
    "merge": ("a merge: another gene", "event"),
    "retirement": ("a retirement", "history"),
    "inferred": ("an inferred link", "external"),
    "assembly": ("a change of genome assembly", "handoff"),
    "swap": ("a name passed to another gene", "event"),
    "answer": ("the answer", "ink"),
    "answer_external": ("the answer in another database", "external"),
    "none": ("no answer", "ink"),
}
"""Every glyph: its name in words and the meaning of its hue (`style.HUES`, or ink)."""


def _hue(kind: str) -> str:
    meaning = GLYPHS[kind][1]
    return style.INK if meaning == "ink" else style.HUES[meaning]


def _points(ax, x: float, y: float):
    """A transform in points whose origin is the data point (x, y) of `ax`."""
    return Affine2D().scale(1 / 72) + ax.figure.dpi_scale_trans + ScaledTranslation(x, y, ax.transData)


def _line(ax, xs, ys, transform, color, lw, z=4, dashes=None, cap="butt"):
    line = Line2D(xs, ys, transform=transform, color=color, linewidth=lw, zorder=z, clip_on=False,
                  solid_capstyle=cap, dash_capstyle=cap)
    if dashes:
        line.set_dashes(dashes)
    ax.add_line(line)


# ---- the release axis -------------------------------------------------------------------------------------------


@dataclass
class Releases:
    """The release axis's scale: each release shown is one column (x one apart); where releases are left out between
    two shown ones the axis breaks, and the next column stands `gap` columns further."""

    shown: Sequence[int]
    gap: float = 0.9

    def __post_init__(self) -> None:
        self.shown = sorted(set(int(r) for r in self.shown))
        if not self.shown:
            raise ValueError("no release to show")
        self._x: dict[int, float] = {}
        self.breaks: list[float] = []
        x = 0.0
        for i, r in enumerate(self.shown):
            if i and r - self.shown[i - 1] > 1:
                self.breaks.append(x + (1 + self.gap) / 2)
                x += 1 + self.gap
            elif i:
                x += 1
            self._x[r] = x

    def x(self, release: int) -> float:
        """The column of a release shown."""
        if release not in self._x:
            raise ValueError(f"release {release} is not shown on this axis")
        return self._x[release]

    def between(self, release: int) -> float:
        """Where a step that takes effect at `release` is drawn: between the column before it and its own (half a
        column before it where the release before it is not shown)."""
        before = release - 1
        return (self.x(before) + self.x(release)) / 2 if before in self._x else self.x(release) - 0.5

    @property
    def span(self) -> tuple[float, float]:
        """The axis's extent in data units (half a column beyond the first and the last release)."""
        return self.x(self.shown[0]) - 0.5, self.x(self.shown[-1]) + 0.5

    def breaks_within(self, x0: float, x1: float) -> list[float]:
        return [b for b in self.breaks if x0 < b < x1]


def break_mark(ax, x: float, y: float, color: str = style.SECONDARY, lw: float = style.LINE, *,
               rise: float | None = None) -> None:
    """The break of an axis or a line at (x, y): two slanted strokes across it, where a stretch of releases is left
    out or a value of zero stands apart from the first tick. Measured in points about (x, y) on any axis (each stroke
    2.2 pt up and down, 2.2 pt apart); with `rise`, on an axis whose units are inches, each stroke `rise` inches up
    and down, 0.024 inches apart."""
    if rise is None:
        t = _points(ax, x, y)
        for dx in (-1.1, 1.1):
            _line(ax, [dx - 1.0, dx + 1.0], [-2.2, 2.2], t, color, lw, z=6)
        return
    for dx in (-0.012, 0.012):
        ax.plot([x + dx - 0.012, x + dx + 0.012], [y - rise, y + rise], color=color, linewidth=lw, zorder=6,
                solid_capstyle="butt")


_break_mark = break_mark
"""The same function under the name the earlier figures call."""


def text_width(text) -> float:
    """The width in inches of a drawn text (a text artist of a figure), as the raster renderer sets it."""
    fig = text.figure
    return text.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi


def measure(fig, text: str, size: str | float, bold: bool = False, vector: bool = False) -> float:
    """The width in inches of one line of `text` set on `fig` at `size` (a key of `style.SIZE`, or points): the
    width the raster renderer gives (what the PNG sets), or with `vector` the larger of it and the font's own advance
    (what the PDF sets)."""
    t = fig.text(0, 0, text, fontsize=style.SIZE[size] if isinstance(size, str) else size,
                 fontweight="bold" if bold else "normal")
    wide = t.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi
    font = t.get_fontproperties()
    t.remove()
    if vector:
        wide = max(wide, TextToPath().get_text_width_height_descent(text, font, ismath=False)[0] / 72)
    return wide


def wrap(fig, text: str, width: float, size: str | float, bold: bool = False, vector: bool = False) -> str:
    """`text` broken into lines no wider than `width` inches as `measure` measures them, greedily at spaces; a line
    break already in `text` is kept, and a word wider than `width` stands on a line of its own."""
    out = []
    for paragraph in text.split("\n"):
        line = ""
        for word in paragraph.split(" "):
            trial = f"{line} {word}" if line else word
            if line and measure(fig, trial, size, bold, vector) > width:
                out.append(line)
                line = word
            else:
                line = trial
        out.append(line)
    return "\n".join(out)


def tied(ax, x: float, y: float, width: float, height: float, color: str = style.INK, z: float = 4,
         fill_z: float | None = None) -> None:
    """The mark of a tie, an answer that names the right gene beside another: a box from (x, y), `width` by
    `height`, open with a thin edge in `color` and its lower left half filled in it. A unit of a unit chart, a bar
    of ties or a verdict on a case; the box at `z`, its filled half at `fill_z` (`z` where not given)."""
    ax.add_patch(Rectangle((x, y), width, height, facecolor=style.PAPER, edgecolor=color, linewidth=0.5, zorder=z))
    ax.add_patch(Polygon([(x, y), (x + width, y), (x, y + height)], closed=True, facecolor=color,
                         edgecolor="none", zorder=z if fill_z is None else fill_z))


def release_axis(ax, scale: Releases, y: float, years: Mapping[int, int] | None = None,
                 assemblies: Iterable[tuple[int, str]] = (), top: float | None = None, labels: str = "all",
                 marked: Mapping[int, str] | None = None) -> None:
    """The release axis at height `y`, drawn as a shelf: a rule and under it one small volume per release, the
    volumes of one year in one grey (`style.SPINES`, alternating with the years); the release under it (`labels`:
    "all", "fives" for every fifth, "ends" for the first and last and every tenth, "none"), the year under the
    first release shown of each year (`years`: release to year) where it keeps `YEAR_ROOM` from the year before
    it, a break where releases are left out, and for each (release, name) of `assemblies` a dashed hairline from
    the axis up to `top` at the step into that release, with the assembly's name over it and the glyph of a change
    of assembly (an open diamond in its hue) on the axis. `marked` draws a volume out of the shelf: "dated" in ink
    (the release a list is dated to), "stated" open (the release its deposit states)."""
    x0, x1 = scale.span
    cuts = [x0] + [c for b in scale.breaks for c in (b - 0.28, b + 0.28)] + [x1]
    for a, b in zip(cuts[0::2], cuts[1::2]):
        ax.plot([a, b], [y, y], color=style.SECONDARY, linewidth=style.LINE, solid_capstyle="butt", zorder=3,
                clip_on=False)
    for b in scale.breaks:
        _break_mark(ax, b, y, style.SECONDARY)
    seen_years: set[int] = set()
    last_year_at = -1e9
    points_per_unit = (ax.transData.transform((1, 0))[0] - ax.transData.transform((0, 0))[0]) * 72 / ax.figure.dpi
    order = sorted(set((years or {}).values()))
    for r in scale.shown:
        x = scale.x(r)
        year = (years or {}).get(r)
        # the shelf: each release a volume under the rule, the volumes of one year in one grey
        fill = style.SPINES[order.index(year) % 2] if year is not None else style.SPINES[0]
        w = 0.84 * points_per_unit
        ax.add_patch(Rectangle((-w / 2, -SPINE), w, SPINE - 0.25, transform=_points(ax, x, y), facecolor=fill,
                               edgecolor="none", zorder=2, clip_on=False))
        how = (marked or {}).get(r)
        if how:
            ax.add_patch(Rectangle((-w / 2, -SPINE - 1.2), w, SPINE + 2.4, transform=_points(ax, x, y), zorder=4,
                                   clip_on=False, facecolor=style.INK if how == "dated" else style.PAPER,
                                   edgecolor=style.INK, linewidth=0.6))
        if labels == "all" or (labels == "fives" and r % 5 == 0) or \
                (labels == "ends" and (r in (scale.shown[0], scale.shown[-1]) or r % 10 == 0)):
            ax.annotate(str(r), (x, y), xytext=(0, -SPINE - 1.6), textcoords="offset points", ha="center", va="top",
                        fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
        # a year under the first release of that year shown, where it keeps clear of the year before it
        if year is not None and year not in seen_years:
            seen_years.add(year)
            if (x - last_year_at) * points_per_unit >= YEAR_ROOM and labels != "none":
                last_year_at = x
                ax.annotate(str(year), (x, y), xytext=(0, -SPINE - 7.8), textcoords="offset points", ha="center",
                            va="top", fontsize=style.SIZE["small"], color=style.MUTED, annotation_clip=False)
    for release, name in assemblies:
        x = scale.between(release)
        y_top = top if top is not None else y + 1
        _line(ax, [x, x], [y, y_top], ax.transData, style.MUTED, style.LINE, z=1, dashes=(2.0, 1.6))
        knot(ax, "assembly", x, y, size=4.2)
        ax.annotate(name, (x, y_top), xytext=(1.5, 1.2), textcoords="offset points", ha="left", va="bottom",
                    fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)


# ---- threads and knots ------------------------------------------------------------------------------------------


def ink(weight: str) -> str:
    """The ink of a thread of a weight: the secondary grey for a thread of the context, else ink."""
    return style.SECONDARY if weight == "context" else style.INK


def thread(ax, scale: Releases, start: float, end: float, y: float, weight: str = "path", label: str | None = None,
           color: str | None = None, x_is_column: bool = False) -> tuple[float, float]:
    """An identifier's thread at height `y` from release `start` to release `end` (or from column to column with
    `x_is_column`), broken where the axis breaks, with `label` (the identifier) at its left end; its ink is that of
    its weight (`ink`) unless `color` is given. Returns its ends."""
    x0, x1 = (start, end) if x_is_column else (scale.x(int(start)), scale.x(int(end)))
    lw = style.THREAD[weight]
    color = color or ink(weight)
    cuts = [x0] + [c for b in scale.breaks_within(x0, x1) for c in (b - 0.28, b + 0.28)] + [x1]
    for a, b in zip(cuts[0::2], cuts[1::2]):
        ax.plot([a, b], [y, y], color=color, linewidth=lw, solid_capstyle="butt", zorder=2, clip_on=False)
    for b in scale.breaks_within(x0, x1):
        _break_mark(ax, b, y, color)
    if label:
        ax.annotate(label, (x0, y), xytext=(-5.5, 0), textcoords="offset points", ha="right", va="center",
                    fontsize=style.SIZE["tick"], color=style.INK, annotation_clip=False)
    return x0, x1


def knot(ax, kind: str, x: float, y: float, size: float = KNOT, z: int = 5) -> None:
    """The knot of `kind` (`GLYPHS`) centred on the data point (x, y), `size` points tall."""
    if kind not in GLYPHS:
        raise ValueError(f"no glyph {kind!r}")
    t = _points(ax, x, y)
    s = size
    hue = _hue(kind)
    edge = 0.75
    if kind == "read":
        ax.add_patch(Circle((0, 0), 0.4 * s, transform=t, facecolor=style.PAPER, edgecolor=hue, linewidth=edge,
                            zorder=z, clip_on=False))
    elif kind in ("version", "replacement"):
        _line(ax, [0, 0], [-0.55 * s, 0.55 * s], t, hue, 1.0, z=z)
    elif kind in ("split", "merge"):
        ax.add_patch(Circle((0, 0), 0.36 * s, transform=t, facecolor=hue, edgecolor="none", zorder=z, clip_on=False))
    elif kind == "retirement":
        _line(ax, [0, 0], [-0.6 * s, 0.6 * s], t, hue, 1.3, z=z)
    elif kind == "inferred":
        h = 0.34 * s
        ax.add_patch(Rectangle((-h, -h), 2 * h, 2 * h, transform=t, facecolor=style.PAPER, edgecolor=hue,
                               linewidth=edge, zorder=z, clip_on=False))
        ax.add_patch(Circle((0, 0), 0.09 * s, transform=t, facecolor=hue, edgecolor="none", zorder=z + 1,
                            clip_on=False))
    elif kind == "assembly":
        h = 0.55 * s
        ax.add_patch(Polygon([(0, h), (h, 0), (0, -h), (-h, 0)], closed=True, transform=t, facecolor=style.PAPER,
                             edgecolor=hue, linewidth=edge, zorder=z, clip_on=False, joinstyle="miter"))
        _line(ax, [0, 0], [-0.3 * s, 0.3 * s], t, style.INK, 0.6, z=z + 1)
    elif kind == "swap":
        _arrow_head(ax, t, 0.0, 0.0, -90, hue, 0.5 * s, z)
    elif kind in ("answer", "answer_external"):
        h = 0.36 * s
        ax.add_patch(Rectangle((-h, -h), 2 * h, 2 * h, transform=t, facecolor=hue, edgecolor="none", zorder=z,
                               clip_on=False))
    elif kind == "none":
        h = 0.36 * s
        box = Rectangle((-h, -h), 2 * h, 2 * h, transform=t, facecolor=style.PAPER, edgecolor=hue, linewidth=0.6,
                        zorder=z, clip_on=False, linestyle=(0, (1.2, 0.9)))
        ax.add_patch(box)


def _arrow_head(ax, t, x: float, y: float, angle: float, color: str, size: float, z: int) -> None:
    """A filled arrow head with its tip at (x, y) of transform `t` (points), pointing at `angle` degrees."""
    head = Polygon([(0, 0), (-size, 0.45 * size), (-0.75 * size, 0), (-size, -0.45 * size)], closed=True,
                   facecolor=color, edgecolor="none", zorder=z, clip_on=False,
                   transform=Affine2D().rotate_deg(angle).translate(x, y) + t)
    ax.add_patch(head)


def _curve(ax, x0, y0, x1, y1, color: str = style.INK, lw: float = style.THREAD["path"], dashes=None, z=2) -> Path:
    """An S-curve in data units from (x0, y0) to (x1, y1), level at both ends."""
    xm = (x0 + x1) / 2
    path = Path([(x0, y0), (xm, y0), (xm, y1), (x1, y1)], [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4])
    patch = PathPatch(path, facecolor="none", edgecolor=color, linewidth=lw, zorder=z, clip_on=False,
                      capstyle="butt")
    if dashes:
        patch.set_linestyle((0, dashes))
    ax.add_patch(patch)
    return path


# ---- the steps on a thread --------------------------------------------------------------------------------------


def version(ax, scale: Releases, release: int, y: float, label: str | None = None) -> float:
    """A new version taking effect at `release`: a tick across the thread, its version (`.3`) over it."""
    x = scale.between(release)
    knot(ax, "version", x, y)
    if label:
        ax.annotate(label, (x, y), xytext=(0, 3.4), textcoords="offset points", ha="center", va="bottom",
                    fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
    return x


def replacement(ax, scale: Releases, release: int, y_from: float, y_to: float,
                weight: str = "path") -> tuple[float, float]:
    """A replacement at `release`: the thread of the old identifier ends at the release before and a curve carries it
    to the new identifier's thread at `release`, with a tick across the curve's middle."""
    x0, x1 = scale.between(release) - 0.5, scale.between(release) + 0.5
    _curve(ax, x0, y_from, x1, y_to, color=ink(weight), lw=style.THREAD[weight])
    knot(ax, "replacement", (x0 + x1) / 2, (y_from + y_to) / 2)
    return x0, x1


def split(ax, scale: Releases, release: int, y_from: float, ys_to: Sequence[float],
          weights: Sequence[str] | None = None) -> float:
    """A split at `release`: a disc on the old thread where it forks, a curve to each new thread."""
    x = scale.between(release) - 0.25
    for i, y in enumerate(ys_to):
        w = weights[i] if weights else "path"
        if y == y_from:
            ax.plot([x, x + 0.75], [y, y], color=ink(w), linewidth=style.THREAD[w], zorder=2,
                    solid_capstyle="butt")
        else:
            _curve(ax, x, y_from, x + 0.75, y, color=ink(w), lw=style.THREAD[w])
    knot(ax, "split", x, y_from)
    return x


def merge(ax, scale: Releases, release: int, ys_from: Sequence[float], y_to: float,
          weights: Sequence[str] | None = None) -> float:
    """A merge at `release`: a curve from each old thread to a disc on the thread they join."""
    x = scale.between(release) + 0.25
    for i, y in enumerate(ys_from):
        w = weights[i] if weights else "path"
        if y == y_to:
            ax.plot([x - 0.75, x], [y, y], color=ink(w), linewidth=style.THREAD[w], zorder=2,
                    solid_capstyle="butt")
        else:
            _curve(ax, x - 0.75, y, x, y_to, color=ink(w), lw=style.THREAD[w])
    knot(ax, "merge", x, y_to)
    return x


def retirement(ax, scale: Releases, release: int, y: float) -> float:
    """A retirement at `release`: the thread ends at a bar where the identifier leaves Ensembl."""
    x = scale.between(release)
    knot(ax, "retirement", x, y)
    return x


def assembly_change(ax, scale: Releases, release: int, y: float) -> float:
    """A step into another genome assembly at `release`: an open diamond on the thread."""
    x = scale.between(release)
    knot(ax, "assembly", x, y)
    return x


def inferred(ax, x0: float, y0: float, x1: float, y1: float, through: str | None = None,
             database: str | None = None) -> None:
    """A link inferred through an external identifier or name, from the column x0 of one thread to x1 of another:
    a dashed curve between two open squares with a dot, the name passed through beside it ("through NAME"), and the
    database it belongs to over it."""
    _curve(ax, x0, y0, x1, y1, lw=style.THREAD["focus"], dashes=(2.2, 1.4))
    knot(ax, "inferred", x0, y0)
    knot(ax, "inferred", x1, y1)
    words = " ".join(w for w in (f"through {through}" if through else "", f"({database})" if database else "") if w)
    if words:
        ax.annotate(words, ((x0 + x1) / 2, max(y0, y1)), xytext=(3, 2.5), textcoords="offset points",
                    ha="left", va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY,
                    annotation_clip=False)


def swap(ax, scale: Releases, release: int, y_from: float, y_to: float, name: str) -> None:
    """The swap at `release`: the name `name` passes from the gene of one thread to the gene of another, drawn as
    an arrow from the first thread to the second carrying the name."""
    x = scale.between(release)
    span = abs(y_to - y_from)
    sign = 1 if y_to > y_from else -1
    start, end = y_from + sign * 0.08 * span, y_to - sign * 0.12 * span
    path = Path([(x - 0.35, start), (x + 0.15, start + sign * 0.35 * span), (x + 0.15, end - sign * 0.25 * span),
                 (x, end)], [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4])
    ax.add_patch(PathPatch(path, facecolor="none", edgecolor=style.EVENT, linewidth=0.9, zorder=5, clip_on=False))
    _arrow_head(ax, _points(ax, x, end), 0, 0, -90 * sign, style.EVENT, 3.2, 6)
    ax.annotate(name, (x - 0.35, start), xytext=(-2, 2 * sign), textcoords="offset points", ha="right",
                va="bottom" if sign > 0 else "top", fontsize=style.SIZE["small"], color=style.INK,
                fontweight="bold", annotation_clip=False)


# ---- a glyph on its own, as the label of a row or a column ------------------------------------------------------


def glyph(ax, kind: str, x: float, y: float, size: float = 4.6, width: float = 16.0) -> None:
    """The glyph of `kind` on its own, centred on the data point (x, y): its knot on a short stretch of thread
    `width` points long (`size` points tall), drawn as the label of a row or a column."""
    if kind not in GLYPHS:
        raise ValueError(f"no glyph {kind!r}")
    t = _points(ax, x, y)
    w = width / 2
    lw = style.THREAD["focus"]
    rise = 0.9 * size
    kw = {"color": style.INK, "lw": lw, "z": 3}
    if kind in ("read",):
        _line(ax, [0, w], [0, 0], t, **kw)
        knot(ax, kind, x, y, size)
    elif kind in ("answer", "answer_external", "none"):
        _line(ax, [-w, 0], [0, 0], t, **kw)
        knot(ax, kind, x, y, size)
    elif kind in ("version", "assembly"):
        _line(ax, [-w, w], [0, 0], t, **kw)
        knot(ax, kind, x, y, size)
    elif kind == "retirement":
        _line(ax, [-w, 0], [0, 0], t, **kw)
        knot(ax, kind, x, y, size)
    elif kind == "replacement":
        _line(ax, [-w, -0.45 * w], [rise, rise], t, **kw)
        _line(ax, [0.45 * w, w], [-rise, -rise], t, **kw)
        ax.add_patch(PathPatch(Path([(-0.45 * w, rise), (0, rise), (0, -rise), (0.45 * w, -rise)],
                                    [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4]), transform=t,
                               facecolor="none", edgecolor=style.INK, linewidth=lw, zorder=3, clip_on=False))
        knot(ax, kind, x, y, size)
    elif kind in ("split", "merge"):
        side = -1 if kind == "split" else 1
        _line(ax, [side * w, 0], [0, 0], t, **kw)
        for sgn in (1, -1):
            ax.add_patch(PathPatch(Path([(0, 0), (-side * 0.5 * w, 0), (-side * 0.5 * w, sgn * rise),
                                         (-side * w, sgn * rise)], [Path.MOVETO, Path.CURVE4, Path.CURVE4,
                                                                    Path.CURVE4]),
                                   transform=t, facecolor="none", edgecolor=style.INK, linewidth=lw, zorder=3,
                                   clip_on=False))
        knot(ax, kind, x, y, size)
    elif kind == "inferred":
        _line(ax, [-w, -0.55 * w], [rise, rise], t, **kw)
        _line(ax, [0.55 * w, w], [-rise, -rise], t, **kw)
        patch = PathPatch(Path([(-0.55 * w, rise), (0, rise), (0, -rise), (0.55 * w, -rise)],
                               [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4]), transform=t,
                          facecolor="none", edgecolor=style.INK, linewidth=lw, zorder=3, clip_on=False,
                          linestyle=(0, (1.6, 1.1)))
        ax.add_patch(patch)
        for px, py in ((-0.55 * w, rise), (0.55 * w, -rise)):
            ax.add_patch(Rectangle((px - 0.3 * size, py - 0.3 * size), 0.6 * size, 0.6 * size, transform=t,
                                   facecolor=style.PAPER, edgecolor=style.EXTERNAL, linewidth=0.7, zorder=5,
                                   clip_on=False))
            ax.add_patch(Circle((px, py), 0.08 * size, transform=t, facecolor=style.EXTERNAL, edgecolor="none",
                                zorder=6, clip_on=False))
    elif kind == "swap":
        for py in (rise, -rise):
            _line(ax, [-w, w], [py, py], t, style.SECONDARY, style.THREAD["context"], z=3)
        ax.add_patch(PathPatch(Path([(-0.35 * w, rise), (0.2 * w, rise), (0.25 * w, 0.2 * rise),
                                     (0.25 * w, -0.45 * rise)], [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4]),
                               transform=t, facecolor="none", edgecolor=style.EVENT, linewidth=0.9, zorder=5,
                               clip_on=False))
        _arrow_head(ax, t, 0.25 * w, -0.62 * rise, -90, style.EVENT, 0.62 * size, 6)


# ---- direct labels ----------------------------------------------------------------------------------------------


def apart(ys: Sequence[float], gap: float) -> list[float]:
    """Heights for labels wanted at `ys`, moved as little as they need to stand at least `gap` apart (in the same
    units), in the order of `ys`."""
    order = sorted(range(len(ys)), key=lambda i: ys[i])
    placed = [float(ys[i]) for i in order]
    for _ in range(len(placed) * 4):
        moved = False
        for k in range(1, len(placed)):
            short = gap - (placed[k] - placed[k - 1])
            if short > 1e-9:
                placed[k - 1] -= short / 2
                placed[k] += short / 2
                moved = True
        if not moved:
            break
    out = [0.0] * len(ys)
    for k, i in enumerate(order):
        out[i] = placed[k]
    return out


def direct_labels(ax, points: Sequence[tuple[float, float, str]], dx: float = 5.0, gap: float = 7.0,
                  size: float = style.SIZE["label"]) -> None:
    """Labels beside the last points of series (x, y, text), `dx` points to their right, moved apart vertically to
    `gap` points where they would touch, with a hairline to the point where a label moved."""
    if not points:
        return
    to_pt = ax.transData.transform
    ys_pt = [to_pt((x, y))[1] * 72 / ax.figure.dpi for x, y, _ in points]
    placed = apart(ys_pt, gap)
    for (x, y, text), want, got in zip(points, ys_pt, placed):
        offset = got - want
        ax.annotate(text, (x, y), xytext=(dx, offset), textcoords="offset points", ha="left", va="center",
                    fontsize=size, color=style.INK, annotation_clip=False)
        if abs(offset) > 0.8:
            t = _points(ax, x, y)
            _line(ax, [2.0, dx - 1.2], [0.0, offset], t, style.HAIRLINE, style.LINE, z=1)


# ---- words: a title or a note with its numbers ------------------------------------------------------------------

_KEY = re.compile(r"\{([a-z][a-z0-9_]*(?:\.[a-z0-9_]+)+)\}")
AFTER_PARTS = {"aft": "text", "aftk": "k", "aftn": "n", "aftlow": "low", "afthigh": "high"}
"""A row of the table of analyses made after the opening in a figure's words, `{<part>:<name>}`: the part of
`after.printed.printed` each prints, as the manuscript's `\\aft`, `\\aftk`, `\\aftn`, `\\aftlow`, `\\afthigh` do."""
VALUE_PARTS = {"valc": "c", "vallow": "low", "valhigh": "high", "valk": "k", "valn": "n"}
"""A part of a stated key in a figure's words, `{<part>:<key>}`: the part of `values.parts` each prints, as the
manuscript's `\\valc`, `\\vallow`, `\\valhigh`, `\\valk`, `\\valn` do."""
_PART = re.compile(r"\{(" + "|".join(sorted({**AFTER_PARTS, **VALUE_PARTS}, key=len, reverse=True)) +
                   r"):([a-z][a-z0-9_]*(?:\.[a-z0-9_]+)+)\}")


UNREAD = "n"
"""What stands for a number where a figure is drawn without the data root (a check of the drawing, never the paper's
build): a letter, as in a formula."""


def words(template: str, values=None, bare: str | None = None, strict: bool = True, after=None) -> str:
    """`template` with every `{key}` replaced by the plain text of the registry's value of that key
    (`paper.numbers.registry`), so that a panel's words and the paper's prose read the same number; `{valc:key}`,
    `{vallow:key}`, `{valhigh:key}`, `{valk:key}` and `{valn:key}` by a part of it (`values.parts`: the central value
    without its unit, the ends of its interval, k and n); `{aft:name}`, `{aftk:name}`, `{aftn:name}`, `{aftlow:name}`
    and `{afthigh:name}` by a part of a row of the table of analyses made after the opening, as `after.printed` prints
    it in plain type (`after`: {name: row} of the stored table, `after.printed.stored`). A number whose table is
    awaited is never drawn as a blank: where a key of `template` is not registered the words are `bare`, the sentence
    without that number (itself filled the same way), and without `bare` the unregistered key is an error. Without
    `strict` (a figure drawn without the data root, where every table of it is unread) a key that is still
    unregistered prints `UNREAD`. A part that a registered key or a row does not hold, and a name that is no row of
    the table, are errors, with or without `strict`: the stored table is the repository's and always read."""
    registered = getattr(values, "values", values) or {}

    def keys(text: str) -> list[str]:
        return _KEY.findall(text) + [k for p, k in _PART.findall(text) if p in VALUE_PARTS]

    if bare is not None and any(k not in registered for k in keys(template)):
        template = bare

    def part(match: re.Match[str]) -> str:
        which, name = match.group(1), match.group(2)
        if which in AFTER_PARTS:
            from idtrack_reproducibility.paper.after.printed import printed

            if after is None:
                raise KeyError(f"{{{which}:{name}}}: no table of analyses made after the opening was given")
            if name not in after:
                raise KeyError(f"{name} is no row of the table of analyses made after the opening")
            text = printed(after[name], plain=True)[AFTER_PARTS[which]]
            if not text:
                raise KeyError(f"the row {name} has no {AFTER_PARTS[which]}")
            return text
        if name not in registered:
            if not strict:
                return UNREAD
            raise KeyError(f"{name} is not registered: give the sentence without it (bare)")
        value = registered[name]
        got = V.parts(value.format, value.raw)
        if VALUE_PARTS[which] not in got:
            raise KeyError(f"{name} holds no part {VALUE_PARTS[which]} (values.parts)")
        return got[VALUE_PARTS[which]].plain

    def one(match: re.Match[str]) -> str:
        key = match.group(1)
        if key not in registered:
            if not strict:
                return UNREAD
            raise KeyError(f"{key} is not registered: give the sentence without it (bare)")
        return registered[key].plain

    return _KEY.sub(one, _PART.sub(part, template))


def percent(share: float, decimals: int = 0) -> str:
    """A share (0 to 1) as the registry prints a percentage (`56%`, `98.7%`; never 100% for less than all)."""
    return V.percent(decimals)(share).plain


def count(n: float) -> str:
    """A whole number as the registry prints a count (`1,173`)."""
    return V.count()(int(n)).plain


# ---- the furniture of a panel -----------------------------------------------------------------------------------


def _text(fig, x: float, y: float, text: str, size: float, **kw):
    w, h = fig.get_size_inches()
    kw.setdefault("color", style.INK)
    return fig.text(x / w, y / h, text, fontsize=size, va="top", ha="left", linespacing=1.18, **kw)


def note(fig, text: str, left: float, top: float, size: str = "note", color: str = style.SECONDARY) -> float:
    """A grey note (n, the truth, the rule of selection, an arithmetic) with its top left corner at (`left`, `top`)
    inches; lines are broken by hand. Returns the height (inches from the figure's bottom) under its last line."""
    _text(fig, left, top, text, style.SIZE[size], color=color)
    return top - style.LEAD[size] * (text.count("\n") + 1)


def heading(fig, letter: str, title: str, left: float, top: float, note_: str | None = None,
            indent: float = 0.16) -> float:
    """A panel's heading: its letter at (`left`, `top`) inches, its bold lower-case title beside it (`indent` inches
    to the right; lines broken by hand), and `note_` in grey under the title. Returns the height under it."""
    if letter:
        style.letter(fig, letter, left, top + 0.012)
    x = left + (indent if letter else 0.0)
    _text(fig, x, top, title, style.SIZE["title"], fontweight="bold")
    y = top - style.LEAD["title"] * (title.count("\n") + 1)
    if note_:
        y = note(fig, note_, x, y - 0.012)
    return y


def rule(fig, left: float, right: float, y: float, color: str = style.HAIRLINE) -> None:
    """A hairline across the sheet from `left` to `right` at height `y` (inches): what separates two bands of
    panels where their alignment does not."""
    w, h = fig.get_size_inches()
    fig.add_artist(Line2D([left / w, right / w], [y / h, y / h], color=color, linewidth=style.LINE,
                          transform=fig.transFigure))


def awaiting(ax, what: str, frame: bool = True) -> None:
    """Mark the panel of `ax` as awaited: its axes stay, a band of the lightest grey fills the frame and a grey
    note says what is awaited. Nothing that could be read as data is drawn."""
    ax.add_patch(Rectangle((0, 0), 1, 1, transform=ax.transAxes, facecolor=style.TINTS["grey"], edgecolor="none",
                           zorder=0))
    ax.text(0.5, 0.5, f"awaiting: {what}", transform=ax.transAxes, ha="center", va="center",
            fontsize=style.SIZE["note"], color=style.SECONDARY, linespacing=1.25)
    if not frame:
        ax.set_axis_off()


# ---- marks ------------------------------------------------------------------------------------------------------


def mark(ax, x: float, y: float, kind: str = "other", dated: bool | None = True, size: float = 3.4,
         color: str | None = None, z: int = 6, transform=None) -> None:
    """A route's mark at (x, y): the mark of its kind (`style.MARKS`) in its grey (`style.ROUTE_GREY`), filled where
    the route reads the list at its date (`dated`) and open where it does not."""
    grey = color or style.ROUTE_GREY[kind]
    ax.plot([x], [y], marker=style.MARKS[kind], markersize=size, linestyle="none", zorder=z, clip_on=False,
            markerfacecolor=grey if dated in (True, None) else style.PAPER, markeredgecolor=grey,
            markeredgewidth=0.7 if dated is False else 0.0, **({"transform": transform} if transform else {}))


def when(ax, kind: str, x: float, y: float, width: float = 15.0, dx: float = 0.0) -> None:
    """The time at which a route reads a list, drawn as a shelf in small, centred `dx` points right of (x, y): six
    volumes on a board, in ink the releases the route opens: `today` (the last one), `every` (each of them) or
    `dated` (the list's own, before the last). Used as the label of a row."""
    if kind not in ("today", "every", "dated"):
        raise ValueError(f"no reading {kind!r}")
    t = Affine2D().translate(dx, 0) + _points(ax, x, y)
    w = width / 2
    _line(ax, [-w - 0.6, w + 0.6], [-2.6, -2.6], t, style.SECONDARY, style.LINE, z=4)
    step = 2 * w / 6
    opened = {"today": (5,), "every": tuple(range(6)), "dated": (2,)}[kind]
    for i in range(6):
        left = -w + i * step
        ax.add_patch(Rectangle((left + 0.25, -2.6), step - 0.5, 5.6 if i in opened else 4.4, transform=t,
                               facecolor=style.INK if i in opened else style.SPINES[1], edgecolor="none", zorder=5,
                               clip_on=False))


def sheet(ax, x: float, y: float, width: float = 13.0, height: float = 16.0, lines: int = 5,
          marked: Sequence[int] = (), color: str = style.SECONDARY) -> None:
    """A gene list as a drawing, centred on (x, y): a sheet with a folded corner and `lines` short lines, those of
    `marked` (indices) in ink and bold (the rows a panel speaks of). Sizes in points."""
    t = _points(ax, x, y)
    w, h, c = width / 2, height / 2, 3.0
    outline = [(-w, -h), (w, -h), (w, h - c), (w - c, h), (-w, h)]
    ax.add_patch(Polygon(outline, closed=True, transform=t, facecolor=style.PAPER, edgecolor=color, linewidth=0.6,
                         zorder=4, clip_on=False, joinstyle="round"))
    _line(ax, [w - c, w - c, w], [h, h - c, h - c], t, color, 0.5, z=5)
    step = (2 * h - 5.0) / max(lines, 1)
    for i in range(lines):
        ly = h - 3.6 - i * step
        short = (0.55, 0.8, 0.65, 0.75, 0.5, 0.7)[i % 6]
        bold = i in marked
        _line(ax, [-w + 2.0, -w + 2.0 + short * (2 * w - 4.0)], [ly, ly], t, style.INK if bold else style.MUTED,
              1.1 if bold else 0.6, z=5)


# ---- the ground: a panel whose x is time ------------------------------------------------------------------------


def release_context(organism: str, shown: Sequence[int]):
    """For the releases `shown` of an organism: the year of each (the month Ensembl published it, as IDTrack ships
    it), the assembly of the first, and the (release, assembly) at which each later assembly begins."""
    from idtrack import organisms, releases

    dates = releases.release_dates()
    years = {r: dates[r].year for r in shown if r in dates}
    names = {r: organisms.assembly_name(organism, organisms.primary_assembly(organism, r)) for r in shown}
    changes = [(r, names[r]) for prev, r in zip(shown, shown[1:]) if names[r] != names[prev]]
    return years, names[shown[0]], changes


def ground(ax, first: int, last: int, y: float = 0.0, organism: str | None = "homo_sapiens", labels: str = "fives",
           years: bool = True, top: float | None = None, marked: Mapping[int, str] | None = None) -> Releases:
    """The recurring ground of every panel whose x is time: the release axis of the releases `first` to `last` at
    height `y` of `ax`, each release one column, with the years under it and, where `organism` is given, the
    changes of that organism's genome assembly as dashed hairlines up to `top`; `marked` as `release_axis` takes it.
    Sets the axis's x limits and returns the scale (`Releases`) on which the panel draws."""
    shown = list(range(first, last + 1))
    scale = Releases(shown)
    x0, x1 = scale.span
    ax.set_xlim(x0, x1)
    year_of, first_name, changes = release_context(organism or "homo_sapiens", shown)
    release_axis(ax, scale, y, years=year_of if years else None, assemblies=changes if organism else (), top=top,
                 labels=labels, marked=marked)
    if organism and changes and top is not None:
        edge = scale.between(changes[0][0])
        if edge - x0 >= 6:  # room for the first assembly's name before the first change
            ax.annotate(first_name, (edge, top), xytext=(-1.5, 1.2), textcoords="offset points", ha="right",
                        va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
        else:  # else it is said after the name of the assembly that follows it
            ax.annotate(f"({first_name} before)", (edge, top), xytext=(1.5 + 4.6 * len(changes[0][1]), 1.2),
                        textcoords="offset points", ha="left", va="bottom", fontsize=style.SIZE["small"],
                        color=style.MUTED, annotation_clip=False)
    return scale


def pile(ax, scale: Releases, y: float, releases: Sequence[int], kind: str = "other",
         dated: Sequence[bool | None] | bool | None = True, size: float = 3.0, step: float = 3.3,
         color: str | None = None) -> None:
    """Marks piled on the release axis: one mark for each of `releases` at its column, at height `y`, each further
    mark of one release `step` points above the one before it."""
    seen: dict[int, int] = {}
    flags = dated if isinstance(dated, (list, tuple)) else [dated] * len(releases)
    for release, flag in zip(releases, flags):
        k = seen.get(release, 0)
        seen[release] = k + 1
        t = ScaledTranslation(0, k * step / 72, ax.figure.dpi_scale_trans)
        mark(ax, scale.x(release), y, kind, flag, size, color=color, transform=ax.transData + t)


def span(ax, scale: Releases, low: int, high: int, y: float, color: str = style.SECONDARY, weight: float = 1.6,
         dashes=None) -> None:
    """A range of releases on the release axis (the releases a list's identifiers cannot tell apart): a bar from
    the column of `low` to the column of `high` at height `y`, at least a third of a column long."""
    x0, x1 = scale.x(low) - 0.17, scale.x(high) + 0.17
    line = Line2D([x0, x1], [y, y], color=color, linewidth=weight, solid_capstyle="butt", zorder=3, clip_on=False)
    if dashes:
        line.set_dashes(dashes)
    ax.add_line(line)


# ---- a series ---------------------------------------------------------------------------------------------------


def series(ax, xs: Sequence[float], ys: Sequence[float], kind: str = "other", dated: bool | None = True,
           low: Sequence[float] | None = None, high: Sequence[float] | None = None, inferred: bool = False,
           color: str | None = None, size: float = 3.3, weight: str = "focus") -> None:
    """A route's values along an axis: a line in the route's grey (dashed for an inference) with the route's mark at
    every point (filled or open as `mark` says) and, where `low` and `high` are given, each point's interval."""
    grey = color or style.ROUTE_GREY[kind]
    line, = ax.plot(xs, ys, color=grey, linewidth=style.THREAD[weight], zorder=3, solid_capstyle="round")
    if inferred:
        line.set_dashes((2.2, 1.4))
    if low is not None and high is not None:
        for x, a, b in zip(xs, low, high):
            ax.plot([x, x], [a, b], color=grey, linewidth=style.LINE, zorder=2, solid_capstyle="butt")
    for x, y in zip(xs, ys):
        mark(ax, x, y, kind, dated, size, color=grey)
        ax.plot([x], [y], marker=style.MARKS[kind], markersize=size + 1.1, linestyle="none", zorder=5,
                markerfacecolor=style.PAPER, markeredgecolor="none")


# ---- rows: routes or things as rows, a bar each, harm under it, values in columns --------------------------------


@dataclass
class Row:
    """One row of `rows`.

    `label` its words; `kind` the kind of route (a key of `style.MARKS`) or None for a thing that is no route (no
    mark); `value` what its bar or mark shows (a share from 0 to 1, or a
    count); `harm` the share (or count) of answers on another gene, drawn under the bar in orange; `low` and `high`
    its interval; `n` the text of its n column; `dated` whether the route reads the list at its date (a filled
    mark) or not (an open one); `text` and `harm_text` the values as printed, where they are not the panel's
    format of `value` and `harm`; `sub` a second line under the label, in grey; `head` a group's head set over
    this row, flush left in grey; `band` a grey band behind the row (a row the text speaks of); `bold` its label
    and value in bold; `rests` what the route's answers rest on, which is the bar's fill: "record" for a route that
    walks Ensembl's record (blue), "inferred" (hatched green), None for a route that reads no history (the route's
    grey); `parts` where the table holds the split: the parts of the bar, [(share, "record" | "inferred"), ...],
    drawn from zero in that order; `reading` the time at which the route reads the list ("today", "every", "dated":
    `when`), drawn before the label; `statements` the kinds of statement the route reads (`STATEMENTS`), each drawn
    small before the label."""

    label: str
    kind: str | None = "other"
    value: float | None = None
    harm: float | None = None
    low: float | None = None
    high: float | None = None
    n: str | None = None
    dated: bool | None = None
    text: str | None = None
    harm_text: str | None = None
    sub: str | None = None
    head: str | None = None
    band: bool = False
    bold: bool = False
    parts: Sequence[tuple[float, str]] = field(default_factory=tuple)
    reading: str | None = None
    rests: str | None = None
    statements: Sequence[str] = field(default_factory=tuple)


def rows(ax, items: Sequence[Row], *, limits: tuple[float, float] = (0.0, 1.0), as_percent: bool = True,
         decimals: int = 0, zero: bool = True, ceiling: tuple[float, str] | None = None,
         columns: Mapping[str, tuple[float, str]] | None = None, xlabel: str | None = None,
         ticks: Sequence[float] | None = None, harm_scale: float | None = None,
         label_width: float = 90.0, axis: bool = True) -> list[float]:
    """Draw `items` as rows of `ax`, the first at the top.

    With `zero` each row is a bar from zero to its value, lying on a pale track the length of the axis and filled
    by what its answers rest on (`Row.rests`, `Row.parts`: blue for Ensembl's record, hatched green for an inferred
    link, else the grey of its kind of route), with its interval as a whisker and, under it, a thin orange bar from
    zero to its harm on the same scale. Without `zero` the axis does
    not start at zero: it is marked as broken, each row is the route's mark at its value on a hairline, and its harm
    is a small orange bar on a scale of its own beside the value's column (`harm_scale`: the harm that fills it).
    `limits` are the axis's ends in the values' own units (shares from 0 to 1 with `as_percent`), `ticks` its ticks,
    `xlabel` its label, `ceiling` a hairline at the best any route can reach, with its words.

    `columns` places the aligned columns of values right of the axis: for each of "value", "harm" and "n" the
    column's right edge in points from the axis's right end and its head (default: value at 30 "right", harm at 60
    "another gene", n at 88 "n"; a column whose every row is empty is left out). `label_width` is the room of the
    labels left of the axis in points: a group's head stands flush left in it, and a row's band runs from there to
    the last column. Without `axis` the x axis is not drawn (short bars whose values stand beside them). A row
    without a value prints its `text` in grey (what is awaited). Returns the rows' heights (data units of `ax`), so
    that a figure can add to a row."""
    heads_extra = sum(0.72 for r in items if r.head)
    total = len(items) + heads_extra
    ax.set_ylim(0, total)
    ax.set_xlim(*limits)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    fmt = (lambda v: percent(v, decimals)) if as_percent else (lambda v: count(v) if float(v).is_integer() else f"{v:g}")
    if ticks is not None:
        ax.set_xticks(list(ticks))
    if as_percent:
        at = [float(t) for t in ax.get_xticks()]
        ax.set_xticks(at)
        ax.set_xticklabels([percent(t, 0) if abs(t * 100 - round(t * 100)) < 1e-9 else percent(t, 1) for t in at])
    ax.set_xlim(*limits)
    if xlabel:
        ax.set_xlabel(xlabel)
    style.quiet(ax)
    if not axis:
        ax.spines["bottom"].set_visible(False)
        ax.tick_params(axis="x", bottom=False, labelbottom=False)
    default = {"value": (30.0, "right"), "harm": (60.0, "another gene"), "n": (88.0, "n")}
    cols = {**default, **(columns or {})}
    present = {"value": any(r.value is not None or r.text for r in items),
               "harm": any(r.harm is not None or r.harm_text for r in items), "n": any(r.n for r in items)}
    x_right = limits[1]
    ys, y = [], total
    lo = limits[0]
    if not zero:
        _break_mark(ax, lo, 0.0, style.SECONDARY)
    biggest_harm = harm_scale or max([r.harm for r in items if r.harm is not None] or [1.0]) or 1.0
    last_column = max([cols[name][0] for name in present if present[name]] or [0.0])
    width_pt = (ax.transData.transform((limits[1], 0))[0] - ax.transData.transform((lo, 0))[0]) * 72 / ax.figure.dpi
    for r in items:
        if r.head:
            y -= 0.72
            ax.annotate(r.head, (lo, y + 0.3), xytext=(-label_width, 0), textcoords="offset points",
                        ha="left", va="center", fontsize=style.SIZE["note"], color=style.SECONDARY,
                        annotation_clip=False)
        y -= 1.0
        yc = y + 0.5
        ys.append(yc)
        grey = style.ROUTE_GREY.get(r.kind or "other", style.MUTED)
        if r.band:
            unit = (ax.transData.transform((0, 1))[1] - ax.transData.transform((0, 0))[1]) * 72 / ax.figure.dpi
            reach = last_column + (24.0 if not zero and present["harm"] else 3.0)
            ax.add_patch(Rectangle((-label_width, -0.48 * unit), label_width + width_pt + reach,
                                   0.96 * unit, transform=_points(ax, lo, yc), facecolor=style.BAND,
                                   edgecolor="none", zorder=0, clip_on=False))
        # the label, its mark and the time of its reading, left of the axis
        weight = "bold" if r.bold else "normal"
        at = -4.0
        if r.kind:
            _row_mark(ax, lo, yc, r.kind, r.dated)
            at = -11.0
        if r.reading:
            when(ax, r.reading, lo, yc, dx=at - 9.0)
            at -= 20.0
        for kind_ in reversed(r.statements):
            statement(ax, kind_, lo, yc, size=0.62, dx=at - 8.5)
            at -= 17.0
        ly = yc + (0.22 if r.sub else 0.0)
        ax.annotate(r.label, (lo, ly), xytext=(at, 0), textcoords="offset points", ha="right", va="center",
                    fontsize=style.SIZE["label"], color=style.INK, fontweight=weight, annotation_clip=False)
        if r.sub:
            ax.annotate(r.sub, (lo, yc - 0.28), xytext=(at, 0), textcoords="offset points", ha="right", va="center",
                        fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
        # the bar or the mark
        if r.value is not None:
            if zero:
                top, bottom = yc + 0.30, yc - 0.10
                ax.add_patch(Rectangle((lo, bottom), limits[1] - lo, top - bottom, facecolor=style.LANE,
                                       edgecolor="none", zorder=1))
                parts = r.parts or (((r.value, r.rests),) if r.rests else ())
                start = 0.0
                for share, rests in parts:
                    if rests not in ("record", "inferred"):
                        raise ValueError(f"a bar rests on the record or on an inferred link, not on {rests!r}")
                    solid = rests == "record"
                    ax.add_patch(Rectangle((start, bottom), share, top - bottom, zorder=3,
                                           facecolor=style.HISTORY if solid else style.ground("inferred"),
                                           edgecolor="none" if solid else style.EXTERNAL,
                                           hatch=None if solid else "//////", linewidth=0.0 if solid else 0.5))
                    start += share
                if not parts:
                    ax.add_patch(Rectangle((0.0, bottom), r.value, top - bottom, facecolor=grey, edgecolor="none",
                                           zorder=2))
                if r.low is not None and r.high is not None:
                    ax.plot([r.low, r.high], [yc + 0.10] * 2, color=style.INK, linewidth=style.LINE, zorder=4,
                            solid_capstyle="butt")
                    for end in (r.low, r.high):
                        ax.plot([end, end], [yc + 0.02, yc + 0.18], color=style.INK, linewidth=style.LINE,
                                zorder=4, solid_capstyle="butt")
            else:
                ax.plot([lo, r.value], [yc, yc], color=style.HAIRLINE, linewidth=style.LINE, zorder=1,
                        solid_capstyle="butt")
                if r.low is not None and r.high is not None:
                    ax.plot([r.low, r.high], [yc, yc], color=grey, linewidth=style.LINE, zorder=3,
                            solid_capstyle="butt")
                mark(ax, r.value, yc, r.kind or "other", r.dated, 3.6)
        if zero and r.harm is not None and r.harm > 0:
            # an answer on another gene: under the bar on the bar's own scale; alone, where the row has no bar
            under = (yc - 0.31, 0.17) if r.value is not None else (yc - 0.16, 0.32)
            ax.add_patch(Rectangle((0.0, under[0]), r.harm, under[1], facecolor=style.HARM, edgecolor="none",
                                   zorder=2))
        # the columns of values
        for name, shown, color in (("value", r.text or (fmt(r.value) if r.value is not None else ""),
                                    style.INK if r.value is not None else style.SECONDARY),
                                   ("harm", r.harm_text or (fmt(r.harm) if r.harm is not None else ""), style.INK),
                                   ("n", r.n or "", style.SECONDARY)):
            if not present[name] or not shown:
                continue
            ax.annotate(shown, (x_right, yc), xytext=(cols[name][0], 0), textcoords="offset points", ha="right",
                        va="center", fontsize=style.SIZE["tick"], color=color, annotation_clip=False,
                        fontweight="bold" if (r.bold and name == "value") else "normal")
        if not zero and r.harm is not None and present["harm"]:
            t = _points(ax, x_right, yc)
            x0 = cols["harm"][0] + 3.0
            length = 16.0 * r.harm / biggest_harm
            ax.add_patch(Rectangle((x0, -1.5), length, 3.0, transform=t, facecolor=style.HARM, edgecolor="none",
                                   zorder=3, clip_on=False))
    for name in ("value", "harm", "n"):
        if present[name] and cols[name][1]:
            ax.annotate(cols[name][1], (x_right, total), xytext=(cols[name][0], 2.5), textcoords="offset points",
                        ha="right", va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY,
                        annotation_clip=False, linespacing=1.0)
    if ceiling is not None:
        value, text = ceiling
        ax.plot([value, value], [0, total], color=style.SECONDARY, linewidth=style.LINE, zorder=1,
                dashes=(2.0, 1.6))
        ax.annotate(text, (value, total), xytext=(0, 2.5), textcoords="offset points", ha="right", va="bottom",
                    fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
    return ys


def _row_mark(ax, x: float, y: float, kind: str, dated: bool | None) -> None:
    """A row's route mark, 5.5 points left of the axis's start."""
    grey = style.ROUTE_GREY[kind]
    t = _points(ax, x, y)
    ax.plot([-5.5], [0], marker=style.MARKS[kind], markersize=3.3, linestyle="none", zorder=6, clip_on=False,
            transform=t, markerfacecolor=style.PAPER if dated is False else grey, markeredgecolor=grey,
            markeredgewidth=0.7 if dated is False else 0.0)



def tally(ax, scale: Releases, y: float, filled: Mapping[int, float], hollow: Mapping[int, float], unit: float,
          color: str = style.SECONDARY, width: float = 0.62) -> None:
    """A row of the ground: at each release a bar that stands on height `y`, `unit` tall for each list of that
    release; the lists that state their release (`filled`: release to count) are the bar's solid foot and those
    that do not (`hollow`) its open part above."""
    for release in sorted(set(filled) | set(hollow)):
        x = scale.x(release) - width / 2
        a, b = filled.get(release, 0) * unit, hollow.get(release, 0) * unit
        if a:
            ax.add_patch(Rectangle((x, y), width, a, facecolor=color, edgecolor=color, linewidth=0.5, zorder=3))
        if b:
            ax.add_patch(Rectangle((x, y + a), width, b, facecolor=style.PAPER, edgecolor=color, linewidth=0.5,
                                   zorder=3))


# ---- the objects: volumes on a shelf, pages, stamps, the open record ---------------------------------------------
#
# Drawn on a blank axis whose data units are inches (`figures.blank`), so that every object keeps its proportions.


def tinted(ax, x: float, y: float, width: float, height: float, meaning: str, says: str, rounding: float = 0.0,
           z: float = 1.0, edge: str = "none"):
    """A ground: a box with its lower left corner at (x, y) in the tint of the hue of `meaning` (`style.ground`),
    the ground of the thing that the hue's event happened to. `says` is the word or the mark on the ground that
    says the same (a tint is never alone); it is recorded on the patch, and a test reads it."""
    if not says:
        raise ValueError("a ground is never alone: say which word or mark on it says the same")
    if rounding:
        patch = FancyBboxPatch((x, y), width, height, boxstyle=BoxStyle("Round", pad=0.0, rounding_size=rounding),
                               facecolor=style.ground(meaning), edgecolor=edge, linewidth=0.0 if edge == "none"
                               else style.LINE, zorder=z)
    else:
        patch = Rectangle((x, y), width, height, facecolor=style.ground(meaning), edgecolor=edge,
                          linewidth=0.0 if edge == "none" else style.LINE, zorder=z)
    patch.set_gid(f"ground:{meaning}:{says}")
    ax.add_patch(patch)
    return patch


def volume(ax, x: float, y: float, width: float, height: float, label: str | None = None,
           fill: str = style.SPINES[0], edge: str = style.SECONDARY, weight: float = 0.4, text: str = style.INK,
           bold: bool = False, z: float = 3) -> None:
    """A volume seen from its spine, its lower left corner at (x, y): one Ensembl release, its number written up
    the spine between two hairlines."""
    ax.add_patch(FancyBboxPatch((x, y), width, height, boxstyle=BoxStyle("Round", pad=0.0, rounding_size=0.011),
                                facecolor=fill, edgecolor=edge, linewidth=weight, zorder=z, joinstyle="round"))
    for f in (0.085, 0.915):
        ax.plot([x + 0.006, x + width - 0.006], [y + f * height] * 2, color=text if fill == style.INK else edge,
                linewidth=0.3, zorder=z + 0.1, solid_capstyle="butt")
    if label:
        ax.text(x + width / 2, y + height * 0.47, label, rotation=90, ha="center", va="center",
                fontsize=style.SIZE["small"], color=text, fontweight="bold" if bold else "normal", zorder=z + 0.2)


def shelf(ax, left: float, right: float, y: float, first: int, last: int, years: Mapping[int, int],
          assemblies: Mapping[int, str], height: float = 0.38, raised: Mapping[int, float] | None = None,
          asked: int | None = None, bookend: float = 0.055) -> dict[int, float]:
    """The shelf: the releases `first` to `last` standing on a board at height `y` between `left` and `right`, each
    release one volume, the volumes of one year in one grey (the two greys alternate with the years, each year
    named under the board), the volumes of `raised` (release to lift) drawn out of the row in the secondary grey
    (the releases a list is dated to), the release asked (`asked`) in ink, and a plate in the hue of a change of
    assembly between the last volume of one genome assembly and the first of the next. Returns the centre of each
    volume (a negative key: the plate before that release; key 0: the pitch)."""
    raised = dict(raised or {})
    shown = list(range(first, last + 1))
    changes = [r for r in shown[1:] if assemblies.get(r) != assemblies.get(r - 1)]
    pitch = (right - left - bookend * len(changes)) / len(shown)
    gap = 0.011
    centre: dict[int, float] = {}
    x = left
    plates = []
    for r in shown:
        if r in changes:
            plates.append((x, r))
            x += bookend
        centre[r] = x + pitch / 2
        x += pitch
    ax.add_patch(Rectangle((left - 0.05, y - 0.03), right - left + 0.1, 0.03, facecolor=style.SPINES[1],
                           edgecolor=style.SECONDARY, linewidth=style.LINE, zorder=2))
    order = sorted(set(years.values()))
    for r in shown:
        lift = raised.get(r, 0.0)
        strong = r in raised
        fill = style.INK if r == asked else (style.SECONDARY if strong else style.SPINES[order.index(years[r]) % 2])
        tall = height + (0.03 if r == asked else 0.0)
        volume(ax, centre[r] - pitch / 2 + gap / 2, y + lift, pitch - gap, tall, str(r), fill=fill,
               edge=style.INK if (strong or r == asked) else style.SECONDARY,
               text=style.PAPER if (strong or r == asked) else style.INK, bold=strong or r == asked,
               z=4 if strong else 3)
    for x_plate, r in plates:
        mid = x_plate + bookend / 2
        patch = Polygon([(mid - 0.008, y), (mid - 0.008, y + height + 0.07), (mid + 0.008, y + height + 0.07),
                         (mid + 0.008, y)], closed=True, facecolor=style.ground("assembly"),
                        edgecolor=style.HANDOFF, linewidth=0.6, zorder=3, joinstyle="round")
        patch.set_gid("ground:assembly:the diamond of a change of assembly")
        ax.add_patch(patch)
        knot(ax, "assembly", mid, y + height + 0.07, size=4.4)
        centre[-r] = mid  # the plate before release r
    for year in order:
        mine = [r for r in shown if years[r] == year]
        a, b = centre[mine[0]] - pitch / 2 + gap, centre[mine[-1]] + pitch / 2 - gap
        ax.plot([a, a, b, b], [y - 0.045, y - 0.06, y - 0.06, y - 0.045], color=style.MUTED, linewidth=0.4,
                zorder=2, solid_joinstyle="miter")
        if b - a > 0.15:
            ax.text((a + b) / 2, y - 0.072, str(year), fontsize=style.SIZE["small"], ha="center", va="top",
                    color=style.SECONDARY)
    centre[0] = pitch
    return centre


def page(ax, x: float, y: float, width: float, height: float, corner: float = 0.085, edge: str = style.SECONDARY,
         z: float = 3) -> None:
    """A page with a folded corner and its shadow, its lower left corner at (x, y): a gene list, written by a
    person or a pipeline at one release."""
    outline = [(x, y), (x + width, y), (x + width, y + height - corner), (x + width - corner, y + height),
               (x, y + height)]
    ax.add_patch(Polygon([(px + 0.022, py - 0.022) for px, py in outline], closed=True, facecolor=style.SHADOW,
                         edgecolor="none", zorder=z - 0.2))
    ax.add_patch(Polygon(outline, closed=True, facecolor=style.PAPER, edgecolor=edge, linewidth=0.6, zorder=z,
                         joinstyle="round"))
    ax.add_patch(Polygon([(x + width - corner, y + height), (x + width - corner, y + height - corner),
                          (x + width, y + height - corner)], closed=True, facecolor=style.SPINES[0], edgecolor=edge,
                         linewidth=0.5, zorder=z + 0.1, joinstyle="round"))


def join(ax, xa: float, xb: float, ys: Sequence[float], how: Sequence[str],
         goes_to: Sequence[int | None] | None = None, size: float = 4.2) -> None:
    """The join column between two pages, from `xa` (the right edge of the one) to `xb` (the left edge of the
    other): for the row at each of `ys` what the join makes of it (`how`): "right", the rows meet (a line through a
    filled square); "lost", the row finds no partner (a line that stops at a dashed open square); "another", the row
    meets another gene's row (an arrow in the hue of another gene to the row `goes_to`, an index of `ys`)."""
    mid = (xa + xb) / 2
    for k, kind in enumerate(how):
        if kind == "right":
            ax.plot([xa, xb], [ys[k]] * 2, color=style.SECONDARY, linewidth=style.THREAD["context"], zorder=3)
            knot(ax, "answer", mid, ys[k], size=size)
        elif kind == "lost":
            ax.plot([xa, mid - 0.04], [ys[k]] * 2, color=style.SECONDARY, linewidth=style.THREAD["context"],
                    zorder=3)
            knot(ax, "none", mid, ys[k], size=size + 0.4)
        elif kind == "another":
            to = ys[goes_to[k]]  # type: ignore[index]
            _curve(ax, xa, ys[k], xb - 0.03, to, color=style.EVENT, lw=1.1, z=4)
            _arrow_head(ax, _points(ax, xb, to), 0, 0, 0, style.EVENT, 3.6, 6)
        else:
            raise ValueError(f"no join {kind!r}")


def stamp(ax, x: float, y: float, text: str, sub: str | None = None, width: float = 0.5, height: float = 0.2,
          angle: float = -7.0, z: float = 6) -> None:
    """A stamp centred on (x, y): the release a page is dated to (and under it, in grey, its years), in a double
    frame set at a slant."""
    turn = Affine2D().rotate_deg_around(x, y, angle) + ax.transData
    for pad, weight in ((0.0, 0.9), (-0.018, 0.35)):
        ax.add_patch(FancyBboxPatch((x - width / 2 - pad, y - height / 2 - pad), width + 2 * pad, height + 2 * pad,
                                    boxstyle=BoxStyle("Round", pad=0.0, rounding_size=0.03),
                                    facecolor=style.PAPER if pad == 0.0 else "none", edgecolor=style.INK,
                                    linewidth=weight, zorder=z, transform=turn))
    dx, dy = _turned(0.0, 0.03 if sub else 0.0, angle)
    ax.text(x + dx, y + dy, text, rotation=angle, rotation_mode="anchor", ha="center", va="center",
            fontsize=style.SIZE["label"], fontweight="bold", color=style.INK, zorder=z + 0.1)
    if sub:
        dx, dy = _turned(0.0, -0.05, angle)
        ax.text(x + dx, y + dy, sub, rotation=angle, rotation_mode="anchor", ha="center", va="center",
                fontsize=style.SIZE["small"], color=style.SECONDARY, zorder=z + 0.1)


def _turned(dx: float, dy: float, angle: float) -> tuple[float, float]:
    import math

    a = math.radians(angle)
    return dx * math.cos(a) - dy * math.sin(a), dx * math.sin(a) + dy * math.cos(a)


def open_volume(ax, x: float, y: float, width: float, height: float, z: float = 3) -> tuple[float, float]:
    """The open record: a volume lying open, its lower left corner at (x, y): two pages that rise to the gutter,
    the block of pages under them, the cover under that and its shadow. Returns the gutter's x and the height of
    the pages' top at their outer edge, for what is written on them."""
    cx, sag, block = x + width / 2, 0.035, 0.035
    cover = [(x - 0.03, y - 0.016), (x + width + 0.03, y - 0.016), (x + width + 0.03, y + height - sag - 0.008),
             (x - 0.03, y + height - sag - 0.008)]
    ax.add_patch(Polygon([(px + 0.024, py - 0.024) for px, py in cover], closed=True, facecolor=style.SHADOW,
                         edgecolor="none", zorder=z - 0.5))
    ax.add_patch(Polygon(cover, closed=True, facecolor=style.SECONDARY, edgecolor=style.INK, linewidth=0.5,
                         zorder=z - 0.3, joinstyle="round"))
    for k in (3, 2, 1):  # the block of pages under the open ones
        d = k * block / 3
        for side in (-1, 1):
            edge_x = cx + side * (width / 2 - 0.004 * k)
            path = Path([(cx, y + d - block), (cx + side * 0.3 * width, y + d - block - 0.012),
                         (edge_x, y + d - block + 0.012), (edge_x, y + d - block + 0.02)],
                        [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4])
            ax.add_patch(PathPatch(path, facecolor="none", edgecolor=style.SPINES[0], linewidth=0.5, zorder=z - 0.1))
    for side in (-1, 1):
        ex = cx + side * width / 2
        verts = [(cx, y + height), (cx + side * 0.18 * width, y + height + 0.012),
                 (cx + side * 0.36 * width, y + height - sag), (ex, y + height - sag),
                 (ex, y + 0.03 - sag + 0.02),
                 (cx + side * 0.36 * width, y + 0.03 - sag + 0.02), (cx + side * 0.18 * width, y + 0.03 + 0.012),
                 (cx, y + 0.03), (cx, y + height)]
        codes = [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.LINETO, Path.CURVE4, Path.CURVE4,
                 Path.CURVE4, Path.CLOSEPOLY]
        ax.add_patch(PathPatch(Path(verts, codes), facecolor=style.PAPER, edgecolor=style.SECONDARY, linewidth=0.6,
                               zorder=z, joinstyle="round"))
        # the shade of the fold: the page darkens towards the gutter
        for k, f in enumerate((0.012, 0.028, 0.048)):
            ax.plot([cx + side * f] * 2, [y + 0.045, y + height - 0.012], color=style.SPINES[0],
                    linewidth=1.5 - 0.4 * k, zorder=z + 0.05, solid_capstyle="butt", alpha=1.0)
    ax.plot([cx, cx], [y + 0.03, y + height], color=style.SECONDARY, linewidth=0.6, zorder=z + 0.1)
    return cx, y + height - sag


def entry(ax, x: float, y: float, width: float, height: float, z: float = 3) -> None:
    """A gene at one release, as a card with its lower left corner at (x, y): what the release holds of the gene
    (its id, its transcripts, its place, its records in other databases), written on it by the figure."""
    ax.add_patch(FancyBboxPatch((x + 0.02, y - 0.02), width, height, boxstyle=BoxStyle("Round", pad=0.0,
                                                                                   rounding_size=0.03),
                                facecolor=style.SHADOW, edgecolor="none", zorder=z - 0.2))
    ax.add_patch(FancyBboxPatch((x, y), width, height, boxstyle=BoxStyle("Round", pad=0.0, rounding_size=0.03),
                                facecolor=style.PAPER, edgecolor=style.SECONDARY, linewidth=0.6, zorder=z))


# ---- lanes and ribbons: an identifier's history ------------------------------------------------------------------
#
# In data units of any axis; widths in points.


def _columns_per_point(ax) -> float:
    """How many data units of x one point is on `ax`."""
    a, b = ax.transData.transform((0, 0))[0], ax.transData.transform((1, 0))[0]
    return ax.figure.dpi / 72 / (b - a)


def _units_per_point_y(ax) -> float:
    a, b = ax.transData.transform((0, 0))[1], ax.transData.transform((0, 1))[1]
    return ax.figure.dpi / 72 / (b - a)


def lane(ax, x0: float, x1: float, y: float, joints: Sequence[float] = (), color: str | None = None,
         born: bool = False, ended: bool = False, z: float = 2) -> None:
    """A gene id's lane from `x0` to `x1` at height `y`: a band of the lane's grey (`style.LANE`),
    `style.RIBBON["lane"]` points thick, cut by a hairline of paper at each of `joints` (where the id takes a new
    version), with a round end where the id is born or ends within the picture and a flat one where it goes on
    beyond it."""
    color = color or style.LANE
    width = style.RIBBON["lane"]
    reach = width / 2 * _columns_per_point(ax)
    a, b = x0 + (reach if born else 0.0), x1 - (reach if ended else 0.0)
    ax.add_line(Line2D([a, b], [y, y], color=color, linewidth=width, zorder=z, clip_on=False,
                       solid_capstyle="butt"))
    for x, round_ in ((a, born), (b, ended)):
        if round_:
            ax.add_patch(Circle((0, 0), width / 2, transform=_points(ax, x, y), facecolor=color, edgecolor="none",
                                zorder=z, clip_on=False))
    for x in joints:
        if a < x < b:
            _line(ax, [0, 0], [-width / 2 - 0.2, width / 2 + 0.2], _points(ax, x, y), style.PAPER, 0.7, z=z + 0.1)


INFERRED_DASH = (1.7, 1.1)
"""The dashes of an inferred link's core: an inference is never a solid stroke."""


def _ribbon(ax, path: Path, rests: str, width: float, z: float, cased: bool) -> None:
    def stroke(color, lw, dz, dashes=None):
        patch = PathPatch(path, facecolor="none", edgecolor=color, linewidth=lw, zorder=z + dz, clip_on=False,
                          capstyle="butt", joinstyle="round")
        if dashes:
            patch.set_linestyle((0, dashes))
        ax.add_patch(patch)

    if rests not in ("record", "inferred"):
        raise ValueError(f"a ribbon rests on the record or on an inferred link, not on {rests!r}")
    if cased:
        stroke(style.PAPER, width + 1.6, -0.1)
    if rests == "record":
        stroke(style.HISTORY, width, 0.0)
    else:  # a band of the hue's half tint, and on it the dashed core: never a solid stroke of the hue
        stroke(style.tint(style.EXTERNAL, 0.42), width, 0.0)
        stroke(style.EXTERNAL, max(0.9, 0.42 * width), 0.05, INFERRED_DASH)


def ribbon(ax, xs: Sequence[float], ys: Sequence[float], rests: str = "record", weight: str = "path",
           z: float = 4, cased: bool = False) -> None:
    """A stretch of the path a reading follows, laid on its lane, `style.RIBBON[weight]` points thick, in the hue
    of what carries it (`style.RESTS`): Ensembl's record a solid blue ribbon; a link through a name or another
    database's identifier a pale green ribbon with a dashed green core. `cased` lays a wider stroke of paper under
    it, so that it passes over what it crosses."""
    path = Path(list(zip(xs, ys)), [Path.MOVETO] + [Path.LINETO] * (len(xs) - 1))
    _ribbon(ax, path, rests, style.RIBBON[weight], z, cased)


def bend(ax, x0: float, y0: float, x1: float, y1: float, rests: str = "record", weight: str = "path",
         z: float = 4, color: str | None = None, width: float | None = None, cased: bool = True) -> None:
    """A ribbon that leaves one lane for another: an S-curve from (x0, y0) to (x1, y1), level at both ends, in the
    hue of what carries it, over a casing of paper; with `color` and `width` a plain stroke (a lane that bends into
    another)."""
    xm = (x0 + x1) / 2
    path = Path([(x0, y0), (xm, y0), (xm, y1), (x1, y1)], [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4])
    if color is not None:
        ax.add_patch(PathPatch(path, facecolor="none", edgecolor=color, linewidth=width or style.RIBBON[weight],
                               zorder=z, clip_on=False, capstyle="butt"))
        return
    _ribbon(ax, path, rests, width or style.RIBBON[weight], z, cased)


def hop(ax, x0: float, y0: float, x1: float, y1: float, weight: str = "path", z: float = 4.2,
        size: float = 4.8) -> None:
    """An inferred link from one lane to another: the dashed green ribbon as an S-curve from (x0, y0) to (x1, y1)
    between the two open squares of an identifier of another database or a name."""
    bend(ax, x0, y0, x1, y1, "inferred", weight, z=z)
    for px, py in ((x0, y0), (x1, y1)):
        knot(ax, "inferred", px, py, size=size, z=int(z) + 3)


def answer(ax, x: float, y: float, name: str | None, identifier: str | None = None, dx: float = 6.5,
           size: float = 6.4, other: str | None = None) -> None:
    """The answer at the end of a lane, at (x, y): a filled square, the gene's name in bold and its id in grey
    beside it (`other`: a further identifier of another database, after a green square); without a name a dashed
    open square and the words "no gene": the record ends, and the answer says so."""
    if name is None:
        knot(ax, "none", x, y, size=size)
        ax.annotate("no gene", (x, y), xytext=(dx, 0), textcoords="offset points", ha="left", va="center",
                    fontsize=style.SIZE["tick"], color=style.SECONDARY, annotation_clip=False)
        return
    knot(ax, "answer", x, y, size=size, z=7)
    label = ax.annotate(name, (x, y), xytext=(dx, 0), textcoords="offset points", ha="left", va="center",
                        fontsize=style.SIZE["tick"], color=style.INK, fontweight="bold", annotation_clip=False)
    at = dx
    for text, lead in ((identifier, None), (other, "answer_external")):
        if not text:
            continue
        at += label.get_window_extent(ax.figure.canvas.get_renderer()).width * 72 / ax.figure.dpi + 3.0
        if lead:
            t = Affine2D().translate(at + 1.6, 0) + _points(ax, x, y)
            h = 1.5
            ax.add_patch(Rectangle((-h, -h), 2 * h, 2 * h, transform=t, facecolor=style.EXTERNAL, edgecolor="none",
                                   zorder=7, clip_on=False))
            at += 5.2
        label = ax.annotate(text, (x, y), xytext=(at, 0), textcoords="offset points", ha="left", va="center",
                            fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)


def numeral(ax, x: float, y: float, n: int, dx: float = 0.0, dy: float = 0.0, z: float = 9) -> None:
    """The numeral of a step of the method, `dx`, `dy` points from the data point (x, y), standing on the thing
    it names: a disc in ink with the digit knocked out."""
    t = Affine2D().translate(dx, dy) + _points(ax, x, y)
    ax.add_patch(Circle((0, 0), 3.9, transform=t, facecolor=style.INK, edgecolor=style.PAPER, linewidth=0.6,
                        zorder=z, clip_on=False))
    ax.annotate(str(n), (x, y), xytext=(dx, dy - 0.2), textcoords="offset points", ha="center",
                va="center_baseline", fontsize=style.SIZE["tick"], fontweight="bold", color=style.PAPER,
                zorder=z + 1, annotation_clip=False)


def carried_key(ax, x: float, y: float, items: Sequence[tuple[str, str]], gaps: Sequence[float],
                head: str | None = None) -> None:
    """The key of the ribbons, drawn as the ribbons themselves, in one line from (x, y) (inches): for each (kind,
    words) of `items` its drawing and its words, each `gaps` further right than the one before. Kinds: "record"
    (the blue ribbon with the tick of a new version), "inferred" (the dashed green ribbon between its open
    squares), "another" (the knot and the arrow of another gene), "assembly" (the plate and the diamond)."""
    if head:
        ax.text(x, y, head, fontsize=style.SIZE["note"], fontweight="bold", ha="left", va="center", color=style.INK)
    at = x
    for (kind, text), gap in zip(items, gaps):
        at += gap
        if kind == "record":
            ribbon(ax, [at, at + 0.26], [y, y], "record", "path", z=5)
            knot(ax, "version", at + 0.13, y, size=6.2, z=7)
        elif kind == "inferred":
            ribbon(ax, [at + 0.02, at + 0.24], [y, y], "inferred", "path", z=5)
            for px in (at + 0.02, at + 0.24):
                knot(ax, "inferred", px, y, size=4.4, z=7)
        elif kind == "another":
            knot(ax, "merge", at + 0.04, y, size=6.0, z=7)
            ax.plot([at + 0.11, at + 0.21], [y, y], color=style.EVENT, linewidth=1.1, zorder=5,
                    solid_capstyle="butt")
            _arrow_head(ax, _points(ax, at + 0.26, y), 0, 0, 0, style.EVENT, 3.6, 6)
        elif kind == "assembly":
            ax.plot([at, at + 0.26], [y, y], color=style.LANE, linewidth=style.RIBBON["lane"], zorder=4,
                    solid_capstyle="butt")
            ax.plot([at + 0.13] * 2, [y - 0.05, y + 0.05], color=style.HANDOFF, linewidth=style.LINE, zorder=5,
                    dashes=(2.0, 1.6))
            knot(ax, "assembly", at + 0.13, y, size=4.6, z=7)
        else:
            raise ValueError(f"no ribbon {kind!r}")
        ax.text(at + 0.31, y, text, fontsize=style.SIZE["tick"], ha="left", va="center", color=style.INK,
                linespacing=1.05)


def dating_strip(ax, xs: Sequence[float], values: Sequence[float], base: float, height: float, most: float,
                 width: float, least: float | None = None, ring: float = 4.4) -> list[float]:
    """A list dating itself, standing on a rule at height `base`: at each column of `xs` a bar whose height is the
    logarithm of the list's identifiers that the release does not hold (`values`): `height` for `most`, and the
    shortest bar for `least` (default: the smallest count that is not zero), so that the profile is a valley and
    not a comb. Where a release holds every identifier no bar stands: the gap is the list's date, on a grey ground
    the height of the strip, with an open ring on the rule for each such release. The scale is logarithmic
    because the bars beside the gap are a hundredth of the tallest; a strip's label says so. Returns the columns
    of the rings."""
    import math

    some = [v for v in values if v]
    floor = math.log10(least if least else min(some)) - 0.35 if some else 0.0
    top = math.log10(most) - floor if some else 1.0
    rings = [x for x, v in zip(xs, values) if not v]
    pitch = (xs[-1] - xs[0]) / (len(xs) - 1) if len(xs) > 1 else width
    if rings:
        ax.add_patch(Rectangle((min(rings) - pitch / 2, base), max(rings) - min(rings) + pitch, height,
                               facecolor=style.BAND, edgecolor="none", zorder=1))
    ax.plot([xs[0] - pitch / 2, xs[-1] + pitch / 2], [base, base], color=style.SECONDARY, linewidth=0.4, zorder=3)
    for x, v in zip(xs, values):
        if v:
            tall = height * max(math.log10(v) - floor, 0.08 * top) / top
            ax.add_patch(Rectangle((x - width / 2, base), width, tall, facecolor=style.MUTED, edgecolor="none",
                                   zorder=2))
        else:
            knot(ax, "read", x, base + 0.42 * ring / 72, size=ring, z=4)
    return rings


# ---- gene models and molecules -----------------------------------------------------------------------------------


def gene_model(ax, x0: float, x1: float, y: float, start: int, end: int, exons: Sequence[Sequence[int]],
               strand: str, window: tuple[int, int], color: str = style.INK, fill: str | None = None,
               height: float = 6.0, z: float = 3) -> tuple[float, float]:
    """A gene model to scale, as a genome browser draws it: the bases `window` (first, last) span `x0` to `x1` of
    `ax`; the gene is a thin line from its first to its last base at height `y` with a box `height` points tall on
    each exon (a box is at least 0.6 point wide) and small chevrons on the line in the direction of its strand. An
    earlier release's model is drawn in grey under the later one's (`color`). Returns the model's ends."""
    def at(base: float) -> float:
        return x0 + (base - window[0]) / (window[1] - window[0]) * (x1 - x0)

    a, b = at(start), at(end)
    ax.add_line(Line2D([a, b], [y, y], color=color, linewidth=0.6, zorder=z, clip_on=False, solid_capstyle="butt"))
    least = 0.6 * _columns_per_point(ax)
    per_point = _units_per_point_y(ax)
    boxes = []
    for first, last in exons:
        ea, eb = at(first), at(last)
        if eb - ea < least:
            ea, eb = (ea + eb - least) / 2, (ea + eb + least) / 2
        boxes.append((ea, eb))
        ax.add_patch(Rectangle((ea, y - height / 2 * per_point), eb - ea, height * per_point,
                               facecolor=fill or color, edgecolor=color, linewidth=0.3, zorder=z + 0.1,
                               clip_on=False))
    step = 9.0 * _columns_per_point(ax)
    k = a + step / 2
    sign = 1 if strand in ("+", 1, "1") else -1
    clear = 1.4 * _columns_per_point(ax)
    while k < b - step / 4:
        if not any(ea - clear <= k <= eb + clear for ea, eb in boxes):
            _line(ax, [-0.9 * sign, 0.9 * sign, -0.9 * sign], [1.3, 0.0, -1.3], _points(ax, k, y), color, 0.45, z=z)
        k += step
    return a, b


def molecules(ax, x: float, y: float, n: int, each: int, columns: int = 12, color: str = style.INK,
              dx: float = 3.3, dy: float = 2.6, z: float = 4) -> tuple[int, float]:
    """Molecules counted on a gene, as a pile over the data point (x, y): one bead for each `each` molecules (the
    count rounded up to a whole bead), laid in rows of `columns` from the bottom, each row set off by half a bead
    from the one under it, the pile centred on x. A molecule is a short solid stroke with round ends: a dash is an
    inferred link, and a pile shows how many molecules there are, never where on the gene they lie. Returns the
    number of beads and the pile's height in points."""
    beads = max(1, -(-n // each)) if n > 0 else 0
    t = _points(ax, x, y)
    for k in range(beads):
        row, col = divmod(k, columns)
        in_row = min(columns, beads - row * columns)
        px = (col - (in_row - 1) / 2) * dx + (dx / 2 if row % 2 else 0.0)
        ax.add_line(Line2D([px - 0.55, px + 0.55], [row * dy] * 2, transform=t, color=color, linewidth=1.5,
                           zorder=z, clip_on=False, solid_capstyle="round"))
    return beads, ((beads - 1) // columns + 1) * dy if beads else 0.0


# ---- what an answer rests on: the four statements; what a route makes of a case: the verdicts ---------------------

STATEMENTS = {
    "record": ("Ensembl’s gene record", "history"),
    "content": ("the gene that holds its transcripts", "history"),
    "place": ("the gene at its place", "ink"),
    "keys": ("another database’s record that was its own", "external"),
}
"""The four kinds of statement an answer can rest on: its words and the meaning of its hue."""


def statement(ax, kind: str, x: float, y: float, size: float = 1.0, z: float = 5, dx: float = 0.0,
              dy: float = 0.0) -> None:
    """One of the four kinds of statement an answer can rest on (`STATEMENTS`), centred `dx`, `dy` points from the
    data point (x, y), about 22 by 12 points at `size` 1. In each the old gene is in the muted grey, the gene that
    answers in ink, and the statement itself in its hue: `record`, the old id's thread carried to the new one's by
    a curve with the tick of the record; `content`, the old gene's thread ends and a bracket in the hue of the
    record leads over its transcript to the gene that holds it; `place`, two genes one over the other between the
    same two bases (no hue: a fact of position); `keys`, a tag of another database that hangs on the old gene and
    on the new one. Drawn at the head of a band of a figure's opener and small as the label of a row; two of them
    side by side label a situation that takes both."""
    if kind not in STATEMENTS:
        raise ValueError(f"no statement {kind!r}")
    t = Affine2D().scale(size).translate(dx, dy) + _points(ax, x, y)
    ink_, old, blue, green = style.INK, style.MUTED, style.HISTORY, style.EXTERNAL
    lw = 1.1 * max(min(size, 1.4), 0.6)

    def curve(points, color, width, dashes=None, zz=z):
        patch = PathPatch(Path(points, [Path.MOVETO] + [Path.CURVE4] * (len(points) - 1)), transform=t,
                          facecolor="none", edgecolor=color, linewidth=width, zorder=zz, clip_on=False,
                          capstyle="butt")
        if dashes:
            patch.set_linestyle((0, dashes))
        ax.add_patch(patch)

    if kind == "record":
        _line(ax, [-11, -3.5], [3.2, 3.2], t, old, 1.6 * lw, z=z)
        _line(ax, [3.5, 11], [-3.2, -3.2], t, ink_, 1.6 * lw, z=z)
        curve([(-3.5, 3.2), (0, 3.2), (0, -3.2), (3.5, -3.2)], ink_, lw)
        _line(ax, [0, 0], [-3.4, 3.4], t, blue, 1.3 * lw, z=z + 1)
    elif kind == "content":
        _line(ax, [-11, -1.5], [-3.6, -3.6], t, old, 1.6 * lw, z=z)
        _line(ax, [1.5, 11], [-3.6, -3.6], t, ink_, 1.6 * lw, z=z)
        _line(ax, [-1.5, -1.5], [-5.8, -1.4], t, blue, 1.2 * lw, z=z + 1)
        _line(ax, [-6.5, 6.5], [3.6, 3.6], t, style.SECONDARY, 0.7 * lw, z=z)
        for px in (-6.5, 6.5):
            _line(ax, [px, px], [-3.6, 3.6], t, blue, 0.9 * lw, z=z + 1)
            ax.add_patch(Circle((px, 3.6), 1.0, transform=t, facecolor=blue, edgecolor="none", zorder=z + 2,
                                clip_on=False))
    elif kind == "place":
        for py, color in ((3.0, old), (-3.0, ink_)):
            ax.add_patch(Rectangle((-7.5, py - 1.5), 15.0, 3.0, transform=t, facecolor=color, edgecolor="none",
                                   zorder=z, clip_on=False))
        for px in (-7.5, 7.5):
            _line(ax, [px, px], [-6.2, 6.2], t, ink_, 0.5 * max(size, 0.8), z=z + 1, dashes=(1.0, 0.9))
    else:
        _line(ax, [-11, -2.5], [4.8, 4.8], t, old, 1.6 * lw, z=z)
        _line(ax, [2.5, 11], [4.8, 4.8], t, ink_, 1.6 * lw, z=z)
        curve([(-6.5, 4.8), (-6.5, 0.5), (-3.0, -1.5), (-1.6, -2.4)], green, 0.75 * lw, (1.3, 0.9))
        curve([(6.5, 4.8), (6.5, 1.5), (2.0, -0.5), (-1.6, -2.4)], green, 0.75 * lw, (1.3, 0.9))
        tag = Polygon([(-4.4, -3.1), (-2.4, -5.9), (5.0, -5.9), (5.0, -0.3), (-2.4, -0.3)], closed=True,
                      transform=t, facecolor=style.ground("external"), edgecolor=green, linewidth=0.7 * lw,
                      zorder=z + 1, clip_on=False, joinstyle="round")
        tag.set_gid("ground:external:the tag of another database’s record")
        ax.add_patch(tag)
        ax.add_patch(Circle((-2.3, -3.1), 0.75, transform=t, facecolor=style.PAPER, edgecolor=green,
                            linewidth=max(0.5 * lw, 0.35), zorder=z + 2, clip_on=False))


def tie(ax, kind: str, x0: float, x1: float, y: float) -> None:
    """The tie of one kind of statement (`STATEMENTS`) between a gene at an old release and the gene of the release
    asked, from x0 to x1 at height y: Ensembl's gene record a stroke with the tick of a recorded link; the
    transcripts three thin strokes in the hue of the record; the place a dotted stroke in ink; another database's
    record a dashed stroke in the external hue between the open squares of an external identifier."""
    if kind not in STATEMENTS:
        raise ValueError(f"no statement {kind!r}")
    if kind == "record":
        ax.plot([x0, x1], [y, y], color=style.INK, linewidth=style.THREAD["path"], zorder=4, solid_capstyle="butt")
        knot(ax, "version", x1 - 0.3, y, size=7.0)
    elif kind == "content":
        for dy in (-0.022, 0.0, 0.022):
            ax.plot([x0, x1], [y + dy] * 2, color=style.HISTORY, linewidth=0.7, zorder=4, solid_capstyle="butt")
    elif kind == "place":
        ax.plot([x0, x1], [y, y], color=style.INK, linewidth=style.THREAD["focus"], zorder=4, dashes=(1.0, 1.4))
    else:
        ax.plot([x0 + 0.03, x1 - 0.03], [y, y], color=style.EXTERNAL, linewidth=style.THREAD["focus"], zorder=4,
                dashes=(2.2, 1.4))
        knot(ax, "inferred", x0 + 0.03, y)
        knot(ax, "inferred", x1 - 0.03, y)


VERDICTS = {"right": "on the right gene", "lost": "lost", "another": "on another gene"}
"""What a route makes of a case, and its words: the answer (a filled square in ink), no gene to answer with (a
dashed open square), an answer on another gene (a filled square in the hue of another gene)."""


def verdict(ax, kind: str, x: float, y: float, size: float = 4.6) -> None:
    """The mark of a route's verdict on a case (`VERDICTS`) at (x, y): the cells of a verdict matrix (routes by
    cases), and the marks of a join. The three differ in shape and fill as well as hue."""
    if kind not in VERDICTS:
        raise ValueError(f"no verdict {kind!r}")
    if kind == "another":
        h = 0.36 * size
        ax.add_patch(Rectangle((-h, -h), 2 * h, 2 * h, transform=_points(ax, x, y), facecolor=style.HARM,
                               edgecolor="none", zorder=6, clip_on=False))
    else:
        knot(ax, "answer" if kind == "right" else "none", x, y, size=size)


def fills(fig, left: float, top: float, items: Sequence[tuple[str, str]], pitch: float = 0.2) -> float:
    """The key of a bar's fills, its top left corner at (`left`, `top`) inches: for each (kind, words) a swatch as
    `rows` fills a bar ("record": the hue of Ensembl's record, solid; "inferred": the hue of an inference,
    hatched on its tint; "none": the grey of a route that reads no history; "harm": the thin bar of an answer on
    another gene) and its words. Returns the height under it."""
    w, h = fig.get_size_inches()
    y = top
    for kind, words in items:
        lines = words.count("\n") + 1
        box_h = 0.03 if kind == "harm" else 0.07
        face = {"record": style.HISTORY, "harm": style.HARM, "none": style.MUTED,
                "inferred": style.ground("inferred")}[kind]
        fig.add_artist(Rectangle((left / w, (y - 0.047 - box_h / 2) / h), 0.16 / w, box_h / h,
                                 transform=fig.transFigure, linewidth=0.0 if kind != "inferred" else 0.5,
                                 facecolor=face, edgecolor=style.EXTERNAL if kind == "inferred" else "none",
                                 hatch="//////" if kind == "inferred" else None))
        _text(fig, left + 0.22, y, words, style.SIZE["note"], color=style.SECONDARY)
        y -= style.LEAD["note"] * lines + 0.025
    return y


# ---- further forms: a page's rows, a labelled verdict matrix, a unit chart, paired rows on a log axis, a slope -----


def listing(ax, x: float, y: float, width: float, head: str, sub: str | None, rows: Sequence[tuple[str, str]], *,
            pitch: float = 0.069, top: float = 0.17, foot: float = 0.045, split: float = 0.63,
            grounds: Mapping[int, tuple[str, str]] | None = None, framed: Sequence[int] = (),
            bold: Sequence[int] = (), z: float = 3) -> list[float]:
    """A gene list as a page with its rows written on it, its lower left corner at (x, y) (inches): `head` in bold
    and `sub` in grey over a rule, then each of `rows` (identifier, name) on a line `pitch` apart, the identifier
    in grey and the name `split` inches from the page's edge (in ink and bold for the rows of `bold`). `grounds`
    gives a row its ground (row to (meaning, the words on the picture that say the same): `tinted`), `framed` a
    frame in ink (the row a picture leads with). Returns the rows' heights, for a join beside the page
    (`join`)."""
    height = top + len(rows) * pitch + foot
    page(ax, x, y, width, height, z=z)
    ax.text(x + 0.045, y + height - 0.025, head, fontsize=style.SIZE["tick"], fontweight="bold", va="top",
            ha="left", color=style.INK, zorder=z + 2)
    if sub:
        ax.text(x + 0.045, y + height - 0.1, sub, fontsize=style.SIZE["small"], va="top", ha="left",
                color=style.SECONDARY, zorder=z + 2)
    ax.plot([x + 0.04, x + width - 0.04], [y + height - top + 0.008] * 2, color=style.HAIRLINE,
            linewidth=style.LINE, zorder=z + 2)
    ys = [y + height - top - (k + 0.5) * pitch for k in range(len(rows))]
    for k, (identifier, name) in enumerate(rows):
        if grounds and k in grounds:
            tinted(ax, x + 0.012, ys[k] - pitch / 2, width - 0.024, pitch, grounds[k][0], grounds[k][1], z=z + 1)
        if k in framed:
            ax.add_patch(Rectangle((x + 0.012, ys[k] - pitch / 2), width - 0.024, pitch, facecolor="none",
                                   edgecolor=style.INK, linewidth=0.8, zorder=z + 3))
        strong = k in bold
        ax.text(x + 0.045, ys[k], identifier, fontsize=style.SIZE["small"], va="center_baseline", ha="left",
                color=style.SECONDARY, zorder=z + 2)
        ax.text(x + split, ys[k], name, fontsize=style.SIZE["small"], va="center_baseline", ha="left",
                color=style.INK if strong else style.SECONDARY, zorder=z + 2,
                fontweight="bold" if strong else "normal")
    return ys


NOT_JUDGED = "not judged"
"""What a cell, a column or a count says where nothing judged it: never an empty cell that reads as zero."""


def verdicts(ax, x: float, y: float, cases: Sequence[str], routes: Sequence[tuple[str, str | None, bool | None]],
             cells: Sequence[Sequence[str | None]], *, dx: float = 1.0, dy: float = 0.11,
             counts: Sequence[Sequence[str | None]] | None = None, size: float = 4.8, key: bool = True) -> None:
    """A labelled verdict matrix on a blank axis in inches: routes by cases, one verdict each. The first column's
    marks stand at `x`, each further column `dx` right; the head of each column (`cases`) stands over it at `y`;
    each of `routes` (its words, its kind of route or None, whether it reads the list at its date) is a row `dy`
    under the one before, its label right of nothing and left of `x` with its route mark; `cells[row][column]` is
    the verdict (`VERDICTS`), drawn by `verdict`, with `counts[row][column]` beside it; a cell that is None was
    not judged and says so. With `key` the three verdicts are named once, right of the last column."""
    for c, words in enumerate(cases):
        ax.text(x + c * dx - 0.04, y, words, fontsize=style.SIZE["tick"], fontweight="bold", ha="left",
                va="center", color=style.INK)
    for r, (label, kind, dated) in enumerate(routes):
        yy = y - (r + 1) * dy - 0.02
        ax.plot([x - 0.06, x + (len(cases) - 1) * dx + 0.7], [yy - dy / 2] * 2, color=style.HAIRLINE,
                linewidth=0.4, zorder=1)
        at = x - 0.1
        if kind:
            mark(ax, x - 0.12, yy, kind, dated, 3.0)
            at = x - 0.19
        ax.text(at, yy, label, fontsize=style.SIZE["tick"], ha="right", va="center", color=style.INK,
                fontweight="bold" if kind == "idtrack" else "normal")
        for c in range(len(cases)):
            cell = cells[r][c]
            if cell is None:
                ax.text(x + c * dx - 0.04, yy, NOT_JUDGED, fontsize=style.SIZE["small"], ha="left", va="center",
                        color=style.SECONDARY)
                continue
            verdict(ax, cell, x + c * dx, yy, size=size)
            if counts and counts[r][c]:
                ax.text(x + c * dx + 0.09, yy, counts[r][c], fontsize=style.SIZE["small"], ha="left",
                        va="center", color=style.INK)
    if key:
        kx = x + (len(cases) - 1) * dx + 0.82
        for k, (kind_, words) in enumerate(VERDICTS.items()):
            yy = y - (k + 1) * dy - 0.02
            verdict(ax, kind_, kx, yy, size=size)
            ax.text(kx + 0.09, yy, words, fontsize=style.SIZE["small"], ha="left", va="center",
                    color=style.SECONDARY)


UNITS = ("ink", "record", "inferred", "another", "assembly", "grey", "light", "open")
"""How a unit of a unit chart is drawn: in ink (the subset a panel counts), in the hue of what an answer rests on
(`record`; `inferred`: an open mark in the external hue, never a solid one; `another`: on another gene;
`assembly`), in one of two greys (the rest), or open (a unit that fails what the others hold)."""


def units(ax, x: float, y: float, groups: Sequence[tuple[int, str, str]], *, columns: int = 36,
          pitch: float = 0.046, size: float = 0.033, sheet: bool = False, key: str | None = "right",
          key_pitch: float = 0.1) -> tuple[float, float]:
    """A unit chart on a blank axis in inches: one mark per unit (a series, a list, an identifier; up to a few
    hundred), laid row by row from the top left corner (x, y), `columns` to a row, `pitch` apart. `groups` are
    (count, how, words) in the order drawn: the subset a panel counts first, in ink or in the hue of what its
    answers rest on, the rest in the two greys (`UNITS`). With `sheet` each unit is the upright mark of a gene
    list, else a square. Each group is named once with its count (`key`: "right" of the chart, "under" it, or
    None), so that a share of a small denominator is seen as countable things. Returns the chart's right edge and
    its foot."""
    fills = {"ink": (style.INK, style.INK), "record": (style.HISTORY, style.HISTORY),
             "inferred": (style.PAPER, style.EXTERNAL), "another": (style.EVENT, style.EVENT),
             "assembly": (style.HANDOFF, style.HANDOFF), "grey": (style.MUTED, style.MUTED),
             "light": (style.SPINES[1], style.SPINES[1]), "open": (style.PAPER, style.SECONDARY)}
    w = size * (0.62 if sheet else 1.0)

    def unit(px: float, py: float, how: str) -> None:
        face, edge = fills[how]
        ax.add_patch(Rectangle((px - w / 2, py - size / 2), w, size, facecolor=face, edgecolor=edge,
                               linewidth=0.5 if face == style.PAPER else 0.0, zorder=3))

    k = 0
    for count, how, _ in groups:
        if how not in fills:
            raise ValueError(f"no unit {how!r} (one of {', '.join(UNITS)})")
        for _ in range(count):
            row, col = divmod(k, columns)
            unit(x + (col + 0.5) * pitch, y - (row + 0.5) * pitch, how)
            k += 1
    total_rows = (k - 1) // columns + 1 if k else 0
    right, foot = x + min(k, columns) * pitch, y - total_rows * pitch
    if key:
        for i, (count, how, words) in enumerate(groups):
            kx, ky = (right + 0.1, y - (i + 0.5) * key_pitch) if key == "right" else \
                (x + 0.02, foot - (i + 0.6) * key_pitch)
            unit(kx, ky, how)
            label = ax.text(kx + 0.06, ky, count_text(count), fontsize=style.SIZE["tick"], fontweight="bold",
                            ha="left", va="center", color=style.INK)
            wide = label.get_window_extent(ax.figure.canvas.get_renderer()).width / ax.figure.dpi
            ax.text(kx + 0.06 + wide + 0.035, ky, words, fontsize=style.SIZE["tick"], ha="left", va="center",
                    color=style.INK)
    return right, foot


def count_text(n: float) -> str:
    """A whole number as the registry prints a count."""
    return count(n)


@dataclass
class Pair:
    """One row of `paired`: one task in its own unit.

    `label` its words; `unit` what is counted (rows, genes, names: written at the right); `usual` and `idtrack`
    the two values on the panel's axis (a share lost, a share not read: the usual route, and one call), with
    `usual_text` and `idtrack_text` the counts as printed; `between` a value for existing sources read in turn
    (a small tick on the line); `harm` IDTrack's answers on another gene, as printed (None: not judged);
    `case` a small inline case under the label, (what was written, what it is today): an old name, an arrow,
    today's name with its id."""

    label: str
    unit: str
    usual: float | None
    idtrack: float | None
    usual_text: str = ""
    idtrack_text: str = ""
    between: float | None = None
    harm: str | None = None
    case: tuple[str, str] | None = None


def paired(ax, items: Sequence[Pair], *, limits: tuple[float, float], ticks: Sequence[float],
           xlabel: str | None = None, label_width: float = 110.0, as_percent: bool = True,
           columns: Mapping[str, tuple[float, str]] | None = None, show_harm: bool = False,
           factor: bool = False) -> list[float]:
    """Paired rows on a logarithmic axis: per row one task in its own unit, the usual route (the open grey diamond)
    and one call (the ink dot) joined by a line, an optional small tick for existing sources read in turn; right of
    the axis the row's unit and the two counts. The axis is logarithmic because the tasks' values span orders of
    magnitude and the point of a row is a ratio; its ticks (`ticks`, within `limits`) are labelled with plain
    numbers. A value that was not judged is not drawn and says so; a value of zero stands at the axis's left end
    beyond a break. The heads of the routes' columns are the caller's (`columns`: name to (offset in points,
    head); no route's head is printed by default). With `factor` a further column gives, in bold, the factor between the two values (a number
    derived from two printed ones: asked for only where the paper states it); with `show_harm` a column gives one
    call's answers on another gene, an orange mark under its dot where there are any. Returns the rows' heights."""
    n = len(items)
    ax.set_xscale("log")
    ax.set_xlim(*limits)
    ax.set_ylim(0, n)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", left=False, labelleft=False)
    ax.set_xticks(list(ticks))
    ax.set_xticklabels([(percent(t, 0) if t >= 0.01 else percent(t, 2 if t < 0.001 else 1)) if as_percent
                        else f"{t:g}" for t in ticks])
    ax.minorticks_off()
    if xlabel:
        ax.set_xlabel(xlabel)
    style.quiet(ax)
    default = {"unit": (8.0, ""), "usual": (62.0, ""), "idtrack": (96.0, ""), "factor": (124.0, ""),
               "harm": (158.0, "another\ngene")}
    cols = {**default, **(columns or {})}
    lo, hi = limits
    ys = []
    for k, item in enumerate(items):
        yc = n - k - 0.5
        ys.append(yc)
        ax.plot([lo, hi], [yc, yc], color=style.HAIRLINE, linewidth=0.4, zorder=1)
        ly = yc + (0.22 if item.case else 0.0)
        ax.annotate(item.label, (lo, ly), xytext=(-6, 0), textcoords="offset points", ha="right", va="center",
                    fontsize=style.SIZE["label"], color=style.INK, annotation_clip=False)
        if item.case:
            ax.annotate(f"{item.case[0]}  →  {item.case[1]}", (lo, yc - 0.28), xytext=(-6, 0),
                        textcoords="offset points", ha="right", va="center", fontsize=style.SIZE["small"],
                        color=style.SECONDARY, annotation_clip=False)

        def place(v: float | None) -> float | None:
            if v is None:
                return None
            return lo if v <= 0 else min(max(v, lo), hi)

        a, b = place(item.usual), place(item.idtrack)
        if a is not None and b is not None:
            ax.plot([a, b], [yc, yc], color=style.SECONDARY, linewidth=style.THREAD["focus"], zorder=2,
                    solid_capstyle="butt")
        if item.between is not None:
            t = _points(ax, place(item.between), yc)
            _line(ax, [0, 0], [-2.6, 2.6], t, style.SECONDARY, 0.9, z=3)
        if a is not None:
            mark(ax, a, yc, "usual", False, 4.2)
        if b is not None:
            mark(ax, b, yc, "idtrack", True, 4.0)
            if show_harm and item.harm not in (None, "0"):
                ax.add_patch(Rectangle((-1.5, -6.3), 3.0, 2.2, transform=_points(ax, b, yc), facecolor=style.HARM,
                                       edgecolor="none", zorder=3, clip_on=False))
        for v in (item.usual, item.idtrack):
            if v is not None and v <= 0:
                _break_mark(ax, lo * 1.12, yc, style.SECONDARY)
        ratio_text = ""
        if factor and item.usual and item.idtrack and item.idtrack > 0:
            ratio = item.usual / item.idtrack
            ratio_text = "×" + (f"{ratio:,.0f}" if ratio >= 10 else f"{ratio:.1f}")
        texts = (("unit", item.unit, style.SECONDARY, "left", "normal"),
                 ("usual", item.usual_text if item.usual is not None else NOT_JUDGED, style.INK, "right",
                  "normal"),
                 ("idtrack", item.idtrack_text if item.idtrack is not None else NOT_JUDGED, style.INK, "right",
                  "normal"),
                 ("factor", ratio_text, style.INK, "right", "bold"))
        if show_harm:
            texts += (("harm", item.harm if item.harm is not None else NOT_JUDGED,
                       style.INK if item.harm is not None else style.SECONDARY, "right", "normal"),)
        for name, text, colour, ha, weight in texts:
            if text:
                small = text == NOT_JUDGED
                ax.annotate(text, (hi, yc), xytext=(cols[name][0], 0), textcoords="offset points", ha=ha,
                            va="center", fontsize=style.SIZE["small" if small else "tick"],
                            color=style.SECONDARY if small else colour, fontweight=weight, annotation_clip=False)
    for name in ("usual", "idtrack") + (("factor",) if factor else ()) + (("harm",) if show_harm else ()):
        if cols[name][1]:
            ax.annotate(cols[name][1], (hi, n), xytext=(cols[name][0], 2.5), textcoords="offset points",
                        ha="right", va="bottom", fontsize=style.SIZE["small"], color=style.SECONDARY,
                        annotation_clip=False, linespacing=1.0)
    return ys


def slope(ax, items: Sequence[tuple[str, float, float]], *, heads: tuple[str, str],
          kinds: tuple[str, str] = ("usual", "idtrack"), dated: tuple[bool | None, bool | None] = (False, True),
          lead: Sequence[int] = (), as_percent: bool = True, decimals: int = 0) -> None:
    """A paired slope: the same things (lists, datasets) read by two routes. Each of `items` (its words, its value
    under the first route, its value under the second) is a line from the first route's column to the second's,
    with each route's mark at its end (`kinds`, `dated`: filled where the route reads the list at its date); the
    routes are named over their columns (`heads`); the items of `lead` are in ink and labelled with their values,
    the others in the muted grey. The y axis starts where the caller sets it and is drawn."""
    ax.set_xlim(-0.35, 1.35)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(list(heads), fontsize=style.SIZE["small"])
    ax.tick_params(axis="x", length=0)
    ax.spines["bottom"].set_visible(False)
    style.quiet(ax)
    fmt = (lambda v: percent(v, decimals)) if as_percent else (lambda v: f"{v:g}")
    for k, (label, a, b) in enumerate(items):
        strong = k in lead
        colour = style.INK if strong else style.MUTED
        ax.plot([0, 1], [a, b], color=colour, linewidth=style.THREAD["focus" if strong else "context"],
                zorder=3 if strong else 2, solid_capstyle="round")
        mark(ax, 0, a, kinds[0], dated[0], 3.2, color=colour)
        mark(ax, 1, b, kinds[1], dated[1], 3.2, color=colour)
        if strong:
            ax.annotate(f"{label} {fmt(a)}", (0, a), xytext=(-5, 0), textcoords="offset points", ha="right",
                        va="center", fontsize=style.SIZE["small"], color=style.INK, annotation_clip=False)
            ax.annotate(fmt(b), (1, b), xytext=(5, 0), textcoords="offset points", ha="left", va="center",
                        fontsize=style.SIZE["small"], color=style.INK, fontweight="bold", annotation_clip=False)
