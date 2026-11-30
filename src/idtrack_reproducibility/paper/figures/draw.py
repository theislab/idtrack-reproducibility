"""The visual vocabulary of the paper's figures: the release axis, an identifier as a thread along it, and one glyph
for each thing that can happen to an identifier (docs/paper.md, "The vocabulary").

The drawing is the web app's (idtrack-web `web/DESIGN.md`, "The figure grammar"), set for print: time runs left to
right, every release shown is one column of the same width (`Releases`), a stretch of releases left out is a break
(two slanted strokes) on the axis and on every thread that crosses it, and a change of genome assembly is a dashed
hairline with the assembly's name over it. An identifier is a thread: a line in ink at one of three weights
(`style.THREAD`). Hue lives at the knots alone, and each kind of step has its own glyph in the hue of its meaning
(`style`):

| glyph | what happens | hue |
| --- | --- | --- |
| an open ring | the identifier asked, at the release it is read at | ink |
| a tick across the thread | a new version | history |
| a tick across the curve from one thread to the next | a replacement | history |
| a disc where a thread forks | a split | event |
| a disc where threads join | a merge | event |
| a bar across the thread's end | a retirement: the identifier leaves Ensembl | history |
| a dashed curve between open squares with a dot, the name it passes through beside it | a link inferred through an external identifier or name | external |
| an open diamond on the thread | a change of genome assembly | handoff |
| an arrow from one thread to another, carrying a name | the swap: a name passes from one gene to another | event |
| a filled square | the answer (in the external hue where it is another database's identifier) | ink or external |
| a dashed open square | no identifier to answer with | ink |

Every glyph is drawn in points around a point of the axis's data (`knot`), so that it keeps its shape on any axis,
and each can also be drawn small on its own as the label of a row or a column (`glyph`). The steps that join
threads (`replacement`, `split`, `merge`, `inferred`, `swap`) draw their curves in data units between columns.

The forms a panel may take, each with its function (docs/paper.md, "The forms of a panel"):

| form | what it shows | drawn by |
| --- | --- | --- |
| a heading | the panel's letter, its bold title that states the finding with its number, a grey note under it | `heading`, `words`, `note` |
| rows | routes or things as rows: a bar from zero (or a mark on an axis marked as not from zero), an answer on another gene as a thin orange bar under it, values in aligned columns | `rows`, `Row` |
| the ground | a panel whose x is time: the release axis with its years and assemblies, and on it marks, ranges, tallies and profiles | `ground`, `pile`, `span`, `tally` |
| a series | a route's values along an axis, its mark at every point, labelled at its end | `series`, `direct_labels` |
| a drawing | line art in ink and greys: the glyphs, a gene list, the three ways of reading a list in time, and the overview of the space an identifier lives in | `glyph`, `sheet`, `when`, `space` |
| an awaited panel | the frame, the axes and the title of a panel whose table does not exist yet | `awaiting` |
"""
from __future__ import annotations

import re
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field

from matplotlib.lines import Line2D
from matplotlib.patches import Circle, PathPatch, Polygon, Rectangle
from matplotlib.path import Path
from matplotlib.transforms import Affine2D, ScaledTranslation

from idtrack_reproducibility.paper import values as V
from idtrack_reproducibility.paper.figures import style

__all__ = ["BLANK", "GLYPHS", "KNOT", "Releases", "Row", "apart", "assembly_change", "awaiting", "direct_labels",
           "glyph", "ground", "heading", "inferred", "ink", "knot", "mark", "merge", "note", "percent", "pile",
           "release_axis", "release_context", "replacement", "retirement", "rows", "rule", "series", "sheet",
           "space", "span", "split", "swap", "tally", "thread", "version", "when", "words"]

KNOT = 5.0
"""The height of a knot on a thread (pt)."""
YEAR_ROOM = 16.0
"""The least distance (pt) between the centres of two years under the release axis; a year that would stand
closer to the one before it is left out (the next year shown says where time has got to)."""
GLYPHS = {
    "read": ("the identifier asked", "ink"),
    "version": ("a new version", "history"),
    "replacement": ("a replacement", "history"),
    "split": ("a split", "event"),
    "merge": ("a merge", "event"),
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


def _break_mark(ax, x: float, y: float, color: str, lw: float = style.LINE) -> None:
    """Two slanted strokes across a line at (x, y): a stretch of releases left out."""
    t = _points(ax, x, y)
    for dx in (-1.1, 1.1):
        _line(ax, [dx - 1.0, dx + 1.0], [-2.2, 2.2], t, color, lw, z=6)


def release_axis(ax, scale: Releases, y: float, years: Mapping[int, int] | None = None,
                 assemblies: Iterable[tuple[int, str]] = (), top: float | None = None, labels: str = "all") -> None:
    """The release axis at height `y`: a rule with a tick per release, the release under it (`labels`: "all",
    "fives" for every fifth, "ends" for the first and last and every tenth, "none"), the year under the first
    release shown of each year
    (`years`: release to year) where it keeps `YEAR_ROOM` from the year before it, a break where releases are left out, and for each (release, name) of `assemblies` a
    dashed hairline from the axis up to `top` at the step into that release, with the assembly's name over it and
    the glyph of a change of assembly (an open diamond in its hue) on the axis."""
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
    for r in scale.shown:
        x = scale.x(r)
        _line(ax, [0, 0], [0, -2.0], _points(ax, x, y), style.SECONDARY, style.LINE, z=3)
        if labels == "all" or (labels == "fives" and r % 5 == 0) or \
                (labels == "ends" and (r in (scale.shown[0], scale.shown[-1]) or r % 10 == 0)):
            ax.annotate(str(r), (x, y), xytext=(0, -3.2), textcoords="offset points", ha="center", va="top",
                        fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
        year = (years or {}).get(r)
        # a year under the first release of that year shown, where it keeps clear of the year before it
        if year is not None and year not in seen_years:
            seen_years.add(year)
            if (x - last_year_at) * points_per_unit >= YEAR_ROOM:
                last_year_at = x
                ax.annotate(str(year), (x, y), xytext=(0, -9.6), textcoords="offset points", ha="center",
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

BLANK = "___"
"""What a title prints for a number whose table is awaited."""
_KEY = re.compile(r"\{([a-z][a-z0-9_]*(?:\.[a-z0-9_]+)+)\}")


def words(template: str, values=None) -> str:
    """`template` with every `{key}` replaced by the plain text of the registry's value of that key
    (`paper.numbers.registry`), or by `BLANK` where the key is not registered (its table is awaited), so that a
    panel's words and the paper's prose read the same number."""
    def one(match: re.Match[str]) -> str:
        key = match.group(1)
        registered = getattr(values, "values", values) or {}
        return registered[key].plain if key in registered else BLANK

    return _KEY.sub(one, template)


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
    """The time at which a route reads a list, drawn as a release axis in small, centred `dx` points right of
    (x, y): `today` (one mark on the last release), `every` (a mark on every release) or `dated` (one mark on the
    list's own release, before the last). Used as the label of a row."""
    if kind not in ("today", "every", "dated"):
        raise ValueError(f"no reading {kind!r}")
    t = Affine2D().translate(dx, 0) + _points(ax, x, y)
    w = width / 2
    _line(ax, [-w, w], [0, 0], t, style.SECONDARY, style.LINE, z=4)
    ticks = [-w + i * (2 * w / 5) for i in range(6)]
    for tx in ticks:
        _line(ax, [tx, tx], [0, -1.3], t, style.SECONDARY, style.LINE, z=4)
    at = {"today": ticks[-1:], "every": ticks, "dated": ticks[2:3]}[kind]
    for tx in at:
        ax.add_patch(Circle((tx, 1.6), 1.05, transform=t, facecolor=style.INK, edgecolor="none", zorder=5,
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
           years: bool = True, top: float | None = None) -> Releases:
    """The recurring ground of every panel whose x is time: the release axis of the releases `first` to `last` at
    height `y` of `ax`, each release one column, with the years under it and, where `organism` is given, the
    changes of that organism's genome assembly as dashed hairlines up to `top`. Sets the axis's x limits and
    returns the scale (`Releases`) on which the panel draws."""
    shown = list(range(first, last + 1))
    scale = Releases(shown)
    x0, x1 = scale.span
    ax.set_xlim(x0, x1)
    year_of, first_name, changes = release_context(organism or "homo_sapiens", shown)
    release_axis(ax, scale, y, years=year_of if years else None, assemblies=changes if organism else (), top=top,
                 labels=labels)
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
    and value in bold; `parts` the part of the bar that rests on Ensembl's record (blue) or on an inference (green, hatched),
    [(share, "record" | "inferred"), ...], drawn from zero over the bar's own grey;
    `reading` the time at which the route reads the list ("today", "every", "dated": `when`), drawn before the
    label."""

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


def rows(ax, items: Sequence[Row], *, limits: tuple[float, float] = (0.0, 1.0), as_percent: bool = True,
         decimals: int = 0, zero: bool = True, ceiling: tuple[float, str] | None = None,
         columns: Mapping[str, tuple[float, str]] | None = None, xlabel: str | None = None,
         ticks: Sequence[float] | None = None, harm_scale: float | None = None,
         label_width: float = 90.0, axis: bool = True) -> list[float]:
    """Draw `items` as rows of `ax`, the first at the top.

    With `zero` each row is a bar from zero to its value in the grey of its kind of route, with its interval as a
    whisker and, under it, a thin orange bar from zero to its harm on the same scale. Without `zero` the axis does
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
        ly = yc + (0.2 if r.sub else 0.0)
        ax.annotate(r.label, (lo, ly), xytext=(at, 0), textcoords="offset points", ha="right", va="center",
                    fontsize=style.SIZE["label"], color=style.INK, fontweight=weight, annotation_clip=False)
        if r.sub:
            ax.annotate(r.sub, (lo, yc - 0.24), xytext=(at, 0), textcoords="offset points", ha="right", va="center",
                        fontsize=style.SIZE["small"], color=style.SECONDARY, annotation_clip=False)
        # the bar or the mark
        if r.value is not None:
            if zero:
                top, bottom = yc + 0.30, yc - 0.10
                if r.parts:
                    ax.add_patch(Rectangle((0.0, bottom), r.value, top - bottom, facecolor=style.MUTED,
                                           edgecolor="none", zorder=2))
                    start = 0.0
                    for share, rests in r.parts:
                        solid = rests == "record"
                        ax.add_patch(Rectangle((start, bottom), share, top - bottom, zorder=3,
                                               facecolor=style.HISTORY if solid else style.PAPER,
                                               edgecolor="none" if solid else style.EXTERNAL,
                                               hatch=None if solid else "//////", linewidth=0.0 if solid else 0.5))
                        start += share
                else:
                    ax.add_patch(Rectangle((0.0, bottom), r.value, top - bottom, facecolor=grey, edgecolor="none",
                                           zorder=2))
                if r.low is not None and r.high is not None:
                    ax.plot([r.low, r.high], [yc + 0.10] * 2, color=style.INK if r.kind != "idtrack" else
                            style.MUTED, linewidth=style.LINE, zorder=4, solid_capstyle="butt")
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


# ---- the overview: the space an identifier lives in, and a path through it ----------------------------------------


def space(ax, first: int = 72, last: int = 115, lists: Sequence[tuple[int, int]] = ((83, 84), (92, 93)),
          organism: str = "homo_sapiens") -> None:
    """The paper's overview, drawn on a blank axis whose data units are inches: the space an identifier lives in
    and a path through it. A plane seen from above and the side: along its front edge the release axis (when), in
    its depth one lane per database (where), over it the planes of transcripts and proteins (what). Two gene lists
    hover over the plane at the releases their identifiers fit (`lists`: the first and last release of each; by
    whom: an annotation or a person); each identifier is read at that date (an open ring), carried along Ensembl's
    record (the thread, with a new version, a merge, a change of assembly) to the release asked, and answered (a
    filled square), in another database where that is asked. A schematic: its identifiers are no records."""
    x0, y0, cw, sx, sy, lift = 1.02, 0.43, 0.0668, 0.2, 0.12, 0.1
    lanes = (("Ensembl gene id", 0.0), ("symbol", 1.55), ("NCBI gene id", 2.4), ("protein accession", 3.25))
    depth = 3.75

    def px(release: float, d: float) -> float:
        return x0 + (release - first) * cw + d * sx

    def py(d: float, layer: int = 0) -> float:
        return y0 + d * sy + layer * lift

    span_x = (first - 0.5, last + 0.5)
    # the plane of genes, and over it the planes of transcripts and proteins
    corners = [(px(span_x[0], 0), py(0)), (px(span_x[1], 0), py(0)), (px(span_x[1], depth), py(depth)),
               (px(span_x[0], depth), py(depth))]
    ax.add_patch(Polygon(corners, closed=True, facecolor=style.TINTS["grey"], edgecolor=style.MUTED,
                         linewidth=style.LINE, zorder=0, joinstyle="round"))
    for layer, name in ((1, "transcripts"), (2, "proteins")):
        edge = [(px(span_x[0], depth), py(depth, layer)), (px(span_x[1], depth), py(depth, layer)),
                (px(span_x[1], 0), py(0, layer))]
        ax.plot(*zip(*edge), color=style.MUTED, linewidth=style.LINE, zorder=1, solid_joinstyle="round")
        ax.plot([px(span_x[1], 0)] * 2, [py(0, layer - 1), py(0, layer)], color=style.HAIRLINE, linewidth=style.LINE)
        ax.text(px(span_x[1], 0) + 0.04, py(0, layer), name, fontsize=style.SIZE["small"], va="center", ha="left",
                color=style.SECONDARY)
    ax.text(px(span_x[1], 0) + 0.04, py(0), "what: genes", fontsize=style.SIZE["small"], va="center", ha="left",
            color=style.SECONDARY)
    # the lanes of the databases, in the plane's depth
    for name, d in lanes:
        ax.plot([px(span_x[0], d), px(span_x[1], d)], [py(d)] * 2, color=style.HAIRLINE, linewidth=style.LINE,
                zorder=1)
        ax.text(px(span_x[0], d) - 0.05, py(d), name, fontsize=style.SIZE["tick"], va="center", ha="right",
                color=style.INK)
    # the release axis on the front edge
    shown = list(range(first, last + 1))
    years, _, changes = release_context(organism, shown)
    seen: set[int] = set()
    for r in shown:
        ax.plot([px(r, 0)] * 2, [py(0), py(0) - 0.025], color=style.SECONDARY, linewidth=style.LINE, zorder=3)
        if r % 5 == 0:
            ax.text(px(r, 0), py(0) - 0.04, str(r), fontsize=style.SIZE["small"], va="top", ha="center",
                    color=style.SECONDARY)
        if years.get(r) not in seen and years.get(r, 0) % 2 == 1:
            ax.text(px(r, 0), py(0) - 0.125, str(years[r]), fontsize=style.SIZE["small"], va="top", ha="center",
                    color=style.MUTED)
        seen.add(years.get(r))
    for release, name in changes:
        ax.plot([px(release - 0.5, 0), px(release - 0.5, depth)], [py(0), py(depth)], color=style.MUTED,
                linewidth=style.LINE, dashes=(2.0, 1.6), zorder=1)
        knot(ax, "assembly", px(release - 0.5, 0), py(0), size=4.4)
        ax.text(px(release - 0.5, 0.42) + 0.04, py(0.42), name, fontsize=style.SIZE["small"], va="center",
                ha="left", color=style.SECONDARY)
    # Ensembl's record on the lane of gene ids: a gene's thread, a second one that merges into it
    older, newer = lists[0], lists[1]
    read_a, read_b = older[1], newer[1]
    merge_at = min(last - 7, read_b + 9)
    ax.plot([px(first, 0), px(read_a, 0)], [py(0)] * 2, color=style.SECONDARY, linewidth=style.THREAD["context"],
            zorder=3)
    ax.plot([px(read_a, 0), px(last, 0)], [py(0)] * 2, color=style.INK, linewidth=style.THREAD["path"], zorder=4,
            solid_capstyle="butt")
    ax.plot([px(first + 6, 0.62), px(merge_at - 1.2, 0.62)], [py(0.62)] * 2, color=style.SECONDARY,
            linewidth=style.THREAD["context"], zorder=3)
    _curve(ax, px(merge_at - 1.2, 0.62), py(0.62), px(merge_at, 0), py(0), color=style.SECONDARY,
           lw=style.THREAD["context"], z=3)
    knot(ax, "merge", px(merge_at, 0), py(0))
    for at in (read_a + 4.5, merge_at + 4.5):
        knot(ax, "version", px(at, 0), py(0))
    for release, _ in changes:
        knot(ax, "assembly", px(release - 0.5, 0), py(0))
    # the gene's symbol on its lane: one name until the gene is renamed, another after
    renamed = (read_a + read_b) / 2 + 1
    d_symbol = lanes[1][1]
    for a, b in ((first, renamed - 0.6), (renamed + 0.6, last)):
        ax.plot([px(a, d_symbol), px(b, d_symbol)], [py(d_symbol)] * 2, color=style.SECONDARY,
                linewidth=style.THREAD["context"], zorder=3)
    for at, name in ((renamed - 4.2, "the gene’s old symbol"), (renamed + 9.5, "its new symbol")):
        ax.text(px(at, d_symbol), py(d_symbol) + 0.022, name, fontsize=style.SIZE["small"], va="bottom",
                ha="center", color=style.SECONDARY)
    knot(ax, "inferred", px(renamed, d_symbol), py(d_symbol), size=4.2)
    # the two lists over the plane, each at its date; the identifier of each read there
    for k, ((low, high), d, what) in enumerate(((older, d_symbol, "a list of symbols"),
                                                (newer, 0.0, "a list of gene ids"))):
        at = (low + high) / 2
        x, y = px(at, d), py(d)
        top = py(depth, 2) + 0.17
        ax.plot([x, x], [y, top - 0.11], color=style.SECONDARY, linewidth=style.LINE, dashes=(1.2, 1.2), zorder=5)
        sheet(ax, x, top, width=11.0, height=13.0, marked=(1,) if k == 0 else (3,))
        ax.annotate(f"{what}\nof release{'s' if high > low else ''} {low}" + (f"–{high}" if high > low else ""),
                    (x, top), xytext=(-8.5 if k == 0 else 8.5, 0), textcoords="offset points",
                    ha="right" if k == 0 else "left", va="center",
                    fontsize=style.SIZE["note"], color=style.INK, linespacing=1.12, annotation_clip=False)
        knot(ax, "read", x, y, size=5.4)
    # the path of the older list's symbol: to its gene at its date, along the record, to the release asked
    xa = px((older[0] + older[1]) / 2, 0)
    path = Path([(px((older[0] + older[1]) / 2, d_symbol), py(d_symbol)), (xa + 0.02, py(d_symbol * 0.5)),
                 (xa - 0.02, py(d_symbol * 0.45)), (xa, py(0))],
                [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4])
    ax.add_patch(PathPatch(path, facecolor="none", edgecolor=style.INK, linewidth=style.THREAD["focus"], zorder=5,
                           linestyle=(0, (2.2, 1.4))))
    knot(ax, "inferred", xa, py(0), size=4.2)
    knot(ax, "answer", px(last, 0), py(0), size=5.6)
    d_far = lanes[3][1]
    ax.plot([px(last, 0), px(last, d_far)], [py(0), py(d_far)], color=style.INK, linewidth=style.THREAD["focus"],
            zorder=4)
    knot(ax, "answer_external", px(last, d_far), py(d_far), size=5.2)
    # the four steps, in words
    for at, d, dy, text, ha in (
            (first - 25.0, depth, 0.37, "1  date each list by\nits own identifiers", "left"),
            (first - 0.5, 0.0, -0.3, "2  read each identifier at the date of its list", "left"),
            (last + 17.0, 0.0, -0.3, "3  follow the record to the release asked", "right"),
            (last + 2.2, 2.7, 0.0, "4  answer,\nwith its\nevidence", "left")):
        ax.text(px(at, d), py(d) + dy, text, fontsize=style.SIZE["label"], fontweight="bold", va="center", ha=ha,
                color=style.INK, linespacing=1.1)
    for at, d, dy, text, ha in (
            (first - 0.5, lanes[3][1], 0.11, "where: the database", "right"),
            (first - 3.5, 0.0, -0.15, "when: the release", "right"),
            (newer[1] + 9.0, depth, 0.37, "each written by an annotation,\nor by a person", "left")):
        ax.text(px(at, d), py(d) + dy, text, fontsize=style.SIZE["note"], va="center", ha=ha, color=style.SECONDARY,
                linespacing=1.1)
