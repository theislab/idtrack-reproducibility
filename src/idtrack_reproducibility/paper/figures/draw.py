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
"""
from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass

from matplotlib.lines import Line2D
from matplotlib.patches import Circle, PathPatch, Polygon, Rectangle
from matplotlib.path import Path
from matplotlib.transforms import Affine2D, ScaledTranslation

from idtrack_reproducibility.paper.figures import style

__all__ = ["GLYPHS", "KNOT", "Releases", "apart", "assembly_change", "direct_labels", "glyph", "inferred", "ink",
           "knot", "merge", "release_axis", "replacement", "retirement", "split", "swap", "thread", "version"]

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
    """The release axis at height `y`: a rule with a tick per release, the release under it (`labels`: "all", or
    "ends" for the first and last and every tenth), the year under the first release shown of each year
    (`years`: release to year) where it keeps `YEAR_ROOM` from the year before it, a break where releases are left out, and for each (release, name) of `assemblies` a
    dashed hairline from the axis up to `top` at the step into that release, with the assembly's name over it."""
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
        if labels == "all" or r in (scale.shown[0], scale.shown[-1]) or r % 10 == 0:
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
