"""The visual vocabulary of the paper's figures: the release axis as a shelf of editions, an identifier as a thread
along it, one glyph for each thing that can happen to an identifier, and the objects of the illustrations (a
volume, a page, a stamp, an entry, a gene model) (docs/paper.md, "The vocabulary").

The drawing is the web app's (idtrack-web `web/DESIGN.md`, "The figure grammar"), set for print: time runs left to
right, every release shown is one column of the same width (`Releases`), a stretch of releases left out is a break
(two slanted strokes) on the axis and on every thread that crosses it, and a change of genome assembly is a dashed
hairline with the assembly's name over it. Every release is an edition of the gene catalog: under the axis's rule
each stands as a small volume, the volumes of one year in one grey (`release_axis`), and an illustration draws the
same shelf large (`shelf`). An identifier is a thread: a line in ink at one of three weights (`style.THREAD`). Hue
lives at the knots, each kind of step with its own glyph in the hue of its meaning (`style`), and in the light
tints of the same hues as the ground of what the step happened to:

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
| a drawing | line art with hue at the knots and tints as grounds: the glyphs, a gene list, the three ways of reading a list in time, and the objects of the illustrations: an edition as a volume and the editions on a shelf, a gene list as a page with the stamp of its edition, the edition asked lying open, an entry as a card, a gene model with its molecules, and the four kinds of statement an answer can rest on, as a tie between two entries and as a row's label | `glyph`, `sheet`, `when`, `volume`, `shelf`, `page`, `stamp`, `open_volume`, `entry`, `gene_model`, `molecules`, `tie`, `rests` |
| an awaited panel | the frame, the axes and the title of a panel whose table does not exist yet | `awaiting` |
"""
from __future__ import annotations

import re
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field

from matplotlib.lines import Line2D
from matplotlib.patches import BoxStyle, Circle, FancyBboxPatch, PathPatch, Polygon, Rectangle
from matplotlib.path import Path
from matplotlib.transforms import Affine2D, ScaledTranslation

from idtrack_reproducibility.paper import values as V
from idtrack_reproducibility.paper.figures import style

__all__ = ["BLANK", "GLYPHS", "KNOT", "Releases", "Row", "STATEMENTS", "apart", "assembly_change", "awaiting",
           "direct_labels", "entry", "fills", "gene_model", "glyph", "ground", "heading", "inferred", "ink", "knot", "mark", "merge",
           "molecules", "note", "open_volume", "page", "percent", "pile", "release_axis", "release_context",
           "replacement", "rests", "retirement", "rows", "rule", "series", "sheet", "shelf", "span", "split", "stamp",
           "swap", "tally", "thread", "tie", "version", "volume", "when", "words"]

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
    """The release axis at height `y`, drawn as a shelf: a rule and under it one small volume per release, the
    volumes of one year in one grey (`style.SPINES`, alternating with the years); the release under it (`labels`: "all",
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
    order = sorted(set((years or {}).values()))
    for r in scale.shown:
        x = scale.x(r)
        year = (years or {}).get(r)
        # the shelf: each release a volume under the rule, the volumes of one year in one grey
        fill = style.SPINES[order.index(year) % 2] if year is not None else style.SPINES[0]
        w = 0.84 * points_per_unit
        ax.add_patch(Rectangle((-w / 2, -SPINE), w, SPINE - 0.25, transform=_points(ax, x, y), facecolor=fill,
                               edgecolor="none", zorder=2, clip_on=False))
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
    """The time at which a route reads a list, drawn as a shelf in small, centred `dx` points right of (x, y): six
    volumes on a board, in ink the editions the route opens: `today` (the last one), `every` (each of them) or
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


# ---- the editions: volumes on a shelf, pages copied from them, entries --------------------------------------------
#
# Drawn on a blank axis whose data units are inches (`figures.blank`), so that every object keeps its proportions.


def volume(ax, x: float, y: float, width: float, height: float, label: str | None = None,
           fill: str = style.SPINES[0], edge: str = style.SECONDARY, weight: float = 0.4, text: str = style.INK,
           bold: bool = False, bands: bool = True, z: float = 3) -> None:
    """A volume seen from its spine, its lower left corner at (x, y): one edition of the gene catalog (one Ensembl
    release), its number written up the spine between two bands."""
    ax.add_patch(FancyBboxPatch((x, y), width, height, boxstyle=BoxStyle("Round", pad=0.0, rounding_size=0.011),
                                facecolor=fill, edgecolor=edge, linewidth=weight, zorder=z, joinstyle="round"))
    if bands:
        for f in (0.085, 0.915):
            ax.plot([x + 0.006, x + width - 0.006], [y + f * height] * 2, color=text if fill == style.INK else edge,
                    linewidth=0.3, zorder=z + 0.1, solid_capstyle="butt")
    if label:
        ax.text(x + width / 2, y + height * 0.43, label, rotation=90, ha="center", va="center",
                fontsize=style.SIZE["small"], color=text, fontweight="bold" if bold else "normal", zorder=z + 0.2)


def shelf(ax, left: float, right: float, y: float, first: int, last: int, years: Mapping[int, int],
          assemblies: Mapping[int, str], height: float = 0.38, raised: Mapping[int, float] | None = None,
          asked: int | None = None, bookend: float = 0.055,
          labels: Mapping[int, Sequence[str]] | None = None) -> dict[int, float]:
    """A shelf of the editions `first` to `last` standing on a board at height `y` between `left` and `right`: each
    release one volume, the volumes of one year in one tint (the tints alternate with the years, each year named
    under the board), the volumes of `raised` (release to lift) drawn out of the row in the secondary grey (the
    editions a list was copied from), the edition asked (`asked`) in ink, and a plate in the hue of a change of
    assembly between the last volume of one genome assembly and the first of the next. `labels` gives a volume
    the labels on its spine (release to the meanings of `style.HUES`): one band in the hue of each thing that
    happens, in that edition, to an entry the figure follows. Returns the centre of each volume."""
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
               text=style.PAPER if (strong or r == asked) else style.SECONDARY, bold=strong or r == asked,
               z=4 if strong else 3)
    for r, meanings in (labels or {}).items():
        lift = raised.get(r, 0.0)
        for k, meaning in enumerate(meanings):
            ax.add_patch(Rectangle((centre[r] - pitch / 2 + gap / 2 + 0.004, y + lift + height * 0.8 - k * 0.04),
                                   pitch - gap - 0.008, 0.032, facecolor=style.HUES[meaning], edgecolor="none",
                                   zorder=5))
    for x_plate, r in plates:
        mid = x_plate + bookend / 2
        ax.add_patch(Polygon([(mid - 0.008, y), (mid - 0.008, y + height + 0.07), (mid + 0.008, y + height + 0.07),
                              (mid + 0.008, y)], closed=True, facecolor=style.TINTS["handoff"],
                             edgecolor=style.HANDOFF, linewidth=0.6, zorder=3, joinstyle="round"))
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
    person or a pipeline from one edition."""
    outline = [(x, y), (x + width, y), (x + width, y + height - corner), (x + width - corner, y + height),
               (x, y + height)]
    ax.add_patch(Polygon([(px + 0.022, py - 0.022) for px, py in outline], closed=True, facecolor=style.SPINES[1],
                         edgecolor="none", zorder=z - 0.2))
    ax.add_patch(Polygon(outline, closed=True, facecolor=style.PAPER, edgecolor=edge, linewidth=0.6, zorder=z,
                         joinstyle="round"))
    ax.add_patch(Polygon([(x + width - corner, y + height), (x + width - corner, y + height - corner),
                          (x + width, y + height - corner)], closed=True, facecolor=style.SPINES[0], edgecolor=edge,
                         linewidth=0.5, zorder=z + 0.1, joinstyle="round"))


def stamp(ax, x: float, y: float, text: str, sub: str | None = None, width: float = 0.5, height: float = 0.2,
          angle: float = -7.0, z: float = 6) -> None:
    """A stamp centred on (x, y): the edition a page is dated to, in a double frame set at a slant."""
    turn = Affine2D().rotate_deg_around(x, y, angle) + ax.transData
    for pad, weight in ((0.0, 0.9), (-0.018, 0.35)):
        ax.add_patch(FancyBboxPatch((x - width / 2 - pad, y - height / 2 - pad), width + 2 * pad, height + 2 * pad,
                                    boxstyle=BoxStyle("Round", pad=0.0, rounding_size=0.03),
                                    facecolor=style.PAPER if pad == 0.0 else "none", edgecolor=style.INK,
                                    linewidth=weight, zorder=z, transform=turn))
    ax.text(x, y + (0.028 if sub else 0.0), text, rotation=angle, rotation_mode="anchor", ha="center", va="center",
            fontsize=style.SIZE["label"], fontweight="bold", color=style.INK, zorder=z + 0.1)
    if sub:
        dx, dy = _turned(0.0, -0.052, angle)
        ax.text(x + dx, y + dy, sub, rotation=angle, rotation_mode="anchor", ha="center", va="center",
                fontsize=style.SIZE["small"], color=style.SECONDARY, zorder=z + 0.1)


def _turned(dx: float, dy: float, angle: float) -> tuple[float, float]:
    import math

    a = math.radians(angle)
    return dx * math.cos(a) - dy * math.sin(a), dx * math.sin(a) + dy * math.cos(a)


def open_volume(ax, x: float, y: float, width: float, height: float, z: float = 3) -> tuple[float, float]:
    """A volume lying open, its lower left corner at (x, y): two pages that rise to the gutter, the block of pages
    under them and the cover under that. Returns the gutter's x and the height of the pages' top at their outer
    edge, for what is written on them."""
    cx, sag, block = x + width / 2, 0.035, 0.035
    cover = [(x - 0.025, y - 0.012), (x + width + 0.025, y - 0.012), (x + width + 0.025, y + height - sag - 0.01),
             (x - 0.025, y + height - sag - 0.01)]
    ax.add_patch(Polygon(cover, closed=True, facecolor=style.SECONDARY, edgecolor=style.INK, linewidth=0.5,
                         zorder=z - 0.3, joinstyle="round"))
    for k in (2, 1):  # the block of pages under the open ones
        d = k * block / 2
        for side in (-1, 1):
            edge_x = cx + side * (width / 2 - 0.004 * k)
            path = Path([(cx, y + d - block), (cx + side * 0.3 * width, y + d - block - 0.012),
                         (edge_x, y + d - block + 0.012), (edge_x, y + d - block + 0.02)],
                        [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4])
            ax.add_patch(PathPatch(path, facecolor="none", edgecolor=style.MUTED, linewidth=0.4, zorder=z - 0.1))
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
    ax.plot([cx, cx], [y + 0.03, y + height], color=style.MUTED, linewidth=0.5, zorder=z + 0.1)
    return cx, y + height - sag


def gene_model(ax, x0: float, x1: float, y: float, span: tuple[int, int], start: int, end: int,
               exons: Sequence[Sequence[int]], strand: str, height: float = 0.07, fill: str = style.SECONDARY,
               edge: str | None = None, hatch: str | None = None, z: float = 3) -> tuple[float, float]:
    """A gene model on a stretch of genome: the positions `span` are drawn from `x0` to `x1`, the gene's body a
    line from `start` to `end` at height `y` with marks that point along its strand, and each of `exons` (start,
    end) a box on it. Returns the model's left and right ends."""
    def at(position: float) -> float:
        return x0 + (position - span[0]) / (span[1] - span[0]) * (x1 - x0)

    a, b = at(start), at(end)
    ax.plot([a, b], [y, y], color=edge or fill, linewidth=0.6, zorder=z, solid_capstyle="butt")
    step = 0.11
    count = int((b - a) / step)
    sign = 1 if strand in ("+", 1, "1") else -1
    boxes = [(at(s), at(e)) for s, e in exons]
    for k in range(1, count + 1):
        cx = a + k * (b - a) / (count + 1)
        if any(s - 0.02 <= cx <= e + 0.02 for s, e in boxes):
            continue
        ax.plot([cx - sign * 0.012, cx + sign * 0.012, cx - sign * 0.012], [y + 0.017, y, y - 0.017],
                color=edge or fill, linewidth=0.5, zorder=z, solid_joinstyle="miter", solid_capstyle="butt")
    for s, e in boxes:
        ax.add_patch(Rectangle((s, y - height / 2), max(e - s, 0.012), height, facecolor=style.PAPER if hatch else fill,
                               edgecolor=edge or fill, linewidth=0.5, zorder=z + 0.1, hatch=hatch))
    return a, b


def molecules(ax, x: float, y: float, n: int, per: int, columns: int = 10, color: str = style.INK,
              pitch: float = 0.05, lead: float = 0.026, z: float = 4) -> float:
    """A pile of molecules with its lower left corner at (x, y): one short stroke for every `per` molecules of `n`
    (at least one), `columns` to a row. Returns the pile's top."""
    strokes = max(1, round(n / per))
    for k in range(strokes):
        row, col = divmod(k, columns)
        sx = x + col * pitch + (pitch / 2 if row % 2 else 0.0)
        ax.plot([sx, sx + 0.034], [y + row * lead] * 2, color=color, linewidth=1.1, solid_capstyle="butt",
                zorder=z)
    return y + ((strokes - 1) // columns) * lead


STATEMENTS = {
    "record": ("Ensembl’s gene record", "history"),
    "content": ("the gene that holds its transcripts", "history"),
    "place": ("the gene at its place", "ink"),
    "keys": ("another database’s record that was its own", "external"),
}
"""The four kinds of statement an answer can rest on: its words and the meaning of its hue."""


def _card(ax, t, x: float, y: float, w: float, h: float, lines: int = 0, edge: str = style.INK, z: float = 4) -> None:
    """An entry of an edition, in points around the transform `t`: a small card, with so many lines under its
    head (its transcripts)."""
    ax.add_patch(Rectangle((x - w / 2, y - h / 2), w, h, transform=t, facecolor=style.PAPER, edgecolor=edge,
                           linewidth=0.6, zorder=z, clip_on=False))
    _line(ax, [x - w / 2 + 0.9, x + w / 2 - 0.9], [y + h / 2 - 1.3] * 2, t, edge, 0.9, z=z + 0.1)
    for k in range(lines):
        ly = y + h / 2 - 2.9 - 1.5 * k
        _line(ax, [x - w / 2 + 1.6, x + w / 2 - 0.9], [ly, ly], t, style.MUTED, 0.5, z=z + 0.1)


def rests(ax, kind: str, x: float, y: float, size: float = 1.0) -> None:
    """What an answer rests on, as a small drawing centred on the data point (x, y), about 26 by 12 points at
    `size` 1: an old entry at the left, the entry of the release asked at the right, and between them the kind of
    statement that ties them (`STATEMENTS`): Ensembl's gene record (a stroke with the tick of a recorded link),
    the transcripts of the old gene held by the new one (their lines tied one by one), the same place (the two
    genes on one stretch of genome), a record of another database that was the old gene's own (the open square of
    an external identifier, held by both). The same drawing stands in an opening schematic and before a row."""
    if kind not in STATEMENTS:
        raise ValueError(f"no statement {kind!r}")
    t = Affine2D().scale(size) + _points(ax, x, y)
    blue, green = style.HISTORY, style.EXTERNAL
    if kind == "record":
        _card(ax, t, -9, 0, 8, 9)
        _card(ax, t, 9, 0, 8, 9)
        _line(ax, [-5, 5], [0, 0], t, style.INK, style.THREAD["focus"], z=4)
        _line(ax, [0, 0], [-2.8, 2.8], t, blue, 1.1, z=5)
    elif kind == "content":
        _card(ax, t, -9, 0, 8, 11, lines=3)
        _card(ax, t, 9, 0, 8, 11, lines=3)
        for k in range(3):
            ly = 5.5 - 2.9 - 1.5 * k
            _line(ax, [-5, 5], [ly, ly], t, blue, 0.6, z=4)
    elif kind == "place":
        for ly in (3.2, -3.2):
            _line(ax, [-12, 12], [ly, ly], t, style.MUTED, 0.5, z=4)
            ax.add_patch(Rectangle((-5, ly - 1.7), 10, 3.4, transform=t, facecolor=style.SECONDARY if ly > 0 else
                                   style.INK, edgecolor="none", zorder=4.5, clip_on=False))
        for lx in (-5, 5):
            _line(ax, [lx, lx], [-6.2, 6.2], t, style.INK, 0.4, z=5, dashes=(1.0, 1.0))
    elif kind == "keys":
        _card(ax, t, -9, 0, 8, 9)
        _card(ax, t, 9, 0, 8, 9)
        _line(ax, [-5, -2], [0, 0], t, green, 0.7, z=3, dashes=(1.4, 1.0))
        _line(ax, [2, 5], [0, 0], t, green, 0.7, z=3, dashes=(1.4, 1.0))
        ax.add_patch(Rectangle((-2, -2), 4, 4, transform=t, facecolor=style.PAPER, edgecolor=green, linewidth=0.7,
                               zorder=5, clip_on=False))
        ax.add_patch(Circle((0, 0), 0.55, transform=t, facecolor=green, edgecolor="none", zorder=6, clip_on=False))


def entry(ax, x: float, y: float, width: float, height: float, z: float = 3) -> None:
    """An entry of an edition, as a card with its lower left corner at (x, y): what the catalog prints of one gene
    (its id, its transcripts, its place, its records in other databases), written on it by the figure."""
    ax.add_patch(FancyBboxPatch((x + 0.02, y - 0.02), width, height, boxstyle=BoxStyle("Round", pad=0.0,
                                                                                   rounding_size=0.03),
                                facecolor=style.SPINES[1], edgecolor="none", zorder=z - 0.2))
    ax.add_patch(FancyBboxPatch((x, y), width, height, boxstyle=BoxStyle("Round", pad=0.0, rounding_size=0.03),
                                facecolor=style.PAPER, edgecolor=style.SECONDARY, linewidth=0.6, zorder=z))


def tie(ax, kind: str, x0: float, x1: float, y: float) -> None:
    """The tie of one kind of statement (`STATEMENTS`) between an old entry and the entry of the release asked,
    from x0 to x1 at height y: Ensembl's gene record a stroke with the tick of a recorded link; the transcripts
    three thin strokes in the hue of the record; the place a dotted stroke in ink; another database's record a
    dashed stroke in the external hue between the open squares of an external identifier."""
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


def fills(fig, left: float, top: float, items: Sequence[tuple[str, str]], pitch: float = 0.2) -> float:
    """The key of a bar's fills, its top left corner at (`left`, `top`) inches: for each (kind, words) a swatch as
    `rows` fills a bar ("record": the hue of Ensembl's record, solid; "inferred": the hue of an inference,
    hatched; "harm": the thin bar of an answer on another gene) and its words. Returns the height under it."""
    w, h = fig.get_size_inches()
    y = top
    for kind, words in items:
        lines = words.count("\n") + 1
        box_h = 0.03 if kind == "harm" else 0.07
        fig.add_artist(Rectangle((left / w, (y - 0.047 - box_h / 2) / h), 0.16 / w, box_h / h,
                                 transform=fig.transFigure, linewidth=0.0 if kind != "inferred" else 0.5,
                                 facecolor={"record": style.HISTORY, "harm": style.HARM}.get(kind, style.PAPER),
                                 edgecolor=style.EXTERNAL if kind == "inferred" else "none",
                                 hatch="//////" if kind == "inferred" else None))
        _text(fig, left + 0.22, y, words, style.SIZE["note"], color=style.SECONDARY)
        y -= style.LEAD["note"] * lines + 0.025
    return y
