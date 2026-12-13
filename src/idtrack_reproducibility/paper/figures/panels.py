"""What the figures' panels share: their sources, the frame of an awaited panel, the intervals printed beside a rate,
a handful of reads as a drawing, a stored reading followed on the lanes of a shelf, and small multiples on one release
axis.

A panel is a function that takes the figure, the sources (`Sources`) and its place in inches, and draws its heading
and its plot; a figure's `draw` places its panels (docs/paper.md, "Figures"). Where a panel's table is awaited
(`sources.Awaited`) the panel draws its frame and says what it awaits (`framed`, `draw.awaiting`).
"""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from pathlib import Path

from idtrack_reproducibility import words as W
from idtrack_reproducibility.paper import numbers, sources
from idtrack_reproducibility.paper.figures import draw as D
from idtrack_reproducibility.paper.figures import place, style

__all__ = ["Columns", "Sources", "Tie", "base_id", "follow", "framed", "lane_of", "median_interval", "multiples",
           "reads", "wilson"]


class Sources:
    """What the panels read: the repository, the data root and the registry of numbers."""

    def __init__(self, repository: Path, data: Path | None) -> None:
        self.repository, self.data = repository, data
        self.values = numbers.registry(repository, data)
        self._after = None

    @property
    def after_rows(self) -> dict:
        """{name: row} of the stored table of analyses made after the opening (`after.printed.stored`), read once."""
        if self._after is None:
            from idtrack_reproducibility.paper.after import printed

            self._after = printed.stored(self.repository)
        return self._after

    def after(self, name: str):
        """A row's numbers by name (`after.printed.Numbers`: value, k, n, low, high, unit); a name that is no row is an
        error."""
        from idtrack_reproducibility.paper.after import as_json, printed

        if name not in self.after_rows:
            raise KeyError(f"{name} is no row of the table of analyses made after the opening")
        return printed.Numbers(**as_json([self.after_rows[name]])[name])

    def raw(self, key: str):
        """A stated key's raw number as the registry holds it (`values.Value.raw`: a number, or the parts of an
        interval or a held number), None where the key is not registered."""
        value = self.values.values.get(key)
        return None if value is None else value.raw

    def estimate(self, key: str):
        """A stated key's number, its estimate where the key is an interval or a held number; None where it is not
        registered."""
        raw = self.raw(key)
        return raw[0] if isinstance(raw, (list, tuple)) else raw

    def json(self, path: str, *keys):
        return sources.read_json(path, self.repository, self.data, *keys)

    def jsonl(self, path: str):
        return sources.jsonl(path, self.repository, self.data)

    def table(self, path: str, reads: tuple[str, ...] = (), **where):
        return sources.table(path, self.repository, self.data, reads=reads, **where)

    def words(self, template: str, bare: str | None = None) -> str:
        """`template` with its numbers (stated keys, their parts and rows of the table of analyses made after the
        opening, `draw.words`); `bare` (the sentence without them) where one is awaited. A number that is awaited and
        has no such sentence is an error where the data root is given."""
        after = self.after_rows if "{aft" in template or (bare is not None and "{aft" in bare) else None
        return D.words(template, self.values, bare, strict=self.data is not None, after=after)


def wilson(k: float, n: float, z: float = 1.959964) -> tuple[float, float]:
    """The Wilson interval (95 % by default) of a share of k in n: what a panel prints beside a rate that rests on
    a small denominator, and draws as the bar's whisker."""
    if n <= 0:
        raise ValueError("no interval of a share in nothing")
    p = k / n
    centre = (p + z * z / (2 * n)) / (1 + z * z / n)
    half = z * ((p * (1 - p) / n + z * z / (4 * n * n)) ** 0.5) / (1 + z * z / n)
    return max(0.0, centre - half), min(1.0, centre + half)


def median_interval(values: Sequence[float], z: float = 1.959964) -> tuple[float, float]:
    """A distribution-free interval (95 % by default) of a median, from the order statistics: the values at the
    ranks n/2 -+ z*sqrt(n)/2 (the lower rounded down, the upper up)."""
    import math

    ordered = sorted(values)
    n = len(ordered)
    low = max(1, math.floor((n - z * math.sqrt(n)) / 2))
    high = min(n, math.ceil(1 + (n + z * math.sqrt(n)) / 2))
    return ordered[low - 1], ordered[high - 1]


def framed(fig, left: float, bottom: float, width: float, height: float, what: str, xlabel: str | None = None,
           ylabel: str | None = None):
    """The frame of an awaited panel: its axes with their labels, without ticks, and the note of what it awaits."""
    ax = place(fig, left, bottom, width, height)
    ax.set_xticks([])
    ax.set_yticks([])
    if xlabel:
        ax.set_xlabel(xlabel)
    if ylabel:
        ax.set_ylabel(ylabel)
    style.quiet(ax)
    D.awaiting(ax, what)
    return ax


def reads(ax, x: float, y: float) -> None:
    """A handful of reads at (x, y): short strokes on two rows."""
    for k in range(9):
        dx, dy = (k - 4) * 0.045, (0.03 if k % 2 else -0.03)
        ax.plot([x + dx - 0.03, x + dx + 0.03], [y + dy] * 2, color=style.INK, linewidth=1.1, solid_capstyle="butt")


# ---- a reading that follows the lanes ----------------------------------------------------------------------------
#
# The stored cases of an illustration (`paper.cases`) hold, for each gene id followed, its versions and names by
# release (a thread: `versions` and `names`, each a list of [value, first release, last release]) and, for each row
# read, the path IDTrack gave (a reading: `gene`, `by`, `read_at`, `to_release`, `status`, `steps`, each step with
# its `reason`, `from`, `to` and releases). These functions draw them on the releases of a shelf.


def base_id(node: str) -> str:
    """An Ensembl identifier without its version; any other identifier as it is."""
    return node.rsplit(".", 1)[0] if node.startswith("ENS") else node


class Columns:
    """Where the releases of a shelf stand (`draw.shelf`'s return): `columns(release)` is the centre of a
    release's volume, `half` half a volume's pitch, `plates` the plate before a release where the genome assembly
    changes, `end(release)` the right edge of a release's volume."""

    def __init__(self, centre: Mapping[int, float]) -> None:
        self.centre = dict(centre)
        self.half = self.centre[0] / 2
        self.plates = {-k: v for k, v in self.centre.items() if k < 0}

    def __call__(self, release: float) -> float:
        return self.centre[int(release)]

    def step(self, release: int) -> float:
        """Where a step that takes effect at `release` stands: between the volume before it and its own."""
        return (self(release - 1) + self(release)) / 2 if release - 1 in self.centre else self(release) - self.half

    def end(self, release: int) -> float:
        return self(release) + self.half


def lane_of(ax, at: Columns, thread: Mapping, y: float, first: int, last: int) -> None:
    """A gene id's lane on the shelf's releases at height `y` (`draw.lane`), from the first release the id is
    listed at to its last, cut where it takes a new version, round where it is born or ends within the shelf."""
    runs = thread["versions"]
    a, b = runs[0][1], runs[-1][2]
    joints = [at.step(start) for _, start, _ in runs[1:] if start not in at.plates]
    D.lane(ax, at(a) - at.half, at.end(b), y, joints=joints, born=a > first, ended=b < last)


class Tie(tuple):
    """The genes a reading ends on where its answer is a tie (`follow`): the gene ids, in the order of the reading's
    lane and then of its steps. A tie is an answer that names several genes, never the end of the record."""


def entry(ax, x: float, y0: float, y1: float, z: float = 5) -> None:
    """The entry of a name or of another database's identifier onto a lane, from its square at `y1` down to the lane
    at `y0`: a solid stroke in the external hue. A name or an identifier is a source; the dashed green stands for an
    inferred link and for nothing else."""
    ax.plot([x, x], [y0, y1], color=style.EXTERNAL, linewidth=0.9, zorder=z, solid_capstyle="butt")


def follow(ax, at: Columns, read: Mapping, lanes: Mapping[str, float], *, lead: bool = False,
           drawn: set | None = None, last: int | None = None) -> str | Tie | None:
    """One row read at its list's release and followed to the release asked, drawn on the lanes (`lanes`: gene id
    to height): the ring where the list reads the lane; for a row read by its name (or by another database's
    identifier) its solid green entry onto the gene's lane; the ribbon of Ensembl's record with a tick at each new
    version; the passage into another lane where the record carries the id there, with the knot of a merge or a
    replacement; the hop of an inferred link between two lanes; and nothing beyond the id's last release where
    the record has no successor (the caller draws the end and the answer). A reading whose answer is a tie (status
    "tie") runs along its own lane to the release asked, and passes into the lane of each further gene its steps
    name (the gene that holds its transcripts) just before it. `lead`: the path the picture leads with. `drawn` is
    shared by the readings of one picture, so that two rows that run together are drawn once.
    Returns the gene id the reading ends on, the genes of a tie (`Tie`), or None where there is no gene to answer
    with."""
    drawn = drawn if drawn is not None else set()
    weight = "lead" if lead else "path"
    gene, x = read["gene"], at(read["read_at"])
    asked = at.end(last if last is not None else read["to_release"])

    def along(g: str, a: float, b: float) -> None:
        covered = any(k[0] == g and k[1] <= a + 1e-6 and k[2] >= b - 1e-6 for k in drawn)
        if b > a and not covered:
            drawn.add((g, round(a, 3), round(b, 3)))
            D.ribbon(ax, [a, b], [lanes[g]] * 2, "record", weight, z=4)

    if read["by"] != "id":  # a name or another database's identifier, read at one release: its entry
        y = lanes[gene]
        up = 0.08 if lead else 0.066
        entry(ax, x, y + 0.012, y + up)
        D.knot(ax, "inferred", x, y + up, size=4.4, z=8)
    D.knot(ax, "read", x, lanes[gene], size=6.8 if lead else 6.0, z=9)
    if read["status"] == "tie":
        along(gene, x, asked)
        tied = [gene]
        for step in read["steps"]:
            to = base_id(step["to"])
            if W.step_reason(step["reason"]) == "new_version":
                D.knot(ax, "version", at.step(step["new_release"]), lanes[gene], size=8.0 if lead else 6.6, z=6)
            elif step["kind"] != "entry" and to != gene and to in lanes:
                tied.append(to)
        for other in tied[1:]:
            D.bend(ax, at(read["to_release"] - 2), lanes[gene], asked - 0.02, lanes[other], "record", weight, z=4.3)
        return Tie(tied)
    if read["status"] != "converted":
        return None
    for step in read["steps"]:
        reason = W.step_reason(step["reason"])  # a stored case keeps its tree's words
        if reason == "new_version":
            D.knot(ax, "version", at.step(step["new_release"]), lanes[gene], size=8.0 if lead else 6.6, z=6)
        elif reason in ("merge", "replaced", "split") and base_id(step["to"]) != gene:
            to, edge = base_id(step["to"]), at.step(step["new_release"])
            along(gene, x, edge - 2.2 * at.half)
            D.bend(ax, edge - 2.2 * at.half, lanes[gene], edge + at.half, lanes[to], "record", weight, z=4.2)
            D.knot(ax, "merge" if reason == "merge" else "replacement", edge + at.half, lanes[to], size=6.6, z=7)
            gene, x = to, edge + at.half
        elif reason == "shared_identifier_in":  # the far end of an inferred link: from the gene left to the gene met
            to, here = base_id(step["to"]), at(step["release"])
            along(gene, x, here - 2.6 * at.half)
            D.hop(ax, here - 2.6 * at.half, lanes[gene], here - 0.2 * at.half, lanes[to], weight)
            gene, x = to, here - 0.2 * at.half
    along(gene, x, asked)
    return gene


# ---- small multiples on one release axis ---------------------------------------------------------------------------


def multiples(fig, left: float, bottom: float, width: float, heights: Sequence[float], first: int, last: int, *,
              gap: float = 0.05, ylims: Sequence[tuple[float, float]] | None = None, organism: str | None = None,
              labels: str = "fives", years: bool = True, marked: Mapping[int, str] | None = None):
    """Small multiples on one shared release axis: one blank axis for each of `heights` (inches, the first at the
    top), stacked from `bottom` with `gap` between them, all on the releases `first` to `last` in the same
    columns. The lowest stands on the shelf strip with its releases and years (`draw.ground`; `organism`,
    `marked` as there), an organism's changes of assembly rising as dashed hairlines to the top of that axis; the
    others stand on a hairline, so that the strip is drawn once. `ylims` sets each axis's y limits (default 0 to 1);
    a panel's base is its lower limit. Returns the axes, top first, and the scale."""
    ylims = list(ylims or [(0.0, 1.0)] * len(heights))
    axes, scale = [], None
    y = bottom + sum(heights) + gap * (len(heights) - 1)
    for k, tall in enumerate(heights):
        y -= tall
        ax = place(fig, left, y, width, tall)
        ax.set_ylim(*ylims[k])
        ax.set_axis_off()
        if k == len(heights) - 1:
            scale = D.ground(ax, first, last, y=ylims[k][0], organism=organism, labels=labels, years=years,
                             top=ylims[k][1], marked=marked)
        else:
            shown = D.Releases(list(range(first, last + 1)))
            ax.set_xlim(*shown.span)
            ax.plot(shown.span, [ylims[k][0]] * 2, color=style.HAIRLINE, linewidth=style.LINE, zorder=1)
        axes.append(ax)
        y -= gap
    return axes, scale
