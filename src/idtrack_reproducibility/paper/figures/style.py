"""The one look of the paper's figures: sizes, type, lines and the meaning of each colour (docs/paper.md, "Figures").

Sizes. A figure is drawn at the size it is printed: as wide as the journal's text (`WIDTH`, the class's 372 pt
`\\textwidth`) or narrower, at most `HEIGHT["main"]` tall in the main text and `HEIGHT["extended"]` in the Extended
Data, so that its legend fits on its page. Type is set from 5.2 to 7 pt in one sans-serif face (`face()`), embedded as
TrueType text (`pdf.fonttype` 42), and a sheet drawn within `printed` from 6.5 to 8 pt (`PRINT`), the sizes of a sheet
read at its printed width; panel letters are 8 pt bold lower case; a sheet drawn within `large()` takes the
larger scale of type (`LARGE`: nothing under 6.5 pt, a panel's title 8 pt, its letter 9 pt), the scale of a sheet
that is read at its printed size; axes 0.5 pt, without top or right spines,
without grids but one hairline reference, legends without frames; the title of an axis is set in the smallest size
and the secondary grey, in every figure (`AXIS_TITLE`: the defaults of `use`, and `draw.axis_title` for an axis drawn
by hand). Every figure is written as a vector PDF (what the paper includes) and a PNG of 300 dpi beside it (`save`).

Colour. Four hues, the web app's four step colours (idtrack-web `web/src/styles/tokens.css`, light theme), each with
one meaning, on warm greys for ink, secondary text, muted marks and hairlines:

- `HISTORY` (blue): Ensembl's record of an identifier's history: a new version, a replacement, a merge or a split as
  recorded, a retirement; a stretch of a path that the record carries; the part of a bar whose answers rest on it;
- `EVENT` (orange): another gene: where an identifier or a name meets another gene (the knot of a split or a merge,
  a name that passes to another gene) and, in a panel of data, an answer on another gene (`HARM`);
- `EXTERNAL` (green): an identifier of another database or a name, and a link through one. Solid, it marks the
  identifier or the name itself (a square, a tag, a tint); where it carries an identifier from one gene id to
  another (an inferred link) it is dashed or hatched, never a solid stroke or fill;
- `HANDOFF` (magenta): a change of genome assembly;
- the greys (`INK`, `SECONDARY`, `MUTED`, `HAIRLINE`): text, routes that read no history (exact matching, today's
  table, an updater), other tools, chance and anything unlinked.

Text is never coloured: what a mark means is told by the mark beside its words. Things are objects and histories
are ribbons: a gene list is a page, a release a volume on the shelf, a date a stamp, an answer an open record; an
identifier's history is a ribbon on a lane (`RIBBON`, `LANE`), in the hue of what carries it (`RESTS`). On a thread
of the context hue stays at the knots; on the path followed the ribbon itself takes the hue (the web app keeps hue
at the knots throughout: the paper differs in this).

Tints are grounds (`ground`): an area takes the light tint of a hue as the ground of the thing that the hue's event
happened to, at `TINT_FLOOR` or more from the paper's white (so that it prints), and never alone: a word or a mark
on the ground says the same, because under tritanopia the blue and the green tint are as close as their hues
(`draw.tinted` records what says it; tests/test_paper.py holds that two neighbouring grounds of these two tints each
carry their words). The tints differ in lightness as well as in hue (`TINT_STRENGTH`), for a reader who does not see
red and green: the green tint is darker than the blue and the orange tint and than the grey of a track, and the
magenta tint darker than the blue (`lightness`; tests/test_paper.py holds the differences). The volumes of a shelf take two greys that alternate with the years (`SPINES`). Wherever several
routes share an axis each has its own mark (`MARKS`), so that shade is never the only thing that tells two series
apart.

In a panel of data the hues say what an answer rests on, never which route gave it:

- a route is told by its mark (`MARKS`) and its label: the usual route a diamond, a careful route a square, IDTrack
  a circle and a bold row, and the triangle in two forms that are never exchanged: open, a join by gene id; filled,
  another route, named in the panel (`draw.TRIANGLE`). A truth is no route and has no bar: it is named in the
  panel's note, and the best any route can reach is a hairline with its value (`draw.rows`, `ceiling`);
- a mark is filled where the route reads the list at its date (a dated reading, a table of the list's own release, a
  deposit that states its release) and open where it does not (today's table, a reading without a release, a deposit
  that states none);
- a bar lies on a pale track the length of its axis. A bar of what a route reads right is filled by what its
  answers rest on, whichever route gave them: blue for every route that walks Ensembl's record, pale blue with a
  blue outline for the part on the successor by transcripts (`SUCCESSOR`), hatched green for the part on an inferred
  link, the route's grey (`ROUTE_GREY`) for a route that reads no history. A route of several sources tried in
  turn rests on no one of them: its bar is in the careful route's grey, also where one of its sources is Ensembl's
  record. A bar of what a route misses is in the route's grey, whatever the route reads;
- ink is IDTrack's grey, and in a panel without routes it also marks the subset that the panel's note names (the
  series that state a release, the lists of six years or more), the rest in the lighter greys;
- orange (`HARM`) is an answer on another gene: drawn as a thin bar under a route's bar, on the bar's own scale,
  with its value in a column of its own;
- magenta marks a change of genome assembly, on the release axis and on whatever crosses it.

The hues were checked for colour-vision deficiency by `cvd_distances` (the simulation of Machado, Oliveira and
Fernandes 2009 at full severity, distances in OKLab x 100, the web app's own test `web/tests/palette.test.ts`: at
least 8 between any two hues under protanopia and deuteranopia, at least 15 in full colour), with the muted grey of
the marks as a fifth colour. The closest pairs (computed by `cvd_distances`; tests/test_paper.py holds the
thresholds):

- full colour vision: the hues 18.9 apart or more (orange and magenta), the muted grey 17.7 from the nearest hue
  (green);
- protanopia: the hues 9.0 or more (blue and magenta), the grey 10.5 (green);
- deuteranopia: the hues 8.2 or more (green and magenta), the grey 11.2 (magenta);
- tritanopia, which the web app's test does not hold: two pairs fall under 8, blue and green (4.6) and orange and
  magenta (5.0); every other pair of hues is 27 or more apart, the grey 16.8 from the nearest hue (green). A reader
  with tritanopia tells these apart by their glyphs, not by their hues: a recorded link is a tick and an external
  identifier an open square; a split or a merge a disc and a change of assembly an open diamond.

The muted grey stands at 3:1 against white (3.01) and 8 or more from every hue under protanopia and
deuteranopia.
"""
from __future__ import annotations

import itertools
import math
import os
from contextlib import contextmanager
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager  # noqa: E402
from matplotlib.path import Path as Outline  # noqa: E402

__all__ = ["BAND", "EVENT", "EXTERNAL", "HAIRLINE", "HANDOFF", "HARM", "HEIGHT", "HISTORY", "HUES", "INK", "LANE",
           "LARGE", "LARGE_LEAD", "LARGE_LETTER", "LEAD", "LETTER", "LINE", "MARGIN", "MARKS", "MUTED", "PAPER",
           "PRINT", "PRINT_LEAD", "RESTS", "RIBBON", "ROUTE_GREY", "large", "printed",
           "AXIS_TITLE", "SECONDARY", "SHADOW", "SHEET", "SIZE", "SPINES", "SUCCESSOR", "THREAD", "TINTS", "TINT_FLOOR",
           "TINT_STRENGTH", "WIDTH", "cvd_distances", "face", "figure", "from_paper", "ground", "letter", "lightness",
           "quiet", "save", "tint", "use"]

POINTS_PER_INCH = 72.27
"""TeX's points per inch: the class states its lengths in TeX points (pt), matplotlib in PostScript points (bp)."""
WIDTH = 372.0 / POINTS_PER_INCH
"""The text width of the journal's class (`\\textwidth` = 372 pt, measured in the built class), in inches: 5.147."""
HEIGHT = {"main": 6.45, "extended": 6.69, "supplementary": 7.0}
"""The tallest a figure may be drawn (inches), so that its legend fits on its page."""

# the greys: warm, from ink to hairline
INK = "#1e1c19"
"""Text, axes' labels, the thread followed, exact matching."""
SECONDARY = "#57534d"
"""Tick labels, notes, a thread of the context, other tools."""
MUTED = "#9a948b"
"""Muted marks: chance, an unlinked thing, a series of the background."""
HAIRLINE = "#d8d4cc"
"""The one reference line of an axis, breaks of the release axis."""
PAPER = "#ffffff"
"""The ground of every figure."""

HISTORY = "#2f5fd0"
"""Blue: Ensembl's record of an identifier's history (a new version, a replacement, a merge, a retirement)."""
EVENT = "#c34a00"
"""Orange: another gene (where an identifier or a name meets another gene; an answer on another gene)."""
EXTERNAL = "#00805d"
"""Green: an identifier of another database or a name, and a link through one (dashed or hatched, never solid)."""
HANDOFF = "#c0399a"
"""Magenta: a change of genome assembly."""
HUES = {"history": HISTORY, "event": EVENT, "external": EXTERNAL, "handoff": HANDOFF}
"""The four hues by their meaning."""


def tint(color: str, strength: float) -> str:
    """`color` mixed with white: `strength` 1 is the colour, 0 white."""
    rgb = [int(color[i:i + 2], 16) for i in (1, 3, 5)]
    return "#" + "".join(f"{round(255 - strength * (255 - c)):02x}" for c in rgb)


TINT_STRENGTH = {"history": 0.17, "event": 0.17, "external": 0.28, "handoff": 0.24}
"""How much of its hue each tint holds (`tint`). The four are not of one lightness: under a simulated deuteranopia
the green tint at the strength of the others is the grey of a track and the magenta tint is close to the blue, so
the green is the darkest and the magenta the next (in OKLab lightness x 100, under deuteranopia: blue 91.6, orange
92.3, magenta 88.9, green 86.2; the grey of a track 90.5). The blue and the orange tint keep one lightness: they stay
4.8 or more apart in hue under protanopia and deuteranopia."""
TINTS = {name: tint(hue, TINT_STRENGTH[name]) for name, hue in HUES.items()} | {"grey": tint(MUTED, 0.26)}
"""Light tints of the hues and of the muted grey, for areas (a band, a bar's ground)."""

HARM = EVENT
"""An answer on another gene (harm): the orange of another gene."""
BAND = tint(MUTED, 0.34)
"""The grey of a band behind the rows a panel speaks of, and of an awaited panel's ground: dark enough to print
(`from_paper`)."""

SPINES = (tint(MUTED, 0.22), tint(MUTED, 0.46))
"""The two greys of the volumes on a shelf (`draw.shelf`): the releases of one year share one, and the two
alternate with the years, so that the years are seen without a second axis."""
LANE = tint(MUTED, 0.3)
"""The grey of a lane (a gene id through the releases, `draw.lane`) and of the track a bar lies on (`draw.rows`)."""
SHADOW = tint(MUTED, 0.46)
"""The grey of the shadow of a page, a card or an open record."""
RIBBON = {"lane": 3.4, "path": 3.4, "lead": 4.6}
"""The weights (pt) of a lane, of a path followed on it, and of the one path a picture leads with: a ribbon covers
its lane's bed, so that its hue stands against the paper and not against the bed's grey."""
RESTS = {"record": HISTORY, "inferred": EXTERNAL, "assembly": HANDOFF, "another": EVENT}
"""What a stretch of a path, a part of a bar or a row's ground rests on, to its hue: Ensembl's record; a link
inferred through a name or another database's identifier (dashed or hatched); a change of genome assembly; another
gene."""
SUCCESSOR = {"facecolor": TINTS["history"], "edgecolor": HISTORY, "linewidth": 0.5}
"""The one fill of the successor by transcripts (the gene that holds an old gene's transcripts, which IDTrack
derives from Ensembl's recorded events of transcripts): the pale tint of the record's blue with a blue outline,
wherever it is drawn (a bar, a part of a bar, a unit, a tie between two cards)."""
TINT_FLOOR = 8.0
"""The least distance of a ground's tint from the paper's white (`from_paper`): under about 6 a fill does not
print; grounds keep a margin over it."""

SHEET = Outline([(-0.62, -1.0), (0.62, -1.0), (0.62, 1.0), (-0.62, 1.0), (-0.62, -1.0)], closed=True)
"""The mark of a gene list (a deposit's, a resource's, a model's): a small upright sheet, the drawing of a list
(`draw.sheet`) as a mark."""
MARKS = {"idtrack": "o", "careful": "s", "usual": "D", "chance": "^", "other": "v", "list": SHEET}
"""One mark per kind of route where several share an axis: IDTrack a circle, a careful route a square, the usual
route a diamond, chance a triangle, any other route an inverted triangle (open, a join by gene id; filled, another
route, named in the panel: the two forms are never exchanged); and the mark of a gene list, which is no route: an
upright sheet."""
ROUTE_GREY = {"idtrack": INK, "careful": SECONDARY, "usual": MUTED, "chance": MUTED, "other": MUTED,
              "list": SECONDARY}
"""The grey of each kind of route's bar and mark: IDTrack in ink, a careful route in the secondary grey, the usual
route, chance and any other route in the muted grey; a gene list in the secondary grey."""

SIZE = {"title": 7.0, "label": 6.5, "tick": 6.0, "note": 5.6, "small": 5.2}
"""Type sizes (pt): a panel's title, axes' labels and direct labels, tick labels, notes, the smallest annotations."""
PRINT = {"title": 8.0, "label": 7.0, "tick": 6.5, "note": 6.5, "small": 6.5}
"""The type sizes (pt) of a sheet set for reading at the printed width (`printed`; `WIDTH`, 131 mm), by the names
of `SIZE`: a panel's title 8 pt, a row's or a direct label 7 pt, and nothing under 6.5 pt."""
SMALLEST = min(SIZE.values())
LETTER = 8.0
"""A panel letter (bold, lower case)."""
LINE = 0.5
"""Axes, ticks, rules (pt)."""
MARGIN = 0.03
"""The least distance (in) of any text from the sheet's edge, so that a cropped or converted file shaves none."""
AXIS_TITLE = "small"
"""The size (a key of `SIZE`) of the title of every axis, in every figure, set in the secondary grey: matplotlib's
axis labels take it from `use`, an axis drawn by hand from `draw.axis_title`. No figure sets its own."""
LEAD = {"title": 0.118, "label": 0.108, "tick": 0.1, "note": 0.094, "small": 0.088}
"""The pitch of a line of type of each size (in): what a heading or a note of several lines advances by."""
PRINT_LEAD = {"title": 0.134, "label": 0.118, "tick": 0.108, "note": 0.108, "small": 0.108}
"""The pitch of a line of each size of `PRINT` (in), as `LEAD` gives it for `SIZE`."""
THREAD = {"context": 0.6, "focus": 0.9, "path": 1.6}
"""The three weights of an identifier's thread (pt): one of the context, one in focus, the path followed."""

LARGE = {"title": 8.0, "label": 7.0, "tick": 6.5, "note": 6.5, "small": 6.5}
"""The larger scale of type (pt), by the names of `SIZE`: a panel's title 8 pt, labels 7 pt and nothing under 6.5 pt,
for a sheet that is read at its printed size (`large`)."""
LARGE_LEAD = {"title": 0.135, "label": 0.118, "tick": 0.11, "note": 0.11, "small": 0.11}
"""The pitch of a line of type of each size of the larger scale (in), as `LEAD` gives that of `SIZE`."""
LARGE_LETTER = 9.0
"""A panel letter of the larger scale (bold, lower case)."""


@contextmanager
def large():
    """Draw a sheet in the larger scale of type: within it `SIZE`, `LEAD` and `LETTER` hold `LARGE`, `LARGE_LEAD`
    and `LARGE_LETTER`, so that every shared drawing (a heading, a note, a row's label, a mark's key) sets its words
    at the larger size without a second code path; on leaving, the three are as they were. A figure's `draw` makes
    its figure and draws its panels inside it:

        with style.large():
            fig = style.figure(HEIGHT)
            ...
    """
    global LETTER
    before = dict(SIZE), dict(LEAD), LETTER
    SIZE.update(LARGE)
    LEAD.update(LARGE_LEAD)
    LETTER = LARGE_LETTER
    try:
        yield
    finally:
        SIZE.update(before[0])
        LEAD.update(before[1])
        LETTER = before[2]
        use()

FACES = ("Nimbus Sans", "Helvetica", "Arial", "Liberation Sans", "DejaVu Sans")
"""The sans-serif faces, in the order the first installed one is taken."""


def _truetype(path: str) -> bool:
    with open(path, "rb") as fh:
        return fh.read(4) in (b"\x00\x01\x00\x00", b"true")


def _to_truetype(src: str, folder: Path, family: str) -> Path:
    """A TrueType copy of an OpenType font with CFF outlines (the cubic curves made quadratic to within a thousandth
    of the em), under a family name of its own, so that matplotlib embeds it as Type 42 text."""
    from fontTools.pens.cu2quPen import Cu2QuPen
    from fontTools.pens.ttGlyphPen import TTGlyphPen
    from fontTools.ttLib import TTFont, newTable

    dst = folder / (Path(src).stem + ".ttf")
    if dst.exists() and dst.stat().st_mtime >= os.stat(src).st_mtime:
        return dst
    font = TTFont(src)
    order = font.getGlyphOrder()
    glyphs = font.getGlyphSet()
    glyf = newTable("glyf")
    glyf.glyphOrder, glyf.glyphs = order, {}
    error = font["head"].unitsPerEm / 1000
    for name in order:
        pen = TTGlyphPen(glyphs)
        glyphs[name].draw(Cu2QuPen(pen, error, reverse_direction=True))
        glyf[name] = pen.glyph()
    font["loca"], font["glyf"] = newTable("loca"), glyf
    maxp = newTable("maxp")
    maxp.tableVersion = 0x00010000
    for attr in ("maxZones", "maxTwilightPoints", "maxStorage", "maxFunctionDefs", "maxInstructionDefs",
                 "maxStackElements", "maxSizeOfInstructions", "maxComponentElements"):
        setattr(maxp, attr, 1 if attr == "maxZones" else 0)
    font["maxp"] = maxp
    post = font["post"]
    post.formatType, post.extraNames, post.mapping, post.glyphOrder = 2.0, [], {}, order
    for table in ("CFF ", "VORG"):
        if table in font:
            del font[table]
    font["head"].glyphDataFormat = 0
    for record in font["name"].names:
        if record.nameID in (1, 4, 16):
            record.string = record.toUnicode().replace(family, f"{family} TT")
    font.sfntVersion = "\x00\x01\x00\x00"
    folder.mkdir(parents=True, exist_ok=True)
    font.save(dst)
    return dst


_FACE: list[str] = []


def face() -> str:
    """The face the figures are set in: the first of `FACES` installed. A face installed only as OpenType with CFF
    outlines is converted once to TrueType into matplotlib's cache folder (named `<face> TT` there), since a CFF font
    embedded as Type 42 makes a broken PDF."""
    if _FACE:
        return _FACE[0]
    for family in FACES:
        files = [f for f in font_manager.fontManager.ttflist if f.name == family]
        if not files:
            continue
        if any(_truetype(f.fname) for f in files if f.style == "normal" and f.weight in (400, "normal")):
            _FACE.append(family)
            return family
        folder = Path(mpl.get_cachedir()) / "idtrack-paper-fonts"
        for f in files:
            if not _truetype(f.fname) and Path(f.fname).suffix.lower() == ".otf":
                font_manager.fontManager.addfont(str(_to_truetype(f.fname, folder, family)))
        _FACE.append(f"{family} TT")
        return _FACE[0]
    raise RuntimeError(f"none of the faces {FACES} is installed")


def use() -> None:
    """Set matplotlib's defaults for the paper's figures."""
    family = face()
    mpl.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": [family], "font.size": SIZE["label"],
        "axes.titlesize": SIZE["title"], "axes.labelsize": SIZE[AXIS_TITLE], "xtick.labelsize": SIZE["tick"],
        "ytick.labelsize": SIZE["tick"], "legend.fontsize": SIZE["tick"], "axes.linewidth": LINE,
        "xtick.major.width": LINE, "ytick.major.width": LINE, "xtick.minor.width": LINE, "ytick.minor.width": LINE,
        "xtick.major.size": 2.2, "ytick.major.size": 2.2, "xtick.major.pad": 2, "ytick.major.pad": 2,
        "axes.labelpad": 2.5, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": SECONDARY,
        "axes.labelcolor": SECONDARY, "xtick.color": SECONDARY, "ytick.color": SECONDARY, "text.color": INK,
        "xtick.labelcolor": SECONDARY, "ytick.labelcolor": SECONDARY, "axes.titlecolor": INK,
        "axes.titleweight": "bold", "axes.titlelocation": "left", "axes.titlepad": 4, "axes.grid": False,
        "lines.linewidth": THREAD["focus"], "lines.markersize": 3.2, "lines.solid_capstyle": "round",
        "patch.linewidth": 0.0, "legend.frameon": False, "legend.handlelength": 1.2, "legend.handletextpad": 0.5,
        "figure.dpi": 150, "savefig.dpi": 300, "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "figure.facecolor": PAPER, "axes.facecolor": PAPER, "savefig.facecolor": PAPER, "axes.axisbelow": True,
        "mathtext.fontset": "custom", "mathtext.rm": family, "mathtext.it": f"{family}:italic",
        "mathtext.bf": f"{family}:bold", "mathtext.sf": family, "mathtext.default": "regular",
        "pdf.compression": 6, "hatch.linewidth": 0.5,
    })


class _Printed:
    """The sizes of `PRINT` for the length of a block or of a call (`printed`)."""

    def __enter__(self):
        self._kept = dict(SIZE), dict(LEAD)
        SIZE.update(PRINT)
        LEAD.update(PRINT_LEAD)
        return self

    def __exit__(self, *exc) -> None:
        SIZE.update(self._kept[0])
        LEAD.update(self._kept[1])


def printed(draw=None):
    """Draw with the sizes of `PRINT`: while a sheet is drawn `SIZE` and `LEAD` hold `PRINT` and `PRINT_LEAD`, so that
    every form of `draw` and `panels` that takes a size when it is called sets its type at them, and matplotlib's
    defaults follow (`figure` sets them); afterwards the sizes are what they were, and a figure drawn next is set as
    before. Either a decorator of a figure module's `draw` (`@style.printed`), or, called without a function, a block
    around the whole drawing:

        with style.printed():
            fig = style.figure(HEIGHT)
            ...
    """
    if draw is None:
        return _Printed()
    import functools

    @functools.wraps(draw)
    def sized(*args, **kwargs):
        with _Printed():
            return draw(*args, **kwargs)

    return sized


def figure(height: float, width: float = WIDTH):
    """A figure of the text width, `height` inches tall, in the paper's style."""
    use()
    return plt.figure(figsize=(width, height))


def letter(fig, text: str, x: float, y: float) -> None:
    """A panel letter (8 pt bold, lower case) with its top left corner at (`x`, `y`) inches from the figure's lower
    left corner."""
    fig.text(x / fig.get_figwidth(), y / fig.get_figheight(), text.lower(), fontsize=LETTER, fontweight="bold",
             va="top", ha="left", color=INK)


def quiet(ax, reference: float | None = None, axis: str = "y") -> None:
    """An axis as the paper draws it: the left and bottom spines, short ticks, and at most one hairline reference
    (at `reference` on `axis`)."""
    ax.tick_params(length=2.2, width=LINE)
    if reference is not None:
        (ax.axhline if axis == "y" else ax.axvline)(reference, color=HAIRLINE, linewidth=LINE, zorder=0)


def save(fig, name: str, folder: str | os.PathLike, kind: str = "main") -> Path:
    """Write the figure as `<name>.pdf` and `<name>.png` (300 dpi) into `folder`; refuse one wider than the text or
    taller than its kind allows (`HEIGHT`)."""
    w, h = fig.get_size_inches()
    if w > WIDTH + 1e-6 or h > HEIGHT[kind] + 1e-6:
        raise ValueError(f"{name}: {w:.3f} x {h:.3f} in is larger than a {kind} figure may be "
                         f"({WIDTH:.3f} x {HEIGHT[kind]:.2f} in)")
    out = Path(folder)
    out.mkdir(parents=True, exist_ok=True)
    meta = {"Creator": None, "Producer": None, "CreationDate": None}
    fig.savefig(out / f"{name}.pdf", metadata=meta)
    fig.savefig(out / f"{name}.png", dpi=300, metadata={"Software": None})
    plt.close(fig)
    return out / f"{name}.pdf"


# ---- colour-vision deficiency -----------------------------------------------------------------------------------

MACHADO = {
    "protanopia": ((0.152286, 1.052583, -0.204868), (0.114503, 0.786281, 0.099216), (-0.003882, -0.048116, 1.051998)),
    "deuteranopia": ((0.367322, 0.860646, -0.227968), (0.280085, 0.672501, 0.047413),
                     (-0.011820, 0.042940, 0.968881)),
    "tritanopia": ((1.255528, -0.076749, -0.178779), (-0.078411, 0.930809, 0.147602), (0.004733, 0.691367, 0.303900)),
}
"""The matrices of Machado, Oliveira and Fernandes (2009) at full severity, on linear RGB."""


def _linear(hex_color: str) -> tuple[float, float, float]:
    out = []
    for i in (1, 3, 5):
        c = int(hex_color[i:i + 2], 16) / 255
        out.append(c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4)
    return out[0], out[1], out[2]


def _oklab(rgb: tuple[float, float, float]) -> tuple[float, float, float]:
    r, g, b = rgb
    l_ = math.cbrt(0.4122214708 * r + 0.5363325363 * g + 0.0514459929 * b)
    m_ = math.cbrt(0.2119034982 * r + 0.6806995451 * g + 0.1073969566 * b)
    s_ = math.cbrt(0.0883024619 * r + 0.2817188376 * g + 0.6299787005 * b)
    return (0.2104542553 * l_ + 0.7936177850 * m_ - 0.0040720468 * s_,
            1.9779984951 * l_ - 2.4285922050 * m_ + 0.4505937099 * s_,
            0.0259040371 * l_ + 0.7827717662 * m_ - 0.8086757660 * s_)


def _simulate(rgb: tuple[float, float, float], vision: str) -> tuple[float, float, float]:
    if vision == "normal":
        return rgb
    m = MACHADO[vision]
    out = [min(1.0, max(0.0, sum(row[k] * rgb[k] for k in range(3)))) for row in m]
    return out[0], out[1], out[2]


def lightness(color: str, vision: str = "normal") -> float:
    """The OKLab lightness x 100 of a colour as `vision` sees it ("normal", or one of `MACHADO`)."""
    return 100 * _oklab(_simulate(_linear(color), vision))[0]


def from_paper(color: str) -> float:
    """The OKLab distance x 100 of a colour from the paper's white: a fill under 6 does not print."""
    return 100 * math.dist(_oklab(_linear(color)), _oklab(_linear(PAPER)))


def ground(meaning: str) -> str:
    """The tint of a ground: the light tint of the hue of `meaning` (a key of `HUES`, of `RESTS`, or "grey"), which
    stands at `TINT_FLOOR` or more from the paper's white. A ground keeps its hue's meaning and is never alone:
    draw it with `draw.tinted`, which takes the word or mark that says the same."""
    alias = {"record": "history", "inferred": "external", "assembly": "handoff", "another": "event", "harm": "event"}
    name = alias.get(meaning, meaning)
    if name not in TINTS:
        raise ValueError(f"no ground {meaning!r} (one of {', '.join(TINTS)}, {', '.join(alias)})")
    colour = TINTS[name]
    if from_paper(colour) < TINT_FLOOR:
        raise ValueError(f"the tint of {name} stands {from_paper(colour):.1f} from white, under {TINT_FLOOR}")
    return colour


def cvd_distances(colors: dict[str, str] | None = None) -> dict[str, dict[tuple[str, str], float]]:
    """For each vision (normal and the three of `MACHADO`), the OKLab distance x 100 of every pair of `colors`
    (default: the four hues and the muted grey)."""
    colors = colors or (HUES | {"muted": MUTED})
    out: dict[str, dict[tuple[str, str], float]] = {}
    for vision in ("normal", *MACHADO):
        lab = {n: _oklab(_simulate(_linear(c), vision)) for n, c in colors.items()}
        out[vision] = {(a, b): 100 * math.dist(lab[a], lab[b]) for a, b in itertools.combinations(colors, 2)}
    return out
