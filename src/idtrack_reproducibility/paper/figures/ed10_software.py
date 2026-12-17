"""Extended Data Figure 10 of the paper: IDTrack in Python and in the browser. What a user gets from the package and
from the web app, shown as they are: lines of Python and what they printed, as run; parts of the web app's pages,
as the browser drew them; a call of its HTTP API and the start of its answer. Every number on the sheet is the
software's output, shown as such; no panel's title carries one.

Everything the sheet draws is read from the files beside this module, in `screens/`, made by the scripts there at
the release the paper describes (docs/paper.md, Extended Data Figure 10): `python.json` (the lines and their output,
`screens/python.py`), `api.json` (the API's answer, `screens/screens.cjs`), `screens.json` and the PNG files (the
parts of the pages and the versions of the web app, `screens/screens.cjs`), `renamed_older.tsv` and
`renamed_newer.tsv` (the lists the join pastes, `screens/inputs.py`).

Panels: a, the lines of Python that open the released human graph, read the older sample of Figure 1 from its 10x
feature file, convert its names to HGNC symbols with the release inferred from the names, and print the list's date
and four of its rows; the lines in ink, what they printed in grey; b, the web app's answer to MEG8 read at release
84, to release 116: its status and sentence, and its path through the releases as drawn; c, the decision of the
answer to GNB2L1 read at release 84: the statement that decided it, and the first rows of the table of statements;
d, the join of the renamed genes of Figure 1a with their molecules, list A read at release 84 and list B at 93: the
two readings and the ways of joining compared, list A's columns; e, the API's call for the answer to GNB2L1 (in ink)
and the start of its answer (in grey), a field left out marked with an ellipsis.

The parts of pages are printed at one scale, the widest at the sheet's width (`_scale`), so that the web app's type
is of one size on the sheet; a part whose smallest type would print under 5 pt (`FLOOR`) is refused. A panel's parts
lie on a card of the web app's ground with a hairline edge.
"""
from __future__ import annotations

import json
import textwrap
from pathlib import Path

import matplotlib.image as mpimg

from idtrack_reproducibility.paper.figures import style
from idtrack_reproducibility.paper.figures import draw as D

__all__ = ["HEADLINE", "HEIGHT", "PANELS", "draw"]

HEIGHT = 6.41
"""The sheet's height in inches; the width is the text's (`style.WIDTH`)."""
PANELS = 5
"""The lettered panels, a to e."""
HEADLINE = "IDTrack in Python and in the browser."

SCREENS = Path(__file__).resolve().parent / "screens"
"""The files the sheet draws: the parts of the web app's pages, the lines of Python and the API's answer."""
W = style.WIDTH
EDGE = 0.045
"""The sheet's margin on every side: nothing nearer the trim."""
LEFT, RIGHT = EDGE, W - EDGE
GAP = 0.13
"""The space between two bands of panels (in)."""
UNDER = 0.05
"""The space between a panel's title and what it shows (in)."""
BETWEEN = 0.2
"""The space between the two panels of the last band (in)."""
MONO = "DejaVu Sans Mono"
"""The face of lines of code and of what they print."""
PITCH = 0.1
"""The pitch of a line of code (in)."""
FLOOR = 5.0
"""The smallest type (pt) a part of a page may print at."""

TITLES = {
    "a": "In Python, one call dates a list by its own names and converts every row",
    "b": "In the browser, each answer comes with its path through Ensembl’s releases",
    "c": "Each answer states which statement decided it and which ones agree",
    "d": "Two lists joined, each read\nat its own release",
    "e": "The HTTP API gives any program\nthe same answers",
}
"""The panels' titles: what a user gets (no number)."""


def _record(name: str):
    return json.loads((SCREENS / name).read_text())


def _scale(parts: dict) -> float:
    """The points per CSS pixel at which every part of a page prints: the widest part at the sheet's width. Refuses a
    part whose smallest type would print under `FLOOR`."""
    scale = (RIGHT - LEFT) * 72 / max(part["width"] for part in parts.values())
    for name, part in parts.items():
        if part["least_type"] * scale < FLOOR:
            raise ValueError(f"{name}: its smallest type would print at {part['least_type'] * scale:.2f} pt")
    return scale


def _card(fig, parts: list[dict], scale: float, left: float, top: float, width: float) -> float:
    """The parts of a page, one under the other, at `scale`, on a card of the web app's ground `width` inches wide
    with its top left corner at (`left`, `top`); returns the height under it."""
    images = [mpimg.imread(SCREENS / part["file"]) for part in parts]
    sizes = [(part["width"] * scale / 72, part["height"] * scale / 72) for part in parts]
    if max(w for w, _ in sizes) > width + 1e-6:
        raise ValueError(f"a part of {max(w for w, _ in sizes):.2f} in does not fit a card of {width:.2f} in")
    tall = sum(h for _, h in sizes)
    box = (left / W, (top - tall) / fig.get_figheight(), width / W, tall / fig.get_figheight())
    ground = fig.add_axes(box, zorder=1)
    ground.set_facecolor(tuple(images[0][1, 1][:3]))  # the web app's ground, as the part shows it
    ground.set_xticks([])
    ground.set_yticks([])
    for spine in ground.spines.values():
        spine.set_visible(False)
    y = top
    for image, (w, h) in zip(images, sizes):
        ax = fig.add_axes((left / W, (y - h) / fig.get_figheight(), w / W, h / fig.get_figheight()), zorder=2)
        ax.imshow(image, interpolation="none", aspect="auto")
        ax.set_axis_off()
        y -= h
    edge = fig.add_axes(box, zorder=3)  # the hairline edge, over the parts
    edge.patch.set_visible(False)
    edge.set_xticks([])
    edge.set_yticks([])
    for spine in edge.spines.values():
        spine.set_color(style.HAIRLINE)
        spine.set_linewidth(style.LINE)
    return top - tall


def _mono(fig, text: str) -> float:
    """The width in inches of `text` set in `MONO` at the size of a note, as the PDF sets it (`draw.measure`)."""
    t = fig.text(0, 0, text, fontsize=style.SIZE["note"], family=MONO)
    font = t.get_fontproperties()
    wide = t.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi
    t.remove()
    return max(wide, D.TextToPath().get_text_width_height_descent(text, font, ismath=False)[0] / 72)


def _lines(fig, lines: list[str], left: float, top: float, color: str, right: float = RIGHT) -> float:
    """Lines of code or of what it printed, in `MONO`, from (`left`, `top`) down; returns the height under them.
    Refuses a line that would pass `right`."""
    for k, line in enumerate(lines):
        if left + _mono(fig, line) > right:
            raise ValueError(f"a line passes the panel's right edge: {line!r}")
        D._text(fig, left, top - k * PITCH, line, style.SIZE["note"], color=color, family=MONO)
    return top - len(lines) * PITCH


def _python(fig, top: float) -> float:
    """Panel a: the lines as run, in ink, and what they printed, in grey."""
    run = _record("python.json")
    y = D.heading(fig, "a", TITLES["a"], LEFT, top) - UNDER
    y = _lines(fig, run["code"], LEFT, y, style.INK) - 0.04
    return _lines(fig, run["output"], LEFT, y, style.SECONDARY)


def _request(request: str, width: int) -> list[str]:
    """The API's call, its query broken before an `&` where the line would pass `width` characters."""
    method, address = request.split(" ", 1)
    path, query = address.split("?", 1)
    lines, line = [f"{method} {path}"], "    ?"
    for k, part in enumerate(query.split("&")):
        piece = part if k == 0 else "&" + part
        if len(line) + len(piece) > width and line != "    ?":
            lines.append(line)
            line = "    "
        line += piece
    return lines + [line]


def _answer(answer: dict, width: int) -> list[str]:
    """The start of the API's answer: its query, status and change, its first candidate's target and its first
    note, each as the answer holds it; what is left out is an ellipsis. The note's text is broken at spaces to
    `width` characters."""
    q = lambda value: json.dumps(value, ensure_ascii=False)  # noqa: E731
    candidate, note = answer["candidates"][0], answer["notes"][0]
    lines = [
        f'{{"query_id": {q(answer["query_id"])}, "status": {q(answer["status"])},',
        f' "change": {q(answer["change"])}, "decided_by": {q(answer["decided_by"])},',
        ' "candidates": [',
        f'   {{"target": {q(candidate["target"])}, …}}],',
        ' "notes": [',
        f'   {{"code": {q(note["code"])},',
    ]
    text = textwrap.wrap(f'"text": {q(note["text"])}}}, …],', width - 4, subsequent_indent="  ")
    lines += ["    " + line for line in text]
    return lines + [" …}"]


def _api(fig, left: float, top: float, width: float) -> float:
    """Panel e: the call, in ink, and the start of the answer, in grey."""
    record = _record("api.json")
    chars = int(width / _mono(fig, "0" * 10) * 10)
    y = D.heading(fig, "e", TITLES["e"], left, top) - UNDER
    y = _lines(fig, _request(record["request"], chars), left, y, style.INK) - 0.04
    return _lines(fig, _answer(record["answer"], chars), left, y, style.SECONDARY)


@style.printed
def draw(repository: Path, data: Path | None = None):
    """The sheet: the lines of Python (a), the answer and its path (b), the decision (c), and in the last band the
    join (d) beside the API (e), placed by hand in inches from the sheet's foot, each band under the one above."""
    fig = style.figure(HEIGHT)
    fig.canvas.draw()  # a renderer, for the widths of words
    parts = _record("screens.json")["parts"]
    scale = _scale(parts)
    top = HEIGHT - 0.055
    top = _python(fig, top) - GAP
    y = D.heading(fig, "b", TITLES["b"], LEFT, top) - UNDER
    top = _card(fig, [parts["meg8_tie"], parts["meg8_path"]], scale, LEFT, y, RIGHT - LEFT) - GAP
    y = D.heading(fig, "c", TITLES["c"], LEFT, top) - UNDER
    top = _card(fig, [parts["gnb2l1_decided"], parts["gnb2l1_statements"]], scale, LEFT, y, RIGHT - LEFT) - GAP
    width = max(parts[name]["width"] for name in ("join_readings", "join_ways")) * scale / 72
    y = D.heading(fig, "d", TITLES["d"], LEFT, top) - UNDER
    foot = min(_card(fig, [parts["join_readings"], parts["join_ways"]], scale, LEFT, y, width),
               _api(fig, LEFT + width + BETWEEN, top, RIGHT - LEFT - width - BETWEEN))
    if foot < EDGE:
        raise ValueError(f"the sheet is {EDGE - foot:.2f} in too short for its panels")
    return fig
