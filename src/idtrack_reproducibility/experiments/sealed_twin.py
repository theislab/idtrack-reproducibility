"""A summary of IDTrack's routes written for the three halves into two files (docs/fold.md, "Every summary of IDTrack's
routes is written for three halves"): the published file and its sealed twin, `<name>_sealed.<ext>` beside it.

The halves come from `fold.halves` alone (`frame_halves` runs it over the rows of a table); which rows lie in the twin,
from `fold.held_out` alone (`split`). The twin holds every held-out row of the table, of the sealed routes (IDTrack's
and the composed ones, `composed.sealed`) and of the routes compared with them in it, so that a selection of a half on
the twin gives a comparison on the same units; the published file holds every row not held out, and the held-out rows of
the routes that read one source. A row whose half is not the open half of a developed organism is held out, a label the
table does not name included: a table that carries a scope of its own beside the fold's halves names its labels
(`own_scope`)."""
import os

from idtrack_reproducibility.experiments import fold as FO

_EXTENSIONS = (".tsv.gz", ".parquet", ".tsv", ".json", ".csv")


def frame_halves(df, experiment, unit_of, half_of=None):
    """[(half, its rows, units left out)] of a DataFrame by `fold.halves`; `unit_of` and `half_of` are column names
    (default half: `fold` of the unit)."""
    units = df[unit_of].astype(str).tolist()
    halves_ = df[half_of].tolist() if half_of else None
    out = []
    for half, pos, left in FO.halves(range(len(df)), experiment, units.__getitem__,
                                     halves_.__getitem__ if halves_ is not None else None):
        out.append((half, df.iloc[list(pos)], left))
    return out


def judged(df, unit_of):
    """`fold.judged_units` of a DataFrame's rows."""
    return FO.judged_units(df[unit_of].astype(str).tolist(), str)


def held_one(half, organism=None, own_scope=()):
    """Whether a row of half `half` and organism `organism` lies in the sealed twin: the one held test of every
    splitter (`held`, and the splitters of rows that are not a DataFrame). A row of the open half of an organism on
    which development read is not held out (`fold.held_out`), nor a row of a scope the table names of its own beside
    the fold's halves (`own_scope`: the labels of such a scope, such as every unit of a route that reads no answer of
    IDTrack); every other row is held out, a label the table does not name included."""
    return half not in own_scope and (half not in FO.LABELS or FO.held_out(half, organism))


def held(df, half="fold", organism=None, own_scope=()):
    """A boolean list: whether each row lies in the sealed twin (`held_one`). `half` and `organism` are column names;
    without an organism column, `organism` may be one organism for the whole table."""
    orgs = df[organism].tolist() if organism in df.columns else [organism] * len(df)
    return [held_one(h, o, own_scope) for h, o in zip(df[half], orgs)]


def split(df, sealed_route, half="fold", organism=None, own_scope=()):
    """(published rows, twin rows) of a summary. `sealed_route` gives, per row, whether it rests on a route whose
    held-out rows are sealed, IDTrack's or composed (`composed.sealed`; a boolean list or Series, or one boolean for the
    whole table)."""
    h = held(df, half, organism, own_scope)
    ui = [sealed_route] * len(df) if isinstance(sealed_route, bool) else list(sealed_route)
    keep = [not a or not b for a, b in zip(h, ui)]
    return df[keep], df[h]


def twin_path(path):
    """`<name>_sealed.<ext>` beside `path`."""
    for ext in _EXTENSIONS:
        if path.endswith(ext):
            return path[: -len(ext)] + "_sealed" + ext
    root, ext = os.path.splitext(path)
    return root + "_sealed" + ext


def write_pair(df, path, sealed_route, writer, half="fold", organism=None, own_scope=()):
    """Write the published rows to `path` and the held-out rows to its twin with `writer(frame, path)`; returns the
    published rows."""
    pub, twin = split(df, sealed_route, half, organism, own_scope)
    writer(pub, path)
    writer(twin, twin_path(path))
    return pub
