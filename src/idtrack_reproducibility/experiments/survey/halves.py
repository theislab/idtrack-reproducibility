"""The halves of the fold in the survey's summaries (docs/fold.md; docs/experiments/survey.md, "The fold").

The survey's unit is the series accession (a pair of lists is sealed when either list's series is; the rows of an
instance's two lists have the row's gene id as their unit). Every summary of IDTrack's dating or answers is written for
the open half, the sealed half and both (`fold.halves`: the sealed half without the survey's units on the list of what
was seen), each with its judged units and the units left out. Within each half, the rows of an organism whose half is
held out (`fold.held_out`: the sealed half and both always, every half of an organism on which nothing was developed)
are summarised into the sealed file, the others into the published one: a summary's cells (`cells`) are the published
file's open half and the sealed file's sealed half and both (and its open half, where an organism on which nothing was
developed has rows in it). A summary that holds no answer of IDTrack is published on every half (`every_half`).

A table that lists IDTrack's dating series by series (one row per series: its band, its release) uses the dating as
the instrument and is published on both halves, except the rows that a summary judges (`listed`): the row of a series
held out that states a release lies in the sealed file, since its band beside its stated release is the sealed
outcome."""
from idtrack_reproducibility.experiments import fold as FO

EXPERIMENT = "survey"
PUBLISHED, SEALED = "published", "sealed"


def series_of(row):
    """A row's unit: its series accession."""
    return row["series"]


def organism_of(row):
    return row.get("organism")


def cells(rows, unit_of=series_of, organism_of=organism_of, half_of=None):
    """[(file, half, rows, units left out)]: the halves of `fold.halves` (the survey's seen units left out of the
    sealed half and both), each divided by `fold.held_out` of its rows' organisms into the published file's rows and the
    sealed file's (module docstring)."""
    out = []
    for half, rs, left in FO.halves(rows, EXPERIMENT, unit_of, half_of):
        held = [r for r in rs if FO.held_out(half, organism_of(r))]
        if half == "open":
            out.append((PUBLISHED, half, [r for r in rs if not FO.held_out(half, organism_of(r))], left))
            if held:
                out.append((SEALED, half, held, left))
        else:
            out.append((SEALED, half, held, left))
    return out


def stamp(summary, half, rows, left, unit_of=series_of, judged=None):
    """`summary` (a dict) with its half, its judged units (`fold.judged_units` of the rows `judged` keeps: every row by
    default) and the units left out as seen."""
    judged_rows = rows if judged is None else [r for r in rows if judged(r)]
    return dict(summary, half=half, judged_units=FO.judged_units(judged_rows, unit_of), units_left_out=left)


def collect(cells_, summaries, unit_of=series_of, judged=None):
    """(published, sealed): {half: its summary, stamped} of each file, from `cells` and their summaries in order."""
    out = {PUBLISHED: {}, SEALED: {}}
    for (file, half, rows, left), summary in zip(cells_, summaries):
        out[file][half] = stamp(summary, half, rows, left, unit_of, judged)
    return out[PUBLISHED], out[SEALED]


def summarise(rows, summary_of, unit_of=series_of, organism_of=organism_of, half_of=None, judged=None):
    """(published, sealed): {half: `summary_of(rows of the cell)`, stamped} of the published and the sealed file."""
    cs = cells(rows, unit_of, organism_of, half_of)
    return collect(cs, [summary_of(rs) for _, _, rs, _ in cs], unit_of, judged)


def every_half(rows, summary_of, unit_of=series_of, half_of=None, judged=None):
    """{half: `summary_of(rows of the half)`, stamped} for every half: a summary that holds no answer of IDTrack (the
    dating by overlap, the published guessers, the instrument's measures), published on every half, on the same units
    as IDTrack's."""
    return {half: stamp(summary_of(rs), half, rs, left, unit_of, judged)
            for half, rs, left in FO.halves(rows, EXPERIMENT, unit_of, half_of)}


def states_release(statement, organism):
    """Whether a series' statement (a row of `stated.jsonl`) gives a release for `organism` (or for no named
    organism): the series is one that the validation against the stated releases judges."""
    rel = (statement or {}).get("releases") or {}
    return bool((statement or {}).get("stated")) and bool(rel.get(organism) or rel.get("_unknown"))


def listed(rows, stated_by, series_of=series_of, organism_of=organism_of):
    """(published rows, sealed rows) of a table that lists IDTrack's dating series by series: a row lies in the sealed
    file when its series is held out (`fold.held_out` of the series' half and the row's organism) and states a release
    (`states_release` of its statement in `stated_by`, {accession: statement}); every other row is published."""
    pub, sealed = [], []
    for r in rows:
        a, o = series_of(r), organism_of(r)
        (sealed if FO.held_out(FO.fold(a), o) and states_release(stated_by.get(a), o) else pub).append(r)
    return pub, sealed
