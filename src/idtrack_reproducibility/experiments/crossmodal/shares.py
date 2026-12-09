"""Shares that the scoring's summaries carry beside their counts, computed from each task's verdicts per unit
(`scores/<label>/<task>/lines.tsv.gz`, `score`) for the tables `report` gathers (docs/experiments/crossmodal.md, "The
rules that hold for every task", point 5). No step but `report` reads this module.

- `none_rows`: per cell of `rates.tsv` on rows (`per` = `row`: task, table, route, role, half, as `score.rates` cuts
  them), the share answered with no gene (`none_share`: `none` over the rows judged, `units`) with its 95 % interval
  (`none_low`, `none_high`): a unit may hold several rows of a cell, so the bootstrap over the units with all their
  rows, on the draws of `score.rate_row` (`unit_bootstrap.share_intervals`, `score.DRAWS` draws, seed `score.SEED`,
  over the cell's judged rows), so that it is drawn on the same units as the cell's right and another;
  `none_of_units` gives the same columns on distinct units (`per` = `unit`, one row per unit by construction) from a
  row's own counts, with Wilson's interval;
- `table_rows`: per cell of `graph_only_summary.tsv` (task, table, half and side: `only_idtrack`, `only_coalesced`),
  the rows of the half that both sides of `score.graph_only` read (IDTrack's default call and the task's coalesced
  route, on the same row: `table_rows`, of `table_units` distinct units), the rows the side holds (`rows`) and their
  share (`rows_share`) with its 95 % interval (`rows_low`, `rows_high`), the bootstrap over those `table_units` units,
  as above (the units the share is judged on: the summary's own `judged_units` counts the side's units). Each table of
  the task's rows and `all` has its rows on every half, whatever the side holds, as in `score.summary_of`.

Each is keyed by the columns that name its summary's cell (`NONE_KEYS`, `ROWS_KEYS`); `report` joins it to the
gathered table and to its sealed twin alike, so a column joins the row it describes in the file that row is in.
"""
import numpy as np
import pandas as pd

from idtrack_reproducibility.experiments import unit_bootstrap as UB
from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal import score as S

LINES = ["table", "row", "unit", "fold", "organism", "route", "role", "answer", "class"]
"""The columns of `lines.tsv.gz` read."""
NONE_KEYS = ["task", "table", "route", "role", "half", "per"]
ROWS_KEYS = ["task", "table", "half", "which"]
SIDES = ("only_idtrack", "only_coalesced")


def read_lines(label, task):
    """A task's verdicts per unit and route (`LINES`), or None where the task has none."""
    p = C.scores(label, task, "lines.tsv.gz")
    try:
        return C.read_tsv(p, usecols=LINES)
    except FileNotFoundError:
        return None


def none_rows(task, lines):
    """The rows of `none_share`, `none_low`, `none_high` of every cell of `rates.tsv` on rows (module docstring)."""
    masks, left = C.half_masks(lines)
    by_all, _ = S.cells(lines, masks, left, ["route", "role"])
    by_tab, _ = S.cells(lines, masks, left, ["table", "route", "role"])
    cls = lines["class"].to_numpy()
    unit = lines["unit"].astype(str).to_numpy()
    judged = np.isin(cls, S.JUDGED)
    out = []
    for half in S.HALVES:
        for table_key, src in (("all", by_all[half]), (None, by_tab[half])):
            for key, pos in src.items():
                table, route, role = (table_key,) + key if table_key else key
                p = pos[judged[pos]]
                none = cls[p] == "none"
                lo, hi = UB.share_intervals(unit[p], {"none": none}, n=S.DRAWS, seed=S.SEED)["none"]
                out.append(dict(task=task, table=table, route=route, role=role, half=half, per="row",
                                none_share=none.sum() / len(p) if len(p) else np.nan, none_low=lo, none_high=hi))
    return pd.DataFrame(out, columns=NONE_KEYS + ["none_share", "none_low", "none_high"])


def none_of_units(none, units):
    """(`none_share`, `none_low`, `none_high`) of a `rates.tsv` row on distinct units, from its own counts: Wilson's
    interval, one row per unit."""
    k, n = int(none), int(units)
    lo, hi = C.wilson(k, n)
    return (k / n if n else np.nan), lo, hi


def table_rows(task, lines):
    """The rows of `table_rows`, `rows_share`, `rows_low`, `rows_high` (and `rows`, to be checked against the
    summary's own count) of every cell of `graph_only_summary.tsv` (module docstring); none for a task without both
    sides (`score.compares_coalesced`)."""
    cols = ROWS_KEYS + ["rows", "table_rows", "table_units", "rows_share", "rows_low", "rows_high"]
    if not S.compares_coalesced(task):
        return pd.DataFrame(columns=cols)
    co = next(r for r, ro in C.roles(task).items() if ro == "coalesced")
    i = lines.loc[lines["route"] == "idtrack", ["table", "row", "unit", "fold", "answer"]]
    c = lines.loc[lines["route"] == co, ["table", "row", "answer"]]
    both = i.merge(c, on=["table", "row"], suffixes=("", "_co"), how="inner")
    side = {"only_idtrack": ((both["answer"] != "") & (both["answer_co"] == "")).to_numpy(),
            "only_coalesced": ((both["answer"] == "") & (both["answer_co"] != "")).to_numpy()}
    unit = both["unit"].astype(str).to_numpy()
    masks, _ = C.half_masks(both)
    out = []
    for table_key in ["all"] + sorted(set(lines["table"])):
        tm = np.ones(len(both), dtype=bool) if table_key == "all" else (both["table"] == table_key).to_numpy()
        for half in S.HALVES:
            cell = tm & masks[half]
            for which in SIDES:
                x = side[which][cell]
                lo, hi = UB.share_intervals(unit[cell], {"rows": x}, n=S.DRAWS, seed=S.SEED)["rows"]
                n = int(cell.sum())
                out.append(dict(task=task, table=table_key, half=half, which=which, rows=int(x.sum()), table_rows=n,
                                table_units=len(set(unit[cell])), rows_share=x.sum() / n if n else np.nan,
                                rows_low=lo, rows_high=hi))
    return pd.DataFrame(out, columns=cols)
