"""The tables a reader sees, for one version of IDTrack: every task's tables gathered, and a summary.

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.report <label>

Gathers `scores/<label>/<task>/<table>` of every task into `scores/<label>/<table>` (`rates.tsv`, `paired.tsv`,
`graph_only_summary.tsv`, `withdrawn.tsv`, `denominator.tsv`, `cases.tsv`, `panel.tsv`), and each summary's sealed
twin likewise (`<table>_sealed.tsv`: the rows of IDTrack's readings on the sealed half and on both, declared in
`steps.SEALED` and unpublished until the fold is opened), the dating of every table read (`dating.tsv`, from IDTrack's
answers: a measure of the tables over both halves with IDTrack's dating as the instrument, `steps.INSTRUMENT`; the
band's smallest and largest release beside it, `band_lo` and `band_hi`, so that one release and a range read alike),
and writes `summary.txt`, which reads the published tables only: per task, one table on the open half (each
route with its role: units judged, right, tie, another gene with those at the same place, none, with the Wilson
interval of right and of another), the paired differences of IDTrack's readings with the coalesced route on the open
half (bootstrap intervals over the task's clusters and over units), the rows only IDTrack answers and only the
coalesced route answers, the identifiers their database replaced, withdrew or deleted; then across tasks the
denominator of kinds (both halves; no answer of IDTrack).

Gathering adds to the summaries what each task's verdicts per unit give beside their counts (`shares`; every column
joins the row it describes, in the published table and in its twin alike, so no row changes file): on every row of
`rates.tsv`, the share answered with no gene with its interval (`none_share`, `none_low`, `none_high`); on every row of
`graph_only_summary.tsv`, the rows of the half that both sides read (`table_rows`, of `table_units` units) and the
side's rows as a share of them with its interval (`rows_share`, `rows_low`, `rows_high`), the side's count of rows
checked against the summary's own; and on every row of `cases.tsv`, its half (`open`: a named case is of the open half
by its rule, `score.cases`) and, where the task writes them (`legacy.cases`), the correlations of the case's row with
the gene each route reads it to (`rho_usual`, `rho_coalesced`, `rho_idtrack`, with the genes and the cohort they are
read in).
"""
import glob
import os
import sys

import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal import shares as SH
from idtrack_reproducibility.experiments.crossmodal import tasks as T

TABLES = ("rates.tsv", "paired.tsv", "graph_only_summary.tsv", "withdrawn.tsv", "denominator.tsv", "cases.tsv",
          "panel.tsv")
TWINS = tuple(C.sealed_twin(x) for x in TABLES if x != "cases.tsv")  # gathered, never read into `summary.txt`
ROLE_ORDER = ("usual", "usual_fair", "own_key", "source", "coalesced", "coalesced_other", "ceiling", "idtrack", "idtrack_dated",
              "idtrack_recorded", "idtrack_extra")


CASES_RHO = "cases_rho.tsv"
"""A task's correlations of its named cases (`legacy.cases`), joined into `cases.tsv`."""


def band_ends(band):
    """(`band_lo`, `band_hi`): the smallest and largest release of a dating's band (`|`-joined releases), or ("", "")
    where nothing of the table was dated."""
    releases = [int(x) for x in str(band).split("|") if x.strip()]
    return (min(releases), max(releases)) if releases else ("", "")


def with_shares(label, out):
    """`out` (the gathered tables) with the columns of `shares` joined to `rates.tsv`, `graph_only_summary.tsv` and
    their twins (module docstring), each task's verdicts read once."""
    none, rows = [], []
    for t in T.TASKS:
        lines = SH.read_lines(label, t)
        if lines is None:
            continue
        none.append(SH.none_rows(t, lines))
        rows.append(SH.table_rows(t, lines))
        del lines
    none = pd.concat(none, ignore_index=True) if none else pd.DataFrame(columns=SH.NONE_KEYS)
    rows = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=SH.ROWS_KEYS)
    for name in ("rates.tsv", C.sealed_twin("rates.tsv")):
        df = out[name]
        if not len(df.columns):
            continue
        df = df.merge(none, on=SH.NONE_KEYS, how="left", validate="many_to_one")
        unit = (df["per"] == "unit").to_numpy()
        if unit.any():
            got = [SH.none_of_units(k, n) for k, n in zip(df.loc[unit, "none"], df.loc[unit, "units"])]
            df.loc[unit, ["none_share", "none_low", "none_high"]] = got
        out[name] = df
    for name in ("graph_only_summary.tsv", C.sealed_twin("graph_only_summary.tsv")):
        df = out[name]
        if not len(df.columns):
            continue
        df = df.merge(rows.rename(columns={"rows": "rows_counted"}), on=SH.ROWS_KEYS, how="left",
                      validate="one_to_one")
        counted = df["rows_counted"].notna()
        if (df.loc[counted, "rows_counted"].astype(int) != df.loc[counted, "rows"].astype(int)).any():
            raise ValueError(f"{name}: the rows only one side answers differ from the verdicts per unit")
        out[name] = df.drop(columns="rows_counted")
    return out


def with_cases(label, cases):
    """`cases.tsv` with its half and, where a task writes them, its correlations (`CASES_RHO`; module docstring)."""
    if not len(cases.columns):
        return cases
    rho = [C.read_tsv(p) for t in T.TASKS if os.path.exists(p := C.scores(label, t, CASES_RHO))]
    rho = [r for r in rho if len(r.columns)]
    cases = cases.assign(half="open")
    if rho:
        cases = cases.merge(pd.concat(rho, ignore_index=True), on=["task", "rule", "table", "row"], how="left",
                            validate="one_to_one")
    return cases


def gather(label):
    out = {}
    for name in TABLES + TWINS:
        frames = [C.read_tsv(p) for t in T.TASKS if os.path.exists(p := C.scores(label, t, name))
                  and os.path.getsize(p) > 1]
        frames = [f for f in frames if len(f.columns)]
        out[name] = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    out = with_shares(label, out)
    out["cases.tsv"] = with_cases(label, out["cases.tsv"])
    for name in TABLES + TWINS:
        C.write_tsv(out[name], C.scores(label, name))
    dating = [C.read_tsv(p) for p in sorted(glob.glob(C.answers(label, "*__dating_*.tsv")))]
    dating = [d for d in dating if len(d)]
    dt = pd.concat(dating, ignore_index=True) if dating else pd.DataFrame(columns=["task", "band"])
    ends = [band_ends(b) for b in dt["band"]]
    dt = dt.assign(band_lo=[e[0] for e in ends], band_hi=[e[1] for e in ends])
    C.write_tsv(dt, C.scores(label, "dating.tsv"))
    out["dating.tsv"] = dt
    return out


def pct(x):
    try:
        return f"{100 * float(x):.2f}"
    except ValueError:
        return ""


def task_block(task, t):
    lines = [f"## {task}", ""]
    r = t["rates.tsv"]
    r = r[(r["task"] == task) & (r["table"] == "all") & (r["half"] == "open") & (r["per"] == "row")].copy()
    if r.empty:
        return lines + ["(no units)", ""]
    r["o"] = r["role"].map({k: i for i, k in enumerate(ROLE_ORDER)})
    r = r.sort_values(["o", "route"])
    lines.append("route\trole\tunits\tright\ttie\tanother(near)\tnone\tright %\t[95%]\tanother %\t[95%]\t"
                 "right %, several genes by expectation\tanother %, by expectation")
    for _, x in r.iterrows():
        lines.append(f"{x['route']}\t{x['role']}\t{x['units']}\t{x['right']}\t{x['tie']}\t"
                     f"{int(x['another']) + int(x['answered_none'])}({x['another_near']})\t{x['none']}\t"
                     f"{pct(x['right_share'])}\t[{pct(x['right_low'])}, {pct(x['right_high'])}]\t"
                     f"{pct(x['another_share'])}\t[{pct(x['another_low'])}, {pct(x['another_high'])}]\t"
                     f"{pct(x['right_expected_share'])}\t{pct(x['another_expected_share'])}")
    p = t["paired.tsv"]
    p = p[(p["task"] == task) & (p["table"] == "all") & (p["half"] == "open")
          & p["other_role"].isin(("coalesced", "coalesced_other"))] if len(p) else p
    if len(p):
        lines += ["", "paired (open; IDTrack minus the other, points of the share; [cluster bootstrap] [unit bootstrap])"]
        for _, x in p.iterrows():
            reading = x["idtrack"]
            lines.append(
                f"{reading} - {x['other']}: n {x['units']}; right {x['right_idtrack']} vs {x['right_other']} "
                f"= {pct(x['right_diff'])} [{pct(x['right_diff_low_cluster'])}, {pct(x['right_diff_high_cluster'])}]"
                f" [{pct(x['right_diff_low_unit'])}, {pct(x['right_diff_high_unit'])}]; another "
                f"{x['another_idtrack']} vs {x['another_other']} = {pct(x['another_diff'])} "
                f"[{pct(x['another_diff_low_unit'])}, {pct(x['another_diff_high_unit'])}]; none {x['none_idtrack']} "
                f"vs {x['none_other']}; restored {x['restored']}, harm {x['harm']}, harm of the other "
                f"{x['harm_of_other']}; clusters {x['clusters']}")
    g = t["graph_only_summary.tsv"]
    g = g[(g["task"] == task) & (g["table"] == "all") & (g["half"] == "open")] if len(g) else g
    if len(g):
        lines += ["", "rows only one answers (open): which, rows, judged, right, tie, another, indeterminate, "
                  "undecided, right % [95%]"]
        for _, x in g.iterrows():
            lines.append(f"{x['which']}: {x['rows']}, {x['judged']}, {x['right']}, {x['tie']}, {x['another']}, "
                         f"{x['indeterminate']}, {x['undecided']}, {pct(x['right_share'])} "
                         f"[{pct(x['right_low'])}, {pct(x['right_high'])}]")
    w = t["withdrawn.tsv"]
    w = w[(w["task"] == task) & (w["half"] == "open")] if len(w) else w
    if len(w):
        lines += ["", "identifiers their database replaced, withdrew or deleted (open): database, status, route, "
                  "units, answered, right, another, answered where the truth names none, undecided"]
        for _, x in w.iterrows():
            lines.append(f"{x['id_db']}, {x['id_status']}, {x['route']}: {x['units']}, {x['answered']}, "
                         f"{x['right']}, {x['another']}, {x['answered_none']}, {x['undecided']}")
    return lines + [""]


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 1:
        sys.exit(__doc__)
    label = argv[0]
    t = gather(label)
    out = [f"# The crossmodal experiment, IDTrack {label}: the open half", ""]
    for task in T.TASKS:
        out += task_block(task, t)
    pn = t["panel.tsv"]
    pn = pn[pn["half"] == "open"] if len(pn) else pn
    if len(pn):
        out += ["## What comes back, countable before joining (per table)", "",
                "task\ttable\ttarget release\tusual route\tunits\tnot attached by the target's own table %\t"
                "open judged\tusual not right\tusual on another gene\tread back by the default call %\t"
                "default call on another gene"]
        for _, x in pn.iterrows():
            out.append(f"{x['task']}\t{x['table']}\t{x['target_release']}\t{x['usual']}\t{x['units']}\t"
                       f"{pct(x['not_attached_share'])}\t{x['judged']}\t{x['usual_not_right']}\t"
                       f"{x['usual_another']}\t{pct(x['read_back_share'])}\t{x['idtrack_another']}")
        out.append("")
    d = t["denominator.tsv"]
    if len(d):
        d = d[(d["table"] == "all") & (d["column"] == "id") & (d["half"] == "both")]
        out += ["## The denominator: distinct identifier strings by kind (both halves)", "",
                "task\tkind\tread by the package\tstrings\tshare %"]
        for _, x in d.iterrows():
            out.append(f"{x['task']}\t{x['kind']}\t{x['read']}\t{x['strings']}\t{pct(x['share'])}")
    with open(C.scores(label, "summary.txt"), "w") as fh:
        fh.write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
