"""The correlation of each named case of the task `legacy` with the gene each route reads it to, across the tumours
of its judging cohort (docs/experiments/crossmodal.md, `legacy`), for one version of IDTrack. No other step reads this
module.

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.legacy.cases <label>

Reads the task's named cases (`scores/<label>/legacy/cases.tsv`, `score.cases`: rows of the open half, each with the
cut answer of the coalesced route, of IDTrack's default call and of the usual route), the task's units (each row's
judging cohort) and, for each cohort a case names, the legacy matrix and the harmonized matrix of the same tumours as
the truth reads them (`units.legacy_matrix`, `units.harmonized_matrix`). For every case and each of those routes:
the Spearman correlation, over the tumours in both matrices, of the case's legacy row (log2 of its value plus one)
with the harmonized row of the gene the route answers, computed as the truth computes its correlations
(`units.zrank`). A route that answers no gene or several has no correlation, nor does a gene that the judging cohort
does not express (non-zero in fewer than `units.MIN_TUMOURS` tumours: the judge leaves such an answer unjudged), nor
a row that the cohort does not express. Writes `scores/<label>/legacy/cases_rho.tsv`: per case (task, rule, table,
row) the cohort and its tumours, and for each route its gene (`gene_<route>`) and correlation (`rho_<route>`, four
decimals, as the truth's), the routes named `usual` (the task's one route of that role), `coalesced` and `idtrack`;
`report` joins them into the gathered `cases.tsv`. Every case is of the open half.
"""
import sys

import numpy as np
import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.legacy import units as U

TASK = "legacy"
NAME = "cases_rho.tsv"
SIDES = ("usual", "coalesced", "idtrack")
COLUMNS = ["task", "rule", "table", "row", "cohort", "tumours"] + [f"{x}_{r}" for r in SIDES for x in ("gene", "rho")]


def usual_gene(text):
    """The answer of the case's usual route from its column `usual` (`<route>=<answer>`, `;`-joined over the task's
    routes of that role): the task has one."""
    parts = [x.split("=", 1) for x in str(text).split(";") if x]
    if len(parts) != 1:
        raise ValueError(f"a case of {TASK} names one usual route, not {len(parts)}: {text!r}")
    return parts[0][1]


def correlations(cohort, row, genes):
    """(the tumours in both matrices of `cohort`, {gene: the correlation of the legacy row `row` with it}) for the
    genes of `genes` that the cohort expresses, where the cohort expresses the row (module docstring)."""
    leg, gdc = U.legacy_matrix(cohort), U.harmonized_matrix(cohort)
    shared = sorted(set(leg.columns) & set(gdc.columns))
    if row not in leg.index:
        return len(shared), {}
    x = np.log2(leg.loc[[row], shared].to_numpy(dtype=np.float64) + 1)
    if (x > 0).sum() < U.MIN_TUMOURS:
        return len(shared), {}
    keep = [g for g in sorted(genes) if g in gdc.index]
    y = gdc.loc[keep, shared].to_numpy(dtype=np.float64)
    expressed = (y > 0).sum(axis=1) >= U.MIN_TUMOURS
    keep = [g for g, e in zip(keep, expressed) if e]
    if not keep:
        return len(shared), {}
    rho = U.zrank(y[expressed]) @ U.zrank(x)[0]
    return len(shared), {g: round(float(r), 4) for g, r in zip(keep, rho)}


def rows_of(cases, units):
    """The rows of `cases_rho.tsv` of the named cases (module docstring)."""
    cohort_of = dict(zip(zip(units["table"], units["row"]), units["judging_cohort"]))
    out = []
    for c in cases.to_dict("records"):
        genes = {"usual": usual_gene(c["usual"]), "coalesced": c["coalesced"], "idtrack": c["idtrack"]}
        one = {r: g for r, g in genes.items() if len(C.split(g)) == 1}
        cohort = cohort_of.get((c["table"], c["row"]), "")
        tumours, rho = correlations(cohort, c["row"], set(one.values())) if cohort and one else (0, {})
        d = dict(task=c["task"], rule=c["rule"], table=c["table"], row=c["row"], cohort=cohort, tumours=tumours)
        for r in SIDES:
            d[f"gene_{r}"], d[f"rho_{r}"] = genes[r], rho.get(one.get(r, ""), "")
        out.append(d)
    return pd.DataFrame(out, columns=COLUMNS)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 1:
        sys.exit(__doc__)
    label = argv[0]
    try:
        cases = C.read_tsv(C.scores(label, TASK, "cases.tsv"))
    except pd.errors.EmptyDataError:  # `score` writes no column where the task has no case
        cases = pd.DataFrame(columns=["task"])
    cases = cases[cases["task"] == TASK]
    units = C.read_tsv(C.tables(TASK, "units.tsv.gz"), usecols=["table", "row", "judging_cohort"])
    df = rows_of(cases, units)
    C.write_tsv(df, C.scores(label, TASK, NAME))
    print(len(df), "cases")


if __name__ == "__main__":
    main()
