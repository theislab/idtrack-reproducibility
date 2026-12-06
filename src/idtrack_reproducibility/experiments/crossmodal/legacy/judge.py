"""The classes of the legacy task's answers, judged by the data (docs/experiments/crossmodal.md, `legacy`).

Called by `score` with the units and the lines (one per unit and route), every answer already cut to the task's
target genes, the harmonized matrix's (`routes.target_genes`: what can be joined at all), IDTrack's as every other
route's; the cut answer is the line's answer that every later table reads. For a unit whose truth decides, in its
judging cohort: one gene answered is `right` when it is the data's best row, `unjudged` when the gene is not expressed
there, `indeterminate` when its correlation with the row is at least `units.CONTRADICTED`, else `another`; several
genes are a `tie` when the best row is among them, `unjudged` when none is expressed, else `another`; no gene is
`none`. A unit whose truth does not decide is `undecided`.
"""
import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.legacy import fetch as F

TASK = "legacy"


def _cohort_tables(units):
    """Per cohort, the compatible genes of the rows it judges (kept as `|`-bounded text, read by membership) and its
    expressed genes."""
    judged = dict(zip(units["row"], units["judging_cohort"]))
    comp, expr = {}, {}
    for c in F.COHORTS:
        t = C.read_tsv(C.tables(TASK, f"truth_{c}.tsv.gz"), usecols=["row", "compatible"])
        comp.update({r: f"|{x}|" for r, x in zip(t["row"], t["compatible"]) if judged.get(r) == c})
        with open(C.tables(TASK, f"expressed_{c}.txt")) as fh:
            expr[c] = {x.strip() for x in fh if x.strip()}
    return comp, expr


class _Text:
    """Membership in a `|`-bounded list of gene ids."""

    def __init__(self, text):
        self.text = text

    def __contains__(self, g):
        return f"|{g}|" in self.text


def classify(answer, best, compatible, expressed):
    if not answer:
        return "none"
    if len(answer) == 1:
        g = next(iter(answer))
        if g == best:
            return "right"
        if g not in expressed:
            return "unjudged"
        return "indeterminate" if g in compatible else "another"
    if best in answer:
        return "tie"
    if not (answer & expressed):
        return "unjudged"
    return "another"


def verdicts(units, lines):
    comp, expr = _cohort_tables(units)
    u = units.set_index(["table", "row"])
    out = []
    for table, row, ans in zip(lines["table"], lines["row"], lines["answer"]):
        x = u.loc[(table, row)]
        if x["truth_status"] != "decided":
            out.append("undecided")
            continue
        c = x["judging_cohort"]
        out.append(classify(C.split(ans), x["truth"], _Text(comp.get(row, "||")), expr[c]))
    return pd.Series(out, index=lines.index)
