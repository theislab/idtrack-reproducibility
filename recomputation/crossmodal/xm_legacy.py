"""The legacy task's judge by the data, from the document's words: in the row's judging cohort, one gene answered is right
when it is the data's best row, another when its correlation is under 0.3 (not among the genes of correlation at least
0.3), indeterminate between, unjudged when the gene is not expressed there; several genes a tie when the best row is
among them, else another (unjudged when none is expressed); no gene none.

Usage: imported by xm_task.py for the task legacy (`legacy_classes(units)` returns the verdict function).
Reads: the data root's `experiments/crossmodal/tables/legacy/truth_<cohort>.tsv.gz` (compatible genes, best gene) and
`experiments/crossmodal/tables/legacy/expressed_<cohort>.txt` for the cohorts ACC, TGCT, KIRC, LUAD, COAD.
Writes nothing (prints a line for each row whose best gene differs from the units' truth).
"""
import gzip
from xm_common import *

COHORTS = ('ACC', 'TGCT', 'KIRC', 'LUAD', 'COAD')


def legacy_classes(units):
    judged = dict(zip(units['row'], units['judging_cohort']))
    best = dict(zip(units['row'], units['truth']))
    status = dict(zip(units['row'], units['truth_status']))
    comp, expr = {}, {}
    for c in COHORTS:
        with gzip.open(f'{XM}/tables/legacy/truth_{c}.tsv.gz', 'rt') as fh:
            head = fh.readline().rstrip('\n').split('\t')
            ir, ic, ib = head.index('row'), head.index('compatible'), head.index('best')
            for line in fh:
                f = line.rstrip('\n').split('\t')
                if judged.get(f[ir]) == c:
                    comp[f[ir]] = frozenset(x for x in f[ic].split('|') if x)
                    if f[ib] != best.get(f[ir]):
                        print('best differs from units', f[ir], f[ib], best.get(f[ir]))
        with open(f'{XM}/tables/legacy/expressed_{c}.txt') as fh:
            expr[c] = {x.strip() for x in fh if x.strip()}

    def judge(table, row, ans):
        if status.get(row) != 'decided':
            return 'undecided'
        if not ans:
            return 'none'
        b = best[row]
        e = expr[judged[row]]
        if len(ans) == 1:
            g = next(iter(ans))
            if g == b:
                return 'right'
            if g not in e:
                return 'unjudged'
            return 'indeterminate' if g in comp.get(row, ()) else 'another'
        if b in ans:
            return 'tie'
        if not (ans & e):
            return 'unjudged'
        return 'another'
    return judge
