"""The largest share of a table's judged rows that a join by name loses, on both halves (seen left out), over every
table; and the same over the rows that carry a name (a table whose rows carry no name cannot be joined by name).
Reads the stored per-line verdicts (shown identical to xm_task.py's own, line for line) and the units' name column.

Usage: python xm_namelost.py
Reads: the data root's `experiments/crossmodal/tables/<task>/units.tsv.gz` and `experiments/crossmodal/scores/0.2.0/
<task>/lines.tsv.gz` of the nine tasks; the repository's seen.tsv.
Writes: out/xm_namelost.tsv (task, table, route, units, none, named, none_named, share, share_named, named_frac).
"""
import os, sys
import pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from xm_common import *
seen = seen_units('crossmodal')
JUD = set(JUDGED)
rows = []
for task in ('legacy', 'mutations', 'arrays', 'guides', 'chromatin', 'proteomes', 'network', 'pqtl', 'antibodies'):
    u = read(f'{XM}/tables/{task}/units.tsv.gz', usecols=['table', 'row', 'name'])
    l = read(f'{XM}/scores/0.2.0/{task}/lines.tsv.gz', usecols=['table', 'row', 'unit', 'fold', 'route', 'class'])
    l = l[l['route'].isin(['symbol_exact', 'name_exact', 'label_exact']) & l['class'].isin(JUD)]
    l = l[(l['fold'] == 'open') | ((l['fold'] == 'sealed') & ~l['unit'].isin(seen))]
    l = l.merge(u, on=['table', 'row'])
    for (t, r), g in l.groupby(['table', 'route']):
        named = g[g['name'] != '']
        rows.append(dict(task=task, table=t, route=r, units=len(g), none=int((g['class'] == 'none').sum()),
                         named=len(named), none_named=int((named['class'] == 'none').sum())))
o = pd.DataFrame(rows)
o['share'] = o['none'] / o['units']
o['share_named'] = o['none_named'] / o['named'].where(o['named'] > 0)
o['named_frac'] = o['named'] / o['units']
pd.set_option('display.width', 250, 'display.max_colwidth', 60)
print(o.sort_values('share', ascending=False).head(6).to_string())
print(o[o['named_frac'] > 0.9].sort_values('share_named', ascending=False).head(12).to_string())
o.to_csv(OUTDIR + '/out/xm_namelost.tsv', sep='\t', index=False)
