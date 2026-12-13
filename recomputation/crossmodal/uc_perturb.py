"""The tutorial's screen: perturbation targets (conditions with one target), perturbed cells, the targets the
vocabulary holds as written (exact), and per route the targets fed (one token): the stored tokens of the routes
without IDTrack; IDTrack's stored ids read through the model's own id table (gene id -> token) for idtrack routes.

Usage: python uc_perturb.py
Reads: the data root's `experiments/uc_models/derived/perturb/conditions.tsv`, `experiments/uc_models/derived/lists/
perturb__adamson__scgpt.{lines.tsv.gz,targets.txt.gz,idtable.tsv.gz}`, `experiments/uc_models/derived/routes/
perturb__adamson__scgpt.tsv.gz` and `experiments/uc_models/derived/answers/0.2.0/perturb__adamson__scgpt.tsv.gz`.
Writes: out/uc_perturb_mine.tsv (route, targets, targets_fed, padded, cells, cells_target_fed, cells_padded).
"""
import gzip, os, sys
import pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from xm_common import *

UC = ROOT + '/experiments/uc_models/derived'
cond = read(UC + '/perturb/conditions.tsv')
cond = cond[cond['targets'] != '']
cond['cells'] = cond['cells'].astype(int)
print('conditions', len(cond), 'multi-target', int(cond['targets'].str.contains(r'\+|;| ').sum()))
targets = sorted(set(cond['targets']))
cells = cond.groupby('targets')['cells'].sum()
lines = read(UC + '/lists/perturb__adamson__scgpt.lines.tsv.gz')
vocab = set(x.strip() for x in gzip.open(UC + '/lists/perturb__adamson__scgpt.targets.txt.gz', 'rt'))
idtab = dict(l.rstrip('\n').split('\t', 1) for l in gzip.open(UC + '/lists/perturb__adamson__scgpt.idtable.tsv.gz', 'rt') if l.strip())
line_of = {}
for l, s in zip(lines['line'], lines['symbol']):
    line_of.setdefault(s, int(l))
missing = [t for t in targets if t not in line_of]
print('targets', len(targets), 'not among the screen genes', missing)
r = read(UC + '/routes/perturb__adamson__scgpt.tsv.gz')
tok = {(int(l), ro): t for l, ro, t in zip(r['line'], r['route'], r['token'])}
a = read(UC + '/answers/0.2.0/perturb__adamson__scgpt.tsv.gz')
a = a[a['kind'] == 'symbol']
for (l, ro, mo, ids) in zip(a['line'], a['route'], a['mode'], a['ids']):
    tk = sorted({idtab.get(i.split('.')[0], '') for i in ids.split()} - {''})
    tk = [x for x in tk if x in vocab]
    tok[(int(l), f'{ro}:{mo}')] = ' '.join(tk)
routes = ['exact', 'updater', 'release_dated', 'release_latest', 'two_line', 'idtrack_inferred:given',
          'idtrack_inferred:undated', 'idtrack_recorded:given']
out = []
for ro in routes:
    fed = [t for t in targets if t in line_of and len(tok.get((line_of[t], ro), '').split()) == 1]
    out.append(dict(route=ro, targets=len(targets), targets_fed=len(fed),
                    padded=[t for t in targets if t not in fed],
                    cells=int(cells.sum()), cells_target_fed=int(cells[fed].sum())))
o = pd.DataFrame(out)
o['cells_padded'] = o['cells'] - o['cells_target_fed']
pd.set_option('display.width', 250, 'display.max_colwidth', 120)
print(o.to_string())
o.to_csv(OUTDIR + '/out/uc_perturb_mine.tsv', sep='\t', index=False)
