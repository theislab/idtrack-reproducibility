"""Recompute one crossmodal task from its stored inputs by code of its own: every route's verdict on every row, the
rates per table and half, the paired differences of IDTrack's readings against the compared routes on the sealed half,
the rows only IDTrack's default call answers, and the withdrawn identifiers; and compare the verdicts line by line with
the experiment's stored lines.

Usage: python xm_task.py <task>   (task: legacy, mutations, arrays, guides, chromatin, proteomes, network, pqtl,
antibodies)
Reads: the data root's `experiments/crossmodal/tables/<task>/units.tsv.gz` (units, folds, truths),
`experiments/crossmodal/routes/<task>.tsv.gz` (the routes' answers), `experiments/crossmodal/answers/0.2.0/
<task>__<organism>.tsv.gz` (IDTrack's stored answers), `experiments/crossmodal/scores/0.2.0/<task>/lines.tsv.gz` (the
stored verdicts, for the comparison), the target genes (see xm_common.py) and, for legacy, the tables read by
xm_legacy.py; the repository's `src/idtrack_reproducibility/experiments/crossmodal/design.tsv` (roles and orders of the
routes) and `src/idtrack_reproducibility/experiments/seen.tsv`.
Writes: out/xm/<task>_{rates,paired,graph_only,compare,checks,withdrawn}.tsv in the output folder, and for network
also out/xm/network_myclasses.tsv.gz (every protein's verdict and answered flag per route, read by xm_edges.py).
"""
import sys, os, time
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from xm_common import *

task = sys.argv[1]
OUT = OUTDIR + '/out/xm'
os.makedirs(OUT, exist_ok=True)
t0 = time.time()

design = pd.read_csv(REPO + '/src/idtrack_reproducibility/experiments/crossmodal/design.tsv', sep='\t', comment='#',
                     dtype=str, keep_default_na=False)
design = design[design['task'] == task]
roles = dict(zip(design['route'], design['role']))
orders = {r: o.split('>') for r, o in zip(design['route'], design['order']) if o}

units = read(f'{XM}/tables/{task}/units.tsv.gz')
units['myfold'] = [fold_of(u) for u in units['unit']]
fold_mismatch = int((units['myfold'] != units['fold']).sum())
organisms = sorted(set(units['organism']))
tg = targets(task, organisms)
org_of = dict(zip(zip(units['table'], units['row']), units['organism']))

routes = read(f'{XM}/routes/{task}.tsv.gz')
want_routes = [r for r, ro in roles.items() if ro not in ('idtrack', 'idtrack_dated', 'idtrack_recorded', 'idtrack_extra')]
routes = routes[routes['route'].isin(want_routes)]
routes['cut'] = [join(split(a) & tg[org_of.get((t, r), organisms[0])]) if (t, r) in org_of else ''
                 for a, t, r in zip(routes['answer'], routes['table'], routes['row'])]
wide = routes.pivot_table(index=['table', 'row'], columns='route', values='cut', aggfunc='first')
# the coalesced routes rebuilt from their sources, in the design's order
coal_check = {}
for r, srcs in orders.items():
    mine = []
    for vals in zip(*[wide[s].fillna('') for s in srcs]):
        mine.append(next((v for v in vals if v), ''))
    mine = pd.Series(mine, index=wide.index)
    coal_check[r] = int((mine != wide[r].fillna('')).sum())
    wide[r + '__mine'] = mine

# IDTrack's answers: first member in order whose cut `best` names a gene, else the first member
frames = []
for o in organisms:
    p = f'{XM}/answers/0.2.0/{task}__{o}.tsv.gz'
    if os.path.exists(p):
        a = read(p, usecols=['task', 'table', 'row', 'reading', 'member', 'best', 'read_release'])
        a = a[a['task'] == task]
        a['cut'] = [join(split(b) & tg[o]) for b in a['best']]
        frames.append(a)
ans = pd.concat(frames, ignore_index=True)
ans['mi'] = pd.to_numeric(ans['member'], errors='coerce').fillna(0).astype(int)
ans['has'] = ans['cut'] != ''
ans = ans.sort_values(['table', 'row', 'reading', 'has', 'mi'], ascending=[True, True, True, False, True])
ans = ans.drop_duplicates(['table', 'row', 'reading'])
idt = ans.pivot_table(index=['table', 'row'], columns='reading', values='cut', aggfunc='first')
readings = [c for c in idt.columns]
for c in readings:
    wide[c] = idt[c]
wide = wide.reset_index()
lines = units[['table', 'row', 'unit', 'fold', 'cluster', 'organism', 'truth', 'truth_status', 'id_status'] +
              (['judging_cohort'] if task == 'legacy' else [])].merge(wide, on=['table', 'row'], how='inner')
print(task, 'units', len(units), 'lines', len(lines), 'fold mismatches', fold_mismatch, 'coalesced mismatches',
      coal_check, 'readings', readings, flush=True)

# the verdicts
if task == 'legacy':
    from xm_legacy import legacy_classes
    judge = legacy_classes(units)
else:
    judge = None
myroutes = [r for r in list(roles) if r in lines.columns] + [r + '__mine' for r in orders]
cls = {}
for r in myroutes:
    ans_ = lines[r].fillna('')
    if judge is None:
        c = [verdict(split(a), split(t), s) for a, t, s in zip(ans_, lines['truth'], lines['truth_status'])]
    else:
        c = [judge(tb, rw, split(a)) for tb, rw, a in zip(lines['table'], lines['row'], ans_)]
    lines['c:' + r] = c
    lines['x:' + r] = [expected_right(cc, split(a), split(t)) for cc, a, t in zip(c, ans_, lines['truth'])]
print('verdicts done', round(time.time() - t0), flush=True)

# compare with the stored per-line verdicts
stored = read(f'{XM}/scores/0.2.0/{task}/lines.tsv.gz', usecols=['table', 'row', 'route', 'class', 'answer', 'fold',
                                                                     'unit'])
cmp_rows = []
for r in [x for x in roles if x in lines.columns]:
    s = stored[stored['route'] == r][['table', 'row', 'class', 'answer']]
    m = lines[['table', 'row', 'c:' + r, r]].merge(s, on=['table', 'row'], how='outer', indicator=True)
    both = m[m['_merge'] == 'both']
    cmp_rows.append(dict(task=task, route=r, mine=int((m['_merge'] != 'right_only').sum()),
                         stored=int((m['_merge'] != 'left_only').sum()),
                         class_diff=int((both['c:' + r] != both['class']).sum()),
                         answer_diff=int((both[r].fillna('') != both['answer']).sum())))
pd.DataFrame(cmp_rows).to_csv(f'{OUT}/{task}_compare.tsv', sep='\t', index=False)
st_units = stored.drop_duplicates('unit')
pd.DataFrame([dict(task=task, fold_mismatch_units=fold_mismatch,
                   stored_fold_mismatch=int((st_units['fold'] != [fold_of(u) for u in st_units['unit']]).sum()),
                   **{f'coalesced_mismatch:{k}': v for k, v in coal_check.items()})]).to_csv(
    f'{OUT}/{task}_checks.tsv', sep='\t', index=False)
print(pd.DataFrame(cmp_rows).to_string(), flush=True)

H = halves(lines)
tables = ['all'] + sorted(set(lines['table']))


def sub_of(tb, h):
    m = H[h] if tb == 'all' else (H[h] & (lines['table'] == tb))
    return lines[m]


# rates
rr = []
for tb in tables:
    for h in ('open', 'sealed', 'both'):
        s = sub_of(tb, h)
        for r in myroutes:
            c = s['c:' + r]
            j = c.isin(JUDGED)
            n = int(j.sum())
            d = dict(task=task, table=tb, half=h, route=r, units=n, undecided=int((c == 'undecided').sum()),
                     right=int((c == 'right').sum()), tie=int((c == 'tie').sum()),
                     another=int(c.isin(('another', 'answered_none')).sum()), another_only=int((c == 'another').sum()), answered_none=int((c == 'answered_none').sum()), none=int((c == 'none').sum()),
                     rightly_none=int((c == 'rightly_none').sum()), indeterminate=int((c == 'indeterminate').sum()),
                     unjudged=int((c == 'unjudged').sum()), right_expected=float(s.loc[j, 'x:' + r].sum()),
                     judged_units=int(s.loc[j, 'unit'].nunique()))
            if tb == 'all' and h == 'sealed' and r in ('idtrack',) and task == 'proteomes':
                d['none_low'], d['none_high'] = boot_share(s.loc[j, 'unit'], (c[j] == 'none').astype(float))
            rr.append(d)
pd.DataFrame(rr).to_csv(f'{OUT}/{task}_rates.tsv', sep='\t', index=False)
print('rates done', round(time.time() - t0), flush=True)

# paired differences on the sealed half (and both): every IDTrack reading against every compared route
idts = [r for r, ro in roles.items() if ro in ('idtrack', 'idtrack_dated') and r in lines.columns]
others = [r for r, ro in roles.items() if ro in ('coalesced', 'coalesced_other', 'usual', 'usual_fair', 'own_key')
          and r in lines.columns]
pp = []
for tb in tables:
    for h in ('sealed',):
        s = sub_of(tb, h)
        for a in idts:
            for b in others:
                x = s[s['c:' + a].isin(JUDGED) & s['c:' + b].isin(JUDGED)]
                if x.empty:
                    continue
                n = len(x)
                d = dict(task=task, table=tb, half=h, idtrack=a, other=b, units=n,
                         judged_units=int(x['unit'].nunique()))
                for name, ka in (('right', ('right',)), ('another', ('another', 'answered_none')), ('none', ('none',))):
                    ia = x['c:' + a].isin(ka).astype(float)
                    ib = x['c:' + b].isin(ka).astype(float)
                    d[name + '_diff'] = (ia.sum() - ib.sum()) / n
                    d[name + '_low'], d[name + '_high'] = boot_diff(x['unit'], ia, ib)
                d['right_expected_diff'] = (x['x:' + a].sum() - x['x:' + b].sum()) / n
                pp.append(d)
pd.DataFrame(pp).to_csv(f'{OUT}/{task}_paired.tsv', sep='\t', index=False)
print('paired done', round(time.time() - t0), flush=True)

# the rows only IDTrack's default call answers (the coalesced route answers nothing), and the reverse
co = [r for r, ro in roles.items() if ro == 'coalesced']
gg = []
if 'idtrack' in lines.columns and co:
    co = co[0]
    for h in ('open', 'sealed', 'both'):
        for tb in tables:
            s = sub_of(tb, h)
            for which, m in (('only_idtrack', (s['idtrack'].fillna('') != '') & (s[co].fillna('') == '')),
                             ('only_coalesced', (s['idtrack'].fillna('') == '') & (s[co].fillna('') != ''))):
                x = s[m]
                c = x['c:idtrack'] if which == 'only_idtrack' else x['c:' + co]
                j = c.isin(JUDGED)
                d = dict(task=task, table=tb, half=h, which=which, rows=len(x), judged=int(j.sum()),
                         right=int((c == 'right').sum()), tie=int((c == 'tie').sum()),
                         another=int(c.isin(('another', 'answered_none')).sum()),
                         indeterminate=int((c == 'indeterminate').sum()), undecided=int((c == 'undecided').sum()),
                         judged_units=int(x.loc[j, 'unit'].nunique()), table_rows=len(s),
                         table_units=int(s['unit'].nunique()))
                if h == 'sealed' and tb == 'all':
                    d['right_low'], d['right_high'] = (boot_share(x.loc[j, 'unit'], (c[j] == 'right').astype(float))
                                                       if j.any() else (np.nan, np.nan))
                    d['rows_low'], d['rows_high'] = boot_share(s['unit'], m.astype(float))
                gg.append(d)
pd.DataFrame(gg).to_csv(f'{OUT}/{task}_graph_only.tsv', sep='\t', index=False)

# withdrawn identifiers answered by the call
ww = []
for h in ('open', 'sealed', 'both'):
    s = sub_of('all', h)
    for st in sorted(set(s['id_status'])):
        x = s[(s['id_status'] == st)]
        if 'idtrack' in x:
            ans_ = x['idtrack'].fillna('') != ''
            ww.append(dict(task=task, half=h, id_status=st, rows=len(x), answered=int(ans_.sum()),
                           answered_judged=int((ans_ & x['c:idtrack'].isin(JUDGED)).sum()),
                           right=int((x['c:idtrack'] == 'right').sum()),
                           right_among_answered=int((ans_ & (x['c:idtrack'] == 'right')).sum())))
pd.DataFrame(ww).to_csv(f'{OUT}/{task}_withdrawn.tsv', sep='\t', index=False)
if task in ('network',):
    for r in ('idtrack', 'id_target', 'alias_gene', 'coalesced', 'coalesced_alias_first'):
        lines['a:' + r] = (lines[r].fillna('') != '').astype(int)
    lines[['table', 'row', 'unit', 'fold', 'truth_status'] + [c for c in lines.columns if c.startswith('c:') or c.startswith('a:')]].to_csv(
        f'{OUT}/{task}_myclasses.tsv.gz', sep='\t', index=False)
print('done', round(time.time() - t0), flush=True)
