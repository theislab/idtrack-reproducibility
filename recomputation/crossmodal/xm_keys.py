"""Compare the stated values of the crossmodal keys that read rates, paired differences, graph-only rows and withdrawn
identifiers with this recomputation (out/xm/<task>_*.tsv written by xm_task.py): for each key of the repository's
stated table, the same filter applied to the recomputed tables, and whether the numbers agree (counts and points within
1e-6; an interval's ends within max(0.003, 15% of the stated interval's width)).

Usage: python xm_keys.py   (after xm_task.py has run for the nine tasks)
Reads: out/xm/<task>_{rates,paired,graph_only,withdrawn}.tsv of the output folder; the stated values printed by the
repository's reader (`common.stated_values`: values/generated/values.json); the repository's
`results/paper/stated.tsv` (each key's file, filter, column and reduction).
Writes: out/xm_keys.tsv (key, stated, mine = the recomputed value, how, agrees).
"""
import json, os, sys, csv
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from xm_common import *

X = OUTDIR + '/out/xm'
vals = stated_values(Path(OUTDIR))
stated = [r for r in csv.DictReader(open(REPO + '/results/paper/stated.tsv'), delimiter='\t')
          if r['key'].startswith('crossmodal.')]
cache = {}


def tab(task, what):
    k = (task, what)
    if k not in cache:
        cache[k] = pd.read_csv(f'{X}/{task}_{what}.tsv', sep='\t', dtype={'table': str})
    return cache[k]


def match(df, where, skip=()):
    m = np.ones(len(df), bool)
    for c, v in where.items():
        if c in skip:
            continue
        if isinstance(v, list):
            m &= df[c].isin(v).to_numpy()
        elif isinstance(v, dict):
            m &= (df[c] != v['not']).to_numpy()
        else:
            m &= (df[c].astype(str) == str(v)).to_numpy()
    return df[m]


out = []
for r in stated:
    key, f = r['key'], r['file']
    w = json.loads(r['filter'])['where'] if r['filter'] else {}
    col = json.loads(r['column']) if r['column'].startswith('[') else r['column']
    v = vals.get(key, {})
    raw = v.get('raw')
    mine, how = None, ''
    try:
        if '/rates' in f and 'units' not in w:
            t = tab(w['task'], 'rates')
            route = w['route']
            if isinstance(route, list):
                cc = 'another_only' if col == 'another' else col
                vs = [int(match(t, {**w, 'route': x}, skip=('per', 'task'))[cc].iloc[0]) for x in route]
                mine = [min(vs), max(vs)] if r['reduce'] == 'range' else vs
            elif isinstance(col, list):  # none share with interval and both halves
                s = match(t, w, skip=('per', 'task')).iloc[0]
                b = match(t, {**w, 'half': 'both'}, skip=('per', 'task')).iloc[0]
                mine = [s['none'] / s['units'], s.get('none_low'), s.get('none_high'), s['judged_units'], s['none'],
                        s['units'], b['none'], b['units']]
            else:
                rows = match(t, w, skip=('per', 'task'))
                cc = 'another_only' if col == 'another' else col
                mine = int(rows[cc].sum()) if len(w.get('table', '')) and not isinstance(w['table'], list) else None
                if isinstance(w.get('table'), list):
                    rows = match(t, w, skip=('per', 'task'))
                    mine = rows['right'].sum() / rows['units'].sum()
            how = 'recomputed verdicts from units+routes+answers, counted'
        elif '/paired' in f:
            t = tab(w['task'], 'paired')
            s = match(t, w, skip=('task',)).iloc[0]
            stem = col[0].replace('_diff', '')
            mine = [s[stem + '_diff'], s[stem + '_low'], s[stem + '_high'], s['judged_units']]
            how = 'recomputed verdicts; paired difference; a bootstrap over units (1000, seed 777013)'
        elif 'graph_only_summary' in f:
            t = tab(w['task'], 'graph_only')
            s = match(t, w, skip=('task',)).iloc[0]
            b = match(t, {**w, 'half': 'both'}, skip=('task',)).iloc[0]
            if isinstance(col, list) and col[0] == 'right_share':
                mine = [s['right'] / s['judged'] if s['judged'] else None, s['right_low'], s['right_high'],
                        s['judged_units'], s['right'], s['judged'], b['right'], b['judged']]
            elif isinstance(col, list) and col[0] == 'rows_share':
                mine = [s['rows'] / s['table_rows'], s['rows_low'], s['rows_high'], s['table_units'], s['rows'],
                        s['table_rows'], b['rows'], b['table_rows']]
            else:
                mine = int(s[col])
            how = 'recomputed verdicts; rows the call answers and the coalesced route does not; a bootstrap'
        elif 'withdrawn' in f:
            t = tab(w['task'], 'withdrawn')
            s = match(t, {'half': w['half'], 'id_status': w['id_status']}).iloc[0]
            mine = int(s['rows']) if col == 'units' else int(s['right'])
            how = 'recomputed verdicts; id_status from units; rows (all, answered or not) / right'
    except Exception as e:  # noqa
        how = f'not recomputed here ({type(e).__name__}: {e})'
    out.append(dict(key=key, stated=json.dumps(raw), mine=json.dumps(mine, default=float), how=how))
o = pd.DataFrame(out)
o.to_csv(OUTDIR + '/out/xm_keys.tsv', sep='\t', index=False)
pd.set_option('display.width', 300, 'display.max_colwidth', 130)
print(o[['key', 'stated', 'mine']].to_string())


def agree(s, m):
    """counts and points exactly (1e-9); an interval's ends (positions 1, 2 of a list) within the tolerance TOL."""
    s, m = json.loads(s), json.loads(m)
    if m is None:
        return 'not recomputed'
    if not isinstance(s, list):
        s, m = [s], m if isinstance(m, list) else [m]
    ok, note = True, []
    for i, (a, b) in enumerate(zip(s, m)):
        if a is None and (b is None or (isinstance(b, float) and np.isnan(b))):
            continue
        if a is None or b is None:
            ok = False; note.append(f'{i}:{a}!={b}'); continue
        tol = max(0.003, 0.15 * abs(float(s[2]) - float(s[1]))) if (len(s) >= 3 and i in (1, 2) and s[1] is not None and s[2] is not None) else 1e-6
        if abs(float(a) - float(b)) > tol:
            ok = False; note.append(f'{i}:{a}!={b}')
    return 'yes' if ok else 'no ' + ';'.join(note)


TOL = 0.006
o['agrees'] = [agree(s, m) for s, m in zip(o['stated'], o['mine'])]
o.to_csv(OUTDIR + '/out/xm_keys.tsv', sep='\t', index=False)
print(o['agrees'].str[:3].value_counts())
print(o[o['agrees'] != 'yes'][['key', 'stated', 'mine', 'agrees']].to_string())
