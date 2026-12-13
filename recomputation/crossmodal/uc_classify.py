"""The classifier on deposits: the stored per-cell labels scored against the deposits' truths (populations.tsv: the
population a library was sorted for, read as its lineage; authors.tsv: the authors' label read as lineages;
lineages.tsv: the model's labels as lineages), reading `cell`, level `lineage`; pooled per half, with a bootstrap over
deposits (2000 draws, the recomputation's seed); and the sealed half restricted to the deposits every compared route
scores.

Usage: python uc_classify.py
Reads: the data root's `experiments/uc_models/derived/labels/0.2.0/<unit>__<model>.tsv.gz`; the repository's
`src/idtrack_reproducibility/experiments/uc_models/{populations,authors,lineages}.tsv` and seen.tsv.
Writes: out/uc_classify_per_deposit.tsv (unit, model, fold, seen, route, cells, scored, right) and
out/uc_classify_pooled_mine.tsv (half, route, deposits, units, right, scored, share, low, high, minus_exact, mx_low,
mx_high).
"""
import glob, os, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from xm_common import *

UC = ROOT + '/experiments/uc_models/derived'
FX = REPO + '/src/idtrack_reproducibility/experiments/uc_models'
pops = read(FX + '/populations.tsv').set_index('unit')
auth = {(u, l): x for u, l, x in zip(*[read(FX + '/authors.tsv')[c] for c in ('unit', 'label', 'lineages')])}
lin = dict(zip(*[read(FX + '/lineages.tsv')[c] for c in ('label', 'lineage')]))
seen = seen_units('uc_models')
rows = []
for p in sorted(glob.glob(UC + '/labels/0.2.0/*.tsv.gz')):
    base = os.path.basename(p)[:-7]
    unit, model = base.rsplit('__', 1)
    d = read(p)
    if unit in pops.index:
        tl = [pops.loc[unit, 'lineage']] * len(d)
    else:
        tl = [auth[(unit, x)] if x else '' for x in d['label']]
    tl = np.array(tl)
    scored = tl != ''
    routes = [c for c in d.columns if c not in ('cell', 'label', 'over_clustering') and not c.endswith('|mv')
              and not c.startswith('control_')]
    if 'exact' not in routes:
        d['exact'] = ''
        routes = ['exact'] + routes
    for r in routes:
        lab = d[r].to_numpy()
        right = np.array([lin.get(x, '-') in t.split(';') for x, t in zip(lab, tl)])
        rows.append(dict(unit=unit, model=model, fold=fold_of(unit), seen=int(unit in seen), route=r,
                         cells=len(d), scored=int(scored.sum()), right=int((right & scored).sum())))
df = pd.DataFrame(rows)
df = df[df['scored'] > 0]
df.to_csv(OUTDIR + '/out/uc_classify_per_deposit.tsv', sep='\t', index=False)


def boot_ratio(k, n, draws=2000, seed=SEED):
    k, n = np.asarray(k, float), np.asarray(n, float)
    if len(k) < 2:
        return np.nan, np.nan
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(draws):
        i = rng.integers(0, len(k), len(k))
        out.append(k[i].sum() / n[i].sum())
    return float(np.quantile(out, .025)), float(np.quantile(out, .975))


def boot_mean(x, draws=2000, seed=SEED):
    x = np.asarray(x, float)
    if len(x) < 2:
        return np.nan, np.nan
    rng = np.random.default_rng(seed)
    out = [x[rng.integers(0, len(x), len(x))].mean() for _ in range(draws)]
    return float(np.quantile(out, .025)), float(np.quantile(out, .975))


out = []
for half in ('open', 'sealed', 'both'):
    if half == 'open':
        h = df[df['fold'] == 'open']
    elif half == 'sealed':
        h = df[(df['fold'] == 'sealed') & (df['seen'] == 0)]
    else:
        h = df[(df['fold'] == 'open') | ((df['fold'] == 'sealed') & (df['seen'] == 0))]
    ex = h[h['route'] == 'exact'].set_index('unit')
    common_units = None
    for r, g in h.groupby('route'):
        k, n = g['right'].sum(), g['scored'].sum()
        lo, hi = boot_ratio(g['right'], g['scored'])
        dx = [(rr / ss) - ex.loc[u, 'right'] / ex.loc[u, 'scored'] for u, rr, ss in zip(g['unit'], g['right'], g['scored'])]
        xl, xh = boot_mean(dx)
        out.append(dict(half=half, route=r, deposits=len(g), units=';'.join(sorted(g['unit'])), right=int(k),
                        scored=int(n), share=k / n, low=lo, high=hi, minus_exact=float(np.mean(dx)), mx_low=xl,
                        mx_high=xh))
o = pd.DataFrame(out)
o.to_csv(OUTDIR + '/out/uc_classify_pooled_mine.tsv', sep='\t', index=False)
pd.set_option('display.width', 250)
print(o[o['route'].isin(['exact', 'updater', 'release_stated', 'release_dated', 'release_latest',
                         'idtrack_inferred:given', 'idtrack_inferred:given_id'])].drop(columns=['units']).to_string())
# the sealed half restricted to the deposits every compared route scores
s = df[(df['fold'] == 'sealed') & (df['seen'] == 0)]
cmp_routes = ['exact', 'updater', 'release_stated', 'release_dated', 'release_latest', 'idtrack_inferred:given']
common = set.intersection(*[set(s.loc[s['route'] == r, 'unit']) for r in cmp_routes])
print('sealed deposits common to the compared routes', sorted(common))
for r in cmp_routes:
    g = s[(s['route'] == r) & s['unit'].isin(common)]
    print(r, g['right'].sum(), 'of', g['scored'].sum())
print(s[['unit', 'route', 'scored', 'right']][s['route'].isin(cmp_routes + ['idtrack_inferred:given_id'])].to_string())
