"""The fine-tuning arms: (1) from each run's stored predictions (test.npz), the per-condition pearson_de (Pearson
between the condition's mean predicted and mean true expression of its 20 scored genes) against the stored
per-condition table; (2) the endpoint from the per-condition table: per seed each arm's mean over the test conditions
whose target exact matching pads, the paired difference, the mean over seeds with a t interval, and over conditions a
bootstrap of targets (10,000 draws, the recomputation's seed).

Usage: python uc_finetune.py
Reads: the data root's `experiments/uc_models/derived/tables/0.2.0/finetune_conditions.tsv` and
`experiments/uc_models/derived/finetune/0.2.0/runs/{exact,read}_s{1,2,3}/test.npz`.
Writes: out/uc_finetune_mine.tsv (metric, set, conditions, targets, exact, read, mean_of_seeds, t_low, t_high, pooled,
boot_low, boot_high, read_lower, per_seed); prints the largest difference of pearson_de from the stored table.
"""
import os, sys
import numpy as np
import pandas as pd
from scipy import stats
sys.path.insert(0, os.path.dirname(__file__))
from xm_common import *

UC = ROOT + '/experiments/uc_models/derived'
c = read(UC + '/tables/0.2.0/finetune_conditions.tsv')
for col in ('pearson_de_delta', 'pearson_delta', 'pearson_de', 'pearson'):
    c[col] = c[col].astype(float)
c['seed'] = c['seed'].astype(int)
# (1) per-condition pearson_de from the stored predictions
mx = 0.0
for arm in ('exact', 'read'):
    for seed in (1, 2, 3):
        z = np.load(f'{UC}/finetune/0.2.0/runs/{arm}_s{seed}/test.npz')
        pc = z['pert_cat']
        sub = c[(c['arm'] == arm) & (c['seed'] == seed)].set_index('condition')
        for cond in sub.index:
            m = pc == cond
            p, t = z['pred_de'][m].mean(0), z['truth_de'][m].mean(0)
            r = np.corrcoef(p, t)[0, 1]
            mx = max(mx, abs(r - sub.loc[cond, 'pearson_de']))
        print(arm, seed, 'conditions', len(sub), 'cells', int(np.isin(pc, sub.index).sum()), 'of', len(pc), flush=True)
print('largest |pearson_de recomputed - stored| over conditions:', mx)
# (2) the endpoint
pe = c[c['padded_exact'] == 'yes']
rows = []
for metric in ('pearson_de_delta', 'pearson_delta'):
    for setname, s in (('padded_exact', pe), ('all', c)):
        w = s.pivot_table(index=['seed', 'condition', 'target'], columns='arm', values=metric).reset_index()
        w['d'] = w['read'] - w['exact']
        per_seed = w.groupby('seed').agg(exact=('exact', 'mean'), read=('read', 'mean'), d=('d', 'mean'), n=('d', 'size'))
        ds = per_seed['d'].to_numpy()
        m = ds.mean()
        h = stats.t.ppf(0.975, len(ds) - 1) * ds.std(ddof=1) / np.sqrt(len(ds))
        tg = w.groupby('target')['d'].apply(list)
        rng = np.random.default_rng(SEED)
        keys = list(tg.index)
        bs = []
        for _ in range(10000):
            pick = rng.integers(0, len(keys), len(keys))
            vals = [v for i in pick for v in tg.iloc[i]]
            bs.append(np.mean(vals))
        rows.append(dict(metric=metric, set=setname, conditions=len(w), targets=len(keys),
                         exact=per_seed['exact'].mean(), read=per_seed['read'].mean(), mean_of_seeds=m,
                         t_low=m - h, t_high=m + h, pooled=w['d'].mean(), boot_low=np.quantile(bs, .025),
                         boot_high=np.quantile(bs, .975), read_lower=int((w['d'] < 0).sum()),
                         per_seed=';'.join(f'{x:.4f}' for x in ds)))
o = pd.DataFrame(rows)
pd.set_option('display.width', 250)
print(o.to_string())
o.to_csv(OUTDIR + '/out/uc_finetune_mine.tsv', sep='\t', index=False)
