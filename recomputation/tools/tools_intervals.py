"""The intervals of the experiment `tools`' stated shares and margins by this script's own bootstrap over lineages,
with three seeds, to say what different seeds give, beside the stated interval; and whether each point estimate is
exact.

Usage: python tools_intervals.py   (in the group's output folder; run.py's step, after tools_recompute.py and
stated_values.py)

Reads, in the output folder (common.out_folder("tools")): out/tools_lines.parquet (tools_recompute.py) and
out/stated_values.tsv (stated_values.py); nothing of the data root or the repository.
Writes out/tools_intervals.tsv (one row per key: stated and recomputed estimate, the bounds over the seeds, units).
"""
import json
import numpy as np, pandas as pd

from common import out_folder

OUT = out_folder('tools') / 'out'
m = pd.read_parquet(OUT / 'tools_lines.parquet')
s = m[(m.task == 'a') & m.kept & (m.fold == 'sealed')]
st = pd.read_csv(OUT / 'stated_values.tsv', sep='\t').set_index('key')
w = s.assign(r=(s.verdict == 'right').astype(int)).pivot(index=['qid', 'unit'], columns='route', values='r').reset_index()
units, inv = np.unique(w.unit, return_inverse=True)
def per_unit(v):
    return np.bincount(inv, weights=v, minlength=len(units))
n = per_unit(np.ones(len(w)))
def ci(k, seed, reps):
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(units), size=(reps, len(units)))
    r = k[idx].sum(1) / n[idx].sum(1)
    return np.percentile(r, [2.5, 97.5])
keys = {'tools.idtrack_recorded_share': ('idtrack_recorded', None), 'tools.idtrack_recorded_share_listing': ('idtrack_recorded_listing', None),
        'tools.service_followed_share': ('rest_followed', None), 'tools.walk_share': ('walk', None), 'tools.converter_all_share': ('converter_all', None),
        'tools.service_once_share': ('rest_one', None), 'tools.converter_best_share': ('converter_best', None), 'tools.merged_share': ('geneslator', None),
        'table1.retired_ids.margin': ('idtrack_recorded', 'rest_followed'), 'tools.walk_margin': ('idtrack_recorded', 'walk'),
        'tools.converter_all_margin': ('idtrack_recorded', 'converter_all'), 'tools.converter_best_margin': ('idtrack_recorded', 'converter_best')}
rows = []
for key, (a, b) in keys.items():
    k = per_unit(w[a].to_numpy(float) - (w[b].to_numpy(float) if b else 0))
    est = k.sum() / n.sum()
    raw = json.loads(st.loc[key, 'raw'])
    c = {sd: ci(k, sd, 2000) for sd in (7919, 104729, 15485863)}
    lows = [v[0] for v in c.values()]; highs = [v[1] for v in c.values()]
    rows.append(dict(key=key, stated=raw[0], mine=est, exact=abs(raw[0] - est) < 1e-12, stated_low=raw[1], my_low_min=min(lows), my_low_max=max(lows),
                     stated_high=raw[2], my_high_min=min(highs), my_high_max=max(highs), units=len(units), stated_units=raw[3],
                     seed_spread=max(max(lows) - min(lows), max(highs) - min(highs)),
                     off=max(max(abs(raw[1] - np.array(lows))), max(abs(raw[2] - np.array(highs))))))
d = pd.DataFrame(rows)
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)
print(d.round(5).to_string(index=False))
d.to_csv(OUT / 'tools_intervals.tsv', sep='\t', index=False)
