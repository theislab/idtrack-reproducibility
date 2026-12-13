"""The classifier's registry against the portal's pinned names.

Per model (npz: features, coef): features absent as strings from the pin's names, their share of the summed absolute
coefficients, the clone-named ones; per route the absent features reached as exactly one name of the pin: the stored
tokens of the routes without IDTrack (derived/routes), and IDTrack's stored ids (derived/answers/0.2.0) mapped to names
by the pin's own id->name table (this script's mapping, not the experiment's). Pooled over the human models of each
half, with a bootstrap over models (2000 draws, the recomputation's seed), and IDTrack's route against the others on the
same models; the per-model counts are compared with the stored per-model tables.

Usage: python uc_portal.py
Reads: the data root's `experiments/vocabularies/raw/cxg_pin_7.0_{hs,mm}/genes_<organism>.csv.gz` (the pin),
`experiments/uc_models/derived/models/models.tsv` and `<model>.npz`, `experiments/uc_models/derived/routes/
portal__<model>.tsv.gz`, `experiments/uc_models/derived/answers/0.2.0/portal__<model>.tsv.gz`; the repository's
`results/experiments/uc_models/derived/tables/0.2.0/portal_models.tsv`, `results/experiments/sealed/uc_models/derived/
tables/0.2.0/portal_models_sealed.tsv` and seen.tsv.
Writes: out/uc_portal_models_mine.tsv (one row per model), out/uc_portal_tokens_mine.tsv.gz (per absent feature the
token of three routes) and out/uc_portal_pooled_mine.tsv (per half and route: reached share and interval; IDTrack minus
each compared route with models ahead, behind, level).
"""
import csv, gzip, os, re, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from xm_common import *

UC = ROOT + '/experiments/uc_models/derived'
V = ROOT + '/experiments/vocabularies'
CLONE = [re.compile(r'^[A-Z]{1,2}\d{5,6}\.\d+$'),
         re.compile(r'^(RP\d+|CT[ABCD]|CTC|CTD|XX|LL\d+NC\d+|GS1|KB|AC\d+|RP\d+)-[0-9A-Z.]+$')]
pins = {}
for org in ('homo_sapiens', 'mus_musculus'):
    tag = 'hs' if org == 'homo_sapiens' else 'mm'
    idn = {}
    with gzip.open(f'{V}/raw/cxg_pin_7.0_{tag}/genes_{org}.csv.gz', 'rt') as fh:
        for row in csv.reader(fh):
            if row and row[0].startswith('ENS'):
                idn[row[0].split('.')[0]] = row[1]
    pins[org] = idn
models = read(UC + '/models/models.tsv')
seen = seen_units('uc_models')
ROUTES = ['updater', 'release_dated', 'release_union', 'release_latest', 'release_off', 'two_line']
IDR = ['idtrack_recorded:given', 'idtrack_inferred:given', 'idtrack_inferred:undated', 'idtrack_inferred:self']
rows, feats_rows = [], []
for m, org in zip(models['model'], models['organism']):
    if org not in pins:
        continue
    names = set(pins[org].values())
    z = np.load(f'{UC}/models/{m}.npz', allow_pickle=False)
    feats = [str(f) for f in z['features']]
    w = np.abs(z['coef']).sum(axis=0)
    absent = np.array([f not in names for f in feats])
    r = read(f'{UC}/routes/portal__{m}.tsv.gz')
    tok = {(int(l), ro): t for l, ro, t in zip(r['line'], r['route'], r['token'])}
    a = read(f'{UC}/answers/0.2.0/portal__{m}.tsv.gz')
    a = a[a['kind'] == 'symbol']
    idt = {}
    for l, ro, mo, ids in zip(a['line'], a['route'], a['mode'], a['ids']):
        nm = sorted({pins[org].get(i.split('.')[0], '') for i in ids.split()} - {''})
        nm = [x for x in nm if x in names]
        idt[(int(l), f'{ro}:{mo}')] = ' '.join(nm)
    d = dict(model=m, organism=org, fold=fold_of(m), seen=int(m in seen), features=len(feats),
             absent=int(absent.sum()), absent_weight_share=float(w[absent].sum() / w.sum()),
             absent_clone=int(sum(any(c.match(f) for c in CLONE) for f, ab in zip(feats, absent) if ab)))
    for ro in ROUTES + IDR:
        n = 0
        for i in np.flatnonzero(absent):
            t = tok.get((i, ro), '') if ro in ROUTES else idt.get((i, ro), '')
            ok = bool(t) and len(t.split()) == 1
            n += ok
            if m != '' and ro in ('release_latest', 'idtrack_inferred:given', 'release_dated'):
                feats_rows.append((m, feats[i], ro, t))
        d['reached_' + ro] = n
    rows.append(d)
df = pd.DataFrame(rows)
df.to_csv(OUTDIR + '/out/uc_portal_models_mine.tsv', sep='\t', index=False)
ft = pd.DataFrame(feats_rows, columns=['model', 'feature', 'route', 'token'])
ft.to_csv(OUTDIR + '/out/uc_portal_tokens_mine.tsv.gz', sep='\t', index=False)

# compare with the stored per-model table (published + sealed twin)
T = REPO + '/results/experiments'
st = pd.concat([read(T + '/uc_models/derived/tables/0.2.0/portal_models.tsv'),
                read(T + '/sealed/uc_models/derived/tables/0.2.0/portal_models_sealed.tsv')])
st = st.drop_duplicates('model', keep='last').set_index('model')
bad = []
for _, x in df.iterrows():
    s = st.loc[x['model']]
    for c in ['features', 'absent'] + ['reached_' + r for r in ROUTES + IDR]:
        if str(s[c]) != '' and int(float(s[c])) != int(x[c]):
            bad.append((x['model'], c, s[c], x[c]))
    if abs(float(s['absent_weight_share']) - x['absent_weight_share']) > 6e-6:
        bad.append((x['model'], 'absent_weight_share', s['absent_weight_share'], x['absent_weight_share']))
    if int(s['absent_clone']) != x['absent_clone']:
        bad.append((x['model'], 'absent_clone', s['absent_clone'], x['absent_clone']))
    if s['fold'] != x['fold']:
        bad.append((x['model'], 'fold', s['fold'], x['fold']))
print('per-model differences:', len(bad))
for b in bad[:60]:
    print(b)

hs = df[df['organism'] == 'homo_sapiens']
print('human models', len(hs), 'median absent weight share', hs['absent_weight_share'].median(), 'max',
      hs['absent_weight_share'].max())
print(df[df['model'] == 'Immune_All_Low'][['features', 'absent', 'absent_weight_share', 'absent_clone']])
out = []
rng = np.random.default_rng(SEED)
for half in ('open', 'sealed', 'both'):
    h = hs[(hs['fold'] == 'open')] if half == 'open' else (
        hs[(hs['fold'] == 'sealed') & (hs['seen'] == 0)] if half == 'sealed' else
        hs[(hs['fold'] == 'open') | ((hs['fold'] == 'sealed') & (hs['seen'] == 0))])
    ab = h['absent'].to_numpy(float)
    draws = rng.integers(0, len(h), size=(2000, len(h)))
    for ro in ROUTES + IDR:
        re_ = h['reached_' + ro].to_numpy(float)
        est = [re_[ix].sum() / ab[ix].sum() for ix in draws]
        out.append(dict(half=half, route=ro, models=len(h), absent=int(ab.sum()), reached=int(re_.sum()),
                        share=re_.sum() / ab.sum(), low=np.percentile(est, 2.5), high=np.percentile(est, 97.5)))
    a_ = h['reached_idtrack_inferred:given'].to_numpy(float)
    for ro in ('updater', 'release_dated', 'release_latest'):
        b_ = h['reached_' + ro].to_numpy(float)
        est = [(a_[ix] - b_[ix]).sum() / ab[ix].sum() for ix in draws]
        out.append(dict(half=half, route='idtrack_inferred:given minus ' + ro, models=len(h), absent=int(ab.sum()),
                        share=(a_ - b_).sum() / ab.sum(), low=np.percentile(est, 2.5), high=np.percentile(est, 97.5),
                        ahead=int((a_ > b_).sum()), behind=int((a_ < b_).sum()), level=int((a_ == b_).sum())))
o = pd.DataFrame(out)
o.to_csv(OUTDIR + '/out/uc_portal_pooled_mine.tsv', sep='\t', index=False)
pd.set_option('display.width', 250)
print(o.to_string())
