"""The chromatin outcome's integration features: the dataset's 2,000 variable RNA genes that are the truth of a decided
unit of the half (human annotation); per route, how many of these genes some unit of theirs is paired with by the route
(an answer of exactly one gene, the truth), and how many are not; plus, separately, how many of them have a unit the
route leaves with no answer at all.

Usage: python xm_chromatin_features.py
Reads: the data root's `experiments/crossmodal/tables/chromatin/outcome_meta.json` (variable genes),
`experiments/crossmodal/tables/chromatin/units.tsv.gz`, `experiments/crossmodal/routes/chromatin.tsv.gz`,
`experiments/crossmodal/answers/0.2.0/chromatin__homo_sapiens.tsv.gz`, `experiments/crossmodal/tables/chromatin/
rna_homo_sapiens.tsv` (targets); the repository's seen.tsv.
Writes: out/xm_chromatin_features.tsv (half, route, features, with_own, without, a_unit_unanswered, units).
"""
import json, os, sys
import pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from xm_common import *

meta = json.load(open(XM + '/tables/chromatin/outcome_meta.json'))
hv = set(meta['variable_genes'])
units = read(XM + '/tables/chromatin/units.tsv.gz')
units = units[units['organism'] == 'homo_sapiens']
tg = targets('chromatin', ['homo_sapiens'])['homo_sapiens']
rt = read(XM + '/routes/chromatin.tsv.gz')
rt = rt[rt['table'] == 'geneAnnoHg38']
ans = {}
for r in ('symbol_exact', 'coalesced', 'coalesced_ensembl_first', 'coalesced_name_first'):
    x = rt[rt['route'] == r]
    ans[r] = {row: split(a) & tg for row, a in zip(x['row'], x['answer'])}
a = read(XM + '/answers/0.2.0/chromatin__homo_sapiens.tsv.gz')
a = a[a['table'] == 'geneAnnoHg38']
for reading in ('idtrack', 'idtrack_dated'):
    b = a[a['reading'] == reading].copy()
    b['cut'] = [split(x) & tg for x in b['best']]
    b['has'] = [bool(c) for c in b['cut']]
    b['mi'] = b['member'].astype(int)
    b = b.sort_values(['row', 'has', 'mi'], ascending=[True, False, True]).drop_duplicates('row')
    ans[reading] = dict(zip(b['row'], b['cut']))
seen = seen_units('crossmodal')
out = []
for half in ('open', 'sealed', 'both'):
    m = (units['fold'] == 'open') if half == 'open' else ((units['fold'] == 'sealed') & ~units['unit'].isin(seen)) \
        if half == 'sealed' else ((units['fold'] == 'open') | ((units['fold'] == 'sealed') & ~units['unit'].isin(seen)))
    fu = units[m & (units['truth_status'] == 'decided') & units['truth'].isin(hv)]
    feats = set(fu['truth'])
    for r, d in ans.items():
        own = {t for row, t in zip(fu['row'], fu['truth']) if d.get(row) == frozenset([t])}
        noans = {t for row, t in zip(fu['row'], fu['truth']) if not d.get(row)}
        out.append(dict(half=half, route=r, features=len(feats), with_own=len(own), without=len(feats) - len(own),
                        a_unit_unanswered=len(noans), units=len(fu)))
o = pd.DataFrame(out)
print(o.to_string())
o.to_csv(OUTDIR + '/out/xm_chromatin_features.tsv', sep='\t', index=False)
