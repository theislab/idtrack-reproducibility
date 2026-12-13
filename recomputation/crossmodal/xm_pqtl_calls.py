"""pQTL calls by route: a row is cis when its sentinel variant (GRCh37) lies within 1 Mb of the transcription start
(Ensembl 75's gene table, every region) of a gene the route answers (answers cut to the target's primary genes); the
truth's call from the truth gene(s); per route on the sealed half (accession units, seen left out).

Usage: python xm_pqtl_calls.py
Reads: the data root's `experiments/crossmodal/tables/pqtl/{units,rows}.tsv.gz`, `experiments/crossmodal/routes/
pqtl.tsv.gz`, `experiments/crossmodal/answers/0.2.0/pqtl__homo_sapiens.tsv.gz`, `truth/homo_sapiens/gtf/
genes_{75,116}.tsv.gz`; the repository's seen.tsv.
Writes: out/xm_pqtl_calls.tsv (route, rows, same, other, no_call).
"""
import os, sys
import pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from xm_common import *

units = read(XM + '/tables/pqtl/units.tsv.gz')
rows = read(XM + '/tables/pqtl/rows.tsv.gz').set_index('row')
tg = genes_of('homo_sapiens', 116)
g75 = read(ROOT + '/truth/homo_sapiens/gtf/genes_75.tsv.gz')
tss = {g: (c, int(s) if st == '+' else int(e)) for g, c, s, e, st in
       zip(g75['gene_id'], g75['seqname'], g75['start'], g75['end'], g75['strand'])}


def call(genes, chrom, pos):
    if not genes:
        return 'no_gene'
    pl = [tss[x] for x in genes if x in tss]
    if not pl:
        return 'no_place'
    return 'cis' if any(c == chrom and abs(t - pos) <= 1_000_000 for c, t in pl) else 'trans'


rt = read(XM + '/routes/pqtl.tsv.gz')
ans = {}
for r in ('label_exact', 'coalesced', 'uniprot_record'):
    x = rt[rt['route'] == r]
    ans[r] = {row: split(a) & tg for row, a in zip(x['row'], x['answer'])}
a = read(XM + '/answers/0.2.0/pqtl__homo_sapiens.tsv.gz')
a = a[a['reading'] == 'idtrack']
a['mi'] = a['member'].astype(int)
a['cut'] = [split(b) & tg for b in a['best']]
a['has'] = [bool(c) for c in a['cut']]
a = a.sort_values(['row', 'has', 'mi'], ascending=[True, False, True]).drop_duplicates('row')
ans['idtrack'] = dict(zip(a['row'], a['cut']))
seen = seen_units('crossmodal')
u = units[(units['fold'] == 'sealed') & ~units['unit'].isin(seen) & (units['truth_status'] == 'decided')]
out = []
for r, d in ans.items():
    c = {'same': 0, 'other': 0, 'no_call': 0}
    n = 0
    for row, t in zip(u['row'], u['truth']):
        ch, pos = rows.loc[row, 'chrom'], int(float(rows.loc[row, 'pos']))
        tc = call(split(t), ch, pos)
        if tc not in ('cis', 'trans'):
            continue
        n += 1
        got = call(d.get(row, frozenset()), ch, pos)
        c['same' if got == tc else 'no_call' if got in ('no_gene', 'no_place') else 'other'] += 1
    out.append(dict(route=r, rows=n, **c))
print(pd.DataFrame(out).to_string())
pd.DataFrame(out).to_csv(OUTDIR + '/out/xm_pqtl_calls.tsv', sep='\t', index=False)
