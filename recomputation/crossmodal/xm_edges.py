"""The protein network's links of score 700 or more (v11.0, human), kept on the right gene per route, by the
document's words: a link kept when both its proteins are answered; kept right when both are right; undecided when
either protein's truth does not decide; on another gene otherwise; lost when either protein is unanswered. A link is of
the open half when both proteins are open, of the sealed half when either is sealed; a link with a seen protein is left
out of the sealed half and both. Interval: bootstrap over protein units, a link counted as often as both proteins drawn
(product of their draw counts); 1000 draws, the recomputation's seed.

Usage: python xm_edges.py   (after xm_task.py network)
Reads: out/xm/network_myclasses.tsv.gz of the output folder (written by xm_task.py network); the data root's
`experiments/crossmodal/raw/network/string/9606.protein.links.v11.0.txt.gz`; the repository's seen.tsv.
Writes: out/xm_edges_v11_human.tsv (route, half, links, kept, kept_right, another, undecided, lost, share,
judged_units, low, high).
"""
import gzip, os, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from xm_common import *

TABLE = 'v11.0:homo_sapiens'
cl = pd.read_csv(OUTDIR + '/out/xm/network_myclasses.tsv.gz', sep='\t', dtype=str, keep_default_na=False)
cl = cl[cl['table'] == TABLE].set_index('row')
seen = seen_units('crossmodal')
links = set()
with gzip.open(XM + '/raw/network/string/9606.protein.links.v11.0.txt.gz', 'rt') as fh:
    fh.readline()
    for line in fh:
        a, b, s = line.split()
        if int(s) >= 700:
            a, b = a.split('.', 1)[1], b.split('.', 1)[1]
            links.add((a, b) if a < b else (b, a))
links = sorted(links)
print('links >=700 (undirected)', len(links), flush=True)
pos = {r: i for i, r in enumerate(cl.index)}
keep = [(pos[a], pos[b]) for a, b in links if a in pos and b in pos]
print('links whose protein is not a unit:', len(links) - len(keep), flush=True)
IA = np.array([k[0] for k in keep]); IB = np.array([k[1] for k in keep])
fold = cl['fold'].to_numpy(); unit = cl['unit'].to_numpy(); tstat = cl['truth_status'].to_numpy()
isseen = np.array([u in seen for u in unit])
fa, fb = fold[IA], fold[IB]
seen_link = isseen[IA] | isseen[IB]
open_ = (fa == 'open') & (fb == 'open')
sealed = ((fa == 'sealed') | (fb == 'sealed')) & ~seen_link
H = {'open': open_, 'sealed': sealed, 'both': open_ | sealed}
rows = []
rng_seed = SEED
for route in ('idtrack', 'id_target', 'alias_gene', 'coalesced', 'coalesced_alias_first'):
    ans = cl['a:' + route].to_numpy() == '1'
    cls = cl['c:' + route].to_numpy()
    und = (tstat[IA] == 'undecided') | (tstat[IB] == 'undecided')
    kept = ans[IA] & ans[IB]
    kr = kept & (cls[IA] == 'right') & (cls[IB] == 'right')
    kun = kept & ~kr & und
    kan = kept & ~kr & ~und
    for h, m in H.items():
        d = dict(route=route, half=h, links=int(m.sum()), kept=int((kept & m).sum()), kept_right=int((kr & m).sum()),
                 another=int((kan & m).sum()), undecided=int((kun & m).sum()), lost=int((~kept & m).sum()))
        d['share'] = d['kept_right'] / d['links']
        ua, ub = unit[IA[m]], unit[IB[m]]
        pu, inv = np.unique(np.concatenate([ua, ub]), return_inverse=True)
        d['judged_units'] = len(pu)
        if h != 'open':
            ia, ib = inv[:len(ua)], inv[len(ua):]
            k = kr[m].astype(float)
            rng = np.random.default_rng(SEED)
            sh = []
            for _ in range(1000):
                w = np.bincount(rng.integers(0, len(pu), len(pu)), minlength=len(pu)).astype(float)
                lw = w[ia] * w[ib]
                sh.append((lw * k).sum() / lw.sum())
            d['low'], d['high'] = float(np.quantile(sh, .025)), float(np.quantile(sh, .975))
        rows.append(d)
        print(d, flush=True)
pd.DataFrame(rows).to_csv(OUTDIR + '/out/xm_edges_v11_human.tsv', sep='\t', index=False)
