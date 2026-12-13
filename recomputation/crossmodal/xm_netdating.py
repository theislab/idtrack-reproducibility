"""The network's dating checked by sequence: of the v11.0 human proteins of the sealed half (seen left out), how many
ids are translations of release R and how many of those have the network's own sequence; for R = 78 (the newest of the
band IDTrack gives) and, as a control of how much the check discriminates, every other release whose translations the
store holds.

Usage: python xm_netdating.py
Reads: the data root's `experiments/crossmodal/raw/network/string/9606.protein.sequences.v11.0.fa.gz` and
`experiments/crossmodal/raw/network/ensembl/release-<R>/[homo_sapiens/]Homo_sapiens*.pep.all.fa.gz`; the repository's
seen.tsv.
Writes: out/xm_netdating.tsv (release, half, proteins, ids_at, identical).
"""
import glob, gzip, os, sys
import pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from xm_common import *


def fasta(path, key):
    out, k, s = {}, None, []
    with gzip.open(path, 'rt') as fh:
        for line in fh:
            if line.startswith('>'):
                if k:
                    out[k] = ''.join(s)
                k, s = key(line), []
            else:
                s.append(line.strip())
    if k:
        out[k] = ''.join(s)
    return out


net = fasta(XM + '/raw/network/string/9606.protein.sequences.v11.0.fa.gz', lambda l: l[1:].split()[0].split('.', 1)[1])
seen = seen_units('crossmodal')
ids = {p for p in net if fold_of(p) == 'sealed' and p not in seen}
both = {p for p in net if p not in seen}
print('network proteins with a sequence', len(net), 'sealed', len(ids), 'both', len(both))
rows = []
for d in sorted(glob.glob(XM + '/raw/network/ensembl/release-*')):
    R = int(d.rsplit('-', 1)[1])
    f = glob.glob(d + '/Homo_sapiens*.pep.all.fa.gz') + glob.glob(d + '/homo_sapiens/Homo_sapiens*.pep.all.fa.gz')
    if not f:
        continue
    ens = fasta(f[0], lambda l: l[1:].split()[0].split('.')[0])
    for half, s in (('sealed', ids), ('both', both)):
        at = [p for p in s if p in ens]
        same = sum(ens[p].rstrip('*') == net[p].rstrip('*') for p in at)
        rows.append(dict(release=R, half=half, proteins=len(s), ids_at=len(at), identical=same))
        print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(OUTDIR + '/out/xm_netdating.tsv', sep='\t', index=False)
