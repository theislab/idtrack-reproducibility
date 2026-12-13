"""The legacy instrument recomputed from the raw archives: per cohort the tumours (sample types 01-09, first 16
characters of the barcode) in both the legacy matrix and the harmonized one, and the legacy rows; and the named case's
Spearman correlation in its judging cohort (LUAD) between the legacy row and the genes two routes read it to.

Usage: python xm_legacy_check.py
Reads: the data root's `experiments/crossmodal/raw/legacy/firehose/gdac.broadinstitute.org_<cohort>.Merge_rnaseqv2__
illuminahiseq*RSEM_genes_normalized*.tar.gz` (legacy matrices) and `experiments/uc_lncrna/raw/xena/TCGA-<cohort>.
star_fpkm.tsv.gz` (else `experiments/crossmodal/raw/legacy/xena/`; harmonized matrices).
Writes nothing but its printout (the step's log): rows and tumours per cohort, their sum, the case's two correlations.
"""
import glob, gzip, io, os, sys, tarfile
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
sys.path.insert(0, os.path.dirname(__file__))
from xm_common import *

XE = ROOT + '/experiments/uc_lncrna/raw/xena'


def tum(cols):
    return [c for c in cols if len(c) >= 15 and c[13:15].isdigit() and 1 <= int(c[13:15]) <= 9]


def legacy(cohort, want_rows=None):
    p = glob.glob(f'{XM}/raw/legacy/firehose/gdac.broadinstitute.org_{cohort}.Merge_rnaseqv2__illuminahiseq*RSEM_genes_normalized*.tar.gz')[0]
    with tarfile.open(p) as tf:
        m = next(x for x in tf.getmembers() if x.name.endswith('.data.txt'))
        fh = io.TextIOWrapper(tf.extractfile(m))
        head = fh.readline().rstrip('\n').split('\t')
        fh.readline()
        rows, data = [], {}
        for line in fh:
            f = line.rstrip('\n').split('\t')
            rows.append(f[0])
            if want_rows and f[0] in want_rows:
                data[f[0]] = f[1:]
    cols = [c[:16] for c in head[1:]]
    return cols, rows, data


def harmonized(cohort, want=None):
    p = f'{XE}/TCGA-{cohort}.star_fpkm.tsv.gz'
    if not os.path.exists(p):
        p = f'{XM}/raw/legacy/xena/TCGA-{cohort}.star_fpkm.tsv.gz'
    data = {}
    with gzip.open(p, 'rt') as fh:
        head = fh.readline().rstrip('\n').split('\t')
        if want:
            for line in fh:
                g = line.split('\t', 1)[0].split('.')[0]
                if g in want:
                    data[g] = line.rstrip('\n').split('\t')[1:]
    return head[1:], data


tot = 0
for c in ('ACC', 'TGCT', 'KIRC', 'LUAD', 'COAD'):
    lc, rows, _ = legacy(c)
    hc, _ = harmonized(c)
    lt, ht = set(tum(lc)), set(tum(hc))
    n = len(lt & ht)
    tot += n
    print(c, 'legacy rows', len(rows), 'tumours in both', n, flush=True)
print('sum of tumours', tot)
# the case
row, genes = 'GUSBL2|375513', ['ENSG00000215190', 'ENSG00000239650']
lc, _, d = legacy('LUAD', {row})
hc, h = harmonized('LUAD', set(genes))
li = {c: i for i, c in enumerate(lc) if c in set(tum(lc))}
hi = {c: i for i, c in enumerate(hc) if c in set(tum(hc))}
both = sorted(set(li) & set(hi))
x = np.array([float(d[row][li[s]]) for s in both])
for g in genes:
    y = np.array([float(h[g][hi[s]]) for s in both])
    print(g, 'spearman', round(spearmanr(x, y).correlation, 4), 'tumours', len(both))
