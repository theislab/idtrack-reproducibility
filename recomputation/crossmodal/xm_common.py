"""What the crossmodal recomputation's scripts share: the fold drawn from the salted hash, the seen units, the verdict
rule as the experiment's document states it, the target genes of a task, and the bootstraps and Wilson interval of the
recomputation (written from the document's words, not the experiment's code).

Usage: imported by the scripts of this folder (`from xm_common import *`).
Reads: the data root's `truth/<organism>/gtf/genes_<release>.tsv.gz`, `experiments/uc_lncrna/raw/xena/
gencode.v36.annotation.gtf.gene.probemap` and `experiments/crossmodal/tables/chromatin/rna_<organism>.tsv` (the target
genes), and the repository's `src/idtrack_reproducibility/experiments/seen.tsv`.
Writes nothing itself; `OUTDIR` is the group's output folder (`common.out_folder("crossmodal")`), into whose `out/`
the scripts write.
"""
import gzip, hashlib, os, csv
import sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import DATA, REPO as _REPO, out_folder, stated_values

ROOT = str(DATA)
XM = ROOT + '/experiments/crossmodal'
OUTDIR = str(out_folder('crossmodal'))
os.makedirs(OUTDIR + '/out', exist_ok=True)
REPO = str(_REPO)
SALT = "idtrack-fold-2026-11-30:"
SEED = 777013  # the recomputation's own seed, not the experiment's


def fold_of(unit):
    return 'sealed' if int(hashlib.sha256((SALT + str(unit)).encode()).hexdigest()[:8], 16) % 2 == 1 else 'open'


def seen_units(exp):
    s = pd.read_csv(REPO + '/src/idtrack_reproducibility/experiments/seen.tsv', sep='\t', dtype=str)
    return set(s.loc[s['experiment'] == exp, 'unit'])


def split(x):
    return frozenset(g for g in x.split('|') if g) if isinstance(x, str) and x else frozenset()


def join(s):
    return '|'.join(sorted(s))


def genes_of(organism, release, primary=True):
    g = pd.read_csv(f'{ROOT}/truth/{organism}/gtf/genes_{release}.tsv.gz', sep='\t', dtype=str)
    if primary:
        g = g[g['region'] == 'primary']
    return frozenset(g['gene_id'])


def targets(task, organisms):
    if task == 'legacy':
        pm = pd.read_csv(ROOT + '/experiments/uc_lncrna/raw/xena/gencode.v36.annotation.gtf.gene.probemap', sep='\t',
                         dtype=str)
        t = frozenset(i.split('.')[0] for i in pm['id'])
        return {o: t for o in organisms}
    if task == 'chromatin':
        return {o: frozenset(pd.read_csv(f'{XM}/tables/chromatin/rna_{o}.tsv', sep='\t', dtype=str)['id'])
                for o in organisms}
    return {o: genes_of(o, 116) for o in organisms}


def read(path, **kw):
    return pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False, **kw)


def verdict(ans, truth, status):
    """The one rule, as the document states it."""
    if status == 'undecided':
        return 'undecided'
    if status == 'none':
        return 'rightly_none' if not ans else 'answered_none'
    if not ans:
        return 'none'
    if ans <= truth:
        return 'right'
    if ans & truth:
        return 'tie'
    return 'another'


def expected_right(cls, ans, truth):
    if cls == 'right':
        return 1.0
    if cls == 'tie':
        return len(ans & truth) / len(ans)
    return 0.0


JUDGED = ('right', 'tie', 'another', 'indeterminate', 'unjudged', 'none', 'rightly_none', 'answered_none')


def halves(df, exp='crossmodal'):
    seen = seen_units(exp)
    o = df['fold'] == 'open'
    s = (df['fold'] == 'sealed') & ~df['unit'].isin(seen)
    return {'open': o, 'sealed': s, 'both': o | s}


def boot_share(units, num, den=None, draws=1000, seed=SEED):
    """Bootstrap over units (every row of a unit drawn with it): 95% percentile interval of sum(num)/sum(den)."""
    u = pd.DataFrame({'u': units.values, 'a': np.asarray(num, float),
                      'n': np.ones(len(units)) if den is None else np.asarray(den, float)})
    g = u.groupby('u')[['a', 'n']].sum().to_numpy()
    k = len(g)
    if k == 0:
        return np.nan, np.nan
    rng = np.random.default_rng(seed)
    out = np.empty(draws)
    for i in range(draws):
        w = np.bincount(rng.integers(0, k, k), minlength=k)
        t = w @ g
        out[i] = t[0] / t[1] if t[1] else np.nan
    out = out[np.isfinite(out)]
    return float(np.quantile(out, .025)), float(np.quantile(out, .975))


def boot_diff(units, a, b, draws=1000, seed=SEED):
    """Bootstrap over units of (sum a - sum b)/n."""
    u = pd.DataFrame({'u': units.values, 'a': np.asarray(a, float), 'b': np.asarray(b, float), 'n': 1.0})
    g = u.groupby('u')[['a', 'b', 'n']].sum().to_numpy()
    k = len(g)
    rng = np.random.default_rng(seed)
    out = np.empty(draws)
    for i in range(draws):
        w = np.bincount(rng.integers(0, k, k), minlength=k)
        t = w @ g
        out[i] = (t[0] - t[1]) / t[2]
    return float(np.quantile(out, .025)), float(np.quantile(out, .975))


def wilson(k, n, z=1.959963984540054):
    if n == 0:
        return np.nan, np.nan
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0., c - h), min(1., c + h)
