"""The legacy rows and their truth by the data, cohort by cohort (docs/experiments/crossmodal.md, `legacy`).

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.legacy.units

For each cohort of `fetch.COHORTS`: the legacy matrix (the archive's data file; log2 of the value plus one) and the
harmonized matrix of the same tumours (tumour samples, types 01 to 09, by the first 16 characters of the barcode); a
row is expressed where it is non-zero in at least `MIN_TUMOURS` tumours; Spearman correlations of every expressed
legacy row with every expressed harmonized row. Writes, per cohort, `tables/legacy/truth_<cohort>.tsv.gz` (row, the
data's best row, its correlation, the second best correlation, the harmonized genes whose correlation with the row
is at least `CONTRADICTED`: `compatible`), `tables/legacy/expressed_<cohort>.txt` (the expressed harmonized genes)
and the instrument's check `tables/legacy/instrument.tsv` (per cohort: tumours, rows, the correlation of the pairs
the routes without IDTrack agree on and of random pairs, the share of agreed pairs whose best row is the agreed
gene); then `tables/legacy/units.tsv.gz`: one unit per legacy row, its truth the best row of its judging cohort (the
cohort where its best correlation is highest) where that correlation is at least `SUPPORTED`, else undecided.
"""
import random
import tarfile

import numpy as np
import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.legacy import fetch as F
from idtrack_reproducibility.experiments.crossmodal.legacy import routes as R

TASK = "legacy"
MIN_TUMOURS = 10
SUPPORTED = 0.5
CONTRADICTED = 0.3
TARGET = 102  # GENCODE 36 of the harmonized matrices is Ensembl 102
RANDOM_PAIRS = 20000
SEED = 7


def tumours(cols):
    keep = [c for c in cols if len(c) >= 15 and c[13:15].isdigit() and 1 <= int(c[13:15]) <= 9]
    return keep


def legacy_matrix(cohort):
    with tarfile.open(C.raw(TASK, F.archive_path(cohort))) as tf:
        m = next(x for x in tf.getmembers() if x.name.endswith(".data.txt"))
        df = pd.read_csv(tf.extractfile(m), sep="\t", skiprows=[1], index_col=0)
    df.columns = [c[:16] for c in df.columns]
    df = df.loc[:, tumours(df.columns)]
    return df.loc[:, ~df.columns.duplicated()]


def harmonized_matrix(cohort):
    g = pd.read_csv(F.harmonized(cohort), sep="\t", index_col=0)
    g = g.loc[:, tumours(g.columns)]
    g = g.loc[:, ~g.columns.duplicated()]
    g.index = [C.base(i) for i in g.index]
    return g[~g.index.duplicated()]


def zrank(a):
    r = np.array(pd.DataFrame(a).rank(axis=1).to_numpy(dtype=np.float32), copy=True)
    r -= r.mean(1, keepdims=True)
    n = np.linalg.norm(r, axis=1, keepdims=True)
    n[n == 0] = 1
    return r / n


def cohort_truth(cohort, ref_genes):
    leg, gdc = legacy_matrix(cohort), harmonized_matrix(cohort)
    s = sorted(set(leg.columns) & set(gdc.columns))
    leg, gdc = leg[s], gdc[s]
    L = np.log2(leg.to_numpy(dtype=np.float64) + 1)
    G = gdc.to_numpy(dtype=np.float64)
    exl = (L > 0).sum(1) >= MIN_TUMOURS
    exg = (G > 0).sum(1) >= MIN_TUMOURS
    ZL, ZG = zrank(L), zrank(G[exg])
    gids = np.array(gdc.index)[exg]
    rows = list(leg.index)
    out = []
    for start in range(0, len(rows), 1000):
        cm = ZL[start:start + 1000] @ ZG.T
        o = np.argsort(-cm, axis=1)[:, :2]
        for j in range(cm.shape[0]):
            i = start + j
            if not exl[i]:
                out.append((rows[i], "", "", "", ""))
                continue
            comp = gids[cm[j] >= CONTRADICTED]
            out.append((rows[i], gids[o[j, 0]], round(float(cm[j, o[j, 0]]), 4), round(float(cm[j, o[j, 1]]), 4),
                        "|".join(comp)))
    truth = pd.DataFrame(out, columns=["row", "best", "best_rho", "second_rho", "compatible"])
    C.write_tsv(truth, C.tables(TASK, f"truth_{cohort}.tsv.gz"))
    with open(C.ensure_dir(C.tables(TASK, f"expressed_{cohort}.txt")), "w") as fh:
        fh.write("\n".join(gids) + "\n")
    # the instrument's check: pairs every route without IDTrack agrees on, and random pairs (no answer of IDTrack)
    gix = {g: k for k, g in enumerate(gids)}
    agreed = [(i, ref_genes[r]) for i, r in enumerate(rows) if exl[i] and ref_genes.get(r) in gix]
    ar = np.array([float(ZL[i] @ ZG[gix[g]]) for i, g in agreed])
    best = dict(zip(truth["row"], truth["best"]))
    same = np.mean([best[rows[i]] == g for i, g in agreed]) if agreed else np.nan
    rng = random.Random(SEED)
    ei = [i for i in range(len(rows)) if exl[i]]
    rr = np.array([float(ZL[rng.choice(ei)] @ ZG[rng.randrange(len(gids))]) for _ in range(RANDOM_PAIRS)])
    check = dict(cohort=cohort, tumours=len(s), legacy_rows=len(rows), legacy_expressed=int(exl.sum()),
                 harmonized_expressed=int(exg.sum()), agreed_pairs=len(ar),
                 agreed_median=float(np.median(ar)) if len(ar) else np.nan,
                 agreed_share_supported=float(np.mean(ar >= SUPPORTED)) if len(ar) else np.nan,
                 agreed_share_contradicted=float(np.mean(ar < CONTRADICTED)) if len(ar) else np.nan,
                 agreed_best_is_agreed=float(same), random_median=float(np.median(rr)),
                 random_q99=float(np.quantile(rr, 0.99)), random_q999=float(np.quantile(rr, 0.999)),
                 random_share_supported=float(np.mean(rr >= SUPPORTED)))
    print(check, flush=True)
    return truth, check, set(gdc.index)


def main(argv=None):
    keys = None
    srcs = None
    checks, truths, targets = [], {}, set()
    for cohort in F.COHORTS:
        if keys is None:
            keys = list(legacy_matrix(cohort).index)
            srcs = R.sources(keys)
            ref = {}
            for k, a, b, c in zip(keys, srcs["symbol_exact"], srcs["ncbi_record"], srcs["ensembl_release"]):
                if len(a) == 1 and a == b == c:
                    ref[k] = next(iter(a))
        t, chk, tg = cohort_truth(cohort, ref)
        truths[cohort] = t.set_index("row")
        targets |= tg
        checks.append(chk)
    C.write_tsv(pd.DataFrame(checks), C.tables(TASK, "instrument.tsv"))
    ncbi = C.Ncbi("homo_sapiens")
    recs = []
    for k in keys:
        sym, gid = k.split("|", 1)
        best_c, best_r = "", -2.0
        for cohort, t in truths.items():
            if k in t.index and t.at[k, "best_rho"] != "" and float(t.at[k, "best_rho"]) > best_r:
                best_c, best_r = cohort, float(t.at[k, "best_rho"])
        decided = best_c and best_r >= SUPPORTED
        recs.append(dict(task=TASK, table="TCGA legacy RSEM (2016-01-28 run)", row=k, unit=k, fold=C.fold_of(k),
                         cluster=best_c or "none", organism="homo_sapiens", target_release=str(TARGET), id=gid,
                         id_db="ncbi_gene", id_kind=C.kind(gid), id_status=ncbi.follow(gid)[1],
                         name="" if sym == "?" else sym, truth=truths[best_c].at[k, "best"] if decided else "",
                         truth_status="decided" if decided else "undecided", truth_by="data", near="",
                         judging_cohort=best_c, best_rho=round(best_r, 4) if best_c else ""))
    C.write_tsv(pd.DataFrame(recs), C.tables(TASK, "units.tsv.gz"), C.UNIT_COLUMNS)
    with open(C.tables(TASK, "targets.txt"), "w") as fh:
        fh.write("\n".join(sorted(targets)) + "\n")
    print(len(recs), "units")


if __name__ == "__main__":
    main()
