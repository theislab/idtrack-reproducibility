"""Shares of the sequence experiment recomputed from out/lines_<organism>.tsv.gz, per half, with a bootstrap of this
script's own over lineages (2,000 resamples, seed 7 unless given, percentile interval).

Usage: python seqsum.py [<seed>]

Reads out/lines_<organism>.tsv.gz of the twelve organisms (written by seqlines.py) in the output folder and, in this
repository, src/idtrack_reproducibility/experiments/seen.tsv (the units seen before the opening).
Writes out/seqsum_seed<seed>.tsv in the output folder.
"""
import sys

import numpy as np
import pandas as pd

from common import REPO, out_folder

OUT = out_folder("record") / "out"
ORGS = ["homo_sapiens", "mus_musculus", "sus_scrofa", "macaca_mulatta", "macaca_fascicularis", "rattus_norvegicus",
        "callithrix_jacchus", "pan_troglodytes", "gorilla_gorilla", "oryctolagus_cuniculus", "microcebus_murinus",
        "danio_rerio"]
DEV = ORGS[:5]
B = 2000
SEED = int(sys.argv[1]) if len(sys.argv) > 1 else 7

seen = pd.read_csv(f"{REPO}/src/idtrack_reproducibility/experiments/seen.tsv", sep="\t", dtype=str)
SEEN = set(seen[seen.experiment == "sequence"].unit)


def boot(units, k, n, rng):
    """units: lineage per line; k, n: per-line numerator and denominator (0/1). Percentile interval."""
    u, inv = np.unique(units, return_inverse=True)
    K = np.bincount(inv, weights=k, minlength=len(u))
    N = np.bincount(inv, weights=n, minlength=len(u))
    m = len(u)
    if m == 0 or N.sum() == 0:
        return np.nan, np.nan, np.nan, 0
    w = rng.multinomial(m, np.full(m, 1.0 / m), size=B)
    ks, ns = w @ K, w @ N
    sh = np.where(ns > 0, ks / np.where(ns > 0, ns, 1), np.nan)
    return K.sum() / N.sum(), np.nanpercentile(sh, 2.5), np.nanpercentile(sh, 97.5), int((N > 0).sum())


def halves(df, org):
    if org not in DEV:
        return {"both": df}
    sealed = df[(df.half == "sealed") & ~df.lineage.isin(SEEN)]
    opn = df[df.half == "open"]
    return {"open": opn, "sealed": sealed, "both": pd.concat([opn, sealed])}


rows = []
rng = np.random.default_rng(SEED)
for org in ORGS:
    d = pd.read_csv(f"{OUT}/lines_{org}.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    d = d[d.region_scored == "primary"]
    for hname, h in halves(d, org).items():
        none = h[h.record == "none"]
        one = none[none.one_gene == "1"]
        inf = one[one.routes.str.contains("inferred")]
        rec = one[(one.answer != "") & ~one.routes.str.contains("inferred")]
        out = dict(organism=org, half=hname, retired_primary=len(h), units=h.lineage.nunique(),
                   record_gene=int((h.record == "gene").sum()),
                   record_second=int((h.record == "transcript_or_translation").sum()),
                   record_none=len(none), one_gene=len(one), one_gene_units=one.lineage.nunique(),
                   answers_inferred=len(inf), answers_recorded_on_one_gene=len(rec))
        for v in ("exact", "includes", "part", "copy", "other_gene"):
            out[f"inf_{v}"] = int((inf.verdict == v).sum())
            out[f"inf_{v}_copyfirst"] = int((inf.verdict_copy_first == v).sum())
        e, lo, hi, nu = boot(inf.lineage.values, (inf.verdict == "exact").astype(float).values,
                             np.ones(len(inf)), rng)
        out.update(inf_exact_share=e, inf_exact_lo=lo, inf_exact_hi=hi, inf_units=nu)
        for v in ("other_gene", "part"):
            e, lo, hi, _ = boot(inf.lineage.values, (inf.verdict == v).astype(float).values, np.ones(len(inf)), rng)
            out.update({f"inf_{v}_share": e, f"inf_{v}_lo": lo, f"inf_{v}_hi": hi})
        for v in ("exact", "includes", "part", "copy", "other_gene", "nothing"):
            out[f"ends_{v}"] = int((one.verdict == v).sum())
        for v, name in (("exact", "reach"), ("other_gene", "ends_other")):
            e, lo, hi, nu = boot(one.lineage.values, (one.verdict == v).astype(float).values, np.ones(len(one)), rng)
            out.update({f"{name}_share": e, f"{name}_lo": lo, f"{name}_hi": hi, f"{name}_units": nu})
        nog = none[none.cls == "none"]
        sil = (nog.answer == "").astype(float).values
        e, lo, hi, nu = boot(nog.lineage.values, sil, np.ones(len(nog)), rng)
        out.update(silent=int(sil.sum()), silent_of=len(nog), silent_share=e, silent_lo=lo, silent_hi=hi,
                   silent_units=nu)
        # chain lines: across a change of assembly (human, mouse: every earlier assembly is chained to the target's)
        ch = one[one.change == "across"]
        for col, name in (("idtrack", "chain_idtrack"), ("place", "chain_place")):
            k = (ch.verdict == "exact").astype(float).values if col == "idtrack" else \
                ch.place_reaches.astype(float).values
            e, lo, hi, nu = boot(ch.lineage.values, k, np.ones(len(ch)), rng)
            out.update({f"{name}_k": int(k.sum()), f"{name}_of": len(ch), f"{name}_share": e, f"{name}_lo": lo,
                        f"{name}_hi": hi, f"{name}_units": nu})
        rows.append(out)
pd.DataFrame(rows).to_csv(f"{OUT}/seqsum_seed{SEED}.tsv", sep="\t", index=False)
print("done")
