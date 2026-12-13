"""dropped_counts_share recomputed: per vendor dataset (per-gene counts) and symbol-keyed vocabulary, the share of the
dataset's counts in measured columns whose symbol the vocabulary does not hold (exact, and ignoring letter case).

Usage: python vocab_inputs.py
Reads (data root): experiments/vocabularies/derived/datasets/<dataset>.tsv.gz and
experiments/vocabularies/derived/lists/<vocabulary>.tsv.gz.
Writes nothing; prints per dataset and vocabulary the measured columns, the missed ones and their share of counts.
"""
import pandas as pd
from common import DATA
V = str(DATA) + "/experiments/vocabularies/derived"
for ds in ("tenx_hg19_110", "tenx_grch38_300", "tenx_grch38_2020a"):
    t = pd.read_csv(f"{V}/datasets/{ds}.tsv.gz", sep="\t", keep_default_na=False)
    m = t[t["counts"] > 0]
    tot = m["counts"].sum()
    for v in ("scgpt_vocab", "scfoundation", "uce", "cellfm"):
        tok = pd.read_csv(f"{V}/lists/{v}.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
        s = set(tok.loc[tok.kind == "symbol", "token"])
        su = {x.upper() for x in s}
        ex = ~m["symbol"].isin(s)
        ci = ~m["symbol"].str.upper().isin(su)
        print(ds, v, len(m), "exact", int(ex.sum()), round(m.loc[ex, "counts"].sum() / tot, 6),
              "case", int(ci.sum()), round(m.loc[ci, "counts"].sum() / tot, 6))
