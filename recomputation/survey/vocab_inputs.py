"""dropped_counts_share recomputed: per vendor dataset (per-gene counts) and symbol-keyed vocabulary, the share of the
dataset's counts in measured columns whose symbol the vocabulary does not hold, by the model's own rule of matching
(docs/experiments/vocabularies.md, "What it measures" 7: an exact symbol, or a symbol ignoring letter case). UCE's
own rule reads a symbol ignoring letter case; scGPT, scFoundation and CellFM
read an exact symbol (the experiment's scoring declares these rules, `OWN_RULE`). Both shares are written for every pair.

Usage: python vocab_inputs.py
Reads (data root): experiments/vocabularies/derived/datasets/<dataset>.tsv.gz and
experiments/vocabularies/derived/lists/<vocabulary>.tsv.gz.
Writes out/vocab_inputs.tsv in the output folder (dataset, vocabulary, measured columns, the columns missed and their
share of counts exactly and ignoring case, and the share by the model's own rule) and prints the same rows.
"""
import pandas as pd
from common import DATA, out_folder
V = str(DATA) + "/experiments/vocabularies/derived"
OUT = out_folder("survey") / "out"
CASEFOLD = {"uce"}
rows = []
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
        exact, case = round(m.loc[ex, "counts"].sum() / tot, 6), round(m.loc[ci, "counts"].sum() / tot, 6)
        rows.append(dict(dataset=ds, vocab=v, measured=len(m), missed_exact=int(ex.sum()), share_exact=exact,
                         missed_casefold=int(ci.sum()), share_casefold=case,
                         share_own_rule=case if v in CASEFOLD else exact))
        print(ds, v, len(m), "exact", int(ex.sum()), exact, "case", int(ci.sum()), case)
OUT.mkdir(parents=True, exist_ok=True)
pd.DataFrame(rows).to_csv(OUT / "vocab_inputs.tsv", sep="\t", index=False)
