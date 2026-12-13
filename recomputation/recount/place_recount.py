"""The identical place where the record ends, judged by molecules (contests' table, the key
recount.across_place_molecules_share), recomputed: the rule's gene for each distinct human gene (the contests' units
files, as stored: IDTrack's engine's reference is an answer, taken as stored) against this recomputation's own truth
from the truth tables of truth_from_molecules.py (75 -> 116): per library with at least 20 molecules, the gene's class by the recount's thresholds; the truth
names one gene where every judging library classes it one_gene with the same top gene. Variants: the five libraries
the contests' truth reads (the fresh test's four left out) and all nine; and the per-library plurality judge (the
library's top gene) the per-library rows use.

Usage: python place_recount.py <mine dir> <out json>
(the steps give mine and out/place_recount.json)

Reads <mine>/<library>/75_116/long.tsv.gz of the nine human libraries and, in the data root,
experiments/contests/0.2.0/units/place_where_record_ends_by_molecules.tsv and its _sealed twin. Writes <out json> (the
counts judged and right, per variant and half) and, beside it, <out json without .json>_genes.tsv (per gene: half, the
rule's gene and each library's molecules, top gene, share and class).
"""
import json
import os
import sys
from collections import defaultdict

import pandas as pd

from common import DATA

C = f"{DATA}/experiments/contests/0.2.0/units"
FRESH = {"10k_PBMC_3p_nextgem_Chromium_X", "5k_pbmc_v3", "pbmc_10k_protein_v3", "5k_pbmc_protein_v3_nextgem"}
ALL = ["pbmc_1k_v3", "500_PBMC_3p_LT_Chromium_X", "pbmc3k", "human_brain_3k", "pbmc_10k_v3",
       "10k_PBMC_3p_nextgem_Chromium_X", "5k_pbmc_v3", "pbmc_10k_protein_v3", "5k_pbmc_protein_v3_nextgem"]
NO = {"several", "none", "unaligned"}


def per_library(mine, genes):
    out = defaultdict(dict)
    for lib in ALL:
        L = pd.read_csv(f"{mine}/{lib}/75_116/long.tsv.gz", sep="\t")
        L = L[L.a_gene.isin(genes)]
        for g, l in L.groupby("a_gene"):
            t = l.molecules.sum()
            s = l[~l.b.isin(NO)].sort_values(["molecules", "b"], ascending=[False, True])
            top = s.iloc[0].b if len(s) else ""
            share = s.iloc[0].molecules / t if len(s) else 0.0
            nowhere = l[l.b.isin({"none", "unaligned"})].molecules.sum() / t
            n_split = int((s.molecules / t >= 0.2).sum())
            cls = "" if t < 20 else ("one_gene" if share >= 0.8 else "nowhere" if nowhere >= 0.8 else
                                     "split" if n_split >= 2 else "mixed")
            out[g][lib] = dict(molecules=int(t), top=top, share=round(float(share), 3), cls=cls)
    return out


def main(mine, out):
    units = pd.concat([pd.read_csv(f"{C}/place_where_record_ends_by_molecules{s}.tsv", sep="\t", dtype=str,
                                   keep_default_na=False) for s in ("", "_sealed")])
    units = units[(units.organism == "homo_sapiens") & (units.rule_speaks == "1")]
    rule = units.groupby("gene_id").agg(rule_gene=("rule_gene", "first"), half=("half", "first"))
    lib = per_library(mine, set(rule.index))
    res, lines = {}, []
    for variant, libs in (("five", [x for x in ALL if x not in FRESH]), ("nine", ALL)):
        for half in ("sealed", "both"):
            judged = right = plural_judged = plural_right = 0
            for g, r in rule.iterrows():
                if half == "sealed" and r.half != "sealed":
                    continue
                ls = {k: v for k, v in lib.get(g, {}).items() if k in libs and v["cls"]}
                if not ls:
                    continue
                classes = {v["cls"] for v in ls.values()}
                tops = {v["top"] for v in ls.values() if v["cls"] == "one_gene"}
                if classes == {"one_gene"} and len(tops) == 1:
                    judged += 1
                    right += int(r.rule_gene == next(iter(tops)))
                ptops = {v["top"] for v in ls.values()}
                if len(ptops) == 1:
                    plural_judged += 1
                    plural_right += int(r.rule_gene == next(iter(ptops)))
            res[f"{variant}_{half}"] = dict(judged=judged, right=right, plurality_agreed_judged=plural_judged,
                                             plurality_agreed_right=plural_right)
    for g, r in rule.iterrows():
        lines.append(dict(gene=g, half=r.half, rule_gene=r.rule_gene,
                          libraries=";".join(f"{k}:{v['molecules']}:{v['top']}:{v['share']}:{v['cls']}"
                                             for k, v in sorted(lib.get(g, {}).items()))))
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    pd.DataFrame(lines).to_csv(out.replace(".json", "_genes.tsv"), sep="\t", index=False)
    f = res["five_sealed"]
    b = res["five_both"]
    res.update(rule_judged=f["judged"], rule_right=f["right"], both_judged=b["judged"], both_right=b["right"])
    json.dump(res, open(out, "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
