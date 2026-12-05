"""The route that reads an array row's own key: Ensembl's mapping of the platform's probe sets to its genes, at the
target release, as Ensembl serves it (the release's BioMart, the gene id and the platform's probe-set attribute).

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.arrays.probesets

Which BioMart attribute holds which platform is read from `ensembl_arrays.tsv` of this folder (the platform, the
dataset, the attribute, and the attribute's display name in BioMart's own list of attributes of a release): BioMart
names its array attributes by the vendor's product, not by the archive's platform accession, so no rule of the strings
joins the two; a platform whose product has no attribute in that list has no row (Ensembl does not map it at the
target release) and gets no route. Each answer is fetched once into `raw/arrays/ensembl_probesets/release-<target>/`
and kept as fetched. Writes `tables/arrays/ensembl_probesets.tsv.gz` (platform, probe set, the genes of the target
release's primary assembly Ensembl maps it to, `|`-joined) and `tables/arrays/ensembl_probesets_platforms.tsv` (per
platform: the attribute, or none, and the counts of probe sets mapped).
"""
import os
import urllib.parse

import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal import store as S
from idtrack_reproducibility.harness import fetch_tables as FT

TASK = "arrays"
MART = f"https://{FT.ARCHIVE[C.TARGET]}.archive.ensembl.org/biomart/martservice"  # the target release's BioMart
QUERY = ('<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" formatter="TSV" '
         'header="1" uniqueRows="1" datasetConfigVersion="0.6"><Dataset name="{dataset}" interface="default">'
         '<Attribute name="ensembl_gene_id"/><Attribute name="{attribute}"/></Dataset></Query>')


def platforms():
    return C.read_tsv(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ensembl_arrays.tsv"), comment="#")


def main():
    units = C.read_tsv(C.tables(TASK, "units.tsv.gz"), usecols=["table", "row", "organism"])
    p = platforms()
    rows, summary = [], []
    for table, u in units.groupby("table"):
        hit = p[p["platform"] == table]
        organism = u["organism"].iloc[0]
        if hit.empty or not hit.iloc[0]["attribute"]:
            summary.append(dict(platform=table, attribute="", probe_sets=len(u), mapped=0))
            continue
        h = hit.iloc[0]
        q = QUERY.format(dataset=h["dataset"], attribute=h["attribute"])
        f = S.fetch(TASK, MART + "?query=" + urllib.parse.quote(q),
                    f"ensembl_probesets/release-{C.TARGET}/{table}_{h['attribute']}.tsv")
        if f is None:
            raise SystemExit(f"{table}: BioMart did not answer")
        m = pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False)
        m.columns = ["gene", "probe_set"]
        prim = set(C.ensembl_genes(organism, C.TARGET)["gene_id"])
        m = m[(m["probe_set"] != "") & m["gene"].isin(prim)]
        g = m.groupby("probe_set")["gene"].agg(C.join)
        mine = g.reindex(u["row"]).dropna()
        rows.append(pd.DataFrame({"platform": table, "probe_set": mine.index, "genes": mine.values}))
        summary.append(dict(platform=table, attribute=h["attribute"], probe_sets=len(u), mapped=len(mine)))
    C.write_tsv(pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(columns=["platform", "probe_set",
                                                                                     "genes"]),
                C.tables(TASK, "ensembl_probesets.tsv.gz"))
    C.write_tsv(pd.DataFrame(summary), C.tables(TASK, "ensembl_probesets_platforms.tsv"))
    print(pd.DataFrame(summary).to_string())


if __name__ == "__main__":
    main()
