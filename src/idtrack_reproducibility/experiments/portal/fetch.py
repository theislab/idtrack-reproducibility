"""Fetch what the portal experiment reads, once, into its store (docs/experiments/portal.md, "The store").

    python -m idtrack_reproducibility.experiments.portal.fetch curation    # the portal's code, lists and references
    python -m idtrack_reproducibility.experiments.portal.fetch census      # the Census builds' gene tables
    python -m idtrack_reproducibility.experiments.portal.fetch ensembl     # Ensembl's GTFs of the pins

Every step asks only what the store does not hold, so a step called again continues. Every file a step asks is needed:
one that cannot be had ends the step with a non-zero exit, each request named with its status, after the step's other
requests were asked (`store.Fetcher.need`). `curation` also writes
`<derived>/commits.tsv`, the commits each migration is read at (`COMMITS`).
"""
import os
import sys

from idtrack_reproducibility.experiments.portal import lists as L
from idtrack_reproducibility.experiments.portal import store as P

# The commits of the portal's curation repository that each migration is read at (docs/experiments/portal.md,
# "The lists"): `commit` the one that put the migration's lists into `migrate.py`; `old_ref` and `new_ref` the last
# commits whose gene references (`genes_<organism>.csv.gz`) are the old pin and the first whose references are the new
# pin; `diff_ref` a commit that holds the portal's own generated difference files, where one exists.
COMMITS = {
    "schema_5_0": dict(commit="a91bec5b7f0f1da5cdcf8cfb746a068ab14c21e3", old_ref="0a32cb1f1e",
                       new_ref="00549644be", diff_ref="",
                       gene_dir="ontology_files"),
    "schema_7_0": dict(commit="8cff4817184bc3dba84ce0d4b456e307822f56ba", old_ref="cf07ac74c5",
                       new_ref="3204c2578b", diff_ref="3b5cbb3ed323f5ff27f96e76e5d537080d53ae9c",
                       gene_dir="gencode_files"),
}
SCHEMA_DOCS = {"schema_5_0": "schema/5.0.0/schema.md", "schema_7_0": "schema/7.0.0/schema.md"}
ORGANISM_FILES = ("homo_sapiens", "mus_musculus")

# The Census long-term releases before and after each migration (their dataset schema and so their gene reference:
# the Census's page of data releases, kept in the store).
CENSUS_BUILDS = {"2023-12-15": "schema_5_0:before", "2024-07-01": "schema_5_0:after",
                 "2025-01-30": "schema_7_0:before", "2025-11-08": "schema_7_0:after"}
CENSUS_PARTS = ("census_data/{organism}/ms/RNA/var/", "census_data/{organism}/ms/RNA/feature_dataset_presence_matrix/")
CENSUS_INFO = ("census_info/datasets/", "census_info/summary/")
CENSUS_DOCS = ("https://raw.githubusercontent.com/chanzuckerberg/cellxgene-census/main/docs/"
               "cellxgene_census_docsite_data_release_info.md",
               "https://raw.githubusercontent.com/chanzuckerberg/cellxgene-census/main/docs/cellxgene_census_schema.md")

# Ensembl's main GTF of each pin's release (`<Species>.<assembly>.<release>.gtf.gz`, chromosomes and scaffolds).
ENSEMBL_GTFS = {("homo_sapiens", r): f"Homo_sapiens.GRCh38.{r}.gtf.gz" for r in (104, 110, 114)}
ENSEMBL_GTFS.update({("mus_musculus", r): f"Mus_musculus.GRCm39.{r}.gtf.gz" for r in (104, 110, 114)})


def curation(f):
    rows = []
    for mig, c in COMMITS.items():
        f.need(f.curation_file(c["commit"], L.MIGRATE_PATH))
        f.need(f.curation_file(c["commit"], L.UTILS_PATH))
        f.need(f.curation_file(c["commit"], SCHEMA_DOCS[mig]))
        for ref in (c["old_ref"], c["new_ref"]):
            for o in ORGANISM_FILES:
                f.need(f.curation_file(ref, f"cellxgene_schema_cli/cellxgene_schema/{c['gene_dir']}/genes_{o}.csv.gz"))
        if c["diff_ref"]:
            for o in ("homo_sapiens", "mus_musculus", "rattus_norvegicus", "drosophila_melanogaster"):
                f.need(f.curation_file(c["diff_ref"],
                                       f"cellxgene_schema_cli/cellxgene_schema/gencode_files/{o}_diff.txt"))
        rows.append(dict(migration=mig, **{k: c[k] for k in ("commit", "old_ref", "new_ref", "diff_ref", "gene_dir")}))
    f.need(f.github("issue_572", "issues/572"))
    f.need(f.github("issue_572_comments", "issues/572/comments", {"per_page": "100"}))
    L.write_tsv(os.path.join(P.derived_root(), "commits.tsv"), rows)


def census(f):
    for url in CENSUS_DOCS:
        f.need(f.get(url, "census_docs/" + url.rsplit("/", 1)[1], what=url))
    for b in CENSUS_BUILDS:
        for part in CENSUS_INFO:
            f.census_tree(f"cell-census/{b}/soma/{part}")
        for o in ORGANISM_FILES:
            for part in CENSUS_PARTS:
                keys = f.census_tree(f"cell-census/{b}/soma/{part.format(organism=o)}")
                print(b, o, part, len(keys), "objects", flush=True)


def ensembl(f):
    for (o, r), name in ENSEMBL_GTFS.items():
        base = f"{P.ENSEMBL}release-{r}/gtf/{o}/"
        f.need(f.get(base + "CHECKSUMS", f"ensembl/release-{r}/gtf/{o}/CHECKSUMS", ext="txt",
                     what=f"{o} {r} CHECKSUMS"))
        row = f.need(f.download(base + name, f"ensembl/release-{r}/gtf/{o}/{name}", what=f"{o} {r} GTF"))
        print(o, r, row.get("bytes"), row.get("error"), flush=True)


STEPS = {"curation": curation, "census": census, "ensembl": ensembl}


def main(argv=None):
    argv = argv if argv is not None else sys.argv[1:]
    f = P.Fetcher(log=print)
    for step in argv or list(STEPS):
        STEPS[step](f)
        f.end()


if __name__ == "__main__":
    main()
