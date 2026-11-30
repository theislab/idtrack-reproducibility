"""The inputs of the task `antibodies`, once, into `raw/antibodies/`.

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.antibodies.fetch [--trial <folder of an earlier trial's fetched files>]

The surface-protein panel of a public CITE-seq study of human blood (GEO series GSE164378: the antibodies' table with
the authors' Ensembl gene id per antibody; the 3' panel's protein and RNA feature lists, barcodes and cell metadata;
the leading parts of its protein and RNA count matrices, read by byte range, which hold whole cells because the
matrices are written cell by cell) and UniProt's list of CD designations (`cdlist.txt`). Files fetched before by a
trial of this task are taken in with their address (a byte range written in it), time and sha256 (`--trial`); a file
the store lacks is fetched from its address (a byte range as a `Range` header).
"""
import argparse
import csv
import os
import re

from idtrack_reproducibility.experiments.crossmodal import store as S

TASK = "antibodies"
GEO = "https://ftp.ncbi.nlm.nih.gov/geo"
FILES = [  # (stored path, address, byte range or None)
    ("hao2021/GSE164378_Antibody_HTO_info.xlsx", f"{GEO}/series/GSE164nnn/GSE164378/suppl/GSE164378_Antibody_HTO_info.xlsx", None),
    ("hao2021/GSM5008738_ADT_3P-features.tsv.gz", f"{GEO}/samples/GSM5008nnn/GSM5008738/suppl/GSM5008738_ADT_3P-features.tsv.gz", None),
    ("hao2021/GSM5008737_RNA_3P-features.tsv.gz", f"{GEO}/samples/GSM5008nnn/GSM5008737/suppl/GSM5008737_RNA_3P-features.tsv.gz", None),
    ("hao2021/GSE164378_sc.meta.data_3P.csv.gz", f"{GEO}/series/GSE164nnn/GSE164378/suppl/GSE164378_sc.meta.data_3P.csv.gz", None),
    ("hao2021/GSM5008737_RNA_3P-barcodes.tsv.gz", f"{GEO}/samples/GSM5008nnn/GSM5008737/suppl/GSM5008737_RNA_3P-barcodes.tsv.gz", None),
    ("hao2021/GSM5008738_ADT_3P-matrix.mtx.gz.first20MB", f"{GEO}/samples/GSM5008nnn/GSM5008738/suppl/GSM5008738_ADT_3P-matrix.mtx.gz", "bytes=0-20971519"),
    ("hao2021/GSM5008737_RNA_3P-matrix.mtx.gz.first160MB", f"{GEO}/samples/GSM5008nnn/GSM5008737/suppl/GSM5008737_RNA_3P-matrix.mtx.gz", "bytes=0-167772159"),
    ("uniprot/cdlist.txt", "https://ftp.ebi.ac.uk/pub/databases/uniprot/current_release/knowledgebase/complete/docs/cdlist.txt", None),
]


def import_trial(folder):
    wanted = {p for p, _, _ in FILES}
    with open(os.path.join(folder, "SOURCES.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["path"] in wanted and r["http_status"] in ("200", "206"):
                S.import_local(TASK, r["path"], os.path.join(folder, r["path"]), r["address"], r["time"],
                               r["sha256"])


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--trial")
    a = ap.parse_args(argv)
    if a.trial:
        import_trial(a.trial)
    for path, url, rng in FILES:
        S.fetch(TASK, url, path, headers={"Range": rng} if rng else None)
    print("stored:", sorted(S.read_index(TASK)))


if __name__ == "__main__":
    main()
