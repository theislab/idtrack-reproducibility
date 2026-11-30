"""Where the recount experiment's files lie in the data root (docs/experiments/recount.md, "Files").

    <root>/experiments/recount/
        raw/                       the store: every fetched file, kept for good (store.py), INDEX.tsv
        reference/<assembly>/      the aligner's index of an assembly's genome, pseudoautosomal copies masked
        reads/<library>/           the reads with their corrected barcode and molecular identifier
        align/<library>/<alignment>/  the one alignment of a library to an assembly (`<alignment>`: the assembly)
        assign/<library>/<alignment>/<rule>/<release>.parquet  per read: its genes under a release
        assign/<library>/<alignment>/classes/<release>.parquet  per read: exonic, intronic, antisense, intergenic
        molecules/<library>/<alignment>/<rule>/<release>.parquet  per molecule: its genes (the stored product)
        molecules/<library>/<alignment>/cells.tsv  the called cells of the alignment
        genes/<assembly>/<release>.{genes,exons,tx}.parquet  the genes of a release's GTF
        routes/<organism>/<a>_<b>/<route>.tsv  each route's answer for every gene of release a at release b
        truth/<library>/<rule>/<a>_<b>/  the truth table, the classes and the scores of the routes
        vendor/<library>.json      the check against the vendor's own files of the library
        costs/<library>.tsv        counting again against converting
        tables/                    the report's tables, made from the scores (tables.py)
        logs/                      the steps' measurements (time, memory, bytes)

The pilot's own alignments (`align/pbmc_1k_v3/genome`, `genome_sjunion`, the subsamples `genome_every30*`) and what
was made from them keep their names.
"""
import os

from idtrack_reproducibility import config as CFG


def base():
    return os.path.join(CFG.get().root, "experiments", "recount")


def raw():
    return os.path.join(base(), "raw")


def path(*parts):
    return os.path.join(base(), *[str(x) for x in parts])
