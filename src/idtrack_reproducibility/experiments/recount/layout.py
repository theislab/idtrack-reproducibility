"""Where the recount experiment's files lie in the data root (docs/experiments/recount.md, "Files").

    <root>/experiments/recount/
        raw/                       the store: every fetched file, kept for good (store.py), INDEX.tsv
        reference/<assembly>/      the genome-only aligner index of an assembly (rebuildable from raw/)
        reads/<library>/           the reads with their corrected barcode and molecular identifier (rebuildable)
        align/<library>/           the one alignment of a library to its assembly (rebuildable)
        assign/<library>/<alignment>/<rule>/<release>.parquet  per read: its genes under a release (rebuildable)
        molecules/<library>/<alignment>/<rule>/<release>.parquet  per molecule: its genes (the stored product)
        genes/<assembly>/<release>.parquet  the genes of a release's GTF (rebuildable from raw/)
        routes/<library>/<a>_<b>/<route>.tsv  each route's answer for the genes of release a at release b
        truth/<library>/<alignment>/<rule>/<a>_<b>/  the truth table, the classes and the scores of the routes
        costs/<library>.tsv        counting again against converting
        logs/                      the steps' measurements (time, memory, bytes)
"""
import os

from idtrack_reproducibility import config as CFG


def base():
    return os.path.join(CFG.get().root, "experiments", "recount")


def raw():
    return os.path.join(base(), "raw")


def path(*parts):
    p = os.path.join(base(), *[str(x) for x in parts])
    return p
