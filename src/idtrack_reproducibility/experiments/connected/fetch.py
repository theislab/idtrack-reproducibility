"""The files the truths need that the data root does not already hold, fetched once into the store (``store``).

The data root's truth folder already holds UniProt's lists of secondary and deleted accessions and its table of
cross-references per organism, NCBI's gene history, ``gene2ensembl`` and ``gene2refseq`` per organism, RefSeq's
catalogue and Ensembl's BioMart tables of release 115 (``truth/``); they are read there and not fetched again. This
step fetches Ensembl's translations of the last release (``pep.all``, with the release folder's ``CHECKSUMS``).
Sequences of single accessions and the services' answers are fetched by ``sequence`` and ``services``.

    python -m idtrack_reproducibility.experiments.connected.fetch [organism ...]
"""
import sys

from idtrack_reproducibility.experiments.connected import common as C
from idtrack_reproducibility.experiments.connected import store

ENSEMBL = "https://ftp.ensembl.org/pub/"


def ensembl_peptides(organism):
    path = C.ENSEMBL_PEP[organism]
    folder = path.rsplit("/", 1)[0]
    store.fetch(ENSEMBL + folder + "/CHECKSUMS", "ensembl/" + folder + "/CHECKSUMS")
    return store.fetch(ENSEMBL + path, "ensembl/" + path)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    for organism in argv or C.ORGANISMS:
        print(organism, ensembl_peptides(organism))


if __name__ == "__main__":
    main()
