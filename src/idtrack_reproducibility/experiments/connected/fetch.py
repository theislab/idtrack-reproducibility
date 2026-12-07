"""The files the truths need that the data root does not already hold, fetched once into the store (``store``).

The data root's truth folder already holds UniProt's lists of secondary and deleted accessions and its table of
cross-references per organism, NCBI's gene history, ``gene2ensembl`` and ``gene2refseq`` per organism, RefSeq's
catalogue and Ensembl's BioMart tables of the target release (``truth/``); they are read there and not fetched again.
This step fetches Ensembl's translations of the last release (``pep.all``, with the release folder's ``CHECKSUMS``).
Sequences of single accessions and the services' answers are fetched by ``sequence`` and ``services``.

    python -m idtrack_reproducibility.experiments.connected.fetch [organism ...]
    python -m idtrack_reproducibility.experiments.connected.fetch support

``support`` fetches the files of the two data types measured on the same cell lines, and the platform table that
``kinds`` reads (``SUPPORT``): figshare's search for DepMap's releases and the file list of DepMap Public 24Q4, that
release's README, model table and RNA table (by file id), its guide map, the CCLE proteomics table of the Gygi lab,
the DepMap portal's listing of its downloads, and GEO's annotation of the platform GPL570.
"""
import json
import sys

from idtrack_reproducibility.experiments.connected import common as C
from idtrack_reproducibility.experiments.connected import store

ENSEMBL = "https://ftp.ensembl.org/pub/"
FIGSHARE = "https://ndownloader.figshare.com/files/"
# (address, stored path, request): the support files, in the order they were first fetched.
SUPPORT = [
    ("https://api.figshare.com/v2/articles/search", "ccle/figshare/search_depmap_public.json",
     dict(method="POST", data=json.dumps({"search_for": "DepMap Public", "page_size": 50}))),
    ("https://api.figshare.com/v2/articles/27993248/files", "ccle/figshare/depmap_24q4_files.json",
     dict(params={"page_size": 200})),
    (FIGSHARE + "51065795", "ccle/depmap_24q4/README.txt", {}),
    (FIGSHARE + "51065297", "ccle/depmap_24q4/Model.csv", {}),
    (FIGSHARE + "51065489", "ccle/depmap_24q4/OmicsExpressionProteinCodingGenesTPMLogp1.csv", {}),
    ("https://gygi.hms.harvard.edu/data/ccle/protein_quant_current_normalized.csv.gz",
     "ccle/gygi/protein_quant_current_normalized.csv.gz", {}),
    ("https://depmap.org/portal/api/download/files", "ccle/depmap/download_files_listing.csv", {}),
    (FIGSHARE + "51063575", "ccle/depmap_24q4/AvanaGuideMap.csv", {}),
    ("https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz", "geo/GPL570/GPL570.annot.gz",
     {}),
]


def ensembl_peptides(organism):
    path = C.ENSEMBL_PEP[organism]
    folder = path.rsplit("/", 1)[0]
    for url, where in ((ENSEMBL + folder + "/CHECKSUMS", "ensembl/" + folder + "/CHECKSUMS"),
                       (ENSEMBL + path, "ensembl/" + path)):
        got = store.needed(store.fetch(url, where), where, url)  # both are outputs of the step
    return got


def support():
    for url, path, kw in SUPPORT:
        print(path, store.needed(store.fetch(url, path, **kw), path, url), flush=True)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if argv[:1] == ["support"]:
        return support()
    for organism in argv or C.ORGANISMS:
        print(organism, ensembl_peptides(organism))


if __name__ == "__main__":
    main()
