"""What every step of the connected experiment shares: where its files are, the databases studied, small readers."""
import gzip
import io
import os

import pandas as pd

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.target import TARGET

ORGANISMS = ("homo_sapiens", "mus_musculus")
LAST_RELEASE = TARGET  # the last release read: the target (target.py)

# The databases studied, by family: the names under which Ensembl attached them over the releases (a database renamed
# between releases is one family). Read from the graphs' own database names (`API.external_databases`).
FAMILIES = {
    "uniprot_reviewed": ("Uniprot/SWISSPROT", "UniProtKB/Swiss-Prot"),
    "uniprot_unreviewed": ("Uniprot/SPTREMBL", "UniProtKB/TrEMBL"),
    "ncbi_gene": ("EntrezGene",),
    "refseq_protein": ("RefSeq_peptide", "RefSeq peptide"),
    "refseq_protein_predicted": ("RefSeq_peptide_predicted",),
}
DATABASE_FAMILY = {db: fam for fam, dbs in FAMILIES.items() for db in dbs}
PROTEIN_FAMILIES = ("uniprot_reviewed", "uniprot_unreviewed", "refseq_protein", "refseq_protein_predicted")
UNIPROT_FAMILIES = ("uniprot_reviewed", "uniprot_unreviewed")
REFSEQ_FAMILIES = ("refseq_protein", "refseq_protein_predicted")

TAXON = {"homo_sapiens": 9606, "mus_musculus": 10090}
ENSEMBL_PEP = {
    "homo_sapiens": f"release-{TARGET}/fasta/homo_sapiens/pep/Homo_sapiens.GRCh38.pep.all.fa.gz",
    "mus_musculus": f"release-{TARGET}/fasta/mus_musculus/pep/Mus_musculus.GRCm39.pep.all.fa.gz",
}


def root():
    """The experiment's folder in the data root."""
    return os.path.join(CFG.get().experiments, "connected")


def raw_dir():
    return os.path.join(root(), "raw")


def derived_dir(*parts):
    d = os.path.join(root(), "derived", *parts)
    os.makedirs(d, exist_ok=True)
    return d


def truth_dir():
    """The truth folder of the data root (read only): the authorities' files fetched for the benchmarks."""
    return CFG.get().truth


def truth_file(*parts):
    return os.path.join(truth_dir(), *parts)


def open_text(path):
    """A text handle on a file, gunzipped when its name ends with .gz."""
    if path.endswith(".gz"):
        return io.TextIOWrapper(gzip.open(path, "rb"), encoding="utf-8", errors="replace")
    return open(path, encoding="utf-8", errors="replace")


def write_tsv(df, path):
    """A table written as TSV, gzipped where the name ends with .gz with no time in the gzip header (``mtime`` 0), so
    that the same table is the same bytes whenever it is written; written beside and moved into place."""
    tmp = path + ".tmp"
    df.to_csv(tmp, sep="\t", index=False,
              compression={"method": "gzip", "mtime": 0} if path.endswith(".gz") else None)
    os.replace(tmp, path)
    return path


def read_tsv(path, **kw):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, **kw)


def base_id(ensembl_id):
    """An Ensembl stable id without its version."""
    return ensembl_id.split(".")[0] if ensembl_id else ensembl_id


def split_set(text):
    return frozenset(x for x in text.split(";") if x) if isinstance(text, str) else frozenset()


def join_set(items):
    return ";".join(sorted(set(items)))

