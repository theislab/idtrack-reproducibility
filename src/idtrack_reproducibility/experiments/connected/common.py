"""What every step of the connected experiment shares: where its files are, the databases studied, small readers."""
import gzip
import io
import os

import pandas as pd

from idtrack_reproducibility import config as CFG

ORGANISMS = ("homo_sapiens", "mus_musculus")
LAST_RELEASE = 115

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
    "homo_sapiens": "release-115/fasta/homo_sapiens/pep/Homo_sapiens.GRCh38.pep.all.fa.gz",
    "mus_musculus": "release-115/fasta/mus_musculus/pep/Mus_musculus.GRCm39.pep.all.fa.gz",
}


def root():
    """The experiment's folder in the data root."""
    return os.path.join(CFG.get().root, "experiments", "connected")


def raw_dir():
    return os.path.join(root(), "raw")


def derived_dir(*parts):
    d = os.path.join(root(), "derived", *parts)
    os.makedirs(d, exist_ok=True)
    return d


def truth_dir():
    """The truth folder of the data root (read only): the authorities' files fetched for the benchmarks."""
    t = os.environ.get("IDTRACK_REPRO_TRUTH")
    return t if t else os.path.join(CFG.get().root, "truth")


def truth_file(*parts):
    return os.path.join(truth_dir(), *parts)


def open_text(path):
    """A text handle on a file, gunzipped when its name ends with .gz."""
    if path.endswith(".gz"):
        return io.TextIOWrapper(gzip.open(path, "rb"), encoding="utf-8", errors="replace")
    return open(path, encoding="utf-8", errors="replace")


def write_tsv(df, path):
    tmp = path + ".tmp"
    df.to_csv(tmp, sep="\t", index=False, compression="gzip" if path.endswith(".gz") else None)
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


FOLD_SALT = "idtrack-fold-2026-11-30:"


def fold(unit):
    """The half of the development data a unit belongs to: ``sealed`` or ``open`` (the paper's salted hash; the unit
    of this experiment is the identifier string as the graph holds it). IDTrack's accuracy is read on ``open`` only
    until the package is frozen; the instrument's own controls, which use no answer of IDTrack, use both halves."""
    import hashlib

    digest = hashlib.sha256((FOLD_SALT + unit).encode()).hexdigest()
    return "sealed" if int(digest[:8], 16) % 2 == 1 else "open"
