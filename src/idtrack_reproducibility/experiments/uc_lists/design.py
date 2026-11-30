"""The design (`design.toml`), the fold, the layout of the experiment's data and small shared readers."""
import csv
import gzip
import hashlib
import os
import tomllib

HERE = os.path.dirname(os.path.abspath(__file__))
DESIGN = os.path.join(HERE, "design.toml")
FOLD_SALT = "idtrack-fold-2026-11-30:"
ORGANISMS = ("homo_sapiens", "mus_musculus")


def design(path=DESIGN):
    with open(path, "rb") as fh:
        return tomllib.load(fh)


def checksum(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def fold_of(unit):
    """`open` or `sealed`: the sealed fold of the addendum's point 1 (a series by its accession, a list by its
    checksum)."""
    return "sealed" if int(hashlib.sha256((FOLD_SALT + unit).encode()).hexdigest()[:8], 16) % 2 == 1 else "open"


def area(data, *parts):
    """`<data>/experiments/uc_lists/<parts>` (the experiment's area of a data root)."""
    return os.path.join(data, "experiments", "uc_lists", *parts)


def derived(data, *parts):
    p = area(data, "derived", *parts)
    os.makedirs(os.path.dirname(p) if os.path.splitext(p)[1] else p, exist_ok=True)
    return p


def write_tsv(path, rows, cols=None):
    """Write rows (dicts) as a tab-separated file, gzipped when the name ends in .gz, atomically."""
    rows = list(rows)
    cols = cols or (list(rows[0].keys()) if rows else [])
    os.makedirs(os.path.dirname(path), exist_ok=True)
    op = gzip.open if path.endswith(".gz") else open
    with op(path + ".part", "wt", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    os.replace(path + ".part", path)
    return path


def read_tsv(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def genes_table(truth, organism, release):
    """Ensembl's gene table of a release from the truth store: a list of dicts (gene_id, gene_version, gene_name,
    gene_biotype, seqname, start, end, strand, region)."""
    return read_tsv(os.path.join(truth, organism, "gtf", f"genes_{release}.tsv.gz"))
