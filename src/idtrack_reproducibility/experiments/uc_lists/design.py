"""The design (`design.toml`), the fold, the layout of the experiment's data and small shared readers."""
import csv
import gzip
import hashlib
import io
import os
import tomllib

HERE = os.path.dirname(os.path.abspath(__file__))
DESIGN = os.path.join(HERE, "design.toml")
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
    """`open` or `sealed`: the shared fold (`experiments.fold`; a series by its accession, a list by its checksum)."""
    from idtrack_reproducibility.experiments.fold import fold
    return fold(unit)


def experiments():
    """The experiments' location of the data root (the configuration's `experiments`)."""
    from idtrack_reproducibility import config as CFG
    return CFG.get().experiments


def truth():
    """The benchmarks' truth (the configuration's `truth`; read only)."""
    from idtrack_reproducibility import config as CFG
    return CFG.get().truth


def other(experiment, *parts):
    """A path in another experiment's folder (read only)."""
    return os.path.join(experiments(), experiment, *parts)


def area(*parts):
    """`<experiments>/uc_lists/<parts>`: the experiment's folder, the only place its steps write."""
    return os.path.join(experiments(), "uc_lists", *parts)


def derived(*parts):
    p = area("derived", *parts)
    os.makedirs(os.path.dirname(p) if os.path.splitext(p)[1] else p, exist_ok=True)
    return p


def answers(label, organism, *parts):
    """`derived/answers/idtrack_<label>/<organism>/<parts>`: IDTrack's answers and datings of one organism's inputs,
    the files its unit of the step `answers` writes and declares."""
    return derived("answers", f"idtrack_{label}", organism, *parts)


def write_tsv(path, rows, cols=None):
    """Write rows (dicts) as a tab-separated file, gzipped when the name ends in .gz, atomically."""
    rows = list(rows)
    cols = cols or (list(rows[0].keys()) if rows else [])
    os.makedirs(os.path.dirname(path), exist_ok=True)
    # a gzip header without the time of writing: the same rows give the same bytes
    op = (lambda p, m, newline: io.TextIOWrapper(gzip.GzipFile(p, "wb", mtime=0), newline=newline)) \
        if path.endswith(".gz") else open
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
