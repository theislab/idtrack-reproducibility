"""Where the experiment reads and writes.

- The data root (read): the configuration's `truth/homo_sapiens/`: Ensembl's gene and transcript tables of every
  release (`gtf/genes_<release>.tsv.gz`, `gtf/tx_<release>.tsv.gz`), Ensembl's history table of the target
  release (`core/homo_sapiens_core_<target>_38.stable_id_event.txt.gz`), HGNC's complete set and NCBI's gene_info.
- The store (written): `$IDTRACK_UC_LNCRNA_STORE`, else `<experiments>/uc_lncrna/` of the data root:
  `raw/` (every fetched or imported file as it came, `raw/index.jsonl`), `tables/` (what is read from the papers and
  the files, independent of IDTrack), `routes/` (the answers of the routes that are not IDTrack), `answers/<label>/`
  (IDTrack's answers, named by the package's version), `scores/<label>/` (the scoring of all routes),
  `signatures/<label>/` (the end-to-end computation of published signatures).
"""
import os

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.target import TARGET

ORGANISM = "homo_sapiens"
SNAPSHOT = TARGET  # the release every answer is read at: the target release (target.py)
# the target release's transcript sequences in the store (raw/): Ensembl's cDNA and non-coding RNA files
FASTAS = (f"ensembl/release-{SNAPSHOT}/Homo_sapiens.GRCh38.cdna.all.fa.gz",
          f"ensembl/release-{SNAPSHOT}/Homo_sapiens.GRCh38.ncrna.fa.gz")


def store(*parts):
    base = os.environ.get("IDTRACK_UC_LNCRNA_STORE") or os.path.join(CFG.get().experiments, "uc_lncrna")
    return os.path.join(base, *parts)


def raw(*parts):
    return store("raw", *parts)


def tables(*parts):
    return store("tables", *parts)


def routes(*parts):
    return store("routes", *parts)


def answers(label, *parts):
    return store("answers", label, *parts)


def scores(label, *parts):
    return store("scores", label, *parts)


def signatures(label, *parts):
    return store("signatures", label, *parts)


def truth(*parts):
    return os.path.join(CFG.get().truth, ORGANISM, *parts)


def gene_table(release):
    return truth("gtf", f"genes_{release}.tsv.gz")


def tx_table(release):
    return truth("gtf", f"tx_{release}.tsv.gz")


def history_table():
    return truth("core", f"homo_sapiens_core_{SNAPSHOT}_38.stable_id_event.txt.gz")


HGNC_CURRENT = ("hgnc", "hgnc_complete_set.txt")
NCBI_GENE_INFO = ("ncbi", "Homo_sapiens.gene_info.gz")


def ensure(path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    return path
