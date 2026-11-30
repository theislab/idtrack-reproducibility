"""Where the experiment reads and writes.

- The data root (read): the configuration's `truth/homo_sapiens/` (HGNC's complete set and withdrawn file, NCBI's
  gene_info and gene_history) and `families/d/inputs/` (the marker databases, Ensembl's release dates).
- The store (written): `$IDTRACK_KNOWLEDGE_STORE`, else the configuration's `experiments` location's `knowledge/`:
  `raw/` (every fetched file as fetched, `raw/index.tsv`), `tables/` (parsed entries and truths), `updaters/` (the
  symbol updaters' answers), `answers/<idtrack version>/` (IDTrack's answers), `scores/<idtrack version>/`.
"""
import os

from idtrack_reproducibility import config as CFG


def root():
    return CFG.get().root


def truth(*parts):
    return os.path.join(CFG.get().truth, "homo_sapiens", *parts)


def d_inputs(*parts):
    return os.path.join(CFG.get().families, "d", "inputs", *parts)


def store(*parts):
    base = os.environ.get("IDTRACK_KNOWLEDGE_STORE") or os.path.join(CFG.get().experiments, "knowledge")
    return os.path.join(base, *parts)


def raw(*parts):
    return store("raw", *parts)


def tables(*parts):
    return store("tables", *parts)


def updaters(*parts):
    return store("updaters", *parts)


def answers(version, *parts):
    return store("answers", version, *parts)


def scores(version, *parts):
    return store("scores", version, *parts)


HGNC_CURRENT = ("hgnc", "hgnc_complete_set.txt")
HGNC_WITHDRAWN = ("hgnc", "withdrawn.txt")
NCBI_GENE_INFO = ("ncbi", "Homo_sapiens.gene_info.gz")
NCBI_GENE_HISTORY = ("ncbi", "gene_history.tsv.gz")
