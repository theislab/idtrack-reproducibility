"""Where the experiment reads and writes.

- Read: the data root's `truth/homo_sapiens/` (HGNC's complete set, NCBI's gene_info, gene_history and gene2ensembl,
  Ensembl's per-release gene and transcript tables and the history tables of the target release), the
  `authority_record` experiment's tables (NCBI's dated official symbols) and the `knowledge` experiment's store (the
  association catalogue's file and HGNC's quarterly complete set of the target release, `knowledge.paths.
  hgnc_target_name`, as that experiment fetched them; `knowledge.fetch`).
- Written: the store, `$IDTRACK_UC_GWAS_STORE`, else the configuration's `experiments` location's `uc_gwas/`:
  `raw/` (every file this experiment fetched, as fetched, with `raw/index.tsv`), `tables/` (units, the variants'
  places), `routes/` (the answers of the routes without IDTrack), `answers/<version>/` (IDTrack's),
  `scores/<version>/`.
"""
import os

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments.knowledge import paths as KP
from idtrack_reproducibility.target import TARGET

ORG = "homo_sapiens"
CATALOGUE = "gwas-catalog-associations-full.zip"  # in the knowledge store's raw/


def root():
    return CFG.get().root


def truth(*parts):
    return os.path.join(CFG.get().truth, ORG, *parts)


def experiments(*parts):
    return os.path.join(CFG.get().experiments, *parts)


def knowledge_raw(*parts):
    base = os.environ.get("IDTRACK_KNOWLEDGE_STORE") or experiments("knowledge")
    return os.path.join(base, "raw", *parts)


def hgnc_target():
    """HGNC's quarterly complete set of the target release, in the knowledge store's raw/."""
    return KP.hgnc_target_path()


def authority_tables(*parts):
    return experiments("authority_record", "tables", *parts)


def store(*parts):
    base = os.environ.get("IDTRACK_UC_GWAS_STORE") or experiments("uc_gwas")
    return os.path.join(base, *parts)


def raw(*parts):
    return store("raw", *parts)


def tables(*parts):
    return store("tables", *parts)


def routes(*parts):
    return store("routes", *parts)


def answers(version, *parts):
    return store("answers", version, *parts)


def scores(version, *parts):
    return store("scores", version, *parts)
