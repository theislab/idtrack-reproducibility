"""The roster (`roster.tsv`) and the design (`design.toml`) of the experiment, as fixed before any list was dated."""
import csv
import hashlib
import os
import tomllib

from idtrack_reproducibility.target import TARGET

HERE = os.path.dirname(os.path.abspath(__file__))
ROSTER = os.path.join(HERE, "roster.tsv")
DESIGN = os.path.join(HERE, "design.toml")
DATASETS = ("tenx_hg19_110", "tenx_grch38_300", "tenx_grch38_2020a")  # datasets.DATASETS
# The lists whose tokens IDTrack's answers and the scoring read (answers.VOCABS, the tables beside them, the vendor
# lists): each must be stored for those steps to read it, so the fetch ends non-zero where one cannot be had.
SCORED = ("gf_v1", "gf_v2", "gf_v2_dict", "scgpt_vocab", "scgpt_gene_info", "scfoundation", "nicheformer", "tahoe_x1",
          "uce", "cellfm", "hlca_scarches", "celltypist_immune_low", "gene2vec") + DATASETS


def read(path=ROSTER):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def design(path=DESIGN):
    """The design, with the target release (`target.py`) as the last release scanned (`[releases] last`) and as the
    last of the coverage's releases (`[coverage] releases`)."""
    with open(path, "rb") as fh:
        d = tomllib.load(fh)
    d["releases"]["last"] = TARGET
    d["coverage"]["releases"] = list(d["coverage"]["releases"]) + [TARGET]
    return d


def checksum(path):
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()
