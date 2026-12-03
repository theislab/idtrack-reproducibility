"""Where the integration experiment keeps its files: `<experiments>/integration/` of the data root (the
configuration's location `experiments`), and the fixed files of this package (design.toml, tissues.tsv,
classes.tsv)."""
import hashlib
import os
import tomllib

from idtrack_reproducibility import config as CFG

HERE = os.path.dirname(os.path.abspath(__file__))
DESIGN = os.path.join(HERE, "design.toml")
TISSUES = os.path.join(HERE, "tissues.tsv")
CLASSES = os.path.join(HERE, "classes.tsv")


def root():
    return os.path.join(CFG.get().experiments, "integration")


def raw(*p):
    return os.path.join(root(), "raw", *p)


def frame(*p):
    return os.path.join(root(), "frame", *p)


def derived(*p):
    return os.path.join(root(), "derived", *p)


def sha256_file(path):
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def design():
    with open(DESIGN, "rb") as fh:
        return tomllib.load(fh)


def design_sha256():
    return sha256_file(DESIGN)
