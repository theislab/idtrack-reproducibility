"""The roster (`roster.tsv`) and the design (`design.toml`) of the experiment, as fixed before any list was dated."""
import csv
import hashlib
import os
import tomllib

from idtrack_reproducibility.target import TARGET

HERE = os.path.dirname(os.path.abspath(__file__))
ROSTER = os.path.join(HERE, "roster.tsv")
DESIGN = os.path.join(HERE, "design.toml")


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
