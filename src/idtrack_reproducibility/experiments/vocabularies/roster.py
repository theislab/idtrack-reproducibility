"""The roster (`roster.tsv`) and the design (`design.toml`) of the experiment, as fixed before any list was dated."""
import csv
import hashlib
import os
import tomllib

HERE = os.path.dirname(os.path.abspath(__file__))
ROSTER = os.path.join(HERE, "roster.tsv")
DESIGN = os.path.join(HERE, "design.toml")


def read(path=ROSTER):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def design(path=DESIGN):
    with open(path, "rb") as fh:
        return tomllib.load(fh)


def checksum(path):
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()
