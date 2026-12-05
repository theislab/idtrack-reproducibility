"""The inputs of the task `network`, once, into `raw/network/` (docs/experiments/crossmodal.md, `network`).

    python -m idtrack_reproducibility.experiments.crossmodal.network.fetch

The download site's listing (`frame/download_listing.html`) names the versions served per organism (a folder
`protein.info.v<version>/`); each version's listing of protein tables names the organisms it holds. For every version
and every organism of `common.TAXON` it holds: `protein.info`, `protein.sequences`, `protein.aliases` and
`protein.links` (`string/<taxon>.protein.<kind>.v<version>.<ext>`). Then the target release's translations of the
organisms beyond human and mouse (whose translations the connected experiment's store holds).
"""
import re
import sys

import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal import store
from idtrack_reproducibility.experiments.crossmodal.proteomes import sequence as SQ

TASK = "network"
BASE = "https://stringdb-downloads.org/download/"
KINDS = (("info", "txt.gz"), ("sequences", "fa.gz"), ("aliases", "txt.gz"), ("links", "txt.gz"))


def versions():
    p = store.fetch(TASK, BASE, "frame/download_listing.html")
    return sorted(set(re.findall(r'href="protein\.info\.v(\d+\.\d+)/"', open(p).read())), key=lambda v: float(v))


def tables():
    """[(version, organism)] of the tables the site serves (from the stored listings)."""
    out = []
    for v in versions():
        p = store.fetch(TASK, f"{BASE}protein.info.v{v}/", f"frame/protein.info.v{v}_listing.html")
        held = set(re.findall(r'href="(\d+)\.protein\.info\.v', open(p).read()))
        out += [(v, org) for org, tax in C.TAXON.items() if tax in held]
    return out


def path(v, organism, kind):
    ext = dict(KINDS)[kind]
    return f"string/{C.TAXON[organism]}.protein.{kind}.v{v}.{ext}"


def main(argv=None):
    tabs = tables()
    for v, org in tabs:
        for kind, ext in KINDS:
            name = f"{C.TAXON[org]}.protein.{kind}.v{v}.{ext}"
            store.fetch(TASK, f"{BASE}protein.{kind}.v{v}/{name}", path(v, org, kind))
        print(v, org, flush=True)
    for org in sorted({o for _, o in tabs} - set(SQ.CONNECTED_ORGANISMS)):
        SQ.fetch_translations(TASK, org, C.TARGET)
    C.write_tsv(pd.DataFrame(tabs, columns=["version", "organism"]), C.tables(TASK, "tables.tsv"))


if __name__ == "__main__":
    main(sys.argv[1:])
