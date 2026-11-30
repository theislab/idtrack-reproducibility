"""Fetch the compendium's files into the store, once (store.py; sources.py lists them).

    python -m idtrack_reproducibility.experiments.expression_twice.fetch [--kinds notes,samples,median,gtf,tpm]

A file already stored is not asked again; a large file stopped half way resumes from its `.part`. Exits 1 when a file
is still missing after the pass.
"""
import argparse
import sys

import requests

from idtrack_reproducibility.experiments.expression_twice import sources, store


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--kinds", default="notes,samples,median,gtf,homologies,tpm")
    a = ap.parse_args(argv)
    s = requests.Session()
    missing = []
    for url in sources.urls(tuple(a.kinds.split(","))):
        row = store.fetch(url, session=s, log=lambda m: print(m, flush=True))
        if row.get("status") != "complete":
            missing.append(url)
    for url in missing:
        print("missing:", url, flush=True)
    return 1 if missing else 0


if __name__ == "__main__":
    sys.exit(main())
