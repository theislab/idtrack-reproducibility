"""Fetch the compendium's files into the store, once (store.py; sources.py lists them).

    python -m idtrack_reproducibility.experiments.expression_twice.fetch [--kinds notes,samples,median,gtf,tpm]

With `--verify`, checks every stored file of the bucket against the MD5 its stored listing gives. A file already
stored is not asked again; a large file stopped half way resumes from its `.part`. Exits 1 when a file
is still missing after the pass.
"""
import argparse
import base64
import hashlib
import json
import os
import sys

import requests

from idtrack_reproducibility.experiments.expression_twice import sources, store


def verify():
    """Each stored file of the bucket against the MD5 that the bucket's stored listing gives for it: (path, ok)."""
    listed = {}
    for prefix in sources.LISTED:
        with open(store.local(sources.LISTING.format(prefix=prefix))) as fh:
            for it in json.load(fh).get("items", []):
                listed[f"{sources.BUCKET}/{it['name']}"] = it.get("md5Hash")
    out = []
    for url, md5 in listed.items():
        row = store.complete_row(url)
        if not row or not md5:
            continue
        h = hashlib.md5()
        with open(os.path.join(store.raw(), row["path"]), "rb") as fh:
            for b in iter(lambda: fh.read(1 << 24), b""):
                h.update(b)
        out.append((row["path"], base64.b64encode(h.digest()).decode() == md5))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--kinds", default="notes,samples,median,gtf,homologies,tpm")
    ap.add_argument("--verify", action="store_true", help="check the stored files against the bucket's MD5s")
    a = ap.parse_args(argv)
    if a.verify:
        res = verify()
        for path, ok in res:
            print("ok " if ok else "BAD", path, flush=True)
        return 0 if res and all(ok for _, ok in res) else 1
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
