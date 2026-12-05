"""Experiment `record`: the one file it fetches, NCBI's gene2pubmed (docs/experiments/record.md, "The tables read").

Usage: python -m idtrack_reproducibility.experiments.record.fetch [--force]

Writes `experiments/record/raw/gene2pubmed.gz` as served and appends its row to `raw/index.tsv` (path, url, what was
asked, the time, status, bytes, sha256, the server's Last-Modified). A stored file is never fetched again, overwritten
or removed: without `--force` the step does nothing when the file is there; with it, the file is fetched again under
the name `gene2pubmed.<UTC time>.gz` beside the first, with its own row. The file is written as
`idtrack_reproducibility.rawfile` says: under a temporary name of its own, then renamed, never into a file that is
there. A generic client name, one connection.
"""
import argparse
import datetime
import hashlib
import os
import urllib.request

from idtrack_reproducibility import rawfile
from idtrack_reproducibility.experiments.record import history as HI

URL = "https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2pubmed.gz"
COLUMNS = ["path", "url", "asked", "fetched_at", "status", "bytes", "sha256", "last_modified"]


def fetch(raw, name, url=URL):
    now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    path = os.path.join(raw, name)
    req = urllib.request.Request(url, headers={"User-Agent": "python-urllib"})
    h = hashlib.sha256()
    with urllib.request.urlopen(req, timeout=600) as r, rawfile.create(path) as fo:
        last = r.headers.get("Last-Modified", "")
        status = r.status
        while True:
            b = r.read(1 << 20)
            if not b:
                break
            h.update(b)
            fo.write(b)
    rawfile.publish(fo.name, path)
    index = os.path.join(raw, "index.tsv")
    new = not os.path.exists(index)
    with open(index, "a") as fo:
        if new:
            fo.write("\t".join(COLUMNS) + "\n")
        row = dict(path=name, url=url, asked="the whole file (GET)", fetched_at=now,
                   status="complete" if status == 200 else str(status), bytes=os.path.getsize(path),
                   sha256=h.hexdigest(), last_modified=last)
        fo.write("\t".join(str(row[c]) for c in COLUMNS) + "\n")
    return path


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--force", action="store_true", help="fetch again, beside the stored file")
    a = ap.parse_args(argv)
    raw = HI.out_dir("record", "raw")
    if os.path.exists(os.path.join(raw, "gene2pubmed.gz")) and not a.force:
        print("gene2pubmed.gz is stored; nothing to fetch")
        return
    name = "gene2pubmed.gz" if not os.path.exists(os.path.join(raw, "gene2pubmed.gz")) else \
        "gene2pubmed." + datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ") + ".gz"
    print(fetch(raw, name))


if __name__ == "__main__":
    main()
