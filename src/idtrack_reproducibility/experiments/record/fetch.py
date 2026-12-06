"""Experiment `record`: the one file it fetches, NCBI's gene2pubmed (docs/experiments/record.md, "The tables read").

Usage: python -m idtrack_reproducibility.experiments.record.fetch [--force]

Writes `experiments/record/raw/gene2pubmed.gz` as served and appends its row to `raw/index.tsv` (path, url, what was
asked, the time, status, bytes, sha256, the server's Last-Modified). A stored file is never fetched again, overwritten
or removed: without `--force` the step does nothing when the file is there; with it, the file is fetched again under
the name `gene2pubmed.<UTC time>.gz` beside the first, with its own row. The file is written as
`idtrack_reproducibility.rawfile` says: under a temporary name of its own, then renamed, never into a file that is
there. A failed attempt (an error answer, a transfer that broke off, a body shorter than its announced length) is kept
under its own name, `<name>.failed-<time>`, with a row `failed: <why>`, and the step stops with an error: the file's
name is never given to a cut body. A file of the fetch found under its name without its row (a run stopped between the
two) is recorded from its bytes and not asked again. A generic client name, one connection.
"""
import argparse
import datetime
import hashlib
import os
import re
import urllib.error
import urllib.request

from idtrack_reproducibility import rawfile
from idtrack_reproducibility.experiments.record import history as HI

URL = "https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2pubmed.gz"
COLUMNS = ["path", "url", "asked", "fetched_at", "status", "bytes", "sha256", "last_modified"]
ASKED = "the whole file (GET)"
STORED_NAME = re.compile(r"gene2pubmed(\.\d{8}T\d{6}Z)?\.gz")  # the names the fetch gives the file


def _append(raw, row):
    rawfile.append_row(os.path.join(raw, "index.tsv"), "\t".join(str(row.get(c, "")) for c in COLUMNS),
                       "\t".join(COLUMNS))


def recover(raw, url=URL):
    """Record every file of the fetch found under its name without its row (a run stopped between `publish` and the
    row) from its bytes; return their names."""
    have = {r["path"] for r in rawfile.table_rows(os.path.join(raw, "index.tsv"))[1] if r.get("status") == "complete"}
    out = []
    for name in sorted(os.listdir(raw)):
        if STORED_NAME.fullmatch(name) and name not in have:
            got = rawfile.found(os.path.join(raw, name))
            _append(raw, dict(path=name, url=url, asked=ASKED, fetched_at=got["time"].strftime("%Y-%m-%dT%H:%M:%SZ"),
                              status="complete", bytes=got["bytes"], sha256=got["sha256"]))
            out.append(name)
    return out


def fetch(raw, name, url=URL):
    now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    path = os.path.join(raw, name)
    req = urllib.request.Request(url, headers={"User-Agent": "python-urllib"})
    h, n, part, last, status = hashlib.sha256(), 0, None, "", 0
    try:
        with urllib.request.urlopen(req, timeout=600) as r, rawfile.create(path) as fo:
            part = fo.name
            last = r.headers.get("Last-Modified", "")
            status = r.status
            while True:
                b = r.read(1 << 20)
                if not b:
                    break
                h.update(b)
                n += len(b)
                fo.write(b)
            rawfile.check_whole(r)  # a body cut short: a failed attempt
    except Exception as e:  # noqa: BLE001 - a failed attempt is kept under its own name, recorded, and stops the step
        why = " ".join(f"{type(e).__name__}: {e}".split())[:300]
        failed = f"{path}.failed-{now.replace(':', '')}"
        if part is not None:
            kept = rawfile.keep(part, failed)
        elif isinstance(e, urllib.error.HTTPError):
            body = e.read()
            kept, n, h = rawfile.write_kept(failed, body), len(body), hashlib.sha256(body)
        else:
            kept = None
        _append(raw, dict(path=os.path.relpath(kept, raw) if kept else "", url=url, asked=ASKED, fetched_at=now,
                          status=f"failed: {why}", bytes=n, sha256=h.hexdigest() if kept else "", last_modified=last))
        raise SystemExit(f"{url}: not fetched ({why}); what came is kept as {kept}") from None
    rawfile.publish(part, path)
    _append(raw, dict(path=name, url=url, asked=ASKED, fetched_at=now,
                      status="complete" if status == 200 else str(status), bytes=n, sha256=h.hexdigest(),
                      last_modified=last))
    return path


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--force", action="store_true", help="fetch again, beside the stored file")
    a = ap.parse_args(argv)
    raw = HI.out_dir("record", "raw")
    for name in recover(raw):
        print(f"{name}: found without its row, recorded from its bytes")
    if os.path.exists(os.path.join(raw, "gene2pubmed.gz")) and not a.force:
        print("gene2pubmed.gz is stored; nothing to fetch")
        return
    name = "gene2pubmed.gz" if not os.path.exists(os.path.join(raw, "gene2pubmed.gz")) else \
        "gene2pubmed." + datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%dT%H%M%SZ") + ".gz"
    print(fetch(raw, name))


if __name__ == "__main__":
    main()
