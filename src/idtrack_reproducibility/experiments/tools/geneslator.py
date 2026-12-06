"""Geneslator's databases of its record, fetched once into the store (docs/experiments/tools.md, "What is stored").

Usage: python -m idtrack_reproducibility.experiments.tools.geneslator [--organisms <o,...>]

The databases Geneslator's `mapIds` reads (`routes.geneslator`) are published as the files of one versioned record
(`RECORD`, Zenodo record 24408404, Geneslator's databases of 2026.11): its list of databases (`databases.json`) and
each organism's SQLite database (`org.<Genus>.db.sqlite`). Each is fetched once into
`<experiments>/tools/raw/geneslator/<version>/` under its file name, streamed into a part file and given its name when
complete; its MD5 is checked against the one the list gives; a row is appended to the folder's `index.jsonl`
(address, time, status, file, bytes, sha256, md5) and the response headers are kept in `<file>.headers`. A file that is
stored is not asked again. A file under its name without its row (a run stopped between the link and the row) is
whole (`idtrack_reproducibility.rawfile`): it is recorded from its bytes and its time, marked `recovered`, and not
asked again (its headers, written after the link, may be missing). The index is read and appended as `rawfile` says: a
row cut short by a stopped run stays a line of its own, and the reader leaves it out. One connection, a generic client
name, a pause between requests.
"""
import argparse
import datetime
import hashlib
import json
import os
import sys
import time

from idtrack_reproducibility import rawfile
from idtrack_reproducibility.experiments.tools import common as E
from idtrack_reproducibility.families.g import client as K

VERSION = "2026.11"
RECORD = "https://zenodo.org/api/records/24408404/files/"
DATABASES = {"homo_sapiens": "org.Hsapiens.db", "mus_musculus": "org.Mmusculus.db", "sus_scrofa": "org.Sscrofa.db"}
PAUSE = 2.0


def folder():
    return os.path.join(E.root(), "raw", "geneslator", VERSION)


def stored():
    out = {}
    for r in rawfile.jsonl_rows(os.path.join(folder(), "index.jsonl")):
        if r.get("http_status") == 200 and os.path.exists(os.path.join(folder(), r["file"])):
            out[r["file"]] = r
    return out


def _append(row):
    rawfile.append_row(os.path.join(folder(), "index.jsonl"), json.dumps(row))


def fetch(name, md5=None):
    """`name` of the record into the folder unless stored; the index row."""
    have = stored()
    if name in have:
        return have[name]
    dest = os.path.join(folder(), name)
    if os.path.exists(dest):  # whole, as it has its name (module docstring): recorded from its bytes
        got, m5 = rawfile.found(dest), hashlib.md5()
        with open(dest, "rb") as fh:
            for b in iter(lambda: fh.read(1 << 24), b""):
                m5.update(b)
        row = dict(url=f"{RECORD}{name}/content", asked_at=got["time"].strftime("%Y-%m-%dT%H:%M:%SZ"), http_status=200,
                   file=name, bytes=got["bytes"], sha256=got["sha256"], md5=m5.hexdigest(),
                   recovered="indexed from the stored file")
        _append(row)
        return row
    import requests
    os.makedirs(folder(), exist_ok=True)
    url = f"{RECORD}{name}/content"
    asked = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    part = os.path.join(folder(), f"{name}.part-{time.strftime('%Y%m%dT%H%M%S', time.gmtime())}")
    sha, m5, n = hashlib.sha256(), hashlib.md5(), 0
    with requests.get(url, headers={"User-Agent": K.USER_AGENT}, stream=True, timeout=K.TIMEOUT) as r:
        head = f"HTTP/1.1 {r.status_code} {r.reason}\n" + "".join(f"{k}: {v}\n" for k, v in r.headers.items())
        if r.status_code == 200:
            with open(part, "xb") as fh:
                for b in r.iter_content(1 << 20):
                    fh.write(b)
                    sha.update(b)
                    m5.update(b)
                    n += len(b)
    time.sleep(PAUSE)
    row = dict(url=url, asked_at=asked, http_status=r.status_code, file=name if r.status_code == 200 else "",
               bytes=n, sha256=sha.hexdigest(), md5=m5.hexdigest())
    if r.status_code == 200:
        if md5 and m5.hexdigest() != md5:
            raise SystemExit(f"{name}: md5 {m5.hexdigest()}, the record's list says {md5}; kept as {part}")
        os.link(part, os.path.join(folder(), name))  # never over an existing file
        os.unlink(part)
        with open(os.path.join(folder(), name + ".headers"), "x") as fh:
            fh.write(head)
    _append(row)
    return row


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--organisms", default=",".join(E.ORGANISMS))
    a = ap.parse_args(argv)
    row = fetch("databases.json")
    listing = {d["Name"]: d.get("MD5") for d in json.load(open(os.path.join(folder(), row["file"])))}
    for o in a.organisms.split(","):
        db = DATABASES[o]
        r = fetch(f"{db}.sqlite", listing.get(db))
        print(o, r["file"], r["bytes"], r["http_status"], flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
