"""Fetch the gene lists of the roster into the experiment's store, once, and keep them as fetched.

    python -m idtrack_reproducibility.experiments.vocabularies.fetch --data <data root> [--imports <tsv>] [--only <ids>]

The store is `<data root>/experiments/vocabularies/raw/<list_id>/`, one folder per roster row, and an appended index
`raw/index.tsv` (`INDEX_COLUMNS`): the address, what was asked, the time, the bytes, the sha256, the server's
Last-Modified, the HTTP status and the file. A list whose index has a row with status 200 (or `imported`) is never
asked again. A failed or partial response is kept under its own name (`<file>.failed_<status>`, `<file>.head_<bytes>`)
and its row says so. Nothing in the store is overwritten or removed: every file is written as
`idtrack_reproducibility.rawfile` says, under a temporary name of its own and then renamed, and a name that is taken
gives a second copy the first free `<name>.2`, `<name>.3`, ... (`Store.put`).

`--imports` names files another fetch of the same address already holds (a TSV: list_id, local path, the address it
was fetched from, the time it was fetched): they are copied into the store with a row `imported`, so that no address
is fetched twice.

The client: a generic name (`USER_AGENT`), no contact; one request at a time; `PAUSE` seconds between two requests.
An archive whose roster `extract` says "streaming the archive's head" is read as a stream and the download stops once
the members whose names hold "vocab" have been read and a member larger than `HEAD_STOP_MEMBER` follows them (the
weights): the bytes read are kept as the partial response `<file>.head_<bytes>` and the members as files beside it.
"""
import argparse
import csv
import datetime
import hashlib
import os
import shutil
import tarfile
import time
import urllib.parse

import requests

from idtrack_reproducibility import rawfile
from idtrack_reproducibility.experiments.vocabularies import roster as roster_mod

USER_AGENT = "gene-id-benchmark-client/1.0"
PAUSE = 1.5
HEAD_STOP_MEMBER = 50_000_000
HEAD_MAX_BYTES = 1_000_000_000
INDEX_COLUMNS = ["list_id", "address", "asked", "time", "bytes", "sha256", "last_modified", "status", "file", "note"]


def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


def sha256_of(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


class Store:
    """The raw store of the experiment and its index."""

    def __init__(self, data_root):
        self.folder = os.path.join(data_root, "experiments", "vocabularies", "raw")
        os.makedirs(self.folder, exist_ok=True)
        self.index = os.path.join(self.folder, "index.tsv")
        if not os.path.exists(self.index):
            with open(self.index, "w") as fh:
                fh.write("\t".join(INDEX_COLUMNS) + "\n")

    def rows(self):
        with open(self.index) as fh:
            return list(csv.DictReader(fh, delimiter="\t"))

    def done(self, list_id):
        return any(r["list_id"] == list_id and r["status"] in ("200", "imported") for r in self.rows())

    def files(self, list_id):
        """The usable stored files of a list, as {file name: path}."""
        return {r["file"]: os.path.join(self.folder, list_id, r["file"]) for r in self.rows()
                if r["list_id"] == list_id and r["status"] in ("200", "imported", "member")}

    def add(self, **row):
        with open(self.index, "a") as fh:
            fh.write("\t".join(str(row.get(c, "")).replace("\t", " ") for c in INDEX_COLUMNS) + "\n")

    def put(self, list_id, name, blocks):
        """A new file of the list's folder from `blocks` (bytes), under `name` or, where that is taken, the first free
        `<name>.2`, `<name>.3`, ...: never written into a file that is there (`rawfile`). Returns its path."""
        folder = os.path.join(self.folder, list_id)
        os.makedirs(folder, exist_ok=True)
        path = os.path.join(folder, name)
        with rawfile.create(path) as fh:
            for b in blocks:
                fh.write(b)
        return rawfile.keep(fh.name, path)


def blocks_of(fh, size=1 << 22):
    """The bytes of an open binary file, block by block."""
    return iter(lambda: fh.read(size), b"")


def file_name(address):
    name = os.path.basename(urllib.parse.urlparse(address).path) or "index"
    return name


def import_file(store, list_id, path, address, fetched_at):
    with open(path, "rb") as src:
        dest = store.put(list_id, file_name(address) if address.startswith("http") else os.path.basename(path),
                         blocks_of(src))
    store.add(list_id=list_id, address=address, asked="imported from an earlier fetch of the same address", time=fetched_at,
              bytes=os.path.getsize(dest), sha256=sha256_of(dest), status="imported", file=os.path.basename(dest),
              note=f"copied {now()}")


def fetch_plain(session, store, list_id, address):
    t = now()
    r = session.get(address, timeout=(30, 600), stream=True, allow_redirects=True)
    name = file_name(address)
    dest = store.put(list_id, name if r.status_code == 200 else f"{name}.failed_{r.status_code}",
                     r.iter_content(1 << 20))
    store.add(list_id=list_id, address=address, asked="GET", time=t, bytes=os.path.getsize(dest), sha256=sha256_of(dest),
              last_modified=r.headers.get("Last-Modified", ""), status=r.status_code, file=os.path.basename(dest),
              note=r.url if r.url != address else "")
    return r.status_code


class _Tee:
    """A read-only stream that writes what it reads to a file and stops at a byte limit."""

    def __init__(self, raw, sink, limit):
        self.raw, self.sink, self.limit, self.n = raw, sink, limit, 0

    def read(self, size=-1):
        if self.n >= self.limit:
            return b""
        block = self.raw.read(size if size and size > 0 else 1 << 20)
        self.sink.write(block)
        self.n += len(block)
        return block


def fetch_archive_head(session, store, list_id, address):
    """Read a .tar.gz as a stream: keep the members named *vocab* (and small members before them), stop at the
    first large member after them (module docstring)."""
    t = now()
    r = session.get(address, timeout=(30, 600), stream=True, allow_redirects=True)
    name = file_name(address)
    folder = os.path.join(store.folder, list_id)
    os.makedirs(folder, exist_ok=True)
    members = []
    with rawfile.create(os.path.join(folder, f"{name}.partial")) as sink:
        tee = _Tee(r.raw, sink, HEAD_MAX_BYTES)
        seen_vocab = False
        try:
            with tarfile.open(fileobj=tee, mode="r|gz") as tar:
                for m in tar:
                    if m.isfile() and m.size > HEAD_STOP_MEMBER and seen_vocab:
                        break
                    if m.isfile() and m.size <= HEAD_STOP_MEMBER:
                        with tar.extractfile(m) as src:
                            dest = store.put(list_id, m.name.replace("/", "__"), blocks_of(src))
                        members.append((m.name, dest))
                        seen_vocab = seen_vocab or "vocab" in m.name.lower()
        except (tarfile.ReadError, EOFError, OSError) as e:  # the stream was cut on purpose or failed
            members.append(("<error>", repr(e)))
    r.close()
    head = rawfile.keep(sink.name, os.path.join(folder, f"{name}.head_{os.path.getsize(sink.name)}"))
    store.add(list_id=list_id, address=address, asked="GET, streamed, stopped after the vocabulary members", time=t,
              bytes=os.path.getsize(head), sha256=sha256_of(head), last_modified=r.headers.get("Last-Modified", ""),
              status="partial", file=os.path.basename(head), note=f"{len(members)} members read")
    for mname, dest in members:
        if mname == "<error>":
            store.add(list_id=list_id, address=address, asked="member", time=now(), status="stream_error", note=dest)
            continue
        store.add(list_id=list_id, address=address, asked=f"member {mname}", time=t, bytes=os.path.getsize(dest),
                  sha256=sha256_of(dest), status="member", file=os.path.basename(dest))
    return "partial"


def continue_partial(session, store, list_id):
    """Ask for the bytes after a stored partial response (an HTTP range), keep them as their own response, then join
    the two into the whole archive (derived: rebuildable from the two stored parts) and read its small members. Where
    the store holds the rest already, nothing is asked: the archive is joined from the stored parts."""
    rows = [r for r in store.rows() if r["list_id"] == list_id and r["status"] == "partial"]
    head = rows[-1]
    start = int(head["bytes"])
    t = now()
    folder = os.path.join(store.folder, list_id)
    asked = f"GET Range bytes={start}-"
    kept = [r for r in store.rows() if r["list_id"] == list_id and r["asked"] == asked and r["status"] == "206"
            and os.path.exists(os.path.join(folder, r["file"]))]
    if kept:  # the rest is stored: asked once, never again; the archive is joined from the stored parts
        dest = os.path.join(folder, kept[-1]["file"])
    else:
        r = session.get(head["address"], headers={"Range": f"bytes={start}-"}, timeout=(30, 600), stream=True)
        name = f"{file_name(head['address'])}.rest_from_{start}"
        dest = store.put(list_id, name if r.status_code == 206 else f"{name}.failed_{r.status_code}",
                         r.iter_content(1 << 20))
        store.add(list_id=list_id, address=head["address"], asked=asked, time=t, bytes=os.path.getsize(dest),
                  sha256=sha256_of(dest), last_modified=r.headers.get("Last-Modified", ""), status=r.status_code,
                  file=os.path.basename(dest))
        if r.status_code != 206:
            return r.status_code
    whole = os.path.join(os.path.dirname(store.folder), "derived", "archives", list_id, file_name(head["address"]))
    os.makedirs(os.path.dirname(whole), exist_ok=True)
    with open(whole + ".tmp", "wb") as out:
        for part in (os.path.join(folder, head["file"]), dest):
            with open(part, "rb") as fh:
                shutil.copyfileobj(fh, out, 1 << 22)
    os.replace(whole + ".tmp", whole)
    with tarfile.open(whole, "r:gz") as tar:
        for m in tar:
            if m.isfile() and m.size <= HEAD_STOP_MEMBER and m.name.replace("/", "__") not in os.listdir(folder):
                with tar.extractfile(m) as src:
                    out = store.put(list_id, m.name.replace("/", "__"), blocks_of(src))
                store.add(list_id=list_id, address=head["address"], asked=f"member {m.name}", time=t,
                          bytes=os.path.getsize(out), sha256=sha256_of(out), status="member",
                          file=os.path.basename(out), note=f"read from the joined archive {sha256_of(whole)}")
    return 206


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--data", required=True, help="the data root of the experiment")
    ap.add_argument("--imports", help="TSV of files already fetched elsewhere: list_id, path, address, time")
    ap.add_argument("--only", help="comma-separated list ids")
    ap.add_argument("--continue-partial", help="a list id whose stored partial response is completed by a range")
    a = ap.parse_args(argv)
    store = Store(a.data)
    if a.continue_partial:
        session = requests.Session()
        session.headers["User-Agent"] = USER_AGENT
        print(a.continue_partial, continue_partial(session, store, a.continue_partial))
        return
    only = set(a.only.split(",")) if a.only else None
    if a.imports:
        with open(a.imports) as fh:
            for line in fh:
                if not line.strip() or line.startswith("#"):
                    continue
                list_id, path, address, fetched_at = line.rstrip("\n").split("\t")[:4]
                if (only and list_id not in only) or store.done(list_id):
                    continue
                import_file(store, list_id, path, address, fetched_at)
                print("imported", list_id, flush=True)
    session = requests.Session()
    session.headers["User-Agent"] = USER_AGENT
    for row in roster_mod.read():
        lid, address = row["list_id"], row["address"]
        if (only and lid not in only) or not address.startswith("http") or store.done(lid):
            continue
        if any(r["list_id"] == lid and r["status"] == "partial" for r in store.rows()):
            continue
        try:
            if "archive's head" in row["extract"]:
                status = fetch_archive_head(session, store, lid, address)
            else:
                status = fetch_plain(session, store, lid, address)
        except requests.RequestException as e:
            store.add(list_id=lid, address=address, asked="GET", time=now(), status="error", note=repr(e)[:300])
            status = "error"
        print(lid, status, flush=True)
        time.sleep(PAUSE)


if __name__ == "__main__":
    main()
