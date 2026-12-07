"""Fetch the gene lists of the roster into the experiment's store, once, and keep them as fetched.

    python -m idtrack_reproducibility.experiments.vocabularies.fetch --data <data root> [--imports <tsv>] [--only <ids>]
        [--retry-absent]

The store is `<data root>/experiments/vocabularies/raw/<list_id>/`, one folder per roster row, and an appended index
`raw/index.tsv` (`INDEX_COLUMNS`): the address, what was asked, the time, the bytes, the sha256, the server's
Last-Modified, the HTTP status and the file. A list whose index has a row with status 200 (or `imported`) is never
asked again. A failed or partial response is kept under its own name (`<file>.failed_<status>`, `<file>.head_<bytes>`)
and its row says so. A request that gives no file is read by the rule of `experiments/failure.py` (`failure`): the
source's answer that it holds no such record (HTTP 404 or 410, absent) is that day's answer and is fetched once: a
later run does not ask the list again, and prints the absent lists; `--retry-absent` asks them again by hand, the
later answer kept beside the earlier one. A stored response is fetched once, and a run from stored files sends no
request: asking again is a deliberate act. A passing failure (a request that got no answer, a row `error`; a 5xx, a
408 or a 429; an archive's stream that broke off before its vocabulary members) and a refused one (any other status)
are no answer and are asked again by the next run. Whether a list is absent is read from the index (the list's last
row), so a store seeded from another reads as that store does.

Which lists a step needs: the lists of `scored.SCORED` (IDTrack's answers and the scoring read their tokens) and
TranscriptFormer's archive (`fetch_partial` continues it); any failure of one ends the run with a non-zero exit naming
each with its status, after the other lists were asked, an absent one too until `--retry-absent` has it. Every other
list of the roster is a candidate: `lists` reads it where it is stored and records it `not stored` otherwise, so an
absent one is passed over, and a passing or refused failure ends the run non-zero. `--continue-partial` ends non-zero
when the rest of the archive is not had. Nothing in the store is overwritten or removed: every file is written as
`idtrack_reproducibility.rawfile` says, under a temporary name of its own. A good file (a whole answer, a member read
from an archive) takes its name when it is whole, by a hard link that never replaces a file (`rawfile.publish`), so
that a file under a good name is whole; a failed or partial answer takes the first free of its name, `<name>.2`,
`<name>.3`, ... (`rawfile.keep`; `Store.put`). A good file found under its name with no row that names it (its writer
stopped between the file and the row) is recorded from its bytes, its time and the address it was asked from, marked
recovered in its note (`Store.recover`), and is not asked or written again.

`--imports` names files another fetch of the same address already holds (a TSV: list_id, local path, the address it
was fetched from, the time it was fetched): they are copied into the store with a row `imported`, so that no address
is fetched twice.

The client: a generic name (`USER_AGENT`), no contact; one request at a time; `PAUSE` seconds between two requests.
An archive whose roster `extract` says "streaming the archive's head" is read as a stream and the download stops once
the members whose names hold "vocab" have been read and a member larger than `HEAD_STOP_MEMBER` follows them (the
weights): the bytes read are kept as the partial response `<file>.head_<bytes>` and the members as files beside it.
"""
import argparse
import datetime
import hashlib
import os
import shutil
import tarfile
import time
import urllib.parse

import requests

from idtrack_reproducibility import rawfile
from idtrack_reproducibility.experiments import failure as FA
from idtrack_reproducibility.experiments.vocabularies import roster as roster_mod
from idtrack_reproducibility.experiments.vocabularies import scored

USER_AGENT = "gene-id-benchmark-client/1.0"
PAUSE = 1.5
HEAD_STOP_MEMBER = 50_000_000
HEAD_MAX_BYTES = 1_000_000_000
INDEX_COLUMNS = ["list_id", "address", "asked", "time", "bytes", "sha256", "last_modified", "status", "file", "note"]
HELD = ("200", "206", "imported", "member", "partial")  # a row that holds a file (a `partial` head: on purpose)
ARCHIVE = "transcriptformer_sapiens"  # the list whose streamed head `fetch_partial` continues (steps.py)


def failure(status):
    """The class of an index row's status (`experiments/failure.py`): None for a row that holds a file (`HELD`), else
    `absent`, `passing` (an `error` or `stream_error` row has no HTTP status) or `refused`."""
    status = str(status)
    return None if status in HELD else FA.of_status(int(status) if status.isdigit() else None)


def needed():
    """The lists a later step needs (module docstring): `scored.SCORED` and the archive `fetch_partial` continues."""
    return set(scored.SCORED) | {ARCHIVE}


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

    def rows(self):
        """The index's rows; a row cut short by a stopped writer is left out (`rawfile.table_rows`)."""
        return rawfile.table_rows(self.index)[1]

    def done(self, list_id):
        return any(r["list_id"] == list_id and r["status"] in ("200", "imported") for r in self.rows())

    def absent(self, list_id):
        """The list's last row where it is the source's answer that it holds no such record (404, 410, its body kept
        under `<file>.failed_<status>`); else None."""
        rows = [r for r in self.rows() if r["list_id"] == list_id]
        last = rows[-1] if rows else None
        return last if last and failure(last["status"]) == "absent" else None

    def files(self, list_id):
        """The usable stored files of a list, as {file name: path}."""
        return {r["file"]: os.path.join(self.folder, list_id, r["file"]) for r in self.rows()
                if r["list_id"] == list_id and r["status"] in ("200", "imported", "member")}

    def add(self, **row):
        """One row of the index, appended so that a row a stopped writer cut short stays a line of its own
        (`rawfile.append_row`); the header where the index is new."""
        rawfile.append_row(self.index, "\t".join(str(row.get(c, "")).replace("\t", " ").replace("\n", " ")
                                                  for c in INDEX_COLUMNS), header="\t".join(INDEX_COLUMNS))

    def put(self, list_id, name, blocks, kept=False):
        """A new file of the list's folder from `blocks` (bytes), never written into a file that is there: a good file
        under `name` once it is whole (`rawfile.publish`); a failed or partial answer (`kept`) under the first free of
        `name`, `<name>.2`, ... (`rawfile.keep`). Returns its path."""
        folder = os.path.join(self.folder, list_id)
        os.makedirs(folder, exist_ok=True)
        path = os.path.join(folder, name)
        with rawfile.create(path) as fh:
            for b in blocks:
                fh.write(b)
        return rawfile.keep(fh.name, path) if kept else rawfile.publish(fh.name, path)

    def held(self, list_id, name):
        """The path of the file the list's folder holds under `name`, or None."""
        path = os.path.join(self.folder, list_id, name)
        return path if os.path.lexists(path) else None

    def named(self, list_id, name):
        return any(r["list_id"] == list_id and r["file"] == name for r in self.rows())

    def recover(self, list_id, name, address, status, asked):
        """The row of a good file the folder holds under `name` with no row that names it (module docstring)."""
        if self.named(list_id, name):
            return
        path = os.path.join(self.folder, list_id, name)
        t = datetime.datetime.fromtimestamp(os.path.getmtime(path), datetime.timezone.utc).isoformat(timespec="seconds")
        self.add(list_id=list_id, address=address, asked=asked, time=t, bytes=os.path.getsize(path),
                 sha256=sha256_of(path), status=status, file=name,
                 note="recovered: recorded from the stored file's bytes; the pass that wrote it stopped before its row")


def blocks_of(fh, size=1 << 22):
    """The bytes of an open binary file, block by block."""
    return iter(lambda: fh.read(size), b"")


def file_name(address):
    name = os.path.basename(urllib.parse.urlparse(address).path) or "index"
    return name


def import_file(store, list_id, path, address, fetched_at):
    name = file_name(address) if address.startswith("http") else os.path.basename(path)
    asked = "imported from an earlier fetch of the same address"
    if store.held(list_id, name):  # imported before, its row not written
        store.recover(list_id, name, address, "imported", asked)
        return
    with open(path, "rb") as src:
        dest = store.put(list_id, name, blocks_of(src))
    store.add(list_id=list_id, address=address, asked=asked, time=fetched_at,
              bytes=os.path.getsize(dest), sha256=sha256_of(dest), status="imported", file=os.path.basename(dest),
              note=f"copied {now()}")


def fetch_plain(session, store, list_id, address):
    name = file_name(address)
    if store.held(list_id, name):  # fetched before, its row not written: nothing asked
        store.recover(list_id, name, address, "200", "GET")
        return 200
    t = now()
    r = session.get(address, timeout=(30, 600), stream=True, allow_redirects=True)
    ok = r.status_code == 200
    dest = store.put(list_id, name if ok else f"{name}.failed_{r.status_code}", r.iter_content(1 << 20), kept=not ok)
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
    if r.status_code != 200:  # no archive: kept as a failed response, as `fetch_plain` keeps one
        dest = store.put(list_id, f"{name}.failed_{r.status_code}", r.iter_content(1 << 20), kept=True)
        store.add(list_id=list_id, address=address, asked="GET", time=t, bytes=os.path.getsize(dest),
                  sha256=sha256_of(dest), last_modified=r.headers.get("Last-Modified", ""), status=r.status_code,
                  file=os.path.basename(dest))
        return r.status_code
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
                        dest = store.held(list_id, m.name.replace("/", "__"))  # read before: not written again
                        if dest is not None:
                            store.recover(list_id, m.name.replace("/", "__"), address, "member", f"member {m.name}")
                        else:
                            with tar.extractfile(m) as src:
                                dest = store.put(list_id, m.name.replace("/", "__"), blocks_of(src))
                        members.append((m.name, dest))
                        seen_vocab = seen_vocab or "vocab" in m.name.lower()
        except (tarfile.ReadError, EOFError, OSError) as e:  # the stream was cut on purpose or failed
            members.append(("<error>", repr(e)))
    r.close()
    # a stream that ended before the vocabulary members were read broke off: a passing failure, asked again
    status = "partial" if seen_vocab else "error"
    head = rawfile.keep(sink.name, os.path.join(folder, f"{name}.head_{os.path.getsize(sink.name)}"))
    store.add(list_id=list_id, address=address, asked="GET, streamed, stopped after the vocabulary members", time=t,
              bytes=os.path.getsize(head), sha256=sha256_of(head), last_modified=r.headers.get("Last-Modified", ""),
              status=status, file=os.path.basename(head), note=f"{len(members)} members read" + (
                  "" if seen_vocab else "; the stream ended before the vocabulary members"))
    for mname, dest in members:
        if mname == "<error>":
            store.add(list_id=list_id, address=address, asked="member", time=now(), status="stream_error", note=dest)
            continue
        if store.named(list_id, os.path.basename(dest)):
            continue
        store.add(list_id=list_id, address=address, asked=f"member {mname}", time=t, bytes=os.path.getsize(dest),
                  sha256=sha256_of(dest), status="member", file=os.path.basename(dest))
    return status


def continue_partial(session, store, list_id):
    """Ask for the bytes after a stored partial response (an HTTP range), keep them as their own response, then join
    the two into the whole archive (derived: rebuildable from the two stored parts) and read its small members. Where
    the store holds the rest already, nothing is asked: the archive is joined from the stored parts."""
    rows = [r for r in store.rows() if r["list_id"] == list_id and r["status"] == "partial"]
    if not rows:
        raise SystemExit(f"vocabularies: {list_id}: no stored head of the archive to continue: run the fetch first")
    head = rows[-1]
    start = int(head["bytes"])
    t = now()
    folder = os.path.join(store.folder, list_id)
    asked = f"GET Range bytes={start}-"
    kept = [r for r in store.rows() if r["list_id"] == list_id and r["asked"] == asked and r["status"] == "206"
            and os.path.exists(os.path.join(folder, r["file"]))]
    name = f"{file_name(head['address'])}.rest_from_{start}"
    if kept:  # the rest is stored: asked once, never again; the archive is joined from the stored parts
        dest = os.path.join(folder, kept[-1]["file"])
    elif store.held(list_id, name):  # stored, its row not written: nothing asked
        store.recover(list_id, name, head["address"], "206", asked)
        dest = os.path.join(folder, name)
    else:
        r = session.get(head["address"], headers={"Range": f"bytes={start}-"}, timeout=(30, 600), stream=True)
        ok = r.status_code == 206
        dest = store.put(list_id, name if ok else f"{name}.failed_{r.status_code}", r.iter_content(1 << 20),
                         kept=not ok)
        store.add(list_id=list_id, address=head["address"], asked=asked, time=t, bytes=os.path.getsize(dest),
                  sha256=sha256_of(dest), last_modified=r.headers.get("Last-Modified", ""), status=r.status_code,
                  file=os.path.basename(dest))
        if r.status_code != 206:  # the rest a later step needs, not had: kept under its own name, asked again
            raise SystemExit(f"vocabularies: could not have {head['address']} ({asked}): HTTP {r.status_code} "
                             f"({FA.of_status(r.status_code)}); the answer is kept under its own name: submit the "
                             "step again")
    whole = os.path.join(os.path.dirname(store.folder), "derived", "archives", list_id, file_name(head["address"]))
    os.makedirs(os.path.dirname(whole), exist_ok=True)
    with open(whole + ".tmp", "wb") as out:
        for part in (os.path.join(folder, head["file"]), dest):
            with open(part, "rb") as fh:
                shutil.copyfileobj(fh, out, 1 << 22)
    os.replace(whole + ".tmp", whole)
    with tarfile.open(whole, "r:gz") as tar:
        for m in tar:
            if not m.isfile() or m.size > HEAD_STOP_MEMBER:
                continue
            if store.held(list_id, m.name.replace("/", "__")):  # read before: recorded where its row is missing
                store.recover(list_id, m.name.replace("/", "__"), head["address"], "member", f"member {m.name}")
            else:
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
    ap.add_argument("--retry-absent", action="store_true",
                    help="ask again the lists the source said it holds no such record of (the later answer kept "
                         "beside the earlier)")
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
    need, gone, failed = needed(), [], []
    for row in roster_mod.read():
        lid, address = row["list_id"], row["address"]
        if (only and lid not in only) or not address.startswith("http") or store.done(lid):
            continue
        before = store.absent(lid)
        if before is not None and not a.retry_absent:
            gone.append(lid)
            if lid in need:
                failed.append(f"{lid}: {before['status']} (absent, kept)")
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
        kind = failure(status)
        if kind == "absent":
            gone.append(lid)
        if kind and (lid in need or kind != "absent"):
            failed.append(f"{lid}: {status} ({kind})")
        time.sleep(PAUSE)
    if gone:
        print(f"absent, kept as the source's answer and not asked again (--retry-absent asks again): {gone}",
              flush=True)
    if failed:
        raise SystemExit(f"vocabularies: could not have {failed}; the attempts are kept in the store under their own "
                         "names (an absent answer is not asked again without --retry-absent): submit the step again")


if __name__ == "__main__":
    main()
