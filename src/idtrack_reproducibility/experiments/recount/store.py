"""The store of the recount experiment: every file fetched, kept for good, with an index (docs/experiments/recount.md).

The store is `<root>/experiments/recount/raw/` (`layout.raw()`). A file lies at the path of its address
(`sources.store_path`): `vendor/<the vendor's path>` or `ensembl/<Ensembl's path>`. The rules:

- A file is fetched once. A complete file is never fetched again, overwritten, truncated or removed; a fetch only adds
  what is missing.
- A download streams into a part, a new file of its own (`<path>.<12 hex digits>.part`; written as
  `idtrack_reproducibility.rawfile` says, never into a file that is there). An interrupted one is continued as
  `idtrack_reproducibility.continued` says: from the part of the path written last whose validator (the answer's
  ETag, else its Last-Modified) `headers.jsonl` records, a regular file of this store with no other name
  (`<path>.part` or `<path>.<12 hex digits>.part`, never a symbolic link), by a byte range that names that validator
  (`If-Range`); its bytes are copied into the new part first and it stays as it is, since a copy of tens of GB on the
  store's own disk is quicker than fetching them again. A part without a recorded validator is never continued. A
  server whose file changed answers 200 with the whole file, which is written from the first byte; a 416 makes the
  part the file only where the size it announces is the part's; any other answer leaves the parts as they are, and
  the attempt is recorded with its error. A part becomes the file (a hard link, never over an existing file) only when
  its size is the size the server announced.
- Every attempt appends one row to `INDEX.tsv`: path, address, time (UTC), status, bytes, sha256 (complete files),
  the server's size and Last-Modified, the error. The last complete row of a path is its record. A file found under
  its name without a complete row (a run stopped between the hard link and the row) is whole (`rawfile`): it is
  recorded from its bytes, complete, its `check` saying `recovered`, and not asked again.
- A file of Ensembl's FTP site is checked against the folder's `CHECKSUMS` (BSD `sum`, fetched into the store like any
  other file) and the result recorded in the row's `check` column.
- One connection at a time, a pause between requests, a generic client name with no contact (`USER_AGENT`).

A file that did not come from an address (the vendor's barcode list, read from its installed software) is added with
`add_local`, its origin written in the row.
"""
import datetime
import hashlib
import os
import time

from idtrack_reproducibility import continued as CO
from idtrack_reproducibility import rawfile
from idtrack_reproducibility.experiments.recount import layout
from idtrack_reproducibility.experiments.recount import sources as S

USER_AGENT = "gene-id-benchmark-client/1.0"
PAUSE = 2.0  # seconds between two requests
COLUMNS = ["path", "url", "fetched_at", "status", "bytes", "sha256", "server_bytes", "last_modified", "check", "error"]
CHUNK = 1 << 22


def now():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(CHUNK), b""):
            h.update(b)
    return h.hexdigest()


def bsd_sum(path):
    """The BSD checksum of `sum` (16-bit rotating sum) and the size in 1024-byte blocks: what Ensembl's CHECKSUMS hold."""
    s, n = 0, 0
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(CHUNK), b""):
            n += len(b)
            for c in b:
                s = ((s >> 1) + ((s & 1) << 15) + c) & 0xFFFF
    return s, (n + 1023) // 1024


def bsd_sum_fast(path):
    """`bsd_sum` by the system's `sum` when it is there (the same algorithm, in C), else in Python."""
    import shutil
    import subprocess
    if shutil.which("sum"):
        out = subprocess.run(["sum", "-r", path], capture_output=True, text=True, check=True).stdout.split()
        return int(out[0]), int(out[1])
    return bsd_sum(path)


class Store:
    def __init__(self, root=None):
        self.root = root or layout.raw()
        os.makedirs(self.root, exist_ok=True)
        self.index = os.path.join(self.root, "INDEX.tsv")
        self._last = 0.0

    def rows(self):
        return rawfile.table_rows(self.index)[1]

    def record(self, path):
        """The last complete row of a path, or None."""
        done = [r for r in self.rows() if r["path"] == path and r["status"] == "complete"]
        return done[-1] if done else None

    def append(self, row):
        rawfile.append_row(self.index, "\t".join(str(row.get(c, "") if row.get(c) is not None else "")
                                                 for c in COLUMNS), "\t".join(COLUMNS))

    def recover(self, path, url, session=None):
        """Record a file found under its name without a complete row (module docstring) from its bytes; its path."""
        full = self.full(path)
        got = rawfile.found(full)
        check = "recovered: indexed from the stored file"
        if url.startswith(S.ENSEMBL + "/") and not url.endswith("/CHECKSUMS"):
            check = f"{self.check_ensembl(url, full, session)}; {check}"
        self.append(dict(path=path, url=url, fetched_at=got["time"].strftime("%Y-%m-%dT%H:%M:%SZ"), status="complete",
                         bytes=got["bytes"], sha256=got["sha256"], check=check))
        return full

    def full(self, path):
        return os.path.join(self.root, path)

    def _wait(self):
        d = PAUSE - (time.monotonic() - self._last)
        if d > 0:
            time.sleep(d)
        self._last = time.monotonic()

    def fetch(self, url, path=None, session=None):
        """The stored file of `url` (fetched now if it is not complete in the store); returns its path."""
        import requests
        path = path or S.store_path(url)
        full = self.full(path)
        if self.record(path) is not None and os.path.exists(full):
            return full
        if os.path.exists(full):
            return self.recover(path, url, session)
        os.makedirs(os.path.dirname(full), exist_ok=True)
        fh, have, valid = CO.resume(self.root, full)
        part, copied = fh.name, have
        session = session or requests.Session()
        hdrs = {"User-Agent": USER_AGENT, **CO.ask(have, valid)}
        self._wait()
        row = dict(path=path, url=url, fetched_at=now(), status="", bytes=have)
        try:
            with fh, session.get(url, headers=hdrs, stream=True, timeout=(30, 600)) as r:
                row["last_modified"] = r.headers.get("Last-Modified", "")
                if have and r.status_code == 416 and CO.whole_at_416(r.headers, have):
                    total = have  # the part is the whole file, of the size the server announces
                elif r.status_code == 200 or (have and r.status_code == 206 and CO.agrees(r.headers, have, valid)):
                    if r.status_code == 200:  # the whole file follows: written from the first byte
                        fh.seek(0)
                        fh.truncate()
                        copied = 0
                        valid = CO.validator(r.headers)
                        total = int(r.headers.get("Content-Length", -1))
                        if r.headers.get("Content-Encoding"):
                            total = -1  # the announced length is of the coded body
                    else:
                        total = int(r.headers["Content-Range"].rsplit("/", 1)[1])
                    CO.note(self.root, url, part, r.status_code, r.headers, valid)
                    for b in r.iter_content(CHUNK):
                        fh.write(b)
                else:
                    what = r.headers.get("Content-Range", "") if r.status_code in (206, 416) else ""
                    row.update(status=f"http_{r.status_code}",
                               error=f"HTTP {r.status_code} {what}".strip() + (f" (the part: {have} bytes)" if have
                                                                               else ""))
                    self.append(row)
                    rawfile.settle(fh, copied)
                    raise SystemExit(f"{url}: {row['error']}; recorded in {self.index}")
                row["server_bytes"] = total
        except (OSError, requests.RequestException) as e:
            kept = rawfile.settle(fh, copied)
            row.update(status="partial", bytes=os.path.getsize(kept) if kept else have,
                       error=f"{type(e).__name__}: {e}".replace("\t", " ").replace("\n", " "))
            self.append(row)
            raise SystemExit(f"{url}: {row['error']}; the part stays at {kept or 'the part it continued'}; "
                             "fetch again to continue")
        size = os.path.getsize(part)
        if total >= 0 and size != total:
            row.update(status="partial", bytes=size, error=f"{size} of {total} bytes")
            self.append(row)
            kept = rawfile.settle(fh, copied)
            raise SystemExit(f"{url}: {size} of {total} bytes; the part stays at {kept or 'the part it continued'}; "
                             "fetch again to continue")
        rawfile.publish(part, full)  # never over an existing file
        row.update(status="complete", bytes=size, sha256=sha256(full))
        if url.startswith(S.ENSEMBL + "/") and not url.endswith("/CHECKSUMS"):
            row["check"] = self.check_ensembl(url, full, session)
        self.append(row)
        return full

    def check_ensembl(self, url, full, session):
        """`sum_ok`, `sum_differs (...)` or `not_listed` against the folder's CHECKSUMS (fetched into the store)."""
        cs = self.fetch(S.checksums_url(url), session=session)
        name = url.rsplit("/", 1)[1]
        for line in open(cs):
            p = line.split()
            if len(p) >= 3 and p[2] == name:
                got = bsd_sum_fast(full)
                want = (int(p[0]), int(p[1]))
                return "sum_ok" if got == want else f"sum_differs (CHECKSUMS {want}, file {got})"
        return "not_listed"

    def add_local(self, source, path, origin):
        """Copy a file that came with installed software into the store (once), its origin in the row's `url`."""
        full = self.full(path)
        if self.record(path) is not None and os.path.exists(full):
            return full
        if os.path.exists(full):
            return self.recover(path, origin)
        os.makedirs(os.path.dirname(full), exist_ok=True)
        rawfile.copy_new(source, full)
        self.append(dict(path=path, url=origin, fetched_at=now(), status="complete", bytes=os.path.getsize(full),
                         sha256=sha256(full)))
        return full

    def verify(self):
        """Problems: a complete row whose file is absent, or whose size or sha256 differs."""
        out = []
        last = {}
        for r in self.rows():
            if r["status"] == "complete":
                last[r["path"]] = r
        for p, r in sorted(last.items()):
            f = self.full(p)
            if not os.path.exists(f):
                out.append(f"{p}: absent")
            elif os.path.getsize(f) != int(r["bytes"]):
                out.append(f"{p}: {os.path.getsize(f)} bytes, the index says {r['bytes']}")
            elif sha256(f) != r["sha256"]:
                out.append(f"{p}: sha256 differs from the index")
        return out


def pilot_urls(library, releases):
    """The addresses a library's run at `releases` reads: its reads, the vendor's outputs, the genome and the GTFs."""
    lib = S.LIBRARIES[library]
    org, asm = lib["organism"], lib["assembly"]
    urls = [lib["reads"], *lib["vendor"], S.genome_url(org, asm, S.GENOME_RELEASE[(org, asm)])]
    urls += [S.gtf_url(org, asm, r) for r in releases]
    return urls
