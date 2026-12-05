"""The store of the uc_models experiment: every file fetched or imported, kept for good, with an appended index.

The store is `<experiments>/uc_models/raw/` (`layout.Layout.raw`). A file lies at `<host>/<the address's path>`
(`store_path`); an address with a query string gets the query's sha256 (first 16 digits) as its last part. The rules:

- A file is fetched once. A complete file is never fetched again, overwritten, truncated or removed.
- A download streams into a part, a new file of its own (`<path>.<12 hex digits>.part`; every file here is written as
  `idtrack_reproducibility.rawfile` says, never into a file that is there); it becomes the file (a link, never over an
  existing file) only when its size is the size the server announced. An interrupted download is continued by a byte
  range from the largest part of the path that is a regular file of this store with no other name (`<path>.part` or
  `<path>.<12 hex digits>.part`, never a symbolic link): its bytes are copied into the new part first, and it stays.
- A response other than 200 or 206 is kept under its own name `<path>.failed_<status>_<time>` (or the first free
  `<path>.failed_<status>_<time>.<n>` where that is taken) with its row, so that what the server said is kept; it is
  asked again only by a later pass that is told to (`retry_failed`).
- Every attempt appends one row to `INDEX.tsv` (`COLUMNS`): the store path, the address, what was asked (`asked`: the
  address, or the origin of an imported file), the time (UTC), the status (`complete`, `failed`, `partial`, `imported`),
  the bytes, the sha256, the server's size and Last-Modified, the error, and a note.
- `add_local` imports a file that an earlier fetch of the same address holds (so that no address is fetched twice): the
  row's status is `imported` and `asked` says from which fetch, by its date.
- One connection at a time, `PAUSE` seconds between two requests, a generic client name with no contact address.
"""
import datetime
import hashlib
import os
import time
import urllib.parse

from idtrack_reproducibility import rawfile

USER_AGENT = "gene-id-benchmark-client/1.0"
PAUSE = 2.0
CHUNK = 1 << 22
COLUMNS = ["path", "url", "asked", "fetched_at", "status", "bytes", "sha256", "server_bytes", "last_modified", "error",
           "note"]
DONE = ("complete", "imported")


def now():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(CHUNK), b""):
            h.update(b)
    return h.hexdigest()


def store_path(url):
    """`https://host/a/b.gz?x=1` -> `host/a/b.gz/<sha256 of the query, 16 digits>`; without a query, `host/a/b.gz`."""
    u = urllib.parse.urlsplit(url)
    p = u.netloc + u.path
    if p.endswith("/"):
        p += "_listing.html"
    if u.query:
        p = p + "/" + hashlib.sha256(u.query.encode()).hexdigest()[:16]
    return p


class FetchFailed(Exception):
    pass


class Store:
    def __init__(self, root):
        self.root = root
        os.makedirs(self.root, exist_ok=True)
        self.index = os.path.join(self.root, "INDEX.tsv")
        self._last = 0.0
        self._rows = None

    def rows(self):
        if self._rows is None:
            self._rows = []
            if os.path.exists(self.index):
                with open(self.index) as fh:
                    head = fh.readline().rstrip("\n").split("\t")
                    self._rows = [dict(zip(head, line.rstrip("\n").split("\t"))) for line in fh if line.strip()]
        return self._rows

    def record(self, path):
        """The last complete or imported row of a path, or None."""
        done = [r for r in self.rows() if r["path"] == path and r["status"] in DONE]
        return done[-1] if done else None

    def failed(self, path):
        return [r for r in self.rows() if r["path"] == path and r["status"] == "failed"]

    def append(self, row):
        new = not os.path.exists(self.index)
        with open(self.index, "a") as fh:
            if new:
                fh.write("\t".join(COLUMNS) + "\n")
            fh.write("\t".join(str(row.get(c, "") if row.get(c) is not None else "").replace("\t", " ")
                               .replace("\n", " ") for c in COLUMNS) + "\n")
        self.rows().append({c: str(row.get(c, "") if row.get(c) is not None else "") for c in COLUMNS})

    def full(self, path):
        return os.path.join(self.root, path)

    def has(self, path):
        return self.record(path) is not None and os.path.exists(self.full(path))

    def _wait(self):
        d = PAUSE - (time.monotonic() - self._last)
        if d > 0:
            time.sleep(d)
        self._last = time.monotonic()

    def fetch(self, url, path=None, session=None, retry_failed=False, note=""):
        """The stored file of `url` (fetched now if it is not complete in the store); its full path. Raises FetchFailed
        (after recording the attempt) when the server answers otherwise than with the file."""
        import requests
        path = path or store_path(url)
        full = self.full(path)
        if self.has(path):
            return full
        if self.failed(path) and not retry_failed:
            raise FetchFailed(f"{url}: failed before ({self.failed(path)[-1]['error']}); not asked again")
        if os.path.exists(full):
            raise FetchFailed(f"{full} exists without a complete row in {self.index}: left as it is")
        os.makedirs(os.path.dirname(full), exist_ok=True)
        fh, have = rawfile.resume(full)
        part = fh.name
        session = session or requests.Session()
        hdrs = {"User-Agent": USER_AGENT}
        if have:
            hdrs["Range"] = f"bytes={have}-"
        self._wait()
        row = dict(path=path, url=url, asked=url, fetched_at=now(), bytes=have, note=note)
        total = -1
        try:
            with fh, session.get(url, headers=hdrs, stream=True, timeout=(30, 600)) as r:
                row["last_modified"] = r.headers.get("Last-Modified", "")
                if have and r.status_code == 416:
                    total = have
                elif (have and r.status_code != 206) or (not have and r.status_code != 200):
                    rawfile.settle(fh, have)
                    stamp = time.strftime("%Y%m%dT%H%M%S", time.gmtime())
                    kept = rawfile.write_kept(self.full(f"{path}.failed_{r.status_code}_{stamp}"), r.content)
                    kept = os.path.relpath(kept, self.root)
                    row.update(status="failed", error=f"HTTP {r.status_code}", bytes=os.path.getsize(self.full(kept)),
                               sha256=sha256(self.full(kept)), note=(note + f" kept as {kept}").strip())
                    self.append(row)
                    raise FetchFailed(f"{url}: HTTP {r.status_code}")
                else:
                    if r.status_code == 206:
                        total = int(r.headers["Content-Range"].rsplit("/", 1)[1])
                    else:
                        total = int(r.headers.get("Content-Length", -1))
                        if r.headers.get("Content-Encoding"):
                            total = -1  # the announced length is of the encoded body
                    for b in r.iter_content(CHUNK):
                        fh.write(b)
                row["server_bytes"] = total
        except requests.RequestException as e:
            kept = rawfile.settle(fh, have)
            row.update(status="partial", bytes=os.path.getsize(kept) if kept else have,
                       error=f"{type(e).__name__}: {e}")
            self.append(row)
            raise FetchFailed(f"{url}: {row['error']}; the part stays at {kept or 'the part it continued'}")
        size = os.path.getsize(part)
        if total >= 0 and size != total:
            row.update(status="partial", bytes=size, error=f"{size} of {total} bytes")
            self.append(row)
            kept = rawfile.settle(fh, have)
            raise FetchFailed(f"{url}: {size} of {total} bytes; the part stays at {kept or 'the part it continued'}")
        rawfile.publish(part, full, replace=False)  # never over an existing file
        row.update(status="complete", bytes=size, sha256=sha256(full))
        self.append(row)
        return full

    def add_local(self, source, path, url, asked):
        """Import a file an earlier fetch of `url` holds (once): status `imported`, `asked` names that fetch."""
        full = self.full(path)
        if self.has(path):
            return full
        if os.path.exists(full):
            raise FetchFailed(f"{full} exists without a row in {self.index}: left as it is")
        os.makedirs(os.path.dirname(full), exist_ok=True)
        rawfile.copy_new(source, full, replace=False)
        self.append(dict(path=path, url=url, asked=asked, fetched_at=now(), status="imported",
                         bytes=os.path.getsize(full), sha256=sha256(full)))
        return full

    def verify(self):
        """Problems: a complete or imported row whose file is absent, or whose size or sha256 differs."""
        out, last = [], {}
        for r in self.rows():
            if r["status"] in DONE:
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
