"""The store of the uc_models experiment: every file fetched or imported, kept for good, with an appended index.

The store is `<experiments>/uc_models/raw/` (`layout.Layout.raw`). A file lies at `<host>/<the address's path>`
(`store_path`); an address with a query string gets the query's sha256 (first 16 digits) as its last part. The rules:

- A file is fetched once. A complete file is never fetched again, overwritten, truncated or removed.
- A download streams into a part, a new file of its own (`<path>.<12 hex digits>.part`; every file here is written as
  `idtrack_reproducibility.rawfile` says, never into a file that is there); it becomes the file (a link, never over an
  existing file) only when its size is the size the server announced. An interrupted download is continued as
  `idtrack_reproducibility.continued` says: from the part of the path written last whose validator (the answer's
  ETag, else its Last-Modified) `headers.jsonl` records, a regular file of this store with no other name
  (`<path>.part` or `<path>.<12 hex digits>.part`, never a symbolic link), by a byte range that names that validator
  (`If-Range`); its bytes are copied into the new part first, and it stays. A part without a recorded validator is
  never continued; a server whose file changed answers 200 with the whole file, written from the first byte; a 416
  makes the part the file only where the size it announces is the part's.
- Any other response (a 416 of another size, a 206 of another file included) is kept under its own name
  `<path>.failed_<status>_<time>` (or the first free `<path>.failed_<status>_<time>.<n>` where that is taken) with its
  row, so that what the server said is kept.
- A request that gives no file falls in one of three classes by its status (`kind`; `FetchFailed.kind`): absent
  (HTTP 404 or 410, the service's answer that it holds no such record), passing (a transport error or a time-out of
  any kind, a 5xx, a 408 or a 429, a body cut short) and refused (any other status). An absent or refused answer is
  kept as the answer: it is asked again only by a later pass that is told to (`retry_failed`). A passing failure is
  never kept as an answer: the next fetch of the path asks again. The steps read the same classes (`fetch.py`).
- Every attempt appends one row to `INDEX.tsv` (`COLUMNS`): the store path, the address, what was asked (`asked`: the
  address, or the origin of an imported file), the time (UTC), the status (`complete`, `failed`, `partial`, `imported`),
  the bytes, the sha256, the server's size and Last-Modified, the error, and a note.
- A file found under its name without a complete row (a run stopped between the link and the row) is whole
  (`rawfile`): it is recorded from its bytes, complete, its note saying `recovered`, and not asked again; an index row
  cut short by a stopped run stays as a line of its own, and the reader leaves it out.
- `add_local` imports a file that an earlier fetch of the same address holds (so that no address is fetched twice): the
  row's status is `imported` and `asked` says from which fetch, by its date.
- One connection at a time, `PAUSE` seconds between two requests, a generic client name with no contact address.
"""
import datetime
import hashlib
import os
import re
import time
import urllib.parse

from idtrack_reproducibility import continued as CO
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


def kind(status):
    """The class of a request that gave no file, by its HTTP status (None for a transport error, a time-out or a body
    cut short): `absent` (404, 410), `passing` (no status, a 5xx, 408, 429) or `refused` (any other)."""
    if status is None or status >= 500 or status in (408, 429):
        return "passing"
    return "absent" if status in (404, 410) else "refused"


def status_of(error):
    """The HTTP status an index row's error names (`HTTP <status> ...`), or None."""
    m = re.match(r"HTTP (\d+)", error or "")
    return int(m.group(1)) if m else None


class FetchFailed(Exception):
    """A request that gave no file, with its HTTP status (None where it has none) and its class (`kind`)."""

    def __init__(self, message, status=None):
        super().__init__(message)
        self.status = status
        self.kind = kind(status)


class Store:
    def __init__(self, root):
        self.root = root
        os.makedirs(self.root, exist_ok=True)
        self.index = os.path.join(self.root, "INDEX.tsv")
        self._last = 0.0
        self._rows = None

    def rows(self):
        if self._rows is None:
            self._rows = rawfile.table_rows(self.index)[1]
        return self._rows

    def record(self, path):
        """The last complete or imported row of a path, or None."""
        done = [r for r in self.rows() if r["path"] == path and r["status"] in DONE]
        return done[-1] if done else None

    def failed(self, path):
        return [r for r in self.rows() if r["path"] == path and r["status"] == "failed"]

    def kept_failure(self, path):
        """The last failed row of a path where it is kept as the answer (absent or refused), or None: a passing
        failure (a 5xx, 408 or 429) is asked again."""
        failed = self.failed(path)
        return failed[-1] if failed and kind(status_of(failed[-1]["error"])) != "passing" else None

    def append(self, row):
        rawfile.append_row(self.index, "\t".join(str(row.get(c, "") if row.get(c) is not None else "")
                                                 .replace("\t", " ").replace("\n", " ") for c in COLUMNS),
                           "\t".join(COLUMNS))
        self.rows().append({c: str(row.get(c, "") if row.get(c) is not None else "") for c in COLUMNS})

    def full(self, path):
        return os.path.join(self.root, path)

    def recover(self, path, url, asked):
        """Record a file found under its name without a complete row (module docstring) from its bytes; its path."""
        full = self.full(path)
        got = rawfile.found(full)
        self.append(dict(path=path, url=url, asked=asked, fetched_at=got["time"].strftime("%Y-%m-%dT%H:%M:%SZ"),
                         status="complete", bytes=got["bytes"], sha256=got["sha256"],
                         note="recovered: indexed from the stored file"))
        return full

    def has(self, path):
        return self.record(path) is not None and os.path.exists(self.full(path))

    def _wait(self):
        d = PAUSE - (time.monotonic() - self._last)
        if d > 0:
            time.sleep(d)
        self._last = time.monotonic()

    def fetch(self, url, path=None, session=None, retry_failed=False, note=""):
        """The stored file of `url` (fetched now if it is not complete in the store); its full path. Raises FetchFailed
        (after recording the attempt) when the server answers otherwise than with the file, with the answer's status;
        an absent or refused answer kept by an earlier attempt raises it without a request (module docstring)."""
        import requests
        path = path or store_path(url)
        full = self.full(path)
        if self.has(path):
            return full
        if os.path.exists(full):
            return self.recover(path, url, url)
        answer = self.kept_failure(path)
        if answer and not retry_failed:
            raise FetchFailed(f"{url}: failed before ({answer['error']}); not asked again", status_of(answer["error"]))
        os.makedirs(os.path.dirname(full), exist_ok=True)
        fh, have, valid = CO.resume(self.root, full)
        part, copied = fh.name, have
        session = session or requests.Session()
        hdrs = {"User-Agent": USER_AGENT, **CO.ask(have, valid)}
        self._wait()
        row = dict(path=path, url=url, asked=url, fetched_at=now(), bytes=have, note=note)
        total = -1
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
                            total = -1  # the announced length is of the encoded body
                    else:
                        total = int(r.headers["Content-Range"].rsplit("/", 1)[1])
                    CO.note(self.root, url, part, r.status_code, r.headers, valid)
                    for b in r.iter_content(CHUNK):
                        fh.write(b)
                else:
                    rawfile.settle(fh, copied)
                    stamp = time.strftime("%Y%m%dT%H%M%S", time.gmtime())
                    kept = rawfile.write_kept(self.full(f"{path}.failed_{r.status_code}_{stamp}"), r.content)
                    kept = os.path.relpath(kept, self.root)
                    what = r.headers.get("Content-Range", "") if r.status_code in (206, 416) else ""
                    error = f"HTTP {r.status_code} {what}".strip() + (f" (the part: {have} bytes)" if have else "")
                    row.update(status="failed", error=error, bytes=os.path.getsize(self.full(kept)),
                               sha256=sha256(self.full(kept)), note=(note + f" kept as {kept}").strip())
                    self.append(row)
                    raise FetchFailed(f"{url}: {error}", r.status_code)
                row["server_bytes"] = total
        except requests.RequestException as e:
            kept = rawfile.settle(fh, copied)
            row.update(status="partial", bytes=os.path.getsize(kept) if kept else have,
                       error=f"{type(e).__name__}: {e}")
            self.append(row)
            raise FetchFailed(f"{url}: {row['error']}; the part stays at {kept or 'the part it continued'}")
        size = os.path.getsize(part)
        if total >= 0 and size != total:
            row.update(status="partial", bytes=size, error=f"{size} of {total} bytes")
            self.append(row)
            kept = rawfile.settle(fh, copied)
            raise FetchFailed(f"{url}: {size} of {total} bytes; the part stays at {kept or 'the part it continued'}")
        rawfile.publish(part, full)  # never over an existing file
        row.update(status="complete", bytes=size, sha256=sha256(full))
        self.append(row)
        return full

    def add_local(self, source, path, url, asked):
        """Import a file an earlier fetch of `url` holds (once): status `imported`, `asked` names that fetch."""
        full = self.full(path)
        if self.has(path):
            return full
        if os.path.exists(full):
            return self.recover(path, url, asked)
        os.makedirs(os.path.dirname(full), exist_ok=True)
        rawfile.copy_new(source, full)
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
