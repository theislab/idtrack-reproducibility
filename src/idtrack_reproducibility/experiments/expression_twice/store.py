"""The store of the expression experiment: every fetched file, kept as fetched, for good, fetched once.

    <experiments>/expression_twice/raw/<host>/<path of the address>   the file as it came
    <experiments>/expression_twice/raw/INDEX.tsv                       one row appended per fetch (INDEX_COLUMNS)

- **Once**: an address whose file is in the store with a `complete` row is never asked again (`fetch` returns that row).
- **Large files** come in byte ranges into `<file>.part` (a pause between two ranges, one connection), so that a fetch
  that stops resumes where it stopped; the part becomes the file when its size is the size the server announced.
- **Kept**: nothing here removes or overwrites a stored file. A response that failed is recorded with its error, and a
  partial download stays as its `.part` until a later fetch completes it.
- **Polite**: one connection, a generic client name (`USER_AGENT`) and no contact, a pause (`PAUSE` seconds) between
  two requests to a host.
"""
import csv
import datetime
import hashlib
import os
import time
import urllib.parse

from idtrack_reproducibility import config as CFG

USER_AGENT = "gene-id-benchmark-client/1.0"
PAUSE = 1.0  # seconds between two requests to one host
CHUNK = 256 * 1024 * 1024  # bytes asked in one range
TIMEOUT = (30, 600)
INDEX_COLUMNS = ["path", "url", "fetched_at", "status", "bytes", "sha256", "server_bytes", "last_modified", "etag",
                 "error"]
_last = {}


def base():
    return os.path.join(CFG.get().experiments, "expression_twice")


def raw():
    return os.path.join(base(), "raw")


def store_path(url):
    """Where an address's file lies in the store, relative to `raw()`: the host, then the address's path (a query
    string, as for a listing, becomes part of the name)."""
    u = urllib.parse.urlparse(url)
    path = u.path.lstrip("/")
    if u.query:
        path = path.rstrip("/") + "/_query_" + urllib.parse.quote(u.query, safe="=&")
    if not path or path.endswith("/"):
        path += "_index"
    return os.path.join(u.hostname, path)


def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


def index_rows():
    p = os.path.join(raw(), "INDEX.tsv")
    if not os.path.exists(p):
        return []
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def complete_row(url):
    for r in reversed(index_rows()):
        if r["url"] == url and r["status"] == "complete" and os.path.exists(os.path.join(raw(), r["path"])):
            return r
    return None


def _append(row):
    os.makedirs(raw(), exist_ok=True)
    p = os.path.join(raw(), "INDEX.tsv")
    new = not os.path.exists(p)
    with open(p, "a", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=INDEX_COLUMNS, delimiter="\t", lineterminator="\n")
        if new:
            w.writeheader()
        w.writerow({k: row.get(k, "") for k in INDEX_COLUMNS})


def _wait(host):
    t = _last.get(host)
    if t is not None:
        d = PAUSE - (time.time() - t)
        if d > 0:
            time.sleep(d)
    _last[host] = time.time()


def sha256_of(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


def fetch(url, session=None, log=print):
    """The stored row of `url`, fetching it first if the store lacks it (module docstring)."""
    import requests
    done = complete_row(url)
    if done:
        return done
    rel = store_path(url)
    dest = os.path.join(raw(), rel)
    if os.path.exists(dest):
        raise SystemExit(f"{dest} exists without a complete row in INDEX.tsv: look at it before fetching again")
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    s = session or requests.Session()
    s.headers["User-Agent"] = USER_AGENT
    host = urllib.parse.urlparse(url).hostname
    row = dict(path=rel, url=url)
    try:
        _wait(host)
        h = s.head(url, timeout=TIMEOUT, allow_redirects=True)
        size = int(h.headers["Content-Length"]) if h.ok and "Content-Length" in h.headers else None
        row.update(server_bytes=size or "", last_modified=h.headers.get("Last-Modified", ""),
                   etag=h.headers.get("ETag", ""))
        part = dest + ".part"
        if size is None or size <= CHUNK:
            _wait(host)
            r = s.get(url, timeout=TIMEOUT)
            if not r.ok:
                row.update(status=f"http_{r.status_code}", error=r.text[:300].replace("\t", " ").replace("\n", " "),
                           fetched_at=now())
                _append(row)
                return row
            tmp = f"{dest}.{os.getpid()}.tmp"
            with open(tmp, "wb") as fh:
                fh.write(r.content)
            os.link(tmp, dest)
            os.unlink(tmp)
        else:
            have = os.path.getsize(part) if os.path.exists(part) else 0
            while have < size:
                end = min(size, have + CHUNK) - 1
                _wait(host)
                r = s.get(url, headers={"Range": f"bytes={have}-{end}"}, timeout=TIMEOUT, stream=True)
                if r.status_code != 206:
                    raise RuntimeError(f"range {have}-{end}: HTTP {r.status_code}")
                with open(part, "ab") as fh:
                    for b in r.iter_content(1 << 22):
                        fh.write(b)
                have = os.path.getsize(part)
                log(f"{rel}: {have:,} of {size:,} bytes")
            if have != size:
                raise RuntimeError(f"{have} bytes stored, {size} announced")
            os.link(part, dest)
            os.unlink(part)  # the bytes stay under `dest`
        row.update(status="complete", bytes=os.path.getsize(dest), sha256=sha256_of(dest), fetched_at=now())
        if size is not None and row["bytes"] != size:
            row.update(status="size_differs", error=f"{row['bytes']} stored, {size} announced")
    except Exception as e:  # recorded, never hidden: the next fetch asks again and resumes a partial file
        row.update(status="failed", error=f"{type(e).__name__}: {e}"[:300], fetched_at=now())
    _append(row)
    log(f"{rel}: {row['status']} {row.get('bytes', '')}")
    return row


def local(url):
    """The stored file of `url` (it must have been fetched)."""
    r = complete_row(url)
    if not r:
        raise SystemExit(f"not in the store: {url} (run the fetch step)")
    return os.path.join(raw(), r["path"])
