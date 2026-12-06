"""The store of the expression experiment: every fetched file, kept as fetched, for good, fetched once.

    <experiments>/expression_twice/raw/<host>/<path of the address>   the file as it came
    <experiments>/expression_twice/raw/INDEX.tsv                       one row appended per fetch (INDEX_COLUMNS)

- **Once**: an address whose file is in the store with a `complete` row is never asked again (`fetch` returns that row).
- **Large files** come in byte ranges into a part, a new file of its own (`<file>.<12 hex digits>.part`; a pause
  between two ranges, one connection), so that a fetch that stops resumes where it stopped, as
  `idtrack_reproducibility.continued` says: from the part of the file written last whose validator (the answer's ETag,
  else its Last-Modified) `raw/headers.jsonl` records and is the validator of the file the server holds now (its
  HEAD), a regular file of this store with no other name (`<file>.part` or `<file>.<12 hex digits>.part`, never a
  symbolic link), its bytes copied into the new part first; every range names that validator (`If-Range`), and an
  answer that is not the range asked of that file stops the attempt. A part without a recorded validator, or of a file
  the server no longer holds, is never continued. The part becomes the file when its size is the size the server
  announced.
- **Kept**: nothing here removes or overwrites a stored file, and every file is written as
  `idtrack_reproducibility.rawfile` says: under a temporary name of its own, then linked to its name, never into a file
  that is there. A file takes its name only when its size is the size the server announced (or its answer carries a
  `Content-Encoding`, whose announced size is of the coded body): a refused answer is kept whole under
  `<file>.failed_<status>-<time>`, a body of another size under `<file>.size_differs-<time>` (or the first free
  `<name>.2`, ... where that is taken), each with its row (the row's `path` names the kept file), and the next fetch
  asks again. A response that failed otherwise is recorded with its error, and a partial download stays as its part,
  which a later fetch continues.
- **Found**: a file under its name without a complete row (a run stopped between the link and the row) is whole
  (`rawfile`): it is recorded from its bytes, complete, and not asked again. An index row cut short by a stopped run
  stays as a line of its own, and the reader leaves it out.
- **Polite**: one connection, a generic client name (`USER_AGENT`) and no contact, a pause (`PAUSE` seconds) between
  two requests to a host.
"""
import csv
import datetime
import hashlib
import io
import os
import time
import urllib.parse

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility import continued as CO
from idtrack_reproducibility import rawfile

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
    return rawfile.table_rows(os.path.join(raw(), "INDEX.tsv"), quoted=True)[1]


def complete_row(url):
    for r in reversed(index_rows()):
        if r["url"] == url and r["status"] == "complete" and os.path.exists(os.path.join(raw(), r["path"])):
            return r
    return None


def _append(row):
    os.makedirs(raw(), exist_ok=True)
    line = io.StringIO()
    csv.DictWriter(line, INDEX_COLUMNS, delimiter="\t", lineterminator="\n").writerow(
        {k: row.get(k, "") for k in INDEX_COLUMNS})
    rawfile.append_row(os.path.join(raw(), "INDEX.tsv"), line.getvalue().rstrip("\n"), "\t".join(INDEX_COLUMNS))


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


def _stamp():
    return time.strftime("%Y%m%dT%H%M%S", time.gmtime())


def _kept_row(row, kept, status, error, log):
    """The row of an answer kept under a name of its own (`kept`): its path, bytes and sha256 are those of the kept
    file, so that the next fetch asks again."""
    row.update(path=os.path.relpath(kept, raw()), status=status, error=error, bytes=os.path.getsize(kept),
               sha256=sha256_of(kept), fetched_at=now())
    _append(row)
    log(f"{row['path']}: {status}")
    return row


def fetch(url, session=None, log=print):
    """The stored row of `url`, fetching it first if the store lacks it (module docstring)."""
    import requests
    done = complete_row(url)
    if done:
        return done
    rel = store_path(url)
    dest = os.path.join(raw(), rel)
    if os.path.exists(dest):  # whole, as it has its name (module docstring): recorded from its bytes
        got = rawfile.found(dest)
        row = dict(path=rel, url=url, status="complete", bytes=got["bytes"], sha256=got["sha256"],
                   fetched_at=got["time"].isoformat(timespec="seconds"))
        _append(row)
        log(f"{rel}: recovered, indexed from the stored file")
        return row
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
        if size is None or size <= CHUNK:
            _wait(host)
            r = s.get(url, timeout=TIMEOUT)
            if not r.ok:
                kept = rawfile.write_kept(f"{dest}.failed_{r.status_code}-{_stamp()}", r.content)
                return _kept_row(row, kept, f"http_{r.status_code}",
                                 r.text[:300].replace("\t", " ").replace("\n", " "), log)
            with rawfile.create(dest) as fh:
                fh.write(r.content)
            got = len(r.content)
            if size is not None and got != size and not r.headers.get("Content-Encoding"):
                kept = rawfile.keep(fh.name, f"{dest}.size_differs-{_stamp()}")
                return _kept_row(row, kept, "size_differs", f"{got} received, {size} announced", log)
            rawfile.publish(fh.name, dest)  # the size announced, or a body decoded from the one announced
        else:
            now_valid = CO.validator(h.headers)  # the file the server holds now: only a part of it is continued
            fh, have, valid = CO.resume(raw(), dest, want=now_valid)
            valid = valid or now_valid
            copied, noted = have, False
            try:
                with fh:
                    while have < size:
                        end = min(size, have + CHUNK) - 1
                        _wait(host)
                        ask = {"Range": f"bytes={have}-{end}", **({"If-Range": valid} if valid else {})}
                        r = s.get(url, headers=ask, timeout=TIMEOUT, stream=True)
                        if r.status_code != 206 or not CO.agrees(r.headers, have, valid):
                            raise RuntimeError(f"range {have}-{end}: HTTP {r.status_code} "
                                               f"{r.headers.get('Content-Range', '')}".strip())
                        if int(r.headers["Content-Range"].rsplit("/", 1)[1]) != size:
                            raise RuntimeError(f"range {have}-{end}: {r.headers['Content-Range']}, {size} announced")
                        if not noted:  # the part's validator, recorded before its first byte of this attempt
                            valid = valid or CO.validator(r.headers)
                            CO.note(raw(), url, fh.name, r.status_code, r.headers, valid)
                            noted = True
                        for b in r.iter_content(1 << 22):
                            fh.write(b)
                        have = fh.tell()
                        log(f"{rel}: {have:,} of {size:,} bytes")
                if have != size:
                    raise RuntimeError(f"{have} bytes stored, {size} announced")
            except BaseException:
                rawfile.settle(fh, copied)  # the part stays where it holds bytes this attempt brought
                raise
            rawfile.publish(fh.name, dest)  # the bytes stay under `dest`
        row.update(status="complete", bytes=os.path.getsize(dest), sha256=sha256_of(dest), fetched_at=now())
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
