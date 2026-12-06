"""The store of what the crossmodal experiment fetches: kept for good, fetched once, indexed per task.

Every file or service answer is fetched over HTTPS into `raw/<task>/<path>`, one connection per host, a pause between
two requests to a host (`PAUSE`), a generic client name and no contact address. Each task's index
`raw/<task>/index.tsv` gets one appended row per attempt (`COLUMNS`): the path, the address, what was asked (the
parameters or a byte range), the time, the bytes, the sha256, the server's Last-Modified and the status (`ok`;
`imported` for a file fetched before by the trials of these tasks, taken in with its address and time and its sha256
checked; or `failed: <why>`). A path with a row `ok` or `imported` is never fetched again or overwritten; a failed or
partial answer is kept under its own name (`<path>.failed-<time>`, or the first free `<path>.failed-<time>.<n>` where
that is taken), so nothing fetched is ever removed. Every file is written as `idtrack_reproducibility.rawfile` says:
under a temporary name of its own, then renamed, never into a file that is there; a file found under its name without
its row (a run stopped between the two) is recorded from its bytes, `ok`, and not asked again.

    python -m idtrack_reproducibility.experiments.crossmodal.store import <task> <path> <file> <address> <time> <sha256>
"""
import datetime
import hashlib
import json
import os
import sys
import time
import urllib.parse

from idtrack_reproducibility import rawfile
from idtrack_reproducibility.experiments.crossmodal import common as C

AGENT = "gene-id-benchmark-client/1.0"  # a generic client name, no contact address
PAUSE = {"rest.uniprot.org": 1.0, "eutils.ncbi.nlm.nih.gov": 0.5, "www.ebi.ac.uk": 1.0, "ftp.pride.ebi.ac.uk": 1.0}
DEFAULT_PAUSE = 1.0
TIMEOUT = (30, 900)
COLUMNS = ["path", "address", "asked", "time", "bytes", "sha256", "last_modified", "status"]
STORED = ("ok", "imported")
_last, _sessions = {}, {}


def index_path(task):
    return C.raw(task, "index.tsv")


def read_index(task):
    """{path: row} of the files a task's store holds (the last good row per path)."""
    return {r["path"]: r for r in rawfile.table_rows(index_path(task))[1] if r.get("status") in STORED}


def _append(task, row):
    rawfile.append_row(index_path(task), "\t".join(str(row.get(c, "")).replace("\t", " ").replace("\n", " ")
                                                    for c in COLUMNS), "\t".join(COLUMNS))


def _session(host):
    import requests
    from requests.adapters import HTTPAdapter

    s = _sessions.get(host)
    if s is None:
        s = requests.Session()
        s.mount("https://", HTTPAdapter(pool_connections=1, pool_maxsize=1, pool_block=True))
        s.headers["User-Agent"] = AGENT
        _sessions[host] = s
    return s


def _wait(host):
    pause = PAUSE.get(host, DEFAULT_PAUSE)
    gap = time.monotonic() - _last.get(host, 0.0)
    if gap < pause:
        time.sleep(pause - gap)
    _last[host] = time.monotonic()


def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def stored(task, path):
    """The local file of a stored path, or None."""
    return C.raw(task, path) if path in read_index(task) else None


def fetch(task, url, path, *, method="GET", params=None, data=None, headers=None, retries=4, index=None, check=None):
    """Fetch `url` into `raw/<task>/<path>` unless the index holds it; return the local file (None on failure).
    A byte range (`headers={"Range": ...}`) is recorded in `asked`, and its 206 answer is a stored file. `check`: a
    function of the arrived file's path that says why it is not the answer asked (a service's error, an answer cut
    short), else None; such an answer is a failed attempt, kept under its own name, and asked again only when it was
    cut short (`partial: ...`)."""
    index = read_index(task) if index is None else index
    local = C.raw(task, path)
    if path in index:
        return local
    host = urllib.parse.urlparse(url).hostname
    asked = {k: v for k, v in (("params", params), ("data", data), ("headers", headers)) if v}
    asked = json.dumps(asked, sort_keys=True) if asked else ""
    if os.path.exists(local):  # published by a run stopped before its row (rawfile): recorded from its bytes
        got = rawfile.found(local)
        row = dict(address=url, asked=asked, path=path, time=got["time"].isoformat(timespec="seconds"),
                   bytes=got["bytes"], sha256=got["sha256"], status="ok")
        _append(task, row)
        index[path] = row
        return local
    C.ensure_dir(local)
    for attempt in range(retries):
        _wait(host)
        when = now()
        h, size, tmp = hashlib.sha256(), 0, None
        try:
            r = _session(host).request(method, url, params=params, data=data, headers=headers, stream=True,
                                       timeout=TIMEOUT)
            with rawfile.create(local) as fo:
                tmp = fo.name
                for chunk in r.iter_content(1 << 20):
                    fo.write(chunk)
                    h.update(chunk)
                    size += len(chunk)
            good = r.status_code == 200 or (r.status_code == 206 and headers and "Range" in headers)
            status = "ok" if good else f"failed: HTTP {r.status_code}"
            last_mod = r.headers.get("Last-Modified", "")
        except Exception as exc:  # noqa: BLE001 - every failure is recorded and the partial answer kept
            status, last_mod = f"failed: {type(exc).__name__}: {exc}"[:300], ""
        why = check(tmp) if status == "ok" and check else None
        if why:
            status = "failed: " + " ".join(str(why).split())[:300]
        row = dict(address=url, asked=asked, path=path, time=when, bytes=size, sha256=h.hexdigest(),
                   last_modified=last_mod, status=status)
        if status == "ok":
            rawfile.publish(tmp, local)
            _append(task, row)
            index[path] = row
            return local
        if tmp is not None:
            kept = rawfile.keep(tmp, f"{local}.failed-{when.replace(':', '')}")
            row["path"] = os.path.relpath(kept, C.raw(task))
        _append(task, row)
        retryable = status.startswith(("failed: HTTP 5", "failed: HTTP 429", "failed: partial")) or "Error" in status
        if not retryable:
            return None
        time.sleep(30 * (attempt + 1))
    return None


def import_local(task, path, source, address, when, digest):
    """Take a file fetched before (by the trials of these tasks) into the store: copied, its sha256 checked against
    the one recorded when it was fetched, with the address and time of that fetch; never fetched again."""
    index = read_index(task)
    if path in index:
        return C.raw(task, path)
    got = sha256(source)
    if digest and got != digest:
        raise ValueError(f"{source}: sha256 {got} differs from the recorded {digest}")
    local = C.ensure_dir(C.raw(task, path))
    if os.path.exists(local) and sha256(local) != got:  # other bytes under the name: recorded from them, as they are
        held = rawfile.found(local)
        _append(task, dict(path=path, address=address, asked="", time=held["time"].isoformat(timespec="seconds"),
                           bytes=held["bytes"], sha256=held["sha256"], last_modified="", status="ok"))
        return local
    if not os.path.exists(local):  # else the file taken in by a run stopped before its row: its row now
        rawfile.copy_new(source, local)
    _append(task, dict(path=path, address=address, asked="", time=when, bytes=os.path.getsize(local), sha256=got,
                       last_modified="", status="imported"))
    return local


if __name__ == "__main__":
    if len(sys.argv) == 8 and sys.argv[1] == "import":
        print(import_local(*sys.argv[2:8]))
    else:
        sys.exit(__doc__)
