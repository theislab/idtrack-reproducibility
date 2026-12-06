"""The store of what the connected experiment fetches: kept for good, fetched once, indexed.

Every file or service answer is fetched over HTTPS into ``<root>/experiments/connected/raw/<path>``, one connection
per host, a pause between two requests to a host (``PAUSE``), a generic client name and no contact address. The index
``raw/SOURCES.tsv`` gets one appended row per attempt: address, what was asked (the body of a POST or the parameters),
path, time, bytes, sha256, the server's Last-Modified, and the status (``ok``, or ``failed: <why>``). A path in the
index with status ``ok`` is never fetched again or overwritten; a failed or partial answer is kept under its own name
(``<path>.failed-<time>``, or the first free ``<path>.failed-<time>.<n>`` where that is taken), so nothing fetched is
ever removed. Every file is written as ``idtrack_reproducibility.rawfile`` says: under a temporary name of its own,
then renamed, never into a file that is there; a file found under its name without its row (a run stopped between the
two) is recorded from its bytes, ``ok``, and not asked again.
"""
import datetime
import hashlib
import json
import os
import time
import urllib.parse

from idtrack_reproducibility import rawfile
from idtrack_reproducibility.experiments.connected import common as C

AGENT = "gene-id-benchmark-client/1.0"  # a generic client name, no contact address (as families/g/client.py)
PAUSE = {"ftp.ensembl.org": 1.0, "rest.uniprot.org": 1.0, "eutils.ncbi.nlm.nih.gov": 0.5, "ftp.ebi.ac.uk": 1.0}
DEFAULT_PAUSE = 1.0
TIMEOUT = (30, 900)
COLUMNS = ["address", "asked", "path", "time", "bytes", "sha256", "last_modified", "status"]
_last = {}
_sessions = {}


def index_path():
    return os.path.join(C.raw_dir(), "SOURCES.tsv")


def read_index():
    """{path: row} of the attempts that succeeded (the last one per path)."""
    return {r["path"]: r for r in rawfile.table_rows(index_path())[1] if r.get("status") == "ok"}


def _append(row):
    rawfile.append_row(index_path(), "\t".join(str(row.get(c, "")).replace("\t", " ").replace("\n", " ")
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


def stored(path):
    """The local file of a stored path, or None."""
    row = read_index().get(path)
    return os.path.join(C.raw_dir(), path) if row else None


def fetch(url, path, *, method="GET", params=None, data=None, retries=4, index=None):
    """Fetch ``url`` into ``raw/<path>`` unless the index already holds it; return the local file (None on failure)."""
    index = read_index() if index is None else index
    local = os.path.join(C.raw_dir(), path)
    if path in index:
        return local
    host = urllib.parse.urlparse(url).hostname
    asked = json.dumps({"params": params, "data": data}, sort_keys=True) if (params or data) else ""
    if os.path.exists(local):  # published by a run stopped before its row (rawfile): recorded from its bytes
        got = rawfile.found(local)
        row = dict(address=url, asked=asked, path=path, time=got["time"].isoformat(timespec="seconds"),
                   bytes=got["bytes"], sha256=got["sha256"], status="ok")
        _append(row)
        index[path] = row
        return local
    os.makedirs(os.path.dirname(local), exist_ok=True)
    for attempt in range(retries):
        _wait(host)
        when = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
        h = hashlib.sha256()
        size = 0
        tmp = None
        try:
            r = _session(host).request(method, url, params=params, data=data, stream=True, timeout=TIMEOUT)
            with rawfile.create(local) as fo:
                tmp = fo.name
                for chunk in r.iter_content(1 << 20):
                    fo.write(chunk)
                    h.update(chunk)
                    size += len(chunk)
            status = "ok" if r.status_code == 200 else f"failed: HTTP {r.status_code}"
            last_mod = r.headers.get("Last-Modified", "")
        except Exception as exc:  # noqa: BLE001 - every failure is recorded and the partial answer kept
            status, last_mod = f"failed: {type(exc).__name__}: {exc}"[:300], ""
        row = dict(address=url, asked=asked, path=path, time=when, bytes=size, sha256=h.hexdigest(),
                   last_modified=last_mod, status=status)
        if status == "ok":
            rawfile.publish(tmp, local)
            _append(row)
            index[path] = row
            return local
        if tmp is not None:
            kept = rawfile.keep(tmp, f"{local}.failed-{when.replace(':', '')}")
            row["path"] = os.path.relpath(kept, C.raw_dir())
        _append(row)
        retryable = status.startswith("failed: HTTP 5") or status.startswith("failed: HTTP 429") or "Error" in status
        if not retryable:
            return None
        time.sleep(30 * (attempt + 1))
    return None
