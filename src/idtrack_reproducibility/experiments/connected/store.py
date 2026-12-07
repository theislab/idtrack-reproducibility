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
import re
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
        retryable = passing(status)
        if not retryable:
            return None
        time.sleep(30 * (attempt + 1))
    return None


# A request `fetch` gave no file for falls in one of three classes, by its last attempt's status, and `fetch` and the
# steps read the classes alike. No such record: HTTP 404 or 410, the service's answer that it holds none; asked once,
# kept as fetched, and read as absence by a step that can do without it (which prints what it passed over). Passing: a
# transport error or a time-out of any kind, a 5xx, a 408 or a 429, a body cut short; `fetch` asks again up to its
# tries, and then the step stops, the request named. Refused: any other HTTP status (another 4xx, or one the store does
# not take as an answer); asked once, and the step stops at once, the request and status named. A stopped step's
# attempts stay kept under their own names, and a second submission asks only what is missing. Nothing is read as empty
# because a fetch failed.
ABSENT = re.compile(r"failed: HTTP (404|410)\b")
PASSING_HTTP = re.compile(r"failed: HTTP (5\d\d|408|429)\b")


def absent(status):
    """Whether a failed attempt's status is the service's answer that it holds no such record (HTTP 404 or 410)."""
    return bool(status and ABSENT.match(status))


def passing(status):
    """Whether a failed attempt's status is of a passing reason, asked again: a 5xx, 408 or 429, or any failure
    without an HTTP status (a transport error, a time-out, a body cut short)."""
    if status.startswith("failed: HTTP "):
        return bool(PASSING_HTTP.match(status))
    return True


def last_status(path):
    """The status of the last attempt the index records for a path (a kept answer's row names
    `<path>.failed-<time>`), or None where none is recorded."""
    rows = [r for r in rawfile.table_rows(index_path())[1]
            if r.get("path") == path or r.get("path", "").startswith(path + ".failed-")]
    return rows[-1].get("status") if rows else None


def _stop(path, address, status):
    raise SystemExit(f"connected: {address} ({path}): {status or 'no attempt recorded'}; the attempts are kept in "
                     "the store under their own names: submit the step again")


def refusal(path, address):
    """After `fetch` gave no file for `path`: the service's answer that it holds no such record (the last
    attempt's status, which the caller records), or the step stops on a passing or refused failure."""
    status = last_status(path)
    if not absent(status):
        _stop(path, address, status)
    return status


def needed(got, path, address):
    """A file the step cannot do without: `got` (what `fetch` returned), or the step stops, the request named with
    its last attempt's status, whatever the reason."""
    if not got:
        _stop(path, address, last_status(path))
    return got
