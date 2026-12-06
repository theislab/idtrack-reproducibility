"""The store of what the sequence experiment fetches: kept for good, fetched once, indexed.

Every file is fetched over HTTPS into `<experiments>/sequence/raw/<path>` of the data root (the path mirrors the address below
`https://ftp.ensembl.org/pub/`), one connection to one host at a time, with a pause between requests and a generic
client name. The index `raw/SOURCES.tsv` gets one appended row per attempt: address, path, time, bytes, sha256,
status (`ok`, or `failed: <why>`) and the check made against the release folder's `CHECKSUMS` where there is one.
A file in the index with status `ok` is never fetched again or overwritten; a failed attempt (a body shorter than its
announced length included) keeps what arrived under its own name (`<path>.failed-<time>`, or the first free
`<path>.failed-<time>.<n>` where that is taken), so nothing fetched is ever removed. Every file is written as
`idtrack_reproducibility.rawfile` says: under a temporary name of its own, then renamed, never into a file that is
there; a file found under its name without its row (a run stopped between the two) is recorded from its bytes, `check`
`recovered`, and not asked again. An answer of a service that names an error
(BioMart's `Query ERROR: ...` with HTTP status 200) is such a failed attempt too, and stops the step with the answer's
first line: it is never stored as data nor asked again. Directory listings are fetched files like any other
(`<folder>/index.html`).

Only a process that fetches asks the network (`allow_network`: the cli allows it for the steps declared to fetch and
for the commands that size a fetch from Ensembl's listings); every other step reads the store, and a file or listing
the store lacks stops it with the name of the step that fetches it.
"""
import datetime
import hashlib
import os
import re
import subprocess
import time
import urllib.request

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility import rawfile

HOST = "https://ftp.ensembl.org/pub/"
AGENT = "python-urllib"  # a generic client name, no contact address
PAUSE = 1.0  # seconds between two requests to the host
COLUMNS = ["address", "path", "time", "bytes", "sha256", "status", "check"]
_last = [0.0]
NETWORK = dict(allowed=False)  # whether this process may ask the network (`allow_network`)


def allow_network(allowed=True):
    """Let this process ask the network for what the store lacks (only the steps that fetch do)."""
    NETWORK["allowed"] = bool(allowed)


def root():
    """The experiment's folder in the data root."""
    return os.path.join(CFG.get().experiments, "sequence")


def raw_dir():
    return os.path.join(root(), "raw")


def index_path():
    return os.path.join(raw_dir(), "SOURCES.tsv")


def read_index():
    """{path: row} of the attempts that succeeded (the last one per path)."""
    return {r["path"]: r for r in rawfile.table_rows(index_path())[1] if r.get("status") == "ok"}


def _append(row):
    rawfile.append_row(index_path(), "\t".join(str(row.get(c, "")) for c in COLUMNS), "\t".join(COLUMNS))


def path_of(address):
    """The store's path of an address on Ensembl's FTP (a folder's listing is `<folder>/index.html`)."""
    if not address.startswith(HOST):
        raise ValueError(f"{address}: not on {HOST}")
    rel = address[len(HOST):]
    return rel + "index.html" if rel.endswith("/") or not rel else rel


def local(address):
    return os.path.join(raw_dir(), path_of(address))


def _wait():
    dt = time.time() - _last[0]
    if dt < PAUSE:
        time.sleep(PAUSE - dt)
    _last[0] = time.time()


def bsd_sum(path):
    """The BSD checksum (`sum -r`) Ensembl's `CHECKSUMS` files give: (checksum, blocks of 1 kB)."""
    out = subprocess.run(["sum", "-r", path], capture_output=True, text=True, check=True).stdout.split()
    return int(out[0]), int(out[1])


def fetch(address, checksums=None, tries=4, path=None, check=None, step="fetch"):
    """The local file of `address`, fetched once into the store (a stored file is returned as it is).

    `checksums`: {file name: (sum, blocks)} of the folder's `CHECKSUMS`; the file is checked against it and an
    attempt whose sum differs is kept as failed. `path`: the store's path of an address that is not a file of
    Ensembl's FTP (a query of a service), chosen by the caller and unique to the question asked. `check`: a function
    of the arrived file's path that says why the answer is not what was asked (a service's answer that names an
    error), else None; such an answer is kept as failed and stops the fetch at once, since asking again gets the same
    answer. `step`: the experiment's step that fetches the file, named when a process that may not ask the network
    lacks it."""
    rel = path or path_of(address)
    dest = os.path.join(raw_dir(), rel)
    known = read_index()
    if rel in known:
        if not os.path.exists(dest):
            raise SystemExit(f"{rel}: in the index but missing on disk; the store never fetches a file twice")
        return dest
    if os.path.exists(dest):  # published by a run stopped before its row (rawfile): recorded from its bytes
        got = rawfile.found(dest)
        _append(dict(address=address, path=rel, time=got["time"].astimezone().replace(tzinfo=None).isoformat(
            timespec="seconds"), bytes=got["bytes"], sha256=got["sha256"], status="ok",
            check="recovered: indexed from the stored file"))
        return dest
    if not NETWORK["allowed"]:
        raise SystemExit(f"{rel}: not in the store {raw_dir()}; this step reads the store only: run the sequence "
                         f"experiment's step `{step}` first (it fetches {address})")
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    err = None
    for i in range(tries):
        _wait()
        stamp = datetime.datetime.now().isoformat(timespec="seconds")
        failed = f"{dest}.failed-{stamp.replace(':', '')}"
        part = None
        h, n = hashlib.sha256(), 0
        try:
            req = urllib.request.Request(address, headers={"User-Agent": AGENT})  # noqa: S310 (HTTPS only)
            with urllib.request.urlopen(req, timeout=900) as r, rawfile.create(dest) as fo:
                part = fo.name
                while True:
                    b = r.read(1 << 20)
                    if not b:
                        break
                    h.update(b)
                    n += len(b)
                    fo.write(b)
                rawfile.check_whole(r)  # a body cut short: a failed attempt
        except Exception as e:  # noqa: BLE001
            err = f"{type(e).__name__}: {e}"
            if part is not None:
                rawfile.keep(part, failed)
            _append(dict(address=address, path=rel, time=stamp, bytes=n, sha256=h.hexdigest(),
                         status=f"failed: {err}".replace("\t", " ")))
            time.sleep(10 * (i + 1))
            continue
        why = check(part) if check else None
        if why:
            why = " ".join(str(why).split())
            rawfile.keep(part, failed)
            _append(dict(address=address, path=rel, time=stamp, bytes=n, sha256=h.hexdigest(),
                         status=f"failed: {why}"))
            if why.startswith("partial"):  # cut short: asked again
                err = why
                time.sleep(10 * (i + 1))
                continue
            raise SystemExit(f"{address}: {why}")
        checked = ""
        name = address.rsplit("/", 1)[1]
        if checksums and name in checksums and not path:
            got = bsd_sum(part)
            if got != checksums[name]:
                rawfile.keep(part, failed)
                _append(dict(address=address, path=rel, time=stamp, bytes=n, sha256=h.hexdigest(),
                             status=f"failed: CHECKSUMS sum {got} != {checksums[name]}"))
                err = "checksum"
                continue
            checked = f"CHECKSUMS sum {got[0]} {got[1]}"
        rawfile.publish(part, dest)
        _append(dict(address=address, path=rel, time=stamp, bytes=n, sha256=h.hexdigest(), status="ok", check=checked))
        return dest
    raise SystemExit(f"{address}: not fetched ({err})")


# A row of the folder listing Ensembl's FTP serves over HTTPS (Apache's table, or its plain form): name, date, size.
LISTING_ROW = re.compile(r'<a href="([^"?/][^"]*)">[^<]*</a>(?:</td><td[^>]*>)?\s*(\d{4}-\d{2}-\d{2} \d{2}:\d{2})\s*'
                         r'(?:</td><td[^>]*>)?\s*([0-9.]+[KMGT]?|-)')
UNIT = {"": 1, "K": 1 << 10, "M": 1 << 20, "G": 1 << 30, "T": 1 << 40}


def listing(folder):
    """[(name, approximate bytes or None for a folder, date)] of a folder of Ensembl's FTP (its stored listing)."""
    if not folder.endswith("/"):
        folder += "/"
    with open(fetch(folder), encoding="utf-8", errors="replace") as fh:
        text = fh.read()
    out = []
    for name, date, size in LISTING_ROW.findall(text):
        if size == "-" or name.endswith("/"):
            out.append((name.rstrip("/"), None, date))
        else:
            m = re.match(r"([0-9.]+)([KMGT]?)$", size)
            out.append((name, int(float(m.group(1)) * UNIT[m.group(2)]), date))
    return out


def checksums(folder):
    """{file name: (sum, blocks)} of a folder's `CHECKSUMS` (empty where the folder has none)."""
    if not folder.endswith("/"):
        folder += "/"
    if "CHECKSUMS" not in {n for n, _, _ in listing(folder)}:
        return {}
    out = {}
    with open(fetch(folder + "CHECKSUMS")) as fh:
        for line in fh:
            f = line.split()
            if len(f) == 3:
                out[f[2]] = (int(f[0]), int(f[1]))
    return out
