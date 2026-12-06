"""The store of what the rebuild experiment fetches: Ensembl's GTF files, kept as fetched, fetched once, indexed.

Every file is fetched over HTTPS into `<experiments>/rebuild/raw/<path>`, the path mirroring the address below
`https://ftp.ensembl.org/pub/` (a folder's listing is `<folder>/index.html`), one connection at a time, with a pause
between requests and a generic client name with no contact address. The index `raw/SOURCES.tsv` gets one appended row
per attempt: the address, what was asked, the path, the time, the bytes, the sha256, the server's Last-Modified, the
status (`ok`, or `failed: <why>`) and the check made against the folder's `CHECKSUMS` where Ensembl publishes one. A
path with an `ok` row is never fetched again or overwritten; a failed attempt (a body shorter than its announced length
included) keeps what arrived under its own name (`<path>.failed-<time>`, or the first free `<path>.failed-<time>.<n>`
where that is taken), so nothing fetched is ever removed. Every file is written as `idtrack_reproducibility.rawfile`
says: under a temporary name of its own, then renamed, never into a file that is there; a file found under its name
without its row (a run stopped between the two) is recorded from its bytes, `check` `recovered`, and not asked again.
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
PAUSE = 2.0  # seconds between two requests to the host
COLUMNS = ["address", "asked", "path", "time", "bytes", "sha256", "last_modified", "status", "check"]
_last = [0.0]


def root():
    """The experiment's folder of the data root."""
    return os.path.join(CFG.get().experiments, "rebuild")


def raw_dir():
    return os.path.join(root(), "raw")


def index_path():
    return os.path.join(raw_dir(), "SOURCES.tsv")


def read_index():
    """{path: row} of the attempts that succeeded."""
    return {r["path"]: r for r in rawfile.table_rows(index_path())[1] if r.get("status") == "ok"}


def _append(row):
    rawfile.append_row(index_path(), "\t".join(str(row.get(c, "")).replace("\t", " ").replace("\n", " ")
                                                for c in COLUMNS), "\t".join(COLUMNS))


def path_of(address):
    """The store's path of an address on Ensembl's FTP site."""
    if not address.startswith(HOST):
        raise ValueError(f"{address}: not on {HOST}")
    rel = address[len(HOST):]
    return rel + "index.html" if rel.endswith("/") or not rel else rel


def _wait():
    dt = time.time() - _last[0]
    if dt < PAUSE:
        time.sleep(PAUSE - dt)
    _last[0] = time.time()


def bsd_sum(path):
    """The BSD checksum (`sum -r`) that Ensembl's `CHECKSUMS` files give: (checksum, blocks of 1 kB)."""
    out = subprocess.run(["sum", "-r", path], capture_output=True, text=True, check=True).stdout.split()
    return int(out[0]), int(out[1])


def fetch(address, asked="", checksums=None, tries=4):
    """The local file of `address`, fetched once into the store (a stored file is returned as it is).

    `checksums`: {file name: (sum, blocks)} of the folder's `CHECKSUMS`; an attempt whose sum differs is kept as
    failed."""
    rel = path_of(address)
    dest = os.path.join(raw_dir(), rel)
    if rel in read_index():
        if not os.path.exists(dest):
            raise SystemExit(f"{rel}: in the index but missing on disk; the store never fetches a file twice")
        return dest
    if os.path.exists(dest):  # published by a run stopped before its row (rawfile): recorded from its bytes
        got = rawfile.found(dest)
        _append(dict(address=address, asked=asked, path=rel, time=got["time"].astimezone().replace(tzinfo=None)
                     .isoformat(timespec="seconds"), bytes=got["bytes"], sha256=got["sha256"], status="ok",
                     check="recovered: indexed from the stored file"))
        return dest
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    err = None
    for i in range(tries):
        _wait()
        stamp = datetime.datetime.now().isoformat(timespec="seconds")
        failed = f"{dest}.failed-{stamp.replace(':', '')}"
        part = None
        h, n, modified = hashlib.sha256(), 0, ""
        try:
            req = urllib.request.Request(address, headers={"User-Agent": AGENT})
            with urllib.request.urlopen(req, timeout=900) as r, rawfile.create(dest) as fo:
                part = fo.name
                modified = r.headers.get("Last-Modified", "")
                while True:
                    b = r.read(1 << 20)
                    if not b:
                        break
                    h.update(b)
                    n += len(b)
                    fo.write(b)
                rawfile.check_whole(r)  # a body cut short: a failed attempt
        except Exception as e:  # noqa: BLE001 - a failed attempt is recorded and kept, then tried again
            err = f"{type(e).__name__}: {e}"
            if part is not None:
                rawfile.keep(part, failed)
            _append(dict(address=address, asked=asked, path=rel, time=stamp, bytes=n, sha256=h.hexdigest(),
                         last_modified=modified, status=f"failed: {err}"))
            time.sleep(15 * (i + 1))
            continue
        check = ""
        name = address.rsplit("/", 1)[1]
        if checksums and name in checksums:
            got = bsd_sum(part)
            if got != checksums[name]:
                rawfile.keep(part, failed)
                _append(dict(address=address, asked=asked, path=rel, time=stamp, bytes=n, sha256=h.hexdigest(),
                             last_modified=modified, status=f"failed: CHECKSUMS sum {got} != {checksums[name]}"))
                err = "checksum"
                continue
            check = f"CHECKSUMS sum {got[0]} {got[1]}"
        rawfile.publish(part, dest)
        _append(dict(address=address, asked=asked, path=rel, time=stamp, bytes=n, sha256=h.hexdigest(),
                     last_modified=modified, status="ok", check=check))
        return dest
    raise SystemExit(f"{address}: not fetched ({err})")


# A row of the folder listing Ensembl's FTP site serves over HTTPS: name, date, size.
LISTING_ROW = re.compile(r'<a href="([^"?/][^"]*)">[^<]*</a>(?:</td><td[^>]*>)?\s*(\d{4}-\d{2}-\d{2} \d{2}:\d{2})\s*'
                         r'(?:</td><td[^>]*>)?\s*([0-9.]+[KMGT]?|-)')


def listing(folder, asked=""):
    """[(name, date)] of a folder of Ensembl's FTP site, from its stored listing."""
    if not folder.endswith("/"):
        folder += "/"
    with open(fetch(folder, asked=asked or "folder listing"), encoding="utf-8", errors="replace") as fh:
        text = fh.read()
    return [(name.rstrip("/"), date) for name, date, _ in LISTING_ROW.findall(text)]


def checksums(folder):
    """{file name: (sum, blocks)} of a folder's `CHECKSUMS` (empty where the folder has none)."""
    if not folder.endswith("/"):
        folder += "/"
    if "CHECKSUMS" not in {n for n, _ in listing(folder)}:
        return {}
    out = {}
    with open(fetch(folder + "CHECKSUMS", asked="the folder's checksums")) as fh:
        for line in fh:
            f = line.split()
            if len(f) == 3:
                out[f[2]] = (int(f[0]), int(f[1]))
    return out
