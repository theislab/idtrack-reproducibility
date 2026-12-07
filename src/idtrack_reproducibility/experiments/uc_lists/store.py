"""The experiment's store: every file fetched or imported, kept as it came, never overwritten, with an appended index.

    python -m idtrack_reproducibility.experiments.uc_lists.store import --from <SOURCES.tsv> ... [--only <part of an address> ...]
    python -m idtrack_reproducibility.experiments.uc_lists.store fetch <address> ...
    python -m idtrack_reproducibility.experiments.uc_lists.store fetch --all
    python -m idtrack_reproducibility.experiments.uc_lists.store verify

`<experiments>/uc_lists/raw/<host>/<path of the address>` holds each file (an address ending in `/`, a listing, as
`index.html`); `raw/index.tsv` one row per file: address, what was asked, when,
bytes, sha256, the server's Last-Modified, the HTTP status, how it came (`fetched`; `imported` with the file and the
source line it came from: an input that another piece of work fetched is copied in, never fetched again; or
`recovered`: a file found under its name without its row, a run stopped between the two, recorded from its bytes and
not asked again). A failed response (a body shorter than its announced length included) is kept under its own name
(`<name>.failed_<status>`, or the first free `<name>.failed_<status>.<n>` where that is taken: a second failure never
replaces the first); the row of a failure that brought no byte names no file. Every file is written as
`idtrack_reproducibility.rawfile` says: under a temporary name of its own, then renamed, never into a file that is
there. One connection, a pause between requests, a generic client name and no contact address.

Only a stored file (status 200) is never asked again: any failure, of whatever status, is asked again by the next
`fetch`. Every address `fetch` is given is one a step reads (`addresses.txt`): one that cannot be had ends `fetch` with a
non-zero exit, each address named with its status, after the other addresses were asked.
"""
import argparse
import csv
import datetime
import hashlib
import io
import os
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

from idtrack_reproducibility import rawfile
from idtrack_reproducibility.experiments.uc_lists import design as D

USER_AGENT = "gene-id-benchmark-client/1.0"
COLUMNS = ["address", "asked", "time", "bytes", "sha256", "last_modified", "status", "how", "file", "source"]
PAUSE = 2.0


ADDRESSES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "addresses.txt")


def addresses(path=ADDRESSES):
    """The addresses the steps read (`addresses.txt`: one a line, `#` starts a comment)."""
    with open(path) as fh:
        return [x.split("#")[0].strip() for x in fh if x.split("#")[0].strip()]


def raw(*parts):
    return D.area("raw", *parts)


def path_of(address):
    u = urllib.parse.urlparse(address)
    path = u.path.lstrip("/")
    return os.path.join(u.netloc, path + "index.html" if path.endswith("/") or not path else path)


def index():
    return rawfile.table_rows(raw("index.tsv"), quoted=True)[1]


def append(row):
    line = io.StringIO()
    csv.DictWriter(line, COLUMNS, delimiter="\t", lineterminator="\n").writerow({c: row.get(c, "") for c in COLUMNS})
    rawfile.append_row(raw("index.tsv"), line.getvalue().rstrip("\n"), "\t".join(COLUMNS))


def recover(address, dest):
    """Record a file found under its name without its row (a run stopped between `publish` and the row) from its
    bytes; it is not asked again."""
    got = rawfile.found(dest)
    append(dict(address=address, asked="GET", time=got["time"].replace(microsecond=0).isoformat(), bytes=got["bytes"],
                sha256=got["sha256"], status="200", how="recovered", file=path_of(address)))


def have(address):
    return any(r["address"] == address and r["status"] == "200" for r in index())


def local(address):
    """The stored file of an address (raises when the store does not hold it)."""
    for r in index():
        if r["address"] == address and r["status"] == "200":
            return raw(r["file"])
    raise SystemExit(f"{address} is not in the store: run `store fetch` or `store import` first")


def now():
    return datetime.datetime.now(datetime.timezone.utc).replace(microsecond=0).isoformat()


def import_sources(sources, only=()):
    """Copy the files a SOURCES.tsv of earlier work lists (address, time, bytes, sha256[, name]) into the store (with
    `only`, the addresses that contain one of its strings)."""
    for src in sources:
        folder = os.path.dirname(src)
        with open(src, newline="") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 4 or not f[0].startswith("http"):
                    continue
                address, when, size, sha = f[:4]
                if only and not any(o in address for o in only):
                    continue
                name = f[4] if len(f) > 4 and f[4] else os.path.basename(urllib.parse.urlparse(address).path)
                if have(address):
                    continue
                orig = os.path.join(folder, name)
                if not os.path.exists(orig):
                    print("not found", orig, file=sys.stderr)
                    continue
                if D.checksum(orig) != sha:
                    print("checksum differs, not imported", orig, file=sys.stderr)
                    continue
                dest = raw(path_of(address))
                os.makedirs(os.path.dirname(dest), exist_ok=True)
                if not os.path.exists(dest):
                    rawfile.copy_new(orig, dest)
                elif D.checksum(dest) != sha:  # a file of other bytes under the name: recorded as it is
                    recover(address, dest)
                    print("recovered, not imported (other bytes under its name)", address, file=sys.stderr)
                    continue
                append(dict(address=address, asked="GET", time=when, bytes=size, sha256=sha, status="200",
                                  how="imported", file=path_of(address), source=f"{src}\t{line.strip()}"))
                print("imported", address, flush=True)


def fetch(addresses):
    failed = []
    for address in addresses:
        if have(address):
            print("stored", address)
            continue
        dest = raw(path_of(address))
        if os.path.exists(dest):
            recover(address, dest)
            print("recovered", address, flush=True)
            continue
        os.makedirs(os.path.dirname(dest), exist_ok=True)
        req = urllib.request.Request(address, headers={"User-Agent": USER_AGENT})
        t = now()
        part = None
        try:
            with urllib.request.urlopen(req, timeout=120) as resp, rawfile.create(dest) as fh:
                part = fh.name
                h = hashlib.sha256()
                n = 0
                for b in iter(lambda: resp.read(1 << 20), b""):
                    fh.write(b)
                    h.update(b)
                    n += 1 << 20 if len(b) == 1 << 20 else len(b)
                rawfile.check_whole(resp)  # a body cut short: a failed response
                lm = resp.headers.get("Last-Modified", "")
                status = resp.status
            rawfile.publish(part, dest)
            part = None
            append(dict(address=address, asked="GET", time=t, bytes=os.path.getsize(dest), sha256=h.hexdigest(),
                              last_modified=lm, status=str(status), how="fetched", file=path_of(address)))
            print("fetched", address, os.path.getsize(dest), flush=True)
        except Exception as e:  # noqa: BLE001  a failed response is recorded and kept under its own name
            code = getattr(e, "code", "error")
            kept = None
            if part is not None:  # what arrived before the transfer broke
                kept = rawfile.keep(part, f"{dest}.failed_{code}")
            elif isinstance(e, urllib.error.HTTPError):  # the server's answer
                kept = rawfile.write_kept(f"{dest}.failed_{code}", e.read())
            append(dict(address=address, asked="GET", time=t, status=str(code), how="fetched",
                        file=os.path.relpath(kept, raw()) if kept else "", source=repr(e)[:300]))
            print("failed", address, code, flush=True)
            failed.append(f"{address}: {code}")
        time.sleep(PAUSE)
    if failed:
        raise SystemExit("uc_lists: could not have " + "; ".join(failed) + "; the attempts are kept in the store under "
                         "their own names: submit the step again")


def verify():
    bad = []
    for r in index():
        if r["status"] == "200":
            p = raw(r["file"])
            if not os.path.exists(p) or D.checksum(p) != r["sha256"]:
                bad.append(r["address"])
    return bad


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("what", choices=["import", "fetch", "verify"])
    ap.add_argument("--all", action="store_true", help="every address of the experiment's addresses.txt")
    ap.add_argument("--from", dest="sources", nargs="*", default=[])
    ap.add_argument("--only", nargs="*", default=[], help="import only addresses that contain one of these strings")
    ap.add_argument("addresses", nargs="*")
    a = ap.parse_args(argv)
    if a.what == "import":
        import_sources(a.sources, a.only)
    elif a.what == "fetch":
        fetch(a.addresses + (addresses() if a.all else []))
    else:
        bad = verify()
        print("\n".join(bad) or "all files match their checksums")
        if bad:
            raise SystemExit(1)


if __name__ == "__main__":
    main()
