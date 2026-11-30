"""The experiment's store: every file fetched or imported, kept as it came, never overwritten, with an appended index.

    python -m idtrack_reproducibility.experiments.uc_lists.store import --data <data root> --from <SOURCES.tsv> ... [--only <part of an address> ...]
    python -m idtrack_reproducibility.experiments.uc_lists.store fetch --data <data root> <address> ...
    python -m idtrack_reproducibility.experiments.uc_lists.store verify --data <data root>
    python -m idtrack_reproducibility.experiments.uc_lists.store manifest --data <data root> --root <benchmarks' data root>

`raw/<host>/<path of the address>` holds each file; `raw/index.tsv` one row per file: address, what was asked, when,
bytes, sha256, the server's Last-Modified, the HTTP status, how it came (`fetched`, or `imported` with the file and the
source line it came from: an input that another piece of work fetched is copied in, never fetched again). A failed
response is kept under its own name (`<name>.failed_<status>`). One connection, a pause between requests, a generic
client name and no contact address.
"""
import argparse
import csv
import datetime
import hashlib
import os
import shutil
import sys
import time
import urllib.parse
import urllib.request

from idtrack_reproducibility.experiments.uc_lists import design as D

USER_AGENT = "gene-id-benchmark-client/1.0"
COLUMNS = ["address", "asked", "time", "bytes", "sha256", "last_modified", "status", "how", "file", "source"]
PAUSE = 2.0


def raw(data, *parts):
    return D.area(data, "raw", *parts)


def path_of(address):
    u = urllib.parse.urlparse(address)
    path = u.path.lstrip("/")
    return os.path.join(u.netloc, path + "index.html" if path.endswith("/") or not path else path)


def index(data):
    p = raw(data, "index.tsv")
    return D.read_tsv(p) if os.path.exists(p) else []


def append(data, row):
    p = raw(data, "index.tsv")
    new = not os.path.exists(p)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "a", newline="") as fh:
        w = csv.DictWriter(fh, COLUMNS, delimiter="\t", lineterminator="\n")
        if new:
            w.writeheader()
        w.writerow({c: row.get(c, "") for c in COLUMNS})


def have(data, address):
    return any(r["address"] == address and r["status"] == "200" for r in index(data))


def local(data, address):
    """The stored file of an address (raises when the store does not hold it)."""
    for r in index(data):
        if r["address"] == address and r["status"] == "200":
            return raw(data, r["file"])
    raise SystemExit(f"{address} is not in the store: run `store fetch` or `store import` first")


def now():
    return datetime.datetime.now(datetime.timezone.utc).replace(microsecond=0).isoformat()


def import_sources(data, sources, only=()):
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
                if have(data, address):
                    continue
                orig = os.path.join(folder, name)
                if not os.path.exists(orig):
                    print("not found", orig, file=sys.stderr)
                    continue
                if D.checksum(orig) != sha:
                    print("checksum differs, not imported", orig, file=sys.stderr)
                    continue
                dest = raw(data, path_of(address))
                os.makedirs(os.path.dirname(dest), exist_ok=True)
                if not os.path.exists(dest):
                    shutil.copyfile(orig, dest + ".part")
                    os.replace(dest + ".part", dest)
                append(data, dict(address=address, asked="GET", time=when, bytes=size, sha256=sha, status="200",
                                  how="imported", file=path_of(address), source=f"{src}\t{line.strip()}"))
                print("imported", address, flush=True)


def fetch(data, addresses):
    for address in addresses:
        if have(data, address):
            print("stored", address)
            continue
        dest = raw(data, path_of(address))
        os.makedirs(os.path.dirname(dest), exist_ok=True)
        req = urllib.request.Request(address, headers={"User-Agent": USER_AGENT})
        t = now()
        try:
            with urllib.request.urlopen(req, timeout=120) as resp, open(dest + ".part", "wb") as fh:
                h = hashlib.sha256()
                n = 0
                for b in iter(lambda: resp.read(1 << 20), b""):
                    fh.write(b)
                    h.update(b)
                    n += 1 << 20 if len(b) == 1 << 20 else len(b)
                lm = resp.headers.get("Last-Modified", "")
                status = resp.status
            os.replace(dest + ".part", dest)
            append(data, dict(address=address, asked="GET", time=t, bytes=os.path.getsize(dest), sha256=h.hexdigest(),
                              last_modified=lm, status=str(status), how="fetched", file=path_of(address)))
            print("fetched", address, os.path.getsize(dest), flush=True)
        except Exception as e:  # noqa: BLE001  a failed response is recorded and kept under its own name
            code = getattr(e, "code", "error")
            if os.path.exists(dest + ".part"):
                os.replace(dest + ".part", f"{dest}.failed_{code}")
            append(data, dict(address=address, asked="GET", time=t, status=str(code), how="fetched",
                              file=path_of(address) + f".failed_{code}", source=repr(e)[:300]))
            print("failed", address, code, flush=True)
        time.sleep(PAUSE)


def verify(data):
    bad = []
    for r in index(data):
        if r["status"] == "200":
            p = raw(data, r["file"])
            if not os.path.exists(p) or D.checksum(p) != r["sha256"]:
                bad.append(r["address"])
    return bad


MANIFEST = os.path.join(os.path.dirname(os.path.abspath(__file__)), "manifest.tsv")
# Files of other areas of the benchmarks' data root that the steps read (never written here): the area, the path in it,
# and how they came (each area's own manifest or store index holds their addresses).
READ_ELSEWHERE = [
    ("experiments/vocabularies/raw", "lincs_l1000/GSE92742_Broad_LINCS_gene_info.txt.gz", "the vocabularies experiment's fetch"),
    ("experiments/vocabularies/raw", "cxg_pin_7.0_mm/genes_mus_musculus.csv.gz", "the vocabularies experiment's fetch"),
    ("truth", "homo_sapiens/hgnc/hgnc_complete_set.txt", "the truth store (HGNC's current complete set)"),
    ("truth", "homo_sapiens/hgnc/withdrawn.txt", "the truth store (HGNC's withdrawn symbols)"),
    ("truth", "mus_musculus/mgi/MRK_List1.rpt", "the truth store (MGI's marker list with withdrawn symbols)"),
    ("truth", "mus_musculus/mgi/MRK_ENSEMBL.rpt", "the truth store (MGI's Ensembl report)"),
    ("experiments/authority_record/tables", "ncbi_fate_homo_sapiens.tsv.gz", "the authority experiment's table"),
]


def manifest(data, root):
    """Write the subpackage's manifest: every file of the store (address, bytes, sha256, date, how it came, whether it can
    be fetched again byte for byte) and the files of other areas the steps read, with their checksums."""
    rows = []
    for r in index(data):
        if r["status"] != "200":
            rows.append(dict(source=r["address"], bytes="", sha256="", date=r["time"], how=f"{r['how']} (failed: {r['status']})",
                             again="asked again by `store fetch`"))
            continue
        static = "cf.10xgenomics.com" in r["address"] or "ftp.ncbi.nlm.nih.gov/geo/" in r["address"] or \
            "ftp.ensembl.org" in r["address"] or "storage.googleapis.com" in r["address"]
        again = ("byte for byte (a fixed file of an archive)" if static and not r["address"].endswith("/")
                 else "a listing: the stored response only")
        rows.append(dict(source=r["address"], bytes=r["bytes"], sha256=r["sha256"], date=r["time"], how=r["how"], again=again))
    for area, path, how in READ_ELSEWHERE:
        p = os.path.join(root, area, path)
        if os.path.exists(p):
            rows.append(dict(source=f"<data root>/{area}/{path}", bytes=os.path.getsize(p), sha256=D.checksum(p), date="",
                             how=f"read only: {how}", again="from that area of the data root"))
    D.write_tsv(MANIFEST, rows, ["source", "bytes", "sha256", "date", "how", "again"])
    return MANIFEST


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("what", choices=["import", "fetch", "verify", "manifest"])
    ap.add_argument("--root", help="the benchmarks' data root (for `manifest`)")
    ap.add_argument("--data", required=True)
    ap.add_argument("--from", dest="sources", nargs="*", default=[])
    ap.add_argument("--only", nargs="*", default=[], help="import only addresses that contain one of these strings")
    ap.add_argument("addresses", nargs="*")
    a = ap.parse_args(argv)
    if a.what == "import":
        import_sources(a.data, a.sources, a.only)
    elif a.what == "fetch":
        fetch(a.data, a.addresses)
    elif a.what == "manifest":
        print(manifest(a.data, a.root))
    else:
        bad = verify(a.data)
        print("\n".join(bad) or "all files match their checksums")
        if bad:
            raise SystemExit(1)


if __name__ == "__main__":
    main()
