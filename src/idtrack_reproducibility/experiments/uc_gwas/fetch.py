"""Fetch the outside files the experiment reads, once, into the store's `raw/`.

Usage:
    python -m idtrack_reproducibility.experiments.uc_gwas.fetch [--only <name> ...] [--list]
    python -m idtrack_reproducibility.experiments.uc_gwas.fetch --import-local <name> <file> <address> <time> <sha256>

The association catalogue's file and HGNC's dated complete set are not fetched here: they are the `knowledge`
experiment's (`knowledge.fetch`), read from its store, and their checksums are in this experiment's manifest
(`sources.tsv`).

Each source (`SOURCES`: a name, its address, what it is) is fetched once: a name with a stored file is never asked
again. The body is kept as it came, under its name in `raw/`, and a row is appended to `raw/index.tsv`: name, address,
what was asked, time (UTC), bytes, sha256, the server's Last-Modified, the HTTP status. A response that is not a 200
(or that breaks off, or ends before its announced length) is kept under `raw/failed/<name>.<time>` (or the first free
`raw/failed/<name>.<time>.<n>` where that is taken) with its own row, and the name is asked again on the next run.
A source of `SOURCES` is either read by a step or kept as a record (`RECORDS`: read by no step; the stored evidence of
the libraries Enrichr serves beside the one read and of how often the library is cited). A source a step reads that
gives no file, whatever its class (`experiments/failure.py`: absent, passing or refused), ends the fetch with a
non-zero exit naming each source with its status, after the other sources were asked. A record that gives no file is
printed with its class and asked again by the next fetch, and does not end the step, since nothing computed depends
on it.
Every file is written as `idtrack_reproducibility.rawfile` says: under a temporary name of its own, then renamed,
never into a file that is there; a file found under its name without its row (a run stopped between the two) is
recorded from its bytes and not asked again. Nothing in `raw/` is overwritten or removed.

`--import-local` takes a file fetched earlier by another step of the work into the store (copied, its sha256 checked
against the one recorded when it was fetched), with the address and time of that fetch: the file is then never
fetched again. A file of `IMPORTED` that the store does not hold is fetched from its address (gnomAD's versioned
release files: the same bytes again).

Politeness: a generic client name and no contact address; one connection at a time; a pause of `PAUSE` seconds
between two requests to one host.
"""
import argparse
import datetime
import hashlib
import os
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

from idtrack_reproducibility import rawfile
from idtrack_reproducibility.experiments import failure as FA
from idtrack_reproducibility.experiments.uc_gwas import paths as P

USER_AGENT = "gene-id-benchmark-client/1.0"
PAUSE = 3.0
INDEX_COLUMNS = ("name", "address", "what", "time", "bytes", "sha256", "last_modified", "status")
ENRICHR = "https://maayanlab.cloud/Enrichr"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest"
GNOMAD = "https://storage.googleapis.com/gcp-public-data--gnomad/release"

SOURCES = [
    ("enrichr_dataset_statistics.json", f"{ENRICHR}/datasetStatistics",
     "Enrichr's list of its gene-set libraries (name, number of terms and genes, category)"),
    ("enrichr_GWAS_Catalog_2019.txt", f"{ENRICHR}/geneSetLibrary?mode=text&libraryName=GWAS_Catalog_2019",
     "Enrichr's library GWAS_Catalog_2019: one gene set per trait, as Enrichr serves it for enrichment"),
    ("enrichr_GWAS_Catalog_2023.txt", f"{ENRICHR}/geneSetLibrary?mode=text&libraryName=GWAS_Catalog_2023",
     "Enrichr's library GWAS_Catalog_2023: one gene set per trait, as Enrichr serves it for enrichment"),
    ("epmc_GWAS_Catalog_2019.json",
     f"{EPMC}/search?query=%22GWAS_Catalog_2019%22&format=json&pageSize=1000&resultType=lite",
     "Europe PMC: the articles whose text names Enrichr's library GWAS_Catalog_2019 (how often the library is used)"),
    ("epmc_enrichr_gwas_catalog_2019.json",
     f"{EPMC}/search?query=Enrichr%20AND%20%22GWAS%20Catalog%202019%22&format=json&pageSize=1000&resultType=lite",
     "Europe PMC: the articles whose text names Enrichr and its library 'GWAS Catalog 2019'"),
    ("epmc_gwas_catalog_reported_genes.json",
     f"{EPMC}/search?query=%22GWAS%20Catalog%22%20AND%20%22reported%20genes%22&format=json&pageSize=1000&resultType=lite",
     "Europe PMC: the articles whose text names the GWAS Catalog and its reported genes"),
    ("enrichr_GWAS_Catalog_2025.txt", f"{ENRICHR}/geneSetLibrary?mode=text&libraryName=GWAS_Catalog_2025",
     "Enrichr's library GWAS_Catalog_2025: one gene set per trait, as Enrichr serves it for enrichment"),
]
# The sources no step reads (module docstring); tests/test_experiment_uc_gwas.py keeps the declaration true.
RECORDS = frozenset({"enrichr_dataset_statistics.json", "enrichr_GWAS_Catalog_2023.txt", "enrichr_GWAS_Catalog_2025.txt",
                     "epmc_GWAS_Catalog_2019.json", "epmc_enrichr_gwas_catalog_2019.json",
                     "epmc_gwas_catalog_reported_genes.json"})
# Files fetched before this experiment existed and taken into its store with `--import-local` (name, address).
IMPORTED = [
    ("gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz", f"{GNOMAD}/2.1.1/constraint/gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz"),
    ("gnomad.v4.1.constraint_metrics.tsv", f"{GNOMAD}/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv"),
]


def _index_path():
    return P.raw("index.tsv")


def stored():
    """{name: row} of the names stored with a 200."""
    return {r["name"]: r for r in rawfile.table_rows(_index_path())[1] if r.get("status") == "200"}


def _append(row):
    rawfile.append_row(_index_path(), "\t".join(str(row.get(k, "")) for k in INDEX_COLUMNS), "\t".join(INDEX_COLUMNS))


def _recover(name, address, what, when=None):
    """The row of a file found under its name without its row (a run stopped between `publish` and the row),
    recorded from its bytes (its time, the file's, unless `when` is given); it is not asked again."""
    got = rawfile.found(P.raw(name))
    row = dict(name=name, address=address, what=what, time=when or got["time"].strftime("%Y-%m-%dT%H:%M:%SZ"),
               bytes=got["bytes"], sha256=got["sha256"], last_modified="", status="200")
    _append(row)
    return row


def sha256(path, chunk=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(chunk), b""):
            h.update(b)
    return h.hexdigest()


_last = {}


def get(name, address, what, chunk=1 << 20):
    """Fetch `address` into raw/<name> unless stored; return the index row."""
    done = stored()
    if name in done and os.path.exists(P.raw(name)):
        return done[name]
    if os.path.exists(P.raw(name)):
        row = _recover(name, address, what)
        print(f"recovered\t{row['bytes']}\t{name}", flush=True)
        return row
    os.makedirs(P.raw("failed"), exist_ok=True)
    host = urllib.parse.urlparse(address).hostname
    wait = PAUSE - (time.monotonic() - _last.get(host, -1e9))
    if wait > 0:
        time.sleep(wait)
    stamp = datetime.datetime.now(datetime.UTC).strftime("%Y-%m-%dT%H:%M:%SZ")
    part = None
    sha, n, status, lm = hashlib.sha256(), 0, "", ""
    req = urllib.request.Request(address, headers={"User-Agent": USER_AGENT})
    try:
        with urllib.request.urlopen(req, timeout=300) as resp, rawfile.create(P.raw(name)) as out:
            part = out.name
            status, lm = str(resp.status), resp.headers.get("Last-Modified", "")
            for b in iter(lambda: resp.read(chunk), b""):
                out.write(b)
                sha.update(b)
                n += len(b)
            rawfile.check_whole(resp)  # a body cut short: a broken transfer
    except urllib.error.HTTPError as e:
        status = str(e.code)
        with rawfile.create(P.raw(name)) as out:
            part = out.name
            b = e.read()
            out.write(b)
            sha.update(b)
            n = len(b)
    except Exception as e:  # noqa: BLE001  a broken transfer is recorded, kept and asked again next run
        status = f"error:{type(e).__name__}"
    _last[host] = time.monotonic()
    kept = name if status == "200" else f"failed/{name}.{stamp}"
    if part is not None and status == "200":
        rawfile.publish(part, P.raw(name))
    elif part is not None:
        kept = os.path.relpath(rawfile.keep(part, P.raw(kept)), P.raw())
    row = dict(name=kept, address=address, what=what, time=stamp, bytes=n,
               sha256=sha.hexdigest(), last_modified=lm, status=status)
    _append(row)
    print(f"{status}\t{n}\t{name}", flush=True)
    return row


def import_local(name, path, address, when, digest):
    """Take a file fetched earlier into the store, its checksum checked; never overwrites a stored name."""
    if name in stored():
        return stored()[name]
    if sha256(path) != digest:
        raise SystemExit(f"{path}: sha256 differs from the one recorded at its fetch ({digest})")
    os.makedirs(P.raw(), exist_ok=True)
    if os.path.exists(P.raw(name)):  # the file taken in by a run stopped before its row, or other bytes: by its bytes
        same = sha256(P.raw(name)) == digest
        return _recover(name, address, "fetched earlier, taken into the store" if same else
                        "found under its name without its row, recorded from its bytes", when if same else None)
    rawfile.copy_new(path, P.raw(name))
    row = dict(name=name, address=address, what="fetched earlier, taken into the store", time=when,
               bytes=os.path.getsize(P.raw(name)), sha256=digest, last_modified="", status="200")
    _append(row)
    return row


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--import-local", nargs=5, metavar=("NAME", "FILE", "ADDRESS", "TIME", "SHA256"))
    a = ap.parse_args(argv)
    os.makedirs(P.raw(), exist_ok=True)
    if a.import_local:
        print(import_local(*a.import_local))
        return
    todo = list(SOURCES)
    if a.only:
        todo = [t for t in todo if t[0] in a.only]
    done = stored()
    if a.list:
        for n, u, _ in todo + [(n, u, "") for n, u in IMPORTED]:
            print(("stored " if n in done else "missing") + f"\t{n}\t{u}")
        return
    rows = {n: get(n, u, w) for n, u, w in todo}
    if not a.only:  # the release files taken in before, fetched from their addresses where the store lacks them
        rows.update({n: get(n, u, "gnomAD's constraint table of a release, from its address")
                     for n, u in IMPORTED if n not in done})
    sys.exit(_outcome(rows))


def _outcome(rows):
    """The exit of a fetch: a source a step reads that gave no file, whatever its class, is an error naming each with
    its status (the attempts kept under raw/failed/, asked again by the next run); a record that gave none is
    printed with its class (`experiments/failure.py`) and asked again by the next run."""
    def failure(status):
        return FA.of_status(int(status) if status.isdigit() else None)

    failed = sorted(f"{n}: {r['status']}" for n, r in rows.items() if r["status"] != "200" and n not in RECORDS)
    records = sorted(f"{n}: {r['status']} ({failure(r['status'])})" for n, r in rows.items()
                     if r["status"] != "200" and n in RECORDS)
    if records:
        print(f"records not had, asked again by the next fetch (no step reads them): {records}", flush=True)
    return f"uc_gwas: could not have {failed}; the attempts are kept under raw/failed/: submit the step again" \
        if failed else 0


if __name__ == "__main__":
    main()
