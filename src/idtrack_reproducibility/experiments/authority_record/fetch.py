"""Fetch the committees' dated files into the experiment's store (`store.py`), once.

Usage: python -m idtrack_reproducibility.experiments.authority_record.fetch [listing] [hgnc] [vgnc] [mgi] [bioc] [--dry]

- `listing`: the object listing of HGNC's and VGNC's public download bucket (Google Cloud Storage's JSON listing,
  every page stored as fetched: `raw/listing/`);
- `hgnc`: from the stored listing, every dated archive of HGNC's complete set (`hgnc/archive/archive/{monthly,
  quarterly}/tsv/hgnc_complete_set_<date>.{txt,tsv}`), every dated withdrawn list (`withdrawn_<date>`) and every
  quarterly list of symbol changes (`symbol-changes-*`); an object whose md5 another chosen object has is not fetched
  (the same bytes under two names: the `.txt` and `.tsv` of one date, a quarterly file also kept as monthly), and the
  choice is written beside (`raw/hgnc/choice.tsv`: every listed object, the one fetched for its bytes; it takes its
  name anew only where the listing changed it, and the stored file is never written into); and the archive's README;
- `vgnc`: VGNC's gene sets of the organisms the truth store lacks (pig), as listed;
- `mgi`: the index page of MGI's reports (what MGI publishes; the reports themselves are in the truth store);
- `zfin`: the zebrafish committee's current files, for the organism held out for every rule of place: its gene records
  paired with Ensembl's genes (`ensembl_1_to_1.txt`: ZFIN stores only the one-to-one associations) and its former
  identifiers with the current ones they were merged into (`zdb_history.txt`);
- `bioc`: the dated source of names before HGNC's archive begins (and the only dated one for mouse, whose committee
  keeps no archive): NCBI keeps no dated copies of its gene table (`gene/DATA/ARCHIVE/` holds `gene2sts`,
  `gene2unigene`, `gene2vega` only), but Bioconductor has packaged NCBI Gene's table of each organism at every one of
  its releases since 2008 (`org.Hs.eg.db`, `org.Mm.eg.db`, with the date of NCBI's files they were made from inside):
  for every Bioconductor release `BIOC_RELEASES`, its annotation repository's `PACKAGES` index and the two packages it
  lists, each stored as fetched (a release that answers 404 is kept as such).

A request that gives no file is read by the rule of `experiments/failure.py`: absent (HTTP 404 or 410), passing (no
answer, a time-out, a body cut short, a 5xx, a 408 or a 429) or refused (any other status). The store keeps every
answer under its own row; a row with an error (every failed one) is no stored answer, so the next run asks it again,
an absent one included. What a step reads that cannot be had, whatever its class, ends the run with a non-zero exit
naming each request with its status, after the run's other requests were asked: the listing's pages (at once: the
choice reads them), HGNC's chosen archive files (`symbols`, `dated`), the Bioconductor packages a stored `PACKAGES`
lists (`bioc`) and ZFIN's two files (`held_out`). A release's `PACKAGES` index is a candidate: a release that
answers that it holds none (absent) has no package to fetch and is passed over; another failure ends the run.

Records: `RECORDS` (MGI's reports index, VGNC's pig set, the HGNC archive's README) are read by no step; they are the
stored evidence of what the experiment's page cites. A record is asked and classed like any other request; its
failure is printed with its class, does not end the run, and is asked again by the next one.

The current HGNC set and withdrawn list, MGI's `MRK_List1.rpt`, `MRK_List2.rpt`, `MRK_ENSEMBL.rpt` and NCBI's
`gene_history`, `gene_info` and `gene2ensembl` (rows of each organism) are in the truth store (`truth/<organism>/hgnc`,
`mgi`, `ncbi`, each line of its `SOURCES.tsv`): read there, not fetched again.
"""
import argparse
import json
import os
import re
import urllib.parse

from idtrack_reproducibility import rawfile
from idtrack_reproducibility.experiments import failure as FA
from idtrack_reproducibility.experiments.authority_record import store as S

BUCKET = "public-download-files"
LIST_URL = f"https://storage.googleapis.com/storage/v1/b/{BUCKET}/o"
PREFIXES = ("hgnc/archive/", "vgnc/")
HGNC_FILE = re.compile(r"^hgnc/archive/archive/(monthly|quarterly)/tsv/"
                       r"(hgnc_complete_set_\d{4}-\d{2}-\d{2}|withdrawn_\d{4}-\d{2}-\d{2}|symbol-changes-[a-z]+-\d{4}-\d{2}-\d{2})"
                       r"\.(txt|tsv)$")
HGNC_README = ("hgnc/archive/archive/README.txt",)  # what the archive's folders hold, in HGNC's words
VGNC_WANTED = re.compile(r"^vgnc/tsv/pig/pig_vgnc_gene_set_All\.tsv$")
BIOC = "https://bioconductor.org/packages/{v}/data/annotation/src/contrib/"
BIOC_RELEASES = ["2.0", "2.1", "2.2", "2.3", "2.4", "2.5", "2.6", "2.7", "2.8", "2.9", "2.10", "2.11", "2.12", "2.13",
                 "2.14", "3.0", "3.1", "3.2", "3.3", "3.4", "3.5", "3.6", "3.7", "3.8", "3.9", "3.10", "3.11", "3.12",
                 "3.13", "3.14", "3.15", "3.16", "3.17", "3.18", "3.19", "3.20", "3.21", "3.22"]
BIOC_PACKAGES = ("org.Hs.eg.db", "org.Mm.eg.db")
MGI_INDEX = "https://www.informatics.jax.org/downloads/reports/index.html"
ZFIN = ("https://zfin.org/downloads/ensembl_1_to_1.txt", "https://zfin.org/downloads/zdb_history.txt")
# What no step reads (module docstring, "Records"): the stores `mgi` (MGI_INDEX) and `vgnc` (VGNC_WANTED), and the
# archive's README among HGNC's objects; tests/test_experiment_authority_record.py keeps it true
RECORDS = ("mgi", "vgnc") + HGNC_README


class Fetches(FA.Fetches):
    """The run's failed requests (`experiments/failure.py`); `record` reports a record's failure without ending."""

    who = "authority_record"

    def record(self, row, log=print):
        kind = FA.of_row(row)
        if kind:
            log(f"record not had, asked again by the next run (no step reads it): {FA.said(row)} ({kind})")
        return row


def _own(f):
    """(the fetches to remember failures in, whether this call ends them): a step called alone ends its own."""
    return (Fetches(), True) if f is None else (f, False)


def list_url(prefix, token=None):
    q = dict(prefix=prefix, maxResults="1000", fields="items(name,size,md5Hash,updated),nextPageToken")
    if token:
        q["pageToken"] = token
    return LIST_URL + "?" + urllib.parse.urlencode(q)


def listing(polite, log=print):
    st = S.store("listing")
    n = 0
    for prefix in PREFIXES:
        token = None
        while True:
            row = S.download(st, list_url(prefix, token), f"bucket listing {prefix}", polite)
            if FA.of_row(row):  # the next page's address is in this one: the walk cannot go on
                FA.stop("authority_record", [row])
            page = json.load(open(os.path.join(st.folder, row["file"])))
            n += len(page.get("items", []))
            token = page.get("nextPageToken")
            if not token:
                break
    log(f"listing: {n} objects")
    return n


def listed():
    """[object] of every stored listing page (name, size, md5Hash, updated)."""
    st = S.store("listing")
    out, seen = [], set()
    for r in sorted(st.rows.values(), key=lambda r: r["asked_at"]):
        if r.get("file") and r.get("http_status") == 200:
            for it in json.load(open(os.path.join(st.folder, r["file"]))).get("items", []):
                if it["name"] not in seen:
                    seen.add(it["name"])
                    out.append(it)
    return out


def choose_hgnc(objects):
    """[(object, chosen)] of HGNC's archive files: chosen is False for an object whose md5 an earlier-sorted chosen
    object has (the quarterly folder first, `.txt` before `.tsv`)."""
    rows = [o for o in objects if HGNC_FILE.match(o["name"])]
    rows.sort(key=lambda o: (HGNC_FILE.match(o["name"]).group(1) != "quarterly", HGNC_FILE.match(o["name"]).group(2),
                             HGNC_FILE.match(o["name"]).group(3) != "txt"))
    seen, out = set(), []
    for o in rows:
        out.append((o, o["md5Hash"] not in seen))
        seen.add(o["md5Hash"])
    return out


def object_url(name):
    return f"https://storage.googleapis.com/{BUCKET}/{name}"


def write_choice(path, ch):
    """`choice.tsv` of the choice `ch`, written only where the stored table differs: the new table goes to a file of
    its own and then takes the name (`rawfile.write_new`), so that a stored file is never opened for writing."""
    text = "name\tsize\tmd5\tupdated\tfetched\n" + "".join(
        f"{o['name']}\t{o['size']}\t{o['md5Hash']}\t{o['updated']}\t{int(c)}\n" for o, c in ch)
    if os.path.exists(path):
        with open(path) as fh:
            if fh.read() == text:
                return False
    rawfile.write_new(path, text.encode(), derived=True)  # derived from the stored listing
    return True


def hgnc(polite, dry=False, log=print, f=None):
    ch = choose_hgnc(listed())
    os.makedirs(S.raw_dir("hgnc"), exist_ok=True)
    write_choice(os.path.join(S.raw_dir("hgnc"), "choice.tsv"), ch)
    todo = [o for o, c in ch if c] + [o for o in listed() if o["name"] in HGNC_README]
    log(f"hgnc: {len(ch)} archive files listed, {len(todo)} distinct by md5, {sum(int(o['size']) for o in todo):,} bytes")
    if dry:
        return todo
    st, (f, own) = S.store("hgnc"), _own(f)
    for i, o in enumerate(todo):
        row = S.download(st, object_url(o["name"]), o["name"], polite)
        if o["name"] in HGNC_README:
            f.record(row, log)
        elif FA.of_row(f.need(row)):
            log(f"  {o['name']}: {row['error']}")
        elif i % 10 == 0:
            log(f"  {i + 1}/{len(todo)} {o['name']} {row['bytes']:,}")
    if own:
        f.end()
    return todo


def vgnc(polite, dry=False, log=print, f=None):
    """VGNC's pig set, a record (`RECORDS`)."""
    todo = [o for o in listed() if VGNC_WANTED.match(o["name"])]
    log(f"vgnc: {[o['name'] for o in todo]}")
    if not dry:
        st, (f, _) = S.store("vgnc"), _own(f)
        for o in todo:
            f.record(S.download(st, object_url(o["name"]), o["name"], polite), log)
    return todo


def mgi(polite, dry=False, log=print, f=None):
    """MGI's reports index, a record (`RECORDS`)."""
    if not dry:
        row = _own(f)[0].record(S.download(S.store("mgi"), MGI_INDEX, "MGI reports index", polite), log)
        log(f"mgi: index {row.get('bytes')} bytes {row.get('error') or ''}")


def zfin(polite, dry=False, log=print, f=None):
    """ZFIN's current files: each asked once, added to the store, never over a stored file; `held_out` reads both."""
    if dry:
        log(f"zfin: {ZFIN}")
        return ZFIN
    st, (f, own) = S.store("zfin"), _own(f)
    for url in ZFIN:
        row = f.need(S.download(st, url, "ZFIN " + url.rsplit("/", 1)[-1], polite))
        log(f"zfin: {url} {row.get('bytes')} bytes {row.get('error') or ''}")
    if own:
        f.end()
    return ZFIN


def bioc_versions(packages_text):
    """{package: version} of the org packages a `PACKAGES` index lists."""
    out, cur = {}, None
    for line in packages_text.splitlines():
        if line.startswith("Package: "):
            cur = line.split(": ", 1)[1].strip()
        elif line.startswith("Version: ") and cur in BIOC_PACKAGES:
            out[cur] = line.split(": ", 1)[1].strip()
    return out


def bioc(polite, dry=False, log=print, f=None):
    st, (f, own) = S.store("bioc"), _own(f)
    todo = []
    for v in BIOC_RELEASES:
        row = S.download(st, BIOC.format(v=v) + "PACKAGES", f"Bioconductor {v} annotation index", polite)
        if not f.candidate(row):  # a release that holds no index has no package; another failure ends the run
            log(f"bioc {v}: {row.get('error')}")
            continue
        vers = bioc_versions(open(os.path.join(st.folder, row["file"]), errors="replace").read())
        for pkg, ver in sorted(vers.items()):
            todo.append((v, pkg, ver, BIOC.format(v=v) + f"{pkg}_{ver}.tar.gz"))
    seen = set()
    for v, pkg, ver, url in todo:
        if (pkg, ver) in seen:  # one package version listed by two releases: fetched once
            continue
        seen.add((pkg, ver))
        if dry:
            log(f"bioc {v} {pkg} {ver}")
            continue
        row = f.need(S.download(st, url, f"Bioconductor {v} {pkg} {ver}", polite))
        log(f"bioc {v} {pkg} {ver}: {row.get('bytes')} {row.get('error') or ''}")
    if own:
        f.end()
    return todo


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("steps", nargs="*", default=["listing", "hgnc", "vgnc", "mgi"])
    ap.add_argument("--dry", action="store_true", help="say what would be fetched (the listing is fetched)")
    a = ap.parse_args(argv)
    polite, f = S.Polite(), Fetches()
    for step in a.steps:
        if step == "listing":
            listing(polite)
        elif step == "hgnc":
            hgnc(polite, a.dry, f=f)
        elif step == "vgnc":
            vgnc(polite, a.dry, f=f)
        elif step == "bioc":
            bioc(polite, a.dry, f=f)
        elif step == "mgi":
            mgi(polite, a.dry, f=f)
        elif step == "zfin":
            zfin(polite, a.dry, f=f)
        else:
            raise SystemExit(f"unknown step {step}")
    f.end()


if __name__ == "__main__":
    main()
