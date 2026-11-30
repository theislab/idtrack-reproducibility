"""The frame: the GEO series that hold a gene list, and how each list can be reached without the matrix
(docs/experiments/survey.md, "The frame").

1. **The universe** (`enumerate_universe`): the series NCBI's query service finds for `UNIVERSE_TERM` (a text proxy
   for single-cell series: `gse[ETYP]` and one of the words single cell, single-cell, scRNA-seq, snRNA-seq, single
   nucleus, single-nucleus in any field), paged by `esearch` and described by `esummary` (accession, first public
   date, organisms, the types of the supplementary files, the number of samples), one request per 200 series. The
   answers of one day are stored under that day's name, so the universe is a snapshot of a day.
2. **The holdings of a series** (`series_files`): the listing of its `suppl/` folder and, where the folder holds a
   `RAW.tar`, its `filelist.txt` (the members of the archive with their exact sizes; each member is also a file of its
   own in its sample's folder `samples/GSM<range>nnn/GSM<n>/suppl/`).
3. **The kind of each file** (`file_kind`), by its name and size: a gene list (`features`, `genes` or `gene` before a
   `.tsv`, `.csv` or `.txt` ending, compressed or not, of at most `LIST_MAX_BYTES`), a barcode list, a sparse matrix,
   an HDF5 matrix (10x `.h5`, AnnData `.h5ad`, `.loom`; compressed, `hdf5_gz`: no range reaches inside), a bundle (`.tar.gz`, `.zip`: a list inside a compressed
   archive), an R object (`.rds`, `.rda`, `.RData`), a dense table (a larger `.txt`, `.csv` or `.tsv`), or other.
4. **The reach of a series' list** (`holding`): `alone` when a gene list is a file of its own (in the series' folder or
   in a sample's); `range` when the list lies only inside a file that can be read in part (an HDF5 group, by byte ranges;
   a member of a compressed bundle, by reading the archive's head); `table` when only a dense table holds the genes (its
   header or its first column); `none` when no file holds a list that can be read without the whole object (R objects
   only, or nothing).
"""
import collections
import html
import json
import math
import os
import re

from idtrack_reproducibility.experiments.survey import store as S

UNIVERSE_TERM = ('gse[ETYP] AND ("single cell" OR "single-cell" OR scRNA-seq OR snRNA-seq OR "single nucleus" OR '
                 '"single-nucleus")')
PAGE_IDS = 10000  # esearch: identifiers per page
PAGE_SUMMARIES = 200  # esummary: series per request (a GET of 200 identifiers)
# The largest gene list seen as a file of its own is a few hundred kilobytes compressed (60,000 features of about 60
# bytes each are 3.6 MB uncompressed): a file named like a list and larger than this is a table, not a list.
LIST_MAX_BYTES = 8 * 1024 * 1024

LIST_RE = re.compile(r"(?:^|[._-])(?:features?|genes?)\.(?:tsv|csv|txt)(?:\.gz)?$", re.I)
BARCODES_RE = re.compile(r"(?:^|[._-])barcodes?\.(?:tsv|csv|txt)(?:\.gz)?$", re.I)
MTX_RE = re.compile(r"\.mtx(?:\.gz)?$", re.I)
H5_RE = re.compile(r"\.(?:h5|hdf5)$", re.I)
H5AD_RE = re.compile(r"\.h5ad$", re.I)
LOOM_RE = re.compile(r"\.loom$", re.I)
HDF5_GZ_RE = re.compile(r"\.(?:h5|hdf5|h5ad|loom)\.(?:gz|bz2|zip)$", re.I)  # a compressed HDF5 file: no range reaches in
BUNDLE_RE = re.compile(r"\.(?:tar\.gz|tgz|zip|tar\.bz2)$", re.I)
TAR_RE = re.compile(r"\.tar$", re.I)
RDS_RE = re.compile(r"\.(?:rds|rda|rdata|robj|h5seurat|qs)(?:\.gz)?$", re.I)
TABLE_RE = re.compile(r"\.(?:tsv|csv|txt|tab)(?:\.gz|\.bz2)?$|\.xlsx?$", re.I)
GSM_RE = re.compile(r"^(GSM\d+)")
KINDS = ("list", "barcodes", "mtx", "h5", "h5ad", "loom", "hdf5_gz", "bundle", "tar", "rds", "table", "other")
REACH = ("alone", "range", "table", "none")


def range_folder(accession):
    """`GSE149689` -> `GSE149nnn` (GEO: the last three digits replaced by `nnn`)."""
    head = accession[:-3] if len(accession) > 6 else accession[:3]
    return f"{head}nnn"


def series_url(accession, sub="suppl/"):
    return f"{S.FTP}series/{range_folder(accession)}/{accession}/{sub}"


def sample_url(gsm, name):
    return f"{S.FTP}samples/{range_folder(gsm)}/{gsm}/suppl/{name}"


# ---------------------------------------------------------------------------------------------------------- universe

def enumerate_universe(fetcher, day, term=UNIVERSE_TERM, log=print):
    """[esummary record] of every series the term finds, from the answers stored under `day` (fetched if missing)."""
    ids, start, count = [], 0, None
    while count is None or start < count:
        r = fetcher.eutils("esearch.fcgi", f"universe_{day}_esearch_{start}",
                           dict(db="gds", term=term, retmax=PAGE_IDS, retstart=start, retmode="json"))
        res = json.loads(fetcher.store.read(r["endpoint"]))["esearchresult"]
        count = int(res["count"])
        ids.extend(res["idlist"])
        start += PAGE_IDS
    ids = list(dict.fromkeys(ids))
    log(f"universe {day}: {count} series counted, {len(ids)} identifiers")
    out = []
    for i in range(0, len(ids), PAGE_SUMMARIES):
        out.extend(summaries(fetcher, day, ids[i:i + PAGE_SUMMARIES], f"{i}", log))
    return out, count


def summaries(fetcher, day, batch, name, log=print):
    """The esummary records of a batch. A page the service refuses (its JSON is limited to 10 MB: a series of many
    thousand samples overflows it) is asked again in ten parts, down to single series; a single series it still refuses
    is recorded by its accession alone (`summarized` False; a series' uid is 2 followed by its number in eight
    digits)."""
    r = fetcher.eutils("esummary.fcgi", f"universe_{day}_esummary_{name}",
                       dict(db="gds", id=",".join(batch), retmode="json"))
    res = {}
    if r.get("http_status") == 200:
        res = json.loads(fetcher.store.read(r["endpoint"])).get("result", {})
    if all(uid in res for uid in batch):
        return [summary_row(res[uid]) for uid in batch]
    log(f"esummary {name}: {sum(uid in res for uid in batch)} of {len(batch)} summarized; asked again in parts")
    if len(batch) == 1:
        uid = batch[0]
        return [dict(accession=f"GSE{int(uid[1:])}", uid=uid, summarized=False)]
    step = max(1, math.ceil(len(batch) / 10))
    out = []
    for j in range(0, len(batch), step):
        out.extend(summaries(fetcher, day, batch[j:j + step], f"{name}_{j}_{step}", log))
    return out


def summary_row(u):
    taxa = [t.strip() for t in (u.get("taxon") or "").split(";") if t.strip()]
    pdat = u.get("pdat") or ""
    return dict(accession=u.get("accession"), uid=u.get("uid"), pdat=pdat.replace("/", "-"),
                year=int(pdat[:4]) if pdat[:4].isdigit() else None, organisms=taxa, gdstype=u.get("gdstype"),
                suppfile=[t.strip() for t in (u.get("suppfile") or "").split(",") if t.strip()],
                n_samples=u.get("n_samples"), gpl=u.get("gpl"), title=u.get("title"))


# ---------------------------------------------------------------------------------------------------------- listings

LISTING_ROW = re.compile(r'<a href="([^"/?][^"]*)">[^<]*</a>\s+(\d{4}-\d{2}-\d{2} \d{2}:\d{2})\s+(\S+)')
SIZE_UNITS = {"": 1, "K": 1024, "M": 1024 ** 2, "G": 1024 ** 3, "T": 1024 ** 4}


def listing_size(text):
    """The size of a listing row ('298K', '1.2G', '512') in bytes, rounded as the listing rounds it; None for '-'."""
    m = re.match(r"^([\d.]+)([KMGT]?)$", text)
    return int(float(m.group(1)) * SIZE_UNITS[m.group(2)]) if m else None


def parse_listing(text):
    """[(name, modified, approximate bytes)] of an FTP folder's HTML listing (folders end in '/')."""
    out = []
    for m in LISTING_ROW.finditer(text):
        out.append((html.unescape(m.group(1)), m.group(2), listing_size(m.group(3))))
    return out


def parse_filelist(text):
    """[(name, time, bytes, type)] of the files a `filelist.txt` lists (the archive's own row left out)."""
    out = []
    for line in text.splitlines():
        p = line.split("\t")
        if len(p) >= 5 and p[0] == "File":
            out.append((p[1], p[2], int(p[3]) if p[3].isdigit() else None, p[4]))
    return out


def file_kind(name, size=None):
    base = name.rsplit("/", 1)[-1]
    if BARCODES_RE.search(base):
        return "barcodes"
    if LIST_RE.search(base):
        return "list" if size is None or size <= LIST_MAX_BYTES else "table"
    for kind, rx in (("mtx", MTX_RE), ("hdf5_gz", HDF5_GZ_RE), ("h5ad", H5AD_RE), ("loom", LOOM_RE), ("h5", H5_RE),
                     ("bundle", BUNDLE_RE),
                     ("tar", TAR_RE), ("rds", RDS_RE), ("table", TABLE_RE)):
        if rx.search(base):
            return kind
    return "other"


def series_files(fetcher, accession):
    """The files of a series: [{name, where ('series' or the GSM), bytes, exact, kind, url}] and the listing's status."""
    lst = fetcher.get(series_url(accession), f"{accession}/_listing_suppl.html", accession, ext="html")
    if lst.get("http_status") != 200:
        return [], f"listing HTTP {lst.get('http_status')} {lst.get('error') or ''}".strip()
    files = []
    tars = []
    for name, _when, size in parse_listing(fetcher.store.read(lst["endpoint"]).decode("utf-8", "replace")):
        if name.endswith("/"):
            continue
        if name == "filelist.txt":
            continue
        if re.match(rf"^{accession}_RAW\.tar$", name):
            tars.append(name)
            continue
        files.append(dict(name=name, where="series", bytes=size, exact=False, kind=file_kind(name, size),
                          url=series_url(accession) + name))
    status = "ok"
    if tars:
        fl = fetcher.get(series_url(accession) + "filelist.txt", f"{accession}/filelist.txt", accession, ext="txt")
        if fl.get("http_status") != 200:
            status = f"filelist HTTP {fl.get('http_status')} {fl.get('error') or ''}".strip()
        else:
            for name, _when, size, _typ in parse_filelist(fetcher.store.read(fl["endpoint"]).decode("utf-8", "replace")):
                m = GSM_RE.match(name)
                where = m.group(1) if m else "raw_tar"
                url = sample_url(where, name) if m else None
                files.append(dict(name=name, where=where, bytes=size, exact=True, kind=file_kind(name, size), url=url))
    return files, status


def holding(files):
    """The reach of a series' gene list (module docstring, 4): (reach, the kinds present)."""
    kinds = collections.Counter(f["kind"] for f in files)
    if kinds["list"]:
        reach = "alone"
    elif kinds["h5"] or kinds["h5ad"] or kinds["loom"] or kinds["bundle"]:
        reach = "range"
    elif kinds["table"]:
        reach = "table"
    else:
        reach = "none"
    return reach, dict(kinds)


def list_files(files):
    """The gene-list files of a series, grouped by where they lie: {where: [file]} (a series' own files under
    'series')."""
    out = collections.defaultdict(list)
    for f in files:
        if f["kind"] == "list" and f["url"]:
            out[f["where"]].append(f)
    for v in out.values():
        v.sort(key=lambda f: f["name"])
    return dict(out)


def write_jsonl(path, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        for r in rows:
            fh.write(json.dumps(r, sort_keys=True, default=str) + "\n")
    os.replace(tmp, path)


def read_jsonl(path):
    with open(path) as fh:
        return [json.loads(x) for x in fh if x.strip()]
