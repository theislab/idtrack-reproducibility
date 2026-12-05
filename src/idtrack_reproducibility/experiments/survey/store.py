"""The survey's store and fetcher: every file fetched kept as fetched, every request in an index that is only appended
to (docs/experiments/survey.md, "The store").

- **Where**: `<experiments>/survey/raw/` of the data root. A file lies at `<accession>/<original file name>` (a series'
  or a sample's file under its own accession); a byte range of a file at `<accession>/<file name>.range-<a>-<b>`; a
  directory listing at `<accession>/_listing_<folder>.html`; the answers of NCBI's query service at
  `_eutils/<what>.json`. A response that failed (an HTTP status other than 200 or 206, a connection error) or came
  short of its announced length is kept under its own name `<name>.failed-<time>` or `<name>.partial-<time>`, never
  under the file's name.
- **Index**: `index.jsonl`, one row per request (`records.RAW_COLUMNS` with `endpoint` = the stored name and `qids` =
  the accession; `file` the name the bytes lie under), appended after the bytes are written; `headers.jsonl` the
  response headers. Both are appended to by `rawfile.append_row` and read by `rawfile.jsonl_rows`: a row cut short by
  a stopped run stays as a line of its own, left out and counted. A request whose file is stored (200, or 206 for a
  range) or that the server answered 404 (the file is not there) is never asked again; any other failure is asked
  again by the next pass.
- **Client**: family G's (`families/g/client.py`: one connection per host, the interval between requests, the backoff
  on 429 and 503 and on errors), with the hosts of this module (`HOSTS`): NCBI's query service (E-utilities) at half
  its documented three requests per second without a key, NCBI's file server at one request per second (no rate
  documented). The User-Agent is the generic client name of family G; no contact address is sent.
- **Hours**: `in_ncbi_hours()` tells whether now lies in the hours NCBI asks large jobs to keep to (weekends, or 9 pm
  to 5 am US Eastern on weekdays); a pass told to keep them waits for them (`wait_for_ncbi_hours`) before each request
  it asks, never before an answer the store holds.
"""
import datetime
import hashlib
import json
import os
import time
import urllib.parse
import zoneinfo

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility import rawfile
from idtrack_reproducibility.families.g import client as K

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
FTP = "https://ftp.ncbi.nlm.nih.gov/geo/"
TOOL = "generic_reader"  # the `tool` value E-utilities asks for: a generic name; no `email` is sent

# NCBI's documented rates: E-utilities "no more than three URL requests per second" without an API key (halved, as
# family G halves every documented rate); the FTP server over HTTPS documents none (one request per second).
HOSTS = {
    "ncbi_eutils": K.Host("ncbi_eutils", 1.5, "NCBI E-utilities: three requests per second without a key; half"),
    "ncbi_ftp": K.Host("ncbi_ftp", 1.0, "NCBI's FTP server over HTTPS: no rate documented"),
    "ebi_biostudies": K.Host("ebi_biostudies", 1.0, "EMBL-EBI's BioStudies API: no rate documented"),
    "ebi_ftp": K.Host("ebi_ftp", 1.0, "EMBL-EBI's FTP server over HTTPS: no rate documented"),
}
OK_STATUS = (200, 206)
REFUSED = (403, 429)  # a refusal the client stores as an answer (429 it waits out itself first): the fetcher pauses
REFUSAL_PAUSE = 60
FINAL_STATUS = (404,)  # the server's answer that the file is not there: recorded, not asked again


def group_of(url):
    h = urllib.parse.urlparse(url).hostname or ""
    if h == "eutils.ncbi.nlm.nih.gov":
        return "ncbi_eutils"
    if h == "ftp.ncbi.nlm.nih.gov":
        return "ncbi_ftp"
    if h == "www.ebi.ac.uk":
        return "ebi_biostudies"
    if h == "ftp.ebi.ac.uk":
        return "ebi_ftp"
    raise ValueError(f"{url}: a host the survey does not ask (add it to HOSTS with its documented rate)")


def raw_root():
    return os.path.join(CFG.get().experiments, "survey", "raw")


def records_root():
    return os.path.join(CFG.get().experiments, "survey", "records")


EASTERN = zoneinfo.ZoneInfo("America/New_York")


def in_ncbi_hours(when=None):
    """Weekends, or 9 pm to 5 am US Eastern on weekdays: the hours NCBI asks large jobs to keep to."""
    t = (when or datetime.datetime.now(datetime.timezone.utc)).astimezone(EASTERN)
    return t.weekday() >= 5 or t.hour >= 21 or t.hour < 5


def wait_for_ncbi_hours(sleep=time.sleep, now=None, log=print):
    now = now or (lambda: datetime.datetime.now(datetime.timezone.utc))
    while not in_ncbi_hours(now()):
        log("outside NCBI's hours for large jobs; waiting 10 minutes")
        sleep(600)


class Store:
    """The survey's raw store (module docstring). Duck-typed for family G's client: `tool`, `version`, `organism`,
    `done(request id)`, `put(row, content, ext, headers)`."""

    tool, version, organism = "geo", "-", "-"

    def __init__(self, folder=None):
        self.folder = folder or raw_root()
        os.makedirs(self.folder, exist_ok=True)
        self.index_path = os.path.join(self.folder, "index.jsonl")
        self.rows = {}  # request id -> its last row
        self.headers = {}  # request id -> the response headers of this process's requests
        self.by_name = {}  # stored name -> the row of the request that stored it
        for r in rawfile.jsonl_rows(self.index_path):
            self._remember(r)

    def _remember(self, r):
        self.rows[r["request_id"]] = r
        if r.get("http_status") in OK_STATUS and not r.get("error"):
            self.by_name[r["endpoint"]] = r

    def done(self, rid):
        r = self.rows.get(rid)
        if r and not r.get("error") and (r.get("http_status") in OK_STATUS or r.get("http_status") in FINAL_STATUS):
            return r
        return None

    def path(self, name):
        return os.path.join(self.folder, name)

    def has(self, name):
        r = self.by_name.get(name)
        return r is not None and os.path.exists(self.path(r["file"]))

    def put(self, row, content, ext, headers):
        name = row["endpoint"]
        status, err = row.get("http_status"), row.get("error")
        headers = dict(headers or {})
        if content is not None and status in OK_STATUS and not err:
            want = headers.get("Content-Length") or headers.get("content-length")
            coded = headers.get("Content-Encoding") or headers.get("content-encoding")
            if want and not coded and int(want) != len(content):
                err = row["error"] = f"partial: {len(content)} of {want} bytes"
        stamp = time.strftime("%Y%m%dT%H%M%S", time.gmtime()) + f"_{time.time_ns() % 1_000_000:06d}"
        if content is not None:
            if status in OK_STATUS and not err:
                target = name
            else:
                kind = "partial" if err and err.startswith("partial") else "failed"
                target = f"{name}.{kind}-{stamp}"
            path = self.path(target)
            os.makedirs(os.path.dirname(path), exist_ok=True)
            tmp = f"{path}.{os.getpid()}.{time.time_ns()}.tmp"
            with open(tmp, "xb") as fh:
                fh.write(content)
            try:
                os.link(tmp, path)  # never over an existing file
            except FileExistsError:
                # a file of that name is stored already: these bytes go under a name of their own
                target = f"{name}.again-{stamp}"
                os.link(tmp, self.path(target))
            os.unlink(tmp)  # the temporary name only: the bytes lie under `target`
            row.update(bytes=len(content), sha256=hashlib.sha256(content).hexdigest(), file=target)
        rawfile.append_row(self.index_path, json.dumps(row, sort_keys=True, default=str))
        rawfile.append_row(os.path.join(self.folder, "headers.jsonl"),
                           json.dumps({"request_id": row["request_id"], "headers": headers}, sort_keys=True))
        self.headers[row["request_id"]] = headers
        self._remember(row)
        return row

    def headers_of(self, rid):
        """The response headers of a request (this process's, else read from `headers.jsonl`)."""
        if rid not in self.headers and os.path.exists(os.path.join(self.folder, "headers.jsonl")):
            with open(os.path.join(self.folder, "headers.jsonl")) as fh:
                for raw in fh:
                    if rid in raw:
                        try:
                            h = json.loads(raw)
                        except json.JSONDecodeError:  # a row cut short by a stopped run
                            continue
                        if h["request_id"] == rid:
                            self.headers[rid] = h["headers"]
        return self.headers.get(rid, {})

    def read(self, name):
        with open(self.path(self.by_name[name]["file"]), "rb") as fh:
            return fh.read()


class Fetcher:
    """Fetches into the store through family G's client with the survey's hosts. `client` is for tests."""

    def __init__(self, store=None, client=None, keep_ncbi_hours=False, log=None):
        self.store = store or Store()
        self.client = client or K.Client(hosts=HOSTS, group_of=group_of, log=log)
        self.keep_ncbi_hours = keep_ncbi_hours

    def get(self, url, name, accession, *, params=None, byte_range=None, ext="bin"):
        """The stored row of `url` under `name` (fetched only when the store has no answer to it). A fetcher told to
        keep NCBI's hours waits for them only when the request is going to be asked: a stored answer is read at any
        hour."""
        headers, salt = None, None
        if byte_range is not None:
            a, b = byte_range
            headers, salt = {"Range": f"bytes={a}-{b}"}, f"range={a}-{b}"
        if self.keep_ncbi_hours and self.store.done(K.request_id("GET", url, params, None, salt)) is None:
            wait_for_ncbi_hours()
        row = self.client.fetch(self.store, "GET", url, params=params, qids=[accession], endpoint=name, ext=ext,
                                headers=headers, salt=salt)
        if row.get("http_status") in REFUSED:
            # a refusal (never read back from the store: it is not a final answer, so it was asked now): pause
            self.client.sleep(REFUSAL_PAUSE)
        return row

    def eutils(self, what, name, params):
        p = dict(params, tool=TOOL)
        return self.get(EUTILS + what, f"_eutils/{name}.json", "_eutils", params=p, ext="json")
