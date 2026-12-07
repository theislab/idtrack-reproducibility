"""The portal experiment's store and fetcher: every file fetched kept as fetched, every request in an index that is only
appended to (docs/experiments/portal.md, "The store").

- **Where**: `<experiments>/portal/raw/` of the data root. A file lies under a name that says what it is:
  `curation/<commit>/<path in the repository>` (a file of the portal's curation repository at a commit),
  `github_api/<what>.json` (an answer of GitHub's API: a commit, a file's history, an issue and its comments),
  `census/<build>/<path in the build>` (a file of a Census build, as its bucket holds it; `census/_listing/...xml` a
  listing of the bucket), `ensembl/release-<R>/<path>` (a file of Ensembl's FTP site), `hosted/<file>.range-<a>-<b>`
  (bytes of a dataset file the portal hosts), `curation_api/collections/<id>.json` (the portal's
  curation API), `geo/` (the survey's store of GEO files: listings and gene lists).
- **Index and store**: the survey's (`experiments/survey/store.py`, `Store`): `index.jsonl` one row per request
  (`records.RAW_COLUMNS`), `headers.jsonl` the response headers (the server's `Last-Modified` among them); a response
  that failed or came short is kept under its own name; a stored file or a 404 is never asked again.
- **Client**: family G's (`families/g/client.py`: one connection per host, the interval between requests, the backoff),
  with the hosts of this module (`HOSTS`); a large file (a GTF, a FASTA) is streamed by family G's `download` into a
  part file under `_downloads/` and given its stored name when complete; a refused answer's body is kept under its own
  name like any other, and a download cut short keeps its part where it lies, its row naming `_downloads/<part>`.
  The User-Agent is family G's generic client name; no contact
  address is sent.
- **A request that gives no file** falls in one of three classes by its stored row (`failure`): absent (HTTP 404 or
  410, the service's answer that it holds no such record), passing (a transport error or a time-out of any kind, a
  5xx, a 408 or a 429 that family G's client waited out and gave up on for now, a body cut short) and refused (any
  other status). The store keeps none of the passing class as an answer (a 404 alone is never asked again). A file a
  step needs that cannot be had ends the step with a non-zero exit, each request named with its status, after the
  step's other requests were asked (`Fetcher.need`, `Fetcher.end`; a listing the walk of the bucket cannot go on
  without ends it at once, `Fetcher.must`); a step that can do without a record passes it
  over only on the service's answer that it holds none, and stops on any other failure (`candidate`).
"""
import json
import os
import time
import urllib.parse

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments.survey import store as S
from idtrack_reproducibility.families.g import client as K

CURATION = "chanzuckerberg/single-cell-curation"
RAW = "https://raw.githubusercontent.com/"
API = "https://api.github.com/"
BUCKET = "cellxgene-census-public-us-west-2"
S3 = f"https://{BUCKET}.s3.us-west-2.amazonaws.com/"
ENSEMBL = "https://ftp.ensembl.org/pub/"

# Documented rates, halved; one request per second where none is documented.
HOSTS = {
    "github_raw": K.Host("github_raw", 1.0, "GitHub's raw file host: no rate documented"),
    # GitHub's REST API without a token: "60 requests per hour" (its documentation of rate limits); half
    "github_api": K.Host("github_api", 30 / 3600, "GitHub REST API without a token: 60 per hour documented; half"),
    "census_s3": K.Host("census_s3", 2.0, "the Census's public bucket on Amazon S3: no rate documented for a reader"),
    "ensembl_ftp": K.Host("ensembl_ftp", 1.0, "Ensembl's FTP site over HTTPS: no rate documented"),
    "cxg_datasets": K.Host("cxg_datasets", 1.0, "the portal's hosted dataset files: no rate documented"),
    "cxg_api": K.Host("cxg_api", 1.0, "the portal's public curation API: no rate documented"),
}


def group_of(url):
    h = urllib.parse.urlparse(url).hostname or ""
    if h == "raw.githubusercontent.com":
        return "github_raw"
    if h == "api.github.com":
        return "github_api"
    if h == f"{BUCKET}.s3.us-west-2.amazonaws.com":
        return "census_s3"
    if h == "ftp.ensembl.org":
        return "ensembl_ftp"
    if h == "datasets.cellxgene.cziscience.com":
        return "cxg_datasets"
    if h == "api.cellxgene.cziscience.com":
        return "cxg_api"
    raise ValueError(f"{url}: a host the portal experiment does not ask (add it to HOSTS with its documented rate)")


OK_STATUS = (200, 206)


def failure(row):
    """The class of a stored row that holds no answer's file, or None where it holds one (200 or 206, no error):
    `absent` (404, 410), `passing` (no status, a 5xx, 408 or 429, or a body cut short) or `refused` (any other)."""
    st = row.get("http_status")
    if st in OK_STATUS:
        return "passing" if row.get("error") else None
    if st is None or st >= 500 or st in (408, 429):
        return "passing"
    return "absent" if st in (404, 410) else "refused"


def stop(rows):
    """End the step with a non-zero exit, each request named with its last attempt's status."""
    said = "; ".join(f"{r.get('url')} ({r.get('endpoint')}): {r.get('error') or 'HTTP ' + str(r.get('http_status'))}"
                     for r in rows)
    raise SystemExit(f"portal: could not have {said}; the attempts are kept in the store under their own names: "
                     "submit the step again")


def candidate(row):
    """A record the step can do without: True where the row holds it, False on the service's answer that it holds no
    such record (absent), and the step stops on a passing or refused failure."""
    kind = failure(row)
    if kind not in (None, "absent"):
        stop([row])
    return kind is None


def raw_root():
    return os.path.join(CFG.get().experiments, "portal", "raw")


def derived_root():
    """Tables made from the store (rebuildable from it, never fetched)."""
    return os.path.join(CFG.get().experiments, "portal", "derived")


class Store(S.Store):
    """The survey's named store under this experiment's folder (module docstring)."""

    tool = "portal"

    def __init__(self, folder=None):
        super().__init__(folder or raw_root())


class _Named:
    """A store view for family G's `download`: it names the streamed file by its stored name, not its sha256."""

    def __init__(self, store, name):
        self.store, self.name = store, name
        self.tool, self.version, self.organism = store.tool, store.version, store.organism
        self.folder = os.path.join(store.folder, "_downloads")
        os.makedirs(self.folder, exist_ok=True)

    def done(self, rid):
        return self.store.done(rid)

    def put(self, row, content, ext, headers):
        """A whole download takes its stored name; a refused answer's body (`content`) goes to the store, which keeps
        it under a name of its own; a download cut short keeps its part where it lies, and its row names that path
        (relative to the store, `_downloads/<part>`)."""
        if row.get("file") and row.get("error"):
            row["file"] = os.path.join(os.path.basename(self.folder), row["file"])
        elif row.get("file"):
            src = os.path.join(self.folder, row["file"])
            dst = self.store.path(self.name)
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            try:
                os.link(src, dst)  # never over an existing file
                target = self.name
            except FileExistsError:
                target = f"{self.name}.again-{time.strftime('%Y%m%dT%H%M%S', time.gmtime())}"
                os.link(src, self.store.path(target))
            os.unlink(src)  # the download's own name only: the bytes lie under `target`
            row["file"] = target
        row["endpoint"] = self.name
        return self.store.put(row, content if row.get("error") else None, ext, headers)


class Fetcher:
    """Fetches into the store through family G's client with this module's hosts. `client` is for tests."""

    def __init__(self, store=None, client=None, log=None):
        self.store = store or Store()
        self.client = client or K.Client(hosts=HOSTS, group_of=group_of, log=log)
        self.failed = []

    def need(self, row):
        """A file the step needs: a row that holds none is remembered and the step goes on with its other requests;
        `end` stops it."""
        if failure(row):
            self.failed.append(row)
        return row

    def end(self):
        """End the step non-zero where a needed file could not be had (`need`)."""
        if self.failed:
            stop(self.failed)

    def must(self, row):
        """A file the step cannot go on without: the row, or the step ends now, naming it with the needed files that
        failed before it."""
        self.need(row)
        if failure(row):
            self.end()
        return row

    def get(self, url, name, *, params=None, ext="bin", what="", byte_range=None):
        """The stored row of `url` under `name` (fetched only when the store has no answer to it); `byte_range` (a, b)
        asks the bytes a to b only."""
        headers, salt = None, None
        if byte_range is not None:
            headers, salt = {"Range": f"bytes={byte_range[0]}-{byte_range[1]}"}, f"range={byte_range[0]}-{byte_range[1]}"
        return self.client.fetch(self.store, "GET", url, params=params, qids=[what or name], endpoint=name, ext=ext,
                                 headers=headers, salt=salt)

    def download(self, url, name, what=""):
        """A large file streamed into the store under `name` (family G's `download`)."""
        rid = K.request_id("GET", url)
        old = self.store.done(rid)
        if old is not None:
            return old
        return K.download(_Named(self.store, name), url, endpoint=name, qids=[what or name], client=self.client)

    # --- the portal's curation repository -------------------------------------------------------------------------

    def curation_file(self, commit, path):
        return self.get(f"{RAW}{CURATION}/{commit}/{path}", f"curation/{commit}/{path}", what=f"{commit}:{path}")

    def github(self, what, endpoint, params=None):
        return self.get(f"{API}repos/{CURATION}/{endpoint}", f"github_api/{what}.json", params=params, ext="json",
                        what=what)

    # --- the Census bucket ----------------------------------------------------------------------------------------

    def census_listing(self, prefix, token=None, delimiter=None):
        """One page of the bucket's listing under `prefix` (with `delimiter`: its children only)."""
        import hashlib
        params = {"list-type": "2", "prefix": prefix}
        if delimiter:
            params["delimiter"] = delimiter
        if token:
            params["continuation-token"] = token
        tag = prefix.strip("/").replace("/", "__") + ("__children" if delimiter else "")
        if token:
            tag += "__" + hashlib.sha256(token.encode()).hexdigest()[:12]
        return self.get(S3, f"census/_listing/{tag}.xml", params=params, ext="xml", what=prefix)

    def census_children(self, prefix):
        """The child prefixes and objects directly under `prefix` (one listing with the delimiter `/`)."""
        import xml.etree.ElementTree as ET
        ns = "{http://s3.amazonaws.com/doc/2006-03-01/}"
        row = self.must(self.census_listing(prefix, delimiter="/"))
        root = ET.fromstring(self.store.read(row["endpoint"]))
        return ([p.find(f"{ns}Prefix").text for p in root.findall(f"{ns}CommonPrefixes")],
                [c.find(f"{ns}Key").text for c in root.findall(f"{ns}Contents")])

    def census_object(self, key):
        return self.get(S3 + urllib.parse.quote(key), f"census/{key[len('cell-census/'):]}", what=key)

    def census_tree(self, prefix):
        """Every object under a prefix of the bucket (listed, then each fetched); the keys."""
        import xml.etree.ElementTree as ET
        ns = "{http://s3.amazonaws.com/doc/2006-03-01/}"
        keys, token = [], None
        while True:
            row = self.must(self.census_listing(prefix, token))  # the walk cannot go on without it
            root = ET.fromstring(self.store.read(row["endpoint"]))
            keys += [c.find(f"{ns}Key").text for c in root.findall(f"{ns}Contents")]
            nxt = root.find(f"{ns}NextContinuationToken")
            if root.find(f"{ns}IsTruncated").text != "true" or nxt is None:
                break
            token = nxt.text
        for k in keys:
            if not k.endswith("/"):
                self.need(self.census_object(k))
        return keys


def rows_of(store, prefix):
    """The stored rows whose names begin with `prefix` (the latest per name)."""
    return {n: r for n, r in store.by_name.items() if n.startswith(prefix)}


def read_json(store, name):
    return json.loads(store.read(name))
