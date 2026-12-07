"""The experiment's store of fetched files: every file kept as it came, every request in an index that is only appended
to (docs/experiments/uc_lncrna.md, "The store").

- **Where**: `raw/` of the store (`paths.raw()`). Europe PMC's search pages at `epmc/search/<query>_p<page>.json`, its
  full texts at `epmc/fulltext/<PMCID>.xml`; PubMed Central's full texts, asked of NCBI's E-utilities forty at a
  time, at `ncbi/pmc/<first PMCID>_<n>.xml`; the UCSC Xena GDC hub's files at `xena/<file>`; files that another
  study of this programme fetched first and that are moved in rather than fetched again at `imported/<origin>/<file>`.
- **Index**: `index.jsonl`, one row per request (`records.RAW_COLUMNS`; `endpoint` the stored name; `file` where the
  bytes lie), with the response headers in `headers.jsonl`: the survey's store (`experiments/survey/store.py`,
  `Store`), whose rules hold here: a request answered (200) or refused as absent (404) is never asked again, any
  other failure is kept under a name of its own (`<name>.failed-<time>`) and asked again by the next pass; nothing is
  overwritten or removed.
- **Imported files**: a row of their own (`tool` = `imported`), with the address, time, size and sha256 that the first
  fetch recorded (`imported_from` names its record); the sha256 is computed again from the bytes and must agree.
- **Large files** (`download`): streamed to disk in pieces, with the same row.
- **Client**: family G's (`families/g/client.py`: one connection per host, a pause between requests, backoff), with
  this module's hosts; a generic client name, no contact address.
- **A request that gives no file** falls in one of three classes by its stored row (`failure`): absent (HTTP 404 or
  410, the service's answer that it holds no such record), passing (a transport error or a time-out of any kind, a
  5xx, a 408 or a 429 that the client waited out and gave up on for now, a body cut short) and refused (any other
  status); the store keeps none of the passing class as an answer. A file a step needs that cannot be had, whatever its
  class, and a record it can do without that fails for another reason than absence, end the step with a non-zero exit,
  each request named with its status, after the step's other requests were asked (`Fetcher.need`,
  `Fetcher.candidate`, `Fetcher.end`).
"""
import hashlib
import json
import os
import time
import urllib.parse

from idtrack_reproducibility import rawfile
from idtrack_reproducibility.experiments.survey import store as SV
from idtrack_reproducibility.experiments.uc_lncrna import paths as P
from idtrack_reproducibility.families.g import client as K

# No rate is documented by Europe PMC's REST service or the Xena hubs: at most one request every two seconds, one
# connection per host. NCBI's E-utilities: the survey's host (half of three requests per second without a key).
HOSTS = {
    "epmc": K.Host("epmc", 0.5, "Europe PMC REST: no rate documented; one request every two seconds"),
    "xena": K.Host("xena", 0.5, "UCSC Xena hubs: no rate documented; one request every two seconds"),
    "ensembl_ftp": K.Host("ensembl_ftp", 0.5, "Ensembl's FTP site over HTTPS: no rate documented"),
    "ncbi_eutils": SV.HOSTS["ncbi_eutils"],
}
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/"


def group_of(url):
    h = urllib.parse.urlparse(url).hostname or ""
    if h == "www.ebi.ac.uk":
        return "epmc"
    if h.endswith("xenahubs.net") or h.endswith("amazonaws.com"):
        return "xena"
    if h == "ftp.ensembl.org":
        return "ensembl_ftp"
    if h == "eutils.ncbi.nlm.nih.gov":
        return "ncbi_eutils"
    raise ValueError(f"{url}: a host this experiment does not ask (add it to HOSTS)")


class Store(SV.Store):
    """The survey's store in this experiment's folder."""

    tool, version, organism = "uc_lncrna", "-", P.ORGANISM

    def __init__(self, folder=None):
        super().__init__(folder or P.raw())

    def file(self, name):
        """The path of a stored file by its name (`KeyError` when it is not stored)."""
        return self.path(self.by_name[name]["file"])

    def import_file(self, src, name, url, asked_at, sha256, origin):
        """Move a file another study fetched into the store under `name`, with its first fetch's record."""
        if self.has(name):
            return self.by_name[name]
        dst = self.path(name)
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        h = hashlib.sha256()
        with open(src, "rb") as fi, rawfile.create(dst) as fo:  # a file of its own, then linked to its name
            for b in iter(lambda: fi.read(1 << 20), b""):
                fo.write(b)
                h.update(b)
        if sha256 and h.hexdigest() != sha256:
            os.unlink(fo.name)
            raise SystemExit(f"{src}: sha256 {h.hexdigest()} differs from its record {sha256}")
        rawfile.publish(fo.name, dst)
        row = dict(request_id=K.request_id("GET", url, None, None, "imported"), tool="imported", tool_version="-",
                   organism=P.ORGANISM, endpoint=name, method="GET", url=url, params={}, body=None, qids=[],
                   asked_at=asked_at, http_status=200, seconds=None, bytes=os.path.getsize(dst),
                   sha256=h.hexdigest(), file=name, error=None, imported_from=origin)
        # appended so that a row a stopped writer cut short stays a line of its own (rawfile.append_row)
        rawfile.append_row(self.index_path, json.dumps(row, sort_keys=True, default=str))
        self._remember(row)
        return row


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


class Fetcher:
    """Fetches into the store through family G's client with this experiment's hosts. `client` is for tests."""

    def __init__(self, store=None, client=None, log=None):
        self.store = store or Store()
        self.client = client or K.Client(hosts=HOSTS, group_of=group_of, log=log)
        self.failed = []

    def need(self, row):
        """A file the step needs: a row that holds none, whatever its class, is remembered and the step goes on with
        its other requests; `end` stops it."""
        if failure(row):
            self.failed.append(row)
        return row

    def candidate(self, row):
        """A record the step can do without: True where the row holds it, False on the service's answer that it holds
        no such record; a passing or refused failure is remembered, and `end` stops the step."""
        kind = failure(row)
        if kind not in (None, "absent"):
            self.failed.append(row)
        return kind is None

    def end(self):
        """End the step with a non-zero exit where a request was remembered as failed, each named with its status."""
        if self.failed:
            said = "; ".join(f"{r.get('url')} ({r.get('endpoint')}): "
                             f"{r.get('error') or 'HTTP ' + str(r.get('http_status'))}" for r in self.failed)
            raise SystemExit(f"uc_lncrna: could not have {said}; the attempts are kept in the store under their own "
                             "names: submit the step again")

    def get(self, url, name, qid="-", params=None, ext="bin"):
        return self.client.fetch(self.store, "GET", url, params=params, qids=[qid], endpoint=name, ext=ext)

    def download(self, url, name, qid="-"):
        """A large file streamed to disk (the store's rules; the bytes lie under `name`)."""
        rid = K.request_id("GET", url)
        old = self.store.done(rid)
        if old is not None:
            return old
        group = group_of(url)
        self.client._wait_turn(group)
        row = dict(request_id=rid, tool=self.store.tool, tool_version="-", organism=P.ORGANISM, endpoint=name,
                   method="GET", url=url, params={}, body=None, qids=[qid], asked_at=K.now(), http_status=None,
                   seconds=None, bytes=None, sha256=None, file=None, error=None)
        t0 = time.monotonic()
        dst = self.store.path(name)
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        stamp = time.strftime("%Y%m%dT%H%M%S", time.gmtime())
        part = f"{dst}.part-{stamp}"
        h, n, headers = hashlib.sha256(), 0, {}
        try:
            with self.client.session(group).get(url, headers={"User-Agent": K.USER_AGENT}, stream=True,
                                                timeout=K.TIMEOUT) as r:
                row["http_status"], headers = r.status_code, dict(r.headers)
                with open(part, "xb") as fh:
                    for b in r.iter_content(1 << 20):
                        fh.write(b)
                        h.update(b)
                        n += len(b)
        except Exception as e:  # noqa: BLE001  (the part stays under its own name; the next pass asks again)
            if rawfile.local_write_error(e):
                raise  # a failure of this file system is no answer of the server: the step ends, no row
            row.update(error=f"{type(e).__name__}: {e}", bytes=n, file=os.path.relpath(part, self.store.folder))
        row["seconds"] = round(time.monotonic() - t0, 3)
        want = headers.get("Content-Length")
        if row["error"] is None and row["http_status"] == 200 and want and int(want) != n:
            row["error"] = f"partial: {n} of {want} bytes"
        if row["error"] is None and row["http_status"] == 200:
            os.link(part, dst)
            os.unlink(part)
            row.update(bytes=n, sha256=h.hexdigest(), file=name)
        elif row["error"] is None:
            failed = f"{dst}.failed-{stamp}"
            os.link(part, failed)
            os.unlink(part)
            row.update(error=f"HTTP {row['http_status']}", bytes=n, sha256=h.hexdigest(),
                       file=os.path.relpath(failed, self.store.folder))
        # each row appended so that a row a stopped writer cut short stays a line of its own (rawfile.append_row)
        rawfile.append_row(self.store.index_path, json.dumps(row, sort_keys=True, default=str))
        rawfile.append_row(os.path.join(self.store.folder, "headers.jsonl"),
                           json.dumps({"request_id": rid, "headers": headers}, sort_keys=True))
        self.store._remember(row)
        return row
