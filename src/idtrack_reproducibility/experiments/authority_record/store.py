"""The experiment's store: every file fetched from a committee or from NCBI, kept as fetched, for good, fetched once.

Layout (under the experiment's folder `<data root>/experiments/authority_record/`):

- `raw/<source>/`: family G's `RawStore` (`families/g/client.py`): each body under its sha256 (`<sha256>.<ext>`), its
  request's row appended to `index.jsonl`, its response headers to `headers.jsonl`; a request with a stored row and no
  error is never asked again;
- `raw/SOURCES.tsv`: one line per request asked (address, what was asked, the time, bytes, sha256, the server's
  Last-Modified, the HTTP status, the stored file, an error), appended; nothing in `raw/` is ever removed or rewritten.

The hosts are asked through one connection each, with a pause between two requests (`HOSTS`), a generic client name
and no contact address (`client.USER_AGENT`). Files that the data root's truth store already holds (HGNC's current set
and withdrawn list, MGI's reports, NCBI's tables of the organisms) are read there, not fetched again (`inputs`).
"""
import datetime
import hashlib
import os
import time
import urllib.parse

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility import rawfile
from idtrack_reproducibility.families.g import client as G

NAME = "authority_record"
# host -> seconds between two requests (none of these file servers documents a rate: one request per second)
HOSTS = {
    "storage.googleapis.com": 1.0,     # HGNC's and VGNC's download bucket
    "www.informatics.jax.org": 1.0,    # MGI's reports
    "ftp.ncbi.nlm.nih.gov": 1.0,       # NCBI Gene's files
    "bioconductor.org": 1.0,           # Bioconductor's annotation packages (NCBI Gene's table at each release)
    "zfin.org": 2.0,                   # the zebrafish committee's downloads
}
SOURCES_COLUMNS = ["url", "what", "asked_at", "bytes", "sha256", "last_modified", "http_status", "file", "error"]


def exp_dir():
    """The experiment's folder under the configuration's location `experiments`."""
    cfg = CFG.get()
    base = cfg.experiments
    return os.path.join(base, NAME)


def raw_dir(source):
    return os.path.join(exp_dir(), "raw", source)


def tables_dir():
    return os.path.join(exp_dir(), "tables")


def results_dir():
    return os.path.join(exp_dir(), "results")


def store(source, organism="all"):
    return G.RawStore(raw_dir(source), source, "fetched", organism)


class Polite:
    """One connection per host and a pause between two requests to it."""

    def __init__(self, sleep=time.sleep, clock=time.monotonic):
        self.sleep, self.clock, self._last, self._sessions = sleep, clock, {}, {}

    def session(self, host):
        if host not in self._sessions:
            self._sessions[host] = G._session()
        return self._sessions[host]

    def wait(self, host):
        if host not in HOSTS:
            raise ValueError(f"{host}: not a host of this experiment (add it to HOSTS with its pause)")
        last = self._last.get(host)
        if last is not None:
            gap = HOSTS[host] - (self.clock() - last)
            if gap > 0:
                self.sleep(gap)
        self._last[host] = self.clock()


def _append_sources(row, headers, what):
    """One row of `raw/SOURCES.tsv`, appended so that a row a stopped writer cut short stays a line of its own
    (`rawfile.append_row`); the header where the table is new."""
    p = os.path.join(exp_dir(), "raw", "SOURCES.tsv")
    vals = dict(url=row["url"], what=what, asked_at=row["asked_at"], bytes=row.get("bytes"), sha256=row.get("sha256"),
                last_modified=(headers or {}).get("Last-Modified", ""), http_status=row.get("http_status"),
                file=f"{row['tool']}/{row['file']}" if row.get("file") else "", error=row.get("error") or "")
    rawfile.append_row(p, "\t".join("" if vals[c] is None else str(vals[c]).replace("\t", " ").replace("\n", " ")
                                     for c in SOURCES_COLUMNS), header="\t".join(SOURCES_COLUMNS))


def download(st, url, what, polite, qids=(), chunk=1 << 20):
    """`url` streamed into the store `st` under its sha256 (a stored answer is returned, not asked again); the row.

    As family G's `client.download`, for the hosts of this experiment: each attempt streams into a part of its own; a
    complete file gets its sha256 name (never over an existing file); a failed or partial download keeps its part under
    its own name and is recorded with its error, so that the next pass asks again."""
    rid = G.request_id("GET", url)
    old = st.done(rid)
    if old is not None:
        return old
    host = urllib.parse.urlparse(url).hostname or ""
    polite.wait(host)
    row = dict(request_id=rid, tool=st.tool, tool_version=st.version, organism=st.organism, endpoint=what, method="GET",
               url=url, params={}, body=None, qids=list(qids), asked_at=G.now(), http_status=None, seconds=None,
               bytes=None, sha256=None, file=None, error=None)
    t0 = time.monotonic()
    part = os.path.join(st.folder, f"download_{rid}_{time.time_ns()}.part")
    sha, md5, n, headers = hashlib.sha256(), hashlib.md5(), 0, {}
    try:
        with polite.session(host).get(url, headers={"User-Agent": G.USER_AGENT}, stream=True, timeout=G.TIMEOUT) as r:
            row["http_status"], headers = r.status_code, dict(r.headers)
            if r.status_code != 200:
                row.update(error=f"HTTP {r.status_code}", seconds=round(time.monotonic() - t0, 3))
                out = st.put(row, r.content, "txt", headers)
                _append_sources(out, headers, what)
                return out
            with open(part, "xb") as fh:
                for b in r.iter_content(chunk):
                    fh.write(b)
                    sha.update(b)
                    md5.update(b)
                    n += len(b)
    except Exception as e:  # noqa: BLE001  (the part, as far as it came, stays under its own name)
        row.update(error=f"{type(e).__name__}: {e}", seconds=round(time.monotonic() - t0, 3), bytes=n,
                   file=os.path.basename(part) if os.path.exists(part) else None)
        out = st.put(row, None, "part", headers)
        _append_sources(out, headers, what)
        return out
    leaf = url.rsplit("/", 1)[-1].split("?", 1)[0]
    ext = leaf.split(".", 1)[-1] if "." in leaf else "bin"
    name = f"{sha.hexdigest()}.{ext}"
    try:
        os.link(part, os.path.join(st.folder, name))
    except FileExistsError:
        pass
    os.unlink(part)  # the part's name only: its bytes are the file stored under `name`
    headers["x-md5"] = md5.hexdigest()
    row.update(seconds=round(time.monotonic() - t0, 3), bytes=n, sha256=sha.hexdigest(), file=name)
    out = st.put(row, None, ext, headers)
    _append_sources(out, headers, what)
    return out


def stored(source, organism="all"):
    """{url: absolute path of its stored body} of the usable rows of a source's store."""
    st = store(source, organism)
    return {r["url"]: os.path.join(st.folder, r["file"]) for r in st.rows.values() if G.usable(r) and r.get("file")
            and r.get("http_status") == 200}


# ---------------------------------------------------------------------------------------------- inputs of record

def truth_file(org, rel):
    return os.path.join(CFG.get().truth, org, rel)


def sha256_of(path, chunk=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(chunk), b""):
            h.update(b)
    return h.hexdigest()


def record_inputs(paths, name):
    """Write the inputs a step read from the truth store ([(organism, relative path)]) with size and sha256 to
    `tables/inputs_<name>.tsv`, whole, a file of the step's own (`name`: the step, and its organism where it runs per
    organism), which the step declares; returns the rows."""
    rows = []
    for org, rel in paths:
        p = truth_file(org, rel)
        rows.append(dict(organism=org, path=rel, bytes=os.path.getsize(p), sha256=sha256_of(p),
                         read_at=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")))
    os.makedirs(tables_dir(), exist_ok=True)
    out = os.path.join(tables_dir(), f"inputs_{name}.tsv")
    with open(out + ".tmp", "w") as fh:
        fh.write("organism\tpath\tbytes\tsha256\tread_at\n")
        for r in rows:
            fh.write(f"{r['organism']}\t{r['path']}\t{r['bytes']}\t{r['sha256']}\t{r['read_at']}\n")
    os.replace(out + ".tmp", out)
    return rows
