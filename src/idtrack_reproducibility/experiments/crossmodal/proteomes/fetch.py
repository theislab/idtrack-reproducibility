"""The inputs of the task `proteomes`, once, into `raw/proteomes/` (docs/experiments/crossmodal.md, `proteomes`).

    python -m idtrack_reproducibility.experiments.crossmodal.proteomes.fetch

1. **The frame**: ProteomeXchange's list of every dataset (`frame/proxi_datasets_compact.json`: accession, title,
   repository, species, lab head, ...), asked once.
2. **The deposits, by the rule of the document**: the deposits of the trials (`deposits_trials.tsv`, their choice,
   recorded as such: thirteen human deposits and one mouse deposit); for mouse, per year of publication from
   `FIRST_YEAR` to `LAST_YEAR`, the first deposit of the archive (PRIDE) by accession number whose species is mouse
   alone, whose search output holds a MaxQuant protein-group table (`proteinGroups.txt`, alone or inside a zip) and
   whose lab head differs from every deposit chosen before (the trials' among them; names compared without titles
   and punctuation, `lab_key`); for pig, the first `PIG_DEPOSITS` such deposits of those years by accession, of
   different lab heads. The scan of an organism ends when every year is filled, or after `SCAN_AFTER` records in a
   row published after `LAST_YEAR`. Each candidate's ProteomeXchange record (`px/<accession>.xml`) gives its folder
   (the year of publication) and its files; a zip is read by byte ranges (its listing, then only `proteinGroups.txt`
   and `parameters.txt`), never downloaded whole. At most `SCAN_PER_YEAR` records are read per year and organism.
   The choice is written to `tables/proteomes/deposits.tsv`.
3. **The truth's inputs** of the organisms beyond human and mouse (the target release's translations, UniProt's current
   entries) and UniSave's versions of every leading accession UniProt deleted that no stored response holds."""
import io
import json
import os
import re
import sys
import time
import urllib.parse
import zipfile

import pandas as pd

from idtrack_reproducibility import rawfile
from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal import store
from idtrack_reproducibility.experiments.crossmodal.proteomes import sequence as SQ

TASK = "proteomes"
HERE = os.path.dirname(os.path.abspath(__file__))
FRAME = "https://proteomecentral.proteomexchange.org/api/proxi/v0.1/datasets"
PX = "https://proteomecentral.proteomexchange.org/cgi/GetDataset"
FIRST_YEAR, LAST_YEAR = 2013, 2019
SCAN_PER_YEAR = 80
SCAN_AFTER = 50  # the scan of an organism ends after this many records in a row published after LAST_YEAR
PIG_DEPOSITS = 2
MAX_MEMBER = 400_000_000  # bytes of a compressed member read by ranges, at most
SPECIES = {"mus_musculus": ("Mus musculus",), "sus_scrofa": ("Sus scrofa domesticus (domestic pig)",
                                                              "Sus scrofa")}
OUTPUT_FILE = re.compile(r"(proteingroups|txt|maxquant|search|combined|result|output)", re.I)
WANT = ("proteinGroups.txt", "parameters.txt")


class RangeFile(io.RawIOBase):
    """A remote file read by HTTP byte ranges through the store's polite session."""

    def __init__(self, url):
        self.url, self.host = url, urllib.parse.urlparse(url).hostname
        store._wait(self.host)
        r = store._session(self.host).head(url, timeout=store.TIMEOUT, allow_redirects=True)
        r.raise_for_status()
        self.size, self.lastmod = int(r.headers["Content-Length"]), r.headers.get("Last-Modified", "")
        self.pos = self.requests = self.bytes = 0

    def seekable(self):
        return True

    def readable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, off, whence=0):
        self.pos = off if whence == 0 else self.pos + off if whence == 1 else self.size + off
        return self.pos

    def read(self, n=-1):
        if n is None or n < 0:
            n = self.size - self.pos
        if n == 0 or self.pos >= self.size:
            return b""
        end = min(self.size, self.pos + n) - 1
        for attempt in range(5):
            store._wait(self.host)
            try:
                r = store._session(self.host).get(self.url, headers={"Range": f"bytes={self.pos}-{end}"},
                                                  timeout=store.TIMEOUT)
                if r.status_code in (200, 206):
                    data = r.content
                    break
            except Exception:  # noqa: BLE001 - asked again after a pause
                pass
            time.sleep(10 * (attempt + 1))
        else:
            raise OSError(f"{self.url}: range {self.pos}-{end} not answered")
        self.requests += 1
        self.bytes += len(data)
        self.pos += len(data)
        return data

    def readinto(self, b):
        data = self.read(len(b))
        b[:len(data)] = data
        return len(data)


def _keep(path, url, data, asked, lastmod):
    local = C.ensure_dir(C.raw(TASK, path))
    rawfile.write_new(local, data)
    store._append(TASK, dict(path=path, address=url, asked=asked, time=store.now(), bytes=len(data),
                             sha256=store.sha256(local), last_modified=lastmod, status="ok"))
    return local


def zip_listing(url, path):
    """The members of a remote zip (member, size, compressed size), kept as `path`."""
    if path in store.read_index(TASK):
        return C.read_tsv(C.raw(TASK, path))
    f = RangeFile(url)
    z = zipfile.ZipFile(io.BufferedReader(f, buffer_size=1 << 20))
    rows = [(i.filename, i.file_size, i.compress_size) for i in z.infolist()]
    data = ("member\tsize\tcompressed\n" + "".join(f"{a}\t{b}\t{c}\n" for a, b, c in rows)).encode()
    _keep(path, url, data, f"zip listing by byte ranges ({f.requests} requests, {f.bytes} bytes)", f.lastmod)
    return pd.DataFrame(rows, columns=["member", "size", "compressed"]).astype(str)


def zip_member(url, member, path):
    if path in store.read_index(TASK):
        return C.raw(TASK, path)
    f = RangeFile(url)
    z = zipfile.ZipFile(io.BufferedReader(f, buffer_size=1 << 22))
    data = z.read(member)
    return _keep(path, f"{url}#{member}", data, f"zip member by byte ranges ({f.requests} requests, {f.bytes} bytes)",
                 f.lastmod)


def px_record(pxd):
    p = store.fetch(TASK, PX, f"px/{pxd}.xml", params={"ID": pxd, "outputMode": "XML"})
    if not p:  # passed over on ProteomeXchange's own answer that it holds no such record; a passing failure stops
        print(pxd, "passed over:", store.refusal(TASK, f"px/{pxd}.xml", PX), flush=True)
        return None
    x = open(p, encoding="utf-8", errors="replace").read()
    loc = re.search(r'Dataset FTP location" value="([^"]*)"', x)
    files = re.findall(r'name="(Search engine output file URI|Result file URI|Associated file URI|Other type file '
                       r'URI)" value="([^"]*)"', x)
    return dict(location=loc.group(1) if loc else "", files=[u for _, u in files])


def https(ftp_url):
    return ftp_url.replace("ftp://ftp.pride.ebi.ac.uk/", "https://ftp.pride.ebi.ac.uk/")


def tables_of(pxd, rec):
    """The protein-group tables of a deposit: [(table path in the store, member or file, address)], read from the
    first of its output files that holds one."""
    for u in rec["files"]:
        name = os.path.basename(u)
        if not OUTPUT_FILE.search(name):
            continue
        url = https(u)
        if name == "proteinGroups.txt" or name.lower().endswith("proteingroups.txt"):
            if store.fetch(TASK, url, f"{pxd}/{name}"):
                return [(f"{pxd}/{name}", name, url)]
            # passed over on PRIDE's own answer that it holds no such file; a passing failure stops
            print(pxd, name, "passed over:", store.refusal(TASK, f"{pxd}/{name}", url), flush=True)
            return []
        if not name.lower().endswith(".zip"):
            continue
        stem = name[:-4]
        try:
            lst = zip_listing(url, f"{pxd}/{stem}.listing.tsv")
        except Exception as exc:  # noqa: BLE001 - a deposit whose file cannot be read is passed over, recorded
            print(pxd, name, "not read:", exc)
            continue
        lst = lst[[os.path.basename(m) in WANT for m in lst["member"]]]
        pg = lst[[os.path.basename(m) == "proteinGroups.txt" and int(c) <= MAX_MEMBER
                  for m, c in zip(lst["member"], lst["compressed"])]]
        if pg.empty:
            continue
        out = []
        for m in lst["member"]:
            safe = m.replace("/", "__")
            zip_member(url, m, f"{pxd}/{stem}__{safe}")
            if os.path.basename(m) == "proteinGroups.txt":
                out.append((f"{pxd}/{stem}__{safe}", m, url))
        return out
    return []


TITLES = {"prof", "professor", "dr", "phd", "md", "mr", "mrs", "ms", "msc", "jr", "sr"}


def lab_key(name):
    """A lab head's name without titles and punctuation, in lower case (two spellings of one name compare equal)."""
    words = re.findall(r"[^\W\d_]+", (name or "").lower())
    return " ".join(w for w in words if w not in TITLES)


def choose(frame, organism, labs):
    """The deposits of an organism by the rule of the module; `labs`: the lab heads already read (the trials')."""
    rows = [r for r in frame if r[2] == "PRIDE" and (r[3] or "") in SPECIES[organism]]
    rows.sort(key=lambda r: int(r[0][3:]))
    chosen, labs, scanned, after = [], set(labs), {}, 0
    want_years = set(range(FIRST_YEAR, LAST_YEAR + 1))
    for r in rows:
        pxd, lab = r[0], lab_key(r[8])
        rec = px_record(pxd)
        if rec is None:
            continue
        m = re.search(r"/archive/(\d{4})/(\d{2})/", rec["location"])
        if not m:
            continue
        year = int(m.group(1))
        after = after + 1 if year > LAST_YEAR else 0
        if after >= SCAN_AFTER:
            break
        if year not in want_years:
            continue
        scanned[year] = scanned.get(year, 0) + 1
        if scanned[year] > SCAN_PER_YEAR or (lab and lab in labs):
            continue
        if organism == "mus_musculus" and any(c["year"] == year for c in chosen):
            continue
        tabs = tables_of(pxd, rec)
        if not tabs:
            continue
        chosen.append(dict(deposit=pxd, organism=organism, year=year, month=m.group(2), lab_head=lab,
                           tables="|".join(t[0] for t in tabs), how="rule"))
        labs.add(lab)
        print(organism, year, pxd, lab, len(tabs), "tables", flush=True)
        if organism == "mus_musculus" and len({c["year"] for c in chosen}) == len(want_years):
            break
        if organism == "sus_scrofa" and len(chosen) == PIG_DEPOSITS:
            break
    return chosen


def table_files(folder, url, fname):
    """The protein-group tables of one archive file of a deposit, stored under `folder`: a plain table fetched whole;
    a zip listed and only `proteinGroups.txt` and `parameters.txt` read from it."""
    if not fname.lower().endswith(".zip"):
        store.needed(TASK, store.fetch(TASK, url, f"{folder}/{fname}"), f"{folder}/{fname}", url)
        return [f"{folder}/{fname}"]
    stem = fname[:-4]
    lst = zip_listing(url, f"{folder}/{stem}.listing.tsv")
    tabs = []
    for m, c in zip(lst["member"], lst["compressed"]):
        if os.path.basename(m) in WANT and int(c) <= MAX_MEMBER:
            safe = m.replace("/", "__")
            zip_member(url, m, f"{folder}/{stem}__{safe}")
            if os.path.basename(m) == "proteinGroups.txt":
                tabs.append(f"{folder}/{stem}__{safe}")
    return tabs


def trial_deposits():
    """The trials' deposits (their choice, recorded in `deposits_trials.tsv`), their tables as the trials stored them
    (a table the trials did not read is not read now: the choice stays theirs)."""
    d = C.read_tsv(os.path.join(HERE, "deposits_trials.tsv"), comment="#")
    index = store.read_index(TASK)
    out = []
    for r in d.itertuples():
        url = f"https://ftp.pride.ebi.ac.uk/pride/data/archive/{r.month}/{r.deposit}/{r.file}"
        stored = sorted(p for p in index if p.startswith(r.folder + "/") and p.endswith("proteinGroups.txt"))
        tabs = stored if stored or any(p.startswith(r.folder + "/") for p in index) else \
            table_files(r.folder, url, r.file)
        out.append(dict(deposit=r.deposit, organism=r.organism, year=int(r.month[:4]), month=r.month[5:],
                        lab_head="", tables="|".join(tabs), how="trials"))
    return out


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    p = store.needed(TASK, store.fetch(TASK, FRAME, "frame/proxi_datasets_compact.json",
                                       params={"pageSize": "100000", "resultType": "compact"}),
                     "frame/proxi_datasets_compact.json", FRAME)
    frame = json.load(open(p))["datasets"]
    deps = trial_deposits()
    seen_labs = {lab_key(r[8]) for r in frame if r[0] in {d["deposit"] for d in deps}}
    deps += choose(frame, "mus_musculus", seen_labs) + choose(frame, "sus_scrofa", set())
    out = pd.DataFrame(deps)
    C.write_tsv(out, C.tables(TASK, "deposits.tsv"))
    for org in sorted(set(out["organism"]) - set(SQ.CONNECTED_ORGANISMS)):
        SQ.fetch_translations(TASK, org, C.TARGET)
        SQ.fetch_uniprot(TASK, org)
    from idtrack_reproducibility.experiments.crossmodal.proteomes import groups as G
    need = G.deleted_without_sequence(out)
    print("deleted leading entries without a stored last version:", len(need))
    SQ.fetch_unisave(TASK, need)
    print(out.to_string())


if __name__ == "__main__":
    main()
