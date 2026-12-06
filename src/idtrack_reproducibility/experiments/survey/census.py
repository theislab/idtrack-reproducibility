"""The census: every series of the universe through the pilot's steps (docs/experiments/survey.md, "The census").

Usage: python -m idtrack_reproducibility.experiments.survey.census <step> [--day <yyyy-mm-dd>] ...

- `fetch`: the series of `records/universe_<day>.jsonl` in a seeded order (`order`: the sha256 of `SEED` and the
  accession, so that the series done at any moment are a random sample of the universe), each in turn: its listing and
  `filelist.txt`, the head of its SOFT file, and its lists: up to `LISTS_PER_SERIES` lists (one per sample) where the
  series holds lists of their own; else up to as many HDF5 files or matrix bundles, each read by byte ranges
  (`ranges.h5_genes`, `ranges.bundle_member`, blocks of `BLOCK` bytes). The first `EVERY_SAMPLE` series in the order
  whose list can be reached have every sample's list fetched (at most `SAMPLE_CAP`, drawn by the seed where more), to
  measure how the samples of a series agree. Appends one row per series to `records/census/series.jsonl` and one row
  per list to `records/census/fetches.jsonl` (a list read by ranges is derived from the stored ranges into
  `records/census/range_lists/`); a series in `series.jsonl` is done, so a run that stops is run again
  and goes on. `--max-hours` ends a run before a job's wall time. A run ends with an error (exit 3) while a series
  of the universe is not in `series.jsonl` (`remaining`), so that the spine never stamps a partial census: the step is
  submitted again until the census is whole. `--part i/n` runs one of n disjoint streams (`part_of`: a hash of the
  accession), each one request at a time at `--per-second`, so that n streams together stay under NCBI's three
  requests a second for clients without a key; such a run ends with the error while a series of its stream remains.
  A run bounded by `--limit` is a trial and is not checked.
- `read`: every fetched list not yet read (`reader.read_list`) -> `records/census/readings.jsonl` (one row per list
  with its content's sha256), the content once per distinct content in `records/census/contents/` (the ids and
  symbols to date and the (id, symbol) pairs of its rows: the two-column truth), and `records/census/lists.jsonl` (the
  reading's counts and forms); appended.
- `stated`: every census series' statement and dates -> `records/census/stated.jsonl` (`step_stated`).
- `fields`: the release fields the HDF5 files read by ranges carry themselves (`step_fields`, from the store only).
- `labels`: which series hold a matrix with the authors' cell labels, by their files' names (`step_labels`).

Every table of rows here is only appended to, through `rawfile.append_row`: a row cut short by a stopped run is
closed by the next append and stays as a line of its own, which `read_rows` leaves out and counts. `fetch` writes a
series' fetch rows before its row, all with one `attempt`: the rows of an attempt that no series row names (a run
stopped between them) stay where they are and are not read (`fetch_rows` counts them), and the series is done again,
so its lists are neither lost nor read twice.

The four offline steps resume: each appends a row for every list or series its output does not hold yet, so that a
run that stopped goes on where it stopped. With `--force` a step writes its outputs again from the start, into a new
file beside each (`<file>.new`) that replaces it once the step is complete (`output`, `replaced`): no row made by
earlier code is kept. `fetch` has no force: a series that `series.jsonl` holds is never asked for again.
"""
import argparse
import hashlib
import json
import os
import random
import re
import secrets
import sys
import time

from idtrack_reproducibility import rawfile
from idtrack_reproducibility.experiments.survey import frame as F
from idtrack_reproducibility.experiments.survey import pilot as P
from idtrack_reproducibility.experiments.survey import ranges as RG
from idtrack_reproducibility.experiments.survey import reader as R
from idtrack_reproducibility.experiments.survey import store as S

SEED = 20261201
LISTS_PER_SERIES = 3
EVERY_SAMPLE = 1000
SAMPLE_CAP = 200  # a series of more samples has this many drawn by the seed (the cap is recorded with the series)
BLOCK = 1024 * 1024  # blocks of a range read: a request costs at least a second, a MiB a fraction of it
BUNDLE_CAP = 4 * 1024 * 1024  # the head of a bundle read for its list, at most
# The most read of one HDF5 file: the genes of a matrix take one to eight MiB (the pilot's trials); a file whose
# features are genomic bins or fragments (hundreds of thousands of names) is not a gene list, and reading it whole
# would hold hundreds of MiB.
H5_LIMIT = 16 * 1024 * 1024
RANGE_KINDS = ("h5", "bundle", "h5ad", "loom")  # the order a series' range holdings are taken in


def rec(name):
    return os.path.join(S.records_root(), "census", name)


def order(universe, seed=SEED):
    return sorted(universe, key=lambda u: hashlib.sha256(f"{seed}:{u['accession']}".encode()).hexdigest())


def append(path, row):
    rawfile.append_row(path, json.dumps(row, sort_keys=True, default=str))


def output(path, force=False):
    """Where a resuming step appends the rows of `path`: the file itself (the rows already written are kept and not
    made again), or with `force` a new file beside it, `<path>.new`, emptied first (a new file left by a forced run
    that stopped is not continued); `replaced` puts it in the place of `path` once the step is complete."""
    if not force:
        return path
    new = path + ".new"
    if os.path.exists(new):
        os.remove(new)
    return new


def replaced(path, force=False):
    """End a step that `output` gave a new file for: the new file (empty where the step wrote no row) replaces
    `path`."""
    if not force:
        return
    new = path + ".new"
    if not os.path.exists(new):
        os.makedirs(os.path.dirname(new), exist_ok=True)
        open(new, "w").close()
    os.replace(new, path)


def read_rows(path):
    """The rows of a table of JSON lines; a line cut by a run stopped while writing it is left out and counted."""
    return rawfile.jsonl_rows(path)


def fetch_rows(fetches=None, series=None):
    """The rows of `fetches.jsonl` that belong to the attempt their series' row names (module docstring):
    the rows of an attempt that a stopped run left without its series row are left out, and counted. `fetches` and
    `series` name another frame's two files (the bulk frame's, ArrayExpress's) written in the same order."""
    fetches, series = fetches or rec("fetches.jsonl"), series or rec("series.jsonl")
    attempt = {r["accession"]: r.get("attempt") for r in read_rows(series)}
    out, left = [], 0
    for r in read_rows(fetches):
        if r["series"] in attempt and attempt[r["series"]] == r.get("attempt"):
            out.append(r)
        else:
            left += 1
    if left:
        print(f"{fetches}: {left} row{'s' if left > 1 else ''} of an attempt no series row names "
              "(a run stopped between them), left out", file=sys.stderr, flush=True)
    return out


def url_of(acc, f):
    return F.sample_url(f["where"], f["name"]) if f["where"] != "series" else F.series_url(acc) + f["name"]


def owner_of(acc, f):
    return f["where"] if f["where"] != "series" else acc


def range_holdings(files):
    """{place: the file to read by ranges}: per sample (or the series), the first kind of `RANGE_KINDS` it holds; a
    bundle only when its name says it is a matrix folder (`matri`: 10x's `filtered_feature_bc_matrix`,
    `gene_bc_matrices`); a member of a RAW.tar that no sample names is not reachable alone."""
    by = {}
    for kind in RANGE_KINDS:
        for f in sorted(files, key=lambda f: f["name"]):
            if f["kind"] != kind or f["where"] == "raw_tar":
                continue
            if kind == "bundle" and not (f["name"].lower().endswith((".tar.gz", ".tgz")) and "matri" in f["name"].lower()):
                continue
            by.setdefault(f["where"], f)
    return by


def pick(places, k, rng):
    keys = sorted(places)
    return keys if k is None or len(keys) <= k else sorted(rng.sample(keys, k))


def read_by_range(fetcher, acc, f):
    """The list read out of an HDF5 file or a bundle by byte ranges (the ranges lie in the store as fetched); the list
    itself is derived from them and written to `records/census/range_lists/<owner>/<file>.list-...` (a TSV of id and
    symbol for an HDF5 file; the member as it was for a bundle): (its name there or None, cost)."""
    url, owner = url_of(acc, f), owner_of(acc, f)
    if f["kind"] == "bundle":
        data, cost = RG.bundle_member(fetcher, owner, url, f["name"], f["bytes"] or BUNDLE_CAP,
                                      lambda m: F.file_kind(m) == "list", step=BLOCK, cap=BUNDLE_CAP)
        if data is None:
            return None, cost
        name = f"{owner}/{f['name']}.list-{cost['member'].replace('/', '_')}"
    else:
        size = f["bytes"] if f["exact"] else RG.size_of(fetcher, url, f["name"], owner, block=BLOCK)
        if not size:
            return None, dict(requests=1, bytes=None, problem="no size")
        ids, syms, cost = RG.h5_genes(fetcher, url, f["name"], owner, size, block=BLOCK, limit=H5_LIMIT)
        if not ids and not syms:
            return None, cost
        n = max(len(ids or []), len(syms or []))
        cols = [ids or [""] * n, syms or [""] * n]
        data = "".join(f"{a}\t{b}\n" for a, b in zip(*cols)).encode()
        name = f"{owner}/{f['name']}.list-genes.tsv"
    path = os.path.join(rec("range_lists"), name)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path + ".tmp", "wb") as fh:
        fh.write(data)
    os.replace(path + ".tmp", path)
    return f"range_lists/{name}", cost


def census_one(fetcher, u, every, log):
    acc = u["accession"]
    t0 = time.monotonic()
    asked0 = fetcher.client.asked
    files, status = F.series_files(fetcher, acc)
    reach, kinds = F.holding(files)
    whole = f"{acc}/{acc}_family.soft.gz"
    if not fetcher.store.has(whole):
        fetcher.get(F.series_url(acc, "soft/") + f"{acc}_family.soft.gz", P.soft_name(acc), acc,
                    byte_range=(0, P.SOFT_HEAD - 1), ext="gz")
    rng = random.Random(f"{SEED}:{acc}")
    lists = F.list_files(files)
    alone = {w: v[0] for w, v in lists.items()}
    ranged = range_holdings(files) if not alone else {}
    places = alone or ranged
    k = (SAMPLE_CAP if every else LISTS_PER_SERIES)
    chosen = pick(places, k, rng)
    attempt = secrets.token_hex(8)  # the series' fetch rows and its row: read together or not at all (`fetch_rows`)
    fetched = []
    for w in chosen:
        f = places[w]
        if alone:
            row = fetcher.get(url_of(acc, f), f"{owner_of(acc, f)}/{f['name']}", acc, ext="gz")
            ok = row.get("http_status") == 200 and not row.get("error")
            fetched.append(dict(series=acc, where=w, name=f["name"], kind=f["kind"], how="alone",
                                stored=row.get("endpoint") if ok else None, status=row.get("http_status"),
                                error=row.get("error"), bytes=row.get("bytes"), seconds=row.get("seconds"),
                                attempt=attempt))
        else:
            try:
                name, cost = read_by_range(fetcher, acc, f)
            except Exception as e:  # noqa: BLE001  (a file the reading by ranges cannot read never stops the census)
                if rawfile.local_write_error(e):
                    raise  # a failure of this file system is no answer of the server: the step ends, no row
                name, cost = None, dict(problem=f"{type(e).__name__}: {e}"[:200])
            fetched.append(dict(series=acc, where=w, name=f["name"], kind=f["kind"], how="range", stored=name,
                                error=cost.get("problem"), bytes=cost.get("bytes"), requests=cost.get("requests"),
                                size=f["bytes"], attempt=attempt))
    for row in fetched:
        append(rec("fetches.jsonl"), row)
    append(rec("series.jsonl"), dict(
        accession=acc, attempt=attempt, pdat=u.get("pdat"), year=u.get("year"), organisms=u.get("organisms"),
        gdstype=u.get("gdstype"),
        suppfile=u.get("suppfile"), n_samples=u.get("n_samples"), listing=status, reach=reach, kinds=kinds,
        n_files=len(files), n_list_files=sum(1 for f in files if f["kind"] == "list"), n_alone_places=len(alone),
        n_range_places=len(ranged), every_sample=every, capped=len(places) > k, lists_chosen=len(chosen),
        lists_fetched=sum(1 for r in fetched if r["stored"]), requests=fetcher.client.asked - asked0,
        seconds=round(time.monotonic() - t0, 1),
        files_by_kind={kd: sum(1 for f in files if f["kind"] == kd) for kd in kinds},
        bytes_by_kind={kd: sum(f["bytes"] or 0 for f in files if f["kind"] == kd) for kd in kinds}))
    log(f"{acc} {reach} places={len(places)} chosen={len(chosen)} every={every} {status} "
        f"{time.monotonic() - t0:.1f}s asked={fetcher.client.asked}")


def part_of(accession, n):
    """The stream a series belongs to when the census runs as `n` disjoint streams (a hash of its accession)."""
    return int(hashlib.sha256(f"part:{accession}".encode()).hexdigest()[:8], 16) % n


def step_fetch(fetcher, universe, max_hours=None, limit=None, log=print, part=None):
    done = {r["accession"] for r in read_rows(rec("series.jsonl"))}
    if part:
        universe = [u for u in universe if part_of(u["accession"], part[1]) == part[0]]
    t0 = time.monotonic()
    n = 0
    reachable_seen = sum(1 for r in read_rows(rec("series.jsonl")) if r["reach"] in ("alone", "range"))
    for u in order(universe):
        if u["accession"] in done:
            continue
        if max_hours and time.monotonic() - t0 > max_hours * 3600:
            log(f"stopping after {max_hours} h")
            break
        if limit is not None and n >= limit:
            break
        # every sample's list for the first EVERY_SAMPLE series of the order whose list can be reached: the series'
        # reach is known only after its listing, so the choice is made in census_one from the running count
        every = reachable_seen < EVERY_SAMPLE
        census_one(fetcher, u, every, log)
        last = read_last(rec("series.jsonl"))
        if last["reach"] in ("alone", "range"):
            reachable_seen += 1
        n += 1
    return n


def remaining(universe, part=None):
    """How many series of the universe (of stream `part` where given) `series.jsonl` does not hold yet: the census is
    whole when none remains."""
    done = {r["accession"] for r in read_rows(rec("series.jsonl"))}
    return sum(1 for u in universe if u["accession"] not in done and (not part or part_of(u["accession"], part[1])
                                                                      == part[0]))


def read_last(path):
    with open(path, "rb") as fh:
        fh.seek(0, 2)
        size = fh.tell()
        fh.seek(max(0, size - 65536))
        tail = fh.read().decode("utf-8", "replace").strip().splitlines()
    return json.loads(tail[-1])


def content_path(sha):
    return os.path.join(rec("contents"), sha[:2], f"{sha}.json.gz")


def put_content(doc):
    """A list's identifiers, written once per content (`records/census/contents/<sha256[:2]>/<sha256>.json.gz`: the
    organism, the ids, the symbols and the (id, symbol) pairs of its rows); its sha256."""
    import gzip
    raw = json.dumps(doc, sort_keys=True, separators=(",", ":")).encode()
    sha = hashlib.sha256(raw).hexdigest()
    path = content_path(sha)
    if not os.path.exists(path):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with gzip.open(path + f".{os.getpid()}.tmp", "wb") as fh:
            fh.write(raw)
        os.replace(path + f".{os.getpid()}.tmp", path)
    return sha


def get_content(sha):
    import gzip
    with gzip.open(content_path(sha), "rb") as fh:
        return json.loads(fh.read())


def step_read(store, universe, force=False):
    orgs = {u["accession"]: u.get("organisms") or [] for u in universe}
    readings, lists = output(rec("readings.jsonl"), force), output(rec("lists.jsonl"), force)
    done = {r["list"] for r in read_rows(lists)}
    n = 0
    for fr in fetch_rows():
        name = fr.get("stored")
        if not name or name in done:
            continue
        base = dict(list=name, series=fr["series"], where=fr["where"], name=fr["name"], how=fr["how"])
        if fr["how"] == "range":
            with open(os.path.join(rec(""), name), "rb") as fh:
                data = fh.read()
        elif store.has(name):
            data = store.read(name)
        else:
            append(lists, dict(base, problem="not in the store"))
            done.add(name)
            continue
        t0 = time.monotonic()
        rd = R.read_list(data, fr["name"])
        rd["read_seconds"] = round(time.monotonic() - t0, 3)
        so = orgs.get(fr["series"], [])
        organism = rd.get("main_organism")
        if not organism and rd.get("form") == "symbols" and len(so) == 1:
            organism = R.organism_key(so[0])
        ids = rd.get("ids", {}).get(organism, []) if organism else []
        syms = rd.get("symbols", {}).get(organism if rd.get("form") == "ensembl" else "_unknown", []) if organism else []
        pairs = rd.get("pairs", {}).get(organism, []) if organism else []
        content = put_content(dict(organism=organism, ids=ids, symbols=syms, pairs=pairs))
        append(readings, dict(base, organism=organism, content_file=content, n_ids=len(ids), n_symbols=len(syms),
                              n_pairs=len(pairs)))
        append(lists, dict(base, organism=organism, **{k: v for k, v in rd.items()
                                                       if k not in ("ids", "symbols", "pairs", "name")},
                           n_ids_main=len(ids), n_symbols_main=len(syms), n_pairs_main=len(pairs)))
        done.add(name)
        n += 1
    replaced(rec("readings.jsonl"), force)
    replaced(rec("lists.jsonl"), force)
    return n


def step_stated(store, force=False):
    """Each census series' statement (`stated.statement`, the patterns of `stated.tsv` as they are: their sha256 is in
    every row) and its dates (`stated.soft_dates`) -> `records/census/stated.jsonl`, appended (`output`)."""
    from idtrack_reproducibility.experiments.survey import stated as ST
    with open(os.path.join(os.path.dirname(ST.__file__), "stated.tsv"), "rb") as fh:
        patterns = hashlib.sha256(fh.read()).hexdigest()
    out = output(rec("stated.jsonl"), force)
    done = {r["accession"] for r in read_rows(out)}
    n = 0
    for srow in read_rows(rec("series.jsonl")):
        acc = srow["accession"]
        if acc in done:
            continue
        name = f"{acc}/{acc}_family.soft.gz"
        name = name if store.has(name) else P.soft_name(acc)
        if not store.has(name):
            append(out, dict(accession=acc, stated=None, problem="no SOFT file", patterns=patterns))
            continue
        data = store.read(name)
        orgs = [R.organism_key(o) for o in srow.get("organisms") or []]
        append(out, dict(accession=acc, organisms=orgs, patterns=patterns, dates=ST.soft_dates(data),
                         **ST.statement(data, orgs)))
        n += 1
    replaced(rec("stated.jsonl"), force)
    return n


class Offline:
    """A fetcher that answers only from the store (a range not stored raises): a step that reads stored ranges again
    asks no host, so it never opens a second connection beside a running fetch."""

    def __init__(self, store):
        self.store = store

    def get(self, url, name, accession, **kw):
        if not self.store.has(name):
            raise OSError(f"{name}: not in the store")
        return self.store.by_name[name]


FIELD_RE = re.compile(r"version|reference|genome|annotation|gencode|ensembl|chemistry|software|pipeline", re.I)


def h5_fields(fetcher, url, name, owner, size):
    """The release fields an HDF5 file itself carries: its attributes (root, `matrix`, `features`, AnnData's `uns`)
    whose names say version, reference, genome, annotation, ..., and the first value of 10x's `features/genome`."""
    import h5py
    rf = RG.RangeFile(fetcher, url, name, owner, size, block=BLOCK)
    out = {}
    with h5py.File(rf, "r") as h:
        for g in ("/", "matrix", "matrix/features", "uns"):
            if g in h:
                for k, v in h[g].attrs.items():
                    if FIELD_RE.search(k):
                        out[f"{g}@{k}"] = RG._s(v) if isinstance(v, (bytes, str)) else str(v)[:200]
        for path in ("matrix/features/genome",):
            if path in h:
                out[path] = sorted({RG._s(x) for x in h[path][:50]})
        if "uns" in h and isinstance(h["uns"], h5py.Group):
            for k in h["uns"].keys():
                if FIELD_RE.search(k):
                    v = h["uns"][k]
                    out[f"uns/{k}"] = RG._s(v[()]) if isinstance(v, h5py.Dataset) and v.shape == () else "(group or array)"
    return out


def step_fields(store, force=False):
    """The release fields of every HDF5 file the census read by ranges, from the stored ranges only (`Offline`) ->
    `records/census/file_fields.jsonl`, appended (`output`)."""
    out = output(rec("file_fields.jsonl"), force)
    done = {r["stored"] for r in read_rows(out)}
    off = Offline(store)
    series = {r["accession"]: r for r in read_rows(rec("series.jsonl"))}
    n = 0
    for fr in fetch_rows():
        if fr["how"] != "range" or fr["kind"] not in ("h5", "h5ad", "loom") or not fr.get("stored") or fr["stored"] in done:
            continue
        owner = fr["where"] if fr["where"] != "series" else fr["series"]
        url = F.sample_url(owner, fr["name"]) if fr["where"] != "series" else F.series_url(fr["series"]) + fr["name"]
        size = fr.get("size")
        try:
            if not size or fr["where"] == "series":
                size = RG.size_of(off, url, fr["name"], owner, block=BLOCK) or size
            fields, problem = h5_fields(off, url, fr["name"], owner, size), None
        except Exception as e:  # noqa: BLE001  (a block never read, a file h5py cannot open)
            fields, problem = {}, f"{type(e).__name__}: {e}"[:200]
        append(out, dict(stored=fr["stored"], series=fr["series"], where=fr["where"], name=fr["name"], kind=fr["kind"],
                         fields=fields, problem=problem, organisms=(series.get(fr["series"]) or {}).get("organisms")))
        n += 1
    replaced(rec("file_fields.jsonl"), force)
    return n


LABEL_RE = re.compile(r"meta|annot|cell[_.-]?type|celltype|cluster|label|obs\b|cell[_.-]?info|identit", re.I)


IMMUNE_RE = re.compile(r"contig|clonotype|airr", re.I)  # immune receptors' annotations, not cells' labels


def step_labels(store, force=False):
    """Which series hold a matrix with their authors' cell labels, by the names of their files (from the stored
    listings only: `Offline`): an AnnData `.h5ad` (its annotation columns not read), or a table whose name says cell
    metadata (`LABEL_RE`) beside a matrix -> `records/census/labels.jsonl`, appended (`output`)."""
    out = output(rec("labels.jsonl"), force)
    done = {r["accession"] for r in read_rows(out)}
    off = Offline(store)
    n = 0
    for srow in read_rows(rec("series.jsonl")):
        acc = srow["accession"]
        if acc in done:
            continue
        try:
            files, status = F.series_files(off, acc)
        except OSError as e:
            files, status = [], str(e)
        h5ad = [f["name"] for f in files if f["kind"] == "h5ad"]
        meta = [f["name"] for f in files if f["kind"] in ("table", "list", "other") and LABEL_RE.search(f["name"])
                and not F.BARCODES_RE.search(f["name"]) and not IMMUNE_RE.search(f["name"])]
        matrix = any(f["kind"] in ("mtx", "h5", "h5ad", "loom", "bundle", "rds") for f in files)
        append(out, dict(accession=acc, h5ad=h5ad[:20], n_h5ad=len(h5ad), metadata_tables=meta[:20],
                         n_metadata_tables=len(meta), matrix=matrix, labelled=bool(h5ad) or (bool(meta) and matrix),
                         listing=status, organisms=srow.get("organisms"), year=srow.get("year")))
        n += 1
    replaced(rec("labels.jsonl"), force)
    return n


def main(argv=None):
    ap = argparse.ArgumentParser(prog="survey.census", description=__doc__.split("\n\n")[0])
    ap.add_argument("step", choices=["fetch", "read", "stated", "fields", "labels"])
    ap.add_argument("--day", default="2026-11-30")
    ap.add_argument("--max-hours", type=float, default=None)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--part", default=None, help="i/n: fetch only the series of stream i of n (disjoint streams)")
    ap.add_argument("--per-second", type=float, default=None,
                    help="requests a second to NCBI's file server for this stream (default: the store's rate)")
    ap.add_argument("--force", action="store_true",
                    help="read, stated, fields, labels: write the step's output again from the start, into a new file "
                         "that replaces it when complete")
    a = ap.parse_args(argv)
    if a.force and a.step == "fetch":
        ap.error("fetch has no --force: a series that series.jsonl holds is never asked for again")
    universe = F.read_jsonl(os.path.join(S.records_root(), f"universe_{a.day}.jsonl"))
    if a.step == "fetch":
        fetcher = S.Fetcher(log=print)
        if a.per_second:
            fetcher.client.hosts = dict(S.HOSTS, ncbi_ftp=S.K.Host("ncbi_ftp", a.per_second, "a stream of the census"))
        part = tuple(int(x) for x in a.part.split("/")) if a.part else None
        n = step_fetch(fetcher, universe, a.max_hours, a.limit, log=lambda *x: print(*x, flush=True), part=part)
        print(f"{n} series this run", flush=True)
        if a.limit is None:
            left = remaining(universe, part)
            if left:
                print(f"{left} series of the {'stream' if part else 'universe'} are not fetched yet: the census is "
                      "not whole; run the step again, it goes on where it stopped", flush=True)
                return 3
    elif a.step == "read":
        print(step_read(S.Store(), universe, a.force), "lists read")
    elif a.step == "stated":
        print(step_stated(S.Store(), a.force), "series read for their statement")
    elif a.step == "fields":
        print(step_fields(S.Store(), a.force), "HDF5 files read for their fields")
    elif a.step == "labels":
        print(step_labels(S.Store(), a.force), "series read for their cell labels")
    return 0


if __name__ == "__main__":
    sys.exit(main())
