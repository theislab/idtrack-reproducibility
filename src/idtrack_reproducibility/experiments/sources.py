"""The committed manifests of what the experiments fetched, the check of a store against its manifest, and the mirror
of stored files (docs/reproduce.md, "Fetched files").

**The manifest** of an experiment is `experiments/<name>/fetched.tsv` (`.tsv.gz` above 5,000 rows), written by
`idtrack-repro experiments sources <name>` from the experiment's store of record (`<experiments>/<name>/raw/`): one
row per stored file (`COLUMNS`). A file a request stored is read from the store's index (`index.jsonl`, wherever it
lies under `raw/`: the survey's and the portal's named stores, family G's stores of the committees' records): its
request (`request_id`, `url`, `params`), the time it was asked, the status, its bytes and its sha256 (hashed again
from the file: a file whose bytes differ from its index row is an error); a file under `raw/` that no index names (a
listing kept by hand, a copy with its own record) is a row without a request. A refusal the source answered (a status
other than 200, its body kept under a name of its own) is a file its request stored as an answer is: its row names
it, with its status. Each row's `source` and `reproducible`
come from the experiment's `SOURCES` (in `steps.py`): an ordered list of `(pattern, source, reproducible, why)`,
the first whose pattern (`fnmatch` on the path) matches; `reproducible` is `exact` (the source serves the same bytes
again: a file at a commit, an archived release) or `stored` (only the stored response holds it: a query service's
answer of a day, a listing of a growing archive, a file replaced at the same address). A row no pattern matches is
an error of the declaration.

**The check** (`idtrack-repro experiments fetch`) compares a store with its manifest, request by request (a file
without a request by its path), and puts each in one class: `same` (the same bytes), `changed` (the source answered
the same request with other bytes), `gone` (the manifest's file is not in the store: the source refused or failed,
or no step asks it any more), `new` (in the store, not in the manifest); a file the store holds under another request
(fetched from its address where the record took it in from an earlier study) is `same` by its path and bytes, and so
is a manifest's file the store keeps at its path when its request was answered again since (the later answer is
`new`). It writes `<experiments>/<name>/sources_check.tsv` and prints the counts by class and source.

**The mirror** (`IDTRACK_REPRO_RAW_MIRROR`): a folder, or the address of one (`https://...`), laid out as the data
root's experiments location (`<mirror>/<name>/raw/...`: a deposited copy of the stores). Before the fetch steps run,
every file of the manifest that the store lacks is taken from the mirror when its sha256 is the manifest's, with its
request's row from the mirror's index (and its headers), so that the experiment's own fetcher finds it stored and
asks the source only for what the mirror did not hold. A file of the mirror whose checksum differs is not taken. A
file is written as `idtrack_reproducibility.rawfile` says (a temporary name of its own, then its name, never over a
file), and its row is appended after it: a seed stopped between the two leaves a file under its name without its
row, which the next seed records from the mirror's row where the file holds the manifest's bytes (`indexed`; a file
of other bytes under the name stays as it is, `exists`; a file of the manifest's bytes is `held`). A request of which
the store holds an earlier answer than the manifest's (a refusal of one day, answered on a later one) takes the
manifest's answer beside the earlier file, with its row appended, so that the store reads the request as the mirror
does; which answer is the later is read from the two rows' times (the store's last row of the request, the mirror's
row), and where the store's is the later nothing is taken and the case is counted and printed (`later_in_store`).
A temporary file a seed left under the fixed name of earlier code (`<file>.tmp`) gives the file its name where its
bytes are the manifest's, and is kept as it is where they are not. `idtrack-repro experiments fetch --seed` takes the
files and checks the stores without running any step.
"""
from __future__ import annotations

import csv
import fnmatch
import gzip
import hashlib
import io
import json
import os
import re
import sys

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility import rawfile

HERE = os.path.dirname(os.path.abspath(__file__))
COLUMNS = ["path", "index", "request_id", "url", "params", "fetched", "status", "bytes", "sha256", "source",
           "reproducible"]
REPRODUCIBLE = ("exact", "stored")
INDEX_FILES = ("index.jsonl", "INDEX.tsv", "index.tsv")  # family G's and the named stores'; two tables of rows
# the indexes and logs of passes (appended to by every pass), not stored files
NOT_STORED = ("index.jsonl", "headers.jsonl", "index.parquet", "INDEX.tsv", "index.tsv", "passes.jsonl")
GZ_ABOVE = 5000
OK = (200, 206)


def raw_root(name):
    return os.path.join(CFG.get().experiments, name, "raw")


def manifest_path(name, existing=True):
    """The committed manifest of an experiment (the `.tsv.gz` where that one exists)."""
    base = os.path.join(HERE, name, "fetched.tsv")
    if existing and os.path.exists(base + ".gz"):
        return base + ".gz"
    return base


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def _rules(name):
    from idtrack_reproducibility.experiments import spine
    return list(getattr(spine.declaration(name), "SOURCES", ()))


def classify(name, path, rules=None):
    """(source, reproducible) of a stored path by the experiment's `SOURCES`; None where no pattern matches."""
    for pat, source, repro, _why in (rules if rules is not None else _rules(name)):
        if fnmatch.fnmatch(path, pat):
            return source, repro
    return None


def index_names(name):
    """The file names of a store's indexes: the common ones and those the experiment's `STORE_INDEX` names (a table
    of rows kept under another name, such as `SOURCES.tsv`)."""
    from idtrack_reproducibility.experiments import spine
    return INDEX_FILES + tuple(getattr(spine.declaration(name), "STORE_INDEX", ()))


def store_rows(folder, rehash=True, names=INDEX_FILES):
    """One row per file of a store (module docstring): {key: row}; a key is `<index>#<request_id>` for a file a request
    stored, `<path>` for one without a request. With `rehash` false a file's sha256 is its index row's, and a file whose
    row carries none is hashed. Returns (rows, problems)."""
    rows, problems, named = {}, [], set()
    for dp, dns, fns in os.walk(folder):
        dns.sort()
        for fn in sorted(fns):
            if fn not in names:
                continue
            ip = os.path.join(dp, fn)
            rel_dir = os.path.relpath(dp, folder)
            rel_dir = "" if rel_dir == "." else rel_dir
            last = _index_rows(ip)
            for rid, r in last.items():
                if not r.get("file"):
                    continue  # nothing stored (an error without a body)
                path = os.path.join(rel_dir, r["file"]) if rel_dir else r["file"]
                full = os.path.join(folder, path)
                named.add(path)
                if not os.path.exists(full):
                    problems.append(f"{path}: named by {os.path.relpath(ip, folder)} but not in the store")
                    continue
                size = os.path.getsize(full)
                # a row without a sha256 (an error kept with its body, which some stores record without one) is hashed
                # from its file, so that the file is judged by its bytes
                sha = sha256(full) if rehash or not r.get("sha256") else r["sha256"]
                if r.get("sha256") and rehash and sha != r["sha256"]:
                    problems.append(f"{path}: its bytes differ from its index row (sha256 {r['sha256'][:12]}...)")
                if r.get("bytes") is not None and size != r["bytes"] and not (r.get("error") or "").startswith("partial"):
                    problems.append(f"{path}: {size} bytes, its index row says {r['bytes']}")
                params = r.get("params") or {}
                row = dict(
                    path=path, index=os.path.relpath(ip, folder), request_id=r.get("request_id") or "",
                    url=r.get("url") or "",
                    params=json.dumps(params, sort_keys=True, separators=(",", ":")) if params else "",
                    fetched=(r.get("asked_at") or "")[:10], status=str(r.get("http_status") or ""),
                    bytes=str(size), sha256=sha)
                rows[key_of(row)] = row
    for dp, dns, fns in os.walk(folder):
        dns.sort()
        for fn in sorted(fns):
            full = os.path.join(dp, fn)
            path = os.path.relpath(full, folder)
            if fn in NOT_STORED or fn in names or path in named or fn.endswith((".part", ".tmp")):
                continue
            import datetime
            t = datetime.datetime.fromtimestamp(os.path.getmtime(full), datetime.timezone.utc).date().isoformat()
            rows[path] = dict(path=path, index="", request_id="", url="", params="", fetched=t, status="",
                              bytes=str(os.path.getsize(full)), sha256=sha256(full))
    return rows, problems


# The statuses of a table's row that name a usable answer: a whole response (`complete`, `200`, `206`, `ok`), a file
# imported from an earlier fetch, a member read from a stored archive, and a response kept as it came when its stream
# was stopped on purpose (`partial`: the vocabularies store's head of an archive, completed by a range). A row of
# another status whose file is there names it too (a kept refusal, the source's answer of its day), with its status.
STORED_STATUSES = ("complete", "200", "206", "ok", "imported", "member", "partial")


def _tsv_path(r):
    """The path in its store of the file a table's row names (relative to the table's folder)."""
    if r.get("list_id") and r.get("file"):  # the vocabularies store: one folder per list
        return f"{r['list_id']}/{r['file']}"
    return r.get("path") or r.get("name") or r.get("file") or ""


def _index_rows(ip):
    """{key in the index: the last row of it} of an index file: family G's and the named stores' `index.jsonl` by
    request id; a table of rows (the expression store's `INDEX.tsv`: `path`, `url`, `fetched_at`, status `complete`;
    the knowledge store's `index.tsv`: `name`, `address`, `time`, status `200`; the `SOURCES.tsv` of the rebuild and
    connected stores: `path`, `address`, `time`, status `ok`; the vocabularies store's `index.tsv`: `list_id` and
    `file`, statuses `200`, `206`, `imported`, `member`, `partial`) by its file, read as the same fields. A row names
    its file whenever the file is there: a usable answer (`STORED_STATUSES`) with the status 200, a kept refusal (a
    status the source answered, such as 404 or 500, its body kept under a name of its own) with its own status, so
    that the refusal is a stored file of its request, in the manifest with its row and taken with its row by the
    seed. A row whose file is not there (an error without a body) names none."""
    last = {}
    if ip.endswith(".tsv"):
        for r in rawfile.table_rows(ip, quoted=True)[1]:  # a row cut short by a stopped writer is left out
            path = _tsv_path(r)
            there = bool(path) and os.path.isfile(os.path.join(os.path.dirname(ip), path))
            status = r.get("status", r.get("http_status"))
            last[path] = dict(file=path if there else "", url=r.get("url") or r.get("address"),
                              asked_at=r.get("fetched_at") or r.get("time") or r.get("asked_at"),
                              http_status=200 if status in STORED_STATUSES else status,
                              bytes=int(r["bytes"]) if there and r.get("bytes") else None, sha256=r.get("sha256"),
                              error=r.get("error") or None)
        return last
    for r in rawfile.jsonl_rows(ip):  # a row cut short by a stopped writer is left out
        # the last row of a request wins (as the stores read it); an index kept without request ids (a file fetched
        # by hand, with its address) by the file it names
        last[r.get("request_id") or r.get("file") or r.get("url")] = r
    return last


def key_of(r):
    """A stored file's key: its request in its index (the request id, else its path), else its path."""
    if r.get("index"):
        return f"{r['index']}#{r.get('request_id') or r['path']}"
    return r["path"]


def write_manifest(name, rows, path=None):
    rows = sorted(rows, key=lambda r: (r["path"], r["index"], r["request_id"]))
    path = path or manifest_path(name, existing=False)
    if len(rows) > GZ_ABOVE:
        path = path if path.endswith(".gz") else path + ".gz"
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    data = buf.getvalue().encode()
    if path.endswith(".gz"):
        data = gzip.compress(data, mtime=0)
    with open(path + ".tmp", "wb") as fh:
        fh.write(data)
    os.replace(path + ".tmp", path)
    other = path[:-3] if path.endswith(".gz") else path + ".gz"
    if os.path.exists(other):
        os.remove(other)  # one manifest per experiment
    return path


def read_manifest(name, path=None):
    path = path or manifest_path(name)
    if not os.path.exists(path):
        return None
    with (gzip.open(path, "rt") if path.endswith(".gz") else open(path)) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def cmd_manifest(name, store=None, out=print):
    """Write `experiments/<name>/fetched.tsv` from a store (default the configured data root's)."""
    folder = store or raw_root(name)
    if not os.path.isdir(folder):
        raise SystemExit(f"no store at {folder}")
    rows, problems = store_rows(folder, names=index_names(name))
    rules = _rules(name)
    for r in rows.values():
        c = classify(name, r["path"], rules)
        if c is None:
            problems.append(f"{r['path']}: no pattern of {name}'s SOURCES matches it")
            c = ("", "")
        r["source"], r["reproducible"] = c
    for p in problems:
        out("problem: " + p)
    path = write_manifest(name, list(rows.values()))
    total = sum(int(r["bytes"]) for r in rows.values())
    out(f"{name}: {len(rows)} files, {total:,} bytes -> {os.path.relpath(path, os.path.dirname(os.path.dirname(HERE)))}")
    return 1 if problems else 0


def compare(name, folder=None, manifest=None):
    """[(class, detail, row)] of a store against its manifest (module docstring, "The check")."""
    folder = folder or raw_root(name)
    manifest = manifest if manifest is not None else read_manifest(name)
    if manifest is None:
        raise SystemExit(f"{name} has no manifest (experiments/{name}/fetched.tsv)")
    have, _ = store_rows(folder, rehash=False, names=index_names(name)) if os.path.isdir(folder) else ({}, [])
    status_of = _request_status(folder, index_names(name))
    out, seen, later, kept = [], set(), [], set()
    for m in manifest:
        k = key_of(m)
        seen.add(k)
        h = have.get(k)
        if h is None and not m.get("index"):
            out.append(("gone", "no request fetches it: only the deposited store holds it", m))
        elif h is None:
            st = status_of.get((m["index"], m["request_id"] or os.path.relpath(m["path"], os.path.dirname(m["index"]) or ".")))
            out.append(("gone", f"asked, not stored: {st}" if st else "not asked", m))
        elif h["sha256"] != m["sha256"] and h["path"] != m["path"] and _holds(folder, m):
            # the manifest's file is kept as it was (a refusal, say) and the request was asked again since: the file
            # is the same, the later answer is new
            out.append(("same", f"kept; the request has a later answer, {h['path']}", m))
            later.append(h)
            kept.add(m["path"])
        elif h["sha256"] != m["sha256"]:
            out.append(("changed", f"{h['bytes']} bytes, sha256 {h['sha256'][:12]}... (was {m['sha256'][:12]}...)", m))
        else:
            out.append(("same", "", m))
    rules = _rules(name)
    for k, h in list(have.items()) + [(None, h) for h in later]:
        if (k is None or k not in seen) and h["path"] not in kept:
            c = classify(name, h["path"], rules) or ("", "")
            out.append(("new", "", dict(h, source=c[0], reproducible=c[1])))
    # a file the manifest has under one request and the store under another (taken in from an earlier study, fetched
    # here from its address): the same file when its path and bytes are the same, changed when only its path is
    by_path = {r["path"]: (i, r) for i, (c, _, r) in enumerate(out) if c == "new"}
    drop = set()
    for i, (c, d, r) in enumerate(out):
        if c == "gone" and r["path"] in by_path:
            j, h = by_path[r["path"]]
            same = h["sha256"] == r["sha256"]
            out[i] = ("same" if same else "changed", "" if same else f"sha256 {h['sha256'][:12]}... (was "
                      f"{r['sha256'][:12]}...)", r)
            out[i] = (out[i][0], (out[i][1] + "; " if out[i][1] else "") + "stored under another request", r)
            drop.add(j)
    return [x for i, x in enumerate(out) if i not in drop]


def _holds(folder, m):
    """Whether a store holds a manifest's file at its path with its bytes."""
    p = os.path.join(folder, m["path"])
    return os.path.isfile(p) and sha256(p) == m["sha256"]


def _request_status(folder, names=INDEX_FILES):
    """{(index, request id): the last status or error} of every request of a store, stored or not."""
    out = {}
    if not os.path.isdir(folder):
        return out
    for dp, _, fns in os.walk(folder):
        for fn in names:
            if fn in fns:
                ip = os.path.join(dp, fn)
                for k, r in _index_rows(ip).items():
                    out[(os.path.relpath(ip, folder), k)] = r.get("error") or f"HTTP {r.get('http_status')}"
    return out


def write_check(name, result, out=print):
    import collections
    p = os.path.join(CFG.get().experiments, name, "sources_check.tsv")
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["class", "path", "source", "reproducible", "bytes", "sha256", "detail"])
        for cls, detail, r in result:
            w.writerow([cls, r["path"], r.get("source", ""), r.get("reproducible", ""), r["bytes"], r["sha256"], detail])
    by = collections.Counter((cls, r.get("source", ""), r.get("reproducible", "")) for cls, _, r in result)
    for (cls, src, rep), n in sorted(by.items()):
        out(f"{name}\t{cls}\t{src}\t{rep}\t{n}")
    return p


# --- the mirror --------------------------------------------------------------------------------------------------


def mirror():
    return os.environ.get("IDTRACK_REPRO_RAW_MIRROR") or ""


def _mirror_read(base, rel):
    """The bytes of `<base>/<rel>` (a folder or an https address), or None."""
    if base.startswith(("https://", "http://")):
        import requests
        from idtrack_reproducibility.families.g import client as K
        r = requests.get(base.rstrip("/") + "/" + rel, headers={"User-Agent": K.USER_AGENT}, timeout=(30, 600))
        return r.content if r.status_code == 200 else None
    p = os.path.join(base, rel)
    if not os.path.exists(p):
        return None
    with open(p, "rb") as fh:
        return fh.read()


def seed(name, base=None, folder=None, out=print):
    """Take from the mirror every file of the manifest that the store lacks (module docstring); returns the counts:
    `taken`, `held` (the store holds the file at its path with its bytes), `indexed` (a file found without its row:
    the row recorded), `later_in_store` (the store's answer of the request is later than the manifest's: kept, nothing
    taken), `absent` (not in the mirror), `differs` (the mirror's bytes are not the manifest's), `exists` (a file of
    other bytes under the name: kept as it is)."""
    base = base or mirror()
    if not base:
        return {}
    folder = folder or raw_root(name)
    manifest = read_manifest(name) or []
    names = index_names(name)
    have, _ = store_rows(folder, rehash=False, names=names) if os.path.isdir(folder) else ({}, [])
    named = {r["path"] for r in have.values() if r["index"]}  # the files an index row names
    asked = _asked_in_store(folder, names) if os.path.isdir(folder) else {}
    counts = dict(taken=0, held=0, indexed=0, later_in_store=0, absent=0, differs=0, exists=0)
    index_rows = {}  # index path -> {request id: (row line, headers line)}

    def mirror_row(m):
        if not m["index"]:
            return None
        if m["index"] not in index_rows:
            index_rows[m["index"]] = _mirror_index(base, f"{name}/raw/{m['index']}")
        rk = m["request_id"] or os.path.relpath(m["path"], os.path.dirname(m["index"]) or ".")
        return index_rows[m["index"]].get(rk)

    want = []
    for m in manifest:
        k = key_of(m)
        h = have.get(k)
        if h is None:
            want.append(m)
        elif h["path"] == m["path"]:
            counts["held" if h["sha256"] == m["sha256"] else "exists"] += 1
        else:
            # the store's last row of the request names another file than the manifest's: the manifest's answer is
            # taken beside it where it is the later one (the mirror's row asked after the store's last row)
            row = mirror_row(m)
            if row is None:
                counts["absent"] += 1
            elif _when(_asked_of(row)) > _when(asked.get(k, "")):
                want.append(m)
            else:
                counts["later_in_store"] += 1
                out(f"{name}: {m['path']} not taken: the store's answer of its request is later ({h['path']}, "
                    f"asked {asked.get(k, '')})")

    for m in want:
        target = os.path.join(folder, m["path"])
        if os.path.exists(target):
            # a file of that name is never written over; one that holds the manifest's bytes and that no row names
            # was linked into place by a seed stopped before its row: the mirror's row is recorded for it
            same = sha256(target) == m["sha256"]
            if same and m["path"] not in named and mirror_row(m) is not None:
                _add_row(folder, m["index"], mirror_row(m))
                counts["indexed"] += 1
            elif same:
                counts["held"] += 1
            else:
                counts["exists"] += 1
            continue
        stale = _stale_temporary(target, m["sha256"])
        body = None
        if stale is None:
            body = _mirror_read(base, f"{name}/raw/{m['path']}")
            if body is None:
                counts["absent"] += 1
                continue
            if hashlib.sha256(body).hexdigest() != m["sha256"]:
                counts["differs"] += 1
                continue
        if m["index"] and mirror_row(m) is None:
            counts["absent"] += 1
            continue
        os.makedirs(os.path.dirname(target), exist_ok=True)
        if stale is None:
            with rawfile.create(target, ".tmp") as fh:
                fh.write(body)
            stale = fh.name
        rawfile.publish(stale, target)
        if m["index"]:
            _add_row(folder, m["index"], mirror_row(m))
        counts["taken"] += 1
    out(f"{name}: from the mirror {counts}")
    return counts


def _when(text):
    """A row's time (ISO 8601, `Z` or an offset) as an aware datetime; the earliest time where there is none."""
    import datetime
    try:
        t = datetime.datetime.fromisoformat((text or "").strip().replace("Z", "+00:00"))
    except ValueError:
        return datetime.datetime.min.replace(tzinfo=datetime.timezone.utc)
    return t if t.tzinfo else t.replace(tzinfo=datetime.timezone.utc)


def _asked_of(row):
    """The time a mirror's index row (`_mirror_index`: its line, headers line, a table's header) says it was asked."""
    line, _, head = row
    if head:
        r = dict(zip(head.split("\t"), line.rstrip("\n").split("\t")))
        return r.get("fetched_at") or r.get("time") or r.get("asked_at") or ""
    try:
        return json.loads(line).get("asked_at") or ""
    except json.JSONDecodeError:
        return ""


def _asked_in_store(folder, names=INDEX_FILES):
    """{key (as `key_of`): the time the store's last row of the request was asked} of the rows that name a file."""
    out = {}
    for dp, dns, fns in os.walk(folder):
        for fn in fns:
            if fn not in names:
                continue
            ip = os.path.join(dp, fn)
            rel = os.path.relpath(ip, folder)
            rel_dir = os.path.dirname(rel)
            for r in _index_rows(ip).values():
                if not r.get("file"):
                    continue
                path = os.path.join(rel_dir, r["file"]) if rel_dir else r["file"]
                out[f"{rel}#{r.get('request_id') or path}"] = r.get("asked_at") or ""
    return out


def _stale_temporary(target, digest):
    """A temporary file a stopped seed left beside `target` (`<file>.tmp`, the fixed name of earlier code, or
    `<file>.<12 hex digits>.tmp`), a regular file of this user with one name whose bytes are the manifest's (`digest`);
    None where there is none. One of other bytes is left as it is."""
    folder, base = os.path.split(target)
    pattern = re.compile(re.escape(base) + r"(\.[0-9a-f]{12})?\.tmp")
    try:
        names = sorted(os.listdir(folder))
    except FileNotFoundError:
        return None
    for n in names:
        p = os.path.join(folder, n)
        if pattern.fullmatch(n) and rawfile.own(p) and sha256(p) == digest:
            return p
    return None


def _add_row(folder, index, row):
    """Append the mirror's row of a request (and its headers line) to the store's index `index`."""
    line, hdr, head = row
    ip = os.path.join(folder, index)
    rawfile.append_row(ip, line.rstrip("\n"), head or None)  # a table's header line where the table is new
    if hdr:
        rawfile.append_row(os.path.join(os.path.dirname(ip), "headers.jsonl"), hdr.rstrip("\n"))


def _mirror_index(base, rel):
    """{request id: (its last index line, its headers line)} of an index of the mirror."""
    out = {}
    body = _mirror_read(base, rel)
    if body is None:
        return out
    lines = body.decode().splitlines()
    if rel.endswith(".tsv"):
        head = lines[0] if lines else ""
        cols = head.split("\t")
        for raw in lines[1:]:
            if raw.strip():
                r = dict(zip(cols, raw.split("\t")))
                out[_tsv_path(r)] = (raw, "", head)  # keyed as the manifest's rows are (`_index_rows`)
        return out
    for raw in lines:
        if raw.strip():
            try:
                r = json.loads(raw)
            except json.JSONDecodeError:  # a row cut short by a stopped writer (rawfile): no request's row
                continue
            out[r.get("request_id") or r.get("file") or r.get("url")] = (raw, "", "")
    hb = _mirror_read(base, os.path.join(os.path.dirname(rel), "headers.jsonl"))
    if hb is not None:
        for raw in hb.decode().splitlines():
            if raw.strip():
                try:
                    rid = json.loads(raw)["request_id"]
                except json.JSONDecodeError:
                    continue
                if rid in out:
                    out[rid] = (out[rid][0], raw, "")
    return out


def cmd_fetch(names, compare_only=False, seed_only=False, out=print):
    """Seed from the mirror, run every fetching step of the experiments (with the steps they wait for, run here), then
    check each store against its manifest. `seed_only`: take from the mirror what each named store lacks and check
    it, running no step (deposited files placed in a store without asking a source or computing anything)."""
    from idtrack_reproducibility.experiments import spine
    status = 0
    if seed_only:
        if not mirror():
            raise SystemExit("IDTRACK_REPRO_RAW_MIRROR names no mirror to take files from")
        for n in names:
            if read_manifest(n) is not None:
                seed(n, out=out)
        compare_only = True
    elif not compare_only:
        # every store a fetching step of these experiments writes or reads, its own and those of the steps it waits
        # for in other experiments, is seeded from the mirror before any step runs: a step run first would ask the
        # network for what the mirror holds
        stores = list(dict.fromkeys(list(names) + [u.experiment for u in spine.select(list(names)).values()]))
        for n in stores:
            if read_manifest(n) is not None:
                seed(n, out=out)
    for n in names:
        if read_manifest(n) is None:
            out(f"{n}: no manifest (experiments/{n}/fetched.tsv); nothing to check")
            continue
        if not compare_only:
            fetchers = [i for i, u in spine.select([n]).items() if u.step.fetches and u.experiment == n]
            if fetchers:  # with the steps they wait for (a list to fetch can be a step's output)
                spine.cmd_run(fetchers)
        res = compare(n)
        write_check(n, res, out=out)
        if any(c in ("changed", "gone") for c, _, _ in res):
            status = 1
    return status


if __name__ == "__main__":
    sys.exit(cmd_fetch(sys.argv[1:]))
