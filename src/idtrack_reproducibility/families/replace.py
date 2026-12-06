"""A published set or selection replaced by its subset, and moved out of the family's listings.

Usage:
    python -m idtrack_reproducibility.families.replace subset --family <f> --organism <o> --source <set> --name <new>
        --strata <pattern>
    python -m idtrack_reproducibility.families.replace subset-selection --family <f> --organism <o> --source <selection>
        --name <new> --strata <pattern>
    python -m idtrack_reproducibility.families.replace move --family <f> --organism <o> --kind set|selection --name <name>
    python -m idtrack_reproducibility.families.replace keep-rows --run <scored folder, relative to the data root>
    python -m idtrack_reproducibility.families.replace move-file --path <file, relative to the data root> --by <command>
        [--note <text>]

A family's sets are every set its folder `queries/<organism>/` holds (`lines.set_names`), and its selections every one
`panels/<organism>/` holds; a set or a selection is never rewritten. When a published set holds lines of strata the
family does not measure, it is replaced:

- `subset` publishes, under a new name, the source set's lines whose stratum matches the pattern (`re.fullmatch`), the
  same lines, byte for byte and in their order (the file is the same for the same lines: its gzip header holds no time
  and no file name). Its manifest is the source's with the new name, count, counts, sha256,
  the next order number and `subset_of` (the source set, its sha256, the pattern; `whole` when every line is kept). A
  revision's subset revises the subsets of the sets the source revised (a set whose subset is published, found by its
  manifest's `subset_of`), and every one of its qids is published in them. A set published after a replaced one that
  revises it is replaced too (whole where it keeps every line), so that the order of the sets holds.
- `subset-selection` does the same for a selection (a Parquet table of qids with their stratum; its counts per stratum
  follow).
- `move` moves a set or a selection with its manifest, whole and unchanged, to `sets_replaced/<organism>/` or
  `panels_replaced/<organism>/` beside `queries/` and `panels/`, where no listing and no published area reads it. It
  refuses where the destination exists, records the move in the family's table `replaced.tsv` (the source, its sha256
  before and after the move, which are equal, and the subset that replaces it, if any), and does nothing when the move
  is recorded and done.

A file of the data root that holds rows of lines no published set holds (the answers asked with a replaced set) is
replaced the same way:

- `keep-rows` reads a scored folder's answer parts (`common.answer_files`) and `explain_*.jsonl.gz`, and keeps the rows
  whose qid one of the sets the folder is judged on publishes (`run.json`'s `sets`: every line of those sets, the lines
  the judge excludes too). A file that holds other rows is moved whole and unchanged to `replaced/<its path>` at the
  data root, outside every area, and its kept rows are written under its own name: the same rows in their order, the
  same schema and compression (a Parquet part), no time and no file name in the gzip header (an explain file).
- `move-file` moves one file whole to `replaced/<its path>`, so that the command named by `--by` writes it again;
  `--note` says how the file written again differs from the one moved where that is not its purpose.

Both refuse a file or a destination reached through a link (a file is moved only where it lies in the data root) and a
destination that exists, record each file in `replaced_files.tsv` of its family's folder (`families/<family>/`; else of
the data root's first folder, e.g. `hunts/`) with its sha256 before and after the move, which are equal, the rows and
kept rows and the kept file's sha256 (`keep-rows`), what replaces it and a note; a file recorded and moved is not done
again.
"""
import argparse
import csv
import datetime
import glob
import gzip
import json
import os
import re
import sys

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.families import common as C
from idtrack_reproducibility.families import lines as L

FOLDER = {"set": ("queries", "sets_replaced"), "selection": ("panels", "panels_replaced")}
RECORD_COLS = ("moved_at", "family", "organism", "kind", "name", "sha256", "moved_to", "sha256_moved", "replaced_by",
               "pattern")
GENERATOR = "idtrack_reproducibility.families.replace"
FILE_COLS = ("moved_at", "path", "kind", "sha256", "moved_to", "sha256_moved", "rows", "rows_kept", "sha256_kept",
             "replaced_by", "note")
MOVED_TOP = "replaced"  # <data root>/replaced/<path>: no area of the manifests names it


def record_path(family):
    return os.path.join(C.family_dir(family), "replaced.tsv")


def read_record(family):
    p = record_path(family)
    if not os.path.exists(p):
        return []
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE))


def _now():
    return datetime.datetime.now().isoformat(timespec="seconds")


def _manifests(d):
    return [json.load(open(os.path.join(d, f))) for f in sorted(os.listdir(d)) if f.endswith(".manifest.json")]


def subset_of(d, source):
    """The name of the set or selection in folder `d` that is the subset of `source`, or None."""
    for m in _manifests(d):
        if (m.get("subset_of") or {}).get("name") == source:
            return m["name"]
    return None


def _qids(path):
    return {r["qid"] for r in L.iter_set(path)}


def subset(family, organism, source, name, pattern):
    """Publish the lines of set `source` whose stratum matches `pattern` as set `name` (module docstring)."""
    d = L.query_dir(family, organism)
    src = L._set_file(d, source)
    if src is None or not src.endswith(".jsonl.gz"):
        raise SystemExit(f"{family}/{organism}/{source}: no published set of lines in JSON (.jsonl.gz)")
    if L._set_file(d, name) or os.path.exists(os.path.join(d, f"{name}.manifest.json")):
        raise SystemExit(f"{family}/{organism}/{name} is published; a published set is never rewritten")
    sman = L.manifest(family, organism, source)
    rx = re.compile(pattern)
    kept, counts, n_in = [], {}, 0
    with gzip.open(src, "rt", encoding="utf-8", newline="") as fh:
        for raw in fh:
            n_in += 1
            st = L.stratum_of(json.loads(raw))
            if rx.fullmatch(st):
                kept.append(raw)
                counts[st] = counts.get(st, 0) + 1
    revises = [subset_of(d, s) or s for s in sman.get("revises") or []]
    if revises:
        held = set().union(*(_qids(L._set_file(d, s)) for s in revises))
        new = [q for q in (json.loads(r)["qid"] for r in kept) if q not in held]
        if new:
            raise SystemExit(f"{name}: a revision holds only published qids; {len(new)} are not in {revises}, e.g. "
                             f"{new[:3]}")
    path = os.path.join(d, f"{name}.jsonl.gz")
    tmp = path + ".tmp"
    # the same lines give the same file: no time and no file name in the gzip header
    with open(tmp, "wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as fo:
        fo.write("".join(kept).encode("utf-8"))
    os.replace(tmp, path)
    os.chmod(path, 0o400)
    seq = max((m["seq"] for m in _manifests(d)), default=0) + 1
    man = dict(sman, name=name, seq=seq, n=len(kept), counts=dict(sorted(counts.items())), sha256=L.sha256(path),
               published=_now(), revises=revises, generator=GENERATOR, generator_sha256=L.sha256(__file__),
               subset_of=dict(name=source, sha256=sman["sha256"], pattern=pattern, whole=len(kept) == n_in))
    json.dump(man, open(os.path.join(d, f"{name}.manifest.json"), "w"), indent=1)
    return man


def subset_selection(family, organism, source, name, pattern):
    """Publish the rows of selection `source` whose stratum matches `pattern` as selection `name`."""
    import pyarrow.parquet as pq
    d = L.panel_dir(family, organism)
    src = os.path.join(d, f"{source}.parquet")
    if not os.path.exists(src):
        raise SystemExit(f"{family}/{organism}/{source}: no published selection")
    if os.path.exists(os.path.join(d, f"{name}.parquet")) or os.path.exists(os.path.join(d, f"{name}.manifest.json")):
        raise SystemExit(f"{family}/{organism}/{name} is published; a published selection is never rewritten")
    sman = json.load(open(os.path.join(d, f"{source}.manifest.json")))
    t = pq.read_table(src)
    rx = re.compile(pattern)
    keep = [bool(rx.fullmatch(s)) for s in t.column("stratum").to_pylist()]
    sub = t.filter(keep)
    path = os.path.join(d, f"{name}.parquet")
    pq.write_table(sub, path + ".tmp")
    os.replace(path + ".tmp", path)
    os.chmod(path, 0o400)
    strata = sub.column("stratum").to_pylist()
    whys = sub.column("why").to_pylist() if "why" in sub.column_names else []
    man = dict(sman, name=name, n=sub.num_rows, sha256=L.sha256(path), published=_now(), generator=GENERATOR,
               generator_sha256=L.sha256(__file__),
               subset_of=dict(name=source, sha256=sman["sha256"], pattern=pattern, whole=sub.num_rows == t.num_rows))
    if "counts" in sman:
        man["counts"] = {s: strata.count(s) for s in sorted(set(strata))}
    if "by_reason" in sman:
        man["by_reason"] = {w: whys.count(w) for w in sorted(set(whys))}
    if "lines_per_stratum" in sman:
        man["lines_per_stratum"] = {s: v for s, v in sman["lines_per_stratum"].items() if rx.fullmatch(s)}
    json.dump(man, open(os.path.join(d, f"{name}.manifest.json"), "w"), indent=1)
    return man


def move(family, organism, kind, name):
    """Move a set or a selection with its manifest out of the listings (module docstring); the record's row."""
    here, there = (os.path.join(C.family_dir(family), f, organism) for f in FOLDER[kind])
    files = [f for f in sorted(os.listdir(here)) if f.split(".")[0] == name] if os.path.isdir(here) else []
    done = [r for r in read_record(family) if (r["organism"], r["kind"], r["name"]) == (organism, kind, name)]
    if not files:
        if done and os.path.exists(os.path.join(C.family_dir(family), done[-1]["moved_to"])):
            return done[-1]  # moved before: nothing to do
        raise SystemExit(f"{family}/{organism}: no {kind} {name} in {here}")
    data = [f for f in files if not f.endswith(".manifest.json")]
    if len(data) != 1 or f"{name}.manifest.json" not in files:
        raise SystemExit(f"{family}/{organism}/{name}: expected one file and its manifest, found {files}")
    if any(os.path.exists(os.path.join(there, f)) for f in files):
        raise SystemExit(f"{family}/{organism}/{name}: the destination {there} holds it already")
    before = L.sha256(os.path.join(here, data[0]))
    man = json.load(open(os.path.join(here, f"{name}.manifest.json")))
    by = subset_of(here, name)
    pattern = json.load(open(os.path.join(here, f"{by}.manifest.json")))["subset_of"]["pattern"] if by else ""
    os.makedirs(there, exist_ok=True)
    for f in files:
        os.rename(os.path.join(here, f), os.path.join(there, f))
    after = L.sha256(os.path.join(there, data[0]))
    if after != before or man.get("sha256") not in (None, before):
        raise SystemExit(f"{family}/{organism}/{name}: sha256 {before} before the move, {after} after")
    row = dict(moved_at=_now(), family=family, organism=organism, kind=kind, name=name, sha256=before,
               moved_to=os.path.relpath(os.path.join(there, data[0]), C.family_dir(family)), sha256_moved=after,
               replaced_by=by or "", pattern=pattern)
    p = record_path(family)
    new = not os.path.exists(p)
    with open(p, "a", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=RECORD_COLS, delimiter="\t", quoting=csv.QUOTE_NONE, lineterminator="\n")
        if new:
            w.writeheader()
        w.writerow(row)
    return row


def top_of(rel):
    """The folder whose record names a replaced file: `families/<family>` for a family's file, else the data root's
    first folder (`hunts`, ...)."""
    parts = rel.split("/")
    return "/".join(parts[:2]) if parts[0] == "families" else parts[0]


def files_record_path(rel):
    return os.path.join(CFG.get().root, top_of(rel), "replaced_files.tsv")


def read_files_record(rel):
    p = files_record_path(rel)
    if not os.path.exists(p):
        return []
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE))


def _inside(rel):
    """(the path relative to the data root, the path) of a file that lies in the data root, reached through no link."""
    root = CFG.get().root
    rel = os.path.normpath(rel)
    if os.path.isabs(rel) or rel.split(os.sep)[0] == "..":
        raise SystemExit(f"{rel}: not a path relative to the data root")
    p = os.path.join(root, rel)
    if os.path.realpath(p) != os.path.join(os.path.realpath(root), rel):
        raise SystemExit(f"{rel}: reached through a link; a file is moved only where it lies in the data root")
    return rel, p


def _done(rel, kind):
    rows = [r for r in read_files_record(rel) if (r["path"], r["kind"]) == (rel, kind)]
    if rows and os.path.exists(os.path.join(CFG.get().root, rows[-1]["moved_to"])):
        return rows[-1]
    return None


def _move_whole(rel):
    """Move one file whole to `replaced/<rel>`: (sha256 before, the destination relative to the data root, after)."""
    rel, src = _inside(rel)
    dst_rel, dst = _inside(os.path.join(MOVED_TOP, rel))
    if os.path.exists(dst):
        raise SystemExit(f"{rel}: the destination {dst_rel} holds it already")
    before = L.sha256(src)
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    os.rename(src, dst)
    after = L.sha256(dst)
    if after != before:
        raise SystemExit(f"{rel}: sha256 {before} before the move, {after} after")
    return before, dst_rel, after


def _record(rel, row):
    p = files_record_path(rel)
    new = not os.path.exists(p)
    with open(p, "a", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=FILE_COLS, delimiter="\t", quoting=csv.QUOTE_NONE, lineterminator="\n")
        if new:
            w.writeheader()
        w.writerow(row)
    return row


def move_file(rel, by, note=""):
    """Move one file whole out of every area, for `by` to write it again (module docstring); the record's row."""
    rel = os.path.normpath(rel)
    done = _done(rel, "file")
    if done:
        return done
    if not by:
        raise SystemExit(f"{rel}: name the command that writes it again (--by)")
    before, dst, after = _move_whole(rel)
    return _record(rel, dict(moved_at=_now(), path=rel, kind="file", sha256=before, moved_to=dst, sha256_moved=after,
                             rows="", rows_kept="", sha256_kept="", replaced_by=by, note=note))


def published_qids(family, organism, sets):
    """Every qid the named sets publish (the lines the judge excludes too)."""
    d = L.query_dir(family, organism)
    out = set()
    for s in sets:
        p = L._set_file(d, s)
        if p is None:
            raise SystemExit(f"{family}/{organism}: the set {s} is not published in {d}")
        out |= _qids(p)
    return out


def _rows(path, keep):
    """(rows, kept rows, the writer of the kept rows to a path) of an answer part or an explain file."""
    if path.endswith(".parquet"):
        import pyarrow as pa
        import pyarrow.compute as pc
        import pyarrow.parquet as pq
        pf = pq.ParquetFile(path)
        comp = pf.metadata.row_group(0).column(0).compression.lower() if pf.metadata.num_row_groups else "none"
        t = pf.read()
        mask = pc.is_in(t.column("qid"), value_set=pa.array(sorted(keep), type=t.schema.field("qid").type))
        sub = t.filter(mask)
        return t.num_rows, sub.num_rows, lambda out: pq.write_table(
            sub, out, compression="none" if comp == "uncompressed" else comp)
    with gzip.open(path, "rt", encoding="utf-8", newline="") as fh:
        raw = list(fh)
    kept = [r for r in raw if json.loads(r)["qid"] in keep]

    def write(out):
        with open(out, "wb") as fo, gzip.GzipFile(filename="", mode="wb", fileobj=fo, mtime=0) as gz:
            gz.write("".join(kept).encode("utf-8"))
    return len(raw), len(kept), write


def keep_rows(run_rel):
    """Cut a scored folder's answer parts and explain files to the rows of its published lines (module docstring);
    the record's rows of the files cut."""
    rel, run = _inside(run_rel)
    info = json.load(open(os.path.join(run, "run.json")))
    sets = list(info["sets"])
    keep = published_qids(info["family"], info["organism"], sets)
    by = "the rows whose qid the folder's sets publish: " + ",".join(sets)
    root = CFG.get().root
    out = []
    for p in C.answer_files(run) + sorted(glob.glob(os.path.join(run, "explain_*.jsonl.gz"))):
        frel = os.path.relpath(p, root)
        if _done(frel, "rows"):
            continue
        n, k, write = _rows(p, keep)
        if k == n:
            continue
        mode = os.stat(p).st_mode & 0o777
        write(p + ".tmp")
        before, dst, after = _move_whole(frel)
        os.replace(p + ".tmp", p)
        os.chmod(p, mode)
        out.append(_record(frel, dict(moved_at=_now(), path=frel, kind="rows", sha256=before, moved_to=dst,
                                      sha256_moved=after, rows=n, rows_kept=k, sha256_kept=L.sha256(p),
                                      replaced_by=by, note="")))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m idtrack_reproducibility.families.replace",
                                 description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for c in ("subset", "subset-selection"):
        p = sub.add_parser(c)
        p.add_argument("--family", required=True)
        p.add_argument("--organism", required=True)
        p.add_argument("--source", required=True)
        p.add_argument("--name", required=True)
        p.add_argument("--strata", required=True, help="the strata kept (a regular expression, matched whole)")
    p = sub.add_parser("move")
    p.add_argument("--family", required=True)
    p.add_argument("--organism", required=True)
    p.add_argument("--kind", choices=sorted(FOLDER), required=True)
    p.add_argument("--name", required=True)
    p = sub.add_parser("keep-rows")
    p.add_argument("--run", required=True, help="the scored folder, relative to the data root")
    p = sub.add_parser("move-file")
    p.add_argument("--path", required=True, help="the file, relative to the data root")
    p.add_argument("--by", required=True, help="the command that writes it again")
    p.add_argument("--note", default="", help="how the file written again differs, where that is not its purpose")
    a = ap.parse_args(argv)
    if a.cmd == "keep-rows":
        out = keep_rows(a.run)
    elif a.cmd == "move-file":
        out = move_file(a.path, a.by, a.note)
    elif a.cmd == "move":
        out = move(a.family, a.organism, a.kind, a.name)
    else:
        f = subset if a.cmd == "subset" else subset_selection
        m = f(a.family, a.organism, a.source, a.name, a.strata)
        out = {k: m[k] for k in ("name", "n", "sha256", "subset_of")}
    json.dump(out, sys.stdout)
    sys.stdout.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
