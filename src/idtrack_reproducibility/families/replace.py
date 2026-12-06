"""A published set or selection replaced by its subset, and moved out of the family's listings.

Usage:
    python -m idtrack_reproducibility.families.replace subset --family <f> --organism <o> --source <set> --name <new>
        --strata <pattern>
    python -m idtrack_reproducibility.families.replace subset-selection --family <f> --organism <o> --source <selection>
        --name <new> --strata <pattern>
    python -m idtrack_reproducibility.families.replace move --family <f> --organism <o> --kind set|selection --name <name>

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
"""
import argparse
import csv
import datetime
import gzip
import json
import os
import re
import sys

from idtrack_reproducibility.families import common as C
from idtrack_reproducibility.families import lines as L

FOLDER = {"set": ("queries", "sets_replaced"), "selection": ("panels", "panels_replaced")}
RECORD_COLS = ("moved_at", "family", "organism", "kind", "name", "sha256", "moved_to", "sha256_moved", "replaced_by",
               "pattern")
GENERATOR = "idtrack_reproducibility.families.replace"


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
    a = ap.parse_args(argv)
    if a.cmd == "move":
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
