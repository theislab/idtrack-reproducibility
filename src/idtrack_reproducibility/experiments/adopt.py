"""`idtrack-repro experiments adopt --from <a stamped run>`: a stamped run's stamps written into the configured
experiments location (the store) for the units whose outputs the store already holds, so that a store made before the
spine is current without computing it again (docs/reproduce.md, "Adopting a stamped run").

    idtrack-repro experiments adopt --from <experiments location of a run> [<target> ...] [--dry-run] [--take-derived]

For each unit (in the order of the plan) it reads the run's stamp (`<run>/<experiment>/.stamps/<unit>.json`) and
decides:

- `adopted`: the run's stamp is the one the present code and configuration compute (`spine.stamp_of`), every output
  the run recorded is in the store and equal to the run's by content (a compressed file by its decompressed bytes, so
  that two compressions of one table are equal; a folder, a store's area of fetched files, by being there: its files
  are the committed manifest's, which `experiments fetch --compare` checks), the store's files of a declared pattern
  (`*`) are the run's, and every unit it waits for is current or adopted in the store. The stamp is written into the
  store with the sizes of the store's own files and when the run made the unit (`adopted`: the run's `made`, and the
  time of the adoption; no folder of the run is recorded).
- `differs`: the stamp's parts differ (which ones: `code`, `args`, `sources`, `label`, a unit it waits for), or an
  output differs (which files: `content`, `absent in the store`, `extra in the store`), or a unit it waits for is not
  current. Nothing is written for it, unless `--take-derived` is given: then, where the stamp's parts match and only
  outputs differ, the run's outputs are copied into the store over the store's (never a file under `raw/`, the
  fetched files, which are never written) and the stamp is written; the whole unit is decided first, so a unit that
  cannot be taken is left as it was.
- `absent`: the run holds no stamp of the unit.

A unit already current in the store is left as it is (`current`). With `--dry-run` it only prints, per unit, its class
and what differs, and the counts; nothing is written. A stamp is never written without a run that made the
outputs: the command refuses to start without `--from`, refuses a folder that holds no stamp, and refuses a run that
belongs to an exercise of the fold (`exercise_marks`: its marker or its list of what it made, in the folder given,
around it or beside the run's experiments), whose halves are not those of the fold as drawn.
"""
from __future__ import annotations

import bz2
import datetime
import glob
import gzip
import json
import lzma
import os
import shutil

from idtrack_reproducibility.experiments import spine as S

OPENERS = {".gz": gzip.open, ".bgz": gzip.open, ".bz2": bz2.open, ".xz": lzma.open}
RAW = "raw"  # the store's area of fetched files in every experiment's folder: never written by adopt


def run_root(path):
    """The experiments location of a run: the folder given, or its `experiments/` where it is a data root."""
    path = os.path.abspath(os.path.expanduser(path))
    sub = os.path.join(path, "experiments")
    if os.path.isdir(sub) and not glob.glob(os.path.join(path, "*", ".stamps")):
        return sub
    return path


def exercise_marks(source, run):
    """The files that mark an exercise's data root (`fold.MARKER`, the list `exercise.MANIFEST`) in the folder given,
    in the folder around it, and beside the run's experiments location."""
    from idtrack_reproducibility.experiments import exercise as EX
    from idtrack_reproducibility.experiments import fold as FO
    source = os.path.abspath(os.path.expanduser(source))
    folders = sorted({source, os.path.dirname(source), os.path.dirname(run)})
    return [p for d in folders for p in (os.path.join(d, FO.MARKER), os.path.join(d, EX.MANIFEST))
            if os.path.exists(p)]


def same_content(a, b):
    """Whether two files hold the same content: a compressed file by its decompressed bytes, any other by its bytes."""
    if os.path.isdir(a) or os.path.isdir(b):
        return os.path.isdir(a) and os.path.isdir(b)
    opener = OPENERS.get(os.path.splitext(a)[1])
    if opener is None and os.path.getsize(a) != os.path.getsize(b):
        return False
    op = opener or open
    try:
        with op(a, "rb") as fa, op(b, "rb") as fb:
            while True:
                x, y = fa.read(1 << 20), fb.read(1 << 20)
                if x != y:
                    return False
                if not x:
                    return True
    except (OSError, EOFError, lzma.LZMAError):  # a file that is not what its suffix says: compared by its bytes
        if opener is None:
            raise
        return S.sha256_file(a) == S.sha256_file(b)


def _in_raw(rel):
    parts = rel.split(os.sep)
    return len(parts) > 1 and parts[1] == RAW


def _graph(unit):
    """Whether a unit writes IDTrack's graphs, which lie in the configured graphs folder of each store, wherever that
    is (inside the experiments location or not)."""
    return unit.experiment == "idtrack"


def _store_path(rel, run, unit):
    """(the store's file, the run's file) of an output the run recorded: `rel` is relative to the run's experiments
    location or absolute; a graph is found by its name in the store's graphs folder."""
    theirs = rel if os.path.isabs(rel) else os.path.join(run, rel)
    if _graph(unit):
        return os.path.join(S.graphs_folder(), os.path.basename(rel)), theirs
    return os.path.join(S.experiments_root(), rel), theirs


def _declared_files(unit):
    """The store's files of the unit's declared outputs, relative to the experiments location (or absolute)."""
    out = set()
    root = S.experiments_root()
    for ps in S.outputs(unit).values():
        for p in ps:
            out.add(os.path.relpath(p, root) if p.startswith(root + os.sep) else p)
    return out


def judge(unit, us, run, settled, memo):
    """(class, [what differs], the run's stamp record or None) of one unit (module docstring)."""
    p = os.path.join(run, unit.experiment, ".stamps", unit.id.replace(":", "__") + ".json")
    if not os.path.exists(p):
        return "absent", ["no stamp in the run"], None
    with open(p) as fh:
        rec = json.load(fh)
    why = []
    now = S.stamp_parts(unit, us, memo)
    if rec.get("stamp") != S.stamp_of(unit, us, memo):
        parts = [k for k in now if json.dumps(now[k], sort_keys=True) != json.dumps(rec.get("parts", {}).get(k),
                                                                                    sort_keys=True)]
        why.append("stamp: " + ", ".join(parts or ["stamp"]))
    recorded = rec.get("outputs", {})
    for rel in sorted(recorded):
        mine, theirs = _store_path(rel, run, unit)
        if not os.path.exists(theirs):
            why.append(f"{rel}: gone from the run")
        elif not os.path.exists(mine):
            why.append(f"{rel}: absent in the store")
        elif not same_content(theirs, mine):
            why.append(f"{rel}: content")
    key = (lambda r: os.path.basename(r)) if _graph(unit) else (lambda r: r)
    names = {key(r) for r in recorded}
    for rel in sorted(_declared_files(unit)):
        if key(rel) not in names:
            why.append(f"{rel}: extra in the store")
    waits = [d for d in unit.after if d in us and d not in settled]
    if waits:
        why.append("waits for " + ", ".join(waits) + " (not current in the store)")
    return ("adopted" if not why else "differs"), why, rec


def _write(unit, rec, run):
    """The run's stamp written into the store, with the sizes of the store's own files."""
    files = {}
    for rel in rec.get("outputs", {}):
        mine, _ = _store_path(rel, run, unit)
        key = os.path.relpath(mine, S.experiments_root()) if mine.startswith(S.experiments_root() + os.sep) else mine
        files[key] = None if os.path.isdir(mine) else os.path.getsize(mine)
    # the run is named by its own record (when its unit was made), never by a folder of the machine that held it: a
    # stamp lies in the experiment's folder, which can be deposited with the store
    out = dict(unit=rec["unit"], stamp=rec["stamp"], parts=rec["parts"], outputs=files, seconds=rec.get("seconds"),
               made=rec.get("made"), **({S.PEAK: rec[S.PEAK]} if S.PEAK in rec else {}),
               adopted=dict(made=rec.get("made"),
                            at=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")))
    p = S.stamp_path(unit)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p + ".tmp", "w") as fh:
        json.dump(out, fh, indent=1, sort_keys=True)
    os.replace(p + ".tmp", p)


def _take(unit, rec, run, why):
    """Copy the run's outputs over the store's where the stamp matches and only outputs differ; False, with nothing
    copied, where it cannot: the stamp differs, a unit it waits for is not current, a file is gone from the run, the
    store holds a file the run did not make (it is not removed), or an output is a folder, a graph or a file of the
    store of fetched files. The whole unit is decided before any file is copied."""
    if any(w.startswith("stamp:") or w.startswith("waits for") or w.endswith("gone from the run")
           or w.endswith("extra in the store") for w in why):
        return False
    rels = [w.rsplit(": ", 1)[0] for w in why]
    if any(_in_raw(r) or os.path.isabs(r) or (unit is not None and _graph(unit)) for r in rels):
        return False
    pairs = [_store_path(rel, run, unit) for rel in rels]
    if any(os.path.isdir(theirs) for _, theirs in pairs):
        return False
    for mine, theirs in pairs:
        os.makedirs(os.path.dirname(mine), exist_ok=True)
        shutil.copyfile(theirs, mine + ".adopting")
        os.replace(mine + ".adopting", mine)
    return True


def cmd_adopt(targets, source, dry=False, take_derived=False, out=print):
    if not source:
        raise SystemExit("adopt needs --from <the experiments location of a stamped run>: a stamp is written only for "
                         "outputs a run made and recorded")
    run = run_root(source)
    marks = exercise_marks(source, run)
    if marks:
        raise SystemExit(f"--from {source}: {marks[0]} marks a data root made for an exercise of the fold, whose "
                         "outputs are never adopted")
    if os.path.realpath(run) == os.path.realpath(S.experiments_root()):
        raise SystemExit(f"--from {run} is the configured experiments location itself")
    if not glob.glob(os.path.join(run, "*", ".stamps", "*.json")):
        raise SystemExit(f"{run} holds no stamp (<experiment>/.stamps/<unit>.json): no run to adopt from")
    sel = S.select(targets)
    us = sel
    memo, settled, counts = {}, set(), {}
    for i, u in sel.items():
        if S.status(u, us, memo)[0] == "current":
            settled.add(i)
            counts["current"] = counts.get("current", 0) + 1
            out(f"{i}\tcurrent")
            continue
        cls, why, rec = judge(u, us, run, settled, memo)
        if cls == "adopted" and not dry:
            _write(u, rec, run)
        elif cls == "differs" and take_derived and not dry and _take(u, rec, run, why):
            _write(u, rec, run)
            cls, why = "taken", why
        if cls in ("adopted", "taken"):
            settled.add(i)
        counts[cls] = counts.get(cls, 0) + 1
        out(f"{i}\t{cls}" + ("\t" + "; ".join(why) if why and cls != "adopted" else ""))
    order = ("current", "adopted", "taken", "differs", "absent")
    out("# " + ", ".join(f"{counts.get(k, 0)} {k}" for k in order if k in counts or k != "taken")
        + f" of {len(sel)} units" + (" (dry run: nothing written)" if dry else ""))
    return 0
