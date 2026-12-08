"""`idtrack-repro experiments misses`: what the steps that fetch would still ask the network, found by running them
with the network closed in a scratch root.

The command makes a scratch root: for every location the selected steps read (the truth, the cache, the locations of the
steps' declared `reads`, and of the experiments location the folders of the selected experiments and of the experiments
their `reads` name), a link farm of the configured one (real folders, every file a symbolic link to its source), with
the files a store appends to (`COPIED`, folder listings) copied as real files with their times; the paths of `--without`
are left out. IDTrack's graphs folder (`[experiments] graphs`, which may lie outside the data root) is farmed as
`graphs/` and `IDTRACK_REPRO_EXPERIMENT_GRAPHS` points at it during the pass, so that a graph step writes its record
into the scratch root; every variable the pass sets is restored after it. Then every selected unit that fetches
(`fetches=True`) and is not current runs its own command in the spine's order (with its `force` argument where the spine
would add it), under the network guard (`idtrack_reproducibility.netguard`): each request is recorded and refused, waits
end at once, and a write through a link is refused, so the configured stores are only read. A unit meets its declared
outputs as a run on the configured root would: one that lies in its experiment's store (`<experiments>/<name>/raw/`) is
a stored file, which a fetch reads and never writes, and stays a link; any other that is a link is replaced by a copy of
its file (a linked folder is removed) first, so that the unit resumes from it, appends to it or writes it anew in the
scratch root, never through the link.

One row per unit: `current` (the spine would not run it), `complete` (it ran and asked nothing), `asks` (with the
requests it reached), `writes through a link`, or `failed` (it stopped without a request: an input it lacks; its
log is in the scratch root). A step stops at its first refused request or goes on with what failed, so `asks` lists
what the step reached, not every request it would make; the decision "start only when nothing is asked" needs only
the first. A unit's requests can depend on what the units it waits for made (paralogue batches from the controls,
batches from a census): the row names the units it waits for that are not current, whose outputs the run would
make again; the listing is final where that column is empty, which holds on a root where every unit before it is
current. `--without` shows that no step reads a kept file (an answer kept under its own name and no longer read):
with it left out, a unit that would read it asks or fails. Exit 0 when every unit is current or complete; then the
scratch root is removed (its one path); otherwise it is kept for its logs and its path printed.

What the guard sees: a write of the step's own Python process through `open`, `io.open` or `os.open` at a path that is
a link. It does not see a write by a program the step starts (a child Python, R, an aligner), a write by other calls
(`os.replace`, a library writing by its own code, as h5py or pyarrow do), nor IDTrack's own writes by such roads when
it fetches, builds or loads a graph. In the farm these land in the scratch root's own folders, but one at a path
outside the farm is not stopped. That the configured stores are as they were after the pass is shown by their own
checks: `idtrack-repro experiments fetch --compare` (each experiment's store against its committed manifest) and
`idtrack-repro check --data` (the truth and the families' data against their manifests, every file hashed).
"""
from __future__ import annotations

import fnmatch
import os
import shutil
import subprocess
import tempfile
import time

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments import spine as S
from idtrack_reproducibility.netguard import RECORD as GUARD_RECORD

COPIED = ("index.jsonl", "headers.jsonl", "index.parquet", "INDEX.tsv", "index.tsv", "passes.jsonl", "SOURCES.tsv")
ALWAYS = ("experiments", "truth", "cache")  # the locations every experiment step may read besides its `reads`
COLUMNS = ["unit", "verdict", "requests", "first", "waits", "log"]


def copied(name):
    return name in COPIED or ".listing" in name


def copy_kept(source, dest):
    """A real copy of a stored file with the original's access and modification times: a file a store holds without
    a row of its own is dated by its modification time (`sources`, `rawfile.found`), so a copy dated today would date
    it anew. Its permissions are the scratch root's, so that a step can append to it."""
    shutil.copyfile(source, dest)
    st = os.stat(source)
    os.utime(dest, ns=(st.st_atime_ns, st.st_mtime_ns))


def farm(src, dst, without=(), prefix=""):
    """A link farm of `src` at `dst` (module docstring); `without`: patterns of `<prefix>/<path>` left out. Returns
    (links, copies, left out)."""
    n = [0, 0, 0]
    seen = set()
    for dirpath, dirnames, filenames in os.walk(src, followlinks=True):
        real = os.path.realpath(dirpath)
        if real in seen:  # a folder reached twice through links
            dirnames[:] = []
            continue
        seen.add(real)
        rel = os.path.relpath(dirpath, src)
        out = os.path.normpath(os.path.join(dst, rel))
        os.makedirs(out, exist_ok=True)
        for f in filenames:
            name = os.path.normpath(os.path.join(prefix, rel, f))
            if any(fnmatch.fnmatch(name, w) for w in without):
                n[2] += 1
                continue
            source = os.path.realpath(os.path.join(dirpath, f))
            if copied(f):
                copy_kept(source, os.path.join(out, f))
                n[1] += 1
            else:
                os.symlink(source, os.path.join(out, f))
                n[0] += 1
    return tuple(n)


def locations_read(sel):
    locs = set(ALWAYS)
    for u in sel.values():
        for r in u.step.reads:
            loc = r.partition("/")[0]
            if loc in CFG.LOCATIONS:
                locs.add(loc)
    return sorted(locs)


def experiments_read(sel):
    """The experiments' folders the units read: their own, and those their declared `reads` name."""
    names = {u.experiment for u in sel.values()}
    for u in sel.values():
        for r in u.step.reads:
            loc, _, rest = r.partition("/")
            if loc == "experiments" and rest:
                names.add(rest.split("/")[0])
    return sorted(names)


GRAPHS = "graphs"  # the farm of IDTrack's graphs folder in the scratch root (`IDTRACK_REPRO_EXPERIMENT_GRAPHS`)
REDIRECTED = ["IDTRACK_REPRO_DATA_ROOT", "IDTRACK_REPRO_EXPERIMENT_GRAPHS"] + \
    [f"IDTRACK_REPRO_{x.upper()}" for x in CFG.LOCATIONS]  # the variables the pass sets, restored after it


def make_root(sel, scratch, without=(), log=print):
    """Farm the locations the units read into `scratch` (of the experiments location, the folders of
    `experiments_read`) and IDTrack's graphs folder (`spine.graphs_folder`, taken before anything is redirected: it may
    lie outside the data root), and point the configuration at them (environment)."""
    cfg = CFG.get()
    graphs = S.graphs_folder()
    sources = {loc: getattr(cfg, loc) for loc in CFG.LOCATIONS}
    for loc in locations_read(sel):
        parts = [(sources[loc], os.path.join(scratch, loc), loc)]
        if loc == "experiments":
            parts = [(os.path.join(sources[loc], n), os.path.join(scratch, loc, n), f"{loc}/{n}")
                     for n in experiments_read(sel)]
        for src, dst, prefix in parts:
            if os.path.isdir(src):
                links, copies, left = farm(src, dst, without, prefix=prefix)
                log(f"# {prefix}: {links} links, {copies} copied, {left} left out")
    if os.path.isdir(graphs):
        links, copies, left = farm(graphs, os.path.join(scratch, GRAPHS), without, prefix=GRAPHS)
        log(f"# {GRAPHS} ({graphs}): {links} links, {copies} copied, {left} left out")
    os.makedirs(os.path.join(scratch, GRAPHS), exist_ok=True)
    os.environ["IDTRACK_REPRO_EXPERIMENT_GRAPHS"] = os.path.join(scratch, GRAPHS)
    os.environ["IDTRACK_REPRO_DATA_ROOT"] = scratch
    for loc in CFG.LOCATIONS:
        os.makedirs(os.path.join(scratch, loc), exist_ok=True)
        os.environ[f"IDTRACK_REPRO_{loc.upper()}"] = os.path.join(scratch, loc)
    CFG.reset()


def run_guarded(unit, us, scratch, memo):
    """One unit's row (COLUMNS)."""
    st, _ = S.status(unit, us, memo)
    row = dict(unit=unit.id, verdict="current", requests=0, first="", waits="", log="")
    row["waits"] = ",".join(d for d in unit.after if S.status(us[d], us, memo)[0] != "current")
    if st == "current":
        return row
    logs = os.path.join(scratch, "misses_logs")
    os.makedirs(logs, exist_ok=True)
    row["log"] = os.path.join(logs, unit.id.replace(":", "__") + ".log")
    try:
        S.check_reads(unit)
        S.check_made_by_run(unit)
    except SystemExit as e:
        row.update(verdict="failed", first=str(e))
        return row
    store = os.path.join(S.exp_root(unit.experiment), "raw") + os.sep
    for w in unit.step.writes:  # as the configured root holds them (module docstring), never written through a link
        for p in S.outputs(unit).get(w, []):
            if os.path.islink(p) and not p.startswith(store):
                source = os.path.realpath(p)
                os.remove(p)
                if os.path.isfile(source):
                    copy_kept(source, p)
    for p in (p for w in unit.step.writes for p in S.out_paths(unit, w)):
        d = os.path.dirname(p.split("*")[0]) if "*" in p else os.path.dirname(p)
        if d.startswith(S.experiments_root()):
            os.makedirs(d, exist_ok=True)
    cmd = S.command(unit)
    cmd = cmd[:2] + ["idtrack_reproducibility.netguard"] + cmd[2:]
    if unit.step.force and st in ("stale", "unstamped", "incomplete"):
        cmd.append(unit.step.force)
    record = os.path.join(logs, unit.id.replace(":", "__") + ".misses.tsv")
    env = dict(S.step_env(unit), **{GUARD_RECORD: record})  # the run's environment and the guard's record
    os.makedirs(S.exp_root(unit.experiment), exist_ok=True)
    with open(row["log"], "w") as fh:
        r = subprocess.run(cmd, env=env, stdout=fh, stderr=subprocess.STDOUT)
    rows = []
    if os.path.exists(record):
        with open(record) as fh:
            rows = [x.rstrip("\n").split("\t") for x in fh if x.strip()]
    asked = [x for x in rows if x[0] in ("request", "connect")]
    through = [x for x in rows if x[0] == "write"]
    if through:
        row.update(verdict="writes through a link", requests=len(asked), first=through[0][1])
    elif asked:
        row.update(verdict="asks", requests=len(asked), first=asked[0][1])
    elif r.returncode:
        row.update(verdict="failed", first=f"exit {r.returncode}")
    else:
        row.update(verdict="complete")
    return row


def cmd_misses(targets, scratch=None, without=(), out=print):
    sel = S.select(targets)
    fetching = [i for i, u in sel.items() if u.step.fetches]
    if not fetching:
        raise SystemExit(f"no step that fetches among {' '.join(targets) or 'the experiments'}")
    if scratch:
        os.makedirs(scratch, exist_ok=True)
    root = tempfile.mkdtemp(prefix="idtrack_repro_misses_", dir=scratch)
    out(f"# scratch root {root}")
    t0 = time.monotonic()
    saved = {k: os.environ.get(k) for k in REDIRECTED}
    rows = []
    try:
        make_root(sel, root, without, log=out)
        us = S.select(targets)
        memo = {}
        out("\t".join(COLUMNS))
        for i in fetching:
            row = run_guarded(us[i], us, root, memo)
            memo.clear()
            rows.append(row)
            out("\t".join(str(row[c]) for c in COLUMNS))
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
        CFG.reset()
    bad = [r for r in rows if r["verdict"] not in ("current", "complete")]
    waits = [r for r in rows if r["waits"]]
    out(f"# {len(rows)} units that fetch: {sum(r['verdict'] == 'complete' for r in rows)} complete, "
        f"{sum(r['verdict'] == 'current' for r in rows)} current, {len(bad)} ask or fail; "
        f"{len(waits)} checked against outputs of units that are not current (column waits); "
        f"{time.monotonic() - t0:.0f} s")
    if bad:
        out(f"# the scratch root is kept for its logs: {root}")
        return 1
    shutil.rmtree(root)
    out(f"# removed {root}")
    return 0


