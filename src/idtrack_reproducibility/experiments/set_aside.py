"""`idtrack-repro experiments set-aside`: an experiments location brought to what a run starts from, the fetched state.

    idtrack-repro experiments set-aside [--only <experiment> ...] [--without <experiment> ...]
    idtrack-repro experiments set-aside --move <real path of the data root> [--only ...] [--without ...]
    idtrack-repro experiments set-aside --restore <folder> --move <real path of the data root>

A run starts from the fetched state: the stores and the records of the steps that fetch, which fix what was asked and
what was refused (docs/reproduce.md, "A run starts from the fetched state"). What stays, each by a rule the plan
states:

- `store`: the store `raw/` of every folder of the experiments location, whether the plan knows the folder or not;
- `fetch`: what a unit whose step fetches (`Step.fetches`) declares as its outputs outside the store, unless the step
  declares that it makes them again from the store alone (`Step.from_store`, shown by a pass with the network closed
  on the stores alone: then they go with the other outputs); a file there that a declared output of a unit that
  fetches nothing also matches mixes fetched state and derived output, and the command refuses;
- `read`: what a unit declares in `reads` (`experiments/<experiment>/<path>`) and no unit's declared output can match,
  kept whole (a stored run of an earlier version, a table of an earlier run that a step judges against);
- `kept`: the records fixed once that a step declares in `kept` (`spine.Step`): a fetching step's records that it
  writes or reads back without declaring them as outputs, a drawn sample;
- `graphs`: IDTrack's graphs folder where it lies in the experiments location (its own step checks every file);
- `fetched`: a top-level entry of an experiment's folder that holds an index of fetched files (`.listing`,
  `INDEX.tsv`, `index.jsonl`, `headers.jsonl`, `passes.jsonl`, `SOURCES.tsv`) which no unit declares as its output:
  fetched data outside a store, kept whole and untouched (putting it into the store is a separate act); where a
  declared output can lie in such an entry too, fetched and derived are mixed, and the command refuses.

Everything else of an experiment's folder goes, whole: outputs of earlier runs, labels and targets, pilots, logs, stamps
(`.stamps`), temporary files. A folder of the experiments location that is no experiment of the plan is listed and left
whole unless `--only` names it. The first line is the real path of the data root the command acts on. Without `--move`
it lists, per experiment, what stays (by which rule, with its files and bytes) and what goes (entries, files, bytes, the
oldest and newest day of a file), says apart each declared read that a unit writes (it goes with the outputs), and ends
with one line per rule. With `--move <real path of the data root>` (the path must be the configured root's real path:
the root is named by the one who runs it) it moves each entry that goes by one rename (`os.rename`, never a copy; an
entry that holds a path that stays is entered and its other entries renamed one level down) into `<data>/earlier/<UTC
date and time>/experiments/<experiment>/...`, writing there `set_aside.tsv` (from, to, files, bytes, the oldest and
newest day, the parent folder's modification time, the entry's own): each row is written and synced to disk before its
rename, so a move that stops loses no rename from the table, and a last row whose `to` is absent while its `from` is
there is a rename not made (a later `--move` says so; `--restore` skips it). It ends by listing again: what would still
go and the units by status word. After each rename the entry gets its own time back (on a networked file system a folder
renamed into another parent takes the rename's time). `--restore <that folder>` renames every row back, in reverse
order, and puts each entry's own time and the parents' times back.

It refuses, before any rename: where a job of the plan is queued or running; where the target folder exists; where
the experiments location or the target does not lie under the data root's real path, or on another file system;
where an experiment's folder is a symbolic link or its real path lies outside the experiments location (it is named,
and listed as not this root's; `--only`/`--without` leave it out); where an entry that would go holds an index of
fetched files that no unit declares as its output, or fetched and derived files are mixed in a top-level entry;
and, in `--restore`, where a path to put back exists or a path to take is gone. It never follows a link while
walking: a link is an entry of its own, renamed as a link, its target untouched. It deletes nothing.
"""
import collections
import datetime
import fnmatch
import os

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments import spine as S

STORE = "raw"
FETCH_INDEXES = (".listing", "INDEX.tsv", "index.jsonl", "headers.jsonl", "passes.jsonl", "SOURCES.tsv")
TABLE = "set_aside.tsv"
COLUMNS = ["from", "to", "files", "bytes", "oldest", "newest", "parent_mtime_ns", "mtime_ns"]
RULES = ("store", "fetch", "kept", "read", "graphs", "fetched")


class Refused(SystemExit):
    pass


def _real(p):
    return os.path.realpath(p)


def _under(path, folder):
    return path == folder or path.startswith(folder.rstrip(os.sep) + os.sep)


def _parts(p):
    return [x for x in p.split(os.sep) if x]


def _prefix_match(pattern, path):
    """Whether a path matching `pattern` (wildcards per component) can lie at or under `path`, or `path` under it."""
    a, b = _parts(pattern), _parts(path)
    return all(fnmatch.fnmatchcase(y, x) for x, y in zip(a, b))


def data_root():
    return _real(CFG.get().root)


def _outputs(us):
    """Every declared output of the plan as an absolute pattern."""
    return [p for u in us.values() for w in u.step.writes for p in S.out_paths(u, w)]


def written_reads(us=None, outs=None):
    """{absolute path: [unit ids]} of the reads of the experiments location that a unit's declared output can match:
    outputs of a run, which go with the run's other outputs."""
    us = us or S.units()
    outs = outs if outs is not None else _outputs(us)
    root = os.path.abspath(S.experiments_root())
    out = collections.defaultdict(list)
    for u in us.values():
        for r in u.step.reads:
            loc, _, rest = r.partition("/")
            if loc == "experiments":
                p = os.path.normpath(os.path.join(root, S.fill(rest, u)))
                in_store = _parts(os.path.relpath(p, root))[1:2] == [STORE]
                if not in_store and any(_prefix_match(o, p) for o in outs):
                    out[p].append(u.id)
    return dict(out)


def stays(us=None):
    """{absolute path or pattern: (rule, why)} of what stays in the experiments location."""
    us = us or S.units()
    outs = _outputs(us)
    root = os.path.abspath(S.experiments_root())
    out = {}
    for u in us.values():
        for r in u.step.reads:
            loc, _, rest = r.partition("/")
            if loc != "experiments":
                continue
            p = os.path.normpath(os.path.join(root, S.fill(rest, u)))
            if not any(_prefix_match(o, p) for o in outs):
                rule, why = out.get(p, ("read", ""))
                out[p] = (rule, ", ".join(filter(None, [why, u.id])))
        for k in u.step.kept:
            p = os.path.normpath(os.path.join(S.exp_root(u.experiment), S.fill(k, u)))
            rule, why = out.get(p, ("kept", ""))
            out[p] = (rule, ", ".join(filter(None, [why, u.id])))
        if u.step.fetches and not u.step.from_store:  # a fetching step's records the store alone cannot make again
            for w in u.step.writes:
                for p in S.out_paths(u, w):
                    p = os.path.normpath(p)
                    if _under(p, root) and _parts(os.path.relpath(p, root))[1:2] != [STORE]:
                        rule, why = out.get(p, ("fetch", ""))
                        out[p] = (rule, ", ".join(filter(None, [why, u.id])))
    g = os.path.abspath(S.graphs_folder())
    if _under(g, root):
        out[g] = ("graphs", "IDTrack's graphs, checked by their own step")
    return out


def _stay_of(path, keep):
    """(the rule that keeps `path` whole, the units it is kept for), or None."""
    for k, (rule, why) in keep.items():
        if fnmatch.fnmatchcase(path, k) or any(_under(path, x) for x in [k] if "*" not in k):
            return rule, why
    return None


def _derived(us):
    """{experiment: [(absolute pattern, unit id)]} of the declared outputs of the units whose step fetches nothing."""
    out = collections.defaultdict(list)
    for i, u in us.items():
        if not u.step.fetches:
            for w in u.step.writes:
                for p in S.out_paths(u, w):
                    out[u.experiment].append((p, i))
    return out


def _holds_kept(path, keep):
    return any(_prefix_match(k, path) and len(_parts(k)) > len(_parts(path)) for k in keep)


def _walk(path):
    """(files, bytes, oldest, newest, [paths of the files]) of an entry, links counted as entries, never followed."""
    st = os.lstat(path)
    if not os.path.isdir(path) or os.path.islink(path):
        return 1, st.st_size, st.st_mtime, st.st_mtime, [path]
    n, b, lo, hi, names = 0, 0, None, None, []
    for dp, dns, fns in os.walk(path, followlinks=False):
        for f in fns + [d for d in dns if os.path.islink(os.path.join(dp, d))]:
            q = os.path.join(dp, f)
            s = os.lstat(q)
            n, b = n + 1, b + s.st_size
            lo = s.st_mtime if lo is None else min(lo, s.st_mtime)
            hi = s.st_mtime if hi is None else max(hi, s.st_mtime)
            names.append(q)
    return n, b, lo, hi, names


def _day(t):
    return datetime.datetime.fromtimestamp(t).strftime("%Y-%m-%d") if t is not None else ""


def _indexes(files, outs):
    """The indexes of fetched files among `files` that no declared output can match."""
    return [f for f in files if (os.path.basename(f) in FETCH_INDEXES or f.endswith(".listing"))
            and not any(fnmatch.fnmatchcase(f, o) for o in outs)]


def plan(only=(), without=(), us=None):
    """(experiments, {experiment: [(path, rule)] that stay}, [moves (path, files, bytes, oldest, newest, [files])],
    [refused experiments (name, real path)], [problems], [folders not of the plan])."""
    us = us or S.units()
    keep = stays(us)
    outs = _outputs(us)
    derived = _derived(us)
    of_plan = {u.experiment for u in us.values()}
    root = os.path.abspath(S.experiments_root())
    real_root, data = _real(root), data_root()
    if not _under(real_root, data):
        raise Refused(f"the experiments location {real_root} does not lie under the data root {data}")
    names = sorted(os.listdir(root)) if os.path.isdir(root) else []
    names = [n for n in names if (not only or n in only) and n not in without]
    staying, moves, refused, problems, other = collections.defaultdict(list), [], [], [], []

    def visit(path, exp, top):
        if top and os.path.basename(path) == STORE:  # the store of every folder, known to the plan or not
            staying[exp].append((path, "store", ""))
            return
        got = _stay_of(path, keep) or (_stay_of(_real(path), keep) if not os.path.islink(path) else None)
        if got:
            rule, why = got
            if rule in ("fetch", "kept"):  # the fetched state may hold no file another unit's derived output names
                own = set(why.split(", "))
                for f in _walk(path)[4]:
                    mixed = next((i for o, i in derived.get(exp, ()) if i not in own and fnmatch.fnmatchcase(f, o)),
                                 None)
                    if mixed:
                        problems.append(f"{f}: kept by {rule} ({why}) and an output of {mixed}, a unit that fetches "
                                        "nothing: fetched state and derived output are mixed in one path")
            staying[exp].append((path, rule, why))
            return
        walked = _walk(path)
        found = _indexes(walked[4], outs)
        if top and found:  # fetched data outside a store: stays whole, unless outputs can lie in it too
            mixed = [o for o in outs if _prefix_match(o, path) and len(_parts(o)) > len(_parts(path))]
            if mixed:
                problems.append(f"{path}: holds an index of fetched files ({os.path.relpath(found[0], path)}) and "
                                f"declared outputs can lie in it ({mixed[0]}): fetched and derived are mixed")
            else:
                staying[exp].append((path, "fetched", ""))
            return
        if os.path.isdir(path) and not os.path.islink(path) and _holds_kept(path, keep):
            for c in sorted(os.listdir(path)):
                visit(os.path.join(path, c), exp, False)
            return
        problems.extend(f"{f}: an index of fetched files outside a store, declared by no unit as its output"
                        for f in found)
        moves.append((path,) + walked)

    for n in names:
        p = os.path.join(root, n)
        if os.path.islink(p) or not _under(_real(p), real_root):
            refused.append((n, _real(p)))
            continue
        if n not in of_plan and n not in only:
            other.append(n)
            continue
        if os.path.isdir(p):
            for c in sorted(os.listdir(p)):
                visit(os.path.join(p, c), n, True)
        else:
            visit(p, n, False)
    return names, dict(staying), moves, refused, problems, other


def _counted(path):
    """(files, bytes) under a path that stays (a store is not walked: its own manifests count it)."""
    if not os.path.lexists(path):
        return 0, 0
    n, b, _, _, _ = _walk(path)
    return n, b


def report(names, staying, moves, refused, problems, other, out=print, us=None):
    root = os.path.abspath(S.experiments_root())
    totals = collections.defaultdict(lambda: [0, 0])
    by_exp = collections.defaultdict(list)
    for m in moves:
        by_exp[os.path.relpath(m[0], root).split(os.sep)[0]].append(m)
    for n in names:
        real = dict(refused).get(n)
        out(f"== {n}")
        if real is not None:
            out(f"  a link to {real}: not this root's; nothing is done here")
            continue
        if n in other:
            out("  not of the plan: nothing is done here (name it with --only to act on it)")
            continue
        per_unit = collections.defaultdict(lambda: [0, 0])  # (rule, units): the fetched state and the kept records
        for p, rule, why in staying.get(n, []):
            if rule == "store":
                out(f"  stays\t{rule}\t{os.path.relpath(p, os.path.join(root, n))}")
                continue
            k, b = _counted(p)
            totals[rule][0] += k
            totals[rule][1] += b
            if rule in ("fetch", "kept"):
                per_unit[(rule, why)][0] += k
                per_unit[(rule, why)][1] += b
                continue
            note = "\tno declared output can lie in it" if rule == "fetched" else ""
            out(f"  stays\t{rule}\t{os.path.relpath(p, os.path.join(root, n))}\t{k} files\t{b} bytes{note}")
        for (rule, why), (k, b) in sorted(per_unit.items()):
            out(f"  stays\t{rule}\t{why}\t{k} files\t{b} bytes")
        for p, k, b, lo, hi, _ in by_exp.get(n, []):
            rel = os.path.relpath(p, os.path.join(root, n))
            out(f"  goes\t{rel}\t{k} files\t{b} bytes\t{_day(lo)}..{_day(hi)}")
            key = "stamps" if rel.split(os.sep)[0] == ".stamps" else "outputs"
            totals[key][0] += k
            totals[key][1] += b
    wr = written_reads(us)
    moved = [f for m in moves for f in m[5]]
    under = collections.Counter()
    for f in moved:
        for r in sorted(wr, key=lambda x: -len(_parts(x))):  # the deepest read that holds the file
            if _under(f, r):
                under[r] += 1
                break
    for r, ids in sorted(wr.items()):
        rel = os.path.relpath(r, root)
        if under[r] or os.path.lexists(r):
            out(f"# a declared read that units write, goes with the outputs: {rel}\t{under[r]} files\t"
                f"read by {', '.join(sorted(set(ids))[:4])}{' ...' if len(set(ids)) > 4 else ''}")
    for x in problems:
        out(f"# refused: {x}")
    counts = collections.Counter(rule for v in staying.values() for _, rule, _ in v)
    for rule in RULES:
        extra = "" if rule == "store" else f", {totals[rule][0]} files, {totals[rule][1]} bytes"
        out(f"# stays by {rule}: {counts.get(rule, 0)} paths{extra}")
    out(f"# goes: {len(moves)} entries, {sum(m[1] for m in moves)} files, {sum(m[2] for m in moves)} bytes "
        f"(outputs and other files {totals['outputs'][0]} files, {totals['outputs'][1]} bytes; stamps "
        f"{totals['stamps'][0]} files)")
    if refused:
        out(f"# not this root's: {', '.join(n for n, _ in refused)}")
    if other:
        out(f"# not of the plan, left whole: {', '.join(other)}")


def _alive(us):
    if CFG.get().runner == "local":
        return []
    names = {S.job_name(u): i for i, u in us.items()}
    return sorted(names[j] for j in S.queued_jobs() if j in names)


def _check_named(named):
    data = data_root()
    if not named or _real(named) != data:
        raise Refused(f"--move names {named!r}, not the configured data root's real path {data}: nothing is done")
    return data


def move(named, only=(), without=(), out=print, now=None):
    """Move what goes (module docstring); returns the folder of the moves."""
    us = S.units()
    data = _check_named(named)
    alive = _alive(us)
    if alive:
        raise Refused(f"jobs of the plan are queued or running ({', '.join(alive[:5])}): nothing is moved")
    _interrupted(data, out)
    names, staying, moves, refused, problems, other = plan(only, without, us)
    report(names, staying, moves, refused, problems, other, out, us)
    if refused:
        raise Refused(f"{', '.join(n for n, _ in refused)}: an experiment's folder that is a link or lies outside "
                      "this root; leave it out with --only/--without: nothing is moved")
    if problems:
        raise Refused(f"{len(problems)} problem(s) with fetched files outside a store: nothing is moved")
    if not moves:
        out("# nothing goes: nothing is moved")
        return None
    stamp = (now or datetime.datetime.now(datetime.timezone.utc)).strftime("%Y-%m-%dT%H-%M-%SZ")
    folder = os.path.join(data, "earlier", stamp)
    if os.path.lexists(folder):
        raise Refused(f"{folder} exists: nothing is moved")
    root = os.path.abspath(S.experiments_root())
    dest_root = os.path.join(folder, "experiments")
    os.makedirs(dest_root)
    if os.stat(dest_root).st_dev != os.stat(root).st_dev or not _under(_real(dest_root), data):
        raise Refused(f"{dest_root} is not on the file system of {root} under {data}: nothing is moved")
    table = os.path.join(folder, TABLE)
    with open(table, "w") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for p, k, b, lo, hi, _ in moves:
            to = os.path.join(dest_root, os.path.relpath(p, root))
            os.makedirs(os.path.dirname(to), exist_ok=True)
            parent = os.stat(os.path.dirname(p)).st_mtime_ns
            own = os.lstat(p).st_mtime_ns  # the entry's own time, part of the earlier run's record
            fh.write("\t".join(map(str, [os.path.relpath(p, data), os.path.relpath(to, data), k, b, _day(lo),
                                         _day(hi), parent, own])) + "\n")
            fh.flush()
            os.fsync(fh.fileno())  # the row is on disk before its rename: a stop loses no rename from the table
            os.rename(p, to)  # one rename; across file systems it fails and the run stops (no copy)
            _put_time(to, own)
    out(f"# moved into {folder}; the table of the moves: {table}")
    names, staying, moves, refused, problems, other = plan(only, without, us)
    memo = {}
    words = collections.Counter(S.status(u, us, memo)[0] for u in us.values())
    out(f"# after the move: {len(moves)} entries would still go; units by status: "
        + ", ".join(f"{w} {k}" for w, k in sorted(words.items())))
    return folder


def _put_time(path, mtime_ns):
    """Give `path` its own modification time again (a folder renamed into another parent takes the rename's time on
    a networked file system); a link's own time where the platform sets it without following the link."""
    if os.path.islink(path):
        if os.utime in os.supports_follow_symlinks:
            os.utime(path, ns=(os.lstat(path).st_atime_ns, mtime_ns), follow_symlinks=False)
        return
    os.utime(path, ns=(os.stat(path).st_atime_ns, mtime_ns))


def _rows(folder):
    import csv
    with open(os.path.join(folder, TABLE), newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _not_made(row, data):
    """Whether a table's row is a move that stopped before its rename: its `to` absent and its `from` there."""
    return not os.path.lexists(os.path.join(data, row["to"])) and os.path.lexists(os.path.join(data, row["from"]))


def _interrupted(data, out):
    """Say each earlier move whose last row was not made (the move stopped between the row and its rename)."""
    base = os.path.join(data, "earlier")
    for t in sorted(os.listdir(base)) if os.path.isdir(base) else []:
        if os.path.exists(os.path.join(base, t, TABLE)):
            rows = _rows(os.path.join(base, t))
            if rows and _not_made(rows[-1], data):
                out(f"# {os.path.join(base, t)}: its last row was not made (the move stopped before its rename): "
                    f"{rows[-1]['from']} is in place")


def restore(folder, named, out=print):
    """Put back every row of a folder's table of moves, in reverse order (module docstring)."""
    us = S.units()
    data = _check_named(named)
    alive = _alive(us)
    if alive:
        raise Refused(f"jobs of the plan are queued or running ({', '.join(alive[:5])}): nothing is restored")
    folder = os.path.abspath(folder)
    if not _under(_real(folder), data):
        raise Refused(f"{folder} does not lie under the data root {data}")
    rows = _rows(folder)
    if rows and _not_made(rows[-1], data):
        out(f"# the last row was not made (the move stopped before its rename): {rows[-1]['from']} is in place; "
            "skipped")
        rows = rows[:-1]
    bad = []
    for r in rows:
        src, dst = os.path.join(data, r["to"]), os.path.join(data, r["from"])
        if not os.path.lexists(src):
            bad.append(f"{r['to']} is gone")
        if os.path.lexists(dst):
            bad.append(f"{r['from']} exists")
        if not _under(_real(os.path.dirname(dst)), data) or not _under(_real(os.path.dirname(src)), data):
            bad.append(f"{r['from']}: not under the data root")
    if bad:
        raise Refused("nothing is restored: " + "; ".join(bad[:10]))
    for r in reversed(rows):
        src, dst = os.path.join(data, r["to"]), os.path.join(data, r["from"])
        os.rename(src, dst)
        _put_time(dst, int(r["mtime_ns"]))
    for r in rows:
        parent = os.path.dirname(os.path.join(data, r["from"]))
        st = os.stat(parent)
        os.utime(parent, ns=(st.st_atime_ns, int(r["parent_mtime_ns"])))
    out(f"# restored {len(rows)} entries from {folder}")
    return len(rows)


def cmd_set_aside(only=(), without=(), move_root=None, restore_from=None, out=print):
    out(f"data root: {data_root()}")
    if restore_from:
        restore(restore_from, move_root, out)
        return 0
    if move_root is not None:
        move(move_root, only, without, out)
        return 0
    report(*plan(only, without), out=out)
    return 0
