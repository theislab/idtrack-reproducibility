"""The record of family G's sets a table was made from (docs/families/g.md, "The sets a table was made from").

A table derived from G's lines is right only for the sets it read: a revision set published after it changes the lines
it should have read. Every writer that reads G's published sets directly therefore writes, beside its tables, the
sha256 of each set it read, per organism (`write`, `record`), and `idtrack-repro check` reports a table whose record
names other sets than those G publishes now, and a table without a record (`check`). Such a table is written again by
its own command; nothing reads around it.

The writers and their records (`WRITERS`; paths in the data root):

- the rule of equal truth (`families.g.likeforlike`): `likeforlike/<organism>/summary.json`, key `sets`;
- G's report (`families.g.report`) and reading (`families.g.reading`): `report/report.sets.json`,
  `report/reading.sets.json`;
- the tools experiment's score and blocks: `experiments/tools/tables/score.sets.json`, `blocks.sets.json`;
- G's scored folders: their `run.json` (`sets`, written by the common scorer).
"""
import glob
import json
import os

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.families import common as C
from idtrack_reproducibility.families import lines as L

KEY = "sets"


def published(organism):
    """{set name: sha256} of G's published sets of an organism, in their order (their manifests)."""
    return {n: L.manifest("g", organism, n)["sha256"] for n in L.set_names("g", organism)}


def record(organisms):
    """{organism: {set name: sha256}}: the record of the sets a writer read."""
    return {o: published(o) for o in organisms}


def write(path, organisms, tables):
    """Write the record of the sets read beside the tables written (`tables`: their file names)."""
    tmp = path + ".tmp"
    with open(tmp, "w") as fo:
        json.dump({KEY: record(organisms), "tables": sorted(tables)}, fo, indent=1)
    os.replace(tmp, path)


def _report_tables():
    from idtrack_reproducibility.families.g import report as REP
    return [f"{n}.tsv" for n in REP.TABLES]


def _reading_tables():
    from idtrack_reproducibility.families.g import reading as RD
    return list(RD.TABLES)


def _tools_tables(step):
    from idtrack_reproducibility.experiments.tools import steps as ST
    return sorted({os.path.basename(w) for s in ST.STEPS if s.name == step for w in s.writes
                   if w.startswith("tables/") and not w.endswith(".sets.json")})


# writer: (the folder of its tables, relative to the data root, the record's file name, the tables' names)
WRITERS = {
    "report": ("families/g/report", "report.sets.json", _report_tables),
    "reading": ("families/g/report", "reading.sets.json", _reading_tables),
    "tools score": ("experiments/tools/tables", "score.sets.json", lambda: _tools_tables("score")),
    "tools blocks": ("experiments/tools/tables", "blocks.sets.json", lambda: _tools_tables("blocks")),
}


def _differ(rec, organism):
    """'' when the recorded sets of an organism are those G publishes now, else what differs."""
    now = published(organism)
    if rec == now:
        return ""
    gone = sorted(set(rec) - set(now))
    new = sorted(set(now) - set(rec))
    other = sorted(n for n in set(rec) & set(now) if rec[n] != now[n])
    return "; ".join(x for x in (f"read sets no longer published: {','.join(gone)}" if gone else "",
                                 f"published sets it did not read: {','.join(new)}" if new else "",
                                 f"sets published again since: {','.join(other)}" if other else "") if x)


def check(problems, skipped):
    """Every table of a writer that reads G's sets has a record of them, and the record names the published sets."""
    root = CFG.get().root
    if not os.path.isdir(os.path.join(root, "families", "g", "queries")):
        skipped.append("sets: G's published sets are not in the data root")
        return
    here = lambda p: os.path.relpath(p, root)  # noqa: E731
    for d in sorted(glob.glob(os.path.join(root, "families", "g", "likeforlike", "*"))):
        if not glob.glob(os.path.join(d, "release_*.parquet")):
            continue
        p = os.path.join(d, "summary.json")
        rec = json.load(open(p)).get(KEY) if os.path.exists(p) else None
        o = os.path.basename(d)
        if rec is None or o not in rec:
            problems.append(("sets", here(d), "the rule of equal truth has no record of the sets it read: write it again"))
        elif _differ(rec[o], o):
            problems.append(("sets", here(d), f"made from other sets than G publishes: {_differ(rec[o], o)}"))
    for writer, (folder, name, tables) in WRITERS.items():
        d = os.path.join(root, folder)
        have = [t for t in tables() if os.path.exists(os.path.join(d, t))]
        if not have:
            continue
        p = os.path.join(d, name)
        if not os.path.exists(p):
            problems.append(("sets", here(d), f"{writer}: {len(have)} tables with no record of the sets they read "
                                              f"({name}): write them again"))
            continue
        rec = json.load(open(p))
        missing = sorted(set(have) - set(rec.get("tables") or []))
        if missing:
            problems.append(("sets", here(p), f"{writer}: tables the record does not name: {','.join(missing)}"))
        for o, sets in sorted((rec.get(KEY) or {}).items()):
            if _differ(sets, o):
                problems.append(("sets", here(p), f"{writer}, {o}: made from other sets than G publishes: "
                                                  f"{_differ(sets, o)}"))
    for rj in sorted(glob.glob(os.path.join(C.family_dir("g"), "runs", "*", "*", "*", "run.json"))):
        info = json.load(open(rj))
        sets, o = info.get(KEY), info.get("organism")
        if not sets:
            problems.append(("sets", here(rj), "a scored folder with no record of the sets it was judged on"))
        elif _differ(sets, o):
            problems.append(("sets", here(rj), f"scored on other sets than G publishes: {_differ(sets, o)}"))
