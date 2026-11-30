"""Ensembl's gene record's own answer, scored beside the answer (F0).

IDTrack 0.2.0's engine gives with every answer what Ensembl's gene record alone gives (the result's `record_answer`),
so that an answer that departs from the record never does so silently. For the parts whose truth is Ensembl's gene
record (`RECORD_PARTS`: the harness's sets, A*, A) both are scored by one judge: the answer, as the part's run holds
it, and the record's answer, read from the same run's answers (`flags.record_answer`, written by the adapter through
`words.record_answer`) into a run folder of its own, `<run>/record/`, scored there by the common scorer with the same
sets. Each line and view then has two outcomes that a reader sets side by side: `<run>/` (the answer) and
`<run>/record/` (the record's), and `modest compare` compares each with the other tree's.

Usage: python -m idtrack_reproducibility.families.record_answer --family <f> --organism <o> --run <run folder>
           [--sets a,b]

A run whose answers carry no record answer (every tree whose results have no such field) writes nothing, says so and
exits 0. A row whose call failed (`timeout`, `error`) is the record's outcome too: the record's answer came with it.
"""
import argparse
import glob
import json
import os
import subprocess
import sys

from idtrack_reproducibility.families import common as C

RECORD_PARTS = ("harness", "astar", "a")
FOLDER = "record"


def record_rows(rows):
    """The rows of the record's answer made from answer rows (dicts of the runner's schema): `got` the ids of
    `flags.record_answer`; a failed call as it is; a row whose answer carries no record answer is left out."""
    out = []
    for r in rows:
        flags = json.loads(r["flags"]) if isinstance(r.get("flags"), str) and r["flags"] else dict(r.get("flags") or {})
        if r.get("outcome") == "answer" and "record_answer" not in flags:
            continue
        rec = flags.pop("record_answer", None)
        row = dict(r, flags=C.dumps(flags) if flags else None, path=None)
        if r.get("outcome") == "answer":
            row.update(got=list(rec), apart=None, status="record")
        out.append(row)
    return out


def derive(run, out=None):
    """Write the record's answers of a run folder into `<run>/record/answers/` (and its load records, so that the
    scoring names the tree and the graph); returns the number of rows (0: nothing written)."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    from idtrack_reproducibility.families import runner as R
    out = out or os.path.join(run, FOLDER)
    rows, any_record = [], False
    for p in C.answer_files(run):
        t = pq.read_table(p).to_pylist()
        rec = record_rows(t)
        any_record = any_record or any(r.get("status") == "record" for r in rec)
        rows += rec
    if not any_record:
        return 0
    d = os.path.join(out, "answers")
    os.makedirs(d, exist_ok=True)
    for old in glob.glob(os.path.join(d, "*.parquet")):
        os.remove(old)  # the record's answers are made whole from the run's, every time
    for k in range(0, len(rows), 500_000):
        path = os.path.join(d, f"shard_0_of_1.{k // 500_000}.parquet")
        pq.write_table(pa.Table.from_pylist(rows[k:k + 500_000], schema=R.answer_schema()), path + ".tmp",
                       compression="zstd")
        os.replace(path + ".tmp", path)
    for p in glob.glob(os.path.join(run, "answers", "load_*.json")):
        info = dict(json.load(open(p)), derived_from=os.path.abspath(run), answer="record_answer")
        json.dump(info, open(os.path.join(d, os.path.basename(p)), "w"), indent=1)
    return len(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="record_answer", description=__doc__.split("\n\n")[0])
    ap.add_argument("--family", required=True)
    ap.add_argument("--organism", required=True)
    ap.add_argument("--run", required=True)
    ap.add_argument("--sets", default=None)
    a = ap.parse_args(argv)
    run = os.path.abspath(a.run)
    n = derive(run)
    if not n:
        print(f"{run}: no answer carries a record answer (the tree's results have no `record_answer`); nothing scored")
        return 0
    cmd = [sys.executable, "-m", "idtrack_reproducibility.families.scorer", "--family", a.family, "--organism",
           a.organism, "--run", os.path.join(run, FOLDER)] + (["--sets", a.sets] if a.sets else [])
    print(f"{n} rows of the record's answer; scoring: {' '.join(cmd)}", flush=True)
    return subprocess.run(cmd).returncode


if __name__ == "__main__":
    sys.exit(main())
