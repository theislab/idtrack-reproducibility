"""Family E's runner: F0's runner (`../runner.py`: sharded, resumable, Parquet answers) with family E's adapter.

Usage (as `../runner.py`; the tree's Python is chosen by `common.python_for`):
  run_e.py --organism <o> --clone <clone> --graph <graph file> --out <run folder>/<organism> [--sets a,b]
           [--shard i/n] [--limit N] [--timeout 30]
  run_e.py ... --submit <n>      n shard jobs, then exit (score with score_e.py once they are done)
  run_e.py ... [--force]         the folder's answers started over (runner `--force`)

A folder's answers are continued only where this tree and graph made them (runner.py, its rule and `--force`).

Lines whose `generations` leave out the tree's api generation, or whose call the tree's API removed and no call of
it answers (`adapter_e.asked_on`), are not asked (counted in the log and named, every one, in
`<out>/answers/skipped_<i>_of_<n>.json`).
"""
import argparse
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
from idtrack_reproducibility import words as W
from idtrack_reproducibility.families import common as C
from idtrack_reproducibility.families import lines as L
from idtrack_reproducibility.families import runner as R

FAMILY = "e"


def run(a):
    i, n = (int(x) for x in a.shard.split("/"))
    mine, shas, excluded = L.load(FAMILY, a.organism, a.sets, a.strata, None, shard=(i, n), limit=a.limit)
    gen = C.generation(a.clone)
    interface = W.interface(a.clone) if gen == "convert" else None
    removed = W.removed_calls(a.clone)
    from idtrack_reproducibility.families.e import adapter_e
    skipped = [q["qid"] for q in mine if not adapter_e.asked_on(q, gen, a.clone)]
    mine = [q for q in mine if adapter_e.asked_on(q, gen, a.clone)]
    a.family = FAMILY
    commit, modified = R.begin(a, i, n)  # the folder's answers continued only where this tree and graph made them
    json.dump(dict(generation=gen, interface=interface, removed_calls=sorted(removed), n=len(skipped), qids=skipped),
              open(os.path.join(a.out, "answers", f"skipped_{i}_of_{n}.json"), "w"))
    todo, prefix = R.to_ask(a, mine, i, n)
    sys.stderr.write(f"shard {i}/{n}: {len(mine)} lines ({len(skipped)} not asked on {gen}), {len(todo)} to ask\n")
    if not todo and not R.holds_answers(a.out):
        return
    ad = adapter_e.AdapterE(a.clone, a.graph, a.organism, a.release, a.out, timeout=a.timeout, guard=a.guard)
    R.keep_or_stop(a.out, commit, ad.info.get("content_digest"))
    if not todo:
        return
    info = dict(ad.info, commit=commit, clone_modified=modified, shard=a.shard, sets=shas, host=os.uname().nodename,
                slurm_job=os.environ.get("SLURM_JOB_ID"),
                started=time.strftime("%Y-%m-%d %H:%M:%S"), n_lines=len(mine), n_todo=len(todo), adapter="e/adapter_e.py")
    record = os.path.join(a.out, "answers", f"load_{prefix + '_' if a.again else ''}{i}_of_{n}.json")
    json.dump(info, open(record, "w"), indent=1)  # before any answer: the folder's answers always have their record
    if a.again:  # asked again (runner `--again`): nothing is taken from other runs
        info["again"], info["reused"] = a.again, {}
    else:
        todo, info["reused"] = R.reuse(a, todo, shas, info)
    info["n_asked"] = len(todo)
    json.dump(info, open(record, "w"), indent=1)
    sys.stderr.write(f"shard {i}/{n}: reused {sum(info['reused'].values())} ({info['reused']}), {len(todo)} to ask\n")
    buf, t0, tf = [], time.time(), time.time()
    for k, q in enumerate(todo):
        buf.extend(R.name_guarded(ad.ask(q)))
        if len(buf) >= a.flush or time.time() - tf > 300:
            R.write_part(a.out, i, n, buf, prefix)
            buf, tf = [], time.time()
        if k % 2000 == 0:
            sys.stderr.write(f"{k}/{len(todo)} {time.time() - t0:.0f}s\n")
    if buf:
        R.write_part(a.out, i, n, buf, prefix)
    sys.stderr.write(f"shard {i}/{n} done in {time.time() - t0:.0f}s\n")


def submit(a):
    logs = os.path.join(a.out, "logs")
    os.makedirs(logs, exist_ok=True)
    args = (f"--organism {a.organism} --clone {a.clone} --graph {a.graph} --out {a.out} --timeout {a.timeout} "
            + (f"--guard {a.guard} " if a.guard else "")
            + f"--release {a.release} --flush {a.flush}" + (f" --sets {','.join(a.sets)}" if a.sets else "")
            + (f" --limit {a.limit}" if a.limit else ""))
    from idtrack_reproducibility import jobs
    mem = a.mem or (jobs.memory_for(a.organism) if C.generation(a.clone) == "d4c2dda" else 16)
    ids = [jobs.submit(f"e_{a.tag or a.organism}_{i}",
                       jobs.module(C.python_for(a.clone), "idtrack_reproducibility.families.e.run_e",
                                   f"{args} --shard {i}/{a.submit}"),
                       logs, cpus=2, mem_gb=mem, time=a.time) for i in range(a.submit)]
    print(" ".join(ids))
    return ids


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--organism", required=True)
    ap.add_argument("--clone", required=True)
    ap.add_argument("--graph", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--sets", default=None)
    ap.add_argument("--strata", default=None)
    ap.add_argument("--limit", type=int, default=None)
    ap.add_argument("--timeout", type=float, default=30.0, help="d4c2dda's alarm per call (seconds)")
    ap.add_argument("--guard", type=float, default=None,
                    help="the guard against a hang per call (seconds; default adapter.GUARD_SECONDS)")
    ap.add_argument("--release", type=int, default=None)
    ap.add_argument("--shard", default="0/1")
    ap.add_argument("--flush", type=int, default=20000)
    ap.add_argument("--submit", type=int, default=0)
    ap.add_argument("--mem", type=int, default=None)
    ap.add_argument("--time", default="04:00:00")
    ap.add_argument("--tag", default=None)
    ap.add_argument("--again", default=None, help="a revision set whose lines are asked again (runner `--again`)")
    ap.add_argument("--force", action="store_true", help="start the folder's answers over (runner `--force`)")
    a = ap.parse_args()
    if os.environ.get("PYTHONHASHSEED") != "0" and not a.submit:
        os.environ["PYTHONHASHSEED"] = "0"
        os.execv(sys.executable, [sys.executable, "-m", __spec__.name] + sys.argv[1:] if __spec__ else [sys.executable] + sys.argv)
    a.out, a.clone, a.graph = os.path.abspath(a.out), os.path.abspath(a.clone), os.path.abspath(a.graph)
    a.sets = a.sets.split(",") if a.sets else None
    a.strata = a.strata.split(",") if a.strata else None
    a.release = a.release or C.release_of_graph(a.graph)
    os.makedirs(a.out, exist_ok=True)
    if a.submit:
        if a.force:
            R.start_over(a.out)  # once, before any shard (runner `--force`)
        return submit(a)
    run(a)


if __name__ == "__main__":
    main()
