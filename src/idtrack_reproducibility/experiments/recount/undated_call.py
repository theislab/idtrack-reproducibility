"""The cost of reading a whole list against every release: one call of IDTrack without a release, timed on one core
(docs/experiments/recount.md, "Costs"). It runs in IDTrack's own environment and imports IDTrack and the standard
library only, as `idtrack_answers.py` does; no other step reads this module.

    python -m idtrack_reproducibility.experiments.recount.undated_call --graph <graph file> --routes <routes>
        --organism <organism> --a <release> --b <release> --label <label> --out <file>

It reads the gene ids of release a of one pair (`<routes>/<organism>/<a>_<b>/a_genes.tsv`, as the step `names`
writes it), loads the graph, and converts the whole list in one call (`convert_many`) to release b without a release
to read it at, so that IDTrack reads each id against every release of the graph; the process is held to one core
(its threads too) before IDTrack is imported. `<file>` gets one row: the label and IDTrack's version, the graph's
file name, the list (its path in the experiment's folder), `strings` (the ids asked) and `distinct`, `releases` (the
releases of the graph the call reads against, `API.releases()`) with the first and the last, the release asked to,
`graph_load_seconds`, `seconds` (the call's wall seconds), `cpu_seconds` (its processor seconds) and `cores` (the
cores the process ran on). It writes no answer: the call answers every gene of the list, the sealed half's too, and a
cost measures no answer.
"""
import argparse
import csv
import os
import sys
import time

THREADS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS")
COLUMNS = ["label", "idtrack", "graph", "list", "strings", "distinct", "releases", "first_release", "last_release",
           "to_release", "graph_load_seconds", "seconds", "cpu_seconds", "cores"]


def one_core():
    """Hold the process to one of the cores it may run on, and its numerical libraries to one thread; returns the
    number of cores it runs on."""
    for k in THREADS:
        os.environ[k] = "1"
    if hasattr(os, "sched_setaffinity"):
        os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
        return len(os.sched_getaffinity(0))
    return 1


def read_ids(path):
    with open(path, newline="") as fh:
        return [r["a_gene"] for r in csv.DictReader(fh, delimiter="\t")]


def measure(graph, ids, to_release, api=None):
    """{column: value} of one undated call of `ids` to `to_release`: `COLUMNS` but the label, the list and the
    cores."""
    import idtrack
    load = None
    if api is None:
        t0 = time.perf_counter()
        api = idtrack.API.load(graph)
        load = round(time.perf_counter() - t0, 1)
    releases = sorted(api.releases())
    w0, c0 = time.perf_counter(), time.process_time()
    api.convert_many(ids, to_release=to_release)
    seconds, cpu = time.perf_counter() - w0, time.process_time() - c0
    return dict(idtrack=getattr(idtrack, "__version__", ""), graph=os.path.basename(graph), strings=len(ids),
                distinct=len(set(ids)), releases=len(releases), first_release=releases[0],
                last_release=releases[-1], to_release=to_release, graph_load_seconds=load,
                seconds=round(seconds, 1), cpu_seconds=round(cpu, 1))


def write(out, row):
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    tmp = out + ".tmp"
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerow(row)
    os.replace(tmp, out)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m idtrack_reproducibility.experiments.recount.undated_call")
    ap.add_argument("--graph", required=True)
    ap.add_argument("--routes", required=True, help="the experiment's routes folder (`<experiment>/routes`)")
    ap.add_argument("--organism", required=True)
    ap.add_argument("--a", type=int, required=True)
    ap.add_argument("--b", type=int, required=True)
    ap.add_argument("--label", required=True)
    ap.add_argument("--out", required=True)
    x = ap.parse_args(argv)
    cores = one_core()
    rel = os.path.join("routes", x.organism, f"{x.a}_{x.b}", "a_genes.tsv")
    ids = read_ids(os.path.join(x.routes, x.organism, f"{x.a}_{x.b}", "a_genes.tsv"))
    row = dict(label=x.label, list=rel, cores=cores, **measure(x.graph, ids, x.b))
    write(x.out, row)
    print(" ".join(f"{k}={row[k]}" for k in ("strings", "releases", "seconds", "cores")), file=sys.stderr)


if __name__ == "__main__":
    main()
