"""Ask IDTrack 0.2.0 (tree f37b9dd) again, apart from the stored route answers: (1) release 93's gene ids of the pilot's
pair converted from 93 to 116 with the default arguments, timed, its best targets compared with the stored answers
(idtrack_0.2.0.tsv); (2) the same ids in one call without a release, timed, on one core (the undated call's cost); (3)
the ids of 75 converted from 75 to 116, compared with the stored answers.

Usage: python idtrack_check.py <graph> <out dir>
(the steps give {graphs}/graph_homo_sapiens_assembly38_min48_max116.npz, the released human graph of 116, and out;
run in the environment with IDTrack 0.2.0 installed)

Reads, in the data root, experiments/recount/routes/homo_sapiens/<a>_116/a_genes.tsv and idtrack_0.2.0.tsv for a = 93
and 75. Writes <out dir>/idtrack_diff_93.tsv and idtrack_diff_75.tsv (the ids whose best targets or status differ from
the stored answers; empty when none does) and <out dir>/idtrack_check.json (version, load and conversion times, the
counts asked and differing). The times depend on the machine.
"""
import csv, json, os, sys, time
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"
os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
import idtrack
from common import DATA
R = f"{DATA}/experiments/recount/routes/homo_sapiens"
graph, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
res = dict(idtrack=idtrack.__version__)
t0 = time.perf_counter(); api = idtrack.API.load(graph); res["load_seconds"] = round(time.perf_counter() - t0, 1)
res["releases"] = len(api.releases())
for a in (93, 75):
    rows = list(csv.DictReader(open(f"{R}/{a}_116/a_genes.tsv"), delimiter="\t"))
    ids = [r["a_gene"] for r in rows]
    stored = {r["a_gene"]: (r["answers"], r["status"]) for r in csv.DictReader(open(f"{R}/{a}_116/idtrack_0.2.0.tsv"), delimiter="\t")}
    w0, c0 = time.perf_counter(), time.process_time()
    rr = api.convert_many(ids, from_release=a, to_release=116)
    res[f"dated_{a}_seconds"], res[f"dated_{a}_cpu"] = round(time.perf_counter() - w0, 1), round(time.process_time() - c0, 1)
    diff = []
    for g, r in zip(ids, rr):
        best = ";".join(sorted({x.split(".")[0] for x in r.targets("best")}))
        if (best, r.status) != stored[g]:
            diff.append((g, best, r.status, *stored[g]))
    res[f"dated_{a}_ids"], res[f"dated_{a}_differ_from_stored"] = len(ids), len(diff)
    with open(os.path.join(out, f"idtrack_diff_{a}.tsv"), "w") as fh:
        for d in diff:
            fh.write("\t".join(d) + "\n")
    if a == 93:
        w0, c0 = time.perf_counter(), time.process_time()
        api.convert_many(ids, to_release=116)
        res["undated_seconds"], res["undated_cpu"] = round(time.perf_counter() - w0, 1), round(time.process_time() - c0, 1)
    print(json.dumps(res), flush=True)
json.dump(res, open(os.path.join(out, "idtrack_check.json"), "w"), indent=1)
