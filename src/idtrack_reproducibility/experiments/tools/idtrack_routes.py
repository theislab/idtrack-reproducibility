"""IDTrack's answers to the experiment's id lines, with recorded links only and with inferred links (a job).

Usage: python -m idtrack_reproducibility.experiments.tools.idtrack_routes --organism <o> --clone <idtrack checkout>
                                                                          --graph <graph file> --label <label>

The lines are G's id lines of the organism asked of the web services (`lines.id_lines`). Each is asked once through
the benchmark's adapter (`families/adapter.py`, the call the families make) with inferred links on (`inference=True`,
the package's default: recorded links, then inferred links where Ensembl's history leads to no gene) and once with
`inference=False` (recorded links only; `allow_bridges` before IDTrack 0.2.0, `words.arguments`). The answers go to
`<experiments>/tools/runs/idtrack_<label>_inferred/` and `..._recorded/<organism>/answers/` in the runner's schema,
with the adapter's load record and the IDTrack imported (`idtrack`: label, version and commit); the label is the run's
version label of IDTrack, and the checkout must be at the commit of the installed IDTrack it names
(`idtrack_import.py`). Asking again writes the answers again.
"""
import argparse
import functools
import json
import os
import time

from idtrack_reproducibility import words as W
from idtrack_reproducibility.experiments.tools import common as E
from idtrack_reproducibility.experiments.tools import lines as LN
from idtrack_reproducibility.families import common as C
from idtrack_reproducibility.idtrack_import import import_idtrack


def ask_all(adapter, lines, inference):
    api = adapter.api
    plain = api.convert
    api.convert = functools.partial(plain, **W.arguments(dict(inference=inference), adapter.interface))
    try:
        rows = []
        for q in lines:
            for a in adapter.ask(q):
                a["h"] = C.crc(q["qid"])
                if isinstance(a.get("flags"), dict):
                    a["flags"] = json.dumps(a["flags"], sort_keys=True)
                rows.append(a)
        return rows
    finally:
        api.convert = plain


def write(run, rows, info):
    import pyarrow as pa
    import pyarrow.parquet as pq
    from idtrack_reproducibility.families import runner as R
    d = os.path.join(run, "answers")
    os.makedirs(d, exist_ok=True)
    path = os.path.join(d, "shard_0_of_1.0.parquet")
    pq.write_table(pa.Table.from_pylist(rows, schema=R.answer_schema()), path + ".tmp", compression="zstd")
    os.replace(path + ".tmp", path)
    with open(os.path.join(d, "load_0_of_1.json"), "w") as fh:
        json.dump(info, fh, indent=1, default=str)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m idtrack_reproducibility.experiments.tools.idtrack_routes",
                                 description=__doc__.split("\n\n")[0])
    ap.add_argument("--organism", required=True)
    ap.add_argument("--clone", required=True)
    ap.add_argument("--graph", required=True)
    ap.add_argument("--label", required=True, help="the run's version label of IDTrack, which names the runs")
    a = ap.parse_args(argv)
    from idtrack_reproducibility.families.adapter import Adapter
    _, imported = import_idtrack(a.clone, a.label)
    lines = LN.id_lines(a.organism)
    work = E.run_dir(f"idtrack_{a.label}_graph", a.organism)
    os.makedirs(work, exist_ok=True)
    ad = Adapter(a.clone, a.graph, a.organism, E.TARGET, work)
    for route, bridges in (("inferred", True), ("recorded", False)):
        t0 = time.time()
        rows = ask_all(ad, lines, bridges)
        info = dict(ad.info, inference=bridges, idtrack=imported, lines=len(lines), seconds=round(time.time() - t0, 1),
                    slurm_job=os.environ.get("SLURM_JOB_ID"), shard="0/1")
        write(E.run_dir(f"idtrack_{a.label}_{route}", a.organism), rows, info)
        print(route, a.organism, len(lines), "lines", info["seconds"], "s", flush=True)


if __name__ == "__main__":
    main()
