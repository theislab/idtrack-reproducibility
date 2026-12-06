"""The cost of asking every stored request again on a later date, and the seeded tenth that is asked again (no
network).

Usage: python -m idtrack_reproducibility.experiments.tools.repeat [--fraction 0.1] [--seed 20261130]

Reads every `index.jsonl` of family G's store of web services (read only) and of this experiment's store: per tool,
the usable requests (`client.usable`), their seconds as measured on the dates asked, the bytes, and the host's polite
interval (`client.HOSTS`). The wall time of one repeat per host is the larger of the summed seconds plus the
intervals and the requests times the interval; hosts are asked in parallel (one connection each), so the repeat's wall
time is that of the slowest host. The local tools (pyensembl's GTFs, the R packages, NCBI's files) are files, not
requests: they are not repeated. The sample: a seeded tenth of the usable requests of each tool, organism and endpoint
(`random.Random(f"{seed}:{tool}:{organism}:{endpoint}")`), listed by request id with the list's sha256, fixed now and
asked again on the date the plan fixes, stored under its own date, overwriting nothing. Writes
`<experiments>/tools/tables/repeat_cost.tsv` (per tool), `repeat_cost_hosts.tsv` (per host), which say what a repeat
costs and are not published, and `<experiments>/tools/repeat/sample_v1.tsv` with its manifest.
"""
import argparse
import collections
import glob
import hashlib
import json
import os
import random

from idtrack_reproducibility import rawfile
from idtrack_reproducibility.experiments.tools import common as E
from idtrack_reproducibility.families import common as C
from idtrack_reproducibility.families.g import client as K

WEB = {"ensembl_rest": "ensembl_rest", "biomart": "ensembl_biomart", "gprofiler": "gprofiler", "mygene": "mygene",
       "hgnc": "hgnc", "uniprot": "uniprot", "bridgedb": "bridgedb", "gget": "ensembl_rest", "seurat": "hgnc"}


def index_rows(base):
    for p in sorted(glob.glob(os.path.join(base, "*", "*", "*", "index.jsonl"))):
        tool, version, org = p.split(os.sep)[-4:-1]
        if tool not in WEB or version == "_versions":
            continue
        with open(p) as fh:
            for x in fh:
                if x.strip():
                    r = json.loads(x)
                    yield tool, version, org, r


def write_sample(out, groups, fraction, seed):
    """The seeded sample of each (tool, organism, endpoint)'s requests, `<out>/sample_v1.tsv`, with its manifest. Each
    file is written whole or not at all (a temporary name, then its own, `rawfile`): the manifest first, derived from
    the sample and replaced where a run stopped before the sample; the sample last and never replaced (it is fixed:
    a name it finds taken stops the step)."""
    lines = ["store\ttool\tversion\torganism\trequest_id\tasked_at"]
    for key in sorted(groups):
        v = sorted(groups[key])
        k = max(1, round(fraction * len(v)))
        pick = random.Random(f"{seed}:{key[0]}:{key[1]}:{key[2]}").sample(v, k)
        lines += ["\t".join(str(x) for x in p) for p in sorted(pick)]
    body = ("\n".join(lines) + "\n").encode()
    manifest = dict(file="sample_v1.tsv", sha256=hashlib.sha256(body).hexdigest(), requests=len(lines) - 1,
                    fraction=fraction, seed=seed, made=K.now())
    rawfile.write_new(os.path.join(out, "sample_v1.manifest.json"), json.dumps(manifest, indent=1).encode(),
                      derived=True)
    return rawfile.write_new(os.path.join(out, "sample_v1.tsv"), body)


def main(argv=None):
    import pandas as pd
    ap = argparse.ArgumentParser(prog="python -m idtrack_reproducibility.experiments.tools.repeat",
                                 description=__doc__.split("\n\n")[0])
    ap.add_argument("--fraction", type=float, default=0.1)
    ap.add_argument("--seed", type=int, default=20261130)
    a = ap.parse_args(argv)
    last = {}
    for base, store in ((os.path.join(C.family_dir("g"), "raw"), "g"), (os.path.join(E.root(), "raw"), "tools")):
        for tool, version, org, r in index_rows(base):
            last[(store, tool, version, org, r["request_id"])] = r
    per = collections.defaultdict(lambda: dict(requests=0, seconds=0.0, bytes=0))
    groups = collections.defaultdict(list)
    for (store, tool, version, org, rid), r in last.items():
        if not K.usable(r):
            continue
        host = WEB[tool]
        d = per[(tool, host)]
        d["requests"] += 1
        d["seconds"] += r.get("seconds") or 0.0
        d["bytes"] += r.get("bytes") or 0
        ep = r["endpoint"].split("@", 1)[0]
        groups[(tool, org, ep)].append((store, tool, version, org, rid, r.get("asked_at")))
    rows = []
    for (tool, host), d in sorted(per.items()):
        iv = K.HOSTS[host].interval
        rows.append(dict(tool=tool, host=host, requests=d["requests"], seconds_measured=round(d["seconds"], 1),
                         interval=iv, wall_hours=round(max(d["seconds"] + d["requests"] * iv, d["requests"] * iv) / 3600,
                                                       2), gb=round(d["bytes"] / 1e9, 3),
                         sample_requests=sum(max(1, round(a.fraction * len(v))) for (t, o, e), v in groups.items()
                                             if t == tool)))
    df = pd.DataFrame(rows)
    by_host = df.groupby("host")[["wall_hours"]].sum().reset_index()
    t = E.tables_dir()
    df.to_csv(os.path.join(t, "repeat_cost.tsv"), sep="\t", index=False)
    by_host.to_csv(os.path.join(t, "repeat_cost_hosts.tsv"), sep="\t", index=False)
    out = os.path.join(E.root(), "repeat")
    os.makedirs(out, exist_ok=True)
    path = os.path.join(out, "sample_v1.tsv")
    if os.path.exists(path):
        print("the sample is fixed already:", path)
    else:
        write_sample(out, groups, a.fraction, a.seed)
    print(df.to_string(index=False))
    print(by_host.to_string(index=False))


if __name__ == "__main__":
    main()
