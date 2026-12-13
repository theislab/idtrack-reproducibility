"""Run the recomputation of one group of experiments, or of all of them (docs/recomputation.md).

    python recomputation/run.py <group> [<group> ...] --out <folder> [--data <root>] [--python <env>=<python>] [--from <n>]
    python recomputation/run.py --list

Each group is a folder of this one with its scripts and `steps.tsv`: one step per line, in order, `<environment>\t<script>
\t<arguments>`, the arguments with `{data}` (the data root), `{repo}` (this repository), `{out}` (the group's output
folder), `{values}` (the stated values' JSON) and `{graphs}` (a folder of links to the released graphs of IDTrack's
version, `<data>/experiments/idtrack/graphs/`, made in the run's output folder so that loading a graph writes nothing
beside the stored files) filled in. A step runs in the group's output folder, so that what a
script writes by a relative path stays there; it writes nothing into the data root or this repository.

The environments are named, never located here: `base` is the Python of the benchmark machinery's jobs (the
configuration's `[jobs] python`, environments/tree_71690ab.yml: numpy, pandas, pyarrow, scipy); `idtrack` is the Python with IDTrack's version installed
(`[experiments.python] idtrack`); `rscript` is `[experiments] rscript`; any other name is looked up in
`[experiments.python]`. `--python <name>=<path>` overrides one. Without a configuration every Python is the one
running this script.

Before the first step the stated values are printed once by the repository's own reader (`idtrack-repro paper values
--to <out>/values`, in the environment `base`): the scripts compare their numbers with them; nothing else of the
benchmark's code runs. A group whose last step writes `recomputed.tsv` has it compared with the record of the
original run, `recomputation/records/<group>.tsv`, and the rows that differ are written beside it.
"""
from __future__ import annotations

import argparse
import csv
import os
import shlex
import subprocess
import sys
import tomllib
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
GROUPS = ("fold", "recount", "tools", "record", "crossmodal", "usecases", "survey")


def configuration() -> tuple[dict, Path | None]:
    for name in (os.environ.get("IDTRACK_REPRO_CONFIG"), "idtrack-repro.toml"):
        if name and Path(name).is_file():
            path = Path(name).resolve()
            return tomllib.loads(path.read_text(encoding="utf-8")), path.parent
    return {}, None


def environments(cfg: dict, overrides: list[str]) -> dict[str, str]:
    exp = cfg.get("experiments", {})
    envs = dict(exp.get("python", {}))
    envs["base"] = cfg.get("jobs", {}).get("python") or sys.executable
    envs.setdefault("idtrack", sys.executable)
    if exp.get("rscript"):
        envs["rscript"] = exp["rscript"]
    for item in overrides:
        name, _, path = item.partition("=")
        envs[name] = path
    return envs


def data_root(given: str | None, cfg: dict, folder: Path | None) -> Path:
    if given:
        return Path(given).resolve()
    if folder is not None and cfg.get("data", {}).get("root") is not None:
        return (folder / cfg["data"]["root"]).resolve()
    if os.environ.get("IDTRACK_REPRO_DATA_ROOT"):
        return Path(os.environ["IDTRACK_REPRO_DATA_ROOT"]).resolve()
    return REPO / "data"


def steps(group: str) -> list[tuple[str, str, str]]:
    out = []
    for line in (HERE / group / "steps.tsv").read_text(encoding="utf-8").splitlines():
        if line.strip() and not line.startswith("#"):
            env, script, args = (line.split("\t") + ["", ""])[:3]
            out.append((env.strip(), script.strip(), args.strip()))
    return out


def run(cmd: list[str], env: dict, cwd: Path, log: Path) -> int:
    log.parent.mkdir(parents=True, exist_ok=True)
    print("$", shlex.join(cmd), flush=True)
    with open(log, "w", encoding="utf-8") as fh:
        p = subprocess.run(cmd, cwd=cwd, env=env, stdout=fh, stderr=subprocess.STDOUT)
    print(f"  exit {p.returncode}; log {log}", flush=True)
    return p.returncode


def graph_links(data: Path, out: Path) -> Path:
    """A folder of symbolic links to the released graphs (`<data>/experiments/idtrack/graphs/`), made once."""
    links, source = out / "graphs", data / "experiments" / "idtrack" / "graphs"
    links.mkdir(parents=True, exist_ok=True)
    for f in sorted(source.glob("*")) if source.is_dir() else []:
        if not (links / f.name).exists():
            (links / f.name).symlink_to(f)
    return links


def compare(group: str, folder: Path) -> str:
    """The run's table against the record: identical, or the rows that differ (written to `recomputed_diff.tsv`)."""
    made, record = folder / "recomputed.tsv", HERE / "records" / f"{group}.tsv"
    if not made.exists():
        return "no table written by this group's steps: compare its outputs with the record by hand"
    read = lambda p: {r[0]: r for r in csv.reader(open(p, encoding="utf-8", newline=""), delimiter="\t")}
    a, b = read(made), read(record)
    keys = sorted(set(a) | set(b))
    differ = [k for k in keys if a.get(k) != b.get(k)]
    if not differ:
        return f"the table reproduces the record exactly ({len(b) - 1} rows)"
    with open(folder / "recomputed_diff.tsv", "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["key", "side", "row"])
        for k in differ:
            w.writerow([k, "record", "\t".join(b.get(k, []))])
            w.writerow([k, "run", "\t".join(a.get(k, []))])
    return f"{len(differ)} of {len(keys)} rows differ from the record: {folder / 'recomputed_diff.tsv'}"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("groups", nargs="*", help=f"the groups to run (of {', '.join(GROUPS)}; 'all' for every one)")
    ap.add_argument("--out", type=Path, help="the folder of the run's outputs (one folder per group in it)")
    ap.add_argument("--data", help="the data root (default: the configuration's)")
    ap.add_argument("--python", action="append", default=[], help="<environment>=<python>: an environment's Python")
    ap.add_argument("--from", dest="start", type=int, default=1, help="start at this step (1 is the first)")
    ap.add_argument("--list", action="store_true", help="print every group's steps and stop")
    args = ap.parse_args(argv)
    groups = list(GROUPS) if args.groups == ["all"] else args.groups
    if args.list:
        for g in GROUPS:
            for i, (env, script, a) in enumerate(steps(g) if (HERE / g / "steps.tsv").exists() else [], 1):
                print(f"{g}\t{i}\t{env}\t{script}\t{a}")
        return 0
    if not groups or args.out is None or any(g not in GROUPS for g in groups):
        ap.error(f"name one or more groups of {', '.join(GROUPS)} (or 'all') and --out")
    cfg, folder = configuration()
    envs = environments(cfg, args.python)
    data = data_root(args.data, cfg, folder)
    out = args.out.resolve()
    values = out / "values" / "generated" / "values.json"
    base = {**os.environ, "PYTHONDONTWRITEBYTECODE": "1"}
    if not values.exists():
        env = {**base, "PYTHONPATH": str(REPO / "src")}
        cmd = [envs["base"], "-B", "-m", "idtrack_reproducibility.cli", "paper", "values", "--to",
               str(out / "values"), "--data", str(data)]
        if run(cmd, env, REPO, out / "values" / "values.log"):
            return 1
    status = 0
    for group in groups:
        gout = out / group
        gout.mkdir(parents=True, exist_ok=True)
        env = {**base, "PYTHONPATH": os.pathsep.join([str(HERE / group), str(HERE)]), "RECOMPUTE_DATA": str(data),
               "RECOMPUTE_OUT": str(gout), "RECOMPUTE_VALUES": str(values)}
        fill = {"data": str(data), "repo": str(REPO), "out": str(gout), "values": str(values),
                "graphs": str(graph_links(data, out))}
        for i, (name, script, a) in enumerate(steps(group), 1):
            if i < args.start:
                continue
            python = envs.get(name)
            if python is None:
                print(f"{group} step {i}: no environment '{name}' (give --python {name}=<path>)", file=sys.stderr)
                return 1
            cmd = [python] + (["-B"] if name != "rscript" else []) + [str(HERE / group / script)]
            cmd += [x.format(**fill) for x in shlex.split(a)]
            if run(cmd, env, gout, gout / "logs" / f"{i:02d}_{Path(script).stem}.log"):
                print(f"{group}: step {i} ({script}) failed", file=sys.stderr)
                status = 1
                break
        else:
            print(f"{group}: {compare(group, gout)}", flush=True)
    return status


if __name__ == "__main__":
    sys.exit(main())
