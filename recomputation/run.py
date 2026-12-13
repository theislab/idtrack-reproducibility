"""Run the recomputation of one group of experiments, or of all of them (docs/recomputation.md).

    python recomputation/run.py <group> [<group> ...] --out <folder> [--data <root>] [--python <env>=<python>] [--from <n>]
    python recomputation/run.py --list

Each group is a folder of this one with its scripts and `steps.tsv`: one step per line, in order, `<environment>\t<script>
\t<arguments>`, the arguments with `{data}` (the data root), `{repo}` (this repository), `{out}` (the group's output
folder), `{values}` (the stated values' JSON) and `{graphs}` (a folder of links to the released graphs of IDTrack's
version, `<data>/experiments/idtrack/graphs/`, made in the run's output folder so that loading a graph writes nothing
beside the stored files) filled in. A step runs in the group's output folder, so that what a
script writes by a relative path stays there; it writes nothing into the data root or this repository.

The environments are named, never located here: a step names one of this repository's environment files under
`environments/` by its stem, and the configuration says where its Python is. `tree_71690ab` (environments/
tree_71690ab.yml: numpy, pandas, pyarrow, scipy) is the Python of the benchmark machinery's jobs, the configuration's
`[jobs] python`; `tree_f37b9dd` (environments/tree_f37b9dd.yml, IDTrack 0.2.0 installed) is the Python of the
experiments' IDTrack, `[experiments.python] idtrack`; any other environment file's stem is looked up in
`[experiments.python]` (the experiments' own environments, `exp_<name>`). A name that is not an environment file
stops the run. `--python <name>=<path>` overrides one. Without a configuration every Python is the one running this
script.

Before the first step the stated values are printed once by the repository's own reader (`idtrack-repro paper values
--to <out>/values`, in the environment `tree_71690ab`): the scripts compare their numbers with them; nothing else of the
benchmark's code runs. A group whose last step writes `recomputed.tsv` has it compared with the record of the
original run, `recomputation/records/<group>.tsv`, on the columns that carry content (key, stated value, recomputed
value, verdict), and the rows that differ are written beside it.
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


FROM_CONFIGURATION = {"tree_71690ab": ("jobs", "python"), "tree_f37b9dd": ("experiments", "python", "idtrack")}


def environments(cfg: dict, overrides: list[str]) -> dict[str, str]:
    """environment file stem -> its Python: every file of environments/, from the configuration."""
    envs = {}
    for path in sorted((REPO / "environments").glob("*.yml")):
        where = FROM_CONFIGURATION.get(path.stem, ("experiments", "python", path.stem))
        value = cfg
        for part in where:
            value = value.get(part, {}) if isinstance(value, dict) else {}
        envs[path.stem] = value if isinstance(value, str) and value else sys.executable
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


CONTENT = ("key", "stated", "recomputed", "agrees")


def compare(group: str, folder: Path) -> str:
    """The run's table against the record on the columns that carry content (key, stated value, recomputed value,
    verdict): equal, or the rows that differ (written to `recomputed_diff.tsv`). The columns that describe (`how`,
    `script`) are compared too and reported, not required to be equal."""
    made, record = folder / "recomputed.tsv", HERE / "records" / f"{group}.tsv"
    if not made.exists():
        return "no table written by this group's steps: compare its outputs with the record by hand"

    def read(path: Path) -> tuple[list[str], dict[str, list[str]]]:
        lines = [line.split("\t") for line in path.read_text(encoding="utf-8").splitlines() if line]
        return lines[0], {r[0]: r for r in lines[1:]}

    (ha, a), (hb, b) = read(made), read(record)
    pick = lambda header, row: tuple(row[header.index(c)] if c in header and header.index(c) < len(row) else None
                                     for c in CONTENT)
    keys = sorted(set(a) | set(b))
    differ = [k for k in keys if k not in a or k not in b or pick(ha, a[k]) != pick(hb, b[k])]
    words = sum(1 for k in keys if k in a and k in b and a[k] != b[k] and k not in differ)
    if not differ:
        return (f"the table reproduces the record on key, stated, recomputed and verdict ({len(b)} rows); "
                + ("its descriptions are identical too" if not words and ha == hb else
                   f"{words} rows differ in their descriptions (how, script) alone"))
    with open(folder / "recomputed_diff.tsv", "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["key", "side", "row"])
        for k in differ:
            w.writerow([k, "record", "\t".join(b.get(k, []))])
            w.writerow([k, "run", "\t".join(a.get(k, []))])
    return f"{len(differ)} of {len(keys)} rows differ from the record in content: {folder / 'recomputed_diff.tsv'}"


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
        cmd = [envs["tree_71690ab"], "-B", "-m", "idtrack_reproducibility.cli", "paper", "values", "--to",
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
                print(f"{group} step {i}: '{name}' is not an environment file of environments/", file=sys.stderr)
                return 1
            cmd = [python, "-B", str(HERE / group / script)]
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
