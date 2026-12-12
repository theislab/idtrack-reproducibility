"""`idtrack-repro experiments`: every experiment's steps from one declaration, planned, run, submitted, checked and
published by one set of commands (docs/reproduce.md).

    idtrack-repro experiments plan [<target> ...] [--json | --markdown]   every step, its command, outputs and limits
    idtrack-repro experiments run [<target> ...] [--only] [--force]       the steps in one process, in dependency order
    idtrack-repro experiments submit [<target> ...] [--only] [--force] [--dry]   the same as a chain of Slurm jobs
    idtrack-repro experiments fetch [<experiment> ...] [--compare | --seed]   every source, checked against its manifest
    idtrack-repro experiments stale [<target> ...]                        stored results the present code did not make
    idtrack-repro experiments misses [<target> ...] [--without <path>] [--scratch <folder>]  what the steps that fetch
                                                                          would still ask, the network closed (misses.py)
    idtrack-repro experiments publish [<experiment> ...] [--sealed] [--compare]  the headline tables into
                                                                          results/experiments/ (or compared with them)
    idtrack-repro experiments sources <experiment> [--store <raw folder>] the committed manifest of a store
    idtrack-repro experiments adopt --from <run> [<target> ...] [--dry-run]  a stamped run's stamps where outputs match
    idtrack-repro experiments exercise build|units|check ...              the fold's exercises of the sealed code
    idtrack-repro experiments lineages [--organism <o> ...] [--stored <experiments>]  the fold's units at the target
    idtrack-repro experiments sealed-peek <file> ...                      a file's header and row count, nothing else

A target is an experiment (`portal`), a step (`portal:score`) or one organism of a step (`authority_record:lines:
mus_musculus`); without one, every experiment. `run` and `submit` take the steps a target waits for too (they are
skipped where current) unless `--only` is given.

**The declaration.** Each experiment's package has a module `steps.py` whose `STEPS` is an ordered list of `Step`s
(below); `PUBLISH` lists its headline tables (`INSTRUMENT` those of them that measure the data over both halves
with the package as the instrument; docs/fold.md), `COSTS` the files of the costs it measures (seconds, processor
hours, memory), published beside them and compared by no byte (`cmd_publish`), `SEALED` the files that hold
IDTrack's outcomes on the sealed half and `SEALED_RECORDS` those of them that are records, kept in the data root when
the fold is opened (`cmd_publish`; docs/reproduce.md, "The sealed half"), `SOURCES` how far each of its
sources can be fetched again (`sources.py`), `ENVIRONMENTS` the environments its steps need beside the package's
own. The experiment `idtrack` is declared here: the graphs of IDTrack that every step reading IDTrack's answers asks
(`graph.py`).

**A step's unit** is the step, or one organism of it where the step fans out (`organisms`). A unit waits for every
unit of each step it names in `after`, except that where both fan out over organisms it waits only for the same
organism's unit. A step that reads IDTrack's answers (`package=True`) waits for the graphs it names (`{graph}`,
`{graph:<organism>}`).

**Current and stale.** When a unit's command ends well and every output it declares is there, a stamp is written
beside the outputs (`<experiments>/<experiment>/.stamps/<unit>.json`). The stamp is the sha256 of: the files of the
step's module and of every module of this package it imports, transitively (`code_files`; the spine's own modules and
the repository's checks left out), with the files beside those modules that are not Python (tables, settings and R
scripts it reads; `experiments/seen.tsv` beside `fold.py`) and those of its experiment's folder; the step's declared
arguments; the files of the committed manifest of fetched files (each path with its sha256), for a step that fetches;
IDTrack's version label, for a step that reads its answers; the exercise of the fold, for a step an exercise runs
(`exercise_part`); and the stamps the units it waits for would have now (so a unit is not run, alone or as a job, while
a unit it waits for is stale or incomplete, unless forced: `waits_on_old`). A unit is current when its stamp file holds
the stamp computed now and every output it recorded is there with the size it recorded; `stale` names every other unit
with outputs and why. A unit with outputs and no stamp (made before the spine, or by hand) is `unstamped`: it is not
current.

**Environments.** A step runs in the environment `env` names: `repro` (this package's, `environments/repro.yml`),
`idtrack` (the same with IDTrack installed: `pip install -e ".[idtrack]"`, the version this repository carries), or
one an experiment declares in `ENVIRONMENTS` (`exp_portal`: `environments/exp_portal.yml`). Its Python is
`[experiments.python] <env>` of the configuration or the variable `IDTRACK_REPRO_PYTHON_<ENV>`; `repro` and `idtrack`
default to `[jobs] python` (the Python of this process). `[experiments] idtrack_source`, a checkout of IDTrack, is
passed to the steps that name it (`{idtrack_source}`, `{idtrack_path}`); a step that imports IDTrack from it stops
unless it is at the commit of the IDTrack installed in the `idtrack` environment (`idtrack_import.py`); `[experiments]
graphs` (variable `IDTRACK_REPRO_EXPERIMENT_GRAPHS`) is the folder of IDTrack's graphs, default
`<experiments>/idtrack/graphs`.
"""
from __future__ import annotations

import argparse
import ast
import dataclasses
import datetime
import fnmatch
import glob
import hashlib
import importlib
import json
import os
import re
import shlex
import subprocess
import sys

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility import free_space as FS
from idtrack_reproducibility import jobs as J
from idtrack_reproducibility.target import TARGET

PACKAGE = "idtrack_reproducibility"
HERE = os.path.dirname(os.path.abspath(__file__))  # the experiments' folder of the package
SRC = os.path.dirname(os.path.dirname(HERE))  # src/
ROOT = os.path.dirname(SRC)  # the repository
SNAPSHOT = TARGET  # the Ensembl release of IDTrack's graphs that every experiment asks (target.py)
ENVIRONMENTS = {
    "repro": "environments/repro.yml",
    "idtrack": "environments/repro.yml, then `pip install -e \".[idtrack]\"`",
}


MAX_HOURS = 24
"""The longest wall time of the queue the run is made on, in hours: a unit declaring more is held by the scheduler for
good, and every unit after it never starts, so no step declares more."""


@dataclasses.dataclass(frozen=True)
class Step:
    """One step of an experiment (module docstring).

    - `name`: unique in its experiment; `module`: what runs (`python -m <module> <args>`), a leading `.` relative to the
      experiment's package; `args`: its arguments, with the placeholders `{organism}`, `{label}` (IDTrack's version
      label), `{graph}` (the graph of the unit's organism), `{graph:<organism>}`, `{root}` (the experiment's folder in
      the data root), `{experiments}` (the data root's experiments location), `{data}` (the data root), `{truth}`
      (the truth location);
    - `writes`: what it writes, paths under the experiment's folder (placeholders allowed; a pattern with `*` stands for
      the files it matches, at least one); a unit's declared outputs are its own: no file can be matched by the
      declared outputs of two units (a unit stamps the files its outputs match, with their sizes);
    - `owns`: for a step that runs once per organism and writes files whose names do not name the organism, a function
      of the organism giving {placeholder: names} of what its unit owns (its libraries, its assemblies), read from the
      experiment's own tables; a declared output holding `{<placeholder>}` stands for the files of every one of those
      names;
    - `after`: the steps it waits for, `<step>` of this experiment or `<experiment>:<step>`;
    - `cores`, `memory_gb`, `hours`: its job's cores, memory and time limit, from measured runs (`measured` says which);
      its numerical libraries' threads are its cores (`threads_env`);
      `gpus`: the GPUs its job needs (submitted to `[experiments] gpu_partition` with `gpu_qos` and `gpu_extra`);
    - `fetches`: it asks the network; `package`: it reads IDTrack's answers (it is made again when the package changes;
      its outputs carry `{label}`); `organisms`: it runs once per organism; `env`: its environment;
    - `reads`: inputs from outside the experiments, `<location>/<path>` of the data root (`truth/homo_sapiens/core`),
      checked before it runs; a read of `experiments/<experiment>/<path>` that no unit's declared output can match is
      a stored input of the run (a stored run of an earlier version, an earlier run's table a step judges against);
    - `made_by_run`: results of IDTrack that another run makes (the families' runs), each `(<location>/<path> of the
      scoring's `run.json`, the key its maker writes last, what makes it)`: the unit is refused before it starts
      unless each such file states the commit of the IDTrack the run installs (`commit`) and holds that key
      (`check_made_by_run`), so that it never reads another tree's results or a scoring not yet finished;
    - `from_store`: for a step that fetches, its records outside its store are made again from the store alone,
      shown by a pass with the network closed on a root that holds the stores alone; a run starting from the fetched
      state then makes them again (`experiments set-aside` sets them aside with the other outputs);
    - `kept`: records fixed once, paths or patterns under the experiment's folder (placeholders allowed): what a step
      that fetches, or that designs a fetch, wrote once and the present code cannot make again identically from the
      stores without the network (a drawn sample, a frame, a list of trials, a verdict of acceptance); part of what a
      run starts from, beside the store (`experiments set-aside`, `set_aside.py`);
    - `force`: the argument that makes the step write its outputs again where they exist (a step that skips what it
      finds written); the spine adds it whenever it runs a unit that has outputs it did not make with the present
      code and inputs (`stale`, `unstamped`, `incomplete`), so that old outputs are never stamped as current; every
      step whose module takes `--force` declares it (a part of a shared command line that writes unconditionally
      ignores it), except a step that fetches: what it fetched is kept for good and never asked again;
    - `what`: one line for the table.
    """

    name: str
    module: str
    what: str = ""
    args: tuple = ()
    writes: tuple = ()
    after: tuple = ()
    cores: int = 1
    memory_gb: float = 4
    hours: float = 1
    gpus: int = 0
    fetches: bool = False
    package: bool = False
    organisms: tuple = ()
    owns: object = None
    env: str = "repro"
    reads: tuple = ()
    made_by_run: tuple = ()
    kept: tuple = ()
    from_store: bool = False
    measured: str = ""
    force: str = ""


@dataclasses.dataclass
class Unit:
    experiment: str
    step: Step
    organism: str | None = None
    after: list = dataclasses.field(default_factory=list)  # unit ids

    @property
    def id(self):
        return ":".join([self.experiment, self.step.name] + ([self.organism] if self.organism else []))

    @property
    def module(self):
        m = self.step.module
        return f"{PACKAGE}.experiments.{self.experiment}{m}" if m.startswith(".") else m


# --- the declarations --------------------------------------------------------------------------------------------


def experiment_names():
    """The experiments of the package: every subpackage of `experiments/` (each must have `steps.py`)."""
    return sorted(d for d in os.listdir(HERE) if os.path.isfile(os.path.join(HERE, d, "__init__.py"))
                  and not d.startswith("_"))


def declaration(name):
    """The module `experiments/<name>/steps.py` (or, for `idtrack`, this module's own declaration)."""
    if name == "idtrack":
        return _IdtrackDeclaration
    return importlib.import_module(f"{PACKAGE}.experiments.{name}.steps")


class _IdtrackDeclaration:
    """The graphs of IDTrack that the experiments ask: one per organism a step names, built once by `graph.py`."""

    PUBLISH = ()
    SOURCES = ()
    ENVIRONMENTS = {}
    DISK_GB = 0.0

    @staticmethod
    def steps(organisms):
        return [Step("graph", f"{PACKAGE}.experiments.graph",
                     what="IDTrack's graph of the organism at the target release: the released one where the catalogue lists it",
                     args=("--organism", "{organism}", "--folder", "{graphs}", "--snapshot", str(SNAPSHOT),
                           "--source", "{graphs_source}"),
                     writes=(f"{{graphs}}/graph_{{organism}}_*_max{SNAPSHOT}.npz",
                             f"{{graphs}}/graph_{{organism}}_{SNAPSHOT}.json"), cores=1, memory_gb=8, hours=0.5,
                     fetches=True, package=True, organisms=tuple(organisms), env="idtrack",
                     measured="the twelve released graphs of Ensembl 116 copied from a configured folder, their "
                              "content digest checked against the catalogue's and loaded (the step's process, "
                              "2026-12-06): human 26 s and 3.8 GiB at most, mouse 17 s and 2.6 GiB, every other "
                              "organism under 10 s and 1.4 GiB; a fetch from the catalogue's address adds the download "
                              "(human 226 MB)")]


def graph_organisms(steps):
    out = []
    for s in steps:
        for a in s.args:
            for o in _graph_names(a, s.organisms):
                if o not in out:
                    out.append(o)
    return out


def _graph_names(arg, organisms):
    import re
    names = re.findall(r"\{graph:([a-z_]+)\}", arg)
    if "{graph}" in arg:
        names += list(organisms)
    return names


def all_steps(names=None):
    """{experiment: [Step]} of the named experiments (all), with the experiment `idtrack` where a step asks a graph."""
    names = names or experiment_names()
    out = {n: list(declaration(n).STEPS) for n in names if n != "idtrack"}
    orgs = graph_organisms([s for ss in out.values() for s in ss])
    if orgs:
        out = {"idtrack": _IdtrackDeclaration.steps(orgs), **out}
    return out


def plan_steps(names=None):
    """{experiment: [Step]} of a plan: the named experiments (all) and every experiment a step of them waits for, at
    any remove, in the whole plan's order, with the experiment `idtrack` first where a step of any of them asks a
    graph. Its graphs are those of every experiment of the plan, the ones it was closed over included, named in the
    whole plan's order: a unit's `after` is then the same in every plan that holds the unit, and so is its stamp."""
    every = experiment_names()
    want = set(names or every) - {"idtrack"}
    while True:
        more = {a.split(":")[0] for n in want for s in declaration(n).STEPS for a in s.after if ":" in a}
        more -= want | {"idtrack"}
        if not more:
            break
        want |= more
    order = [n for n in every if n in want] + sorted(want - set(every))
    out = {n: list(declaration(n).STEPS) for n in order}
    orgs = set(graph_organisms([s for ss in out.values() for s in ss]))
    if orgs:
        whole = graph_organisms([s for n in dict.fromkeys(every + order) for s in declaration(n).STEPS])
        out = {"idtrack": _IdtrackDeclaration.steps([o for o in whole if o in orgs]), **out}
    return out


def units(names=None):
    """Every unit of the plan of the named experiments (`plan_steps`; all), in an order where each comes after the
    units it waits for; {id: Unit}."""
    decl = plan_steps(names)
    by_step = {}
    for exp, steps in decl.items():
        for s in steps:
            us = [Unit(exp, s, o) for o in s.organisms] if s.organisms else [Unit(exp, s)]
            by_step[f"{exp}:{s.name}"] = us
    for exp, steps in decl.items():
        names_here = {s.name for s in steps}
        for s in steps:
            for u in by_step[f"{exp}:{s.name}"]:
                deps = []
                for a in s.after:
                    key = a if ":" in a else f"{exp}:{a}"
                    if key not in by_step:
                        raise SystemExit(f"{exp}:{s.name} waits for {a!r}, which no experiment declares"
                                         + ("" if ":" in a or a in names_here else ""))
                    deps += _matching(by_step[key], u)
                if s.package:
                    for o in _graph_names(" ".join(s.args), [u.organism] if u.organism else s.organisms):
                        deps += [g for g in by_step.get("idtrack:graph", []) if g.organism == o]
                u.after = sorted({d.id for d in deps}, key=[x.id for x in _flat(by_step)].index)
    return _ordered({u.id: u for u in _flat(by_step)})


def _flat(by_step):
    return [u for us in by_step.values() for u in us]


def _matching(deps, u):
    """The units of a step that a unit waits for: the same organism's where both fan out over organisms."""
    if u.organism and all(d.organism for d in deps) and any(d.organism == u.organism for d in deps):
        return [d for d in deps if d.organism == u.organism]
    return list(deps)


def _ordered(us):
    """`us` in dependency order (stable: declaration order among the free); a cycle is an error."""
    done, out, seen = set(), [], set()

    def visit(i, path):
        if i in done:
            return
        if i in seen:
            raise SystemExit("a cycle among the steps: " + " -> ".join(path + [i]))
        seen.add(i)
        for d in us[i].after:
            if d not in us:
                raise SystemExit(f"{i} waits for {d}, which is not declared")
            visit(d, path + [i])
        done.add(i)
        out.append(i)

    for i in us:
        visit(i, [])
    return {i: us[i] for i in out}


def select(targets, only=False):
    """The units of the targets (with what they wait for unless `only`), in order."""
    if not targets:
        return units()
    exps = sorted({t.split(":")[0] for t in targets})
    for e in exps:
        if e != "idtrack" and e not in experiment_names():
            raise SystemExit(f"no experiment {e!r}: the experiments are {', '.join(experiment_names())}")
    us = units([e for e in exps if e != "idtrack"] or None)
    picked = [i for i in us if any(i == t or i.startswith(t + ":") for t in targets)]
    if not picked:
        raise SystemExit(f"no step matches {' '.join(targets)} (`idtrack-repro experiments plan` lists them)")
    if only:
        return {i: us[i] for i in picked}
    need, todo = set(), list(picked)
    while todo:
        i = todo.pop()
        if i not in need:
            need.add(i)
            todo += us[i].after
    return {i: u for i, u in us.items() if i in need}


# --- places, placeholders ----------------------------------------------------------------------------------------


def exp_settings():
    return CFG.get().raw.get("experiments", {})


def experiments_root():
    return CFG.get().experiments


def exp_root(name):
    return os.path.join(experiments_root(), name)


def graphs_folder():
    env = os.environ.get("IDTRACK_REPRO_EXPERIMENT_GRAPHS")
    if env:
        return os.path.abspath(env)
    g = exp_settings().get("graphs")
    if g:
        base = os.path.dirname(os.path.abspath(CFG.get().path)) if CFG.get().path else os.getcwd()
        return os.path.normpath(os.path.join(base, os.path.expanduser(g)))
    return os.path.join(exp_root("idtrack"), "graphs")


def graphs_source():
    """The folder holding the released graph files that `idtrack:graph` copies from instead of the catalogue's
    addresses (`[experiments] graphs_source`), for a release whose files are not downloadable yet; empty: none."""
    env = os.environ.get("IDTRACK_REPRO_GRAPHS_SOURCE")
    if env:
        return os.path.abspath(env)
    g = exp_settings().get("graphs_source")
    return _from_config(g) if g else ""


def tables_source():
    """IDTrack's local repository that holds Ensembl's tables of every release (`idtrack_tables/` in it), for a step
    that reads the tables themselves (`[experiments] tables_source`): a released graph comes without the tables it was
    built from; empty: none (such a step reads the folder of the graph, where a graph built there has them)."""
    env = os.environ.get("IDTRACK_REPRO_TABLES_SOURCE")
    if env:
        return os.path.abspath(env)
    g = exp_settings().get("tables_source")
    return _from_config(g) if g else ""


def _program(value):
    """A program of `[experiments]` named by a path: read from the configuration's folder, as every path of it."""
    return _from_config(value) if os.sep in os.path.expanduser(value) else value


def python_of(env):
    v = os.environ.get(f"IDTRACK_REPRO_PYTHON_{env.upper()}")
    if v:
        return v
    v = exp_settings().get("python", {}).get(env)
    if v:
        return _program(v)
    if env in ("repro", "idtrack"):
        return CFG.get().python
    decl = [n for n in experiment_names() if env in getattr(declaration(n), "ENVIRONMENTS", {})]
    yml = declaration(decl[0]).ENVIRONMENTS[env] if decl else "?"
    raise SystemExit(f"the environment {env!r} is not configured: build it (mamba env create -p <prefix> -f {yml}) "
                     f"and name its Python in [experiments.python] {env} = \"<prefix>/bin/python\" (or the variable "
                     f"IDTRACK_REPRO_PYTHON_{env.upper()})")


_LABEL = {}
# Variables of the spine passed on to every step and job (with those `jobs.job_env` passes).
PASSED = ("IDTRACK_REPRO_EXPERIMENT_GRAPHS", "IDTRACK_REPRO_GRAPHS_SOURCE", "IDTRACK_REPRO_TABLES_SOURCE",
          "IDTRACK_REPRO_RAW_MIRROR", "IDTRACK_REPRO_IDTRACK_SOURCE",
          "IDTRACK_REPRO_RSCRIPT", "IDTRACK_REPRO_PYTHON_REPRO", "IDTRACK_REPRO_PYTHON_IDTRACK")


def label():
    """IDTrack's version label of the `idtrack` environment (`installed_label`); `[experiments] label` overrides it
    (in a run of record it is unset or the installed version: `fold.record_problems`)."""
    if exp_settings().get("label"):
        return exp_settings()["label"]
    return installed_label()


def installed_label():
    """The version of the IDTrack the `idtrack` environment imports, or `git-<commit>` for a checkout on the path
    that is not an installed distribution."""
    if "v" not in _LABEL:
        code = ("from idtrack import _version as v; n = v.package_version(); c = v.package_commit() or 'unknown'; "
                "print(n if n != 'unknown' else 'git-' + c[:7])")
        r = subprocess.run([python_of("idtrack"), "-c", code], capture_output=True, text=True,
                           env=dict(os.environ, **_env_for("idtrack")))
        if r.returncode:
            raise SystemExit("IDTrack is not importable in the `idtrack` environment (`pip install -e \".[idtrack]\"`, or "
                             f"[experiments] idtrack_source = <checkout>):\n{r.stderr.strip()}")
        _LABEL["v"] = r.stdout.strip().splitlines()[-1]
    return _LABEL["v"]


def installed_commit():
    """The commit of the IDTrack the `idtrack` environment imports (`idtrack._version.package_commit`; empty where it
    is not known), read as the run's label is (`installed_label`)."""
    if "c" not in _LABEL:
        code = "from idtrack import _version as v; print(v.package_commit() or '')"
        r = subprocess.run([python_of("idtrack"), "-c", code], capture_output=True, text=True,
                           env=dict(os.environ, **_env_for("idtrack")))
        if r.returncode:
            raise SystemExit(f"IDTrack is not importable in the `idtrack` environment:\n{r.stderr.strip()}")
        out = r.stdout.strip().splitlines()
        _LABEL["c"] = out[-1].strip() if out else ""
    return _LABEL["c"]


def _from_config(value):
    base = os.path.dirname(os.path.abspath(CFG.get().path)) if CFG.get().path else os.getcwd()
    return os.path.normpath(os.path.join(base, os.path.expanduser(value)))


def setting(key, variable, what):
    """A setting of `[experiments]` (or its variable) that a step needs; an error that says what it is."""
    v = os.environ.get(variable) or exp_settings().get(key)
    if not v:
        raise SystemExit(f"a step needs [experiments] {key} (or the variable {variable}): {what}")
    return v


def idtrack_source(required=True):
    """A checkout of IDTrack at the version of the `idtrack` environment (`[experiments] idtrack_source`), for the
    steps that read the checkout itself; empty where none is configured and none is required."""
    v = os.environ.get("IDTRACK_REPRO_IDTRACK_SOURCE") or exp_settings().get("idtrack_source")
    if not v:
        if required:
            raise SystemExit("a step needs a checkout of IDTrack: [experiments] idtrack_source = <checkout of "
                             "github.com/theislab/idtrack at the tag of the installed version> (or the variable "
                             "IDTRACK_REPRO_IDTRACK_SOURCE)")
        return ""
    return _from_config(v) if not os.environ.get("IDTRACK_REPRO_IDTRACK_SOURCE") else os.path.abspath(v)


def idtrack_package():
    """The folder of the `idtrack` package that the `idtrack` environment imports (the files IDTrack ships)."""
    if "pkg" not in _LABEL:
        r = subprocess.run([python_of("idtrack"), "-c", "import idtrack, os; print(os.path.dirname(idtrack.__file__))"],
                           capture_output=True, text=True, env=dict(os.environ, **_env_for("idtrack")))
        if r.returncode:
            raise SystemExit(f"IDTrack is not importable in the `idtrack` environment:\n{r.stderr.strip()}")
        _LABEL["pkg"] = r.stdout.strip().splitlines()[-1]
    return _LABEL["pkg"]


def graph_file(organism, required=True):
    """IDTrack's graph of an organism at the snapshot in the graphs folder (`graph_<organism>_*_max<SNAPSHOT>.npz`)."""
    hits = sorted(glob.glob(os.path.join(graphs_folder(), f"graph_{organism}_assembly*_max{SNAPSHOT}.npz")))
    if len(hits) == 1:
        return hits[0]
    if not required:
        return None
    raise SystemExit(f"{len(hits)} graphs of {organism} in {graphs_folder()} (one expected: run "
                     f"`idtrack-repro experiments run idtrack:graph:{organism}`)")


def fill(text, unit, symbolic=False):
    """A declared string with its placeholders filled for a unit (`symbolic`: as the plan prints them)."""
    import re

    def one(m):
        key = m.group(1)
        if symbolic:
            return "{" + key + "}" if key not in ("organism",) or not unit.organism else unit.organism
        if key == "organism":
            return unit.organism or ""
        if key == "label":
            return label()
        if key == "graph":
            return graph_file(unit.organism)
        if key.startswith("graph:"):
            return graph_file(key.split(":", 1)[1])
        if key == "root":
            return exp_root(unit.experiment)
        if key == "experiments":
            return experiments_root()
        if key == "graphs":
            return graphs_folder()
        if key == "graphs_source":
            return graphs_source()
        if key == "tables_source":
            return tables_source()
        if key == "data":
            return CFG.get().root
        if key == "truth":
            return CFG.get().truth
        if key == "idtrack_python":
            return python_of("idtrack")
        if key in ("idtrack_source", "idtrack_path"):
            return idtrack_source(required=key == "idtrack_source")
        if key == "idtrack_package":
            return idtrack_package()
        if key == "rscript":
            v = setting("rscript", "IDTRACK_REPRO_RSCRIPT", "an Rscript whose R has HGNChelper (environments/g_r.yml)")
            return v if os.environ.get("IDTRACK_REPRO_RSCRIPT") else _program(v)
        raise SystemExit(f"{unit.id}: unknown placeholder {{{key}}}")

    return re.sub(r"\{([a-z_]+(?::[a-z_]+)?)\}", one, text)


def out_path(unit, w):
    p = fill(w, unit)
    return p if os.path.isabs(p) else os.path.join(exp_root(unit.experiment), p)


def owned(unit):
    """{placeholder: names} of what a unit owns (`Step.owns`), else empty."""
    if unit.step.owns is None:
        return {}
    out = {k: tuple(v) for k, v in unit.step.owns(unit.organism).items()}
    empty = [k for k, v in out.items() if not v]
    if empty:
        raise SystemExit(f"{unit.id} owns no {', '.join(empty)}")
    return out


def owned_writes(unit, w):
    """One declared output of a unit as the declarations it stands for: `w` once per name the unit owns of each
    placeholder of `owns` that `w` holds (the other placeholders unfilled)."""
    ws = [w]
    for key, names in owned(unit).items():
        tag = "{" + key + "}"
        ws = [x.replace(tag, n) for x in ws for n in names] if tag in w else ws
    return ws


def out_paths(unit, w):
    """The paths (patterns) of one declared output of a unit (`owned_writes`, filled)."""
    return [out_path(unit, x) for x in owned_writes(unit, w)]


def outputs(unit):
    """{declared output: [files present]} of a unit."""
    out = {}
    for w in unit.step.writes:
        files = set()
        for p in out_paths(unit, w):
            files.update(glob.glob(p) if "*" in p else ([p] if os.path.exists(p) else []))
        out[w] = sorted(files)
    return out


def command(unit, symbolic=False):
    args = [fill(a, unit, symbolic) for a in unit.step.args]
    py = "python" if symbolic else python_of(unit.step.env)
    return [py, "-m", unit.module] + args


# --- stamps ------------------------------------------------------------------------------------------------------


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


# The modules that plan and check the steps and compute nothing a step writes: left out of every step's code.
NOT_CODE_OF_STEPS = {f"{PACKAGE}.experiments.spine", f"{PACKAGE}.experiments.sources", f"{PACKAGE}.experiments.adopt",
                     f"{PACKAGE}.experiments.exercise",
                     f"{PACKAGE}.check", f"{PACKAGE}.free_space"}


def module_file(name):
    """The source file of a module of this package (None for another package's)."""
    if name != PACKAGE and not name.startswith(PACKAGE + "."):
        return None
    base = os.path.join(SRC, *name.split("."))
    for p in (base + ".py", os.path.join(base, "__init__.py")):
        if os.path.exists(p):
            return p
    return None


def _imports(path, name):
    """The modules of this package that a module imports (by its source), as dotted names."""
    tree = ast.parse(open(path, encoding="utf-8").read(), path)
    pkg = name if path.endswith("__init__.py") else name.rsplit(".", 1)[0]
    out = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            out += [a.name for a in node.names]
        elif isinstance(node, ast.ImportFrom):
            if node.level:
                base = pkg.split(".")
                base = base[:len(base) - node.level + 1]
                mod = ".".join(base + ([node.module] if node.module else []))
            else:
                mod = node.module or ""
            out.append(mod)
            out += [f"{mod}.{a.name}" for a in node.names]  # `from pkg import module`
    return [m for m in out if module_file(m)]


# Files beside the modules that are no input of a step's code: the committed manifests of fetched files (a step that
# fetches has them in its stamp's `sources`), the package's marker, the experiments' list of limitations (read by the
# repository's check).
NOT_DATA = ("fetched.tsv", "fetched.tsv.gz", "py.typed", "limitations_experiments.tsv")


def data_files(folder):
    """The files a module reads beside it: every file of its folder and of the folder's subfolders that are no package
    (no `__init__.py`), but Python's own (source, compiled) and those of `NOT_DATA`."""
    out = []
    for d, dirs, fs in os.walk(folder):
        dirs[:] = sorted(x for x in dirs
                         if x != "__pycache__" and not os.path.exists(os.path.join(d, x, "__init__.py")))
        out += [os.path.join(d, f) for f in fs if not f.endswith((".py", ".pyc")) and f not in NOT_DATA]
    return out


def code_files(module):
    """The files a step's result depends on by its code: its module, every module of this package it imports,
    transitively (with the packages' `__init__.py` on the way), the data files beside each of those modules but a
    package's `__init__.py` (`data_files`: tables, settings and R scripts of its folder and of the folder's data
    subfolders; `experiments/seen.tsv` beside `fold.py`), and those of its experiment's folder. A module is reached by
    its import statements alone: no step's code imports a module of this package by name at run time
    (`importlib.import_module`, `__import__`), which this list could not see."""
    seen, todo, imported = {}, [module], {module}
    while todo:
        m = todo.pop()
        p = module_file(m)
        if not p or p in seen.values() or m in NOT_CODE_OF_STEPS:
            continue
        seen[m] = p
        more = _imports(p, m)
        imported |= set(more)
        todo += more
        parts = m.split(".")
        todo += [".".join(parts[:i]) for i in range(2, len(parts))]
    files = set(seen.values())
    folders = {os.path.dirname(p) for m, p in seen.items() if m in imported and not p.endswith("__init__.py")}
    parts = module.split(".")
    if len(parts) >= 3 and parts[1] == "experiments":
        folders.add(os.path.join(SRC, *parts[:3]))
    for d in folders:
        if os.path.isdir(d):
            files |= set(data_files(d))
    return sorted(files)


def code_digest(module):
    h = hashlib.sha256()
    for p in code_files(module):
        h.update(f"{os.path.relpath(p, SRC)}\0{sha256_file(p)}\n".encode())
    return h.hexdigest()


def manifest_digest(experiment):
    """The sha256 of the committed manifest's files: each stored path with its sha256 (the descriptive columns, a
    source's name or its reproducibility, are no input of a step)."""
    from idtrack_reproducibility.experiments import sources as SO
    rows = SO.read_manifest(experiment)
    if rows is None:
        return ""
    h = hashlib.sha256()
    for path, sha in sorted((r["path"], r["sha256"]) for r in rows):
        h.update(f"{path}\0{sha}\n".encode())
    return h.hexdigest()


def stamp_parts(unit, us, memo=None):
    """What a unit's stamp is made of, now ({part: value})."""
    memo = {} if memo is None else memo
    if unit.id in memo:
        return memo[unit.id]
    s = unit.step
    parts = {"module": unit.module, "args": [fill(a, unit, symbolic=True) for a in s.args],
             "organism": unit.organism or "", "code": code_digest(unit.module)}
    if s.fetches and unit.experiment != "idtrack":
        parts["sources"] = manifest_digest(unit.experiment)
    if s.package:
        parts["label"] = label()
    if exercise_part(unit):
        parts["exercise"] = exercise_part(unit)
    parts["after"] = {d: stamp_of(us[d], us, memo) for d in unit.after if d in us}
    memo[unit.id] = parts
    return parts


def exercise_part(unit):
    """The exercise of the configuration (`fold.exercise`) where the unit is of a step that the exercise runs
    (`exercise.steps_of`: the summaries, and in `split` the steps that follow the half), else empty: a part of the
    stamp, so that no stamp an exercise makes equals one of the fold as drawn. A unit the exercise carries over from
    the run (an answer step, a step it waits for) keeps the run's stamp, as its outputs are the run's; a run without
    an exercise has no such part."""
    from idtrack_reproducibility.experiments import fold as FO
    mode = FO.exercise()
    if not mode:
        return ""
    from idtrack_reproducibility.experiments import exercise as EX
    runs = unit.experiment in EX.EXERCISES and unit.step.name in EX.steps_of(unit.experiment, mode)
    return mode if runs else ""


def stamp_of(unit, us, memo=None):
    parts = stamp_parts(unit, us, memo)
    return hashlib.sha256(json.dumps(parts, sort_keys=True).encode()).hexdigest()


def stamp_path(unit):
    return os.path.join(exp_root(unit.experiment), ".stamps", unit.id.replace(":", "__") + ".json")


def read_stamp(unit):
    p = stamp_path(unit)
    if not os.path.exists(p):
        return None
    with open(p) as fh:
        return json.load(fh)


PEAK = "peak_rss_kib"
"""The stamp's field of the exact peak of a unit's run: the largest resident set, in KiB, of the step's process and
of the processes it waited for, as the operating system reports it when the process ends (`run_unit`), not sampled. It
is the largest of one process, not the sum of processes that run at the same time: for a step that runs several
processes at once it is the largest of them. A stamp without it reads as any other."""


def write_stamp(unit, us, seconds, memo=None, peak=None):
    """A unit's stamp: its parts, its outputs' files with their sizes, the seconds of its run and, where measured, the
    exact peak of its process (`PEAK`)."""
    files = {}
    for w, ps in outputs(unit).items():
        for p in ps:
            # a folder (a store's area) is recorded as there; a file with its size
            files[os.path.relpath(p, experiments_root()) if p.startswith(experiments_root()) else p] = \
                None if os.path.isdir(p) else os.path.getsize(p)
    rec = dict(unit=unit.id, stamp=stamp_of(unit, us, memo), parts=stamp_parts(unit, us, memo), outputs=files,
               seconds=round(seconds, 1), made=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"))
    if peak is not None:
        rec[PEAK] = int(peak)
    p = stamp_path(unit)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p + ".tmp", "w") as fh:
        json.dump(rec, fh, indent=1, sort_keys=True)
    os.replace(p + ".tmp", p)
    return rec


def status(unit, us, memo=None):
    """(`current` | `stale` | `unstamped` | `incomplete` | `missing`, why) of a unit."""
    outs = outputs(unit)
    have = [w for w, ps in outs.items() if ps]
    if not outs:  # a check that writes nothing: current while its stamp holds
        rec = read_stamp(unit)
        if rec is None:
            return "missing", "not run"
        return ("current", "") if rec["stamp"] == stamp_of(unit, us, memo) else ("stale", "changed since it ran")
    if not have:
        return "missing", "no output"
    if len(have) < len(outs):
        return "incomplete", "missing: " + ", ".join(w for w, ps in outs.items() if not ps)
    rec = read_stamp(unit)
    if rec is None:
        return "unstamped", "outputs without a stamp"
    now = stamp_parts(unit, us, memo)
    if rec["stamp"] != stamp_of(unit, us, memo):
        why = [k for k in now if json.dumps(now[k], sort_keys=True) != json.dumps(rec["parts"].get(k), sort_keys=True)]
        if "after" in why:
            why[why.index("after")] = "after (" + ", ".join(
                d for d in now["after"] if now["after"][d] != rec["parts"].get("after", {}).get(d)) + ")"
        return "stale", "changed: " + ", ".join(why)
    for rel, size in rec.get("outputs", {}).items():
        p = rel if os.path.isabs(rel) else os.path.join(experiments_root(), rel)
        if not os.path.exists(p):
            return "stale", f"{rel} is gone"
        if size is not None and not os.path.isdir(p) and os.path.getsize(p) != size:
            return "stale", f"{rel} changed after it was made"
    return "current", ""


# --- running -----------------------------------------------------------------------------------------------------


def _env_for(env):
    e = J.job_env()
    for k in sorted(os.environ):
        if (k in PASSED or k.startswith("IDTRACK_REPRO_PYTHON_")) and os.environ[k]:
            e[k] = os.environ[k]
    return e


THREADS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "NUMBA_NUM_THREADS")


def threads_env(step):
    """{variable: the step's cores} for the numerical libraries' thread pools (`THREADS`; numba's kernels too, whose
    own default is the processors the process may run on): a step's process uses as many threads as the cores it
    declares, whatever the machine gives it or the caller's environment holds, since the order of a floating sum, and
    so a result's last bits, follows the number of threads."""
    return {k: str(step.cores) for k in THREADS}


def step_env(unit):
    """The environment a step's own command runs in, wherever it is run (`run_unit`, `misses.run_guarded`): the
    caller's, the variables handed to steps (`_env_for`), the thread variables of its cores (`threads_env`), and its
    environment's own programs (DIAMOND, Rscript) first on the path, as activating the environment would put them."""
    env = dict(os.environ, **_env_for(unit.step.env), **threads_env(unit.step))
    env["PATH"] = os.path.dirname(os.path.abspath(python_of(unit.step.env))) + os.pathsep + env.get("PATH", "")
    return env


def check_reads(unit):
    missing = [r for r in unit.step.reads if not os.path.exists(_read_path(fill(r, unit)))]
    if missing:
        raise SystemExit(f"{unit.id} reads {', '.join(missing)}, which the data root does not hold (docs/reproduce.md, "
                         "\"Storage and configuration\": the benchmarks' truth)")


def check_made_by_run(unit):
    """Refuse a unit before it starts where a result of IDTrack it reads from another run (`Step.made_by_run`) does
    not state the commit of the IDTrack the run installs, or lacks the key its maker writes last: it would read an
    earlier tree's results, or a scoring not yet finished. In the exercise `standin` those results are the stand-in's,
    which states its label (`exercise.LABEL`) where IDTrack's state the commit."""
    if not unit.step.made_by_run:
        return
    from idtrack_reproducibility.experiments import exercise as EX
    from idtrack_reproducibility.experiments import fold as FO
    want = EX.LABEL if FO.exercise() == "standin" else installed_commit()
    bad, makers = [], []
    for path, mark, maker in unit.step.made_by_run:
        p = _read_path(fill(path, unit))
        info = {}
        if os.path.exists(p):
            with open(p) as fh:
                info = json.load(fh)
        got = info.get("commit")
        if not want or got != want or mark not in info:
            bad.append(f"{os.path.dirname(fill(path, unit))} (commit {got or 'none'}"
                       + ("" if mark in info else f", without the mark `{mark}` of its finished scoring") + ")")
            makers.append(maker)
    if bad:
        raise SystemExit(f"{unit.id} reads results of IDTrack made by another run that are not those of the IDTrack "
                         f"this run installs (commit {want or 'unknown'}): {'; '.join(bad)}. "
                         f"{'; '.join(dict.fromkeys(makers))} makes them: submit the unit again when it has ended and "
                         "no job of it is alive (docs/reproduce.md, \"Results of the families' runs\")")


def _read_path(r):
    loc, _, rest = r.partition("/")
    if loc in CFG.LOCATIONS:
        return os.path.join(getattr(CFG.get(), loc), rest)
    return os.path.join(CFG.get().root, r)


WAITED = ("stale", "incomplete")  # a unit waited for in these is run again first: its outputs are not the present ones


def waits_on_old(unit, us, memo=None, running=()):
    """The units a unit waits for (among `us`, but those in `running`, which run before it) whose outputs the present
    code did not make (`WAITED`): [(unit id, status, why)]. A unit reads what they made; its stamp would hold their
    stamps of now, so it would be current once they ran again, on their old outputs."""
    out = []
    for d in unit.after:
        if d in us and d not in running:
            st, why = status(us[d], us, memo)
            if st in WAITED:
                out.append((d, st, why))
    return out


def run_unit(unit, us, force=False, log=print, memo=None):
    """Run one unit unless it is current; returns `skipped` or `ran`. A unit that waits for a unit that is stale or
    incomplete is refused (`waits_on_old`), unless forced; a unit waited for that has outputs without a stamp (made by
    hand, as an exercise's stand-ins make answers) or none is no refusal."""
    import time
    st, _ = status(unit, us, memo)
    if st == "current" and not force:
        log(f"{unit.id}: current")
        return "skipped"
    old = [] if force else waits_on_old(unit, us, memo)
    if old:
        raise SystemExit(f"{unit.id} waits for " + "; ".join(f"{d} ({s}: {why})" for d, s, why in old)
                         + ": run that first (`idtrack-repro experiments run` without --only), or force it (--force)")
    check_reads(unit)
    check_made_by_run(unit)
    cmd = command(unit)
    if unit.step.force and (st in ("stale", "unstamped", "incomplete") or force):
        cmd.append(unit.step.force)  # outputs not made by the present code: written again, never reused
    log(f"{unit.id}: {shlex.join(cmd)}")
    t0 = time.monotonic()
    env = step_env(unit)
    os.makedirs(exp_root(unit.experiment), exist_ok=True)
    for p in (p for w in unit.step.writes for p in out_paths(unit, w)):  # its folders are there before it runs
        d = os.path.dirname(p.split("*")[0]) if "*" in p else os.path.dirname(p)
        if d.startswith(experiments_root()):
            os.makedirs(d, exist_ok=True)
    code, peak = run_measured(cmd, env)
    if code:
        raise SystemExit(f"{unit.id} failed (exit {code})")
    outs = outputs(unit)
    lacking = [w for w, ps in outs.items() if not ps]
    if lacking:
        raise SystemExit(f"{unit.id} ended without writing {', '.join(lacking)}")
    write_stamp(unit, us, time.monotonic() - t0, memo, peak=peak)
    log(f"{unit.id}: {time.monotonic() - t0:.1f} s, peak {peak / 2 ** 20:.2f} GiB")
    return "ran"


def run_measured(cmd, env):
    """(exit code, peak in KiB) of a command run to its end: the peak is the largest resident set of its process and of
    the processes it waited for, as the operating system reports it for that process when it ends (`wait4`): exact,
    where a sampled figure (the queue's accounting every 30 s) can miss a short peak. It is the largest of one process:
    for a command that runs several processes at once it is the largest of them, not their sum."""
    p = subprocess.Popen(cmd, env=env)
    try:
        _, status, usage = os.wait4(p.pid, 0)
    except BaseException:
        p.kill()
        p.wait()
        raise
    p.returncode = os.waitstatus_to_exitcode(status)
    return p.returncode, usage.ru_maxrss


def cmd_run(targets, only=False, force=False):
    sel = select(targets, only)
    us = select(targets) if only else sel  # a stamp rests on every unit a unit waits for, run here or not
    memo = {}
    for u in sel.values():
        run_unit(u, us, force, memo=memo)
        memo.clear()  # a unit just made changes what its dependants' stamps rest on
    return 0


def _hours(h):
    m = max(1, int(round(h * 60)))
    return f"{m // 60:02d}:{m % 60:02d}:00"


GPU_UNSET = "<gpu_partition>"  # a GPU step's partition where the configuration names none (a dry plan shows it)
PARTITION_UNSET = "<partition>"  # the jobs' partition where the configuration names none (a dry plan shows it)


def sbatch_line(unit, after_ids, log_dir, force=False):
    """The `sbatch` command of one unit: the job runs `idtrack-repro experiments run <unit> --only` with this package's
    Python, which runs the step in its own environment and writes its stamp (with `--force` where the submission was
    forced, so that the job runs a unit that is current too). Before it, the job checks the free space of the step's
    folder (`free_space.py`, `[jobs] min_free_gb`; 0 leaves the check out) and stops there, before the step writes
    anything and with no stamp written, where it is under the minimum."""
    cfg = CFG.get()
    e = _env_for("repro")
    exports = " ".join(f"{k}={shlex.quote(v)}" for k, v in sorted(e.items()))
    name = job_name(unit)
    s = unit.step
    if s.gpus:
        part = os.environ.get("IDTRACK_REPRO_GPU_PARTITION") or exp_settings().get("gpu_partition") or GPU_UNSET
        qos = os.environ.get("IDTRACK_REPRO_GPU_QOS") or exp_settings().get("gpu_qos", "")
        extra = [f"--gres=gpu:{s.gpus}"] + list(exp_settings().get("gpu_extra", []))
    else:
        part, qos, extra = cfg.slurm["partition"] or PARTITION_UNSET, cfg.slurm["qos"], cfg.slurm["extra"]
    cmd = ["sbatch", "--parsable", "-p", part]
    if qos:
        cmd += ["--qos", qos]
    cmd += ["-c", str(s.cores), "--mem", f"{max(1, int(-(-s.memory_gb // 1)))}G", "-t", _hours(s.hours),
            f"--job-name={name}", f"--output={log_dir}/%x_%j.out"] + extra
    if after_ids:
        cmd.append(f"--dependency=afterok:{':'.join(after_ids)}")
        cmd.append("--kill-on-invalid-dep=yes")
    run = f"{shlex.quote(cfg.python)} -m {PACKAGE}.cli experiments run {unit.id} --only"
    if force:
        run += " --force"
    min_gb = FS.min_free_gb()
    if min_gb:
        folder = shlex.quote(exp_root(unit.experiment))
        run = f"{shlex.quote(cfg.python)} -m {PACKAGE}.free_space {folder} {min_gb} && {run}"
    run = f"cd {shlex.quote(os.getcwd())} && {run}"
    cmd.append(f"--wrap=export {exports}; {run}")
    return cmd


def job_name(unit):
    """The name of a unit's job (`[jobs] name_prefix`, then `exp_` and the unit with `_` for `:`)."""
    return f"{CFG.get().name_prefix}exp_{unit.id.replace(':', '_')}"


QUEUED_STATES = "PENDING,RUNNING,CONFIGURING,COMPLETING,SUSPENDED,REQUEUED,REQUEUE_HOLD"  # a job that may still write


def queued_jobs():
    """The names of the user's jobs that are pending or running (one `squeue`)."""
    import getpass
    r = subprocess.run(["squeue", "-h", "-u", getpass.getuser(), "-t", QUEUED_STATES, "-o", "%j"],
                       capture_output=True, text=True)
    if r.returncode:
        raise SystemExit(f"squeue failed, so the jobs alive are not known: {r.stderr.strip()}")
    return {x.strip() for x in r.stdout.splitlines() if x.strip()}


def _waited_for(unit, us, submitted):
    """The submitted units `unit` waits for: those it waits for directly, and through each unit it waits for that is
    not submitted, those that one waits for, at any remove (in the order of `us`)."""
    seen, found, todo = set(), set(), list(unit.after)
    while todo:
        d = todo.pop()
        if d in seen:
            continue
        seen.add(d)
        if d in submitted:
            found.add(d)
        elif d in us:
            todo += us[d].after
    return [i for i in us if i in found]


def cmd_submit(targets, only=False, force=False, dry=False, out=print):
    """Each unit that is not current as a Slurm job, after the jobs of the units it waits for (`afterok`), at any
    remove: with `--only`, through the units left out of the submission too (`_waited_for`), so that a unit never
    starts before a submitted unit whose outputs reach it through one that is not submitted. Decided
    before any job is submitted, each a refusal of the whole submission unless forced: a unit that waits for a unit
    outside the submission that is stale or incomplete (`waits_on_old`: it would run on that unit's old outputs), and
    a unit with a job of its name pending or running (`queued_jobs`; a submission again after a job was stopped while
    others of the chain still run: two jobs would write one output). A run of record refuses an exercise of the fold
    (`fold.record_problems`)."""
    from idtrack_reproducibility.experiments import fold as FO
    refused = FO.record_problems()
    if refused:
        raise SystemExit("; ".join(refused))
    sel = select(targets, only)
    us = select(targets) if only else sel
    memo = {}
    todo = []
    for i, u in sel.items():
        if not force and status(u, us, memo)[0] == "current":
            out(f"# {i}: current")
            continue
        todo.append(i)
    if not force:
        old = [f"{i} waits for {d} ({s}: {why})" for i in todo for d, s, why in waits_on_old(sel[i], us, memo, todo)]
        if old:
            raise SystemExit("; ".join(old) + ": submit it with what it waits for (without --only), or force it "
                             "(--force)")
    lines = {i: sbatch_line(sel[i], [], os.path.join(exp_root(sel[i].experiment), "logs"), force) for i in todo}
    if not dry:
        if any(PARTITION_UNSET in x for x in lines.values()):
            raise SystemExit("jobs go to Slurm: name their partition in [jobs.slurm] partition (or the variable "
                             "IDTRACK_REPRO_SLURM_PARTITION)")
        gpu = [i for i, x in lines.items() if GPU_UNSET in x]
        if gpu:
            raise SystemExit(f"{gpu[0]} needs a GPU: name its partition in [experiments] gpu_partition (or the "
                             "variable IDTRACK_REPRO_GPU_PARTITION), with gpu_qos and gpu_extra where the cluster "
                             "asks for them")
        if not force:
            alive = queued_jobs()
            busy = [f"{i} ({job_name(sel[i])})" for i in todo if job_name(sel[i]) in alive]
            if busy:
                raise SystemExit("a job of the same name is pending or running for " + ", ".join(busy) + ": submit "
                                 "again when it has ended (`squeue`), or force it (--force)")
    ids, n = {}, 0
    for i in todo:
        u = sel[i]
        after = [ids[d] for d in _waited_for(u, us, ids)]
        log_dir = os.path.join(exp_root(u.experiment), "logs")
        line = sbatch_line(u, after, log_dir, force)
        n += 1
        if dry:
            ids[i] = f"dry_{n}"
            out(shlex.join(line))
            continue
        os.makedirs(log_dir, exist_ok=True)
        r = subprocess.run(line, capture_output=True, text=True)
        if r.returncode:
            raise SystemExit(f"sbatch refused {i}: {r.stderr.strip()}")
        ids[i] = r.stdout.strip().split(";")[0]
        out(f"{i}\t{ids[i]}")
    out(f"# {n} jobs{' (dry: nothing submitted)' if dry else ''}")
    return 0


# --- plan, stale, publish ----------------------------------------------------------------------------------------


def plan_rows(targets=None):
    us = select(targets) if targets else units()
    rows = []
    for i, u in us.items():
        s = u.step
        rows.append(dict(unit=i, experiment=u.experiment, step=s.name, organism=u.organism or "",
                         what=s.what, command=shlex.join(command(u, symbolic=True)),
                         writes=[fill(w, u, symbolic=True) for w in s.writes], after=list(u.after),
                         cores=s.cores, memory_gb=s.memory_gb, hours=s.hours, gpus=s.gpus, fetches=s.fetches,
                         package=s.package, env=s.env, reads=list(s.reads),
                         made_by_run=[fill(m[0], u, symbolic=True) for m in s.made_by_run], measured=s.measured))
    return rows


def step_rows(names=None):
    """One row per step (not per organism): the documents' tables."""
    decl = all_steps(names)
    rows = []
    for exp, steps in decl.items():
        for s in steps:
            u = Unit(exp, s, "{organism}" if s.organisms else None)
            orgs = ", ".join(s.organisms)
            cmd = shlex.join(command(Unit(exp, s), symbolic=True)).replace("'", "")
            rows.append(dict(experiment=exp, step=s.name, what=s.what, command=cmd, organisms=orgs,
                             writes=[fill(w, u, symbolic=True) for w in s.writes],
                             after=list(s.after), cores=s.cores, memory_gb=s.memory_gb, hours=s.hours,
                             gpus=s.gpus, fetches=s.fetches, package=s.package, env=s.env))
    return rows


def _num(x):
    return f"{x:g}"


def markdown(names=None, with_experiment=True):
    """The table of steps (docs/reproduce.md and each experiment's "Reproduce")."""
    head = (["experiment"] if with_experiment else []) + ["step", "what", "command", "writes", "after",
                                                           "cores, memory, time limit", "needs"]
    out = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    for r in step_rows(names):
        if names and r["experiment"] == "idtrack" and "idtrack" not in names:
            continue
        needs = ", ".join(x for x, y in (("network", r["fetches"]), ("IDTrack", r["package"]),
                                         (f"{r['gpus']} GPU", r["gpus"])) if y)
        if r["env"] not in ("repro", "idtrack"):
            needs = ", ".join(filter(None, [needs, f"environment `{r['env']}`"]))
        if "{tables_source}" in r["command"]:  # a released graph comes without the tables it was built from
            needs = ", ".join(filter(None, [needs, "Ensembl's tables (`tables_source`)"]))
        cmd = f"`{r['command']}`" + (f" (per organism: {r['organisms']})" if r["organisms"] else "")
        cells = ([f"`{r['experiment']}`"] if with_experiment else []) + [
            r["step"], r["what"], cmd, ", ".join(f"`{w}`" for w in r["writes"]) or "",
            ", ".join(f"`{a}`" for a in r["after"]), f"{r['cores']}, {_num(r['memory_gb'])} GB, {_num(r['hours'])} h",
            needs]
        out.append("| " + " | ".join(c.replace("|", "\\|") for c in cells) + " |")
    return "\n".join(out)


def totals(names=None):
    """Core hours and memory asked (the sum of the units' limits), the longest chain of time limits, the disk the
    experiments declare (DISK_GB: their stores and derived files as measured)."""
    us = select(names) if names else units()
    core_h = sum(u.step.cores * u.step.hours for u in us.values())
    gpu_h = sum(u.step.gpus * u.step.hours for u in us.values())
    longest = {}
    for i, u in us.items():
        longest[i] = u.step.hours + max((longest[d] for d in u.after if d in longest), default=0)
    exps = sorted({u.experiment for u in us.values()})
    disk = {e: getattr(declaration(e), "DISK_GB", 0.0) for e in exps}
    return dict(units=len(us), core_hours=round(core_h, 1), gpu_hours=round(gpu_h, 1), wall_hours=round(max(longest.values(), default=0), 1),
                largest_memory_gb=max((u.step.memory_gb for u in us.values()), default=0),
                disk_gb=round(sum(disk.values()), 2), disk_by_experiment=disk,
                network=sorted({u.id for u in us.values() if u.step.fetches}),
                package=sorted({u.id for u in us.values() if u.step.package}))


# The cost of `idtrack-repro paper all` (step 7 of docs/reproduce.md, "The complete order"), as measured.
PAPER_COST = ("Step 7, with the paper's figures and numbers of 2026-11-30 (two figures, one table), took 33 s and "
              "under 0.1 GB on 2 cores; step 8 adds the manuscript's three PDFs and its checks.")


def totals_markdown(names=None):
    t = totals(names)
    by = ", ".join(f"{e} {_num(g)} GB" for e, g in t["disk_by_experiment"].items() if g)
    gpu = f" and {_num(t['gpu_hours'])} GPU hours" if t["gpu_hours"] else ""
    return (f"In all: {t['units']} jobs; at most {_num(t['core_hours'])} core hours (the sum of the jobs' cores times "
            f"their time limits){gpu}; the longest chain of dependent jobs {_num(t['wall_hours'])} hours of time limits; the "
            f"largest job {_num(t['largest_memory_gb'])} GB of memory; {_num(t['disk_gb'])} GB of disk ({by}; IDTrack's "
            f"graphs beside them); {len(t['network'])} jobs need the network, {len(t['package'])} read IDTrack's answers.")


def sources_markdown(names=None):
    """The sources of every experiment and whether they can be fetched again byte for byte (`SOURCES`), with the files
    and bytes the committed manifests list of each."""
    from idtrack_reproducibility.experiments import sources as SO
    out = ["| experiment | source | fetched again | why | files | MB |", "|---|---|---|---|---:|---:|"]
    for n in names or experiment_names():
        rows = SO.read_manifest(n) or []
        for pat, source, repro, why in getattr(declaration(n), "SOURCES", ()):
            mine = [r for r in rows if r["source"] == source]
            word = "exact" if repro == "exact" else "from the stored responses only"
            out.append(f"| {n} | {source} (`{pat}`) | {word} | {why} | {len(mine):,} | "
                       f"{sum(int(r['bytes']) for r in mine) / 1e6:,.1f} |")
    ins = [(n, f, what) for n in (names or experiment_names()) for f, what in getattr(declaration(n), "INPUTS", {}).items()]
    if ins:
        out += ["", "Inputs read by hand from stored texts, committed with the code and made by no step (`INPUTS`):", ""]
        out += [f"- {n}: `src/{PACKAGE}/experiments/{n}/{f}`: {what}" for n, f, what in ins]
    return "\n".join(out)


def sealed_markdown(names=None):
    """The files that hold IDTrack's outcomes on the sealed half (`SEALED`), each with the step that writes it and what
    the opening does with it (`publish --sealed`): a table is published into the repository, a record
    (`SEALED_RECORDS`) is kept in the data root. They exist, and no table publishes them until the fold is opened."""
    out = ["| experiment | file | written by | what it holds | at the opening |", "|---|---|---|---|---|"]
    for n in names or experiment_names():
        decl = declaration(n)
        records = sealed_records(n)
        for pat, what in getattr(decl, "SEALED", {}).items():
            steps = [s.name for s in decl.STEPS if any(fnmatch.fnmatch(pat, w) for w in s.writes)]
            kept = "kept in the data root" if pat in records else "published"
            out.append(f"| {n} | `{pat}` | {', '.join(f'`{x}`' for x in steps)} | {what} | {kept} |")
    return "\n".join(out)


DOC_BEGIN, DOC_END = "<!-- steps: {} (generated by `idtrack-repro experiments plan --markdown`; do not edit) -->", \
    "<!-- end of steps -->"


def doc_blocks():
    """{document: (experiments named, the table it must hold)}: docs/reproduce.md the whole table, and each
    experiment's document its own rows."""
    out = {os.path.join("docs", "reproduce.md"): ("all", markdown() + "\n\n" + totals_markdown()),
           os.path.join("docs", "reproduce.md") + "#sources": ("sources", sources_markdown()),
           os.path.join("docs", "reproduce.md") + "#sealed": ("sealed", sealed_markdown()),
           os.path.join("docs", "reproduce.md") + "#cost": ("cost", "The cost of 4 and 5: " + totals_markdown()[0].lower()
                                                           + totals_markdown()[1:] + " " + PAPER_COST)}
    for n in experiment_names():
        out[os.path.join("docs", "experiments", f"{n}.md")] = (n, markdown([n], with_experiment=False))
    return out


def doc_differences(write=False):
    """The documents whose generated table differs from the declaration (writes them with `write`)."""
    import re
    diffs = []
    for rel, (key, table) in doc_blocks().items():
        rel = rel.split("#")[0]
        p = os.path.join(ROOT, rel)
        if not os.path.exists(p):
            diffs.append((rel, "no such document"))
            continue
        text = open(p, encoding="utf-8").read()
        begin = DOC_BEGIN.format(key)
        pat = re.compile(re.escape(begin) + r"\n(.*?)" + re.escape(DOC_END), re.S)
        m = pat.search(text)
        if not m:
            diffs.append((rel, f"no generated table (a line `{begin}`)"))
            continue
        if m.group(1) != table + "\n":
            diffs.append((rel, "its table differs from the declaration"))
            if write:
                text = text[:m.start(1)] + table + "\n" + text[m.end(1):]
                with open(p, "w", encoding="utf-8") as fh:
                    fh.write(text)
    return diffs


def cmd_plan(targets, as_json=False, as_markdown=False, write_docs=False, out=print):
    if write_docs:
        for rel, why in doc_differences(write=True):
            out(f"{rel}: {why}" + ("" if "differs" not in why else " (written)"))
        return 0
    if as_markdown:
        out(markdown(sorted({t.split(":")[0] for t in targets}) if targets else None))
        return 0
    rows = plan_rows(targets)
    if as_json:
        out(json.dumps(dict(steps=rows, totals=totals(sorted({t.split(":")[0] for t in targets}) if targets else None)),
                       indent=1))
        return 0
    w = max(len(r["unit"]) for r in rows)
    for r in rows:
        flags = "".join(c for c, y in (("N", r["fetches"]), ("P", r["package"]), ("G", r["gpus"])) if y) or "-"
        out(f"{r['unit'].ljust(w)}  {r['cores']:>2} {_num(r['memory_gb']):>4}G {_num(r['hours']):>5}h  {flags:<3}  "
            f"{r['command']}")
    t = totals(sorted({x.split(":")[0] for x in targets}) if targets else None)
    out(f"# {t['units']} units; {t['core_hours']} core hours at most (the sum of the limits), the longest chain "
        f"{t['wall_hours']} h of limits; largest job {_num(t['largest_memory_gb'])} GB; disk {t['disk_gb']} GB; "
        f"N: needs the network, P: reads IDTrack's answers, G: needs a GPU")
    return 0


def cmd_stale(targets, out=print):
    us = select(targets) if targets else units()
    memo, n = {}, 0
    for i, u in us.items():
        st, why = status(u, us, memo)
        if st in ("current", "missing"):
            continue
        n += 1
        out(f"{i}\t{st}\t{why}")
    out(f"# {n} of {len(us)} units stale, unstamped or incomplete")
    return 0


def published_root():
    return os.path.join(ROOT, "results", "experiments")


PROV_COLS = ["file", "sha256", "experiment", "unit", "source", "source_sha256", "stamp", "made", "idtrack", "bytes",
             "kept", "content_sha256"]
"""The columns of `results/experiments/provenance.tsv` (docs/reproduce.md, "Checking the paper's numbers"): the
published path; the file's SHA-256; its experiment and the unit that wrote it; its place in the data root and the
SHA-256 there; the unit's stamp and when it was made; IDTrack's version where it rests on IDTrack's answers; its size
in bytes; where it is kept (`KEPT`); and, for a record kept in the data root, the SHA-256 of its content (a
compressed file's decompressed bytes), by which `publish --compare` compares it."""

KEPT = ("repository", "data")
"""Where a published file is kept: in the repository at its path, or, for a record of the sealed half
(`SEALED_RECORDS`), in the data root at its source alone."""

SEALED_TABLE_CEILING = 10_000_000
"""The largest file, in bytes (10 MB), that the opening copies into the repository: the sealed half's tables are well
under it (the largest a stated number reads is 6.4 MB), and a larger file to be copied is a record not declared as
one, which stops the opening (`_to_publish`) and is a problem of `check` under `results/experiments/sealed/`."""


SEALED_DIR = "sealed"  # results/experiments/sealed/<experiment>/: the sealed half's files, once the fold is opened
FOLD_LOG = "fold_log.tsv"  # results/experiments/fold_log.tsv: the fold's dated log (docs/fold.md)
FOLD_LOG_COLS = ["when", "event", "what", "idtrack", "experiment", "files"]
FOLD_EVENTS = ("declared", "corrected", "listed", "breach", "opened")
"""The events of the fold's log: a rule written before a result; a correction of what a declared rule or list says, or
of what the log lacked, the things it holds the same and no result read; the list of stated numbers with its SHA-256
(`paper.stated`), before the opening; a read outside the fold's rule, as it was; the opening of an experiment's sealed
half."""


def _is_sealed_file(rel):
    return rel.split(os.sep)[:3] == ["results", "experiments", SEALED_DIR]


def opened_before(label):
    """{experiment} whose sealed half the fold's log records as opened for IDTrack's version `label` (its `opened`
    rows; a `declared`, `corrected`, `listed` or `breach` row opens nothing)."""
    import csv
    p = os.path.join(published_root(), FOLD_LOG)
    if not os.path.exists(p):
        return set()
    with open(p) as fh:
        return {r["experiment"] for r in csv.DictReader(fh, delimiter="\t")
                if r["event"] == "opened" and r["idtrack"] == label}


def cmd_publish(names, out=print, sealed=False, compare=False, list_check=None):
    """Each experiment's headline tables (`PUBLISH`) and the files of the costs it measures (`COSTS`) copied into
    `results/experiments/<name>/`, a row each in `results/experiments/provenance.tsv`: the unit that wrote it, its
    source in the data root, the stamp. A source file that holds an absolute path stops it before anything is removed,
    copied or recorded (`_to_publish`).

    With `sealed`, the opening of the sealed half (docs/reproduce.md, "The sealed half"): of the files each experiment
    declares in `SEALED` (IDTrack's outcomes on the sealed units, which no published table holds), the tables are
    published into `results/experiments/sealed/<name>/` the same way, and the records (`SEALED_RECORDS`: line by line,
    one row per unit, line, gene, cell or question) are kept where they lie in the data root, each with its row of
    provenance (its path under `sealed/<name>/` as its name, its source, size and SHA-256, the SHA-256 of its content,
    kept `data`) and no copy. The opening is appended to the fold's dated log (`results/experiments/fold_log.tsv`: an
    `opened` row per experiment with when, IDTrack's version, the tables published and the records kept, after the
    `declared` rows written before any result). It is done once per version of IDTrack: an experiment the log already
    records as opened for this version is refused. The opening is the run of record's alone (`[data] of_record =
    true`, with none of `fold.record_problems`), and it is whole or nothing: every file is decided before any is
    removed, copied or recorded, and a problem (a pattern no step writes, a writer that is not current, a table to be
    copied that is larger than `SEALED_TABLE_CEILING`, a number of the list of stated numbers whose open twin does not
    give it in shape, `list_problems`) stops it with nothing changed. The check of the list is the paper's
    (`paper.numbers.twin_problems`), which no experiment's code imports: `list_check` is that check, called with the
    repository and the data root, handed in by the command `idtrack-repro experiments` (`cli.main`); an opening with
    none handed in is refused. Nothing is published from a data root made for an exercise of the fold
    (`fold.exercise`).

    With `compare` (a reader's road, with or without `sealed`) nothing is written: each file the present run would
    publish is said `same`, `differs` or `missing` against the file committed in `results/experiments/` (a compressed
    file compared by its decompressed bytes; a record kept in the data root, by the SHA-256 of its content against its
    committed row of provenance), with the problems that publishing would meet and the totals of each kind (files and
    bytes to the repository, records and bytes kept in the data root); it needs no run of record, and an opening the
    log records refuses nothing. A file of costs (`COSTS`) is said `measured` where the committed one is there, its
    bytes not compared: a measured time differs between two runs of the same code. The status is 0 only where every
    file is the same or measured and nothing is a problem."""
    import csv

    from idtrack_reproducibility.experiments import fold as FO
    if FO.exercise():
        raise SystemExit(f"the data root is made for the fold's exercise {FO.exercise()!r}: nothing of it is published")
    names = names or experiment_names()
    us = units()
    if sealed:
        names = [n for n in names if getattr(declaration(n), "SEALED", {})]
    if sealed and not compare:
        if not CFG.get().raw.get("data", {}).get("of_record"):
            raise SystemExit("the sealed half is opened by the run of record alone: its configuration says "
                             "[data] of_record = true (docs/fold.md)")
        refused = FO.record_problems()
        if refused:
            raise SystemExit("; ".join(refused))
        again = sorted(set(names) & opened_before(label()))
        if again:
            raise SystemExit(f"the fold's log records the sealed half of {', '.join(again)} as opened for IDTrack "
                             f"{label()} already ({os.path.join('results', 'experiments', FOLD_LOG)})")
    todo, problems, refused = _to_publish(names, us, sealed)
    if sealed:
        refused += list_problems(list_check)
    if compare:
        return _compare(todo, problems + refused, sealed, out)
    for p in problems + refused:
        out("problem: " + p)
    if refused or (sealed and problems):
        out(f"nothing published{', nothing opened' if sealed else ''}: {len(problems) + len(refused)} problems")
        return 1
    prov_p = os.path.join(published_root(), "provenance.tsv")
    old = []
    if os.path.exists(prov_p):
        with open(prov_p) as fh:
            old = [r for r in csv.DictReader(fh, delimiter="\t")
                   if r["experiment"] not in names or _is_sealed_file(r["file"]) != sealed]
    rows = []
    for n in names:
        for p in glob.glob(os.path.join(_dest(n, sealed), "**", "*"), recursive=True):
            if os.path.isfile(p):
                os.remove(p)  # publishing replaces
    for n, writer, pat, kept in todo:
        rows += _publish(n, writer, pat, _dest(n, sealed), us, kept)
    rows = sorted(old + rows, key=lambda r: r["file"])
    os.makedirs(published_root(), exist_ok=True)
    with open(prov_p + ".tmp", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=PROV_COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    os.replace(prov_p + ".tmp", prov_p)
    mine = [r for r in rows if r["experiment"] in names and _is_sealed_file(r["file"]) == sealed]
    out(f"{_kinds(mine)}{' (the sealed half)' if sealed else ''}; {len(problems)} problems")
    if sealed and not problems:
        log_p = os.path.join(published_root(), FOLD_LOG)
        new_log = not os.path.exists(log_p)
        when = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
        with open(log_p, "a", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=FOLD_LOG_COLS, delimiter="\t", lineterminator="\n")
            if new_log:
                w.writeheader()
            for n in names:
                ours = [r for r in mine if r["experiment"] == n]
                tables = sum(1 for r in ours if r["kept"] == "repository")
                w.writerow(dict(when=when, event="opened", idtrack=label(), experiment=n, files=len(ours),
                                what=f"the sealed half opened: {tables} tables published into the repository, "
                                     f"{len(ours) - tables} records kept in the data root"))
        out(f"the opening is written into {os.path.relpath(log_p, ROOT)}")
    return 1 if problems else 0


def _kinds(rows):
    """The files and bytes of provenance rows, by where they are kept: those published into the repository, and the
    records kept in the data root."""
    tables = [r for r in rows if r["kept"] == "repository"]
    records = [r for r in rows if r["kept"] == "data"]
    return (f"{len(tables)} files published into the repository ({sum(int(r['bytes']) for r in tables)} bytes), "
            f"{len(records)} records kept in the data root ({sum(int(r['bytes']) for r in records)} bytes)")


def _dest(n, sealed):
    """The published folder of an experiment's files: `results/experiments/<n>/`, or `sealed/<n>/` for its sealed
    half's."""
    return os.path.join(published_root(), SEALED_DIR, n) if sealed else os.path.join(published_root(), n)


def costs_of(n):
    """The files of the costs experiment `n` measures (`COSTS` of its declaration): published beside its headline
    tables, and compared by no byte, since a measured time differs between two runs of the same code."""
    return tuple(getattr(declaration(n), "COSTS", ()))


def _compare(todo, problems, sealed, out):
    """`publish --compare`: each file the present run would publish against the committed one (`cmd_publish`); a
    record kept in the data root, by the SHA-256 of its content against its committed row of provenance."""
    import csv

    from idtrack_reproducibility.experiments import adopt as AD
    prov_p = os.path.join(published_root(), "provenance.tsv")
    prov = {}
    if os.path.exists(prov_p):
        with open(prov_p) as fh:
            prov = {r["file"]: r for r in csv.DictReader(fh, delimiter="\t")}
    counts = dict(same=0, measured=0, differs=0, missing=0)
    kinds = dict(repository=[0, 0], data=[0, 0])
    for n, writer, pat, kept in todo:
        measured = not sealed and pat in costs_of(n)
        for f in _sources(writer, pat):
            committed = os.path.join(_dest(n, sealed), os.path.relpath(f, exp_root(n)))
            rel = os.path.relpath(committed, ROOT)
            if kept == "data":
                row = prov.get(rel)
                said = "missing" if not row or row.get("kept") != "data" else "same" \
                    if row["content_sha256"] == content_sha256(f) else "differs"
            else:
                said = "missing" if not os.path.isfile(committed) else "measured" if measured else "same" \
                    if AD.same_content(f, committed) else "differs"
            counts[said] += 1
            kinds[kept][0] += 1
            kinds[kept][1] += os.path.getsize(f)
            out(f"{said}\t{rel}" + ("\t(kept in the data root)" if kept == "data" else ""))
    for p in problems:
        out("problem: " + p)
    out(f"# {counts['same']} same, {counts['measured']} measured, {counts['differs']} differs, {counts['missing']} "
        f"missing; {len(problems)} problems")
    out(f"# to the repository: {kinds['repository'][0]} files, {kinds['repository'][1]} bytes; kept in the data root: "
        f"{kinds['data'][0]} records, {kinds['data'][1]} bytes")
    return 1 if problems or counts["differs"] or counts["missing"] else 0


def _sources(writer, pat):
    """The files of a published pattern that a unit made, in the data root."""
    src = out_path(writer, pat)
    return sorted(glob.glob(src)) if "*" in src else [src]


def list_problems(check):
    """The problems of the list of stated numbers that the opening cannot leave behind, since no list is logged after
    it (docs/fold.md): `check(repository, data root or None)` reads every sealed number in shape from its open twin
    (`paper.numbers.twin_problems`, handed in from outside the experiments' code). No cell of a sealed file is read.
    With no check handed in, that is itself the problem: the list is not left unchecked."""
    from pathlib import Path

    if check is None:
        return ["the list of stated numbers is not checked: no check of it was handed to the opening (the command "
                "`idtrack-repro experiments publish --sealed` hands it in)"]
    data = Path(CFG.get().root)
    return [f"the list of stated numbers: {p}" for p in check(Path(ROOT), data if data.is_dir() else None)]


def sealed_records(n):
    """The patterns of experiment `n`'s sealed files that are records (`SEALED_RECORDS`): kept in the data root when
    the fold is opened, never copied into the repository."""
    return tuple(getattr(declaration(n), "SEALED_RECORDS", ()))


def _to_publish(names, us, sealed):
    """([(experiment, writer, pattern, kept)] that the present run publishes, [problem], [refusal]): each declared
    pattern (`PUBLISH` and `COSTS`, or `SEALED` with `sealed`) by every unit that writes it (each organism's, where its
    step fans out), kept in the repository or, for a record of the sealed half (`SEALED_RECORDS`), in the data root.
    A pattern no step writes, and a writer that is not current, is a problem. A source file that holds an absolute
    path (`absolute_paths`, named by its line alone: a file of the machine that made it, which goes neither into the
    repository nor into the data's deposit), and a sealed file to be copied into the repository that is larger than
    `SEALED_TABLE_CEILING`, is a refusal: it stops every publishing, the headline tables' too, with nothing changed.
    Each source is read once."""
    todo, problems, refused, memo, scanned = [], [], [], {}, set()
    for n in names:
        decl = declaration(n)
        records = sealed_records(n) if sealed else ()
        for pat in (getattr(decl, "SEALED", {}) if sealed else tuple(getattr(decl, "PUBLISH", ())) + costs_of(n)):
            kept = "data" if pat in records else "repository"
            writers = writers_of(n, pat, us)
            if not writers:
                problems.append(f"{n}: {pat} is written by no declared step")
            for writer in writers:
                st, why = status(writer, us, memo)
                if st != "current":
                    problems.append(f"{n}: {pat} is not current ({writer.id}: {st} {why})")
                    continue
                todo.append((n, writer, pat, kept))
                for f in _sources(writer, pat):
                    rel = os.path.relpath(f, exp_root(n))
                    if sealed and kept == "repository" and os.path.getsize(f) > SEALED_TABLE_CEILING:
                        refused.append(f"{n}: {rel} is to be copied into the repository and holds "
                                       f"{os.path.getsize(f)} bytes, over the ceiling of {SEALED_TABLE_CEILING}: a "
                                       "record is declared in SEALED_RECORDS and kept in the data root")
                    if os.path.realpath(f) in scanned:
                        continue
                    scanned.add(os.path.realpath(f))
                    for line, _ in absolute_paths(f)[:1]:
                        refused.append(f"{n}: {rel}:{line} holds an absolute path (a file of the machine that made "
                                       "it)")
    return todo, problems, refused


def reads_package(unit, us):
    """Whether a unit or a unit it waits for, transitively, reads IDTrack's answers (a step declared `package`). A file
    whose writer does not is independent of IDTrack (docs/fold.md, "The exercises of the sealed code")."""
    seen, todo = set(), [unit.id]
    while todo:
        i = todo.pop()
        if i in seen or i not in us:
            continue
        seen.add(i)
        if us[i].step.package:
            return True
        todo += us[i].after
    return False


def writers_of(n, pat, us):
    """The units of experiment `n` whose declared outputs hold the published path `pat` (one per organism where the
    step fans out and the path names `{organism}`; else the first)."""
    out = []
    for u in us.values():
        if u.experiment != n:
            continue
        if any(fnmatch.fnmatch(fill(pat, u, symbolic=True), fill(w, u, symbolic=True)) for w in u.step.writes):
            out.append(u)
            if "{organism}" not in pat:
                break
    return out


def _publish(n, writer, pat, dest, us, kept="repository"):
    """Copy the files of `pat` that `writer` made into `dest`, or, for a record kept in the data root (`kept` "data"),
    copy nothing; their provenance rows."""
    import shutil
    rec = read_stamp(writer)
    rows = []
    for f in _sources(writer, pat):
        rel_src = os.path.relpath(f, exp_root(n))
        target = os.path.join(dest, rel_src)
        if kept == "data":
            sha, content = sha256_file(f), content_sha256(f)
        else:
            os.makedirs(os.path.dirname(target), exist_ok=True)
            shutil.copyfile(f, target)
            sha, content = sha256_file(target), ""
        rows.append(dict(file=os.path.relpath(target, ROOT), sha256=sha, experiment=n, unit=writer.id,
                         source=os.path.relpath(f, CFG.get().root) if f.startswith(CFG.get().root) else
                         os.path.join("experiments", n, rel_src),
                         source_sha256=sha, stamp=rec["stamp"], made=rec["made"],
                         idtrack=label() if reads_package(writer, us) else "", bytes=os.path.getsize(f), kept=kept,
                         content_sha256=content))
    return rows


def content_sha256(path):
    """The SHA-256 of a file's content: a gzip-compressed file's decompressed bytes (its compressed bytes hold the time
    it was written), any other file's bytes."""
    import gzip
    if not path.endswith(".gz"):
        return sha256_file(path)
    h = hashlib.sha256()
    with gzip.open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


# An absolute path of a file system, at the start of a value: a `/` after a line's start, a blank, a quote, a
# backtick, `=`, `:`, a bracket, a brace, an angle bracket, `*` or a separator (so in Markdown's code, links and
# emphasis, and in a tag), followed by folders (an address's `//` and a word's `and/or` are not one).
ABSOLUTE_PATH = re.compile(r"(?:^|[\s\"'`=:(,\[{<>*;|])(/(?:[A-Za-z0-9_.+~-]+/)+[A-Za-z0-9_.+~-]*)")
ABSOLUTE_PATH_IN_LINES = re.compile(ABSOLUTE_PATH.pattern, re.M)


def absolute_paths(path):
    """The (line, path) of every line that holds an absolute path in a file (a gzip-compressed one read through; the
    first such path of each line), its bytes read as UTF-8 with every byte that is not UTF-8 replaced, so that such a
    byte hides nothing after it; none in a file that cannot be read. The file is read in large pieces, each searched
    whole, so that a file of many gigabytes is read at the speed of its decompression."""
    import gzip
    out, line, rest = [], 1, ""
    try:
        with (gzip.open if path.endswith(".gz") else open)(path, "rt", encoding="utf-8", errors="replace") as fh:
            for piece in iter(lambda: fh.read(_PIECE), ""):
                text = rest + piece
                cut = text.rfind("\n") + 1  # whole lines now, the last partial one with the next piece
                rest = text[cut:]
                out += _paths_in(text[:cut], line)
                line += text.count("\n", 0, cut)
            out += _paths_in(rest, line)
    except (OSError, EOFError):
        return []
    return out


_PIECE = 1 << 24
"""The characters `absolute_paths` reads at once."""


def _paths_in(text, first):
    """(line, path) of the first absolute path of each line of `text`, whose first line is numbered `first`."""
    found, at, line = [], 0, first
    for m in ABSOLUTE_PATH_IN_LINES.finditer(text):
        line += text.count("\n", at, m.start(1))
        at = m.start(1)
        if not found or found[-1][0] != line:
            found.append((line, m.group(1)))
    return found


def check_published(problems, skipped=None):
    """`idtrack-repro check`: every file of results/experiments/ has its provenance row with its sha256 and size (the
    provenance table and the fold's log apart: the log is no published table, and has its columns and events), every
    file of `sealed/<experiment>/` and every record of the sealed half kept in the data root has the `opened` row of
    its experiment for the IDTrack version of its provenance row, no file under `sealed/` is larger than
    `SEALED_TABLE_CEILING`, and no published file holds an absolute path (a file of the machine that made it). A
    record kept in the data root (`kept` "data") is no file of the repository: where the data root is present it is
    there, at its source, with its size and SHA-256; where it is not, its check is counted as skipped."""
    import csv
    skipped = [] if skipped is None else skipped
    root = published_root()
    if not os.path.isdir(root):
        return
    for p in sorted(glob.glob(os.path.join(root, "**", "*"), recursive=True)):
        if os.path.isfile(p):
            for i, found in absolute_paths(p)[:1]:
                problems.append(("experiments", f"{os.path.relpath(p, ROOT)}:{i}", f"an absolute path: {found!r}"))
            if _is_sealed_file(os.path.relpath(p, ROOT)) and os.path.getsize(p) > SEALED_TABLE_CEILING:
                problems.append(("experiments", os.path.relpath(p, ROOT), f"{os.path.getsize(p)} bytes under sealed/, "
                                 f"over the ceiling of {SEALED_TABLE_CEILING}: a record is kept in the data root"))
    log_p = os.path.join(root, FOLD_LOG)
    if os.path.exists(log_p):
        rel = os.path.relpath(log_p, ROOT)
        with open(log_p, newline="") as fh:
            rd = csv.reader(fh, delimiter="\t")
            if next(rd, None) != FOLD_LOG_COLS:
                problems.append(("experiments", rel, f"the fold's log has not the columns {FOLD_LOG_COLS}"))
            else:
                was_opened = False
                for i, r in enumerate(rd, 2):
                    if len(r) != len(FOLD_LOG_COLS) or r[1] not in FOLD_EVENTS or not r[0] or not r[2]:
                        problems.append(("experiments", f"{rel}:{i}", "a row of the fold's log without its when, "
                                         f"its event ({', '.join(FOLD_EVENTS)}) or what it says"))
                    elif r[1] == "listed" and was_opened:
                        problems.append(("experiments", f"{rel}:{i}", "a row `listed` after the opening: the list of "
                                         "stated numbers is fixed once a sealed half is opened"))
                    elif r[1] == "declared" and was_opened:
                        problems.append(("experiments", f"{rel}:{i}", "a row `declared` after the opening: a rule "
                                         "is declared before any outcome it bears on is read"))
                    was_opened = was_opened or (len(r) > 1 and r[1] == "opened")
    prov_p = os.path.join(root, "provenance.tsv")
    prov = {}
    if os.path.exists(prov_p):
        with open(prov_p) as fh:
            rd = csv.DictReader(fh, delimiter="\t")
            if rd.fieldnames != PROV_COLS:
                problems.append(("experiments", os.path.relpath(prov_p, ROOT), f"not the columns {PROV_COLS}"))
                return
            prov = {r["file"]: r for r in rd}
    for p in glob.glob(os.path.join(root, "**", "*"), recursive=True):
        if not os.path.isfile(p) or p in (prov_p, os.path.join(root, FOLD_LOG)):
            continue
        rel = os.path.relpath(p, ROOT)
        if rel not in prov:
            problems.append(("experiments", rel, "not published by `idtrack-repro experiments publish` (no provenance row)"))
        elif prov[rel]["kept"] != "repository":
            problems.append(("experiments", rel, "a file of the repository whose provenance row says it is kept in "
                             f"the data root ({prov[rel]['kept']!r})"))
        elif prov[rel]["sha256"] != sha256_file(p) or prov[rel]["bytes"] != str(os.path.getsize(p)):
            problems.append(("experiments", rel, "edited after it was published (sha256 or size differs from its "
                             "provenance)"))
    records = []
    for rel, r in prov.items():
        if r["kept"] not in KEPT:
            problems.append(("experiments", "results/experiments/provenance.tsv",
                             f"row of {rel}: kept {r['kept']!r}, not one of {', '.join(KEPT)}"))
        elif r["kept"] == "data":
            records.append((rel, r))
        elif not os.path.exists(os.path.join(ROOT, rel)):
            problems.append(("experiments", "results/experiments/provenance.tsv", f"row of a missing file: {rel}"))
    for rel, r in records:
        if not _is_sealed_file(rel):
            problems.append(("experiments", rel, "kept in the data root, but no file of the sealed half: only a "
                             "record of the sealed half is kept there"))
    data = CFG.get().root
    if records and not os.path.isdir(data):
        skipped.append(f"experiments: {len(records)} records of the sealed half kept in the data root: no data root "
                       "to check them in")
    elif records:
        for rel, r in records:
            p = os.path.join(data, r["source"])
            if not os.path.isfile(p):
                problems.append(("experiments", rel, f"kept in the data root, and not there ({r['source']})"))
            elif str(os.path.getsize(p)) != r["bytes"] or sha256_file(p) != r["sha256"]:
                problems.append(("experiments", rel, f"kept in the data root, and its file there ({r['source']}) "
                                 "differs from its provenance (size or sha256)"))
    opened = {}
    for rel, r in sorted(prov.items()):  # a sealed file is published by the opening alone, which the log records
        if not _is_sealed_file(rel) or (r["kept"] == "repository" and not os.path.exists(os.path.join(ROOT, rel))):
            continue
        version = r["idtrack"]
        if version not in opened:
            opened[version] = opened_before(version)
        if r["experiment"] not in opened[version]:
            problems.append(("experiments", rel, "a file of the sealed half with no `opened` row of "
                             f"{r['experiment']} for IDTrack {version or '(none)'} in {FOLD_LOG}"))


def check_declarations(problems):
    """`idtrack-repro check`: every experiment declares its steps, every experiment with sealed files says which of
    them are records (`SEALED_RECORDS`, each a pattern of its `SEALED`), and every document holds its generated
    table."""
    for n in experiment_names():
        if not os.path.exists(os.path.join(HERE, n, "steps.py")):
            problems.append(("experiments", n, f"no steps.py (src/{PACKAGE}/experiments/{n}/steps.py)"))
            continue
        for f in getattr(declaration(n), "INPUTS", {}):
            if not os.path.exists(os.path.join(HERE, n, f)):
                problems.append(("experiments", n, f"its input {f} (INPUTS) is not in the package"))
        sealed = getattr(declaration(n), "SEALED", {})
        if sealed and not hasattr(declaration(n), "SEALED_RECORDS"):
            problems.append(("experiments", n, "declares SEALED and not which of its files are records "
                             "(SEALED_RECORDS)"))
        for pat in sealed_records(n):
            if pat not in sealed:
                problems.append(("experiments", n, f"its record {pat} (SEALED_RECORDS) is no pattern of its SEALED"))
    try:
        units()
    except SystemExit as e:
        problems.append(("experiments", "steps", str(e)))
        return
    for rel, why in doc_differences():
        problems.append(("experiments", rel, why + " (`idtrack-repro experiments plan --write-docs`)"))


# --- the command -------------------------------------------------------------------------------------------------


def peek(path):
    """(header, rows) of a file, its only parts a sealed file may be opened for: a table's (text, gzipped or Parquet)
    column names and number of rows, a JSON file's top-level keys (and the number of its items where it is a list), a
    JSON Lines file's keys of its first record and its number of records (never a value of a record)."""
    import gzip
    if path.endswith(".parquet"):
        import pyarrow.parquet as pq
        meta = pq.ParquetFile(path).metadata
        return "\t".join(meta.schema.names), meta.num_rows
    opener = gzip.open if path.endswith(".gz") else open
    if path.endswith((".json", ".json.gz")):
        with opener(path, "rt") as fh:
            doc = json.load(fh)
        return ("\t".join(sorted(doc)), None) if isinstance(doc, dict) else ("", len(doc))
    if path.endswith((".jsonl", ".jsonl.gz")):
        with opener(path, "rt") as fh:
            first = fh.readline()
            n = (1 if first.strip() else 0) + sum(1 for line in fh if line.strip())
        doc = json.loads(first) if first.strip() else {}
        return "\t".join(sorted(doc)) if isinstance(doc, dict) else "", n
    with opener(path, "rt", newline="") as fh:
        head = fh.readline().rstrip("\r\n")
        return head, sum(1 for _ in fh)


def cmd_peek(paths, out=print):
    for p in paths:
        head, n = peek(p)
        out(f"{p}\n  header: {head}\n  rows: {'' if n is None else n}")
    return 0


def main(argv=None, list_check=None):
    """The experiments' commands; `list_check` is the paper's check of the list of stated numbers that the opening
    of the sealed half needs (`cmd_publish`), handed in by `idtrack-repro experiments` (`cli.main`)."""
    argv = sys.argv[1:] if argv is None else list(argv)
    if argv[:1] == ["exercise"]:  # its own commands (experiments/exercise.py)
        from idtrack_reproducibility.experiments import exercise as EX
        return EX.main(argv[1:])
    ap = argparse.ArgumentParser(prog="idtrack-repro experiments", description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("plan", help="every step with its command, outputs, dependencies and limits")
    p.add_argument("targets", nargs="*")
    p.add_argument("--json", action="store_true")
    p.add_argument("--markdown", action="store_true")
    p.add_argument("--write-docs", action="store_true", help="write the generated tables into the documents")
    for name, h in (("run", "run the steps here, in dependency order"),
                    ("submit", "submit the steps as Slurm jobs chained by their dependencies")):
        p = sub.add_parser(name, help=h)
        p.add_argument("targets", nargs="*")
        p.add_argument("--only", action="store_true", help="the named steps alone, not what they wait for")
        p.add_argument("--force", action="store_true", help="run current steps too")
        if name == "submit":
            p.add_argument("--dry", action="store_true", help="print every sbatch line, submit nothing")
    p = sub.add_parser("fetch", help="every source of the experiments, checked against the committed manifests")
    p.add_argument("experiments", nargs="*")
    p.add_argument("--compare", action="store_true", help="compare the stores with the manifests only, fetch nothing")
    p.add_argument("--seed", action="store_true",
                   help="take from the mirror (IDTRACK_REPRO_RAW_MIRROR) what each store lacks, then compare; "
                        "run no step")
    p = sub.add_parser("misses", help="what the steps that fetch would still ask, run with the network closed in a "
                                      "scratch root (a link farm of the stores)")
    p.add_argument("targets", nargs="*")
    p.add_argument("--scratch", default=None, help="the folder the scratch root is made in (default: the temporary one)")
    p.add_argument("--without", action="append", default=[],
                   help="a path of the data root (`<location>/<path>`, wildcards allowed) left out of the scratch root")
    p = sub.add_parser("stale", help="stored results that the present code and inputs did not compute")
    p.add_argument("targets", nargs="*")
    p = sub.add_parser("publish", help="the experiments' headline tables into results/experiments/")
    p.add_argument("experiments", nargs="*")
    p.add_argument("--sealed", action="store_true",
                   help="open the sealed half: publish each experiment's SEALED files and write the fold's log")
    p.add_argument("--compare", action="store_true",
                   help="write nothing: say per file the present run would publish whether the committed file is "
                        "the same, differs or is missing")
    p = sub.add_parser("lineages", help="whether every gene id of the stored runs keeps its lineage unit and half at "
                                        "the target release (docs/fold.md)")
    p.add_argument("--organism", action="append", default=[])
    p.add_argument("--stored", default=None, help="the experiments location of the stored runs (default: the "
                                                   "configured one)")
    p = sub.add_parser("sources", help="write an experiment's committed manifest from its store")
    p.add_argument("experiment")
    p.add_argument("--store", default=None, help="the store's folder (default <experiments>/<experiment>/raw)")
    p = sub.add_parser("adopt", help="write a stamped run's stamps into the store where the outputs are the same")
    p.add_argument("targets", nargs="*")
    p.add_argument("--from", dest="source", default=None, help="the experiments location (or data root) of the run")
    p.add_argument("--dry-run", action="store_true", help="print each unit's class and what differs, write nothing")
    p.add_argument("--take-derived", action="store_true",
                   help="where a unit's stamp matches and outputs differ, copy the run's outputs (never raw/)")
    p = sub.add_parser("sealed-peek", help="a file's header (column names, a JSON file's keys) and row count, and nothing "
                                          "else: all a sealed file is opened for (docs/fold.md)")
    p.add_argument("files", nargs="+")
    sub.add_parser("exercise", help="the fold's exercises of the sealed code: build, units, check (docs/fold.md)")
    p = sub.add_parser("set-aside", help="what a run does not start from, listed; moved whole into <data>/earlier/ "
                                         "(--move), and put back (--restore)")
    p.add_argument("--only", action="append", default=[], help="an experiment's folder to act on (repeatable)")
    p.add_argument("--without", action="append", default=[], help="an experiment's folder left out (repeatable)")
    p.add_argument("--move", dest="move_root", default=None, metavar="DATA_ROOT",
                   help="move: the real path of the configured data root, named by the one who runs it")
    p.add_argument("--restore", default=None, metavar="FOLDER", help="put back the moves of <data>/earlier/<time>")
    a = ap.parse_args(argv)
    if a.cmd not in ("plan", "sealed-peek"):  # every command that reads or writes the data root
        from idtrack_reproducibility.experiments import fold as FO
        FO.exercise()  # a data root made for an exercise runs under its exercise's configuration alone
    if a.cmd == "plan":
        return cmd_plan(a.targets, a.json, a.markdown, a.write_docs)
    if a.cmd == "run":
        return cmd_run(a.targets, a.only, a.force)
    if a.cmd == "submit":
        return cmd_submit(a.targets, a.only, a.force, a.dry)
    if a.cmd == "stale":
        return cmd_stale(a.targets)
    if a.cmd == "publish":
        return cmd_publish(a.experiments, sealed=a.sealed, compare=a.compare, list_check=list_check)
    if a.cmd == "sealed-peek":
        return cmd_peek(a.files)
    if a.cmd == "lineages":
        from idtrack_reproducibility.experiments import lineage_check as LC
        return LC.cmd_lineages(a.organism, a.stored)
    if a.cmd == "misses":
        from idtrack_reproducibility.experiments import misses as MI
        return MI.cmd_misses(a.targets, a.scratch, a.without)
    if a.cmd == "set-aside":
        from idtrack_reproducibility.experiments import set_aside as SA
        if a.restore and not a.move_root:
            raise SystemExit("--restore needs --move <real path of the data root>")
        return SA.cmd_set_aside(a.only, a.without, a.move_root, a.restore)
    if a.cmd == "adopt":
        from idtrack_reproducibility.experiments import adopt as AD
        return AD.cmd_adopt(a.targets, a.source, dry=a.dry_run, take_derived=a.take_derived)
    from idtrack_reproducibility.experiments import sources as SO
    if a.cmd == "fetch":
        return SO.cmd_fetch(a.experiments or experiment_names(), compare_only=a.compare, seed_only=a.seed)
    if a.cmd == "sources":
        return SO.cmd_manifest(a.experiment, a.store)
    return 2


if __name__ == "__main__":
    sys.exit(main())
