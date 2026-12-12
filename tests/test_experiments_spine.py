"""The spine of the experiments (experiments/spine.py, sources.py, fold.py): the declarations, the plan, the stamps,
a run, a dry submission, the stale list, the manifests, the check of a store and the mirror, on small invented cases
(no data root needed)."""
import ast
import dataclasses
import fnmatch
import gzip
import hashlib
import json
import os
import re
import subprocess
import sys

import pytest

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility import target as TG
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import misses as MI
from idtrack_reproducibility.experiments import sources as SO
from idtrack_reproducibility.experiments import spine as S


MAIN = re.compile(r"^if __name__ == .__main__.:", re.M)


def _in_shape(repository, data):
    """The paper's check of the list of stated numbers (`paper.numbers.twin_problems`, tested in tests/test_paper.py),
    handed to the opening: the experiments of these tests are no part of the paper, so it names no problem."""
    return []


@pytest.fixture
def root(tmp_path, monkeypatch):
    cfg = tmp_path / "idtrack-repro.toml"
    cfg.write_text(f'[data]\nroot = "{tmp_path / "data"}"\n[experiments]\nlabel = "9.9.9"\n'
                   f'graphs = "{tmp_path / "graphs"}"\n[jobs]\nname_prefix = "t_"\n')
    monkeypatch.setenv("IDTRACK_REPRO_CONFIG", str(cfg))
    for k in list(os.environ):
        if k.startswith("IDTRACK_REPRO_") and k != "IDTRACK_REPRO_CONFIG":
            monkeypatch.delenv(k)
    CFG.reset()
    yield tmp_path
    CFG.reset()


# --- the declarations of the package --------------------------------------------------------------------------


def test_no_step_declares_a_time_limit_the_queue_refuses():
    over = sorted(f"{n}:{s.name} {s.hours} h" for n, steps in S.all_steps().items() for s in steps
                  if s.hours > S.MAX_HOURS)
    assert over == []


def test_every_experiment_declares_its_steps():
    names = S.experiment_names()
    assert {"survey", "portal", "authority_record", "tools", "expression_twice"} <= set(names)
    for n in names:
        assert os.path.exists(os.path.join(S.HERE, n, "steps.py")), n
        d = S.declaration(n)
        assert d.STEPS and all(isinstance(s, S.Step) for s in d.STEPS), n
        assert len({s.name for s in d.STEPS}) == len(d.STEPS), f"{n}: two steps of one name"
        for s in d.STEPS:
            assert s.cores >= 1 and s.memory_gb > 0 and s.hours > 0, (n, s.name)
            assert s.measured, f"{n}:{s.name} says not where its limits come from"
            assert s.env in S.ENVIRONMENTS or s.env in getattr(d, "ENVIRONMENTS", {}), (n, s.name, s.env)
            for w in s.writes:
                assert not os.path.isabs(w) or w.startswith("{"), (n, s.name, w)


def test_no_declaration_names_a_job():
    """A step's `measured` says which run and when, never a scheduler's job by its name or number."""
    job = re.compile(r"idtrack_ms_|\b4\d{7}\b|\bjobs?\b")
    named = [(n, s.name, s.measured) for n, steps in S.all_steps().items() for s in steps if job.search(s.measured)]
    assert not named, named


def test_every_declared_module_exists_and_every_main_is_declared():
    us = S.units()
    declared = {u.module for u in us.values()}
    for m in declared:
        p = S.module_file(m)
        assert p, f"{m}: no such module of the package"
        assert MAIN.search(open(p).read()), f"{m} has no __main__"
    for n in S.experiment_names():
        helpers = set(getattr(S.declaration(n), "HELPERS", {}))
        d = os.path.join(S.HERE, n)
        for f in sorted(os.listdir(d)):
            if f.endswith(".py") and MAIN.search(open(os.path.join(d, f)).read()):
                m = f"{S.PACKAGE}.experiments.{n}.{f[:-3]}"
                assert m in declared or f[:-3] in helpers, f"{m} has a __main__ but no step runs it"


def test_the_graph_has_no_cycle_and_every_after_names_a_step():
    us = S.units()
    order = list(us)
    for i, u in us.items():
        for d in u.after:
            assert d in us and order.index(d) < order.index(i), (i, d)
    for n in S.experiment_names():
        names = {s.name for s in S.declaration(n).STEPS}
        for s in S.declaration(n).STEPS:
            for a in s.after:
                if ":" not in a:
                    assert a in names, (n, s.name, a)


def test_a_step_that_reads_another_experiments_declared_output_waits_for_its_writer():
    """A read of another experiment's file that a step of that experiment declares among its outputs, or of a folder
    that holds such a file, is a wait on that step, so that a submission chains the two and the reader's stamp rests
    on the writer's."""
    def pattern(p):
        return re.sub(r"\{[^}]*\}", "*", p)

    def holds(read, write):
        """Whether the read (a file or a folder) is the written file or a folder above it."""
        parts = pattern(write).split("/")
        return any(fnmatch.fnmatch("/".join(parts[:k]), pattern(read)) for k in range(1, len(parts) + 1)) or \
            fnmatch.fnmatch(pattern(read), pattern(write))

    missing = []
    for n in S.experiment_names():
        for s in S.declaration(n).STEPS:
            for r in s.reads:
                loc, _, rest = r.partition("/")
                other, _, path = rest.partition("/")
                if loc != "experiments" or other == n or other not in S.experiment_names():
                    continue
                writers = {f"{other}:{t.name}" for t in S.declaration(other).STEPS
                           if any(holds(path, w) for w in t.writes)}
                if writers and not writers & set(s.after):
                    missing.append((n, s.name, r, sorted(writers)))
    assert not missing, missing


def test_a_package_step_waits_for_its_graphs():
    us = S.units()
    for i, u in us.items():
        args = " ".join(u.step.args)
        if "{graph}" in args or "{graph:" in args:
            assert any(d.startswith("idtrack:graph:") for d in u.after), i



def test_a_plan_holds_the_graphs_of_the_experiments_it_is_closed_over(monkeypatch):
    """A plan of a named experiment holds the graphs of every experiment it waits for: `a` (one organism) waits for
    a package step of `b` (two organisms), and `units(["a"])` holds both graphs and gives every unit the `after` of the
    whole plan. Fails if the plan's graphs are those of the named experiment alone (`b`'s second organism's unit then
    waits for no graph and its stamp's `after` differs from the one its job recorded)."""
    graph = ("--graph", "{graph}")
    b = type("B", (_Decl,), {"STEPS": [S.Step("ans", "m", "answers", args=graph, organisms=("pig", "cow"),
                                              package=True, measured="test")]})
    a = type("A", (_Decl,), {"STEPS": [S.Step("sum", "m", "a summary", args=graph, organisms=("pig",),
                                              package=True, after=("b:ans",), measured="test")]})
    monkeypatch.setattr(S, "experiment_names", lambda: ["a", "b"])
    monkeypatch.setattr(S, "declaration", lambda n: {"a": a, "b": b}[n] if n in ("a", "b") else S._IdtrackDeclaration)
    whole, named = S.units(), S.units(["a"])
    assert {i for i in named if i.startswith("idtrack:graph:")} == {"idtrack:graph:pig", "idtrack:graph:cow"}
    assert named["b:ans:cow"].after == ["idtrack:graph:cow"]
    assert set(named) == set(whole) and {i: u.after for i, u in named.items()} == {i: u.after for i, u in whole.items()}


def test_every_unit_waits_for_the_same_units_in_every_plan_that_holds_it():
    """On the repository's own declarations: for every experiment, each unit of its plan (`units([name])`, closed over
    the experiments it waits for) has the `after` of the same unit in the whole plan, so that its stamp is the one its
    job recorded whichever plan reads it."""
    whole = {i: u.after for i, u in S.units().items()}
    differ = sorted((n, i) for n in S.experiment_names() for i, u in S.units([n]).items() if u.after != whole[i])
    assert not differ, differ

_ARCHIVES = "Ensembl's archive site of every release: a table with one entry per release"
_SERVICES = ("the release the web services answered at when family G's responses were fetched: a datum of the "
             "stored responses")
_G = "idtrack_reproducibility/families/g/"
TARGET_DATA = {
    ("idtrack_reproducibility/harness/archives.py",
     'ARCHIVE = {116: "jun2026", 115: "sep2025", 114: "may2025", 113: "oct2024", 112: "may2024", 111: "jan2024",'):
        _ARCHIVES,
    (_G + "tools.py",
     '111: "jan2024", 112: "may2024", 113: "oct2024", 114: "may2025", 115: "sep2025", 116: "jun2026"}'): _ARCHIVES,
    ("idtrack_reproducibility/experiments/survey/stated.py",
     "ENSEMBL_MIN, ENSEMBL_MAX = 19, 116  # the releases Ensembl has made with GTF files to name (19 to the current)"):
        "the newest release Ensembl has made, against which the releases that deposits state are read",
    ("idtrack_reproducibility/experiments/tools/common.py", "REST_RELEASE = 116"): _SERVICES,
    (_G + "tools.py", "current = 116  # read again from info/data at every pass (version)"): _SERVICES,
    (_G + "tools.py", "current = 116"): _SERVICES,
    (_G + "adapters.py", "return mygene(store, lines, organism, release or 116)"): _SERVICES,
    (_G + "adapters.py", "return uniprot(store, lines, organism, release or 116)"): _SERVICES,
    (_G + "adapters.py", "return calls(store, lines, organism, release or 116)"): _SERVICES,
    (_G + "reading.py", "truth = M.Truth(org, 116)"): _SERVICES,
}
"""Lines of a step's code that hold the target's value as a datum, not as the target: {(file relative to the package's
parent, the stripped line): why}. Each must still match a line, so that the list holds only what is there."""


def _target_literals(path, target):
    """(line, literal) of each literal of the target release in a module's source: an integer equal to it, or a
    string that names it as a release folder (`release-<T>`), within a name (`_<T>`) or as a graph's last release
    (`max<T>`)."""
    words = re.compile(rf"(release-|_|max){target}(?![0-9])")
    out = []
    for node in ast.walk(ast.parse(open(path, encoding="utf-8").read(), path)):
        if isinstance(node, ast.Constant) and not isinstance(node.value, bool):
            if (isinstance(node.value, int) and node.value == target) or (
                    isinstance(node.value, str) and words.search(node.value)):
                out.append((node.lineno, node.value))
    return out


def test_no_steps_code_holds_the_target_as_a_literal():
    # the modules every unit runs and imports, each experiment's declaration and the paper's code: the target is read
    # from target.py, so that moving it is one edit there (the test reads the target, so it holds after a move)
    files = {p for u in S.units().values() for p in S.code_files(u.module) if p.endswith(".py")}
    files |= {os.path.join(S.HERE, n, "steps.py") for n in S.experiment_names()}
    paper = os.path.join(S.SRC, S.PACKAGE, "paper")
    files |= {os.path.join(d, f) for d, _, fs in os.walk(paper) for f in fs if f.endswith(".py")}
    files.discard(os.path.join(S.SRC, S.PACKAGE, "target.py"))
    found, used = [], set()
    for p in sorted(files):
        rel = os.path.relpath(p, S.SRC)
        lines = open(p, encoding="utf-8").read().splitlines()
        for n, value in _target_literals(p, TG.TARGET):
            key = (rel, lines[n - 1].strip())
            if key in TARGET_DATA:
                used.add(key)
            else:
                found.append(f"{rel}:{n}: {value!r}")
    assert found == [], "the target written as a literal (read it from target.py):\n" + "\n".join(found)
    assert used == set(TARGET_DATA), f"exceptions that no longer match a line: {set(TARGET_DATA) - used}"


def test_the_spine_and_the_harness_ask_the_target():
    from idtrack_reproducibility.harness import harness_lib as H
    assert S.SNAPSHOT == TG.TARGET
    assert {o[2] for o in H.ORGANISMS.values()} == {TG.TARGET}
    (graph,) = S._IdtrackDeclaration.steps(["sus_scrofa"])
    assert graph.args[-4:] == ("--snapshot", str(TG.TARGET), "--source", "{graphs_source}")
    assert graph.writes == (f"{{graphs}}/graph_{{organism}}_*_max{TG.TARGET}.npz",
                            f"{{graphs}}/graph_{{organism}}_{TG.TARGET}.json")
    assert _target_literals(os.path.join(S.HERE, "spine.py"), TG.TARGET) == []


def test_the_documents_tables_are_the_declarations():
    assert S.doc_differences() == []


def test_every_fetching_experiment_has_its_manifest_classified():
    for n in S.experiment_names():
        if not any(s.fetches for s in S.declaration(n).STEPS):
            continue
        rows = SO.read_manifest(n)
        assert rows, f"{n}: no manifest experiments/{n}/fetched.tsv"
        assert set(rows[0]) == set(SO.COLUMNS)
        for r in rows:
            assert r["source"] and r["reproducible"] in SO.REPRODUCIBLE, (n, r["path"])
            assert len(r["sha256"]) == 64 and int(r["bytes"]) >= 0


def test_the_fold_is_unchanged():
    # the values of the four definitions the experiments had before they shared one module
    units = ([f"ENSG{i:011d}" for i in range(2000)] + [f"HGNC:{i}" for i in range(500)]
             + [f"MGI:{i}" for i in range(500)] + ["NCBIGene:7157", "ENSMUSG00000100257"])
    s = "".join("s" if FO.fold(u) == "sealed" else "o" for u in units)
    assert hashlib.sha256(s.encode()).hexdigest() == "4e826c70caf054cc3414f1e3642320098b403c67d4f890b829073bf3edf49ae9"
    assert s.count("s") == 1489
    assert FO.fold_or_none("") == "none"


# --- the machinery on an invented experiment ------------------------------------------------------------------


class _Decl:
    PUBLISH = ["out/b.tsv"]
    SOURCES = [("files/*", "a host", "exact", "fixed files"), ("*", "the rest", "stored", "")]
    ENVIRONMENTS = {}
    DISK_GB = 0.1


def _fixture(tmp_path, monkeypatch, steps):
    """An experiment `demo` whose steps run `fixture_steps.<module>` (written into tmp_path)."""
    pkg = tmp_path / "mods" / "fixture_steps"
    pkg.mkdir(parents=True)
    (pkg / "__init__.py").write_text("")
    (pkg / "write.py").write_text(
        "import os, sys\n"
        "out = sys.argv[1]\n"
        "os.makedirs(os.path.dirname(out), exist_ok=True)\n"
        "open(out, 'w').write(' '.join(sys.argv[2:]) + '\\n')\n"
        "if __name__ == '__main__':\n    pass\n")
    decl = type("D", (_Decl,), {"STEPS": steps})
    monkeypatch.setattr(S, "experiment_names", lambda: ["demo"])
    real = S.declaration
    monkeypatch.setattr(S, "declaration", lambda n: decl if n == "demo" else real(n))
    env = S._env_for

    def env_for(e):
        out = env(e)
        out["PYTHONPATH"] = str(tmp_path / "mods") + os.pathsep + out["PYTHONPATH"]
        return out

    monkeypatch.setattr(S, "_env_for", env_for)
    return decl


def _steps():
    return [
        S.Step("a", "fixture_steps.write", "first", args=("{root}/out/a_{organism}.tsv", "{organism}"),
               writes=("out/a_{organism}.tsv",), organisms=("pig", "cow"), measured="test"),
        S.Step("b", "fixture_steps.write", "second", args=("{root}/out/b.tsv", "{label}"), writes=("out/b.tsv",),
               after=("a",), package=True, measured="test", cores=2, memory_gb=3, hours=0.5),
    ]


def test_plan_orders_units_and_counts_limits(root, monkeypatch):
    _fixture(root, monkeypatch, _steps())
    us = S.units()
    assert list(us) == ["demo:a:pig", "demo:a:cow", "demo:b"]
    assert us["demo:b"].after == ["demo:a:pig", "demo:a:cow"]
    t = S.totals()
    assert t["units"] == 3 and t["core_hours"] == 1 + 1 + 1.0 and t["wall_hours"] == 1.5
    lines = []
    assert S.cmd_plan([], as_json=True, out=lines.append) == 0
    plan = json.loads(lines[0])
    assert [r["unit"] for r in plan["steps"]] == list(us) and plan["steps"][2]["package"] is True
    md = S.markdown(["demo"], with_experiment=False)
    assert md.splitlines()[0].startswith("| step | what | command |") and "`out/b.tsv`" in md


def test_a_cycle_is_refused(root, monkeypatch):
    steps = [S.Step("a", "fixture_steps.write", after=("b",), measured="t"),
             S.Step("b", "fixture_steps.write", after=("a",), measured="t")]
    _fixture(root, monkeypatch, steps)
    with pytest.raises(SystemExit, match="cycle"):
        S.units()


def test_run_stamps_skips_and_finds_stale(root, monkeypatch):
    _fixture(root, monkeypatch, _steps())
    assert S.cmd_run([]) == 0
    out = root / "data" / "experiments" / "demo"
    assert (out / "out" / "b.tsv").read_text() == "9.9.9\n"
    assert sorted(os.listdir(out / ".stamps")) == ["demo__a__cow.json", "demo__a__pig.json", "demo__b.json"]
    us = S.units()
    assert {i: S.status(u, us)[0] for i, u in us.items()} == {i: "current" for i in us}
    lines = []
    S.cmd_stale([], out=lines.append)
    assert lines == ["# 0 of 3 units stale, unstamped or incomplete"]
    # a unit whose declared arguments change is stale, and so is every unit that waits for it
    steps = _steps()
    steps[0] = S.Step("a", "fixture_steps.write", "first", args=("{root}/out/a_{organism}.tsv", "x"),
                      writes=("out/a_{organism}.tsv",), organisms=("pig", "cow"), measured="test")
    _fixture(root / "again", monkeypatch, steps)
    us = S.units()
    st = {i: S.status(u, us) for i, u in us.items()}
    assert st["demo:a:pig"] == ("stale", "changed: args") and st["demo:b"][0] == "stale"
    assert "after (demo:a:pig, demo:a:cow)" in st["demo:b"][1]
    # an output changed after it was made
    _fixture(root / "third", monkeypatch, _steps())
    (out / "out" / "b.tsv").write_text("edited by hand\n")
    us = S.units()
    assert S.status(us["demo:b"], us) == ("stale", "demo/out/b.tsv changed after it was made")
    # an output without a stamp
    os.remove(out / ".stamps" / "demo__b.json")
    assert S.status(us["demo:b"], us)[0] == "unstamped"


def test_a_unit_run_alone_stamps_what_it_waits_for(root, monkeypatch):
    # a job runs one unit (`run <unit> --only`): its stamp still rests on the units it waits for
    _fixture(root, monkeypatch, _steps())
    for i in ("demo:a:pig", "demo:a:cow", "demo:b"):
        assert S.cmd_run([i], only=True) == 0
    us = S.units()
    assert {i: S.status(u, us)[0] for i, u in us.items()} == {i: "current" for i in us}
    rec = S.read_stamp(us["demo:b"])
    assert sorted(rec["parts"]["after"]) == ["demo:a:cow", "demo:a:pig"]


def test_a_unit_does_not_run_while_a_unit_it_waits_for_is_stale_or_incomplete(root, monkeypatch):
    # change A, run B alone: refused, for B would read A's old outputs and be stamped with A's new stamp, and stay
    # current once A ran again; with A run again, B is not current and runs
    _fixture(root, monkeypatch, _steps())
    S.cmd_run([])
    steps = _steps()
    steps[0] = S.Step("a", "fixture_steps.write", "first", args=("{root}/out/a_{organism}.tsv", "x"),
                      writes=("out/a_{organism}.tsv",), organisms=("pig", "cow"), measured="test")
    _fixture(root / "again", monkeypatch, steps)
    before = S.read_stamp(S.units()["demo:b"])
    with pytest.raises(SystemExit, match=r"demo:b waits for demo:a:pig \(stale"):
        S.cmd_run(["demo:b"], only=True)
    lines = []
    with pytest.raises(SystemExit, match=r"demo:b waits for demo:a:pig \(stale"):
        S.cmd_submit(["demo:b"], only=True, dry=True, out=lines.append)
    assert not [x for x in lines if x.startswith("sbatch")]
    assert S.read_stamp(S.units()["demo:b"]) == before
    for i in ("demo:a:pig", "demo:a:cow"):
        S.cmd_run([i], only=True)
    us = S.units()
    assert S.status(us["demo:b"], us)[0] == "stale"
    S.cmd_run(["demo:b"], only=True)
    us = S.units()
    assert {i: S.status(u, us)[0] for i, u in us.items()} == {i: "current" for i in us}
    # an incomplete unit is waited for the same way; forced, the unit runs
    out = root / "data" / "experiments" / "demo"
    steps[0] = S.Step("a", "fixture_steps.write", "first", args=("{root}/out/a_{organism}.tsv", "x"),
                      writes=("out/a_{organism}.tsv", "out/more_{organism}.tsv"), organisms=("pig", "cow"),
                      measured="test")
    _fixture(root / "third", monkeypatch, steps)
    (out / "out" / "b.tsv").write_text("edited\n")
    with pytest.raises(SystemExit, match=r"demo:a:pig \(incomplete"):
        S.cmd_run(["demo:b"], only=True)
    S.cmd_run(["demo:b"], only=True, force=True)
    # a unit whose outputs no stamp holds (written by hand, as an exercise's stand-ins write answers) is no refusal
    _fixture(root / "fourth", monkeypatch, _steps())
    S.cmd_run([])
    os.remove(out / ".stamps" / "demo__a__pig.json")
    (out / "out" / "b.tsv").write_text("edited\n")
    S.cmd_run(["demo:b"], only=True)
    assert (out / "out" / "b.tsv").read_text() == "9.9.9\n"


def _meet(a, b):
    """Whether two glob segments (`*`, `?`, `[...]`, `[!...]`) can match one name."""
    def tokens(x):
        out, i = [], 0
        while i < len(x):
            if x[i] == "[" and "]" in x[i + 2:]:
                j = x.index("]", i + 2)
                body = x[i + 1:j]
                out.append((frozenset(body.lstrip("!")), body.startswith("!")))
                i = j + 1
            else:
                out.append("*" if x[i] == "*" else (frozenset(), True) if x[i] == "?" else (frozenset(x[i]), False))
                i += 1
        return out

    def both(x, y):
        (sx, nx), (sy, ny) = x, y
        return True if nx and ny else bool(sy - sx) if nx else bool(sx - sy) if ny else bool(sx & sy)

    ta, tb = tokens(a), tokens(b)
    seen = {(0, 0)}
    todo = [(0, 0)]
    while todo:
        i, j = todo.pop()
        if i == len(ta) and j == len(tb):
            return True
        nxt = []
        if i < len(ta) and ta[i] == "*":
            nxt += [(i + 1, j)] + ([(i, j + 1)] if j < len(tb) else [])
        if j < len(tb) and tb[j] == "*":
            nxt += [(i, j + 1)] + ([(i + 1, j)] if i < len(ta) else [])
        if i < len(ta) and j < len(tb) and "*" not in (ta[i], tb[j]) and both(ta[i], tb[j]):
            nxt.append((i + 1, j + 1))
        for k in nxt:
            if k not in seen:
                seen.add(k)
                todo.append(k)
    return False


def overlaps(path_a, path_b):
    """Whether two declared paths (glob patterns, `*` within a name) can match one path."""
    a, b = path_a.split("/"), path_b.split("/")
    return len(a) == len(b) and all(x == y if not (set("*?[") & set(x + y)) else _meet(x, y) for x, y in zip(a, b))


def test_the_overlap_of_two_declared_paths_is_read_from_their_text():
    assert overlaps("t/hits_*.tsv.gz", "t/hits_*.tsv.gz") and overlaps("t/*/a.tsv", "t/x/*.tsv")
    assert overlaps("r/*/[!ai]*.tsv", "r/*/b.tsv") and not overlaps("r/*/[!ai]*.tsv", "r/*/a_genes.tsv")
    assert not overlaps("reads/p1/x.gz", "reads/p2/x.gz") and not overlaps("t/a/*.tsv", "t/a/b/c.tsv")
    assert not overlaps("c/*.json", "c/*.tsv") and overlaps("c/x_*_y", "c/*_y")


def shared_pairs(us):
    """[(unit, unit, path, path)]: pairs of units of which a declared output of one can match the same path as a
    declared output of the other, but the two classes the declarations cannot make the unit's own (below)."""
    paths = [(i, p) for i, u in us.items() for w in u.step.writes for p in S.out_paths(u, w)]
    by_depth = {}
    for i, p in paths:
        by_depth.setdefault(p.count("/"), []).append((i, p))
    out = []
    for group in by_depth.values():
        for k, (i, p) in enumerate(group):
            for j, q in group[k + 1:]:
                if i != j and overlaps(p, q) and not (_a_store(us[i], p) and _a_store(us[j], q)) \
                        and not _names_of_a_step_waited_for(us, i, j, p):
                    out.append((i, j, p, q))
    return out


def _a_store(u, p):
    """A step that fetches, on its experiment's store (`raw/`): what it fetched is placed whole, under another name
    and renamed (`rawfile`), so a stored file's size never changes once it is visible."""
    return u.step.fetches and p.startswith(os.path.join(S.exp_root(u.experiment), "raw") + os.sep)


def _names_of_a_step_waited_for(us, i, j, p):
    """Two units of one step that make one file per name of a set that a unit of no organism they wait for wrote into
    the same folder under one pattern: the names each organism's unit owns are chosen when it runs, and neither the
    declaration nor the layout says which they are."""
    if us[i].step is not us[j].step:
        return False
    return any(not us[d].organism and any("*" in w and os.path.dirname(q) == os.path.dirname(p)
                                         for w in us[d].step.writes for q in S.out_paths(us[d], w))
               for d in us[i].after)


def test_no_file_can_be_matched_by_the_declared_outputs_of_two_units(root):
    # a unit stamps the files its declared outputs match, with their sizes: a file another unit writes, at the same
    # time or later, would make it stale (`status`) and refuse every unit that waits for it
    us = S.units()
    assert len(us) > 500
    assert shared_pairs(us) == []


def test_a_unit_stamped_while_its_siblings_file_grows_stays_current(root, monkeypatch):
    # the two organisms' units of one step run at the same time; each declares its own files (`owns`)
    def owned(organism):
        return {"part": {"pig": ("p1", "p2"), "cow": ("c1",)}[organism]}

    def steps(owns):
        return [S.Step("m", "fixture_steps.write", "made per part", args=("{root}/out/x.tsv",),
                       writes=("out/{part}.tsv",) if owns else ("out/*.tsv",), organisms=("pig", "cow"),
                       owns=owns, measured="test")]

    for owns, after in ((owned, "current"), (None, "stale")):
        base = root / ("own" if owns else "shared")
        _fixture(base, monkeypatch, steps(owns))
        monkeypatch.setattr(S, "experiments_root", lambda: str(base / "experiments"))
        us = S.units()
        out = base / "experiments" / "demo" / "out"
        out.mkdir(parents=True)
        for n in ("p1", "p2"):
            (out / f"{n}.tsv").write_text("pig\n")
        (out / "c1.tsv").write_text("half")  # the cow's unit is still writing
        S.write_stamp(us["demo:m:pig"], us, 1.0)
        (out / "c1.tsv").write_text("half and the rest\n")
        S.write_stamp(us["demo:m:cow"], us, 1.0)
        assert S.status(us["demo:m:cow"], us)[0] == "current"
        assert S.status(us["demo:m:pig"], us)[0] == after, owns
        if owns:
            assert S.outputs(us["demo:m:pig"]) == {"out/{part}.tsv": [str(out / "p1.tsv"), str(out / "p2.tsv")]}
            assert S.outputs(us["demo:m:cow"]) == {"out/{part}.tsv": [str(out / "c1.tsv")]}
            assert S.plan_rows()[0]["writes"] == ["out/{part}.tsv"]
        else:
            assert S.status(us["demo:m:pig"], us)[1] == "demo/out/c1.tsv changed after it was made"


def test_a_unit_that_owns_no_name_is_refused(root, monkeypatch):
    _fixture(root, monkeypatch, [S.Step("m", "fixture_steps.write", writes=("out/{part}.tsv",), organisms=("pig",),
                                        owns=lambda o: {"part": ()}, measured="test")])
    us = S.units()
    with pytest.raises(SystemExit, match="demo:m:pig owns no part"):
        S.outputs(us["demo:m:pig"])


def test_a_units_stamp_records_the_exact_peak_of_a_short_allocation(root, monkeypatch):
    # 300 MiB held for a moment, well under the 30 s between two samples of the queue's accounting
    _fixture(root, monkeypatch, [S.Step("m", "fixture_steps.alloc", args=("{root}/out/m.tsv",), writes=("out/m.tsv",),
                                        measured="test")])
    (root / "mods" / "fixture_steps" / "alloc.py").write_text(
        "import os, sys, time\n"
        "held = b'x' * (300 * 2 ** 20)\n"
        "time.sleep(0.2)\n"
        "del held\n"
        "os.makedirs(os.path.dirname(sys.argv[1]), exist_ok=True)\n"
        "open(sys.argv[1], 'w').write('made\\n')\n")
    said = []
    us = S.units()
    assert S.run_unit(us["demo:m"], us, log=said.append) == "ran"
    rec = S.read_stamp(us["demo:m"])
    assert rec[S.PEAK] >= 300 * 2 ** 10 and rec[S.PEAK] < 2 * 2 ** 20
    assert said[-1].startswith("demo:m: ") and f"peak {rec[S.PEAK] / 2 ** 20:.2f} GiB" in said[-1]


def test_a_steps_numerical_libraries_get_its_cores_whatever_the_caller_set(root, monkeypatch):
    for k in S.THREADS:  # the caller's environment holds another count: the step's cores replace it
        monkeypatch.setenv(k, "7")
    _fixture(root, monkeypatch, [S.Step(f"t{n}", "fixture_steps.threads", args=(f"{{root}}/out/t{n}.tsv",),
                                        writes=(f"out/t{n}.tsv",), cores=n, measured="test") for n in (1, 4)])
    (root / "mods" / "fixture_steps" / "threads.py").write_text(
        "import os, sys\n"
        f"names = {S.THREADS!r}\n"
        "os.makedirs(os.path.dirname(sys.argv[1]), exist_ok=True)\n"
        "open(sys.argv[1], 'w').write(' '.join(os.environ.get(k, '') for k in names))\n")
    us = S.units()
    for n in (1, 4):
        assert S.run_unit(us[f"demo:t{n}"], us, log=lambda *a: None) == "ran"
        assert (root / "data" / "experiments" / "demo" / "out" / f"t{n}.tsv").read_text().split() == [str(n)] * 5
    assert os.environ["OMP_NUM_THREADS"] == "7"  # the caller's own process keeps its setting


def test_misses_runs_a_step_in_the_environment_of_the_run_but_for_the_guards_record(root, monkeypatch):
    """One function gives a step's environment (`spine.step_env`): what `misses` runs a step in is what `run_unit`
    runs it in, plus the guard's record (`netguard.RECORD`) alone, so a variable added to the one is in the other."""
    from idtrack_reproducibility import netguard as NG
    monkeypatch.setenv("OMP_NUM_THREADS", "7")  # the caller's own setting, replaced in both
    _fixture(root, monkeypatch, [S.Step("e", "fixture_steps.write", args=("{root}/out/e.tsv",), writes=("out/e.tsv",),
                                        fetches=True, cores=3, measured="test")])
    us = S.units()
    unit, seen = us["demo:e"], {}

    def measured(cmd, env):
        seen["run_unit"] = dict(env)
        out = root / "data" / "experiments" / "demo" / "out" / "e.tsv"
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text("made\n")
        return 0, 1
    monkeypatch.setattr(S, "run_measured", measured)
    assert S.run_unit(unit, us, log=lambda *a: None) == "ran"
    for p in S.stamp_path(unit), root / "data" / "experiments" / "demo" / "out" / "e.tsv":
        os.remove(p)

    def run(cmd, env=None, **kw):
        seen["misses"] = dict(env)
        return subprocess.CompletedProcess(cmd, 0)
    monkeypatch.setattr(MI.subprocess, "run", run)
    MI.run_guarded(unit, S.units(), str(root / "scr"), {})
    guard = {k: v for k, v in seen["misses"].items() if k not in seen["run_unit"] or seen["run_unit"][k] != v}
    assert list(guard) == [NG.RECORD]
    assert {k: v for k, v in seen["misses"].items() if k != NG.RECORD} == seen["run_unit"]
    assert seen["misses"]["OMP_NUM_THREADS"] == "3"


def test_a_stamp_written_without_the_peak_reads_as_before(root, monkeypatch):
    _fixture(root, monkeypatch, _steps())
    S.cmd_run([])
    us = S.units()
    for u in us.values():
        p = S.stamp_path(u)
        rec = json.load(open(p))
        assert S.PEAK in rec
        del rec[S.PEAK]
        json.dump(rec, open(p, "w"))
    assert {i: S.status(u, us)[0] for i, u in us.items()} == {i: "current" for i in us}
    assert S.cmd_run([]) == 0 and all(S.PEAK not in S.read_stamp(u) for u in us.values())  # current: not run again


def test_submit_refuses_a_unit_whose_job_is_pending_or_running(root, monkeypatch):
    # a resubmission while jobs of the chain are alive: two jobs would write one output
    _fixture(root, monkeypatch, _steps())
    monkeypatch.setenv("IDTRACK_REPRO_SLURM_PARTITION", "p1")
    CFG.reset()
    calls, queued = [], ["t_exp_demo_a_cow", "another_job"]

    def run(cmd, **kw):
        calls.append(cmd[0])
        if cmd[0] == "squeue":
            assert "-h" in cmd and "%j" in cmd
            return subprocess.CompletedProcess(cmd, 0, stdout="".join(f"{q}\n" for q in queued), stderr="")
        return subprocess.CompletedProcess(cmd, 0, stdout=f"{100 + len(calls)}\n", stderr="")

    monkeypatch.setattr(S.subprocess, "run", run)
    with pytest.raises(SystemExit, match=r"demo:a:cow.*t_exp_demo_a_cow"):
        S.cmd_submit([], out=lambda *a: None)
    assert calls == ["squeue"]  # one look at the queue, nothing submitted
    calls.clear()
    S.cmd_submit([], force=True, out=lambda *a: None)  # forced: submitted whatever the queue holds
    assert calls == ["sbatch"] * 3
    calls.clear()
    queued.remove("t_exp_demo_a_cow")
    S.cmd_submit([], out=lambda *a: None)
    assert calls == ["squeue"] + ["sbatch"] * 3


def test_a_stale_unit_is_run_with_its_force_argument(root, monkeypatch):
    # a step that keeps an output it finds written: rerun because its arguments changed, it must be told to write again
    pkg = root / "mods" / "fixture_steps"
    _fixture(root, monkeypatch, [])
    (pkg / "keep.py").write_text(
        "import os, sys\n"
        "out, text = sys.argv[1], sys.argv[2]\n"
        "if os.path.exists(out) and '--force' not in sys.argv:\n    sys.exit(0)\n"
        "os.makedirs(os.path.dirname(out), exist_ok=True)\n"
        "open(out, 'w').write(text + '\\n')\n"
        "if __name__ == '__main__':\n    pass\n")

    def steps(text):
        return [S.Step("k", "fixture_steps.keep", args=("{root}/out/k.tsv", text), writes=("out/k.tsv",),
                       force="--force", measured="t")]
    monkeypatch.setattr(S, "declaration", lambda n: type("D", (_Decl,), {"STEPS": steps("first")}))
    S.cmd_run([])
    out = root / "data" / "experiments" / "demo" / "out" / "k.tsv"
    assert out.read_text() == "first\n"
    monkeypatch.setattr(S, "declaration", lambda n: type("D", (_Decl,), {"STEPS": steps("second")}))
    us = S.units()
    assert S.status(us["demo:k"], us)[0] == "stale"
    S.cmd_run([])
    assert out.read_text() == "second\n"  # without the force argument the old output would have been stamped
    us = S.units()
    assert S.status(us["demo:k"], us)[0] == "current"


def _takes_force(module):
    """Whether a module's command line takes `--force`, read from its source: a call `add_argument("--force", ...)`,
    or a helper that adds it asked with `force=True` (`add_arguments(ap, force=True)`)."""
    tree = ast.parse(open(S.module_file(module), encoding="utf-8").read())
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        name = getattr(node.func, "attr", getattr(node.func, "id", ""))
        if name == "add_argument" and node.args and getattr(node.args[0], "value", None) == "--force":
            return True
        if any(k.arg == "force" and getattr(k.value, "value", None) is True for k in node.keywords) \
                and name.startswith("add_argument"):
            return True
    return False


def test_every_step_whose_module_takes_force_declares_it():
    """A module that takes `--force` keeps something it finds written unless told; the spine adds a step's `force`
    whenever it runs a unit whose outputs the present code did not make, so every step of such a module declares it
    (a command line shared by several steps is told so for each: a part that writes unconditionally ignores it). A
    fetching step is the exception: what it fetched is kept for good and never asked again. A declared `force` is one
    the module takes."""
    undeclared, unknown, fetching = [], [], []
    for n, steps in S.all_steps().items():
        for s in steps:
            takes = _takes_force(S.Unit(n, s).module)
            if takes and not s.fetches and s.force != "--force":
                undeclared.append(f"{n}:{s.name}")
            if s.force and not takes:
                unknown.append(f"{n}:{s.name}")
            if s.force and s.fetches:
                fetching.append(f"{n}:{s.name}")
    assert not undeclared and not unknown and not fetching, (undeclared, unknown, fetching)
    assert {"record:answers", "uc_lists:answers", "uc_models:idtrack_answers", "uc_models:classify",
            "rebuild:step_homo_sapiens", "vocabularies:answers_idtrack"} <= {
        f"{n}:{s.name}" for n, steps in S.all_steps().items() for s in steps if s.force}


def test_submit_dry_prints_a_chain(root, monkeypatch):
    _fixture(root, monkeypatch, _steps())
    lines = []
    assert S.cmd_submit([], dry=True, out=lines.append) == 0
    sb = [x for x in lines if x.startswith("sbatch")]
    assert len(sb) == 3 and lines[-1] == "# 3 jobs (dry: nothing submitted)"
    assert "--job-name=t_exp_demo_a_pig" in sb[0] and "--dependency" not in sb[0]
    assert "--dependency=afterok:dry_1:dry_2" in sb[2] and "-c 2" in sb[2] and "--mem 3G" in sb[2]
    assert "experiments run demo:b --only" in sb[2] and "-t 00:30:00" in sb[2]




def test_a_unit_submitted_alone_waits_for_the_submitted_units_it_waits_for_through_others(root, monkeypatch):
    """With `--only`, a unit waits for every submitted unit it waits for at any remove, through units left out of the
    submission (an exercise's summary that reads a table rewritten by a submitted step through an answer step that is
    not), so that it never runs on that table's older content or on none."""
    steps = _steps() + [S.Step("c", "fixture_steps.write", "third", args=("{root}/out/c.tsv", "{label}"),
                               writes=("out/c.tsv",), after=("b",), measured="test")]
    _fixture(root, monkeypatch, steps)
    lines = []
    S.cmd_submit(["demo:a:pig", "demo:c"], only=True, dry=True, out=lines.append)
    sb = [x for x in lines if x.startswith("sbatch")]
    assert len(sb) == 2 and "--dependency" not in sb[0]
    assert "--dependency=afterok:dry_1" in sb[1] and "experiments run demo:c --only" in sb[1]


def test_the_free_space_check_stops_under_the_minimum_passes_above_it_and_is_off_at_zero(root):
    from idtrack_reproducibility import free_space as FS

    def usage(gb):
        return lambda path: type("U", (), {"total": 10**16, "used": 0, "free": gb * FS.GB})()

    missing = root / "data" / "experiments" / "not_made_yet"
    with pytest.raises(SystemExit, match=r"stopped before the step started, nothing written: .* 999 GB free, "
                                         r"under the 1,000 GB that \[jobs\] min_free_gb asks"):
        FS.check(str(missing), 1000, usage(999))
    assert FS.check(str(missing), 1000, usage(1001)) == 1001
    assert FS.check(str(missing), 0, usage(0)) == 0  # 0 turns the check off
    assert FS.existing(str(missing)) == str(root)  # a folder still to be made: its nearest existing ancestor
    assert FS.min_free_gb() == FS.DEFAULT_MIN_FREE_GB == 1000
    cfg = root / "idtrack-repro.toml"
    for value, ok in (("0", 0), ("250.5", 250.5), ("-1", None), ("true", None), ('"1000"', None)):
        cfg.write_text(cfg.read_text().split("[jobs]")[0] + f'[jobs]\nname_prefix = "t_"\nmin_free_gb = {value}\n')
        CFG.reset()
        if ok is None:
            with pytest.raises(SystemExit, match="min_free_gb must be"):
                FS.min_free_gb()
        else:
            assert FS.min_free_gb() == ok


def test_every_job_checks_the_free_space_before_its_step_and_stops_without_a_stamp(root, monkeypatch):
    _fixture(root, monkeypatch, _steps())
    unit = S.units()["demo:a:pig"]
    line = S.sbatch_line(unit, [], str(root / "logs"))
    wrap = line[-1]
    folder = root / "data" / "experiments" / "demo"
    check = f"-m idtrack_reproducibility.free_space {folder} 1000 && "
    assert check in wrap and wrap.index(check) < wrap.index("experiments run demo:a:pig --only")
    assert "free_space" not in " ".join(line[:-1])  # the job's limits are the step's, unchanged
    # the job stops before its step: run here with a minimum no file system meets, it writes nothing and no stamp
    cfg = root / "idtrack-repro.toml"
    cfg.write_text(cfg.read_text() + "min_free_gb = 1e15\n")
    CFG.reset()
    wrap = S.sbatch_line(unit, [], str(root / "logs"))[-1]
    assert wrap.startswith("--wrap=export ")
    r = subprocess.run(["bash", "-c", wrap[len("--wrap="):]], capture_output=True, text=True)
    assert r.returncode == 1
    assert r.stdout == "" and r.stderr.startswith("stopped before the step started, nothing written")
    assert not (folder / "out").exists() and not (folder / ".stamps").exists()
    us = S.units()
    assert S.status(us["demo:a:pig"], us)[0] == "missing"  # not current: the next submission runs it
    # with the check off, the job is the step's run alone
    cfg.write_text(cfg.read_text().replace("min_free_gb = 1e15", "min_free_gb = 0"))
    CFG.reset()
    wrap = S.sbatch_line(unit, [], str(root / "logs"))[-1]
    assert "free_space" not in wrap
    assert wrap.endswith(" -m idtrack_reproducibility.cli experiments run demo:a:pig --only")


def test_publish_copies_the_headline_tables_with_provenance(root, monkeypatch):
    _fixture(root, monkeypatch, _steps())
    monkeypatch.setattr(S, "ROOT", str(root / "repo"))
    S.cmd_run([])
    assert S.cmd_publish(["demo"], out=lambda *a: None) == 0
    pub = root / "repo" / "results" / "experiments"
    assert (pub / "demo" / "out" / "b.tsv").read_text() == "9.9.9\n"
    rows = (pub / "provenance.tsv").read_text().splitlines()
    head = rows[0].split("\t")
    r = dict(zip(head, rows[1].split("\t")))
    assert r["unit"] == "demo:b" and r["source"] == "experiments/demo/out/b.tsv" and r["idtrack"] == "9.9.9"
    problems = []
    S.check_published(problems)
    assert problems == []
    (pub / "demo" / "out" / "b.tsv").write_text("edited\n")
    S.check_published(problems)
    assert problems and "edited after it was published" in problems[0][2]


def test_a_published_file_with_an_absolute_path_is_refused(tmp_path, monkeypatch):
    import gzip
    pub = tmp_path / "results" / "experiments"
    (pub / "demo").mkdir(parents=True)
    monkeypatch.setattr(S, "ROOT", str(tmp_path))
    (pub / "demo" / "fine.tsv").write_text("route\tsource\na/b\thttps://example.org/a/b\nand/or\t1/2\n")
    (pub / "demo" / "meta.json").write_text('{"graph": "/data/graphs/graph_pig.npz"}\n')
    with gzip.open(pub / "demo" / "rows.tsv.gz", "wt") as fh:
        fh.write("file\n/srv/run/out.tsv\n")
    problems = []
    S.check_published(problems)
    found = {(w, m) for k, w, m in problems if "absolute path" in m}
    assert found == {("results/experiments/demo/meta.json:1", "an absolute path: '/data/graphs/graph_pig.npz'"),
                     ("results/experiments/demo/rows.tsv.gz:2", "an absolute path: '/srv/run/out.tsv'")}
    # a Markdown page: a path in backticks, after a colon, in a tag, in a link; an address and a fraction are none
    md = pub / "demo" / "page.md"
    md.write_text("read from `/mnt/store/x/data/truth`\npath:/var/u/a/b\n<td>/var/u/c/d</td>\n"
                  "[the table](/srv/x/y.tsv)\n[ref]: /srv/z/w.tsv\n{/opt/a/b}\n**/opt/c/d**\n"
                  "see <https://example.org/a/b> and/or 1/2\n")
    assert [p for _, p in S.absolute_paths(str(md))] == [
        "/mnt/store/x/data/truth", "/var/u/a/b", "/var/u/c/d", "/srv/x/y.tsv", "/srv/z/w.tsv", "/opt/a/b",
        "/opt/c/d"]
    # a byte that is not UTF-8 does not hide the rest of the file
    (pub / "demo" / "latin.tsv").write_bytes(b"name\ncaf\xe9\n/srv/run/latin.tsv\n")
    problems = []
    S.check_published(problems)
    assert ("results/experiments/demo/latin.tsv:3", "an absolute path: '/srv/run/latin.tsv'") in {
        (w, m) for k, w, m in problems}



def test_a_forced_submission_forces_its_jobs(root, monkeypatch):
    _fixture(root, monkeypatch, _steps())
    S.cmd_run([])
    lines = []
    S.cmd_submit([], dry=True, out=lines.append)
    assert lines[-1] == "# 0 jobs (dry: nothing submitted)"
    lines = []
    S.cmd_submit([], force=True, dry=True, out=lines.append)
    sb = [x for x in lines if x.startswith("sbatch")]
    assert len(sb) == 3 and all("--only --force" in x for x in sb)



def test_the_sealed_halfs_files_are_declared_outputs_that_no_table_publishes():
    import fnmatch
    named = 0
    for n in S.experiment_names():
        decl = S.declaration(n)
        for pat, what in getattr(decl, "SEALED", {}).items():
            named += 1
            assert what and any(fnmatch.fnmatch(pat, w) for s in decl.STEPS for w in s.writes), (n, pat)
            assert not any(fnmatch.fnmatch(pat, p) or fnmatch.fnmatch(p, pat) for p in decl.PUBLISH), (n, pat)
    assert named >= 19
    # the three steps that once published the sealed half write it apart
    assert "scores/{label}/pam50_summary_sealed.tsv" in S.declaration("knowledge").SEALED
    assert "records/summary_sealed.json" in S.declaration("survey").SEALED
    assert "{organism}/{label}/pairs_sealed.tsv.gz" in S.declaration("joins").SEALED


@pytest.mark.parametrize("name,path", [
    ("uc_gwas", "answers/{label}/answers.tsv.gz"), ("uc_gwas", "answers/{label}/self_dating.tsv.gz"),
    ("uc_gwas", "answers/{label}/control.tsv.gz"), ("uc_lncrna", "answers/{label}/manifest.json"),
    ("uc_lncrna", "signatures/{label}/idtrack_sealed.tsv.json"), ("uc_models", "derived/answers/{label}/*.dating.json"),
    ("vocabularies", "derived/answers/fate_idtrack_{label}.tsv.gz"),
    ("vocabularies", "derived/answers/coverage_75_idtrack_{label}.tsv.gz"),
    ("vocabularies", "derived/answers/dating_idtrack_{label}.tsv"),
    ("vocabularies", "derived/answers/parts_idtrack_{label}/*.tsv.gz")])
def test_idtracks_answers_over_both_halves_are_sealed(name, path):
    """A file of IDTrack's answers (or its own dating) question by question over both halves is sealed, as in every
    experiment: it lies in SEALED, and every coverage release of the vocabularies has its file there."""
    sealed = S.declaration(name).SEALED
    assert path in sealed
    if name == "vocabularies":
        cov = [w for s in S.declaration(name).STEPS for w in s.writes if "/coverage_" in w and "_idtrack_" in w]
        assert cov and all(w in sealed for w in cov)


# Files that steps reading IDTrack's answers write beside their answers, as the modules name them (label `v9`,
# organism `homo_sapiens`): each lies under a declared output, so that the stamp and the exercises see it.
_BESIDE_THE_ANSWERS = [
    ("sequence", "answers", "products/full/homo_sapiens/answers_v9.json"),
    ("survey", "census_conversions_plan", "records/census/conversions/idtrack-v9/homo_sapiens/strings.json.gz"),
    ("survey", "census_conversions_4of5", "records/census/conversions/idtrack-v9/homo_sapiens/104.json.gz"),
    ("survey", "census_conversions_0of5", "records/census/conversions/idtrack-v9/homo_sapiens/none.json.gz"),
    ("survey", "census_conversions", "records/census/conversions/idtrack-v9/sus_scrofa/104.json.gz"),
    ("survey", "census_conversions", "records/census/conversions/idtrack-v9/sus_scrofa/none.json.gz"),
    ("tools", "idtrack_routes", "runs/idtrack_v9_inferred/homo_sapiens/answers/load_0_of_1.json"),
    ("tools", "idtrack_routes", "runs/idtrack_v9_recorded/homo_sapiens/answers/load_0_of_1.json"),
    ("tools", "idtrack_routes", "runs/idtrack_v9_graph/homo_sapiens/repo"),
    ("uc_lncrna", "answers", "answers/v9/manifest.json"),
    ("uc_lncrna", "signature_answers", "signatures/v9/idtrack.tsv.json"),
    ("uc_lncrna", "signature_answers_sealed", "signatures/v9/idtrack_sealed.tsv.json"),
    ("uc_models", "idtrack_answers", "derived/answers/v9/perturb__adamson__scgpt.dating.json"),
    ("vocabularies", "answers_idtrack", "derived/answers/parts_idtrack_v9/fate__list__104__116.tsv.gz"),
]


@pytest.mark.parametrize("name,step,path", _BESIDE_THE_ANSWERS)
def test_what_an_answer_step_writes_beside_its_answers_is_declared(name, step, path):
    st = next(s for s in S.declaration(name).STEPS if s.name == step)
    org = path.split("/")[-2] if step.startswith("census_conversions") else "homo_sapiens"
    writes = [w.replace("{label}", "v9").replace("{organism}", org) for w in st.writes]
    assert any(fnmatch.fnmatch(path, w) for w in writes), (name, step, path)
    # a release's conversion lies under its own pattern, not under the plan's strings
    if step.startswith("census_conversions") and path.endswith("104.json.gz"):
        assert not any(fnmatch.fnmatch(path.replace("104", "strings"), w) for w in writes)


def test_every_sealed_twin_is_declared_sealed_and_never_published():
    """A summary's sealed twin (`<name>_sealed.<ext>` beside `<name>.<ext>` of the same step, `stricter.split`) is
    declared in `SEALED` and in no `PUBLISH`; no file a step that reads IDTrack's answers writes and an experiment
    publishes is a sealed twin."""
    import fnmatch

    def twin(path, writes):
        d, f = os.path.split(path)
        stem, dot, ext = f.partition(".")
        return stem.endswith("_sealed") and os.path.join(d, stem[: -len("_sealed")] + dot + ext) in writes

    twins = 0
    for n in S.experiment_names():
        decl = S.declaration(n)
        sealed = getattr(decl, "SEALED", {})
        for s in decl.STEPS:
            for w in s.writes:
                if twin(w, s.writes):
                    twins += 1
                    assert w in sealed, (n, s.name, w)
                    assert not any(fnmatch.fnmatch(w, p) or fnmatch.fnmatch(p, w) for p in decl.PUBLISH), (n, w)
                if s.package and any(fnmatch.fnmatch(w, p) or fnmatch.fnmatch(p, w) for p in decl.PUBLISH):
                    assert not twin(w, s.writes), (n, s.name, w)
    assert twins >= 17
    for n, twin_of in (("sequence", "products/full/summary_{label}/item4_counts_sealed.tsv"),
                       ("sequence", "products/full/{organism}/scores_{label}/headlines_sealed.tsv"),
                       ("record", "{organism}/agree_{label}_summary_sealed.tsv"),
                       ("record", "{organism}/facts_{label}_joins_table_sealed.tsv"),
                       ("sequence", "products/full/summary_{label}/item4_strict_sealed.tsv"),
                       ("record", "{organism}/agree_{label}_strict_sealed.tsv")):
        assert twin_of in S.declaration(n).SEALED


def _twin_of(pat):
    """The published file a sealed twin (`<name>_sealed.<ext>`) stands beside, or None for a file that is no twin."""
    head, base = pat.rsplit("/", 1) if "/" in pat else ("", pat)
    for ext in (".tsv.gz", ".tsv", ".md", ".json", ".txt"):
        if base.endswith("_sealed" + ext):
            return (head + "/" if head else "") + base[:-len("_sealed" + ext)] + ext
    return None


def test_every_sealed_twin_is_declared_sealed_and_no_step_reading_idtracks_answers_publishes_one():
    """A step that reads IDTrack's answers writes the rows of its held-out halves into a sealed twin beside the
    published summary: each twin of a published file is declared in `SEALED` and in no `PUBLISH`, and no file such a
    step publishes is declared sealed or is the sealed twin of a published file."""
    import fnmatch

    def matches(a, pats):
        return any(fnmatch.fnmatch(a, p) or fnmatch.fnmatch(p, a) for p in pats)
    twins = 0
    for n in S.experiment_names():
        decl = S.declaration(n)
        sealed, publish = getattr(decl, "SEALED", {}), list(getattr(decl, "PUBLISH", ()))
        for s in decl.STEPS:
            if not s.package:
                continue
            for w in s.writes:
                twin = _twin_of(w)
                if twin and (twin in s.writes or matches(twin, publish)):
                    twins += 1
                    assert w in sealed and not matches(w, publish), (n, s.name, w)
            for p in publish:
                if any(fnmatch.fnmatch(p, w) for w in s.writes):
                    assert not matches(p, sealed), (n, s.name, p)
                    assert not (_twin_of(p) and matches(_twin_of(p), publish)), (n, s.name, p)
    assert twins >= 40
    # the twins of the experiments that judge the sealed half beside the open half
    for n, pat in (("recount", "truth/pbmc_1k_v3/*/*/scores_{label}_sealed.tsv"),
                   ("recount", "tables/{label}/routes_sealed.tsv"),
                   ("recount", "retired/{label}/{organism}_summary_sealed.tsv"),
                   ("portal", "scored_{label}/policies_sealed.tsv"), ("portal", "scored_{label}/paired_sealed.tsv"),
                   ("expression_twice", "score/idtrack-{label}/rates_sealed.tsv"),
                   ("vocabularies", "derived/scores/inputs_sealed.tsv"),
                   ("vocabularies", "derived/scores/coverage_sealed.tsv"),
                   ("authority_record", "results/summary_symbols_{organism}_sealed.tsv"),
                   ("authority_record", "results/score_retired_{organism}_sealed.md"),
                   ("crossmodal", "scores/{label}/rates_sealed.tsv"),
                   ("crossmodal", "scores/{label}/network/edges_sealed.tsv"),
                   ("survey", "records/census/analysis_idtrack-{label}_sealed.json"),
                   ("survey", "records/census/figure1_series_sealed.tsv"),
                   ("survey", "records/census/guessers_compared_sealed.jsonl")):
        assert pat in S.declaration(n).SEALED, (n, pat)


def _is_twin(path):
    return "_sealed." in os.path.basename(path)


def _published_name(twin):
    head, tail = os.path.split(twin)
    return os.path.join(head, tail.replace("_sealed.", ".", 1))


def test_every_twin_of_a_published_table_is_sealed_and_no_step_reading_idtrack_publishes_a_twin():
    """A summary of IDTrack's routes is written for three halves into a published file and its sealed twin
    (`<name>_sealed.<ext>` beside it, written by the same steps; docs/fold.md): the twin of every published table, and
    every twin a step reading IDTrack's answers writes, is declared in `SEALED` and never published."""
    import fnmatch
    twins = 0
    for n in S.experiment_names():
        decl = S.declaration(n)
        sealed, publish = getattr(decl, "SEALED", {}), list(decl.PUBLISH)
        written = {w for st in decl.STEPS for w in st.writes}
        for st in decl.STEPS:
            for w in st.writes:
                if _is_twin(w) and _published_name(w) in publish:
                    twins += 1
                    assert w in sealed, (n, st.name, w)
                    assert not any(fnmatch.fnmatch(w, p) or fnmatch.fnmatch(p, w) for p in publish), (n, w)
                if st.package and _is_twin(w) and _published_name(w) in written:  # a twin of IDTrack's outcomes
                    assert w in sealed, (n, st.name, w)
        reading = [w for st in decl.STEPS if st.package for w in st.writes]
        for p in publish:  # a twin sits beside the table it splits, written too
            twin = _is_twin(p) and _published_name(p) in written
            assert not (twin and any(fnmatch.fnmatch(p, w) for w in reading)), (n, p)
    assert twins >= 30
    # the twins of the experiments that ask the sealed half and summarise it (each declared sealed)
    for n, twin in (("connected", "derived/score/summary_{organism}_idtrack-{label}_sealed.tsv"),
                    ("knowledge", "scores/{label}/rates_sealed.tsv"), ("uc_gwas", "scores/{label}/rates_sealed.tsv"),
                    ("tools", "tables/followed_sealed.tsv"),
                    ("rebuild", "products/{organism}/scores/judged_rates_sealed.tsv"),
                    ("uc_lists", "derived/scores/{label}/pooled_sealed.tsv"),
                    ("uc_models", "derived/tables/{label}/classify_pooled_sealed.tsv"),
                    ("uc_lncrna", "scores/{label}/headline_sealed.tsv")):
        decl = S.declaration(n)
        assert twin in decl.SEALED and twin not in decl.PUBLISH, (n, twin)
        assert any(twin in st.writes for st in decl.STEPS), (n, twin)


def _of_record(root, monkeypatch, installed="9.9.9"):
    """The fixture's configuration made a run of record, with `installed` as the installed IDTrack's version."""
    cfg = root / "idtrack-repro.toml"
    cfg.write_text(cfg.read_text().replace("[data]\n", "[data]\nof_record = true\n", 1))
    monkeypatch.setattr(S, "installed_label", lambda: installed, raising=False)
    CFG.reset()
    FO._EXERCISE.clear()


def _tree(folder):
    """{path: bytes} of every file under a folder (empty where it does not exist)."""
    out = {}
    for dp, _, fns in os.walk(folder):
        for f in fns:
            out[os.path.join(dp, f)] = open(os.path.join(dp, f), "rb").read()
    return out


def test_publish_compare_says_per_file_same_differs_or_missing_and_writes_nothing(root, monkeypatch):
    """A reader's road: the files the present run would publish, each against the committed one, nothing written; the
    sealed half's too, with no run of record and after the opening."""
    decl = _fixture(root, monkeypatch, _sealed_steps())
    decl.PUBLISH = ["out/b.tsv", "out/a_{organism}.tsv"]
    decl.SEALED = {"out/a_{organism}.tsv": "the sealed half's outcomes"}
    monkeypatch.setattr(S, "ROOT", str(root / "repo"))
    S.cmd_run([])
    assert S.cmd_publish(["demo"], out=lambda *a: None) == 0
    pub = root / "repo" / "results" / "experiments"
    (pub / "demo" / "out" / "b.tsv").write_text("another run\n")
    (pub / "demo" / "out" / "a_cow.tsv").unlink()
    before = _tree(root / "repo")
    lines = []
    assert S.cmd_publish(["demo"], out=lines.append, compare=True) == 1
    assert _tree(root / "repo") == before
    assert lines == ["differs\tresults/experiments/demo/out/b.tsv", "same\tresults/experiments/demo/out/a_pig.tsv",
                     "missing\tresults/experiments/demo/out/a_cow.tsv",
                     "# 1 same, 0 measured, 1 differs, 1 missing; 0 problems",
                     "# to the repository: 3 files, 14 bytes; kept in the data root: 0 records, 0 bytes"]
    lines = []
    # not opened: nothing committed
    assert S.cmd_publish(["demo"], out=lines.append, sealed=True, compare=True, list_check=_in_shape) == 1
    assert [x.split("\t")[0] for x in lines[:-2]] == ["missing", "missing"] and _tree(root / "repo") == before
    _of_record(root, monkeypatch)
    assert S.cmd_publish(["demo"], out=lambda *a: None, sealed=True, list_check=_in_shape) == 0
    lines = []
    # after the opening
    assert S.cmd_publish(["demo"], out=lines.append, sealed=True, compare=True, list_check=_in_shape) == 0
    assert lines[-2] == "# 2 same, 0 measured, 0 differs, 0 missing; 0 problems"


def test_a_file_of_costs_is_published_beside_the_tables_and_compared_by_no_byte(root, monkeypatch):
    """`COSTS`: the files of the costs an experiment measures are copied by `publish` with their provenance, and
    `publish --compare` says them `measured`, never `differs`: a measured time differs between two runs of the same
    code. The exercises compare the files of `PUBLISH` alone."""
    from idtrack_reproducibility.experiments import exercise as EX
    decl = _fixture(root, monkeypatch, _steps())
    decl.COSTS = ("out/a_{organism}.tsv",)
    monkeypatch.setattr(S, "ROOT", str(root / "repo"))
    S.cmd_run([])
    assert S.cmd_publish(["demo"], out=lambda *a: None) == 0
    pub = root / "repo" / "results" / "experiments"
    assert sorted(os.listdir(pub / "demo" / "out")) == ["a_cow.tsv", "a_pig.tsv", "b.tsv"]
    prov = (pub / "provenance.tsv").read_text()
    assert "results/experiments/demo/out/a_pig.tsv" in prov and "demo:a:pig" in prov
    (pub / "demo" / "out" / "a_pig.tsv").write_text("another run's seconds\n")
    lines = []
    assert S.cmd_publish(["demo"], out=lines.append, compare=True) == 0
    assert lines == ["same\tresults/experiments/demo/out/b.tsv", "measured\tresults/experiments/demo/out/a_pig.tsv",
                     "measured\tresults/experiments/demo/out/a_cow.tsv",
                     "# 1 same, 2 measured, 0 differs, 0 missing; 0 problems",
                     "# to the repository: 3 files, 14 bytes; kept in the data root: 0 records, 0 bytes"]
    assert sorted(EX._published_files("demo")) == ["out/b.tsv"]


def test_every_file_of_costs_is_a_declared_output_published_apart_from_the_headline_tables():
    us = S.units()
    for n in S.experiment_names():
        decl = S.declaration(n)
        for pat in getattr(decl, "COSTS", ()):
            assert [w.step.name for w in S.writers_of(n, pat, us)], (n, pat)
            assert pat not in decl.PUBLISH and pat not in getattr(decl, "SEALED", {}), (n, pat)
    assert {"tables/{label}/costs.tsv", "undated_call/{label}.tsv"} <= set(S.declaration("recount").COSTS)


def test_every_writer_of_a_sealed_file_reads_idtracks_answers():
    """A sealed file is opened for a version of IDTrack: its provenance row names that version, which `check` holds
    against the fold's log."""
    us = S.units()
    for n in S.experiment_names():
        for pat in getattr(S.declaration(n), "SEALED", {}):
            assert all(S.reads_package(w, us) for w in S.writers_of(n, pat, us)), (n, pat)


def _sealed_steps():
    """The invented steps, both reading IDTrack's answers (as every writer of a sealed file does)."""
    import dataclasses
    return [dataclasses.replace(s, package=True) for s in _steps()]


def test_publish_sealed_with_a_writer_not_current_changes_nothing(root, monkeypatch):
    """The opening decides everything before it removes, copies or records a file: one sealed writer that is not
    current stops it with nothing under sealed/, the provenance table and the fold's log as they were."""
    decl = _fixture(root, monkeypatch, _sealed_steps())
    decl.SEALED = {"out/a_{organism}.tsv": "the sealed half's outcomes", "out/b.tsv": "IDTrack's on both halves"}
    monkeypatch.setattr(S, "ROOT", str(root / "repo"))
    _of_record(root, monkeypatch)
    S.cmd_run([])
    assert S.cmd_publish(["demo"], out=lambda *a: None) == 0
    pub = root / "repo" / "results" / "experiments"
    head = "\t".join(S.FOLD_LOG_COLS)
    (pub / S.FOLD_LOG).write_text(f"{head}\n2026-12-05\tdeclared\ta rule\t9.9.9\tdemo\t\n")
    (root / "data" / "experiments" / "demo" / "out" / "a_cow.tsv").write_text("edited after it was made\n")
    before = _tree(pub)
    lines = []
    assert S.cmd_publish(["demo"], out=lines.append, sealed=True, list_check=_in_shape) == 1
    assert _tree(pub) == before and not (pub / "sealed").exists()
    assert any("demo:a:cow" in x and "not current" in x for x in lines)
    assert S.opened_before("9.9.9") == set()  # nothing was opened: the opening can be made once the step is current


def test_publish_sealed_runs_only_under_a_run_of_record_with_no_problem(root, monkeypatch):
    decl = _fixture(root, monkeypatch, _sealed_steps())
    decl.SEALED = {"out/a_{organism}.tsv": "the sealed half's outcomes"}
    monkeypatch.setattr(S, "ROOT", str(root / "repo"))
    S.cmd_run([])
    pub = root / "repo" / "results" / "experiments"
    with pytest.raises(SystemExit, match="run of record"):
        S.cmd_publish(["demo"], out=lambda *a: None, sealed=True, list_check=_in_shape)
    _of_record(root, monkeypatch, installed="10.0.0")  # the configured label is not the installed IDTrack's version
    with pytest.raises(SystemExit, match="label"):
        S.cmd_publish(["demo"], out=lambda *a: None, sealed=True, list_check=_in_shape)
    assert not (pub / "sealed").exists() and not (pub / S.FOLD_LOG).exists()


def test_check_reports_a_sealed_file_whose_opening_the_log_does_not_hold(root, monkeypatch):
    decl = _fixture(root, monkeypatch, _sealed_steps())
    decl.SEALED = {"out/a_{organism}.tsv": "the sealed half's outcomes"}
    monkeypatch.setattr(S, "ROOT", str(root / "repo"))
    _of_record(root, monkeypatch)
    S.cmd_run([])
    assert S.cmd_publish(["demo"], out=lambda *a: None, sealed=True, list_check=_in_shape) == 0
    pub = root / "repo" / "results" / "experiments"
    problems = []
    S.check_published(problems)
    assert problems == []
    log = (pub / S.FOLD_LOG).read_text().splitlines()
    (pub / S.FOLD_LOG).write_text("\n".join(x for x in log if "\topened\t" not in x) + "\n")
    S.check_published(problems)
    assert sorted(p[1] for p in problems) == [f"results/experiments/sealed/demo/out/a_{o}.tsv" for o in ("cow", "pig")]
    assert all("no `opened` row" in p[2] and "9.9.9" in p[2] for p in problems)


def test_publish_sealed_opens_the_sealed_half_once_and_writes_the_fold_log(root, monkeypatch):
    decl = _fixture(root, monkeypatch, _sealed_steps())
    decl.SEALED = {"out/a_{organism}.tsv": "the sealed half's outcomes"}
    monkeypatch.setattr(S, "ROOT", str(root / "repo"))
    _of_record(root, monkeypatch)
    S.cmd_run([])
    assert S.cmd_publish(["demo"], out=lambda *a: None) == 0
    pub = root / "repo" / "results" / "experiments"
    assert not (pub / "sealed").exists() and not (pub / S.FOLD_LOG).exists()
    lines = []
    assert S.cmd_publish(["demo"], out=lines.append, sealed=True, list_check=_in_shape) == 0
    assert sorted(os.listdir(pub / "sealed" / "demo" / "out")) == ["a_cow.tsv", "a_pig.tsv"]
    log = (pub / S.FOLD_LOG).read_text().splitlines()
    assert log[0].split("\t") == S.FOLD_LOG_COLS
    assert log[1].split("\t")[1:] == ["opened", "the sealed half opened: 2 tables published into the repository, 0 "
                                      "records kept in the data root", "9.9.9", "demo", "2"]
    with pytest.raises(SystemExit, match="opened for IDTrack 9.9.9 already"):
        S.cmd_publish(["demo"], out=lambda *a: None, sealed=True, list_check=_in_shape)
    # publishing the headline tables again keeps the opened files and their provenance
    assert S.cmd_publish(["demo"], out=lambda *a: None) == 0
    assert (pub / "sealed" / "demo" / "out" / "a_pig.tsv").exists() and (pub / "demo" / "out" / "b.tsv").exists()
    problems = []
    S.check_published(problems)
    assert problems == []

def _prov(pub):
    import csv
    with open(pub / "provenance.tsv", newline="") as fh:
        return {r["file"]: r for r in csv.DictReader(fh, delimiter="\t")}


def test_the_opening_publishes_the_tables_and_keeps_the_records_in_the_data_root(root, monkeypatch):
    """A record of the sealed half (`SEALED_RECORDS`) is not copied: its row of provenance names it under sealed/,
    with its source in the data root, its size and SHA-256 and the SHA-256 of its content, kept `data`; the tables are
    copied as before. The fold's log counts both kinds, and `check` holds each record against the data root where one
    is present and counts it as skipped where none is."""
    import hashlib
    decl = _fixture(root, monkeypatch, _sealed_steps())
    decl.SEALED = {"out/a_{organism}.tsv": "the sealed half's lines", "out/b.tsv": "the sealed half's rates"}
    decl.SEALED_RECORDS = ("out/a_{organism}.tsv",)
    monkeypatch.setattr(S, "ROOT", str(root / "repo"))
    _of_record(root, monkeypatch)
    S.cmd_run([])
    lines = []
    assert S.cmd_publish(["demo"], out=lines.append, sealed=True, list_check=_in_shape) == 0
    pub = root / "repo" / "results" / "experiments"
    assert sorted(os.listdir(pub / "sealed" / "demo" / "out")) == ["b.tsv"]
    assert any(x.startswith("1 files published into the repository (6 bytes), 2 records kept in the data root (8 "
                            "bytes)") for x in lines)
    prov = _prov(pub)
    data = root / "data" / "experiments" / "demo" / "out" / "a_pig.tsv"
    r = prov["results/experiments/sealed/demo/out/a_pig.tsv"]
    digest = hashlib.sha256(data.read_bytes()).hexdigest()
    assert (r["kept"], r["source"], r["bytes"], r["sha256"], r["content_sha256"], r["idtrack"]) == (
        "data", "experiments/demo/out/a_pig.tsv", "4", digest, digest, "9.9.9")
    t = prov["results/experiments/sealed/demo/out/b.tsv"]
    assert (t["kept"], t["bytes"], t["content_sha256"]) == ("repository", "6", "")
    log = (pub / S.FOLD_LOG).read_text().splitlines()
    assert log[1].split("\t")[1:] == ["opened", "the sealed half opened: 1 tables published into the repository, 2 "
                                      "records kept in the data root", "9.9.9", "demo", "3"]
    problems, skipped = [], []
    S.check_published(problems, skipped)
    assert problems == [] and skipped == []
    lines = []
    assert S.cmd_publish(["demo"], out=lines.append, sealed=True, compare=True, list_check=_in_shape) == 0
    assert "same\tresults/experiments/sealed/demo/out/a_cow.tsv\t(kept in the data root)" in lines
    assert lines[-1] == "# to the repository: 1 files, 6 bytes; kept in the data root: 2 records, 8 bytes"
    # publishing the headline tables again keeps the records' rows
    assert S.cmd_publish(["demo"], out=lambda *a: None) == 0
    assert "results/experiments/sealed/demo/out/a_cow.tsv" in _prov(pub)
    # the record changed in the data root: the check and the comparison say so
    data.write_text("pog\n")
    problems = []
    S.check_published(problems, skipped)
    assert [(w, "differs from its provenance" in m) for _, w, m in problems] == [
        ("results/experiments/sealed/demo/out/a_pig.tsv", True)]
    # without the data root the records are counted as skipped, never as passed
    os.rename(root / "data", root / "elsewhere")
    problems, skipped = [], []
    S.check_published(problems, skipped)
    assert problems == [] and skipped and "2 records of the sealed half" in skipped[0]
    os.rename(root / "elsewhere", root / "data")
    # a record that lies in the repository is a problem: the row says it is kept in the data root
    (pub / "sealed" / "demo" / "out" / "a_cow.tsv").write_text("cow\n")
    problems = []
    S.check_published(problems, [])
    assert ("results/experiments/sealed/demo/out/a_cow.tsv" in {w for _, w, _ in problems})


def test_a_sealed_table_over_the_ceiling_stops_the_opening(root, monkeypatch):
    """A sealed file to be copied that is larger than the ceiling stops the opening before anything is removed,
    copied or recorded; declared a record, it is kept in the data root and the opening goes on. A file under sealed/
    over the ceiling is a problem of `check`."""
    decl = _fixture(root, monkeypatch, _sealed_steps())
    decl.SEALED = {"out/a_{organism}.tsv": "the sealed half's rates", "out/b.tsv": "the sealed half's lines"}
    decl.SEALED_RECORDS = ()
    monkeypatch.setattr(S, "ROOT", str(root / "repo"))
    monkeypatch.setattr(S, "SEALED_TABLE_CEILING", 5)  # b.tsv holds 6 bytes, a_<organism>.tsv 4
    _of_record(root, monkeypatch)
    S.cmd_run([])
    assert S.cmd_publish(["demo"], out=lambda *a: None) == 0
    pub = root / "repo" / "results" / "experiments"
    before = _tree(pub)
    lines = []
    assert S.cmd_publish(["demo"], out=lines.append, sealed=True, list_check=_in_shape) == 1
    assert _tree(pub) == before and S.opened_before("9.9.9") == set()
    assert [x for x in lines if x.startswith("problem:")] == [
        "problem: demo: out/b.tsv is to be copied into the repository and holds 6 bytes, over the ceiling of 5: a "
        "record is declared in SEALED_RECORDS and kept in the data root"]
    lines = []
    assert S.cmd_publish(["demo"], out=lines.append, sealed=True, compare=True, list_check=_in_shape) == 1
    assert any("over the ceiling" in x for x in lines)
    decl.SEALED_RECORDS = ("out/b.tsv",)
    assert S.cmd_publish(["demo"], out=lambda *a: None, sealed=True, list_check=_in_shape) == 0
    problems = []
    S.check_published(problems, [])
    assert problems == []
    (pub / "sealed" / "demo" / "out" / "a_pig.tsv").write_text("larger than five\n")
    S.check_published(problems, [])
    assert any(w == "results/experiments/sealed/demo/out/a_pig.tsv" and "over the ceiling" in m
               for _, w, m in problems)


def test_publish_refuses_a_source_that_holds_an_absolute_path(root, monkeypatch):
    """A source file that holds an absolute path stops publishing the headline tables and the opening, before
    anything is removed, copied or recorded, a record kept in the data root too; the problem names the file and the
    line, never the path (a cell of the file); `--compare` reports the same."""
    steps = _sealed_steps()
    steps[1] = dataclasses.replace(steps[1], args=("{root}/out/b.tsv", "read", "{root}/out/a_pig.tsv"))
    decl = _fixture(root, monkeypatch, steps)
    decl.SEALED = {"out/b.tsv": "the sealed half's lines"}
    decl.SEALED_RECORDS = ("out/b.tsv",)
    monkeypatch.setattr(S, "ROOT", str(root / "repo"))
    _of_record(root, monkeypatch)
    S.cmd_run([])
    pub = root / "repo" / "results" / "experiments"
    for kw in (dict(), dict(sealed=True), dict(compare=True), dict(sealed=True, compare=True)):
        lines = []
        assert S.cmd_publish(["demo"], out=lines.append, list_check=_in_shape, **kw) == 1, kw
        found = [x for x in lines if x.startswith("problem:")]
        assert found == ["problem: demo: out/b.tsv:1 holds an absolute path (a file of the machine that made it)"], kw
        assert not any(str(root) in x for x in lines)
    assert not pub.exists()


def test_content_sha256_reads_a_compressed_file_through():
    """A record's content digest is that of its decompressed bytes: two compressions of one table, written at other
    times, have the same."""
    import gzip
    import tempfile
    with tempfile.TemporaryDirectory() as d:
        a, b = os.path.join(d, "a.tsv.gz"), os.path.join(d, "b.tsv.gz")
        for p, t in ((a, 1), (b, 2)):
            with open(p, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=t) as fh:
                fh.write(b"gene\tclass\nG1\tright\n")
        assert S.sha256_file(a) != S.sha256_file(b) and S.content_sha256(a) == S.content_sha256(b)


def test_absolute_paths_are_found_across_the_pieces_a_large_file_is_read_in(tmp_path, monkeypatch):
    """The scan reads a file in pieces: a path on a line that a piece cuts is found, with its line number, the first
    of each line alone, in a plain and in a compressed file."""
    text = "x\n" * 3 + "a\t/srv/run/one.tsv\n" + "y\n" * 10 + "b\t/srv/run/two.tsv\tand /srv/run/more\n"
    (tmp_path / "big.tsv").write_text(text)
    with gzip.open(tmp_path / "big.tsv.gz", "wt") as fh:
        fh.write(text)
    for size in (1, 3, 7, 16, 1 << 24):
        monkeypatch.setattr(S, "_PIECE", size)
        for name in ("big.tsv", "big.tsv.gz"):
            assert S.absolute_paths(str(tmp_path / name)) == [(4, "/srv/run/one.tsv"), (15, "/srv/run/two.tsv")], \
                (size, name)


def test_every_sealed_file_is_a_table_or_a_record_and_no_reader_of_the_paper_reads_a_record():
    """Each experiment with sealed files declares which of them are records (`SEALED_RECORDS`, patterns of its
    `SEALED`); no record is the sealed twin of a published table; no stated number of the list reads a record, and
    the first figure's sealed files (IDTrack's dating of the pilot lists of the series held out) are tables (the
    figure's own reading of them: tests/test_paper.py)."""
    import csv

    from idtrack_reproducibility.experiments.sealed_twin import twin_path
    from idtrack_reproducibility.paper import sources, stated
    problems = []
    S.check_declarations(problems)
    assert not [p for p in problems if "SEALED" in p[2]]
    for n in S.experiment_names():
        decl = S.declaration(n)
        sealed = getattr(decl, "SEALED", {})
        assert not sealed or hasattr(decl, "SEALED_RECORDS"), n
        assert set(S.sealed_records(n)) <= set(sealed), n
        twins = {twin_path(p) for p in getattr(decl, "PUBLISH", ())}
        assert not twins & set(S.sealed_records(n)), n
    with open(os.path.join(S.ROOT, "results", "paper", "stated.tsv"), newline="") as fh:
        files = {r["file"] for r in csv.DictReader(fh, delimiter="\t")}
    sealed_files = [f[len(sources.SEALED_PREFIX):].partition("/") for f in files
                    if f.startswith(sources.SEALED_PREFIX)]
    assert sealed_files and not [(e, rel) for e, _, rel in sealed_files if stated.is_record(e, rel)]
    survey = S.declaration("survey")
    first = [f"records/series_datings_{o}_sealed.jsonl" for o in survey.DATED]
    assert all(f in survey.SEALED and not stated.is_record("survey", f) for f in first)
    # the label is filled before a pattern is matched: a record named `<x>_{label}.tsv` is no table beside it
    assert stated.is_record("rebuild", "products/homo_sapiens/scores/compare_{label}.tsv")
    assert not stated.is_record("rebuild", "products/homo_sapiens/scores/compare_{label}_summary_sealed.tsv")


def test_the_fold_log_holds_its_declarations_and_only_opened_rows_open(root, monkeypatch):
    """The committed log: its columns, its rows written before any result (`declared`), none of which opens an
    experiment; only `opened` rows open one, so a `breach` or `declared` row of an experiment opened later opens
    nothing; an opening appends `opened` rows after them; the check reads its form."""
    import csv
    with open(os.path.join(S.ROOT, "results", "experiments", S.FOLD_LOG), newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    declared = [r for r in rows if r["event"] == "declared"]
    first = next((i for i, r in enumerate(rows) if r["event"] == "opened"), len(rows))
    assert len(declared) >= 2 and all(r["what"] for r in declared)
    assert not [r for r in rows[first:] if r["event"] == "declared"]  # a declaration precedes every opening
    assert any("newest release of its band" in r["what"] for r in declared)
    assert any("Which half each stated number reads" in r["what"] and "seen.tsv" in r["what"] for r in declared)
    assert {r["event"] for r in rows} <= set(S.FOLD_EVENTS)
    corrected = [r for r in rows if r["event"] == "corrected"]  # what a rule or list says, or the log lacked
    assert corrected and all("no result was read" in r["what"] for r in corrected)
    assert any("seen.tsv" in r["what"] for r in corrected)
    listed = [r for r in rows if r["event"] == "listed"]  # the list of stated numbers and its SHA-256
    assert listed and all(re.search(r"\b[0-9a-f]{64}\b", r["what"]) and r["files"] == "results/paper/stated.tsv"
                          for r in listed)
    breach = [r for r in rows if r["event"] == "breach"]  # a read outside the rule, as it was; it opens nothing
    # each says what rests on it: nothing, or what it names
    assert breach and all(r["experiment"] and ("No row of the list and no decision rests on it" in r["what"]
                                               or "What rests on it: " in r["what"]) for r in breach)
    # a row written after the opening is a breach or a correction, and its last sentence says when it was written
    late = [r for r in rows[first:] if r["event"] != "opened"]
    assert all(r["event"] in ("breach", "corrected") and r["what"].rsplit(". ", 1)[-1].startswith(
        "Written after the opening") for r in late)
    opened = {r["experiment"] for r in rows if r["event"] == "opened" and r["idtrack"] == "0.2.0"}
    assert S.opened_before("0.2.0") == opened  # only `opened` rows open: no `breach`, `declared` or other row
    assert not [r for r in rows[first:] if r["event"] == "listed"]  # the list is fixed once a half is opened
    decl = _fixture(root, monkeypatch, _sealed_steps())
    decl.SEALED = {"out/a_{organism}.tsv": "the sealed half's outcomes"}
    monkeypatch.setattr(S, "ROOT", str(root / "repo"))
    _of_record(root, monkeypatch)
    pub = root / "repo" / "results" / "experiments"
    pub.mkdir(parents=True)
    head = "\t".join(S.FOLD_LOG_COLS)
    (pub / S.FOLD_LOG).write_text(f"{head}\n2026-12-05\tdeclared\ta rule\t9.9.9\tdemo\t\n"
                                  f"2026-12-05\tbreach\ta read outside the rule, as it was\t9.9.9\tdemo\t\n")
    assert S.opened_before("9.9.9") == set()  # neither a declared nor a breach row opens the experiment it names
    S.cmd_run([])
    assert S.cmd_publish(["demo"], out=lambda *a: None, sealed=True, list_check=_in_shape) == 0
    log = (pub / S.FOLD_LOG).read_text().splitlines()
    assert len(log) == 4 and log[1].startswith("2026-12-05\tdeclared") and log[2].startswith("2026-12-05\tbreach")
    assert log[3].split("\t")[1] == "opened"
    assert S.opened_before("9.9.9") == {"demo"} and S.opened_before("9.9.8") == set()
    problems = []
    S.check_published(problems)
    assert problems == []
    relisted = log + ["2026-12-06\tlisted\tthe list again, SHA-256 " + "0" * 64 + "\t0.2.0\t\tresults/paper/stated.tsv"]
    (pub / S.FOLD_LOG).write_text("\n".join(relisted) + "\n")
    late = []
    S.check_published(late)
    assert [p[1] for p in late] == [f"results/experiments/{S.FOLD_LOG}:5"] and "after the opening" in late[0][2]
    (pub / S.FOLD_LOG).write_text("\n".join(log + ["2026-12-06\tdeclared\ta rule after\t0.2.0\t\t"]) + "\n")
    late = []
    S.check_published(late)
    assert [p[1] for p in late] == [f"results/experiments/{S.FOLD_LOG}:5"]
    assert "row `declared` after the opening" in late[0][2]
    (pub / S.FOLD_LOG).write_text(f"{head}\n2026-12-05\tread\ta rule\t\t\t\n")
    S.check_published(problems)
    # the row is no event of the log, and the opened files lose their opening with it
    assert [p[1] for p in problems] == [f"results/experiments/{S.FOLD_LOG}:2"] + [
        f"results/experiments/sealed/demo/out/a_{o}.tsv" for o in ("cow", "pig")]


def test_a_new_version_of_idtrack_submits_every_unit_that_rests_on_it_again(root, monkeypatch):
    _fixture(root, monkeypatch, _steps())
    S.cmd_run([])
    cfg = root / "idtrack-repro.toml"
    cfg.write_text(cfg.read_text().replace('label = "9.9.9"', 'label = "10.0.0"'))
    CFG.reset()
    us = S.units()
    assert S.status(us["demo:b"], us) == ("stale", "changed: label")
    assert S.status(us["demo:a:pig"], us)[0] == "current"  # a step that reads no answer of IDTrack is kept
    lines = []
    S.cmd_submit([], dry=True, out=lines.append)
    assert [x for x in lines if x.startswith("#")] == ["# demo:a:pig: current", "# demo:a:cow: current",
                                                        "# 1 jobs (dry: nothing submitted)"]

def test_jobs_go_to_slurm_only_with_a_named_partition(root, monkeypatch):
    _fixture(root, monkeypatch, _steps())
    lines = []
    S.cmd_submit(["demo:a:pig"], only=True, dry=True, out=lines.append)
    assert "-p '<partition>'" in lines[0]  # the configuration names none: shown, not taken from any cluster
    with pytest.raises(SystemExit, match=r"\[jobs.slurm\] partition"):
        S.cmd_submit(["demo:a:pig"], only=True, out=lambda *a: None)
    from idtrack_reproducibility import jobs as J
    with pytest.raises(SystemExit, match=r"\[jobs.slurm\] partition"):
        J.slurm_partition()
    monkeypatch.setenv("IDTRACK_REPRO_SLURM_PARTITION", "p1")
    CFG.reset()
    assert J.slurm_partition() == "p1"

# --- adopting a stamped run -------------------------------------------------------------------------------------


def _target(root, monkeypatch, name="target"):
    """The configuration of a second data root (the store a run is adopted into)."""
    cfg = root / f"{name}.toml"
    cfg.write_text(f'[data]\nroot = "{root / name}"\n[experiments]\nlabel = "9.9.9"\n'
                   f'graphs = "{root / "graphs"}"\n[jobs]\nname_prefix = "t_"\n')
    monkeypatch.setenv("IDTRACK_REPRO_CONFIG", str(cfg))
    CFG.reset()
    return root / name / "experiments" / "demo"


def test_adopt_writes_a_runs_stamps_only_where_every_output_is_the_same(root, monkeypatch):
    from idtrack_reproducibility.experiments import adopt as AD
    _fixture(root, monkeypatch, _steps())
    S.cmd_run([])
    run = root / "data" / "experiments"
    store = _target(root, monkeypatch)
    (store / "out").mkdir(parents=True)
    for f in ("a_pig.tsv", "a_cow.tsv"):
        (store / "out" / f).write_bytes((run / "demo" / "out" / f).read_bytes())
    (store / "out" / "b.tsv").write_text("made otherwise\n")
    with pytest.raises(SystemExit, match="--from"):
        AD.cmd_adopt([], None)
    with pytest.raises(SystemExit, match="no stamp"):
        AD.cmd_adopt([], str(root / "graphs"))
    lines = []
    AD.cmd_adopt([], str(root / "data"), dry=True, out=lines.append)
    assert lines[:2] == ["demo:a:pig\tadopted", "demo:a:cow\tadopted"]
    assert lines[2] == "demo:b\tdiffers\tdemo/out/b.tsv: content"
    assert lines[-1] == "# 0 current, 2 adopted, 1 differs, 0 absent of 3 units (dry run: nothing written)"
    assert not (store / ".stamps").exists()  # a dry run writes nothing
    lines = []
    AD.cmd_adopt([], str(run), out=lines.append)
    us = S.units()
    assert {i: S.status(u, us)[0] for i, u in us.items()} == {"demo:a:pig": "current", "demo:a:cow": "current",
                                                              "demo:b": "unstamped"}
    rec = S.read_stamp(us["demo:a:pig"])
    assert set(rec["adopted"]) == {"made", "at"} and str(root) not in json.dumps(rec["adopted"])
    assert (store / "out" / "b.tsv").read_text() == "made otherwise\n"  # a unit that differs is not touched
    # the run's derived files, asked for: copied over the store's and stamped
    lines = []
    AD.cmd_adopt([], str(run), take_derived=True, out=lines.append)
    assert lines[:3] == ["demo:a:pig\tcurrent", "demo:a:cow\tcurrent", "demo:b\ttaken\tdemo/out/b.tsv: content"]
    assert (store / "out" / "b.tsv").read_text() == "9.9.9\n"
    us = S.units()
    assert S.status(us["demo:b"], us)[0] == "current"


def test_adopt_refuses_a_run_that_belongs_to_an_exercise(root, monkeypatch):
    """An exercise's data root (its marker, its list of what it made), given as the data root or as its experiments
    location, is no run to adopt from, whatever its stamps."""
    from idtrack_reproducibility.experiments import adopt as AD
    from idtrack_reproducibility.experiments import exercise as EX
    _fixture(root, monkeypatch, _steps())
    S.cmd_run([])
    _target(root, monkeypatch)
    for mark in (FO.MARKER, EX.MANIFEST):
        (root / "data" / mark).write_text("split\n")
        for given in (root / "data", root / "data" / "experiments"):
            with pytest.raises(SystemExit, match=f"{mark}.*exercise"):
                AD.cmd_adopt([], str(given), take_derived=True, out=lambda *a: None)
        (root / "data" / mark).unlink()
    assert not (root / "target").exists()


def test_adopt_lists_a_changed_stamp_a_wait_and_an_absent_stamp(root, monkeypatch):
    from idtrack_reproducibility.experiments import adopt as AD
    _fixture(root, monkeypatch, _steps())
    S.cmd_run([])
    run = root / "data" / "experiments"
    os.remove(run / "demo" / ".stamps" / "demo__a__cow.json")
    store = _target(root, monkeypatch)
    (store / "out").mkdir(parents=True)
    for f in ("a_pig.tsv", "a_cow.tsv", "b.tsv"):
        (store / "out" / f).write_bytes((run / "demo" / "out" / f).read_bytes())
    lines = []
    AD.cmd_adopt([], str(run), take_derived=True, out=lines.append)
    assert lines[1] == "demo:a:cow\tabsent\tno stamp in the run"
    assert lines[2] == "demo:b\tdiffers\twaits for demo:a:cow (not current in the store)"
    # the present code computes another stamp (here: another label): nothing is adopted, whatever the outputs
    (root / "target.toml").write_text((root / "target.toml").read_text().replace("9.9.9", "10.0.0"))
    CFG.reset()
    lines = []
    AD.cmd_adopt(["demo:b"], str(run), out=lines.append)
    assert lines[-2].startswith("demo:b\tdiffers\tstamp: label;")


def test_take_derived_decides_for_the_whole_unit_before_it_copies(root, monkeypatch):
    # the run made one file of a pattern; the store holds it with another content and a second file the run did not
    # make: the unit is refused, and the first file is not overwritten either
    from idtrack_reproducibility.experiments import adopt as AD
    steps = [S.Step("c", "fixture_steps.write", "pattern", args=("{root}/out/c_1.tsv", "made"), writes=("out/c_*.tsv",),
                    measured="t")]
    _fixture(root, monkeypatch, steps)
    S.cmd_run([])
    run = root / "data" / "experiments"
    store = _target(root, monkeypatch)
    (store / "out").mkdir(parents=True)
    (store / "out" / "c_1.tsv").write_text("other\n")
    (store / "out" / "c_2.tsv").write_text("not the run's\n")
    lines = []
    AD.cmd_adopt([], str(run), take_derived=True, out=lines.append)
    assert lines[0].startswith("demo:c\tdiffers\tdemo/out/c_1.tsv: content; demo/out/c_2.tsv: extra in the store")
    assert (store / "out" / "c_1.tsv").read_text() == "other\n" and not (store / ".stamps").exists()


def test_adopt_finds_a_graph_in_each_stores_own_graphs_folder(root, monkeypatch):
    from idtrack_reproducibility.experiments import adopt as AD
    graph = S.Unit("idtrack", S.Step("graph", "m"), "pig")
    run = str(root / "run" / "experiments")
    mine, theirs = AD._store_path(os.path.join("idtrack", "graphs", "graph_pig.npz"), run, graph)
    assert mine == os.path.join(S.graphs_folder(), "graph_pig.npz")
    assert theirs == os.path.join(run, "idtrack", "graphs", "graph_pig.npz")
    other = S.Unit("demo", S.Step("a", "m"))
    assert AD._store_path("demo/out/a.tsv", run, other)[0] == os.path.join(S.experiments_root(), "demo/out/a.tsv")


def test_adopt_compares_compressed_files_by_content_and_never_writes_fetched_files(tmp_path):
    from idtrack_reproducibility.experiments import adopt as AD
    a, b, c = tmp_path / "a.tsv.gz", tmp_path / "b.tsv.gz", tmp_path / "c.tsv.gz"
    with gzip.GzipFile(a, "wb", mtime=1) as fh:
        fh.write(b"x\ty\n")
    with gzip.GzipFile(b, "wb", mtime=2, compresslevel=1) as fh:
        fh.write(b"x\ty\n")
    with gzip.GzipFile(c, "wb", mtime=1) as fh:
        fh.write(b"x\tz\n")
    assert a.read_bytes() != b.read_bytes() and AD.same_content(a, b) and not AD.same_content(a, c)
    assert AD._in_raw(os.path.join("demo", "raw", "f.txt")) and not AD._in_raw(os.path.join("demo", "out", "raw"))
    assert not AD._take(None, {}, str(tmp_path), [os.path.join("demo", "raw", "f.txt") + ": content"])

# --- manifests, the check of a store, the mirror --------------------------------------------------------------


def _store(folder, files, unindexed=()):
    """A named store: `files` {name: bytes} each with its request's row in index.jsonl."""
    os.makedirs(folder, exist_ok=True)
    with open(os.path.join(folder, "index.jsonl"), "a") as fh:
        for name, body in files.items():
            p = os.path.join(folder, name)
            os.makedirs(os.path.dirname(p), exist_ok=True)
            open(p, "wb").write(body)
            rid = hashlib.sha256(name.encode()).hexdigest()[:32]
            fh.write(json.dumps(dict(request_id=rid, url=f"https://example.org/{name}", params={}, endpoint=name,
                                     file=name, bytes=len(body), sha256=hashlib.sha256(body).hexdigest(),
                                     asked_at="2026-11-30T10:00:00+00:00", http_status=200, error=None)) + "\n")
    for name, body in dict(unindexed).items():
        open(os.path.join(folder, name), "wb").write(body)


def test_manifest_check_classes_and_mirror(root, monkeypatch):
    _fixture(root, monkeypatch, _steps())
    monkeypatch.setattr(SO, "HERE", str(root / "repo_experiments"))
    os.makedirs(root / "repo_experiments" / "demo")
    record = root / "record" / "demo" / "raw"
    _store(str(record), {"files/a.txt": b"alpha", "files/b.txt": b"beta", "files/c.txt": b"gamma"},
           unindexed={"COPIED.txt": b"kept by hand"})
    assert SO.cmd_manifest("demo", str(record), out=lambda *a: None) == 0
    rows = SO.read_manifest("demo")
    assert {r["path"]: (r["source"], r["reproducible"]) for r in rows} == {
        "files/a.txt": ("a host", "exact"), "files/b.txt": ("a host", "exact"), "files/c.txt": ("a host", "exact"),
        "COPIED.txt": ("the rest", "stored")}
    # a store fetched again: a the same, b changed at the source, c not fetched, d new
    local = root / "data" / "experiments" / "demo" / "raw"
    _store(str(local), {"files/a.txt": b"alpha", "files/b.txt": b"beta, revised", "files/d.txt": b"delta"})
    got = {r["path"]: c for c, _, r in SO.compare("demo")}
    assert got == {"files/a.txt": "same", "files/b.txt": "changed", "files/c.txt": "gone", "COPIED.txt": "gone",
                   "files/d.txt": "new"}
    # the mirror holds what the store lacks: c and the copy are taken from it, with c's index row
    counts = SO.seed("demo", base=str(root / "record"), out=lambda *a: None)
    assert counts == dict(taken=2, held=1, indexed=0, later_in_store=0, absent=0, differs=0, exists=1)
    got = {r["path"]: c for c, _, r in SO.compare("demo")}
    assert got["files/c.txt"] == "same" and got["COPIED.txt"] == "same"
    rows = [json.loads(x) for x in open(local / "index.jsonl")]
    assert rows[-1]["file"] == "files/c.txt" and rows[-1]["asked_at"] == "2026-11-30T10:00:00+00:00"
    # the same file under another request (taken in by the record, fetched here from its address) is the same
    rows_m = SO.read_manifest("demo")
    moved = [dict(r, request_id="0" * 32) if r["path"] == "files/a.txt" else r for r in rows_m]
    got = {r["path"]: (c, d) for c, d, r in SO.compare("demo", manifest=moved)}
    assert got["files/a.txt"] == ("same", "stored under another request")
    # a mirror's file whose bytes differ from the manifest is not taken
    (local / "files" / "c.txt").unlink()
    open(record / "files" / "c.txt", "wb").write(b"tampered")
    (local / "index.jsonl").write_text("".join(json.dumps(r) + "\n" for r in rows[:-1]))
    assert SO.seed("demo", base=str(root / "record"), out=lambda *a: None)["differs"] == 1


def test_the_seed_records_a_file_found_without_its_row_and_meets_a_stale_temporary_file(root, monkeypatch):
    """A seed stopped between a file and its row: the next seed records the row of the file it finds under its name
    with the manifest's bytes (the mirror's row, nothing asked); a stale temporary file of the seed is taken where
    its bytes are the manifest's and kept as it is where they are not; a cut row of an index stops no reader."""
    import requests

    def asked(*a, **k):
        raise AssertionError("the network was asked")

    monkeypatch.setattr(requests, "get", asked)
    _fixture(root, monkeypatch, _steps())
    monkeypatch.setattr(SO, "HERE", str(root / "repo_experiments"))
    os.makedirs(root / "repo_experiments" / "demo")
    record = root / "record" / "demo" / "raw"
    _store(str(record), {"files/a.txt": b"alpha", "files/b.txt": b"beta", "files/c.txt": b"gamma"})
    assert SO.cmd_manifest("demo", str(record), out=lambda *a: None) == 0
    local = root / "data" / "experiments" / "demo" / "raw"
    os.makedirs(local / "files")
    (local / "files" / "a.txt").write_bytes(b"alpha")  # linked into place, its row not yet written
    (local / "files" / "b.txt.tmp").write_bytes(b"beta")  # written whole, not yet linked
    (local / "files" / "c.txt.tmp").write_bytes(b"gam")  # cut short while written
    counts = SO.seed("demo", base=str(root / "record"), out=lambda *a: None)
    assert counts == dict(taken=2, held=0, indexed=1, later_in_store=0, absent=0, differs=0, exists=0)
    rows = [json.loads(x) for x in open(local / "index.jsonl")]
    assert sorted(r["file"] for r in rows) == ["files/a.txt", "files/b.txt", "files/c.txt"]
    assert (local / "files" / "c.txt.tmp").read_bytes() == b"gam"
    assert (local / "files" / "c.txt").read_bytes() == b"gamma"
    assert not (local / "files" / "b.txt.tmp").exists() and (local / "files" / "b.txt").read_bytes() == b"beta"
    assert {r["path"]: c for c, _, r in SO.compare("demo")} == {f"files/{x}.txt": "same" for x in "abc"}
    assert SO.seed("demo", base=str(root / "record"), out=lambda *a: None)["indexed"] == 0
    with open(local / "index.jsonl", "ab") as fh:
        fh.write(b'{"request_id": "cut')
    assert {r["path"]: c for c, _, r in SO.compare("demo")} == {f"files/{x}.txt": "same" for x in "abc"}


def test_manifest_reads_a_tsv_index(root, monkeypatch):
    _fixture(root, monkeypatch, _steps())
    monkeypatch.setattr(SO, "HERE", str(root / "repo_experiments"))
    os.makedirs(root / "repo_experiments" / "demo")
    record = root / "record" / "demo" / "raw"
    os.makedirs(record / "files")
    open(record / "files" / "x.gz", "wb").write(gzip.compress(b"x", mtime=0))
    sha = hashlib.sha256(open(record / "files" / "x.gz", "rb").read()).hexdigest()
    (record / "INDEX.tsv").write_text("path\turl\tfetched_at\tstatus\tbytes\tsha256\terror\n"
                                      f"files/x.gz\thttps://example.org/x.gz\t2026-11-30T10:00:00+00:00\tcomplete\t"
                                      f"{os.path.getsize(record / 'files' / 'x.gz')}\t{sha}\t\n"
                                      "files/y.gz\thttps://example.org/y.gz\t2026-11-30T10:00:01+00:00\thttp_404\t\t\t\n")
    assert SO.cmd_manifest("demo", str(record), out=lambda *a: None) == 0
    rows = SO.read_manifest("demo")
    assert [(r["path"], r["index"], r["sha256"] == sha) for r in rows] == [("files/x.gz", "INDEX.tsv", True)]



def test_the_mirror_takes_a_table_store_of_folders_per_list_with_its_rows(root, monkeypatch):
    """A table index whose rows name their file by a list's folder (`list_id`, `file`), with an archive's head kept
    as it came (`partial`): the manifest and the mirror key the rows alike, so every file and its row are taken."""
    _fixture(root, monkeypatch, _steps())
    monkeypatch.setattr(SO, "HERE", str(root / "repo_experiments"))
    os.makedirs(root / "repo_experiments" / "demo")
    record = root / "record" / "demo" / "raw"
    files = {"l1/tokens.pkl": b"tokens", "l2/a.tar.gz.head_5": b"head!"}
    lines = ["list_id\taddress\tasked\ttime\tbytes\tsha256\tlast_modified\tstatus\tfile\tnote"]
    for path, body in files.items():
        os.makedirs(record / os.path.dirname(path), exist_ok=True)
        open(record / path, "wb").write(body)
        lid, fn = path.split("/")
        status = "partial" if "head" in fn else "200"
        lines.append(f"{lid}\thttps://example.org/{fn}\tGET\t2026-11-30T10:00:00+00:00\t{len(body)}\t"
                     f"{hashlib.sha256(body).hexdigest()}\t\t{status}\t{fn}\t")
    (record / "index.tsv").write_text("\n".join(lines) + "\n")
    assert SO.cmd_manifest("demo", str(record), out=lambda *a: None) == 0
    assert {r["path"]: r["index"] for r in SO.read_manifest("demo")} == {p: "index.tsv" for p in files}
    counts = SO.seed("demo", base=str(root / "record"), out=lambda *a: None)
    assert counts == dict(taken=2, held=0, indexed=0, later_in_store=0, absent=0, differs=0, exists=0)
    local = root / "data" / "experiments" / "demo" / "raw"
    assert {p: open(local / p, "rb").read() for p in files} == files
    got = open(local / "index.tsv").read().splitlines()
    assert got[0].startswith("list_id\t") and len(got) == 3
    assert {r["path"]: c for c, _, r in SO.compare("demo")} == {p: "same" for p in files}


def _table_store(folder, rows, bare=()):
    """A table-indexed store (`index.tsv`: `name`, `address`, `time`, `status`): `rows` [(name, time, status, body)],
    each body under its name (a refusal kept under a name of its own, as the stores keep it); the rows of the names in
    `bare` carry no bytes and no sha256 (an error kept with its body)."""
    os.makedirs(folder, exist_ok=True)
    p = os.path.join(folder, "index.tsv")
    new = not os.path.exists(p)
    with open(p, "a") as fh:
        if new:
            fh.write("name\taddress\twhat\ttime\tbytes\tsha256\tlast_modified\tstatus\n")
        for name, when, status, body in rows:
            f = os.path.join(folder, name)
            os.makedirs(os.path.dirname(f), exist_ok=True)
            open(f, "wb").write(body)
            size, sha = ("", "") if name in bare else (len(body), hashlib.sha256(body).hexdigest())
            fh.write(f"{name}\thttps://example.org/x\tx\t{when}\t{size}\t{sha}\t\t{status}\n")


def test_a_kept_refusal_of_a_table_store_is_a_file_of_its_request_and_travels_with_its_row(root, monkeypatch):
    """A refusal kept under its own name in a table-indexed store is a stored file of its request: the manifest's row
    carries its index and status, and the seed takes the file with its row, into an empty store and into one that
    holds the earlier refusal; a second seed adds nothing."""
    _fixture(root, monkeypatch, _steps())
    monkeypatch.setattr(SO, "HERE", str(root / "repo_experiments"))
    os.makedirs(root / "repo_experiments" / "demo")
    record = root / "record" / "demo" / "raw"
    _table_store(str(record), [("a.txt", "2026-11-30T10:00:00Z", "200", b"alpha"),
                               ("failed/x.xml.2026-11-30T10:00:01Z", "2026-11-30T10:00:01Z", "500", b"refused, day 1"),
                               ("failed/x.xml.2026-12-05T10:00:01Z", "2026-12-05T10:00:01Z", "500", b"refused, day 2")])
    assert SO.cmd_manifest("demo", str(record), out=lambda *a: None) == 0
    rows = {r["path"]: r for r in SO.read_manifest("demo")}
    assert {p: (r["index"], r["status"]) for p, r in rows.items()} == {
        "a.txt": ("index.tsv", "200"), "failed/x.xml.2026-11-30T10:00:01Z": ("index.tsv", "500"),
        "failed/x.xml.2026-12-05T10:00:01Z": ("index.tsv", "500")}
    local = root / "data" / "experiments" / "demo" / "raw"
    seeded = lambda: SO.seed("demo", base=str(root / "record"), out=lambda *a: None)  # noqa: E731
    assert seeded()["taken"] == 3
    got = open(local / "index.tsv").read().splitlines()
    assert len(got) == 4 and sum("\t500" in x for x in got) == 2
    assert {r["path"]: c for c, _, r in SO.compare("demo")} == {p: "same" for p in rows}
    assert seeded()["taken"] == 0 and len(open(local / "index.tsv").read().splitlines()) == 4
    # a store that holds the earlier refusal with its row takes the later one with its row
    other = root / "other" / "experiments" / "demo" / "raw"
    _table_store(str(other), [("a.txt", "2026-11-30T10:00:00Z", "200", b"alpha"),
                              ("failed/x.xml.2026-11-30T10:00:01Z", "2026-11-30T10:00:01Z", "500", b"refused, day 1")])
    counts = SO.seed("demo", base=str(root / "record"), folder=str(other), out=lambda *a: None)
    assert counts["taken"] == 1 and counts["absent"] == counts["differs"] == counts["exists"] == 0
    got = open(other / "index.tsv").read().splitlines()
    assert len(got) == 4 and got[-1].startswith("failed/x.xml.2026-12-05T10:00:01Z\t")
    assert {r["path"]: c for c, _, r in SO.compare("demo", folder=str(other))} == {p: "same" for p in rows}
    assert SO.seed("demo", base=str(root / "record"), folder=str(other), out=lambda *a: None)["taken"] == 0


def test_a_kept_error_whose_row_has_no_sha256_is_judged_by_its_bytes(root, monkeypatch):
    """An error kept with its body under a row without bytes or sha256: the manifest hashes the file, the seed counts
    the store's copy as held (not as a file of other bytes) and the comparison calls it the same."""
    _fixture(root, monkeypatch, _steps())
    monkeypatch.setattr(SO, "HERE", str(root / "repo_experiments"))
    os.makedirs(root / "repo_experiments" / "demo")
    rows = [("a.txt", "2026-11-30T10:00:00Z", "200", b"alpha"),
            ("x/.failed_error", "2026-11-30T10:00:01Z", "error", b"not a directory")]
    record = root / "record" / "demo" / "raw"
    _table_store(str(record), rows, bare=("x/.failed_error",))
    assert SO.cmd_manifest("demo", str(record), out=lambda *a: None) == 0
    m = {r["path"]: r for r in SO.read_manifest("demo")}
    assert m["x/.failed_error"]["sha256"] == hashlib.sha256(b"not a directory").hexdigest()
    assert m["x/.failed_error"]["status"] == "error"
    local = root / "data" / "experiments" / "demo" / "raw"
    _table_store(str(local), rows, bare=("x/.failed_error",))
    counts = SO.seed("demo", base=str(root / "record"), out=lambda *a: None)
    assert counts["held"] == 2 and counts["taken"] == counts["exists"] == 0
    assert {r["path"]: c for c, _, r in SO.compare("demo")} == {p: "same" for p in m}


def test_a_kept_file_whose_request_was_answered_again_is_the_same(root, monkeypatch):
    """The record keeps a refusal under a request; the store keeps that file and holds a later answer of the request
    (asked again by its fetch): the manifest's file is the same, the later answer new, nothing changed."""
    _fixture(root, monkeypatch, _steps())
    monkeypatch.setattr(SO, "HERE", str(root / "repo_experiments"))
    os.makedirs(root / "repo_experiments" / "demo")
    record = root / "record" / "demo" / "raw"
    _store(str(record), {"files/a.txt": b"alpha", "files/c.failed-1": b"refused"})
    assert SO.cmd_manifest("demo", str(record), out=lambda *a: None) == 0
    assert SO.seed("demo", base=str(root / "record"), out=lambda *a: None)["taken"] == 2
    local = root / "data" / "experiments" / "demo" / "raw"
    rid = hashlib.sha256(b"files/c.failed-1").hexdigest()[:32]
    open(local / "files" / "c.txt", "wb").write(b"gamma")
    with open(local / "index.jsonl", "a") as fh:
        fh.write(json.dumps(dict(request_id=rid, url="https://example.org/c", params={}, endpoint="c", file="files/c.txt",
                                 bytes=5, sha256=hashlib.sha256(b"gamma").hexdigest(), http_status=200,
                                 asked_at="2026-12-01T10:00:00+00:00", error=None)) + "\n")
    got = sorted((c, r["path"]) for c, _, r in SO.compare("demo"))
    assert got == [("new", "files/c.txt"), ("same", "files/a.txt"), ("same", "files/c.failed-1")]


def _answers(folder, answers):
    """One request asked more than once in a named store: `answers` [(file, asked_at, status, body)] in order, each a
    row of the same request id in index.jsonl (the last row is the store's answer)."""
    os.makedirs(folder, exist_ok=True)
    with open(os.path.join(folder, "index.jsonl"), "a") as fh:
        for name, when, status, body in answers:
            p = os.path.join(folder, name)
            os.makedirs(os.path.dirname(p), exist_ok=True)
            open(p, "wb").write(body)
            fh.write(json.dumps(dict(request_id="r" * 32, url="https://example.org/q", params={}, endpoint="q",
                                     file=name, bytes=len(body), sha256=hashlib.sha256(body).hexdigest(),
                                     asked_at=when, http_status=status, error=None)) + "\n")


def test_the_seed_takes_a_later_answer_of_a_request_beside_the_earlier_one(root, monkeypatch):
    """The mirror holds a refusal and then an answer of one request, the store the refusal alone: the seed takes the
    answer beside the refusal (never over it) with its row, so that the store reads the request as the mirror does;
    a second seed takes nothing. Where the store's answer is the later one, nothing is taken and it is reported."""
    _fixture(root, monkeypatch, _steps())
    monkeypatch.setattr(SO, "HERE", str(root / "repo_experiments"))
    os.makedirs(root / "repo_experiments" / "demo")
    record = root / "record" / "demo" / "raw"
    refusal = ("q.json.failed-1", "2026-11-30T15:23:34+00:00", 403, b"rate limited")
    answer = ("q.json", "2026-12-05T19:52:49+00:00", 200, b"[the comments]")
    _answers(str(record), [refusal, answer])
    assert SO.cmd_manifest("demo", str(record), out=lambda *a: None) == 0
    rows = {r["path"]: r for r in SO.read_manifest("demo")}
    assert rows["q.json"]["index"] == "index.jsonl" and rows["q.json.failed-1"]["index"] == ""
    local = root / "data" / "experiments" / "demo" / "raw"
    _answers(str(local), [refusal])
    said = []
    counts = SO.seed("demo", base=str(root / "record"), out=said.append)
    assert counts == dict(taken=1, held=1, indexed=0, later_in_store=0, absent=0, differs=0, exists=0)
    assert (local / "q.json").read_bytes() == b"[the comments]" and (local / "q.json.failed-1").read_bytes() == b"rate limited"
    last = [json.loads(x) for x in open(local / "index.jsonl")][-1]
    assert last["file"] == "q.json" and last["asked_at"] == answer[1]
    assert {r["path"]: c for c, _, r in SO.compare("demo")} == {"q.json": "same", "q.json.failed-1": "same"}
    assert SO.seed("demo", base=str(root / "record"), out=lambda *a: None) == dict(
        taken=0, held=2, indexed=0, later_in_store=0, absent=0, differs=0, exists=0)
    # the reverse: the store's answer is the later one; the manifest's earlier answer is not taken, and it is said
    record2 = root / "record2" / "demo" / "raw"
    _answers(str(record2), [answer[:1] + ("2026-11-30T15:23:34+00:00", 200, answer[3]),
                            refusal[:1] + ("2026-12-05T19:52:49+00:00", 403, refusal[3])])
    assert SO.cmd_manifest("demo", str(record2), out=lambda *a: None) == 0
    other = root / "other" / "demo" / "raw"
    _answers(str(other), [refusal[:1] + ("2026-11-30T15:23:34+00:00",) + refusal[2:],
                          answer[:1] + ("2026-12-07T08:00:00+00:00",) + answer[2:]])
    said = []
    counts = SO.seed("demo", base=str(root / "record2"), folder=str(other), out=said.append)
    assert counts["taken"] == 0 and counts["later_in_store"] == 1
    assert any("not taken: the store's answer of its request is later" in x for x in said)
    assert [json.loads(x)["file"] for x in open(other / "index.jsonl")] == ["q.json.failed-1", "q.json"]


def test_fetch_seeds_every_store_before_a_step_runs(root, monkeypatch):
    """A fetching step that waits for another experiment's fetching step: both stores are taken from the mirror
    before either step runs, so neither asks the network for what the mirror holds."""
    import types
    calls = []
    unit = lambda e, f: types.SimpleNamespace(experiment=e, step=types.SimpleNamespace(fetches=f))  # noqa: E731
    sel = {"other:fetch": unit("other", True), "demo:fetch": unit("demo", True)}
    monkeypatch.setattr(SO, "read_manifest", lambda n, path=None: [])
    monkeypatch.setattr(SO, "seed", lambda n, out=print: calls.append(("seed", n)))
    monkeypatch.setattr(SO, "compare", lambda n: [])
    monkeypatch.setattr(SO, "write_check", lambda n, res, out=print: None)
    monkeypatch.setattr(S, "select", lambda targets, only=False: dict(sel))
    monkeypatch.setattr(S, "cmd_run", lambda ids, only=False, force=False: calls.append(("run", tuple(ids))))
    assert SO.cmd_fetch(["demo"], out=lambda *a: None) == 0
    assert calls[:2] == [("seed", "demo"), ("seed", "other")] and calls[2][0] == "run"


def test_fetch_seed_takes_the_mirrors_files_and_runs_no_step(root, monkeypatch):
    """`fetch --seed`: the named stores are taken from the mirror and checked; no step runs, nothing is asked."""
    calls = []
    monkeypatch.setattr(SO, "read_manifest", lambda n, path=None: [])
    monkeypatch.setattr(SO, "seed", lambda n, out=print: calls.append(("seed", n)))
    monkeypatch.setattr(SO, "compare", lambda n: calls.append(("compare", n)) or [])
    monkeypatch.setattr(SO, "write_check", lambda n, res, out=print: None)
    monkeypatch.setattr(S, "cmd_run", lambda ids, only=False, force=False: calls.append(("run", tuple(ids))))
    monkeypatch.delenv("IDTRACK_REPRO_RAW_MIRROR", raising=False)
    with pytest.raises(SystemExit, match="IDTRACK_REPRO_RAW_MIRROR"):
        SO.cmd_fetch(["demo"], seed_only=True, out=lambda *a: None)
    monkeypatch.setenv("IDTRACK_REPRO_RAW_MIRROR", str(root / "record"))
    assert SO.cmd_fetch(["demo"], seed_only=True, out=lambda *a: None) == 0
    assert calls == [("seed", "demo"), ("compare", "demo")]

def test_the_command_group_is_wired():
    r = subprocess.run([sys.executable, "-m", "idtrack_reproducibility.cli", "experiments", "--help"],
                       capture_output=True, text=True, env=dict(os.environ, PYTHONPATH=S.SRC))
    assert r.returncode == 0 and "plan" in r.stdout and "submit" in r.stdout and "stale" in r.stdout


def test_programs_named_by_a_path_are_read_from_the_configurations_folder(tmp_path, monkeypatch):
    cfg = tmp_path / "conf" / "idtrack-repro.toml"
    cfg.parent.mkdir()
    cfg.write_text('[experiments]\nrscript = "envs/r/bin/Rscript"\n[experiments.python]\nexp_portal = "envs/p/bin/python"\n'
                   'idtrack = "python3"\n[jobs]\npython = "envs/repro/bin/python"\n'
                   '[trees.t]\nsource = "t"\npython = "envs/t/bin/python"\n')
    monkeypatch.setenv("IDTRACK_REPRO_CONFIG", str(cfg))
    for k in list(os.environ):
        if k.startswith("IDTRACK_REPRO_") and k != "IDTRACK_REPRO_CONFIG":
            monkeypatch.delenv(k)
    monkeypatch.chdir(tmp_path)
    CFG.reset()
    try:
        here = str(cfg.parent)
        assert CFG.get().python == os.path.join(here, "envs/repro/bin/python")
        assert CFG.get().trees["t"]["python"] == os.path.join(here, "envs/t/bin/python")
        assert S.python_of("exp_portal") == os.path.join(here, "envs/p/bin/python")
        assert S.python_of("idtrack") == "python3"  # a bare name stays a name, found on the PATH
        assert S.fill("{rscript}", None) == os.path.join(here, "envs/r/bin/Rscript")
    finally:
        CFG.reset()


def test_the_paths_each_fetcher_names_from_its_own_code_match_its_sources():
    """Every store path a fetcher can write that its code names without asking the network (an address list, a table
    of files, a store's naming of an address at the target release) has a row of its experiment's `SOURCES`, or the
    manifest of the store could not be written."""
    from idtrack_reproducibility.experiments.rebuild import store as RB
    from idtrack_reproducibility.experiments.recount import sources as RC
    from idtrack_reproducibility.experiments.sequence import ensembl as SE
    from idtrack_reproducibility.experiments.sequence import store as SS
    from idtrack_reproducibility.experiments.uc_lists import store as UL
    from idtrack_reproducibility.experiments.uc_lncrna import fetch as LF
    from idtrack_reproducibility.experiments.uc_lncrna import paths as LP
    from idtrack_reproducibility.experiments.uc_models import sources as MS
    from idtrack_reproducibility.experiments.uc_models import store as MST
    from idtrack_reproducibility.target import TARGET
    o = "homo_sapiens"
    ftp = [SE.folder(o, TARGET, "fasta", "cdna"), SE.folder(o, TARGET, "fasta", "cdna") + "CHECKSUMS",
           SE.folder(o, TARGET, "fasta", "cdna") + "Homo_sapiens.GRCh38.cdna.all.fa.gz",
           SE.folder(o, TARGET, "gtf"), SE.folder(o, TARGET, "gtf") + f"Homo_sapiens.GRCh38.{TARGET}.gtf.gz",
           SE.folder(o, TARGET, "fasta", "dna") + "Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz"]
    paths = {
        "sequence": [SS.path_of(a) for a in ftp] + [f"biomart/release-{TARGET}/{o}/paralogs_000_0123456789abcdef.tsv"],
        "rebuild": [RB.path_of(a) for a in ftp if "/gtf/" in a],
        "recount": [RC.store_path(u) for org in ("homo_sapiens", "mus_musculus") for x in RC.urls(organism=org)
                    for u in (x, RC.checksums_url(x))]
        + [RC.store_path(u) for lib in RC.LIBRARIES for u in RC.urls(library=lib)],
        "uc_lists": [UL.path_of(a) for a in UL.addresses()],
        "uc_lncrna": list(LP.FASTAS) + [dest for _, _, dest in LF.IMPORTS],
        "uc_models": [MST.store_path(MS.gencode_url(r)) for r in MS.GENCODE_RELEASES]
        + [MST.store_path(MS.tenx_url(u)) for u in MS.TENX],
    }
    for name, ps in paths.items():
        rules = SO._rules(name)
        assert ps, name
        missing = [p for p in ps if SO.classify(name, p, rules) is None]
        assert missing == [], (name, missing[:5])


def test_sealed_peek_prints_a_files_header_and_row_count_and_nothing_else(tmp_path):
    import gzip

    import pyarrow as pa
    import pyarrow.parquet as pq

    secret = "ENSG00000000001\t97-98"
    (tmp_path / "a.tsv").write_text("gene\tband\n" + secret + "\n" + secret + "\n")
    with gzip.open(tmp_path / "b.tsv.gz", "wt") as fh:
        fh.write("gene\tband\n" + secret + "\n")
    pq.write_table(pa.table({"gene": ["ENSG00000000001"], "band": ["97-98"]}), tmp_path / "c.parquet")
    (tmp_path / "d.json").write_text(json.dumps({"validation": {"held": 3}, "dating": [secret]}))
    said = []
    S.cmd_peek([str(tmp_path / n) for n in ("a.tsv", "b.tsv.gz", "c.parquet", "d.json")], out=said.append)
    text = "\n".join(said).replace(str(tmp_path), "")  # the files' names are printed; their folder is not the test's matter
    assert "ENSG" not in text and "97" not in text and "held" not in text
    assert [S.peek(str(tmp_path / n)) for n in ("a.tsv", "b.tsv.gz", "c.parquet", "d.json")] == [
        ("gene\tband", 2), ("gene\tband", 1), ("gene\tband", 1), ("dating\tvalidation", None)]
    record = json.dumps({"series": "GSE1", "ids_band_lo": 97, "ids_band_hi": 98, "list": "ENSG00000000001"}) + "\n"
    (tmp_path / "e.jsonl").write_text(record * 3)
    with gzip.open(tmp_path / "f.jsonl.gz", "wt") as fh:
        fh.write(record)
    said = []
    S.cmd_peek([str(tmp_path / n) for n in ("e.jsonl", "f.jsonl.gz")], out=said.append)
    text = "\n".join(said).replace(str(tmp_path), "")
    assert "ENSG" not in text and "97" not in text and "GSE1" not in text
    keys = "ids_band_hi\tids_band_lo\tlist\tseries"
    assert [S.peek(str(tmp_path / n)) for n in ("e.jsonl", "f.jsonl.gz")] == [(keys, 3), (keys, 1)]


# --- what the steps that fetch would still ask ---------------------------------------------------------------------


_FETCHY = '''import os, shutil, sys, urllib.request
src, out = sys.argv[1], sys.argv[2]
if not os.path.exists(src):  # a store's file asked for when it is not held
    data = urllib.request.urlopen("https://example.org/" + os.path.basename(src)).read()
    open(src, "wb").write(data)
with open(os.path.join(os.path.dirname(src), "index.tsv"), "a") as fh:
    fh.write(os.path.basename(src) + "\\tread\\n")
if len(sys.argv) > 3:
    open(src, "w").write("rewritten")  # a step that writes over a stored file
os.makedirs(os.path.dirname(out), exist_ok=True)
shutil.copyfile(src, out)
'''


def test_a_farms_copy_of_a_stored_file_keeps_its_times(tmp_path):
    # a stored file without a row of its own is dated by its modification time: its copy in a farm keeps it
    src = tmp_path / "store" / "raw"
    src.mkdir(parents=True)
    for name in ("index.tsv", "page.listing.html", "kept.bin"):
        (src / name).write_text("stored\n")
        os.utime(src / name, ns=(1_600_000_000_000_000_000, 1_500_000_000_123_456_789))
    os.chmod(src / "index.tsv", 0o444)
    assert MI.farm(str(tmp_path / "store"), str(tmp_path / "farm")) == (1, 2, 0)
    for name in ("index.tsv", "page.listing.html"):
        copy = tmp_path / "farm" / "raw" / name
        kept = os.stat(src / name).st_mtime_ns  # as the file system holds it (some keep whole seconds)
        assert not copy.is_symlink() and os.stat(copy).st_mtime_ns == kept and kept // 10 ** 9 == 1_500_000_000
    with open(tmp_path / "farm" / "raw" / "index.tsv", "a") as fh:  # a step appends to the copy
        fh.write("row\n")
    assert (src / "index.tsv").read_text() == "stored\n"


def test_misses_runs_the_steps_that_fetch_in_a_scratch_root_and_lists_what_they_ask(root, monkeypatch):
    steps = [
        S.Step("prep", "fixture_steps.write", "made before", args=("{root}/out/prep.tsv",), writes=("out/prep.tsv",),
               measured="t"),
        S.Step("get", "fixture_steps.fetchy", "the answer under its new name",
               args=("{root}/raw/answer_new.tsv", "{root}/out/get.tsv"), writes=("out/get.tsv",), after=("prep",),
               fetches=True, measured="t"),
        S.Step("old", "fixture_steps.fetchy", "the answer under its old name",
               args=("{root}/raw/answer_old.tsv", "{root}/out/old.tsv"), writes=("out/old.tsv",), fetches=True,
               measured="t"),
        S.Step("bad", "fixture_steps.fetchy", "writes over a stored file",
               args=("{root}/raw/answer_new.tsv", "{root}/out/bad.tsv", "rewrite"), writes=("out/bad.tsv",),
               fetches=True, measured="t"),
    ]
    _fixture(root, monkeypatch, steps)
    (root / "mods" / "fixture_steps" / "fetchy.py").write_text(_FETCHY)
    raw = root / "data" / "experiments" / "demo" / "raw"
    raw.mkdir(parents=True)
    (raw / "answer_new.tsv").write_text("new\n")
    (raw / "answer_old.tsv").write_text("old\n")  # kept, no longer read by `get`
    (raw / "index.tsv").write_text("path\tstatus\n")
    before = {p.name: p.read_text() for p in raw.iterdir()}
    lines = []
    # everything held: nothing asked, the store only read, the scratch root removed
    assert MI.cmd_misses(["demo:get", "demo:old"], scratch=str(root / "scr"), out=lines.append) == 0
    rows = {x.split("\t")[0]: x.split("\t") for x in lines if x.startswith("demo:")}
    assert rows["demo:get"][1:3] == ["complete", "0"] and rows["demo:old"][1:3] == ["complete", "0"]
    assert rows["demo:get"][4] == "demo:prep"  # checked against what `prep` has not made yet
    assert "demo:prep" not in rows and os.listdir(root / "scr") == []
    # the kept old answer left out: the step that reads the new name alone stays complete; one that reads the old
    # name asks for it
    lines = []
    assert MI.cmd_misses(["demo:get", "demo:old"], scratch=str(root / "scr"), out=lines.append,
                         without=["experiments/demo/raw/answer_old.tsv"]) == 1
    rows = {x.split("\t")[0]: x.split("\t") for x in lines if x.startswith("demo:")}
    assert rows["demo:get"][1] == "complete"
    assert rows["demo:old"][1:4] == ["asks", "1", "GET https://example.org/answer_old.tsv"]
    kept = [x for x in lines if x.startswith("# the scratch root is kept")][0].split(": ", 1)[1]
    assert open(os.path.join(kept, "experiments", "demo", "raw", "index.tsv")).read().count("\tread") == 1
    # a step that would write over a stored file is refused and named
    lines = []
    assert MI.cmd_misses(["demo:bad"], scratch=str(root / "scr2"), out=lines.append) == 1
    row = [x.split("\t") for x in lines if x.startswith("demo:bad")][0]
    assert row[1] == "writes through a link" and row[3].endswith("raw/answer_new.tsv")
    # the configured store is as it was: no answer written, no line added to its index, no output
    assert {p.name: p.read_text() for p in raw.iterdir()} == before
    assert not (root / "data" / "experiments" / "demo" / "out").exists()
    assert CFG.get().root == str(root / "data")


_KEEPY = '''import os, sys, urllib.request
held, log = sys.argv[1], sys.argv[2]
if not os.path.exists(held):  # the store's file asked for when it is not held
    urllib.request.urlopen("https://example.org/" + os.path.basename(held)).read()
assert open(log).read().startswith("earlier"), "the record it resumes from is not there"
with open(log, "a") as fh:  # a record the pass appends to
    fh.write("pass\\n")
'''


def test_misses_leaves_a_stored_output_read_and_copies_a_record_the_unit_appends_to(root, monkeypatch):
    """A fetching unit declares a file of its store and a record it resumes from and appends to: in the scratch root the
    stored file stays a link (read, not asked again) and the record is a copy (appended to there): nothing is asked
    and the configured files are as they were."""
    steps = [S.Step("keep", "fixture_steps.keepy", "a stored answer and its record",
                    args=("{root}/raw/held.tsv", "{root}/records/log.jsonl"),
                    writes=("raw/held.tsv", "records/log.jsonl"), fetches=True, measured="t")]
    _fixture(root, monkeypatch, steps)
    (root / "mods" / "fixture_steps" / "keepy.py").write_text(_KEEPY)
    exp = root / "data" / "experiments" / "demo"
    (exp / "raw").mkdir(parents=True)
    (exp / "records").mkdir()
    (exp / "raw" / "held.tsv").write_text("stored\n")
    (exp / "records" / "log.jsonl").write_text("earlier\n")
    lines = []
    assert MI.cmd_misses(["demo:keep"], scratch=str(root / "scr"), out=lines.append) == 0, lines
    row = [x.split("\t") for x in lines if x.startswith("demo:keep")][0]
    assert row[1:3] == ["complete", "0"]
    assert (exp / "raw" / "held.tsv").read_text() == "stored\n"
    assert (exp / "records" / "log.jsonl").read_text() == "earlier\n"


def test_misses_reads_a_graphs_folder_outside_the_data_root_and_writes_nothing_into_it(root, monkeypatch):
    # the configured graphs folder lies outside the data root (the fixture's `graphs`): the graph step writes its
    # record in place there; the dry pass farms the folder into its scratch root, so the record is written there
    steps = [S.Step("graph_like", "fixture_steps.graphy", "a record beside the graphs, written in place",
                    args=("{graphs}/graph_pig_116.json",), writes=("{graphs}/graph_pig_116.json",), fetches=True,
                    measured="t")]
    _fixture(root, monkeypatch, steps)
    (root / "mods" / "fixture_steps" / "graphy.py").write_text(
        "import sys\nopen(sys.argv[1] + '.tmp', 'w').write('made again')\n"
        "import os\nos.replace(sys.argv[1] + '.tmp', sys.argv[1])\n")
    graphs = root / "graphs"
    graphs.mkdir()
    (graphs / "graph_pig_116.json").write_text("the record of the run\n")
    lines = []
    assert MI.cmd_misses(["demo:graph_like"], scratch=str(root / "scr"), out=lines.append) == 0
    row = [x.split("\t") for x in lines if x.startswith("demo:graph_like")][0]
    assert row[1] == "complete"
    assert (graphs / "graph_pig_116.json").read_text() == "the record of the run\n"
    assert sorted(os.listdir(graphs)) == ["graph_pig_116.json"]
    assert "IDTRACK_REPRO_EXPERIMENT_GRAPHS" not in os.environ and S.graphs_folder() == str(graphs)



def _scored(root, organism, **info):
    d = root / "data" / "families" / "g" / "runs" / "idtrack" / "stated" / organism
    d.mkdir(parents=True, exist_ok=True)
    (d / "run.json").write_text(json.dumps(info))


def test_a_unit_reads_results_of_another_run_only_where_they_are_of_the_installed_idtrack(root, monkeypatch):
    """`Step.made_by_run`: a unit is refused before it starts where a scoring it reads from another run names another
    commit than the installed IDTrack's, or lacks the mark its maker writes last; it runs where both hold. Fails if a
    unit reads an earlier tree's scoring or one not yet finished."""
    made = (("families/g/runs/idtrack/stated/{organism}/run.json", "g", "the maker's stage"),)
    steps = [S.Step("a", "fixture_steps.write", "first", args=("{root}/out/a_{organism}.tsv", "x"),
                    writes=("out/a_{organism}.tsv",), organisms=("pig",), made_by_run=made, measured="test")]
    _fixture(root, monkeypatch, steps)
    monkeypatch.setattr(S, "installed_commit", lambda: "c" * 40)
    us = S.units()
    u = us["demo:a:pig"]
    for info, why in ((dict(commit="b" * 40, g={}), f"commit {'b' * 40}"), (dict(commit="c" * 40), "without the mark"),
                      ({}, "commit none")):
        _scored(root, "pig", **info)
        with pytest.raises(SystemExit) as e:
            S.run_unit(u, us)
        text = str(e.value)
        assert "families/g/runs/idtrack/stated/pig" in text and why in text and "c" * 40 in text
        assert "the maker's stage makes them" in text and not (root / "data" / "experiments" / "demo" / "out").exists()
    _scored(root, "pig", commit="c" * 40, g={"tree": "v"})
    assert S.run_unit(u, us) == "ran"


@pytest.mark.parametrize("step", ["score", "blocks"])
def test_the_tools_units_read_family_g_s_scoring_of_the_installed_idtrack_alone(root, monkeypatch, step):
    """`tools:score` and `tools:blocks` read family G's scored folders: refused while IDTrack's scoring there names
    another commit (an earlier tree's, or G's stage not yet run) or lacks G's mark; let through where every organism's
    names the installed commit and carries the mark."""
    from idtrack_reproducibility.experiments.tools import steps as TS
    monkeypatch.setattr(S, "installed_commit", lambda: "c" * 40)
    u = S.units()[f"tools:{step}"]
    assert u.step.made_by_run == TS.G_SCORED
    for o in TS.ORGANISMS:
        _scored(root, o, commit="c" * 40, g={"tree": "v"})
    S.check_made_by_run(u)
    _scored(root, TS.ORGANISMS[-1], commit="b" * 40, g={"tree": "w"})
    with pytest.raises(SystemExit, match=f"stated/{TS.ORGANISMS[-1]} \\(commit {'b' * 40}\\)"):
        S.check_made_by_run(u)


@pytest.mark.parametrize("step", ["score", "blocks"])
def test_in_the_standin_the_tools_units_read_family_g_s_folder_of_the_standin(root, monkeypatch, step):
    """In the exercise `standin`, IDTrack's scored folder of family G is the stand-in's, which states the stand-in's
    label as its commit: `tools:score` and `tools:blocks` read it, and refuse a folder of the installed IDTrack's
    commit there. Fails if the stand-in's folder stops the two units."""
    from idtrack_reproducibility.experiments import exercise as EX
    from idtrack_reproducibility.experiments import fold as FO
    from idtrack_reproducibility.experiments.tools import steps as TS
    monkeypatch.setattr(S, "installed_commit", lambda: "c" * 40)
    monkeypatch.setattr(FO, "exercise", lambda: "standin")
    u = S.units()[f"tools:{step}"]
    for o in TS.ORGANISMS:
        _scored(root, o, commit=EX.LABEL, g={"tree": "v"})
    S.check_made_by_run(u)
    _scored(root, TS.ORGANISMS[0], commit="c" * 40, g={"tree": "v"})
    with pytest.raises(SystemExit, match=f"stated/{TS.ORGANISMS[0]} \\(commit {'c' * 40}\\)"):
        S.check_made_by_run(u)


def test_the_opening_refuses_while_a_stated_number_is_not_in_shape_in_its_open_twin(root, monkeypatch):
    """No list is logged after the opening, so a number of the list that its sealed file's open twin does not give in
    shape stops the opening with nothing changed, and `--compare` names the same problem."""
    decl = _fixture(root, monkeypatch, _sealed_steps())
    decl.SEALED = {"out/a_{organism}.tsv": "the sealed half's outcomes"}
    decl.SEALED_RECORDS = ()
    monkeypatch.setattr(S, "ROOT", str(root / "repo"))
    _of_record(root, monkeypatch)
    S.cmd_run([])
    assert S.cmd_publish(["demo"], out=lambda *a: None) == 0
    pub = root / "repo" / "results" / "experiments"
    before = _tree(pub)
    def not_in_shape(repository, data):
        assert repository == root / "repo"
        return ["a.key: no row of its open twin"]
    lines = []
    assert S.cmd_publish(["demo"], out=lines.append, sealed=True, list_check=not_in_shape) == 1
    assert _tree(pub) == before and not (pub / "sealed").exists() and S.opened_before("9.9.9") == set()
    assert "problem: the list of stated numbers: a.key: no row of its open twin" in lines
    assert lines[-1].startswith("nothing published, nothing opened")
    lines = []
    assert S.cmd_publish(["demo"], out=lines.append, sealed=True, compare=True, list_check=not_in_shape) == 1
    assert any("a.key: no row of its open twin" in x for x in lines)


def test_the_opening_with_no_check_of_the_list_handed_in_is_refused(root, monkeypatch):
    """The check of the list is the paper's and no experiment's code imports it: the opening takes it from the command
    that wires both (`cli.main`), and with none handed in it refuses with nothing changed; `--compare` names the same
    problem. The command `idtrack-repro experiments` hands `paper.numbers.twin_problems` in."""
    decl = _fixture(root, monkeypatch, _sealed_steps())
    decl.SEALED = {"out/a_{organism}.tsv": "the sealed half's outcomes"}
    decl.SEALED_RECORDS = ()
    monkeypatch.setattr(S, "ROOT", str(root / "repo"))
    _of_record(root, monkeypatch)
    S.cmd_run([])
    assert S.cmd_publish(["demo"], out=lambda *a: None) == 0
    pub = root / "repo" / "results" / "experiments"
    before = _tree(pub)
    lines = []
    assert S.cmd_publish(["demo"], out=lines.append, sealed=True) == 1
    assert _tree(pub) == before and not (pub / "sealed").exists() and S.opened_before("9.9.9") == set()
    assert any(x.startswith("problem: the list of stated numbers is not checked") for x in lines)
    assert lines[-1].startswith("nothing published, nothing opened")
    lines = []
    assert S.cmd_publish(["demo"], out=lines.append, sealed=True, compare=True) == 1
    assert any("the list of stated numbers is not checked" in x for x in lines)
    from idtrack_reproducibility import cli
    from idtrack_reproducibility.paper import numbers as PN
    handed = []
    monkeypatch.setattr(S, "main", lambda argv, list_check=None: handed.append((argv, list_check)) or 0)
    assert cli.main(["experiments", "publish", "--sealed"]) == 0
    assert handed == [(["publish", "--sealed"], cli.list_check)]
    monkeypatch.setattr(PN, "twin_problems", lambda repository, data: [f"{repository} {data}"])
    assert cli.list_check("r", "d") == ["r d"]
