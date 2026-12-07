"""What a step's stamp rests on, over every declaration of the package (experiments/spine.py, `code_files`): the data
files beside its code, the list of what was seen beside the fold, no module reached by name at run time."""
import ast
import os

import pytest

from idtrack_reproducibility.experiments import spine as S

EXP = os.path.join(S.SRC, S.PACKAGE, "experiments")


@pytest.fixture(scope="module")
def code():
    """{unit id: the files of its stamp's code}."""
    return {i: S.code_files(u.module) for i, u in S.units().items()}


def _rel(p):
    return os.path.relpath(p, os.path.join(S.SRC, S.PACKAGE))


# --- the data beside the code ----------------------------------------------------------------------------------


def test_the_list_of_what_was_seen_is_in_the_stamp_of_every_unit_whose_code_reaches_the_fold(code, monkeypatch):
    fold, seen = os.path.join(EXP, "fold.py"), os.path.join(EXP, "seen.tsv")
    reach = [i for i, fs in code.items() if fold in fs]
    assert reach and all(seen in code[i] for i in reach)
    # a change of the list alone makes such a unit's code digest another
    module = f"{S.PACKAGE}.experiments.uc_models.score"
    before = S.code_digest(module)
    real = S.sha256_file
    monkeypatch.setattr(S, "sha256_file", lambda p: "another list" if p == seen else real(p))
    assert S.code_digest(module) != before


def test_every_data_file_beside_the_experiments_code_is_in_a_steps_stamp(code):
    """A table, a setting or an R script beside an experiment's modules, in its folder or a subfolder, is in the stamp
    of the steps whose code reaches a module beside it, so that a change of it makes them stale."""
    stamped = {p for fs in code.values() for p in fs}
    files = []
    for d, dirs, fs in os.walk(EXP):
        dirs[:] = [x for x in dirs if x != "__pycache__" and not x.startswith("_")]
        files += [os.path.join(d, f) for f in fs if not f.endswith((".py", ".pyc")) and f not in S.NOT_DATA]
    assert len(files) > 40
    assert sorted(_rel(p) for p in files if p not in stamped) == []
    probesets = S.code_files(f"{S.PACKAGE}.experiments.crossmodal.arrays.probesets")
    assert os.path.join(EXP, "crossmodal", "arrays", "ensembl_arrays.tsv") in probesets
    assert os.path.join(EXP, "crossmodal", "design.tsv") in probesets  # the experiment's own folder


def test_what_is_left_out_of_the_stamps_as_no_data_is_named_by_no_steps_code(code):
    """`NOT_DATA` holds files beside the modules that no step reads: no module of a step's code names one (the
    manifests of fetched files apart: a step that fetches has them in its stamp's `sources`)."""
    names = [n for n in S.NOT_DATA if not n.startswith("fetched.")]
    found = sorted({(_rel(p), n) for fs in code.values() for p in fs if p.endswith(".py")
                    for n in names if n in open(p, encoding="utf-8").read()})
    assert found == []


# --- no import by name ------------------------------------------------------------------------------------------

LOADERS = ("import_module", "__import__", "spec_from_file_location", "run_module", "run_path")
OTHER_PACKAGES = {
    "experiments/uc_models/safepickle.py": "numpy's modules, for numpy's arrays in a pickle; never this package's",
    "families/causes.py": "a family's plugin named by `--plugin`, only when the module runs as its own command, "
                          "which no step runs; a step reaches the module only through the limitations' tables",
}
"""Calls of a loader by name in a step's code whose argument is not a literal: {file: what it loads}. Each must still
hold such a call."""


def test_no_steps_code_imports_a_module_of_the_package_by_name(code):
    """A module a step's code reaches by `importlib.import_module` or `__import__` is in no stamp: the step would stay
    current when it changes. Every module of the package that a step's code uses is imported by a statement."""
    found, used = [], set()
    for p in sorted({p for fs in code.values() for p in fs if p.endswith(".py")}):
        for node in ast.walk(ast.parse(open(p, encoding="utf-8").read(), p)):
            name = getattr(node.func, "attr", getattr(node.func, "id", "")) if isinstance(node, ast.Call) else ""
            if name not in LOADERS:
                continue
            arg = node.args[0] if node.args else None
            if isinstance(arg, ast.Constant) and isinstance(arg.value, str):
                if arg.value == S.PACKAGE or arg.value.startswith(S.PACKAGE + "."):
                    found.append(f"{_rel(p)}:{node.lineno}: {arg.value}")
            elif _rel(p) in OTHER_PACKAGES:
                used.add(_rel(p))
            else:
                found.append(f"{_rel(p)}:{node.lineno}: {ast.unparse(arg) if arg else ''}")
    assert found == [], "imported by name (import it by a statement):\n" + "\n".join(found)
    assert used == set(OTHER_PACKAGES)


def test_no_declaration_is_in_the_code_of_a_unit(code):
    """An experiment's `steps.py` (its declarations: steps, limits, published and sealed files) is in no unit's code:
    a module a step imports holds no declaration, so that a later change of a declaration stales no unit by its code
    (a unit's own declared arguments are in its stamp apart). What a step's code needs of another experiment's
    declarations (the names of a family of units) lies in a module beside them that holds none."""
    found = sorted({(i.split(":")[0], _rel(p)) for i, fs in code.items() for p in fs
                    if os.path.basename(p) == "steps.py"})
    assert found == []


@pytest.mark.parametrize("units", ["recount", "record:lineages"])
def test_no_fetch_code_is_in_the_code_of_a_unit_that_fetches_nothing(code, units):
    """A unit that only reads stores carries no fetch code in its stamp (`experiments/failure.py`, a `fetch.py`), so
    that a change of how a fetch is done stales no unit that never asks a service; a later import that brings one back
    fails here."""
    found = sorted({(i, _rel(p)) for i, fs in code.items() if i.startswith(units + ":") for p in fs
                    if _rel(p) == "experiments/failure.py" or os.path.basename(p) == "fetch.py"})
    assert found == []


def test_the_repositorys_checks_are_in_the_code_of_no_unit_that_only_reads_the_registry(code):
    """A change of the repository's checks (`check.py`) or of the collecting and checking of published results
    (`results.py`) stales no unit that only reads the registry of runs (`registry.py`): no unit's code holds
    `check.py`, and a unit's code holds `results.py` only where it holds the families' report that publishes with it
    (`families/g/report.py`)."""
    held = {i: {_rel(p) for p in fs} for i, fs in code.items()}
    assert sorted(i for i, fs in held.items() if "check.py" in fs) == []
    with_results = {i for i, fs in held.items() if "results.py" in fs}
    with_report = {i for i, fs in held.items() if os.path.join("families", "g", "report.py") in fs}
    assert sorted(with_results - with_report) == []


def test_the_cross_modal_score_holds_every_tasks_own_judge():
    from idtrack_reproducibility.experiments.crossmodal import score as SC
    judges = {d for d in os.listdir(os.path.join(EXP, "crossmodal"))
              if os.path.exists(os.path.join(EXP, "crossmodal", d, "judge.py"))}
    assert judges and set(SC.JUDGES) == judges
    files = S.code_files(f"{S.PACKAGE}.experiments.crossmodal.score")
    assert {os.path.join(EXP, "crossmodal", d, "judge.py") for d in judges} <= set(files)
    assert os.path.join(EXP, "connected", "truth.py") in S.code_files(f"{S.PACKAGE}.experiments.connected.pairs")


# --- what a step keeps of an earlier run ------------------------------------------------------------------------
#
# A step whose outputs the present code did not make is run again (`stale`, `unstamped`, `incomplete`); a step that
# keeps what it finds written would then be stamped current on the old outputs. So a step that reads IDTrack's
# answers writes under `{label}` (a new version starts new files) or declares `force`, and code that keeps what it
# finds either takes `--force` (declared by its steps: test_experiments_spine.py) or keeps it only where a digest of
# what it was made from is the same. The code that keeps what it finds is found by four signs, over the code of
# experiments/ that a step reaches and the module each step runs (the code outside experiments/ that a step imports
# is the stores' and the families', whose rules are their own): a test of a file's presence whose branch returns or
# skips ("keeps"); a file opened for appending, or a call of a function of the package that does so ("appends"); one
# path both read and written in one function ("rereads"); a file made only where it is absent ("makes_if_absent").
# A function that names `force`, or a branch under a test that does, is told to write again and shows no sign. Each
# place found is named below with what it keeps and why that is right (`KEPT`), or is a fault (`OPEN`).

STORE = "a store of fetched files or its index: what was fetched is kept for good and never asked again"
INPUT = "the file it finds is an input of the step (another step's output, a store's file, the truth), not its own"
FORCE = "the command's `--force` (declared by its steps) writes it again: it is removed or not read first"
NAMED = ("a cache named by every input it is made from (a stored file of a fixed release or assembly): the same name "
         "is the same inputs")
DIGEST = "kept only where a digest of what it was made from is the same"
WHOLE = "it rewrites the file whole from what it read, the earlier content only compared or carried as an input"

EXISTS = ("exists", "isfile", "isdir", "lexists", "getsize")
WRITES = ("write", "dump", "save", "to_parquet", "to_csv")


def _name(call):
    return getattr(call.func, "attr", getattr(call.func, "id", ""))


def _names_force(node):
    return any(isinstance(x, ast.Name) and x.id == "force" or isinstance(x, ast.Attribute) and x.attr == "force"
               for x in ast.walk(node))


def _present(test):
    """Whether a test asks a file's presence (an `exists`-like call not under a `not`)."""
    def walk(n, negated):
        if isinstance(n, ast.UnaryOp) and isinstance(n.op, ast.Not):
            negated = not negated
        if isinstance(n, ast.Call) and _name(n) in EXISTS and not negated:
            return True
        return any(walk(c, negated) for c in ast.iter_child_nodes(n))
    return walk(test, False)


def _stops(body):
    return any(isinstance(b, (ast.Continue, ast.Return)) or isinstance(b, ast.Call) and _name(b) == "exit"
               for x in body for b in ast.walk(x))


def _mode(call):
    m = call.args[1] if len(call.args) > 1 else next((k.value for k in call.keywords if k.arg == "mode"), None)
    return m.value if isinstance(m, ast.Constant) and isinstance(m.value, str) else "r"


def _written(nodes):
    """The texts of the paths a block writes: open for writing, os.replace's target, a writer's first argument."""
    out = set()
    for x in (b for n in nodes for b in ast.walk(n)):
        if not isinstance(x, ast.Call) or not x.args:
            continue
        name = _name(x).lower()
        if name == "open" and any(m in _mode(x) for m in "wax"):
            out.add(ast.unparse(x.args[0]))
        elif name == "replace" and len(x.args) == 2:
            out.add(ast.unparse(x.args[1]))
        elif name != "replace" and any(name.startswith(w) or name.endswith(w) for w in WRITES):
            out.add(ast.unparse(x.args[0]))
    return out


def _read(nodes):
    out = set()
    for x in (b for n in nodes for b in ast.walk(n)):
        if isinstance(x, ast.Call) and x.args:
            name = _name(x).lower()
            if (name == "open" and not any(m in _mode(x) for m in "wax")) or \
                    (name != "open" and any(name.startswith(r) or name.endswith(r) for r in ("read", "load"))):
                out.add(ast.unparse(x.args[0]))
    return out


def _module_name(path):
    rel = os.path.relpath(path, S.SRC)[:-3].replace(os.sep, ".")
    return rel[:-len(".__init__")] if rel.endswith(".__init__") else rel


def _told(tree):
    """The functions that name `force` (a parameter, `a.force`): told to, they write again what they keep."""
    return {fn.name for fn in ast.walk(tree) if isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef)) and
            (_names_force(fn) or any(a.arg == "force" for a in ast.walk(fn) if isinstance(a, ast.arg)))}


def _own_signs(tree):
    """{function: {sign}} of a module's own code (module docstring of this section)."""
    out = {}
    told = _told(tree)

    def add(fn, sign):
        if fn not in told:  # a function that is told `force` writes again what it keeps
            out.setdefault(fn, set()).add(sign)

    def visit(node, fn, forced):
        for c in ast.iter_child_nodes(node):
            f = c.name if isinstance(c, (ast.FunctionDef, ast.AsyncFunctionDef)) else fn
            if isinstance(c, ast.If):
                told = forced or _names_force(c.test)
                if not told:
                    if _present(c.test) and _stops(c.body):
                        add(f, "keeps")
                    absent = {ast.unparse(x.args[0]) for x in ast.walk(c.test)
                              if isinstance(x, ast.Call) and x.args and _name(x) in EXISTS}
                    if isinstance(c.test, ast.UnaryOp) and any(a in w for a in absent for w in _written(c.body)):
                        add(f, "makes_if_absent")
                visit(c.test, f, forced)
                for x in c.body:
                    visit(ast.Module(body=[x], type_ignores=[]), f, forced)
                for x in c.orelse:
                    visit(ast.Module(body=[x], type_ignores=[]), f, told)
                continue
            if isinstance(c, ast.Call) and _name(c) == "open" and "a" in _mode(c):
                add(f, "appends")
            visit(c, f, forced)

    visit(tree, "<module>", False)
    for fn in ast.walk(tree):
        if isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef)) and _read([fn]) & _written([fn]):
            add(fn.name, "rereads")
    return out


def _aliases(tree, path):
    """{name: module of the package} that a module's imports bind."""
    name = _module_name(path)
    pkg = name if path.endswith("__init__.py") else name.rsplit(".", 1)[0]
    out = {}
    for n in ast.walk(tree):
        if isinstance(n, ast.ImportFrom):
            base = pkg.split(".")[:len(pkg.split(".")) - n.level + 1] if n.level else []
            mod = ".".join(base + ([n.module] if n.module else [])) if n.level else (n.module or "")
            for a in n.names:
                if S.module_file(f"{mod}.{a.name}"):
                    out[a.asname or a.name] = f"{mod}.{a.name}"
        elif isinstance(n, ast.Import):
            for a in n.names:
                if a.asname and S.module_file(a.name):
                    out[a.asname] = a.name
    return out


def keeping_places(code):
    """{"<file>:<function>": {sign}} of the code that keeps what it finds (this section's signs), over the files of
    experiments/ in the steps' code and the module each step runs."""
    runs = {S.module_file(u.module) for u in S.units().values()}
    files = {p for fs in code.values() for p in fs if p.endswith(".py") and p.startswith(EXP + os.sep)} | runs
    trees = {p: ast.parse(open(p, encoding="utf-8").read(), p) for p in files}
    own = {p: _own_signs(t) for p, t in trees.items()}
    appenders = {(_module_name(p), f) for p in own for f, k in own[p].items() if "appends" in k}
    out = {}
    for p, t in trees.items():
        for f, signs in own[p].items():
            out.setdefault(f"{_rel(p)}:{f}", set()).update(signs)
        aliases, told = _aliases(t, p), _told(t)

        def calls(node, fn):
            for c in ast.iter_child_nodes(node):
                f = c.name if isinstance(c, (ast.FunctionDef, ast.AsyncFunctionDef)) else fn
                if f not in told and isinstance(c, ast.Call) and isinstance(c.func, ast.Attribute) and \
                        isinstance(c.func.value, ast.Name) and \
                        (aliases.get(c.func.value.id), c.func.attr) in appenders:
                    out.setdefault(f"{_rel(p)}:{f}", set()).add("appends")
                calls(c, f)

        calls(t, "<module>")
    return out


KEPT = {
    "experiments/authority_record/cases.py:main": (INPUT, "the scores and the record's tables it reads"),
    "experiments/authority_record/fetch.py:write_choice": (WHOLE, "the choice is written again unless the same bytes"),
    "experiments/connected/store.py:fetch": (
        STORE, "a fetched file, or one found without its row, recorded from its bytes"),
    "experiments/crossmodal/arrays/routes.py:main": (INPUT, "Ensembl's probe sets, the output of `arrays_ensembl`"),
    "experiments/crossmodal/proteomes/sequence.py:truth_of": (DIGEST, "DIAMOND's database and hits, named by the "
                                                              "translations' sha256, the options and the queries"),
    "experiments/crossmodal/proteomes/sequence.py:uniprot_current_file": (STORE, "UniProt's stored current entries"),
    "experiments/crossmodal/store.py:fetch": (
        STORE, "a fetched file, or one found without its row, recorded from its bytes"),
    "experiments/crossmodal/store.py:import_local": (STORE, "an imported file, stored once"),
    "experiments/expression_twice/store.py:complete_row": (STORE, "a stored file's complete row"),
    "experiments/expression_twice/store.py:fetch": (
        STORE, "a fetched file, or one found without its row, recorded from its bytes"),
    "experiments/integration/downstream.py:resume_log": (FORCE, "the log of runs, started again by `--force`"),
    "experiments/integration/fetch.py:verdict": (DIGEST, "a verdict holds the digest of the code that gave it"),
    "experiments/knowledge/fetch.py:get": (STORE, "a fetched file"),
    "experiments/portal/truth.py:exons": (NAMED, "the exons of a stored annotation of one release"),
    "experiments/practice/agreement.py:main": (WHOLE, "one handle's name for a file read and one written"),
    "experiments/practice/summary.py:main": (WHOLE, "one handle's name for a file read and one written"),
    "experiments/rebuild/store.py:fetch": (
        STORE, "a fetched file, or one found without its row, recorded from its bytes"),
    "experiments/record/history.py:read_pubs": (NAMED, "the parsed publications, named by the stored file's size"),
    "experiments/recount/align.py:align": (FORCE, "the alignment, removed by the command's `--force`"),
    "experiments/recount/align.py:build_index": (FORCE, "the index, removed by the command's `--force`"),
    "experiments/recount/assign.py:assign": (FORCE, "featureCounts' work folder, removed by a forced `assign`"),
    "experiments/recount/cli.py:measured": (FORCE, "a measured item, made again by `--force`"),
    "experiments/recount/run.py:_unpacked_gtf": (NAMED, "a stored annotation of one release, unpacked"),
    "experiments/recount/run.py:align": (FORCE, "the reads with barcodes, removed by a forced `prepare`"),
    "experiments/recount/run.py:assign": (FORCE, "an assignment, made again by `--force`"),
    "experiments/recount/run.py:genes": (FORCE, "a release's gene tables and its GTF, removed by a forced `genes`"),
    "experiments/recount/run.py:molecules": (FORCE, "the molecules, made again by `--force`"),
    "experiments/recount/run.py:prepare": (FORCE, "the reads prepared, made again by `--force`"),
    "experiments/recount/run.py:sequence_digests": (NAMED, "the digests of a stored assembly's sequences"),
    "experiments/recount/store.py:add_local": (STORE, "a file of installed software, stored once"),
    "experiments/recount/store.py:fetch": (STORE, "a fetched file"),
    "experiments/sequence/align.py:binary": (INPUT, "the aligner's program"),
    "experiments/sequence/align.py:index": (NAMED, "minimap2's index of a stored assembly with one preset"),
    "experiments/sequence/place.py:exon_table": (NAMED, "the exons of a stored annotation of one release"),
    "experiments/sequence/store.py:fetch": (
        STORE, "a fetched file, or one found without its row, recorded from its bytes"),
    "experiments/survey/analysis.py:main": (INPUT, "the census's records it reads; its tables are written whole"),
    "experiments/survey/census.py:put_content": (DIGEST, "a list's content under its own sha256"),
    "experiments/survey/conversions.py:run": (
        DIGEST, "a release's conversions, kept where their digest (plan, target, code, IDTrack) is the present one"),
    "experiments/survey/instance.py:stored": (STORE, "a stored file of a sample"),
    "experiments/survey/pilot.py:main": (STORE, "the pilot's universe and sample, the fetch's records"),
    "experiments/survey/pilot.py:step_fetch": (STORE, "the fetch's records"),
    "experiments/survey/store.py:headers_of": (STORE, "the store's record of a response's headers"),
    "experiments/tools/geneslator.py:fetch": (STORE, "the store's index"),
    "experiments/uc_gwas/fetch.py:get": (STORE, "a fetched file"),
    "experiments/uc_gwas/fetch.py:import_local": (STORE, "an imported file, stored once"),
    "experiments/uc_lists/committee.py:hgnc": (INPUT, "the committee's stored withdrawn symbols"),
    "experiments/uc_lists/store.py:fetch": (
        STORE, "a fetched file, or one found without its row, recorded from its bytes"),
    "experiments/uc_models/deposits.py:read": (INPUT, "the rows of the sources not read again, kept as read"),
    "experiments/uc_models/finetune.py:_gears_data": (NAMED, "GEARS's files unpacked from one stored archive"),
    "experiments/uc_models/finetune.py:_record": (FORCE, "a run's epochs, in its folder that `--force` removes"),
    "experiments/uc_models/finetune.py:train": (FORCE, "a run's record and checkpoint, removed by `--force`"),
    "experiments/uc_models/perturb.py:prepare": (WHOLE, "a temporary file written and read back in one run"),
    "experiments/uc_models/routes.py:run_list": (WHOLE, "the questions, replaced unless the same bytes"),
    "experiments/uc_models/store.py:add_local": (STORE, "a file of installed software, stored once"),
    "experiments/uc_models/store.py:fetch": (
        STORE, "a fetched file, or one found without its row, recorded from its bytes"),
    "experiments/vocabularies/fetch.py:continue_partial": (STORE, "a stored partial response and its rest"),
    "families/scorer.py:merge": (
        WHOLE, "`run.json`, written whole; the earlier scoring's commit carried where the checkout that answered is gone"),
}
"""{place: (kind, what it keeps)} of every place `keeping_places` finds."""

OPEN = {}
"""Places that keep what they find without `--force` or a digest: faults, each to be repaired by the rule above."""


FIRST = {
    "idtrack:graph": (DIGEST, "a graph is kept where the catalogue's digest of what it was built from is the same"),
    "survey:instance_opening": (STORE, "the fetch's records of what a sample's files hold"),
}
"""{step: (kind, why)} of the steps that read IDTrack's answers and write outside `{label}` without `force`, the
steps that write their outputs whole apart (`WHOLE_STEPS`)."""

WHOLE_STEPS = ("authority_record:held_out", "authority_record:score_retired", "authority_record:score_symbols",
               "authority_record:cases", "connected:census", "connected:score", "connected:kinds",
               "expression_twice:score", "rebuild:judge", "survey:summary", "survey:census_analysis", "tools:score",
               "tools:blocks", "vocabularies:score")
"""The steps that read IDTrack's answers and write outside `{label}`, each output written whole from what it reads:
their module keeps nothing it finds (no place of its own file but an input's, or one written whole)."""


@pytest.fixture(scope="module")
def places(code):
    return keeping_places(code)


def test_every_place_that_keeps_what_it_finds_is_named_with_what_it_keeps(places):
    unnamed = sorted(f"{p}\t{','.join(sorted(s))}" for p, s in places.items() if p not in KEPT and p not in OPEN)
    assert unnamed == [], "code that keeps what it finds, not named in KEPT:\n" + "\n".join(unnamed)
    gone = sorted(p for p in list(KEPT) + list(OPEN) if p not in places)
    assert gone == [], f"named but no longer found (remove the entry): {gone}"
    assert {k for k, _ in KEPT.values()} <= {STORE, INPUT, FORCE, NAMED, DIGEST, WHOLE}


def test_code_written_again_by_force_is_reached_by_a_forced_step_and_its_own_steps_declare_force(code):
    """A place that `--force` writes again is in the code of a step that declares `force`, and every step whose module
    it is declares it (a fetching step apart: it keeps what it fetched, and runs no part that `--force` concerns)."""
    forced = {p.split(":")[0] for p, (k, _) in KEPT.items() if k == FORCE}
    us = S.units()
    reached = {_rel(f) for i, fs in code.items() if us[i].step.force for f in fs}
    assert sorted(forced - reached) == []
    undeclared = sorted({i for i, u in us.items() if _rel(S.module_file(u.module)) in forced
                         and not u.step.force and not u.step.fetches})
    assert undeclared == []


def test_no_code_keeps_what_it_finds_without_force_or_a_digest():
    assert OPEN == {}


def test_a_step_that_reads_answers_writes_under_its_label_or_declares_force(places):
    """A step that reads IDTrack's answers (`package`) writes under `{label}` or declares `force`; the others are
    named, with why what they find is not kept from an earlier version."""
    found = sorted(f"{n}:{s.name}" for n, steps in S.all_steps().items() for s in steps
                   if s.package and not s.force and any("{label}" not in w for w in s.writes))
    assert found == sorted(list(FIRST) + list(WHOLE_STEPS)), found
    keeping = {}
    for n, steps in S.all_steps().items():
        for s in steps:
            if f"{n}:{s.name}" in WHOLE_STEPS:
                own = _rel(S.module_file(S.Unit(n, s).module))
                keeping[f"{n}:{s.name}"] = sorted(p for p in places if p.split(":")[0] == own
                                                  and KEPT.get(p, ("",))[0] not in (INPUT, WHOLE))
    assert {k: v for k, v in keeping.items() if v} == {}
