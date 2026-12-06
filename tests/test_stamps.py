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


def test_the_cross_modal_score_holds_every_tasks_own_judge():
    from idtrack_reproducibility.experiments.crossmodal import score as SC
    judges = {d for d in os.listdir(os.path.join(EXP, "crossmodal"))
              if os.path.exists(os.path.join(EXP, "crossmodal", d, "judge.py"))}
    assert judges and set(SC.JUDGES) == judges
    files = S.code_files(f"{S.PACKAGE}.experiments.crossmodal.score")
    assert {os.path.join(EXP, "crossmodal", d, "judge.py") for d in judges} <= set(files)
    assert os.path.join(EXP, "connected", "truth.py") in S.code_files(f"{S.PACKAGE}.experiments.connected.pairs")
