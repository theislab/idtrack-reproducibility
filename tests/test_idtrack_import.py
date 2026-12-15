"""The IDTrack a step imports is the IDTrack the run's label names (`idtrack_import.py`): a made installation (a
distribution's record with pip's `direct_url.json`) and a made checkout (a git work tree holding a package `idtrack`),
put first on the path, stand for the `idtrack` environment and `[experiments] idtrack_source`."""
import gzip
import importlib
import json
import os
import re
import subprocess
import sys
from types import SimpleNamespace

import pytest

from idtrack_reproducibility import idtrack_import as II

# A package `idtrack` small enough to answer: `API.load` and `convert_many`, as the expression experiment asks them.
PACKAGE = '''__version__ = "unknown"


class _Result:
    status = "converted"

    def __init__(self, query):
        self.query = query

    def targets(self, view):
        return [self.query + ".1"]

    def note_codes(self):
        return ()


class API:
    @classmethod
    def load(cls, graph):
        return cls()

    def convert_many(self, queries, from_release, to_release, inference=True):
        return [_Result(q) for q in queries]
'''


def git(root, *args):
    return subprocess.run(["git", "-C", str(root), "-c", "user.name=test", "-c", "user.email=test@example.org", *args],
                          capture_output=True, text=True, check=True).stdout.strip()


def checkout(tmp_path, name="checkout"):
    """A git work tree holding the package, committed; (its folder, its commit)."""
    root = tmp_path / name
    (root / "idtrack").mkdir(parents=True)
    (root / "idtrack" / "__init__.py").write_text(PACKAGE)
    (root / "docs").mkdir()
    (root / "docs" / "notes.txt").write_text(f"the document of {name}\n")
    git(root, "init", "-q")
    git(root, "add", ".")
    git(root, "commit", "-q", "-m", "the package")
    return root, git(root, "rev-parse", "HEAD")


@pytest.fixture
def installed(tmp_path, monkeypatch):
    """Make an installation of IDTrack 9.9.9 first on the path, recording `direct` as pip's `direct_url.json` (None:
    no record); the package imported before is forgotten, and the path is restored after the test. The made package
    the test imports is forgotten after it too, so that a later test in the same process (one that skips where no
    IDTrack is importable) never finds it."""
    site = tmp_path / "site"

    def make(direct, package=True):
        if package:
            (site / "idtrack").mkdir(parents=True)
            (site / "idtrack" / "__init__.py").write_text(PACKAGE)
        info = site / "idtrack-9.9.9.dist-info"
        info.mkdir(parents=True)
        (info / "METADATA").write_text("Metadata-Version: 2.1\nName: idtrack\nVersion: 9.9.9\n")
        if direct is not None:
            (info / "direct_url.json").write_text(json.dumps(direct))
        importlib.invalidate_caches()
        return site

    monkeypatch.setattr(sys, "path", [str(site)] + sys.path)
    for name in [m for m in sys.modules if m == "idtrack" or m.startswith("idtrack.")]:
        monkeypatch.delitem(sys.modules, name)
    yield make
    for name in [m for m in sys.modules if m == "idtrack" or m.startswith("idtrack.")]:
        del sys.modules[name]  # the made package; the one imported before comes back with the monkeypatch's undoing


def from_git(commit):
    return {"url": "https://example.org/idtrack.git", "vcs_info": {"vcs": "git", "commit_id": commit}}


def test_a_checkout_at_another_commit_than_the_installed_record_stops(tmp_path, installed):
    root, commit = checkout(tmp_path)
    installed(from_git("0" * 40))
    said = (f"is at commit {commit}, but the IDTrack installed in this environment (version 9.9.9; the run's label "
            f"9.9.9) is at {'0' * 40}")
    with pytest.raises(SystemExit, match=re.escape(said)):
        II.import_idtrack(str(root), "9.9.9")


def test_a_checkout_at_the_installed_commit_passes_and_says_what_it_imported(tmp_path, installed):
    root, commit = checkout(tmp_path)
    installed(from_git(commit))
    module, record = II.import_idtrack(str(root), "9.9.9")
    assert module.__file__ == str(root / "idtrack" / "__init__.py")
    assert record == dict(label="9.9.9", version="9.9.9", commit=commit,
                          imported_from=os.path.realpath(root / "idtrack"))


def test_a_checkout_whose_package_differs_from_its_commit_stops(tmp_path, installed):
    root, commit = checkout(tmp_path)
    installed(from_git(commit))
    (root / "docs" / "notes.txt").write_text("a document changed\n")  # not code that answers: it passes
    II.import_idtrack(str(root), "9.9.9")
    for name in [m for m in sys.modules if m == "idtrack" or m.startswith("idtrack.")]:
        del sys.modules[name]
    (root / "idtrack" / "extra.py").write_text("x = 1\n")  # a file of the package that no commit holds
    with pytest.raises(SystemExit, match="differs from the commit checked out there"):
        II.import_idtrack(str(root), "9.9.9")


def test_an_installation_that_records_no_commit_stops(tmp_path, installed):
    root, _ = checkout(tmp_path)
    installed(None)  # a wheel from an index: no direct_url.json
    with pytest.raises(SystemExit, match="records no commit"):
        II.import_idtrack(str(root), "9.9.9")


def test_without_a_checkout_the_installed_one_is_imported_with_its_record(tmp_path, installed):
    site = installed(from_git("a" * 40))
    module, record = II.import_idtrack("", "9.9.9")
    assert module.__file__ == str(site / "idtrack" / "__init__.py") and record["commit"] == "a" * 40


def test_an_editable_installation_is_its_folders_commit(tmp_path, installed):
    root, commit = checkout(tmp_path)
    installed({"url": root.as_uri(), "dir_info": {"editable": True}}, package=False)
    assert II.import_idtrack(str(root), "9.9.9")[1]["commit"] == commit
    other, _ = checkout(tmp_path, "other")
    for name in [m for m in sys.modules if m == "idtrack" or m.startswith("idtrack.")]:
        del sys.modules[name]
    sys.path.remove(str(root))
    with pytest.raises(SystemExit, match="is at commit"):
        II.import_idtrack(str(other), "9.9.9")


def _steps(root, tmp_path):
    """Every step that imports IDTrack from a checkout, called as its job calls it, with `root` as the checkout."""
    from idtrack_reproducibility.experiments.contests import keys_continuity, reference, scheme_readings
    from idtrack_reproducibility.experiments.expression_twice import idtrack_answers
    from idtrack_reproducibility.experiments.reliability import engine_answers
    from idtrack_reproducibility.experiments.tools import idtrack_routes
    from idtrack_reproducibility.families import runner
    common = ["--organism", "homo_sapiens", "--graph", "g.npz", "--label", "9.9.9", "--idtrack-path", str(root)]
    truths = ["--molecules", "m", "--expression", "e"]
    return {
        "contests:reference": lambda: reference.main(common + truths),
        "contests:scheme_readings": lambda: scheme_readings.main(common + ["--units", "u"]),
        "contests:key_continuity": lambda: keys_continuity.main(common),
        "reliability:answers": lambda: engine_answers.main(common + truths + ["--reference-label", "9.9.9"]),
        "expression_twice:routes_idtrack": lambda: idtrack_answers.main("g.npz", str(tmp_path), 88, 105, "9.9.9",
                                                                        str(root)),
        "tools:idtrack_routes": lambda: idtrack_routes.main(["--organism", "homo_sapiens", "--clone", str(root),
                                                             "--graph", "g.npz", "--label", "9.9.9"]),
        "sequence:harness": lambda: runner.run(SimpleNamespace(clone=str(root), label="9.9.9")),
    }


@pytest.mark.parametrize("step", ["contests:reference", "contests:scheme_readings", "contests:key_continuity",
                                  "reliability:answers", "expression_twice:routes_idtrack", "tools:idtrack_routes",
                                  "sequence:harness"])
def test_every_step_that_imports_a_checkout_stops_at_another_commit(tmp_path, installed, step):
    root, commit = checkout(tmp_path)
    installed(from_git("0" * 40))
    with pytest.raises(SystemExit, match=f"is at commit {commit}"):
        _steps(root, tmp_path)[step]()


def test_the_expression_helper_writes_under_the_label_with_what_it_imported(tmp_path, installed):
    from idtrack_reproducibility.experiments.expression_twice import idtrack_answers
    root, commit = checkout(tmp_path)
    installed(from_git(commit))
    (tmp_path / "queries.tsv").write_text("old_row\tquery\n0\tENSG01\n")
    idtrack_answers.main("g.npz", str(tmp_path), 88, 105, "9.9.9", str(root))
    meta = json.loads((tmp_path / "idtrack-9.9.9" / "meta.json").read_text())
    assert meta["label"] == "9.9.9" and meta["idtrack"]["commit"] == commit
    assert (tmp_path / "idtrack-9.9.9" / "idtrack.tsv").read_text().splitlines()[1].split("\t")[-2] == "ENSG01"


def test_the_tools_routes_are_named_by_the_label_with_what_they_imported(tmp_path, installed, monkeypatch):
    from idtrack_reproducibility.experiments.tools import common as E
    from idtrack_reproducibility.experiments.tools import idtrack_routes
    from idtrack_reproducibility.experiments.tools import lines as LN
    from idtrack_reproducibility.families import adapter
    root, commit = checkout(tmp_path)
    installed(from_git(commit))

    class Adapter:
        def __init__(self, clone, graph, organism, release, work):
            self.api, self.interface = SimpleNamespace(convert=lambda *a, **k: None), "0.2"
            self.info = {"graph": graph}

        def ask(self, q):
            return [dict(qid=q["qid"], view="best", outcome="answer", got=["ENSG01"])]

    monkeypatch.setattr(adapter, "Adapter", Adapter)
    monkeypatch.setattr(LN, "id_lines", lambda organism: [{"qid": "q1"}])
    monkeypatch.setattr(E, "run_dir", lambda route, organism: str(tmp_path / "runs" / route / organism))
    idtrack_routes.main(["--organism", "homo_sapiens", "--clone", str(root), "--graph", "g.npz", "--label", "9.9.9"])
    for route in ("inferred", "recorded"):
        answers = tmp_path / "runs" / f"idtrack_9.9.9_{route}" / "homo_sapiens" / "answers"
        assert (answers / "shard_0_of_1.0.parquet").exists()
        load = json.loads((answers / "load_0_of_1.json").read_text())
        assert load["idtrack"] == dict(label="9.9.9", version="9.9.9", commit=commit,
                                       imported_from=os.path.realpath(root / "idtrack"))


# A package `idtrack` that loads a graph and answers no question: enough for a step to write its manifest.
SILENT_PACKAGE = '''__version__ = "9.9.9"


class API:
    @classmethod
    def load(cls, graph):
        return cls()

    def convert(self, query, inference=True):
        return None

    def convert_many(self, queries, **kwargs):
        return []
'''


@pytest.mark.parametrize("experiment", ["knowledge", "uc_gwas"])
def test_an_answers_manifest_names_the_commit_of_an_installation_from_git(tmp_path, installed, monkeypatch,
                                                                          experiment):
    """An IDTrack installed from git lies in no git work tree (`git rev-parse` beside the package names nothing): the
    manifest names the commit pip recorded for it."""
    site = installed(from_git("b" * 40))
    (site / "idtrack" / "__init__.py").write_text(SILENT_PACKAGE)
    store = tmp_path / "store"
    (store / "tables").mkdir(parents=True)
    with gzip.open(store / "tables" / "papers.tsv.gz", "wt") as fh:
        fh.write("pmid\trelease_at_date\tstrings\n")
    monkeypatch.setenv(f"IDTRACK_{experiment.upper()}_STORE", str(store))
    graph = tmp_path / "graph.npz"
    graph.write_bytes(b"graph")
    importlib.import_module(f"idtrack_reproducibility.experiments.{experiment}.answers").main(
        ["--graph", str(graph), "--version", "9.9.9"])
    manifest = json.loads((store / "answers" / "9.9.9" / "manifest.json").read_text())
    assert manifest["commit"] == "b" * 40 and manifest["version"] == "9.9.9"
