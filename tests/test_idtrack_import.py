"""The IDTrack a step imports is the IDTrack the run's label names (`idtrack_import.py`): a made installation (a
distribution's record with pip's `direct_url.json`) and a made checkout (a git work tree holding a package `idtrack`),
put first on the path, stand for the `idtrack` environment and `[experiments] idtrack_source`."""
import importlib
import json
import os
import re
import subprocess
import sys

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
    no record); the package imported before is forgotten, and the path is restored after the test."""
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
    return make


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

