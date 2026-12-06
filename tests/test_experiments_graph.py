"""The step `idtrack:graph` (experiments/graph.py): the released graph where the installed IDTrack's catalogue lists
it, copied from the catalogue's addresses or a configured folder and accepted by its content digest; built or loaded
where it lists none. IDTrack is stood in for by small modules (no graph is built or read)."""
import json
import os
import sys
import types

import pytest

from idtrack_reproducibility.experiments import graph as G
from idtrack_reproducibility.experiments import spine as S


class Entry:
    def __init__(self, organism, snapshot):
        self.organism, self.snapshot_release = organism, snapshot
        self.file = f"graph_{organism}_assembly1_min48_max{snapshot}.npz"
        self.digest, self.sha256 = "d" * 64, "s" * 64


class Fetched:
    def __init__(self, path, address, identical):
        self.path, self.address, self.identical_bytes = path, address, identical


@pytest.fixture
def idtrack(monkeypatch):
    """Stand-ins of `idtrack`, `idtrack.catalogue` and `idtrack._version`; returns what they were asked."""
    asked = {"fetch": [], "build": [], "load": []}
    listed = {}

    def find(organism, release):
        return listed.get((organism, release))

    def fetch(entry, folder, source):
        asked["fetch"].append((entry.organism, folder, source))
        path = os.path.join(folder, entry.file)
        held = os.path.exists(path)
        if not held:
            with open(path, "wb") as fh:
                fh.write(b"released")
        return Fetched(path, None if held else (source or "https://example.org/" + entry.file), True)

    class Graph:
        def __init__(self, digest):
            self.record = types.SimpleNamespace(content_digest=digest)

    class API:
        def __init__(self, digest):
            self.graph = Graph(digest)

        @staticmethod
        def graph_path(organism, snapshot, folder):
            return os.path.join(folder, f"graph_{organism}_assembly1_min48_max{snapshot}.npz")

        @classmethod
        def load(cls, path):
            asked["load"].append(path)
            return cls("d" * 64)

        @classmethod
        def build(cls, organism, snapshot, folder):
            asked["build"].append(organism)
            with open(cls.graph_path(organism, snapshot, folder), "wb") as fh:
                fh.write(b"built")
            return cls("b" * 64)

    pkg = types.ModuleType("idtrack")
    pkg.API = API
    cat = types.ModuleType("idtrack.catalogue")
    cat.catalogue = lambda: types.SimpleNamespace(find=find)
    cat.fetch = fetch
    ver = types.ModuleType("idtrack._version")
    ver.package_version = lambda: "9.9.9"
    ver.package_commit = lambda: "c" * 40
    pkg.catalogue, pkg._version = cat, ver
    monkeypatch.setitem(sys.modules, "idtrack", pkg)
    monkeypatch.setitem(sys.modules, "idtrack.catalogue", cat)
    monkeypatch.setitem(sys.modules, "idtrack._version", ver)
    return asked, listed


def test_a_listed_graph_is_the_released_one_copied_from_the_configured_folder(tmp_path, idtrack):
    asked, listed = idtrack
    listed[("sus_scrofa", 116)] = Entry("sus_scrofa", 116)
    mirror = str(tmp_path / "mirror")
    out = G.put("sus_scrofa", str(tmp_path / "graphs"), 116, mirror)
    assert asked["fetch"] == [("sus_scrofa", str(tmp_path / "graphs"), mirror)] and asked["build"] == []
    assert out["how"] == "released" and out["came_from"] == "the configured folder"
    assert out["catalogue_digest"] == out["content_digest"] == "d" * 64 and out["identical_to_published"] is True
    rec = json.load(open(G.record_path(str(tmp_path / "graphs"), "sus_scrofa", 116)))
    assert rec == out and mirror not in json.dumps(rec)  # the configured folder is not written by its path


def test_without_a_folder_the_catalogues_address_is_asked_and_written(tmp_path, idtrack):
    asked, listed = idtrack
    listed[("sus_scrofa", 116)] = Entry("sus_scrofa", 116)
    out = G.put("sus_scrofa", str(tmp_path / "graphs"), 116, "")
    assert asked["fetch"][0][2] is None
    assert out["came_from"].startswith("the catalogue's address https://")
    again = G.put("sus_scrofa", str(tmp_path / "graphs"), 116, "")
    assert again["came_from"] == "the folder already" and again["sha256"] == out["sha256"]


def test_a_graph_whose_content_is_not_the_catalogues_stops_the_step(tmp_path, idtrack, monkeypatch):
    asked, listed = idtrack
    entry = Entry("sus_scrofa", 116)
    entry.digest = "e" * 64
    listed[("sus_scrofa", 116)] = entry
    with pytest.raises(SystemExit, match="the catalogue's"):
        G.put("sus_scrofa", str(tmp_path / "graphs"), 116, "")
    assert not os.path.exists(G.record_path(str(tmp_path / "graphs"), "sus_scrofa", 116))


def test_an_unlisted_graph_is_built_once_then_loaded(tmp_path, idtrack):
    asked, listed = idtrack
    out = G.put("danio_rerio", str(tmp_path / "graphs"), 116, "")
    assert asked["fetch"] == [] and asked["build"] == ["danio_rerio"] and out["how"] == "built"
    out = G.put("danio_rerio", str(tmp_path / "graphs"), 116, "")
    assert asked["build"] == ["danio_rerio"] and out["how"] == "loaded" and "catalogue_digest" not in out


def test_the_source_is_a_setting_left_out_of_the_stamp(tmp_path, monkeypatch):
    cfg = tmp_path / "idtrack-repro.toml"
    cfg.write_text(f'[data]\nroot = "{tmp_path / "data"}"\n[experiments]\nlabel = "9.9.9"\n'
                   f'graphs_source = "files"\n[jobs]\nname_prefix = "t_"\n')
    monkeypatch.setenv("IDTRACK_REPRO_CONFIG", str(cfg))
    monkeypatch.delenv("IDTRACK_REPRO_GRAPHS_SOURCE", raising=False)
    from idtrack_reproducibility import config as CFG
    CFG.reset()
    request_cleanup = CFG.reset
    (step,) = S._IdtrackDeclaration.steps(["sus_scrofa"])
    unit = S.Unit("idtrack", step, "sus_scrofa")
    assert S.fill("{graphs_source}", unit) == str(tmp_path / "files")
    assert S.fill("{graphs_source}", unit, symbolic=True) == "{graphs_source}"
    monkeypatch.setenv("IDTRACK_REPRO_GRAPHS_SOURCE", str(tmp_path / "other"))
    assert S.fill("{graphs_source}", unit) == str(tmp_path / "other")
    request_cleanup()
