"""The configuration reads TOML by the standard library, or by `tomli` where the interpreter has no `tomllib`."""
import importlib
import sys
import tomllib
import types


def test_config_falls_back_to_tomli_without_tomllib(monkeypatch, tmp_path):
    from idtrack_reproducibility import config as CFG
    fake = types.ModuleType("tomli")
    fake.load = tomllib.load
    fake.loads = tomllib.loads
    monkeypatch.setitem(sys.modules, "tomllib", None)  # as on Python 3.10: `import tomllib` raises
    monkeypatch.setitem(sys.modules, "tomli", fake)
    try:
        importlib.reload(CFG)
        assert CFG.tomllib is fake
        (tmp_path / "c.toml").write_text('[data]\nroot = "d"\n')
        assert CFG.tomllib.load(open(tmp_path / "c.toml", "rb"))["data"]["root"] == "d"
    finally:
        monkeypatch.undo()
        importlib.reload(CFG)
    assert CFG.tomllib is tomllib
