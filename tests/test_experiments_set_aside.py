"""`experiments set-aside` (experiments/set_aside.py) on made-up data roots: what stays by which rule, what goes,
the moves put back, and the refusals."""
import os

import pytest

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments import set_aside as SA
from idtrack_reproducibility.experiments import spine as S


class _Decl:
    PUBLISH = []
    SOURCES = []
    ENVIRONMENTS = {}
    DISK_GB = 0.1


STEPS = [
    S.Step("fetch", "x.fetch", "fetches", writes=("raw/index.tsv",), fetches=True, measured="t"),
    S.Step("draw", "x.draw", "draws a sample once", writes=("design/sample.tsv",), kept=("design/sample*.tsv",),
           after=("fetch",), measured="t"),
    S.Step("make", "x.make", "an output", writes=("out/{label}/table.tsv",), after=("draw",), measured="t"),
    S.Step("judge", "x.judge", "judges against an earlier run's table and reads the output's folder",
           writes=("judged/{label}.tsv",), after=("make",),
           reads=("experiments/demo/earlier_run", "experiments/demo/out/{label}"), measured="t"),
]


def _root(tmp_path, monkeypatch):
    data = tmp_path / "data"
    cfg = tmp_path / "idtrack-repro.toml"
    cfg.write_text(f'[data]\nroot = "{data}"\n[experiments]\nlabel = "9.9.9"\n'
                   f'graphs = "{data / "experiments" / "idtrack" / "graphs"}"\n[jobs]\nrunner = "local"\n')
    monkeypatch.setenv("IDTRACK_REPRO_CONFIG", str(cfg))
    for k in list(os.environ):
        if k.startswith("IDTRACK_REPRO_") and k != "IDTRACK_REPRO_CONFIG":
            monkeypatch.delenv(k)
    CFG.reset()
    decl = type("D", (_Decl,), {"STEPS": STEPS})
    monkeypatch.setattr(S, "experiment_names", lambda: ["demo"])
    monkeypatch.setattr(S, "declaration", lambda n: decl)
    return data


def _put(path, text="x", when=None):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write(text)
    if when:
        os.utime(path, (when, when))


def _tree(base):
    """{relative path: (kind, size, mtime_ns, link target)} of every entry under `base`, links not followed."""
    out = {}
    for dp, dns, fns in os.walk(base, followlinks=False):
        for f in fns + dns:
            p = os.path.join(dp, f)
            st = os.lstat(p)
            kind = "link" if os.path.islink(p) else "dir" if os.path.isdir(p) else "file"
            out[os.path.relpath(p, base)] = (kind, st.st_size if kind != "dir" else 0,
                                             st.st_mtime_ns if kind != "dir" else 0,
                                             os.readlink(p) if kind == "link" else "")
    return out


def _made_up(data):
    e = data / "experiments" / "demo"
    _put(str(e / "raw" / "index.tsv"), "fetched", 1_700_000_000)
    _put(str(e / "raw" / "files" / "a.txt"), "a", 1_700_000_000)
    _put(str(e / "design" / "sample.tsv"), "drawn", 1_700_000_100)
    _put(str(e / "design" / "sample.manifest.json"), "{}", 1_700_000_100)
    _put(str(e / "design" / "notes.txt"), "an earlier note", 1_700_000_100)
    _put(str(e / "earlier_run" / "truths.tsv"), "judged", 1_700_000_200)
    _put(str(e / "out" / "9.9.9" / "table.tsv"), "an earlier output", 1_700_000_300)
    _put(str(e / "out" / "0.1.0" / "table.tsv"), "another label's", 1_700_000_300)
    _put(str(e / ".stamps" / "demo__make.json"), "{}", 1_700_000_400)
    _put(str(e / "logs" / "job.out"), "log", 1_700_000_400)
    os.symlink("/nowhere/at/all", str(e / "logs" / "a_link"))
    _put(str(data / "experiments" / "idtrack" / "graphs" / "graph_x.npz"), "graph", 1_700_000_500)
    return e


def test_the_listing_keeps_the_store_the_declared_reads_no_unit_writes_the_kept_records_and_the_graphs(tmp_path,
                                                                                                     monkeypatch):
    data = _root(tmp_path, monkeypatch)
    _made_up(data)
    before = _tree(str(data))
    lines = []
    assert SA.cmd_set_aside(out=lines.append) == 0
    assert lines[0] == f"data root: {os.path.realpath(data)}"
    stays = {tuple(x.split("\t")[1:3]) for x in lines if x.startswith("  stays")}
    assert stays == {("store", "raw"), ("kept", "design/sample.tsv"), ("read", "earlier_run"), ("graphs", "graphs")}
    goes = {x.split("\t")[1] for x in lines if x.startswith("  goes")}
    assert goes == {"design/notes.txt", "design/sample.manifest.json", "out", ".stamps", "logs"}
    # the declared read that a unit writes (`out/{label}`) goes with the outputs, and is said apart
    assert any(x.startswith("# a declared read that units write, goes with the outputs: demo/out/9.9.9\t1 files")
               for x in lines)
    assert _tree(str(data)) == before  # the listing changes nothing


def test_move_renames_what_goes_keeps_the_rest_in_place_and_restore_gives_the_same_tree(tmp_path, monkeypatch):
    data = _root(tmp_path, monkeypatch)
    e = _made_up(data)
    before = _tree(str(data / "experiments"))
    kept = os.lstat(e / "design" / "sample.tsv").st_mtime_ns
    lines = []
    with pytest.raises(SA.Refused, match="not the configured data root"):
        SA.cmd_set_aside(move_root=str(tmp_path / "another"), out=lines.append)
    assert _tree(str(data / "experiments")) == before
    SA.cmd_set_aside(move_root=str(data), out=lines.append)
    folder = lines[-1].split("moved into ")[1].split(";")[0]
    assert sorted(os.listdir(e)) == ["design", "earlier_run", "raw"]
    assert sorted(os.listdir(e / "design")) == ["sample.tsv"]
    assert os.lstat(e / "design" / "sample.tsv").st_mtime_ns == kept  # a kept path inside an entry stays with its times
    moved = os.path.join(folder, "experiments", "demo")
    assert os.path.islink(os.path.join(moved, "logs", "a_link"))  # a link moves as a link
    assert os.readlink(os.path.join(moved, "logs", "a_link")) == "/nowhere/at/all"
    with open(os.path.join(folder, SA.TABLE)) as fh:
        rows = fh.read().splitlines()
    assert rows[0].split("\t") == SA.COLUMNS and len(rows) == 1 + 5
    # a second move on a clean root moves nothing
    lines2 = []
    SA.cmd_set_aside(move_root=str(data), out=lines2.append)
    assert any(x.startswith("# goes: 0 entries") for x in lines2)
    # restore refuses where a path to put back exists, and then gives the same tree
    _put(str(e / "logs" / "job.out"), "new")
    with pytest.raises(SA.Refused, match="exists"):
        SA.cmd_set_aside(move_root=str(data), restore_from=folder, out=lines.append)
    os.remove(e / "logs" / "job.out")
    os.rmdir(e / "logs")
    SA.cmd_set_aside(move_root=str(data), restore_from=folder, out=lines.append)
    after = _tree(str(data / "experiments"))
    assert after == before


def test_an_experiment_that_is_a_link_to_another_root_is_named_and_nothing_moves(tmp_path, monkeypatch):
    other = tmp_path / "other"
    _made_up(other)
    data = _root(tmp_path, monkeypatch)
    os.makedirs(data / "experiments")
    os.symlink(str(other / "experiments" / "demo"), str(data / "experiments" / "demo"))
    mine, theirs = _tree(str(data)), _tree(str(other))
    lines = []
    SA.cmd_set_aside(out=lines.append)
    assert f"  a link to {os.path.realpath(other / 'experiments' / 'demo')}: not this root's; nothing is done here" \
        in lines
    with pytest.raises(SA.Refused, match="demo: an experiment's folder that is a link"):
        SA.cmd_set_aside(move_root=str(data), out=lines.append)
    assert _tree(str(data)) == mine and _tree(str(other)) == theirs
    assert not os.path.exists(data / "earlier")


def test_move_refuses_while_a_job_of_the_plan_is_alive_and_an_index_of_fetched_files_would_go(tmp_path, monkeypatch):
    data = _root(tmp_path, monkeypatch)
    _made_up(data)
    before = _tree(str(data))
    monkeypatch.setattr(CFG.get(), "runner", "slurm")
    monkeypatch.setattr(S, "queued_jobs", lambda: {S.job_name(S.units()["demo:make"])})
    with pytest.raises(SA.Refused, match="queued or running"):
        SA.cmd_set_aside(move_root=str(data), out=lambda *a: None)
    monkeypatch.setattr(S, "queued_jobs", lambda: set())
    _put(str(data / "experiments" / "demo" / "logs" / "INDEX.tsv"), "an index of fetched files")
    before = _tree(str(data))
    with pytest.raises(SA.Refused, match="index"):
        SA.cmd_set_aside(move_root=str(data), out=lambda *a: None)
    assert _tree(str(data)) == before
