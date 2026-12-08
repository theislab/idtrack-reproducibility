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


def _root(tmp_path, monkeypatch, steps=None):
    steps = steps or STEPS
    data = tmp_path / "data"
    cfg = tmp_path / "idtrack-repro.toml"
    cfg.write_text(f'[data]\nroot = "{data}"\n[experiments]\nlabel = "9.9.9"\n'
                   f'graphs = "{data / "experiments" / "idtrack" / "graphs"}"\n[jobs]\nrunner = "local"\n')
    monkeypatch.setenv("IDTRACK_REPRO_CONFIG", str(cfg))
    for k in list(os.environ):
        if k.startswith("IDTRACK_REPRO_") and k != "IDTRACK_REPRO_CONFIG":
            monkeypatch.delenv(k)
    CFG.reset()
    decl = type("D", (_Decl,), {"STEPS": steps})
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
    _put(str(e / "probe" / "SOURCES.tsv"), "fetched by hand", 1_700_000_600)
    _put(str(e / "probe" / "page.body"), "a page", 1_700_000_600)
    _put(str(data / "experiments" / "idtrack" / "graphs" / "graph_x.npz"), "graph", 1_700_000_500)
    _put(str(data / "experiments" / "elsewhere" / "raw" / "kept.txt"), "a store of no experiment", 1_700_000_700)
    _put(str(data / "experiments" / "elsewhere" / "made.tsv"), "made", 1_700_000_700)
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
    assert stays == {("store", "raw"), ("kept", "demo:draw"), ("read", "earlier_run"), ("fetched", "probe")}
    assert "  stays\tkept\tdemo:draw\t1 files\t5 bytes" in lines  # the kept records, counted per unit
    assert any(x.startswith("  stays\tfetched\tprobe\t2 files") and x.endswith("no declared output can lie in it")
               for x in lines)
    # folders the plan does not know are left whole (the graphs' folder of this made-up plan among them)
    assert lines[lines.index("== elsewhere") + 1].startswith("  not of the plan: nothing is done here")
    assert lines[lines.index("== idtrack") + 1].startswith("  not of the plan: nothing is done here")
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
    monkeypatch.setattr(S, "status", lambda u, us, memo=None: ("missing", ""))
    SA.cmd_set_aside(move_root=str(data), out=lines.append)
    folder = [x for x in lines if "moved into " in x][0].split("moved into ")[1].split(";")[0]
    assert lines[-1] == "# after the move: 0 entries would still go; units by status: missing 4"
    assert sorted(os.listdir(e)) == ["design", "earlier_run", "probe", "raw"]
    assert sorted(os.listdir(data / "experiments" / "elsewhere")) == ["made.tsv", "raw"]  # not of the plan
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


def test_move_refuses_while_a_job_of_the_plan_is_alive_and_where_fetched_and_derived_are_mixed(tmp_path,
                                                                                                monkeypatch):
    data = _root(tmp_path, monkeypatch)
    _made_up(data)
    before = _tree(str(data))
    monkeypatch.setattr(CFG.get(), "runner", "slurm")
    monkeypatch.setattr(S, "queued_jobs", lambda: {S.job_name(S.units()["demo:make"])})
    with pytest.raises(SA.Refused, match="queued or running"):
        SA.cmd_set_aside(move_root=str(data), out=lambda *a: None)
    assert _tree(str(data)) == before
    monkeypatch.setattr(S, "queued_jobs", lambda: set())
    _put(str(data / "experiments" / "demo" / "out" / "INDEX.tsv"), "an index of fetched files among outputs")
    before = _tree(str(data))
    lines = []
    with pytest.raises(SA.Refused, match="fetched files"):
        SA.cmd_set_aside(move_root=str(data), out=lines.append)
    assert any("fetched and derived are mixed" in x for x in lines)
    assert _tree(str(data)) == before


def test_a_folder_the_plan_does_not_know_is_acted_on_only_when_named_and_its_store_stays(tmp_path, monkeypatch):
    data = _root(tmp_path, monkeypatch)
    _made_up(data)
    monkeypatch.setattr(S, "status", lambda u, us, memo=None: ("missing", ""))
    lines = []
    SA.cmd_set_aside(only=["elsewhere"], move_root=str(data), out=lines.append)
    assert sorted(os.listdir(data / "experiments" / "elsewhere")) == ["raw"]
    assert os.path.exists(data / "experiments" / "demo" / "out" / "9.9.9" / "table.tsv")  # not named: untouched


def test_a_move_that_stops_after_a_row_loses_no_rename_and_restore_skips_the_row_not_made(tmp_path, monkeypatch):
    data = _root(tmp_path, monkeypatch)
    _made_up(data)
    before = _tree(str(data / "experiments"))
    real, calls = os.rename, []

    def stopping(a, b):
        calls.append(a)
        if len(calls) == 3:
            raise OSError("stopped")
        real(a, b)
    os.rename = stopping
    try:
        with pytest.raises(OSError, match="stopped"):
            SA.cmd_set_aside(move_root=str(data), out=lambda *a: None)
    finally:
        os.rename = real
    (folder,) = [os.path.join(data, "earlier", x) for x in os.listdir(data / "earlier")]
    rows = SA._rows(folder)
    assert len(rows) == 3 and SA._not_made(rows[-1], str(os.path.realpath(data)))  # the row was written first
    lines = []
    monkeypatch.setattr(S, "status", lambda u, us, memo=None: ("missing", ""))
    with pytest.raises(SA.Refused):  # a second move in the same second would meet its own folder; say it first
        SA.move(str(data), out=lines.append, now=__import__("datetime").datetime.strptime(
            os.path.basename(folder), "%Y-%m-%dT%H-%M-%SZ"))
    assert any("its last row was not made" in x for x in lines)
    out = []
    SA.cmd_set_aside(move_root=str(data), restore_from=folder, out=out.append)
    assert any("was not made" in x and "skipped" in x for x in out) and out[-1].startswith("# restored 2 entries")
    assert _tree(str(data / "experiments")) == before


def test_a_moved_entry_keeps_its_own_time_after_the_move_and_after_restore(tmp_path, monkeypatch):
    """A folder renamed into another parent takes the rename's time on a networked file system (the test's own
    temporary folder lies on one here); the command gives every moved entry, folder, file or link, its own time back."""
    data = _root(tmp_path, monkeypatch)
    e = _made_up(data)
    os.symlink("/nowhere/else", str(e / "old_link"))
    past = 1_500_000_000_000_000_000
    for p in (e / "logs", e / "design" / "notes.txt"):
        os.utime(p, ns=(past, past))
    os.utime(e / "old_link", ns=(past, past), follow_symlinks=False)
    monkeypatch.setattr(S, "status", lambda u, us, memo=None: ("missing", ""))
    lines = []
    SA.cmd_set_aside(move_root=str(data), out=lines.append)
    folder = [x for x in lines if "moved into " in x][0].split("moved into ")[1].split(";")[0]
    moved = os.path.join(folder, "experiments", "demo")
    for rel in ("logs", "design/notes.txt", "old_link"):
        assert os.lstat(os.path.join(moved, rel)).st_mtime_ns == past, rel
    SA.cmd_set_aside(move_root=str(data), restore_from=folder, out=lines.append)
    for rel in ("logs", "design/notes.txt", "old_link"):
        assert os.lstat(e / rel).st_mtime_ns == past, rel


FETCHING = [
    S.Step("frame", "x.frame", "fetches and writes its records beside the store",
           writes=("raw/index.tsv", "records/series.jsonl"), kept=("records/verdict_*.json",), fetches=True,
           measured="t"),
    S.Step("read", "x.read", "reads the records", writes=("tables/read.tsv",), after=("frame",), measured="t"),
]


def test_the_fetched_state_stays_by_its_steps_declarations_and_a_derived_output_goes(tmp_path, monkeypatch):
    data = _root(tmp_path, monkeypatch, FETCHING)
    e = data / "experiments" / "demo"
    _put(str(e / "raw" / "index.tsv"), "fetched")
    _put(str(e / "records" / "series.jsonl"), "what was listed")
    _put(str(e / "records" / "verdict_GSE1.json"), "accepted")
    _put(str(e / "records" / "notes.txt"), "an earlier note")
    _put(str(e / "tables" / "read.tsv"), "derived")
    lines = []
    SA.cmd_set_aside(out=lines.append)
    assert "  stays\tfetch\tdemo:frame\t1 files\t15 bytes" in lines
    assert "  stays\tkept\tdemo:frame\t1 files\t8 bytes" in lines
    goes = {x.split("\t")[1] for x in lines if x.startswith("  goes")}
    assert goes == {"records/notes.txt", "tables"}


def test_a_path_the_fetched_state_and_a_derived_output_both_match_is_refused_as_mixed(tmp_path, monkeypatch):
    mixed = [FETCHING[0], S.Step("derive", "x.derive", "writes into the records", writes=("records/series*.jsonl",),
                                 after=("frame",), measured="t")]
    data = _root(tmp_path, monkeypatch, mixed)
    e = data / "experiments" / "demo"
    _put(str(e / "raw" / "index.tsv"), "fetched")
    _put(str(e / "records" / "series.jsonl"), "both")
    _put(str(e / "records" / "other.txt"), "goes")
    before = _tree(str(data))
    lines = []
    with pytest.raises(SA.Refused, match="fetched files"):
        SA.cmd_set_aside(move_root=str(data), out=lines.append)
    assert any("fetched state and derived output are mixed" in x and "demo:derive" in x for x in lines)
    assert _tree(str(data)) == before


def test_a_fetch_step_that_remakes_its_records_from_the_store_lets_them_go(tmp_path, monkeypatch):
    steps = [S.Step("frame", "x.frame", "remade from the store alone", writes=("raw/index.tsv", "records/series.jsonl"),
                    fetches=True, from_store=True, measured="t"),
             S.Step("trials", "x.trials", "cannot be remade without the network", writes=("raw/t.tsv", "records/t.jsonl"),
                    fetches=True, measured="t")]
    data = _root(tmp_path, monkeypatch, steps)
    e = data / "experiments" / "demo"
    _put(str(e / "raw" / "index.tsv"), "fetched")
    _put(str(e / "records" / "series.jsonl"), "remade")
    _put(str(e / "records" / "t.jsonl"), "kept")
    lines = []
    SA.cmd_set_aside(out=lines.append)
    assert "  stays\tfetch\tdemo:trials\t1 files\t4 bytes" in lines
    assert not any("demo:frame" in x for x in lines if x.startswith("  stays"))
    assert {x.split("\t")[1] for x in lines if x.startswith("  goes")} == {"records/series.jsonl"}
