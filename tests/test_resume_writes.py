"""A write cut off in the middle (a full file system, a stopped job) is never read back as done.

Three kinds, one test each: a failure between a step's data and the mark that says it is done; a row of an appended
index cut short and followed by the next append; a file the step reads back on its rerun (`run.json`) cut while it
was written. And a failure of this file system is no answer of the service asked: where a step keeps the errors of a
fetch or of a tool as rows, a local write error ends the step instead (`rawfile.local_write_error`).
"""
import errno
import json
import os
import subprocess
import sys
import types

import pytest

ENOSPC = OSError(errno.ENOSPC, "No space left on device")


# ---------- a failure between the data and the mark ----------


def test_the_pilot_fetch_stopped_between_its_rows_and_its_mark_does_the_series_again(data_root, monkeypatch):
    """`survey fetch` writes a series' fetch rows, then the series' mark (`pilot_series.jsonl`): a run stopped between
    the two leaves the series unmarked, and the rerun asks it again (from the store) and keeps only the fetch rows of
    marked series, so that every series has its rows once."""
    from idtrack_reproducibility.experiments.survey import pilot as P
    files = [dict(kind="list", where="series", name="l.txt.gz", url="https://example.org/l", bytes=3, exact=True)]
    monkeypatch.setattr(P.F, "series_files", lambda fetcher, acc: (files, "listing ok"))
    monkeypatch.setattr(P.F, "holding", lambda files: ("lists", ["list"]))
    monkeypatch.setattr(P.F, "list_files", lambda files: {"series": files})
    asked = []

    def get(url, name, acc, **kw):
        asked.append((acc, name))
        return dict(http_status=200, endpoint=name, bytes=3, seconds=0.0)

    fetcher = types.SimpleNamespace(client=types.SimpleNamespace(asked=0), get=get,
                                    store=types.SimpleNamespace(has=lambda n: False))
    sample = [dict(accession=a, stratum="s", stratum_size=2, stratum_drawn=2, year=2020, pdat="2020", organisms=[],
                   suppfile="", n_samples=1) for a in ("GSE1", "GSE2")]
    real = P.F.write_jsonl

    def full_at_the_second_mark(path, rows):
        if path.endswith("pilot_series.jsonl") and any(r["accession"] == "GSE2" for r in rows):
            raise ENOSPC
        real(path, rows)

    monkeypatch.setattr(P.F, "write_jsonl", full_at_the_second_mark)
    with pytest.raises(OSError):
        P.step_fetch(fetcher, sample, log=lambda *a: None)
    assert {r["series"] for r in P.F.read_jsonl(P.rec("pilot_fetches.jsonl"))} == {"GSE1", "GSE2"}  # GSE2's rows
    assert [r["accession"] for r in P.F.read_jsonl(P.rec("pilot_series.jsonl"))] == ["GSE1"]  # but not its mark
    monkeypatch.setattr(P.F, "write_jsonl", real)
    asked.clear()
    P.step_fetch(fetcher, sample, log=lambda *a: None)
    assert {acc for acc, _ in asked} == {"GSE2"}  # the marked series is not asked again
    fetches = P.F.read_jsonl(P.rec("pilot_fetches.jsonl"))
    assert sorted(r["series"] for r in fetches) == ["GSE1", "GSE2"]  # each series' rows once
    assert [r["accession"] for r in P.F.read_jsonl(P.rec("pilot_series.jsonl"))] == ["GSE1", "GSE2"]


# ---------- a cut row followed by an append ----------


def _family_g(root, n):
    from idtrack_reproducibility.families.g import client as K
    from idtrack_reproducibility.families.g import fetch as GF
    folder = os.path.join(root, "g")
    st = K.RawStore(folder, "tool", "1", "homo_sapiens")
    rid = f"r{n}"
    st.put(dict(request_id=rid, endpoint="e", http_status=200, error=None), f"body {n}".encode(), "txt", {"h": str(n)})
    reread = K.RawStore(folder, "tool", "1", "homo_sapiens")
    return [os.path.join(folder, "index.jsonl"), os.path.join(folder, "headers.jsonl")], \
        lambda: (sorted(reread.rows) == [f"r{i}" for i in range(1, n + 1)]
                 and GF.headers_of(reread, rid) == {"h": str(n)})


def _vocabularies(root, n):
    from idtrack_reproducibility.experiments.vocabularies import fetch as VF
    st = VF.Store(root)
    st.add(list_id=f"L{n}", address="https://example.org", status="200", file=f"f{n}", note="a note")
    return [st.index], lambda: [r["list_id"] for r in VF.Store(root).rows()] == [f"L{i}" for i in range(1, n + 1)] \
        and VF.Store(root).done(f"L{n}")


def _authority_record(root, n):
    from idtrack_reproducibility.experiments.authority_record import store as AS
    from idtrack_reproducibility.experiments.uc_lists import committee as CM
    raw = os.path.join(AS.exp_dir(), "raw")
    os.makedirs(os.path.join(raw, "hgnc"), exist_ok=True)
    open(os.path.join(raw, "hgnc", f"f{n}"), "w").close()
    AS._append_sources(dict(url="https://example.org", asked_at="t", bytes=1, sha256="s", http_status=200, tool="hgnc",
                            file=f"f{n}", error=None), {}, f"hgnc_complete_set_2020-01-0{n}.txt")
    return [os.path.join(raw, "SOURCES.tsv")], \
        lambda: [d for d, _ in CM.hgnc_archives(raw)] == [f"2020-01-0{i}" for i in range(1, n + 1)]


def _uc_lncrna(root, n):
    import hashlib
    from idtrack_reproducibility.experiments.uc_lncrna import store as US
    src = os.path.join(os.path.dirname(str(root)), f"src{n}.txt")
    with open(src, "w") as fh:
        fh.write(f"file {n}")
    US.Store().import_file(src, f"x/f{n}.txt", f"https://example.org/{n}", "t",
                           hashlib.sha256(f"file {n}".encode()).hexdigest(), "an earlier fetch")
    st = US.Store()
    return [st.index_path], lambda: all(US.Store().has(f"x/f{i}.txt") for i in range(1, n + 1))


def _family_g_passes(root, n):
    from idtrack_reproducibility.families.g import client as K
    from idtrack_reproducibility.families.g import fetch as GF
    from idtrack_reproducibility.families.g import score as GS
    st = K.RawStore(K.raw_dir("gprofiler", "e1", "homo_sapiens"), "gprofiler", "e1", "homo_sapiens")
    GF.record_pass(st, pass_id=f"p{n}", release=n)
    return [os.path.join(st.folder, "passes.jsonl")], \
        lambda: GS.versions_by_release("gprofiler", "homo_sapiens") == {i: ["e1"] for i in range(1, n + 1)}


def _replaced_files(root, n):
    from idtrack_reproducibility.families import replace as R
    rel = f"hunts/reproduce/r{n}.json"
    os.makedirs(os.path.dirname(os.path.join(root, rel)), exist_ok=True)
    with open(os.path.join(root, rel), "w") as fh:
        fh.write(str(n))
    R.move_file(rel, "written again", "a note")
    return [R.files_record_path(rel)], \
        lambda: [r["path"] for r in R.read_files_record(rel)] == [f"hunts/reproduce/r{i}.json" for i in range(1, n + 1)]


APPENDERS = [_family_g, _family_g_passes, _vocabularies, _authority_record, _uc_lncrna, _replaced_files]


@pytest.mark.parametrize("appender", APPENDERS, ids=[a.__name__[1:] for a in APPENDERS])
def test_a_cut_row_followed_by_an_append_leaves_both_whole_rows_read(data_root, capsys, appender):
    """A row cut short at an index's end (a write stopped in the middle) is closed by the next append, which stays a
    row of its own: the reader reads every whole row and leaves the cut one out, counted."""
    paths, _ = appender(data_root, 1)
    for p in paths:
        with open(p, "ab") as fh:
            fh.write(b'{"request_id": "cut", "endp' if p.endswith(".jsonl") else b"cut\tsh")
    paths, whole = appender(data_root, 2)
    assert whole()
    for p in paths:
        lines = open(p).read().splitlines()
        assert any(x.startswith('{"request_id": "cut"') or x == "cut\tsh" for x in lines)  # the cut line on its own
    assert "line cut short" in capsys.readouterr().err


# ---------- a file read back on the rerun, cut while it was written ----------


def test_a_cut_run_json_leaves_the_earlier_one_whole(tmp_path, monkeypatch):
    """The scorer reads its folder's `run.json` again on a rerun (the commit of an earlier scoring): a write of it that
    fails in the middle leaves the earlier file whole under its name, and the next scoring writes it whole."""
    from idtrack_reproducibility.families import scorer as S
    scores = tmp_path / "scores"
    (scores / "outcomes").mkdir(parents=True)
    (scores / "outcomes" / "part_0_of_1.json").write_text(json.dumps(
        dict(n=1, sets={}, deferred=[], missing={}, excluded={}, key="k")))
    (scores / "run.json").write_text(json.dumps(dict(commit="abc", clone_modified=False)))
    monkeypatch.setattr(S, "score_relations", lambda a, deferred: 0)
    monkeypatch.setitem(sys.modules, "idtrack_reproducibility.families.report",
                        types.SimpleNamespace(write=lambda *a: None))
    a = types.SimpleNamespace(scores_to=str(scores), parts=1, run=str(tmp_path / "run"), family="g",
                              organism="homo_sapiens", judge="j", within=None, strata=None, kinds=None, limit=None)
    real = json.dump

    def cut(obj, fh, **kw):
        fh.write('{"record_version": ')
        raise ENOSPC

    monkeypatch.setattr(S.json, "dump", cut)
    with pytest.raises(OSError):
        S.merge(a)
    assert json.loads((scores / "run.json").read_text()) == dict(commit="abc", clone_modified=False)
    monkeypatch.setattr(S.json, "dump", real)
    S.merge(a)
    assert json.loads((scores / "run.json").read_text())["family"] == "g"


# ---------- a failure of this file system is no answer ----------


def test_the_census_ends_on_a_local_write_error_while_reading_by_ranges(data_root, monkeypatch):
    """`census fetch` keeps a file the reading by ranges cannot read as that file's problem; a failure of this file
    system while it reads is no such problem: the step ends with it and writes no row for the series."""
    from idtrack_reproducibility.experiments.survey import census as CE
    place = dict(kind="list", where="GSM1", name="l.txt.gz", url="https://example.org/l", bytes=3)
    monkeypatch.setattr(CE.F, "series_files", lambda fetcher, acc: ([place], "listing ok"))
    monkeypatch.setattr(CE.F, "holding", lambda files: ("lists", ["list"]))
    monkeypatch.setattr(CE.F, "list_files", lambda files: {})
    monkeypatch.setattr(CE, "range_holdings", lambda files: {"GSM1": place})
    monkeypatch.setattr(CE, "pick", lambda places, k, rng: list(places))

    def read_by_range(fetcher, acc, f):
        raise ENOSPC

    monkeypatch.setattr(CE, "read_by_range", read_by_range)
    fetcher = types.SimpleNamespace(client=types.SimpleNamespace(asked=0),
                                    store=types.SimpleNamespace(has=lambda n: True))
    with pytest.raises(OSError):
        CE.census_one(fetcher, dict(accession="GSE1"), False, log=lambda *a: None)
    assert not os.path.exists(CE.rec("fetches.jsonl")) and not os.path.exists(CE.rec("series.jsonl"))


def test_the_uc_models_frame_ends_on_a_local_write_error_while_fetching(monkeypatch, tmp_path):
    """The GEO frame of `uc_models` sets a series aside with the reason where its metadata table cannot be fetched or
    read; a failure of this file system while it fetches is no reason of the series: the step ends with it."""
    from idtrack_reproducibility.experiments.uc_models import fetch as M

    def fetch(url, path):
        raise ENOSPC

    monkeypatch.setattr(M, "_store", lambda L: types.SimpleNamespace(fetch=fetch))
    monkeypatch.setattr(M.S, "geo_candidates", lambda path: {2020: ["GSE1"]})
    monkeypatch.setattr(M.S, "GEO_YEARS", (2020,))
    monkeypatch.setattr(M, "series_files", lambda s, acc: ["f"])
    monkeypatch.setattr(M, "choose", lambda files: (("kind", ["m"], [dict(name="meta.tsv", bytes=1, url="u")]), None))
    out = tmp_path / "frame.tsv"
    L = types.SimpleNamespace(other=lambda *p: "u.jsonl", derived=lambda *p: str(out))
    with pytest.raises(OSError):
        M.geo(L, "u")
    assert not out.exists()


def test_cbgenes_ended_by_a_local_write_error_ends_the_guessers_step(monkeypatch):
    """A list on which cbGenes gives no answer keeps the tool's message as its error; a run of cbGenes that a failure of
    this file system ended exits with `LOCAL_WRITE_EXIT` and the step ends instead of recording it."""
    from idtrack_reproducibility.experiments.survey import cbgenes as CB
    from idtrack_reproducibility.experiments.survey import guessers as GU

    def cli():
        raise ENOSPC

    pkg = types.ModuleType("cellbrowser")
    monkeypatch.setitem(sys.modules, "cellbrowser", pkg)
    monkeypatch.setitem(sys.modules, "cellbrowser.cellbrowser", types.SimpleNamespace(downloadStaticFile=None))
    monkeypatch.setitem(sys.modules, "cellbrowser.genes", types.SimpleNamespace(cbGenesCli=cli))
    monkeypatch.setattr(sys, "argv", ["cbgenes"])
    assert CB.main(["guess", "x", "human"]) == CB.LOCAL_WRITE_EXIT
    done = subprocess.CompletedProcess([], CB.LOCAL_WRITE_EXIT, stdout="", stderr="a failure of this file system")
    monkeypatch.setattr(GU.subprocess, "run", lambda *a, **k: done)
    with pytest.raises(SystemExit):
        GU.cb_guess("list.txt", "homo_sapiens")
    tool = subprocess.CompletedProcess([], 1, stdout="", stderr="no gene ids found")
    monkeypatch.setattr(GU.subprocess, "run", lambda *a, **k: tool)
    assert GU.cb_guess("list.txt", "homo_sapiens") == dict(error="no gene ids found")  # the tool's answer: a row


def test_a_uc_lncrna_download_ends_on_a_local_write_error(data_root, monkeypatch):
    """A large file of `uc_lncrna` that fails in transfer is kept as a part with its row; a failure of this file system
    while the part is written is no answer of the server: the step ends with it and writes no row."""
    from idtrack_reproducibility.experiments.uc_lncrna import store as US

    class Response:
        status_code, headers = 200, {"Content-Length": "4"}

        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

        def iter_content(self, n):
            yield b"body"

    client = types.SimpleNamespace(_wait_turn=lambda g: None,
                                   session=lambda g: types.SimpleNamespace(get=lambda *a, **k: Response()))
    st = US.Store()
    real_open = open

    def full_for_the_part(path, *a, **k):  # the file system refuses the part; every other file opens as it is
        if ".part-" in os.fspath(path):
            raise ENOSPC
        return real_open(path, *a, **k)

    monkeypatch.setattr(US, "open", full_for_the_part, raising=False)
    with pytest.raises(OSError):
        US.Fetcher(store=st, client=client).download("https://www.ebi.ac.uk/x.gz", "x.gz")
    assert not os.path.exists(st.index_path) or "x.gz" not in open(st.index_path).read()


def test_the_family_g_store_check_reads_past_a_cut_index_row(data_root, capsys):
    """`families.g.store` reads each store's index: a row cut short at its end is left out and counted, and the check
    of the stored files goes on over the whole rows."""
    from idtrack_reproducibility.families.g import client as K
    from idtrack_reproducibility.families.g import store as GS
    st = K.RawStore(K.raw_dir("gprofiler", "e1", "homo_sapiens"), "gprofiler", "e1", "homo_sapiens")
    st.put(dict(request_id="r1", endpoint="e", http_status=200, error=None), b"body", "txt", {})
    with open(st.index_path, "ab") as fh:
        fh.write(b'{"request_id": "cut", "endp')
    assert GS.run(check=True) == 0
    assert "line cut short" in capsys.readouterr().err


def _family_g_download(monkeypatch, fail):
    from idtrack_reproducibility.families.g import client as K

    class Response:
        status_code, headers, content = 200, {}, b""

        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

        def iter_content(self, n):
            if isinstance(fail, ConnectionError):
                raise fail
            yield b"body"

    client = types.SimpleNamespace(group_of=lambda url: "g", _wait_turn=lambda g: None,
                                   session=lambda g: types.SimpleNamespace(get=lambda *a, **k: Response()))
    st = K.RawStore(K.raw_dir("pyensembl", "115", "homo_sapiens"), "pyensembl", "115", "homo_sapiens")
    real_open = open

    def refuse_the_part(path, *a, **k):  # the file system refuses the part; every other file opens as it is
        if os.fspath(path).endswith(".part") and isinstance(fail, OSError) and not isinstance(fail, ConnectionError):
            raise fail
        return real_open(path, *a, **k)

    monkeypatch.setattr(K, "open", refuse_the_part, raising=False)
    return st, lambda: K.download(st, "https://ftp.example.org/x.gtf.gz", client=client)


def test_a_family_g_download_ends_on_a_local_write_error(data_root, monkeypatch):
    """A local tool's file that fails in transfer is kept as a part with its row (the next pass downloads again); a
    failure of this file system while the part is written is no answer of the server: the step ends with it and
    writes no row."""
    st, go = _family_g_download(monkeypatch, ENOSPC)
    with pytest.raises(OSError):
        go()
    assert not os.path.exists(st.index_path) or "x.gtf.gz" not in open(st.index_path).read()
    st, go = _family_g_download(monkeypatch, ConnectionError("reset by peer"))
    row = go()  # the server's failure: a row with its error
    assert row["error"].startswith("ConnectionError") and row["sha256"] is None
