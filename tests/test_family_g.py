"""Family G (other tools): the client's rate, backoff and resume on a fake server, the adapters on small invented
responses, the rule of equal truth on an invented history, the sampling's allocation and which lines a tool can pose.
No network, no data root beyond a temporary one."""
import collections
import json
import os
import re

import pytest

from idtrack_reproducibility import records
from idtrack_reproducibility.families.g import adapters as A
from idtrack_reproducibility.families.g import client as K
from idtrack_reproducibility.families.g import likeforlike as LL
from idtrack_reproducibility.families.g import sets as GS
from idtrack_reproducibility.families.g import tools as T


class FakeResponse:
    def __init__(self, status, content, headers=None):
        self.status_code, self.content, self.headers = status, content, headers or {}


class FakeSession:
    def __init__(self, script):
        self.script, self.calls = list(script), []

    def request(self, method, url, **kw):
        self.calls.append((method, url, kw.get("params"), kw.get("json"), kw.get("data")))
        r = self.script.pop(0)
        if isinstance(r, Exception):
            raise r
        return r


class Clock:
    def __init__(self):
        self.t, self.slept = 0.0, []

    def __call__(self):
        return self.t

    def sleep(self, s):
        self.slept.append(round(s, 3))
        self.t += s


def client_with(script):
    sess, clock = FakeSession(script), Clock()
    return K.Client(session_factory=lambda: sess, sleep=clock.sleep, clock=clock), sess, clock


def test_one_host_is_asked_at_its_interval(tmp_path):
    c, sess, clock = client_with([FakeResponse(200, b"[]"), FakeResponse(200, b"[1]")])
    st = K.RawStore(str(tmp_path), "ensembl_rest", "116", "sus_scrofa")
    c.fetch(st, "GET", "https://rest.ensembl.org/a", qids=["q1"], endpoint="a")
    c.fetch(st, "GET", "https://rest.ensembl.org/b", qids=["q2"], endpoint="b")
    # two requests to one host: the second waits the host's interval (7.5 per second: 0.133 s)
    assert clock.slept == [round(K.HOSTS["ensembl_rest"].interval, 3)]


def test_a_refused_request_is_waited_out_for_its_retry_after_then_asked_again(tmp_path):
    c, sess, clock = client_with([FakeResponse(429, b"slow down", {"Retry-After": "12.5"}), FakeResponse(200, b"{}")])
    st = K.RawStore(str(tmp_path), "mygene", "x", "sus_scrofa")
    row = c.fetch(st, "POST", "https://mygene.info/v3/query", data={"q": "A"}, qids=["q1"], endpoint="query")
    assert 12.5 in clock.slept and row["http_status"] == 200 and not row["error"] and len(sess.calls) == 2


def test_a_failing_server_is_retried_then_recorded_with_its_error(tmp_path):
    c, sess, clock = client_with([FakeResponse(500, b"")] * (len(K.RETRY_WAITS) + 1))
    st = K.RawStore(str(tmp_path), "biomart", "115", "sus_scrofa")
    row = c.fetch(st, "GET", "https://sep2025.archive.ensembl.org/biomart/martservice", params={"type": "registry"})
    assert row["error"] == "HTTP 500" and [s for s in clock.slept if s in K.RETRY_WAITS] == list(K.RETRY_WAITS)


def test_a_stored_answer_is_not_asked_again_and_the_index_is_the_records(tmp_path):
    c, sess, clock = client_with([FakeResponse(200, b'[{"id":"X"}]')])
    st = K.RawStore(str(tmp_path), "ensembl_rest", "116", "sus_scrofa")
    a = c.fetch(st, "POST", "https://rest.ensembl.org/archive/id", json_body={"id": ["X"]}, qids=["q1"], endpoint="archive/id")
    st2 = K.RawStore(str(tmp_path), "ensembl_rest", "116", "sus_scrofa")  # a new pass reads the store
    b = c.fetch(st2, "POST", "https://rest.ensembl.org/archive/id", json_body={"id": ["X"]}, qids=["q1"], endpoint="archive/id")
    assert a["request_id"] == b["request_id"] and len(sess.calls) == 1
    assert st2.answered("archive/id") == {"q1"} and st2.body(b) == b'[{"id":"X"}]'
    st2.compile()
    raw = records.load_raw(str(tmp_path))
    assert list(raw.columns) == records.RAW_COLUMNS and raw.iloc[0]["qids"].tolist() == ["q1"]


def test_a_version_call_is_asked_again_by_every_pass():
    assert K.request_id("GET", "u", salt="p1") != K.request_id("GET", "u", salt="p2") != K.request_id("GET", "u")


def test_hosts_of_one_service_share_its_rate():
    assert K.host_group("https://sep2025.archive.ensembl.org/biomart") == K.host_group("https://dec2021.archive.ensembl.org/x")
    with pytest.raises(ValueError):
        K.host_group("https://example.org/")


def test_retry_after_reads_seconds_and_dates():
    assert K.retry_after("3", 60) == 3.0 and K.retry_after(None, 60) == 60 and K.retry_after("garbage", 7) == 7


def store_with(tmp_path, tool, rows):
    st = K.RawStore(str(tmp_path / tool), tool, "v", "sus_scrofa")
    for i, (endpoint, qids, body, status) in enumerate(rows):
        st.put(dict(request_id=f"r{i}", tool=tool, tool_version="v", organism="sus_scrofa", endpoint=endpoint,
                    method="GET", url="u", params={}, body=None, qids=qids, asked_at=f"2026-11-24T00:00:0{i}",
                    http_status=status, seconds=1.0, bytes=None, sha256=None, file=None, error=None),
               body if isinstance(body, bytes) else json.dumps(body).encode(), "json", {})
    return st


def line(qid, ident, task, **kw):
    return dict(dict(qid=qid, id=ident, task=task, to_release=115, from_release=None, source_family="b",
                     source_stratum="b1_x", expect=[], cmp="base"), **kw)


def test_rest_archive_answers_a_current_id_itself_and_a_retired_one_its_replacements(tmp_path):
    st = store_with(tmp_path, "ensembl_rest", [("archive/id", ["q1", "q2", "q3"], [
        {"id": "ENSSSCG00000000001", "latest": "ENSSSCG00000000001.4", "is_current": "1", "possible_replacement": []},
        {"id": "ENSSSCG00000000002", "latest": "ENSSSCG00000000002.1", "is_current": "",
         "possible_replacement": [{"stable_id": "ENSSSCG00000000005", "score": 1}]}], 200)])
    ls = [line("q1", "ENSSSCG00000000001", "a"), line("q2", "ENSSSCG00000000002.1", "a"), line("q3", "ENSSSCG00000000003", "a")]
    out = A.rest(st, ls, "archive/id")
    assert out["q1"].got == ["ENSSSCG00000000001"] and out["q1"].status == "current"
    assert out["q2"].got == ["ENSSSCG00000000005"] and out["q3"].got == [] and out["q3"].status == "not_found"
    assert out["q1"].seconds == pytest.approx(1 / 3)


def test_gprofiler_none_and_na_are_no_conversion(tmp_path):
    st = store_with(tmp_path, "gprofiler", [("convert", ["q1", "q2", "q3"], {"result": [
        {"incoming": "TP53", "converted": "ENSSSCG00000000009"}, {"incoming": "XX", "converted": "None"},
        {"incoming": "YY", "converted": "N/A"}]}, 200)])
    out = A.gprofiler(st, [line("q1", "TP53", "c"), line("q2", "XX", "c"), line("q3", "YY", "c")])
    assert out["q1"].got == ["ENSSSCG00000000009"] and out["q2"].got == [] and out["q3"].got == []


def test_biomart_reads_rows_by_the_filter_value_and_needs_its_success_line(tmp_path):
    good = b"Gene stable ID\tGene name\nENSSSCG00000000001\tTP53\nENSSSCG00000000002\tTp53\n[success]\n"
    ids = b"Gene stable ID\tGene stable ID version\nENSSSCG00000000007\tENSSSCG00000000007.3\n[success]\n"
    st = store_with(tmp_path, "biomart", [("martservice:external_gene_name", ["q1"], good, 200),
                                          ("martservice:external_gene_name", ["q2"], b"Gene stable ID\tGene name\nE\tX\n", 200),
                                          ("martservice:ensembl_gene_id", ["q3"], ids, 200)])
    out = A.biomart(st, [line("q1", "TP53", "c"), line("q2", "X", "c"), line("q3", "ENSSSCG00000000007", "b")], "sus_scrofa")
    assert out["q1"].got == ["ENSSSCG00000000001", "ENSSSCG00000000002"]  # the mart's filter matches without case
    assert out["q2"].outcome == "error"  # no [success]: the response may be cut
    assert out["q3"].got == ["ENSSSCG00000000007"]


def test_mygene_leaves_out_other_annotations_of_the_species(tmp_path, monkeypatch):
    monkeypatch.setattr(A, "reference_genes", lambda o, r: {"ENSSSCG00000000001"})
    st = store_with(tmp_path, "mygene", [("query:symbol", ["q1", "q2"], [
        {"query": "A", "ensembl.gene": ["ENSSSCG00000000001", "ENSSSCG00015000001"]},
        {"query": "B", "ensembl.gene": "ENSSSCG00015000002"}], 200)])
    out = A.mygene(st, [line("q1", "A", "c"), line("q2", "B", "c")], "sus_scrofa", 116)
    assert out["q1"].got == ["ENSSSCG00000000001"] and out["q2"].got == [] and out["q2"].status == "other_annotation_only"


def test_hgnc_takes_the_first_field_of_the_chain_that_finds_a_record(tmp_path):
    st = store_with(tmp_path, "hgnc", [("fetch/symbol", ["q1"], {"response": {"numFound": 0, "docs": []}}, 200),
                                       ("fetch/prev_symbol", ["q1"], {"response": {"numFound": 1, "docs": [
                                           {"symbol": "NEW", "ensembl_gene_id": "ENSG00000000001"}]}}, 200)])
    out = A.hgnc(st, [line("q1", "OLD", "d")])
    assert out["q1"].got == ["ENSG00000000001"] and out["q1"].status == "prev_symbol"


def test_bridgedb_reads_the_ensembl_mappings(tmp_path, monkeypatch):
    st = store_with(tmp_path, "bridgedb", [("xrefsBatch/L", ["q1", "q2"],
                                            b"100\tEntrez Gene\tQ:NM_1,En:ENSSSCG00000000003,H:X\n200\tEntrez Gene\tN/A\n", 200)])
    ls = [line("q1", "100", "e", source_family="c", source_stratum="c1_default"),
          line("q2", "200", "e", source_family="c", source_stratum="c1_default")]
    out = A.bridgedb(st, ls, "sus_scrofa")
    assert out["q1"].got == ["ENSSSCG00000000003"] and out["q2"].got == []


def test_a_line_is_posed_at_the_tools_release_or_not_supported():
    rest, mart = T.TOOLS["ensembl_rest"], T.TOOLS["biomart"]
    to115 = line("q", "TP53", "c")
    atR = line("q", "TP53", "c", from_release=90, to_release=90)
    assert rest.posable(to115, "sus_scrofa") == (116, "")
    assert rest.posable(atR, "sus_scrofa")[0] is None  # a current-only service cannot answer at 90
    assert mart.posable(to115, "sus_scrofa") == (115, "")  # BioMart's archive of 115
    assert mart.posable(dict(atR, from_release=106, to_release=106), "sus_scrofa") == (106, "")
    assert T.TOOLS["hgnc"].posable(to115, "sus_scrofa")[0] is None  # human only
    assert T.TOOLS["gprofiler"].posable(line("q", "ENS", "a"), "sus_scrofa")[0] is None  # history is not its task
    assert mart.posable(line("q", "A,B", "c"), "sus_scrofa")[0] is None  # a comma cannot be a filter value


def test_gprofiler_archives_are_read_from_its_listing():
    listing = [{"date": "2018-10-02", "url": "https://biit.cs.ut.ee/gprofiler_archive3/e94_eg41_p11"},
               {"date": "2017-10-19", "url": "https://biit.cs.ut.ee/gprofiler_archive3/r1741_e90_eg37/web"},
               {"date": "2025-01-01", "url": "https://biit.cs.ut.ee/gprofiler_archive3/e113_eg59_p19"}]
    assert T.gprofiler_archives(listing) == {94: "https://biit.cs.ut.ee/gprofiler_archive3/e94_eg41_p11",
                                             113: "https://biit.cs.ut.ee/gprofiler_archive3/e113_eg59_p19"}


class FakeTruth:
    """Releases 114, 115, 116; gene G1 lives through, G2 is retired at 116 (into G3), G4 is born at 116."""

    def __init__(self):
        self.present = {"G1": {114, 115, 116}, "G2": {114, 115}, "G3": {114, 115, 116}, "G4": {116}}
        self.genes = {114: {}, 115: {}, 116: {}}
        self.succ = collections.defaultdict(dict, {"s116": {"G2": {"G3"}}})

    def sessions_between(self, lo, hi):
        return ["s116"] if lo < 116 <= hi else []

    def walk_series(self, gid, a, targets, strict):
        out = {}
        for t in targets:
            x = {gid}
            if a < 116 <= t:
                x = set().union(*(self.succ["s116"].get(g, {g}) for g in x))
            out[t] = {g for g in x if t in self.present.get(g, ())}
        return out


def release(names=None, acc=None, synonyms=None, has_synonyms=True):
    r = LL.Release.__new__(LL.Release)
    r.names = collections.defaultdict(set, names or {})
    r.acc = collections.defaultdict(set, acc or {})
    r.synonyms = collections.defaultdict(set, synonyms or {})
    r.has_xref, r.has_synonyms, r.files = True, has_synonyms, []
    return r


def test_the_rule_of_equal_truth():
    tr = FakeTruth()
    a115, a116 = release({"x": {"G1"}}), release({"x": {"G1"}})
    assert LL.judge(line("q", "G1", "a", from_release=114, expect=["G1"]), tr, a115, a116, 116) == (True, "equal")
    eq, why = LL.judge(line("q", "G2", "a", from_release=114, expect=["G2"]), tr, a115, a116, 116)
    assert not eq and "not the same" in why  # the expected gene is retired between 115 and 116
    eq, why = LL.judge(line("q", "X", "c", expect=["G1"]), tr, a115, release({"x": {"G1", "G4"}}), 116)
    assert not eq and "names other genes" in why  # the string names a new gene at 116
    assert LL.judge(line("q", "X", "c", expect=["G1"]), tr, a115, a116, 116)[0]
    eq, why = LL.judge(line("q", "X", "d", expect=["G1"]), tr, a115, release({"x": {"G1"}}, has_synonyms=False), 116)
    assert not eq and "no synonyms" in why  # a synonym line needs the synonyms of both releases
    eq, why = LL.judge(line("q", "NM_1.2", "e", expect=["G1"]), tr, release(acc={"NM_1": {"G1"}}),
                       release(acc={"NM_1": {"G3"}}), 116)
    assert not eq and "accession" in why
    # the same rule toward an earlier release (a tool at 114)
    assert LL.judge(line("q", "G1", "b", from_release=115, expect=["G1"]), tr, a115, a115, 114) == (True, "equal")


def test_allocation_is_equal_over_cells_and_takes_small_cells_whole():
    k = GS.allocate({"a": 5, "b": 1000, "c": 1000}, 100)
    assert k["a"] == 5 and k["b"] + k["c"] == 95 and abs(k["b"] - k["c"]) <= 1
    assert sum(GS.allocate({"a": 3, "b": 4}, 100).values()) == 7
    small, large = GS.allocate({"a": 50, "b": 500}, 40), GS.allocate({"a": 50, "b": 500}, 400)
    assert all(small[c] <= large[c] for c in small)  # the web lines are a part of the local ones


def test_a_g_line_is_judged_at_the_gene():
    src = dict(qid="a1|X|90|115", family="a", stratum="A1", kind="a1", id="ENSSSCG00000000001", from_release=90,
               to_release=115, cmp="versioned", expect=["ENSSSCG00000000002.3", "ENSSSCG00000000002.4"], broad=None,
               set="a1_v1", support={"ENSSSCG00000000002.3": 2})
    g = GS.to_g(src, "a1", "a", "web")
    assert g["cmp"] == "base" and g["expect"] == ["ENSSSCG00000000002"] and g["task"] == "a"
    assert g["source_cmp"] == "versioned" and g["stratum"] == "g_a1_a1" and g["support"] == {"ENSSSCG00000000002": 2}
    assert GS.task_of(dict(src, from_release=115), "a") == "b"


def test_a_line_a_tool_cannot_pose_is_never_judged_and_keeps_its_reason(tmp_path):
    import os
    import pyarrow.parquet as pq
    from idtrack_reproducibility.families.g import score as GSc
    os.makedirs(tmp_path / "outcomes")
    q = dict(line("q1", "TP53", "c"), kind="b1_x", stratum="g_b_b1_x", strategy="both", family="g", rule="set")
    n = GSc.not_supported_rows(str(tmp_path), [(q, "hgnc has no data for sus_scrofa")])
    t = pq.read_table(tmp_path / "outcomes" / GSc.NOT_SUPPORTED_PART).to_pylist()
    assert n == 2 and {r["view"] for r in t} == {"best", "all"}
    assert all(r["outcome"] == "not_supported" and r["reason"] == "hgnc has no data for sus_scrofa" for r in t)
    # the common scorer's partitions and G's part are read together by the reports (one partition: `_of_1`)
    assert GSc.NOT_SUPPORTED_PART.endswith("_of_1.parquet")


def test_the_best_reading_removes_a_version_a_tool_does_not_take():
    assert T.value(line("q", "ENSSSCG00000000007.3", "b"), "best") == "ENSSSCG00000000007"
    assert T.value(line("q", "ENSSSCG00000000007.3", "b"), "stated") == "ENSSSCG00000000007.3"
    assert T.value(line("q", "NM_001001258.1", "e"), "best") == "NM_001001258"
    assert T.value(line("q", "A0A024BTL2.45", "e"), "best") == "A0A024BTL2"
    assert T.value(line("q", "ABC.1", "c"), "best") == "ABC.1"  # a name is asked as it stands
    assert T.value(line("q", "A5GFW5-2", "e"), "best") == "A5GFW5-2"  # an isoform is not a version
    ls = [line("q1", "ENSSSCG00000000007.3", "b"), line("q2", "ENSSSCG00000000008", "b")]
    assert [q["qid"] for q in T.in_form(ls, "best")] == ["q1"] and len(T.in_form(ls, "stated")) == 2


def test_each_form_is_read_from_its_own_requests(tmp_path, monkeypatch):
    st = store_with(tmp_path, "gprofiler", [
        ("convert@stated", ["q1", "q2"], {"result": [{"incoming": "ENSSSCG00000000007.3", "converted": "None"},
                                                     {"incoming": "ENSSSCG00000000008", "converted": "ENSSSCG00000000008"}]}, 200),
        ("convert@best", ["q1"], {"result": [{"incoming": "ENSSSCG00000000007", "converted": "ENSSSCG00000000007"}]}, 200)])
    monkeypatch.setattr(K.RawStore, "of", classmethod(lambda cls, tool, version, organism: st))
    ls = [line("q1", "ENSSSCG00000000007.3", "b"), line("q2", "ENSSSCG00000000008", "b")]
    best, stated = A.answers("gprofiler", "sus_scrofa", "v", ls, form="best"), A.answers("gprofiler", "sus_scrofa", "v", ls, form="stated")
    assert best["q1"].got == ["ENSSSCG00000000007"] and stated["q1"].got == []
    assert best["q2"].got == stated["q2"].got == ["ENSSSCG00000000008"]  # an unversioned line shares the stated request


def test_a_line_of_another_release_is_kept_only_by_the_rule_of_equal_truth():
    import pandas as pd
    from idtrack_reproducibility.families.g import report as GR
    o = pd.DataFrame(dict(qid=["q1", "q2", "q3", "q4"], release=[116, 116, 115, None]))
    lines = {"q1": dict(to_release=115), "q2": dict(to_release=115), "q3": dict(to_release=115), "q4": dict(to_release=115)}
    lf = {116: {"q1": (True, "equal"), "q2": (False, "a gene of the truth is not the same at 116: G")}}
    kept, why = GR.kept_mask(o, lines, lf)
    assert kept == [True, False, True, True] and why[1] == "a gene of the truth is not the same at 116"


def test_each_subject_is_posed_by_its_own_rule():
    from idtrack_reproducibility.families.g import score as GSc
    sym = line("q", "TP53", "c")
    assert GSc.posable("ensembl_rest_lookup", line("q", "ENS", "b"), "homo_sapiens")[0] is None
    assert GSc.posable("gget", line("q", "ENSG00000000003", "b", from_release=115), "homo_sapiens") == (116, "")
    assert GSc.posable("orgdb", sym, "sus_scrofa")[0] is None  # org.Ss.eg.db has no Ensembl genes
    assert GSc.posable("ensdb", sym, "sus_scrofa") == (113, "")
    assert GSc.tier_of("seurat") == "web" and GSc.tier_of("pyensembl") == "local"


def stored_files(folder):
    import os
    return {f: open(os.path.join(folder, f), "rb").read() for f in os.listdir(folder)
            if f not in ("index.parquet",) and not f.endswith(".tmp")}


def test_failed_refused_and_retried_requests_keep_every_stored_response(tmp_path):
    """Every response stays stored as it came, failed and refused ones too, across retries and later passes; a later
    pass only adds (the store's files before are all there after, byte for byte; index.jsonl only grows)."""
    folder = str(tmp_path / "store")
    script = [FakeResponse(500, b"server error 1")] * (len(K.RETRY_WAITS) + 1) + \
        [FakeResponse(429, b"refused", {"Retry-After": "1"}), FakeResponse(400, b'{"error":"Too Many Hits"}'),
         FakeResponse(200, b'[{"query":"A"}]'), FakeResponse(200, b'[{"query":"B"}]')]
    c, sess, clock = client_with(script)
    st = K.RawStore(folder, "mygene", "v", "sus_scrofa")
    a = c.fetch(st, "POST", "https://mygene.info/v3/query", data={"q": "A,B"}, qids=["q1", "q2"], endpoint="query@best")
    assert a["error"] == "HTTP 500"
    before = stored_files(folder)
    # the next pass asks the same request again (an error is not an answer): refused, then a 400 of the whole batch
    st2 = K.RawStore(folder, "mygene", "v", "sus_scrofa")
    b = c.fetch(st2, "POST", "https://mygene.info/v3/query", data={"q": "A,B"}, qids=["q1", "q2"], endpoint="query@best")
    assert b["http_status"] == 400 and not K.usable(b) and st2.answered("query@best") == set()
    after = stored_files(folder)
    assert all(after.get(f) == v or f in ("index.jsonl", "headers.jsonl") for f, v in before.items())
    assert after["index.jsonl"].startswith(before["index.jsonl"])  # the index only grows
    # a pass of other batches answers the lines; the refused batch's response is still stored
    for q, t in (("q1", "A"), ("q2", "B")):
        c.fetch(st2, "POST", "https://mygene.info/v3/query", data={"q": t}, qids=[q], endpoint="query@best")
    final = stored_files(folder)
    assert set(after) <= set(final) and all(final[f] == v or f in ("index.jsonl", "headers.jsonl") for f, v in after.items())
    assert st2.answered("query@best") == {"q1", "q2"}
    bodies = {final[r["file"]] for r in (json.loads(x) for x in final["index.jsonl"].decode().splitlines()) if r.get("file")}
    assert {b"server error 1", b'{"error":"Too Many Hits"}', b'[{"query":"A"}]'} <= bodies


def test_an_interrupted_download_keeps_its_part(tmp_path):
    class Stream:
        status_code, headers = 200, {"Last-Modified": "x"}

        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

        def iter_content(self, n):
            yield b"partial bytes"
            raise ConnectionError("cut")

    class Sess:
        def get(self, *a, **k):
            return Stream()

    c = K.Client(session_factory=Sess, sleep=lambda s: None)
    st = K.RawStore(str(tmp_path), "pyensembl", "115", "sus_scrofa")
    row = K.download(st, "https://ftp.ensembl.org/pub/x.gtf.gz", client=c)
    assert row["error"].startswith("ConnectionError") and row["file"].endswith(".part")
    assert open(tmp_path / row["file"], "rb").read() == b"partial bytes"


def test_scoring_reads_the_store_with_the_network_off(tmp_path, monkeypatch):
    """The adapters read stored responses only: with every socket refused, the answers come from the store."""
    import socket

    def refuse(*a, **k):
        raise OSError("network off")
    monkeypatch.setattr(socket.socket, "connect", refuse)
    monkeypatch.setattr(socket, "create_connection", refuse)
    st = store_with(tmp_path, "gprofiler", [("convert@stated", ["q1"], {"result": [
        {"incoming": "TP53", "converted": "ENSSSCG00000000009"}]}, 200)])
    monkeypatch.setattr(K.RawStore, "of", classmethod(lambda cls, tool, version, organism: st))
    out = A.answers("gprofiler", "sus_scrofa", "v", [line("q1", "TP53", "c")], form="stated")
    assert out["q1"].got == ["ENSSSCG00000000009"]


def test_a_sampled_wrong_answer_is_read_by_what_the_tool_did():
    from idtrack_reproducibility.families.g import reading as RD
    at = RD.At.__new__(RD.At)
    at.rel = 116
    at.gtf = {"G1": {"region": "primary"}, "G2": {"region": "primary"}, "G3": {"region": "patch"}}
    at.names = release({"abc": {"G2"}})
    ln = lambda **k: dict(line("q", "ABC", "c", expect=["G1"]), **k)  # noqa: E731
    assert RD.tool_class(ln(), [], "error", at, None)[0] == "the service could not read the input"
    assert RD.tool_class(ln(), ["G9"], "wrong", at, None)[0] == "not a gene of the release"
    assert RD.tool_class(ln(), ["G3"], "wrong", at, None)[0] == "a gene on a patch"
    assert RD.tool_class(ln(expect=["G1", "G2"]), ["G1"], "wrong", at, None)[0] == "a part of the truth's genes"
    assert RD.tool_class(ln(authority=["G2"]), ["G2"], "wrong", at, None)[0] == "the authority's gene"
    assert RD.tool_class(ln(from_release=90), ["G2"], "wrong", at, None)[0] == "a reading of another release"
    assert RD.tool_class(ln(), ["G2"], "wrong", at, None)[0] == "another gene the string names"
    assert RD.tool_class(ln(id="XYZ"), ["G2"], "wrong", at, None)[0] == "truly wrong"
    # a line read at the target (115) is kept by the rule of equal truth: it reads alike at the tool's release
    assert RD.tool_class(ln(from_release=115, to_release=115), ["G2"], "wrong", at, None)[0] == "another gene the string names"
    assert RD.tool_class(ln(id="XYZ"), [], "wrong", at, None)[0] == "no answer, not in Ensembl's tables"
    assert RD.tool_class(ln(), [], "wrong", at, None)[0] == "no answer, not in Ensembl's tables"
    assert RD.tool_class(ln(), [], "wrong", at, None, "other_annotation_only")[0] == "another annotation's genes only"
    at.names = release({"abc": {"G2"}}, synonyms={"abc": {"G1"}})
    assert RD.tool_class(ln(), [], "wrong", at, None)[0] == "no answer"  # a tool that reads synonyms missed it
    assert RD.tool_class(ln(), [], "wrong", at, None, synonyms=False)[0] == "a synonym, which the tool does not read"
    assert set(RD.GROUPS.values()) == {"truly wrong", "right under another reading", "not a question the tool claims",
                                       "the service failed"}


def test_a_request_asked_once_answers_every_line_that_asks_it(tmp_path, monkeypatch):
    # Ensembl REST's xrefs/symbol is one request per string: the second line with the same string (or a pass after the
    # pilot asked it) finds it stored and asks nothing; the stored row names only the first line
    st = K.RawStore(str(tmp_path / "ensembl_rest"), "ensembl_rest", "116", "sus_scrofa")
    q1, q2 = line("q1", "TBX21", "c"), line("q2", "TBX21", "c", from_release=98)
    req = [x for x in T.TOOLS["ensembl_rest"].requests([q1], "sus_scrofa") if x["endpoint"] == "xrefs/symbol"][0]
    rid = K.request_id(req["method"], req["url"], req.get("params"), None)
    st.put(dict(request_id=rid, tool="ensembl_rest", tool_version="116", organism="sus_scrofa", endpoint="xrefs/symbol@stated",
                method="GET", url=req["url"], params=req["params"], body=None, qids=["q1"], asked_at="2026-11-24T00:00:00",
                http_status=200, seconds=1.0, bytes=None, sha256=None, file=None, error=None),
           json.dumps([{"type": "gene", "id": "ENSSSCG00000000001"}]).encode(), "json", {})
    monkeypatch.setattr(K.RawStore, "of", classmethod(lambda cls, tool, version, organism: st))
    out = A.answers("ensembl_rest", "sus_scrofa", "116", [q1, q2], form="stated")
    assert out["q1"].got == out["q2"].got == ["ENSSSCG00000000001"]


def test_an_idtrack_wrong_line_no_limitation_states_is_read_by_what_idtrack_did():
    from idtrack_reproducibility.families.g import reading as RD
    at = RD.At.__new__(RD.At)
    at.rel = 115
    at.gtf = {"ENSG00000000001": {"region": "primary"}, "ENSG00000000002": {"region": "patch"}, "ENSG00000000003": {"region": "patch"}}
    at.names = release({"abc": {"ENSG00000000001"}})
    ln = lambda **k: dict(line("q", "abc", "d"), **k)  # noqa: E731
    note = "no Ensembl table of any release holds the string"
    assert RD.idtrack_class(ln(note=note), ["ENSG00000000001.3"], at) == (
        "a string Ensembl's tables hold only in another case, read as that name", "L-case-synonym")
    assert RD.idtrack_class(ln(), ["ENSG00000000001.3"], at) == ("a gene where the truth names none", None)
    assert RD.idtrack_class(ln(expect=["ENSG00000000002"]), ["ENSG00000000001.3"], at, "synonym:case")[1] == "L-case-synonym"
    assert RD.idtrack_class(ln(), [], at, None, "error: MissingValueError: 'NAT'")[1] == "L-missing-values"
    assert RD.idtrack_class(ln(expect=["ENSG00000000001", "ENSG00000000002"]), ["ENSG00000000001.3"], at)[0].startswith("the truth's copies on patches")
    assert RD.idtrack_class(ln(expect=["ENSG00000000002"]), ["ENSG00000000003.1"], at)[0] == "a name on patches answered with another patch's gene"
    assert RD.idtrack_class(ln(expect=["ENSG00000000002"]), ["ENSG00000000001.1"], at) == ("another gene", None)


def test_the_documents_tables_are_the_published_tables():
    # docs/families/g.md's tables are written from results/g/v0.2.0/all/ by `report --publish` (report.write_doc)
    from idtrack_reproducibility.check import ROOT
    from idtrack_reproducibility.families.g import report as REP
    text = open(os.path.join(ROOT, REP.DOC)).read()
    for name, table in REP.doc_tables(ROOT).items():
        i, j = REP.doc_block(text, name)
        assert text[i:j] == table, f"the document's table {name} is not the published one: run `report --publish`"


def test_the_published_tables_are_the_summaries_and_the_per_line_tables_stay_in_the_data_root():
    from idtrack_reproducibility.check import ROOT
    from idtrack_reproducibility.families.g import report as REP
    have = {f[:-4] for f in os.listdir(os.path.join(ROOT, REP.PUBLISH_DIR)) if f.endswith(".tsv")}
    assert have == set(REP.PUBLISHED) and not have & set(REP.PER_LINE)


def test_idtracks_wrong_lines_of_the_sample_become_rows_of_the_limitations_table(tmp_path):
    import csv as _csv
    import json as _json
    from idtrack_reproducibility.families.g import limits_g as LG
    for org in ("sus_scrofa", "homo_sapiens"):
        run = tmp_path / org
        run.mkdir()
        _json.dump(dict(organism=org, commit="cabfd9a880c0", graph_digests=["d1"]), open(run / "run.json", "w"))
    new = "new: another gene (unexplained in the families' runs)"
    rows = [  # organism, side, qid, class, stratum (a line read for two tools counts once)
        ("sus_scrofa", "idtrack", "b1|X|60|115", "L-bridges: external_bridge", "g_b_b1_to115_shared"),
        ("sus_scrofa", "idtrack", "b1|X|60|115", "L-bridges: external_bridge", "g_b_b1_to115_shared"),
        ("sus_scrofa", "idtrack", "b1|Y|60|115", "new: a gene where the truth names none (unexplained in the families' runs)",
         "g_b_b1_to115_shared"),
        ("sus_scrofa", "idtrack", "b1|Z|85|85", new, "g_b_b1_atr_patchonly"),
        ("sus_scrofa", "idtrack", "b1|M|76|76", new, "g_b_b1_atr_shared"),
        ("homo_sapiens", "idtrack", "b1|H|70|70", new, "g_b_b1_atr_shared"),
        ("homo_sapiens", "idtrack", "b7|W", new, "g_b_b7_date"),
        ("sus_scrofa", "idtrack", "b7|V", new, "g_b_b7_date"),
        ("homo_sapiens", "idtrack", "c9|T|75", new, "g_c_c9_invented"),
        ("homo_sapiens", "idtrack", "b1|U|70|70", new, "g_b_b1_atr_shared"),  # its explained path not read
        ("sus_scrofa", "tool", "b1|V|60|115", "truly wrong", "g_b_b1_to115_shared")]
    p = tmp_path / "reading.tsv"
    with open(p, "w", newline="") as fo:
        w = _csv.writer(fo, delimiter="\t")
        w.writerow(["organism", "qid", "side", "cls", "stratum"])
        for org, side, qid, cls, st in rows:
            w.writerow([org, qid, side, cls, st])
    texts = {"L-bridges": dict(title="bridges"), "L-known": dict(title="a known limitation", what="its family's")}
    # G's map and a row with empty texts, of an invented stratum: a new cause the reading finds to be a known limitation
    known = dict(limitation="L-known", strata="^g_c_c9_", organisms="", when="another gene", **{k: "" for k in LG.TEXTS})
    gmap = LG.read_map() + [dict(known, rx=re.compile(known["strata"]), orx=re.compile(".*"))]
    read = {(org, qid) for org, side, qid, cls, st in rows if qid != "b1|U|70|70"}
    got = LG.rows(str(p), [str(tmp_path / o) for o in ("sus_scrofa", "homo_sapiens")], gmap=gmap, texts=texts, read=read)
    out = {(r["limitation"], r["organism"]): r for r in got}
    assert set(out) == {("L-bridges", "sus_scrofa"), ("L-old-name-bridge", "sus_scrofa"), ("T-copy-display-name", "sus_scrofa"),
                        ("L-mirna-host-name", "sus_scrofa"), ("L-copy-name-other-gene", "homo_sapiens"),
                        ("L-bare-numbers", "homo_sapiens"), ("UNMAPPED", "sus_scrofa"), ("L-known", "homo_sapiens"),
                        ("UNREAD", "homo_sapiens")}
    b = out[("L-bridges", "sus_scrofa")]
    assert b["answers"] == 1 and b["of_answers"] == 5 and b["share"] == "0.20000" and b["title"] == "bridges"
    assert out[("T-copy-display-name", "sus_scrofa")]["family"] == "g" and out[("T-copy-display-name", "sus_scrofa")]["group"] == "truth"
    assert out[("L-old-name-bridge", "sus_scrofa")]["cause"] == "a gene where the truth names none"
    # a row of G's map with empty texts takes the known limitation's texts; a line no row maps stays UNMAPPED
    assert out[("L-known", "homo_sapiens")]["title"] == "a known limitation"
    assert out[("L-known", "homo_sapiens")]["what"] == "its family's"
    assert out[("UNMAPPED", "sus_scrofa")]["title"] == "UNMAPPED"
    # a line of a new cause whose explained path is not read is UNREAD, though a row of the map would hold it
    u = out[("UNREAD", "homo_sapiens")]
    assert u["answers"] == 1 and u["cause"] == "another gene" and u["title"].startswith("UNREAD")
    assert out[("L-copy-name-other-gene", "homo_sapiens")]["answers"] == 1


def test_the_reports_tables_do_not_depend_on_the_order_the_file_system_lists(data_root, monkeypatch):
    """Two listings of the scored folders and stores in different orders write the same bytes: every row order of
    family G's tables is an order of their content."""
    import glob as _glob
    import pandas as pd
    from idtrack_reproducibility.families.g import fetch as GF
    from idtrack_reproducibility.families.g import report as REP
    org = "sus_scrofa"
    lines = [dict(qid=f"q{i}", task="a" if i % 2 else "c", tier="web", to_release=115, source_family="a",
                  from_release=100 + i, expect=[f"G{i}"]) for i in range(6)]
    folders = [("idtrack", "stated")] + [(s, f) for s in ("biomart", "mygene", "uniprot") for f in ("best", "stated")]
    for subj, form in folders:
        d = data_root / "families" / "g" / "runs" / subj / form / org
        d.mkdir(parents=True)
        (d / "run.json").write_text(json.dumps(dict(g=dict(tier="web"))))

    def frame(folder):
        subj, form = folder.split(os.sep)[-3:-1]
        k = sum(map(ord, subj + form))
        rows = [dict(qid=q["qid"], view=v, outcome=("right", "wrong", "undetermined")[(k + i) % 3], got=f"G{i}",
                     reason="", release=115) for i, q in enumerate(lines) for v in ("all", "best")]
        return pd.DataFrame(rows)

    monkeypatch.setattr(REP, "frame", frame)
    monkeypatch.setattr(GF, "g_lines", lambda organism, tier, *a, **k: [dict(q) for q in lines])
    monkeypatch.setattr(T, "in_form", lambda ls, form: [q for q in ls if q["task"] == "a"])
    real = _glob.glob
    out = {}
    for name, order in (("listed", lambda ps: ps), ("reversed", lambda ps: sorted(ps, reverse=True))):
        monkeypatch.setattr(REP.glob, "glob", lambda p, *a, **k: order(sorted(real(p, *a, **k))))
        o = data_root / name
        REP.run([org], str(o))
        out[name] = {f: (o / f).read_bytes() for f in sorted(os.listdir(o))}
    assert out["listed"] == out["reversed"]
    assert len(pd.read_csv(data_root / "listed" / "forms.tsv", sep="\t")) == 3


def test_idtrack_s_answer_is_judged_by_the_exact_test_in_g_s_tables(data_root, monkeypatch):
    """`idtrack_answer` judges the stored `best` answer by the exact test (a part of the truth's genes, more genes, a
    tie equal to the truth); `tool_task` gives its rate beside the two views', and `by_distance`, `disagreements` and
    the reading of IDTrack's side read it."""
    import pandas as pd
    from idtrack_reproducibility.families.g import fetch as GF
    from idtrack_reproducibility.families.g import reading as RD
    from idtrack_reproducibility.families.g import report as REP
    from idtrack_reproducibility.harness import score as HS
    org = "sus_scrofa"
    truth = (["G1"], ["G1", "G2"], ["G1"], ["G1", "G2"])
    best = (["G1"], ["G1"], ["G1", "G2"], ["G1", "G2"])
    lines = [dict(qid=f"q{i}", task="a", tier="web", to_release=115, source_family="a", from_release=100 + i,
                  expect=e, rule="set", strategy="both", cmp=None, id=f"ENSSSCG{i:011d}") for i, e in enumerate(truth)]
    answers = {(f"q{i}", v): dict(qid=f"q{i}", view=v, outcome="answer", got=g if v == "best" else ["G1", "G2", "G9"],
                                  flags=None, status="ok", match="id:exact") for i, g in enumerate(best)
               for v in ("best", "all")}
    monkeypatch.setattr(REP, "iter_answers", lambda folder, qids, views: [
        a for (q, v), a in answers.items() if q in qids and v in views])
    monkeypatch.setattr(HS, "Places", lambda organism: None)
    got = REP.idtrack_answer("folder", org, {q["qid"]: q for q in lines})
    assert [got[f"q{i}"][0] for i in range(4)] == ["right", "wrong", "wrong", "right"]
    assert got["q3"][2:] == ("G1,G2", "ok", "id:exact")
    for subj, form in (("idtrack", "stated"), ("biomart", "best")):
        d = data_root / "families" / "g" / "runs" / subj / form / org
        d.mkdir(parents=True)
        (d / "run.json").write_text(json.dumps(dict(g=dict(tier="web"))))

    def frame(folder):  # the stored verdicts: IDTrack's listing wrong everywhere, the tool right everywhere
        idtrack = folder.split(os.sep)[-3] == "idtrack"
        return pd.DataFrame([dict(qid=q["qid"], view=v, outcome="wrong" if idtrack else "right", got="G1", reason="",
                                  release=115) for q in lines for v in ("all", "best")])

    monkeypatch.setattr(REP, "frame", frame)
    monkeypatch.setattr(GF, "g_lines", lambda organism, tier, *a, **k: [dict(q) for q in lines])
    out = data_root / "out"
    REP.run([org], str(out))
    tt = pd.read_csv(out / "tool_task.tsv", sep="\t").set_index("form").loc["best"]
    assert (tt.idtrack_rate_all, tt.idtrack_rate_answer, tt.idtrack_n_answer) == (0.0, 0.5, 4)
    dist = pd.read_csv(out / "by_distance.tsv", sep="\t")
    assert dist[dist.subject == "idtrack"].right.sum() == 2
    dis = pd.read_csv(out / "disagreements.tsv", sep="\t")
    assert sorted(dis.qid) == ["q1", "q2"] and set(dis.idtrack) == {"wrong"}
    monkeypatch.setattr(REP, "idtrack_answer", lambda folder, organism, ls: got)
    (data_root / "families" / "g" / "runs" / "idtrack" / "stated" / org).mkdir(parents=True, exist_ok=True)
    assert RD.idtrack_outcomes(org, {q["qid"]: q for q in lines})["q3"] == ("ok", "id:exact", "", "G1,G2")


def test_idtrack_s_lines_of_each_outcome_follow_every_other_column_of_tool_task(data_root, monkeypatch):
    """`tool_task` gives IDTrack's lines of each outcome on the lines each of its rates is taken on (the tool's kept
    lines: its listing and its answer as the views `all` and `best` score them, its answer by the exact test), in
    columns after every other, which keep their names and places; each rate is right over right, wrong and error of
    them, the undetermined lines set aside, and the four counts make up the lines IDTrack is scored on."""
    import pandas as pd
    from idtrack_reproducibility.families.g import fetch as GF
    from idtrack_reproducibility.families.g import report as REP
    org = "sus_scrofa"
    lines = [dict(qid=f"q{i}", task="a", tier="web", to_release=115, source_family="a", from_release=100 + i,
                  expect=[f"G{i}"]) for i in range(6)]
    verdicts = {"all": ("right", "right", "wrong", "undetermined", "error", "right"),
                "best": ("right", "right", "right", "undetermined", "error", "wrong")}
    answer = ("right", "wrong", "wrong", "undetermined", "right", "right")
    for subj, form in (("idtrack", "stated"), ("biomart", "best")):
        d = data_root / "families" / "g" / "runs" / subj / form / org
        d.mkdir(parents=True)
        (d / "run.json").write_text(json.dumps(dict(g=dict(tier="web"))))

    def frame(folder):  # the tool right on every line it can pose, the last line not posable
        idtrack = folder.split(os.sep)[-3] == "idtrack"
        return pd.DataFrame([dict(qid=q["qid"], view=v, got="G1", reason="", release=115,
                                  outcome=verdicts[v][i] if idtrack else "not_supported" if i == 5 else "right")
                             for i, q in enumerate(lines) for v in ("all", "best")])

    monkeypatch.setattr(REP, "frame", frame)
    monkeypatch.setattr(REP, "idtrack_answer", lambda folder, organism, ls: {
        q["qid"]: (answer[i], "", "G1", "ok", "id:exact") for i, q in enumerate(lines)})
    monkeypatch.setattr(GF, "g_lines", lambda organism, tier, *a, **k: [dict(q) for q in lines])
    out = data_root / "out"
    REP.run([org], str(out))
    head = (out / "tool_task.tsv").read_text().split("\n", 1)[0].split("\t")
    before = ["subject", "form", "organism", "task", "tier", "lines", "excluded", "not_supported", "posed",
              "not_answered", "left_out", "kept", "right_all", "wrong_all", "undetermined_all", "error_all", "rate_all",
              "wilson_low_all", "wilson_high_all", "coverage", "idtrack_n_all", "idtrack_rate_all", "right_best",
              "wrong_best", "undetermined_best", "error_best", "rate_best", "wilson_low_best", "wilson_high_best",
              "idtrack_n_best", "idtrack_rate_best", "idtrack_n_answer", "idtrack_rate_answer"]
    assert head == before + [f"idtrack_{x}_{v}" for v in ("all", "best", "answer") for x in REP.OUTCOMES]
    r = pd.read_csv(out / "tool_task.tsv", sep="\t").iloc[0]
    assert (r.kept, r.not_supported) == (5, 1)
    counts = {v: tuple(int(r[f"idtrack_{x}_{v}"]) for x in REP.OUTCOMES) for v in ("all", "best", "answer")}
    assert counts == {"all": (2, 1, 1, 1), "best": (3, 0, 1, 1), "answer": (2, 2, 1, 0)}  # the kept lines q0 to q4
    for v, (right, wrong, undetermined, error) in counts.items():
        assert r[f"idtrack_n_{v}"] == right + wrong + undetermined + error == r.kept
        assert r[f"idtrack_rate_{v}"] == round(right / (right + wrong + error), 4)


def test_a_table_records_the_sets_it_read_and_one_made_before_a_revision_is_reported(data_root):
    """Every writer that reads G's sets records the sha256 of each set it read; the check reports a table with no record
    and a table whose record names other sets than G publishes now (a revision set published after it)."""
    from idtrack_reproducibility.families import lines as L
    from idtrack_reproducibility.families.g import sets_read as SR
    org = "sus_scrofa"
    line = dict(kind="k", task="a", tier="web", to_release=115, source_family="a", from_release=110, expect=["G1"])
    L.publish("g", org, "g_a_v1", [dict(line, qid="q1", id="A1"), dict(line, qid="q2", id="A2")], "base", __file__)

    def problems():
        found, skipped = [], []
        SR.check(found, skipped)
        assert not skipped
        return [(p[1], p[2]) for p in found]

    lf = data_root / "families" / "g" / "likeforlike" / org
    lf.mkdir(parents=True)
    (lf / "release_115.parquet").write_bytes(b"")
    (lf / "summary.json").write_text(json.dumps({"organism": org}))
    rep = data_root / "families" / "g" / "report"
    rep.mkdir(parents=True)
    (rep / "tool_task.tsv").write_text("x\n")
    # tables written before the record existed: each is reported, to be written again
    assert problems() == [
        ("families/g/likeforlike/sus_scrofa", "the rule of equal truth has no record of the sets it read: write it again"),
        ("families/g/report", "report: 1 tables with no record of the sets they read (report.sets.json): write them again")]
    # written again with the record: nothing to report
    (lf / "summary.json").write_text(json.dumps({"organism": org, SR.KEY: SR.record([org])}))
    SR.write(str(rep / "report.sets.json"), [org], ["tool_task.tsv"])
    assert problems() == []
    assert json.loads((rep / "report.sets.json").read_text())[SR.KEY] == {
        org: {"g_a_v1": L.manifest("g", org, "g_a_v1")["sha256"]}}
    # a revision set published after the tables: both are reported, by the set they did not read
    L.publish("g", org, "g_a_r1", [dict(line, qid="q1", id="A1", expect=["G9"])], "revision", __file__,
              revises=["g_a_v1"])
    assert problems() == [
        ("families/g/likeforlike/sus_scrofa", "made from other sets than G publishes: published sets it did not read: "
                                              "g_a_r1"),
        ("families/g/report/report.sets.json", f"report, {org}: made from other sets than G publishes: published sets "
                                               "it did not read: g_a_r1")]
