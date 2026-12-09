"""The portal experiment's readers and rules on small invented cases (no data needed)."""
import gzip
import hashlib

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.portal import lineages as LN
from idtrack_reproducibility.experiments.portal import lists as L
from idtrack_reproducibility.experiments.portal import score as S
from idtrack_reproducibility.experiments.portal import truth as T

MIGRATE = '''
import anndata as ad
DEPRECATED_FEATURE_IDS = [
    "ENSG00000000001",
    "ENSMUSG00000000002",
    "ENSRNOG00000000003",
    "FBgn0000004",
]
GENCODE_MAPPER = {
    "ENSG00000000001": "ENSG00000000009",
}
def migrate(input_file, output_file, collection_id, dataset_id):
    raise RuntimeError("never run")
'''


def test_the_truth_step_declares_its_cache_of_exons():
    """A step's outputs are the files it writes: the truth step declares its organism's merged exons of each stored
    GTF (`truth.EXONS`) beside its truth table."""
    import fnmatch

    from idtrack_reproducibility.experiments.portal import steps as PS

    step = next(s for s in PS.STEPS if s.name == "truth")
    for o in ("homo_sapiens", "mus_musculus"):
        path = "derived/" + T.EXONS.format(organism=o, release=104)
        assert any(fnmatch.fnmatch(path, w.replace("{organism}", o)) for w in step.writes), path


def test_parse_migrate_reads_the_literals_without_running_the_code():
    removed, renamed = L.parse_migrate(MIGRATE)
    assert removed == ["ENSG00000000001", "ENSMUSG00000000002", "ENSRNOG00000000003", "FBgn0000004"]
    assert renamed == {"ENSG00000000001": "ENSG00000000009"}
    assert [L.organism_of(x) for x in removed] == ["homo_sapiens", "mus_musculus", "rattus_norvegicus",
                                                   "drosophila_melanogaster"]


def test_read_reference():
    data = gzip.compress(b"ENSG00000000001,A1BG,5,3000,protein_coding\nERCC-00002,ERCC-00002,1,1061,synthetic\n")
    ref = L.read_reference(data)
    assert set(ref) == {"ENSG00000000001", "ERCC-00002"}


def test_overlap_counts_shared_bases_of_closed_intervals():
    assert T.overlap([(1, 10)], [(5, 20)]) == 6
    assert T.overlap([(1, 10), (20, 30)], [(10, 20)]) == 2
    assert T.overlap([(1, 5)], [(6, 9)]) == 0


def model(seq, strand, *ex):
    return dict(seq=seq, strand=strand, exons=list(ex), bases=sum(e - s + 1 for s, e in ex), name="", biotype="")


def test_place_one_several_partial_none():
    idx = T.PlaceIndex({"G1": model("1", "+", (100, 199)), "G2": model("1", "+", (150, 400)),
                        "G3": model("1", "-", (100, 199)), "G4": model("2", "+", (1000, 1100))})
    # half of the old model's 100 bases on the strand: G1 holds 100, G2 holds 50 -> two at half: several
    assert T.place_of(model("1", "+", (100, 199)), idx)[0] == "place_several"
    # G1 holds all 61 bases, G2 holds 11: one gene at half
    assert T.place_of(model("1", "+", (100, 160)), idx)[:2] == ("place_one", "G1")
    # one gene below half
    assert T.place_of(model("2", "+", (1090, 1300)), idx)[0] == "place_partial"
    # the other strand's gene does not count
    assert T.place_of(model("1", "-", (300, 400)), idx)[0] == "place_none"
    assert T.place_of(None, idx)[0] == "place_unknown"


def test_two_file_rule_portal_condition():
    old_genes = {"OLD": dict(seqname="1", start="10", end="90", strand="+"),
                 "KEEP": dict(seqname="1", start="200", end="300", strand="+")}
    new_genes = {"NEW": dict(seqname="1", start="10", end="90", strand="+"),
                 "KEEP": dict(seqname="1", start="200", end="300", strand="+")}
    old_tx = {"OLD": frozenset({"T1"}), "KEEP": frozenset({"T2"})}
    by_tx = {frozenset({"T1"}): ["KEEP"]}  # the old transcript set now under a gene the old pin already holds
    by_coord = {("1", "10", "90", "+"): ["NEW"]}
    got = T.two_file("OLD", old_genes, new_genes, old_tx, {}, by_tx, by_coord)
    assert got["portal"] == ("NEW", "coordinates")  # KEEP is refused: the old pin holds it
    assert got["any"][0] == "KEEP|NEW"


def test_record_class_three_tiers():
    old, new = {"A", "OLD"}, {"A", "B"}
    assert T.record_class("X", {"A"}, set(), old, new, "place_none") == ("merged_into_present", "gene")
    assert T.record_class("X", {"B"}, set(), old, new, "place_none") == ("replaced", "gene")
    assert T.record_class("X", {"A", "B"}, set(), old, new, "place_none") == ("split", "gene")
    assert T.record_class("X", set(), set(), old, new, "place_one", {"A"}) == ("tx_merged_into_present",
                                                                           "transcript_or_translation")
    assert T.record_class("X", set(), {"C"}, old, new, "place_one") == ("successor_not_in_pin", "gene")
    assert T.record_class("X", set(), set(), old, new, "place_one") == ("no_successor_place_one", "none")
    assert T.record_class("B", set(), set(), old, new, "place_one")[0] == "same_id_present"


def test_fold_follows_the_salted_hash():
    for unit in ("ENSG00000000003", "ENSMUSG00000000001"):
        odd = int(hashlib.sha256(("idtrack-fold-2026-11-30:" + unit).encode()).hexdigest()[:8], 16) % 2 == 1
        assert FO.fold(unit) == ("sealed" if odd else "open")


def test_lineage_unit_is_the_smallest_id_of_the_events_component():
    lin = LN.Lineages([("ENSG3", "1", "ENSG2", "1", 1, 1.0), ("ENSG2", "1", "ENSG5", "1", 2, 1.0),
                       (None, "0", "ENSG9", "1", 1, 0.0)], {1: dict(new_release="100"), 2: dict(new_release="101")},
                      [("ENSG3", "ENSG2"), ("ENSG2", "ENSG5"), (None, "ENSG9")])
    assert lin.unit("ENSG5") == lin.unit("ENSG3") == "ENSG2"
    assert lin.unit("ENSG9") == "ENSG9"


def test_judge_by_place():
    row = dict(place_class="place_one", place_gene="G1")
    assert S.judge("G1", row, {"G1"}) == "right_by_place"
    assert S.judge("G2", row, {"G1"}) == "elsewhere"
    assert S.judge("G2", row, {"G1", "G2"}) == "other_gene_at_place"
    assert S.judge("", row, {"G1"}) == "lost"
    row = dict(place_class="place_several", place_gene="")
    assert S.judge("G2", row, {"G1", "G2"}) == "at_place_undecided"
    assert S.judge("", dict(place_class="place_none", place_gene=""), set()) == "none_right"


def _scored_rows(n=40):
    """Made rows of the removed ids' table: every policy right by place, one lineage per id."""
    rows = []
    for i in range(n):
        g = f"ENSG{i:011d}"
        r = dict({c: "" for c in S.TABLE_COLUMNS}, migration="m", organism="homo_sapiens", region="primary", feature_id=g, lineage_unit=g,
                 fold=FO.fold(g), record_class="merged_into_present", biotype_group="lncRNA", renamed_to="",
                 census_nnz="1", census_n_datasets="1")
        for p in S.POLICIES:
            r[f"{p}_answer"], r[f"{p}_judge"] = "G", "right_by_place"
        r.update(idtrack_recorded_status="ok", idtrack_inferred_status="ok", idtrack_inferred_bridges="")
        rows.append(r)
    return rows


def test_policies_and_paired_on_three_halves_without_the_units_seen(monkeypatch):
    rows = _scored_rows()
    sealed = [r["lineage_unit"] for r in rows if r["fold"] == "sealed"]
    n_open = len(rows) - len(sealed)
    monkeypatch.setattr(FO, "seen", lambda e: frozenset(sealed[:3]) if e == "portal" else frozenset())
    policies = S.policy_rows(rows)
    for p in ("idtrack_inferred", "sum_recorded_tiers"):
        got = {r["half"]: r for r in policies if r["policy"] == p}
        assert set(got) == {"open", "sealed", "both"}
        assert (got["open"]["judged_units"], got["open"]["left_out_seen"]) == (n_open, 0)
        assert (got["sealed"]["judged_units"], got["sealed"]["left_out_seen"]) == (len(sealed) - 3, 3)
        assert (got["both"]["ids"], got["both"]["left_out_seen"]) == (len(rows) - 3, 3)
        assert got["both"]["right_by_place"] == len(rows) - 3
    pr = S.paired(rows, reps=20)
    assert {r["half"] for r in pr} == {"open", "sealed", "both"}
    assert {r["judged_units"] for r in pr if r["half"] == "sealed"} == {len(sealed) - 3}


def test_published_tables_hold_no_held_out_row_of_idtracks(tmp_path, monkeypatch):
    rows = _scored_rows()
    monkeypatch.setattr(FO, "seen", lambda e: frozenset())
    monkeypatch.setattr(S, "table", lambda version: [dict(r) for r in rows])
    monkeypatch.setattr(S.P, "derived_root", lambda: str(tmp_path))
    S.L.write_tsv(str(tmp_path / "lists_check.tsv"), [dict(organism="rattus_norvegicus", ids="1")])
    out = tmp_path / "scored"
    S.main(["--idtrack", "v9", "--out", str(out)])
    rd = lambda n: S.L.read_tsv(str(out / n))  # noqa: E731
    pol, twin = rd("policies.tsv"), rd("policies_sealed.tsv")
    assert {r["half"] for r in pol if r["policy"] in S.IDTRACK} == {"open"}
    assert {r["half"] for r in pol if r["policy"] == "portal"} == {"open", "sealed", "both"}
    assert {r["half"] for r in twin} == {"sealed", "both"} and {r["policy"] for r in twin} == set(S.POLICIES)
    assert {r["policy"] for r in pol if r["half"] != "open"} == {p for p in S.POLICIES if not S.sealed(p)}
    assert {r["half"] for r in rd("paired.tsv")} == {"open"}
    assert {r["half"] for r in rd("paired_sealed.tsv")} == {"sealed", "both"}
    # the step reads IDTrack's answers: its tables of ids list the ids not held out alone, the held-out ids in twins
    pub = rd("removed_ids.tsv")
    assert pub and all(r["fold"] == "open" and r["idtrack_inferred_judge"] == "right_by_place" for r in pub)
    hidden = rd("removed_ids_sealed.tsv")
    assert hidden and all(r["fold"] == "sealed" and r["idtrack_inferred_judge"] == "right_by_place" for r in hidden)
    assert {r["fold"] for r in rd("named_cases.tsv")} == {"open"}
    assert {r["fold"] for r in rd("named_cases_sealed.tsv")} == {"sealed"}
    assert {r["feature_id"] for r in rd("named_cases.tsv")} <= {r["feature_id"] for r in pub}


# ---------- the store: a refused answer's body is kept, and a part is named where it lies ----------


class _Streamed:
    def __init__(self, status, body, cut=False):
        self.status_code, self.content, self.cut = status, body, cut
        self.headers = {"Content-Length": str(len(body))}

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False

    def iter_content(self, n):
        yield self.content[: len(self.content) // 2]
        if self.cut:
            raise ConnectionError("the connection was cut")
        yield self.content[len(self.content) // 2:]


class _Client:
    def __init__(self, answer):
        self.answer = answer

    def group_of(self, url):
        return "ensembl_ftp"

    def _wait_turn(self, group):
        pass

    def session(self, group):
        return self

    def get(self, url, **kw):
        return self.answer


def _offline(monkeypatch):
    import socket

    def refuse(*a, **k):
        raise OSError("the network is not asked in this test")

    monkeypatch.setattr(socket.socket, "connect", refuse)
    monkeypatch.setattr(socket, "create_connection", refuse)


def test_store_keeps_a_refused_answers_body_whole(tmp_path, monkeypatch):
    import os

    from idtrack_reproducibility.experiments.portal import store as ST
    _offline(monkeypatch)
    st = ST.Store(str(tmp_path / "raw"))
    url = ST.ENSEMBL + "release-1/gtf/x.gtf.gz"
    page = b"<html>403 Forbidden: " + b"x" * 500 + b"</html>"
    row = ST.Fetcher(st, client=_Client(_Streamed(403, page))).download(url, "ensembl/release-1/gtf/x.gtf.gz")
    assert row["http_status"] == 403 and row["error"] == "HTTP 403"
    assert row["file"].startswith("ensembl/release-1/gtf/x.gtf.gz.failed-")
    assert open(st.path(row["file"]), "rb").read() == page  # the page the server sent, whole
    assert not os.path.exists(st.path("ensembl/release-1/gtf/x.gtf.gz"))


def test_store_names_a_cut_downloads_part_where_it_lies(tmp_path, monkeypatch):
    import os

    from idtrack_reproducibility.experiments.portal import store as ST
    _offline(monkeypatch)
    st = ST.Store(str(tmp_path / "raw"))
    url = ST.ENSEMBL + "release-1/gtf/y.gtf.gz"
    row = ST.Fetcher(st, client=_Client(_Streamed(200, b"0123456789", cut=True))).download(
        url, "ensembl/release-1/gtf/y.gtf.gz")
    assert row["error"] and row["file"].startswith("_downloads/")
    assert open(st.path(row["file"]), "rb").read() == b"01234"
    assert not os.path.exists(st.path("ensembl/release-1/gtf/y.gtf.gz"))
def test_the_classes_are_counted_by_a_step_that_reads_no_answer_of_idtrack(tmp_path, monkeypatch):
    """The record's classes hold no answer of IDTrack: a step of their own counts them (`classes`, declared without
    the package and waiting for no step that reads it), so they may list every half; `score`, which reads IDTrack's
    answers, publishes no class row, and the classes' step reads no answer even where one lies in the folder."""
    from idtrack_reproducibility.experiments import spine as SP

    us = SP.units(["portal", "record"])
    writers = SP.writers_of("portal", "derived/classes.tsv", us)
    assert writers and {w.step.name for w in writers} == {"classes"}
    assert not any(SP.reads_package(w, us) for w in writers)
    assert not any("classes" in w for s in SP.declaration("portal").STEPS if s.name == "score" for w in s.writes)
    rows = _scored_rows()
    monkeypatch.setattr(FO, "seen", lambda e: frozenset())
    asked = []
    monkeypatch.setattr(S, "table", lambda version: asked.append(version) or [dict(r) for r in rows])
    monkeypatch.setattr(S.P, "derived_root", lambda: str(tmp_path))
    S.main(["--classes"])
    got = S.L.read_tsv(str(tmp_path / "classes.tsv"))
    assert {r["half"] for r in got} == {"open", "sealed", "both"}
    assert asked == [None] and not any(k.startswith("idtrack") for k in got[0])



def _row(status, error=None, name="x"):
    return dict(url=f"https://example.org/{name}", endpoint=name, http_status=status, error=error)


def test_a_needed_file_of_the_portals_fetch_that_cannot_be_had_ends_the_step_after_the_rest_were_asked(tmp_path,
                                                                                                       monkeypatch):
    """Every file the portal's fetch steps ask is needed: one that cannot be had, whatever its class, ends the step with
    a non-zero exit naming it with its status, after the step's other requests were asked."""
    import pytest

    from idtrack_reproducibility.experiments.portal import fetch as PF
    from idtrack_reproducibility.experiments.portal import store as ST

    _offline(monkeypatch)
    f = ST.Fetcher(ST.Store(str(tmp_path / "raw")), client=_Client(None))
    asked = []
    monkeypatch.setattr(f, "get", lambda url, name, **k: asked.append(name) or _row(200, name=name))
    monkeypatch.setattr(f, "download", lambda url, name, what="": asked.append(name) or (
        _row(503, "HTTP 503", name) if "release-110/gtf/homo" in name else _row(200, name=name)))
    PF.ensembl(f)
    assert len(asked) == 2 * len(PF.ENSEMBL_GTFS)
    with pytest.raises(SystemExit, match="Homo_sapiens.GRCh38.110.gtf.gz\\): HTTP 503"):
        f.end()
    g = ST.Fetcher(ST.Store(str(tmp_path / "raw2")), client=_Client(None))
    monkeypatch.setattr(g, "get", lambda url, name, **k: _row(404, name=name))
    with pytest.raises(SystemExit, match="census_docs/.*HTTP 404.*census/_listing/.*HTTP 404"):
        PF.census(g)  # a listing the walk needs stops at once; the documents before it are named with it


def test_intake_passes_a_collection_over_only_on_the_portals_answer_and_stops_on_a_passing_failure(tmp_path,
                                                                                                   monkeypatch):
    """A collection (or a series' listing, a gene list, a hosted copy's bytes) is passed over only on the service's
    answer that it holds no such record; a passing failure or another refusal ends the step, so that no collection
    takes another's place because of it."""
    import pytest

    from idtrack_reproducibility.experiments.portal import intake as IN

    answers = {}

    class Fetcher:
        def __init__(self, *a, **k):
            self.store = None

        def get(self, url, name, **k):
            return _row(answers[name], name=name)

    datasets = [dict(collection_id=c, dataset_id=c, dataset_version_id=c, dataset_title=c) for c in ("c1", "c2")]
    monkeypatch.setattr(IN, "human_datasets", lambda: datasets)
    monkeypatch.setattr(IN.P, "Fetcher", Fetcher)
    monkeypatch.setattr(IN.SS, "Store", lambda folder: None)
    monkeypatch.setattr(IN.SS, "Fetcher", Fetcher)
    monkeypatch.setattr(IN.H, "gtf_releases", lambda organism: [])
    monkeypatch.setattr(IN.P, "derived_root", lambda: str(tmp_path))
    answers.update({"curation_api/collections/c1.json": 404, "curation_api/collections/c2.json": 410})
    IN.main([])  # both passed over on the portal's own answer
    for status in (503, 429, 403):
        answers["curation_api/collections/c2.json"] = status
        with pytest.raises(SystemExit, match=f"collections/c2.json\\): HTTP {status}"):
            IN.main([])
    answers["hosted/h.h5ad"] = 503
    with pytest.raises(SystemExit, match="HTTP 503"):
        IN.Adapter(Fetcher(), "hosted").get("https://example.org/h", "h.h5ad", "d")


def test_intake_reads_a_416_past_an_empty_hosted_copys_end_as_before_and_stops_on_another_416():
    """A hosted copy of 0 bytes answers its first block with 416 and `Content-Range: bytes */0`: intake goes on and the
    reader records the same problem as it did before a failed request was classed; a 416 whose length lies beyond the
    range asked stops the step."""
    import pytest

    from idtrack_reproducibility.experiments.portal import intake as IN
    from idtrack_reproducibility.experiments.survey import ranges as SR

    class Store:
        def __init__(self, length):
            self.length = length

        def headers_of(self, rid):
            return {"Content-Range": f"bytes */{self.length}"}

    class Fetcher:
        def __init__(self, length):
            self.store = Store(length)

        def get(self, url, name, what="", byte_range=None, **k):
            return dict(_row(416, name=name), request_id=name)

    def read(fetcher):
        size = SR.size_of(fetcher, "https://example.org/h.h5ad", "h.h5ad", "d")
        return size, SR.h5_genes(fetcher, "https://example.org/h.h5ad", "h.h5ad", "d", size)

    before = read(Fetcher(0))  # the survey's fetcher itself, as intake asked it before
    after = read(IN.Adapter(Fetcher(0), "hosted"))
    assert after == before and after[0] is None and after[1][2]["problem"]
    with pytest.raises(SystemExit, match="hosted/d/h.h5ad.range-0-.*HTTP 416"):
        read(IN.Adapter(Fetcher(5 * SR.BLOCK), "hosted"))


def test_policies_and_classes_intervals_are_over_lineages_not_ids(monkeypatch):
    """A lineage (the fold's unit) holds several ids, so a share's interval resamples lineages with their ids: where
    every lineage holds one id right by place and one lost, every resample's share is one half, and so is the interval
    (an interval over ids would be wide); the record's classes likewise."""
    monkeypatch.setattr(FO, "seen", lambda e: frozenset())
    rows = []
    for r in _scored_rows(60):
        if r["fold"] != "open":
            continue
        twin = dict(r, feature_id=r["feature_id"] + "1", record_class="replaced")
        for p in S.POLICIES:
            twin[f"{p}_judge"] = "lost"
        rows += [r, twin]
    lineages = len(rows) // 2
    assert lineages >= 10
    got = {(p["policy"], p["half"]): p for p in S.policy_rows(rows)}
    row = got[("idtrack_inferred", "open")]
    assert (row["ids"], row["judged_units"], row["right_by_place"], row["lost"]) == (2 * lineages, lineages,
                                                                                    lineages, lineages)
    assert (row["right_by_place_lo"], row["right_by_place_hi"]) == (0.5, 0.5)
    assert (row["lost_lo"], row["lost_hi"]) == (0.5, 0.5)
    assert (row["elsewhere_lo"], row["elsewhere_hi"]) == (0.0, 0.0)
    assert got[("portal", "sealed")]["ids"] == 0 and got[("portal", "sealed")]["right_by_place_lo"] == ""
    classes = {(c["half"], c["record_class"]): c for c in S.class_rows(rows)}
    c = classes[("both", "replaced")]
    assert (c["ids"], c["of"], c["share_lo"], c["share_hi"]) == (lineages, 2 * lineages, 0.5, 0.5)
