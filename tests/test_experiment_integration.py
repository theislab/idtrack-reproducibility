"""The integration experiment's rules on small invented cases (no data needed)."""
import gzip

from idtrack_reproducibility.experiments.integration import deposits as DP
from idtrack_reproducibility.experiments.integration import frame as FR
from idtrack_reproducibility.experiments.integration import layout as L
from idtrack_reproducibility.experiments.integration import rows as RO
from idtrack_reproducibility.experiments.integration import space as SP


def soft(*samples):
    lines = ["^SERIES = GSE1", "!Series_title = x"]
    for gsm, fields in samples:
        lines.append(f"^SAMPLE = {gsm}")
        lines += [f"{k} = {v}" for k, v in fields]
    return gzip.compress("\n".join(lines).encode())


def test_design_and_patterns_load():
    d = L.design()
    assert d["choice"]["n_series"] == 12 and d["dataset"]["cells"] == 5000
    names = [t for t, _ in FR.tissue_patterns()]
    assert "blood" in names and "bone_marrow" in names and len(names) == len(set(names))


def test_tissue_by_characteristic_then_source():
    d, pats = L.design()["frame"], FR.tissue_patterns()
    s = FR.sample_fields(soft(("GSM1", [("!Sample_characteristics_ch1", "tissue: Peripheral blood"),
                                        ("!Sample_source_name_ch1", "PBMC")]),
                              ("GSM2", [("!Sample_source_name_ch1", "PBMCs")])))
    assert FR.series_tissue(s, pats, d)[0] == "blood"


def test_tissue_several_and_in_vitro():
    d, pats = L.design()["frame"], FR.tissue_patterns()
    two = FR.sample_fields(soft(("GSM1", [("!Sample_characteristics_ch1", "tissue: lung")]),
                                ("GSM2", [("!Sample_characteristics_ch1", "tissue: blood")])))
    assert FR.series_tissue(two, pats, d)[0] == "several"
    vitro = FR.sample_fields(soft(("GSM1", [("!Sample_characteristics_ch1", "tissue: kidney organoid")])))
    assert FR.series_tissue(vitro, pats, d)[0] == "in_vitro"
    line = FR.sample_fields(soft(("GSM1", [("!Sample_characteristics_ch1", "cell line: K562"),
                                           ("!Sample_characteristics_ch1", "tissue: blood")])))
    assert FR.series_tissue(line, pats, d)[0] == "in_vitro"


def test_bone_marrow_is_not_bone():
    d, pats = L.design()["frame"], FR.tissue_patterns()
    s = FR.sample_fields(soft(("GSM1", [("!Sample_characteristics_ch1", "tissue: bone marrow")])))
    assert FR.series_tissue(s, pats, d)[0] == "bone_marrow"


def test_order_of_trial_spreads_releases_first():
    rows = [dict(series=f"GSE{i}", release=r) for i, r in enumerate([80, 80, 90, 90, 90, 100])]
    o = FR.order_of_trial(rows, dict(n_series=12, seed=1))
    assert [x["release"] for x in o[:3]] == [80, 90, 100]
    assert [x["release"] for x in o[3:]] == [80, 90, 90]
    assert sorted(x["series"] for x in o) == sorted(r["series"] for r in rows)


def test_order_of_trial_more_releases_than_slots():
    rows = [dict(series=f"GSE{r}", release=r) for r in range(70, 100)]
    o = FR.order_of_trial(rows, dict(n_series=4, seed=1))
    assert [x["release"] for x in o[:4]] == [70, 80, 89, 99]


def test_label_column_rule():
    d = L.design()["dataset"]
    vals = {"seurat_clusters": {"0", "1", "2"}, "predicted.celltype.l1": {"CD4 T", "B", "NK"},
            "cell_type": {"T"}, "orig.ident": {"a", "b"}}
    assert DP.label_column(list(vals), vals.get, d) == "predicted.celltype.l1"
    assert DP.label_column(["seurat_clusters"], vals.get, d) is None
    more = {"cell_type_ontology_term_id": {"CL:1", "CL:2"}, "Bcelltype": {"naive", "memory"},
            "predicted.celltype.l2.score": {"0.5", "0.9"}}
    assert DP.label_column(list(more), more.get, d) == "Bcelltype"


def test_cell_names_from_row_names():
    import io
    import pandas as pd
    df = pd.read_csv(io.StringIO('"a" "celltype"\n"S1_AAAACCCCGGGGTTTT-1" "x" "T"\n"S1_CCCCGGGGTTTTAAAA-1" "y" "B"\n'), sep=" ")
    names, col = DP.cell_names(df)
    assert col == "index" and names[0] == "S1_AAAACCCCGGGGTTTT-1"
    assert DP.split_barcode("CAP-JH-v002_AAAGCGGA") == ("AAAGCGGA", "CAP-JH-v002_|")


def test_gene_columns():
    ids = ["ENSG00000141510", "ENSG00000012048"]
    got = DP.gene_columns(["TP53", "BRCA1"], {"gene_ids": ids})
    assert got[0] == ids and got[1] == ["TP53", "BRCA1"]
    got = DP.gene_columns(ids, {"feature_name": ["TP53", "BRCA1"]})
    assert got[1] == ["TP53", "BRCA1"]
    assert DP.gene_columns(["TP53", "BRCA1"], {})[0] is None


def test_join_cells_whole_name_and_by_group():
    bcs = ["AAAACCCCGGGGTTTT-1", "CCCCGGGGTTTTAAAA-1", "GGGGTTTTAAAACCCC-1"]
    hit, how, n = DP.join_cells(bcs[:2], ["T", "B"], bcs)
    assert how == "whole name" and hit == {0: "T", 1: "B"}
    names = ["s1_AAAACCCCGGGGTTTT", "s1_CCCCGGGGTTTTAAAA", "s2_AAAACCCCGGGGTTTT", "s2_GGGGTTTTAAAACCCC",
             "s2_CCCCGGGGTTTTAAAA"]
    hit, how, n = DP.join_cells(names, ["T", "B", "NK", "Mono", "DC"], bcs)
    assert "s2_" in how and hit == {0: "NK", 1: "DC", 2: "Mono"}


def test_make_unique():
    assert DP.make_unique(["ab", "cd", "ab", "ab", "ab-1"]) == ["ab", "cd", "ab-2", "ab-3", "ab-1"]


def test_one_of():
    assert RO.one_of([]) == "-" and RO.one_of(["x"]) == "x" and RO.one_of(["x", "y"]) == "several"


def ds(acc, rows):
    full = []
    for r in rows:
        full.append(dict(dict(truth="one", tier="gene", molecules=1.0, idtrack="-", hybrid="-", release_aware="-",
                              idtrack_names="-", idtrack_names_selfdated="-"), **r))
    return SP.Dataset(acc, full, 100)


def test_space_right_wrong_lost():
    a = ds("A", [dict(name="X", id="G1", gene="G1"), dict(name="Y", id="G2", gene="G2"),
                 dict(name="Z", id="G3", gene="G3")])
    b = ds("B", [dict(name="X", id="G1", gene="G1"), dict(name="Y", id="G4", gene="G4"),
                 dict(name="W", id="G3", gene="G3")])
    out = {r["route"]: r for r in SP.step([a, b], {}, {100: 0})}
    assert out["name"]["right"] == 1 and out["name"]["wrong"] == 1 and out["name"]["lost"] == 1
    assert out["id"]["right"] == 2 and out["id"]["wrong"] == 0 and out["id"]["lost"] == 0
    assert out["id"]["truth_shared"] == 2


def test_space_several_is_undecided():
    a = ds("A", [dict(name="X", id="G1", gene="G1")])
    b = ds("B", [dict(name="X", id="G1", truth="several", gene="G1;G9")])
    out = {r["route"]: r for r in SP.step([a, b], {}, {100: 0})}
    assert out["id"]["undecided"] == 1 and out["id"]["truth_shared"] == 0


def test_space_undecided_rows_do_not_undo_a_right_key():
    a = ds("A", [dict(name="X", id="G1", gene="G1", idtrack="G1")])
    b = ds("B", [dict(name="X", id="G1", gene="G1", idtrack="G1"),
                 dict(name="Q", id="G7", truth="none", gene="", idtrack="G1")])
    out = {r["route"]: r for r in SP.step([a, b], {}, {100: 0})}
    assert out["idtrack"]["right"] == 1 and out["idtrack"]["right_with_undecided_rows"] == 1
    assert out["idtrack"]["lost"] == 0


def test_missing_labels_are_empty():
    import pandas as pd
    assert DP.text(pd.Series(["T", None, float("nan"), "mono/\nDC"], dtype=object)) == ["T", "", "", "mono/ DC"]


def test_names_arm_keys_judged_as_genes():
    a = ds("A", [dict(name="X", id="G1", gene="G1", idtrack_names="G1"), dict(name="Y", id="G2", gene="G2",
                                                                              idtrack_names="G2")])
    b = ds("B", [dict(name="X", id="G1", gene="G1", idtrack_names="G1"), dict(name="Y2", id="G2", gene="G2",
                                                                              idtrack_names="G3")])
    out = {r["route"]: r for r in SP.step([a, b], {}, {100: 0})}
    assert out["idtrack_names"]["right"] == 1 and out["idtrack_names"]["lost"] == 1
    assert out["name"]["right"] == 1 and out["name"]["lost"] == 1


def test_a_tie_of_the_harmonizer_is_several_genes_in_either_version_s_word():
    """0.2.0's status `tie` and 0.1.3's `ambiguous` are both several genes; a converted row is its gene; any other
    status no key. Fails if 0.2.0's ties are read as no key."""
    assert SP.key_of(dict(status="converted", gene="G1")) == "G1"
    assert SP.key_of(dict(status="converted_no_final_id", gene="G1")) == "G1"
    assert SP.key_of(dict(status="tie", gene="")) == "several" == SP.key_of(dict(status="ambiguous", gene=""))
    assert SP.key_of(dict(status="unresolved", gene="")) == "-" == SP.key_of(dict(status="not_in_graph", gene=""))


def test_answers_folders():
    from idtrack_reproducibility.experiments.integration import answers as AN
    assert AN.answers_folder("ids", "ids", "0.1.3") == "idtrack_0.1.3"
    assert AN.answers_folder("names", "names", "0.1.3") == "idtrack_names_0.1.3"
    assert AN.answers_folder("names", "infer", "0.2.0") == "idtrack_names_selfdated_0.2.0"


def test_the_wrong_keys_are_in_the_order_of_their_keys():
    keys = [f"K{i}" for i in (5, 1, 9, 3, 7)]
    a = ds("A", [dict(name=k, id=f"A{k}", gene=f"A{k}") for k in keys])
    b = ds("B", [dict(name=k, id=f"B{k}", gene=f"B{k}") for k in keys])
    out = {r["route"]: r for r in SP.step([a, b], {}, {100: 0})}
    assert [w["key"] for w in out["name"]["_wrong_keys"]] == sorted(keys)


def test_a_table_refused_unread_names_the_error_s_class_and_a_relative_path(tmp_path, monkeypatch):
    from idtrack_reproducibility.experiments.integration import fetch as FE

    monkeypatch.setattr(L, "root", lambda: str(tmp_path))
    err = OSError(f"cannot read {tmp_path}/raw/GSE1/cells.tsv.gz: the disk said no at 10:31")
    assert FE.unread(err, str(tmp_path / "raw" / "GSE1" / "cells.tsv.gz")) == \
        "unread: OSError (raw/GSE1/cells.tsv.gz)"
    assert FE.unread(ValueError("x"), None) == "unread: ValueError (not fetched)"


def test_the_published_downstream_runs_hold_no_seconds_and_a_fixed_order(tmp_path):
    from idtrack_reproducibility.experiments.integration import downstream as DS

    cols = ["route", "held_out", "seed", "score", "seconds"]
    rows = [dict(route=r, held_out=h, seed=str(s), score="0.5", seconds=str(t))
            for t, (r, h, s) in enumerate([("id", "GSE2", 1), ("name", "GSE2", 0), ("name", "GSE1", 1),
                                           ("name", "GSE1", 0), ("idtrack", "GSE1", 0)])]
    DS.write_published(rows, str(tmp_path / "d.tsv"), cols[:-1], ["GSE1", "GSE2"])
    lines = (tmp_path / "d.tsv").read_text().splitlines()
    assert lines[0] == "route\theld_out\tseed\tscore"
    assert [tuple(x.split("\t")[:3]) for x in lines[1:]] == [("name", "GSE1", "0"), ("name", "GSE1", "1"),
                                                             ("name", "GSE2", "0"), ("idtrack", "GSE1", "0"),
                                                             ("id", "GSE2", "1")]


def test_the_downstream_log_drops_a_cut_last_line_and_its_run_is_made_again(tmp_path):
    import pytest

    from idtrack_reproducibility.experiments.integration import downstream as DS
    cols = ["route", "held_out", "seed", "score"]
    log = tmp_path / "downstream.tsv"
    said = []
    assert DS.resume_log(str(log), cols, said.append) == set() and log.read_text() == "route\theld_out\tseed\tscore\n"
    assert said == []  # a new log is its header, nothing said
    log.write_text("route\theld_out\tseed\tscore\nname\tGSE1\t0\t0.9\nname\tGSE1\t1\t0.")  # stopped while writing
    assert DS.resume_log(str(log), cols, said.append) == {("name", "GSE1", "0")}
    assert log.read_text() == "route\theld_out\tseed\tscore\nname\tGSE1\t0\t0.9\n" and "dropped (14 bytes)" in said[0]
    log.write_text("route\theld_o")  # stopped while writing the header
    assert DS.resume_log(str(log), cols, said.append) == set() and log.read_text().endswith("score\n")
    assert sorted(p.name for p in tmp_path.iterdir()) == ["downstream.tsv"]  # no temporary file left
    log.write_text("other\tcolumns\n")
    with pytest.raises(SystemExit, match="a log of other columns"):
        DS.resume_log(str(log), cols, said.append)


def test_a_forced_downstream_starts_its_log_again_and_one_not_forced_continues_it(data_root, monkeypatch):
    """The log of runs is continued by a rerun; forced (the spine forces a step its present code, arguments or inputs
    did not make), it is started again and every run is made anew."""
    import os

    from idtrack_reproducibility.experiments.integration import downstream as DS
    os.makedirs(L.derived("datasets", "GSE1"))
    with open(L.derived("datasets", "datasets.tsv"), "w") as fh:
        fh.write("series\nGSE1\n")
    with open(L.derived("datasets", "GSE1", "cells.tsv"), "w") as fh:
        fh.write("label\nT cell\n")
    made = []
    monkeypatch.setattr(DS, "space", lambda accs, route, label: ({}, ["g"]))
    monkeypatch.setattr(DS, "one_run", lambda mats, cls, held, seed, dd: made.append(seed) or dict(
        scored=1, right=1, score=1.0, variable=1, classes_train=1))
    seeds = L.design()["downstream"]["seeds"]
    DS.main(["--label", "9.9.9", "--routes", "name"])
    assert made == list(seeds)
    DS.main(["--label", "9.9.9", "--routes", "name"])
    assert made == list(seeds)  # continued: every run is in the log
    DS.main(["--label", "9.9.9", "--routes", "name", "--force"])
    assert made == list(seeds) * 2
    with open(os.path.join(L.root(), "scored_9.9.9", "downstream_runs.tsv")) as fh:
        assert len(fh.read().splitlines()) == 1 + len(seeds)


def test_a_series_verdict_is_read_again_only_where_the_present_code_gave_it(data_root, monkeypatch):
    """The fetch is a fetching step (never forced): a verdict it finds written is kept only where it holds the digest
    of the code that gives verdicts now; one of other code is given again from the stored files."""
    import json
    import os

    from idtrack_reproducibility.experiments.integration import fetch as FE

    class Trier:
        said = "refused"

        def try_series(self, acc, tables):
            return dict(series=acc, verdict=self.said)

    o = dict(series="GSE1", release="100", rank="1")
    os.makedirs(L.derived("accept"))
    trier = Trier()
    assert FE.verdict(trier, o, {"GSE1": {"metadata_tables": []}}, "a")["verdict"] == "refused"
    trier.said = "accepted"
    assert FE.verdict(trier, o, {"GSE1": {"metadata_tables": []}}, "a")["verdict"] == "refused"  # the same code
    assert FE.verdict(trier, o, {"GSE1": {"metadata_tables": []}}, "b")["verdict"] == "accepted"  # other code
    with open(FE.accept_path("GSE1")) as fh:
        assert json.load(fh) == dict(series="GSE1", verdict="accepted", release=100, rank=1, rule="b")
    assert len(FE.rule()) == 64 and FE.rule() == FE.rule()


def test_a_file_of_a_series_is_unread_on_geos_own_answer_and_any_other_failure_stops_the_fetch(tmp_path,
                                                                                                  monkeypatch):
    """A file of a series (an `.h5ad`, a cell table, a matrix's barcodes) that GEO answers it holds no such file for
    (404, 410) is recorded among those tried as unread, and the series goes on to its next file or is refused with that
    reason; a passing failure (a time-out, a 5xx, a 429) or a refused one (another status) is no reason of a series:
    the step stops, the request named."""
    import pytest

    from idtrack_reproducibility.experiments.integration import fetch as FE
    from idtrack_reproducibility.experiments.uc_models import store as US

    monkeypatch.setattr(L, "root", lambda: str(tmp_path))
    F = object.__new__(FE.Fetch)
    F.survey = type("Survey", (), {"has": staticmethod(lambda name: False)})()
    F.design = dict(max_file_gb=1)
    status = {}

    def fetch(url, path=None):
        raise US.FetchFailed(f"{url}: failed", status["now"])

    F.store = type("Store", (), {"fetch": staticmethod(fetch)})()
    cells = [dict(name="cells.tsv.gz", where="series", bytes=10, kind="table", url="https://example.org/cells")]
    h5ad = [dict(name="all.h5ad", where="series", bytes=10, kind="h5ad", url="https://example.org/h5ad")]
    for status["now"] in (404, 410):
        assert F.try_tables("GSE1", cells, {"cells.tsv.gz"}) == \
            (None, [dict(file="cells.tsv.gz", problem="unread: FetchFailed (not fetched)")])
        assert F.try_h5ad("GSE1", h5ad) == \
            (None, [dict(file="all.h5ad", path=None, problem="unread: FetchFailed (not fetched)")])
    for status["now"] in (None, 503, 429, 408, 403, 400):
        for call in (lambda: F.try_tables("GSE1", cells, {"cells.tsv.gz"}), lambda: F.try_h5ad("GSE1", h5ad)):
            with pytest.raises(SystemExit, match="GSE1: https://example.org/.*: failed; a (passing|refused) failure "
                                                 "is no reason of a series"):
                call()


def test_a_matrix_geo_holds_no_longer_leaves_its_place_unread_and_refuses_the_series_with_that_reason(tmp_path,
                                                                                                      monkeypatch):
    """A place whose barcodes GEO answers it holds no such file for is not read (its problem recorded); with no place
    left, the series is refused with the reason of its tables and places."""
    from idtrack_reproducibility.experiments.integration import fetch as FE
    from idtrack_reproducibility.experiments.uc_models import store as US

    monkeypatch.setattr(L, "root", lambda: str(tmp_path))
    table = tmp_path / "cells.tsv"
    table.write_text("x")
    F = object.__new__(FE.Fetch)
    F.design = dict(min_cells=1)

    def get(acc, f):
        if f["kind"] == "table":
            return str(table)
        raise US.FetchFailed(f"{f['url']}: HTTP 404", 404)

    F.get = get
    import pandas as pd

    monkeypatch.setattr(FE.DP, "read_table", lambda path: pd.DataFrame({"label": ["a", "b"]}))
    monkeypatch.setattr(FE.DP, "label_column", lambda cols, values, design: "label")
    monkeypatch.setattr(FE.DP, "cell_names", lambda df: (["c1", "c2"], "index"))
    monkeypatch.setattr(FE.DP, "text", lambda x: list(x))
    files = [dict(name="cells.tsv", where="series", bytes=10, kind="table", url="https://example.org/cells"),
             dict(name="GSM1_matrix.mtx.gz", where="GSM1", bytes=10, kind="mtx", url="https://example.org/m"),
             dict(name="GSM1_barcodes.tsv.gz", where="GSM1", bytes=10, kind="barcodes", url="https://example.org/b"),
             dict(name="GSM1_features.tsv.gz", where="GSM1", bytes=10, kind="list", url="https://example.org/f")]
    got, why = F.try_tables("GSE1", files, {"cells.tsv"})
    assert got is None and why["places"] == [dict(where="GSM1", matrix="GSM1_matrix.mtx.gz", joins=None,
                                                  problem="unread: FetchFailed (not fetched)")]
