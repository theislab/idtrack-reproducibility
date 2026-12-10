"""Experiment E03, truth by the committees' records: the readers, the classes, the periods and the scoring on small
invented cases (no data root needed)."""
import collections
import gzip
import hashlib

from idtrack_reproducibility.experiments.authority_record import bioc as B
from idtrack_reproducibility.experiments.authority_record import committees as K
from idtrack_reproducibility.experiments.authority_record import ensembl_ids as E
from idtrack_reproducibility.experiments.authority_record import fetch as F
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.authority_record import ncbi as N
from idtrack_reproducibility.experiments.authority_record import score as SC
from idtrack_reproducibility.experiments.authority_record import stats as ST
from idtrack_reproducibility.experiments.authority_record import symbols as SY
from idtrack_reproducibility.experiments.authority_record.tiers import TxRecord


def test_fold_is_the_plans_salted_hash():
    for unit in ("HGNC:5", "MGI:102487", "HGNC:31038"):
        h = int(hashlib.sha256(("idtrack-fold-2026-11-30:" + unit).encode()).hexdigest()[:8], 16)
        assert FO.fold(unit) == ("sealed" if h % 2 else "open")
    assert FO.fold_or_none("") == "none" and FO.fold_or_none("HGNC:5") == FO.fold("HGNC:5")


def test_hgnc_accession_with_or_without_prefix():
    assert K.hgnc_norm("20661") == "HGNC:20661"
    assert K.hgnc_norm("HGNC:5") == "HGNC:5"
    assert K.hgnc_norm("MGI:1") is None


def test_withdrawn_list_reads_merges(tmp_path):
    p = tmp_path / "withdrawn.txt"
    p.write_text("HGNC_ID\tSTATUS\tWITHDRAWN_SYMBOL\tMERGED_INTO_REPORT(S) (i.e HGNC_ID|SYMBOL|STATUS)\n"
                 "HGNC:1\tEntry Withdrawn\tA12M1\t\n"
                 "HGNC:6\tMerged/Split\tA1S9T\tHGNC:12469|UBA1|Approved\n"
                 "HGNC:7\tMerged/Split\tXX\tHGNC:1|A|Approved, HGNC:2|B|Approved\n")
    w = K.hgnc_withdrawn(str(p))
    assert w["HGNC:1"]["status"] == "Entry Withdrawn" and w["HGNC:1"]["merged_into"] == []
    assert w["HGNC:6"]["merged_into"] == [("HGNC:12469", "UBA1", "Approved")]
    assert [x[0] for x in w["HGNC:7"]["merged_into"]] == ["HGNC:1", "HGNC:2"]


def test_display_databases_of_the_committee():
    assert E.display_db("HGNC") == "HGNC"
    assert E.display_db("HGNC_curated_gene") == "HGNC"
    assert E.display_db("MGI_automatic_gene") == "MGI"
    assert E.display_db("Clone_based_vega_gene") is None


def test_classes_of_a_retired_id():
    c = E.classify
    assert c(True, "withdrawn", "", False, set(), False) == "committee_withdrawn"
    assert c(True, "merged", "", False, set(), False) == "committee_merged"
    assert c(True, "merged", "ENSG2", True, set(), False) == "ensembl_silent"  # merged into one record with a gene
    assert c(True, "approved", "", False, set(), False) == "committee_no_ensembl"
    assert c(True, "approved", "ENSG2", False, set(), False) == "committee_dead_id"
    assert c(True, "approved", "ENSG2", True, {"ENSG2"}, False) == "agree"
    assert c(True, "approved", "ENSG2", True, set(), True) == "ensembl_silent"
    assert c(True, "approved", "ENSG2", True, {"ENSG3"}, False) == "disagree"
    assert c(False, "approved", "ENSG1", True, {"ENSG1"}, False) == "alive_same"
    assert c(False, "approved", "ENSG9", True, {"ENSG1"}, False) == "alive_other"


def _snap(date, rows):
    return SY.Snap(date, {h: dict(symbol=s, status="Approved", prev_symbol=p, alias_symbol=[], ensembl_gene_id=g)
                          for h, (s, p, g) in rows.items()})


def test_periods_events_and_a_reassigned_symbol():
    s1 = _snap("2020-07-01", {"HGNC:1": ("OLD", [], "ENSG1"), "HGNC:2": ("B", [], "ENSG2")})
    s2 = _snap("2020-10-01", {"HGNC:1": ("NEW", ["OLD"], "ENSG1"), "HGNC:2": ("B", [], "ENSG2")})
    s3 = _snap("2021-01-01", {"HGNC:1": ("NEW", ["OLD"], "ENSG1"), "HGNC:3": ("OLD", [], "ENSG3")})
    per = SY.periods([s1, s2, s3])
    assert ("OLD", "HGNC:1", "2020-07-01", "2020-07-01", "2020-10-01") in per
    assert ("OLD", "HGNC:3", "2021-01-01", "2021-01-01", "") in per
    wd = {"2021-01-01": {"HGNC:2": dict(status="Entry Withdrawn", symbol="B", merged_into=[])}}
    ev = SY.events([s1, s2, s3], wd)
    kinds = collections.Counter(e[2] for e in ev)
    assert kinds["renamed"] == 1 and kinds["withdrawn"] == 1 and kinds["reassigned"] == 1 and kinds["new"] == 1
    assert s2.named("OLD") == ("previous", {"HGNC:1"})
    assert s3.named("OLD") == ("approved", {"HGNC:3"})
    assert s3.named("ZZZ") == ("not_named", set())


def test_release_at_a_date():
    rd = {98: "2019-09-01", 99: "2020-03-01", 100: "2020-04-01"}
    assert SY.release_at("2020-03-31", rd) == 99
    assert SY.release_at("2020-04-15", rd) == 100
    assert SY.release_at("2019-01-01", rd) is None


def test_ncbi_fates_follow_the_history():
    hist = [("10", "11", "A", "20100101"), ("11", "12", "A", "20120101"), ("20", None, "B", "20150101"),
            ("30", "31", "C", "20160101")]
    f = N.fates(hist, alive={"12", "99"})
    assert f["10"][:3] == ("replaced", "12", 2)
    assert f["20"][0] == "discontinued"
    assert f["30"][0] == "discontinued"  # replaced by an id that is not listed today
    assert f["99"][0] == "alive"


def test_bioc_dates_and_index():
    assert B.source_date("2007-Aug23") == "2007-08-23"
    assert B.source_date("2025-Sep3") == "2025-09-03"
    txt = "Package: org.Hs.eg.db\nVersion: 3.5.0\n\nPackage: other\nVersion: 1\n\nPackage: org.Mm.eg.db\nVersion: 3.5.0\n"
    assert F.bioc_versions(txt) == {"org.Hs.eg.db": "3.5.0", "org.Mm.eg.db": "3.5.0"}


def test_hgnc_archive_choice_fetches_each_content_once():
    objs = [dict(name="hgnc/archive/archive/quarterly/tsv/hgnc_complete_set_2021-01-01.txt", md5Hash="a", size="1"),
            dict(name="hgnc/archive/archive/monthly/tsv/hgnc_complete_set_2021-01-01.txt", md5Hash="a", size="1"),
            dict(name="hgnc/archive/archive/monthly/tsv/hgnc_complete_set_2021-02-01.tsv", md5Hash="b", size="1"),
            dict(name="hgnc/archive/archive/monthly/json/hgnc_complete_set_2021-02-01.json", md5Hash="c", size="1")]
    ch = F.choose_hgnc(objs)
    chosen = [o["name"] for o, c in ch if c]
    assert chosen == ["hgnc/archive/archive/quarterly/tsv/hgnc_complete_set_2021-01-01.txt",
                      "hgnc/archive/archive/monthly/tsv/hgnc_complete_set_2021-02-01.tsv"]


def test_hgnc_choice_never_writes_into_the_stored_file(tmp_path, monkeypatch):
    objs = [dict(name="hgnc/archive/archive/quarterly/tsv/hgnc_complete_set_2021-01-01.txt", md5Hash="a", size="1",
                 updated="2021-01-02")]
    monkeypatch.setattr(F.S, "raw_dir", lambda source: str(tmp_path / "raw" / source))
    monkeypatch.setattr(F, "listed", lambda: objs)
    (tmp_path / "raw" / "hgnc").mkdir(parents=True)
    kept = tmp_path / "elsewhere.tsv"
    kept.write_text("an older choice\n")
    path = tmp_path / "raw" / "hgnc" / "choice.tsv"
    path.symlink_to(kept)
    F.hgnc(polite=None, dry=True, log=lambda *a: None)
    assert kept.read_text() == "an older choice\n"  # the file the name pointed to is untouched
    assert not path.is_symlink()
    assert path.read_text().splitlines()[1].endswith("\t1")
    stored = path.read_text()
    kept.write_text(stored)
    path.unlink()
    path.symlink_to(kept)
    assert F.write_choice(str(path), F.choose_hgnc(objs)) is False  # the same table: nothing is written
    assert path.is_symlink() and kept.read_text() == stored


class _Tr:
    """A history of three sessions for the transcript tier (effective releases 2, 3, 4)."""
    org = "x"

    def sessions_between(self, a, b):
        return [s for s, e in ((1, 2), (2, 3), (3, 4)) if a < e <= b]


def test_transcript_tier_walks_products(tmp_path, monkeypatch):
    t = TxRecord.__new__(TxRecord)
    t.tr, t.T = _Tr(), 4
    t.succ = collections.defaultdict(lambda: collections.defaultdict(set))
    t.succ[1]["ENST1"] = {"ENST2"}
    t.succ[2]["ENST2"] = {"ENST2"}
    t.succ[3]["ENSP9"] = {None}
    t._tx = {1: {"ENSG_OLD": {"ENST1", "ENSP9"}}, 4: {"ENSG_NEW": {"ENST2"}}}
    t._gene_of_target = None
    genes, n = t.genes("ENSG_OLD", 1)
    assert genes == {"ENSG_NEW"} and n == 2
    assert t.genes("ENSG_NONE", 1) == (set(), 0)


def test_one_rule_scores_one_answer():
    o = SC.outcome
    assert o({"G1"}, "G1") == "right"
    assert o({"G1", "G2"}, "G1") == "tie_right"
    assert o({"G2"}, "G1") == "wrong"
    assert o(set(), "G1") == "lost"
    assert o(set(), "") == "unanswered"
    assert o({"G2"}, "") == "answered"
    assert SC.NAME_DATABASE.search("HGNC Symbol") and not SC.NAME_DATABASE.search("NCBI gene (formerly Entrezgene)")


def test_intervals():
    lo, hi = ST.wilson(50, 100)
    assert 0.40 < lo < 0.41 and 0.59 < hi < 0.60
    rows = [dict(c=i // 2, v=float(i % 2)) for i in range(200)]
    est, lo, hi = ST.cluster_boot(rows, lambda r: r["c"], lambda r: r["v"], B=200)
    assert est == 0.5 and lo == hi == 0.5  # every cluster holds one of each


def test_mgi_readers(tmp_path):
    p1 = tmp_path / "MRK_List1.rpt"
    head = ("MGI Accession ID\tChr\tcM Position\tgenome coordinate start\tgenome coordinate end\tstrand\tMarker Symbol\t"
            "Status\tMarker Name\tMarker Type\tFeature Type\tMarker Synonyms (pipe-separated)\t"
            "Current MGI Accession ID (if withdrawn)\tCurrent Marker Symbol (if withdrawn)\n")
    p1.write_text(head + "NULL\t3\tN/A\t\t\t\t0610005A07Rik\tW\twithdrawn, = Gstm7\tGene\t\t\tMGI:1915562\tGstm7\n"
                  "MGI:1\t1\t1\t1\t2\t+\tAbc\tO\tname\tGene\tprotein coding gene\tAbc1|Abc2\t\t\n")
    assert K.mgi_withdrawn(str(p1)) == {"0610005A07Rik": [("MGI:1915562", "Gstm7")]}
    m = K.mgi_markers(str(p1))
    assert m["MGI:1"]["symbol"] == "Abc" and m["MGI:1"]["synonyms"] == ["Abc1", "Abc2"]
    pe = tmp_path / "MRK_ENSEMBL.rpt"
    pe.write_text("MGI:1\tAbc\tname\t1.0\t1\tENSMUSG00000000001\tENSMUST1\n")
    assert K.mgi_ensembl(str(pe)) == {"MGI:1": "ENSMUSG00000000001"}


def test_ncbi_info_reads_crossreferences(tmp_path):
    p = tmp_path / "gene_info.gz"
    with gzip.open(p, "wt") as fh:
        fh.write("#tax_id\tGeneID\tSymbol\tLocusTag\tSynonyms\tdbXrefs\tchromosome\tmap_location\tdescription\t"
                 "type_of_gene\tSymbol_from_nomenclature_authority\n")
        fh.write("9606\t1\tA1BG\t-\tA1B\tMIM:138670|HGNC:HGNC:5|Ensembl:ENSG00000121410\t19\t19q\td\tprotein-coding\tA1BG\n")
    r = K.ncbi_info(str(p))["1"]
    assert r["ensembl"] == ["ENSG00000121410"] and r["committee"] == ["HGNC:5"]


def test_scores_on_three_halves_and_idtracks_held_out_rows_in_the_twins(tmp_path, monkeypatch):
    import csv
    units = [f"HGNC:{i}" for i in range(60)]
    sealed = [u for u in units if FO.fold(u) == "sealed"]
    n_open = len(units) - len(sealed)
    monkeypatch.setattr(FO, "seen", lambda e: frozenset(sealed[:2]) if e == "authority_record" else frozenset())
    monkeypatch.setattr(SC.S, "exp_dir", lambda: str(tmp_path))
    monkeypatch.setattr(SC.S, "results_dir", lambda: str(tmp_path / "results"))
    lines = [dict(qid=f"S:2021-01-01:G{i}", task="symbols", fold=FO.fold(u), unit=u, identifier=f"G{i}",
                  date="2021-01-01", date_source="hgnc_archive", stratum="changed", weight=1, truth=f"ENSG{i}",
                  truth_cls="approved") for i, u in enumerate(units)]
    SY.write_tsv(str(tmp_path / "lines" / "symbols_homo_sapiens.tsv.gz"), list(lines[0]), lines)
    routes = [dict(qid=ln["qid"], route=r, targets=ln["truth"] if r != "exact_symbol" else "")
              for ln in lines for r in ("exact_symbol", "updater", "release_aware")]
    SY.write_tsv(str(tmp_path / "routes" / "symbols_homo_sapiens.tsv.gz"), ["qid", "route", "targets"], routes)
    ans = [dict(qid=ln["qid"], route=r, targets=ln["truth"], idtrack_version="9.9.9", status="ok", bridges="",
                bridge_databases="") for ln in lines for r in ("idtrack_recorded", "idtrack_inferred")]
    SY.write_tsv(str(tmp_path / "answers.tsv.gz"), list(ans[0]), ans)
    SC.main(["--organism", "homo_sapiens", "--task", "symbols", "--answers", str(tmp_path / "answers.tsv.gz")])
    rd = lambda n: list(csv.DictReader(open(tmp_path / "results" / n), delimiter="\t"))  # noqa: E731
    pub, twin = rd("summary_symbols_homo_sapiens.tsv"), rd("summary_symbols_homo_sapiens_sealed.tsv")
    every = {(r["table"], r["route"], r["half"]): r for r in pub + twin if r["table"] == "all"}
    for route in ("idtrack_inferred", "updater"):
        assert every[("all", route, "open")]["judged_units"] == str(n_open)
        assert every[("all", route, "sealed")]["judged_units"] == str(len(sealed) - 2)
        assert every[("all", route, "both")]["left_out_seen"] == "2" and every[("all", route, "both")]["right"] == "1.0"
    assert {r["half"] for r in pub if r["route"].startswith("idtrack")} == {"open"}
    assert {r["half"] for r in pub if r["route"] == "updater"} == {"open", "sealed", "both"}
    assert {r["half"] for r in twin} == {"sealed", "both"} and all(r["route"].startswith("idtrack") for r in twin)
    assert {r["half"] for r in twin if r["table"] == "paired"} == {"sealed", "both"}
    page = (tmp_path / "results" / "score_symbols_homo_sapiens.md").read_text()
    assert "## The open half" in page and "## The sealed half" not in page and "Both halves" not in page
    hidden = (tmp_path / "results" / "score_symbols_homo_sapiens_sealed.md").read_text()
    assert "## The sealed half" in hidden and "## Both halves" in hidden
    with gzip.open(tmp_path / "scores" / "symbols_homo_sapiens.tsv.gz", "rt") as fh:
        per_line = list(csv.DictReader(fh, delimiter="\t"))
    assert {r["fold"] for r in per_line if r["route"].startswith("idtrack")} == {"open"}
    with gzip.open(tmp_path / "scores" / "symbols_homo_sapiens_sealed.tsv.gz", "rt") as fh:
        assert {r["fold"] for r in csv.DictReader(fh, delimiter="\t")} == {"sealed"}


def test_each_step_records_the_truths_files_it_read_in_a_declared_file_of_its_own(tmp_path, monkeypatch):
    # one appended file written by several steps is no step's output: each step writes its own, whole, and declares it
    import ast
    import os

    from idtrack_reproducibility.experiments.authority_record import steps as STP
    from idtrack_reproducibility.experiments.authority_record import store as S

    calls = {}
    for s in STP.STEPS:
        path = os.path.join(os.path.dirname(S.__file__), s.module.lstrip(".") + ".py")
        for n in ast.walk(ast.parse(open(path).read())):
            if isinstance(n, ast.Call) and getattr(n.func, "attr", "") == "record_inputs":
                assert len(n.args) == 2, s.name
                name = ast.unparse(n.args[1]).strip("f'\"").replace("{a.organism}", "{organism}")
                calls[s.name] = name
                assert f"tables/inputs_{name}.tsv" in s.writes, s.name
    assert set(calls) == {"symbols", "ncbi", "ensembl_ids"}
    (tmp_path / "x").write_text("x")
    monkeypatch.setattr(S, "tables_dir", lambda: str(tmp_path / "tables"))
    monkeypatch.setattr(S, "truth_file", lambda org, rel: str(tmp_path / rel))
    for _ in range(2):
        S.record_inputs([("homo_sapiens", "x")], "ncbi_homo_sapiens")
    lines = open(tmp_path / "tables" / "inputs_ncbi_homo_sapiens.tsv").read().splitlines()
    assert len(lines) == 2 and lines[1].split("\t")[:3] == ["homo_sapiens", "x", "1"]
    assert os.listdir(tmp_path / "tables") == ["inputs_ncbi_homo_sapiens.tsv"]


def test_the_named_cases_publish_the_open_half_alone_and_lay_the_held_out_cases_in_their_sealed_twin(tmp_path,
                                                                                                      monkeypatch):
    # the cases read IDTrack's answers: a case that names a unit of a held-out half lies whole in the twin
    import os

    from idtrack_reproducibility.experiments.authority_record import cases as CA
    from idtrack_reproducibility.experiments.authority_record import store as S
    from idtrack_reproducibility.experiments.authority_record import steps as STP

    def gz(name, cols, rows):
        with gzip.open(tmp_path / name, "wt") as fh:
            fh.write("\t".join(cols) + "\n" + "".join("\t".join(r) + "\n" for r in rows))

    halves = {"HGNC:1": "open", "HGNC:2": "sealed", "HGNC:3": "open", "NCBIGene:9": "sealed"}
    monkeypatch.setattr(FO, "fold", lambda u, salt=FO.SALT: halves.get(u, "open"))
    monkeypatch.setitem(CA.NAMED, "homo_sapiens", ["OPEN1", "SEAL2", "SEAL9"])
    for f in ("tables_dir", "exp_dir", "results_dir"):
        monkeypatch.setattr(S, f, lambda: str(tmp_path))
    gz("symbol_periods_homo_sapiens.tsv.gz", ["symbol", "strength", "committee_id", "valid_from", "valid_to",
                                              "ends_by", "status_today", "symbol_today", "ensembl_today"],
       [("OPEN1", "strong", "HGNC:1", "", "", "", "approved", "OPEN1", ""),
        ("SEAL2", "strong", "HGNC:2", "", "", "", "approved", "SEAL2", "")])
    gz("ncbi_symbols_homo_sapiens.tsv.gz", ["kind", "symbol", "ncbi_gene_id", "first_date", "last_date"],
       [("symbol", "SEAL9", "9", "2010", "2020"), ("symbol", "OPEN1", "1", "2010", "2020")])
    gz("ncbi_fate_homo_sapiens.tsv.gz", ["ncbi_gene_id", "committee_id_today"], [("1", "HGNC:1"), ("9", "")])
    cols = ["gene_id", "a_label", "d_label", "first_release", "last_release", "biotype_at_last", "retired", "a_id",
            "a_gene", "a_cls", "d_id", "d_gene", "d_cls", "record_tier", "record_walk", "record_tx_genes",
            "a_coexist", "a_coexist_named", "a_place", "fold", "reference_at_last", "assembly_at_last",
            "a_gene_first", "a_gene_biotype_target"]
    row = dict(zip(cols, [""] * len(cols)), retired="1", reference_at_last="1", biotype_at_last="protein_coding",
               a_cls="disagree", last_release="100", a_coexist="0", a_coexist_named="0")
    gz("ensembl_ids_homo_sapiens.tsv.gz", cols, [
        [dict(row, gene_id="ENSG1", a_label="OPEN1", a_id="HGNC:1", fold="open")[c] for c in cols],
        [dict(row, gene_id="ENSG3", a_label="OPEN3", a_id="HGNC:3", fold="open")[c] for c in cols],
        [dict(row, gene_id="ENSG2", a_label="SEAL2", a_id="HGNC:2", fold="sealed")[c] for c in cols]])
    os.makedirs(tmp_path / "answers")
    with gzip.open(tmp_path / "answers" / "retired_homo_sapiens_idtrack-t.tsv.gz", "wt") as fh:
        fh.write("qid\troute\ttargets\nR:ENSG1\tidtrack_inferred\tG1\nR:ENSG2\tidtrack_inferred\tG2\n")
    CA.main(["--organism", "homo_sapiens", "--label", "t"])
    pub = open(tmp_path / "cases_homo_sapiens.md").read()
    twin = open(tmp_path / "cases_homo_sapiens_sealed.md").read()
    for unit in ("HGNC:2", "ENSG2", "SEAL2", "SEAL9"):
        assert unit not in pub and unit in twin, unit
    assert "ENSG1" in pub and "idtrack_inferred: G1" in pub and "ENSG3" in pub and "idtrack_inferred: G2" in twin
    step = next(s for s in STP.STEPS if s.name == "cases")
    assert "results/cases_homo_sapiens_sealed.md" in step.writes and "results/cases_homo_sapiens_sealed.md" in STP.SEALED


def _rows(answers, log):
    """A stand-in of the store's `download`: each address answers its (status, error), the row as family G's client
    writes it; the addresses asked are logged."""
    def download(st, url, what, polite, **k):
        log.append(url)
        status, error = answers.get(url, (200, None))
        return dict(url=url, endpoint=what, http_status=status, error=error, bytes=0 if error else 1,
                    file=None if error and status is None else "f.txt")
    return download


def test_the_fetch_ends_on_a_file_a_step_reads_passes_an_absent_index_over_and_reports_a_record(tmp_path, monkeypatch,
                                                                                                capsys):
    """A file a step reads that cannot be had, whatever its class, ends the run naming it with its status, after the
    other requests were asked; a release's absent `PACKAGES` index is passed over and any other failure of one ends
    the run; a record's failure is reported with its class and ends nothing."""
    import pytest

    objs = [dict(name="hgnc/archive/archive/quarterly/tsv/hgnc_complete_set_2021-01-01.txt", md5Hash="a", size="1",
                 updated="2021-01-02"),
            dict(name="hgnc/archive/archive/README.txt", md5Hash="r", size="1", updated="2021-01-02"),
            dict(name="vgnc/tsv/pig/pig_vgnc_gene_set_All.tsv", md5Hash="v", size="1", updated="2021-01-02")]
    monkeypatch.setattr(F.S, "raw_dir", lambda source: str(tmp_path / "raw" / source))
    monkeypatch.setattr(F.S, "store", lambda source: type("St", (), dict(folder=str(tmp_path), tool=source))())
    monkeypatch.setattr(F, "listed", lambda: objs)
    monkeypatch.setattr(F, "BIOC_RELEASES", ["1.0", "1.1"])
    monkeypatch.setattr(F, "bioc_versions", lambda text: {"org.Hs.eg.db": "1"})
    (tmp_path / "f.txt").write_text("")
    hgnc_file, readme = (F.object_url(o["name"]) for o in objs[:2])
    index = {v: F.BIOC.format(v=v) + "PACKAGES" for v in ("1.0", "1.1")}
    log = []
    answers = {readme: (503, "HTTP 503"), F.MGI_INDEX: (None, "ConnectTimeout: no answer"),
               F.object_url(objs[2]["name"]): (403, "HTTP 403"), index["1.0"]: (404, "HTTP 404"),
               F.ZFIN[0]: (404, "HTTP 404")}
    monkeypatch.setattr(F.S, "download", _rows(answers, log))
    monkeypatch.setattr(F.S, "Polite", lambda: None)
    F.main(["hgnc", "vgnc", "mgi", "bioc"])  # three records failed, one absent index: nothing a step reads is lost
    out = capsys.readouterr().out.splitlines()
    assert sum("record not had" in x for x in out) == 3 and any("README.txt" in x and "(passing)" in x for x in out)
    assert any("pig_vgnc" in x and "(refused)" in x for x in out) and any(F.MGI_INDEX in x for x in out)
    answers.update({hgnc_file: (500, "HTTP 500"), index["1.1"]: (429, "HTTP 429")})
    log.clear()
    with pytest.raises(SystemExit, match="hgnc_complete_set_2021-01-01.txt .*HTTP 500; .*1.1/.*PACKAGES .*HTTP 429; "
                                         ".*ensembl_1_to_1.txt .*HTTP 404"):
        F.main(["hgnc", "bioc", "zfin"])
    assert F.ZFIN[1] in log  # asked after the failures before it
    answers.pop(hgnc_file)
    answers.pop(index["1.1"])
    with pytest.raises(SystemExit, match="ensembl_1_to_1.txt .*HTTP 404"):
        F.zfin(None)  # called alone, a step ends its own failures


def test_a_record_is_opened_by_no_step():
    """No module but the fetch names a store or an object declared a record: it fails the day a step reads one."""
    import os

    from idtrack_reproducibility.experiments import spine as SP
    root = os.path.join(SP.SRC, SP.PACKAGE)
    found = []
    for d, dirs, files in os.walk(root):
        dirs[:] = [x for x in dirs if x != "__pycache__"]
        for name in files:
            p = os.path.join(d, name)
            if not name.endswith(".py") or p == F.__file__.replace(".pyc", ".py"):
                continue
            text = open(p).read()
            if "authority_record" not in text and "store as S" not in text:
                continue
            found += [(os.path.relpath(p, root), r) for r in F.RECORDS
                      if f'store("{r}"' in text or f'stored("{r}"' in text or f'raw_dir("{r}"' in text
                      or os.path.basename(r) in text and "/" in r]
    assert found == []


# --- the held-out organism's Ensembl tables ---------------------------------------------------------------------


def _stored(path, table):
    """A table in IDTrack's stored format (`held_out.read_stored_table`): text columns as codes into a blob."""
    import json
    import os

    import h5py
    import numpy as np

    os.makedirs(os.path.dirname(path), exist_ok=True)
    with h5py.File(path, "w") as f:
        cols = list(table)
        tags = ["text" if isinstance(table[c][0], str) else "float64" for c in cols]
        f.attrs["columns"], f.attrs["tags"] = json.dumps(cols), json.dumps(tags)
        for i, c in enumerate(cols):
            if tags[i] == "text":
                vals = sorted(set(table[c]))
                blob = "".join(vals).encode()
                offs = np.cumsum([0] + [len(v.encode()) for v in vals])
                f[f"c{i}.blob"], f[f"c{i}.offsets"] = np.frombuffer(blob, np.uint8), offs
                f[f"c{i}.codes"] = np.array([vals.index(v) for v in table[c]])
            else:
                f[f"c{i}"] = np.array(table[c], dtype=float)


def _repository(folder, releases, organism="danio_rerio"):
    """A local repository of IDTrack with Ensembl's five tables of each release: one gene, ENSDARG1, displayed with
    the committee's record ZDB-1."""
    import os

    from idtrack_reproducibility.experiments.authority_record import held_out as HO
    tables = {HO.GENES: {"gene_id": [1], "stable_id": ["ENSDARG1"], "version": [1]},
              HO.GENE_PLACES: {"biotype": ["protein_coding"], "display_xref_id": [7], "gene_id": [1],
                               "seq_region_end": [9], "seq_region_id": [3], "seq_region_start": [1],
                               "seq_region_strand": [1]},
              HO.XREF: {"dbprimary_acc": ["ZDB-1"], "display_label": ["a"], "external_db_id": [5], "version": ["1"],
                        "xref_id": [7]},
              HO.DATABASES: {"db_display_name": ["ZFIN"], "db_name": ["ZFIN_ID"], "external_db_id": [5]},
              HO.REGIONS: {"coord_system_id": [1], "name": ["1"], "seq_region_id": [3]}}
    for r in releases:
        for (name, cols), table in tables.items():
            _stored(os.path.join(folder, "idtrack_tables", f"{organism}_assembly-11",
                                 f"ens{r}_mysql_{name}__cols={cols}.h5"), table)
    return str(folder)


def _held_out(tmp_path, monkeypatch, *args):
    import csv
    import gzip
    import os

    from idtrack_reproducibility.experiments.authority_record import held_out as HO
    monkeypatch.setattr(HO, "committee_files", lambda: ({"ZDB-1": "ENSDARG1"}, {}))
    monkeypatch.setattr(HO.S, "tables_dir", lambda: str(tmp_path / "out"))
    HO.main(["--organism", "danio_rerio", "--committee", "ZFIN_ID", "--snapshot", "116", *args])
    with gzip.open(os.path.join(tmp_path, "out", "ensembl_ids_danio_rerio.tsv.gz"), "rt") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_the_held_out_step_passes_the_configured_tables(tmp_path, monkeypatch):
    from idtrack_reproducibility import config as CFG
    from idtrack_reproducibility.experiments import spine as SP
    cfg = tmp_path / "idtrack-repro.toml"
    cfg.write_text(f'[data]\nroot = "{tmp_path / "data"}"\n[experiments]\nlabel = "9.9.9"\n'
                   f'tables_source = "tables"\n')
    monkeypatch.setenv("IDTRACK_REPRO_CONFIG", str(cfg))
    monkeypatch.delenv("IDTRACK_REPRO_TABLES_SOURCE", raising=False)
    CFG.reset()
    try:
        unit = SP.units(["authority_record"])["authority_record:held_out"]
        args = unit.step.args
        assert args[args.index("--tables") + 1] == "{tables_source}"
        assert SP.fill("{tables_source}", unit) == str(tmp_path / "tables")
        assert "Ensembl's tables (`tables_source`)" in SP.markdown(["authority_record"], with_experiment=False)
        cfg.write_text(f'[data]\nroot = "{tmp_path / "data"}"\n[experiments]\nlabel = "9.9.9"\n')
        CFG.reset()
        assert SP.fill("{tables_source}", unit) == ""  # not configured: the step reads the folder of the graph
    finally:
        CFG.reset()


def test_the_held_out_truth_reads_the_named_tables_or_those_beside_a_built_graph(tmp_path, monkeypatch):
    repo = _repository(tmp_path / "repo", range(114, 117))
    rows = _held_out(tmp_path, monkeypatch, "--tables", repo, "--graph", str(tmp_path / "released.npz"))
    assert [(r["gene_id"], r["first_release"], r["retired"], r["a_id"], r["a_status"]) for r in rows] == [
        ("ENSDARG1", "114", "0", "ZDB-1", "approved")]
    graph = tmp_path / "repo" / "graph_danio_rerio.npz"
    graph.write_text("")
    link = tmp_path / "graphs" / "graph_danio_rerio.npz"
    link.parent.mkdir()
    link.symlink_to(graph)
    assert _held_out(tmp_path, monkeypatch, "--graph", str(link)) == rows  # beside the graph's real path


def test_the_held_out_truth_stops_without_the_tables_or_with_a_release_missing(tmp_path, monkeypatch):
    import pytest

    released = tmp_path / "graphs" / "graph_danio_rerio.npz"  # a released graph: no tables beside it
    released.parent.mkdir()
    released.write_text("")
    with pytest.raises(SystemExit, match=r"danio_rerio: .*none is there.*tables_source.*idtrack build danio_rerio 116"):
        _held_out(tmp_path, monkeypatch, "--graph", str(released))
    for releases, lacks in ((range(110, 115), "but not 115, 116"), ((113, 114, 116), "but not 115")):
        repo = _repository(tmp_path / f"repo_{len(releases)}", releases)
        with pytest.raises(SystemExit, match=lacks):
            _held_out(tmp_path, monkeypatch, "--tables", repo)


def _symbol_scores(tmp_path, monkeypatch, n=80):
    """The task `symbols` scored on invented lines of both eras: the committee's file reads the first half of the
    lines of each era (right), IDTrack is right on three in four lines and wrong on the fourth, and the package refuses
    one line as an input error."""
    import csv
    units = [f"HGNC:{i}" for i in range(n)]
    monkeypatch.setattr(FO, "seen", lambda e: frozenset())
    monkeypatch.setattr(SC.S, "exp_dir", lambda: str(tmp_path))
    monkeypatch.setattr(SC.S, "results_dir", lambda: str(tmp_path / "results"))
    lines = [dict(qid=f"S:{i}", task="symbols", fold=FO.fold(u), unit=u, identifier=f"G{i}", date="2010-01-01",
                  date_source="hgnc_archive" if i % 2 else "ncbi_bioc", stratum="changed" if i % 5 else "unchanged",
                  weight=1, truth=f"ENSG{i}", truth_cls="approved") for i, u in enumerate(units)]
    SY.write_tsv(str(tmp_path / "lines" / "symbols_homo_sapiens.tsv.gz"), list(lines[0]), lines)
    routes = [dict(qid=ln["qid"], route=r, targets=ln["truth"] if r != "updater" or i < n // 2 else "")
              for i, ln in enumerate(lines) for r in ("exact_symbol", "updater", "release_aware")]
    SY.write_tsv(str(tmp_path / "routes" / "symbols_homo_sapiens.tsv.gz"), ["qid", "route", "targets"], routes)
    ans = [dict(qid=ln["qid"], route=r, targets=ln["truth"] if i % 4 else "ENSGX", idtrack_version="9.9.9",
                status="ok", bridges="", bridge_databases="", error="")
           for i, ln in enumerate(lines) for r in ("idtrack_recorded", "idtrack_inferred")]
    ans[2] |= dict(targets="", status="error", error="MissingValueError: `x` is empty")
    SY.write_tsv(str(tmp_path / "answers.tsv.gz"), list(ans[0]), ans)
    SC.main(["--organism", "homo_sapiens", "--task", "symbols", "--answers", str(tmp_path / "answers.tsv.gz")])
    rd = lambda n: list(csv.DictReader(open(tmp_path / "results" / n), delimiter="\t"))  # noqa: E731
    return lines, rd("summary_symbols_homo_sapiens.tsv") + rd("summary_symbols_homo_sapiens_sealed.tsv")


def test_the_symbols_the_committee_knows_and_the_names_of_one_database(tmp_path, monkeypatch):
    lines, rows = _symbol_scores(tmp_path, monkeypatch)
    by = {(r["table"], r["group"], r["route"], r["half"]): r for r in rows}
    changed = [i for i, ln in enumerate(lines) if ln["stratum"] == "changed"]
    knows = [i for i in changed if i < len(lines) // 2]
    one = [i for i in changed if i >= len(lines) // 2 and lines[i]["date_source"] == "ncbi_bioc"]
    k = by[("committee_knows", "all", "updater", "both")]
    assert (int(k["lines"]), float(k["right"])) == (len(knows), 1.0)
    ours = by[("committee_knows", "all", "idtrack_inferred", "both")]
    assert float(ours["right"]) == round(sum(1 for i in knows if i % 4) / len(knows), 6)
    assert float(ours["wrong_lo"]) <= float(ours["wrong"]) <= float(ours["wrong_hi"])
    eras = {g for t, g, r, h in by if t == "committee_knows" and r == "updater"}
    assert eras == {"all", "hgnc_archive", "ncbi_bioc"}
    p = by[("committee_knows_paired", "all", "idtrack_inferred", "both")]
    assert p["against"] == "updater" and float(p["difference"]) == round(float(ours["right"]) - 1.0, 6)
    assert float(p["difference_lo"]) <= float(p["difference"]) <= float(p["difference_hi"])
    o = by[("one_database", "all", "idtrack_inferred", "both")]
    assert int(o["lines"]) == len(one) and float(by[("one_database", "all", "updater", "both")]["right"]) == 0
    # the rows of IDTrack's held-out halves lie in the twin alone
    pub = (tmp_path / "results" / "summary_symbols_homo_sapiens.tsv").read_text().splitlines()
    assert not [x for x in pub if "\tidtrack_inferred\t" in x and ("\tsealed\t" in x or "\tboth\t" in x)]
    hidden = (tmp_path / "results" / "score_symbols_homo_sapiens_sealed.md").read_text()
    page = (tmp_path / "results" / "score_symbols_homo_sapiens.md").read_text()
    half = FO.fold(f"HGNC:{1}")  # the refused line's unit
    assert "refused 1 lines as an input error (`MissingValueError`)" in (page if half == "open" else hidden)


def test_an_answer_keeps_the_type_of_the_error_that_refused_it():
    from idtrack_reproducibility.experiments.authority_record import answers as AN

    import dataclasses

    @dataclasses.dataclass
    class ErrorInfo:  # the fields of the package's record of an error that stopped a line
        type: str
        message: str
        input_error: bool

    class Refused:
        error = ErrorInfo("MissingValueError", "`identifier`='NA' stands for a missing value", True)

    class Raised:
        error = ValueError("`x` is empty: ''")

    row = AN.row_of("q", "idtrack_inferred", "0.2.0", Refused())
    assert row["status"] == "error"
    assert row["error"] == "MissingValueError: `identifier`='NA' stands for a missing value"
    assert SC.refusal({"status": "error", "error": row["error"]}) == "MissingValueError"
    raised = AN.row_of("q", "idtrack_inferred", "0.1.3", Raised())
    assert raised["error"] == "ValueError: `x` is empty: ''" and SC.refusal(raised) == "ValueError"
    assert SC.refusal({"status": "ok", "error": ""}) == ""
