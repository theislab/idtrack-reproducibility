"""The practice experiment: its store's hosts, the frame's query and order, the reading packets, the check of a
reading, and the joins of an article's inputs, on invented inputs (no network, no IDTrack)."""
import json
import os

import pytest

from idtrack_reproducibility.experiments.practice import agreement as AG
from idtrack_reproducibility.experiments.practice import codes as C
from idtrack_reproducibility.experiments.practice import frame as FR
from idtrack_reproducibility.experiments.practice import fulltext as FT
from idtrack_reproducibility.experiments.practice import joins as J
from idtrack_reproducibility.experiments.practice import sharper as SH
from idtrack_reproducibility.experiments.practice import store as S
from idtrack_reproducibility.experiments.practice import summary as SM
from idtrack_reproducibility.families.g import client as K


class Resp:
    def __init__(self, status, content, headers=None):
        self.status_code, self.content, self.headers = status, content, headers or {}


class Sess:
    def __init__(self, answers):
        self.answers, self.calls = answers, []

    def request(self, method, url, **kw):
        self.calls.append((url, kw.get("params")))
        return self.answers[url]


def fetcher_with(tmp_path, answers):
    sess = Sess(answers)
    client = K.Client(session_factory=lambda: sess, sleep=lambda s: None, hosts=S.HOSTS, group_of=S.group_of)
    return S.Fetcher(store=S.Store(str(tmp_path / "raw")), client=client), sess


# ---------------------------------------------------------------------------------------------------------- store

def test_hosts_are_only_those_named():
    assert S.group_of(S.EPMC + "search") == "epmc"
    assert S.group_of("https://ftp.ncbi.nlm.nih.gov/geo/series/") == "ncbi_ftp"
    assert S.group_of("https://github.com/a/b") == "code"
    with pytest.raises(ValueError):
        S.group_of("https://www.ebi.ac.uk/ena/browser/api/")
    with pytest.raises(ValueError):
        S.group_of("https://example.org/x")


def test_a_full_text_is_stored_once_under_its_pmcid(tmp_path):
    url = S.EPMC + "PMC1/fullTextXML"
    f, sess = fetcher_with(tmp_path, {url: Resp(200, b"<article/>", {"Content-Length": "10"})})
    f.fulltext("PMC1")
    f.fulltext("PMC1")
    assert len(sess.calls) == 1
    assert (tmp_path / "raw" / "epmc" / "fulltext" / "PMC1.xml").read_bytes() == b"<article/>"


def test_a_failed_full_text_is_kept_under_its_own_name_and_asked_again(tmp_path):
    url = S.EPMC + "PMC2/fullTextXML"
    f, sess = fetcher_with(tmp_path, {url: Resp(404, b"not found")})
    r = f.fulltext("PMC2")
    assert r["http_status"] == 404 and not (tmp_path / "raw" / "epmc" / "fulltext" / "PMC2.xml").exists()
    assert any(p.name.startswith("PMC2.xml.failed-") for p in (tmp_path / "raw" / "epmc" / "fulltext").iterdir())


# ---------------------------------------------------------------------------------------------------------- frame

def test_the_query_holds_every_part_and_the_years():
    q = FR.frame_query()
    for part in ('TITLE_ABS:"single-cell"', 'METHODS:"publicly available"', "METHODS:integration",
                 "OPEN_ACCESS:y", 'PUB_TYPE:"research-article"', "NOT SRC:PPR", "PUB_YEAR:[2019 TO 2026]"):
        assert part in q
    assert FR.frame_query(2021).endswith("PUB_YEAR:2021")


def test_the_order_is_seeded_and_per_year():
    rows = [dict(pmcid=f"PMC{i}", year=2019 + i % 2) for i in range(40)]
    a, b = FR.order(rows, 2019), FR.order(list(reversed(rows)), 2019)
    assert a == b and sorted(a) == sorted(r["pmcid"] for r in rows if r["year"] == 2019)
    assert FR.order(rows, 2019, seed=1) != a


def test_the_frame_is_paged_by_the_cursor_until_an_empty_page(tmp_path):
    def page(results, nxt):
        return Resp(200, json.dumps(dict(hitCount=3, nextCursorMark=nxt, resultList=dict(result=results))).encode())

    url = S.EPMC + "search"
    pages = iter([page([dict(pmcid="PMC1", pubYear="2020"), dict(pmcid="PMC2", pubYear="2020")], "c1"),
                  page([dict(pmcid="PMC3", pubYear="2020")], "c2"), page([], "c2")])

    class PagedSess(Sess):
        def request(self, method, url, **kw):
            self.calls.append((url, kw.get("params")))
            return next(pages)

    sess = PagedSess({})
    client = K.Client(session_factory=lambda: sess, sleep=lambda s: None, hosts=S.HOSTS, group_of=S.group_of)
    f = S.Fetcher(store=S.Store(str(tmp_path / "raw")), client=client)
    rows = FR.enumerate_frame(f, "2026-01-01", 2020, log=lambda *a: None)
    assert [r["pmcid"] for r in rows] == ["PMC1", "PMC2", "PMC3"]
    assert [c[1]["cursorMark"] for c in sess.calls] == ["*", "c1", "c2"] and url == sess.calls[0][0]


# ---------------------------------------------------------------------------------------------------------- packets

XML = b"""<article xmlns:xlink="http://www.w3.org/1999/xlink"><front><article-meta><title-group>
<article-title>An atlas</article-title></title-group><abstract><p>We integrate.</p></abstract></article-meta></front>
<body><sec><title>Introduction</title><p>Cells are many. Genes were matched by symbol here.</p></sec>
<sec><title>Methods</title><sec><title>Data</title><p>We downloaded GSE123456 and E-MTAB-1234.</p></sec></sec></body>
<back><sec><title>Data availability</title><p>Code at <ext-link xlink:href="https://github.com/a/b">github</ext-link>.</p>
</sec></back></article>"""


def test_a_packet_holds_methods_availability_marked_sentences_and_what_it_found():
    art = FT.parse(XML)
    text, row = FT.packet("PMC9", dict(journal="J", year=2020, doi="x"), art)
    assert "## [methods] Methods / Data" in text and "## [availability] (back) / Data availability" in text
    assert "Genes were matched by symbol here." in text and "Cells are many." not in text
    assert row["accessions"] == ["E-MTAB-1234", "GSE123456"] and row["code"] == ["https://github.com/a/b"]


# ---------------------------------------------------------------------------------------------------------- codes

def good_reading(**kw):
    r = dict(pmcid="PMC1", reader="r1", codebook_sha256="x", read_at="t", minutes=5, eligibility="public_only",
             eligibility_quote="q", organisms=["human"], cross_species="no", n_datasets=2,
             datasets=[dict(accession="GSE1", own="no", **{"from": "processed_deposit"})], match=["symbol"],
             match_quote="q", match_implied="not_stated", match_confidence="high", code_link="none",
             code_match="not_read", release_stated="none", releases=[], release_quote="", unshared="intersection",
             unshared_quote="q", updater=[], loss_reported="none", cannot_tell=[])
    r.update(kw)
    return r


def test_a_good_reading_has_no_fault():
    assert C.faults(good_reading()) == []


def test_codes_outside_the_codebook_and_unwritten_other_are_faults():
    assert any("not a code" in f for f in C.faults(good_reading(match=["by_name"])))
    assert any("written out" in f for f in C.faults(good_reading(unshared="other")))
    assert C.faults(good_reading(unshared="other: imputed")) == []
    assert any("without match_quote" in f for f in C.faults(good_reading(match_quote="")))


def test_a_reading_not_eligible_needs_only_its_eligibility():
    r = dict(pmcid="PMC2", reader="r1", codebook_sha256="x", read_at="t", minutes=2, eligibility="one_dataset",
             eligibility_quote="q")
    assert C.faults(r) == []


def test_the_codebook_and_its_codes_agree():
    codes = C.load_codes()
    with open(C.CODEBOOK) as fh:
        book = fh.read()
    for item, (_kind, allowed) in codes.items():
        for c in allowed:
            assert any(f in book for f in (f"`{c}`", f"`{item}: {c}`", f"`{item}: {'|'.join(allowed)}`")), (item, c)


# ---------------------------------------------------------------------------------------------------------- joins

def lst(pairs):
    return [dict(id=i, symbol=s) for i, s in pairs]


def test_a_symbol_join_loses_what_one_list_lacks_and_swaps_a_symbol_on_two_genes():
    a = lst([("ENSG1", "A"), ("ENSG2", "B"), ("ENSG3", "C")])
    b = lst([("ENSG1", "A"), ("ENSG9", "B"), ("ENSG4", "D")])
    out = J.join([a, b], key="symbol", same_gene=lambda x, y: False)
    assert out["joined"] == 2 and out["lost_per_list"] == [1, 1]
    assert out["swapped"] == 1 and out["swapped_examples"] == [("B", ["ENSG2", "ENSG9"])]


def test_a_symbol_on_two_ids_of_one_gene_is_not_a_swap():
    a, b = lst([("ENSG2", "B")]), lst([("ENSG9", "B")])
    out = J.join([a, b], key="symbol", same_gene=lambda x, y: True)
    assert out["swapped"] == 0 and out["same_gene_other_id"] == 1


def test_an_id_join_loses_but_never_swaps():
    a = lst([("ENSG1", "A"), ("ENSG2", "B")])
    b = lst([("ENSG1", "Z"), ("ENSG3", "B")])
    out = J.join([a, b], key="id", same_gene=lambda x, y: False)
    assert out["joined"] == 1 and out["lost_per_list"] == [1, 1] and out["swapped"] == 0
    assert out["renamed_in_join"] == 1


# ---------------------------------------------------------------------------------------------------------- summary

def test_wilson_interval_holds_the_share():
    lo, hi = SM.wilson(3, 10)
    assert lo < 0.3 < hi and 0 <= lo and hi <= 1
    assert SM.wilson(0, 0) == (None, None)


def test_a_loss_is_told_apart_by_the_other_lists_release():
    a = lst([("ENSG1", "A"), ("ENSG2", "OLD"), ("ENSG3", "C")])
    b = lst([("ENSG1", "A"), ("ENSG2", "NEW")])
    names = {1: {"A", "NEW", "C"}}  # list 1's release names C (filtered from the list) but not OLD (renamed)
    out = J.join([a, b], key="symbol", same_gene=lambda x, y: False, in_release=lambda k, j: k in names.get(j, set()))
    assert out["lost_why_per_list"][0] == {"absent_from_release": 1, "in_release_not_in_list": 1}


def test_a_swap_on_a_symbol_written_twice_is_counted_apart():
    a = lst([("ENSG1", "A"), ("ENSG5", "A")])
    b = lst([("ENSG5", "A")])
    out = J.join([a, b], key="symbol", same_gene=lambda x, y: False)
    assert out["swapped"] == 1 and out["swapped_duplicate_key"] == 1 and out["duplicate_keys"] == [1, 0]


def test_a_tables_genes_are_read_from_rows_or_from_the_header():
    import gzip as gz
    from idtrack_reproducibility.experiments.practice import inputs as I
    rows = gz.compress(b"gene\tc1\tc2\nTP53\t1\t0\nGAPDH\t0\t3\n")
    assert I.first_columns(rows).decode().split("\n")[1:3] == ["TP53", "GAPDH"]
    cols = b"cell,TP53,GAPDH\nAAACCTGAGAAACCAT-1,1,0\nAAACCTGAGAAACCGC-1,0,2\n"
    assert I.first_columns(cols).decode().split("\n")[1:3] == ["TP53", "GAPDH"]


def test_a_years_sample_stops_at_its_fifth_eligible_article():
    rs = [dict(pmcid=f"P{i}", eligibility="public_only" if i % 2 else "one_dataset") for i in range(14)]
    pos = {r["pmcid"]: (2020, i) for i, r in enumerate(rs)}
    keep, beyond = SM.sample_of(rs, pos, 5)
    assert [r["pmcid"] for r in keep] == [f"P{i}" for i in range(10)]
    assert [r["pmcid"] for r in beyond] == ["P10", "P11", "P12", "P13"]


def test_the_examples_rule_takes_the_first_in_the_order_of_reading():
    a = good_reading(pmcid="PA", match=["recount"], release_stated="all_inputs", match_quote="first")
    b = good_reading(pmcid="PB", match=["recount"], release_stated="all_inputs", match_quote="second")
    ex = SM.examples([b, a], {"PA": (2019, 3), "PB": (2020, 0)})
    assert ex[0]["pmcid"] == "PA" and ex[0]["quote"] == "first"


def test_the_package_readings_pass_the_codebook():
    for path in (S.READINGS, S.READINGS_V1, AG.SECOND):
        with open(path) as fh:
            for line in fh:
                r = json.loads(line)
                assert C.faults(r) == [], (r["pmcid"], C.faults(r))


# ---------------------------------------------------------------------------------------------------------- agreement

def test_kappa_is_one_for_identical_codes_and_zero_at_chance():
    assert AG.kappa([("a", "a"), ("b", "b"), ("a", "a")]) == 1
    assert AG.kappa([("a", "a"), ("a", "b"), ("b", "a"), ("b", "b")]) == 0
    assert AG.kappa([("a", "a"), ("a", "a")]) is None  # one code only: chance agreement is total
    d = AG.agreement([("a", "a"), ("b", "b"), ("a", "b"), ("b", "b")], boot=200)
    assert d["agree"]["k"] == 3 and d["kappa"] == 0.5 and d["kappa_lo"] <= 0.5 <= d["kappa_hi"]


def test_the_rule_where_it_can_be_told_reads_the_code_then_the_tools_default():
    r = good_reading(match=["not_stated"], code_match="symbol", match_implied="gene_id")
    assert AG.told(r) == ("symbol",)
    assert AG.told(good_reading(match=["not_stated"], match_implied="gene_id")) == ("gene_id",)
    assert AG.told(good_reading(match=["recount", "not_stated"], code_match="not_read")) == ("not_stated", "recount")


def test_disagreements_are_eligibility_over_all_and_items_over_the_eligible_of_both():
    a = {"P1": good_reading(pmcid="P1"), "P2": good_reading(pmcid="P2", eligibility="one_dataset")}
    b = {"P1": good_reading(pmcid="P1", release_stated="assembly_only"),
         "P2": good_reading(pmcid="P2", eligibility="no_join")}
    assert AG.disagreements(a, b, ["P1"]) == [("P2", "eligibility"), ("P1", "release_stated")]


def test_the_reading_after_the_third_takes_the_decision_or_the_agreed_code():
    a = {"P1": good_reading(pmcid="P1"), "P2": good_reading(pmcid="P2", eligibility="one_dataset"),
         "P3": good_reading(pmcid="P3", eligibility="no_join")}
    b = {"P1": good_reading(pmcid="P1", release_stated="assembly_only", unshared="not_stated"),
         "P2": good_reading(pmcid="P2", match=["recount"]),
         "P3": good_reading(pmcid="P3", eligibility="one_dataset")}
    third = {("P1", "release_stated"): dict(decision="r2"), ("P1", "unshared"): dict(decision="r1"),
             ("P2", "eligibility"): dict(decision="r2"),
             ("P3", "eligibility"): dict(decision="neither", value="not_single_cell_rna")}
    after = AG.decided(a, b, third)
    assert after["P1"]["release_stated"] == "assembly_only" and after["P1"]["unshared"] == "intersection"
    assert after["P2"]["match"] == ["recount"]  # eligible by the second reader only: its codes
    assert after["P3"] == dict(pmcid="P3", eligibility="not_single_cell_rna")
    with pytest.raises(ValueError):
        AG.decided(a, b, {})


def test_the_headline_counts_eligible_articles_of_the_sample_only():
    rs = {"P1": good_reading(pmcid="P1", match=["not_stated"], release_stated="none"),
          "P2": good_reading(pmcid="P2", match=["recount"], release_stated="all_inputs", loss_reported="count"),
          "P3": good_reading(pmcid="P3", eligibility="one_dataset"),
          "P4": good_reading(pmcid="P4", match=["not_stated"])}
    h = AG.headline(rs, ["P1", "P2", "P3"])
    assert h["eligible"] == 2 and h["not_stated"]["k"] == 1 and h["release_every_input"]["k"] == 1
    assert h["release_every_input_human_mouse"]["n"] == 2 and h["loss_with_a_number"]["k"] == 1
    assert h["symbol_where_told"] == SM.share(0, 1)


def test_the_package_third_reading_decides_exactly_the_disagreements():
    first = {r["pmcid"]: r for r in map(json.loads, open(S.READINGS))}
    second = {r["pmcid"]: r for r in map(json.loads, open(AG.SECOND))}
    third = {(r["pmcid"], r["item"]): r for r in map(json.loads, open(AG.THIRD))}
    both = [p for p in first if AG.eligible(first[p]) and AG.eligible(second[p])]
    assert set(AG.disagreements(first, second, both)) == set(third)
    for d in third.values():
        assert d["decision"] in ("r1", "r2", "neither") and d["sure"] in ("high", "medium", "low")
        assert d["codebook_decides"] in ("yes", "no") and d["why"]
        assert d["codebook_decides"] == "yes" or d.get("amend")
    AG.decided(first, second, third)


# ---------------------------------------------------------------------------------------------------------- sharper

def test_the_sharper_frame_reads_tools_in_methods_and_accessions_anywhere():
    xml = (b"<article><front><article-meta><title-group><article-title>T</article-title></title-group></article-meta>"
           b"</front><body><sec><title>Methods</title><p>Datasets were integrated with Harmony.</p></sec>"
           b"<sec><title>Results</title><p>See GSE123456.</p></sec></body></article>")
    assert SH.conditions(xml) == (True, True, True)
    xml2 = xml.replace(b"Harmony", b"care").replace(b"GSE123456", b"E-MTAB-1234")
    assert SH.conditions(xml2) == (False, False, True)
    rows = [dict(pmcid="A", eligible=True, not_stated=True, tool=True, geo=True),
            dict(pmcid="B", eligible=True, not_stated=False, tool=False, geo=True),
            dict(pmcid="C", eligible=False, not_stated=False, tool=False, geo=True)]
    m = SH.measure(rows, ("tool",))
    assert m["kept"] == 1 and m["eligible_kept"]["k"] == 1 and m["others_dropped"]["k"] == 1
    assert m["dropped_eligible"] == ["B"] and m["precision"]["share"] == 1
    c = SH.cost(0.5, 4, 2)
    assert c["100"]["articles"] == 200 and c["100"]["hours_per_reader_at_pilot_pace"] == round((400 + 200) / 60, 1)


def test_the_numbers_that_rest_on_idtracks_dating_lie_in_the_instrument_file_alone(tmp_path, monkeypatch):
    """`headline.tsv` rests on the readings and the lists alone: another dating of the inputs (a list dated at no
    release, a join, a swap) changes `headline_dated.tsv` and never a byte of it."""
    from idtrack_reproducibility.experiments.practice import report as RP
    from idtrack_reproducibility.experiments.practice import steps as ST
    from idtrack_reproducibility.experiments.survey import frame as SF

    monkeypatch.setattr(S, "records_root", lambda: str(tmp_path))
    one = SM.share(1, 3)
    summary = dict(reading=dict(read_beyond_the_cut=[], precision=one, eligible=3),
                   frame_v1=dict(precision=one),
                   items=dict(matching_rule_stated=one, match={}, release_stated={}, release_human_mouse={},
                              states_a_release_for_any_input=one, unshared={}, loss_reported={}, updater={}))
    (tmp_path / "summary_r1.json").write_text(json.dumps(summary))
    base = dict(gse=["GSE1", "GSE2"], with_list=["GSE1", "GSE2"], fold="open", organism="homo_sapiens",
                joined_series=["GSE1", "GSE2"], releases=[], distance=0, lists_without_ids=0, match=["symbol"])
    datings = {"a": [dict(base, pmcid="P1", not_joined="a list whose identifiers IDTrack dates at no release")],
               "b": [dict(base, pmcid="P1", by_symbol=dict(swapped=2, joined=10))]}
    out = {}
    for name, joins in datings.items():
        SF.write_jsonl(str(tmp_path / name / "joins.jsonl"), joins)
        assert RP.main(["--label", name]) == 0
        out[name] = [(tmp_path / name / f).read_text() for f in ("headline.tsv", "headline_dated.tsv")]
    assert out["a"][0] == out["b"][0] and out["a"][1] != out["b"][1]
    assert "joined" not in out["a"][0] and "dated at no release" in out["a"][1]
    assert set(ST.INSTRUMENT) <= set(ST.PUBLISH) and "records/{label}/headline.tsv" not in ST.INSTRUMENT


def test_the_inputs_fetch_declares_the_bundle_members_it_writes(tmp_path, monkeypatch):
    """A list taken out of a bundle's stored byte ranges is written beside the records at each run: the step declares
    it among its outputs, under no fetched file's name (not in the store, `raw/`)."""
    import fnmatch

    from idtrack_reproducibility.experiments.practice import inputs as IN
    from idtrack_reproducibility.experiments.practice import steps as PS

    monkeypatch.setattr(IN.S, "area", lambda: str(tmp_path))
    rel = os.path.relpath(IN.member_path("GSE1"), str(tmp_path))
    step = next(s for s in PS.STEPS if s.name == "inputs_fetch")
    assert any(fnmatch.fnmatch(rel, w) for w in step.writes), (rel, step.writes)
    assert not rel.startswith("raw/")
