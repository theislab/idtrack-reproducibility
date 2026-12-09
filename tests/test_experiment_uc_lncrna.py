"""The lncRNA literature experiment on small invented cases (no data needed)."""
import datetime
import xml.etree.ElementTree as ET

import numpy as np
import pytest

from idtrack_reproducibility.experiments import fold as F
from idtrack_reproducibility.experiments.uc_lncrna import fulltext as FT
from idtrack_reproducibility.experiments.uc_lncrna import names as N
from idtrack_reproducibility.experiments.uc_lncrna import papers as PA
from idtrack_reproducibility.experiments.uc_lncrna import primers as PR
from idtrack_reproducibility.experiments.uc_lncrna import routes as R
from idtrack_reproducibility.experiments.uc_lncrna import score as SC
from idtrack_reproducibility.experiments.uc_lncrna import signatures as SG
from idtrack_reproducibility.experiments.uc_lncrna import survival as SU
from idtrack_reproducibility.experiments.uc_lncrna import truth as T


def test_fold_is_the_salted_hash():
    import hashlib
    for u in ("PMID:24651478", "PMID:1", "PMID:35154072"):
        h = int(hashlib.sha256(("idtrack-fold-2026-11-30:" + u).encode()).hexdigest()[:8], 16)
        assert F.fold_or_none(u) == ("sealed" if h % 2 else "open")
    assert F.fold_or_none("") == "none"


def test_names_in_reads_clone_and_accession_names_only_whole():
    got = PA.names_in("RP11–445H22.4 and AC092718.4, not RP11-445H22 nor xAC092718.4 nor U62317.1x; Z12345.1 too")
    assert got == {"RP11-445H22.4": "clone", "AC092718.4": "accession", "Z12345.1": "accession"}


def test_primer_pairs_from_text_and_table():
    text = ("FER1L4 primers: forward 5′-CCGTGTTGAGGTGCTGTTC-3′ and reverse 5′-GGCAAGTCCACTGTCAGATG-3′. "
            "RP11-79H23.3: reverse 5'-TAGCACCATTTGAAATCGGTTA-3', forward 5'-TTGGATCCCTAAGTAACTGA-3'.")
    pairs = FT.primers_in_text(FT.PA.DASH.sub("-", text))
    assert ("FER1L4", "CCGTGTTGAGGTGCTGTTC", "GGCAAGTCCACTGTCAGATG") in pairs
    assert ("RP11-79H23.3", "TTGGATCCCTAAGTAACTGA", "TAGCACCATTTGAAATCGGTTA") in pairs
    tw = ET.fromstring("<table-wrap><table><tr><th>Gene</th><th>Forward</th><th>Reverse</th></tr>"
                       "<tr><td>AC104964.4</td><td>ACGTTGCAGGCTTACCATGA</td><td>TTGACCGGTAACGTGCATCA</td></tr>"
                       "<tr><td>GAPDH</td><td>F: GAGTCAACGGATTTGGTCGT</td><td></td></tr>"
                       "<tr><td></td><td>R: GACAAGCTTCCCGTTCTCAG</td><td></td></tr></table></table-wrap>")
    got = FT.primers_in_table(tw)
    assert ("AC104964.4", "ACGTTGCAGGCTTACCATGA", "TTGACCGGTAACGTGCATCA") in got
    assert ("GAPDH", "GAGTCAACGGATTTGGTCGT", "GACAAGCTTCCCGTTCTCAG") in got


def test_coefficients_from_a_formula_and_a_table():
    text = ("The risk score = (0.0717 × Expression LINC01843) + (−0.2992 × Expression AC026355.1) "
            "+ (0.3744 × MIR193BHG).")
    got = dict(FT.coefficients_in_text(text))
    assert got == {"LINC01843": 0.0717, "AC026355.1": -0.2992, "MIR193BHG": 0.3744}
    tw = ET.fromstring("<table-wrap><table><tr><th>lncRNA</th><th>Coef</th><th>HR</th><th>P</th></tr>"
                       "<tr><td>AC009166.1</td><td>-0.53</td><td>0.6</td><td>0.01</td></tr>"
                       "<tr><td>RP11-276H19.1</td><td>0.137</td><td>1.2</td><td>0.02</td></tr></table></table-wrap>")
    assert FT.coefficients_in_table(tw) == [("AC009166.1", -0.53), ("RP11-276H19.1", 0.137)]


def test_primer_classes():
    tx = [("ENST1", "ENSG1", "AAAA" + "ACGTTGCAGGCTTACCATGA" + "C" * 50 + PR.revcomp("TTGACCGGTAACGTGCATCA") + "GG"),
          ("ENST2", "ENSG2", "TT" + "TTGACCGGTAACGTGCATCA" + "C" * 30 + "CCCCATTGGCAGGTAACGTA" + "A"),
          ("ENST3", "ENSG3", "G" * 10 + "GGATCCAAGTTCGATCGATT" + "T" * 10)]
    qs = set()
    for f, r in (("ACGTTGCAGGCTTACCATGA", "TTGACCGGTAACGTGCATCA"), ("TACGTTACCTGCCAATGGGG", "TTGACCGGTAACGTGCATCA"),
                 ("GGATCCAAGTTCGATCGATT", "AAAAAAAAAAAAAAAAAAAAG"), ("CAGTCAGTCAGTCAGTCAGT", "GTGTGTGTGTGTGTGTACAC")):
        qs |= {f, r, PR.revcomp(f), PR.revcomp(r)}
    hits = PR.find_all(tx, qs)
    assert PR.classify("ACGTTGCAGGCTTACCATGA", "TTGACCGGTAACGTGCATCA", hits, tx)[:2] == ("pair", ["ENSG1"])
    # written in the other order on ENSG2's transcript: not a truth
    assert PR.classify("TACGTTACCTGCCAATGGGG", "TTGACCGGTAACGTGCATCA", hits, tx)[0] == "pair_swapped"
    assert PR.classify("GGATCCAAGTTCGATCGATT", "AAAAAAAAAAAAAAAAAAAAG", hits, tx)[:2] == ("one_primer", ["ENSG3"])
    assert PR.classify("CAGTCAGTCAGTCAGTCAGT", "GTGTGTGTGTGTGTGTACAC", hits, tx)[0] == "none"


def test_forced_the_primers_are_searched_again_in_the_transcripts_read(tmp_path):
    """A stored hits file names transcripts by their place in the files read: one of other transcript files (another
    release) is read again unless forced, and forced, the search is made in the transcripts read."""
    fwd = "ACGTTGCAGGCTTACCATGA"
    old = [("ENST9", "ENSG9", fwd)]
    new = [("ENST0", "ENSG0", "TTTTT"), ("ENST1", "ENSG1", "AA" + fwd)]
    path = str(tmp_path / "hits.tsv.gz")
    assert PR.load_hits({fwd}, old, path) == {fwd: [(0, 0)]}
    assert PR.load_hits({fwd}, new, path) == {fwd: [(0, 0)]}  # read again: the earlier transcripts' places
    assert PR.load_hits({fwd}, new, path, force=True) == {fwd: [(1, 2)]}
    assert PR.load_hits({fwd}, new, path) == {fwd: [(1, 2)]}


def test_one_rule_scores_one_answer():
    assert SC.outcome("G1", "G1") == "right"
    assert SC.outcome("G1", "G1|G2") == "right"
    assert SC.outcome("G1|G3", "G1") == "tie"
    assert SC.outcome("G3", "G1") == "wrong"
    assert SC.outcome("", "G1") == "none"


def test_stated_release_from_statements():
    rows = [dict(unit="P1", kind="gencode", value="22"), dict(unit="P2", kind="ensembl", value="75"),
            dict(unit="P3", kind="gencode", value="19"), dict(unit="P3", kind="ensembl", value="75"),
            dict(unit="P4", kind="gencode", value="22"), dict(unit="P4", kind="ensembl", value="79")]
    st = T.stated(rows)
    assert st["P1"] == (79, "gencode") and st["P2"] == (75, "ensembl")
    assert st["P3"] == (None, "several")
    assert st["P4"] == (79, "ensembl|gencode")


def test_era_release_is_a_year_before():
    dates = {74: datetime.date(2013, 12, 1), 79: datetime.date(2015, 3, 1), 98: datetime.date(2019, 9, 1)}
    assert N.era_release("2016-05-10", dates) == 79
    assert N.era_release("2015-02-01", dates) == 74
    assert N.era_release("2020-09-01", dates) == 98
    assert N.era_release("", dates) is None


class _Tables:
    releases = [79, 98, 102]
    at = {79: {"A": "G1", "B": "G2"}, 98: {"A": "G1", "C": "G3"}, 102: {"A": "G1", "C": "G3"}}

    def genes(self, name, release, region="primary"):
        g = self.at.get(release, {}).get(name)
        return {g} if g else set()


def test_release_found_by_hand_takes_the_newest_of_a_tie():
    assert R.by_hand(_Tables(), {"A", "B"}) == (79, 2, 3)
    assert R.by_hand(_Tables(), {"A", "C"}) == (102, 2, 3)
    assert R.by_hand(_Tables(), {"Z"}) == (None, 0, 3)


def test_project_of_title():
    assert SG.project_of_title("A pyroptosis-related lncRNA signature in lung adenocarcinoma") == "LUAD"
    assert SG.project_of_title("Signature of hepatocellular carcinoma") == "LIHC"
    assert SG.project_of_title("A signature for colorectal cancer") == ""  # colon and rectum: two projects
    assert SG.project_of_title("uveal melanoma prognosis") == "UVM"


def test_cox_score_test_equals_logrank_without_ties():
    rng = np.random.default_rng(3)
    t = rng.permutation(np.arange(1, 61)).astype(float)
    e = (rng.random(60) < 0.7).astype(float)
    g = (rng.random(60) < 0.5).astype(float)
    t = t * np.where(g == 1, 0.6, 1.0) + np.arange(60) * 1e-6
    lr = SU.logrank(t, e, g)
    cx = SU.cox1(t, e, g)
    # without tied times, Cox's score test of a binary covariate is the log-rank test
    assert cx["score_chi2"] == pytest.approx(lr["chi2"], rel=1e-9)
    assert cx["hr"] > 1 and lr["observed1"] > lr["expected1"]  # group 1's times are shortened: its hazard is higher
    assert cx["lo"] < cx["hr"] < cx["hi"]
    # a covariate that does not differ between groups gives a hazard ratio of one
    assert SU.cox1(t, e, np.zeros(60) + 1)["hr"] == pytest.approx(1.0)


def test_the_subset_defined_after_the_cases_is_named_by_the_latest_reading():
    from idtrack_reproducibility.experiments.uc_lncrna import report as RP

    readings = "OLD@55-88 ; MID@57-57 ; NEW@89-103"
    assert RP.latest_swap("NEW", "OLD", readings)
    assert not RP.latest_swap("OLD", "OLD", readings)  # the answer is the truth
    assert not RP.latest_swap("NEW", "ELSE", readings)  # the truth is none of the name's readings
    assert not RP.latest_swap("NEW", "NEW", readings) and not RP.latest_swap("NEW", "OLD", "")


def test_dated_against_undated_on_a_class_fixed_by_the_tables(tmp_path, monkeypatch):
    from idtrack_reproducibility.experiments.uc_lncrna import report as RP

    monkeypatch.setenv("IDTRACK_UC_LNCRNA_STORE", str(tmp_path))
    lines = []
    cases = [  # (paper, name, reused, undated, self-dated)
        ("P1", "A", 1, "right", "wrong"), ("P1", "B", 1, "wrong", "right"), ("P2", "C", 1, "right", "none"),
        ("P3", "D", 0, "right", "right"), ("P4", "E", 0, "none", "none")]
    for u, n, reused, a, b in cases:
        for route, o in (("idtrack_undated", a), ("idtrack_self_dated", b), ("newest", "right")):
            ans = {"right": "T", "wrong": "NEW", "none": ""}[o]
            lines.append(dict(unit=u, fold="open", name=n, kind="clone", truth="primer", truth_genes="T", route=route,
                              answer=ans, outcome=o, reused=reused, stated=0, region="primary"))
    T.write_to(str(tmp_path / "scores" / "v" / "lines.tsv"), lines)
    T.write_to(str(tmp_path / "routes" / "readings.tsv"),
               [dict(name="B", n_readings=2, readings="T@55-88 ; NEW@89-103"),
                dict(name="A", n_readings=2, readings="T@55-103 ; NEW@57-57")])
    RP.dated("v")
    rows = {r["lines"]: r for r in T.read_tsv_path(str(tmp_path / "scores" / "v" / "dated.tsv")) if r["fold"] == "open"}
    assert set(rows) == {"all", "reused", "stable", "post_hoc_latest"}
    r = rows["reused"]
    assert (r["questions"], r["papers"], r["undated_right"], r["dated_right"], r["dated_none"]) == \
        ("3", "2", "2", "1", "1")
    assert float(r["diff_right"]) == round(-1 / 3, 4) and float(r["diff_none"]) == round(1 / 3, 4)
    assert rows["post_hoc_latest"]["questions"] == "1" and rows["stable"]["diff_right"] == "0.0"
    crossed = T.read_tsv_path(str(tmp_path / "scores" / "v" / "dated_crossed.tsv"))
    assert {(c["undated"], c["self_dated"], c["questions"]) for c in crossed
            if c["lines"] == "reused" and c["fold"] == "open"} == \
        {("right", "wrong", "1"), ("wrong", "right", "1"), ("right", "none", "1")}


def test_the_scores_are_written_for_three_halves_and_publish_no_held_out_row_of_idtrack(tmp_path):
    opens = [f"PMID:{i}" for i in range(1000, 1300) if F.fold(f"PMID:{i}") == "open"][:2]
    seals = [f"PMID:{i}" for i in range(1000, 1300) if F.fold(f"PMID:{i}") == "sealed"][:3]
    lines = []
    for k, u in enumerate(opens + seals):
        for route, o in (("idtrack_undated", "right" if k % 2 else "wrong"), ("newest", "right")):
            lines.append(dict(unit=u, fold=F.fold(u), name=f"N{k}", kind="clone", truth="primer", truth_genes="T",
                              route=route, answer="T", outcome=o, reused=0, stated=0, region="primary"))
    rates = []
    for half, part, left in SC.halves(lines):
        rates += [dict(r, fold=half, judged_units=r["papers"], seen_left_out=left) for r in SC.rate_rows(part)]
    allrow = {(r["route"], r["fold"]): r for r in rates if r["stratum"] == "all"}
    assert [allrow[("idtrack_undated", h)]["n"] for h in ("open", "sealed", "both")] == [2, 3, 5]
    assert [allrow[("idtrack_undated", h)]["judged_units"] for h in ("open", "sealed", "both")] == [2, 3, 5]
    assert [allrow[("idtrack_undated", h)]["right"] for h in ("open", "sealed", "both")] == [1, 1, 2]
    path = str(tmp_path / "rates.tsv")
    SC.write_halves(path, rates)
    pub = T.read_tsv_path(path)
    twin = T.read_tsv_path(str(tmp_path / "rates_sealed.tsv"))
    assert {r["fold"] for r in pub if r["route"].startswith("idtrack")} == {"open"}
    assert {r["fold"] for r in pub if r["route"] == "newest"} == {"open", "sealed", "both"}
    assert {r["fold"] for r in twin} == {"sealed", "both"} and {r["route"] for r in twin} == {"idtrack_undated",
                                                                                            "newest"}
    paired = []
    for half, part, left in SC.halves(lines):
        paired += [dict(r, fold=half) for r in SC.paired_rows(part, ["newest"])]
    SC.write_halves(str(tmp_path / "paired.tsv"), paired)
    assert {r["fold"] for r in T.read_tsv_path(str(tmp_path / "paired.tsv"))} == {"open"}


def test_the_truth_reads_the_sealed_halfs_tables_beside_the_open_halfs(tmp_path, monkeypatch):
    monkeypatch.setenv("IDTRACK_UC_LNCRNA_STORE", str(tmp_path))
    T.write("text_names.tsv", [dict(unit="PMID:1", name="A", kind="clone", n=1)])
    assert [r["unit"] for r in T.read_halves("text_names.tsv")] == ["PMID:1"]
    T.write("text_names_sealed.tsv", [dict(unit="PMID:2", name="B", kind="clone", n=1)])
    assert [r["unit"] for r in T.read_halves("text_names.tsv")] == ["PMID:1", "PMID:2"]


def test_every_chosen_signature_of_each_half_has_a_published_row(tmp_path, monkeypatch):
    from idtrack_reproducibility.experiments.uc_lncrna import readings as RD
    monkeypatch.setenv("IDTRACK_UC_LNCRNA_STORE", str(tmp_path))
    cols = ["rank", "unit", "project", "stratum"]
    T.write("signature_choice.tsv", [dict(rank=1, unit="PMID:1", project="LUAD", stratum="cited")], cols)
    assert [c["unit"] for c in RD.signature_choices()] == ["PMID:1"]
    T.write("signature_choice_sealed.tsv", [dict(rank=1, unit="PMID:2", project="BLCA", stratum="cited"),
                                            dict(rank=2, unit="PMID:3", project="GBM", stratum="clone")], cols)
    choices = RD.signature_choices()
    assert [c["unit"] for c in choices] == ["PMID:1", "PMID:2", "PMID:3"]
    made = tmp_path / "published.tsv"
    made.write_text("unit\tcohort\nPMID:1\tTCGA-LUAD\nPMID:3\tTCGA-GBM\n")
    assert RD.unread(choices, RD.published(str(made))) == ["PMID:2"]
    made.write_text("unit\tcohort\nPMID:1\tTCGA-LUAD\nPMID:2\tTCGA-BLCA\nPMID:3\tTCGA-GBM\n")
    assert RD.unread(choices, RD.published(str(made))) == []


def test_the_published_table_holds_both_halves_read_the_same_way():
    from idtrack_reproducibility.experiments.uc_lncrna import readings as RD
    rows = RD.published()
    halves = {h: [u for u in rows if F.fold_or_none(u) == h] for h in ("open", "sealed")}
    # the run chooses 19 of each half; six more of the open half are chosen by the split exercise alone
    assert len(halves["open"]) == 19 + 6 and len(halves["sealed"]) == 19
    for u, r in rows.items():
        assert r["cohort"].startswith("TCGA-") and r["training_is_tcga"] in ("0", "1"), u
        assert r["split"] in ("all", "train_part") and r["endpoint"] == "OS", u
        assert r["hr_kind"] in ("", "continuous", "high_vs_low", "continuous_multivariate"), u
        hr = [r[k] for k in ("hr", "hr_lo", "hr_hi")]
        assert (r["hr_kind"] == "") == (hr == ["", "", ""]), u
        if r["hr_kind"]:
            lo, mid, hi = float(hr[1]), float(hr[0]), float(hr[2])
            assert lo <= mid <= hi, u
        terms = r["terms"].split(";")
        assert int(r["n_terms"]) == len(terms) >= 3, u
        for t in terms:
            label, coef = t.rsplit(":", 1)
            assert label and (coef == "" or float(coef) == float(coef)), u
        assert r["quote"] or not r["hr"], u  # a printed hazard ratio rests on its sentence or table row
        assert "\t" not in r["notes"], u


def test_the_sealed_rows_of_the_published_table_stay_as_read():
    import hashlib
    from idtrack_reproducibility.experiments.uc_lncrna import readings as RD
    with open(RD.HERE + "/published.tsv", encoding="utf-8") as fh:
        lines = fh.read().split("\n")[1:-1]
    sealed = [line for line in lines if F.fold_or_none(line.split("\t")[0]) == "sealed"]
    digest = hashlib.sha256("".join(line + "\n" for line in sealed).encode()).hexdigest()
    assert (len(sealed), digest) == (19, "d2b3d34f2ddf05a88e07f7a1bbb5940d824e86b955cb85ac41b650d8a1adad22")


def test_the_terms_asked_and_scored_are_the_papers_own():
    from idtrack_reproducibility.experiments.uc_lncrna import readings as RD
    rows = {"PMID:1": dict(unit="PMID:1", terms="RP11-1A1.1:0.5;AC012345.2:-1.25;LINCO1210:0.1"),
            "PMID:2": dict(unit="PMID:2", terms="AC016738.4:;CTXN1:")}
    choices = [dict(unit="PMID:2", terms="38"), dict(unit="PMID:1", terms="2"), dict(unit="PMID:3", terms="4")]
    got = RD.paper_terms(choices, rows)
    assert [(t["unit"], t["label"], t["label_kind"], t["coefficient"]) for t in got] == [
        ("PMID:2", "AC016738.4", "accession", ""), ("PMID:2", "CTXN1", "other", ""),
        ("PMID:1", "RP11-1A1.1", "clone", "0.5"), ("PMID:1", "AC012345.2", "accession", "-1.25"),
        ("PMID:1", "LINCO1210", "other", "0.1")]
    assert RD.unread(choices, rows) == ["PMID:3"]
    assert SG.unscored([t for t in got if t["unit"] == "PMID:2"]) == "coefficient not printed"
    assert SG.unscored([t for t in got if t["unit"] == "PMID:1"]) == ""


def test_every_chosen_signature_has_its_papers_terms_in_the_package_table():
    from idtrack_reproducibility.experiments.uc_lncrna import readings as RD
    rows = RD.published()
    terms = RD.paper_terms(list(rows.values()), rows)
    assert len(terms) == sum(int(r["n_terms"]) for r in rows.values())
    assert sum(bool(SG.unscored([t for t in terms if t["unit"] == u])) for u in rows) == 1  # one prints none


def test_a_row_with_a_half_the_fold_does_not_name_is_held_by_the_one_held_test(tmp_path, monkeypatch):
    """Rows whose half is no label of the fold (a misspelt or empty half) lie in the sealed twin, and the splitter has
    no rule of its own: it asks `sealed_twin.held_one`."""
    from idtrack_reproducibility.experiments import sealed_twin as ST
    rows = [dict(route="idtrack_undated", fold=h, n=1) for h in ("open", "sealed_strict", "", "sealed")]
    path = str(tmp_path / "rates.tsv")
    SC.write_halves(path, rows)
    assert [r["fold"] for r in T.read_tsv_path(path)] == ["open"]
    assert [r["fold"] for r in T.read_tsv_path(str(tmp_path / "rates_sealed.tsv"))] == ["sealed_strict", "", "sealed"]
    asked = []
    monkeypatch.setattr(ST, "held_one", lambda half, organism=None, own_scope=(): asked.append((half, organism)) or 0)
    assert not SC.held(dict(fold="sealed")) and asked == [("sealed", SC.ORGANISM)]


def test_every_table_the_report_writes_is_declared_and_the_instrument_check_reads_no_package(tmp_path, monkeypatch):
    """`report` declares `reused.tsv`; the instrument's check (a table without a label, read from the controls alone)
    is a step of its own that reads no answer of IDTrack, and `report` does not write it."""
    from idtrack_reproducibility.experiments.uc_lncrna import report as RE
    from idtrack_reproducibility.experiments.uc_lncrna import steps as STEPS
    by = {s.name: s for s in STEPS.STEPS}
    assert "scores/{label}/reused.tsv" in by["report"].writes
    writers = [s for s in STEPS.STEPS if "tables/instrument.tsv" in s.writes]
    assert [(s.name, s.package, s.args) for s in writers] == [("instrument", False, ("--instrument",))]
    assert not any("instrument" in w for w in by["report"].writes)
    monkeypatch.setenv("IDTRACK_UC_LNCRNA_STORE", str(tmp_path))
    T.write("controls.tsv", [dict(unit="PMID:1", cls="pair", measures_it="1", only_it="1")])
    RE.main(["--instrument"])
    rows = T.read("instrument.tsv")
    assert [(r["cls"], r["pairs"], r["measure_label"]) for r in rows][0] == ("pair", "1", "1")
    called = []
    monkeypatch.setattr(RE, "instrument", lambda: called.append(1))
    monkeypatch.setattr(RE, "read_halves", lambda path: (_ for _ in ()).throw(SystemExit("stop")))
    with pytest.raises(SystemExit):
        RE.main(["--label", "v"])
    assert not called


def test_a_shares_interval_resamples_the_papers_with_all_their_questions():
    """Questions clustered in papers (each paper all right or all wrong) give an interval from the bootstrap over
    papers wider than Wilson's over the questions; the same seed gives the same interval."""
    from idtrack_reproducibility.harness.harness_lib import wilson

    lines = [dict(truth="primer", unit=f"PMID:{p}", name=f"N{p}_{q}", route="newest", kind="clone", reused="0",
                  stated="0", region="primary", outcome="right" if p % 2 else "wrong")
             for p in range(20) for q in range(10)]
    row = next(r for r in SC.rate_rows(lines) if r["stratum"] == "all")
    assert (row["n"], row["papers"], row["right"], row["right_share"]) == (200, 20, 100, 0.5)
    lo, hi = wilson(100, 200)
    assert row["right_lo"] < lo and row["right_hi"] > hi and row["wrong_lo"] < lo and row["wrong_hi"] > hi
    again = next(r for r in SC.rate_rows(lines) if r["stratum"] == "all")
    assert (again["right_lo"], again["right_hi"]) == (row["right_lo"], row["right_hi"])


def test_the_signatures_summary_counts_each_class_apart_and_the_cases_carry_their_half(tmp_path, monkeypatch):
    """The signatures' summary gives each class of the choice apart, by half and route: `clone` (chosen by the clone
    rule alone), `cited` (chosen by the citations alone and written with no clone-based name), `cited_and_clone`
    (chosen by the citations and written with a clone-based name: of neither clean class) and `all`; a class without a
    signature in a half is written with its zero counts. The named cases carry their half and their name's stratum,
    and the summary, the paired differences and the named cases are published."""
    from idtrack_reproducibility.experiments.uc_lncrna import paths as P
    from idtrack_reproducibility.experiments.uc_lncrna import report as RE
    from idtrack_reproducibility.experiments.uc_lncrna import steps as STEPS

    monkeypatch.setenv("IDTRACK_UC_LNCRNA_STORE", str(tmp_path))
    opens = [f"PMID:{i}" for i in range(1000, 1300) if F.fold(f"PMID:{i}") == "open"][:4]
    seals = [f"PMID:{i}" for i in range(1000, 1300) if F.fold(f"PMID:{i}") == "sealed"][:1]
    cols = ["rank", "unit", "project", "stratum", "terms", "named_terms", "clone_terms"]
    choice = [("cited", 0), ("cited|clone", 2), ("clone", 1), ("cited", 1)]  # the last: cited, a clone-based term
    T.write("signature_choice.tsv", [dict(rank=i, unit=u, project="LUAD", stratum=s, terms=3, named_terms=1,
                                          clone_terms=c) for i, (u, (s, c)) in enumerate(zip(opens, choice), 1)], cols)
    T.write("signature_choice_sealed.tsv", [dict(rank=1, unit=seals[0], project="GBM", stratum="clone", terms=3,
                                                 named_terms=1, clone_terms=1)], cols)
    assert [RE.signature_class(r) for r in T.read("signature_choice.tsv")] == [
        "cited", "cited_and_clone", "clone", "cited_and_clone"]

    def scores(units, half):
        return [dict(unit=u, fold=half, project="LUAD", route=rt, terms=3, found=3, complete=int(rt != "exact_v36"),
                     missing=0, hr_median=2, p_logrank=0.01) for u in units for rt in ("exact_v36", "idtrack_undated")]

    T.write_to(P.signatures("v", "scores.tsv"), scores(opens, "open"))
    T.write_to(P.signatures("v", "scores_sealed.tsv"), scores(seals, "sealed"))
    RE.signature_summary("v")
    pub = T.read_tsv_path(P.signatures("v", "summary.tsv"))
    twin = T.read_tsv_path(P.signatures("v", "summary_sealed.tsv"))
    got = {(r["fold"], r["stratum"], r["route"]): (r["signatures"], r["whole"], r["judged_units"]) for r in pub + twin}
    assert got[("open", "all", "idtrack_undated")] == ("4", "4", "4")
    assert got[("open", "cited", "idtrack_undated")] == ("1", "1", "1")
    assert got[("open", "cited_and_clone", "idtrack_undated")] == ("2", "2", "2")
    assert got[("open", "clone", "exact_v36")] == ("1", "0", "1")
    assert got[("sealed", "clone", "idtrack_undated")] == ("1", "1", "1")
    assert got[("sealed", "cited", "idtrack_undated")] == ("0", "0", "0")
    assert {r["fold"] for r in pub if r["route"] == "idtrack_undated"} == {"open"}
    assert {(r["fold"], r["route"]) for r in twin} >= {("sealed", "idtrack_undated"), ("both", "exact_v36")}

    def line(u, route, outcome, answer):
        return dict(unit=u, fold="open", name="RP11-1A1.1", kind="clone", truth="primer", truth_genes="T",
                    route=route, answer=answer, outcome=outcome)

    by = {(opens[0], "RP11-1A1.1"): {r: line(opens[0], r, o, a) for r, o, a in (
        ("idtrack_undated", "right", "T"), ("exact_target", "none", ""), ("hgnc", "none", ""),
        ("ncbi", "none", ""), ("newest", "wrong", "X"), ("by_hand", "wrong", "X"))}}
    cases = RE.named_cases(by, {"RP11-1A1.1": 2}, {"RP11-1A1.1": 5}, {})
    assert [(c["rule"], c["rank"], c["fold"], c["stratum"], c["papers"]) for c in cases] == [
        ("only_history", 1, "open", "kind=clone", 2)]
    assert {"scores/{label}/paired.tsv", "scores/{label}/cases.tsv", "signatures/{label}/summary.tsv"} <= set(
        STEPS.PUBLISH)


def _row(status, error=None, name="x"):
    return dict(url=f"https://example.org/{name}", endpoint=name, http_status=status, error=error)


def test_a_failed_request_of_the_fetches_ends_the_step_unless_the_service_answered_it_holds_no_such_record(
        tmp_path, monkeypatch):
    """A cohort's files are needed: one that cannot be had, whatever its class, ends `cohorts` non-zero after the rest
    were asked. A batch of full texts is passed over only on the service's answer that it holds no such record; a
    passing failure (a time-out, a 5xx, a 429 given up on) ends `fulltext` non-zero, so that no paper is read as one
    without a full text because of it."""
    from idtrack_reproducibility.experiments.uc_lncrna import fetch as FE
    from idtrack_reproducibility.experiments.uc_lncrna import store as ST

    class Store:
        def __init__(self, folder=None):
            pass

        def has(self, name):
            return False

    monkeypatch.setattr(ST, "Store", Store)
    choice = tmp_path / "signature_choice.tsv"
    choice.write_text("project\nBRCA\nLUAD\n")
    monkeypatch.setattr(FE.P, "tables", lambda name: str(tmp_path / name))
    asked = []
    monkeypatch.setattr(ST.Fetcher, "download", lambda self, url, name, qid="-": asked.append(name) or (
        _row(404, "HTTP 404", name) if name == "xena/TCGA-BRCA.survival.tsv.gz" else _row(200, name=name)))
    with pytest.raises(SystemExit, match="TCGA-BRCA.survival.tsv.gz\\): HTTP 404"):
        FE.cohorts()
    assert len(asked) == 4
    papers = [dict(pmcid=f"PMC{i}", unit=f"PMID:{i}") for i in range(FE.BATCH + 1)]
    monkeypatch.setattr(FE, "wanted", lambda half: papers)
    monkeypatch.setattr(FT, "stored_articles", lambda whole=False: {})
    for answers, stops in ((((200, None), (404, None)), False), (((None, "ReadTimeout: x"), (200, None)), True),
                           (((200, "partial: 5 of 10 bytes"), (200, None)), True),
                           (((503, "HTTP 503"), (410, None)), True), (((200, None), (403, None)), True)):
        given = iter(answers)
        monkeypatch.setattr(ST.Fetcher, "get", lambda self, url, name, *a, **k: _row(*next(given), name=name))
        if stops:
            with pytest.raises(SystemExit, match="uc_lncrna: could not have"):
                FE.fulltext("both")
        else:
            FE.fulltext("both")
    for status, stops in ((404, False), (503, True)):
        monkeypatch.setattr(ST.Fetcher, "get", lambda self, url, name, *a, s=status, **k: _row(s, name=name))
        if stops:
            with pytest.raises(SystemExit, match="fullTextXML|PMC0.xml"):
                FE.fulltext("both", europepmc=True)
        else:
            FE.fulltext("both", europepmc=True)
