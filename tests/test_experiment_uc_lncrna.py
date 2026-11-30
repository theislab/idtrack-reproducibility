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


def test_one_rule_scores_one_answer():
    assert SC.outcome("G1", "G1") == "right"
    assert SC.outcome("G1", "G1|G2") == "right"
    assert SC.outcome("G1|G3", "G1") == "tie"
    assert SC.outcome("G3", "G1") == "wrong"
    assert SC.outcome("", "G1") == "none"
    lo, hi = SC.wilson(8, 10)
    assert lo == pytest.approx(0.4902, abs=1e-3) and hi == pytest.approx(0.9433, abs=1e-3)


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
