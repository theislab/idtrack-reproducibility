"""The rebuild experiment on invented gene models: each rule's links, the record's second tier, the fold, the lift."""
import hashlib

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.rebuild import lift as LF
from idtrack_reproducibility.experiments.rebuild import record as RC
from idtrack_reproducibility.experiments.rebuild import rules as RU
from idtrack_reproducibility.experiments.rebuild import fetch as FE

THR = dict(one_to_one=0.5, containment=0.5, exon=0.9, transcript=0.25, min_aligned=0.5)


def gene(gid, start, end, *chains, seq="1", strand="+", biotype="protein_coding"):
    g = RU.Gene(gid, seq, strand, start, end, biotype)
    for i, c in enumerate(chains):
        g.transcripts[f"{gid}T{i}"] = tuple(c)
    return g


def test_footprint_and_shared():
    g = gene("G", 100, 400, [(100, 200), (300, 400)], [(150, 250)])
    assert g.footprint() == [(100, 250), (300, 400)]
    assert RU.bases(g.footprint()) == 151 + 101
    assert RU.shared([(1, 10), (20, 30)], [(5, 25)]) == 6 + 6


def test_identical_coordinates_and_transcripts():
    old = RU.Index({"X": gene("X", 100, 400, [(100, 200), (300, 400)]), "P": gene("P", 1000, 2000, [(1000, 2000)])})
    new = RU.Index({"Y": gene("Y", 100, 400, [(100, 200), (300, 400)]), "P": gene("P", 1000, 2000, [(1000, 2000)])})
    links, _ = RU.propose("X", old, new, THR, born={"Y"})
    for rule in ("a_coordinates", "b_transcript_set", "b_one_transcript", "c_overlap_1to1", "d_overlap_nm",
                 "e_ensembl_published", "span", "portal"):
        assert set(links[rule]) == {"Y"}, rule
    assert links["b_transcript_ids"] == {}  # the transcript ids differ (XT0 against YT0)
    assert RU.cascade(links)[0] == "a_coordinates"


def test_merge_into_a_present_gene_is_not_one_to_one():
    # X's exons lie inside P, which lives on: (c) refuses (P's best partner is P itself), (d) links
    old = RU.Index({"X": gene("X", 150, 180, [(150, 180)]), "P": gene("P", 100, 400, [(100, 200), (300, 400)])})
    new = RU.Index({"P": gene("P", 100, 400, [(100, 200), (300, 400)])})
    links, table = RU.propose("X", old, new, THR, born=set())
    assert links["c_overlap_1to1"] == {}
    assert set(links["d_overlap_nm"]) == {"P"}
    assert table["P"][1] == 1.0
    assert links["portal"] == {}


def test_split_links_both_halves_under_d_only():
    old = RU.Index({"X": gene("X", 100, 400, [(100, 200), (300, 400)])})
    new = RU.Index({"Y1": gene("Y1", 100, 200, [(100, 200)]), "Y2": gene("Y2", 300, 400, [(300, 400)])})
    links, _ = RU.propose("X", old, new, THR, born={"Y1", "Y2"})
    assert set(links["d_overlap_nm"]) == {"Y1", "Y2"}
    assert links["c_overlap_1to1"] == {}  # a tie of shared bases: no single best partner
    assert links["a_coordinates"] == {}


def test_other_strand_is_never_linked():
    old = RU.Index({"X": gene("X", 100, 400, [(100, 400)])})
    new = RU.Index({"Y": gene("Y", 100, 400, [(100, 400)], strand="-")})
    links, _ = RU.propose("X", old, new, THR, born={"Y"})
    assert all(not v for v in links.values())


def test_control_links_self():
    old = RU.Index({"X": gene("X", 100, 400, [(100, 400)])})
    new = RU.Index({"X": gene("X", 100, 400, [(100, 400)])})
    links, _ = RU.propose("X", old, new, THR, born=set(), exclude_self=False)
    assert set(links["c_overlap_1to1"]) == {"X"}
    links, _ = RU.propose("X", old, new, THR, born=set())
    assert links["c_overlap_1to1"] == {}


def test_ensembl_published_match():
    assert RU.ensembl_match([(100, 199), (300, 399)], [(100, 199), (500, 599)], 0.9, 0.25)  # 1 of 3 exons
    assert not RU.ensembl_match([(100, 199)], [(150, 249)], 0.9, 0.25)  # half of the longer exon


def test_tier2_through_transcripts_and_translations():
    tx_old = {"X": [("T1", "P1"), ("T2", "")], "Z": [("T9", "P9")]}
    gene_of_new = {"T1": "Y", "T5": "W", "P9b": "V"}
    out = RC.tier2(["X", "Z"], tx_old, None, {"T2": {"T5"}}, {"P9": {"P9b"}}, gene_of_new)
    assert out == {"X": {"Y", "W"}, "Z": {"V"}}


def test_units_and_fold():
    import pandas as pd

    ev = pd.DataFrame(dict(old_id=["B", "C", None, "E"], new_id=["A", "B", "D", None], session=[1, 1, 2, 2]))
    u = RC.units(ev, {1: dict(old_release="90"), 2: dict(old_release="91")})
    assert u["C"] == u["B"] == u["A"] == "A" and u["D"] == "D" and u["E"] == "E"
    want = "sealed" if int(hashlib.sha256(b"idtrack-fold-2026-11-30:A").hexdigest()[:8], 16) % 2 else "open"
    assert FO.fold("A") == want


class _Chain:
    def __init__(self, blocks):
        self.index = {}
        for tname, bl in blocks.items():
            bl.sort()
            m, maxend = -1, []
            for b in bl:
                m = max(m, b[1])
                maxend.append(m)
            self.index[tname] = (bl, maxend)


def test_lift_maps_and_refuses():
    # one block: 0-based [0, 1000) of "1" -> [5000, 6000) of "1" on the forward strand
    ch = _Chain({"1": [(0, 1000, "1", "+", 10000, 5000)]})
    m, share = LF.map_gene(ch, gene("X", 101, 300, [(101, 200), (251, 300)]), 0.5)
    assert share == 1.0 and m.transcripts["XT0"] == ((5101, 5200), (5251, 5300)) and m.start == 5101
    m, why = LF.map_gene(ch, gene("X", 101, 300, [(101, 200)], seq="2"), 0.5)
    assert m is None and "not in the chain" in why
    m, why = LF.map_gene(ch, gene("X", 901, 1300, [(901, 1300)]), 0.5)  # a quarter aligned
    assert m is None


def test_releases_after_the_target_are_held_out():
    import pytest

    from idtrack_reproducibility.target import TARGET

    assert FE.releases("110-112,114") == [110, 111, 112, 114]
    assert FE.releases(f"{TARGET - 1}-{TARGET}") == [TARGET - 1, TARGET]
    with pytest.raises(SystemExit):
        FE.releases(f"{TARGET}-{TARGET + 1}")
    assert FE.choose(["Homo_sapiens.GRCh38.110.gtf.gz", "Homo_sapiens.GRCh38.110.chr_patch_hapl_scaff.gtf.gz",
                      "Homo_sapiens.GRCh38.110.chr.gtf.gz", "Homo_sapiens.GRCh38.110.abinitio.gtf.gz"],
                     "homo_sapiens", 110) == ("Homo_sapiens.GRCh38.110.chr_patch_hapl_scaff.gtf.gz", "chr_patch_hapl_scaff")
    assert FE.choose(["Homo_sapiens.GRCh38.80.gtf.gz", "Homo_sapiens.GRCh38.80.chr.gtf.gz"], "homo_sapiens", 80) == (
        "Homo_sapiens.GRCh38.80.gtf.gz", "main")


def test_outcome_classes():
    from idtrack_reproducibility.experiments.rebuild import score as SC

    assert SC.outcome({"A"}, {"A"}, set()) == "same"
    assert SC.outcome({"A", "B"}, {"A"}, set()) == "part"
    assert SC.outcome({"B"}, {"A"}, set()) == "other"
    assert SC.outcome(set(), {"A"}, set()) == "missed"
    assert SC.outcome({"B"}, set(), set()) == "hole"
    assert SC.outcome(set(), set(), set()) == "none"
    assert SC.outcome({"B"}, set(), {"B"}) == "same"  # the second tier is the reference where the first is empty


def test_link_verdicts():
    import pandas as pd

    from idtrack_reproducibility.experiments.rebuild import score as SC

    q = pd.DataFrame(dict(session=[1, 1, 1], gene_id=["X", "Z", "W"], tier1=["A", "", ""], tier2=["A;B", "C", ""]))
    links = pd.DataFrame(dict(session=[1, 1, 1, 1, 1], gene_id=["X", "X", "X", "Z", "W"], linked=["A", "B", "D", "C", "E"]))
    v = SC.verdicts(q, links)["verdict"].tolist()
    assert v == ["tier1", "tier2", "elsewhere", "tier2", "silent"]
    v1 = SC.verdicts(q, links, only_tier1=True)["verdict"].tolist()
    assert v1 == ["tier1", "elsewhere", "elsewhere", "silent", "silent"]


def test_sequence_verdict():
    from idtrack_reproducibility.experiments.rebuild import judge as JU

    row = dict(**{"class": "one"}, named="Y", hits="Y:900;Z:300;V:10", aligned_bases="1000", copy_genes="")
    assert JU.verdict(row, "Y", 1000) == "same"
    assert JU.verdict(row, "Z", 5000) == "part"  # 30 % of the aligned bases
    assert JU.verdict(row, "V", 1000) == "touch"
    assert JU.verdict(row, "Q", 1000) == "elsewhere"
    assert JU.verdict(None, "Y", 1000) == "not_judged"
    assert JU.verdict(dict(**{"class": "unaligned"}), "Y", 1000) == "unaligned"
