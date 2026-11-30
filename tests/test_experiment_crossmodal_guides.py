"""Experiment `crossmodal`, task `guides`: a library's file read into labels (the gene id where the library carries
one, else the symbol; controls left out), and a label's gene by its guides on either strand."""
import pandas as pd

from idtrack_reproducibility.experiments.crossmodal.arrays import seqmatch as M
from idtrack_reproducibility.experiments.crossmodal.guides import libraries as LB


def test_reader_of_a_library_with_ids(tmp_path, monkeypatch):
    p = tmp_path / "lib.txt"
    p.write_text("Target Gene ID\tTarget Gene Symbol\tTarget Transcript\tsgRNA Target Sequence\r\n"
                 "11\tAbc\tNM_1.1\tACGTACGTACGTACGTACGT\r\n\tNon-Targeting Control\t\tTTTTACGTACGTACGTACGT\r\n")
    monkeypatch.setattr(LB.S, "stored", lambda task, path: str(p))
    monkeypatch.setattr(LB.F, "library_files", lambda lib: ["x"])
    g = LB.read("brie")
    assert list(g["label"]) == ["11"] and list(g["symbol"]) == ["Abc"] and list(g["refseq"]) == ["NM_1.1"]


def test_reader_of_a_library_of_symbols(tmp_path, monkeypatch):
    p = tmp_path / "lib.csv"
    p.write_text("gene_id,UID,seq\nAbc,L1,ACGTACGTACGTACGTACGT\nNonTargetingControlGuideForMouse_0001,L2,ACGT\n")
    monkeypatch.setattr(LB.S, "stored", lambda task, path: str(p))
    monkeypatch.setattr(LB.F, "library_files", lambda lib: ["x"])
    g = LB.read("geckov2_mouse")
    assert list(g["label"]) == ["Abc"] and list(g["gene_id"]) == [""]


def test_a_label_is_decided_by_guides_on_either_strand():
    hits = pd.DataFrame({"query": ["g1", "g2", "g3"], "strand": ["+", "-", "-"], "gene": ["G1", "G1", "G1"],
                         "primary": [True] * 3})
    genes, strand = M.genes_of_groups(hits, {"g1": "L", "g2": "L", "g3": "L"}, {"L": 4}, oriented=False)
    assert genes == {"L": frozenset({"G1"})} and strand == "both"
