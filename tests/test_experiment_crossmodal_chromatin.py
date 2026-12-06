"""Task `chromatin` of the crossmodal experiment: the truth by place and the classes of answers cut to the RNA
reference's genes, on invented coordinates."""
import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.chromatin import units as U

REF = pd.DataFrame({"gene_id": ["A", "B", "C", "D", "E"], "seqname": ["1", "1", "1", "2", "2"],
                    "start": [100, 150, 1000, 100, 100], "end": [200, 400, 2000, 300, 290],
                    "strand": ["+", "+", "-", "+", "+"]})


def ann(rows):
    return pd.DataFrame(rows, columns=["seqnames", "start", "end", "strand"])


def test_place_truth_unique_best():
    t = U.place_truth(ann([("chr1", 100, 200, "+")]), REF)
    assert t[0] == ("decided", "A", "A|B")  # B overlaps half of the shorter span but has the lower Jaccard


def test_place_truth_strand_none_and_ties():
    t = U.place_truth(ann([("chr1", 100, 200, "-"), ("chr2", 100, 300, "+"), ("chr3", 1, 5, "+"),
                           ("chr1", 1000, 1010, "-")]), REF)
    assert t[0] == ("none", "", "")  # no gene on that strand touches it
    assert t[1][0] == "undecided"  # D and E within the margin of each other
    assert t[2] == ("none", "", "")  # a chromosome the reference does not hold
    assert t[3][0] == "undecided"  # overlaps half of the shorter span, but Jaccard far below the threshold


def test_answers_are_cut_to_the_rna_reference_and_judged_by_the_one_rule(tmp_path, monkeypatch):
    """The task's target genes are the RNA reference's (`routes.target_genes`): an answer outside it is no partner,
    and the cut answer is judged by the one rule, `near_flag` marking an answer on another gene at the truth's place."""
    from idtrack_reproducibility.experiments.crossmodal import score as S
    from idtrack_reproducibility.experiments.crossmodal.chromatin import routes as R

    monkeypatch.setenv("IDTRACK_CROSSMODAL_STORE", str(tmp_path))
    C.write_tsv(pd.DataFrame({"id": ["A", "B"], "name": ["a", "b"]}), U.rna_table("homo_sapiens"))
    assert R.target_genes("homo_sapiens") == frozenset({"A", "B"}) and S.TARGETS["chromatin"] is R.target_genes
    assert "chromatin" not in S.JUDGES
    units = pd.DataFrame({"table": ["T"], "organism": ["homo_sapiens"]})
    lines = pd.DataFrame({"table": ["T"] * 4, "answer": ["A", "Z", "A|Z", "B"], "truth": ["A"] * 4,
                          "truth_status": ["decided"] * 4, "near": ["A|B"] * 4})
    lines["answer"] = [C.cut(a, R.target_genes("homo_sapiens")) for a in lines["answer"]]
    S.verdicts("chromatin", units, lines)
    assert list(lines["class"]) == ["right", "none", "right", "another"]
    assert list(lines["answer"]) == ["A", "", "A", "B"]
    assert list(lines["near_flag"]) == [0, 0, 0, 1]
