"""The mutations task of the crossmodal experiment: the choice of studies, the lift-over and the truth by place."""
import gzip

from idtrack_reproducibility.experiments.crossmodal.mutations import fetch, units


def test_candidates_by_year_and_samples():
    studies = [dict(studyId="a", citation="X et al. 2012", cancerTypeId="brca", sequencedSampleCount=10),
               dict(studyId="b", citation="Y, Nature 2012", cancerTypeId="luad", sequencedSampleCount=30),
               dict(studyId="c", citation="Z 2012", cancerTypeId="mixed", sequencedSampleCount=99),
               dict(studyId="d", citation="no year", cancerTypeId="luad", sequencedSampleCount=99),
               dict(studyId="e", citation="W 2030", cancerTypeId="luad", sequencedSampleCount=99)]
    c = fetch.candidates(studies)
    assert list(c) == [2012]
    assert [s["studyId"] for s in c[2012]] == ["b", "a"]


def test_chain_lift(tmp_path):
    p = tmp_path / "c.chain.gz"
    with gzip.open(p, "wt") as fh:
        fh.write("chain 1 1 1000 + 0 1000 1 2000 + 100 1100 1\n100 10 20\n50\n\n")
        fh.write("chain 1 2 1000 + 0 1000 2 1000 - 0 1000 2\n1000\n\n")
    ch = units.Chain(str(p))
    assert ch.lift("chr1", 1) == ("1", 101)
    assert ch.lift("1", 100) == ("1", 200)
    assert ch.lift("1", 105) is None  # in the gap
    assert ch.lift("1", 111) == ("1", 221)
    assert ch.lift("2", 1) == ("2", 1000)  # reverse strand
    assert ch.lift("3", 1) is None


class _Genes:
    def __init__(self, span, exons):
        self.span, self.exons = span, exons

    def holding(self, c, pos):
        return [g for g, (cc, s, e) in self.span.items() if cc == c and s <= pos <= e]

    def in_exon(self, g, pos):
        return any(s <= pos <= e for s, e in self.exons.get(g, ()))


def test_truth_by_place():
    g = _Genes({"A": ("1", 100, 200), "B": ("1", 150, 1000), "R": ("1", 100, 5000), "C": ("1", 4000, 4100)},
               {"A": [(140, 160)], "B": [(150, 160)], "R": [(150, 160), (4050, 4060)], "C": [(4050, 4060)]})
    t, st, near = units.truth_of([("1", 120)], g)  # in A and R; A's span is shortest and under half of R's
    assert st == "decided" and t == {"A"} and near == {"A", "R"}
    t, st, _ = units.truth_of([("1", 155), ("1", 158)], g)  # A, B, R hold them in exons: A 101 and B 851 long
    assert st == "decided" and t == {"A"}
    t, st, _ = units.truth_of([("1", 4055)], g)  # C and R in exons: C is far shorter
    assert t == {"C"}
    t, st, _ = units.truth_of([("1", 50)], g)
    assert st == "undecided" and not t
    t, st, _ = units.truth_of([], g)
    assert st == "undecided"
