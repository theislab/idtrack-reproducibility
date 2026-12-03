"""The reach and the reliability tables on made-up answers and truths: the matrix decides which truth judges which
class, a tie scores by the one rule, a sealed unit is never judged."""
import collections

import pytest

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.contests import truths as TR
from idtrack_reproducibility.experiments.reliability import tables as RT


def _units(n):
    opened, sealed, i = [], [], 0
    while len(opened) < n or len(sealed) < n:
        u = f"U{i}"
        (opened if FO.fold(u) == "open" else sealed).append(u)
        i += 1
    return opened[:n], sealed[:n]


def _answer(gene, decided, relation="same", genes="B", s="retired", agreement="single"):
    return dict(set=s, gene_id=gene, read="3", target="9", relation=relation, status="converted", genes=genes,
                tie="0", decided_by=decided, agreement=agreement, assembly_relation=relation, fork="0",
                answer_class="", error="")


def test_the_reach_counts_what_decided_and_no_answer():
    rows = RT.reach({"org": [_answer("A", "record"), _answer("B", "content"), _answer("C", "")]})
    (row,) = rows
    assert (row["units"], row["record"], row["content"], row["no_answer"]) == (3, 1, 1, 1)


def test_the_matrix_decides_which_truth_judges_a_class():
    assert RT.statement_of("tie", "chain") == ("record", None, None)
    assert RT.statement_of("place", "same") == ("place", "same", None)
    assert RT.statement_of("shared_identifier", "none") == ("keys", None, "committee")
    with pytest.raises(ValueError):
        RT.statement_of("keys", "same")


def test_reliability_by_truth_on_the_open_half_with_the_one_scoring_rule():
    opened, sealed = _units(40)
    rows = {(u, 3, 9): TR.Truth("one", "B", u) for u in opened}
    seq = TR.Table("sequence", rows, collections.Counter(), {(u, 3, 9) for u in sealed})
    com = TR.Table("committees", dict(rows), collections.Counter())
    answers = {"org": [_answer(u, "place", genes="B") for u in opened] + [_answer(u, "place") for u in sealed]
               + [_answer(u, "tie", genes="B;C", relation="chain") for u in opened]}
    out = RT.judge(answers, {("sequence", "org"): seq, ("committees", "org"): com}, {},
                   keys=("decided_by", "relation"))
    by = {(r["decided_by"], r["relation"], r["truth"]): r for r in out}
    assert ("place", "same", "sequence") not in by  # within one assembly sequence may not judge place
    assert by[("place", "same", "committees")]["judged"] == 40
    tie = by[("tie", "chain", "sequence")]
    assert tie["judged"] == 40 and tie["right"] == 20.0 and tie["note"] == ""


def test_the_interval_by_lineage_reads_a_tie_s_fraction():
    lo, hi = RT._lineage([(f"L{i}", 0.5) for i in range(40)], "seed")
    assert lo == hi == 0.5
