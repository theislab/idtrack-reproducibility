"""The reach and the reliability tables on made-up answers and truths: the matrix decides which truth judges which
class, a tie scores by the one rule, each truth on three halves of its own fold."""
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


def test_reliability_by_truth_on_three_halves_with_the_one_scoring_rule(monkeypatch):
    """Each class and truth on the open half, the sealed half without the units seen and both, with judged units."""
    opened, sealed = _units(40)
    monkeypatch.setattr(FO, "seen", lambda e, path=None: frozenset(sealed[:5]) if e == "sequence" else frozenset())
    rows = {(u, 3, 9): TR.Truth("one", "B", u) for u in opened}
    rows.update({(u, 3, 9): TR.Truth("one", "C", u, half="sealed") for u in sealed})
    seq = TR.Table("sequence", rows, collections.Counter(), {(u, 3, 9) for u in sealed})
    com = TR.Table("committees", {(u, 3, 9): TR.Truth("one", "B", u) for u in opened}, collections.Counter())
    answers = {"org": [_answer(u, "place", genes="B") for u in opened] + [_answer(u, "place") for u in sealed]
               + [_answer(u, "tie", genes="B;C", relation="chain") for u in opened + sealed]}
    out = RT.judge(answers, {("sequence", "org"): seq, ("committees", "org"): com}, {},
                   keys=("decided_by", "relation"))
    by = {(r["decided_by"], r["relation"], r["truth"], r["half"]): r for r in out}
    assert ("place", "same", "sequence", "open") not in by  # within one assembly sequence may not judge place
    assert by[("place", "same", "committees", "open")]["judged"] == 40
    assert by[("place", "same", "committees", "sealed")]["judged"] == 0  # no committee truth of the sealed units
    tie = {h: by[("tie", "chain", "sequence", h)] for h in FO.HALVES}
    assert (tie["open"]["judged"], tie["open"]["right"], tie["open"]["judged_units"]) == (40, 20.0, 40)
    assert (tie["sealed"]["judged"], tie["sealed"]["right"], tie["sealed"]["left_out_seen"]) == (35, 17.5, 5)
    assert (tie["both"]["judged"], tie["both"]["judged_units"], tie["both"]["left_out_seen"]) == (75, 75, 5)
    assert tie["open"]["note"] == ""


def test_the_published_tables_hold_the_open_half_alone(tmp_path, monkeypatch):
    import csv

    from idtrack_reproducibility.experiments.contests import contest as CT

    monkeypatch.setattr(FO, "developed_on", lambda o: o == "org")
    rows = [dict(organism="org", truth="sequence", half=h, judged=1) for h in FO.HALVES]
    path = str(tmp_path / "reliability.tsv")
    CT.write_twins(path, rows, ["org"])
    with open(path) as f:
        assert [r["half"] for r in csv.DictReader(f, delimiter="\t")] == ["open"]
    with open(path[:-4] + "_sealed.tsv") as f:
        assert [r["half"] for r in csv.DictReader(f, delimiter="\t")] == ["sealed", "both"]


def test_the_interval_by_lineage_reads_a_tie_s_fraction():
    lo, hi = RT._lineage([(f"L{i}", 0.5) for i in range(40)], "seed")
    assert lo == hi == 0.5
