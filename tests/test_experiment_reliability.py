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
    (a, b, c), _ = _units(3)
    rows = RT.reach({"org": [_answer(a, "record"), _answer(b, "content"), _answer(c, "")]})
    by = {r["half"]: r for r in rows}
    assert set(by) == set(FO.HALVES)
    row = by["open"]
    assert (row["units"], row["record"], row["content"], row["no_answer"], row["judged_units"]) == (3, 1, 1, 1, 3)
    assert by["sealed"]["units"] == 0 and by["both"]["units"] == 3


def test_the_reach_is_split_by_the_fold_of_the_truths_that_judge_each_set(monkeypatch):
    """Retired ids by the sequence experiment's lineage, listed ids by their gene id, sealed where either listed truth
    seals it; the units seen of the sets' experiments leave the sealed half and both."""
    opened, sealed = _units(6)
    seen = {"sequence": {sealed[0]}, "recount": {sealed[3]}, "expression_twice": {sealed[4]}}
    monkeypatch.setattr(FO, "seen", lambda e, path=None: frozenset(seen.get(e, ())))
    lineages = {"org": {opened[1]: sealed[1]}}  # an open id of a sealed lineage is sealed
    molecules = TR.Table("molecules", {}, collections.Counter(), {(opened[2], 3, 9)})  # a stored fold says sealed
    expression = TR.Table("expression", {}, collections.Counter())
    answers = {"org": [_answer(u, "record") for u in (opened[0], opened[1], sealed[0], sealed[2])]
               + [_answer(u, "content", s="listed") for u in (opened[2], opened[3], sealed[3], sealed[4], sealed[5])]}
    rows = RT.reach(answers, {("molecules", "org"): molecules, ("expression", "org"): expression}, lineages)
    by = {(r["set"], r["half"]): r for r in rows}
    assert [by[("retired", h)]["units"] for h in FO.HALVES] == [1, 2, 3]
    assert (by[("retired", "sealed")]["judged_units"], by[("retired", "sealed")]["left_out_seen"]) == (2, 1)
    assert [by[("listed", h)]["content"] for h in FO.HALVES] == [1, 2, 3]
    assert by[("listed", "both")]["left_out_seen"] == 2


def test_a_sealed_units_answer_changes_nothing_in_the_published_reach(tmp_path):
    opened, sealed = _units(4)
    org = "homo_sapiens"
    before = {org: [_answer(u, "record") for u in opened + sealed]}
    after = {org: [_answer(u, "record") for u in opened + sealed[1:]] + [_answer(sealed[0], "place", genes="C")]}
    for name, answers in (("before", before), ("after", after)):
        RT.write(str(tmp_path / name), {"reach": RT.reach(answers)}, [org])
    published = [(tmp_path / n / "reach.tsv").read_text() for n in ("before", "after")]
    assert published[0] == published[1] and "\topen\t" in published[0] and "\tsealed\t" not in published[0]
    twins = [(tmp_path / n / "reach_sealed.tsv").read_text() for n in ("before", "after")]
    assert twins[0] != twins[1]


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
    assert ("place", "same", "committees", "sealed") not in by  # no committee unit of the sealed answers: no row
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


def test_a_class_on_the_sealed_half_alone_adds_no_published_row_and_no_unit_stays_in_the_twin(tmp_path):
    """A class of answer given on sealed units alone gives the open half no row of zeros; the answers of a cell with
    no unit under its truth are counted in the twin's rows alone: the published tables are the same bytes."""
    opened, sealed = _units(4)
    org = "homo_sapiens"
    rows = {(u, 3, 9): TR.Truth("one", "B", u) for u in opened + sealed}
    seq = TR.Table("sequence", rows, collections.Counter(), {(u, 3, 9) for u in sealed})
    seq.units[("NOUNIT", 3, 9)] = ("", "none")
    tables = {("sequence", org): seq}
    base = [_answer(u, "record") for u in opened]
    variants = {"a": base + [_answer(u, "record") for u in sealed],
                "b": base + [_answer(u, "content") for u in sealed] + [_answer("NOUNIT", "record")]}
    for name, answers in variants.items():
        out = RT.judge({org: answers}, tables, {}, keys=("decided_by", "relation"))
        assert all(r["no_unit"] == "" for r in out if r["half"] == "open")
        RT.write(str(tmp_path / name), {"reliability_by_kind": out}, [org])
    published = [(tmp_path / n / "reliability_by_kind.tsv").read_text() for n in variants]
    assert published[0] == published[1] and "content" not in published[0]
    twin = (tmp_path / "b" / "reliability_by_kind_sealed.tsv").read_text()
    assert "content" in twin


def test_a_withheld_unit_lies_in_no_half_of_the_reach(monkeypatch):
    """In the exercise `split`, a listed id that one truth withholds and another opens is withheld, not open."""
    (a, b), _ = _units(2)
    molecules = TR.Table("molecules", {}, collections.Counter())
    molecules.units[(a, 3, 9)] = (a, FO.WITHHELD)
    molecules.units[(b, 3, 9)] = (b, "open")
    expression = TR.Table("expression", {}, collections.Counter())
    expression.units[(a, 3, 9)] = (a, "open")
    expression.units[(b, 3, 9)] = (b, "open")
    tables = {("molecules", "org"): molecules, ("expression", "org"): expression}
    assert RT.reach_unit(_answer(a, "record", s="listed"), "org", tables, {}) == (a, FO.WITHHELD)
    monkeypatch.setattr(FO, "exercise", lambda: "split")
    monkeypatch.setattr(FO, "_drawn_sealed", lambda unit: False)
    rows = RT.reach({"org": [_answer(u, "record", s="listed") for u in (a, b)]}, tables, {})
    by = {r["half"]: r for r in rows}
    assert by["open"]["units"] == 1 and by["open"]["no_unit"] == 0


def test_a_cell_counts_its_exact_answers_and_draws_an_interval_over_the_truth_s_own_unit():
    """`right_exact` counts the units answered with the truth's gene alone (a tie holding it is not exact); the interval
    over the truth's unit draws each committee id with all its rows, beside the lineage's."""
    opened, _ = _units(40)
    ids = opened[:20]  # committee ids of the open half
    # two rows per committee id: its unit is the id, the lineage each row's own gene
    com = TR.Table("committees", {(u, 3, 9): TR.Truth("one", "B", ids[i // 2]) for i, u in enumerate(opened)},
                   collections.Counter())
    answers = {"org": [_answer(u, "place", genes="B") for u in opened[:20]]
               + [_answer(u, "place", genes="B;C") for u in opened[20:30]]
               + [_answer(u, "place", genes="C") for u in opened[30:]]}
    out = RT.judge(answers, {("committees", "org"): com}, {}, keys=("decided_by", "relation"))
    row = next(r for r in out if r["truth"] == "committees" and r["half"] == "open")
    assert (row["judged"], row["right"], row["right_exact"], row["judged_units"]) == (40, 25.0, 20, 20)
    assert isinstance(row["right_exact"], int)
    assert row["truth_unit_low"] <= row["share"] <= row["truth_unit_high"]
    lo, hi = RT._lineage([(ids[i // 2], r) for i, r in enumerate([1.0] * 20 + [0.5] * 10 + [0.0] * 10)],
                         "reliability:org:place/same:committees:truth_unit")
    assert (row["truth_unit_low"], row["truth_unit_high"]) == (round(lo, 4), round(hi, 4))
    assert [RT.exact(g, "B") for g in (["B"], ["B", "C"], ["C"], [], ["B", "B"])] == [1, 0, 0, 0, 1]
