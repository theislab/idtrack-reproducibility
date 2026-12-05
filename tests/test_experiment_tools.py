"""Experiment `tools`: the followed service, the fold, the blocks, the converter's rules and the validator's rule, on
small invented cases (no data needed)."""
import collections
import types

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.tools import classes as K
from idtrack_reproducibility.experiments.tools import follow as FW
from idtrack_reproducibility.experiments.tools import record as RC
from idtrack_reproducibility.experiments.tools import routes as RT


def rec(i, current, reps=()):
    return {"id": i, "is_current": "1" if current else "", "possible_replacement": [{"stable_id": r, "score": 0.9}
                                                                                    for r in reps]}


def test_chase_follows_every_replacement_to_the_current_ids():
    recs = {"A": rec("A", False, ["B", "C"]), "B": rec("B", False, ["D"]), "C": rec("C", True), "D": rec("D", True),
            "E": rec("E", False)}
    cur, dead, missing, levels = FW.chase("A", recs)
    assert cur == {"C", "D"} and not dead and not missing and levels == 3
    assert FW.chase("E", recs)[:2] == (set(), {"E"})
    assert FW.chase("Z", recs)[2] == {"Z"}


def test_chase_ends_on_a_cycle():
    recs = {"A": rec("A", False, ["B"]), "B": rec("B", False, ["A"])}
    cur, dead, missing, levels = FW.chase("A", recs)
    assert cur == set() and levels == 2


def test_open_ids_are_the_replacements_not_yet_asked():
    recs = {"A": rec("A", False, ["B", "C"]), "C": rec("C", True)}
    assert FW.open_ids(recs, {"A", "C"}) == {"B"}
    assert FW.open_ids(recs, {"A", "B", "C"}) == set()


def test_fold_is_fixed_by_the_unit():
    assert FO.fold("ENSG00000000003") in ("open", "sealed")
    assert FO.fold("ENSG00000000003") == FO.fold("ENSG00000000003")
    folds = collections.Counter(FO.fold(f"ENSG{i:011d}") for i in range(2000))
    assert 800 < folds["sealed"] < 1200


def test_lineage_unit_is_the_smallest_id_joined_by_events():
    succ = {1: {"B": {"A"}}, 2: {"C": {"B", None}}, 3: {"X": {None}}}
    truth = types.SimpleNamespace(succ=succ, present={"A": {1}, "B": {1}, "C": {1}, "X": {1}, "Y": {1}},
                                  sessions={s: dict(old_release=str(80 + s)) for s in (1, 2, 3)})
    u = RC.lineage_units(truth)
    assert u["A"] == u["B"] == u["C"] == "A" and u["X"] == "X" and u["Y"] == "Y"


def test_blocks():
    assert K.block({"task": "a", "from_release": 80, "to_release": K.TARGET}) == "history"
    assert K.block({"task": "b", "from_release": K.TARGET, "to_release": K.TARGET}) == "no_history"
    assert K.block({"task": "c", "from_release": 90, "to_release": 90}) == "at_earlier_release"
    assert K.block({"task": "e", "source_stratum": "c3_secondary_held"}) == "history"
    assert K.block({"task": "e", "source_stratum": "c3_secondary"}) == "no_history"
    assert K.kind({"task": "c", "from_release": 90, "to_release": K.TARGET}) == "name_earlier"


def test_documented_uses_are_read():
    assert K.claims("ensembl_rest", "old_id")
    assert not K.claims("biomart", "old_id")
    assert K.claims("biomart", "name_at_earlier") and not K.claims("biomart", "name_earlier")


class FakeTruth:
    """Three sessions taking effect at 101, 102, 103; target 103."""

    def __init__(self, succ, current):
        self.T, self.succ = 103, collections.defaultdict(lambda: collections.defaultdict(set))
        for s, rows in succ.items():
            for o, ns in rows.items():
                self.succ[s][o] = set(ns)
        self.genes = {103: {g: {} for g in current}}
        self.present = {g: {103} for g in current}
        self.eff = {1: 101, 2: 102, 3: 103}

    def sessions_between(self, a, b):
        return [s for s in (1, 2, 3) if a < self.eff[s] <= b]


def test_converter_best_keeps_the_best_scored_branch():
    truth = FakeTruth({1: {"A": {"B", "C"}}}, current={"B", "C"})
    scores = {1: {"A": {"B": 0.9, "C": 0.4}}, 2: {}, 3: {}}
    out = RT.converter_best([{"qid": "q", "id": "A", "from_release": 100}], truth, scores)
    assert out["q"]["got"] == ["B"]


def test_hca_rule_keeps_one_successor_and_skips_score_zero():
    truth = FakeTruth({}, current={"C", "D"})
    events = [("A", "B", 1, 0.8), ("B", "C", 2, 0.7), ("X", "D", 1, 0.0)]
    out = RT.hca_rule([{"qid": "a", "id": "A"}, {"qid": "x", "id": "X"}, {"qid": "c", "id": "C"}], truth, events)
    assert out["a"]["got"] == ["C"] and out["x"]["got"] == [] and out["c"]["got"] == ["C"]
