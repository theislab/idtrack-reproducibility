"""Experiment `tools`: the followed service, the fold, the blocks, the converter's rules and the validator's rule, on
small invented cases (no data needed)."""
import collections
import types

import pytest

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.tools import classes as K
from idtrack_reproducibility.experiments.tools import follow as FW
from idtrack_reproducibility.experiments.tools import record as RC
from idtrack_reproducibility.experiments.tools import routes as RT
from idtrack_reproducibility.families.g import likeforlike as GL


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


def test_lineage_unit_is_the_smallest_id_joined_by_events(monkeypatch):
    succ = {1: {"B": {"A"}}, 2: {"C": {"B", None}}, 3: {"X": {None}}}
    truth = types.SimpleNamespace(succ=succ, present={"A": {1}, "B": {1}, "C": {1}, "X": {1}, "Y": {1}},
                                  sessions={s: dict(old_release=str(80 + s), new_release=str(81 + s))
                                            for s in (1, 2, 3)})
    monkeypatch.setattr(FO, "drawn_pairs", lambda organism: [("B", "A"), ("C", "B"), ("C", None), ("X", None)])
    u = RC.lineage_units("made", truth)
    assert u["A"] == u["B"] == u["C"] == "A" and u["X"] == "X" and u["Y"] == "Y"


def test_blocks():
    assert K.block({"task": "a", "from_release": 80, "to_release": GL.TARGET}) == "history"
    assert K.block({"task": "b", "from_release": GL.TARGET, "to_release": GL.TARGET}) == "no_history"
    assert K.block({"task": "c", "from_release": 90, "to_release": 90}) == "at_earlier_release"
    assert K.block({"task": "e", "source_stratum": "c3_secondary_held"}) == "history"
    assert K.block({"task": "e", "source_stratum": "c3_secondary"}) == "no_history"
    assert K.kind({"task": "c", "from_release": 90, "to_release": GL.TARGET}) == "name_earlier"


def test_a_line_asked_to_gs_release_is_no_question_of_an_earlier_release_whatever_the_target(monkeypatch):
    """The blocks read the release G's lines are asked to, not the shared target."""
    from idtrack_reproducibility import target as TG
    g = GL.TARGET
    for target in (g, g + 1):
        monkeypatch.setattr(TG, "TARGET", target)
        assert K.block({"task": "b", "from_release": g, "to_release": g}) == "no_history"
        assert K.block({"task": "c", "from_release": g - 5, "to_release": g - 5}) == "at_earlier_release"
        assert K.kind({"task": "c", "from_release": g, "to_release": g}) == "name_current"


def test_a_line_whose_truth_differs_at_rests_release_is_left_out_for_every_route_whatever_the_target(monkeypatch):
    """G's lines are asked to G's release and every route answers at REST's: a line asked to G's release that G's
    like-for-like table at REST's release holds unequal is left out of every route and counted, whatever the shared
    target is; a line asked at its own release is kept."""
    from idtrack_reproducibility import target as TG
    from idtrack_reproducibility.experiments.tools import common as E
    from idtrack_reproducibility.experiments.tools import lines as LN
    from idtrack_reproducibility.experiments.tools import score as SC
    from idtrack_reproducibility.families.g import report as GR
    from idtrack_reproducibility.harness import make_queries as MQ

    g = GL.TARGET
    lines = [dict(qid="q1", id="ENSG01", task="a", from_release=80, to_release=g),
             dict(qid="q2", id="ENSG02", task="a", from_release=80, to_release=g),
             dict(qid="q3", id="ENSG03", task="b", from_release=g, to_release=g),
             dict(qid="q4", id="ENSG04", task="b", from_release=90, to_release=90)]
    table = {RT.REST_RELEASE: {"q1": (True, "equal"), "q2": (False, "walk differs: another successor"),
                               "q3": (True, "equal")}}
    monkeypatch.setattr(LN, "id_lines", lambda organism: lines)
    monkeypatch.setattr(RT, "posed", lambda ls, organism: ls)
    monkeypatch.setattr(GR, "likeforlike", lambda organism: table)

    class Stop(Exception):
        pass

    def truth(*a, **k):
        raise Stop

    monkeypatch.setattr(MQ, "Truth", truth)
    routes = ("rest_one", "walk", "idtrack_v_inferred")
    info = {q["qid"]: dict(lineage=q["id"], fold="open", region="primary", tier="", tier2_genes="") for q in lines}
    for target in (g + 1, g):
        monkeypatch.setattr(TG, "TARGET", target)
        monkeypatch.setattr(E, "TARGET", target)
        said = []
        with pytest.raises(Stop):
            SC.score_organism("homo_sapiens", "v", log=lambda *x: said.append(" ".join(map(str, x))))
        assert said == [f"homo_sapiens 4 lines; 1 left out by the rule of equal truth at {RT.REST_RELEASE}"]
        keep, left = SC.equal_truth(lines, "homo_sapiens")
        assert keep == dict(q1=True, q2=False, q3=True, q4=True) and left == {"q2": "walk differs"}
        rows = [SC._row("homo_sapiens", r, q, "right", "", [], None, {}, keep, left, info) for r in routes for q in lines]
        assert sorted((r["route"], r["qid"], r["left_out"]) for r in rows if not r["kept"]) == \
            [(r, "q2", "walk differs") for r in sorted(routes)]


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


def test_every_route_the_score_scores_is_declared_with_its_sources():
    """`score_organism` scores the routes of `score.ROUTES` (and IDTrack's, classed by name) and no other, and a table
    classes the route of every row when it is written (`routes.sealed`): each route scored is declared with its
    sources, none of them is composed, and no route is declared that is not scored. A route added without its sources
    fails here, before any table is written."""
    from idtrack_reproducibility.experiments.tools import score as SC

    assert {"rest_one", "walk", "hca_rule", "geneslator"} <= set(SC.ROUTES)
    for route in SC.ROUTES:
        assert not RT.sealed(route), route
    assert set(RT.ROUTE_SOURCES) == set(SC.ROUTES)
    made = types.SimpleNamespace(lines=[{"qid": "q1", "id": "ENSG01"}], geneslator=None)
    assert set(SC.ROUTES["nothing"](made)) == {"q1"} and SC.ROUTES["geneslator"](made) is None


def test_tables_give_three_halves_leave_out_the_seen_and_publish_no_held_out_row_of_idtrack(tmp_path):
    import pandas as pd

    from idtrack_reproducibility.experiments.tools import blocks as BL
    from idtrack_reproducibility.experiments.tools import score as SC

    opens = [f"ENSG{i:011d}" for i in range(300) if FO.fold(f"ENSG{i:011d}") == "open"][:2]
    seals = [f"ENSG{i:011d}" for i in range(300) if FO.fold(f"ENSG{i:011d}") == "sealed"][:2]
    seen = sorted(FO.seen("tools"))[0]
    units = opens + seals + [seen]
    rows = []
    for route, kinds in (("idtrack_v_inferred", ["right", "wrong_other", "right", "right", "right"]),
                         ("idtrack_v_recorded", ["right", "right", "right", "wrong_nothing", "right"]),
                         ("rest_followed", ["wrong_other", "right", "right", "right", "right"])):
        for i, (u, k) in enumerate(zip(units, kinds)):
            rows.append(dict(organism="homo_sapiens", route=route, qid=f"q{i}", unit=u, fold=FO.fold(u), kept=True,
                             kind=k, outcome="right" if k == "right" else "wrong", subset="a1+astar", task="a",
                             tier="transcript", region="primary", tier2_genes="G1",
                             got="G1" if k == "right" else "", reason="r"))
    df = pd.DataFrame(rows)
    s = SC.summarise(df, ["organism", "route", "subset"], 10)
    i = s[s.route == "idtrack_v_inferred"].set_index("half")
    assert i["lines"].tolist() == [2, 2, 4] and i["right"].tolist() == [1, 2, 3]
    assert i["judged_units"].tolist() == [2, 2, 4] and i["seen_left_out"].tolist() == [0, 1, 1]
    SC.write_halves(s, str(tmp_path / "followed.tsv"))
    pub = pd.read_csv(tmp_path / "followed.tsv", sep="\t")
    twin = pd.read_csv(tmp_path / "followed_sealed.tsv", sep="\t")
    assert set(pub[pub.route.str.startswith("idtrack")].half) == {"open"}
    assert set(pub[pub.route == "rest_followed"].half) == {"open", "sealed", "both"}
    assert set(twin.half) == {"sealed", "both"} and "rest_followed" in set(twin.route)
    p = SC.paired(df, "idtrack_v_inferred", 10)
    assert set(p.half) == {"open", "sealed", "both"}
    assert p.set_index(["route", "half"]).loc[("rest_followed", "sealed"), "lines"] == 2
    SC.write_halves(p, str(tmp_path / "paired.tsv"))
    assert set(pd.read_csv(tmp_path / "paired.tsv", sep="\t").half) == {"open"}
    a = SC.adds(df, "v")
    assert set(a.half) == {"open", "sealed", "both"}
    t = SC.tiers(df.assign(route=df.route.replace({"rest_followed": "walk"})), "v")
    assert set(t[t.route.isna()].half) == {"both"} and set(t[t.route.notna()].half) == {"open", "sealed", "both"}
    SC.write_halves(t, str(tmp_path / "tiers.tsv"))
    pt = pd.read_csv(tmp_path / "tiers.tsv", sep="\t")
    assert set(pt[pt.route.fillna("").str.startswith("idtrack")].half) == {"open"}
    # the blocks: a held-out row of the published table keeps the tools' columns and drops IDTrack's
    blocks = pd.DataFrame(dict(organism="homo_sapiens", half=["open", "sealed", "both"], right=[1, 2, 3],
                               idtrack_right=[4, 5, 6]))
    own = pd.DataFrame(dict(organism="homo_sapiens", half=["open", "sealed", "both"], right=[4, 5, 6]))
    BL.write_blocks(blocks, own, str(tmp_path))
    b = pd.read_csv(tmp_path / "blocks.tsv", sep="\t")
    assert b.right.tolist() == [1, 2, 3] and b.idtrack_right.isna().tolist() == [False, True, True]
    assert pd.read_csv(tmp_path / "blocks_sealed.tsv", sep="\t").idtrack_right.tolist() == [5, 6]
    assert set(pd.read_csv(tmp_path / "blocks_idtrack.tsv", sep="\t").half) == {"open"}


def test_the_steps_that_read_idtracks_outcomes_are_made_again_with_the_package():
    # `score` reads IDTrack's routes; `blocks` reads IDTrack's outcomes on family G's lines
    from idtrack_reproducibility.experiments.tools import steps as ST
    assert {s.name for s in ST.STEPS if s.package} >= {"idtrack_routes", "score", "blocks"}


def test_the_cost_of_a_repeat_is_written_and_not_published():
    from idtrack_reproducibility.experiments.tools import steps as ST

    repeat = next(s for s in ST.STEPS if s.name == "repeat")
    for name in ("tables/repeat_cost.tsv", "tables/repeat_cost_hosts.tsv"):
        assert name in repeat.writes and name not in ST.PUBLISH


def test_the_fixed_sample_is_written_whole_and_never_again(tmp_path):
    """The seeded sample is kept for good: written whole under its name or not at all, never replaced; a manifest left
    by a run that stopped before the sample is written again with it."""
    import json
    import os

    import pytest

    from idtrack_reproducibility import rawfile
    from idtrack_reproducibility.experiments.tools import repeat as RP
    groups = {("t", "o", "e"): [("g", "t", "1", "o", f"r{i}", "") for i in range(20)]}
    (tmp_path / "sample_v1.manifest.json").write_text("{}")  # a run stopped after the manifest
    RP.write_sample(str(tmp_path), groups, 0.1, 7)
    body = (tmp_path / "sample_v1.tsv").read_bytes()
    assert body.count(b"\n") == 3  # the header and a tenth of 20
    man = json.loads((tmp_path / "sample_v1.manifest.json").read_text())
    assert man["requests"] == 2 and man["seed"] == 7
    with pytest.raises(rawfile.Taken):
        RP.write_sample(str(tmp_path), groups, 0.5, 8)  # the sample is fixed: never replaced
    assert (tmp_path / "sample_v1.tsv").read_bytes() == body
    assert sorted(os.listdir(tmp_path))[:2] == ["sample_v1.manifest.json", "sample_v1.tsv"]


def test_no_command_of_the_lane_defaults_to_a_version_of_idtrack(monkeypatch):
    """The version whose answers a command reads is asked (the step passes `{label}`), never a default that names a
    version: tools' score refuses to run without it, and no module of these experiments holds such a default."""
    import glob
    import os
    import re

    from idtrack_reproducibility.experiments.tools import score as TS

    asked = []
    monkeypatch.setattr(TS, "score_organism", lambda o, v, log=None: asked.append(v) or 1 / 0)
    with pytest.raises(SystemExit):
        TS.main(["--organisms", "homo_sapiens"])
    assert asked == [] and not re.search(r"\d+\.\d+\.\d+", TS.__doc__.split("\n\n")[1])
    here = os.path.dirname(os.path.dirname(TS.__file__))
    for n in ("contests", "sequence", "tools", "portal", "joins", "reliability"):
        for p in glob.glob(os.path.join(here, n, "*.py")):
            text = open(p).read()
            assert not re.search(r"default=[\"'](?:git-[0-9a-f]{7}|\d+\.\d+\.\d+)", text), p


def test_the_record_of_gs_sets_names_every_table_that_score_and_blocks_write():
    """The record of family G's sets beside the tools' tables (`families/g/sets_read.py`) names the tables from
    `written.py`, which the declaration of `score` and `blocks` writes from too: every table either step writes from
    G's lines, and nothing else."""
    from idtrack_reproducibility.experiments.tools import steps as ST
    from idtrack_reproducibility.families.g import sets_read as SR
    for step in ("score", "blocks"):
        writes = next(s.writes for s in ST.STEPS if s.name == step)
        tables = sorted({w.rsplit("/", 1)[1] for w in writes if w.startswith("tables/") and not w.endswith(".sets.json")})
        assert SR.WRITERS[f"tools {step}"][2]() == tables
