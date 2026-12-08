"""No outcome of IDTrack in the benchmarks depends on the clock (families/adapter.py, "Budget"): the adapters and the
direct calls give no budget of seconds unless a line of a design asks one; the guard against a hang is its own class;
family E's budget design (E6) allows the three outcomes of a budget of states."""
import ast
import os
import sys
import types

import pytest

from idtrack_reproducibility.families import adapter as A
from idtrack_reproducibility.families import report as RP
from idtrack_reproducibility.families import runner as R
from idtrack_reproducibility.families import scorer as SC
from idtrack_reproducibility.families.e import adapter_e as AE
from idtrack_reproducibility.families.e import budget as B

SRC = os.path.join(os.path.dirname(__file__), "..", "src", "idtrack_reproducibility")


def _package(monkeypatch, default):
    """A stand-in `idtrack.settings` whose `SearchSettings()` has the budget of seconds `default` (or none at all)."""
    pkg = types.ModuleType("idtrack")
    settings = types.ModuleType("idtrack.settings")
    if default != "absent":
        settings.SearchSettings = lambda: types.SimpleNamespace(budget_seconds=default, budget_states=5_000_000)
    pkg.settings = settings
    monkeypatch.setitem(sys.modules, "idtrack", pkg)
    monkeypatch.setitem(sys.modules, "idtrack.settings", settings)


@pytest.mark.parametrize("default,expected", [(None, {}), (30.0, {"budget_seconds": A.NO_CLOCK}),
                                              ("absent", {"budget_seconds": A.NO_CLOCK})])
def test_the_no_clock_arguments_follow_the_package_s_own_default(monkeypatch, default, expected):
    _package(monkeypatch, default)
    assert A.no_clock() == expected


class Recorder:
    """A stand-in API that records the arguments of every call and stops it on its budget."""

    def __init__(self, budget):
        self.calls, self.budget = [], budget

    def convert(self, identifier, **kw):
        self.calls.append(kw)
        raise self.budget("stopped")

    def convert_many(self, identifiers, **kw):
        self.calls.append(kw)
        raise self.budget("stopped")


def _adapter(cls, monkeypatch, default):
    _package(monkeypatch, default)
    ad = cls.__new__(cls)
    budget = type("SearchBudgetExceededError", (Exception,), {})
    ad.gen, ad.interface, ad.timeout, ad.guard, ad.renamed, ad.label_names = "convert", "0.2", 30.0, 1800.0, {}, {}
    ad.api, ad.budget_error, ad.written_by, ad.no_clock = Recorder(budget), budget, None, A.no_clock()
    ad.organism, ad.errors = "homo_sapiens", None
    return ad


@pytest.mark.parametrize("default", [None, 30.0])
def test_no_call_through_an_adapter_passes_a_budget_of_seconds_unless_its_line_asks(monkeypatch, default):
    want = {} if default is None else {"budget_seconds": A.NO_CLOCK}
    ad = _adapter(A.Adapter, monkeypatch, default)
    (a,) = ad.ask(dict(qid="q", id="TP53", to_release=115, strategy="best"))
    assert a["outcome"] == "timeout" and {k: v for k, v in ad.api.calls[0].items() if "budget" in k} == want
    e = _adapter(AE.AdapterE, monkeypatch, default)
    e.ask(dict(qid="k", id="TP53", to_release=115, strategy="best", kwargs={"from_release": 100}))
    e.ask(dict(qid="b", id="", call="convert_many", batch=["TP53", "BRCA1"], strategy="best", pos=0))
    e.ask(dict(qid="d", id="TP53", to_release=115, strategy="best", kwargs={"budget_seconds": 1e-9}))
    seen = [{k: v for k, v in c.items() if "budget" in k} for c in e.api.calls]
    assert seen == [want, want, {"budget_seconds": 1e-9}]  # a design line's own budget stands


def test_no_direct_call_names_a_budget_of_seconds_outside_the_designs_that_ask_one():
    """A keyword `budget_seconds=` in a call, or a key in a dict, is written only by E6 and E7 (whose design asks a
    budget of seconds, or none), by E5's lines and by the adapter's own `no_clock`."""
    allowed = {"families/e/budget.py", "families/e/det.py", "families/e/gen_e.py", "families/adapter.py"}
    found = []
    for dp, _, fns in os.walk(SRC):
        for f in fns:
            if not f.endswith(".py"):
                continue
            path = os.path.join(dp, f)
            rel = os.path.relpath(path, SRC)
            for n in ast.walk(ast.parse(open(path).read())):
                named = (isinstance(n, ast.keyword) and n.arg == "budget_seconds") or (
                    isinstance(n, ast.Dict) and any(isinstance(k, ast.Constant) and k.value == "budget_seconds"
                                                    for k in n.keys))
                if named and rel not in allowed:
                    found.append(f"{rel}:{n.lineno if hasattr(n, 'lineno') else '?'}")
    assert not found, found


def test_the_guard_is_its_own_class_scored_missing_named_in_the_log_and_the_report(monkeypatch):
    ad = _adapter(A.Adapter, monkeypatch, None)

    def hang():
        raise A.QueryTimeout()
    _, fail, _ = ad._call(hang)
    assert fail["outcome"] == "guard" and "1800.0 s" in fail["error"]
    ad.gen = "d4c2dda"
    assert ad._call(hang)[1]["outcome"] == "timeout"  # d4c2dda's alarm, as it always was
    line = dict(qid="q", kind="k", expect=["G"], rule="set")
    assert SC._score_line(line, "best", dict(fail, qid="q", view="best"), None) == ("missing", fail["error"])
    logged = []
    R.name_guarded([dict(fail, qid="q", view="best"), dict(outcome="answer", qid="r")], logged.append)
    assert logged == [f"guard: q best {fail['error']}\n"]
    assert RP.guard_line({}) == "guard: 0 lines stopped by the harness's guard"
    assert RP.guard_line(dict(n_guard=2, guard={"s1": 2})).startswith("guard: 2 lines stopped by the harness's guard")


U = dict(status="converted", genes=["G1"], other_readings=[dict(graph_id="X", match="exact", reason="other_release",
                                                               genes=["G2"], releases=[90]),
                                                          dict(graph_id="Y", match="synonym", reason="other_node",
                                                               genes=["G3"], releases=[])],
         notes=[dict(code="read_at_other_release", tone="fact")])


def _unfollowed(*which):
    got = dict(U, other_readings=[dict(r, reason="not_followed", genes=[]) if r["graph_id"] in which else r
                                  for r in U["other_readings"]])
    got["notes"] = U["notes"] + [dict(code="other_reading_not_followed", tone="warning")]
    return got


def test_e6_allows_the_three_outcomes_of_a_budget_of_states_and_no_other():
    assert B.lawful(dict(U), U) == "answer"
    assert B.lawful(_unfollowed("X"), U) == "not_followed"
    assert B.lawful(dict(_unfollowed("X"), notes=U["notes"]), U) is None  # the warning is missing
    assert B.lawful(dict(U, genes=["G9"]), U) is None  # a partial or other answer
    assert B.lawful(dict(_unfollowed("X"), other_readings=U["other_readings"][:1]), U) is None
    u = ("answer", U)
    ok = {1: ("budget", None), 2: ("answer", _unfollowed("X", "Y")), 5: ("answer", _unfollowed("X")), 10: u, 20: u}
    assert B.violations(u, ok, {1e-5: ("budget", None), 30.0: ("answer", _unfollowed("Y"))}) == []
    assert B.violations(u, {1: u, 2: ("budget", None)}, {}) == ["finished_then_changed_after@1",
                                                                "answered_then_stopped_after@1"]
    assert B.violations(u, {1: ("answer", _unfollowed("X")), 2: ("budget", None)}, {}) == \
        ["answered_then_stopped_after@1"]
    assert B.violations(u, {1: ("answer", dict(U, genes=["G9"]))}, {}) == ["partial_or_other_answer@1"]
    assert B.ladder(5_000_000)[-4:] == [500_000, 1_000_000, 2_000_000, 5_000_000]


def test_e6_allows_a_reading_not_followed_where_the_full_search_lists_none():
    """The full search drops a meaning of other releases whose reading answers the answer's own genes; where the
    budget stops that reading, the answer lists it as not followed, without genes and with the warning: lawful. Fails
    if such an entry is refused, or if one with genes, one without the warning, or one beside another answer, a
    followed reading changed or a reading of U left without an entry to stand for it is allowed."""
    u0 = dict(U, other_readings=[])
    added = dict(graph_id="Z", match="exact", reason="not_followed", genes=[], releases=[95, 96])
    warn = U["notes"] + [dict(code="other_reading_not_followed", tone="warning")]
    assert B.lawful(dict(u0, other_readings=[added], notes=warn), u0) == "not_followed"
    assert B.lawful(dict(u0, other_readings=[dict(added, genes=["G2"])], notes=warn), u0) is None
    assert B.lawful(dict(u0, other_readings=[added]), u0) is None  # the warning is missing
    assert B.lawful(dict(u0, other_readings=[added], notes=warn, genes=["G9"]), u0) is None  # another answer
    # beside U's own readings: kept equal and in order, one added; a changed or a dropped reading is not lawful
    kept = U["other_readings"]
    assert B.lawful(dict(U, other_readings=kept + [added], notes=warn), U) == "not_followed"
    assert B.lawful(dict(U, other_readings=[dict(kept[0], genes=["G7"]), kept[1], added], notes=warn), U) is None
    assert B.lawful(dict(U, other_readings=[kept[1], added], notes=warn), U) is None  # X dropped, nothing for it
    # X (releases 90) stood for by an entry that lists its releases, or by one of its node and match
    assert B.lawful(dict(U, other_readings=[kept[1], dict(added, releases=[90, 95])], notes=warn), U) == "not_followed"
    assert B.lawful(dict(U, other_readings=[dict(added, graph_id="X", releases=[]), kept[1]], notes=warn), U) == \
        "not_followed"
    u, mid = ("answer", u0), ("answer", dict(u0, other_readings=[added], notes=warn))
    assert B.violations(u, {1: ("budget", None), 3: mid, 5: mid, 10: u, 20: u}, {}) == []


class _Budget(Exception):
    """The package's `SearchBudgetExceededError`, stood in."""


class _Result:
    def __init__(self, d):
        self.d = d

    def to_dict(self):
        return dict(self.d, path={"steps": []})  # the explained path, which the canonical answer leaves out


class _BudgetApi:
    """Answers by budget of states: 1 stops on the budget, 2 gives the line's answer at 2, 3 and more give U; a budget
    of seconds under 0.01 stops, any other gives U; in a batch the line's item stops on the budget."""

    def __init__(self, at_two):
        self.at_two, self.calls = at_two, 0

    def convert(self, identifier, budget_states=None, budget_seconds=None, **kw):
        self.calls += 1
        if budget_states == 1 or (budget_seconds is not None and budget_seconds < 0.01):
            raise _Budget("over")
        return _Result(self.at_two[identifier] if budget_states == 2 else U)

    def convert_many(self, ids, **kw):
        stop = types.SimpleNamespace(status="error", error=types.SimpleNamespace(type="SearchBudgetExceededError"))
        return [stop, types.SimpleNamespace(status="not_found", error=None)]


def _e6_package(monkeypatch, api):
    pkg = types.ModuleType("idtrack")
    pkg.API = types.SimpleNamespace(load=lambda link: api)
    errors, settings = types.ModuleType("idtrack.errors"), types.ModuleType("idtrack.settings")
    errors.SearchBudgetExceededError = _Budget
    settings.SearchSettings = lambda: types.SimpleNamespace(budget_states=10, budget_seconds=None)
    for name, mod in (("idtrack", pkg), ("idtrack.errors", errors), ("idtrack.settings", settings)):
        monkeypatch.setitem(sys.modules, name, mod)


def test_e6_reads_answers_that_differ_from_the_unbounded_one_and_goes_on_where_it_stopped(monkeypatch, tmp_path):
    """E6's run reads every bounded answer as the canonical dict it judges (`lawful`): a line whose answers under the
    budgets are the error, U's own answer with a reading not followed, and U is lawful; a line with another answer at
    a budget is a violation. Fails if an answer reaches the rule as its digest (the run then stops at the first
    bounded answer that differs from U), or if a run that finds its rows asks those lines again."""
    import gzip
    import json
    from idtrack_reproducibility import words as W
    from idtrack_reproducibility.families import common as C
    api = _BudgetApi({"lawful": _unfollowed("X"), "unlawful": dict(U, genes=["G9"])})
    _e6_package(monkeypatch, api)
    picked = [dict(family="f", qid=q, id=q, seconds=1.0, kw=dict(to_release=115)) for q in ("lawful", "unlawful")]
    monkeypatch.setattr(B, "slowest", lambda run, family, organism: picked)
    monkeypatch.setattr(A, "link_graph", lambda graph, out: str(tmp_path / "graph.pickle"))
    monkeypatch.setattr(W, "interface", lambda clone: "0.2")
    monkeypatch.setattr(C, "git_commit", lambda clone: ("c0ffee", False))
    a = types.SimpleNamespace(clone=str(tmp_path), graph=str(tmp_path / "graph.pickle"), out=str(tmp_path / "out"),
                              sources=["f=run"], organism="o")
    B.run(a)
    with gzip.open(tmp_path / "out" / "e6" / "lines.jsonl.gz", "rt") as fh:
        rows = {r["qid"]: r for r in map(json.loads, fh)}
    assert rows["lawful"]["violations"] == []
    assert rows["lawful"]["states"] == {"1": "budget", "2": "not_followed", "3": "answer", "5": "answer",
                                        "10": "answer"}
    assert rows["lawful"]["unbounded"][1] == B.stored(("answer", B.canonical(_Result(U))))[1]
    assert rows["unlawful"]["violations"] == ["partial_or_other_answer@2"] and rows["unlawful"]["states"]["2"] == \
        "other_answer"
    assert B._kind(("answer", B.canonical(_Result(U))), ("answer", B.canonical(_Result(U)))) == "answer"
    asked, report = api.calls, (tmp_path / "out" / "e6_report.tsv").read_text()
    B.run(a)  # every line's row is there: nothing is asked again, and the report is the same
    assert api.calls == asked and (tmp_path / "out" / "e6_report.tsv").read_text() == report
