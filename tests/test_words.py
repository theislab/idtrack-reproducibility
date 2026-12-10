"""IDTrack's words across its interfaces (`words`), the adapter's asking of a tree of 0.2.0's interface, the writer of
the families' identifiers and the record's own answer (`families.record_answer`), on invented results (no IDTrack)."""
import json

import pytest

from idtrack_reproducibility import words as W
from idtrack_reproducibility.families import adapter as A
from idtrack_reproducibility.families import asked as ASK
from idtrack_reproducibility.families import record_answer as RA
from idtrack_reproducibility.families.e import adapter_e as AE


class Range:
    def __init__(self, first, last=None):
        self.first, self.last = first, first if last is None else last
        self.release = self.first if self.first == self.last else None

    def __str__(self):
        return str(self.first) if self.release is not None else f"{self.first}-{self.last}"

    def __iter__(self):
        return iter(range(self.first, self.last + 1))


class Cand:
    def __init__(self, gene, target=None, best=True):
        self.gene, self.target, self.best = gene, target or gene, best
        self.entry_gene, self.bridges, self.bridge_gap, self.score, self.path, self.final_path = gene, 0, 0, 1.0, (), ()


class Result02:
    """A result of IDTrack 0.2.0's interface (the fields the benchmarks read)."""

    def __init__(self, status="converted", genes=("G1.1",), read_at=Range(100), fallback=False, notes=(),
                 record=None, final_database=None, no_target=False):
        self.status, self.match, self.graph_id, self.tie = status, "exact", "x", len(genes) > 1
        self.candidates = tuple(Cand(g) for g in genes)
        self.read_at, self.read_at_fallback, self._notes = read_at, fallback, tuple(notes)
        self.final_database, self.no_target, self.alternative_locus_genes = final_database, no_target, ()
        self.path, self.error = None, None
        self.from_databases, self.decided_by, self.other_readings = (), None, ()
        if record is not None:
            self.record_answer = record

    def view(self, strategy="best"):
        return tuple(c for c in self.candidates if c.best) if strategy == "best" else self.candidates

    def targets(self, strategy="best"):
        return tuple(dict.fromkeys(c.target for c in self.view(strategy)))

    def note_codes(self):
        return self._notes

    def to_dict(self):
        return {"status": self.status}


class Result01(Result02):
    """A result of the 0.1 interface: `from_release`, `from_release_fallback`, `reasons`."""

    def __init__(self, status="converted", genes=("G1.1",), from_release=100, fallback=False, reasons=()):
        super().__init__(status=status, genes=genes)
        del self.read_at, self.read_at_fallback
        self.from_release, self.from_release_fallback, self.reasons = from_release, fallback, tuple(reasons)
        self.reason = self.reasons[0] if self.reasons else None


class Api02:
    """A loaded API of 0.2.0's interface; `written_by` only when the engine takes it."""

    def __init__(self, result):
        self.result, self.calls = result, []

    def convert(self, identifier, from_release=None, to_release=None, to_database=None, from_database=None,
                explain=False, inference=True, budget_states=None, budget_seconds=None):
        self.calls.append(dict(identifier=identifier, from_release=from_release, to_release=to_release,
                               to_database=to_database, inference=inference))
        return self.result


class Api02Writer(Api02):
    def convert(self, identifier, from_release=None, to_release=None, to_database=None, from_database=None,
                explain=False, inference=True, budget_states=None, budget_seconds=None, written_by="infer"):
        self.calls.append(dict(identifier=identifier, to_database=to_database, inference=inference, written_by=written_by))
        return self.result


class Api01:
    def convert(self, identifier, from_release=None, to_release=None, final_database=None, allow_bridges=True):
        return None


def test_a_stored_status_of_0_1_reads_as_today_s_word():
    """Fails if a stored `no_conversion` (trees up to 0.1.3) is not read as 0.2.0's `unresolved`, or another word moves."""
    assert W.status("no_conversion") == "unresolved"
    assert W.status("unconverted_no_conversion") == "unconverted_unresolved"
    assert W.status("unconverted_ambiguous") == "unconverted_tie" and W.status("ambiguous") == "tie"
    assert W.status("unconverted_tie") == "unconverted_tie"
    for word in ("unresolved", "converted", "tie", "no_target", "not_found", "unknown_version", "error", None):
        assert W.status(word) == word


def test_arguments_are_named_as_the_interface_asked_names_them():
    """A stored line's 0.1 names reach a 0.2 tree as 0.2's, and 0.2's names reach a 0.1 tree as 0.1's; others stay."""
    old = dict(final_database="HGNC Symbol", allow_bridges=False, from_release=75)
    new = dict(to_database="HGNC Symbol", inference=False, from_release=75)
    assert W.arguments(old, "0.2") == new and W.arguments(new, "0.2") == new
    assert W.arguments(new, "0.1") == old and W.arguments(old, "0.1") == old
    with pytest.raises(ValueError):
        W.arguments(old, "0.3")


def test_the_interface_of_a_checkout_and_of_a_loaded_api(tmp_path):
    (tmp_path / "idtrack").mkdir()
    (tmp_path / "idtrack" / "results.py").write_text("class ConversionResult:\n    pass\n")
    assert W.interface(str(tmp_path)) == "0.1"
    (tmp_path / "idtrack" / "results.py").write_text("class ConversionTable:\n    pass\n")
    assert W.interface(str(tmp_path)) == "0.2"
    assert W.interface_of(Api02(None)) == "0.2" and W.interface_of(Api01()) == "0.1"
    assert W.takes(Api02Writer(None), "written_by") and not W.takes(Api02(None), "written_by")


def test_a_result_of_either_interface_is_read_alike():
    """The release read, the fallback and the note codes of a 0.2 result and of a 0.1 result with the same content."""
    new, old = Result02(read_at=Range(98), fallback=True, notes=("read_at_another_release",)), \
        Result01(from_release=98, fallback=True, reasons=("read_at_another_release",))
    assert W.read_at(new, "0.2") == W.read_at(old, "0.1") == 98
    assert W.fallback(new, "0.2") is W.fallback(old, "0.1") is True
    assert W.notes(new, "0.2") == W.notes(old, "0.1") == ("read_at_another_release",)
    assert W.read_at_range(new, "0.2") is None
    wide = Result02(read_at=Range(74, 75))
    assert W.read_at(wide, "0.2") is None and W.read_at_range(wide, "0.2") == "74-75"
    assert W.notes_of({"reason": "not_in_graph"}) == ["not_in_graph"] and W.notes_of({"notes": ["a", "b"]}) == ["a", "b"]
    assert W.notes_of({}) == [] and W.notes_of(None) == []


def test_the_corpus_writes_0_2_s_words_as_the_reference_did():
    x = {"to_database": "HGNC Symbol", "rows": [["A", "unresolved"], ["B", "unconverted_unresolved"]], "n": 1}
    assert W.in_0_1_words(x) == {"final_database": "HGNC Symbol", "rows": [["A", "no_conversion"],
                                                                         ["B", "unconverted_no_conversion"]], "n": 1}


def test_record_answer_is_read_from_the_forms_the_field_may_take():
    """None without the field; the targets of a nested result; the targets, else the genes, of candidates; ids."""
    assert W.record_answer(Result02()) is None
    assert W.record_answer(Result02(record=Result02(genes=("G2.1", "G3.1")))) == ["G2.1", "G3.1"]
    assert W.record_answer(Result02(record=(Cand("G4.1"),))) == ["G4.1"]
    assert W.record_answer(Result02(record=("G5.1", "G5.1"))) == ["G5.1"]
    assert W.record_answer(Result02(record=())) == []


def adapter(api, interface="0.2"):
    ad = A.Adapter.__new__(A.Adapter)
    ad.gen, ad.interface, ad.timeout, ad.renamed, ad.label_names = "convert", interface, 30.0, {}, {}
    ad.api, ad.budget_error, ad.no_clock, ad.guard = api, type("Budget", (Exception,), {}), {}, A.GUARD_SECONDS
    ad.written_by = W.FAMILIES_WRITTEN_BY if W.takes(api, "written_by") else None
    return ad


def test_a_0_2_tree_is_asked_a_line_s_database_as_to_database_and_read_in_the_record_s_columns():
    """Fails if the line's `final_database` reaches a 0.2 tree under its 0.1 name, or the answer row's status, release,
    fallback and flags differ from a 0.1 tree's for the same result."""
    api = Api02(Result02(status="unresolved", genes=(), read_at=Range(80), fallback=True))
    line = dict(qid="q", id="X", from_release=80, to_release=115, final_database=None, strategy="both")
    rows = adapter(api).ask(line)
    assert api.calls == [dict(identifier="X", from_release=80, to_release=115, to_database=None, inference=True)]
    assert [r["view"] for r in rows] == ["best", "all"]
    r = rows[0]
    assert (r["status"], r["from_release"], r["fallback"], r["got"]) == ("unresolved", 80, True, [])
    assert r["flags"] == dict(no_corresponding=False, no_conversion=True, no_target=False)
    api = Api02(Result02(genes=("G1.1",), final_database="HGNC Symbol"))
    rows = adapter(api).ask(dict(qid="q", id="X", to_release=115, final_database="HGNC Symbol"))
    assert api.calls[0]["to_database"] == "HGNC Symbol" and rows[0]["got"] == ["G1.1"]


def test_the_families_are_asked_as_the_annotation_where_the_engine_takes_a_writer():
    api = Api02Writer(Result02())
    adapter(api).ask(dict(qid="q", id="X", to_release=115))
    assert api.calls[0]["written_by"] == "annotation"
    ad = AE.AdapterE.__new__(AE.AdapterE)
    ad.interface, ad.written_by = "0.2", "annotation"
    kw = ad._kwargs(dict(call="convert", kwargs={"allow_bridges": False, "final_database": "MGI Symbol"}))
    assert kw == dict(inference=False, to_database="MGI Symbol", written_by="annotation")
    assert "written_by" not in ad._kwargs(dict(call="infer_source"))
    assert ad._kwargs(dict(call="convert", kwargs={"written_by": "authority"}))["written_by"] == "authority"


def test_a_call_the_tree_removed_is_not_asked(tmp_path):
    """`removed_calls` reads the checkout: a call of `REMOVED_CALLS` whose method its API no longer defines. Fails if
    a line of a call the tree still has is left out (infer_source before the dating lands), or one it lost is asked."""
    (tmp_path / "idtrack").mkdir()
    api = tmp_path / "idtrack" / "api.py"
    api.write_text("class API:\n    def convert(self):\n        pass\n    def infer_source(self, x):\n        pass\n")
    assert W.removed_calls(str(tmp_path)) == {"classify"}
    api.write_text("class API:\n    def convert(self):\n        pass\n    def date_list(self, x):\n        pass\n")
    assert W.removed_calls(str(tmp_path)) == {"classify", "infer_source"}
    api.write_text("class API:\n    def classify(self):\n        pass\n    def infer_source(self):\n        pass\n")
    assert W.removed_calls(str(tmp_path)) == frozenset()
    assert W.removed_calls(str(tmp_path / "nothing")) == frozenset()
    assert AE.asked_on(dict(call="classify"), "convert", str(tmp_path))
    api.write_text("class API:\n    def convert(self):\n        pass\n")
    assert not AE.asked_on(dict(call="infer_source"), "convert", str(tmp_path))
    assert not AE.asked_on(dict(call="classify"), "convert", str(tmp_path))
    assert AE.asked_on(dict(call="convert"), "convert", str(tmp_path))
    assert not AE.asked_on(dict(call="convert", generations=["d4c2dda"]), "convert")


def test_a_line_of_source_inference_is_asked_through_the_dating_where_the_dating_answers_it(tmp_path):
    """`asked_call`: on a tree that dates lists and has no source inference, a line of `infer_source` whose only
    argument is the mode `release` or `assembly`, and whose truth is no error of that call, is asked through
    `date_list`; every other line of a removed call is not asked; a tree that has the call is asked it. The rule reads
    the line's own fields. Fails if such a line is left out, or if a line whose question only the removed call has
    (another mode, a switch, an expected error, no mode) is asked of the dating."""
    (tmp_path / "idtrack").mkdir()
    api, tree = tmp_path / "idtrack" / "api.py", str(tmp_path)
    infer = dict(call="infer_source", batch=["A"], kwargs={"mode": "release"})
    api.write_text("class API:\n    def convert(self):\n        pass\n    def date_list(self, x):\n        pass\n")
    assert ASK.asked_call(infer, tree) == "date_list"
    assert ASK.asked_call(dict(infer, kwargs={"mode": "assembly"}, open="a valid mode"), tree) == "date_list"
    not_answered = [dict(infer, kwargs={"mode": "complete"}), dict(infer, kwargs={"mode": "assembly_release"}),
                    dict(infer, kwargs={"mode": "release", "report_only_winner": True}), dict(infer, kwargs={}),
                    dict(call="infer_source", batch=[]), dict(infer, kwargs={"mode": None}), dict(infer, kwargs={"mode": 1}),
                    dict(infer, expect_error="UnknownIdentifierError"), dict(call="classify", kwargs={"mode": "release"})]
    for line in not_answered:
        assert ASK.asked_call(line, tree) is None, line
        assert not AE.asked_on(line, "convert", tree)
    assert ASK.asked_call(dict(qid="q"), tree) == "convert" and ASK.asked_call(dict(call="convert_many"), tree) == "convert_many"
    assert AE.asked_on(infer, "convert", tree) and not AE.asked_on(dict(infer, generations=["d4c2dda"]), "convert", tree)
    # a tree with neither call answers no such line; a tree with source inference is asked it, whatever the arguments
    api.write_text("class API:\n    def convert(self):\n        pass\n")
    assert ASK.asked_call(infer, tree) is None
    api.write_text("class API:\n    def infer_source(self, x):\n        pass\n    def date_list(self, x):\n        pass\n")
    assert ASK.asked_call(infer, tree) == "infer_source"
    assert ASK.asked_call(dict(infer, kwargs={"mode": "complete"}, expect_error="E"), tree) == "infer_source"
    assert ASK.asked_call(infer, str(tmp_path / "nothing")) == "infer_source"  # d4c2dda: no `idtrack/api.py`, nothing removed


def test_the_record_s_answer_is_written_beside_the_answer_and_derived_into_a_run_of_its_own(tmp_path):
    """The adapter keeps `record_answer`'s ids in the flags; `record_answer.derive` makes the record's run from them
    (failed calls as they are, rows without the field left out), and writes nothing for a tree without the field."""
    from idtrack_reproducibility.families import runner as R
    api = Api02(Result02(genes=("G1.1",), record=("G9.1",)))
    row = adapter(api).ask(dict(qid="q1", id="X", to_release=115))[0]
    assert row["flags"]["record_answer"] == ["G9.1"] and row["got"] == ["G1.1"]
    run = tmp_path / "run"
    (run / "answers").mkdir(parents=True)
    rows = [dict(row), dict(qid="q2", view="best", outcome="error", got=[], error_type="ValueError"),
            dict(qid="q3", view="best", outcome="answer", got=["G7.1"], flags=json.dumps({"no_target": False}))]
    R.write_part(str(run), 0, 1, rows)
    (run / "answers" / "load_0_of_1.json").write_text(json.dumps({"content_digest": "d"}))
    assert RA.derive(str(run)) == 2
    import pyarrow.parquet as pq
    got = {r["qid"]: r for r in pq.read_table(str(run / "record" / "answers" / "shard_0_of_1.0.parquet")).to_pylist()}
    assert set(got) == {"q1", "q2"} and got["q1"]["got"] == ["G9.1"] and got["q1"]["status"] == "record"
    assert "record_answer" not in json.loads(got["q1"]["flags"]) and got["q2"]["outcome"] == "error"
    assert json.loads((run / "record" / "answers" / "load_0_of_1.json").read_text())["answer"] == "record_answer"
    plain = tmp_path / "plain"
    (plain / "answers").mkdir(parents=True)
    R.write_part(str(plain), 0, 1, rows[1:])
    assert RA.derive(str(plain)) == 0 and not (plain / "record").exists()


class Step:
    def __init__(self, kind, reason=""):
        self.kind, self.reason = kind, reason


class CandNoBridges:
    """A candidate of IDTrack 0.2.0 from 4ed8ba9 on: no `bridges`, no `bridge_gap`."""

    def __init__(self, path=(), final_path=()):
        self.gene = self.target = "G1.1"
        self.path, self.final_path = path, final_path


def test_links_through_a_shared_identifier_are_counted_from_the_path_where_the_result_has_no_count():
    """`bridges` where the candidate has it; else the path's steps that leave a gene through a shared identifier; else
    None (no explained path: the result states no count). Fails if a step entering a gene is counted, or a count is
    invented without a path."""
    old = Cand("G1.1")
    old.bridges, old.bridge_gap = 2, 7
    assert W.bridges_of(old) == 2 and W.bridge_gap_of(old) == 7
    steps = [Step("history"), Step("shared_identifier", W.SHARED_OUT), Step("shared_identifier", "shared_identifier_in"),
             Step("final")]
    new = CandNoBridges(path=(0, 1, 2), final_path=(3,))
    assert W.bridges_of(new, steps) == 1 and W.bridges_of(new) is None and W.bridge_gap_of(new) is None
    assert W.most_bridges([old, old]) == 2 and W.most_bridges([new]) is None and W.most_bridges([]) is None
    assert set(W.NOT_COMPARED) == {"bridges", "bridge_gap", "decided_by", "ranking"}


class CandWithRoute(CandNoBridges):
    """A candidate of IDTrack 0.2.0: no `bridges`, a `route` (a key of `idtrack.results.ROUTES`) or None."""

    def __init__(self, route, path=(), final_path=()):
        super().__init__(path, final_path)
        self.route = route


def test_an_inferred_link_is_read_from_the_route_where_no_path_is_explained():
    """Without an explained path, a candidate of 0.2.0 counts 1 where it rests on an inference (`inferred`), 0 where it
    rests on Ensembl's record, None where it states no route; an explained path still counts its steps, and 0.1's
    `bridges` is read as stored. Fails if the route is ignored (the columns of seven experiments empty on 0.2.0) or
    a recorded route is counted as an inferred link."""
    routes = ("same_id", "gene_record", "transcript_record", "inferred", None)
    assert [W.bridges_of(CandWithRoute(r)) for r in routes] == [0, 0, 0, 1, None]
    steps = [Step("history"), Step("final")]
    assert W.bridges_of(CandWithRoute("inferred", path=(0,), final_path=(1,)), steps) == 0
    old = Cand("G1.1")
    old.bridges = 3
    assert W.bridges_of(old) == 3
    assert W.most_bridges([CandWithRoute("gene_record"), CandWithRoute("inferred")]) == 1
    assert W.most_bridges([CandWithRoute("gene_record"), CandWithRoute(None)]) is None


def test_the_history_steps_are_counted_from_the_explained_path_where_the_candidate_has_no_count():
    """0.1's `history_steps` as stored; on 0.2.0 the events of Ensembl's history on the explained path (history and
    scored re-mappings to itself, not the steps to the final database or through a shared identifier); None without a
    path. Fails if another kind of step is counted, or the final path is."""
    old = Cand("G1.1")
    old.history_steps = 4
    assert W.history_steps(old) == 4
    steps = [Step("entry"), Step("history"), Step("self_loop"), Step("shared_identifier", W.SHARED_OUT),
             Step("history"), Step("final")]
    new = CandNoBridges(path=(0, 1, 2, 3, 4), final_path=(5,))
    assert W.history_steps(new, steps) == 3 and W.history_steps(new) is None


def test_the_class_and_agreement_are_kept_where_the_engine_states_them():
    r = Result02()
    assert W.answer_class(r) == (None, None)
    r.answer_class, r.agreement = "record/single/same/no_fork", "single"
    row = adapter(Api02(r)).ask(dict(qid="q", id="X", to_release=115))[0]
    assert (row["flags"]["answer_class"], row["flags"]["agreement"]) == ("record/single/same/no_fork", "single")
    assert "answer_class" not in adapter(Api02(Result02())).ask(dict(qid="q", id="X"))[0]["flags"]


def test_a_corpus_comparison_leaves_out_what_a_tree_states_nothing_of(tmp_path):
    """A tree whose run names `not_compared` fields: they are left out of both sides, and the report says so."""
    import gzip
    from idtrack_reproducibility.corpus import compare as CMP

    def run(path, meta, jump):
        with gzip.open(path, "wt") as fh:
            fh.write(json.dumps({"meta": meta}) + "\n")
            fh.write(json.dumps({"qid": "q", "entry": "convert_identifier", "ok": True,
                                 "result": {"target_id": ["A"], "the_path": [{"external_jump": jump, "score": 1}]}}) + "\n")
    run(tmp_path / "a.jsonl.gz", {}, 1)
    run(tmp_path / "b.jsonl.gz", {"not_compared": ["external_gap", "external_jump", "initial_filter"]}, None)
    rep = CMP.compare(str(tmp_path / "a.jsonl.gz"), str(tmp_path / "b.jsonl.gz"))
    assert not rep["groups"] and set(rep["not_compared"]) == {"external_gap", "external_jump", "initial_filter"}
    assert "not compared: external_jump" in CMP.text(rep)
    run(tmp_path / "c.jsonl.gz", {}, 2)
    assert CMP.compare(str(tmp_path / "a.jsonl.gz"), str(tmp_path / "c.jsonl.gz"))["groups"]


class PathStep:
    def __init__(self, kind, source, target, release=None):
        self.kind, self.source, self.target, self.release, self.new_release = kind, source, target, release, None
        self.key, self.databases, self.assembly, self.reason = 1, (), None, ""


class Path:
    def __init__(self, steps):
        self.steps = tuple(steps)


class CandNoRanking(CandNoBridges):
    """A candidate of IDTrack from 944c052 on: no ranking record (`words.RANKING`: no `score`, ...), a `route`."""

    def __init__(self, path=(0,), final_path=()):
        super().__init__(path=path, final_path=final_path)
        self.entry_gene, self.best, self.route, self.final_confidence = "G0.1", True, "gene_record", 0


def test_an_explained_path_reads_the_score_where_the_tree_states_one():
    """The adapter's explained path holds a candidate's `score` where the tree's candidate has one (0.1) and None where
    it has none (from 944c052 on). Fails if a candidate without a ranking record breaks the explained path (every
    `explain` job of such a tree), or a 0.1 candidate's score is lost."""
    r = Result02()
    r.candidates, r.path = (CandNoRanking(),), Path([PathStep("history", "G0.1", "G1.1", release=100)])
    row = adapter(Api02(r)).ask(dict(qid="q", id="X", to_release=115), explain=True)[0]
    (p,) = json.loads(row["path"])
    assert row["outcome"] == "answer" and p["score"] is None and p["external_gap"] is None
    assert p["edges"] == [["G0.1", "G1.1", "history", 100]] and p["entry_gene"] == "G0.1"
    old = Result02()
    old.path = Path([])
    old.candidates[0].score = 0.25
    (p,) = json.loads(adapter(Api02(old)).ask(dict(qid="q", id="X", to_release=115), explain=True)[0]["path"])
    assert p["score"] == 0.25
    with pytest.raises(ValueError):
        W.ranking(Cand("G1.1"), "bridges")  # not a field of the ranking record: read through its own accessor


class Conversion:
    """An engine conversion (`api.engine.convert`) with one candidate and its explained path (None: not asked)."""

    def __init__(self, cand, steps):
        self.candidates, self.path = (cand,), None if steps is None else Path(steps)
        self.graph_id, self.from_release, self.from_release_inferred, self.from_databases = "X", 100, False, ()
        self.to_release, self.tie, self.alternative_locus_genes, self.final_database = 115, False, (), None
        self.no_target, self.no_target_genes = False, ()


def test_the_corpus_writes_a_candidate_without_a_ranking_record_as_none():
    """The corpus's engine answer and explained path read the ranking record through `words.ranking`: None from 944c052
    on, the value on 0.1. Fails if such a candidate raises, or a 0.1 value is lost."""
    from idtrack_reproducibility.corpus import run_corpus as RC
    steps = [PathStep("history", "G0.1", "G1.1", release=100)]
    e = RC.old_engine(Conversion(CandNoRanking(), steps), prioritize=True, return_path=True)["G1.1"]
    assert (e["score"], e["entry_support"], e["external_step"], e["ensembl_step"]) == (None, None, None, 1)
    f = e["final_conversion"]["final_elements"]["G1.1"]["filter_scores"]
    assert f["initial_filter"][3:] == [None, None] and f["same_as_input_filter"] is None
    assert f["node_importance_filter"] is None
    old = Cand("G1.1")
    old.path, old.final_confidence = (0,), 0
    old.entry_support, old.external_steps, old.history_steps, old.same_as_query, old.annotation = 2, 0, 1, False, (1,)
    e = RC.old_engine(Conversion(old, steps), prioritize=True, return_path=True)["G1.1"]
    assert (e["score"], e["entry_support"], e["ensembl_step"]) == (1.0, 2, 1)
    assert e["final_conversion"]["final_elements"]["G1.1"]["filter_scores"]["node_importance_filter"] == [1]
    assert set(RC.RANKING_NOT_COMPARED) == {"score", "entry_support", "external_step", "same_as_input_filter",
                                            "node_importance_filter"}


def test_a_call_that_states_no_count_of_history_steps_leaves_it_out_of_that_call_alone(tmp_path):
    """On a tree from 944c052 on, a `track_convert` call without a returned path states no `ensembl_step`: the run
    names it on that call's line, and the comparator leaves it out of that call alone. Fails if such a call reports a
    difference against a count, or if a difference between two stated counts is hidden."""
    import gzip
    from idtrack_reproducibility.corpus import compare as CMP
    from idtrack_reproducibility.corpus import run_corpus as RC
    RC._UNSTATED.clear()
    e = RC.old_engine(Conversion(CandNoRanking(), None), prioritize=False, return_path=False)["G1.1"]
    assert e["ensembl_step"] is None and RC._UNSTATED == {"ensembl_step"}
    RC._UNSTATED.clear()
    RC.old_engine(Conversion(CandNoRanking(), [PathStep("history", "G0.1", "G1.1", 100)]), False, True)
    assert not RC._UNSTATED

    def run(path, rows):
        with gzip.open(path, "wt") as fh:
            fh.write(json.dumps({"meta": {}}) + "\n")
            for qid, step, left in rows:
                rec = {"qid": qid, "entry": "track_convert", "ok": True, "result": {"G1.1": {"ensembl_step": step}}}
                if left:
                    rec["not_compared"] = ["ensembl_step"]
                fh.write(json.dumps(rec) + "\n")
    run(tmp_path / "ref.jsonl.gz", [("q1", 2, False), ("q2", 3, False)])
    run(tmp_path / "new.jsonl.gz", [("q1", None, True), ("q2", 4, False)])
    rep = CMP.compare(str(tmp_path / "ref.jsonl.gz"), str(tmp_path / "new.jsonl.gz"))
    assert [g["qids"] for g in rep["groups"]] == [["q2"]]
    assert rep["not_compared"]["ensembl_step"].endswith("in 1 calls")


class Inference:
    """0.1's `source_inference` result: origins in the order of their counts."""
    band, margin, identifiers, not_found, counts = (88, 87), 12, 900, 100, [(88, 900), (87, 880)]


class KindFake:
    """0.2.0's dating of one kind of identifier (`SourceInference`): counts per release, by descending count."""

    def __init__(self, counts):
        self.counts = counts


class ListDateFake:
    def __init__(self, rng, rests_on="symbols"):
        self.range, self.margin, self.found, self.distinct, self.assembly, self.datable = rng, 5, 950, 1000, "GRCh38", True
        self.rests_on = rests_on
        self.by_kind = {"gene ids": KindFake(((75, 40), (74, 40), (80, 3))),
                        "symbols": KindFake(((74, 910), (75, 900), (76, 2)))}

    def to_dict(self):
        return {"range": str(self.range)}


class ApiInference:
    def source_inference(self, strings, mode="release"):
        assert mode == "release"
        if not strings:
            raise type("UnknownIdentifierError", (Exception,), {})("nothing counts")
        return Inference()


class ApiDating:
    def __init__(self, rng=None, rests_on="symbols"):
        self.rng, self.rests_on = rng, rests_on

    def date_list(self, strings):
        return ListDateFake(self.rng, self.rests_on)


def test_a_list_is_dated_alike_on_either_interface():
    """`words.date`: source inference read at the first origin of its band; the dating read at its range, the band its
    releases, the counts per release of the kinds it rests on; None where nothing counts. Fails if the range is cut to
    one release."""
    d = W.date(ApiInference(), ["A"])
    assert (d["read"], d["band"], d["margin"], d["found"], d["not_found"]) == (88, [88, 87], 12, 900, 100)
    assert d["counts"] == [(88, 900), (87, 880)] and W.date(ApiInference(), []) is None
    d = W.date(ApiDating(Range(74, 75)), ["A"])
    assert str(d["read"]) == "74-75" and d["band"] == [74, 75] and d["not_found"] == 50
    assert d["counts"] == [(74, 910), (75, 900), (76, 2)]
    assert W.date(ApiDating(None), ["A"]) is None
    assert sorted([Range(80), None, Range(74, 75)], key=W.first_release)[0].first == 74
    assert sorted([90, None, 74], key=W.first_release) == [74, 90, None]


def test_the_counts_per_release_of_a_dating_are_those_of_the_kinds_it_rests_on():
    """On 0.2.0 the counts per release are the package's per kind (`ListDate.by_kind[kind].counts`): those of the kind
    the range rests on, summed over both where it rests on both, or over every kind when asked; by descending count,
    then release. Fails if a kind the dating did not rest on is counted, or the counts are left empty."""
    ids = W.date(ApiDating(Range(74, 75), "gene ids"), ["A"])["counts"]
    assert ids == [(74, 40), (75, 40), (80, 3)]
    both = [(74, 950), (75, 940), (80, 3), (76, 2)]
    assert W.date(ApiDating(Range(74, 75), "gene ids and symbols"), ["A"])["counts"] == both
    assert W.date(ApiDating(Range(74, 75), "symbols"), ["A"], every_kind=True)["counts"] == both
    assert W.by_kind_counts(ListDateFake(None, "symbols")) == [(74, 910), (75, 900), (76, 2)]


def test_a_stored_release_or_range_is_read_back_as_from_release_takes_it(monkeypatch):
    """`words.reading`: empty -> None, one release -> int, a range's text -> IDTrack's range (here a stand-in)."""
    import sys
    import types
    mod = types.ModuleType("idtrack.releases")
    mod.ReleaseRange = type("ReleaseRange", (), {"parse": staticmethod(lambda t: Range(*map(int, t.split("-"))))})
    monkeypatch.setitem(sys.modules, "idtrack.releases", mod)
    assert W.reading("") is None and W.reading(None) is None and W.reading("98") == 98 and W.reading(98) == 98
    r = W.reading("74-75")
    assert (r.first, r.last) == (74, 75)


def test_a_list_dated_by_date_list_is_read_as_source_inference_is():
    """Family E's `date_list` call (the hunts' IN-7 on a tree without source inference): mode `release` the range's
    releases, mode `assembly` its assembly."""
    ad = AE.AdapterE.__new__(AE.AdapterE)
    ad.gen, ad.timeout, ad.budget_error, ad.api = "convert", 30.0, type("Budget", (Exception,), {}), ApiDating(Range(74, 75))
    ad.no_clock, ad.guard = {}, A.GUARD_SECONDS
    line = dict(qid="h", id="names", call="date_list", batch=["A", "B"], kwargs=dict(mode="release"), strategy="best")
    a = ad.ask(line)[0]
    assert (a["got"], a["status"], a["flags"]["range"]) == (["74", "75"], "dated", "74-75")
    assert ad.ask(dict(line, kwargs=dict(mode="assembly")))[0]["got"] == ["GRCh38"]
    ad.api = ApiDating(None)
    assert ad.ask(line)[0]["got"] == []


def test_the_adapter_asks_a_line_of_source_inference_of_the_dating_on_a_tree_without_it(tmp_path):
    """A published line keeps its call (`infer_source`); on a tree that removed it the adapter asks the call
    `asked.asked_call` names. Fails if the removed method is called (an AttributeError, stored as an error)."""
    (tmp_path / "idtrack").mkdir()
    (tmp_path / "idtrack" / "api.py").write_text("class API:\n    def date_list(self, x):\n        pass\n")
    ad = AE.AdapterE.__new__(AE.AdapterE)
    ad.gen, ad.timeout, ad.budget_error, ad.api = "convert", 30.0, type("Budget", (Exception,), {}), ApiDating(Range(74, 75))
    ad.no_clock, ad.guard, ad.clone = {}, A.GUARD_SECONDS, str(tmp_path)
    line = dict(qid="d2s|x", id="<list of 2>", call="infer_source", batch=["A", "B"], kwargs=dict(mode="release"),
                strategy="best", rule="within_band")
    a = ad.ask(line)[0]
    assert (a["outcome"], a["got"], a["status"]) == ("answer", ["74", "75"], "dated")
    assert a["flags"]["datable"] is True and a["flags"]["range"] == "74-75"
    ad.api = ApiDating(None)
    a = ad.ask(line)[0]
    assert (a["outcome"], a["got"], a["flags"]["range"]) == ("answer", [], None)


def test_the_crossmodal_answers_read_either_interface():
    from idtrack_reproducibility.experiments.crossmodal import answers as CA
    old = Result01(from_release=98, fallback=True, reasons=("renamed",))
    new_ = Result02(read_at=Range(98), fallback=True, notes=("renamed",))
    a, b = CA.answer_fields(new_, "0.2"), CA.answer_fields(old, "0.1")
    assert a == b and (a["read_release"], a["fallback"], a["notes"]) == (98, 1, "renamed")
    assert a["bridges"] == 0  # the invented candidates of both carry a count of 0
