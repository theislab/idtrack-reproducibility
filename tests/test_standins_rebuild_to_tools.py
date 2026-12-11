"""The stand-ins of the experiments rebuild, recount, reliability, sequence, survey and tools (experiments/_standins/),
on made inputs: each writes its answer step's files in the step's format, from the experiment's own route, and with the
sealed units left empty it changes their answers and nothing else."""
import csv
import gzip
import json
import os

import pytest

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments import exercise as EX
from idtrack_reproducibility.experiments import fold as FO

O = "homo_sapiens"
GENES = [f"ENSG{i:011d}" for i in range(40)]
SEALED = next(g for g in GENES if FO.drawn(g) == "sealed")
OPEN = next(g for g in GENES if FO.drawn(g) == "open")
OPEN2 = [g for g in GENES if FO.drawn(g) == "open"][1]


@pytest.fixture
def made_root(tmp_path, monkeypatch):
    """A configuration whose data root is `tmp_path/data`; returns the experiments' folder."""
    for k in list(os.environ):
        if k.startswith("IDTRACK_REPRO_"):
            monkeypatch.delenv(k)
    (tmp_path / "idtrack-repro.toml").write_text('[data]\nroot = "data"\n')
    monkeypatch.setenv("IDTRACK_REPRO_CONFIG", str(tmp_path / "idtrack-repro.toml"))
    CFG.reset()
    yield tmp_path / "data" / "experiments"
    CFG.reset()


def both_passes(name, organisms=(O,)):
    """Run a stand-in twice (as drawn, then with the sealed units empty): {pass: {path: text}} of what it wrote."""
    out = {}
    for empty in (False, True):
        ctx = EX.Standin(name, tuple(organisms), empty)
        EX.EXERCISES[name].standin(ctx)
        out[empty] = {p: read(p) for p in ctx.written}
        for p in ctx.written:
            os.remove(p)
    assert set(out[False]) == set(out[True])
    return out


def read(path):
    if path.endswith(".parquet"):
        import pyarrow.parquet as pq
        return pq.read_table(path).to_pylist()
    with (gzip.open(path, "rt") if path.endswith(".gz") else open(path)) as fh:
        return fh.read()


def write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    with (gzip.open(path, "wt") if str(path).endswith(".gz") else open(path, "w")) as fh:
        fh.write(text)


def jsonl(text):
    return [json.loads(x) for x in text.splitlines()]


class Result:
    """A made result of IDTrack 0.2.0's `convert`, with the fields the answer steps read."""

    def __init__(self, genes):
        cand = type("C", (), dict(best=True, route="gene_record", path=[], target=None, final_confidence=None,
                                  display_name=None, display_rank=None))
        self.candidates = [type("C", (cand,), dict(gene=g, target=g))() for g in genes]
        self.status, self.tie, self.path, self.decided_by, self.graph_id = "converted", False, None, "record", "x"
        self.read_at, self.read_at_fallback = type("R", (), dict(release=100))(), False

    def note_codes(self):
        return ()


class Api:
    def convert(self, x, from_release=None, to_release=None, explain=False, inference=True):
        return Result(["G1"])


# --- rebuild --------------------------------------------------------------------------------------------------------


def test_the_rebuild_standin_is_the_cascade_and_the_second_tier_with_sealed_lineages_emptied(made_root, monkeypatch):
    import pandas as pd

    from idtrack_reproducibility.experiments.rebuild import answers as AN
    from idtrack_reproducibility.experiments.rebuild import record as RC
    from idtrack_reproducibility.harness import make_queries as M

    d = made_root / "rebuild" / "products" / O
    (d / "steps").mkdir(parents=True)
    pd.DataFrame(dict(session=[7, 7], gene_id=[SEALED, OPEN], unit=[SEALED, OPEN], tier1=["", ""],
                      tier2=["T2", ""], cascade=["a_coordinates", "a_coordinates"])).to_parquet(
        d / "steps" / "s7.questions.parquet")
    pd.DataFrame(dict(rule=["a_coordinates", "a_coordinates"], session=[7, 7], gene_id=[SEALED, OPEN],
                      linked=["C1", "C2"])).to_parquet(d / "steps" / "s7.links.parquet")
    (d / "answer_queries.tsv").write_text(f"session\tgene_id\told_release\tnew_release\tfold\n7\t{SEALED}\t99\t100\t"
                                          f"sealed\n7\t{OPEN}\t99\t100\topen\n")

    class Truth:
        def __init__(self, org, release):
            pass

        def walk_fwd(self, y, a, b, strict=False, living=False, resurrect=False):
            return {f"{y}_at_{b}"}

    monkeypatch.setattr(M, "Truth", Truth)
    out = both_passes("rebuild")
    path = str(made_root / "rebuild" / "products" / O / f"answers_{EX.LABEL}.jsonl.gz")
    rows = jsonl(out[False][path])
    real = dict(session=7, gene_id=OPEN, release=99, to_release=100, bridges_allowed=True,
                **AN.ask(Api(), OPEN, 99, 100, True))
    assert all(list(r) == list(real) for r in rows)
    got = {(r["gene_id"], r["to_release"], r["bridges_allowed"]): r["best"] for r in rows}
    T = RC.SNAPSHOT
    assert got == {(SEALED, 100, True): ["C1"], (SEALED, 100, False): ["T2"], (SEALED, T, True): [f"C1_at_{T}"],
                   (SEALED, T, False): [f"T2_at_{T}"], (OPEN, 100, True): ["C2"], (OPEN, 100, False): [],
                   (OPEN, T, True): [f"C2_at_{T}"], (OPEN, T, False): []}
    emptied = jsonl(out[True][path])
    assert [r for r in emptied if r["gene_id"] == OPEN] == [r for r in rows if r["gene_id"] == OPEN]
    assert all(not r["best"] and not r["candidates"] and r["status"] == "unresolved" for r in emptied
               if r["gene_id"] == SEALED)


# --- recount --------------------------------------------------------------------------------------------------------


def test_the_recount_standin_is_the_release_aware_baselines_and_the_exact_name(made_root, monkeypatch):
    from idtrack_reproducibility.experiments.recount import sources as S

    monkeypatch.setattr(S, "pairs", lambda org: [(93, 116), (94, 116)])  # the second pair has no genes listed
    d = made_root / "recount" / "routes" / O / "93_116"
    write(d / "a_genes.tsv", f"a_gene\tname\n{SEALED}\tA\n{OPEN}\tB\n")
    for route, answers in (("release_aware", ("X1", "")), ("release_aware_tiers", ("X1", "Y1;Y2")),
                           ("exact_symbol", ("", "Z1"))):
        write(d / f"{route}.tsv", f"a_gene\tanswers\n{SEALED}\t{answers[0]}\n{OPEN}\t{answers[1]}\n")
    out = both_passes("recount")
    base = str(d) + "/idtrack{}_" + EX.LABEL + ".tsv"
    assert out[False][base.format("_strict")] == ("a_gene\tanswers\tstatus\tall\n"
                                                 f"{SEALED}\tX1\tconverted\tX1\n{OPEN}\t\tunresolved\t\n")
    assert out[False][base.format("")].endswith(f"{OPEN}\tY1;Y2\ttie\tY1;Y2\n")
    assert out[False][base.format("_symbol")].endswith(f"{OPEN}\tZ1\tconverted\tZ1\n")
    for route in ("_strict", "", "_symbol"):
        a, b = out[False][base.format(route)].splitlines(), out[True][base.format(route)].splitlines()
        assert a[0] == b[0] == "a_gene\tanswers\tstatus\tall" and a[2] == b[2]
        assert b[1] == f"{SEALED}\t\tunresolved\t"
    assert json.loads(out[False][str(d / f"idtrack_meta_{EX.LABEL}.json")])["label"] == EX.LABEL
    assert not (made_root / "recount" / "routes" / O / "94_116").exists()


# --- reliability ----------------------------------------------------------------------------------------------------


def test_the_reliability_standin_reads_the_reference_in_the_engines_order(made_root, monkeypatch):
    from idtrack_reproducibility.experiments.contests import contest as CT
    from idtrack_reproducibility.experiments.contests import reference as RF
    from idtrack_reproducibility.experiments.contests import truths as TR
    from idtrack_reproducibility.experiments.reliability import engine_answers as EA

    def unit(set_, gene, read, **kw):
        r = dict.fromkeys(RF.COLUMNS, "")
        r.update(set=set_, gene_id=gene, read=read, target=116, relation="same", own_listed="0", record_forked="0",
                 top="none:")
        r.update(kw)
        return r

    rows = [unit("retired", SEALED, 90, record="R1;R2", content="R1"),
            unit("retired", OPEN, 90, content="K1", place="K2"),
            unit("listed", OPEN2, 93, record=OPEN2, record_forked="1"),
            unit("listed", "ENSGNOKEY", 93, record="ENSGNOKEY"),
            unit("retired", "ENSGSILENT", 90)]
    ref = made_root / "contests" / EX.LABEL / "reference" / f"{O}.tsv.gz"
    ref.parent.mkdir(parents=True)
    with gzip.open(ref, "wt", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=RF.COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    write(made_root / "expression_twice" / "score" / "truth.tsv", "id\n")

    class Table:
        def __init__(self, keys=()):
            self.rows, self.sealed = dict.fromkeys(keys), set()

        def unit_of(self, key, lineages=None):
            return key[0], FO.fold(key[0])

    monkeypatch.setattr(TR, "molecules", lambda folder, target, belongs: Table([(OPEN2, 93, 116)]))
    monkeypatch.setattr(TR, "expression", lambda path, read, target, belongs: Table())
    monkeypatch.setattr(TR, "lineages", lambda path: {})
    monkeypatch.setattr(CT, "load_truths", lambda orgs, ref, *a: {(t, o): Table() for o in orgs
                                                                  for t in ("sequence", "committees", "molecules",
                                                                            "expression")})
    out = both_passes("reliability")
    path = str(made_root / "reliability" / EX.LABEL / "answers" / f"{O}.tsv.gz")
    got = list(csv.DictReader(out[False][path].splitlines(), delimiter="\t"))
    assert out[False][path].splitlines()[0].split("\t") == list(EA.COLUMNS)
    assert [r["gene_id"] for r in got] == [SEALED, OPEN, OPEN2, "ENSGSILENT"]  # no truth holds ENSGNOKEY's key
    by = {r["gene_id"]: r for r in got}
    assert (by[SEALED]["genes"], by[SEALED]["decided_by"], by[SEALED]["agreement"]) == ("R1;R2", "tie", "corroborated")
    assert (by[OPEN]["genes"], by[OPEN]["decided_by"], by[OPEN]["agreement"]) == ("K1", "content", "contested")
    assert (by[OPEN2]["decided_by"], by[OPEN2]["fork"], by[OPEN2]["answer_class"]) == ("record", "1",
                                                                                        "record/single/same/fork")
    assert (by["ENSGSILENT"]["status"], by["ENSGSILENT"]["decided_by"]) == ("unresolved", "")
    a, b = out[False][path].splitlines(), out[True][path].splitlines()
    assert b[1] == f"retired\t{SEALED}\t90\t116\tsame\tunresolved" + "\t" * 8 and a[2:] == b[2:]


# --- sequence -------------------------------------------------------------------------------------------------------


def test_the_sequence_standin_is_the_record_walked_then_the_place_and_a_null_harness(made_root, monkeypatch):
    from idtrack_reproducibility.experiments.sequence import answers as AN
    from idtrack_reproducibility.experiments.sequence import pipeline as P
    from idtrack_reproducibility.experiments.sequence import units as U
    from idtrack_reproducibility.families import lines as L
    from idtrack_reproducibility.families import runner as R

    T = P.TARGET
    d = made_root / "sequence" / "products" / "full" / O
    write(d / "queries.tsv.gz", "gene_id\trelease\troles\tlineage\n" + "".join(
        f"{g}\t90\tretired\t{g}\n" for g in (SEALED, OPEN, OPEN2)) + f"{GENES[0]}\t90\tcontrol\t{GENES[0]}\n")
    write(d / "place.tsv.gz", f"gene_id\trelease\ttarget\tplace_named\n{OPEN2}\t90\t{T}\tP1\n{OPEN}\t90\t{T}\tP9\n")

    class Truth:
        def walk_fwd(self, g, a, b, strict=False):
            return {SEALED: {"W1"}, "N1": {"N1"}}.get(g, set())

    monkeypatch.setattr(U, "Units", lambda org, target: type("Units", (), dict(T=Truth()))())
    monkeypatch.setattr(U, "SecondTier", lambda org, truth: type("Tier", (), dict(
        successors=staticmethod(lambda g, L: (91, {"N1"} if g == OPEN else set()))))())
    lines = [dict(qid="q1", strategy="both"), dict(qid="q0")]
    monkeypatch.setattr(L, "load", lambda family, org, *a, **kw: (lines, {}, {}))
    out = both_passes("sequence")
    path = str(d / f"answers_{EX.LABEL}.jsonl.gz")
    rows = jsonl(out[False][path])
    real = dict(gene_id=OPEN, release=90, bridges_allowed=True, **AN.ask(Api(), OPEN, 90, True))
    assert all(list(r) == list(real) and list(r["candidates"][0]) == list(real["candidates"][0]) for r in rows
               if r["candidates"])
    got = {(r["gene_id"], r["bridges_allowed"]): ([c["gene"] for c in r["candidates"]],
                                                  (r["candidates"] or [{}])[0].get("route")) for r in rows}
    assert got == {(SEALED, True): (["W1"], "gene_record"), (SEALED, False): (["W1"], "gene_record"),
                   (OPEN, True): (["N1"], "transcript_record"), (OPEN, False): (["N1"], "transcript_record"),
                   (OPEN2, True): (["P1"], "inferred"), (OPEN2, False): ([], None)}
    emptied = jsonl(out[True][path])
    assert emptied[2:] == rows[2:] and not emptied[0]["candidates"] and emptied[0]["status"] == "unresolved"
    h = str(made_root / "sequence" / "harness" / EX.LABEL / O / "answers" / "shard_0_of_1.0.parquet")
    assert [(r["qid"], r["view"], r["got"]) for r in out[False][h]] == [("q0", "best", []), ("q1", "best", []),
                                                                         ("q1", "all", [])]
    assert list(out[False][h][0]) == R.answer_schema().names and out[True][h] == out[False][h]


# --- survey ---------------------------------------------------------------------------------------------------------


def test_the_survey_standin_dates_by_overlap_and_converts_nothing(made_root, monkeypatch):
    from idtrack_reproducibility import words as W
    from idtrack_reproducibility.experiments.survey import analysis as AN
    from idtrack_reproducibility.experiments.survey import dating as DA
    from idtrack_reproducibility.experiments.survey import overlap as OV
    from idtrack_reproducibility.target import TARGET

    se = next(f"GSE{i}" for i in range(1, 40) if FO.drawn(f"GSE{i}") == "sealed")
    op = next(f"GSE{i}" for i in range(1, 40) if FO.drawn(f"GSE{i}") == "open")
    ids = ["A", "B", "C", "D", "E", "Q"]
    r = made_root / "survey" / "records"
    write(r / "readings.jsonl", "".join(json.dumps(x) + "\n" for x in (
        dict(list=f"{op}/a", series=op, where="series", organism=O, ids=ids, symbols=[]),
        dict(list=f"{se}/b", series=se, where="series", organism=O, ids=ids, symbols=[]),
        dict(list=f"{op}/c", series=op, where="series", organism=O, ids=["Q"], symbols=["s"]),
        dict(list="GSE0/d", series="GSE0", where="series", organism="mus_musculus", ids=["A"], symbols=[]))))
    monkeypatch.setattr(OV, "tables", lambda org: ([100, 101, 102], dict.fromkeys(ids[:5], 0b011), {}, {}, {}))
    ov = [dict(list=f"{op}/x", series=op, where="series", organism=O, content="c1", ids_n=2, ids_counts={"100": 2,
               "101": 1}, ids_band=[100], ids_found_any=2, ids_coding_share=0.95, ids_band_lo=100, ids_band_hi=100,
               ids_band_n=1),
          dict(list=f"{se}/y", series=se, where="series", organism=O, content="c1", ids_n=2, ids_counts={"100": 2,
               "101": 1}, ids_band=[100], ids_found_any=2, ids_coding_share=0.95, ids_band_lo=100, ids_band_hi=100,
               ids_band_n=1)]
    monkeypatch.setattr(AN, "overlap_datings", lambda frame="census": ov)
    monkeypatch.setattr(AN, "content", lambda sha: dict(ids=["A", "B"], symbols=[]))
    out = both_passes("survey")
    pilot = jsonl(out[False][str(r / f"datings_{O}.jsonl")])
    monkeypatch.setattr(W, "date", lambda api, values: dict(band=[100, 101], found=2, not_found=1, margin=0,
                                                            counts=[(100, 2), (101, 2)]))
    real = {f"ids_{k}" for k in DA.date_one(None, ["A"])} | {"list", "series", "where", "organism", "content", "graph",
                                                               "idtrack", "idtrack_commit", "symbols_n"}
    assert set(pilot[0]) == real and set(pilot[1]) == real | {"dated_as"}
    assert (pilot[0]["ids_n"], pilot[0]["ids_band"], pilot[0]["ids_found"], pilot[0]["ids_not_found"],
            pilot[0]["ids_margin"], pilot[0]["ids_counts"]) == (6, [100, 101], 5, 1, 5, {"100": 5, "101": 5, "102": 0})
    assert pilot[1]["dated_as"] == f"{op}/a" and pilot[2]["ids_error"] and len(pilot) == 3
    emptied = jsonl(out[True][str(r / f"datings_{O}.jsonl")])
    assert emptied[0] == pilot[0] and emptied[2] == pilot[2] and set(emptied[1]) == {
        "list", "series", "where", "organism", "content", "graph", "idtrack", "idtrack_commit", "ids_n", "symbols_n",
        "dated_as"}
    c = str(r / "census" / "datings" / f"idtrack-{EX.LABEL}" / f"{O}_0of1.jsonl")
    census, emptied = jsonl(out[False][c]), jsonl(out[True][c])
    assert census[0]["ids_band"] == [100] and census[0]["ids_margin"] == 1 and census[1]["dated_as"] == f"{op}/x"
    assert emptied[0] == census[0] and "ids_band" not in emptied[1]
    conv = r / "census" / "conversions" / f"idtrack-{EX.LABEL}" / O
    assert {os.path.basename(p) for p in out[False] if p.startswith(str(conv))} == {"100.json.gz", "none.json.gz"}
    assert json.loads(out[True][str(conv / "100.json.gz")])["answers"] == {"A": "#unresolved", "B": "#unresolved"}
    assert out[True][str(conv / "none.json.gz")] == out[False][str(conv / "none.json.gz")] and 100 <= TARGET


# --- tools ----------------------------------------------------------------------------------------------------------


TOOL_LINES = [dict(qid="a", id=f"{SEALED}.3", from_release=90, strategy="both"), dict(qid="b", id=OPEN),
              dict(qid="c", id=OPEN2, from_release=95)]
NAMES = [f"NAME{i}" for i in range(40)]
G_LINES = TOOL_LINES + [dict(qid="d", id=next(n for n in NAMES if FO.drawn(n) == "sealed"), tier="local"),
                        dict(qid="e", id=next(n for n in NAMES if FO.drawn(n) == "open"), tier="local")]


def made_tools(made_root, monkeypatch):
    """The tools experiment's inputs: G's id lines `a` (sealed lineage), `b` (open), `c` (open by the gene events,
    sealed by the Truth's lineage `score` reads) and its local lines `d` (a sealed name) and `e` (an open name), each
    judged by the rule `safe`; Ensembl REST's scored folder of G, which answers `a`, `b` and `c` (another gene) and
    does not support `d` and `e`. Returns REST's folder."""
    import pyarrow as pa
    import pyarrow.parquet as pq

    from idtrack_reproducibility.experiments.tools import lines as LN
    from idtrack_reproducibility.experiments.tools import record as RC
    from idtrack_reproducibility.experiments.tools import routes as RT
    from idtrack_reproducibility.families import common as C
    from idtrack_reproducibility.families import runner as R
    from idtrack_reproducibility.families import scorer as S
    from idtrack_reproducibility.families.g import fetch as F
    from idtrack_reproducibility.harness import harness_lib as H
    from idtrack_reproducibility.harness import make_queries as M
    from idtrack_reproducibility.harness import score as HS

    monkeypatch.setattr(LN, "id_lines", lambda org: TOOL_LINES)
    monkeypatch.setattr(M, "Truth", lambda org, release: None)
    # the Truth's lineages (`score`) seal OPEN2's; the gene events' (`blocks`) leave it its own
    monkeypatch.setattr(RC, "lineage_units", lambda organism, truth=None, gene_events=None, sessions=None:
                        {OPEN2: SEALED} if gene_events is None else {OPEN2: OPEN2})
    monkeypatch.setattr(RC, "events", lambda org, release, level: [])
    monkeypatch.setattr(H, "core_tables", lambda org, release: (None, None, {}))
    monkeypatch.setattr(HS, "Places", lambda org: None)
    monkeypatch.setattr(F, "g_lines", lambda org, tier: [dict(q, rule="safe", expect=["G1"]) for q in G_LINES])
    monkeypatch.setattr(RT, "walk", lambda ls, truth: {"a": dict(got=["W"]), "b": dict(got=[]), "c": dict(got=["V"])})
    monkeypatch.setattr(RT, "recipe", lambda ls, truth: {"a": dict(got=["X"]), "b": dict(got=["Y"]),
                                                         "c": dict(got=[])})
    rest = made_root.parent / "families" / "g" / "runs" / "ensembl_rest" / "stated" / O
    (rest / "outcomes").mkdir(parents=True)
    (rest / "answers").mkdir()
    (rest / "run.json").write_text(json.dumps(dict(parts=1, subject=dict(name="ensembl_rest"), n_rows=6)))

    def out(q, v, o, why, got):
        r = dict.fromkeys(S.OUT_COLS)
        return dict(r, qid=q, view=v, family="g", unit=q, outcome=o, reason=why, n_got=len(got), got=",".join(got),
                    seconds=0.5, calls=1, status="converted" if got else None)

    answered = [("a", "best"), ("a", "all"), ("b", "best"), ("c", "best")]
    pq.write_table(pa.Table.from_pylist([out(q, v, "wrong", "another gene: X", ["X"]) for q, v in answered],
                                        schema=S.out_schema()), rest / "outcomes" / "part_0_of_1.parquet")
    pq.write_table(pa.Table.from_pylist([out(q, "best", "not_supported", "no such input", []) for q in "de"],
                                        schema=S.out_schema()), rest / "outcomes" / "part_not_supported_of_1.parquet")
    rows = [dict(dict.fromkeys(R.answer_schema().names), qid=q, h=C.crc(q), view=v, outcome="answer", got=["X"],
                 apart=[], status="converted", tie=False, fallback=False, flags=C.dumps(dict(release=116)),
                 seconds=0.5, calls=1) for q, v in answered]
    pq.write_table(pa.Table.from_pylist(rows, schema=R.answer_schema()), rest / "answers" / "shard_0_of_1.0.parquet")
    return rest


def test_the_tools_standin_is_the_walk_then_the_recipe_read_as_score_reads_idtrack(made_root, monkeypatch):
    from idtrack_reproducibility.experiments.tools import score as TS
    from idtrack_reproducibility.families import runner as R

    made_tools(made_root, monkeypatch)
    out = both_passes("tools", organisms=(O, "danio_rerio"))
    for route, want in (("inferred", {"a": ["W"], "b": ["Y"], "c": ["V"]}), ("recorded", {"a": ["W"], "b": [],
                                                                                          "c": ["V"]})):
        p = str(made_root / "tools" / "runs" / f"idtrack_{EX.LABEL}_{route}" / O / "answers"
                / "shard_0_of_1.0.parquet")
        rows = out[False][p]
        assert list(rows[0]) == R.answer_schema().names
        assert [(r["qid"], r["view"]) for r in rows] == [("a", "best"), ("a", "all"), ("b", "best"), ("c", "best")]
        assert {r["qid"]: r["got"] for r in rows} == want
        emptied = out[True][p]
        assert [r["got"] for r in emptied if r["qid"] != "b"] == [[], [], []] and emptied[2] == rows[2]
    assert len(out[False]) == 6  # the two routes and G's four files; an organism outside the experiment's: none
    ctx = EX.Standin("tools", (O,), False)
    EX.EXERCISES["tools"].standin(ctx)
    assert TS.idtrack_answers(EX.LABEL, "inferred", O)[("b", "best")]["status"] == "converted"


def test_the_tools_standin_puts_ensembl_rest_in_idtracks_place_in_family_g(made_root, monkeypatch):
    from idtrack_reproducibility.experiments.tools import score as TS
    from idtrack_reproducibility.families.g import report as GR

    rest = str(made_tools(made_root, monkeypatch))
    g = str(made_root.parent / "families" / "g" / "runs" / "idtrack" / "stated" / O)
    out = both_passes("tools")
    files = {os.path.relpath(p, g) for p in out[False] if p.startswith(g + os.sep)}
    assert files == {"run.json", "outcomes/part_0_of_1.parquet", "outcomes/part_not_supported_of_1.parquet",
                     "answers/shard_0_of_1.0.parquet"}
    run = json.loads(out[False][os.path.join(g, "run.json")])
    assert run["commit"] == EX.LABEL and run["parts"] == 1 and run["standin_of"].endswith("ensembl_rest/stated/" + O)
    for f in files - {"run.json"}:  # as drawn: REST's rows as they are
        assert out[False][os.path.join(g, f)] == read(os.path.join(rest, f))
    # with the sealed units empty: `a` (sealed lineage) and `d` (a sealed name) are answered with nothing and judged
    # by G's scorer (rule `safe`: nothing is right); `b` and `e` stay as they are, and so does `c`, sealed as `score`
    # reads it but open as `blocks` does: a line is emptied only where every summary that reads it seals it
    o = {(r["qid"], r["view"]): r for f in ("part_0_of_1", "part_not_supported_of_1")
         for r in out[True][os.path.join(g, "outcomes", f + ".parquet")]}
    d = {(r["qid"], r["view"]): r for f in ("part_0_of_1", "part_not_supported_of_1")
         for r in out[False][os.path.join(g, "outcomes", f + ".parquet")]}
    for k in o:
        if k[0] in "ad":
            assert (o[k]["outcome"], o[k]["reason"], o[k]["got"], o[k]["n_got"]) == ("right", "nothing", "", 0)
        else:
            assert o[k] == d[k]
    a = {(r["qid"], r["view"]): r for r in out[True][os.path.join(g, "answers", "shard_0_of_1.0.parquet")]}
    assert [k for k in a if a[k]["got"]] == [("b", "best"), ("c", "best")] and a[("a", "all")]["flags"] == C_DUMPS_116
    assert out[True][os.path.join(g, "run.json")] == out[False][os.path.join(g, "run.json")]
    # the summaries' readers read it; two runs as drawn write the same bytes
    blobs = []
    for _ in range(2):
        ctx = EX.Standin("tools", (O,), False)
        EX.EXERCISES["tools"].standin(ctx)
        blobs.append({p: open(p, "rb").read() for p in ctx.written})
        if not _:
            idt, commit = TS.idtrack_g(O, {"a"})
            assert commit == EX.LABEL and set(idt) == {("a", "all"), ("a", "best")}  # the line's answers, both views
            assert GR.genes_of(idt[("a", "best")]["got"]) == GR.genes_of(idt[("a", "all")]["got"]) == ["X"]
            fr = GR.frame(GR.scored(O)[("idtrack", "stated")])
            assert set(fr["release"].dropna()) == {116} and len(fr) == 6
        for p in ctx.written:
            os.remove(p)
    assert blobs[0] == blobs[1]
    os.remove(os.path.join(rest, "run.json"))
    with pytest.raises(SystemExit, match="stand-in's source"):
        EX.EXERCISES["tools"].standin(EX.Standin("tools", (O,), False))


C_DUMPS_116 = '{"release":116}'
