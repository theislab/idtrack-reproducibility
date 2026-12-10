"""Family D (real-world inputs): the place of a gene model and its chain mapping, the release of a list, the marker
lists, the mixed lists, D's revisions and its limitations of open lines, on invented models and lists."""
import datetime
import importlib
import itertools
import types

import numpy as np
import pytest

from idtrack_reproducibility.families.d import gen_d2 as G2
from idtrack_reproducibility.families.d import gen_d4 as G4
from idtrack_reproducibility.families.d import limits_d as LD
from idtrack_reproducibility.families.d import place as P
from idtrack_reproducibility.families.d import revise_d4 as RD4


@pytest.fixture
def modules(data_root):
    """D's modules that read the data root's place when they are imported."""
    return lambda name: importlib.import_module(f"idtrack_reproducibility.families.d.{name}")


def models(genes):
    """Gene models of one release: gene -> merged exons on chromosome 1 (strand `-` for names ending in `_minus`)."""
    M = object.__new__(P.Models)
    M.genes = {g: dict(seq="1", strand="-" if g.endswith("_minus") else "+", start=ex[0][0], end=ex[-1][1], exons=ex,
                       bases=sum(e - s + 1 for s, e in ex), multi=False, version="1", biotype="protein_coding", name=g)
               for g, ex in genes.items()}
    M.names, M.lower, M._ix, M._sx = {}, {}, None, None
    return M


def place(target, exons):
    """The place class of a model of release 100 against the target's models (one assembly: no chain)."""
    loc = object.__new__(P.Locus)
    loc.asm, loc.T, loc.target = {100: "GRCh38", 115: "GRCh38"}, 115, models(target)
    return loc._of(dict(seq="1", strand="+", exons=exons, bases=sum(e - s + 1 for s, e in exons), multi=False), 100)


def test_the_place_of_a_model_names_one_gene_a_dominant_gene_or_none():
    model = [(1000, 1999)]  # 1,000 bases
    x = place({"A": [(1000, 1999)], "B_minus": [(1000, 1999)]}, model)
    assert (x["cls"], x["expect"]) == ("one", ["A"])  # a gene on the other strand shares nothing
    x = place({"A": [(1000, 1399)]}, model)
    assert (x["cls"], x["expect"], x["open_within"]) == ("below_share", [], ["A"])
    assert place({"A_minus": [(1000, 1999)]}, model)["cls"] == "none"
    x = place({"A": [(1000, 1899), (3000, 9999)], "S": [(1950, 2100)]}, model)  # 900 and 50 shared bases
    assert (x["cls"], x["expect"], x["dominant_by"]) == ("dominant", ["A"], "bases")
    x = place({"A": [(1000, 1899)], "S": [(1950, 2100)]}, model)  # A also holds half of its own bases
    assert (x["cls"], x["expect"], x["dominant_by"]) == ("dominant", ["A"], "bases,mutual")
    # a readthrough over the gene: both share the whole model, only the gene holds half of its own bases
    x = place({"GENE": [(1000, 1999)], "RT": [(1000, 1999), (5000, 8999)]}, model)
    assert (x["cls"], x["expect"], x["dominant_by"]) == ("dominant", ["GENE"], "mutual")
    # a gene grown over the model and a small new gene inside it: the small one is no answer
    x = place({"BIG": [(500, 4999)], "SMALL": [(1000, 1599)]}, model)
    assert (x["cls"], x["expect"]) == ("several", []) and set(x["open_within"]) == {"BIG", "SMALL"}


def test_the_place_takes_its_target_from_what_asks():
    """The place states no release of its own: the release whose gene models a model is judged against is named by
    what asks. Fails if the place can be made without a target."""
    with pytest.raises(TypeError, match="target"):
        P.Locus("homo_sapiens")


def test_models_of_another_assembly_are_mapped_exon_by_exon_through_the_chain():

    class Chain:
        def __init__(self, blocks):
            blocks = sorted(blocks)
            self.index = {"1": (blocks, list(itertools.accumulate((b[1] for b in blocks), max)))}

    fwd = Chain([(0, 1000, "1", "+", 100000, 5000)])  # 0-based target block -> query start
    assert P.map_exons(fwd, "1", "+", [(101, 200), (301, 400)], 200) == (("1", "+", [(5101, 5200), (5301, 5400)], 1.0), "")
    rev = Chain([(0, 1000, "2", "-", 10000, 0)])
    assert P.map_exons(rev, "1", "+", [(101, 200)], 100) == (("2", "-", [(9801, 9900)], 1.0), "")
    short = Chain([(0, 250, "1", "+", 100000, 0)])
    res, why = P.map_exons(short, "1", "+", [(101, 200), (301, 1300)], 1100)
    assert res is None and "aligned" in why  # under half of the model's bases
    assert P.map_exons(fwd, "9", "+", [(1, 10)], 10)[0] is None


def presence(rels, kinds):
    """D2's presence matrices of invented releases: kind -> {release: items}."""
    P = object.__new__(G2.Presence)
    P.rels, P.np, P.index, P.matrix, P.no_xref = rels, np, {}, {}, []
    for kind, sets in kinds.items():
        keys = sorted(set().union(*sets.values()))
        ix = {x: i for i, x in enumerate(keys)}
        m = np.zeros((len(keys) + 1, len(rels)), dtype=np.int32)
        for j, r in enumerate(rels):
            m[[ix[x] for x in sets[r]], j] = 1
        P.index[kind], P.matrix[kind] = ix, m
    return P


def test_the_release_of_a_list_is_its_tie_and_its_band():
    P = presence([1, 2, 3], {"ids": {1: {"A", "B", "C"}, 2: {"A", "B", "C", "D"}, 3: {"A", "D", "E"}},
                             "symbols": {1: {"X"}, 2: {"Y"}, 3: {"Y"}}})
    assert P.truth(["A", "B", "C"], "ids")[0] == [1, 2]  # a tie is the whole set
    assert P.truth(["A", "B", "C", "D"], "ids")[0] == [2]
    E, B, shares = P.truth(["A", "B", "NOT_A_GENE_1"], "ids")
    assert E == [1, 2] and shares[1] == pytest.approx(2 / 3) and shares[3] == pytest.approx(1 / 3)
    assert B == [1, 2, 3]  # 3 lacks one item of the best: no significant difference
    assert P.truth(["A", "B", "B", "C"], "ids")[2][1] == pytest.approx(1.0)  # a distinct item counts once
    assert P.truth(["Y"], "symbols")[0] == [2, 3]  # a name counts at the releases whose genes carry it
    q = G2.line("sus_scrofa", "d2s|3|4|none|1", "d2_synth_4_none", ["A", "B", "C", "D"], P, "ids", unit="3", drawn=3)
    assert q["expect"] == ["2"] and q["drawn_in_expected"] is False and q["call"] == "infer_source" and "open" not in q
    q = G2.line("sus_scrofa", "d2s|2|3|none|1", "d2_synth_3_none", ["A", "B", "C"], P, "ids", unit="2", drawn=2)
    assert q["expect"] == ["1", "2"] and q["drawn_in_expected"] and q["rule"] == "within_band" and q["band"][:2] == ["1", "2"]


def test_the_band_is_the_documented_sign_test():
    """Rule `inference_per_release`: a release is out of the band when the items found at the best and not there significantly outnumber
    those found there and not at the best (one-sided sign test at 0.05). Fails if a lone missing item drops a release, or
    if many missing items keep it."""
    items = [f"I{k}" for k in range(20)]
    P = presence([1, 2, 3], {"ids": {1: set(items), 2: set(items[:-4]), 3: set(items[:-5])}})
    T, B, _ = P.truth(items, "ids")
    assert T == [1] and B == [1, 2]  # 4 items against none: p = 1/16, kept; 5: p = 1/32, out
    assert not G2.significantly_fewer(4, 0) and G2.significantly_fewer(5, 0) and not G2.significantly_fewer(3, 3)
    assert G2.significantly_fewer(2000, 1800) and not G2.significantly_fewer(1810, 1800)  # the normal approximation


def test_within_band_accepts_the_tie_and_the_band_and_nothing_else():
    """Rule `within_band`: an answer holds every release of the tie and none outside the band. Fails if the tie alone or the
    band is wrong, or if a release outside the band or a missing tied release passes."""
    from idtrack_reproducibility.families import scorer as S
    line = dict(qid="d2s|x", rule="within_band", expect=["10", "11"], band=["9", "10", "11", "12"], strategy="best", cmp="versioned")

    def ans(got):
        return dict(outcome="answer", got=got)
    assert S.score_line(line, "best", ans(["10", "11"]), None)[0] == "right"
    assert S.score_line(line, "best", ans(["9", "10", "11", "12"]), None)[0] == "right"
    assert S.score_line(line, "best", ans(["10"]), None) == ("wrong", "missing from the tie: 11")
    assert S.score_line(line, "best", ans(["10", "11", "13"]), None) == ("wrong", "outside the band: 13")


def test_a_blank_is_an_error_of_its_own_item(modules):
    """Revision d4_r3: the items of a list holding a blank expect their own truth again; the blank keeps the error.
    Fails if an item keeps the whole list's error, or the blank loses it."""
    R4 = modules("revise_d4")
    first = {"d4|1|0": dict(qid="d4|1|0", id="TP53", expect=["ENSG00000141510"]), "d4|1|1": dict(qid="d4|1|1", id=" ", expect=[], expect_error=R4.ERR),
             "d4|1|2": dict(qid="d4|1|2", id="nan", expect=[], expect_error="MissingValueError")}
    latest = [dict(first["d4|1|0"], expect=[], expect_alone=["ENSG00000141510"], expect_error=R4.ERR, revised_by=["blank_refuses_batch"]),
              dict(first["d4|1|1"], revised_by=["blank_refuses_batch"]),
              dict(first["d4|1|2"], expect_alone=[], expect_error=R4.ERR, revised_by=["blank_refuses_batch"])]
    out = {q["qid"]: q for q in R4.revise_blank_items("homo_sapiens", latest, first)}
    assert out["d4|1|0"]["expect"] == ["ENSG00000141510"] and "expect_error" not in out["d4|1|0"]
    assert out["d4|1|1"]["expect_error"] == R4.ERR
    assert out["d4|1|2"]["expect_error"] == "MissingValueError" and out["d4|1|2"]["open"] == R4.OPEN_52


def test_a_marker_list_is_read_at_the_latest_release_published_before_its_date(modules):
    G3 = modules("gen_d3")
    dates = {98: datetime.date(2019, 9, 1), 99: datetime.date(2020, 1, 1), 100: datetime.date(2020, 4, 1)}
    assert G3.release_at(datetime.date(2020, 3, 27), dates, [98, 99, 100]) == 99
    assert G3.release_at(datetime.date(2020, 4, 1), dates, [98, 99, 100]) == 100
    assert G3.release_at(datetime.date(2010, 1, 1), dates, [98, 99, 100]) == 98  # before the window: its first release
    N = object.__new__(G3.Names)
    N.exact, N.lower = {99: {"Cd4": {"G1"}}}, {99: {"cd4": {"G1"}}}
    assert N.genes("Cd4", 99) == (["G1"], "exact") and N.genes("CD4", 99) == (["G1"], "case")
    assert N.genes("CD45", 99) == ([], "none")


def test_mixed_list_items_keep_their_harness_truth_and_their_place_in_the_list():
    q = dict(qid="h|1", kind="name_unique_to_gene", id="TP53", expect=["ENSG00000141510"], rule="set", cmp="base", broad=None,
             support={"ENSG00000141510.17": 3})
    it = G4.item(q, "symbol")
    assert it["expect"] == q["expect"] and it["support"] == q["support"] and it["src_qid"] == "h|1" and "broad" not in it
    P = {"symbol": [q], "nothing": [dict(qid="h|2", kind="nonexistent", id="NOT_A_GENE", expect=[], rule="set", cmp="versioned")]}
    lists = list(G4.make_lists("sus_scrofa", P, 40))
    assert lists == list(G4.make_lists("sus_scrofa", P, 40))  # seeded per list
    items = [x for _, xs in lists for x in xs]
    missing = [x for x in items if x["category"] == "missing"]
    assert missing and all(x["id"] in G4.MISSING and x["expect_error"] == G4.EXPECT_MISSING for x in missing)
    assert any(x.get("duplicate") for x in items)
    k, xs = lists[0]
    lines = list(G4.lines_of("sus_scrofa", k, xs))
    assert [x["pos"] for x in lines] == list(range(len(xs))) and all(x["batch"] == [y["id"] for y in xs] for x in lines)
    assert lines[0]["qid"] == f"d4|{k}|0" and lines[0]["call"] == "convert_many" and lines[0]["kind"] == f"d4_{xs[0]['category']}"


def test_revisions_of_d4():
    lines = [dict(qid="1", id="nan", expect_error="E"), dict(qid="2", id=" NA ", expect_error="E"),
             dict(qid="3", id="", expect_error="E"), dict(qid="4", id="TP53", expect=["G"]),
             dict(qid="5", id="null", expect_error="E", open="already open")]
    out = RD4.revise_52(lines)
    assert [x["qid"] for x in out] == ["1", "2"]  # a blank refuses the whole batch: another revision
    assert all(x["open"] == RD4.OPEN_52 and x["expect_error"] == "E" and len(x["revised_by"]) == 1 for x in out)


def test_the_open_reasons_of_the_truth_map_to_their_limitations():
    assert LD.classify("no gene carries the symbol as its Ensembl name at 98")[0] == "L-marker-not-a-name"
    assert LD.classify("Ensembl's history ends for the genes the symbol names at 98")[0] == "L-marker-retired"
    assert LD.classify(RD4.OPEN_52)[0] == "L-missing-values"
    assert LD.classify("a reason no row names")[0] == "L-undetermined-other"


class _History:
    """An invented history: genes of every release, and each gene's broad walk to 115."""

    def __init__(self, genes, walks):
        self.genes, self._walks = genes, walks

    def walk_fwd(self, g, R, T, strict, living=True):
        return set(self._walks.get(g, ()))


def test_names_in_other_name_sources_are_broad_in_d3(modules):
    """The corrected judge's `names_broad`: a symbol other genes carry as a name in another name source at the release
    read puts the genes they become at 115 into `broad`, or within the genes of an open line; synonyms and the truth's
    own genes change nothing."""
    R3 = modules("revise_d3")
    tr = _History({101: {"G1": {}, "G2": {}, "G3": {}}}, {"G2": ["H2"], "G3": ["H3"]})
    names = {101: {"SYM": {"G1", "G2"}, "OPEN": {"G3"}}}
    one = dict(qid="d3|panglaodb|SYM|101|from", kind="d3_symbol", id="SYM", from_release=101, read_at=101, to_release=115,
               genes_at_read=["G1"], expect=["H1"], broad=None, stratum="d3_panglaodb_from")
    opened = dict(qid="d3|panglaodb|OPEN|101|from", kind="d3_symbol", id="OPEN", from_release=101, read_at=101,
                  to_release=115, genes_at_read=["G4"], expect=[], open="history ends", open_within=["H4"],
                  stratum="d3_panglaodb_from")
    none = dict(one, qid="d3|panglaodb|OTHER|101|from", id="OTHER")
    out = {q["qid"]: q for q in R3.names_broad("sus_scrofa", [one, opened, none], log=lambda *a: None, tr=tr,
                                                names_of=names.get)}
    assert set(out) == {one["qid"], opened["qid"]}
    assert out[one["qid"]]["broad"] == ["H1", "H2"] and out[one["qid"]]["expect"] == ["H1"]
    assert out[opened["qid"]]["open_within"] == ["H3", "H4"] and "names_broad" in out[opened["qid"]]["revised_by"]
    # a line read without a release names its release in `read_at`
    d3 = dict(qid="d3|panglaodb|SYM|101|default", kind="d3_symbol", id="SYM", from_release=None, read_at=101,
              to_release=115, genes_at_read=["G1"], expect=["H1"], broad=["H1", "H9"], stratum="d3_panglaodb_default")
    got = R3.names_broad("homo_sapiens", [d3], log=lambda *a: None, tr=tr, names_of=names.get)
    assert [q["broad"] for q in got] == [["H1", "H2", "H9"]]


def test_family_d_s_runner_continues_a_folder_only_where_this_tree_and_graph_made_it(tmp_path, monkeypatch):
    """Family D's runner keeps the runner's rule (runner.py): the load record names the clone's commit and the graph's
    content digest and is written before any answer; another commit or graph stops the shard, unless forced; forced,
    the answers are moved aside whole by a shard of one or by the submission, never by a shard of several."""
    import glob
    import json
    import os
    import sys
    import time
    from types import SimpleNamespace

    from idtrack_reproducibility import jobs
    from idtrack_reproducibility import words as W
    from idtrack_reproducibility.families import common as C
    from idtrack_reproducibility.families import lines as L
    from idtrack_reproducibility.families import runner as R
    from idtrack_reproducibility.families.d import run_d as RD
    from idtrack_reproducibility.families.e import adapter_e as AE
    state = dict(commit="c1", digest="d1", lines=["a"], loads=0)
    out = str(tmp_path / "run")

    class Fake:
        def __init__(self, *args, **kw):
            state["loads"] += 1
            self.info = dict(content_digest=state["digest"])

        def ask(self, q):
            with open(os.path.join(out, "answers", "load_0_of_1.json")) as fh:
                assert json.load(fh)["commit"] == state["commit"]  # the record is there before any answer
            return [dict(qid=q["qid"], view="best", outcome="answer", got=["G"])]

    monkeypatch.setattr(L, "load", lambda *a, **kw: ([dict(qid=q) for q in state["lines"]], {}, {}))
    monkeypatch.setattr(C, "git_commit", lambda clone: (state["commit"], False))
    monkeypatch.setattr(C, "generation", lambda clone: "convert")
    monkeypatch.setattr(C, "release_of_graph", lambda graph: 1)
    monkeypatch.setattr(W, "removed_calls", lambda clone: set())
    monkeypatch.setattr(AE, "asked_on", lambda q, gen, clone: True)
    monkeypatch.setattr(AE, "AdapterE", Fake)
    monkeypatch.setattr(R, "reuse", lambda a, todo, shas, info: (todo, {}))

    def run(shard="0/1", force=False):
        RD.run(SimpleNamespace(clone="tree", graph="g", organism="o", release=1, out=out, timeout=1, guard=None, sets=None,
                               strata=None, limit=None, shard=shard, flush=10, again=None, force=force))

    def parts(folder="answers"):
        return glob.glob(os.path.join(out, folder, "*.parquet"))

    run()
    with open(os.path.join(out, "answers", "load_0_of_1.json")) as fh:
        record = json.load(fh)
    assert (record["commit"], record["clone_modified"], record["content_digest"]) == ("c1", False, "d1")
    state["lines"].append("b")
    run()  # the same tree and graph: continued, only the new line asked
    assert len(parts()) == 2
    state["commit"], loads = "c2", state["loads"]
    with pytest.raises(SystemExit, match="names the commit c1, the clone is at c2"):
        run()
    assert state["loads"] == loads  # stopped before the graph is loaded
    state["commit"], state["digest"] = "c1", "d2"
    with pytest.raises(SystemExit, match="graph content digest d1, the graph's is d2"):
        run()  # nothing left to ask: the graph is loaded to check its digest
    with pytest.raises(SystemExit, match="started over by its submission"):
        run(shard="0/2", force=True)
    assert len(parts()) == 2 and not glob.glob(os.path.join(out, "answers_before_*"))
    run(force=True)
    assert len(parts("answers_before_*")) == 2 and len(parts()) == 1  # moved aside whole, kept; asked again
    # the submission starts a folder of several shards over once, and its shards are not forced
    time.sleep(1.1)  # the folder moved aside is named by the second
    submitted = []
    monkeypatch.setattr(jobs, "submit", lambda what, command, *a, **kw: submitted.append(command) or "1")
    monkeypatch.setattr(C, "python_for", lambda clone: "python")
    monkeypatch.setattr(sys, "argv", ["run_d.py", "--organism", "o", "--clone", "tree", "--graph", "g", "--out", out,
                                      "--sets", "d2_v3", "--submit", "2", "--force"])
    RD.main()
    assert len(parts("answers_before_*")) == 3 and not parts()
    assert len(submitted) == 2 and not any("--force" in c for c in submitted)


def test_d2_s_reports_of_a_tree_that_asks_none_of_its_lines_write_their_headers(tmp_path, monkeypatch, capsys):
    """A folder none of whose D2 lines was asked (a tree whose API has no call that answers them; the runner names
    them in `answers/skipped_*.json`): the report and the band's price write their tables with their headers and say
    why, and never raise. Fails if a report raises on a folder with no answer or no outcome."""
    import gzip
    import json
    import os
    import sys
    from idtrack_reproducibility.families import lines as L
    from idtrack_reproducibility.families.d import report_d2 as R2
    scored = tmp_path / "d2" / "sus_scrofa"
    (scored / "answers").mkdir(parents=True)
    (scored / "run.json").write_text(json.dumps({"commit": "f" * 40}))
    (scored / "answers" / "skipped_0_of_1.json").write_text(
        json.dumps(dict(generation="convert", removed_calls=["classify", "infer_source"], n=7, qids=[])))
    line = dict(qid="d2s|x", stratum="d2_synth_50_0", expect=["100"], size=50, noise="0", drawn=100)
    monkeypatch.setattr(L, "load", lambda family, organism, sets, *x, **k: ([line], {}, {}))
    monkeypatch.setattr(L, "set_names", lambda family, organism: ["d2_v3"])
    for argv in (["--price"], []):
        monkeypatch.setattr(sys, "argv", ["report_d2", str(scored), "--organism", "sus_scrofa"] + argv)
        R2.main()
    err = capsys.readouterr().err
    assert "7 lines not asked, each a call the tree removed (classify, infer_source)" in err
    out = scored / "d2"
    assert (out / "price.tsv").read_text().splitlines() == [
        "stratum\tlines\tright\twrong\trate\twidth_mean\twidth_median\ttie_mean\tband_mean\tholds_drawn\t"
        "first_is_drawn\tis_tie\tnot_datable\tno_range"]
    with gzip.open(out / "lines.tsv.gz", "rt") as fh:
        assert fh.read().splitlines() == ["qid\tstratum\tdrawn\ttie\tband\tanswer\tfirst\toutcome\tdatable"]
    assert len((out / "synthetic.tsv").read_text().splitlines()) == 1 and os.path.exists(out / "synthetic.tsv")


def test_a_scored_folder_without_outcomes_reads_as_an_empty_frame_of_the_columns_asked(tmp_path):
    from idtrack_reproducibility.families import report as RP
    df = RP.read_outcomes(str(tmp_path), columns=["qid", "outcome"])
    assert df.empty and list(df.columns) == ["qid", "outcome"]


@pytest.mark.parametrize("family", ["d", "e"])
def test_the_record_of_lines_not_asked_names_every_one(family, tmp_path, monkeypatch):
    """D's and E's runners write `answers/skipped_<i>_of_<n>.json` with every line they did not ask, so that the
    complete record can tell a line a rule settles from a gap. Fails if the record names fewer lines than it counts."""
    import json
    import os
    from types import SimpleNamespace

    from idtrack_reproducibility import words as W
    from idtrack_reproducibility.families import common as C
    from idtrack_reproducibility.families import lines as L
    from idtrack_reproducibility.families import runner as R
    from idtrack_reproducibility.families.e import adapter_e as AE
    run = importlib.import_module(f"idtrack_reproducibility.families.{family}.run_{family}")
    (tmp_path / "tree" / "idtrack").mkdir(parents=True)
    (tmp_path / "tree" / "idtrack" / "api.py").write_text("class API:\n    def date_list(self, x):\n        pass\n")
    lines = [dict(qid=f"q{i}", call="infer_source", kwargs={"mode": "complete"}) for i in range(2500)]
    lines += [dict(qid="dated", call="infer_source", kwargs={"mode": "release"}), dict(qid="plain")]
    asked = []

    class Fake:
        def __init__(self, *args, **kw):
            self.info = dict(content_digest="d1")

        def ask(self, q):
            asked.append(q["qid"])
            return [dict(qid=q["qid"], view="best", outcome="answer", got=["G"])]

    monkeypatch.setattr(L, "load", lambda *a, **kw: (lines, {}, {}))
    monkeypatch.setattr(C, "git_commit", lambda clone: ("c1", False))
    monkeypatch.setattr(C, "generation", lambda clone: "convert")
    monkeypatch.setattr(W, "interface", lambda clone: "0.2")
    monkeypatch.setattr(AE, "AdapterE", Fake)
    monkeypatch.setattr(R, "reuse", lambda a, todo, shas, info: (todo, {}))
    out = str(tmp_path / "run")
    run.run(SimpleNamespace(clone=str(tmp_path / "tree"), graph="g", organism="o", release=1, out=out, timeout=1, guard=None,
                            sets=None, strata=None, limit=None, shard="0/1", flush=10, again=None, force=False))
    with open(os.path.join(out, "answers", "skipped_0_of_1.json")) as fh:
        record = json.load(fh)
    assert record["n"] == 2500 and record["qids"] == [f"q{i}" for i in range(2500)]
    assert record["removed_calls"] == ["classify", "infer_source"]
    assert asked == ["dated", "plain"]  # the line a dating answers is asked, with the lines of calls the tree has


def test_the_band_s_price_counts_the_lists_a_dating_calls_not_datable(tmp_path, monkeypatch):
    """D2 on a tree that dates the list: the answer is the range's releases, without a first origin, and the dating's
    own word on the list is counted beside the outcomes: `not_datable` (no range, or one too wide to read the list at)
    and `no_range` (the empty answers). An answer of source inference has no such word. Fails if a range is given a
    first origin, or if a list the tree does not date is counted with the datable ones."""
    import gzip
    import json
    import sys

    import pyarrow as pa
    import pyarrow.parquet as pq

    from idtrack_reproducibility.families import lines as L
    from idtrack_reproducibility.families.d import report_d2 as R2

    def folder(name, answers):
        scored = tmp_path / name / "sus_scrofa"
        (scored / "answers").mkdir(parents=True)
        (scored / "outcomes").mkdir()
        (scored / "run.json").write_text(json.dumps({"commit": "f" * 40, "parts": 1}))
        qids = [f"d2s|{i}" for i in range(len(answers))]
        pq.write_table(pa.table(dict(qid=qids, view=["best"] * len(qids), outcome=["answer"] * len(qids),
                                     got=pa.array([a[0] for a in answers], pa.list_(pa.string())),
                                     flags=[json.dumps(a[1]) for a in answers])),
                       str(scored / "answers" / "shard_0_of_1.0.parquet"))
        pq.write_table(pa.table(dict(qid=qids, outcome=[a[2] for a in answers])), str(scored / "outcomes" / "part_0_of_1.parquet"))
        lines = [dict(qid=q, stratum="d2_synth_50_0", expect=["100", "101"], band=["99", "100", "101"], drawn=100) for q in qids]
        monkeypatch.setattr(L, "load", lambda family, organism, sets, *x, **k: (lines, {}, {}))
        monkeypatch.setattr(L, "set_names", lambda family, organism: ["d2_v3"])
        monkeypatch.setattr(sys, "argv", ["report_d2", str(scored), "--organism", "sus_scrofa", "--price"])
        R2.main()
        with gzip.open(scored / "d2" / "lines.tsv.gz", "rt") as fh:
            rows = [r.split("\t") for r in fh.read().splitlines()]
        price = [r.split("\t") for r in (scored / "d2" / "price.tsv").read_text().splitlines()]
        return rows, {r[0]: dict(zip(price[0], r)) for r in price[1:]}["*"]

    rows, total = folder("dated", [
        (["100", "101"], dict(range="100-101", datable=True), "right"),
        (["99", "100", "101", "102"], dict(range="99-102", datable=False), "wrong"),   # a range too wide to read at
        ([], dict(range=None, datable=False), "wrong"),                                # no range: the empty answer
        ([], dict(range=None, datable=False), "wrong")])
    assert rows[0][-3:] == ["first", "outcome", "datable"]
    assert [(r[5], r[6], r[8]) for r in rows[1:]] == [("100,101", "", "yes"), ("99,100,101,102", "", "no"), ("", "", "no"),
                                                       ("", "", "no")]
    assert (total["stratum"], total["lines"], total["right"], total["wrong"]) == ("*", "4", "1", "3")
    assert (total["not_datable"], total["no_range"], total["first_is_drawn"]) == ("3", "2", "")
    assert total["holds_drawn"] == "0.5000" and total["is_tie"] == "0.2500"
    rows, total = folder("inferred", [(["100", "101"], dict(order=["100", "101"], n=2), "right")])
    assert rows[1][6] == "100" and rows[1][8] == "" and total["first_is_drawn"] == "1.0000"
    assert (total["not_datable"], total["no_range"]) == ("", "")
