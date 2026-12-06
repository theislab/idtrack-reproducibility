"""The emptiers of the experiments rebuild, recount, reliability, sequence, survey and tools (experiments/_standins/),
in the second run of the exercise `split`, on made inputs: each rewrites the files of IDTrack's answers that the
summaries read in their format, leaves empty the answer of every question whose units all lie outside the published
half, keeps every other row as it was, and writes nothing but through `Emptier.out`."""
import csv
import gzip
import io
import json
import os

import pytest

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments import exercise as EX
from idtrack_reproducibility.experiments import fold as FO

O = "homo_sapiens"
LABEL = "v-made"


def _half(x):
    return FO._hash_half(FO.SALT, x), FO._hash_half(FO.EXERCISE_SALT, x)


def pick(prefix, want):
    """The first made unit `<prefix><number>` whose halves (as drawn, by the second salt) are `want`."""
    return next(x for x in (f"{prefix}{i:011d}" for i in range(400)) if _half(x)[0] == want[0]
                and (want[1] is None or _half(x)[1] == want[1]))


OPEN = pick("ENSG", ("open", "open"))  # in the half the code publishes
OPEN2 = [x for x in (f"ENSG{i:011d}" for i in range(400)) if _half(x) == ("open", "open")][1]
WITHHELD = pick("ENSG", ("sealed", None))  # sealed as drawn: withheld
SEALED = pick("ENSG", ("open", "sealed"))  # open as drawn, sealed by the second salt


@pytest.fixture
def split(tmp_path, monkeypatch):
    """The configuration of an exercise split (its marker in the data root, the label `v-made`); returns the data
    root."""
    for k in list(os.environ):
        if k.startswith("IDTRACK_REPRO_"):
            monkeypatch.delenv(k)
    data = tmp_path / "data"
    data.mkdir()
    (data / FO.MARKER).write_text("split\n")
    (tmp_path / "idtrack-repro.toml").write_text(f'[data]\nroot = "data"\n[fold]\nexercise = "split"\n'
                                                 f'[experiments]\nlabel = "{LABEL}"\n')
    monkeypatch.setenv("IDTRACK_REPRO_CONFIG", str(tmp_path / "idtrack-repro.toml"))
    CFG.reset()
    FO._EXERCISE.clear()
    assert [FO.fold(x) for x in (OPEN, OPEN2, WITHHELD, SEALED)] == ["open", "open", FO.WITHHELD, "sealed"]
    yield data
    CFG.reset()
    FO._EXERCISE.clear()


def _snapshot(folder):
    out = {}
    for dp, _, fns in os.walk(folder):
        for f in fns:
            p = os.path.join(dp, f)
            with open(p, "rb") as fh:
                out[p] = fh.read()
    return out


def run(name, data, organisms=(O,)):
    """Run an experiment's emptier as `exercise.empty` does; checks that it wrote only the files `Emptier.out` gave
    and returns {path: (bytes before, bytes after)} of the files it rewrote."""
    assert EX.EXERCISES[name].emptier is not None
    before = _snapshot(data)
    ctx = EX.Emptier(name, tuple(organisms))
    EX.EXERCISES[name].emptier(ctx)
    after = _snapshot(data)
    assert {p for p in after if before.get(p) != after[p]} == {p + ".emptied.tmp" for p in ctx.written}
    assert set(before) <= set(after)
    for p in ctx.written:
        os.replace(p + ".emptied.tmp", p)
    return {p: (before[p], after[p + ".emptied.tmp"]) for p in ctx.written}


def write(path, text, gz=None):
    path.parent.mkdir(parents=True, exist_ok=True)
    if gz if gz is not None else str(path).endswith(".gz"):
        with gzip.open(path, "wt", newline="") as fh:  # as the answer steps write: a time in the header
            fh.write(text)
    else:
        path.write_text(text)


def text(blob, gz):
    return (gzip.decompress(blob) if gz else blob).decode()


def is_gzip(blob):
    return blob[:2] == b"\x1f\x8b"


# --- rebuild --------------------------------------------------------------------------------------------------------


def test_the_rebuild_emptier_leaves_the_answers_of_lineages_outside_the_half_empty(split, monkeypatch):
    import pandas as pd

    from idtrack_reproducibility.experiments._standins import rebuild as SR

    d = split / "experiments" / "rebuild" / "products" / O
    (d / "steps").mkdir(parents=True)
    # the unit is the lineage of the step tables, not the id: `x2`'s lineage is withheld
    pd.DataFrame(dict(session=[7, 7, 7, 8], gene_id=["x1", "x2", "x3", "x1"], unit=[OPEN, WITHHELD, SEALED, OPEN2],
                      tier1=["", "", "", ""], tier2=["", "", "", ""])).to_parquet(d / "steps" / "s7.questions.parquet")
    pd.DataFrame(dict(session=[], gene_id=[], unit=[])).to_parquet(d / "steps" / "s9.questions.parquet")

    def line(s, x, to, bridges, best, **kw):
        r = dict(session=s, gene_id=x, release=99, to_release=to, bridges_allowed=bridges, status="converted",
                 notes=["n1"], tie=False, read_at=99, fallback=False, best=best,
                 candidates=[dict(gene=g, best=True, history_steps=2, bridges=None) for g in best],
                 bridges_taken=[], seconds=0.25)
        return json.dumps(dict(r, **kw)) + "\n"

    lines = [line(s, x, to, b, ["G" + x]) for s, x in ((7, "x1"), (7, "x2"), (7, "x3"), (8, "x1"))
             for to in (100, 116) for b in (True, False)]
    lines.append(json.dumps(dict(session=7, gene_id="x3", release=99, to_release=100, bridges_allowed=True,
                                 error="KeyError: 'x'", seconds=0.1)) + "\n")
    lines.append(line(9, "x9", 100, True, ["G9"]))  # an id of no question: no unit, kept
    write(d / f"answers_{LABEL}.jsonl.gz", "".join(lines))
    (d / f"answers_{LABEL}.json").write_text('{"idtrack": "0.2.0"}\n')
    write(d / "answers_0.1.3.jsonl.gz", lines[2])  # another label's answers: not read, left
    out = run("rebuild", split)
    assert list(out) == [str(d / f"answers_{LABEL}.jsonl.gz")]
    before, after = out[str(d / f"answers_{LABEL}.jsonl.gz")]
    assert is_gzip(after)
    new = text(after, True).splitlines(keepends=True)
    assert len(new) == len(lines)
    for old, got in zip(lines, new):
        r = json.loads(old)
        if (r["session"], r["gene_id"]) in ((7, "x2"), (7, "x3")):
            assert got == json.dumps(SR.answer((r["session"], r["gene_id"]), 99, r["to_release"],
                                               r["bridges_allowed"], ())) + "\n"
            e = json.loads(got)
            assert list(e) == list(json.loads(lines[0])) and e["status"] == "unresolved"
            assert not e["best"] and not e["candidates"]
        else:
            assert got == old


# --- recount --------------------------------------------------------------------------------------------------------


def test_the_recount_emptier_leaves_the_genes_outside_the_half_unanswered(split):
    d = split / "experiments" / "recount" / "routes" / O
    rows = [["a_gene", "answers", "status", "all"], [OPEN, "B1", "converted", "B1"],
            [WITHHELD, "B2;B3", "tie", "B2;B3"], [SEALED, "", "unresolved", "B4"], [OPEN2, 'q"x', "converted", "a\tb"]]
    made = {}
    for pair in ("93_116", "94_116"):
        for route in ("idtrack_strict", "idtrack", "idtrack_symbol"):
            buf = io.StringIO()
            csv.writer(buf, delimiter="\t", lineterminator="\n").writerows(rows)
            made[(pair, route)] = buf.getvalue()
            write(d / pair / f"{route}_{LABEL}.tsv", buf.getvalue())
        write(d / pair / f"idtrack_meta_{LABEL}.json", "{}\n")
        write(d / pair / f"idtrack_0.1.3.tsv", made[(pair, "idtrack")])  # another label's: left
        write(d / pair / "release_aware.tsv", "a_gene\tanswers\n")  # a route of the experiment's own: left
    out = run("recount", split)
    assert {os.path.relpath(p, d) for p in out} == {f"{p}/{r}_{LABEL}.tsv" for p in ("93_116", "94_116")
                                                    for r in ("idtrack_strict", "idtrack", "idtrack_symbol")}
    for (pair, route), was in made.items():
        new = out[str(d / pair / f"{route}_{LABEL}.tsv")][1].decode()
        a, b = was.splitlines(keepends=True), new.splitlines(keepends=True)
        assert b[0] == a[0] and b[1] == a[1] and b[4:] == a[4:]  # the quoted fields as they were
        assert b[2] == f"{WITHHELD}\t\tunresolved\t\n" and b[3] == f"{SEALED}\t\tunresolved\t\n"


# --- reliability ----------------------------------------------------------------------------------------------------


def test_the_reliability_emptier_empties_an_answer_only_where_every_truth_seals_its_unit(split, monkeypatch):
    from idtrack_reproducibility.experiments.contests import contest as CT
    from idtrack_reproducibility.experiments.contests import truths as TR
    from idtrack_reproducibility.experiments.reliability import engine_answers as EA

    # (set, gene, read): its unit under each truth that may judge its set
    units = {("retired", "r1", 90): dict(sequence=OPEN, committees=OPEN),
             ("retired", "r2", 90): dict(sequence=WITHHELD, committees=SEALED),
             ("retired", "r3", 90): dict(sequence=WITHHELD, committees=OPEN),  # open under one truth: kept
             ("retired", "r4", 90): dict(sequence=WITHHELD, committees=""),  # no unit under one: kept
             ("listed", "l1", 93): dict(molecules=SEALED, expression=SEALED),
             ("listed", "l2", 93): dict(molecules=OPEN2, expression=WITHHELD)}

    class Table:
        def __init__(self, name):
            self.name = name

        def unit_of(self, key, lineages=None):
            u = next(v for (s, g, r), v in units.items() if (g, r) == (key[0], key[1]))[self.name]
            return u, FO.fold(u) if u else "none"

    seen = []
    monkeypatch.setattr(CT, "read_reference", lambda path: seen.append(path) or ["reference"])
    monkeypatch.setattr(CT, "load_truths", lambda orgs, ref, *a: {(t, o): Table(t) for o in orgs for t in (
        "sequence", "committees", "molecules", "expression")} if ref == {O: ["reference"]} else None)
    monkeypatch.setattr(TR, "lineages", lambda path: {})
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=EA.COLUMNS, delimiter="\t", lineterminator="\n", restval="")
    w.writeheader()
    for s, g, r in units:
        w.writerow(dict(set=s, gene_id=g, read=r, target=116, relation="same", status="converted", genes="G" + g,
                        tie=0, decided_by="record", agreement="single", assembly_relation="same", fork=0,
                        answer_class="record/single/same/no_fork", error="a\nb" if g == "r1" else ""))
    path = split / "experiments" / "reliability" / LABEL / "answers" / f"{O}.tsv.gz"
    write(path, buf.getvalue())
    (path.parent / f"{O}.json").write_text("{}\n")
    out = run("reliability", split)
    assert list(out) == [str(path)] and seen == [str(split / "experiments" / "contests" / LABEL / "reference"
                                                     / f"{O}.tsv.gz")]
    assert is_gzip(out[str(path)][1])
    new = text(out[str(path)][1], True)
    got = list(csv.DictReader(io.StringIO(new), delimiter="\t"))
    assert new.splitlines()[0].split("\t") == list(EA.COLUMNS)
    old = list(csv.DictReader(io.StringIO(buf.getvalue()), delimiter="\t"))
    for a, b in zip(old, got):
        if a["gene_id"] in ("r2", "l1"):
            assert b == dict(dict.fromkeys(EA.COLUMNS, ""), set=a["set"], gene_id=a["gene_id"], read=a["read"],
                             target="116", relation="same", status="unresolved")
        else:
            assert a == b
    head, rest = buf.getvalue().split("\n", 1)
    assert new.startswith(head + "\n" + rest.split(f"\nretired\tr2")[0])  # the row quoted as it was


# --- sequence -------------------------------------------------------------------------------------------------------


def test_the_sequence_emptier_empties_the_answers_and_the_harness_lines_of_lineages_outside_the_half(split,
                                                                                                    monkeypatch):
    import pyarrow as pa
    import pyarrow.parquet as pq

    from idtrack_reproducibility.experiments._standins import sequence as SS
    from idtrack_reproducibility.experiments.sequence import pipeline as P
    from idtrack_reproducibility.families import common as C
    from idtrack_reproducibility.families import lines as L
    from idtrack_reproducibility.families import runner as R

    T = P.TARGET
    d = split / "experiments" / "sequence" / "products" / "full" / O
    # the unit is the lineage: g2's is withheld, g3's sealed by the second salt
    q = "gene_id\trelease\troles\tlineage\n" + "".join(f"{g}\t90\tretired\t{u}\n" for g, u in (
        ("g1", OPEN), ("g2", WITHHELD), ("g3", SEALED))) + f"g4\t90\tcontrol\t{WITHHELD}\n"
    write(d / "queries.tsv.gz", q)
    write(d / "sequence.tsv.gz", "gene_id\trelease\ttarget\troles\tlineage\n" + "".join(
        f"{g}\t90\t{T}\tretired\t{u}\n" for g, u in (("g1", OPEN), ("g2", WITHHELD), ("g3", SEALED)))
          + f"g4\t90\t{T}\tcontrol\t{WITHHELD}\n")

    def line(g, b):
        return json.dumps(dict(gene_id=g, release=90, bridges_allowed=b, status="converted", reasons=[], tie=False,
                               decided_by="record", graph_id=g, from_release=90, fallback=False,
                               candidates=[dict(gene="X" + g, target="X" + g, best=True, bridges=0, bridge_gap=None,
                                                history_steps=1, route="recorded", final_confidence=None,
                                                display_name=None, display_rank=None, kinds=["history"], history=[])],
                               bridges_taken=[], seconds=0.1)) + "\n"

    lines = [line(g, b) for g in ("g1", "g2", "g3", "g4") for b in (True, False)]
    write(d / f"answers_{LABEL}.jsonl.gz", "".join(lines))
    (d / f"answers_{LABEL}.json").write_text("{}\n")
    harness = [dict(qid="h1", id="g1.3", to_release=T, strategy="both"), dict(qid="h2", id="g2.3", to_release=T),
               dict(qid="h3", id="g2", to_release=100), dict(qid="h4", id="g4", to_release=T),
               dict(qid="h5", id="g3", to_release=T)]
    monkeypatch.setattr(L, "load", lambda family, org, *a, **kw: (harness, {}, {}) if family == "harness" else None)

    def answer(qid, view):
        return dict(dict.fromkeys(R.answer_schema().names), qid=qid, h=C.crc(qid), view=view, outcome="answer",
                    got=["X"], apart=[], status="converted", tie=False, from_release=90, fallback=False,
                    final_database="ensembl_gene", flags=C.dumps(dict(release=T)), seconds=0.5, calls=1, path="p")

    a = split / "experiments" / "sequence" / "harness" / LABEL / O / "answers"
    a.mkdir(parents=True)
    rows = [answer(*k) for k in (("h1", "best"), ("h1", "all"), ("h2", "best"), ("h3", "best"), ("h4", "best"))]
    pq.write_table(pa.Table.from_pylist(rows, schema=R.answer_schema()), a / "shard_0_of_1.0.parquet",
                   compression="zstd")
    pq.write_table(pa.Table.from_pylist([answer("h5", "best"), answer("h1", "best")], schema=R.answer_schema()),
                   a / "again_x_0_of_1.0.parquet", compression="snappy")
    (a / "load_0_of_1.json").write_text("{}\n")
    out = run("sequence", split, organisms=(O, "danio_rerio"))
    assert set(out) == {str(d / f"answers_{LABEL}.jsonl.gz"), str(a / "shard_0_of_1.0.parquet"),
                        str(a / "again_x_0_of_1.0.parquet")}
    new = text(out[str(d / f"answers_{LABEL}.jsonl.gz")][1], True).splitlines(keepends=True)
    for old, got in zip(lines, new):
        r = json.loads(old)
        if r["gene_id"] in ("g2", "g3"):
            assert got == json.dumps(SS.answer(r["gene_id"], 90, r["bridges_allowed"], (), "inferred")) + "\n"
            assert list(json.loads(got)) == list(r) and not json.loads(got)["candidates"]
        else:
            assert got == old  # g4 is no retired id: no unit
    assert len(new) == len(lines)
    for f, codec, emptied in (("shard_0_of_1.0.parquet", "ZSTD", {("h2", "best")}),
                              ("again_x_0_of_1.0.parquet", "SNAPPY", {("h5", "best")})):
        p = a / f
        t = pq.read_table(p)
        assert t.schema == R.answer_schema() and pq.ParquetFile(p).metadata.row_group(0).column(0).compression == codec
        was = pq.read_table(io.BytesIO(out[str(p)][0])).to_pylist()
        for r0, r1 in zip(was, t.to_pylist()):
            k = (r0["qid"], r0["view"])
            assert r1 == (dict(dict.fromkeys(t.schema.names), **SS.null_row(*k)) if k in emptied else r0)


# --- survey ---------------------------------------------------------------------------------------------------------


def test_the_survey_emptier_empties_the_datings_and_the_strings_of_series_outside_the_half(split, monkeypatch):
    from idtrack_reproducibility.experiments._standins import survey as SU
    from idtrack_reproducibility.experiments.survey import analysis as AN

    op, op2 = [x for x in (f"GSE{i}" for i in range(1, 400)) if _half(x) == ("open", "open")][:2]
    wh = next(x for x in (f"GSE{i}" for i in range(1, 400)) if _half(x)[0] == "sealed")
    se = next(x for x in (f"GSE{i}" for i in range(1, 400)) if _half(x) == ("open", "sealed"))
    assert [FO.fold(x) for x in (op, wh, se)] == ["open", FO.WITHHELD, "sealed"]

    def dating(lst, series, content, **kw):
        r = dict(list=lst, series=series, where="series", organism=O, content=content, graph="g.npz",
                 idtrack="0.2.0", idtrack_commit="abc", ids_n=3, ids_found=3, ids_not_found=0, ids_band=[100, 101],
                 ids_band_lo=100, ids_band_hi=101, ids_band_n=2, ids_margin=1, ids_seconds=0.5,
                 ids_counts={"100": 3, "101": 3}, symbols_n=2, symbols_error="none of the strings counts",
                 symbols_seconds=0.1)
        return json.dumps(dict(r, **kw), sort_keys=True) + "\n"

    rec = split / "experiments" / "survey" / "records"
    pilot = [dating(f"{op}/a", op, "c1"), dating(f"{wh}/b", wh, "c2"), dating(f"{se}/c", se, "c3", dated_as="x")]
    write(rec / f"datings_{O}.jsonl", "".join(pilot))
    census = [dating(f"{op}/a", op, "c_open"), dating(f"{wh}/b", wh, "c_with"), dating(f"{se}/c", se, "c_s2"),
              dating(f"{wh}/d", wh, "c_open", dated_as=f"{op}/a"), dating(f"{op2}/e", op2, "c_none")]
    cd = rec / "census" / "datings" / f"idtrack-{LABEL}"
    write(cd / f"{O}_0of2.jsonl", "".join(census[:3]))
    write(cd / f"{O}_1of2.jsonl", "".join(census[3:]) + "\n")
    write(cd / "mus_musculus_0of1.jsonl", census[1])  # an organism the emptier is not given: left
    contents = dict(c_open=dict(ids=["A", "B"], symbols=[]), c_with=dict(ids=["B", "C"], symbols=["s1"]),
                    c_s2=dict(ids=["D"], symbols=[]), c_none=dict(ids=[], symbols=[]))
    monkeypatch.setattr(AN, "content", lambda sha: contents[sha])
    conv = rec / "census" / "conversions" / f"idtrack-{LABEL}" / O
    table = {"A": "GA#converted", "B": "GB#converted", "C": "GC#converted", "D": "GD|GE#tie", "s1": "GS#converted",
             "E": "#unresolved", "F": "GF#converted"}
    for r in ("100", "101", "none"):
        write(conv / f"{r}.json.gz", json.dumps(dict(digest="d" * 64, answers=table)))
    write(conv / "strings.json.gz", json.dumps(sorted(table)))
    (conv / "plan.json").write_text("{}\n")
    (rec / "census" / f"instance_{op}.json").write_text("{}\n")
    out = run("survey", split)
    assert {os.path.relpath(p, rec) for p in out} == {
        f"datings_{O}.jsonl", f"census/datings/idtrack-{LABEL}/{O}_0of2.jsonl",
        f"census/datings/idtrack-{LABEL}/{O}_1of2.jsonl"} | {
        f"census/conversions/idtrack-{LABEL}/{O}/{r}.json.gz" for r in ("100", "101", "none")}
    for path, made in ((rec / f"datings_{O}.jsonl", pilot), (cd / f"{O}_0of2.jsonl", census[:3]),
                       (cd / f"{O}_1of2.jsonl", census[3:] + ["\n"])):
        new = out[str(path)][1].decode().splitlines(keepends=True)
        assert len(new) == len(made)
        for old, got in zip(made, new):
            if not old.strip():
                assert got == old
                continue
            r = json.loads(old)
            if r["series"] in (wh, se):
                assert json.loads(got) == SU.emptied_dating(r)
                assert set(json.loads(got)) == {"list", "series", "where", "organism", "content", "graph", "idtrack",
                                                "idtrack_commit", "ids_n", "symbols_n"} | set(r) & {"dated_as"}
                assert got == json.dumps(json.loads(got), sort_keys=True) + "\n"
            else:
                assert got == old
    # C is held by the withheld series alone, D by the sealed one: empty; B by an open series too, A by open lists,
    # E and F by no list of the census's datings (no unit): kept
    for r in ("100", "101", "none"):
        new = out[str(conv / f"{r}.json.gz")][1]
        assert is_gzip(new)
        doc = json.loads(text(new, True))
        got = doc["answers"]
        assert list(doc) == ["digest", "answers"] and doc["digest"] == "d" * 64  # the table's digest kept
        assert list(got) == list(table)
        assert got == dict(table, C=SU.NULL, D=SU.NULL, s1=SU.NULL)


# --- tools ----------------------------------------------------------------------------------------------------------


def test_the_tools_emptier_empties_the_routes_and_family_gs_folder_of_idtrack(split, monkeypatch):
    import pyarrow as pa
    import pyarrow.parquet as pq

    from idtrack_reproducibility.experiments._standins import tools as TS
    from idtrack_reproducibility.experiments.tools import lines as LN
    from idtrack_reproducibility.experiments.tools import record as RC
    from idtrack_reproducibility.families import common as C
    from idtrack_reproducibility.families import runner as R
    from idtrack_reproducibility.families import scorer as S
    from idtrack_reproducibility.families.g import fetch as F
    from idtrack_reproducibility.harness import harness_lib as H
    from idtrack_reproducibility.harness import make_queries as M
    from idtrack_reproducibility.harness import score as HS

    # the id lines: `a` open to both readings; `b` withheld to both; `c` withheld to `score`'s (the Truth's lineage),
    # open to `blocks`' (the gene events'); the local lines `d` (a name sealed by the second salt) and `e` (open)
    id_lines = [dict(qid="a", id=f"{OPEN}.2", from_release=90, strategy="both"), dict(qid="b", id="ENSGB"),
                dict(qid="c", id="ENSGC", from_release=95)]
    g_lines = id_lines + [dict(qid="d", id=SEALED, tier="local"), dict(qid="e", id=OPEN2, tier="local")]
    monkeypatch.setattr(LN, "id_lines", lambda org: id_lines)
    monkeypatch.setattr(M, "Truth", lambda org, release: "truth")
    calls = []

    def lineage_units(organism, truth=None, gene_events=None, sessions=None):
        calls.append((organism, truth, gene_events, sessions))
        if truth == "truth":
            return {"ENSGB": WITHHELD, "ENSGC": WITHHELD}
        return {"ENSGB": WITHHELD, "ENSGC": OPEN}

    monkeypatch.setattr(RC, "lineage_units", lineage_units)
    monkeypatch.setattr(RC, "events", lambda org, release, level: ["events"])
    monkeypatch.setattr(H, "core_tables", lambda org, release: (None, None, {"s": 1}))
    monkeypatch.setattr(HS, "Places", lambda org: None)
    monkeypatch.setattr(F, "g_lines", lambda org, tier: [dict(q, rule="safe", expect=["G1"]) for q in g_lines])
    views = [("a", "best"), ("a", "all"), ("b", "best"), ("c", "best")]

    def answer(q, v, **kw):
        return dict(dict.fromkeys(R.answer_schema().names), qid=q, h=C.crc(q), view=v, outcome="answer", got=["X"],
                    apart=[], status="converted", tie=False, from_release=90, fallback=False,
                    final_database="ensembl_gene", flags=C.dumps(dict(release=116)), seconds=0.5, calls=1,
                    path="the path", **kw)

    runs = split / "experiments" / "tools" / "runs"
    for route in ("inferred", "recorded"):
        p = runs / f"idtrack_{LABEL}_{route}" / O / "answers" / "shard_0_of_1.0.parquet"
        p.parent.mkdir(parents=True)
        pq.write_table(pa.Table.from_pylist([answer(q, v) for q, v in views], schema=R.answer_schema()), p,
                       compression="zstd")
        (p.parent / "load_0_of_1.json").write_text("{}\n")
    (runs / "walk" / O).mkdir(parents=True)
    (runs / "walk" / O / "outcomes.parquet").write_bytes(b"a summary's output")
    g = split / "families" / "g" / "runs" / "idtrack" / "stated" / O
    (g / "outcomes").mkdir(parents=True)
    (g / "answers").mkdir()
    (g / "run.json").write_text(json.dumps(dict(parts=1, commit="abc")))
    (g / "report.tsv").write_text("x\n")

    def outcome(q, v):
        return dict(dict.fromkeys(S.OUT_COLS), qid=q, view=v, family="g", unit=q, outcome="wrong",
                    reason="another gene: X", n_got=1, got="X", seconds=0.5, calls=1, status="converted")

    g_views = views + [("d", "best"), ("e", "best")]
    pq.write_table(pa.Table.from_pylist([outcome(q, v) for q, v in g_views], schema=S.out_schema()),
                   g / "outcomes" / "part_0_of_1.parquet", compression="zstd")
    pq.write_table(pa.Table.from_pylist([answer(q, v) for q, v in g_views], schema=R.answer_schema()),
                   g / "answers" / "shard_0_of_1.0.parquet", compression="zstd")
    pq.write_table(pa.Table.from_pylist([answer(q, v) for q, v in g_views[::-1]], schema=R.answer_schema()),
                   g / "answers" / "families_0_of_1.0.parquet", compression="snappy")
    out = run("tools", split, organisms=(O, "danio_rerio"))
    assert {os.path.relpath(p, split) for p in out} == {
        f"experiments/tools/runs/idtrack_{LABEL}_{r}/{O}/answers/shard_0_of_1.0.parquet" for r in ("inferred",
                                                                                                   "recorded")} | {
        f"families/g/runs/idtrack/stated/{O}/{f}" for f in ("outcomes/part_0_of_1.parquet",
                                                            "answers/shard_0_of_1.0.parquet",
                                                            "answers/families_0_of_1.0.parquet")}
    assert ("homo_sapiens", "truth", None, None) in calls and (O, None, ["events"], {"s": 1}) in calls

    def check(p, schema, codec, change):
        t = pq.read_table(p)
        assert t.schema == schema and pq.ParquetFile(p).metadata.row_group(0).column(0).compression == codec
        for r0, r1 in zip(pq.read_table(io.BytesIO(out[str(p)][0])).to_pylist(), t.to_pylist()):
            assert r1 == change(r0)

    lines = {q["qid"]: q for q in id_lines}
    for route in ("inferred", "recorded"):  # the routes: by `score`'s unit alone (b and c)
        check(runs / f"idtrack_{LABEL}_{route}" / O / "answers" / "shard_0_of_1.0.parquet", R.answer_schema(), "ZSTD",
              lambda r: dict(dict.fromkeys(R.answer_schema().names), **TS.answer_row(lines[r["qid"]], r["view"], []))
              if r["qid"] in "bc" else r)
    # G's folder: emptied where every reading seals the line (b, d); `c` is open to `blocks`, kept
    check(g / "outcomes" / "part_0_of_1.parquet", S.out_schema(), "ZSTD",
          lambda r: dict(r, outcome="right", reason="nothing", n_got=0, got="", status="unresolved")
          if r["qid"] in "bd" else r)
    for f, codec in (("shard_0_of_1.0.parquet", "ZSTD"), ("families_0_of_1.0.parquet", "SNAPPY")):
        check(g / "answers" / f, R.answer_schema(), codec,
              lambda r: dict(r, **TS.EMPTY_ANSWER) if r["qid"] in "bd" else r)
    emptied = pq.read_table(g / "answers" / "shard_0_of_1.0.parquet").to_pylist()[2]
    assert (emptied["got"], emptied["path"], emptied["flags"], emptied["seconds"]) == ([], None, C.dumps(
        dict(release=116)), 0.5)


def test_the_tools_emptier_refuses_where_family_g_lies_outside_the_data_root(split, tmp_path, monkeypatch):
    """The summaries read family G where the configuration puts it: an emptier that skipped a folder outside the data
    root would leave IDTrack's G answers whole in the second pass and its check empty, so it refuses, as the
    stand-in does."""
    from idtrack_reproducibility.experiments._standins import tools as TS
    from idtrack_reproducibility.experiments.tools import lines as LN
    from idtrack_reproducibility.harness import make_queries as M

    monkeypatch.setattr(LN, "id_lines", lambda org: [])
    monkeypatch.setattr(M, "Truth", lambda org, release: "truth")
    monkeypatch.setattr(TS, "id_line_units", lambda org, lines, truth: {})
    elsewhere = tmp_path / "elsewhere"
    (elsewhere / "g").mkdir(parents=True)
    monkeypatch.setenv("IDTRACK_REPRO_FAMILIES", str(elsewhere))
    CFG.reset()
    ctx = EX.Emptier("tools", (O,))
    with pytest.raises(SystemExit, match="family G's folder .* is not the data root's"):
        EX.EXERCISES["tools"].emptier(ctx)
    assert ctx.written == []


def test_every_experiment_of_the_group_has_its_emptier():
    for name in ("rebuild", "recount", "reliability", "sequence", "survey", "tools"):
        assert EX.EXERCISES[name].asks and EX.EXERCISES[name].emptier is not None
