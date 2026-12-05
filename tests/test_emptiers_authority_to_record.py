"""The emptiers of the second run of the exercise `split` for the experiments authority_record, connected, contests,
crossmodal, expression_twice, knowledge, portal and record (experiments/_standins/), on made inputs: each rewrites the
files of IDTrack's answers that the summaries read in their own format, with the answer of every question whose units
all lie outside the half the code publishes left empty, every other row byte for byte as it was, and writes nothing
but the files `Emptier.out` gives it."""
import gzip
import io
import os

import pandas as pd
import pytest

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments import exercise as EX
from idtrack_reproducibility.experiments import fold as FO

O = "homo_sapiens"
LABEL = "v-made"
MINE = ("authority_record", "connected", "contests", "crossmodal", "expression_twice", "knowledge", "portal", "record")


@pytest.fixture
def made(tmp_path, monkeypatch):
    """A configuration of a split whose data root is `tmp_path/data` and whose label is `LABEL`; returns the
    experiments' folder. The fold is the split's: a unit sealed as drawn is withheld, an open one split again."""
    for k in list(os.environ):
        if k.startswith("IDTRACK_"):
            monkeypatch.delenv(k)
    (tmp_path / "idtrack-repro.toml").write_text(f'[data]\nroot = "data"\n[experiments]\nlabel = "{LABEL}"\n')
    monkeypatch.setenv("IDTRACK_REPRO_CONFIG", str(tmp_path / "idtrack-repro.toml"))
    CFG.reset()
    monkeypatch.setattr(FO, "exercise", lambda: "split")
    (tmp_path / "data" / "experiments").mkdir(parents=True)
    yield tmp_path / "data" / "experiments"
    CFG.reset()


def _units(prefix, n=400):
    """(open, withheld, sealed by the second salt) units named `<prefix><i>`, under the split's fold."""
    out = {"open": [], FO.WITHHELD: [], "sealed": []}
    for i in range(n):
        u = f"{prefix}{i}"
        out[FO.fold(u)].append(u)
    return out["open"], out[FO.WITHHELD], out["sealed"]


def _write(path, text, gz=False):
    path.parent.mkdir(parents=True, exist_ok=True)
    if gz:
        with gzip.open(path, "wt") as fh:
            fh.write(text)
    else:
        path.write_text(text)


def _tsv(header, rows):
    return "\t".join(header) + "\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows)


def _snapshot(folder):
    out = {}
    for dp, _, fns in os.walk(folder):
        for f in fns:
            with open(os.path.join(dp, f), "rb") as fh:
                out[os.path.join(dp, f)] = fh.read()
    return out


def _empty(name, organisms=(O,)):
    """Run an experiment's emptier: {rewritten path: (its bytes before, the bytes written in its place)}. Nothing but
    the files `out` gave is written, and no file of the data root is changed."""
    root = CFG.get().root
    before = _snapshot(root)
    ctx = EX.Emptier(name, tuple(organisms))
    EX.EXERCISES[name].emptier(ctx)
    after = _snapshot(root)
    assert {p: b for p, b in after.items() if p in before} == before
    assert set(after) - set(before) == {p + ".emptied.tmp" for p in ctx.written}
    return {p: (before[p], after[p + ".emptied.tmp"]) for p in ctx.written}


def _text(data, gz):
    return (gzip.decompress(data) if gz else data).decode()


def _changed(first, second, gz):
    """[(line before, line after)] of the lines that differ; the header and the number of lines are the same."""
    a, b = _text(first, gz).split("\n"), _text(second, gz).split("\n")
    assert len(a) == len(b) and a[0] == b[0]
    return [(x, y) for x, y in zip(a, b) if x != y]


def test_every_experiment_of_the_group_has_its_emptier():
    for name in MINE:
        assert EX.EXERCISES[name].emptier is not None, name
        assert EX.EXERCISES[name].emptier.__doc__, name


# --- authority_record -----------------------------------------------------------------------------------------------


def test_the_authority_answers_are_emptied_by_the_lines_committee_identifier(made):
    from idtrack_reproducibility.experiments.authority_record import answers as AN

    e = made / "authority_record"
    op, wh, se = _units("HGNC:")
    units = {"R:1": op[0], "R:2": wh[0], "R:3": se[0], "S:1": op[1], "S:2": se[1]}
    _write(e / "lines" / f"retired_{O}.tsv.gz", _tsv(["qid", "unit"], [(q, units[q]) for q in ("R:1", "R:2", "R:3")]),
           gz=True)
    _write(e / "lines" / f"symbols_{O}.tsv.gz", _tsv(["qid", "unit"], [(q, units[q]) for q in ("S:1", "S:2")]),
           gz=True)
    # R:4 is left out of the lines (its unit withheld): its unit is its dated reading's identifier, else attachment's
    _write(e / "tables" / f"ensembl_ids_{O}.tsv.gz", _tsv(["gene_id", "d_id", "a_id"], [
        ("1", op[0], ""), ("4", "", wh[1]), ("6", op[2], wh[2])]), gz=True)

    def answer(qid, route, targets, status="converted", notes="NC1,NC2", dbs="HGNC"):
        return [qid, route, "0.2.0", status, notes, "symbol", 1, targets, len(targets.split(",")), 1, dbs, ""]
    for task, qids in (("retired", ("R:1", "R:2", "R:3", "R:4", "R:5", "R:6")), ("symbols", ("S:1", "S:2"))):
        rows = [answer(q, r, "ENSG1,ENSG2") for r in ("idtrack_recorded", "idtrack_inferred") for q in qids]
        _write(e / "answers" / f"{task}_{O}_idtrack-{LABEL}.tsv.gz", _tsv(AN.COLUMNS, rows), gz=True)
    out = _empty("authority_record")
    first, second = out[str(e / "answers" / f"retired_{O}_idtrack-{LABEL}.tsv.gz")]
    assert second[:2] == b"\x1f\x8b"
    changed = _changed(first, second, True)
    assert sorted({x.split("\t")[0] for x, _ in changed}) == ["R:2", "R:3", "R:4"]  # R:5 has no unit, R:6 is open
    assert all(y.split("\t")[3:] == ["unresolved", "", "", "0", "", "0", "0", "", ""] for _, y in changed)
    assert all(x.split("\t")[:3] == y.split("\t")[:3] for x, y in changed)
    first, second = out[str(e / "answers" / f"symbols_{O}_idtrack-{LABEL}.tsv.gz")]
    assert {x.split("\t")[0] for x, _ in _changed(first, second, True)} == {"S:2"}


# --- connected ------------------------------------------------------------------------------------------------------


def test_the_connected_answers_controls_and_pairs_are_emptied_by_identifier(made):
    from idtrack_reproducibility.experiments._standins import connected as CN

    d = made / "connected" / "derived"
    op, wh, se = _units("P")

    def answers(ids):
        rows = [CN._answer(i, "uniprot_reviewed", m, ["ENSG1", "ENSG2"], False) for i in ids
                for m in ("inferred", "recorded")]
        df = pd.DataFrame(rows, columns=CN.ANSWER_COLUMNS)
        df["read_at"], df["notes"] = "110", 'a "quoted"\tnote'  # kept rows keep their quoting byte for byte
        return df
    (d / "answers" / LABEL).mkdir(parents=True)
    CN._write(answers([op[0], wh[0], se[0]]), str(d / "answers" / LABEL / f"{O}.tsv.gz"))
    CN._write(answers([f"{op[1]}.3", f"{wh[1]}.2"]), str(d / "answers" / LABEL / f"controls_{O}.tsv.gz"))
    (d / "pairs").mkdir()
    a = op[2]
    b = next(x for x in wh[2:] if FO.fold(f"{x}-2") == "open")  # an isoform of it lies in the open half
    c = next(x for x in se[2:] if FO.fold(f"{x}-2") != "open")  # its isoform too lies outside
    pairs = [("protein", a), ("protein", b), ("protein", f"{b}-2"), ("protein", c), ("protein", f"{c}-2"),
             ("protein_base", a), ("protein_base", b), ("protein_base", c), ("rna", "7157")]
    CN._write(pd.DataFrame([dict(side=s, identifier=q, status="converted", best_genes="ENSG5", bridges=0,
                                 package_version="0.2.0") for s, q in pairs], columns=CN.PAIR_COLUMNS),
              str(d / "pairs" / f"idtrack_{LABEL}.tsv.gz"))
    _write(d / "census" / f"{O}.tsv.gz", "organism\tidentifier\tlast_genes\n", gz=True)
    out = _empty("connected")
    assert str(d / "census" / f"{O}.tsv.gz") not in out
    first, second = out[str(d / "answers" / LABEL / f"{O}.tsv.gz")]
    changed = _changed(first, second, True)
    got = pd.read_csv(io.BytesIO(second), sep="\t", dtype=str, keep_default_na=False, compression="gzip")
    assert list(got.columns) == CN.ANSWER_COLUMNS
    assert sorted({x.split("\t")[0] for x, _ in changed}) == sorted([wh[0], se[0]]) and len(changed) == 4
    gone = got[got.identifier.isin([wh[0], se[0]])]
    assert set(gone.status) == {"unresolved"} and set(gone.best_genes) | set(gone.read_at) | set(gone.notes) == {""}
    assert set(gone.tie) == {"False"} and set(gone.database) == {""} and set(gone.family) == {"uniprot_reviewed"}
    first, second = out[str(d / "answers" / LABEL / f"controls_{O}.tsv.gz")]
    assert {x.split("\t")[0] for x, _ in _changed(first, second, True)} == {f"{wh[1]}.2"}  # unit without version
    first, second = out[str(d / "pairs" / f"idtrack_{LABEL}.tsv.gz")]
    changed = {tuple(x.split("\t")[:2]) for x, _ in _changed(first, second, True)}
    # the base accession is emptied only where every accession of it is outside the half; the RNA's gene id never
    assert changed == {("protein", b), ("protein", c), ("protein", f"{c}-2"), ("protein_base", c)}


# --- contests -------------------------------------------------------------------------------------------------------


class _Table:
    def __init__(self, units):
        self.units = units

    def unit_of(self, key, lineages=None):
        return self.units.get(key[0], ""), ""


def test_the_contests_statements_are_emptied_where_every_unit_of_the_row_is_outside(made, monkeypatch):
    from idtrack_reproducibility.experiments._standins import contests as SC
    from idtrack_reproducibility.experiments.contests import contest as CT
    from idtrack_reproducibility.experiments.contests import reference as RF
    from idtrack_reproducibility.experiments.contests import scheme_readings as SR
    from idtrack_reproducibility.experiments.contests import truths as TT

    op, wh, se = _units("ENSG")
    r1, r2, l1, l2, l3 = "ENSGR1", "ENSGR2", "ENSGL1", "ENSGL2", "ENSGL3"
    seq = {r1: op[0], r2: wh[0], l1: wh[1], l2: se[0], l3: se[1]}
    mol = {r1: wh[2], r2: se[2], l1: se[3], l2: wh[3], l3: wh[4]}
    monkeypatch.setattr(CT, "load_truths", lambda *a: {("sequence", O): _Table(seq), ("molecules", O): _Table(mol)})
    monkeypatch.setattr(TT, "lineages", lambda path: {})
    # l1's dated committee reading is open (`tables.first_exception_authorities` splits it by that unit), l2's is not
    monkeypatch.setattr(TT, "committee_dated_living", lambda path: {l1: ("ENSGX", op[1], "open"),
                                                                    l2: ("ENSGX", wh[5], FO.WITHHELD),
                                                                    l3: ("ENSGX", op[2], "open")})
    monkeypatch.setattr(TT, "committees", lambda path, b, how: _Table({"ENSDARG1": wh[6], "ENSDARG2": op[3]}))

    def row(kind, gene, read, own):
        r = SC._row(kind, gene, [f"{gene}.1"], read, 116, "same", own, ["ENSG9", "ENSG8"])
        return dict(r, record_forked=1, top="several_forks:", nearest="ENSG9:overlap", first_holder="ENSG9",
                    first_release=100, first_reach="ENSG9", place_compared=0)
    ref = made / "contests" / LABEL / "reference"
    rows = [row("retired", r1, 100, 0), row("retired", r2, 100, 0), row("listed", l1, 105, 1),
            row("listed", l2, 105, 1), row("listed", l3, 105, 0)]
    _write(ref / f"{O}.tsv.gz", _tsv(RF.COLUMNS, [[r[k] for k in RF.COLUMNS] for r in rows]), gz=True)
    held = [row("retired", g, 100, 0) for g in ("ENSDARG1", "ENSDARG2", "ENSDARG3")]
    _write(ref / "danio_rerio.tsv.gz", _tsv(RF.COLUMNS, [[r[k] for k in RF.COLUMNS] for r in held]), gz=True)
    for name in (f"{O}_listed.tsv", f"{O}_forks.tsv", f"{O}_census.json"):
        _write(ref / name, "x\n")
    _write(made / "contests" / LABEL / "keys" / f"{O}.tsv", "database\n")
    pmids = {"1": op[4], "2": wh[7], "3": se[4]}
    for name, ps in (("homo_sapiens.tsv", ("1", "2")), ("homo_sapiens_sealed.tsv", ("3", "1"))):
        _write(made / "contests" / LABEL / "schemes" / name, _tsv(SR.COLUMNS, [
            (pmids[p], f"s{p}", "id", 100, 116, "same", "EntrezGene", p, "NCBI", 1, "ENSG1;ENSG2") for p in ps]))
    out = _empty("contests")
    assert sorted(os.path.relpath(p, made / "contests" / LABEL) for p in out) == [
        "reference/danio_rerio.tsv.gz", f"reference/{O}.tsv.gz", "schemes/homo_sapiens.tsv",
        "schemes/homo_sapiens_sealed.tsv"]
    first, second = out[str(ref / f"{O}.tsv.gz")]
    changed = _changed(first, second, True)
    # r1's lineage is open; l1's dated reading is; l3 is not listed at the target, so its dated reading is no unit
    assert [x.split("\t")[1] for x, _ in changed] == [r2, l2, l3]
    empty = SC.emptied(rows[1])
    for x, y in changed:
        a, b = dict(zip(RF.COLUMNS, x.split("\t"))), dict(zip(RF.COLUMNS, y.split("\t")))
        assert {k: b[k] for k in SC.STATEMENT_COLUMNS} == {k: str(empty[k]) for k in SC.STATEMENT_COLUMNS}
        assert {k: a[k] for k in RF.COLUMNS if k not in SC.STATEMENT_COLUMNS} == \
            {k: b[k] for k in RF.COLUMNS if k not in SC.STATEMENT_COLUMNS}
        assert b["record"] == b["content"] == b["place"] == b["keys"] == "" and b["top"] == "one_gene:"
    first, second = out[str(ref / "danio_rerio.tsv.gz")]
    assert [x.split("\t")[1] for x, _ in _changed(first, second, True)] == ["ENSDARG1"]  # ENSDARG3: no unit
    for name, gone in (("homo_sapiens.tsv", {"2"}), ("homo_sapiens_sealed.tsv", {"3"})):
        first, second = out[str(made / "contests" / LABEL / "schemes" / name)]
        changed = _changed(first, second, False)
        assert {x.split("\t")[1][1:] for x, _ in changed} == gone
        assert all(y.split("\t")[-1] == "" and x.split("\t")[:-1] == y.split("\t")[:-1] for x, y in changed)


# --- crossmodal -----------------------------------------------------------------------------------------------------


def test_the_crossmodal_answers_and_datings_are_emptied_by_the_rows_and_tables_units(made):
    from idtrack_reproducibility.experiments.crossmodal import answers as A

    c = made / "crossmodal"
    op, wh, se = _units("U")
    q = [("t1", "r1", "idtrack", "a", ""), ("t1", "r1", "idtrack_dated", "a", "self"),
         ("t1", "r2", "idtrack_dated", "b", "self"), ("t1", "r3", "idtrack", "", ""),
         ("t1", "r4", "idtrack", "d", ""), ("t2", "q1", "idtrack_dated", "e", "self"),
         ("t2", "q2", "idtrack", "f", "")]
    _write(c / "queries" / "legacy.tsv.gz", _tsv(["task", "table", "row", "reading", "organism", "string",
                                                   "from_release", "to_release", "from_database", "bridges"],
                                                  [("legacy", t, r, g, O, s, f, 116, "", 1) for t, r, g, s, f in q]),
           gz=True)
    _write(c / "tables" / "legacy" / "units.tsv.gz", _tsv(["task", "table", "row", "unit", "fold"], [
        ("legacy", "t1", "r1", op[0], ""), ("legacy", "t1", "r2", wh[0], ""), ("legacy", "t1", "r3", se[0], ""),
        ("legacy", "t1", "r4", op[1], ""), ("legacy", "t1", "r4", wh[1], ""), ("legacy", "t2", "q1", wh[2], ""),
        ("legacy", "t2", "q2", se[1], "")]), gz=True)
    dated = {"t1": "105", "t2": "98"}
    rows = []
    for t, r, g, s, f in q:
        fr = dated[t] if f == "self" else f
        rows.append([t if k == "table" else r if k == "row" else g if k == "reading" else s if k == "string"
                     else fr if k == "from_release" else "legacy" if k == "task" else "0" if k == "member"
                     else "116" if k == "to_release" else "empty" if k == "status" and not s
                     else "converted" if k == "status" else "ENSG1" if k in ("best", "all") and s
                     else "1" if k in ("bridges", "fallback", "other_readings") and s
                     else "x" if s and k in ("match", "read_release", "from_databases", "decided_by", "notes")
                     else "" for k in A.COLUMNS])
    _write(c / "answers" / LABEL / f"legacy__{O}.tsv.gz", _tsv(A.COLUMNS, rows), gz=True)
    _write(c / "answers" / LABEL / f"legacy__dating_{O}.tsv", _tsv(A.DATING, [
        ("legacy", "t1", "idtrack_dated", 2, "104|105", 1, 105, 0), ("legacy", "t2", "idtrack_dated", 1, "98", 0,
                                                                     98, 0)]))
    _write(c / "answers" / LABEL / f"legacy__manifest_{O}.json", "{}\n")
    out = _empty("crossmodal", organisms=())
    assert len(out) == 2
    first, second = out[str(c / "answers" / LABEL / f"legacy__{O}.tsv.gz")]
    changed = _changed(first, second, True)
    got = {(x.split("\t")[1], x.split("\t")[2], x.split("\t")[3]): y.split("\t") for x, y in changed}
    # r1 is open, r3 asks no string, r4 has an open unit beside a withheld one; t2's every unit is outside
    assert set(got) == {("t1", "r2", "idtrack_dated"), ("t2", "q1", "idtrack_dated"), ("t2", "q2", "idtrack")}
    for k, y in got.items():
        f = dict(zip(A.COLUMNS, y))
        assert f["status"] == "unresolved" and f["best"] == f["all"] == f["read_release"] == f["notes"] == ""
        assert f["fallback"] == f["other_readings"] == "0" and f["string"]
    assert dict(zip(A.COLUMNS, got[("t1", "r2", "idtrack_dated")]))["from_release"] == "105"  # t1's dating stays
    assert dict(zip(A.COLUMNS, got[("t2", "q1", "idtrack_dated")]))["from_release"] == ""
    first, second = out[str(c / "answers" / LABEL / f"legacy__dating_{O}.tsv")]
    assert _changed(first, second, False) == [("legacy\tt2\tidtrack_dated\t1\t98\t0\t98\t0",
                                               "legacy\tt2\tidtrack_dated\t1\t\t\t\t1")]


# --- expression_twice -----------------------------------------------------------------------------------------------


def test_the_expression_routes_are_emptied_by_the_earlier_tables_gene(made):
    e = made / "expression_twice"
    op, wh, se = _units("ENSG")
    _write(e / "prepared" / "genes_v8.tsv", _tsv(["row", "id"], [(0, op[0]), (1, f"{wh[0]}_PAR_Y"), (2, se[0]),
                                                                  (3, f"{op[1]}_PAR_Y")]))
    d = e / "routes" / f"idtrack-{LABEL}"
    for route in ("idtrack", "idtrack_strict"):
        _write(d / f"{route}.tsv", _tsv(["old_row", "rows", "ids", "outside"], [
            (0, "5", "ENSG5", ""), (1, "6;7", "ENSG6;ENSG7", "ENSG8"), (2, "", "", ""), (3, "9", "ENSG9", "")]))
    _write(d / "idtrack_raw.tsv", "old_row\tquery\tbest\n")
    out = _empty("expression_twice")
    assert sorted(out) == [str(d / "idtrack.tsv"), str(d / "idtrack_strict.tsv")]
    for first, second in out.values():
        assert _changed(first, second, False) == [("1\t6;7\tENSG6;ENSG7\tENSG8", "1\t\t\t")]


# --- knowledge ------------------------------------------------------------------------------------------------------


def test_the_knowledge_answers_are_emptied_where_every_entry_that_asks_is_outside(made, monkeypatch):
    from idtrack_reproducibility.experiments.knowledge import answers as A
    from idtrack_reproducibility.experiments.knowledge import names as N

    k = made / "knowledge"
    op, wh, se = _units("HGNC:")
    _write(k / "tables" / "entries.tsv.gz", _tsv(["collection", "symbol", "second", "release_at_date", "truth"], [
        ("c1", "AAA", "", 90, wh[0]), ("c1", "BBB", "", 90, op[0]), ("c2", "BBB", "", 100, se[0]),
        ("c2", "CCC", "x", 90, wh[1])]), gz=True)
    _write(k / "tables" / "places_entries.tsv.gz", _tsv(["collection", "symbol", "release_at_date"],
                                                        [("gwas", "CCC", 90)]), gz=True)

    class Hgnc:
        def authority(self, symbol):
            return ({op[1]}, "approved") if symbol == "CCC" else (set(), "none")
    monkeypatch.setattr(N, "Hgnc", Hgnc)
    rows = [(route, s, r, "converted", "ENSG1", "ENSG1|ENSG2", 1, "exact", 1, "N1")
            for s, r in (("AAA", ""), ("BBB", ""), ("CCC", ""), ("DDD", "")) for route in ("idtrack_none",)]
    rows += [(route, s, r, "tie", "ENSG1|ENSG2", "ENSG1|ENSG2", 0, "exact", 0, "")
             for s, r in (("AAA", 90), ("BBB", 90), ("BBB", 100), ("CCC", 90))
             for route in ("idtrack_date", "idtrack_date_recorded")]
    _write(k / "answers" / LABEL / "answers.tsv.gz", _tsv(A.COLUMNS, rows), gz=True)
    _write(k / "answers" / LABEL / "manifest.json", "{}\n")
    out = _empty("knowledge")
    (first, second), = out.values()
    changed = _changed(first, second, True)
    # AAA is asked by a withheld unit alone, BBB at 100 by a sealed one; BBB undated and CCC by an open unit too
    assert {tuple(x.split("\t")[:3]) for x, _ in changed} == {
        ("idtrack_none", "AAA", ""), ("idtrack_date", "AAA", "90"), ("idtrack_date_recorded", "AAA", "90"),
        ("idtrack_date", "BBB", "100"), ("idtrack_date_recorded", "BBB", "100")}
    assert all(y.split("\t")[3:] == ["unresolved", "", "", "", "", "0", ""] for _, y in changed)


# --- portal ---------------------------------------------------------------------------------------------------------


def test_the_portal_answers_are_emptied_by_the_lineage_unit(made):
    from idtrack_reproducibility.experiments.portal import answers as AN

    d = made / "portal" / "derived"
    op, wh, se = _units("ENSG")
    ids = {"ENSG1": op[0], "ENSG2": wh[0], "ENSG3": se[0], "ENSG4": op[0]}
    _write(d / f"truth_{O}.tsv", _tsv(["migration", "feature_id", "lineage_unit"],
                                      [("schema_5_0", g, u) for g, u in ids.items()]))
    rows = [dict(migration="schema_5_0", organism=O, feature_id=g, from_release=104, to_release=110, mode=m,
                 status="tie", notes="N1", match="id", best="ENSG7|ENSG8", all="ENSG7|ENSG8", best_bridges="0|1",
                 tie=1, idtrack="0.2.0", idtrack_commit="abc", graph="g.npz", seconds=0.5)
            for g in ids for m in ("recorded", "inferred")]
    _write(d / f"answers_{LABEL}_{O}.tsv", _tsv(AN.COLUMNS, [[r[c] for c in AN.COLUMNS] for r in rows]))
    out = _empty("portal")
    (first, second), = out.values()
    changed = _changed(first, second, False)
    assert sorted(x.split("\t")[2] for x, _ in changed) == ["ENSG2", "ENSG2", "ENSG3", "ENSG3"]
    for x, y in changed:
        a, b = dict(zip(AN.COLUMNS, x.split("\t"))), dict(zip(AN.COLUMNS, y.split("\t")))
        assert b == dict(a, status="unresolved", notes="", match="", best="", all="", best_bridges="", tie="0")


# --- record ---------------------------------------------------------------------------------------------------------


def test_the_record_answers_of_every_pair_are_emptied_by_the_lineage(made, monkeypatch):
    from idtrack_reproducibility.experiments.record import answers as AN
    from idtrack_reproducibility.experiments.record import history as HI

    op, wh, se = _units("ENSG")
    lineage = {"ENSGA": op[0], "ENSGB": wh[0], "ENSGC": se[0], "ENSGD": op[0]}
    made_histories = []

    class History:
        def __init__(self, org):
            made_histories.append(org)

        def lineages(self):
            return type("L", (), {"find": staticmethod(lambda x: lineage.get(x, x))})()
    monkeypatch.setattr(HI, "History", History)
    d = made / "record" / "answers" / LABEL / O
    names = ("R100_T116_recorded", "R100_T116_bridges", "R90_T110_bridges")
    for name in names:
        _write(d / f"{name}.tsv.gz", _tsv(AN.COLS, [(g, "converted", 100, 1, "ENSG9;ENSG8", 1, 0) for g in lineage]),
               gz=True)
        _write(d / f"{name}.json", "{}\n")
    out = _empty("record", organisms=())
    assert made_histories == [O]
    assert sorted(out) == sorted(str(d / f"{n}.tsv.gz") for n in names)
    for first, second in out.values():
        assert _changed(first, second, True) == [
            (f"{g}\tconverted\t100\t1\tENSG9;ENSG8\t1\t0", f"{g}\tlost\t\t0\t\t0\t") for g in ("ENSGB", "ENSGC")]
