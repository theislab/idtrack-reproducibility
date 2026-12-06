"""The stand-ins of the exercise `standin` for the experiments authority_record, connected, contests, crossmodal,
knowledge and portal (experiments/_standins/), on made inputs: each writes its files in the format of the answer step
it stands in for, from the experiment's own route, and with the sealed units emptied every other byte is the same."""
import gzip
import io
import json
import os

import pandas as pd
import pytest

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments import exercise as EX
from idtrack_reproducibility.experiments import fold as FO

O = "homo_sapiens"
GENES = [f"ENSG{i:011d}" for i in range(60)]
SEALED = [g for g in GENES if FO.drawn(g) == "sealed"]
OPEN = [g for g in GENES if FO.drawn(g) == "open"]


@pytest.fixture
def made_root(tmp_path, monkeypatch):
    """A configuration whose data root is `tmp_path/data`; returns the experiments' folder."""
    for k in list(os.environ):
        if k.startswith("IDTRACK_"):
            monkeypatch.delenv(k)
    (tmp_path / "idtrack-repro.toml").write_text('[data]\nroot = "data"\n')
    monkeypatch.setenv("IDTRACK_REPRO_CONFIG", str(tmp_path / "idtrack-repro.toml"))
    CFG.reset()
    yield tmp_path / "data" / "experiments"
    CFG.reset()


def _write(path, text, gz=False):
    path.parent.mkdir(parents=True, exist_ok=True)
    if gz:
        with gzip.open(path, "wt") as fh:
            fh.write(text)
    else:
        path.write_text(text)


def _tsv(header, rows):
    return "\t".join(header) + "\n" + "".join("\t".join(map(str, r)) + "\n" for r in rows)


def _read(path):
    """The text of a file (gzip by the name)."""
    path = str(path)
    if path.endswith(".gz"):
        with gzip.open(path, "rt") as fh:
            return fh.read()
    with open(path) as fh:
        return fh.read()


def _twice(name, organisms=(O,)):
    """{path: (bytes of the first pass, bytes of the second)} of a stand-in run without and with the sealed units
    emptied, each pass into the same empty places."""
    out = {}
    for empty in (False, True):
        ctx = EX.Standin(name, tuple(organisms), empty)
        EX.EXERCISES[name].standin(ctx)
        for p in ctx.written:
            with open(p, "rb") as fh:
                out.setdefault(p, []).append(fh.read())
        for p in ctx.written:
            os.remove(p)
    return out


def _changed_lines(first, second, gz):
    a = (gzip.decompress(first) if gz else first).decode().splitlines()
    b = (gzip.decompress(second) if gz else second).decode().splitlines()
    assert len(a) == len(b)
    return [(x, y) for x, y in zip(a, b) if x != y]


# --- portal ---------------------------------------------------------------------------------------------------------


def test_the_portal_standin_is_the_records_tiers_with_sealed_lineages_emptied(made_root):
    from idtrack_reproducibility.experiments.portal import answers as AN
    from idtrack_reproducibility.experiments.portal import truth as TR

    d = made_root / "portal" / "derived"
    a, b, c, s = OPEN[0], OPEN[1], OPEN[2], SEALED[0]
    _write(d / "lists.tsv", _tsv(["migration", "organism", "feature_id", "renamed_to"],
                                 [("schema_5_0", O, a, ""), ("schema_5_0", O, b, ""), ("schema_7_0", O, s, ""),
                                  ("schema_5_0", O, c, "")]))
    truth = []
    for gid, unit, cls, succ, tx in ((a, a, "replaced", "ENSG1", ""), (b, b, "tx_replaced", "", "ENSG2|ENSG3"),
                                     (s, s, "merged_into_present", "ENSG4", ""), (c, s, "replaced", "ENSG5", "")):
        truth.append({**{k: "" for k in TR.COLUMNS}, "migration": "schema_7_0" if gid == s else "schema_5_0",
                      "organism": O, "feature_id": gid, "lineage_unit": unit, "fold": FO.fold(unit),
                      "record_class": cls, "record_successors": succ, "tx_successors": tx})
    _write(d / f"truth_{O}.tsv", _tsv(TR.COLUMNS, [[r[k] for k in TR.COLUMNS] for r in truth]))
    out = _twice("portal")
    (path, (first, second)), = out.items()
    assert path.endswith(f"derived/answers_{EX.LABEL}_{O}.tsv")
    rows = pd.read_csv(io.BytesIO(first), sep="\t", dtype=str, keep_default_na=False)
    assert list(rows.columns) == AN.COLUMNS
    best = {(r.feature_id, r.mode): (r.best, r.status, r.tie) for r in rows.itertuples()}
    assert best[(a, "recorded")] == best[(a, "inferred")] == ("ENSG1", "converted", "0")
    assert best[(b, "recorded")] == ("", "unresolved", "0") and best[(b, "inferred")] == ("ENSG2|ENSG3", "tie", "1")
    assert best[(s, "recorded")][0] == "ENSG4" and rows.from_release[rows.feature_id == s].iloc[0] == "110"
    changed = _changed_lines(first, second, False)
    assert {x.split("\t")[2] for x, _ in changed} == {s, c}  # the id c is of a sealed lineage
    assert all(y.split("\t")[9] == "" and y.split("\t")[6] == "unresolved" for _, y in changed)


# --- authority_record -----------------------------------------------------------------------------------------------


def test_the_authority_standin_is_the_record_routes_with_sealed_identifiers_emptied(made_root):
    from idtrack_reproducibility.experiments.authority_record import answers as AN

    e = made_root / "authority_record"
    opened = [f"HGNC:{i}" for i in range(100) if FO.drawn(f"HGNC:{i}") == "open"]
    units = {"R:1": opened[0], "R:2": opened[1], "S:1": opened[2],
             "R:3": next(f"HGNC:{i}" for i in range(100) if FO.drawn(f"HGNC:{i}") == "sealed")}
    for task, qids in (("retired", ("R:1", "R:2", "R:3")), ("symbols", ("S:1",))):
        _write(e / "lines" / f"{task}_{O}.tsv.gz", _tsv(["qid", "unit"], [(q, units[q]) for q in qids]), gz=True)
        _write(e / "queries" / f"{task}_{O}.tsv", _tsv(["qid", "identifier", "from_release", "to_release"],
                                                       [(q, q, 100 + i % 2, 116) for i, q in enumerate(qids)]))
    _write(e / "routes" / f"retired_{O}.tsv.gz", _tsv(["qid", "route", "targets"], [
        ("R:1", "release_aware", "G1"), ("R:1", "record_tiers", "G1"), ("R:2", "release_aware", ""),
        ("R:2", "record_tiers", "G2,G3"), ("R:3", "release_aware", "G4"), ("R:3", "record_tiers", "G4"),
        ("R:1", "updater", "G9")]), gz=True)
    _write(e / "routes" / f"symbols_{O}.tsv.gz", _tsv(["qid", "route", "targets"], [
        ("S:1", "release_aware", "G5"), ("S:1", "exact_symbol", "G6")]), gz=True)
    out = _twice("authority_record")
    first, second = out[str(e / "answers" / f"retired_{O}_idtrack-{EX.LABEL}.tsv.gz")]
    rows = [x.split("\t") for x in gzip.decompress(first).decode().splitlines()]
    assert rows[0] == AN.COLUMNS
    got = {(r[0], r[1]): (r[7], r[3]) for r in rows[1:]}
    assert got[("R:1", "idtrack_recorded")] == ("G1", "converted") and got[("R:2", "idtrack_recorded")][0] == ""
    assert got[("R:2", "idtrack_inferred")] == ("G2,G3", "tie") and got[("R:3", "idtrack_inferred")][0] == "G4"
    assert [r[0] for r in rows[1:]] == ["R:1", "R:3", "R:1", "R:3", "R:2", "R:2"]  # by release, then mode
    assert {x.split("\t")[0] for x, _ in _changed_lines(first, second, True)} == {"R:3"}
    first, second = out[str(e / "answers" / f"symbols_{O}_idtrack-{EX.LABEL}.tsv.gz")]
    assert [x.split("\t")[7] for x in gzip.decompress(first).decode().splitlines()[1:]] == ["G5", "G5"]
    assert first == second


# --- connected ------------------------------------------------------------------------------------------------------


def test_the_connected_standin_is_the_walk_the_table_and_ensembls_pairs(made_root, monkeypatch):
    from idtrack_reproducibility.experiments._standins import connected as CN
    from idtrack_reproducibility.experiments.connected import pairs as PA
    from idtrack_reproducibility.experiments.connected import score as SC

    d = made_root / "connected" / "derived"
    s = next(f"P{i:05d}" for i in range(999) if FO.drawn(f"P{i:05d}") == "sealed")
    o1, o2 = [f"P{i:05d}" for i in range(999) if FO.drawn(f"P{i:05d}") == "open"][:2]
    _write(d / "truth" / f"sequence_{O}.tsv.gz", _tsv(["family", "identifier", "last_release", "cluster", "fold"], [
        ("uniprot_reviewed", o1, 90, "ENSG1", "open"), ("uniprot_reviewed", s, 80, "ENSG2", "sealed"),
        ("ncbi_gene", o2, 70, "", "open")]), gz=True)
    walked = {"ENSG1": "ENSG1", "ENSG2": "ENSG7;ENSG8", "": ""}
    seen = []

    def release_walk(units, organism):
        seen.append(units)
        return [walked[g] for g in units.last_genes]
    gid = next(str(i) for i in range(10, 99) if FO.drawn(str(i)) == "open")
    tables = {"uniprot_reviewed": {o1: {"ENSG1"}, s: {"ENSG2"}}, "ncbi_gene": {gid: {"ENSG3"}}}
    monkeypatch.setattr(SC, "release_walk", release_walk)
    monkeypatch.setattr(SC, "biomart_table", lambda organism, family: tables.get(family, {}))
    monkeypatch.setattr(PA, "load_protein", lambda: (pd.DataFrame({"Uniprot_Acc": [o1, s, f"{s}-2", f"{o1}-2"]}),
                                                     None))
    monkeypatch.setattr(PA, "load_rna", lambda: (None, pd.DataFrame({"geneid": [gid, "", "11"]})))
    out = _twice("connected")
    first, second = out[str(d / "census" / f"{O}.tsv.gz")]
    census = pd.read_csv(io.BytesIO(first), sep="\t", dtype=str, compression="gzip", keep_default_na=False)
    assert first == second and list(census.columns) == CN.CENSUS_COLUMNS
    assert dict(zip(census.identifier, census.last_genes)) == {o1: "ENSG1", s: "ENSG2", o2: ""}
    assert set(census.at_last_any) == {"False"} and list(seen[0].identifier) == list(census.identifier)
    head = ("identifier\tdatabase\tmode\tstatus\tread_at\tbest_genes\tall_genes\tbest_bridges\tentry_genes\t"
            "alternative_locus_genes\ttie\tnotes\terror\tfamily\tpackage_version")
    first, second = out[str(d / "answers" / EX.LABEL / f"{O}.tsv.gz")]
    text = gzip.decompress(first).decode()
    assert text.splitlines()[0] == head
    assert f"{s}\t\tinferred\ttie\t\tENSG7;ENSG8\tENSG7;ENSG8\t\t\t\tTrue" in text
    changed = _changed_lines(first, second, True)
    assert len(changed) == 2 and all(x.startswith(s) and "\tunresolved\t\t\t" in y for x, y in changed)
    first, second = out[str(d / "answers" / EX.LABEL / f"controls_{O}.tsv.gz")]
    assert gzip.decompress(first).decode().splitlines()[0] == head
    assert {x.split("\t")[0] for x, _ in _changed_lines(first, second, True)} == {s}
    first, second = out[str(d / "pairs" / f"idtrack_{EX.LABEL}.tsv.gz")]
    rows = [x.split("\t") for x in gzip.decompress(first).decode().splitlines()]
    assert rows[0] == ["side", "identifier", "status", "best_genes", "bridges", "package_version"]
    got = {(r[0], r[1]): r[3] for r in rows[1:]}
    assert got[("protein", o1)] == "ENSG1" and got[("protein_base", s)] == "ENSG2" and got[("rna", gid)] == "ENSG3"
    assert got[("protein", f"{s}-2")] == "" and ("rna", "") not in got
    changed = {(x.split("\t")[0], x.split("\t")[1]) for x, _ in _changed_lines(first, second, True)}
    # the base accession is emptied only where every accession of it is sealed
    assert changed == {("protein", s)} | ({("protein_base", s)} if FO.drawn(f"{s}-2") == "sealed" else set())


# --- knowledge ------------------------------------------------------------------------------------------------------


def test_the_knowledge_standin_is_the_baseline_and_a_question_of_mixed_units_kept(made_root, monkeypatch):
    from idtrack_reproducibility.experiments.knowledge import answers as A
    from idtrack_reproducibility.experiments.knowledge import names as N
    from idtrack_reproducibility.harness import harness_lib as H

    k = made_root / "knowledge"
    hs = next(f"HGNC:{i}" for i in range(999) if FO.drawn(f"HGNC:{i}") == "sealed")
    ho = next(f"HGNC:{i}" for i in range(999) if FO.drawn(f"HGNC:{i}") == "open")
    _write(k / "tables" / "entries.tsv.gz", _tsv(["collection", "symbol", "second", "release_at_date", "truth"], [
        ("c1", "AAA", "", 90, hs), ("c1", "BBB", "", 90, ho), ("c2", "BBB", "", 100, hs), ("c2", "CCC", "x", 90, hs)]),
        gz=True)
    _write(k / "tables" / "places_entries.tsv.gz", _tsv(["collection", "symbol", "release_at_date"],
                                                        [("gwas", "CCC", 90)]), gz=True)
    ra = "release_aware"
    _write(k / "updaters" / "release_aware.tsv.gz", _tsv(["route", "symbol", "from_release", "status", "best",
                                                          "match"], [
        (ra, "AAA", 90, "one", "ENSG1", "exact"), (ra, "BBB", 90, "several", "ENSG2|ENSG3", "exact"),
        (ra, "BBB", 100, "one", "ENSG2", "exact"), (ra, "CCC", 90, "not_a_name", "", "none")]), gz=True)

    class Hgnc:
        def authority(self, symbol):
            return ({ho}, "approved") if symbol == "CCC" else (set(), "none")
    monkeypatch.setattr(N, "Hgnc", Hgnc)
    monkeypatch.setattr(H, "gtf_genes", lambda org, rel, region=None: {"ENSG9": {"gene_name": "aaa"},
                                                                       "ENSG2": {"gene_name": "BBB"}})
    out = _twice("knowledge")
    first, second = out[str(k / "answers" / EX.LABEL / "answers.tsv.gz")]
    rows = [x.split("\t") for x in gzip.decompress(first).decode().splitlines()]
    assert tuple(rows[0]) == A.COLUMNS
    got = {(r[0], r[1], r[2]): (r[3], r[4]) for r in rows[1:]}
    assert got[("idtrack_none", "AAA", "")] == ("converted", "ENSG9") and got[("idtrack_none", "CCC", "")][0] == \
        "not_found"
    assert got[("idtrack_date", "BBB", "90")] == ("tie", "ENSG2|ENSG3") == got[("idtrack_date_recorded", "BBB", "90")]
    changed = {(x.split("\t")[0], x.split("\t")[1], x.split("\t")[2]) for x, _ in _changed_lines(first, second, True)}
    # AAA is asked for a sealed unit alone; BBB at 100 too; BBB undated and CCC are asked for an open unit as well
    assert changed == {("idtrack_none", "AAA", ""), ("idtrack_date", "AAA", "90"),
                       ("idtrack_date_recorded", "AAA", "90"), ("idtrack_date", "BBB", "100"),
                       ("idtrack_date_recorded", "BBB", "100")}
    assert json.loads(out[str(k / "answers" / EX.LABEL / "manifest.json")][0])["label"] == EX.LABEL


# --- crossmodal -----------------------------------------------------------------------------------------------------


def test_the_crossmodal_standin_is_the_coalesced_route_undated(made_root):
    from idtrack_reproducibility.experiments.crossmodal import answers as A

    c = made_root / "crossmodal"
    us, uo = SEALED[0], OPEN[0]
    _write(c / "queries" / "legacy.tsv.gz", _tsv(["task", "table", "row", "reading", "organism", "string",
                                                   "from_release", "to_release", "from_database", "bridges"], [
        ("legacy", "t1", "r1", "idtrack", O, "11", "", 102, "EntrezGene", 1),
        ("legacy", "t1", "r1", "idtrack_dated", O, "11", "self", 102, "EntrezGene", 1),
        ("legacy", "t1", "r2", "idtrack", O, "12", "", 102, "EntrezGene", 1),
        ("legacy", "t1", "r2", "idtrack_dated", O, "12", "self", 102, "EntrezGene", 1),
        ("legacy", "t1", "r3", "idtrack", O, "", "", 102, "EntrezGene", 1),
        ("legacy", "t1", "r1", "idtrack", "mus_musculus", "13", "", 102, "EntrezGene", 1)]), gz=True)
    _write(c / "routes" / "legacy.tsv.gz", _tsv(["task", "table", "row", "route", "answer", "via"], [
        ("legacy", "t1", "r1", "coalesced", "ENSG1", "ncbi_record"),
        ("legacy", "t1", "r1", "symbol_exact", "ENSG9", ""),
        ("legacy", "t1", "r2", "coalesced", "ENSG2|ENSG3", "committee")]), gz=True)
    _write(c / "tables" / "legacy" / "units.tsv.gz", _tsv(["task", "table", "row", "unit", "fold"], [
        ("legacy", "t1", "r1", uo, "open"), ("legacy", "t1", "r2", us, "sealed"),
        ("legacy", "t1", "r3", us, "sealed")]),
        gz=True)
    out = _twice("crossmodal")
    first, second = out[str(c / "answers" / EX.LABEL / f"legacy__{O}.tsv.gz")]
    rows = [x.split("\t") for x in gzip.decompress(first).decode().splitlines()]
    assert tuple(rows[0]) == A.COLUMNS and len(rows) == 6
    got = {(r[2], r[3]): r for r in rows[1:]}
    assert got[("r1", "idtrack_dated")][6] == "" and got[("r1", "idtrack_dated")][9] == "ENSG1"
    assert got[("r2", "idtrack")][8:10] == ["tie", "ENSG2|ENSG3"] and got[("r3", "idtrack")][8] == "empty"
    changed = _changed_lines(first, second, True)
    assert {x.split("\t")[2] for x, _ in changed} == {"r2"} and all(y.split("\t")[9] == "" for _, y in changed)
    first, second = out[str(c / "answers" / EX.LABEL / f"legacy__dating_{O}.tsv")]
    assert first == second
    assert first.decode().splitlines() == ["\t".join(A.DATING), "legacy\tt1\tidtrack_dated\t2\t\t\t\t2"]
    assert str(c / "answers" / EX.LABEL / f"legacy__manifest_{O}.json") in out


# --- contests -------------------------------------------------------------------------------------------------------


def test_the_contests_standin_is_ensembls_record_with_rows_sealed_under_every_truth_emptied(made_root, monkeypatch):
    from idtrack_reproducibility.experiments.contests import contest as CT
    from idtrack_reproducibility.experiments.contests import reference as RF
    from idtrack_reproducibility.experiments.contests import truths as TT
    from idtrack_reproducibility.experiments._standins import contests as SC
    from idtrack_reproducibility.harness import harness_lib as H

    r_open, r_sealed, kept = OPEN[0], SEALED[0], OPEN[1]
    lineage_sealed = SEALED[1]

    class Truth:
        def __init__(self, org, target):
            g = lambda *ids: {x: {"gene_version": "1"} for x in ids}  # noqa: E731
            if org == "danio_rerio":
                self.rels, self.genes, self.present, self.assembly = [], {}, {}, {}
                self.sessions = {1: dict(old_release="100", new_release="116", old_assembly="GRCz11",
                                         new_assembly="GRCz11")}
                self.succ = {}
                return
            self.rels = [100, 116]
            self.genes = {100: g(r_open, r_sealed, kept), 116: g(kept, "ENSGNEW")}
            self.present = {r_open: {100}, r_sealed: {100}, kept: {100, 116}, "ENSGNEW": {116}}
            self.assembly = {100: "GRCh38", 116: "GRCh38"}
            self.sessions = {1: dict(old_release="100", new_release="116", old_assembly="GRCh38",
                                     new_assembly="GRCh38")}
            self.succ = {1: {r_open: {"ENSGNEW", kept}, r_sealed: {None}}}

        def walk_fwd(self, gene, a, b, strict, living=False):
            return {r_open: {"ENSGNEW", kept}, r_sealed: {"ENSGNEW"}}.get(gene, set())

    monkeypatch.setattr("idtrack_reproducibility.harness.make_queries.Truth", Truth)
    monkeypatch.setattr(H, "truth_dir", lambda org: "/nonexistent")
    ar = made_root / "authority_record" / "tables"
    _write(ar / "ensembl_ids_danio_rerio.tsv.gz", _tsv(["gene_id", "last_release", "retired"],
                                                         [("ENSDARG1", 100, 1), ("ENSDARG2", 116, 0)]), gz=True)

    class Table:
        def __init__(self, units):
            self.units = units

        def unit_of(self, key, lineages=None):
            return self.units.get(key[0], ""), ""
    # under the sequence truth r_sealed's lineage is sealed; under the gene's truth so is r_sealed; kept's lineage too
    monkeypatch.setattr(CT, "load_truths", lambda *a: {("sequence", O): Table({r_sealed: lineage_sealed,
                                                                                kept: lineage_sealed,
                                                                                r_open: r_open}),
                                                         ("molecules", O): Table({r_sealed: r_sealed, kept: kept})})
    monkeypatch.setattr(TT, "lineages", lambda path: {})
    monkeypatch.setattr(TT, "committees", lambda path, b, how: Table({}))
    out = _twice("contests")
    ref = made_root / "contests" / EX.LABEL / "reference"
    first, second = out[str(ref / f"{O}.tsv.gz")]
    rows = [x.split("\t") for x in gzip.decompress(first).decode().splitlines()]
    assert rows[0] == RF.COLUMNS
    got = {r[1]: dict(zip(RF.COLUMNS, r)) for r in rows[1:]}
    assert set(got) == {r_open, r_sealed} and got[r_open]["record"] == got[r_open]["keys"] == f"{kept};ENSGNEW"
    assert (got[r_open]["read"], got[r_open]["relation"], got[r_open]["top"]) == ("100", "same", "several_forks:")
    changed = _changed_lines(first, second, True)
    assert [x.split("\t")[1] for x, _ in changed] == [r_sealed]  # kept is listed at the target: no unit of the set
    for name in (f"{O}_listed.tsv", f"{O}_forks.tsv", f"{O}_census.json"):
        a, b = out[str(ref / name)]
        assert a == b
    assert out[str(ref / f"{O}_forks.tsv")][0].decode().splitlines()[1:] == [f"{O}\tgene\tsame\t2\t1"]
    census = json.loads(out[str(ref / f"{O}_census.json")][0])
    assert census["census"]["relations"] == {"same": {"ids": 2, "patterns": {"1111": 2}}}
    listed = out[str(ref / f"{O}_listed.tsv")][0].decode().splitlines()
    assert listed[1].split("\t")[:7] == [O, "100", "116", "same", "3", "1", "0"]
    held = [x.split("\t") for x in gzip.decompress(out[str(ref / "danio_rerio.tsv.gz")][0]).decode().splitlines()]
    assert [(r[0], r[1], r[2]) for r in held[1:]] == [("retired", "ENSDARG1", "100")]
    # every output `reference_held_out` declares is written, so that the unit is whole and `held_out` may run after it
    from idtrack_reproducibility.experiments import spine as SP
    unit = next(u for u in SP.units(["contests"]).values() if u.id == "contests:reference_held_out")
    assert all(str(made_root / "contests" / w.replace("{label}", EX.LABEL)) in out for w in unit.step.writes)
    assert str(made_root / "contests" / EX.LABEL / "keys" / "danio_rerio.tsv") not in out  # no key continuity asked
    keys = made_root / "contests" / EX.LABEL / "keys" / f"{O}.tsv"
    schemes = made_root / "contests" / EX.LABEL / "schemes" / "homo_sapiens_sealed.tsv"
    assert out[str(keys)][0].count(b"\n") == 1 and out[str(schemes)][0].count(b"\n") == 1
    assert SC.History.relation.__doc__
