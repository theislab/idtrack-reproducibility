"""Experiment `crossmodal`, its shared machinery: the kinds of identifier string, the one rule that scores one answer,
the coalesced route and its fixed orders, the store's index, and the scoring of a task on invented data (the fold
applied to IDTrack's readings, the paired differences, the graph's own contribution, the withdrawn identifiers)."""
import gzip
import os

import pandas as pd
import pytest

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal import score as S
from idtrack_reproducibility.experiments.crossmodal import steps as ST
from idtrack_reproducibility.experiments.crossmodal import store as SO
from idtrack_reproducibility.experiments.crossmodal import tasks as T


@pytest.mark.parametrize("s, kind", [
    ("ENSG00000141510", "ensembl_gene"), ("ENSMUSG00000059552.14", "ensembl_gene"), ("ENST00000269305", "ensembl_transcript"),
    ("ENSP00000269305.4", "ensembl_protein"), ("9606.ENSP00000269305", "string_protein"), ("P04637", "uniprot"),
    ("A0A024R161", "uniprot"), ("P04637-2", "uniprot_isoform"), ("sp|P04637|P53_HUMAN", "uniprot_header"),
    ("IPI00025087.1", "ipi"), ("NM_000546.6", "refseq"), ("1556003_a_at", "probe_set"), ("ILMN_1343291", "probe_set"),
    ("7157", "ncbi_gene"), ("TP53", "name"), ("C14orf128", "name"), ("", "empty"), ("NA", "empty"), ("?", "empty")])
def test_kind(s, kind):
    assert C.kind(s) == kind


def test_verdict():
    t = frozenset({"G1"})
    assert C.verdict(frozenset(), t, "decided") == "none"
    assert C.verdict(frozenset({"G1"}), t, "decided") == "right"
    assert C.verdict(frozenset({"G1", "G2"}), t, "decided") == "tie"
    assert C.verdict(frozenset({"G2"}), t, "decided") == "another"
    assert C.verdict(frozenset({"G2"}), t, "undecided") is None
    assert C.verdict(frozenset(), frozenset(), "none") == "rightly_none"
    assert C.verdict(frozenset({"G2"}), frozenset(), "none") == "answered_none"


def test_coalesce_takes_the_first_source_that_names_a_gene():
    src = {"a": [set(), {"X"}, set()], "b": [{"Y"}, {"Z"}, set()]}
    ans, via = C.coalesce(src, ["a", "b"])
    assert ans == [frozenset({"Y"}), frozenset({"X"}), frozenset()]
    assert via == ["b", "a", ""]


def test_design_fixes_every_coalesced_order_and_the_readings():
    d = C.design()
    assert set(d["task"]) == set(T.TASKS)
    for task in T.TASKS:
        roles = C.roles(task)
        assert "coalesced" in roles.values() and "idtrack" in roles.values()
        for route, role in roles.items():
            if role in ("coalesced", "coalesced_other"):
                order = C.order(task, route)
                assert len(order) >= 2 and all(o in roles and roles[o] in ("source", "usual", "own_key") for o in order)


def test_wilson():
    lo, hi = C.wilson(50, 100)
    assert lo == pytest.approx(0.4038, abs=1e-3) and hi == pytest.approx(0.5962, abs=1e-3)
    assert C.wilson(0, 0)[0] != C.wilson(0, 0)[0]  # nan


def test_store_import_checks_the_recorded_digest(tmp_path, monkeypatch):
    monkeypatch.setenv("IDTRACK_CROSSMODAL_STORE", str(tmp_path / "store"))
    src = tmp_path / "f.txt"
    src.write_text("abc\n")
    digest = SO.sha256(str(src))
    with pytest.raises(ValueError):
        SO.import_local("t", "x/f.txt", str(src), "https://example.org/f.txt", "2026-11-30T00:00:00Z", "0" * 64)
    p = SO.import_local("t", "x/f.txt", str(src), "https://example.org/f.txt", "2026-11-30T00:00:00Z", digest)
    assert open(p).read() == "abc\n"
    assert SO.read_index("t")["x/f.txt"]["status"] == "imported"
    assert SO.stored("t", "x/f.txt") == p


def _task(tmp_path, monkeypatch, n=60):
    """An invented task `legacy` (its design rows are the real ones): every tenth unit undecided, the coalesced route
    wrong on every seventh, IDTrack silent on every eleventh."""
    monkeypatch.setenv("IDTRACK_CROSSMODAL_STORE", str(tmp_path / "store"))
    rows, routes, answers = [], [], []
    for i in range(n):
        unit = f"S{i}|{i}"
        rows.append(dict(task="legacy", table="T1" if i < n // 2 else "T2", row=str(i), unit=unit,
                         fold=FO.fold_or_none(unit), cluster="T1" if i < n // 2 else "T2", organism="homo_sapiens",
                         target_release="102", id=str(i), id_db="ncbi_gene", id_kind="ncbi_gene",
                         id_status="withdrawn" if i % 13 == 0 else "live", name=f"S{i}", truth=f"G{i}",
                         truth_status="undecided" if i % 10 == 0 else "decided", truth_by="data", near=f"G{i}|N{i}"))
        for route, a in (("symbol_exact", f"G{i}" if i % 3 else ""), ("ncbi_record", ""), ("ensembl_release", ""),
                         ("committee", ""), ("coalesced", "" if i % 5 == 0 else (f"N{i}" if i % 7 == 0 else f"G{i}")),
                         ("coalesced_ensembl_first", f"G{i}")):
            routes.append(dict(task="legacy", table=rows[-1]["table"], row=str(i), route=route, answer=a, via=""))
        for reading in ("idtrack", "idtrack_dated", "idtrack_recorded", "idtrack_name"):
            answers.append(dict(task="legacy", table=rows[-1]["table"], row=str(i), reading=reading, member="0",
                                string=str(i), from_release="", to_release="102", status="converted",
                                best="" if i % 11 == 0 else f"G{i}", all="", bridges="0", match="",
                                read_release="80", from_databases="", decided_by="", fallback="0", reasons="",
                                other_readings="0"))
    C.write_tsv(pd.DataFrame(rows), C.tables("legacy", "units.tsv.gz"), C.UNIT_COLUMNS)
    C.write_tsv(pd.DataFrame(routes), C.routes_file("legacy"), C.ROUTE_COLUMNS)
    C.write_tsv(pd.DataFrame(answers), C.answers("x", "legacy__homo_sapiens.tsv.gz"))
    # the task's target genes: the harmonized matrices' gene map, read from the `uc_lncrna` store
    from idtrack_reproducibility.experiments.crossmodal.legacy import fetch as LF
    monkeypatch.setenv("IDTRACK_CROSSMODAL_UC_LNCRNA_STORE", str(tmp_path / "uc_lncrna"))
    C.write_tsv(pd.DataFrame({"id": [f"{g}{i}" for i in range(n) for g in "GN"], "gene": ""}), LF.probemap())
    return pd.DataFrame(rows)


def test_score_writes_three_halves_and_keeps_the_held_out_rows_of_idtrack_in_the_sealed_twins(tmp_path, monkeypatch):
    units = _task(tmp_path, monkeypatch)
    monkeypatch.setattr(S, "JUDGES", {})  # the generic rule, not the task's own judge
    sealed_units = sorted(units.loc[units["fold"] == "sealed", "unit"])
    seen = frozenset(sealed_units[:3])
    monkeypatch.setattr(FO, "seen", lambda experiment, path=None: seen if experiment == "crossmodal" else frozenset())
    S.main(["x", "legacy"])
    lines = C.read_tsv(C.scores("x", "legacy", "lines.tsv.gz"))
    idt = lines[lines["role"].str.startswith("idtrack")]
    assert len(idt[idt["fold"] == "sealed"]) and (idt["class"] != "sealed").all()  # every half is scored
    assert "lines.tsv.gz" in "".join(ST.SEALED) and not any("lines.tsv.gz" in p for p in ST.PUBLISH)
    r = C.read_tsv(C.scores("x", "legacy", "rates.tsv"))
    rs = C.read_tsv(C.scores("x", "legacy", "rates_sealed.tsv"))
    assert list(r.columns) == list(rs.columns) and {"judged_units", "left_out_seen"} <= set(r.columns)
    assert set(r.loc[r["role"] == "idtrack", "half"]) == {"open"}  # the published file: IDTrack's open half only
    composed = ("coalesced", "coalesced_other")  # sources tried in turn: sealed as IDTrack's are
    assert set(rs["half"]) == {"sealed", "both"} and set(rs["role"]) <= set(C.IDT_ROLES) | set(composed)
    assert set(r.loc[r["role"].isin(composed), "half"]) == {"open"}
    assert set(rs.loc[rs["role"] == "coalesced", "half"]) == {"sealed", "both"}
    assert set(r.loc[r["role"] == "usual", "half"]) == {"open", "sealed", "both"}
    # the sealed half and both leave out the units seen, and say how many
    dec = units[units["truth_status"] == "decided"]
    for half, want in (("open", dec[dec["fold"] == "open"]), ("sealed", dec[(dec["fold"] == "sealed") &
                                                                          ~dec["unit"].isin(seen)]),
                       ("both", dec[~dec["unit"].isin(seen)])):
        x = pd.concat([r, rs])
        x = x[(x["route"] == "idtrack") & (x["half"] == half) & (x["table"] == "all") & (x["per"] == "row")].iloc[0]
        assert int(x["units"]) == len(want) and int(x["judged_units"]) == want["unit"].nunique()
        assert int(x["left_out_seen"]) == (0 if half == "open" else len(seen))
    open_dec = dec[dec["fold"] == "open"]
    x = r[(r["route"] == "coalesced") & (r["half"] == "open") & (r["table"] == "all") & (r["per"] == "row")].iloc[0]
    i = open_dec["row"].astype(int)
    assert int(x["units"]) == len(open_dec)
    assert int(x["none"]) == int((i % 5 == 0).sum())
    assert int(x["another"]) == int(((i % 7 == 0) & (i % 5 != 0)).sum())
    go = C.read_tsv(C.scores("x", "legacy", "graph_only.tsv"))
    gs = C.read_tsv(C.scores("x", "legacy", "graph_only_sealed.tsv"))
    assert set(go["fold"]) == {"open"} and set(gs["fold"]) == {"sealed"}
    assert set(pd.concat([go, gs])["row"].astype(int) % 5) == {0} and (go["answer"] != "").all()
    for name in ("paired.tsv", "graph_only_summary.tsv", "withdrawn.tsv", "denominator.tsv", "panel.tsv"):
        pub = C.read_tsv(C.scores("x", "legacy", name))
        twin = C.read_tsv(C.scores("x", "legacy", C.sealed_twin(name)))
        assert {"half", "judged_units", "left_out_seen"} <= set(pub.columns), name
        assert list(pub.columns) == list(twin.columns) and set(twin["half"]) == {"sealed", "both"}, name
        uses = {"withdrawn.tsv": lambda d: d["route"].isin(("idtrack", "coalesced")),
                "denominator.tsv": lambda d: d["column"] == "id_answered"}.get(name, lambda d: d["half"] != "")
        assert set(pub.loc[uses(pub), "half"]) == {"open"}, name  # no held-out row of IDTrack is published
        assert uses(twin).all(), name
    p = C.read_tsv(C.scores("x", "legacy", "paired_sealed.tsv"))
    assert {"right_diff_low_cluster", "right_diff_low_unit", "harm", "restored"} <= set(p.columns)
    w = C.read_tsv(C.scores("x", "legacy", "withdrawn.tsv"))
    assert set(w["id_status"]) <= {"withdrawn"} and set(w.loc[w["route"] == "coalesced", "half"]) == {"open"}
    assert os.path.exists(C.scores("x", "legacy", "cases.tsv"))


def test_an_organism_nothing_was_developed_on_is_held_out_on_every_half():
    df = pd.DataFrame({"half": ["open", "sealed", "both", "open", "open"], "route": ["i", "i", "i", "i", "c"]})
    orgs = ["homo_sapiens", "homo_sapiens", "homo_sapiens", "homo_sapiens;danio_rerio", "danio_rerio"]
    pub, sealed = C.split_sealed(df, (df["route"] == "i").to_numpy(), organisms=orgs)
    assert list(pub.index) == [0, 4] and list(sealed.index) == [1, 2, 3]
    assert C.sealed_twin("a/b/rates.tsv") == "a/b/rates_sealed.tsv"
    assert C.sealed_twin("a/lines.tsv.gz") == "a/lines_sealed.tsv.gz"


def test_steps_declare_every_task_and_the_shared_steps():
    names = [s.name for s in ST.STEPS]
    assert len(names) == len(set(names))
    for t in T.TASKS:
        assert {f"{t}_fetch", f"{t}_units", f"{t}_routes", f"{t}_score"} <= set(names)
    assert {"answers", "report"} <= set(names)
    for s in ST.STEPS:
        assert s.measured
    for pat, _src, rep, _why in ST.SOURCES:
        assert rep in ("exact", "stored") and pat.split("/")[0] in T.TASKS


def test_several_genes_are_scored_by_expectation_for_every_route():
    lines = pd.DataFrame({"class": ["right", "tie", "tie", "another", "none", "answered_none"],
                          "answer": ["G1", "G1|G2", "G1|G2|G3", "G9", "", "G9"],
                          "truth": ["G1", "G1", "G1", "G1", "G1", ""]})
    rx, ax = S.expectation(lines)
    assert rx == pytest.approx([1, 0.5, 1 / 3, 0, 0, 0])
    assert ax == pytest.approx([0, 0.5, 2 / 3, 1, 0, 1])


def test_report_gathers_the_sealed_twins_and_summarises_the_open_half_only(tmp_path, monkeypatch):
    from idtrack_reproducibility.experiments.crossmodal import report as RP

    _task(tmp_path, monkeypatch)
    monkeypatch.setattr(S, "JUDGES", {})
    S.main(["x", "legacy"])
    RP.main(["x"])
    for name in RP.TABLES:
        assert os.path.exists(C.scores("x", name))
    for name in RP.TWINS:
        t = C.read_tsv(C.scores("x", name))
        assert set(t["half"]) == {"sealed", "both"}, name
        assert f"scores/{{label}}/{name}" in ST.SEALED and f"scores/{{label}}/{name}" not in ST.PUBLISH
    r = C.read_tsv(C.scores("x", "rates.tsv"))
    assert set(r.loc[r["role"].isin(C.IDT_ROLES), "half"]) == {"open"}
    assert "the open half" in open(C.scores("x", "summary.txt")).readline()


def _lines(n=40, routes=(("idtrack", "idtrack"), ("usual_route", "usual"))):
    """Made lines of one table: unit `U<i>`, every route right on even rows, on another gene on odd ones."""
    rows = []
    for i in range(n):
        unit = f"U{i}"
        for route, role in routes:
            rows.append(dict(table="T", row=str(i), unit=unit, fold=FO.fold(unit), route=route, role=role,
                             answer=f"G{i}", **{"class": "right" if i % 2 == 0 else "another"}, near_flag="0"))
    return pd.DataFrame(rows)


def _seen_one(monkeypatch, lines):
    unit = sorted(lines.loc[lines["fold"] == "sealed", "unit"])[0]
    monkeypatch.setattr(FO, "seen", lambda experiment, path=None: frozenset({unit}) if experiment == "crossmodal"
                        else frozenset())
    return unit


def _check_halves(t, lines, seen, count="units", per=None):
    """Each route's rows give the open half, the sealed half without the unit seen, both; IDTrack's held-out rows
    (sealed, both) are the twin's, the rest published."""
    per = per or (lambda d: len(d))
    want = {"open": lines[lines["fold"] == "open"], "sealed": lines[(lines["fold"] == "sealed") &
                                                                   (lines["unit"] != seen)],
            "both": lines[lines["unit"] != seen]}
    for half, d in want.items():
        x = t[(t["route"] == "idtrack") & (t["half"] == half)]
        assert int(x[count].sum()) == per(d[d["route"] == "idtrack"]), half
        assert int(x["left_out_seen"].iloc[0]) == (0 if half == "open" else 1)
    pub, sealed = C.split_sealed(t, t["role"].isin(C.IDT_ROLES).to_numpy())
    assert set(pub.loc[pub["route"] == "idtrack", "half"]) == {"open"}
    assert set(pub.loc[pub["route"] == "usual_route", "half"]) == set(FO.HALVES)
    assert set(sealed["half"]) == {"sealed", "both"} and set(sealed["route"]) == {"idtrack"}


def test_mutations_breakdown_on_three_halves(monkeypatch):
    from idtrack_reproducibility.experiments.crossmodal.mutations import breakdown as B

    lines = _lines()
    seen = _seen_one(monkeypatch, lines)
    units = pd.DataFrame({"table": "T", "row": [str(i) for i in range(40)],
                          "id": ["" if i % 3 else str(i) for i in range(40)], "year": "2012"})
    t = B.breakdown(lines, units)
    assert {"judged_units", "left_out_seen"} <= set(t.columns)
    _check_halves(t[t["by"] == "year"], lines, seen)


def test_pqtl_calls_on_three_halves(monkeypatch):
    from idtrack_reproducibility.experiments.crossmodal.pqtl import calls as CA

    lines = _lines()
    seen = _seen_one(monkeypatch, lines)
    rows = pd.DataFrame({"chrom": "1", "pos": "100"}, index=[str(i) for i in range(40)])
    places = {f"G{i}": ("1", 100) for i in range(40)}
    truth = {str(i): "cis" for i in range(40)}
    t = pd.DataFrame(CA.calls(lines, truth, rows, places))
    _check_halves(t, lines, seen, count="rows")
    assert (t["judged_units"] == t["rows"]).all()


def test_network_links_are_sealed_when_either_protein_is(monkeypatch):
    from idtrack_reproducibility.experiments.crossmodal.network import edges as E

    lines = _lines(12)
    seen = _seen_one(monkeypatch, lines)
    first = lines.drop_duplicates("row")
    fold_of, unit_of = dict(zip(first["row"], first["fold"])), dict(zip(first["row"], first["unit"]))
    links = [(str(i), str(j)) for i in range(12) for j in range(i + 1, 12)] + [("0", "absent")]
    got = {h: (hl, left) for h, hl, left in E.link_halves(links, fold_of, unit_of)}
    is_open = {r for r, f in fold_of.items() if f == "open"}
    s_row = first.loc[first["unit"] == seen, "row"].iloc[0]
    assert set(got["open"][0]) == {lk for lk in links if lk[0] in is_open and lk[1] in is_open}
    assert all(s_row not in lk and not set(lk) <= is_open for lk in got["sealed"][0])
    assert got["sealed"][1] == 1 and len(got["both"][0]) == len(got["open"][0]) + len(got["sealed"][0])
    assert ("0", "absent") not in got["both"][0]
    cls = {"idtrack": dict(zip(first["row"], ["right"] * 12))}
    answered = {"idtrack": dict(zip(first["row"], [True] * 12))}
    assert E.count(got["open"][0], cls, answered)[0]["idtrack"]["kept_right"] == len(got["open"][0])


def test_chromatin_unpaired_on_three_halves(monkeypatch):
    from idtrack_reproducibility.experiments.crossmodal.chromatin import outcome as O

    lines = _lines(routes=(("idtrack", "idtrack"), ("usual_route", "usual"), ("ncbi_record", "source")))
    lines.loc[lines["route"] == "ncbi_record", "answer"] = ""
    seen = _seen_one(monkeypatch, lines)
    t = O.unpaired(lines)
    t["role"] = t["route"].map({"idtrack": "idtrack", "usual_route": "usual", "ncbi_record": "source"})
    t["units"] = t["right"] + t["another"]
    _check_halves(t, lines, seen)


def test_legacy_biotype_on_three_halves(monkeypatch):
    from idtrack_reproducibility.experiments.crossmodal.legacy import biotype as BT

    lines = _lines(routes=(("idtrack", "idtrack"),))
    seen = _seen_one(monkeypatch, lines)
    t = BT.by_biotype({"only_idtrack": (lines, "answer", "class")}, {f"G{i}": "protein_coding" for i in range(40)})
    for half, n in (("open", (lines["fold"] == "open").sum()),
                    ("sealed", ((lines["fold"] == "sealed") & (lines["unit"] != seen)).sum())):
        assert int(t.loc[t["half"] == half, "rows"].iloc[0]) == n
    assert list(t["left_out_seen"]) == [0, 1, 1]


def _open_rows(t):
    """The rows a published file holds of a summary (the open half), as text, whatever the dtypes."""
    return t[t["half"] == "open"].astype(str).reset_index(drop=True)


def _sealed_rows_changed(lines, cls="another"):
    """The same lines with IDTrack's rows on the sealed half moved to `cls` and to another gene."""
    other = lines.copy()
    on = (other["fold"] == "sealed") & (other["route"] == "idtrack")
    other.loc[on, "class"] = cls
    other.loc[on, "answer"] = "G999"
    return other


def test_the_rows_only_one_route_answers_are_counted_on_every_table_of_the_units():
    lines = _lines(40)
    lines["table"] = ["T1" if int(r) < 20 else "T2" for r in lines["row"]]
    t2_open = lines[(lines["table"] == "T2") & (lines["fold"] == "open")].index
    side = lines[lines["route"] == "idtrack"].drop(index=t2_open, errors="ignore")  # T2 holds sealed rows alone
    got = pd.DataFrame(S.summary_of("legacy", side, "only_idtrack", ["T1", "T2", "T3"]))
    assert sorted(set(zip(got["table"], got["half"]))) == sorted((t, h) for t in ("all", "T1", "T2", "T3")
                                                                    for h in FO.HALVES)
    without = pd.DataFrame(S.summary_of("legacy", side[side["fold"] == "open"], "only_idtrack", ["T1", "T2", "T3"]))
    changed = pd.DataFrame(S.summary_of("legacy", _sealed_rows_changed(side), "only_idtrack", ["T1", "T2", "T3"]))
    pd.testing.assert_frame_equal(_open_rows(got), _open_rows(without))
    pd.testing.assert_frame_equal(_open_rows(got), _open_rows(changed))
    assert int(got.loc[(got["table"] == "T2") & (got["half"] == "open"), "rows"].iloc[0]) == 0
    empty = pd.DataFrame(S.summary_of("legacy", pd.DataFrame(), "only_coalesced", ["T1"]))
    assert len(empty) == 2 * len(FO.HALVES) and (empty["rows"] == 0).all()


def test_ncbi_unpaired_has_every_class_whatever_the_sealed_half_holds(monkeypatch):
    from idtrack_reproducibility.experiments.crossmodal.chromatin import outcome as O

    lines = _lines(routes=(("idtrack", "idtrack"), ("usual_route", "usual"), ("ncbi_record", "source")))
    lines.loc[lines["route"] == "ncbi_record", "answer"] = ""
    a, b = O.unpaired(lines), O.unpaired(_sealed_rows_changed(lines, "answered_none"))
    assert list(a.columns) == ["table", "route", "half", *C.CLASSES, "judged_units", "left_out_seen"]
    assert list(a.columns) == list(b.columns) and all(str(t) == "int64" for t in a[list(C.CLASSES)].dtypes)
    pd.testing.assert_frame_equal(_open_rows(a), _open_rows(b))


def test_legacy_biotype_publishes_the_open_halfs_grid_and_every_class(monkeypatch):
    from idtrack_reproducibility.experiments.crossmodal.legacy import biotype as BT

    lines = _lines(routes=(("idtrack", "idtrack"),))
    bt = {f"G{i}": "protein_coding" for i in range(40)}
    bt["G999"] = "processed_pseudogene"
    a = BT.by_biotype({"only_idtrack": (lines, "answer", "class")}, bt)
    b = BT.by_biotype({"only_idtrack": (_sealed_rows_changed(lines, "tie"), "answer", "class")}, bt)
    assert list(a.columns) == ["side", "biotype", "half", "rows", *BT.CLASSES, "judged_units", "left_out_seen"]
    assert all(str(t) == "int64" for t in b[list(BT.CLASSES)].dtypes)
    assert set(b.loc[b["half"] == "open", "biotype"]) == {"protein_coding"}
    assert "processed_pseudogene" in set(b.loc[b["half"] == "sealed", "biotype"])
    pd.testing.assert_frame_equal(_open_rows(a), _open_rows(b))


def test_a_network_link_stands_by_one_of_its_units_and_the_split_keeps_every_open_link(monkeypatch):
    from idtrack_reproducibility.experiments.crossmodal.network import edges as E

    opens = [u for u in (f"U{i}" for i in range(400)) if FO.drawn(u) == "open"][:30]
    sealed = next(u for u in (f"U{i}" for i in range(400)) if FO.drawn(u) == "sealed")
    assert E.link_unit(opens[0], sealed, frozenset()) == sealed == E.link_unit(sealed, opens[0], frozenset())
    assert E.link_unit(opens[0], opens[1], frozenset()) == opens[0]
    assert E.link_unit(sealed, opens[0], frozenset({opens[0]})) == opens[0]  # a unit seen first
    # the exercise `split`: the drawn sealed unit is withheld, and the open units split by the second salt
    monkeypatch.setattr(FO, "exercise", lambda: "split")
    monkeypatch.setattr(FO, "seen", lambda experiment, path=None: frozenset())
    rows = [str(i) for i in range(len(opens))] + ["s"]
    unit_of = dict(zip(rows, opens + [sealed]))
    fold_of = {r: FO.fold(u) for r, u in unit_of.items()}
    assert fold_of["s"] == FO.WITHHELD and {fold_of[r] for r in rows[:-1]} == {"open", "sealed"}
    links = [(a, b) for i, a in enumerate(rows) for b in rows[i + 1:]]
    got = {h: hl for h, hl, _ in E.link_halves(links, fold_of, unit_of)}
    every_open = [lk for lk in links if "s" not in lk]
    assert sorted(got["both"]) == sorted(every_open)
    assert sorted(got["open"]) == sorted(lk for lk in every_open if fold_of[lk[0]] == fold_of[lk[1]] == "open")


def test_the_dating_of_the_tables_is_the_experiments_instrument_table():
    assert set(ST.INSTRUMENT) == {"scores/{label}/dating.tsv"}
    assert set(ST.INSTRUMENT) <= set(ST.PUBLISH)


def _network_dating(tmp_path, monkeypatch, sealed_sequence):
    """The network dating's check run on a made table of 40 proteins: their sequences, the dated release's and the
    target's translations made; a sealed protein's sequence is `sealed_sequence`. Returns (published, twin)."""
    from idtrack_reproducibility.experiments.crossmodal.network import dating as ND
    from idtrack_reproducibility.experiments.crossmodal.proteomes import sequence as SQ
    monkeypatch.setenv("IDTRACK_CROSSMODAL_STORE", str(tmp_path / "store"))
    org, table = "homo_sapiens", "v12:homo_sapiens"
    prots = [f"ENSP{i:011d}" for i in range(40)]
    seqs = {p: (sealed_sequence if FO.fold(p) == "sealed" else "MK") + str(i % 3) for i, p in enumerate(prots)}
    C.write_tsv(pd.DataFrame([dict(version="12", organism=org)]), C.tables("network", "tables.tsv"))
    C.write_tsv(pd.DataFrame([dict(task="network", table=table, row=p, unit=p, fold=C.fold_of(p), cluster=table,
                                   organism=org, version="12") for p in prots]), C.tables("network", "units.tsv.gz"))
    C.write_tsv(pd.DataFrame([dict(table=table, reading="idtrack_dated", release="100-102", band="100-102",
                                   margin="3")]), C.answers("x", "network__dating_homo_sapiens.tsv"))
    monkeypatch.setattr(ND.U, "sequences", lambda v, o: dict(seqs))
    monkeypatch.setattr(SQ, "translations_file", lambda task, o, rel=None: f"t{rel}")
    monkeypatch.setattr(SQ, "protein_sequences", lambda path: {p: "MK" + str(i % 3) for i, p in enumerate(prots)
                                                               if i % 4 or path == f"t{C.TARGET}"})
    ND.main(["x"])
    path = C.scores("x", "network", "dating.tsv")
    return C.read_tsv(path), C.read_tsv(C.sealed_twin(path))


def test_the_network_datings_check_is_counted_by_halves_and_its_held_out_rows_lie_in_the_twin(tmp_path, monkeypatch):
    """The check of a table's dating by sequence judges IDTrack protein by protein: its counts are written for the
    open half, the sealed half and both, the open half published, the sealed half and both in the sealed twin; the
    published file is the same whatever the sealed proteins' sequences are."""
    from idtrack_reproducibility.experiments.crossmodal.network import steps as NS
    pub, twin = _network_dating(tmp_path / "a", monkeypatch, "MK")
    n_open = sum(1 for i in range(40) if FO.fold(f"ENSP{i:011d}") == "open")
    assert list(pub["half"]) == ["open"] and sorted(twin["half"]) == ["both", "sealed"]
    assert int(pub["proteins"].iloc[0]) == int(pub["judged_units"].iloc[0]) == n_open
    both = twin[twin["half"] == "both"].iloc[0]
    assert int(both["proteins"]) == 40 and int(both["ids_at_target"]) == 40
    assert int(both["identical_at_found"]) == sum(1 for i in range(40) if i % 4)
    pub2, twin2 = _network_dating(tmp_path / "b", monkeypatch, "QQ")
    pd.testing.assert_frame_equal(pub, pub2)
    assert not twin.equals(twin2)
    assert "scores/{label}/network/dating.tsv" in NS.PUBLISH and "scores/{label}/network/dating_sealed.tsv" in NS.SEALED
    assert not hasattr(NS, "INSTRUMENT")


def test_every_task_declares_the_failed_attempts_its_store_keeps():
    """The store keeps a response that was not a 200 under `<path>.failed-<time>` (`store.py`), for every task: a
    failed copy of any path a task's sources name has a row of the experiment's `SOURCES`."""
    from idtrack_reproducibility.experiments import sources as SRC
    rules = SRC._rules("crossmodal")
    for t, part in zip(T.TASKS, ST._PARTS):
        for pat, *_ in part.SOURCES:
            if "failed" in pat:
                continue
            path = f"{t}/" + pat.replace("*", "x") + ".failed-2026-12-05T101010+0000"
            assert SRC.classify("crossmodal", path, rules) is not None, path
    from idtrack_reproducibility.experiments.crossmodal.antibodies import fetch as AF
    for path, _, _ in AF.FILES:  # the task's own fetched files, and their failed copies
        assert SRC.classify("crossmodal", f"antibodies/{path}", rules) is not None, path
        assert SRC.classify("crossmodal", f"antibodies/{path}.failed-2026-12-05T101010", rules)[1] == "stored"


def _primary_genes(data_root, organism, primary, patch):
    """The target release's gene table of an organism: genes on its primary assembly and genes on a patch."""
    from idtrack_reproducibility.target import TARGET

    rows = [dict(gene_id=g, gene_version="1", gene_name=g, gene_source="x", gene_biotype="protein_coding",
                 seqname="1", start="1", end="2", strand="+", region=r)
            for genes, r in ((primary, "primary"), (patch, "patch")) for g in genes]
    C.write_tsv(pd.DataFrame(rows), str(data_root / "truth" / organism / "gtf" / f"genes_{TARGET}.tsv.gz"))


def _cut_task(tmp_path, monkeypatch, task, answers_of, routes_of, n=8):
    """An invented task `task` of the human (its design rows are the real ones): unit `U<i>` decided on gene `G<i>`;
    `answers_of(i)` gives IDTrack's answer rows of a row (reading, member, best), `routes_of(i)` every other route's
    answer."""
    monkeypatch.setenv("IDTRACK_CROSSMODAL_STORE", str(tmp_path / "store"))
    rows, routes, answers = [], [], []
    for i in range(n):
        unit = f"U{i}"
        rows.append(dict(task=task, table="T", row=str(i), unit=unit, fold=FO.fold_or_none(unit), cluster="T",
                         organism="homo_sapiens", target_release="116", id=f"I{i}", id_db="x", id_kind="name",
                         id_status="live", name=f"S{i}", truth=f"G{i}", truth_status="decided", truth_by="place",
                         near=""))
        for route, role in C.roles(task).items():
            if role not in C.IDT_ROLES:
                routes.append(dict(task=task, table="T", row=str(i), route=route, answer=routes_of(i), via=""))
        for reading, member, best in answers_of(i):
            answers.append(dict(task=task, table="T", row=str(i), reading=reading, member=member, string=f"I{i}",
                                from_release="", to_release="116", status="converted", best=best, all=best,
                                bridges="0", match="", read_release="", from_databases="", decided_by="",
                                fallback="0", notes="", other_readings="0"))
    C.write_tsv(pd.DataFrame(rows), C.tables(task, "units.tsv.gz"), C.UNIT_COLUMNS)
    C.write_tsv(pd.DataFrame(routes), C.routes_file(task), C.ROUTE_COLUMNS)
    C.write_tsv(pd.DataFrame(answers), C.answers("x", f"{task}__homo_sapiens.tsv.gz"))
    return pd.DataFrame(rows)


def test_every_routes_answer_idtracks_included_is_cut_to_the_tasks_target_genes_before_the_verdict(
        tmp_path, data_root, monkeypatch):
    """A gene outside the task's own set of target genes (here a gene on a patch of the target release) is no answer
    of any route: IDTrack's answer is cut by the same set as every other route's, before the verdict, and the cut
    answer is what the lines, the expectation and the rows only one route answers read."""
    n = 8
    _primary_genes(data_root, "homo_sapiens", [f"G{i}" for i in range(n)] + ["G_other"], ["P1", "P2"])
    readings = [r for r, ro in C.roles("mutations").items() if ro in C.IDT_ROLES]
    # IDTrack names the truth and a patch gene on even rows, the patch gene alone on odd ones
    _cut_task(tmp_path, monkeypatch, "mutations",
              lambda i: [(r, "0", f"G{i}|P1" if i % 2 == 0 else "P2") for r in readings],
              lambda i: f"G{i}|P1" if i % 2 == 0 else "")
    S.main(["x", "mutations"])
    lines = C.read_tsv(C.scores("x", "mutations", "lines.tsv.gz"))
    even = lines["row"].astype(int) % 2 == 0
    assert (lines.loc[even, "class"] == "right").all() and (lines.loc[even, "right_x"].astype(float) == 1.0).all()
    assert (lines.loc[~even, "class"] == "none").all() and (lines.loc[~even, "answer"] == "").all()
    assert not lines["answer"].str.contains("P").any()
    go = pd.concat([C.read_tsv(C.scores("x", "mutations", "graph_only.tsv")),
                    C.read_tsv(C.scores("x", "mutations", "graph_only_sealed.tsv"))])
    assert go.empty  # an answer wholly outside the target is no answer: no row only IDTrack answers


def test_a_group_takes_the_first_member_whose_answer_is_a_target_gene(tmp_path, data_root, monkeypatch):
    """The first member in order that IDTrack answers is chosen on the cut answer, as every route that reads a
    group's members chooses on its own cut answer."""
    n = 6
    _primary_genes(data_root, "homo_sapiens", [f"G{i}" for i in range(n)], ["P1"])
    readings = [r for r, ro in C.roles("proteomes").items() if ro in C.IDT_ROLES]
    _cut_task(tmp_path, monkeypatch, "proteomes", lambda i: [x for r in readings for x in ((r, "0", "P1"),
                                                                                            (r, "1", f"G{i}"))],
              lambda i: f"G{i}", n=n)
    S.main(["x", "proteomes"])
    lines = C.read_tsv(C.scores("x", "proteomes", "lines.tsv.gz"))
    idt = lines[lines["role"].isin(C.IDT_ROLES)]
    assert len(idt) == n * len(readings) and (idt["class"] == "right").all()


def test_the_split_exercise_writes_no_count_of_its_withheld_units(monkeypatch):
    """In the exercise `split` a row of a sealed unit as drawn is withheld: in no half, and not counted among the
    units left out as seen (`fold.halves`: their number is printed, never written)."""
    units = [f"U{i}" for i in range(80)]
    drawn_sealed = [u for u in units if FO.drawn(u) == "sealed"]
    monkeypatch.setattr(FO, "seen", lambda experiment, path=None: frozenset(drawn_sealed[:2])
                        if experiment == "crossmodal" else frozenset())
    monkeypatch.setattr(FO, "exercise", lambda: "split")
    rows = [dict(table="T", row=str(i), unit=u, fold=FO.fold(u), cluster="T", route=route, role=role, answer="G",
                 **{"class": "right"}, near_flag=0, right_x=1.0, another_x=0.0)
            for i, u in enumerate(units) for route, role in (("idtrack", "idtrack"), ("coalesced", "coalesced"))]
    lines = pd.DataFrame(rows)
    masks, left = C.half_masks(lines)
    withheld = lines["fold"] == FO.WITHHELD
    assert withheld.any() and not (masks["both"] & withheld.to_numpy()).any()
    assert not left.any()
    r = pd.DataFrame(S.rates("t", lines))
    assert (r["left_out_seen"] == 0).all()


def test_translations_that_cannot_be_had_stop_the_step_naming_organism_and_release(tmp_path, monkeypatch):
    """A translations file of Ensembl that the store cannot have after its tries (its listing or the file), or a
    listing that names none, stops the step with the organism and the release; nothing is read as a release without
    translations, and a listed file the store holds is returned. The folder's CHECKSUMS may be Ensembl's own answer
    that there is none; any other failure of it stops the step too."""
    from idtrack_reproducibility.experiments.crossmodal.proteomes import sequence as SQ
    monkeypatch.setenv("IDTRACK_CROSSMODAL_STORE", str(tmp_path / "store"))
    listing = tmp_path / "listing.html"
    listing.write_text('<a href="Sus_scrofa.Sscrofa11.1.pep.all.fa.gz">x</a>')
    answers = {}
    monkeypatch.setattr(SQ.store, "fetch", lambda task, url, path, **kw: answers.get(path.rsplit("/", 1)[1]))
    where = "ensembl/release-98/sus_scrofa"
    with pytest.raises(SystemExit, match=f"release-98/fasta/sus_scrofa/pep/ \\({where}/listing.html\\)"):
        SQ.fetch_translations("network", "sus_scrofa", 98)
    answers["listing.html"] = str(listing)
    _failed_attempt("network", f"{where}/CHECKSUMS.failed-x", "u", "failed: HTTP 503")
    with pytest.raises(SystemExit, match=f"{where}/CHECKSUMS\\): failed: HTTP 503"):
        SQ.fetch_translations("network", "sus_scrofa", 98)
    _failed_attempt("network", f"{where}/CHECKSUMS.failed-y", "u", "failed: HTTP 404")
    with pytest.raises(SystemExit, match=f"{where}/Sus_scrofa.Sscrofa11.1.pep.all.fa.gz"):
        SQ.fetch_translations("network", "sus_scrofa", 98)
    answers["Sus_scrofa.Sscrofa11.1.pep.all.fa.gz"] = "held"
    assert SQ.fetch_translations("network", "sus_scrofa", 98) == "held"
    listing.write_text("<a href=\"README\">README</a>")
    with pytest.raises(SystemExit, match="sus_scrofa at release 98: the folder's listing names no translations file"):
        SQ.fetch_translations("network", "sus_scrofa", 98)


def _failed_attempt(task, path, address, status):
    """An index row of a failed attempt, as the store appends it."""
    SO._append(task, dict(path=path, address=address, time="2026-12-07T00:00:00+00:00", bytes=0, sha256="",
                          status=status))


def test_a_failed_request_stops_the_step_unless_the_service_answered_it_holds_no_such_record(tmp_path, monkeypatch):
    """No fetch step reads a failed request as an empty answer: a passing failure (a transport error, a 5xx) or a
    refusal (a 4xx other than 404 and 410) stops the step with the request named; the service's answer that it holds
    no such record (404, 410) is read as absence, and the step records what it passed over; a file the step needs
    stops it whatever the reason."""
    from idtrack_reproducibility.experiments.crossmodal.legacy import fetch as LF
    from idtrack_reproducibility.experiments.crossmodal.proteomes import fetch as PF
    from idtrack_reproducibility.experiments.crossmodal.proteomes import sequence as SQ
    monkeypatch.setenv("IDTRACK_CROSSMODAL_STORE", str(tmp_path / "store"))
    monkeypatch.setattr(SO, "fetch", lambda *a, **k: None)
    _failed_attempt("proteomes", "px/PXD1.xml.failed-x", PF.PX, "failed: HTTP 404")
    assert PF.px_record("PXD1") is None  # ProteomeXchange's own answer: passed over
    _failed_attempt("proteomes", "px/PXD2.xml", PF.PX, "failed: ConnectionError: reset")
    with pytest.raises(SystemExit, match="px/PXD2.xml.*ConnectionError"):
        PF.px_record("PXD2")
    _failed_attempt("proteomes", "px/PXD5.xml.failed-x", PF.PX, "failed: HTTP 403")
    with pytest.raises(SystemExit, match="px/PXD5.xml.*HTTP 403"):
        PF.px_record("PXD5")
    rec = dict(files=["https://ftp.pride.ebi.ac.uk/a/proteinGroups.txt"])
    _failed_attempt("proteomes", "PXD3/proteinGroups.txt.failed-x", "u", "failed: HTTP 410")
    assert PF.tables_of("PXD3", rec) == []
    _failed_attempt("proteomes", "PXD4/proteinGroups.txt.failed-x", "u", "failed: HTTP 503")
    with pytest.raises(SystemExit, match="HTTP 503"):
        PF.tables_of("PXD4", rec)
    _failed_attempt("proteomes", "unisave/P1.fasta.failed-x", "u", "failed: HTTP 404")
    assert SQ.fetch_unisave("proteomes", ["P1"]) == 0
    _failed_attempt("proteomes", "unisave/P2.fasta.failed-x", "u", "failed: partial: no completion stamp")
    with pytest.raises(SystemExit, match="unisave/P2.fasta"):
        SQ.fetch_unisave("proteomes", ["P2"])
    _failed_attempt("proteomes", "uniprot/sus_scrofa_current.fasta.gz.failed-x", "u", "failed: HTTP 400")
    with pytest.raises(SystemExit, match="sus_scrofa_current.fasta.gz.*HTTP 400"):
        SQ.fetch_uniprot("proteomes", "sus_scrofa")  # a file the step needs: any failure stops
    monkeypatch.setattr(LF, "COHORTS", ["TGCT"])
    monkeypatch.setattr(LF.C, "other_store", lambda *a: str(tmp_path / "none"))
    _failed_attempt("legacy", "firehose/TGCT_listing.html.failed-x", "u", "failed: HTTP 404")
    with pytest.raises(SystemExit, match="legacy: .*no attempt recorded"):
        LF.main([])


class _Answer:
    """A service's answer to one request, as the store reads it."""

    def __init__(self, code):
        self.status_code, self.headers = code, {}

    def iter_content(self, size):
        return iter([b"body"])


def _service(monkeypatch, store, answer):
    """The store's sessions replaced by one that gives `answer` (an HTTP status, or an exception to raise) to every
    request; returns the list of requests asked."""
    asked = []

    def request(method, url, **kw):
        asked.append(url)
        if isinstance(answer, Exception):
            raise answer
        return _Answer(answer)

    monkeypatch.setattr(store, "_session", lambda host: type("Session", (), {"request": staticmethod(request)})())
    monkeypatch.setattr(store, "_wait", lambda host: None)
    monkeypatch.setattr(store.time, "sleep", lambda s: None)
    return asked


def test_the_store_asks_again_only_for_a_passing_failure_and_the_step_reads_the_same_classes(tmp_path, monkeypatch):
    """One rule for the store and the step: a read time-out is asked `retries` times and then stops the step; a 404
    is asked once and read as no such record; a 403 is asked once and stops the step, its status named."""
    import requests

    monkeypatch.setenv("IDTRACK_CROSSMODAL_STORE", str(tmp_path / "store"))
    for answer, tries, absent in ((requests.exceptions.ReadTimeout("read timed out"), 3, None),
                                  (404, 1, "failed: HTTP 404"), (403, 1, None)):
        path = f"x/{type(answer).__name__}{answer if isinstance(answer, int) else ''}.txt"
        asked = _service(monkeypatch, SO, answer)
        assert SO.fetch("t", "https://example.org/a", path, retries=3) is None
        assert len(asked) == tries
        if absent:
            assert SO.refusal("t", path, "https://example.org/a") == absent
        else:
            with pytest.raises(SystemExit, match=f"\\({path}\\): failed: (ReadTimeout|HTTP 403)"):
                SO.refusal("t", path, "https://example.org/a")


def test_a_legacy_archive_whose_md5_differs_from_its_md5_file_stops_the_step(tmp_path, monkeypatch):
    """No later step checks a legacy archive's md5: an archive that differs from its published md5 stops the fetch
    step with the file and both sums named, the archive kept as stored."""
    from idtrack_reproducibility.experiments.crossmodal.legacy import fetch as LF

    monkeypatch.setenv("IDTRACK_CROSSMODAL_STORE", str(tmp_path / "store"))
    monkeypatch.setattr(LF, "COHORTS", ["TGCT"])
    monkeypatch.setattr(LF.C, "other_store", lambda *a: str(tmp_path / "held"))
    files = {}
    for name, body in (("listing", b"<html/>"), ("archive", b"archive"), ("md5", b"0" * 32 + b"  archive\n")):
        files[name] = tmp_path / name
        files[name].write_bytes(body)
    monkeypatch.setattr(LF.S, "fetch", lambda task, url, path, **k: str(files["md5" if path.endswith(".md5") else
                                                                               "listing" if path.endswith(".html") else
                                                                               "archive"]))
    named = f"{LF.archive_path('TGCT')}: md5 {LF.md5(files['archive'])} differs from {'0' * 32}"
    with pytest.raises(SystemExit, match=named):
        LF.main([])
    assert files["archive"].read_bytes() == b"archive"
    files["md5"].write_text(LF.md5(files["archive"]) + "  archive\n")
    LF.main([])


def _clustered_lines():
    """Made lines of twenty units of ten rows each, every row of a unit of one class (even units right)."""
    return pd.DataFrame([dict(table="T", row=f"{u}.{j}", unit=f"U{u}", fold=FO.fold(f"U{u}"), cluster="T",
                              route="idtrack", role="idtrack", answer="G", near_flag=0,
                              **{"class": "right" if u % 2 == 0 else "another"})
                         for u in range(20) for j in range(10)])


def test_a_rates_interval_on_rows_resamples_the_units_with_all_their_rows():
    """On rows the rates' intervals are the bootstrap over the units, wider than Wilson's over the rows, which takes
    each row as drawn alone, for right and another and by the one rule for several genes; on distinct units (one row
    each) they are Wilson's; the same seed gives the same intervals."""
    lines = _clustered_lines()
    r = pd.DataFrame(S.rates("t", lines))
    both = r[(r["table"] == "all") & (r["half"] == "both")].set_index("per")
    row, unit = both.loc["row"], both.loc["unit"]
    assert int(row["units"]) == 10 * int(row["judged_units"])
    lo, hi = C.wilson(int(row["right"]), int(row["units"]))
    for name in ("right", "another", "right_expected", "another_expected"):
        assert row[f"{name}_low"] < lo and row[f"{name}_high"] > hi, name
    assert (unit["right_low"], unit["right_high"]) == C.wilson(int(unit["right"]), int(unit["units"]))
    pd.testing.assert_frame_equal(r, pd.DataFrame(S.rates("t", lines)))


def test_the_graph_only_summarys_interval_resamples_the_units_with_all_their_rows():
    """The rows only one route answers: `right` and `judged` count rows, the interval is the bootstrap over the units
    judged, wider than Wilson's over the rows."""
    lines = _clustered_lines()
    g = pd.DataFrame(S.summary_of("legacy", lines, "only_idtrack", ["T"])).set_index(["table", "half"])
    g = g.loc[("all", "both")]
    assert int(g["judged"]) == 10 * int(g["judged_units"])
    lo, hi = C.wilson(int(g["right"]), int(g["judged"]))
    assert g["right_low"] < lo and g["right_high"] > hi


def test_the_mutations_breakdowns_interval_resamples_the_units_with_all_their_rows():
    """The mutations' classes by year: a unit holds a row in every study that reports it, and the share right carries
    the bootstrap over the units, wider than Wilson's over the rows."""
    from idtrack_reproducibility.experiments.crossmodal.mutations import breakdown as B

    lines = _clustered_lines()
    units = pd.DataFrame({"table": "T", "row": lines["row"], "id": "1", "year": "2012"})
    t = B.breakdown(lines, units)
    y = t[(t["by"] == "year") & (t["half"] == "both")].iloc[0]
    lo, hi = C.wilson(int(y["right"]), int(y["units"]))
    assert y["right_low"] < lo and y["right_high"] > hi


def test_the_share_answered_with_none_is_drawn_on_the_units_and_draws_of_right():
    """`none_share` on rows: a unit holds several rows, so its interval is the bootstrap over the units, on the same
    draws as right's (`score.rate_row`): where every row is right or none, it is right's interval turned over; on
    distinct units it is Wilson's from the row's own counts."""
    from idtrack_reproducibility.experiments.crossmodal import shares as SH

    lines = _clustered_lines().assign(organism="homo_sapiens")
    lines["class"] = lines["class"].replace({"another": "none"})
    r = pd.DataFrame(S.rates("t", lines)).set_index(SH.NONE_KEYS)
    got = SH.none_rows("t", lines).set_index(SH.NONE_KEYS)
    key = ("t", "all", "idtrack", "idtrack", "both", "row")
    row, x = r.loc[key], got.loc[key]
    assert x["none_share"] == pytest.approx(int(row["none"]) / int(row["units"]))
    assert (x["none_low"], x["none_high"]) == pytest.approx((1 - row["right_high"], 1 - row["right_low"]))
    assert x["none_low"] < C.wilson(int(row["none"]), int(row["units"]))[0]
    assert set(got.index) == set(r[r.index.get_level_values("per") == "row"].index)
    share, lo, hi = SH.none_of_units(3, 10)
    assert (share, lo, hi) == (0.3, *C.wilson(3, 10))


def test_the_rows_only_one_route_answers_are_a_share_of_the_rows_both_sides_read():
    """`rows_share`: the rows only one side answers over the rows of the half that both sides read (`table_rows`),
    every table and `all` on every half, with the bootstrap over the units; its count of rows is the summary's."""
    from idtrack_reproducibility.experiments.crossmodal import shares as SH

    rows = []
    for u in range(30):
        for j in range(4):
            table = "T1" if u < 15 else "T2"
            for route, role, answer in (("idtrack", "idtrack", "G" if u % 3 else ""),
                                        ("coalesced", "coalesced", "" if u % 2 else "G")):
                rows.append(dict(table=table, row=f"{u}.{j}", unit=f"U{u}", fold=FO.fold(f"U{u}"), organism="h",
                                 route=route, role=role, answer=answer, **{"class": "right" if answer else "none"}))
    lines = pd.DataFrame(rows)
    got = SH.table_rows("legacy", lines).set_index(SH.ROWS_KEYS)
    units, _ = C.half_masks(lines[lines["route"] == "idtrack"])
    idt = lines[lines["route"] == "idtrack"].reset_index(drop=True)
    for half in S.HALVES:
        d = idt[units[half]]
        only = d[(d["answer"] != "") & d["unit"].map(lambda u: int(u[1:]) % 2 == 1)]
        x = got.loc[("legacy", "all", half, "only_idtrack")]
        assert (int(x["table_rows"]), int(x["rows"]), int(x["table_units"])) == (len(d), len(only),
                                                                                 d["unit"].nunique())
        assert x["rows_share"] == pytest.approx(len(only) / len(d))
        assert x["rows_low"] <= x["rows_share"] <= x["rows_high"]
    assert set(got.index.get_level_values("table")) == {"all", "T1", "T2"} and len(got) == 3 * 3 * 2
    go, _ = S.graph_only("legacy", pd.DataFrame({"table": [], "row": []}).assign(
        **{c: [] for c in ("id", "id_db", "id_kind", "id_status", "name")}), lines.assign(
        near_flag=0, read_release="", decided_by="", bridges="", from_databases="", via=""))
    summary = pd.DataFrame(S.summary_of("legacy", go, "only_idtrack", ["T1", "T2"])).set_index(
        ["table", "half"])
    for (table, half), s in summary.iterrows():
        assert int(s["rows"]) == int(got.loc[("legacy", table, half, "only_idtrack"), "rows"])


def test_the_report_joins_the_shares_the_cases_half_and_the_datings_band(tmp_path, monkeypatch):
    """The gathered tables carry the columns of `shares` on every row, published or sealed, no row moved between the
    two; the cases their half and their correlations where a task writes them; the dating its band's two ends."""
    from idtrack_reproducibility.experiments.crossmodal import report as RP

    _task(tmp_path, monkeypatch)
    monkeypatch.setattr(S, "JUDGES", {})
    S.main(["x", "legacy"])
    cases = C.read_tsv(C.scores("x", "legacy", "cases.tsv"))
    assert len(cases)
    C.write_tsv(cases[["task", "rule", "table", "row"]].assign(rho_idtrack="0.9"),
                C.scores("x", "legacy", RP.CASES_RHO))
    pd.DataFrame([dict(task="legacy", table="T1", reading="idtrack_dated", strings=3, band="98|99|100", margin="",
                       release="98-100", not_found=0)]).to_csv(C.answers("x", "legacy__dating_homo_sapiens.tsv"),
                                                              sep="\t", index=False)
    RP.main(["x"])
    for name in ("rates.tsv", "graph_only_summary.tsv"):
        for path in (name, C.sealed_twin(name)):
            t = C.read_tsv(C.scores("x", path))
            per_task = C.read_tsv(C.scores("x", "legacy", path))
            assert len(t) == len(per_task) and list(t["half"]) == list(per_task["half"]), path
            share = {"rates.tsv": "none_share", "graph_only_summary.tsv": "rows_share"}[name]
            judged = t["units"] if name == "rates.tsv" else t["table_rows"]
            assert (t.loc[judged.astype(int) > 0, share] != "").all(), path
    g = C.read_tsv(C.scores("x", "graph_only_summary_sealed.tsv"))
    assert {"table_rows", "rows_share", "rows_low", "rows_high"} <= set(g.columns)
    c = C.read_tsv(C.scores("x", "cases.tsv"))
    assert set(c["half"]) == {"open"} and set(c["rho_idtrack"]) == {"0.9"}
    d = C.read_tsv(C.scores("x", "dating.tsv"))
    assert (d.at[0, "band_lo"], d.at[0, "band_hi"]) == ("98", "100")
    assert RP.band_ends("98") == (98, 98) and RP.band_ends("") == ("", "")
