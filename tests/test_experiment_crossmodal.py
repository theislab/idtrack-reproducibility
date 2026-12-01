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
    return pd.DataFrame(rows)


def test_score_applies_the_fold_and_writes_every_table(tmp_path, monkeypatch):
    units = _task(tmp_path, monkeypatch)
    monkeypatch.setattr(S, "_judge", lambda task: None)  # the generic rule, not the task's own judge
    S.main(["x", "legacy"])
    lines = C.read_tsv(C.scores("x", "legacy", "lines.tsv.gz"))
    idt = lines[lines["role"].str.startswith("idtrack")]
    sealed = idt[idt["fold"] != "open"]
    assert len(sealed) and (sealed["class"] == "sealed").all() and (sealed["answer"] == "").all()
    assert not (idt.loc[idt["fold"] == "open", "class"] == "sealed").any()
    r = C.read_tsv(C.scores("x", "legacy", "rates.tsv"))
    assert set(r.loc[r["role"] == "idtrack", "half"]) == {"open"}
    assert {"open", "all", "sealed"} <= set(r.loc[r["role"] == "coalesced", "half"])
    open_dec = units[(units["fold"] == "open") & (units["truth_status"] == "decided")]
    x = r[(r["route"] == "coalesced") & (r["half"] == "open") & (r["table"] == "all") & (r["per"] == "row")].iloc[0]
    i = open_dec["row"].astype(int)
    assert int(x["units"]) == len(open_dec)
    assert int(x["none"]) == int((i % 5 == 0).sum())
    assert int(x["another"]) == int(((i % 7 == 0) & (i % 5 != 0)).sum())
    go = C.read_tsv(C.scores("x", "legacy", "graph_only.tsv"))
    assert set(go["row"].astype(int) % 5) == {0} and (go["answer"] != "").all()
    p = C.read_tsv(C.scores("x", "legacy", "paired.tsv"))
    assert {"right_diff_low_cluster", "right_diff_low_unit", "harm", "restored"} <= set(p.columns)
    w = C.read_tsv(C.scores("x", "legacy", "withdrawn.tsv"))
    assert set(w["id_status"]) <= {"withdrawn"}
    for name in ("denominator.tsv", "cases.tsv", "graph_only_summary.tsv", "coalesced_only.tsv"):
        assert os.path.exists(C.scores("x", "legacy", name))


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
