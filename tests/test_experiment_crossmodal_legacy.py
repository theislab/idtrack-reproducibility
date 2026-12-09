"""The legacy task of the crossmodal experiment: its judge by the data and its tumour samples, on fixtures."""
from idtrack_reproducibility.experiments.crossmodal.legacy import judge, units


def test_judge_classes():
    best, comp, expr = "G1", frozenset({"G1", "G2"}), {"G1", "G2", "G3"}
    assert judge.classify(frozenset(), best, comp, expr) == "none"
    assert judge.classify(frozenset({"G1"}), best, comp, expr) == "right"
    assert judge.classify(frozenset({"G2"}), best, comp, expr) == "indeterminate"
    assert judge.classify(frozenset({"G3"}), best, comp, expr) == "another"
    assert judge.classify(frozenset({"G9"}), best, comp, expr) == "unjudged"
    assert judge.classify(frozenset({"G1", "G3"}), best, comp, expr) == "tie"
    assert judge.classify(frozenset({"G3", "G2"}), best, comp, expr) == "another"
    assert judge.classify(frozenset({"G8", "G9"}), best, comp, expr) == "unjudged"


def test_tumour_samples_only():
    cols = ["TCGA-AA-0001-01A", "TCGA-AA-0001-11A", "TCGA-AA-0002-06A", "TCGA-AA-0003-10B"]
    assert units.tumours(cols) == ["TCGA-AA-0001-01A", "TCGA-AA-0002-06A"]


def test_zrank_is_spearman():
    import numpy as np

    a = np.array([[1.0, 2.0, 3.0, 4.0], [4.0, 3.0, 2.0, 1.0], [1.0, 1.0, 1.0, 1.0]])
    z = units.zrank(a)
    assert abs(float(z[0] @ z[0]) - 1) < 1e-6
    assert abs(float(z[0] @ z[1]) + 1) < 1e-6
    assert float(abs(z[2]).sum()) == 0.0


def test_idtracks_answer_is_cut_to_the_harmonized_matrix_before_its_tie_and_its_contribution(tmp_path, data_root,
                                                                                            monkeypatch):
    """IDTrack's answer is cut to the harmonized matrix's genes (`routes.target_genes`), as every other route's: a gene the matrix lacks
    makes a two-gene tie no three-gene one (right by expectation 1/2), and an answer wholly outside the matrix is no
    row only IDTrack answers."""
    import os

    import pandas as pd

    from idtrack_reproducibility.experiments.crossmodal import common as C
    from idtrack_reproducibility.experiments.crossmodal import score as S
    from idtrack_reproducibility.experiments.crossmodal.legacy import fetch as F

    monkeypatch.setenv("IDTRACK_CROSSMODAL_STORE", str(tmp_path / "store"))
    monkeypatch.setenv("IDTRACK_CROSSMODAL_UC_LNCRNA_STORE", str(tmp_path / "uc_lncrna"))
    matrix = ["ENSG00000000001", "ENSG00000000002", "ENSG00000000003"]
    outside = "ENSG00000000009"
    with open(C.ensure_dir(F.probemap()), "w") as fh:  # the harmonized matrices' gene map (versioned ids)
        fh.write("id\tgene\tchrom\tchromStart\tchromEnd\tstrand\n")
        fh.writelines(f"{g}.1\tS{i}\tchr1\t1\t2\t+\n" for i, g in enumerate(matrix))
    rows, routes, answers = [], [], []
    table = "TCGA legacy RSEM (2016-01-28 run)"
    for i, best in enumerate([f"{matrix[0]}|{matrix[1]}|{outside}", outside]):
        key = f"S{i}|{i}"
        rows.append(dict(task="legacy", table=table, row=key, unit=key, fold="open", cluster="ACC",
                         organism="homo_sapiens", target_release="102", id=str(i), id_db="ncbi_gene",
                         id_kind="ncbi_gene", id_status="live", name=f"S{i}", truth=matrix[0],
                         truth_status="decided", truth_by="data", near="", judging_cohort="ACC", best_rho="0.9"))
        for route in ("symbol_exact", "ncbi_record", "ensembl_release", "committee", "coalesced",
                      "coalesced_ensembl_first"):
            routes.append(dict(task="legacy", table=table, row=key, route=route, answer="", via=""))
        for reading in ("idtrack", "idtrack_dated", "idtrack_recorded", "idtrack_name"):
            answers.append(dict(task="legacy", table=table, row=key, reading=reading, member="0", string=str(i),
                                from_release="", to_release="102", status="converted", best=best, all=best,
                                bridges="0", match="", read_release="", from_databases="", decided_by="",
                                fallback="0", notes="", other_readings="0"))
    os.makedirs(C.tables("legacy"), exist_ok=True)
    for c in F.COHORTS:
        C.write_tsv(pd.DataFrame({"row": [r["row"] for r in rows], "compatible": [matrix[0]] * len(rows)}),
                    C.tables("legacy", f"truth_{c}.tsv.gz"))
        with open(C.tables("legacy", f"expressed_{c}.txt"), "w") as fh:
            fh.write("\n".join(matrix) + "\n")
    C.write_tsv(pd.DataFrame(rows), C.tables("legacy", "units.tsv.gz"), C.UNIT_COLUMNS)
    C.write_tsv(pd.DataFrame(routes), C.routes_file("legacy"), C.ROUTE_COLUMNS)
    C.write_tsv(pd.DataFrame(answers), C.answers("x", "legacy__homo_sapiens.tsv.gz"))
    S.main(["x", "legacy"])
    lines = C.read_tsv(C.scores("x", "legacy", "lines.tsv.gz"))
    idt = lines[(lines["route"] == "idtrack")].set_index("row")
    assert idt.at["S0|0", "class"] == "tie" and float(idt.at["S0|0", "right_x"]) == 0.5
    assert idt.at["S0|0", "answer"] == f"{matrix[0]}|{matrix[1]}"
    assert idt.at["S1|1", "class"] == "none" and idt.at["S1|1", "answer"] == ""
    go = C.read_tsv(C.scores("x", "legacy", "graph_only.tsv"))
    assert list(go["row"]) == ["S0|0"]


def test_why_ncbis_record_stops_is_counted_by_reason_and_published(data_root):
    """The route that follows NCBI's record answers a row where NCBI pairs the id (or its successor) with a gene of the
    matrix; else it stops, and `tables/legacy/ncbi_stops.tsv` counts the rows by why: NCBI does not know the id, NCBI
    withdrew it, NCBI pairs it with no Ensembl gene, with a gene Ensembl first lists after the matrix's release, or
    with another gene the matrix lacks. The table is declared and published (both halves: no answer of IDTrack)."""
    import pandas as pd

    from idtrack_reproducibility.experiments.crossmodal import common as C
    from idtrack_reproducibility.experiments.crossmodal import steps as CS
    from idtrack_reproducibility.experiments.crossmodal.legacy import routes

    def genes(release, ids):
        path = C.ensure_dir(C.truth("homo_sapiens", "gtf", f"genes_{release}.tsv.gz"))
        C.write_tsv(pd.DataFrame({"gene_id": ids, "region": ["primary"] * (len(ids) - 1) + ["patch"]}), path)
    genes(routes.TARGET, ["ENSG01", "ENSG02", "ENSG03"])  # ENSG03 on a patch: no gene of the matrix
    for r in range(routes.TARGET + 1, C.TARGET + 1):
        genes(r, ["ENSG01", "ENSG04", "ENSG05"] if r == routes.TARGET + 2 else ["ENSG01", "ENSG04"])
    later = routes.later_genes()
    assert later == frozenset({"ENSG04", "ENSG05"})

    class Ncbi:
        live = {"1", "2", "3", "4", "5"}
        next = {"10": "1", "11": "-"}
        g2e = {"1": frozenset({"ENSG01"}), "3": frozenset({"ENSG04", "ENSG03"}), "4": frozenset({"ENSG03"}),
               "5": frozenset({"ENSG01", "ENSG05"})}
        follow = C.Ncbi.follow
    gids = ["1", "10", "11", "12", "2", "3", "4", "5"]
    reasons = [routes.ncbi_stop(g, Ncbi(), frozenset({"ENSG01", "ENSG02"}), later) for g in gids]
    assert reasons == ["answered", "answered", "withdrawn", "unknown", "no_gene", "later_gene", "other_gene",
                       "answered"]
    table = routes.ncbi_stops(reasons)
    assert list(table.columns) == ["reason", "rows"] and list(table["reason"]) == list(routes.REASONS)
    assert dict(zip(table["reason"], table["rows"])) == dict(answered=3, unknown=1, withdrawn=1, no_gene=1,
                                                             later_gene=1, other_gene=1)
    step = next(s for s in CS.STEPS if s.name == "legacy_routes")
    assert "tables/legacy/ncbi_stops.tsv" in step.writes and "tables/legacy/ncbi_stops.tsv" in CS.PUBLISH


def test_a_named_cases_correlations_are_the_truths_spearman_with_each_routes_one_gene(tmp_path, monkeypatch):
    """`cases_rho.tsv`: per named case, the Spearman correlation over the judging cohort's shared tumours of its legacy
    row with the gene each route answers, as the truth computes it; none for an answer of several genes or of a gene
    the cohort does not express."""
    import numpy as np
    import pandas as pd
    import pytest

    from idtrack_reproducibility.experiments.crossmodal.legacy import cases as K
    from idtrack_reproducibility.experiments.crossmodal.legacy import units as U

    monkeypatch.setenv("IDTRACK_CROSSMODAL_STORE", str(tmp_path))
    rng = np.random.default_rng(1)
    tumours = [f"TCGA-00-{i:04d}-01A" for i in range(30)]
    x = rng.gamma(2.0, size=30)
    leg = pd.DataFrame([x, rng.gamma(2.0, size=30)], index=["A1BG|1", "B|2"], columns=tumours)
    genes = {"G1": x * 3 + rng.normal(0, 0.5, 30), "G2": rng.gamma(2.0, size=30),
             "G3": np.r_[np.ones(5), np.zeros(25)]}
    gdc = pd.DataFrame(genes, index=tumours).T
    monkeypatch.setattr(U, "legacy_matrix", lambda cohort: leg.copy())
    monkeypatch.setattr(U, "harmonized_matrix", lambda cohort: gdc.copy())
    cases = pd.DataFrame([dict(task="legacy", rule="r1", table="T", row="A1BG|1", idtrack="G1", coalesced="G2|G1",
                               usual="symbol_exact=G3"),
                          dict(task="legacy", rule="r2", table="T", row="A1BG|1", idtrack="G2", coalesced="",
                               usual="symbol_exact=G1")])
    units = pd.DataFrame({"table": ["T"], "row": ["A1BG|1"], "judging_cohort": ["ACC"]})
    got = K.rows_of(cases, units).set_index("rule")
    assert list(got.columns) == [c for c in K.COLUMNS if c != "rule"]
    spearman = lambda g: round(pd.Series(x).corr(pd.Series(genes[g]), method="spearman"), 4)  # noqa: E731
    assert got.at["r1", "rho_idtrack"] == pytest.approx(spearman("G1"), abs=1e-4)
    assert got.at["r2", "rho_usual"] == pytest.approx(spearman("G1"), abs=1e-4)
    assert got.at["r2", "rho_idtrack"] == pytest.approx(spearman("G2"), abs=1e-4)
    assert (got.at["r1", "rho_coalesced"], got.at["r1", "rho_usual"], got.at["r2", "rho_coalesced"]) == ("", "", "")
    assert (got.at["r1", "cohort"], got.at["r1", "tumours"]) == ("ACC", 30)
    with pytest.raises(ValueError):
        K.usual_gene("a=G1;b=G2")
