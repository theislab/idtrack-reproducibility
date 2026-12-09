"""Experiment `knowledge`: the committee's reader, the classes, the fold, the toolkit's two rules, the outcome rule, the
dating, the pairing of MSigDB's two files, the place rule and the fixed classifier, on invented data."""
import datetime
import hashlib
import os

import numpy as np
import pandas as pd
import pytest

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.knowledge import names as N
from idtrack_reproducibility.experiments.knowledge import places as PL
from idtrack_reproducibility.experiments.knowledge import rest_check as RC
from idtrack_reproducibility.experiments.knowledge import score as S
from idtrack_reproducibility.experiments.knowledge import signatures as SG
from idtrack_reproducibility.experiments.knowledge import tables as T
from idtrack_reproducibility.experiments.knowledge import updaters as U

HEAD = ["hgnc_id", "symbol", "status", "location", "alias_symbol", "prev_symbol", "date_symbol_changed", "entrez_id",
        "ensembl_gene_id", "uniprot_ids"]
# An invented committee file: MCM7 lists MCM2 as previous symbol while MCM2 is approved for another gene (the case of
# the toolkit's list); POLR1B lists RPA2 as an alias; CENPU's previous symbol MLF1IP names nothing else; TAZ is one
# gene's previous symbol and another's alias; SHARED is the previous symbol of two genes.
ROWS = [
    ["HGNC:1", "MCM2", "Approved", "3q21.3", "", "CCNL1", "", "4171", "ENSG01", "P1"],
    ["HGNC:2", "MCM7", "Approved", "7q22.1", "CDC47", "MCM2", "", "4176", "ENSG02", "P2"],
    ["HGNC:3", "RPA2", "Approved", "1p35.3", "", "", "", "6118", "ENSG03", ""],
    ["HGNC:4", "POLR1B", "Approved", "2q14.1", "RPA2|RPA135", "", "", "84172", "ENSG04", ""],
    ["HGNC:5", "CENPU", "Approved", "4q35.1", "", "MLF1IP", "2013-11-05", "79682", "ENSG05", ""],
    ["HGNC:6", "TAFAZZIN", "Approved", "Xq28", "", "TAZ", "2021-01-01", "6901", "ENSG06", ""],
    ["HGNC:7", "WWTR1", "Approved", "3q25.1", "TAZ", "", "", "25937", "ENSG07", ""],
    ["HGNC:8", "AAA1", "Approved", "1p1", "", "SHARED", "", "1", "", ""],
    ["HGNC:9", "BBB1", "Approved", "1p2", "", "SHARED", "", "2", "ENSG09", ""],
    ["HGNC:10", "CCNL1", "Approved", "3q25.32", "", "", "", "57018", "ENSG10", ""],
]


@pytest.fixture
def hg(tmp_path):
    p = tmp_path / "hgnc.txt"
    p.write_text("\n".join("\t".join(r) for r in [HEAD] + ROWS) + "\n")
    return N.Hgnc(str(p))


def test_classes(hg):
    assert N.classify("MCM2", "HGNC:1", hg) == "current"
    assert N.classify("MCM7", "HGNC:1", hg) == "another_gene"  # the updated list's entry, written for MCM2
    assert N.classify("MLF1IP", "HGNC:5", hg) == "renamed_unique"
    assert N.classify("TAZ", "HGNC:6", hg) == "renamed_shared"
    assert N.classify("SHARED", "HGNC:8", hg) == "renamed_shared"
    assert N.classify("NOTHING", "HGNC:8", hg) == "renamed_unrecorded"
    assert N.classify("MCM2", None, hg) == "truth_open"
    assert hg.synonym_of_other("MCM2") == {"HGNC:2"} and hg.synonym_of_other("RPA2") == {"HGNC:4"}
    assert hg.synonym_of_other("CENPU") == set()


def test_authority_order(hg):
    assert hg.authority("MCM2") == ({"HGNC:1"}, "approved")
    assert hg.authority("mcm7") == ({"HGNC:2"}, "approved_case")
    assert hg.authority("MLF1IP") == ({"HGNC:5"}, "previous")
    assert hg.authority("RPA135") == ({"HGNC:4"}, "alias")
    assert hg.authority("TAZ") == ({"HGNC:6"}, "previous")  # previous before alias, as the committee orders it


def test_fold_is_the_salted_hash():
    for unit in ("HGNC:1", "HGNC:6944", "NCBI:4171"):
        h = int(hashlib.sha256(("idtrack-fold-2026-11-30:" + unit).encode()).hexdigest()[:8], 16)
        assert FO.fold(unit) == ("sealed" if h % 2 else "open")


def test_toolkit_rules(hg):
    # today's function: previous symbols only, approved or not
    assert U.seurat_rule("MCM2", hg, "seurat_today") == "MCM7"
    assert U.seurat_rule("RPA2", hg, "seurat_today") == "RPA2"
    assert U.seurat_rule("CCNL1", hg, "seurat_today") == "MCM2"
    assert U.seurat_rule("MLF1IP", hg, "seurat_today") == "CENPU"
    assert U.seurat_rule("SHARED", hg, "seurat_today") == "SHARED"  # two hits: skipped
    # the 2019 function: alias and previous; replaced only when the two searches found one symbol in all
    assert U.seurat_rule("RPA2", hg, "seurat_2019") == "POLR1B"
    assert U.seurat_rule("MCM2", hg, "seurat_2019") == "MCM7"
    assert U.seurat_rule("TAZ", hg, "seurat_2019") == "TAZ"  # one alias hit and one previous hit: two, skipped


def test_outcome_rule(hg):
    assert S.outcome({"HGNC:1"}, "HGNC:1") == "right"
    assert S.outcome({"HGNC:1", "HGNC:2"}, "HGNC:1") == "tie_right"
    assert S.outcome({"HGNC:2"}, "HGNC:1") == "wrong"
    assert S.outcome(set(), "HGNC:1") == "none"
    assert S.outcome({"HGNC:1"}, None) == "undecided"
    assert S.to_hgnc_symbols(("MCM7", "NOT_APPROVED"), hg) == {"HGNC:2"}
    assert S.to_hgnc_symbols(("mcm7",), hg, upper=True) == {"HGNC:2"}


def test_release_at():
    dates = {48: datetime.date(2007, 12, 1), 84: datetime.date(2016, 3, 1), 85: datetime.date(2016, 7, 1),
             115: datetime.date(2025, 9, 1)}
    assert T.release_at("2016-04-08", dates) == 84
    assert T.release_at("2002-01-31", dates) == 48  # before the first release of the graph
    assert T.release_at(None, dates) == T.TARGET


def test_the_committees_file_of_a_release_is_its_first_quarterly_file_after_the_releases_month():
    from idtrack_reproducibility.experiments.knowledge import paths as P
    from idtrack_reproducibility.harness.archives import ARCHIVE

    q = P.HGNC_QUARTERLY + "hgnc_complete_set_{}.txt"
    listing = {"items": [{"name": q.format(d)} for d in ("2025-07-01", "2025-10-07", "2026-01-06")]
               + [{"name": q.format("2025-09-30").replace(".txt", ".tsv")}, {"name": "hgnc/other/file.txt"}]}
    release = next(r for r, a in ARCHIVE.items() if a == "sep2025")
    assert P.month_after(release) == datetime.date(2025, 10, 1)
    assert P.hgnc_target_name(listing, release) == "hgnc_complete_set_2025-10-07.txt"
    with pytest.raises(SystemExit):
        P.hgnc_target_name({"items": [{"name": q.format("2025-07-01")}]}, release)


def test_the_index_row_of_the_committees_file_names_the_release_it_serves():
    from idtrack_reproducibility import target as TG
    from idtrack_reproducibility.experiments.knowledge import fetch as KF
    name, address, what = KF.hgnc_target_source("hgnc_complete_set_2026-07-03.txt", release=116)
    assert address.endswith("/hgnc_complete_set_2026-07-03.txt")
    assert "Ensembl 116 (June 2026)" in what and "Ensembl 116's genes" in what
    assert f"Ensembl {TG.TARGET}" in KF.hgnc_target_source("hgnc_complete_set_2026-07-03.txt")[2]


def test_msigdb_pairs_are_read_in_parallel(tmp_path, monkeypatch):
    raw = tmp_path / "raw"
    raw.mkdir()
    (raw / "msigdb.vX.symbols.gmt").write_text("SET_A\turl\tMCM2\tMCM7\nSET_B\turl\tTP53\n")
    (raw / "msigdb.vX.entrez.gmt").write_text("SET_A\turl\t4171\t4176\nSET_B\turl\t7157\t1\n")
    monkeypatch.setenv("IDTRACK_KNOWLEDGE_STORE", str(tmp_path))
    pairs, bad = T.msigdb_pairs("X")
    assert pairs == [("SET_A", "MCM2", "4171"), ("SET_A", "MCM7", "4176")] and bad == ["SET_B"]


def test_place_distance():
    assert PL.distance(("1", 100, 200), "1", 150, 150) == 0
    assert PL.distance(("1", 100, 200), "1", 210, 210) == 10
    assert PL.distance(("1", 100, 200), "2", 150, 150) is None


def test_fixed_classifier_and_kappa():
    cen = pd.DataFrame({"A": [1.0, 0.0, -1.0, 0.5], "B": [-1.0, 0.0, 1.0, -0.5]}, index=list("wxyz"))
    rng = np.random.default_rng(0)
    a = np.array([[2, 1, 0, 1.5], [0, 1, 2, 0.5]] * 10, float) + rng.normal(0, 0.01, (20, 4))
    data = pd.DataFrame(a, columns=list("wxyz"))
    calls = SG.classify(data, cen)
    assert calls == ["A", "B"] * 10
    assert SG.kappa(calls, calls) == 1.0
    assert SG.kappa(["A", "B"], ["B", "A"]) < 0


def test_a_source_a_step_reads_ends_the_fetch_on_any_failure_and_a_candidate_is_passed_over_only_when_absent():
    """A source a step reads that cannot be had, whatever its class, ends the fetch naming each with its status; a
    candidate (a step reads it where it is and takes its absence as an answer) is passed over only when absent."""
    from idtrack_reproducibility.experiments.knowledge.fetch import CANDIDATES, _outcome
    assert _outcome({"a": {"status": "200"}}) == 0
    msg = _outcome({"a": {"status": "200"}, "b": {"status": "500"}, "c": {"status": "404"}, "f": {"status": "403"},
                    "d": {"status": "error:TimeoutError"}, "e": {"status": "410"}})
    assert "['b: 500', 'c: 404', 'd: error:TimeoutError', 'e: 410', 'f: 403']" in msg
    cand = sorted(CANDIDATES)[0]
    assert _outcome({cand: {"status": "404"}, "a": {"status": "200"}}) == 0
    for status in ("503", "403", "error:URLError"):
        assert f"'{cand}: {status}'" in _outcome({cand: {"status": status}})


def test_pam50_joins_a_gene_outside_the_half_as_the_truth():
    import pandas as pd
    ln = pd.DataFrame({"symbol": ["AAA", "BBB"], "fold": ["open", "sealed"],
                       "idtrack_date_answer": ["ENSG1", "ENSG9"], "exact_answer": ["AAA", "BBB"]}).set_index("symbol")
    hg = type("H", (), {"by_ensembl": {"ENSG1": "HGNC:1", "ENSG9": "HGNC:9"}})()
    truth, best = {"AAA": "HGNC:1", "BBB": "HGNC:2"}, {"HGNC:1": "p1", "HGNC:2": "p2", "HGNC:9": "p9"}
    shut = SG.route_join("idtrack_date", ["AAA", "BBB"], ln, truth, best, hg, hg, own={"AAA"})
    assert shut == ({"AAA": "HGNC:1", "BBB": "HGNC:2"}, 1)  # the other half's answer is not read
    sealed = SG.route_join("idtrack_date", ["AAA", "BBB"], ln, truth, best, hg, hg, own={"BBB"})
    assert sealed == ({"AAA": "HGNC:1", "BBB": "HGNC:9"}, 1)
    assert SG.route_join("truth", ["AAA", "BBB"], ln, truth, best, hg, hg) == ({"AAA": "HGNC:1", "BBB": "HGNC:2"}, 0)


def test_pam50_reads_an_ensembl_answer_through_the_targets_committee_file_as_score_does():
    """An Ensembl id of the target that today's committee file no longer lists joins through the target's file; a
    symbol route still reads today's approved symbols."""
    ln = pd.DataFrame({"symbol": ["AAA"], "fold": ["open"], "idtrack_date_answer": ["ENSG1"],
                       "exact_answer": ["AAA"]}).set_index("symbol")
    today = type("H", (), {"by_ensembl": {}, "approved": {"AAA": "HGNC:1"}, "approved_upper": {}})()
    target = type("H", (), {"by_ensembl": {"ENSG1": "HGNC:1"}, "approved": {}, "approved_upper": {}})()
    truth, best = {"AAA": "HGNC:1"}, {"HGNC:1": "p1"}
    assert SG.route_join("idtrack_date", ["AAA"], ln, truth, best, today, h_target=target) == ({"AAA": "HGNC:1"}, 0)
    assert SG.route_join("exact", ["AAA"], ln, truth, best, today, h_target=target) == ({"AAA": "HGNC:1"}, 0)


def _units(n_open=2, n_sealed=2):
    """HGNC-like units of both halves and the first seen unit of the experiment (sealed, to be left out)."""
    opens = [f"HGNC:{i}" for i in range(1, 400) if FO.fold(f"HGNC:{i}") == "open"][:n_open]
    seals = [f"HGNC:{i}" for i in range(1, 400) if FO.fold(f"HGNC:{i}") == "sealed"
             and f"HGNC:{i}" not in FO.seen("knowledge")][:n_sealed]
    return opens, seals, sorted(FO.seen("knowledge"))[0]


def test_rates_give_three_halves_leave_out_the_seen_and_publish_no_held_out_row_of_idtrack(tmp_path):
    opens, seals, seen = _units()
    units = opens + seals + [seen]
    df = pd.DataFrame(dict(collection="c", truth=units, second="", fold=[FO.fold(u) for u in units], cls="current",
                           pub_stratum="p", symbol=[f"S{i}" for i in range(5)]))
    for r in S.ROUTES:
        df[f"{r}_out"] = ["right", "wrong", "right", "right", "right"]
        df[f"{r}_restored"], df[f"{r}_harm"] = 0, 0
    r = S.rates(df)
    a = r[(r.route == "idtrack_date") & (r.stratum_kind == "all")].set_index("fold")
    assert a.loc["open", ["n", "judged_units", "seen_left_out", "right"]].tolist() == [2, 2, 0, 1]
    assert a.loc["sealed", ["n", "judged_units", "seen_left_out", "right"]].tolist() == [2, 2, 1, 2]
    assert a.loc["both", ["n", "judged_units", "seen_left_out", "right"]].tolist() == [4, 4, 1, 3]
    path = str(tmp_path / "rates.tsv")
    S.write_halves(r, path)
    pub, twin = pd.read_csv(path, sep="\t"), pd.read_csv(str(tmp_path / "rates_sealed.tsv"), sep="\t")
    assert set(pub[pub.route.isin(S.IDTRACK)].fold) == {"open"}
    assert set(pub[pub.route == "seurat_today"].fold) == {"open", "sealed", "both"}
    assert set(twin.fold) == {"sealed", "both"} and set(S.IDTRACK) < set(twin.route) and "exact" in set(twin.route)
    # the places' rates, by the same halves
    pl = df[["collection", "fold"]].assign(place_genes=1, n=[1, 1, 2, 1, 1], unit=units)
    for route in PL.ROUTES:
        pl[route] = ["on", "off", "on", "on", "on"]
    pr = PL.places_rates(pl, PL.ROUTES)
    b = pr[pr.route == "idtrack_none"].set_index("fold")
    assert b["n"].tolist() == [2, 3, 5] and b["judged_units"].tolist() == [2, 2, 4] and b["on"].tolist() == [1, 3, 4]
    assert b["seen_left_out"].tolist() == [0, 1, 1]


def test_rates_compare_the_routes_on_the_units_every_route_decides_and_pair_them_there(tmp_path):
    """A unit the Ensembl routes leave undecided stays in the symbol routes' own rows (two denominators, each with
    the rows it leaves undecided), and the rows on the units every route decides, and the paired differences of
    IDTrack's routes and the baseline against each updater, are computed on the same units."""
    opens, seals, _ = _units(3, 2)
    units = opens + seals
    df = pd.DataFrame(dict(collection="c", truth=units, second="", fold=[FO.fold(u) for u in units], cls="current",
                           pub_stratum="p", symbol=[f"S{i}" for i in range(5)]))
    for r in S.ROUTES:
        df[f"{r}_out"] = ["right", "wrong", "right", "right", "wrong"]
        df[f"{r}_restored"], df[f"{r}_harm"] = 0, 0
    for r in S.ENSEMBL_ROUTES:  # the third open unit and the second sealed one: no Ensembl id of the target
        df[f"{r}_out"] = ["right", "right", "undecided", "right", "undecided"]
    r = S.rates(df)
    own = r[r.stratum_kind == "all"].set_index(["route", "fold"])
    assert own.loc[("exact", "open"), ["n", "undecided_left_out"]].tolist() == [3, 0]
    assert own.loc[("idtrack_date", "open"), ["n", "undecided_left_out"]].tolist() == [2, 1]
    common = r[r.stratum_kind == "common"].set_index(["route", "fold"])
    for route in ("exact", "seurat_today", "release_aware", "idtrack_date"):
        assert common.loc[(route, "open"), ["n", "judged_units", "undecided_left_out"]].tolist() == [2, 2, 1]
        assert common.loc[(route, "both"), ["n", "undecided_left_out"]].tolist() == [3, 2]
    assert common.loc[("exact", "open"), "right"] == 1 and common.loc[("idtrack_date", "open"), "right"] == 2
    p = S.paired(df)
    assert set(p.route) == set(S.IDTRACK) | {"release_aware"} and set(p.against) == set(S.SYMBOL_ROUTES)
    x = p.set_index(["route", "against", "fold"]).loc[("idtrack_date", "exact", "open")]
    assert [x.n, x.a_right, x.b_right, x.a_only, x.b_only] == [2, 2, 1, 1, 0] and x.right_diff == 0.5
    assert x.undecided_left_out == 1
    path = str(tmp_path / "paired.tsv")
    S.write_halves(p, path)
    pub, twin = pd.read_csv(path, sep="\t"), pd.read_csv(str(tmp_path / "paired_sealed.tsv"), sep="\t")
    assert set(pub[pub.route.isin(S.IDTRACK)].fold) == {"open"}
    assert set(pub[pub.route == "release_aware"].fold) == {"open", "sealed", "both"}
    assert set(twin.fold) == {"sealed", "both"} and set(S.IDTRACK) < set(twin.route)


def test_the_composed_two_line_and_every_pair_against_it_lie_in_the_twins_on_the_held_out_halves(tmp_path):
    """`two_line` reads the committee's table, then HGNChelper's suggestion: a composed route, so its rows on the
    sealed half and both, and the paired rows that compare a route with it there, lie in the sealed twins."""
    assert S.sealed("two_line") and not S.sealed("hgnchelper") and not S.sealed("release_aware")
    rates = pd.DataFrame(dict(route=["two_line", "hgnchelper"] * 3, fold=["open"] * 2 + ["sealed"] * 2 + ["both"] * 2,
                              n=1))
    S.write_halves(rates, str(tmp_path / "rates.tsv"))
    pub, twin = pd.read_csv(tmp_path / "rates.tsv", sep="\t"), pd.read_csv(tmp_path / "rates_sealed.tsv", sep="\t")
    assert set(pub[pub.route == "two_line"].fold) == {"open"}
    assert set(pub[pub.route == "hgnchelper"].fold) == {"open", "sealed", "both"}
    assert set(twin[twin.route == "two_line"].fold) == {"sealed", "both"}
    paired = pd.DataFrame(dict(route="release_aware", against=["two_line", "exact"] * 2,
                               fold=["open"] * 2 + ["both"] * 2, n=1))
    S.write_halves(paired, str(tmp_path / "paired.tsv"))
    pub, twin = pd.read_csv(tmp_path / "paired.tsv", sep="\t"), pd.read_csv(tmp_path / "paired_sealed.tsv", sep="\t")
    assert pub[["against", "fold"]].values.tolist() == [["two_line", "open"], ["exact", "open"], ["exact", "both"]]
    assert twin[["against", "fold"]].values.tolist() == [["two_line", "both"], ["exact", "both"]]


def test_genesets_are_scored_on_the_members_of_each_half():
    from idtrack_reproducibility.experiments.knowledge import genesets as GS
    opens, seals, seen = _units()
    fixed = {"SET1": [("A", "1", opens[0]), ("B", "2", seals[0]), ("K", "9", seen)],
             "SET2": [("C", "3", seals[1])]}
    outs = {r: {("A", "NCBI:1"): "right", ("B", "NCBI:2"): "wrong", ("C", "NCBI:3"): "right",
                ("K", "NCBI:9"): "wrong"} for r in ("exact", "idtrack_date")}
    sm, per_set = GS.score_sets(fixed, outs, ["exact", "idtrack_date"])
    i = sm[sm.route == "idtrack_date"].set_index("members_half")
    assert i["sets"].tolist() == [1, 2, 2] and i["kept"].tolist() == [1, 1, 1]
    assert i["members_wrong"].tolist() == [0, 1, 1] and i["seen_left_out"].tolist() == [0, 1, 1]
    assert i["judged_units"].tolist() == [1, 2, 3]


def test_a_gene_set_member_undecided_under_any_route_is_left_out_for_every_route():
    from idtrack_reproducibility.experiments.knowledge import genesets as GS
    opens, _, _ = _units(n_open=3)
    fixed = {"SET1": [("A", "1", opens[0]), ("U", "2", opens[1])], "ONLY_U": [("V", "3", opens[2])]}
    outs = {"exact": {("A", "NCBI:1"): "right", ("U", "NCBI:2"): "right", ("V", "NCBI:3"): "right"},
            "idtrack_date": {("A", "NCBI:1"): "right", ("U", "NCBI:2"): "undecided", ("V", "NCBI:3"): "undecided"}}
    sm, per_set = GS.score_sets(fixed, outs, ["exact", "idtrack_date"])
    o = sm[sm.members_half == "open"].set_index("route")
    for route in ("exact", "idtrack_date"):  # the same members for both routes: the set kept by both
        assert o.loc[route, ["sets", "kept", "members", "members_not_right", "members_undecided",
                             "judged_units"]].tolist() == [1, 1, 1, 0, 2, 1]
    s = per_set[per_set.members_half == "open"]
    assert set(s["set"]) == {"SET1"} and s["undecided"].tolist() == [1, 1] and s["kept"].tolist() == [1, 1]


def test_pam50_is_called_for_each_half_with_the_other_genes_joined_as_the_truth():
    opens, seals, seen = _units(3, 2)
    genes = opens + seals + [seen]
    syms = [f"G{i}" for i in range(len(genes))]
    ln = pd.DataFrame(dict(symbol=syms, truth=genes, second="", fold=[FO.fold(g) for g in genes])).set_index("symbol")
    for r in S.ROUTES:
        ln[f"{r}_answer"] = syms
    ln["exact_answer"] = ["", "", "", "", "", ""]  # exact loses every gene of every half
    hg = type("H", (), {"by_ensembl": {}, "approved": dict(zip(syms, genes)), "approved_upper": {}})()
    truth = dict(zip(syms, genes))
    rng = np.random.default_rng(1)
    cen = pd.DataFrame(rng.normal(size=(6, 2)), index=syms, columns=["LumA", "Basal"])
    data = pd.DataFrame(rng.normal(size=(8, 6)), columns=[f"p{i}" for i in range(6)])
    best = {g: f"p{i}" for i, g in enumerate(genes)}
    calls, summary = SG.run(cen, ln, truth, {"nkis": (data, best)}, hg, hg)
    e = summary[summary.route == "exact"].set_index("fold")
    assert e["genes_in_half"].tolist() == [3, 2, 5] and e["seen_left_out"].tolist() == [0, 1, 1]
    assert e["genes_joined"].tolist() == [3, 4, 1] and e["joined_as_truth"].tolist() == [3, 4, 1]
    assert set(calls.fold) == {"open", "sealed", "both"}


def test_every_path_the_fetcher_writes_matches_a_source_pattern(data_root, monkeypatch):
    """The fetch run on answers made here (every source a 200, one refused): each file it writes, the archive's
    listing, the committees' file it names and the refused answer kept under `failed/`, has a row of `SOURCES`."""
    import io
    import json
    import os

    from idtrack_reproducibility.experiments import sources as SO
    from idtrack_reproducibility.experiments.knowledge import fetch as F
    from idtrack_reproducibility.experiments.knowledge import paths as P
    import urllib.error

    q = P.HGNC_QUARTERLY + "hgnc_complete_set_{}.txt"
    after = P.month_after(T.TARGET)
    listing = {"items": [{"name": q.format(after.isoformat())}]}
    refused = F.SOURCES[0][1]

    class Answer(io.BytesIO):
        status = 200
        headers = {}

        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

    def urlopen(req, timeout=None):
        if req.full_url == refused:
            raise urllib.error.HTTPError(req.full_url, 500, "refused", {}, io.BytesIO(b"no"))
        return Answer(json.dumps(listing).encode() if "/storage/v1/b/" in req.full_url else b"x")

    monkeypatch.setattr(F, "PAUSE", 0)
    monkeypatch.setattr(F.urllib.request, "urlopen", urlopen)
    with pytest.raises(SystemExit):
        F.main([])
    F.get(RC.rest_name("A/B"), "https://rest.example/A", "a previous symbol")  # the updaters' answers
    rules = SO._rules("knowledge")
    written = []
    for dp, _, fns in os.walk(P.raw()):
        written += [os.path.relpath(os.path.join(dp, f), P.raw()) for f in fns if f not in SO.NOT_STORED]
    assert P.HGNC_LISTING in written and P.hgnc_target_name() in written
    assert any(w.startswith("failed/") for w in written) and any(w.startswith("hgnc_rest/") for w in written)
    assert len(written) == len(F.SOURCES) + 2
    assert [w for w in written if SO.classify("knowledge", w, rules) is None] == []


def _memberships(P, rows):
    """`tables/memberships.tsv.gz` of the store: (collection, list, symbol, date) rows."""
    os.makedirs(P.tables(), exist_ok=True)
    pd.DataFrame([dict(collection=c, list=x, symbol=s, second="", date=d) for c, x, s, d in rows]).to_csv(
        P.tables("memberships.tsv.gz"), sep="\t", index=False)


def test_the_reports_tables_publish_the_open_halfs_units_and_keep_the_held_out_in_twins(tmp_path, monkeypatch):
    """The step `report` reads IDTrack's answers, so its tables of units (the red rows, the markers that name another
    gene, the updaters' census) publish the units of the open half alone; the units held out lie in sealed twins with
    every route's columns, IDTrack's included."""
    import types

    from idtrack_reproducibility.experiments.knowledge import paths as P
    from idtrack_reproducibility.experiments.knowledge import report as R
    monkeypatch.setenv("IDTRACK_KNOWLEDGE_STORE", str(tmp_path))
    units = [f"HGNC:{i}" for i in range(1, 400)]
    opened = next(u for u in units if FO.fold(u) == "open")
    sealed = next(u for u in units if FO.fold(u) == "sealed")
    hg = types.SimpleNamespace(symbol={}, location={}, approved={"A": opened, "B": sealed})
    monkeypatch.setattr(R.N, "Hgnc", lambda: hg)
    monkeypatch.setattr(R.S, "hgnc_target", lambda: types.SimpleNamespace(ensembl={}, by_ensembl={}))
    monkeypatch.setattr(R.H, "gtf_genes", lambda *a: {})
    rows = []
    for coll, symbol, truth in (("cellmarker2", "A", opened), ("cellmarker2", "B", sealed),
                                ("census_hgnc", "A", opened), ("census_hgnc", "B", sealed)):
        row = dict(collection=coll, symbol=symbol, second="", date="2019", cls="another_gene", pubs="1", n_lists="1",
                   truth=truth, fold=FO.fold(truth))
        for r in S.ROUTES:
            row[f"{r}_out"], row[f"{r}_answer"] = "wrong", "A"
        rows.append(row)
    os.makedirs(P.scores("v", ""), exist_ok=True)
    pd.DataFrame(rows).to_csv(P.scores("v", "lines.tsv.gz"), sep="\t", index=False)
    _memberships(P, [("msigdb_2026.2.Hs", "S1", "A", "2026-10-15")])
    R.main(["--version", "v"])
    for name in ("red_rows_cellmarker2", "markers_another_gene", "census_changed_by_updaters"):
        pub = pd.read_csv(P.scores("v", "tables", f"{name}.tsv"), sep="\t", dtype=str)
        twin = pd.read_csv(P.scores("v", "tables", f"{name}_sealed.tsv"), sep="\t", dtype=str)
        assert set(pub["fold"]) == {"open"} and set(twin["fold"]) == {"sealed"}, name
    twin = pd.read_csv(P.scores("v", "tables", "red_rows_cellmarker2_sealed.tsv"), sep="\t", dtype=str)
    assert (twin[[f"{r}_out" for r in S.IDTRACK]] == "wrong").all().all()


@pytest.mark.parametrize("experiment", ["knowledge", "uc_gwas", "uc_lists", "uc_lncrna", "uc_models"])
def test_no_command_of_the_use_cases_has_a_default_that_names_a_version(experiment):
    """`--version`, `--label` and `--idtrack-version` are required or have no default that names a version (a default
    of none is read from the installed package), and no usage line names a version: a command run by hand never
    scores one version's answers under another's name."""
    import ast
    import pathlib
    import re
    folder = pathlib.Path(FO.__file__).parent / experiment
    version = re.compile(r"^\d+\.\d+\.\d+")
    bad = []
    for f in sorted(folder.glob("*.py")):
        text = f.read_text()
        bad += [f"{f.name}: {m.group(0)}" for m in re.finditer(r"--(?:version|label|idtrack-version) \[?\d+\.\d+\.\d+",
                                                                text)]
        for node in ast.walk(ast.parse(text)):
            if isinstance(node, ast.Call) and getattr(node.func, "attr", "") == "add_argument":
                for kw in node.keywords:
                    if kw.arg == "default" and isinstance(kw.value, ast.Constant) and \
                            version.match(str(kw.value.value)):
                        bad.append(f"{f.name}:{node.lineno} default {kw.value.value}")
    assert not bad, bad


def test_the_paired_interval_is_a_bootstrap_over_symbols_shared_by_every_pair():
    d = pd.DataFrame(dict(symbol=["A", "A", "B", "C"]))
    drawn = S.draws(d, n=200)
    assert drawn[1].tolist() == [2.0, 1.0, 1.0]
    lo, hi = S.boot_diff(drawn, [1, 1, 0, 1], [0, 0, 0, 1])
    assert 0 <= lo <= 0.5 <= hi <= 1
    assert S.boot_diff(drawn, [1, 0, 1, 0], [1, 0, 1, 0]) == (0.0, 0.0)


def test_an_absent_name_is_fetched_once_and_a_passing_or_refused_one_is_asked_again(data_root, monkeypatch):
    """The source's answer that it holds no such record (404, 410) is that day's answer: a later call sends no request
    for the name, `--retry-absent` (`retry_absent`) asks once more and keeps the later answer beside the earlier; a 200
    then makes the name stored. A passing failure (a 5xx, a transfer that broke off) and a refused one (another status)
    are no answer: asked again by the next call. The fetch ends non-zero naming each name it could not have, an absent
    one included, as long as it stays absent."""
    import io
    import os
    import urllib.error

    import pytest

    from idtrack_reproducibility.experiments.knowledge import fetch as F
    from idtrack_reproducibility.experiments.knowledge import paths as P

    class Answer(io.BytesIO):
        status = 200
        headers = {}

        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

    asked, plan = [], {}

    def urlopen(req, timeout=None):
        asked.append(req.full_url)
        what = plan[req.full_url].pop(0)
        if isinstance(what, int):
            raise urllib.error.HTTPError(req.full_url, what, "no", {}, io.BytesIO(b"an answer"))
        if what == "break":
            raise TimeoutError("no answer")
        return Answer(b"the text")

    monkeypatch.setattr(F, "PAUSE", 0)
    monkeypatch.setattr(F.urllib.request, "urlopen", urlopen)
    os.makedirs(P.raw(), exist_ok=True)
    plan["https://example.org/t"] = [404]
    assert F.get("t.xml", "https://example.org/t", "a text")["status"] == "404"
    assert asked == ["https://example.org/t"] and F.absent("t.xml") is not None

    def no_request(*a, **k):
        raise AssertionError("a stored absent answer was asked again")

    monkeypatch.setattr(F.urllib.request, "urlopen", no_request)
    rows = {"t.xml": F.get("t.xml", "https://example.org/t", "a text")}
    assert rows["t.xml"]["status"] == "404" and "t.xml: 404" in F._outcome(rows) and "--retry-absent" in F._outcome(rows)
    monkeypatch.setattr(F.urllib.request, "urlopen", urlopen)
    plan["https://example.org/t"] = ["ok"]
    assert F.get("t.xml", "https://example.org/t", "a text", retry_absent=True)["status"] == "200"
    kept = [n for n in os.listdir(P.raw("failed")) if n.startswith("t.xml.")]
    assert len(kept) == 1 and open(P.raw("t.xml"), "rb").read() == b"the text"
    assert "t.xml" in F.stored() and F.absent("t.xml") is None
    for name, first in (("b.txt", "break"), ("s.txt", 500), ("r.txt", 403), ("l.txt", 429)):
        asked.clear()
        plan[f"https://example.org/{name}"] = [first, "ok"]
        row = F.get(name, f"https://example.org/{name}", "a file")
        assert F.absent(name) is None and isinstance(F._outcome({name: row}), str)
        assert name in F._outcome({name: row}) and row["status"] in F._outcome({name: row})
        assert F.get(name, f"https://example.org/{name}", "a file")["status"] == "200"
        assert len(asked) == 2
    with pytest.raises(SystemExit, match="knowledge: could not have"):
        import sys
        sys.exit(F._outcome({"s.txt": dict(status="503")}))


def test_the_rest_check_records_fetch_failed_only_on_the_services_answer_and_stops_on_another_failure(data_root,
                                                                                                      monkeypatch):
    """A symbol HGNC's REST service answers it holds no record for (404, 410) is a verdict, `fetch_failed`; a passing
    or refused failure decides nothing: the step stops before writing the table, naming each symbol and status."""
    import os

    from idtrack_reproducibility.experiments.knowledge import paths as P

    monkeypatch.setattr(RC.N, "Hgnc", lambda: type("H", (), {"approved": {"AAA": 1, "BBB": 2}})())
    monkeypatch.setattr(RC, "seurat_rule", lambda s, hg, how: s)
    status = {}
    monkeypatch.setattr(RC.F, "get", lambda name, url, what, headers=None: dict(status=status[url.rsplit("/", 1)[1]]))
    os.makedirs(P.updaters(), exist_ok=True)
    status.update(AAA="404", BBB="410")
    RC.check(5)
    assert open(P.updaters("seurat_rest_check.tsv")).read().count("fetch_failed") == 2
    for bad in ("503", "error:TimeoutError", "403"):
        status.update(AAA="404", BBB=bad)
        with pytest.raises(SystemExit, match=f"\\['BBB: {bad}'\\]"):
            RC.check(5)


def _named_elsewhere(name, own):
    """The code files under the experiments folder, other than `own` (the fetch module and the declarations), that
    name `name`."""
    import os

    from idtrack_reproducibility.experiments import spine as SP
    root = os.path.join(SP.SRC, SP.PACKAGE, "experiments")
    found = []
    for d, dirs, files in os.walk(root):
        dirs[:] = [x for x in dirs if x != "__pycache__"]
        for f in files:
            p = os.path.join(d, f)
            if f.endswith((".py", ".R")) and os.path.relpath(p, root) not in own and name in open(p).read():
                found.append(os.path.relpath(p, root))
    return found


def test_a_record_is_opened_by_no_step_and_only_a_source_a_step_reads_ends_the_fetch():
    """The declaration of records stays true: no module of any experiment names a file declared a record (it fails the
    day a step starts to read one), and every source not declared a record ends the fetch when it cannot be had,
    while a record's failure is reported and does not."""
    from idtrack_reproducibility.experiments.knowledge import fetch as F
    names = [n for n, _, _ in F.SOURCES]
    assert F.RECORDS <= set(names) and F.CANDIDATES <= set(names) and not F.RECORDS & F.CANDIDATES
    from idtrack_reproducibility.experiments.knowledge import tables as TB
    assert "ensembl_ftp_release-{r}_gtf_homo_sapiens.html" in open(TB.__file__).read()  # the candidates' reader
    assert {n: _named_elsewhere(n, {"knowledge/fetch.py", "knowledge/steps.py"}) for n in F.RECORDS} == \
        {n: [] for n in F.RECORDS}
    for status in ("404", "503", "403", "error:TimeoutError"):
        msg = F._outcome({n: dict(status=status) for n in names})
        passed = F.RECORDS | (F.CANDIDATES if status == "404" else set())
        assert all(f"'{n}: {status}'" in msg for n in names if n not in passed)
        assert not any(f"'{n}: " in msg for n in passed)
    assert F._outcome({n: dict(status="503") for n in F.RECORDS}) == 0
    assert F._outcome({n: dict(status="404") for n in F.RECORDS | F.CANDIDATES}) == 0


def test_a_collection_whose_entries_carry_a_year_is_rated_by_bands_of_years_with_an_interval_over_units():
    """A collection whose entries carry the year of the paper they cite (more than one year among its entries) gains
    rows of `stratum_kind` `year` (until 2010, 2011 to 2015, since 2016, no year); a collection of one date gains none.
    Their intervals are over the fold's units, a unit drawn with all its rows."""
    opens, _, _ = _units(4, 0)
    a, b, c, d = opens
    years = ["2005-06-30", "2005-06-30", "2005-06-30", "2009-06-30", "2012-06-30", "2018-06-30", ""]
    units = [a, a, a, b, c, d, d]
    m = pd.DataFrame(dict(collection="m", truth=units, second="", date=years, fold="open", cls="current",
                          pub_stratum="p", symbol=[f"S{i}" for i in range(7)]))
    one = m.assign(collection="one", date="2020-03-27")
    df = pd.concat([m, one], ignore_index=True)
    for r in S.ROUTES:
        df[f"{r}_out"] = ["none", "none", "none", "right", "right", "none", "right"] * 2
        df[f"{r}_restored"], df[f"{r}_harm"] = 0, 0
    r = S.rates(df)
    y = r[(r.stratum_kind == "year") & (r.route == "exact") & (r.fold == "open")].set_index("stratum")
    assert set(r[r.stratum_kind == "year"].collection) == {"m"}
    assert y.loc[["until_2010", "2011_2015", "since_2016", "no_year"], ["n", "none", "judged_units"]].values.tolist() == [
        [4, 3, 2], [1, 0, 1], [1, 1, 1], [1, 0, 1]]
    assert (y["interval"] == "bootstrap_units").all()
    assert set(r[r.stratum_kind != "year"].interval) == {"wilson_rows"}
    # two units, one of three rows with no gene and one right: a unit drawn twice gives 0 or 1
    assert (y.loc["until_2010", "none_lo"], y.loc["until_2010", "none_hi"]) == (0.0, 1.0)


def test_the_census_counts_the_gene_sets_holding_each_changed_symbol_and_flags_its_case_by_rule(tmp_path, monkeypatch):
    """`census_changed_by_updaters.tsv` gives each approved symbol an updater changes the number of sets of the newest
    gene-set collection stored that hold it (`msigdb_sets`, with `msigdb_version`), and flags per updater the case:
    the row of the open half with the most such sets, ties by the symbol."""
    import types

    from idtrack_reproducibility.experiments.knowledge import paths as P
    from idtrack_reproducibility.experiments.knowledge import report as R
    monkeypatch.setenv("IDTRACK_KNOWLEDGE_STORE", str(tmp_path))
    opened = [u for u in (f"HGNC:{i}" for i in range(1, 400)) if FO.fold(u) == "open"][:3]
    sealed = next(u for u in (f"HGNC:{i}" for i in range(1, 400)) if FO.fold(u) == "sealed")
    genes = dict(zip(("A", "C", "D", "B"), opened + [sealed]))
    hg = types.SimpleNamespace(symbol={}, location={}, approved=dict(genes, X="HGNC:999"))
    monkeypatch.setattr(R.N, "Hgnc", lambda: hg)
    monkeypatch.setattr(R.S, "hgnc_target", lambda: types.SimpleNamespace(ensembl={}, by_ensembl={}))
    monkeypatch.setattr(R.H, "gtf_genes", lambda *a: {})
    rows = []
    for symbol, truth in genes.items():
        row = dict(collection="census_hgnc", symbol=symbol, second=truth, date="", cls="current", pubs="1",
                   n_lists="1", truth=truth, fold=FO.fold(truth))
        for r in S.ROUTES:
            row[f"{r}_out"], row[f"{r}_answer"] = ("wrong", "X") if r in ("seurat_today", "limma_table") else ("right",
                                                                                                         symbol)
        rows.append(row)
    os.makedirs(P.scores("v", ""), exist_ok=True)
    pd.DataFrame(rows).to_csv(P.scores("v", "lines.tsv.gz"), sep="\t", index=False)
    new, old = ("msigdb_2026.2.Hs", "2026-10-15"), ("msigdb_6.0", "2017-04-05")
    _memberships(P, [(*new[:1], f"S{i}", "A", new[1]) for i in range(2)]
                 + [(*new[:1], f"S{i}", "C", new[1]) for i in range(3)] + [(*new[:1], "S0", "C", new[1])]
                 + [(*new[:1], f"S{i}", "D", new[1]) for i in range(3)]
                 + [(*old[:1], f"T{i}", "A", old[1]) for i in range(9)]
                 + [(*new[:1], f"S{i}", "B", new[1]) for i in range(7)] + [("cellmarker2", "L", "A", "2019-06-30")])
    R.main(["--version", "v"])
    pub = pd.read_csv(P.scores("v", "tables", "census_changed_by_updaters.tsv"), sep="\t", dtype=str)
    twin = pd.read_csv(P.scores("v", "tables", "census_changed_by_updaters_sealed.tsv"), sep="\t", dtype=str)
    got = pub.set_index(["updater", "approved_symbol"])
    assert got.loc["seurat_today", "msigdb_sets"].to_dict() == {"A": "2", "C": "3", "D": "3"}
    assert set(pub["msigdb_version"]) == {"msigdb_2026.2.Hs"}
    assert got.loc["seurat_today", "case"].to_dict() == {"A": "0", "C": "1", "D": "0"}
    assert got.loc["limma_table", "case"].to_dict() == {"A": "0", "C": "1", "D": "0"}
    assert twin[["approved_symbol", "msigdb_sets", "case"]].drop_duplicates().values.tolist() == [["B", "7", "0"]]
