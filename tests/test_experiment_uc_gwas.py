"""Experiment `uc_gwas`: the splitting and kinds of reported strings, the place rule, NCBI's dated reading, the walk of
the lower tiers of Ensembl's record, the enrichment test, the steps and the manifest, on invented data."""
import collections
import importlib
import os
import re

import numpy as np
import pytest
from scipy.stats import hypergeom

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.uc_gwas import enrich as E
from idtrack_reproducibility.experiments.uc_gwas import routes as R
from idtrack_reproducibility.experiments.uc_gwas import score as S
from idtrack_reproducibility.experiments.uc_gwas import steps as ST
from idtrack_reproducibility.experiments.uc_gwas import units as U

HERE = os.path.dirname(os.path.abspath(U.__file__))


def test_strings_split_and_drop_non_genes():
    assert U.strings("TRIB1, RP11-136O12.2; LOC157273 x APOE, NR, intergenic, Intergenic, NA") == [
        "TRIB1", "RP11-136O12.2", "LOC157273", "APOE"]
    assert U.strings('"FTO"') == ["FTO"]
    assert U.strings("") == []


@pytest.mark.parametrize("s, kind", [
    ("TRIB1", "approved"), ("trib1", "approved_case"), ("LOC157273", "loc"), ("RP11-136O12.2", "clone"),
    ("CTD-2377D24.8", "clone"), ("XXbac-BPG308J9.3", "clone"), ("AC092422.1", "accession"), ("C2orf43", "orf"),
    ("C2ORF43", "orf"), ("FLJ12345", "cdna"), ("KIAA0101", "cdna"), ("TRIB1-APOE", "readthrough"), ("MHC", "other")])
def test_kind(s, kind):
    approved = {"TRIB1": "HGNC:1", "APOE": "HGNC:2"}
    upper = {k.upper(): {v} for k, v in approved.items()}
    assert U.kind(s, approved, upper) == kind


def test_fold_is_the_shared_rule():
    import hashlib
    for unit in ("29228018", "17463246"):
        h = int(hashlib.sha256(("idtrack-fold-2026-11-30:" + unit).encode()).hexdigest()[:8], 16)
        assert FO.fold(unit) == ("sealed" if h % 2 else "open")


@pytest.fixture
def genes():
    # chromosome 1: A holds 1,000-2,000; B 5,000-6,000; C 3,000,000-3,100,000; chromosome 2: D
    return S.Genes({"A": ("1", 1000, 2000), "B": ("1", 5000, 6000), "C": ("1", 3_000_000, 3_100_000),
                    "D": ("2", 100, 200)})


def test_place_rule(genes):
    pos = [("1", 1500)]
    assert S.place(frozenset({"A"}), pos, genes) == ("on", 1)
    assert S.place(frozenset({"B"}), [("1", 4500)], genes) == ("nearest", 1)  # 500 from B, 2,500 from A
    assert S.place(frozenset({"A"}), [("1", 4500)], genes) == ("near", 1)
    assert S.place(frozenset({"C"}), pos, genes) == ("far", 0)  # more than 1 Mb
    assert S.place(frozenset({"D"}), pos, genes) == ("far", 0)  # another chromosome
    assert S.place(frozenset({"A", "C"}), pos, genes) == ("tie", 1)
    assert S.place(frozenset({"C", "D"}), pos, genes) == ("tie", 0)
    assert S.place(frozenset(), pos, genes) == ("none", 0)
    assert S.place(frozenset({"HGNC:9"}), pos, genes) == ("no_place", 0)
    # several lead variants: the best of them counts
    assert S.place(frozenset({"C"}), [("1", 1500), ("1", 3_050_000)], genes) == ("on", 1)


def test_ncbi_outcome():
    assert S.ncbi_outcome(frozenset({"E1"}), {"E1"}) == "right"
    assert S.ncbi_outcome(frozenset({"E2"}), {"E1"}) == "wrong"
    assert S.ncbi_outcome(frozenset({"E1", "E2"}), {"E1"}) == "tie"
    assert S.ncbi_outcome(frozenset(), {"E1"}) == "none"
    assert S.ncbi_outcome(frozenset({"E1"}), None) == "undecided"


def test_ncbi_package_at_date():
    nd = object.__new__(S.NcbiDated)
    nd.pkg = ["2007-08-23", "2010-09-07", "2016-09-26"]
    assert nd.package_at("2005-01-01") == "2007-08-23"  # before the first package: the first
    assert nd.package_at("2010-09-07") == "2010-09-07"
    assert nd.package_at("2015-06-30") == "2010-09-07"
    assert nd.package_at("2026-01-01") == "2016-09-26"


def test_ncbi_truth_reads_one_official_gene_only():
    class Carry:
        ncbi = type("X", (), {"carry": staticmethod(lambda g: (g, "current"))})()

        @staticmethod
        def links(g):
            return {f"ENSG_{g}"}

    nd = object.__new__(S.NcbiDated)
    nd.pkg = ["2008-01-01", "2012-01-01"]
    nd.record = Carry()
    nd.periods = {"X1": [("2008-01-01", "2008-01-01", "11"), ("2012-01-01", "2012-01-01", "12")],
                  "X2": [("2008-01-01", "2012-01-01", "21"), ("2008-01-01", "2012-01-01", "22")]}
    assert nd.truth("X1", "2009-05-01") == ({"ENSG_11"}, "current")
    assert nd.truth("X1", "2013-05-01") == ({"ENSG_12"}, "current")
    assert nd.truth("X2", "2009-05-01") == (None, "several")
    assert nd.truth("NOPE", "2009-05-01") == (None, "not_official")


def test_lower_tiers_follow_transcript_and_translation_events():
    rec = object.__new__(R.Record)
    rec.tr = type("T", (), {})()
    rec.tr.order, rec.tr.eff = [1, 2, 3], {1: 70, 2: 80, 3: 90}
    succ = {"transcript": collections.defaultdict(dict), "translation": collections.defaultdict(dict)}
    succ["transcript"][1] = {"T0": {"T_old"}}  # before the release read: not crossed
    succ["transcript"][2] = {"T1": {"T2"}, "T9": {None}}  # T1 renamed, T9 retired
    succ["transcript"][3] = {"T2": {"T3"}}
    succ["translation"][2] = {"P1": {"P2"}}
    rec._tx = (succ, {"T3": "GENE_X", "T0": "GENE_Z"}, {"P2": "GENE_Y"})
    assert rec._walk_ids({"T1"}, "transcript", 75) == {"GENE_X"}
    assert rec._walk_ids({"T9"}, "transcript", 75) == set()
    assert rec._walk_ids({"T0"}, "transcript", 75) == {"GENE_Z"}  # no event after 75: the id lives on
    assert rec._walk_ids({"P1"}, "translation", 75) == {"GENE_Y"}
    assert rec._walk_ids({"T1"}, "transcript", 85) == set()  # session 2 is not crossed from 85; T1 is no id of the target


def test_ensembl_id_strings():
    assert R.ENSG.match("ENSG00000240095.") is None  # a stray dot: not an id as written
    assert R.ENSG.match("ENSG00000240095").group(1) == "ENSG00000240095"
    assert R.ENSG.match("ENSG00000240095.4").group(1) == "ENSG00000240095"
    assert R.ENSG.match("ENSA1") is None


def test_benjamini_hochberg():
    p = [0.01, 0.04, 0.03, 0.2]
    # sorted 0.01, 0.03, 0.04, 0.2 -> 0.04, 0.0533, 0.0533, 0.2
    assert np.allclose(E.bh(p), [0.04, 0.16 / 3, 0.16 / 3, 0.2])


def test_enrichment_test_is_the_hypergeometric_tail():
    lib = {"trait": ["A", "B", "C", "D"], "other": ["E", "F"]}
    qs = {"q": ["A", "B", "C", "X"]}
    universe = set("ABCDEFXYZW")
    res = E.test(lib, qs, universe)
    ov, p, q = res[("q", "trait")]
    assert ov == 3
    assert p == pytest.approx(hypergeom.sf(2, 10, 4, 4))
    assert ("q", "other") not in res  # fewer than two genes shared


def test_enrichment_single_gene_tail_in_closed_form(monkeypatch):
    monkeypatch.setattr(E, "MIN_OVERLAP", 1)
    lib = {"trait": ["A", "B", "C", "D"], "other": ["E", "F", "G"]}
    res = E.test(lib, {"q": ["A", "E", "X"]}, set("ABCDEFGXYZWV"))
    assert res[("q", "trait")][1] == pytest.approx(hypergeom.sf(0, 12, 4, 3))
    assert res[("q", "other")][1] == pytest.approx(hypergeom.sf(0, 12, 3, 3))


def test_a_paper_lies_in_one_half_when_the_catalogue_added_some_of_its_genes_later(tmp_path, monkeypatch):
    """The halves are drawn over papers (the judged units of every table): a paper of the open fold with a gene the
    catalogue added in its later part is held out whole, so that no paper is counted in both halves."""
    import gzip

    early, mixed = [p for p in (str(n) for n in range(30000000, 30000400)) if FO.fold(p) == "open"][:2]

    def row(pmid, genes, added):
        return {"REPORTED GENE(S)": genes, "CHR_ID": "1", "CHR_POS": "100", "PUBMEDID": pmid, "DATE": "2019-05-01",
                "DATE ADDED TO CATALOG": added, "DISEASE/TRAIT": "t"}

    rows = [row(early, "APOE", "2019-06-01"), row(mixed, "APOE", "2019-06-01"), row(mixed, "FTO", "2022-02-01")]
    monkeypatch.setattr(U, "read_catalogue", lambda path=None: enumerate(rows))
    monkeypatch.setattr(U.N, "Hgnc", lambda *a: type("H", (), dict(approved={"APOE", "FTO"},
                                                                   approved_upper={"APOE", "FTO"}))())
    monkeypatch.setattr(U.KT, "release_dates", lambda: {})
    monkeypatch.setattr(U.KT, "release_at", lambda date, dates: 96)
    monkeypatch.setattr(U.P, "tables", lambda *a: str(tmp_path.joinpath(*a)))
    U.build()
    with gzip.open(tmp_path / "units.tsv.gz", "rt") as fh:
        units = [dict(zip(U.COLUMNS, line.rstrip("\n").split("\t"))) for line in list(fh)[1:]]
    held = {(u["pmid"], u["string"]): (u["part"], u["held_out"]) for u in units}
    assert held == {(early, "APOE"): ("through_2020", "0"), (mixed, "APOE"): ("through_2020", "1"),
                    (mixed, "FTO"): ("added_2021_on", "1")}


def test_the_enrichment_step_declares_each_file_it_writes():
    """A step's outputs are its files (a pattern stands for the files it matches), not the folder that holds them:
    the enrichment step declares each file `enrich.main` writes into `scores/<label>/enrich/`."""
    step = next(s for s in ST.STEPS if s.name == "enrich")
    with open(E.__file__) as fh:
        written = set(re.findall(r'os\.path\.join\(out, "([^"]+)"\)', fh.read()))
    assert written and set(step.writes) == {f"scores/{{label}}/enrich/{f}" for f in written}


def test_steps_are_ordered_and_importable():
    names = [s.name for s in ST.STEPS]
    assert len(names) == len(set(names))
    seen = set()
    for s in ST.STEPS:
        assert {a for a in s.after if ":" not in a} <= seen
        seen.add(s.name)
        importlib.import_module(f"idtrack_reproducibility.experiments.uc_gwas{s.module}")
    assert [s.name for s in ST.STEPS if s.package and s.env == "idtrack"] == ["answers", "control_answers"]
    assert [s.name for s in ST.STEPS if s.fetches] == ["fetch"]


def test_manifest_of_sources():
    rows = open(os.path.join(HERE, "sources.tsv")).read().splitlines()
    head = rows[0].split("\t")
    assert head == ["name", "store", "address", "bytes", "sha256", "fetched", "refetch"]
    from idtrack_reproducibility.experiments.uc_gwas import fetch as F
    names = set()
    for line in rows[1:]:
        f = dict(zip(head, line.split("\t")))
        assert re.fullmatch(r"[0-9a-f]{64}", f["sha256"]) and int(f["bytes"]) > 0 and f["address"].startswith("https://")
        names.add(f["name"])
    assert {n for n, _, _ in F.SOURCES} | {n for n, _ in F.IMPORTED} <= names


def test_the_experiment_reads_and_writes_the_configured_experiments_location(tmp_path, monkeypatch):
    from idtrack_reproducibility import config as CFG
    from idtrack_reproducibility.experiments.uc_gwas import paths as UP
    cfg = tmp_path / "idtrack-repro.toml"
    cfg.write_text(f'[data]\nroot = "{tmp_path / "data"}"\nexperiments = "{tmp_path / "elsewhere"}"\n')
    monkeypatch.setenv("IDTRACK_REPRO_CONFIG", str(cfg))
    for k in ("IDTRACK_UC_GWAS_STORE", "IDTRACK_KNOWLEDGE_STORE", "IDTRACK_REPRO_EXPERIMENTS", "IDTRACK_REPRO_DATA_ROOT"):
        monkeypatch.delenv(k, raising=False)
    CFG.reset()
    try:
        assert UP.store("tables") == str(tmp_path / "elsewhere" / "uc_gwas" / "tables")
        assert UP.knowledge_raw("x") == str(tmp_path / "elsewhere" / "knowledge" / "raw" / "x")
        assert UP.authority_tables("t") == str(tmp_path / "elsewhere" / "authority_record" / "tables" / "t")
    finally:
        CFG.reset()


def test_summaries_give_three_halves_leave_out_the_seen_papers_and_publish_no_held_out_row_of_idtrack(tmp_path,
                                                                                                   monkeypatch):
    import pandas as pd

    opens = [str(i) for i in range(1000, 1400) if FO.fold(str(i)) == "open"][:3]
    seals = [str(i) for i in range(1000, 1400) if FO.fold(str(i)) == "sealed"][:1]
    seen = sorted(FO.seen("uc_gwas"))[0]
    # two open papers, one sealed, one open paper of the later part (held out) and one seen paper (left out)
    pm = opens[:2] + seals + [opens[2], seen]
    later = [False, False, False, True, False]
    held = [FO.fold(p) == "sealed" or lt for p, lt in zip(pm, later)]
    df = pd.DataFrame(dict(pmid=pm, held_out=["1" if h else "0" for h in held], changed="1", kind="loc",
                           part=["added_2021_on" if lt else "through_2020" for lt in later], year="2015",
                           positions="1:150"))
    for r in S.ALL_ROUTES:
        df[r], df[f"{r}_how"] = "G1", ""
        df[f"{r}_place"], df[f"{r}_ncbi"] = ["on", "far", "on", "on", "on"], "right"
    genes = S.Genes({"G1": ("1", 100, 200)})
    monkeypatch.setattr(S, "Genes", lambda: genes)
    t = S.summaries(df)
    r = t["rates"]
    a = r[(r.route == "idtrack_date") & (r.subset == "all")].set_index("scope")
    assert a.loc["open", ["units", "judged_units", "seen_left_out", "right_on"]].tolist() == [2, 2, 0, 1]
    assert a.loc["sealed", ["units", "judged_units", "seen_left_out", "right_on"]].tolist() == [2, 2, 1, 2]
    assert a.loc["both", ["units", "judged_units", "seen_left_out", "right_on"]].tolist() == [4, 4, 1, 3]
    assert set(r[r.route == "idtrack_date"].scope) == {"open", "sealed", "both"}
    assert {"every_unit", "added_2021_on"} < set(r[r.route == "committee"].scope)
    assert set(t["paired"].scope) == set(t["years"].scope) == set(t["chance"].scope) == {"open", "sealed", "both"}
    S.write_summaries(t, str(tmp_path))
    for name in ("rates", "paired", "years", "chance", "papers"):
        pub = pd.read_csv(tmp_path / f"{name}.tsv", sep="\t", dtype=str)
        twin = pd.read_csv(tmp_path / f"{name}_sealed.tsv", sep="\t", dtype=str)
        idt = S.sealed_rows(pub)
        assert set(pub[idt].scope) == {"open"}, name
        assert set(twin.scope) == {"sealed", "both"}, name
    assert set(pd.read_csv(tmp_path / "rates.tsv", sep="\t").query("route == 'committee'").scope) == {
        "every_unit", "added_2021_on", "open", "sealed", "both"}


def _halves_frame():
    """Units of five papers: two open, one sealed, one open paper of the later part (held out) and one seen paper."""
    import pandas as pd

    opens = [str(i) for i in range(1000, 1400) if FO.fold(str(i)) == "open"][:3]
    seals = [str(i) for i in range(1000, 1400) if FO.fold(str(i)) == "sealed"][:1]
    seen = sorted(FO.seen("uc_gwas"))[0]
    pm = opens[:2] + seals + [opens[2], seen]
    later = [False, False, False, True, False]
    held = [FO.fold(p) == "sealed" or lt for p, lt in zip(pm, later)]
    df = pd.DataFrame(dict(pmid=pm, held_out=["1" if h else "0" for h in held], changed="1",
                           kind=["clone", "clone", "clone", "loc", "clone"],
                           part=["added_2021_on" if lt else "through_2020" for lt in later], year="2015",
                           positions="1:150"))
    for r in S.ALL_ROUTES:
        df[r], df[f"{r}_how"] = "G1", "committee"
        df[f"{r}_place"], df[f"{r}_ncbi"] = ["on", "none", "on", "on", "on"], "right"
    return df


def test_the_composed_routes_lie_in_the_twins_with_their_scopes_and_tallies(tmp_path, monkeypatch):
    """A route the authors composed (sources tried in turn) is sealed as IDTrack's is: no published summary holds its
    rows of the sealed half or both, nor a scope over every unit, nor its tally of the steps over both halves."""
    import pandas as pd

    genes = S.Genes({"G1": ("1", 100, 200)})
    monkeypatch.setattr(S, "Genes", lambda: genes)
    sealed = {r for r in S.ALL_ROUTES if S.sealed(r)}
    assert {"composite", "composite_alive", "ncbi_today", "loc_ncbi"} | set(S.IDTRACK) == sealed
    S.write_summaries(S.summaries(_halves_frame()), str(tmp_path))
    for name in ("rates", "paired", "years", "chance", "papers", "tiers"):
        pub = pd.read_csv(tmp_path / f"{name}.tsv", sep="\t", dtype=str)
        twin = pd.read_csv(tmp_path / f"{name}_sealed.tsv", sep="\t", dtype=str)
        cols = [c for c in ("route", "a", "b") if c in pub.columns]
        held = pub[pub[cols].isin(sealed).any(axis=1)]
        assert set(held.scope) == {"open"}, name
        assert {"sealed", "both"} <= set(twin.scope), name
    tiers = pd.read_csv(tmp_path / "tiers.tsv", sep="\t", dtype=str)
    assert set(tiers[tiers.route == "composite"].scope) == {"open"}
    assert set(tiers[tiers.route == "release_aware"].scope) == {"every_unit", "open", "sealed", "both"}
    rates = pd.read_csv(tmp_path / "rates.tsv", sep="\t", dtype=str)
    assert not len(rates[rates.route.isin(sealed) & rates.scope.isin(S.OWN_SCOPES)])
    control = pd.DataFrame([dict(route=r, fold=h) for r in ("symbol_exact", "id_then_committee", "idtrack_id")
                            for h in ("open", "sealed", "both")])
    from idtrack_reproducibility.experiments import sealed_twin as SV
    from idtrack_reproducibility.experiments.uc_gwas import control as CT
    pub, _ = SV.split(control, control.route.map(CT.sealed).astype(bool), half="fold", organism="homo_sapiens")
    assert sorted(pub.query("fold != 'open'").route.unique()) == ["symbol_exact"]


def test_years_and_papers_carry_their_judged_papers_and_papers_counts_each_subset(monkeypatch):
    """Each year's row carries its papers (the judged units) and the papers left out as seen; the papers table counts,
    per subset, the papers read whole within 1 Mb and those whose every unit a route answers."""
    genes = S.Genes({"G1": ("1", 100, 200)})
    monkeypatch.setattr(S, "Genes", lambda: genes)
    t = S.summaries(_halves_frame())
    y = t["years"].set_index(["scope", "route", "truth"])
    assert y.loc[("sealed", "committee", "right_1mb"), ["papers", "seen_left_out"]].tolist() == [2, 1]
    assert y.loc[("open", "committee", "right_1mb"), ["papers", "seen_left_out"]].tolist() == [2, 0]
    p = t["papers"].set_index(["scope", "subset", "route"])
    assert {"all", "changed", "changed_kind_clone", "changed_kind_loc"} <= set(t["papers"].subset)
    assert p.loc[("open", "all", "committee"), ["papers", "every_unit_within_1mb", "every_unit_answered"]].tolist() \
        == [2, 1, 1]
    assert p.loc[("sealed", "changed_kind_clone", "committee"), ["papers", "every_unit_answered", "seen_left_out"]
                 ].tolist() == [1, 1, 1]
    assert "scores/{label}/papers.tsv" in ST.PUBLISH and "scores/{label}/tiers_sealed.tsv" in ST.SEALED



def test_the_summary_says_no_cost_of_the_readings(tmp_path, monkeypatch):
    """`summary.txt` is published: it is written from the scores without the answers' record, and says nothing of what
    the readings cost (the record keeps the times)."""
    import gzip

    import pandas as pd

    from idtrack_reproducibility.experiments.uc_gwas import paths as P
    from idtrack_reproducibility.experiments.uc_gwas import report as RE

    def at(*parts):
        p = tmp_path.joinpath(*[str(x) for x in parts])
        p.parent.mkdir(parents=True, exist_ok=True)
        return str(p)
    monkeypatch.setattr(P, "scores", lambda v, *parts: at("scores", v, *parts))
    monkeypatch.setattr(P, "answers", lambda v, *parts: at("answers", v, *parts))
    monkeypatch.setattr(P, "tables", lambda *parts: at("tables", *parts))
    monkeypatch.setattr(P, "truth", lambda *parts: at("truth", *parts))
    rate = dict(units=3, papers=2, right_1mb_share=0.5, right_1mb_lo=0.4, right_1mb_hi=0.6, right_nearest_share=0.5,
                right_nearest_lo=0.4, right_nearest_hi=0.6, right_on_share=0.5, far=1, tie=0, none=0, ncbi_right=1,
                ncbi_wrong=0, ncbi_judged=1, ncbi_independent=True)
    pd.DataFrame([dict(scope="open", subset=s, route=r, **rate) for s in ("changed", "all") for r in RE.PANEL]).to_csv(
        P.scores("v9", "rates.tsv"), sep="\t", index=False)
    pd.DataFrame(columns=["scope", "subset", "a", "b"]).to_csv(P.scores("v9", "paired.tsv"), sep="\t", index=False)
    for f in ("chance.tsv", "papers.tsv", "tiers.tsv"):
        pd.DataFrame([dict(scope="open", n=1)]).to_csv(P.scores("v9", f), sep="\t", index=False)
    pd.DataFrame([dict(scope="open", truth="right_1mb", year=2010, route="exact", share=0.5)]).to_csv(
        P.scores("v9", "years.tsv"), sep="\t", index=False)
    with gzip.open(P.answers("v9", "self_dating.tsv.gz"), "wt") as fh:
        fh.write("pmid\trelease_read\trelease_at_date\tband\n1\t60\t59\t59|60\n")
    with gzip.open(P.tables("papers.tsv.gz"), "wt") as fh:
        fh.write("pmid\tfold\tpart\n1\topen\tthrough_2020\n")
    with open(P.truth("SOURCES.tsv"), "w") as fh:
        fh.write("path\twhat\tbytes\ngtf/60\tgenes\t1000\n")
    RE.main(["--version", "v9"])
    text = open(P.scores("v9", "summary.txt")).read()
    assert "== self-dating of the open papers: 1 papers, 1 dated" in text
    assert "cost" not in text and "seconds" not in text


def test_a_shares_interval_resamples_the_papers_with_all_their_units():
    """Units clustered in papers (each paper all right or all wrong) give an interval from the bootstrap over papers
    wider than Wilson's over the units, which takes each unit as drawn alone; the same seed gives the same interval."""
    import pandas as pd

    from idtrack_reproducibility.harness.harness_lib import wilson

    pm = [str(p) for p in range(20) for _ in range(10)]  # 20 papers of 10 units each
    df = pd.DataFrame(dict(pmid=pm, changed="1", kind="clone"))
    df["composite_place"] = ["on" if int(p) % 2 else "far" for p in pm]
    df["composite_ncbi"] = ["right" if int(p) % 2 else "wrong" for p in pm]
    row = S.rate_rows(df, "composite", "open")[0]
    assert (row["right_on"], row["units"], row["papers"]) == (100, 200, 20) and row["right_on_share"] == 0.5
    lo, hi = wilson(100, 200)
    assert row["right_on_lo"] < lo and row["right_on_hi"] > hi
    assert row["ncbi_right_lo"] < lo and row["ncbi_right_hi"] > hi
    again = S.rate_rows(df, "composite", "open")[0]
    assert (again["right_on_lo"], again["right_on_hi"]) == (row["right_on_lo"], row["right_on_hi"])
    y = pd.DataFrame(S.years(df.assign(year="2015"), ["composite"]))
    assert y.loc[y.truth == "right_1mb", "lo"].iloc[0] < lo


def test_a_record_is_opened_by_no_step_and_a_source_a_step_reads_ends_the_fetch_on_any_failure():
    """No module of any experiment names a file declared a record; every other source that gives no file, whatever its
    class (a 404 included), ends the fetch non-zero, while a record's failure is reported and does not."""
    import os

    from idtrack_reproducibility.experiments import spine as SP
    from idtrack_reproducibility.experiments.uc_gwas import fetch as F
    root = os.path.join(SP.SRC, SP.PACKAGE, "experiments")
    names = [n for n, _, _ in F.SOURCES] + [n for n, _ in F.IMPORTED]
    assert F.RECORDS <= set(names)
    for d, dirs, files in os.walk(root):
        dirs[:] = [x for x in dirs if x != "__pycache__"]
        for f in files:
            p = os.path.join(d, f)
            if f.endswith((".py", ".R")) and os.path.relpath(p, root) not in ("uc_gwas/fetch.py", "uc_gwas/steps.py"):
                text = open(p).read()
                assert not [n for n in F.RECORDS if n in text], p
    for status in ("404", "503", "403", "error:TimeoutError"):
        msg = F._outcome({n: dict(status=status) for n in names})
        assert all(f"'{n}: {status}'" in msg for n in names if n not in F.RECORDS)
        assert not any(f"'{n}: " in msg for n in F.RECORDS)
    assert F._outcome({n: dict(status="503") for n in F.RECORDS}) == 0


def test_the_trend_is_the_slope_of_the_share_right_over_the_years_with_the_papers_resampled(tmp_path):
    """The slope of a route's share right over the year of publication is the least-squares line through the changed
    units, with the interval of a bootstrap over papers; a route right on every unit has no trend; a unit without a
    year is counted apart; the rows of IDTrack's routes held out lie in the twin alone."""
    import pandas as pd

    from idtrack_reproducibility.experiments.uc_gwas import trend as TR

    opens = [str(i) for i in range(1000, 1400) if FO.fold(str(i)) == "open"][:11]
    seals = [str(i) for i in range(1000, 1400) if FO.fold(str(i)) == "sealed"][:2]
    years = [str(2005 + k) for k in range(10)] + [""] + ["2010", "2012"]
    pm = [p for p in opens + seals for _ in range(4)]  # four units per paper
    yr = [y for y in years for _ in range(4)]
    df = pd.DataFrame(dict(pmid=pm, year=yr, changed="1", kind="clone", positions="1:150",
                           held_out=["1" if FO.fold(p) == "sealed" else "0" for p in pm]))
    for r in S.ALL_ROUTES:
        df[f"{r}_place"], df[f"{r}_ncbi"] = "on", "right"
    df["committee_place"] = ["on" if y and int(y) >= 2010 else "far" for y in yr]
    t = TR.trend(df).set_index(["scope", "route", "truth"])
    c = t.loc[("open", "committee", "right_1mb")]
    x = np.arange(10)
    want = float(np.polyfit(x, (x >= 5).astype(float), 1)[0])
    assert round(c["slope"], 6) == round(want, 6) and 0 <= c["slope_low"] < c["slope"] < c["slope_high"]
    assert (c["units"], c["right"], c["papers"], c["judged_units"], c["no_year"]) == (40, 20, 10, 10, 4)
    assert (c["first_year"], c["last_year"], c["years"], c["resamples"]) == (2005, 2014, 10, S.N_BOOT)
    again = TR.trend(df).set_index(["scope", "route", "truth"]).loc[("open", "committee", "right_1mb")]
    assert (again["slope_low"], again["slope_high"]) == (c["slope_low"], c["slope_high"])
    i = t.loc[("open", "idtrack_date", "right_1mb")]
    assert (i["slope"], i["slope_low"], i["slope_high"]) == (0, 0, 0)
    sealed = t.loc[("sealed", "committee", "right_1mb")]  # two papers: a resample that draws one twice has no slope
    assert sealed["slope"] == 0 and 0 < sealed["resamples"] < S.N_BOOT
    assert set(t.index.get_level_values(0)) == {"open", "sealed", "both"}
    TR.write(t.reset_index(), str(tmp_path / "trend.tsv"))
    pub = pd.read_csv(tmp_path / "trend.tsv", sep="\t", dtype=str)
    twin = pd.read_csv(tmp_path / "trend_sealed.tsv", sep="\t", dtype=str)
    assert set(pub[S.sealed_rows(pub)].scope) == {"open"} and set(twin.scope) == {"sealed", "both"}
    assert "scores/{label}/trend.tsv" in ST.PUBLISH and "scores/{label}/trend_sealed.tsv" in ST.SEALED
