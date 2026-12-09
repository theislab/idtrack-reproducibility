"""The uc_models experiment's pieces on small invented cases (no data needed)."""
import csv
import gzip
import os

import numpy as np
import pandas as pd
import scipy.sparse as sp

from idtrack_reproducibility.experiments.uc_models import classify as CL
from idtrack_reproducibility.experiments.uc_models import deposits as DE
from idtrack_reproducibility.experiments.uc_models import fetch as FE
from idtrack_reproducibility.experiments.uc_models import geneformer as GF
from idtrack_reproducibility.experiments.uc_models import layout as LY
from idtrack_reproducibility.experiments.uc_models import names as N
from idtrack_reproducibility.experiments.uc_models import routes as RT
from idtrack_reproducibility.experiments.uc_models import score as SC
from idtrack_reproducibility.experiments.uc_models import sources as S
from idtrack_reproducibility.experiments.uc_models import store as ST


def test_fold_is_the_salted_hash():
    import hashlib
    for u in ("GSE90546", "pbmc3k", "Immune_All_Low", "naive_t"):
        h = int(hashlib.sha256(("idtrack-fold-2026-11-30:" + u).encode()).hexdigest()[:8], 16)
        assert LY.fold_of(u) == ("sealed" if h % 2 else "open")


def test_store_path_keeps_the_query_apart():
    a = ST.store_path("https://example.org/a/b.json?q=1")
    b = ST.store_path("https://example.org/a/b.json?q=2")
    assert a != b and a.startswith("example.org/a/b.json/")
    assert ST.store_path("https://example.org/x/") == "example.org/x/_listing.html"


def test_store_records_and_never_overwrites(tmp_path):
    s = ST.Store(str(tmp_path))
    src = tmp_path / "local.txt"
    src.write_text("abc")
    p = s.add_local(str(src), "h/f.txt", "https://h/f.txt", "imported")
    assert open(p).read() == "abc" and s.has("h/f.txt")
    src.write_text("changed")
    assert open(s.add_local(str(src), "h/f.txt", "https://h/f.txt", "imported")).read() == "abc"
    assert s.verify() == []


def test_split_gene():
    assert DE.split_gene("ENSG00000000003_TSPAN6") == ("TSPAN6", "ENSG00000000003")
    assert DE.split_gene("TSPAN6|ENSG00000000003.4") == ("TSPAN6", "ENSG00000000003")
    assert DE.split_gene("CD3E") == ("CD3E", "")
    assert DE.split_gene("ENSG00000000003") == ("", "ENSG00000000003")


def test_updater_keeps_approved_and_follows_one_previous(tmp_path):
    t = tmp_path / "experiments" / "authority_record" / "tables"
    t.mkdir(parents=True)
    rows = ["symbol\tcommittee_id\tstrength\tvalid_from\tvalid_to\tends_by\tstatus_today\tsymbol_today\tensembl_today",
            "AARS1\tHGNC:20\tcurrent_since\t\t\t\tapproved\tAARS1\tE1",
            "AARS\tHGNC:20\tprevious_undated\t\t\t\tapproved\tAARS1\tE1",
            "MCM2\tHGNC:6944\tcurrent_since\t\t\t\tapproved\tMCM2\tE2",
            "MCM2\tHGNC:6950\tprevious_undated\t\t\t\tapproved\tMCM7\tE3",
            "TWO\tHGNC:1\tprevious_undated\t\t\t\tapproved\tA\tE4",
            "TWO\tHGNC:2\tprevious_undated\t\t\t\tapproved\tB\tE5"]
    with gzip.open(t / "symbol_periods_homo_sapiens.tsv.gz", "wt") as fh:
        fh.write("\n".join(rows) + "\n")
    u = N.Updater(LY.Layout(experiments=str(tmp_path / "experiments"), truth=str(tmp_path)), "homo_sapiens")
    assert u("AARS") == "AARS1" and u("AARS1") == "AARS1"
    assert u("MCM2") == "MCM2"  # approved today: never sent to the gene whose previous symbol it also is
    assert u("TWO") == "" and u("RP11-1A1.1") == ""


def test_clone_names():
    assert RT.is_clone("RP11-54O7.3") and RT.is_clone("AC092580.4") and not RT.is_clone("CCL5")


def test_route_matrix_keeps_each_cell_at_ten_thousand():
    X = sp.csr_matrix(np.array([[1, 2, 3, 4], [0, 5, 5, 0]], dtype=float))
    total = np.asarray(X.sum(axis=1)).ravel()
    M, feats, summed = CL.route_matrix(X, total, ["A", "B", "", "B"])
    assert feats == ["A", "B", CL.REST] and summed == 1
    np.testing.assert_allclose(np.expm1(M).sum(axis=1), 1e4, rtol=1e-5)
    np.testing.assert_allclose(np.expm1(M[0]), np.array([1, 6, 3]) / 10 * 1e4, rtol=1e-5)


def test_rank_value_encoding():
    X = sp.csr_matrix(np.array([[10, 0, 5], [1, 1, 0]], dtype=float))
    total = np.asarray(X.sum(axis=1)).ravel()
    ranked, _ = GF.encode(X, total, ["T1", "T2", "T3"], {"T1": 10.0, "T2": 1.0, "T3": 1.0})
    assert list(ranked[0]) == ["T3", "T1"]  # 5/1 before 10/10
    assert list(ranked[1]) == ["T2", "T1"]


def test_choose_wants_metadata_and_a_matrix():
    files = [dict(name="GSE1_counts.txt.gz", kind="table", bytes=5_000_000, where="series", url="u1"),
             dict(name="GSE1_metadata.txt.gz", kind="table", bytes=10_000, where="series", url="u2")]
    (kind, mats, meta), why = FE.choose(files)
    assert kind == "dense" and [f["url"] for f in mats] == ["u1"] and [f["url"] for f in meta] == ["u2"]
    assert FE.choose(files[:1])[0] is None


def test_label_column_reads_types_not_samples():
    df = pd.DataFrame({"orig.ident": ["s1", "s2"] * 5, "cell_type": ["T", "B", "NK", "T", "B"] * 2})
    assert FE.label_column(df)[0] == "cell_type"
    assert FE.label_column(df[["orig.ident"]])[0] is None


def test_geo_candidates_follow_the_rule(tmp_path):
    import json
    p = tmp_path / "u.jsonl"
    rows = [dict(accession="GSE1", organisms=["Homo sapiens"], year=2018, title="Single-cell PBMC atlas",
                 gdstype="Expression profiling by high throughput sequencing"),
            dict(accession="GSE2", organisms=["Homo sapiens", "Mus musculus"], year=2018, title="PBMC",
                 gdstype="Expression profiling by high throughput sequencing"),
            dict(accession="GSE3", organisms=["Homo sapiens"], year=2018, title="Liver hepatocytes",
                 gdstype="Expression profiling by high throughput sequencing")]
    p.write_text("\n".join(json.dumps(r) for r in rows) + "\n")
    assert S.geo_candidates(str(p)) == {2018: ["GSE1"]}


def test_wilson():
    lo, hi = SC.wilson(50, 100)
    assert 0.40 < lo < 0.41 and 0.59 < hi < 0.60


def test_organism_of_model():
    from idtrack_reproducibility.experiments.uc_models import models as MO
    assert MO.organism_of("Adult_Mouse_Gut") == "mus_musculus"
    assert MO.organism_of("Immune_All_Low") == "homo_sapiens"
    assert MO.organism_of("Adult_Pig_Hippocampus") == "sus_scrofa"


def test_the_fixed_tables_cover_the_default_model():
    here = os.path.dirname(CL.__file__)
    lin = pd.read_csv(os.path.join(here, "lineages.tsv"), sep="\t")
    pops = pd.read_csv(os.path.join(here, "populations.tsv"), sep="\t")
    labels = set(lin.label)
    assert len(labels) == 98
    for acc in pops.accepted_labels:
        assert set(acc.split(";")) <= labels


def test_every_authors_label_is_a_row_of_the_fixed_table(monkeypatch):
    import pytest
    made = {"populations.tsv": [],
            "authors.tsv": [dict(unit="GSE1", label="T cells", lineages="T_CD4;T_CD8;T_other"),
                            dict(unit="GSE1", label="Others", lineages=""),
                            dict(unit="GSE2", label="Hepatocyte", lineages="")]}
    monkeypatch.setattr(SC, "table", lambda name: made[name])
    # a label with lineages is scored against them; a label with none, and a cell with no label, are not scored
    assert SC.truths("GSE1", ["T cells", "Others", ""]) == (None, ["T_CD4;T_CD8;T_other", "", ""])
    assert SC.truths("pbmc", ["", ""]) == (None, ["", ""])  # a library without labels
    # a label the table lacks stops the scoring, even where another deposit lists it
    with pytest.raises(ValueError, match="Hepatocyte"):
        SC.truths("GSE1", ["T cells", "Hepatocyte"])


def test_the_authors_table_reads_each_label_once_as_the_models_immune_lineages():
    here = os.path.dirname(CL.__file__)
    lin = pd.read_csv(os.path.join(here, "lineages.tsv"), sep="\t")
    au = pd.read_csv(os.path.join(here, "authors.tsv"), sep="\t", dtype=str, keep_default_na=False)
    assert list(au.columns) == ["unit", "label", "lineages"]
    assert not au.duplicated(["unit", "label"]).any()
    immune = set(lin.lineage) - {"non_immune"}
    for x in au.lineages[au.lineages != ""]:
        assert set(x.split(";")) <= immune, x


def test_the_fixed_files_are_those_the_document_states():
    import hashlib
    import re
    here = os.path.dirname(CL.__file__)
    doc = open(os.path.join(os.path.dirname(__file__), "..", "docs", "experiments", "uc_models.md"),
               encoding="utf-8").read()
    fixed = re.findall(r"^\| `([a-z_]+\.tsv)` \| `([0-9a-f]{64})` \|$", doc.split("## Fixed files", 1)[1], re.M)
    assert [f for f, _ in fixed] == ["populations.tsv", "lineages.tsv", "authors.tsv"]
    for name, digest in fixed:
        assert hashlib.sha256(open(os.path.join(here, name), "rb").read()).hexdigest() == digest, name


def test_dense_tables_are_read_in_blocks_and_joined_by_gene(tmp_path):
    a = tmp_path / "a.txt.gz"
    with gzip.open(a, "wt") as fh:  # R's write.table: the header without the row names' field, text in quotes
        fh.write('"c1" "c2"\n"G1" 1 0\n"G2" 0 3\n')
    b = tmp_path / "b.csv"
    b.write_text('"",c3\nG2,5\nG3,7\n')
    X, genes, cells, sizes = DE.read_dense([str(a), str(b)])
    assert cells == ["c1", "c2", "c3"] and sizes == [2, 1]
    assert [g for g, _ in genes] == ["G1", "G2", "G3"]
    np.testing.assert_array_equal(X.toarray(), [[1, 0, 0], [0, 3, 0], [0, 5, 7]])


def test_reach_pooled_over_models_with_paired_differences(tmp_path):
    from idtrack_reproducibility.experiments.uc_models import portal as PO

    L = LY.Layout(experiments=str(tmp_path), truth=str(tmp_path))
    routes = PO.ROUTES + [f"{a}:{b}" for a, b in PO.ID_ROUTES]
    models, feats = [], []
    for m, absent in (("M1", 4), ("M2", 6), ("S", 5)):
        row = dict(model=m, organism="homo_sapiens", fold="sealed" if m == "S" else "open", absent=absent)
        for r in routes:
            row[f"reached_{r}"] = {"release_latest": absent - 1, "idtrack_inferred:given": absent}.get(r, 0)
        models.append(row)
        for i in range(absent):
            f = dict(model=m, fold=row["fold"], feature=f"{m}f{i}")
            for r in routes:
                f[r] = ""
            f["idtrack_inferred:given"] = f"N{i}"
            f["release_latest"] = "" if i == 0 else ("OTHER" if i == 1 else f"N{i}")
            feats.append(f)
    PO._write(L.derived("tables", "v", "portal_models.tsv"), models)
    PO._write(L.derived("tables", "v", "portal_features.tsv.gz"), feats)
    PO.pooled(L, "v", boot=200)
    with open(L.derived("tables", "v", "portal_pooled.tsv")) as fh:
        published = list(csv.DictReader(fh, delimiter="\t"))
    with open(L.derived("tables", "v", "portal_pooled_sealed.tsv")) as fh:
        twin = list(csv.DictReader(fh, delimiter="\t"))
    assert {r["fold"] for r in published if r["route"].startswith("idtrack")} == {"open"}
    assert {r["fold"] for r in published if r["route"] == "two_line"} == {"open"}  # composed: sealed as IDTrack's
    assert {r["fold"] for r in published if r["route"] == "release_latest"} == {"open", "sealed", "both"}
    assert {r["fold"] for r in twin} == {"sealed", "both"}
    pooled = {(r["route"], r["fold"]): r for r in published + twin}
    p = pooled[("idtrack_inferred:given", "open")]
    assert (p["models"], p["absent"], p["reached"], p["share"]) == ("2", "10", "10", "1.0")  # the sealed model apart
    assert (p["judged_units"], p["seen_left_out"]) == ("2", "0")
    assert pooled[("release_latest", "open")]["share"] == "0.8"
    assert [pooled[("idtrack_inferred:given", h)]["absent"] for h in ("sealed", "both")] == ["5", "15"]
    with open(L.derived("tables", "v", "portal_paired.tsv")) as fh:
        paired = [r for r in csv.DictReader(fh, delimiter="\t")
                  if r["idtrack"] == "idtrack_inferred:given" and r["route"] == "release_latest"]
    assert [r["fold"] for r in paired] == ["open"]
    paired = paired[0]
    assert float(paired["difference"]) == 0.2 and paired["models_ahead"] == "2"
    assert (paired["both_same_name"], paired["both_other_name"], paired["only_idtrack"], paired["only_route"]) == \
        ("6", "2", "2", "0")


def test_a_held_out_models_row_keeps_the_routes_without_idtrack_and_its_twin_holds_it_whole(tmp_path):
    from idtrack_reproducibility.experiments.uc_models import portal as PO

    path = str(tmp_path / "portal_models.tsv")
    rows = [dict(model=m, organism="homo_sapiens", fold=f, absent=3, reached_updater=1,
                 **{"reached_idtrack_inferred:given": 2}) for m, f in (("A", "open"), ("B", "sealed"))]
    PO.write_halves(path, rows, lambda r: True, blank=lambda c: c.startswith("reached_") and "idtrack" in c)
    pub = list(csv.DictReader(open(path), delimiter="\t"))
    assert [(r["model"], r["reached_updater"], r["reached_idtrack_inferred:given"]) for r in pub] == [
        ("A", "1", "2"), ("B", "1", "")]
    twin = list(csv.DictReader(open(str(tmp_path / "portal_models_sealed.tsv")), delimiter="\t"))
    assert [(r["model"], r["reached_idtrack_inferred:given"]) for r in twin] == [("B", "2")]
    assert [r["reached_idtrack_inferred:given"] for r in PO.read_halves(path, "model")] == ["2", "2"]


def test_the_classifier_is_pooled_for_three_halves_without_the_seen_deposits():
    from idtrack_reproducibility.experiments import fold as FO

    opens = [f"GSE{i}" for i in range(100, 400) if FO.fold(f"GSE{i}") == "open"][:2]
    seals = [f"GSE{i}" for i in range(100, 400) if FO.fold(f"GSE{i}") == "sealed"][:2]
    seen = sorted(FO.seen("uc_models"))[0]
    per = []
    for k, u in enumerate(opens + seals + [seen]):
        for route, share in (("exact", 0.5), ("idtrack_inferred:given", 0.5 + 0.1 * (k + 1)), ("release_dated", 0.5)):
            per.append(dict(unit=u, fold=FO.fold(u), reading="cell", level="lineage", route=route, share_right=share,
                            reference="release_dated", gained=1, harmed=0, scored=10, right=round(share * 10)))
    out = {}
    for half, part, left in FO.halves(per, "uc_models", lambda x: x["unit"], lambda x: x["fold"]):
        for r in SC.pool(pd.DataFrame(part), 50):
            out[(r["route"], half)] = dict(r, seen_left_out=left)
    i = [out[("idtrack_inferred:given", h)] for h in ("open", "sealed", "both")]
    assert [x["judged_units"] for x in i] == [2, 2, 4] and [x["seen_left_out"] for x in i] == [0, 1, 1]
    assert [x["minus_exact"] for x in i] == [0.15, 0.35, 0.25]


def test_the_pooled_classifier_states_the_cells_labelled_right_with_an_interval_over_deposits():
    """Each pooled row counts the cells its route labels right over the cells scored (`right`, `scored`) and gives
    that share with the percentile interval of the bootstrap that resamples the deposits with all their cells: deposits
    of many cells, each all right or all wrong, give an interval wider than Wilson's over the cells; the same seed
    gives the same interval, and a half of one deposit has its share with no width."""
    deposits = [f"GSE{i}" for i in range(20)]
    per = [dict(unit=u, reading="cell", level="lineage", route=route, share_right=s, right=round(s * 100),
                scored=100, reference="exact", gained=0, harmed=0)
           for k, u in enumerate(deposits) for route, s in (("exact", 0.5), ("updater", float(k % 2)))]
    row = next(r for r in SC.pool(pd.DataFrame(per), 200) if r["route"] == "updater")
    assert (row["right"], row["scored"], row["share_right"], row["judged_units"]) == (1000, 2000, 0.5, 20)
    lo, hi = SC.wilson(1000, 2000)
    assert row["share_right_low"] < lo and row["share_right_high"] > hi
    again = next(r for r in SC.pool(pd.DataFrame(per), 200) if r["route"] == "updater")
    assert (again["share_right_low"], again["share_right_high"]) == (row["share_right_low"], row["share_right_high"])
    one = next(r for r in SC.pool(pd.DataFrame(per[:2]), 200) if r["route"] == "updater")
    assert (one["right"], one["share_right"], one["share_right_low"], one["share_right_high"]) == (0, 0.0, 0.0, 0.0)

def test_the_list_steps_declare_every_file_of_every_list_they_write():
    """A step's outputs are the files it writes: each list step declares the three files `routes.write_list` writes
    for every list of its kinds (and scGPT's id table beside its list), not one list's file as a marker."""
    import fnmatch

    from idtrack_reproducibility.experiments.uc_models import steps as US

    kinds = {"portal_lists": ("portal",), "perturb_lists": ("perturb",), "deposits_lists": ("classify", "tokens")}
    for name, prefixes in kinds.items():
        step = next(s for s in US.STEPS if s.name == name)
        for prefix in prefixes:
            for ext in RT.LIST_FILES:
                path = f"derived/lists/{prefix}__a_list{ext}"
                assert any(fnmatch.fnmatch(path, w) for w in step.writes), (name, path)
    step = next(s for s in US.STEPS if s.name == "perturb_lists")
    assert "derived/lists/perturb__adamson__scgpt.idtable.tsv.gz" in step.writes


def test_the_fetch_steps_that_look_in_the_vocabularies_store_declare_it_as_read():
    """The registry's and the vendor's fetches skip an address the vocabularies store holds (`held_by_vocab`) and read
    the registry there: each declares that store among its `reads`, so that whatever runs the step (the spine, a
    scratch root of `misses`) gives it the store's files."""
    from idtrack_reproducibility.experiments.uc_models import steps as US

    for name in ("fetch_models", "fetch_tenx"):
        step = next(s for s in US.STEPS if s.name == name)
        for lid, fname in S.VOCAB_HELD.values():
            path = f"experiments/vocabularies/raw/{lid}/{fname}"
            assert any(path.startswith(r.rstrip("/") + "/") for r in step.reads), (name, path)


def test_a_routes_pooled_interval_does_not_move_with_another_routes_rows():
    """Each route's bootstrap interval is drawn from a stream of its own: a route that uses no answer of IDTrack is
    published on the held-out half, so its interval may not move when IDTrack's routes cover fewer deposits (as where
    their answers on the sealed half are empty)."""
    units = [f"GSE{i}" for i in range(6)]
    per = []
    for k, u in enumerate(units):
        for route, share in (("exact", 0.5), ("idtrack_inferred:given", 0.4 + 0.05 * k),
                             ("release_dated", 0.5 + 0.03 * (k % 3))):
            per.append(dict(unit=u, fold="open", reading="cell", level="lineage", route=route, share_right=share,
                            reference="release_dated", gained=1, harmed=0, scored=10, right=round(share * 10)))
    fewer = [r for r in per if not (r["route"].startswith("idtrack") and r["unit"] in units[:2])]
    a, b = ({r["route"]: r for r in SC.pool(pd.DataFrame(rows), 50)} for rows in (per, fewer))
    assert a["release_dated"]["minus_exact_ci"] == b["release_dated"]["minus_exact_ci"]
    ends = ("share_right_low", "share_right_high")
    assert [a["release_dated"][e] for e in ends] == [b["release_dated"][e] for e in ends]
    assert a["idtrack_inferred:given"]["deposits"] == 6 and b["idtrack_inferred:given"]["deposits"] == 4


def test_a_deposit_whose_names_feed_no_feature_is_scored_as_labelled_by_no_exact_matching(tmp_path):
    L = LY.Layout(experiments=str(tmp_path), truth=str(tmp_path))
    base = L.derived("labels", "v", "naive_t__Immune_All_Low")  # an open unit
    os.makedirs(os.path.dirname(base), exist_ok=True)
    # classify writes no column of a route that feeds nothing: here `exact` (the deposit's names are ids)
    pd.DataFrame({"cell": ["c1", "c2", "c3"], "label": ["", "", ""], "over_clustering": ["0", "0", "1"],
                  "release_dated": ["Tcm/Naive helper T cells"] * 2 + ["Classical monocytes"],
                  "release_dated|mv": ["Tcm/Naive helper T cells"] * 2 + ["Classical monocytes"]}).to_csv(
        base + ".tsv.gz", sep="\t", index=False, compression="gzip")
    pd.DataFrame({"route": ["release_dated"], "fed": [40], "columns_summed": [0],
                  "reference": ["release_dated"]}).to_csv(base + ".features.tsv", sep="\t", index=False)
    SC.score(L, "v", boot=20)
    got = {(r["reading"], r["level"], r["route"]): r
           for r in csv.DictReader(open(L.derived("tables", "v", "classify_routes.tsv")), delimiter="\t")}
    ex = got[("cell", "population", "exact")]
    assert (ex["fed"], ex["right"], ex["scored"]) == ("0", "0", "3")
    rd = got[("cell", "population", "release_dated")]
    assert (rd["right"], rd["gained"], rd["harmed"], rd["changed_vs_exact"]) == ("2", "2", "0", "3")
    assert got[("mv", "lineage", "release_dated")]["gained"] == "2"
    pooled = {(r["fold"], r["reading"], r["level"], r["route"]): r
              for r in csv.DictReader(open(L.derived("tables", "v", "classify_pooled.tsv")), delimiter="\t")}
    assert pooled[("open", "cell", "population", "release_dated")]["minus_exact"] == str(round(2 / 3, 5))


def test_the_steps_without_idtracks_answers_run_without_a_label(monkeypatch):
    import pytest
    from idtrack_reproducibility.experiments.uc_models import perturb as PT
    from idtrack_reproducibility.experiments.uc_models import portal as PO
    calls = []
    monkeypatch.setattr(PO, "prepare", lambda L: calls.append("portal prepare"))
    monkeypatch.setattr(PT, "prepare", lambda L: calls.append("perturb prepare"))
    monkeypatch.setattr(PT, "lists", lambda L: calls.append("perturb lists"))
    monkeypatch.setattr(PO.LY, "from_args", lambda a: None)
    monkeypatch.setattr(PT.LY, "from_args", lambda a: None)
    PO.main(["prepare"])
    PT.main(["prepare"])
    PT.main(["lists"])
    assert calls == ["portal prepare", "perturb prepare", "perturb lists"]
    for m in (PO, PT):
        with pytest.raises(SystemExit):
            m.main(["score"])


# --- the fine-tuning arms (arms.py, evaluation.py): no GPU and no model needed


def _gene(line, sym, ex, rd, truth="", expr="1"):
    from idtrack_reproducibility.experiments.uc_models import arms as AR
    return {"line": str(line), "gene_id": f"G{line}", "symbol": sym, "expression": expr, "truth": truth, "exact": ex,
            AR.READ_ROUTE: rd}


def test_arms_differ_only_where_idtrack_reads_one_token():
    from idtrack_reproducibility.experiments.uc_models import arms as AR
    genes = [_gene(0, "AARS", "", "AARS1", "AARS1"),  # padded by exact, read: restored
             _gene(1, "TP53", "TP53", "TP53", "TP53"),  # the same in both
             _gene(2, "NBPF10", "NBPF10", "NBPF8 NBPF9"),  # a tie: the tutorial's token stays
             _gene(3, "TIMM23", "TIMM23", ""),  # IDTrack reaches none: the tutorial's token stays
             _gene(4, "C2orf27A", "C2orf27A", "NBEAP2", "NBEAP2"),  # read as another token
             _gene(5, "XYZ", "", "", "", "3"),  # padded in both
             _gene(6, "AARS1", "AARS1", "AARS1", "AARS1")]  # two genes read as one token: both feed it
    conds = [{"condition": "AARS+ctrl", "targets": "AARS", "cells": "10"},
             {"condition": "TIMM23+ctrl", "targets": "TIMM23", "cells": "5"},
             {"condition": "ctrl", "targets": "", "cells": "50"}]
    rows = AR.build(genes, conds)
    assert [r["exact"] for r in rows] == ["", "TP53", "NBPF10", "TIMM23", "C2orf27A", "", "AARS1"]
    assert [r["read"] for r in rows] == ["AARS1", "TP53", "NBPF10", "TIMM23", "NBEAP2", "", "AARS1"]
    assert [r["read_from"] for r in rows] == ["idtrack", "idtrack", "tutorial", "tutorial", "idtrack", "tutorial",
                                              "idtrack"]
    assert [r["target"] for r in rows] == ["yes", "no", "no", "yes", "no", "no", "no"]
    inp = {r["arm"]: r for r in AR.inputs(rows)}
    assert (inp["exact"]["fed"], inp["exact"]["padded"], inp["read"]["fed"], inp["read"]["padded"]) == (5, 2, 6, 1)
    assert inp["exact"]["targets_padded"] == 1 and inp["exact"]["padded_targets"] == "AARS"
    assert inp["exact"]["perturbed_cells_target_padded"] == 10
    assert inp["read"]["targets_padded"] == 0 and inp["read"]["perturbed_cells_target_padded"] == 0
    assert inp["read"]["tokens_fed_by_two_or_more"] == 1 and inp["exact"]["tokens_fed_by_two_or_more"] == 0
    assert inp["read"]["differs_from_exact"] == 2 and inp["exact"]["differs_from_exact"] == 0
    assert inp["exact"]["expression_share_fed"] == round(5 / 9, 5)
    t = {r["target"]: r for r in AR.targets_table(rows)}
    assert (t["AARS"]["padded_exact"], t["AARS"]["padded_read"], t["TIMM23"]["padded_read"]) == ("yes", "no", "no")
    splits = [{"seed": "1", "set": "test", "target": "AARS"}, {"seed": "1", "set": "train", "target": "TIMM23"},
              {"seed": "2", "set": "test", "target": "TIMM23"}]
    sp_ = {r["seed"]: r for r in AR.splits_table(rows, splits)}
    assert sp_["1"]["test_conditions_target_padded_exact"] == 1 and sp_["2"]["test_conditions_target_padded_exact"] == 0


def _arms_row(line, gene, symbol, exact, read, read_from, target="no", cells=0):
    return dict(line=str(line), gene_id=gene, symbol=symbol, expression="1.0", truth=symbol, exact=exact, read=read,
                read_from=read_from, target=target, cells=str(cells))


def test_the_arms_of_two_labels_are_compared_row_by_row(data_root):
    import pytest

    from idtrack_reproducibility.experiments.uc_models import arms_compare as AC
    stored = [_arms_row(0, "G0", "AARS", "", "AARS1", "idtrack", "yes", 10),
              _arms_row(1, "G1", "TP53", "TP53", "TP53", "idtrack"),
              _arms_row(2, "G2", "C2orf27A", "C2orf27A", "NBEAP2", "idtrack"),
              _arms_row(3, "G3", "XYZ", "", "", "tutorial")]
    # equal: the stored runs stand
    differ, summary = AC.compare(stored, [dict(r) for r in stored])
    assert differ == [] and summary == dict(rows=4, differing=0, differing_target_or_cells=0, read_equal="yes")
    # the arm read differs on two rows: listed, with both tokens and where each came from
    now = [dict(r) for r in stored]
    now[0].update(read="", read_from="tutorial")  # a target IDTrack no longer reads: padded again
    now[3].update(read="XYZ1", read_from="idtrack")
    differ, summary = AC.compare(stored, now)
    assert [(r["symbol"], r["read_stored"], r["read"], r["read_from_stored"], r["read_from"]) for r in differ] == [
        ("AARS", "AARS1", "", "idtrack", "tutorial"), ("XYZ", "", "XYZ1", "tutorial", "idtrack")]
    assert summary == dict(rows=4, differing=2, differing_target_or_cells=1, read_equal="no")
    assert (differ[0]["target"], differ[0]["cells"]) == ("yes", "10")
    # the arm exact differs, or the rows are not the same genes in the same order: not the same experiment
    for broken in ([dict(r, exact="TP53X") if r["line"] == "1" else dict(r) for r in stored], list(reversed(stored)),
                   stored[:3]):
        with pytest.raises(AC.NotTheSameExperiment, match="not the same experiment"):
            AC.compare(stored, broken)
    # the command reads both labels' tables and writes the list and its summary beside the newer label's
    L = LY.Layout()
    for label, rows in (("0.1.3", stored), ("9.9.9", now)):
        _write_arms(L.derived("finetune", label, "arms.tsv"), rows)
    assert AC.run(L, "0.1.3", "9.9.9")["differing"] == 2
    with open(L.derived("finetune", "9.9.9", "arms_against_0.1.3.tsv")) as fh:
        listed = list(csv.DictReader(fh, delimiter="\t"))
    assert [r["gene_id"] for r in listed] == ["G0", "G3"] and list(listed[0]) == list(AC.COLUMNS)
    with open(L.derived("finetune", "9.9.9", "arms_against_0.1.3_summary.tsv")) as fh:
        (row,) = list(csv.DictReader(fh, delimiter="\t"))
    assert (row["stored"], row["label"], row["read_equal"]) == ("0.1.3", "9.9.9", "no")
    _write_arms(L.derived("finetune", "9.9.9", "arms.tsv"), [dict(r, exact="Z") for r in now])
    with pytest.raises(SystemExit, match="the arm exact differs on 4 rows"):
        AC.main(["--stored", "0.1.3", "--label", "9.9.9"])


def _stored_run(L, seed, stored="0.1.3"):
    """A stored run of the arm exact (`finetune train`'s files) and its record's rows (`stored_runs.tsv`)."""
    import hashlib
    import json

    from idtrack_reproducibility.experiments.uc_models import adopt as AD
    from idtrack_reproducibility.experiments.uc_models import finetune as FT
    d = FT.run_dir(L, stored, "exact", seed)
    os.makedirs(d, exist_ok=True)
    rows = []
    for f in AD.FILES:
        body = json.dumps(dict(arm="exact", seed=seed, label=stored)) if f == "done.json" else f"{f} {seed}"
        with open(os.path.join(d, f), "w") as fh:
            fh.write(body)
        rows.append(dict(label=stored, idtrack=stored, arm="exact", seed=str(seed), made="2026-12-01",
                         environment="exp_uc_models_gpu", gpu="NVIDIA A100 80GB PCIe", file=f,
                         bytes=str(len(body.encode())), sha256=hashlib.sha256(body.encode()).hexdigest()))
    return d, rows


def _inputs_row(L, stored="0.1.3"):
    """The record's row of the stored label's inputs of the arms (`arms.tsv`), from the file as it is."""
    import hashlib
    body = open(L.derived("finetune", stored, "arms.tsv"), "rb").read()
    return dict(label=stored, idtrack=stored, arm="", seed="", made="2026-12-01", environment="repro", gpu="",
                file="arms.tsv", bytes=str(len(body)), sha256=hashlib.sha256(body).hexdigest())


def test_a_stored_run_of_the_arm_exact_is_adopted_only_where_its_inputs_and_files_are_the_stored_ones(data_root):
    """`adopt` copies a stored run of the arm exact into the label's folder under the names `finetune train` writes,
    with its record; it refuses on a missing comparison, on an input row of the arm exact that differs, on a stored
    file that differs from its record, and on a file already there."""
    import json

    import pytest

    from idtrack_reproducibility.experiments.uc_models import adopt as AD
    from idtrack_reproducibility.experiments.uc_models import arms_compare as AC
    from idtrack_reproducibility.experiments.uc_models import finetune as FT
    from idtrack_reproducibility.experiments.uc_models import steps as ST
    L = LY.Layout()
    stored = [_arms_row(0, "G0", "AARS", "", "AARS1", "idtrack", "yes", 10), _arms_row(1, "G1", "TP53", "TP53", "TP53",
                                                                                        "tutorial")]
    for label in ("0.1.3", "9.9.9"):
        _write_arms(L.derived("finetune", label, "arms.tsv"), stored)
    src, rows = _stored_run(L, 2)
    record = {("0.1.3", "exact", 2): rows, ("0.1.3", "", None): [_inputs_row(L)]}
    # no comparison yet: refused
    with pytest.raises(AD.Refused, match="no comparison"):
        AD.adopt(L, "0.1.3", "9.9.9", 2, record)
    AC.run(L, "0.1.3", "9.9.9")
    stamp = os.path.join(L.base, ".stamps", "uc_models__finetune_arms_compare.json")
    with pytest.raises(AD.Refused, match="no stamp"):
        AD.adopt(L, "0.1.3", "9.9.9", 2, record)
    os.makedirs(os.path.dirname(stamp))
    with open(stamp, "w") as fh:
        json.dump(dict(stamp="s" * 64), fh)
    # an input row of the arm exact differs: refused, nothing written
    _write_arms(L.derived("finetune", "9.9.9", "arms.tsv"), [stored[0], dict(stored[1], exact="TP53X")])
    with pytest.raises(AD.Refused, match="not equal row by row"):
        AD.adopt(L, "0.1.3", "9.9.9", 2, record)
    _write_arms(L.derived("finetune", "9.9.9", "arms.tsv"), stored)
    # the stored label's inputs differ from their record, or the record lacks them: refused
    with pytest.raises(AD.Refused, match="no row of 0.1.3's inputs"):
        AD.adopt(L, "0.1.3", "9.9.9", 2, {("0.1.3", "exact", 2): rows})
    with pytest.raises(AD.Refused, match="arms.tsv is not the stored file"):
        AD.adopt(L, "0.1.3", "9.9.9", 2, {**record, ("0.1.3", "", None): [dict(_inputs_row(L), sha256="0" * 64)]})
    # a stored file differs from its record: refused
    with open(os.path.join(src, "test.npz"), "a") as fh:
        fh.write("x")
    with pytest.raises(AD.Refused, match="not the stored file"):
        AD.adopt(L, "0.1.3", "9.9.9", 2, record)
    with open(os.path.join(src, "test.npz"), "w") as fh:
        fh.write("test.npz 2")
    out = FT.run_dir(L, "9.9.9", "exact", 2)
    assert not os.path.exists(out) or os.listdir(out) == []
    rec = AD.adopt(L, "0.1.3", "9.9.9", 2, record)
    # the names `finetune train` writes, each equal to the stored file, and the record of what was taken
    assert sorted(os.listdir(out)) == sorted(AD.FILES + (AD.RECORD,))
    for f in AD.FILES:
        with open(os.path.join(out, f)) as a, open(os.path.join(src, f)) as b:
            assert a.read() == b.read() and not os.path.islink(os.path.join(out, f))
    assert (rec["stored_label"], rec["stored_idtrack"], rec["made"], rec["gpu"], rec["comparison"]["stamp"]) == (
        "0.1.3", "0.1.3", "2026-12-01", "NVIDIA A100 80GB PCIe", "s" * 64)
    assert rec["files"] == {r["file"]: r["sha256"] for r in rows} and rec["environment"] == "exp_uc_models_gpu"
    # nothing is written over
    with pytest.raises(AD.Refused, match="nothing is written over"):
        AD.adopt(L, "0.1.3", "9.9.9", 2, record)
    # the declared unit writes what the GPU step of the arm writes, and the record beside it
    train = [s for s in ST.STEPS if s.name == "finetune_read_2"][0]
    unit = [s for s in ST.STEPS if s.name == "finetune_exact_2"][0]
    assert unit.module == ".adopt" and not unit.gpus and "finetune_arms_compare" in unit.after
    assert [w.replace("read_s2", "exact_s2") for w in train.writes] == list(unit.writes[:2])
    assert set(AD.FILES) >= {os.path.basename(w) for w in train.writes}


def test_adopt_never_takes_into_or_removes_the_stored_runs(data_root):
    """With the label equal to the stored label, `adopt` refuses, forced or not, and the stored run's files stay as
    they were."""
    import pytest

    from idtrack_reproducibility.experiments.uc_models import adopt as AD
    L = LY.Layout()
    src, rows = _stored_run(L, 1)
    before = {f: open(os.path.join(src, f), "rb").read() for f in AD.FILES}
    with pytest.raises(SystemExit, match="refused: the label 0.1.3 is the stored runs' own"):
        AD.main(["--stored", "0.1.3", "--label", "0.1.3", "--seed", "1", "--force"])
    with pytest.raises(AD.Refused, match="the stored runs' own"):
        AD.adopt(L, "0.1.3", "0.1.3", 1, {("0.1.3", "exact", 1): rows})
    assert {f: open(os.path.join(src, f), "rb").read() for f in AD.FILES} == before


def test_the_record_of_the_stored_runs_names_every_file_of_the_arm_exact():
    from idtrack_reproducibility.experiments.uc_models import adopt as AD
    from idtrack_reproducibility.experiments.uc_models import steps as ST
    rec = AD.stored_record()
    assert sorted(rec) == [(ST.STORED_RUNS, "", None)] + [(ST.STORED_RUNS, "exact", k) for k in (1, 2, 3)]
    (inputs,) = rec.pop((ST.STORED_RUNS, "", None))  # the stored label's inputs of the arms, which adopt checks too
    assert inputs["file"] == "arms.tsv" and len(inputs["sha256"]) == 64 and int(inputs["bytes"]) > 0
    assert ST.STORED_FOLDER == f"experiments/uc_models/derived/finetune/{ST.STORED_RUNS}"
    for rows in rec.values():
        assert sorted(r["file"] for r in rows) == sorted(AD.FILES)
        assert all(len(r["sha256"]) == 64 and int(r["bytes"]) > 0 and r["gpu"] and r["environment"] for r in rows)


def _write_arms(path, rows):
    from idtrack_reproducibility.experiments.uc_models import arms as AR
    AR._write(path, rows)


def _cond(arm, seed, cond, value, padded_exact="yes", padded_read="no"):
    from idtrack_reproducibility.experiments.uc_models import evaluation as EV
    return dict(arm=arm, seed=seed, condition=cond, target=cond.split("+")[0], cells="1",
                padded_exact=padded_exact, padded_read=padded_read, **{m: value for m in EV.METRICS})


def test_endpoint_is_the_paired_difference_by_seed_and_condition():
    from idtrack_reproducibility.experiments.uc_models import evaluation as EV
    rows = []
    # seed 1: two padded conditions, read better by 0.2 and 0.0; seed 2: one, better by 0.1; one fed condition each
    for seed, cond, e, r in ((1, "A+ctrl", 0.5, 0.7), (1, "B+ctrl", 0.6, 0.6), (2, "A+ctrl", 0.4, 0.5)):
        rows += [_cond("exact", seed, cond, e), _cond("read", seed, cond, r)]
    for seed in (1, 2):
        rows += [_cond("exact", seed, "C+ctrl", 0.9, "no", "no"), _cond("read", seed, "C+ctrl", 0.9, "no", "no")]
    ep = EV.endpoint(rows, [1, 2])
    get = {(r["set"], r["metric"], str(r["seed"])): r for r in ep}
    a1 = get[("padded_exact", EV.HEADLINE, "1")]
    assert (a1["conditions"], a1["exact"], a1["read"], a1["difference"]) == (2, 0.55, 0.65, 0.1)
    assert (a1["read_higher"], a1["read_lower"]) == (1, 0)
    m = get[("padded_exact", EV.HEADLINE, "mean_of_seeds")]
    assert m["difference"] == 0.1 and m["low"] == 0.1 and m["high"] == 0.1  # both seeds differ by 0.1: no spread
    p = get[("padded_exact", EV.HEADLINE, "pooled_conditions")]
    assert p["conditions"] == 3 and p["targets"] == 2 and p["difference"] == 0.1
    assert p["low"] <= 0.1 <= p["high"] and p["low"] >= 0.0 and p["high"] <= 0.15
    assert get[("fed_both", EV.HEADLINE, "mean_of_seeds")]["difference"] == 0.0
    assert get[("all", EV.HEADLINE, "1")]["conditions"] == 3
    t = {r["target"]: r for r in EV.targets(rows)}
    assert sorted(t) == ["A", "B"] and t["A"]["seeds"] == "1 2"
    assert t["A"][f"{EV.HEADLINE}_difference"] == 0.15


def test_endpoint_interval_over_seeds_is_students_t():
    from idtrack_reproducibility.experiments.uc_models import evaluation as EV
    rows = []
    for seed, d in ((1, 0.1), (2, 0.2), (3, 0.3)):
        rows += [_cond("exact", seed, "A+ctrl", 0.5), _cond("read", seed, "A+ctrl", 0.5 + d)]
    m = [r for r in EV.endpoint(rows, [1, 2, 3]) if r["set"] == "padded_exact" and r["metric"] == EV.HEADLINE
         and r["seed"] == "mean_of_seeds"][0]
    h = 4.302653 * 0.1 / 3 ** 0.5
    assert m["difference"] == 0.2 and abs(m["low"] - (0.2 - h)) < 1e-6 and abs(m["high"] - (0.2 + h)) < 1e-6


def _tsv_rows(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _screen(tmp_path, monkeypatch, half):
    """A screen of three genes and two targets with every input of `perturb.score` made up, in the half `half`."""
    from idtrack_reproducibility.experiments.uc_models import perturb as PT
    from idtrack_reproducibility.experiments.uc_models import portal as PO

    L = LY.Layout(experiments=str(tmp_path / "experiments"), truth=str(tmp_path / "truth"))
    for name, text in (("genes.tsv", "gene_id\tsymbol\texpression\nG0\tAARS\t2\nG1\tTP53\t1\nG2\tXYZ\t1\n"),
                       ("conditions.tsv", "condition\ttargets\tcells\nAARS+ctrl\tAARS\t10\nTP53+ctrl\tTP53\t5\n"
                                          "ctrl\t\t50\n"),
                       ("de20.tsv", "condition\trank\tgene_id\nAARS+ctrl\t1\tG0\nTP53+ctrl\t1\tG2\n")):
        with open(L.derived("perturb", name), "w") as fh:
            fh.write(text)
    lists = {"perturb__adamson__scgpt": [("AARS", "G0"), ("TP53", "G1"), ("XYZ", "G2")],
             "perturb__adamson__gears": [("AARS", "G0"), ("TP53", "G1")]}
    monkeypatch.setattr(RT, "read_list", lambda L_, lid: (dict(fold=half, unit=PT.UNIT), lists[lid], ["AARS1", "TP53"]))
    monkeypatch.setattr(PT, "scgpt_id_table", lambda L_: {"G0": "AARS1", "G1": "TP53"})
    monkeypatch.setattr(PO, "read_routes", lambda L_, lid: {(1, "exact"): "TP53", (1, "updater"): "TP53",
                                                            (0, "updater"): "AARS1"})
    monkeypatch.setattr(PT, "_idtrack", lambda L_, lid, label, meta, targets: {
        (0, "idtrack_inferred:given"): "AARS1", (1, "idtrack_inferred:given"): "TP53"})
    return L


def test_the_screens_tables_hold_idtracks_routes_only_where_the_screen_is_not_held_out(tmp_path, monkeypatch):
    """`perturb.score` writes the rows and columns of IDTrack's routes and of the composed `two_line` of the one screen
    by its half: in the published tables where the screen is open, in their sealed twins where it is held out, and the
    routes that read one source in both cases."""
    from idtrack_reproducibility.experiments.uc_models import perturb as PT

    for half in ("open", "sealed"):
        L = _screen(tmp_path / half, monkeypatch, half)
        PT.score(L, "v9")
        routes = _tsv_rows(L.derived("tables", "v9", "perturb_routes.tsv"))
        twin = _tsv_rows(L.derived("tables", "v9", "perturb_routes_sealed.tsv"))
        targets = _tsv_rows(L.derived("tables", "v9", "perturb_targets.tsv"))
        targets_twin = _tsv_rows(L.derived("tables", "v9", "perturb_targets_sealed.tsv"))
        every = ["exact", "updater", "release_dated", "release_union", "release_latest", "release_off", "two_line",
                 "idtrack_inferred:given"]
        assert {r["fold"] for r in routes + targets} == {half}
        idtrack = [c for c in targets[0] if "idtrack" in c]
        assert idtrack == ["scgpt_idtrack_inferred:given", "gears_idtrack_inferred:given"]
        if half == "open":
            assert [r["route"] for r in routes] == every and twin == [] and targets_twin == []
            assert [r["gears_idtrack_inferred:given"] for r in targets] == ["AARS1", "TP53"]
        else:
            assert [r["route"] for r in routes] == every[:-2] and [r["route"] for r in twin] == every
            assert all(r[c] == "" for r in targets for c in idtrack + ["scgpt_two_line", "gears_two_line"])
            assert [r["gears_idtrack_inferred:given"] for r in targets_twin] == ["AARS1", "TP53"]
            assert [r["gears_updater"] for r in targets] == ["AARS1", "TP53"]
        restored = {r["route"]: r["restored"] for r in routes}
        assert restored["updater"] == "1" and restored["exact"] == "0"


def test_the_arms_tables_hold_the_arm_read_only_where_the_screen_is_not_held_out(tmp_path):
    from idtrack_reproducibility.experiments.uc_models import arms as AR

    genes = [_gene(0, "AARS", "", "AARS1", "AARS1"), _gene(1, "TP53", "TP53", "TP53", "TP53")]
    rows = AR.build(genes, [{"condition": "AARS+ctrl", "targets": "AARS", "cells": "10"}])
    splits = [{"seed": "1", "set": "test", "target": "AARS"}]
    for half in ("open", "sealed"):
        L = LY.Layout(experiments=str(tmp_path / half), truth=str(tmp_path / "truth"))
        pub = AR.write_tables(L, "v9", rows, splits, half)
        t = lambda name: _tsv_rows(L.derived("tables", "v9", name))  # noqa: E731
        assert {r["fold"] for r in t("finetune_inputs.tsv") + t("finetune_inputs_targets.tsv")} == {half}
        (target,) = t("finetune_inputs_targets.tsv")
        if half == "open":
            assert [r["arm"] for r in pub] == ["exact", "read"] and t("finetune_inputs_sealed.tsv") == []
            assert (target["read"], target["padded_read"]) == ("AARS1", "no")
        else:
            assert [r["arm"] for r in pub] == ["exact"] == [r["arm"] for r in t("finetune_inputs.tsv")]
            assert [r["arm"] for r in t("finetune_inputs_sealed.tsv")] == ["exact", "read"]
            assert [target[c] for c in AR.READ_COLUMNS] == ["", "", ""] and target["padded_exact"] == "yes"
            (whole,) = t("finetune_inputs_targets_sealed.tsv")
            assert (whole["read"], whole["read_from"], whole["padded_read"]) == ("AARS1", "idtrack", "no")
        assert t("finetune_splits.tsv")[0]["test_conditions_target_padded_exact"] == "1"


def test_the_runs_tables_hold_the_arm_read_by_the_screens_half_and_no_cost(tmp_path):
    """`finetune_runs.tsv` holds no cost of a run and no device (they lie in `runs_cost.tsv`); where the screen is
    held out, the published tables of the runs hold nothing of the arm `read`."""
    import json

    from idtrack_reproducibility.experiments.uc_models import evaluation as EV

    rows = []
    for seed in (1, 2):
        rows += [_cond("exact", seed, "A+ctrl", 0.5), _cond("read", seed, "A+ctrl", 0.6)]
    runs, whole = [], []
    for arm in ("exact", "read"):
        for seed in (1, 2):
            d = tmp_path / "runs" / f"{arm}_s{seed}"
            d.mkdir(parents=True)
            done = dict(split_seed=seed, train_seed=41 + seed, epochs_run=15, best_epoch=9, genes_fed=4,
                        test_metrics={m: 0.5 for m in EV.METRICS[:4]}, seconds_epochs=7000.0, seconds_test=170.0,
                        peak_gpu_gb=17.0, gpu="a device", label="0.1.3" if arm == "exact" else "v9")
            (d / "done.json").write_text(json.dumps(done))
            if arm == "exact":  # the arm exact's stored runs, adopted (adopt.py)
                (d / "adopted.json").write_text("{}")
            runs.append((arm, seed, str(d)))
            whole.append((arm, seed, {m: 0.5 for m in EV.METRICS[:4]}))
    for half in ("open", "sealed"):
        rr, cost = EV.run_rows(runs, whole, half)
        assert not set(EV.COST) & set(rr[0]) and all(set(EV.COST) <= set(c) for c in cost)
        # every run says the label it was trained under and whether it was adopted from stored runs
        assert [(r["arm"], r["trained_under"], r["adopted"]) for r in rr] == [("exact", "0.1.3", "yes")] * 2 + [
            ("read", "v9", "no")] * 2
        assert [(c["arm"], c["seed"], c["gpu"]) for c in cost][:1] == [("exact", 1, "a device")]
        L = LY.Layout(experiments=str(tmp_path / half), truth=str(tmp_path / "truth"))
        pub = EV.write_tables(L, "v9", rows, EV.endpoint(rows, [1, 2]), rr, half)
        t = lambda name: _tsv_rows(L.derived("tables", "v9", name))  # noqa: E731
        (target,) = t("finetune_targets.tsv")
        assert {r["fold"] for r in t("finetune_runs.tsv") + [target]} == {half}
        assert not set(EV.COST) & set(t("finetune_runs.tsv")[0])
        if half == "open":
            assert len(pub) == len(t("finetune_endpoint.tsv")) > 0 and t("finetune_endpoint_sealed.tsv") == []
            assert [r["arm"] for r in t("finetune_runs.tsv")] == ["exact", "exact", "read", "read"]
            assert float(target[f"{EV.HEADLINE}_difference"]) == 0.1
        else:
            assert pub == [] and t("finetune_endpoint.tsv") == [] and len(t("finetune_endpoint_sealed.tsv")) > 0
            assert [r["arm"] for r in t("finetune_runs.tsv")] == ["exact", "exact"]
            assert [r["arm"] for r in t("finetune_runs_sealed.tsv")] == ["exact", "exact", "read", "read"]
            assert target[f"{EV.HEADLINE}_exact"] == "0.5"
            assert all(target[c] == "" for c in target if c.endswith(("_read", "_difference")))
            assert float(t("finetune_targets_sealed.tsv")[0][f"{EV.HEADLINE}_difference"]) == 0.1


def test_a_gzip_table_of_the_experiment_is_the_same_bytes_from_the_same_rows(tmp_path):
    import time

    from idtrack_reproducibility.experiments.uc_models import portal as PO

    rows = [dict(a="x", b=1), dict(a="y", b=2)]
    for root in ("one", "two"):  # two data roots, a second apart
        (tmp_path / root).mkdir()
        PO._write(str(tmp_path / root / "t.tsv.gz"), rows)
        time.sleep(1.1)
    assert (tmp_path / "one" / "t.tsv.gz").read_bytes() == (tmp_path / "two" / "t.tsv.gz").read_bytes()
    with gzip.open(tmp_path / "one" / "t.tsv.gz", "rt") as fh:
        assert fh.read() == "a\tb\nx\t1\ny\t2\n"


def test_drive_folder_page_names_the_model_files(tmp_path):
    page = tmp_path / "folder"
    page.write_text('<div data-id="AAA111" jsname="x" data-tooltip="best_model.pt Compressed archive"></div>'
                    '<div data-id="BBB222" data-tooltip="args.json Unknown"></div>'
                    '<div data-id="CCC333" data-tooltip="vocab.json Unknown"></div>'
                    '<div data-id="DDD444" data-tooltip="other.txt Unknown"></div>')
    assert S.drive_files(str(page)) == {"best_model.pt": "AAA111", "args.json": "BBB222", "vocab.json": "CCC333"}
    assert S.drive_path("AAA111", "best_model.pt") == "drive.usercontent.google.com/download/AAA111/best_model.pt"


def test_the_fine_tuning_steps_ask_for_one_gpu_each(monkeypatch, tmp_path):
    from idtrack_reproducibility.experiments import spine as SP
    from idtrack_reproducibility.experiments.uc_models import steps as ST_
    gpu = [s for s in ST_.STEPS if s.gpus]
    # the arm exact's runs are adopted from the stored runs where there are any (adopt.py), else trained
    arms = ("read",) if ST_.STORED_RUNS else ("exact", "read")
    assert sorted(s.name for s in gpu) == sorted(f"finetune_{arm}_{seed}" for arm in arms for seed in (1, 2, 3))
    assert all(s.gpus == 1 and s.env == "exp_uc_models_gpu" for s in gpu)
    u = SP.Unit("uc_models", gpu[0])
    # no setting of the configuration in force is read: the variables alone name the partition and the quality of
    # service, and with neither a variable nor a setting the step is refused
    monkeypatch.setattr(SP, "exp_settings", lambda: {})
    monkeypatch.setenv("IDTRACK_REPRO_GPU_PARTITION", "a_gpu_partition")
    monkeypatch.setenv("IDTRACK_REPRO_GPU_QOS", "a_gpu_qos")
    line = SP.sbatch_line(u, [], str(tmp_path))
    assert "-p" in line and line[line.index("-p") + 1] == "a_gpu_partition"
    assert line[line.index("--qos") + 1] == "a_gpu_qos" and "--gres=gpu:1" in line
    monkeypatch.delenv("IDTRACK_REPRO_GPU_PARTITION")
    assert SP.GPU_UNSET in SP.sbatch_line(u, [], str(tmp_path))  # a step with no partition named is refused
    cpu = SP.Unit("uc_models", [s for s in ST_.STEPS if s.name == "finetune_arms"][0])
    assert "--gres=gpu:1" not in SP.sbatch_line(cpu, [], str(tmp_path))


def test_the_mode_self_reads_where_idtrack_dates_the_list_and_fails_loudly_without_a_dating_call():
    """`self_dating`: the dating of the list's symbols (`words.date`) and where `self` reads; nothing counted: asked
    undated, said so; a tree with neither `date_list` nor `source_inference` raises (never read undated in silence)."""
    import pytest
    from idtrack_reproducibility.experiments.uc_models import idtrack_answers as IA

    class Kind:
        counts = ((98, 3), (97, 3))

    class Dated:
        range, margin, found, distinct, assembly, rests_on = (97, 98), None, 3, 4, "GRCh38", "symbols"
        by_kind = {"symbols": Kind()}

    class Api:
        def date_list(self, symbols):
            return Dated()

    js, read = IA.self_dating(Api(), ["A", "B"])
    assert read == (97, 98) and js["band"] == [97, 98] and js["top"] == [[97, 3], [98, 3]] and js["not_found"] == 1
    Dated.range = None
    js, read = IA.self_dating(Api(), ["A"])
    assert read is None and js["band"] == [] and js["not_found"] == 1
    assert IA.self_dating(Api(), []) == ({}, None)
    with pytest.raises(AttributeError):
        IA.self_dating(object(), ["A"])


def test_the_screens_genes_the_arms_inputs_and_the_conditions_metrics_are_declared_sealed():
    """The files that hold the arm `read` or IDTrack's tokens gene by gene or condition by condition, on both halves
    of the fold, are declared sealed, written by a step, and published by no table."""
    from idtrack_reproducibility.experiments.uc_models import steps as US

    writes = {w for s in US.STEPS for w in s.writes}
    for path in ("derived/tables/{label}/perturb_genes.tsv.gz", "derived/finetune/{label}/arms.tsv",
                 "derived/tables/{label}/finetune_conditions.tsv"):
        assert path in US.SEALED and path in writes and path not in US.PUBLISH


def test_a_row_with_a_half_the_fold_does_not_name_is_held_by_the_one_held_test(tmp_path, monkeypatch):
    """Rows whose half is no label of the fold (a misspelt or empty half) lie in the sealed twin, and the splitter has
    no rule of its own: it asks `sealed_twin.held_one`."""
    from idtrack_reproducibility.experiments import sealed_twin as ST
    from idtrack_reproducibility.experiments.uc_models import portal as PO
    rows = [dict(model=str(i), route="idtrack", fold=h, organism="homo_sapiens")
            for i, h in enumerate(("open", "sealed_strict", "", "sealed"))]
    path = str(tmp_path / "t.tsv")
    PO.write_halves(path, rows, lambda r: True)
    with open(path) as fh:
        assert [r["fold"] for r in csv.DictReader(fh, delimiter="\t")] == ["open"]
    with open(str(tmp_path / "t_sealed.tsv")) as fh:
        assert [r["fold"] for r in csv.DictReader(fh, delimiter="\t")] == ["sealed_strict", "", "sealed"]
    asked = []
    monkeypatch.setattr(ST, "held_one", lambda half, organism=None, own_scope=(): asked.append((half, organism)) or 0)
    assert not PO.held(dict(fold="sealed", organism=""), "homo_sapiens") and asked == [("sealed", "homo_sapiens")]
    assert not PO.held(dict(fold="open", organism="mus_musculus")) and asked[-1] == ("open", "mus_musculus")
def test_a_forced_fine_tuning_run_starts_again_and_one_not_forced_continues(data_root, monkeypatch):
    """A run whose `done.json` is there is not made again: forced (the spine forces a run its present code did not
    make), its folder goes first, with the checkpoint and the epochs; not forced, the run continues from them."""
    from idtrack_reproducibility.experiments.uc_models import finetune as FT
    L = LY.Layout()
    seen = []
    monkeypatch.setattr(FT, "train", lambda L, label, arm, seed, **kw: seen.append(
        sorted(os.listdir(FT.run_dir(L, label, arm, seed))) if os.path.isdir(FT.run_dir(L, label, arm, seed)) else []))
    out = FT.run_dir(L, "9.9.9", "read", 2)
    os.makedirs(out, exist_ok=True)
    for name in ("checkpoint.pt", "epochs.tsv", "done.json"):
        open(os.path.join(out, name), "w").close()
    FT.main(["train", "--label", "9.9.9", "--arm", "read", "--seed", "2"])
    FT.main(["train", "--label", "9.9.9", "--arm", "read", "--seed", "2", "--force"])
    assert seen == [["checkpoint.pt", "done.json", "epochs.tsv"], []]


class _Answer:
    """A service's answer to one request, as the store reads it."""

    def __init__(self, code):
        self.status_code, self.headers, self.content = code, {}, b"no"

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False

    def iter_content(self, size):
        return iter([b"body"])


class _Service:
    """A session that gives `answer` (an HTTP status, or an exception to raise) to every request, and counts them."""

    def __init__(self, answer):
        self.answer, self.asked = answer, []

    def get(self, url, **kw):
        self.asked.append(url)
        if isinstance(self.answer, Exception):
            raise self.answer
        return _Answer(self.answer)


def test_the_store_keeps_only_an_absent_answer_and_asks_a_passing_or_refused_failure_again(tmp_path, monkeypatch):
    """A request that gives no file is of one of three classes by its status: no such record (404, 410) is kept as the
    answer and not asked again; a passing failure (a 5xx, 408, 429, a transport error or a time-out) and a refused one
    (another status) are never kept: the next fetch of the path asks again."""
    import pytest
    import requests

    monkeypatch.setattr(ST, "PAUSE", 0.0)
    for answer, kind, asks in ((503, "passing", 2), (429, "passing", 2), (408, "passing", 2), (404, "absent", 1),
                               (410, "absent", 1), (403, "refused", 2),
                               (requests.exceptions.ReadTimeout("read timed out"), "passing", 2)):
        s, service = ST.Store(str(tmp_path / str(answer)[:8])), _Service(answer)
        for _ in range(2):
            with pytest.raises(ST.FetchFailed) as e:
                s.fetch("https://example.org/a/b.txt", session=service)
            assert e.value.kind == kind
        assert len(service.asked) == asks
        if asks == 2:  # asked again by a later store: the file it gives is stored
            assert ST.Store(s.root).fetch("https://example.org/a/b.txt", session=_Service(200)).endswith("b.txt")


class _Layout:
    """The places the fetch steps read and write, under a folder of the test."""

    def __init__(self, root):
        self.root = str(root)

    def raw(self, *parts):
        return os.path.join(self.root, "raw", *parts)

    def derived(self, *parts):
        os.makedirs(os.path.join(self.root, "derived", *parts[:-1]), exist_ok=True)
        return os.path.join(self.root, "derived", *parts)

    def other(self, *parts):
        return os.path.join(self.root, "other", *parts)


def test_a_needed_file_that_cannot_be_had_ends_the_fetch_non_zero_after_the_rest_were_asked(tmp_path, monkeypatch):
    """The files of `fetch_gencode` (and the other fetches of files later steps read) are needed: one that cannot be
    had, whatever its class, ends the step with a non-zero exit naming it with its status, after the rest were asked."""
    import pytest

    asked = []

    def fetch(self, url, path=None, **kw):
        asked.append(url)
        if "release_35" in url:
            raise ST.FetchFailed(f"{url}: HTTP 404", 404)
        return "held"

    monkeypatch.setattr(ST.Store, "fetch", fetch)
    with pytest.raises(SystemExit, match="release_35/.*HTTP 404"):
        FE.gencode(_Layout(tmp_path))
    assert len(asked) == len(S.GENCODE_RELEASES)
    monkeypatch.setattr(ST.Store, "fetch", lambda self, url, path=None, **kw: "held")
    FE.gencode(_Layout(tmp_path))  # every file held: the step ends without a word


def test_geo_sets_a_candidate_aside_only_on_the_services_own_answer_and_stops_on_a_passing_failure(tmp_path,
                                                                                                    monkeypatch):
    """A candidate of the frame is set aside on a failed request only on the service's answer that it holds no such
    record (404, 410); a passing or refused failure of its listing, a metadata table or a matrix is no decision of the
    frame: the step ends non-zero."""
    import pytest

    monkeypatch.setattr(S, "GEO_YEARS", (2020,))
    monkeypatch.setattr(S, "geo_candidates", lambda path: {2020: ["GSE1"]})
    meta = dict(name="GSE1_metadata.tsv.gz", url="https://example.org/meta", bytes=10)
    mat = dict(name="GSE1_counts.tsv.gz", url="https://example.org/mat", bytes=10)
    monkeypatch.setattr(FE, "choose", lambda files: (("dense", [mat], [meta]), ""))
    failing = {}

    def series_files(s, acc):
        if "listing" in failing:
            raise ST.FetchFailed("listing: failed", failing["listing"])
        return []

    def fetch(self, url, path=None, **kw):
        if url in failing:
            raise ST.FetchFailed(f"{url}: failed", failing[url])
        return "table"

    monkeypatch.setattr(FE, "series_files", series_files)
    monkeypatch.setattr(ST.Store, "fetch", fetch)
    monkeypatch.setattr(FE, "read_table", lambda p: pd.DataFrame({"cell_type": ["a", "b"]}))
    L = _Layout(tmp_path)

    def decision():
        FE.geo(L, "day")
        with open(L.derived("geo", "frame.tsv")) as fh:
            return next(csv.DictReader(fh, delimiter="\t"))

    assert decision()["decision"] == "accepted"
    for where, status in (("listing", 404), (meta["url"], 410), (mat["url"], 404)):
        failing.clear()
        failing[where] = status
        assert decision()["decision"] == "set_aside"
    for where, status in (("listing", None), (meta["url"], 503), (mat["url"], 429), (meta["url"], 403),
                          ("listing", 400)):
        failing.clear()
        failing[where] = status
        with pytest.raises(SystemExit, match="(passing|refused) failure is no decision of the frame"):
            FE.geo(L, "day")


def test_the_models_step_declares_every_file_it_writes(tmp_path, monkeypatch):
    # `models` writes one file per model of the registry and the table of them: each is a declared output
    import fnmatch
    import os
    import sys
    import types

    from idtrack_reproducibility.experiments.uc_models import layout as LY
    from idtrack_reproducibility.experiments.uc_models import models as MD
    from idtrack_reproducibility.experiments.uc_models import sources as SR
    from idtrack_reproducibility.experiments.uc_models import steps as SP
    from idtrack_reproducibility.experiments.uc_models import store as STO

    class Model:
        features, cell_types = ["A", "B"], ["T"]
        classifier = types.SimpleNamespace(coef_=[[0.5, 0.5]])
        scaler = types.SimpleNamespace(mean_=[0.0, 0.0], scale_=[1.0, 1.0])

        @staticmethod
        def load(path):
            return Model

    fake = types.ModuleType("celltypist")
    fake.models = types.SimpleNamespace(Model=Model)
    monkeypatch.setitem(sys.modules, "celltypist", fake)
    base = tmp_path / "experiments"
    monkeypatch.setattr(LY, "from_args", lambda a=None: LY.Layout(str(base), str(tmp_path / "truth")))
    monkeypatch.setattr(SR, "registry", lambda L: [{"filename": "Immune_All_Low.pkl", "url": "u1"},
                                                     {"filename": "Mouse_Isocortex.pkl", "url": "u2"}])
    monkeypatch.setattr(SR, "file_of", lambda L, url: url)
    monkeypatch.setattr(STO, "sha256", lambda path: "0" * 64)
    MD.main([])
    out = base / "uc_models"
    written = sorted(os.path.relpath(os.path.join(a, b), out) for a, _, bs in os.walk(out) for b in bs)
    assert written == ["derived/models/Immune_All_Low.npz", "derived/models/Mouse_Isocortex.npz",
                       "derived/models/models.tsv"]
    step = next(s for s in SP.STEPS if s.name == "models")
    assert all(any(fnmatch.fnmatch(f, w) for w in step.writes) for f in written)
