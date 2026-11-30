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
    assert LY.pair_fold("GSE90546", "pbmc3k") == "sealed" if LY.fold_of("pbmc3k") == "sealed" else True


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
        pooled = {r["route"]: r for r in csv.DictReader(fh, delimiter="\t")}
    p = pooled["idtrack_inferred:given"]
    assert (p["models"], p["absent"], p["reached"], p["share"]) == ("2", "10", "10", "1.0")  # the sealed model apart
    assert pooled["release_latest"]["share"] == "0.8"
    with open(L.derived("tables", "v", "portal_paired.tsv")) as fh:
        paired = [r for r in csv.DictReader(fh, delimiter="\t")
                  if r["idtrack"] == "idtrack_inferred:given" and r["route"] == "release_latest"][0]
    assert float(paired["difference"]) == 0.2 and paired["models_ahead"] == "2"
    assert (paired["both_same_name"], paired["both_other_name"], paired["only_idtrack"], paired["only_route"]) == \
        ("6", "2", "2", "0")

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
