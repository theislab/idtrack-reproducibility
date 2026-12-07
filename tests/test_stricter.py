"""The stricter row and the split of the summaries (`experiments/stricter.py`), on made truth tables."""
import gzip
import os

import pandas as pd

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import stricter as ST


def _tsv(path, header, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "wt") as fo:
        fo.write("\t".join(header) + "\n")
        for r in rows:
            fo.write("\t".join(map(str, r)) + "\n")


def _truths(root):
    ar = os.path.join(root, "authority_record")
    _tsv(os.path.join(ar, "lines", "retired_cow.tsv.gz"), ["qid", "fold", "unit", "identifier", "truth", "truth_cls",
                                                           "d_truth", "d_cls", "a_truth", "a_cls"],
         [("q1", "open", "C:1", "G2", "", "", "G9", "agree", "", "no_reading"),
          ("q2", "open", "C:2", "S", "", "", "", "no_reading", "", "no_reading"),
          ("q3", "sealed", "C:3", "G3", "G3", "alive", "", "", "", ""),
          ("q4", "open", "N:4", "S", "G12", "alive", "", "", "", ""),
          ("q5", "open", "N:5", "S", "", "discontinued", "", "", "", "")])
    _tsv(os.path.join(ar, "tables", "ensembl_ids_cow.tsv.gz"), ["gene_id", "d_id", "d_gene", "a_id", "a_gene"],
         [("G1.4", "C:1", "G9", "", ""), ("G2", "C:2", "", "", ""), ("G3", "C:3", "", "", ""),
          ("G4", "", "", "C:1", "")])
    _tsv(os.path.join(root, "recount", "truth", "lib", "exon50", "1_2", "classes.tsv"), ["a_gene", "class", "fold"],
         [("G5", "one_gene", "open"), ("G6", "", "open"), ("G7", "split", "sealed")])
    _tsv(os.path.join(root, "expression_twice", "score", "truth.tsv"), ["row", "id", "fold", "evaluable", "partners"],
         [(1, "G8.2_PAR_Y", "open", "True", 1), (2, "G10", "open", "False", 1), (3, "G11", "open", "True", 0)])


def test_the_truths_judged_on_their_open_half(tmp_path):
    _truths(str(tmp_path))
    got = ST.open_judged("cow", str(tmp_path))
    # C:1 (judged, open): the id asked, both readings' gene ids and the committee's gene; C:2 no reading; C:3 sealed;
    # N:4 a unit table (c) does not list, by its truth; N:5 judged by a class, no gene
    assert got == {"G1": {"authority_record"}, "G2": {"authority_record"}, "G9": {"authority_record"},
                   "G4": {"authority_record"}, "G12": {"authority_record"}, "G5": {"recount"},
                   "G8": {"expression_twice"}}
    assert ST.open_judged("pig", str(tmp_path)) == {"G5": {"recount"}, "G8": {"expression_twice"}}


def test_a_sealed_lineage_with_a_gene_judged_open_leaves_the_stricter_row(monkeypatch):
    lineage = {"G1": "L1", "G5": "L1", "G8": "L2", "G9": "L3"}
    judged = {"G1": {"authority_record"}, "G5": {"recount"}, "G8": {"expression_twice"}, "G9": {"recount"}}
    ex = ST.excluded(lambda g: lineage.get(g, g), {"L1", "L2", "L4"}, judged)
    assert ex == {"L1": ({"authority_record", "recount"}, {"G1", "G5"}), "L2": ({"expression_twice"}, {"G8"})}
    assert ST.excluded_rows("cow", ex)[0] == dict(organism="cow", unit="L1", truths="authority_record;recount",
                                                  gene_ids="G1;G5")
    monkeypatch.setattr(FO, "fold", lambda u, salt=FO.SALT: "sealed" if u.startswith("S") else "open")
    monkeypatch.setattr(FO, "seen", lambda experiment, path=None: frozenset({"S3"}))
    rows = [dict(u=u) for u in ("O1", "O2", "S1", "S1", "S2", "S3")]
    got = {h: (len(rr), left, strict) for h, rr, left, strict in ST.halves(rows, "x", lambda r: r["u"], {"S1"})}
    assert got == {"open": (2, 0, 0), "sealed": (3, 1, 0), "both": (5, 1, 0), "sealed_strict": (1, 1, 1)}


def test_a_summary_is_split_into_its_published_file_and_its_sealed_twin():
    rows = [dict(organism=o, fold=h, route=route, rate=0.5) for o in ("homo_sapiens", "an_undeveloped_organism")
            for h in ST.HALVES for route in ("idtrack", "symbol")]
    pub, sealed = ST.split(rows, of_idtrack=lambda r: r["route"] == "idtrack")
    assert {(r["organism"], r["fold"]) for r in pub if r["route"] == "idtrack"} == {("homo_sapiens", "open")}
    assert len([r for r in pub if r["route"] == "symbol"]) == 2 * len(ST.HALVES)
    assert len(sealed) == 2 * len(ST.HALVES) - 1 and all(r["route"] == "idtrack" for r in sealed)
    wide = [dict(organism="homo_sapiens", fold=h, idtrack_rate=0.5, place_rate=0.4) for h in ST.HALVES]
    pub, sealed = ST.split(wide, columns=lambda c: c.startswith("idtrack"))
    assert [r["idtrack_rate"] for r in pub] == [0.5, "", "", ""] and all(r["place_rate"] == 0.4 for r in pub)
    assert [r["fold"] for r in sealed] == ["sealed", "both", "sealed_strict"] and sealed[0]["idtrack_rate"] == 0.5
    assert ST.sealed_name("a/agree_0.1.3_summary.tsv") == "a/agree_0.1.3_summary_sealed.tsv"
    assert ST.sealed_name("a/pairs.tsv.gz") == "a/pairs_sealed.tsv.gz"
    assert ST.release_before([110, 114, 115, 116], 116) == 115 and ST.release_before([116], 116) is None


def test_the_joins_statements_publish_idtrack_and_the_composed_routes_on_the_open_half_alone(tmp_path):
    """IDTrack's routes and the composed `recipe` (`joins.pairs.sealed`) are published on the open half alone, their
    held-out halves in the twin; a route that reads one source (`symbol`) is published on every half."""
    from idtrack_reproducibility.experiments.record import facts as FC

    df = pd.DataFrame([dict(fold=h, route=r, kept=1) for h in FO.HALVES for r in ("idtrack", "recipe", "symbol")])
    got = FC.write_part(str(tmp_path), "t", "joins_table", df, "homo_sapiens")
    assert set(zip(got.fold, got.route)) == {("open", "idtrack"), ("open", "recipe")} | {(h, "symbol")
                                                                                         for h in FO.HALVES}
    sealed = pd.read_csv(tmp_path / "facts_t_joins_table_sealed.tsv", sep="\t")
    assert set(zip(sealed.fold, sealed.route)) == {(h, r) for h in ("sealed", "both") for r in ("idtrack", "recipe")}
    margin = pd.DataFrame([dict(fold=h, versus="recipe", kept_idtrack=1) for h in FO.HALVES])
    assert set(FC.write_part(str(tmp_path), "t", "joins_margin", margin, "homo_sapiens").fold) == {"open"}
