"""Experiment `crossmodal`, task `network`: the tables' file names, the alias route's Ensembl genes and the retired
protein ids' status from Ensembl's record."""
import gzip

from idtrack_reproducibility.experiments.crossmodal.network import fetch as F
from idtrack_reproducibility.experiments.crossmodal.network import routes as R


def test_paths():
    assert F.path("11.0", "homo_sapiens", "sequences") == "string/9606.protein.sequences.v11.0.fa.gz"
    assert F.path("12.5", "sus_scrofa", "links") == "string/9823.protein.links.v12.5.txt.gz"


def test_alias_genes_keeps_ensembl_gene_ids_of_the_target(tmp_path, monkeypatch):
    p = tmp_path / "a.txt.gz"
    with gzip.open(p, "wt") as fh:
        fh.write("#string_protein_id\talias\tsource\n9606.ENSP1\tENSG00000000001\tEnsembl_gene\n"
                 "9606.ENSP1\tENSG00000000009.3\tEnsembl_archive_gene\n9606.ENSP2\tTP53\tEnsembl_HGNC\n")
    monkeypatch.setattr(R.C, "raw", lambda task, path: str(p))
    got = R.alias_genes("11.0", "homo_sapiens", frozenset({"ENSG00000000001", "ENSG00000000009"}))
    assert got == {"ENSP1": {"ENSG00000000001", "ENSG00000000009"}}


def test_a_link_with_an_unanswered_protein_is_lost_whatever_its_truth(tmp_path, monkeypatch):
    """A link is kept by a route when the route answers both its proteins: a protein the route leaves unanswered
    loses the link, whether its truth decides or not (a protein whose sequence no translation holds is undecided)."""
    import pandas as pd

    from idtrack_reproducibility.experiments import fold as FO
    from idtrack_reproducibility.experiments.crossmodal import common as C
    from idtrack_reproducibility.experiments.crossmodal.network import edges as E

    monkeypatch.setenv("IDTRACK_CROSSMODAL_STORE", str(tmp_path))
    monkeypatch.setattr(FO, "seen", lambda experiment, path=None: frozenset())
    u1, u2, u3 = [u for u in (f"P{i}" for i in range(100)) if FO.drawn(u) == "open"][:3]
    table = "v11.0:homo_sapiens"
    C.write_tsv(pd.DataFrame({"version": ["11.0"], "organism": ["homo_sapiens"]}), C.tables("network", "tables.tsv"))
    # route `a` answers u1 right, leaves u2 (undecided) unanswered and answers u3 (undecided); route `b` answers all
    lines = [("a", u1, "G1", "right"), ("a", u2, "", "undecided"), ("a", u3, "G3", "undecided"),
             ("b", u1, "G1", "right"), ("b", u2, "G2", "undecided"), ("b", u3, "G3", "undecided")]
    C.write_tsv(pd.DataFrame([dict(table=table, row=p, unit=p, fold=FO.fold(p), route=r, role="source", answer=a,
                                   **{"class": c}) for r, p, a, c in lines]),
                C.scores("x", "network", "lines.tsv.gz"))
    with gzip.open(C.ensure_dir(C.raw("network", F.path("11.0", "homo_sapiens", "links"))), "wt") as fh:
        fh.write("protein1 protein2 combined_score\n")
        for p, q in sorted([tuple(sorted((u1, u2))), tuple(sorted((u1, u3)))]):  # each undirected link once
            fh.write(f"9606.{p} 9606.{q} 900\n")
    E.main(["x"])
    t = C.read_tsv(C.scores("x", "network", "edges.tsv"))
    t = t[t["half"] == "open"].set_index("route")
    assert (int(t.at["a", "links"]), int(t.at["a", "kept"]), int(t.at["a", "lost"])) == (2, 1, 1)
    assert (int(t.at["a", "undecided"]), int(t.at["a", "right"])) == (1, 0)
    assert (int(t.at["b", "kept"]), int(t.at["b", "lost"]), int(t.at["b", "undecided"])) == (2, 0, 2)
