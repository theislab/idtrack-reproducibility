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
