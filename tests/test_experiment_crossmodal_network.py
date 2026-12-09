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
    # a route (`id_target`) answers u1 right, leaves u2 (undecided) unanswered and answers u3 (undecided);
    # another (`name_exact`) answers all; every route a summary names is declared (`common.ROUTE_SOURCES`)
    ra, rb = "id_target", "name_exact"
    lines = [(ra, u1, "G1", "right"), (ra, u2, "", "undecided"), (ra, u3, "G3", "undecided"),
             (rb, u1, "G1", "right"), (rb, u2, "G2", "undecided"), (rb, u3, "G3", "undecided")]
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
    assert (int(t.at[ra, "links"]), int(t.at[ra, "kept"]), int(t.at[ra, "lost"])) == (2, 1, 1)
    assert (int(t.at[ra, "undecided"]), int(t.at[ra, "kept_right"])) == (1, 0)
    assert (int(t.at[rb, "kept"]), int(t.at[rb, "lost"]), int(t.at[rb, "undecided"])) == (2, 0, 2)


def test_links_kept_right_are_judged_by_protein_units_with_an_interval_over_proteins(tmp_path, monkeypatch):
    """`kept_right` counts the links a route keeps with both proteins right; its share is over every link of the half,
    the units judged are the distinct protein units of the half's links (not the links), and the interval resamples
    those units, a link counted as often as both its proteins are drawn."""
    import numpy as np
    import pandas as pd

    from idtrack_reproducibility.experiments import fold as FO
    from idtrack_reproducibility.experiments.crossmodal import common as C
    from idtrack_reproducibility.experiments.crossmodal.network import edges as E

    monkeypatch.setenv("IDTRACK_CROSSMODAL_STORE", str(tmp_path))
    monkeypatch.setattr(FO, "seen", lambda experiment, path=None: frozenset())
    us = [u for u in (f"P{i}" for i in range(400)) if FO.drawn(u) == "open"][:12]
    table = "v11.0:homo_sapiens"
    C.write_tsv(pd.DataFrame({"version": ["11.0"], "organism": ["homo_sapiens"]}), C.tables("network", "tables.tsv"))
    # the route answers every protein; the last three on another gene
    lines = [dict(table=table, row=p, unit=p, fold=FO.fold(p), route="id_target", role="usual", answer=f"G{i}",
                  **{"class": "another" if i >= 9 else "right"}) for i, p in enumerate(us)]
    C.write_tsv(pd.DataFrame(lines), C.scores("x", "network", "lines.tsv.gz"))
    links = sorted({tuple(sorted((us[i], us[(i + d) % len(us)]))) for i in range(len(us)) for d in (1, 2)})
    with gzip.open(C.ensure_dir(C.raw("network", F.path("11.0", "homo_sapiens", "links"))), "wt") as fh:
        fh.write("protein1 protein2 combined_score\n")
        for p, q in links:
            fh.write(f"9606.{p} 9606.{q} 900\n")
    E.main(["x"])
    t = C.read_tsv(C.scores("x", "network", "edges.tsv"))
    r = t[(t["half"] == "open") & (t["route"] == "id_target")].iloc[0]
    right = sum(1 for p, q in links if us.index(p) < 9 and us.index(q) < 9)
    assert int(r["links"]) == len(links) and int(r["kept_right"]) == right
    assert int(r["judged_units"]) == len(us)
    assert np.isclose(float(r["kept_right_share"]), right / len(links))
    lo, hi = float(r["kept_right_low"]), float(r["kept_right_high"])
    assert 0 <= lo <= float(r["kept_right_share"]) <= hi <= 1 and lo < hi
    # the same seed gives the same interval
    E.main(["x"])
    again = C.read_tsv(C.scores("x", "network", "edges.tsv"))
    assert again.equals(t)
