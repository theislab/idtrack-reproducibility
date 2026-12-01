"""Experiments `record` and `joins` on the invented history of conftest's truth store, with names and a transcript
history of their own (no real data, no idtrack)."""
import collections
import gzip
import os

import pytest

from idtrack_reproducibility.experiments.record import fates as FA
from idtrack_reproducibility.experiments.record import history as HI

from conftest import GENE_COLS, write_gz

A, B, C, D, F, G, B0 = ("ENSSSCG00000000001", "ENSSSCG00000000002", "ENSSSCG00000000003", "ENSSSCG00000000004",
                        "ENSSSCG00000000006", "ENSSSCG00000000007", "ENSSSCG00000000009")


@pytest.fixture
def store(truth_store):
    """conftest's history, plus: gene G at releases 1 and 2 whose transcript T7 belongs to D at release 3 (a
    transcript event T7 -> T7 in session 2, no gene event of G); names at release 3 chosen so that GA names another
    gene (F), GC names C's successor (B) and GB0 names nothing."""
    t = truth_store
    genes = {
        1: [(A, 1, "GA", "protein_coding", "1", 100, 200, "+", "primary"),
            (C, 1, "GC", "protein_coding", "1", 1000, 1200, "+", "primary"),
            (B0, 1, "GB0", "protein_coding", "2", 100, 300, "-", "primary"),
            (G, 1, "GG", "lncRNA", "4", 10, 90, "+", "primary")],
        2: [(A, 1, "GA", "protein_coding", "1", 100, 200, "+", "primary"),
            (B, 1, "GB", "protein_coding", "1", 1000, 1250, "+", "primary"),
            (B0, 1, "GB0", "protein_coding", "2", 100, 300, "-", "primary"),
            (G, 1, "GG", "lncRNA", "4", 10, 90, "+", "primary")],
        3: [(B, 2, "GC", "protein_coding", "1", 1000, 1250, "+", "primary"),
            (D, 1, "GX", "protein_coding", "1", 100, 180, "+", "primary"),
            (F, 1, "GA", "protein_coding", "3", 5, 50, "+", "primary")],
    }
    for r, rows in genes.items():
        write_gz(str(t / "gtf" / f"genes_{r}.tsv.gz"), GENE_COLS, rows)
    tx_cols = ["transcript_id", "transcript_version", "gene_id", "protein_id", "protein_version", "region"]
    write_gz(str(t / "gtf" / "tx_1.tsv.gz"), tx_cols, [("ENSSSCT00000000007", 1, G, "", "", "primary")])
    write_gz(str(t / "gtf" / "tx_2.tsv.gz"), tx_cols, [("ENSSSCT00000000007", 1, G, "", "", "primary")])
    write_gz(str(t / "gtf" / "tx_3.tsv.gz"), tx_cols, [("ENSSSCT00000000007", 2, D, "", "", "primary")])
    p = t / "core" / "sus_scrofa_core_3_1.stable_id_event.txt.gz"
    with gzip.open(p, "rt") as fh:
        rows = [line.rstrip("\n").split("\t") for line in fh]
    rows.append(["ENSSSCT00000000007", "1", "ENSSSCT00000000007", "2", "2", "transcript", "1.0"])
    write_gz(str(p), None, rows)
    return t


@pytest.fixture
def hist(store):
    return HI.History("sus_scrofa", 3)


def test_name_classes():
    assert HI.name_class("TP53") == "named"
    assert HI.name_class("AC012345.1") == "placeholder"
    assert HI.name_class("RP11-34P13.7") == "placeholder"
    assert HI.name_class("Gm12345") == "placeholder" and HI.name_class("1700001C19Rik") == "placeholder"
    assert HI.name_class("LOC100287102") == "placeholder"
    assert HI.name_class("NP_071745.1") == "placeholder" and HI.name_class("Q8N507_HUMAN") == "placeholder"
    assert HI.name_class("AC016722.4.1") == "placeholder" and HI.name_class("AB019438.1-6") == "placeholder"
    assert HI.name_class("CTB-51A17.1.1") == "placeholder" and HI.name_class("SNORD94.1") == "named"
    assert HI.name_class("MGI:1914127") == "placeholder"
    assert HI.name_class("H2AC11") == "named" and HI.name_class("Y_RNA") == "named"
    assert HI.name_class("MIR96") == "named" and HI.name_class("C3orf23") == "named"
    assert HI.name_class("") == "unnamed" and HI.name_class("ENSG00000141510") == "unnamed"
    assert HI.name_class("HLA-A") == "named" and HI.name_class("NKX2-1") == "named"


def test_the_fold_is_the_lineage_s_smallest_id(hist):
    from idtrack_reproducibility.experiments import fold as FO
    assert hist.fold(F) == FO.fold(min([A, B, C, D, F, B0])) == hist.fold(A)
    assert hist.fold(G) == FO.fold(G)  # an id that no recorded link joins is its own unit


def test_biotype_groups_and_vendor_filter():
    assert HI.biotype_group("protein_coding") == "protein_coding"
    assert HI.biotype_group("lincRNA") == "lncRNA" and HI.biotype_group("IG_V_pseudogene") == "pseudogene"
    assert "lncRNA" in HI.VENDOR_KEEP and "processed_pseudogene" not in HI.VENDOR_KEEP


def test_places_overlap():
    pl = HI.Places({"x": dict(seqname="1", strand="+", start="100", end="200"),
                    "y": dict(seqname="1", strand="-", start="150", end="160"),
                    "z": dict(seqname="1", strand="+", start="10", end="5000")})
    assert sorted(pl.overlapping("1", 190, 300, "+")) == ["x", "z"]
    assert pl.overlapping("2", 1, 10, "+") == []


def test_id_fates_three_tiers(hist):
    rows, cont = FA.id_fates(hist, 1)
    fate = {r["gene_id"]: r["fate"] for r in rows}
    assert fate[A] == "replaced_split"           # A -> B and D in session 2, no self event
    assert fate[C] == "replaced_merged"          # C -> B, which A also reaches
    assert fate[B0] == "replaced_one_to_one"     # B0 -> F
    assert fate[G] == "replaced_by_transcript_record"  # only its transcript continues, under D
    assert cont[G] == {D}
    assert {r["fold"] for r in rows} <= {"open", "sealed"}


def test_symbol_fates_apart(hist):
    _, cont = FA.id_fates(hist, 1)
    fate = {r["symbol"]: r["fate"] for r in FA.symbol_fates(hist, 1, cont)}
    assert fate["GA"] == "reassigned"   # A lives on as B and D; GA names F today
    assert fate["GC"] == "same_gene"    # C became B, which is GC today
    assert fate["GB0"] == "renamed"     # B0 became F, GB0 names nothing today


def test_out_dir_under_root(data_root):
    p = HI.out_dir("record", "x")
    assert os.path.isdir(p) and p.startswith(str(data_root))


def test_haplotype_genes_of_the_main_file_are_not_primary(store):
    rows = [(B, 2, "GC", "protein_coding", "1", 1000, 1250, "+", "primary"),
            ("ENSSSCG00000000008", 1, "GH", "protein_coding", "CHR_TEST", 1, 50, "+", "primary")]
    write_gz(str(store / "gtf" / "genes_3.tsv.gz"), GENE_COLS, rows)
    os.makedirs(store / "exceptions", exist_ok=True)
    with open(store / "exceptions" / "3.tsv", "w") as fo:
        fo.write("seqname\tstart\tend\ttype\tref_seqname\tref_start\tref_end\tori\tseq_length\tref_length\tfrom_release\n")
        fo.write("CHR_TEST\t1\t100\tHAP\t1\t1\t100\t1\t100\t1000\t3\n")
    h = HI.History("sus_scrofa", 3)
    assert h.primary[3] == {B}
    assert h.region_class("ENSSSCG00000000008", 3) == "hap"


def test_census_and_churn_write_their_tables(hist):
    from idtrack_reproducibility.experiments.record import census as CE
    from idtrack_reproducibility.experiments.record import churn as CH
    CE.run(hist, log=lambda m: None)
    CH.run(hist, HI.Studied(hist, pubs={}), log=lambda m: None)
    d = HI.out_dir("record", "sus_scrofa")
    for f in ("census_symbols.tsv.gz", "genes_per_symbol.tsv", "symbols_per_gene.tsv", "extremes.tsv",
              "churn_genes.tsv.gz", "churn_strata.tsv"):
        assert os.path.exists(os.path.join(d, f))
    assert hist.lineages().find(F) == A  # one lineage joins A, B, C, D, B0 and F by recorded links


def test_contradictions_list_their_examples_in_the_order_of_the_ids(hist):
    """The examples of a class are the first ids in order, whatever the order of a set of ids in this process."""
    from idtrack_reproducibility.experiments.record import events as EV
    p, r = hist.rels[0], hist.rels[1]
    assert hist.assembly.get(p) == hist.assembly.get(r)
    ids = [f"ENSSSCG0000000{9000 + i}" for i in range(40)]
    for x in ids:
        row = dict(seqname="1", strand="+", start=1, end=2, gene_version="1", gene_biotype="protein_coding")
        hist.genes[p][x] = dict(row)
        hist.genes[r][x] = dict(row, seqname="2")
        hist.primary[p].add(x)
        hist.primary[r].add(x)
    found = EV.contradictions(hist, [])
    got = [x for x, _ in found["chromosome_changed_same_assembly"]]
    assert got == sorted(got) and set(ids) <= set(got)
