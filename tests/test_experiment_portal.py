"""The portal experiment's readers and rules on small invented cases (no data needed)."""
import gzip
import hashlib

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.portal import lists as L
from idtrack_reproducibility.experiments.portal import score as S
from idtrack_reproducibility.experiments.portal import truth as T

MIGRATE = '''
import anndata as ad
DEPRECATED_FEATURE_IDS = [
    "ENSG00000000001",
    "ENSMUSG00000000002",
    "ENSRNOG00000000003",
    "FBgn0000004",
]
GENCODE_MAPPER = {
    "ENSG00000000001": "ENSG00000000009",
}
def migrate(input_file, output_file, collection_id, dataset_id):
    raise RuntimeError("never run")
'''


def test_parse_migrate_reads_the_literals_without_running_the_code():
    removed, renamed = L.parse_migrate(MIGRATE)
    assert removed == ["ENSG00000000001", "ENSMUSG00000000002", "ENSRNOG00000000003", "FBgn0000004"]
    assert renamed == {"ENSG00000000001": "ENSG00000000009"}
    assert [L.organism_of(x) for x in removed] == ["homo_sapiens", "mus_musculus", "rattus_norvegicus",
                                                   "drosophila_melanogaster"]


def test_read_reference():
    data = gzip.compress(b"ENSG00000000001,A1BG,5,3000,protein_coding\nERCC-00002,ERCC-00002,1,1061,synthetic\n")
    ref = L.read_reference(data)
    assert set(ref) == {"ENSG00000000001", "ERCC-00002"}


def test_overlap_counts_shared_bases_of_closed_intervals():
    assert T.overlap([(1, 10)], [(5, 20)]) == 6
    assert T.overlap([(1, 10), (20, 30)], [(10, 20)]) == 2
    assert T.overlap([(1, 5)], [(6, 9)]) == 0


def model(seq, strand, *ex):
    return dict(seq=seq, strand=strand, exons=list(ex), bases=sum(e - s + 1 for s, e in ex), name="", biotype="")


def test_place_one_several_partial_none():
    idx = T.PlaceIndex({"G1": model("1", "+", (100, 199)), "G2": model("1", "+", (150, 400)),
                        "G3": model("1", "-", (100, 199)), "G4": model("2", "+", (1000, 1100))})
    # half of the old model's 100 bases on the strand: G1 holds 100, G2 holds 50 -> two at half: several
    assert T.place_of(model("1", "+", (100, 199)), idx)[0] == "place_several"
    # G1 holds all 61 bases, G2 holds 11: one gene at half
    assert T.place_of(model("1", "+", (100, 160)), idx)[:2] == ("place_one", "G1")
    # one gene below half
    assert T.place_of(model("2", "+", (1090, 1300)), idx)[0] == "place_partial"
    # the other strand's gene does not count
    assert T.place_of(model("1", "-", (300, 400)), idx)[0] == "place_none"
    assert T.place_of(None, idx)[0] == "place_unknown"


def test_two_file_rule_portal_condition():
    old_genes = {"OLD": dict(seqname="1", start="10", end="90", strand="+"),
                 "KEEP": dict(seqname="1", start="200", end="300", strand="+")}
    new_genes = {"NEW": dict(seqname="1", start="10", end="90", strand="+"),
                 "KEEP": dict(seqname="1", start="200", end="300", strand="+")}
    old_tx = {"OLD": frozenset({"T1"}), "KEEP": frozenset({"T2"})}
    by_tx = {frozenset({"T1"}): ["KEEP"]}  # the old transcript set now under a gene the old pin already holds
    by_coord = {("1", "10", "90", "+"): ["NEW"]}
    got = T.two_file("OLD", old_genes, new_genes, old_tx, {}, by_tx, by_coord)
    assert got["portal"] == ("NEW", "coordinates")  # KEEP is refused: the old pin holds it
    assert got["any"][0] == "KEEP|NEW"


def test_record_class_three_tiers():
    old, new = {"A", "OLD"}, {"A", "B"}
    assert T.record_class("X", {"A"}, set(), old, new, "place_none") == ("merged_into_present", "gene")
    assert T.record_class("X", {"B"}, set(), old, new, "place_none") == ("replaced", "gene")
    assert T.record_class("X", {"A", "B"}, set(), old, new, "place_none") == ("split", "gene")
    assert T.record_class("X", set(), set(), old, new, "place_one", {"A"}) == ("tx_merged_into_present",
                                                                           "transcript_or_translation")
    assert T.record_class("X", set(), {"C"}, old, new, "place_one") == ("successor_not_in_pin", "gene")
    assert T.record_class("X", set(), set(), old, new, "place_one") == ("no_successor_place_one", "none")
    assert T.record_class("B", set(), set(), old, new, "place_one")[0] == "same_id_present"


def test_fold_follows_the_salted_hash():
    for unit in ("ENSG00000000003", "ENSMUSG00000000001"):
        odd = int(hashlib.sha256(("idtrack-fold-2026-11-30:" + unit).encode()).hexdigest()[:8], 16) % 2 == 1
        assert FO.fold(unit) == ("sealed" if odd else "open")


def test_lineage_unit_is_the_smallest_id_of_the_events_component():
    lin = T.Lineages([("ENSG3", "1", "ENSG2", "1", 1, 1.0), ("ENSG2", "1", "ENSG5", "1", 2, 1.0),
                      (None, "0", "ENSG9", "1", 1, 0.0)], {1: dict(old_release="90"), 2: dict(old_release="91")})
    assert lin.unit("ENSG5") == lin.unit("ENSG3") == "ENSG2"
    assert lin.unit("ENSG9") == "ENSG9"


def test_judge_by_place():
    row = dict(place_class="place_one", place_gene="G1")
    assert S.judge("G1", row, {"G1"}) == "right_by_place"
    assert S.judge("G2", row, {"G1"}) == "elsewhere"
    assert S.judge("G2", row, {"G1", "G2"}) == "other_gene_at_place"
    assert S.judge("", row, {"G1"}) == "lost"
    row = dict(place_class="place_several", place_gene="")
    assert S.judge("G2", row, {"G1", "G2"}) == "at_place_undecided"
    assert S.judge("", dict(place_class="place_none", place_gene=""), set()) == "none_right"


def test_wilson_interval():
    lo, hi = S.wilson(5, 10)
    assert 0.23 < lo < 0.24 and 0.76 < hi < 0.77
    assert S.wilson(0, 0) == ("", "")
