"""The sequence experiment: the alignment's reading (PAF, CIGAR, acceptance, equal copies), the instrument's classes
and pair verdicts, the biotype groups, the nearest neighbour of a control, the FASTA headers, the store's listing,
the scoring's bins and correction; on invented alignments, models and files (no data root, no aligner)."""
import gzip
import os
import re

import pytest

from idtrack_reproducibility.experiments.sequence import fasta as FA
from idtrack_reproducibility.experiments.sequence import instrument as I
from idtrack_reproducibility.experiments.sequence import score as SC
from idtrack_reproducibility.experiments.sequence import store as S
from idtrack_reproducibility.experiments.sequence import units as U
from idtrack_reproducibility.families.d import place as P

TH, SHA = I.thresholds()


def paf(q="1:T1", qlen=100, qs=0, qe=100, strand="+", t="1", ts=999, te=None, match=100, cols=100, tp="P", score=100,
        cigar="100M"):
    te = te if te is not None else ts + sum(int(n) for n, op in _ops(cigar) if op in "MDN=X")
    f = [q, qlen, qs, qe, strand, t, 10 ** 8, ts, te, match, cols, 60, f"tp:A:{tp}", f"AS:i:{score}", f"cg:Z:{cigar}"]
    return I.parse_paf("\t".join(map(str, f)))


def _ops(cigar):
    import re
    return re.findall(r"(\d+)([MIDN=X])", cigar)


def models(genes, tmp_path, name="m.tsv.gz"):
    """Gene models of invented genes: gene -> (strand, merged exons) on sequence 1."""
    p = tmp_path / name
    with gzip.open(p, "wt") as fo:
        fo.write("\t".join(["gene_id", "gene_version", "gene_name", "gene_biotype", "seqname", "strand", "start", "end",
                            "bases", "exons", "places"]) + "\n")
        for g, (strand, ex) in genes.items():
            fo.write("\t".join(map(str, [g, 1, g, "protein_coding", "1", strand, ex[0][0], ex[-1][1],
                                         sum(e - s + 1 for s, e in ex), ",".join(f"{s}-{e}" for s, e in ex),
                                         f"1:{strand}"])) + "\n")
    return P.Models("x", 1, path=str(p))


def test_blocks_split_at_introns_and_keep_deletions():
    a = paf(cigar="50M1000N20M2D28M", qlen=98, qe=98, match=98, cols=100)
    assert I.blocks(a) == [(1000, 1049), (2050, 2099)]
    assert I.identity(a) == pytest.approx(0.98)
    assert I.query_cover(a) == 1.0


def test_insertions_do_not_move_the_genome():
    a = paf(cigar="40M5I40M", qlen=85, qe=85)
    assert I.blocks(a) == [(1000, 1079)]


def test_acceptance_needs_identity_and_cover():
    assert I.accepted(paf(), TH)
    assert not I.accepted(paf(match=90), TH)  # 0.90 identity
    assert not I.accepted(paf(qlen=200), TH)  # half of the transcript


def test_equal_copy_elsewhere_but_not_an_overlapping_secondary():
    p = paf(score=100)
    copy = paf(t="2", tp="S", score=100)
    weaker = paf(t="3", tp="S", score=90)
    overlapping = paf(tp="S", ts=1010, score=100)
    prim, eq = I.transcript_alignment([p, copy, weaker, overlapping], TH)
    assert prim is p
    assert eq == [copy]


def test_a_rejected_primary_makes_the_transcript_unaligned():
    prim, eq = I.transcript_alignment([paf(match=50), paf(t="2", tp="S")], TH)
    assert prim is None and eq == []


@pytest.mark.parametrize("hits,total,gene_bases,want", [
    ({}, 100, {}, ("none", [])),
    ({"A": 80}, 100, {"A": 100}, ("one", ["A"])),
    ({"A": 30}, 100, {"A": 30}, ("below_share", [])),
    ({"A": 80, "B": 10}, 100, {"A": 100, "B": 500}, ("dominant", ["A"])),   # by shares
    ({"A": 60, "B": 50}, 100, {"A": 1000, "B": 60}, ("several", [])),       # neither rule: the first shares half of 1000
    ({"A": 60, "B": 50}, 100, {"A": 70, "B": 1000}, ("dominant", ["A"])),   # mutual: A holds half and is held by half
    ({"A": 50, "B": 50}, 100, {"A": 50, "B": 50}, ("several", [])),
    ({"A": 5}, 0, {}, ("unaligned", [])),
])
def test_classes(hits, total, gene_bases, want):
    assert I.classify(hits, total, gene_bases, TH) == want


def test_gene_evidence_and_pair_verdicts(tmp_path):
    m = models({"NEW": ("+", [(1000, 1099)]), "NEIGH": ("+", [(5000, 5100)]), "MINUS": ("-", [(1000, 1099)])},
               tmp_path)
    ev = I.gene_evidence({"T1": [paf()], "T2": []}, m, TH, target_sha={"s1": {"NEW"}}, tx_sha={"T1": "s1"})
    assert ev["cls"] == "one" and ev["named"] == ["NEW"]
    assert ev["n_transcripts"] == 2 and ev["n_aligned"] == 1
    assert ev["identical"] == ["NEW"]
    assert "MINUS" not in ev["hits"]  # the other strand holds nothing
    assert I.judge_pair(ev, "NEW", TH) == "same"
    assert I.judge_pair(ev, "NEIGH", TH) == "elsewhere"
    none = I.gene_evidence({"T1": [paf(ts=20000)]}, m, TH)
    assert none["cls"] == "none" and I.judge_pair(none, "NEW", TH) == "no_gene"
    gone = I.gene_evidence({"T1": []}, m, TH)
    assert gone["cls"] == "unaligned" and I.judge_pair(gone, "NEW", TH) == "unaligned"
    assert I.gene_evidence({}, m, TH)["cls"] == "no_sequence"


def test_part_and_touch(tmp_path):
    # the old gene's 100 aligned bases: A holds 70 (named), B 25 (a quarter: part), C 5 of its own 1,000 (touch)
    m = models({"A": ("+", [(1000, 1069)]), "B": ("+", [(1070, 1094)]), "C": ("+", [(1095, 1099), (3000, 3994)])},
               tmp_path)
    ev = I.gene_evidence({"T1": [paf()]}, m, TH)
    assert ev["cls"] == "dominant" and ev["named"] == ["A"]
    assert [I.judge_pair(ev, g, TH) for g in ("A", "B", "C")] == ["same", "part", "touch"]


def test_multicopy(tmp_path):
    m = models({"A": ("+", [(1000, 1099)])}, tmp_path)
    ev = I.gene_evidence({"T1": [paf(), paf(t="2", tp="S")]}, m, TH)
    assert ev["multicopy"] and ev["n_equal"] == 1 and ev["copy_genes"] == ["A"]


def test_groups():
    assert U.group("protein_coding") == "protein_coding"
    assert U.group("processed_pseudogene") == "pseudogene"
    assert U.group("IG_V_pseudogene") == "ig_tr"
    assert U.group("lincRNA") == U.group("lncRNA") == "lncrna"
    assert U.group("miRNA") == U.group("Mt_tRNA") == "small_rna"
    assert U.group("rRNA_pseudogene") == "small_rna"
    assert U.group("TEC") == "other"


def test_nearest_neighbour_shares_no_exon(tmp_path):
    m = models({"G": ("+", [(1000, 1100)]), "IN": ("-", [(1050, 1060)]), "NEAR": ("-", [(1200, 1300)]),
                "FAR": ("+", [(5000, 5100)])}, tmp_path)
    assert U.nearest(m, "G") == "NEAR"  # IN shares exon bases on the other strand
    assert U.nearest(m, "FAR") == "NEAR"


def test_fasta_headers():
    h = FA.parse_header("ENST00000456328.2 cdna chromosome:GRCh38:1:11869:14409:1 gene:ENSG00000290825.1 "
                        "gene_biotype:lncRNA transcript_biotype:lncRNA gene_symbol:DDX11L2")
    assert (h["transcript_id"], h["transcript_version"], h["gene_id"], h["gene_version"]) == \
        ("ENST00000456328", "2", "ENSG00000290825", "1")
    assert (h["seqname"], h["start"], h["strand"], h["gene_biotype"]) == ("1", "11869", "+", "lncRNA")
    old = FA.parse_header("ENST00000415118 havana_ig_gene:known chromosome:GRCh37:14:22907539:22907546:-1 "
                          "gene:ENSG00000223997 gene_biotype:TR_D_gene transcript_biotype:TR_D_gene")
    assert (old["transcript_version"], old["gene_id"], old["strand"]) == ("", "ENSG00000223997", "-")


def test_listing_of_the_ftp_table():
    row = ('<tr><td valign="top"><img src="/icons/compressed.gif" alt="[   ]"></td><td><a href="X.cdna.all.fa.gz">'
           'X.cdna.all.fa.gz</a></td><td align="right">2025-07-09 13:31  </td><td align="right">113M</td></tr>'
           '<tr><td><a href="dna/">dna/</a></td><td align="right">2025-07-09 13:31  </td><td align="right">  - </td></tr>')
    got = S.LISTING_ROW.findall(row)
    assert got == [("X.cdna.all.fa.gz", "2025-07-09 13:31", "113M"), ("dna/", "2025-07-09 13:31", "-")]
    assert S.path_of(S.HOST + "release-115/fasta/x/") == "release-115/fasta/x/index.html"


def test_store_never_fetches_twice(tmp_path, monkeypatch):
    monkeypatch.setattr(S, "raw_dir", lambda: str(tmp_path))
    rel = "release-1/a.txt"
    (tmp_path / "release-1").mkdir()
    (tmp_path / rel).write_text("x")
    monkeypatch.setitem(S.NETWORK, "allowed", False)  # asking the network would stop the step
    # a file under its name without its row (a run stopped between them) is recorded from its bytes, not asked again
    assert S.fetch(S.HOST + rel) == str(tmp_path / rel)
    assert S.read_index()[rel]["check"] == "recovered: indexed from the stored file"
    assert S.fetch(S.HOST + rel) == str(tmp_path / rel) and len(S.read_index()) == 1


def test_score_bins_and_correction():
    assert SC.score_bin("0.3") == "[0,0.5)"
    assert SC.score_bin("1") == "[0.99,1]"
    assert SC.score_bin("") == "unscored"
    assert SC.rogan_gladen(0.9, 0.95, 1.0) == pytest.approx(0.9474, abs=1e-4)
    assert SC.rogan_gladen(0.9, 0.5, 0.5) == ""


def test_copies_in_two_genes_name_neither(tmp_path):
    # the transcript aligns equally well to A (made primary) and to B: the sequence cannot tell them apart
    m = models({"A": ("+", [(1000, 1099)]), "B": ("+", [(9000, 9099)])}, tmp_path)
    ev = I.gene_evidence({"T1": [paf(), paf(tp="S", ts=8999)]}, m, TH)
    assert ev["cls"] == "copies" and ev["named"] == [] and ev["copy_genes"] == ["A", "B"]
    assert I.judge_pair(ev, "A", TH) == I.judge_pair(ev, "B", TH) == "copy"


def test_fold_by_the_salted_hash():
    assert U.fold("ENSSSCG00000000639") == "sealed"
    assert U.fold("ENSG00000112096") == "open"


def test_second_tier_follows_transcripts_to_another_gene():
    class Truth:
        rels = [1, 2]

        def sessions_between(self, a, b):
            return [7]

    t = object.__new__(U.SecondTier)
    t.T = Truth()
    t.succ = {7: {"TX1": {"TX9"}, "P1": {"P1"}}}
    t.tx = {1: {"TX1": "OLD", "P1": "OLD", "TX2": "OTHER"}, 2: {"TX9": "NEW", "P1": "NEW2"}}
    assert t.successors("OLD", 1) == (2, {"NEW", "NEW2"})
    assert t.successors("OTHER", 1) == (2, set())


def test_built_transcript_joins_exons_and_reverses_the_minus_strand():
    from idtrack_reproducibility.experiments.sequence import genomic as GN
    genome = {"1": "AACCGGTTAC"}
    plus = dict(seq="1", strand="+", exons=[(7, 8), (1, 2)])
    minus = dict(seq="1", strand="-", exons=[(1, 4)])
    assert GN.build(plus, genome) == "AATT"
    assert GN.build(minus, genome) == "GGTT"
    assert GN.build(dict(seq="2", strand="+", exons=[(1, 2)]), genome) is None


class _Step:
    def __init__(self, kind, reason="", weight=None):
        self.kind, self.reason, self.weight = kind, reason, weight
        self.source = self.target = "G"
        self.old_release = self.new_release = 100
        self.splits = self.merges = 0
        self.places = None


class _Cand02:
    """A candidate of IDTrack 0.2.0: no ranking fields, a route."""

    def __init__(self, path, route):
        self.gene, self.target, self.best, self.path, self.final_path = "G2.1", "G2.1", True, path, ()
        self.route = route
        self.final_confidence, self.display_name, self.display_rank = 0, False, 2


def test_a_candidate_of_0_2_is_stored_without_the_fields_0_2_removed():
    """The stored candidate holds what 0.2.0 states: bridges and history steps counted from the explained path, its
    route; no field of 0.1's ranking. A candidate resting on an inference is an inferred answer, a bridge or not.
    Fails if a removed field is read (an AttributeError on 0.2.0) or a place inference is called recorded."""
    from idtrack_reproducibility.experiments.sequence import answers as SA
    steps = [_Step("entry"), _Step("history", weight=0.9), _Step("same_coordinates"), _Step("final")]
    c = SA._candidate(_Cand02((0, 1, 2), "inferred"), steps)
    assert (c["bridges"], c["history_steps"], c["route"], c["kinds"]) == (0, 1, "inferred",
                                                                           ["entry", "history", "same_coordinates"])
    assert not {"score", "unscored", "own_version", "entry_support", "same_as_query", "annotation"} & set(c)
    assert SC.inferred(c) and not SC.inferred(dict(c, route="gene_record"))
    assert SC.inferred(dict(bridges=1)) and not SC.inferred(dict(bridges=0, score=1.0))


def test_one_rule_for_every_route():
    assert SC.outcome(dict(walk_n=1, walk_verdict="same"), "walk") == "exact"
    assert SC.outcome(dict(walk_n=3, walk_verdict="same"), "walk") == "includes"
    assert SC.outcome(dict(walk_n=1, walk_verdict="part"), "walk") == "part"
    assert SC.outcome(dict(walk_n=1, walk_verdict="elsewhere"), "walk") == "wrong"
    assert SC.outcome(dict(walk_n=0, walk_verdict="no_answer"), "walk") == "none"


def test_paired_difference_on_the_same_lines():
    rows = [dict(lineage=f"L{i}", idtrack_n=1, idtrack_verdict="same", walk_n=1 if i % 2 else 0,
                 walk_verdict="same" if i % 2 else "no_answer") for i in range(10)]
    pa, pb, d, lo, hi = SC.paired_boot(rows, "idtrack", "walk", lambda o: o == "exact")
    assert (pa, pb, d) == (1.0, 0.5, 0.5) and lo <= 0.5 <= hi


def test_fasta_header_ignores_the_description():
    h = FA.parse_header("ENSMFAT00000000035.1 cdna chromosome:Macaca_fascicularis_5.0:18:76101:163441:1 "
                        "gene:ENSMFAG00000040727.1 gene_biotype:protein_coding transcript_biotype:protein_coding "
                        "gene_symbol:PARD6G description:par-6 family [Source:NCBI gene (formerly Entrezgene);Acc:1]")
    assert (h["gene_id"], h["gene_version"], h["seqname"]) == ("ENSMFAG00000040727", "1", "18")


def test_region_from_the_assembly_exceptions(monkeypatch):
    pr = object.__new__(SC.Products)
    pr.org = "x"
    pr._genes = {1: {"HAP": dict(region="primary", seqname="HSCHR6_MHC_COX", start="10", end="20"),
                     "PARY": dict(region="primary", seqname="Y", start="100", end="200"),
                     "REF": dict(region="primary", seqname="6", start="10", end="20"),
                     "PATCH": dict(region="patch", seqname="HG1_PATCH", start="1", end="2")}}
    pr._exc = {1: [dict(seqname="HSCHR6_MHC_COX", type="HAP", start="1", end="9"),
                   dict(seqname="Y", type="PAR", start="50", end="300")]}
    assert [pr.region(g, 1) for g in ("HAP", "PARY", "REF", "PATCH", "NONE")] == \
        ["haplotype_or_patch", "par", "primary", "patch", ""]


def test_what_the_old_model_was():
    from idtrack_reproducibility.experiments.sequence import summary as SU

    share = TH["gene"]["min_share"]
    assert SU.kind_of("G", {"G"}, 10, 1000, share) == "identical_transcript"  # identical comes first
    assert SU.kind_of("G", {"H"}, 100, 1000, share) == "within_larger_gene"
    assert SU.kind_of("G", set(), 600, 1000, share) == "like_extent"
    with pytest.raises(ValueError):
        SU.kind_of("G", set(), 600, 0, share)


def test_where_a_successor_lies_from_the_aligned_place():
    from idtrack_reproducibility.experiments.sequence import summary as SU

    places = SU._places("1:+:1000-2000;2:-:50-60")
    assert places == [("1", 1000, 2000), ("2", 50, 60)]
    gene = lambda s, a, b: dict(seqname=s, start=str(a), end=str(b))  # noqa: E731
    assert SU.distance_class(gene("1", 1500, 3000), places) == "overlap"
    assert SU.distance_class(gene("1", 52_000, 53_000), places) == "within_100kb"
    assert SU.distance_class(gene("2", 900_000, 900_100), places) == "within_1mb"
    assert SU.distance_class(gene("1", 5_000_000, 5_000_100), places) == "farther"
    assert SU.distance_class(gene("X", 1, 2), places) == "other_sequence"
    assert SU.distance_class(None, places) == "no_place" and SU.distance_class(gene("1", 1, 2), []) == "no_place"
    assert [SU.seq_part(c) for c in ("one", "dominant", "copies", "none", "several", "below_share", "unaligned")] == \
        ["named", "named", "copies", "none", "unclear", "unclear", "abstains"]


def _line(i, seq_class="one", fold="open", route="inferred", n=1, verdict="same", place_n=1, place_verdict="same",
          record="none", change="across", release="75"):
    """An invented line of `answers.tsv`; its lineage is `O<i>` on the open half and `S<i>` on the sealed one (`_fold`
    makes the fold read the first letter)."""
    return dict(gene_id=f"G{i}", release=release, lineage=("S" if fold == "sealed" else "O") + str(i), fold=fold,
                change=change, region="primary", group="protein_coding", gene_biotype="protein_coding",
                seq_named_biotype="protein_coding",
                record=record, seq_class=seq_class, seq_named="" if seq_class == "none" else f"N{i}",
                idtrack_route=route if n else "none", idtrack_n=str(n), idtrack_verdict=verdict if n else "no_answer",
                place_rule_n=str(place_n), place_rule_verdict=place_verdict if place_n else "no_answer",
                walk_n="0", tier2_n="0", symbol_n="0", history_n="0")


def _fold(monkeypatch, seen=()):
    from idtrack_reproducibility.experiments import fold as FO
    monkeypatch.setattr(FO, "fold", lambda u, salt=FO.SALT: "sealed" if u.startswith("S") else "open")
    monkeypatch.setattr(FO, "seen", lambda experiment, path=None: frozenset(seen))


def _lines():
    return ([_line(i) for i in range(6)] + [_line(6, n=2), _line(7, verdict="part"), _line(8, verdict="elsewhere"),
                                           _line(9, n=0), _line(10, fold="sealed", verdict="elsewhere"),
                                           _line(11, fold="sealed"), _line(12, fold="sealed", release="74")]
            + [_line(20 + i, seq_class="none", n=0, place_n=0) for i in range(3)]
            + [_line(30, seq_class="none", verdict="no_gene", place_n=0)]
            + [_line(40, record="gene")])


def test_precision_where_the_record_ends(monkeypatch):
    from idtrack_reproducibility.experiments.sequence import summary as SU

    _fold(monkeypatch, seen=("S12",))
    rows = _lines()
    monkeypatch.setattr(SU, "_read", lambda org, label, name: [dict(r) for r in rows])
    out = {(r["scope"], r["fold"]): r for r in SU.precision("x", "v", {"S11"}, "75")}
    op = out[("all", "open")]
    # the open half's ten lines with one gene: nine answered by an inferred link, one silent
    assert (op["one_gene"], op["idtrack_answers_inferred"], op["idtrack_silent_one_gene"]) == (10, 9, 1)
    assert (op["idtrack_exact"], op["idtrack_includes"], op["idtrack_part"], op["idtrack_other_gene"]) == (6, 1, 1, 1)
    assert op["idtrack_exact_share"] == round(6 / 9, 4) and op["one_gene_units"] == 10
    # where the sequence finds no gene, IDTrack answers one of four
    assert (op["idtrack_silent"], op["idtrack_silent_of"]) == (3, 4)
    # the rule on gene models on the lines of the half: ten answers, all the gene
    assert (op["place_answers"], op["place_exact"]) == (10, 10)
    # the sealed half leaves out the unit seen (S12); the stricter row also S11; both is open and sealed
    se, st, bo = out[("all", "sealed")], out[("all", "sealed_strict")], out[("all", "both")]
    assert (se["one_gene"], se["left_out"], se["idtrack_other_gene"], se["idtrack_exact"]) == (2, 1, 1, 1)
    assert (st["one_gene"], st["strict_left_out"], st["idtrack_exact"]) == (1, 1, 0)
    assert (bo["one_gene"], bo["place_answers"], bo["left_out"]) == (12, 12, 1)
    # the last step into the target: the lines whose last release is 75
    assert out[("last_step", "both")]["one_gene"] == 12 and out[("last_step", "sealed")]["one_gene"] == 2
    counts = {(r["scope"], r["fold"]): r for r in SU.counts("x", "v", {"S11"}, "75")}
    c = counts[("all", "open")]
    assert (c["retired_primary"], c["record_gene"], c["record_none"], c["record_none_one_gene"]) == (15, 1, 14, 10)
    assert (c["idtrack_inferred_exact"], c["idtrack_inferred_includes"], c["units"]) == (6, 1, 15)
    assert counts[("all", "both")]["retired_primary"] == 17 and counts[("all", "sealed")]["left_out"] == 1
    assert counts[("last_step", "both")]["retired_primary"] == 17


def test_one_rule_of_reaching_the_gene_where_the_record_ends(monkeypatch, tmp_path):
    """IDTrack and the rule on gene models reach the sequence's gene by one rule: exactly that gene; an answer that
    holds it among others is `includes`, for either route."""
    import csv

    from idtrack_reproducibility.experiments.sequence import summary as SU

    _fold(monkeypatch)
    # the open half's ten lines with one gene: six exact, one tie of two genes holding it, part, elsewhere, nothing;
    # a tie of the rule on gene models (not one of its classes) is read the same way
    rows = _lines() + [_line(50, n=2, place_n=2)]
    monkeypatch.setattr(SU, "_read", lambda org, label, name: [dict(r) for r in rows])
    op = {(r["scope"], r["fold"]): r for r in SU.record_ends("x", "v", set(), "75")[0]}[("all", "open")]
    assert (op["idtrack_reaches"], op["idtrack_reaches_of"]) == (round(6 / 11, 4), 11)
    assert op["idtrack_includes"] == round(2 / 11, 4) and op["place_includes"] == round(1 / 11, 4)
    assert op["place_reaches"] == round(10 / 11, 4)
    assert sum(op[f"idtrack_{k}"] for k in ("reaches", "includes", "part", "copy", "other_gene", "nothing")) == \
        pytest.approx(1, abs=1e-3)
    a = dict(idtrack_n=2, idtrack_verdict="same", place_rule_n=2, place_rule_verdict="same")
    assert SC.reaches(a, "idtrack") is SC.reaches(a, "place_rule") is False
    assert SC.reaches(dict(a, idtrack_n=1), "idtrack") and SC.reaches(dict(a, place_rule_n=1), "place_rule")
    monkeypatch.setattr(SC, "scores_dir", lambda org: str(tmp_path))
    lines = [dict(r, release=int(r["release"]), idtrack_n=int(r["idtrack_n"]), place_rule_n=int(r["place_rule_n"]),
                  walk_n=0, tier2_n=0, symbol_n=0, history_n=0, idtrack_tie=0) for r in rows]
    SC.headlines("homo_sapiens", [], lines, set(), 75)
    with open(tmp_path / "headlines.tsv") as fh:
        got = {r["name"]: r for r in csv.DictReader(fh, delimiter="\t")
               if r["fold"] == "open" and r["scope"] == "all" and r["region"] == "primary"}
    assert (got["idtrack_reaches_gene_where_record_ends"]["k"], got["place_rule_reaches_gene_where_record_ends"]["k"]) \
        == ("6", "10")


def test_the_summaries_publish_no_held_out_row_of_idtrack(monkeypatch):
    from idtrack_reproducibility.experiments import fold as FO
    from idtrack_reproducibility.experiments import stricter as ST
    from idtrack_reproducibility.experiments.sequence import summary as SU

    _fold(monkeypatch)
    rows = _lines()
    monkeypatch.setattr(SU, "_read", lambda org, label, name: [dict(r) for r in rows])
    for org in ("homo_sapiens", "an_organism_nothing_was_developed_on"):
        for table in (SU.counts(org, "v", set(), "75"), SU.precision(org, "v", set(), "75"),
                      SU.record_ends(org, "v", set(), "75")[0]):
            assert {r["fold"] for r in table} == set(ST.HALVES)
            pub, sealed = ST.split(table, columns=SU.of_idtrack)
            held = {r["fold"] for r in table if FO.held_out(r["fold"], org)}
            assert {r["fold"] for r in sealed} == held
            for r in pub:
                values = [v for k, v in r.items() if SU.of_idtrack(k)]
                assert (all(v == "" for v in values) if r["fold"] in held else any(v != "" for v in values))
                assert r["retired_primary" if "retired_primary" in r else "fold"] != ""
            assert len(pub) == len(table)
        pub, _ = ST.split(SU.counts(org, "v", set(), "75"), columns=SU.of_idtrack)
        assert ({r["fold"] for r in pub if r["idtrack_inferred_exact"] != ""} ==
                ({"open"} if FO.developed_on(org) else set()))
        assert {r["fold"] for r in pub if r["record_none"] != ""} == set(ST.HALVES)


def test_the_scores_write_three_halves_and_their_sealed_twins(monkeypatch, tmp_path):
    import csv
    _fold(monkeypatch, seen=("S12",))
    monkeypatch.setattr(SC, "scores_dir", lambda org: str(tmp_path))
    rows = [dict(r, release=int(r["release"]), idtrack_n=int(r["idtrack_n"]), place_rule_n=int(r["place_rule_n"]),
                 walk_n=0, tier2_n=0, symbol_n=0, history_n=0, idtrack_tie=0) for r in _lines()]
    SC.paired("homo_sapiens", rows, {"S11"}, 75)
    SC.headlines("homo_sapiens", [], rows, {"S11"}, 75)

    def read(name):
        with open(tmp_path / name) as fh:
            return list(csv.DictReader(fh, delimiter="\t"))
    for name in ("paired", "headlines"):
        pub, sealed = read(f"{name}.tsv"), read(f"{name}_sealed.tsv")
        assert {r["fold"] for r in sealed} == {"sealed", "both", "sealed_strict"}
        mine = [r for r in pub if name == "paired" or r["of_idtrack"] == "1"]
        assert mine and {r["fold"] for r in mine} == {"open"}
    paired = read("paired_sealed.tsv")
    cell = [r for r in paired if r["fold"] == "sealed" and r["region"] == "primary" and r["change"] == "all"
            and r["lines"] == "all" and r["other"] == "walk" and r["measure"] == "exact"][0]
    assert (cell["n"], cell["units"], cell["left_out"]) == ("2", "2", "1")
    head = [r for r in read("headlines.tsv") if r["of_idtrack"] == "0"]
    assert {r["fold"] for r in head} == set(SC.ST.HALVES)


def test_the_score_steps_declare_every_file_the_score_writes():
    """Every file `score.run` writes into its scores folder is declared by each step that runs it: `score` and
    `score_no_harness` in the primary tree, `score_ensembl` in the tree of Ensembl's thresholds; the undetermined
    lines only where the harness's run is given."""
    import inspect

    from idtrack_reproducibility.experiments.sequence import steps as SS

    src = inspect.getsource(SC)
    written = set(re.findall(r'_write\(os\.path\.join\(scores_dir\(org\), "([\w.]+)"\)', src))
    halves = set(re.findall(r'write_halves\(org, "([\w.]+)"', src))
    written |= halves | {os.path.basename(SC.ST.sealed_name(n)) for n in halves}
    assert {"controls.tsv", "links.tsv", "place_vs_sequence.tsv", "headlines_sealed.tsv"} <= written
    steps = {s.name: s for s in SS.STEPS}
    for name, tree, harness in (("score", "scores_{label}", True), ("score_no_harness", "scores_{label}", False),
                                ("score_ensembl", "thresholds_ensembl/scores_{label}", False)):
        want = {f"{SS.P}/{tree}/{f}" for f in written if harness or f != "undetermined.tsv"}
        assert set(steps[name].writes) == want, (name, sorted(want ^ set(steps[name].writes)))


def test_the_evaluations_and_the_harness_score_declare_every_file_they_write():
    """Both evaluations declare the three files `pipeline.step_evaluate` writes into their results folder (the primary
    tree; `thresholds_ensembl/`), and `harness_score` every file the scorer writes into the run folder: the scored
    partitions with their counts, the reports and the lists of `families.report`, and the run's record."""
    import inspect

    from idtrack_reproducibility.experiments.sequence import pipeline as PL
    from idtrack_reproducibility.experiments.sequence import steps as SS
    from idtrack_reproducibility.families import report as RP
    from idtrack_reproducibility.families import scorer as SR

    src = inspect.getsource(PL.step_evaluate)
    made = set(re.findall(r'os\.path\.join\(results\(org\), "([\w.]+)"\)', src))
    assert made == {"sequence.tsv.gz", "place.tsv.gz", "product.json"}
    steps = {s.name: s for s in SS.STEPS}
    for name, tree in (("evaluate", SS.P), ("evaluate_ensembl", f"{SS.P}/thresholds_ensembl")):
        assert set(steps[name].writes) == {f"{tree}/{f}" for f in made}, name
    scorer = inspect.getsource(SR)
    assert 'f"part_{part}_of_{nparts}.parquet"' in scorer and 'f"part_{p}_of_{n}.json"' in scorer
    want = {f"{SS.H}/outcomes/*.parquet", f"{SS.H}/outcomes/*.json", f"{SS.H}/run.json", f"{SS.H}/scores.tsv",
            f"{SS.H}/report.tsv"} | {f"{SS.H}/{f}" for _, f, _ in RP.LISTS}
    assert set(steps["harness_score"].writes) == want, sorted(want ^ set(steps["harness_score"].writes))


def test_the_undetermined_lines_need_the_harness_run_of_the_version_scored(tmp_path):
    with pytest.raises(SystemExit, match="harness_score"):
        SC.undetermined(None, "homo_sapiens", str(tmp_path))


# The twelve organisms: the steps, the harness by its rule, the names of Ensembl, the eras, BioMart's errors.

def _steps():
    from idtrack_reproducibility.experiments.sequence import steps as ST
    return ST, {s.name: s for s in ST.STEPS}


def test_the_sequence_steps_take_the_twelve_organisms():
    from idtrack_reproducibility.experiments.sequence import pipeline as P
    from idtrack_reproducibility.harness import harness_lib as H
    ST, by = _steps()
    assert len(P.ORGANISMS) == 12 and len(set(P.ORGANISMS)) == 12 and set(P.SCOPES["full"]) == set(P.ORGANISMS)
    assert ST.ORGANISMS == P.ORGANISMS
    for name in ("units", "sequences", "align", "evaluate", "evaluate_ensembl", "answers", "score_ensembl"):
        assert by[name].organisms == P.ORGANISMS, name
    for name in ("fetch", "paralogs", "summary"):  # one unit for every organism
        args = by[name].args
        assert [args[i + 1] for i, a in enumerate(args) if a == "--organism"] == list(P.ORGANISMS), name
    assert by["fetch"].reads == tuple(f"truth/{o}/gtf" for o in P.ORGANISMS)
    for o in P.ORGANISMS:  # Ensembl's names of each: a gene dataset of BioMart and a gene id prefix
        dataset, prefix = H.ENSEMBL_NAMES[o]
        assert dataset == P.dataset(o) + "_gene_ensembl" and re.fullmatch(r"ENS[A-Z]*G", prefix), o


def test_the_harness_steps_run_for_the_organisms_with_the_families_question_sets():
    from idtrack_reproducibility import config as CFG
    from idtrack_reproducibility.experiments import spine as SP
    ST, by = _steps()
    five = tuple(o for o in ST.ORGANISMS if o in CFG.ORGANISMS)
    assert ST.HARNESS_ORGANISMS == five and len(five) == 5
    assert ST.NO_HARNESS == tuple(o for o in ST.ORGANISMS if o not in five) and len(ST.NO_HARNESS) == 7
    for name in ("harness", "harness_score", "score"):
        assert by[name].organisms == five, name
    score, other = by["score"], by["score_no_harness"]
    assert other.organisms == ST.NO_HARNESS and other.module == score.module
    assert "--harness-run" in score.args and "--harness-run" not in other.args
    assert "harness_score" in score.after and set(other.after) == set(score.after) - {"harness_score"}
    assert set(score.writes) - set(other.writes) == {f"{ST.P}/scores_{{label}}/undetermined.tsv"}
    assert {"score", "score_no_harness"} <= set(by["summary"].after)
    us = SP.units(["sequence"])
    for o in ST.NO_HARNESS:
        assert f"sequence:harness:{o}" not in us and f"sequence:score:{o}" not in us
        assert not any(d.startswith("sequence:harness") for d in us[f"sequence:score_no_harness:{o}"].after), o
    for o in five:
        assert f"sequence:harness_score:{o}" in us[f"sequence:score:{o}"].after


def test_the_families_and_the_harness_keep_their_five_organisms():
    from idtrack_reproducibility import config as CFG
    from idtrack_reproducibility.families import common as FC
    from idtrack_reproducibility.families.h import common as FH
    from idtrack_reproducibility.harness import harness_lib as H
    five = {"homo_sapiens", "mus_musculus", "sus_scrofa", "macaca_mulatta", "macaca_fascicularis"}
    assert set(CFG.ORGANISMS) == set(FC.ORGANISMS) == set(FH.ORGANISMS) == set(H.ORGANISMS) == five
    assert list(H.ORGANISMS) == list(CFG.ORGANISMS)
    assert all(H.ORGANISMS[o][:2] == H.ENSEMBL_NAMES[o] for o in five)


# The GTF files of each of the seven in Ensembl's folder listings stored for the experiment's cost (2026-12-05):
# (organism, release) -> (every GTF file the folder lists, the assembly the main file's name gives).
GTF_LISTINGS = {
    ("rattus_norvegicus", 69): (["Rattus_norvegicus.RGSC3.4.69.gtf.gz"], "RGSC3.4"),
    ("rattus_norvegicus", 116): (["Rattus_norvegicus.GRCr8.116.abinitio.gtf.gz",
                                  "Rattus_norvegicus.GRCr8.116.chr.gtf.gz", "Rattus_norvegicus.GRCr8.116.gtf.gz"],
                                 "GRCr8"),
    ("callithrix_jacchus", 56): (["Callithrix_jacchus.calJac3.56.gtf.gz"], "calJac3"),
    ("callithrix_jacchus", 116): (["Callithrix_jacchus.mCalJac1.pat.X.116.abinitio.gtf.gz",
                                   "Callithrix_jacchus.mCalJac1.pat.X.116.chr.gtf.gz",
                                   "Callithrix_jacchus.mCalJac1.pat.X.116.gtf.gz"], "mCalJac1.pat.X"),
    ("pan_troglodytes", 48): (["Pan_troglodytes.CHIMP2.1.48.gtf.gz"], "CHIMP2.1"),
    ("pan_troglodytes", 116): (["Pan_troglodytes.Pan_tro_3.0.116.abinitio.gtf.gz",
                                "Pan_troglodytes.Pan_tro_3.0.116.chr.gtf.gz",
                                "Pan_troglodytes.Pan_tro_3.0.116.gtf.gz"], "Pan_tro_3.0"),
    ("gorilla_gorilla", 52): (["Gorilla_gorilla.gorGor1.52.gtf.gz"], "gorGor1"),
    ("gorilla_gorilla", 116): (["Gorilla_gorilla.gorGor4.116.abinitio.gtf.gz",
                                "Gorilla_gorilla.gorGor4.116.chr.gtf.gz", "Gorilla_gorilla.gorGor4.116.gtf.gz"],
                               "gorGor4"),
    ("oryctolagus_cuniculus", 48): (["Oryctolagus_cuniculus.RABBIT.48.gtf.gz"], "RABBIT"),
    ("oryctolagus_cuniculus", 116): (["Oryctolagus_cuniculus.OryCun2.0.116.abinitio.gtf.gz",
                                      "Oryctolagus_cuniculus.OryCun2.0.116.chr.gtf.gz",
                                      "Oryctolagus_cuniculus.OryCun2.0.116.gtf.gz"], "OryCun2.0"),
    ("microcebus_murinus", 48): (["Microcebus_murinus.micMur1.48.gtf.gz"], "micMur1"),
    ("microcebus_murinus", 116): (["Microcebus_murinus.Mmur_3.0.116.abinitio.gtf.gz",
                                   "Microcebus_murinus.Mmur_3.0.116.chr.gtf.gz",
                                   "Microcebus_murinus.Mmur_3.0.116.gtf.gz"], "Mmur_3.0"),
    ("danio_rerio", 79): (["Danio_rerio.Zv9.79.gtf.gz"], "Zv9"),
    ("danio_rerio", 116): (["Danio_rerio.GRCz11.116.abinitio.gtf.gz", "Danio_rerio.GRCz11.116.chr.gtf.gz",
                            "Danio_rerio.GRCz11.116.chr_patch_hapl_scaff.gtf.gz", "Danio_rerio.GRCz11.116.gtf.gz"],
                           "GRCz11"),
}


def test_the_assembly_of_every_annotation_file_name_of_the_seven(monkeypatch):
    from idtrack_reproducibility.experiments.sequence import ensembl as E
    from idtrack_reproducibility.experiments.sequence import pipeline as P
    from idtrack_reproducibility.harness import harness_lib as H
    for (org, rel), (names, assembly) in GTF_LISTINGS.items():
        monkeypatch.setattr(S, "listing", lambda folder, names=names: [(n, 1, "") for n in names + ["README"]])
        address, _ = E.gtf_file(org, rel)  # the main file among the folder's GTFs
        assert H.assembly_of_gtf(address, rel) == assembly, (org, rel)
    # a renamed assembly is a change of era, as any other: rabbit's oryCun2 (the name of release 59's genome files)
    # and OryCun2.0
    asm = {48: "RABBIT", 56: "RABBIT", 59: "oryCun2", 60: "OryCun2.0", P.TARGET: "OryCun2.0"}
    monkeypatch.setattr(H, "gtf_assemblies", lambda org: asm)
    monkeypatch.setattr(H, "gtf_releases", lambda org: sorted(asm))
    assert P.eras("oryctolagus_cuniculus") == [("RABBIT", 48, 56), ("oryCun2", 59, 59), ("OryCun2.0", 60, P.TARGET)]


class _Answer:
    def __init__(self, body):
        self.body = [body, b""]

    def read(self, n=-1):
        return self.body.pop(0)

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False


BIOMART_NOT_FOUND = (b"Query ERROR: caught BioMart::Exception::Usage: Dataset xyz_gene_ensembl NOT FOUND\n"
                     b"more text\n")


def test_a_biomart_answer_that_names_an_error_is_never_stored_as_data(tmp_path, monkeypatch):
    from idtrack_reproducibility.experiments.sequence import pipeline as P
    monkeypatch.setattr(S, "raw_dir", lambda: str(tmp_path))
    monkeypatch.setattr(S, "PAUSE", 0)
    monkeypatch.setitem(S.NETWORK, "allowed", True)
    asked = []

    def urlopen(req, timeout=None):
        asked.append(req.full_url)
        return _Answer(BIOMART_NOT_FOUND)

    monkeypatch.setattr(S.urllib.request, "urlopen", urlopen)
    path = "biomart/release-1/x/paralogs_000_abc.tsv"
    with pytest.raises(SystemExit, match="Query ERROR: caught BioMart::Exception::Usage: Dataset xyz_gene_ensembl"):
        S.fetch("https://example.org/biomart/martservice?query=q", path=path, check=P.paralog_answer)
    assert len(asked) == 1  # not asked again
    assert S.read_index() == {}  # nothing stored as data
    rows = open(S.index_path()).read().splitlines()
    assert len(rows) == 2 and "\tfailed: BioMart: Query ERROR" in rows[1]
    assert [f for f in os.listdir(tmp_path / "biomart/release-1/x") if ".failed-" in f]  # what arrived is kept
    assert not (tmp_path / path).exists()


def test_the_truth_store_stops_at_a_biomart_answer_that_names_an_error(data_root, monkeypatch):
    from idtrack_reproducibility.harness import fetch_tables as FT
    from idtrack_reproducibility.harness import harness_lib as H
    monkeypatch.setattr(FT.time, "sleep", lambda s: None)
    asked = []

    def answers(attributes):
        def http_get(url, data=None, **kw):
            asked.append("query" if data else "attributes")
            return attributes if data is None else BIOMART_NOT_FOUND
        return http_get

    monkeypatch.setattr(H, "http_get", answers(BIOMART_NOT_FOUND))
    with pytest.raises(SystemExit, match="dataset rnorvegicus_gene_ensembl.*Query ERROR"):
        FT.biomart("rattus_norvegicus", [FT.TARGET])
    assert asked == ["attributes"]
    asked.clear()
    monkeypatch.setattr(H, "http_get", answers(b"ensembl_gene_id\tGene stable ID\tfeature_page\n"
                                                b"external_gene_name\tGene name\tfeature_page\n"))
    with pytest.raises(SystemExit, match="Query ERROR"):
        FT.biomart("rattus_norvegicus", [FT.TARGET], only=["genes"])
    assert asked == ["attributes", "query"]  # stopped at the first answer, not asked again
    d = os.path.join(H.truth_dir("rattus_norvegicus"), "biomart", str(FT.TARGET))
    # no table and no marker of an archive that did not answer; each refusal is kept under its own name
    assert sorted(os.listdir(d)) == ["_attributes.txt", "_attributes.txt.refused", "genes.tsv.refused"]
    assert open(os.path.join(d, "genes.tsv.refused"), "rb").read() == BIOMART_NOT_FOUND
    assert H.biomart("rattus_norvegicus", FT.TARGET, "genes") is None
    assert H.biomart_error("Gene stable ID\tx") is None and H.biomart_error(b"") is None


ATTRIBUTES = b"ensembl_gene_id\tGene stable ID\tfeature_page\nexternal_gene_name\tGene name\tfeature_page\n"


def test_the_truth_store_keeps_a_biomart_answer_cut_short_or_missing_under_its_own_name(data_root, monkeypatch):
    from idtrack_reproducibility.harness import fetch_tables as FT
    from idtrack_reproducibility.harness import harness_lib as H
    monkeypatch.setattr(FT.time, "sleep", lambda s: None)
    org, rel = "rattus_norvegicus", FT.TARGET
    d = os.path.join(H.truth_dir(org), "biomart", str(rel))
    answers = [OSError("reset by peer"), b"ENSRNOG1\tA\nENSRNOG2\t", b"ENSRNOG1\tA\nENSRNOG2\tB\n"]

    def http_get(url, data=None, **kw):
        if data is None:
            return ATTRIBUTES
        a = answers.pop(0)
        if isinstance(a, Exception):
            raise a
        return a

    monkeypatch.setattr(H, "http_get", http_get)
    FT.biomart(org, [rel], only=["genes"])
    # three tries, none whole: no table; the error text and each answer without the stamp kept, none replaced
    assert sorted(os.listdir(d)) == ["_attributes.txt", "genes.tsv.failed", "genes.tsv.partial", "genes.tsv.partial.2"]
    assert open(os.path.join(d, "genes.tsv.partial"), "rb").read() == b"ENSRNOG1\tA\nENSRNOG2\t"
    assert H.biomart(org, rel, "genes") is None and H.biomart_releases(org) == []
    sources = [r["what"] for r in H.read_tsv(os.path.join(H.truth_dir(org), "SOURCES.tsv"))]
    assert sources == [f"biomart/{rel}/genes.tsv.failed", f"biomart/{rel}/genes.tsv.partial",
                       f"biomart/{rel}/genes.tsv.partial.2"]
    # a rerun asks again; a whole answer becomes the table, and what was kept stays as it was
    answers[:] = [b"ENSRNOG1\tA\nENSRNOG2\t", b"ENSRNOG1\tA\n[success]\n"]
    FT.biomart(org, [rel], only=["genes"])
    assert open(os.path.join(d, "genes.tsv.partial"), "rb").read() == b"ENSRNOG1\tA\nENSRNOG2\t"
    assert "genes.tsv.partial.3" in os.listdir(d)
    assert H.biomart(org, rel, "genes") == (["ensembl_gene_id", "external_gene_name"], [["ENSRNOG1", "A"]])
    assert not [f for f in os.listdir(d) if f.endswith((".tmp", ".part"))]


def test_the_truth_store_never_writes_over_or_through_a_stored_name(data_root, monkeypatch):
    from idtrack_reproducibility import rawfile as RF
    from idtrack_reproducibility.harness import fetch_tables as FT
    from idtrack_reproducibility.harness import harness_lib as H
    org = "rattus_norvegicus"
    other = data_root / "elsewhere.txt"
    other.parent.mkdir(parents=True, exist_ok=True)
    other.write_bytes(b"not ours")
    d = os.path.join(H.truth_dir(org), "core")
    os.makedirs(d)
    os.symlink(other, os.path.join(d, "x.tsv"))
    os.symlink(other, os.path.join(d, "y.tsv.tmp"))  # the fixed temporary name a writer once used
    with pytest.raises(RF.Taken):
        FT.save(org, "core/x.tsv", b"new", "https://example.org/x")
    FT.save(org, "core/y.tsv", b"new", "https://example.org/y")
    assert other.read_bytes() == b"not ours"
    assert open(os.path.join(d, "y.tsv"), "rb").read() == b"new"
    assert os.path.islink(os.path.join(d, "x.tsv")) and os.path.islink(os.path.join(d, "y.tsv.tmp"))


def test_the_chain_files_of_the_twelve():
    from idtrack_reproducibility.harness import fetch_tables as FT
    assert set(FT.CHAINS) <= set(FT.H.ENSEMBL_NAMES)
    assert set(FT.CHAINS) - set(FT.H.ORGANISMS) == {"rattus_norvegicus", "danio_rerio"}
    for org, (folder, names) in FT.CHAINS.items():
        assert folder.endswith(f"/assembly_chain/{org}")
        pairs = {tuple(n.split("_to_")) for n in names}
        assert all(len(p) == 2 for p in pairs) and pairs == {(b, a) for a, b in pairs}, org  # both directions


# The fetch takes its releases from units made for the target only; no step but the fetching ones asks the network.

def _units(products, targets_of_rows):
    os.makedirs(products, exist_ok=True)
    with gzip.open(os.path.join(products, "queries.tsv.gz"), "wt") as fo:
        fo.write("gene_id\trelease\ttargets\n")
        for i, (L, targets) in enumerate(targets_of_rows):
            fo.write(f"G{i}\t{L}\t{';'.join(map(str, targets))}\n")


def test_the_fetch_reads_stored_units_only_when_they_were_made_for_the_target(tmp_path, monkeypatch):
    from idtrack_reproducibility.experiments.sequence import pipeline as P
    from idtrack_reproducibility.harness import harness_lib as H
    T = P.TARGET
    monkeypatch.setattr(S, "root", lambda: str(tmp_path))
    monkeypatch.setitem(P.STATE, "scope", "full")
    asm = {r: "A1" for r in range(T - 4, T + 1)}  # one assembly, five releases to the target
    monkeypatch.setattr(H, "gtf_assemblies", lambda org: asm)
    monkeypatch.setattr(H, "gtf_releases", lambda org: sorted(asm))
    org = P.ORGANISMS[0]  # any organism of the scope: its releases are the invented ones above
    own = ([T - 4, T - 3, T - 2, T - 1], list(range(T - 3, T + 1)))  # the scope's definition
    assert P.releases_of(org, "full") == own  # no units stored
    products = P.products(org)
    _units(products, [(T - 3, [T - 1]), (T - 2, [T - 1])])  # units of a run at an earlier target
    assert P.stored_units(org) is None and P.releases_of(org, "full") == own
    _units(products, [])  # empty units say nothing
    assert P.stored_units(org) is None and P.releases_of(org, "full") == own
    _units(products, [(T - 2, [T - 1, T]), (T - 3, [T])])  # units made for the target narrow the fetch
    assert P.releases_of(org, "full") == ([T - 3, T - 2], [T - 1, T])


def test_a_step_that_does_not_fetch_never_asks_the_network(tmp_path, monkeypatch):
    from idtrack_reproducibility.experiments.sequence import cli as C
    from idtrack_reproducibility.experiments.sequence import ensembl as E
    from idtrack_reproducibility.experiments.sequence import pipeline as P
    T = P.TARGET
    monkeypatch.setattr(S, "root", lambda: str(tmp_path))
    monkeypatch.setattr(S, "PAUSE", 0)
    monkeypatch.setitem(S.NETWORK, "allowed", False)
    asked = []
    monkeypatch.setattr(S.urllib.request, "urlopen", lambda req, timeout=None: asked.append(req.full_url))
    monkeypatch.setitem(P.STATE, "scope", "full")
    _units(P.products("x"), [(T - 1, [T])])  # units made for the target, whose listings the store lacks
    with pytest.raises(SystemExit, match="step `fetch` first"):
        C.main(["sequences", "--scope", "full", "--organism", "x"])
    with pytest.raises(SystemExit, match="step `fetch` first"):
        E.transcript_files("x", T)
    with pytest.raises(SystemExit, match="step `paralogs` first"):
        S.fetch("https://example.org/biomart/martservice?query=q", path="biomart/q.tsv", step="paralogs")
    assert asked == [] and not os.path.exists(S.index_path())  # nothing asked, nothing written
    # a stored listing is read as it is
    rel = S.path_of(E.folder("x", T, "fasta"))
    os.makedirs(os.path.dirname(os.path.join(S.raw_dir(), rel)))
    open(os.path.join(S.raw_dir(), rel), "w").write('<a href="cdna/">cdna/</a> 2025-07-09 13:31  - ')
    S._append(dict(address=E.folder("x", T, "fasta"), path=rel, status="ok"))
    assert E.sub_folders("x", T, "fasta") == {"cdna"} and asked == []


def test_an_ncrna_folder_without_an_ncrna_file_is_read_as_no_ncrna_file(monkeypatch):
    """A release's `ncrna` folder that lists no ncRNA file (a README alone) adds no file, as a release without the
    folder; the cDNA file is still required once, and two ncRNA files still stop the step."""
    from idtrack_reproducibility.experiments.sequence import ensembl as E
    listings = {"cdna": [("X.cdna.all.fa.gz", 100, "")], "ncrna": [("README", 1600, "")]}
    monkeypatch.setattr(E, "sub_folders", lambda org, rel, kind: set(listings))
    monkeypatch.setattr(E.S, "listing", lambda f: listings[f.rstrip("/").rsplit("/", 1)[1]])
    assert E.transcript_files("x", 48) == [(E.folder("x", 48, "fasta", "cdna") + "X.cdna.all.fa.gz", 100)]
    listings["ncrna"] = [("X.ncrna.fa.gz", 10, ""), ("Y.ncrna.fa.gz", 10, "")]
    with pytest.raises(SystemExit, match="2 files match"):
        E.transcript_files("x", 48)
    listings["cdna"] = [("README", 1600, "")]
    listings["ncrna"] = [("X.ncrna.fa.gz", 10, "")]
    with pytest.raises(SystemExit, match="0 files match"):
        E.transcript_files("x", 48)


def test_only_the_steps_declared_to_fetch_ask_the_network():
    from idtrack_reproducibility.experiments.sequence import cli as C
    ST, by = _steps()
    cli_steps = {s.args[0]: s for s in ST.STEPS if s.module == ".cli"}
    assert set(C.FETCHING_STEPS) == {n for n, s in cli_steps.items() if s.fetches}
    assert not (set(C.NETWORK_STEPS) - set(C.FETCHING_STEPS)) & set(cli_steps)  # the others are run by hand only
    assert set(C.NETWORK_STEPS) <= set(C.STEPS)


def test_the_two_evaluations_do_not_make_the_exon_tables_at_once():
    """Both evaluations make the exon tables they lack in `derived/`; run at once, two jobs wrote one table and one
    lost its file. The second waits for the first."""
    from idtrack_reproducibility.experiments.sequence import steps as SS
    by = {s.name: s for s in SS.STEPS}
    assert "evaluate" in by["evaluate_ensembl"].after


def test_an_undetermined_answer_of_several_genes_is_judged_as_several(tmp_path, monkeypatch):
    """The harness's outcomes join an answer's genes with a comma (`scorer._row`): each is judged a gene of its own."""
    import json

    import pandas as pd

    from idtrack_reproducibility.families import scorer as FS

    got = FS._row(dict(view="v"), {}, "undetermined", "", ["ENSG00000000002.3", "ENSG00000000001"], 0, 0)["got"]
    assert SC.answer_genes(got) == ["ENSG00000000001", "ENSG00000000002"]
    out = tmp_path / "outcomes"
    out.mkdir()
    q = json.dumps({"id": "ENSG00000000009.1", "to_release": SC.P.TARGET, "from_release": 90})
    pd.DataFrame(dict(qid=["q1"], kind=["retired"], outcome=["undetermined"], reason=["tie"], got=[got], query=[q],
                      view=["v"])).to_parquet(out / "part.parquet")

    class Pr:
        seq = {("ENSG00000000009", 99, SC.P.TARGET): dict(roles="retired", fold="open", **{"class": "one"})}

        def region(self, g, L):
            return "primary"

    seen = []
    monkeypatch.setattr(SC, "verdict_of_set", lambda pr, g, L, T, genes: (seen.append(genes) or ("several", [])))
    monkeypatch.setattr(SC, "scores_dir", lambda org: str(tmp_path / "scores"))
    rows = SC.undetermined(Pr(), "homo_sapiens", str(tmp_path))
    assert seen == [["ENSG00000000001", "ENSG00000000002"]]
    assert rows[0]["got"] == "ENSG00000000001;ENSG00000000002"


PARALOGS = b"Gene stable ID\tParalogue gene stable ID\tParalogue %id\tParalogue %id r1\nG1\tG2\t50\t60\n"


def test_a_paralogue_answer_without_the_completion_stamp_is_kept_apart_and_asked_again(tmp_path, monkeypatch):
    from idtrack_reproducibility.experiments.sequence import pipeline as P
    monkeypatch.setattr(S, "raw_dir", lambda: str(tmp_path))
    monkeypatch.setattr(S, "PAUSE", 0)
    monkeypatch.setattr(S.time, "sleep", lambda s: None)
    monkeypatch.setitem(S.NETWORK, "allowed", True)
    assert 'completionStamp="1"' in P.BIOMART_QUERY
    answers = [PARALOGS[:-9], PARALOGS, PARALOGS + b"[success]\n"]  # cut short, whole but unstamped, whole

    def urlopen(req, timeout=None):
        return _Answer(answers.pop(0))

    monkeypatch.setattr(S.urllib.request, "urlopen", urlopen)
    path = "biomart/release-1/x/paralogs_000_abc.tsv"
    f = S.fetch("https://example.org/biomart/martservice?query=q", path=path, check=P.paralog_answer)
    assert f == str(tmp_path / path) and open(f, "rb").read() == PARALOGS + b"[success]\n"
    assert P.paralog_answer(f) is None
    kept = sorted(x for x in os.listdir(tmp_path / "biomart/release-1/x") if ".failed-" in x)
    assert len(kept) >= 1 and not answers  # what arrived without the stamp is kept apart; asked until whole
    rows = open(S.index_path()).read().splitlines()[1:]
    assert [r.split("\t")[5] for r in rows] == ["failed: partial: no completion stamp"] * 2 + ["ok"]
    assert S.read_index()[path]["status"] == "ok"
    # an answer read later that lacks the stamp is never read as whole
    cut = tmp_path / "cut.tsv"
    cut.write_bytes(PARALOGS)
    assert P.paralog_answer(str(cut)) == "partial: no completion stamp"
    cut.write_bytes(PARALOGS + b"[success]")
    assert P.paralog_answer(str(cut)) is None


def _link(i, decile, verdict, change="across", lineage=None):
    """An invented line of `links.tsv`: one old gene `X<i>` with one successor at a score of tenth `decile`."""
    score = {"unmeasured": "0", "unscored": ""}.get(decile, decile)
    return dict(x=f"X{i}", L="70", T="116", x_region="primary", x_class="one", score=score,
                decile=SC.score_decile(score), lineage=lineage or f"L{i}", change=change, assembly="A",
                target_assembly="B", verdict=verdict)


def test_the_calibration_pools_the_measured_tenths_below_0_9(monkeypatch):
    from idtrack_reproducibility.experiments.sequence import summary as SU

    links = ([_link(i, "0.2", "same") for i in range(3)] + [_link(3, "0.5", "elsewhere"), _link(4, "0.8", "same")]
             + [_link(5, "0.9", "elsewhere"), _link(6, "0.95", "same"), _link(7, "unmeasured", "elsewhere")])
    monkeypatch.setattr(SU, "_read", lambda org, label, name: [dict(r) for r in links])
    rows = {(r["scope"], r["decile"]): r for r in SU.calibration("x", "v")}
    below = rows[("across", "below_0.9")]
    # the tenths 0.0 to 0.8 pooled: four of five ids include the gene; the unmeasured link is in no tenth
    assert (below["ids"], below["include_exact"], below["links"]) == (5, 0.8, 5)
    assert below["include_lower"] != "" and rows[("all", "below_0.9")]["ids"] == 5
    assert rows[("across", "0.9")]["ids"] == 2 and rows[("across", "all")]["ids"] == 8
    assert [SU.in_decile(d, "below_0.9") for d in ("0.0", "0.8", "0.9", "unmeasured", "unscored")] == \
        [True, True, False, False, False]


def test_every_cell_of_the_record_ends_writes_its_integer_count(monkeypatch):
    from idtrack_reproducibility.experiments.sequence import summary as SU

    _fold(monkeypatch)
    rows = _lines()
    monkeypatch.setattr(SU, "_read", lambda org, label, name: [dict(r) for r in rows])
    op = {(r["scope"], r["fold"]): r for r in SU.record_ends("x", "v", set(), "75")[0]}[("all", "open")]
    assert (op["idtrack_reaches_k"], op["idtrack_reaches_of"]) == (6, 10)
    assert (op["idtrack_other_gene_k"], op["one_gene_k"]) == (1, 10)
    assert all(isinstance(op[f"{k}_k"], int) for k in ("idtrack_reaches", "idtrack_other_gene", "place_reaches"))


def test_the_gates_hold_the_thresholds_the_fold_log_declares():
    """The constant of the gates holds the three thresholds of the fold's two `declared` rows of the gates."""
    import csv

    from idtrack_reproducibility.experiments.sequence import summary as SU

    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    with open(os.path.join(root, "results", "experiments", "fold_log.tsv")) as fh:
        rows = [r["what"] for r in csv.DictReader(fh, delimiter="\t") if r["event"] == "declared"
                and r["experiment"] == "sequence" and r["what"].startswith("Gate ")]
    g0 = next(w for w in rows if w.startswith("Gate 0"))
    g1 = next(w for w in rows if w.startswith("Gate 1"))
    assert f"at least {SU.GATES['gate0']['retired_no_successor']} of its retired gene ids" in g0
    assert f"control's own gene is at least {SU.GATES['gate1']['sens_same']}" in g1
    assert f"hard negatives at least {SU.GATES['gate1']['hard_spec_right']}" in g1
    assert "GATES in src/idtrack_reproducibility/experiments/sequence/summary.py" in g0


def test_an_organism_passes_the_gates_on_its_counts_and_controls():
    from idtrack_reproducibility.experiments.sequence import summary as SU

    def counts(n):
        return [dict(scope="all", fold="open", record_none=1), dict(scope="all", fold="both", record_none=n),
                dict(scope="last_step", fold="both", record_none=1)]

    good = [dict(sens_same="0.90", hard_spec_right="0.990"), dict(sens_same="0.86", hard_spec_right="0.985"),
            dict(sens_same="", hard_spec_right="")]
    row, status = SU.gates("x", counts(540), good)
    assert status == "passed" and row == dict(organism="x", retired_no_successor=540, at_least=540, gate0="passed")
    assert SU.gates("x", counts(539), good)[1] == "gate0"
    assert SU.gates("x", counts(600), good + [dict(sens_same="0.84", hard_spec_right="0.99")])[1] == "gate1"
    assert SU.gates("x", counts(600), good + [dict(sens_same="0.9", hard_spec_right="0.979")])[1] == "gate1"
    assert SU.gates("x", counts(10), [])[1] == "gate0+gate1"  # no measured control fails gate 1


def test_the_summary_declares_and_publishes_the_table_of_gate_0():
    import inspect

    from idtrack_reproducibility.experiments.sequence import steps as SS
    from idtrack_reproducibility.experiments.sequence import summary as SU

    step = next(s for s in SS.STEPS if s.name == "summary")
    path = f"products/full/summary_{{label}}/{SU.GATE0_TABLE}"
    assert path in step.writes and path in SS.PUBLISH
    assert '"gate": status' in inspect.getsource(SU.run)
