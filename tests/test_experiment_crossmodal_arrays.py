"""Experiment `crossmodal`, task `arrays`: the exact matching of probes against transcripts (short and long probes,
both strands), the gene of a probe set by the share of its probes in one orientation, the truth's classes, and the
rule that chooses the platforms (chip names, the folder of a platform, what measures no expression, a table's
sequence column)."""
import gzip
import os

import pandas as pd

from idtrack_reproducibility.experiments.crossmodal.arrays import fetch as F
from idtrack_reproducibility.experiments.crossmodal.arrays import labels as L
from idtrack_reproducibility.experiments.crossmodal.arrays import seqmatch as M

TX = pd.DataFrame({"transcript": ["T1", "T2", "T3"], "gene": ["G1", "G2", "G3"], "seq_region": ["1", "2", "CHR_X"],
                   "gene_biotype": ["protein_coding"] * 3, "gene_symbol": ["A", "B", "C"],
                   "primary": [True, True, False]})
S1 = "ACGTACGTTTGACCAGTACGATCGATCGGATCCATGCAAGT" * 2
S2 = "TTTTGGGGCCCCAAAATTTTGGGGCCCCAAAAGGGGTTTTCCCCAAAA"
SEQS = [S1, S2, S1]


def test_scan_short_and_long_queries_on_both_strands():
    q = {"p1": S1[3:28], "p2": M.revcomp(S2[5:30]), "p3": S1[2:52], "p4": S1[2:51] + "T", "p5": "ACGTNACGTACGTACG"}
    h = M.scan(q, TX, SEQS)
    got = {(r.query, r.strand, r.transcript) for r in h.itertuples()}
    assert ("p1", "+", "T1") in got and ("p1", "+", "T3") in got
    assert ("p2", "-", "T2") in got
    assert ("p3", "+", "T1") in got
    assert not any(r[0] in ("p4", "p5") for r in got)


def test_genes_of_groups_by_share_and_orientation():
    hits = pd.DataFrame({"query": ["a1", "a2", "a3", "b1", "b2", "c1"], "strand": ["+", "+", "-", "+", "+", "+"],
                         "gene": ["G1", "G1", "G2", "G2", "G3", "G4"], "primary": [True] * 5 + [False]})
    group = {"a1": "A", "a2": "A", "a3": "A", "b1": "B", "b2": "B", "c1": "C"}
    size = {"A": 3, "B": 2, "C": 1}
    genes, strand = M.genes_of_groups(hits, group, size, oriented=True)
    assert strand == "+" and genes == {"A": frozenset({"G1"}), "B": frozenset({"G2", "G3"})}
    genes, strand = M.genes_of_groups(hits, group, size, oriented=False)
    assert strand == "both" and genes["A"] == frozenset({"G1"})
    t = L.truth_from_groups(["A", "B", "C"], {"A": frozenset({"G1"}), "B": frozenset({"G2", "G3"})})
    assert t["A"] == (frozenset({"G1"}), "decided", "one_gene")
    assert t["B"][1:] == ("undecided", "several") and t["C"][1:] == ("undecided", "no_gene")


def test_platform_rule_pieces(tmp_path):
    assert F.chip_name("[HG-U133_Plus_2] Affymetrix Human Genome U133 Plus 2.0 Array") == "hgu133plus2"
    assert F.chip_name("Illumina HumanHT-12 V4.0 expression beadchip") == ""
    assert F.gpl_folder("GPL570") == "GPLnnn" and F.gpl_folder("GPL10558") == "GPL10nnn"
    assert F.NOT_EXPRESSION.search("Illumina HumanMethylation450 BeadChip")
    assert not F.NOT_EXPRESSION.search("Illumina HumanHT-12 V4.0 expression beadchip")
    p = tmp_path / "t.txt"
    p.write_text("^PLATFORM = X\n!platform_table_begin\nID\tSymbol\tSEQUENCE\nP1\tA\tACGTACGTACGTACGTACGTAC\n")
    assert F.table_has_sequence(str(p))
    p.write_text("^PLATFORM = X\n!platform_table_begin\nID\tSymbol\nP1\tA\n")
    assert not F.table_has_sequence(str(p))


class _Response:
    status_code = 200
    headers = {}

    def __init__(self, body):
        self.body = body

    def iter_content(self, n):
        yield self.body


PROBESETS = b"Gene stable ID\tAFFY HG U133 Plus 2 probe\nENSG01\t1007_s_at\nENSG02\t\n"


def test_a_probe_set_answer_without_the_completion_stamp_is_kept_apart_and_asked_again(data_root, monkeypatch):
    from idtrack_reproducibility.experiments.crossmodal import common as C
    from idtrack_reproducibility.experiments.crossmodal import store as S
    from idtrack_reproducibility.experiments.crossmodal.arrays import probesets as PS
    assert 'completionStamp="1"' in PS.QUERY
    monkeypatch.setattr(S.time, "sleep", lambda s: None)
    monkeypatch.setattr(S, "_wait", lambda host: None)
    answers = [PROBESETS[:-8], PROBESETS + b"[success]\n"]

    class Session:
        def request(self, *a, **kw):
            return _Response(answers.pop(0))

    monkeypatch.setattr(S, "_session", lambda host: Session())
    path = "ensembl_probesets/release-1/GPL570_affy_hg_u133_plus_2_abc.tsv"
    f = S.fetch("arrays", "https://example.org/biomart/martservice?query=q", path, check=PS.answer_problem)
    assert f and open(f, "rb").read() == PROBESETS + b"[success]\n" and PS.answer_problem(f) is None
    kept = [x for x in os.listdir(os.path.dirname(f)) if ".failed-" in x]
    assert len(kept) == 1 and open(os.path.join(os.path.dirname(f), kept[0]), "rb").read() == PROBESETS[:-8]
    rows = open(S.index_path("arrays")).read().splitlines()[1:]
    assert [r.split("\t")[-1] for r in rows] == ["failed: partial: no completion stamp", "ok"]
    # an answer that names an error is kept and not asked again; one without the stamp is never read as whole
    answers[:] = [b"Query ERROR: caught BioMart::Exception::Usage: Attribute x NOT FOUND\n"]
    assert S.fetch("arrays", "https://example.org/q2", "ensembl_probesets/release-1/x.tsv",
                   check=PS.answer_problem) is None
    assert not answers and not os.path.exists(C.raw("arrays", "ensembl_probesets/release-1/x.tsv"))
    cut = data_root.parent / "cut.tsv"
    cut.write_bytes(PROBESETS)
    assert PS.answer_problem(str(cut)) == "partial: no completion stamp"


def test_the_platforms_table_reads_the_stored_records_samples_and_the_day_they_were_fetched(tmp_path, monkeypatch):
    """`platforms.tsv` lists, per organism, the platform records in the rule's order down to the last platform chosen,
    each with the samples its stored record lists and the day that record was fetched (the store's index), and why
    the rule passed over the others; nothing is fetched."""
    import json

    from idtrack_reproducibility.experiments.crossmodal import common as C
    from idtrack_reproducibility.experiments.crossmodal import store as S
    from idtrack_reproducibility.experiments.crossmodal.arrays import platforms as P

    monkeypatch.setenv("IDTRACK_CROSSMODAL_STORE", str(tmp_path))
    records = {"homo_sapiens": [("GPL1", 900, "high-throughput sequencing"), ("GPL2", 800, "in situ oligonucleotide"),
                                ("GPL3", 700, "in situ oligonucleotide"), ("GPL4", 600, "in situ oligonucleotide"),
                                ("GPL5", 500, "in situ oligonucleotide")],
               "mus_musculus": [("GPL9", 50, "in situ oligonucleotide"), ("GPL8", 40, "in situ oligonucleotide")]}
    index = ["\t".join(S.COLUMNS)]
    for org, recs in records.items():
        tag = F.ORGANISMS[org].replace(" ", "_")
        path = f"geo/esummary_gpl_{tag}_00000.json"
        result = {"uids": [g for g, _, _ in recs]}
        result.update({g: dict(accession=g, n_samples=str(n), ptechtype=t, title=f"[{g}] chip") for g, n, t in recs})
        with open(C.ensure_dir(C.raw("arrays", path)), "w") as fh:
            json.dump({"result": result}, fh)
        day = "2026-12-01" if org == "homo_sapiens" else "2026-12-02"
        index.append("\t".join([path, "https://x", "", f"{day}T23:59:59+00:00", "1", "0", "", "ok"]))
    with open(C.raw("arrays", "index.tsv"), "w") as fh:
        fh.write("\n".join(index) + "\n")
    chosen = {"homo_sapiens": ["GPL2", "GPL4"], "mus_musculus": ["GPL9", "GPL8"]}
    monkeypatch.setattr(F, "choose", lambda org, fetch=False, rscript=None: (
        [dict(gpl=g) for g in chosen[org]],
        [dict(gpl="GPL3", why="no public probe sequences")] if org == "homo_sapiens" else []))
    P.main([])
    t = C.read_tsv(C.tables("arrays", "platforms.tsv"))
    assert list(t.columns) == P.COLUMNS
    assert list(t["platform"]) == ["GPL1", "GPL2", "GPL3", "GPL4", "GPL9", "GPL8"]
    got = t.set_index("platform")
    assert (got.at["GPL2", "samples"], got.at["GPL2", "fetched"], got.at["GPL2", "chosen"]) == ("800", "2026-12-01",
                                                                                                "1")
    assert (got.at["GPL1", "why"], got.at["GPL3", "why"], got.at["GPL3", "chosen"]) == (
        P.NOT_ARRAY, "no public probe sequences", "0")
    assert got.at["GPL8", "fetched"] == "2026-12-02" and got.at["GPL8", "rank"] == "2"
