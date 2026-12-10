"""The recount experiment's code on small invented cases (no reads, no aligner, no network)."""
import gzip
import json
import os

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.recount import assign as AS
from idtrack_reproducibility.experiments.recount import barcodes as BC
from idtrack_reproducibility.experiments.recount import gtf as G
from idtrack_reproducibility.experiments.recount import molecules as MO
from idtrack_reproducibility.experiments.recount import routes as RT
from idtrack_reproducibility.experiments.recount import score as SC
from idtrack_reproducibility.experiments.recount import sources as S
from idtrack_reproducibility.experiments.recount import store as STO
from idtrack_reproducibility.experiments.recount import truth as TR
from idtrack_reproducibility.target import TARGET

# ---------- barcodes ----------


def test_umi_code_round_trip():
    for u in ("AAAAAAAAAAAA", "ACGTACGTACGT", "TTTTTTTTTTTT"):
        assert BC.umi_text(BC.umi_code(u), 12) == u
    assert BC.umi_code("ACGNACGTACGT") == -1
    key = BC.molecule_key([5], [BC.umi_code("ACGTACGTACGT")])
    cb, umi = BC.split_key(key)
    assert cb[0] == 5 and BC.umi_text(int(umi[0]), 12) == "ACGTACGTACGT"


def test_barcode_correction_by_posterior():
    c = BC.Corrector(["AAAA", "AAAC", "CCCC"])
    for _ in range(99):
        c.count("AAAA")
    c.count("AAAC")
    assert c.correct("AAAA", "IIII") == (0, "exact")
    # one substitution from AAAA (and from AAAC): AAAA's prior (100) outweighs AAAC's (2)
    assert c.correct("AAAG", "IIII") == (0, "corrected")
    # equally likely candidates: neither reaches the confidence
    c2 = BC.Corrector(["AAAA", "AAAC"])
    assert c2.correct("AAAG", "IIII") == (-1, "none")
    # no candidate one substitution away
    assert c.correct("GGGG", "IIII") == (-1, "none")
    # an N is a certain misread
    assert c.correct("CCCN", "IIII") == (2, "corrected")


# ---------- GTF ----------

GTF = """#!genome-build test
1\tx\tgene\t100\t400\t.\t+\t.\tgene_id "G1"; gene_version "2"; gene_name "A"; gene_biotype "protein_coding";
1\tx\ttranscript\t100\t400\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; gene_biotype "protein_coding"; transcript_biotype "protein_coding";
1\tx\texon\t100\t200\t.\t+\t.\tgene_id "G1"; transcript_id "T1";
1\tx\texon\t300\t400\t.\t+\t.\tgene_id "G1"; transcript_id "T1";
1\tx\texon\t180\t250\t.\t+\t.\tgene_id "G1"; transcript_id "T2";
1\tx\tgene\t1000\t1100\t.\t-\t.\tgene_id "G2"; gene_version "1"; gene_name "A"; gene_biotype "lincRNA";
1\tx\ttranscript\t1000\t1100\t.\t-\t.\tgene_id "G2"; transcript_id "T3"; gene_biotype "lincRNA"; transcript_biotype "lincRNA";
1\tx\texon\t1000\t1100\t.\t-\t.\tgene_id "G2"; transcript_id "T3";
1\tx\tgene\t2000\t2100\t.\t+\t.\tgene_id "G3"; gene_version "1"; gene_biotype "snRNA";
1\tx\ttranscript\t2000\t2100\t.\t+\t.\tgene_id "G3"; transcript_id "T4"; gene_biotype "snRNA"; transcript_biotype "snRNA";
1\tx\texon\t2000\t2100\t.\t+\t.\tgene_id "G3"; transcript_id "T4";
1\tx\tgene\t3000\t3100\t.\t+\t.\tgene_id "G4"; gene_version "1"; gene_name "RT"; gene_biotype "protein_coding";
1\tx\ttranscript\t3000\t3100\t.\t+\t.\tgene_id "G4"; transcript_id "T5"; gene_biotype "protein_coding"; transcript_biotype "protein_coding"; tag "readthrough_transcript";
1\tx\texon\t3000\t3100\t.\t+\t.\tgene_id "G4"; transcript_id "T5";
"""


@pytest.fixture
def gtf_file(tmp_path):
    p = tmp_path / "t.gtf.gz"
    with gzip.open(p, "wt") as fh:
        fh.write(GTF)
    return str(p)


def test_genes_and_exons(gtf_file):
    g = G.genes(gtf_file)
    assert list(g["gene_id"]) == ["G1", "G2", "G3", "G4"]
    assert list(g["gene_name"]) == ["A", "A", "", "RT"]
    e = G.exons(gtf_file)
    g1 = e[e["gene_id"] == "G1"].sort_values("start")
    assert list(zip(g1["start"], g1["end"])) == [(100, 250), (300, 400)]  # 100-200 and 180-250 merged


def test_a_releases_gene_tables_are_written_by_the_genes_step_alone(gtf_file, tmp_path, monkeypatch):
    # every other step reads them: a table that is not there stops it, and it writes nothing of the step `genes`
    from idtrack_reproducibility.experiments.recount import run as RN
    out = tmp_path / "experiments"
    monkeypatch.setattr(RN.LY, "path", lambda *p: str(out.joinpath(*[str(x) for x in p])))
    monkeypatch.setattr(RN, "gtf_path", lambda *a: gtf_file)
    monkeypatch.setattr(RN, "par_intervals", lambda *a: [])
    with pytest.raises(SystemExit, match="step `genes`"):
        RN.genes("homo_sapiens", "GRCh38", 93)
    assert not (out / "genes").exists() or not os.listdir(out / "genes" / "GRCh38")
    g, e = RN.genes("homo_sapiens", "GRCh38", 93, build=True)
    assert sorted(os.listdir(out / "genes" / "GRCh38")) == ["93.exons.parquet", "93.genes.parquet", "93.gtf",
                                                            "93.tx.parquet"]
    g2, _ = RN.genes("homo_sapiens", "GRCh38", 93)
    assert list(g2["gene_id"]) == list(g["gene_id"])


def _own(step, organism):
    """A step's declared outputs as the unit of `organism` holds them: `{organism}` and the names it owns filled
    (`spine.owned_writes`)."""
    from idtrack_reproducibility.experiments import spine as SP
    u = SP.Unit("recount", step, organism)
    return [x.replace("{organism}", organism) for w in step.writes for x in SP.owned_writes(u, w)]


def test_a_releases_unpacked_annotation_is_written_by_the_genes_step_alone(gtf_file, tmp_path, monkeypatch):
    # align and assign read it: one that is not there stops them, and they write nothing of the step `genes`
    from idtrack_reproducibility.experiments.recount import run as RN
    from idtrack_reproducibility.experiments.recount import steps as STP
    out = tmp_path / "experiments"
    monkeypatch.setattr(RN.LY, "path", lambda *p: str(out.joinpath(*[str(x) for x in p])))
    monkeypatch.setattr(RN, "gtf_path", lambda *a: gtf_file)
    monkeypatch.setattr(RN, "par_intervals", lambda *a: [])
    with pytest.raises(SystemExit, match="step `genes`"):
        RN._unpacked_gtf("homo_sapiens", "GRCh38", 93)
    assert not (out / "genes").exists()
    RN.genes("homo_sapiens", "GRCh38", 93, build=True)
    assert "93.gtf" in os.listdir(out / "genes" / "GRCh38")
    with gzip.open(gtf_file, "rt") as fh:
        assert open(RN._unpacked_gtf("homo_sapiens", "GRCh38", 93)).read() == fh.read()
    step = next(s for s in STP.STEPS if s.name == "genes")
    assert "genes/GRCh38/*.gtf" in _own(step, "homo_sapiens")


def test_an_assemblys_junctions_are_written_by_the_index_step_alone(gtf_file, tmp_path, monkeypatch):
    # align reads them: a file that is not there stops it, and it writes nothing in the index's folder
    from idtrack_reproducibility.experiments.recount import align as AL
    from idtrack_reproducibility.experiments.recount import run as RN
    from idtrack_reproducibility.experiments.recount import steps as STP
    out = tmp_path / "experiments"
    monkeypatch.setattr(RN.LY, "path", lambda *p: str(out.joinpath(*[str(x) for x in p])))
    monkeypatch.setattr(RN, "gtf_path", lambda *a: gtf_file)
    monkeypatch.setattr(RN, "_raw", lambda url: gtf_file)
    monkeypatch.setattr(RN, "exceptions_path", lambda *a: str(tmp_path / "none.tsv"))
    monkeypatch.setitem(RN.S.RELEASES, ("homo_sapiens", "GRCh38"), [93, 94])

    def build_index(genome, out_dir, threads, mask=None):
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, "chrName.txt"), "w") as fh:
            fh.write("1\n")
        return out_dir

    monkeypatch.setattr(AL, "build_index", build_index)
    (out / "reference" / "GRCh38").mkdir(parents=True)
    (out / "reference" / "GRCh38" / "chrName.txt").write_text("1\n")
    with pytest.raises(SystemExit, match="step `index`"):
        RN.junctions_path("homo_sapiens", "GRCh38")
    assert os.listdir(out / "reference" / "GRCh38") == ["chrName.txt"]
    RN.index("homo_sapiens", "GRCh38", 1)
    assert os.path.exists(out / "reference" / "GRCh38" / "junctions_93_94.tsv")
    assert RN.junctions_path("homo_sapiens", "GRCh38") == str(out / "reference" / "GRCh38" / "junctions_93_94.tsv")
    step = next(s for s in STP.STEPS if s.name == "index")
    assert "reference/GRCh38/junctions_*.tsv" in _own(step, "homo_sapiens")


def test_the_routes_step_leaves_the_names_steps_file_alone(gtf_file, tmp_path, monkeypatch):
    # `a_genes.tsv` is the step `names`'s output, read by the updaters and by IDTrack's answers while routes run
    from idtrack_reproducibility.experiments.recount import routes as RT
    from idtrack_reproducibility.experiments.recount import run as RN
    out = tmp_path / "experiments"
    monkeypatch.setattr(RN.LY, "path", lambda *p: str(out.joinpath(*[str(x) for x in p])))
    monkeypatch.setattr(RN, "gtf_path", lambda *a: gtf_file)
    monkeypatch.setattr(RN, "par_intervals", lambda *a: [])
    g, e = RN.genes("mus_musculus", "GRCm39", 93, build=True)
    folder = tmp_path / "routes"
    folder.mkdir()
    RT.write_local(g, e, g, e, 93, 94, "mus_musculus", str(folder), walk=False)
    assert "exact_id.tsv" in os.listdir(folder) and "a_genes.tsv" not in os.listdir(folder)


def test_every_file_of_the_index_the_aligner_reads_is_declared_by_the_index_step():
    # align reads the index folder whole (STAR's --genomeDir): every file STAR reads there is the step index's
    import fnmatch
    from idtrack_reproducibility.experiments.recount import steps as STP
    step = next(s for s in STP.STEPS if s.name == "index")
    for name in ("Genome", "SA", "SAindex", "chrName.txt", "chrLength.txt", "chrStart.txt", "chrNameLength.txt",
                 "genomeParameters.txt"):
        assert any(fnmatch.fnmatch(f"reference/GRCh38/{name}", w) for w in _own(step, "homo_sapiens")), name


def test_every_route_the_score_reads_is_declared_by_the_routes_step(gtf_file, tmp_path, monkeypatch):
    # score reads every route file of a pair's folder (`score.write`): each is the step routes's declared output
    import fnmatch
    from idtrack_reproducibility.experiments.recount import routes as RT
    from idtrack_reproducibility.experiments.recount import run as RN
    from idtrack_reproducibility.experiments.recount import steps as STP
    out = tmp_path / "experiments"
    monkeypatch.setattr(RN.LY, "path", lambda *p: str(out.joinpath(*[str(x) for x in p])))
    monkeypatch.setattr(RN, "gtf_path", lambda *a: gtf_file)
    monkeypatch.setattr(RN, "par_intervals", lambda *a: [])
    g, e = RN.genes("mus_musculus", "GRCm39", 93, build=True)
    folder = tmp_path / "routes" / "mus_musculus" / "93_94"
    (folder / "updaters").mkdir(parents=True)
    pd.DataFrame({"a_gene": ["G1"], "updated": ["A"]}).to_csv(folder / "updaters" / "limma.tsv", sep="\t", index=False)
    RT.write_names(g, str(folder))
    RT.write_local(g, e, g, e, 93, 94, "mus_musculus", str(folder), walk=False)
    step = next(s for s in STP.STEPS if s.name == "routes")
    pats = [w.replace("{organism}", "mus_musculus") for w in step.writes]
    files = sorted(f for f in os.listdir(folder) if f.endswith(".tsv") and f != "a_genes.tsv")
    assert "exact_symbol.tsv" in files and "limma.tsv" in files
    for f in files:
        assert any(fnmatch.fnmatch(f"routes/mus_musculus/93_94/{f}", w) for w in pats), f
    assert not any(fnmatch.fnmatch("routes/mus_musculus/93_94/a_genes.tsv", w) for w in pats)
    assert not any(fnmatch.fnmatch("routes/mus_musculus/93_94/idtrack_9.9.9.tsv", w) for w in pats)


def test_no_steps_force_removes_a_file_another_step_declares(tmp_path, monkeypatch):
    # every removal of `--force` goes through the one list `cli.forced`; none lies under another step's declared output
    import ast
    import fnmatch
    from idtrack_reproducibility import config as CFG
    from idtrack_reproducibility.experiments.recount import cli as CLI
    from idtrack_reproducibility.experiments.recount import layout as LY
    from idtrack_reproducibility.experiments.recount import steps as STP
    here = os.path.dirname(CLI.__file__)
    for name in ("cli.py", "run.py"):
        tree = ast.parse(open(os.path.join(here, name)).read())
        for fn in [n for n in ast.walk(tree) if isinstance(n, ast.FunctionDef) and n.name != "_remove"]:
            calls = [c for c in ast.walk(fn) if isinstance(c, ast.Call) and isinstance(c.func, ast.Attribute)
                     and c.func.attr in ("remove", "unlink", "rmtree")]
            assert not calls, f"{name}:{fn.name} removes a file outside `_remove`"
    cfg = tmp_path / "idtrack-repro.toml"
    cfg.write_text(f'[data]\nroot = "{tmp_path / "data"}"\n[experiments]\nlabel = "9.9.9"\n')
    monkeypatch.setenv("IDTRACK_REPRO_CONFIG", str(cfg))
    CFG.reset()
    try:
        base = LY.base()
        checked = 0
        for step in [s for s in STP.STEPS if s.force and s.module == ".cli"]:
            for org in step.organisms:
                others = [w.replace("{label}", "*") for s in STP.STEPS
                          if s.name != step.name for w in _own(s, org)]
                lib = step.args[step.args.index("--library") + 1] if "--library" in step.args else None
                for item in CLI.items(step.args[0], org, lib):
                    a = CLI.parser().parse_args([step.args[0], "--organism", org, *item])
                    for p in CLI.forced(a):
                        rel = os.path.relpath(p, base).split(os.sep)
                        for w in others:
                            seg = w.split("/")
                            assert not fnmatch.fnmatch("/".join(seg[:len(rel)]), "/".join(rel)) and \
                                not fnmatch.fnmatch("/".join(rel), "/".join(seg[:len(rel)])), (step.name, rel, w)
                        checked += 1
        assert checked > 100
    finally:
        CFG.reset()


FAMILY_WRITES = {
    "align": {"align/*/GRC*/Aligned.out.bam", "align/*/GRC*/Log.final.out"},
    "assign": {"assign/*/GRC*/exon50/*.parquet", "assign/*/GRC*/genebody50/*.parquet",
               "assign/*/GRC*/antisense_genebody50/*.parquet"},
    "molecules": {"molecules/*/GRC*/exon50/*.parquet", "molecules/*/GRC*/genebody50/*.parquet",
                  "molecules/*/GRC*/cells.tsv"},
    "truth": {f"truth/*/{rule}/*/{name}" for rule in ("exon50", "genebody50")
              for name in ("table.parquet", "classes.tsv", "summary.json")},
    "score": {f"truth/*/*/*/{name}" for name in (
        "scores_{label}.tsv", "scores_{label}_sealed.tsv", "paired_{label}.tsv", "paired_{label}_sealed.tsv",
        "kept_id_moved_{label}.tsv", "genes_*.tsv", "genes_idtrack*_{label}_sealed.tsv", "genes_hybrid_*_sealed.tsv",
        "markers.tsv", "beyond_relabelling.tsv")},
}
"""What every library's unit of each family writes: the units together write what one step for every library would
(the scoring's files as `score.write` writes them, held by the test that every file it writes is declared)."""


def test_the_per_library_units_together_write_what_the_one_step_wrote_and_none_writes_anothers():
    import fnmatch
    from idtrack_reproducibility.experiments.recount import steps as STP
    by_name = {s.name: s for s in STP.STEPS}
    for family, single in FAMILY_WRITES.items():
        assert family not in by_name, family  # the one step is gone: a dependant names the family's units
        units = [by_name[f"{family}_{lib}"] for lib in S.LIBRARIES]
        assert STP.units_of(family) == tuple(f"{family}_{lib}" for lib in S.LIBRARIES)
        for lib, u in zip(S.LIBRARIES, units):
            assert u.organisms == (S.LIBRARIES[lib]["organism"],) and u.args[u.args.index("--library") + 1] == lib
            assert {w.replace(f"/{lib}/", "/*/", 1) for w in u.writes} == single, (family, lib)
            # each pattern names its library in the library's place, so no file of one unit is another's
            assert all(w.split("/")[1] == lib for w in u.writes), (family, lib)
        for lib in S.LIBRARIES:
            for other in S.LIBRARIES:
                sample = [w.replace("*", "x").replace("{label}", "v") for w in by_name[f"{family}_{lib}"].writes]
                theirs = [w.replace("{label}", "v") for w in by_name[f"{family}_{other}"].writes]
                assert (lib == other) == any(fnmatch.fnmatch(x, t) for x in sample for t in theirs), (lib, other)


def test_vendor_filters(gtf_file):
    assert G.vendor_2018(gtf_file) == {"G1", "G2", "G4"}
    # 2020: lincRNA counts as lncRNA before release 99; a readthrough transcript does not keep its gene
    assert G.vendor_2020(gtf_file) == {"G1", "G2"}


def test_junction_union(gtf_file, tmp_path):
    from idtrack_reproducibility.experiments.recount import align as AL
    out = AL.junctions([gtf_file, gtf_file], str(tmp_path / "sj.tsv"))
    assert open(out).read() == "1\t201\t299\t+\n"  # T1's one intron, once although two GTFs hold it


def test_make_unique():
    assert G.make_unique(["AB", "BC", "AB", "AB", "", ""]) == ["AB", "BC", "AB-1", "AB-2", "", ""]
    assert G.make_unique(["AB", "AB-1", "AB"]) == ["AB", "AB-1", "AB-2"]


# ---------- assignment and molecules ----------


def test_parse_core(tmp_path):
    k = lambda cb, umi: (cb << BC.UMI_BITS) | umi  # noqa: E731
    core = tmp_path / "x.bam.featureCounts"
    core.write_text("0_3_7\tAssigned\t1\tG1\n1_3_7\tAssigned\t2\tG1,G2\n2_4_1\tUnassigned_NoFeatures\t-1\tNA\n")
    out = str(tmp_path / "a.parquet")
    assert AS.parse_core(str(core), out) == 3
    t = pq.read_table(out).to_pandas()
    assert list(t["serial"]) == [0, 1, 2]
    assert list(t["key"]) == [k(3, 7), k(3, 7), k(4, 1)]
    assert list(t["genes"].astype(object))[:2] == ["G1", "G1,G2"] and pd.isna(t["genes"].iloc[2])


def test_assign_rules_are_stated():
    for rule in AS.RULES:
        cmd = AS.command("x.bam", "x.gtf", rule, "w", 2)
        assert "-O" in cmd and cmd[cmd.index("-s") + 1] == ("2" if rule in AS.ANTISENSE else "1")
    assert AS.RULES["exon50"][AS.RULES["exon50"].index("--fracOverlap") + 1] == "0.5"


def test_read_classes(tmp_path):
    def w(name, genes, order=(0, 1, 2, 3)):
        p = str(tmp_path / f"{name}.parquet")
        keys = [1, 1, 2, 3]
        pq.write_table(pa.table({"serial": pa.array(list(order), pa.int64()),
                                 "key": pa.array([keys[i] for i in order], pa.int64()),
                                 "genes": pa.array([genes[i] for i in order], pa.string())}), p)
        return p
    out = str(tmp_path / "c.parquet")
    counts = AS.read_classes(w("e", ["G1", None, None, None]), w("g", ["G1", "G1", None, None]),
                             w("a", [None, None, "G2", None], order=(3, 1, 0, 2)), out)
    assert counts == dict(exonic=1, intronic=1, antisense=1, intergenic=1)
    assert list(pq.read_table(out).column("class").to_pylist()) == ["exonic", "intronic", "antisense", "intergenic"]
    # in ranges of barcodes: the same classes
    def w2(name, genes):
        p = str(tmp_path / f"{name}2.parquet")
        keys = [BC.molecule_key([cb], [1])[0] for cb in (0, 1, 2, 3)]
        pq.write_table(pa.table({"serial": pa.array([3, 2, 1, 0], pa.int64()), "key": pa.array(keys[::-1], pa.int64()),
                                 "genes": pa.array(genes[::-1], pa.string())}), p)
        return p
    out2 = str(tmp_path / "c2.parquet")
    counts2 = AS.read_classes(w2("e", ["G1", None, None, None]), w2("g", ["G1", "G1", None, None]),
                              w2("a", [None, None, "G2", None]), out2, chunk_reads=1)
    assert counts2 == counts


def _reads(rows):
    return pa.table({"key": pa.array([r[0] for r in rows], pa.int64()),
                     "genes": pa.array([r[1] for r in rows], pa.string())})


def test_molecule_rule():
    t = MO.from_reads(_reads([
        (1, "G1"), (1, "G1"), (1, "G2"), (1, None),  # one: G1 (2 votes over 1)
        (2, "G1"), (2, "G2"),  # several: tie
        (3, None), (3, None),  # none
        (4, "G1,G2"), (4, "G1,G2"), (4, "G2,G3"),  # several: the set most multi-gene reads hold
        (5, "G3"), (5, "G1,G3"),  # one: single-gene reads decide
    ])).to_pandas().set_index("key")
    assert t.loc[1, "status"] == "one" and t.loc[1, "genes"] == "G1" and t.loc[1, "n_support"] == 2
    assert t.loc[1, "n_reads"] == 4
    assert t.loc[2, "status"] == "several" and t.loc[2, "genes"] == "G1;G2"
    assert t.loc[3, "status"] == "none" and t.loc[3, "genes"] == ""
    assert t.loc[4, "status"] == "several" and t.loc[4, "genes"] == "G1;G2"
    assert t.loc[5, "status"] == "one" and t.loc[5, "genes"] == "G3"


def test_molecule_filter_removes_genes_only():
    t = MO.from_reads(_reads([(1, "G1,G2"), (1, "G2"), (2, "G2")]), drop={"G2"}).to_pandas().set_index("key")
    assert t.loc[1, "status"] == "one" and t.loc[1, "genes"] == "G1"
    assert t.loc[2, "status"] == "none"


def test_call_cells():
    keys = BC.molecule_key(np.repeat([0, 1, 2], [1000, 900, 50]), np.arange(1950))
    idx, n = MO.call_cells(keys, expected=2)
    assert list(idx) == [0, 1]


# ---------- truth, routes, scores ----------


def _mol(path, rows):
    pq.write_table(pa.table({"key": pa.array([r[0] for r in rows], pa.int64()),
                             "status": [r[1] for r in rows], "genes": [r[2] for r in rows],
                             "n_reads": pa.array([1] * len(rows), pa.int32()),
                             "n_support": pa.array([1] * len(rows), pa.int32())}), path)


@pytest.fixture
def truth_case(tmp_path):
    # gene X: 20 molecules to Y (renamed); gene S: 10 to S1, 10 to S2 (split); gene N: 20 to none; gene K: 18 kept,
    # 2 to several; gene M: 11 to M, 6 none, 3 to Q (mixed)
    a, b = [], []
    k = 0

    def add(ga, sb, gb, n):
        nonlocal k
        for _ in range(n):
            a.append((k, "one", ga))
            b.append((k, sb, gb))
            k += 1
    add("X", "one", "Y", 20)
    add("S", "one", "S1", 10)
    add("S", "one", "S2", 10)
    add("N", "none", "", 20)
    add("K", "one", "K", 18)
    add("K", "several", "K;Z", 2)
    add("M", "one", "M", 11)
    add("M", "none", "", 6)
    add("M", "one", "Q", 3)
    a.append((k, "none", "")), b.append((k, "one", "W"))
    pa_, pb = str(tmp_path / "a.parquet"), str(tmp_path / "b.parquet")
    _mol(pa_, a)
    _mol(pb, b)
    out = str(tmp_path / "truth")
    TR.write(pa_, pb, None, out)
    return out


def test_truth_classes(truth_case):
    cl = pd.read_csv(os.path.join(truth_case, "classes.tsv"), sep="\t", keep_default_na=False).set_index("a_gene")
    assert cl.loc["X", "class"] == "one_gene" and cl.loc["X", "top_gene"] == "Y"
    assert cl.loc["S", "class"] == "split"
    assert cl.loc["N", "class"] == "nowhere"
    assert cl.loc["K", "class"] == "one_gene" and cl.loc["K", "top_gene"] == "K"
    assert cl.loc["M", "class"] == "mixed"
    s = json.load(open(os.path.join(truth_case, "summary.json")))
    assert s["molecules_a_one"] == 100 and s["molecules_a_none"] == 1
    assert s["fate_of_a_one"] == dict(kept_same_id=29, another_gene=43, several=2, none=26, unaligned=0)
    assert s["thresholds"]["min_molecules"] == 20 and len(s["thresholds_sha256"]) == 64


def test_every_file_of_a_truth_folder_is_declared_by_the_truth_step(truth_case):
    # the stricter row reads `classes.tsv` and the tables read `summary.json`: both are the truth step's outputs
    import fnmatch

    from idtrack_reproducibility.experiments.recount import steps as STP
    step = next(s for s in STP.STEPS if s.name == "truth_pbmc_1k_v3")
    for rule in ("exon50", "genebody50"):
        for name in os.listdir(truth_case):
            path = f"truth/pbmc_1k_v3/{rule}/75_{TARGET}/{name}"
            assert any(fnmatch.fnmatch(path, w) for w in step.writes), path


@pytest.mark.parametrize("markers", [{"K": ["1"]}, None])
def test_every_file_the_scoring_writes_is_declared_and_every_sealed_one_is_sealed(truth_case, tmp_path, markers):
    """`score.write` in a pair's truth folder, with the vendor's markers and without: every file it adds to the truth
    step's is a declared output of the library's `score` unit, a `_sealed` file is in `SEALED` and no other file is,
    and every declared output is met (a unit that ends without one fails)."""
    import fnmatch

    from idtrack_reproducibility.experiments.recount import steps as STP
    # the truth case's molecules with b's genes, as the truth step reads them (the class of ids kept while moved)
    folder = str(tmp_path / "truth_b")
    TR.write(str(tmp_path / "a.parquet"), str(tmp_path / "b.parquet"), None, folder,
             genes_b=pd.DataFrame({"gene_id": ["Y", "S1", "S2", "K", "Z", "M", "Q", "W", "X"],
                                   "gene_biotype": "protein_coding"}))
    before = set(os.listdir(folder))
    routes = tmp_path / "r_w"
    routes.mkdir()
    answers = {"X": ["Y"], "S": ["S1"], "N": [], "K": ["K"], "M": ["M"]}
    for name in ("idtrack_v9", "exact_id", "release_aware", "hybrid_seurat", "hybrid_hgnchelper", "hybrid_limma"):
        RT.write(name, answers, str(routes))
    SC.write(folder, str(routes), markers=markers, label="v9", organism="homo_sapiens")
    lib = "pbmc_1k_v3"
    step = next(s for s in STP.STEPS if s.name == f"score_{lib}")
    pats = [w.replace("{label}", "v9") for w in step.writes]
    sealed = [p.replace("{label}", "v9") for p in STP.SEALED if p.startswith(f"truth/{lib}/")]
    written = sorted(set(os.listdir(folder)) - before)
    assert {"genes_hybrid_limma_sealed.tsv", "genes_idtrack_v9_sealed.tsv", "genes_oracle.tsv", "markers.tsv",
            "beyond_relabelling.tsv", "paired_v9.tsv", "kept_id_moved_v9.tsv"} <= set(written)
    for rule in ("exon50", "genebody50"):
        paths = [f"truth/{lib}/{rule}/93_{TARGET}/{f}" for f in written]
        for p in paths:
            assert any(fnmatch.fnmatch(p, w) for w in pats), p
            assert p.endswith("_sealed.tsv") == any(fnmatch.fnmatch(p, x) for x in sealed), p
        for w in pats:
            assert any(fnmatch.fnmatch(p, w) for p in paths), w


def test_scores(truth_case, tmp_path):
    routes = tmp_path / "routes"
    routes.mkdir()
    RT.write("exact_id", {"X": [], "S": [], "N": [], "K": ["K"], "M": ["M"]}, str(routes))
    RT.write("overlap", {"X": ["Y"], "S": ["S1", "S2"], "N": ["N"], "K": ["K"], "M": ["Q"]}, str(routes))
    allf = SC.write(truth_case, str(routes))
    out = allf[allf["fold"] == "both"].set_index("route")
    assert set(allf["fold"]) == {"open", "sealed", "both"}
    e = out.loc["exact_id"]
    assert (e["right"], e["another_gene"], e["placed_no_gene"]) == (29, 3, 8)
    assert (e["dropped_had_gene"], e["dropped_no_gene"]) == (40, 20)
    r = out.loc["overlap"]
    assert (r["right"], r["another_gene"]) == (20 + 18 + 3, 11)
    assert r["genes_answered_several"] == 1 and r["genes_several_with_top"] == 1
    o = out.loc["oracle"]
    assert o["right"] == 20 + 10 + 18 + 11 and o["right"] >= r["right"]
    beyond = pd.read_csv(os.path.join(truth_case, "beyond_relabelling.tsv"), sep="\t").set_index("a_gene")
    assert beyond.loc["N", "beyond"] == 20 and beyond.loc["S", "beyond"] == 10 and "X" not in beyond.index


def test_fold_is_the_salted_hash():
    import hashlib
    for g in ("ENSG00000000003", "ENSG00000141510", "X"):
        h = int(hashlib.sha256(("idtrack-fold-2026-11-30:" + g).encode()).hexdigest()[:8], 16)
        assert FO.fold(g) == ("sealed" if h % 2 else "open")
    assert {FO.fold(f"ENSG{i:011d}") for i in range(20)} == {"open", "sealed"}


def test_every_route_scored_on_three_halves_and_idtracks_held_out_rows_in_the_twins(truth_case, tmp_path,
                                                                                    monkeypatch):
    routes = tmp_path / "r2"
    routes.mkdir()
    RT.write("idtrack", {g: [g] for g in "XSNKM"}, str(routes))
    RT.write("exact_id", {g: [g] for g in "XSNKM"}, str(routes))
    sealed = sorted(g for g in "XSNKM" if FO.fold(g) == "sealed")
    opened = sorted(g for g in "XSNKM" if FO.fold(g) == "open")
    assert sealed and opened
    monkeypatch.setattr(FO, "seen", lambda e: frozenset({sealed[0]}) if e == "recount" else frozenset())
    out = SC.write(truth_case, str(routes), organism="homo_sapiens")
    main = out[out["part"] == "main"].set_index(["route", "fold"])
    for route in ("idtrack", "oracle"):
        assert {f for r, f in main.index if r == route} == {"open", "sealed", "both"}
        assert main.loc[(route, "open"), "judged_units"] == len(opened)
        assert main.loc[(route, "sealed"), "judged_units"] == len(sealed) - 1
        assert main.loc[(route, "both"), "judged_units"] == len(opened) + len(sealed) - 1
        assert main.loc[(route, "sealed"), "left_out_seen"] == main.loc[(route, "both"), "left_out_seen"] == 1
        assert main.loc[(route, "open"), "left_out_seen"] == 0
    pub = pd.read_csv(os.path.join(truth_case, "scores.tsv"), sep="\t")
    twin = pd.read_csv(os.path.join(truth_case, "scores_sealed.tsv"), sep="\t")
    assert set(pub.loc[pub["route"] == "idtrack", "fold"]) == {"open"}
    assert set(pub.loc[pub["route"] == "oracle", "fold"]) == {"open", "sealed", "both"}
    assert set(twin["route"]) == {"idtrack"} and set(twin["fold"]) == {"sealed", "both"}
    assert list(twin.columns) == list(pub.columns)
    pp = pd.read_csv(os.path.join(truth_case, "paired.tsv"), sep="\t")
    pt = pd.read_csv(os.path.join(truth_case, "paired_sealed.tsv"), sep="\t")
    assert set(pp.loc[pp["route"] == "idtrack", "fold"]) == {"open"} and set(pt["fold"]) == {"sealed", "both"}
    assert set(pt["route"]) == {"idtrack"}
    genes = pd.read_csv(os.path.join(truth_case, "genes_idtrack.tsv"), sep="\t")
    assert sorted(genes["a_gene"]) == opened and set(genes["fold"]) == {"open"}
    gs = pd.read_csv(os.path.join(truth_case, "genes_idtrack_sealed.tsv"), sep="\t")
    assert sorted(gs["a_gene"]) == sealed
    # an organism nothing was developed on: IDTrack's open half is held out too
    out = SC.write(truth_case, str(routes), organism="danio_rerio")
    pub = pd.read_csv(os.path.join(truth_case, "scores.tsv"), sep="\t")
    assert "idtrack" not in set(pub["route"])


def test_a_composed_route_and_its_pairs_lie_in_the_twins_on_the_held_out_halves(truth_case, tmp_path, monkeypatch):
    """The two-line recipe (the id, else an updater's symbol) draws on two sources: its rows, its genes' table and
    every pair it is part of, as route or baseline, lie in the sealed twins on the halves held out, as IDTrack's do."""
    routes = tmp_path / "r3"
    routes.mkdir()
    for name in ("idtrack", "exact_id", "hybrid_hgnchelper", "hybrid_exact_symbol"):
        RT.write(name, {g: [g] for g in "XSNKM"}, str(routes))
    monkeypatch.setattr(FO, "seen", lambda e: frozenset())
    assert [SC.sealed(r) for r in ("idtrack", "exact_id", "hybrid_hgnchelper", "hybrid_exact_symbol")] == [
        True, False, True, False]
    SC.write(truth_case, str(routes), organism="homo_sapiens")
    pub = pd.read_csv(os.path.join(truth_case, "scores.tsv"), sep="\t")
    twin = pd.read_csv(os.path.join(truth_case, "scores_sealed.tsv"), sep="\t")
    assert set(pub.loc[pub["route"] == "hybrid_hgnchelper", "fold"]) == {"open"}
    assert set(twin["route"]) == {"idtrack", "hybrid_hgnchelper"}
    assert set(pub.loc[pub["route"] == "hybrid_exact_symbol", "fold"]) == {"open", "sealed", "both"}
    pp = pd.read_csv(os.path.join(truth_case, "paired.tsv"), sep="\t")
    held = pp[pp["fold"] != "open"]
    assert not len(held[held["route"].map(SC.sealed) | held["baseline"].map(SC.sealed)])
    assert {"exact_id"} <= set(held["route"])
    pt = pd.read_csv(os.path.join(truth_case, "paired_sealed.tsv"), sep="\t")
    assert len(pt[(pt["route"] == "exact_id") & (pt["baseline"] == "hybrid_hgnchelper")])
    genes = pd.read_csv(os.path.join(truth_case, "genes_hybrid_hgnchelper.tsv"), sep="\t")
    assert set(genes["fold"]) == {"open"}
    assert os.path.exists(os.path.join(truth_case, "genes_hybrid_hgnchelper_sealed.tsv"))

def test_routes_exact_and_overlap():
    ga = pd.DataFrame(dict(gene_id=["G1", "G2", "G3"], gene_name=["A", "BX", ""], order=[0, 1, 2]))
    gb = pd.DataFrame(dict(gene_id=["G1", "H2", "H3"], gene_name=["Z", "BX", "BX"], order=[0, 1, 2]))
    assert RT.exact_id(ga, gb) == {"G1": ["G1"], "G2": [], "G3": []}
    assert RT.exact_symbol(ga, gb) == {"G1": [], "G2": ["H2"], "G3": []}
    assert RT.by_symbol({"G1": "Z", "G2": "BX-1;Q"}, gb) == {"G1": ["G1"], "G2": ["H3"]}
    assert RT.hybrid(RT.exact_id(ga, gb), RT.exact_symbol(ga, gb)) == {"G1": ["G1"], "G2": ["H2"], "G3": []}
    ea = pd.DataFrame(dict(gene_id=["G1", "G1", "G2"], seqname="1", strand=["+", "+", "-"],
                           start=[100, 300, 1000], end=[200, 400, 1100]))
    eb = pd.DataFrame(dict(gene_id=["P", "Q", "R"], seqname="1", strand=["+", "+", "+"],
                           start=[150, 190, 1000], end=[350, 400, 1100]))
    ov = RT.overlap(ea, eb)
    assert ov["G1"] == ["Q"]  # P: 51 + 51 = 102 bases; Q: 11 + 101 = 112 bases
    assert ov["G2"] == []  # R is on the other strand


# ---------- sources and the store ----------


def test_addresses():
    assert S.gtf_url("homo_sapiens", "GRCh38", 93).endswith("release-93/gtf/homo_sapiens/Homo_sapiens.GRCh38.93.gtf.gz")
    assert S.genome_url("homo_sapiens", "GRCh37", 75).endswith("Homo_sapiens.GRCh37.75.dna.primary_assembly.fa.gz")
    assert S.genome_url("homo_sapiens", "GRCh38", 115).endswith("Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz")
    assert S.store_path(S.LIBRARIES["pbmc_1k_v3"]["reads"]) == "vendor/3.0.0/pbmc_1k_v3/pbmc_1k_v3_fastqs.tar"


def test_bsd_sum(tmp_path):
    p = tmp_path / "f"
    p.write_bytes(b"hello\n")
    assert STO.bsd_sum(str(p)) == (36979, 1)  # `sum -r` of the same bytes


class _Resp:
    def __init__(self, status, body, headers):
        self.status_code, self.body, self.headers = status, body, headers

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False

    def iter_content(self, n):
        yield self.body


class _Session:
    def __init__(self, body):
        self.body, self.asked = body, []

    def get(self, url, headers=None, stream=True, timeout=None):
        self.asked.append((headers.get("Range"), headers.get("If-Range")))
        if headers.get("Range") and headers.get("If-Range") == '"v1"':
            start = int(headers["Range"].split("=")[1].rstrip("-"))
            return _Resp(206, self.body[start:], {"Content-Range": f"bytes {start}-/{len(self.body)}", "ETag": '"v1"'})
        return _Resp(200, self.body, {"Content-Length": str(len(self.body)), "ETag": '"v1"'})


def test_store_fetches_once_and_continues_a_part(tmp_path, monkeypatch):
    import json
    monkeypatch.setattr(STO, "PAUSE", 0.0)
    st = STO.Store(str(tmp_path / "raw"))
    url = S.VENDOR + "/x/y.h5"
    part = tmp_path / "raw" / "vendor" / "x" / "y.h5.part"
    part.parent.mkdir(parents=True)
    part.write_bytes(b"abc")
    line = json.dumps(dict(part="vendor/x/y.h5.part", validator='"v1"'))  # the part's validator, recorded
    (tmp_path / "raw" / "headers.jsonl").write_text(line + "\n")
    sess = _Session(b"abcdefgh")
    p = st.fetch(url, session=sess)
    assert open(p, "rb").read() == b"abcdefgh" and sess.asked == [("bytes=3-", '"v1"')]
    assert part.read_bytes() == b"abc"  # its bytes were copied into the store's own new part: it stays as it is
    st.fetch(url, session=sess)  # complete: not asked again
    assert sess.asked == [("bytes=3-", '"v1"')]
    assert st.verify() == []
    rows = st.rows()
    assert len(rows) == 1 and rows[0]["status"] == "complete" and rows[0]["bytes"] == "8"


# ---------- the full run: assemblies, chunks, lifts, masks, reads of other layouts ----------


def test_pairs_and_assemblies():
    assert S.assembly_of("homo_sapiens", 75) == "GRCh37" and S.assembly_of("mus_musculus", 102) == "GRCm38"
    hp = S.pairs("homo_sapiens")
    assert (75, 115) in hp and (75, 76) in hp and (114, 115) in hp and (76, 84) in hp
    assert (75, TARGET) in hp and (115, TARGET) in hp and (84, TARGET) in hp
    assert all(a < b for a, b in hp) and max(x for p in hp for x in p) == TARGET
    assert (102, 104) in S.pairs("mus_musculus")


def test_updaters_run_every_pair_or_the_one_given(tmp_path, monkeypatch):
    from idtrack_reproducibility.experiments.recount import rtools as RTO
    ran = []
    monkeypatch.setattr(RTO.RN, "routes_dir", lambda o, a, b: str(tmp_path / f"{a}_{b}"))
    monkeypatch.setattr(RTO.subprocess, "run", lambda cmd, check: ran.append(os.path.basename(cmd[2])))
    RTO.main(["--organism", "homo_sapiens", "--rscript", "Rscript", "--a", "93", "--b", str(TARGET)])
    assert ran == [f"93_{TARGET}"]
    (tmp_path / f"93_{TARGET}" / "updaters").mkdir(parents=True)
    (tmp_path / f"93_{TARGET}" / "updaters" / "versions.tsv").write_text("tool\tversion\n")
    ran.clear()
    RTO.main(["--organism", "homo_sapiens", "--rscript", "Rscript"])
    assert len(ran) == len(S.pairs("homo_sapiens")) - 1 and f"93_{TARGET}" not in ran  # a pair with its answers: kept


def test_steps_are_declared_for_the_spine_and_the_items_fan_out():
    from idtrack_reproducibility.experiments.recount import cli as CL
    from idtrack_reproducibility.experiments.recount import steps as STP
    names = [s.name for s in STP.STEPS]
    for i, s in enumerate(STP.STEPS):
        assert all(x in names[:i] for x in s.after if ":" not in x), s.name
    human = sum(1 for v in S.LIBRARIES.values() if v["organism"] == "homo_sapiens")
    assert human == 5 + len(S.FRESH_ORDER)  # the counted libraries and the fresh test's further ones
    assert len(CL.items("align", "homo_sapiens")) == 2 * human and len(CL.items("align", "mus_musculus")) == 4
    tr = CL.items("truth", "homo_sapiens")
    assert len(tr) == human * 2 * len(S.pairs("homo_sapiens"))
    assert tr[0][tr[0].index("--a") + 1] == "75"  # the pairs across assemblies first


def test_cross_assembly_join_marks_unaligned(tmp_path):
    a, b = str(tmp_path / "a.parquet"), str(tmp_path / "b.parquet")
    _mol(a, [(1 << BC.UMI_BITS | 1, "one", "G1"), (1 << BC.UMI_BITS | 2, "one", "G1"), (2 << BC.UMI_BITS | 1, "one", "G2")])
    _mol(b, [(1 << BC.UMI_BITS | 1, "one", "H1")])
    out = str(tmp_path / "t")
    TR.write(a, b, None, out, same_alignment=False)
    t = pd.read_parquet(os.path.join(out, "table.parquet")).set_index(["a_gene", "b"])["molecules"].to_dict()
    assert t == {("G1", "H1"): 1, ("G1", "unaligned"): 1, ("G2", "unaligned"): 1}
    with pytest.raises(SystemExit):
        TR.write(a, b, None, str(tmp_path / "t2"), same_alignment=True)


def test_kept_id_moved_class(tmp_path):
    a, b = str(tmp_path / "a.parquet"), str(tmp_path / "b.parquet")
    rows_a = [(k, "one", "G1") for k in range(25)]
    rows_b = [(k, "one", "G9") for k in range(25)]
    _mol(a, rows_a)
    _mol(b, rows_b)
    gb = pd.DataFrame(dict(gene_id=["G1", "G9"], gene_biotype=["lncRNA", "protein_coding"]))
    out = str(tmp_path / "t")
    TR.write(a, b, None, out, genes_b=gb)
    cl = pd.read_csv(os.path.join(out, "classes.tsv"), sep="\t").set_index("a_gene")
    assert bool(cl.loc["G1", "kept_id_moved"]) and cl.loc["G1", "own_id_share"] == 0
    routes = tmp_path / "r"
    routes.mkdir()
    RT.write("exact_id", {"G1": ["G1"]}, str(routes))
    SC.write(out, str(routes), label="v9")
    assert os.path.exists(os.path.join(out, "scores_v9.tsv"))
    km = pd.read_csv(os.path.join(out, "kept_id_moved_v9.tsv"), sep="\t").set_index("a_gene")
    assert km.loc["G1", "successor_molecules"] == 25 and km.loc["G1", "own_id_molecules"] == 0
    assert km.loc["G1", "exact_id_verdict"] == "misplaced" and km.loc["G1", "oracle_verdict"] == "right"


def test_molecules_by_chunks_equal_the_whole(tmp_path):
    rows = [(BC.molecule_key([cb], [u])[0], g) for cb in range(5) for u in range(3) for g in ("G1", "G1", "G2", None)]
    p = str(tmp_path / "reads.parquet")
    pq.write_table(pa.table({"serial": pa.array(range(len(rows)), pa.int64()),
                             "key": pa.array([r[0] for r in rows], pa.int64()),
                             "genes": pa.array([r[1] for r in rows], pa.string())}), p)
    whole = MO.from_reads(pq.read_table(p, columns=["key", "genes"])).to_pandas()
    out = str(tmp_path / "m" / "exon50" / "93.parquet")
    MO.molecules(p, out, chunk_reads=7)
    parts = pq.read_table(out).to_pandas()
    pd.testing.assert_frame_equal(whole.reset_index(drop=True), parts.reset_index(drop=True))
    assert os.path.exists(str(tmp_path / "m" / "cells.tsv"))


def test_chain_lift(tmp_path):
    from idtrack_reproducibility.experiments.recount import lift as LF
    p = tmp_path / "c.chain"
    # source 1:100-199 (0-based 100..200) -> target 1:1100-1199; gap; source 300-349 -> target 1300-1349
    p.write_text("chain 1000 1 1000 + 100 350 1 5000 + 1100 1350 1\n100 100 100\n50\n\n"
                 "chain 900 2 1000 + 0 50 2 1000 - 0 50 2\n50\n")
    c = LF.Chain(str(p))
    assert c.lift("1", 151, 160, "+") == [("1", 1151, 1160, "+")]
    assert c.lift("1", 190, 320, "+") == [("1", 1190, 1200, "+"), ("1", 1301, 1320, "+")]
    assert c.lift("1", 250, 260, "+") == []
    assert c.lift("2", 1, 10, "+") == [("2", 991, 1000, "-")]


def test_chainless_identical_sequence_carried(tmp_path):
    from idtrack_reproducibility.experiments.recount import lift as LF
    p = tmp_path / "c.chain"
    p.write_text("chain 1000 1 1000 + 100 200 1 5000 + 1100 1200 1\n100\n")
    a, b = tmp_path / "a.fa", tmp_path / "b.fa"
    a.write_text(">1 chromosome\n" + "A" * 1000 + "\n>same\nACGT\nacgt\n>differs\nACGTACGT\n>only_a\nAC\n")
    b.write_text(">1\n" + "C" * 5000 + "\n>same scaffold\nACGTACGT\n>differs\nACGTACGA\n")
    da, db = LF.sequence_digests(str(a)), LF.sequence_digests(str(b))
    assert da["same"] == db["same"] and da["differs"][0] == db["differs"][0] and da["differs"] != db["differs"]
    carry = LF.carried(str(p), da, db)
    assert carry == ["same"]  # a chain's sequence is never carried; a differing or missing one is not
    c = LF.Chain(str(p), carry=carry)
    assert c.lift("same", 2, 5, "-") == [("same", 2, 5, "-")]
    assert c.lift("differs", 2, 5, "+") == [] and c.lift("only_a", 1, 2, "+") == []
    assert c.lift("1", 151, 160, "+") == [("1", 1151, 1160, "+")]
    assert c.lift("1", 250, 260, "+") == []  # outside the chain's blocks: dropped, as before
    ex = pd.DataFrame({"gene_id": ["g", "h"], "seqname": ["same", "differs"], "strand": ["+", "+"], "start": [1, 1],
                       "end": [4, 4]})
    assert LF.lift_exons(ex, c).values.tolist() == [["g", "same", "+", 1, 4]]


def test_par_mask(tmp_path):
    from idtrack_reproducibility.experiments.recount import align as AL
    ex = tmp_path / "115.tsv"
    ex.write_text("seqname\tstart\tend\ttype\tref_seqname\tref_start\tref_end\n"
                  "Y\t3\t5\tPAR\tX\t3\t5\nP1\t1\t9\tPATCH_FIX\t1\t1\t9\n")
    regions = AL.par_regions(str(ex))
    assert regions == [("Y", 3, 5)]
    g = tmp_path / "g.fa.gz"
    with gzip.open(g, "wt") as fh:
        fh.write(">X x\nACGTACGT\n>Y y\nACGTACGT\n")
    out = str(tmp_path / "g.fa")
    st = AL.masked_genome(str(g), regions, out)
    assert open(out).read() == ">X x\nACGTACGT\n>Y y\nACNNNCGT\n" and st["bases"] == 3
    genes = pd.DataFrame(dict(seqname=["X", "X", "Y"], start=[1, 10, 3], end=[4, 20, 4]))
    assert list(G.regions(genes, [("X", 3, 5)])) == ["PAR", "main", "main"]


def _gz(text):
    import io
    b = io.BytesIO()
    with gzip.GzipFile(fileobj=b, mode="wb") as fh:
        fh.write(text.encode())
    return b.getvalue()


def test_prepare_reads_the_first_chemistry(tmp_path):
    import io
    import shutil
    import tarfile
    from idtrack_reproducibility.experiments.recount import reads as RD
    if not shutil.which("pigz"):
        pytest.skip("pigz is not installed")
    ra = "@r1\nACGTACGTAC\n+\nIIIIIIIIII\n@r1u\nAAAACCCCGG\n+\nIIIIIIIIII\n" \
         "@r2\nTTTTGGGGCC\n+\nIIIIIIIIII\n@r2u\nAAAANCCCGG\n+\nIIIIIIIIII\n"
    i2 = "@r1\nACGTACGTACGTAC\n+\nIIIIIIIIIIIIII\n@r2\nACGTACGTACGTAC\n+\nIIIIIIIIIIIIII\n"
    tar = tmp_path / "v1.tar"
    with tarfile.open(tar, "w") as t:
        for name, text in (("f/read-RA_si-X_lane-001-chunk-001.fastq.gz", ra),
                           ("f/read-I2_si-X_lane-001-chunk-001.fastq.gz", i2)):
            data = _gz(text)
            info = tarfile.TarInfo(name)
            info.size = len(data)
            t.addfile(info, io.BytesIO(data))
    bl = tmp_path / "list.txt"
    bl.write_text("ACGTACGTACGTAC\nTTTTTTTTTTTTTT\n")
    out = str(tmp_path / "cdna.fastq.gz")
    s = RD.prepare(str(tar), str(bl), out, str(tmp_path / "s.json"), cb_length=14, umi_length=10, layout="v1")
    assert s["kept"] == 1 and s["umi_with_n"] == 1
    lines = gzip.open(out, "rt").read().splitlines()
    assert lines[0] == f"@0_0_{BC.umi_code('AAAACCCCGG')}" and lines[1] == "ACGTACGTAC"


def test_retired_reach_and_rightness_apart():
    from idtrack_reproducibility.experiments.recount import retired as RE
    t = pd.DataFrame(dict(b=["P", "Q", "none", "several"], molecules=[10, 5, 3, 2]))
    assert RE.share(t, ["P"]) == 10 and RE.share(t, []) == 0
    base = dict(library="L", fold="open", judged=True, record="none", to_recorded=0, to_no_gene=0, to_several=0,
                sequence_gene="", to_sequence=0, idtrack_answer="", to_idtrack=0, place_class="one")
    u = pd.DataFrame([dict(base, gene_id="G1", molecules=20, top_gene="P", place_gene="P", to_place=15),
                      dict(base, gene_id="G2", molecules=20, top_gene="P", place_gene="Q", to_place=2),
                      dict(base, gene_id="G3", molecules=20, top_gene="P", place_gene="", to_place=0),
                      dict(base, gene_id="G4", molecules=4, judged=False, top_gene="P", place_gene="P", to_place=4)])
    s = RE.summary(u)
    r = s[s["fold"] == "open"].set_index("group").loc["record_ends"]
    assert (r["units_judged"], r["place_names"], r["place_top"], r["place_half"]) == (3, 2, 1, 1)
    assert r["place_share_molecules"] == 17 / 60
    c = RE.summary(u, by=("library", "group", "place_class"))
    assert set(c["place_class"]) == {"one"} and list(c["fold"]) == ["open", "sealed", "both"]


@pytest.mark.parametrize("order", [("P", "Q"), ("Q", "P")])
def test_a_retired_units_top_gene_breaks_a_tie_by_the_ceilings_rule(tmp_path, monkeypatch, order):
    # two genes of the target receive the unit's molecules equally: the top gene is the ceiling's (`score.oracle`:
    # most molecules, then the smallest gene id), whatever the order of the truth's rows
    from idtrack_reproducibility.experiments.recount import retired as RE
    t = pd.DataFrame(dict(a_gene="G1", b=list(order) + ["several", "none"], molecules=[10, 10, 30, 30]))
    monkeypatch.setattr(RE.pd, "read_parquet", lambda path: t.copy())
    monkeypatch.setattr(RE.RN, "genes", lambda *a, **k: (pd.DataFrame(dict(gene_id=["P", "Q"])), None))
    monkeypatch.setattr(RE.RN, "truth_dir", lambda *a: str(tmp_path))
    monkeypatch.setattr(RE.RN, "routes_dir", lambda *a: str(tmp_path))
    pd.DataFrame(dict(a_gene=["G1"], answers=["Q"])).to_csv(tmp_path / "idtrack_v9.tsv", sep="\t", index=False)
    answers = pd.DataFrame(dict(gene_id=["G1"], release=[75], record=["none"], seq_class=[""], seq_named=[""],
                                place_rule=["P"], walk=[""], tier2=[""]))
    u = RE.units("L", "homo_sapiens", "v9", answers, 20)
    assert u["top_gene"].tolist() == ["P"] == SC.oracle(t)["G1"]
    j = RE.judge(u).iloc[0]
    assert j["place_top"] and not j["idtrack_top"]


def test_retired_summaries_on_three_halves_and_idtracks_sealed_answers_in_the_sealed_files(tmp_path, monkeypatch):
    from idtrack_reproducibility.experiments.recount import retired as RE
    ids = [f"ENSG{i:011d}" for i in range(40)]
    sealed = [g for g in ids if FO.fold(g) == "sealed"]
    monkeypatch.setattr(FO, "seen", lambda e: frozenset(sealed[:2]) if e == "recount" else frozenset())
    base = dict(library="L", judged=True, record="none", to_recorded=0, to_no_gene=0, to_several=0, sequence_gene="",
                to_sequence=0, place_class="one", molecules=20, top_gene="P", place_gene="P", to_place=20)
    u = pd.DataFrame([dict(base, gene_id=g, fold=FO.fold(g), idtrack_answer="P", to_idtrack=20) for g in ids])
    s = RE.summary(u).set_index("fold")
    n_open = sum(FO.fold(g) == "open" for g in ids)
    assert s.loc["open", "judged_units"] == n_open and s.loc["open", "left_out_seen"] == 0
    assert s.loc["sealed", "judged_units"] == len(sealed) - 2 and s.loc["sealed", "left_out_seen"] == 2
    assert s.loc["both", "judged_units"] == len(ids) - 2 and s.loc["both", "idtrack_top"] == len(ids) - 2
    # the files: the open ones hold the open half only; the sealed ones the sealed half and both, IDTrack included
    out = tmp_path / "retired"
    monkeypatch.setattr(RE.LY, "path", lambda *p: str(out.joinpath(*p[1:])) if p[0] == "retired" else str(tmp_path))
    monkeypatch.setattr(RE, "units", lambda *a, **k: u.copy())
    (tmp_path / "table.parquet").write_text("")
    monkeypatch.setattr(RE.RN, "truth_dir", lambda *a: str(tmp_path))
    monkeypatch.setattr(RE.pd, "read_csv", _fake_inputs(RE.pd.read_csv))
    RE.main(["--organism", "homo_sapiens", "--label", "v9", "--answers", "a.tsv", "--place", "p.tsv"])
    rd = lambda n: pd.read_csv(out / "v9" / n, sep="\t")  # noqa: E731
    assert set(rd("homo_sapiens_summary_open.tsv")["fold"]) == {"open"}
    assert set(rd("homo_sapiens_summary_sealed.tsv")["fold"]) == {"sealed", "both"}
    assert set(rd("homo_sapiens_units_open.tsv")["fold"]) == {"open"}
    us = rd("homo_sapiens_units_sealed.tsv")
    assert set(us["fold"]) == {"sealed"} and (us["idtrack_answer"] == "P").all()
    assert us.drop_duplicates("gene_id")["seen"].sum() == 2


def _fake_inputs(read_csv):
    """The two inputs of `retired.main` as made tables (the units are given)."""
    def fake(path, *a, **k):
        if path == "a.tsv":
            return pd.DataFrame(columns=list(k.get("usecols") or ()), dtype=str)
        if path == "p.tsv":
            return pd.DataFrame(columns=["gene_id", "release", "target", "place_class"], dtype=str)
        return read_csv(path, *a, **k)
    return fake


def test_the_costs_are_written_beside_the_tables_and_published_as_costs(tmp_path, monkeypatch):
    """A cost of a step is no measure of the units: `costs.tsv` is written, left out of the report and of `PUBLISH`,
    and published as a measured cost (`COSTS`), which no comparison reads byte for byte."""
    from idtrack_reproducibility.experiments.recount import layout as LYT
    from idtrack_reproducibility.experiments.recount import sources as SRC
    from idtrack_reproducibility.experiments.recount import steps as STS
    from idtrack_reproducibility.experiments.recount import tables as TB

    monkeypatch.setattr(SRC, "LIBRARIES", {"lib": {"organism": "homo_sapiens"}})
    monkeypatch.setattr(SRC, "pairs", lambda org: [])
    monkeypatch.setattr(LYT, "path", lambda *parts: str(tmp_path.joinpath(*parts)))
    (tmp_path / "costs").mkdir()
    (tmp_path / "costs" / "lib.tsv").write_text("kind\twhat\twall_seconds\nalign\tlib\t12\n")
    out = TB.write(str(tmp_path / "tables"), "x")
    assert (tmp_path / "tables" / "costs.tsv").exists()
    assert "costs" not in (tmp_path / "tables" / "report.md").read_text()
    assert "## vendor" in (tmp_path / "tables" / "report.md").read_text() and out
    assert not any("costs" in p for p in STS.PUBLISH) and "tables/{label}/costs.tsv" in STS.COSTS


def test_the_sealed_halfs_evidence_of_a_kept_id_is_declared_sealed_and_published_by_no_table():
    """The tables step reads IDTrack's answers, and which genes it lists can carry them: the sealed half's genes whose
    id is kept while their molecules moved are declared sealed, published only when the fold is opened."""
    from idtrack_reproducibility.experiments.recount import steps as RS
    path = "tables/{label}/kept_id_moved_evidence_sealed_half.tsv"
    assert path in RS.SEALED and path not in RS.PUBLISH
    assert any(path in s.writes for s in RS.STEPS)


def test_idtracks_answers_are_named_by_a_label_given_never_by_one_found():
    # a label taken from the checkout's tags would name the answers of the installed version after another version
    import inspect

    from idtrack_reproducibility.experiments.recount import idtrack_answers as IA
    from idtrack_reproducibility.experiments.recount import steps as STP
    assert inspect.signature(IA.answer).parameters["label"].default is inspect.Parameter.empty
    step = next(s for s in STP.STEPS if s.name == "answers")
    assert step.args[step.args.index("--label") + 1] == "{label}"
def test_forced_prepare_and_assign_remove_what_was_made_from_their_outputs(tmp_path, monkeypatch):
    """`--force` removes an item's outputs and what a later part made from them and would keep: the reads with their
    barcodes (made from the prepared reads) and featureCounts' work folder (left by a stopped run)."""
    from idtrack_reproducibility.experiments.recount import cli as CL
    from idtrack_reproducibility.experiments.recount import layout as LYT
    from idtrack_reproducibility.experiments.recount import run as RN
    lib = sorted(S.LIBRARIES)[0]
    monkeypatch.setattr(LYT, "raw", lambda: str(tmp_path / "raw"))
    monkeypatch.setattr(CL, "measured", lambda step, what, outputs, fn, threads=1: None)
    reads = str(tmp_path / "reads.fastq.gz")
    work = str(tmp_path / "a_work")
    monkeypatch.setattr(RN, "reads_path", lambda library, every=1: reads)
    monkeypatch.setattr(RN, "assign_path", lambda *a: str(tmp_path / "a.parquet"))
    for p in (reads, reads.replace(".fastq.gz", ".barcodes.fastq.gz"), str(tmp_path / "a.parquet")):
        open(p, "w").close()
    os.makedirs(work)
    open(os.path.join(work, "done"), "w").close()
    CL.main(["prepare", "--library", lib, "--force"])
    CL.main(["assign", "--library", lib, "--release", str(TARGET), "--force"])
    assert sorted(os.listdir(tmp_path)) == []


# ---------- intervals ----------


def _scored(truth_case, tmp_path, monkeypatch, label="v9"):
    """The truth case scored with IDTrack's route of `label`, an exact join and a renamer (a made route, declared as
    reading one source); one sealed gene seen."""
    routes = tmp_path / "r_iv"
    routes.mkdir()
    monkeypatch.setitem(RT.ROUTE_SOURCES, "renamer", ("renamer",))
    RT.write(f"idtrack_{label}", {"X": ["Y"], "S": ["S1"], "N": [], "K": ["K"], "M": ["M"]}, str(routes))
    RT.write("exact_id", {"X": [], "S": [], "N": [], "K": ["K"], "M": ["M"]}, str(routes))
    RT.write("renamer", {"X": ["Y"], "S": ["S1", "S2"], "N": ["N"], "K": ["K"], "M": ["Q"]}, str(routes))
    sealed = sorted(g for g in "XSNKM" if FO.fold(g) == "sealed")
    monkeypatch.setattr(FO, "seen", lambda e: frozenset({sealed[0]}) if e == "recount" else frozenset())
    SC.write(truth_case, str(routes), label=label, organism="homo_sapiens")
    return label


def test_the_intervals_hold_the_scores_shares_and_each_routes_share_of_the_ceiling(truth_case, tmp_path, monkeypatch):
    from idtrack_reproducibility.experiments.recount import intervals as IV
    label = _scored(truth_case, tmp_path, monkeypatch)
    key = dict(library="lib", rule="exon50", a=93, b=TARGET, across_assemblies=False)
    rows, twinned = IV.pair_rows(truth_case, label, key)
    t = pd.DataFrame(rows).set_index(["part", "fold", "route"])
    sc = pd.concat([pd.read_csv(os.path.join(truth_case, f"scores_{label}{x}.tsv"), sep="\t")
                    for x in ("", "_sealed")])
    sc = sc.set_index(["part", "fold", "route"])
    assert set(t.index) == set(sc.index) and twinned == {f"idtrack_{label}"}
    for k, r in t.iterrows():
        s = sc.loc[k]
        assert r["genes"] == s["genes"] and r["molecules"] == s["molecules"]
        assert r["judged_units"] == s["judged_units"] and r["left_out_seen"] == s["left_out_seen"]
        for e in ("right_share", "another_gene_share"):
            assert r[e] == pytest.approx(s[e])
            assert r[f"{e}_low"] <= r[e] + 1e-12 and r[e] <= r[f"{e}_high"] + 1e-12
        ceiling = sc.loc[(k[0], k[1], "oracle"), "right"]
        assert r["relabel_share"] == pytest.approx(s["right"] / ceiling)
    both = t.xs(("main", "both"), level=("part", "fold"))
    assert (both.loc["oracle", ["relabel_share", "relabel_share_low", "relabel_share_high"]] == 1).all()
    assert both.loc["exact_id", "right_share_low"] < both.loc["exact_id", "right_share_high"]
    assert (t["bootstraps"] == IV.BOOTSTRAPS).all() and (t["seed"] == IV.SEED).all()
    # the draws are the cell's own: the same rows again, and a route's interval does not move with another route
    assert IV.pair_rows(truth_case, label, key)[0] == rows
    os.remove(os.path.join(truth_case, "genes_renamer.tsv"))
    sc0 = pd.read_csv(os.path.join(truth_case, f"scores_{label}.tsv"), sep="\t")
    sc0[sc0["route"] != "renamer"].to_csv(os.path.join(truth_case, f"scores_{label}.tsv"), sep="\t", index=False)
    fewer = pd.DataFrame(IV.pair_rows(truth_case, label, key)[0]).set_index(["part", "fold", "route"])
    pd.testing.assert_frame_equal(fewer, t.drop(index="renamer", level="route").loc[fewer.index])


def test_a_bootstrap_resample_draws_as_many_genes_as_the_half_holds():
    from idtrack_reproducibility.experiments.recount import intervals as IV
    v = np.column_stack([np.ones(7), np.arange(7.0)])
    s = IV.resample_sums(v, IV.cell_seed("x"), n_boot=600)
    assert s.shape == (600, 2) and (s[:, 0] == 7).all() and s[:, 1].min() >= 0 and s[:, 1].max() <= 42
    assert (IV.resample_sums(v, IV.cell_seed("x"), n_boot=600) == s).all()
    assert not (IV.resample_sums(v, IV.cell_seed("y"), n_boot=600) == s).all()


def test_the_intervals_of_held_out_halves_lie_in_the_twin_for_every_route_the_scoring_splits(truth_case, tmp_path,
                                                                                            monkeypatch):
    from idtrack_reproducibility.experiments.recount import intervals as IV
    from idtrack_reproducibility.experiments.recount import layout as LYT
    root = tmp_path / "exp"
    td = root / "truth" / "lib" / "exon50" / f"93_{TARGET}"
    td.parent.mkdir(parents=True)
    os.rename(truth_case, td)
    label = _scored(str(td), tmp_path, monkeypatch)
    # a route whose per-gene table the scoring splits into a twin, as it splits IDTrack's
    g = pd.read_csv(td / "genes_renamer.tsv", sep="\t", keep_default_na=False)
    g[g["fold"] == "open"].to_csv(td / "genes_renamer.tsv", sep="\t", index=False)
    g[g["fold"] != "open"].to_csv(td / "genes_renamer_sealed.tsv", sep="\t", index=False)
    monkeypatch.setattr(S, "LIBRARIES", {"lib": {"organism": "homo_sapiens"}})
    monkeypatch.setattr(S, "pairs", lambda org: [(93, TARGET)])
    monkeypatch.setattr(S, "assembly_of", lambda org, r: "GRCh38")
    monkeypatch.setattr(LYT, "path", lambda *parts: str(root.joinpath(*map(str, parts))))
    path = IV.write(label)
    pub = pd.read_csv(path, sep="\t")
    twin = pd.read_csv(os.path.join(os.path.dirname(path), "intervals_sealed.tsv"), sep="\t")
    assert list(pub.columns) == list(twin.columns) == IV.COLUMNS
    for route in (f"idtrack_{label}", "renamer"):
        assert set(pub.loc[pub["route"] == route, "fold"]) == {"open"}
        assert set(twin.loc[twin["route"] == route, "fold"]) == {"sealed", "both"}
    assert set(twin["route"]) == {f"idtrack_{label}", "renamer"}
    for route in ("exact_id", "oracle"):
        assert set(pub.loc[pub["route"] == route, "fold"]) == {"open", "sealed", "both"}


def test_every_library_of_an_organism_pooled_draws_a_gene_id_once_with_all_its_rows(truth_case, tmp_path,
                                                                                     monkeypatch):
    """The pooled row sums every library's molecules; a gene id counted in two libraries is one unit (its rows drawn
    together), the libraries' own shares are its range, and each held-out route less the careful route is paired on
    the pooled genes; IDTrack's held-out rows lie in the twins."""
    import shutil

    from idtrack_reproducibility.experiments.recount import intervals as IV
    from idtrack_reproducibility.experiments.recount import layout as LYT
    root = tmp_path / "exp"
    td = root / "truth" / "lib" / "exon50" / f"93_{TARGET}"
    td.parent.mkdir(parents=True)
    os.rename(truth_case, td)
    label = _scored(str(td), tmp_path, monkeypatch)
    td2 = root / "truth" / "lib2" / "exon50" / f"93_{TARGET}"
    shutil.copytree(td, td2)
    monkeypatch.setattr(S, "LIBRARIES", {"lib": {"organism": "homo_sapiens"}, "lib2": {"organism": "homo_sapiens"}})
    monkeypatch.setattr(S, "pairs", lambda org: [(93, TARGET)])
    monkeypatch.setattr(S, "assembly_of", lambda org, r: "GRCh38")
    monkeypatch.setattr(LYT, "path", lambda *parts: str(root.joinpath(*map(str, parts))))
    monkeypatch.setattr(IV, "CAREFUL", "exact_id")  # the case's only baseline stands for the careful route
    out = os.path.dirname(IV.write(label))
    rd = lambda n: pd.concat([pd.read_csv(os.path.join(out, f"{n}{x}.tsv"), sep="\t")  # noqa: E731
                              for x in ("", "_sealed")])
    t = rd("intervals").set_index(["library", "part", "fold", "route"])
    t = t.sort_index()
    one, pooled = t.loc[("lib", "main", "both")], t.loc[("all_homo_sapiens", "main", "both")]
    assert (pooled["molecules"] == 2 * one["molecules"]).all() and (pooled["libraries"] == 2).all()
    assert (pooled["judged_units"] == one["judged_units"]).all() and (pooled["genes"] == one["genes"]).all()
    assert np.allclose(pooled["right_share"], one["right_share"])
    assert np.allclose(pooled["library_right_share_min"], one["right_share"])
    assert np.allclose(pooled["library_right_share_max"], one["right_share"])
    ok = pooled["right_share_low"] <= pooled["right_share"] + 1e-12
    assert ok.all() and (pooled["right_share"] <= pooled["right_share_high"] + 1e-12).all()
    p = rd("intervals_paired").set_index(["library", "part", "fold", "route", "baseline", "endpoint"])
    assert set(p.index.get_level_values("route")) == {f"idtrack_{label}"}  # the held-out routes alone
    assert set(p.index.get_level_values("baseline")) == {"exact_id"}
    d = p.loc[("all_homo_sapiens", "main", "both", f"idtrack_{label}", "exact_id", "right")]
    assert d["difference"] == pytest.approx(pooled.loc[f"idtrack_{label}", "right_share"]
                                            - pooled.loc["exact_id", "right_share"])
    assert d["low"] <= d["difference"] + 1e-12 and d["difference"] <= d["high"] + 1e-12
    # IDTrack's held-out rows, pooled or paired, lie in the twins alone
    for n in ("intervals", "intervals_paired"):
        pub = pd.read_csv(os.path.join(out, f"{n}.tsv"), sep="\t")
        assert set(pub.loc[pub["route"] == f"idtrack_{label}", "fold"]) == {"open"}
        twin = pd.read_csv(os.path.join(out, f"{n}_sealed.tsv"), sep="\t")
        assert set(twin.loc[twin["library"] == "all_homo_sapiens", "fold"]) == {"sealed", "both"}
    assert IV.organism_of("all_mus_musculus") == "mus_musculus" and IV.organism_of("lib") == "homo_sapiens"


def test_the_intervals_are_a_leaf_step_that_no_other_module_imports():
    """A repair of the intervals stales their own step alone: it waits for every library's scores, no step waits for
    it, and no module of the package imports it."""
    import ast
    import glob
    from idtrack_reproducibility.experiments.recount import steps as STP
    from idtrack_reproducibility.experiments.recount import units as UN
    step = next(s for s in STP.STEPS if s.name == "intervals")
    assert set(step.after) == set(UN.units_of("score")) and step.package
    assert not [s.name for s in STP.STEPS if "intervals" in s.after]
    assert "tables/{label}/intervals.tsv" in STP.PUBLISH and "tables/{label}/intervals_sealed.tsv" in STP.SEALED
    src = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(STP.__file__))))
    found = []
    for p in glob.glob(os.path.join(src, "**", "*.py"), recursive=True):
        for node in ast.walk(ast.parse(open(p, encoding="utf-8").read())):
            names = [a.name for a in node.names] if isinstance(node, (ast.Import, ast.ImportFrom)) else []
            mod = (node.module or "") if isinstance(node, ast.ImportFrom) else ""
            if any(n.endswith("recount.intervals") or (mod.endswith("recount") and n == "intervals") for n in names):
                found.append(p)
    assert found == []


# ---------- the cost of an undated call ----------


def test_the_undated_call_reads_the_whole_list_at_every_release_on_one_core(tmp_path, monkeypatch):
    """One call without a release over the list of release a, timed; the file holds its cost and no answer."""
    import sys
    import types
    from idtrack_reproducibility.experiments.recount import undated_call as UC
    calls = []

    class Api:
        def releases(self):
            return [93, 79, 116, 100]

        def convert_many(self, ids, **kw):
            calls.append((list(ids), kw))
            return ["an answer"] * len(ids)

    fake = types.SimpleNamespace(__version__="9.9.9", API=types.SimpleNamespace(load=lambda g: Api()))
    monkeypatch.setitem(sys.modules, "idtrack", fake)
    monkeypatch.setattr(UC.os, "sched_setaffinity", lambda pid, cores: calls.append(("cores", cores)), raising=False)
    monkeypatch.setattr(UC.os, "sched_getaffinity", lambda pid: {3, 5}, raising=False)
    folder = tmp_path / "routes" / "homo_sapiens" / f"93_{TARGET}"
    folder.mkdir(parents=True)
    (folder / "a_genes.tsv").write_text("a_gene\tname\nENSG1\tA\nENSG2\tB\nENSG1\tA\n")
    out = tmp_path / "undated_call" / "v9.tsv"
    UC.main(["--graph", "/g/graph_homo_sapiens.npz", "--routes", str(tmp_path / "routes"), "--organism",
             "homo_sapiens", "--a", "93", "--b", str(TARGET), "--label", "v9", "--out", str(out)])
    assert ("cores", {3}) in calls
    ids, kw = next(c for c in calls if c[0] != "cores")
    assert ids == ["ENSG1", "ENSG2", "ENSG1"] and kw == {"to_release": TARGET}
    row = pd.read_csv(out, sep="\t").iloc[0]
    assert list(row.index) == UC.COLUMNS
    assert (row["strings"], row["distinct"], row["releases"], row["first_release"], row["last_release"]) == (
        3, 2, 4, 79, 116)
    assert row["graph"] == "graph_homo_sapiens.npz" and row["list"] == f"routes/homo_sapiens/93_{TARGET}/a_genes.tsv"
    assert row["label"] == "v9" and row["idtrack"] == "9.9.9" and row["seconds"] >= 0
    assert all(os.environ[k] == "1" for k in UC.THREADS)


def test_the_costs_are_declared_and_the_undated_call_reads_the_figures_list():
    from idtrack_reproducibility.experiments.recount import steps as STP
    step = next(s for s in STP.STEPS if s.name == "undated_call")
    assert step.package and step.env == "idtrack" and step.cores == 1 and step.after == ("names",)
    assert step.organisms == (S.LIBRARIES[STP.FIGURE_LIBRARY]["organism"],)
    args = " ".join(step.args)
    assert f"--a {STP.FIGURE_A} --b {TARGET}" in args and f"/{STP.FIGURE_A}_{TARGET}/" in STP.FIGURE_SCORES
    assert set(STP.COSTS) == {"tables/{label}/costs.tsv", "undated_call/{label}.tsv"}
    assert not [s.name for s in STP.STEPS if "undated_call" in s.after]
