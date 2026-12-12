"""The steps of the recount experiment, its headline tables and its sources (docs/reproduce.md; the spine,
`experiments/spine.py`). Each step's unit is one organism, or one library for the steps run once per library (below),
and runs every item of it (a library, an assembly, a release, a pair; `cli.items`), each item as its own process that
records its own cost in `logs/`; an item whose outputs are there is skipped, and `--force` writes them again. Cores,
memory and time limits: by the rule of docs/reproduce.md ("The steps"), at least the measured peak of the step's largest
item plus a quarter and 2.5 times the longest complete run, at least half an hour; a unit run once per library declares
2.5 times its projected time, at least 3.5 hours (`FLOOR`) and at most a quarter hour under the queue's longest wall
time (`measured` names the run and its date, or the projection's basis; the costs per item are `costs/<library>.tsv`).
No unit's limit exceeds the queue's longest wall time (`spine.MAX_HOURS`).

The two fetches append to one index of the store (`raw/INDEX.tsv`), so they run one after another. The vendor's
barcode lists are not fetched: they come with its installed counting software and are added to the store by hand
(`barcodes.py`, a helper).

A file another step reads is declared by the step that writes it; a file a step leaves that no other step reads is
not (the aligner's logs, featureCounts' summary and work folder, the vendor check's tables beside its record;
docs/experiments/recount.md, "Files"). An item's `--force` removes its own files alone (`cli.forced`)."""
import math

from idtrack_reproducibility.experiments.recount import sources as S
from idtrack_reproducibility.experiments.recount.units import units_of
from idtrack_reproducibility.experiments.spine import MAX_HOURS, Step
from idtrack_reproducibility.target import TARGET

ORGANISMS = ("homo_sapiens", "mus_musculus")
_TRUTH = ("truth/{organism}/exceptions", "truth/{organism}/gtf", "truth/{organism}/core", "truth/{organism}/chain")
_CLI = ".cli"
_ENV = "exp_recount"  # STAR, featureCounts, samtools, pigz and this package's Python (environments/exp_recount.yml)

# --- the steps run once per library ---------------------------------------------------------------------------
#
# A unit's time limit is 2.5 times its projected time (`MARGIN`), the factor of time of every step of the plan, at least
# `FLOOR` and at most a quarter hour under the queue's longest wall time (`spine.MAX_HOURS`). An organism's alignments,
# assignment passes, molecule tables, truths and scores exceed that wall time for human, so each of these steps is a
# family of one unit per library (`<step>_<library>`, `units.units_of`), of either organism alike; a unit of the family
# waits for its own library's unit of the step before, and a step that reads every library waits for every unit of the
# family. Each unit's projection scales the store of record's own run of the library at release 115 (`STORED`) to the
# items it makes at the target.

MARGIN = 2.5
"""A unit's limit is its projected time times this, in half hours: the factor of time of every step of the plan over
its longest complete run (docs/reproduce.md, "The steps"), set by the spread of two runs of one unit on this file
system."""
FLOOR = 3.5
"""The least limit of a unit, in hours: a small library's time is set by fixed costs (loading the index, reading the
annotations, starting each item) that a projection scaled from the library's own run does not separate. It is 2.5 times
the longest any unit of a 1k library took in the store of record's run at 115 (4,977 s, the assignment passes of
pbmc_1k_v3, `logs/`; that run does not time `score`)."""
STORED = {
    "pbmc_1k_v3": dict(align=(0.556, 2), assign=(1.023, 36), molecules=(0.564, 24), truth=(0.468, 50)),
    "500_PBMC_3p_LT_Chromium_X": dict(align=(0.587, 2), assign=(0.918, 36), molecules=(0.482, 24), truth=(0.279, 48)),
    "pbmc3k": dict(align=(0.941, 2), assign=(2.397, 36), molecules=(0.950, 24), truth=(0.231, 48)),
    "pbmc_10k_v3": dict(align=(3.704, 2), assign=(10.579, 36), molecules=(6.562, 24), truth=(4.061, 48)),
    "human_brain_3k": dict(align=(1.736, 2), assign=(4.856, 36), molecules=(1.403, 24), truth=(1.002, 48)),
    "neuron_1k_v3": dict(align=(0.489, 2), assign=(0.752, 24), molecules=(0.527, 16), truth=(0.377, 30)),
    "heart_1k_v3": dict(align=(0.483, 2), assign=(0.645, 24), molecules=(0.452, 16), truth=(0.308, 30)),
    "10k_PBMC_3p_nextgem_Chromium_X": dict(align=(2.666, 2), assign=(7.475, 36), molecules=(5.311, 24),
                                           truth=(3.844, 48)),
    "5k_pbmc_v3": dict(align=(2.117, 2), assign=(5.385, 36), molecules=(3.689, 24), truth=(2.167, 48)),
    "pbmc_10k_protein_v3": dict(align=(2.053, 2), assign=(3.914, 36), molecules=(2.793, 24), truth=(1.375, 48)),
    "5k_pbmc_protein_v3_nextgem": dict(align=(1.364, 2), assign=(2.751, 36), molecules=(1.854, 24),
                                       truth=(1.407, 48)),
}
"""{library: {step: (hours in all, items)}}: the store of record's run at 115 (2026-11-30 to 2026-12-03), summed
from its records (`logs/<step>_<item>.json`, which `costs/<library>.tsv` gathers), the main alignments only: the
alignments to both assemblies, the assignment passes, the molecule tables and the truth tables."""
ALIGN_RATIO = 1.12
"""The rehearsal's alignment of a library against the stored one of the same library (2804 against 2505 s,
2026-12-04): the junctions of one more release."""
MOLECULES_RATIO = 1.26
"""The rehearsal's molecule table against the stored one of the same library, per table (2026-12-05)."""
SCORE_SECONDS = 287
"""Seconds of `score` per truth table, 5k_pbmc_protein_v3_nextgem (two tables in 9:34, 2026-12-05); a fixed cost per
call is not separated, so the figure bounds a small library's time from above."""
SCORE_REFERENCE = "5k_pbmc_protein_v3_nextgem"
FAMILIES = ("align", "assign", "molecules", "truth", "score")


def owned(organism):
    """What a unit of one organism owns (`Step.owns`): the organism's libraries and assemblies (`sources`), the names
    of the folders and files its steps write."""
    return {"library": tuple(x for x, v in S.LIBRARIES.items() if v["organism"] == organism),
            "assembly": tuple(S.assemblies(organism))}


def _items(family, organism):
    """The items a unit of the family makes for one library at the target."""
    releases = sum(len(v) for (o, _), v in S.RELEASES.items() if o == organism)
    return {"align": 2, "assign": 3 * releases, "molecules": 2 * releases, "truth": 2 * len(S.pairs(organism)),
            "score": 2 * len(S.pairs(organism))}[family]


def projected(family, library):
    """(hours, basis) of a unit of the family for one library."""
    n = _items(family, S.LIBRARIES[library]["organism"])
    h, k = STORED[library]["truth" if family == "score" else family]
    if family == "align":
        return h * ALIGN_RATIO, f"{h:.2f} h for its {k} alignments at 115 x {ALIGN_RATIO}"
    if family == "molecules":
        return h / k * n * MOLECULES_RATIO, f"{h:.2f} h for {k} tables at 115 x {n}/{k} tables x {MOLECULES_RATIO}"
    if family == "score":
        r, rk = STORED[SCORE_REFERENCE]["truth"]
        f = max(1.0, (h / k) / (r / rk))
        return (SCORE_SECONDS * n * f / 3600, f"{SCORE_SECONDS} s per table x {n} tables x {f:.2f} (its truth's time "
                                              f"per table against {SCORE_REFERENCE}'s, at least 1)")
    return h / k * n, f"{h:.2f} h for {k} {'passes' if family == 'assign' else 'tables'} at 115 x {n}/{k}"


def limit(hours):
    """The time limit of a projection: `MARGIN` times it, in half hours, at least `FLOOR` and at most a quarter hour
    under the queue's longest wall time."""
    return min(MAX_HOURS - 0.25, max(FLOOR, math.ceil(hours * MARGIN * 2) / 2))


_FAMILY = {
    "align": dict(what="the library's alignment to each assembly, guided by the union of its releases' introns",
                  after=lambda lib: ("index", "prepare", "genes"), cores=8, memory_gb=60, threads=True,
                  writes=("align/{lib}/GRC*/Aligned.out.bam", "align/{lib}/GRC*/Log.final.out"),
                  peak="37.8 GB at most; the step's own run of 46:48 minutes ended under a limit of 48 GB, measured "
                       "2026-12-05"),
    "assign": dict(what="every aligned read's genes under every release by three rules (featureCounts)",
                   after=lambda lib: (f"align_{lib}", "genes"), cores=8, memory_gb=6.5, threads=True,
                   writes=("assign/{lib}/GRC*/exon50/*.parquet", "assign/{lib}/GRC*/genebody50/*.parquet",
                           "assign/{lib}/GRC*/antisense_genebody50/*.parquet"),
                           peak="3.8 GB at most; the step's own run of 11:09 minutes ended under a limit of 5 GB, "
                                "measured 2026-12-05"),
    "molecules": dict(what="every molecule's genes under every release (two rules), in ranges of barcodes; the cells",
                      after=lambda lib: (f"assign_{lib}",), memory_gb=24,
                      writes=("molecules/{lib}/GRC*/exon50/*.parquet", "molecules/{lib}/GRC*/genebody50/*.parquet",
                              "molecules/{lib}/GRC*/cells.tsv"),
                      peak="16.1 GB at most (10k_PBMC_3p_nextgem_Chromium_X); the step's own run of 10:34 minutes "
                           "ended under a limit of 19 GB, measured 2026-12-05"),
    "truth": dict(what="the library's truth table of every pair and rule, across assemblies first",
                  after=lambda lib: (f"molecules_{lib}",), memory_gb=16,
                  writes=tuple(f"truth/{{lib}}/{rule}/*/{name}" for rule in ("exon50", "genebody50")
                               for name in ("table.parquet", "classes.tsv", "summary.json")),
                  peak="6.1 GB at most per table"),
    "score": dict(what="every route scored against the library's truth tables; the ids kept while molecules moved",
                  after=lambda lib: (f"truth_{lib}", "routes", "answers"), memory_gb=16, package=True,
                  args=("--label", "{label}"),
                  # every pair and rule (`score.write`): the summaries and their sealed twins, every route's genes
                  # (a sealed route's held-out genes in their own twin), the markers and the ceiling's misses
                  writes=("truth/{lib}/*/*/scores_{label}.tsv", "truth/{lib}/*/*/scores_{label}_sealed.tsv",
                          "truth/{lib}/*/*/paired_{label}.tsv", "truth/{lib}/*/*/paired_{label}_sealed.tsv",
                          "truth/{lib}/*/*/kept_id_moved_{label}.tsv", "truth/{lib}/*/*/genes_*.tsv",
                          "truth/{lib}/*/*/genes_idtrack*_{label}_sealed.tsv",
                          "truth/{lib}/*/*/genes_hybrid_*_sealed.tsv", "truth/{lib}/*/*/markers.tsv",
                          "truth/{lib}/*/*/beyond_relabelling.tsv"),
                  peak="1.6 GB (the rehearsal)"),
}


FIGURE_LIBRARY = "pbmc_1k_v3"
FIGURE_A = S.LIBRARIES[FIGURE_LIBRARY]["vendor_release"]
FIGURE_SCORES = f"truth/{FIGURE_LIBRARY}/exon50/{FIGURE_A}_{TARGET}/scores_{{label}}.tsv"
"""The scores the paper's second figure reads: the pilot's library, rule `exon50`, the release of the vendor's own
matrix of it (93) against the target release, within one assembly (docs/paper.md)."""
FIGURE_PAIRED = f"truth/{FIGURE_LIBRARY}/exon50/{FIGURE_A}_{TARGET}/paired_{{label}}.tsv"
"""The same pair's routes against each baseline, paired: the open half of the margin the paper states on it, beside
its sealed twin."""


def _family(family):
    """The family's units, one per library (`_FAMILY`), each declared from its projection."""
    d = _FAMILY[family]
    out = []
    for lib, v in S.LIBRARIES.items():
        hours, basis = projected(family, lib)
        out.append(Step(
            f"{family}_{lib}", _CLI, env=_ENV, what=f"{lib}: {d['what']}",
            args=(family, "--organism", "{organism}", "--library", lib) + d.get("args", ())
            + (("--threads", "8") if d.get("threads") else ()),
            organisms=(v["organism"],), force="--force", after=d["after"](lib), cores=d.get("cores", 1),
            memory_gb=d["memory_gb"], hours=limit(hours), package=d.get("package", False),
            writes=tuple(w.replace("{lib}", lib) for w in d["writes"]),
            measured=f"projected {hours:.1f} h: {basis}, the store of record's run (logs/); {d['peak']}"))
    return out


STEPS = [
    Step("fetch_homo_sapiens", _CLI, env=_ENV, what="human's genomes (GRCh38, GRCh37) and GTFs, and its five libraries' reads and "
                                     "vendor files", args=("fetch", "--organism", "{organism}"),
         organisms=("homo_sapiens",), fetches=True, memory_gb=1, hours=2,
         writes=("raw/ensembl/release-*/gtf/{organism}/*.gtf.gz", "raw/ensembl/release-*/fasta/{organism}/dna/*.fa.gz",
                 "raw/vendor/*/pbmc_1k_v3/*", "raw/vendor/*/pbmc3k/*", "raw/vendor/*/pbmc_10k_v3/*",
                 "raw/vendor/*/500_PBMC_3p_LT_Chromium_X/*", "raw/vendor/cell-arc/*/human_brain_3k/*"),
         measured="the store's index: 114 GB in about 1 hour 15 minutes on one connection (2026-11-30)"),
    Step("fetch_mus_musculus", _CLI, env=_ENV, what="mouse's genomes (GRCm38, GRCm39) and GTFs, and its two libraries' reads and "
                                     "vendor files", args=("fetch", "--organism", "{organism}"),
         organisms=("mus_musculus",), after=("fetch_homo_sapiens",), fetches=True, memory_gb=1, hours=1,
         writes=("raw/ensembl/release-*/gtf/{organism}/*.gtf.gz", "raw/ensembl/release-*/fasta/{organism}/dna/*.fa.gz",
                 "raw/vendor/*/neuron_1k_v3/*", "raw/vendor/*/heart_1k_v3/*"),
         measured="the store's index: 15 GB in about 10 minutes (2026-11-30)"),
    Step("genes", _CLI, env=_ENV,
         what="every release's genes (region, vendor filters), merged exons, transcripts, its GTF unpacked",
         args=("genes", "--organism", "{organism}"), organisms=ORGANISMS, force="--force",
         after=("fetch_homo_sapiens", "fetch_mus_musculus"), reads=("truth/{organism}/exceptions",),
         writes=("genes/{assembly}/*.genes.parquet", "genes/{assembly}/*.exons.parquet",
                 "genes/{assembly}/*.tx.parquet", "genes/{assembly}/*.gtf"), owns=owned, memory_gb=5, hours=1,
         measured="the pilot, 2026-11-30: both organisms' 20 releases in 13:46 minutes; 1.9 GB at most per release; "
                  "the rehearsal, 2026-12-04: 195 s for two releases, human's 13 projected 21 minutes"),
    Step("index", _CLI, env=_ENV,
         what="each assembly's aligner index, Y's pseudoautosomal copies masked by Ensembl's exceptions; the union of "
              "its releases' introns",
         args=("index", "--organism", "{organism}", "--threads", "16"), organisms=ORGANISMS, force="--force",
         after=("genes",), reads=("truth/{organism}/exceptions",), cores=16, memory_gb=48, hours=2.25,
         writes=tuple(f"reference/{{assembly}}/{f}" for f in (
             "SAindex", "done.json", "junctions_*.tsv", "Genome", "SA", "chrName.txt", "chrLength.txt", "chrStart.txt",
             "chrNameLength.txt", "genomeParameters.txt")), owns=owned,
         measured="one run per assembly in the pilot, 2026-11-30 (human: 33:00 and 18:06 minutes; mouse: 21:39 and "
                  "16:50 minutes); 30.0 GB at most; the step's own run of 33:14 minutes ended under a limit of 38 "
                  "GB, measured 2026-12-05; the limit at least 2.5 times the 3,098 s of an organism's two "
                  "assemblies' records in the store of record's run at 115 (logs/, 2026-11-30 to 2026-12-03)"),
    Step("prepare", _CLI, env=_ENV, what="each library's cDNA reads named by their corrected barcode and molecular identifier",
         args=("prepare", "--organism", "{organism}", "--threads", "4"), organisms=ORGANISMS, force="--force",
         after=("fetch_homo_sapiens", "fetch_mus_musculus"), cores=6, memory_gb=2.5, hours=23.75,
         writes=("reads/{library}/cdna.fastq.gz", "reads/{library}/cdna.summary.json"), owns=owned,
         measured=("the store of record's run at 115 (logs/): human's nine libraries 8:01 hours in all (pbmc_10k_v3 "
                   "94:29, human_brain_3k from its BAM 81:53), 0.7 GB at most; mouse 11 and 13 minutes; x 1.21 (the "
                   "rehearsal against the stored run of the same library, 2026-12-04): human projected 9.7 h; the "
                   "step's own run of 49:27 minutes ended under a limit of 2 GB, measured 2026-12-05; the limit 2.5 "
                   "times human's projected 9.7 h, 24.25 h, and so the queue's limit, 23.75 h (2.45 times the "
                   "projection); the nine human libraries' records sum 28,933 s in the store of record's run at 115 "
                   "(logs/, 2026-11-30 to 2026-12-03)")),
    *_family("align"),
    *_family("assign"),
    Step("classes", _CLI, env=_ENV, what="every aligned read's class under every release: exonic, intronic, antisense, intergenic",
         args=("classes", "--organism", "{organism}"), organisms=ORGANISMS, force="--force",
         after=units_of("assign"), memory_gb=51, hours=23.75,
         writes=("assign/{library}/GRC*/classes/*.parquet", "assign/{library}/GRC*/classes/*.json"), owns=owned,
         measured="5k_pbmc_protein_v3_nextgem, 2026-12-05: two minutes per release, 9.03 GB at most for 146,592,087 "
                  "aligned reads (8 GB ended it); scaled to the largest library, pbmc_10k_v3 (550,313,229 aligned "
                  "reads), with half again as margin: 9.03 x 3.75 x 1.5 = 51 GB. Time: two minutes x 13 releases x "
                  "15.97 (human's 2,341,357,370 aligned reads of nine libraries against this library's): projected "
                  "6.9 h. The store of record's run of 2026-12-10 ended human's step at that projection's limit of "
                  "10.5 h, within the eighth library; with a second start of 2026-12-11, which writes every file "
                  "again, the files' times give eight libraries 10.9 h in all (pbmc_10k_v3 3.4 h, 15.7 minutes per "
                  "release, 2.1 times the projection's share) and at most 16.9 GB through the largest library; the "
                  "ninth by its two minutes scaled alike, human is projected 11.8 h; the limit 2.5 times that, "
                  "29.5 h, and so the queue's limit, 23.75 h (2.0 times the projection). Mouse's step took 16 "
                  "minutes"),
    *_family("molecules"),
    Step("names", _CLI, env=_ENV, what="every pair's genes of the older release with the names a matrix holds",
         args=("names", "--organism", "{organism}"), organisms=ORGANISMS, after=("genes",), memory_gb=2, hours=0.5,
         force="--force",
         writes=("routes/{organism}/*/a_genes.tsv",),
         measured="the pilot, 2026-11-30: a few seconds per pair"),
    Step("updaters", ".rtools", "the symbol updaters' answers of every pair (HGNChelper, limma)",
         args=("--organism", "{organism}", "--rscript", "{rscript}"), organisms=ORGANISMS, force="--force",
         after=("names",), memory_gb=2, hours=1, writes=("routes/{organism}/*/updaters/versions.tsv",),
         measured="the pilot, 2026-11-30: under a minute per pair"),
    Step("routes", _CLI, env=_ENV, what="every pair's routes from the GTFs, Ensembl's record on three tiers, chain files, HGNC's file",
         args=("routes", "--organism", "{organism}"), organisms=ORGANISMS, force="--force",
         after=("updaters", "genes"), reads=_TRUTH + ("truth/homo_sapiens/hgnc",), memory_gb=6, hours=2,
         writes=("routes/{organism}/*/exact_id.tsv", "routes/{organism}/*/release_aware_tiers.tsv",
                 "routes/{organism}/*/overlap.tsv", "routes/{organism}/*/hybrid_limma.tsv",
                 "genes/{assembly}/sequences.tsv",
                 "routes/{organism}/*/[!ai]*.tsv"),  # every route's answers but `a_genes` and IDTrack's
         owns=owned,
         measured="the pilot, 2026-11-30: human, 24 pairs with IDTrack, 1:13:54; mouse, 15 pairs, 39:52; "
                  "45 to 51 seconds and 4.3 GB at most per human pair; the four genomes' sequence checksums, once: "
                  "3:22 (2026-12-02)"),
    Step("answers", ".idtrack_answers", "IDTrack's answers for every pair: recorded links, inferred links, symbols",
         args=("--graph", "{graph}", "--routes", "{root}/routes", "--organism", "{organism}", "--label", "{label}"),
         organisms=ORGANISMS, force="--force", after=("names",), package=True, env="idtrack", cores=2, memory_gb=5,
         hours=17, writes=("routes/{organism}/*/idtrack_{label}.tsv", "routes/{organism}/*/idtrack_meta_{label}.json"),
         measured="IDTrack 0.2.0 on the human graph of the target release, 2026-12-05: the pair 93 to the target "
                  "(58,395 genes) in 16:39 minutes, 3.62 GB at most (graph 13 seconds, recorded links 93, inferred "
                  "links 104, names 782), 17 milliseconds per gene; the 27 human pairs ask 1,760,237 genes, "
                  "about 8.4 hours"),
    *_family("truth"),
    *_family("score"),
    Step("retired", ".retired", "retired ids where the record ends, judged by molecules across the change of assembly",
         args=("--organism", "{organism}", "--label", "{label}", "--answers",
               "{experiments}/sequence/products/full/{organism}/scores_{label}/answers.tsv", "--place",
               "{experiments}/sequence/products/full/{organism}/place.tsv.gz"),
         organisms=ORGANISMS, env=_ENV, after=units_of("score") + ("sequence:score",), package=True,
         memory_gb=4, hours=0.5,
         reads=("experiments/sequence/products/full/{organism}",),
         writes=("retired/{label}/{organism}_units_open.tsv", "retired/{label}/{organism}_summary_open.tsv",
                 "retired/{label}/{organism}_by_place_class_open.tsv", "retired/{label}/{organism}_units_sealed.tsv",
                 "retired/{label}/{organism}_summary_sealed.tsv", "retired/{label}/{organism}_by_place_class_sealed.tsv"),
         measured="seconds (it reads the stored truth tables)"),
    Step("vendor", _CLI, env=_ENV, what="each library against the vendor's own per-molecule file and matrix at its release",
         args=("vendor", "--organism", "{organism}"), organisms=ORGANISMS, force="--force",
         after=units_of("molecules"),
         memory_gb=75, hours=2, writes=("vendor/{library}.json",), owns=owned,
         measured=("pbmc_10k_v3: 7:24 minutes, 52.6 GB at most (2026-12-01); human_brain_3k: 11.4 GB (2026-12-01); "
                   "neuron_1k_v3: 8.5 GB (2026-11-30); three times a sampled 19.9 GB in the step's own run of 7:47 "
                   "minutes, measured 2026-12-05")),
    Step("cost", _CLI, env=_ENV, what="each library's cost of counting again beside the seconds of a conversion",
         args=("cost", "--organism", "{organism}"), organisms=ORGANISMS, after=units_of("score") + ("vendor",),
         memory_gb=1,
         hours=0.5, writes=("costs/{library}.tsv",), owns=owned, measured="seconds", force="--force"),
    Step("tables", _CLI, env=_ENV, what="the report's tables of every library and pair",
         args=("tables", "--label", "{label}"), after=("cost",), package=True, memory_gb=8, hours=1, force="--force",
         writes=("tables/{label}/routes.tsv", "tables/{label}/pairs.tsv", "tables/{label}/kept_id_moved_open.tsv",
                 "tables/{label}/kept_id_moved_evidence_sealed_half.tsv", "tables/{label}/named.tsv",
                 "tables/{label}/vendor.tsv", "tables/{label}/costs.tsv", "tables/{label}/report.md",
                 "tables/{label}/par.tsv",
                 "tables/{label}/routes_sealed.tsv", "tables/{label}/par_sealed.tsv"),
         measured="minutes (it reads the stored scores)"),
    Step("intervals", ".intervals", "each route's shares with their intervals by a bootstrap over genes, and its share "
                                    "of the ceiling's", args=("--label", "{label}"), after=units_of("score"),
         package=True, env=_ENV, memory_gb=3, hours=4,
         writes=("tables/{label}/intervals.tsv", "tables/{label}/intervals_sealed.tsv",
                 "tables/{label}/intervals_paired.tsv", "tables/{label}/intervals_paired_sealed.tsv"),
         measured="the rehearsal, 2026-12-07: 23 seconds and 0.52 GB at most for one library's two truth tables of "
                  "28,943 genes; the run's 558 tables, each of at most 1.45 times as many genes (the store of "
                  "record's largest per-gene table against this one), projected 2.6 hours, with half again; with "
                  "the rows pooled over an organism's libraries, 2026-12-10: 607 seconds and 0.77 GB at most for one "
                  "library's 54 truth tables; the pooled rows hold every library of an organism in memory at once, "
                  "so the memory is three times the largest measured"),
    Step("undated_call", ".undated_call", "the cost of reading a whole list against every release: the figure's "
                                          "older release's gene ids in one call of IDTrack without a release",
         args=("--graph", "{graph}", "--routes", "{root}/routes", "--organism", "{organism}", "--a", str(FIGURE_A),
               "--b", str(TARGET), "--label", "{label}", "--out", "{root}/undated_call/{label}.tsv"),
         organisms=(S.LIBRARIES[FIGURE_LIBRARY]["organism"],), after=("names",), package=True, env="idtrack",
         cores=1, memory_gb=4, hours=0.5, writes=("undated_call/{label}.tsv",),
         measured="the rehearsal, 2026-12-07 (IDTrack 0.2.0, the human graph of the target release): 58,395 ids in "
                  "one call of 79 seconds on one core, 95 seconds and 2.70 GB at most in all"),
]

PUBLISH = ("retired/{label}/homo_sapiens_summary_open.tsv", "retired/{label}/mus_musculus_summary_open.tsv",
           "retired/{label}/homo_sapiens_by_place_class_open.tsv", "retired/{label}/mus_musculus_by_place_class_open.tsv",
           "tables/{label}/routes.tsv", "tables/{label}/pairs.tsv", "tables/{label}/kept_id_moved_open.tsv",
           "tables/{label}/named.tsv", "tables/{label}/vendor.tsv", "tables/{label}/intervals.tsv",
           "tables/{label}/intervals_paired.tsv", FIGURE_SCORES, FIGURE_PAIRED)
"""The headline tables."""

COSTS = ("tables/{label}/costs.tsv", "undated_call/{label}.tsv")
"""The costs the experiment measures, published beside the headline tables and compared by no byte (a measured time
differs between two runs): every library's steps' seconds, processor hours and memory with IDTrack's seconds of each
conversion (`tables/{label}/costs.tsv`, which gathers `costs/<library>.tsv` with each row's library), and one call of
IDTrack without a release, timed on one core (`undated_call/{label}.tsv`). A cost of a step is no measure of the
units, and no number of it is by halves."""

# IDTrack's outcomes on the sealed half of the fold, written by the steps and read by no published table until the
# fold is opened (`idtrack-repro experiments publish --sealed`; docs/reproduce.md, "The sealed half"). The scores'
# sealed files are declared per library, as each library's `score` unit writes them.
SEALED = {
    "retired/{label}/{organism}_units_sealed.tsv": "every retired id of the sealed half where the record ends, by "
                                                   "place, sequence and IDTrack's answer",
    "retired/{label}/{organism}_summary_sealed.tsv": "the same counted per library and group, sealed half and both",
    "retired/{label}/{organism}_by_place_class_sealed.tsv": "the same counted per place class",
    **{f"truth/{lib}/*/*/{f}_sealed.tsv": f"{lib}: {what}" for lib in S.LIBRARIES for f, what in (
        ("scores_{label}", "IDTrack's routes scored by molecules on the sealed half and on both"),
        ("paired_{label}", "IDTrack's routes against each baseline, paired on the sealed half and on both"),
        ("genes_idtrack*_{label}", "IDTrack's answer and its molecules' fates for every gene of the sealed half"),
        ("genes_hybrid_*", "a composed route's answer and its molecules' fates for every gene of the sealed half"))},
    "tables/{label}/routes_sealed.tsv": "the report's rows of IDTrack's routes on the sealed half and on both",
    "tables/{label}/par_sealed.tsv": "the pseudoautosomal genes' rows of IDTrack's routes on the sealed half and on "
                                     "both",
    "tables/{label}/intervals_sealed.tsv": "the shares of IDTrack's routes on the sealed half and on both, with their "
                                           "intervals and their share of the ceiling's",
    "tables/{label}/intervals_paired_sealed.tsv": "IDTrack's routes less the careful route on every library "
                                                  "pooled, on the sealed half and on both",
    "tables/{label}/kept_id_moved_evidence_sealed_half.tsv": "the sealed half's genes whose id the later release keeps "
                                                             "while their molecules moved, with the molecules' "
                                                             "evidence",
}

# The sealed files that are records, line by line (one row per unit, line, gene, cell or question): the opening
# keeps each in the data root and records it by its size and SHA-256; every other sealed file is a table that the
# opening publishes into the repository (docs/reproduce.md, "The sealed half").
SEALED_RECORDS = ("retired/{label}/{organism}_units_sealed.tsv",) + tuple(
    f"truth/{lib}/*/*/{f}_sealed.tsv" for lib in S.LIBRARIES for f in ("genes_idtrack*_{label}", "genes_hybrid_*"))

ENVIRONMENTS = {"exp_recount": "environments/exp_recount.yml"}

# Modules with a `__main__` that no step runs itself: {module: what runs it}.
HELPERS = {"__main__": "the same command line as `cli` (`python -m idtrack_reproducibility.experiments.recount`)",
           "barcodes": "by hand, once: the vendor's barcode lists from its installed counting software "
                       "(`--cellranger <install>`) into the store",
           "compare": "the pilot's comparison of tools on a part of a library (docs/experiments/recount.md, "
                      "'Checks of the instrument')"}

# The store of record (raw/ 123 GB); alignments (kept) about 4 GB per library and assembly, molecule tables 0.1 GB
# per release and rule; indexes 29 GB per assembly and per-read tables 0.6 GB per pass (rebuildable).
DISK_GB = 450

STORE_INDEX = ("INDEX.tsv",)

# (pattern of a stored path, source, reproducible, why): the first that matches (experiments/sources.py).
SOURCES = [
    ("ensembl/release-*/CHECKSUMS", "Ensembl's FTP site: a folder's checksums", "exact", "an archived release"),
    ("ensembl/*/CHECKSUMS", "Ensembl's FTP site: a folder's checksums", "exact", "an archived release"),
    ("ensembl/*.gtf.gz", "Ensembl's FTP site: a release's GTF file", "exact", "an archived release"),
    ("ensembl/*.fa.gz", "Ensembl's FTP site: a release's genome sequence", "exact", "an archived release"),
    ("vendor/barcodes/*", "the vendor's barcode lists, from its installed counting software (Cell Ranger 9.0.1)",
     "stored", "copied from an installed program, not fetched from an address"),
    ("vendor/*", "the vendor's public datasets: reads, matrices, per-molecule files, analyses", "exact",
     "published files of a dataset, not changed at their address"),
]
