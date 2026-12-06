"""The steps of the recount experiment, its headline tables and its sources (docs/reproduce.md; the spine,
`experiments/spine.py`). Each step's unit is one organism and runs every item of it (a library, an assembly, a
release, a pair; `cli.items`), each item as its own process that records its own cost in `logs/`; an item whose
outputs are there is skipped, and `--force` writes them again. Cores, memory and time limits: the measured peak of
the step's largest item plus a quarter, and twice the measured time of all its items, at least half an hour
(`measured` names the run and its date; the costs per item are `costs/<library>.tsv`).

The two fetches append to one index of the store (`raw/INDEX.tsv`), so they run one after another. The vendor's
barcode lists are not fetched: they come with its installed counting software and are added to the store by hand
(`barcodes.py`, a helper).

A file another step reads is declared by the step that writes it; a file a step leaves that no other step reads is
not (the aligner's logs, featureCounts' summary and work folder, the vendor check's tables beside its record;
docs/experiments/recount.md, "Files"). An item's `--force` removes its own files alone (`cli.forced`)."""
from idtrack_reproducibility.experiments.spine import Step
from idtrack_reproducibility.target import TARGET

ORGANISMS = ("homo_sapiens", "mus_musculus")
_TRUTH = ("truth/{organism}/exceptions", "truth/{organism}/gtf", "truth/{organism}/core", "truth/{organism}/chain")
_CLI = ".cli"
_ENV = "exp_recount"  # STAR, featureCounts, samtools, pigz and this package's Python (environments/exp_recount.yml)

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
         writes=("genes/*/*.genes.parquet", "genes/*/*.exons.parquet", "genes/*/*.tx.parquet", "genes/*/*.gtf"),
         memory_gb=5, hours=0.5,
         measured="the pilot, 2026-11-30: both organisms' 20 releases in 13:46 minutes; 1.9 GB at most per release"),
    Step("index", _CLI, env=_ENV,
         what="each assembly's aligner index, Y's pseudoautosomal copies masked by Ensembl's exceptions; the union of "
              "its releases' introns",
         args=("index", "--organism", "{organism}", "--threads", "16"), organisms=ORGANISMS, force="--force",
         after=("genes",), reads=("truth/{organism}/exceptions",), cores=16, memory_gb=38, hours=2,
         writes=("reference/*/SAindex", "reference/*/done.json", "reference/*/junctions_*.tsv", "reference/*/Genome",
                 "reference/*/SA", "reference/*/chrName.txt", "reference/*/chrLength.txt", "reference/*/chrStart.txt",
                 "reference/*/chrNameLength.txt", "reference/*/genomeParameters.txt"),
         measured="one run per assembly in the pilot, 2026-11-30 (human: 33:00 and 18:06 minutes; mouse: 21:39 "
                  "and 16:50 minutes); 30.0 GB at most"),
    Step("prepare", _CLI, env=_ENV, what="each library's cDNA reads named by their corrected barcode and molecular identifier",
         args=("prepare", "--organism", "{organism}", "--threads", "4"), organisms=ORGANISMS, force="--force",
         after=("fetch_homo_sapiens", "fetch_mus_musculus"), cores=6, memory_gb=2, hours=8,
         writes=("reads/*/cdna.fastq.gz", "reads/*/cdna.summary.json"),
         measured=("the libraries' runs of 2026-11-30 to 2026-12-01: human 9 to 95 minutes per library, 3:50 "
                  "hours in all (pbmc_10k_v3 94:30, human_brain_3k from its BAM 81:52), 0.7 GB at most; mouse 11 "
                  "and 13 minutes (costs/<library>.tsv)")),
    Step("align", _CLI, env=_ENV, what="each library's alignment to each assembly, guided by the union of its releases' introns",
         args=("align", "--organism", "{organism}", "--threads", "8"), organisms=ORGANISMS, force="--force",
         after=("index", "prepare", "genes"), cores=8, memory_gb=48, hours=16,
         writes=("align/*/GRC*/Aligned.out.bam", "align/*/GRC*/Log.final.out"),
         measured=("the libraries' runs of 2026-11-30 to 2026-12-01: human 7:32 hours in all for ten alignments "
                  "(pbmc_10k_v3 3:42 hours on two assemblies), mouse 58 minutes for four; 37.8 GB at most "
                  "(costs/<library>.tsv)")),
    Step("assign", _CLI, env=_ENV, what="every aligned read's genes under every release by three rules (featureCounts)",
         args=("assign", "--organism", "{organism}", "--threads", "8"), organisms=ORGANISMS, force="--force",
         after=("align", "genes"), cores=8, memory_gb=5, hours=40,
         writes=("assign/*/GRC*/exon50/*.parquet", "assign/*/GRC*/genebody50/*.parquet",
                 "assign/*/GRC*/antisense_genebody50/*.parquet"),
         measured=("the libraries' runs of 2026-11-30 to 2026-12-01: human 19:45 hours in all (pbmc_10k_v3 17.6 "
                  "minutes per pass, 36 passes), mouse 1:24 hours; 3.8 GB at most (costs/<library>.tsv). A release's "
                  "passes and molecule tables depend only on the alignment: run them side by side, one run per "
                  "release (`cli assign --library L --release R`, then `molecules`), the largest library's eleven "
                  "releases in eight runs of about 1.5 hours instead of one of twelve")),
    Step("classes", _CLI, env=_ENV, what="every aligned read's class under every release: exonic, intronic, antisense, intergenic",
         args=("classes", "--organism", "{organism}"), organisms=ORGANISMS, force="--force", after=("assign",),
         memory_gb=51, hours=4, writes=("assign/*/GRC*/classes/*.parquet", "assign/*/GRC*/classes/*.json"),
         measured="5k_pbmc_protein_v3_nextgem, 2026-12-05: two minutes per release, 9.03 GB at most for 146,592,087 "
                  "aligned reads (8 GB ended it); scaled to the largest library, pbmc_10k_v3 (550,313,229 aligned "
                  "reads), with half again as margin: 9.03 x 3.75 x 1.5 = 51 GB"),
    Step("molecules", _CLI, env=_ENV, what="every molecule's genes under every release (two rules), in ranges of barcodes; the cells",
         args=("molecules", "--organism", "{organism}"), organisms=ORGANISMS, force="--force", after=("assign",),
         memory_gb=19, hours=20, writes=("molecules/*/GRC*/exon50/*.parquet", "molecules/*/GRC*/genebody50/*.parquet",
                                         "molecules/*/GRC*/cells.tsv"),
         measured=("the libraries' runs of 2026-11-30 to 2026-12-01: human about 10 hours in all (pbmc_10k_v3 16.4 "
                  "minutes per table), mouse about an hour; 15.1 GB at most (costs/<library>.tsv); like "
                  "`assign`, one run per release after it")),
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
                 "routes/{organism}/*/overlap.tsv", "routes/{organism}/*/hybrid_limma.tsv", "genes/*/sequences.tsv",
                 "routes/{organism}/*/[!ai]*.tsv"),  # every route's answers but `a_genes` and IDTrack's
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
    Step("truth", _CLI, env=_ENV, what="every library's truth table of every pair and rule, across assemblies first",
         args=("truth", "--organism", "{organism}"), organisms=ORGANISMS, force="--force", after=("molecules",),
         memory_gb=16, hours=12,
         writes=tuple(f"truth/*/{rule}/*/{name}" for rule in ("exon50", "genebody50")
                      for name in ("table.parquet", "classes.tsv", "summary.json")),
         measured=("the truths runs of 2026-12-01 (truth and score of every pair and rule): pbmc_10k_v3 5:40 hours, "
                  "human_brain_3k 2:26, pbmc3k 1:03; 12.5 GB at most")),
    Step("score", _CLI, env=_ENV, what="every route scored against every truth table; the class of ids kept while molecules moved",
         args=("score", "--organism", "{organism}", "--label", "{label}"), organisms=ORGANISMS,
         after=("truth", "routes", "answers"), package=True, memory_gb=16, hours=12, force="--force",
         writes=("truth/*/exon50/*/scores_{label}.tsv", "truth/*/exon50/*/kept_id_moved_{label}.tsv",
                 "truth/*/*/*/scores_{label}_sealed.tsv", "truth/*/*/*/paired_{label}_sealed.tsv",
                 "truth/*/*/*/genes_idtrack*_{label}_sealed.tsv"),
         measured="the same truths runs as `truth` (each pair's score after its truth table)"),
    Step("retired", ".retired", "retired ids where the record ends, judged by molecules across the change of assembly",
         args=("--organism", "{organism}", "--label", "{label}", "--answers",
               "{experiments}/sequence/products/full/{organism}/scores_{label}/answers.tsv", "--place",
               "{experiments}/sequence/products/full/{organism}/place.tsv.gz"),
         organisms=ORGANISMS, env=_ENV, after=("score", "sequence:score"), package=True, memory_gb=4, hours=0.5,
         reads=("experiments/sequence/products/full/{organism}",),
         writes=("retired/{label}/{organism}_units_open.tsv", "retired/{label}/{organism}_summary_open.tsv",
                 "retired/{label}/{organism}_by_place_class_open.tsv", "retired/{label}/{organism}_units_sealed.tsv",
                 "retired/{label}/{organism}_summary_sealed.tsv", "retired/{label}/{organism}_by_place_class_sealed.tsv"),
         measured="seconds (it reads the stored truth tables)"),
    Step("vendor", _CLI, env=_ENV, what="each library against the vendor's own per-molecule file and matrix at its release",
         args=("vendor", "--organism", "{organism}"), organisms=ORGANISMS, force="--force", after=("molecules",),
         memory_gb=66, hours=2, writes=("vendor/*.json",),
         measured=("pbmc_10k_v3: 7:24 minutes, 52.6 GB at most (2026-12-01); human_brain_3k: 11.4 GB "
                  "(2026-12-01); neuron_1k_v3: 8.5 GB (2026-11-30)")),
    Step("cost", _CLI, env=_ENV, what="each library's cost of counting again beside the seconds of a conversion",
         args=("cost", "--organism", "{organism}"), organisms=ORGANISMS, after=("score", "vendor"), memory_gb=1,
         hours=0.5, writes=("costs/*.tsv",), measured="seconds", force="--force"),
    Step("tables", _CLI, env=_ENV, what="the report's tables of every library and pair",
         args=("tables", "--label", "{label}"), after=("cost",), package=True, memory_gb=8, hours=1, force="--force",
         writes=("tables/{label}/routes.tsv", "tables/{label}/pairs.tsv", "tables/{label}/kept_id_moved_open.tsv",
                 "tables/{label}/kept_id_moved_evidence_sealed_half.tsv", "tables/{label}/named.tsv",
                 "tables/{label}/vendor.tsv", "tables/{label}/costs.tsv", "tables/{label}/report.md",
                 "tables/{label}/par.tsv",
                 "tables/{label}/routes_sealed.tsv", "tables/{label}/par_sealed.tsv"),
         measured="minutes (it reads the stored scores)"),
]

FIGURE_SCORES = f"truth/pbmc_1k_v3/exon50/93_{TARGET}/scores_{{label}}.tsv"
"""The scores the paper's second figure reads: the pilot's library, rule `exon50`, release 93 against the target
release, within one assembly (docs/paper.md)."""

PUBLISH = ("retired/{label}/homo_sapiens_summary_open.tsv", "retired/{label}/mus_musculus_summary_open.tsv",
           "retired/{label}/homo_sapiens_by_place_class_open.tsv", "retired/{label}/mus_musculus_by_place_class_open.tsv",
           "tables/{label}/routes.tsv", "tables/{label}/pairs.tsv", "tables/{label}/kept_id_moved_open.tsv",
           "tables/{label}/named.tsv", "tables/{label}/vendor.tsv", FIGURE_SCORES)
"""The headline tables. `tables/{label}/costs.tsv` (the steps' seconds, processor hours and memory, and IDTrack's
seconds of a conversion) is written beside them and published nowhere: a cost of a step is no measure of the units."""

# IDTrack's outcomes on the sealed half of the fold, written by the steps and read by no published table until the
# fold is opened (`idtrack-repro experiments publish --sealed`; docs/reproduce.md, "The sealed half").
SEALED = {
    "retired/{label}/{organism}_units_sealed.tsv": "every retired id of the sealed half where the record ends, by "
                                                   "place, sequence and IDTrack's answer",
    "retired/{label}/{organism}_summary_sealed.tsv": "the same counted per library and group, sealed half and both",
    "retired/{label}/{organism}_by_place_class_sealed.tsv": "the same counted per place class",
    "truth/*/*/*/scores_{label}_sealed.tsv": "IDTrack's routes scored by molecules on the sealed half and on both",
    "truth/*/*/*/paired_{label}_sealed.tsv": "IDTrack's routes against each baseline, paired on the sealed half and "
                                             "on both",
    "truth/*/*/*/genes_idtrack*_{label}_sealed.tsv": "IDTrack's answer and its molecules' fates for every gene of the "
                                                     "sealed half",
    "tables/{label}/routes_sealed.tsv": "the report's rows of IDTrack's routes on the sealed half and on both",
    "tables/{label}/par_sealed.tsv": "the pseudoautosomal genes' rows of IDTrack's routes on the sealed half and on "
                                     "both",
    "tables/{label}/kept_id_moved_evidence_sealed_half.tsv": "the sealed half's genes whose id the later release keeps "
                                                             "while their molecules moved, with the molecules' "
                                                             "evidence",
}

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
