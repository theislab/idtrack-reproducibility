"""The steps of the experiment uc_lists, in order, its headline tables and its sources (docs/experiments/uc_lists.md,
"Reproduce"; the spine, `experiments/spine.py`, docs/reproduce.md). Memory and time limits from a measured run
(`measured` names it), by the rule of docs/reproduce.md ("The steps"): at least the peak plus a quarter, rounded up
(twice the level at which a run was killed for its memory), and at least 2.5 times the longest complete run; a fetch
step measured on stored files adds what a real fetch takes."""
from idtrack_reproducibility.experiments.spine import Step

ORGANISMS = ("homo_sapiens", "mus_musculus")
TRUTH = ("truth/{organism}/gtf",)
HISTORY = ("truth/homo_sapiens/gtf", "truth/mus_musculus/gtf", "truth/homo_sapiens/core", "truth/mus_musculus/core",
           "truth/homo_sapiens/hgnc", "truth/mus_musculus/mgi")

STEPS = [
    Step("fetch", ".store", "the vendor's six sample matrices, GENCODE's GTFs of twenty-two releases, the GEO files "
                            "of "
                            "the end-to-end deposit and of the candidates for it",
         args=("fetch", "--all"), writes=("raw/index.tsv",), fetches=True, memory_gb=1.5, hours=0.5,
         measured="the store's index: 41 addresses, 1.0 GB, about 15 minutes at one connection and a pause; a run of "
                  "9 s ended under a limit of 1 GB, measured 2026-12-05"),
    Step("tables", ".tables", "Ensembl's gene tables of releases 48 to the target as presence tables of ids and names",
         args=("--organism", "{organism}"), organisms=ORGANISMS, reads=TRUTH,
         writes=("derived/tables/{organism}/pairs.tsv.gz", "derived/tables/{organism}/genes.tsv.gz",
                 "derived/tables/{organism}/meta.json"),
         memory_gb=1.5, hours=0.5, measured="the pilot (login node): human 18 s and 0.18 GB at most, mouse 15 s and "
                                          "0.15 GB; a run of 17 s ended under a limit of 1 GB, measured 2026-12-07"),
    Step("gencode", ".tables", "the names of GENCODE's GTF of every release the store holds",
         args=("--organism", "{organism}", "--gencode"), organisms=ORGANISMS, after=("fetch",),
         writes=("derived/tables/{organism}/gencode/*.tsv.gz",), memory_gb=1, hours=0.5,
         measured="the pilot (login node): human 66 s, mouse 39 s, 0.05 GB at most"),
    Step("frame", ".frame", "the survey's stored lists read again: the symbol-only deposits and the reference library",
         after=("survey:fetch", "survey:census_fetch"), reads=("experiments/survey/records", "experiments/survey/raw"),
         writes=("derived/frame/lists.tsv", "derived/frame/meta.json", "derived/frame/rows/*.tsv.gz"),
         memory_gb=1, hours=1.4,
         measured="measured 2026-12-05: 33:16 minutes, 0.31 GiB at most (the survey's stored files)"),
    Step("vendor", ".vendor", "the vendor's lists with their counts: whole, detected, variable, random",
         after=("fetch",), writes=("derived/vendor/lists.tsv", "derived/vendor/genes/*.tsv.gz",
                                   "derived/vendor/rows/*.tsv.gz"),
         memory_gb=1.5, hours=0.5, measured="the pilot (login node): 15 s, 0.37 GB at most; a run of 24 s ended under "
                                          "a limit of 1 GB, measured 2026-12-07"),
    Step("published", ".published", "the LINCS L1000 gene table read by its symbols, judged by its authors' numbers",
         after=("vocabularies:fetch", "authority_record:ncbi"),
         writes=("derived/published/lists.tsv", "derived/published/rows/*.tsv.gz"), memory_gb=1.5, hours=0.5,
         measured="the pilot (login node): 2 s, 0.37 GB at most; a run of 5 s ended under a limit of 1 GB, measured "
                  "2026-12-07"),
    Step("reference", ".reference", "truth T1: each deposit's reference list, each row's gene id, the reference's release",
         after=("frame", "vendor", "published", "tables"),
         writes=("derived/reference/deposits.tsv", "derived/reference/candidates.tsv", "derived/reference/rows/*.tsv.gz"),
         memory_gb=2, hours=0.5,
         measured="measured 2026-12-05 (Ensembl 116): 2:12 minutes, 0.99 GiB at most"),
    Step("routes", ".routes", "every route without IDTrack per row, the truth at the target in three tiers, T2",
         after=("reference", "tables", "gencode", "authority_record:fetch", "survey:fetch", "record:lineages"),
         reads=HISTORY,
         writes=("derived/routes/releases.tsv", "derived/routes/*.tsv.gz"), memory_gb=11, hours=0.5,
         measured="measured 2026-12-05 (Ensembl 116): 4:30 minutes, 8.24 GiB at most"),
    Step("answers", ".answers", "IDTrack's answers on both halves: undated, dated by itself, given the release",
         args=("--organism", "{organism}", "--graph", "{graph}", "--label", "{label}"), organisms=ORGANISMS,
         after=("reference",), package=True, env="idtrack",
         writes=("derived/answers/idtrack_{label}/{organism}/*.tsv.gz",
                 "derived/answers/idtrack_{label}/{organism}/dating/*.tsv"),
         memory_gb=5, hours=7.5, force="--force",
         measured="measured 2026-12-05 and 2026-12-06 (IDTrack 0.2.0, Ensembl 116), both halves, the step resumed: "
                  "human 3:15 hours over three runs (the first killed at 3 GB), 3.86 GiB at most; mouse 2:38 hours "
                  "over two runs, 2.76 GiB at most; the longest complete run 2:57:18 hours, measured 2026-12-07"),
    Step("score", ".score", "every route scored per row; pooled shares, paired differences, dating, T1 against T2, "
                            "named examples, IDTrack's faults",
         args=("--label", "{label}"), after=("routes", "answers"), package=True,
         writes=("derived/scores/{label}/rows.tsv.gz", "derived/scores/{label}/table.tsv",
                 "derived/scores/{label}/pooled.tsv", "derived/scores/{label}/paired.tsv",
                 "derived/scores/{label}/dating.tsv", "derived/scores/{label}/agreement.tsv",
                 "derived/scores/{label}/examples.tsv", "derived/scores/{label}/faults.tsv",
                 "derived/scores/{label}/table_sealed.tsv", "derived/scores/{label}/pooled_sealed.tsv",
                 "derived/scores/{label}/paired_sealed.tsv", "derived/scores/{label}/dating_sealed.tsv"),
         memory_gb=27, hours=0.5,
         measured="measured 2026-12-06 (IDTrack 0.2.0, Ensembl 116), both halves: 6:14 minutes, 20.92 GiB at most"),
    Step("endtoend", ".endtoend", "one deposit joined to the portal's pinned genes: genes, molecules, markers",
         args=("--label", "{label}"), after=("score", "fetch", "vocabularies:fetch"), package=True,
         writes=("derived/endtoend/{label}/GSE163837/summary.tsv", "derived/endtoend/{label}/GSE163837/markers.tsv",
                 "derived/endtoend/{label}/GSE163837/genes.tsv.gz",
                 "derived/endtoend/{label}/GSE163837/summary_sealed.tsv",
                 "derived/endtoend/{label}/GSE163837/markers_sealed.tsv"),
         memory_gb=3, hours=0.5,
         measured="measured 2026-12-06 (IDTrack 0.2.0, Ensembl 116): 45 seconds, 1.72 GiB at most"),
]

PUBLISH = ["derived/scores/{label}/pooled.tsv", "derived/scores/{label}/table.tsv", "derived/scores/{label}/paired.tsv",
           "derived/scores/{label}/dating.tsv", "derived/scores/{label}/agreement.tsv",
           "derived/scores/{label}/examples.tsv", "derived/scores/{label}/faults.tsv",
           "derived/endtoend/{label}/GSE163837/summary.tsv", "derived/endtoend/{label}/GSE163837/markers.tsv",
           "derived/reference/deposits.tsv", "derived/routes/releases.tsv"]

# IDTrack's outcomes on the sealed half of the fold, written by the steps and read by no published table until the
# fold is opened (`idtrack-repro experiments publish --sealed`; docs/reproduce.md, "The sealed half").
SEALED = {
    "derived/answers/idtrack_{label}/{organism}/*.tsv.gz": "IDTrack's answers per row, both halves",
    "derived/answers/idtrack_{label}/{organism}/dating/*.tsv": "IDTrack's dating of every input, both halves",
    "derived/scores/{label}/rows.tsv.gz": "every route's outcome per row, IDTrack's on both halves",
    "derived/scores/{label}/table_sealed.tsv": "the counts per input of the sealed inputs, IDTrack's and every route's",
    "derived/scores/{label}/pooled_sealed.tsv": "the pooled shares on the sealed half and both, every route",
    "derived/scores/{label}/paired_sealed.tsv": "IDTrack's routes against each other route on the sealed half and both",
    "derived/scores/{label}/dating_sealed.tsv": "the dating of the sealed inputs with IDTrack's own",
    "derived/endtoend/{label}/GSE163837/genes.tsv.gz": "every route's id per row of the end-to-end deposit, IDTrack's",
    "derived/endtoend/{label}/GSE163837/summary_sealed.tsv": "the end-to-end deposit by route where it is held out",
    "derived/endtoend/{label}/GSE163837/markers_sealed.tsv": "its markers by route where it is held out",
}

# The sealed files that are records, line by line (one row per unit, line, gene, cell or question): the opening
# keeps each in the data root and records it by its size and SHA-256; every other sealed file is a table that the
# opening publishes into the repository (docs/reproduce.md, "The sealed half").
SEALED_RECORDS = ("derived/answers/idtrack_{label}/{organism}/*.tsv.gz",
                  "derived/answers/idtrack_{label}/{organism}/dating/*.tsv", "derived/scores/{label}/rows.tsv.gz",
                  "derived/endtoend/{label}/GSE163837/genes.tsv.gz")

ENVIRONMENTS = {}

HELPERS = {"shared_references": "an analysis made after the opening, run by hand (docs/experiments/uc_lists.md, "
                                "\"Names alone on the census's shared references\")",
           "shared_references_cut": "an analysis made after the opening, run by hand (docs/experiments/uc_lists.md, "
                                    "\"A random cut of every tested shared reference\")"}

# The store (raw/ 1.4 GB: GENCODE's files, the vendor's and GEO's matrices, the imported files) and the derived tables
# (0.35 GB), as measured.
DISK_GB = 1.8

# (pattern of a stored path, source, reproducible, why): the first that matches (experiments/sources.py).
SOURCES = [
    ("*.failed_*", "a response that was not a 200, kept", "stored", "a failure of one day"),
    ("cf.10xgenomics.com/*", "the vendor's public sample files", "exact", "files of a fixed sample release"),
    ("ftp.ebi.ac.uk/pub/databases/gencode/*", "GENCODE's annotation files", "exact", "a numbered release"),
    ("ftp.ensembl.org/*", "Ensembl's FTP site: GTFs (imported, read by no step)", "exact", "an archived release"),
    ("storage.googleapis.com/adult-gtex/*", "GTEx's release files (imported, read by no step)", "exact",
     "a numbered release"),
    ("ftp.ncbi.nlm.nih.gov/geo/*/index.html", "GEO's listings of series' folders", "stored",
     "a series' folder can gain or replace files"),
    ("ftp.ncbi.nlm.nih.gov/geo/*", "GEO's supplementary files of series and samples", "stored",
     "a series' files can be added or replaced"),
]
