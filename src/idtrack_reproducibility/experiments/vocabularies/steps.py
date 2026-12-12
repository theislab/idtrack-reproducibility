"""The steps of the vocabularies experiment, its headline tables and its sources (docs/reproduce.md; the spine,
`experiments/spine.py`). Cores, memory and time limits: by the rule of docs/reproduce.md ("The steps"), at least the
measured peak plus a quarter and 2.5 times the longest complete run, at least half an hour (`measured` names the run and
its date).

The three steps that fetch (`fetch`, `fetch_partial`, `census`) append to one index of the store (`raw/index.tsv`),
so they run one after another; the index itself is no declared output, since each of them grows it after the one
before has ended (their outputs are the lists' files, never changed once stored). `lists` reads every list the three
stored, so it waits for all of them.

The modules take the data root (`--data`, `{data}`) and the truth folder (`--truth`, `{truth}`) and write under
`<data root>/experiments/vocabularies/`: the experiment's folder of the spine only while the configuration keeps the
location `experiments` at its default place (docs/data.md, "Layout")."""
from idtrack_reproducibility.experiments.spine import Step
from idtrack_reproducibility.experiments.vocabularies import roster, scored

ORGANISMS = ("homo_sapiens", "mus_musculus")
DATA = "{data}"  # the data root: the modules write `<data>/experiments/vocabularies/...` (the default location)
TRUTH = "{truth}"
COVERAGE = tuple(roster.design()["coverage"]["releases"])  # design.toml's [coverage] releases and the target
DATASETS = scored.DATASETS  # the vendor's datasets (datasets.DATASETS)
SCORED = scored.SCORED  # the lists IDTrack's answers and the scoring read, each needed by the fetch
_BY_HAND = "run by hand in the pilot"

STEPS = [
    Step("fetch", ".fetch", "every list of the roster with an https address, once, kept as fetched; "
                            "TranscriptFormer's archive streamed up to its first 1 GB",
         args=("--data", DATA),
         writes=tuple(f"raw/{x}/*" for x in SCORED) + ("raw/transcriptformer_sapiens/tf_sapiens.tar.gz.head_*",),
         fetches=True, memory_gb=2.5, hours=0.5,
         measured="run by hand in the pilot: its log 6:42 minutes (the store's index: 40 requests, 0.54 GB and the "
                  "archive's first 1.0 GB, streamed in 4:50 minutes); a run of 5 s ended under a limit of 2 GB, "
                  "measured 2026-12-05 (bodies are streamed in 1 MiB chunks)"),
    Step("fetch_partial", ".fetch", "the rest of TranscriptFormer's archive by a byte range, the two parts joined, its "
                                    "small members read",
         args=("--data", DATA, "--continue-partial", "transcriptformer_sapiens"),
         writes=("raw/transcriptformer_sapiens/tf_sapiens.tar.gz.rest_from_*",
                 "raw/transcriptformer_sapiens/tf_sapiens__vocabs__homo_sapiens_gene.h5",
                 "derived/archives/transcriptformer_sapiens/tf_sapiens.tar.gz"),
         after=("fetch",), fetches=True, from_store=True, memory_gb=2.5, hours=0.5,
         measured="run by hand in the pilot: its log 9:30 minutes (0.82 GB by one range in 9:02, the 1.8 GB archive "
                  "joined); a run of 15 s ended under a limit of 2 GB, measured 2026-12-05 (the parts are copied and "
                  "read as streams)"),
    Step("census", ".census", "the gene tables of three long-term Census builds, read with TileDB-SOMA",
         args=("--data", DATA),
         writes=("raw/census_lts_2023-12-15/var.tsv", "raw/census_lts_2025-01-30/var.tsv",
                 "raw/census_lts_2025-11-08/var.tsv"),
         after=("fetch_partial",), fetches=True, env="exp_vocabularies", memory_gb=4, hours=0.5,
         measured=f"{_BY_HAND}: the store's index and the tables' times, 17 s from the first reading asked to the last "
                  "table written; memory not measured apart"),
    Step("lists", ".lists", "every stored list read into its tokens, by kind, with the sha256 of the file read",
         args=("--data", DATA),  # one file per list of the roster that is stored; the needed ones by name
         writes=("derived/lists/lists.tsv", "derived/lists/*.tsv.gz")
         + tuple(f"derived/lists/{x}.tsv.gz" for x in SCORED),
         after=("fetch", "fetch_partial", "census"), memory_gb=8, hours=0.5,
         measured=f"{_BY_HAND}: the last run's first and last tables written 42 s apart (no log, its start "
                  "unknown); memory not measured apart"),
    Step("profiles", ".profiles", "every gene id, symbol, versioned id and protein id with the releases that list it",
         args=("--truth", TRUTH, "--data", DATA, "--organism", "{organism}"), organisms=ORGANISMS,
         writes=("derived/presence/{organism}/genes.tsv.gz", "derived/presence/{organism}/names.tsv.gz",
                 "derived/presence/{organism}/vids.tsv.gz", "derived/presence/{organism}/proteins.tsv.gz",
                 "derived/presence/{organism}/meta.json"),
         memory_gb=8, hours=0.5, reads=("truth/{organism}/gtf",),
         measured=f"{_BY_HAND}: its logs, human 2:47 minutes, mouse 2:22; memory not measured apart"),
    Step("date", ".date", "every list dated by the overlap of its tokens with each release's gene table",
         args=("--data", DATA, "--release-dates", "{idtrack_source}/docs/release_dates.csv"),
         writes=("derived/dating/overlap.tsv", "derived/dating/profiles.tsv.gz", "derived/dating/design_used.json"),
         after=("lists", "profiles"), memory_gb=8, hours=0.5,
         measured=f"{_BY_HAND}: its logs, 1:54, 2:58 and 2:08 minutes (three runs); memory not measured apart"),
    Step("datasets", ".datasets", "per-gene counts, detection and top-100 ranks of the three vendor datasets",
         args=("--data", DATA), writes=tuple(f"derived/datasets/{x}.tsv.gz" for x in DATASETS),
         after=("fetch",), memory_gb=5, hours=0.5,
         measured="run by hand in the pilot: its three tables written within 3 s (no log, its start unknown); a run "
                  "of 12 s ended under a limit of 4 GB, measured 2026-12-07"),
    Step("answers_walk", ".answers", "Ensembl's record walked: the vocabularies' tokens to the target release, "
                                     "the datasets' ids to each vocabulary's release",
         args=("walk", "--data", DATA),
         writes=("derived/answers/fate_walk.tsv.gz",) + tuple(f"derived/answers/coverage_walk_{r}.tsv.gz"
                                                              for r in COVERAGE),
         after=("lists", "profiles", "date"), memory_gb=7.5, hours=0.5, force="--force",
         reads=("truth/homo_sapiens/gtf", "truth/homo_sapiens/core"),
         measured="the pilot, 2026-11-30: 1:47 minutes, 4,124,568 KiB (4.2 GB) at most; a run of 1:53 minutes ended "
                  "under a limit of 6 GB, measured 2026-12-07"),
    Step("answers_idtrack", ".answers", "IDTrack's answers, recorded links only and inferred: the fates, the coverage, "
                                        "its own dating of every list",
         args=("idtrack", "--data", DATA, "--graph", "{graph:homo_sapiens}", "--label", "{label}", "--workers", "6"),
         force="--force",
         writes=("derived/answers/fate_idtrack_{label}.tsv.gz", "derived/answers/dating_idtrack_{label}.tsv",
                 "derived/answers/parts_idtrack_{label}/*.tsv.gz")
         + tuple(f"derived/answers/coverage_{r}_idtrack_{{label}}.tsv.gz" for r in COVERAGE),
         after=("lists", "profiles", "date"), package=True, env="idtrack", cores=6, memory_gb=30, hours=3.25,
         measured="IDTrack 0.2.0 on the graph to release 116, 2026-12-05, six workers: 79:20 minutes in two runs "
                  "(the first killed at 20 GB after 59:33, the second resuming from its parts), 23,170,800 KiB (23.7 "
                  "GB) at most; the longest complete run 1:15:18 hours, measured 2026-12-07"),
    Step("score", ".score", "the table of lists, the validation, the cards, fates, doubled genes, the portal's "
                            "releases, coverage and the inputs a dataset feeds each model",
         args=("--data", DATA, "--truth", TRUTH, "--label", "{label}"),
         writes=("derived/scores/table.tsv", "derived/scores/validation.tsv", "derived/scores/fates.tsv",
                 "derived/scores/doubled_genes.tsv.gz", "derived/scores/symbols_at_target.tsv",
                 "derived/scores/portal_releases.tsv", "derived/scores/coverage.tsv", "derived/scores/inputs.tsv",
                 "derived/scores/merged_tokens.tsv.gz", "derived/scores/cards/*.json",
                 "derived/scores/fates_sealed.tsv", "derived/scores/coverage_sealed.tsv",
                 "derived/scores/inputs_sealed.tsv", "derived/scores/merged_tokens_sealed.tsv.gz",
                 "derived/scores/table_sealed.tsv"),
         after=("lists", "profiles", "date", "datasets", "answers_walk", "answers_idtrack"), package=True,
         memory_gb=8, hours=0.5, reads=("truth/homo_sapiens/gtf",),
         measured="the pilot's three scoring runs, 2026-11-30: 7:38, 6:32 and 6:33 minutes, "
                  "5,914,608 KiB (6.1 GB) at most"),
]

# Every module with a `__main__` is a step.
HELPERS = {}

# The headline tables: copied into results/experiments/vocabularies/ by `idtrack-repro experiments publish`.
PUBLISH = ["derived/scores/table.tsv", "derived/scores/validation.tsv", "derived/scores/fates.tsv",
           "derived/scores/coverage.tsv", "derived/scores/inputs.tsv", "derived/scores/portal_releases.tsv",
           "derived/scores/symbols_at_target.tsv", "derived/dating/overlap.tsv"]

# IDTrack's outcomes on the sealed half of the fold, written by the steps and read by no published table until the
# fold is opened (`idtrack-repro experiments publish --sealed`; docs/reproduce.md, "The sealed half").
SEALED = {
    "derived/answers/fate_idtrack_{label}.tsv.gz": "IDTrack's fates of every list's tokens, both halves",
    **{f"derived/answers/coverage_{r}_idtrack_{{label}}.tsv.gz": f"IDTrack's answers to the identifiers of "
       f"release {r}, both halves" for r in COVERAGE},
    "derived/answers/dating_idtrack_{label}.tsv": "IDTrack's own dating of every list, both halves",
    "derived/answers/parts_idtrack_{label}/*.tsv.gz": "IDTrack's answers in the batches they were asked in (the "
                                                      "fates' and the coverage's rows), both halves",
    "derived/scores/table_sealed.tsv": "the rows of the lists held out, with IDTrack's own dating of each",
    "derived/scores/fates_sealed.tsv": "the fates of the lists' tokens under IDTrack, on the sealed half and on both",
    "derived/scores/coverage_sealed.tsv": "the vocabularies' coverage by IDTrack, on the sealed half and on both",
    "derived/scores/inputs_sealed.tsv": "the classes of input against IDTrack as the reference, on the sealed half "
                                        "and on both",
    "derived/scores/merged_tokens_sealed.tsv.gz": "the tokens IDTrack feeds from two or more columns, on both halves",
}

# The sealed files that are records, line by line (one row per unit, line, gene, cell or question): the opening
# keeps each in the data root and records it by its size and SHA-256; every other sealed file is a table that the
# opening publishes into the repository (docs/reproduce.md, "The sealed half").
SEALED_RECORDS = ("derived/answers/fate_idtrack_{label}.tsv.gz",) + tuple(
    f"derived/answers/coverage_{r}_idtrack_{{label}}.tsv.gz" for r in COVERAGE) + (
    "derived/answers/dating_idtrack_{label}.tsv", "derived/answers/parts_idtrack_{label}/*.tsv.gz",
    "derived/scores/merged_tokens_sealed.tsv.gz")

# `census` reads TileDB-SOMA arrays; `lists` reads one R data file (azimuth_homologs) with the Rscript the variable
# IDTRACK_EXP_RSCRIPT names (else `Rscript` on the path): the R of environments/g_r.yml.
ENVIRONMENTS = {"exp_vocabularies": "environments/exp_vocabularies.yml"}

# The store of record (raw/ 2.65 GB), the derived tables (2.01 GB, of which the joined archive of TranscriptFormer
# 1.82 GB) and the probes (0.6 MB), as measured.
DISK_GB = 4.7

# (pattern of a stored path, source, reproducible, why): the first that matches (experiments/sources.py).
SOURCES = [
    ("*.failed_*", "responses that were not a 200, kept under their own name", "stored", "a failure of one day"),
    ("transcriptformer_sapiens/*", "TranscriptFormer's weights archive on its bucket, in two byte ranges, and the "
     "members read from it", "stored",
     "an object at an unversioned address, which can be replaced; the head ends where its stream was cut"),
    ("census_lts_*/var.tsv*", "the portal's long-term Census builds: three columns of each gene table, read with "
     "TileDB-SOMA", "exact",
     "a long-term build is not changed, and the step writes the table from its array in a pinned environment "
     "(the array's own bytes are not kept)"),
    ("support_*/*", "GENCODE's page of releases and CellTypist's listing of models, imported from an earlier fetch",
     "stored", "a page and a listing of a service, revised under one address"),
    ("gf_*/*", "Hugging Face: Geneformer's dictionaries (main branch)", "stored", "a branch's file changes"),
    ("scgpt_vocab_mirror/*", "Hugging Face: a mirror of scGPT's vocabulary (main branch)", "stored",
     "a branch's file changes"),
    ("nicheformer/*", "Hugging Face: Nicheformer's vocabulary (main branch)", "stored", "a branch's file changes"),
    ("nicheformer_model_h5ad/*", "Hugging Face: Nicheformer's gene table (main branch)", "stored",
     "a branch's file changes"),
    ("tahoe_x1/*", "Hugging Face: Tahoe-x1's vocabulary (main branch)", "stored", "a branch's file changes"),
    ("scgpt_gene_info/*", "GitHub: a file attached to scGPT's repository under its id", "exact",
     "an attachment is kept under its own id and not replaced"),
    ("scgpt_vocab/*", "GitHub: scGPT's repository (main branch)", "stored", "a branch's file changes"),
    ("scfoundation/*", "GitHub: scFoundation's repository (main branch)", "stored", "a branch's file changes"),
    ("hlca_scarches/*", "GitHub: the lung atlas's mapping repository (main branch)", "stored",
     "a branch's file changes"),
    ("cellfm/*", "GitHub: CellFM's repository (main branch)", "stored", "a branch's file changes"),
    ("genecompass/*", "GitHub: GeneCompass's repository (main branch)", "stored", "a branch's file changes"),
    ("gene2vec/*", "GitHub: Gene2vec's repository (master branch)", "stored", "a branch's file changes"),
    ("cxg_pin_*/*", "GitHub: the portal's curation repository at release tags", "exact", "files at a release tag"),
    ("uce/*", "figshare: UCE's gene table by its file id", "exact", "a file id names fixed bytes (a new version "
     "takes a new id)"),
    ("azimuth_homologs/*", "Azimuth's reference server: its table of homologs", "stored",
     "a current file at one address"),
    ("celltypist_immune_low/*", "CellTypist's model store: Immune_All_Low", "stored",
     "a model file at one address, with no statement that it is never replaced"),
    ("tenx_*/*", "10x Genomics: published sample datasets and the Flex probe set under versioned paths", "exact",
     "published files under versioned paths"),
    ("gtex_*/*", "GTEx's public bucket: the median TPM tables of v8, v10 and v11", "exact",
     "a release's file under its release folder"),
    ("recount3_*/*", "recount3: the gene annotations G026 and G029", "exact", "an annotation release's file"),
    ("gdc_v22/*", "the GDC's data file of gene information by its id", "exact", "a file id names fixed bytes"),
    ("gnomad_*/*", "gnomAD's constraint tables of 2.1.1 and 4.1", "exact", "a release's file under its release folder"),
    ("hpa_v26/*", "the Human Protein Atlas: its current version", "stored", "the current site follows each version"),
    ("hpa_*/*", "the Human Protein Atlas: the archived versions 19 and 23", "exact", "an archived version's site"),
    ("string_*/*", "STRING's protein information of 11.5 and 12.5", "exact", "a version's download"),
    ("reactome/*", "Reactome's current Ensembl2Reactome table", "stored", "the current release, replaced at the same "
     "address"),
    ("omim/*", "OMIM's mim2gene, imported from an earlier fetch", "stored", "a current file, updated at the same "
     "address"),
    ("lincs_l1000/*", "NCBI GEO: the gene information of series GSE92742", "stored",
     "a series' files can be added or replaced"),
    ("msigdb_*/*", "MSigDB's files of a release", "exact", "a release's files under its own folder"),
    ("panglaodb/*", "PanglaoDB's markers of 27 March 2020", "exact", "a file under a dated name"),
    ("mgi_ensembl/*", "MGI's report of Ensembl gene ids", "stored", "a current report, made again at the same address"),
    ("allen_wmb/*", "the Allen Brain Cell Atlas's bucket: the gene table of WMB-10X of 2023-12-15", "exact",
     "a file under a dated release folder"),
]
