"""The steps of the portal experiment, its headline tables and its sources (docs/reproduce.md; the spine,
`experiments/spine.py`). Cores, memory and time limits: by the rule of docs/reproduce.md ("The steps"), at least the
measured peak plus a quarter and 2.5 times the longest complete run, at least half an hour (`measured` names the run and
its date). The fetching steps write one store and its index, so they run one after another."""
from idtrack_reproducibility.experiments.spine import Step

ORGANISMS = ("homo_sapiens", "mus_musculus")

STEPS = [
    Step("fetch_curation", ".fetch", "the portal's code, lists and gene references at their commits; issue 572",
         args=("curation",), writes=("derived/commits.tsv", "raw/curation"), fetches=True,
         from_store=True, memory_gb=1.5, hours=0.5,
         measured="the store's index: 18 files, 6.3 MB in under a minute, and GitHub's API at 30 requests an hour; a "
                  "run of 5 s ended under a limit of 1 GB, measured 2026-12-05"),
    Step("fetch_census", ".fetch", "the gene tables of four Census builds (their arrays, whole)",
         args=("census",), writes=("raw/census",), after=("fetch_curation",), fetches=True, memory_gb=1.5, hours=0.5,
         measured="the store's index: 364 requests, 109 MB in 4.8 minutes; a run of 1 s ended under a limit of 1 GB, "
                  "measured 2026-12-05"),
    Step("fetch_ensembl", ".fetch", "Ensembl's GTFs of the pins (104, 110, 114) with their CHECKSUMS",
         args=("ensembl",), writes=("raw/ensembl",), after=("fetch_census",), fetches=True, memory_gb=1.5, hours=0.5,
         measured="the store's index: 12 requests, 273 MB in under a minute; a run of 1 s ended under a limit of 1 "
                  "GB, measured 2026-12-05"),
    Step("lists", ".lists", "the removed ids of both migrations, checked against the references' difference",
         writes=("derived/lists.tsv", "derived/lists_check.tsv"), after=("fetch_curation",), memory_gb=2.5, hours=0.5,
         measured="a run of 4 s ended under a limit of 2 GB, measured 2026-12-07; seconds"),
    Step("truth", ".truth", "Ensembl's record in three tiers, the place, the portal's rule, the committees",
         args=("--organisms", "{organism}"), organisms=ORGANISMS,
         writes=("derived/truth_{organism}.tsv", "derived/exons_{organism}_*.tsv.gz"),
         after=("lists", "fetch_ensembl", "record:lineages"),
         memory_gb=9, hours=0.5,
         reads=("truth/{organism}/gtf", "truth/{organism}/core"),
         measured="human 1:46 minutes, 5.2 GB at most; mouse 1:21, 4.2 GB (the rehearsal's runs, 2026-11-30); a run "
                  "of 54 s ended under a limit of 7 GB, measured 2026-12-07"),
    Step("census", ".census", "the Census builds' genes, presence and datasets, read with TileDB-SOMA",
         writes=("derived/census_genes_*.tsv", "derived/census_presence_*.tsv.gz", "derived/census_datasets_*.tsv"),
         after=("fetch_census",), env="exp_portal", memory_gb=10, hours=0.5,
         measured="6:08 minutes and 4.8 GB at most in one run of the rehearsal (2026-11-30); another ran out of "
                  "memory at 6 GB, 6.3 GB its last sample; a run of 6:13 minutes ended under a limit of 8 GB, "
                  "measured 2026-12-07"),
    Step("answers", ".answers", "IDTrack's answers for every removed id, recorded links only and inferred",
         args=("--graph", "homo_sapiens={graph:homo_sapiens}", "--graph", "mus_musculus={graph:mus_musculus}"),
         writes=("derived/answers_{label}_homo_sapiens.tsv", "derived/answers_{label}_mus_musculus.tsv"),
         after=("lists",), package=True, env="idtrack", memory_gb=4.5, hours=0.5,
         measured="0:33 minutes, 3.35 GB at most (the rehearsal at the target release with IDTrack 0.2.0, "
                  "2026-12-05)"),
    Step("classes", ".score", "the removed ids' classes of Ensembl's record on every half (no answer of IDTrack)",
         args=("--classes",), writes=("derived/classes.tsv",), after=("truth", "census"), memory_gb=1.5, hours=0.5,
         measured="a run of 4 s ended under a limit of 1 GB, measured 2026-12-07; a part of what `score` made in "
                  "1:07 minutes and 0.18 GB at most (the rehearsal's run, 2026-11-30)"),
    Step("score", ".score", "the removed ids' table, policies, paired comparisons, named cases",
         args=("--idtrack", "{label}"),
         writes=("scored_{label}/removed_ids.tsv", "scored_{label}/policies.tsv",
                 "scored_{label}/paired.tsv", "scored_{label}/renamed.tsv", "scored_{label}/named_cases.tsv",
                 "scored_{label}/counted_only.tsv", "scored_{label}/policies_sealed.tsv",
                 "scored_{label}/paired_sealed.tsv", "scored_{label}/removed_ids_sealed.tsv",
                 "scored_{label}/renamed_sealed.tsv", "scored_{label}/named_cases_sealed.tsv"),
         after=("truth", "census", "answers"), package=True, memory_gb=1, hours=0.5,
         measured="1:07 minutes, 0.18 GB at most (the rehearsal's run, 2026-11-30); with the intervals over "
                  "lineages 5:34 minutes, 0.19 GB (a run on stored inputs, 2026-12-10)"),
    Step("intake", ".intake", "the first look at intake: what hosted copies lack of their depositors' lists",
         writes=("derived/intake_datasets.tsv", "derived/intake_absent.tsv"), after=("census", "truth"),
         fetches=True, memory_gb=10, hours=1, reads=("truth/homo_sapiens/gtf", "truth/homo_sapiens/core"),
         measured="the store's index: 60 collections, 25 ranges and 39 GEO files in 8 minutes; a run limited to 4 GB "
                  "ran out of memory in the rehearsal of 2026-11-30 (it reads Ensembl's record as `truth` does: 5.2 "
                  "GB at most there); a run of 2:39 minutes ended under a limit of 8 GB, measured 2026-12-05"),
]

# The headline tables: copied into results/experiments/portal/ by `idtrack-repro experiments publish`.
PUBLISH = ["derived/classes.tsv", "scored_{label}/policies.tsv", "scored_{label}/paired.tsv",
           "scored_{label}/renamed.tsv", "scored_{label}/named_cases.tsv", "scored_{label}/counted_only.tsv",
           "scored_{label}/removed_ids.tsv", "derived/lists_check.tsv", "derived/intake_datasets.tsv"]

# IDTrack's outcomes on the sealed half of the fold, written by the steps and read by no published table until the
# fold is opened (`idtrack-repro experiments publish --sealed`; docs/reproduce.md, "The sealed half").
SEALED = {
    "scored_{label}/policies_sealed.tsv": "every policy judged by place on the sealed half and on both",
    "scored_{label}/paired_sealed.tsv": "IDTrack's policies against every other, paired on the sealed half and on both",
    "scored_{label}/removed_ids_sealed.tsv": "every removed id of the sealed half with IDTrack's answers and their "
                                            "judgement",
    "scored_{label}/renamed_sealed.tsv": "the curators' renames of the sealed half with IDTrack's answers",
    "scored_{label}/named_cases_sealed.tsv": "the named cases drawn among the held-out ids, every policy's answer",
}

# Every sealed file of the experiment is a table that the opening publishes into the repository: none is a record
# kept in the data root (docs/reproduce.md, "The sealed half").
SEALED_RECORDS = ()

ENVIRONMENTS = {"exp_portal": "environments/exp_portal.yml"}

# The store of record (raw/ 0.41 GB) and the derived tables (0.46 GB), as measured at the target release (2026-12-05).
DISK_GB = 0.9

# (pattern of a stored path, source, reproducible, why): the first that matches (experiments/sources.py).
SOURCES = [
    ("curation/*", "the portal's curation repository", "exact", "files at fixed commits"),
    ("github_api/issue_572*", "GitHub's API: issue 572", "stored", "an issue's comments can be edited or added to"),
    ("github_api/*", "GitHub's API: commits and file histories", "stored",
     "a file's history grows with every later commit"),
    ("copied/*", "copies from another reader's store, recorded in COPIED.tsv", "stored",
     "GitHub's API refused this store's requests; the copies' record names the original address"),
    ("census/_listing/*", "the Census bucket's listings", "stored", "the bucket gains builds"),
    ("census/*", "the Census builds' arrays", "exact", "a long-term build is not changed"),
    ("census_docs/*", "the Census's documentation pages (main branch)", "stored", "a branch's page changes"),
    ("ensembl/*", "Ensembl's FTP site: the pins' GTFs", "exact", "an archived release"),
    ("curation_api/*", "the portal's curation API", "stored", "a collection's record changes with its revisions"),
    ("hosted/*", "the portal's hosted dataset files (byte ranges)", "stored", "a dataset is revised under its id"),
    ("geo/*", "NCBI GEO's files of the intake's series", "stored", "a series' files can be added or replaced"),
]
