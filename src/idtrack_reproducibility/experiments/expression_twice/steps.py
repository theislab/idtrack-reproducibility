"""The steps of the expression experiment, its headline tables and its sources (docs/reproduce.md; the spine,
`experiments/spine.py`). Cores, memory and time limits: by the rule of docs/reproduce.md ("The steps"), at least the
measured peak plus a quarter and 2.5 times the longest complete run, at least half an hour (`measured` names the run and
its date)."""
from idtrack_reproducibility.experiments.spine import Step

STEPS = [
    Step("fetch", ".fetch", "GTEx v8's and v10's per-sample tables, models and annotations; Compara's homologies",
         writes=("raw/INDEX.tsv",), fetches=True, memory_gb=1.5, hours=1,
         measured="4.4 GB in minutes (the pilot); large files in ranges of 256 MiB; a run of 3 s ended under a limit "
                  "of 1 GB, measured 2026-12-05"),
    Step("verify", ".fetch", "every stored file of the bucket against the MD5 of the bucket's stored listing",
         args=("--verify",), after=("fetch",), memory_gb=1.5, hours=0.5,
         measured="a run of 10 s ended under a limit of 1 GB, measured 2026-12-05"),
    Step("prepare", ".prepare", "the shared samples, each release's genes, log2(TPM + 1) of the shared samples",
         writes=("prepared/genes_v8.tsv", "prepared/genes_v10.tsv", "prepared/log_v8.npy", "prepared/log_v10.npy",
                 "prepared/samples.tsv", "prepared/prepare.json"),
         after=("verify",), cores=2, memory_gb=5, hours=0.5,
         measured="the rehearsal at the target release with IDTrack 0.2.0 (2026-12-05): 9:49 minutes on 2 cores, 3.84 GB at most"),
    Step("fingerprints", ".fingerprints", "each gene's ranks, the control, the nulls, the threshold, the partners",
         writes=("fingerprints/instrument.json", "fingerprints/control.tsv", "fingerprints/null_hard.tsv",
                 "fingerprints/null_random.tsv", "fingerprints/partners.tsv", "fingerprints/partner_counts.tsv",
                 "fingerprints/rows_v8.tsv", "fingerprints/rows_v10.tsv"),
         after=("prepare",), cores=8, memory_gb=18, hours=8,
         measured="24:21 minutes on 8 cores, 11.1 GB at most; a later run on 8 cores, 54:58 minutes, 9.8 GiB; a run "
                  "of 1:31:18 hours ended under a limit of 14 GB, measured 2026-12-07; the longest complete run "
                  "1:31:16 hours, measured 2026-12-07; the longest complete run 3:10:20 hours, measured 2026-12-08"),
    Step("routes_tables", ".routes", "the routes by the tables: id with and without version, symbol, updater, recipe",
         args=("--tables", "--rscript", "{rscript}"),
         writes=("routes/vid.tsv", "routes/id.tsv", "routes/sym.tsv", "routes/upd.tsv", "routes/recipe.tsv",
                 "routes/tables.json"),
         after=("prepare",), memory_gb=6.5, hours=0.5,
         measured="the routes in one run of the pilot (2026-11-30): 1:21 minutes, 3.9 GB at most; a run of 27 s "
                  "ended under a limit of 5 GB, measured 2026-12-07"),
    Step("routes_record", ".routes", "the release-aware walk of Ensembl's record, in one and in three tiers",
         args=("--record",), writes=("routes/walk.tsv", "routes/walk_tiers.tsv"), after=("prepare",),
         memory_gb=6.5, hours=0.5, reads=("truth/homo_sapiens/gtf", "truth/homo_sapiens/core"),
         measured="the routes in one run of the pilot (2026-11-30): 1:21 minutes, 3.9 GB at most; a run of 40 s "
                  "ended under a limit of 5 GB, measured 2026-12-07"),
    Step("routes_idtrack", ".routes", "IDTrack's answers from 88 to 105, recorded links only and inferred",
         args=("--idtrack", "--graph", "{graph:homo_sapiens}", "--idtrack-python", "{idtrack_python}",
               "--idtrack-path", "{idtrack_path}", "--label", "{label}"),
         writes=("routes/idtrack-{label}/idtrack.tsv", "routes/idtrack-{label}/idtrack_strict.tsv"),
         after=("prepare",), package=True, memory_gb=5, hours=0.5,
         measured="the routes in one run of the pilot (2026-11-30): 1:21 minutes, 3.9 GB at most (IDTrack's "
                  "two routes 36 s)"),
    Step("mapping_score", ".score", "Ensembl's mapping score of each recorded gene event against the similarity",
         args=("--mapping",), writes=("score/mapping_score.tsv",), after=("fingerprints",),
         reads=("truth/homo_sapiens/core",), memory_gb=8, hours=0.5,
         measured="not measured apart (a part of the step score's 14:19 minutes and 6.4 GB, 2026-12-05)"),
    Step("score", ".score", "the truth, the instrument, every route's answers, rates, paired differences, cases",
         args=("--idtrack", "{label}"),
         writes=("score/truth.tsv", "score/instrument.tsv",
                 "score/idtrack-{label}/answers.tsv", "score/idtrack-{label}/rates.tsv",
                 "score/idtrack-{label}/paired.tsv", "score/idtrack-{label}/cases.tsv",
                 "score/idtrack-{label}/score.json", "score/idtrack-{label}/answers_sealed.tsv",
                 "score/idtrack-{label}/rates_sealed.tsv", "score/idtrack-{label}/paired_sealed.tsv",
                 "score/idtrack-{label}/cases_sealed.tsv"),
         after=("fingerprints", "routes_tables", "routes_record", "routes_idtrack"), package=True,
         memory_gb=10, hours=1,
         measured="14:19 minutes, 6,229,920 KiB (6.4 GB) at most (IDTrack 0.2.0's answers at release 116, "
                  "2026-12-05); exact peak 7.21 GB, the largest resident set of one process, in a run of 17:33 "
                  "minutes, measured 2026-12-07; the longest complete run 21:40 minutes, measured 2026-12-07"),
]

PUBLISH = ["score/instrument.tsv", "score/mapping_score.tsv", "score/idtrack-{label}/rates.tsv",
           "score/idtrack-{label}/paired.tsv", "score/idtrack-{label}/cases.tsv", "score/idtrack-{label}/score.json"]

# IDTrack's outcomes on the sealed half of the fold, written by the steps and read by no published table until the
# fold is opened (`idtrack-repro experiments publish --sealed`; docs/reproduce.md, "The sealed half").
SEALED = {
    "score/idtrack-{label}/answers_sealed.tsv": "the answers and classes of IDTrack's routes and the recipe for "
                                                "every evaluable gene of the sealed half",
    "score/idtrack-{label}/rates_sealed.tsv": "the rates by class of IDTrack's routes and the recipe on the sealed "
                                              "half and on both",
    "score/idtrack-{label}/paired_sealed.tsv": "IDTrack's routes and the recipe against the baseline, and every route "
                                               "against the recipe, paired on the sealed half and on both",
    "score/idtrack-{label}/cases_sealed.tsv": "the named cases of the halves held out, with every route's answer",
}

# The sealed files that are records, line by line (one row per unit, line, gene, cell or question): the opening
# keeps each in the data root and records it by its size and SHA-256; every other sealed file is a table that the
# opening publishes into the repository (docs/reproduce.md, "The sealed half").
SEALED_RECORDS = ("score/idtrack-{label}/answers_sealed.tsv",)

ENVIRONMENTS = {}

# Modules with a `__main__` that no step runs itself: {module: what runs it}.
HELPERS = {"idtrack_answers": "routes --idtrack runs it with IDTrack's Python (it imports nothing of this package)"}

# The store (raw/ 4.2 GB), prepared/ 7.2 GB and fingerprints/ 15 GB (both rebuildable), routes and score, as measured.
DISK_GB = 26.5

SOURCES = [
    ("storage.googleapis.com/storage/v1/*", "the GTEx bucket's listings", "stored", "the bucket gains files"),
    ("storage.googleapis.com/adult-gtex/*", "GTEx's public bucket: releases v8 and v10", "exact",
     "a release's files under its own folder"),
    ("ftp.ensembl.org/*/_index", "Ensembl's FTP site: a folder's listing", "exact", "an archived release"),
    ("ftp.ensembl.org/*", "Ensembl's FTP site: Compara 105's homologies", "exact", "an archived release"),
]
