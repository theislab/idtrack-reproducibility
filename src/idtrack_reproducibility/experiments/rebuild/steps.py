"""The steps of the rebuilding experiment, its headline tables and its sources (docs/reproduce.md; the spine,
`experiments/spine.py`). Cores, memory and time limits: by the rule of docs/reproduce.md ("The steps"), at least the
measured peak plus a quarter and 2.5 times the longest complete run, at least half an hour (`measured` names the run and
its date).

The fetch and the rebuilding of the steps take a range of releases that differs by organism (an organism's releases
in the store), so each is declared once per organism; the fetches append to one index (`raw/SOURCES.tsv`), so they
run one after another; the index itself is no declared output, since each fetch grows it after the one before has
ended (a fetch's outputs are its organism's GTF files, never changed once stored). The steps after them fan out over the organisms and wait for the rebuilding of every
organism."""
from idtrack_reproducibility.experiments.spine import Step
from idtrack_reproducibility.target import TARGET

ORGANISMS = ("homo_sapiens", "mus_musculus", "sus_scrofa")
JUDGED = ORGANISMS  # the sequence experiment's table of the whole run holds every retired gene of the three
REBUILT = ("step_homo_sapiens", "step_mus_musculus", "step_sus_scrofa")
TRUTH = ("truth/{organism}/gtf", "truth/{organism}/core", "truth/{organism}/SOURCES.tsv")
SEQUENCE = "sequence/products/full/{organism}/sequence.tsv.gz"  # the sequence experiment's table (its step `evaluate`)
_STEP_WRITES = ("products/{organism}/steps.tsv", "products/{organism}/steps/*.questions.parquet",
                "products/{organism}/steps/*.links.parquet", "products/{organism}/steps/*.events.parquet",
                "products/{organism}/steps/*.control.parquet", "products/{organism}/steps/*.info.tsv",
                f"derived/{{organism}}/stable_id_event_{TARGET}.parquet", "derived/{organism}/genes_*.parquet",
                "derived/{organism}/models_*.parquet")
_BY_HAND = "not measured apart (run by hand in the pilot, its log gives no time)"

STEPS = [
    Step("fetch_homo_sapiens", ".fetch",
         "Ensembl's GTF files of human, releases 75 to the target, with listings and CHECKSUMS",
         args=("--organism", "{organism}", "--releases", f"75-{TARGET}"), organisms=("homo_sapiens",),
         writes=("raw/release-*/gtf/{organism}/*.gtf.gz",),fetches=True, memory_gb=1, hours=0.5,
         measured="the store's index: 123 requests, 2.1 GB in 4.5 minutes"),
    Step("fetch_mus_musculus", ".fetch",
         "Ensembl's GTF files of mouse, releases 67 to the target, with listings and CHECKSUMS",
         args=("--organism", "{organism}", "--releases", f"67-{TARGET}"), organisms=("mus_musculus",),
         writes=("raw/release-*/gtf/{organism}/*.gtf.gz",),after=("fetch_homo_sapiens",),
         fetches=True, memory_gb=1, hours=0.5, measured="the store's index: 142 requests, 1.4 GB in 4.8 minutes"),
    Step("fetch_sus_scrofa", ".fetch",
         "Ensembl's GTF files of pig, releases 89 to the target, with listings and CHECKSUMS",
         args=("--organism", "{organism}", "--releases", f"89-{TARGET}"), organisms=("sus_scrofa",),
         writes=("raw/release-*/gtf/{organism}/*.gtf.gz",),after=("fetch_mus_musculus",),
         fetches=True, memory_gb=1.5, hours=0.5, measured="the store's index: 81 requests, 0.5 GB in 2.7 minutes; a "
                                                        "run of 8 s ended under a limit of 1 GB, measured 2026-12-05"),
    Step("step_homo_sapiens", ".step", "human's steps from 75: questions, the record's tiers, every rule's links, control",
         args=("--organism", "{organism}", "--first", "75", "--last", str(TARGET)), organisms=("homo_sapiens",),
         writes=_STEP_WRITES, after=("fetch_homo_sapiens", "record:lineages"), memory_gb=12, hours=1, force="--force",
         reads=TRUTH + ("truth/{organism}/chain",),
         measured="19:49 minutes, 6.6 GiB at most (the pilot, 2026-11-30; the steps' own record of their peak); a "
                  "run of 20:40 minutes ended under a limit of 9 GB, measured 2026-12-06; the longest complete run "
                  "20:40 minutes, measured 2026-12-06; the longest complete run 23:15 minutes, measured 2026-12-08"),
    Step("step_mus_musculus", ".step", "mouse's steps from 67: questions, the record's tiers, every rule's links, control",
         args=("--organism", "{organism}", "--first", "67", "--last", str(TARGET)), organisms=("mus_musculus",),
         writes=_STEP_WRITES, after=("fetch_mus_musculus", "record:lineages"), memory_gb=7.5, hours=0.7,
         force="--force",
         reads=TRUTH + ("truth/{organism}/chain",),
         measured="13:43 minutes, 4.7 GiB at most (the pilot, 2026-11-30; the steps' own record of their peak); a "
                  "run of 13:57 minutes ended under a limit of 6 GB, measured 2026-12-06; the longest complete run "
                  "13:57 minutes, measured 2026-12-06; the longest complete run 16:36 minutes, measured 2026-12-08"),
    Step("step_sus_scrofa", ".step", "pig's steps from 89: questions, the record's tiers, every rule's links, control",
         args=("--organism", "{organism}", "--first", "89", "--last", str(TARGET)), organisms=("sus_scrofa",),
         writes=_STEP_WRITES, after=("fetch_sus_scrofa", "record:lineages"), memory_gb=4, hours=0.5, force="--force",
         reads=TRUTH + ("truth/{organism}/chain",),
         measured="1:38 minutes, 2.3 GiB at most (the pilot, 2026-11-30); a run of 1:52 minutes ended under a limit "
                  "of 3 GB, measured 2026-12-07"),
    Step("score", ".score", "recall, agreement, outcomes per retired id, the steps, the control, seeded samples",
         args=("--organism", "{organism}"), organisms=ORGANISMS,
         writes=("products/{organism}/scores/tiers.tsv", "products/{organism}/scores/rules.tsv",
                 "products/{organism}/scores/recall_by_class.tsv", "products/{organism}/scores/outcomes.tsv",
                 "products/{organism}/scores/by_step.tsv", "products/{organism}/scores/control.tsv",
                 "products/{organism}/scores/samples_silent.tsv", "products/{organism}/scores/samples_elsewhere.tsv",
                 "products/{organism}/scores/samples_missed.tsv", "products/{organism}/scores/summary.json"),
         after=REBUILT, memory_gb=12, hours=0.5, reads=("truth/{organism}/gtf",),
         measured="a run of 24 s ended under a limit of 9 GB, measured 2026-12-07 (run by hand in the pilot, its log "
                  "gives no time); the limit of the rebuilding step, whose tables it reads"),
    Step("gap", ".gap", "the coordinates rule across a gap: a retired gene brought back under a new id later",
         args=("--organism", "{organism}"), organisms=ORGANISMS, writes=("products/{organism}/scores/gap.tsv",),
         after=REBUILT, memory_gb=12, hours=0.5, reads=("truth/{organism}/gtf", "truth/{organism}/SOURCES.tsv"),
         measured="a run of 18 s ended under a limit of 9 GB, measured 2026-12-07 (run by hand in the pilot, its log "
                  "gives no time); it holds every release's gene table, as the rebuilding step does"),
    Step("queries", ".answers", "the ids to ask IDTrack: the retired ids of both halves without a gene-level successor",
         args=("--organism", "{organism}", "--export"), organisms=ORGANISMS,
         writes=("products/{organism}/answer_queries.tsv",), after=REBUILT, memory_gb=2.5, hours=0.5,
         measured="a run of 4 s ended under a limit of 2 GB, measured 2026-12-07 (run by hand in the pilot, its log "
                  "gives no time); it reads the questions' tables alone"),
    Step("answers", ".answers",
         "IDTrack's answers to the step's new release and to the target, inferred and recorded links only",
         args=("--organism", "{organism}", "--graph", "{graph}", "--label", "{label}"), organisms=ORGANISMS,
         writes=("products/{organism}/answers_{label}.jsonl.gz", "products/{organism}/answers_{label}.json"),
         after=("queries",), package=True, env="idtrack", memory_gb=4, hours=0.5,
         measured="the open half: human 28 s, mouse 36 s and 1.6 GB at most, pig 18 s (the pilot, 2026-11-30; the "
                  "human and pig runs ended before a peak was sampled); a graph of human loaded and asked: 2.7 GB at "
                  "most (the survey's dating runs of 2026-11-30); both halves ask about twice as many ids"),
    Step("compare", ".compare", "the rebuilt links beside IDTrack's best genes per id, at the step and at the target",
         args=("--organism", "{organism}", "--version", "{label}"), organisms=ORGANISMS,
         writes=("products/{organism}/scores/compare_{label}.tsv",
                 "products/{organism}/scores/compare_{label}_summary.tsv",
                 "products/{organism}/scores/compare_{label}_summary_sealed.tsv",
                 "products/{organism}/scores/named_checks_{label}.tsv"),
         after=REBUILT + ("answers",), package=True, memory_gb=9, hours=0.5, reads=TRUTH,
         measured=_BY_HAND + "; it holds the same record as the rebuilding step"),
    Step("judge", ".judge", "every route's links judged by sequence (the sequence experiment's table of retired genes)",
         args=("--organism", "{organism}", "--sequence", "{experiments}/" + SEQUENCE, "--version", "{label}"),
         organisms=JUDGED, writes=("products/{organism}/scores/judged.tsv",
                                   "products/{organism}/scores/judged_summary.tsv",
                                   "products/{organism}/scores/judged_rates.tsv",
                                   "products/{organism}/scores/judged_summary_sealed.tsv",
                                   "products/{organism}/scores/judged_rates_sealed.tsv"),
         after=REBUILT + ("answers", "sequence:evaluate"), package=True, memory_gb=7, hours=0.5, reads=TRUTH,
         measured="human 1:50 minutes and 5.0 GB at most, mouse 2:00 and 3.9 GB, pig 0:39 and 1.5 GB "
                  "(measured 2026-12-01)"),
]

PUBLISH = [f"products/{o}/scores/{t}" for o in ORGANISMS for t in (
    "outcomes.tsv", "rules.tsv", "recall_by_class.tsv", "by_step.tsv", "control.tsv", "tiers.tsv", "gap.tsv",
    "compare_{label}_summary.tsv")] + [f"products/{o}/scores/{t}" for o in JUDGED
                                     for t in ("judged_summary.tsv", "judged_rates.tsv")]

# IDTrack's outcomes on the sealed half of the fold, written by the steps and read by no published table until the
# fold is opened (`idtrack-repro experiments publish --sealed`; docs/reproduce.md, "The sealed half").
SEALED = {
    "products/{organism}/scores/compare_{label}.tsv": "every id's rebuilt links beside IDTrack's answer, both halves",
    "products/{organism}/scores/compare_{label}_summary_sealed.tsv":
        "the classes of the rules against IDTrack on the sealed half and both",
    "products/{organism}/scores/judged.tsv": "every link judged by sequence, IDTrack's on both halves",
    "products/{organism}/scores/judged_summary_sealed.tsv": "the links by verdict on the sealed half and both",
    "products/{organism}/scores/judged_rates_sealed.tsv":
        "the share right by sequence on the sealed half and both, IDTrack's and the routes compared",
}

# The sealed files that are records, line by line (one row per unit, line, gene, cell or question): the opening
# keeps each in the data root and records it by its size and SHA-256; every other sealed file is a table that the
# opening publishes into the repository (docs/reproduce.md, "The sealed half").
SEALED_RECORDS = ("products/{organism}/scores/compare_{label}.tsv", "products/{organism}/scores/judged.tsv")

ENVIRONMENTS = {}

# Modules with a `__main__` that no step runs itself: {module: what runs it}.
HELPERS = {"models": "the steps' rebuilding builds each release's tables when they are missing (`models.load`); "
                     "by hand it rebuilds them (`--force`)"}

# The store of record (raw/ 3.8 GB), derived/ 1.1 GB (rebuildable) and products/ 0.05 GB, as measured.
DISK_GB = 4.8

# The store's index: a table of rows (experiments/sources.py).
STORE_INDEX = ("SOURCES.tsv",)

# (pattern of a stored path, source, reproducible, why): the first that matches (experiments/sources.py).
SOURCES = [
    ("*.failed-*", "a failed or refused response, kept", "stored", "an error of a day"),
    ("release-*/gtf/*/index.html", "Ensembl's FTP site: a release's GTF folder listing", "stored",
     "a listing the server writes for each request"),
    ("release-*/gtf/*/CHECKSUMS", "Ensembl's FTP site: a release's GTF checksums", "exact", "an archived release"),
    ("release-*/gtf/*/*.gtf.gz", "Ensembl's FTP site: a release's GTF file", "exact", "an archived release"),
]
