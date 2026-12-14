"""The steps of the survey (its pilot, then its census, the second frame and the bulk stratum), its headline tables and
its sources (docs/reproduce.md; the spine, `experiments/spine.py`). Memory and time limits from a measured run
(`measured` names it), by the rule of docs/reproduce.md ("The steps"): at least the peak plus a quarter, rounded up
(twice the level at which a run was killed for its memory), and at least 2.5 times the longest complete run; a fetch
step measured on stored files adds what a real fetch takes; the census conversions, measured a release at a time, take
at least their peak plus a quarter rounded up to half a GB and twice their projected time."""
from idtrack_reproducibility.experiments.spine import Step

DAY = "2026-11-30"  # the day of the universe's snapshot that the pilot read (`pilot --day`)
DATED = ("homo_sapiens", "mus_musculus", "sus_scrofa", "macaca_mulatta")  # the organisms whose lists were dated

STEPS = [
    Step("universe", ".pilot", "the universe of the day: GEO's single-cell series by NCBI's query service",
         args=("universe", "--day", DAY), writes=(f"records/universe_{DAY}.jsonl",), fetches=True, from_store=True,
         memory_gb=1.5, hours=0.5, measured="the store's index: 212 requests, 271 MB in 7.4 minutes; a run of 18 s "
                                          "ended under a limit of 1 GB, measured 2026-12-05"),
    Step("sample", ".pilot", "the seeded stratified sample of 288 series",
         args=("sample", "--day", DAY), writes=("records/pilot_sample.jsonl",), after=("universe",),
         memory_gb=2, hours=0.5, measured="not measured apart; seconds"),
    Step("fetch", ".pilot", "per series its listing, SOFT file and up to three gene lists",
         args=("fetch", "--day", DAY), writes=("records/pilot_series.jsonl", "records/pilot_fetches.jsonl"),
         after=("sample",), fetches=True, memory_gb=1.5, hours=1,
         measured="15:09 minutes, 49 MB at most (one run, 2026-11-30; a first attempt at 2 GB ran out of memory "
                  "reading a listing: 0.5 GB); a run of 23 s ended under a limit of 1 GB, measured 2026-12-05"),
    Step("ranges", ".pilot", "the trials of reading by byte ranges",
         args=("ranges", "--day", DAY), writes=("records/range_trials.jsonl",), after=("fetch",), fetches=True,
         from_store=True, memory_gb=2.5, hours=1,
         measured="a run of 15 s ended under a limit of 2 GB, measured 2026-12-05"),
    Step("read", ".pilot", "every fetched list read by the reader",
         args=("read", "--day", DAY), writes=("records/readings.jsonl", "records/lists.jsonl"), after=("fetch",),
         memory_gb=2, hours=0.5,
         measured="measured 2026-12-05: 56 seconds, 0.92 GiB at most"),
    Step("stated", ".pilot", "each series' statement of its release, from its SOFT file",
         args=("stated", "--day", DAY), writes=("records/stated.jsonl",), after=("fetch",),
         memory_gb=1.5, hours=0.5,
         measured="measured 2026-12-05: 58 seconds, 0.60 GiB at most; exact peak 1.2 GB, the largest resident set of "
                  "one process, in a run of 58 s, measured 2026-12-07"),
    Step("dating", ".dating", "each list dated by IDTrack",
         args=("--readings", "{root}/records/readings.jsonl", "--out", "{root}/records/datings_{organism}.jsonl",
               "--graph", "{organism}={graph}", "--organisms", "{organism}"), organisms=DATED, force="--force",
         writes=("records/datings_{organism}.jsonl",), after=("read",), package=True, env="idtrack",
         memory_gb=5, hours=0.5,
         measured="measured 2026-12-05 (IDTrack 0.2.0, Ensembl 116): human 2:16 minutes, 3.41 GiB at most; mouse 2:14, "
                  "2.36 GiB"),
    Step("summary", ".summary", "the pilot's tables from its records",
         args=("--day", DAY, "--release-dates", "{idtrack_package}/default_config/ensembl_release_dates.json"),
         writes=("records/summary.json", "records/summary_sealed.json", "records/summary_dating.json",
                 "records/measures.json")
         + tuple(f"records/series_datings_{o}{s}.jsonl" for o in DATED for s in ("", "_sealed")),
         after=("dating", "stated", "ranges"),
         package=True, env="idtrack",
         memory_gb=2, hours=0.5, measured="not measured apart; seconds"),
]

FIVE = ("homo_sapiens", "mus_musculus", "sus_scrofa", "macaca_mulatta", "macaca_fascicularis")
SHARDS = 5  # human's and mouse's census conversions in shards by release (`conversions.py`, `--shard`): of 5, so
# that a release's shard is its last digit and each shard's tables are known by their names before the plan is made
SHARDED = ("homo_sapiens", "mus_musculus")
WHOLE = tuple(o for o in FIVE if o not in SHARDED)
CONVERSIONS_MEASURED = ("IDTrack 0.2.0 at the commit of the run (2026-12-07), the rehearsal's strings and plans, one "
                        "release of each organism converted whole (human two: release 68, the slowest under the "
                        "package before its repair, 1,246 s, and 116, 1,051 s), each table equal to the rehearsal's")
RELEASE_DATES = "{idtrack_package}/default_config/ensembl_release_dates.json"

STEPS += [
    Step("census_fetch", ".census", "the census: every series of the universe, its listing, SOFT head and lists",
         args=("fetch", "--day", DAY, "--max-hours", "23.2"), writes=("records/census/series.jsonl",
                                                                   "records/census/fetches.jsonl",
                                                                   "records/census/range_lists/*/*"),
         after=("universe",), fetches=True, from_store=True, memory_gb=5, hours=23.75,
         measured="35,430 series in about 2.5 days at one request a second (2026-11-30 to 2026-12-02: three "
                  "runs of one stream, then three streams at 0.6 a second for 14 hours); 1.5 GB sampled, a burst "
                  "to 3 GB on one HDF5 file before the read was bounded; the step resumes and ends with an error "
                  "while series.jsonl lacks a series of the universe, so it is submitted again until the census is "
                  "whole; the limit is the queue's, 23.75 h, and `--max-hours 23.2` ends a run about half an hour "
                  "before it"),
    Step("census_read", ".census", "every fetched list read; each distinct content stored once",
         args=("read", "--day", DAY), force="--force",
         writes=("records/census/readings.jsonl", "records/census/lists.jsonl"), after=("census_fetch",),
         memory_gb=5, hours=16.5,
         measured="measured 2026-12-06: 5:37:58 hours, 3.50 GiB at most (the 42,846 lists; about half a second of "
                  "reading a list); the longest complete run 5:55:47 hours, measured 2026-12-07; the longest "
                  "complete run 6:34:28 hours, measured 2026-12-08"),
    Step("census_stated", ".census", "every census series' statement and dates",
         args=("stated", "--day", DAY), force="--force", writes=("records/census/stated.jsonl",),
         after=("census_fetch",), memory_gb=2, hours=3,
         measured="measured 2026-12-05: 59:16 minutes, 0.90 GiB at most; the longest complete run 1:01:55 hours, "
                  "measured 2026-12-07; the longest complete run 1:07:00 hours, measured 2026-12-08"),
    Step("census_fields", ".census", "the release fields of the HDF5 files read by ranges",
         args=("fields", "--day", DAY), force="--force", writes=("records/census/file_fields.jsonl",),
         after=("census_fetch",), memory_gb=1, hours=1.7,
         measured="measured 2026-12-05: 13:58 minutes, 0.68 GiB at most; the longest complete run 29:27 minutes, "
                  "measured 2026-12-07; the longest complete run 38:32 minutes, measured 2026-12-08"),
    Step("census_labels", ".census", "which series hold a matrix with their authors' cell labels",
         args=("labels", "--day", DAY), force="--force", writes=("records/census/labels.jsonl",),
         after=("census_fetch",), memory_gb=1, hours=1.8,
         measured="measured 2026-12-05: 30:09 minutes, 0.60 GiB at most; the longest complete run 43:08 minutes, "
                  "measured 2026-12-08"),
    Step("census_overlap", ".overlap", "each distinct list dated by overlap with every release's gene table",
         args=("--frame", "census"), force="--force", writes=("records/census/overlap.jsonl",), after=("census_read",),
         reads=("truth/homo_sapiens/gtf", "truth/mus_musculus/gtf"), memory_gb=5, hours=2.25,
         measured="measured 2026-12-06 (Ensembl 116): 43:57 minutes, 3.47 GiB at most; the longest complete run "
                  "48:42 minutes, measured 2026-12-08"),
    Step("census_dating", ".dating", "each census list dated by IDTrack",
         args=("--readings", "{root}/records/census/readings.jsonl",
               "--out", "{root}/records/census/datings/idtrack-{label}/{organism}_0of1.jsonl",
               "--graph", "{organism}={graph}", "--organisms", "{organism}", "--shard", "0/1"), force="--force",
         organisms=FIVE, writes=("records/census/datings/idtrack-{label}/{organism}_0of1.jsonl",),
         after=("census_read",), package=True, env="idtrack", memory_gb=10, hours=13.75,
         measured="measured 2026-12-06 (IDTrack 0.2.0, Ensembl 116), one run each: human 4:40:34 hours, 4.78 GiB at "
                  "most (5.01 GB); mouse 4:26:58 hours, 2.49 GiB; pig 7:24 minutes, 0.95 GiB; rhesus macaque 7:25 "
                  "minutes, 0.94 GiB; crab-eating macaque 1:56 minutes, 0.60 GiB; the step dates an organism in one "
                  "run, whose file is the one the analysis reads; a run of 4:40:34 hours ended under a limit of 8 "
                  "GB, measured 2026-12-06; the longest complete run 5:24:28 hours, measured 2026-12-09"),
    Step("census_guessers", ".guessers", "the two published release guessers on every census list",
         args=("run",), writes=("records/census/guessers.jsonl",), after=("census_read",), fetches=True,
         env="survey_guessers", memory_gb=10, hours=3.5,
         measured="measured 2026-12-06: 59:13 minutes, 3.06 GiB at most, the guessers' signature files in the store; "
                  "cbGenes bounded to 3 GB a list. A real fetch adds cbGenes' 34 signature files (170.4 MB, 163.8 MB "
                  "of it NCBI's symbols); cbGenes fetches them itself, so the store holds no request times, and the "
                  "limit takes the shard runs in which the files were written (2026-11-30 to 2026-12-02: 1:10:51 "
                  "summed) with the run above: 2:10:04, plus a half; a run of 59:13 minutes ended under a limit of 8 "
                  "GB, measured 2026-12-06"),
    Step("census_conversions_plan", ".conversions", "the strings of the whole lists and the releases to read them at",
         args=("plan", "--label", "idtrack-{label}"),
         writes=("records/census/conversions/idtrack-{label}/*/plan.json",
                 "records/census/conversions/idtrack-{label}/*/strings.json.gz"),
         after=("census_dating", "census_overlap"), package=True, env="idtrack", memory_gb=30, hours=0.5,
         measured="measured 2026-12-06 (Ensembl 116): 4:22 minutes, 11.75 GiB at most (every organism's strings at "
                  "once); a run at 8 GB was killed for memory; a run of 4:22 minutes ended under a limit of 24 GB, "
                  "measured 2026-12-06"),
    Step("census_conversions", ".conversions", "each string converted from each planned release to the target release",
         args=("run", "--label", "idtrack-{label}", "--organism", "{organism}", "--graph", "{graph}"),
         organisms=WHOLE, writes=("records/census/conversions/idtrack-{label}/{organism}/none.json.gz",
                                  "records/census/conversions/idtrack-{label}/{organism}/[0-9]*.json.gz"),
         after=("census_conversions_plan",), package=True, env="idtrack", memory_gb=3, hours=19.6,
         measured=CONVERSIONS_MEASURED + "; one unit an organism where its releases times its measured release come to "
                  "at most 12 hours: rhesus 70 x 321 s = 6.2 hours, 9.8 hours with the later releases' cost on the "
                  "package before its repair (1,488 s over 950 s a release), pig 49 x 241 s = 3.3 hours, crab-eating "
                  "macaque 27 x 97 s = 0.7 hours; 1.75 GiB at most (pig)"
                  + "; three times a sampled 0.752 GB in a run of 1:08:52 hours, measured 2026-12-06"),
] + [
    Step(f"census_conversions_{i}of{SHARDS}", ".conversions",
         f"each string converted to the target release from the planned releases ending in {i} or {i + SHARDS}"
         + (" and without a release" if i == 0 else ""),
         args=("run", "--label", "idtrack-{label}", "--organism", "{organism}", "--graph", "{graph}",
               "--shard", f"{i}/{SHARDS}"),
         organisms=SHARDED, writes=(("records/census/conversions/idtrack-{label}/{organism}/none.json.gz",) if i == 0
                                    else ()) + (f"records/census/conversions/idtrack-{{label}}/{{organism}}/"
                                                f"[0-9]*[{i}{i + SHARDS}].json.gz",),
         after=("census_conversions_plan",), package=True, env="idtrack", memory_gb=5.5, hours=12.5,
         measured=CONVERSIONS_MEASURED + f"; {SHARDS} units an organism where its releases times its measured release "
                  "pass 12 hours (human 47 x 1,246 s = 16.3 hours, mouse 70 x 1,068 s = 20.8 hours): the largest "
                  "shard holds 10 of human's releases (3.5 hours) and 15 of mouse's (4.5 hours, 5.5 hours with the "
                  "later releases' cost on the package before its repair, 1,611 s over 1,303 s a release); 4.06 GiB "
                  "at most (human)"
                  + "; the longest complete run 4:55:21 hours, measured 2026-12-09")
    for i in range(SHARDS)
] + [
    Step("census_analysis", ".analysis", "the census's numbers with their intervals, on every half of the fold",
         args=("--label", "idtrack-{label}", "--release-dates", RELEASE_DATES),
         writes=("records/census/analysis_idtrack-{label}.json", "records/census/analysis_idtrack-{label}_sealed.json",
                 "records/census/dating_idtrack-{label}.json", "records/census/figure1_series.tsv",
                 "records/census/figure1_series_sealed.tsv", "records/census/guessers_compared.jsonl",
                 "records/census/guessers_compared_sealed.jsonl", "records/census/pairs_compared.jsonl",
                 "records/census/reading_300_all.tsv", "records/census/reading_300_not_stated.tsv",
                 "records/census/pairs_*.parquet"),
         after=("census_conversions",) + tuple(f"census_conversions_{i}of{SHARDS}" for i in range(SHARDS))
         + ("census_guessers", "census_stated", "census_fields", "census_labels", "arrayexpress_overlap",
            "bulk_overlap"), package=True, env="idtrack", memory_gb=24, hours=8,
         measured="all parts but the conversions' 4:22 hours (the pairs most of it); the conversions' parts 0:28 "
                  "hours, 10 GB, each table read once"),
    Step("instance_choose", ".instance", "the instance by rule among the series two of whose lists' bands do not meet",
         args=("choose",), writes=("records/census/instance.json",), after=("census_overlap",), memory_gb=1, hours=0.5,
         measured="measured 2026-12-06 (Ensembl 116): 51 seconds, 0.50 GiB at most"),
    Step("instance_opening", ".instance", "the two samples of the instance and of the case the paper opens on, each "
         "pair fetched and joined by name and by id",
         args=("opening", "--graph", "{graph:homo_sapiens}"),
         writes=("records/census/instance_*.json",),
         after=("instance_choose",), fetches=True, package=True, env="idtrack", memory_gb=5, hours=0.5,
         measured="measured 2026-12-07 (IDTrack 0.2.0, Ensembl 116), the rule's instance and the case: 11:11 minutes, "
                  "3.57 GiB at most, the rule's instance's files in the store and the case's fetched (its two samples' "
                  "matrices and barcodes, 19.1 MB in four requests, 8 seconds); a real fetch of the rule's instance "
                  "adds its two samples' matrices and barcodes, 469.9 MB in four requests, 56 seconds in all (the "
                  "store's index, 2026-12-02): 12:07 minutes, plus a half"),
    Step("arrayexpress_fetch", ".arrayexpress", "the second frame: ArrayExpress's single-cell studies",
         args=("fetch",), writes=("records/arrayexpress/studies.jsonl", "records/arrayexpress/fetches.jsonl"),
         fetches=True, memory_gb=2.5, hours=4,
         measured="1,291 studies, 4,372 requests in 3:47 hours; a run of 5 s ended under a limit of 2 GB, measured "
                  "2026-12-05"),
    Step("arrayexpress_read", ".arrayexpress", "the second frame's lists and statements read",
         args=("read",), force="--force",
         writes=("records/arrayexpress/readings.jsonl", "records/arrayexpress/stated.jsonl"),
         after=("arrayexpress_fetch",), memory_gb=1.5, hours=0.5,
         measured="measured 2026-12-05: 6:03 minutes, 0.50 GiB at most; exact peak 1.15 GB, the largest resident set "
                  "of one process, in a run of 4:58 minutes, measured 2026-12-07"),
    Step("arrayexpress_overlap", ".overlap", "the second frame's lists dated by overlap",
         args=("--frame", "arrayexpress"), force="--force", writes=("records/arrayexpress/overlap.jsonl",),
         after=("arrayexpress_read",), memory_gb=1, hours=0.5,
         measured="measured 2026-12-05 (Ensembl 116): 1:27 minutes, 0.17 GiB at most"),
    Step("bulk_frame", ".bulk", "the bulk stratum's frame and its seeded sample of 2,000 (NCBI's hours)",
         args=("frame", "--ncbi-hours"), writes=("records/bulk/universe_2026-12-01.jsonl",), fetches=True,
         from_store=True,
         memory_gb=2.5, hours=12, measured="88,671 series counted; minutes, once NCBI's hours began; a run of 6 s "
                                         "ended under a limit of 2 GB, measured 2026-12-05"),
    Step("bulk_fetch", ".bulk", "per sampled series its listing, SOFT head and one count table",
         args=("fetch", "--n", "2000"), writes=("records/bulk/series.jsonl", "records/bulk/fetches.jsonl"),
         after=("bulk_frame",), fetches=True, from_store=True,
         memory_gb=5, hours=12, measured="the pilot of 50: 2.9 requests and 2.1 MB a series; 2,000 in about 2 hours; "
                                         "a run of 40 s ended under a limit of 4 GB, measured 2026-12-05"),
    Step("bulk_read", ".bulk", "the count tables' first columns and the statements read",
         args=("read",), force="--force", writes=("records/bulk/readings.jsonl", "records/bulk/stated.jsonl"),
         after=("bulk_fetch",), memory_gb=3.5, hours=1.4,
         measured="measured 2026-12-05: 29:51 minutes, 2.08 GiB at most; exact peak 2.57 GB, the largest resident "
                  "set of one process, in a run of 30:17 minutes, measured 2026-12-07; the longest complete run "
                  "30:13 minutes, measured 2026-12-07; the longest complete run 33:11 minutes, measured 2026-12-08"),
    Step("bulk_overlap", ".overlap", "the bulk stratum's lists dated by overlap",
         args=("--frame", "bulk"), force="--force", writes=("records/bulk/overlap.jsonl",), after=("bulk_read",),
         memory_gb=1,
         hours=0.5,
         measured="measured 2026-12-05 (Ensembl 116): 7:31 minutes, 0.45 GiB at most"),
]

PUBLISH = ["records/summary.json", "records/summary_dating.json", "records/census/analysis_idtrack-{label}.json",
           "records/census/dating_idtrack-{label}.json", "records/census/figure1_series.tsv"] + [
    f"records/series_datings_{o}.jsonl" for o in DATED] + [
    # the instance the rule chose, and the opening's table of it and of the case the paper opens on, one file per
    # series (`instance.py`): cases of the open half, IDTrack's reading on the rows of the open half alone
    "records/census/instance.json", "records/census/instance_GSE*.json"]

# The published files that measure the data over both halves with the package as the instrument (docs/fold.md, "Which
# half each stated number reads", point 4): the pilot's datings by their newest release, their agreement within a
# series, their ages and the releases by year of deposit; the census's releases in use, ages and mixtures by IDTrack's
# dating; the first figure's table. IDTrack's band or release of a series held out lies in the sealed twin alone
# (`halves.listed`; the first figure's table keeps the series' row with IDTrack's release left empty). The pilot's
# costs (`records/measures.json`) are published in no file.
INSTRUMENT = ("records/summary_dating.json", "records/census/dating_idtrack-{label}.json",
              "records/census/figure1_series.tsv")

# The census's analysis also writes records that no table publishes and that hold no answer of IDTrack on a unit held
# out: `guessers_compared.jsonl` (each whole list's answers by every route; IDTrack's only on a list of the open half
# of an organism developed on, its answer on any other list in the sealed twin), `pairs_compared.jsonl` (the joins of
# two lists without a tool), the samples for a reading by a person (`reading_300_*.tsv`) and the two-column truth of
# the dated lists (`pairs_<organism>.parquet`).

# IDTrack's outcomes on the sealed half of the fold, written by the steps and read by no published table until the
# fold is opened (`idtrack-repro experiments publish --sealed`; docs/reproduce.md, "The sealed half").
SEALED = {
    "records/datings_{organism}.jsonl": "IDTrack's dating of every pilot list of the organism, of both halves",
    **{f"records/series_datings_{o}_sealed.jsonl": "IDTrack's dating of each pilot list of a series held out"
       for o in DATED},
    "records/summary_sealed.json": "IDTrack's dating against the stated releases on the sealed half and on both",
    "records/census/analysis_idtrack-{label}_sealed.json": "IDTrack's dating judged on the sealed half and on both: "
    "its validation against the stated releases, the guessers compared, the cost of a band, the reading by the "
    "year of deposit and the checks before deposit",
    "records/census/figure1_series_sealed.tsv": "the first figure's rows of the series held out, with IDTrack's "
    "release beside the dating by overlap",
    "records/census/guessers_compared_sealed.jsonl": "each whole list of a series held out, with IDTrack's dating "
    "beside the guessers' answers and the stated releases",
}

# The sealed files that are records, line by line (one row per unit, line, gene, cell or question): the opening
# keeps each in the data root and records it by its size and SHA-256; every other sealed file is a table that the
# opening publishes into the repository (docs/reproduce.md, "The sealed half").
SEALED_RECORDS = ("records/datings_{organism}.jsonl", "records/census/guessers_compared_sealed.jsonl")

ENVIRONMENTS = {"survey_guessers": "environments/survey_guessers.yml"}

HELPERS = {"cbgenes": "run by the step census_guessers (guessers.py), once per list it gives the cell browser",
           "opening_tests": "an analysis made after the opening, run by hand (docs/experiments/survey.md, \"The "
                            "opening example under the toolkits' default tests\")",
           "statements_read": "an analysis made after the opening, run by hand (docs/experiments/survey.md, "
                              "\"Contradicted statements read by hand\")",
           "unstated_read": "an analysis made after the opening, run by hand (docs/experiments/survey.md, "
                            "\"Entries without a release read by hand\")",
           "opening_toolkits": "an analysis made after the opening, run by hand (docs/experiments/survey.md, \"The "
                               "opening example through the toolkits as shipped\")"}

# The store of record (raw/: 48.1 GB by its index) and the records (21 GB by `du`: contents, datings, conversions,
# range lists), as measured after the census.
DISK_GB = 70.0

SOURCES = [
    ("_eutils/*", "NCBI's query service (E-utilities)", "stored", "the answer of a day: GEO grows"),
    ("_biostudies/*", "BioStudies' search and study records", "stored", "the archive grows"),
    ("E-*", "ArrayExpress files in BioStudies", "stored", "a study's files can be added or replaced"),
    ("*/_listing_*", "NCBI's file server: a folder's listing", "stored", "a folder's files can be added"),
    ("*.failed-*", "a failed or refused response, kept", "stored", "an error of a day"),
    ("*.partial-*", "a response that came short, kept", "stored", "an error of a day"),
    ("*/filelist.txt", "NCBI's file server: a RAW.tar's member list", "exact", "a series' archive is fixed"),
    ("*/*_family.soft.gz.range-*", "NCBI's file server: the head of a SOFT file", "stored",
     "a series' SOFT file is rewritten when its records change"),
    ("G*", "NCBI's file server: a series' or a sample's file", "exact", "a deposited file under its own name"),
    ("_tools/*", "the files a published guesser downloads for itself (UCSC Cell Browser's signatures)", "stored",
     "the tool's server keeps its current files"),
    ("_fetched_by_hand/*", "pages and a package fetched once by hand, with their own record (SOURCES.tsv): Ensembl's "
     "stable-id prefixes, GENCODE's release pages, the guesser genevintage's source", "stored",
     "pages of a day, and a package whose address moves to the archive at its next version"),
]
