"""The steps of the survey (its pilot, then its census, the second frame and the bulk stratum), its headline tables and
its sources (docs/reproduce.md; the spine, `experiments/spine.py`). Cores, memory and time limits: the measured peak plus a quarter, and twice the measured
time, at least half an hour (`measured` names the run)."""
from idtrack_reproducibility.experiments.spine import Step

DAY = "2026-11-30"  # the day of the universe's snapshot that the pilot read (`pilot --day`)
DATED = ("homo_sapiens", "mus_musculus", "sus_scrofa", "macaca_mulatta")  # the organisms whose lists were dated

STEPS = [
    Step("universe", ".pilot", "the universe of the day: GEO's single-cell series by NCBI's query service",
         args=("universe", "--day", DAY), writes=(f"records/universe_{DAY}.jsonl",), fetches=True,
         memory_gb=1, hours=0.5, measured="the store's index: 212 requests, 271 MB in 7.4 minutes"),
    Step("sample", ".pilot", "the seeded stratified sample of 288 series",
         args=("sample", "--day", DAY), writes=("records/pilot_sample.jsonl",), after=("universe",),
         memory_gb=2, hours=0.5, measured="not measured apart; seconds"),
    Step("fetch", ".pilot", "per series its listing, SOFT file and up to three gene lists",
         args=("fetch", "--day", DAY), writes=("records/pilot_series.jsonl", "records/pilot_fetches.jsonl"),
         after=("sample",), fetches=True, memory_gb=1, hours=1,
         measured="15:09 minutes, 49 MB at most (one run, 2026-11-30; a first attempt at 2 GB ran out of memory "
                  "reading a listing: 0.5 GB)"),
    Step("ranges", ".pilot", "the trials of reading by byte ranges",
         args=("ranges", "--day", DAY), writes=("records/range_trials.jsonl",), after=("fetch",), fetches=True,
         memory_gb=2, hours=1, measured="not measured apart"),
    Step("read", ".pilot", "every fetched list read by the reader",
         args=("read", "--day", DAY), writes=("records/readings.jsonl", "records/lists.jsonl"), after=("fetch",),
         memory_gb=2, hours=0.5, measured="not measured apart"),
    Step("stated", ".pilot", "each series' statement of its release, from its SOFT file",
         args=("stated", "--day", DAY), writes=("records/stated.jsonl",), after=("fetch",),
         memory_gb=2, hours=0.5, measured="not measured apart"),
    Step("dating", ".dating", "each list dated by IDTrack",
         args=("--readings", "{root}/records/readings.jsonl", "--out", "{root}/records/datings_{organism}.jsonl",
               "--graph", "{organism}={graph}", "--organisms", "{organism}"), organisms=DATED, force="--force",
         writes=("records/datings_{organism}.jsonl",), after=("read",), package=True, env="idtrack",
         memory_gb=4.5, hours=0.5,
         measured="the rehearsal at the target release with IDTrack 0.2.0 (2026-12-05): human 2:16 minutes, 3.41 GB at most; mouse 2:14, 2.36 GB"),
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
         after=("universe",), fetches=True, memory_gb=5, hours=24,
         measured="35,430 series in about 2.5 days at one request a second (2026-11-30 to 2026-12-02: three "
                  "runs of one stream, then three streams at 0.6 a second for 14 hours); 1.5 GB sampled, a burst "
                  "to 3 GB on one HDF5 file before the read was bounded; the step resumes and ends with an error "
                  "while series.jsonl lacks a series of the universe, so it is submitted again until the census is "
                  "whole"),
    Step("census_read", ".census", "every fetched list read; each distinct content stored once",
         args=("read", "--day", DAY), force="--force",
         writes=("records/census/readings.jsonl", "records/census/lists.jsonl"), after=("census_fetch",),
         memory_gb=8, hours=11.3, measured="the rehearsal at the target release with IDTrack 0.2.0 (2026-12-05): 5:37:58 hours, 3.50 GB at most"),
    Step("census_stated", ".census", "every census series' statement and dates",
         args=("stated", "--day", DAY), force="--force", writes=("records/census/stated.jsonl",),
         after=("census_fetch",), memory_gb=4, hours=4, measured="within the run above"),
    Step("census_fields", ".census", "the release fields of the HDF5 files read by ranges",
         args=("fields", "--day", DAY), force="--force", writes=("records/census/file_fields.jsonl",),
         after=("census_fetch",), memory_gb=4, hours=4, measured="within the run above"),
    Step("census_labels", ".census", "which series hold a matrix with their authors' cell labels",
         args=("labels", "--day", DAY), force="--force", writes=("records/census/labels.jsonl",),
         after=("census_fetch",), memory_gb=4, hours=4, measured="within the run above"),
    Step("census_overlap", ".overlap", "each distinct list dated by overlap with every release's gene table",
         args=("--frame", "census"), force="--force", writes=("records/census/overlap.jsonl",), after=("census_read",),
         reads=("truth/homo_sapiens/gtf", "truth/mus_musculus/gtf"), memory_gb=8, hours=4,
         measured="within the run above"),
    Step("census_dating", ".dating", "each census list dated by IDTrack",
         args=("--readings", "{root}/records/census/readings.jsonl",
               "--out", "{root}/records/census/datings/idtrack-{label}/{organism}_0of1.jsonl",
               "--graph", "{organism}={graph}", "--organisms", "{organism}", "--shard", "0/1"), force="--force",
         organisms=FIVE, writes=("records/census/datings/idtrack-{label}/{organism}_0of1.jsonl",),
         after=("census_read",), package=True, env="idtrack", memory_gb=6, hours=24,
         measured="the rehearsal at the target release with IDTrack 0.2.0 (2026-12-06): human 4:40:34 hours, 4.78 GB at most; mouse 4:26:58, 2.49 GB; pig 7:24 "
                  "minutes, rhesus 7:25, crab-eating macaque 1:56, under 1 GB each; the step dates an organism in "
                  "one run, whose file is the one the analysis reads"),
    Step("census_guessers", ".guessers", "the two published release guessers on every census list",
         args=("run",), writes=("records/census/guessers.jsonl",), after=("census_read",), fetches=True,
         env="survey_guessers", memory_gb=8, hours=24,
         measured="four shards (one run each), under two hours; cbGenes bounded to 3 GB a list (2026-12-02)"),
    Step("census_conversions_plan", ".conversions", "the strings of the whole lists and the releases to read them at",
         args=("plan", "--label", "idtrack-{label}"),
         writes=("records/census/conversions/idtrack-{label}/*/plan.json",
                 "records/census/conversions/idtrack-{label}/*/strings.json.gz"),
         after=("census_dating", "census_overlap"), package=True, env="idtrack", memory_gb=15, hours=2,
         measured="the rehearsal at the target release with IDTrack 0.2.0 (2026-12-06): 4:22 minutes, 11.75 GB at most (a run at 8 GB was ended for its memory)"),
    Step("census_conversions", ".conversions", "each string converted from each planned release to the target release",
         args=("run", "--label", "idtrack-{label}", "--organism", "{organism}", "--graph", "{graph}"),
         organisms=WHOLE, writes=("records/census/conversions/idtrack-{label}/{organism}/none.json.gz",
                                  "records/census/conversions/idtrack-{label}/{organism}/[0-9]*.json.gz"),
         after=("census_conversions_plan",), package=True, env="idtrack", memory_gb=2.5, hours=19.6,
         measured=CONVERSIONS_MEASURED + "; one unit an organism where its releases times its measured release come to "
                  "at most 12 hours: rhesus 70 x 321 s = 6.2 hours, 9.8 hours with the later releases' cost on the "
                  "package before its repair (1,488 s over 950 s a release), pig 49 x 241 s = 3.3 hours, crab-eating "
                  "macaque 27 x 97 s = 0.7 hours; 1.75 GiB at most (pig)"),
] + [
    Step(f"census_conversions_{i}of{SHARDS}", ".conversions",
         f"each string converted to the target release from the planned releases ending in {i} or {i + SHARDS}"
         + (" and without a release" if i == 0 else ""),
         args=("run", "--label", "idtrack-{label}", "--organism", "{organism}", "--graph", "{graph}",
               "--shard", f"{i}/{SHARDS}"),
         organisms=SHARDED, writes=(("records/census/conversions/idtrack-{label}/{organism}/none.json.gz",) if i == 0
                                    else ()) + (f"records/census/conversions/idtrack-{{label}}/{{organism}}/"
                                                f"[0-9]*[{i}{i + SHARDS}].json.gz",),
         after=("census_conversions_plan",), package=True, env="idtrack", memory_gb=5.5, hours=11,
         measured=CONVERSIONS_MEASURED + f"; {SHARDS} units an organism where its releases times its measured release "
                  "pass 12 hours (human 47 x 1,246 s = 16.3 hours, mouse 70 x 1,068 s = 20.8 hours): the largest "
                  "shard holds 10 of human's releases (3.5 hours) and 15 of mouse's (4.5 hours, 5.5 hours with the "
                  "later releases' cost on the package before its repair, 1,611 s over 1,303 s a release); 4.06 GiB "
                  "at most (human)")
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
         args=("choose",), writes=("records/census/instance.json",), after=("census_overlap",), memory_gb=4, hours=1,
         measured="minutes"),
    Step("instance_opening", ".instance", "the instance's two samples fetched and joined by name and by id",
         args=("opening", "--graph", "{graph:homo_sapiens}"),
         writes=("records/census/instance_*.json",),
         after=("instance_choose",), fetches=True, package=True, env="idtrack", memory_gb=12, hours=4,
         measured="GSE243981: two matrices (446 MB) and the table in under an hour"),
    Step("arrayexpress_fetch", ".arrayexpress", "the second frame: ArrayExpress's single-cell studies",
         args=("fetch",), writes=("records/arrayexpress/studies.jsonl",), fetches=True, memory_gb=2, hours=4,
         measured="1,291 studies, 4,372 requests in 3:47 hours"),
    Step("arrayexpress_read", ".arrayexpress", "the second frame's lists and statements read",
         args=("read",), force="--force",
         writes=("records/arrayexpress/readings.jsonl", "records/arrayexpress/stated.jsonl"),
         after=("arrayexpress_fetch",), memory_gb=2, hours=1, measured="within the fetch's run (2026-11-30)"),
    Step("arrayexpress_overlap", ".overlap", "the second frame's lists dated by overlap",
         args=("--frame", "arrayexpress"), force="--force", writes=("records/arrayexpress/overlap.jsonl",),
         after=("arrayexpress_read",), memory_gb=8, hours=2, measured="minutes"),
    Step("bulk_frame", ".bulk", "the bulk stratum's frame and its seeded sample of 2,000 (NCBI's hours)",
         args=("frame", "--ncbi-hours"), writes=("records/bulk/universe_2026-12-01.jsonl",), fetches=True,
         memory_gb=2, hours=12, measured="88,671 series counted; minutes, once NCBI's hours began"),
    Step("bulk_fetch", ".bulk", "per sampled series its listing, SOFT head and one count table",
         args=("fetch", "--n", "2000"), writes=("records/bulk/series.jsonl",), after=("bulk_frame",), fetches=True,
         memory_gb=4, hours=12, measured="the pilot of 50: 2.9 requests and 2.1 MB a series; 2,000 in about 2 hours"),
    Step("bulk_read", ".bulk", "the count tables' first columns and the statements read",
         args=("read",), force="--force", writes=("records/bulk/readings.jsonl", "records/bulk/stated.jsonl"),
         after=("bulk_fetch",), memory_gb=4, hours=2, measured="minutes"),
    Step("bulk_overlap", ".overlap", "the bulk stratum's lists dated by overlap",
         args=("--frame", "bulk"), force="--force", writes=("records/bulk/overlap.jsonl",), after=("bulk_read",),
         memory_gb=8,
         hours=2, measured="minutes"),
]

PUBLISH = ["records/summary.json", "records/summary_dating.json", "records/census/analysis_idtrack-{label}.json",
           "records/census/dating_idtrack-{label}.json", "records/census/figure1_series.tsv"] + [
    f"records/series_datings_{o}.jsonl" for o in DATED]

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

ENVIRONMENTS = {"survey_guessers": "environments/survey_guessers.yml"}

HELPERS = {"cbgenes": "run by the step census_guessers (guessers.py), once per list it gives the cell browser"}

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
