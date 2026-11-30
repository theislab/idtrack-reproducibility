"""The steps of the survey's pilot, its headline tables and its sources (docs/reproduce.md; the spine,
`experiments/spine.py`). Cores, memory and time limits: the measured peak plus a quarter, and twice the measured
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
         measured="15:09 minutes, 49 MB at most (one job; a first attempt at 2 GB ran out of memory reading a "
                  "listing: 0.5 GB)"),
    Step("ranges", ".pilot", "the trials of reading by byte ranges",
         args=("ranges", "--day", DAY), writes=("records/range_trials.jsonl",), after=("fetch",), fetches=True,
         memory_gb=2, hours=1, measured="not measured apart"),
    Step("read", ".pilot", "every fetched list read by the reader",
         args=("read", "--day", DAY), writes=("records/readings.jsonl", "records/lists.jsonl"), after=("fetch",),
         memory_gb=2, hours=0.5, measured="not measured apart"),
    Step("stated", ".pilot", "each series' statement of its release, from its SOFT file",
         args=("stated", "--day", DAY), writes=("records/stated.jsonl",), after=("fetch",),
         memory_gb=2, hours=0.5, measured="not measured apart"),
    Step("dating", ".dating", "each list dated by IDTrack's source inference",
         args=("--readings", "{root}/records/readings.jsonl", "--out", "{root}/records/datings_{organism}.jsonl",
               "--graph", "{organism}={graph}", "--organisms", "{organism}"), organisms=DATED,
         writes=("records/datings_{organism}.jsonl",), after=("read",), package=True, env="idtrack",
         memory_gb=4, hours=0.5, measured="human 2:03 minutes, 2.7 GB at most; mouse 2:02, 1.9 GB (jobs)"),
    Step("summary", ".summary", "the pilot's tables from its records",
         args=("--day", DAY, "--release-dates", "{idtrack_package}/default_config/ensembl_release_dates.json"),
         writes=("records/summary.json",), after=("dating", "stated", "ranges"), package=True, env="idtrack",
         memory_gb=2, hours=0.5, measured="not measured apart; seconds"),
]

PUBLISH = ["records/summary.json"]

ENVIRONMENTS = {}

# The store of record (raw/ 1.9 GB) and the records, as measured.
DISK_GB = 2.0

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
]
