"""The steps of the practice experiment, its headline tables and its sources (docs/experiments/practice.md, "Reproduce";
the spine, `experiments/spine.py`). Cores, memory and time limits: by the rule of docs/reproduce.md ("The steps"), at
least the measured peak plus a quarter and 2.5 times the longest complete run, at least half an hour (`measured` names
the run and its date). The fetching steps write one store and its indices, so they run one after another. Every step but
`dating`, `join` and `report` is independent of IDTrack.

Two tables of this package are read by hand from the stored full texts and are inputs, not outputs: `reader_r1.jsonl`
(the first reading of the frame's second version, coded with `codebook.md`) and `reader_r1_frame_v1.jsonl` (the
articles read under the frame's first version). No module makes them; `fulltext fetch --from-readings`, `inputs` and
`summary` read them."""
from idtrack_reproducibility.experiments.spine import Step
from idtrack_reproducibility.target import TARGET

DAY = "2026-11-30"  # the day of the frame's snapshot that the pilot read (`frame --day`)
DATED = ("homo_sapiens", "mus_musculus")  # the organisms whose input lists are dated
_PILOT = "the pilot's run (login node, 2026-11-30)"
_SECOND = "the second reading's comparison (login node, 2026-12-01)"

STEPS = [
    Step("frame_v1_count", ".frame", "the frame's first version: its size per year (Europe PMC's search)",
         args=("count", "--day", DAY, "--version", "1"), writes=(f"records/frame_{DAY}_counts.json",), fetches=True,
         from_store=True,
         memory_gb=1.5, hours=0.5, measured=f"{_PILOT}: 9 searches, about a minute"
                                          "; a run of 2 s ended under a limit of 1 GB, measured 2026-12-05"),
    Step("frame_v1", ".frame", "the frame's first version: its articles and the seeded order of reading",
         args=("enumerate", "--day", DAY, "--version", "1"),
         writes=(f"records/frame_{DAY}.jsonl", f"records/order_{DAY}.json"), after=("frame_v1_count",),
         fetches=True,
         from_store=True, memory_gb=1.5, hours=1, measured=f"{_PILOT}: 26 pages of 1,000 articles, 16 minutes"
                                                         "; a run of 2 s ended under a limit of 1 GB, measured "
                                                         "2026-12-05"),
    Step("frame_count", ".frame", "the frame (second version): its size per year",
         args=("count", "--day", DAY, "--version", "2"), writes=(f"records/frame_v2_{DAY}_counts.json",),
         after=("frame_v1",), fetches=True,
         from_store=True, memory_gb=1.5, hours=0.5, measured=f"{_PILOT}: 9 searches, 3 minutes"
                                                           "; a run of 1 s ended under a limit of 1 GB, measured "
                                                           "2026-12-05"),
    Step("frame", ".frame", "the frame (second version): its articles and the seeded order of reading",
         args=("enumerate", "--day", DAY, "--version", "2"),
         writes=(f"records/frame_v2_{DAY}.jsonl", f"records/order_v2_{DAY}.json"), after=("frame_count",),
         fetches=True, from_store=True, memory_gb=1.5, hours=0.5, measured=f"{_PILOT}: 11 pages, about 8 minutes"
                                                                         "; a run of 1 s ended under a limit of 1 "
                                                                         "GB, measured 2026-12-05"),
    Step("fulltext_fetch", ".fulltext", "the full text (JATS XML) of every article the readings name",
         args=("fetch", "--from-readings"), writes=("raw/epmc/fulltext/*.xml",), after=("frame",), fetches=True,
         memory_gb=1.5, hours=4,
         measured=f"{_PILOT}: 185 articles fetched (150 named by the readings) at 15 to 60 s each (Europe PMC's "
                  "answer time); some stalled and were asked again, 2 never answered"
                  "; a run of 1 s ended under a limit of 1 GB, measured 2026-12-05"),
    Step("packets", ".fulltext", "each stored text cut into its sections: the reading packets",
         args=("packets", "--day", DAY, "--version", "2"), writes=("records/packets/*.md", "records/packets.jsonl"),
         after=("fulltext_fetch",), memory_gb=1.5, hours=0.5, measured=f"{_PILOT}: 22 s, 0.03 GB"
                                                                     "; a run of 28 s ended under a limit of 1 GB, "
                                                                     "measured 2026-12-07"),
    Step("inputs_fetch", ".inputs", "the GEO series the eligible articles joined: holdings and one gene list each",
         args=("fetch",), writes=("records/inputs.jsonl", "records/bundle_members/*.bin", "raw/geo/*"),
         after=("fulltext_fetch",), fetches=True, from_store=True,
         memory_gb=1.5, hours=2, measured=f"{_PILOT}: 89 series, 450 MB, about 40 minutes at NCBI's rate"
                                        "; a run of 11 s ended under a limit of 1 GB, measured 2026-12-05"),
    Step("inputs_read", ".inputs", "each input list read as (gene id, symbol) rows",
         args=("read",), writes=("records/input_pairs.jsonl", "records/input_readings.jsonl"),
         after=("inputs_fetch",), memory_gb=9, hours=0.5,
         measured=f"{_PILOT}: 74 lists, 366 s, 5.34 GB at most; the rehearsal at the target release "
                  "(2026-12-05), two runs: 6:20 minutes, 5.56 GB at most"
                  "; a run of 6:59 minutes ended under a limit of 7 GB, measured 2026-12-07"),
    Step("dating", "idtrack_reproducibility.experiments.survey.dating", "each input list dated by IDTrack",
         args=("--readings", "{root}/records/input_readings.jsonl",
               "--out", "{root}/records/{label}/input_datings_{organism}.jsonl", "--graph", "{organism}={graph}",
               "--organisms", "{organism}"), organisms=DATED, force="--force",
         writes=("records/{label}/input_datings_{organism}.jsonl",), after=("inputs_read",), package=True,
         env="idtrack", memory_gb=4, hours=0.5,
         measured=f"{_PILOT}: human 52 lists, mouse 11, under 20 minutes together; 2.9 GB at most in the survey's "
                  "runs of the same module"),
    Step("join", ".inputs", "each article's lists joined by symbol and by gene id, losses and swaps by Ensembl's tables",
         args=("join", "--label", "{label}", "--last-release", str(TARGET),
               "--datings", "{root}/records/{label}/input_datings_homo_sapiens.jsonl",
               "--datings", "{root}/records/{label}/input_datings_mus_musculus.jsonl"),
         writes=("records/{label}/joins.jsonl",), after=("dating",), package=True, memory_gb=7, hours=0.5,
         reads=("truth/homo_sapiens/gtf", "truth/mus_musculus/gtf", "truth/homo_sapiens/SOURCES.tsv",
                "truth/mus_musculus/SOURCES.tsv"),
         measured=f"{_PILOT}: 57 s, 5.58 GB at most"),
    Step("summary", ".summary", "the reading's tables: eligibility, every item's codes with intervals, examples",
         args=("--day", DAY, "--version", "2"), writes=("records/summary_r1.json", "records/coded_r1.tsv"),
         after=("frame", "frame_v1"), memory_gb=1.5, hours=0.5, measured=f"{_PILOT}: 2 s, 0.02 GB"
                                                                       "; a run of 2 s ended under a limit of 1 GB, "
                                                                       "measured 2026-12-07"),
    Step("agreement", ".agreement",
         "the two readings compared item by item, the third reading, the headline three ways",
         args=("--day", DAY, "--version", "2"),
         writes=("records/agreement.json", "records/agreement_disagreements.tsv"),
         after=("frame",), memory_gb=1.5, hours=0.5, measured=f"{_SECOND}: 1.4 s, 0.02 GB"
                                                            "; a run of 3 s ended under a limit of 1 GB, measured "
                                                            "2026-12-07"),
    Step("frame_sharper", ".sharper", "a sharper frame tried on the articles read: what it keeps, drops and would cost",
         writes=("records/frame_sharper.json",), after=("agreement", "fulltext_fetch"), memory_gb=1.5, hours=0.5,
         measured=f"{_SECOND}: 2 s, 0.03 GB"
                  "; a run of 12 s ended under a limit of 1 GB, measured 2026-12-07"),
    Step("report", ".report", "the headline tables and each joined article's losses and swaps",
         args=("--label", "{label}"), writes=("records/{label}/headline.tsv", "records/{label}/headline_dated.tsv",
                                              "records/{label}/joins_summary.json"),
         after=("summary", "join"), package=True, memory_gb=1, hours=0.5,
         measured=f"{_PILOT}: under a second, 0.02 GB"),
]

# Tables of this package read by hand from stored texts: inputs of the steps, made by no step.
INPUTS = {
    "reader_r1.jsonl": "the first reading of the frame's second version (codebook.md); read by `fulltext fetch "
                       "--from-readings`, `inputs` and `summary`",
    "reader_r1_frame_v1.jsonl": "the articles read under the frame's first version; read by `fulltext fetch "
                                "--from-readings` and `summary`",
    "reader_r2.jsonl": "the second reading of the same articles, blind to the first; read by `agreement` and `sharper`",
    "third_reading.jsonl": "the third reading of every disagreement of the two readings; read by `agreement` and "
                           "`sharper`",
}

ENVIRONMENTS = {}

HELPERS = {
    "codes": "the check of a reading against the codebook "
                                                          "(`codes check <reading.jsonl>`), run by a reader",
}

# The store of record (raw/ 0.52 GB of GEO files, full texts and searches) and the records (0.89 GB), as measured at
# the target release (2026-12-05).
DISK_GB = 1.45

PUBLISH = ("records/{label}/headline.tsv", "records/{label}/headline_dated.tsv", "records/summary_r1.json",
           "records/coded_r1.tsv", "records/agreement.json", "records/frame_sharper.json")

# The published files that measure the articles over both halves with IDTrack's dating of their inputs as the
# instrument (docs/fold.md, "The exercises of the sealed code"; the experiment has no sealed file).
INSTRUMENT = ("records/{label}/headline_dated.tsv",)

SOURCES = [
    ("epmc/search/*", "Europe PMC's search service (counts and cursor pages)", "stored",
     "a search of a growing literature: the same query returns more articles later"),
    ("epmc/fulltext/*", "Europe PMC's full-text service", "stored", "a publisher may correct an article"),
    ("docs/*", "Europe PMC's documentation pages and field list", "stored", "a page changes"),
    ("code/api.github.com/*", "GitHub's API: a repository's tree", "stored", "a branch moves"),
    ("code/*", "a linked code repository's files (raw.githubusercontent.com)", "stored", "a branch moves"),
    ("*.failed-*", "a failed or refused response, kept", "stored", "an error of a day"),
    ("*.partial-*", "a response that came short, kept", "stored", "an error of a day"),
    ("geo/*/_listing_*", "NCBI's file server: a folder's listing", "stored", "a folder's files can be added"),
    ("geo/*/filelist.txt", "NCBI's file server: a RAW.tar's member list", "exact", "a series' archive is fixed"),
    ("geo/*", "NCBI's file server: a series' or a sample's file or its byte ranges", "exact",
     "a deposited file under its own name"),
]
