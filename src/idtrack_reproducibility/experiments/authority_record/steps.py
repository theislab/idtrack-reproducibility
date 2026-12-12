"""The steps of the committees' records experiment, its headline tables and its sources (docs/reproduce.md; the spine,
`experiments/spine.py`). Cores, memory and time limits: by the rule of docs/reproduce.md ("The steps"), at least the
measured peak plus a quarter and 2.5 times the longest complete run, at least half an hour (`measured` names the run and
its date)."""
from idtrack_reproducibility.experiments.spine import Step
from idtrack_reproducibility.target import TARGET

ORGANISMS = ("homo_sapiens", "mus_musculus")
_ALL = "the pilot: every step under 3 minutes and 7 GB (docs/experiments/authority_record.md, \"The pilot\")"

STEPS = [
    Step("fetch", ".fetch", "the bucket's listing, HGNC's archived sets and withdrawn lists, VGNC's pig set, MGI's index",
         args=("listing", "hgnc", "vgnc", "mgi"), writes=("raw/SOURCES.tsv", "raw/hgnc/index.jsonl"),
         fetches=True, memory_gb=1.5, hours=0.5, measured="2:49 minutes, 39 MB at most (one run, 2026-11-30); a run of "
                                                        "3 s ended under a limit of 1 GB, measured 2026-12-05"),
    Step("fetch_bioc", ".fetch", "NCBI Gene's table as packaged by Bioconductor, every release from 2.1 to 3.22",
         args=("bioc",), writes=("raw/bioc/index.jsonl",), after=("fetch",),
         fetches=True, memory_gb=1.5, hours=0.5, measured="3:54 minutes, 43 MB at most, 4.5 GB fetched (one run, "
                                                        "2026-11-30); a run of 5 s ended under a limit of 1 GB, "
                                                        "measured 2026-12-05"),
    Step("fetch_zfin", ".fetch", "the zebrafish committee's current files: its records with their Ensembl genes, its merges",
         args=("zfin",), writes=("raw/zfin/index.jsonl",), after=("fetch_bioc",), fetches=True, memory_gb=1.5,
         hours=0.5,
         measured="seconds, two files of 1.6 MB (by hand, 2026-12-01); a run of 1 s ended under a limit of 1 GB, "
                  "measured 2026-12-05"),
    Step("held_out", ".held_out", "truth (c) for zebrafish, held out: reading a from Ensembl's stored tables up to the target",
         args=("--organism", "danio_rerio", "--graph", "{graph:danio_rerio}", "--committee", "ZFIN_ID",
               "--snapshot", str(TARGET), "--tables", "{tables_source}"),
         writes=("tables/ensembl_ids_danio_rerio.tsv.gz",), after=("fetch_zfin",), package=True,
         memory_gb=1, hours=0.5, measured="1:24 minutes, 0.43 GB at most (measured 2026-12-01)"),
    Step("symbols", ".symbols", "truth (a): a symbol at a date by HGNC's archive; MGI's undated record",
         writes=("tables/symbol_periods_homo_sapiens.tsv.gz", "tables/symbol_events_homo_sapiens.tsv.gz",
                 "tables/reassigned_homo_sapiens.tsv", "tables/symbol_periods_mus_musculus.tsv.gz",
                 "tables/inputs_symbols.tsv"),
         after=("fetch",), memory_gb=5, hours=0.5, reads=("truth/homo_sapiens/hgnc", "truth/mus_musculus/mgi"),
         measured="1:45 minutes, 2.6 GB at most (the rehearsal's runs, 2026-11-30); a run of 1:51 minutes ended "
                  "under a limit of 4 GB, measured 2026-12-07"),
    Step("dated", ".dated", "reading d: the Ensembl gene ids that HGNC's dated files link to a record",
         args=("--organism", "{organism}"), organisms=ORGANISMS, writes=("tables/dated_links_{organism}.tsv.gz",),
         after=("fetch",), memory_gb=12, hours=0.5, measured=_ALL
                                                            + "; a run of 58 s ended under a limit of 9 GB, measured "
                                                              "2026-12-07"),
    Step("bioc", ".bioc", "truth (a) for NCBI's era: a symbol's runs in the packaged tables",
         args=("--organism", "{organism}"), organisms=ORGANISMS,
         writes=("tables/ncbi_symbols_{organism}.tsv.gz", "tables/ncbi_packages_{organism}.tsv"),
         after=("fetch_bioc",), memory_gb=1.5, hours=0.5,
         measured="1:51 minutes, 0.34 GB at most (human); a run of 2:05 minutes ended under a limit of 1 GB, "
                  "measured 2026-12-07"),
    Step("ncbi", ".ncbi", "truth (b): an NCBI gene id's fate",
         args=("--organism", "{organism}"), organisms=ORGANISMS,
         writes=("tables/ncbi_fate_{organism}.tsv.gz", "tables/inputs_ncbi_{organism}.tsv"),
         after=("bioc",), memory_gb=12, hours=0.5, reads=("truth/{organism}/ncbi",), measured=_ALL
                                                                                             + "; a run of 9 s ended "
                                                                                               "under a limit of 9 "
                                                                                               "GB, measured "
                                                                                               "2026-12-07"),
    Step("ensembl_ids", ".ensembl_ids", "truth (c): the Ensembl gene ids that carried a committee's name",
         args=("--organism", "{organism}"), organisms=ORGANISMS,
         writes=("tables/ensembl_ids_{organism}.tsv.gz", "tables/inputs_ensembl_ids_{organism}.tsv"),
         after=("dated",), memory_gb=13, hours=0.5,
         reads=("truth/{organism}/gtf", "truth/{organism}/core", "truth/{organism}/core_display"),
         measured="human 1:48 minutes, 6.8 GB at most (the pilot's run); 1:37, 7.6 GB (the rehearsal's); both "
                  "2026-11-30; a run of 1:38 minutes ended under a limit of 10 GB, measured 2026-12-07"),
    Step("measure", ".measure", "the 2x2 of retired named ids, symbol changes, reassigned symbols",
         args=("--organism", "{organism}"), organisms=ORGANISMS,
         writes=("results/measure_{organism}.md", "results/retired_2x2_{organism}.tsv",
                 "results/symbol_changes_{organism}.tsv", "results/reassigned_{organism}.tsv"),
         after=("ensembl_ids", "ncbi", "symbols"), memory_gb=12, hours=0.5, measured=_ALL
                                                                                    + "; a run of 11 s ended under a "
                                                                                      "limit of 9 GB, measured "
                                                                                      "2026-12-07"),
    Step("lines", ".lines", "the lines of both tasks, IDTrack's queries and the routes that are not IDTrack",
         args=("--organism", "{organism}", "--release-dates", "{idtrack_source}/docs/release_dates.csv"),
         organisms=ORGANISMS,
         writes=("lines/retired_{organism}.tsv.gz", "queries/retired_{organism}.tsv", "routes/retired_{organism}.tsv.gz",
                 "lines/symbols_{organism}.tsv.gz", "queries/symbols_{organism}.tsv", "routes/symbols_{organism}.tsv.gz"),
         after=("ensembl_ids", "ncbi", "symbols"), memory_gb=8, hours=0.5,
         measured="1:56 minutes, 5.7 GB at most (human)"),
    Step("answers_retired", ".answers", "IDTrack's answers to the retired ids",
         args=("--graph", "{graph}", "--queries", "{root}/queries/retired_{organism}.tsv",
               "--out", "{root}/answers/retired_{organism}_idtrack-{label}.tsv.gz"), organisms=ORGANISMS,
         writes=("answers/retired_{organism}_idtrack-{label}.tsv.gz",), after=("lines",), package=True,
         env="idtrack", memory_gb=3, hours=0.5, measured="37 s, 1.6 GB at most (mouse)"),
    Step("answers_symbols", ".answers", "IDTrack's answers to the symbols at their dates",
         args=("--graph", "{graph}", "--queries", "{root}/queries/symbols_{organism}.tsv",
               "--out", "{root}/answers/symbols_{organism}_idtrack-{label}.tsv.gz"), organisms=ORGANISMS,
         writes=("answers/symbols_{organism}_idtrack-{label}.tsv.gz",), after=("lines",), package=True,
         env="idtrack", memory_gb=4, hours=0.5,
         measured="the rehearsal at the target release with IDTrack 0.2.0 (2026-12-05): human 8:00 minutes, 2.63 GB "
                  "at most; mouse 9:10, 2.12 GB; exact peak 2.81 GB, the largest resident set of one process, in a "
                  "run of 10:17 minutes, measured 2026-12-08"),
    Step("score_retired", ".score", "every route scored on the retired ids",
         args=("--organism", "{organism}", "--task", "retired",
               "--answers", "{root}/answers/retired_{organism}_idtrack-{label}.tsv.gz"), organisms=ORGANISMS,
         writes=("scores/retired_{organism}.tsv.gz", "results/score_retired_{organism}.md",
                 "results/summary_retired_{organism}.tsv", "scores/retired_{organism}_sealed.tsv.gz",
                 "results/score_retired_{organism}_sealed.md", "results/summary_retired_{organism}_sealed.tsv"),
         after=("answers_retired",), package=True, memory_gb=9, hours=0.5, measured=_ALL),
    Step("score_symbols", ".score", "every route scored on the symbols at their dates",
         args=("--organism", "{organism}", "--task", "symbols",
               "--answers", "{root}/answers/symbols_{organism}_idtrack-{label}.tsv.gz"), organisms=ORGANISMS,
         writes=("scores/symbols_{organism}.tsv.gz", "results/score_symbols_{organism}.md",
                 "results/summary_symbols_{organism}.tsv", "scores/symbols_{organism}_sealed.tsv.gz",
                 "results/score_symbols_{organism}_sealed.md", "results/summary_symbols_{organism}_sealed.tsv"),
         after=("answers_symbols",), package=True, memory_gb=9, hours=0.5, measured=_ALL),
    Step("cases", ".cases", "the named cases of human",
         args=("--organism", "homo_sapiens", "--label", "{label}"),
         writes=("results/cases_homo_sapiens.md", "results/cases_homo_sapiens_sealed.md"),
         after=("answers_retired", "measure"), package=True, memory_gb=9, hours=0.5, measured=_ALL),
]

PUBLISH = ["results/retired_2x2_{organism}.tsv", "results/symbol_changes_{organism}.tsv",
           "results/reassigned_{organism}.tsv", "results/measure_{organism}.md",
           "results/score_retired_{organism}.md", "results/score_symbols_{organism}.md", "results/cases_homo_sapiens.md",
           "results/summary_retired_{organism}.tsv", "results/summary_symbols_{organism}.tsv"]

# IDTrack's outcomes on the sealed half of the fold, written by the steps and read by no published table until the
# fold is opened (`idtrack-repro experiments publish --sealed`; docs/reproduce.md, "The sealed half").
SEALED = {
    "scores/retired_{organism}_sealed.tsv.gz": "IDTrack's answers to the retired ids of the sealed half, line by line, "
                                               "against the committees' truth",
    "results/score_retired_{organism}_sealed.md": "every route's rates on the retired ids, sealed half and both",
    "results/summary_retired_{organism}_sealed.tsv": "IDTrack's rates and paired differences on the retired ids, "
                                                     "sealed half and both",
    "scores/symbols_{organism}_sealed.tsv.gz": "IDTrack's answers to the symbols of the sealed half, line by line, "
                                               "against the committees' truth",
    "results/score_symbols_{organism}_sealed.md": "every route's rates on the symbols at their dates, sealed half and "
                                                  "both",
    "results/summary_symbols_{organism}_sealed.tsv": "IDTrack's rates and paired differences on the symbols, sealed "
                                                     "half and both",
    "results/cases_homo_sapiens_sealed.md": "the named cases that name a unit of a half held out, with IDTrack's "
                                            "answers",
}

# The sealed files that are records, line by line (one row per unit, line, gene, cell or question): the opening
# keeps each in the data root and records it by its size and SHA-256; every other sealed file is a table that the
# opening publishes into the repository (docs/reproduce.md, "The sealed half").
SEALED_RECORDS = ("scores/retired_{organism}_sealed.tsv.gz", "scores/symbols_{organism}_sealed.tsv.gz")

ENVIRONMENTS = {}

# The store of record (raw/ 5.7 GB) and the tables, lines, answers and scores, as measured.
DISK_GB = 6.0

SOURCES = [
    ("SOURCES.tsv", "the store's own list of requests", "stored", "written by the fetch, beside the store"),
    ("listing/*", "Google Cloud Storage's listing of HGNC's and VGNC's bucket", "stored", "the archive grows"),
    ("hgnc/choice.tsv", "the choice of one archived file per content", "stored", "made from the listing"),
    ("hgnc/*", "HGNC's archived complete sets and withdrawn lists", "exact", "archived files under dated names"),
    ("vgnc/*", "VGNC's current pig set", "stored", "a current file, replaced at the same address"),
    ("mgi/*", "MGI's reports index", "stored", "a current page"),
    ("zfin/*", "ZFIN's current downloads: its Ensembl pairs and its merges", "stored",
     "current files, replaced at the same addresses"),
    ("bioc/*", "Bioconductor's indexes and its packages of NCBI Gene's table", "exact",
     "a released package is not changed"),
]
