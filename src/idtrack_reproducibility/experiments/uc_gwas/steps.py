"""The steps of the experiment, in order, its headline tables and its sources (docs/experiments/uc_gwas.md, "How to
run"; the spine, `experiments/spine.py`, docs/reproduce.md).

Each step's memory is at least the measured peak plus a quarter, rounded up, and its time at least 2.5 times its longest
complete run (the rule of docs/reproduce.md ("The steps")): `routes`, which loads every archived gene table, about 6 GB
and three minutes; every other step under 4 GB and a few minutes on one core (the pilot). The association catalogue and
HGNC's complete set of the target release are read in the knowledge experiment's store (`knowledge:fetch`), NCBI's dated
official symbols in the committees' records experiment's tables (`authority_record:bioc`). `fetch` also fetches gnomAD's
two constraint files from their addresses (versioned release files) where the store does not hold them.
"""
from idtrack_reproducibility.experiments.spine import Step

_TREND = ("a run on a complete pass's stored scores at the target release: 4.9 s, 712 MB at most, measured "
          "2026-12-09")
_PILOT = "the pilot (docs/experiments/uc_gwas.md, \"How to run\"): under 4 GB and a few minutes; not measured apart"
# The summaries of the score written for three halves, each with its sealed twin
_TWINS = ("rates", "paired", "years", "chance", "papers", "tiers")
TRUTH = ("truth/homo_sapiens/hgnc", "truth/homo_sapiens/ncbi", "truth/homo_sapiens/gtf", "truth/homo_sapiens/core")
DATES = ("families/d/inputs/ensembl_releases.tsv", "families/d/inputs/ensembl_gtf_dates.tsv")
"""Ensembl's release dates (the data root's family D inputs), which `units` reads
(`knowledge.tables.release_dates`)."""

STEPS = [
    Step("fetch", ".fetch", "Enrichr's libraries, Europe PMC's records, gnomAD's constraint files (`sources.tsv`)",
         writes=("raw/gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz", "raw/gnomad.v4.1.constraint_metrics.tsv"), fetches=True, memory_gb=2.5, hours=0.5,
         measured='the pilot (docs/experiments/uc_gwas.md, "How to run"): under 4 GB and a few minutes; a run of 1 s '
                  'ended under a limit of 2 GB, measured 2026-12-05'),
    Step("units", ".units", "the reported genes of the catalogue's associations, one unit per study and gene",
         writes=("tables/units.tsv.gz", "tables/papers.tsv.gz", "tables/units_counts.tsv"), after=("knowledge:fetch",),
         memory_gb=2.5, hours=0.5, reads=TRUTH + DATES,
         measured='the pilot (docs/experiments/uc_gwas.md, "How to run"): under 4 GB and a few minutes; a run of 13 '
                  's ended under a limit of 2 GB, measured 2026-12-07'),
    Step("routes", ".routes", "the routes without IDTrack: each reported gene read at its date by the tables",
         writes=("routes/answers.tsv.gz",), after=("units", "knowledge:fetch"), memory_gb=9, hours=0.5, reads=TRUTH,
         measured="the pilot: about 6 GB and three minutes (it loads every archived gene table); a run of 2:24 "
                  "minutes ended under a limit of 7 GB, measured 2026-12-07"),
    Step("answers", ".answers", "IDTrack's answers for every unit and the self-dating of each paper's genes",
         args=("--graph", "{graph:homo_sapiens}", "--version", "{label}"),
         writes=("answers/{label}/answers.tsv.gz", "answers/{label}/self_dating.tsv.gz", "answers/{label}/manifest.json"),
         after=("units",), package=True, env="idtrack", memory_gb=5, hours=5.5,
         measured="IDTrack 0.2.0 on the graph to release 116 (2026-12-05): 2:06:47 hours, of which 1:56:43 the self "
                  "route (each paper's strings read at its list's range, at every release of it), 3,655,932 KiB (3.7 "
                  "GB) at most; the longest complete run 2:09:06 hours, measured 2026-12-07"),
    Step("score", ".score", "every route's outcome per unit, the rates, paired differences, years, tiers",
         args=("--version", "{label}"),
         writes=("scores/{label}/lines.tsv.gz", "scores/{label}/rates.tsv", "scores/{label}/paired.tsv",
                 "scores/{label}/years.tsv", "scores/{label}/chance.tsv", "scores/{label}/papers.tsv",
                 "scores/{label}/tiers.tsv") + tuple(f"scores/{{label}}/{t}_sealed.tsv" for t in _TWINS),
         after=("routes", "answers", "authority_record:bioc"), package=True, memory_gb=3, hours=0.5, reads=TRUTH,
         measured=_PILOT),
    Step("trend", ".trend", "the slope of each route's share right over the year of publication, by halves",
         args=("--version", "{label}"), writes=("scores/{label}/trend.tsv", "scores/{label}/trend_sealed.tsv"),
         after=("score",), package=True, memory_gb=1, hours=0.5, measured=_TREND),
    Step("examples", ".examples", "the named examples by the rules of the document",
         args=("--version", "{label}"), writes=("scores/{label}/examples.tsv",), after=("score",), package=True,
         memory_gb=2, hours=0.5, measured=_PILOT),
    Step("enrich", ".enrich", "the enrichment test on the catalogue's libraries, each route's genes",
         args=("--version", "{label}"),
         writes=tuple(f"scores/{{label}}/enrich/{f}" for f in ("members.tsv.gz", "terms.tsv", "pairs.tsv.gz",
                                                                 "summary.tsv")),
         after=("score", "fetch", "knowledge:fetch"),
         package=True, memory_gb=4, hours=0.5, measured=_PILOT),
    Step("control_routes", ".control", "the control: gnomAD's constraint tables joined across their two releases",
         args=("routes",), writes=("control/rows.tsv.gz",), after=("fetch",), memory_gb=7.5, hours=0.5,
         measured="a run of the step alone (getrusage of the process and its children): 4.4 GiB, 64 s; a run of 50 s "
                  "ended under a limit of 6 GB, measured 2026-12-07"),
    Step("control_answers", ".control", "IDTrack's answers for the control's rows",
         args=("answers", "--graph", "{graph:homo_sapiens}", "--version", "{label}"),
         writes=("answers/{label}/control.tsv.gz",), after=("control_routes",), package=True, env="idtrack",
         memory_gb=4, hours=0.5, measured=_PILOT),
    Step("control_score", ".control", "the control scored", args=("score", "--version", "{label}"),
         writes=("scores/{label}/control.tsv", "scores/{label}/control_sealed.tsv"), after=("control_answers",),
         package=True, memory_gb=2, hours=0.5,
         measured=_PILOT),
    Step("report", ".report", "the summary of the experiment", args=("--version", "{label}"),
         writes=("scores/{label}/summary.txt",), after=("score", "examples", "enrich", "control_score"), package=True,
         memory_gb=2, hours=0.5, measured=_PILOT),
]

PUBLISH = ["scores/{label}/rates.tsv", "scores/{label}/paired.tsv", "scores/{label}/years.tsv",
           "scores/{label}/chance.tsv", "scores/{label}/papers.tsv", "scores/{label}/tiers.tsv",
           "scores/{label}/trend.tsv", "scores/{label}/examples.tsv",
           "scores/{label}/control.tsv", "scores/{label}/summary.txt", "tables/units_counts.tsv"]

# IDTrack's outcomes on the sealed half of the fold, written by the steps and read by no published table until the
# fold is opened (`idtrack-repro experiments publish --sealed`; docs/reproduce.md, "The sealed half").
SEALED = {
    "answers/{label}/answers.tsv.gz": "IDTrack's answers to every unit's string, both halves",
    "answers/{label}/self_dating.tsv.gz": "IDTrack's own dating of every paper's reported genes, both halves",
    "answers/{label}/control.tsv.gz": "IDTrack's answers to every row of the control, both halves",
    "scores/{label}/lines.tsv.gz": "every unit's answer, place and NCBI outcome under every route",
    "scores/{label}/rates_sealed.tsv": "the rates of the sealed half and both, IDTrack's and the composed routes and "
                                       "those compared",
    "scores/{label}/paired_sealed.tsv":
        "the paired differences of the sealed half and both where a route is IDTrack's",
    "scores/{label}/years_sealed.tsv": "the shares by year of the sealed half and both, every route",
    "scores/{label}/chance_sealed.tsv": "the shares by chance of the sealed half and both, every route",
    "scores/{label}/papers_sealed.tsv": "the papers read whole on the sealed half and both, every route",
    "scores/{label}/tiers_sealed.tsv": "the step or tier that answered, on the sealed half and both, every route",
    "scores/{label}/trend_sealed.tsv":
        "the slopes of the share right over the years of the sealed half and both, every route",
    "scores/{label}/control_sealed.tsv": "the control's outcomes on the sealed half and both, every route",
}

# The sealed files that are records, line by line (one row per unit, line, gene, cell or question): the opening
# keeps each in the data root and records it by its size and SHA-256; every other sealed file is a table that the
# opening publishes into the repository (docs/reproduce.md, "The sealed half").
SEALED_RECORDS = ("answers/{label}/answers.tsv.gz", "answers/{label}/self_dating.tsv.gz",
                  "answers/{label}/control.tsv.gz", "scores/{label}/lines.tsv.gz")

ENVIRONMENTS = {}

DISK_GB = 0.5  # not measured apart: the store's raw/ and the derived tables

# (pattern of a stored path, source, reproducible, why): the first that matches (experiments/sources.py).
SOURCES = [
    ("failed/*", "responses that were not a 200, kept", "stored", "a failure of one day"),
    ("enrichr_*", "Enrichr's libraries and statistics", "stored", "a service's current answer"),
    ("epmc_*", "Europe PMC's records", "stored", "the literature grows"),
    ("gnomad.*", "gnomAD's constraint tables of a release", "exact", "fixed release files"),
]
