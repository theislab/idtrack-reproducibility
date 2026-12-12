"""The steps of experiment `record`, its headline tables and its sources (docs/reproduce.md; the spine,
`experiments/spine.py`). Memory: at least the measured peak plus a quarter; time: at least 2.5 times the longest
complete run, at least half an hour (the rule of docs/reproduce.md ("The steps"); `measured` names the run and its
date). The step `tables` runs the four table steps of the experiment in one process (`all.py`), which reads the
organism's gene sets and history once."""
from idtrack_reproducibility.experiments import stricter as ST
from idtrack_reproducibility.experiments.sequence.pipeline import ORGANISMS as FOLDED
from idtrack_reproducibility.experiments.spine import Step

ORGANISMS = ("homo_sapiens", "mus_musculus", "sus_scrofa", "macaca_mulatta", "macaca_fascicularis")
TRUTH = ("truth/{organism}/gtf", "truth/{organism}/core", "truth/{organism}/core_display", "truth/{organism}/core_xref",
         "truth/{organism}/exceptions", "families/d/inputs/ensembl_releases.tsv",
         "families/d/inputs/ensembl_gtf_dates.tsv")
TABLES = ("fates_summary.tsv", "fates_ids.tsv.gz", "fates_symbols.tsv.gz", "retired_gene_there_biotypes.tsv",
          "events_per_release.tsv", "events_per_session.tsv", "contradictions.tsv", "contradiction_rows.tsv.gz",
          "census_symbols.tsv.gz", "genes_per_symbol.tsv", "symbols_per_gene.tsv", "extremes.tsv",
          "shared_names_per_release.tsv", "name_class_check.tsv", "churn_genes.tsv.gz", "churn_strata.tsv")
FACTS = ("cohorts", "events", "census", "churn", "studied_changed", "agree", "joins_safety", "joins_named",
         "joins_alone", "joins_curve", "joins_margin", "joins_table")
FACTS_SEALED = ("agree", "joins_safety", "joins_named", "joins_curve", "joins_margin", "joins_table")
"""The statements of IDTrack's answers read per half: each with its sealed twin (`facts.write_part`)."""

STEPS = [
    # The fold's rule of which ids existed when it was drawn, its code against its meaning (docs/fold.md, "The
    # lineages as drawn"), for every organism a step draws a lineage unit of (the sequence experiment's twelve): every
    # step whose code draws one waits for it (tests/test_fold.py).
    Step("lineages", "idtrack_reproducibility.experiments.lineage_check",
         "the fold's reading of the ids that existed at 115 against Ensembl's gene tables; fails where they differ",
         args=("--organism", "{organism}", "--out", "{root}/{organism}/lineages.tsv"), organisms=FOLDED,
         writes=("{organism}/lineages.tsv",), memory_gb=1.5, hours=0.5,
         reads=("truth/{organism}/core", "truth/{organism}/gtf"),
         measured="25 seconds and 0.62 GB at most for human, 20 seconds and 0.64 GB for mouse, under 12 seconds and "
                  "0.48 GB for each other organism (one run at 116, 2026-12-05); a run of 24 s ended under a limit "
                  "of 1 GB, measured 2026-12-07"),
    Step("fetch", ".fetch", "NCBI's gene2pubmed, once, into the store with its index row",
         writes=("raw/gene2pubmed.gz", "raw/index.tsv"), after=("lineages",), fetches=True, memory_gb=1.5, hours=0.5,
         measured="the store's index: 292,550,625 bytes in under a minute (2026-11-30); a run of 1 s ended under a "
                  "limit of 1 GB, measured 2026-12-05"),
    Step("tables", ".all", "fates of ids and symbols in three tiers, events, contradictions, the census, churn",
         args=("--organism", "{organism}", "--steps", "fates,events,census,churn"), organisms=ORGANISMS,
         writes=tuple("{organism}/" + t for t in TABLES), after=("fetch",), memory_gb=10, hours=0.6, reads=TRUTH,
         measured="human 14:34 minutes and 7.96 GB at most with the agreement step; mouse 20:20 and 6.38 GB; the "
                  "others under 7 minutes and 3.5 GB (the pilot, 2026-11-30); the longest complete run 14:17 "
                  "minutes, measured 2026-12-07"),
    Step("answers", ".answers",
         "IDTrack's answers: every primary gene id of every release to the target (both modes) and "
         "to 75, 84, 93, 98, 110 (inferred links)",
         args=("--organism", "{organism}", "--graph", "{graph}", "--label", "{label}"), organisms=ORGANISMS,
         writes=("answers/{label}/{organism}/R*_T*_*.tsv.gz",), after=("lineages",), package=True, env="idtrack",
         memory_gb=4.5, hours=22, force="--force",
         reads=("truth/{organism}/gtf",),
         measured="the rehearsal at the target release with IDTrack 0.2.0 (2026-12-05): pig 1:24:20 hours, 1.11 GB "
                  "at most, 1.79 times its time in the pilot of 2026-11-30 (47 minutes); the others projected from "
                  "the pilot at that ratio: human 5.6 hours (three shards of 59 to 65 minutes, 2.38 GB at most), "
                  "mouse 6.0 (three of 66 to 68 minutes, 1.86 GB), rhesus 1.7, crab-eating macaque 1.4; exact peak "
                  "3.27 GB, the largest resident set of one process, in a run of 8:00:51 hours, measured 2026-12-08; "
                  "the longest complete run 8:17:32 hours, measured 2026-12-08; the longest complete run 8:42:31 "
                  "hours, measured 2026-12-09"),
    Step("agree", ".agree", "Ensembl's record read from the tables against IDTrack's answers, per half",
         args=("--organism", "{organism}", "--label", "{label}"), organisms=ORGANISMS,
         writes=("{organism}/agree_{label}_lines.tsv.gz", "{organism}/agree_{label}_summary.tsv",
                 "{organism}/agree_{label}_disagreements.tsv.gz", "{organism}/agree_{label}_summary_sealed.tsv",
                 "{organism}/agree_{label}_strict_sealed.tsv"),
         after=("answers",) + ST.AFTER, package=True, memory_gb=16, hours=0.5, reads=TRUTH,
         measured="with the intervals' bootstrap over lineages (2026-12-07): pig 3:53 minutes and 3.1 GB at most, "
                  "1.53 times its time and 1.32 times its memory without it (2:32 minutes, 2.35 GB); the others "
                  "projected at those ratios from their runs without it (2026-12-01): human 9.5 minutes and 8.6 GB "
                  "(from 6:11 and 6.5 GB), mouse 14 minutes and 7.0 GB (from 8:58 and 5.3 GB); the History it reads "
                  "is the peak of `tables`"),
    Step("facts", ".facts", "the statements read back from the tables of record and joins, IDTrack's per half",
         args=("--organism", "{organism}", "--label", "{label}"), organisms=ORGANISMS,
         writes=tuple("{organism}/facts_{label}_" + f + ".tsv" for f in FACTS) + tuple(
             "{organism}/facts_{label}_" + f + "_sealed.tsv" for f in FACTS_SEALED),
         after=("tables", "agree", "joins:pairs", "joins:lists_alone"), package=True, memory_gb=2, hours=0.5,
         measured="the pilot, 2026-11-30: 1:05 minutes for the five organisms, 0.42 GB at most"),
]

# The headline tables: copied into results/experiments/record/ by `idtrack-repro experiments publish`.
PUBLISH = ["{organism}/facts_{label}_cohorts.tsv", "{organism}/facts_{label}_joins_table.tsv",
           "{organism}/facts_{label}_joins_safety.tsv", "{organism}/facts_{label}_events.tsv",
           "{organism}/facts_{label}_census.tsv", "{organism}/facts_{label}_churn.tsv",
           "{organism}/facts_{label}_studied_changed.tsv", "{organism}/facts_{label}_agree.tsv",
           "{organism}/contradictions.tsv", "{organism}/events_per_release.tsv", "{organism}/fates_summary.tsv"]

# IDTrack's outcomes on the sealed half of the fold, written by the steps and read by no published table until the
# fold is opened (`idtrack-repro experiments publish --sealed`; docs/reproduce.md, "The sealed half").
SEALED = {
    "{organism}/agree_{label}_lines.tsv.gz": "every line of Ensembl's record against IDTrack's answer",
    "{organism}/agree_{label}_summary_sealed.tsv": "IDTrack's agreement with the record on the halves held out",
    "{organism}/agree_{label}_strict_sealed.tsv": "the sealed lineages left out of the stricter row",
} | {"{organism}/facts_{label}_" + f + "_sealed.tsv": "the statements of IDTrack's answers on the halves held out"
     for f in FACTS_SEALED}

# The sealed files that are records, line by line (one row per unit, line, gene, cell or question): the opening
# keeps each in the data root and records it by its size and SHA-256; every other sealed file is a table that the
# opening publishes into the repository (docs/reproduce.md, "The sealed half").
SEALED_RECORDS = ("{organism}/agree_{label}_lines.tsv.gz", "{organism}/agree_{label}_strict_sealed.tsv")

ENVIRONMENTS = {}

# The modules with a __main__ that no step runs alone: `tables` runs them in one process (all.py).
HELPERS = {"fates": "run by the step tables (all.py)", "events": "run by the step tables (all.py)",
           "census": "run by the step tables (all.py)", "churn": "run by the step tables (all.py)"}

# The store (raw/ 0.29 GB), the tables (0.53 GB) and IDTrack's answers (0.31 GB), as measured.
DISK_GB = 1.15

# (pattern of a stored path, source, reproducible, why): the first that matches (experiments/sources.py).
SOURCES = [
    ("gene2pubmed*.headers", "NCBI's FTP site: the response headers of the fetch of gene2pubmed", "stored",
     "the headers of one response"),
    ("gene2pubmed*", "NCBI's FTP site: gene/DATA/gene2pubmed.gz", "stored",
     "NCBI rewrites the file every week; no dated copy is served"),
]
