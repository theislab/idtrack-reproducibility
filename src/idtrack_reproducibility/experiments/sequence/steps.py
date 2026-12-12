"""The steps of the sequence experiment (scope `full`: its twelve organisms, `pipeline.ORGANISMS`), its headline tables
and its sources (docs/reproduce.md; the spine, `experiments/spine.py`). Cores, memory and time limits: by the rule of
docs/reproduce.md ("The steps"), at least the measured peak plus a quarter and 2.5 times the longest complete run, at
least half an hour (`measured` names the run and its date). The steps that write the store (`fetch`, `paralogs`) run one
after another and each handles every organism in one unit.

The accuracy harness's sets are asked (`harness`, `harness_score`) and read by the score (`--harness-run`) for the
organisms that have the families' question sets (`HARNESS_ORGANISMS`: the organisms development used,
`config.ORGANISMS`); the others are scored without them (`score_no_harness`: the same module and outputs, without
the harness's undetermined lines). A step declares one argument list and one `after` for all its organisms, so the
score is two steps."""
from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments import stricter as ST
from idtrack_reproducibility.experiments.sequence.pipeline import ORGANISMS
from idtrack_reproducibility.experiments.spine import Step
from idtrack_reproducibility.target import TARGET

HARNESS_ORGANISMS = tuple(o for o in ORGANISMS if o in CFG.ORGANISMS)  # the organisms with the families' sets
NO_HARNESS = tuple(o for o in ORGANISMS if o not in HARNESS_ORGANISMS)
ALL = tuple(a for o in ORGANISMS for a in ("--organism", o))
FULL = ("--scope", "full")
P = "products/full/{organism}"
TRUTH = ("truth/{organism}/gtf", "truth/{organism}/core", "truth/{organism}/exceptions")
H = "harness/{label}/{organism}"  # the accuracy harness asked of the version scored: its undetermined lines
HARNESS_GB, HARNESS_SCORE_GB = 7, 7.5  # 7: human's projected 5.28 GB plus a quarter
HARNESS_MEASURED = ("the rehearsal at the target release with IDTrack 0.2.0 (2026-12-05): pig 9:17 minutes, 1.74 GB at most; human and mouse projected at 51 "
                    "and 36 minutes (pig's time times 5.5 and 3.8, the graphs' ratio of one reading of every gene); "
                    "human's memory projected at 5.28 GB (pig's peak times 3.03, human's over pig's in crossmodal's "
                    "answers on the same graphs: 4.43 and 1.46 GB); "
                    "IDTrack 0.1.3 on 2026-12-05: human 5:34 minutes and 3.6 GB at most, mouse 10:16 and 3.2 GB")
HARNESS_HOURS = 1.8  # twice the human projection
HARNESS_SCORE_MEASURED = ("the same run: human 1:08 minutes and 4.1 GB at most, mouse 0:59 and 4.3 GB; exact peak "
                          "5.88 GB, the largest resident set of one process, in a run of 1:11 minutes, measured "
                          "2026-12-07")
# every file the score writes into its scores folder (`score.run`); `undetermined.tsv` only with the harness's run
SCORE_FILES = tuple(f"{t}.tsv" for t in ("headlines", "answers", "links", "answers_summary", "controls",
                                         "links_summary", "links_by_old_gene", "place_vs_sequence", "paired",
                                         "headlines_sealed", "paired_sealed", "strict_sealed"))
# every file the scorer writes into the harness's run folder (`families.scorer`, `families.report`): the scored
# partitions and their counts, the reports, the lists of lines not right, the run's record
HARNESS_SCORED = tuple(f"{H}/{f}" for f in ("outcomes/*.parquet", "outcomes/*.json", "scores.tsv", "report.tsv",
                                             "wrong.tsv.gz", "undetermined.tsv.gz", "errors.tsv", "timeouts.tsv",
                                             "run.json"))
SCORES = tuple(f"{P}/scores_{{label}}/{f}" for f in SCORE_FILES)
SCORE_MEASURED = ("human 13:57 minutes and 14.4 GB at most, mouse 4:45 and 10.3 GB (the spine's runs of 2026-11-30; "
                  "human ran out of memory at 10 GB); the halves added since run about four times the bootstraps of "
                  "IDTrack's rows: about 45 minutes projected for human")
SCORE_HOURS = 1.5

SUMMARY_TABLES = ("item4_check_single_high.tsv", "item4_check_single_high_parts.tsv", "item4_counts.tsv",
                  "item4_c_precision.tsv", "item4_c_kinds.tsv", "item4_c_chain.tsv", "item4_cases.tsv",
                  "item4_a_calibration.tsv", "item4_b_tiers.tsv", "item4_c_record_ends.tsv", "item4_c_biotypes.tsv",
                  "item4_controls.tsv", "item4_gate0.tsv")
# the summary's sealed twins (`summary.SEALED_TABLES`) and the set of the stricter row
SUMMARY_SEALED = ("item4_counts_sealed.tsv", "item4_c_precision_sealed.tsv", "item4_c_kinds_sealed.tsv",
                  "item4_c_chain_sealed.tsv", "item4_c_record_ends_sealed.tsv", "item4_strict_sealed.tsv")

STEPS = [
    Step("fetch", ".cli", "Ensembl's cDNA and ncRNA files and GTFs of every release, the genome of every assembly",
         args=("fetch",) + FULL + ALL, writes=("raw/SOURCES.tsv", "raw/release-*"), after=("record:lineages",),
         fetches=True, memory_gb=1, hours=6, reads=tuple(f"truth/{o}/gtf" for o in ORGANISMS),
         measured="the store's index: 1,489 files, 29 GB for the five development organisms in 70 minutes on one "
                  "connection; the other seven projected at 29 to 41 GB from the sizes Ensembl's folder listings "
                  "state (2026-12-05), 70 to 100 minutes at the same rate"),
    Step("units", ".cli", "the retired ids, the recorded links, the controls (Ensembl's tables only)",
         args=("units",) + FULL + ("--organism", "{organism}"), organisms=ORGANISMS,
         writes=(f"{P}/queries.tsv.gz", f"{P}/links.tsv.gz", f"{P}/controls.tsv.gz"), after=("fetch",),
         memory_gb=6.5, hours=0.5, reads=TRUTH, force="--force",
         measured="human 0:49 minutes and 4.0 GB at most, mouse 0:41 and 3.4 GB (the spine's runs of 2026-11-30); a "
                  "run of 1:16 minutes ended under a limit of 5 GB, measured 2026-12-07"),
    Step("paralogs", ".cli", "the controls' paralogues by Ensembl's homology (BioMart of the target release)",
         args=("paralogs",) + FULL + ALL, writes=("products/full/*/paralogs.tsv.gz",
                                                  f"raw/biomart/release-{TARGET}"),
         after=("units",), fetches=True, memory_gb=1, hours=0.5,
         measured="the store's index: 78 requests in about two minutes when fetched; 11 s from the store"),
    Step("sequences", ".cli", "the transcript tables, transcripts built from GTF and genome, the queries per assembly",
         args=("sequences",) + FULL + ("--organism", "{organism}"), organisms=ORGANISMS,
         writes=("derived/{organism}/transcripts/*.tsv.gz", "derived/{organism}/full/queries_*.fa",
                 f"{P}/sequences.json"), after=("units",), memory_gb=10, hours=1.7, force="--force",
         measured="human 16:36 minutes and 0.66 GB at most with its tables stored (the spine's run of 2026-11-30); "
                  "about 40 minutes when the tables are made (the whole run of the organism's steps, the same day); "
                  "building the transcripts Ensembl's files lack holds the needed chromosomes in memory: mouse ran "
                  "out of memory at 2 GB, and ran in the whole runs of 28 to 34 GB (a run of 46 s ended under a "
                  "limit of 8 GB, measured 2026-12-07; the longest complete run 40:19 minutes, measured 2026-12-07)"),
    Step("align", ".cli", "minimap2 of the transcripts to the genome of every target assembly (indexes removed after)",
         args=("align",) + FULL + ("--organism", "{organism}", "--threads", "8", "--drop-index"),
         organisms=ORGANISMS, writes=("derived/{organism}/full/alignments_*.paf", f"{P}/align.json"), force="--force",
         after=("sequences",), env="exp_sequence", cores=8, memory_gb=47, hours=0.5,
         measured="the whole runs of each organism's steps, 2026-11-30: an index 80 to 100 s and 18.5 GB at most "
                  "(29.5 GB for the NCBI36 and NCBIM37 toplevel genomes), an alignment under 2 minutes; seconds "
                  "where stored; a run of 3:00 minutes ended under a limit of 37 GB, measured 2026-12-07"),
    Step("evaluate", ".cli", "the instrument and the place for every (old gene, release, target)",
         args=("evaluate",) + FULL + ("--organism", "{organism}"), organisms=ORGANISMS,
         writes=(f"{P}/sequence.tsv.gz", f"{P}/place.tsv.gz", f"{P}/product.json"), after=("align",),
         memory_gb=2.5, hours=0.8, reads=TRUTH, force="--force",
         measured="human 4:14 minutes and 1.2 GB at most, mouse 2:56 and 0.7 GB (the spine's runs of 2026-11-30); a "
                  "run of 17 s ended under a limit of 2 GB, measured 2026-12-07; the longest complete run 17:21 "
                  "minutes, measured 2026-12-08"),
    # both evaluations read the exon tables that the first reader makes in `derived/` (`place.exon_table`): this one
    # waits for `evaluate`, so that one step makes them
    Step("evaluate_ensembl", ".cli", "the same at Ensembl's own mapping thresholds (a sensitivity analysis)",
         args=("evaluate",) + FULL + ("--thresholds", "ensembl", "--organism", "{organism}"), organisms=ORGANISMS,
         writes=tuple(f"{P}/thresholds_ensembl/{f}" for f in ("sequence.tsv.gz", "place.tsv.gz", "product.json")),
         after=("align", "evaluate"), memory_gb=2.5, hours=0.5, reads=TRUTH, force="--force",
         measured="human 4:41 minutes and 1.2 GB at most (the spine's run of 2026-11-30); a run of 24 s ended under "
                  "a limit of 2 GB, measured 2026-12-07"),
    Step("answers", ".answers", "IDTrack's answers for every retired id, with and without bridges, explained",
         args=FULL + ("--organism", "{organism}", "--graph", "{graph}", "--label", "{label}"),
         organisms=ORGANISMS, writes=(f"{P}/answers_{{label}}.jsonl.gz", f"{P}/answers_{{label}}.json"),
         after=("units",), package=True, env="idtrack", memory_gb=3, hours=0.6,
         measured="human 1:18 minutes and 2.2 GB at most, mouse 2:49 and 1.6 GB (the spine's runs of 2026-11-30); "
                  "the longest complete run 14:03 minutes, measured 2026-12-07"),
    Step("harness", "idtrack_reproducibility.families.runner", "the accuracy harness's sets asked of IDTrack",
         args=("--family", "harness", "--organism", "{organism}", "--clone", "{idtrack_source}", "--graph", "{graph}",
               "--out", "{root}/" + H, "--label", "{label}"),
         organisms=HARNESS_ORGANISMS, writes=(H + "/answers/*.parquet",), package=True, env="idtrack", force="--force",
         memory_gb=HARNESS_GB, hours=HARNESS_HOURS, reads=("harness/queries/{organism}",), measured=HARNESS_MEASURED),
    Step("harness_score", "idtrack_reproducibility.families.scorer", "the harness's answers judged",
         args=("--family", "harness", "--organism", "{organism}", "--run", "{root}/" + H),
         organisms=HARNESS_ORGANISMS, writes=HARNESS_SCORED, after=("harness",), package=True,
         memory_gb=HARNESS_SCORE_GB, hours=0.5, reads=("harness/queries/{organism}",),
         measured=HARNESS_SCORE_MEASURED),
    Step("score", ".score", "controls, links, answers of every route, paired comparisons, place, headlines",
         args=FULL + ("--organism", "{organism}", "--label", "{label}", "--harness-run", "{root}/" + H),
         organisms=HARNESS_ORGANISMS, writes=SCORES + (f"{P}/scores_{{label}}/undetermined.tsv",),
         after=("evaluate", "paralogs", "answers", "harness_score") + ST.AFTER, package=True, memory_gb=18,
         hours=SCORE_HOURS, reads=TRUTH, measured=SCORE_MEASURED),
    Step("score_no_harness", ".score", "the same, for an organism without the families' question sets",
         args=FULL + ("--organism", "{organism}", "--label", "{label}"), organisms=NO_HARNESS,
         writes=SCORES, after=("evaluate", "paralogs", "answers") + ST.AFTER, package=True, memory_gb=18,
         hours=SCORE_HOURS, reads=TRUTH, measured=SCORE_MEASURED),
    Step("score_ensembl", ".score", "the same scores at Ensembl's mapping thresholds",
         args=FULL + ("--thresholds", "ensembl", "--organism", "{organism}", "--label", "{label}"),
         organisms=ORGANISMS, writes=tuple(f"{P}/thresholds_ensembl/scores_{{label}}/{f}" for f in SCORE_FILES),
         after=("evaluate_ensembl", "paralogs", "answers") + ST.AFTER, package=True, memory_gb=18,
         hours=SCORE_HOURS, reads=TRUTH,
         measured="human 13:31 minutes and 14.4 GB at most (the spine's run of 2026-11-30)"),
    Step("summary", ".summary", "the tables of Ensembl's record judged by sequence, across the organisms",
         args=FULL + ALL + ("--label", "{label}", "--pubmed", "{experiments}/record/raw/gene2pubmed.gz"),
         writes=tuple(f"products/full/summary_{{label}}/{f}" for f in SUMMARY_TABLES + SUMMARY_SEALED),
         after=("score", "score_no_harness", "record:fetch"), package=True, memory_gb=1, hours=0.5,
         reads=tuple(f"truth/{o}/gtf" for o in ORGANISMS),
         measured="1:22 minutes and 0.21 GB at most with the named cases and the tables of precision, counts, kinds and "
                  "the single successor's parts (measured 2026-12-01)"),
]

PUBLISH = [f"products/full/summary_{{label}}/{f}" for f in SUMMARY_TABLES]

# IDTrack's outcomes on the sealed half of the fold, written by the steps and read by no published table until the
# fold is opened (`idtrack-repro experiments publish --sealed`; docs/reproduce.md, "The sealed half").
SEALED = {
    "products/full/{organism}/scores_{label}/answers.tsv": "IDTrack's best answer for every retired id with its verdict",
    "products/full/{organism}/scores_{label}/answers_summary.tsv": "the verdicts counted by half, mode and record",
    "products/full/{organism}/scores_{label}/undetermined.tsv": "the harness's undetermined answers judged by sequence",
    "products/full/{organism}/scores_{label}/headlines_sealed.tsv": "IDTrack's headline rows on the halves held out",
    "products/full/{organism}/scores_{label}/paired_sealed.tsv": "IDTrack against each route on the halves held out",
    "products/full/{organism}/scores_{label}/strict_sealed.tsv": "the sealed lineages left out of the stricter row",
    "products/full/{organism}/thresholds_ensembl/scores_{label}/answers.tsv":
        "IDTrack's best answers judged at Ensembl's mapping thresholds",
    "products/full/{organism}/thresholds_ensembl/scores_{label}/answers_summary.tsv":
        "the verdicts at Ensembl's mapping thresholds counted by half",
    "products/full/{organism}/thresholds_ensembl/scores_{label}/headlines_sealed.tsv":
        "IDTrack's headline rows at Ensembl's mapping thresholds on the halves held out",
    "products/full/{organism}/thresholds_ensembl/scores_{label}/paired_sealed.tsv":
        "IDTrack against each route at Ensembl's mapping thresholds on the halves held out",
    "products/full/{organism}/thresholds_ensembl/scores_{label}/strict_sealed.tsv":
        "the sealed lineages left out of the stricter row (at Ensembl's mapping thresholds)",
} | {f"products/full/summary_{{label}}/{f}": "the rows of IDTrack's answers on the halves held out"
     for f in SUMMARY_SEALED}

# The sealed files that are records, line by line (one row per unit, line, gene, cell or question): the opening
# keeps each in the data root and records it by its size and SHA-256; every other sealed file is a table that the
# opening publishes into the repository (docs/reproduce.md, "The sealed half").
# The headline rows of each organism (`headlines_sealed.tsv`) list every judged lineage of each row; their open
# counterpart is published by no table either, and the summary's tables read them.
SEALED_RECORDS = tuple(f"products/full/{{organism}}/{d}scores_{{label}}/{f}" for d in ("", "thresholds_ensembl/")
                       for f in ("answers.tsv", "headlines_sealed.tsv", "strict_sealed.tsv")) + (
    "products/full/{organism}/scores_{label}/undetermined.tsv", "products/full/summary_{label}/item4_strict_sealed.tsv")

ENVIRONMENTS = {"exp_sequence": "environments/exp_sequence.yml"}

HELPERS = {"__main__": "the same command line as `cli.py`, for the pilot scope and `projection`, run by hand"}

# The store's index is its SOURCES.tsv (path, address, time, bytes, sha256, status `ok`).
STORE_INDEX = ("SOURCES.tsv",)

# The store of record and the derived tables kept (transcript and exon tables; the genome indexes, about 10 to 12 GB
# each, are removed after their alignment): for the five development organisms raw/ 28 GB and derived 2 GB, as
# measured on 2026-11-30; for the other seven raw/ 29 to 41 GB and derived 1 to 5 GB, projected from the sizes
# Ensembl's folder listings state (2026-12-05: the genomes exactly, the cDNA, ncRNA and GTF files of every release by
# the five's ratio of stored to listed size).
DISK_GB = 77

# (pattern of a stored path, source, reproducible, why): the first that matches (experiments/sources.py).
SOURCES = [
    ("*index.html", "Ensembl's FTP site: folder listings", "stored", "a listing is a page of the server's, not a file"),
    ("*CHECKSUMS", "Ensembl's FTP site: the folders' checksums", "exact", "an archived release's file"),
    ("biomart/*", "Ensembl's BioMart of the target release (the archive site): paralogues", "stored",
     "a query service's answer"),
    ("release-*/*.failed-*", "Ensembl's FTP site: an attempt that failed, kept as it arrived", "stored",
     "a failed transfer"),
    ("release-*", "Ensembl's FTP site: cDNA, ncRNA, GTF and genome files", "exact", "an archived release's file"),
]
