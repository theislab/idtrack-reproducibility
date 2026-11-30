"""The steps of the sequence experiment (scope `full`: the five development organisms), its headline tables and its
sources (docs/reproduce.md; the spine, `experiments/spine.py`). Cores, memory and time limits: the measured peak plus
a quarter, and twice the measured time, at least half an hour (`measured` names the run). The steps that write the
store (`fetch`, `paralogs`) run one after another and each handles every organism in one unit."""
from idtrack_reproducibility.experiments.spine import Step

ORGANISMS = ("homo_sapiens", "mus_musculus", "sus_scrofa", "macaca_mulatta", "macaca_fascicularis")
ALL = tuple(a for o in ORGANISMS for a in ("--organism", o))
FULL = ("--scope", "full")
P = "products/full/{organism}"
TRUTH = ("truth/{organism}/gtf", "truth/{organism}/core", "truth/{organism}/exceptions")

STEPS = [
    Step("fetch", ".cli", "Ensembl's cDNA and ncRNA files and GTFs of every release, the genome of every assembly",
         args=("fetch",) + FULL + ALL, writes=("raw/SOURCES.tsv", "raw/release-*"), fetches=True, memory_gb=1,
         hours=2.5, reads=("truth/homo_sapiens/gtf",),
         measured="the store's index: 1,489 files, 29 GB for the five organisms in 70 minutes on one connection"),
    Step("units", ".cli", "the retired ids, the recorded links, the controls (Ensembl's tables only)",
         args=("units",) + FULL + ("--organism", "{organism}"), organisms=ORGANISMS,
         writes=(f"{P}/queries.tsv.gz", f"{P}/links.tsv.gz", f"{P}/controls.tsv.gz"), after=("fetch",),
         memory_gb=12, hours=0.5, reads=TRUTH,
         measured="minutes per organism on a login node (the run of 2026-11-30); memory not measured apart"),
    Step("paralogs", ".cli", "the controls' paralogues by Ensembl's homology (BioMart of release 115)",
         args=("paralogs",) + FULL + ALL, writes=("products/full/*/paralogs.tsv.gz",
                                                  "raw/biomart/release-115"),
         after=("units",), fetches=True, memory_gb=2, hours=0.5,
         measured="the store's index: 120 requests in about two minutes"),
    Step("sequences", ".cli", "the transcript tables, transcripts built from GTF and genome, the queries per assembly",
         args=("sequences",) + FULL + ("--organism", "{organism}"), organisms=ORGANISMS,
         writes=("derived/{organism}/transcripts/*.tsv.gz", "derived/{organism}/full/queries_*.fa",
                 f"{P}/sequences.json"), after=("units",), memory_gb=8, hours=2,
         measured="part of the jobs idtrack_ms_sequence_full_<organism> (human about 40 minutes)"),
    Step("align", ".cli", "minimap2 of the transcripts to the genome of every target assembly (indexes removed after)",
         args=("align",) + FULL + ("--organism", "{organism}", "--threads", "8", "--drop-index"),
         organisms=ORGANISMS, writes=("derived/{organism}/full/alignments_*.paf", f"{P}/align.json"),
         after=("sequences",), env="exp_sequence", cores=8, memory_gb=37, hours=1,
         measured="the jobs idtrack_ms_sequence_full_<organism>: an index 80 to 100 s and 18.5 GB (29.5 GB for the "
                  "NCBI36 and NCBIM37 toplevel genomes), an alignment under 2 minutes"),
    Step("evaluate", ".cli", "the instrument and the place for every (old gene, release, target)",
         args=("evaluate",) + FULL + ("--organism", "{organism}"), organisms=ORGANISMS,
         writes=(f"{P}/sequence.tsv.gz", f"{P}/place.tsv.gz", f"{P}/product.json"), after=("align",),
         memory_gb=20, hours=1, reads=TRUTH + ("truth/{organism}/exons", "truth/{organism}/chain"),
         measured="part of the jobs idtrack_ms_sequence_full_<organism>"),
    Step("evaluate_ensembl", ".cli", "the same at Ensembl's own mapping thresholds (a sensitivity analysis)",
         args=("evaluate",) + FULL + ("--thresholds", "ensembl", "--organism", "{organism}"), organisms=ORGANISMS,
         writes=(f"{P}/thresholds_ensembl/sequence.tsv.gz", f"{P}/thresholds_ensembl/place.tsv.gz"),
         after=("align",), memory_gb=20, hours=1, reads=TRUTH + ("truth/{organism}/exons", "truth/{organism}/chain"),
         measured="part of the jobs idtrack_ms_sequence_full_<organism>"),
    Step("answers", ".cli", "IDTrack's answers for every retired id, with and without bridges, explained",
         args=("answers",) + FULL + ("--organism", "{organism}", "--graph", "{graph}", "--label", "{label}"),
         organisms=ORGANISMS, writes=(f"{P}/answers_{{label}}.jsonl.gz",), after=("units",), package=True,
         env="idtrack", memory_gb=4, hours=0.5,
         measured="human 32 s, pig 53 s for 55,702 calls (the full jobs)"),
    Step("score", ".cli", "controls, links, answers of every route, paired comparisons, ranking, place, headlines",
         args=("score",) + FULL + ("--organism", "{organism}", "--label", "{label}", "--harness-tree", "r2"),
         organisms=ORGANISMS, writes=(f"{P}/scores_{{label}}/headlines.tsv", f"{P}/scores_{{label}}/answers.tsv",
                                      f"{P}/scores_{{label}}/links.tsv", f"{P}/scores_{{label}}/ranking.tsv"),
         after=("evaluate", "paralogs", "answers"), package=True, memory_gb=10, hours=1,
         reads=TRUTH + ("modest/r2/{organism}/harness",),
         measured="pig 10:45 minutes and 2.4 GB at most (idtrack_ms_sequence_score_sus_scrofa)"),
    Step("score_ensembl", ".cli", "the same scores at Ensembl's mapping thresholds",
         args=("score",) + FULL + ("--thresholds", "ensembl", "--organism", "{organism}", "--label", "{label}"),
         organisms=ORGANISMS, writes=(f"{P}/thresholds_ensembl/scores_{{label}}/headlines.tsv",),
         after=("evaluate_ensembl", "paralogs", "answers"), package=True, memory_gb=10, hours=1, reads=TRUTH,
         measured="as `score`"),
    Step("summary", ".cli", "the paper's tables across the organisms (Item 4)",
         args=("summary",) + FULL + ALL + ("--label", "{label}"),
         writes=("products/full/summary_{label}/item4_a_calibration.tsv", "products/full/summary_{label}/item4_b_tiers.tsv",
                 "products/full/summary_{label}/item4_c_record_ends.tsv"),
         after=("score",), package=True, memory_gb=2, hours=0.5, measured="seconds"),
]

PUBLISH = ["products/full/summary_{label}/item4_a_calibration.tsv", "products/full/summary_{label}/item4_b_tiers.tsv",
           "products/full/summary_{label}/item4_c_record_ends.tsv", "products/full/summary_{label}/item4_c_biotypes.tsv",
           "products/full/summary_{label}/item4_controls.tsv", "products/full/summary_{label}/item4_ranking.tsv"]

ENVIRONMENTS = {"exp_sequence": "environments/exp_sequence.yml"}

HELPERS = {"__main__": "the same command line as `cli.py`, for the pilot scope and `projection`, run by hand"}

# The store's index is its SOURCES.tsv (path, address, time, bytes, sha256, status `ok`).
STORE_INDEX = ("SOURCES.tsv",)

# The store of record (raw/ 28 GB) and the derived tables kept (2 GB: transcript and exon tables; the genome indexes,
# about 10 to 12 GB each, are removed after their alignment), as measured on 2026-11-30.
DISK_GB = 31

# (pattern of a stored path, source, reproducible, why): the first that matches (experiments/sources.py).
SOURCES = [
    ("*index.html", "Ensembl's FTP site: folder listings", "stored", "a listing is a page of the server's, not a file"),
    ("*CHECKSUMS", "Ensembl's FTP site: the folders' checksums", "exact", "an archived release's file"),
    ("biomart/*", "Ensembl's BioMart of release 115 (the archive site): paralogues", "stored",
     "a query service's answer"),
    ("release-*/*.failed-*", "Ensembl's FTP site: an attempt that failed, kept as it arrived", "stored",
     "a failed transfer"),
    ("release-*", "Ensembl's FTP site: cDNA, ncRNA, GTF and genome files", "exact", "an archived release's file"),
]
