"""The steps of experiment `joins` (part A), its headline tables (docs/reproduce.md; the spine, `experiments/spine.py`).
Memory: at least the measured peak plus a quarter; time: at least 2.5 times the longest complete run, at least half an
hour (the rule of docs/reproduce.md ("The steps"); `measured` names the run and its date). It fetches nothing; it reads
the gene tables and the history of the truth location, IDTrack's answers made by `record:answers` and the publications
fetched by `record:fetch`. The count from the lists alone (`lists_alone`) reads no answer of IDTrack and waits for no
step that does, so its files are independent of IDTrack by declaration and carry no version label."""
from idtrack_reproducibility.experiments.spine import Step

ORGANISMS = ("homo_sapiens", "mus_musculus", "sus_scrofa", "macaca_mulatta", "macaca_fascicularis")
TRUTH = ("truth/{organism}/gtf", "truth/{organism}/core", "truth/{organism}/core_xref", "truth/{organism}/exceptions",
         "families/d/inputs/ensembl_releases.tsv",
         "families/d/inputs/ensembl_gtf_dates.tsv")

STEPS = [
    Step("updaters", ".updaters", "every name of the organism's genes asked of HGNChelper and limma, offline",
         args=("--organism", "{organism}", "--rscript", "{rscript}"), organisms=ORGANISMS,
         writes=("{organism}/updaters.tsv.gz", "{organism}/updaters.json"), after=("record:lineages",), memory_gb=1.5,
         hours=0.5,
         reads=("truth/{organism}/gtf",),
         measured="the pilot, 2026-11-30: 4:31 minutes for four organisms, 0.79 GB at most; a run of 43 s ended "
                  "under a limit of 1 GB, measured 2026-12-07"),
    Step("lists_alone", ".alone", "the swap counted from the two lists alone (no answer of IDTrack)",
         args=("--organism", "{organism}"), organisms=ORGANISMS,
         writes=("{organism}/lists_alone.tsv.gz", "{organism}/lists_alone_symbols.tsv.gz"),
         after=("record:lineages",), memory_gb=10, hours=2.5, reads=TRUTH,
         measured="the rehearsal, 2026-12-06: human 55:20 minutes and 5.3 GB, mouse 47:51 and 4.3 GB, rhesus 18:59 "
                  "and 2.5 GB, pig 11:39 and 2.0 GB, crab-eating macaque 2:27 and 1.0 GB; three times a sampled 2.64 "
                  "GB in a run of 14:15 minutes, measured 2026-12-07"),
    Step("pairs", ".pairs", "every pair of releases joined by ten routes",
         args=("--organism", "{organism}", "--label", "{label}"), organisms=ORGANISMS,
         writes=("{organism}/{label}/pairs.tsv.gz", "{organism}/{label}/lines.tsv.gz",
                 "{organism}/{label}/pairs_sealed.tsv.gz", "{organism}/{label}/run.json"),
         after=("updaters", "record:answers", "record:fetch"), package=True, memory_gb=27, hours=4, reads=TRUTH,
         measured="human in four shards of 28 to 31 minutes and 6.84 GB at most (the pilot, 2026-11-30); one run "
                  "holds all four; three times a sampled 6.98 GB of a run not ended after 17:31 minutes, measured "
                  "2026-12-08"),
]

PUBLISH = ["{organism}/{label}/pairs.tsv.gz", "{organism}/lists_alone.tsv.gz", "{organism}/lists_alone_symbols.tsv.gz"]

# IDTrack's outcomes on the sealed half of the fold, written by the steps and read by no published table until the
# fold is opened (`idtrack-repro experiments publish --sealed`; docs/reproduce.md, "The sealed half").
SEALED = {
    "{organism}/{label}/pairs_sealed.tsv.gz": "IDTrack's routes and the composed recipe on the halves held out and on "
                                              "the strata that mix the halves, every pair",
    "{organism}/{label}/lines.tsv.gz": "every gene's class under every route for the named pairs",
}

# The sealed files that are records, line by line (one row per unit, line, gene, cell or question): the opening
# keeps each in the data root and records it by its size and SHA-256; every other sealed file is a table that the
# opening publishes into the repository (docs/reproduce.md, "The sealed half").
SEALED_RECORDS = ("{organism}/{label}/lines.tsv.gz",)

ENVIRONMENTS = {}

# The pairs' tables (0.06 GB), the per-line answers of the named pairs (3.3 GB, most of it rhesus's and cynomolgus's
# long rows of family labels) and the updaters' tables, as measured.
DISK_GB = 3.4

SOURCES = []
