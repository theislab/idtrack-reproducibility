"""The steps of the connected experiment, its headline tables and its sources (docs/reproduce.md; the spine,
`experiments/spine.py`). Cores, memory and time limits: by the rule of docs/reproduce.md ("The steps"), at least the
measured peak plus a quarter and 2.5 times the longest complete run, at least half an hour (`measured` names the run and
its date). The steps that fetch append to one store's index (`raw/SOURCES.tsv`), so they run one after another, one
organism at a time; the computing steps of the pilot ran in one interactive allocation, timed by their logs, with every
step under 5 GB (docs/experiments/connected.md and the pilot's report). `deleted` looks the census's UniProt accessions
up in UniProt's list of deleted TrEMBL entries once for both organisms (`truth` reads it); `fetch_support` fetches the
CCLE, DepMap and GEO files that the steps of the pairs and `kinds` read, last in the chain of the store's fetches."""
from idtrack_reproducibility.experiments.spine import Step
from idtrack_reproducibility.target import TARGET

ORGANISMS = ("homo_sapiens", "mus_musculus")
_PEAK = "every step of the pilot under 5 GB, not measured apart"
_REHEARSAL = "the rehearsal at the target release with IDTrack 0.2.0 (2026-12-05)"
_FETCHED_UNIPROT = "fetch_uniprot_homo_sapiens", "fetch_uniprot_mus_musculus"
_FETCHED_REFSEQ = "fetch_refseq_homo_sapiens", "fetch_refseq_mus_musculus"
# The sealed twins of the score's summaries: the rows of IDTrack's routes on the sealed half and both
_SCORE_TWINS = tuple(f"derived/score/{t}_{{organism}}_idtrack-{{label}}_sealed.tsv"
                     for t in ("summary", "summary_by_era", "summary_by_record", "second_reading"))

STEPS = [
    Step("fetch", ".fetch", "the target release's translations (pep.all) of both organisms, with each folder's "
         "CHECKSUMS", args=ORGANISMS,
         writes=(f"raw/ensembl/release-{TARGET}/fasta/homo_sapiens/pep/Homo_sapiens.GRCh38.pep.all.fa.gz",
                 f"raw/ensembl/release-{TARGET}/fasta/homo_sapiens/pep/CHECKSUMS",
                 f"raw/ensembl/release-{TARGET}/fasta/mus_musculus/pep/Mus_musculus.GRCm39.pep.all.fa.gz",
                 f"raw/ensembl/release-{TARGET}/fasta/mus_musculus/pep/CHECKSUMS"),
         fetches=True, memory_gb=1.5, hours=0.5,
         measured="the store's index: 4 requests, 31 MB in 3 s; a run of 10 s ended under a limit of 1 GB, measured "
                  "2026-12-05 (the store's fetch runs of 2026-11-30: 0.53 GB at most)"),
    Step("census", ".census", "every identifier of the five databases the graph holds, its releases and last genes",
         args=("{organism}", "{graph}"), organisms=ORGANISMS, writes=("derived/census/{organism}.tsv.gz",),
         package=True, env="idtrack", memory_gb=7, hours=0.5,
         measured=f"106 s human, 60 s mouse (the pilot's logs; the graph loaded in 5 s, 1.6 GB); {_PEAK}"),
    Step("answers", ".answers", "IDTrack's answers for the units, recorded links only and inferred",
         args=("{organism}", "{graph}", "{label}"), organisms=ORGANISMS,
         writes=("derived/answers/{label}/{organism}.tsv.gz",), after=("census",), package=True,
         env="idtrack", memory_gb=7, hours=0.9,
         measured=f"{_REHEARSAL}: 15:52 minutes human, 4.97 GB at most; 7:38 minutes mouse, 3.02 GB"
                  "; the longest complete run 20:19 minutes, measured 2026-12-07"),
    Step("answers_controls", ".answers", "IDTrack's answers at the target for what the last release's table attaches",
         args=("{organism}", "{graph}", "{label}", "--controls"), organisms=ORGANISMS,
         writes=("derived/answers/{label}/controls_{organism}.tsv.gz",), after=("census",), package=True,
         env="idtrack", memory_gb=7, hours=1,
         measured=f"{_REHEARSAL}: 18:00 minutes human, 4.73 GB at most; 8:13 minutes mouse, 2.84 GB"
                  "; the longest complete run 23:22 minutes, measured 2026-12-07"),
    Step("deleted", ".deleted", "the census's UniProt accessions looked up in UniProt's list of deleted TrEMBL entries",
         writes=("derived/truth/uniprot_all_ids.txt", "derived/truth/delac_tr_hits.txt"), after=("census",),
         memory_gb=1, hours=0.5, reads=("truth/_shared/uniprot/delac_tr.txt.gz",),
         measured="under a minute on the login node (both organisms' censuses, the 1.3 GB list read once); "
                  "memory not measured apart"),
    Step("truth", ".truth", "the record truth: UniProt's secondary and deleted lists, NCBI's history, RefSeq 238",
         args=("{organism}",), organisms=ORGANISMS, writes=("derived/truth/record_{organism}.tsv.gz",),
         after=("census", "deleted"), memory_gb=9, hours=0.5,
         reads=("truth/_shared/uniprot", "truth/{organism}/uniprot", "truth/{organism}/ncbi",
                "truth/{organism}/refseq"),
         measured="about a minute per organism (the pilot's report); every step of the pilot under 5 GB; a run of 22 "
                  "s ended under a limit of 7 GB, measured 2026-12-07"),
    Step("fetch_uniprot_homo_sapiens", ".sequence", "UniProt's current human entries; UniSave for a sample",
         args=("fetch_uniprot", "homo_sapiens"),
         writes=("raw/uniprot/proteome/homo_sapiens_current.fasta.gz", "raw/uniprot/unisave"),
         after=("fetch", "truth"), fetches=True, memory_gb=1.5, hours=1.1,
         measured="the pilot's UniProt fetch of 2026-11-30 (stopped once and resumed): 1,441 requests, 77 MB in 30.5 "
                  "minutes by the store's index; 0.53 GB at most; a run of 7 s ended under a limit of 1 GB, measured "
                  "2026-12-05"),
    Step("fetch_uniprot_mus_musculus", ".sequence", "UniProt's current mouse entries; UniSave for a sample",
         args=("fetch_uniprot", "mus_musculus"),
         writes=("raw/uniprot/proteome/mus_musculus_current.fasta.gz", "raw/uniprot/unisave"),
         after=("fetch_uniprot_homo_sapiens", "truth"), fetches=True, memory_gb=1.5, hours=0.7,
         measured="the pilot's UniProt fetch of 2026-11-30: 1,025 requests, 56 MB in 18:20 minutes by the store's "
                  "index; 0.39 GB at most; a run of 3 s ended under a limit of 1 GB, measured 2026-12-05"),
    Step("fetch_refseq_homo_sapiens", ".sequence", "NCBI's summaries of the human RefSeq units; a sample's sequences",
         args=("fetch_refseq", "homo_sapiens"), writes=("raw/ncbi/esummary", "raw/ncbi/efetch"),
         after=("fetch_uniprot_mus_musculus", "truth"), fetches=True, memory_gb=1, hours=0.8,
         measured="the pilot's RefSeq fetch of 2026-11-30: 375 requests, 63 MB in 21:17 minutes by the store's "
                  "index; 0.40 GB at most"),
    Step("fetch_refseq_mus_musculus", ".sequence", "NCBI's summaries of the mouse RefSeq units; a sample's sequences",
         args=("fetch_refseq", "mus_musculus"), writes=("raw/ncbi/esummary", "raw/ncbi/efetch"),
         after=("fetch_refseq_homo_sapiens", "truth"), fetches=True, memory_gb=1.5, hours=0.6,
         measured="the pilot's RefSeq fetch of 2026-11-30: 294 requests, 50 MB in 14:57 minutes by the store's "
                  "index; 0.40 GB at most; a run of 13:49 minutes ended under a limit of 1 GB, measured 2026-12-05; "
                  "the longest complete run 13:49 minutes, measured 2026-12-05"),
    Step("match", ".sequence", "the sequence truth: an identical translation of the target, else DIAMOND's best hits",
         args=("match", "{organism}"), organisms=ORGANISMS,
         writes=("derived/truth/sequence_{organism}.tsv.gz", "derived/sequence/{organism}/pep_target.dmnd"),
         after=("truth", "fetch") + _FETCHED_UNIPROT + _FETCHED_REFSEQ, cores=8, env="exp_connected",
         memory_gb=9, hours=0.8, measured=f"{_REHEARSAL}, on 8 threads: 14:23 and 16:24 minutes human, 4.75 GB at "
                                           "most; 7:43 minutes mouse, 3.51 GB"
                                          "; a run of 18:16 minutes ended under a limit of 7 GB, measured "
                                          "2026-12-07; the longest complete run 18:15 minutes, measured 2026-12-07"),
    Step("place", ".place", "the truth by place for NCBI gene ids: the target release's genes over NCBI's span",
         args=("{organism}",), organisms=ORGANISMS, writes=("derived/truth/place_{organism}.tsv.gz",),
         after=("truth",), memory_gb=9, hours=0.5, reads=("truth/{organism}/ncbi", "truth/{organism}/gtf"),
         measured="about 2 minutes (the pilot's report); every step of the pilot under 5 GB; a run of 12 s ended "
                  "under a limit of 7 GB, measured 2026-12-07"),
    Step("score", ".score", "every route's class per unit, the summaries with intervals, the second readings",
         args=("{organism}", "{label}"), organisms=ORGANISMS,
         writes=("derived/score/answers_{organism}_idtrack-{label}.tsv.gz",
                 "derived/score/units_{organism}_idtrack-{label}.tsv.gz",
                 "derived/score/summary_{organism}_idtrack-{label}.tsv",
                 "derived/score/summary_by_era_{organism}_idtrack-{label}.tsv",
                 "derived/score/summary_by_record_{organism}_idtrack-{label}.tsv",
                 "derived/score/crossing_{organism}.tsv",
                 "derived/score/second_reading_{organism}_idtrack-{label}.tsv") + _SCORE_TWINS,
         after=("census", "truth", "match", "place", "answers"), package=True, memory_gb=7, hours=0.5,
         reads=(f"truth/{{organism}}/biomart/{TARGET}", "truth/{organism}/gtf", "truth/{organism}/core"),
         measured=f"about a minute, the walk 22 s to load and 3.6 GB (the pilot's report); {_PEAK}"),
    Step("paired", ".paired", "IDTrack's routes less each route compared with them, paired, from the scored units",
         args=("{organism}", "{label}"), organisms=ORGANISMS,
         writes=("derived/score/paired_{organism}_idtrack-{label}.tsv",
                 "derived/score/paired_{organism}_idtrack-{label}_sealed.tsv"),
         after=("score",), package=True, memory_gb=2, hours=0.5,
         measured="not measured apart: a reading of the scored units and 1,000 draws per cell, under a minute"),
    Step("controls", ".controls", "the negative controls: IDTrack at the target against the last release's own table",
         args=("{organism}", "{label}"), organisms=ORGANISMS,
         writes=("derived/controls/{label}/differences_{organism}.tsv.gz",
                 "derived/controls/{label}/counts_{organism}.tsv",
                 "derived/controls/{label}/counts_{organism}_sealed.tsv"),
         after=("answers_controls",), package=True, memory_gb=7, hours=0.5,
         reads=(f"truth/{{organism}}/biomart/{TARGET}",), measured=f"not measured apart; {_PEAK}"),
    Step("services_homo_sapiens", ".services", "UniProt's ID mapping asked for a seeded sample of human units",
         args=("homo_sapiens",),
         writes=("raw/uniprot/idmapping", "derived/services/uniprot_idmapping_homo_sapiens.tsv.gz"),
         after=("truth", "fetch_refseq_mus_musculus"), fetches=True, memory_gb=9, hours=0.5,
         measured="19 requests in 1.4 minutes by the store's index; every step of the pilot under 5 GB; a run of 21 "
                  "s ended under a limit of 7 GB, measured 2026-12-05"),
    Step("services_mus_musculus", ".services", "UniProt's ID mapping asked for a seeded sample of mouse units",
         args=("mus_musculus",),
         writes=("raw/uniprot/idmapping", "derived/services/uniprot_idmapping_mus_musculus.tsv.gz"),
         after=("truth", "services_homo_sapiens"), fetches=True, memory_gb=9, hours=0.5,
         measured="16 requests in 1.2 minutes by the store's index; every step of the pilot under 5 GB; a run of 12 "
                  "s ended under a limit of 7 GB, measured 2026-12-05"),
    Step("fetch_support", ".fetch", "the CCLE proteomics table, DepMap 24Q4's model, RNA and guide tables, the "
                                     "portal's listing, figshare's records, GEO's annotation of GPL570",
         args=("support",), writes=("raw/ccle/depmap_24q4/OmicsExpressionProteinCodingGenesTPMLogp1.csv",
                                    "raw/ccle/gygi/protein_quant_current_normalized.csv.gz",
                                    "raw/geo/GPL570/GPL570.annot.gz"),
         after=("services_mus_musculus",), fetches=True, memory_gb=1.5, hours=0.5,
         measured="the pilot's fetches of these nine files (the store's index); a run of 7 s ended under a limit of "
                  "1 GB, measured 2026-12-05"),
    Step("annotators", ".annotators", "where NCBI's and Ensembl's tables between gene ids differ, judged by place",
         args=("{organism}",), organisms=("homo_sapiens",), writes=("derived/annotators/{organism}.tsv.gz",),
         memory_gb=9, hours=0.5,
         reads=("truth/{organism}/ncbi", f"truth/{{organism}}/biomart/{TARGET}", "truth/{organism}/gtf"),
         measured="about 2 minutes (the pilot's report); every step of the pilot under 5 GB; a run of 10 s ended "
                  "under a limit of 7 GB, measured 2026-12-07"),
    Step("pairs_answers", ".pairs", "IDTrack's answers for the CCLE proteomics accessions and DepMap's gene ids",
         args=("answers", "{graph:homo_sapiens}", "{label}"), writes=("derived/pairs/idtrack_{label}.tsv.gz",),
         package=True,
         after=("fetch_support",),
         env="idtrack", memory_gb=7, hours=0.5,
         measured=f"the three steps of the pairs under 5 minutes (the pilot's report); {_PEAK}"),
    Step("pairs_paralogues", ".pairs", "each CCLE protein's closest paralogue among the target's genes (DIAMOND)",
         args=("paralogues",),
         writes=("derived/pairs/paralogues.tsv.gz", "derived/pairs/diamond/proteins.fa",
                 "derived/pairs/diamond/hits.tsv"),
         after=("fetch", "fetch_uniprot_homo_sapiens", "match", "fetch_support"), cores=8, env="exp_connected",
         memory_gb=7,
         hours=0.5, measured=f"the three steps of the pairs under 5 minutes (the pilot's report); {_PEAK}"),
    Step("pairs_support", ".pairs", "the protein-RNA support of each route's pairs: agreed, paralogue null, bounds",
         args=("support", "{label}"),
         writes=("derived/pairs/pairs_{label}.tsv.gz", "derived/pairs/references_{label}.tsv.gz",
                 "derived/pairs/references_{label}_sealed.tsv.gz", "derived/pairs/support_{label}.tsv",
                 "derived/pairs/support_{label}_sealed.tsv"),
         after=("pairs_answers", "pairs_paralogues"), package=True, memory_gb=7, hours=0.5,
         reads=("truth/homo_sapiens/uniprot", f"truth/homo_sapiens/biomart/{TARGET}"),
         measured=f"the three steps of the pairs under 5 minutes (the pilot's report); {_PEAK}"),
    Step("kinds", ".kinds", "the identifier strings of six public tables, classed by scheme and looked up in the graph",
         args=("{graph:homo_sapiens}",), writes=("derived/kinds/kinds.tsv", "derived/kinds/strings_*.tsv.gz"),
         after=("fetch_support",),
         package=True, env="idtrack", memory_gb=7, hours=0.5,
         measured=f"under a minute (its log written 42 s after its last table was fetched); {_PEAK}"),
]

# The headline tables: copied into results/experiments/connected/ by `idtrack-repro experiments publish`.
PUBLISH = [f"derived/score/{t}_{o}_idtrack-{{label}}.tsv" for o in ORGANISMS
           for t in ("summary", "summary_by_era", "summary_by_record", "second_reading", "paired")] \
    + [f"derived/score/crossing_{o}.tsv" for o in ORGANISMS] \
    + [f"derived/controls/{{label}}/counts_{o}.tsv" for o in ORGANISMS] \
    + [f"derived/services/uniprot_idmapping_{o}.tsv.gz" for o in ORGANISMS] \
    + ["derived/pairs/support_{label}.tsv", "derived/kinds/kinds.tsv"]

# The published tables that measure the data over both halves with the package as the instrument (docs/fold.md, "Which
# half each stated number reads", point 4): the truths crossed and UniProt's service, on units the census draws from
# IDTrack's graph, and the kinds of the public tables' strings looked up in the graph. No answer of IDTrack is read.
INSTRUMENT = tuple(f"derived/score/crossing_{o}.tsv" for o in ORGANISMS) \
    + tuple(f"derived/services/uniprot_idmapping_{o}.tsv.gz" for o in ORGANISMS) + ("derived/kinds/kinds.tsv",)

# IDTrack's outcomes on the sealed half of the fold, written by the steps and read by no published table until the
# fold is opened (`idtrack-repro experiments publish --sealed`; docs/reproduce.md, "The sealed half").
SEALED = {
    "derived/score/answers_{organism}_idtrack-{label}.tsv.gz": "every unit's answer and class under every route",
    "derived/score/units_{organism}_idtrack-{label}.tsv.gz": "every unit with its truth and every route's class",
    "derived/controls/{label}/differences_{organism}.tsv.gz": "every unit where IDTrack at the target differs from the last release's table",
    "derived/pairs/pairs_{label}.tsv.gz": "every protein-mRNA pair each route makes, with its support",
    "derived/score/summary_{organism}_idtrack-{label}_sealed.tsv":
        "the summary's sealed half and both halves, IDTrack's routes and the routes compared with them",
    "derived/score/summary_by_era_{organism}_idtrack-{label}_sealed.tsv":
        "the summary by era's sealed half and both halves",
    "derived/score/summary_by_record_{organism}_idtrack-{label}_sealed.tsv":
        "the summary by record status and truth's sealed half and both halves",
    "derived/score/second_reading_{organism}_idtrack-{label}_sealed.tsv":
        "the second readings' sealed half and both halves",
    "derived/score/paired_{organism}_idtrack-{label}_sealed.tsv":
        "IDTrack's routes less the routes compared with them, paired, on the sealed half and both halves",
    "derived/controls/{label}/counts_{organism}_sealed.tsv": "the negative controls' counts on the sealed half and both",
    "derived/pairs/support_{label}_sealed.tsv": "the support of each route's private pairs on the sealed half and both",
    "derived/pairs/references_{label}_sealed.tsv.gz":
        "the references of the pairs (agreed, paralogue null, random) drawn within the sealed half and within both",
}

# The sealed files that are records, line by line (one row per unit, line, gene, cell or question): the opening
# keeps each in the data root and records it by its size and SHA-256; every other sealed file is a table that the
# opening publishes into the repository (docs/reproduce.md, "The sealed half").
SEALED_RECORDS = ("derived/score/answers_{organism}_idtrack-{label}.tsv.gz",
                  "derived/score/units_{organism}_idtrack-{label}.tsv.gz",
                  "derived/controls/{label}/differences_{organism}.tsv.gz", "derived/pairs/pairs_{label}.tsv.gz",
                  "derived/pairs/references_{label}_sealed.tsv.gz")

ENVIRONMENTS = {"exp_connected": "environments/exp_connected.yml"}

# Modules with a `__main__` that no step runs itself: {module: what runs it}.
HELPERS = {}

# The store of record (raw/ 0.85 GB), the files the target release adds (0.18 GB) and the derived tables (0.63 GB),
# as measured at the target release (2026-12-05).
DISK_GB = 1.7

# The store's index: a table of rows (experiments/sources.py).
STORE_INDEX = ("SOURCES.tsv",)

# (pattern of a stored path, source, reproducible, why): the first that matches (experiments/sources.py).
SOURCES = [
    ("*.failed-*", "a failed attempt, kept under its own name", "stored", "a refusal or error of the day it was asked"),
    ("ensembl/release-*/*", "Ensembl's FTP site: a release's translations and CHECKSUMS", "exact",
     "an archived release"),
    ("uniprot/proteome/*", "UniProt's REST: the organism's current entries (FASTA stream)", "stored",
     "the current entries change with every UniProt release"),
    ("uniprot/unisave/*", "UniProt's UniSave: an entry's versions", "stored",
     "a live service's answer; an entry still alive gains versions"),
    ("uniprot/idmapping/*", "UniProt's ID mapping: a job's run, status and results", "stored",
     "a live service's answer of a day, under a job id it gives"),
    ("uniprot/tests/*", "UniProt's REST: trial requests of UniParc and UniSave", "stored",
     "live services' answers of a day; no step reads them"),
    ("ncbi/esummary/*", "NCBI's E-utilities: summaries of RefSeq protein records", "stored",
     "a record's status and comment change"),
    ("ncbi/efetch/*", "NCBI's E-utilities: sequences of RefSeq protein records", "stored",
     "a live service's answer of a day; a record can be suppressed or removed"),
    ("ncbi/tests/*", "NCBI's E-utilities: trial requests", "stored",
     "a live service's answer of a day; no step reads them"),
    ("ccle/gygi/*", "the CCLE proteomics table of the Gygi lab's site", "stored",
     "a file named current, served at the same address"),
    ("ccle/depmap/*", "the DepMap portal's listing of its downloads", "stored", "a listing that gains releases"),
    ("ccle/figshare/*", "figshare's API: the search for DepMap's releases and the files of 24Q4", "stored",
     "a search and an API's answer of a day"),
    ("ccle/depmap_24q4/*", "figshare: DepMap Public 24Q4's files, by file id", "exact",
     "a published file, its md5 recorded by figshare"),
    ("geo/*", "NCBI GEO's platform annotation of GPL570", "stored",
     "an annotation file regenerated from NCBI's current gene records"),
]
