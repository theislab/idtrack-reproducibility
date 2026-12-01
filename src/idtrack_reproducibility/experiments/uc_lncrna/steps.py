"""The steps of the lncRNA literature experiment, its headline tables and its sources (docs/experiments/uc_lncrna.md,
"How to run"). Cores, memory and time limits: the measured peak plus a quarter, and twice the measured time, at least
half an hour (`measured` names the run). The fetching steps append to one index of the store (`raw/index.jsonl`), so
they run one after another. Every step but `answers` and the steps after it is independent of IDTrack.

`imports` moves into the store the files that earlier studies fetched (Europe PMC's two searches, Ensembl 115's
transcript sequences, the hub's gene map of GENCODE 36), with their first fetch's record; where those studies'
folders are not at hand, it fetches Ensembl's and the hub's files from their addresses (archived files, the same
bytes again), and the search pages, a search's answer of its day, come only from the mirror of the stores (the
committed manifest `fetched.tsv` holds their addresses and checksums).

Two tables of this package are read by hand from stored texts and are inputs, not outputs: `methods_reading.tsv`
(the second reading of the methods of the seeded sample that `readings export` writes) and `published.tsv` (the
published hazard ratio of each chosen signature). No module makes them; `readings agree` and `report` read them."""
from idtrack_reproducibility.experiments.spine import Step

_PILOT = "the pilot's run on the open half (login node, 2026-11-30)"

STEPS = [
    Step("imports", ".fetch", "the files earlier studies fetched, moved in with their records",
         args=("imports",),
         writes=("raw/epmc/search/rp_p000.json", "raw/epmc/search/acc_p000.json",
                 "raw/ensembl/release-115/Homo_sapiens.GRCh38.cdna.all.fa.gz",
                 "raw/ensembl/release-115/Homo_sapiens.GRCh38.ncrna.fa.gz",
                 "raw/xena/gencode.v36.annotation.gtf.gene.probemap"),
         fetches=True, memory_gb=1, hours=0.5, measured=f"{_PILOT}: 13 files, 210 MB, under a minute"),
    Step("papers", ".papers", "the papers whose title or abstract names a gene by a clone or accession name, with the fold",
         writes=("tables/papers.tsv", "tables/abstract_names.tsv"), after=("imports",), memory_gb=1, hours=0.5,
         measured=f"{_PILOT}: 10 s, 0.3 GB"),
    Step("fulltext_fetch", ".fetch", "the open-access full texts of both halves (NCBI's E-utilities, forty a request)",
         args=("fulltext", "--half", "both"), writes=("raw/ncbi/pmc/*.xml",), after=("papers",), fetches=True,
         memory_gb=1, hours=1, measured=f"{_PILOT}: 44 requests, 204 MB, 6 minutes"),
    Step("fulltext", ".fulltext", "names, printed ids, primers, statements and coefficients read from the open half's texts",
         args=("--half", "open"),
         writes=("tables/text_names.tsv", "tables/printed_ids.tsv", "tables/primers.tsv", "tables/statements.tsv",
                 "tables/coefficients.tsv", "tables/texts.tsv"),
         after=("fulltext_fetch",), memory_gb=1, hours=0.5, measured=f"{_PILOT}: 24 s, 0.4 GB"),
    Step("primers", ".primers", "each primer pair matched exactly to Ensembl 115's transcripts",
         writes=("tables/primer_genes.tsv", "tables/primer_hits.tsv.gz"), after=("fulltext",), memory_gb=1.5,
         hours=0.5, reads=("truth/homo_sapiens/gtf",), measured=f"{_PILOT}: 525 s, 1.10 GB"),
    Step("truth", ".truth", "the questions with the papers' two truths, the controls, the stated releases",
         writes=("tables/questions.tsv", "tables/controls.tsv", "tables/statements_by_paper.tsv"),
         after=("primers",), memory_gb=6, hours=0.5,
         reads=("truth/homo_sapiens/gtf", "truth/homo_sapiens/core", "truth/homo_sapiens/hgnc",
                "families/d/inputs/ensembl_releases.tsv", "families/d/inputs/ensembl_gtf_dates.tsv"),
         measured=f"{_PILOT}: 39 s, 4.79 GB"),
    Step("routes", ".routes", "today's tables, the archive tables and the record walked: every route but IDTrack",
         writes=("routes/answers.tsv", "routes/readings.tsv", "routes/by_hand.tsv"), after=("truth",), memory_gb=8,
         hours=0.5, reads=("truth/homo_sapiens/gtf", "truth/homo_sapiens/core", "truth/homo_sapiens/hgnc",
                           "truth/homo_sapiens/ncbi"), measured=f"{_PILOT}: 75 s, 6.31 GB"),
    Step("answers", ".answers", "IDTrack's answers: undated, recorded links only, self-dated, given the release",
         args=("--graph", "{graph:homo_sapiens}", "--label", "{label}"),
         writes=("answers/{label}/answers.tsv", "answers/{label}/manifest.json"), after=("truth",), package=True,
         env="idtrack", memory_gb=3, hours=0.5, measured=f"{_PILOT}: 27 s, 2.34 GB (18,885 answers in 17 s)"),
    Step("score", ".score", "every route against the papers' truths, on the open half",
         args=("--label", "{label}"),
         writes=("scores/{label}/lines.tsv", "scores/{label}/rates.tsv", "scores/{label}/paired.tsv",
                 "scores/{label}/coverage.tsv"), after=("routes", "answers"), package=True, memory_gb=1, hours=0.5,
         measured=f"{_PILOT}: 69 s, 0.07 GB"),
    Step("signature_choice", ".signatures", "the signatures chosen by rule, with their terms",
         args=("choose",), writes=("tables/signature_choice.tsv", "tables/signature_terms.tsv",
                                   "tables/signature_candidates.tsv"),
         after=("truth",), memory_gb=4, hours=0.5, measured=f"{_PILOT}: 40 s, 3 GB"),
    Step("cohorts", ".fetch", "the hub's FPKM matrix and survival table of each chosen signature's TCGA project",
         args=("cohorts",), writes=("raw/xena/TCGA-*.star_fpkm.tsv.gz", "raw/xena/TCGA-*.survival.tsv.gz"),
         after=("signature_choice",), fetches=True, memory_gb=1, hours=1,
         measured=f"{_PILOT}: 18 files, 1.07 GB, 4 minutes"),
    Step("signature_routes", ".signatures", "each term read by every route but IDTrack, to GENCODE 36",
         args=("routes",), writes=("signatures/routes.tsv", "signatures/questions.tsv"), after=("signature_choice",),
         memory_gb=6, hours=0.5, measured=f"{_PILOT}: 37 s, 4.10 GB"),
    Step("signature_answers", ".answers", "IDTrack's answers to the terms, to release 102 (the matrix's annotation)",
         args=("--graph", "{graph:homo_sapiens}", "--label", "{label}", "--target", "102", "--questions",
               "{root}/signatures/questions.tsv", "--out", "{root}/signatures/{label}/idtrack.tsv"),
         writes=("signatures/{label}/idtrack.tsv",), after=("signature_routes",), package=True, env="idtrack",
         memory_gb=3, hours=0.5, measured=f"{_PILOT}: 25 s, 2.3 GB"),
    Step("signature_scores", ".signatures", "each signature computed again by every route, with its survival association",
         args=("compute", "--label", "{label}"), writes=("signatures/{label}/scores.tsv",),
         after=("signature_answers", "cohorts"), package=True, memory_gb=2, hours=0.5,
         measured=f"{_PILOT}: 42 s, 0.10 GB"),
    Step("readings_export", ".readings", "the texts the readers read: the seeded sample's methods, the signatures' papers",
         args=("export",), writes=("readings/methods/*.txt", "readings/signatures/*.txt"),
         after=("signature_choice",), memory_gb=1, hours=0.5, measured=f"{_PILOT}: 20 s, 0.4 GB"),
    Step("readings_agree", ".readings", "the two readings of the methods compared",
         args=("agree",), writes=("tables/methods_agreement.tsv",), after=("truth",), memory_gb=1, hours=0.5,
         measured=f"{_PILOT}: 1 s"),
    Step("report", ".report", "the headline tables of the experiment",
         args=("--label", "{label}"), writes=("scores/{label}/headline.tsv", "scores/{label}/cases.tsv",
                                             "scores/{label}/dated.tsv", "scores/{label}/dated_crossed.tsv",
                                             "signatures/{label}/headline.tsv"),
         after=("score", "signature_scores", "readings_agree"), package=True, memory_gb=1, hours=0.5,
         measured="5 s with the dated readings (idtrack_ms_values1_lncreport)"),
]

# Tables of this package read by hand from stored texts: inputs of the steps, made by no step.
INPUTS = {
    "methods_reading.tsv": "the second reading of the methods of the seeded sample (`readings export` writes the texts); "
                           "read by `readings agree`",
    "published.tsv": "the published hazard ratio of each chosen signature, read from its paper; read by `report`",
}

ENVIRONMENTS = {}

# The store of record and the derived tables, as measured (1.4 GB in all).
DISK_GB = 1.4

PUBLISH = ("scores/{label}/headline.tsv", "scores/{label}/rates.tsv", "scores/{label}/dated.tsv",
           "scores/{label}/dated_crossed.tsv", "signatures/{label}/headline.tsv")

SOURCES = [
    ("epmc/search/*", "Europe PMC's search service (two queries, cursor pages)", "stored",
     "a search of a growing literature: the same query returns more articles later"),
    ("epmc/fulltext/*", "Europe PMC's full-text service", "stored", "a publisher may correct an article"),
    ("ncbi/pmc/*", "NCBI's E-utilities, PubMed Central's full texts", "stored",
     "a publisher may correct an article; a batch's answer is of its day"),
    ("ensembl/release-115/*", "Ensembl's FTP site, release 115", "exact", "an archived release"),
    ("xena/gencode.v36*", "UCSC Xena's GDC hub", "exact", "the hub's gene map of GENCODE 36"),
    ("xena/TCGA-*", "UCSC Xena's GDC hub", "stored", "the hub may rebuild a matrix at the same address"),
    ("*.failed-*", "a failed or refused request", "stored", "kept as answered"),
]
