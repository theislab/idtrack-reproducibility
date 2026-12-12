"""The steps of the lncRNA literature experiment, its headline tables and its sources (docs/experiments/uc_lncrna.md,
"How to run"). Cores, memory and time limits: by the rule of docs/reproduce.md ("The steps"), at least the measured peak
plus a quarter and 2.5 times the longest complete run, at least half an hour (`measured` names the run and its date).
The fetching steps append to one index of the store (`raw/index.jsonl`), so they run one after another. The steps marked
`package` read IDTrack's answers; every other step is independent of IDTrack.

`imports` moves into the store the files that earlier studies fetched (Europe PMC's two searches, the target
release's transcript sequences, the hub's gene map of GENCODE 36), with their first fetch's record; where those
studies' folders are not at hand, it fetches Ensembl's and the hub's files from their addresses (archived files, the
same bytes again), and the search pages, a search's answer of its day, come only from the mirror of the stores (the
committed manifest `fetched.tsv` holds their addresses and checksums).

Two tables of this package are read by hand from stored texts and are inputs, not outputs: `methods_reading.tsv`
(the second reading of the methods of the seeded sample that `readings export` writes) and `published.tsv` (the
published hazard ratio of each chosen signature). No module makes them; `readings agree` and `report` read them."""
from idtrack_reproducibility.experiments.spine import Step
from idtrack_reproducibility.experiments.uc_lncrna.paths import FASTAS

DATES = ("families/d/inputs/ensembl_releases.tsv", "families/d/inputs/ensembl_gtf_dates.tsv")
"""Ensembl's release dates (the data root's family D inputs), which `signature_routes` and
`signature_routes_sealed` read (`names.release_dates`)."""
_PILOT = "the pilot's run on the open half (login node, 2026-11-30)"
_REHEARSAL = "the rehearsal at the target release (2026-12-05)"

STEPS = [
    Step("imports", ".fetch", "the files earlier studies fetched, moved in with their records",
         args=("imports",),
         writes=("raw/epmc/search/rp_p000.json", "raw/epmc/search/acc_p000.json",
                 f"raw/{FASTAS[0]}", f"raw/{FASTAS[1]}",
                 "raw/xena/gencode.v36.annotation.gtf.gene.probemap"),
         fetches=True, memory_gb=1.5, hours=0.5, measured=f"{_PILOT}: 13 files, 210 MB, under a minute"
                                                        "; a run of 7 s ended under a limit of 1 GB, measured "
                                                        "2026-12-05"),
    Step("papers", ".papers", "the papers whose title or abstract names a gene by a clone or accession name, with the fold",
         writes=("tables/papers.tsv", "tables/abstract_names.tsv"), after=("imports",), memory_gb=1.5, hours=0.5,
         measured=f"{_PILOT}: 10 s, 0.3 GB"
                  "; a run of 4 s ended under a limit of 1 GB, measured 2026-12-07"),
    Step("fulltext_fetch", ".fetch", "the open-access full texts of both halves (NCBI's E-utilities, forty a request)",
         args=("fulltext", "--half", "both"), writes=("raw/ncbi/pmc/*.xml",), after=("papers",), fetches=True,
         memory_gb=1.5, hours=1, measured=f"{_PILOT}: 44 requests, 204 MB, 6 minutes"
                                        "; a run of 9 s ended under a limit of 1 GB, measured 2026-12-05"),
    Step("fulltext", ".fulltext", "names, printed ids, primers, statements and coefficients read from the open half's texts",
         args=("--half", "open"),
         writes=("tables/text_names.tsv", "tables/printed_ids.tsv", "tables/primers.tsv", "tables/statements.tsv",
                 "tables/coefficients.tsv", "tables/texts.tsv"),
         after=("fulltext_fetch",), memory_gb=1, hours=0.5, measured=f"{_PILOT}: 24 s, 0.4 GB"),
    Step("fulltext_sealed", ".fulltext", "the same read from the sealed half's texts", args=("--half", "sealed"),
         writes=("tables/text_names_sealed.tsv", "tables/printed_ids_sealed.tsv", "tables/primers_sealed.tsv",
                 "tables/statements_sealed.tsv", "tables/coefficients_sealed.tsv", "tables/texts_sealed.tsv"),
         after=("fulltext_fetch",), memory_gb=1, hours=0.5,
         measured="the sealed half's 875 texts: 23 s, 0.08 GB at most (login node, 2026-12-05)"),
    Step("primers", ".primers", "each primer pair matched exactly to the target release's transcripts",
         writes=("tables/primer_genes.tsv", "tables/primer_hits.tsv.gz"), after=("fulltext",), memory_gb=2.5,
         hours=0.6, reads=("truth/homo_sapiens/gtf",), force="--force",
         measured=f"{_PILOT}: 525 s, 1.10 GB; {_REHEARSAL}: 10:27 minutes, 1.61 GB at most"
                  "; the longest complete run 12:16 minutes, measured 2026-12-08"),
    Step("primers_sealed", ".primers", "the sealed half's primer pairs matched the same way", args=("--half", "sealed"),
         writes=("tables/primer_genes_sealed.tsv", "tables/primer_hits_sealed.tsv.gz"), after=("fulltext_sealed",),
         memory_gb=2.5, hours=0.6, reads=("truth/homo_sapiens/gtf",), force="--force",
         measured=f"{_PILOT}, the open half's primers: 525 s, 1.10 GB; {_REHEARSAL}: 12:00 minutes, 1.61 GB at most"
                  "; the longest complete run 12:54 minutes, measured 2026-12-07"),
    Step("truth", ".truth", "the questions of both halves with the papers' two truths, the controls, the stated "
                            "releases",
         writes=("tables/questions.tsv", "tables/controls.tsv", "tables/statements_by_paper.tsv"),
         after=("primers", "primers_sealed"), memory_gb=9, hours=0.5,
         reads=("truth/homo_sapiens/gtf", "truth/homo_sapiens/core", "truth/homo_sapiens/hgnc",
                "families/d/inputs/ensembl_releases.tsv", "families/d/inputs/ensembl_gtf_dates.tsv"),
         measured=f"{_PILOT}: 39 s, 4.79 GB; both halves (the sealed half's texts read, its primers not yet "
                  "matched): 50 s, 5.4 GB at most (login node, 2026-12-05)"
                  "; a run of 55 s ended under a limit of 7 GB, measured 2026-12-07"),
    Step("routes", ".routes", "today's tables, the archive tables and the record walked: every route but IDTrack",
         writes=("routes/answers.tsv", "routes/readings.tsv", "routes/by_hand.tsv"), after=("truth",), memory_gb=13,
         hours=0.5, reads=("truth/homo_sapiens/gtf", "truth/homo_sapiens/core", "truth/homo_sapiens/hgnc",
                           "truth/homo_sapiens/ncbi"),
         measured="the pilot's run on the open half (login node, 2026-11-30): 75 s, 6.31 GB; both halves' names: a "
                  "run of 1:24 minutes ended under a limit of 10 GB, measured 2026-12-07 (the memory limit raised "
                  "for them)"),
    Step("answers", ".answers", "IDTrack's answers: undated, recorded links only, self-dated, given the release",
         args=("--graph", "{graph:homo_sapiens}", "--label", "{label}"),
         writes=("answers/{label}/answers.tsv", "answers/{label}/manifest.json"), after=("truth",), package=True,
         env="idtrack", memory_gb=3, hours=0.5,
         measured=f"{_PILOT}: 27 s, 2.34 GB (18,885 answers in 17 s); both halves ask about twice as many"),
    Step("score", ".score", "every route against the papers' truths, for the open half, the sealed half and both",
         args=("--label", "{label}"),
         writes=("scores/{label}/lines.tsv", "scores/{label}/rates.tsv", "scores/{label}/paired.tsv",
                 "scores/{label}/coverage.tsv", "scores/{label}/rates_sealed.tsv", "scores/{label}/paired_sealed.tsv",
                 "scores/{label}/coverage_sealed.tsv"), after=("routes", "answers"), package=True, memory_gb=1,
         hours=0.5, measured=f"{_PILOT}: 69 s, 0.07 GB; three halves draw three times the bootstrap"),
    Step("signature_choice", ".signatures", "the signatures chosen by rule, with their papers' terms",
         args=("choose",), writes=("tables/signature_choice.tsv", "tables/signature_terms.tsv",
                                   "tables/signature_candidates.tsv"),
         after=("truth",), memory_gb=5, hours=0.5, measured=f"{_PILOT}: 40 s, 3 GB"
                                                            "; a run of 44 s ended under a limit of 4 GB, measured "
                                                            "2026-12-07"),
    Step("signature_choice_sealed", ".signatures",
         "the sealed half's signatures chosen by the same rule, with their papers' terms",
         args=("choose", "--half", "sealed"),
         writes=("tables/signature_choice_sealed.tsv", "tables/signature_terms_sealed.tsv",
                 "tables/signature_candidates_sealed.tsv"),
         after=("truth", "fulltext_sealed"), memory_gb=5, hours=0.5,
         measured=f"{_PILOT}, the open half: 40 s, 3 GB; the sealed half: 35 s (login node, 2026-12-05)"
                  "; a run of 47 s ended under a limit of 4 GB, measured 2026-12-07"),
    Step("cohorts", ".fetch", "the hub's FPKM matrix and survival table of each chosen signature's TCGA project",
         args=("cohorts",), writes=("raw/xena/TCGA-*.star_fpkm.tsv.gz", "raw/xena/TCGA-*.survival.tsv.gz"),
         after=("signature_choice", "signature_choice_sealed"), fetches=True, memory_gb=1.5, hours=1,
         measured=f"{_PILOT}: 18 files, 1.07 GB, 4 minutes"
                  "; a run of 46 s ended under a limit of 1 GB, measured 2026-12-05"),
    Step("signature_routes", ".signatures", "each term read by every route but IDTrack, to GENCODE 36",
         args=("routes",), writes=("signatures/routes.tsv", "signatures/questions.tsv"), after=("signature_choice",),
         reads=DATES, memory_gb=7.5, hours=0.5, measured=f"{_PILOT}: 37 s, 4.10 GB"
                                          "; a run of 40 s ended under a limit of 6 GB, measured 2026-12-07"),
    Step("signature_answers", ".answers", "IDTrack's answers to the terms, to release 102 (the matrix's annotation)",
         args=("--graph", "{graph:homo_sapiens}", "--label", "{label}", "--target", "102", "--questions",
               "{root}/signatures/questions.tsv", "--out", "{root}/signatures/{label}/idtrack.tsv"),
         writes=("signatures/{label}/idtrack.tsv", "signatures/{label}/idtrack.tsv.json"), after=("signature_routes",),
         package=True, env="idtrack", memory_gb=3, hours=0.5, measured=f"{_PILOT}: 25 s, 2.3 GB"),
    Step("signature_scores", ".signatures", "each signature computed again by every route, with its survival association",
         args=("compute", "--label", "{label}"), writes=("signatures/{label}/scores.tsv",),
         after=("signature_answers", "cohorts"), package=True, memory_gb=2, hours=0.5,
         measured=f"{_PILOT}: 42 s, 0.10 GB"),
    Step("signature_routes_sealed", ".signatures", "the sealed half's terms read by every route but IDTrack",
         args=("routes", "--half", "sealed"),
         writes=("signatures/routes_sealed.tsv", "signatures/questions_sealed.tsv"), after=("signature_choice_sealed",),
         reads=DATES, memory_gb=7.5, hours=0.5, measured=f"{_PILOT}, the open half: 37 s, 4.10 GB"
                                          "; a run of 44 s ended under a limit of 6 GB, measured 2026-12-07"),
    Step("signature_answers_sealed", ".answers", "IDTrack's answers to the sealed half's terms, to release 102",
         args=("--graph", "{graph:homo_sapiens}", "--label", "{label}", "--target", "102", "--questions",
               "{root}/signatures/questions_sealed.tsv", "--out", "{root}/signatures/{label}/idtrack_sealed.tsv"),
         writes=("signatures/{label}/idtrack_sealed.tsv", "signatures/{label}/idtrack_sealed.tsv.json"),
         after=("signature_routes_sealed",), package=True,
         env="idtrack", memory_gb=3, hours=0.5, measured=f"{_PILOT}, the open half: 25 s, 2.3 GB"),
    Step("signature_scores_sealed", ".signatures", "the sealed half's signatures computed again by every route",
         args=("compute", "--label", "{label}", "--half", "sealed"), writes=("signatures/{label}/scores_sealed.tsv",),
         after=("signature_answers_sealed", "cohorts"), package=True, memory_gb=2, hours=0.5,
         measured=f"{_PILOT}, the open half: 42 s, 0.10 GB"),
    Step("readings_export", ".readings", "the texts the readers read: the seeded sample's methods, the papers of "
                                         "both halves' signatures",
         args=("export",), writes=("readings/methods/*.txt", "readings/signatures/*.txt"),
         after=("signature_choice", "signature_choice_sealed"), memory_gb=1.5, hours=0.5,
         measured=f"{_PILOT}: 20 s, 0.4 GB"
                  "; a run of 25 s ended under a limit of 1 GB, measured 2026-12-07"),
    Step("readings_agree", ".readings", "the two readings of the methods compared",
         args=("agree",), writes=("tables/methods_agreement.tsv",), after=("truth",), memory_gb=1.5, hours=0.5,
         measured=f"{_PILOT}: 1 s"
                  "; a run of 2 s ended under a limit of 1 GB, measured 2026-12-07"),
    Step("instrument", ".report", "the instrument's check: the primer pairs of named genes that measure their label",
         args=("--instrument",), writes=("tables/instrument.tsv",), after=("truth",), memory_gb=1.5, hours=0.5,
         measured="a count over the controls' table, part of the 5 s of `report` (measured 2026-12-01); a run of 4 s "
                  "ended under a limit of 1 GB, measured 2026-12-07"),
    Step("report", ".report", "the headline tables of the experiment",
         args=("--label", "{label}"), writes=("scores/{label}/headline.tsv", "scores/{label}/cases.tsv",
                                             "scores/{label}/dated.tsv", "scores/{label}/dated_crossed.tsv",
                                             "signatures/{label}/headline.tsv", "scores/{label}/headline_sealed.tsv",
                                             "scores/{label}/dated_sealed.tsv",
                                             "scores/{label}/dated_crossed_sealed.tsv",
                                             "scores/{label}/wrong_kinds.tsv", "scores/{label}/wrong_kinds_sealed.tsv",
                                             "signatures/{label}/headline_sealed.tsv",
                                             "signatures/{label}/summary.tsv", "signatures/{label}/summary_sealed.tsv",
                                             "scores/{label}/reused.tsv"),
         after=("score", "signature_scores", "signature_scores_sealed", "readings_agree"), package=True, memory_gb=1,
         hours=0.5,
         measured="5 s with the dated readings (measured 2026-12-01)"),
]

# Tables of this package read by hand from stored texts: inputs of the steps, made by no step.
INPUTS = {
    "methods_reading.tsv": "the second reading of the methods of the seeded sample (`readings export` writes the texts); "
                           "read by `readings agree`",
    "published.tsv": "the published hazard ratio of each chosen signature, read from its paper; read by `report`",
}

# IDTrack's outcomes on the sealed half of the fold, written by the steps and read by no published table until the
# fold is opened (`idtrack-repro experiments publish --sealed`; docs/reproduce.md, "The sealed half").
SEALED = {
    "answers/{label}/answers.tsv": "IDTrack's answers to every question, both halves",
    "answers/{label}/manifest.json": "the record of IDTrack's answers, with its own dating of every paper, both halves",
    "scores/{label}/lines.tsv": "every question's outcome under every route, IDTrack's on both halves",
    "scores/{label}/rates_sealed.tsv": "the rates of the sealed half and both, IDTrack's routes and every route",
    "scores/{label}/paired_sealed.tsv": "IDTrack's routes against every other route on the sealed half and both",
    "scores/{label}/coverage_sealed.tsv": "the questions each route answers on the sealed half and both",
    "scores/{label}/headline_sealed.tsv": "the headline rates of the sealed half and both, every route",
    "scores/{label}/dated_sealed.tsv": "IDTrack self-dated against undated on the sealed half and both",
    "scores/{label}/dated_crossed_sealed.tsv": "the outcomes of IDTrack's two routes crossed, sealed half and both",
    "scores/{label}/wrong_kinds_sealed.tsv": "where each route's wrong answers lie, sealed half and both",
    "signatures/{label}/idtrack_sealed.tsv": "IDTrack's answers to the sealed half's signatures' terms",
    "signatures/{label}/idtrack_sealed.tsv.json": "the record of IDTrack's answers to the sealed half's signatures' "
                                                  "terms, with IDTrack's own dating of each question",
    "signatures/{label}/scores_sealed.tsv": "the sealed half's signatures computed by every route",
    "signatures/{label}/headline_sealed.tsv": "the sealed half's signatures by route, beside their published values",
    "signatures/{label}/summary_sealed.tsv": "the signatures computed whole per route, sealed half and both",
}

# The sealed files that are records, line by line (one row per unit, line, gene, cell or question): the opening
# keeps each in the data root and records it by its size and SHA-256; every other sealed file is a table that the
# opening publishes into the repository (docs/reproduce.md, "The sealed half").
SEALED_RECORDS = ("answers/{label}/answers.tsv", "answers/{label}/manifest.json", "scores/{label}/lines.tsv",
                  "signatures/{label}/idtrack_sealed.tsv", "signatures/{label}/idtrack_sealed.tsv.json")

ENVIRONMENTS = {}

# The store of record (raw/ 1.48 GB), the files a run at the target release adds (its transcripts and five more
# cohorts' matrices: 1.00 GB) and the derived tables (0.02 GB), as measured at the target release (2026-12-05).
DISK_GB = 2.5

PUBLISH = ("scores/{label}/headline.tsv", "scores/{label}/rates.tsv", "scores/{label}/paired.tsv",
           "scores/{label}/dated.tsv", "scores/{label}/dated_crossed.tsv", "scores/{label}/cases.tsv",
           "signatures/{label}/headline.tsv", "signatures/{label}/summary.tsv")

SOURCES = [
    ("epmc/search/*", "Europe PMC's search service (two queries, cursor pages)", "stored",
     "a search of a growing literature: the same query returns more articles later"),
    ("epmc/fulltext/*", "Europe PMC's full-text service", "stored", "a publisher may correct an article"),
    ("ncbi/pmc/*", "NCBI's E-utilities, PubMed Central's full texts", "stored",
     "a publisher may correct an article; a batch's answer is of its day"),
    ("ensembl/release-*", "Ensembl's FTP site, a numbered release", "exact", "an archived release"),
    ("xena/gencode.v36*", "UCSC Xena's GDC hub", "exact", "the hub's gene map of GENCODE 36"),
    ("xena/TCGA-*", "UCSC Xena's GDC hub", "stored", "the hub may rebuild a matrix at the same address"),
    ("*.failed-*", "a failed or refused request", "stored", "kept as answered"),
]
