"""The steps of the published gene lists experiment, its headline tables and its sources (docs/reproduce.md; the spine,
`experiments/spine.py`). Cores, memory and time limits: by the rule of docs/reproduce.md ("The steps"), at least the
measured peak plus a quarter and 2.5 times the longest complete run, at least half an hour (`measured` names the run and
its date). The two steps that fetch append to one index of the store (`raw/index.tsv`), so they run one after another.
The symbol updaters, the release-aware baseline and IDTrack's answers read the questions of both entries tables
(`tables`, `places`) and leave out a table that is not there, so they wait for both.

`exports` writes the two tables of the store that R exports (`exports.py`): `tables/seurat_cc.tsv` (`seurat_cc.R`,
from the Seurat of `environments/g_r.yml`, the R of `{rscript}`) and `tables/genefu/` (`genefu_export.R`, from
genefu's stored tarball extracted into `tables/genefu_extract/`); `tables` and `signatures` read them."""
from idtrack_reproducibility.experiments.spine import Step

_PILOT = "the pilot's run on the dated tables, all in one (2026-11-30)"
_SCORING = "the pilot's last scoring run (2026-11-30)"

STEPS = [
    Step("fetch", ".fetch", "the cell-cycle objects and records, the casebook, HGNC's dated sets, genefu, MSigDB, "
                            "gene2pubmed, ClinVar, the GWAS Catalog, Ensembl's FTP listings",
         writes=("raw/hgnc_complete_set_2020-07-01.txt", "raw/hgnc_quarterly_listing.json",
                 "raw/hgnc_complete_set_*.txt", "raw/msigdb.v*.gmt", "raw/gene2pubmed.gz", "raw/clinvar_submission_summary.txt.gz",
                 "raw/clinvar_variant_summary.txt.gz", "raw/gwas-catalog-associations-full.zip",
                 "raw/genefu_2.46.0.tar.gz", "raw/ensembl_ftp_release-*_gtf_homo_sapiens.html"),
         fetches=True, memory_gb=1.5, hours=0.5,
         measured="the store's index: 46 files, 1.36 GB, the largest pass (1.33 GB) in under 2 minutes; a run of 12 "
                  "s ended under a limit of 1 GB, measured 2026-12-05 (bodies are streamed in 1 MiB chunks)"),
    Step("exports", ".exports", "the toolkit's shipped cell-cycle lists and genefu's signatures and cohorts, by R",
         args=("--rscript", "{rscript}"), writes=("tables/seurat_cc.tsv", "tables/seurat_cc.tsv.meta",
                                                  "tables/genefu/pam50_centroids.tsv"),
         after=("fetch",), memory_gb=2.5, hours=0.5, force="--force",
         measured="37 s in all (a run on the store's tarball, 2026-11-30); a run of 16 s ended under a limit of 2 "
                  "GB, measured 2026-12-07"),
    Step("tables", ".tables", "the entries of every collection with the truth each writes beside the symbol",
         writes=("tables/entries.tsv.gz", "tables/memberships.tsv.gz", "tables/msigdb_6.0_sets_left_out.txt",
                 "tables/msigdb_2026.2.Hs_sets_left_out.txt"),
         after=("fetch", "exports"), memory_gb=4, hours=0.5,
         reads=("truth/homo_sapiens/hgnc", "truth/homo_sapiens/ncbi", "families/d/inputs/ensembl_releases.tsv",
                "families/d/inputs/ensembl_gtf_dates.tsv", "families/d/inputs/cellmarker",
                "families/d/inputs/panglaodb"),
         measured=f"{_PILOT}: 84 s, 1.7 GB at most"
                  "; a run of 1:27 minutes ended under a limit of 3 GB, measured 2026-12-07"),
    Step("places", ".places", "ClinVar's submitted symbols and the GWAS Catalog's reported genes with their places",
         args=("build",), writes=("tables/places_entries.tsv.gz", "tables/places_counts.tsv"),
         after=("fetch",), memory_gb=2.5, hours=0.5,
         reads=("families/d/inputs/ensembl_releases.tsv", "families/d/inputs/ensembl_gtf_dates.tsv"),
         measured=f"{_PILOT}: 3:30 minutes, 1.1 GB at most"
                  "; a run of 3:52 minutes ended under a limit of 2 GB, measured 2026-12-07"),
    Step("updaters", ".updaters", "the symbol updaters' answers: HGNChelper, limma, the toolkit's two rules",
         args=("run", "--rscript", "{rscript}"),
         writes=("updaters/symbols.txt", "updaters/r_tools.tsv.gz", "updaters/r_tools.tsv.meta",
                 "updaters/org_hs_alias.tsv.gz", "updaters/org_hs_symbol.tsv.gz", "updaters/seurat_rules.tsv.gz"),
         after=("tables", "places"), memory_gb=1.5, hours=0.5, reads=("truth/homo_sapiens/hgnc",),
         measured=f"{_PILOT}: 46 s, 0.11 GB at most and R 0.44 GB at most"
                  "; a run of 33 s ended under a limit of 1 GB, measured 2026-12-07"),
    Step("rest_check", ".rest_check",
         "the toolkit's rule against HGNC's REST service: every symbol it changes, 300 not",
         writes=("updaters/seurat_rest_check.tsv", "raw/hgnc_rest/prev_symbol/*.json"),
         after=("fetch",), fetches=True, from_store=True, memory_gb=1.5, hours=0.5, reads=("truth/homo_sapiens/hgnc",),
         measured="the store's index: 527 requests in 5:26 minutes; a run of 22 s ended under a limit of 1 GB, "
                  "measured 2026-12-05 (the reader of HGNC's set that `updaters` measured at 0.11 GB)"),
    Step("baseline", ".baseline", "the release-aware baseline: each symbol in Ensembl's GTF of its date, walked to the target",
         writes=("updaters/release_aware.tsv.gz",), after=("tables", "places"), memory_gb=10, hours=0.5,
         reads=("truth/homo_sapiens/gtf", "truth/homo_sapiens/core"),
         measured=f"{_PILOT}: 1:50 minutes, 5.9 GB at most"
                  "; a run of 1:59 minutes ended under a limit of 8 GB, measured 2026-12-07"),
    Step("answers", ".answers", "IDTrack's answers without a release, at the entry's release, recorded links only",
         args=("--graph", "{graph:homo_sapiens}", "--version", "{label}"),
         writes=("answers/{label}/answers.tsv.gz", "answers/{label}/manifest.json"),
         after=("tables", "places"), package=True, env="idtrack", memory_gb=4, hours=2.25,
         measured="the run of IDTrack 0.2.0 on the graph to release 116 (2026-12-05): 38:12 minutes, 3,080,588 KiB "
                  "(3.2 GB) at most; the longest complete run 48:11 minutes, measured 2026-12-07"),
    Step("score", ".score", "every route on every entry: its class, outcome, restored and harm; the rates; the "
                            "paired differences on the units every route decides",
         args=("--version", "{label}"),
         writes=("scores/{label}/lines.tsv.gz", "scores/{label}/rates.tsv", "scores/{label}/rates_sealed.tsv",
                 "scores/{label}/paired.tsv", "scores/{label}/paired_sealed.tsv"),
         after=("tables", "updaters", "baseline", "answers"), package=True, memory_gb=4.5, hours=0.9,
         reads=("truth/homo_sapiens/hgnc", "truth/homo_sapiens/gtf"),
         measured=f"{_SCORING}: 4:30 minutes, 2.1 GB at most"
                  "; exact peak 2.87 GB, the largest resident set of one process, in a run of 21:02 minutes, "
                  "measured 2026-12-07; the longest complete run 21:00 minutes, measured 2026-12-07; with the rates "
                  "by years, exact peak 3.37 GiB in a complete run of 20:36 minutes, measured 2026-12-10"),
    Step("places_score", ".places", "every route's gene placed against the variant at the target release",
         args=("score", "--version", "{label}"),
         writes=("scores/{label}/places_lines.tsv.gz", "scores/{label}/places_rates.tsv",
                 "scores/{label}/places_rates_sealed.tsv"),
         after=("places", "updaters", "baseline", "answers"), package=True, memory_gb=18, hours=0.5,
         reads=("truth/homo_sapiens/hgnc", "truth/homo_sapiens/gtf"),
         measured="the run of IDTrack 0.2.0's answers at release 116 (2026-12-05): 5:13 minutes, "
                  "13,609,152 KiB (13.9 GB) at most"),
    Step("signatures", ".signatures", "PAM50 calls on genefu's two cohorts with only the join varied",
         args=("--version", "{label}"), writes=("scores/{label}/pam50_calls.tsv", "scores/{label}/pam50_summary.tsv",
                                       "scores/{label}/pam50_calls_sealed.tsv", "scores/{label}/pam50_summary_sealed.tsv"),
         after=("score",), package=True, memory_gb=1, hours=0.5,
         reads=("truth/homo_sapiens/hgnc", "truth/homo_sapiens/ncbi"), measured=f"{_SCORING}: 8 s, 0.57 GB at most"),
    Step("genesets", ".genesets", "MSigDB 6.0's sets whose genes are 2026.2's, read back by each route",
         args=("--version", "{label}"),
         writes=("scores/{label}/genesets.tsv", "scores/{label}/genesets_sets.tsv",
                 "scores/{label}/genesets_sealed.tsv", "scores/{label}/genesets_sets_sealed.tsv"),
         after=("score",), package=True, memory_gb=3, hours=0.5,
         reads=("truth/homo_sapiens/hgnc", "truth/homo_sapiens/ncbi"), measured=f"{_SCORING}: 29 s, 1.8 GB at most"),
    Step("checks", ".checks", "whether each collection's second identifier was filled from its symbol",
         args=("--version", "{label}"), writes=("scores/{label}/second_id_checks.tsv",),
         after=("score",), package=True, memory_gb=2, hours=0.5,
         reads=("truth/homo_sapiens/hgnc", "truth/homo_sapiens/ncbi", "families/d/inputs/cellmarker"),
         measured=f"{_SCORING}: 17 s, 0.92 GB at most"),
    Step("report", ".report", "the red rows of every list, the markers that name another gene, the updaters' census",
         args=("--version", "{label}"),
         writes=("scores/{label}/tables/red_rows_*.tsv", "scores/{label}/tables/markers_another_gene.tsv",
                 "scores/{label}/tables/census_changed_by_updaters.tsv",
                 "scores/{label}/tables/markers_another_gene_sealed.tsv",
                 "scores/{label}/tables/census_changed_by_updaters_sealed.tsv"),
         after=("score",), package=True, memory_gb=1, hours=0.5,
         reads=("truth/homo_sapiens/hgnc", "truth/homo_sapiens/gtf"), measured=f"{_SCORING}: 6 s, 0.70 GB at most"),
]

# The headline tables: copied into results/experiments/knowledge/ by `idtrack-repro experiments publish`.
PUBLISH = ["scores/{label}/rates.tsv", "scores/{label}/paired.tsv", "scores/{label}/genesets.tsv",
           "scores/{label}/pam50_summary.tsv", "scores/{label}/places_rates.tsv",
           "scores/{label}/second_id_checks.tsv",
           "scores/{label}/tables/census_changed_by_updaters.tsv", "scores/{label}/tables/markers_another_gene.tsv",
           "scores/{label}/tables/red_rows_cc_genes_2016.tsv", "scores/{label}/tables/red_rows_cc_genes_updated_2019.tsv",
           "scores/{label}/tables/red_rows_signature_pam50.tsv", "scores/{label}/tables/red_rows_signature_gene70.tsv",
           "updaters/seurat_rest_check.tsv", "tables/places_counts.tsv"]

# `{rscript}` ([experiments] rscript) is the Rscript of environments/g_r.yml: HGNChelper, limma and org.Hs.eg.db for
# `updaters` (updaters.R), Seurat for the export of the cell-cycle lists (seurat_cc.R).
# IDTrack's outcomes on the sealed half of the fold, written by the steps and read by no published table until the
# fold is opened (`idtrack-repro experiments publish --sealed`; docs/reproduce.md, "The sealed half").
SEALED = {
    "scores/{label}/lines.tsv.gz": "every unit's class under every route, IDTrack's on both halves",
    "scores/{label}/places_lines.tsv.gz": "every entry's gene placed by every route, IDTrack's on both halves",
    "scores/{label}/rates_sealed.tsv": "the rates' sealed half and both: IDTrack's and composed routes, every route",
    "scores/{label}/paired_sealed.tsv": "the pairs' sealed half and both: IDTrack's and composed routes, every pair",
    "scores/{label}/places_rates_sealed.tsv": "the places' rates on the sealed half and both, every route",
    "scores/{label}/pam50_calls_sealed.tsv": "PAM50 calls of the sealed half and both, every route",
    "scores/{label}/pam50_summary_sealed.tsv":
        "the sealed half's and both halves' genes joined, lost and wrong, patients reassigned, kappa",
    "scores/{label}/genesets_sealed.tsv": "the gene sets read back on the sealed half and both, every route",
    "scores/{label}/genesets_sets_sealed.tsv": "each gene set read back on the sealed half and both, every route",
    "scores/{label}/tables/red_rows_*_sealed.tsv": "the red rows of the units held out, every route's gene",
    "scores/{label}/tables/markers_another_gene_sealed.tsv": "the marker entries held out that name another gene",
    "scores/{label}/tables/census_changed_by_updaters_sealed.tsv": "the approved symbols held out that an updater "
    "turns into another gene's",
}

# The sealed files that are records, line by line (one row per unit, line, gene, cell or question): the opening
# keeps each in the data root and records it by its size and SHA-256; every other sealed file is a table that the
# opening publishes into the repository (docs/reproduce.md, "The sealed half").
SEALED_RECORDS = ("scores/{label}/lines.tsv.gz", "scores/{label}/places_lines.tsv.gz",
                  "scores/{label}/pam50_calls_sealed.tsv", "scores/{label}/genesets_sets_sealed.tsv")

ENVIRONMENTS = {}

# The store of record (raw/ 1.3 GB), the tables (0.16 GB), the updaters' answers, IDTrack's answers and the scores
# (0.06 GB), as measured.
DISK_GB = 1.6

# (pattern of a stored path, source, reproducible, why): the first that matches (experiments/sources.py).
SOURCES = [
    ("failed/*", "responses that were not a 200, kept under their time", "stored", "a failure of one day"),
    ("hgnc_rest/*", "HGNC's REST service: the entries of a previous symbol", "stored",
     "a query service's answer of a day"),
    ("hgnc_quarterly_listing.json", "Google Cloud Storage's listing of HGNC's quarterly archive", "stored",
     "the archive grows"),
    ("hgnc_complete_set_*.txt", "HGNC's quarterly archive of complete sets", "exact", "archived files under dated names"),
    ("seurat_d28233a_*.rda", "the toolkit's repository: the cell-cycle object at a commit", "exact", "a file at a commit"),
    ("seurat_3df6e71_*.rda", "the toolkit's repository: the cell-cycle object at a commit", "exact", "a file at a commit"),
    ("seurat_d28233a_utilities.R", "the toolkit's repository: its utilities at a commit", "exact", "a file at a commit"),
    ("seurat_data.R", "the toolkit's repository: its data objects' documentation (main branch)", "stored",
     "a branch's file changes"),
    ("seurat_*.json", "GitHub's API: the toolkit's commits, issues and their comments", "stored",
     "an API's answer: histories grow, issues are edited and commented on"),
    ("case_*", "the casebook's sources: HGNC's blog, Europe PMC's records and full texts, MSigDB's release notes",
     "stored", "pages and records of a service, revised under one address"),
    ("epmc_count_*", "Europe PMC's search", "stored", "the literature grows"),
    ("ensembl_ftp_*", "Ensembl's FTP site: the listings of pub/ and of releases 48 to 53", "stored",
     "a listing made by the server on request"),
    ("bioc_genefu.html", "Bioconductor's page of genefu (current release)", "stored", "the page follows the release"),
    ("genefu_*.tar.gz", "Bioconductor: genefu at its version", "exact",
     "a released package is not changed (after the next Bioconductor release, at its archive address)"),
    ("msigdb_*_listing.html", "MSigDB's release listings", "stored", "a listing made by the server on request"),
    ("msigdb.v*.gmt", "MSigDB's files of a release", "exact", "a release's files under its own folder"),
    ("gene2pubmed.gz", "NCBI Gene's gene2pubmed", "stored", "a current file, replaced at the same address"),
    ("clinvar_*", "ClinVar's tab-delimited summaries", "stored", "current files, replaced at the same address"),
    ("gwas*", "the GWAS Catalog's latest release and its listing", "stored", "the latest release, replaced"),
]
