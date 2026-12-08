"""The steps of the task `chromatin` (gathered by `crossmodal/steps.py`).

Measured on the pilot's runs (2026-12-01): `fetch` (about 600 MB, under a minute at the sources' pace), `export`
(seconds), `units` (41 s, under 1 GB), `routes` (18 s, under 2 GB) on the login node; `gene_scores` and `outcome` as
`measured` states; IDTrack's answers for the task (the shared `answers`) took 79 s and 2.7 GB (human), 59 s and 1.2 GB
(mouse). The outcome waits for the shared `chromatin_score` (its answers cut to the RNA's genes).
"""
from idtrack_reproducibility.experiments.spine import Step

ORGANISMS = ("homo_sapiens", "mus_musculus")
TRUTH = ("truth/homo_sapiens/gtf", "truth/homo_sapiens/ncbi", "truth/homo_sapiens/hgnc", "truth/homo_sapiens/core_xref",
         "truth/mus_musculus/gtf", "truth/mus_musculus/ncbi", "truth/mus_musculus/mgi", "truth/mus_musculus/core_xref")
_LOGIN = "the pilot's run on the login node (2026-12-01): under a minute and 2 GB"

# the outcome's tables that hold IDTrack's readings, each with its sealed twin (`common.write_halves`)
_TWINS = {"outcome_routes": "IDTrack's pairings and their correlations",
          "outcome_differences": "IDTrack's pairings against the routes compared with them",
          "outcome_features": "the variable genes IDTrack's readings pair with their own score",
          "ncbi_unpaired": "IDTrack's classes where NCBI's record pairs no RNA gene"}

STEPS = [
    Step("chromatin_fetch", ".chromatin.fetch", "the chromatin tool's gene annotations at their commit; 10x's "
         "multiome datasets (the human one's matrix and fragments, the mouse one's matrix)",
         writes=("raw/chromatin/index.tsv", "raw/chromatin/archr/geneAnnoHg38.rda", "raw/chromatin/archr/geneAnnoMm10.rda",
                 "raw/chromatin/tenx/pbmc_granulocyte_sorted_3k_filtered_feature_bc_matrix.h5",
                 "raw/chromatin/tenx/pbmc_granulocyte_sorted_3k_atac_fragments.tsv.gz",
                 "raw/chromatin/tenx/e18_mouse_brain_fresh_5k_filtered_feature_bc_matrix.h5",
                 "tables/chromatin/annotation_check.tsv"),
         fetches=True, from_store=True, memory_gb=1.5, hours=0.5, measured=_LOGIN
                                                                         + "; a run of 7 s ended under a limit of 1 "
                                                                           "GB, measured 2026-12-05"),
    Step("chromatin_export", ".chromatin.export", "the annotations' genes as tables (R)", args=("--rscript", "{rscript}"),
         writes=("tables/chromatin/annotation_homo_sapiens.tsv", "tables/chromatin/annotation_mus_musculus.tsv"),
         after=("chromatin_fetch",), memory_gb=2.5, hours=0.5, measured=_LOGIN
                                                                      + "; a run of 30 s ended under a limit of 2 "
                                                                        "GB, measured 2026-12-07"),
    Step("chromatin_units", ".chromatin.units", "the annotation genes, the RNA references' genes, the truth by place",
         writes=("tables/chromatin/units.tsv.gz", "tables/chromatin/rna_homo_sapiens.tsv",
                 "tables/chromatin/rna_mus_musculus.tsv"),
         after=("chromatin_export",), memory_gb=2.5, hours=0.5, reads=TRUTH, measured=_LOGIN
                                                                                    + "; a run of 49 s ended under a "
                                                                                      "limit of 2 GB, measured "
                                                                                      "2026-12-07"),
    Step("chromatin_routes", ".chromatin.routes", "the routes without IDTrack and the questions to IDTrack",
         writes=("routes/chromatin.tsv.gz", "queries/chromatin.tsv.gz"), after=("chromatin_units",), memory_gb=4,
         hours=0.5, reads=TRUTH, measured=_LOGIN
                                          + "; a run of 22 s ended under a limit of 3 GB, measured 2026-12-07"),
    Step("chromatin_gene_scores", ".chromatin.gene_scores", "the same-cell data: groups of cells from the RNA, gene "
         "scores from the fragments, the RNA per group",
         writes=("tables/chromatin/outcome_scores.npz", "tables/chromatin/outcome_rna.npz",
                 "tables/chromatin/outcome_meta.json"),
         after=("chromatin_fetch", "chromatin_export"), memory_gb=5, hours=0.5,
         measured="the pilot of 2026-12-01: 59 s, 1.49 GB; the spine's run of the same step that day ran out of 2 "
                  "GB, so twice that; a run of 1:05 minutes ended under a limit of 4 GB, measured 2026-12-07"),
    Step("chromatin_outcome", ".chromatin.outcome", "the outcome by route with its controls; the genes NCBI pairs "
         "with nothing", args=("{label}",),
         writes=tuple(f"scores/{{label}}/chromatin/{f}" for f in (
             "outcome_routes.tsv", "outcome_differences.tsv", "outcome_controls.tsv", "outcome_features.tsv",
             "ncbi_unpaired.tsv") + tuple(f"{x}_sealed.tsv" for x in _TWINS)),
         after=("chromatin_gene_scores", "chromatin_score", "chromatin_units"), package=True, memory_gb=2, hours=0.5,
         reads=("truth/homo_sapiens/gtf",), measured="the pilot's run on the login node (2026-12-01): 30 s, 0.75 GB"),
]

SOURCES = [
    ("*.failed-*", "a response that was not a 200, kept", "stored", "a failure of one day"),
    ("archr/commits_*.json", "GitHub's list of the commits that last changed each annotation file", "stored",
     "a service's answer of a day (the default branch moves)"),
    ("archr/trial_*.rda", "the chromatin tool's annotation fetched before from the repository's default branch",
     "stored", "the default branch's file of that day (the same bytes as the commit's: tables/chromatin/annotation_check.tsv)"),
    ("archr/*.rda", "the chromatin tool's gene annotations (R data) at the commit that last changed them", "exact",
     "a file at a commit"),
    ("tenx/*", "10x Genomics' public multiome datasets (Cell Ranger ARC 2.0.0 outputs)", "exact",
     "versioned release files of the vendor's datasets"),
]

# The store's 0.61 GB and the derived files' 0.02 GB, as measured at the target release (2026-12-05).
DISK_GB = 0.65

# the task's own headline tables, published beside the shared ones (crossmodal/steps.py)
PUBLISH = [f"scores/{{label}}/chromatin/{f}" for f in (
    "outcome_routes.tsv", "outcome_differences.tsv", "outcome_controls.tsv", "outcome_features.tsv", "ncbi_unpaired.tsv")]

# IDTrack's outcomes on the sealed half of the fold (the sealed twins of the task's tables), gathered by
# `crossmodal/steps.py` into the experiment's `SEALED`: unpublished until the fold is opened.
SEALED = {f"scores/{{label}}/chromatin/{x}_sealed.tsv": f"`chromatin`: {what}, on the sealed half and on both"
          for x, what in _TWINS.items()}
