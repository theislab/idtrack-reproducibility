"""The steps of the uc_models experiment, in order, its headline tables and its sources (docs/experiments/uc_models.md,
"How to run"; the spine, `experiments/spine.py`, docs/reproduce.md).

Cores, memory and time limits: by the rule of docs/reproduce.md ("The steps"), at least the measured peak plus a quarter
and 2.5 times the longest complete run, at least half an hour (`measured` names the run and its date). The fetching
steps append to one index of the store (`raw/INDEX.tsv`), so they run one after another. The modules read their places
from the configuration; the vocabularies experiment's readers they call take the folder above the experiments location
(layout.py).
"""
from idtrack_reproducibility.experiments.spine import Step

_LOGIN = "the pilot, on the login node: under 2 GB and a few minutes; not measured apart"
_V = "experiments/vocabularies"


def _lists(kind):
    """The files of every list of a kind (`routes.write_list`: `<list id>.json`, `.lines.tsv.gz`, `.targets.txt.gz`)."""
    return tuple(f"derived/lists/{kind}__*{ending}" for ending in (".json", ".lines.tsv.gz", ".targets.txt.gz"))


TRUTH = ("truth/homo_sapiens/gtf", "truth/homo_sapiens/core", "truth/mus_musculus/gtf", "truth/mus_musculus/core")
UNIVERSE_DAY = "2026-11-30"  # the survey's universe of GEO series the deposits are chosen from (sources.py)
# The fine-tuning steps' limits, from the pilot and the runs (finetune.py; docs/experiments/uc_models.md).
FT_CORES = 8
FT_PREPARE_GB, FT_PREPARE_H, FT_PREPARE_MEASURED = 13, 0.6, ("measured 2026-12-01: 7:14 minutes, 7.4 GiB at most; "
                                                             "exact peak 9.37 GB, the largest resident set of one "
                                                             "process, in a run of 6:51 minutes, measured "
                                                             "2026-12-07; exact peak 9.71 GB, the largest resident "
                                                             "set of one process, in a run of 12:29 minutes, "
                                                             "measured 2026-12-08; the longest complete run 12:12 "
                                                             "minutes, measured 2026-12-08")
FT_TRAIN_GB, FT_TRAIN_H, FT_TRAIN_MEASURED = 15, 4.5, (
    "the pilot of 2026-12-01 (`finetune pilot --epochs 2` on one A100 80GB, at the scheduler's priority quality "
    "of service): 455 s per epoch, 181 s for the test evaluation, about 610 s of loading; a run of 15 epochs about "
    "2.1 hours; 16.4 GB of GPU memory and 12.0 GiB of host memory at most. The six runs of 2026-12-01 (one per arm "
    "and seed, one attempt each, A100 80GB): 2:08:19 to 2:11:57 each, 15 epochs, 17.0 GB of GPU memory at most; "
    "exact_1, read_1 and exact_2 at the priority quality of service, read_2, exact_3 and read_3 at the normal one")
# The arm `read` is the one run again under another version of IDTrack (its tokens are IDTrack's): its runs take 3 h 15
# min each at most, the measured 2.1 hours with room, so that its three runs together take at most 9.75 GPU hours; a
# run that ends at its limit continues from its last checkpoint when submitted again.
FT_TRAIN_H_OF = {"exact": FT_TRAIN_H, "read": 3.25}
FT_EVAL_GB, FT_EVAL_H, FT_EVAL_MEASURED = 15, 0.5, ("measured 2026-12-02: 6:33 minutes, 10.4 GiB at most; exact peak "
                                                    "11.4 GB of a run of the step's reads with three of its six "
                                                    "runs, which it holds one at a time, measured 2026-12-07")
STORED_RUNS = "0.1.3"  # the label of IDTrack's version whose six fine-tuning runs are stored (arms_compare.py)
STORED_FOLDER = f"experiments/uc_models/derived/finetune/{STORED_RUNS}"  # its runs and arms' inputs: a stored input
# The arm `exact`'s three runs: with stored runs (`STORED_RUNS`), each is taken from them without a GPU where the arms'
# inputs compare equal (`adopt.py`, the record of the stored runs `stored_runs.tsv`), the run of record's way; without
# them (`STORED_RUNS = None`), each is trained on a GPU like the arm `read` (`finetune train`), to the same files.
_EXACT_ADOPTED = STORED_RUNS is not None


def _finetune_run(arm, seed):
    """The step of the arm's run of one seed: trained on a GPU, or for the arm `exact` with stored runs, adopted."""
    writes = (f"derived/finetune/{{label}}/runs/{arm}_s{seed}/test.npz",
              f"derived/finetune/{{label}}/runs/{arm}_s{seed}/done.json")
    if arm == "exact" and _EXACT_ADOPTED:
        return Step(f"finetune_{arm}_{seed}", ".adopt", f"the stored run of the arm `{arm}`, seed {seed} "
                    f"({STORED_RUNS}), taken where the arms' inputs compare equal, with its record",
                    args=("--stored", STORED_RUNS, "--label", "{label}", "--seed", str(seed)),
                    writes=writes + (f"derived/finetune/{{label}}/runs/{arm}_s{seed}/adopted.json",),
                    after=("finetune_arms_compare",), package=True, force="--force", memory_gb=1, hours=0.5,
                    reads=(STORED_FOLDER,),
                    measured="2026-12-06, the stored run exact_s1 (0.4 GB): 3.1 s, 93 MB at most")
    return Step(f"finetune_{arm}_{seed}", ".finetune", f"the tutorial's fine-tuning and test evaluation in the arm "
                f"`{arm}`, seed {seed}", args=("train", "--label", "{label}", "--arm", arm, "--seed", str(seed)),
                writes=writes, after=("finetune_arms", "fetch_scgpt"), package=True, env="exp_uc_models_gpu",
                force="--force", gpus=1, cores=FT_CORES, memory_gb=FT_TRAIN_GB, hours=FT_TRAIN_H_OF[arm],
                measured=FT_TRAIN_MEASURED)


STEPS = [
    Step("fetch_imported", ".fetch", "the addresses an earlier fetch held (the screen, GEARS's and Geneformer's files, "
         "scGPT's tutorial, six purified populations): fetched where the store lacks them",
         args=("imported",), writes=("raw/dataverse.harvard.edu",), fetches=True, memory_gb=2.5, hours=0.5,
         measured="the pilot imported them (`fetch imports --from`, a HELPER); 18 files, 257 MB; a run of 3 s ended "
                  "under a limit of 2 GB, measured 2026-12-05"),
    Step("fetch_models", ".fetch", "every model of the classifier's registry (the registry and the default model are "
         "read in the vocabularies store)", args=("models",), writes=("raw/celltypist.cog.sanger.ac.uk",),
         after=("fetch_imported", "vocabularies:fetch"), reads=(f"{_V}/raw",), fetches=True, memory_gb=1.5, hours=0.5,
         measured="the store's index: 60 files, 80 MB in 3 minutes; a run of 5 s ended under a limit of 1 GB, "
                  "measured 2026-12-05"),
    Step("fetch_tenx", ".fetch", "the vendor's purified populations and PBMC libraries", args=("tenx",),
         writes=("raw/cf.10xgenomics.com",), after=("fetch_models", "vocabularies:fetch"), reads=(f"{_V}/raw",),
         fetches=True, memory_gb=1.5, hours=0.5,
         measured="the store's index: 8 files, 117 MB in 2 minutes; a run of 5 s ended under a limit of 1 GB, "
                  "measured 2026-12-05"),
    Step("fetch_usage", ".fetch", "download and article counts", args=("usage",), writes=("raw/pypistats.org",),
         after=("fetch_tenx",), fetches=True, memory_gb=1.5, hours=0.5,
         measured="the store's index: 8 requests; a run of 4 s ended under a limit of 1 GB, measured 2026-12-05"),
    Step("fetch_gencode", ".fetch", "GENCODE's annotation of the human releases from 98 on that the routes read",
         args=("gencode",), writes=("raw/ftp.ebi.ac.uk",), after=("fetch_usage",), fetches=True, memory_gb=1.5,
         hours=0.5, measured="the store's index: 4 files, 181 MB in 2 minutes; a run of 3 s ended under a limit of 1 "
                             "GB, measured 2026-12-05"),
    Step("fetch_geo", ".fetch", "the public deposits with their authors' labels, by the rule of sources.py",
         args=("geo", "--universe", UNIVERSE_DAY), writes=("derived/geo/frame.tsv", "raw/ftp.ncbi.nlm.nih.gov"),
         after=("fetch_gencode", "survey:universe"), fetches=True, from_store=True, memory_gb=15, hours=6,
         reads=(f"experiments/survey/records/universe_{UNIVERSE_DAY}.jsonl",),
         measured="the pilot's first pass: 299 candidates listed, 7 accepted, 1.6 GB of files, about 70 minutes at "
                  "one request every 2 s; memory from a run on the stored files (getrusage of the process and its "
                  "children): 9.1 GiB, 108 s; three times a sampled 3.93 GB in a run of 2:16 minutes, measured "
                  "2026-12-05"),
    Step("fetch_scgpt", ".fetch", "scGPT's README and package records, and the pretrained model its perturbation "
         "tutorial loads (the whole-human model's weights, settings and vocabulary)", args=("scgpt",),
         writes=("raw/drive.usercontent.google.com",), after=("fetch_geo",), fetches=True, memory_gb=1.5, hours=0.5,
         measured="on the login node: 9 requests, 207 MB in 3 minutes; a run of 18 s ended under a limit of 1 GB, "
                  "measured 2026-12-05"),
    Step("models", ".models", "each model's features, cell types and weights, by the classifier's own loader",
         writes=("derived/models/models.tsv", "derived/models/*.npz"), after=("fetch_models",), env="exp_uc_models",
         memory_gb=2, hours=0.5,
         measured=_LOGIN),
    Step("portal_lists", ".portal", "one list per model of human or mouse cells against the portal's pinned names",
         args=("prepare",), writes=_lists("portal"), after=("models",),
         memory_gb=2.5, hours=0.5, reads=(f"{_V}/raw/cxg_pin_7.0_hs", f"{_V}/raw/cxg_pin_7.0_mm"),
         measured="the pilot, on the login node: under 2 GB and a few minutes; a run of 35 s ended under a limit of "
                  "2 GB, measured 2026-12-07"),
    Step("perturb_prepare", ".perturb", "the screen's genes, conditions and scored genes from GEARS's file",
         args=("prepare",), writes=("derived/perturb/genes.tsv", "derived/perturb/conditions.tsv",
                                    "derived/perturb/de20.tsv"),
         after=("fetch_imported",), env="exp_uc_models", memory_gb=7.5, hours=0.5,
         measured="the pilot, on the login node: one minute; the screen's 606 MB AnnData file read whole; a run of "
                  "52 s ended under a limit of 6 GB, measured 2026-12-07"),
    Step("perturb_lists", ".perturb", "the screen's genes against scGPT's vocabulary; its targets against GEARS's genes",
         args=("lists",), writes=_lists("perturb") + ("derived/lists/perturb__adamson__scgpt.idtable.tsv.gz",),
         after=("perturb_prepare", "vocabularies:fetch", "vocabularies:profiles"), memory_gb=2.5, hours=0.5,
         measured="the pilot, on the login node: under 2 GB and a few minutes; a run of 11 s ended under a limit of "
                  "2 GB, measured 2026-12-07"),
    Step("deposits_read", ".deposits", "the deposits of both halves read into one form",
         args=("read",), writes=("derived/deposits/index.tsv",), after=("fetch_tenx", "fetch_geo"), memory_gb=8,
         hours=0.5, measured="the pilot, 2026-11-30, the open half (13 deposits): 6:23 minutes, 2.6 GB at most "
                             "(the vendor's libraries, read before, take a minute); the sealed half's 11 deposits "
                             "(280 MB of stored files) not measured: the memory limit doubled for them"),
    Step("deposits_lists", ".deposits", "each deposit against the default model and Geneformer V2's tokens",
         args=("lists",), writes=_lists("classify") + _lists("tokens"),
         after=("deposits_read", "models", "vocabularies:lists", "vocabularies:profiles"), memory_gb=2, hours=0.5,
         measured=_LOGIN),
    Step("routes", ".routes", "every route but IDTrack's on every list, the overlap dating, IDTrack's questions",
         writes=("derived/routes/perturb__adamson__scgpt.tsv.gz", "derived/questions/perturb__adamson__scgpt.tsv"),
         after=("portal_lists", "perturb_lists", "deposits_lists", "fetch_gencode", "vocabularies:profiles",
                "authority_record:symbols"),
         memory_gb=10, hours=1, reads=TRUTH,
         measured="the pilot, 2026-11-30, in two parts: 67 lists in 11:03 minutes, 8.0 GB at most; 11 lists in "
                  "3:02, 4.3 GB"),
    Step("idtrack_answers", ".idtrack_answers", "IDTrack's answers to every list's questions, recorded links only "
         "and inferred", args=("--graph", "homo_sapiens={graph:homo_sapiens}", "--graph",
                               "mus_musculus={graph:mus_musculus}", "--label", "{label}"),
         writes=("derived/answers/{label}/perturb__adamson__scgpt.tsv.gz", "derived/answers/{label}/*.tsv.gz",
                 "derived/answers/{label}/*.dating.json"),
         after=("routes",), cores=2, memory_gb=18, hours=22.5, package=True, env="idtrack", force="--force",
         measured="IDTrack 0.2.0 on the graphs to release 116 (2026-12-06), the 101 lists of both halves in two "
                  "runs: 94 lists in 8:57:23 hours and 6,484,180 KiB (6.6 GB) at most, the other seven in 47 "
                  "minutes; the longest list, GSE267033's against the default model (757 copies of one name of 758 "
                  "genes), 2:36:49 alone (the time limit from the sum of the two runs, doubled); three times a "
                  "sampled 4.79 GB of a run not ended after 2:45:51 hours, measured 2026-12-08"),
    Step("classify", ".classify", "the classifier with majority voting on every deposit under every route and "
         "control seed", args=("--label", "{label}"),
         writes=("derived/labels/{label}/naive_t__Immune_All_Low.tsv.gz", "derived/labels/{label}/*.tsv.gz",
                 "derived/labels/{label}/*.features.tsv"),
         after=("idtrack_answers", "fetch_models"), cores=2, memory_gb=17, hours=9, package=True, env="exp_uc_models",
         force="--force",
         measured="one run per deposit in the pilot, 2026-11-30: 2:16 to 8:56 minutes each, 13.0 GB at most "
                  "(GSE162335, 55,931 cells); in one process the thirteen open deposits take about an hour, the 24 "
                  "of both halves about two; the longest complete run 3:32:00 hours, measured 2026-12-09"),
    Step("score_classify", ".score", "labels against the deposits' own labels, harm beside gain, controls, pooled",
         args=("--label", "{label}"),
         writes=("derived/tables/{label}/classify_routes.tsv", "derived/tables/{label}/classify_controls.tsv",
                 "derived/tables/{label}/classify_pooled.tsv", "derived/tables/{label}/classify_routes_sealed.tsv",
                 "derived/tables/{label}/classify_pooled_sealed.tsv"), after=("classify",), package=True, memory_gb=4,
         hours=0.5, measured=_LOGIN),
    Step("score_portal", ".portal", "every model against the portal's names, by class of absent gene and route",
         args=("score", "--label", "{label}"),
         writes=("derived/tables/{label}/portal_models.tsv", "derived/tables/{label}/portal_features.tsv.gz",
                 "derived/tables/{label}/portal_cell_types.tsv.gz", "derived/tables/{label}/portal_models_sealed.tsv"),
         after=("idtrack_answers",), package=True,
         memory_gb=3, hours=0.5, measured=_LOGIN),
    Step("score_portal_pooled", ".portal", "each route's reach pooled over each half's models, with intervals over "
                                           "models; IDTrack against every other route on the same models",
         args=("pooled", "--label", "{label}"),
         writes=("derived/tables/{label}/portal_pooled.tsv", "derived/tables/{label}/portal_paired.tsv",
                 "derived/tables/{label}/portal_pooled_sealed.tsv", "derived/tables/{label}/portal_paired_sealed.tsv"),
         after=("score_portal",), package=True, memory_gb=1, hours=0.5,
         measured="15 s, under 0.1 GB (measured 2026-12-01)"),
    Step("score_perturb", ".perturb", "the tutorial's input, targets and scored pairs by route",
         args=("score", "--label", "{label}"),
         writes=("derived/tables/{label}/perturb_routes.tsv", "derived/tables/{label}/perturb_genes.tsv.gz",
                 "derived/tables/{label}/perturb_targets.tsv", "derived/tables/{label}/perturb_routes_sealed.tsv",
                 "derived/tables/{label}/perturb_targets_sealed.tsv"), after=("idtrack_answers",), package=True,
         memory_gb=2, hours=0.5, measured=_LOGIN),
    Step("finetune_prepare", ".finetune", "GEARS's data folder from the store, its cell graphs with the tutorial's "
         "seed, and the splits of the three seeds by GEARS's splitter", args=("prepare",),
         writes=("derived/finetune/splits.tsv",), after=("fetch_imported",), env="exp_uc_models_gpu", force="--force",
         memory_gb=FT_PREPARE_GB, hours=FT_PREPARE_H, measured=FT_PREPARE_MEASURED),
    Step("finetune_arms", ".arms", "the two arms' inputs: which genes get a token as the tutorial matches them and "
         "as IDTrack reads them", args=("--label", "{label}"),
         writes=("derived/finetune/{label}/arms.tsv", "derived/tables/{label}/finetune_inputs.tsv",
                 "derived/tables/{label}/finetune_inputs_targets.tsv", "derived/tables/{label}/finetune_splits.tsv",
                 "derived/tables/{label}/finetune_inputs_sealed.tsv",
                 "derived/tables/{label}/finetune_inputs_targets_sealed.tsv"),
         after=("score_perturb", "finetune_prepare"), package=True, memory_gb=1, hours=0.5, measured=_LOGIN),
    Step("finetune_arms_compare", ".arms_compare", f"the arms' inputs against those of the stored runs ({STORED_RUNS}), "
         "row by row: the genes whose token in the arm `read` differs",
         args=("--stored", STORED_RUNS, "--label", "{label}"),
         writes=(f"derived/finetune/{{label}}/arms_against_{STORED_RUNS}.tsv",
                 f"derived/finetune/{{label}}/arms_against_{STORED_RUNS}_summary.tsv"),
         after=("finetune_arms",), reads=(STORED_FOLDER,), memory_gb=1, hours=0.5,
         measured="the stored table against a copy of itself (5,060 rows) on the login node: 0.1 s, 20 MB "
                  "(2026-12-05)"),
    *[_finetune_run(arm, seed) for arm in ("exact", "read") for seed in (1, 2, 3)],
    Step("finetune_evaluate", ".finetune", "the tutorial's metrics per test condition and the endpoint fixed in "
         "advance: the arms' paired difference on the conditions whose target exact matching pads",
         args=("evaluate", "--label", "{label}"),
         writes=("derived/tables/{label}/finetune_conditions.tsv", "derived/tables/{label}/finetune_endpoint.tsv",
                 "derived/tables/{label}/finetune_targets.tsv", "derived/tables/{label}/finetune_runs.tsv",
                 "derived/tables/{label}/finetune_endpoint_sealed.tsv",
                 "derived/tables/{label}/finetune_targets_sealed.tsv",
                 "derived/tables/{label}/finetune_runs_sealed.tsv", "derived/finetune/{label}/runs_cost.tsv"),
         after=tuple(f"finetune_{arm}_{seed}" for arm in ("exact", "read") for seed in (1, 2, 3)), package=True,
         env="exp_uc_models_gpu", force="--force", memory_gb=FT_EVAL_GB, hours=FT_EVAL_H, measured=FT_EVAL_MEASURED),
    Step("score_tokens", ".geneformer", "Geneformer V2's input by route; IDTrack's tokens against the careful route's",
         args=("--label", "{label}"),
         writes=("derived/tables/{label}/tokens_routes.tsv", "derived/tables/{label}/tokens_lines.tsv.gz",
                 "derived/tables/{label}/tokens_named.tsv", "derived/tables/{label}/tokens_routes_sealed.tsv"),
         after=("idtrack_answers",), package=True, memory_gb=6.5, hours=1,
         measured="the pilot, on the login node: about 6 minutes for the nine open libraries; exact peak 4.85 GB, "
                  "the largest resident set of one process, in a run of 9:27 minutes, measured 2026-12-07; the 17 "
                  "libraries of both halves about twice that"),
]

PUBLISH = ["derived/tables/{label}/portal_models.tsv", "derived/tables/{label}/portal_pooled.tsv",
           "derived/tables/{label}/portal_paired.tsv", "derived/tables/{label}/perturb_routes.tsv",
           "derived/tables/{label}/perturb_targets.tsv", "derived/tables/{label}/classify_routes.tsv",
           "derived/tables/{label}/classify_pooled.tsv", "derived/tables/{label}/classify_controls.tsv",
           "derived/tables/{label}/tokens_routes.tsv", "derived/tables/{label}/tokens_named.tsv",
           "derived/tables/{label}/finetune_inputs.tsv", "derived/tables/{label}/finetune_inputs_targets.tsv",
           "derived/tables/{label}/finetune_splits.tsv", "derived/tables/{label}/finetune_endpoint.tsv",
           "derived/tables/{label}/finetune_targets.tsv", "derived/tables/{label}/finetune_runs.tsv"]

# IDTrack's outcomes on the sealed half of the fold, written by the steps and read by no published table until the
# fold is opened (`idtrack-repro experiments publish --sealed`; docs/reproduce.md, "The sealed half").
SEALED = {
    "derived/answers/{label}/*.tsv.gz": "IDTrack's answers to every list's questions, both halves",
    "derived/answers/{label}/*.dating.json": "IDTrack's own dating of every list's symbols, both halves",
    "derived/labels/{label}/*.tsv.gz": "the classifier's labels per cell under every route, IDTrack's on both halves",
    "derived/labels/{label}/*.features.tsv": "the features each route feeds, IDTrack's on both halves",
    "derived/tables/{label}/classify_routes_sealed.tsv": "the classifier's outcomes on the deposits held out",
    "derived/tables/{label}/classify_pooled_sealed.tsv": "the classifier's outcomes pooled on the sealed half and both",
    "derived/tables/{label}/portal_models_sealed.tsv": "each held-out model's absent features reached by every route",
    "derived/tables/{label}/portal_features.tsv.gz": "every absent feature with each route's token, both halves",
    "derived/tables/{label}/portal_pooled_sealed.tsv": "each route's reach pooled on the sealed half and both",
    "derived/tables/{label}/portal_paired_sealed.tsv": "IDTrack against every other route on the sealed half and both",
    "derived/tables/{label}/tokens_routes_sealed.tsv": "Geneformer V2's input by route on the libraries held out",
    "derived/tables/{label}/tokens_lines.tsv.gz": "every column's token under every route, IDTrack's on both halves",
    "derived/tables/{label}/perturb_routes_sealed.tsv": "the tutorial's input by route where the screen is held out",
    "derived/tables/{label}/perturb_targets_sealed.tsv": "the screen's targets, every route's token, held out",
    "derived/tables/{label}/finetune_inputs_sealed.tsv": "the arms' inputs where the screen is held out",
    "derived/tables/{label}/finetune_inputs_targets_sealed.tsv": "each target in each arm where the screen is held out",
    "derived/tables/{label}/finetune_endpoint_sealed.tsv": "the arms' endpoint where the screen is held out",
    "derived/tables/{label}/finetune_targets_sealed.tsv": "each padded target in each arm where the screen is held out",
    "derived/tables/{label}/finetune_runs_sealed.tsv": "every run of both arms where the screen is held out",
    "derived/tables/{label}/perturb_genes.tsv.gz": "every gene of the screen with each route's token, IDTrack's on "
    "both halves",
    "derived/finetune/{label}/arms.tsv": "the two arms' inputs gene by gene, the arm `read` IDTrack's on both halves",
    "derived/tables/{label}/finetune_conditions.tsv": "the tutorial's metrics per test condition in both arms, the "
    "arm `read` IDTrack's on both halves",
}

# The sealed files that are records, line by line (one row per unit, line, gene, cell or question): the opening
# keeps each in the data root and records it by its size and SHA-256; every other sealed file is a table that the
# opening publishes into the repository (docs/reproduce.md, "The sealed half").
SEALED_RECORDS = ("derived/answers/{label}/*.tsv.gz", "derived/answers/{label}/*.dating.json",
                  "derived/labels/{label}/*.tsv.gz", "derived/labels/{label}/*.features.tsv",
                  "derived/tables/{label}/portal_features.tsv.gz", "derived/tables/{label}/tokens_lines.tsv.gz",
                  "derived/tables/{label}/perturb_genes.tsv.gz", "derived/finetune/{label}/arms.tsv")

ENVIRONMENTS = {"exp_uc_models": "environments/exp_uc_models.yml",
                "exp_uc_models_gpu": "environments/exp_uc_models_gpu.yml"}

HELPERS = {"fetch": "`fetch imports --from <table>` imports local copies of earlier fetches of the addresses "
                    "`sources.IMPORTS` names (by hand; `fetch_imported` fetches what no copy was given for)",
           "finetune": "`finetune pilot --label <v> --epochs <n>` runs the arm `exact`, seed 1, for a few epochs on a "
                       "GPU, to measure the cost of the fine-tuning steps before they are submitted"}

# The store of record (raw/ 2.5 GB) and the derived files (deposits 1.0 GB, labels, routes, tables; the fine-tuning's
# GEARS folder 3.5 GB, its six runs' predictions and best models about 3 GB, and a checkpoint of 0.4 GB per run while
# it runs), as measured.
DISK_GB = 10.5

# (pattern of a stored path, source, reproducible, why): the first that matches (experiments/sources.py).
SOURCES = [
    ("*.failed_*", "responses other than 200, kept under their own name", "stored", "a failure of one day"),
    ("celltypist.cog.sanger.ac.uk/*", "the classifier's models, by version in their path", "exact",
     "a model's file at a versioned address"),
    ("cf.10xgenomics.com/*", "the vendor's public datasets", "exact", "a published dataset's archive"),
    ("ftp.ebi.ac.uk/pub/databases/gencode/*", "GENCODE's annotation of a release", "exact", "an archived release"),
    ("dataverse.harvard.edu/*", "GEARS's files on Harvard Dataverse", "exact", "a deposited file's id"),
    ("ftp.ncbi.nlm.nih.gov/geo/*", "NCBI GEO's listings and files of the candidate series", "stored",
     "a series' files can be added or replaced"),
    ("huggingface.co/api/*", "Hugging Face's model record (downloads)", "stored", "a count of a day"),
    ("huggingface.co/*", "Geneformer's dictionaries and tokenizer on the repository's main branch", "stored",
     "a branch's file can be replaced"),
    ("raw.githubusercontent.com/*", "scGPT's perturbation tutorial, README and package settings on its main branch",
     "stored", "a branch's file can be replaced"),
    ("drive.google.com/*", "the Google Drive folder page of scGPT's pretrained whole-human model", "stored",
     "a page of one day"),
    ("drive.usercontent.google.com/*", "scGPT's pretrained whole-human model in its makers' Google Drive folder",
     "stored", "a shared folder's file can be replaced under the same id"),
    ("pypi.org/*", "PyPI's records of scgpt and cell-gears (their releases and dates)", "stored",
     "a record that grows"),
    ("pypistats.org/*", "PyPI's download counts", "stored", "a count of a day"),
    ("www.ebi.ac.uk/*", "Europe PMC's article counts", "stored", "the literature grows"),
]
