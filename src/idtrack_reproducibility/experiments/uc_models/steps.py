"""The steps of the uc_models experiment, in order (docs/experiments/uc_models.md, "How to run").

Each step is `python -m <module> <args>` with `--data <data root>` (and `--shared <data root>` where the other
experiments' stores lie elsewhere) added by the runner; a module that starts with `.` is relative to this package.
`env` names the environment (`repro`: environments/repro.yml; `exp_uc_models`: environments/exp_uc_models.yml;
`idtrack`: IDTrack's own, the package on the path); `package` marks the steps made again when IDTrack changes (their
outputs carry `{label}`, IDTrack's version); `reads` names what a step reads outside its experiment, `<location>/<path>`
of the data root; cores, memory (GB) and hours are the job's, from the measured peak plus a quarter and twice the
measured time, at least half an hour (`measured` says which run).
"""

_V = "experiments/vocabularies"
_TRUTH = "truth/homo_sapiens"
_AUTH = "experiments/authority_record/tables"


def _step(name, module, what, **k):
    d = dict(name=name, module=module, what=what, args=(), writes=(), after=(), cores=1, memory_gb=4, hours=0.5,
             fetches=False, package=False, organisms=(), env="repro", reads=(), measured="")
    d.update(k)
    return d


STEPS = [
    _step("fetch_imports", ".fetch", "files an earlier fetch of the same address holds, imported into the store",
          args=("imports", "--from", "{imports}"), writes=("raw/INDEX.tsv",), measured="seconds (login node)"),
    _step("fetch_models", ".fetch", "every model of the classifier's registry (the default model from the "
          "vocabularies store)", args=("models",), writes=("raw/celltypist.cog.sanger.ac.uk/*",), fetches=True,
          reads=(_V + "/raw/support_celltypist_models", _V + "/raw/celltypist_immune_low"),
          measured="60 files, 80 MB, 3 minutes"),
    _step("fetch_tenx", ".fetch", "the vendor's purified populations and PBMC libraries",
          args=("tenx",), writes=("raw/cf.10xgenomics.com/*",), fetches=True, reads=(_V + "/raw",),
          measured="10 files, 2 minutes"),
    _step("fetch_gencode", ".fetch", "GENCODE's annotation of the human releases from 98 on that the routes read",
          args=("gencode",), writes=("raw/ftp.ebi.ac.uk/*",), fetches=True, measured="4 files, 181 MB, 2 minutes"),
    _step("fetch_usage", ".fetch", "download and article counts", args=("usage",), writes=("raw/pypistats.org/*",),
          fetches=True, measured="8 requests"),
    _step("fetch_geo", ".fetch", "the public deposits with their authors' labels, by the rule of sources.py",
          args=("geo",), writes=("derived/geo/frame.tsv", "raw/ftp.ncbi.nlm.nih.gov/*"), fetches=True, hours=6,
          reads=("experiments/survey/records/universe_2026-11-30.jsonl",), measured="see the document"),
    _step("models", ".models", "each model's features, cell types and weights, by the classifier's own loader",
          writes=("derived/models/models.tsv",), after=("fetch_models",), env="exp_uc_models",
          measured="61 models in 2 minutes"),
    _step("portal_lists", ".portal", "one list per model of human or mouse cells against the portal's names",
          args=("prepare",), writes=("derived/lists/portal__*",), after=("models",),
          reads=(_V + "/raw/cxg_pin_7.0_hs", _V + "/raw/cxg_pin_7.0_mm")),
    _step("perturb_prepare", ".perturb", "the screen's genes, conditions and scored genes from GEARS's file",
          args=("prepare",), writes=("derived/perturb/genes.tsv",), after=("fetch_imports",), env="exp_uc_models",
          memory_gb=6, measured="1 minute"),
    _step("perturb_lists", ".perturb", "the screen's genes against scGPT's vocabulary; its targets against GEARS's genes",
          args=("lists",), writes=("derived/lists/perturb__*",), after=("perturb_prepare",),
          reads=(_V + "/raw/scgpt_vocab_mirror", _V + "/raw/scgpt_gene_info", _V + "/derived/presence")),
    _step("deposits_read", ".deposits", "the open deposits in one form", args=("read",),
          writes=("derived/deposits/index.tsv",), after=("fetch_tenx", "fetch_geo"), memory_gb=16, hours=1,
          reads=(_V + "/raw",), measured="see the document"),
    _step("deposits_lists", ".deposits", "each open deposit against the default model and Geneformer V2",
          args=("lists",), writes=("derived/lists/classify__*", "derived/lists/tokens__*"),
          after=("deposits_read", "models"), reads=(_V + "/derived/lists/gf_v2.tsv.gz", _V + "/derived/presence")),
    _step("routes", ".routes", "every route but IDTrack's on every list, the overlap dating, IDTrack's questions",
          writes=("derived/routes/*", "derived/questions/*"),
          after=("portal_lists", "perturb_lists", "deposits_lists", "fetch_gencode"), memory_gb=12, hours=3, reads=(_TRUTH + "/gtf", _TRUTH + "/core", _AUTH, _V + "/derived/presence"),
          measured="about 50 s per list after a 20 s load; two jobs (11 and 67 lists)"),
    _step("idtrack_answers", ".idtrack_answers", "IDTrack's answers to the open lists' questions",
          args=("--graph", "homo_sapiens={graph:homo_sapiens}", "--graph", "mus_musculus={graph:mus_musculus}",
                "--label", "{label}"), writes=("derived/answers/{label}/*",), after=("routes",), cores=2,
          memory_gb=8, hours=4, package=True, env="idtrack", measured="about 80 s per deposit list"),
    _step("classify", ".classify", "the classifier with majority voting on every open deposit under every route",
          args=("--label", "{label}"), writes=("derived/labels/*",), after=("idtrack_answers",), cores=2,
          memory_gb=16, hours=8, package=True, env="exp_uc_models", measured="see the document"),
    _step("score_classify", ".score", "labels against the deposits' own labels, harm beside gain, controls, pooled",
          writes=("derived/tables/classify_routes.tsv", "derived/tables/classify_pooled.tsv"), after=("classify",),
          package=True),
    _step("score_portal", ".portal", "every model against the portal's names, by class and route",
          args=("score", "--label", "{label}"), writes=("derived/tables/portal_models.tsv",),
          after=("idtrack_answers",), package=True, reads=(_AUTH, _V + "/derived/presence")),
    _step("score_perturb", ".perturb", "the tutorial's input, targets and scored pairs by route",
          args=("score", "--label", "{label}"), writes=("derived/tables/perturb_routes.tsv",),
          after=("idtrack_answers",), package=True),
    _step("score_tokens", ".geneformer", "Geneformer V2's input by route, IDTrack's copies against the careful route",
          args=("--label", "{label}"), writes=("derived/tables/tokens_routes.tsv",), after=("idtrack_answers",),
          memory_gb=8, hours=1, package=True, reads=(_AUTH,)),
]

PUBLISH = ["derived/tables/portal_models.tsv", "derived/tables/perturb_routes.tsv", "derived/tables/perturb_targets.tsv",
           "derived/tables/classify_routes.tsv", "derived/tables/classify_pooled.tsv",
           "derived/tables/classify_controls.tsv", "derived/tables/tokens_routes.tsv", "derived/tables/tokens_named.tsv"]
