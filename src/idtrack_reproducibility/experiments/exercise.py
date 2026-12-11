"""The exercises of the sealed half's code (docs/fold.md, "The exercises of the sealed code"): the steps that summarise
the sealed half run in a data root of their own, made from a run's data root, without reading an outcome of IDTrack on
a sealed unit.

    idtrack-repro experiments exercise build <standin|split> --root <folder> [--sealed-empty] [--organism <o> ...]
        <experiment> ...
    idtrack-repro experiments exercise standin <experiment> [--organism <o> ...]   (in the exercise's configuration)
    idtrack-repro experiments exercise empty <experiment> [--organism <o> ...]     (likewise)
    idtrack-repro experiments exercise units <experiment> ...        (likewise)
    idtrack-repro experiments exercise check [--against <folder>] <experiment> ...   (likewise, in each root)

`build` reads the run named by the present configuration and writes `<folder>/idtrack-repro.toml` (that run's
settings, its own data root `<folder>/data`, `[fold] exercise`) and the data root: a copy of the files of the
exercise's experiments and of those their units read (those smaller than `COPY_BELOW`), symbolic links to the run's
other files, and each `raw/` store, the truth and the graphs linked whole (no step of an exercise fetches or builds;
a folder the run keeps as a link inside an experiment's folder is farmed file by file, `_in_experiment`);
the marker `FOLD_EXERCISE`, the list `EXERCISE.tsv` of what it made, and nothing that a step of the exercise writes
(each is written anew). `check` finds a write into the run's data root through a link where it shows at the link
itself (`farm_problems`): a linked file's time of change against the one recorded at the build, a link replaced, and a
folder linked whole by its own time of change only, which moves when an entry directly in it is added or removed, not
when a file deeper in it is written or a file in it is rewritten in place. The stores linked whole are checked after an
exercise by their own checks: `experiments fetch --compare` (each experiment's store of fetched files against its
committed manifest) and `idtrack-repro check --data` (the truth, the graphs and every other file of the data
manifests, by size and sha256). The check sees a change, not its writer: a file of the run that the run's own work
changes after the build (a job of the run still running, a step rewriting a store) shows the same, so an exercise is
built from a run at rest.

- `split`: the steps that summarise IDTrack's answers (`Exercise.summaries`) run again with the sealed half withheld
  and the open half split by the second salt (`fold.EXERCISE_SALT`), with the steps that write a half into a table
  that a later step reads, and IDTrack's own answer steps whose questions follow the half (`Exercise.split_also`).
  With `--sealed-empty`, the units of the exercise that are not summaries and the units they wait for run first
  (`first_units`); then `exercise empty` rewrites the files of
  IDTrack's answers and datings that the summaries read, of every experiment whose answers they read (`answering`),
  with the answer of every question whose units all lie outside the half the code publishes left empty
  (`Exercise.emptier`, `Emptier`; `_standins/`); then the summaries run. Every file the experiments publish is then
  the same, byte for byte, as in the split without it (`check --against`), but the files declared an instrument's
  measure (`INSTRUMENT`), which `check` lists where they differ. This run reads IDTrack's own answers where the
  stand-in's route gives none.
- `standin`: the same summaries run with the label `standin` in a data root that holds no outcome of IDTrack: every
  output of a step that reads the package (but `Exercise.instruments`), under any label, is left out, and the files
  the summaries read of IDTrack's answers (`Exercise.asks`) are written by `Exercise.standin` (`exercise standin`,
  before the units run; `_standins/`) from a route of the experiment's own that asks no package, under the names of
  IDTrack's routes. With `--sealed-empty` the stand-in leaves its answers on the units sealed as drawn empty; every
  file the experiment publishes is then the same, byte for byte, as in the exercise without it (`check --against`),
  but a file the experiment declares an instrument's measure over both halves (`INSTRUMENT`), which `check` lists
  where it differs.

An exercise's units wait only for its own units, for answer steps and for steps whose outputs rest on no answer of
IDTrack, and in `split` for none that writes the halves (`closure_problems`): an experiment whose summaries or halves
another's read is exercised with it. `units` lists the units an exercise runs (for `experiments submit --only`);
`check` checks what they wrote and prints counts and file names, never a row of a file that holds a sealed unit. A
published file that holds a sealed unit is a fault, but a file independent of IDTrack (`independent_patterns`: no unit
that writes it reads the package, by the steps' declarations)."""
import csv
import dataclasses
import fnmatch
import glob
import gzip
import json
import os
import re
import shutil
import sys
import time

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import spine as S
from idtrack_reproducibility.experiments.recount import units as RC
from idtrack_reproducibility.experiments.survey import steps as SV

LABEL = "standin"
"""IDTrack's label in the exercise `standin`: every output of a step that reads IDTrack's answers carries it."""
MANIFEST = "EXERCISE.tsv"
"""The data root's list of what `build` made: the exercise, the run's data root, the time of the build, each link,
each copy (with its time of change) and each stand-in file."""
COPY_BELOW = 64 * 2 ** 20
"""Files of the exercise's experiments smaller than this (64 MiB) are copied into its data root; larger ones are
linked."""
WHOLE = ("truth", "graphs", "harness/queries", "families/d/inputs")
"""Locations of a data root linked whole (with every folder named `raw`, a store of fetched files): no step of an
exercise writes into them."""
GONE = "gone"
"""The manifest's value of a link of the run whose file was gone at the build (a link to a file no longer there): it
is linked as it is, and `check` reports the file if it is there later."""
FRESH = ("cache",)
"""Locations of a data root made empty: the caches of the truth readers, rebuilt where a step needs them."""
LABELLED = re.compile(r"(?:^|[/_-])v?(?:git-[0-9a-f]{7,}|\d+\.\d+\.\d+(?:-\d+-g[0-9a-f]{7,})?"
                      r"(?:\+[0-9A-Za-z]+(?:\.[0-9A-Za-z]+)*)?)(?=$|[/_.-])")
"""A path that carries a version label of IDTrack (`0.2.0`, `v0.1.3`, `0.1.3-258-g7ea4418`, `0.2.0+g1a2b3c4`,
`git-ac7fd58`) in a folder's or a file's name: a file of IDTrack's answers or outcomes of any version, declared or not
(a step's record beside its answers, a part left by a stopped run, an older version's answers). The run's own label,
whatever its shape, is one too (`is_outcome`'s `label`)."""
FAMILY_G = "families/g/runs/idtrack*"
"""Family G's runs of IDTrack, which the tools experiment scores (`_standins/tools.py` writes their stand-in)."""


@dataclasses.dataclass
class Exercise:
    """How one experiment is exercised.

    - `asks`: its steps that ask IDTrack (their outputs, under any label, lie in no stand-in root);
    - `summaries`: its steps that read IDTrack's answers and summarise them, run in both exercises;
    - `split_also`: the steps run again in the split before them: those that write a half into a table a later step
      reads, and IDTrack's own answer steps whose questions follow the half;
    - `instruments`: its steps that read the package and neither ask it for an answer nor summarise one (they stay as
      the run made them);
    - `units`: the columns of its tables that hold its unit of the fold (`check` reads them);
    - `kept`: files of its folder that rest on a step reading the package but that a summary reads for something
      else (paths under the experiment's folder), kept in the stand-in's data root;
    - `standin`: writes the files of IDTrack's answers that its summaries read (`Standin`); None for an experiment
      that asks nothing, or whose stand-in is not written yet (the exercise `standin` refuses it);
    - `not_reached`: what of its summaries' code the stand-in's answers leave unrun, where its route answers fewer
      questions than IDTrack asks (`check` prints it in `standin`, so that the exercise claims no more than it ran);
    - `emptier`: in the second run of the exercise `split`, rewrites the files of IDTrack's answers and datings that
      its summaries read with the answers outside the half the code publishes left empty (`Emptier`); None for an
      experiment that asks nothing (the second run refuses an experiment that asks IDTrack and has none)."""

    asks: tuple = ()
    summaries: tuple = ()
    split_also: tuple = ()
    instruments: tuple = ()
    units: tuple = ("unit",)
    kept: tuple = ()
    standin: object = None
    not_reached: str = ""
    emptier: object = None


NOT_EXERCISED = {
    "integration": "its twelve datasets are of the open half and it has no sealed counterpart",
    "practice": "IDTrack dates the articles' inputs as an instrument, on both halves; it judges no answer by half",
}
"""The experiments neither exercise runs, and why."""
NOT_RUN = {"uc_models": ("finetune_arms", "finetune_exact_1", "finetune_exact_2", "finetune_exact_3", "finetune_read_1",
                         "finetune_read_2", "finetune_read_3", "finetune_evaluate"),
           "crossmodal": ("network_dating",)}
"""Steps that read IDTrack's answers and that neither exercise runs: uc_models' fine-tuning, whose runs of the arm `read`
need a GPU and whose evaluation reads every run (its tables are written by the screen's half, as the experiment's
other summaries); and a step that fetches, since an
exercise fetches nothing (`build` refuses it): crossmodal's `network_dating`, which fetches the translations of the
release it checks each table against."""

EXERCISES = {}
"""{experiment: Exercise}, filled below; `_standins/` sets each `standin`."""


def _x(name, **kw):
    EXERCISES[name] = Exercise(**kw)


_x("authority_record", asks=("answers_retired", "answers_symbols"),
   summaries=("score_retired", "score_symbols", "cases"),
   split_also=("ensembl_ids", "lines", "answers_symbols"), instruments=("held_out",), units=("unit",))
_x("connected", asks=("census", "answers", "answers_controls", "pairs_answers", "kinds"),
   summaries=("score", "controls", "pairs_support", "paired"), units=("identifier", "accession"))
_x("contests", asks=("reference", "scheme_readings", "key_continuity", "reference_held_out"),
   summaries=("counts", "contests", "fresh_continued", "held_out"), units=("unit",),
   # the truths table of an earlier run, read for the molecules' libraries it judged
   kept=(S.declaration("contests").JUDGED_BEFORE.replace("{experiments}/contests/", ""),),
   not_reached="the stand-in writes the key continuity (`<label>/keys/<organism>.tsv`) and the scheme readings "
               "(`<label>/schemes/homo_sapiens.tsv` and its twin) as their header alone, so `contests` runs the "
               "scheme rules (`tables.scheme_rules`) and the statement by keys on no reading, the same in both "
               "passes; the split exercise runs them on IDTrack's own readings")
_x("crossmodal", asks=("answers",),
   summaries=tuple(f"{t}_score" for t in ("legacy", "mutations", "arrays", "guides", "chromatin", "proteomes",
                                          "network", "pqtl", "antibodies"))
   + ("legacy_biotype", "legacy_cases", "mutations_breakdown", "chromatin_outcome", "network_edges", "pqtl_calls",
      "report"),
   not_reached="the stand-in dates no table (each row of the self-dated tables has no band and every string not "
               "found), so the dating's branch of `report` runs on no dating, the same in both passes; the split "
               "exercise runs it on IDTrack's own datings",
   split_also=tuple(f"{t}_units" for t in ("legacy", "mutations", "arrays", "guides", "chromatin", "proteomes",
                                           "network", "pqtl", "antibodies")), units=("unit",))
_x("expression_twice", asks=("routes_idtrack",), summaries=("score",), units=("id",))
_x("joins", asks=(), summaries=("pairs",), units=("unit",))
_x("knowledge", asks=("answers",), summaries=("score", "places_score", "signatures", "genesets", "checks", "report"),
   units=("unit",))
_x("portal", asks=("answers",), summaries=("score",), split_also=("truth",), units=("lineage_unit",))
_x("rebuild", asks=("answers",), summaries=("compare", "judge"),
   split_also=("step_homo_sapiens", "step_mus_musculus", "step_sus_scrofa"), units=("unit",))
_x("record", asks=("answers",), summaries=("agree", "facts"), units=("unit",))
_x("recount", asks=("answers", "undated_call"), summaries=RC.units_of("score") + ("retired", "tables", "intervals"),
   split_also=RC.units_of("truth"), units=("a_gene", "gene_id"))
_x("reliability", asks=("answers",), summaries=("tables",), units=("unit",))
_x("sequence", asks=("answers", "harness"), summaries=("harness_score", "score", "score_no_harness", "score_ensembl",
                                                        "summary"),
   split_also=("units", "evaluate", "evaluate_ensembl"), units=("lineage",),
   not_reached="the stand-in answers no line of the harness (`harness/<label>/<organism>/answers`: the null rule), "
               "so `harness_score` and `score`'s reading of the harness lines run on no answer, the same in both "
               "passes; the split exercise runs them on IDTrack's own answers")
_x("survey", asks=("dating", "census_dating", "census_conversions",
                   *(f"census_conversions_{i}of{SV.SHARDS}" for i in range(SV.SHARDS)), "instance_opening"),
   summaries=("summary", "census_conversions_plan", "census_analysis"), units=("series", "accession"),
   not_reached="the stand-in answers no string of the census's conversion tables "
               "(`records/census/conversions/idtrack-<label>/`: every answer null), so `census_analysis`'s analysis "
               "of the conversions runs on no answer, the same in both passes; the split exercise runs it on "
               "IDTrack's own conversions")
_x("tools", asks=("idtrack_routes",), summaries=("score", "blocks"), units=("lineage", "unit"),
   not_reached="`blocks` reads family G's scored folder of IDTrack, which the stand-in fills from Ensembl REST's: "
               "REST answers G's web tier only (10.6 to 12.8 % of G's kept lines by organism, measured on G's "
               "stored runs on 2026-12-05), so on the local tier's lines IDTrack's columns of `blocks.tsv` count "
               "every line as `missing` (no right, wrong, undetermined or error is counted there) and "
               "`blocks_idtrack.tsv` holds no row of the local tier; `score` and `blocks`' rows of the other "
               "subjects run on every line")
_x("uc_gwas", asks=("answers", "control_answers"),
   summaries=("score", "trend", "examples", "enrich", "control_score", "report"),
   split_also=("units", "control_routes"), units=("pmid", "gene_id"))
_x("uc_lists", asks=("answers",), summaries=("score", "endtoend"), split_also=("vendor", "published", "reference"),
   units=("members",))
_x("uc_lncrna", asks=("answers", "signature_answers", "signature_answers_sealed"),
   summaries=("score", "signature_scores", "signature_scores_sealed", "report"),
   split_also=("papers", "truth", "signature_choice", "signature_choice_sealed", "signature_routes",
               "signature_routes_sealed", "signature_answers", "signature_answers_sealed"), units=("unit",))
_x("uc_models", asks=("idtrack_answers",),
   summaries=("classify", "score_classify", "score_portal", "score_portal_pooled", "score_perturb", "score_tokens"),
   split_also=("portal_lists", "perturb_lists", "deposits_lists"), units=("unit", "model"))
_x("vocabularies", asks=("answers_idtrack",), summaries=("score",), split_also=("answers_walk", "answers_idtrack"),
   units=("query",),
   not_reached="the stand-in's walk answers no symbol token (status `none`) and dates no list "
               "(`dating_idtrack_<label>.tsv`: the null rule), so `score`'s rows of the symbol vocabularies and its "
               "reading of IDTrack's dating run on no answer, the same in both passes; the split exercise runs them on "
               "IDTrack's own answers")


# --- the steps of an exercise ---------------------------------------------------------------------------------------


def steps_of(name, mode):
    """The step names an exercise runs for an experiment, in the experiment's order."""
    ex = EXERCISES[name]
    want = set(ex.summaries) | (set(ex.split_also) if mode == "split" else set())
    return [s.name for s in S.declaration(name).STEPS if s.name in want]


def exercise_units(names, mode, organisms=None):
    """The units an exercise runs: its steps, for `organisms` where a step runs once per organism (default: all)."""
    us = S.units(sorted(set(names) | _read_by(names)))
    out = []
    for n in names:
        want = set(steps_of(n, mode))
        for u in us.values():
            if u.experiment == n and u.step.name in want and (not organisms or not u.organism
                                                              or u.organism in organisms):
                out.append(u)
    return out


def _read_by(names):
    """The experiments whose units `names`' units wait for (their declarations are needed to resolve the waits)."""
    out = set()
    for n in names:
        for s in S.declaration(n).STEPS:
            out.update(a.split(":")[0] for a in s.after if ":" in a)
    return out


def _patterns(unit, label):
    """The data-root paths (glob patterns) of a unit's declared outputs, `label` filled (`*`: any label)."""
    out = []
    for w in unit.step.writes:
        p = w.replace("{label}", label).replace("{organism}", unit.organism or "*")
        out.append(os.path.join("experiments", unit.experiment, p))
    return out


def _outcome_steps():
    """{experiment: names of its steps whose outputs rest on IDTrack's answers}: every step that reads the package,
    but the instruments."""
    out = {}
    for n in S.experiment_names():
        inst = set(EXERCISES[n].instruments) if n in EXERCISES else set()
        out[n] = {s.name for s in S.declaration(n).STEPS if s.package and s.name not in inst}
    return out


def _outcome_patterns():
    """The data-root patterns of every output of every step whose outputs rest on IDTrack's answers, any label."""
    steps = _outcome_steps()
    return [p for n, names in steps.items() for s in S.declaration(n).STEPS if s.name in names
            for p in _patterns(S.Unit(n, s), "*")]


def _kept():
    return {os.path.join("experiments", n, k) for n, ex in EXERCISES.items() for k in ex.kept}


def labelled(rel, label):
    """Whether a path carries the label `label` as a name's part of its own (between `/`, `_`, `-` or `.`)."""
    return bool(label) and re.search(rf"(?:^|[/_.-]){re.escape(label)}(?=$|[/_.-])", rel) is not None


def is_outcome(rel, patterns=None, kept=None, label=None):
    """Whether a data-root path holds an outcome of IDTrack (left out of the stand-in's data root): an output of a
    step that reads the package, a path labelled with a version of IDTrack or with the run's label `label`, or family
    G's runs of IDTrack; the files of `Exercise.kept` excepted."""
    if rel in (_kept() if kept is None else kept):
        return False
    if rel.startswith(("experiments" + os.sep, "families" + os.sep)) and (LABELLED.search(rel) or labelled(rel, label)):
        return True
    return any(fnmatch.fnmatch(rel, q) for q in (patterns if patterns is not None else _outcome_patterns())
               + [FAMILY_G + "/*"])


def first_units(units):
    """The units of a split that run before IDTrack's answers are emptied: every unit that is not a summary (the
    steps that write the halves into tables, which the emptiers read the units from, and IDTrack's own answer steps
    whose questions follow the half) and every unit of the exercise they wait for, at any remove."""
    by_id = {u.id: u for u in units}
    keep = {u.id for u in units if u.step.name not in EXERCISES[u.experiment].summaries}
    todo = list(keep)
    while todo:
        for d in by_id[todo.pop()].after:
            if d in by_id and d not in keep:
                keep.add(d)
                todo.append(d)
    return [u for u in units if u.id in keep]


def answering(units, names):
    """The experiments whose answers to IDTrack an exercise's units read: those exercised that ask IDTrack, and those
    whose answer steps a unit waits for (in the second run of `split`, each has its answers emptied)."""
    out = {n for n in names if EXERCISES[n].asks}
    for u in units:
        for d in u.after:
            e, step = d.split(":")[:2]
            if e in EXERCISES and step in EXERCISES[e].asks:
                out.add(e)
    return sorted(out)


def closure_problems(units, names, mode):
    """The waits of an exercise's units that it cannot meet: each unit waits only for units of the exercise, for
    steps whose outputs rest on no answer of IDTrack, and for answer steps (in `standin`, of an experiment it writes
    the stand-in of); in `split`, a step that writes a half into a table (`Exercise.split_also`) runs in it too."""
    outcome = _outcome_steps()
    ids = {u.id for u in units}
    out = []
    for u in units:
        for d in u.after:
            e, step = d.split(":")[:2]
            if d in ids:
                continue
            if mode == "split" and e in EXERCISES and step in EXERCISES[e].split_also:
                out.append(f"{u.id} waits for {d}, which writes the halves: exercise {e} with it")
                continue
            if step not in outcome.get(e, ()):
                continue
            if e in EXERCISES and step in EXERCISES[e].asks and (mode == "split" or e in names):
                continue
            out.append(f"{u.id} waits for {d}, which rests on IDTrack's answers: exercise {e} with it")
    return out


# --- build ----------------------------------------------------------------------------------------------------------


def _toml(d, prefix=""):
    """A TOML text of a nested dict of strings, numbers, booleans and lists of them."""
    def val(v):
        if isinstance(v, bool):
            return "true" if v else "false"
        if isinstance(v, (int, float)):
            return repr(v)
        if isinstance(v, list):
            return "[" + ", ".join(val(x) for x in v) + "]"
        return json.dumps(str(v))
    lines, subs = [], []
    for k, v in d.items():
        (subs if isinstance(v, dict) else lines).append((k, v))
    out = [f"[{prefix}]"] if prefix and lines else []
    out += [f"{k} = {val(v)}" for k, v in lines]
    for k, v in subs:
        out += ([""] if out else []) + _toml(v, f"{prefix}.{k}" if prefix else k).splitlines()
    return "\n".join(out) + "\n"


def exercise_config(mode, source, label):
    """The configuration of an exercise's data root (a dict): the run's settings of experiments, jobs and external
    inputs, every path absolute, its own data root, `[fold] exercise`, and the label of IDTrack (`LABEL` in the
    exercise `standin`, the run's `label` in the exercise `split`)."""
    raw = source.raw
    exp = {k: v for k, v in raw.get("experiments", {}).items() if k not in ("python", "label")}
    exp["graphs"] = S.graphs_folder()
    for key in ("idtrack_source", "rscript"):
        if key in exp:
            exp[key] = S._program(exp[key]) if key == "rscript" else S._from_config(exp[key])
    exp["python"] = {k: S._program(v) for k, v in raw.get("experiments", {}).get("python", {}).items()}
    exp["label"] = LABEL if mode == "standin" else label
    jobs = json.loads(json.dumps(raw.get("jobs", {})))
    if jobs.get("python"):
        jobs["python"] = S._program(jobs["python"])
    jobs["name_prefix"] = source.name_prefix + "ex_"
    data = {"root": "data"}
    for loc in CFG.LOCATIONS:  # a location the run keeps outside its data root is read where it is
        if loc in raw.get("data", {}) and loc not in ("experiments", "cache"):
            data[loc] = getattr(source, loc)
    out = {"data": data, "fold": {"exercise": mode}, "experiments": exp, "jobs": jobs}
    if raw.get("sources"):  # external inputs, read where the run's configuration names them
        out["sources"] = {k: S._from_config(v) for k, v in raw["sources"].items()}
    return out


def build(mode, root, names, organisms=None, sealed_empty=False, out=print):
    """Make an exercise's data root from the run of the present configuration (module docstring)."""
    if mode not in FO.EXERCISES:
        raise SystemExit(f"an exercise is one of {', '.join(FO.EXERCISES)}")
    if FO.exercise():
        raise SystemExit("the present configuration is an exercise's: build from a run's configuration")
    bad = [n for n in names if n not in EXERCISES]
    if bad:
        raise SystemExit(f"not exercised: {', '.join(bad)}"
                         + "".join(f" ({n}: {NOT_EXERCISED[n]})" for n in bad if n in NOT_EXERCISED))
    if mode == "standin":
        lacking = [n for n in names if EXERCISES[n].asks and EXERCISES[n].standin is None]
        if lacking:
            raise SystemExit(f"no stand-in is written for {', '.join(lacking)} yet")
    source = CFG.get()
    outside = [loc for loc in FO.WRITTEN if loc not in FRESH and not FO.inside(getattr(source, loc), source.root)]
    if outside:  # the farm copies the run's data root alone: such a location would be the run's own in the exercise
        raise SystemExit("an exercise is built from a run whose written locations lie inside its data root "
                         f"{source.root}: " + "; ".join(f"{FO.moved_by(loc)} puts {loc} at {getattr(source, loc)}"
                                                        for loc in outside))
    src = os.path.realpath(source.root)
    root = os.path.abspath(root)
    real = os.path.realpath(root)
    if real == src or real.startswith(src + os.sep) or src.startswith(real + os.sep):
        raise SystemExit("an exercise's folder lies neither inside the run's data root nor around it")
    if os.path.exists(root) and os.listdir(root):
        raise SystemExit(f"{root} is not empty: an exercise is built into a new folder")
    units = exercise_units(names, mode, organisms)
    fetching = [u.id for u in units if u.step.fetches or u.experiment == "idtrack"]
    if fetching:
        raise SystemExit(f"an exercise neither fetches nor builds: {', '.join(fetching)}")
    waits = closure_problems(units, names, mode)
    if waits:
        raise SystemExit("; ".join(waits))
    if mode == "split" and sealed_empty:
        lacking = [n for n in answering(units, names) if EXERCISES[n].emptier is None]
        if lacking:
            raise SystemExit(f"no emptier is written for {', '.join(lacking)} yet")
    label = S.label()
    config = exercise_config(mode, source, label)
    leave = [p for u in units for p in _patterns(u, config["experiments"]["label"])]
    outcome = None
    if mode == "standin":
        patterns, kept = _outcome_patterns(), _kept()
        outcome = lambda rel: is_outcome(rel, patterns, kept, label)  # noqa: E731
    data = os.path.join(root, "data")
    os.makedirs(data, exist_ok=True)
    made = time.time()
    with open(os.path.join(root, "idtrack-repro.toml"), "w") as fh:
        fh.write(f"# An exercise of the fold ({mode}{', sealed-empty' if sealed_empty else ''}) made from {source.path}"
                 "\n" + _toml(config))
    rows, left = _farm(src, data, leave, set(names) | _read_by(names), outcome)
    with open(os.path.join(data, FO.MARKER), "w") as fh:
        fh.write(mode + "\n")
    with open(os.path.join(data, MANIFEST), "w") as fh:
        fh.write("what\tpath\tvalue\n")
        fh.write(f"exercise\t\t{mode}{' sealed-empty' if sealed_empty else ''}\n")
        fh.write(f"source\t{src}\t{label}\n")
        fh.write(f"made\t\t{made:.3f}\n")
        fh.write(f"organisms\t\t{','.join(organisms or ())}\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    n = {k: sum(1 for r in rows if r[0] == k) for k in ("link", "copy")}
    out(f"{root}: {n['copy']} files copied, {n['link']} linked, {len(left)} files of the run left out")
    env = f"IDTRACK_REPRO_CONFIG={os.path.join(root, 'idtrack-repro.toml')} idtrack-repro experiments"
    if mode == "standin":  # a stand-in for each experiment that asks IDTrack; one that asks nothing has none
        for name in names:
            if EXERCISES[name].asks:
                out(f"{env} exercise standin {name}")
    if mode == "split" and sealed_empty:  # the answers are emptied once the steps that ask follow the half
        first = first_units(units)
        if first:
            out(f"{env} submit --only " + " ".join(u.id for u in first))
        for name in answering(units, names):
            out(f"{env} exercise empty {name}")
        out(f"{env} submit --only " + " ".join(u.id for u in units if u not in first))
    else:
        out(f"{env} submit --only " + " ".join(u.id for u in units))
    return units


def _in_experiment(rel):
    """Whether a folder of a data root lies inside an experiment's own folder (`experiments/<name>/...`): a folder
    there that the run keeps as a link (an older version's outputs placed elsewhere, say) is farmed file by file, as
    any folder of the experiment, so that the same rules leave out its outcomes and nothing is written through it."""
    parts = rel.split(os.sep)
    return len(parts) > 2 and parts[0] == "experiments"


def _farm(src, data, leave, copied, outcome=None):
    """Copy and link the run's data root `src` into `data` (module docstring): the small files of the experiments
    `copied` are copied, every other file linked (a link of the run whose file is gone, as it is: `GONE`); the files
    matching `leave` or `outcome` are left out. Returns (rows of the manifest: (`link` | `copy`, path, time of change
    in ns or `GONE`), files left out). A linked folder of IDTrack's outcomes is left out whole, but one that holds a
    file an exercise keeps (`Exercise.kept`) is descended, so that the kept file reaches the stand-in's root and the
    folder's other files are left out one by one."""
    rows, left = [], []
    kept = _kept() if outcome else set()
    for dp, dns, fns in os.walk(src, followlinks=True):  # a linked folder is descended only where kept below
        rel = os.path.relpath(dp, src)
        here = os.path.join(data, rel) if rel != "." else data
        keep = []
        for d in sorted(dns):
            r = os.path.normpath(os.path.join(rel, d))
            if r in FRESH:
                os.makedirs(os.path.join(here, d), exist_ok=True)
            elif outcome and os.path.islink(os.path.join(dp, d)) and (outcome(r) or fnmatch.fnmatch(r, FAMILY_G)) \
                    and not any(k.startswith(r + os.sep) for k in kept):
                left.append(r)  # a linked folder of IDTrack's outcomes: left out whole, unless it holds a kept file
            elif d == "raw" or r in WHOLE or r.startswith("graphs") or (
                    os.path.islink(os.path.join(dp, d)) and not _in_experiment(r)):
                os.symlink(os.path.realpath(os.path.join(dp, d)), os.path.join(here, d))
                rows.append(("link", r, ""))
            else:
                os.makedirs(os.path.join(here, d), exist_ok=True)
                keep.append(d)
        dns[:] = keep
        for f in sorted(fns):
            r = os.path.normpath(os.path.join(rel, f))
            if (rel == "." and f in (FO.MARKER, MANIFEST)) or any(fnmatch.fnmatch(r, p) for p in leave) \
                    or (outcome and outcome(r)):
                left.append(r)
                continue
            p = os.path.join(dp, f)
            if not os.path.exists(p):  # a link of the run whose file is gone: linked as it is, its absence recorded
                os.symlink(os.path.realpath(p), os.path.join(here, f))
                rows.append(("link", r, GONE))
                continue
            st = os.stat(p)
            parts = r.split(os.sep)
            mine = len(parts) > 2 and parts[0] == "experiments" and parts[1] in copied
            if os.path.islink(p) or st.st_size >= COPY_BELOW or not mine:
                os.symlink(os.path.realpath(p), os.path.join(here, f))
                rows.append(("link", r, st.st_mtime_ns))
            else:
                shutil.copy2(p, os.path.join(here, f))
                rows.append(("copy", r, os.stat(os.path.join(here, f)).st_mtime_ns))
    return rows, left


def manifest(data=None):
    """The rows of an exercise's data root's list (`MANIFEST`) and of its lists of stand-in files (`STANDINS`)."""
    data = data or CFG.get().root
    rows = read_tsv(os.path.join(data, MANIFEST))
    for p in sorted(glob.glob(os.path.join(data, STANDINS, "*.tsv"))) + sorted(glob.glob(os.path.join(data, EMPTIED,
                                                                                                       "*.tsv"))):
        rows += read_tsv(p)
    return rows


def _exercise_of(data=None):
    """The exercise a data root was built for, as its list names it (`split`, `standin sealed-empty`, ...)."""
    rows = read_tsv(os.path.join(data or CFG.get().root, MANIFEST))
    return next(r["value"] for r in rows if r["what"] == "exercise")


def sealed_empty(data=None):
    """Whether the exercise's data root is the second run (built with `--sealed-empty`)."""
    return _exercise_of(data).endswith("sealed-empty")


def farm_problems(data=None):
    """Writes into the run's data root through a link of the exercise's, as (path, what): a linked file changed after
    the build, a link replaced, a folder linked whole whose own time of change is after the build (an entry directly
    in it added or removed; a write deeper in it is not seen here: module docstring). A change by the run's own work
    after the build shows the same: the check sees the change, not its writer."""
    data = data or CFG.get().root
    rows = manifest(data)
    made = float(next(r["value"] for r in rows if r["what"] == "made"))
    out = []
    for r in rows:
        if r["what"] != "link":
            continue
        p = os.path.join(data, r["path"])
        if not os.path.islink(p):
            if r["value"]:
                continue  # a linked file a step replaced by renaming (a stamp): the run's file is untouched
            out.append((r["path"], "a linked folder is no longer a link"))
            continue
        target = os.path.realpath(p)
        if r["value"] == GONE:
            if os.path.lexists(target):
                out.append((r["path"], "the run's file, absent at the build, is there now (written through the link?)"))
        elif r["value"] and os.path.exists(target) and os.stat(target).st_mtime_ns != int(r["value"]):
            out.append((r["path"], "the run's file changed after the build (written through the link?)"))
        elif not r["value"] and os.path.getmtime(target) > made:
            out.append((r["path"], "the run's folder changed after the build"))
    return out


# --- stand-ins ------------------------------------------------------------------------------------------------------


STANDINS = "EXERCISE_standins"
"""The data root's folder of the lists of stand-in files, one per run of `exercise standin`."""


@dataclasses.dataclass
class Standin:
    """What a stand-in writer is given: the experiment, the organisms to write, and whether to leave the answers on
    units sealed as drawn empty. It reads the exercise's own data root (`path`) and writes there (`dst`)."""

    experiment: str
    organisms: tuple
    sealed_empty: bool
    written: list = dataclasses.field(default_factory=list)

    def path(self, *parts):
        return os.path.join(S.exp_root(self.experiment), *parts)

    def dst(self, *parts):
        p = self.path(*parts)
        if os.path.lexists(p):
            raise SystemExit(f"a stand-in would replace {p}")
        os.makedirs(os.path.dirname(p), exist_ok=True)
        self.written.append(p)
        return p

    def data_path(self, *parts):
        """A path of the exercise's data root (outside the experiment's folder: family G's runs)."""
        return os.path.join(CFG.get().root, *parts)

    def data_dst(self, *parts):
        """A path of family G's runs of IDTrack to write (`FAMILY_G`), the only place outside an experiment's folder
        that a stand-in writes."""
        rel = os.path.join(*parts)
        if not fnmatch.fnmatch(rel, FAMILY_G + "/*"):
            raise SystemExit(f"a stand-in writes outside its experiment only family G's runs of IDTrack, not {rel}")
        p = self.data_path(rel)
        if os.path.lexists(p):
            raise SystemExit(f"a stand-in would replace {p}")
        os.makedirs(os.path.dirname(p), exist_ok=True)
        self.written.append(p)
        return p

    def empty(self, unit):
        """Whether the stand-in's answer for a question of `unit` is left empty (the second run, sealed units)."""
        return self.sealed_empty and bool(unit) and FO.drawn(str(unit)) == "sealed"


def standin(name, organisms=None, out=print):
    """Write an experiment's stand-in files in the exercise's data root (`exercise standin`), and their list."""
    if FO.exercise() != "standin":
        raise SystemExit("exercise standin runs in the configuration of an exercise standin")
    if name not in EXERCISES or EXERCISES[name].standin is None:
        raise SystemExit(f"no stand-in is written for {name}" + (": it asks IDTrack nothing" if name in EXERCISES
                                                                  and not EXERCISES[name].asks else ""))
    rows = manifest()
    emptied = sealed_empty()
    if not organisms:
        organisms = [o for o in next((r["value"] for r in rows if r["what"] == "organisms"), "").split(",") if o]
    if not organisms:
        organisms = sorted({o for s in S.declaration(name).STEPS if s.name in EXERCISES[name].asks
                            for o in s.organisms})
    ctx = Standin(name, tuple(organisms), emptied)
    lst = os.path.join(CFG.get().root, STANDINS, "_".join([name] + list(organisms)) + ".tsv")
    if os.path.exists(lst):
        raise SystemExit(f"{lst} exists: the stand-in of {name} is written")
    EXERCISES[name].standin(ctx)
    os.makedirs(os.path.dirname(lst), exist_ok=True)
    with open(lst + ".tmp", "w") as fh:
        fh.write("what\tpath\tvalue\n")
        for p in ctx.written:
            fh.write(f"standin\t{os.path.relpath(p, CFG.get().root)}\t{os.path.getsize(p)}\n")
    os.replace(lst + ".tmp", lst)
    out(f"{name}: {len(ctx.written)} stand-in files{' (sealed units empty)' if emptied else ''}")
    return ctx.written


# --- the second run of the split ------------------------------------------------------------------------------------


EMPTIED = "EXERCISE_emptied"
"""The data root's folder of the lists of files `exercise empty` rewrote, one per experiment."""


@dataclasses.dataclass
class Emptier:
    """What an emptier is given in the second run of the exercise `split`: the experiment and the organisms. It reads
    IDTrack's answers and datings as the data root holds them (`path`, `data_path`), and writes each file it changes
    anew at `out(path)`, which `empty` then puts in the file's place (never through a link), with the answer of every
    question whose units all lie outside the half the code publishes (`empty(unit)`: withheld, or sealed by the second
    salt) left empty and every other row as it was."""

    experiment: str
    organisms: tuple
    written: list = dataclasses.field(default_factory=list)

    def path(self, *parts):
        return os.path.join(S.exp_root(self.experiment), *parts)

    def data_path(self, *parts):
        return os.path.join(CFG.get().root, *parts)

    def out(self, path):
        """The file to write in place of `path`: a file of the experiment's folder or of family G's runs of IDTrack
        (`FAMILY_G`), in a folder of the exercise's own data root."""
        data = os.path.realpath(CFG.get().root)
        rel = os.path.relpath(os.path.abspath(path), CFG.get().root)
        mine = rel.startswith(os.path.join("experiments", self.experiment) + os.sep) \
            or fnmatch.fnmatch(rel, FAMILY_G + "/*")
        if not mine or not os.path.realpath(os.path.dirname(path)).startswith(data + os.sep):
            raise SystemExit(f"an emptier rewrites only its experiment's files in the exercise's own folders: {rel}")
        if path in self.written:
            raise SystemExit(f"{rel} is rewritten twice")
        self.written.append(path)
        return path + ".emptied.tmp"

    @staticmethod
    def empty(unit):
        return bool(unit) and FO.fold(str(unit)) != "open"


def empty(name, organisms=None, out=print):
    """Rewrite an experiment's files of IDTrack's answers and datings in the second run of the exercise `split`
    (`exercise empty`), once the steps of the exercise that ask IDTrack ran, and before its summaries; list them."""
    if FO.exercise() != "split" or not sealed_empty():
        raise SystemExit("exercise empty runs in the configuration of an exercise split built with --sealed-empty")
    ex = EXERCISES.get(name)
    if ex is None or ex.emptier is None:
        raise SystemExit(f"no emptier is written for {name}")
    rows = manifest()
    if not organisms:
        organisms = [o for o in next((r["value"] for r in rows if r["what"] == "organisms"), "").split(",") if o]
    if not organisms:  # as `standin`: the organisms of the experiment's answer steps
        organisms = sorted({o for s in S.declaration(name).STEPS if s.name in EXERCISES[name].asks
                            for o in s.organisms})
    lst = os.path.join(CFG.get().root, EMPTIED, "_".join([name] + list(organisms)) + ".tsv")
    if os.path.exists(lst):
        raise SystemExit(f"{lst} exists: the answers of {name} are emptied")
    us = S.units(sorted({name} | _read_by([name])))
    asking = [u for u in us.values() if u.experiment == name and u.step.name in ex.asks
              and (not organisms or not u.organism or u.organism in organisms)]
    before = {u.id: S.status(u, us)[0] for u in asking}
    waiting = [u.id for u in asking if u.step.name in ex.split_also and before[u.id] != "current"]
    if waiting:
        raise SystemExit(f"the steps that ask IDTrack in the exercise run first: {', '.join(waiting)}")
    ctx = Emptier(name, tuple(organisms))
    ex.emptier(ctx)
    for p in ctx.written:
        os.replace(p + ".emptied.tmp", p)
    for u in asking:  # the answer steps' stamps record the files as they now are
        outs = {os.path.abspath(x) for ps in S.outputs(u).values() for x in ps}
        if before[u.id] == "current" and outs & {os.path.abspath(p) for p in ctx.written}:
            old = S.read_stamp(u) or {}
            S.write_stamp(u, us, old.get("seconds", 0), peak=old.get(S.PEAK))
    os.makedirs(os.path.dirname(lst), exist_ok=True)
    with open(lst + ".tmp", "w") as fh:
        fh.write("what\tpath\tvalue\n")
        for p in ctx.written:
            fh.write(f"emptied\t{os.path.relpath(p, CFG.get().root)}\t{os.path.getsize(p)}\n")
    os.replace(lst + ".tmp", lst)
    out(f"{name}: {len(ctx.written)} files of IDTrack's answers rewritten, empty outside the published half")
    return ctx.written


def read_tsv(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path, rows, columns):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "wt", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=columns, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


# --- check ----------------------------------------------------------------------------------------------------------

TEXT = (".tsv", ".tsv.gz", ".csv", ".json", ".jsonl", ".md", ".txt")
HALF_COLUMNS = ("half", "fold", "scope", "members_half")
COUNT_COLUMNS = ("judged_units", "units", "n_units")


def _open_text(path):
    return gzip.open(path, "rt", newline="") if path.endswith(".gz") else open(path, newline="")


def scan(path, unit_columns):
    """(cells reading `withheld`, units sealed as drawn in the cells of a unit column) of one file. A cell is one
    unit, or several joined by `;` (a members cell); a bar is part of a unit (the cross-modal tables'
    `<symbol>|<NCBI gene>`, drawn whole)."""
    withheld = sealed = 0

    def unit_cell(v):
        return sum(1 for x in str(v).split(";") if x and FO.drawn(x) == "sealed")

    def walk(o, key=None):
        nonlocal withheld, sealed
        if isinstance(o, dict):
            for k, v in o.items():
                walk(v, k)
        elif isinstance(o, list):
            for v in o:
                walk(v, key)
        elif o is not None:
            withheld += str(o) == FO.WITHHELD
            if key in unit_columns:
                sealed += unit_cell(o)
    if path.endswith(".parquet"):
        import pandas as pd
        df = pd.read_parquet(path)
        withheld = int((df.astype(str) == FO.WITHHELD).to_numpy().sum())
        for c in unit_columns:
            if c in df.columns:
                sealed += sum(unit_cell(v) for v in df[c].dropna())
        return withheld, sealed
    with _open_text(path) as fh:
        if path.endswith((".tsv", ".tsv.gz", ".csv")):
            rd = csv.DictReader(fh, delimiter="," if path.endswith(".csv") else "\t")
            for r in rd:
                walk(r)
        elif path.endswith(".jsonl"):
            for line in fh:
                if line.strip():
                    walk(json.loads(line))
        elif path.endswith(".json"):
            walk(json.load(fh))
        else:
            withheld += fh.read().count(FO.WITHHELD)
    return withheld, sealed


def _written(data, name, rows):
    """The files of an experiment's folder in an exercise's data root that the exercise's steps wrote: every real file
    that is not a copy `build` made, or a copy changed since (`rows`: the manifest's); the spine's records of its units
    (`.stamps/`, `logs/`) are not a step's output and are not read."""
    copies = {r["path"]: int(r["value"]) for r in rows if r["what"] == "copy"}
    out = []
    for dp, dns, fns in os.walk(os.path.join(data, "experiments", name)):
        dns[:] = [d for d in dns if not os.path.islink(os.path.join(dp, d))
                  and not (dp == os.path.join(data, "experiments", name) and d in (".stamps", "logs"))]
        for f in fns:
            p = os.path.join(dp, f)
            rel = os.path.relpath(p, data)
            if not os.path.islink(p) and (rel not in copies or os.stat(p).st_mtime_ns != copies[rel]):
                out.append(p)
    return sorted(out)


def _header_rows(path):
    if path.endswith(".parquet"):
        import pandas as pd
        df = pd.read_parquet(path)
        return list(df.columns), len(df)
    if not path.endswith((".tsv", ".tsv.gz", ".csv")):
        return None, None
    with _open_text(path) as fh:
        rd = csv.reader(fh, delimiter="," if path.endswith(".csv") else "\t")
        head = next(rd, [])
        return head, sum(1 for _ in rd)


def _sealed_files(name):
    """The files an experiment declares sealed, as they lie in the present data root."""
    out = []
    for pat in getattr(S.declaration(name), "SEALED", {}):
        p = os.path.join(S.exp_root(name), pat.replace("{label}", S.label()).replace("{organism}", "*"))
        out += sorted(glob.glob(p))
    return out


def _published_files(name, root=None):
    """{path in the experiment's folder: file} of the files `publish` would copy (`PUBLISH`), in a data root. A
    pattern's `{organism}` is filled with each organism the experiment's steps run for, as `publish` fills it with
    each writer's: a wildcard there would also match a sealed twin (`<name>_<organism>_sealed.md`)."""
    decl = S.declaration(name)
    base = os.path.join(root, "experiments", name) if root else S.exp_root(name)
    organisms = sorted({o for s in decl.STEPS for o in s.organisms}) or ["*"]
    out = {}
    for pat in getattr(decl, "PUBLISH", []):
        pat = pat.replace("{label}", S.label())
        for filled in sorted({pat.replace("{organism}", o) for o in organisms}):
            for p in sorted(glob.glob(os.path.join(base, filled))):
                out[os.path.relpath(p, base)] = p
    return out


def independent_patterns(name, us):
    """The published files of the experiment (`PUBLISH` patterns, as paths in its folder) that are independent of
    IDTrack: every unit that writes one reads no answer of the package, neither itself nor through any unit it waits
    for (`spine.reads_package`, from the steps' declarations alone). Such a file (inputs, truth, other tools'
    responses) may list the units of every half, and `check` does not count its sealed units as a fault."""
    out = []
    for pat in getattr(S.declaration(name), "PUBLISH", []):
        writers = S.writers_of(name, pat, us)
        if writers and not any(S.reads_package(w, us) for w in writers):
            out.append(pat.replace("{label}", S.label()).replace("{organism}", "*"))
    return out


def instrument_patterns(name):
    """The published files the experiment declares an instrument's measure over both halves (`INSTRUMENT` in its
    `steps.py`), as patterns of paths in its folder: the only published files whose bytes may move between the two
    passes of the stand-in (`check --against`)."""
    return [pat.replace("{label}", S.label()).replace("{organism}", "*")
            for pat in getattr(S.declaration(name), "INSTRUMENT", ())]


def _halves_add_up(path, problems, name):
    """Where a table has a half column and a count of judged units: both = open + sealed in each cell (the halves are
    disjoint). Reads the published file with its twin, so that every half is there. A cell is the rows that agree on
    every column of words, and on as many of the numbers before the count as tell each half's rows apart."""
    rows = []
    for p in (path, _twin(path)):
        if p and os.path.exists(p) and p.endswith((".tsv", ".tsv.gz")):
            rows += read_tsv(p)
    if not rows:
        return 0
    half = next((c for c in HALF_COLUMNS if c in rows[0]), None)
    count = next((c for c in COUNT_COLUMNS if c in rows[0]), None)
    if not half or not count:
        return 0

    def number(v):
        try:
            float(v)
            return True
        except (TypeError, ValueError):
            return v in ("", "nan", "NA")
    keys = [c for c in rows[0] if c not in (half, count) and not all(number(r[c]) for r in rows)
            and c not in ("left_out_seen", "seen_left_out", "units_left_out")]
    # a number that tells rows apart (a year) is a key too: the numbers before the count join the keys, in order,
    # until each half's rows are told apart, so that no cell mixes two rows of one half
    distinct = len({tuple(r.values()) for r in rows})  # a row of a published file and of its twin is one row
    for c in list(rows[0])[:list(rows[0]).index(count)]:
        if len({(r[half], *(r[k] for k in keys)) for r in rows}) == distinct:
            break
        if c not in keys and c != half:
            keys.append(c)
    cells = {}
    for r in rows:
        if r[half] in FO.HALVES and number(r[count]) and r[count] not in ("", "nan", "NA"):
            cells.setdefault(tuple(r[k] for k in keys), {})[r[half]] = float(r[count])
    bad = [k for k, c in cells.items() if set(c) == set(FO.HALVES) and abs(c["both"] - c["open"] - c["sealed"]) > 1e-9]
    if bad:
        problems.append((name, path, f"{len(bad)} cells where both is not open + sealed"))
    return len(cells)


def _twin(path):
    for ext in (".tsv.gz", ".tsv"):
        if path.endswith(ext):
            return path[: -len(ext)] + "_sealed" + ext
    return None


def check(names, against=None, out=print):
    """Check an exercise's outputs (module docstring); returns the problems as (experiment, file, what)."""
    mode = FO.exercise()
    if not mode:
        raise SystemExit("check runs in an exercise's configuration ([fold] exercise)")
    data = CFG.get().root
    rows = manifest(data)
    standins = {r["path"] for r in rows if r["what"] in ("standin", "emptied")}  # written by the exercise's commands
    label = next((r["value"] for r in rows if r["what"] == "source"), "")
    organisms = [o for o in next((r["value"] for r in rows if r["what"] == "organisms"), "").split(",") if o] or None
    problems = [("", where, what) for where, what in farm_problems(data)]
    out(f"the run's data root: {len(problems)} files changed through a link since the build")
    if mode == "standin":  # nothing that rests on IDTrack's answers but what the exercise wrote
        ours = {os.path.realpath(p) for n in names for u in exercise_units([n], mode, organisms)
                for ps in S.outputs(u).values()
                for p in ps}
        patterns, kept = _outcome_patterns(), _kept()
        for top in ("experiments", "families"):
            for dp, dns, fns in os.walk(os.path.join(data, top)):
                dns[:] = [d for d in dns if not os.path.islink(os.path.join(dp, d))]  # the stores linked whole
                for f in fns:
                    p = os.path.join(dp, f)
                    rel = os.path.relpath(p, data)
                    if rel in standins or os.path.realpath(p) in ours or not is_outcome(rel, patterns, kept, label):
                        continue
                    problems.append((rel.split(os.sep)[1], rel, "an outcome of IDTrack in the stand-in's data root"))
    for n in names:
        ex = EXERCISES[n]
        if mode == "standin" and EXERCISES[n].asks and not glob.glob(os.path.join(data, STANDINS, n + "*.tsv")):
            problems.append((n, STANDINS, "no stand-in written (exercise standin)"))
        units = exercise_units([n], mode, organisms)
        us = S.units(sorted({n} | _read_by([n])))
        ran = 0
        for u in units:
            st, why = S.status(u, us)
            if st != "current" or os.path.islink(S.stamp_path(u)):
                problems.append((n, u.id, f"{st}: {why}" if st != "current" else "not run in the exercise"))
            else:
                ran += 1
        out(f"{n}: {ran} of {len(units)} units ran in the exercise and are current")
        if mode == "standin" and ex.not_reached:
            out(f"  not reached by the stand-in: {ex.not_reached}")
        written = _written(data, n, rows)
        declared = {os.path.realpath(p) for u in units for ps in S.outputs(u).values() for p in ps}
        for p in written:
            rel = os.path.relpath(p, data)
            if os.path.realpath(p) in declared or rel in standins:
                continue
            problems.append((n, rel, "a file that no unit of the exercise declares"))
        held = {}
        if mode == "split":
            for p in written:
                if p.endswith(TEXT + (".parquet",)):
                    w, s = scan(p, ex.units)
                    if w or s:
                        held[p] = max(w, s)
                        out(f"  holds sealed units (not read): {os.path.relpath(p, data)}: {w} withheld cells, "
                            f"{s} cells of a unit sealed as drawn")
        for p in _sealed_files(n):
            head, nrows = _header_rows(p)
            out(f"  sealed file {os.path.relpath(p, data)}: {nrows} rows, {len(head or [])} columns")
        published = _published_files(n)
        cells = sum(_halves_add_up(p, problems, n) for p in published.values() if p not in held)
        out(f"  {len(published)} published files; {cells} cells of their tables and twins hold both = open + sealed")
        independent = independent_patterns(n, us)
        other_data = os.path.join(os.path.abspath(against), "data") if against else None
        other = _published_files(n, other_data) if against else {}
        for rel, p in published.items():
            if p not in held:
                continue
            if any(fnmatch.fnmatch(rel, pat) for pat in independent):
                out(f"  independent of IDTrack (no unit that writes it reads the package): {rel}")
            elif not against:  # whether its rows read an answer of IDTrack is told by the second pass alone
                problems.append((n, os.path.relpath(p, data), "a published file holds a withheld unit: run the "
                                 "second pass (--against) to see whether its rows read an answer of IDTrack"))
            elif rel in other and _bytes(p) == _bytes(other[rel]):
                out(f"  {os.path.relpath(p, data)}: {held[p]} withheld units in rows that read no answer of "
                    "IDTrack, the same in both passes")
            else:
                problems.append((n, os.path.relpath(p, data),
                                 "a published file holds a withheld unit and differs between the passes"))
        if against:
            if _exercise_of(other_data) != f"{mode} sealed-empty":
                problems.append((n, against, f"not the second run of the exercise {mode} (--sealed-empty)"))
            lists = os.path.join(other_data, STANDINS if mode == "standin" else EMPTIED)
            for e in ([n] if ex.asks else []) if mode == "standin" else answering(units, [n]):
                if not glob.glob(os.path.join(lists, e + ".tsv")) + glob.glob(os.path.join(lists, e + "_*.tsv")):
                    what = "stand-in" if mode == "standin" else "emptied answers"
                    problems.append((n, against, f"the second run wrote no {what} of {e}"))
            measures = instrument_patterns(n)
            moved = []
            for rel in sorted(set(published) | set(other)):
                a, b = published.get(rel), other.get(rel)
                if a is None or b is None or _bytes(a) != _bytes(b):
                    if a is not None and b is not None and any(fnmatch.fnmatch(rel, m) for m in measures):
                        moved.append(rel)
                    else:
                        problems.append((n, rel, "differs with the answers emptied (" + (
                            "the stand-in's on the units sealed as drawn" if mode == "standin" else
                            "IDTrack's outside the published half") + ")"))
            out(f"  {len(published)} published files compared with {against}")
            for rel in moved:
                out(f"  differs, declared an instrument's measure over both halves (INSTRUMENT): {rel}")
    for e, where, what in problems:
        out(f"problem\t{e}\t{where}\t{what}")
    out(f"{len(problems)} problems")
    return problems


def _bytes(path):
    with open(path, "rb") as fh:
        return fh.read()


def main(argv):
    import argparse
    ap = argparse.ArgumentParser(prog="idtrack-repro experiments exercise", description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("build", help="an exercise's data root and configuration, from the present run's")
    p.add_argument("mode", choices=FO.EXERCISES)
    p.add_argument("experiments", nargs="+")
    p.add_argument("--root", required=True)
    p.add_argument("--organism", action="append", default=None)
    p.add_argument("--sealed-empty", action="store_true")
    p = sub.add_parser("standin", help="write an experiment's stand-in files (in the configuration of a standin)")
    p.add_argument("experiment")
    p.add_argument("--organism", action="append", default=None)
    p = sub.add_parser("empty", help="empty an experiment's answers outside the published half (in the "
                       "configuration of a split built with --sealed-empty)")
    p.add_argument("experiment")
    p.add_argument("--organism", action="append", default=None)
    p = sub.add_parser("units", help="the units an exercise runs (in the exercise's configuration)")
    p.add_argument("experiments", nargs="+")
    p.add_argument("--organism", action="append", default=None)
    p = sub.add_parser("check", help="check an exercise's outputs (in the exercise's configuration)")
    p.add_argument("experiments", nargs="+")
    p.add_argument("--against", default=None, help="the folder of the same exercise built with --sealed-empty")
    a = ap.parse_args(argv)
    if a.cmd == "build":
        build(a.mode, a.root, a.experiments, a.organism, a.sealed_empty)
        return 0
    if a.cmd == "standin":
        standin(a.experiment, a.organism)
        return 0
    if a.cmd == "empty":
        empty(a.experiment, a.organism)
        return 0
    if a.cmd == "units":
        if not FO.exercise():
            raise SystemExit("units runs in an exercise's configuration ([fold] exercise)")
        print(" ".join(u.id for u in exercise_units(a.experiments, FO.exercise(), a.organism)))
        return 0
    return 1 if check(a.experiments, a.against) else 0


from idtrack_reproducibility.experiments import _standins  # noqa: E402,F401  (sets each stand-in)

if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
