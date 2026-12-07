"""The halves of the summaries of the sequence, record and joins experiments: the stricter row beside the sealed half,
the split of a summary into its published file and its sealed twin, and the last step into the target.

**The stricter row** (`sealed_strict`; docs/fold.md, "Which half each number reads"). Each truth has its own unit, so a
gene sealed by its lineage in the sequence or record experiment can be judged on the open half of another truth that
development read. The stricter row is the sealed half (`fold.halves`: the units seen before the freeze already left
out) without every lineage any of whose gene ids is a judged unit of the open half of one of these truths:

- the committees' (`authority_record`): a line of its tasks (`lines/<task>_<organism>.tsv.gz`) of the open half by
  the line's own fold that a reading judges (a truth class in `truth_cls`, `d_cls` or `a_cls` other than
  `no_reading`: the score reads it, a truth that is a class of its own counted as answered or not), its unit a
  committee identifier (or `NCBIGene:<id>`); the unit's gene ids are the id asked where it is a gene id of the truth
  table (c) (`tables/ensembl_ids_<organism>.tsv.gz`), the line's truths (`truth`, `d_truth`, `a_truth`), and the ids
  table (c) gives the unit: the gene ids that carried it (`gene_id`) and the committee's gene today (`d_gene`,
  `a_gene`), for both readings (`d_id`, `a_id`);
- the molecules' (`recount`): a gene of the older release that a truth table classes (`truth/<library>/<rule>/<pair>/
  classes.tsv`, `class` not empty: it has the molecules the classes need) on the open half by the table's own fold;
  its unit is the gene id;
- the expression compendium's (`expression_twice`): a gene of the earlier table that the truth (`score/truth.tsv`) can
  evaluate and gives a partner, on the open half by the truth's own fold; its unit is the gene id.

Every gene id is read without its version. The molecules' and the compendium's tables are read whole: a gene id
names its organism, so the ids of another organism join no lineage of this one. The steps that build the row wait for
the steps that write these tables (`AFTER`), so that their stamps follow them.

**The split of a summary** (`split`): a row of IDTrack's answers whose half is held out (`fold.held_out`: the sealed
half and both always, every half of an organism on which nothing was developed) lies in the summary's sealed twin
(`<name>_sealed.<ext>`); a row with no answer of IDTrack is published on every half; a row that holds both kinds of
column is published with IDTrack's columns left empty and lies whole in the twin.

**The last step** (`release_before`): the step into the target is a stratum of its own, `last_step`: the ids whose
last release is the release just before the target, read from the releases the record lists."""
import csv
import glob
import gzip
import os

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.recount import units as RC

STRICT = "sealed_strict"
HALVES = FO.HALVES + (STRICT,)
"""The halves of every summary of IDTrack's routes in the sequence and record experiments: `fold.HALVES` and the
stricter row."""
TRUTHS = ("authority_record", "recount", "expression_twice")
AFTER = ("authority_record:lines",) + RC.units_of("truth", experiment=True) + ("expression_twice:score",)
"""The steps that write the truths the stricter row reads."""
LAST_STEP = "last_step"
EXCLUDED_COLS = ["organism", "unit", "truths", "gene_ids"]


def _tsv(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", newline="") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def _base(g):
    return (g or "").split(".")[0].replace("_PAR_Y", "")


def committee_open(experiments, organism):
    """{gene id: {"authority_record"}}: the gene ids of the committees' judged units of the open half."""
    d = os.path.join(experiments, "authority_record")
    lines = []
    for p in sorted(glob.glob(os.path.join(d, "lines", f"*_{organism}.tsv.gz"))):
        for r in _tsv(p):
            judged = any(r.get(k) not in (None, "", "no_reading") for k in ("truth_cls", "d_cls", "a_cls"))
            if r.get("fold") == "open" and r.get("unit") and judged:
                lines.append((r["unit"], r.get("identifier"), [r.get(k) for k in ("truth", "d_truth", "a_truth")]))
    if not lines:
        return {}
    units = {u for u, _, _ in lines}
    genes, known = set(), set()
    p = os.path.join(d, "tables", f"ensembl_ids_{organism}.tsv.gz")
    if os.path.exists(p):
        for r in _tsv(p):
            known.add(_base(r.get("gene_id")))
            for reading in ("d", "a"):
                if r.get(f"{reading}_id") in units:
                    genes.update(x for g in (r.get("gene_id"), r.get(f"{reading}_gene")) for x in (g or "").split(","))
    for _, asked, truths in lines:
        genes.update(x for t in truths for x in (t or "").split(","))
        if _base(asked) in known:
            genes.add(asked)
    return {_base(g): {"authority_record"} for g in genes if _base(g)}


def molecules_open(experiments):
    """{gene id: {"recount"}}: the genes the molecules' truth tables class on the open half."""
    out = {}
    for p in sorted(glob.glob(os.path.join(experiments, "recount", "truth", "*", "*", "*", "classes.tsv"))):
        for r in _tsv(p):
            if r.get("class") and r.get("fold") == "open":
                out.setdefault(_base(r["a_gene"]), set()).add("recount")
    return out


def compendium_open(experiments):
    """{gene id: {"expression_twice"}}: the genes of the earlier compendium its truth evaluates with a partner, open
    half."""
    out = {}
    p = os.path.join(experiments, "expression_twice", "score", "truth.tsv")
    if os.path.exists(p):
        for r in _tsv(p):
            evaluable = r.get("evaluable") in ("True", "1", "true")
            if r.get("fold") == "open" and evaluable and float(r.get("partners") or 0) > 0:
                out.setdefault(_base(r["id"]), set()).add("expression_twice")
    return out


def open_judged(organism, experiments=None):
    """{gene id: {truth}}: every gene id that is a judged unit of the open half of a truth development read (module
    docstring), with the truths that judge it."""
    if experiments is None:
        from idtrack_reproducibility import config as CFG
        experiments = CFG.get().experiments
    out = {}
    for part in (committee_open(experiments, organism), molecules_open(experiments), compendium_open(experiments)):
        for g, ts in part.items():
            out.setdefault(g, set()).update(ts)
    return out


def excluded(lineage_of, sealed_units, judged):
    """{unit: (truths, gene ids)}: the units of `sealed_units` (the experiment's sealed half) any of whose gene ids is
    in `judged` (`open_judged`); `lineage_of(gene id)` gives an id's unit in the experiment's fold."""
    out = {}
    for g, truths in judged.items():
        u = lineage_of(g)
        if u in sealed_units:
            ts, gs = out.setdefault(u, (set(), set()))
            ts.update(truths)
            gs.add(g)
    return out


def excluded_rows(organism, ex):
    """The rows of the set of excluded units (`EXCLUDED_COLS`), sorted."""
    return [dict(organism=organism, unit=u, truths=";".join(sorted(ts)), gene_ids=";".join(sorted(gs)))
            for u, (ts, gs) in sorted(ex.items())]


def halves(rows, experiment, unit_of, strict_out):
    """[(half, rows, units left out as seen, units left out of the stricter row)] for `HALVES`: `fold.halves`, and
    the stricter row: its sealed half without the units of `strict_out` (`excluded`)."""
    out = [(h, rr, left, 0) for h, rr, left in FO.halves(rows, experiment, unit_of)]
    _, sealed, left, _ = out[1]
    strict = [r for r in sealed if unit_of(r) not in strict_out]
    return out + [(STRICT, strict, left, len({unit_of(r) for r in sealed}) - len({unit_of(r) for r in strict}))]


def split(rows, organism=None, of_idtrack=lambda r: True, columns=None, half="fold"):
    """(published rows, sealed rows) of a summary (module docstring, The split). `of_idtrack(row)`: whether the row
    holds an answer of IDTrack; `columns`: where a row holds both kinds, `columns(name)` says whether a column is
    IDTrack's (the published copy leaves those empty); otherwise a row of IDTrack is IDTrack's whole. A row's half is
    its column `half`; its organism its column `organism`, else the argument."""
    pub, sealed = [], []
    for r in rows:
        if not of_idtrack(r) or not FO.held_out(r[half], r.get("organism", organism)):
            pub.append(r)
            continue
        sealed.append(r)
        if columns is not None:
            pub.append({k: ("" if columns(k) else v) for k, v in r.items()})
    return pub, sealed


def sealed_name(path):
    """`<name>_sealed<ext>` beside `<name><ext>` (`<ext>`: `.tsv.gz`, else the last extension)."""
    for ext in (".tsv.gz", os.path.splitext(path)[1]):
        if path.endswith(ext):
            return path[: len(path) - len(ext)] + "_sealed" + ext


def release_before(releases, target):
    """The release just before `target` among the releases the record lists (None where it lists none)."""
    before = [int(r) for r in releases if int(r) < target]
    return max(before) if before else None
