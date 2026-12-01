"""The truths the contests read, each with the fold applied in this one place, before any row is joined to a unit.

Each loader reads a truth table of another experiment as stored, computes the half of each row from the row's own unit
(`experiments/fold.py`: the lineage's smallest gene id for sequence, the committee identifier for the committees, the
gene id of the older release for molecules and expression) and keeps the row only where it is open; a row is also
dropped where the table's own `fold` column says sealed (the two are counted where they differ). The truth's columns of
a sealed row are never read. What a loader returns holds open rows only, keyed by (gene id, release read, target):

- `kind`: `one` (the truth names one gene: `gene`), `several`, `none` (it names no gene of the target), or the row is
  absent (no truth: the instrument abstains, or the unit is not in the table);
- `unit`: the unit the fold was computed on.

The units of a truth table that an organism's graph does not hold are not that organism's (`belongs`).
"""
import csv
import dataclasses
import gzip
import os
from collections import Counter

from idtrack_reproducibility.experiments import fold as FO


@dataclasses.dataclass(frozen=True)
class Truth:
    kind: str  # one, several, none
    gene: str = ""  # the one gene, where kind is `one`
    unit: str = ""
    detail: str = ""  # what the instrument said (its class, the reading)


@dataclasses.dataclass
class Table:
    name: str
    rows: dict  # (gene id, read release, target) -> Truth, open rows only
    counts: Counter  # open, sealed, fold_disagrees, no_unit, out_of_scope, ...
    sealed: set = dataclasses.field(default_factory=set)  # the keys of sealed rows: their truth is never read

    def get(self, key):
        return self.rows.get(key)


def _open(unit, stored, counts):
    """The half of a row, computed from its unit: `open`, or `sealed` where either the unit or the stored column says
    so, or `none` where the row has no unit; only an open row is read further."""
    if not unit:
        counts["no_unit"] += 1
        return "none"
    half = FO.fold(unit)
    if stored and stored != half:
        counts["fold_disagrees"] += 1
    if half == "sealed" or stored == "sealed":
        counts["sealed"] += 1
        return "sealed"
    counts["open"] += 1
    return "open"


def _rows(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def stable(gene):
    """A gene id without its version (`ENSG...12` to `ENSG...`); ids written without one are returned as they are."""
    head, _, tail = gene.rpartition(".")
    return head if head and tail.isdigit() else gene


# --- sequence: the old gene's transcripts aligned to the target's genome (experiment `sequence`) --------------------

SEQUENCE_ONE = ("one", "dominant")
SEQUENCE_SEVERAL = ("copies", "several", "below_share")
SEQUENCE_ABSTAINS = ("unaligned", "no_sequence")


class Regions:
    """Where a gene lay at a release, by the sequence experiment's rule: `patch` (the GTF of patches),
    `haplotype_or_patch` (a sequence Ensembl's assembly exceptions of that release list as a haplotype or a patch),
    `par` (within a pseudoautosomal exception), else `primary`; from Ensembl's gene tables and exceptions in the truth
    store, never from a verdict."""

    def __init__(self, organism):
        self.organism, self._genes, self._exc = organism, {}, {}

    def __call__(self, gene, release):
        from idtrack_reproducibility.harness import harness_lib as H

        if release not in self._genes:
            self._genes[release] = H.gtf_genes(self.organism, release) or {}
            p = os.path.join(H.truth_dir(self.organism), "exceptions", f"{release}.tsv")
            self._exc[release] = H.read_tsv(p) if os.path.exists(p) else []
        row = self._genes[release].get(gene)
        if row is None:
            return ""
        if row.get("region") == "patch":
            return "patch"
        seq, start, end = row["seqname"], int(row["start"]), int(row["end"])
        for e in self._exc[release]:
            if e["seqname"] != seq:
                continue
            t = e["type"].upper()
            if t.startswith(("HAP", "PATCH")):
                return "haplotype_or_patch"
            if t == "PAR" and int(e["start"]) <= start and end <= int(e["end"]):
                return "par"
        return "primary"


def sequence(path, target, region=None):
    """The sequence experiment's verdict on each retired gene id at its last release, at the target; the primary
    assembly only (on a haplotype or a patch the transcripts land on the reference copy): by `region(gene, release)`
    where given (`Regions`), else by the table's own column."""
    rows, counts, sealed = {}, Counter(), set()
    for r in _rows(path):
        if "retired" not in r["roles"].split(";") or int(r["target"]) != target:
            continue
        key = (r["gene_id"], int(r["release"]), target)
        half = _open(r["lineage"], r.get("fold", ""), counts)
        if half != "open":
            if half == "sealed":
                sealed.add(key)
            continue
        where = region(r["gene_id"], int(r["release"])) if region else r["region"]
        if where != "primary":
            counts[f"region_{where or 'unknown'}"] += 1
            continue
        cls = r["class"]
        if cls in SEQUENCE_ONE:
            rows[key] = Truth("one", r["named"], r["lineage"], cls)
        elif cls in SEQUENCE_SEVERAL:
            rows[key] = Truth("several", "", r["lineage"], cls)
        elif cls == "none":
            rows[key] = Truth("none", "", r["lineage"], cls)
        else:
            counts[f"abstains_{cls}"] += 1
    return Table("sequence", rows, counts, sealed)


# --- the committees: the committee's gene today of the record the retired id carried (experiment `authority_record`)


DUPLICATES = ("named", "any")  # the committees' truth document's rule for a coexisting duplicate; a wider one beside it


def committees(path, target, duplicates="named"):
    """The committee's gene of the target for each retired gene id at its last release: reading `d` (the committee's
    own dated files) where it names a record, else `a` (Ensembl's attachment of the record). A coexisting duplicate
    has no truth (two Ensembl genes for one committee gene, one of them retired, so that "no successor" is right): by
    the truth document's rule (`named`) the committee's gene was listed at the retired id's last release and Ensembl
    displayed the same committee identifier on it then; by the wider rule (`any`), printed beside it, the committee's
    gene was listed then."""
    if duplicates not in DUPLICATES:
        raise ValueError(f"duplicates must be one of {DUPLICATES}")
    name = "committees" if duplicates == "named" else "committees_any_duplicate"
    rows, counts, sealed = {}, Counter(), set()
    if not os.path.exists(path):
        return Table(name, rows, counts)
    for r in _rows(path):
        if r["retired"] != "1":
            continue
        if r["reference_at_last"] != "1":
            counts["not_on_the_reference"] += 1
            continue
        reading = "d" if r["d_id"] else "a"
        unit = r[f"{reading}_id"]
        key = (r["gene_id"], int(r["last_release"]), target)
        half = _open(unit, r.get("fold", ""), counts)
        if half != "open":
            if half == "sealed":
                sealed.add(key)
            continue
        status, gene, alive = r[f"{reading}_status"], r[f"{reading}_gene"], r[f"{reading}_gene_alive"] == "1"
        duplicate = r[f"{reading}_coexist"] == "1" and (duplicates == "any" or r[f"{reading}_coexist_named"] == "1")
        if duplicate:
            counts["coexisting_duplicate"] += 1
        elif status == "withdrawn":
            rows[key] = Truth("none", "", unit, f"{reading}:withdrawn")
        elif not gene:
            counts[f"no_gene_{status or 'absent'}"] += 1
        elif not alive:
            rows[key] = Truth("none", "", unit, f"{reading}:dead_id")
        else:
            rows[key] = Truth("one", stable(gene), unit, f"{reading}:{status}")
    return Table(name, rows, counts, sealed)


def committee_database(path):
    """The database name of the committee whose records the table holds (its `committee` column; no truth is read)."""
    if not os.path.exists(path):
        return ""
    found = Counter(r["committee"] for r in _rows(path) if r.get("committee"))
    return found.most_common(1)[0][0] if found else ""


def committee_dated_living(path):
    """{gene id: the gene the committee's own dated files pair the record with today} for gene ids the target still
    lists, open half by the committee identifier. Printed beside the first exception; it judges nothing."""
    out = {}
    if not os.path.exists(path):
        return out
    counts = Counter()
    for r in _rows(path):
        if r["retired"] != "0" or not r["d_id"]:
            continue
        if _open(r["d_id"], r.get("fold", ""), counts) != "open":
            continue
        out[r["gene_id"]] = stable(r["d_gene"]) if r["d_gene"] else ""
    return out


def lineages(path):
    """{gene id: its lineage} (the smallest gene id of the ids Ensembl's events join to it) from the sequence
    experiment's units (`queries.tsv.gz`; no truth column is read); a gene absent there is its own lineage."""
    out = {}
    if os.path.exists(path):
        for r in _rows(path):
            out.setdefault(r["gene_id"], r["lineage"])
    return out


# --- molecules: the same reads counted under two releases (experiment `recount`) ------------------------------------

MOLECULES_RULE = "exon50"  # the experiment's rule: a read is a gene's where its exons hold half of the read's bases


def molecule_pairs(folder, target):
    """{(library, a): path of classes.tsv} of every stored pair a to the target under the experiment's rule."""
    out = {}
    if not os.path.isdir(folder):
        return out
    for lib in sorted(os.listdir(folder)):
        base = os.path.join(folder, lib, MOLECULES_RULE)
        if not os.path.isdir(base):
            continue
        for pair in sorted(os.listdir(base)):
            a, _, b = pair.partition("_")
            path = os.path.join(base, pair, "classes.tsv")
            if a.isdigit() and b.isdigit() and int(b) == target and os.path.exists(path):
                out[(lib, int(a))] = path
    return out


def molecule_reads(folder, target, belongs):
    """The releases read by the stored pairs to the target of the libraries that are the organism's (their gene ids
    alone are read)."""
    return sorted({a for (_lib, a), path in molecule_pairs(folder, target).items()
                   if belongs([r["a_gene"] for r in _rows(path)])})


def expression_ids(path, belongs):
    """Whether the expression table is the organism's (its gene ids alone are read)."""
    return os.path.exists(path) and belongs([r["id"] for r in _rows(path)])


def molecules(folder, target, belongs):
    """Per (gene id of release a, a, target): where its molecules go, the libraries pooled. A library is the
    organism's where its judged genes are the organism's (`belongs(gene ids)`). The truth names one gene where every
    library that judges the gene (at least the experiment's least molecules) classes it `one_gene` with one top gene;
    `split` and `mixed` in any library make it `several`; `nowhere` in every one, `none`. Genes of the
    pseudoautosomal regions are left out (the experiment reports them apart)."""
    pooled, counts, libraries, sealed = {}, Counter(), Counter(), set()
    for (lib, a), path in molecule_pairs(folder, target).items():
        rows = list(_rows(path))
        if not rows or not belongs([r["a_gene"] for r in rows]):
            continue
        libraries[lib] += 1
        for r in rows:
            half = _open(r["a_gene"], r.get("fold", ""), counts)
            if half != "open":
                if half == "sealed":
                    sealed.add((r["a_gene"], a, target))
                continue
            if not r["class"]:
                counts["too_few_molecules"] += 1
                continue
            if r["region"] != "main":
                counts["region_" + r["region"]] += 1
                continue
            pooled.setdefault((r["a_gene"], a, target), []).append((r["class"], r["top_gene"], lib))
    rows = {}
    for key, seen in pooled.items():
        classes = {c for c, _, _ in seen}
        tops = {t for c, t, _ in seen if c == "one_gene"}
        detail = ";".join(sorted(f"{lib}:{c}" for c, _, lib in seen))
        if classes == {"one_gene"} and len(tops) == 1:
            rows[key] = Truth("one", stable(tops.pop()), key[0], detail)
        elif classes == {"nowhere"}:
            rows[key] = Truth("none", "", key[0], detail)
        else:
            rows[key] = Truth("several", "", key[0], detail)
    counts.update({f"library_pairs_{k}": v for k, v in libraries.items()})
    return Table("molecules", rows, counts, sealed)


# --- expression: the same samples quantified at two releases (experiment `expression_twice`) ------------------------


def expression(path, read, target, belongs):
    """Per gene id of the earlier table: the one row of the later table that carries its fingerprint."""
    rows, counts, sealed = {}, Counter(), set()
    if not os.path.exists(path):
        return Table("expression", rows, counts)
    table = list(_rows(path))
    if not belongs([r["id"] for r in table]):
        return Table("expression", rows, counts)
    for r in table:
        half = _open(r["id"], r.get("fold", ""), counts)
        if half != "open":
            if half == "sealed":
                sealed.add((r["id"], read, target))
            continue
        if r["evaluable"] != "True":
            counts["not_evaluable"] += 1
            continue
        key = (r["id"], read, target)
        if r["truth"] == "one":
            rows[key] = Truth("one", stable(r["best_gene"]), r["id"], "one")
        elif r["truth"] == "several":
            rows[key] = Truth("several", "", r["id"], "several")
        elif r["truth"] == "none":
            rows[key] = Truth("none", "", r["id"], "none")
        else:
            counts["truth_" + r["truth"]] += 1
    return Table("expression", rows, counts, sealed)


def belongs_to(genes, share=0.9):
    """A predicate: whether a list of gene ids is the organism's (at least `share` of them in `genes`)."""
    def test(ids):
        ids = [stable(i) for i in ids]
        return bool(ids) and sum(1 for i in ids if i in genes) >= share * len(ids)
    return test
