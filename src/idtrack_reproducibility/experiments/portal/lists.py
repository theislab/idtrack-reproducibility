"""The portal's migration lists, read from its own code (docs/experiments/portal.md, "The lists").

    python -m idtrack_reproducibility.experiments.portal.lists

Reads `migrate.py` of each migration (`MIGRATIONS`) from the store, as Python syntax (never run): the list
`DEPRECATED_FEATURE_IDS` (the ids removed from every dataset) and the dictionary `GENCODE_MAPPER` (the ids renamed by
the curators' table). Reads the portal's gene references (`<gene_dir>/genes_<organism>.csv.gz`; the folder was `ontology_files` until 2024-04-03, then `gencode_files`) of the pins before
and after each migration from the store, and checks that each list is the difference of the two references (an id of
the old reference that the new one lacks). Writes `<derived>/lists.tsv`, one row per listed id:

    migration, commit, organism, feature_id, renamed_to (the mapper's target, or empty), in_old_reference,
    in_new_reference, renamed_to_in_old_reference, renamed_to_in_new_reference

and `<derived>/lists_check.tsv` (per migration and organism: listed, renamed, the references' difference, listed and
not in the difference, in the difference and not listed).
"""
import ast
import csv
import gzip
import io
import os

from idtrack_reproducibility.experiments.portal import store as P

# The two changes of pin. `commit` holds the lists as they were run (docs/experiments/portal.md, "The lists");
# `old_ref` and `new_ref` the commits whose gene references are the pins before and after.
MIGRATIONS = {
    "schema_5_0": dict(old_release=104, new_release=110, old_gencode="v38/vM27", new_gencode="v44/vM33"),
    "schema_7_0": dict(old_release=110, new_release=114, old_gencode="v44/vM33", new_gencode="v48/vM37"),
}
MIGRATE_PATH = "cellxgene_schema_cli/cellxgene_schema/migrate.py"
UTILS_PATH = "cellxgene_schema_cli/cellxgene_schema/utils.py"
GENES_PATH = "cellxgene_schema_cli/cellxgene_schema/{gene_dir}/genes_{organism}.csv.gz"
PREFIXES = (("ENSMUSG", "mus_musculus"), ("ENSRNOG", "rattus_norvegicus"), ("ENSG", "homo_sapiens"),
            ("FBgn", "drosophila_melanogaster"), ("FBti", "drosophila_melanogaster"))
ORGANISMS = ("homo_sapiens", "mus_musculus")  # judged here; the others are counted only


def organism_of(feature_id):
    for p, o in PREFIXES:
        if feature_id.startswith(p):
            return o
    return "other"


def literal(source, name):
    """The value of the module-level assignment `name` in Python source, read as a literal (the code is never run)."""
    tree = ast.parse(source)
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == name for t in node.targets):
            return ast.literal_eval(node.value)
    raise KeyError(name)


def parse_migrate(source):
    """(the removed ids in their listed order, the curators' renames {old: new})."""
    removed = literal(source, "DEPRECATED_FEATURE_IDS")
    renamed = literal(source, "GENCODE_MAPPER")
    return list(removed), dict(renamed)


def read_reference(data):
    """The ids of a gene reference of the portal (`genes_<organism>.csv.gz`: gene id, name, version, length, type)."""
    text = gzip.decompress(data).decode()
    out = {}
    for row in csv.reader(io.StringIO(text)):
        if row and not row[0].startswith("#"):
            out[row[0]] = row
    return out


def commits():
    """The commits of each migration, as `fetch` resolved and recorded them (`<derived>/commits.tsv`)."""
    path = os.path.join(P.derived_root(), "commits.tsv")
    with open(path) as fh:
        return {r["migration"]: r for r in csv.DictReader(fh, delimiter="\t")}


def build(store=None, commit_rows=None):
    store = store or P.Store()
    commit_rows = commit_rows or commits()
    rows, checks = [], []
    for mig, c in commit_rows.items():
        removed, renamed = parse_migrate(store.read(f"curation/{c['commit']}/{MIGRATE_PATH}").decode())
        listed = set(removed)
        for o in ORGANISMS:
            old = read_reference(store.read(f"curation/{c['old_ref']}/{GENES_PATH.format(gene_dir=c['gene_dir'], organism=o)}"))
            new = read_reference(store.read(f"curation/{c['new_ref']}/{GENES_PATH.format(gene_dir=c['gene_dir'], organism=o)}"))
            diff = {g for g in old if g not in new and g.startswith("ENS")}
            mine = [g for g in removed if organism_of(g) == o]
            for g in mine:
                t = renamed.get(g, "")
                rows.append(dict(migration=mig, commit=c["commit"], organism=o, feature_id=g, renamed_to=t,
                                 in_old_reference=int(g in old), in_new_reference=int(g in new),
                                 renamed_to_in_old_reference=int(t in old) if t else "",
                                 renamed_to_in_new_reference=int(t in new) if t else ""))
            checks.append(dict(migration=mig, organism=o, listed=len(mine),
                               renamed=sum(1 for g in mine if g in renamed),
                               removed=sum(1 for g in mine if g not in renamed),
                               reference_difference=len(diff), listed_not_in_difference=len(set(mine) - diff),
                               difference_not_listed=len(diff - listed),
                               old_reference=len(old), new_reference=len(new)))
        for o in sorted({organism_of(g) for g in removed} - set(ORGANISMS)):
            mine = [g for g in removed if organism_of(g) == o]
            checks.append(dict(migration=mig, organism=o, listed=len(mine),
                               renamed=sum(1 for g in mine if g in renamed),
                               removed=sum(1 for g in mine if g not in renamed), reference_difference="",
                               listed_not_in_difference="", difference_not_listed="", old_reference="",
                               new_reference=""))
    return rows, checks


def write_tsv(path, rows, cols=None):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    cols = cols or (list(rows[0]) if rows else [])
    with open(path + ".tmp", "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    os.replace(path + ".tmp", path)


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    rows, checks = build()
    write_tsv(os.path.join(P.derived_root(), "lists.tsv"), rows)
    write_tsv(os.path.join(P.derived_root(), "lists_check.tsv"), checks)
    for c in checks:
        print(c)


if __name__ == "__main__":
    main()
