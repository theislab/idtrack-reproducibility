"""Which units of the list of what was seen (`experiments/seen.tsv`; docs/fold.md, "What was seen of the sealed half")
are units of this run.

`python -m idtrack_reproducibility.experiments.seen_check [<experiment> ...]` prints, per experiment, every row of the
list in one of two classes:

- `found`: the run's tables draw it as a unit of the experiment;
- `no unit of this run`: none of them holds it as a unit. A thing seen that is no unit of this run leaves nothing
  out of a count.

A row names its unit by the key the experiment's code draws units by, whether or not the run's tables hold it, so a row
holding the thing under another key is written under that key, and a row is never left without its class. The units
drawn are read, keys only, from the files that define each experiment's units, named per experiment (`opened`):

- an experiment whose unit is a lineage drawn on Ensembl's record (`RECORD`): the lineage units of the record the fold
  is drawn on, human and mouse (`fold.lineage_units` over `fold.drawn_pairs`: the truth's core tables of
  `fold.RECORD_RELEASE`);
- the survey: the series and accessions of its census and pilot records (`SURVEY`), and, for the opening instance's
  genes (each folded by its own id), every gene id that record names (`fold.existed`);
- every other experiment: the unit columns of the tables that define its units (`TABLES`).

No file the spine declares sealed (an experiment's `SEALED`) and no file a step that reads IDTrack's answers writes (a
step declared `package`) is opened: the check lists the files it would open and refuses before opening any where one
of them is such a file (`declared`).
"""
import csv
import glob
import gzip
import json
import os
import re
import sys

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments import fold as FO

CLASSES = ("found", "no unit of this run")
RECORD = ("joins", "portal", "rebuild", "record", "tools")
SURVEY = ("records/census/series.jsonl", "records/pilot_sample.jsonl", "records/pilot_series.jsonl")
TABLES = {  # experiment: [(the files under its folder, the columns that hold its unit)]
    "authority_record": [(f"{f}_{o}.tsv.gz", ("unit",)) for f in ("lines/retired", "lines/symbols", "tables/ensembl_ids")
                         for o in ("homo_sapiens", "mus_musculus")],
    "connected": [("derived/truth/record_*.tsv.gz", ("identifier",))],
    "crossmodal": [("tables/*/units.tsv.gz", ("unit",))],
    "expression_twice": [("prepared/genes_v*.tsv", ("id",))],
    "knowledge": [("tables/entries.tsv.gz", ("truth", "second")), ("tables/places_entries.tsv.gz", ("unit",))],
    "recount": [("genes/*/*.genes.parquet", ("gene_id",))],
    "sequence": [("products/full/*/queries.tsv.gz", ("lineage",)), ("products/full/*/links.tsv.gz", ("lineage",))],
    "uc_gwas": [("tables/papers.tsv.gz", ("pmid",))],
    "uc_lists": [("derived/vendor/lists.tsv", ("whole",)), ("derived/published/lists.tsv", ("file_sha256",)),
                 ("derived/reference/deposits.tsv", ("series",))],
    "uc_models": [("derived/models/models.tsv", ("model",)), ("derived/deposits/index.tsv", ("unit",)),
                  ("derived/geo/frame.tsv", ("series", "unit", "accession")),
                  ("derived/perturb/conditions.tsv", ("unit", "series"))],
}


def classes(seen, drawn):
    """{class: the seen units of that class, sorted}: `found` where `drawn` (the units the run's tables draw) holds
    the unit, else `no unit of this run`."""
    return {CLASSES[0]: sorted(set(seen) & set(drawn)), CLASSES[1]: sorted(set(seen) - set(drawn))}


def _cells(path, cols):
    out = set()
    if path.endswith(".parquet"):
        import pyarrow.parquet as pq
        have = [c for c in cols if c in pq.read_schema(path).names]
        t = pq.read_table(path, columns=have) if have else None
        for c in have:
            out.update(str(v) for v in t.column(c).to_pylist() if v)
        return out
    with (gzip.open if path.endswith(".gz") else open)(path, "rt", newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        have = [c for c in cols if c in (rd.fieldnames or [])]
        for r in rd if have else ():
            out.update(r[c] for c in have if r[c])
    return out


def _record():
    units, named = set(), set()
    for o in ("homo_sapiens", "mus_musculus"):
        pairs = FO.drawn_pairs(o)
        units |= set(FO.lineage_units([], pairs).values())
        named |= FO.existed([], pairs)
    return units, named


def _record_files():
    """The truth's core tables that `fold.drawn_pairs` reads, human and mouse."""
    from idtrack_reproducibility.harness import harness_lib as H

    out = []
    for o in ("homo_sapiens", "mus_musculus"):
        raw = os.path.join(H.truth_dir(o), "core")
        names = sorted(os.listdir(raw)) if os.path.isdir(raw) else []
        out += [os.path.join(raw, f) for f in names if f"_core_{FO.RECORD_RELEASE}_" in f
                and f.endswith((".stable_id_event.txt.gz", ".mapping_session.txt.gz", ".gene.txt.gz"))]
    return out


def opened(name, root=None):
    """[(file, the columns read)] that the check opens for the experiment `name`, in order (a column list of None: the
    file is read by the fold's own functions)."""
    exp = os.path.join(root or CFG.get().root, "experiments", name)
    if name in RECORD:
        return [(p, None) for p in _record_files()]
    if name == "survey":
        return [(p, ("accession", "series")) for p in (os.path.join(exp, x) for x in SURVEY) if os.path.exists(p)] \
            + [(p, None) for p in _record_files()]
    return [(p, cols) for pattern, cols in TABLES.get(name, ()) for p in sorted(glob.glob(os.path.join(exp, pattern)))]


def declared(root=None):
    """{file: [why]} of every file present in the data root that the spine declares sealed (an experiment's `SEALED`)
    or that a step reading IDTrack's answers writes (`package`), over every experiment; a declared folder counts by
    every file under it."""
    from idtrack_reproducibility.experiments import spine as S

    base, out = os.path.join(root or CFG.get().root, "experiments"), {}
    for n in S.experiment_names():
        d = S.declaration(n)
        pats = [(p, "SEALED") for p in getattr(d, "SEALED", {})] \
            + [(w, f"written by {s.name}, which reads IDTrack's answers") for s in d.STEPS if s.package for w in s.writes]
        for pat, why in pats:
            g = re.sub(r"\{[^}]*\}", "*", pat)
            for f in glob.glob(g if os.path.isabs(g) else os.path.join(base, n, g)):
                files = [os.path.join(a, b) for a, _, bs in os.walk(f) for b in bs] if os.path.isdir(f) else [f]
                for x in files:
                    out.setdefault(os.path.realpath(x), []).append(f"{n}: {why}")
    return out


def drawn(name, root=None, record=None, refused=None):
    """The units the run's tables draw for the experiment `name` (module docstring); `record`: `_record()`, read once
    by the caller where several experiments ask for it; `refused`: `declared(root)`, likewise. Raises before opening
    anything where a file it would open is declared (`declared`)."""
    files = opened(name, root)
    refused = declared(root) if refused is None else refused
    bad = [p for p, _ in files if os.path.realpath(p) in refused]
    if bad:
        raise RuntimeError(f"{name}: the check would open a declared file: {bad}")
    out = set()
    for p, cols in files:
        if cols is None:
            continue
        if p.endswith(".jsonl"):
            with open(p) as fh:
                for line in fh:
                    d = json.loads(line) if line.strip() else {}
                    out.update(str(d[k]) for k in cols if d.get(k))
        else:
            out |= _cells(p, cols)
    if name in RECORD:
        return out | (record or _record())[0]
    if name == "survey":
        return out | (record or _record())[1]
    return out


def check(names=None, out=print, path=FO.SEEN, root=None):
    """Print every row of the list for `names` (every experiment on it, where None) in its class; returns {experiment:
    classes}."""
    rows = FO.seen_rows(path)
    names = names or sorted({r["experiment"] for r in rows})
    refused = declared(root)
    for n in names:
        bad = [p for p, _ in opened(n, root) if os.path.realpath(p) in refused]
        if bad:
            raise RuntimeError(f"{n}: the check would open a declared file: {bad}")
    record = _record() if set(names) & set(RECORD + ("survey",)) else None
    res = {}
    for n in names:
        res[n] = got = classes({r["unit"] for r in rows if r["experiment"] == n}, drawn(n, root, record, refused))
        out(f"{n}: {len(got[CLASSES[0]])} {CLASSES[0]}, {len(got[CLASSES[1]])} {CLASSES[1]}")
        for c in CLASSES:
            for u in got[c]:
                out(f"{n}\t{u}\t{c}")
    return res


if __name__ == "__main__":
    check(sys.argv[1:] or None)
