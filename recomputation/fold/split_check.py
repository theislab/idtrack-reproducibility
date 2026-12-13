"""The fold's split, checked in the stored line-by-line records by code of its own.

For every record of the opening (`results/experiments/provenance.tsv`, kept = data) whose rows carry a unit (or what a
unit is drawn from) and a half: (1) the half written equals the half drawn from SHA-256("idtrack-fold-2026-11-30:" +
unit) (first eight hex digits odd = sealed), with a pair sealed when any member is; (2) no unit lies in both halves;
(3) for lineage units, every gene id has one unit, the same in every experiment, and that unit equals the lineage of
Ensembl 115's gene-level events computed here by a union-find of its own.

Usage: python split_check.py <repository> <output folder>
Reads: the repository's `results/experiments/provenance.tsv`; every data file it names in the data root; the data
root's `truth/<organism>/core/<organism>_core_115_*.{stable_id_event,gene}.txt.gz` of the five development organisms;
`experiments/expression_twice/score/truth.tsv` (the rows of the earlier table, whose gene id is the unit).
Writes split_files.tsv (one row per file), split_experiments.tsv (one row per experiment), lineage_check.tsv and
split.tsv (per experiment: files read, rows, rows whose half differs from the hash, units in each half and in both).
"""
import csv, gzip, hashlib, json, os, re, sys, collections, glob

from common import DATA

D = str(DATA)
REPO = sys.argv[1]
OUT = sys.argv[2]
os.makedirs(OUT, exist_ok=True)
SALT = "idtrack-fold-2026-11-30:"
csv.field_size_limit(10**9)
_h = {}


def drawn(u):
    h = _h.get(u)
    if h is None:
        h = "sealed" if int(hashlib.sha256((SALT + u).encode()).hexdigest()[:8], 16) % 2 == 1 else "open"
        _h[u] = h
    return h


def unver(g):
    return g.split(".")[0] if g.startswith("ENS") else g


def rows_of(path):
    if path.endswith(".parquet"):
        import pyarrow.parquet as pq
        t = pq.read_table(path)
        cols = t.column_names
        for batch in t.to_batches(200000):
            d = batch.to_pydict()
            for i in range(batch.num_rows):
                yield {c: d[c][i] for c in cols}
        return
    if path.endswith(".jsonl"):
        with open(path) as fh:
            for line in fh:
                if line.strip():
                    yield json.loads(line)
        return
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", newline="") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


_earlier = {}


def earlier_id():
    """The earlier table's row -> its unversioned gene id, without GENCODE's `_PAR_Y` suffix."""
    if not _earlier:
        with open(os.path.join(D, "experiments/expression_twice/score/truth.tsv"), newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                _earlier[r["row"]] = r["id"].replace("_PAR_Y", "")
    return _earlier


def any_sealed(units):
    return "sealed" if any(drawn(u) == "sealed" for u in units) else "open"


# experiment-specific: (regex on source, function row -> (units list or None, written half or None, gene_id or None))
def spec(exp, src):
    if exp == "authority_record":
        return lambda r: ([r["unit"]], r["fold"], None)
    if exp == "connected":
        if "/pairs/" in src or "/controls/" in src and "identifier" not in "":
            pass
        if re.search(r"/(units|answers)_|/controls/", src):
            return lambda r: ([r["identifier"]], r["fold"], None)
        return None
    if exp == "contests":
        return lambda r: ([r["unit"]], r["half"], r.get("gene_id"))
    if exp == "crossmodal" and src.endswith("lines.tsv.gz"):
        return lambda r: ([u for u in r["unit"].split(";") if u], r["fold"], None)
    if exp == "crossmodal" and re.search(r"(coalesced|graph)_only_sealed\.tsv$", src):
        return lambda r: ([u for u in r["unit"].split(";") if u], r["fold"], None)
    if exp == "expression_twice":
        # the unit is the gene id of the earlier table's row (score.py: `fold` of the row's `id`), not the answer
        return lambda r: ([earlier_id()[r["old_row"]]], r["fold"], None)
    if exp == "joins":
        return lambda r: (None, r["fold"], r["gene_id"])
    if exp == "knowledge" and src.endswith("/lines.tsv.gz"):
        return lambda r: ([r["truth"] if r["truth"].startswith("HGNC:") else r["second"]], r["fold"], None)
    if exp == "knowledge" and src.endswith("places_lines.tsv.gz"):
        return lambda r: ([r["unit"]], r["fold"], None)
    if exp in ("rebuild",):
        return lambda r: ([r["unit"]], r["fold"], r["gene_id"])
    if exp == "record" and src.endswith("_lines.tsv.gz"):
        return lambda r: ([r["unit"]], r["fold"], r["gene_id"])
    if exp == "recount" and "/truth/" in src:
        return lambda r: ([unver(r["a_gene"])], r["fold"], None)
    if exp == "recount" and "/retired/" in src:
        return lambda r: ([unver(r["gene_id"])], r["fold"], None)
    if exp == "sequence" and src.endswith("answers.tsv"):
        return lambda r: ([r["lineage"]], r["fold"], r["gene_id"])
    if exp == "survey" and "guessers" in src:
        return lambda r: ([r["series"]], r["fold"], None)
    if exp == "tools":
        return lambda r: ([r["unit"]], r["fold"], r["qid"].split("|")[1] if r["qid"].count("|") >= 2 else None)
    if exp == "uc_gwas" and src.endswith("scores/0.2.0/lines.tsv.gz"):
        return lambda r: ([r["pmid"]], r["fold"], None)  # the bare PubMed id (uc_gwas/units.py)
    if exp == "uc_lists" and src.endswith("rows.tsv.gz"):
        return lambda r: ([m for m in re.split(r"[;,]", r["members"]) if m] if r["members"] else [r["content"]], r["fold"], None)
    if exp == "uc_lncrna" and src.endswith("lines.tsv"):
        return lambda r: ([r["unit"]], r["fold"], None)
    if exp == "vocabularies":
        return lambda r: ([r["query"]], r["fold"], None)
    return None


prov = [r for r in csv.DictReader(open(os.path.join(REPO, "results/experiments/provenance.tsv")), delimiter="\t")
        if r["kept"] == "data"]
files_out = []
unit_halves = collections.defaultdict(lambda: collections.defaultdict(set))  # exp -> unit -> {halves}
gene_unit = collections.defaultdict(lambda: collections.defaultdict(set))  # gene -> exp -> {units}
gene_half = collections.defaultdict(lambda: collections.defaultdict(set))  # gene -> exp -> {halves}
recount_seen = 0
examples = collections.defaultdict(list)
for p in prov:
    exp, src = p["experiment"], p["source"]
    if exp == "recount" and "/truth/" in src:
        recount_seen += 1
        # every per-gene file of every library, rule and route: read them all (small)
    f = spec(exp, src)
    if f is None:
        files_out.append((exp, src, "", "", "", "", "no unit column used"))
        continue
    path = os.path.join(D, src)
    n = bad = nounit = 0
    other_half = collections.Counter()
    try:
        for r in rows_of(path):
            n += 1
            units, half, gene = f(r)
            if half not in ("open", "sealed"):
                other_half[str(half)] += 1
            if gene:
                gene_half[gene][exp].add(half)
            if not units:
                nounit += 1
                continue
            if gene:
                for u in units:
                    gene_unit[gene][exp].add(u)
            for u in units:
                unit_halves[exp][u].add(half)
            if half in ("open", "sealed"):
                want = any_sealed(units)
                if exp == "uc_gwas" and half == "sealed" and want == "open" and r.get("held_out") == "1":
                    want = "sealed"  # held out by its date: a unit added after 2020
                if want != half:
                    bad += 1
                    if len(examples[exp]) < 5:
                        examples[exp].append((src, units[:3], half, want))
    except Exception as e:  # report, do not stop
        files_out.append((exp, src, n, bad, nounit, dict(other_half), f"ERROR {type(e).__name__}: {e}"))
        continue
    files_out.append((exp, src, n, bad, nounit, dict(other_half), ""))
    print(exp, src, n, bad, nounit, dict(other_half), flush=True)

with open(os.path.join(OUT, "split_files.tsv"), "w") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["experiment", "source", "rows", "rows_half_differs_from_hash", "rows_without_unit", "other_half_values", "note"])
    w.writerows(files_out)

with open(os.path.join(OUT, "split_experiments.tsv"), "w") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["experiment", "units", "open_units", "sealed_units", "sealed_share", "units_in_both_halves", "unit_examples_in_both", "examples_of_hash_mismatch"])
    for exp, d in sorted(unit_halves.items()):
        o = sum(1 for u, h in d.items() if h == {"open"})
        s = sum(1 for u, h in d.items() if h == {"sealed"})
        both = [u for u, h in d.items() if len(h & {"open", "sealed"}) > 1]
        w.writerow([exp, len(d), o, s, round(s / max(1, o + s), 4), len(both), ";".join(both[:5]), json.dumps(examples.get(exp, []))[:2000]])

with open(os.path.join(OUT, "split.tsv"), "w") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["experiment", "files", "files_without_unit_column", "rows", "rows_half_differs_from_hash",
                "units", "open_units", "sealed_units", "units_in_both_halves"])
    for exp in sorted({f[0] for f in files_out if f[6] != "no unit column used"}):
        fs = [f for f in files_out if f[0] == exp and f[6] != "no unit column used"]
        read = [f for f in fs if not f[6]]
        d = unit_halves.get(exp, {})
        w.writerow([exp, len(read), len(fs) - len(read), sum(f[2] for f in read), sum(f[3] for f in read), len(d),
                    sum(1 for h in d.values() if h == {"open"}), sum(1 for h in d.values() if h == {"sealed"}),
                    sum(1 for h in d.values() if len(h & {"open", "sealed"}) > 1)])

# lineage of Ensembl 115, by a union-find of this script over gene-level events and the gene table
def lineage115(org):
    core = glob.glob(f"{D}/truth/{org}/core/{org}_core_115_*.stable_id_event.txt.gz")[0]
    parent = {}

    def find(x):
        while parent.get(x, x) != x:
            parent[x] = parent.get(parent[x], parent[x])
            x = parent[x]
        return x

    named = set()
    with gzip.open(core, "rt") as fh:
        for line in fh:
            c = line.rstrip("\n").split("\t")
            if c[5] != "gene":
                continue
            o, nw = (None if c[0] == "\\N" else c[0]), (None if c[2] == "\\N" else c[2])
            for x in (o, nw):
                if x:
                    named.add(x)
            if o and nw and o != nw:
                a, b = find(o), find(nw)
                if a != b:
                    parent[max(a, b)] = min(a, b)
    gene = core.replace("stable_id_event", "gene")
    gid = re.compile(r"^ENS[A-Z]*G\d+$")
    with gzip.open(gene, "rt") as fh:
        for line in fh:
            for x in line.rstrip("\n").split("\t"):
                if gid.match(x):
                    named.add(x)
    return {x: find(x) for x in named}


prefixes = {"homo_sapiens": "ENSG0", "mus_musculus": "ENSMUSG", "sus_scrofa": "ENSSSCG", "macaca_mulatta": "ENSMMUG",
            "macaca_fascicularis": "ENSMFAG"}
lin = {}
for org in prefixes:
    lin.update(lineage115(org))
    print("lineage", org, len(lin), flush=True)

with open(os.path.join(OUT, "lineage_check.tsv"), "w") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["experiment", "gene_ids", "named_at_115", "unit_equals_my_115_lineage", "unit_differs", "not_named_at_115",
                "gene_with_several_units", "gene_with_both_halves", "examples_differ", "examples_not_named"])
    per = collections.defaultdict(lambda: collections.Counter())
    ex = collections.defaultdict(lambda: collections.defaultdict(list))
    for g, by in gene_unit.items():
        for exp, us in by.items():
            c = per[exp]
            c["genes"] += 1
            if len(us) > 1:
                c["several"] += 1
            u = next(iter(us))
            if g in lin:
                c["named"] += 1
                if lin[g] == u:
                    c["eq"] += 1
                else:
                    c["diff"] += 1
                    if len(ex[exp]["d"]) < 5:
                        ex[exp]["d"].append((g, u, lin[g]))
            else:
                c["notnamed"] += 1
                if len(ex[exp]["n"]) < 5:
                    ex[exp]["n"].append((g, u))
    for g, by in gene_half.items():
        for exp, hs in by.items():
            if len(hs & {"open", "sealed"}) > 1:
                per[exp]["bothhalves"] += 1
    # joins: no unit column; its half by the lineage of 115 computed here
    jc = collections.Counter()
    for g, by in gene_half.items():
        if "joins" in by:
            hs = by["joins"] & {"open", "sealed"}
            if g in lin and len(hs) == 1:
                jc["named"] += 1
                jc["eq" if drawn(lin[g]) == next(iter(hs)) else "diff"] += 1
            else:
                jc["other"] += 1
    for exp, c in sorted(per.items()):
        w.writerow([exp, c["genes"], c["named"], c["eq"], c["diff"], c["notnamed"], c["several"], c["bothhalves"],
                    json.dumps(ex[exp]["d"]), json.dumps(ex[exp]["n"])])
    w.writerow(["joins(by half of the lineage of 115)", "", jc["named"], jc["eq"], jc["diff"], jc["other"], "", "", "", ""])
    # the same gene id, several experiments: the same unit?
    cross = collections.Counter()
    for g, by in gene_unit.items():
        us = {next(iter(v)) for v in by.values()}
        if len(by) > 1:
            cross["genes_in_several_experiments"] += 1
            if len(us) > 1:
                cross["with_different_units"] += 1
    w.writerow(["cross-experiment", cross["genes_in_several_experiments"], "", "", cross["with_different_units"], "", "", "", "", ""])
print("done", flush=True)
