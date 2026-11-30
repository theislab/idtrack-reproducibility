"""The steps of the sequence experiment for one organism, each writing its own files and resumable by rerunning.

    python -m idtrack_reproducibility.experiments.sequence <step> --organism <o> [--scope pilot]

1. `fetch`: the files of Ensembl's FTP the scope needs, into the store (`raw/`, `store.py`); `plan` prints them with
   their sizes from the listings and fetches nothing.
2. `units`: the retired ids, the recorded links and the controls of the scope (`products/<o>/queries.tsv.gz`,
   `links.tsv.gz`, `controls.tsv.gz`).
3. `sequences`: the transcript tables of every release involved (`derived/<o>/transcripts/<release>.tsv.gz`) and one
   FASTA of the transcripts to align, each named `<release>:<transcript>` (`derived/<o>/queries.fa`).
4. `align`: the genome's index and the alignment (`derived/<o>/alignments.paf`; `products/<o>/align.json`: the
   aligner's version and command, time, processor time and peak memory).
5. `evaluate`: one row per (old gene, its release, target release) with the instrument's answer
   (`products/<o>/sequence.tsv.gz`) and the place instrument's beside it (`products/<o>/place.tsv.gz`);
   `products/<o>/product.json` records the thresholds' sha256, the aligner and the counts.

IDTrack's answers are a step of their own (`answers.py`), run in IDTrack's environment; the scoring (`score.py`)
reads the products and the answers.
"""
import collections
import gzip
import hashlib
import json
import os
import time

from idtrack_reproducibility.experiments.sequence import align as A
from idtrack_reproducibility.experiments.sequence import ensembl as E
from idtrack_reproducibility.experiments.sequence import fasta as FA
from idtrack_reproducibility.experiments.sequence import fetch as F
from idtrack_reproducibility.experiments.sequence import instrument as I
from idtrack_reproducibility.experiments.sequence import place as P
from idtrack_reproducibility.experiments.sequence import store as S
from idtrack_reproducibility.experiments.sequence import units as U
from idtrack_reproducibility.harness import harness_lib as H

TARGET = 115
SEED = 20261130
CONTROLS_PER_GROUP = 300
# The pilot (docs/experiments/sequence.md, "The pilot"): windows of last releases, and the releases the controls
# are drawn at (one per assembly the windows read, and one within the target's assembly).
SCOPES = {
    "pilot": {
        "homo_sapiens": dict(windows=[(97, 114), (75, 75)], controls=[75, 112]),
        "sus_scrofa": dict(windows=[(98, 109)], controls=[106]),
    },
}

QUERY_COLUMNS = ["gene_id", "release", "targets", "roles", "region", "gene_version", "gene_biotype", "group", "lineage",
                 "fold"]
LINK_COLUMNS = ["x", "y", "L", "T", "session", "score", "x_lives", "y_at_T", "lineage", "fold"]
CONTROL_COLUMNS = ["gene_id", "release", "target", "group", "fold", "neighbour", "tandem", "antisense", "random"]
SEQUENCE_COLUMNS = ["gene_id", "release", "target", "roles", "region", "gene_biotype", "group", "lineage", "fold",
                    "n_transcripts",
                    "n_aligned", "aligned_bases", "identity_min", "places", "class", "named", "hits", "multicopy",
                    "n_equal", "copy_genes", "identical_genes", "self_at_target", "self_judgement"]
PLACE_COLUMNS = ["gene_id", "release", "target", "lineage", "fold", "place_class", "place_named", "place_hits", "mapped"]


def products(org):
    return os.path.join(S.root(), "products", org)


def derived(org):
    return os.path.join(S.root(), "derived", org)


def spec(org, scope):
    try:
        return SCOPES[scope][org]
    except KeyError:
        raise SystemExit(f"no scope {scope!r} for {org}") from None


def _write(path, columns, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    H.write_tsv_gz(path, columns, ([r.get(c, "") for c in columns] for r in rows))


def releases_of(org, scope):
    """(old releases, target releases) the scope reads (from its stored units when they exist)."""
    sp = spec(org, scope)
    q = os.path.join(products(org), "queries.tsv.gz")
    if os.path.exists(q):
        rows = H.read_tsv(q)
        old = {int(r["release"]) for r in rows}
        targets = {int(t) for r in rows for t in r["targets"].split(";")}
        return sorted(old), sorted(targets)
    old = set(sp["controls"])
    targets = {TARGET}
    for lo, hi in sp["windows"]:
        old |= set(range(lo, hi + 1))
        targets |= set(range(lo + 1, hi + 2))
    return sorted(old), sorted(targets)


def step_plan(org, scope, dry=True):
    old, targets = releases_of(org, scope)
    return F.run(org, old, targets, dry=dry)


def step_units(org, scope):
    sp = spec(org, scope)
    u = U.Units(org, TARGET)
    lin = u.lineages()
    q = {}

    def add(g, L, target, role):
        r = q.setdefault((g, L), dict(gene_id=g, release=L, targets=set(), roles=set()))
        r["targets"].add(target)
        r["roles"].add(role)

    links = []
    for lo, hi in sp["windows"]:
        for g, L in u.retired(lo, hi):
            add(g, L, TARGET, "retired")
        for k in u.links(lo, hi):
            if not k["x_at_L"]:
                continue  # an event whose old id the GTF of L does not list has no transcripts to read
            add(k["x"], k["L"], k["T"], "link_source")
            k["lineage"] = lin.get(k["x"], k["x"])
            k["fold"] = U.fold(k["lineage"])
            links.append(k)
    controls = []
    tm = P.models(org, TARGET)
    for L in sp["controls"]:
        for c in u.controls(L, CONTROLS_PER_GROUP, SEED, tm):
            add(c["gene"], L, TARGET, "control")
            controls.append(dict(gene_id=c["gene"], release=L, target=TARGET, group=c["group"],
                                 fold=U.fold(lin.get(c["gene"], c["gene"])), neighbour=c["neighbour"],
                                 tandem=c["tandem"], antisense=c["antisense"], random=c["random"]))
    rows = []
    for (g, L), r in sorted(q.items()):
        at = u.row(g, L)
        rows.append(dict(r, targets=";".join(map(str, sorted(r["targets"]))), roles=";".join(sorted(r["roles"])),
                         region=at.get("region", ""), gene_version=at.get("gene_version", ""),
                         gene_biotype=at.get("gene_biotype", ""), group=U.group(at.get("gene_biotype", "")),
                         lineage=lin.get(g, g), fold=U.fold(lin.get(g, g))))
    _write(os.path.join(products(org), "queries.tsv.gz"), QUERY_COLUMNS, rows)
    _write(os.path.join(products(org), "links.tsv.gz"), LINK_COLUMNS, links)
    _write(os.path.join(products(org), "controls.tsv.gz"), CONTROL_COLUMNS, controls)
    print(f"{org}: {len(rows)} genes to align, {len(links)} links, {len(controls)} controls", flush=True)


BIOMART = {115: "https://sep2025.archive.ensembl.org/biomart/martservice"}  # Ensembl's archive of release 115
BIOMART_QUERY = ('<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" '
                 'formatter="TSV" header="1" uniqueRows="1" datasetConfigVersion="0.6"><Dataset name="{ds}_gene_ensembl" '
                 'interface="default"><Filter name="ensembl_gene_id" value="{ids}"/><Attribute name="ensembl_gene_id"/>'
                 '<Attribute name="{ds}_paralog_ensembl_gene"/><Attribute name="{ds}_paralog_perc_id"/>'
                 '<Attribute name="{ds}_paralog_perc_id_r1"/></Dataset></Query>')
DATASET = {"homo_sapiens": "hsapiens", "sus_scrofa": "sscrofa", "mus_musculus": "mmusculus",
           "macaca_mulatta": "mmulatta", "macaca_fascicularis": "mfascicularis"}


def step_paralogs(org, scope, batch=None):
    """The controls' paralogues by Ensembl's own homology (BioMart of the target release), fetched once into the
    store in batches of gene ids; the nearest paralogue of a control is the one of highest identity (the smaller of
    the two identities) that is a gene of the target's models (`products/<o>/paralogs.tsv.gz`)."""
    import urllib.parse

    ctl = H.read_tsv(os.path.join(products(org), "controls.tsv.gz"))
    genes = sorted({c["gene_id"] for c in ctl})
    # the archive refuses an address of more than about 8 kB: 400 ids of 15 characters, 200 of longer ones
    batch = batch or (400 if max(map(len, genes)) <= 15 else 200)
    ds = DATASET[org]
    best = {}
    tm = P.models(org, TARGET)
    for i in range(0, len(genes), batch):
        part = genes[i:i + batch]
        q = BIOMART_QUERY.format(ds=ds, ids=",".join(part))
        digest = hashlib.sha256(q.encode()).hexdigest()[:16]
        f = S.fetch(BIOMART[TARGET] + "?query=" + urllib.parse.quote(q),
                    path=f"biomart/release-{TARGET}/{org}/paralogs_{i // batch:03d}_{digest}.tsv")
        with open(f) as fh:
            head = fh.readline()
            if not head.startswith("Gene stable ID"):
                raise SystemExit(f"{f}: not a BioMart table ({head[:80]!r})")
            for line in fh:
                x = line.rstrip("\n").split("\t")
                if len(x) < 4 or not x[1] or x[1] == x[0] or x[1] not in tm.genes:
                    continue
                ident = min(float(x[2] or 0), float(x[3] or 0))
                if x[0] not in best or (-ident, x[1]) < (-best[x[0]][1], best[x[0]][0]):
                    best[x[0]] = (x[1], ident)
    rows = [dict(gene_id=g, paralog=best[g][0], identity=best[g][1]) for g in genes if g in best]
    _write(os.path.join(products(org), "paralogs.tsv.gz"), ["gene_id", "paralog", "identity"], rows)
    print(f"{org}: {len(rows)} of {len(genes)} controls with a paralogue", flush=True)


def transcript_sources(org, rel):
    return [S.local(a) for a, _ in E.transcript_files(org, rel)]


def step_sequences(org, scope):
    old, targets = releases_of(org, scope)
    for r in sorted(set(old) | set(targets)):
        FA.make_table(org, r, transcript_sources(org, r))
    q = H.read_tsv(os.path.join(products(org), "queries.tsv.gz"))
    by_rel = collections.defaultdict(set)
    for r in q:
        by_rel[int(r["release"])].add(r["gene_id"])
    out = os.path.join(derived(org), "queries.fa")
    n, missing = 0, 0
    with open(out + ".tmp", "w") as fo:
        for rel, genes in sorted(by_rel.items()):
            tx = [t for t, row in FA.read_table(org, rel).items() if row["gene_id"] in genes]
            have = {row["gene_id"] for t, row in FA.read_table(org, rel).items() if row["gene_id"] in genes}
            missing += len(genes - have)
            n += FA.write_selection(transcript_sources(org, rel), tx, fo, f"{rel}:")
    os.replace(out + ".tmp", out)
    print(f"{org}: {n} transcripts written; {missing} genes with no transcript in the release's files", flush=True)


def assembly_of(org, rel):
    return H.gtf_assemblies(org)[rel]


def step_align(org, scope, threads):
    th, sha = I.thresholds()
    _, targets = releases_of(org, scope)
    asms = {assembly_of(org, t) for t in targets}
    if len(asms) != 1:
        raise SystemExit(f"{org}: the targets lie on several assemblies {sorted(asms)}; one alignment per assembly")
    asm = asms.pop()
    last = max(t for t in targets if assembly_of(org, t) == asm)
    genome = S.local(E.genome_file(org, last)[0])
    mmi, mi = A.index(org, asm, genome, th, threads)
    paf = os.path.join(derived(org), "alignments.paf")
    queries = os.path.join(derived(org), "queries.fa")
    m = A.run(mmi, queries, paf, th, threads)
    n_q = sum(1 for line in open(queries) if line.startswith(">"))
    rec = dict(organism=org, assembly=asm, genome=os.path.basename(genome), minimap2=A.version(), threads=threads,
               thresholds_sha256=sha, index=mi, align=m, transcripts=n_q, paf_bytes=os.path.getsize(paf),
               index_bytes=os.path.getsize(mmi), time=time.strftime("%Y-%m-%dT%H:%M:%S"))
    old = os.path.join(products(org), "align.json")
    os.makedirs(products(org), exist_ok=True)
    with open(old, "w") as fo:
        json.dump(rec, fo, indent=1)
    print(json.dumps(rec), flush=True)


def read_paf(path):
    """{(release, transcript): [parsed lines]}."""
    out = collections.defaultdict(list)
    with open(path) as fh:
        for line in fh:
            a = I.parse_paf(line)
            rel, tx = a["q"].split(":", 1)
            out[(int(rel), tx)].append(a)
    return out


def step_evaluate(org, scope):
    th, sha = I.thresholds()
    q = H.read_tsv(os.path.join(products(org), "queries.tsv.gz"))
    paf = read_paf(os.path.join(derived(org), "alignments.paf"))
    tables = {}

    def table(rel):
        if rel not in tables:
            tables[rel] = FA.read_table(org, rel)
        return tables[rel]

    tx_of = collections.defaultdict(list)
    for r in sorted({int(x["release"]) for x in q}):
        for t, row in table(r).items():
            tx_of[(row["gene_id"], r)].append(t)
    targets, places, shas = {}, {}, {}
    present = {}
    seq_rows, place_rows = [], []
    for r in q:
        g, L = r["gene_id"], int(r["release"])
        txs = tx_of.get((g, L), [])
        alns = {t: paf.get((L, t), []) for t in txs}
        tx_sha = {t: table(L)[t]["sha256"] for t in txs}
        for T in (int(x) for x in r["targets"].split(";")):
            if T not in targets:
                targets[T] = P.models(org, T)
                places[T] = P.Place(org, T)
                sm = collections.defaultdict(set)
                for t, row in table(T).items():
                    sm[row["sha256"]].add(row["gene_id"])
                shas[T] = sm
                present[T] = set(H.gtf_genes(org, T) or {})
            ev = I.gene_evidence(alns, targets[T], th, shas[T], tx_sha)
            self_at = g in targets[T].genes
            seq_rows.append(dict(gene_id=g, release=L, target=T, roles=r["roles"], region=r["region"],
                                 gene_biotype=r["gene_biotype"], group=r["group"], lineage=r["lineage"],
                                 fold=r["fold"], n_transcripts=ev["n_transcripts"],
                                 n_aligned=ev["n_aligned"], aligned_bases=ev["aligned_bases"],
                                 identity_min=ev["identity"], places=ev["places"], **{"class": ev["cls"]},
                                 named=";".join(ev["named"]),
                                 hits=";".join(f"{k}:{v}" for k, v in list(ev["hits"].items())[:20]),
                                 multicopy=int(ev["multicopy"]), n_equal=ev["n_equal"],
                                 copy_genes=";".join(ev["copy_genes"][:50]),
                                 identical_genes=";".join(ev["identical"]), self_at_target=int(g in present[T]),
                                 self_judgement=I.judge_pair(ev, g, th) if self_at else ""))
            pl = places[T].of(g, L)
            place_rows.append(dict(gene_id=g, release=L, target=T, lineage=r["lineage"], fold=r["fold"],
                                   place_class=pl["cls"],
                                   place_named=";".join(pl.get("expect") or []),
                                   place_hits=";".join(f"{k}:{v}" for k, v in list((pl.get("hits") or {}).items())[:20]),
                                   mapped=json.dumps(pl.get("mapped")) if pl.get("mapped") else ""))
    _write(os.path.join(products(org), "sequence.tsv.gz"), SEQUENCE_COLUMNS, seq_rows)
    _write(os.path.join(products(org), "place.tsv.gz"), PLACE_COLUMNS, place_rows)
    counts = collections.Counter((r["target"] == TARGET, r["class"]) for r in seq_rows)
    rec = dict(organism=org, scope=scope, thresholds_sha256=sha, thresholds=th, rows=len(seq_rows),
               classes_at_target={k[1]: v for k, v in counts.items() if k[0]},
               time=time.strftime("%Y-%m-%dT%H:%M:%S"))
    al = os.path.join(products(org), "align.json")
    if os.path.exists(al):
        rec["align"] = json.load(open(al))
    with open(os.path.join(products(org), "product.json"), "w") as fo:
        json.dump(rec, fo, indent=1)
    print(json.dumps(rec["classes_at_target"]), flush=True)


def read_gz_tsv(path):
    with gzip.open(path, "rt") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            yield dict(zip(head, line.rstrip("\n").split("\t")))
