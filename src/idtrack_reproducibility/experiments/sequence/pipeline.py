"""The steps of the sequence experiment for one organism, each writing its own files and resumable by rerunning.

    python -m idtrack_reproducibility.experiments.sequence.cli <step> --organism <o> [--scope pilot|full]
           [--thresholds primary|ensembl]

1. `units`: the retired ids, the recorded links and the controls of the scope (`products/<scope>/<o>/queries.tsv.gz`,
   `links.tsv.gz`, `controls.tsv.gz`); `paralogs`: the controls' paralogues (BioMart).
2. `fetch`: the files of Ensembl's FTP the scope needs, into the store (`raw/`, `store.py`), for the releases of the
   scope's stored units when they were made for the target release, else of the scope's definition (`releases_of`);
   `plan` prints them with their sizes from the listings and fetches nothing else. Only these two, `paralogs` and
   `projection` ask the network; the later steps read the store, and stop on a file it lacks.
3. `sequences`: the transcript tables of every release involved (`derived/<o>/transcripts/<release>.tsv.gz`), the
   transcripts Ensembl's files do not hold built from the GTF and the genome (`genomic.py`), and one FASTA of the
   transcripts to align per assembly of the targets, each named `<release>:<transcript>`
   (`derived/<o>/<scope>/queries_<assembly>.fa`).
4. `align`: per assembly of the targets, the genome's index and the alignment
   (`derived/<o>/<scope>/alignments_<assembly>.paf`; `products/<scope>/<o>/align.json`: the aligner's version and
   command, time, processor time and peak memory per assembly). `--drop-index` removes each index after its
   alignment (it is rebuilt from the stored genome).
5. `evaluate`: one row per (old gene, its release, target release) with the instrument's answer (`sequence.tsv.gz`)
   and the place instrument's beside it (`place.tsv.gz`), in the scope's folder or, for another thresholds file
   than the primary one, in its sub-folder `thresholds_<name>/`; `product.json` records the thresholds' sha256, the
   aligner and the counts.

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
from idtrack_reproducibility.experiments.sequence import genomic as GN
from idtrack_reproducibility.experiments.sequence import instrument as I
from idtrack_reproducibility.experiments.sequence import place as P
from idtrack_reproducibility.experiments.sequence import store as S
from idtrack_reproducibility.experiments.sequence import units as U
from idtrack_reproducibility.harness import fetch_tables as FT
from idtrack_reproducibility.harness import harness_lib as H
from idtrack_reproducibility.target import TARGET

SEED = 20261130
# The organisms of the scope `full`: the five on which the benchmarks were developed (human, mouse, pig, rhesus and
# cynomolgus macaque) and seven on which nothing was developed, whose graphs IDTrack ships: twelve vertebrates, eleven
# of them mammals. Zebrafish, the one fish, is a row of its own, never pooled with the mammals.
ORGANISMS = ("homo_sapiens", "mus_musculus", "sus_scrofa", "macaca_mulatta", "macaca_fascicularis",
             "rattus_norvegicus", "callithrix_jacchus", "pan_troglodytes", "gorilla_gorilla", "oryctolagus_cuniculus",
             "microcebus_murinus", "danio_rerio")
# The scopes (docs/experiments/sequence.md, "Scopes"). `pilot`: windows of last releases and the releases the
# controls are drawn at (to the target), 300 unchanged genes per biotype group. `full`: every release of the organism
# before the target, and controls of both kinds (unchanged, version changed), 200 per group and kind, at every change
# of assembly (the last release of the old assembly to the first of the new) and to the target (from the last
# release of every earlier assembly and from the first release of the target's).
SCOPES = {
    "pilot": {
        "homo_sapiens": dict(windows=[(97, 114), (75, 75)], controls=[75, 112]),
        "sus_scrofa": dict(windows=[(98, 109)], controls=[106]),
    },
    "full": {o: "full" for o in ORGANISMS},
}
CONTROLS_PER_GROUP = {"pilot": 300, "full": 200}
STATE = dict(scope="pilot", thresholds="primary")


def configure(scope="pilot", thresholds="primary"):
    """The scope and thresholds file every step of this process uses."""
    if scope not in SCOPES:
        raise SystemExit(f"no scope {scope!r}: {sorted(SCOPES)}")
    STATE.update(scope=scope, thresholds=thresholds)

QUERY_COLUMNS = ["gene_id", "release", "targets", "roles", "region", "gene_version", "gene_biotype", "group", "lineage",
                 "fold"]
LINK_COLUMNS = ["x", "y", "L", "T", "session", "score", "x_lives", "y_at_T", "lineage", "fold"]
CONTROL_COLUMNS = ["gene_id", "release", "target", "kind", "group", "fold", "neighbour", "tandem", "antisense",
                   "random"]
SEQUENCE_COLUMNS = ["gene_id", "release", "target", "roles", "region", "gene_biotype", "group", "lineage", "fold",
                    "n_transcripts",
                    "n_aligned", "aligned_bases", "identity_min", "places", "class", "named", "hits", "multicopy",
                    "n_equal", "copy_genes", "identical_genes", "self_at_target", "self_judgement"]
PLACE_COLUMNS = ["gene_id", "release", "target", "lineage", "fold", "place_class", "place_named", "place_hits", "mapped"]


def products(org):
    """The scope's folder of an organism: its units, controls, paralogues and IDTrack's answers."""
    return os.path.join(S.root(), "products", STATE["scope"], org)


def results(org):
    """Where the instrument's products and the scores of the current thresholds file lie."""
    t = STATE["thresholds"]
    return products(org) if t == "primary" else os.path.join(products(org), f"thresholds_{t}")


def derived(org):
    """What every scope shares (transcript and exon tables, genome indexes)."""
    return os.path.join(S.root(), "derived", org)


def scoped(org):
    return os.path.join(derived(org), STATE["scope"])


def thresholds():
    return I.thresholds(I.threshold_file(STATE["thresholds"]))


def eras(org):
    """[(assembly, first release, last release)] of the organism's GTF releases up to the target."""
    out = []
    asm = H.gtf_assemblies(org)
    for r in H.gtf_releases(org):
        if r > TARGET:
            break
        a = asm.get(r, "")
        if out and out[-1][0] == a:
            out[-1][2] = r
        else:
            out.append([a, r, r])
    return [tuple(x) for x in out]


def spec(org, scope):
    try:
        sp = SCOPES[scope][org]
    except KeyError:
        raise SystemExit(f"no scope {scope!r} for {org}") from None
    if sp != "full":
        return dict(sp, control_pairs=[(L, TARGET, "unchanged") for L in sp["controls"]])
    er = eras(org)
    first = er[0][1]
    pairs = []
    for (a0, f0, l0), (a1, f1, l1) in zip(er, er[1:]):
        for kind in ("unchanged", "version_changed"):
            pairs.append((l0, f1, kind))
    for a, f, last in er:
        L = f if a == er[-1][0] else last
        for kind in ("unchanged", "version_changed"):
            if L < TARGET:
                pairs.append((L, TARGET, kind))
    return dict(windows=[(first, TARGET - 1)], control_pairs=sorted(set(pairs)))


def _write(path, columns, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    H.write_tsv_gz(path, columns, ([r.get(c, "") for c in columns] for r in rows))


def stored_units(org):
    """The scope's stored units (`queries.tsv.gz`) when they were made for the target release, else None. Every unit
    set of a scope asks the target (its retired ids and its controls to the target are among its rows) and nothing
    after it, so units made for the present target are those whose latest target is it; units of a run at another
    target (a store that kept an earlier run's products) say nothing of what the present target needs."""
    q = os.path.join(products(org), "queries.tsv.gz")
    if not os.path.exists(q):
        return None
    rows = H.read_tsv(q)
    targets = {int(t) for r in rows for t in r["targets"].split(";") if t}
    return rows if targets and max(targets) == TARGET else None


def releases_of(org, scope):
    """(old releases, target releases) the scope reads: from its stored units when they were made for the target
    release (`stored_units`), else from the scope's definition."""
    rows = stored_units(org)
    if rows is not None:
        old = {int(r["release"]) for r in rows}
        targets = {int(t) for r in rows for t in r["targets"].split(";")}
        return sorted(old), sorted(targets)
    sp = spec(org, scope)
    old = {L for L, T, k in sp["control_pairs"]}
    targets = {TARGET} | {T for L, T, k in sp["control_pairs"]}
    for lo, hi in sp["windows"]:
        old |= set(range(lo, hi + 1))
        targets |= set(range(lo + 1, hi + 2))
    return sorted(old), sorted(targets)


def step_plan(org, scope, dry=True):
    old, targets = releases_of(org, scope)
    return F.run(org, old, targets, dry=dry, every_gtf=scope != "pilot")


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
    tms = {}
    for L, T, kind in sp["control_pairs"]:
        if T not in tms:
            tms[T] = P.models(org, T)
        for c in u.controls(L, CONTROLS_PER_GROUP[scope], SEED, tms[T], T=T, kind=kind):
            add(c["gene"], L, T, "control")
            controls.append(dict(gene_id=c["gene"], release=L, target=T, kind=kind, group=c["group"],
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


BIOMART = f"https://{FT.ARCHIVE[TARGET]}.archive.ensembl.org/biomart/martservice"  # the archive of the target release
BIOMART_QUERY = ('<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" '
                 'formatter="TSV" header="1" uniqueRows="1" datasetConfigVersion="0.6" completionStamp="1">'
                 '<Dataset name="{ds}_gene_ensembl" '
                 'interface="default"><Filter name="ensembl_gene_id" value="{ids}"/><Attribute name="ensembl_gene_id"/>'
                 '<Attribute name="{ds}_paralog_ensembl_gene"/><Attribute name="{ds}_paralog_perc_id"/>'
                 '<Attribute name="{ds}_paralog_perc_id_r1"/></Dataset></Query>')
PARALOG_HEADER = "Gene stable ID"  # the first column's name in BioMart's header of the table asked
COMPLETE = "[success]"  # BioMart's last line of an answer sent whole (the query's `completionStamp`)


def dataset(org):
    """The short name of an organism's BioMart dataset (`hsapiens` of `hsapiens_gene_ensembl`), which also names its
    paralogue attributes, from Ensembl's names of the organism (`harness_lib.ENSEMBL_NAMES`)."""
    ds = H.ENSEMBL_NAMES[org][0]
    if not ds.endswith("_gene_ensembl"):
        raise SystemExit(f"{org}: {ds} is not a gene dataset of BioMart's Ensembl mart")
    return ds[: -len("_gene_ensembl")]


def last_line(path):
    """The last line of a file that is not empty (read from its end)."""
    with open(path, "rb") as fh:
        fh.seek(0, os.SEEK_END)
        end = fh.tell()
        fh.seek(max(0, end - 4096))
        lines = [x for x in fh.read().split(b"\n") if x.strip()]
    return lines[-1].decode("utf-8", "replace").strip() if lines else ""


def paralog_answer(path):
    """Why a stored answer of BioMart is not the whole table of paralogues asked (`store.fetch`'s check), else None:
    an answer that names an error, one that is not the table, or one without BioMart's completion stamp as its last
    line (cut short: `partial`)."""
    with open(path, encoding="utf-8", errors="replace") as fh:
        head = fh.readline().rstrip("\n")
    error = H.biomart_error(head)
    if error:
        return f"BioMart: {error}"
    if not head.startswith(PARALOG_HEADER):
        return f"not a BioMart table: {head[:200]}"
    return None if last_line(path) == COMPLETE else "partial: no completion stamp"



def step_paralogs(org, scope, batch=None):
    """The controls' paralogues by Ensembl's own homology (BioMart of the target release), fetched once into the
    store in batches of gene ids; the nearest paralogue of a control is the one of highest identity (the smaller of
    the two identities) that is a gene of the target's models (`products/<o>/paralogs.tsv.gz`)."""
    import urllib.parse

    ctl = H.read_tsv(os.path.join(products(org), "controls.tsv.gz"))
    genes = sorted({c["gene_id"] for c in ctl if int(c["target"]) == TARGET})
    # the archive refuses an address of more than about 8 kB: 400 ids of 15 characters, 200 of longer ones
    batch = batch or (400 if max(map(len, genes)) <= 15 else 200)
    ds = dataset(org)
    best = {}
    tm = P.models(org, TARGET)
    for i in range(0, len(genes), batch):
        part = genes[i:i + batch]
        q = BIOMART_QUERY.format(ds=ds, ids=",".join(part))
        digest = hashlib.sha256(q.encode()).hexdigest()[:16]
        f = S.fetch(BIOMART + "?query=" + urllib.parse.quote(q),
                    path=f"biomart/release-{TARGET}/{org}/paralogs_{i // batch:03d}_{digest}.tsv",
                    check=paralog_answer, step="paralogs")
        why = paralog_answer(f)
        if why:
            raise SystemExit(f"{f}: {why}")
        with open(f) as fh:
            fh.readline()
            for line in fh:
                if line.strip() == COMPLETE:
                    break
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


def assembly_of(org, rel):
    return H.gtf_assemblies(org)[rel]


def genome_of(org, asm):
    """The stored genome of an assembly: the one Ensembl serves at the release `fetch.genome_release` names."""
    last = F.genome_release(H.gtf_assemblies(org), asm)
    return S.local(E.genome_file(org, last)[0])


def step_sequences(org, scope, force=False):
    old, targets = releases_of(org, scope)
    for r in sorted(set(old) | set(targets)):
        FA.make_table(org, r, transcript_sources(org, r), force=force)
    q = H.read_tsv(os.path.join(products(org), "queries.tsv.gz"))
    by_rel = collections.defaultdict(set)
    want = collections.defaultdict(set)  # (release, gene) -> assemblies of its targets
    for r in q:
        L = int(r["release"])
        by_rel[L].add(r["gene_id"])
        for t in r["targets"].split(";"):
            want[(L, r["gene_id"])].add(assembly_of(org, int(t)))
    report = dict(written={}, built={}, not_built={})
    files = {}
    os.makedirs(scoped(org), exist_ok=True)
    for asm in sorted({a for v in want.values() for a in v}):
        files[asm] = open(os.path.join(scoped(org), f"queries_{asm}.fa.tmp"), "w")
    for rel, genes in sorted(by_rel.items()):
        # the genes the release's files hold no transcript of (the built table is not asked: it is what is made here)
        have = {row["gene_id"] for row in FA.read_table(org, rel, built=False).values() if row["gene_id"] in genes}
        missing = genes - have
        sources = transcript_sources(org, rel)
        if missing and scope != "pilot":
            gtf = S.local(E.gtf_file(org, rel)[0])
            _, fa, built, not_built = GN.make(org, rel, missing, gtf, genome_of(org, assembly_of(org, rel)), force=force)
            report["built"][rel], report["not_built"][rel] = len(built), len(not_built)
            sources = sources + [fa]
        table = FA.read_table(org, rel)
        for asm, fo in files.items():
            sel = {g for g in genes if asm in want[(rel, g)]}
            tx = [t for t, row in table.items() if row["gene_id"] in sel]
            report["written"][f"{asm}:{rel}"] = FA.write_selection(sources, tx, fo, f"{rel}:")
    for asm, fo in files.items():
        fo.close()
        os.replace(fo.name, fo.name[: -len(".tmp")])
    with open(os.path.join(products(org), "sequences.json"), "w") as fo:
        json.dump(report, fo, indent=1)
    print(f"{org}: {sum(report['written'].values())} transcripts written for {len(files)} assemblies; built for "
          f"{sum(report['built'].values())} genes, not built for {sum(report['not_built'].values())}", flush=True)


def step_align(org, scope, threads, drop_index=False, force=False):
    th, sha = I.thresholds()  # the aligner's settings are those of the primary file for every thresholds file
    recs = {}
    out = os.path.join(products(org), "align.json")
    if os.path.exists(out):
        recs = json.load(open(out)).get("assemblies", {})
    for f in sorted(os.listdir(scoped(org))):
        if not (f.startswith("queries_") and f.endswith(".fa")):
            continue
        asm = f[len("queries_"):-len(".fa")]
        paf = os.path.join(scoped(org), f"alignments_{asm}.paf")
        if os.path.exists(paf) and asm in recs and not force:
            continue
        genome = genome_of(org, asm)
        mmi, mi = A.index(org, asm, genome, th, threads)
        queries = os.path.join(scoped(org), f)
        m = A.run(mmi, queries, paf, th, threads)
        recs[asm] = dict(genome=os.path.basename(genome), index=mi, align=m,
                         transcripts=sum(1 for line in open(queries) if line.startswith(">")),
                         paf_bytes=os.path.getsize(paf), index_bytes=os.path.getsize(mmi),
                         time=time.strftime("%Y-%m-%dT%H:%M:%S"))
        if drop_index:
            os.remove(mmi)  # derived: rebuilt from the stored genome by `align.index`
            recs[asm]["index_removed"] = True
        with open(out, "w") as fo:
            json.dump(dict(organism=org, minimap2=A.version(), threads=threads, thresholds_sha256=sha,
                           assemblies=recs), fo, indent=1)
        print(asm, json.dumps(recs[asm]), flush=True)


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
    """The instrument and place, one target release at a time (its models freed after it)."""
    th, sha = thresholds()
    q = H.read_tsv(os.path.join(products(org), "queries.tsv.gz"))
    by_target = collections.defaultdict(list)
    for r in q:
        for T in (int(x) for x in r["targets"].split(";")):
            by_target[T].append(r)
    genes_at = collections.defaultdict(set)
    for r in q:
        genes_at[int(r["release"])].add(r["gene_id"])
    tx_of, tx_sha = collections.defaultdict(list), {}  # only the queried genes' transcripts are kept
    for rel, genes in sorted(genes_at.items()):
        for t, row in FA.read_table(org, rel).items():
            if row["gene_id"] in genes:
                tx_of[(row["gene_id"], rel)].append(t)
                tx_sha[(rel, t)] = row["sha256"]
    pafs = {}
    seq_rows, place_rows = [], []
    for T in sorted(by_target):
        asm = assembly_of(org, T)
        if asm not in pafs:
            pafs = {asm: read_paf(os.path.join(scoped(org), f"alignments_{asm}.paf"))}
        paf = pafs[asm]
        models = P.models(org, T)
        place = P.Place(org, T, target_models=models)
        sm = collections.defaultdict(set)
        for t, row in FA.read_table(org, T).items():
            sm[row["sha256"]].add(row["gene_id"])
        present = set(H.gtf_genes(org, T) or {})
        prev = None
        for r in sorted(by_target[T], key=lambda x: (int(x["release"]), x["gene_id"])):
            g, L = r["gene_id"], int(r["release"])
            if L != prev:  # one source release's models at a time
                place.models.pop(prev, None)
                place.cache.clear()
                prev = L
            txs = tx_of.get((g, L), [])
            alns = {t: paf.get((L, t), []) for t in txs}
            ev = I.gene_evidence(alns, models, th, sm, {t: tx_sha[(L, t)] for t in txs})
            seq_rows.append(dict(gene_id=g, release=L, target=T, roles=r["roles"], region=r["region"],
                                 gene_biotype=r["gene_biotype"], group=r["group"], lineage=r["lineage"],
                                 fold=r["fold"], n_transcripts=ev["n_transcripts"],
                                 n_aligned=ev["n_aligned"], aligned_bases=ev["aligned_bases"],
                                 identity_min=ev["identity"], places=ev["places"], **{"class": ev["cls"]},
                                 named=";".join(ev["named"]),
                                 hits=";".join(f"{k}:{v}" for k, v in list(ev["hits"].items())[:20]),
                                 multicopy=int(ev["multicopy"]), n_equal=ev["n_equal"],
                                 copy_genes=";".join(ev["copy_genes"][:50]),
                                 identical_genes=";".join(ev["identical"]), self_at_target=int(g in present),
                                 self_judgement=I.judge_pair(ev, g, th) if g in models.genes else ""))
            pl = place.of(g, L)
            place_rows.append(dict(gene_id=g, release=L, target=T, lineage=r["lineage"], fold=r["fold"],
                                   place_class=pl["cls"], place_named=";".join(pl.get("expect") or []),
                                   place_hits=";".join(f"{k}:{v}" for k, v in list((pl.get("hits") or {}).items())[:20]),
                                   mapped=json.dumps(pl.get("mapped")) if pl.get("mapped") else ""))
        del models, place, sm
    _write(os.path.join(results(org), "sequence.tsv.gz"), SEQUENCE_COLUMNS, seq_rows)
    _write(os.path.join(results(org), "place.tsv.gz"), PLACE_COLUMNS, place_rows)
    counts = collections.Counter((r["target"] == TARGET, r["class"]) for r in seq_rows)
    rec = dict(organism=org, scope=scope, thresholds_file=os.path.basename(I.threshold_file(STATE["thresholds"])),
               thresholds_sha256=sha, thresholds=th, rows=len(seq_rows),
               classes_at_target={k[1]: v for k, v in counts.items() if k[0]},
               time=time.strftime("%Y-%m-%dT%H:%M:%S"))
    al = os.path.join(products(org), "align.json")
    if os.path.exists(al):
        rec["align"] = json.load(open(al))
    with open(os.path.join(results(org), "product.json"), "w") as fo:
        json.dump(rec, fo, indent=1)
    print(json.dumps(rec["classes_at_target"]), flush=True)


def read_gz_tsv(path):
    with gzip.open(path, "rt") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            yield dict(zip(head, line.rstrip("\n").split("\t")))
