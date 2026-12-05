"""Rebuild the steps of one organism: for every mapping session, the questions (the gene ids the step retires), the
record's three tiers for each, every rule's links, the recorded gene events with their classes, and the control.

Writes, per session, `products/<organism>/steps/<session>.{questions,links,events,control}.parquet` (a step already
written is skipped, so a job that stops is resumed by running it again; `--force` makes every step, and the gene models
and the events table they are read from, again), and `products/<organism>/steps.tsv` (one
row per step: its releases, assemblies, counts, and why it was not rebuilt where it was not).

- *questions*: one row per retired id: session, the two releases, whether the assembly changes, the id, its version,
  biotype, sequence, region (`primary`, `patch`: the truth's GTF tables), kind of sequence (`chromosome`, `scaffold`,
  `mito`, `patch_or_haplotype`), unit and fold, its exonic bases, the record's tier 1 and tier 2 successors (`;`),
  whether the session records an event to nothing, whether the gene was mapped across the assembly (and why not).
- *links*: one row per (rule, retired id, linked gene): the rule, the session, the ids, the shares (`share of the old
  / share of the new` for the overlap rules, the transcripts matched for `e`), whether the linked gene is born at the
  step, its biotype.
- *events*: one row per gene event of the session between two ids: the ids, Ensembl's score, whether each id is in
  the GTF on its side, whether the old id is retired and the new one born, the event's class (`one_to_one`,
  `split`, `merge`, `split_and_merge`, `into_present`, `from_living`), both biotypes, unit and fold.
- *control*: for a seeded sample of genes present on both sides (`CONTROL` per step), the rules applied as if the id
  were unknown: whether each rule links the gene to itself, and to how many other genes.

    python -m idtrack_reproducibility.experiments.rebuild.step --organism homo_sapiens --first 75 --last <target>
"""
import argparse
import collections
import os
import random
import resource
import time
import tomllib

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.rebuild import lift as LF
from idtrack_reproducibility.experiments.rebuild import models as MD
from idtrack_reproducibility.experiments.rebuild import record as RC
from idtrack_reproducibility.experiments.rebuild import rules as RU
from idtrack_reproducibility.experiments.rebuild import store as S
from idtrack_reproducibility.harness import assembly_map as AM
from idtrack_reproducibility.harness import harness_lib as H

HERE = os.path.dirname(os.path.abspath(__file__))
CONTROL = 3000
SEED = 20261130
CHROMOSOMES = {str(i) for i in range(1, 40)} | {"X", "Y", "W", "Z"}
MITO = {"MT", "chrM", "M"}


def thresholds():
    with open(os.path.join(HERE, "thresholds.toml"), "rb") as fh:
        t = tomllib.load(fh)
    flat = dict(one_to_one=t["exon_overlap"]["one_to_one"], containment=t["exon_overlap"]["containment"],
                exon=t["ensembl_published"]["exon"], transcript=t["ensembl_published"]["transcript"],
                min_aligned=t["assembly"]["min_aligned"])
    return flat, [x for x in t["exon_overlap"]["sweep"]]


def products(organism):
    d = os.path.join(S.root(), "products", organism)
    os.makedirs(os.path.join(d, "steps"), exist_ok=True)
    return d


def seq_kind(seqname, region):
    if region == "patch":
        return "patch_or_haplotype"
    if seqname in MITO:
        return "mito"
    if seqname in CHROMOSOMES:
        return "chromosome"
    return "scaffold"


def genes_of(organism, release):
    """{gene id: Gene} of a release from its stored GTF, or None."""
    g, t = MD.load(organism, release)
    if g is None:
        return None
    out = {}
    for r in g.itertuples(index=False):
        out[r.gene_id] = RU.Gene(r.gene_id, r.seqname, r.strand, int(r.start), int(r.end), r.gene_biotype)
    for r in t.itertuples(index=False):
        if r.gene_id in out and r.exons:
            out[r.gene_id].transcripts[r.transcript_id] = tuple(tuple(map(int, x.split("-"))) for x in r.exons.split(","))
    return out


def tx_tables(organism, release):
    """({gene: [(transcript, translation)]}, {transcript or translation: gene}) from the truth's GTF tables."""
    by_gene, gene_of = collections.defaultdict(list), {}
    for r in H.gtf_tx(organism, release) or []:
        by_gene[r["gene_id"]].append((r["transcript_id"], r.get("protein_id") or ""))
        gene_of[r["transcript_id"]] = r["gene_id"]
        if r.get("protein_id"):
            gene_of[r["protein_id"]] = r["gene_id"]
    return by_gene, gene_of


def classify(x, y, succ, pred, old_ids, new_ids):
    if x in new_ids:
        return "from_living"
    if y in old_ids:
        return "into_present"
    split, merge = len(succ.get(x, ())) > 1, len(pred.get(y, ())) > 1
    return "split_and_merge" if split and merge else "split" if split else "merge" if merge else "one_to_one"


def run_step(rec, s, thr, sweep, cache, out_prefix):
    import pandas as pd

    org = rec.organism
    b0, a0 = rec.sides(s)
    asm0, asm1 = rec.assemblies(s)
    info = dict(session=s, old_release=b0, new_release=a0, old_assembly=asm0, new_assembly=asm1,
                assembly_change=asm0 != asm1, labelled=f"{rec.sessions[s]['old_release']}->{rec.sessions[s]['new_release']}")
    for r in (b0, a0):
        if r not in cache:
            cache[r] = genes_of(org, r)
    old, new = cache[b0], cache[a0]
    if old is None or new is None:
        return dict(info, status="no GTF stored for a side")
    truth_old, truth_new = H.gtf_genes(org, b0), H.gtf_genes(org, a0)
    old_ids, new_ids = set(old), set(new)
    info.update(genes_old=len(old_ids), genes_new=len(new_ids),
                truth_differs=len(old_ids ^ set(truth_old)) + len(new_ids ^ set(truth_new)))
    retired = sorted(old_ids - new_ids)
    born = new_ids - old_ids
    t1 = rec.successors(rec.gene, s)
    pred = collections.defaultdict(set)
    for x, ys in t1.items():
        for y in ys:
            if x != y:
                pred[y].add(x)
    succ = {x: {y for y in ys if y != x} for x, ys in t1.items()}
    to_nothing = rec.retired_by_events(s)
    txo, _ = tx_tables(org, b0)
    _, gene_of_new = tx_tables(org, a0)
    t2 = RC.tier2(retired, txo, None, rec.successors(rec.tx, s), rec.successors(rec.tl, s), gene_of_new)
    scores = rec.scores(s)
    # the old release on the new release's coordinates
    mapped_why = {}
    if info["assembly_change"]:
        path = AM.Mapper(org).path(asm0, asm1)
        if path is None or len(path) != 2:
            mapped_old = None
            info["chain"] = "none"
        else:
            chain = AM.Mapper(org).chain(asm0, asm1)
            info["chain"] = f"{asm0}_to_{asm1}"
            mapped_old = {}
            for g, x in old.items():
                m, why = LF.map_gene(chain, x, thr["min_aligned"])
                if m is None:
                    mapped_why[g] = why
                else:
                    mapped_old[g] = m
        old_index = RU.Index(mapped_old) if mapped_old is not None else None
    else:
        old_index = RU.Index(old)
    new_index = RU.Index(new)
    q_rows, l_rows = [], []
    for x in retired:
        tr = truth_old.get(x, {})
        unit = rec.unit_of(x)
        row = dict(session=s, old_release=b0, new_release=a0, assembly_change=info["assembly_change"], gene_id=x,
                   version=tr.get("gene_version", ""), biotype=old[x].biotype, seqname=old[x].seqname,
                   region=tr.get("region", ""), seq_kind=seq_kind(old[x].seqname, tr.get("region", "")), unit=unit,
                   fold=FO.fold(unit), exonic_bases=RU.bases(old[x].footprint()),
                   tier1=";".join(sorted(succ.get(x, ()))), tier2=";".join(sorted(t2.get(x, ()))),
                   event_to_nothing=x in to_nothing, mapped="" if not info["assembly_change"] else
                   ("no chain" if old_index is None else ("yes" if x in old_index.genes else mapped_why.get(x, "?"))))
        q_rows.append(row)
        if old_index is None or x not in old_index.genes:
            continue
        links, _ = RU.propose(x, old_index, new_index, thr, same_assembly=not info["assembly_change"], born=born,
                              sweep=sweep)
        first, _ = RU.cascade(links)
        row["cascade"] = first
        for rule, ys in links.items():
            for y, detail in ys.items():
                l_rows.append(dict(rule=rule, session=s, gene_id=x, linked=y, detail=detail, linked_born=y in born,
                                   linked_biotype=new[y].biotype, linked_seqname=new[y].seqname,
                                   linked_region=truth_new.get(y, {}).get("region", "")))
    e_rows = []
    for x, ys in succ.items():
        for y in ys:
            unit = rec.unit_of(x)
            e_rows.append(dict(session=s, old_id=x, new_id=y, score=scores.get((x, y)), old_in_gtf=x in old_ids,
                               new_in_gtf=y in new_ids, old_retired=x in old_ids and x not in new_ids,
                               new_born=y in new_ids and y not in old_ids,
                               kind=classify(x, y, succ, pred, old_ids, new_ids),
                               old_biotype=old[x].biotype if x in old else "", new_biotype=new[y].biotype if y in new else "",
                               old_region=truth_old.get(x, {}).get("region", ""), unit=unit, fold=FO.fold(unit)))
    # the control: genes on both sides, the rules applied as if the id were unknown
    c_rows = []
    if old_index is not None:
        living = sorted((old_ids & new_ids) & set(old_index.genes))
        random.Random(f"{SEED}:{org}:{s}").shuffle(living)
        for x in living[:CONTROL]:
            links, _ = RU.propose(x, old_index, new_index, thr, same_assembly=not info["assembly_change"], born=born,
                                  exclude_self=False)
            unit = rec.unit_of(x)
            same_model = old[x].chains() == new[x].chains()
            for rule in RU.RULES:
                ys = links.get(rule, {})
                c_rows.append(dict(session=s, gene_id=x, rule=rule, self_linked=x in ys, others=len(set(ys) - {x}),
                                   same_model=same_model, biotype=old[x].biotype, unit=unit, fold=FO.fold(unit)))
    for name, rows in (("questions", q_rows), ("links", l_rows), ("events", e_rows), ("control", c_rows)):
        df = pd.DataFrame(rows)
        df.to_parquet(f"{out_prefix}.{name}.parquet.tmp", index=False)
    for name in ("questions", "links", "events", "control"):
        os.replace(f"{out_prefix}.{name}.parquet.tmp", f"{out_prefix}.{name}.parquet")
    info.update(status="rebuilt", retired=len(retired), born=len(born), events=len(e_rows),
                tier1=sum(1 for r in q_rows if r["tier1"]), tier2_only=sum(1 for r in q_rows if r["tier2"] and not r["tier1"]),
                links=len(l_rows))
    return info


def run(organism, first, last, sessions=None, force=False):
    import pandas as pd

    thr, sweep = thresholds()
    rec = RC.Record(organism, force)
    d = products(organism)
    cache = {}
    rows = []
    built = set()
    for s in rec.steps:
        b0, a0 = rec.sides(s)
        if b0 < first or a0 > last or a0 > RC.SNAPSHOT or (sessions and s not in sessions):
            continue
        prefix = os.path.join(d, "steps", str(s))
        t0 = time.time()
        if force:
            for r in (b0, a0):
                if r not in built:  # the release's gene models made again once, before a step reads them
                    MD.build(organism, r, force=True)
                    built.add(r)
        elif os.path.exists(prefix + ".control.parquet") and os.path.exists(prefix + ".info.tsv"):
            rows.append(pd.read_csv(prefix + ".info.tsv", sep="\t").iloc[0].to_dict())
            continue
        info = run_step(rec, s, thr, sweep, cache, prefix)
        info["seconds"] = round(time.time() - t0, 1)
        info["max_rss_gb"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6, 2)
        pd.DataFrame([info]).to_csv(prefix + ".info.tsv", sep="\t", index=False)
        rows.append(info)
        print(info, flush=True)
        for r in [r for r in cache if r < b0]:
            del cache[r]
    pd.DataFrame(rows).to_csv(os.path.join(d, "steps.tsv"), sep="\t", index=False)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--organism", required=True)
    ap.add_argument("--first", type=int, required=True, help="the first old release of a step")
    ap.add_argument("--last", type=int, default=RC.SNAPSHOT, help="the last new release of a step")
    ap.add_argument("--sessions", default="", help="only these sessions (comma-separated ids)")
    ap.add_argument("--force", action="store_true", help="make every step again, with its gene models and events")
    a = ap.parse_args(argv)
    run(a.organism, a.first, a.last, {int(x) for x in a.sessions.split(",") if x} or None, a.force)


if __name__ == "__main__":
    main()
