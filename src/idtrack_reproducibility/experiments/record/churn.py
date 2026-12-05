"""Experiment `record`, part (c): which genes of the target release have changed id or symbol since the first release
(docs/experiments/record.md, "Which genes churn").

Usage: python -m idtrack_reproducibility.experiments.record.churn --organism <o> [--target <release>]

For every primary gene of the target release: `id_changed` (Ensembl's dump records an event from another id into this
id), `renamed` (the id carried two or more names, not counting releases where it had none), `renamed_named` (two or
more names of the class `named`), the first release that lists the id. Strata: biotype group, how studied
(history.Studied), the committee's record where the truth store holds it (human: HGNC's complete set: a GenCC
gene-disease record, an OMIM id, the HGNC gene group), the display database at the target (a committee symbol or not).

Writes `experiments/record/<organism>/`: `churn_genes.tsv.gz` (one row per gene), `churn_strata.tsv` (shares with
Wilson intervals per stratum), `churn_groups.tsv` (human: HGNC gene groups of at least 10 genes, ranked).
"""
import argparse
import collections
import os

from idtrack_reproducibility.experiments.record import fates as FA
from idtrack_reproducibility.experiments.record import history as HI
from idtrack_reproducibility.harness import harness_lib as H

MIN_GROUP = 10


def hgnc_table(org):
    """{Ensembl gene id: HGNC row} of HGNC's complete set in the truth store (human only)."""
    p = os.path.join(H.truth_dir(org), "hgnc", "hgnc_complete_set.txt")
    if not os.path.exists(p):
        return {}
    return {r["ensembl_gene_id"]: r for r in H.read_tsv(p) if r.get("ensembl_gene_id")}


def run(h, studied, log=print):
    d = HI.out_dir("record", h.org)
    T = h.T
    _, ev, _ = H.core_tables(h.org, T)
    into = collections.defaultdict(set)
    for o, ov, n, nv, s, sc in ev:
        if o and n and o != n:
            into[n].add(o)
    names = collections.defaultdict(set)
    for r in h.rels:
        for x in h.primary[r]:
            n = h.name(x, r)
            if n:
                names[x].add(n)
    hg = hgnc_table(h.org)
    disp = h.display_db(T)
    genes = []
    for x in sorted(h.primary[T]):
        g = h.genes[T][x]
        pubs, rank, linked = studied.of(x, T, {x})
        ns = names.get(x, set())
        row = hg.get(x, {})
        genes.append(dict(organism=h.org, gene_id=x, name=h.name(x, T), biotype=g["gene_biotype"],
                          group=HI.biotype_group(g["gene_biotype"]),
                          first_release=min(h.tr.present[x]), id_changed=int(bool(into.get(x))),
                          predecessors=";".join(sorted(into.get(x, ()))), renamed=int(len(ns) > 1),
                          renamed_named=int(sum(HI.name_class(n) == "named" for n in ns) > 1),
                          names=";".join(sorted(ns)), display_db=disp.get(x, ""),
                          committee=int(disp.get(x, "") in HI.COMMITTEE_DBS), pubs=pubs, rank=rank or "",
                          gencc=int(bool(row.get("gencc"))), omim=int(bool(row.get("omim_id"))),
                          hgnc_group=row.get("gene_group", "")))
    cols = list(genes[0]) if genes else []
    H.write_tsv_gz(os.path.join(d, "churn_genes.tsv.gz"), cols, ([r[c] for c in cols] for r in genes))
    cnt = collections.Counter()
    for r in genes:
        strata = ["all", "group:" + r["group"]] + (["committee_symbol"] if r["committee"] else ["no_committee_symbol"])
        strata += ["studied:" + s for s in HI.studied_strata(r["pubs"], r["rank"] or None)[1:]]
        if hg:
            strata += (["gencc"] if r["gencc"] else []) + (["omim"] if r["omim"] else [])
        if r["group"] == "protein_coding":
            strata += ["protein_coding:" + s for s in strata if s != "group:protein_coding"]
        for s in strata:
            cnt[(s, "_n")] += 1
            for k in ("id_changed", "renamed", "renamed_named"):
                cnt[(s, k)] += r[k]
            cnt[(s, "either")] += int(r["id_changed"] or r["renamed_named"])
    rows = []
    for (s, k), n in sorted(cnt.items()):
        if k == "_n":
            continue
        tot = cnt[(s, "_n")]
        lo, hi = H.wilson(n, tot)
        rows.append(dict(organism=h.org, stratum=s, measure=k, n=n, total=tot, share=round(n / tot, 6),
                         lo=round(lo, 6), hi=round(hi, 6)))
    FA._write(os.path.join(d, "churn_strata.tsv"), rows, ["organism", "stratum", "measure", "n", "total", "share", "lo", "hi"])
    if hg:
        grp = collections.defaultdict(list)
        for r in genes:
            for gname in filter(None, r["hgnc_group"].split("|")):
                grp[gname].append(r)
        gr = []
        for gname, rs in grp.items():
            if len(rs) < MIN_GROUP:
                continue
            n = len(rs)
            gr.append(dict(organism=h.org, hgnc_group=gname, genes=n, id_changed=sum(r["id_changed"] for r in rs),
                           renamed_named=sum(r["renamed_named"] for r in rs),
                           share_id_changed=round(sum(r["id_changed"] for r in rs) / n, 4),
                           share_renamed_named=round(sum(r["renamed_named"] for r in rs) / n, 4)))
        gr.sort(key=lambda r: (-(r["share_id_changed"] + r["share_renamed_named"]), -r["genes"]))
        FA._write(os.path.join(d, "churn_groups.tsv"), gr, list(gr[0]) if gr else ["organism"])
    log(f"churn {h.org}: {len(genes)} genes at {T}")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--organism", required=True)
    ap.add_argument("--target", type=int, default=HI.TARGET)
    a = ap.parse_args(argv)
    h = HI.History(a.organism, a.target)
    run(h, HI.Studied(h))


if __name__ == "__main__":
    main()
