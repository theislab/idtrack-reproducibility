"""The coordinates rule across a gap: every retired id is looked for among the genes that appear later on the same
assembly.

For an id retired at the step from release o to n (within an assembly), the first release r > n of the same assembly
at which a gene absent at o has the same sequence, start, end and strand is taken, with every such gene there (the
truth's GTF gene tables). The rule covers a gene that Ensembl removed and brought back under a new id some releases
later; nothing of the record or of a name is read. Each row says what the step itself gave the id (`at_step`:
`tier1`, `tier2`, `rule` (a rule of the cascade, no record), `none`). Writes `products/<organism>/scores/gap.tsv`
(one row per retired id: the gene(s), the release they appear at, the distance in releases).

    python -m idtrack_reproducibility.experiments.rebuild.gap --organism homo_sapiens
"""
import argparse
import collections
import os

from idtrack_reproducibility.experiments.rebuild import record as RC
from idtrack_reproducibility.experiments.rebuild import score as SC
from idtrack_reproducibility.experiments.rebuild import step as ST
from idtrack_reproducibility.harness import harness_lib as H


def run(organism):
    import pandas as pd

    T = SC.load(organism)
    q, links = T["questions"], T["links"]
    linked = set(zip(links["session"], links["gene_id"]))
    q = q[~q["assembly_change"].astype(bool)].copy()
    q["at_step"] = ["tier1" if isinstance(a, str) and a else "tier2" if isinstance(b, str) and b else
                    "rule" if (s, x) in linked else "none" for s, x, a, b in zip(q["session"], q["gene_id"], q["tier1"], q["tier2"])]
    asm = H.gtf_assemblies(organism)
    rels = [r for r in H.gtf_releases(organism) if r <= RC.SNAPSHOT]
    first = {}
    places = {}
    for r in rels:
        g = H.gtf_genes(organism, r)
        places[r] = collections.defaultdict(set)
        for gid, row in g.items():
            first.setdefault(gid, r)
            places[r][(row["seqname"], int(row["start"]), int(row["end"]), row["strand"])].add(gid)
    rows = []
    for x in q.itertuples(index=False):
        o, n = int(x.old_release), int(x.new_release)
        rows.append(dict(session=x.session, gene_id=x.gene_id, old_release=o, new_release=n, fold=x.fold,
                         seq_kind=x.seq_kind, biotype=x.biotype, at_step=x.at_step, _o=o))
    out = []
    old_tables = {}
    for row in rows:
        o = row["_o"]
        if o not in old_tables:
            old_tables[o] = H.gtf_genes(organism, o)
        g = old_tables[o][row["gene_id"]]
        key = (g["seqname"], int(g["start"]), int(g["end"]), g["strand"])
        hit, at = set(), None
        for r in rels:
            if r <= row["new_release"] or asm.get(r) != asm.get(o):
                continue
            ys = {y for y in places[r].get(key, ()) if first[y] > o and y != row["gene_id"]}
            if ys:
                hit, at = ys, r
                break
        row.pop("_o")
        out.append(dict(row, gap_genes=";".join(sorted(hit)), appears_at=at,
                        distance=(at - row["new_release"]) if at else None))
    df = pd.DataFrame(out)
    d = os.path.join(ST.products(organism), "scores")
    os.makedirs(d, exist_ok=True)
    df.to_csv(os.path.join(d, "gap.tsv"), sep="\t", index=False)
    df["gap"] = df["gap_genes"] != ""
    print(df.groupby(["fold", "seq_kind", "at_step"])["gap"].agg(["size", "sum"]).to_string())


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--organism", required=True)
    a = ap.parse_args(argv)
    run(a.organism)


if __name__ == "__main__":
    main()
