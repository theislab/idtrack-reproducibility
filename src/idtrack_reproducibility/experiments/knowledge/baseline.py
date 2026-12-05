"""The release-aware baseline: each symbol read with Ensembl's gene table of the release at its entry's date, and
Ensembl's recorded history walked to the target release (no graph, no IDTrack).

Usage: python -m idtrack_reproducibility.experiments.knowledge.baseline

For every distinct (symbol, release at date) of the entries table: the genes of the primary assembly whose GTF
`gene_name` is the symbol at that release (exactly as written; else without letter case), each walked to the target by
the benchmark's strict walk of Ensembl's mapping sessions with living ids (`TruthA.walk_fwd(..., strict=True,
living=True)`, the walk of family D3). The answer is the set of Ensembl gene ids at the target reached (several genes:
a tie).

Writes `updaters/release_aware.tsv.gz`: route (`release_aware`), symbol, from_release, status (`one`, `several`,
`none`: the symbol names genes at the release but the history ends; `not_a_name`: no gene carries it there), best,
match (`exact`, `case`, `none`).
"""
import collections
import gzip
import os

from idtrack_reproducibility.experiments.knowledge import answers as A
from idtrack_reproducibility.experiments.knowledge import paths as P
from idtrack_reproducibility.harness import harness_lib as H
from idtrack_reproducibility.target import TARGET

ORG = "homo_sapiens"


def main():
    from idtrack_reproducibility.families.astar.truth import TruthA

    qs = A.questions()
    rels = sorted({r for _, r in qs})
    names = {}
    for r in sorted(set(rels) | {TARGET}):
        ex, lo = collections.defaultdict(set), collections.defaultdict(set)
        for gid, row in (H.gtf_genes(ORG, r, "primary") or {}).items():
            if row["gene_name"]:
                ex[row["gene_name"]].add(gid)
                lo[row["gene_name"].lower()].add(gid)
        names[r] = (ex, lo)
    tr = TruthA(ORG, TARGET)
    walks = {}
    os.makedirs(P.updaters(), exist_ok=True)
    out = P.updaters("release_aware.tsv.gz")
    with gzip.open(out + ".part", "wt") as fh:
        fh.write("route\tsymbol\tfrom_release\tstatus\tbest\tmatch\n")
        for s, r in qs:
            ex, lo = names[r]
            genes, match = (ex.get(s), "exact") if ex.get(s) else (lo.get(s.lower()), "case") if lo.get(s.lower()) else (set(), "none")
            if not genes:
                fh.write(f"release_aware\t{s}\t{r}\tnot_a_name\t\tnone\n")
                continue
            got = set()
            for g in genes:
                if (g, r) not in walks:
                    walks[(g, r)] = tr.walk_fwd(g, r, TARGET, True, living=True) if r < TARGET else {g}
                got |= {x.split(".")[0] for x in walks[(g, r)]}
            st = "one" if len(got) == 1 else "several" if got else "none"
            fh.write(f"release_aware\t{s}\t{r}\t{st}\t{'|'.join(sorted(got))}\t{match}\n")
    os.replace(out + ".part", out)
    print(len(qs), "questions")


if __name__ == "__main__":
    main()
