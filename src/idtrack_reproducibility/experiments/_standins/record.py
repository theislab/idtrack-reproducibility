"""The stand-in of the experiment `record` (_standins/__init__.py)."""
from idtrack_reproducibility.experiments import exercise as EX
from idtrack_reproducibility.experiments import _standins as SI


@SI.register("record")
def record(ctx):
    """IDTrack's answers of `record/answers.py`, every primary gene id of a source release at a target release in both
    modes, are the record's own walk (`record.fates.continuations`, as `record.agree` reads it): `recorded` the
    gene-level walk, `bridges` the gene-level walk or, where it ends, the transcript-level one; each restricted to the
    target's primary genes. The unit of an id is its lineage (`History.lineages`). `joins` reads the same files."""
    import collections
    import os

    from idtrack_reproducibility.experiments.record import answers as AN
    from idtrack_reproducibility.experiments.record import fates as FA
    from idtrack_reproducibility.experiments.record import history as HI
    from idtrack_reproducibility.harness import harness_lib as H
    for org in ctx.organisms:
        h = HI.History(org)
        by_source = collections.defaultdict(set)
        for R, T, mode in AN.grid(org):
            by_source[R].add((T, mode))
        for R in sorted(by_source):
            ids = sorted(H.gtf_genes(org, R, "primary"))
            targets = sorted({T for T, _ in by_source[R]})
            cc = FA.continuations(h, R, ids, targets)
            for T, mode in sorted(by_source[R]):
                rows = []
                for x in ids:
                    w1, w2 = cc[x][T]
                    w1 = w1 & h.primary[T] if x not in h.genes[T] else ({x} & h.primary[T])
                    best = w1 if mode == "recorded" else (w1 or (w2 & h.primary[T]))
                    if ctx.empty(h.lineages().find(x)):
                        best = set()
                    rows.append((x, "converted" if best else "lost", R, 0, ";".join(sorted(best)),
                                 int(len(best) > 1), ""))
                base = os.path.join("answers", EX.LABEL, org, f"R{R}_T{T}_{mode}")
                with SI.gzip_text(ctx.dst(base + ".tsv.gz")) as fh:
                    fh.write("\t".join(AN.COLS) + "\n")
                    fh.writelines("\t".join(map(str, r)) + "\n" for r in rows)
                SI.write_json(ctx.dst(base + ".json"), organism=org, source=R, target=T, mode=mode, ids=len(rows),
                      route="the record's walk")
