"""The stand-in of the experiment `record` (_standins/__init__.py)."""
from idtrack_reproducibility.experiments import exercise as EX
from idtrack_reproducibility.experiments import _standins as SI


def unit_of(h):
    """The unit of an id of the organism of `h` (a `record.history.History`): its lineage, `h.lineages().find`, as
    `record.agree` and `joins.pairs` read it."""
    return h.lineages().find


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
        unit = unit_of(h)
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
                    if ctx.empty(unit(x)):
                        best = set()
                    rows.append((x, "converted" if best else "lost", R, 0, ";".join(sorted(best)),
                                 int(len(best) > 1), ""))
                base = os.path.join("answers", EX.LABEL, org, f"R{R}_T{T}_{mode}")
                with SI.gzip_text(ctx.dst(base + ".tsv.gz")) as fh:
                    fh.write("\t".join(AN.COLS) + "\n")
                    fh.writelines("\t".join(map(str, r)) + "\n" for r in rows)
                SI.write_json(ctx.dst(base + ".json"), organism=org, source=R, target=T, mode=mode, ids=len(rows),
                      route="the record's walk")


EMPTY = dict(status="lost", read_at="", fallback="0", best="", tie="0", bridges="")
"""The fields of an emptied answer: no gene, the status the stand-in writes for an id it leaves empty, and no release
read (the step writes none where IDTrack reads the id at no release)."""


@SI.register_emptier("record")
def record_emptier(ctx):
    """IDTrack's answers (`answers/<label>/<organism>/R<R>_T<T>_<mode>.tsv.gz`, every pair of releases; read by `agree`
    and by `joins.pairs`), each id whose lineage (`unit_of`) lies outside the half the code publishes left empty
    (`EMPTY`: status `lost`, no gene, release read, fallback, tie or bridge), every other row as it is. The record
    beside each file (`.json`: the version, the graph, the seconds) holds no answer and stays."""
    import glob
    import gzip

    from idtrack_reproducibility.experiments import spine as S
    from idtrack_reproducibility.experiments.record import answers as AN
    from idtrack_reproducibility.experiments.record import history as HI
    from idtrack_reproducibility.experiments.record import steps as ST

    for org in ctx.organisms or ST.ORGANISMS:
        paths = sorted(glob.glob(ctx.path("answers", S.label(), org, "R*_T*_*.tsv.gz")))
        if not paths:
            continue
        unit = unit_of(HI.History(org))
        for path in paths:
            with gzip.open(path, "rt", newline="") as fh:
                lines = fh.read().split("\n")
            head = lines[0].split("\t")
            assert head == AN.COLS, head
            at = {c: head.index(c) for c in head}
            for i, line in enumerate(lines[1:], 1):
                f = line.split("\t")
                if line and ctx.empty(unit(f[at["query"]])):
                    for c, v in EMPTY.items():
                        f[at[c]] = v
                    lines[i] = "\t".join(f)
            with gzip.GzipFile(ctx.out(path), "wb", mtime=0) as fh:
                fh.write("\n".join(lines).encode())
