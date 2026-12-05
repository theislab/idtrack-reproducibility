"""The stand-in of the experiment `rebuild` (_standins/__init__.py)."""
from idtrack_reproducibility.experiments import exercise as EX
from idtrack_reproducibility.experiments import _standins as SI


def answer(question, release, to, bridges, genes):
    """One line of `rebuild/answers.py`'s file: an answer of the genes `genes` (empty: none), in its keys and order."""
    best = sorted(genes)
    return dict(session=question[0], gene_id=question[1], release=release, to_release=to, bridges_allowed=bridges,
                status="converted" if len(best) == 1 else "tie" if best else "unresolved", notes=[],
                tie=len(best) > 1, read_at=release, fallback=False, best=best,
                candidates=[dict(gene=g, best=True, history_steps=None, bridges=None) for g in best],
                bridges_taken=[], seconds=0.0)


def questions(ctx, org):
    """The step tables' questions of an organism (`products/<organism>/steps/*.questions.parquet`), as `score.load`
    reads them for `compare` and `judge`."""
    import glob

    import pandas as pd

    parts = [pd.read_parquet(p) for p in sorted(glob.glob(ctx.path("products", org, "steps", "*.questions.parquet")))]
    return pd.concat([p for p in parts if len(p)], ignore_index=True)


def units(q):
    """{(session, retired id): unit} of the questions `q`: the lineage the step tables carry (`unit`), by which
    `compare` and `judge` half every row of an id."""
    return {(int(s), x): u for s, x, u in zip(q["session"], q["gene_id"], q["unit"])}


@SI.register("rebuild")
def rebuild(ctx):
    """IDTrack's answers of `rebuild/answers.py`, every retired id without a gene-level successor asked from its step's
    old release to the step's new release and to the target, are two routes of the experiment's own read from the
    step tables: with inferred links (`bridges_allowed`), the genes of the rules' cascade (`cascade`, the rule each
    question names); with Ensembl's history alone, the record's second tier (`tier2`). At the target each is carried
    by the record as `compare` carries the rules' genes (the harness's corrected walk: strict, living, returned ids).
    The unit of a question is its lineage, the step tables' `unit` (`step.py`, read by `compare` and `judge`)."""
    import collections
    import csv
    import glob
    import gzip
    import io
    import json

    import pandas as pd

    from idtrack_reproducibility.experiments.rebuild import record as RC
    from idtrack_reproducibility.experiments.rebuild import score as SC
    from idtrack_reproducibility.harness import make_queries as M

    for org in ctx.organisms:
        q = questions(ctx, org)
        cascade = q["cascade"] if "cascade" in q else [""] * len(q)  # a step whose rules linked nothing has none
        unit = units(q)
        info = {(int(s), x): (unit[(int(s), x)], SC.split_ids(t2), c if isinstance(c, str) else "")
                for s, x, t2, c in zip(q["session"], q["gene_id"], q["tier2"], cascade)}
        by = collections.defaultdict(set)
        for p in sorted(glob.glob(ctx.path("products", org, "steps", "*.links.parquet"))):
            links = pd.read_parquet(p)
            if not len(links):
                continue
            for rule, s, x, y in zip(links["rule"], links["session"], links["gene_id"], links["linked"]):
                by[(rule, int(s), x)].add(y)
        with open(ctx.path("products", org, "answer_queries.tsv"), newline="") as fh:
            asked = list(csv.DictReader(fh, delimiter="\t"))
        truth = M.Truth(org, RC.SNAPSHOT)
        cache = {}

        def carried(genes, a0):
            for y in genes:
                if (y, a0) not in cache:
                    cache[(y, a0)] = truth.walk_fwd(y, a0, RC.SNAPSHOT, strict=True, living=True, resurrect=True)
            return set().union(*(cache[(y, a0)] for y in genes)) if genes else set()

        n = 0
        path = ctx.dst("products", org, f"answers_{EX.LABEL}.jsonl.gz")
        with io.TextIOWrapper(gzip.GzipFile(path, "wb", mtime=0)) as fo:
            for r in asked:
                s, x, a0, release = int(r["session"]), r["gene_id"], int(r["new_release"]), int(r["old_release"])
                unit, tier2, cascade = info[(s, x)]
                routes = {True: by.get((cascade, s, x), set()) if cascade else set(), False: tier2}
                for to in sorted({a0, RC.SNAPSHOT}):
                    for bridges in (True, False):
                        genes = routes[bridges] if to == a0 else carried(routes[bridges], a0)
                        if ctx.empty(unit):
                            genes = set()
                        fo.write(json.dumps(answer((s, x), release, to, bridges, genes)) + "\n")
                        n += 1
        SI.write_json(ctx.dst("products", org, f"answers_{EX.LABEL}.json"), organism=org, ids=len(asked), calls=n,
                      route="the rules' cascade (inferred links) and the record's second tier (history alone)")


@SI.register_emptier("rebuild")
def empty(ctx):
    """The answers of `rebuild/answers.py` that `compare` and `judge` read,
    `products/<organism>/answers_<label>.jsonl.gz` (the record beside them, `answers_<label>.json`, holds no answer
    and is left as it is): every line of a retired id whose lineage, the step tables' `unit` (`units`), lies outside
    the published half is the answer of no gene (`answer` of nothing: status `unresolved`, no best gene, no
    candidate, no bridge taken); every other line is copied as it is."""
    import gzip
    import json
    import os

    from idtrack_reproducibility.experiments import spine as S
    from idtrack_reproducibility.experiments.rebuild import steps as ST

    for org in ctx.organisms or ST.ORGANISMS:
        path = ctx.path("products", org, f"answers_{S.label()}.jsonl.gz")
        if not os.path.exists(path):
            continue
        unit = units(questions(ctx, org))
        with gzip.open(path, "rt", newline="") as fh, SI.gzip_text(ctx.out(path)) as fo:
            for line in fh:
                r = json.loads(line) if line.strip() else None
                u = unit.get((int(r["session"]), r["gene_id"])) if r else None
                if r and u and ctx.empty(u):
                    line = json.dumps(answer((r["session"], r["gene_id"]), r["release"], r["to_release"],
                                             r["bridges_allowed"], ())) + "\n"
                fo.write(line)
