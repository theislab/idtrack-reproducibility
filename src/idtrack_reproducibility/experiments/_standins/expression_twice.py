"""The stand-in of the experiment `expression_twice` (_standins/__init__.py)."""
from idtrack_reproducibility.experiments import exercise as EX
from idtrack_reproducibility.experiments import _standins as SI

ROUTES = ("idtrack_strict", "idtrack")
"""IDTrack's two routes of `expression_twice/routes.py`: recorded links only, and inferred links allowed."""


def row_units(path):
    """{row of the earlier table: its unit}: the gene id of the row (`prepared/genes_v8.tsv`) without `_PAR_Y`
    (`score.unit`, as `score.fold` reads it); `path` gives a path in the experiment's folder."""
    import csv

    from idtrack_reproducibility.experiments.expression_twice import score as SC

    with open(path("prepared", "genes_v8.tsv"), newline="") as fh:
        return {r["row"]: SC.unit(r["id"]) for r in csv.DictReader(fh, delimiter="\t")}


def _emptied(line, unit, empty):
    """A line of a route's file (`old_row`, `rows`, `ids`, `outside`) with its answer empty where its row's unit is:
    the row asked, no row, id or id outside the later table named."""
    f = line.split("\t")
    return "\t".join([f[0], "", "", ""]) if empty(unit[f[0]]) else line


@SI.register("expression_twice")
def expression_twice(ctx):
    """IDTrack's two routes of `expression_twice/routes.py` (`idtrack_strict`, recorded links only, and `idtrack`)
    are two routes of the experiment's own in the same schema: the release-aware walk of Ensembl's record
    (`routes/walk.tsv`) and the recipe of the tables (`routes/recipe.tsv`). The unit of a row is its gene id in the
    earlier table (`row_units`)."""
    unit = row_units(ctx.path)
    for route, own in zip(ROUTES, ("walk", "recipe")):
        with open(ctx.path("routes", f"{own}.tsv")) as fh:
            lines = fh.read().splitlines()
        head = lines[0].split("\t")
        assert head == ["old_row", "rows", "ids", "outside"], head
        out = [lines[0]] + [_emptied(line, unit, ctx.empty) for line in lines[1:]]
        with open(ctx.dst("routes", f"idtrack-{EX.LABEL}", f"{route}.tsv"), "w") as fh:
            fh.write("\n".join(out) + "\n")


@SI.register_emptier("expression_twice")
def expression_twice_emptier(ctx):
    """IDTrack's two routes (`routes/idtrack-<label>/<route>.tsv`, `ROUTES`; read by `score`), each row of the earlier
    table whose gene id (`row_units`) lies outside the half the code publishes left empty as the stand-in leaves it
    (the row asked, no row, id or id outside the later table named), every other row as it is. The step's other files
    (`<route>_raw.tsv` beside them, IDTrack's own answers under `idtrack_queries/`) are read by no summary and stay."""
    import os

    from idtrack_reproducibility.experiments import spine as S

    unit = row_units(ctx.path)
    for route in ROUTES:
        path = ctx.path("routes", f"idtrack-{S.label()}", f"{route}.tsv")
        if not os.path.exists(path):
            continue
        with open(path, newline="") as fh:
            lines = fh.read().split("\n")
        assert lines[0].split("\t") == ["old_row", "rows", "ids", "outside"], lines[0]
        out = lines[:1] + [_emptied(line, unit, ctx.empty) if line else line for line in lines[1:]]
        with open(ctx.out(path), "w", newline="") as fh:
            fh.write("\n".join(out))
