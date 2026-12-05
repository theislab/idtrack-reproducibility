"""The stand-in of the experiment `expression_twice` (_standins/__init__.py)."""
from idtrack_reproducibility.experiments import exercise as EX
from idtrack_reproducibility.experiments import _standins as SI


@SI.register("expression_twice")
def expression_twice(ctx):
    """IDTrack's two routes of `expression_twice/routes.py` (`idtrack_strict`, recorded links only, and `idtrack`)
    are two routes of the experiment's own in the same schema: the release-aware walk of Ensembl's record
    (`routes/walk.tsv`) and the recipe of the tables (`routes/recipe.tsv`). The unit of a row is its gene id in the
    earlier table (`prepared/genes_v8.tsv`, without `_PAR_Y`, as `score.fold` reads it)."""
    import csv

    with open(ctx.path("prepared", "genes_v8.tsv"), newline="") as fh:
        unit = {r["row"]: r["id"].replace("_PAR_Y", "") for r in csv.DictReader(fh, delimiter="\t")}
    for route, own in (("idtrack_strict", "walk"), ("idtrack", "recipe")):
        with open(ctx.path("routes", f"{own}.tsv")) as fh:
            lines = fh.read().splitlines()
        head = lines[0].split("\t")
        assert head == ["old_row", "rows", "ids", "outside"], head
        out = [lines[0]]
        for line in lines[1:]:
            f = line.split("\t")
            out.append("\t".join([f[0], "", "", ""]) if ctx.empty(unit[f[0]]) else line)
        with open(ctx.dst("routes", f"idtrack-{EX.LABEL}", f"{route}.tsv"), "w") as fh:
            fh.write("\n".join(out) + "\n")
