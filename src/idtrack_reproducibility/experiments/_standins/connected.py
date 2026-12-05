"""The stand-in of the experiment `connected` (_standins/__init__.py)."""
from idtrack_reproducibility.experiments import exercise as EX
from idtrack_reproducibility.experiments import _standins as SI

ANSWER_COLUMNS = ["identifier", "database", "mode", "status", "read_at", "best_genes", "all_genes", "best_bridges",
                  "entry_genes", "alternative_locus_genes", "tie", "notes", "error", "family", "package_version"]
"""The columns of `answers.py`'s files (its rows' keys in order, then `family` and `package_version`)."""
CENSUS_COLUMNS = ["organism", "family", "identifier", "first_release", "last_release", "n_releases", "last_databases",
                  "last_entities", "last_genes", "cluster", "at_last_family", "at_last_any", "at_last_other_assembly",
                  "databases_at_last"]
"""The columns of `census.py`'s file."""
PAIR_COLUMNS = ["side", "identifier", "status", "best_genes", "bridges", "package_version"]
"""The columns of `pairs.answers`' file."""


def _write(df, path):
    """A table as `common.write_tsv` writes it, its gzip stream without a time."""
    df.to_csv(path, sep="\t", index=False,
              compression={"method": "gzip", "mtime": 0} if path.endswith(".gz") else None)


def _answer(identifier, family, mode, genes, empty):
    genes = [] if empty else sorted(genes)
    return dict(identifier=identifier, database="", mode=mode,
                status="converted" if len(genes) == 1 else "tie" if genes else "unresolved", read_at="",
                best_genes=";".join(genes), all_genes=";".join(genes), best_bridges="", entry_genes="",
                alternative_locus_genes="", tie=len(genes) > 1, notes="", error="", family=family,
                package_version=EX.LABEL)


@SI.register("connected")
def connected(ctx):
    """IDTrack's files of the experiment, each from what the experiment reads without the package:

    - the census (`derived/census/<organism>.tsv.gz`, the graph's identifiers; `score` reads each unit's
      `last_genes`): the units of the sequence truth (`derived/truth/sequence_<organism>.tsv.gz`, which carries each
      unit's `last_release` and `cluster`), each attached at its last release to its cluster's gene alone (the first of
      the genes the census found);
    - the answers (`derived/answers/<label>/<organism>.tsv.gz`, both modes): the release-aware baseline of `score`
      (`score.release_walk`: the identifier's last genes walked through Ensembl's record to the target);
    - the controls' answers (`derived/answers/<label>/controls_<organism>.tsv.gz`, both modes): the target release's
      own table (`score.biomart_table`), the control's truth, for every identifier it pairs with a gene;
    - the pairs' answers (`derived/pairs/idtrack_<label>.tsv.gz`, one unit for human): Ensembl's tables of the target
      (the route `ensembl_table` of `pairs.route_pairs`) for each protein accession, each accession without its isoform
      suffix, and each RNA column's NCBI gene id.

    The unit is the identifier (`score`: the unit's `identifier`; `controls`: the table's identifier without version;
    `pairs_support`: the protein accession as written). An accession without its isoform suffix is the question of
    every accession that has it: its answer is empty only where all of them are sealed; an RNA column's gene id is no
    unit."""
    import collections
    import os

    import pandas as pd

    from idtrack_reproducibility.experiments.connected import common as C
    from idtrack_reproducibility.experiments.connected import pairs as PA
    from idtrack_reproducibility.experiments.connected import score as SC

    for org in ctx.organisms:
        units = C.read_tsv(ctx.path("derived", "truth", f"sequence_{org}.tsv.gz"))
        units = units[["family", "identifier", "last_release", "cluster"]].sort_values(["family", "identifier"])
        census = units.assign(organism=org, first_release="", n_releases="", last_databases="", last_entities="",
                              last_genes=units.cluster, at_last_family=False, at_last_any=False,
                              at_last_other_assembly=False, databases_at_last="")
        _write(census[CENSUS_COLUMNS], ctx.dst("derived", "census", f"{org}.tsv.gz"))
        walked = SC.release_walk(census, org)
        rows = []
        for fam, ident, genes in zip(census.family, census.identifier, walked):
            for mode in ("inferred", "recorded"):
                rows.append(_answer(ident, fam, mode, C.split_set(genes), ctx.empty(ident)))
        _write(pd.DataFrame(rows, columns=ANSWER_COLUMNS), ctx.dst("derived", "answers", EX.LABEL, f"{org}.tsv.gz"))
        rows = []
        for fam in sorted(C.FAMILIES):
            table = SC.biomart_table(org, fam)
            for ident in sorted(table):
                for mode in ("inferred", "recorded"):
                    rows.append(_answer(ident, fam, mode, table[ident], ctx.empty(ident)))
        _write(pd.DataFrame(rows, columns=ANSWER_COLUMNS),
               ctx.dst("derived", "answers", EX.LABEL, f"controls_{org}.tsv.gz"))

    if os.path.lexists(ctx.path("derived", "pairs", f"idtrack_{EX.LABEL}.tsv.gz")):
        return  # one unit for human, written by an earlier run of the stand-in for other organisms
    meta, _ = PA.load_protein()
    _, rcols = PA.load_rna()
    sp, tr = SC.biomart_table(PA.ORG, "uniprot_reviewed"), SC.biomart_table(PA.ORG, "uniprot_unreviewed")
    ent = SC.biomart_table(PA.ORG, "ncbi_gene")
    accessions = sorted(set(meta.Uniprot_Acc))
    of_base = collections.defaultdict(list)
    for a in accessions:
        of_base[a.split("-")[0]].append(a)
    rows = []
    for side, ids in (("protein", accessions), ("protein_base", sorted(of_base)),
                      ("rna", sorted(set(g for g in rcols.geneid if g)))):
        for q in ids:
            genes = ent.get(q, set()) if side == "rna" else sp.get(q, set()) | tr.get(q, set())
            empty = (ctx.empty(q) if side == "protein" else
                     all(ctx.empty(a) for a in of_base[q]) if side == "protein_base" else False)
            genes = [] if empty else sorted(genes)
            rows.append(dict(side=side, identifier=q, status="converted" if len(genes) == 1 else
                             "tie" if genes else "unresolved", best_genes=";".join(genes),
                             bridges=0 if genes else "", package_version=EX.LABEL))
    _write(pd.DataFrame(rows, columns=PAIR_COLUMNS), ctx.dst("derived", "pairs", f"idtrack_{EX.LABEL}.tsv.gz"))
