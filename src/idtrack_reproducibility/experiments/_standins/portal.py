"""The stand-in of the experiment `portal` (_standins/__init__.py)."""
from idtrack_reproducibility.experiments import exercise as EX
from idtrack_reproducibility.experiments import _standins as SI


@SI.register("portal")
def portal(ctx):
    """IDTrack's answers of `portal/answers.py`, every removed id of `derived/lists.tsv` from its migration's old pin
    to its new pin in both modes, are two routes of the experiment's own read from its truth table
    (`derived/truth_<organism>.tsv`): `recorded` the record's gene-level successors (the policy `sum_recorded`),
    `inferred` those or, where the gene-level record has none, the transcript- and translation-level successors (the
    policy `sum_recorded_tiers`). Several genes are a tie. The unit of an id is its lineage (`lineage_unit` of the
    truth table, as `score.halves` reads it). The answer step is one unit over both organisms: an organism whose truth
    table is not in the data root is not scored (`score.table` skips it) and gets no file; each file is written
    once."""
    import os

    from idtrack_reproducibility.experiments.portal import answers as AN
    from idtrack_reproducibility.experiments.portal import lists as L
    from idtrack_reproducibility.experiments.portal import steps as ST

    gene_level = ("merged_into_present", "replaced")
    tx_level = ("tx_merged_into_present", "tx_replaced")
    lists = L.read_tsv(ctx.path("derived", "lists.tsv"))
    for org in ST.ORGANISMS:
        if not os.path.exists(ctx.path("derived", f"truth_{org}.tsv")) \
                or os.path.lexists(ctx.path("derived", f"answers_{EX.LABEL}_{org}.tsv")):
            continue  # not scored, or written by an earlier run of the stand-in
        truth = {(t["migration"], t["feature_id"]): t for t in L.read_tsv(ctx.path("derived", f"truth_{org}.tsv"))}
        out = []
        for r in (x for x in lists if x["organism"] == org):
            m = L.MIGRATIONS[r["migration"]]
            t = truth[(r["migration"], r["feature_id"])]
            recorded = t["record_successors"] if t["record_class"] in gene_level else ""
            tiers = recorded or (t["tx_successors"] if t["record_class"] in tx_level else "")
            for mode, best in (("recorded", recorded), ("inferred", tiers)):
                genes = sorted(x for x in best.split("|") if x)
                if ctx.empty(t["lineage_unit"]):
                    genes = []
                status = "converted" if len(genes) == 1 else "tie" if genes else "unresolved"
                out.append(dict(migration=r["migration"], organism=org, feature_id=r["feature_id"],
                                from_release=m["old_release"], to_release=m["new_release"], mode=mode, status=status,
                                notes="", match="", best="|".join(genes), all="|".join(genes), best_bridges="",
                                tie=int(len(genes) > 1), idtrack=EX.LABEL, idtrack_commit="", graph="", seconds=0))
        L.write_tsv(ctx.dst("derived", f"answers_{EX.LABEL}_{org}.tsv"), out, AN.COLUMNS)
