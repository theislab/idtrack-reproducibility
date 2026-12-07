"""The constants of the paper's design that its numbers and displays rest on, fixed before the fold is opened (docs/
paper.md, "The scorecard"). Each is an assignment of a literal, so that a stated number reads it by name without
importing this module (`values.read_source`), and the list of stated numbers prints it whole (`stated.write_list`)."""

SCORECARD = {
    "margin_points": 2,
    "verdicts": {
        "ahead": "IDTrack reads more right: the lower end of the 95% interval of IDTrack's share less the careful "
                 "route's is above zero",
        "within": "within the margin: the lower end of that interval is at or above minus the margin, and not above "
                  "zero",
        "between": "neither shown: the lower end is below minus the margin and the upper end at or above it",
        "behind": "behind by more than the margin: the upper end of that interval is below minus the margin",
        "few": "under 30 judged units of the sealed half in the cell: no verdict; the counts, k of n, with both "
               "halves beside",
        "none": "no careful route exists for the kind: no verdict",
    },
    "rows": (
        {"kind": "Ensembl gene ids within one assembly", "experiment": "recount",
         "comparator": "Ensembl's record walked through its tiers, given the release",
         "idtrack": "recount.pooled.within_idtrack", "careful": "recount.pooled.within_record_tiers",
         "difference": "recount.pooled.within_margin", "sign": 1},
        {"kind": "Ensembl gene ids across a change of assembly", "experiment": "recount",
         "comparator": "Ensembl's record walked through its tiers across the change, given the release",
         "idtrack": "recount.pooled.across_idtrack", "careful": "recount.pooled.across_record_tiers",
         "difference": "recount.pooled.across_margin", "sign": 1},
        {"kind": "retired gene ids", "experiment": "tools",
         "comparator": "Ensembl's history service asked once and followed to its end",
         "idtrack": "tools.idtrack_recorded_share", "careful": "tools.service_followed_share",
         "difference": "table1.retired_ids.margin", "sign": 1},
        {"kind": "UniProt accessions (unreviewed entries)", "experiment": "connected",
         "comparator": "the table of the accession's own release, then Ensembl's record",
         "idtrack": "table1.protein.idtrack_inferred_share", "careful": "table1.protein.release_walk_share",
         "difference": "table1.protein.margin", "sign": 1},
        {"kind": "symbols the nomenclature committee knows", "experiment": "authority_record",
         "comparator": "the committee's own table",
         "idtrack": "authority_record.idtrack_share", "careful": "authority_record.committee_share",
         "difference": "authority_record.committee_margin_points", "sign": -1},
        {"kind": "names of a date in association papers", "experiment": "uc_gwas",
         "comparator": "the authors' recipe of five sources",
         "idtrack": "uc_gwas.idtrack_share", "careful": "uc_gwas.recipe_share",
         "difference": "uc_gwas.margin_points", "sign": 1},
        {"kind": "names of a date in primer papers", "experiment": "uc_lncrna",
         "comparator": "the newest archived table",
         "idtrack": "uc_lncrna.primers_idtrack_share", "careful": "uc_lncrna.primers_newest_share",
         "difference": "uc_lncrna.primers_margin_points", "sign": 1},
        {"kind": "names that only one database used", "experiment": "authority_record", "comparator": "",
         "idtrack": "authority_record.one_database_idtrack_share", "careful": "", "difference": "", "sign": 1},
        {"kind": "the symbols of a count table deposited without ids", "experiment": "uc_lists",
         "comparator": "the archived table of the release the deposit is dated to",
         "idtrack": "uc_lists.table_idtrack_dated_share", "careful": "uc_lists.table_archive_share",
         "difference": "", "sign": 1},
        {"kind": "NCBI gene ids", "experiment": "connected",
         "comparator": "the table of the id's own release, then Ensembl's record",
         "idtrack": "table1.ncbi.idtrack_inferred_share", "careful": "table1.ncbi.release_walk_share",
         "difference": "table1.ncbi.margin", "sign": 1},
    ),
}
"""The scorecard (`paper.scorecard`): its margin in percentage points, its verdicts in words, and one row per kind of
identifier with the experiment that measures it, the careful route fixed for it in words, and the keys of the list
that give IDTrack's share on the sealed half (`idtrack`), the careful route's share on the same units (`careful`) and
their paired difference with its interval (`difference`; `sign` -1 where the key states it as the careful route less
IDTrack). A kind with no careful route names none and has the verdict "none"; a kind whose careful route has no
paired difference on the list has the verdict "few" under 30 judged units and none otherwise."""

CONTEST_BAR = 0.90
"""The bar of a rule adopted by a contest on the open half, measured once on the sealed half in its contest's cells
(docs/fold.md, "Which half each stated number reads", point 8): it holds where the lower end of its share's 95%
interval is at least the bar on at least 30 judged units, fails where the upper end is below it, is short of the bar
between, and under 30 judged units gives no conclusion (`values.bar`)."""

TASKS = (
    ("through time", "join two samples of one public series"),
    ("through time", "know which release a deposit used"),
    ("through time", "read a gene named in an older paper"),
    ("through time", "take the reported genes of association papers"),
    ("through time", "give a count table deposited with symbols alone its gene ids back"),
    ("through time", "join a deposit to a portal's genes"),
    ("through time", "recompute a published signature on today's data"),
    ("across databases and data types", "join a legacy tumor matrix to its re-quantified matrix"),
    ("across databases and data types", "join an expression array's labels to today's genes"),
    ("across databases and data types", "join a guide library to today's genes"),
    ("across databases and data types", "join chromatin gene scores to RNA"),
    ("across databases and data types", "lay a protein network over today's genes"),
    ("across databases and data types", "join a platform's protein associations to genes"),
    ("frozen and pooled lists", "move a portal's pinned release"),
    ("frozen and pooled lists", "apply a classifier under a portal's names"),
    ("frozen and pooled lists", "run a model's own tutorial"),
)
"""The real tasks of the paper's display of tasks, by group: each the outcome of the usual route against one call, in
the task's own unit."""
