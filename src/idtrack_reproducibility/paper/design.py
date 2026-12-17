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

CALLS = {
    "none": ("no release", "given no release: IDTrack reads each identifier where its graph finds it (an identifier "
                           "of another database under that database's name)"),
    "self": ("dated by itself", "the list dated by IDTrack itself from its own identifiers, and read at that dating"),
    "release": ("the list's release", "given the release the list or the identifier was written at: its own, its "
                                      "pinned release, or the release its identifiers date to in Ensembl's tables"),
    "date": ("release at the date", "given the release current at the date the item was written"),
}
"""How IDTrack was called in a row of the scorecard or a real task, as Extended Data Tables 1 and 2 print it: the
short words of the table's column and the long form of its legend. A row's call may add that inferred links were off,
printed ", without inferred links"."""

SCORECARD_PRINTED = (
    {"idtrack": "recount.pooled.within_idtrack", "kind": "Ensembl gene ids within one assembly",
     "population": "molecules of gene ids with at least twenty molecules in nine human libraries, recounted at "
                   "both releases",
     "judge": "data", "concordance": ("within", "genes"),
     "call": "release", "careful": "a walk of both tiers by hand, given the release"},
    {"idtrack": "recount.pooled.across_idtrack", "kind": "Ensembl gene ids across a change of assembly",
     "population": "the same libraries, older assembly to newer",
     "judge": "data", "concordance": ("across", "genes"), "call": "release", "careful": "the same, across the change"},
    {"idtrack": "tools.idtrack_recorded_share", "kind": "retired gene ids",
     "population": "{tools.old_ids} human gene ids of earlier releases, of {valn:tools.idtrack_recorded_share} "
                   "lineages: a sample by era, distance and genes expected, with the hardest lineages",
     "judge": "record", "concordance": ("retired", "lines"),
     "call": "release", "recorded": True, "careful": "Ensembl's history service, followed to its end",
     "set_after_rates": True,
     "thin": (("the default call, with inferred links", "release", "after.tools.default.right", "", ""),
              ("weighted to every retired id", "release recorded", "after.tools.weighted.idtrack_right",
               "after.tools.weighted.followed_right", "after.tools.weighted.idtrack_minus_followed"))},
    {"idtrack": "table1.protein.idtrack_inferred_share", "kind": "unreviewed UniProt accessions",
     "population": "accessions an earlier Ensembl release attached to a human gene and the last attaches to none; "
                   "truth: UniProt's record, else the sequence; scored where it names a gene: "
                   "{valn:table1.protein.idtrack_inferred_share} of {aftn:after.connected.uniprot_unreviewed.deleted}",
     "judge": "record", "concordance": ("uniprot", "accessions"), "call": "none",
     "careful": "the table of the accession's release, then Ensembl's gene history",
     "files": ("after.connected.uniprot_unreviewed", "UniProt's history file")},
    {"idtrack": "authority_record.idtrack_share", "kind": "symbols the nomenclature authority knows",
     "population": "changed human symbols of dated files that HGNC's current file reads, "
                   "{valn:authority_record.idtrack_share} records "
                   "({aftn:after.scorecard.concordance.committee.identical} units); truth: HGNC's archived files from "
                   "July 2020, NCBI's gene table as Bioconductor packaged it before",
     "judge": "record", "concordance": ("committee", "lines"), "call": "date",
     "careful": "HGNC's table: approved, previous, alias",
     "thin": (("changed symbols: its files in turn, then IDTrack", "date",
               "after.authority_record.changed.files_then_idtrack_right", "after.authority_record.changed.files_right",
               "after.authority_record.changed.files_then_idtrack_minus_files"),)},
    {"idtrack": "uc_gwas.idtrack_share", "kind": "names in association papers",
     "population": "reported names that are no approved symbol today, by paper; right: a gene within a megabase of "
                   "its lead variant",
     "judge": "data", "concordance": ("gwas", "names"), "period": True,
     "undated": ("uc_gwas.idtrack_undated_share", "after.scorecard.undated.gwas_minus_recipe"),
     "call": "date", "careful": "a recipe of five sources tried in turn"},
    {"idtrack": "uc_lncrna.primers_idtrack_share", "kind": "names printed with primers",
     "population": "clone- and accession-based names in non-coding RNA papers that print a primer pair for them; "
                   "right: the gene the primers amplify",
     "judge": "data", "concordance": ("primers", "names"), "call": "none", "careful": "the newest archived table"},
    {"idtrack": "authority_record.one_database_idtrack_share", "kind": "names that only one database used",
     "population": "NCBI-era symbols unknown to HGNC's current file, read to NCBI's gene of their date",
     "judge": "record", "call": "date", "careful": ""},
    {"idtrack": "uc_lists.table_idtrack_dated_share", "kind": "symbols of count tables deposited without ids",
     "population": "the rows of {aftn:after.uc_lists.held_out_human_lists} held-out human deposits of "
                   "{aft:after.uc_lists.held_out_human_lists} distinct gene lists, read by order against their own "
                   "reference; each list once, IDTrack {aftk:after.uc_lists.distinct_lists.idtrack_selfdated.right} of "
                   "{aftn:after.uc_lists.distinct_lists.idtrack_selfdated.right} rows "
                   "({aftk:after.uc_lists.distinct_lists.idtrack_selfdated.at_issue_right} of the "
                   "{aftn:after.uc_lists.distinct_lists.idtrack_selfdated.at_issue_right} exact matching does not "
                   "read), the careful route {aftk:after.uc_lists.distinct_lists.table_right_tiers.right} "
                   "({aftk:after.uc_lists.distinct_lists.table_right_tiers.at_issue_right})",
     "judge": "data", "undated": ("uc_lists.table_idtrack_undated_share", ""),
     "call": "self", "careful": "the annotation file of the deposit's reference release, through both tiers",
     "careful_after": ("after.uc_lists.rows.human.table_right_tiers.right", "gene history alone, as fixed")},
    {"idtrack": "table1.ncbi.idtrack_inferred_share", "kind": "NCBI gene ids",
     "population": "gene ids an earlier Ensembl release attached to a human gene and the last attaches to none; "
                   "truth: NCBI's history and pairing, else the sequence or the place; scored where it names a gene: "
                   "{valn:table1.ncbi.idtrack_inferred_share} of {aftn:after.connected.ncbi.withdrawn}",
     "judge": "record", "concordance": ("ncbi", "gene ids"), "call": "none",
     "careful": "the table of the id's release, then Ensembl's gene history",
     "files": ("after.connected.ncbi", "NCBI's history file")},
)
"""The scorecard as Extended Data Table 1 prints it, one entry per row of `SCORECARD` by its key `idtrack`: the kind
in the table's words, the row's population and how it was drawn (words with keys in braces, as `TASK_ROUTES` writes
them), how IDTrack was called (`CALLS`; `recorded` where inferred links were off), and the careful route as printed.
Where the database's own history file was read after the opening (`files`: the prefix of the rows of the table of
analyses made after the opening, and the file's name), two rows stand under the kind's own: the file read first, and
the file followed by IDTrack where it is silent. `thin` gives further rows of that table under the kind's own,
each (its words, how IDTrack was called: a key of `CALLS`, with "recorded" where inferred links were off, IDTrack's
share, the share of the route it is set against, their paired difference): a row's name, or the empty word where the
cell is the kind's own ("as above") or no such row exists ("--"). Where a stronger careful route was scored after the
opening (`careful_after`: the row of that table that gives its share, and the words of the route `SCORECARD` names),
the careful column prints the stronger route's share, `careful` gives its words, and the row across the table gives
the route `SCORECARD` names beside them, with its share. `set_after_rates` marks a row whose scored set was fixed after
its rates had been read (the table's caption says so). `SCORECARD` itself is fixed on the list of stated numbers.
`judge` says what judges the row's answers: `data` (recounted reads, the place of a variant, the gene that printed
primers amplify, the gene id a deposit's reference gives a row) or `record` (a database's own record of its
identifiers: Ensembl's gene history, HGNC's, NCBI's, UniProt's); the table and Fig. 8c group the rows by it
(`JUDGE_WORDS`), the rows without a verdict last. `concordance` names the row of the table of analyses made after the
opening that compares the two routes item by item (`after.scorecard.concordance.<word>`) and the items' word;
`undated` gives IDTrack given no release on the same items where it is stored (a stated key, and the row of that table
of its paired difference, or none); `period` marks a row whose halves differ in period (the table's caption says
how)."""

JUDGE_WORDS = {"data": "judged by the data", "record": "judged by a database's own record",
               "": "without a verdict"}
"""The groups of Extended Data Table 1, by `SCORECARD_PRINTED`'s `judge` (the empty word: the rows without a
verdict)."""

HALVES_NOT_PRINTED = (
    ("tools.converter_", "a route composed from the documented data of Ensembl's ID History Converter, not run as a "
                         "tool"),
    ("tools.walk_margin", "the difference the scorecard's row of retired gene ids states (table1.retired_ids.margin): "
                          "on every human line the plain walk of Ensembl's record and the service followed give the "
                          "same answer (the experiment's readings.tsv)"),
)
"""The rows of the table of the halves that Extended Data Table 3 does not print, each a key or the start of keys
with the reason: they stay on the list of stated numbers and in Supplementary Tables 1 and 2."""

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

TASK_ROUTES = (
    {"task": "join two samples of one public series",
     "unit": "rows of the older list that meet their own gene’s row", "n": "{uc_lists.instance_names_alone_rows}",
     "usual": {"words": "by name", "key": "uc_lists.instance_names_alone_name_rows"},
     "careful": {"words": "by gene id, where both lists carry ids",
                 "key": "mark only", "place": "survey.instance_id_met of survey.instance_rows"},
     "call": {"words": "from the names alone", "key": "uc_lists.instance_names_alone_own_rows"}, "made": "self",
     "label": "join two samples of one series", "noun": "rows"},
    {"task": "know which release a deposit used",
     "unit": "lists of series that state a release, the statement held", "n": "{valn:survey.idtrack_check_held}",
     "usual": {"words": "under a tenth state one", "key": "no mark"},
     "careful": {"words": "a published guesser",
                 "key": "survey.guessers_held of aftn:after.survey.lists_held_by_overlap"},
     "call": {"words": "its dating of the list", "key": "survey.idtrack_check_held"}, "made": "self",
     "label": "know a deposit’s release", "noun": "stated releases"},
    {"task": "read a gene named in an older paper",
     "unit": "names with primers", "n": "{uc_lncrna.primers_names}",
     "usual": {"words": "today’s table", "key": "fig3.primers.today", "counts": True},
     "careful": {"words": "the newest archived table", "key": "uc_lncrna.primers_newest_right"},
     "call": {"words": "", "key": "uc_lncrna.primers_idtrack_right"}, "made": "none",
     "label": "read a gene in an older paper", "noun": "names"},
    {"task": "take the reported genes of association papers",
     "unit": "names within a megabase of the paper’s lead variant", "n": "{uc_gwas.names}",
     "usual": {"words": "HGNC’s table", "key": "uc_gwas.committee_share"},
     "careful": {"words": "a recipe of five sources tried in turn", "key": "uc_gwas.recipe_share"},
     "call": {"words": "", "key": "uc_gwas.idtrack_share"}, "made": "date",
     "label": "take association papers’ genes", "noun": "names"},
    {"task": "give a count table deposited with symbols alone its gene ids back",
     "unit": "rows exact matching does not read", "n": "{valn:uc_lists.unread_idtrack_share}",
     "usual": {"words": "an updater we built on HGNC’s file", "key": "uc_lists.unread_updater_share"},
     "careful": {"words": "the release’s own file", "key": "uc_lists.unread_release_file_share"},
     "call": {"words": "", "key": "uc_lists.unread_idtrack_share"}, "made": "self",
     "label": "give a count table its gene ids", "noun": "rows"},
    {"task": "join a deposit to a portal's genes",
     "unit": "cell-type markers", "n": "{uc_lists.portal_markers}",
     "usual": {"words": "by name", "key": "uc_lists.portal_name_markers"},
     "careful": {"words": "", "key": "no mark"},
     "call": {"words": "", "key": "uc_lists.portal_idtrack_markers"}, "made": "none",
     "label": "join a deposit to a portal", "noun": "markers"},
    {"task": "recompute a published signature on today's data",
     "unit": "signatures with a clone-based name", "n": "{uc_lncrna.signatures}",
     "usual": {"words": "their own names", "key": "uc_lncrna.signatures_usual"},
     "careful": {"words": "the newest archived table", "key": "uc_lncrna.signatures_newest"},
     "call": {"words": "", "key": "uc_lncrna.signatures_idtrack"}, "made": "none",
     "label": "compute a published signature", "noun": "signatures"},
    {"task": "join a legacy tumor matrix to its re-quantified matrix",
     "unit": "rows lost", "n": "{crossmodal.legacy_judged_rows}",
     "usual": {"words": "a join by name", "key": "crossmodal.legacy_symbol_lost", "lost": True},
     "careful": {"words": "the sources tried in turn", "key": "crossmodal.legacy_turn_lost", "lost": True},
     "call": {"words": "", "key": "crossmodal.legacy_idtrack_lost", "lost": True}, "made": "none",
     "label": "join a legacy tumor matrix", "noun": "rows"},
    {"task": "join an expression array's labels to today's genes",
     "unit": "probe sets lost", "n": "{crossmodal.array_probe_sets}",
     "usual": {"words": "the labels’ names", "key": "crossmodal.array_symbol_lost", "lost": True},
     "careful": {"words": "the sources tried in turn", "key": "crossmodal.array_turn_lost", "lost": True},
     "call": {"words": "", "key": "crossmodal.array_idtrack_lost", "lost": True}, "made": "none",
     "label": "join an expression array", "noun": "probe sets"},
    {"task": "join a guide library to today's genes",
     "unit": "labels lost", "n": "{crossmodal.guides_labels}",
     "usual": {"words": "a join by name", "key": "crossmodal.guides_symbol_lost", "lost": True},
     "careful": {"words": "the sources tried in turn", "key": "crossmodal.guides_turn_lost", "lost": True},
     "call": {"words": "", "key": "crossmodal.guides_idtrack_lost", "lost": True}, "made": "none",
     "label": "join a guide library", "noun": "labels"},
    {"task": "join chromatin gene scores to RNA",
     "unit": "genes lost", "n": "{crossmodal.chromatin_genes}",
     "usual": {"words": "a join by name", "key": "crossmodal.chromatin_name_lost", "lost": True},
     "careful": {"words": "the sources tried in turn", "key": "crossmodal.chromatin_turn_lost", "lost": True},
     "call": {"words": "", "key": "crossmodal.chromatin_idtrack_lost", "lost": True}, "made": "self",
     "label": "join chromatin scores to RNA", "noun": "genes"},
    {"task": "lay a protein network over today's genes",
     "unit": "strongest links kept on the right gene", "n": "{valn:crossmodal.network_idtrack_kept_share}",
     "usual": {"words": "a join by the network’s protein ids", "key": "crossmodal.network_id_kept_share"},
     "careful": {"words": "the network’s alias file", "key": "crossmodal.network_alias_kept_share"},
     "call": {"words": "", "key": "crossmodal.network_idtrack_kept_share"}, "made": "none",
     "label": "lay a protein network on genes", "noun": "links"},
    {"task": "join a platform's protein associations to genes",
     "unit": "associations lost", "n": "{crossmodal.pqtl_associations}",
     "usual": {"words": "the platform’s labels", "key": "crossmodal.pqtl_label_lost", "lost": True},
     "careful": {"words": "", "key": "no mark"},
     "call": {"words": "", "key": "crossmodal.pqtl_idtrack_lost", "lost": True}, "made": "none",
     "label": "join protein associations", "noun": "associations"},
    {"task": "move a portal's pinned release",
     "unit": "removed ids of held-out lineages, restored", "n": "{portal.judged}",
     "usual": {"words": "the portal’s rule", "key": "portal.rule_restored"},
     "careful": {"words": "a walk of both tiers by hand", "key": "portal.walk_restored"},
     "call": {"words": "", "key": "portal.idtrack_restored"}, "made": "release",
     "label": "move a portal’s pinned release", "noun": "removed ids"},
    {"task": "apply a classifier under a portal's names",
     "unit": "absent features for which a name is found", "n": "{valn:uc_models.classifier_idtrack_back_share}",
     "usual": {"words": "an updater we built on HGNC’s file",
               "key": "uc_models.classifier_updater_back_share"},
     "careful": {"words": "the tables of every release", "key": "uc_models.classifier_archives_back_share"},
     "call": {"words": "", "key": "uc_models.classifier_idtrack_back_share"}, "made": "release",
     "label": "apply a classifier to a portal", "noun": "absent features"},
    {"task": "run a model's own tutorial",
     "unit": "perturbed genes inside the vocabulary", "n": "{uc_models.tutorial_targets}",
     "usual": {"words": "exact matching: all but {uc_models.tutorial_padded}",
               "key": "uc_models.tutorial_padded", "lost": True},
     "careful": {"words": "a two-line recipe", "key": "uc_models.tutorial_restored_recipe"},
     "call": {"words": "", "key": "uc_models.tutorial_restored_idtrack"}, "made": "release",
     "label": "run a model’s own tutorial", "noun": "targets"},
)
"""The real tasks of `TASKS`, in its order and words, each with its unit, its n (words with keys in braces) and its
three routes, the usual route, the careful route and IDTrack: each route its words and the key that gives its number
(a stated key; "<k> of <n>", a count on its own n, the n a stated key or `aftn:<row>` of the table of analyses made
after the opening; "mark only", placed from the keys "<k> of <n>" of `place`; or "no mark", the words alone), `lost`
where the key counts what the route misses, `counts` where the table prints a share as its count, k of n (a share of
none, whose interval says nothing a reader needs); how IDTrack was called (`made`, a key of `CALLS`); and the task's
words on Figure 8's sheet (`label`, `noun`). Figure 8b and Extended Data Table 2 are made from it (`paper.tasks`)."""
