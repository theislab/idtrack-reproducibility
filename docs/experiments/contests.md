# The counts and the contests that set the constants of IDTrack's engine

IDTrack's engine answers by a fixed order of kinds of statement about a gene, read at the target release: Ensembl's gene **record**; **content** (the genes that hold the gene's transcripts); **place** (the gene at the identical place); **keys** (the records of other databases that were the gene's own). The order was written before any accuracy was read. A few places where a lower kind might outrank a higher one, or where a choice was open, are **contests**: each a general hypothesis with one test and one bar fixed in advance, judged on the open half of a truth the engine does not read. Their outcomes are the engine's constants, each with the command that set it.

This experiment (`idtrack_reproducibility.experiments.contests`) computes the four statements a second time, apart from the engine, from the look-ups of IDTrack's graph layer; counts where each can speak; holds as code which truth may judge which statement; and runs the contests. It reads no answer of IDTrack, and nothing of it enters the package but the outcomes.

## The four statements

For a gene id read at release *a* and a target release *b*, earlier or later (`statements.py`; one code path in both directions, the events read from their new side for an earlier target):

- **record**: the genes of *b* that Ensembl's gene-level events reach from the gene's versions listed at *a*, and the gene's own id where *b* lists it. A walk takes an event whose old side is held at or after the release the walk holds and whose new side begins by *b*. Each gene reached keeps the first **fork** on its way (the events of one old stable id at one release step that name more than one new id) and its branch's score there: a score is compared only inside one fork, and scores are never multiplied along a way.
- **content**: the genes of *b* that hold the gene's transcripts of *a*. A transcript is carried by its own stable id where *b* lists it, else by its own recorded events where they lead to exactly one id listed at *b*; where its record forks, every holder is a marked candidate and it votes for none. A translation is carried only in place of a transcript that cannot be carried, and then stands for it. One transcript, one vote, whichever statement of Ensembl carried it; a transcript held at *b* by several genes votes for none. Content names the genes with the most votes; no threshold, no weight. The holders are read at *b*, never at the first gene met on the way.
- **place**: the genes listed at *b* at the gene's identical place (assembly, region, strand, first and last base), compared on the later of the two assemblies, a place of the earlier one carried there by Ensembl's mapping of the assemblies. Where no mapping joins them, place cannot speak. Apart from it, the **nearest class** of place (`identical`; `half`, each covering at least half of the other; `overlap`, a shared base on the strand) selects among genes another statement named and names none.
- **keys**: the genes of *b* that hold as their own the records of other databases that were the gene's own at *a*; a record no gene holds as its own at *b* is read at the release nearest *b* at which one does, and the gene record is walked from there.

**What today's graphs hold.** The graphs of record are IDTrack's released graphs at Ensembl 115, read through the graph layer of the tree named by the outputs' label (its stand-ins derive the event groups, the holders of the parts and the gene facts at load). Two things are empty in them and are stated as such in every table: the events of transcripts and translations whose id changes (content rests on ids kept, `kept_transcript` and `kept_translation`) and the records of other databases (keys never speak). The code for both is written against the graph layer's look-ups and tested on made-up graphs (`tests/test_experiment_contests.py`): a run on graphs that hold them is the same command.

**The first holder.** The reading that links a gene to the first gene that holds its transcripts after the release read, and then walks that gene's own record to *b* (the step-wise reading of the transcript record), is computed beside content for the contest that compares the two: per transcript kept by its own id at *b*, the first release after *a* at which a gene of another stable id holds it, one vote per transcript; the first holder is the unique gene with the most votes.

## The units

- **retired**: every gene stable id that the snapshot release does not list, read at its last release (its versions listed there) and asked to the snapshot.
- **listed**: every gene id listed at a release from which a stored truth reads to a target: the recount experiment's pairs to the snapshot, the expression compendium's two releases. The pairs are read from the names of the truths' folders and the expression experiment's sources, never from their verdicts.

Each unit carries the relation of the assemblies serving its two releases (`same`; `chain`, where Ensembl publishes a mapping of the earlier onto the later, directly or through the assembly between; `none`).

## The counts (no truth, no answer: both halves)

`counts.py`, under `<label>/counts/`:

- **Where each statement can speak** (`speaks.tsv`, `patterns.tsv`): per organism and relation, the retired ids, and for each statement the ids it names a gene for and names exactly one; by the pattern of the four (each silent or speaking). Beside them, the graph layer's own census of where each can speak, an upper bound (an event that leaves the id counts there even where the walk reaches no gene of the snapshot).
- **The size of every contest** (`sizes.tsv`): per contest, class, organism, set of units and relation.
- **Per release read** (`listed.tsv`): for every release before the snapshot, the ids it lists read to the snapshot: the classes of content against the record (the id listed at the snapshot; the id retired), and the living, unchanged ids (the same version at both releases, the record naming only the id itself) that a lower statement would mark `contested` (it speaks and names only other genes), by statement.
- **Forks** (`forks.tsv`): per level (gene, transcript, translation) and relation of the step, the groups of events of one old stable id at one release step, those that name more than one new id, and the largest.
- **The record keys** (that a label and its record sit on one row at every release, and how many keys the own-record rule keeps) were counted by the graph's builder on Ensembl's raw tables of every release and are not counted again here.

## Which truth may judge which statement

A truth made of one of a statement's origins cannot judge that statement; the rule is code (`matrix.py`): every contest asks `matrix.judge` before a truth judges a side, and a forbidden cell raises (`ForbiddenCell`). The origins: Ensembl's stable-id mapping (record and content, one origin at two levels), coordinates (place), the attachment of another database's record (keys).

| statement | sequence | molecules | committees | expression | primers |
| --- | --- | --- | --- | --- | --- |
| record, content | accuracy | accuracy | accuracy | accuracy | accuracy |
| place, one assembly | forbidden | forbidden | accuracy | accuracy | accuracy |
| place through a chain, selecting among genes another statement named | accuracy, said: another instrument of the same notion | accuracy | accuracy | accuracy | accuracy |
| place through a chain, naming a gene alone | agreement, never accuracy | accuracy | accuracy | accuracy | accuracy |
| keys through a committee's record | accuracy | accuracy | forbidden | accuracy | accuracy |
| keys through another record | accuracy | accuracy | accuracy | accuracy | accuracy |
| an authority's own record of its own identifier | accuracy | accuracy | its dated archives only | accuracy | accuracy |

Within one assembly an alignment of the transcripts and the recounted molecules locate a gene as its coordinates do; a committee's record as Ensembl attaches it is what keys through that record read. Through a chain of assemblies, the chain and the alignment of the transcripts are two alignments: where place names a gene alone, the two agree nearly by construction, so the comparison is printed as agreement between two alignments and never as accuracy; where place only selects among genes the record named, the sequence's verdict is said to be another instrument of the same notion. The matrix is printed by the step (`<label>/matrix.tsv`).

## The truths, and the fold applied first

Every truth is read through `truths.py` alone. Each loader computes the half of every row from the row's own unit (`experiments/fold.py`) and keeps it only where it is open; where the stored `fold` column says sealed, the row is dropped too (the two are counted where they differ). The truth's columns of a sealed row are never read; its key is kept only to count it as `dropped_sealed`. A test (`test_a_sealed_unit_cannot_reach_a_contest`) writes sealed rows whose verdict could not be parsed and checks that none reaches a contest's table or its listing.

| truth | experiment, table | unit of the fold | names one gene where | units it judges |
| --- | --- | --- | --- | --- |
| sequence | `sequence`, `products/full/<organism>/sequence.tsv.gz` | the lineage's smallest gene id | the class is `one` or `dominant` (`copies`, `several`, `below_share`: several; `none`: no gene; `unaligned`, `no_sequence`: no truth) | retired ids at their last release, to the snapshot; the primary assembly only (on a haplotype or a patch the transcripts land on the reference copy) |
| committees | `authority_record`, `tables/ensembl_ids_<organism>.tsv.gz` | the committee identifier (reading `d`, else `a`) | the record of the committee's own dated files (`d`), else of Ensembl's attachment (`a`), is approved or merged into one record whose gene the snapshot lists (withdrawn, or a gene the snapshot does not list: no gene; a coexisting duplicate: no truth) | retired ids at their last release, to the snapshot; human and mouse |
| molecules | `recount`, `truth/<library>/exon50/<a>_<b>/classes.tsv` | the gene id of release *a* | every library that judges the gene (at least the experiment's least molecules) classes it `one_gene` with one top gene (`split` or `mixed` in any: several; `nowhere` in every one: no gene); genes of the pseudoautosomal regions left out | ids listed at *a*, to the snapshot; a library is the organism's where its gene ids are |
| expression | `expression_twice`, `score/truth.tsv` | the gene id of the earlier table | the gene has one partner of the later table (`several`: several; `none`: no gene; not evaluable: no truth) | ids listed at the earlier compendium's release, to the later's |

Where one gene is judged by molecules at several releases read, the contest keeps the earliest release read at which the gene is in the contest's class and the truth holds a row for it: one unit per gene.

## The bar, fixed before any contest was run

In each cell (an organism and a truth) with at least 30 judged discordant units (the two sides name different genes and the truth names one gene), the challenger's share right with its Wilson 95 % interval. The challenger **decides** where the lower bound is at least 0.90 in every such cell; the two sides **tie**, both shown, where it is above 0.50 in every such cell; otherwise the **default** stands. A rule is as strong as its weakest organism and truth, and no rule names one. A contest whose class is under 30 judged units in every cell keeps its default and is not run (`not_run`); its size is printed. Every outcome is also printed at 0.85 and 0.95 (`bar.py`).

## One scoring rule for every route

An answer of *k* genes scores 1/*k* right where the truth's one gene is among them, else 0, and the rest on another gene; no gene scores as none. It is the expectation of naming one of the *k* genes at random, so a route that names one of them and a route that answers "several" score alike in expectation. A unit whose truth names several genes is not judged and is counted (`dropped_truth_several`), as is one whose truth names no gene (`dropped_truth_none`). The default side of a contest that answers several genes (a tie) is scored by this rule (`default_right`).

## The contests

Each is named in words; its unit is one gene id read at one release and asked to one target; "discordant" means the two sides name different genes.

| contest | the class (the two sides) | truths | default |
| --- | --- | --- | --- |
| sizes (`sizes.tsv`) | every retired id by the pattern of its four statements; for each statement that names one gene, its verdict by sequence where the matrix allows it | sequence | none: it sizes the others |
| content against the record | one assembly; the record names one gene, content names one other (classes: the id listed at the target; the id retired). Challenger: content | the id listed: molecules, expression; the id retired: sequence, molecules, expression | the record stands, contested |
| the holder at the target against the first holder | a retired id; the first holder walked by its record reaches one gene, the holder at the target (content) names one other. Challenger: the first holder | sequence, committees | the holder at the target |
| separation among recorded successors | a retired id whose record names several genes, separated in the order content, nearest place: by content; by nearest place (content does not separate); where both separate and differ. Challenger: the separating kind (content where the two differ; the place's share printed beside it) | sequence across a change of assembly; the committees within one | a tie |
| the top score of a fork | a retired id whose record names several genes that neither content, nearest place nor keys separates, reached through one fork whose highest score is unique. Challenger: Ensembl's score (named as an opponent, never as calibrated) | sequence | a tie |
| identical place where the record is silent | record and content name no gene; the identical place names one gene. Challenger: place (against silence) | through a chain: the committees, molecules (when the recount's arm across the change exists), expression; the chained comparison with sequence printed as agreement; within one assembly: the committees and expression, reported without a bar | place decides |
| content and a second origin against the record | the record names one gene; content and identical place or keys name one other | sequence | the record stands, contested |
| keys against the shared identifiers | record and content silent; keys name one gene, against the released link through a shared identifier | sequence | the shared identifiers stay one release as a labelled last kind |

The last two need the keys of graph format 7 and are written, sized and not run. For each contest that runs, ten judged units per class are listed (`listed/<contest>.tsv`), chosen as the ten smallest SHA-256 hashes of `contests-2026-12-01:<organism>:<gene id>:<read>:<target>`, with both sides, the truth's gene and what the truth's instrument said.

## The outcome files

`outcomes/<contest>.tsv`: per class, organism and truth: the units, what was dropped and why (`dropped_forbidden_cell`, `dropped_sealed`, `dropped_no_truth`, `dropped_truth_several`, `dropped_truth_none`), the judged discordant units, the challenger right, the default's expected right, neither, the share with its Wilson interval, and the cell's verdict at each bar; then a row `all` per class: the outcome at 0.85, 0.90 and 0.95, the default, the challenger, the command, the commit of this repository and the label of IDTrack's tree. The engine's builder copies the outcome at 0.90 and the command's name into the engine's one place of constants, and nothing else: the engine never reads these files or the truths.

## Reproduce

<!-- steps: contests (generated by `idtrack-repro experiments plan --markdown`; do not edit) -->
| step | what | command | writes | after | cores, memory, time limit | needs |
|---|---|---|---|---|---|---|
| reference | the four statements of every unit, from the graph's look-ups; the sizes per release | `python -m idtrack_reproducibility.experiments.contests.reference --organism {organism} --graph {graph} --label {label} --molecules {experiments}/recount/truth --expression {experiments}/expression_twice/score/truth.tsv --idtrack-path {idtrack_path}` (per organism: homo_sapiens, mus_musculus, macaca_fascicularis, macaca_mulatta, sus_scrofa) | `{label}/reference/{organism}.tsv.gz`, `{label}/reference/{organism}_listed.tsv`, `{label}/reference/{organism}_forks.tsv`, `{label}/reference/{organism}_census.json` | `expression_twice:score` | 1, 4.2 GB, 1.6 h | IDTrack |
| counts | where each statement can speak, the sizes of the contests, the contested, the forks | `python -m idtrack_reproducibility.experiments.contests.counts --label {label} --organism homo_sapiens --organism mus_musculus --organism macaca_fascicularis --organism macaca_mulatta --organism sus_scrofa` | `{label}/counts/speaks.tsv`, `{label}/counts/patterns.tsv`, `{label}/counts/sizes.tsv`, `{label}/counts/listed.tsv`, `{label}/counts/forks.tsv` | `reference` | 1, 5.6 GB, 0.5 h | IDTrack |
| contests | the contests on the open half of each truth, judged by the one bar | `python -m idtrack_reproducibility.experiments.contests.contest --label {label} --organism homo_sapiens --organism mus_musculus --organism macaca_fascicularis --organism macaca_mulatta --organism sus_scrofa --sequence {experiments}/sequence/products/full --committees {experiments}/authority_record/tables --molecules {experiments}/recount/truth --expression {experiments}/expression_twice/score/truth.tsv` | `{label}/sizes.tsv`, `{label}/matrix.tsv`, `{label}/truths.tsv`, `{label}/outcomes/content_against_record.tsv`, `{label}/outcomes/holder_at_target_against_first_holder.tsv`, `{label}/outcomes/separation_among_successors.tsv`, `{label}/outcomes/top_score_of_a_fork.tsv`, `{label}/outcomes/identical_place_where_record_silent.tsv`, `{label}/outcomes/content_and_second_origin_against_record.tsv`, `{label}/outcomes/keys_against_shared_identifiers.tsv`, `{label}/outcomes/scheme_rules.tsv`, `{label}/listed/content_against_record.tsv`, `{label}/listed/holder_at_target_against_first_holder.tsv`, `{label}/listed/separation_among_successors.tsv`, `{label}/listed/top_score_of_a_fork.tsv`, `{label}/listed/identical_place_where_record_silent.tsv`, `{label}/listed/content_and_second_origin_against_record.tsv`, `{label}/listed/keys_against_shared_identifiers.tsv`, `{label}/listed/scheme_rules.tsv` | `reference`, `sequence:evaluate`, `authority_record:ensembl_ids`, `expression_twice:score` | 1, 5 GB, 0.5 h | IDTrack |
<!-- end of steps -->
