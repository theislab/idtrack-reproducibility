# The independent recomputation of the stated numbers

After the held-out half of every experiment was opened ([the fold](fold.md)), each of the 731 numbers on [the list of stated numbers](paper.md#the-list-of-stated-numbers) was computed again from the stored answers and tables by code written apart from this repository's own. This page says what was recomputed, how that code is independent, what agrees and what does not, and how to run it again. The code is the folder `recomputation/` at the repository's top; its result is `results/paper/recomputed.tsv`.

## What was recomputed

The stated numbers fall into seven groups of experiments, and each group was recomputed by its own set of scripts (`recomputation/<group>/`), which read the lowest level the data root stores (the molecules counted per library, the stored answers of every route and of IDTrack, the truths' own files, Ensembl's history tables, the raw downloads) and judge, count and resample them again:

| group | experiments (first word of the keys) | keys |
| --- | --- | --- |
| `recount` | recount, knowledge, fig2, cost | 61 |
| `tools` | tools, contests, connected, authority_record, table1, fig4 | 73 |
| `record` | sequence, organisms, record, joins, rebuild, engine | 154 |
| `crossmodal` | crossmodal, uc_models | 157 |
| `usecases` | uc_gwas, uc_lncrna, uc_lists, portal, fig3 | 127 |
| `survey` | survey, vocabularies, fig1, draft | 142 |
| `fold` | halves, scorecard | 17 |

Every key of the list belongs to exactly one group. A point estimate or a count agrees when it is equal (a number stored to four or six places, to those places); an end of an interval agrees when it lies within what the recomputation's own resampling gives over several seeds, since a bootstrap's ends move with its draws (each group's record says its tolerance in its column `how`).

## How it is independent

- **Its own code.** No script of `recomputation/` imports `idtrack_reproducibility`, and the package imports nothing of `recomputation/` (a test of `tests/test_paper.py` holds both). Where a script needs a constant of the package (the scorecard's margin, the contests' bar), it reads the module's text, not the module.
- **Its own reading of the stored data.** The scripts read the data root and this repository's published tables by their own means: they draw each unit's half again from the salted hash, walk Ensembl's `stable_id_event` by their own union-find, judge every route's answer against the truth by their own rule as the experiments' documents state it, and resample with their own bootstrap and seeds. Some steps go below what the experiments stored: the recount's truth tables are rebuilt from the molecules of all nine human libraries, and IDTrack 0.2.0 itself is asked again on the released human graph for the questions of two experiments (RECOUNT_IDTRACK, and the older list of the opening instance, dated and converted to 116).
- **What it takes as given.** It does not rerun the instruments' heavy steps (the alignments of the sequence instrument, the reads counted into molecules, the expression fingerprints) nor fetch anything again: it reads their stored outputs. Each group's record says, key by key, what was rebuilt and what was read as stored.
- **What has no script.** A few values were read or counted from a stored table by hand, without a script; their row of the table says so in its column `script` ("no script kept"), and the record's column `how` says what was read. In the group `record` some keys' last arithmetic (a median, a sum of rows, the rule that sorts the organisms into those that hold and fail) was done by hand on the outputs of the scripts named; in `crossmodal` and `usecases` the last script types part of the values it writes into the table, as they were read from the outputs of the scripts before it.
- **The stated values it compares with** are those the repository's reader prints (`idtrack-repro paper values`), written once at the start of a run: that reader runs, nothing else of the package does. The values the original run compared with are those of the list as it stands (every raw number and every printed text equal).

## What agrees

`results/paper/recomputed.tsv` has one row per key of the list, in the list's order:

| column | what |
| --- | --- |
| key | the stated number's key |
| group | the group of scripts that recomputed it |
| stated | the number as the paper prints it (the registry's words); empty for the three numbers the small rule does not print |
| recomputed | the recomputed value as the group's record gives it (a count, a share with its interval and resampled ends, a verdict) |
| verdict | `agrees`, `differs` or `not recomputed` |
| difference | for a number that differs, the size of the difference and its cause |
| reason | for a number not recomputed, why |
| script | the scripts of `recomputation/` that computed it (or what the record says where no script is stored: a constant read, a count read from a stored table) |

Of the 731 numbers, **711 were recomputed: 708 agree and 3 differ, each in its last digit; 20 were not recomputed.**

### The three differences

| key | stated | recomputed | the difference |
| --- | --- | --- | --- |
| `uc_models.classifier_idtrack_back_share` | 6,032 of 6,433 (both halves: 14,980 of 15,693) | 6,031 of 6,433 (both halves: 14,979 of 15,693) | one feature: the recomputation counts a model's absent feature as reached only where the portal's pinned table holds the gene IDTrack answers, the experiment where it holds that gene's name; for one feature (`AC142391.3` of the model `Human_IPF_Lung`) the pinned table gives the name to another gene |
| `organisms.rattus_norvegicus.gate1_specificity` | 0.985 (stored 0.9845) | 0.9842 (prints 0.984) | 3 in the fourth decimal: the recomputation counts fewer judged hard negatives, as if the stored table kept the controls of several copies in the denominator; gate 1 (at least 0.98) holds either way |
| `organisms.danio_rerio.gate1_specificity` | 0.987 (stored 0.9866) | 0.9865 (prints 0.987) | 1 in the fourth decimal, by the same cause; the gate holds either way |

No sentence of the paper changes with any of them.

### The twenty not recomputed

| keys | why |
| --- | --- |
| `uc_models.classifier_idtrack_minus_archives`, `_minus_release`, `_minus_updater` | the list prints no number: each is a paired difference over 23 held-out models, under the small rule of 30 judged units; the recomputation's value stands in its record for reference |
| `engine.kept_id_moved` | it rests on the recount's truth by molecules, which was not rebuilt for it; its arithmetic (23.5 of 48 and Wilson's interval on it) was checked |
| `crossmodal.legacy_ncbi_later_gene`, `crossmodal.legacy_ncbi_no_gene` | NCBI's reasons for the legacy matrix's rows that it answers with no gene of the target need NCBI's gene history and Ensembl's gene tables of releases 103 to 116, which were not read; the reasons' sum over the 20,531 rows and the 19,621 rows answered were checked |
| `uc_lists.instance_names_alone_pairs`, `uc_lists.instance_names_alone_same_gene_read` | the rule that pairs the opening instance's top rows as one gene under two names was not rebuilt |
| the ten readings of Figure 1a by IDTrack (`fig1.a.join.another`, `.meet`, `.not_judged`; `fig1.a.kind.another_id`, `.inferred`, `.none`; `fig1.a.read.gene`, `.inferred`, `.none`, `.record`) | IDTrack's readings of the open half of the opening instance were not asked again; the stored counts were checked for consistency only (327 rows without a partner: 190 read to a gene, 87 to none, 50 undecided) |
| `vocabularies.counts_back_later`, `vocabularies.counts_back_old` | the share of counts a reading gives back needs the walk's answers on the datasets' rows, which were not rebuilt; the value was read from the stored table |

The words of each reason are `recomputation/notes.tsv`, which `paper recomputed` reads.

## The check of the split

`recomputation/fold/split_check.py` draws every unit's half again from the salted hash (`SHA-256("idtrack-fold-2026-11-30:" + unit)`, the first eight hexadecimal digits odd for the held-out half; a pair or a group held out when any member is) in every stored record of the run that carries a unit, compares it with the half written in the record, counts the units that lie in both halves, and for the units that are lineages builds Ensembl 115's gene-level lineages by its own union-find and compares each gene id's unit with them. Its summary, one row per experiment, is `recomputation/records/split.tsv` (files read whole, files that carry a half but no unit column, rows, rows whose half differs from the hash, units in each half and in both). Over the 17 experiments it reads 3,569 files whole, 117,848,089 rows: no row's half differs from the hash and no unit lies in both halves. Three files of one row each carry a half and no unit column (one of the contests, two of the vocabularies) and are counted apart. A unit made of several (a link of the protein network, a pair of identifiers) is held out when any member is, and the check draws its half by that rule ([the halves side by side](paper.md#the-halves-side-by-side)). Each experiment's unit is the one [the fold's document](fold.md#the-unit-of-each-experiment) gives: the association papers' bare PubMed id, and for the genes measured twice the earlier table's gene id of each row.

## How to run it

The scripts run from a checkout of this repository with the configuration that names the data root (README, "Configuration"); they write only into the folder given:

```
python recomputation/run.py <group> [<group> ...] --out <folder>     # or: all
python recomputation/run.py --list                                   # every group's steps
idtrack-repro paper recomputed --run <group> --out <folder>          # the same, from the command line
```

Each group's `steps.tsv` names its scripts in order with the environment each runs in, by name: `base`, the benchmark machinery's environment (the configuration's `[jobs] python`, `environments/tree_71690ab.yml`), and `idtrack`, the environment with IDTrack 0.2.0 installed (`[experiments.python] idtrack`, `environments/tree_f37b9dd.yml`), for the steps that ask IDTrack again on the released graphs. Every script opens with what it reads from the data root and from this repository and what it writes. A group whose last step writes `recomputed.tsv` has it compared with the record (`recomputation/records/<group>.tsv`), and the rows that differ are written beside it. The heaviest groups take about half an hour and a few gigabytes of memory; run them as jobs.

The table and its counts:

```
idtrack-repro paper recomputed                       # results/paper/recomputed.tsv from the records, the notes and the list
idtrack-repro paper recomputed --check               # the stored table against them; prints the counts
idtrack-repro paper recomputed --to <manuscript>     # and <manuscript>/generated/recomputed.tex and recomputed.json
```

`--check` names a key of the list that no record holds or that one holds twice, a stated value that is not the one the paper prints, a difference without its size, a key not recomputed without its reason, and a stored table that is not the text the command writes; `paper check` and `idtrack-repro check` (its section `paper`) run the same check. `--to` writes the counts the Methods print (`\recval{name}` in the manuscript, from `\setrecval{name}{text}`): `keys`, `recomputed`, `agree`, `differ`, `not_recomputed`, and of the split check `split_experiments`, `split_files`, `split_rows`, `split_differ` and `split_both`. They are not stated numbers and are not on the list.
