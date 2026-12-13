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
- **Its own reading of the stored data.** The scripts read the data root and this repository's published tables by their own means: they draw each unit's half again from the salted hash, walk Ensembl's `stable_id_event` by their own union-find, judge every route's answer against the truth by their own rule as the experiments' documents state it, and resample with their own bootstrap and seeds. Some steps go below what the experiments stored: the recount's truth tables are rebuilt from the molecules of all nine human libraries, and IDTrack 0.2.0 itself is asked again on the released human graph for the questions of two experiments: every identifier the recount converts (58,395 from release 93 and 63,677 from release 75, of which none is answered otherwise than the stored answers say) and the older list of the opening instance, dated and converted to 116.
- **What it takes as given.** It does not rerun the instruments' heavy steps (the alignments of the sequence instrument, the reads counted into molecules, the expression fingerprints) nor fetch anything again: it reads their stored outputs. Each group's record says, key by key, what was rebuilt and what was read as stored.
- **What has no script.** A few values were read or counted from a stored table by hand, without a script; their row of the table says so in its column `script` ("no script kept"), and the record's column `how` says what was read. In the group `record` some keys' last arithmetic (a median, a sum of rows, the rule that sorts the organisms into those that hold and fail) was done by hand on the outputs of the scripts named; in `crossmodal`, `usecases` and `survey` the last script types part of the values it writes into the table, as they were read from the outputs of the scripts before it ([what a run reproduces](#what-a-run-reproduces) says how these were checked).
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

Of the 731 numbers, **710 were recomputed: 706 agree and 4 differ; 21 were not recomputed.** A row says `agrees` only where the scripts of `recomputation/`, run, give the value, or read it from a stored table as its row says.

### The four differences

| key | stated | recomputed | the difference |
| --- | --- | --- | --- |
| `uc_models.classifier_idtrack_back_share` | 6,032 of 6,433 (both halves: 14,980 of 15,693) | 6,031 of 6,433 (both halves: 14,979 of 15,693) | one feature: the recomputation counts a model's absent feature as reached only where the portal's pinned table holds the gene IDTrack answers, the experiment where it holds that gene's name; for one feature (`AC142391.3` of the model `Human_IPF_Lung`) the pinned table gives the name to another gene |
| `organisms.rattus_norvegicus.gate1_specificity` | 0.985 (stored 0.9845) | 0.9842 (prints 0.984) | 3 in the fourth decimal: the recomputation counts fewer judged hard negatives, as if the stored table kept the controls of several copies in the denominator; gate 1 (at least 0.98) holds either way |
| `organisms.danio_rerio.gate1_specificity` | 0.987 (stored 0.9866) | 0.9865 (prints 0.987) | 1 in the fourth decimal, by the same cause; the gate holds either way |
| `vocabularies.mixed_union_share` | 99.98% (25,401 of 25,405 ids, releases 74 and 99) | 100.00% (25,405 of 25,405, releases 74 and 103) | the key is the share of Geneformer's first vocabulary (its gene ids, every sequence) that the best union of two releases holds; the stored table's pair is not the best: four ids first present at releases 101 to 103 lie at neither 74 nor 99, and 74 with 103 holds every id |

None changes a sentence of the paper. The list of stated numbers was closed before the recomputation, so the fourth is printed as stated, as the share of the vocabulary's ids that one union of two releases holds, and the paper says that another pair holds every id; the class of the vocabulary (no single release holds it, two do) stays.

### The twenty-one not recomputed

| keys | why |
| --- | --- |
| `uc_models.classifier_idtrack_minus_archives`, `_minus_release`, `_minus_updater` | the list prints no number: each is a paired difference over 23 held-out models, under the small rule of 30 judged units; the recomputation's value stands in its record for reference |
| `engine.kept_id_moved` | it rests on the recount's truth by molecules, which was not rebuilt for it; its arithmetic (23.5 of 48 and Wilson's interval on it) was checked |
| `crossmodal.legacy_ncbi_later_gene`, `crossmodal.legacy_ncbi_no_gene` | NCBI's reasons for the legacy matrix's rows that it answers with no gene of the target need NCBI's gene history and Ensembl's gene tables of releases 103 to 116, which were not read; the reasons' sum over the 20,531 rows and the 19,621 rows answered were checked |
| `uc_lists.instance_names_alone_pairs`, `uc_lists.instance_names_alone_same_gene_read` | the rule that pairs the opening instance's top rows as one gene under two names was not rebuilt |
| the ten readings of Figure 1a by IDTrack (`fig1.a.join.another`, `.meet`, `.not_judged`; `fig1.a.kind.another_id`, `.inferred`, `.none`; `fig1.a.read.gene`, `.inferred`, `.none`, `.record`) | IDTrack's readings of the open half of the opening instance were not asked again; the stored counts were checked for consistency only (327 rows without a partner: 190 read to a gene, 87 to none, 50 undecided) |
| `vocabularies.counts_back_later`, `vocabularies.counts_back_old` | the share of counts a reading gives back needs the walk's answers on the datasets' rows, which were not rebuilt; the value was read from the stored table |
| `sequence.tier2_right_range_share` | the second tier's successors of the retired ids across a change of assembly, and the instrument's judged ids that are its denominator, are not a column of the per-line tables the scripts write; the original run reconstructed the denominator by hand, and no stored script gives it |

The words of each reason are `recomputation/notes.tsv`, which `paper recomputed` reads.

## The check of the split

`recomputation/fold/split_check.py` draws every unit's half again from the salted hash (`SHA-256("idtrack-fold-2026-11-30:" + unit)`, the first eight hexadecimal digits odd for the held-out half; a pair or a group held out when any member is) in every stored record of the run that carries a unit, compares it with the half written in the record, counts the units that lie in both halves, and for the units that are lineages builds Ensembl 115's gene-level lineages by its own union-find and compares each gene id's unit with them. Its summary, one row per experiment, is `recomputation/records/split.tsv` (files read whole, files that carry a half but no unit column, rows, rows whose half differs from the hash, units in each half and in both). Over the 17 experiments it reads 3,569 files whole, 117,848,089 rows: no row's half differs from the hash and no unit lies in both halves. Three files of one row each carry a half and no unit column (one of the contests, two of the vocabularies) and are counted apart. Each experiment's unit is the one [the fold's document](fold.md#the-unit-of-each-experiment) gives: the association papers' bare PubMed id, and for the genes measured twice the earlier table's gene id of each row.

## What a run reproduces

The records are the original run's tables, but for the survey's, which is the table of its last run (below), and the row of `sequence.tier2_right_range_share`, which no stored script gives (not recomputed). Each group's scripts were then run once more from this repository, by `recomputation/run.py`, one job per group, and every output was compared with the original run's:

| group | steps | time, peak memory | what the run gives again |
| --- | --- | --- | --- |
| `fold` | 3 | 22 min, 1.6 GB | the halves' table byte for byte, the ten verdicts of the scorecard, and the check of the split (below) |
| `tools` | 11 | 8 min, 3.5 GB | every output of every script byte for byte, and the table |
| `crossmodal` | 21 | 9 min, 6.2 GB | every output byte for byte (two compressed files identical in content), and the table |
| `usecases` | 11 | 8 min, 3.7 GB | every output identical in content, and the table |
| `record` | 17 | 12 min, more than 2 GB (one step, `agree.py`; 8 GB is enough) | its 54 outputs, identical in content (one in another order of rows); the group has no script that assembles its table |
| `recount` | 63 | 32 min, 3.3 GB | its 117 outputs identical but for wall-clock times (none of IDTrack 0.2.0's 122,072 answers differs from the stored ones), and the table |
| `survey` | 16 | 30 min, 2.7 GB | every output identical but one: the census on its own re-dating repeats every count and gives seven ends of bootstrap intervals a little apart from the original's (0.7931 against 0.7923, for one), which no key reads; and the table, but for five rows that its scripts now compute (below) |

A run's table is compared with its record on the columns that carry content (key, stated value, recomputed value, verdict); the descriptions (`how`, `script`) of the records were reworded after the original run and are reported, not required to be equal. Where the last script types values into the table rather than reading them (`crossmodal`, `usecases`, `survey`), and for `record`, which has no such script, each typed value was compared with the outputs of the run, and every one is carried by them.

### Five rows of the survey that its scripts now compute

The original run's record of the survey held five values that its stored scripts did not give. The scripts now compute each as its key defines, the table reads the value from their outputs, and its verdict is the comparison with the stated raw value; the record of the survey is the table this run writes:

| key | stated | what the scripts compute now | verdict |
| --- | --- | --- | --- |
| `vocabularies.mixed_best_share` | 94.9% (raw 0.948829) | `vocab.py` dates every list read by gene id on both bases the experiment's document defines, every sequence and the primary assembly alone; on every sequence, the basis the key reads, the best release holds 24,105 of Geneformer's 25,405 ids: 0.948829 (on the primary assembly 0.902893) | agrees |
| `vocabularies.mixed_union_share` | 99.98% (raw 0.999843) | on every sequence, the best union of two releases holds 25,405 of 25,405 ids (releases 74 and 103): 1.000000 | differs (above) |
| `survey.not_dated_lists` | 4,261 | `census.py` counts the lists the dating by overlap wrote no row for, by cause: 4,261 (an organism without gene tables 2,541; NCBI's catalogue 828; no organism 617; FlyBase's 218; unreadable 26; WormBase's 24; RefSeq's 7), each class equal to the census's own; 65 lists have a row in which no id and no symbol is found at any release, and the census counts them among the dated lists that are not whole | agrees |
| `vocabularies.counts_missed_later` | 1.5–14.2% (raw 0.015119 to 0.141459) | `vocab_inputs.py` gives each model's share of dropped counts by its own rule (an exact symbol; UCE's ignoring letter case): 0.015119 to 0.141459 over the two later datasets; the printed range rounds its ends outwards | agrees |
| `vocabularies.counts_missed_old` | 3.5–8.0% (raw 0.035299 to 0.079784) | the same on the dataset of 2016: 0.035299 to 0.079784 | agrees |

### What was read by hand

The values whose row names no script ("no script kept", "inline", "read") were read by hand from stored tables of the data root, as the row's description says: in `crossmodal`, the array samples, five datings and the count of derived results; in `usecases`, the census counts of the portal's case, the control rows of the association papers, the portal's molecules and markers, the lncRNA's case papers and reused primers; in `survey`, the rows, join and crossing of Figure 1a's opening case; in `record`, the symbols passed between lineages and the studied genes with two symbols; and the two constants read (`contests.bar`, `uc_lists.instance_top`). In the group `record`, the last arithmetic of some keys (the second tier's shares, the stricter row's interval, the organisms' tally, the joins' medians and pooled shares, the sum of rebuilt successions, the count by place of the fates of release 48) was done by hand on the outputs of the scripts named, and each was read again from the run's outputs and found equal. The joins' per-pair check runs the five pairs whose output the original run kept, where its record names seven.

## How to run it

The scripts run from a checkout of this repository with the configuration that names the data root (README, "Configuration"); they write only into the folder given:

```
python recomputation/run.py <group> [<group> ...] --out <folder>     # or: all
python recomputation/run.py --list                                   # every group's steps
idtrack-repro paper recomputed --run <group> --out <folder>          # the same, from the command line
```

Each group's `steps.tsv` names its scripts in order, each with the environment it runs in, named by its file under `environments/`: `tree_71690ab` (`environments/tree_71690ab.yml`: numpy, pandas, pyarrow, scipy), the Python of the benchmark machinery's jobs (the configuration's `[jobs] python`), for every step but two, and `tree_f37b9dd` (`environments/tree_f37b9dd.yml`, IDTrack 0.2.0 installed), the Python of the experiments' IDTrack (`[experiments.python] idtrack`), for the two steps that ask IDTrack again on the released human graph. Any other name of `environments/` is looked up in `[experiments.python]`; a name that is not an environment file stops the run. Every script opens with what it reads from the data root and from this repository and what it writes. A group whose last step writes `recomputed.tsv` has it compared with the record (`recomputation/records/<group>.tsv`) on key, stated value, recomputed value and verdict, and the rows that differ are written beside it. The groups take from 8 to 32 minutes and at most about 6 GB of memory each (the table above); run them as jobs.

The table and its counts:

```
idtrack-repro paper recomputed                       # results/paper/recomputed.tsv from the records, the notes and the list
idtrack-repro paper recomputed --check               # the stored table against them; prints the counts
idtrack-repro paper recomputed --to <manuscript>     # and <manuscript>/generated/recomputed.tex and recomputed.json
```

`--check` names a key of the list that no record holds or that one holds twice, a stated value that is not the one the paper prints, a difference without its size, a key not recomputed without its reason, and a stored table that is not the text the command writes; `paper check` and `idtrack-repro check` (its section `paper`) run the same check. `--to` writes the counts the Methods print (`\recval{name}` in the manuscript, from `\setrecval{name}{text}`): `keys`, `recomputed`, `agree`, `differ`, `not_recomputed`, and of the split check `split_experiments`, `split_files`, `split_rows`, `split_differ` and `split_both`. They are not stated numbers and are not on the list.
