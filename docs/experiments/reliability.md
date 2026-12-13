# The reach and the reliability of IDTrack's answers

IDTrack answers by a fixed order of kinds of statement read at the target release: Ensembl's gene record, then the content (the genes that hold the gene's transcripts), then the identical place, then, where every kind is silent, a link through an identifier two genes carried. Every answer says which kind decided it (`decided_by`), how many independent origins agree (`agreement`), the relation of the two releases' assemblies and whether a fork lies among its evidence; together these are the answer's class. This experiment (`idtrack_reproducibility.experiments.reliability`) measures, for one tree of IDTrack, how many identifiers each kind answers where the kinds above it are silent (the reach), and how often each class of answer names the right gene by every truth that may judge it (the reliability), so that a user reads beside an answer how far its class can be trusted.

## The units

The units are those of the [contests experiment](contests.md)'s reference under the same label: every retired gene id of the graph, read at its last release and asked to the snapshot, and every listed gene id read at a release from which the molecules' or the expression's truth reads to a target and whose key that truth holds. Each is asked once, as IDTrack answers by default (`engine_answers.py`): the answer's genes (the best targets), whether it is a tie, the kind that decided it, the agreement, the relation of the assemblies, the fork, the class. The reference's statements are the contests experiment's own reading of the graph; the answers are the tree's.

## The reach

`<label>/tables/reach.tsv`: per organism, set of units, relation of the assemblies (one assembly, through a chain, no chain) and half of the fold (`half`), the units, how many each kind answers (`same_release`, `record`, `content`, `place`, `shared_identifier`), how many end in a tie of several genes, and how many get no answer. The reach reads no truth, but each of its counts is a count of IDTrack's answers, so it is written for the three halves as every summary of IDTrack is ([the fold](../fold.md)). The halves are split by `fold.halves` on the unit of the truths that judge the set: the sequence experiment's lineage for retired ids (as the contests' table of sizes), the gene id for listed ids (the unit of the molecules' truth and of the expression's alike; a listed id is sealed where either truth's table seals it). The sealed half and both leave out the units on the list of what was seen of those truths' experiments (`left_out_seen`); each cell carries its distinct units (`judged_units`: a lineage may hold several retired ids) and the ids to which no truth gives a unit (`no_unit`; in the exercise `split`, an id that any of the truths withholds lies in no half). The experiment compares no route: every count is of IDTrack's answers ([the fold](../fold.md#which-half-each-stated-number-reads), point 3). The open half lies in the published table; the sealed half and both lie in its twin `<label>/tables/reach_sealed.tsv`, declared sealed and unpublished until the fold is opened.

## The reliability

`<label>/tables/reliability.tsv` per class of answer (what decided it, the agreement, the relation, the fork) and `<label>/tables/reliability_by_kind.tsv` per kind and relation: for each truth that the contests' matrix allows for what decided the answer and each half of that truth (`half`: the open half, the sealed half and both; the fold applied when the truth is read, the halves split by `fold.halves` on the truth's own unit, the sealed half and both without the units on the list of what was seen of the truth's experiment, counted as `left_out_seen`), the units, the judged units (whose truth names one gene; `judged`, and the distinct units `judged_units`), the expected share right by the one scoring rule (an answer of *k* genes scores 1/*k* where the truth's gene is among them), its Wilson 95 % interval, an interval by a bootstrap over lineages (`lineage_low`, `lineage_high`) and one by a bootstrap over the truth's own unit (`truth_unit_low`, `truth_unit_high`: the committee's identifier for the committees' truth, so that the rows of one committee identifier are drawn together; the gene for molecules and expression; the truth's lineage for the sequence), each seeded, and the integer count of units answered with exactly the truth's gene and no other (`right_exact`). A cell under 30 judged units is printed and marked, and is stated as its count (`right_exact` of `judged`). The truths are those of the contests: sequence and the committees for retired ids, recounted molecules and the expression compendium for listed ids, each with the contests' rules (the committees' named duplicates; one unit per gene at its earliest release read for molecules and expression). The open half lies in the two published tables; the sealed half and both lie in their twins `<label>/tables/reliability_sealed.tsv` and `<label>/tables/reliability_by_kind_sealed.tsv`, declared sealed and unpublished until the fold is opened. A half has a row of a cell only where it holds an answer of the cell or leaves a unit of it out as seen, so that no class of answer on the sealed half alone gives the open half a row; the answers of a cell to which the truth gives no unit lie in no half, and their number (`no_unit`) is written in the twins' rows alone. Every unit is asked on both halves (`engine_answers.py`); nothing of the answers on the sealed half is printed.

**What may judge which class.** An answer decided by the record, by its own release's table or by a tie (whose genes the record or the content named first) is of Ensembl's mapping: every truth judges it. An answer decided by the identical place is not judged by sequence or molecules within one assembly, and through a chain sequence judges it as agreement only, so the table leaves it out there. An answer through a shared identifier is judged as keys through a committee's record: never by the committees, since the identifier may be the committee's own.

**What the contests showed already.** Where the record is silent, content names the right gene by sequence for 83 to 86 % of the retired ids whose assemblies no chain joins (224 of 269 cynomolgus, 416 of 491 rhesus, 471 of 546 pig ids on the graphs of format 7; with a chain or on one assembly 93 to 100 % in the classes of place other than `apart`: [the contests](contests.md), "Content where the record is silent, by the place of content's gene"). The class of an answer decided by content with no chain carries that share wherever a user reads its reliability.

## The numbers of the run

The run of record: IDTrack 0.2.0 with its graphs to Ensembl release 116 (label `0.2.0`; the reference is the contests' run under the same label). Its published tables are `results/experiments/reliability/0.2.0/tables/` (the open half, printed here) and their twins `results/experiments/sealed/reliability/0.2.0/tables/` (the sealed half and both). Shares are expected shares right by the one scoring rule, with Wilson's 95 % interval; the interval by lineage is in the files beside it.

**The reach** (`tables/reach.tsv`, the open half; the units answered by each kind where the kinds above it are silent; no unit is answered by its own release's table, `same_release`, in any cell):

| organism | set | relation | units | record | content | place | shared identifier | tie | no answer |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| human | retired | one assembly | 3,604 | 613 | 574 | 49 | 178 | 41 | 2,149 |
| human | retired | through a chain | 16,002 | 1,110 | 726 | 2,233 | 1,358 | 477 | 10,098 |
| human | listed | one assembly | 148,426 | 146,603 | 510 | 7 | 48 | 884 | 374 |
| human | listed | through a chain | 10,802 | 10,343 | 136 | 6 | 65 | 26 | 226 |
| mouse | retired | one assembly | 587 | 232 | 0 | 1 | 14 | 13 | 327 |
| mouse | retired | through a chain | 7,455 | 329 | 472 | 1,410 | 1,299 | 1,627 | 2,318 |
| mouse | listed | one assembly | 35,349 | 35,291 | 0 | 0 | 0 | 38 | 20 |
| mouse | listed | through a chain | 33,265 | 33,052 | 28 | 50 | 35 | 12 | 88 |
| pig | retired | one assembly | 6,447 | 98 | 208 | 107 | 319 | 761 | 4,954 |
| pig | retired | no chain | 7,609 | 540 | 604 | 0 | 1,985 | 1,060 | 3,420 |
| rhesus | retired | no chain | 12,016 | 142 | 688 | 0 | 1,484 | 853 | 8,849 |
| cynomolgus | retired | no chain | 4,772 | 50 | 421 | 0 | 425 | 442 | 3,434 |

The sealed half and both lie in the twin `reach_sealed.tsv`; this document prints the open half's reach alone.

**The reliability by kind** (`tables/reliability_by_kind.tsv`; cells of at least 30 judged units):

| what decided | relation | human | mouse | pig, rhesus, cynomolgus |
| --- | --- | --- | --- | --- |
| the record | one assembly | sequence 516 of 519; committees 60 of 61; molecules 99.7 %, expression 99.8 % (12,911 judged) | sequence 227 of 228; molecules 99.8 % | pig, sequence 31 of 63 |
| the record | through a chain | sequence 65 of 88 (63.8 to 81.9); committees 39 of 51; molecules 99.0 % (9,721) | sequence 123 of 222 (48.8 to 61.8); committees 73 of 134; molecules 99.6 % | |
| the record | no chain | | | pig 445 of 496; rhesus 56 of 93 |
| content | one assembly | sequence 504 of 508; committees 171 of 175; molecules 122 of 122 | | pig 149 of 151 |
| content | through a chain | sequence 553 of 567; committees 192 of 213 (85.4 to 93.5); molecules 119 of 119 | sequence 404 of 408; committees 170 of 177 | |
| content | no chain | | | pig 475 of 551 (83.1 to 88.8); rhesus 416 of 491; cynomolgus 224 of 269 |
| the identical place | through a chain | committees 398 of 413 (94.1 to 97.8) | committees 105 of 108 | |
| a shared identifier | one assembly | sequence 74 of 78 | | pig 172 of 175 |
| a shared identifier | through a chain | sequence 830 of 882; molecules 47 of 50 | sequence 747 of 759 | |
| a shared identifier | no chain | | | pig 1,764 of 1,814; rhesus 1,114 of 1,133; cynomolgus 213 of 214 |
| a tie | one assembly | molecules 50.0 % (expected, 1/k) | | pig 23.3 % |
| a tie | through a chain | sequence 26.8 %, committees 29.4 % (expected, 1/k) | sequence 24.7 %, committees 24.2 % | |
| a tie | no chain | | | pig 18.5 %, rhesus 20.6 %, cynomolgus 24.5 % |

An answer decided by the record through a chain or with no chain is the weakest of the single answers (human 64 to 82 %, mouse 49 to 62 % by sequence; rhesus 50 to 70 %), where the record's one successor crosses an assembly; within one assembly it is right for 98 to 100 % in human and mouse, and for 31 of 63 pig ids. Content with no chain is right for 86.2 % in pig (83.1 to 88.8), 84.7 % in rhesus (81.3 to 87.6) and 83.3 % in cynomolgus (78.4 to 87.3) (the contests' finding above); content within one assembly or through a chain, the identical place through a chain and a shared identifier where nothing else speaks are right for 90 to 100 %. A tie is worth its expected share and no more. Per class (`tables/reliability.tsv`) 141 of 210 cells hold under 30 judged lines and are marked (`note`); 145 hold under 30 judged units (`judged_units`).

## Reproduce

<!-- steps: reliability (generated by `idtrack-repro experiments plan --markdown`; do not edit) -->
| step | what | command | writes | after | cores, memory, time limit | needs |
|---|---|---|---|---|---|---|
| answers | the tree's answer for every unit of the contests' reference, with what decided it | `python -m idtrack_reproducibility.experiments.reliability.engine_answers --organism {organism} --graph {graph} --label {label} --reference-label {label} --molecules {experiments}/recount/truth --expression {experiments}/expression_twice/score/truth.tsv --idtrack-path {idtrack_path}` (per organism: homo_sapiens, mus_musculus, macaca_fascicularis, macaca_mulatta, sus_scrofa) | `{label}/answers/{organism}.tsv.gz`, `{label}/answers/{organism}.json` | `contests:reference`, `recount:truth_pbmc_1k_v3`, `recount:truth_500_PBMC_3p_LT_Chromium_X`, `recount:truth_pbmc3k`, `recount:truth_pbmc_10k_v3`, `recount:truth_human_brain_3k`, `recount:truth_neuron_1k_v3`, `recount:truth_heart_1k_v3`, `recount:truth_10k_PBMC_3p_nextgem_Chromium_X`, `recount:truth_5k_pbmc_v3`, `recount:truth_pbmc_10k_protein_v3`, `recount:truth_5k_pbmc_protein_v3_nextgem` | 1, 12 GB, 1 h | IDTrack |
| tables | the reach of each kind of statement and the reliability of each class of answer | `python -m idtrack_reproducibility.experiments.reliability.tables --label {label} --reference-label {label} --organism homo_sapiens --organism mus_musculus --organism macaca_fascicularis --organism macaca_mulatta --organism sus_scrofa --sequence {experiments}/sequence/products/full --committees {experiments}/authority_record/tables --molecules {experiments}/recount/truth --expression {experiments}/expression_twice/score/truth.tsv` | `{label}/tables/reach.tsv`, `{label}/tables/reliability.tsv`, `{label}/tables/reliability_by_kind.tsv`, `{label}/tables/reach_sealed.tsv`, `{label}/tables/reliability_sealed.tsv`, `{label}/tables/reliability_by_kind_sealed.tsv` | `answers`, `sequence:evaluate`, `authority_record:ensembl_ids`, `expression_twice:score`, `recount:truth_pbmc_1k_v3`, `recount:truth_500_PBMC_3p_LT_Chromium_X`, `recount:truth_pbmc3k`, `recount:truth_pbmc_10k_v3`, `recount:truth_human_brain_3k`, `recount:truth_neuron_1k_v3`, `recount:truth_heart_1k_v3`, `recount:truth_10k_PBMC_3p_nextgem_Chromium_X`, `recount:truth_5k_pbmc_v3`, `recount:truth_pbmc_10k_protein_v3`, `recount:truth_5k_pbmc_protein_v3_nextgem` | 1, 32 GB, 1 h | IDTrack |
<!-- end of steps -->
