# Experiment `joins`, part A: what a join of two releases loses and swaps

For every pair of releases R1 < R2 of one organism: how many genes of R1's gene list a join with R2's list keeps, loses and puts in a wrong row, route by route, each loss in one class; and the swap counted from the two lists alone, with no tool and no history table. The tables read and the definitions shared with experiment `record` (the record's tiers, the name classes, the biotype groups, how studied a gene is, the fold) are in [record](record.md).

## The lists

A release's list is the genes of its GTF on the primary assembly (`all`; the primary assembly as [record](record.md) defines it), written as the gene id without version and the gene's name; or the same restricted by the **vendor filter** (`vendor`): the biotypes the single-cell vendor's reference tool keeps (`history.VENDOR_KEEP`: protein-coding, the long non-coding biotypes of each era, IG and TR genes and their segment pseudogenes). The vendor's 2024 references also drop readthrough genes by a transcript tag that the gene tables do not carry; that part of the filter is not applied.

## The truth

The right partners of a gene a of R1 in R2's list are the genes of the list that the gene-level record carries a to (a itself if R2 still lists its id), else those the transcript- and translation-level record carries a's transcripts and translations to (classes marked `_t2`). Where neither names a partner, a gene a route puts in a's row is judged by place (the gene's place at R1 on its strand, across assemblies through the chain files): `matched_same_place`, `swapped_by_place`, `matched_undecided` (no chain). Judgements by place are not independent of inference by place and stay in these classes, apart from the record's.

## The routes

| route | M(a), the genes of R2's list put in a's row |
| --- | --- |
| `id` | the same gene id |
| `vid` | the same id and version (where both GTFs carry versions) |
| `symbol` | every gene of R2's list with a's name |
| `upd_hgnchelper`, `upd_limma` | both lists' names replaced by the updater's symbol where it gives one (HGNChelper's `checkGeneSymbols` for human and mouse; limma's `alias2SymbolTable` with the organism's org package), then joined by equal strings (`updaters.py`, `updaters.R`, offline, in the environment of `environments/g_r.yml`) |
| `release_aware` | the list read at its own release, joined by gene id, and the gene-level record walked to R2 (the benchmark's walk): the release-aware baseline |
| `hybrid` | by id; where a's id is not in R2's list, by a's exact name among the genes of R2's list whose ids are not in R1's list |
| `recipe` | the two-line recipe: by id; where a's id is not in R2's list, by the updater's symbol (HGNChelper's where the organism has it, else limma's), else by the exact name |
| `idtrack` | IDTrack's best answer with inferred links allowed, read at R1 (`record/answers.py`), where the pair was asked |
| `idtrack_recorded` | IDTrack's best answer with recorded links only, where asked |

One rule scores every answer: an answer (one gene, or several in a tie or a split) is `kept` when every gene in it is a right partner, `kept_with_others` when it holds a right partner and a wrong gene, `swapped` when it holds none although the record names one; a route that gives no gene loses a, in one class: `lost_left_out_by_filter` (the record carries a to a gene of R2 the filter leaves out), `lost_renamed` (a's id is in R2's list and the route missed it), `lost_no_symbol` (as before, a has no name), `lost_other_version` (route `vid`), `lost_replaced`, `lost_replaced_t2` (the record names a partner the route missed), `lost_retired_gene_there`, `lost_retired_no_gene_there`, `lost_retired_undecided` (no recorded successor; a primary gene of R2 at a's place, none, or place not comparable). `new`: the genes of R2's list that no gene of R1's list reaches by either tier. `restored`: a route's kept genes whose id is not in R2's list. `harm`: the genes a route puts in a wrong row.

## The swap from the lists alone

For a pair of lists: the names written in both under disjoint sets of gene ids, split by whether an older id is still in the newer list with another name (`old_id_present_other_name`: the name moved while the gene stayed, a provable swap), still there without a name (`old_id_present_unnamed`), or absent (`old_id_absent`); by the name's class and the older gene's biotype. No tool and no history table enters this count. For the pairs among the releases behind the vendor's references (75, 84, 93, 98, 110) and the target release, every such name is listed with what the record says of it (`lists_alone_symbols.tsv.gz`).

The count is a step of its own (`lists_alone`, `alone.py`): it reads no answer of IDTrack and waits for no step that does, so its two files are independent of IDTrack by declaration ([fold](../fold.md): `exercise.independent_patterns`) and carry no version label. They list the names of every half, each with the fold of its lineage (`fold`); no row holds an answer of IDTrack.

## Strata

`all:all`; `names:<class>`; `studied:<top1000|top5000|pubs_gt100>`; `region:<primary|par_x|par_y>`; `fold:<open|sealed|both>`, the halves of the fold ([fold](../fold.md), `fold.halves`, by the lineage's unit as [record](record.md) draws it): the open half, the sealed half without the lineages on the list of what was seen before the freeze, and both together; each for all genes and for protein-coding genes (`gene_set`); the vendor's list only for `all:all` and the halves. Every row carries the stratum's lineages (`units`) and, on the sealed half and both, the lineages left out as seen (`left_out`).

Every route is written on every half. One route is composed ([the fold](../fold.md#which-half-each-stated-number-reads), point 3; `pairs.ROUTE_SOURCES`): `recipe`, by id, else by the updater's symbol (two sources); `hybrid` reads R2's list by id, else by the exact name, one source. The rows of IDTrack's routes and of `recipe` of a half held out (the sealed half and both, and every half of an organism on which nothing was developed: `fold.held_out`) and of every stratum that is not a half (those mix both halves) are written into `pairs_sealed.tsv.gz`, which no table publishes until the fold is opened ([the sealed half](../reproduce.md#the-sealed-half)); `pairs.tsv.gz` holds every other row: IDTrack's routes and `recipe` on `fold:open`, every other route on every stratum. The statements read back from these tables (`record`'s step `facts`) read every route on the stratum of its half and are written per half, IDTrack's rows of the halves held out in sealed twins ([record](record.md#the-halves)).

## Reproduce

`idtrack-repro experiments submit joins` makes every step below ([Reproducing the paper](../reproduce.md)); its steps:

<!-- steps: joins (generated by `idtrack-repro experiments plan --markdown`; do not edit) -->
| step | what | command | writes | after | cores, memory, time limit | needs |
|---|---|---|---|---|---|---|
| updaters | every name of the organism's genes asked of HGNChelper and limma, offline | `python -m idtrack_reproducibility.experiments.joins.updaters --organism {organism} --rscript {rscript}` (per organism: homo_sapiens, mus_musculus, sus_scrofa, macaca_mulatta, macaca_fascicularis) | `{organism}/updaters.tsv.gz`, `{organism}/updaters.json` | `record:lineages` | 1, 1.5 GB, 0.5 h |  |
| lists_alone | the swap counted from the two lists alone (no answer of IDTrack) | `python -m idtrack_reproducibility.experiments.joins.alone --organism {organism}` (per organism: homo_sapiens, mus_musculus, sus_scrofa, macaca_mulatta, macaca_fascicularis) | `{organism}/lists_alone.tsv.gz`, `{organism}/lists_alone_symbols.tsv.gz` | `record:lineages` | 1, 10 GB, 2.5 h |  |
| pairs | every pair of releases joined by ten routes | `python -m idtrack_reproducibility.experiments.joins.pairs --organism {organism} --label {label}` (per organism: homo_sapiens, mus_musculus, sus_scrofa, macaca_mulatta, macaca_fascicularis) | `{organism}/{label}/pairs.tsv.gz`, `{organism}/{label}/lines.tsv.gz`, `{organism}/{label}/pairs_sealed.tsv.gz`, `{organism}/{label}/run.json` | `updaters`, `record:answers`, `record:fetch` | 1, 27 GB, 4 h | IDTrack |
<!-- end of steps -->

`pairs` writes `<experiments>/joins/<organism>/<label>/`: `pairs.tsv.gz` (one row per pair, list, gene set, stratum and route: every class, `restored`, `harm`, `new`, the sizes of both lists, the distance in releases and years, whether the assembly changes, the stratum's lineages and those left out as seen; IDTrack's routes on `fold:open` only), `pairs_sealed.tsv.gz` (IDTrack's routes on the other strata), `lines.tsv.gz` (one line per gene of R1's list for the pairs among 75, 84, 93, 98, 110 and the target release and every pair to the target release: the truth's tier and genes, and each route's class and answer, `=` for the gene's own id); `lists_alone` writes `<experiments>/joins/<organism>/lists_alone.tsv.gz` and `lists_alone_symbols.tsv.gz`; `updaters` writes `<experiments>/joins/<organism>/updaters.tsv.gz` with `updaters.json` (the packages' versions). `pairs --shard i/n` makes the pairs of every n-th release R1 into files named `<name>.part<i>of<n>.tsv.gz`. The statements read back from these tables are `record`'s step `facts` (`facts_<label>_joins_*.tsv`). The numbers of the run (IDTrack 0.2.0 with its graphs to release 116, label `0.2.0`; the run publishes `facts_0.2.0_joins_table.tsv` and `facts_0.2.0_joins_safety.tsv` in `results/experiments/record/<organism>/`, and not the table of the lists alone, `facts_<label>_joins_alone.tsv`):

| number | file (in `results/experiments/record/<organism>/`) | where |
| --- | --- | --- |
| human protein-coding genes, pairs within one assembly that IDTrack was asked (141), open half: a join by gene id keeps 99.02 %; by symbol 93.57 % with 0.54 % joined to the wrong gene; IDTrack keeps 98.95 % by the gene-level record, 0.22 % more by the transcript-level record and 0.18 % matched without a record at the gene's place, 0.13 % in a wrong row | `facts_<label>_joins_table.tsv` | `basis` paired, `list` all, `assembly_change` 0, `gene_set` protein_coding, `fold` open |
| the same across a change of assembly (147 pairs): by id 92.99 %, by symbol 79.49 % with 1.35 % wrong, the release-aware walk 93.60 %, IDTrack 93.60 % + 1.01 % (transcript-level record) + 1.47 % matched without a record at the gene's place, 0.09 % wrong by the record | `facts_<label>_joins_table.tsv` | `basis` paired, `assembly_change` 1 |
