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

For a pair of lists: the names written in both under disjoint sets of gene ids, split by whether an older id is still in the newer list with another name (`old_id_present_other_name`: the name moved while the gene stayed, a provable swap), still there without a name (`old_id_present_unnamed`), or absent (`old_id_absent`); by the name's class and the older gene's biotype. No tool and no history table enters this count. For the pairs among the releases behind the vendor's references (75, 84, 93, 98, 110) and 115, every such name is listed with what the record says of it (`lists_alone_symbols.tsv.gz`).

## Strata

`all:all`; `names:<class>`; `studied:<top1000|top5000|pubs_gt100>`; `region:<primary|par_x|par_y>`; `fold:<open|sealed>`; each for all genes and for protein-coding genes (`gene_set`); the vendor's list only for `all:all` and the fold. IDTrack's rates are read on `fold:open` only.

## Running it

```
python -m idtrack_reproducibility.experiments.joins.updaters --organism <o> --rscript <Rscript of environments/g_r.yml>
python -m idtrack_reproducibility.experiments.joins.pairs --organism <o> [--answers idtrack-<version>] [--only <releases>]
```

or `record.all --steps joins` with the other steps of `record`. It writes `experiments/joins/<organism>/`: `pairs.tsv.gz` (one row per pair, list, gene set, stratum and route: every class, `restored`, `harm`, `new`, the sizes of both lists, the distance in releases and years, whether the assembly changes), `lines.tsv.gz` (one line per gene of R1's list for the pairs among 75, 84, 93, 98, 110 and 115 and every pair to 115: the truth's tier and genes, and each route's class and answer, `=` for the gene's own id), `lists_alone.tsv.gz`, `lists_alone_symbols.tsv.gz`, `updaters.tsv.gz` with `updaters.json` (the packages' versions), `run.json`.
