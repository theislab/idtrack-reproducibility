# Experiment `uc_models`: frozen classifiers and model tutorials on data of another release

A model trained on single-cell data keeps the gene list of the release it was trained at: a cell-type classifier its features, a foundation model its vocabulary. Data counted at another release name some of the same genes otherwise, and each model matches the data's genes to its own by a fixed rule (an exact name, an exact id, a dictionary of the model's own). This experiment measures, on public models and public data, what each model's own rule leaves out, what the careful routes a person can take and IDTrack restore, and what that changes in the task's own currency: the cell types a classifier assigns, the genes and perturbation targets a foundation model's tutorial feeds as padding, the tokens an id-keyed model reads.

The code is `idtrack_reproducibility.experiments.uc_models` (`python -m idtrack_reproducibility.experiments.uc_models.<step>`); its tests are `tests/test_experiment_uc_models.py`; the classifier's steps run in `environments/exp_uc_models.yml`, IDTrack's answers in IDTrack's own environment, every other step in the benchmark code's environment (`environments/repro.yml`).

## The three uses

1. **A frozen classifier** (CellTypist, the most downloaded cell-type classifier). (a) Every model of its public registry against the gene names of the largest portal's current pinned gene table (CELLxGENE schema 7.0: GENCODE 48, Ensembl 114), the names a dataset downloaded from the portal carries: per model, the features absent as strings and their share of the model's weight (the sum over cell types of the absolute coefficients), by class of the absent feature, and what each route reaches. (b) The classifier itself, with its majority voting, on public deposits of known date that carry their cells' types: the default model `Immune_All_Low` on the vendor's purified blood populations of 2016 (each library sorted for one population: the truth of its cells' type) and on public GEO deposits with their authors' labels; and on the vendor's PBMC libraries of four references, where only the labels' changes can be counted.
2. **A foundation model's own perturbation tutorial** (scGPT on the screen of Adamson et al. 2016 as GEARS distributes it). The tutorial gives each gene the token of its symbol in the model's vocabulary and `<pad>` otherwise (its cell 6, which prints "match 4399/5060"). Measured: the genes and their share of the expression fed as padding, the perturbation targets so fed and the perturbed cells whose target it is, the (condition, gene) pairs of the evaluation's 20 most changed genes per condition whose gene is padding; and what each route restores, judged by the model's own id table. GEARS's list of perturbable genes against the screen's targets is the control (a list of mixed date). No model weight is run: no fine-tuning arm is measured (it needs a GPU), and what it would add is stated, not shown.
3. **An id-keyed model fed data of another assembly** (Geneformer V2, the control). The model reads a dataset by its Ensembl ids through its own collapsing dictionary; its rank-value encoding (the tokenizer's code, reimplemented step for step, no weight run) gives each cell's 4,094 input tokens. Measured per vendor library and route: tokens fed, share of counts, cells whose input changes, cells where a new token enters the first 100 ranks, the most counted genes the tokenizer drops, and where IDTrack and the careful route (the model's own dictionary of names as a fallback) give different tokens.

## Units, the fold and the truths

The unit is the source of the questions: a deposit, by its GEO accession or the vendor's dataset name, for the uses that read a deposit's genes (the classifier on deposits, Geneformer, the tutorial's screen: `GSE90546`); a model, by its name in the registry without the file's extension, for the registry against the portal. A unit is sealed when `int(sha256("idtrack-fold-2026-11-30:" + unit)[:8], 16) % 2 == 1`. A sealed deposit is fetched and stored and read by no step; IDTrack is asked nothing of a sealed model; the routes without IDTrack are counted for every model of the registry, as the first use asks. Every table carries the unit's `fold`.

| use | truth | what it cannot decide |
| --- | --- | --- |
| registry against the portal | none for a gene: what is measured is presence by name, and each route's reach | whether a reached name is the gene the model meant (a route that reaches a name is not judged right) |
| classifier on deposits | the population a library was sorted for (`populations.tsv`: the default model's labels that name it, and its lineage), the authors' label read as lineages (`authors.tsv`) | cells whose authors' label names no immune lineage (counted apart); a sorted library is not pure |
| tutorial's screen | the model's own id table (`gene_info.csv`) read with the data's own Ensembl id: two tables IDTrack did not write | a gene whose id the model's table does not hold |
| Geneformer | the model's token ids; for a token reached through a changed id, the same name at the model's release, else the committee's record (same or different), else unverified | a token reached through a changed id whose names no committee record joins |

`populations.tsv`, `lineages.tsv` (the lineage of each of the default model's 98 labels) and `authors.tsv` (the authors' labels of the open public deposits, as lineages) are fixed before any cell is classified; their sha256 are given under "Fixed files".

## Routes

Every route answers, for each line of a list (a gene of a deposit or a model: its symbol and, where the source has one, its gene id), the vocabulary's token it feeds, or none; a tie feeds none. The routes without IDTrack (`routes.py`, `names.py`):

| route | what it does | what a person needs to know to take it |
| --- | --- | --- |
| `exact` (the model's own rule for a symbol vocabulary) | the symbol, or for an id vocabulary the id, is a token | nothing |
| `own_rule` (Geneformer) | the id upper-cased through the model's collapsing dictionary | nothing |
| `updater` | the nomenclature committee's dated record (`authority_record/tables/symbol_periods_<organism>.tsv.gz`): an approved symbol stays, a previous or withdrawn symbol that leads to one approved symbol is replaced by it, a symbol the committee does not know stays; the same on the tokens; the line feeds its updated symbol where that is a token, else the one token whose updated symbol is its own | to update both sides |
| `release_stated` | the line read in Ensembl's gene table of the release the source states (its own id, else the ids that table names by its symbol), Ensembl's gene-level record walked from that release to the vocabulary's release (every successor kept), the token of the id there (the vocabulary's release's names; a model's own id table where it has one) | the source's release, and the archive table of both releases |
| `release_dated` | the same at the release the overlap dating of the list gives (no graph): "the release found by hand" | to date the list against every release's table |
| `release_off` | the same one release later than the dated release (one earlier at release 115) | (a release one off) |
| `release_union` | for a list of two releases: each line read at the dated release, else at the other release of the best union of two releases (the overlap dating's) | to see that the list mixes two releases |
| `release_latest` | every release's table: each line read at the latest release whose Ensembl table lists its id or names its symbol, then walked as above | every release's table (68 of them for human) |
| `two_line` | by the line's gene id in the vocabulary release's table; where the line has no id or the table does not hold it, the updater's symbol | the vocabulary's release table |
| `careful` (Geneformer) | the tokenizer's rule; where it gives no token, the symbol through the model's own dictionary of names, then its collapsing dictionary | the model's name dictionary |
| `idtrack_recorded:given`, `idtrack_inferred:given` | IDTrack from the symbol, read at the stated release (else the dated one), to the vocabulary's release, recorded links only and with inferred links | the release (or its dating) |
| `idtrack_inferred:self` | the same, read at the release IDTrack's own dating of the list gives | nothing |
| `idtrack_inferred:undated` | the same with no release given | nothing |
| `idtrack_*:given_id` | IDTrack from the line's gene id | the release |

A release's names are Ensembl's gene table of the release; from release 98 on, Ensembl's tables leave unnamed genes without a name while GENCODE's files name them by clone or accession, so a release for which the stores hold a GENCODE-named table (the vendor's 2020-A list at 98, the portal's pins at 104, 110 and 114) has those names filled in from it.

The classifier is given every route on the same footing: the deposit's counts normalised to 10,000 per cell over all its columns and log1p-transformed; the features a route feeds as columns (two columns that feed one feature summed) and the rest of each cell's counts in one column no model holds. Majority voting uses the classifier's own over-clustering of the deposit as deposited, computed once and given to every route, so that routes differ only in the features fed. The random-removal control removes, from the reference route (`release_stated`, else `release_dated`), as many fed features as exact matching feeds fewer, at random, for 20 seeds.

## Choosing the public deposits

From the survey's universe of GEO single-cell series (its snapshot of 2026-11-30, `experiments/survey/records/`): the series of human only (expression by sequencing) whose title names blood or immune cells, by year of first release from 2016 to 2025, ordered within a year by sha256("uc_models-order:" + accession), taken in that order until two per year are accepted, at most 40 listed per year. A series is accepted when its files hold a table whose name reads as cell metadata with a column that reads as a cell's type (not a sample, donor or batch) with 2 to 300 values, a matrix the readers understand (a dense table of genes and cells, the vendor's triplets per sample), and at most 1.5 GB in all (`sources.py`, `fetch.choose`). The selection reads a candidate's metadata header and value counts in both halves; nothing else of a sealed deposit is read. `derived/geo/frame.tsv` lists every candidate with its decision and reason.

## How to run

`<data>` is the data root (its `experiments/uc_models/` is this experiment's folder; the other experiments' stores and `truth/` are read from it, or from `--shared`). The steps and their order, with the resources each job asks for, are `steps.py` (`STEPS`).

```
python -m idtrack_reproducibility.experiments.uc_models.fetch imports --data <data> --from <tsv>
python -m idtrack_reproducibility.experiments.uc_models.fetch models --data <data>
python -m idtrack_reproducibility.experiments.uc_models.fetch tenx --data <data>
python -m idtrack_reproducibility.experiments.uc_models.fetch usage --data <data>
python -m idtrack_reproducibility.experiments.uc_models.fetch gencode --data <data>
python -m idtrack_reproducibility.experiments.uc_models.fetch geo --data <data>
python -m idtrack_reproducibility.experiments.uc_models.models --data <data>                      # exp_uc_models.yml
python -m idtrack_reproducibility.experiments.uc_models.portal prepare --data <data>
python -m idtrack_reproducibility.experiments.uc_models.perturb prepare --data <data>             # exp_uc_models.yml
python -m idtrack_reproducibility.experiments.uc_models.perturb lists --data <data>
python -m idtrack_reproducibility.experiments.uc_models.deposits read --data <data>
python -m idtrack_reproducibility.experiments.uc_models.deposits lists --data <data>
python -m idtrack_reproducibility.experiments.uc_models.routes --data <data>                      # IDTRACK_REPRO_CONFIG
python -m idtrack_reproducibility.experiments.uc_models.idtrack_answers --data <data> \
    --graph homo_sapiens=<human graph> --graph mus_musculus=<mouse graph> --label <version>     # IDTrack's environment
python -m idtrack_reproducibility.experiments.uc_models.classify --data <data> --label <version>  # exp_uc_models.yml
python -m idtrack_reproducibility.experiments.uc_models.score --data <data>
python -m idtrack_reproducibility.experiments.uc_models.portal score --data <data> --label <version>
python -m idtrack_reproducibility.experiments.uc_models.perturb score --data <data> --label <version>
python -m idtrack_reproducibility.experiments.uc_models.geneformer --data <data> --label <version>
python -m idtrack_reproducibility.experiments.uc_models.manifest --data <data> --check
```

`fetch imports` reads a table (`url`, `file`) of local copies of earlier fetches of the addresses `sources.IMPORTS` names; without it those addresses are fetched once. When IDTrack changes, `idtrack_answers`, `classify` and the four scoring steps are made again; the store, the deposits, the lists and the other routes stand.

## What is stored

- `raw/`: every file as fetched or imported, never overwritten or removed, with `raw/INDEX.tsv` (path, address, what was asked, time, status, bytes, sha256, the server's size and Last-Modified, error, note); a failed response is kept under its own name (`<path>.failed_<status>_<time>`). The files the vocabularies experiment's store holds (the registry, the default model, three vendor lists, the models' vocabularies and tables, the portal's pins) are read there and never fetched again. `sources.tsv` beside the code is the manifest (`manifest.py`): per file its address, date, bytes, sha256 and whether it can be fetched again byte for byte (`exact`), may have been replaced at its address (`moving`), or is a service's answer that only the stored response gives again (`stored`).
- `derived/` (rebuildable from `raw/` and the shared stores): `models/` (features, cell types and weights of each model), `perturb/`, `deposits/<unit>/` (counts, genes, cells) and `deposits/index.tsv`, `lists/`, `dating/`, `routes/`, `questions/`, `answers/<version>/` (IDTrack's answers, per list), `labels/` (per cell, the classifier's label under every route and control seed, with and without majority voting), `tables/` (the experiment's tables: `portal_models.tsv`, `portal_features.tsv.gz`, `portal_cell_types.tsv.gz`, `perturb_routes.tsv`, `perturb_genes.tsv.gz`, `perturb_targets.tsv`, `classify_routes.tsv`, `classify_controls.tsv`, `classify_pooled.tsv`, `tokens_routes.tsv`, `tokens_lines.tsv.gz`, `tokens_named.tsv`).

## Fixed files

| file | sha256 |
| --- | --- |
| `populations.tsv` | `2dbb4f576133288732d37418db4a0517b5927ffa293eeb081f413ea87714d4ae` |
| `lineages.tsv` | `d054b9997cc6504cea68097c949df54fc21e351990683ff5ab3cde3302be3c92` |
| `authors.tsv` | `2801c5e9f338a8046d1ce46ea533b4c2554e246c868bc42cb87258caf08b07a1` |

`populations.tsv` and `lineages.tsv` were fixed before any deposit was classified; `authors.tsv` was written from the open public deposits' label vocabularies (their names and counts) before any of their cells was classified.
