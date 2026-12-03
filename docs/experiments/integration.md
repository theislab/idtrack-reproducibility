# Experiment `integration`: public datasets of one tissue brought into one feature space

An atlas built from public datasets must first bring datasets of one tissue, deposited over years and each counted at the annotation release of its own reference, into one feature space. This experiment measures that task as an atlas builder meets it: how much of the shared feature space each way of joining keeps as datasets are added one by one, whether the genes that matter are among what is lost, and whether one downstream outcome moves. The ground is the census of public deposits ([survey](survey.md)); the routes are those of the other experiments that join deposits ([joins](joins.md), [recount](recount.md), [uc_lists](uc_lists.md)).

## What was fixed before what was read

Every choice is in `design.toml` and the patterns of tissues in `tissues.tsv` (both in `idtrack_reproducibility.experiments.integration`), with these checksums:

<!-- design checksums: filled from frame/choice.json -->

- The frame, the reading of a tissue, the rule of choice, the reading rules of a deposit, the bound on cells, the truth, the routes, the highly variable genes, the marker resource and the downstream pipeline with its endpoint were written before any tally of the frame was made.
- Before any matrix was fetched, the rule for a label column was widened to the column names of the field's common tools (Seurat's and Azimuth's `predicted.celltype.l1`, a level suffix), and the reading rules of counts, gene ids and the join of a cell table to a matrix's barcodes were written out; the flavour of highly variable genes was set to scanpy's default (`seurat`), which needs no further package.
- The chosen tissue and the list of chosen series with their dated releases (`frame/order.tsv`) were written before any matrix was fetched.
- The mapping of the authors' labels to classes (`classes.tsv`) was written after the datasets' label strings were listed and before the downstream outcome was run.

## The frame and the choice

**The frame** (step `frame`) is read from the census's records alone, no dataset opened: the human series (the series' organisms exactly *Homo sapiens*) that deposit their authors' cell labels (census step `labels`: an `.h5ad`, or a table whose name says cell metadata beside a matrix), with at least one list of Ensembl gene ids beside a symbol column that the dating by overlap finds whole by its ids (it holds at least 90 % of its best release's protein-coding genes); the series' release is the census's rule (`survey.analysis.series_releases`) over those lists, and a series whose lists date to releases that do not meet (two references in one series) is left out. A human list whose ids' best release is 75 or earlier is of the frozen GRCh37 gene set (assembly GRCh37).

**A series' tissue** is read from its own words: the sample records of its SOFT file's head (the census's stored copy), per sample the values of its characteristics whose key names a tissue (`tissue`, `organ`, `tissue type`, ... in `design.toml`), else its source name, matched against the patterns of `tissues.tsv` (33 tissues; case-insensitive). A sample is in vitro when a characteristic names a cell line or its tissue text says organoid, cell line, stem-cell-derived, culture or xenograft. A series has tissue *t* when every sample that names a tissue names *t* alone, at least one does and none is in vitro; otherwise it is `several`, `in_vitro` or `unread`.

**The tissue** is the one with the most series among the tissues whose series span at least 20 releases between their earliest and latest dated release (ties: the wider span, then the name); the count uses both halves of the fold, since it involves no IDTrack and no truth. **The datasets** are at most twelve of its open half (everything here scores IDTrack): the distinct releases of its open series ascending (if more than twelve, those at evenly spaced ranks), one series per release, then a second per release, and so on; within a release in the order of the sha256 of `20261203:<accession>`. A series that cannot be read by the rules below is refused with its reason, and the next series of the same release (else the next of the order) takes its slot.

**The fold** is the census's: a series is sealed when the first eight hexadecimal digits of the sha256 of `idtrack-fold-2026-11-30:<accession>` are odd (`experiments/fold.py`).

## The fetch and the datasets

**The fetch** (step `fetch`) takes, per series in the order of trial, from the census's stored listing: an `.h5ad` of the series (the smallest of at most 25 GB first) that holds a label column, gene ids beside symbols and counts; else the series' cell tables (the files the census named as cell metadata, at most 600 MB each) and the matrix of the place (a sample's folder, or the series') whose barcodes the tables label most often, 10x's matrix folder (`matrix.mtx`, `features.tsv` or `genes.tsv`, `barcodes.tsv`; a raw matrix beside a filtered one is passed over) or `.h5`. A label column is the first column whose name is one of the field's names for a cell's type or annotation (`label_column` of `design.toml`), with 2 to 60 distinct values, not all numbers. Counts are the first of the layer `counts`, `raw` or `X` whose values are whole numbers. Gene ids are the column (or index) of which at least half the values are human Ensembl gene ids; symbols the index where it is not the ids, else the first column named like a symbol or a name. A table's cells are joined to a matrix's barcodes by the whole name, else by the 16-letter barcode within the group of the table's rows that share the rest of the name (a barcode the group holds twice is left out). A series is accepted with at least 500 labelled cells. Files are fetched into `raw/<accession>/<file name>` once, streaming, one connection with a pause between requests and a generic client name with no contact address (the uc_models experiment's store); what the survey's store holds already is read from there.

**The datasets** (step `datasets`): per accepted series its matrix's gene-expression features (gene id and symbol as written, in row order), its labelled cells (a label that is empty or a spelling of a missing value is no label), and a seeded subsample of at most 5,000 of them with their counts (the molecules of every share below are those of the subsample). Each dataset is **dated by the overlap of its own gene ids** with the gene table of every release (the survey's rule, `survey.overlap`, with no graph): its release is the best (the earliest where tied).

## The truth

The truth of a row is its own gene id (without version), judged at the target release (115) by Ensembl's record alone, read from the release the dataset is dated to (a row whose id that release's table does not list is read from the nearest release that lists it): the gene-level record walked (`record.history.History.walk`: the id itself where it lives on), else the transcript- and translation-level record (`record.history.TierTwo`). One rule for every route: a row whose id the record carries to several genes has no single gene (`several`), and is set apart with the rows the record carries to none (`none`); neither is right or wrong for any route. **The truth's shared space** after *k* datasets is the genes every one of them holds a row of. Of the genes some of them hold and another does not, `left_out_by_filter` counts those whose id the other dataset's release lists (its depositor's list left the gene out: never a loss of a route); the rest are not genes of that release by their id.

## The routes

| route | the key of a row; rows of two datasets are joined when their keys are equal | needs |
| --- | --- | --- |
| `name` | the symbol as written, made unique within the dataset in file order as the common readers do (`NAME`, `NAME-1`) | nothing |
| `id` | the gene id without version | nothing |
| `hybrid` | the careful hybrid of existing routes ([joins](joins.md)' `recipe`, [recount](recount.md)'s `hybrid_hgnchelper`): the id where release 115 lists it, else the symbol after HGNChelper's updater (the table of [joins](joins.md)' step `updaters`) read in release 115's names (a name of several genes is several genes, and lost) | the committee's updater |
| `release_aware` | the release-aware baseline: each list read with its own release's table (the dating by overlap), joined by gene id where release 115 lists the id, else the gene-level record walked to 115 (one gene; several or none lost) | every release's table, Ensembl's record |
| `idtrack` | IDTrack's harmonizer in one call over every dataset (below): a row converted to one gene has that gene | IDTrack |

**IDTrack's step** (`answers`) writes each dataset as an `.h5ad` whose features are its rows' gene ids as deposited and calls `idtrack.harmonize.HarmonizeFeatures` once over all of them (`to_release` 115, `organism`, `snapshot_release`, `from_release_by_dataset`, `api`), then `conversion_report()` per row and `unify_multiple_anndatas(features="intersect", merge="sum", keep_unconverted=False)` for its own feature space of all the datasets. The released harmonizer does not date a dataset by itself: it is given each dataset's dating by overlap, made with no graph. The step names its outputs by IDTrack's version (`--label`), so the run at the freeze takes the next version without a change of code; an adapter for a later interface maps these calls.

## The feature space

For datasets 1..*k* of an order, a route's **shared features** are the keys every dataset holds. A key's rows are `right` when every row's truth is one gene and it is the same gene (for a route whose key is a gene of 115, that gene), `wrong` when two rows' truths are different genes (a row joined to another gene), `undecided` otherwise. A route **loses** a gene of the truth's shared space that none of its right features carries. Molecules: per dataset, the share of its molecules on rows of right features (the mean and the least over the datasets), beside the share the truth's shared genes carry. **Orders**: by dated release (ties by the order of trial), and 20 seeded random orders, the sensitivity (their range per *k*). **Pairs**: every pair of datasets, each route's counts; means over pairs with a 95 % interval from a bootstrap over datasets (2,000 resamples), and the number of pairs with at least 1, 10 and 100 genes lost or joined to another gene.

## What is among the lost

At all datasets, every gene a route loses or joins to another gene, with whether it is a **cell-type marker**: PanglaoDB's markers (the file of 27 March 2020 that the [vocabularies](vocabularies.md) experiment stores), its human rows of the organs `Blood` and `Immune system`, each read by its name at release 115 (a name of no gene or of several there is left out and counted); the authors' own marker tables were not used, since the chosen series do not all deposit one. And whether it is among the **highly variable genes** an integration would select (step `hvg`): the truth's shared space at all datasets, every dataset's rows of one gene summed per gene, the subsamples pooled, normalised to 10,000 per cell and log1p, scanpy's `highly_variable_genes(flavor="seurat", n_top_genes=2000, batch_key="dataset")`. No route and no IDTrack enters this selection.

## The downstream outcome

Defined before it was run (`design.toml`, `[downstream]`), with one pipeline of the field's common practice, CPU only (scanpy 1.13.0, harmonypy 0.0.10, scikit-learn 1.9.1; `environments/exp_integration.yml`): in a route's feature space (the keys every dataset holds; a dataset's rows that share a key summed, as the harmonizer's `merge="sum"`), each dataset is held out in turn; 3,000 labelled cells of each other dataset (seeded) and every cell of the held-out one are normalised to 10,000 per cell and log1p; 2,000 variable genes (flavor `seurat`, batch_key the dataset) are chosen on the training cells; the data are scaled (max 10), reduced to 30 principal components (arpack), integrated by Harmony over the dataset, and a 15-nearest-neighbour classifier carries the training cells' classes to the held-out cells; three seeds (0, 1, 2: the training subsample, the components, Harmony). **The labels** are harmonized across datasets by `classes.tsv`: the first pattern that matches an author's label gives its class; an unmatched label is `other`, never trained on or scored. **The score** of a held-out dataset and seed is the share of its cells whose class is not `other` and is among the training cells' classes that are predicted their class. **The endpoint** is, per held-out dataset (the mean over seeds), the harmonizer's feature space minus the join by name, and the control, the join by gene id minus the join by name; the mean over held-out datasets with its 95 % interval from a bootstrap over them (2,000 resamples). It is printed whichever way it comes out.

## Reproduce

`idtrack-repro experiments submit integration` makes every step below ([Reproducing the paper](../reproduce.md)), after the survey's census, the joins experiment's updaters and the vocabularies experiment's fetch, whose files it reads.

<!-- steps: integration (generated by `idtrack-repro experiments plan --markdown`; do not edit) -->
<!-- end of steps -->

## What is stored

- `raw/`: every file fetched, never overwritten, with `raw/INDEX.tsv` (address, time, bytes, sha256, Last-Modified, status); a failed response kept under its own name.
- `frame/` (`series.tsv`, `tissues.tsv`, `order.tsv`, `choice.json`), `derived/` (`accept/` the verdict on every series tried, `datasets/` per dataset its features, cells, subsample and meta, `rows/` per dataset the truth and the routes without IDTrack, `answers/idtrack_<label>/`, `hvg.tsv`), `scored_<label>/` (`space.tsv`, `pairs.tsv`, `lost.tsv`, `summary.json`, `downstream.tsv`, `downstream_summary.json`): rebuilt from `raw/`, the survey's records and the truth.
