# Experiment `crossmodal`: tables of other data types joined to today's genes

Tables of other data types are written in other databases' identifiers, each at a date of its own: a tumour atlas's legacy expression matrix in symbols and NCBI gene ids of 2010, an array's annotation in labels of its platform file, a guide library in the symbols of its design, a chromatin tool's gene annotation in NCBI gene ids and symbols with coordinates, a proteomics deposit's protein groups in UniProt accessions and gene names of its search, a protein network in Ensembl protein ids of an unstated release, a plasma platform's targets in accessions and labels. This experiment joins such tables to the genes of a target release in three ways, each judged by a truth no identifier table wrote: by **what people do** (the join the tool or the archive documents), by **the coalesced route** (per row, the first existing source that names a gene, in an order fixed before anything was scored), and by **IDTrack** (version 0.1.3, called as a user calls it). Where a route that reads no identifier exists and is what careful practice does (the probes' or guides' own sequence, an annotation's own coordinates) it is a column of its own, named for what it is and marked as the ceiling.

The code is `idtrack_reproducibility.experiments.crossmodal`; its store is `<data root>/experiments/crossmodal/` (or `$IDTRACK_CROSSMODAL_STORE`): `raw/<task>/` (every file a task fetched, as fetched, with `raw/<task>/index.tsv`), `tables/<task>/` (units and truths), `routes/` (the answers of the routes without IDTrack), `queries/` (the questions to IDTrack), `answers/<version>/` (IDTrack's answers), `scores/<version>/`.

## The rules that hold for every task

1. **The coalesced route is a scored route everywhere**: per row, the first source that names a gene, in the order fixed in `design.tsv` before anything was scored: the identifier before the name; the identifier's own authority before Ensembl's table of the target's release; then the committee's table on the name; then the name itself. The other order (Ensembl's table first) is scored beside it. A route that reads no identifier (sequence, place) is the ceiling.
2. **What people do** is run as documented. Where an earlier reading of these tables inflated it (the first accession of a protein group only; isoform accessions read as written by a table keyed by entry), the fair version is scored beside it (any member of a group; the suffix removed for the table routes, as their own services do).
3. **IDTrack is called as a user calls it**: the released version, the row's identifier column in one call of `API.convert_many` over the table's column (the column's database named where the table names it), undated; the same at the release IDTrack finds for the table's own list (`API.source_inference`); the same with recorded links only (`allow_bridges=False`). A work-around a user could make today (an isoform suffix removed) is a labelled further reading, never the headline.
4. **The fold**: each unit belongs to the open or the sealed half by the shared module (`experiments/fold.py`): the unit is the identifier string, or the row's key where a row carries several identifiers (each task says which). IDTrack's answers are stored for every unit; their classes are computed and read on the open half only (on a sealed unit the class is `sealed`); the routes without IDTrack are scored on every unit and on the open half apart; the instruments' own checks use both halves.
5. **Every rate with its counts, its interval and its harm**: right, on another gene (and of those, at the same place where the truth is place or sequence), none; Wilson intervals for shares; paired differences between IDTrack and the coalesced route with bootstrap intervals over the task's unit of independence (the table, the deposit, the cohort) and over units; units that repeat an identifier reported per distinct identifier as well.
6. **The graph's own contribution** is a table of its own: the open rows only IDTrack answers (no source of the coalesced route does), each with its class, the release it was read at and its identifier's record status; and the rows only the coalesced route answers. Per database: of the identifiers their database replaced, withdrew or deleted, how many IDTrack answers and how many of those are right.
7. **No named gene, accession or release in code**; named cases are chosen by the rules of `score.cases`.

## The one rule that scores one answer

An answer is a set of genes of the task's target release. Against a unit's truth (`common.verdict`): `none` (unanswered), `right` (every answered gene is a truth gene), `tie` (several genes answered, one of them a truth gene), `another` (otherwise; `near` when every answered gene lies at the truth's place). Where the truth names no gene (`none`): `rightly_none` or `answered_none`. A unit whose truth does not decide is `undecided`, counted and shown with its share, never left out. A task whose truth is the data (`legacy`) has its own classes (`judge`), stated in its section.

## The tasks

<!-- tasks: one section per task, in the order of `tasks.TASKS` -->

### `legacy`: a tumour atlas's legacy matrix against its harmonized matrix

(to be written with the task)

### `mutations`: the cancer genomics portal's mutation tables

(to be written with the task)

### `arrays`: expression arrays' gene labels

(to be written with the task)

### `guides`: guide libraries

(to be written with the task)

### `chromatin`: a chromatin tool's gene annotation joined to RNA

**Inputs, by the rule fixed before any was fetched.** A widely used chromatin tool (ArchR) computes gene scores from its own gene annotation, written in NCBI gene ids and symbols with coordinates, and joins them to RNA by name in its documented integration. Its two annotations of the organisms the released graphs cover are read at the commit that last changed them (`geneAnnoHg38`, `geneAnnoMm10`: R data files; `chromatin.export` writes their genes as tables with an R that holds GenomicRanges). The RNA they are joined to is the reference of 10x Genomics' multiome datasets, the studies that measure chromatin and RNA in the same cells: GRCh38-2020-A and mm10-2020-A, whose genes are those of Ensembl 98 (GENCODE v32 and vM23), read from the `Gene Expression` features of 10x's smallest public human blood multiome dataset (`pbmc_granulocyte_sorted_3k`, which also gives the outcome below) and of its mouse multiome dataset (`e18_mouse_brain_fresh_5k`). The target release is 98; Ensembl 98's gene tables and cross-references are the data root's truth (no fetch).

**Units.** A gene of an annotation; its identifier is the NCBI gene id (the fold's unit), its name the symbol; the cluster is the annotation (two: the paired differences' intervals are over units). `id_status` is NCBI's record of the id (`gene_history`).

**The truth by place** (no identifier table): the annotation gene's span against the spans of the RNA reference's genes in Ensembl 98's gene table (the same assembly), on the same chromosome and strand. A reference gene overlaps when the overlap is at least half of the shorter span; the truth is the overlapping gene of the largest Jaccard index when that index is at least 0.5 and no other overlapping gene is within 0.05 of it; the overlapping genes are `near`. A gene with overlapping genes none of which passes is undecided; a gene that no reference gene touches on its strand is `none` (the right answer of the join is no partner). Where the truth is place, an answer read from Ensembl's own attachment agrees with it partly by construction: Ensembl attaches NCBI genes to its own in part by comparing the two annotations' models at the same place.

**Routes.** Every answer is cut to the RNA reference's genes (a gene score joins only an RNA feature; `chromatin.judge` applies the one rule after the cut, IDTrack's answers included). `symbol_exact` is the tool's documented join by name; `ncbi_record`, `ensembl_release` (Ensembl 98's own EntrezGene cross-references: the RNA's release), `committee` (HGNC; MGI for mouse) and the coalesced routes as in `design.tsv`, with the order that puts the name first (the tool's own key) printed beside the two others; `place` is the ceiling, right wherever the truth decides by construction. IDTrack reads the NCBI gene id column (`from_database` EntrezGene, to release 98) undated, at the release it finds for the annotation's own ids, and with recorded links only, and the symbol column undated as a further reading.

**The genes NCBI pairs with nothing** (`chromatin.outcome`, `ncbi_unpaired.tsv`): on the open half, the units whose NCBI gene id NCBI's own record pairs with no RNA gene, with every route's classes there: IDTrack against Ensembl's table of the RNA's own release.

**One outcome with a truth by the data** (`chromatin.gene_scores`, `chromatin.outcome`; human). In the multiome dataset's cells (its filtered matrix): groups of cells made from the RNA alone (counts per 10,000, log1p; the 2,000 most variable genes, dispersion normalised within 20 bins of mean, of genes in at least 0.5 % of cells; scaled; 30 principal components; k-means++ into 50 groups, seed 20261130; only groups of at least 20 cells are used); a gene score per annotation gene (the Tn5 insertions, both ends of every fragment, in its body and 2 kb upstream of its start by its strand, summed over a group, per million insertions of the group, log1p); the RNA per group (counts per 10,000 of the group, log1p). A route pairs a gene's score with an RNA gene where its answer is one gene; a pair is judged where both vary across the groups, by Spearman's correlation across them. The outcome is that correlation's distribution per route, and, for the genes two routes pair differently, which pairing correlates more; the genes only one route pairs; and the integration's features (the 2,000 most variable RNA genes that are the truth of an open unit) paired with their own gene's score, with none, or with another gene's score. The control (both halves, no IDTrack): each decided gene's score against its truth's RNA, against a random RNA gene's, and against the RNA of the nearest other reference gene. It is printed whether or not it moves.

**Stored**: `raw/chromatin/` (the annotation files at their commit, GitHub's answer naming the commit, the human file fetched before from the default branch with its own record, the 10x files); rebuilt: the annotation tables, units, routes, gene scores, answers, scores.

### `proteomes`: old protein tables

(to be written with the task)

### `network`: a protein network keyed by protein ids

(to be written with the task)

### `pqtl`: a plasma platform's protein QTL labels

(to be written with the task)

### `antibodies`: antibody names

**Inputs.** The surface-protein panel of a public CITE-seq study of human blood (GEO series GSE164378, its 3' panel of 228 antibodies; isotype controls left out: 223), with the authors' Ensembl gene id per antibody in its table, its feature lists, cell metadata and the leading parts of its protein and RNA count matrices (read by byte range: the matrices are written cell by cell, so the leading part holds whole cells); UniProt's list of CD designations. One panel: an honest row and the boundary of any gene-identifier tool.

**Units.** An antibody; its identifier is the name a user looks up: the feature name, with a trailing `-<n>` removed where it marks a second clone of one target (every feature of that base name states one specificity, and the base occurs at least twice). Fold unit: that name; cluster: the panel (one: intervals are over antibodies). Target: Ensembl 115's genes.

**The truth** is the authors' own gene, checked against the two curated lists of CD designations: the committee's `cd` column (HGNC) and UniProt's `cdlist.txt` (each entry's genes by UniProt's mapping); a name written without its last letter or digit (`CD16`) takes the designations it heads. An antibody is decided when the authors name one gene of 115 and the curated lists name no gene or name that gene among theirs; undecided when the curated lists name other genes only (`records_disagree`), when the authors' gene is no gene of 115's primary assembly, or when the authors name no gene or several (`no_single_gene`: a complex, a T-cell receptor segment or chain pair), the names no gene-identifier route can read, counted apart. **The instrument's check** (`antibodies.check`, both halves, no IDTrack): in the cells both matrices hold, each tag (centred log ratio) against its truth gene's RNA (log1p of counts per 10,000; the deposit's RNA features are names of the reference the study counted against, read as the one gene of that name of Ensembl 93), Pearson over cells with its rank among genes in at least 0.5 % of cells, and Spearman over the means of the study's level-2 cell types of at least 50 cells, beside one random expressed gene per antibody.

**Routes** (`design.tsv`): `name_exact` (a gene name of 115), `committee` (the committee's checker; letter case ignored where the name as written finds none, as the committee's own checker matches), `ncbi_synonym` (NCBI's gene table: the one gene with the name as official symbol, else as a synonym; then `gene2ensembl`), the coalesced routes in both orders. IDTrack reads the name, undated, and with recorded links only. Routes made outside the experiment (R packages' alias tables, a web service) are not scored.

### Tried and not built

The ligand and receptor resources (interactions lost by an exact symbol join are noise-sized, and the truth there is the resources' own committee identifiers, which is the careful route itself) and a second chromatin tool's vignette (its annotation's own gene id column solves the join) were tried on these data types and are not tasks.

## Across tasks: the denominator

For every table read, the distinct identifier strings of its identifier column and of its name column by kind (`common.kind`: Ensembl gene, transcript and protein ids; NCBI gene ids; UniProt accessions plain, as isoforms, in a FASTA header; IPI accessions; RefSeq accessions; probe-set ids; STRING's protein names; names), whether the package reads the kind as written (`common.READ`), and the share IDTrack answers on the open half (`scores/<version>/denominator.tsv`).

## Seen before this experiment

Trials on these tables with IDTrack 0.1.3 counted both halves of every table and read named identifiers with their answers before the fold existed (the fold's log): `NAA38`, `C14orf128`, `FAM27A`, `C5orf23`, `LOC101928817`, `TREML3P`, `GPR21`, `PROKR1`, `CRIPAK`, `D3Z2R5`, `A8MSH5`, `Q86UX2`, `ENSP00000479618`, `ENSP00000265023`, `ARHGEF18`, `ANXA2P2`, `HIST1H2BB`, `CSB-PGBD3`, `HGC6.3`, `LOC646626`, `1556003_a_at`, `1557444_at`, `CD25`, `CD42b`. Their units are counted on whichever half the fold puts them; this list says they were seen.

## The design fixed in advance

- `design.tsv` (sha256 in "Reproduce"): every task's routes, their roles and the order of each coalesced route.
- Units, truths and their thresholds: each task's section.
- Intervals: Wilson for shares; bootstrap over the task's clusters and over units (1,000 draws, seed 20261130) for paired differences.
- Named cases (`score.cases`), per task, among the open units the truth decides: IDTrack right where the coalesced route is on another gene; IDTrack right where the coalesced route answers nothing; the coalesced route right where IDTrack is not; IDTrack on another gene where the coalesced route is right; in each the identifier that the most rows of the task carry, ties by the string.

## How to run

```
python -m idtrack_reproducibility.experiments.crossmodal.<task>.fetch      # each task: its inputs, once
python -m idtrack_reproducibility.experiments.crossmodal.<task>.units
python -m idtrack_reproducibility.experiments.crossmodal.<task>.routes
python -m idtrack_reproducibility.experiments.crossmodal.answers <organism> <graph> <IDTrack version>   # with IDTrack on the path
python -m idtrack_reproducibility.experiments.crossmodal.score <IDTrack version> <task>
python -m idtrack_reproducibility.experiments.crossmodal.report <IDTrack version>
```

Only `answers`, `score` and `report` depend on IDTrack: a new version of the package remakes those alone.

## What is stored for good and what is rebuilt

Stored for good (`raw/`): every fetched file and response, never overwritten; files fetched by the trials on these tables are taken in with their address, time and sha256 (`store import`). Rebuilt from them and from the data root: `tables/`, `routes/`, `queries/`, `answers/`, `scores/`.

## Reproduce

`idtrack-repro experiments submit crossmodal` makes every step below ([Reproducing the paper](../reproduce.md)); its steps:

<!-- steps: crossmodal (generated by `idtrack-repro experiments plan --markdown`; do not edit) -->
<!-- end of steps -->

The headline tables (`PUBLISH` in `steps.py`) are those to compare with a new run.
