# The recount experiment: where the same molecules go under two releases

The benchmark families judge IDTrack against Ensembl's own history tables. This experiment builds a truth that reads no identifier table at all: the same public sequencing reads are counted against the gene annotations of several Ensembl releases, and the molecules themselves say where each gene's signal goes. If the molecules that release *a* assigns to gene *g* are assigned by release *b* to gene *h*, then *h* is what *g* became for a count matrix, whatever anyone's tables say. Every route of joining two matrices (by gene id, by symbol, by symbol after an updater, by gene-model overlap, by Ensembl's history, by IDTrack) is scored against that truth, and the best relabelling possible gives the ceiling that no renaming can pass.

The code is `idtrack_reproducibility.experiments.recount`; the command is `idtrack-repro recount <step>` (or `python -m idtrack_reproducibility.experiments.recount <step>`); its tests are `tests/test_experiment_recount.py`; its environment is `environments/exp_recount.yml`.

## One thing varied

Within one genome assembly a library is aligned **once**, by an aligner that reads no annotation, and each aligned read is then assigned to genes under every release's GTF by one fixed rule. The molecules are therefore the same under every release; only their genes differ, and the annotation is the only difference between two counts. Another assembly is another alignment and is reported as an arm of its own (`sources.RELEASES`):

| organism | assembly | releases |
| --- | --- | --- |
| human | GRCh38 | 76, 84, 93, 98, 104, 108, 110, 111, 113, 114, 115 |
| human | GRCh37 | 75 |
| mouse | GRCm38 | 84, 93, 98, 102 |
| mouse | GRCm39 | 104, 110, 114, 115 |

Human 108, 111, 113 and 114 and mouse 114 are the releases at which models' vocabularies and the largest portal's references are written; like every release of an assembly they are assignment passes on the same alignment and cost no alignment.

The libraries (`sources.LIBRARIES`) are the vendor's public 3' libraries `pbmc_1k_v3` (human blood, 2018), `500_PBMC_3p_LT_Chromium_X` (human blood, 2021) and `neuron_1k_v3` (mouse brain, 2018), read from the vendor's site as published.

## Steps

| step | what it makes | from |
| --- | --- | --- |
| `fetch` | the store: the library's reads (one tar of FASTQ files), the vendor's matrix and per-molecule file of the library, the genome sequence of the assembly, the GTF of each release | the vendor's site, Ensembl's FTP site |
| `index` | the aligner's index of the genome sequence alone | the store |
| `prepare` | the cDNA reads, each named by its molecule (corrected cell barcode, molecular identifier) | the stored tar, read in place |
| `align` | the one alignment of the library | the index, the prepared reads |
| `assign` | each aligned read's genes under one release and rule | the alignment, the release's GTF |
| `molecules` | each molecule's genes under one release (the stored product); the cells | the assignment |
| `classes` | each aligned read's class under one release: exonic, intronic, antisense, intergenic | the assignments under `exon50`, `genebody50`, `antisense_genebody50` |
| `genes` | the release's genes, their merged exons and the vendor filters' gene sets | the GTF |
| `truth` | the truth table between two releases, the classes of the older release's genes | two molecule tables, the cells |
| `routes` | the routes' answers that need nothing but the GTFs and Ensembl's history | the gene tables, the truth store |
| `score` | every route scored against the truth table; the genes only counting again repairs | the truth, the routes |
| `cost` | per library: the wall time, processor hours, peak memory and bytes of its alignment, of each assignment pass and molecule table, and the seconds IDTrack takes to convert the release's gene list (`costs/<library>.tsv`) | the steps' records |

IDTrack's answers are made by `idtrack_answers.py` in a tree's environment (it imports IDTrack and the standard library only, so the expensive tables never depend on IDTrack's tree); the symbol updaters' by `updaters.R` in family G's R environment (`environments/g_r.yml`). Each step writes only its own outputs, skips what is complete, and records its wall time, processor time, peak memory and the bytes it wrote in `logs/<step>_<what>.json`.

## Files

Under the data root, `experiments/recount/` (`layout.py`):

| path | what | kept |
| --- | --- | --- |
| `raw/` | the store, with `INDEX.tsv` | for good: never overwritten or removed |
| `reference/<assembly>/` | the aligner's index | rebuildable from `raw/` (`index`) |
| `reads/<library>/` | the prepared reads and their summary | rebuildable from `raw/` (`prepare`) |
| `align/<library>/<alignment>/` | the alignment (`Aligned.out.bam`) and the aligner's logs | rebuildable (`align`); the logs are kept |
| `assign/<library>/<alignment>/<rule>/<release>.parquet` | per read: its genes | rebuildable (`assign`) |
| `molecules/<library>/<alignment>/<rule>/<release>.parquet` | per molecule: its genes; `cells.tsv` | the stored product |
| `genes/<assembly>/` | gene tables and merged exons per release | rebuildable from `raw/` (`genes`) |
| `routes/<library>/<a>_<b>/` | each route's answers | the answers of IDTrack and of the updaters are kept; the others rebuildable |
| `truth/<library>/<alignment>/<rule>/<a>_<b>/` | `table.parquet`, `classes.tsv`, `summary.json`, `scores.tsv`, `genes_<route>.tsv`, `beyond_relabelling.tsv` | rebuildable from the molecules and the routes |
| `costs/<library>.tsv` | counting again against converting, per library | rebuildable (`cost`) from `logs/` |

## The store

`store.py`. A file is fetched once and lies at the path of its address (`vendor/<the vendor's path>`, `ensembl/<Ensembl's path>`). A download streams into `<path>.part` and is continued from its end by a byte range when interrupted; the part becomes the file only when its size is the size the server announced, and never over an existing file. Every attempt appends a row to `INDEX.tsv` (path, address, time, status, bytes, sha256, the server's size and Last-Modified, the check, the error). A file of Ensembl's FTP site is checked against the folder's `CHECKSUMS` (BSD `sum`, itself fetched into the store). The vendor's barcode list, which comes with its counting software and not from an address, is added with `Store.add_local`, its origin in the row. One connection at a time, two seconds between requests, a generic client name with no contact.

## Barcodes

`barcodes.py`. A barcode on the vendor's list (for the v3 chemistry the list of gene-expression barcodes `3M-february-2018_TRU`, the list the vendor's software ships today) is kept as read. A barcode not on the list is corrected to a listed barcode one substitution away when that barcode's posterior is at least 0.975: each candidate's weight is its prior (the reads whose barcode matched it exactly, plus one) times the probability that the substituted base was misread (10^(-q/10) from its quality; an `N` is a certain misread). This is the rule of the vendor's software of 2018 as STARsolo reproduces it (`1MM_multi_Nbase_pseudocounts`). A read whose barcode is not corrected, or whose molecular identifier holds an `N`, is not counted. Molecular identifiers are not corrected: the vendor collapses identifiers one substitution apart *within a gene*, which would make the molecules depend on the release.

## Alignment

`align.py`. STAR 2.7.11b, splice-aware, on an index of the genome sequence alone (no GTF), in two passes: the junctions the first pass finds in the reads are inserted before the second (`--twopassMode Basic`). The vendor's adapter clipping (`--clipAdapterType CellRanger4`) and score floor (`--outFilterScoreMin 30`), which STARsolo uses to reproduce the vendor's counts, are applied. Only uniquely aligned reads are kept (`--outFilterMultimapNmax 1`): the vendor rescues some reads the genome places at several loci by its annotation, which would make the molecules depend on the release. The genome sequence of an assembly is the unmasked primary assembly of the newest release of that assembly (`sources.GENOME_RELEASE`): the primary assembly of a GRC build does not change between Ensembl's releases of it.

## The assignment rule

`assign.py`. featureCounts 2.1.1 (Subread) assigns each read of the fixed alignment to genes under one GTF, read by read (`-R CORE`); it is an existing counting program that does exactly this for a fixed alignment under a swapped annotation, so no assignment code is written here. The rules:

| rule | featureCounts options | a read is assigned to every gene ... |
| --- | --- | --- |
| `exon50` (the experiment's) | `-t exon -g gene_id -s 1 -O --fracOverlap 0.5` | whose exons, on the read's strand, hold at least half of the read's bases |
| `genebody50` | `-t gene -g gene_id -s 1 -O --fracOverlap 0.5` | whose span (exons and introns), on the read's strand, holds at least half of the read's bases |
| `exon1` | `-t exon -g gene_id -s 1 -O` | whose exons, on the read's strand, hold at least one of its bases |
| `antisense_genebody50` | `-t gene -g gene_id -s 2 -O --fracOverlap 0.5` | whose span, on the strand opposite the read's, holds at least half of its bases |

Unassigned reads are kept with their class (`classes`, `assign.read_classes`): `exonic` (assigned under `exon50`), `intronic` (under `genebody50` only), `antisense` (in no gene's span on its strand, in one on the other), `intergenic`. The alignment is kept too, so that another rule, an intron-counting one for a single-nucleus library, is an assignment pass and never a new alignment.

What the rules do, as measured on a constructed alignment: the bases are the read's sequenced bases, soft-clipped ones included (a read of 50 bases with 30 clipped and 20 in an exon is not assigned under `exon50`); a gene's exons are the union of its transcripts' exons and the overlap is summed over them, so a spliced read counts its bases in both exons; each gene is judged on its own (`-O`), so a read that two overlapping genes of the same strand both hold is assigned to both; a read antisense to every gene, intronic (under `exon50` and `exon1`) or intergenic is assigned to none. Because each gene is judged on its own, removing genes from a GTF removes them from the reads' gene sets and changes nothing else: a biotype filter is applied to the stored assignment (`molecules.from_reads(..., drop=...)`), never by a new run.

## Molecules

`molecules.py`. A molecule is a (cell barcode, molecular identifier) pair with at least one uniquely aligned read. Under one release it is `one` gene (the single-gene reads name one gene more often than any other), `several` (a tie between single-gene reads, or only reads assigned to several genes: the set most of them hold), or `none` (no read assigned to a gene). Reads assigned to no gene do not vote. The table: `key` (the barcode's index in the sorted list shifted left by 30 bits, or-ed with the 2-bit code of the molecular identifier), `status`, `genes` (`;`-joined, sorted), `n_reads`, `n_support`.

Cells: the barcodes whose number of molecules (of any gene or none, so the cells read no annotation either) is at least a tenth of the 99th percentile of the 3,000 barcodes with the most molecules, the vendor's cell calling of 2017. The truth counts the molecules of these cells.

## Classes

`truth.py`, with the thresholds of `thresholds.toml`, fixed before any full run (the file's sha256 is written into every `summary.json`). For a gene of the older release with at least 20 molecules in a library:

- **one gene**: at least 80 % of its molecules go to one gene of the newer release (its successor);
- **split**: two or more genes of the newer release get at least 20 % each;
- **nowhere**: at least 80 % are assigned to no gene;
- **mixed**: anything else.

A gene of the newer release receives a molecule only when the release assigns the molecule to that gene alone. Each gene of the older release also carries the share of the called cells that hold at least one of its molecules (`cell_fraction`; "detected in a tenth of cells" is at least 0.1), its biotype and its successor's, whether its id is in the newer release, and its fold.

## The fold

Every gene of the older release (its unversioned id is the unit) belongs to an *open* or a *sealed* half: sealed when the first eight hexadecimal digits of the SHA-256 of `idtrack-fold-2026-11-30:<gene id>` are odd (`truth.fold`). Every table of truth and of scores carries a `fold` column. IDTrack's routes are scored on the open half only (`score.IDTRACK_PREFIX`) until the package is frozen; the sealed half is scored once, in the complete run. The instrument's own controls and the other routes, which use no answer of IDTrack, are scored on both halves.

## Routes

`routes.py`, `idtrack_answers.py`, `updaters.R`. For every gene of release *a*, the genes of release *b* a route puts its counts on:

| route | the answer for a gene of *a* |
| --- | --- |
| `exact_id` | its id without version, if *b* has it |
| `exact_symbol` | the gene of *b* whose name, as a matrix holds it, is the same: the GTF's `gene_name`, else the id, made unique in file order as the common readers do (`NAME`, `NAME-1`, ...) |
| `hgnchelper`, `limma` | the name after the updater (HGNChelper's `checkGeneSymbols` with its built-in table; limma's `alias2SymbolTable` with the org package), matched as `exact_symbol`; a name the updater does not know is kept |
| `hybrid_exact_symbol`, `hybrid_hgnchelper`, `hybrid_limma` | the two-line recipe, the careful analyst's join of a matrix that carries both columns: the id where *b* has it, else the name (after the updater; exact where no updater is at hand) |
| `overlap` | the gene of *b* on the same sequence and strand whose exons overlap its exons by the most bases (a tie: every tied gene); across assemblies the coordinates are to be lifted first (not yet written: the route answers nothing across assemblies) |
| `ensembl_walk` | the gene-level record: Ensembl's history (the core database of release 115: mapping sessions and gene events) walked from *a* to *b* through every session, every successor followed, as the accuracy harness reads it (`harness.make_queries.Truth.walk_fwd`), the ids present at *b* |
| `ensembl_walk_tiers` | where the gene-level record gives no gene at *b*, the transcript- and translation-level records: each transcript and translation of the gene at *a* walked through the same sessions, and the genes of *b* that hold the ids reached |
| `release_aware` | the release-aware baseline: the list read with the gene table of its own release (stated: *a*), joined by gene id where *b* has the id, else `ensembl_walk` |
| `release_aware_tiers` | the same with `ensembl_walk_tiers` |
| `idtrack_strict` | IDTrack asked the id at release *a* for release *b*, recorded links only (inferred links off, `inference=False` (`allow_bridges=False` before IDTrack 0.2.0)): the best answer's targets |
| `idtrack` | the same with inferred links (the default) |
| `idtrack_symbol` | IDTrack asked the name at release *a* |
| `oracle` | the gene of *b* that receives most of its molecules: the ceiling |

A route that answers several genes leaves the choice to its user and is scored as dropping the gene, with whether the ceiling's gene was among its answers.

## Endpoints

`score.py`. Each molecule that *a* assigns to one gene *g* is, under a route's answer for *g*: `right` (one gene answered and *b* assigns the molecule to it), `another_gene` (one gene answered and *b* assigns the molecule to a different single gene), `placed_no_gene` (one gene answered and *b* assigns the molecule to several genes or none), `dropped_had_gene` (no gene or several answered, and *b* assigns the molecule to one gene) or `dropped_no_gene`. One rule scores every route: one answer is placed, none or several is dropped. The endpoints are the molecule-weighted shares `right` and `another_gene` per route, pair of releases and fold (`scores.tsv`) and, co-primary with them, the genes detected in a tenth of cells by their verdict: the route's single answer is the ceiling's gene (`right`), another gene (`misplaced`), none or several (`lost`), or the newer release gives the gene's molecules to no single gene (`no_gene_at_b`). `paired.tsv` holds each route against each baseline (the release-aware baseline, the two-line recipe, the exact joins), the paired difference on the open half with a 95 % interval from a bootstrap over genes; per gene, `genes_<route>.tsv` holds the molecules in each fate, the answer, the successor and the class. `beyond_relabelling.tsv` lists the genes whose molecules the ceiling itself misses (*b* gives them to another gene than the ceiling's, to several genes or to none): no relabelling of *a*'s matrix repairs them, only counting again; the gene model changed, not only its name.

## Checks of the instrument

`compare.py` and the pilot's report: the same release against itself (every molecule must keep its gene); the genome-only alignment against an annotation-guided one (`align --gtf-release`, junctions of a release inserted at mapping) on a part of the library, assigned by the same rule; featureCounts' assignment against STARsolo's (`GX`) on the same reads; the molecule table at the vendor's release against the vendor's own per-molecule file of the library (`molecule_info.h5`) and its feature list (the `vendor_2018` filter of `gtf.py` reproduces the feature list of the vendor's reference of 2018).

## Filters

`gtf.FILTERS`, applied as a labelled sensitivity analysis: `vendor_2018` keeps the genes whose biotype the vendor's references of 2016 to 2018 kept; `vendor_2020` the genes with a transcript whose gene and transcript biotypes the vendor's rule of 2020 allows and that is tagged neither `readthrough_transcript` nor `PAR`, with the biotypes Ensembl merged into `lncRNA` at release 99 counted as `lncRNA` before it, so that one rule means the same genes at every release.
