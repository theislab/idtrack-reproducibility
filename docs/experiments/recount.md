# The recount experiment: where the same molecules go under two releases

The benchmark families judge IDTrack against Ensembl's own history tables. This experiment builds a truth that reads no identifier table at all: the same public sequencing reads are counted against the gene annotations of several Ensembl releases, and the molecules themselves say where each gene's signal goes. If the molecules that release *a* assigns to gene *g* are assigned by release *b* to gene *h*, then *h* is what *g* became for a count matrix, whatever anyone's tables say. Every route of joining two matrices (by gene id, by symbol, by symbol after an updater, by gene-model overlap, by Ensembl's history, by IDTrack) is scored against that truth, and the best relabelling possible gives the ceiling that no renaming can pass.

The code is `idtrack_reproducibility.experiments.recount`; the command is `idtrack-repro recount <step>` (or `python -m idtrack_reproducibility.experiments.recount <step>`); its tests are `tests/test_experiment_recount.py`; its environment is `environments/exp_recount.yml`.

## One thing varied

Within one genome assembly a library is aligned **once**, and each aligned read is then assigned to genes under every release's GTF by one fixed rule. The molecules are therefore the same under every release; only their genes differ, and the annotation is the only difference between two counts. Another assembly is another alignment of the same reads (`sources.RELEASES`):

| organism | assembly | releases |
| --- | --- | --- |
| human | GRCh38 | 76, 84, 93, 98, 104, 108, 110, 111, 113, 114, 115, the target release |
| human | GRCh37 | 75 |
| mouse | GRCm38 | 84, 93, 98, 102 |
| mouse | GRCm39 | 104, 110, 114, 115, the target release |

Human 108, 111, 113 and 114 and mouse 114 are the releases at which models' vocabularies and the largest portal's references are written; like every release of an assembly they are assignment passes on the same alignment and cost no alignment. The target release (`target.py`) is the release every pair ends at; 115, the release before it, stays a counted release.

**Across the change of assembly** a molecule is still a barcode and a molecular identifier, read from the same reads: the molecules of the GRCh37 alignment at release 75 are joined with those of the GRCh38 alignment at 76, 84, 93, 98 and 115, and mouse 102 (GRCm38) with 104, 110, 114 and 115 (GRCm39) (`sources.CROSS`), and both with the target release, as every release is; with no coordinate mapping. A molecule of the older alignment that the newer one does not hold is `unaligned` there.

The pairs (`sources.pairs`): every earlier release against the target release, consecutive releases, and the pairs across the change of assembly.

## Libraries

The vendor's public libraries (`sources.LIBRARIES`), read as the vendor publishes them:

| library | organism | tissue | chemistry | the vendor's reference |
| --- | --- | --- | --- | --- |
| `pbmc_1k_v3` | human | blood | v3 (2018) | Ensembl 93 |
| `500_PBMC_3p_LT_Chromium_X` | human | blood | v3.1 low throughput (2021) | Ensembl 98 |
| `pbmc3k` | human | blood | v1 (2016) | GRCh37 |
| `pbmc_10k_v3` | human | blood | v3 (2018) | Ensembl 93 |
| `human_brain_3k` | human | brain, nuclei | the gene-expression library of a multiome dataset (2021) | Ensembl 98 |
| `neuron_1k_v3` | mouse | brain | v3 (2018) | Ensembl 93 |
| `heart_1k_v3` | mouse | heart | v3 (2018) | Ensembl 93 |
| `10k_PBMC_3p_nextgem_Chromium_X`, `5k_pbmc_v3`, `pbmc_10k_protein_v3`, `5k_pbmc_protein_v3_nextgem` | human | blood | v3 and v3.1 (2018 to 2021) | Ensembl 93 and 98 |

Two libraries were chosen by a rule written down before any result of theirs was seen. The single-nucleus library of a solid tissue: among the vendor's public datasets of healthy human solid tissue profiled as nuclei with its 3' gene-expression chemistry (standalone, or the gene-expression library of a multiome kit) whose reads the vendor publishes, the one with the fewest nuclei. The candidates were those the vendor's dataset pages and its file host list (its catalogue page refuses automated reading, so the enumeration is the search's and may be incomplete); the rule gave `human_brain_3k`, whose reads the vendor publishes only as its aligned BAM (they are read back from it: "Barcodes"). The second mouse library: the vendor's other mouse 3' v3 library of 1,000 cells published with the same software release (3.0.0) as `neuron_1k_v3`: `heart_1k_v3`.

Four libraries are counted for the first exception's fresh test (the contests experiment, "The first exception on fresh genes"), chosen by a rule of the libraries' properties written down before any result of theirs was seen. A gene is fresh where no library counted before it judges it, and a library judges a gene that its molecules reach in sufficient number, so the deeper a library the more genes it judges. The rule: among the vendor's public libraries of healthy human blood counted with the chemistry family of the counted `pbmc_1k_v3` and `pbmc_10k_v3` (3' v3 and v3.1, the barcode list the store holds) whose reads the vendor publishes as one archive of FASTQ files, those not counted yet, in decreasing size of the published reads. The candidates are those the vendor's file host serves under names its dataset pages give (its catalogue refuses automated reading, so the enumeration may be incomplete): `10k_PBMC_3p_nextgem_Chromium_X` (44.0 GB), `5k_pbmc_v3` (29.3 GB), `pbmc_10k_protein_v3` (28.6 GB), `5k_pbmc_protein_v3_nextgem` (16.7 GB) and `pbmc_1k_protein_v3` (4.7 GB); counted in that order (`sources.FRESH_ORDER`), the fourth the last the test may use. An archive that holds the reads of antibody libraries beside the gene-expression reads is read whole; the antibody reads align to no gene. These four libraries are the fresh test's alone: every other judgement by molecules (the contests' truth, the reliability of the answers) reads the other libraries.

The vendor's 2016 series of sorted blood populations is not among the candidates: its archives hold a molecular identifier of 5 bases where the chemistry has 10, so no molecule of theirs can be told apart as the experiment counts molecules. Their reads lie in the store (`raw/vendor/1.1.0/`) and are not counted.

## Steps

`steps.py` declares every step in order (`STEPS`: name, module, arguments, what it writes, what it waits for, cores, memory, hours, whether it fetches, whether it reads IDTrack, what it fans out over); `python -m idtrack_reproducibility.experiments.recount.steps` prints every concrete command of the run.

| step | what it makes | from |
| --- | --- | --- |
| `barcodes`, `fetch` | the store: the libraries' reads, the vendor's matrix, per-molecule file and analysis of each library, each assembly's genome, each release's GTF, the vendor's barcode lists | the vendor's site, Ensembl's FTP site, the vendor's installed software |
| `genes` | the release's genes (with their region: pseudoautosomal or not), merged exons, transcripts, the vendor filters' gene sets | the GTF, the truth store's assembly exceptions |
| `index` | the aligner's index of an assembly's genome, Y's pseudoautosomal copies masked | the store, the assembly exceptions |
| `prepare` | the cDNA reads, each named by its molecule (corrected cell barcode, molecular identifier) | the stored tar or BAM, read in place |
| `align` | the library's alignment to an assembly | the index, the prepared reads, the union of the assembly's releases' introns |
| `assign` | each aligned read's genes under one release and rule | the alignment, the release's GTF |
| `classes` | each aligned read's class under one release: exonic, intronic, antisense, intergenic | the assignments under `exon50`, `genebody50`, `antisense_genebody50` |
| `molecules` | each molecule's genes under one release (the stored product); the cells | the assignment |
| `names`, `updaters`, `routes`, `idtrack` | each route's answer for every gene of *a* at *b* | the gene tables, the truth store's history, chain files and HGNC file; R; IDTrack |
| `truth` | the truth table between two releases, the classes of the older release's genes | two molecule tables, the cells |
| `score` | every route scored against the truth table; the class of ids kept while their molecules moved; the genes only counting again repairs | the truth, the routes, the vendor's markers |
| `vendor` | the check against the vendor's own files at the vendor's release | the molecules, the vendor's files |
| `cost` | per library: the cost of each step beside the seconds IDTrack takes to convert the release's gene list (`costs/<library>.tsv`) | the steps' records |
| `tables` | the report's tables (`tables/`) | the scores, the checks, the costs |
| `manifest` | the repository's manifest of the store, `fetched.tsv` beside the code: address, bytes, sha256, date, Ensembl's checksum verdict, and whether the file can be fetched again byte for byte | `raw/INDEX.tsv` |

IDTrack's answers are made by `idtrack_answers.py` in a tree's environment (it imports IDTrack and the standard library only, so the expensive tables never depend on IDTrack's tree), named by the package's version (`idtrack_<version>.tsv`, ...); the symbol updaters' by `updaters.R` in family G's R environment (`environments/g_r.yml`). Each step writes only its own outputs, skips what is complete (keeping its recorded cost), and records its wall time, processor time, peak memory and the bytes it wrote in `logs/<step>_<what>.json`.

## Files

Under the data root, `experiments/recount/` (`layout.py`):

| path | what | kept |
| --- | --- | --- |
| `raw/` | the store, with `INDEX.tsv` | for good: never overwritten or removed |
| `reference/<assembly>/` | the aligner's index, `done.json` (what was masked), `junctions_<releases>.tsv` | rebuildable from `raw/` (`index`) |
| `reads/<library>/` | the prepared reads and their summary | rebuildable from `raw/` (`prepare`) |
| `align/<library>/<assembly>/` | the alignment (`Aligned.out.bam`) and the aligner's logs | kept: every later assignment pass reads it |
| `assign/<library>/<assembly>/<rule>/<release>.parquet` | per read: its genes | rebuildable (`assign`) |
| `assign/<library>/<assembly>/classes/<release>.parquet` | per read: its class | kept |
| `molecules/<library>/<assembly>/<rule>/<release>.parquet` | per molecule: its genes; `cells.tsv` | the stored product |
| `genes/<assembly>/` | gene tables, merged exons, transcripts per release | rebuildable from `raw/` (`genes`) |
| `routes/<organism>/<a>_<b>/` | each route's answers, one line per gene of *a* | the answers of IDTrack and of the updaters are kept; the others rebuildable |
| `truth/<library>/<rule>/<a>_<b>/` | `table.parquet`, `classes.tsv`, `summary.json`, `scores_<label>.tsv`, `paired_<label>.tsv`, `genes_<route>.tsv` (IDTrack's routes named by the label of its version: `genes_idtrack_<label>.tsv`), `kept_id_moved_<label>.tsv`, `markers.tsv`, `beyond_relabelling.tsv` | rebuildable from the molecules and the routes |
| `vendor/<library>.json` | the check against the vendor's files | rebuildable (`vendor`) |
| `costs/<library>.tsv`, `tables/` | counting again against converting; the report's tables | rebuildable (`cost`, `tables`) |

The pilot's own alignments (`align/pbmc_1k_v3/genome`, `genome_sjunion` and the subsamples `genome_every30*`) and what was made from them keep their names.

## The store

`store.py`. A file is fetched once and lies at the path of its address (`vendor/<the vendor's path>`, `ensembl/<Ensembl's path>`). A download streams into `<path>.part` and is continued from its end by a byte range when interrupted; the part becomes the file only when its size is the size the server announced, and never over an existing file. Every attempt appends a row to `INDEX.tsv` (path, address, time, status, bytes, sha256, the server's size and Last-Modified, the check, the error). A file of Ensembl's FTP site is checked against the folder's `CHECKSUMS` (BSD `sum`, itself fetched into the store). The vendor's barcode list, which comes with its counting software and not from an address, is added with `Store.add_local`, its origin in the row. One connection at a time, two seconds between requests, a generic client name with no contact.

## Barcodes

`barcodes.py`, `reads.py`. A barcode on the vendor's list of its chemistry (`sources.CHEMISTRY`: `3M-february-2018_TRU` for v3, `9K-LT-march-2021` for the low-throughput kit, `737K-april-2014_rc` for v1, `737K-arc-v1` for the multiome kit, each from the vendor's installed software) is kept as read. A barcode not on the list is corrected to a listed barcode one substitution away when that barcode's posterior is at least 0.975: each candidate's weight is its prior (the reads whose barcode matched it exactly, plus one) times the probability that the substituted base was misread (10^(-q/10) from its quality; an `N` is a certain misread). This is the rule of the vendor's software of 2018 as STARsolo reproduces it (`1MM_multi_Nbase_pseudocounts`). A read whose barcode is not corrected, or whose molecular identifier holds an `N`, is not counted. Molecular identifiers are not corrected: the vendor collapses identifiers one substitution apart *within a gene*, which would make the molecules depend on the release.

The reads are read in three layouts: read 1 holding barcode and molecular identifier (v2 and later); the first chemistry's `RA` file interleaving the cDNA read and the molecular identifier's read, with the barcode in the index file whose reads are as long as a barcode; and a library published only as the vendor's BAM, whose every primary record (aligned or not) gives the cDNA read as sequenced and the vendor's raw barcode and molecular identifier with their qualities (`CR`, `CY`, `UR`, `UY`; the vendor's corrected values are not read).

## Alignment

`align.py`. STAR 2.7.11b, splice-aware, on an index of the genome sequence alone, guided at mapping by the union of the annotated introns of every release of the assembly counted here (`junctions`, `--sjdbFileChrStartEnd`): every release alike, so the alignment favours none. Without them, a spliced read of a gene that has an intronless processed pseudogene aligns to the pseudogene (the pilot: 0.97 % of gene-assigned reads changed gene against an alignment guided by one release, almost all from a ribosomal protein pseudogene to its gene; 0.002 % with the union). Then two passes: the junctions the first pass finds in the reads are inserted before the second (`--twopassMode Basic`). The vendor's adapter clipping (`--clipAdapterType CellRanger4`) and score floor (`--outFilterScoreMin 30`) are applied. Only uniquely aligned reads are kept (`--outFilterMultimapNmax 1`): the vendor rescues some reads the genome places at several loci by its annotation, which would make the molecules depend on the release.

The genome is the primary assembly as stored for the assembly (`sources.GENOME_RELEASE`: release 115 for GRCh38 and GRCm39, 75 for GRCh37, 102 for GRCm38): a genome is fetched once per assembly, since the primary assembly of a GRC build does not change between Ensembl's releases of that build, and GRCh38 and GRCm39 did not change at the target release with the pseudoautosomal copies of Y masked (`par_regions`, `masked_genome`), read from Ensembl's assembly exceptions of that release (type `PAR`, the truth store's `exceptions/<release>.tsv`): Ensembl's primary assembly does not mask them (GRCh38 at 115: of Y's first pseudoautosomal region 11.6 % is `N`, its assembly gaps; of the second, none), so every read of a pseudoautosomal gene aligned to X and Y alike and was dropped. Mouse's exceptions list no pseudoautosomal copy, and nothing is masked there. The pseudoautosomal genes (`genes`: region `PAR`, a gene overlapping a region of X that the exceptions copy to Y) are reported as rows of their own.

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

The table is computed per range of barcodes of about 80 million reads (`molecules.chunks`; a molecule's reads share its barcode, so each part is complete), which holds a large library in bounded memory.

Cells: the barcodes whose number of molecules (of any gene or none, so the cells read no annotation either) is at least a tenth of the 99th percentile of the 3,000 barcodes with the most molecules, the vendor's cell calling of 2017. The truth counts the molecules of the cells of the older release's alignment.

## Classes

`truth.py`, with the thresholds of `thresholds.toml`, fixed before any full run (the file's sha256 is written into every `summary.json`). For a gene of the older release with at least 20 molecules in a library:

- **one gene**: at least 80 % of its molecules go to one gene of the newer release (its successor);
- **split**: two or more genes of the newer release get at least 20 % each;
- **nowhere**: at least 80 % are assigned to no gene, or (across assemblies) are not aligned at the newer assembly;
- **mixed**: anything else.

A gene of the newer release receives a molecule only when the release assigns the molecule to that gene alone. Each gene of the older release also carries the share of the called cells that hold at least one of its molecules (`cell_fraction`; "detected in a tenth of cells" is at least 0.1), its biotype and its successor's, whether its id is in the newer release, its region and its fold.

A class of its own, `kept_id_moved`: a gene of the *one gene* class whose id the newer release still lists while its molecules went to another id. Every route that keeps an id where it can puts these counts on the wrong gene; `kept_id_moved_<label>.tsv` lists each such gene with the molecules' evidence (its molecules, the molecules under the id they moved to and under the kept id, their shares) and every route's answer and verdict. The step `tables` publishes them across libraries and pairs in two tables, by fold: `kept_id_moved_open.tsv` (with every route's verdict, IDTrack's included) and `kept_id_moved_sealed.tsv` (the molecules' evidence alone: the kept id, the id the molecules moved to, the molecules under each), written for the judgement of a later engine and never read into a report. The sealed table holds no answer of any route, only the instrument's truth, which the fold lets both halves carry; it is published so that the judgement made when the fold is opened reads a truth that was fixed and public before it.

## The fold

Every gene of the older release (its unversioned id is the unit) belongs to an *open* or a *sealed* half: sealed when the first eight hexadecimal digits of the SHA-256 of `idtrack-fold-2026-11-30:<gene id>` are odd (`truth.fold`). Every table of truth and of scores carries a `fold` column. IDTrack's routes are scored on the open half only (`score.IDTRACK_PREFIX`) until the package is frozen; the sealed half is scored once, in the complete run. The instrument's own controls and the other routes, which use no answer of IDTrack, are scored on both halves.

## Routes

`routes.py`, `idtrack_answers.py`, `updaters.R`. For every gene of release *a*, the genes of release *b* a route puts its counts on:

| route | the answer for a gene of *a* |
| --- | --- |
| `exact_id` | its id without version, if *b* has it |
| `exact_symbol` | the gene of *b* whose name, as a matrix holds it, is the same: the GTF's `gene_name`, else the id, made unique in file order as the common readers do (`NAME`, `NAME-1`, ...) |
| `hgnchelper`, `limma` | the name after the updater (HGNChelper's `checkGeneSymbols` with its built-in table; limma's `alias2SymbolTable` with the org package), matched as `exact_symbol`; a name the updater does not know is kept |
| `seurat` | the name after the toolkit's `UpdateSymbolList` as shipped today (human), computed from HGNC's file of the data root by the knowledge experiment's rule (`experiments.knowledge.updaters.seurat_rule`, checked there against HGNC's service) |
| `hybrid_exact_symbol`, `hybrid_hgnchelper`, `hybrid_limma`, `hybrid_seurat` | the two-line recipe, the careful analyst's join of a matrix that carries both columns: the id where *b* has it, else the name (after the updater; exact where no updater is at hand) |
| `overlap` | the gene of *b* on the same sequence and strand whose exons overlap its exons by the most bases (a tie: every tied gene); across assemblies *a*'s exons are first lifted to *b*'s assembly by Ensembl's chain file in the truth store (`lift.py`: block by block, every chain, parts in gaps dropped); a sequence the chain file holds no chain for is carried unchanged when both assemblies' stored genomes hold a sequence of that name with identical bases (the same SHA-256 of its bases, `genes/<assembly>/sequences.tsv`), and its exons are dropped otherwise |
| `ensembl_walk` | the gene-level record: Ensembl's history (the core database of the target release: mapping sessions and gene events) walked from *a* to *b* through every session, every successor followed, as the accuracy harness reads it (`harness.make_queries.Truth.walk_fwd`), the ids present at *b* |
| `ensembl_walk_tiers` | where the gene-level record gives no gene at *b*, the transcript- and translation-level records: each transcript and translation of the gene at *a* walked through the same sessions, and the genes of *b* that hold the ids reached |
| `release_aware` | the release-aware baseline: the list read with the gene table of its own release (stated: *a*), joined by gene id where *b* has the id, else `ensembl_walk` |
| `release_aware_tiers` | the same with `ensembl_walk_tiers` |
| `idtrack_strict_<version>` | IDTrack asked the id at release *a* for release *b*, recorded links only (inferred links off: `inference=False`, `allow_bridges=False` before IDTrack 0.2.0): the best answer's targets |
| `idtrack_<version>` | the same with inferred links (the default) |
| `idtrack_symbol_<version>` | IDTrack asked the name at release *a* |
| `oracle` | the gene of *b* that receives most of its molecules: the ceiling |

A route that answers several genes leaves the choice to its user and is scored as dropping the gene, with whether the ceiling's gene was among its answers.

## Endpoints

`score.py`. Each molecule that *a* assigns to one gene *g* is, under a route's answer for *g*: `right` (one gene answered and *b* assigns the molecule to it), `another_gene` (one gene answered and *b* assigns the molecule to a different single gene), `placed_no_gene` (one gene answered and *b* assigns the molecule to several genes or none), `dropped_had_gene` (no gene or several answered, and *b* assigns the molecule to one gene) or `dropped_no_gene`. One rule scores every route: one answer is placed, none or several is dropped. The endpoints are the molecule-weighted shares `right` and `another_gene` per route, pair of releases, fold and part (`scores.tsv`; the parts: `main`, the headline, every gene outside the pseudoautosomal regions; `par`, the pseudoautosomal genes; `kept_id_moved`; `markers`, the ten genes of highest fold change of each graph cluster of the vendor's own analysis of the library) and, co-primary with them, the genes detected in a tenth of cells by their verdict: the route's single answer is the ceiling's gene (`right`), another gene (`misplaced`), none or several (`lost`), or the newer release gives the gene's molecules to no single gene (`no_gene_at_b`). `paired.tsv` holds each route against each baseline (the release-aware baseline, the two-line recipe, the exact joins), the paired difference on the open half with a 95 % interval from a bootstrap over genes; per gene, `genes_<route>.tsv` holds the molecules in each fate, the answer, the successor and the class. `beyond_relabelling.tsv` lists the genes whose molecules the ceiling itself misses (*b* gives them to another gene than the ceiling's, to several genes or to none): no relabelling of *a*'s matrix repairs them, only counting again; the gene model changed, not only its name.

## Retired ids by molecules

`retired.py` (step `retired`). The sequence experiment judges, for each gene id the record leaves without a successor, the gene at its place against the gene its transcripts align to; both are alignments of one sequence. This step judges both, and IDTrack's answer, by what neither is made of: the molecules. For every library counted on both sides of the change of assembly, the pair from the older assembly's last release to the target release (human from 75, mouse from 102); the units are the gene ids of that release which the target no longer lists and which hold molecules in the library at that release (in the called cells of the older alignment). Each unit's line of the sequence experiment's per-id table is read (its record's tier: `gene`, `transcript_or_translation` or `none`; `seq_named`, the gene its transcripts align to; `place_rule`, the gene at its place; the record's successors), never its IDTrack columns; IDTrack's answer is this experiment's own, read on the open half only.

**The gene at its place** is the sequence experiment's place instrument (family D1's `Locus`): the old gene's merged exons carried onto the target by Ensembl's chain file, compared with the target's gene models by exon bases on the strand; it names a gene for the classes `one` (the carried model overlaps exactly one gene) and `dominant` (one gene holds most of the overlap), and none for `several`, `below_share`, `none`, `unmapped` and `not_at_source`. It is any overlap of the carried model, not an identical place; each unit's class is in its row, and the tables are also given per class.

**Reach and rightness apart.** For each route (place, sequence, IDTrack), over the judged units (at least 20 molecules, the experiment's floor for a gene, fixed before any of these units was looked at): the units where it names exactly one gene (its reach); the units where that gene is the molecules' top gene (the gene of the target that receives most of the unit's single-gene molecules) and those where it receives at least half of the unit's molecules (its rightness where it speaks); and the share of all the judged units' molecules its genes receive, which counts a unit where it names no gene as zero. Beside them, the shares of no gene (none, or not aligned on the newer assembly) and of several genes, and for units whose record names a successor (either tier) the share the recorded successors receive.

Per fold: `retired/<label>/<organism>_units_<fold>.tsv` (every unit), `<organism>_summary_<fold>.tsv` (per library and group: `record_ends`, `recorded_successor`) and `<organism>_by_place_class_<fold>.tsv` (the same per place class). The open half holds every route; the sealed half's files hold place and sequence only (place is a rule of the engine) and are written for the judgement after the package is frozen, never read into a report.

## Checks of the instrument

`compare.py`, `vendor.py` and the pilot's report: the same release against itself (every molecule must keep its gene); the genome-only alignment against an annotation-guided one (`align --gtf-release`, junctions of a release inserted at mapping) on a part of the library, assigned by the same rule; featureCounts' assignment against STARsolo's (`GX`) on the same reads; the molecule table at the vendor's release against the vendor's own per-molecule file of the library (`molecule_info.h5`) and filtered matrix (`vendor`: our molecules restricted to the vendor's feature list, in the vendor's cells; both formats of the vendor's per-molecule file); the `vendor_2018` filter of `gtf.py` reproduces the feature list of the vendor's reference of 2018.

Of the molecules that both we and the vendor give to one gene, in the vendor's cells, the vendor's gene is ours for 99.12 to 99.97 % in six libraries (`vendor/<library>.json`, `both_same_gene` of `both_status` `one`) and for 95.52 % in `pbmc3k` (6,020,095 of 6,302,151). The vendor's gene list of `pbmc3k` (32,738 ids of `filtered_gene_bc_matrices/hg19/genes.tsv`) was dated with IDTrack 0.1.3's source inference (`API.source_inference(ids, mode="assembly_release")` on the human graph): every id lies in each of GRCh37 releases 74 to 115, the nearest release outside that band (GRCh37 73) holds 32,259 of them (margin 479), and no GRCh38 release holds more than 31,741. Release 75, the one counted on GRCh37 and the one the check is made at, lies within the band, so the release is not what lowers the agreement. The 282,056 molecules given to another gene are spread thinly: the 30 commonest pairs of the vendor's gene and ours hold 6.8 % of them, led by a gene's copy against the gene (the vendor's `RPSAP58`, ours `RPSA`, 4,208 molecules; `ATP5EP2` and `ATP5E` 905; `COX6A1P2` and `COX6A1` 570) and by HLA genes against each other (`HLA-C` and `HLA-B` 2,531), and followed by pairs of unrelated highly expressed genes (`MALAT1` and `B2M` 135); this check does not trace the rest further.

In the two mouse libraries, seven mitochondrial genes lose most of their molecules against the vendor's file (`mt-Co1`, `mt-Co2`, `mt-Atp8`, `mt-Atp6`, `mt-Co3`, `mt-Nd3`, `mt-Nd4l`; `mt-Co3` 225,960 molecules at the vendor and 16 here in `neuron_1k_v3`): 781,625 of the vendor's 14,920,640 molecules in its cells in `neuron_1k_v3` (5.24 %) and 934,003 of 14,140,570 in `heart_1k_v3` (6.61 %), about seven tenths of the vendor's mitochondrial molecules. Their reads align to two places and so are not kept ("Alignment"). The second place is one region of the nuclear genome, not a second copy of the mitochondrial sequence: of the mitochondrial sequence's 60-base words taken every 100 bases, 45 of the 46 that start between its positions 6,400 and 10,900 occur exactly on chromosome 1 (GRCm38 24,611,616 to 24,616,117; GRCm39 24,650,697 to 24,655,198), and that stretch holds the 3' ends of exactly these seven genes (`mt-Nd4`, whose 3' end lies past it, loses 8 % in `neuron_1k_v3` and 10 % in `heart_1k_v3`; the other five keep theirs to within 2 %); a shorter stretch on chromosome 2 matches positions 4,800 to 7,160, and no other nuclear sequence holds more than two of the words. Both assemblies hold the two stretches alike, so these molecules are no gene's at the older release of any pair, nor at the newer, and enter no score: the scores count the molecules the older release gives to one gene. The human libraries' mitochondrial genes keep their molecules (ours against the vendor's, summed over the 13: 0.998 to 1.16).

Across the change of assembly the gene-model overlap route carries, by its rule for sequences the chain file holds no chain for ("Routes"), the mitochondrial sequence of mouse (16,299 bases, the same in GRCm38 and GRCm39; Ensembl's chain file from GRCm38 to GRCm39 holds no chain of it; 37 genes at release 102) and twelve unplaced scaffolds of GRCh37 that GRCh38 holds unchanged under the same names (`GL000194.1`, `GL000195.1`, `GL000208.1`, `GL000213.1`, `GL000214.1`, `GL000218.1`, `GL000219.1`, `GL000220.1`, `GL000221.1`, `GL000224.1`, `GL000225.1`, `GL000226.1`; 38 genes at release 75 lie on nine of them); the human file's chain of the mitochondrial sequence lifts it as any other. Its share placed right (`exon50`, the open half outside the pseudoautosomal regions, `tables/v0.1.3/routes.tsv`): mouse 102 to 115 99.38 % (`neuron_1k_v3`) and 99.46 % (`heart_1k_v3`), beside IDTrack's 99.49 and 99.47 % and the ceiling's 99.60 and 99.61 %; human 75 to 115 97.40 to 98.16 % across the five libraries, beside IDTrack's 96.72 to 98.00 % and the ceiling's 97.66 to 98.33 %.

## Filters

`gtf.FILTERS`, applied as a labelled sensitivity analysis: `vendor_2018` keeps the genes whose biotype the vendor's references of 2016 to 2018 kept; `vendor_2020` the genes with a transcript whose gene and transcript biotypes the vendor's rule of 2020 allows and that is tagged neither `readthrough_transcript` nor `PAR`, with the biotypes Ensembl merged into `lncRNA` at release 99 counted as `lncRNA` before it, so that one rule means the same genes at every release.

## Reproduce

`idtrack-repro experiments submit recount` makes every step below ([Reproducing the paper](../reproduce.md)), after the vendor's barcode lists are added to the store once (`python -m idtrack_reproducibility.experiments.recount.barcodes --cellranger <the vendor's installed counting software>`); its steps:

<!-- steps: recount (generated by `idtrack-repro experiments plan --markdown`; do not edit) -->
| step | what | command | writes | after | cores, memory, time limit | needs |
|---|---|---|---|---|---|---|
| fetch_homo_sapiens | human's genomes (GRCh38, GRCh37) and GTFs, and its five libraries' reads and vendor files | `python -m idtrack_reproducibility.experiments.recount.cli fetch --organism {organism}` (per organism: homo_sapiens) | `raw/ensembl/release-*/gtf/{organism}/*.gtf.gz`, `raw/ensembl/release-*/fasta/{organism}/dna/*.fa.gz`, `raw/vendor/*/pbmc_1k_v3/*`, `raw/vendor/*/pbmc3k/*`, `raw/vendor/*/pbmc_10k_v3/*`, `raw/vendor/*/500_PBMC_3p_LT_Chromium_X/*`, `raw/vendor/cell-arc/*/human_brain_3k/*` |  | 1, 1 GB, 2 h | network, environment `exp_recount` |
| fetch_mus_musculus | mouse's genomes (GRCm38, GRCm39) and GTFs, and its two libraries' reads and vendor files | `python -m idtrack_reproducibility.experiments.recount.cli fetch --organism {organism}` (per organism: mus_musculus) | `raw/ensembl/release-*/gtf/{organism}/*.gtf.gz`, `raw/ensembl/release-*/fasta/{organism}/dna/*.fa.gz`, `raw/vendor/*/neuron_1k_v3/*`, `raw/vendor/*/heart_1k_v3/*` | `fetch_homo_sapiens` | 1, 1 GB, 1 h | network, environment `exp_recount` |
| genes | every release's genes (region, vendor filters), merged exons and transcripts | `python -m idtrack_reproducibility.experiments.recount.cli genes --organism {organism}` (per organism: homo_sapiens, mus_musculus) | `genes/*/*.genes.parquet`, `genes/*/*.exons.parquet`, `genes/*/*.tx.parquet` | `fetch_homo_sapiens`, `fetch_mus_musculus` | 1, 5 GB, 0.5 h | environment `exp_recount` |
| index | each assembly's aligner index, Y's pseudoautosomal copies masked by Ensembl's exceptions | `python -m idtrack_reproducibility.experiments.recount.cli index --organism {organism} --threads 16` (per organism: homo_sapiens, mus_musculus) | `reference/*/SAindex`, `reference/*/done.json` | `genes` | 16, 38 GB, 2 h | environment `exp_recount` |
| prepare | each library's cDNA reads named by their corrected barcode and molecular identifier | `python -m idtrack_reproducibility.experiments.recount.cli prepare --organism {organism} --threads 4` (per organism: homo_sapiens, mus_musculus) | `reads/*/cdna.fastq.gz`, `reads/*/cdna.summary.json` | `fetch_homo_sapiens`, `fetch_mus_musculus` | 6, 2 GB, 8 h | environment `exp_recount` |
| align | each library's alignment to each assembly, guided by the union of its releases' introns | `python -m idtrack_reproducibility.experiments.recount.cli align --organism {organism} --threads 8` (per organism: homo_sapiens, mus_musculus) | `align/*/GRC*/Aligned.out.bam`, `align/*/GRC*/Log.final.out` | `index`, `prepare`, `genes` | 8, 48 GB, 16 h | environment `exp_recount` |
| assign | every aligned read's genes under every release by three rules (featureCounts) | `python -m idtrack_reproducibility.experiments.recount.cli assign --organism {organism} --threads 8` (per organism: homo_sapiens, mus_musculus) | `assign/*/GRC*/exon50/*.parquet`, `assign/*/GRC*/genebody50/*.parquet`, `assign/*/GRC*/antisense_genebody50/*.parquet` | `align`, `genes` | 8, 5 GB, 40 h | environment `exp_recount` |
| classes | every aligned read's class under every release: exonic, intronic, antisense, intergenic | `python -m idtrack_reproducibility.experiments.recount.cli classes --organism {organism}` (per organism: homo_sapiens, mus_musculus) | `assign/*/GRC*/classes/*.parquet`, `assign/*/GRC*/classes/*.json` | `assign` | 1, 8 GB, 4 h | environment `exp_recount` |
| molecules | every molecule's genes under every release (two rules), in ranges of barcodes; the cells | `python -m idtrack_reproducibility.experiments.recount.cli molecules --organism {organism}` (per organism: homo_sapiens, mus_musculus) | `molecules/*/GRC*/exon50/*.parquet`, `molecules/*/GRC*/genebody50/*.parquet`, `molecules/*/GRC*/cells.tsv` | `assign` | 1, 19 GB, 20 h | environment `exp_recount` |
| names | every pair's genes of the older release with the names a matrix holds | `python -m idtrack_reproducibility.experiments.recount.cli names --organism {organism}` (per organism: homo_sapiens, mus_musculus) | `routes/{organism}/*/a_genes.tsv` | `genes` | 1, 2 GB, 0.5 h | environment `exp_recount` |
| updaters | the symbol updaters' answers of every pair (HGNChelper, limma) | `python -m idtrack_reproducibility.experiments.recount.rtools --organism {organism} --rscript {rscript}` (per organism: homo_sapiens, mus_musculus) | `routes/{organism}/*/updaters/versions.tsv` | `names` | 1, 2 GB, 1 h |  |
| routes | every pair's routes from the GTFs, Ensembl's record on three tiers, chain files, HGNC's file | `python -m idtrack_reproducibility.experiments.recount.cli routes --organism {organism}` (per organism: homo_sapiens, mus_musculus) | `routes/{organism}/*/exact_id.tsv`, `routes/{organism}/*/release_aware_tiers.tsv`, `routes/{organism}/*/overlap.tsv`, `routes/{organism}/*/hybrid_limma.tsv`, `genes/*/sequences.tsv` | `updaters`, `genes` | 1, 6 GB, 2 h | environment `exp_recount` |
| answers | IDTrack's answers for every pair: recorded links, inferred links, symbols | `python -m idtrack_reproducibility.experiments.recount.idtrack_answers --graph {graph} --routes {root}/routes --organism {organism} --label {label}` (per organism: homo_sapiens, mus_musculus) | `routes/{organism}/*/idtrack_{label}.tsv`, `routes/{organism}/*/idtrack_meta_{label}.json` | `names` | 2, 3 GB, 2 h | IDTrack |
| truth | every library's truth table of every pair and rule, across assemblies first | `python -m idtrack_reproducibility.experiments.recount.cli truth --organism {organism}` (per organism: homo_sapiens, mus_musculus) | `truth/*/exon50/*/table.parquet`, `truth/*/genebody50/*/table.parquet` | `molecules` | 1, 16 GB, 12 h | environment `exp_recount` |
| score | every route scored against every truth table; the class of ids kept while molecules moved | `python -m idtrack_reproducibility.experiments.recount.cli score --organism {organism} --label {label}` (per organism: homo_sapiens, mus_musculus) | `truth/*/exon50/*/scores_{label}.tsv`, `truth/*/exon50/*/kept_id_moved_{label}.tsv` | `truth`, `routes`, `answers` | 1, 16 GB, 12 h | IDTrack, environment `exp_recount` |
| retired | retired ids where the record ends, judged by molecules across the change of assembly | `python -m idtrack_reproducibility.experiments.recount.retired --organism {organism} --label {label} --answers {experiments}/sequence/products/full/{organism}/scores_{label}/answers.tsv --place {experiments}/sequence/products/full/{organism}/place.tsv.gz` (per organism: homo_sapiens, mus_musculus) | `retired/{label}/{organism}_units_open.tsv`, `retired/{label}/{organism}_summary_open.tsv`, `retired/{label}/{organism}_by_place_class_open.tsv`, `retired/{label}/{organism}_units_sealed.tsv`, `retired/{label}/{organism}_summary_sealed.tsv`, `retired/{label}/{organism}_by_place_class_sealed.tsv` | `score`, `sequence:score` | 1, 4 GB, 0.5 h | IDTrack, environment `exp_recount` |
| vendor | each library against the vendor's own per-molecule file and matrix at its release | `python -m idtrack_reproducibility.experiments.recount.cli vendor --organism {organism}` (per organism: homo_sapiens, mus_musculus) | `vendor/*.json` | `molecules` | 1, 66 GB, 2 h | environment `exp_recount` |
| cost | each library's cost of counting again beside the seconds of a conversion | `python -m idtrack_reproducibility.experiments.recount.cli cost --organism {organism}` (per organism: homo_sapiens, mus_musculus) | `costs/*.tsv` | `score`, `vendor` | 1, 1 GB, 0.5 h | environment `exp_recount` |
| tables | the report's tables of every library and pair | `python -m idtrack_reproducibility.experiments.recount.cli tables --label {label}` | `tables/{label}/routes.tsv`, `tables/{label}/pairs.tsv`, `tables/{label}/kept_id_moved_open.tsv`, `tables/{label}/kept_id_moved_sealed.tsv`, `tables/{label}/named.tsv`, `tables/{label}/vendor.tsv`, `tables/{label}/costs.tsv`, `tables/{label}/report.md` | `cost` | 1, 8 GB, 1 h | IDTrack, environment `exp_recount` |
<!-- end of steps -->

`idtrack-repro experiments publish recount` publishes the tables of `tables/<label>/`, the open summaries of `retired/<label>/` and one table of scores, `truth/pbmc_1k_v3/exon50/93_<target>/scores_<label>.tsv` (`FIGURE_SCORES` in `steps.py`): the pilot's library within GRCh38, release 93 against the target release, which the paper's second figure reads (each route's share of molecules on the right gene and on another gene, the detected genes lost and misplaced; the open half outside the pseudoautosomal regions; IDTrack as the route `idtrack_<label>`; [the paper](../paper.md#sources)). Until the run of the target release has scored that pair, the figure's panels of recounted molecules are awaited.

The headline numbers of the run with IDTrack 0.1.3 (label `v0.1.3`), rule `exon50`, the open half outside the pseudoautosomal regions; each is a value of `tables/v0.1.3/routes.tsv` (keys `library`, `rule`, `a`, `b`, `route`; columns `right`, `vs_release_aware_tiers` with `_low` and `_high`), of `tables/v0.1.3/pairs.tsv` or of `retired/v0.1.3/<organism>_summary_open.tsv`:

- Across the change of assembly, human 75 to 115 (five libraries): molecules placed right by IDTrack 96.72 to 98.00 %, by the release-aware baseline on three tiers 96.51 to 97.71 %, by gene id alone 95.93 to 97.48 %, by exact symbol 88.89 to 93.42 %, the ceiling 97.66 to 98.33 %; IDTrack's paired difference to the baseline on three tiers +0.21 to +0.41 points, every interval above zero (`route` `idtrack_v0.1.3`, column `vs_release_aware_tiers`). Mouse 102 to 115 (two libraries): IDTrack 99.47 and 99.49 %, the baseline 99.45 and 99.47 %, difference +0.02 (intervals +0.00 to +0.05).
- Within GRCh38, 93 to 115 (five human libraries): IDTrack level with the baseline on three tiers (differences −0.06 to +0.01, every interval holding zero); every identifier route 0.2 to 0.9 points under the ceiling, exact symbol 2.2 to 5.9 points under it.
- Genes whose id the later release keeps while their molecules moved to another id (`tables/v0.1.3/kept_id_moved_open.tsv`): every identifier route places them on the kept id (IDTrack included), gene-model overlap places 92 % of them right (93 to 115, the open half of seven libraries: 342 of 372).
- Retired ids where Ensembl's record ends (75 to 115, open half, `retired/v0.1.3/homo_sapiens_summary_open.tsv`, group `record_ends`): place names a gene for about half of the judged ids and that gene is the molecules' top gene nearly wherever it is named (the 10k library: named for 149 of 283, top gene for 146; the four other human libraries 50 of 50, 92 of 93, 20 of 20, 54 of 55 of those it names; mouse 12 of 13 and 13 of 14); for its class `one` 336 of 337 across the five human libraries, for `dominant` 26 of 30 (`homo_sapiens_by_place_class_open.tsv`). In the 10k library the sequence's gene is named for 182 and is the top gene for 175; IDTrack 0.1.3 answers for 86 and is right for 68.

`answers`, `score` and `tables` are made again when IDTrack's version changes; the rest only when their code or the stored files change. The store's manifest is `src/idtrack_reproducibility/experiments/recount/fetched.tsv` (`idtrack-repro experiments sources recount --store <the store of record>`).
