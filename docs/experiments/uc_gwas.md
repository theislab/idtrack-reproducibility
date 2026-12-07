# Experiment `uc_gwas`: the genes that association studies reported, read at their date

The association catalogue (the GWAS Catalog) keeps, for every association a paper published, the genes the authors reported at its lead variant (`REPORTED GENE(S)`). People take "the genes at the loci" from this column for gene-set analyses, for target prioritisation and for reviews, and a widely used enrichment tool serves a library of trait gene sets made from it. The authors wrote the names of their day: open-reading-frame names, NCBI's provisional `LOC` names, clone-based names of non-coding genes (`RP11-…`, `AC012345.1`), names of fused genes, Ensembl ids. This experiment measures, against truths IDTrack did not write, how many reported genes each route reads to the right gene of today, what the careful routes reach without IDTrack, what IDTrack adds to them and what it gets wrong, and whether reading the names right changes an enrichment analysis that uses the library made from the column.

The code is `idtrack_reproducibility.experiments.uc_gwas`; its store is `<data root>/experiments/uc_gwas/` (or `$IDTRACK_UC_GWAS_STORE`): `raw/` (every file this experiment fetched, as fetched, with `raw/index.tsv`), `tables/`, `routes/`, `answers/<version>/`, `scores/<version>/`, `control/`. The catalogue's file (the file of 2026-11-19), HGNC's complete set of the target release (its quarterly file dated first after the release's month, `knowledge.paths.hgnc_target_name`) and MSigDB 2026.2 are the `knowledge` experiment's, read from its store (`knowledge.fetch` fetches them). The sources, with their checksums and whether each can be fetched again byte for byte, are listed in `src/idtrack_reproducibility/experiments/uc_gwas/sources.tsv`.

## The units

A unit is a reported string of one paper (`PUBMEDID`): the associations whose lead variant is one variant placed on GRCh38, their `REPORTED GENE(S)` split on `,`, `;` and ` x `, with `NR`, `NA` and `intergenic` dropped. A unit keeps every lead variant of the paper that reports the string, the paper's date (the release at the date is the latest Ensembl release published on or before it, 48 for earlier dates) and the kind of string (`approved` today, `loc`, `clone`, `accession`, `orf`, `cdna`, `readthrough`, `other`). `changed` marks the units whose string is no approved symbol of today: the units exact matching cannot read. In the file of 2026-11-19 the column is filled for associations added to the catalogue up to 2021; later additions carry mapped genes only.

**The fold and the later part.** Every unit carries `fold` by its paper (`sealed` when `int(sha256("idtrack-fold-2026-11-30:" + <PubMed id>)[:8], 16)` is odd) and `part` by the date its associations were first added to the catalogue: `through_2020` (the catalogue as it stood at the end of 2020) or `added_2021_on` (what later releases added). A unit is held out when its paper's fold is sealed or any unit of its paper is of the later part, so that each paper, the judged unit of every table, lies in one half. IDTrack's answers are computed and stored for every unit; they hold both halves and are declared sealed (`answers/<version>/answers.tsv.gz`, `self_dating.tsv.gz` and `control.tsv.gz`). Every route is scored for three halves ([the fold](../fold.md); `fold.halves` by paper; column `scope`): `open` (the units not held out), `sealed` (the units held out, without the papers on the list of what was seen) and `both`; each row of the rates carries its judged units (`judged_units`, the papers of the cell) and the papers left out as seen (`seen_left_out`). Every comparison with IDTrack is paired on the units of one half. **The composed routes are sealed as IDTrack's are** ([the fold](../fold.md#which-half-each-stated-number-reads), point 3; `routes.ROUTE_SOURCES`, `control.ROUTE_SOURCES`): `composite` and `composite_alive` try several sources in turn, `ncbi_today` and `loc_ncbi` carry NCBI's GeneID to Ensembl by NCBI's `gene2ensembl`, else by the committee's Ensembl column, and the control's `id_then_committee` reads the id, else the symbol by the committee's checker; every other route reads one source. The routes that are not sealed are also scored on every unit (`every_unit`) and on the later part apart (`added_2021_on`). The summaries (`rates.tsv`, `paired.tsv`, `years.tsv`, `chance.tsv`, `papers.tsv`, `tiers.tsv`) hold the open half of every route and every scope of the routes that are not sealed; their sealed twins (`rates_sealed.tsv`, `paired_sealed.tsv`, `years_sealed.tsv`, `chance_sealed.tsv`, `papers_sealed.tsv`, `tiers_sealed.tsv`; unpublished until the fold is opened, [the sealed half](../reproduce.md#the-sealed-half)) hold the sealed half and both of every route, the sealed routes' among them. `years.tsv` carries each year's papers (its judged units) and the papers left out as seen; `papers.tsv` counts, per subset of units, the papers whose every unit a route places within 1 Mb (`every_unit_within_1mb`) and those whose every unit it answers (`every_unit_answered`: one gene or several, placed or not); `tiers.tsv` tallies, per half, the step or tier that answered each unit of `release_aware`, `archive_nearest` and `composite`. The enrichment and the named examples read the units that are not held out.

## The routes

Each answer is a set of Ensembl genes of the target release (several genes: a tie, not a single answer).

| route | what it does |
| --- | --- |
| `exact` | the string as an approved symbol of the committee (HGNC) today |
| `committee` | the committee's checker: approved, else the genes with it as previous symbol, else as alias. The two-line recipe of the experiments (by id, else by symbol after an updater) is this route here: the column holds no id |
| `ncbi_today` | NCBI's gene table of today as an updater: official symbol, else synonym; GeneID to Ensembl by `gene2ensembl`, else the committee's Ensembl column |
| `loc_ncbi` | `LOC<n>` read as NCBI GeneID n, carried by `gene_history` |
| `ensembl_id` | a string that is an Ensembl gene id, walked through Ensembl's record from the release at the date (or the nearest release where it is a gene) |
| `release_aware` | the string as a gene name of the primary assembly in Ensembl's gene table of the release at the paper's date, each gene walked to the target through Ensembl's record in three tiers: the gene's own history (the benchmark's strict walk with living ids), else the history of its transcripts, else of its translations |
| `release_prev` | the same with the table of the release before (one release off) |
| `archive_nearest` | the same with the table nearest the date that holds the string as a gene name (the release found by hand, by looking in every archived table) |
| `composite` | the careful recipe, each source for the names its maker wrote: `ensembl_id`, else `committee`, else `loc_ncbi`, else `release_aware`, else `archive_nearest` |
| `composite_alive` | `committee`, else the newest archived table that holds the name, its genes kept where they are genes of the target, else `loc_ncbi` (the order of an earlier reading of these data) |
| `idtrack_none` | IDTrack without a release |
| `idtrack_date` | IDTrack given the release at the paper's date |
| `idtrack_date_recorded` | the same with Ensembl's recorded history only (inferred links off, `inference=False` (`allow_bridges=False` before IDTrack 0.2.0)) |
| `idtrack_self` | IDTrack dated by itself: where `API.date_list` places the paper's whole list of reported strings, read at its range (on a tree with `API.source_inference`, the first origin of its band), the list read there; the report gives the distance of the self-dating from the release at the paper's date from the range's newest release, and from its oldest beside it (`self_dating.tsv.gz`, `release_read`) |

## The truths

None is written by IDTrack.

- **Place**, independent of every naming: the paper's own lead variants against the spans of the genes of the target release's primary assembly, in three strengths: `on` (the answered gene holds a lead variant), `nearest` (on, or no gene of the target lies closer to that variant), `within_1mb`. The permissive truth counts a host gene or a neighbour as right; the strict ones do not, but they also call wrong a reported gene that the authors chose over a nearer one: the share of approved symbols of today that each truth calls right, read exactly, is printed as its ceiling. A chance floor gives each route's answers to the units in a shuffled order.
- **NCBI's official symbol at the paper's date**: the GeneID whose official symbol the string was in the newest of NCBI's dated annotation packages on or before the date, carried to today by NCBI's `gene_history`, and to every Ensembl gene of the target that NCBI's `gene2ensembl` or the committee's Ensembl column links to it (where the two links differ, both count as right: the truth judges the GeneID, not one of its links). It judges only units whose string was the official symbol of exactly one GeneID then, and it is not independent of the routes that read NCBI's tables (`ncbi_today`, `loc_ncbi`, the composite's step `loc_ncbi`).

**One rule scores one answer**: `none`, `no_place` (no answered gene on the primary assembly of the target), `tie`, or the single gene's place (`on`, `nearest`, `near`, `far`: more than 1 Mb away or on another chromosome). By NCBI's truth: `right`, `wrong`, `tie`, `none`, `undecided`. **Harm** of a route against another: its single answer is far from the variant (or wrong by NCBI's truth) where the other was right or answered nothing.

## Design fixed in advance

- Units: (paper, reported string); natural cluster: the paper. Shares carry a 95 % interval from a bootstrap that resamples the papers with all their units (the percentile interval of 1,000 draws, seed 20261130; [the fold](../fold.md#which-half-each-stated-number-reads), point 1), since a paper contributes several units to a share (`experiments/unit_bootstrap.py`); paired differences between two routes carry a bootstrap over papers (1,000 resamples, seed 20261130).
- Headline: the paired difference `idtrack_date` minus `composite` on the changed open units, within 1 Mb and nearest, with the harm of each beside it; then every route on all open units; by year of publication; by kind of string.
- Named cases by rules fixed before looking (`examples`): the strings that the most papers report among the units only IDTrack places on or nearest to the variant (the composite not within 1 Mb), the reverse, and the units where IDTrack's single answer is far while the composite is within 1 Mb; and one rule per fault class of the released package (the writer of a name, a dated reading that NCBI's truth calls wrong, a reading through a bridge or a synonym that lands away from the variant, a tie away from the variant).

## The end-to-end demonstration (`enrich`)

Enrichr's library `GWAS_Catalog_2019` holds one gene set per trait of the catalogue, its members the reported genes in upper case. A user asks it with a list of today's symbols, and a member that is no symbol of today is never hit. Each member is mapped to the catalogue's units of its trait (the trait's name and the member, letter case ignored); four versions of the library are asked with the same queries (MSigDB 2026.2's hallmark and Reactome sets, today's symbols) by the library's own test (one-sided Fisher's exact test, Benjamini-Hochberg over the traits of each query, q < 0.05, at least two genes shared): `published` (the members as written) and the members re-read by `committee`, `composite` and `idtrack_date`, each answer written as today's approved symbol of its gene. A member is re-read only where the route gives one gene for it, and only from units that are not held out; every other member stays as written in every version. The outcome is the (query, trait) pairs found, gained and lost against the published library and against the composite. Each gained pair is judged by the re-read members the query hits: on or nearest to their lead variant, within 1 Mb, far, or none hit (a pair gained through the set's size or through the correction for the other traits).

## The control (`control`)

gnomAD v2.1.1's gene constraint (GRCh37; Ensembl 75's gene ids, symbols and canonical transcripts) joined to the genes of the target release, where an id route is expected to be safe. The truth is gnomAD's own: v4.1's constraint table assigns the v2 row's canonical transcript to a GRCh38 gene; a second check is the agreement of v2's and v4.1's LOEUF on each route's pairs. Routes: the symbol exact and by the committee's checker, the id where it is a gene of the target, the id walked through Ensembl's record in three tiers, the id else the symbol (the two-line recipe), IDTrack from the id and from the symbol (from release 75). The unit's fold is by its Ensembl 75 gene id; every route is scored for the open half, the sealed half and both (column `fold`), the sealed half and both of IDTrack's routes and of the routes compared with them in the sealed twin `control_sealed.tsv`.

## How to run

```
python -m idtrack_reproducibility.experiments.knowledge.fetch --only gwas-catalog-associations-full.zip hgnc_target msigdb.v2026.2.Hs.symbols.gmt
python -m idtrack_reproducibility.experiments.uc_gwas.fetch
python -m idtrack_reproducibility.experiments.uc_gwas.fetch --import-local <name> <file> <address> <time> <sha256>   # only for a file fetched before
python -m idtrack_reproducibility.experiments.uc_gwas.units
python -m idtrack_reproducibility.experiments.uc_gwas.routes
python -m idtrack_reproducibility.experiments.uc_gwas.answers --graph <graph> --version <label>   # in IDTrack's environment
python -m idtrack_reproducibility.experiments.uc_gwas.score --version <label>
python -m idtrack_reproducibility.experiments.uc_gwas.examples --version <label>
python -m idtrack_reproducibility.experiments.uc_gwas.enrich --version <label>
python -m idtrack_reproducibility.experiments.uc_gwas.control routes
python -m idtrack_reproducibility.experiments.uc_gwas.control answers --graph <graph> --version <label>   # in IDTrack's environment
python -m idtrack_reproducibility.experiments.uc_gwas.control score --version <label>
python -m idtrack_reproducibility.experiments.uc_gwas.report --version <label>
```

`steps.STEPS` declares the same steps for the spine ([Reproduce](#reproduce)). The gnomAD files are fetched from their addresses in `sources.tsv` (fixed release files) by `fetch` where the store lacks them, or taken into the store with `--import-local`. Only `answers`, `control answers` and the steps after them depend on IDTrack: a new version of the package remakes those alone. The step `routes`, which loads every archived gene table, needs about 6 GB of memory and three minutes. The step `answers` took 2:07 hours and 3.7 GB at most with IDTrack 0.2.0 on the graph to release 116 (2026-12-05), 1:57 of it the self route, which reads each paper's strings at every release of its list's range. Every other step needs less than 4 GB and a few minutes on one core.

## What is stored for good and what is rebuilt

Stored for good (`raw/`): every fetched file and response, never overwritten: written under a temporary name of its own and then renamed, never into a file or a link that is there; a refused answer kept as `failed/<name>.<time>`, a second one of the same second as `failed/<name>.<time>.2` (`idtrack_reproducibility.rawfile`). A body shorter than its announced length is a failed attempt too; a file found under its name without its index row (a run stopped between the two) is recorded from its bytes and not asked again; an index row cut short by a stopped run stays as a line of its own, and the readers leave it out. Rebuilt from them and from the data root: `tables/`, `routes/`, `control/`, `answers/`, `scores/`.

## Reproduce

`idtrack-repro experiments submit uc_gwas` makes every step below ([Reproducing the paper](../reproduce.md)), after the knowledge experiment's `fetch` and the committees' records experiment's `bioc`, whose files it reads; its steps:

<!-- steps: uc_gwas (generated by `idtrack-repro experiments plan --markdown`; do not edit) -->
| step | what | command | writes | after | cores, memory, time limit | needs |
|---|---|---|---|---|---|---|
| fetch | Enrichr's libraries, Europe PMC's records, gnomAD's constraint files (`sources.tsv`) | `python -m idtrack_reproducibility.experiments.uc_gwas.fetch` | `raw/gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz`, `raw/gnomad.v4.1.constraint_metrics.tsv` |  | 1, 2 GB, 0.5 h | network |
| units | the reported genes of the catalogue's associations, one unit per study and gene | `python -m idtrack_reproducibility.experiments.uc_gwas.units` | `tables/units.tsv.gz`, `tables/papers.tsv.gz`, `tables/units_counts.tsv` | `knowledge:fetch` | 1, 2 GB, 0.5 h |  |
| routes | the routes without IDTrack: each reported gene read at its date by the tables | `python -m idtrack_reproducibility.experiments.uc_gwas.routes` | `routes/answers.tsv.gz` | `units`, `knowledge:fetch` | 1, 7 GB, 0.5 h |  |
| answers | IDTrack's answers for every unit and the self-dating of each paper's genes | `python -m idtrack_reproducibility.experiments.uc_gwas.answers --graph {graph:homo_sapiens} --version {label}` | `answers/{label}/answers.tsv.gz`, `answers/{label}/self_dating.tsv.gz`, `answers/{label}/manifest.json` | `units` | 1, 5 GB, 4.5 h | IDTrack |
| score | every route's outcome per unit, the rates, paired differences, years, tiers | `python -m idtrack_reproducibility.experiments.uc_gwas.score --version {label}` | `scores/{label}/lines.tsv.gz`, `scores/{label}/rates.tsv`, `scores/{label}/paired.tsv`, `scores/{label}/years.tsv`, `scores/{label}/chance.tsv`, `scores/{label}/papers.tsv`, `scores/{label}/tiers.tsv`, `scores/{label}/rates_sealed.tsv`, `scores/{label}/paired_sealed.tsv`, `scores/{label}/years_sealed.tsv`, `scores/{label}/chance_sealed.tsv`, `scores/{label}/papers_sealed.tsv`, `scores/{label}/tiers_sealed.tsv` | `routes`, `answers`, `authority_record:bioc` | 1, 3 GB, 0.5 h | IDTrack |
| examples | the named examples by the rules of the document | `python -m idtrack_reproducibility.experiments.uc_gwas.examples --version {label}` | `scores/{label}/examples.tsv` | `score` | 1, 2 GB, 0.5 h | IDTrack |
| enrich | the enrichment test on the catalogue's libraries, each route's genes | `python -m idtrack_reproducibility.experiments.uc_gwas.enrich --version {label}` | `scores/{label}/enrich/members.tsv.gz`, `scores/{label}/enrich/terms.tsv`, `scores/{label}/enrich/pairs.tsv.gz`, `scores/{label}/enrich/summary.tsv` | `score`, `fetch`, `knowledge:fetch` | 1, 4 GB, 0.5 h | IDTrack |
| control_routes | the control: gnomAD's constraint tables joined across their two releases | `python -m idtrack_reproducibility.experiments.uc_gwas.control routes` | `control/rows.tsv.gz` | `fetch` | 1, 5.6 GB, 0.5 h |  |
| control_answers | IDTrack's answers for the control's rows | `python -m idtrack_reproducibility.experiments.uc_gwas.control answers --graph {graph:homo_sapiens} --version {label}` | `answers/{label}/control.tsv.gz` | `control_routes` | 1, 4 GB, 0.5 h | IDTrack |
| control_score | the control scored | `python -m idtrack_reproducibility.experiments.uc_gwas.control score --version {label}` | `scores/{label}/control.tsv`, `scores/{label}/control_sealed.tsv` | `control_answers` | 1, 2 GB, 0.5 h | IDTrack |
| report | the summary of the experiment | `python -m idtrack_reproducibility.experiments.uc_gwas.report --version {label}` | `scores/{label}/summary.txt` | `score`, `examples`, `enrich`, `control_score` | 1, 2 GB, 0.5 h | IDTrack |
<!-- end of steps -->

`fetch` fetches gnomAD's two constraint files from their addresses where the store does not hold them. The headline tables (`PUBLISH` in `steps.py`) are those to compare with a new run.
