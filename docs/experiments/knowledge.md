# Experiment `knowledge`: published gene lists read at their date

Biology's working knowledge is kept as lists of gene symbols: marker lists of cell types, clinical signatures, gene-set collections, the genes a variant or an association is reported for. Each list was written at a date, in the symbols of that date, and is read today by matching strings, or after a symbol updater. This experiment measures, on the collections people use and with truths IDTrack did not write, how many entries no longer name their gene, how many now name another gene, how many are restored by reading each entry at its date, and what the usual repair, a symbol updater, does to symbols that were right.

The code is `idtrack_reproducibility.experiments.knowledge`; its store is `<data root>/experiments/knowledge/` (or `$IDTRACK_KNOWLEDGE_STORE`): `raw/` (every fetched file, as fetched, with `raw/index.tsv`), `tables/`, `updaters/`, `answers/<version>/`, `scores/<version>/`.

## What it measures

- **The usual repair examined**: every approved human symbol of today through each updater (a census, no sampling); the toolkit's two shipped cell-cycle lists; the published signatures; dated lists.
- **Marker databases and signatures at their date**: entries that do not resolve today, that resolve to another gene, and that a route restores, by route and by the year of the entry's publication.
- **Gene sets over versions**: the sets of MSigDB 6.0 whose genes are the same in 2026.2 (their NCBI ids carried to today's genes are equal), so that only the names moved; per route, the sets read back intact, losing a member or gaining a wrong gene (`genesets`). Every route is compared on the same members: a member undecided under any route (for a route that answers Ensembl ids, a member whose gene has no Ensembl id of the target in the committee's file) is left out for every route alike, a set left with no member is left out, and the members left out are counted in their own column (`members_undecided`; per set, `undecided`).
- **The variant archive and the association catalogue**: submitted and reported gene symbols judged by the place of the variant.

## The truths

None is written by IDTrack.

| collection | unit | truth | date of the entry |
| --- | --- | --- | --- |
| census of approved symbols | an approved symbol of HGNC's complete set | its own HGNC id | today |
| the toolkit's cell-cycle lists (`cc.genes`, `cc.genes.updated.2019`) | a list position | the committee's reading of the original list's symbol at that position (the update was made from the original) | 2016-04-08 (the publication), 2019-09-13 (the update) |
| PAM50, the 70-gene and 21-gene signatures (genefu 2.46.0) | a (symbol, NCBI gene id) pair | the NCBI id, carried to today by NCBI's `gene_history`, to HGNC by HGNC's NCBI column | the signature's publication |
| CellMarker 2.0 | a (marker as the paper wrote it, NCBI id, year) triple | the NCBI id, carried as above; UniProt (through HGNC's UniProt column) as a second vote | 30 June of the paper's year |
| PanglaoDB (2020-03-27) | a symbol | no identifier is written beside the symbol: the committee's reading of today (approved, previous, alias), marked as such | 2020-03-27 |
| MSigDB 6.0 and 2026.2 (every collection) | a (symbol, NCBI id) pair of a set, read position by position from the version's two files | the NCBI id, carried as above | the version's files |
| ClinVar | a submission (SCV) with a submitted gene symbol | the variant's place (GRCh38) against the answered gene's span at the target release | the submission's `DateLastEvaluated` (the file carries no date of submission) |
| GWAS Catalog | an association with one placed lead variant and one reported gene | its lead variant's place | the publication's date |

A truth that cannot decide (an NCBI id discontinued without successor, an NCBI gene without an HGNC entry) is a class of its own (`truth_open`), counted and shown with its share.

**Is the second identifier independent of the symbol?** `checks` reads, per collection, whether the identifier agrees with the committee's reading of the symbol today, and how often a symbol that the committee gave to its present gene only after the entry's date still comes with that gene's identifier (an identifier filled from a later table). MSigDB states that from 7.0 on, identifiers and symbols are both mapped from Ensembl's BioMart; its later versions are therefore no independent truth for their own symbols, and 6.0's pairs are its curators' reading of 2017.

## The classes of an entry today

By HGNC's record of today, with respect to the gene its truth names: `current` (the approved symbol of its gene), `renamed_unique` (not approved for any gene; a previous or alias symbol of its gene only: harmless, a lookup merely misses it), `renamed_other` (a previous or alias symbol of one other gene only), `renamed_shared` (a previous or alias symbol of two or more genes), `another_gene` (today the approved symbol of another gene), `renamed_unrecorded` (recorded for no gene today), `truth_open`. The dangerous classes are `another_gene`, `renamed_other` and `renamed_shared`. Beside the class: `exposed` (a current symbol that is also another gene's previous or alias symbol: where every route that reads synonyms is at risk), `pubs` and `pub_stratum` (NCBI's `gene2pubmed` links of the truth's gene: 0-9, 10-99, 100-999, 1000+).

## Routes

`exact`; `upper` (letter case ignored); `hgnchelper` (`checkGeneSymbols`, its shipped map); `limma_table` (`alias2SymbolTable`, org.Hs.eg.db) and `limma_all` (`alias2Symbol`: every symbol); `seurat_today` and `seurat_2019` (the toolkit's `UpdateSymbolList` as shipped today, previous symbols only, and as it stood when the updated cell-cycle list was made, alias and previous symbols; both computed from HGNC's file and checked against HGNC's REST service, the address the function asks, on every symbol the rule changes and a seeded sample of 300 it does not); `committee` (HGNC's order: approved, previous, alias); `two_line` (exact, else HGNChelper); `release_aware` (the baseline: the symbol read with Ensembl's gene table of the release at its date, Ensembl's recorded history walked to the target release (`target.TARGET`) by the benchmark's strict walk; no graph); IDTrack without a release (`idtrack_none`), at the entry's release (`idtrack_date`) and at the entry's release with recorded links only (`idtrack_date_recorded`, inferred links off: `inference=False`, `allow_bridges=False` before IDTrack 0.2.0).

**One rule scores one answer.** Every answer is read as a set of HGNC ids: a returned symbol through today's approved symbols, an Ensembl id through the committee's own Ensembl column of its quarterly file dated first after the month of the target release (`paths.hgnc_target_name`, read from the archive's listing that `fetch` keeps; 2025-10-07 for release 115, 2026-07-03 for release 116), so that the column names the target's genes. Against the truth: `right`, `tie_right` (several, the truth among them), `wrong`, `none`, `undecided`. `restored`: right where exact matching is not. `harm`: wrong where exact matching was right or answered nothing.

**Two denominators.** A route that answers symbols decides every unit with a truth; a route that answers Ensembl ids (the baseline and IDTrack's three) is `undecided` also where the truth has no Ensembl id in the committee's file of the target, or one that is no gene of the target. Each route's own rows of `rates.tsv` (`stratum_kind` `all`, `cls`, `pub_stratum`) are of the units that route decides, so a symbol route's rows and an Ensembl route's rows have different denominators and compare no route with another. The rows of `stratum_kind` `common` are of the units every route decides, the same units for every route, and `paired.tsv` gives, on those units, each of IDTrack's routes and the baseline against each symbol route: the rows right by each and by one only, and the differences of the right and harm shares, paired on the same rows, with a bootstrap over symbols (1,000 resamples, seed 20261130). A comparison of IDTrack or the baseline with a symbol route reads these. Every row of both tables counts the half's rows it leaves out as undecided (`undecided_left_out`).

## The fold

Every unit carries `fold`, `sealed` when `int(sha256("idtrack-fold-2026-11-30:" + unit)[:8], 16)` is odd, the unit being the truth's HGNC id (`HGNC:<n>`), else the second identifier as written; of a place's entry, the committee's gene where the committee reads the symbol as one gene, else the symbol (`fold.place_unit`). Every summary of the routes is written for the open half, the sealed half and both ([the fold](../fold.md); `fold.halves`): the rates (`rates.tsv`), the paired differences (`paired.tsv`) and the places' rates (`places_rates.tsv`) in their column `fold`, the gene sets (`genesets.tsv`, `genesets_sets.tsv`) in their column `members_half`, the PAM50 calls and summary (`pam50_calls.tsv`, `pam50_summary.tsv`) in their column `fold`; each row carries its judged units (`judged_units`; for PAM50, `genes_in_half`) and the units of the sealed half left out as seen (`seen_left_out`). Each published file holds the open half of every route and the sealed half and both of the routes that read no answer of IDTrack; its sealed twin beside it (`rates_sealed.tsv`, `paired_sealed.tsv`, `places_rates_sealed.tsv`, `genesets_sealed.tsv`, `genesets_sets_sealed.tsv`, `pam50_calls_sealed.tsv`, `pam50_summary_sealed.tsv`; unpublished until the fold is opened, [the sealed half](../reproduce.md#the-sealed-half)) holds the sealed half and both of IDTrack's routes and of every route compared with them. The classes and the truths' checks, which use no answer of IDTrack, read both halves. The tables of units the step `report` lists (`tables/red_rows_<collection>.tsv`, `tables/markers_another_gene.tsv`, `tables/census_changed_by_updaters.tsv`) are written by a step that reads IDTrack's answers, and which units it lists can carry them, so each publishes the units of the open half alone (column `fold`) and its sealed twin `<name>_sealed.tsv` the units held out, every route's columns filled.

## Design fixed in advance

- Units and clusters: a (symbol, second identifier) pair per collection version; intervals are Wilson's for shares and a bootstrap over symbols (1,000 resamples, seed 20261130) for the headline shares of harm and restoration.
- An entry's date is its cited publication's (CellMarker: the paper's year, read as 30 June), else the collection version's; the release at a date is the latest human release published on or before it (Ensembl's archive index; for releases it does not list, the human GTF's date plus 31 days); dates before release 48 are read at 48.
- PAM50 (`signatures`): genefu's `pam50.robust` on genefu's two cohorts (`nkis`, `vdxs`, 150 patients each), the data's genes labelled by today's approved symbol through their NCBI ids, the classifier held fixed (genefu's `intrinsic.cluster.predict` for this model: robust rescaling of each gene, Spearman correlation to each centroid, the largest), only the join of centroid symbols to data symbols varied, each route's answer read by the one rule above (a symbol through today's approved symbols, an Ensembl id through the committee's file of the target); the truth is genefu's own join by NCBI id. Patients are the units; reported: patients reassigned (Wilson) and Cohen's kappa against the truth's calls. The classifier needs every gene, so each route is run for each half: on the centroid genes of the half it joins by its own answer, and every other centroid gene (of the other half, or seen) it joins as the truth joins it, its answer unread (`joined_as_truth` counts them); a half's calls differ from the truth's by what the route does on that half's genes alone.
- ClinVar and the GWAS Catalog (`places`): a ClinVar gene is on place when its span overlaps the variant, near within 5 kb; a GWAS reported gene is wrong when on another chromosome or more than 5 Mb from its lead variant; variants inside two or more genes at the target are a stratum of their own (`place_genes` 2: ambiguous by place).

## How to run

```
python -m idtrack_reproducibility.experiments.knowledge.fetch
python -m idtrack_reproducibility.experiments.knowledge.exports --rscript <Rscript>   # seurat_cc.R and genefu_export.R
python -m idtrack_reproducibility.experiments.knowledge.tables
python -m idtrack_reproducibility.experiments.knowledge.places build
python -m idtrack_reproducibility.experiments.knowledge.updaters run --rscript <Rscript>
python -m idtrack_reproducibility.experiments.knowledge.updaters check
python -m idtrack_reproducibility.experiments.knowledge.baseline
python -m idtrack_reproducibility.experiments.knowledge.answers --graph <graph> --version <label>   # in IDTrack's environment
python -m idtrack_reproducibility.experiments.knowledge.score --version <label>
python -m idtrack_reproducibility.experiments.knowledge.places score --version <label>
python -m idtrack_reproducibility.experiments.knowledge.signatures --version <label>
python -m idtrack_reproducibility.experiments.knowledge.genesets --version <label>
python -m idtrack_reproducibility.experiments.knowledge.checks --version <label>
python -m idtrack_reproducibility.experiments.knowledge.report --version <label>
```

The R steps need R with Seurat, HGNChelper, limma and org.Hs.eg.db (the tool comparison's R environment, `environments/g_r.yml`). Only `answers` and the four scoring steps depend on IDTrack; a new package version remakes those alone.

## What is stored for good and what is rebuilt

Stored for good (`raw/`): every fetched file and response, never overwritten: written under a temporary name of its own and then renamed, never into a file or a link that is there; a refused answer kept as `failed/<name>.<time>`, a second one of the same second as `failed/<name>.<time>.2` (`idtrack_reproducibility.rawfile`). A refusal (a status other than 200) is the source's answer of its day and is fetched once: a later run sends no request for the name and prints it, and `python -m idtrack_reproducibility.experiments.knowledge.fetch --retry-refused` asks the refused names again by hand, the later answer kept beside the earlier; a transfer that broke off is no answer and is asked again. A body shorter than its announced length is a failed attempt too; a file found under its name without its index row (a run stopped between the two) is recorded from its bytes and not asked again; an index row cut short by a stopped run stays as a line of its own, and the readers leave it out. Rebuilt from them: `tables/`, `updaters/` (the R tools' answers depend on the installed tools' versions, written in `updaters/r_tools.tsv.meta`), `answers/`, `scores/`.

## Reproduce

`idtrack-repro experiments submit knowledge` makes every step below ([Reproducing the paper](../reproduce.md)); its steps:

<!-- steps: knowledge (generated by `idtrack-repro experiments plan --markdown`; do not edit) -->
| step | what | command | writes | after | cores, memory, time limit | needs |
|---|---|---|---|---|---|---|
| fetch | the cell-cycle objects and records, the casebook, HGNC's dated sets, genefu, MSigDB, gene2pubmed, ClinVar, the GWAS Catalog, Ensembl's FTP listings | `python -m idtrack_reproducibility.experiments.knowledge.fetch` | `raw/hgnc_complete_set_2020-07-01.txt`, `raw/hgnc_quarterly_listing.json`, `raw/hgnc_complete_set_*.txt`, `raw/msigdb.v*.gmt`, `raw/gene2pubmed.gz`, `raw/clinvar_submission_summary.txt.gz`, `raw/clinvar_variant_summary.txt.gz`, `raw/gwas-catalog-associations-full.zip`, `raw/genefu_2.46.0.tar.gz`, `raw/ensembl_ftp_release-*_gtf_homo_sapiens.html` |  | 1, 1 GB, 0.5 h | network |
| exports | the toolkit's shipped cell-cycle lists and genefu's signatures and cohorts, by R | `python -m idtrack_reproducibility.experiments.knowledge.exports --rscript {rscript}` | `tables/seurat_cc.tsv`, `tables/seurat_cc.tsv.meta`, `tables/genefu/pam50_centroids.tsv` | `fetch` | 1, 2 GB, 0.5 h |  |
| tables | the entries of every collection with the truth each writes beside the symbol | `python -m idtrack_reproducibility.experiments.knowledge.tables` | `tables/entries.tsv.gz`, `tables/memberships.tsv.gz`, `tables/msigdb_6.0_sets_left_out.txt`, `tables/msigdb_2026.2.Hs_sets_left_out.txt` | `fetch`, `exports` | 1, 3 GB, 0.5 h |  |
| places | ClinVar's submitted symbols and the GWAS Catalog's reported genes with their places | `python -m idtrack_reproducibility.experiments.knowledge.places build` | `tables/places_entries.tsv.gz`, `tables/places_counts.tsv` | `fetch` | 1, 2 GB, 0.5 h |  |
| updaters | the symbol updaters' answers: HGNChelper, limma, the toolkit's two rules | `python -m idtrack_reproducibility.experiments.knowledge.updaters run --rscript {rscript}` | `updaters/symbols.txt`, `updaters/r_tools.tsv.gz`, `updaters/r_tools.tsv.meta`, `updaters/org_hs_alias.tsv.gz`, `updaters/org_hs_symbol.tsv.gz`, `updaters/seurat_rules.tsv.gz` | `tables`, `places` | 1, 1 GB, 0.5 h |  |
| rest_check | the toolkit's rule against HGNC's REST service: every symbol it changes, 300 not | `python -m idtrack_reproducibility.experiments.knowledge.updaters check` | `updaters/seurat_rest_check.tsv`, `raw/hgnc_rest/prev_symbol/*.json` | `fetch` | 1, 1 GB, 0.5 h | network |
| baseline | the release-aware baseline: each symbol in Ensembl's GTF of its date, walked to the target | `python -m idtrack_reproducibility.experiments.knowledge.baseline` | `updaters/release_aware.tsv.gz` | `tables`, `places` | 1, 8 GB, 0.5 h |  |
| answers | IDTrack's answers without a release, at the entry's release, recorded links only | `python -m idtrack_reproducibility.experiments.knowledge.answers --graph {graph:homo_sapiens} --version {label}` | `answers/{label}/answers.tsv.gz`, `answers/{label}/manifest.json` | `tables`, `places` | 1, 4 GB, 1.5 h | IDTrack |
| score | every route on every entry: its class, outcome, restored and harm; the rates; the paired differences on the units every route decides | `python -m idtrack_reproducibility.experiments.knowledge.score --version {label}` | `scores/{label}/lines.tsv.gz`, `scores/{label}/rates.tsv`, `scores/{label}/rates_sealed.tsv`, `scores/{label}/paired.tsv`, `scores/{label}/paired_sealed.tsv` | `tables`, `updaters`, `baseline`, `answers` | 1, 3 GB, 0.5 h | IDTrack |
| places_score | every route's gene placed against the variant at the target release | `python -m idtrack_reproducibility.experiments.knowledge.places score --version {label}` | `scores/{label}/places_lines.tsv.gz`, `scores/{label}/places_rates.tsv`, `scores/{label}/places_rates_sealed.tsv` | `places`, `updaters`, `baseline`, `answers` | 1, 18 GB, 0.5 h | IDTrack |
| signatures | PAM50 calls on genefu's two cohorts with only the join varied | `python -m idtrack_reproducibility.experiments.knowledge.signatures --version {label}` | `scores/{label}/pam50_calls.tsv`, `scores/{label}/pam50_summary.tsv`, `scores/{label}/pam50_calls_sealed.tsv`, `scores/{label}/pam50_summary_sealed.tsv` | `score` | 1, 1 GB, 0.5 h | IDTrack |
| genesets | MSigDB 6.0's sets whose genes are 2026.2's, read back by each route | `python -m idtrack_reproducibility.experiments.knowledge.genesets --version {label}` | `scores/{label}/genesets.tsv`, `scores/{label}/genesets_sets.tsv`, `scores/{label}/genesets_sealed.tsv`, `scores/{label}/genesets_sets_sealed.tsv` | `score` | 1, 3 GB, 0.5 h | IDTrack |
| checks | whether each collection's second identifier was filled from its symbol | `python -m idtrack_reproducibility.experiments.knowledge.checks --version {label}` | `scores/{label}/second_id_checks.tsv` | `score` | 1, 2 GB, 0.5 h | IDTrack |
| report | the red rows of every list, the markers that name another gene, the updaters' census | `python -m idtrack_reproducibility.experiments.knowledge.report --version {label}` | `scores/{label}/tables/red_rows_*.tsv`, `scores/{label}/tables/markers_another_gene.tsv`, `scores/{label}/tables/census_changed_by_updaters.tsv`, `scores/{label}/tables/markers_another_gene_sealed.tsv`, `scores/{label}/tables/census_changed_by_updaters_sealed.tsv` | `score` | 1, 1 GB, 0.5 h | IDTrack |
<!-- end of steps -->

`{rscript}` is the Rscript of `environments/g_r.yml` (HGNChelper, limma, org.Hs.eg.db, Seurat). `exports` makes the two tables R exports: `tables/seurat_cc.tsv` (`seurat_cc.R`) and `tables/genefu/` (`genefu_export.R`, on genefu's stored tarball extracted into `tables/genefu_extract/`). The headline tables (`PUBLISH` in `steps.py`) are those to compare with a new run.
