# What a pinned vocabulary removes

The largest single-cell data portal, CZ CELLxGENE Discover, requires every hosted dataset to name its genes by the Ensembl ids of one pinned annotation release (its dataset schema, "Required Gene Annotations": "ENSEMBL identifiers are required for genes ... to ensure that all datasets measure the same features and can therefore be integrated"). When it moves the pin it migrates every dataset: the ids that the new reference lacks are removed from the matrices, except a few that its curators rename by a table. Stability of the schema is a real reason for the pin: one vocabulary across all datasets is what lets a user query and integrate them. The experiment asks what the removed ids were: how many had a successor that Ensembl's own record names, how many have one gene at their place in the new annotation, what the nomenclature committees say of their names, and how much they held (in how many datasets they were measured, in how many cells they were non-zero). It also scores, per removed id, what the portal did and what other policies would have done, so that a later truth (the same reads counted at both pins) can say which policy is right for which class.

## State

Human and mouse are judged, both migrations whole; the numbers of [the pilot](#the-pilot) are of IDTrack 0.1.3 with its graphs to release 115. Rat's 7,306 ids and the fly's 42 are counted only: rat's judgement needs a graph of a held-out organism, and the fly is not an organism of the benchmarks.

## The lists

The portal's curation repository (`chanzuckerberg/single-cell-curation`) keeps, in `cellxgene_schema_cli/cellxgene_schema/migrate.py`, the list `DEPRECATED_FEATURE_IDS` (the ids removed from every dataset by `utils.remove_deprecated_features`, "Filter out genes that don't appear in the approved annotation") and the dictionary `GENCODE_MAPPER` (the ids renamed by `utils.remap_deprecated_features`). Two changes of pin are read, each at the commit that put its lists into `migrate.py` (`fetch.COMMITS`):

| migration | commit | pins | references compared |
| --- | --- | --- | --- |
| `schema_5_0` | `a91bec5b7f` (2024-02-27, "add Schema 5.0 migration mappings, automated and from Lattice") | GENCODE v38 / vM27 (Ensembl 104) to v44 / vM33 (Ensembl 110) | `ontology_files/genes_<organism>.csv.gz` at `0a32cb1f1e` (the last before the bump) and `00549644be` (the bump) |
| `schema_7_0` | `8cff481718` (2025-10-21, the automated update of `migrate.py` for schema 7.0.1) | v44 / vM33 (110) to v48 / vM37 (114) | `gencode_files/genes_<organism>.csv.gz` at `cf07ac74c5` (the last before the bump) and `3204c2578b` (the bump) |

`lists` reads both files as Python syntax (the module is never run) and checks that each list is exactly the difference of the portal's two gene references: an id of the old reference that the new one lacks. The rule the renames follow is stated in the repository's issue 572 (opened 2023-07-25), quoted in the pilot's report: a removed id "will be evaluated and retained with a revised gene ID if: the transcript IDs ... attributed to that gene match exactly to a _future_ gene ID AND/OR the seqname (chromosome), start, stop, and strand all match exactly to a _future_ gene ID AND the matching _future_ gene ID must not be present in the _current_ version", and of merges: "the curation team may "wish" the deprecated gene ID would have been the one to retain, but we will defer to the annotation resources."

## The readings

`truth` reads, for every removed human and mouse id, from files none of which IDTrack wrote: the gene and transcript tables of every release's GTF and the history tables of Ensembl's core database of the target release (the data root's truth, read only), the GTFs of the pins (fetched into the store), HGNC's and MGI's current files. The classes are fixed in `classes.tsv` (sha256 below) before any count:

- **The record, in three tiers.** The gene-level record: Ensembl's gene events walked from the old pin's release to the new pin's (the strict walk with living ids of the accuracy harness, `harness.make_queries.Truth`). Where it names no gene of the new pin, the transcript- and translation-level record: the removed gene's own transcript and protein ids at the old pin, walked through the transcript and translation events of the same sessions, to the genes of the new pin that hold them. Only an id that neither tier carries is "without a recorded successor". Classes: `merged_into_present` (one successor, a gene the old pin already holds: a dataset holds both, and the counts could have been summed), `replaced` (one successor, a new id), `split` (several), the same three with the prefix `tx_` for the second tier, `successor_not_in_pin`, and, without a successor, by the place: `no_successor_place_one`, `_several`, `_partial`, `_none`.
- **The place**: the old model (merged exons in the old pin's GTF) against every gene of the new pin's GTF on the same sequence and strand by shared exonic bases; `place_one` when exactly one gene holds at least half of the old model's bases. The judgement by place is within one assembly, so it is not independent of place for any rule that reads coordinates (the portal's rule among them); the judge of inferred links is sequence, which the complete run takes from the sequence experiment.
- **The portal's rule** (`two_file`), as issue 572 states it, computed on Ensembl's GTF tables of the two pins (GENCODE's genes are Ensembl's on the primary assembly); `two_file_any` drops the condition that the matching gene be new.
- **The committees**: an approved HGNC or MGI entry that names the removed id as its Ensembl gene (`living_same_id`), an approved entry whose symbol is the id's name at the old pin (`living_other_id`, with whether its Ensembl gene is in the new pin), the name among withdrawn symbols (`withdrawn`), no name (`no_name`). The committees' files are today's; they judge no link that used a name.
- **The region** of each id at the old pin (the primary assembly or a patch), the old biotype beside the biotype of the successor and of the gene at the place.
- **The fold**: the lineage of an id is the set of gene ids joined to it by recorded gene events; its unit is the lineage's smallest id as drawn with the fold on Ensembl's record of release 115 (`fold.lineage_units`, [the lineages as drawn](../fold.md#the-lineages-as-drawn)), sealed when the first eight hexadecimal digits of SHA-256 of `idtrack-fold-2026-11-30:<unit>` give an odd number. Every summary of the policies is written for the open half, the sealed half and both (`fold.halves`, [the fold](../fold.md)): the sealed half leaves out the units on the fold's list of what was seen (`experiments/seen.tsv`, experiment `portal`), and each row counts its judged lineages (`judged_units`) and the units it left out (`left_out_seen`). The counts of the classes, which hold no answer of IDTrack, read both halves and the open half apart.

## IDTrack's answers

`answers` (the only step that imports IDTrack) asks every removed id `convert(id, from_release=<old pin>, to_release=<new pin>)`, with recorded links only (inferred links off, `inference=False` (`allow_bridges=False` before IDTrack 0.2.0)) and with inferred links (the default), and stores every answer per line (`answers_<label>_<organism>.tsv`; the label is the version, or `git-<commit>` for a checkout); named ids are asked again with `explain=True` and kept whole.

## What the ids held

The Census, the portal's long-term data releases, carries per gene `nnz` ("the number of non-zero values present in the X['raw'] counts"), `n_measured_obs` and a feature-by-dataset presence matrix. The long-term builds before and after each migration are read (2023-12-15 and 2024-07-01 for `schema_5_0`; 2025-01-30 and 2025-11-08 for `schema_7_0`): only the arrays `ms/RNA/var`, `ms/RNA/feature_dataset_presence_matrix` and `census_info/datasets`, fetched whole from the Census's public bucket and opened from the store with TileDB-SOMA (`census`, environment `environments/exp_portal.yml`). `nnz` counts every cell of the Census, including cells that more than one dataset holds; the presence matrix gives the datasets. A share of counts is not in these tables (it needs the expression matrix) and is not computed.

## Scoring

`score` (reads only the derived tables) writes one row per removed id (`removed_ids.tsv`: the supplementary table) with its class, evidence, weights, and every policy's answer with its judgement by place: `portal` (what the portal did), `remove`, `two_file`, `two_file_any`, `sum_recorded` (the release-aware baseline: the list read at its own release, joined by gene id, Ensembl's gene-level record walked to the new pin), `sum_recorded_tiers` (the same with the second tier), `symbol_exact` (the two-line recipe: by gene id, then by exact symbol), `idtrack_recorded`, `idtrack_inferred`. One rule scores one answer against the place: `right_by_place`, `other_gene_at_place` and `elsewhere` (harms by place), `lost` (nothing, where the place holds one gene), `at_place_undecided`, `none_right`; a tie is no answer. The step `classes` counts the record's classes with Wilson intervals on both halves and on each id's own half (`derived/classes.tsv`): it reads no answer of IDTrack and waits for no step that does, so the table is independent of IDTrack by declaration and lists every half ([fold](../fold.md): `exercise.independent_patterns`). `policies.tsv` the judgements per policy on each half (`half`: `open`, `sealed`, `both`), every policy on the same ids; `paired.tsv` IDTrack's policies against every other, paired by id on each half, with a bootstrap over lineages (2,000 draws, seeded); `named_cases.tsv` the cases by rule: the five removed ids of each migration and organism with the most non-zero cells among those whose recorded successor is in the new pin, and the five among the others. IDTrack's rows on the sealed half and on both lie in sealed twins written by the same step and unpublished until the fold is opened (`publish --sealed`; [reproduce.md, "The sealed half"](../reproduce.md#the-sealed-half)): `policies_sealed.tsv` and `paired_sealed.tsv`; the published `policies.tsv` holds IDTrack's policies on the open half and every other policy on every half. The step reads IDTrack's answers, and which ids a table lists can carry them, so the tables of ids list the ids not held out alone: the published `removed_ids.tsv`, `renamed.tsv` and `named_cases.tsv` (its cases drawn among those ids), and the sealed twins `removed_ids_sealed.tsv`, `renamed_sealed.tsv` and `named_cases_sealed.tsv` (its cases drawn among the held-out ids) with every policy's answer and judgement.

## Running it

```
python -m idtrack_reproducibility.experiments.portal.fetch curation census ensembl
python -m idtrack_reproducibility.experiments.portal.lists
python -m idtrack_reproducibility.experiments.portal.truth
python -m idtrack_reproducibility.experiments.portal.census          # in the environment exp_portal.yml
python -m idtrack_reproducibility.experiments.portal.answers --graph homo_sapiens=<graph> --graph mus_musculus=<graph> --explain <ids>
python -m idtrack_reproducibility.experiments.portal.score --classes
python -m idtrack_reproducibility.experiments.portal.score --idtrack <label>
```

Everything but `answers` and `score` is independent of IDTrack and made once; `score --classes` (the step `classes`) reads no answer of IDTrack.

## The store

Everything fetched lies in `<experiments>/portal/raw/`, as fetched, never overwritten or removed (`portal.store`, built on the survey's store): `curation/<commit>/<path>` (the portal's files at a commit), `github_api/<what>.json` (commits, a file's history, issue 572 and its comments), `census/<build>/soma/...` (the Census arrays, under their keys in the bucket) and `census/_listing/` (the bucket's listings), `census_docs/` (the Census's pages of data releases and of its schema), `ensembl/release-<R>/gtf/<organism>/` (the pins' GTFs and the release's CHECKSUMS, the BSD sum checked before use); `index.jsonl` one row per request, `headers.jsonl` the response headers. The hosts are asked through family G's client, one connection each: GitHub's raw files at one request a second, GitHub's API at 30 an hour (half its documented 60 without a token), the Census bucket at two a second, Ensembl's FTP site at one a second. Derived tables (rebuilt from the store) lie in `<experiments>/portal/derived/`, scorings in `<experiments>/portal/scored_<label>/`.

## Intake

`intake` is a first look at what a hosted copy lacks of its depositor's own list, by a rule fixed before any collection was read (the module's docstring): the human datasets of the Census build 2025-11-08 in the order of their `dataset_id`; each collection asked once of the portal's curation API; a dataset kept when its collection links exactly one GEO series whose files hold a gene list (the survey's frame), up to five datasets or 60 collections. The depositor's list is read by the survey's reader and dated by overlap alone (the earliest release whose GTF holds the largest share of its ids); the hosted `.h5ad` is read by byte ranges (the portal's file server answers them); every depositor id absent from the hosted copy is either in the pin's reference (left out by a choice of the depositor or the curators) or not (an id the validator rejects), and the latter are classed by the three tiers of the record walked to 114. A hosted copy has passed through the later migrations too, so an absent id is not told apart as removed at intake or at a migration.

## The pilot

The pilot's numbers: IDTrack 0.1.3 with its released graphs to release 115, human and mouse, both migrations whole.

- **Fetched**: 0.65 GB in under 15 minutes at the rates above (the Census arrays of four builds 109 MB; the six GTFs 273 MB; the portal's code and references 6 MB).
- **The lists** are exactly the difference of the portal's two references, and at 7.0 exactly its own generated difference files: 147 human and 135 mouse ids at 5.0 (11 human renamed), 1,237 human, 549 mouse, 7,306 rat and 42 fly ids at 7.0 (3 human, 1 mouse and 10 fly renamed). The portal's rule computed here reproduces the 11 renames of 5.0 with the evidence its issue states for each, and the 2 matches the issue says the condition refuses.
- **Classes** (both halves): at 7.0, 1,043 of 1,237 human ids (84.3 %, 82.2–86.2) and 423 of 549 mouse ids (77.0 %, 73.4–80.4) are merged by Ensembl's gene record into a gene the old pin already holds; with replacements, splits and the transcript and translation record, 1,100 human ids (88.9 %) have a recorded successor in the new pin. At 5.0 the human share is 54.4 % (46.4–62.3) with both tiers, and 103 of 135 mouse ids (76.3 %) have neither a recorded successor nor a gene at their place: true retirements, most of them predicted genes whose symbols MGI has withdrawn. The second tier moves 46 human and 11 mouse ids out of "no recorded successor".
- **Weights**: the ids removed at 7.0 held 837 million non-zero values of the Census build 2025-01-30 (human; 713 million in the merged class) in 638,291 id-by-dataset pairs; at 5.0, 171 million (human, build 2023-12-15). No removed id is in the Census build after its migration.
- **Policies** (open half, primary assembly, by place): IDTrack with inferred links is level with Ensembl's record walked in three tiers (human 7.0: 477 and 476 of 564 right by place, a paired difference of +0.2 points, bootstrap over lineages −0.7 to +1.1; 4 and 1 harms); IDTrack with recorded links gives exactly the gene-level walk's counts; what the portal did keeps 2.
- **Intake**: two of the five datasets were reached within the 60 collections. A kidney dataset (depositor's list dated 92, 33,538 ids; hosted 26,791): 6,765 depositor ids absent from the hosted copy, 5,601 of them in the pin (left out), 1,164 rejected ids, of which 985 have a recorded successor in the pin; a thymus dataset (dated 83, 33,694 ids; hosted 32,088): 1,615 absent, none in the pin, 1,207 with a recorded successor. Reading a hosted copy's genes cost 11 to 13 range requests and 2.7 to 3.3 MB of files of 0.48 and 0.80 GB.

`classes.tsv` sha256 `8da6af2ba44778dc556e1955617f250439db900e9a4c1d240de82e35eb450081`.

## Reproduce

`idtrack-repro experiments submit portal` makes every step below ([Reproducing the paper](../reproduce.md)); its steps:

<!-- steps: portal (generated by `idtrack-repro experiments plan --markdown`; do not edit) -->
| step | what | command | writes | after | cores, memory, time limit | needs |
|---|---|---|---|---|---|---|
| fetch_curation | the portal's code, lists and gene references at their commits; issue 572 | `python -m idtrack_reproducibility.experiments.portal.fetch curation` | `derived/commits.tsv`, `raw/curation` |  | 1, 1 GB, 0.5 h | network |
| fetch_census | the gene tables of four Census builds (their arrays, whole) | `python -m idtrack_reproducibility.experiments.portal.fetch census` | `raw/census` | `fetch_curation` | 1, 1 GB, 0.5 h | network |
| fetch_ensembl | Ensembl's GTFs of the pins (104, 110, 114) with their CHECKSUMS | `python -m idtrack_reproducibility.experiments.portal.fetch ensembl` | `raw/ensembl` | `fetch_census` | 1, 1 GB, 0.5 h | network |
| lists | the removed ids of both migrations, checked against the references' difference | `python -m idtrack_reproducibility.experiments.portal.lists` | `derived/lists.tsv`, `derived/lists_check.tsv` | `fetch_curation` | 1, 2 GB, 0.5 h |  |
| truth | Ensembl's record in three tiers, the place, the portal's rule, the committees | `python -m idtrack_reproducibility.experiments.portal.truth --organisms {organism}` (per organism: homo_sapiens, mus_musculus) | `derived/truth_{organism}.tsv` | `lists`, `fetch_ensembl`, `record:lineages` | 1, 7 GB, 0.5 h |  |
| census | the Census builds' genes, presence and datasets, read with TileDB-SOMA | `python -m idtrack_reproducibility.experiments.portal.census` | `derived/census_genes_*.tsv`, `derived/census_presence_*.tsv.gz`, `derived/census_datasets_*.tsv` | `fetch_census` | 1, 8 GB, 0.5 h | environment `exp_portal` |
| answers | IDTrack's answers for every removed id, recorded links only and inferred | `python -m idtrack_reproducibility.experiments.portal.answers --graph homo_sapiens={graph:homo_sapiens} --graph mus_musculus={graph:mus_musculus}` | `derived/answers_{label}_homo_sapiens.tsv`, `derived/answers_{label}_mus_musculus.tsv` | `lists` | 1, 4.5 GB, 0.5 h | IDTrack |
| classes | the removed ids' classes of Ensembl's record on every half (no answer of IDTrack) | `python -m idtrack_reproducibility.experiments.portal.score --classes` | `derived/classes.tsv` | `truth`, `census` | 1, 1 GB, 0.5 h |  |
| score | the removed ids' table, policies, paired comparisons, named cases | `python -m idtrack_reproducibility.experiments.portal.score --idtrack {label}` | `scored_{label}/removed_ids.tsv`, `scored_{label}/policies.tsv`, `scored_{label}/paired.tsv`, `scored_{label}/renamed.tsv`, `scored_{label}/named_cases.tsv`, `scored_{label}/counted_only.tsv`, `scored_{label}/policies_sealed.tsv`, `scored_{label}/paired_sealed.tsv`, `scored_{label}/removed_ids_sealed.tsv`, `scored_{label}/renamed_sealed.tsv`, `scored_{label}/named_cases_sealed.tsv` | `truth`, `census`, `answers` | 1, 1 GB, 0.5 h | IDTrack |
| intake | the first look at intake: what hosted copies lack of their depositors' lists | `python -m idtrack_reproducibility.experiments.portal.intake` | `derived/intake_datasets.tsv`, `derived/intake_absent.tsv` | `census`, `truth` | 1, 8 GB, 1 h | network |
<!-- end of steps -->

`answers` and `score` are made again when IDTrack's version changes; the rest only when their code or the stored files change. The numbers of [the pilot](#the-pilot), to compare with a new run:

| number | file (in `<experiments>/portal/`) | where |
| --- | --- | --- |
| 147 human and 135 mouse ids removed at 5.0; 1,237 human, 549 mouse, 7,306 rat, 42 fly at 7.0 | `derived/lists_check.tsv` | one row per migration and organism |
| 1,043 of 1,237 human ids (84.3 %) and 423 of 549 mouse ids (77.0 %) merged into a gene the old pin holds, at 7.0 | `derived/classes.tsv` | `schema_7_0`, class `merged_into_present`, both halves |
| 103 of 135 mouse ids at 5.0 with neither a recorded successor nor a gene at their place | `derived/classes.tsv` | `schema_5_0`, `mus_musculus`, `no_successor_place_none` |
| human 7.0, open half, primary assembly: 477 right by place with inferred links, 476 by the record walked in three tiers | `scored_<label>/policies.tsv` | `idtrack_inferred`, `sum_recorded_tiers` |
