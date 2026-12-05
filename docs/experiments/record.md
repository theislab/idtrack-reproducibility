# Experiment `record`: what happens to gene identifiers

What has become of the gene ids and the symbols of each Ensembl release by the target release (`target.py`), when the changes happen, to which genes, and which records of Ensembl's history contradict Ensembl's own gene sets. Everything is read from Ensembl's tables in the truth store; IDTrack enters only in one comparison (its answers against the record read here), on the open half of the fold.

## The tables read

| what | where in the data root | read by |
| --- | --- | --- |
| the gene set of every release (id, version, name, biotype, place, region) | `truth/<organism>/gtf/genes_<release>.tsv.gz` | `history.History` (through the harness's `Truth`) |
| the transcripts and translations of every release, with their gene | `truth/<organism>/gtf/tx_<release>.tsv.gz` | `history.TierTwo` |
| Ensembl's stable-id history: `stable_id_event` (gene, transcript and translation rows) and `mapping_session` of the target release's core database | `truth/<organism>/core/<organism>_core_<target>_<assembly>.*.txt.gz` | `history.History`, `history.TierTwo` |
| the database each gene's displayed name is filed under | `truth/<organism>/core_display/<release>.tsv.gz` | `census`, `churn` |
| Ensembl's EntrezGene cross-references | `truth/<organism>/core_xref/<release>.tsv.gz` | `history.Studied` |
| assembly exceptions (pseudoautosomal segments, patches, haplotypes) | `truth/<organism>/exceptions/<release>.tsv` | `history.History.region_class` |
| assembly chain files | `truth/<organism>/chain/` | `history.History.genes_at_place` |
| HGNC's complete set (human: gene groups, GenCC and OMIM columns) | `truth/homo_sapiens/hgnc/hgnc_complete_set.txt` | `churn` |
| release dates | `families/d/inputs/ensembl_releases.tsv`, `ensembl_gtf_dates.tsv` | `history.release_dates` |
| NCBI's gene2pubmed (fetched once into the experiment's store) | `experiments/record/raw/gene2pubmed.gz`, `raw/index.tsv` | `history.Studied` |

No release after the target is read. Every count names the dump it rests on: the stable-id history of the target release's core database.

## Definitions fixed before any count

- **Cohort.** The cohort of release R is every gene of R's GTF. Headline counts are on the primary assembly: the genes of the GTF's main file, without those on a sequence that Ensembl's assembly exceptions of R name as a haplotype or a patch (the main files of human 76 to 81 hold such genes); the region of each gene (`history.REGIONS`: `primary`, `par_x` and `par_y` for genes inside a pseudoautosomal segment of Ensembl's exceptions of R, `hap`, `patch_fix`, `patch_novel`, `nonprimary_other`) is a stratum of its own.
- **The record's three tiers.** (1) The gene-level record: the harness's walk of the gene events (sessions placed where their effect appears; strict; an id the GTFs list on both sides of a session is kept; an id brought back is kept; no step between the mitochondrial genome and a nuclear sequence). (2) The transcript- and translation-level record: where (1) carries a gene to nothing, its transcripts and translations at R are walked through the transcript and translation events of the same dump (the same placement and the same strict rule, an id the transcript tables list on both sides of a session kept), and the genes whose transcripts or translations they are at the target are its successors by the second tier. (3) Inference (IDTrack's inferred links), reported apart. "No recorded successor" is said only after (1) and (2).
- **Fates of ids** (`fates.ID_CLASSES`): `same`, `replaced_one_to_one`, `replaced_merged` (the one successor is reached by another id of the cohort too), `replaced_split`, `replaced_by_transcript_record`, `no_recorded_successor`; the last split by place: a primary gene of the target at the id's place on its strand (`gene_there`), none (`no_gene_there`), or `undecided` (no chain file between the assemblies, a place not mapped through it, or a gene not on the primary assembly). A column `by_sequence` is left for the truth by sequence. For `gene_there`, the old biotype group against the groups of the genes at the place (`retired_gene_there_biotypes.tsv`).
- **Fates of symbols** (`fates.SYMBOL_CLASSES`), for the names of the primary genes of R (not the unnamed): `same_gene`; `renamed` (the gene stayed and the old name names nothing today: a join by symbol only loses it); `reassigned` (the old name names one other gene today: a join by symbol joins two genes); `shared_today` (the old name names two or more genes today, not only the gene's continuations); `no_successor_name_free`; where the gene has no recorded successor but the name is on a gene today, by place: `no_successor_name_on_gene_same_place`, `..._elsewhere`, `..._place_undecided`; `held_by_several_at_start` (the name named two or more genes at R), counted apart. The harmless, the dangerous and the shared changes are never pooled.
- **Names** (`history.name_class`): `unnamed` (empty, the gene's own id, or any string of Ensembl's stable-id form); `placeholder` (a name that stands only for a clone, an accession or a serial number: a GenBank accession with version and any further serials `^[A-Z]{1,2}\d{5,8}(\.\d+)+(-\d+)?$`, a clone and serial `^[A-Za-z0-9]+-[A-Za-z0-9]+(\.\d+)+$`, a RefSeq accession `^[NXYAW][MRPC]_\d+(\.\d+)?$`, a UniProt entry name of the organism (`Q8N507_HUMAN`; a bare UniProt accession is not a pattern, its form matching 77 of HGNC's approved and previous symbols), a committee's accession (`MGI:1914127`), NCBI's `LOC<digits>`, MGI's `Gm<digits>`, a RIKEN clone `<digits and capitals>Rik`); else `named`. The rule reads a name alone, so that it applies to a list without Ensembl's tables; `name_class_check.tsv` crosses it with the database Ensembl files each name under.
- **Biotype groups** (`history.biotype_group`): protein_coding, lncRNA, pseudogene, small_RNA, IG_TR, other.
- **How studied** (`history.Studied`): the publications NCBI's gene2pubmed links to the NCBI gene that Ensembl's EntrezGene cross-references link to the gene's continuation at the target release (or, for a gene with none, to the gene at the last release that lists it, from the first release whose extract holds such links); strata `top1000`, `top5000` (rank among the organism's NCBI genes by publications) and `pubs_gt100`.
- **The fold** (`history.fold_of`): the unit is the smallest gene id of the lineage of ids joined by gene-level recorded links; it is `sealed` when the first eight hexadecimal digits of sha256 of `idtrack-fold-2026-11-30:<unit>` are odd. Every per-line table carries `fold`; IDTrack's agreement is summed on the open half only.

## Steps

| step | module | writes (`<experiments>/record/<organism>/`) |
| --- | --- | --- |
| fates (a) | `record.fates` | `fates_ids.tsv.gz`, `fates_symbols.tsv.gz` (one line per id and per symbol of every cohort), `fates_summary.tsv` (counts with Wilson intervals per cohort, unit, stratum and fate), `retired_gene_there_biotypes.tsv` |
| events (b, d) | `record.events` | `events_per_release.tsv` (from consecutive gene sets), `events_per_session.tsv` (from the dump), `contradictions.tsv` (one row per class, `events.CONTRA_RULES`), `contradiction_rows.tsv.gz` |
| census (e) | `record.census` | `census_symbols.tsv.gz` (every name that named two or more lineages), `genes_per_symbol.tsv`, `symbols_per_gene.tsv`, `extremes.tsv` (named names and lineages only; family labels apart), `shared_names_per_release.tsv`, `name_class_check.tsv` |
| churn (c) | `record.churn` | `churn_genes.tsv.gz`, `churn_strata.tsv`, `churn_groups.tsv` (human) |
| IDTrack's answers | `record.answers` | `<experiments>/record/answers/<label>/<organism>/R<R>_T<T>_<mode>.tsv.gz` (per id: the status, the release read, whether at another release than given, the best genes, the tie, the fewest inferred links among the best candidates; the answers of IDTrack 0.1.3 also hold `history_steps`, a field IDTrack 0.2.0 removed and states only on an explained path, which this step does not ask for) and `.json` |
| agreement | `record.agree` | `agree_<label>_lines.tsv.gz`, `agree_<label>_summary.tsv` (open half), `agree_<label>_disagreements.tsv.gz` |
| facts | `record.facts` | `facts_<label>_<part>.tsv`: the statements read back from the tables of `record` and `joins` |

The first four run in one process (`record.all --steps fates,events,census,churn`, the step `tables`), which reads the organism's gene sets and history once.

A **lineage** (census, fold) is a set of gene ids joined by gene-level recorded links in either direction. A name has named **different genes** when the primary genes it named over all releases fall into two or more lineages; beside it, the count by record and place (two lineages are one when a gene of one lies at the place of a gene of the other, at releases where each held the name; not compared beyond 40 lineages, `census.MAX_PLACE_PAIRS`). Names Ensembl files under Rfam or miRBase are family labels (`census.LABEL_DBS`) and are shown apart in the distributions.

## The contradictions counted

`events.CONTRA_RULES` holds the classes, each worded as inconsistent with Ensembl's own gene sets: sessions whose new release is not after the old; events that retire an id still listed after the session, create an id already listed before it, leave from an id not listed before it, lead to one not listed after it; ids listed on both sides of a session with events to others there and none to themselves; one id mapped to several at identical scores; ids listed again after a release that did not list them; steps between the mitochondrial genome and a nuclear sequence; ids on another chromosome or strand at the next release of one assembly; an id.version whose place or biotype changes.

## Reproduce

`idtrack-repro experiments submit record` makes every step below ([Reproducing the paper](../reproduce.md)); its steps:

<!-- steps: record (generated by `idtrack-repro experiments plan --markdown`; do not edit) -->
| step | what | command | writes | after | cores, memory, time limit | needs |
|---|---|---|---|---|---|---|
| fetch | NCBI's gene2pubmed, once, into the store with its index row | `python -m idtrack_reproducibility.experiments.record.fetch` | `raw/gene2pubmed.gz`, `raw/index.tsv` |  | 1, 1 GB, 0.5 h | network |
| tables | fates of ids and symbols in three tiers, events, contradictions, the census, churn | `python -m idtrack_reproducibility.experiments.record.all --organism {organism} --steps fates,events,census,churn` (per organism: homo_sapiens, mus_musculus, sus_scrofa, macaca_mulatta, macaca_fascicularis) | `{organism}/fates_summary.tsv`, `{organism}/fates_ids.tsv.gz`, `{organism}/fates_symbols.tsv.gz`, `{organism}/retired_gene_there_biotypes.tsv`, `{organism}/events_per_release.tsv`, `{organism}/events_per_session.tsv`, `{organism}/contradictions.tsv`, `{organism}/contradiction_rows.tsv.gz`, `{organism}/census_symbols.tsv.gz`, `{organism}/genes_per_symbol.tsv`, `{organism}/symbols_per_gene.tsv`, `{organism}/extremes.tsv`, `{organism}/shared_names_per_release.tsv`, `{organism}/name_class_check.tsv`, `{organism}/churn_genes.tsv.gz`, `{organism}/churn_strata.tsv` | `fetch` | 1, 10 GB, 0.5 h |  |
| answers | IDTrack's answers: every primary gene id of every release to the target (both modes) and to 75, 84, 93, 98, 110 (inferred links) | `python -m idtrack_reproducibility.experiments.record.answers --organism {organism} --graph {graph} --label {label}` (per organism: homo_sapiens, mus_musculus, sus_scrofa, macaca_mulatta, macaca_fascicularis) | `answers/{label}/{organism}/R*_T*_*.tsv.gz` |  | 1, 3 GB, 7 h | IDTrack |
| agree | Ensembl's record read from the tables against IDTrack's answers, open half | `python -m idtrack_reproducibility.experiments.record.agree --organism {organism} --label {label}` (per organism: homo_sapiens, mus_musculus, sus_scrofa, macaca_mulatta, macaca_fascicularis) | `{organism}/agree_{label}_lines.tsv.gz`, `{organism}/agree_{label}_summary.tsv`, `{organism}/agree_{label}_disagreements.tsv.gz` | `answers` | 1, 10 GB, 0.5 h | IDTrack |
| facts | the statements read back from the tables of record and joins, IDTrack on the open half | `python -m idtrack_reproducibility.experiments.record.facts --organism {organism} --label {label}` (per organism: homo_sapiens, mus_musculus, sus_scrofa, macaca_mulatta, macaca_fascicularis) | `{organism}/facts_{label}_cohorts.tsv`, `{organism}/facts_{label}_events.tsv`, `{organism}/facts_{label}_census.tsv`, `{organism}/facts_{label}_churn.tsv`, `{organism}/facts_{label}_studied_changed.tsv`, `{organism}/facts_{label}_agree.tsv`, `{organism}/facts_{label}_joins_safety.tsv`, `{organism}/facts_{label}_joins_named.tsv`, `{organism}/facts_{label}_joins_alone.tsv`, `{organism}/facts_{label}_joins_curve.tsv`, `{organism}/facts_{label}_joins_margin.tsv`, `{organism}/facts_{label}_joins_table.tsv` | `tables`, `agree`, `joins:pairs` | 1, 2 GB, 0.5 h | IDTrack |
<!-- end of steps -->

`answers`, `agree` and `facts` are made again when IDTrack's version changes; the rest only when their code or the truth location's files change. The numbers of the pilot (IDTrack 0.1.3), to compare with a new run:

| number | file (in `<experiments>/record/<organism>/`) | where |
| --- | --- | --- |
| human gene ids of release 48 on the primary assembly (32,023): 72.5 % the same id at 115, 1.3 % replaced by the gene-level record, 2.4 % by the transcript- and translation-level record only, 23.8 % with no recorded successor (17.4 % with a gene at their place today) | `facts_<label>_cohorts.tsv` | cohort `first`, unit `gene_id`, stratum `all` |
| human named protein-coding symbols of release 48 (17,759): 80.0 % name the same gene at 115, 15.2 % renamed (the old name names nothing today), 1.5 % reassigned to one other gene, 0.3 % shared by two or more genes today | `facts_<label>_cohorts.tsv` | cohort `first`, unit `symbol`, stratum `protein_coding\|names:named` |
| human: 64.8 % of the 39,536 retirements for good fall in 5 of 67 release steps (55, 76, 58, 85, 62) | `facts_<label>_events.tsv` | `rank` 1 to 5, `cum_share` |
| human: 870 named symbols passed from one gene to another apart by record and by place (696 with every pair of places compared), 360 of protein-coding genes | `facts_<label>_census.tsv` | `measure` "... passed between genes apart by record and by place" |
| human, open half: IDTrack's recorded links give the gene-level record's genes on 99.84 % of 1,876,036 lines (ids of every release to 115) | `facts_<label>_agree.tsv` | `recorded_vs_record`, `agree`, gene set `all` |

## What is stored for good and what is made again

The fetched gene2pubmed and its index are kept as fetched. Every table above is made again from the truth store by its command (minutes per organism; see the pilot's costs); IDTrack's answers are made again only for a new version of the package, into a folder named by it.
