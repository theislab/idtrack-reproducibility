# Experiment `record`: what happens to gene identifiers

What has become of the gene ids and the symbols of each Ensembl release by release 115, when the changes happen, to which genes, and which records of Ensembl's history contradict Ensembl's own gene sets. Everything is read from Ensembl's tables in the truth store; IDTrack enters only in one comparison (its answers against the record read here), on the open half of the fold.

## The tables read

| what | where in the data root | read by |
| --- | --- | --- |
| the gene set of every release (id, version, name, biotype, place, region) | `truth/<organism>/gtf/genes_<release>.tsv.gz` | `history.History` (through the harness's `Truth`) |
| the transcripts and translations of every release, with their gene | `truth/<organism>/gtf/tx_<release>.tsv.gz` | `history.TierTwo` |
| Ensembl's stable-id history: `stable_id_event` (gene, transcript and translation rows) and `mapping_session` of the release-115 core database | `truth/<organism>/core/<organism>_core_115_<assembly>.*.txt.gz` | `history.History`, `history.TierTwo` |
| the database each gene's displayed name is filed under | `truth/<organism>/core_display/<release>.tsv.gz` | `census`, `churn` |
| Ensembl's EntrezGene cross-references | `truth/<organism>/core_xref/<release>.tsv.gz` | `history.Studied` |
| assembly exceptions (pseudoautosomal segments, patches, haplotypes) | `truth/<organism>/exceptions/<release>.tsv` | `history.History.region_class` |
| assembly chain files | `truth/<organism>/chain/` | `history.History.genes_at_place` |
| HGNC's complete set (human: gene groups, GenCC and OMIM columns) | `truth/homo_sapiens/hgnc/hgnc_complete_set.txt` | `churn` |
| release dates | `families/d/inputs/ensembl_releases.tsv`, `ensembl_gtf_dates.tsv` | `history.release_dates` |
| NCBI's gene2pubmed (fetched once into the experiment's store) | `experiments/record/raw/gene2pubmed.gz`, `raw/index.tsv` | `history.Studied` |

Release 116 is not read. Every count names the dump it rests on: the stable-id history of the release-115 core database.

## Definitions fixed before any count

- **Cohort.** The cohort of release R is every gene of R's GTF. Headline counts are on the primary assembly: the genes of the GTF's main file, without those on a sequence that Ensembl's assembly exceptions of R name as a haplotype or a patch (the main files of human 76 to 81 hold such genes); the region of each gene (`history.REGIONS`: `primary`, `par_x` and `par_y` for genes inside a pseudoautosomal segment of Ensembl's exceptions of R, `hap`, `patch_fix`, `patch_novel`, `nonprimary_other`) is a stratum of its own.
- **The record's three tiers.** (1) The gene-level record: the harness's walk of the gene events (sessions placed where their effect appears; strict; an id the GTFs list on both sides of a session is kept; an id brought back is kept; no step between the mitochondrial genome and a nuclear sequence). (2) The transcript- and translation-level record: where (1) carries a gene to nothing, its transcripts and translations at R are walked through the transcript and translation events of the same dump (the same placement and the same strict rule, an id the transcript tables list on both sides of a session kept), and the genes whose transcripts or translations they are at the target are its successors by the second tier. (3) Inference (IDTrack's inferred links), reported apart. "No recorded successor" is said only after (1) and (2).
- **Fates of ids** (`fates.ID_CLASSES`): `same`, `replaced_one_to_one`, `replaced_merged` (the one successor is reached by another id of the cohort too), `replaced_split`, `replaced_by_transcript_record`, `no_recorded_successor`; the last split by place: a primary gene of the target at the id's place on its strand (`gene_there`), none (`no_gene_there`), or `undecided` (no chain file between the assemblies, a place not mapped through it, or a gene not on the primary assembly). A column `by_sequence` is left for the truth by sequence. For `gene_there`, the old biotype group against the groups of the genes at the place (`retired_gene_there_biotypes.tsv`).
- **Fates of symbols** (`fates.SYMBOL_CLASSES`), for the names of the primary genes of R (not the unnamed): `same_gene`; `renamed` (the gene stayed and the old name names nothing today: a join by symbol only loses it); `reassigned` (the old name names one other gene today: a join by symbol joins two genes); `shared_today` (the old name names two or more genes today, not only the gene's continuations); `no_successor_name_free`; where the gene has no recorded successor but the name is on a gene today, by place: `no_successor_name_on_gene_same_place`, `..._elsewhere`, `..._place_undecided`; `held_by_several_at_start` (the name named two or more genes at R), counted apart. The harmless, the dangerous and the shared changes are never pooled.
- **Names** (`history.name_class`): `unnamed` (empty, the gene's own id, or any string of Ensembl's stable-id form); `placeholder` (a name that stands only for a clone, an accession or a serial number: a GenBank accession with version and any further serials `^[A-Z]{1,2}\d{5,8}(\.\d+)+(-\d+)?$`, a clone and serial `^[A-Za-z0-9]+-[A-Za-z0-9]+(\.\d+)+$`, a RefSeq accession `^[NXYAW][MRPC]_\d+(\.\d+)?$`, a UniProt entry name of the organism (`Q8N507_HUMAN`; a bare UniProt accession is not a pattern, its form matching 77 of HGNC's approved and previous symbols), a committee's accession (`MGI:1914127`), NCBI's `LOC<digits>`, MGI's `Gm<digits>`, a RIKEN clone `<digits and capitals>Rik`); else `named`. The rule reads a name alone, so that it applies to a list without Ensembl's tables; `name_class_check.tsv` crosses it with the database Ensembl files each name under.
- **Biotype groups** (`history.biotype_group`): protein_coding, lncRNA, pseudogene, small_RNA, IG_TR, other.
- **How studied** (`history.Studied`): the publications NCBI's gene2pubmed links to the NCBI gene that Ensembl's EntrezGene cross-references link to the gene's continuation at 115 (or, for a gene with none, to the gene at the last release that lists it, from the first release whose extract holds such links); strata `top1000`, `top5000` (rank among the organism's NCBI genes by publications) and `pubs_gt100`.
- **The fold** (`history.fold_of`): the unit is the smallest gene id of the lineage of ids joined by gene-level recorded links; it is `sealed` when the first eight hexadecimal digits of sha256 of `idtrack-fold-2026-11-30:<unit>` are odd. Every per-line table carries `fold`; IDTrack's agreement is summed on the open half only.

## Steps

| step | command | writes (`experiments/record/<organism>/`) |
| --- | --- | --- |
| fates (a) | `python -m idtrack_reproducibility.experiments.record.fates --organism <o>` | `fates_ids.tsv.gz`, `fates_symbols.tsv.gz` (one line per id and per symbol of every cohort), `fates_summary.tsv` (counts with Wilson intervals per cohort, unit, stratum and fate), `retired_gene_there_biotypes.tsv` |
| events (b, d) | `... record.events --organism <o>` | `events_per_release.tsv` (from consecutive gene sets), `events_per_session.tsv` (from the dump), `contradictions.tsv` (one row per class, `events.CONTRA_RULES`), `contradiction_rows.tsv.gz` |
| census (e) | `... record.census --organism <o>` | `census_symbols.tsv.gz` (every name that named two or more lineages), `genes_per_symbol.tsv`, `symbols_per_gene.tsv`, `extremes.tsv` (named names and lineages only; family labels apart), `shared_names_per_release.tsv`, `name_class_check.tsv` |
| churn (c) | `... record.churn --organism <o>` | `churn_genes.tsv.gz`, `churn_strata.tsv`, `churn_groups.tsv` (human) |
| IDTrack's answers | `... record.answers --organism <o> --graph <graph> --pairs grid [--shard i/n]` (in an environment with IDTrack) | `experiments/record/answers/idtrack-<version>/<organism>/R<R>_T<T>_<mode>.tsv.gz` and `.json` |
| agreement | `... record.agree --organism <o>` | `agree_lines.tsv.gz`, `agree_summary.tsv` (open half), `agree_disagreements.tsv.gz` |
| all at once | `... record.all --organism <o> [--steps ...]` | the above, reading the tables once; `run_<steps>.json` (seconds, peak memory) |

A **lineage** (census, fold) is a set of gene ids joined by gene-level recorded links in either direction. A name has named **different genes** when the primary genes it named over all releases fall into two or more lineages; beside it, the count by record and place (two lineages are one when a gene of one lies at the place of a gene of the other, at releases where each held the name; not compared beyond 40 lineages, `census.MAX_PLACE_PAIRS`). Names Ensembl files under Rfam or miRBase are family labels (`census.LABEL_DBS`) and are shown apart in the distributions.

## The contradictions counted

`events.CONTRA_RULES` holds the classes, each worded as inconsistent with Ensembl's own gene sets: sessions whose new release is not after the old; events that retire an id still listed after the session, create an id already listed before it, leave from an id not listed before it, lead to one not listed after it; ids listed on both sides of a session with events to others there and none to themselves; one id mapped to several at identical scores; ids listed again after a release that did not list them; steps between the mitochondrial genome and a nuclear sequence; ids on another chromosome or strand at the next release of one assembly; an id.version whose place or biotype changes.

## What is stored for good and what is made again

The fetched gene2pubmed and its index are kept as fetched. Every table above is made again from the truth store by its command (minutes per organism; see the pilot's costs); IDTrack's answers are made again only for a new version of the package, into a folder named by it.
