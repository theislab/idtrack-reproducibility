# Truth by the committees' records

A symbol written years ago may today name another gene, and Ensembl's stable-id history sometimes ends where the gene itself lives on. Both statements need a judge that is neither IDTrack nor the tables IDTrack reads. The nomenclature committees (HGNC for human, MGI for mouse) and NCBI Gene keep records of their own: a committee identifier stays with its gene while the symbol changes, and dated copies of their files say what a symbol named at a date. This experiment (`idtrack_reproducibility.experiments.authority_record`) turns those records into three truth tables and judges by them Ensembl's record, the routes in use and IDTrack. Other experiments (published marker lists, the tool comparison) read its tables.

## State

Built and piloted on human and mouse whole. Pig and the macaques are described, not built ([Other organisms](#other-organisms)).

## The sources

| source | what it dates | where |
| --- | --- | --- |
| HGNC's complete set, archived | every record's approved symbol, previous symbols, aliases and Ensembl gene, at 75 dates from 2020-07-01 to 2026-10-06 (monthly from 2021-03-01; the archive's quarterly and monthly folders, one file per distinct content) and the current set | the experiment's store, `raw/hgnc/`; the current set in the truth store |
| HGNC's withdrawn lists | withdrawn and merged records, with the records a merged one went into | the store (42 dated lists) and the truth store (current) |
| NCBI Gene's table, as packaged by Bioconductor | every NCBI gene id's symbol and aliases at 37 dates per organism from 2007-08-23 to 2025-09-24 (`org.Hs.eg.db`, `org.Mm.eg.db` of every Bioconductor release from 2.1 to 3.22, each stating the date of NCBI's files it was made from) | the store, `raw/bioc/` |
| NCBI Gene's history and current table | what became of a discontinued gene id; the living ids with their committee identifier and Ensembl genes | the truth store (`ncbi/`, the organism's rows) |
| MGI's reports | current markers (`MRK_List2.rpt`), withdrawn symbols with their current marker (`MRK_List1.rpt`), MGI's Ensembl gene of each marker (`MRK_ENSEMBL.rpt`) | the truth store (`mgi/`) |
| Ensembl's display cross-references | the committee identifier and symbol Ensembl attached to each gene at each release | the truth store (`core_display/<R>.tsv.gz`) |
| Ensembl's stable-id history | gene, transcript and translation events of the target release's core database | the truth store (`core/`) |

NCBI keeps no dated copies of its gene table (its `gene/DATA/ARCHIVE/` folder holds `gene2sts`, `gene2unigene` and `gene2vega` only); Bioconductor's packages are the only dated copies found. The packages' own Ensembl tables are made from Ensembl's files and are not read. MGI publishes no dated archive of its markers (its reports index, kept in the store, lists none). HGNC's archive begins on 2020-07-01: before it, the committee's own files date nothing, and NCBI's dated table stands in for it ([the strengths](#the-strengths-of-a-truth)).

## The store

Everything fetched lies in the data root's area `<experiments>/authority_record/raw/`, as fetched, fetched once, and never removed or overwritten (`authority_record.store`, on family G's `RawStore`): per source (`listing`, `hgnc`, `bioc`, `vgnc`, `mgi`) each body under its sha256, its request's row in `index.jsonl`, its response headers in `headers.jsonl`; `raw/SOURCES.tsv` lists every request with its address, what was asked, the time, bytes, sha256, the server's Last-Modified and status; `raw/hgnc/choice.tsv` lists every archived HGNC object with the one fetched for each distinct content (written under a temporary name of its own and then renamed, never into a file or a link that is there: `idtrack_reproducibility.rawfile`). The bucket listing that the HGNC choice reads is itself stored (`raw/listing/`). Files the truth store already holds are read there and listed, with their size and sha256, by the step that reads them in a file of its own (`tables/inputs_symbols.tsv`, `tables/inputs_ncbi_<organism>.tsv`, `tables/inputs_ensembl_ids_<organism>.tsv`), written whole at each run. The pilot fetched 1,264,831,990 bytes from HGNC's bucket (169 requests, under 3 minutes) and 4.5 GB from Bioconductor (38 indexes, of which release 2.0's lists no package of the two, and 74 packages, under 4 minutes), at one request per second and host, with a generic client name.

## The three truth tables

Nothing in them reads IDTrack.

**(a) A symbol at a date** (`symbols.py`, `bioc.py`). From HGNC's archive: the periods in which a symbol was the approved symbol of one record (`tables/symbol_periods_homo_sapiens.tsv.gz`: symbol, HGNC id, first and last file that show it, the next file, which does not; the record's status, symbol and Ensembl gene today). From NCBI's packaged table: the runs of consecutive packages in which a symbol (or alias) belonged to one NCBI gene id (`tables/ncbi_symbols_<organism>.tsv.gz`). The events between consecutive HGNC files (`symbol_events_homo_sapiens.tsv.gz`: renamed, withdrawn, merged, new, reassigned) and the reassigned symbols ([below](#reassigned-symbols)).

**(b) An NCBI gene id's fate** (`ncbi.py`, `tables/ncbi_fate_<organism>.tsv.gz`): alive, replaced (followed through every later replacement to an id listed today), discontinued, or unrecorded; for the gene today its symbol, committee identifier, NCBI's Ensembl genes and the committee's own Ensembl gene.

**(c) Ensembl gene ids that carried a committee's name** (`ensembl_ids.py`, `tables/ensembl_ids_<organism>.tsv.gz`): every gene id of Ensembl's GTFs up to the target that a reading names, with its last release, whether it is retired (the target does not list it), whether its last place is on the reference assembly, Ensembl's record (below) and, for each of two readings, the committee identifier, the committee's status and gene today, coexistence and place. A later release is not read.

### The strengths of a truth

A committee identifier is linked to an Ensembl gene id in two readings, kept apart in every table and count:

- **`d`, the committee's own dated files** (primary): an HGNC record whose archived file names the gene id as its Ensembl gene (`dated.py`, `tables/dated_links_homo_sapiens.tsv.gz`). It reaches only ids alive on or after 2020-07-01. Mouse has no such reading.
- **`a`, Ensembl's attachment** (secondary): the committee identifier of the gene's display cross-reference at the last release that had one (Ensembl files the committee's symbol under the committee's name, and from release 49 to 61 under `<committee>_curated_gene` or `<committee>_automatic_gene`).

For a symbol at a date, the truth is HGNC's archive from 2020-07-01 (`hgnc_archive`) and NCBI's packaged table before it and for mouse (`ncbi_bioc`). Where neither reaches a date, the authority cannot decide: a counted class.

### Ensembl's record in three tiers

Before a retired id is said to have no recorded successor, the record is walked at two levels (`record_tier`): `gene` (the gene-level history reaches a gene of the target: the harness's walk, every successor followed, an id present on both sides of a session kept), `transcript` (it does not, but the transcripts and translations the GTF lists for the gene at its last release continue, by Ensembl's transcript and translation events, into a gene of the target: `tiers.py`), `none`. The third tier, inference, is IDTrack's and is scored, not used as truth.

### Classes, fixed before any count

The class of a retired id, per reading (`ensembl_ids.classify`): `committee_withdrawn`, `committee_merged` (a merge into several records, or into one without a gene; a merge into one record with a gene takes that record's gene), `committee_absent`, `committee_no_ensembl`, `committee_dead_id` (the committee names a gene id the target does not list), and where the committee's gene is alive at the target: `agree` (the record, at either level, reaches it), `ensembl_silent` (the record reaches no gene of the target), `disagree` (it reaches other genes). **Coexisting duplicates**, separated before any count of "retired although the committee keeps the gene": the committee's gene was listed at the retired id's last release (`coexist`) and Ensembl displayed the same committee identifier on it then (`coexist_named`): two Ensembl genes for one committee gene, one of them later retired, so that "no successor" is right. **Place**: the retired id's span at its last release, mapped to GRCh38 or GRCm39 through Ensembl's chain files where needed, against the committee's gene on the same strand (`overlaps`, `elsewhere`, `unmapped`). **Reference assembly**: a place on a sequence that Ensembl's assembly exceptions of that release name a haplotype or a patch is not on the reference (the GTF marks patches only from release 82); such ids are counted apart. Ids alive at the target are the instrument's control (`alive_same`: the committee names the id itself).

## The fold

Every line belongs to the open or the sealed half by the plan's salted hash of its unit, the committee identifier as the committee writes it (`experiments/fold.py`, shared by the experiments; an NCBI gene without a committee identifier: `NCBIGene:<id>`). The truth tables and the counts that use no answer of IDTrack hold both halves. IDTrack is asked, and every route scored, on both halves: `lines.py` writes the lines of the open and the sealed half, each with its `fold` (a line without a committee identifier is in no half and is not asked; the unchanged symbols are sampled per date and half, each half from its own seeded generator), and IDTrack answers every line of the queries. Every summary is written for the open half, the sealed half and both (`fold.halves`, [the fold](../fold.md)): the sealed half leaves out the identifiers on the fold's list of what was seen (`experiments/seen.tsv`, experiment `authority_record`), and each cell counts its judged identifiers (`judged_units`) and the identifiers it left out (`left_out_seen`). The summary table `results/summary_<task>_<organism>.tsv` (column `half`; the rates, the paired differences and the lines whose truth is no gene) holds IDTrack's routes on the open half and every other route on every half; the page `results/score_<task>_<organism>.md` states the open half, every route side by side. Their sealed twins, written by the same steps and unpublished until the fold is opened (`publish --sealed`; [reproduce.md, "The sealed half"](../reproduce.md#the-sealed-half)), hold the rest: `results/summary_<task>_<organism>_sealed.tsv` (IDTrack's routes on the sealed half and on both), `results/score_<task>_<organism>_sealed.md` (the sealed half and both, every route) and `scores/<task>_<organism>_sealed.tsv.gz` (IDTrack's scored lines of the sealed half). The named cases (`results/cases_<organism>.md`) hold only the cases whose every unit is of the open half (a named symbol's committee identifiers, its NCBI genes' units and, for each of its Ensembl gene ids, the id's unit and both readings' committee identifiers; the same for a chosen id); every other case lies whole, with IDTrack's answers, in the sealed twin `results/cases_<organism>_sealed.md`. One route is composed ([the fold](../fold.md#which-half-each-stated-number-reads), point 3; `score.ROUTE_SOURCES`): the updater of the task `retired`, which reads the retired id's name from Ensembl's display attachment, else from the committee's dated files, and then the committee's current file; its rows, and the rows compared with it, on the halves held out lie in the sealed twins with IDTrack's. Every other route reads one source.

## The questions and the routes

`lines.py` writes, per organism and task, the lines (`lines/`), IDTrack's queries (`queries/`) and the answers of the routes that are not IDTrack (`routes/`); `answers.py` asks IDTrack (in its own environment, with the release's checkout on the path) and writes `answers/<task>_<organism>_idtrack-<version>.tsv.gz`, one row per line and route.

- **`retired`**: every retired id on the reference assembly that a reading names, from its last release to the target. Truth: the committee's gene of the target (reading `d`, else `a`, each scored apart).
- **`symbols`**: at the first dated file of each year (HGNC's archive from 2020, NCBI's table before and for mouse), every symbol the file gives as a gene's approved symbol (NCBI: as one gene's symbol), from the Ensembl release current at that date to the target. Stratum `changed`: the gene's symbol today differs (renamed, merged, withdrawn, discontinued); `unchanged`: a seeded sample of 1,000 per date with its weight.

Routes: `by_id` (the id as written, at the target); `release_aware` (the identifier read with the gene table of its own release, joined by gene id, Ensembl's record walked to the target); `record_tiers` (the gene level, then the transcript and translation level); `exact_symbol` (the genes of the target whose name the symbol is); `updater` (the committee's current file: approved symbol, else the one record of that previous symbol, else of that alias, to the committee's Ensembl gene; MGI: current symbol, withdrawn symbol to its current marker, synonym); `idtrack_recorded` (inferred links off, `inference=False`; `allow_bridges=False` before IDTrack 0.2.0) and `idtrack_inferred`. The two-line recipe of the plan is `by_id`, then `updater`. In the task `retired` the updater reads the committee's own current file, which is also the truth: it is printed, never compared (a truth never judges what it is made of); an inferred link that passed through a name database is counted apart for the same reason (`score.NAME_DATABASE`).

## Reassigned symbols

A symbol taken from one gene and given to another (`measure.py`, `results/reassigned_<organism>.tsv`, the supplementary table): from HGNC's files, a symbol approved for one record at one archived date and for another at a later one (`archive`), the current approved symbol of one record that is a previous symbol of another (`current_vs_previous`), the symbol of a withdrawn record that is now another record's (`current_vs_withdrawn`); from NCBI's packaged table, a symbol held by one NCBI gene id and, in a later package, by another that NCBI's history does not join to the first (`ncbi_bioc`; a symbol two ids hold in one package is counted as `shared`, not moved). Each row gives both identifiers, the dates each source gives and both genes today.

## Scoring

One rule scores one answer against a truth of one gene (`score.outcome`): `right` (that gene alone), `tie_right` (among several), `wrong`, `lost`; a line whose truth is no gene is `answered` or `unanswered`, never right or wrong. Harm: a wrong answer where exact matching (`by_id`, `exact_symbol`) was right or lost. Shares are weighted by the lines' sampling weights, with a bootstrap over committee identifiers (500 resamples in the pilot); routes are compared paired, line by line. Every line's outcome per route is stored (`scores/<task>_<organism>.tsv.gz`).

## Running it

```
python -m idtrack_reproducibility.experiments.authority_record.fetch            # listing, hgnc, vgnc, mgi
python -m idtrack_reproducibility.experiments.authority_record.fetch bioc
python -m idtrack_reproducibility.experiments.authority_record.symbols
python -m idtrack_reproducibility.experiments.authority_record.dated --organism homo_sapiens
for o in homo_sapiens mus_musculus; do
  python -m idtrack_reproducibility.experiments.authority_record.bioc --organism $o
  python -m idtrack_reproducibility.experiments.authority_record.ncbi --organism $o
  python -m idtrack_reproducibility.experiments.authority_record.ensembl_ids --organism $o   # 7 GB, 2 minutes
  python -m idtrack_reproducibility.experiments.authority_record.measure --organism $o
  python -m idtrack_reproducibility.experiments.authority_record.lines --organism $o --release-dates <IDTrack checkout>/docs/release_dates.csv   # 5.4 GB, 2 minutes
done
# in IDTrack's environment, the release's checkout on the path:
python -m idtrack_reproducibility.experiments.authority_record.answers --graph <graph> --queries <queries/...> --out <answers/...>
python -m idtrack_reproducibility.experiments.authority_record.score --organism <o> --task retired --answers <answers/...>
python -m idtrack_reproducibility.experiments.authority_record.cases --organism homo_sapiens --label <version>
```

The steps before `answers` do not depend on IDTrack; a new version of the package remakes only `answers` and `score`.

## The pilot

Human and mouse whole, on IDTrack 0.1.3 and its released graphs (target Ensembl 115), the open half of the fold for every route. Every number below is in the files of `results/`.

- **Retired named ids** (reading `a`, reference assembly): human 4,584, mouse 10,038. The committee's gene is alive at 115 and Ensembl's record names no successor at either level for 2,215 human ids (48.3 %, 95 % interval by committee identifier 46.6 to 49.9) and 2,153 mouse ids (21.4 %, 20.5 to 22.4). Coexisting duplicates are 284 of the human silent ids (12.8 %) and 463 of the mouse (21.5 %); the committee's gene is an id created later at the retired id's place for 1,219 human (26.6 % of all retired named ids) and 1,417 mouse (14.1 %). The transcript and translation record names a successor for 1,062 human and 849 mouse ids that the gene-level record leaves without one. Reading `d` reaches 293 human retired ids (those retired after 2020-07-01), of which 20 are silent.
- **The control**: of the ids alive at 115, the committee names the id itself for 99.9 % (reading `d`, human), 98.5 % (reading `a`, human) and 99.8 % (mouse); where both readings name a retired id, they give the same committee identifier for 282 of 286.
- **Symbols at a date** (changed symbols, open half): human 47,857 lines, mouse 54,465; right by IDTrack with inferred links 64.7 % and 63.5 %, by the committee's current file 40.6 % and 67.0 %, by the release-aware route 29.4 % and 42.9 %, by the exact symbol 2.9 % and 2.0 %; wrong by IDTrack 4.8 % and 7.8 %, by the committee's file 0.4 % and 0.9 %. Of the human changed symbols that HGNC's files know, the committee's file is right for 96.4 % (NCBI's era) and 99.5 % (HGNC's archive), IDTrack for 92.7 % and 97.3 %.
- **Cost**: 1.26 GB from HGNC and 4.5 GB from Bioconductor, fetched in under 7 minutes; every step under 3 minutes and 7 GB of memory; under one core hour in all.

## Other organisms

VGNC names genes of pig and the macaques; its current sets are in the truth store (macaques) and the experiment's store (pig, `raw/vgnc/`; many of its pig records are `Auto Approved`, named from the human ortholog). VGNC keeps no dated archive, so no symbol of these organisms can be read at a date by a committee's file. Bioconductor packages NCBI's table for pig (`org.Ss.eg.db`, from its release 2.3) and rhesus (`org.Mmu.eg.db`, from 2.5), not for cynomolgus (the stored indexes); they are not fetched. For these organisms the experiment can say what VGNC's current set links today (table (c) with reading `a` alone) and, for pig and rhesus, what NCBI's symbols named at a date.

### An organism held out: zebrafish

Zebrafish is held out of development for every rule of place: nothing of it sets a constant, and its committee's records judge those rules once (the contests experiment, "An organism held out"). How its committee, ZFIN, pairs its genes with Ensembl's, read at ZFIN's own pages on 2026-12-01 (its downloads page and its curation records ZDB-PUB-061101-1, ZDB-PUB-190221-12, ZDB-PUB-230516-87 and ZDB-PUB-240305-9): links to Ensembl's gene records come from an automated exchange between ZFIN and Ensembl, in which Ensembl associates its genes with cDNAs that match at least 90 % of the identity of the Ensembl gene and ZFIN's own associations of those cDNAs with its genes make the link; since 2019 the pairs of gene and transcript identifiers are made semi-automatically, by that exchange and by curation; ZFIN stores only associations that are one to one between a ZFIN gene and an Ensembl gene, and pairs its records with NCBI's through those curated Ensembl ids beside its weekly matching of shared RNA accessions. So ZFIN's pairing rests on sequence (cDNAs against Ensembl's gene models on today's assembly) and on curation, not on Ensembl's mapping of stable ids or on the chain between assemblies; and it is partly made with Ensembl itself, so Ensembl's display of a ZFIN record on a gene and ZFIN's pair of that record are not two independent voices.

The step `fetch zfin` stores ZFIN's current files (`raw/zfin/`): `ensembl_1_to_1.txt` (a gene record, its type, its symbol and its one Ensembl gene) and `zdb_history.txt` (a former identifier and the current one it was merged into; a former identifier with no current one was deleted). The step `held_out` makes truth (c) for the organism by reading `a` as for human and mouse, from Ensembl's core tables of every release up to the snapshot as IDTrack stores them (no release after the snapshot is opened): the committee identifier of a gene's display cross-reference at the last release that had one, followed through ZFIN's merges to its record today and that record's Ensembl gene (`tables/ensembl_ids_danio_rerio.tsv.gz`; a record ZFIN keeps without a one-to-one Ensembl gene names none, a deleted one is withdrawn). Ensembl's stored tables of zebrafish begin at release 65, so ids last listed before it have no reading. Coexisting duplicates are read by the document's rule (named) and printed under the wider one.

## Reproduce

`idtrack-repro experiments submit authority_record` makes every step below ([Reproducing the paper](../reproduce.md)); its steps:

<!-- steps: authority_record (generated by `idtrack-repro experiments plan --markdown`; do not edit) -->
| step | what | command | writes | after | cores, memory, time limit | needs |
|---|---|---|---|---|---|---|
| fetch | the bucket's listing, HGNC's archived sets and withdrawn lists, VGNC's pig set, MGI's index | `python -m idtrack_reproducibility.experiments.authority_record.fetch listing hgnc vgnc mgi` | `raw/SOURCES.tsv`, `raw/hgnc/index.jsonl` |  | 1, 1 GB, 0.5 h | network |
| fetch_bioc | NCBI Gene's table as packaged by Bioconductor, every release from 2.1 to 3.22 | `python -m idtrack_reproducibility.experiments.authority_record.fetch bioc` | `raw/bioc/index.jsonl` | `fetch` | 1, 1 GB, 0.5 h | network |
| fetch_zfin | the zebrafish committee's current files: its records with their Ensembl genes, its merges | `python -m idtrack_reproducibility.experiments.authority_record.fetch zfin` | `raw/zfin/index.jsonl` | `fetch_bioc` | 1, 1 GB, 0.5 h | network |
| held_out | truth (c) for zebrafish, held out: reading a from Ensembl's stored tables up to the target | `python -m idtrack_reproducibility.experiments.authority_record.held_out --organism danio_rerio --graph {graph:danio_rerio} --committee ZFIN_ID --snapshot 116` | `tables/ensembl_ids_danio_rerio.tsv.gz` | `fetch_zfin` | 1, 1 GB, 0.5 h | IDTrack |
| symbols | truth (a): a symbol at a date by HGNC's archive; MGI's undated record | `python -m idtrack_reproducibility.experiments.authority_record.symbols` | `tables/symbol_periods_homo_sapiens.tsv.gz`, `tables/symbol_events_homo_sapiens.tsv.gz`, `tables/reassigned_homo_sapiens.tsv`, `tables/symbol_periods_mus_musculus.tsv.gz`, `tables/inputs_symbols.tsv` | `fetch` | 1, 4 GB, 0.5 h |  |
| dated | reading d: the Ensembl gene ids that HGNC's dated files link to a record | `python -m idtrack_reproducibility.experiments.authority_record.dated --organism {organism}` (per organism: homo_sapiens, mus_musculus) | `tables/dated_links_{organism}.tsv.gz` | `fetch` | 1, 9 GB, 0.5 h |  |
| bioc | truth (a) for NCBI's era: a symbol's runs in the packaged tables | `python -m idtrack_reproducibility.experiments.authority_record.bioc --organism {organism}` (per organism: homo_sapiens, mus_musculus) | `tables/ncbi_symbols_{organism}.tsv.gz`, `tables/ncbi_packages_{organism}.tsv` | `fetch_bioc` | 1, 1 GB, 0.5 h |  |
| ncbi | truth (b): an NCBI gene id's fate | `python -m idtrack_reproducibility.experiments.authority_record.ncbi --organism {organism}` (per organism: homo_sapiens, mus_musculus) | `tables/ncbi_fate_{organism}.tsv.gz`, `tables/inputs_ncbi_{organism}.tsv` | `bioc` | 1, 9 GB, 0.5 h |  |
| ensembl_ids | truth (c): the Ensembl gene ids that carried a committee's name | `python -m idtrack_reproducibility.experiments.authority_record.ensembl_ids --organism {organism}` (per organism: homo_sapiens, mus_musculus) | `tables/ensembl_ids_{organism}.tsv.gz`, `tables/inputs_ensembl_ids_{organism}.tsv` | `dated` | 1, 10 GB, 0.5 h |  |
| measure | the 2x2 of retired named ids, symbol changes, reassigned symbols | `python -m idtrack_reproducibility.experiments.authority_record.measure --organism {organism}` (per organism: homo_sapiens, mus_musculus) | `results/measure_{organism}.md`, `results/retired_2x2_{organism}.tsv`, `results/symbol_changes_{organism}.tsv`, `results/reassigned_{organism}.tsv` | `ensembl_ids`, `ncbi`, `symbols` | 1, 9 GB, 0.5 h |  |
| lines | the lines of both tasks, IDTrack's queries and the routes that are not IDTrack | `python -m idtrack_reproducibility.experiments.authority_record.lines --organism {organism} --release-dates {idtrack_source}/docs/release_dates.csv` (per organism: homo_sapiens, mus_musculus) | `lines/retired_{organism}.tsv.gz`, `queries/retired_{organism}.tsv`, `routes/retired_{organism}.tsv.gz`, `lines/symbols_{organism}.tsv.gz`, `queries/symbols_{organism}.tsv`, `routes/symbols_{organism}.tsv.gz` | `ensembl_ids`, `ncbi`, `symbols` | 1, 8 GB, 0.5 h |  |
| answers_retired | IDTrack's answers to the retired ids | `python -m idtrack_reproducibility.experiments.authority_record.answers --graph {graph} --queries {root}/queries/retired_{organism}.tsv --out {root}/answers/retired_{organism}_idtrack-{label}.tsv.gz` (per organism: homo_sapiens, mus_musculus) | `answers/retired_{organism}_idtrack-{label}.tsv.gz` | `lines` | 1, 3 GB, 0.5 h | IDTrack |
| answers_symbols | IDTrack's answers to the symbols at their dates | `python -m idtrack_reproducibility.experiments.authority_record.answers --graph {graph} --queries {root}/queries/symbols_{organism}.tsv --out {root}/answers/symbols_{organism}_idtrack-{label}.tsv.gz` (per organism: homo_sapiens, mus_musculus) | `answers/symbols_{organism}_idtrack-{label}.tsv.gz` | `lines` | 1, 3.5 GB, 0.5 h | IDTrack |
| score_retired | every route scored on the retired ids | `python -m idtrack_reproducibility.experiments.authority_record.score --organism {organism} --task retired --answers {root}/answers/retired_{organism}_idtrack-{label}.tsv.gz` (per organism: homo_sapiens, mus_musculus) | `scores/retired_{organism}.tsv.gz`, `results/score_retired_{organism}.md`, `results/summary_retired_{organism}.tsv`, `scores/retired_{organism}_sealed.tsv.gz`, `results/score_retired_{organism}_sealed.md`, `results/summary_retired_{organism}_sealed.tsv` | `answers_retired` | 1, 9 GB, 0.5 h | IDTrack |
| score_symbols | every route scored on the symbols at their dates | `python -m idtrack_reproducibility.experiments.authority_record.score --organism {organism} --task symbols --answers {root}/answers/symbols_{organism}_idtrack-{label}.tsv.gz` (per organism: homo_sapiens, mus_musculus) | `scores/symbols_{organism}.tsv.gz`, `results/score_symbols_{organism}.md`, `results/summary_symbols_{organism}.tsv`, `scores/symbols_{organism}_sealed.tsv.gz`, `results/score_symbols_{organism}_sealed.md`, `results/summary_symbols_{organism}_sealed.tsv` | `answers_symbols` | 1, 9 GB, 0.5 h | IDTrack |
| cases | the named cases of human | `python -m idtrack_reproducibility.experiments.authority_record.cases --organism homo_sapiens --label {label}` | `results/cases_homo_sapiens.md`, `results/cases_homo_sapiens_sealed.md` | `answers_retired`, `measure` | 1, 9 GB, 0.5 h | IDTrack |
<!-- end of steps -->

The steps that ask or score IDTrack (`answers_*`, `score_*`, `cases`) are made again when IDTrack's version changes. The numbers of [the pilot](#the-pilot), to compare with a new run:

| number | file (in `<experiments>/authority_record/`) | where |
| --- | --- | --- |
| retired named ids on the reference assembly (reading `a`): human 4,584, mouse 10,038 | `results/retired_2x2_<organism>.tsv` | the sum of `n` over reading `a`, reference `1` |
| the committee's gene alive, Ensembl's record silent at both levels: human 2,215 (48.3 %), mouse 2,153 (21.4 %) | `results/measure_<organism>.md` | the line "No recorded successor at any level while the committee's gene is alive" |
| changed symbols, open half: right by IDTrack with inferred links 64.7 % (human), 63.5 % (mouse) | `results/score_symbols_<organism>.md` | stratum `changed`, route `idtrack_inferred` |
