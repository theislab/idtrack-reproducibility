# Experiment `uc_lncrna`: the non-coding literature made readable

Thousands of papers name a long non-coding RNA by a name that Ensembl's annotation gave it at one release and has since withdrawn: a clone-based name (`RP11-445H22.4`: a clone of the RP11 library and a serial number) or an accession-based name (`AC092718.4`: the sequence accession of a clone and a serial number). Today's tables do not hold these names, and an accession-based name is renumbered when a neighbour on the same clone gets a symbol, so that the same string names another gene at another release. This experiment measures, on the papers themselves and with truths IDTrack did not write, how often each way of reading such a name finds the gene the paper measured, how often it finds another gene, and whether published prognostic signatures written in such names can be computed again, and give the published result, on the cohort they were built on as it is served today.

The code is `idtrack_reproducibility.experiments.uc_lncrna`; its store is `<data root>/experiments/uc_lncrna/` (or `$IDTRACK_UC_LNCRNA_STORE`): `raw/` (every fetched or imported file as it came, with `raw/index.jsonl`), `tables/` (what is read from the papers and the files, independent of IDTrack), `routes/` (the answers of the routes that are not IDTrack), `answers/<version>/` (IDTrack's answers), `scores/<version>/`, `signatures/` and `signatures/<version>/`, `readings/` (the texts the readers read).

## What it measures

- **Reading a name**: for every clone-based or accession-based name of a paper (a *question*: one paper and one name), the gene each route reads it as, against the gene the paper itself says it measured.
- **The release a paper used**: what the papers' methods say of the annotation that named their genes, read twice (by rule and by a reader), and how often they say it at all.
- **A published result computed again**: prognostic risk scores (sums of coefficient times expression) published with such names, computed on the same TCGA cohort from the public hub's matrix of today (GENCODE 36), by each route: how many can be computed whole, and whether high-risk patients still have worse overall survival.

## The population

The papers are those of two Europe PMC searches (clone-name tokens with lncRNA terms; accession-name tokens with lncRNA terms; the stored pages of `raw/epmc/search/`) whose title or abstract carries a full clone-based or accession-based name (`papers.CLONE`, `papers.ACCESSION`): 2,672 papers. Their names in the title, the abstract and, for the papers PubMed Central holds in open access, the full text (`fulltext.py`) are the questions.

## The truths

Neither truth is Ensembl's naming read back:

- **`primer`, the paper's own primers.** The qPCR primers (and siRNA sequences) a paper prints for a name, read from its tables and text (`fulltext.py`), matched exactly to every transcript sequence of the target release (`target.py`; `primers.py`): the genes whose transcripts hold the forward primer and, downstream, the reverse primer's reverse complement within 3,000 bases. What a sequence matches does not depend on any name. A pair held only in the other order (`pair_swapped`: the primers written the other way, or the antisense partner at the same place) is not a truth; nor a pair whose sequences stand under two labels of the paper, or whose gene the paper names elsewhere as the label of another pair (`claimed_twice`: a pair read under the wrong label). A pair whose primers lie in no transcript of the target release (`none`) or only one of them (`one_primer`) decides nothing and is counted.
- **`printed`, the Ensembl gene id the paper prints beside the name** (in the same table row, or within 60 characters after the name with no other name between): a second identifier the authors wrote. Where that id is retired, Ensembl's record walked to the target release (`names.Walk`: the gene record, then the transcripts' and translations' record) gives its gene; the tier is stored.

**The instrument's check** (no answer of IDTrack): the same papers' primer pairs for genes named by a current HGNC symbol of one Ensembl gene (reference genes, protein-coding genes) must measure that gene (`tables/controls.tsv`), counted by the step `instrument` of its own (`report --instrument`, `tables/instrument.tsv`), which reads no answer of IDTrack and is not made again for a new version of it.

**What the truths cannot decide**: a name with no printed primer and no printed id (most questions); a name whose primers lie in no transcript of the target release; a name the paper measured with primers of an overlapping gene, which the primers then name instead (counted as the route's error although the paper's intention may have been the name's own gene: the cases are listed).

## Routes

Every route answers every question (`routes.py`, `answers.py`):

| route | what it does |
| --- | --- |
| `exact_target` | the name in the target release's gene table (GENCODE's release of it) |
| `hgnc` | HGNC's current set as its multi-symbol checker reads a name: approved, else previous, else alias symbol |
| `ncbi` | NCBI's gene_info: symbol, else synonym |
| `two_line` | the two-line recipe for a list without ids: the updated symbol where the updater knows the name, else the exact name |
| `stated`, `stated_next`, `stated_prev` | the archive table of the release the paper's methods state, of the next and of the previous release (one release off), walked to the target release by Ensembl's record |
| `era` | the archive table of the newest release at least a year before the paper |
| `newest` | the newest table that holds the name |
| `by_hand` | the release found by hand: the release whose table holds the most of the paper's names (every table from 54 to the target release compared; a tie to the newest) |
| `release_aware` | the stated release where there is one, else the release found by hand; walked to the target release |
| `idtrack_undated` | IDTrack's `convert(name)` without a release |
| `idtrack_recorded` | the same with recorded links only (inferred links off, `inference=False` (`allow_bridges=False` before IDTrack 0.2.0)) |
| `idtrack_self_dated` | the paper's names dated by IDTrack itself (`words.date`: `date_list`, read at its range; on a tree with `source_inference`, the first release of its band), then `convert(name, from_release=...)` |
| `idtrack_given` | `convert(name, from_release=<stated release>)` where the paper states one |
| `idtrack_era` | `convert(name, from_release=<era release>)` (a sensitivity) |

For the signatures the target is the hub's matrix (GENCODE 36, Ensembl 102): `exact_v36` (the term among the matrix's own gene names, the usual way) replaces `exact_target`, the archive routes walk to 102, and IDTrack converts to 102.

## Scoring

One rule scores one answer (`score.outcome`): with the truth a set T of genes and the answer a set A, `right` when A is a non-empty subset of T, `tie` when A meets T and holds another gene, `wrong` when A is non-empty and misses T (harm: the name read as another gene), `none` when the route gives no gene. Shares carry Wilson intervals; differences between IDTrack and another route are paired on the same questions, with a 95 % interval from 2,000 bootstrap draws over papers (`score.py`). Strata: clone-based and accession-based names; `reused` names (the name named more than one gene set over Ensembl's tables) against `stable`; papers that state a release against those that do not; `region=primary` where every truth gene lies on the primary assembly.

**Dated against undated** (`report.dated`; `scores/<version>/dated.tsv`, `dated_crossed.tsv`): IDTrack without a release (`idtrack_undated`) and IDTrack given the release its own dating of the paper's names gives (`idtrack_self_dated`), on the same questions, per truth and class. The class `reused` is the stratum above, fixed from Ensembl's tables of every release before any answer was read (`routes/readings.tsv`, `n_readings` above 1); `stable` the other names; `all` both. Per class: the questions, papers and names; each reading's right, tie, wrong (another gene) and none, with Wilson intervals; the paired differences self-dated minus undated in the shares right, wrong and none, with a 95 % interval from 2,000 draws of papers; and the questions by the pair of outcomes (`dated_crossed.tsv`). The class `post_hoc_latest` is a subset defined after named cases were read and is given only for the record: reused names whose primers measure one of the name's readings, read undated as the reading of the latest release, which is not the primers' (`report.latest_swap`).

## The fold

The unit is the paper, `PMID:<n>`: sealed when `int(sha256("idtrack-fold-2026-11-30:" + unit)[:8], 16) % 2 == 1`. Full texts of both halves are fetched, stored and read, each half apart (`fulltext --half open`, `fulltext --half sealed`, `primers --half sealed`: the sealed half's tables carry `_sealed` before the extension), and every question of both halves is asked of every route, IDTrack's included. Every table of truth and of scores carries the `fold` of its paper. The rates, the paired differences, the coverage, the headline, `dated.tsv`, `dated_crossed.tsv`, `wrong_kinds.tsv` and the signatures' summary are written for the open half, the sealed half and both ([the fold](../fold.md); `fold.halves` over the papers; column `fold`), each row with its judged units (`judged_units`, the papers or signatures) and the papers of the sealed half left out as seen (`seen_left_out`). The published files hold the open half and the routes without IDTrack; the rows of IDTrack's routes held out, with those of every route compared with them, lie in sealed twins (`<name>_sealed.tsv`), unpublished until the fold is opened ([the sealed half](../reproduce.md#the-sealed-half)); IDTrack's answers with their record (`answers/<label>/manifest.json`, which holds IDTrack's own dating of every paper) and `lines.tsv` hold both halves and are declared sealed, as are IDTrack's answers to the sealed half's signatures with their record (`signatures/<label>/idtrack_sealed.tsv` and `idtrack_sealed.tsv.json`). The named cases, `reused.tsv` and the seeded second reading of methods are of the open half.

## The signatures

Chosen by rule before any score was computed (`signatures.py`, `choose`), for each half apart by the same rule (`choose --half sealed` writes `signature_choice_sealed.tsv`, and the sealed half's signatures are computed into `signatures/<version>/scores_sealed.tsv`): among the half's papers whose full text prints a risk score as coefficients (at least three terms, at least one a clone-based or accession-based name; a term is a label some release's table or HGNC holds), those whose title names one TCGA study (`TCGA_STUDIES`) and whose text names the same project most often by its code; ordered by Europe PMC's citation count; the first twelve (`cited`) and the first eight with a clone-based term (`clone`). Each is computed on the hub's STAR FPKM matrix of its project (log2(FPKM + 1)), on primary tumours, one sample per patient, with the hub's overall survival: Cox's hazard ratio per standard deviation of the score and for the high against the low half (median split), with the log-rank test (`survival.py`). The published value it is compared with is read by hand into `published.tsv` of this package, one row for each chosen signature of both halves, from the paper's full text as `readings export` writes it (`readings/signatures/<unit>.txt`: the stored text, then its tables; no supplementary file is read): the training cohort (`cohort`, `training_is_tcga`) and how it was split (`split`: `all` where the whole TCGA cohort trains, `train_part` where a part of it does), the endpoint, the risk score's hazard ratio as printed with its interval and p (`hr_kind`: `continuous` for the score as a variable, also where the paper does not state its coding, or `high_vs_low`; univariate in the training cohort where the paper prints it, else the multivariate one, `continuous_multivariate`), the log-rank p (`km_p`), the direction, the expression measure and annotation as stated, the terms with their coefficients as printed, and the sentence or table row the values rest on (`quote`); `notes` says where each value stands (section, table or figure), the other hazard ratios printed, and what the paper gives only in a figure or a supplement, which is left empty. Beside the 38 signatures the run chooses, `published.tsv` holds six more of the open half, read by the same rule, which the split exercise of the sealed code ([the fold](../fold.md)) chooses within its smaller half and the run does not. Where a paper prints its signature's coefficients both in the table of its fitted model and in a formula, the more precise of the two is read where they agree up to rounding; where they differ otherwise, the table is read (a sign: PMID:34899682, whose formula prints `AL162231.2` with -0.32 against the table's 0.319; two values exchanged: PMID:34876056; a digit: PMID:35942287; a term's name: PMID:36092903). The rule's reading of a paper's coefficients serves the choice alone: it decides which papers are candidates and which are taken, and the stratum each is drawn in (`signature_choice.tsv` keeps its counts, `terms`, `named_terms`, `clone_terms`). The signature asked of every route and scored is the paper's own: `choose` writes `signature_terms.tsv` from the terms of `published.tsv` (each term's kind by `fulltext.label_kind`), and stops, the choice written, while a chosen signature has no row there; `routes`, IDTrack's answers and `compute` read that file. A signature whose paper prints no coefficient for a term has its terms counted, how many each route finds, and no score: `unscored` says `coefficient not printed` in the scores and the headline.

The rule's reading differs from the paper's own signature in eight of the 38 chosen papers, and in one of the six read for the split exercise (PMID:37822882); the paper's is scored in each:

| paper | half | the rule's reading | the paper's signature (`published.tsv`) |
| --- | --- | --- | --- |
| PMID:31558162 | open | `HOXB13-AS1` | `HOXB13-AS1_2`, as the formula and Table 4 print it |
| PMID:34603396 | open | four terms | five: the formula's `-0.11*SPINK5` too |
| PMID:40291472 | open | `AP001372.2`, `RP11-505K9.1` and `LINC00996` with positive coefficients | the same with the formula's minus signs (-0.659783022, -0.652465319, -1.627006889) |
| PMID:37822882 | open (split exercise) | `LINC01352`, `AC090559.1` and `MHENCR` with positive coefficients | the same with the formula's minus signs (-0.604, -0.404, -0.340) |
| PMID:32908814 | sealed | 16 of the 32 rows of Table 2, the univariate screen, with its coefficients | the ten-term formula of the Results (five of its terms not among the 16, the others with other coefficients) |
| PMID:38116063 | sealed | the 38 rows of Table 1, univariate Cox coefficients | three genes, `AC016738.4`, `RP11-770J1.4` and `CTXN1`, with no coefficient printed (not scored) |
| PMID:34966747 | sealed | a term `cell`, and coefficients cut at a comma (0.728 for 0.728,496) | fifteen terms, the comma read as grouping the decimals (0.728496) |
| PMID:38127056 | sealed | six terms | seven: `LINCO1210` too, written so (a letter O) in Table 2 and the formula |
| PMID:34312372 | sealed | nine terms | ten: `AC090559.1` too, which the formula prints broken (`A). (C090559.1)`) and the same section names whole |

A name the paper misprints stays as printed (`LINCO1210`, `HOXB13-AS1_2`): the table holds what the paper prints, and each route reads it as it can. The signatures' headline gives each signature with its half (`fold`); its sealed signatures' rows of IDTrack's routes lie in `signatures/<version>/headline_sealed.tsv` with every route's row of them.

## Design fixed in advance

- The truths, the routes, the scoring rule, the strata, the fold, the rule choosing the signatures and the named cases (`report.py`) as above.
- The tables read by hand: `methods_reading.tsv` (a second reading of the methods of 60 open-half papers drawn with seed 20261130, `readings.py`; sha256 `e9703719dff8157cd82bf0517cc9eb96023a393b2c5d747b3f3a6f354f959502`) and `published.tsv` (sha256 `37689e2027fa7d77c23efddccf22e7c581eef750525d290555193cf8017ccb37`).

## The pilot (IDTrack 0.1.3, open half)

At release 115, the target of IDTrack 0.1.3's graphs. Units: a question is one paper and one name; intervals are Wilson intervals over questions, and differences between routes are paired with a bootstrap over papers (`scores/0.1.3/paired.tsv`).

- **Population**: 2,672 papers (open half 1,313, of which 836 open access and 833 with a full text served whole); 3,777 questions on the open half (1,126 clone-based, 2,651 accession-based names). Today's tables answer almost none of them: Ensembl 115's table 1 (0.03 %), HGNC 595 (15.8 %), NCBI 7; the newest archive table that holds the name answers 3,553 (94.1 %), IDTrack without a release 3,538 (93.7 %) (`coverage.tsv`).
- **The instrument's check**: of 308 primer pairs printed for genes with a current HGNC symbol and held as a pair by a transcript of 115, 295 measure the gene of their label (95.8 %, 92.9 to 97.5 %; `tables/instrument.tsv`): the reading of primers and labels from the texts errs for about one pair in twenty-five.
- **Primer truth** (175 questions in 99 papers): right by Ensembl 115's table 0; by HGNC 31 (17.7 %, 12.8 to 24.1 %; 4 wrong); by the newest archive table 139 (79.4 %, 72.8 to 84.8 %; 31 wrong); by the release found by hand 135 (77.1 %; 29 wrong); by the release-aware baseline 134 (76.6 %; 28 wrong); by IDTrack without a release 137 (78.3 %, 71.6 to 83.8 %; 31 wrong, 17.7 %), with recorded links only 135, dated by itself 132. IDTrack against the newest table: −1.1 points (−2.8 to 0.0); against the release found by hand: +1.1 (−2.3 to +4.7): level. On the primary assembly (160 questions) the same.
- **Printed-id truth** (209 questions in 96 papers): Ensembl 115's table 0; HGNC 38 (18.2 %); newest table 180 (86.1 %; 26 wrong); by hand 182 (87.1 %; 22 wrong); release-aware 181 (86.6 %; 21 wrong); IDTrack without a release 176 (84.2 %, 78.7 to 88.5 %; 28 wrong); IDTrack given the stated release, on the 23 questions of papers that state one, 23 of 23.
- **Names that named more than one gene** (`reused.tsv`): 88 of the 175 primer-truth questions; on them every route that reads archive tables or history is wrong for about a quarter (newest table 24, IDTrack 25), against 7 and 6 of the 87 stable names. In 64 of the 88 the gene the primers measure is one of the name's own readings at some release; there the newest table reads the other reading for 8 (12.5 %, 6.5 to 22.8 %), IDTrack without a release for 9, the release found by hand for 7.
- **Dated against undated on the names that named more than one gene** (`dated.tsv`, `lines` = `reused`, truth `primer`): 88 questions (86 names in 60 papers). Without a release IDTrack reads 61 right (69.3 %, 59.0 to 78.0 %), 25 as another gene and 2 not at all; dated by itself, 56 right (63.6 %, 53.2 to 72.9 %), 24 as another gene and 8 not at all. Self-dated minus undated: −5.7 points right (−21.6 to +9.0), −1.1 points wrong (−13.5 to +12.2), +6.8 points none (0.0 to +13.6). Dating turns 11 wrong answers right, 11 right answers wrong and 5 right answers into none (`dated_crossed.tsv`); on the 87 questions of stable names the two readings give the same outcome on every question. The subset defined after the cases were read (`post_hoc_latest`) holds 8 questions, all read as another gene undated and right dated. Against the printed ids, on the 95 reused questions: undated 74 right, dated 67, −7.4 points (−19.3 to +3.0).
- **Where wrong answers lie** (`wrong_kinds.tsv`): of IDTrack's 31 wrong answers against the primers, 25 are within 100 kb of the gene the primers measure (in 9 of them the primers measure a protein-coding gene), 5 lie on another chromosome.
- **The release a paper states**: by the first reading, 44 of the 833 open-half full texts state a GENCODE or Ensembl release (5.3 %, 4.0 to 7.0 %). On the seeded sample of 60, the second reading finds a release in 8 (13.3 %, 6.9 to 24.2 %), the first in 3 of these 8 and in no other paper; the two readings agree on 55 of 60. Most papers name their source (TCGA, a microarray) and no release (`tables/methods_agreement.tsv`).
- **The signatures** (19 chosen; `signatures/0.1.3/summary.tsv`, `headline.tsv`; computed on the rule's reading of the terms, which differs from the paper's own signature in three of them, above): every one trained on TCGA (`published.tsv`). Of the 8 written with clone-based names, the matrix's own names (the usual way) compute none whole; HGNC and the two-line recipe 1; the newest archive table 6; the release found by hand 4; the release-aware baseline 3; IDTrack without a release 8 (one through an inferred link to a protein-coding gene), with recorded links only 7. The high-risk half has worse overall survival at p < 0.05, computed whole, by the usual way in 0 of 8, by the newest table in 4, by IDTrack in 5. Of the 11 others (the most cited, with no clone-based term), the usual way computes 8 whole and IDTrack 9, with 8 such associations each.

## How to run

```
python -m idtrack_reproducibility.experiments.uc_lncrna.fetch imports      # with IDTRACK_UC_LNCRNA_FROM_<ORIGIN>, or the mirror
python -m idtrack_reproducibility.experiments.uc_lncrna.papers
python -m idtrack_reproducibility.experiments.uc_lncrna.fetch fulltext --half both
python -m idtrack_reproducibility.experiments.uc_lncrna.fulltext --half open
python -m idtrack_reproducibility.experiments.uc_lncrna.fulltext --half sealed
python -m idtrack_reproducibility.experiments.uc_lncrna.primers
python -m idtrack_reproducibility.experiments.uc_lncrna.primers --half sealed
python -m idtrack_reproducibility.experiments.uc_lncrna.truth
python -m idtrack_reproducibility.experiments.uc_lncrna.routes
python -m idtrack_reproducibility.experiments.uc_lncrna.answers --graph <human graph> --label <label>   # with IDTrack
python -m idtrack_reproducibility.experiments.uc_lncrna.score --label <label>
python -m idtrack_reproducibility.experiments.uc_lncrna.signatures choose
python -m idtrack_reproducibility.experiments.uc_lncrna.fetch cohorts
python -m idtrack_reproducibility.experiments.uc_lncrna.signatures routes
python -m idtrack_reproducibility.experiments.uc_lncrna.answers --graph <human graph> --label <label> --target 102 \
    --questions <store>/signatures/questions.tsv --out <store>/signatures/<label>/idtrack.tsv
python -m idtrack_reproducibility.experiments.uc_lncrna.signatures compute --label <label>
python -m idtrack_reproducibility.experiments.uc_lncrna.signatures choose --half sealed   # and routes, answers and compute
    # of the sealed half the same way, with --half sealed and the files named *_sealed (steps.py)
python -m idtrack_reproducibility.experiments.uc_lncrna.readings export
python -m idtrack_reproducibility.experiments.uc_lncrna.readings agree
python -m idtrack_reproducibility.experiments.uc_lncrna.report --instrument   # the instrument's check: no IDTrack, no label
python -m idtrack_reproducibility.experiments.uc_lncrna.report --label <label>
```

The steps, their order, outputs and measured limits are declared in `steps.py` ([Reproduce](#reproduce)); the fetched files in the committed manifest `fetched.tsv` (path, address, time, bytes, sha256, and whether the source serves the same bytes again).

## What is stored for good and what is rebuilt

Kept for good: `raw/` (Europe PMC's search pages, the full texts of both halves, Ensembl's transcript sequences of the target release (and of release 115, which the results of IDTrack 0.1.3 read), the hub's gene map, matrices and survival tables) and the two tables read by hand. Rebuilt from them: everything under `tables/`, `routes/`, `signatures/`, `readings/`; when the package changes, only `answers/<version>/`, `scores/<version>/` and `signatures/<version>/`. The store writes as the survey's store does; an imported file is copied under a temporary name of its own and then linked to its name, never into a file or a link that is there (`idtrack_reproducibility.rawfile`).

## Reproduce

`idtrack-repro experiments submit uc_lncrna` makes every step below ([Reproducing the paper](../reproduce.md)); its steps:

<!-- steps: uc_lncrna (generated by `idtrack-repro experiments plan --markdown`; do not edit) -->
| step | what | command | writes | after | cores, memory, time limit | needs |
|---|---|---|---|---|---|---|
| imports | the files earlier studies fetched, moved in with their records | `python -m idtrack_reproducibility.experiments.uc_lncrna.fetch imports` | `raw/epmc/search/rp_p000.json`, `raw/epmc/search/acc_p000.json`, `raw/ensembl/release-116/Homo_sapiens.GRCh38.cdna.all.fa.gz`, `raw/ensembl/release-116/Homo_sapiens.GRCh38.ncrna.fa.gz`, `raw/xena/gencode.v36.annotation.gtf.gene.probemap` |  | 1, 1 GB, 0.5 h | network |
| papers | the papers whose title or abstract names a gene by a clone or accession name, with the fold | `python -m idtrack_reproducibility.experiments.uc_lncrna.papers` | `tables/papers.tsv`, `tables/abstract_names.tsv` | `imports` | 1, 1 GB, 0.5 h |  |
| fulltext_fetch | the open-access full texts of both halves (NCBI's E-utilities, forty a request) | `python -m idtrack_reproducibility.experiments.uc_lncrna.fetch fulltext --half both` | `raw/ncbi/pmc/*.xml` | `papers` | 1, 1 GB, 1 h | network |
| fulltext | names, printed ids, primers, statements and coefficients read from the open half's texts | `python -m idtrack_reproducibility.experiments.uc_lncrna.fulltext --half open` | `tables/text_names.tsv`, `tables/printed_ids.tsv`, `tables/primers.tsv`, `tables/statements.tsv`, `tables/coefficients.tsv`, `tables/texts.tsv` | `fulltext_fetch` | 1, 1 GB, 0.5 h |  |
| fulltext_sealed | the same read from the sealed half's texts | `python -m idtrack_reproducibility.experiments.uc_lncrna.fulltext --half sealed` | `tables/text_names_sealed.tsv`, `tables/printed_ids_sealed.tsv`, `tables/primers_sealed.tsv`, `tables/statements_sealed.tsv`, `tables/coefficients_sealed.tsv`, `tables/texts_sealed.tsv` | `fulltext_fetch` | 1, 1 GB, 0.5 h |  |
| primers | each primer pair matched exactly to the target release's transcripts | `python -m idtrack_reproducibility.experiments.uc_lncrna.primers` | `tables/primer_genes.tsv`, `tables/primer_hits.tsv.gz` | `fulltext` | 1, 2.5 GB, 0.5 h |  |
| primers_sealed | the sealed half's primer pairs matched the same way | `python -m idtrack_reproducibility.experiments.uc_lncrna.primers --half sealed` | `tables/primer_genes_sealed.tsv`, `tables/primer_hits_sealed.tsv.gz` | `fulltext_sealed` | 1, 2.5 GB, 0.5 h |  |
| truth | the questions of both halves with the papers' two truths, the controls, the stated releases | `python -m idtrack_reproducibility.experiments.uc_lncrna.truth` | `tables/questions.tsv`, `tables/controls.tsv`, `tables/statements_by_paper.tsv` | `primers`, `primers_sealed` | 1, 7 GB, 0.5 h |  |
| routes | today's tables, the archive tables and the record walked: every route but IDTrack | `python -m idtrack_reproducibility.experiments.uc_lncrna.routes` | `routes/answers.tsv`, `routes/readings.tsv`, `routes/by_hand.tsv` | `truth` | 1, 10 GB, 0.5 h |  |
| answers | IDTrack's answers: undated, recorded links only, self-dated, given the release | `python -m idtrack_reproducibility.experiments.uc_lncrna.answers --graph {graph:homo_sapiens} --label {label}` | `answers/{label}/answers.tsv`, `answers/{label}/manifest.json` | `truth` | 1, 3 GB, 0.5 h | IDTrack |
| score | every route against the papers' truths, for the open half, the sealed half and both | `python -m idtrack_reproducibility.experiments.uc_lncrna.score --label {label}` | `scores/{label}/lines.tsv`, `scores/{label}/rates.tsv`, `scores/{label}/paired.tsv`, `scores/{label}/coverage.tsv`, `scores/{label}/rates_sealed.tsv`, `scores/{label}/paired_sealed.tsv`, `scores/{label}/coverage_sealed.tsv` | `routes`, `answers` | 1, 1 GB, 0.5 h | IDTrack |
| signature_choice | the signatures chosen by rule, with their papers' terms | `python -m idtrack_reproducibility.experiments.uc_lncrna.signatures choose` | `tables/signature_choice.tsv`, `tables/signature_terms.tsv`, `tables/signature_candidates.tsv` | `truth` | 1, 4 GB, 0.5 h |  |
| signature_choice_sealed | the sealed half's signatures chosen by the same rule, with their papers' terms | `python -m idtrack_reproducibility.experiments.uc_lncrna.signatures choose --half sealed` | `tables/signature_choice_sealed.tsv`, `tables/signature_terms_sealed.tsv`, `tables/signature_candidates_sealed.tsv` | `truth`, `fulltext_sealed` | 1, 4 GB, 0.5 h |  |
| cohorts | the hub's FPKM matrix and survival table of each chosen signature's TCGA project | `python -m idtrack_reproducibility.experiments.uc_lncrna.fetch cohorts` | `raw/xena/TCGA-*.star_fpkm.tsv.gz`, `raw/xena/TCGA-*.survival.tsv.gz` | `signature_choice`, `signature_choice_sealed` | 1, 1 GB, 1 h | network |
| signature_routes | each term read by every route but IDTrack, to GENCODE 36 | `python -m idtrack_reproducibility.experiments.uc_lncrna.signatures routes` | `signatures/routes.tsv`, `signatures/questions.tsv` | `signature_choice` | 1, 6 GB, 0.5 h |  |
| signature_answers | IDTrack's answers to the terms, to release 102 (the matrix's annotation) | `python -m idtrack_reproducibility.experiments.uc_lncrna.answers --graph {graph:homo_sapiens} --label {label} --target 102 --questions {root}/signatures/questions.tsv --out {root}/signatures/{label}/idtrack.tsv` | `signatures/{label}/idtrack.tsv`, `signatures/{label}/idtrack.tsv.json` | `signature_routes` | 1, 3 GB, 0.5 h | IDTrack |
| signature_scores | each signature computed again by every route, with its survival association | `python -m idtrack_reproducibility.experiments.uc_lncrna.signatures compute --label {label}` | `signatures/{label}/scores.tsv` | `signature_answers`, `cohorts` | 1, 2 GB, 0.5 h | IDTrack |
| signature_routes_sealed | the sealed half's terms read by every route but IDTrack | `python -m idtrack_reproducibility.experiments.uc_lncrna.signatures routes --half sealed` | `signatures/routes_sealed.tsv`, `signatures/questions_sealed.tsv` | `signature_choice_sealed` | 1, 6 GB, 0.5 h |  |
| signature_answers_sealed | IDTrack's answers to the sealed half's terms, to release 102 | `python -m idtrack_reproducibility.experiments.uc_lncrna.answers --graph {graph:homo_sapiens} --label {label} --target 102 --questions {root}/signatures/questions_sealed.tsv --out {root}/signatures/{label}/idtrack_sealed.tsv` | `signatures/{label}/idtrack_sealed.tsv`, `signatures/{label}/idtrack_sealed.tsv.json` | `signature_routes_sealed` | 1, 3 GB, 0.5 h | IDTrack |
| signature_scores_sealed | the sealed half's signatures computed again by every route | `python -m idtrack_reproducibility.experiments.uc_lncrna.signatures compute --label {label} --half sealed` | `signatures/{label}/scores_sealed.tsv` | `signature_answers_sealed`, `cohorts` | 1, 2 GB, 0.5 h | IDTrack |
| readings_export | the texts the readers read: the seeded sample's methods, the papers of both halves' signatures | `python -m idtrack_reproducibility.experiments.uc_lncrna.readings export` | `readings/methods/*.txt`, `readings/signatures/*.txt` | `signature_choice`, `signature_choice_sealed` | 1, 1 GB, 0.5 h |  |
| readings_agree | the two readings of the methods compared | `python -m idtrack_reproducibility.experiments.uc_lncrna.readings agree` | `tables/methods_agreement.tsv` | `truth` | 1, 1 GB, 0.5 h |  |
| instrument | the instrument's check: the primer pairs of named genes that measure their label | `python -m idtrack_reproducibility.experiments.uc_lncrna.report --instrument` | `tables/instrument.tsv` | `truth` | 1, 1 GB, 0.5 h |  |
| report | the headline tables of the experiment | `python -m idtrack_reproducibility.experiments.uc_lncrna.report --label {label}` | `scores/{label}/headline.tsv`, `scores/{label}/cases.tsv`, `scores/{label}/dated.tsv`, `scores/{label}/dated_crossed.tsv`, `signatures/{label}/headline.tsv`, `scores/{label}/headline_sealed.tsv`, `scores/{label}/dated_sealed.tsv`, `scores/{label}/dated_crossed_sealed.tsv`, `scores/{label}/wrong_kinds.tsv`, `scores/{label}/wrong_kinds_sealed.tsv`, `signatures/{label}/headline_sealed.tsv`, `signatures/{label}/summary.tsv`, `signatures/{label}/summary_sealed.tsv`, `scores/{label}/reused.tsv` | `score`, `signature_scores`, `signature_scores_sealed`, `readings_agree` | 1, 1 GB, 0.5 h | IDTrack |
<!-- end of steps -->

Two tables of the package are inputs read by hand from stored texts, made by no step: `methods_reading.tsv` (the second reading of the seeded sample's methods) and `published.tsv` (each chosen signature's published hazard ratio). Europe PMC's search pages are a search's answer of its day: they come from the deposited store (`IDTRACK_REPRO_RAW_MIRROR`). `fulltext --half open` and `fulltext --half sealed` read each half's texts apart. The headline tables (`PUBLISH` in `steps.py`) are those to compare with a new run.
