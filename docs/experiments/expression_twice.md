# Truth by expression: the same samples counted at two releases

When the makers of an expression compendium quantify the same RNA samples twice, against two annotation releases years apart, the data say which gene of the old table is which gene of the new one: a gene's expression across thousands of samples is a fingerprint, and the row of the new table that carries the same fingerprint is the same gene, whatever its identifier or symbol. No identifier table writes this truth. The experiment (`idtrack_reproducibility.experiments.expression_twice`) builds it for GTEx, which published its per-sample tables against GENCODE 26 (Ensembl 88; release v8) and GENCODE 39 (Ensembl 105; release v10), and scores the routes by which people join the two tables against it.

## State

Built; its numbers are of a run whole on GTEx v8 against v10 with IDTrack 0.2.0 and the graph of human to release 116 ([the numbers of the run](#the-numbers-of-the-run)). Every route's answers, IDTrack's included, are scored on the open half of the genes, the sealed half and both. The second resource named in the design (recount3's GTEx tables at GENCODE 26 and 29) is not fetched.

## Data

| release | Ensembl | gene models | per-sample TPM | samples | genes |
| --- | --- | --- | --- | --- | --- |
| v8 | 88 (GENCODE 26) | `gencode.v26.GRCh38.genes.gtf` (the makers' collapsed models) | `GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz` | 17,382 | 56,200 |
| v10 | 105 (GENCODE 39) | `gencode.v39.GRCh38.genes.gtf` | `GTEx_Analysis_v10_RNASeQCv2.4.2_gene_tpm.gct.gz` | 19,616 | 59,033 |

All files come from GTEx's public bucket (`https://storage.googleapis.com/adult-gtex/`: `bulk-gex/<release>/rna-seq/`, `annotations/<release>/metadata-files/`, `references/<release>/reference-tables/`), with the per-tissue median tables, the sample attributes and the list of samples whose tissue v10 corrected (`sources.py` names every address). The hard null's paralogs come from Ensembl Compara's homologies of human genes at release 105 (`https://ftp.ensembl.org/pub/release-105/tsv/ensembl-compara/homologies/homo_sapiens/`, protein-coding and non-coding gene trees). The two releases also differ in their quantifier (RNA-SeQC 1.1.9 and 2.4.2), which touches every gene alike: the counts of the two tables are never compared as if only the annotation had changed; only the agreement of a gene's profile across samples is used.

## The store

Every file lies in the data root's area `<experiments>/expression_twice/raw/` as fetched, under its host and path (a listing under its query), with one row per fetch in `raw/INDEX.tsv` (path, address, time, status, bytes, sha256, the server's size, Last-Modified and ETag, error). A file is fetched once; a large file comes in byte ranges and resumes from a copy of the part of it written last whose validator (the answer's ETag, else its Last-Modified, recorded in `raw/headers.jsonl`) is that of the file the server holds now, a regular file of the store with no other name (`<file>.part` or `<file>.<12 hex digits>.part`, never a symbolic link), every range naming that validator (`If-Range`; `idtrack_reproducibility.continued`); every file is written under a temporary name of its own and then linked to its name, never into a file or a link that is there (`idtrack_reproducibility.rawfile`), and takes its name only when its size is the size the server announced (or its answer carries a `Content-Encoding`, whose announced size is of the coded body); a refused answer is kept whole under `<file>.failed_<status>-<time>`, a body of another size under `<file>.size_differs-<time>`, each with its row, and the next fetch asks again; a file found under its name without a complete row (a run stopped between the link and the row) is whole: it is recorded from its bytes, complete, and not asked again, and an index row cut short by a stopped run stays as a line of its own, which the reader leaves out; nothing in the store is removed or overwritten (`store.py`). `fetch --verify` checks every stored file of the bucket against the MD5 that the bucket's stored listing gives.

## Steps

| step | reads | writes (in `<experiments>/expression_twice/`) | depends on IDTrack |
| --- | --- | --- | --- |
| `fetch` | the addresses of `sources.py` | `raw/` | no |
| `prepare` | the store | `prepared/`: the shared samples, each release's genes (id, version, symbol, biotype, span, a digest of the collapsed exons, mean TPM, evaluable), log2(TPM + 1) of the shared samples | no |
| `fingerprints` | `prepared/`, the homologies | `fingerprints/`: each gene's ranks, the positive control, the hard and random nulls, the threshold, every evaluable gene's best rows of the later table | no |
| `routes --tables`, `routes --record` | `prepared/`; the truth store's history and gene tables | `routes/<route>.tsv` | no |
| `routes --idtrack` | `prepared/`, a graph | `routes/idtrack-<label>/<route>.tsv` | yes |
| `score [--idtrack <version>]` | all of the above | `score/` | its IDTrack part |

Each step is `python -m idtrack_reproducibility.experiments.expression_twice.<step>`; IDTrack's answers are made by `idtrack_answers.py` in IDTrack's own environment (of this package it imports only `idtrack_import.py`, which needs the standard library alone); a checkout given there must be at the commit of the installed IDTrack, whose version is the label, or the step stops. When IDTrack changes, only `routes --idtrack` and `score --idtrack` are made again. The updater runs in R with HGNChelper (`hgnchelper.R`, the environment of family G's R tools, `environments/g_r.yml`).

## The design fixed in advance

`thresholds.toml` fixes the design. It was first written before any expression value was read; the kinds of the hard null, the deciles and the fold were added before any similarity of two genes was computed (sha256 `4c77bec83fa0a14bde008a3db98ee09cd16bbbf4d6b2baf2843b69bde2fc5b72`). The fold's salt lies in the shared fold alone (`experiments/fold.py`); the file as it is, that one without the salt, has sha256 `92b510443232a7b3f77eee563a121ee22e6ff533bc7dc60dfff3971a648a778b`.

- **Samples**: those under the same sample id in both per-sample tables; a sample's tissue is v10's (it corrects tissue swaps of v8). A tissue counts with at least 20 shared samples.
- **Evaluable gene**: TPM above 1 in at least a fifth of the shared samples of one counted tissue (each table's own).
- **Similarity**: Spearman correlation across the shared samples of log2(TPM + 1) (`s_all`), and the same after each gene's tissue means are removed (`s_within`). A pair of rows is *accepted*, the two rows carrying one fingerprint, when `s_within` reaches the threshold. Removing the tissue means is what separates genes that share a tissue pattern: what is left is each sample's own deviation, which the two quantifications of the same reads share for the same gene.
- **The hard null** sets the threshold: for every evaluable gene of v8 whose id is also in v10, the evaluable genes of v10 with another id that are its paralogs (Compara 105), its antisense genes (overlapping on the other strand), its tandem neighbours (the nearest non-overlapping gene on its strand on each side), genes overlapping it on its strand, and its ten nearest genes. The threshold is the 99th percentile of `s_within` over all of them (1 % false acceptance); the false acceptance is reported per kind and per decile, with a random-pair null beside it (200,000 pairs of an evaluable gene of each table drawn with replacement, seed 20261130, the pairs of one unversioned id then left out: 199,997 in the run, `fingerprints/instrument.json`; `thresholds.toml`, `[null]`).
- **The positive control**: evaluable genes of v8 whose id and version are in v10 with the same collapsed exons. Its share below the threshold is the instrument's false-negative rate, by expression decile and biotype.
- **Strata** of the evaluable genes of v8: `absent` (its id is not in v10), `renamed` (its id is in v10 under another symbol), `new_version` (same id and symbol, another version), `unchanged`.
- **Partners** of a gene: every row of v10 whose `s_within` with it reaches the threshold; the truth of a gene is one, several or no partner.
- **The fold**: a gene of v8 (its unversioned id) is sealed when the first eight hexadecimal digits of SHA-256 of `idtrack-fold-2026-11-30:<id>` are odd (`fold.fold`, the fold every experiment shares). Every summary of the routes (`rates.tsv`, `paired.tsv`) is written for the open half, the sealed half and both (`fold` = `open`, `sealed`, `both`; `fold.halves`, [the fold](../fold.md)): the sealed half leaves out the genes on the fold's list of what was seen (`experiments/seen.tsv`, experiment `expression_twice`), and each row counts its judged genes (`judged_units`) and the genes it left out (`left_out_seen`). The instrument's controls, which use no answer of IDTrack, read both halves. The rows of IDTrack's routes and of the one composed route, `recipe` (by gene id, else by HGNChelper's symbol: two sources; [the fold](../fold.md), point 3; `score.ROUTE_SOURCES`), and every paired row against the recipe, on the sealed half and on both lie in sealed twins written by the same step, `score/idtrack-<label>/answers_sealed.tsv`, `rates_sealed.tsv` and `paired_sealed.tsv`, unpublished until the fold is opened (`publish --sealed`; [reproduce.md, "The sealed half"](../reproduce.md#the-sealed-half)); the published tables hold their open half and every other route on every half. A named case holds IDTrack's answers beside the other routes', so the published cases are those of the open half, and a case of the sealed half lies whole in the twin `cases_sealed.tsv`. Ensembl's mapping score (`mapping_score.tsv`) reads no answer of IDTrack and holds both halves.
- **Deciles**: of the mean TPM over the shared samples of v8's evaluable genes.

## Routes

| route | how a v8 row is joined to v10 |
| --- | --- |
| `vid` | the gene id as both tables write it, with its version |
| `id` | the gene id without its version |
| `sym` | the symbol (`Description`) |
| `upd` | both tables' symbols after HGNChelper's `checkGeneSymbols` (its bundled map), joined |
| `recipe` | the two-line recipe: by gene id; where the id is absent from v10, by symbol after the updater |
| `walk` | the release-aware baseline: the table read at its own release (88), joined by gene id, and Ensembl's gene record walked to 105 (`harness.make_queries.Truth.walk_fwd`, strict, with ids that live on and ids that come back) |
| `walk_tiers` | `walk`, and where it reaches no gene at 105, the gene's transcripts and translations at 88 walked through Ensembl's transcript and translation record to 105, and the genes that hold them there |
| `idtrack_strict` | IDTrack, the id as written asked from 88 to 105 with recorded links only (inferred links off, `inference=False` (`allow_bridges=False` before IDTrack 0.2.0)) |
| `idtrack` | the same with inferred links |
| `nothing` | no answer (the baseline that cannot be gamed by silence) |

GENCODE writes the copy on Y of a pseudo-autosomal gene as a row of its own (`_PAR_Y`); a route's answer for such a row names the row on Y. These rows are a region of their own in every table.

## Scoring

One rule scores one answer of any route (no row, one or several) against a truth of one, several or no partner: *right* (every row named is a partner), *partly* (some are), *wrong* (none is: the gene is put in another gene's row), *lost* (no row named); where the gene has no partner the answer is *undecided* (answered or silent) and counted apart. *Harm* is a wrong answer for a gene that the gene-id join had right or did not answer. Each share of a class and harm carries a 95 % interval (`rates.tsv`, columns `_lo` and `_hi`): the fold's unit is the unversioned gene id, so a gene with a row on each sex chromosome (`_PAR_Y`) is one unit of two rows, and where a cell holds such a unit the interval is the bootstrap over the units ([the fold](../fold.md#which-half-each-stated-number-reads), point 1; `unit_bootstrap.share_intervals`, 1,000 draws, seed 20261130, every row of a unit drawn with it); where every unit of the cell holds one row it is Wilson's. The instrument's shares count pairs of its own sets, no route's accuracy over the fold's units, and carry Wilson intervals. Routes are compared pairwise on the same genes of each half, with a bootstrap over genes (2,000 draws, `score --boot`; one generator seeded 20261130 per run, the open half drawn first; each gene its own cluster: the units are genes of one table, and a lineage of ids joins two of them only where a split or a merge is recorded). Every route's answer for every evaluable gene is stored (`score/answers.tsv`), so that any comparison can be made again from it.

`score/` holds the truth (`truth.tsv`), the instrument's check (`instrument.tsv`), the answers, the rates (`rates.tsv`, per route, fold, stratum and decile), the paired differences (`paired.tsv`), Ensembl's mapping score of each recorded event against the similarity of its two genes (`mapping_score.tsv`, written by a step of its own, `mapping_score`, that reads no answer of IDTrack) and the named cases (`cases.tsv`: the most expressed genes that the id join loses and that have exactly one partner; the most expressed genes that the symbol join puts in a row of another fingerprint; each with every route's answer; a case of a half held out lies in `cases_sealed.tsv`).

## What this truth can and cannot decide

It decides only genes expressed in the shared samples (a fifth of a tissue's samples above 1 TPM), and only between rows that both tables quantify. It cannot separate two genes whose reads are the same reads (a gene and a read-through or overlapping model built from its exons): their profiles agree as a gene agrees with itself, and such genes have several partners. A gene whose model changed so much that the two quantifications count different reads may fall below the threshold and have no partner: the truth then says nothing, and the gene is undecided, not wrong. A gene absent from the later table's annotation has no row to be found; the truth calls it "none", which a route that answers with another row turns into a wrong answer.

## The numbers of the run

The run: whole on GTEx v8 against v10 with IDTrack 0.2.0, the graph of human to release 116, on 10 December 2026; its tables are `results/experiments/expression_twice/score/` (the instrument, `instrument.tsv`; the truth's counts, `idtrack-0.2.0/score.json`) and, for the held-out half, `results/experiments/sealed/expression_twice/score/idtrack-0.2.0/`. The samples, the genes, the instrument and the truth read no answer of IDTrack.

- **Samples and genes**: 16,498 samples are in both tables (94.9 % of v8's 17,382), 16,448 of them in the 49 tissues with at least 20; 35,394 of v8's 56,200 genes are evaluable (642 absent from v10, 10,913 renamed, 18,622 with a new version, 5,217 unchanged; `score.json`: `rows_old`, `evaluable_old`, `strata.<stratum>.evaluable`).
- **The instrument**: the threshold is `s_within` 0.702 (`score.json`: `threshold`). The positive control (12,313 genes) falls below it for 87 (0.71 %, Wilson 0.57 to 0.87 %; median `s_within` 0.9986; `instrument.tsv`: `control`, `all`). The hard null (614,640 pairs) is accepted at 1.00 % by construction: paralogs 1.67 %, antisense genes 1.74 %, tandem neighbours 0.93 %, same-strand overlaps 2.86 %, other neighbours 0.63 %; random pairs 0.05 % (`instrument.tsv`: set `hard_all` and each kind, by `all`). False acceptance rises with expression (all kinds 0.01 % in the lowest decile, 2.5 % in the highest; paralogs 4.3 % there) while the control's false negatives do not (0 to 1.4 % in every decile; `instrument.tsv`, by `decile`).
- **A fault of the fixed design**: one threshold over all expression levels lets genes of the upper deciles share residual structure with many other genes at 0.70 to 0.84, so that 8,017 evaluable genes have "several" partners (`score.json`: `strata.<stratum>.several`, summed) although their own row is far the best (median 0.999 against 0.77 for the second). The routes' classes barely move under a rule that also asks a partner to lie within 0.05 of the gene's best row (it leaves 60 genes with several partners; read from the partners, `fingerprints/partners.tsv`, which no published table summarizes). The run of record fixes no such rule and no threshold per decile: its 8,017 genes with several partners are scored as they are.
- **Cost** (measured on the pilot, with IDTrack 0.1.3 and the graph to release 115, except where named): fetching 4.4 GB, minutes; `prepare` 12 minutes on 2 cores at 3.2 GB; `fingerprints` 24 minutes on 8 cores at 11.1 GB; the routes 5 minutes at 3.7 GB (with IDTrack 0.2.0 on the graph to release 116: its two routes 131.5 s for 56,200 ids, 59.9 s with recorded links only and 71.6 s with inferred links, the graph's loading 10.9 s, `routes/idtrack_queries/idtrack-<label>/meta.json`; the step 150 s in all); `score` 14 minutes at 6.4 GB: about 4 core hours. Rebuildable intermediates: 7.2 GB (`prepared/`) and 15 GB (`fingerprints/`).

## Running it

    python -m idtrack_reproducibility.experiments.expression_twice.fetch            # about 4.4 GB
    python -m idtrack_reproducibility.experiments.expression_twice.fetch --verify
    python -m idtrack_reproducibility.experiments.expression_twice.prepare          # 12 minutes, 3.2 GB
    python -m idtrack_reproducibility.experiments.expression_twice.fingerprints     # as a job: 8 cores
    python -m idtrack_reproducibility.experiments.expression_twice.routes --tables --rscript <Rscript with HGNChelper>
    python -m idtrack_reproducibility.experiments.expression_twice.routes --record --idtrack \
        --graph <graph of human at the target release> --idtrack-python <Python of IDTrack> --idtrack-path <IDTrack checkout> --label <IDTrack's version>
    python -m idtrack_reproducibility.experiments.expression_twice.score --idtrack <IDTrack's version>

The label is the installed IDTrack's version (the steps pass it as `{label}`): it names the folders of IDTrack's answers and scores (`routes/idtrack-<label>/`, `score/idtrack-<label>/`), which lie beside those of other versions.

## Reproduce

`idtrack-repro experiments submit expression_twice` makes every step below ([Reproducing the paper](../reproduce.md)); its steps:

<!-- steps: expression_twice (generated by `idtrack-repro experiments plan --markdown`; do not edit) -->
| step | what | command | writes | after | cores, memory, time limit | needs |
|---|---|---|---|---|---|---|
| fetch | GTEx v8's and v10's per-sample tables, models and annotations; Compara's homologies | `python -m idtrack_reproducibility.experiments.expression_twice.fetch` | `raw/INDEX.tsv` |  | 1, 1.5 GB, 1 h | network |
| verify | every stored file of the bucket against the MD5 of the bucket's stored listing | `python -m idtrack_reproducibility.experiments.expression_twice.fetch --verify` |  | `fetch` | 1, 1.5 GB, 0.5 h |  |
| prepare | the shared samples, each release's genes, log2(TPM + 1) of the shared samples | `python -m idtrack_reproducibility.experiments.expression_twice.prepare` | `prepared/genes_v8.tsv`, `prepared/genes_v10.tsv`, `prepared/log_v8.npy`, `prepared/log_v10.npy`, `prepared/samples.tsv`, `prepared/prepare.json` | `verify` | 2, 5 GB, 0.5 h |  |
| fingerprints | each gene's ranks, the control, the nulls, the threshold, the partners | `python -m idtrack_reproducibility.experiments.expression_twice.fingerprints` | `fingerprints/instrument.json`, `fingerprints/control.tsv`, `fingerprints/null_hard.tsv`, `fingerprints/null_random.tsv`, `fingerprints/partners.tsv`, `fingerprints/partner_counts.tsv`, `fingerprints/rows_v8.tsv`, `fingerprints/rows_v10.tsv` | `prepare` | 8, 18 GB, 8 h |  |
| routes_tables | the routes by the tables: id with and without version, symbol, updater, recipe | `python -m idtrack_reproducibility.experiments.expression_twice.routes --tables --rscript {rscript}` | `routes/vid.tsv`, `routes/id.tsv`, `routes/sym.tsv`, `routes/upd.tsv`, `routes/recipe.tsv`, `routes/tables.json` | `prepare` | 1, 6.5 GB, 0.5 h |  |
| routes_record | the release-aware walk of Ensembl's record, in one and in three tiers | `python -m idtrack_reproducibility.experiments.expression_twice.routes --record` | `routes/walk.tsv`, `routes/walk_tiers.tsv` | `prepare` | 1, 6.5 GB, 0.5 h |  |
| routes_idtrack | IDTrack's answers from 88 to 105, recorded links only and inferred | `python -m idtrack_reproducibility.experiments.expression_twice.routes --idtrack --graph {graph:homo_sapiens} --idtrack-python {idtrack_python} --idtrack-path {idtrack_path} --label {label}` | `routes/idtrack-{label}/idtrack.tsv`, `routes/idtrack-{label}/idtrack_strict.tsv` | `prepare` | 1, 5 GB, 0.5 h | IDTrack |
| mapping_score | Ensembl's mapping score of each recorded gene event against the similarity | `python -m idtrack_reproducibility.experiments.expression_twice.score --mapping` | `score/mapping_score.tsv` | `fingerprints` | 1, 8 GB, 0.5 h |  |
| score | the truth, the instrument, every route's answers, rates, paired differences, cases | `python -m idtrack_reproducibility.experiments.expression_twice.score --idtrack {label}` | `score/truth.tsv`, `score/instrument.tsv`, `score/idtrack-{label}/answers.tsv`, `score/idtrack-{label}/rates.tsv`, `score/idtrack-{label}/paired.tsv`, `score/idtrack-{label}/cases.tsv`, `score/idtrack-{label}/score.json`, `score/idtrack-{label}/answers_sealed.tsv`, `score/idtrack-{label}/rates_sealed.tsv`, `score/idtrack-{label}/paired_sealed.tsv`, `score/idtrack-{label}/cases_sealed.tsv` | `fingerprints`, `routes_tables`, `routes_record`, `routes_idtrack` | 1, 10 GB, 1 h | IDTrack |
<!-- end of steps -->

`routes_idtrack` and `score` are made again when IDTrack's version changes. The numbers of [the run](#the-numbers-of-the-run) with IDTrack 0.2.0, to compare with a new run: 16,498 shared samples, 35,394 evaluable genes of v8, the threshold `s_within` 0.702 (`fingerprints/instrument.json`: `shared_samples`, `evaluable.old`, `threshold_s_within`); 87 of the 12,313 genes of the positive control below it (`score/instrument.tsv`).
