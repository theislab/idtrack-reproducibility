# idtrack-reproducibility

[![tests](https://github.com/theislab/idtrack-reproducibility/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/theislab/idtrack-reproducibility/actions/workflows/tests.yml) [![version](https://img.shields.io/github/v/tag/theislab/idtrack-reproducibility?label=version&sort=semver)](https://github.com/theislab/idtrack-reproducibility/tags) [![IDTrack on PyPI](https://img.shields.io/pypi/v/idtrack.svg?label=idtrack)](https://pypi.org/project/idtrack/) [![IDTrack's documentation](https://img.shields.io/readthedocs/idtrack/stable.svg?label=idtrack%20docs)](https://idtrack.readthedocs.io/en/stable/)

Reproducibility material for [IDTrack](https://github.com/theislab/idtrack): the benchmarks that measure its accuracy, robustness and speed against independent truth, and the results a manuscript cites. Every expected answer is read from Ensembl's own files, never from IDTrack; the authorities' own files (HGNC, MGI, VGNC, NCBI, UniProt, ...) are kept beside that truth to measure where they differ from Ensembl, never to judge an answer. The code that makes the manuscript's numbers, tables and figures from these results lives here too ([docs/paper.md](docs/paper.md)).

## What is here

| benchmark | what it measures | methods | code |
| --- | --- | --- | --- |
| the accuracy harness | the judge: about 2.6 million fixed queries over five organisms (ids, names, external identifiers, history kinds, the travel matrix between every pair of releases) | [docs/harness.md](docs/harness.md) | `idtrack_reproducibility.harness` |
| F0, the common machinery | query lines, the adapter for each IDTrack api, the sharded runner, the scorer, reports with clustered intervals, comparison of trees, causes, limitations | [docs/families/f0.md](docs/families/f0.md) | `idtrack_reproducibility.families` |
| A*, the hardest lineages | history travel for the ids whose lineages are hardest, every origin to every target | [docs/families/astar.md](docs/families/astar.md) | `families.astar` |
| A, history travel | history travel exhaustive over every id and release, and the graph's fidelity to Ensembl's tables (A0) | [docs/families/a.md](docs/families/a.md) | `families.a` |
| B, names over time | display names, symbols of the authorities, aliases and their forms at every release (exhaustive on `main` in the five organisms; on `d4c2dda` in rhesus and cynomolgus) | [docs/families/b.md](docs/families/b.md) | `families.b` |
| C, external identifiers | NCBI gene, RefSeq, UniProt and other databases' identifiers to genes and back, against Ensembl's cross-references of every release, the tables IDTrack reads; each database's own file is kept beside the truth, never as its judge (exhaustive on `main` in the five organisms; on `d4c2dda` in pig, rhesus and cynomolgus) | [docs/families/c.md](docs/families/c.md) | `families.c` |
| D, real-world inputs | an atlas project's feature lists, source inference, marker lists, mixed lists, judged by locus | [docs/families/d.md](docs/families/d.md) | `families.d` |
| E, robustness | missing values, malformed strings, types, other organisms' ids, arguments, budgets, determinism and concurrency, metamorphic relations, the web layer | [docs/families/e.md](docs/families/e.md) | `families.e` |
| F, harmonization | count matrices brought to one release by the harmonizer: synthetic datasets with a known truth (F1): each feature's gene, count conservation, the matrices and metadata (`obs`, `obsm`, `uns`, layers), the order of datasets and features, the result cache | [docs/families/f.md](docs/families/f.md) | `families.f` |
| G, other tools | the tools people use for the same questions (Ensembl REST, BioMart, g:Profiler, MyGene.info, HGNC, UniProt, BridgeDb, pyensembl, Bioconductor's annotation packages, ...) asked the same lines, judged by the same truth and scorer from their stored responses, every disagreement with IDTrack sampled and read; its published numbers (`results/g/main/all/`) rest on the scored folders `results.toml` registers per subject and reading of the input, made by `families.g.score` from the store of fetched responses (`families/g/raw/`, never fetched again; its manifest checked), on G's published sets and the families' truth, and the reading's numbers on its seeded sample | [docs/families/g.md](docs/families/g.md) | `families.g` |
| H, performance | build, load, memory, per-call latency, batch scaling, harmonization | [docs/families/h.md](docs/families/h.md) | `families.h` |
| the regression corpus | whether an answer changed between two IDTrack trees (no truth) | [docs/corpus.md](docs/corpus.md) | `idtrack_reproducibility.corpus` |
| the weakness hunts | findings of the hunts (inputs, history, regions; the attack on IDTrack's next version in two rounds; the readings of the benchmarks' wrong answers on `main`), with runnable reproducers | [docs/hunts.md](docs/hunts.md) | `idtrack_reproducibility.hunts` |
| a tree's graphs | building a tree's graphs from stored tables, judging them (the tree's own verify, the history against Ensembl's, the differences from another tree's), a stored copy for load measurements | [docs/graphs.md](docs/graphs.md) | `idtrack_reproducibility.graphs` |
| the survey of public deposits (an experiment) | the annotation release of the gene lists of public single-cell deposits (GEO), read from their identifiers by IDTrack's source inference without fetching a matrix: the frame of series and how each list can be reached, the store of every file fetched, the reader, the dating, the release a deposit states; built and piloted, the full survey not run | [docs/experiments/survey.md](docs/experiments/survey.md) | `idtrack_reproducibility.experiments.survey` |
| what a pinned vocabulary removes (an experiment) | the identifiers that the largest single-cell portal removed from its hosted datasets at two changes of its pinned annotation release, read from its own code: what Ensembl's record says of each in three tiers (gene events; transcript and translation events; none), the gene at its place, the committees' record, what it held in the portal's data releases, and what each policy (remove, the portal's rule, the record walked, IDTrack) does; human and mouse | [docs/experiments/portal.md](docs/experiments/portal.md) | `idtrack_reproducibility.experiments.portal` |
| truth by the committees' records (an experiment) | what a symbol named at a date and what became of a gene, by the nomenclature committees' and NCBI Gene's own dated records (HGNC's archived sets, the dated copies of NCBI's gene table, MGI's reports): three truth tables, the symbols that named more than one gene, the retired Ensembl gene ids whose committee gene lives on, and by them Ensembl's record in three tiers, the routes in use and IDTrack; human and mouse | [docs/experiments/authority_record.md](docs/experiments/authority_record.md) | `idtrack_reproducibility.experiments.authority_record` |
| truth by expression (an experiment) | which gene of an older expression table is which gene of a newer one, read from the data: the same samples of a public expression compendium quantified at two annotation releases, a gene's expression across samples as its fingerprint, thresholds from a null of paralogs, tandem neighbours and antisense genes; by it exact matching, the routes in use, Ensembl's record and IDTrack | [docs/experiments/expression_twice.md](docs/experiments/expression_twice.md) | `idtrack_reproducibility.experiments.expression_twice` |
| the comparison's fair baselines (an experiment) | family G's question sets with the baselines made as strong as their documentation allows: Ensembl's service followed to the end of every chain, the ID History Converter's two answer rules, a plain walk of the record, the two-line recipe, the closest prior tools, each tool's documented uses; the record in three tiers; what IDTrack adds beyond the followed service | [docs/experiments/tools.md](docs/experiments/tools.md) | `idtrack_reproducibility.experiments.tools` |
| a release step rebuilt from two gene sets (an experiment) | how well the events between two consecutive releases can be rebuilt from their gene models alone (identical coordinates, a shared transcript, exon containment), scored against Ensembl's record of every past step in three tiers (gene events; transcript and translation events; none), judged by sequence across a change of assembly; what the record's second tier adds; human, mouse and pig | [docs/experiments/rebuild.md](docs/experiments/rebuild.md) | `idtrack_reproducibility.experiments.rebuild` |
| matching across kinds of identifier (an experiment) | whether the matches IDTrack's graph makes beyond one release's table are right, by truths IDTrack did not write: the databases' own records of replaced and withdrawn identifiers, the protein's sequence, the gene's place, and protein against RNA in the same samples; negative controls where one release's table is complete; how often public tables hold such identifiers; human and mouse | [docs/experiments/connected.md](docs/experiments/connected.md) | `idtrack_reproducibility.experiments.connected` |
| published gene lists read at their date (an experiment) | marker databases, clinical signatures, gene-set collections over their versions, submitted symbols of a variant archive and reported genes of an association catalogue: the entries that no longer name their gene or now name another, by the lists' own second identifiers, the committees' records and position; the symbol updaters in use examined (how many right symbols each turns into another gene); a casebook of documented incidents; human | [docs/experiments/knowledge.md](docs/experiments/knowledge.md) | `idtrack_reproducibility.experiments.knowledge` |
| what data are joined to, on the release axis (an experiment) | the gene lists of frozen resources, reference atlases and classifiers, marker and gene-set collections, the largest portal's pins and data releases, and the vocabularies of single-cell foundation models: each placed by its maker's statement and by dating the list itself against every release's gene table; vocabularies that fit no single release, genes with two tokens by cause, a card per vocabulary; what a dataset of another release feeds each model by the model's own matching and through identifier history | [docs/experiments/vocabularies.md](docs/experiments/vocabularies.md) | `idtrack_reproducibility.experiments.vocabularies` |
| truth by recounting (an experiment) | the same public sequencing reads counted against the gene annotations of several releases: one alignment per assembly, each read assigned under every release's GTF by one rule, molecules joined between two releases into a truth table of where each older gene's signal goes; by it exact matching, the routes in use, gene-model overlap, Ensembl's record and IDTrack, against the best possible relabelling; the cost of converting beside the cost of recounting | [docs/experiments/recount.md](docs/experiments/recount.md) | `idtrack_reproducibility.experiments.recount` |

Every benchmark keeps one row per query line, view and subject (a tree or another tool): [the record](docs/records.md) (its columns, how to load it, a worked example). How the move into this package was verified (the stored scorings scored again, line by line) is [docs/verification.md](docs/verification.md). A measurement of any tree in a few hours is the [modest set](docs/modest.md).

The design of the whole programme (principles, needs, coverage, the parts of F not built, intervals, known limitations, the comparison with other tools) is [docs/methods.md](docs/methods.md). The rules of IDTrack and of the judge that the benchmarks cite by name are in [docs/rules.md](docs/rules.md).

## Layout

| path | what |
| --- | --- |
| `src/idtrack_reproducibility/` | the package: `config.py` (locations), `jobs.py` (runners), `cli.py` (the commands), `harness/`, `families/` (the common machinery and one package per family), `corpus/`, `hunts/`, `graphs/` (a tree's graphs), `experiments/` (the experiments: one package each), `modest.py` (the modest set), `iterate.py` (an iteration: one plan of jobs per tree), `results.py`, `records.py` (the record's columns, loader and export), `rescore.py` (scoring again), `manifests.py`, `check.py`, `paper/` (the manuscript's numbers, tables and figures) |
| `docs/` | the methods of each benchmark, the rules, the data, the record, an iteration, how to add a benchmark, the paper's numbers and figures |
| `results/` | the current results: tables per benchmark, tree and organism, `index.tsv` (one row per family, stratum, organism and tree) and `provenance.tsv` (what generated each file, from which source) |
| `results.toml` | the registry of the scored runs whose tables are the results |
| `manifests/` | one manifest per area of the data root (path, size, sha256, source, time, how to rebuild) and `areas.toml` |
| `hunts/` | the weakness hunts' findings tables |
| `tests/` | unit tests on small invented cases (no data needed) |
| `environments/` | the environment of the package (`repro.yml`), of the trees the results were made with (`tree_<tree>.yml`), of family G's tools (`g_*.yml`) and of the paper's machinery (`paper.yml`) |
| `idtrack-repro.example.toml` | the configuration, commented |

The data (truth files, query sets, answers, scored runs, graphs) are not in git: they live in a data root whose layout and manifests are described in [docs/data.md](docs/data.md).

## Installing

```
mamba env create -p <prefix> -f environments/repro.yml     # Python 3.13 with numpy, pandas, pyarrow, pytest
<prefix>/bin/python -m pip install --no-deps -e .
```

or `python -m pip install -e ".[test]"` in any Python 3.12 or newer. The command `idtrack-repro` (or `python -m idtrack_reproducibility.cli`) runs every step. The paper's machinery has its own environment, `environments/paper.yml` (matplotlib, fontTools, PyMuPDF and IDTrack's tables; [docs/paper.md](docs/paper.md#environment)), or the `paper` extra.

This repository carries IDTrack's version: IDTrack, its web app ([idtrack-web](https://github.com/theislab/idtrack-web)) and this repository carry one version number, and each release of IDTrack tags all three `v<version>`; version 0.1.3 of this repository is IDTrack's tag `v0.1.3`, which its `idtrack` extra installs.

## Trees

The IDTrack that is measured is a **tree**: a checkout of github.com/theislab/idtrack at a commit, with the Python that runs it. The results here measure eight trees, the eight of the data root of record's configuration ([docs/data.md](docs/data.md)), each with its checkout `trees/<tree>/`:

| tree | commit | what it is | its results |
| --- | --- | --- | --- |
| `d4c2dda` | `d4c2dda` (tag `manuscript-2026-03`) | the reference every later version is compared with (2026-11-13) | every family and the harness, exhaustive |
| `71690ab` | `71690ab` | the same answers with a typed api (on IDTrack's main) | F0, D and E, exhaustive |
| `next` | `4471396` | the development tree with the graph rebuilt, before the rounds of fixes | B's and E's sets of the attack on it |
| `r1` | `ef81eba` | after the first round of fixes | the [modest set](docs/modest.md#the-tree-r1) |
| `r1b` | `cbf8603` | `r1` with the graph format's changes of the first round | the [modest set](docs/modest.md#the-tree-r1b) |
| `r2` | `978f9a0` (the runs); `b5d4fb4`, tag `v0.1.0` (the configuration) | after the second and last round: the released package, whose answers every release from `v0.1.0` to `v0.1.3` gives | the [modest set](docs/modest.md#the-tree-r2), the known limitations |
| `main` | `cabfd9a` | IDTrack's main at the release, whose answers are those of the release 0.1.2 (`7f71b26`: documentation strings only) and of the release 0.1.3 (`ac7fd58`: the modest set's comparison, the tree `v013`); asked on `r2`'s graph files, which its own builder rebuilt with the same content digests (`[graphs.main]`) | every family, exhaustive (the complete run, 2026-11-24); the harness's sets from `r2`'s modest run, which holds them whole |
| `v013` | `70d7988` (the runs and the configuration); `ac7fd58`, tag `v0.1.3` (the release) | the release 0.1.3: the release dates and the name IDTrack in the package's texts; its `idtrack/` differs from `70d7988`'s only in the docstrings and two messages of source inference, so the runs of `70d7988` stand for the release; asked on `r2`'s graph files | the [modest set](docs/modest.md#the-tree-v013): every one of its 4,272,843 answers equal to `r2`'s, no line moved against `r2`; the published results stay those of `main`, whose answers the comparison shows to be the release's |

`next`, `r1`, `r1b` and `978f9a0` are commits of development branches that were squashed when they landed: they are on no branch of IDTrack's GitHub repository, and their checkouts in the data root keep them. `r2`'s runs were made at `978f9a0`, the commit their records and `results.toml` name; its package (`idtrack/`) is the same tree as that of `b5d4fb4`, the commit on IDTrack's main tagged `v0.1.0`, which differs from it only in the documentation's list of limitations and one unit test, so the configuration and the checkout name `b5d4fb4`. The released package is `r2`: version 0.1.0, 0.1.1 (`9340216`) and 0.1.2 (`7f71b26`, tag `v0.1.2`); 0.1.3 (`ac7fd58`, tag `v0.1.3`, the version of this repository) gives `r2`'s answers too, by the comparison of the tree `v013` ([the modest set](docs/modest.md#the-tree-v013)). The package of `v0.1.2` adds to `r2`'s the command line and differs from it otherwise only in documentation strings, comments and the texts of messages; by kind, the 26 files of `git diff --stat b5d4fb4 7f71b26 -- idtrack/`: `idtrack/__main__.py`, the command line (0.1.1; nothing else of the package imports it), 18 files in docstrings and comments, 4 in comments alone, and 3 in the texts of strings besides (`results.py`: the descriptions of `MATCH_PREFIXES` and `READING_REASONS`, which cited internal reference numbers or named the punctuation removed less fully; `build/database_manager.py`: one log line; `build/externals.py`: the documentation an error message points to); no other code differs, nor any code, status or reason the package returns, nor `settings.RULES_VERSION`: `v0.1.2` converts as `r2` does. To measure a tree, clone IDTrack, check out the commit, make the tree's environment, and name the checkout, its Python and its graphs in the configuration (`[trees.<name>]`); the adapter puts the checkout first on the path, so IDTrack need not be installed in it. The environments the stored results were made in are `environments/tree_d4c2dda.yml` (Python 3.11.12: every result of `d4c2dda`) and `environments/tree_71690ab.yml` (Python 3.13.18: `71690ab` and the trees after it); a tree's runs record its Python (`load_<i>_of_<n>.json`). `pip install -e ".[idtrack]"` installs IDTrack's tag `v0.1.3` itself into this package's environment.

## Configuration

One TOML file and environment variables; nothing is a path of a particular machine. The file is `$IDTRACK_REPRO_CONFIG`, else `./idtrack-repro.toml`; [idtrack-repro.example.toml](idtrack-repro.example.toml) shows every setting with its default:

- `[data]`: the data root (`root`, default `./data`) and, if they lie elsewhere, each location (`truth`, `harness`, `families`, `corpus`, `hunts`, `performance`, `graphs`, `cache`, `modest`, `iterations`); variables `IDTRACK_REPRO_DATA_ROOT`, `IDTRACK_REPRO_<LOCATION>`;
- `[trees.<name>]`: `commit`, `source` (the checkout), `python`, `[trees.<name>.graphs]` per organism;
- `[iterations]`: `order` (the trees in the order they were made: a tree's previous iteration is the one before it) and `reference` (default the first), read by `idtrack-repro iterate` ([docs/iterate.md](docs/iterate.md));
- `[jobs]`: `runner` = `local` (every job runs at once, here) or `slurm` (`sbatch`, with `[jobs.slurm]` `partition`, `qos`, `extra`; variables `IDTRACK_REPRO_RUNNER`, `IDTRACK_REPRO_SLURM_PARTITION`, `IDTRACK_REPRO_SLURM_QOS`), `name_prefix` of the jobs' names, `[jobs.memory_gb]` per organism (a job that holds a graph and asks it) and `[jobs.modest_memory_gb]` (a job of the modest set: its largest part's measured peak, [docs/modest.md](docs/modest.md)), and `[jobs.limits]` (`max_jobs`, `max_memory_gb`, `names`: the queue's limits that `iterate` reads before each submission).

`idtrack-repro config` prints the configuration as a process reads it.

## Commands

`idtrack-repro --help` lists them; each takes `--help`. The steps, in order:

| step | command |
| --- | --- |
| fetch the truth | `idtrack-repro fetch-gtf`, `idtrack-repro fetch-tables <what>`, `idtrack-repro fetch-rest`; check the history reading: `idtrack-repro check-truth` |
| make the query sets | the harness: `idtrack-repro make-queries --organism <o> --set <name>`; a family: `idtrack-repro family <family> <generator> --organism <o>` (e.g. `family a gen_a`) |
| build and judge a tree's graphs | `idtrack-repro graph-build --tree <tree> --organisms all --tables <folder> --submit`, then `idtrack-repro graph-judge --tree <tree> --organisms all --against <earlier tree> --submit` ([docs/graphs.md](docs/graphs.md)) |
| run a tree on its graphs | `idtrack-repro run --family <family> --organism <o> --clone <checkout> --graph <graph> --out <run folder> --submit <shards> --score` (the harness: `idtrack-repro harness-score ... --submit <shards>`) |
| score | `idtrack-repro score --family <family> --organism <o> --run <run folder>` (in partitions: `--parts P --part p`, then `--parts P --merge`) |
| score again | `idtrack-repro rescore [--parts ...] --workers N`: every registered scoring under today's judge (the revision sets published since, the judge's code), from its stored answers; resumable ([the record](docs/records.md#scoring-again)) |
| compare two trees | `idtrack-repro compare <scored a> <scored b> --moved <file>`; the harness's moved answers over consecutive scorings, per step: `idtrack-repro attribute --run <a>=<folder> --run <b>=<folder> ... --out <tsv>` ([attribution](docs/harness.md#attribution)) |
| causes of the wrong answers | `idtrack-repro explain ...` on the tree, then `idtrack-repro causes --organism <o> --scored <folder> [--plugin <family module>]` |
| known limitations | `idtrack-repro known-limitations` (every family's rows from its current runs, `results/limitations/`); one family's rows: `idtrack-repro limitations --family <family> --scored <folders> --out <tsv>` |
| results | `idtrack-repro results` (reads `results.toml`; writes `results/`) |
| the record's export | `idtrack-repro records --parts all --out <folder>`: one Parquet file per part, organism and subject, `schema.json`, `index.tsv`; read back with `records.load(export=<folder>)` ([the record](docs/records.md#the-export)) |
| data manifests | `idtrack-repro manifest <area>` or `--all` |
| the modest set | `idtrack-repro modest build` once; `idtrack-repro modest run --tree <tree> --out <folder>` (one job per organism); `idtrack-repro modest compare <reference> <tree>` ([docs/modest.md](docs/modest.md)) |
| an iteration of a tree, in one command | `idtrack-repro iterate <tree> [--dry]`: graph-build, graph-judge against the previous iteration, the modest set (or the families' panels), its comparisons with the previous iteration and the reference, the corpus, one report (`<iterations>/<tree>/iterate_report.md`), as one resumable plan of jobs; called again, it continues; `--complete` records a complete run ([docs/iterate.md](docs/iterate.md)) |
| the paper's figures, numbers and tables | `idtrack-repro paper all <manuscript>` (or `paper figures --to <folder>`, `paper values --to <manuscript>`, `paper check <manuscript>`); the manuscript's `make` runs them, builds the PDFs and checks them ([docs/paper.md](docs/paper.md)) |
| checks | `idtrack-repro check` |

Each benchmark's document says how to reproduce it from an empty data root ("Reproducing from scratch"): [harness](docs/harness.md), [F0](docs/families/f0.md#reproducing-from-scratch), [A*](docs/families/astar.md#reproducing-from-scratch), [A](docs/families/a.md#reproducing-from-scratch), [B](docs/families/b.md#reproducing-from-scratch), [C](docs/families/c.md#reproducing-from-scratch), [D](docs/families/d.md#reproducing-from-scratch), [E](docs/families/e.md#reproducing-from-scratch), [F](docs/families/f.md#reproducing-from-scratch), [H](docs/families/h.md#reproducing-from-scratch), [the corpus](docs/corpus.md), [the hunts](docs/hunts.md#reproducing).

## Results

`results/index.tsv` lists every current result: family, stratum, organism, tree, scope (`exhaustive`; `panel`: a development stage measured by the family's panel, [docs/methods.md](docs/methods.md#measurement-design); `sets`: only the sets the registry entry names were asked on that tree, every line of them; `modest`: the [modest set](docs/modest.md)'s selection of the family, up to 500 sampled lines per stratum, the rate an estimate within about ±4.4 points), IDTrack commit, the graph's content digest, n, the outcomes, the rate (right / (right + wrong + error); `undetermined` and `timeout` apart, never counted) and its 95 % interval (the cluster bootstrap over the units that generated the lines where the table has it, else Wilson), and the file. `results/provenance.tsv` names, for every file, the scored folder of the data root it was generated from with its sha256 and scoring time. Regenerating replaces: only the latest results of each tree are kept; git keeps the past.

The known limitations, measured by the families, are one table: `results/limitations/limitations.tsv`.

What each published number rests on (the tree `main` is IDTrack's main `cabfd9a`, whose answers are those of the releases 0.1.2 and 0.1.3: [Trees](#trees); every family asked on `r2`'s graph files, equal by content digest to the graphs `main`'s builder made):

- **the harness**: its published sets, whole, answered by `r2` in its modest run (the same package, graphs and environment as `main`), scored with every revision set (`results/f0/main/`);
- **A\***: every line of A*'s sets (genes; transcripts and translations apart, `main_tx`), with the revision sets of the rules decided in the rounds, compared with `d4c2dda`'s exhaustive run;
- **A**: every line of A's sets, A0 (`main`'s graphs against Ensembl's tables) and A8 on the snapshot-110 graphs that `main`'s builder made (`main_s110`, not judged against `d4c2dda`'s), each compared with `d4c2dda`;
- **B**: every line of B1 to B9 under both judges (`now`, `decided`) with every revision set; B2's moved names whose old gene ended are reported apart (a limitation, no rate); compared with `d4c2dda` only in rhesus and cynomolgus (and mouse's 25 answered shards, on the lines they hold): pig, mouse and human have no exhaustive reference;
- **C**: every line of the seven parts in the five organisms; compared with `d4c2dda` in pig, rhesus and cynomolgus: mouse and human have no exhaustive reference (their sets c3 to c7 were made for this run);
- **D**: D1 to D4 whole (D1 with the corrected judge `names_broad`), compared with `d4c2dda`; D4's single calls are `r2`'s answers to the harness's sets;
- **E**: E1 to E8 under both judges (`main` builds the decided rules: its `decided` rate is the one to read), E7 determinism, E6 budgets and the harmonizer; E9, the web layer, is `71690ab`'s (not run on `main`: docs/families/e.md);
- **F**: the harmonizer's synthetic datasets (docs/families/f.md).

## Checks

`idtrack-repro check` fails on a machine path or a mention of a private working record in any tracked file, a broken link or section, a family without its methods document, tests or limitations rows, a result not generated by the pipeline or missing from the index, an index row of a missing file, a result whose source has changed since (stale), a result without the rows of [the record](docs/records.md) behind it in the data root, and a data manifest that does not match its files. Without the data root it says which checks it skipped. The CI workflow (`.github/workflows/tests.yml`) runs the tests and the checks on Python 3.12 to 3.14 on every push; run `python -m pytest -q` and `idtrack-repro check` before every push.

## Adding a benchmark

[docs/adding.md](docs/adding.md): the layout, the names, the rules of writing, the steps and the checks a new family must pass.
