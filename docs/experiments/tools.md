# Experiment `tools`: the comparison's fair baselines

The comparison with other tools (family G, [docs/families/g.md](../families/g.md)) asks each tool the same lines and judges it by the same truth. This experiment makes the comparison's baselines as strong as their documentation allows, before any sentence about them is written: Ensembl's own service followed to the end of every chain, Ensembl's ID History Converter, a plain walk of Ensembl's record, the two-line recipe a careful user writes, the closest prior tools, and each tool's documented uses, with IDTrack beside them with recorded links only and with inferred links. It reads family G's question sets and stored responses (never fetched again) and the truth store; what it fetches lies in its own store, laid out as G's.

## What it measures

- **The followed service.** Ensembl REST's `archive/id` names an id's possible replacements at the release that retired it. Asked again for every replacement that is not current, until each answer is current or has no replacement, it gives the current ids a patient user reaches. Rate right, wrong (nothing answered, an incomplete answer, another gene) and undetermined, on exactly the lines REST was asked, beside the service asked once, the converter, the walk, the recipe, the prior tools, IDTrack with recorded links only and with inferred links, and the empty answer; by distance in releases, by whether Ensembl's record has a successor, by region and by the tier of the record.
- **Three readings of one record.** The followed service, the converter's tree and a plain walk read the same table (`stable_id_event` of the core database); how often their answers are the same gene sets (`readings.tsv`, both halves, per organism, subset and block: every line, `all`, and each block, so that the old ids' count reads the lines of the followed table's block `history`).
- **The record's three tiers.** Where the gene-level record gives no successor, the transcripts and translations the gene had at the line's release are walked through the transcript- and translation-level events of the same core: a gene whose transcripts or proteins continue under another gene has a successor that Ensembl states one tier down. What an inferred link of IDTrack answers is set beside both tiers.
- **What IDTrack adds.** Lines whose answer changes between recorded links only and inferred links, with the judge's verdict; requests per id of the followed service; the questions the service cannot be asked.
- **Each tool in its strongest documented use** (`documented_uses.tsv`, written before scoring): per tool and kind of question, whether its documentation claims the kind, the call it documents and the source. Every tool of G is scored by block and kind on all its lines and on the lines it claims (`blocks`).
- **The cost of a repeat** of the stored requests, and a seeded tenth of them, fixed now, to be asked again on a later date.

## The truth

The truth of every line is family G's (the families' truth: Ensembl's record walked, the GTFs, the cross-references), scored by the common scorer. It is Ensembl's record, which the followed service, the converter and the walk read: on old ids it can tell whether a route reads the record faithfully, not whether the record is right. Truths outside the record (sequence, the committees' dated records, the reads counted again) are other experiments'; the per-line answers stored here are scored against them when they exist. Undetermined lines (the truth cannot decide: an answer at the old gene's place where the record has no successor, a patch-only id, a feature of several genes) are a counted class, shown with every rate as undetermined, as not right and as right.

## How an answer is judged

Every subject is judged on the set its documented call returns for the question, by one test: the answer is right when it is exactly the truth's genes (the common scorer's view `all`). For every route but IDTrack's that is the one set the route returns. For IDTrack it is its answer, `result.targets("best")`, the package's default, which the families store as the view `best` of every line (a tie gives every gene of the tie). Beside it, in the same tables, for every route and half:

- IDTrack's listing of every gene a statement names, `result.targets("all")`, by the same test, under a route of its own: `idtrack_g_listing`, `idtrack_<version>_inferred_listing`, `idtrack_<version>_recorded_listing` (in `blocks.tsv` and `blocks_idtrack.tsv`, the columns `idtrack_listing_*` and `listing_*`);
- every answer by the lenient test (the view `best`: a non-empty part of the truth's genes, or nothing where the truth is nothing): the outcome `lenient` of every line, and in every summary `right_lenient`, `undetermined_lenient`, `rate_lenient` and `rate_lenient_und_wrong`.

A wrong answer is classed by what it holds, for every route: nothing (`wrong_nothing`), a part of the truth's genes (`wrong_incomplete`), every gene of the truth and others (`wrong_more`, more genes than the truth), or another gene (`wrong_other`). The rule is declared in the fold's log ([the fold](../fold.md#which-half-each-stated-number-reads)); every answer is judged from the stored answers, none is asked again.

## Design fixed before scoring

- **Lines**: G's id lines of the web tier (tasks a and b; `lines.id_lines`), as the common scorer reads them, asked to G's release (`families/g/likeforlike.TARGET`); every route on exactly the lines Ensembl REST can pose. Every route answers at one release, REST's (the release the service served when G's store was fetched, `common.REST_RELEASE`), which is the shared target (`target.py`): a line asked to G's release whose truth differs between the two (G's rule of equal truth, its like-for-like table at REST's release) is left out for every route and counted (`score.equal_truth`; `tables/left_out.tsv`).
- **The fold**: every unit belongs to an open or a sealed half: sealed when `int(sha256("idtrack-fold-2026-11-30:" + unit)[:8], 16) % 2 == 1`. The unit of an Ensembl gene id is the smallest gene id of its lineage (ids joined by recorded links of the target release's core), as drawn with the fold on Ensembl's record of release 115 (`fold.lineage_units`, [the lineages as drawn](../fold.md#the-lineages-as-drawn)); of any other string, the string. Every table of the routes (`followed*`, `paired`, `adds`, `tiers`, `blocks`, `blocks_idtrack`) is written for the open half, the sealed half and both ([the fold](../fold.md); `fold.halves` per cell; column `half`), each row with its judged units (`judged_units`, the lineages) and the lineages left out of the sealed half as seen (`seen_left_out`). The published table holds the open half of every route and the sealed half and both of the routes that use no answer of IDTrack; its sealed twin beside it (`<table>_sealed.tsv`, unpublished until the fold is opened, [the sealed half](../reproduce.md#the-sealed-half)) holds the sealed half and both of IDTrack's routes (`idtrack_g`, the version asked and their listings) and of every route compared with them. In `blocks.tsv` a row of a held-out half keeps the tools' and the empty answer's columns with IDTrack's columns empty; `blocks_sealed.tsv` holds those rows whole. The lines by tier of the record (`tiers`, no route) and the readings of the record (`readings`) use no answer of IDTrack and read both halves. No route here is composed ([the fold](../fold.md#which-half-each-stated-number-reads), point 3; `routes.ROUTE_SOURCES`): REST, the converter and the walk read Ensembl's record, `recipe` reads Ensembl's annotation alone (the target's GTF by id, else the name the line's release's GTF gives it), `hca_rule` the target's GTF and the record's gene events (Ensembl's annotation with its recorded history, one source), and geneslator its own database. Every bootstrap resamples lineages.
- **The converter's two rules** for picking an answer from its tree: every current id of the id's tree of successors (`converter_all`), and the best-scored branch (`converter_best`: at each session the successors with the highest mapping score, ties kept). Its rows as printed (`converter_rows`, one step) are shown beside them.
- **The blocks** (`classes.py`): a line needs history when its value is read at a release before the one it is asked at, or when the value is not current in its own database (the strata of retired, discontinued, deleted, old or never-had versions, secondary accessions once primary); a line asked at a release before G's release (a question of that release) is counted apart; every other line needs no history. The lines of the routes hold old ids (task a, which need history) and current ids (task b) together, so `followed.tsv`, `followed_by_distance.tsv`, `followed_by_successor.tsv`, `followed_by_region.tsv` and `paired.tsv`, with their sealed twins, carry a column `block`: `all`, every line (the rows over the lines as a whole), and beside it one row per block (`history`, `no_history`, `at_earlier_release`), each summarised by itself (its halves, judged units, lineages left out as seen and bootstrap over the lineages) and sealed by the same rule (`score.by_block`). For the id lines the two rules coincide: G gives task b to a line read at the release it is asked at and task a to every other (`families/g/sets.task_of`), so the old ids are the block `history` and the current ids the block `no_history`. `followed_by_tier.tsv` holds the old ids alone, and `adds.tsv`, `requests.tsv` and `readings.tsv` count every line together; none of them has the column.
- **Tiers**: tier 2 is walked only where tier 1 (the gene-level walk) gives no successor; the strict step and the sessions are the gene-level walk's.

## The routes

| route | what it is |
| --- | --- |
| `rest_one` | `POST archive/id` asked once (G's adapter on G's store): a current id itself, a retired one its `possible_replacement` ids |
| `rest_followed` | the same records followed to the end (`follow`), at REST's release |
| `rest_followed_target` | the followed chains stopped at the first ids of Ensembl's GTF of the target release |
| `converter_rows`, `converter_all`, `converter_best` | the ID History Converter's documented reading: its rows and its tree read by the two rules, computed from the target release's core's events; the web tool was not run |
| `walk` | Ensembl's recorded events walked from the line's release to the target release (strict); also the release-aware baseline (the id read with its own release's gene table, joined by gene id, the record walked to the release asked) |
| `recipe` | the id where Ensembl's GTF of the target release holds it, else its gene name at its release read as a name of the target release |
| `geneslator` | Geneslator's `mapIds(keytype = "ENSEMBL", column = "ENSEMBL", search.archives = TRUE, multiVals = "list")` re-implemented on its published database of the record 2026.11, a table of past releases merged into one; the R package was not run |
| `hca_rule` | a consortium validator's rule for retired ids (one successor per id among events scored above 0, followed to the reference) |
| `idtrack_g`, `idtrack_g_listing` | IDTrack's answers to G's lines, its answer and its listing (the IDTrack the run installs: [Results of the families' runs](../reproduce.md#results-of-the-families-runs)) |
| `idtrack_<version>_inferred`, `idtrack_<version>_recorded` | IDTrack of the version asked, inferred links on and off (`inference=True` and `False`; `allow_bridges` before IDTrack 0.2.0), its answer; with the suffix `_listing`, its listing |
| `nothing` | the empty answer |

## The ID History Converter and the service

The web converter runs Ensembl's `IDmapper.pl` (public-plugins, `tools_hive/conf/SiteDefs.pm`, `IDMAPPER_SCRIPT`), which prints the `stable_id_event` rows of the id asked; `archive/id` answers `possible_replacement` from `ArchiveStableIdAdaptor::fetch_successors_by_archive_id`, the same table's rows leaving the id's last database. The web tool cannot be asked by a program (its page answers a challenge of the site's firewall), so it was not run: its routes are its documented reading of Ensembl's record, computed from that record; `equivalence` runs the service's query on the stored dump of the core of REST's release and compares it with every record the stores hold.

## Running it

```
python -m idtrack_reproducibility.experiments.tools.follow --organisms homo_sapiens,mus_musculus,sus_scrofa
python -m idtrack_reproducibility.experiments.tools.geneslator --organisms homo_sapiens,mus_musculus,sus_scrofa
python -m idtrack_reproducibility.experiments.tools.idtrack_routes --organism <o> --clone <IDTrack checkout> --graph <graph> --label <version>
python -m idtrack_reproducibility.experiments.tools.score --idtrack-version <label> --organisms homo_sapiens,mus_musculus,sus_scrofa
python -m idtrack_reproducibility.experiments.tools.blocks --organisms homo_sapiens,mus_musculus,sus_scrofa
python -m idtrack_reproducibility.experiments.tools.equivalence
python -m idtrack_reproducibility.experiments.tools.repeat
```

`follow` and `geneslator` open connections (`follow` only for ids neither store has asked); `geneslator` fetches Geneslator's databases once into the store with their index. `idtrack_routes` holds a graph (a job of a few GB); `score` and `blocks` read the stores and the truth store only. `score` reads the answers of the version it is given (`--idtrack-version`, the label `idtrack_routes` wrote them under; the step passes the run's label). `score` and `blocks` also read family G's scored folders, which the families' stage of family G makes from the IDTrack the run installs, every tool's folder before IDTrack's: they run after that stage, and each is refused before it starts while IDTrack's scoring there names another commit than the installed IDTrack's or lacks G's mark `g` ([Results of the families' runs](../reproduce.md#results-of-the-families-runs)).

## What is stored

In `<experiments>/tools/` (the variable `IDTRACK_REPRO_EXPERIMENTS`, else `<data root>/experiments`):

- `raw/ensembl_rest/<REST's release>/<organism>/`: the followed chains' responses as G's client stores them (bodies under their sha256, `index.jsonl`, `headers.jsonl`, `passes.jsonl`; endpoint `archive/id@follow`), and the version calls in `raw/ensembl_rest/_versions/`; the folder joins G's store whole. `raw/geneslator/<record version>/`: the databases as fetched with `index.jsonl` (address, time, bytes, sha256, md5); a database found under its name without its row (a run stopped between the two) is recorded from its bytes, marked `recovered`, and not asked again, and a row cut short by a stopped run stays a line of its own, which the reader leaves out.
- `runs/<route>/<organism>/outcomes.parquet`: every line's answer and verdict per route (rebuildable); `runs/idtrack_<version>_<route>/<organism>/answers/`: IDTrack's answers in the runner's schema.
- `tables/`: `followed.tsv`, `followed_by_distance.tsv`, `followed_by_successor.tsv`, `followed_by_region.tsv`, `followed_by_tier.tsv`, `paired.tsv`, `readings.tsv`, `tiers.tsv`, `adds.tsv`, `requests.tsv`, `left_out.tsv`, `checks.json` (the service asked once equals G's published outcome on every line), `equivalence.tsv`, `blocks.tsv`, `blocks_idtrack.tsv`; `score.sets.json` and `blocks.sets.json`, the sha256 of each of family G's sets the two steps read ([G](../families/g.md#the-sets-a-table-was-made-from)); and `repeat_cost.tsv` and `repeat_cost_hosts.tsv` (the seconds measured and the wall hours of a repeat, per tool and per host), which say what a repeat costs and are not published.
- `repeat/sample_v1.tsv` with its manifest (sha256 `5a2f9e788aa3b277ebfd42de6dd8e9522e955db875d5f31e7f92e575f8f7edc2`, 14,331 requests, seed 20261130). The sample is drawn once and fixes what a repeat asks again: a record fixed once (the step declares it in `kept`), kept beside the store when a run starts from the stores (docs/reproduce.md, "A run starts from the fetched state"), since a draw over a record that later fetches have grown would differ.

The files fixed in advance: `documented_uses.tsv` and `classes.py` (their sha256 is recorded with the experiment's first published tables).

## Reproduce

`idtrack-repro experiments submit tools` makes every step below ([Reproducing the paper](../reproduce.md)); its steps:

<!-- steps: tools (generated by `idtrack-repro experiments plan --markdown`; do not edit) -->
| step | what | command | writes | after | cores, memory, time limit | needs |
|---|---|---|---|---|---|---|
| follow | Ensembl REST's archive/id followed to the end of every chain | `python -m idtrack_reproducibility.experiments.tools.follow` | `raw/ensembl_rest/116/homo_sapiens/index.jsonl`, `raw/ensembl_rest/116/mus_musculus/index.jsonl`, `raw/ensembl_rest/116/sus_scrofa/index.jsonl` |  | 1, 2.5 GB, 0.5 h | network |
| geneslator | Geneslator's databases of the record 2026.11 (its list and three organisms) | `python -m idtrack_reproducibility.experiments.tools.geneslator` | `raw/geneslator/2026.11/org.Hsapiens.db.sqlite`, `raw/geneslator/2026.11/org.Mmusculus.db.sqlite`, `raw/geneslator/2026.11/org.Sscrofa.db.sqlite`, `raw/geneslator/2026.11/databases.json` |  | 1, 1.5 GB, 0.5 h | network |
| idtrack_routes | IDTrack's answers to the id lines, recorded links only and inferred | `python -m idtrack_reproducibility.experiments.tools.idtrack_routes --organism {organism} --clone {idtrack_source} --graph {graph} --label {label}` (per organism: homo_sapiens, mus_musculus, sus_scrofa) | `runs/idtrack_{label}_inferred/{organism}/answers/shard_0_of_1.0.parquet`, `runs/idtrack_{label}_inferred/{organism}/answers/load_0_of_1.json`, `runs/idtrack_{label}_recorded/{organism}/answers/shard_0_of_1.0.parquet`, `runs/idtrack_{label}_recorded/{organism}/answers/load_0_of_1.json`, `runs/idtrack_{label}_graph/{organism}/repo` |  | 1, 4 GB, 0.5 h | IDTrack |
| score | every route on the same lines, scored by the common scorer; the experiment's tables | `python -m idtrack_reproducibility.experiments.tools.score --idtrack-version {label}` | `tables/followed.tsv`, `tables/followed_by_distance.tsv`, `tables/followed_by_successor.tsv`, `tables/followed_by_region.tsv`, `tables/followed_by_tier.tsv`, `tables/paired.tsv`, `tables/readings.tsv`, `tables/tiers.tsv`, `tables/adds.tsv`, `tables/requests.tsv`, `tables/left_out.tsv`, `tables/checks.json`, `tables/score.sets.json`, `runs/*/*/outcomes.parquet`, `tables/followed_sealed.tsv`, `tables/followed_by_distance_sealed.tsv`, `tables/followed_by_successor_sealed.tsv`, `tables/followed_by_region_sealed.tsv`, `tables/followed_by_tier_sealed.tsv`, `tables/paired_sealed.tsv`, `tables/tiers_sealed.tsv`, `tables/adds_sealed.tsv` | `follow`, `idtrack_routes`, `geneslator`, `record:lineages` | 1, 9 GB, 0.7 h | IDTrack |
| blocks | every tool of family G by kind of question and block | `python -m idtrack_reproducibility.experiments.tools.blocks` | `tables/blocks.tsv`, `tables/blocks_idtrack.tsv`, `tables/blocks_sealed.tsv`, `tables/blocks_idtrack_sealed.tsv`, `tables/blocks.sets.json` | `follow`, `record:lineages` | 1, 5 GB, 1.1 h | IDTrack |
| equivalence | the service's records against the query its code runs on the stored dump | `python -m idtrack_reproducibility.experiments.tools.equivalence` | `tables/equivalence.tsv` | `follow`, `record:lineages` | 1, 5 GB, 0.5 h |  |
| repeat | the cost of a repeat of the stored requests and the seeded tenth | `python -m idtrack_reproducibility.experiments.tools.repeat` | `tables/repeat_cost.tsv`, `tables/repeat_cost_hosts.tsv`, `repeat/sample_v1.tsv` | `follow` | 1, 2.5 GB, 0.5 h |  |
<!-- end of steps -->

`follow` asks Ensembl REST only for the ids neither store holds; `geneslator` fetches Geneslator's databases of its versioned record (`raw/geneslator/2026.11/`, read by `score`); `idtrack_routes` reads a checkout of IDTrack (`[experiments] idtrack_source`), which must be at the commit of the installed IDTrack, and names its runs by the label (`idtrack_<label>_inferred`, `idtrack_<label>_recorded`). The tables of the run (IDTrack 0.2.0 with its graphs to release 116; `results/experiments/tools/tables/followed.tsv`, subset `all`, block `all`, open half; right by the exact test):

| organism | lines | right: the service followed | asked once | the record walked | IDTrack, recorded links | IDTrack, inferred links |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| human | 9,591 | 9,533 | 9,177 | 9,533 | 9,160 | 8,532 |
| mouse | 10,713 | 10,696 | 9,739 | 10,696 | 10,595 | 9,170 |
| pig | 10,105 | 10,105 | 7,104 | 10,075 | 9,783 | 9,094 |

(routes `rest_followed`, `rest_one`, `walk`, `idtrack_0.2.0_recorded`, `idtrack_0.2.0_inferred`; column `right`).
