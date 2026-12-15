# D: real-world inputs

Family D asks IDTrack what its users ask of real lists: the release a list of identifiers comes from (D2); the symbols of published marker lists (D3); and mixed lists of every kind of identifier in one batch call (D4). It also holds the place of a gene model, Ensembl's own judgement of which gene of a later release holds an old gene's exons ([the place](#the-place)), which the [sequence experiment](../experiments/sequence.md) uses as its instrument of place. Its code is `idtrack_reproducibility.families.d`; its data are `<families>/d/` (`queries/<organism>/`; `runs/<run>/<organism>/` with one run folder per part and tree: `d4c2dda_d2`, `d4c2dda_d3`, `d4c2dda_d4`, `71690ab_d2`, `main_d2`, `main_d3`, `main_d4`, `v0.2.0_d2`, `v0.2.0_d3`, `v0.2.0_d4`; `inputs/`: D3's lists with their `SOURCES.tsv`; `truth/`: the check of the chain mapping; `checks/`); the design is in [the methods](../methods.md#d-real-world-inputs). D3 is plain conversions run by F0's runner; D2 (`infer_source`; on IDTrack 0.2.0, which has no source inference, the dating of a list, `API.date_list`) and D4 (the batch call) are asked through family E's adapter ([E](e.md)) by `run_d`.

D's published sets hold the strata its generators make: D2's synthetic lists, D3's lists of PanglaoDB, CellMarker 2.0 and MSigDB, D4's mixed lists. A published set is never rewritten: the sets that also held lines of other strata are replaced, in their order, by sets of their lines of these strata, the same lines byte for byte (`python -m idtrack_reproducibility.families.replace`): `d2_v1` by `d2_v3` and the revisions `d2_r1` to `d2_r4` by `d2_r5` to `d2_r8` (pig and mouse: `d2_r1` and `d2_r4` by `d2_r5` and `d2_r8`); human's `d3_v1`, `d3_r1` and `d3_r2` by `d3_v2`, `d3_r3` and `d3_r4`; the modest selection `modest_v1` of pig, mouse and human by `modest_v2`. Each new manifest names its source, the source's sha256 and the strata kept (`subset_of`; `whole` where every line is kept). The replaced sets and selections are moved whole, with their manifests, to `<families>/d/sets_replaced/<organism>/` and `panels_replaced/<organism>/`, which no listing and no published area reads; `<families>/d/replaced.tsv` records every move (the set, its sha256 before and after the move, the set that replaces it). D's first part, D1, is not published: its sets are moved there too, replaced by none.

## State

What is built:

- the generators (`gen_d2` to `gen_d4`), the fetchers of D's truth and inputs (`fetch_exons`: the merged exons per gene of Ensembl's main GTF of a release; `fetch_grch37`: the gene ids of Ensembl's GRCh37 site at 76 to 115; `fetch_d3`: the marker lists and the dates of Ensembl's releases), the place (`place`) and the error bound of its chain mapping (`check_map`), the revision sets (`revise_d2`, `revise_d3`, `revise_d4`), the runner of D2 and D4 (`run_d`), the reports (`report_d2` to `report_d4`, `causes_d4_from_single`), the direct check of missing values on `71690ab` (`check_missing_71690ab`), the plugin of the common classifier (`causes_d`) and the known-limitations builder (`limits_d` with its map `limitations_map_d.tsv`);
- the truth files D fetched, each in its organism's `SOURCES.tsv`: gene models `exons/<R>.tsv.gz` of human 68, 75, 76, 77, 84, 87, 89, 93, 95, 96, 98, 101 and 115, mouse 71, 77, 84, 87, 92, 97, 98, 99, 102, 103 and 115, pig 101 and 115; the gene tables of Ensembl's GRCh37 site of releases 76 to 115 (`grch37_site/genes_<R>.tsv.gz`); D3's inputs (`<families>/d/inputs/SOURCES.tsv`): PanglaoDB (its file of 2020-03-27), CellMarker 2.0, MSigDB 2024.1 (`c8`, `m8`), Ensembl's release dates;
- the published sets ([the sets](#the-sets)).

What was run and scored (the graphs of the reference tree `d4c2dda`, which `71690ab` also reads; `main` and `v0.2.0` on their own, [Results](#results)):

| run folder | part | organisms and sets scored | causes | D's own tables |
| --- | --- | --- | --- | --- |
| `runs/d4c2dda_d2/` | D2 | pig and mouse: `d2_v3`, `d2_r5`, `d2_r8`; human: `d2_v3`, `d2_r5` to `d2_r8` | human (pig and mouse: no wrong answer) | `d2/` |
| `runs/d4c2dda_d3/` | D3 | mouse: `d3_v1`; human: `d3_v2`, `d3_r3` | yes | `d3/` |
| `runs/d4c2dda_d4/` | D4 | all five: `d4_v1`, `d4_r1`, `d4_r2` | yes (cynomolgus: no wrong answer) | `d4/` |
| `runs/71690ab_d2/` | D2 on `71690ab` | pig and mouse: `d2_v3`, `d2_v2`, `d2_r5`, `d2_r8`; human: `d2_v2`, `d2_r5` to `d2_r8` | yes | – |
| `runs/main_d2/`, `runs/main_d3/`, `runs/main_d4/` | D2 to D4 on `main` (IDTrack's main `cabfd9a`, whose answers are those of the releases 0.1.2 and 0.1.3: [Trees](../../README.md#trees); 2026-11-24) | every organism and set of each part, D3 with `d3_r4` (mouse: `d3_r2`; the corrected judge `names_broad`) | D3, D4 | `d2/`, `d3/`, `d4/` |
| `runs/v0.2.0_d2/`, `runs/v0.2.0_d3/`, `runs/v0.2.0_d4/` | D2 to D4 on `v0.2.0` (IDTrack 0.2.0 at `f37b9dd`: [Trees](../../README.md#trees); the graphs of release 115 its own builder made; scored 2026-12-10 and 2026-12-11) | every organism and set of each part, as on `main`; D2 through `API.date_list` | D3, D4 | `d2/`, `d3/`, `d4/` |

Every one of these folders holds `run.json` and `report.tsv`; the D2 and D3 folders are scored on the sets that replace the published ones (above), from their stored answers. The answers of the trees before `v0.2.0` were asked with the replaced sets (those of `v0.2.0` with the sets that replace them): the answers' load records (`answers/load_*.json`, `sets`) name the sets a folder was asked with and their sha256, `run.json` (`sets`) the sets it is judged on, and `replaced.tsv` joins the two. Their answer parts and explain files hold the rows of the lines these sets publish: a file that also held rows of lines no published set holds was moved whole and unchanged to `<data root>/replaced/` and its kept rows written under its own name (`python -m idtrack_reproducibility.families.replace keep-rows --run <folder>`), each recorded in `<families>/d/replaced_files.tsv` with its sha256 before and after the move and its rows; the folder was then scored again, with the same outcomes. Not run: `runs/71690ab_d4/` (D4 on `71690ab`, stopped before it started; the question it would answer for missing values is checked directly: `<families>/d/checks/missing_71690ab_pig.json`).

What is not built: `d2_v2` on `d4c2dda` and human's `d2_v3` on `71690ab`; `infer_source` on D4's mixed lists (a list of several origins has no one expected origin; D2 measures the function on lists of one origin); D3 for pig and the macaques (the lists hold human and mouse only); D4's items from families B and C (added as `d4_v2` once their sets are run); the family's panel ([Measurement design](../methods.md#measurement-design)).

## What it measures

- **D2, source inference**: whether `infer_source` in release mode answers every release that fits a list best by Ensembl's records and none that fits it significantly worse (rule `within_band`), on synthetic lists of every release; and beside the rate what the answer costs: the number of releases per answer, how often it holds the release the list was drawn from, how often its first (best) origin is that release, how often it is the exact tie (`d2/price.tsv`). A tree whose API has no `infer_source` and dates a list instead (IDTrack 0.2.0's `API.date_list`) is asked D2's lines through the dating (`families/asked.py`: a line of `infer_source` whose only argument is the mode `release` or `assembly`, and whose truth is no error of that call): the answer is the releases of the list's range, judged by the same rule, so a list the tree does not date where Ensembl's records date it is an empty answer, and wrong. A range has no first origin (nothing is chosen within it): `first_is_drawn` is empty for such a tree, and `d2/price.tsv` counts the answers whose dating says the list is not datable (`not_datable`) and, of them, those without a range (`no_range`).
- **D3, marker lists**: every symbol of PanglaoDB, CellMarker 2.0 and MSigDB's cell type signatures, to 115 from the release of the list's date and without a release.
- **D4, mixed lists**: every item of a list of 5 to 100 identifiers of every kind, asked in one batch call, judged as its single call is judged, and compared with that single call.

The rate of right answers is right / (right + wrong + error) (an expected error counts as right; undetermined answers and timeouts apart), per stratum and organism, with Wilson intervals and a cluster bootstrap over the unit (D2: the release drawn; D3: the symbol; D4: the item's identifier). D3 and D4 lines are scored under `best` and under `all` (`strategy: both`), D2 lines under `best`.

## The sets

One set per part and organism, `<part>_v<n>`, published once (F0's `lines.publish`); a change of truth is a revision set under the published qids. The rules decided for IDTrack after `71690ab` that change D's truth (the rules `inference_per_release`, `within_band`, `missing_values` and `par_shared_names`) are followed by revision sets ([`judge_follows_rules`](../rules.md#judge_follows_rules)): `d2_r8`, `d3_r3`, `d4_r3`.

| set | strata | what is asked | truth |
| --- | --- | --- | --- |
| `d2_v3` | `d2_synth_<size>_<noise>` | `infer_source` (release mode) on synthetic lists of the kept gene ids (Cell Ranger's biotypes) of every release: 50, 500, 5,000 and all ids, with no noise and with 5 % and 20 % of another release's ids or of junk, 5 seeds (lists of all ids: one draw) | published: the releases whose GTF holds the largest share of the list (rule `set_exact`); since `d2_r8` the exact tie and the band, rule `within_band` ([the truth](#truth)) |
| `d2_v2` | `d2_synth_names_<500\|all>`, `d2_synth_versioned_500` | the same on lists of one release's display names (500 names, 5 seeds; all names) and of versioned ids (500, 5 seeds; releases whose GTF writes versions) | the releases whose GTF holds the largest share of the names (of the id.version pairs) |
| `d3_v1` (mouse), `d3_v2` (human) | `d3_<panglaodb\|cellmarker\|msigdb>_<from\|default>` | every distinct symbol of PanglaoDB (2020-03-27), CellMarker 2.0 (each row at its paper's year) and MSigDB 2024.1 `c8`/`m8`, from the release current at the list's date and without a release | Ensembl's names at the release read, walked to 115; HGNC and MGI beside it |
| `d4_v1` | `d4_<category>` (`id_current`, `id_old`, `transcript`, `symbol`, `ncbi`, `refseq`, `uniprot`, `nothing`, `missing`), `d4_issue85` | 2,000 seeded lists per organism of 5, 10, 20, 50 or 100 items drawn from the accuracy harness's published lines (with probability 0.3 one to three items repeated, and with probability 0.3 one or two missing values inserted), each item a line of one batch call to 115; human also IDTrack issue #85's list (`TP53`, `ENSG00000141510`, `NOT_A_REAL_GENE`) | each item keeps its harness line's truth whole; a missing value expects rule [`missing_values`](../rules.md#missing_values)'s error |

Lines per published set and organism (the manifests' `n`, `<families>/d/queries/<organism>/<set>.manifest.json`):

| set | pig | mouse | human | rhesus | cynomolgus |
| --- | ---: | ---: | ---: | ---: | ---: |
| `d2_v2` | 555 | 603 | 603 | – | – |
| `d2_v3` | 4,800 | 5,437 | 5,440 | – | – |
| `d2_r5` | 65 | 5 | 2,256 | – | – |
| `d2_r6` | – | – | 1,338 | – | – |
| `d2_r7` | – | – | 31 | – | – |
| `d2_r8` | 5,355 | 6,040 | 6,043 | – | – |
| `d3_v1` | – | 259,104 | – | – | – |
| `d3_v2` | – | – | 414,260 | – | – |
| `d3_r2` | – | 1,459 | – | – | – |
| `d3_r3` | – | – | 184 | – | – |
| `d3_r4` | – | – | 2,395 | – | – |
| `d4_v1` | 76,164 | 76,265 | 78,141 | 76,391 | 76,803 |
| `d4_r1` | 9,366 | 10,338 | 9,143 | 10,356 | 10,009 |
| `d4_r2` | 610 | 566 | 583 | 646 | 553 |
| `d4_r3` | 9,366 | 10,338 | 9,143 | 10,356 | 10,009 |

The revision sets (only the lines whose truth changed, under their published qids):

| set | why |
| --- | --- |
| `d2_r5` | human: release mode also counts Ensembl's GRCh37 site served with releases 76 to 115, which IDTrack's graph holds as assembly 37; pig and mouse (lines of `d2_v2`): a list of versioned ids whose stable ids the releases before 77 hold as well as the expected releases hold its versions is `open` (those GTFs write no versions) |
| `d2_r6` | human: every line of `d2_r5` with the items of its first publication (the revision had redrawn the noise of 1,289 lines) and the truth computed on them |
| `d2_r7` | human: the core genes the GTFs of 48 to 51 lack (A*'s truth) count for those releases |
| `d2_r8` | rules `inference_per_release` and `within_band` (revision `band_rule`, every D2 line, on its first publication's items): IDTrack answers the band of releases a list cannot tell apart (rule `inference_per_release`), and in mode `release` a release counts on the assembly that serves it; each line gets the exact tie (`expect`) and the band (`band`) from Ensembl's records alone, rule `within_band`; the GRCh37 site no longer counts (what `d2_r5` added); a symbol counts where a symbol database of Ensembl's core cross-references names a gene with it at that release, beside the GTF's display name; each distinct item counts once |
| `d3_r3` | human: rule `par_shared_names` (decided; judge `rules`): a marker symbol the X and Y copies of a pseudoautosomal gene share names the X gene, the Y copy reported apart (the harness's revision of that name on D3's lines) |
| `d3_r2` (mouse), `d3_r4` (human) | the corrected judge's `names_broad` on D3's lines, at the release read ([the truth](#truth)) |
| `d4_r1` | both trees document that a batch holding an empty or blank string is refused whole: every item of such a list expects that error (its own truth kept as `expect_alone`) |
| `d4_r3` | rule `missing_values` as built (a blank is an error of its own item): IDTrack's next version answers the other items of a list holding a blank; every line `d4_r1` revised expects its own truth again (`expect_alone` back to `expect`; the missing-value strings keep `d4_r2`'s open), a blank item keeps `MissingValueError` |
| `d4_r2` | the missing-value strings `nan`, `NA`, `None`, `null` expect rule `missing_values`'s error, which `d4c2dda` and `71690ab` do not have: their lines are `open`, the expected error kept, as family E's `now` judge scores them |

The lines `d3_r2` (mouse) and `d3_r4` (human) revise (`broad` widened on a line with an expected gene; `open_within` on an open line with a place): mouse 1,432 and 27 (CellMarker 1,286, MSigDB `m8` 173; PanglaoDB's mouse rows, written in capitals, none: the string is read as written); human 2,367 and 28 (CellMarker 2,021, MSigDB `c8` 332, PanglaoDB 42). A seeded sample of 50 revised lines per organism and kind was read against the truth files: every added carrier holds the symbol at the release read as a label of a name database of Ensembl's core cross-references or in BioMart's name tables, and is no gene the GTF names so. Examples (release read; the carrier's databases): human CellMarker `AREGB` read at 75 (open), ENSG00000109321 by NCBI gene and WikiGene. On `d4c2dda`'s stored answers of these lines the revision turns wrong answers undetermined (views `all` and `best`): mouse 1,329 and 154, human 2,280 and 181; the rest of the wrong answers of the cause `name_in_other_source` are names read as synonyms, which stay wrong (rule `names_before_synonyms`).

## Truth

Nothing of IDTrack.

- **D2** (`gen_d2`; revision `d2_r8`): per release r of the window, the distinct items of the list that are genes of r on the assembly that serves r (an id: a gene id of r's GTF, both regions, or a core gene the GTF lacks, human 48 to 51 and cynomolgus 112; a symbol: the GTF's display name of a gene of r or the label of a cross-reference of a symbol database of r, `gen_d2.SYMBOL_DBS`: HGNC, MGI, VGNC, NCBI's gene symbols, UniProt's gene names, WikiGene, from Ensembl's core cross-references; without letter case for a mouse table written in capitals). `expect` is the exact tie (the releases where the most items are genes); `band` is the band of the documented one-sided sign test at 0.05 (IDTrack's `SOURCE_SIGNIFICANCE`): the best release is the lowest of the tie, and every other release where some item is a gene is in the band unless the items found at the best and not there significantly outnumber those found there and not at the best. Rule `within_band`: an answer is right when it holds all of the tie and nothing outside the band ([`within_band`](../rules.md#within_band)), so the tie (the answer of `d4c2dda` and `71690ab`) and the band (IDTrack's decided answer, [`inference_per_release`](../rules.md#inference_per_release)) are both right. Before `d2_r8` the expected answer was the tie alone (`set_exact`), and human 76 to 115 also counted Ensembl's GRCh37 site (`d2_r5`, read from `fetch_grch37`'s files, which stay in the truth store for that published revision).
- **D3** (`gen_d3`): the genes whose GTF display name the symbol is at the release read (primary region; exactly, else without letter case), walked to 115 by the strict walk with living ids; without a release, read as rule [`start_release`](../rules.md#start_release) reads it. A symbol that is no display name at the release read is `open`; one whose genes Ensembl retired without successor is `open` within the genes that carry it at 115. A symbol follows the corrected judge's `names_broad` (`d3_r4`, mouse `d3_r2`, rule [`judge_corrections`](../rules.md#judge_corrections), as the accuracy harness and family B read it): the genes of the release's primary assembly that carry the symbol as a name in another name source at the release read (BioMart's HGNC, MGI, UniProt gene name, NCBI and WikiGene tables, the VGNC symbol and the Vega name where an archive answers; the labels of the name databases of Ensembl's core cross-references of that release), other than the genes the GTF names so, cannot be told from them by the name: the genes Ensembl's history walks them to at 115 (the broad walk with living ids) are `broad` (an answer among them is undetermined), and on an open line they are within it (`open_within`). Synonyms are no names (rule [`names_before_synonyms`](../rules.md#names_before_synonyms)), the string is read as written, and copies on patches and haplotypes are not carriers (rule [`judge_copies_apart`](../rules.md#judge_copies_apart)) where the GTF marks them (human and mouse from 82; before, a haplotype copy that carries the name counts). Beside it, HGNC (approved, previous and alias symbols, withdrawn symbols merged into an entry) and MGI (current and withdrawn symbols, MGI's Ensembl ids) as the line's `authority`.
- **D4** (`gen_d4`): each item is a published line of the accuracy harness (the latest line of its qid, the corrected judge) asked without a release to 115, and keeps that line's truth whole (`expect`, `broad`, `rule`, `cmp`, `apart`, `locus`, `support`, `spellings`, ...), so F0's scorer judges the item exactly as the harness judges the single call (`src_qid` names it).

### The place

`families/d/place.py`: the gene's model in Ensembl's GTF of its release R (merged exons) against the models of every gene of the target release (main GTF) by exon bases shared on the strand. A model of another assembly (human GRCh37 at 68 and 75, mouse GRCm38 at 71 to 99) is mapped exon by exon through Ensembl's chain files, the aligned pieces on the sequence and strand that take most bases kept, unmapped below half of the model's bases. The family's thresholds: a model holds a gene from 1 shared base; the one gene it holds is its gene from half of the model's bases. Classes: `one` (one gene, at least half of the model); `dominant` (several genes, one told by shared bases, or by holding half of the model and half of its own bases with no fewer of the model's bases than any other); `several`, `below_share`, `none` (no gene can be told: the genes at the place are named); `unmapped` (no chain place), `not_at_source` (an id R's GTF does not hold). Nothing of IDTrack is read; the [sequence experiment](../experiments/sequence.md) uses it as its instrument of place. The error bound of the chain mapping (`check_map`, every id present on both sides of a handoff judged as a model of the old release): human 75 to 76, 57,392 genes, 55,110 mapped (0.9602), the truth expects another gene for 37 (17 `dominant`, 20 `one`); mouse 102 to 103, 52,404 genes, 52,035 mapped (0.9930), another gene for 5 (1 and 4) (`<families>/d/truth/check_map_homo_sapiens_75_76.tsv`, `check_map_mus_musculus_102_103.tsv`).

## Rules

The rules of IDTrack the expectations rest on: [`start_release`](../rules.md#start_release) (D3's default lines, D4), [`own_id_first`](../rules.md#own_id_first), [`ties`](../rules.md#ties), [`names_before_synonyms`](../rules.md#names_before_synonyms), [`external_bridge`](../rules.md#external_bridge), [`copies_apart`](../rules.md#copies_apart), [`typed_api`](../rules.md#typed_api) (`71690ab`'s `MissingValueError` for a blank item); the judge's [`id_lives_on`](../rules.md#id_lives_on), [`resurrection`](../rules.md#resurrection), [`name_before_synonym`](../rules.md#name_before_synonym) and [`judge_corrections`](../rules.md#judge_corrections) (D4's items). The decided rules D measures before they land: [`bridge_same_place`](../rules.md#bridge_same_place) and [`main_line_first`](../rules.md#main_line_first) (D3's markers and D4's items: bridges to a gene at the old place, answers on branches), [`inference_per_release`](../rules.md#inference_per_release) (D2, judged by [`within_band`](../rules.md#within_band) since `d2_r8`), [`missing_values`](../rules.md#missing_values) (D4; a blank an error of its own item since `d4_r3`). Scoring is F0's ([scoring and outcomes](f0.md#scoring-and-outcomes)), with `open_within` for D3's markers whose genes Ensembl retired.

## Running it

Locations, trees, graphs and the job runner come from the configuration ([running F0](f0.md#running-it)); `<t>` is `d4c2dda` or `71690ab` (or a later tree). `--sets` lists the sets in publication order: a later set replaces the lines of its qids.

```
# truth and inputs (once; one connection per host)
python -m idtrack_reproducibility.families.d.fetch_exons <o>:<release>[,<release>...] ...
python -m idtrack_reproducibility.families.d.fetch_grch37 [first last]
python -m idtrack_reproducibility.families.d.fetch_d3
python -m idtrack_reproducibility.families.d.check_map <o> <last release of the old assembly> <first of the new> <out tsv>
# the sets (published once) and their revisions
python -m idtrack_reproducibility.families.d.gen_d2 --organism <o> --publish <new set> [--dry]
python -m idtrack_reproducibility.families.d.gen_d2 --organism <o> --publish d2_v2 --parts more
python -m idtrack_reproducibility.families.d.gen_d3 --organism <o> --publish <new set> [--dry]
python -m idtrack_reproducibility.families.d.gen_d4 --organism <o> --publish d4_v1 [--lists 2000] [--dry]
python -m idtrack_reproducibility.families.d.revise_d2 --organism <o> --set <new set> [--dry]
python -m idtrack_reproducibility.families.d.revise_d2 --organism <o> --set <new set> --revision band_rule --truth-only [--dry]
python -m idtrack_reproducibility.families.d.revise_d3 --organism <o> --set <new set> [--revision par_shared_names] [--dry]
python -m idtrack_reproducibility.families.d.revise_d3 --organism <o> --revision names_broad --set <new set> [--dry [--lines-to <file>]]
python -m idtrack_reproducibility.families.d.revise_d4 --organism <o> --set <new set> --revision <revision> [--dry]   # d4_r3: blank_item_error
# a published set replaced by its lines of D's strata, in the order of the sets, then moved out of the listing
# (the replaced sets above: each source and its new name; pattern: d2_synth_.+|d3_(panglaodb|cellmarker|msigdb)_(from|default)|d4_.+)
python -m idtrack_reproducibility.families.replace subset --family d --organism <o> --source <set> --name <new set> --strata '<pattern>'
python -m idtrack_reproducibility.families.replace subset-selection --family d --organism <o> --source modest_v1 --name modest_v2 --strata '<pattern>'
python -m idtrack_reproducibility.families.replace move --family d --organism <o> --kind set|selection --name <set or selection>
# a scored folder's answer parts and explain files cut to the rows of the lines its sets publish (the sources moved whole
# to <data root>/replaced/), then the folder scored again
python -m idtrack_reproducibility.families.replace keep-rows --run families/d/runs/<run>/<o>
# D3: F0's runner and scorer (human; mouse: d3_v1,d3_r2)
python -m idtrack_reproducibility.families.runner --family d --organism <o> --clone <source> --graph <graph> \
    --out <families>/d/runs/<t>_d3/<o> --sets d3_v2,d3_r3,d3_r4 --submit <n> --score
# D2, D4: F0's runner with family E's adapter, then F0's scoring of the stored answers
python -m idtrack_reproducibility.families.d.run_d --organism <o> --clone <source> --graph <graph> \
    --out <families>/d/runs/<t>_d2/<o> --sets d2_v3,d2_v2 --submit <n> [--tag d2_<t>_<o>]
python -m idtrack_reproducibility.families.runner --family d --organism <o> --clone <source> --graph <graph> \
    --out <families>/d/runs/<t>_d2/<o> --sets d2_v3,d2_v2,d2_r5,d2_r6,d2_r7,d2_r8 --submit 0 --score
python -m idtrack_reproducibility.families.d.run_d ... --out <families>/d/runs/<t>_d4/<o> --sets d4_v1 --submit <n>
python -m idtrack_reproducibility.families.runner --family d ... --out <families>/d/runs/<t>_d4/<o> --sets d4_v1,d4_r1,d4_r2 --submit 0 --score
# D's own tables
python -m idtrack_reproducibility.families.d.report_d2 <families>/d/runs/<t>_d2/<o> --organism <o> --sets <sets>
python -m idtrack_reproducibility.families.d.report_d2 <families>/d/runs/<t>_d2/<o> --organism <o> --price   # the band's price
python -m idtrack_reproducibility.families.d.report_d3 <families>/d/runs/<t>_d3/<o> --organism <o> --sets <the run's sets>
python -m idtrack_reproducibility.families.d.report_d4 <families>/d/runs/<t>_d4/<o> --organism <o> \
    --single <families>/f0/runs/check_<t>/<o> --sets d4_v1,d4_r1,d4_r2
# causes: explained on the tree that gave them, classified with D's plugin; D4's also by their single call's cause
<python of the tree> -m idtrack_reproducibility.families.explain --family d --organism <o> --clone <source> --graph <graph> \
    --scored <run folder> --per-unit 3
python -m idtrack_reproducibility.families.causes --organism <o> --scored <run folder> \
    --plugin src/idtrack_reproducibility/families/d/causes_d.py
python -m idtrack_reproducibility.families.d.causes_d4_from_single <families>/d/runs/<t>_d4/<o> --organism <o> \
    --single <families>/f0/runs/check_<t>/<o>
# missing values on a tree from 71690ab, item by item (the tree's Python)
<python of the tree> -m idtrack_reproducibility.families.d.check_missing_71690ab <source> <graph> <out json>
# a later tree against the reference, and the known-limitations rows
python -m idtrack_reproducibility.families.compare <families>/d/runs/d4c2dda<part>/<o> <families>/d/runs/<t><part>/<o>
python -m idtrack_reproducibility.families.d.limits_d --out <tsv> <run folder> [...]
```

## Results

### D2 on `v0.2.0`: the dating of a list

Runs `<families>/d/runs/v0.2.0_d2/<organism>/`, the tree `v0.2.0` (IDTrack 0.2.0 at `f37b9dd`: [Trees](../../README.md#trees)) on the graphs of release 115 its own builder made, every line of D2 asked through `API.date_list` ([what it measures](#what-it-measures)); result files `results/d/v0.2.0_d2/<organism>/` (`report.tsv`, `scores.tsv`, `synthetic.tsv`, `price.tsv`). Totals (rate right / (right + wrong + error), Wilson 95 %):

| organism | n | right | wrong | undetermined | rate | `main` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| pig | 5,355 | 5,125 | 165 | 65 | 0.96881 (0.96377–0.97316) | 0.99414 |
| mouse | 6,040 | 5,605 | 430 | 5 | 0.92875 (0.92198–0.93497) | 0.98923 |
| human | 6,043 | 5,646 | 397 | 0 | 0.93430 (0.92778–0.94028) | 0.99073 |

**A dating's range fills the gaps of the band.** IDTrack 0.2.0 answers a dating with a range, from the lowest to the highest release of those that fit the list; where the releases that fit are not consecutive, the range holds releases between them that fit significantly worse, which rule [`within_band`](../rules.md#within_band) judges wrong ("outside the band"). Of the 17,438 lines of the three organisms, 840 (4.8 %; pig 134 of 5,355, mouse 365 of 6,040, human 341 of 6,043) are wrong by the releases filled in: on every one the range has the same lowest and highest release as the band source inference answered, holds that band whole and the exact tie, and adds releases outside the band, where IDTrack 0.1.3's source inference answered the band with its gaps and was right. The other wrong lines (152) are wrong on 0.1.3 too. A known limitation of IDTrack 0.2.0, stated on its page of limitations; the moves are the class "D2: the dating's range" of [the modest set's comparison](../modest.md#the-tree-v020), which holds D2's lines whole.

### D3 on `v0.2.0`: marker lists

Runs `<families>/d/runs/v0.2.0_d3/<organism>/` (mouse, human), the tree `v0.2.0` on the graphs of release 115 its own builder made (`[graphs."v0.2.0"]` of `results.toml`), every line of D3 judged with the sets `main_d3` is judged with (`d3_r4`, mouse `d3_r2`: the corrected judge `names_broad`); result files `results/d/v0.2.0_d3/<organism>/` (`report.tsv`, `scores.tsv`, `causes_summary.tsv`, `authority.tsv`). Totals (both views; in brackets the wrong answers of the views `best` and `all`; the columns `answer (view best)` and `listing (view all)` give each view's rate, right / (right + wrong + error): the answer is what a conversion returns by default (`result.targets()`), the listing every gene a statement names):

| organism | n | right | wrong (`best` · `all`) | undetermined | rate (Wilson 95 %) | answer (view best) | listing (view all) | `main` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| mouse | 518,208 | 465,188 | 1,203 (414 · 789) | 51,817 | 0.99742 (0.99727–0.99756) | 0.99823 | 0.99661 | 0.99864 |
| human | 828,520 | 698,676 | 6,153 (2,441 · 3,712) | 123,691 | 0.99127 (0.99105–0.99148) | 0.99310 | 0.98943 | 0.99560 |

**What moved**, read line by line from both trees' wrong and undetermined answers (`wrong.tsv.gz`, `undetermined.tsv.gz` of the run folders) and from the class each answer of `v0.2.0` is stored with (`flags.answer_class` of `answers/`: what decided it). Of human's 6,153 wrong answers 3,074 are wrong on `main` too (`main`'s other 28 are undetermined now); of mouse's 1,203, 633 (`main`'s other 2 undetermined). The others (human 3,079, mouse 570) lie in CellMarker's lines (human 2,064 read from the list's release and 958 without a release, mouse 376 and 187) and a few of MSigDB and PanglaoDB, and are of three classes:

- **The view `all` holds every expected gene and adds genes** (human 1,868 answers, mouse 307; right on `main` but for 19 and 10 undetermined): the view lists the genes other statements name beside the answer, which was decided by Ensembl's record (human 1,146, mouse 278), a tie (705, 27) or the release's own table (12, 2), or by the transcripts (human 5). The view `best` of the same line is right on `v0.2.0` for human 1,159 and mouse 282, and wrong for the other 709 and 25.
- **The view `best` is a tie of the expected gene and one gene more** (human 704 answers, mouse 25; right on `main`): every one is read from the list's release (CellMarker 693, PanglaoDB 6, MSigDB 5; mouse CellMarker 24, MSigDB 1) and answered by a tie while Ensembl's record names the expected gene alone (human 634 of 704, mouse 25 of 25). On the 398 human and 19 mouse lines whose explained path the run stored (`explain_wrong.jsonl.gz`), the expected gene is reached through its history and the added one through the transcripts it kept (`kept_transcript`, human 395; `transcript_history` 3): the first exception's tie.
- **An open line answered where `main` answered nothing** (human 250 lines of the view `best` and 252 of `all`, mouse 119 of each; undetermined on `main`, which answered nothing on all of them but 2 human lines of the view `all`): Ensembl's history ends for the genes the symbol names, the line is open within the genes at their place, and `v0.2.0` answers a gene the transcripts reach (human 248, mouse 33) or the gene at the identical place (human 2, mouse 86), outside that place: an answer beyond Ensembl's record where the record is silent. Five more human lines of the view `best` answer another gene by the transcripts.

The classes above count every moved line. D's causes on this tree (`causes.tsv.gz`, F0's classifier over the explained paths) give the same answers by why the truth does not expect the gene they add: a gene that carries the symbol in another name source or as a synonym (`d3_name_in_other_source`, `name_in_other_source`: human 1,948, mouse 511), read at another release than Ensembl's names (`d3_read_elsewhere`: human 410), named by a database the truth does not read (`name_in_db_not_in_truth`: 48, 10), spellings merged (`synonym_spelling_merged`: 21, 3), and `unexplained` (652, 46). The modest set's sample of D3 holds 2 of these lines in the view `best` (human, CellMarker read from the list's release), each the first exception's tie in [its comparison](../modest.md#the-tree-v020).

### D4 on `v0.2.0`: mixed lists

Runs `<families>/d/runs/v0.2.0_d4/<organism>/` (all five), the tree `v0.2.0` on its own graphs of release 115, the sets `d4_v1`, `d4_r1` to `d4_r3` as on `main`; its single calls are the tree's answers to the harness's sets in its modest run. Result files `results/d/v0.2.0_d4/<organism>/` (`report.tsv`, `scores.tsv`, `causes_summary.tsv`, `batch_vs_single.tsv`). Totals (both views; the items of a list holding a blank count as their documented error, as on `main`; the columns `answer (view best)` and `listing (view all)` give each view's rate, right / (right + wrong + error): the answer is what a conversion returns by default (`result.targets()`), the listing every gene a statement names):

| organism | n | right | wrong (`best` · `all`) | undetermined | rate (Wilson 95 %) | answer (view best) | listing (view all) | `main` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| pig | 152,328 | 149,684 | 534 (8 · 526) | 2,110 | 0.99645 (0.99613–0.99673) | 0.99989 | 0.99299 | 0.99977 |
| mouse | 152,530 | 148,886 | 580 (23 · 557) | 3,064 | 0.99612 (0.99579–0.99642) | 0.99969 | 0.99255 | 0.99958 |
| human | 156,282 | 153,653 | 428 (44 · 384) | 2,201 | 0.99722 (0.99695–0.99747) | 0.99943 | 0.99501 | 0.99933 |
| rhesus | 152,782 | 151,404 | 203 (17 · 186) | 1,175 | 0.99866 (0.99846–0.99883) | 0.99978 | 0.99755 | 0.99979 |
| cynomolgus | 153,606 | 152,076 | 100 (0 · 100) | 1,430 | 0.99934 (0.99920–0.99946) | 1.00000 | 0.99869 | 1.00000 |

The answer is right as often as on `main` or more often (`main`: pig 0.99977, mouse 0.99959, human 0.99934, rhesus 0.99978, cynomolgus 1.00000); the moves are in the stratum of old gene ids, `d4_id_old` (wrong pig 18 to 517, mouse 64 to 574, human 54 to 370, rhesus 0 to 170, cynomolgus 0 to 88; undetermined 1,666 to 1,978, 1,756 to 2,987, 1,760 to 2,090, 862 to 1,148, 850 to 1,408, of 18,754, 19,194, 20,206, 18,884 and 19,600 answers), and in at most 12 answers of other strata per organism. Read line by line as D3's above:

- **The view `all` holds every expected gene and adds genes** (pig 507 answers, mouse 493, human 334, rhesus 171, cynomolgus 100; each right on `main`): on every one the view `best` of the same item is right on `v0.2.0`; the answer was decided by Ensembl's record (pig 143, mouse 307, human 130, rhesus 66, cynomolgus 29), a tie (364, 181, 196, 104, 59) or the release's own table (0, 5, 8, 1, 12), and the view lists the genes the other statements name beside it. These are pig's 507 of the 517 wrong answers of `d4_id_old`; its other 10 are items undetermined on `main` whose view `all` adds a gene away from the old id's place, which Ensembl's history gives no successor (by the place 6, a shared identifier 4), and `main`'s 18 wrong answers of the stratum are undetermined now.
- **An item whose history ends, answered where `main` answered nothing** (pig 152 lines in each view, mouse 627 and 618, human 157, rhesus 143, cynomolgus 279; every one expects nothing, so `main` was right by answering nothing): `v0.2.0` answers a gene the transcripts reach (pig 141, mouse 13, human 77, rhesus 139, cynomolgus 274), the gene at the identical place (10, 614, 79, 0, 0) or a tie, which the judge cannot decide where Ensembl's history ends (undetermined): an answer beyond Ensembl's record where the record is silent. These and `main`'s wrong answers that are undetermined now (pig 18, mouse 18, human 24) are the rise of the undetermined answers.
- **The rest**: items whose history ends answered with a gene away from the old id's place, undetermined on `main` as pig's 10 (mouse 30 in the view `all` and 2 in `best`, human 6 and 2) or right there (human 3 in each view, mouse 9 in the view `all`).

The modest set's sample shows the same: its D4 lines of pig move only in the view `all` (26 lines, each holding every expected gene and more, the view `best` right on all 26) and from right to undetermined in the view `best` (11); its comparison of the view `best` counts no pig line of D4 from right to wrong ([the tree `v0.2.0`](../modest.md#the-tree-v020)). D4's own table of causes by the single call (`<run>/d4/causes_from_single.tsv`) classes none of the wrong answers of the view `all` by a cause (`not_classified_by_single`, "no classified single call in this view", but one mouse answer `unexplained`), and D's causes (`causes.tsv.gz`) leave every moved answer `unexplained` but mouse 3 and human 6 (`name_in_other_source`, `external_bridge`).

What the moves of D3 and D4 rest on is stated on IDTrack's page of known limitations ([the view `all` lists more genes than the answer](https://idtrack.readthedocs.io/en/stable/limitations.html#limitation-view-all), [an id kept while its transcripts moved to another gene](https://idtrack.readthedocs.io/en/stable/limitations.html#an-id-kept-while-its-transcripts-moved-to-another-gene), [a retired gene id whose gene record names no successor](https://idtrack.readthedocs.io/en/stable/limitations.html#a-retired-gene-id-whose-gene-record-names-no-successor)); how they were accepted is rule [`truth_judges`](../rules.md#truth_judges), and D's rows of the known-limitations table on this tree are `results/limitations/d_v0.2.0_d3.tsv` and `d_v0.2.0_d4.tsv`.

### On main

Runs `<families>/d/runs/main_d2/<organism>/` (D2), `main_d3` (D3, with the corrected judge `names_broad`: `d3_r4`, mouse `d3_r2`) and `main_d4` (D4; its single calls are `r2`'s answers to the harness's sets, the same package and graphs), the tree `main` (IDTrack's main `cabfd9a`, whose answers are those of the releases 0.1.2 and 0.1.3: [Trees](../../README.md#trees)), on `r2`'s graph files, which `main`'s own builder rebuilt with the same content digests (`[graphs.main]` of `results.toml`), 2026-11-24. Result files `results/d/<run>/<organism>/`. Totals:

| family | organism | n | right | wrong | undetermined | rate (Wilson 95 %) | d4c2dda |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| d [main_d2] | pig | 5,355 | 5,259 | 31 | 65 | 0.99414 (0.99169–0.99587) | 1.00000 |
| d [main_d2] | mouse | 6,040 | 5,970 | 65 | 5 | 0.98923 (0.98630–0.99154) | 1.00000 |
| d [main_d2] | human | 6,043 | 5,987 | 56 | 0 | 0.99073 (0.98799–0.99286) | 0.85699 |
| d [main_d3] | mouse | 518,208 | 465,510 | 635 | 52,063 | 0.99864 (0.99853–0.99874) | 0.99426 |
| d [main_d3] | human | 828,520 | 701,236 | 3,102 | 124,182 | 0.99560 (0.99544–0.99575) | 0.99126 |
| d [main_d4] | pig | 152,328 | 150,495 | 35 | 1,798 | 0.99977 (0.99968–0.99983) | 0.87252 |
| d [main_d4] | mouse | 152,530 | 150,633 | 64 | 1,833 | 0.99958 (0.99946–0.99967) | 0.86066 |
| d [main_d4] | human | 156,282 | 154,307 | 104 | 1,871 | 0.99933 (0.99918–0.99944) | 0.87990 |
| d [main_d4] | rhesus | 152,782 | 151,861 | 32 | 889 | 0.99979 (0.99970–0.99985) | 0.86134 |
| d [main_d4] | cynomolgus | 153,606 | 152,734 | 0 | 872 | 1.00000 (0.99997–1.00000) | 0.86805 |

Against `d4c2dda`, right to wrong: D2 none; D3 mouse 3, human 14 (a string read at another release); D4 mouse 4, human 54 (rule `support_ranks_shared_name` 48, bridges 6), rhesus 6. Every answer of the modest set's lines is identical to `r2`'s stored answers.

`main_d2` (rate and interval per stratum, both views):

| stratum | pig | mouse | human |
| --- | ---: | ---: | ---: |
| `d2_synth_5000_junk20` | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) |
| `d2_synth_5000_junk5` | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) |
| `d2_synth_5000_none` | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) |
| `d2_synth_5000_other20` | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) |
| `d2_synth_5000_other5` | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) |
| `d2_synth_500_junk20` | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) |
| `d2_synth_500_junk5` | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) |
| `d2_synth_500_none` | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) |
| `d2_synth_500_other20` | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) |
| `d2_synth_500_other5` | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) |
| `d2_synth_50_junk20` | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) |
| `d2_synth_50_junk5` | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) |
| `d2_synth_50_none` | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) |
| `d2_synth_50_other20` | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) |
| `d2_synth_50_other5` | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) |
| `d2_synth_all_junk20` | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) |
| `d2_synth_all_junk5` | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) |
| `d2_synth_all_none` | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) |
| `d2_synth_all_other20` | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) |
| `d2_synth_all_other5` | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) |
| `d2_synth_names_500` | 0.9067 (0.8533–0.9533) | 0.8118 (0.7206–0.8971) | 0.8412 (0.7676–0.9088) |
| `d2_synth_names_all` | 0.9500 (0.8833–1.0000) | 0.9853 (0.9559–1.0000) | 0.9706 (0.9265–1.0000) |
| `d2_synth_versioned_500` | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) |

`main_d3` (rate and interval per stratum, both views):

| stratum | mouse | human |
| --- | ---: | ---: |
| `d3_cellmarker_default` | 0.9975 (0.9970–0.9980) | 0.9915 (0.9907–0.9923) |
| `d3_cellmarker_from` | 0.9997 (0.9996–0.9998) | 0.9993 (0.9991–0.9995) |
| `d3_msigdb_default` | 0.9998 (0.9995–1.0000) | 1.0000 (0.9999–1.0000) |
| `d3_msigdb_from` | 0.9998 (0.9995–1.0000) | 1.0000 (0.9999–1.0000) |
| `d3_panglaodb_default` | 0.9959 (0.9942–0.9974) | 0.9995 (0.9988–1.0000) |
| `d3_panglaodb_from` | 0.9974 (0.9962–0.9984) | 1.0000 (1.0000–1.0000) |

`main_d4` (rate and interval per stratum, both views):

| stratum | pig | mouse | human | rhesus | cynomolgus |
| --- | ---: | ---: | ---: | ---: | ---: |
| `d4_id_current` | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) |
| `d4_id_old` | 0.9989 (0.9981–0.9996) | 0.9963 (0.9941–0.9981) | 0.9971 (0.9954–0.9985) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) |
| `d4_missing` | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) |
| `d4_ncbi` | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 0.9995 (0.9990–0.9999) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) |
| `d4_nothing` | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) |
| `d4_refseq` | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 0.9994 (0.9981–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) |
| `d4_symbol` | 0.9991 (0.9979–0.9999) | 1.0000 (1.0000–1.0000) | 0.9986 (0.9976–0.9994) | 0.9984 (0.9973–0.9992) | 1.0000 (1.0000–1.0000) |
| `d4_transcript` | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) |
| `d4_uniprot` | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) | 0.9999 (0.9997–1.0000) | 1.0000 (1.0000–1.0000) | 1.0000 (1.0000–1.0000) |
| `d4_issue85` | – | – | 1.0000 (1.0000–1.0000) | – | – |

### On d4c2dda

Every number below is copied from the run's `report.tsv` (row `*`: both views; row `best`), its `causes_summary.tsv`, D's own tables in `<families>/d/runs/<run>/<organism>/` or the file named; the result files are `results/d/<run>/<organism>/` with the same names (D's own tables without their subfolder). No answer timed out, and no answer raised an error.

### D2: source inference

Runs `<families>/d/runs/d4c2dda_d2/<organism>/` and `<families>/d/runs/71690ab_d2/<organism>/`, scored again on 2026-11-21 with `d2_r8` (rule [`within_band`](../rules.md#within_band)); result files `results/d/d4c2dda_d2/<organism>/report.tsv`, `scores.tsv`, `causes_summary.tsv` (human), `synthetic.tsv`, `price.tsv`, and `results/d/71690ab_d2/<organism>/report.tsv`, `scores.tsv`, `causes_summary.tsv`, `price.tsv`. Every line's record (tie, band, answer, first origin, outcome) is `<run>/d2/lines.tsv.gz` (`report_d2 --price`); the first origin of an answer stored before 2026-11-20 is these trees' documented one (the tied releases ascending: the lowest).

- **Synthetic lists of ids** (`d2_v3`): every line right on both trees for pig and mouse (their answer is the exact tie, which the band holds); human on `d4c2dda` 4,662 of 5,440 (0.857): the 778 others count Ensembl's GRCh37 site at 76 to 115, which mode `release` does not (cause `rule_decided_after_tree`, 778 answers).
- **Lists of names and of versioned ids** (`d2_v2`, on `71690ab`): names of 500 right for pig 245 of 300, mouse 16 of 340, human 90 of 340; all names 49 of 60, 2 of 68, 19 of 68; versioned ids right for every one the truth decides (pig 130, mouse 190, human 195; undetermined pig 65, mouse 5).

Wrong answers by cause: `d2_names_read_at_last_release` (class a: rule `inference_per_release` reads names at each release) `71690ab` pig 66, mouse 390, human 299; `rule_decided_after_tree` `d4c2dda` human 778.

**The band's price** (`price.tsv`; the judge accepts the tie and the band alike, so what the band costs is measured beside the rate: releases per answer, how often the answer holds the release the list was drawn from, how often its first origin is that release, how often it is the exact tie). The modest set's D2 lines on the three trees (`<modest>/<tree>/<organism>/d/d2/price.tsv`; `next`'s lines asked again on 2026-11-20 so that its answers keep the order `infer_source` returns; `71690ab` answers as `d4c2dda` on these lines):

| organism | tree | lists | rate | releases per answer (mean · median) | tie · band (mean) | holds the drawn | first is the drawn | is the tie |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| pig | `d4c2dda` | ids, every size and noise (4,800) | 1.0000 | 13.40 · 11 | 13.40 · 14.96 | 0.956 | 0.097 | 1.000 |
| pig | `next` | ids (4,800) | 1.0000 | 14.96 · 11 | 13.40 · 14.96 | 0.979 | 0.097 | 0.752 |
| mouse | `d4c2dda` | ids (5,437) | 1.0000 | 5.60 · 3 | 5.60 · 15.67 | 0.720 | 0.341 | 1.000 |
| mouse | `next` | ids (5,437) | 1.0000 | 15.67 · 7 | 5.60 · 15.67 | 0.798 | 0.341 | 0.265 |
| mouse | `d4c2dda` | 50 ids, no noise (340) | 1.0000 | 12.99 · 10 | 12.99 · 35.10 | 1.000 | 0.224 | 1.000 |
| mouse | `next` | 50 ids, no noise (340) | 1.0000 | 35.10 · 32 | 12.99 · 35.10 | 1.000 | 0.224 | 0.056 |
| mouse | `d4c2dda` | 5,000 ids, no noise (340) | 1.0000 | 2.15 · 2 | 2.15 · 3.15 | 1.000 | 0.629 | 1.000 |
| mouse | `next` | 5,000 ids, no noise (340) | 1.0000 | 3.15 · 2 | 2.15 · 3.15 | 1.000 | 0.629 | 0.568 |
| human | `d4c2dda` | ids (5,440) | 0.8570 | 8.22 · 3 | 4.58 · 14.68 | 0.784 | 0.451 | 0.670 |
| human | `next` | ids (5,440) | 1.0000 | 14.68 · 4 | 4.58 · 14.68 | 0.814 | 0.438 | 0.349 |
| human | `d4c2dda` | 50 ids, no noise (340) | 0.9441 | 17.62 · 11 | 10.43 · 33.64 | 1.000 | 0.321 | 0.591 |
| human | `next` | 50 ids, no noise (340) | 1.0000 | 33.64 · 40 | 10.43 · 33.64 | 1.000 | 0.321 | 0.053 |
| pig | `d4c2dda` | 500 names (300) | 0.8167 | 1.97 · 1 | 1.83 · 4.33 | 0.857 | 0.723 | 0.800 |
| pig | `next` | 500 names (300) | 0.7833 | 5.46 · 4 | 1.83 · 4.33 | 0.917 | 0.770 | 0.243 |
| mouse | `d4c2dda` | 500 names (340) | 0.0471 | 2.13 · 1 | 1.69 · 2.98 | 0.062 | 0.059 | 0.047 |
| mouse | `next` | 500 names (340) | 0.7588 | 4.51 · 3 | 1.69 · 2.98 | 0.953 | 0.724 | 0.341 |
| human | `d4c2dda` | 500 names (340) | 0.2647 | 1.92 · 1 | 1.44 · 3.11 | 0.303 | 0.238 | 0.235 |
| human | `next` | 500 names (340) | 0.8147 | 3.46 · 2 | 1.44 · 3.11 | 1.000 | 0.862 | 0.315 |

The band answers every release the tie names and adds the releases the documented test cannot tell from the best: for id lists of every size its answer holds the drawn release more often (pig 0.956 to 0.979, mouse 0.720 to 0.798, human 0.784 to 0.814) at the cost of a wider answer, three times wider for mouse and human lists of 50 ids (mean 13.0 to 35.1 and 10.4 to 33.6 releases), little for lists of 5,000 or all ids; the first origin is the lowest release of the tie on every tree (human's differs where the GRCh37 site changed `d4c2dda`'s tie). The first origin is seldom the drawn release for id lists (a release shares most of its genes with its neighbours, and the lowest of them comes first). For names, `next` reads a name at each release in every name database of the graph and is right on most lists both earlier trees missed; it is wrong where the truth's names and its own differ at a release (pig 65, mouse 82, human 63 of the 500-name lists: an answer outside the band of Ensembl's display names and symbol databases; the releases differ where the graph holds names of other databases or of other releases than the truth reads; each line is in `d2/lines.tsv.gz`, its cause not yet read line by line). The full table for every stratum: `price.tsv`.

### D3: marker lists on `d4c2dda`

Runs `<families>/d/runs/d4c2dda_d3/<organism>/` (mouse, human); result files `results/d/d4c2dda_d3/<organism>/report.tsv`, `scores.tsv`, `causes_summary.tsv`, `authority.tsv`. Rate and cluster-bootstrap interval, wrong and undetermined answers (row `*`):

| list | human, from the list's release | human, without a release | mouse, from the list's release | mouse, without a release |
| --- | ---: | ---: | ---: | ---: |
| PanglaoDB | 0.9974 (0.9963–0.9985); 22 / 94 | 0.9960 (0.9942–0.9975); 35 / 2 | 0.9859 (0.9824–0.9892); 123 / 74 | 0.9848 (0.9811–0.9880); 134 / 0 |
| CellMarker 2.0 | 0.9953 (0.9948–0.9958); 1,233 / 100,903 | 0.9871 (0.9861–0.9881); 4,451 / 19,620 | 0.9959 (0.9953–0.9965); 808 / 30,819 | 0.9932 (0.9923–0.9940); 1,427 / 19,736 |
| MSigDB `c8` / `m8` | 0.9945 (0.9937–0.9953); 220 / 542 | 0.9946 (0.9937–0.9953); 219 / 534 | 0.9957 (0.9948–0.9966); 92 / 0 | 0.9953 (0.9943–0.9963); 101 / 0 |

Human's lines are scored with `d3_r3` (rule `par_shared_names`: a marker the X and Y copies of a pseudoautosomal gene share names the X gene, the Y copy apart; 184 lines), where `d4c2dda` returns both copies: those answers are wrong under the rule (cause `rule_decided_after_tree`). The undetermined answers are strings that are no Ensembl display name at the release read (CellMarker's aliases and papers' spellings). Wrong answers by cause (human, mouse): the answered gene carries the symbol in another name source or as a synonym (class e; `name_in_other_source` 2,380 and 1,357, `d3_name_in_other_source` 2,063 and 1,093), read without a release at another release than Ensembl's names (`d3_read_elsewhere`, e) 1,082 and 57, spellings merged (`synonym_spelling_merged`, c) 125 and 135, RFAM labels (`rfam_family_label`, b) 71 and 6, not found (`d3_nothing`, c) 44 and 6, names in a database the truth does not read (d) 32 and 28, part of a name of several genes (`d3_part_of_several`, c) 15 and –, `path_through_resurrection` (e) – and 2, unexplained – and 1. Beside the truth (`authority.tsv`, `best`): on the CellMarker lines Ensembl's names leave open from the list's release, human, IDTrack returns HGNC's gene for 7,713, another gene for 312, nothing for 25.

### D4: mixed lists on `d4c2dda`

Runs `<families>/d/runs/d4c2dda_d4/<organism>/` (all five); result files `results/d/d4c2dda_d4/<organism>/report.tsv`, `scores.tsv`, `causes_summary.tsv` (all but cynomolgus), `batch_vs_single.tsv`, `causes_from_single.tsv`. The items of the lists refused for a blank string count as their documented error (`expected_error`). Rate and cluster-bootstrap interval, wrong answers (row `*`):

| category | pig | mouse | human | rhesus | cynomolgus |
| --- | ---: | ---: | ---: | ---: | ---: |
| `d4_symbol` | 0.8625 (0.8551–0.8698); 230 | 0.8562 (0.8489–0.8634); 2 | 0.8845 (0.8779–0.8911); 7 | 0.8630 (0.8556–0.8703); 175 | 0.8685 (0.8618–0.8753); 0 |
| `d4_id_old` | 0.8540 (0.8463–0.8620); 49 | 0.8214 (0.8133–0.8300); 265 | 0.8589 (0.8515–0.8664); 165 | 0.8508 (0.8434–0.8585); 0 | 0.8459 (0.8383–0.8532); 0 |
| `d4_id_current` | 0.8748 (0.8680–0.8818); 0 | 0.8713 (0.8649–0.8778); 0 | 0.8823 (0.8757–0.8888); 0 | 0.8371 (0.8299–0.8444); 0 | 0.8482 (0.8408–0.8558); 0 |

Since `d4_r3` (a blank is an error of its own item, rule [`missing_values`](../rules.md#missing_values) as built from IDTrack's next version on) every item of a list holding a blank expects its own truth; `d4c2dda` refuses such a list whole (its documented `ValueError`), so those items are its errors (pig 2,292 of `d4_id_current`, 2,380 of `d4_id_old`, 2,328 of `d4_symbol`; 10.8 to 16.3 % of the answers of every category in every organism): the rates of every category but `d4_missing` and `d4_issue85` fall to 0.82 to 0.89 on `d4c2dda` for this reason alone. Without them every category but `d4_symbol` and `d4_id_old` is right on every answer in every organism, as is issue #85's list (human, 6 of 6). The missing values (`d4_missing`) are their expected error where their list holds a blank (pig 856, mouse 898, human 760, rhesus 862, cynomolgus 878 answers) and undetermined otherwise (944, 860, 946, 1,000, 846: `d4c2dda` reads `nan`, `NA`, `None`, `null` as identifiers and answers nothing). Wrong answers by cause: bridges where Ensembl has no successor (`external_bridge`, b) pig 49, mouse 265, human 165; miRBase names not in the graph (`mirbase_not_in_graph`, `d4_mirbase_form`, c) pig 118 + 108, rhesus 84 + 68; a separator variant read as another gene's synonym (`d4_separator_synonym`, e) rhesus 21; RFAM labels (b) human 7; shared names (`support_ranks_shared_name`, b) rhesus 2; spellings (c) pig 2, mouse 2; another name source (e) pig 1; unexplained pig 1.

**A list answers as its items answer alone** (`batch_vs_single.tsv`: every item against its harness line asked alone on the same tree, F0's check run): no item is right alone and not right in the list (the table has no `right_alone_only` row); the items whose outcome differs with the same answer (`outcome_differs_same_answer`, `best`: human 55, mouse 9) are judged by later revisions of the harness's truth in D4 than in the check run.

On `71690ab` (`<families>/d/checks/missing_71690ab_pig.json`, pig): a batch call answers `nan` with `ENSSSCG00000029419.3` and `NA` with `ENSSSCG00000031868.3` (genes with those strings as synonyms), `None` and `null` with nothing, and refuses a list holding `""` or `" "` whole with `MissingValueError`.

## Known limitations

D's rows of the known-limitations table come from its causes (the wrong answers, by `limitations_map_d.tsv`) and from the judge's reasons of the undetermined answers (`limits_d`), one table per registered run of the family, `results/limitations/d_<run>.tsv` (`idtrack-repro known-limitations`), and they are D's rows of `results/limitations/limitations.tsv`. The wrong-answer limitations D adds, with their sizes in the cause tables above: `L-infer-names` (`infer_source` cannot tell a symbol list's release), `L-default-release-names` (a marker read without a release at another release than Ensembl's names). The undetermined answers by the judge's reason, answers per organism:

| limitation | what | pig | mouse | human | rhesus | cynomolgus |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| `T-versionless-releases` | D2 on `71690ab`: versions at releases whose GTF writes none (the truth's) | 65 | 5 | – | – | – |
| `L-marker-not-a-name` | D3: a marker string that is no Ensembl name at the list's release | – | 49,198 | 119,650 | – | – |
| `L-marker-retired` | D3: a marker whose gene Ensembl retired | – | 1,431 | 2,045 | – | – |
| `L-missing-values` | D4: missing-value strings read as identifiers (until the decided rule `missing_values`) | 944 | 860 | 946 | 1,000 | 846 |
| `L-no-chain` | D4: no successor and no assembly chain | 1,968 | 68 | 78 | 1,114 | 1,012 |
| `L-bridge-at-place` | D4: no successor; a gene at the same place (until `bridge_same_place`) | 149 | 1,217 | 1,451 | – | – |
| `L-branch` | D4: answers on branches that left the id (until `main_line_first`) | 132 | 71 | 77 | 14 | 33 |
| `L-shared-names` | D4: a name of several genes, `best` keeps the better-supported | 1 | 8 | 36 | 15 | 2 |
| `L-unplaced-copy` | D4: a copy on a haplotype or patch without a place on the reference | – | – | 2 | – | – |

On `main` (`d_main_d3.tsv`, `d_main_d4.tsv` of `results/limitations/`, the same builder; answers per organism): `L-branch` pig 131, mouse 1,401, human 2,369, rhesus 11, cynomolgus 20; `L-bridge-at-place` pig 188, mouse 1,696, human 1,710; `L-bridges` pig 16, mouse 44, human 42; `L-decided-rules` pig 2; `L-default-release-names` mouse 49, human 713; `L-marker-not-a-name` mouse 49,198, human 119,650; `L-marker-not-found` human 6; `L-marker-retired` mouse 1,532, human 2,236; `L-mirbase` pig 14, rhesus 24; `L-name-several-part` human 28; `L-no-chain` pig 1,478, mouse 60, human 48, rhesus 862, cynomolgus 850; `L-other-name-sources` mouse 308, human 1,105; `L-resurrection` mouse 1; `L-separator-synonym` rhesus 6; `L-shared-names` pig 1, mouse 9, human 63, rhesus 18, cynomolgus 2; `L-spellings` mouse 103, human 125; `L-unexplained` pig 3, mouse 176, human 1,139; `L-unplaced-copy` human 2; `T-name-db-not-read` mouse 18, human 23.

## Reproducing from scratch

From an empty data root, with the configuration naming the trees `d4c2dda` and `71690ab` and their graphs:

1. **Fetch the truth**: the accuracy harness's and A*'s fetches ([A*'s steps](astar.md#reproducing-from-scratch)), then `fetch_exons` for the releases the place reads (above) and 115, `fetch_grch37`, `fetch_d3`; `check_map` at human 75 to 76 and mouse 102 to 103. The accuracy harness's sets are published and F0's check runs exist (`<families>/f0/runs/check_<tree>/<organism>`), as D4 draws its items from those sets and compares with those runs.
2. **Publish the sets**: `gen_d2` (and `--parts more` for `d2_v2`), `gen_d3`, `gen_d4` for their organisms. A rebuild with the current code writes the truth of every revision above; it is compared with the published sets and any difference is published as a revision set (`revise_d2`, `revise_d3`, `revise_d4`), never by rewriting a set.
3. **Run and score**: D3 with F0's runner on `d4c2dda`; D2 and D4 with `run_d` on `d4c2dda` and `71690ab`, scored with every set in publication order. The generators write D's strata only, so a set made from scratch needs no replacement.
4. **Report**: `report_d2`, `report_d3`, `report_d4`.
5. **Classify**: `explain` on the tree, `causes` with D's plugin; `causes_d4_from_single`.
6. **Limitations**: `limits_d --out <tsv>` over the runs of each part and tree.
7. **Results**: `idtrack-repro results` writes `results/d/<run>/<organism>/` once the runs are in `results.toml`.
