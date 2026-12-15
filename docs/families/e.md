# E: robustness, adversarial inputs, metamorphic relations

Family E asks IDTrack what users actually type and how they actually call it: missing values, malformed strings, values of the wrong type, identifiers of another organism, arguments at and beyond their bounds; under budgets; under many configurations of processes, threads, seeds and batches; through relations that must hold between answers; and through the web layer. Its code is `idtrack_reproducibility.families.e`; its data are `<families>/e/` (`queries/<organism>/`, `runs/<tree>/<organism>/`, `runs/<tree>_web/`); the design is in [the methods](../methods.md#e-robustness). It is built on [the common machinery](f0.md).

## What it measures

The specification is the documentation of `71690ab`: the docstrings of `API.convert`, `convert_many`, `infer_source`, `classify` and the other calls, the error hierarchy (rule [`typed_api`](../rules.md#typed_api)) and `HarmonizeFeatures`. An input whose documented outcome is an error is right only with that error class (the line field `expect_error`; on `d4c2dda`, whose errors are Python's built-in classes, the class `71690ab`'s derives from). The expectations of names and identifiers come from Ensembl's tables and the harness's published lines, never from IDTrack. The rate is (right + expected_error) / (right + expected_error + wrong + error); undetermined lines (open: the documentation or the truth leaves them open) are apart, and for them the measure is how many named a gene (`answered`).

## The two judges

Where a rule of IDTrack is decided but not yet built ([rules](../rules.md), status **decided**), every line is scored both ways:

- judge `now`: the documented behaviour of `71690ab`; the base set;
- judge `decided`: the base set with its revision set `<set>_dec`, which holds only the lines whose expectation a decided rule changes.

The decided rules E's lines touch: [`missing_values`](../rules.md#missing_values), [`single_case_symbols`](../rules.md#single_case_symbols), [`no_synonym_target`](../rules.md#no_synonym_target), [`made_unique_copies`](../rules.md#made_unique_copies), [`stray_punctuation`](../rules.md#stray_punctuation), [`unicode_normalised`](../rules.md#unicode_normalised), [`bounded_arguments`](../rules.md#bounded_arguments), [`bare_numbers`](../rules.md#bare_numbers), [`one_case_schemes`](../rules.md#one_case_schemes), [`inference_per_release`](../rules.md#inference_per_release) and [`lrg_answers_gene`](../rules.md#lrg_answers_gene) (the revision set `e8_identity_dec`, human: the 11 lines asked by an LRG gene id at release 58 expect the Ensembl gene that Ensembl's core database of that release links to the LRG record, its xref `ENS_LRG_gene`; `revise_e --revision e8_identity_dec`). The decided rules [`par_y_ids`](../rules.md#par_y_ids) and [`par_shared_names`](../rules.md#par_shared_names) change no line of E (no line is asked by a `_PAR_Y` id, and no line asks a name of the X and Y copies under the view `all`; the hunts' reproducers and the harness's revision sets of judge `rules` measure them), nor does [`inference_distinct_ids`](../rules.md#inference_distinct_ids) (E8's relation `e8_infer_duplicates` expects it under both judges). When a tree builds them, its `decided` rate is the one that must reach the base set's; until then the `decided` judge measures how far the tree is from them.

## E1 to E9

E's lines are asked to and judged at the release of the harness's published sets (`gen_e.release_of`: 115), whose lines give E its expectations; the whole-release lists of E8 (`batch_e`) end at the target release, and the relations and harmonizer checks (`relations_e`, `harm_e`) read the truth at the graph's last release.

- **E1, missing values** (hunt finding IN-1; rule `missing_values`): the spellings the rule names (`nan`, `NA`, `N/A`, `None`, `null` in several letter cases and with white space: strata `*_d52`; `NaT` and `unknown`: `*_d81`), the hunt's further spellings (`<NA>`, `#N/A`, `-`, `.`, `?`, ...: `*_other`) and blanks; alone, with `from_database` named (then they are looked up), in a batch at every position, and the other items of those batches (`e1_batch_neighbour`: they keep their answer). `now`: blanks are refused with `MissingValueError`; the other spellings are open (`71690ab` reads them as names; the ones that name a gene are counted). `decided`: the rule's spellings are refused; the rule as built reads pandas' own list of missing values, so `<NA>`, `#N/A` and `#NA` of `*_other` are refused too (revision set `e1_dec2`, 12 lines per organism: `revise_e --revision e1_dec2`); the other spellings of `*_other` stay open, but for `"None."` (with quotes and a period), which rule `stray_punctuation` reads as `None` and so refuses (`e1_dec3`, 4 lines per organism).
- **E2, malformed strings** (IN-3, IN-4, IN-5, IN-6, IN-8, IN-11): forms of real identifiers of nine kinds (`gen_e.py` takes 400 names, 150 synonyms, 150 versioned and 150 unversioned gene ids, 150 transcript and 150 translation ids, 200 NCBI, 100 RefSeq and 100 UniProt ids) whose plain form `d4c2dda` answers right in the harness's sets (F0's check run), so that a wrong answer of a form is the form's own: white space; zero-width characters and byte-order marks (`now`: the gene or nothing; `decided`: the gene, rule `unicode_normalised`); bidi marks and the soft hyphen; control characters; full-width letters and Unicode dashes (`unicode_normalised`); look-alike letters of other scripts; emoji; quotes and stray punctuation (`decided`: the gene, rule `stray_punctuation`); brackets; inner spaces; database prefixes; make-unique suffixes (never another gene, rule `made_unique_copies`); the graph's internal names (`synonym_id::X`: refused, rule `no_synonym_target`); separators flipped and doubled; the letter case of ids; version forms and versions of 3 to 100,000 digits (rule `bounded_arguments`); the letter case of unversioned transcript ids (rule `one_case_schemes`); NCBI ids with leading zeros, as floats and in scientific notation; injection strings, wildcards, numbers, scripts, strings of 10^3 to 10^6 characters (`decided`: refused). `e2_all`: every display name of one gene at E's release (the harness's published sets': 115) with stray punctuation (`;`, `.`, single quotes; IN-11) and with make-unique suffixes (`-1`, `.1`, `_1`; IN-3), the two classes measured whole. A form that is itself an identifier of another gene in Ensembl's tables (any table, any release, in any case and separator form) is open.
- **E2, mouse case** (`e2_case`, IN-2): every MGI symbol of mouse in capitals and in lower case. `now`: the documented rule (an exact synonym of another gene before a match without letter case); `decided` (rule `single_case_symbols`): the MGI symbol's gene.
- **E3, types**: every non-string as an identifier (`ArgumentTypeError`), `np.str_` (a string), every container of a batch, non-string items, a string given as a batch, an empty batch.
- **E4, another organism**: every current gene id of each of the four other organisms (versioned), 5,000 unversioned ids, 3,000 transcripts, 1,000 translations, 3,000 symbols (judged where this organism's tables give one gene, exactly or by letter case; else open) and 1,500 NCBI gene ids (IN-9; open under both judges: rule `bare_numbers` reads a number in every numeric database, so the share answered is the measure), asked in this organism's graph.
- **E5, arguments at and beyond their bounds**: releases below and above the window, as strings, floats, booleans, NaN, NumPy integers; travel backward; database spellings, unknown databases, the synonym prefix; budgets 0, negative, NaN, infinite, of the wrong type, huge, tiny; switches; `infer_source` modes and switches; the other api calls; `classify`.
- **E6, budgets** (`budget.py`): the 200 slowest single calls of each family's runs (the harness's sets through F0's check run, E's own, and A*'s where its answers exist), each under `budget_states` from 1 to the package's default (read from `idtrack.settings.SearchSettings()`: 10,000,000 at the package the run installs) and, E6's own design of a budget of seconds asked on purpose, `budget_seconds` from 10^-5 to 30. The outcome is one of three: the documented budget error; exactly the unbounded answer; or an answer whose own fields equal the unbounded answer's, whose notes hold the warning `other_reading_not_followed`, and whose `other_readings` differ from the unbounded answer's only by one or more entries of the reason `not_followed`, which name no gene (the answer stands; a reading beside it was not followed within the budget). Every reading it lists as followed is one of the unbounded answer's, equal to it and in its order; every reading of the unbounded answer it does not list so is stood for by a `not_followed` entry (one of the same node and match, or one that lists every release of it); and a `not_followed` entry may stand where the unbounded answer lists no reading: the full search drops a meaning of other releases whose reading answers the answer's own genes, and where the budget stops that reading the package cannot know so and lists it as not followed. Never any other answer. Once a budget of states gives the unbounded answer, every larger one does; once it gives an answer, no larger one gives the error; a reading not followed at one budget is not followed again or listed as the unbounded answer lists it at every larger one. In a batch the stopped item is an item error and the others are answered. Each answer is judged as its canonical form (the result without its explained path, as E7 keeps it) and kept in the lines' record by its digest; each line's row is written as it is asked, and a run that stops goes on where it stopped. E7 asks every call with `budget_seconds` 10^6, so that no answer it compares depends on the clock.
- **E7, determinism and concurrency** (`det.py`): the harness's published sets and E's `convert` lines of E1, E2 and E8, under 21 configurations: hash seeds 0, 1, 2 and random, each in 1, 2 and 8 forked processes over one memory-mapped graph (rule [`process_workers`](../rules.md#process_workers)); 8 threads sharing one `API`; shuffled order; batches of 1, 100 and 10,000 against single calls; duplicates; junk items interleaved; after a call that raised; with `explain`. Every canonical answer (`to_dict()` of one `API.convert` call; on `d4c2dda` the result dicts of `convert_identifier`) must be byte-identical to the reference configuration's. Searches are bounded by states, not seconds, so that no answer depends on timing. A submission is one job (its memory `--mem`, 48 GB by default on a tree of the convert generation) that runs the reference and the configurations asked (`--configs`, else all of them) one after the other and then compares; a run submitted in parts (the reference and the hash seeds, then the others) compares at the end of each part what that part and the parts before it asked (the submissions' records, `e7/logs/bundle_*.sh.json`), so the last part compares all 21. A configuration asked that has no digests (its run failed or did not end) is a row of `e7_report.tsv` with the state `no digests` and a line of the log, and the comparison ends with an error; answers that differ are reported and end it without one.
- **E8, metamorphic relations** (no truth; rule `relation`): identity (every gene id at every release it exists at, to that release; `e8_identity`, exhaustive); the versioned and unversioned forms of 3,000 current ids give one gene; 3,000 unique names and their case variants give one gene; 2,000 identifiers with and without white space; `infer_source` of GTF lists (ids and names; 100 and 2,000) shuffled and with duplicates. With two calls in a row (`relations_e.py`, 3,000 each): composition (R1 -> R2 -> R3 against R1 -> R3, a violation read leg by leg against the history: IDTrack's where the history itself composes); return (an id the history carries unchanged answers itself there and back); final database and back (a gene converted to a database X, and every id it gets read back from X, reaches the gene). And the explained path against Ensembl's tables: every history step of an explained path is an event of the `stable_id_event` of the graph's last release between the releases it names, every bridge an identifier both genes held at its release, the last node the candidate. The harmonizer (`harm_e.py`; human, mouse, pig; three datasets each, made from the truth): every documented refusal raises its class; the union under dataset order and feature order is identical for `merge` "sum" and "flag"; make-unique copies never reach another gene; missing values (`decided`: rule `missing_values`) are left out.
- **E8, one question asked two ways** (`batch_e.py`; no truth; rule `relation`, both views): a batch against single calls (`e8_batch`, rule [`batch_agrees_with_single`](../rules.md#batch_agrees_with_single); the attack finding AT-2) and one release deciding a string's reading (`e8_onerelease`, rule [`one_release_reading`](../rules.md#one_release_reading)); [below](#e8-a-batch-against-single-calls-and-one-release-per-reading).
- **E9, the web layer** (`web_e.py`): IDTrack's web service, served from the same graphs with the IDTrack its lock file pins (`71690ab` when E9 ran), against the package's own answers: per organism 10,000 seeded lines of the harness's sets and 10,000 of E's `convert` lines (and A*'s 1,209 pig lines), as single requests and in batches of 100; every answer must equal `API.convert(...).to_dict()` field for field, every float bit for bit (nothing rounded or reworded); an identifier the service refuses by its documented validation (empty, longer than its limit, control characters) must be refused with `400 invalid_identifier`; and every limit (batch size, identifier length, body and response size, rate) answers its documented status at and beyond its bound. E9 needs IDTrack's web service (the repository github.com/theislab/idtrack-web) installed with the IDTrack it serves. It is not run on `main`: no environment of the web service pinned to the released package (`v0.1.0`, whose `idtrack/` is `main`'s but for the command line) existed when the complete run was made, so the web layer's results are `71690ab`'s (`results/e/71690ab/web/e9_report.tsv`) and the static relations of the modest set on `r2`. The web service pins the released package since its own version 0.1.2 (tag `v0.1.2` of both); E9 has not been run on that pin.
- **hunt_inputs**: the reproducers of the input hunt's findings IN-1 to IN-11 (human, mouse, pig), and IN-7's source inference of the name lists of human 55, 75, 80, 105, 110 and mouse 60, 75, 110 (`e_rule: contains`: the release must be within the answer's band, rule `inference_per_release`).

## E8: a batch against single calls, and one release per reading

Two relations of one question asked two ways, generated from Ensembl's tables only (`batch_e.py`; the display cross-references of every release, `core_display/<R>.tsv.gz`, the core cross-references and synonyms of every release, the GTFs). Every relation line (rule `relation`, `op: equal`, both views) is judged against a reference line of the same set, which is `open` (undetermined by construction: strata `e8_batch_single` and `e8_onerelease_reference`); the decided rules are the judge under `now` and `decided` alike, since `next` documents the copy rule and the reading of `to_release` otherwise but the decisions make the agreement the rule.

**`e8_batch`** (rule [`batch_agrees_with_single`](../rules.md#batch_agrees_with_single)): `convert_many` must answer each item as `convert` answers it alone with the same arguments, but for the copies rule [`made_unique_copies`](../rules.md#made_unique_copies) defines.

- *whole-release lists*: for every release R of the window, the list of every display name of R's genes (sorted), converted as one batch at R (`from_release=R`, `to_release=R`: `e8_batch_release_atR`) and without a release (`e8_batch_release_default`). Every item is Ensembl's display name at R, so none is a copy and every item must agree with its single call. A seeded sample of 1,000 positions per list and mode is asked, and every position whose item is another item of the list followed by `-<digits>`, `.<digits>` or `_<digits>` (the form the copy rule reads: strata `..._suffix`). The lists are published once beside the set (`e8_batch.lists.json.gz`, its sha256 in the manifest); a line names its list (`batch_ref`) and its position (`pos`), and the adapter converts a list once per set of arguments for the lines that follow (`adapter_e`, `batch_ref`).
- *mixed lists* (`e8_batch_mixed`, without a release): ten lists of 400 items per organism, seeded, as a user's list mixes them: display names of the last release (40 %) and of older releases only (20 %), synonyms of the last release (10 %), gene ids with and without version (15 %), repeated items (5 %), and made-unique copies `X-<n>`, `X.<n>`, `X_<n>` of names X of the list (10 %) that no table of the truth store holds at any release (display names, labels of every kept cross-reference database, synonyms, GTF names). A copy's batch answer must be its item X's single answer (`e8_batch_mixed_copy`); every other item's, its own.
- *the attack hunt's lists* (`e8_batch_hunt`): the pairs of finding AT-2 with their arguments (rhesus `mml-mir-129`, `mml-mir-129-2` at 58; mouse `Krtap13`, `Krtap13-1` at 48; human `OCLN`, `OCLN_2` at 61; pig `SLA`, `SLA-10` without a release), both items.

**`e8_onerelease`** (rule [`one_release_reading`](../rules.md#one_release_reading)): `convert(s, to_release=r)` must answer as `convert(s, from_release=r, to_release=r)` for a string that exists at r. The strings are those whose reading changes between r and the last release by Ensembl's own records: a name at r (a display name or a label of a name database of r's core cross-references) that is no name at the last release but a synonym there (`e8_onerelease_name_then_synonym`), and a synonym at r (Ensembl's synonyms of every cross-reference of a name database) that is no name at r but a name at the last release (`e8_onerelease_synonym_then_name`); one release r per string (seeded among the releases where it holds) and up to 3,000 strings per kind (seeded). Without `from_release`, `next` chooses the reading by existence at its last release and reads it at `to_release` (rule [`string_at_release`](../rules.md#string_at_release)).

## Which tree answers what

| part | `d4c2dda` | `71690ab` |
| --- | --- | --- |
| E1 to E4, E5's release and database lines, E8's static and two-call relations, `hunt_inputs` | asked | asked |
| E7 | 17 configurations (no 8-process configuration) | 21 configurations |
| E5's budget, switch and api-call lines, E6, the explained path check, the harmonizer, E9 | not asked (`generations: ["convert"]`: arguments `d4c2dda` does not have) | asked; the reference a later tree is compared with |

Lines whose `generations` leave out a tree's api generation are not asked on it (`run_e.py` counts them). A line of a call a tree's API removed (`classify` and `infer_source` on IDTrack 0.2.0) is asked through the call of that tree that answers what it asks, where there is one (`families/asked.py`): a line of `infer_source` whose only argument is the mode `release` or `assembly`, and whose truth is no error of that call, is asked through `date_list` and read as the releases of the list's range or the range's assembly (the name lists of `hunt_IN-7`, and the two modes of `e5_infer_mode` that a dating has). Every other line of a removed call has a question only that call has (the other modes of `infer_source`, its switch, its documented errors, its relations under `report_only_winner`; `classify`) and is not asked: the runner names each in `answers/skipped_<i>_of_<n>.json`, and the complete record reads their strata as not asked, not as gaps ([a complete run](../iterate.md#a-complete-run---complete)). For everything both trees answer, a later tree is compared with `d4c2dda`; for the rest, with `71690ab`.

## The sets

Per organism (manifests `<families>/e/queries/<organism>/<set>.manifest.json`; `judge` is the judge a set belongs to; a `_dec` or `_dec<k>` set revises its base set for the judge `decided`, an `_r<k>` set for both judges). The judge `now` reads the sets that are no `_dec` set in the order they were published; the judge `decided` reads the same, then the `_dec` sets in the order they were published (`score_e.sets_for`): a revision of the truth is published for both judges (`<set>_r<k>` and the decided judge's line revised alike, `<set>_dec<k>`), so the decided line stays the decided judge's truth even where the `_r<k>` set came after it:

| set | judge | revises | pig | mouse | human | rhesus | cynomolgus | what |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| `e1` | now | – | 930 | 930 | 930 | 930 | 930 | E1 missing values |
| `e1_dec` | decided | `e1` | 212 | 212 | 212 | 212 | 212 | E1 lines the decided rules change |
| `e2` | now | – | 74,025 | 73,462 | 74,351 | 73,848 | 71,329 | E2 malformed strings |
| `e2_dec` | decided | `e2` | 25,136 | 25,170 | 25,366 | 25,022 | 24,124 | E2 lines the decided rules change |
| `e2_all` | now | – | 98,202 | 463,170 | 228,492 | 107,490 | 95,076 | every display name with stray punctuation and make-unique suffixes |
| `e2_all_dec` | decided | `e2_all` | 49,101 | 231,585 | 114,187 | 53,745 | 47,538 | `e2_all` lines the decided rules change |
| `e2_case` | now | – | – | 154,460 | – | – | – | mouse symbols in another case |
| `e2_case_dec` | decided | `e2_case` | – | 145 | – | – | – | `e2_case` lines the decided rules change |
| `e3` | now | – | 75 | 75 | 75 | 75 | 75 | E3 types |
| `e4` | now | – | 292,685 | 250,033 | 241,998 | 292,935 | 289,817 | E4 another organism's identifiers |
| `e5` | now | – | 107 | 107 | 107 | 107 | 107 | E5 arguments |
| `e5_dec` | decided | `e5` | 1 | 1 | 1 | 1 | 1 | the synonym database as a target |
| `e5_r1` | now | `e5` | – | – | – | – | 1 | revision: the relation `e5_database_spelling` assumed the name chosen for E5 is a symbol of the organism's symbol database; for cynomolgus it is not (`USP24` is a UniProt gene name, no VGNC symbol): the relation has no premise and the line is open |
| `e5_r2` | now | `e5`, `e5_r1` | – | – | – | – | 1 | revision: the same line as a plain line (rule `set`, open), since the scorer applies `open` to every rule but `relation` |
| `e8` | now | – | 14,226 | 18,465 | 15,434 | 14,777 | 15,119 | E8 static relations |
| `e8_identity` | now | – | 1,621,150 | 3,157,745 | 4,137,346 | 2,157,903 | 852,259 | every gene id at every release it exists at (GTF), to that release |
| `e8_batch` | now | – | 207,614 | 255,738 | 278,804 | 233,702 | 94,621 | E8: a batch against single calls (whole-release lists of display names, mixed lists, the attack hunt's lists); the lists in `e8_batch.lists.json.gz` |
| `e8_onerelease` | now | – | 2,866 | 8,984 | 8,698 | 2,342 | 202 | E8: `to_release` alone against `from_release` and `to_release` at that release |
| `hunt_inputs` | now | – | 3 | 12 | 23 | – | – | the input hunt's reproducers |
| `hunt_inputs_dec` | decided | `hunt_inputs` | 1 | 8 | 14 | – | – | reproducers the decided rules change |
| `e1_dec2` | decided | `e1`, `e1_dec` | 12 | 12 | 12 | 12 | 12 | pandas' spellings `<NA>`, `#N/A`, `#NA` refused (rule `missing_values` as built) |
| `e1_dec3`, `e2_dec3` | decided | `e1` and its `_dec` sets; `e2` and its `_dec` sets | 4 · – | 4 · 1 | 4 · 1 | 4 · 1 | 4 · 1 | rule `stray_punctuation` as built, composed with the others (`revise_e --revision stray_decided`): `"None."` is a missing value once the period and quotes are cut (`MissingValueError`); a junk string whose cut form is a name (`CLEC1?`, `e2_junk_wild`) expects that name's genes |
| `e8_identity_dec` | decided | `e8_identity` | – | – | 11 | – | – | an LRG gene id answers its gene (rule `lrg_answers_gene`) |
| `e3_dec` | decided | `e3` | 7 | 7 | 7 | 7 | 7 | rule `missing_values` for batches (built in IDTrack's next version after its first round; `revise_e --revision e3_missing_items`): an item of a batch without a value as Python, NumPy and pandas hold it (`None`, a float NaN, `pd.NA`) is that item's `MissingValueError`, the batch goes on |
| `e2_all_dec3`, `e8_batch_dec`, `e8_onerelease_dec` | decided | their base set and its `_dec` sets | 15 · 71 · 8 | – · 22 · 17 | – · 13 · 1 | 37 · 83 · 5 | – | rule [`mirbase_genes`](../rules.md#mirbase_genes) (the harness's revision of that name on the decided judge's lines, `revise_e --revision mirbase_decided`): a miRBase entry of two loci is read through Ensembl's other databases, or is not found |
| `e2_r1`, `e2_all_r1`, `hunt_inputs_r1` | now | their base set | 2,750 · 49,101 · – | 2,750 · 231,585 · – | 2,750 · 114,246 · 3 | 2,750 · 53,745 · – | 2,500 · 47,538 · – | the truth's reach (`e2_names_every_release`): every made-unique line records the releases whose synonyms the truth reads (`names_read_at`); a form Ensembl gives exactly to other genes at a release of the window expects them too (pig 4, mouse 35, human 230, rhesus 2 forms) |
| `e2_dec2`, `e2_all_dec2`, `hunt_inputs_dec2` | decided | their base set and its `_dec` | as `_r1` | as `_r1` | as `_r1` | as `_r1` | as `_r1` | the same revision of the decided judge's lines |
| `e2_case_r1` | now | `e2_case` | – | 9 | – | – | – | revision `e2_case_r1`: the documented rule (an exact name or synonym before a match without letter case) names every gene that carries the form exactly at 115, read from Ensembl's synonyms of every cross-reference (`core_synonyms/115.tsv.gz`) beside BioMart's, the MGI symbol's own gene too (1 `e2_case_upper_competing`, `ESP1`; 8 `e2_case_*_folded` lines no longer open); the decided judge's lines are unchanged (rule `single_case_symbols`: the MGI symbol's gene) |

Each manifest gives the lines per stratum (`counts`); the strata are named `<set>_<form>_<kind of identifier>` (for example `e2_zw_name`: zero-width characters in names; `e2_punct_gv`: stray punctuation on versioned gene ids).

## Truth

Nothing of IDTrack. The made-unique forms are read against every release's names too: the core cross-references and the GTF of each release (revision `e2_names_every_release`, `revise_e.py`); synonyms only where the truth holds them (BioMart's synonym tables, the core synonym extract of 115), recorded on each such line (`names_read_at`). `truth_e.py` reads the one truth store: `Names` (every string the store knows for the organism, as Ensembl's tables write it: the GTF's gene ids and names of every release and every column of every BioMart table of every release the store holds, plus VGNC's own symbols; folded as IDTrack's case and separator steps fold them, to know which strings another gene owns) and `Current` (the genes, transcripts and translations of GTF 115). The bases of E2's forms are the harness's published lines whose plain form `d4c2dda` answers right. E8's explained-path check reads the release-115 `stable_id_event` and BioMart's cross-references; the harmonizer's datasets are built from GTF 115 and BioMart 115. The documentation of `71690ab` decides errors and what is left open.

## Rules

Scoring is F0's scorer under each judge ([scoring and outcomes](f0.md#scoring-and-outcomes)): the harness's rules, `expect_error`, `safe` (a form IDTrack may not read: the gene or nothing is right, another gene wrong), `open` and `relation`; then family E's two rules (`score_e.py`, applied to the lines that carry `e_rule`): `or_error` (an error of the classes named is right as well as the line's rule, for a bound the documentation leaves to the tree, e.g. a 10-digit version or a 1,000-character identifier) and `contains` (the expected values must be among the answer's, e.g. a release within `infer_source`'s band).

The rules of IDTrack the expectations rest on: [`spelling_steps`](../rules.md#spelling_steps), [`names_before_synonyms`](../rules.md#names_before_synonyms), [`string_at_release`](../rules.md#string_at_release), [`accession_version_cut`](../rules.md#accession_version_cut), [`from_database`](../rules.md#from_database), [`unknown_version`](../rules.md#unknown_version), [`version_newer_than_graph`](../rules.md#version_newer_than_graph), [`typed_api`](../rules.md#typed_api), [`harmonize_from_database`](../rules.md#harmonize_from_database), and the decided rules of [The two judges](#the-two-judges).

## Running it

Locations, trees, graphs and the job runner come from the configuration ([running F0](f0.md#running-it)); `<t>` is `d4c2dda` or `71690ab` (or a later tree).

```
# the sets (once per organism; reads only the truth store and the harness's published sets)
python -m idtrack_reproducibility.families.e.gen_e --organism <o> [--sets e1,e2,...] [--dry]
# E8's batch against single calls and one release per reading (reads the display cross-references of every release)
python -m idtrack_reproducibility.families.e.batch_e --organism <o> [--sets e8_batch,e8_onerelease] [--dry]
python -m idtrack_reproducibility.families.e.revise_e --organism <o> --revision e5_r1|e5_r2|e1_dec2|e8_identity_dec|e2_names_every_release|e2_case_r1|stray_decided|e3_missing_items|mirbase_decided [--dry]
# E1 to E5, E8 static: F0's runner with E's adapter, then both judges and E's rules
python -m idtrack_reproducibility.families.e.run_e --organism <o> --clone <source> --graph <graph> \
    --out <families>/e/runs/<t>/<o> --submit 8
python -m idtrack_reproducibility.families.e.score_e --organism <o> --run <families>/e/runs/<t>/<o>
# E7, E8 with two calls and the explained path, E6, the harmonizer (the tree's Python)
<python of the tree> -m idtrack_reproducibility.families.e.det submit --organism <o> --clone <source> --graph <graph> --out <families>/e/runs/<t>/<o> [--configs <c,...>] [--mem <GB>]
<python of the tree> -m idtrack_reproducibility.families.e.det compare --out <families>/e/runs/<t>/<o> [--configs <c,...>]
<python of the tree> -m idtrack_reproducibility.families.e.relations_e submit --organism <o> --clone <source> --graph <graph> --out <families>/e/runs/<t>/<o>
<python of the tree> -m idtrack_reproducibility.families.e.budget submit --organism <o> --clone <source> --graph <graph> \
    --out <families>/e/runs/<t>/<o> --from harness=<families>/f0/runs/check_<t>/<o> --from e=<families>/e/runs/<t>/<o> \
    [--from astar=<families>/astar/runs/<tree>/<o>]
<python of the tree> -m idtrack_reproducibility.families.e.harm_e --organism <o> --clone <source> --graph <graph> --out <families>/e/runs/<t>/<o>
# E9: the web service's own environment (its idtrack is the commit it pins)
<python of the web service> -m idtrack_reproducibility.families.e.web_e --out <families>/e/runs/<t>_web [--n 10000]
# causes, comparison with the reference tree, limitations, the table over trees
python -m idtrack_reproducibility.families.e.causes_e --organism <o> --run <families>/e/runs/<t>/<o>
python -m idtrack_reproducibility.families.compare <families>/e/runs/d4c2dda/<o>/scores_now <families>/e/runs/<t>/<o>/scores_now
python -m idtrack_reproducibility.families.e.limits_e --runs <families>/e/runs/<t>/<o> [...] --out <tsv>
python -m idtrack_reproducibility.families.e.summary_e --trees d4c2dda,71690ab --out <families>/e/e_rates.tsv
```

E6, the explained path, the harmonizer and E9 run only on trees of the `convert` generation. The harmonizer runs in an environment with IDTrack's `harmonize` extra (`anndata` 0.13 or later, which writes and reads the datasets' `.h5ad` files).

## Results

### On v0.2.0

Runs `<families>/e/runs/v0.2.0/<organism>/` (scored into `scores_now/` and `scores_decided/`), the tree `v0.2.0` (IDTrack 0.2.0 at `f37b9dd`: [Trees](../../README.md#trees)) on the graphs of release 115 its own builder made (`[graphs."v0.2.0"]` of `results.toml`): E1 to E5 and E8's static lines under both judges, E7, E8's two calls, E6 and the harmonizer, as on `main`. Not asked: the lines of the calls IDTrack 0.2.0 removed, `infer_source` and `classify`, but those a dating answers ([which tree answers what](#which-tree-answers-what)): 132 lines per organism of the published sets (`e5_classify`, `e5_infer_container`, `e5_infer_mode_invalid`, `e5_infer_nothing`, `e5_infer_switch`, 2 of the 4 of `e5_infer_mode`, `e8_infer_duplicates`, `e8_infer_order`; each named in the run's `answers/skipped_<i>_of_<n>.json`); E9, the web layer, was not run on this tree. Result files `results/e/v0.2.0/<organism>/`. The tree builds the decided rules, so its `decided` rate is the one to read; under `now`, the documented behaviour of `71690ab`, the answers it gives by those rules count wrong or as errors (pig: `long_input_not_refused` 1,057, `internal_name_accepted` 550, `missing_value_not_refused` 229 answers of `now_causes_summary.tsv`, none of them under `decided`). Totals (`e_summary.tsv` per judge; wrong: wrong answers and errors; the one line per organism that timed out stands apart from the rate, in its own column):

| family | organism | n | right | wrong | undetermined | timeout | rate (Wilson 95 %) | `main` |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| e [now] | pig | 2,522,231 | 2,337,496 | 1,888 | 182,846 | 1 | 0.99919 (0.99916–0.99923) | 0.99920 |
| e [now] | mouse | 4,647,771 | 4,386,180 | 2,030 | 259,560 | 1 | 0.99954 (0.99952–0.99956) | 0.99954 |
| e [now] | human | 5,273,628 | 5,001,978 | 1,888 | 269,761 | 1 | 0.99962 (0.99961–0.99964) | 0.99961 |
| e [now] | rhesus | 3,120,021 | 2,916,138 | 1,859 | 202,023 | 1 | 0.99936 (0.99933–0.99939) | 0.99936 |
| e [now] | cynomolgus | 1,514,226 | 1,419,041 | 1,833 | 93,351 | 1 | 0.99871 (0.99865–0.99877) | 0.99871 |
| e [decided] | pig | 2,522,231 | 2,339,346 | 196 | 182,688 | 1 | 0.99992 (0.99990–0.99993) | 0.99992 |
| e [decided] | mouse | 4,647,771 | 4,388,183 | 100 | 259,487 | 1 | 0.99998 (0.99997–0.99998) | 0.99998 |
| e [decided] | human | 5,273,628 | 5,003,840 | 47 | 269,740 | 1 | 0.99999 (0.99999–0.99999) | 0.99998 |
| e [decided] | rhesus | 3,120,021 | 2,918,010 | 164 | 201,846 | 1 | 0.99994 (0.99993–0.99995) | 0.99994 |
| e [decided] | cynomolgus | 1,514,226 | 1,420,835 | 39 | 93,351 | 1 | 0.99997 (0.99996–0.99998) | 0.99997 |

One answer per organism timed out (`e5_budget_tiny`: `NASP` with a budget of 1 state stops with the budget's error after 2 states, which the scorer counts a timeout, apart from the rate; `main` answered it right). The errors under `now` are `main`'s refusals by decided rules, unchanged. Against `main`, line by line (both judges move the same lines): right to wrong pig 16, the relation of a batch and a single call on `BHMT-2` (`e8_batch_release_default_suffix`: in a batch beside `BHMT` it is read as BHMT's copy, alone as the name it is at 67 to 82); human 1 and mouse 1, the string `` `id` `` of `e2_junk_inj` answered with a gene where nothing is expected (the modest set's comparison counts the same two lines); cynomolgus 2, the made-unique forms `SRF.1` and `SRF_1` answered with AGBL4's gene ENSMFAG00000032630, whose synonym at 98 `SRF-1` is (E's causes: `separator_joins_suffix`; `SRF-1` itself is undetermined now); rhesus none. E's causes leave the other moved lines `unexplained`. Wrong to right: human 40 and mouse 2, batch items with a numbered suffix that now agree with their single call (`e8_batch_release_default_suffix`: human 42 wrong on `main`, 2 now). E7: every hash seed, process count, the threads, the shuffled order, the calls after a raise and with `explain` give every answer byte-identical in every organism; the batches of 100 and 10,000 and the lists with duplicates or junk differ on pig 31 to 35 answers, mouse 23, human 22 to 28, rhesus 14 to 18 and cynomolgus 6 (`main`: 18, 14, 9 to 14, 1 and 0), of the kinds `synonym_to_gene` and E2's look-alike, emoji, prefix and inner-space forms (`e7_report.tsv`, `different_by_kind`). E6: harness lines whose answer under a budget breaks E6's rule, each a partial answer, pig 1 and human 6 (`main` none; `e6_report.tsv`). E8's two calls and the explained path (`e8_report.tsv`): compositions refuted pig 5, mouse 1, human 7, rhesus 1 (`main`: 0, 1, 5, 0); returns that do not come back to the id, mouse 2 and human 2 (`main` none); no violation of the round trip through a database (`main`: human 6); candidates in whose explained path the check finds a problem pig 73, mouse 57, human 111, rhesus 33, cynomolgus 1 (`main`: 0, 1, 1, 0, 0). These are counted, not classed by cause on this tree.

The batch copy of `BHMT-2` and the reading of a suffix into another gene's synonym are stated on IDTrack's page of known limitations ([single-cell suffixes](https://idtrack.readthedocs.io/en/stable/limitations.html#limitation-suffix)); how the moves of this release were accepted is rule [`truth_judges`](../rules.md#truth_judges) and [the modest set's comparison](../modest.md#the-tree-v020). E's rows of the known-limitations table on this tree: `results/limitations/e_v0.2.0.tsv`.

### On main

Runs `<families>/e/runs/main/<organism>/`: E1 to E5 and E8's static lines under both judges, E7 (determinism), E8's two calls, E6 (budgets) and the harmonizer, the tree `main` (IDTrack's main `cabfd9a`, whose answers are those of the releases 0.1.2 and 0.1.3: [Trees](../../README.md#trees)), on `r2`'s graph files, which `main`'s own builder rebuilt with the same content digests (`[graphs.main]` of `results.toml`), 2026-11-24; E9 is not run on `main` (above). `main` builds the decided rules, so its `decided` rate is the one to read; under `now`, the documented behaviour of `71690ab`, the about 1,150 answers per organism that `main` refuses by a decided rule (a string beginning with the graph's internal prefix `synonym_id::`, rule `no_synonym_target`: `InvalidArgumentError`) are errors. Result files `results/e/main/<organism>/`. Totals:

| family | organism | n | right | wrong | undetermined | rate (Wilson 95 %) | d4c2dda |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| e [now] | pig | 2,522,363 | 2,337,594 | 1,872 | 182,897 | 0.99920 (0.99916–0.99924) | 0.99972 |
| e [now] | mouse | 4,647,903 | 4,386,261 | 2,031 | 259,611 | 0.99954 (0.99952–0.99956) | 0.99975 |
| e [now] | human | 5,273,760 | 5,002,021 | 1,927 | 269,812 | 0.99961 (0.99960–0.99963) | 0.99986 |
| e [now] | rhesus | 3,120,153 | 2,916,220 | 1,859 | 202,074 | 0.99936 (0.99933–0.99939) | 0.99979 |
| e [now] | cynomolgus | 1,514,358 | 1,419,126 | 1,831 | 93,401 | 0.99871 (0.99865–0.99877) | 0.99959 |
| e [decided] | pig | 2,522,363 | 2,339,444 | 180 | 182,739 | 0.99992 (0.99991–0.99993) | 0.96474 |
| e [decided] | mouse | 4,647,903 | 4,388,264 | 101 | 259,538 | 0.99998 (0.99997–0.99998) | 0.94076 |
| e [decided] | human | 5,273,760 | 5,003,883 | 86 | 269,791 | 0.99998 (0.99998–0.99999) | 0.97372 |
| e [decided] | rhesus | 3,120,153 | 2,918,092 | 164 | 201,897 | 0.99994 (0.99993–0.99995) | 0.97017 |
| e [decided] | cynomolgus | 1,514,358 | 1,420,920 | 37 | 93,401 | 0.99997 (0.99996–0.99998) | 0.94558 |

Against `d4c2dda`: under `decided` no answer went from right to wrong or error in any organism; under `now`, right to error pig 1,143, mouse 1,147, human 1,153, rhesus 1,140, cynomolgus 1,097 (the refusals above). The comparisons stay in the run folders (`<families>/e/runs/main/<organism>/compare_vs_d4c2dda_<judge>.tsv`), not in `results/`: they quote the answers' messages, which `cabfd9a` words with the rounds' internal notes and release 0.1.2 rewords. Every answer of the modest set's lines is identical to `r2`'s stored answers.



### On d4c2dda

Runs `<families>/e/runs/d4c2dda/<organism>/` and `runs/71690ab/<organism>/`, both on the reference graphs, and `runs/71690ab_web/e9/`. Result files per tree and organism: `results/e/<tree>/<organism>/now_report.tsv` and `decided_report.tsv` (F0's `report.tsv` under each judge), `e_summary.tsv` (per judge and stratum: outcomes, rate, Wilson interval, `answered`, `undetermined_answered`), `e7_report.tsv`, `e8_report.tsv`; for `71690ab` also `e6_report.tsv`, `compare_vs_d4c2dda_now.tsv` and `compare_vs_d4c2dda_decided.tsv`; and `results/e/71690ab/web/e9_report.tsv`. No line timed out.

**`d4c2dda` and `71690ab` give the same answers on every line both are asked**, under both judges and in all five organisms, but 32 per organism (`compare_vs_d4c2dda_<judge>.tsv`): the 30 batch lines in NumPy and pandas containers, which `d4c2dda` refuses with its documented `TypeError` and `71690ab` answers right, and the 2 iterables a batch is not documented to take (a generator, a set), refused on `d4c2dda` and open on `71690ab`. No answer moved from right to wrong or to an error.

**Totals** (sums over the strata of `results/e/<tree>/<organism>/e_summary.tsv`; `open named a gene` is `undetermined_answered`):

| tree | judge | organism | lines | right | expected error | wrong | undetermined | error | open, named a gene |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `71690ab` | now | pig | 2,101,403 | 2,086,663 | 158 | 160 | 13,972 | 450 | 3,203 |
| `71690ab` | now | mouse | 4,118,459 | 4,094,593 | 158 | 560 | 22,698 | 450 | 13,956 |
| `71690ab` | now | human | 4,698,756 | 4,686,113 | 158 | 247 | 11,787 | 451 | 2,913 |
| `71690ab` | now | rhesus | 2,648,065 | 2,634,602 | 158 | 141 | 12,714 | 450 | 2,262 |
| `71690ab` | now | cynomolgus | 1,324,712 | 1,311,642 | 158 | 115 | 12,347 | 450 | 1,474 |
| `71690ab` | decided | pig | 2,101,403 | 2,013,875 | 158 | 73,612 | 13,758 | 0 | 3,062 |
| `71690ab` | decided | mouse | 4,118,459 | 3,853,175 | 158 | 242,648 | 22,478 | 0 | 13,837 |
| `71690ab` | decided | human | 4,698,756 | 4,563,847 | 158 | 123,181 | 11,570 | 0 | 2,769 |
| `71690ab` | decided | rhesus | 2,648,065 | 2,556,782 | 158 | 78,624 | 12,501 | 0 | 2,146 |
| `71690ab` | decided | cynomolgus | 1,324,712 | 1,240,981 | 158 | 71,439 | 12,134 | 0 | 1,382 |
| `d4c2dda` | now | pig | 2,101,356 | 2,086,627 | 154 | 160 | 13,965 | 450 | 3,198 |
| `d4c2dda` | now | mouse | 4,118,409 | 4,094,556 | 154 | 558 | 22,691 | 450 | 13,951 |
| `d4c2dda` | now | human | 4,698,704 | 4,686,076 | 154 | 243 | 11,780 | 451 | 2,908 |
| `d4c2dda` | now | rhesus | 2,648,018 | 2,634,566 | 154 | 141 | 12,707 | 450 | 2,257 |
| `d4c2dda` | now | cynomolgus | 1,324,665 | 1,311,606 | 154 | 115 | 12,340 | 450 | 1,470 |
| `d4c2dda` | decided | pig | 2,101,356 | 2,013,839 | 154 | 73,612 | 13,751 | 0 | 3,057 |
| `d4c2dda` | decided | mouse | 4,118,409 | 3,853,138 | 154 | 242,646 | 22,471 | 0 | 13,832 |
| `d4c2dda` | decided | human | 4,698,704 | 4,563,810 | 154 | 123,177 | 11,563 | 0 | 2,764 |
| `d4c2dda` | decided | rhesus | 2,648,018 | 2,556,746 | 154 | 78,624 | 12,494 | 0 | 2,141 |
| `d4c2dda` | decided | cynomolgus | 1,324,665 | 1,240,945 | 154 | 71,439 | 12,127 | 0 | 1,378 |

The errors under `now` are the versions of more than 4,300 digits (Python's `ValueError`, IN-8); under `decided` they count as wrong (the rule `bounded_arguments` refuses them with an input error).

**Per stratum** on `71690ab` (rows of `results/e/71690ab/<organism>/e_summary.tsv`: the rate under `now` · the rate under `decided` (lines); for open lines, how many named a gene). The full table has every stratum; these are the ones that show each form's behaviour:

| group | stratum | pig | mouse | human | rhesus | cynomolgus |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| E1 | `e1_single_blank` | 1.0000 · 1.0000 (9) | 1.0000 · 1.0000 (9) | 1.0000 · 1.0000 (9) | 1.0000 · 1.0000 (9) | 1.0000 · 1.0000 (9) |
| E1 | `e1_batch_blank` | 1.0000 · 1.0000 (27) | 1.0000 · 1.0000 (27) | 1.0000 · 1.0000 (27) | 1.0000 · 1.0000 (27) | 1.0000 · 1.0000 (27) |
| E1 | `e1_single_d52` | open, 29 named a gene · 0.0000 (41) | open, 16 named a gene · 0.0000 (41) | open, 23 named a gene · 0.0000 (41) | open, 23 named a gene · 0.0000 (41) | open, 23 named a gene · 0.0000 (41) |
| E1 | `e1_single_d81` | open, 6 named a gene · 0.0000 (12) | open, 12 named a gene · 0.0000 (12) | open, 12 named a gene · 0.0000 (12) | open, 6 named a gene · 0.0000 (12) | open, 0 named a gene · 0.0000 (12) |
| E1 | `e1_single_other` | open, 1 named a gene · open, 1 named a gene (20) | open, 2 named a gene · open, 2 named a gene (20) | open, 1 named a gene · open, 1 named a gene (20) | open, 1 named a gene · open, 1 named a gene (20) | open, 1 named a gene · open, 1 named a gene (20) |
| E1 | `e1_batch_d52` | open, 87 named a gene · 0.0000 (123) | open, 48 named a gene · 0.0000 (123) | open, 69 named a gene · 0.0000 (123) | open, 69 named a gene · 0.0000 (123) | open, 69 named a gene · 0.0000 (123) |
| E1 | `e1_batch_neighbour` | 1.0000 · 1.0000 (438) | 1.0000 · 1.0000 (438) | 1.0000 · 1.0000 (438) | 1.0000 · 1.0000 (438) | 1.0000 · 1.0000 (438) |
| E1 | `e1_fromdb_d52` | open, 0 named a gene · open, 0 named a gene (82) | open, 0 named a gene · open, 0 named a gene (82) | open, 0 named a gene · open, 0 named a gene (82) | open, 0 named a gene · open, 0 named a gene (82) | open, 0 named a gene · open, 0 named a gene (82) |
| E2 | `e2_ws_name` | 1.0000 · 1.0000 (2,400) | 1.0000 · 1.0000 (2,400) | 1.0000 · 1.0000 (2,400) | 1.0000 · 1.0000 (2,400) | 1.0000 · 1.0000 (2,400) |
| E2 | `e2_idcase_gu` | 1.0000 · 1.0000 (300) | 1.0000 · 1.0000 (300) | 1.0000 · 1.0000 (300) | 1.0000 · 1.0000 (300) | 1.0000 · 1.0000 (300) |
| E2 | `e2_separators_name` | 1.0000 · 1.0000 (9) | 1.0000 · 1.0000 (42) | 1.0000 · 1.0000 (147) | 1.0000 · 1.0000 (48) | 1.0000 · 1.0000 (9) |
| E2 | `e2_zw_name` | 1.0000 · 0.0000 (2,800) | 1.0000 · 0.0000 (2,800) | 1.0000 · 0.0000 (2,800) | 1.0000 · 0.0000 (2,800) | 1.0000 · 0.0000 (2,800) |
| E2 | `e2_bidi_name` | 1.0000 · 1.0000 (2,000) | 1.0000 · 1.0000 (2,000) | 1.0000 · 1.0000 (2,000) | 1.0000 · 1.0000 (2,000) | 1.0000 · 1.0000 (2,000) |
| E2 | `e2_fullwidth_name` | 1.0000 · 0.0000 (400) | 1.0000 · 0.0000 (400) | 1.0000 · 0.0000 (400) | 1.0000 · 0.0000 (400) | 1.0000 · 0.0000 (400) |
| E2 | `e2_dash_name` | 1.0000 · 0.0000 (24) | 1.0000 · 0.0000 (112) | 1.0000 · 0.0000 (392) | 1.0000 · 0.0000 (128) | 1.0000 · 0.0000 (24) |
| E2 | `e2_ctrl_name` | 1.0000 · 1.0000 (2,800) | 1.0000 · 1.0000 (2,800) | 1.0000 · 1.0000 (2,800) | 1.0000 · 1.0000 (2,800) | 1.0000 · 1.0000 (2,800) |
| E2 | `e2_lookalike_name` | 1.0000 · 1.0000 (754) | 1.0000 · 1.0000 (221) | 1.0000 · 1.0000 (769) | 1.0000 · 1.0000 (737) | 1.0000 · 1.0000 (754) |
| E2 | `e2_emoji_name` | 1.0000 · 1.0000 (800) | 1.0000 · 1.0000 (800) | 1.0000 · 1.0000 (800) | 1.0000 · 1.0000 (800) | 1.0000 · 1.0000 (800) |
| E2 | `e2_punct_name` | 1.0000 · 0.0036 (2,800) | 0.9993 · 0.0271 (2,800) | 0.9993 · 0.0646 (2,800) | 1.0000 · 0.0000 (2,800) | 1.0000 · 0.0000 (2,800) |
| E2 | `e2_brackets_name` | 1.0000 · 1.0000 (1,600) | 1.0000 · 1.0000 (1,600) | 1.0000 · 1.0000 (1,600) | 1.0000 · 1.0000 (1,600) | 1.0000 · 1.0000 (1,600) |
| E2 | `e2_innerspace_name` | 1.0000 · 1.0000 (400) | 1.0000 · 1.0000 (400) | 1.0000 · 1.0000 (400) | 1.0000 · 1.0000 (400) | 1.0000 · 1.0000 (400) |
| E2 | `e2_prefix` | 1.0000 · 1.0000 (500) | 1.0000 · 1.0000 (500) | 1.0000 · 1.0000 (500) | 1.0000 · 1.0000 (500) | 1.0000 · 1.0000 (500) |
| E2 | `e2_makeunique_name` | 0.9985 · 0.9985 (2,000) | 1.0000 · 1.0000 (2,000) | 1.0000 · 1.0000 (2,000) | 1.0000 · 1.0000 (2,000) | 1.0000 · 1.0000 (2,000) |
| E2 | `e2_internal_name` | 0.9650 · 0.8950 (400) | 0.9775 · 0.9450 (400) | 0.9850 · 0.9375 (400) | 0.9575 · 0.8150 (400) | 0.9750 · 0.9675 (400) |
| E2 | `e2_internal_syn` | 1.0000 · 0.0000 (150) | 0.9933 · 0.0000 (150) | 1.0000 · 0.0000 (150) | 1.0000 · 0.0000 (150) | 1.0000 · 0.0000 (100) |
| E2 | `e2_longversion` | 0.6250 · 0.2500 (1,200) | 0.6250 · 0.2500 (1,200) | 0.6250 · 0.2500 (1,200) | 0.6250 · 0.2500 (1,200) | 0.6250 · 0.2500 (1,200) |
| E2 | `e2_long` | 1.0000 · 0.2500 (8) | 1.0000 · 0.2500 (8) | 1.0000 · 0.2500 (8) | 1.0000 · 0.2500 (8) | 1.0000 · 0.2500 (8) |
| E2 | `e2_versionform_gv` | 1.0000 · 1.0000 (750) | 1.0000 · 1.0000 (750) | 1.0000 · 1.0000 (750) | 1.0000 · 1.0000 (750) | 1.0000 · 1.0000 (750) |
| E2 | `e2_txcase_tx_unversioned` | 1.0000 · 0.0000 (144) | 1.0000 · 0.0000 (134) | 1.0000 · 0.0000 (156) | 1.0000 · 0.0000 (162) | 1.0000 · 0.0000 (156) |
| E2 | `e2_txcase_tx_versioned` | 1.0000 · 1.0000 (156) | 1.0000 · 1.0000 (166) | 1.0000 · 1.0000 (144) | 1.0000 · 1.0000 (138) | 1.0000 · 1.0000 (144) |
| E2 | `e2_numbers_ncbi` | 1.0000 · 1.0000 (1,600) | 1.0000 · 1.0000 (1,600) | 1.0000 · 1.0000 (1,600) | 1.0000 · 1.0000 (1,600) | 1.0000 · 1.0000 (1,600) |
| E2 | `e2_junk_inj` | 1.0000 · 1.0000 (17) | 1.0000 · 1.0000 (17) | 1.0000 · 1.0000 (17) | 1.0000 · 1.0000 (17) | 1.0000 · 1.0000 (17) |
| E2 | `e2_all_punct` | 0.9995 · 0.0089 (49,101) | 0.9979 · 0.0596 (231,585) | 0.9985 · 0.1396 (114,246) | 1.0000 · 0.0000 (53,745) | 1.0000 · 0.0000 (47,538) |
| E2 | `e2_all_makeunique` | 0.9978 · 0.9978 (49,101) | 0.9999 · 0.9999 (231,585) | 0.9997 · 0.9997 (114,246) | 0.9979 · 0.9979 (53,745) | 0.9979 · 0.9979 (47,538) |
| E2 | `e2_case_upper_alone` | – | 1.0000 · 1.0000 (70,980) | – | – | – |
| E2 | `e2_case_upper_competing` | – | 0.9237 · 0.0000 (131) | – | – | – |
| E2 | `e2_case_lower_competing` | – | 0.8571 · 0.1429 (14) | – | – | – |
| E3 | `e3_single_nonstring` | 1.0000 · 1.0000 (18) | 1.0000 · 1.0000 (18) | 1.0000 · 1.0000 (18) | 1.0000 · 1.0000 (18) | 1.0000 · 1.0000 (18) |
| E3 | `e3_single_npstr` | 1.0000 · 1.0000 (1) | 1.0000 · 1.0000 (1) | 1.0000 · 1.0000 (1) | 1.0000 · 1.0000 (1) | 1.0000 · 1.0000 (1) |
| E3 | `e3_batch_container` | 1.0000 · 1.0000 (40) | 1.0000 · 1.0000 (40) | 1.0000 · 1.0000 (40) | 1.0000 · 1.0000 (40) | 1.0000 · 1.0000 (40) |
| E3 | `e3_batch_nonstring_item` | 1.0000 · 1.0000 (10) | 1.0000 · 1.0000 (10) | 1.0000 · 1.0000 (10) | 1.0000 · 1.0000 (10) | 1.0000 · 1.0000 (10) |
| E3 | `e3_batch_str` | 1.0000 · 1.0000 (1) | 1.0000 · 1.0000 (1) | 1.0000 · 1.0000 (1) | 1.0000 · 1.0000 (1) | 1.0000 · 1.0000 (1) |
| E4 | `e4_gene_versioned` | 1.0000 · 1.0000 (238,685) | 1.0000 · 1.0000 (196,033) | 1.0000 · 1.0000 (187,998) | 1.0000 · 1.0000 (238,935) | 1.0000 · 1.0000 (235,817) |
| E4 | `e4_gene_unversioned` | 1.0000 · 1.0000 (20,000) | 1.0000 · 1.0000 (20,000) | 1.0000 · 1.0000 (20,000) | 1.0000 · 1.0000 (20,000) | 1.0000 · 1.0000 (20,000) |
| E4 | `e4_transcript` | 1.0000 · 1.0000 (12,000) | 1.0000 · 1.0000 (12,000) | 1.0000 · 1.0000 (12,000) | 1.0000 · 1.0000 (12,000) | 1.0000 · 1.0000 (12,000) |
| E4 | `e4_translation` | 1.0000 · 1.0000 (4,000) | 1.0000 · 1.0000 (4,000) | 1.0000 · 1.0000 (4,000) | 1.0000 · 1.0000 (4,000) | 1.0000 · 1.0000 (4,000) |
| E4 | `e4_symbol_exact` | 1.0000 · 1.0000 (4,180) | 0.5000 · 0.5000 (4) | 1.0000 · 1.0000 (6,939) | 1.0000 · 1.0000 (5,346) | 1.0000 · 1.0000 (5,657) |
| E4 | `e4_symbol_case` | 1.0000 · 1.0000 (375) | 1.0000 · 1.0000 (8,363) | 1.0000 · 1.0000 (541) | 1.0000 · 1.0000 (478) | 1.0000 · 1.0000 (502) |
| E4 | `e4_symbol_shared` | open, 2,800 named a gene · open, 2,800 named a gene (2,817) | open, 977 named a gene · open, 977 named a gene (978) | open, 2,003 named a gene · open, 2,003 named a gene (2,003) | open, 1,911 named a gene · open, 1,911 named a gene (1,932) | open, 743 named a gene · open, 743 named a gene (743) |
| E4 | `e4_ncbi_foreign` | open, 0 named a gene · open, 0 named a gene (6,000) | open, 149 named a gene · open, 149 named a gene (6,000) | open, 124 named a gene · open, 124 named a gene (6,000) | open, 0 named a gene · open, 0 named a gene (6,000) | open, 0 named a gene · open, 0 named a gene (6,000) |
| E5 | `e5_release_below` | 1.0000 · 1.0000 (2) | 1.0000 · 1.0000 (2) | 1.0000 · 1.0000 (2) | 1.0000 · 1.0000 (2) | 1.0000 · 1.0000 (2) |
| E5 | `e5_release_str` | 1.0000 · 1.0000 (2) | 1.0000 · 1.0000 (2) | 1.0000 · 1.0000 (2) | 1.0000 · 1.0000 (2) | 1.0000 · 1.0000 (2) |
| E5 | `e5_release_float` | 1.0000 · 1.0000 (3) | 1.0000 · 1.0000 (3) | 1.0000 · 1.0000 (3) | 1.0000 · 1.0000 (3) | 1.0000 · 1.0000 (3) |
| E5 | `e5_database_unknown` | 1.0000 · 1.0000 (6) | 1.0000 · 1.0000 (6) | 1.0000 · 1.0000 (6) | 1.0000 · 1.0000 (6) | 1.0000 · 1.0000 (6) |
| E5 | `e5_database_synonym` | open, 0 named a gene · 0.0000 (1) | open, 0 named a gene · 0.0000 (1) | open, 0 named a gene · 0.0000 (1) | open, 0 named a gene · 0.0000 (1) | open, 0 named a gene · 0.0000 (1) |
| E5 | `e5_budget_invalid` | 1.0000 · 1.0000 (7) | 1.0000 · 1.0000 (7) | 1.0000 · 1.0000 (7) | 1.0000 · 1.0000 (7) | 1.0000 · 1.0000 (7) |
| E5 | `e5_budget_tiny` | 1.0000 · 1.0000 (2) | 1.0000 · 1.0000 (2) | 1.0000 · 1.0000 (2) | 1.0000 · 1.0000 (2) | 1.0000 · 1.0000 (2) |
| E5 | `e5_api_error` | 1.0000 · 1.0000 (9) | 1.0000 · 1.0000 (9) | 1.0000 · 1.0000 (9) | 1.0000 · 1.0000 (9) | 1.0000 · 1.0000 (9) |
| E8 | `e8_identity_versioned_primary` | 1.0000 · 1.0000 (1,144,462) | 1.0000 · 1.0000 (2,120,132) | 1.0000 · 1.0000 (2,428,765) | 1.0000 · 1.0000 (1,298,548) | 1.0000 · 1.0000 (852,259) |
| E8 | `e8_identity_unversioned_primary` | 1.0000 · 1.0000 (476,688) | 1.0000 · 1.0000 (1,024,739) | 1.0000 · 1.0000 (1,494,120) | 1.0000 · 1.0000 (859,355) | – |
| E8 | `e8_identity_versioned_patch` | – | 1.0000 · 1.0000 (12,874) | 1.0000 · 1.0000 (214,461) | – | – |
| E8 | `e8_versioned_pair` | 1.0000 · 1.0000 (6,000) | 1.0000 · 1.0000 (6,000) | 1.0000 · 1.0000 (6,000) | 1.0000 · 1.0000 (6,000) | 1.0000 · 1.0000 (6,000) |
| E8 | `e8_case_pair` | 1.0000 · 1.0000 (4,106) | 1.0000 · 1.0000 (8,345) | 1.0000 · 1.0000 (5,314) | 1.0000 · 1.0000 (4,657) | 1.0000 · 1.0000 (5,599) |
| E8 | `e8_whitespace_pair` | 1.0000 · 1.0000 (4,000) | 1.0000 · 1.0000 (4,000) | 1.0000 · 1.0000 (4,000) | 1.0000 · 1.0000 (4,000) | 1.0000 · 1.0000 (3,400) |
| E8 | `e8_infer_order` | 1.0000 · 1.0000 (96) | 1.0000 · 1.0000 (96) | 1.0000 · 1.0000 (96) | 1.0000 · 1.0000 (96) | 1.0000 · 1.0000 (96) |
| E8 | `e8_infer_duplicates` | 1.0000 · 1.0000 (24) | 0.9583 · 0.9583 (24) | 0.9583 · 0.9583 (24) | 0.9583 · 0.9583 (24) | 1.0000 · 1.0000 (24) |
| hunt | `hunt_IN-1` | open, 1 named a gene · 0.0000 (1) | open, 3 named a gene · 0.0000 (3) | open, 4 named a gene · 0.0000 (4) | – | – |
| hunt | `hunt_IN-2` | 0.0000 · 0.0000 (2) | open, 5 named a gene · 0.0000 (5) | – | – | – |
| hunt | `hunt_IN-3` | – | – | 0.0000 · 0.0000 (3) | – | – |
| hunt | `hunt_IN-7` | – | 0.3333 · 0.3333 (3) | 0.2000 · 0.2000 (5) | – | – |
| hunt | `hunt_IN-8` | – | – | 0.0000 · 0.0000 (1) | – | – |
| hunt | `hunt_IN-11` | – | 0.0000 · 0.0000 (1) | 0.0000 · 0.0000 (1) | – | – |

Read by form: white space, letter case of ids, separators, versioned transcript ids and NCBI numbers are found; zero-width characters, full-width letters, Unicode dashes, stray punctuation and unversioned transcript ids in another letter case never give another gene today (`now` 1.0000, the rule `safe`) and are not yet read as the decided rules read them (`decided`); control characters, bidi marks, look-alikes, emoji, brackets, inner spaces and prefixes are refused or not found, under both judges; the graph's internal names and the stray punctuation and make-unique suffixes over every name are where IDTrack answers another gene today. E3 and E5: every documented error class is raised on `71690ab`. E4: no gene id, transcript or translation of another organism is found in any organism; symbols judged exactly or by case are right but 2 mouse genes whose display name is a projected human HGNC symbol; NCBI ids of another organism are read through numeric ids of other databases in mouse (149 of 6,000) and human (124 of 6,000). E8: identity holds on every line but 11 human LRG ids (the NCBI36 GTFs write `LRG_<n>_g1`, the graph `LRG_<n>_g1.1`: the judge's form); `infer_source` gives the same answer to a shuffled list always, and to a list with repeats in 23 of 24 lists in mouse, human and rhesus. On `d4c2dda` the same table holds but for the lines it is not asked and the 32 lines above (`results/e/d4c2dda/<organism>/e_summary.tsv`).

**E6, budgets** (`results/e/71690ab/<organism>/e6_report.tsv`): 200 lines of each family's runs per organism (the harness's, E's, and A*'s where its answers existed: pig, rhesus, cynomolgus), 2,600 lines; every line under every budget gave either the documented budget error or exactly the unbounded answer: 0 lines with a violation, 0 partial answers, 0 answers changed by a larger budget, 0 other errors, 0 batch violations. The states needed to finish (median, maximum) are in the table, for example the harness's lines of human 1 and 2,000, of rhesus 200 and 5,000.

**E7, determinism** (`results/e/<tree>/<organism>/e7_report.tsv`): `71690ab`, 21 configurations; `d4c2dda`, 17; every canonical answer identical to the reference in every configuration, organism and tree (0 different, 0 missing). Lines per configuration: pig 568,193, mouse 798,614, human 751,798, rhesus 553,623, cynomolgus 381,700.

**E8 with two calls and the explained path** (`results/e/<tree>/<organism>/e8_report.tsv`; the same on both trees but the path, which needs `71690ab`):

| organism | composition: holds / by the history / refuted (of 3,000) | return: holds (of 3,000) | final database and back: holds (of ids) | path: history steps that are events (of steps) | bridge steps held / undetermined | final steps held (of steps) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| pig | 2,798 / 200 / 2 | 3,000 | 2,432 of 2,432 | 7,821 of 7,821 | 27 / 449 | 31 of 31 |
| mouse | 2,916 / 82 / 2 | 3,000 | 2,678 of 2,678 | 12,919 of 12,919 | 70 / 306 | 163 of 163 |
| human | 2,863 / 134 / 3 | 3,000 | 2,057 of 2,057 | 9,515 of 9,515 | 74 / 428 | 17 of 17 |
| rhesus | 2,915 / 83 / 2 | 3,000 | 2,383 of 2,383 | 6,198 of 6,198 | 0 / 322 | 19 of 19 |
| cynomolgus | 2,954 / 46 / 0 | 3,000 | 1,117 of 1,117 | 2,765 of 2,765 | 0 / 190 | 5 of 5 |

A composition that does not hold where the history itself composes (`refuted`, 9 over the five organisms) is a bridge where the history has no successor (rule [`external_bridge`](../rules.md#external_bridge)); the others do not compose because the history does not (splits and merges). In the path check, 40 mouse history steps (session 102 -> 103) carry the GTF's version where Ensembl's event names another (`history_event_versions_differ`; rule [`event_version`](../rules.md#event_version)'s class); no bridge step is contradicted by the tables, and those undetermined are at releases without the table that would decide them. (Bridge steps are the near and far ends of each bridge, as `e8_report.tsv` counts them.)

**The harmonizer** (`<families>/e/runs/71690ab/<organism>/harm/report.tsv`; human, mouse, pig): every documented refusal raised its class (`args`), the union under dataset order and under feature order is identical for `merge` "sum" and "flag" (`order_*`), and make-unique copies never reached another gene (`makeunique_copy`), with no violation in any organism; under `decided`, the missing values not yet left out are the rows `missing_*` with violations (human `NA`, `NaT`, `nan`, `unknown`; mouse `NaT`; pig `NA`, `NaT`, `nan`).

**E9, the web layer** (`results/e/71690ab/web/e9_report.tsv`): every answer equal to the package's, field for field:

| organism | harness lines: equal (asked) | E's lines: equal + refused by validation (asked) | batches of 100: equal | A* lines: equal (asked) |
| --- | ---: | ---: | ---: | ---: |
| pig | 10,000 (10,000) | 9,591 + 409 (10,000) | 2,140 | 1,209 (1,209) |
| mouse | 10,000 (10,000) | 9,733 + 267 (10,000) | 1,879 | – |
| human | 10,000 (10,000) | 9,568 + 432 (10,000) | 1,869 | – |
| rhesus | 10,000 (10,000) | 9,616 + 384 (10,000) | 1,618 | – |
| cynomolgus | 10,000 (10,000) | 9,622 + 378 (10,000) | 482 | – |

Every limit answered its documented status (19 checks, each `ok`): batch size at and beyond its maximum (1,000), identifier length at and beyond its maximum (256), empty and control-character identifiers, body and response beyond their maxima and a small response within, the rate burst accepted, then refused with `Retry-After`, health never rate-limited, an unknown parameter, a release given as a JSON string, an unknown organism, a body that is not JSON, an unknown release and an unknown database.

### E8 on `next`: a batch against single calls, one release per reading

Runs `<families>/e/runs/next/<organism>/` (the tree `next`, IDTrack `4471396`, on its own graphs; only `e8_batch` and `e8_onerelease` asked; scored into `scores_now/`, 2026-11-21); result files `results/e/next/<organism>/now_report.tsv` (scope `sets`). No reference tree was run on these sets; `next` is measured before the fix of its first round. Relation lines, view `best`: rate (wrong of lines), from `now_report.tsv`:

| stratum | pig | mouse | human | rhesus | cynomolgus |
| --- | ---: | ---: | ---: | ---: | ---: |
| `e8_batch_release_atR` | 1.0000 (0 of 59,980) | 1.0000 (0 of 67,981) | 1.0000 (0 of 67,867) | 1.0000 (0 of 67,999) | 1.0000 (0 of 24,997) |
| `e8_batch_release_atR_suffix` | 1.0000 (0 of 260) | 0.9858 (12 of 848) | 0.8837 (831 of 7,147) | 0.4167 (28 of 48) | 1.0000 (0 of 49) |
| `e8_batch_release_default` | 1.0000 (0 of 59,982) | 1.0000 (0 of 67,978) | 1.0000 (0 of 67,868) | 1.0000 (0 of 67,998) | 1.0000 (0 of 24,998) |
| `e8_batch_release_default_suffix` | 0.9000 (26 of 260) | 0.9175 (70 of 848) | 0.5956 (2,890 of 7,147) | 0.5208 (23 of 48) | 0.0408 (47 of 49) |
| `e8_batch_mixed` | 1.0000 (0 of 3,600) | 1.0000 (0 of 3,600) | 1.0000 (0 of 3,600) | 1.0000 (0 of 3,600) | 1.0000 (0 of 3,600) |
| `e8_batch_mixed_copy` | 1.0000 (0 of 399) | 1.0000 (0 of 400) | 1.0000 (0 of 398) | 1.0000 (0 of 398) | 1.0000 (0 of 400) |
| `e8_batch_hunt` | 0.5000 (1 of 2) | 0.5000 (1 of 2) | 0.5000 (1 of 2) | 0.5000 (1 of 2) | – |
| `e8_onerelease_name_then_synonym` | 0.8863 (34 of 299) | 0.9340 (198 of 3,000) | 0.8773 (368 of 3,000) | 0.9052 (31 of 327) | 0.8333 (2 of 12) |
| `e8_onerelease_synonym_then_name` | 0.7637 (268 of 1,134) | 0.9477 (78 of 1,492) | 0.8918 (146 of 1,349) | 0.8223 (150 of 844) | 0.7753 (20 of 89) |

Every disagreement of a batch with its single calls is an item of the copy rule's form, another item of the list with a numbered suffix: the sampled positions without that form, the mixed lists and the made-unique copies of names no table holds agree everywhere. Of the items of that form, which are all Ensembl's display names at the list's release, `next` makes some copies of the other item: read at the release (human 831 lines, rhesus 28, mouse 12) and without a release (human 2,890, cynomolgus 47 of 49: `SNORD115-12` and its siblings at the cynomolgus list, mouse 70, pig 26, rhesus 23), and in the attack hunt's pairs in every organism that has one. These are the attack's counts on the same tree (human 828 and 2,847 lines, rhesus 28 and 23, mouse 11 and 62, pig 26, cynomolgus 47; the lists here hold the core database's display labels of every release). A string whose reading changes between a release and the last one is answered otherwise with `to_release` alone than with `from_release` at that release in 5 to 24 % of the strings drawn, per organism and kind (the table above): the class rule [`one_release_reading`](../rules.md#one_release_reading) decides, which an audit had sized at 0.1 to 0.25 % of random names, the strings this set draws being those whose reading the releases change.

The rows of the known-limitations table these lines fall under until the fix lands (`results/limitations/e_next.tsv`; answers of both views): `L-batch-copies` (the batch made the item a copy: pig 70, mouse 168, human 7,447, rhesus 104, cynomolgus 94; no batch answer differs from its single call otherwise) and `L-one-release-reading` (pig 615, mouse 602, human 1,086, rhesus 363, cynomolgus 45), measured by `limits_outcomes` with E's map (`families/e/limitations_map_outcomes.tsv`).

### Causes

Every wrong answer and error of both judges on both trees has a cause (`causes_e`; `<families>/e/runs/<tree>/<organism>/scores_<judge>/causes_summary.tsv`, no `unexplained` row). Answers on `71690ab`, `now` · `decided`, summed over strata:

| cause | class | rule | pig | mouse | human | rhesus | cynomolgus |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| `long_version_value_error`: a version of more than 4,300 digits raises Python's `ValueError` (IN-8) | a | `bounded_arguments` | 450 · 450 | 450 · 450 | 451 · 451 | 450 · 450 | 450 · 450 |
| `stray_punctuation_artifact_name`: `X;`, `X.`, `'X'` reach another gene through names of Ensembl's tables that carry the same stray character (IN-11) | a | `stray_punctuation` | 27 · 27 | 499 · 499 | 180 · 180 | 0 · 0 | 0 · 0 |
| `separator_joins_suffix`: `X-1`, `X.1`, `X_1` joined by the case or separator step into another gene's name (IN-3) | b | `made_unique_copies` | 89 · 89 | 28 · 28 | 34 · 34 | 93 · 93 | 79 · 79 |
| `internal_name_accepted`: `synonym_id::X` read as an identifier (IN-6) | a | `no_synonym_target` | 14 · 192 | 10 · 172 | 7 · 178 | 17 · 224 | 10 · 113 |
| `synonym_spelling_merged`: the asked string is carried in two letter cases at the release read (Ensembl's synonyms of every cross-reference); the graph keeps one spelling per database and release, so the exact match holds the genes of both cases, or the case step answers where an exact synonym exists | c | `spelling_steps`; `spelling_per_edge` (decided) | 0 · 0 | 13 · 0 | 0 · 0 | 0 · 0 | 0 · 0 |
| `lrg_record_not_its_gene`: an LRG gene id answers the LRG record, not the Ensembl gene it describes | a | `lrg_answers_gene` | 0 · 0 | 0 · 0 | 0 · 11 | 0 · 0 | 0 · 0 |
| `source_inference_reads_names_at_snapshot`: name lists placed at a later release (IN-7) | a | `inference_per_release` | 0 · 0 | 2 · 2 | 4 · 4 | 0 · 0 | 0 · 0 |
| `infer_duplicates_counted`: a list with repeats placed at another release than without them | a | `inference_distinct_ids` | 0 · 0 | 1 · 1 | 1 · 1 | 1 · 1 | 0 · 0 |
| `lowercase_exact_synonym_other_organism`: a lower-case symbol that is exactly another gene's synonym (pig `afp`, `Has2`) | b | – (`single_case_symbols` covers mixed-case organisms only) | 2 · 2 | 0 · 0 | 0 · 0 | 0 · 0 | 0 · 0 |
| `mouse_hgnc_projection`: a mouse gene whose display name is a projected human HGNC symbol | d | – | 0 · 0 | 2 · 2 | 0 · 0 | 0 · 0 | 0 · 0 |
| `nonalnum_name_in_graph`: mouse `_` reaches a gene through an NCBI synonym `.` by the separator step | a | `missing_values` (the graph part) | 0 · 0 | 1 · 1 | 0 · 0 | 0 · 0 | 0 · 0 |
| `missing_value_read_as_name`, `missing_value_not_refused` (IN-1) | a | `missing_values` | 0 · 225 | 0 · 226 | 0 · 228 | 0 · 224 | 0 · 224 |
| `stray_punctuation_not_read` (IN-11) | a | `stray_punctuation` | 0 · 59,128 | 0 · 227,609 | 0 · 108,378 | 0 · 64,245 | 0 · 57,688 |
| `unicode_not_normalised` (IN-4) | a | `unicode_normalised` | 0 · 12,720 | 0 · 12,776 | 0 · 12,964 | 0 · 12,616 | 0 · 12,096 |
| `long_input_not_refused` (IN-8) | a | `bounded_arguments` | 0 · 456 | 0 · 456 | 0 · 456 | 0 · 456 | 0 · 456 |
| `unversioned_tx_case_not_found` (IN-5) | a | `one_case_schemes` | 0 · 306 | 0 · 284 | 0 · 297 | 0 · 296 | 0 · 318 |
| `case_exact_synonym_first` (IN-2) | a | `single_case_symbols` | 0 · 0 | 0 · 150 | 0 · 0 | 0 · 0 | 0 · 0 |
| `synonym_database_offered`: the synonym database accepted as a target | a | `no_synonym_target` | 0 · 1 | 0 · 1 | 0 · 1 | 0 · 1 | 0 · 1 |

Scored again on 2026-11-20 under the judge of today: the suffixed forms that are exactly another gene's name or synonym at a release the truth read only through the revision `e2_names_every_release` are undetermined or right (the cause `suffix_form_is_name_at_unread_release`, 26 · 5 · 10 · 30 · 26 answers before, is gone; a form read through the case or separator step stays `separator_joins_suffix`); the human LRG identity lines are right under `now` (the judge reads LRG ids) and wrong under `decided` (rule `lrg_answers_gene`, not built); mouse's letter-case lines are judged with `e2_case_r1`, their 13 wrong answers the graph's merged spellings; pandas' missing-value spellings (`e1_dec2`) add 12 wrong answers per organism under `decided`. On `d4c2dda` the causes and their counts are the same but `source_inference_reads_names_at_snapshot`, whose lines its api does not have. Every class a cause under `now` is one that a decided rule removes (`infer_duplicates_counted`: rule `inference_distinct_ids`, which the line's relation already expects under both judges, since `71690ab`'s documentation states it); under `decided` the classes a are, by construction, the decided rules not yet built.

## Known limitations

E's rows of [the known-limitations table](../../results/limitations/limitations.tsv), generated by `limits_e` from the `71690ab` runs under the judge `now` (what users get): the causes of the wrong answers and errors, the forms IDTrack does not read (rule `safe`: not found), and the open lines that named a gene. Answers of the strata's answers per organism:

| limitation | what | user action | until | pig | mouse | human | rhesus | cynomolgus |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| `L-internal-names` | `synonym_id::X` and `<id>.Void` are read as identifiers | do not type them | the decided rule `no_synonym_target` | 14 of 400 | 10 of 550 | 7 of 403 | 17 of 400 | 10 of 400 |
| `L-long-inputs` | a version of more than 4,300 digits raises Python's `ValueError` | none needed (no real input) | the decided rule `bounded_arguments` | 450 of 1,200 | 450 of 1,200 | 451 of 1,201 | 450 of 1,200 | 450 of 1,200 |
| `L-make-unique` | `X-1`, `X.1`, `X_1` are read through the case and separator steps as another gene's name | convert the names before making them unique | the decided rule `made_unique_copies` | 89 of 51,851 | 28 of 231,585 | 34 of 114,999 | 93 of 54,495 | 79 of 48,038 |
| `L-stray-punctuation` | `X;`, `X.`, `'X'` match names of Ensembl's tables that carry the same stray character | strip quotes and trailing punctuation | the decided rule `stray_punctuation` | 27 of 50,151 | 499 of 235,436 | 180 of 118,097 | – | – |
| `L-missing-values` | the rule's spellings of a missing value that answer a gene (single calls) | drop missing values before converting | the decided rule `missing_values` | 35 of 53 | 28 of 53 (and 1 of 7: `_`) | 35 of 53 | 29 of 53 | 23 of 53 |
| `L-infer-names` | lists of names placed at a later release | infer the release from Ensembl ids | the decided rule `inference_per_release` | – | 2 of 3 | 4 of 5 | – | – |
| `L-case-synonym` | in organisms whose symbols are written in one case, a symbol typed in another case that is exactly another gene's synonym answers that gene | type symbols as the organism writes them, or pass `from_database` | none | 2 of 2 | – | – | – | – |
| `L-bare-numbers` | an NCBI gene id of another organism answers a gene through numeric ids of other databases | pass `from_database` for NCBI gene ids | none (rule `bare_numbers`: a number is read in every numeric database, each named) | 0 of 6,000 | 149 of 6,000 | 124 of 6,000 | 0 of 6,000 | 0 of 6,000 |
| `L-foreign-symbols` | a symbol of another organism that no table of this organism names answers a gene | convert symbols in their own organism's graph | none (the truth's reach) | 20 of 4,384 | 26 of 2,413 | 2 of 2,509 | 10 of 4,015 | 31 of 4,211 |
| `L-infer-duplicates` | a list with repeated identifiers can be placed at another release than the same list without them | remove repeated identifiers before inferring | the decided rule `inference_distinct_ids` | – | 1 of 24 | 1 of 24 | 1 of 24 | – |
| `L-format-characters` | bidi marks, isolates and soft hyphens: not found | strip format characters | none | 7,750 of 7,750 | 7,750 of 7,750 | 7,750 of 7,750 | 7,750 of 7,750 | 7,500 of 7,500 |
| `L-control-characters` | NUL, escape sequences, other control characters: not found | strip control characters | none | 10,850 of 10,850 | 10,850 of 10,850 | 10,850 of 10,850 | 10,850 of 10,850 | 10,500 of 10,500 |
| `L-lookalikes` | a Cyrillic or Greek look-alike letter: not found | none | none (by design) | 2,624 of 2,624 | 1,985 of 1,985 | 2,599 of 2,599 | 2,593 of 2,593 | 2,539 of 2,539 |
| `L-emoji-brackets` | an emoji, brackets or a space inside: not found | clean the strings | none (by design) | 11,150 of 11,150 | 11,149 of 11,150 | 11,150 of 11,150 | 11,150 of 11,150 | 10,799 of 10,800 |
| `L-prefixes` | `ensembl:ENSG...`, `UniProtKB:P04637`, `RefSeq:NM_...`: not found | strip the prefix | none | 500 of 500 | 500 of 500 | 500 of 500 | 500 of 500 | 500 of 500 |
| `L-number-forms` | `07157`, `7157.0`, `7.157e+03`, `GeneID:7157`: not found | write NCBI ids as integers | none | 1,600 of 1,600 | 1,600 of 1,600 | 1,600 of 1,600 | 1,600 of 1,600 | 1,600 of 1,600 |
| `L-version-forms` | `ENSG...-5`, `ENSG..._5`, `ENSG....v5`: not found | write `<id>.<version>` | none | 450 of 750 | 450 of 750 | 450 of 750 | 450 of 750 | 450 of 750 |
| `L-mouse-hgnc-names` | a mouse gene whose display name is a human HGNC symbol is not found by that name | use the Ensembl id | none (the graph holds no HGNC symbols for mouse) | – | 2 of 4 | – | – | – |
| `L-spellings` | a string carried in two letter cases (mouse `GC` and `gc`): the graph keeps one spelling per database and release, so one case answers the genes of both, or the symbol matched without letter case | type the exact spelling | decided: rule `spelling_per_edge` | – | 13 of 6,143 | – | – | – |

The rows generated from the `d4c2dda` runs are the same, but `L-infer-names`, whose lines `d4c2dda`'s api does not have.

On `main` (`results/limitations/e_main.tsv`, the same builder, judge `now`: the behaviour `71690ab` documents, so the refusals of the decided rules `main` builds count here; answers per organism): `L-bare-numbers` mouse 149, human 123; `L-case-synonym` pig 2; `L-control-characters` pig 1,550, mouse 1,550, human 1,550, rhesus 1,550, cynomolgus 1,500; `L-emoji-brackets` pig 11,150, mouse 11,149, human 11,150, rhesus 11,150, cynomolgus 10,799; `L-foreign-symbols` pig 22, mouse 28, human 2, rhesus 11, cynomolgus 31; `L-internal-names` pig 551, mouse 551, human 554, rhesus 551, cynomolgus 501; `L-long-inputs` pig 1,057, mouse 1,057, human 1,058, rhesus 1,057, cynomolgus 1,057; `L-lookalikes` pig 2,624, mouse 1,985, human 2,599, rhesus 2,593, cynomolgus 2,539; `L-make-unique` pig 4, mouse 3, human 2, rhesus 6, cynomolgus 37; `L-missing-values` pig 229, mouse 230, human 232, rhesus 228, cynomolgus 228; `L-number-forms` pig 1,600, mouse 1,600, human 1,600, rhesus 1,600, cynomolgus 1,600; `L-prefixes` pig 500, mouse 500, human 500, rhesus 500, cynomolgus 500; `L-spellings` mouse 144; `L-stray-punctuation` pig 6, human 18, rhesus 9; `L-version-forms` pig 750, mouse 750, human 750, rhesus 750, cynomolgus 750; `UNMAPPED-unexplained` pig 23, mouse 46, human 63, rhesus 8, cynomolgus 8.

## Reproducing from scratch

From an empty data root, with the configuration naming the trees `d4c2dda` and `71690ab` and their graphs:

1. **Fetch the truth** as the harness does ([F0's steps](f0.md#reproducing-from-scratch): GTFs, core history tables, BioMart tables of every release, VGNC's sets), and **publish the harness's sets**: E2's bases are the harness's published lines.
2. **Run F0's check run** of the harness's sets on each tree (`<families>/f0/runs/check_<tree>/<o>`): E2 takes its bases from the lines `d4c2dda` answers right there, and E6 the slowest of them.
3. **Publish E's sets**: `gen_e --organism <o>` (every set and its `_dec` revision); `revise_e --organism macaca_fascicularis --revision e5_r1`, then `e5_r2`.
4. **Run and score** on both trees: `run_e`, then `score_e` (both judges, E's rules, `e_summary.tsv`).
5. **The other parts**: `det submit` and `det compare` (E7), `relations_e submit` (E8), and on `71690ab` `budget submit` (E6, after A*'s runs if its lines are to be included), `harm_e` (human, mouse, pig) and `web_e` in the web service's environment (E9).
6. **Classify**: `causes_e` on every run; **compare** each `71690ab` run with `d4c2dda`'s (`compare_vs_d4c2dda_<judge>.tsv`, under both judges).
7. **Limitations**: `limits_e --runs <families>/e/runs/71690ab/<o> ... --out <tsv>` (and the same for `d4c2dda`).
8. **Results**: `idtrack-repro results` writes `results/e/<tree>/<organism>/` and `results/e/71690ab/web/`, the known-limitations table, the index and the provenance.
