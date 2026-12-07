# The paper's numbers, tables and figures

The paper on IDTrack is written in its own repository (the manuscript: Springer Nature's `sn-jnl` class; three documents, the main text, the Extended Data and the Supplementary Information). Everything in it that comes from a result is made here, from the results this repository stores, so that a reader of the paper finds in one public place the code that regenerates every number, table and figure. Code: `idtrack_reproducibility.paper` (`idtrack-repro paper`).

Three rules hold the machinery together:

- **No number of the paper is typed by hand.** Each is registered once with the file it is read from, written into the manuscript's `generated/` and printed there as `\val{key}`; the manuscript's checks fail on a digit of the prose that is not a `\val{}` or an allowed name, and on a value whose file has changed since it was written.
- **One command rebuilds everything and checks it**: `make` in the manuscript (below, [The one command](#the-one-command)).
- **Every figure is drawn in one visual language at the size it is printed**: one style module, one vocabulary of drawings and one short list of forms of a panel, figures placed by hand in inches and included in the paper without scaling.

## The one command

In the manuscript's folder, with this repository checked out beside it and its paper environment ([Environment](#environment)):

```
make PYTHON=<prefix>/bin/python                 # figures, numbers, tables, the three PDFs, every check
make PYTHON=<prefix>/bin/python REPRO=<checkout> DATA=<data root>   # another checkout; a data root for values read from it
```

`make` runs, in order: `idtrack-repro paper figures --to figures` (each figure as PDF and PNG), `idtrack-repro paper values --to .` (the numbers and the tables' rows into `generated/`), the three PDFs, and the checks ([Checks](#checks)). The commands of this repository on their own:

| command | what it writes |
| --- | --- |
| `idtrack-repro paper figures [--only <name>] --to <folder>` | `<name>.pdf` (vector, what the paper includes) and `<name>.png` (300 dpi) of every figure, or of the ones named |
| `idtrack-repro paper values --to <manuscript>` | `<manuscript>/generated/values.tex`, `values.json`, one `<table>.tex` per table and `tables.json` |
| `idtrack-repro paper all <manuscript>` | both: the figures into `<manuscript>/figures/` |
| `idtrack-repro paper check <manuscript>` | nothing: checks the declarations against their rule and the stored list, and compares the written numbers and tables with their files (exit 1 on a problem) |
| `idtrack-repro paper list` | `results/paper/stated.tsv`, the list of stated numbers, and prints its SHA-256 ([The list of stated numbers](#the-list-of-stated-numbers)) |
| `idtrack-repro paper halves` | `results/paper/halves.tsv`, the halves of every accuracy side by side |
| `idtrack-repro paper scorecard` | `results/paper/scorecard.tsv`, the scorecard |
| `idtrack-repro paper cases --graph <graph file> [--figure <figure>]` | `paper/cases_<figure>.json`: the real cases the figures' illustrations draw, read again from the data root and the graph ([The stored cases](#the-stored-cases)) |

Each takes `--data <root>`; without it, the configuration's data root is used where that folder exists ([README](../README.md#configuration)). A number read from the data root cannot be written or checked without it.

## Numbers

Every number the paper states is declared once, before any outcome of IDTrack on a held-out unit is read ([The list of stated numbers](#the-list-of-stated-numbers)): the modules of `paper/keys/` declare them, one module per part of the paper, through `paper/numbers.py` (`Declare`, `declarations`), and `numbers.registry` reads every declared number whose file exists into a registry (`paper/values.py`, `Registry`). A number whose table is awaited registers nothing ([Sources](#sources)). A value is:

| field | what |
| --- | --- |
| key | dotted, lower case (`draft.distance.oldest.range`): what the manuscript writes in `\val{}` |
| raw | the number as its file holds it (a list for a range or an interval) |
| text | the number as LaTeX prints it (`56--92\%`), and `plain` as a figure's words print it (`56–92%`) |
| file, root | the file, relative to this repository (`root` "repository") or to the data root ("data"); a machine path (absolute, under a home, climbing out with `..`) is refused |
| path | where in the file. For a table: the rows (`where`: per column a value, any of a list of values, `{"not": ...}`, or a comparison of the number in the cell, `{"at_least": x}`, `{"at_most": x}`, `{"above": x}`, `{"below": x}`; each must hold), the `column` (or several; a name ending `:low` or `:high` reads one bound of an interval a table stores in one cell, as `low-high` or `(low, high)`) and a reduction (`min`, `max`, `sum`, `mean`, `median`, `count`, `distinct`, `range`; none: exactly one row), `divide_by` (a sum over the rows divided by another's), `combine` (the columns made one number: their `sum`, the first less the others, `difference`, the sum of all but the last over the last, `ratio`, and 1 less that, `rest`; with `per_row` in each row before the reduction), `other` (the same path read in another row and combined with it), `scale` (a factor at the end), `turned` (an estimate with its interval read the other way round: a difference B less A stated as A less B) and `beside` (the same columns of another row appended: the count of both halves beside one of the held-out half). For JSON: a list of keys, indices, `{field: value}` (the one element of a list whose field holds the value) and `#` (the number of elements), or several such paths, in order or combined (`{"keys": [...], "combine": ...}`). A constant of this repository's code is read the same way from its module, by its name (an assignment of a literal, read from the text) |
| sha256 | of the file, when the value was read |
| note | the kind of number, in words (a count, a share as a percentage, a range, ...) |
| format | how the raw number became the text, stored so that a check can format it again |

A key is registered once: a second registration under the same key is refused. The registry writes `values.tex` (one `\setval{key}{text}` line per key, sorted) and `values.json` (each key with every field above).

### Formats

| format | prints | example |
| --- | --- | --- |
| `count()` | a whole number, thousands grouped | `1,173`; `999` |
| `number(decimals, bound)` | a decimal number | `0.77`, `$-$0.04` |
| `percent(decimals, bound)` | a share between 0 and 1, as a percentage | `56.4\%` |
| `points(decimals, bound)` | a difference of two shares in percentage points: the number times 100, without a unit (the sentence says "points") | `4.2` |
| `ratio(decimals, bound, style)` | a ratio: `fold` (`2.5-fold`), `times` (`2.5$\times$`), `bare` | `2.5-fold` |
| `span(inner)` | a range [low, high], the unit once at its end; of words, "a to b" (a complement or a reciprocal turns the ends around) | `56--92\%`, `1,173--12,379`, `seven to nine` |
| `interval(inner, label)` | an estimate with its interval [estimate, low, high] | `91.0\% (95\% CI 90.2--91.6\%)` |
| `held(inner, label)` | a number of the held-out half by the small rule: from [estimate, low, high, judged units, k, n, k of both halves, n of both halves], the interval where the judged units of the held-out half are 30 or more (`values.SMALL`), else "k of n" with the count of both halves beside it and no rate; a difference ([estimate, low, high, judged units]) is not printed under 30 | `50.0\% (95\% CI 40.0--60.0\%)`; `6 of 12 (both halves: 20 of 30)` |
| `word(style, scale, bound)` | a whole number in words (one to twenty; a larger one in digits), from the number, its reciprocal (`reciprocal`: a share of 0.2 is `five`, as in "one in five"), its complement (`complement`) or as an ordinal (`ordinal`: `fifth`), times `scale`; of the held-out half it reads [number, judged units] and refuses under 30 | `five`; `three` |

The separator of thousands is one setting (`values.THOUSANDS`, a comma, as the journal prints thousands; a thin space is `"\\,"`), and so is the smallest number it groups (`values.GROUP_FROM`, 1,000).

### Rounding

Rounding is done on the decimal form of a number (`0.565` is `0.57` to two places, not `0.56` from its binary form), half up. A value stated as a bound is rounded so that the printed statement stays true: an "at most" value (`bound="at_most"`) is rounded up, an "at least" value (`bound="at_least"`) down. A range and an interval are rounded outwards (the lower end down, the upper up), so that the printed range holds the measured one. A share below 1 is never printed as 100 %, nor one above 0 as 0 %: it is rounded down from just below 1 and up from just above 0. A raw number is only as precise as its file: a table that stores a rate to four places gives the rate to four places.

## The list of stated numbers

Each experiment that judges IDTrack splits its units into an open and a sealed half, and IDTrack's outcomes on the sealed half stay in unpublished files until the fold is opened, once ([the fold](fold.md)). What the paper states, on which half and against what, is fixed before that: every number is declared (`paper/stated.py`, `Stated`) with

| field | what |
| --- | --- |
| key | the number's key |
| file, path | the file and the selection in it, as a value's ([Numbers](#numbers)); a file of the sealed half is named by its path once the fold is opened, `results/experiments/sealed/<experiment>/<path>` |
| format | its format; a rate of the sealed half is a `held` number (or a `word` that reads its judged units) |
| half | `sealed`, `open`, `both`, or `none` where the number reads no fold |
| kind | what the number is (`stated.KINDS`), and so which halves it may read: an accuracy of IDTrack, or of a route the authors composed (one that draws its answers from more than one source, tried in turn or one per kind of token), the sealed half; a route compared with it in the same sentence, panel or row (`comparator`), the same sealed units; another route stated alone (`alone`), both halves; a number with no answer of IDTrack (`no_idtrack`), both halves or none; IDTrack as the instrument (`instrument`), both halves from a file its experiment declares an instrument's measure (`INSTRUMENT`); a case, the open half, a count; a rule adopted by a contest, the sealed half; an experiment with no sealed counterpart (`no_sealed`) and a number whose held-out units were seen (`spent`), the open half, a count; the organisms on which nothing was developed, every unit held out; a constant of the design (`design`); a count over the list's own numbers once the fold is opened (`summary`: [The halves side by side](#the-halves-side-by-side), [The scorecard](#the-scorecard)) |
| unit | the unit of its experiment's fold, as [the fold's document](fold.md#the-unit-of-each-experiment) gives it (`stated.UNITS`; a test holds the two equal) |
| paired | the keys stated in the same sentence, panel or row whose comparison with it is drawn on the same units |
| judged | the column that gives the judged units of the fold where a rate is stated |

One rule decides what a declaration may say (`stated.problems`), and `paper check` applies it to every key; nothing is decided per key that it decides:

- the kind allows the half;
- a number whose kind rests on IDTrack's answers (an accuracy, a contest's rule, the held-out organisms) reads the file its experiment declares sealed (`SEALED`); a comparator reads the sealed twin, or the published member of a declared twin pair, which holds the sealed rows of the routes without IDTrack; a file of the sealed half is read by no other kind;
- a number of a file written by a step that reads IDTrack's answers, itself or through a step it waits for (`spine.reads_package`), is of a kind that allows a published file (a route alone, no answer of IDTrack, the instrument, a case, no sealed counterpart, seen units, a comparator of a twin pair); a file written by no such step holds no number that rests on IDTrack; a file no step declares is refused;
- a number of the kind instrument reads a file declared an instrument's measure;
- the filter selects the half the number declares: the value of its column `fold`, `half` or `scope`, or the step of its JSON path that names the half (on both halves, a number that does not rest on IDTrack may read a scope of every unit, `all` or `every_unit`); a number that rests on IDTrack names its half; a number that reads no half selects none;
- a rate of the sealed half names the column of its judged units and is printed by the small rule; a case, a number with no sealed counterpart and one whose held-out units were seen are counts, never rates;
- a comparator names the keys it is compared with, and a comparison is drawn on one experiment's fold and one half.

**The list** is one row per declared number (`stated.LIST_COLUMNS`: key, file, filter, column, reduction, half, kind, unit, paired keys, judged-units column, format, the point of [the fold's rule](fold.md#which-half-each-stated-number-reads) that allows its half, and for a constant of the design the constant it reads, whole), sorted by key, written by

```
idtrack-repro paper list            # results/paper/stated.tsv, and its SHA-256
```

into `results/paper/stated.tsv`, with its SHA-256 printed and logged in [the fold's log](../results/experiments/fold_log.tsv) before the opening. The same declarations give the same text, byte for byte. `paper check` names every key declared and not on the stored list, on the list and no longer declared, or declared otherwise than the list says. A file is named in the list by its symbolic path (`{label}`, the label of IDTrack's version, unfilled), so that the list names the same rows before and after the run. A number that is not on the list enters the paper only as an analysis made after the opening, in a table of its own.

To read the list: a row's `file` and `filter` name the rows; `column` and `reduce` the number made of them (a held number reads its estimate, interval and judged units, and `beside` names the row of both halves whose count stands beside it); `half` and `kind` say which half of which units it rests on and why (`clause`, the point of the fold's rule); `paired` names the numbers it is compared with on the same units; `format` how it is printed.

### The halves side by side

For every accuracy of IDTrack of the list (an accuracy, or a rule adopted by a contest, printed as a held number), `idtrack-repro paper halves` reads the open half from the published file of the twin pair and both halves and the sealed half from the sealed twin, each by the list's own path with its half set (`paper/halves.py`), and writes `results/paper/halves.tsv`: each half's estimate, interval and judged units, and sealed minus open with its 95 % interval. The interval of the difference comes from the two halves' own intervals, by the method of variance estimates recovered from them (Newcombe 1998; Zou and Donner 2008), which holds because the two halves are disjoint sets of units, so that their estimates are independent; it needs no outcome beyond the two summaries. A row whose interval excludes zero is marked; the paper counts such rows (`halves.differ`) beside the one in twenty expected by chance (`halves.expected`), and no test between the halves decides anything. Under 30 judged units of a half a cell gives the units alone, and the row no difference. The Extended Data's table of the halves (`generated/halves.tex`) and its figure (`ed_halves`: a paired slope from each accuracy's open half to its sealed half, in ink where the difference excludes zero) are read from that file; before the opening the sealed half is awaited, and the figure is its frame.

### The scorecard

The scorecard (Extended Data Table 1; `paper/scorecard.py`) sets one call against the careful route for each kind of identifier. Its constants are one constant of the paper's code, `paper/design.py`'s `SCORECARD`, fixed before the opening and printed whole by the list:

- **the margin**, `margin_points`: two percentage points. Two routes are said to do equally well on a kind when the lower end of the 95 % interval of IDTrack's share less the careful route's, paired on the same sealed units, is at or above minus the margin;
- **the rows**: one per kind of identifier, each with the experiment and the real table it is measured in, the careful route fixed for that kind in words (the comparator), and the keys of the list that give IDTrack's share on the sealed half, the careful route's share on the same units and their paired difference with its interval. They are, kind against careful route: Ensembl gene ids within one assembly, and across a change of assembly, against Ensembl's record walked through its tiers given the release (recount); retired gene ids against Ensembl's history service asked once and followed to its end (tools); NCBI gene ids, and UniProt accessions of unreviewed entries, against the table of the identifier's own release, then Ensembl's record (connected); symbols the nomenclature committee knows against the committee's own table (authority_record); names of a date in association papers against the authors' recipe of five sources (uc_gwas), and in primer papers against the newest archived table (uc_lncrna); the symbols of a count table deposited without ids against the archived table of the release the deposit is dated to (uc_lists); names that only one database used, with no careful route;
- **the columns** of the table: the kind; the careful route; IDTrack's share with its interval; the careful route's share with its interval; the difference (IDTrack less the careful route) with its interval; the verdict;
- **the verdicts**, from the difference alone: *ahead*, its lower end above zero; *within* the margin, its lower end at or above minus the margin and not above zero; *between*, its lower end below minus the margin and its upper end at or above it (neither shown); *behind*, its upper end below minus the margin; *few*, under 30 judged units of the sealed half in the cell, where no verdict is given and the counts, k of n with both halves beside, are printed; *none*, a kind with no careful route. A kind whose careful route has no paired difference on the list (the count tables of symbols, under 30 judged units of the sealed half) has the verdict *few* where its judged units are under 30 and none otherwise, and its two shares stand side by side.

`idtrack-repro paper scorecard` writes the scorecard into `results/paper/scorecard.tsv` once the fold is opened (before that its sealed cells are empty); the table and the keys `scorecard.*` read that file. The display of real tasks counts its tasks from `design.TASKS`.

## Tables

A table of the paper is a LaTeX `tabular` whose head, rules and legend stand in the manuscript and whose rows are generated (`paper/tables.py`): a `Table` names its columns (a field of the records and a format of [Numbers](#formats) for a number, a function for LaTeX of its own, or nothing for words, which are escaped) and the file its records are read from. `paper values` writes the rows into `generated/<name>.tex` and the table, with its file's sha256, into `generated/tables.json`; the manuscript reads the rows with `\idtrows{<name>}`. The table of the halves and the scorecard are written once their files exist ([The halves side by side](#the-halves-side-by-side), [The scorecard](#the-scorecard)).

## Sources

A figure, a number or a table of the paper names an experiment's table by the path it has once it is published, `results/experiments/<experiment>/<path>` ([Reproducing the paper](reproduce.md): `idtrack-repro experiments publish` copies each experiment's headline tables there). `paper/sources.py` reads it:

- `sources.locate(path, repository, data)` gives the repository's own file where the table is published; else its source in the data root, `<data>/experiments/<experiment>/<path>`, and only where the experiment declares that path in its `PUBLISH` (`experiments/<experiment>/steps.py`) or `sources.UNDECLARED` holds it. Publication therefore changes no code of the paper: the same path is read from the repository from then on.
- `{label}` in a path stands for the label of IDTrack's version that the experiment's tables carry (`sources.label`): once the experiment is published, the one its rows of `results/experiments/provenance.tsv` name (column `idtrack`); before that, the label of its stored tables in the data root (`sources.LABELS`), the one place that changes when an experiment is run again on another version and read before it is published. A value named by the label inside a table takes the same label: Figure 2 reads IDTrack's row of the recount's scores as the route `idtrack_<label>`.
- A file an experiment declares sealed (`SEALED`: IDTrack's outcomes on the units held out) is named by the path it has once the fold is opened, `results/experiments/sealed/<experiment>/<path>` (`sources.SEALED_PREFIX`), and read from the repository alone: before the opening it is awaited, and the figure draws the published half without it. Figure 1 reads IDTrack's dating of each pilot list so: `survey/records/series_datings_<organism>.jsonl`, the lists of the series not held out, then its twin `series_datings_<organism>_sealed.jsonl`, the lists of the series held out, once the fold is opened.
- `sources.UNDECLARED` lists the tables a figure reads that their experiment does not declare yet, each with what the figure needs it for. Each is to join its experiment's `PUBLISH` or to be replaced by a headline table that holds the same rows.
- A table that is neither published nor in the data root is awaited (`sources.Awaited`): its numbers are not registered, a title is then its sentence without the number (`draw.words`, `bare`), and its panel is drawn as its frame with the note "awaiting: <what>". A field that a stored file does not hold yet (a file written before the field was), a column that a table does not hold yet and that its reader selects rows by (a summary written before its halves), or a row that a stored table does not hold yet (a table published before the step that writes the row), is awaited the same way: its number is not registered and its panel is drawn as its frame. A figure never draws a point it did not read.

`sources.table`, `sources.read_json` and `sources.jsonl` read a located file; a number of a figure is declared and registered as any other (`numbers.declarations`), so that a panel's words and the paper's prose read the same value.

## The stored cases

An illustration of the paper draws real things: rows of two deposited gene lists, a gene id's lane through Ensembl's releases with what a reading passes on the way, an identifier of another database read to its gene, gene models at two releases with the molecules of one library counted on them. `paper/cases.py` reads them once and stores them in one file per figure beside it, `paper/cases_<figure>.json`; a figure reads its own file alone (`cases.load("fig1")`), so that it draws without the data root and without a graph, and never draws an identifier, a name, a release, a year or a count that the file does not hold. Where the file is missing an illustration says "awaiting".

Every file opens with `made_with` (IDTrack's version; the graph's file, organism, releases and content digest) and `chosen` (what was chosen by hand, in words), and each of its parts names the files it was read from (`read_from`). What is chosen by hand is named in `cases.py` and nowhere else: the series and the gene Figure 1 opens on with the window of rows around it and the rows its lanes follow (`cases.FIG1`), the three genes of Figure 2 (`cases.FIG2`), the gene id of Figure 4 (`cases.FIG4`). **A case of the sealed half of the development data is refused**: the fold of a case is the one of the experiment it is read from (`recount`'s classes, `connected`'s units), and a gene id whose lane Figure 1 follows is of the open half by the fold of the experiment `record` (`cases.FOLD`). The instance's own gene is not a choice of the illustration (it is the series' gene the paper opens on); where it is of the sealed half the file lists it under `sealed_shown`.

| file | what it holds | read from |
| --- | --- | --- |
| `cases_fig1.json` | `page`: two samples of one public series whose gene lists are of two releases: the rows of the older list around the gene and the same genes' rows of the newer one with their line numbers; how each row joins by gene id and by name (meets, lost, meets another gene's row); the same over the two whole lists; what reading every row of the older list at its list's release makes of the rows without a partner by gene id; of all its rows read there and asked at the newer list's release, how many arrive on their own gene id where the newer list holds it, how many on another row, and how many are not judged because the newer list does not hold their id (the rows' own gene ids are the only truth these two lists hold); each list's gene ids not found at every release of the shelf. `groups`, `threads`: the groups of lanes, each one thing that happens to a row (one gene under two names; one name on two genes; an id retired whose name goes on under a new id; an id that ends), with every reading's path and each gene id's versions and names by release, and how many rows of the list are of its kind. `crossings`: an identifier of another database that Ensembl attached to a gene at earlier releases and that no table of the release asked holds, read to its gene; it is not named in the code: it is the unit that a stated rule picks from the experiment's tables. `record`: the first answer with the gene, a transcript and a protein of it in Ensembl and in another database | the experiment `survey` (`records/summary_dating.json`, `records/series_datings_<organism>.jsonl`, `records/stated.jsonl`, the two stored lists under `raw/`); `record` (the fold of a gene id); `connected` (its census and its scored units); the graph, through IDTrack |
| `cases_fig2.json` | `loci`: three gene models at two releases of one assembly (exons merged over the gene's transcripts), the library's molecules on each, the genes of the later release that take them, the transcripts each holds, and each route's verdict on those molecules | the experiment `recount`: the truth folder of the pair whose scores the figure's panels read (the pilot's library, rule `exon50`, release 93 against the target release: `truth/pbmc_1k_v3/exon50/93_<target>/`): its truth table, its classes and the routes' gene tables, IDTrack's under the label of its version (`genes_idtrack_<label>.tsv`); the releases' gene, exon and transcript tables |
| `cases_fig4.json` | `statements`: for one old gene id asked at a later release, the four kinds of statement an answer can rest on: Ensembl's gene record (the recorded steps), the genes that hold the old gene's transcripts, the gene at its place (the bases of the old gene it covers), the records of other databases that were its own | the graph, through IDTrack without inferred links; the releases' transcript and gene tables of `recount` |

`idtrack-repro paper cases --data <root> --graph <the organism's graph file> [--figure fig1]` reads them again and rewrites the files; a figure adds its cases by one function registered in `cases.COLLECTORS`. Where the data root does not hold a figure's tables (Figure 2's before the recount has scored its pair), the figure's cases are awaited: the command prints a line `awaiting` with the figure and what it awaits, writes no file for it and removes one stored before, so that the illustration says "awaiting" instead of drawing cases that its panels' tables no longer hold. The numbers printed inside an illustration are declared values (keys `fig<n>.a.*`, of the kind `case` on the open half, read from the stored file), so that the prose can cite them as `\val{key}` and the manuscript's check traces them. `tests/test_paper.py` holds what the illustrations rely on (the gene's row joins by id and is lost by name; the crossed names cross; each list has no identifier missing at the releases it is dated to; the counts of the whole lists add up; the lanes chosen are of the open half; the molecules of a locus add up, read from an invented truth folder of Figure 2's pair; the loci awaited where that folder or IDTrack's table of its label is missing).

## Figures

Each figure is a module of `paper/figures/` with a function `draw(repository, data)` that draws it from stored records and returns it; `figures.FIGURES` registers it by name, kind (main, extended, supplementary) and the number of its lettered panels (a, b, ... in order; none for a figure of one panel). A figure's module holds one function per panel, which takes the figure, the sources (`panels.Sources`) and the panel's place in inches and draws the panel's heading and plot; `draw` places the panels, so that a figure's composition can change without a panel's code. Axes are placed by hand, in inches from the figure's lower left corner (`figures.place`, `figures.blank`), never by an automatic grid.

### The style

`paper/figures/style.py` is the one style: no figure module defines a colour, a mark or a size of its own.

- **Sizes.** A figure is drawn at the size it is printed: at most the class's text width, `\textwidth` = 372 pt (TeX points), 5.147 in (`style.WIDTH`), and at most 6.45 in tall in the main text, 6.69 in in the Extended Data, 7 in in the Supplementary Information (`style.HEIGHT`), so that its legend fits on its page; `style.save` refuses a larger one. No text stands nearer than 0.03 in to the sheet's edge (`style.MARGIN`).
- **Type.** 5.2 to 7 pt (`style.SIZE`: a panel's title 7 pt bold, axes' labels and direct labels 6.5, tick labels 6, notes 5.6, the smallest annotations 5.2; `style.LEAD` is the pitch of a line of each), panel letters 8 pt bold lower case (`style.LETTER`), in one sans-serif face: the first installed of Nimbus Sans, Helvetica, Arial, Liberation Sans and DejaVu Sans (`style.face`), embedded as TrueType text (`pdf.fonttype` 42). A face installed only as OpenType with CFF outlines (Nimbus Sans often is) is converted once to TrueType with fontTools into matplotlib's cache folder, since a CFF font embedded as Type 42 makes a PDF that readers report as broken.
- **Lines and axes.** Axes 0.5 pt, no top or right spines, no grid but one hairline reference (`style.quiet`), no legend frames; direct labels beside the data instead of legends where they fit (`draw.direct_labels`). A thread has one of three weights (`style.THREAD`): 0.6 pt for a thread of the context, 0.9 pt in focus, 1.6 pt for the path followed.
- **Output.** A vector PDF (the paper's) and a PNG of 300 dpi beside it, without the time of making in either, so that the same records draw the same file.

### Colour

The hues are the web app's four step colours (idtrack-web `web/src/styles/tokens.css`, the light theme), each with one meaning, on warm greys:

| hue | colour | what it means |
| --- | --- | --- |
| blue (`style.HISTORY`) | `#2f5fd0` | Ensembl's record of an identifier's history (a new version, a replacement, a merge, a retirement); a stretch of a path that the record carries; the part of a bar whose answers rest on it |
| orange (`style.EVENT`) | `#c34a00` | another gene: where an identifier or a name meets another gene (the knot of a split or a merge, a name that passes to another gene); in a panel of data, an answer on another gene (`style.HARM`) |
| green (`style.EXTERNAL`) | `#00805d` | an identifier of another database or a name, and a link through one. Solid, it marks the identifier or the name itself (a square, a tag, a tint); where it carries an identifier from one gene id to another (an inferred link) it is dashed or hatched, never a solid stroke or fill |
| magenta (`style.HANDOFF`) | `#c0399a` | a change of genome assembly |
| the greys (`INK`, `SECONDARY`, `MUTED`, `HAIRLINE`) | `#1e1c19`, `#57534d`, `#9a948b`, `#d8d4cc` | text and a thread in focus; ticks, notes, a careful route's mark; a route that reads no history, chance, anything unlinked; the one reference line |

Text is never coloured: what a mark means is told by the mark beside its words.

**Things are objects and histories are ribbons.** A gene list is a page, a release a volume on the shelf, a date a stamp, an answer an open record; an identifier's history is a ribbon on a lane, in the hue of what carries it (`style.RESTS`, `style.RIBBON`, `style.LANE`). On a thread of the context hue stays at the knots; on the path followed the ribbon itself takes the hue: Ensembl's record a solid blue ribbon, a link through a name or another database's identifier a pale green ribbon with a dashed green core. A ribbon is as wide as the bed of its lane and covers it, so that what a reading follows stands on white and not on grey; the path a picture leads with is wider (`style.RIBBON`). The web app keeps hue at the knots throughout; the paper differs in this.

**Tints are grounds** (`style.ground`, `draw.tinted`). An area takes the light tint of a hue as the ground of the thing that the hue's event happened to (a row whose name differs, on the tint of a name; a row whose name meets another gene's row, on the tint of another gene; the releases of the earlier genome assembly, on the tint of a change of assembly). A ground stands 8 or more from the paper's white in OKLab x 100 (`style.TINT_FLOOR`; under about 6 a fill does not print), and it is never alone: a word or a mark on it says the same, because the tints are close to one another and the blue and the green tint are as close as their hues under tritanopia. `draw.tinted` takes those words and records them on the patch; `tests/test_paper.py` draws every figure and holds that every tint carries its words and that a blue ground beside a green one says something else than its neighbour. The grey of a band behind rows (`style.BAND`), of a lane and of the track a bar lies on (`style.LANE`) and the two greys of the volumes on a shelf (`style.SPINES`) print (`style.from_paper`).

In a panel of data the hues say what an answer rests on, never which route gave it:

| what is told apart | how |
| --- | --- |
| the usual route, a careful route, IDTrack | each its own mark (`style.MARKS`): a diamond, a square, a circle; IDTrack's row is bold; chance a triangle, any other route an inverted triangle. Shade is never the only thing that tells two routes apart |
| a truth | no route and no bar: it is named in the panel's grey note ("truth: by recounting"), and the best any route can reach is a dashed hairline with its words (`draw.rows`, `ceiling`) |
| a reading at the list's date against a reading without it | a filled mark where the route reads the list at its date (a dated reading, a table of the list's own release, a deposit or a list that states its release), an open mark where it does not (today's table, a reading without a release, a deposit that states none) |
| today's table, a table of the list's own release, every release | a shelf in small before the row's label, with the releases the route opens in ink (`draw.when`) |
| what a route's answers rest on | **a bar's fill, whichever route gave the answers**: blue for every route that walks Ensembl's record (`draw.Row`, `rests="record"`), hatched green on its tint for the part on an inferred link (`parts`), the route's grey (`style.ROUTE_GREY`) for a route that reads no history (exact matching, today's table, an updater). Every bar lies on a pale track the length of its axis. The key of the fills: `draw.fills`. A bar of what a route does not place (a loss, a share not on the right gene) rests on nothing and stays in the route's grey |
| the statements a route reads | the four kinds of statement an answer can rest on, drawn small before the row's label (`draw.Row`, `statements`; `draw.statement`) |
| an answer on another gene (harm) | orange (`style.HARM`): a thin bar under the route's bar, on the bar's own scale, and its value in a column of its own; where the axis does not start at zero, a small bar on a scale of its own beside that column |
| a change of genome assembly | magenta: the open diamond on the release axis at the step into the assembly's first release, on a dashed hairline with the assembly's name; in an illustration the plate on the shelf and one seam down the lanes |
| a gene list (a deposit's, a resource's, a model's) | an upright sheet (`style.SHEET`), the drawing of a list as a mark; filled where its makers state its release |

The palette is checked for colour-vision deficiency (`style.cvd_distances`: the simulation of Machado, Oliveira and Fernandes 2009 at full severity, distances in OKLab × 100), with the web app's thresholds (`web/tests/palette.test.ts`: 15 in full colour, 8 under protanopia and deuteranopia) and the muted grey as a fifth colour; `tests/test_paper.py` holds them. The closest pairs: in full colour the hues 18.9 apart (orange and magenta) and the grey 17.7 from green; under protanopia 9.0 (blue and magenta) and the grey 10.5; under deuteranopia 8.2 (green and magenta) and the grey 11.2. Under tritanopia, which the web app does not test, blue and green are 4.6 apart and orange and magenta 5.0: a reader with tritanopia tells them apart by their glyphs (a tick and an open square; a disc and an open diamond), not by their hues.

### The vocabulary

`paper/figures/draw.py` draws the language as line art on a matplotlib axis:

- **the release axis, drawn as a shelf** (`draw.Releases`, `draw.release_axis`, `draw.ground`): every release stands as one small volume under the axis's rule, the volumes of one year in one grey and the two greys alternating with the years (`style.SPINES`), so that the years are seen before they are read. Every release shown is one column of the same width; a stretch of releases left out is a break, two slanted strokes on the axis and on every thread that crosses it; the releases are written under their ticks and the year under the first release shown of each year, where it keeps clear of the year before it; a change of genome assembly is a dashed hairline at the step into its first release, with the assembly's name and the open diamond. A volume can be drawn out of the shelf (`marked`): in ink the release a list is dated to, open the release its deposit states;
- **an identifier of the context as a thread** (`draw.thread`): a line in ink at one of the three weights, broken where the axis breaks, with the identifier at its left end, and hue at its knots;
- **one glyph for each thing that can happen to an identifier**, in the hue of its meaning:

| glyph | what happens | hue | drawn by |
| --- | --- | --- | --- |
| an open ring | the identifier asked, where a reading starts | ink | `knot("read")` |
| a tick across the thread, its version over it | a new version | blue | `version` |
| a tick across the curve from one thread to the next | a replacement | blue | `replacement` |
| a disc where a thread forks | a split: the identifier meets other genes | orange | `split` |
| a disc where threads join | a merge: the identifier meets another gene | orange | `merge` |
| a bar across the thread's end | a retirement | blue | `retirement` |
| a dashed curve between open squares with a dot, the name passed through beside it | a link inferred through another database's identifier or a name | green | `inferred` |
| an open diamond on the thread | a change of genome assembly | magenta | `assembly_change` |
| an arrow from one thread to another, carrying a name | a name passes from one gene to another | orange | `swap` |
| a filled square | the answer (green where it is another database's identifier) | ink or green | `knot("answer")`, `knot("answer_external")` |
| a dashed open square | no identifier to answer with | ink | `knot("none")` |

Every glyph is drawn in points around a point of the axis's data (`draw.knot`), so that it keeps its shape on any axis, and each can be drawn small on its own as the label of a row or a column (`draw.glyph`).

The objects are drawn on a blank axis whose units are inches (`figures.blank`), so that each keeps its proportions; the lanes and ribbons take data units of any axis and widths in points:

| object | what it is | drawn by |
| --- | --- | --- |
| a page, the join column | a gene list as it was deposited, with a folded corner and its shadow, and its rows: a head, then one line per row with the identifier in grey and the name beside it, bold where the figure says so, a row on the ground of what happened to it, a row in a frame (`draw.listing`); between two pages, what a join makes of each row: met (a line through a filled square), lost (a line that stops at a dashed open square), on another gene's row (an orange arrow to that row) | `draw.page`, `draw.listing`, `draw.join` |
| a stamp | the release a list is dated to, with its years, in a double frame set at a slant | `draw.stamp` |
| a volume, the shelf | one Ensembl release seen from its spine, its number written up it; the releases of a stretch on a board, the years under it, the releases a list is dated to drawn out of the row, the release asked in ink, a plate in magenta between two genome assemblies | `draw.volume`, `draw.shelf` |
| the dating strip | a list dating itself, hung under the shelf: on a rule, one bar per release as tall as the logarithm of the list's identifiers that the release does not hold, between the least and the most that are counted; the releases that hold them all are a gap on a grey ground with an open ring on the rule at each. The figure writes the count beside the strip | `draw.dating_strip` |
| the open record | an answer: a volume lying open, written on by the figure (the gene at the release asked; a transcript and a protein of it in Ensembl and in another database; what the answer rests on) | `draw.open_volume`; a gene at one release as a card: `draw.entry` |
| a lane | one gene id through the releases: a grey band, cut where the id takes a new version, round where it is born or ends; from a stored thread on the columns of a shelf (`panels.Columns`): `panels.lane_of` | `draw.lane`, `panels.lane_of` |
| a ribbon | the path a reading follows on the lanes, in the hue of what carries it: a stretch (`ribbon`), a passage from one lane to another (`bend`), an inferred link between two lanes with its boxed ends (`hop`); the answer at the end of a lane, a square with the gene's name in bold and its id in grey, or a dashed open square and "no gene" where the record ends (`answer`); the numerals of the method's steps, standing on the things they name (`numeral`); the key, drawn as the ribbons themselves (`carried_key`). A stored reading is followed on the lanes by one function for every figure (`panels.follow`): the ring where the row is read, with the tag of a name over it when the row is read by its name, a tick at each new version, a bend where the record carries the id to another, a hop where a link is inferred, the square of the answer at the release asked; two readings that run together are drawn once, and the function returns the gene id the reading ends on, or nothing | `draw.ribbon`, `draw.bend`, `draw.hop`, `draw.answer`, `draw.numeral`, `draw.carried_key`, `panels.follow` |
| a gene model, molecules | a gene to scale as a genome browser draws it (its span, a box on each exon, chevrons along its strand; an earlier release's model in grey); a pile of beads, one for so many molecules: a molecule is a short solid stroke with round ends, never a dash | `draw.gene_model`, `draw.molecules` |
| a statement | one of the four kinds of statement an answer can rest on (`draw.STATEMENTS`): Ensembl's gene record, the gene that holds the old gene's transcripts, the gene at its place, another database's record that was its own (a tag on a cord); the old gene in grey, the gene that answers in ink, the statement in its hue; drawn at the head of a band of an opener and small as the label of a row, alone or in pairs; as a tie between two cards: `draw.tie` | `draw.statement`, `draw.tie` |
| a verdict | what a route makes of a case: on the right gene (a filled square), lost (a dashed open square), on another gene (an orange square) | `draw.verdict` |
| a ground | a box in the tint of a hue, with the words on it that say the same | `draw.tinted` |

### The forms of a panel

A panel takes one of a short list of forms, each with its drawing function, so that the figures read as one sheet after another of the same hand:

| form | what it shows | drawn by |
| --- | --- | --- |
| a heading | the panel's letter, its bold lower-case title that states the finding with its number, and a grey note under it that names the truth, n and the rule of selection. A number of a title is written as `{key}` and filled from the registry (`draw.words`). A headline is never drawn with a blank: a title whose number is awaited is given a second sentence without the number (`bare`), and the frame says "awaiting"; a figure drawn without the data root (a check of the drawing) prints a letter for a number it cannot read | `draw.heading`, `draw.note`, `draw.words`, `panels.Sources.words` |
| rows | routes or things as rows (`draw.Row`), the first at the top: a bar from zero on its track, filled by what its answers rest on, with its interval as a whisker, an answer on another gene as a thin orange bar under it, and aligned columns of values with their heads (right, another gene, n). Where the axis does not start at zero it is marked as broken, and each row is the route's mark on a hairline. Before a row's label stand the route's mark, filled or open, the time of its reading where that matters (`draw.when`) and the statements it reads (`draw.statement`). Grey heads stand over groups of rows, a grey band behind the rows the text speaks of. An interval beside a small denominator: `panels.wilson`, `panels.median_interval` | `draw.rows`; from a table, `panels.route_rows` and `panels.routes_panel` |
| the ground | a panel whose x is time: the shelf strip of the releases shown, each one column, with its years and an organism's changes of assembly (`draw.ground`), and on it marks piled at their release (`draw.pile`), the range of releases a list's identifiers cannot tell apart (`draw.span`), a row's bars per release, solid for the lists that state their release and open for the others (`draw.tally`), or a profile over the releases (`draw.series`). Panels that share the ground stand in one column of the sheet, on the same releases | `draw.ground`, `draw.pile`, `draw.span`, `draw.tally` |
| a series | a route's values along an axis: a line in the route's grey, dashed for an inference, with the route's mark at every point, labelled at its end | `draw.series`, `draw.direct_labels` |
| a unit chart | one mark per unit, up to a few hundred, filled row by row: the units a panel counts in ink or in the hue of what they rest on (an inferred link an open green mark, never a solid one), the rest in two greys, units that were looked at and are not of the count as open marks; beside it one line per group with its count in bold | `draw.units` |
| paired rows on a logarithmic axis | one task per row (`draw.Pair`), each in its own unit: what people do (an open grey diamond) and IDTrack (an ink dot) on one logarithmic axis of loss, joined by a line, with a small tick where existing sources read in turn would stand; at the right the row's unit, the two counts, and the factor between them in bold; under a row's label a small case in one line (an old name, an arrow, today's name with its id); under the dot the thin orange bar of answers on another gene where they are counted | `draw.paired` |
| small multiples | one form repeated on one release axis: the axes stand over each other on the same columns, and the shelf strip with its years and changes of assembly is drawn once, under the last; a release a list is dated to and one a deposit states are marked on the strip, solid and open | `panels.multiples` |
| a paired slope | the same things read by two routes: one line per thing from the first route's value to the second's, the few a panel speaks of in ink with their values, the rest in grey | `draw.slope` |
| the join column, the dating strip, the verdict matrix | the rows of two pages joined; a list dating itself; routes by cases with one verdict in each cell, the cases as heads, the routes as labelled rows with their marks, a count beside a verdict (`draw.verdicts`) | `draw.join`, `draw.dating_strip`, `draw.verdicts` |
| a drawing | the objects and the glyphs, composed by a figure's own function from the stored cases: the overview of Figure 1 (`fig1_date.illustration`), the loci of Figure 2 (`fig2_safe.opening`), the two cards and their four bands of Figure 4 (`fig4_record.opening`); and an opening sentence of drawings (`panels.opener`) | the functions of the vocabulary |
| an awaited panel | the frame, the axes with their labels and the heading of a panel whose table does not exist yet, on the lightest grey, with the note "awaiting: <what>" | `draw.awaiting`, `panels.framed` |

No cell is left empty where a reader could take it for zero: a count that was not judged is written "not judged" (`draw.NOT_JUDGED`), in the verdict matrix, in the columns of the paired rows and wherever a figure prints a count that its truth does not cover. A form that more than one figure draws stands in `draw` or `panels`, never in a figure's module.

### The figures

| name | kind | what it draws |
| --- | --- | --- |
| `fig1_date` | main | an identifier written at any release, in any database, read to its gene; every gene list has a date. The overview (two pages of two samples of one series as deposited, joined by name; the shelf with the releases each list is dated to drawn out; each list dating itself under it; the rows followed on their lanes to the release asked, an identifier of another database among them; the open record of the first answer); the two lists joined by name, by gene id and read at their releases, with the rows on another gene judged by the rows' own gene ids and the rows that this truth does not cover counted as not judged; what deposits state, as a unit chart of the sampled series; one list against every release on a logarithmic axis, its band (oldest to newest release) drawn out, with what the dating was checked against as unit charts; the deposits' lists by year of deposit, each placed at the newest release of its band, and the lists that data are joined to, each as its range with a mark at the range's newest release, as one band of small multiples on one shelf strip |
| `fig2_safe` | main | which join is safe: each route's share of recounted molecules not on the right gene within one assembly and across a change of assembly; what a join by symbol loses; what symbol updaters turn into another gene; what no relabelling sees |
| `fig3_names` | main | names older than today's tables: names in papers judged by the primers the papers print and by the place of a lead variant; a count table of symbols given back its gene ids; one table at three releases; published signatures computed again |
| `fig4_record` | main | Ensembl's identifier history judged by sequence: the mapping score, the second tier of the record, where the record ends, three readings of one record, a release step rebuilt from two gene sets, and four situations awaited |
| `fig5_use` | main | in use: a portal's change of pinned release, a model's tutorial, a classifier under a portal's names, the counts a model does not receive, and every result that did not move |
| `sheet_vocabulary` | extended | the first reference sheet: every glyph with its hue and meaning, the release axis with a schematic path on it (the human releases' years and assemblies), the palette with its meanings, the marks with the rule of filled and open, the weights of line and the sizes of type, the tints as grounds and the ribbons |
| `sheet_objects` | extended | the second reference sheet, schematics drawn by the functions the figures use: a page with its rows, its join and a stamp; the shelf with a list dating itself and readings followed on the lanes with their answers, numerals and key; the open record, the four statements large and small, a gene model with its molecules; the forms of a panel (rows, paired rows on a logarithmic axis, a unit chart, a verdict matrix, small multiples, a paired slope, a series, an awaited panel) |

Every main figure opens with an illustration of real cases read from the stored cases, in objects that return as labels (its panel a): the overview in `fig1_date`; three real genes at two releases with their molecules in `fig2_safe` (one renamed, one given a new id, one whose id was kept while its transcripts moved), each on a card in the tint of what happened to it, and under each the verdict of a join by gene id, by symbol, of IDTrack and of the overlap of gene models on its molecules; one old gene id and the gene of the release asked with the four kinds of statement that tie them in `fig4_record`; an opening sentence of drawings in `fig3_names` and `fig5_use`. A panel shows its effect in the unit and on the scale in which it is visible and true (a count with its denominator, a complement from zero instead of a share on a cut axis, a logarithmic axis where quantities span orders of magnitude, labelled with plain numbers).

## Checks

In this repository, `tests/test_paper.py`: the formats (the small rule of a held number and of a number in words included), the paths into a table and a JSON file, directional rounding, the outward rounding of ranges and intervals, the registry's reading, writing and check, its refusal of a duplicate key, of a key that is not dotted lower case and of a machine path, the generated tables and their check, the rule on declarations (`stated.problems`: a declaration it allows and one it refuses for each of its points), the list of stated numbers (one row per key, sorted, the same text from the same declarations, its digest, its check against the declarations), the units of the list equal to the fold's document, the halves' difference and the scorecard's verdicts, where an experiment's table is read from (the repository, the data root, awaited; an undeclared table refused), the style's sizes, the palette's distances, the refusal of a figure larger than its kind, the release axis's breaks, every glyph, the objects and where a shelf places its volumes, the lanes and ribbons (an inferred link is never a solid stroke; a ribbon covers its lane), a stored reading followed on the lanes (the entry of a name, a new version, a merge, an inferred link, an end without a gene; two readings on one lane drawn once), a page's rows, the verdict matrix, the unit chart, the paired rows on a logarithmic axis, the paired slope and the small multiples (one mark per unit; no solid fill for an inferred link; a count that was not judged written so), the tints as grounds (each at its floor from white and with its words, in every figure), what the stored cases hold for the illustrations, the numbers inside an illustration as registered values, the rows of a panel with an answer on another gene under each bar, a title's numbers and blanks, and every figure drawn without its data (at its size, its panels lettered exactly as its entry declares, nothing under the smallest type). The tests of the style and the drawings need matplotlib (the `paper` extra); without it they are skipped.

In the manuscript, `make check`:

| check | fails on |
| --- | --- |
| `tools/check_pages.py` | the main paper (title through Methods, with its figures and tables, references excluded) over 16 pages (written to 15); the Extended Data and the Supplementary Information together over 66 (written to 60); more than ten Extended Data figures, or one not on a page of its own with its legend; an abstract over 275 words (written to 250) |
| `tools/check_numbers.py` | a digit of the prose that is not a `\val{}` and that no pattern of `tools/allowed_literals.txt` (releases as `release~98`, identifiers and genes' names, versions of software, years and dates, references to figures) allows |
| `tools/check_traced.py` | a `\val{key}` not defined; a value whose file is missing or whose sha256 changed; a raw number that is no longer at its path (read again by the check's own reader); a text that is not the raw number under its format; a table whose file changed |
| `tools/check_figures.py` | in the built PDFs, a figure set at another size than it was drawn (the box LaTeX set against the figure's page, and each line of the figure's text found on its page at the size it was drawn), type under 5 pt, a font not embedded |

## Environment

`environments/paper.yml` (Python 3.13 with numpy, pandas, pyarrow, scipy, matplotlib, fontTools, PyMuPDF and pytest, every version pinned, and IDTrack 0.1.3 for its tables of release dates and organisms):

```
mamba env create -n idtrack_paper -f environments/paper.yml
```

The repository runs from its checkout (`PYTHONPATH=<checkout>/src`, as the manuscript's Makefile runs it). `pip install -e ".[paper]"` adds the paper's packages to this package's own environment; the figures that draw release axes or organisms' names also need IDTrack (`.[idtrack]`).

## Adding a number, a table or a figure

- A number: one declaration in the module of `paper/keys/` of its part of the paper (`d.table`, `d.json`, `d.held`, `d.word`, `d.design`), with its key, file, path, format (with its `bound` where the text states one), half, kind, paired keys and judged-units column; then `idtrack-repro paper list` and `\val{key}` in the text. Before the opening a number may be added; after it, the list is closed.
- A table: a `Table` with its records in `numbers.tables`; then a `tabular` in the text around `\idtrows{<name>}`.
- A figure: a module in `paper/figures/` with `draw(repository, data)` and one function per panel, registered in `figures.FIGURES`; drawn with `style`, `draw` and `panels` in the forms above, placed by hand; then `\idtmainfig{<name>}`, `\idtedfig{<name>}` or `\idtsuppfig{<name>}` in the text. A number its words state is declared like any other number and written as `{key}` in the title (`draw.words`), with the sentence without the number beside it where its table is awaited (`bare`). An illustration's real cases are read by a function registered in `cases.COLLECTORS` and stored in `paper/cases_<figure>.json`.
