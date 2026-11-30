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
| `idtrack-repro paper check <manuscript>` | nothing: compares the written numbers and tables with their files (exit 1 on a difference) |
| `idtrack-repro paper cases --graph <graph file>` | `paper/cases.json`: the real cases the figures' illustrations draw, read again from the data root and the graph ([The cases of the illustrations](#the-cases-of-the-illustrations)) |

Each takes `--data <root>`; without it, the configuration's data root is used where that folder exists ([README](../README.md#configuration)). A number read from the data root cannot be written or checked without it.

## Numbers

`paper/numbers.py` registers every number of the paper (`define`), each in a registry (`paper/values.py`, `Registry`). A value is:

| field | what |
| --- | --- |
| key | dotted, lower case (`draft.distance.oldest.range`): what the manuscript writes in `\val{}` |
| raw | the number as its file holds it (a list for a range or an interval) |
| text | the number as LaTeX prints it (`56--92\%`), and `plain` as a figure's words print it (`56–92%`) |
| file, root | the file, relative to this repository (`root` "repository") or to the data root ("data"); a machine path (absolute, under a home, climbing out with `..`) is refused |
| path | where in the file: for a table, the rows (`where`: columns and the value, or any of a list of values, each must hold), the `column` and a reduction (`min`, `max`, `sum`, `mean`, `count`, `range`; none: exactly one row), or `divide_by` (a sum over the rows divided by another's); for JSON, a list of keys and indices |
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
| `ratio(decimals, bound, style)` | a ratio: `fold` (`2.5-fold`), `times` (`2.5$\times$`), `bare` | `2.5-fold` |
| `span(inner)` | a range [low, high], the unit once at its end | `56--92\%`, `1,173--12,379` |
| `interval(inner, label)` | an estimate with its interval [estimate, low, high] | `91.0\% (95\% CI 90.2--91.6\%)` |

The separator of thousands is one setting (`values.THOUSANDS`, a comma, as the journal prints thousands; a thin space is `"\\,"`), and so is the smallest number it groups (`values.GROUP_FROM`, 1,000).

### Rounding

Rounding is done on the decimal form of a number (`0.565` is `0.57` to two places, not `0.56` from its binary form), half up. A value stated as a bound is rounded so that the printed statement stays true: an "at most" value (`bound="at_most"`) is rounded up, an "at least" value (`bound="at_least"`) down. A range and an interval are rounded outwards (the lower end down, the upper up), so that the printed range holds the measured one. A share below 1 is never printed as 100 %, nor one above 0 as 0 %: it is rounded down from just below 1 and up from just above 0. A raw number is only as precise as its file: a table that stores a rate to four places gives the rate to four places.

## Tables

A table of the paper is a LaTeX `tabular` whose head, rules and legend stand in the manuscript and whose rows are generated (`paper/tables.py`): a `Table` names its columns (a field of the records and a format of [Numbers](#formats) for a number, a function for LaTeX of its own, or nothing for words, which are escaped) and the file its records are read from. `paper values` writes the rows into `generated/<name>.tex` and the table, with its file's sha256, into `generated/tables.json`; the manuscript reads the rows with `\idtrows{<name>}`.

## Sources

A figure, a number or a table of the paper names an experiment's table by the path it has once it is published, `results/experiments/<experiment>/<path>` ([Reproducing the paper](reproduce.md): `idtrack-repro experiments publish` copies each experiment's headline tables there). `paper/sources.py` reads it:

- `sources.locate(path, repository, data)` gives the repository's own file where the table is published; else its source in the data root, `<data>/experiments/<experiment>/<path>`, and only where the experiment declares that path in its `PUBLISH` (`experiments/<experiment>/steps.py`) or `sources.UNDECLARED` holds it. Publication therefore changes no code of the paper: the same path is read from the repository from then on.
- `{label}` in a path stands for the label of IDTrack's version that the experiment's stored paths carry (`sources.LABELS`): the one place that changes when an experiment is run again on another version.
- `sources.UNDECLARED` lists the tables a figure reads that their experiment does not declare yet, each with what the figure needs it for. Each is to join its experiment's `PUBLISH` or to be replaced by a headline table that holds the same rows.
- A table that is neither published nor in the data root is awaited (`sources.Awaited`): its numbers are not registered, a title prints `___` for them, and its panel is drawn as its frame with the note "awaiting: <what>". A figure never draws a point it did not read.

`sources.table`, `sources.read_json` and `sources.jsonl` read a located file; a number of a figure is registered through the same path (`numbers.figure_values`), so that a panel's words and the paper's prose read the same value.

## The cases of the illustrations

An illustration of the paper draws real things: rows of two deposited gene lists, a gene's entries through Ensembl's releases, gene models at two releases with the molecules of one library counted on them. `paper/cases.py` reads them once and stores them, each with where it was read, in `paper/cases.json` beside it; the figures read that file alone (`cases.load`), so that they draw without the data root and without a graph, and never draw an identifier, a name, a release, a year or a count that the file does not hold. Where the file is missing an illustration says "awaiting".

What is chosen by hand is named in `cases.py` and nowhere else: the series and the gene Figure 1 opens on with the window of rows around it (`cases.PAGE`), the three genes of Figure 2 (`cases.LOCI`: one renamed, one given a new id, one whose id was kept while its transcripts moved; detected genes of the open half only, which the reader refuses otherwise), the gene id of Figure 4 (`cases.STATEMENTS`). Everything drawn of them is read:

| case | what it holds | read from |
| --- | --- | --- |
| `page` | two samples of one public series whose gene lists are of two releases: the rows of the older list around the gene and the same genes' rows of the newer one, with their line numbers; how each row joins by gene id and by name (meets, lost, meets another gene); the same counts over the two whole lists; what the deposit states | the experiment `survey`: `records/summary.json`, `records/stated.jsonl`, the two stored lists under `raw/` |
| `threads`, `passes`, `path`, `undated`, `entries`, `place` | for the gene and for the rows whose name meets another gene: the versioned id and the name at every release of the shelf; the release at which a name first stands on the other gene; the path of the gene's older name from its list's release to the release asked, and of the same name read without a release; the gene's ids in other databases and its place | the graph, through IDTrack (`API.convert`, `names_of`, `genes_named`, `gene_to_database`, `release_dates`, `describe`) |
| `loci` | three gene models at two releases of one assembly (exons merged over the gene's transcripts), the library's molecules on each, the genes of the later release that take them, the transcripts each holds, and each route's verdict on those molecules | the experiment `recount`: the truth table, the classes and the routes' gene tables of the pilot's library, the releases' gene, exon and transcript tables |
| `statements` | for one old gene id asked at a later release, the four kinds of statement an answer can rest on: Ensembl's gene record (the recorded steps), the genes that hold the old gene's transcripts, the gene at its place (the bases of the old gene it covers), the records of other databases that were its own | the graph, through IDTrack without inferred links; the releases' transcript and gene tables of `recount` |

`idtrack-repro paper cases --data <root> --graph <the organism's graph file>` reads them again and rewrites the file; `tests/test_paper.py` holds what the illustrations rely on (the gene's row joins by id and is lost by name; the crossed names cross; the molecules of a locus add up).

## Figures

Each figure is a module of `paper/figures/` with a function `draw(repository, data)` that draws it from stored records and returns it; `figures.FIGURES` registers it by name and kind (main, extended, supplementary). A figure's module holds one function per panel, which takes the figure, the sources (`panels.Sources`) and the panel's place in inches and draws the panel's heading and plot; `draw` places the panels, so that a figure's composition can change without a panel's code. Axes are placed by hand, in inches from the figure's lower left corner (`figures.place`, `figures.blank`), never by an automatic grid.

### The style

`paper/figures/style.py` is the one style: no figure module defines a colour, a mark or a size of its own.

- **Sizes.** A figure is drawn at the size it is printed: at most the class's text width, `\textwidth` = 372 pt (TeX points), 5.147 in (`style.WIDTH`), and at most 6.45 in tall in the main text, 6.69 in in the Extended Data, 7 in in the Supplementary Information (`style.HEIGHT`), so that its legend fits on its page; `style.save` refuses a larger one. No text stands nearer than 0.03 in to the sheet's edge (`style.MARGIN`).
- **Type.** 5.2 to 7 pt (`style.SIZE`: a panel's title 7 pt bold, axes' labels and direct labels 6.5, tick labels 6, notes 5.6, the smallest annotations 5.2; `style.LEAD` is the pitch of a line of each), panel letters 8 pt bold lower case (`style.LETTER`), in one sans-serif face: the first installed of Nimbus Sans, Helvetica, Arial, Liberation Sans and DejaVu Sans (`style.face`), embedded as TrueType text (`pdf.fonttype` 42). A face installed only as OpenType with CFF outlines (Nimbus Sans often is) is converted once to TrueType with fontTools into matplotlib's cache folder, since a CFF font embedded as Type 42 makes a PDF that readers report as broken.
- **Lines and axes.** Axes 0.5 pt, no top or right spines, no grid but one hairline reference (`style.quiet`), no legend frames; direct labels beside the data instead of legends where they fit (`draw.direct_labels`). A thread has one of three weights (`style.THREAD`): 0.6 pt for a thread of the context, 0.9 pt in focus, 1.6 pt for the path followed.
- **Output.** A vector PDF (the paper's) and a PNG of 300 dpi beside it, without the time of making in either, so that the same records draw the same file.

### Colour

The hues are the web app's four step colours (idtrack-web `web/src/styles/tokens.css`, the light theme), each with one meaning, the same in the paper as in the web app, on warm greys:

| hue | colour | what it means |
| --- | --- | --- |
| blue (`style.HISTORY`) | `#2f5fd0` | a recorded link of an identifier's history: Ensembl's record (a new version, a replacement, a retirement) |
| orange (`style.EVENT`) | `#c34a00` | a split or a merge (one identifier becomes several, or several one), and a name that passes to another gene (the swap) |
| green (`style.EXTERNAL`) | `#00805d` | an external identifier or name, and a link inferred through one |
| magenta (`style.HANDOFF`) | `#c0399a` | a change of genome assembly |
| the greys (`INK`, `SECONDARY`, `MUTED`, `HAIRLINE`) | `#1e1c19`, `#57534d`, `#9a948b`, `#d8d4cc` | IDTrack; a careful route; the usual route, chance, anything unlinked; text, ticks, notes and the one reference line |

Text is never coloured: what a mark means is told by the mark beside its words. Areas take light tints of the hues (`style.TINTS`), and a tint keeps its hue's meaning: the ground of a row or of a drawing in the tint of what happened to the thing drawn on it (a name that changed, in the tint of a name; a name that stands on another gene, in the tint of a name passed on; what Ensembl's record carries, in the tint of the record). The grey of a band behind rows (`style.BAND`) and the two greys of the volumes on a shelf (`style.SPINES`) are dark enough to print (`style.from_paper`).

In a panel of data the hues say what an answer rests on, never which route gave it:

| what is told apart | how |
| --- | --- |
| the usual route, a careful route, IDTrack | each its own mark and grey (`style.MARKS`, `style.ROUTE_GREY`): a diamond in the muted grey, a square in the secondary grey, a circle in ink; chance a triangle, any other route an inverted triangle. Shade is never the only thing that tells two routes apart |
| a truth | no route and no bar: it is named in the panel's grey note ("truth: by recounting"), and the best any route can reach is a dashed hairline with its words (`draw.rows`, `ceiling`) |
| a reading at the list's date against a reading without it | a filled mark where the route reads the list at its date (a dated reading, a table of the list's own release, a deposit or a list that states its release), an open mark where it does not (today's table, a reading without a release, a deposit that states none) |
| today's table, a table of the list's own release, every release | a release axis in small before the row's label, with a mark on its last release, on one release before it, or on every release (`draw.when`) |
| a record against an inference | blue for the part of an answer that rests on Ensembl's record, solid; green for the part that rests on an inferred link or a name, a dashed stroke or a hatched fill. IDTrack's bar is composed of these parts where a table tells them apart (`draw.Row`, `parts`; the key of the fills: `draw.fills`); other routes' bars stay in their grey |
| an answer on another gene (harm) | orange (`style.HARM`): a thin bar under the route's bar, on the bar's own scale, and its value in a column of its own; where the axis does not start at zero, a small bar on a scale of its own beside that column |
| a change of genome assembly | magenta: the open diamond on the release axis at the step into the assembly's first release, on a dashed hairline with the assembly's name |
| a gene list (a deposit's, a resource's, a model's) | an upright sheet (`style.SHEET`), the drawing of a list (`draw.sheet`) as a mark; filled where its makers state its release |

A link inferred through an external identifier or name keeps a treatment of its own: a dashed stroke between the knots of the external hue, never a solid one, so that an inference is never read as a record.

The palette is checked for colour-vision deficiency (`style.cvd_distances`: the simulation of Machado, Oliveira and Fernandes 2009 at full severity, distances in OKLab × 100), with the web app's thresholds (`web/tests/palette.test.ts`: 15 in full colour, 8 under protanopia and deuteranopia) and the muted grey as a fifth colour; `tests/test_paper.py` holds them. The closest pairs: in full colour the hues 18.9 apart (orange and magenta) and the grey 17.7 from green; under protanopia 9.0 (blue and magenta) and the grey 10.5; under deuteranopia 8.2 (green and magenta) and the grey 11.2. Under tritanopia, which the web app does not test, blue and green are 4.6 apart and orange and magenta 5.0: a reader with tritanopia tells them apart by their glyphs (a tick and an open square; a disc and an open diamond), not by their hues.

### The vocabulary

`paper/figures/draw.py` draws the web app's figure grammar (idtrack-web `web/DESIGN.md`, "The figure grammar") as line art on a matplotlib axis, in data units:

- **the release axis, drawn as a shelf** (`draw.Releases`, `draw.release_axis`): every release is an edition of the gene catalog and stands as one small volume under the axis's rule, the volumes of one year in one grey and the two greys alternating with the years (`style.SPINES`), so that the years are seen before they are read. Every release shown is one column of the same width; a stretch of releases left out is a break, two slanted strokes on the axis and on every thread that crosses it; the releases are written under their ticks and the year under the first release shown of each year, where it keeps clear of the year before it; a change of genome assembly is a dashed hairline at the step into its first release, with the assembly's name over it and the glyph of a change of assembly on the axis. The years are the months Ensembl published its releases as IDTrack ships them (`idtrack.releases`), the assemblies those IDTrack's organism table gives each release (`idtrack.organisms`; `draw.release_context`);
- **an identifier as a thread** (`draw.thread`): a line in ink at one of the three weights, broken where the axis breaks, with the identifier at its left end;
- **one glyph for each thing that can happen to an identifier**, in the hue of its meaning; hue lives at these knots alone:

| glyph | what happens | hue | drawn by |
| --- | --- | --- | --- |
| an open ring | the identifier asked, where a path starts | ink | `knot("read")` |
| a tick across the thread, its version over it | a new version | blue | `version` |
| a tick across the curve from one thread to the next | a replacement | blue | `replacement` |
| a disc where a thread forks | a split | orange | `split` |
| a disc where threads join | a merge | orange | `merge` |
| a bar across the thread's end | a retirement | blue | `retirement` |
| a dashed curve between open squares with a dot, the name passed through beside it | a link inferred through an external identifier or name | green | `inferred` |
| an open diamond on the thread | a change of genome assembly | magenta | `assembly_change` |
| an arrow from one thread to another, carrying a name | the swap: a name passes from one gene to another | orange | `swap` |
| a filled square | the answer (green where it is another database's identifier) | ink or green | `knot("answer")`, `knot("answer_external")` |
| a dashed open square | no identifier to answer with | ink | `knot("none")` |

Every glyph is drawn in points around a point of the axis's data (`draw.knot`), so that it keeps its shape on any axis, and each can be drawn small on its own as the label of a row or a column (`draw.glyph`).

The objects of the illustrations are drawn in inches on a blank axis (`figures.blank`), so that each keeps its proportions:

| object | what it is | drawn by |
| --- | --- | --- |
| a volume, a shelf | an edition of the gene catalog seen from its spine, its release written up it; the editions of a stretch of releases on a board, the years under it, the editions a list was copied from drawn out of the row, the edition asked in ink, a plate in magenta between two genome assemblies, and on a spine one band in the hue of each thing that happens in that edition to an entry the figure follows | `draw.volume`, `draw.shelf` |
| a page, a stamp | a gene list as it was deposited, its rows written on it by the figure; the edition the list is dated to | `draw.page`, `draw.stamp` |
| an open volume, an entry | the edition asked lying open at a gene's entry; an entry as a card | `draw.open_volume`, `draw.entry` |
| a gene model, molecules | a gene on a stretch of genome: its body with marks along its strand, its exons as boxes; a pile of strokes, one for so many molecules | `draw.gene_model`, `draw.molecules` |
| what an answer rests on | the four kinds of statement that tie an old entry to the entry of the release asked (`draw.STATEMENTS`): Ensembl's gene record, the gene that holds its transcripts, the gene at its place, another database's record that was its own; as a tie between two entries and as a small drawing before a row | `draw.tie`, `draw.rests` |

### The forms of a panel

A panel takes one of a short list of forms, each with its drawing function, so that the figures read as one sheet after another of the same hand:

| form | what it shows | drawn by |
| --- | --- | --- |
| a heading | the panel's letter, its bold lower-case title that states the finding with its number, and a grey note under it that names the truth, n and the rule of selection. A number of a title is written as `{key}` and filled from the registry (`draw.words`); a key that is not registered prints `___` | `draw.heading`, `draw.note`, `draw.words` |
| rows | routes or things as rows (`draw.Row`), the first at the top: a bar from zero in the route's grey with its interval, an answer on another gene as a thin orange bar under it, and aligned columns of values with their heads (right, another gene, n). Where the axis does not start at zero it is marked as broken, and each row is the route's mark on a hairline. A row's label carries the route's mark, filled or open, and where the time of reading matters the release axis in small. Grey heads stand over groups of rows, a grey band behind the rows the text speaks of | `draw.rows`; from a table, `panels.route_rows` and `panels.routes_panel` |
| the ground | a panel whose x is time: the release axis of the releases shown, each one column, with its years and an organism's changes of assembly (`draw.ground`), and on it marks piled at their release (`draw.pile`), the range of releases a list's identifiers cannot tell apart (`draw.span`), a row's bars per release, solid for the lists that state their release and open for the others (`draw.tally`), or a profile over the releases (`draw.series`). Panels that share the ground stand in one column of the sheet, on the same releases | `draw.ground`, `draw.pile`, `draw.span`, `draw.tally` |
| a series | a route's values along an axis: a line in the route's grey, dashed for an inference, with the route's mark at every point, labelled at its end | `draw.series`, `draw.direct_labels` |
| a drawing | line art with hue at the knots and tints as grounds: the glyphs, a gene list as a sheet, the three times at which a list is read (a shelf in small with the editions a route opens in ink); the objects of the illustrations (above), composed by a figure's own function from the stored cases: the overview of Figure 1 (`fig1_date.editions`), the loci of Figure 2 (`fig2_safe.opening`), the two entries and their four ties of Figure 4 (`fig4_record.opening`); and an opening sentence of drawings (`panels.opener`) | `draw.glyph`, `draw.sheet`, `draw.when`, `draw.shelf`, `draw.page`, `draw.stamp`, `draw.open_volume`, `draw.entry`, `draw.gene_model`, `draw.molecules`, `draw.tie`, `draw.rests`, `panels.opener` |
| an awaited panel | the frame, the axes with their labels and the heading of a panel whose table does not exist yet, on the lightest grey, with the note "awaiting: <what>" | `draw.awaiting`, `panels.framed` |

### The figures

| name | kind | what it draws |
| --- | --- | --- |
| `fig1_date` | main | every gene list has a date: the overview (two pages of two samples of one series as deposited, the shelf of the editions with the two the pages were copied from, the pages' genes followed under it to the edition asked, that edition open at the gene's entry); the two samples' largest differences; one list against every release; what deposits state; the deposits' lists by year of deposit; the lists that data are joined to. Three of its panels share one shelf |
| `fig2_safe` | main | which join is safe: each route's share of recounted molecules on the right gene within one assembly and across a change of assembly; what a join by symbol loses; what symbol updaters turn into another gene; what no relabelling sees |
| `fig3_names` | main | names older than today's tables: names in papers judged by the primers the papers print and by the place of a lead variant; a count table of symbols given back its gene ids; one table at three releases; published signatures computed again |
| `fig4_record` | main | Ensembl's identifier history judged by sequence: the mapping score, the second tier of the record, where the record ends, three readings of one record, a release step rebuilt from two gene sets |
| `fig5_use` | main | in use: a portal's change of pinned release, a model's tutorial, a classifier under a portal's names, the counts a model does not receive, and every result that did not move |
| `sheet_vocabulary` | extended | the reference sheet of the language: every glyph with its hue and meaning, the release axis with a schematic path on it (the human releases' years and assemblies), the palette with its meanings, the marks with the rule of filled and open, the weights of line and the sizes of type, and every form of a panel as a schematic |

Every main figure opens with a drawing (its panel a): the overview in `fig1_date`; three real genes at two releases with their molecules in `fig2_safe` (one renamed, one given a new id, one whose id was kept while its transcripts moved), and under each what a join by gene id, by symbol, IDTrack and the overlap of gene models do with its molecules; one old gene id and the gene of the release asked with the four kinds of statement that tie them in `fig4_record`; an opening sentence of drawings in `fig3_names` and `fig5_use`. A panel shows its effect in the unit and on the scale in which it is visible and true (a count with its denominator, a complement from zero instead of a share on a cut axis, a logarithmic axis where the quantities span orders of magnitude, labelled as such with plain numbers at its ticks). A panel is drawn from data where its experiment's table exists and as its frame where it is awaited; the module's docstring names each panel's function and its sources.

## Checks

In this repository, `tests/test_paper.py`: the formats, directional rounding, the outward rounding of ranges and intervals, the registry's reading, writing and check, its refusal of a duplicate key, of a key that is not dotted lower case and of a machine path, the generated tables and their check, where an experiment's table is read from (the repository, the data root, awaited; an undeclared table refused), the style's sizes, the palette's distances, the refusal of a figure larger than its kind, the release axis's breaks, every glyph, the objects of the illustrations and where a shelf places its volumes, what the stored cases hold for the illustrations, the rows of a panel with an answer on another gene under each bar, a title's numbers and blanks, and every figure drawn without its data (at its size, its panels lettered in order, nothing under the smallest type). The tests of the style and the drawings need matplotlib (the `paper` extra); without it they are skipped.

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

- A number: one `reg.tsv(...)` or `reg.add(...)` in `numbers.define`, with its key, file, path, format and, where the text states a bound, its `bound`; then `\val{key}` in the text.
- A table: a `Table` with its records in `numbers.tables`; then a `tabular` in the text around `\idtrows{<name>}`.
- A figure: a module in `paper/figures/` with `draw(repository, data)` and one function per panel, registered in `figures.FIGURES`; drawn with `style`, `draw` and `panels` in the forms above, placed by hand; then `\idtmainfig{<name>}`, `\idtedfig{<name>}` or `\idtsuppfig{<name>}` in the text. A number its words state is registered in `numbers.figure_values` by its table's published path and written as `{key}` in the title (`draw.words`).
