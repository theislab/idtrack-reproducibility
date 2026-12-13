# How published analyses join public single-cell datasets

An analysis that joins single-cell datasets written at different annotation releases has to decide which row of one dataset is the same gene as which row of another. This experiment measures, in the published literature, how that decision is made and reported: of the open-access articles that analyse two or more single-cell RNA datasets together, how they match genes (by symbol, by gene id, through a tool, by counting the reads again, not stated), whether they state at which annotation release each input was written, what they do with genes not shared, whether they report what was lost, and, where their inputs are public gene lists, what their own rule loses and joins to another gene on their own inputs. It is a survey of practice read with a codebook fixed in advance, made a measurement by applying each article's rule to its inputs. The code is `idtrack_reproducibility.experiments.practice`.

## State

Built and piloted: 134 articles of the frame's second version (and 4 read beside them) read twice, by two readers blind to each other's codes, with every disagreement read a third time ([the pilot](#the-pilot), [two readings](#two-readings)). The full reading (about 300 eligible articles, each read twice) has not been made.

## The frame

**The frame** is the articles that Europe PMC's search (`https://www.ebi.ac.uk/europepmc/webservices/rest/search`) finds for the query `frame.QUERY`. Its first version, fixed before any article was read, asks:

- the title or abstract names single-cell work: one of "single-cell", "single cell", scRNA-seq, snRNA-seq, "single-nucleus", "single nucleus" (`TITLE_ABS`);
- the Methods name a public source of data: one of "publicly available", "public dataset(s)", "public data", "previously published", "Gene Expression Omnibus", ArrayExpress, "downloaded from", CELLxGENE, "Human Cell Atlas" (`METHODS`);
- the Methods name a joint analysis: one of integration, integrated, integrate, merged, combined, "meta-analysis", "reference mapping", "label transfer", atlas (`METHODS`);
- open access, in PubMed Central, of the type research article, not a preprint (`OPEN_ACCESS:y AND IN_PMC:y AND PUB_TYPE:"research-article" AND NOT SRC:PPR`), published 2019 to 2026 (`PUB_YEAR`).

Its second version (`frame.VERSION` 2, `frame.REUSE`) adds that the title or abstract names reuse: one of "publicly available", "public dataset(s)", "public data", "previously published", "published datasets", "existing datasets", "Gene Expression Omnibus", GEO, ArrayExpress, CELLxGENE, "Human Cell Atlas", reanalysis (re-analysis, reanalyzed, re-analyzed), "multiple datasets", "integrated analysis", "integrative analysis", "data integration". It was made after 12 articles of the first version had been read, of which 3 were eligible; the pilot reads the second version, and the first version's readings are kept as the measure of its precision. Open access in PubMed Central is what lets the full text be fetched as XML by identifier (`<PMCID>/fullTextXML`). The query's counts per year and its pages are stored under the day they were asked, so the frame is a snapshot of a day. The query is a proxy: whether an article joins datasets is decided by reading it, and the share of read articles that are eligible is the proxy's precision.

**The order of reading** is, per year, the frame's PMCIDs sorted and shuffled by a generator seeded with 20261130 and the year (`frame.order`). Articles are read in that order, and an article found not eligible is recorded with its reason and replaced by the next one of its year. The pilot reads until 5 articles per year are eligible (40 in all), a year's sample ending with its fifth eligible article (`summary.sample_of`; an article read past that cut is kept and not counted); the full reading continues the same orders to 38 per year (304), so the pilot's articles are the first of the full sample. Shares of the frame are weighted by year: an eligible article of a year whose frame holds N articles, of which n were read, stands for N / n articles (the eligible rate of the read part is taken for the whole year).

## The codebook

The codebook (`practice/codebook.md`) is the whole instruction a reader receives, written before any article was read; its closed codes are `practice/codes.tsv`, and `python -m idtrack_reproducibility.experiments.practice.codes check <reading.jsonl>` refuses a reading with a code it does not list. Its items: eligibility (two or more single-cell RNA datasets analysed together in one space of genes, at least one of them obtained from others; the article's own data joined to public data counts, and is coded apart), the datasets joined and where each came from, how genes were matched (with the quote; what a named tool implies where the text is silent; the linked code where the text is silent), the annotation release stated for the inputs, the genes not shared, the symbol updaters and conversion services used, whether the loss was reported, and what the reader could not tell. Every code other than "not stated" carries its quote. The readings are kept in `<experiments>/practice/readings/reader_<reader>.jsonl`, one object per article; they are made by people, not rebuilt from the store.

| file | sha256 |
| --- | --- |
| `practice/codebook.md` | `d32dd4186a29591e818c2bc20ae5befb084628828ea19c098803caef402f465a` |
| `practice/codes.tsv` | `f75a8c193ed5c90a4c7c1b2981933e1c826a4213edf72992d0b588baa6e4ebe5` |

**Two independent readings** of every article, by readers who do not see each other's codes, are the full design: agreement per item by Cohen's kappa, disagreements resolved by a third reading and counted ([two readings](#two-readings)). The codebook is written for a reader who has only it and the stored full texts.

## The store

Everything the experiment fetches lies in `<experiments>/practice/raw/`, as fetched, and nothing in it is removed, overwritten or truncated; the store is the survey's (`survey.store.Store`, [the survey's store](survey.md#the-store)): a failed or partial response is kept under a name of its own, the index `index.jsonl` (one row per request: address, parameters, time, status, seconds, bytes, sha256, stored name) is only appended to, `headers.jsonl` holds the response headers.

| where | what |
| --- | --- |
| `epmc/search/frame_<day>_count_<year>.json` | the frame's size per year and in all |
| `epmc/search/frame_<day>_<year>_page_<n>.json` | the frame's pages (1,000 articles each, by Europe PMC's cursor) |
| `epmc/fulltext/<PMCID>.xml` | an article's full text (JATS XML) |
| `geo/<accession>/...` | the files of a GEO series an article joined, laid out as the survey lays out its own |
| `code/...` | pages of an article's linked code |

The client is family G's ([G, the client](../families/g.md#the-client)) with the experiment's hosts (`practice.store.HOSTS`): Europe PMC's REST service at one request per second (its documentation names no rate in the pages read; the page `europepmc.org/RestfulWebService` refused the generic client with 403, kept as failed), NCBI's file server as the survey asks it, code hosts at one request per second. The User-Agent is a generic client name; no contact address is sent. Every file the steps read lies in this experiment's own store (the survey's store is not read), so that the store is the whole input.

The records derived from the store lie in `<experiments>/practice/records/` and are rebuilt from it: the frames (`frame_<day>.jsonl`, `frame_v2_<day>.jsonl`), the orders (`order_<day>.json`, `order_v2_<day>.json`), the reading packets (`packets/<PMCID>.md`, `packets.jsonl`), the inputs (`inputs.jsonl`, `input_pairs.jsonl`, `input_readings.jsonl`), the summary (`summary_r1.json`) and the coded table (`coded_r1.tsv`); and, named by IDTrack's version label, the datings (`<label>/input_datings_<organism>.jsonl`), the joins (`<label>/joins.jsonl`, `<label>/joins_summary.json`) and the headline table (`<label>/headline.tsv`).

## The reading

`python -m idtrack_reproducibility.experiments.practice.fulltext fetch --per-year <n>` fetches the head of each year's order; `... fulltext packets` cuts each stored text into its sections and writes a packet per article: the title, the abstract, the data and code availability, every section whose heading names methods, data or analysis, and, from the other sections, the sentences that name genes, symbols, annotation, references, joins or the tools that make them (`fulltext.MARK`); with the accessions and code addresses found in the whole text. A packet is an aid; the codebook decides what is read.

## What the rule did

For the eligible articles whose inputs are GEO series with a gene list that can be fetched alone (`inputs`):

1. `inputs fetch`: each series' holdings (the survey's `frame.series_files`) and one list: the series' own, else that of its first sample by accession (the survey's unit); else a list inside a 10x `.h5` file (the survey's byte ranges) or a `.tar.gz` bundle (its head); else the smallest dense table named like an expression table and not like metadata, of at most 64 MiB, fetched whole, whose genes are its first column (or its header, where the first column names cells: `inputs.first_columns`). A request that gives no file is counted, not passed over: a series whose listing could not be had has no files and no list reached, its listing's status kept in its row of `records/inputs.jsonl`; a list inside an `.h5` file or a bundle whose ranges cannot be read is no list reached, its problem kept in the row; and a list file that gave no file stops `inputs read`, which finds no stored file under its name.
2. `inputs read`: each list's rows as pairs of an unversioned Ensembl gene id and a symbol, as the depositor wrote them (rows of other feature types and spike-ins left out).
3. The dating: `survey.dating` (IDTrack's dating of a list, `words.date`: `date_list`, or `source_inference` in the mode `release` on a tree that has it) on each list's ids and symbols, in the IDTrack tree's environment, into `records/input_datings.jsonl`.
4. `inputs join`: per article, the lists of its main organism joined by symbol and by gene id, each key only where every list writes it (`joins.join`): lost (a list's genes whose key is not in every list), told apart into absent from the other list's dated release (the newest release of its band, by its ids, else its symbols: a release's gene table is of one release) and present there but left out of the other list; swapped (a symbol in every list whose rows carry ids of two different genes; those on a symbol written twice in one list counted apart); one gene under another id; and, for the id join, the joined rows whose symbols differ. An article that counted its inputs' reads again is not joined (its deposits' lists are not its inputs), nor one with a list dated at no release. Each joined article keeps its lists' bands (`releases`, oldest and newest) and its distance: the largest distance between two of its lists' bands (zero where they meet, else from the newer band's oldest release to the older band's newest; `experiments/bands.py`).

**The truth of "two different genes"** is Ensembl's gene tables of every release in the data root (`truth/<organism>/gtf/genes_<release>.tsv.gz`), not IDTrack: two ids listed as genes at one release are two genes; two ids never listed together are one gene when the last place of the earlier and the first place of the later overlap on the strand on one assembly, two genes when they do not, and undecided when the two places are on different assemblies (the assembly of a release is the one its GTF is named by in the truth's record of sources, `truth/<organism>/SOURCES.tsv`). Releases after `--last-release` (the target release, `target.py`) are not read.

The experiment scores no route ([the fold](../fold.md#which-half-each-stated-number-reads), point 3: an article's rule is read, not compared as a route) and has no sealed file: the articles are of both halves, and the numbers of what the rule did that rest on IDTrack's dating of the inputs are measures of the articles with the package as the instrument (`INSTRUMENT`; docs/fold.md, "The exercises of the sealed code"), apart from the headline table (`records/<label>/headline.tsv`), whose numbers rest on the readings and on the lists alone:

- `records/{label}/headline_dated.tsv` measures, over the eligible articles of both halves, how many hold a list dated at no release, how many have two or more lists of one organism joined, and how many of the joined have a symbol join that puts two genes in one row at least once, with IDTrack's dating of each input list as the instrument.

The minutes a reader took to read an article (`reading.minutes` of `records/summary_r1.json`, `records/coded_r1.tsv`, `records/frame_sharper.json`) are data of the study, what reading an article costs a person, and no cost of a step.

## The pilot

The pilot's reading of 2026-11-30, one reading (r1), with IDTrack 0.2.0 and its graphs to release 116 (label `0.2.0`) for the dating. Every number below is in `records/summary_r1.json` (keys under `reading` and `items`), `records/0.2.0/headline.tsv` or `records/0.2.0/headline_dated.tsv` (the row named; the rows that rest on IDTrack's dating are in `headline_dated.tsv`), or `records/0.2.0/joins_summary.json`; all but `joins_summary.json` are published under `results/experiments/practice/records/`. Intervals are Wilson's at 95 %.

**The frame.** The first version held 17,243 articles (2019 244, 2020 499, 2021 986, 2022 1,517, 2023 2,011, 2024 2,620, 2025 4,165, 2026 5,201); of its first 12 read, 3 were eligible (`frame_v1.precision`). The second version holds 3,705 (2019 14, 2020 57, 2021 121, 2022 288, 2023 431, 2024 578, 2025 991, 2026 1,225). Of its 134 articles read in the sample, 36 are eligible: 27 % (20 to 35 %; `reading.precision`), 24 joining others' data only and 12 their own with others' (`reading.eligibility`). The articles not eligible use one single-cell dataset (62), analyse several each on its own (20), hold no single-cell RNA (12) or join only their own data (4) (`reading.not_eligible`). The precision falls with the year: 5 of 6 in 2020, 3 of 26 in 2026 (`reading.by_year`); the recent frame is mostly analyses of bulk cohorts that look up one single-cell dataset. 2019 holds 14 articles, of which 13 were read (one never answered) and 4 are eligible. Two articles of the orders' heads never answered Europe PMC (`reading.not_fetched_in_the_head`, and 2019's last).

**How genes were matched** (unit: an eligible article, n = 36). The rule is not stated in 28 (78 %, 62 to 88 %); the inputs were counted again from reads in 6 (17 %), two species were matched through an ortholog table in 2, and genes were joined by name (across species, one hand-made pair) in 1; none states a join by gene id or a conversion before the join (`items.match`). Where the text is silent, a named tool's documented default with described inputs implies a join by symbol in 1 more, and the code (read for 3 articles) shows in 1 a deposit's symbols mapped to gene ids through another reference's table and in 1 an exact intersection of row names (`items.match_with_implied_and_code`).

**What is stated of the release** (unit: an eligible article). For every input: 2 of 36 (6 %, 2 to 18 %), both of Arabidopsis; for every input among the 33 that join human or mouse data: 0 (0 to 10 %); for some inputs 2, for the article's own processing only 3, an assembly only 7 (19 %), nothing 22 (61 %, 45 to 75 %) (`items.release_stated`, `items.release_human_mouse`). Genes not shared by every input: the intersection 10 (28 %), a union with zeros 1, selected features 2, one list by construction 5, not stated 17 (47 %) (`items.unshared`). The loss is reported with a number in 4 (11 %); no symbol updater or conversion service is named in 31 (86 %) (`items.loss_reported`, `items.updater`). Reading an eligible article took 4 minutes (median; 3 to 16), an article not eligible 2 (`reading.minutes`); 191 minutes for the 36 eligible, 359 for the 134 read.

**What the readers could not tell** (unit: an eligible article): how genes were matched in 26 (72 %), what was done with genes not shared in 18 (50 %), which datasets were joined in 4, eligibility itself in 2 (`items.cannot_tell`).

**Ten examples**, chosen by the rule `summary.EXAMPLES` (for each practice, the first article of the sample in the order of reading that shows it; quotes in `examples`): counted again on one named annotation (PMC11119547), counted again with only an assembly named (PMC8619140), an ortholog table (PMC12513844), a join by name across species (PMC8667531), a deposit's symbols mapped through another reference's table in the code (PMC6345028), a join by a tool's default on row names (PMC10685511), the intersection with its size (PMC7544237), a release for some inputs (PMC11369779), a union with zeros (PMC8941949), nothing said (PMC6901932).

**What the rule did on the inputs** (unit: an eligible article; `headline.tsv`, `headline_dated.tsv`). Of the 36, 24 name two or more GEO series; of these, 19 have two or more lists reached, 4 counted the reads again (so the deposits are not their inputs), 2 hold a list dated at no release, and 11 have two or more lists of one organism joined. The inputs of one article lie up to 23 releases apart (the bands 74 to 75 and 98; `distance`). Each input is placed at its band's newest release (for example 84 where the band is 83 to 84; `releases`). Joined by symbol, 4 of the 10 symbol joins put two different genes in one row at least once: 31, 202, 603 and 63 symbols (`joins_summary.json`); by gene id, the same lists lose far fewer genes to a release. The table is read from the experiment's stored record `records/0.2.0/joins_summary.json` (`articles`), which is not among the published files; nine of its eleven articles, all but PMC7544237 and PMC8216762, are of the held-out half (`fold` `sealed`):

| article | inputs (dated release) | by symbol: joined; lost and absent from another list's release (summed over the lists) | swapped (of which on a symbol written twice) | by gene id: joined; lost and absent from another list's release |
|---|---|---|---|---|
| PMC7544237 | GSE60361 (75), GSE113576 (84) | 17,877; 4,742 | 0 (0) | – |
| PMC10734432 | GSE131685 (93), GSE152938 (93), GSE156632 (84) | 13,609; 22,722 | 31 (7) | 15,080; 897 |
| PMC11972500 | GSE138794 (84), GSE141383 (84), GSE173278 (84), GSE182109 (98), GSE223063 (93), GSE235676 (84) | 19,802; 78,474 | 202 (38) | 28,124; 9,053 |
| PMC6345028 | GSE114802 (84), GSE102596 (75) | 30,314; 4,640 | 0 (0) | – |
| PMC8216762 | GSE145926 (93), GSE149689 (93), GSE151928 (93), GSE155673 (93) | 33,514; 24 | 0 (0) | – |
| PMC10685511 | GSE210750 (98), GSE152805 (75) | 20,283; 26,398 | 603 (31) | 30,358; 5,966 |
| PMC12548165 | GSE221704 (98), GSE230145 (84) | 25,943; 6,212 | 63 (16) | 27,040; 4,053 |
| PMC11106236 | GSE154778 (98), GSE212966 (98) | 36,591; 0 | 0 (0) | 36,601; 0 |
| PMC9732005 | GSE160224 (91), GSE155567 (97), GSE162873 (75), GSE164788 (91), GSE164642 (75) | – | – | 26,918; 23,282 |
| PMC12278823 | GSE269205 (84), GSE183676 (84) | 33,660; 0 | 0 (0) | 33,694; 0 |
| PMC13121808 | GSE139495 (93), GSE161529 (93), GSE180286 (92), GSE195861 (93), GSE225600 (98) | 20,242; 6,592 | 0 (0) | – |

A dash: a list does not write that kind of identifier. A list is one file of a series (its own, or its first sample's), dated by IDTrack; "absent from another list's release" is read from Ensembl's gene tables, never from IDTrack. These joins are the articles' inputs as deposited, not necessarily the matrices they used; only PMC10685511's rule (a join on the features files' names, implied by the tool) and PMC6345028's (a lookup in another reference's table, read in the code) are known.

## Two readings

The pilot's 138 articles were read a second time (r2, `practice/reader_r2.jsonl`) with the same codebook (sha256 above) and the same stored full texts, by a reader who saw neither the first reading nor its report. The second reader read every Methods subsection, the availability statements and the legends that list datasets in full (the reading packets' methods and availability sections, with the legends and tables taken from the JATS text), opened the linked code where item 2b asks it (11 articles), wrote the choices the codebook left open before or while reading (`practice/reader_r2_decisions.md`, each with the article that raised it), and sealed the file before the first reading was opened (sha256 `c9aa3244e552b90c106a28ef2995041e89fe396d9d95e7bb43bb5b2735a30d5c`). The package table is that file with two changes made after the seal and no code changed but these: four codes `other` written out as `other: <words>`, which `codes check` asks for, and, in the notes and two quotes, the references to the decisions pointed at `reader_r2_decisions.md` and the remarks on how each article's minutes were measured and on where a fetched file was kept left out. The second reading's minutes per article are the measured time of the part of the order an article was read in, shared among that part's articles; they are not comparable with the first reading's minutes, and the cost below rests on the first reading's.

**Agreement** (`records/agreement.json`, keys under `items`; kappa with a percentile bootstrap interval over the articles, 2,000 resamples). Unit: an article read (n = 138) for eligibility, an article both readers find eligible (n = 34) for the items.

| item | agree | Cohen's kappa (95 % interval) |
| --- | --- | --- |
| eligible or not | 129 of 138 (93 %) | 0.84 (0.73 to 0.94) |
| eligibility code (seven codes) | 108 of 138 (78 %) | 0.69 (0.59 to 0.78) |
| a matching rule stated or not | 33 of 34 (97 %) | 0.92 (0.72 to 1) |
| the matching rule (the set of `match` codes) | 32 of 34 (94 %) | 0.86 (0.64 to 1) |
| the rule where it can be told (with a tool's default and the code) | 26 of 34 (76 %) | 0.60 (0.36 to 0.81) |
| the release stated | 29 of 34 (85 %) | 0.74 (0.53 to 0.94) |
| genes not shared | 21 of 34 (62 %) | 0.52 (0.34 to 0.70) |
| the loss reported | 30 of 34 (88 %) | 0.60 (0.18 to 0.91) |
| an updater or conversion service named | 32 of 34 (94 %) | 0.72 (0 to 1) |
| where the datasets came from (the set of `from` codes) | 22 of 34 (65 %) | 0.59 (0.40 to 0.76) |

The readers agree on what the headline rests on (whether a rule is stated, which release is stated) and disagree most on what the codebook leaves to judgement: whether a tool's documented behaviour codes the genes not shared, which highly variable genes count as the join's features, and where a dataset "downloaded from GEO" came from. The rule where it can be told differs mostly because the second reader opened linked code the first did not (4 articles).

**The third reading** (`practice/third_reading.jsonl`; `records/agreement_disagreements.tsv` holds every disagreement with both quotes and the decision). Each of the 77 disagreements (30 of eligibility, 47 of the items) was read again with both quotes and decided by the codebook: the first reader's code stands in 19, the second's in 57, neither in 1; the codebook does not decide 40 of them, and for each of these the table proposes the codebook's amended wording. The third reading was made by the second reader, so its verdicts lean to its own codes (57 of 76 that took a side); the headline below does not depend on them.

**The headline three ways** (`records/agreement.json`, `headline.sample`; unit: an eligible article of the sample of 134; Wilson intervals at 95 %).

| | first reading | second reading | after the third reading |
| --- | --- | --- | --- |
| eligible articles | 36 | 39 | 37 |
| no matching rule stated | 27 (75 %, 59 to 86) | 30 (77 %, 62 to 87) | 28 (76 %, 60 to 87) |
| no rule even with a tool's default and the linked code | 24 (67 %, 50 to 80) | 24 (62 %, 46 to 75) | 22 (59 %, 43 to 74) |
| a release stated for every input | 2 (6 %, 2 to 18) | 2 (5 %, 1 to 17) | 2 (5 %, 2 to 18) |
| the same among articles joining human or mouse data | 0 of 33 (0 to 10 %) | 0 of 35 (0 to 10 %) | 0 of 33 (0 to 10 %) |
| a release stated for any input or the article's own processing | 7 (19 %, 10 to 35) | 6 (15 %, 7 to 30) | 6 (16 %, 8 to 31) |
| nothing of release or assembly | 22 (61 %, 45 to 75) | 25 (64 %, 48 to 77) | 23 (62 %, 46 to 76) |
| joined by symbol, where the rule can be told | 2 of 12 (17 %, 5 to 45) | 8 of 15 (53 %, 30 to 75) | 7 of 15 (47 %, 25 to 70) |
| the loss reported with a number | 4 (11 %, 4 to 25) | 8 (21 %, 11 to 36) | 8 (22 %, 11 to 37) |

The two releases stated for every input are of Arabidopsis and Drosophila data. The pilot's "rule not stated in 28" counts an article that states one rule and leaves another join unstated (`headline.*.not_stated_for_some_join`: 28, 31 and 29). Over every article read (138, `headline.every_article_read`) the shares move by at most one article.

**A sharper frame** (`records/frame_sharper.json`). On the 138 articles read, with eligibility after the third reading (38 eligible), the condition that the Methods name an integration tool (`sharper.TOOLS`) keeps 30 of the 38 eligible articles (79 %, 64 to 89) and drops 71 of the 100 others (71 %); adding that the article holds an archive accession keeps the same 30 and drops 75 (75 %, 66 to 82), a precision of 30 of 55 (55 %, 42 to 67) against 28 % for the frame as read; requiring a GEO accession instead keeps 27 (71 %) and drops 77. The eligible articles each frame drops state no rule about as often as those it keeps (7 of 8 against 22 of 30 for the tool and accession), so the frame does not favour silent articles; it loses articles whose inputs were counted again from reads or reached through dbGaP or a portal. At the first reader's pace (a median of 4 minutes per eligible article and 2 per other), 300 eligible articles cost about 550 articles and 28 hours per reader under the tool and accession frame, against about 1,090 articles and 46 hours under the frame as read; reading whole Methods sections, as the second reading did, takes two to three times that (`full_methods_factor`). The conditions are applied to the stored texts; Europe PMC's own `METHODS` field and its mined accessions may select differently, and the frame's size per year under the new conditions has not been asked.

## Reproduce

`idtrack-repro experiments submit practice` makes every step below ([Reproducing the paper](../reproduce.md)); its steps:

<!-- steps: practice (generated by `idtrack-repro experiments plan --markdown`; do not edit) -->
| step | what | command | writes | after | cores, memory, time limit | needs |
|---|---|---|---|---|---|---|
| frame_v1_count | the frame's first version: its size per year (Europe PMC's search) | `python -m idtrack_reproducibility.experiments.practice.frame count --day 2026-11-30 --version 1` | `records/frame_2026-11-30_counts.json` |  | 1, 1.5 GB, 0.5 h | network |
| frame_v1 | the frame's first version: its articles and the seeded order of reading | `python -m idtrack_reproducibility.experiments.practice.frame enumerate --day 2026-11-30 --version 1` | `records/frame_2026-11-30.jsonl`, `records/order_2026-11-30.json` | `frame_v1_count` | 1, 1.5 GB, 1 h | network |
| frame_count | the frame (second version): its size per year | `python -m idtrack_reproducibility.experiments.practice.frame count --day 2026-11-30 --version 2` | `records/frame_v2_2026-11-30_counts.json` | `frame_v1` | 1, 1.5 GB, 0.5 h | network |
| frame | the frame (second version): its articles and the seeded order of reading | `python -m idtrack_reproducibility.experiments.practice.frame enumerate --day 2026-11-30 --version 2` | `records/frame_v2_2026-11-30.jsonl`, `records/order_v2_2026-11-30.json` | `frame_count` | 1, 1.5 GB, 0.5 h | network |
| fulltext_fetch | the full text (JATS XML) of every article the readings name | `python -m idtrack_reproducibility.experiments.practice.fulltext fetch --from-readings` | `raw/epmc/fulltext/*.xml` | `frame` | 1, 1.5 GB, 4 h | network |
| packets | each stored text cut into its sections: the reading packets | `python -m idtrack_reproducibility.experiments.practice.fulltext packets --day 2026-11-30 --version 2` | `records/packets/*.md`, `records/packets.jsonl` | `fulltext_fetch` | 1, 1.5 GB, 0.5 h |  |
| inputs_fetch | the GEO series the eligible articles joined: holdings and one gene list each | `python -m idtrack_reproducibility.experiments.practice.inputs fetch` | `records/inputs.jsonl`, `records/bundle_members/*.bin`, `raw/geo/*` | `fulltext_fetch` | 1, 1.5 GB, 2 h | network |
| inputs_read | each input list read as (gene id, symbol) rows | `python -m idtrack_reproducibility.experiments.practice.inputs read` | `records/input_pairs.jsonl`, `records/input_readings.jsonl` | `inputs_fetch` | 1, 9 GB, 0.5 h |  |
| dating | each input list dated by IDTrack | `python -m idtrack_reproducibility.experiments.survey.dating --readings {root}/records/input_readings.jsonl --out {root}/records/{label}/input_datings_{organism}.jsonl --graph {organism}={graph} --organisms {organism}` (per organism: homo_sapiens, mus_musculus) | `records/{label}/input_datings_{organism}.jsonl` | `inputs_read` | 1, 4 GB, 0.5 h | IDTrack |
| join | each article's lists joined by symbol and by gene id, losses and swaps by Ensembl's tables | `python -m idtrack_reproducibility.experiments.practice.inputs join --label {label} --last-release 116 --datings {root}/records/{label}/input_datings_homo_sapiens.jsonl --datings {root}/records/{label}/input_datings_mus_musculus.jsonl` | `records/{label}/joins.jsonl` | `dating` | 1, 7 GB, 0.5 h | IDTrack |
| summary | the reading's tables: eligibility, every item's codes with intervals, examples | `python -m idtrack_reproducibility.experiments.practice.summary --day 2026-11-30 --version 2` | `records/summary_r1.json`, `records/coded_r1.tsv` | `frame`, `frame_v1` | 1, 1.5 GB, 0.5 h |  |
| agreement | the two readings compared item by item, the third reading, the headline three ways | `python -m idtrack_reproducibility.experiments.practice.agreement --day 2026-11-30 --version 2` | `records/agreement.json`, `records/agreement_disagreements.tsv` | `frame` | 1, 1.5 GB, 0.5 h |  |
| frame_sharper | a sharper frame tried on the articles read: what it keeps, drops and would cost | `python -m idtrack_reproducibility.experiments.practice.sharper` | `records/frame_sharper.json` | `agreement`, `fulltext_fetch` | 1, 1.5 GB, 0.5 h |  |
| report | the headline tables and each joined article's losses and swaps | `python -m idtrack_reproducibility.experiments.practice.report --label {label}` | `records/{label}/headline.tsv`, `records/{label}/headline_dated.tsv`, `records/{label}/joins_summary.json` | `summary`, `join` | 1, 1 GB, 0.5 h | IDTrack |
<!-- end of steps -->

Four tables of the package are inputs read by hand from the stored texts, made by no step: `reader_r1.jsonl` (the first reading of the frame's second version), `reader_r1_frame_v1.jsonl` (the articles read under the first version), `reader_r2.jsonl` (the second reading, blind to the first) and `third_reading.jsonl` (the third reading of their disagreements). Europe PMC's search pages and full texts are answers of their day: they come from the deposited store (`IDTRACK_REPRO_RAW_MIRROR`). The headline tables (`PUBLISH` in `steps.py`) are those to compare with a new run.

## Known limitations

- The frame is a text proxy over Europe PMC's section tagging: an article whose Methods are not tagged as such, or that names neither a public source nor a joint analysis in the words of the query, is outside it.
- Open access only: articles of journals without an open licence are not in the frame.
- Only GEO series' lists are reached as inputs; data from portals, ArrayExpress, or reads counted again are coded but not joined.
- The frame's precision is low (27 % in the second version; 4 of 26 in 2025 and 3 of 26 in 2026): 38 eligible articles a year read from these orders means about 1,100 articles read, 2019 giving at most 4 (its stratum holds 14).
- The third reading of the pilot's disagreements was made by one of the two readers; the decisions that move a headline number are those on the eligibility of nine articles, one stated rule, three releases, four losses and eight rules told from the code, and the shares of the matching rule not stated and of the releases stated are within three articles of each other by either reader alone.
- The codebook leaves 40 of the 77 disagreements undecided; `third_reading.jsonl` proposes the amended wording for each, which a full reading would adopt as the codebook's next version.
- A list is one file per series; an article may have used other files of the series (a full matrix, another sample).
- The dating of an input is the dating of one list (the series' own, or its first sample's); samples of one series at two releases are not seen.
