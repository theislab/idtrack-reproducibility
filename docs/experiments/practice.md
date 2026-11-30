# How published analyses join public single-cell datasets

An analysis that joins single-cell datasets written at different annotation releases has to decide which row of one dataset is the same gene as which row of another. This experiment measures, in the published literature, how that decision is made and reported: of the open-access articles that analyse two or more single-cell RNA datasets together, how they match genes (by symbol, by gene id, through a tool, by counting the reads again, not stated), whether they state at which annotation release each input was written, what they do with genes not shared, whether they report what was lost, and, where their inputs are public gene lists, what their own rule loses and joins to another gene on their own inputs. It is a survey of practice read with a codebook fixed in advance, made a measurement by applying each article's rule to its inputs. The code is `idtrack_reproducibility.experiments.practice`.

## State

Built and piloted on 40 eligible articles read once ([the pilot](#the-pilot)). The full reading (about 300 articles, each read by two readers) has not been made.

## The frame

**The frame** is the articles that Europe PMC's search (`https://www.ebi.ac.uk/europepmc/webservices/rest/search`) finds for the query `frame.QUERY`, fixed before any article was read:

- the title or abstract names single-cell work: one of "single-cell", "single cell", scRNA-seq, snRNA-seq, "single-nucleus", "single nucleus" (`TITLE_ABS`);
- the Methods name a public source of data: one of "publicly available", "public dataset(s)", "public data", "previously published", "Gene Expression Omnibus", ArrayExpress, "downloaded from", CELLxGENE, "Human Cell Atlas" (`METHODS`);
- the Methods name a joint analysis: one of integration, integrated, integrate, merged, combined, "meta-analysis", "reference mapping", "label transfer", atlas (`METHODS`);
- open access, in PubMed Central, of the type research article, not a preprint (`OPEN_ACCESS:y AND IN_PMC:y AND PUB_TYPE:"research-article" AND NOT SRC:PPR`), published 2019 to 2026 (`PUB_YEAR`).

Open access in PubMed Central is what lets the full text be fetched as XML by identifier (`<PMCID>/fullTextXML`). The query's counts per year and its pages are stored under the day they were asked, so the frame is a snapshot of a day. The query is a proxy: whether an article joins datasets is decided by reading it, and the share of read articles that are eligible is the proxy's precision.

**The order of reading** is, per year, the frame's PMCIDs sorted and shuffled by a generator seeded with 20261130 and the year (`frame.order`). Articles are read in that order, and an article found not eligible is recorded with its reason and replaced by the next one of its year. The pilot reads until 5 articles per year are eligible (40 in all); the full reading continues the same orders to 38 per year (304), so the pilot's articles are the first of the full sample. Shares of the frame are weighted by year: an eligible article of a year whose frame holds N articles, of which n were read, stands for N / n articles (the eligible rate of the read part is taken for the whole year).

## The codebook

The codebook (`practice/codebook.md`) is the whole instruction a reader receives, written before any article was read; its closed codes are `practice/codes.tsv`, and `python -m idtrack_reproducibility.experiments.practice.codes check <reading.jsonl>` refuses a reading with a code it does not list. Its items: eligibility (two or more single-cell RNA datasets analysed together in one space of genes, at least one of them obtained from others; the article's own data joined to public data counts, and is coded apart), the datasets joined and where each came from, how genes were matched (with the quote; what a named tool implies where the text is silent; the linked code where the text is silent), the annotation release stated for the inputs, the genes not shared, the symbol updaters and conversion services used, whether the loss was reported, and what the reader could not tell. Every code other than "not stated" carries its quote. The readings are kept in `<experiments>/practice/readings/reader_<reader>.jsonl`, one object per article; they are made by people, not rebuilt from the store.

| file | sha256 |
| --- | --- |
| `practice/codebook.md` | `d32dd4186a29591e818c2bc20ae5befb084628828ea19c098803caef402f465a` |
| `practice/codes.tsv` | `f75a8c193ed5c90a4c7c1b2981933e1c826a4213edf72992d0b588baa6e4ebe5` |

**Two independent readings** of every article, by readers who do not see each other's codes, are the full design: agreement per item by Cohen's kappa, disagreements resolved by a third reading and counted. The codebook is written for a reader who has only it and the stored full texts.

## The store

Everything the experiment fetches lies in `<experiments>/practice/raw/`, as fetched, and nothing in it is removed, overwritten or truncated; the store is the survey's (`survey.store.Store`, [the survey's store](survey.md#the-store)): a failed or partial response is kept under a name of its own, the index `index.jsonl` (one row per request: address, parameters, time, status, seconds, bytes, sha256, stored name) is only appended to, `headers.jsonl` holds the response headers.

| where | what |
| --- | --- |
| `epmc/search/frame_<day>_count_<year>.json` | the frame's size per year and in all |
| `epmc/search/frame_<day>_<year>_page_<n>.json` | the frame's pages (1,000 articles each, by Europe PMC's cursor) |
| `epmc/fulltext/<PMCID>.xml` | an article's full text (JATS XML) |
| `geo/<accession>/...` | the files of a GEO series an article joined, laid out as the survey lays out its own |
| `code/...` | pages of an article's linked code |

The client is family G's ([G, the client](../families/g.md#the-client)) with the experiment's hosts (`practice.store.HOSTS`): Europe PMC's REST service at one request per second (its documentation names no rate in the pages read; the page `europepmc.org/RestfulWebService` refused the generic client with 403, kept as failed), NCBI's file server as the survey asks it, code hosts at one request per second. The User-Agent is a generic client name; no contact address is sent. Where the survey's store already holds a series' files, they are read from it and not fetched again.

The records derived from the store lie in `<experiments>/practice/records/` and are rebuilt from it: the frame (`frame_<day>.jsonl`), the orders (`order_<day>.json`), the reading packets (`packets/<PMCID>.md`, `packets.jsonl`), the inputs (`inputs.jsonl`, `input_pairs.jsonl`, `input_readings.jsonl`, `input_datings.jsonl`), the joins (`joins.jsonl`), the summary (`summary_<reader>.json`) and the coded table (`coded_<reader>.tsv`).

## The reading

`python -m idtrack_reproducibility.experiments.practice.fulltext fetch --per-year <n>` fetches the head of each year's order; `... fulltext packets` cuts each stored text into its sections and writes a packet per article: the title, the abstract, the data and code availability, every section whose heading names methods, data or analysis, and, from the other sections, the sentences that name genes, symbols, annotation, references, joins or the tools that make them (`fulltext.MARK`); with the accessions and code addresses found in the whole text. A packet is an aid; the codebook decides what is read.

## What the rule did

For the eligible articles whose inputs are GEO series with a gene list that can be fetched alone (`inputs`):

1. `inputs fetch`: each series' holdings (the survey's `frame.series_files`) and one list: the series' own, else that of its first sample by accession (the survey's unit); a list only inside a 10x `.h5` file is read by the survey's byte ranges.
2. `inputs read`: each list's rows as pairs of an unversioned Ensembl gene id and a symbol, as the depositor wrote them (rows of other feature types and spike-ins left out).
3. The dating: `survey.dating` (IDTrack's `source_inference` in the mode `release`) on each list's ids and symbols, in the IDTrack tree's environment, into `records/input_datings.jsonl`.
4. `inputs join`: per article, the lists of its main organism joined by symbol and by gene id (`joins.join`): lost (a list's genes whose key is not in every list), swapped (a symbol in every list whose rows carry ids of two different genes), one gene under another id, and, for the id join, the joined rows whose symbols differ.

**The truth of "two different genes"** is Ensembl's gene tables of every release in the data root (`truth/<organism>/gtf/genes_<release>.tsv.gz`), not IDTrack: two ids listed as genes at one release are two genes; two ids never listed together are one gene when the last place of the earlier and the first place of the later overlap on the strand on one assembly, two genes when they do not, and undecided when the two places are on different assemblies (the assembly that serves a release is read from Ensembl's index of its databases).

## The pilot

(written when the pilot ends)

## Known limitations

- The frame is a text proxy over Europe PMC's section tagging: an article whose Methods are not tagged as such, or that names neither a public source nor a joint analysis in the words of the query, is outside it.
- Open access only: articles of journals without an open licence are not in the frame.
- Only GEO series' lists are reached as inputs; data from portals, ArrayExpress, or reads counted again are coded but not joined.
- The dating of an input is the dating of one list (the series' own, or its first sample's); samples of one series at two releases are not seen.
