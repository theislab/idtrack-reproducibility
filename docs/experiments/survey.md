# The survey of public deposits

A gene list is written at one annotation release, and the release is rarely recorded with it. IDTrack reads the release off a list's identifiers (`API.date_list`; `API.source_inference` before IDTrack 0.2.0). The survey applies this to the public record: the single-cell series of NCBI's Gene Expression Omnibus (GEO) dated by their feature lists, without fetching a matrix, to measure which releases are in use, how old the annotation is on the day of deposit, how many releases are in use at once, and how often a deposit states its release. This document describes the instrument (`idtrack_reproducibility.experiments.survey`) and its pilot; the full survey has not been run.

## State

Built, piloted on a seeded stratified sample of 288 series ([the pilot](#the-pilot)), and run as a census of the universe of 2026-11-30 ([the census](#the-census)); the census's results are in `<experiments>/survey/records/census/analysis_<label>.json`.

## The frame

**The universe** is the GEO series that NCBI's query service (E-utilities, `db=gds`) finds for a text proxy of single-cell work: `gse[ETYP]` and one of "single cell", "single-cell", scRNA-seq, snRNA-seq, "single nucleus", "single-nucleus" in any field (`frame.UNIVERSE_TERM`). It is enumerated by `esearch` (10,000 identifiers a page) and described by `esummary` (200 series a request): accession, first public date, organisms, the types of the supplementary files, the number of samples. `esummary` refuses a page whose JSON would exceed 10 MB (a series of many thousand samples overflows it); such a page is asked again in ten parts, down to single series (`frame.summaries`). The answers of one day are stored under that day's name: the universe is a snapshot of a day. The proxy has false positives (series of other assays that mention single cells; one earlier survey of GEO found 9.8 % in a manual check of such a query, Puntambekar et al. 2021, PLoS Biol, doi:10.1371/journal.pbio.3001077) and misses series that use none of the words.

**The holdings of a series** are read from two small files of NCBI's file server: the listing of the series' `suppl/` folder (names, dates and sizes rounded to K, M, G) and, where the folder holds a `GSE<n>_RAW.tar`, its `filelist.txt` (each member of the archive with its exact size and type). Every member of a `RAW.tar` is also a file of its own in its sample's folder, `samples/GSM<range>nnn/GSM<n>/suppl/<name>` (the range folder replaces the accession's last three digits by `nnn`, GEO's rule), so a sample's list is fetched without the archive.

**The kind of each file** (`frame.file_kind`), by its name and size:

| kind | name | how the gene list is reached |
| --- | --- | --- |
| `list` | `features`, `genes` or `gene` just before `.tsv`, `.csv` or `.txt` (compressed or not), at most 8 MiB | a file of its own |
| `h5`, `h5ad`, `loom` | HDF5 files: 10x's matrix, AnnData, loom | the group that holds the genes, by byte ranges ([below](#reading-by-byte-ranges)) |
| `bundle` | `.tar.gz`, `.tgz`, `.zip`, `.tar.bz2` | a member of a compressed archive: the archive's head must be read and inflated up to the member |
| `table` | other `.txt`, `.csv`, `.tsv`, `.tab` (compressed or not), `.xls(x)` | a dense table: its header (genes as columns) or its first column (genes as rows, the whole file) |
| `rds` | `.rds`, `.rda`, `.RData`, `.robj`, `.h5seurat`, `.qs` | not without the whole object |
| `mtx`, `barcodes`, `tar`, `other` | a sparse matrix, a barcode list, an uncompressed archive, anything else | no gene list |

**The reach of a series' list** (`frame.holding`) is the best of its files: `alone` (a list is a file of its own, in the series' folder or a sample's), `range` (a list lies only inside an HDF5 file or a compressed bundle), `table` (only a dense table holds the genes), `none` (only R objects, or no file that holds genes).

**A second archive.** ArrayExpress (in BioStudies) holds 81,140 studies of which 1,291 are of the type "RNA-seq of coding RNA from single cells" and 48,110 are imports from GEO (its search and facets API, read 2026-11-30); its files are listed by `api/v1/studies/<accession>/info` and served from `ftp.ebi.ac.uk/biostudies/`, so a second enumerator is a study search, then one info request and one listing per study: for the 1,291 single-cell studies (those imported from GEO left out, since the frame holds them already) about 2,600 requests, under an hour at one a second, before any list is fetched. The Human Cell Atlas portal (Azul) lists files by format (4,148 `tsv.gz`, 1,758 `mtx.gz`, 997 `h5`, 188 `h5ad` among 592,509 files) through its manifests; its contributor-generated matrices vary in format, and its own processing re-expresses data in its pinned reference, as CELLxGENE does. Neither is built.

## The store

Everything the survey fetches lies in the data root's area `<experiments>/survey/raw/` (the location `experiments` of the [configuration](../data.md#layout)), **as fetched, and nothing in it is removed, overwritten or truncated** (`survey.store`):

| where | what |
| --- | --- |
| `<accession>/<file name>` | a file of a series or a sample, under that accession and the file's own name |
| `<accession>/<file name>.range-<a>-<b>` | the bytes `a` to `b` of a file (the head of a SOFT file, a member of a tar, a block of an HDF5 file) |
| `<accession>/_listing_suppl.html` | the listing of the series' `suppl/` folder |
| `<accession>/filelist.txt` | the members of the series' `RAW.tar` |
| `_eutils/<what>.json` | the answers of NCBI's query service (`universe_<day>_esearch_<start>`, `universe_<day>_esummary_<n>`) |
| `<name>.failed-<time>`, `<name>.partial-<time>` | a response that failed (an HTTP status other than 200 or 206, a connection error) or came shorter than its `Content-Length`, under a name of its own |
| `index.jsonl` | one row per request (address, parameters, time, status, seconds, bytes, sha256, the stored name, the error), appended after the bytes are written, never rewritten |
| `headers.jsonl` | the response headers of each request |

A request whose file is stored, or that the server answered 404 (the file is not there), is not asked again; any other failure is asked again by the next pass. The client is family G's ([G, the client](../families/g.md#the-client)), given the survey's two hosts: NCBI's query service at 1.5 requests a second (half of its documented three a second without a key) and NCBI's file server at one request a second (no rate documented), one connection to each, with G's backoff on 429 and 503 and on errors. The User-Agent is a generic client name; no contact address is sent (E-utilities' `tool` is a generic name, without `email`). `store.in_ncbi_hours` tells whether now is in the hours NCBI asks large jobs to keep to (weekends, or 9 pm to 5 am US Eastern on weekdays), and the pilot's fetch waits for them when told (`--ncbi-hours`).

The records the steps derive from the store lie in `<experiments>/survey/records/` and are rebuilt from it.

## Reading by byte ranges

NCBI's file server answers `Range: bytes=a-b` with 206 and the bytes asked (`survey.ranges`):

- **A member of a `RAW.tar`**: `filelist.txt` lists the members in order with their exact sizes, so a member's offset is the sum, over the members before it, of a 512-byte header and the data padded to 512 bytes. One range of the member's header and data is asked; the header's name and size are checked against the list before the bytes are used. Since every member is also a file of its own, this matters only where a sample's folder lacks the file.
- **An HDF5 file** is opened through `ranges.RangeFile`, a read-only file whose reads are served from blocks of 256 KiB, each asked once and stored; h5py reads the datasets that hold the genes (10x's `matrix/features/id` and `name`, or `<genome>/genes` and `gene_names` of its older format; AnnData's `var` index and `var/gene_ids`; loom's `row_attrs`).

What one trial of each cost is in [the pilot](#the-pilot).

## The reader

`reader.read_list` reads a list by its structure, never by the genes it names:

1. gzip and bzip2 are undone by their magic bytes; the text is UTF-8 (undecodable bytes replaced); the delimiter is the tab where the first rows hold one, else the comma, else white space; quotes are removed.
2. The identifier column is the one whose values most often have the form of an Ensembl gene id (`ENS`, a species code, `G`, eleven digits, an optional version), after a genome prefix of a mixed reference (`GRCh38_`, `mm10___`) is set apart; it names the column when at least half the rows have the form. The type column is one of at most 20 distinct values that holds one of 10x's feature types (`Gene Expression`, `Antibody Capture`, ...); the symbol column is the first other column of text that is not a row number.
3. The first row is a header when its cell in the identifier column lacks the column's form; in a list without identifiers, when one of its cells is empty or a column name (`x`, `V1`, `gene...`, `feature...`, `symbol...`, `name...`, `id...`, `ensembl...`, `index`, `row...`, `var...`).
4. The form of the list: `ensembl` (with its organisms, read from Ensembl's table of stable-id prefixes, `ensembl_prefixes.tsv`, from https://www.ensembl.org/info/genome/stable_ids/prefixes.html, fetched 2026-11-30), another identifier scheme (`other:ncbi_gene`, `other:refseq`, `other:flybase`, `other:wormbase`), `symbols`, or `unread`. A version suffix is counted and removed.
5. Set apart, never dated: features whose type is not gene expression; ERCC spike-ins (`ERCC-` and five digits); in a list of Ensembl ids, the ids of another organism than the list's main one (a mixed reference) and the rows whose id has no identifier form (a transgene, a reporter, a custom feature).

A list's organism is the main organism of its Ensembl ids; a list of symbols takes the series' organism when the series has one.

## The dating

`survey.dating` asks IDTrack, for each list whose organism has a graph, `API.date_list(values)` (`API.source_inference(values, mode="release")` on a tree that has it; `words.date`) once on the list's unversioned ids and once on its symbols (IDTrack's documentation, "Dating a list": each distinct identifier counts at every release at which it is an identifier, and the band is the releases the list cannot tell apart from the best by a one-sided sign test). One row per list (`dating.SCHEMA`): the band (its releases, its oldest and newest release and its size; on IDTrack 0.2.0 every release of the dated range), the identifiers found at every release (on a tree with `date_list`, the counts of the kind of identifier dated, `ListDate.by_kind`), the identifiers found anywhere and not at all, the margin, the seconds; and the IDTrack version, commit and graph. Lists of one content (often the samples of one series) are dated once. It runs in the environment of the IDTrack tree with its checkout on the path, is resumable, and writes nothing beside the graphs.

A list is a biotype-filtered subset of one release (10x's references keep protein-coding, lncRNA and immune-receptor genes, without version suffixes), so its count at the releases of its band is below the release's gene count; the band is a statement about which releases the list cannot tell apart, not about the release's whole gene set.

**One release from a band.** A dating is a band, and the band is the datum: a row carries its oldest and newest release (`band_lo`, `band_hi`), never one release standing for it. Where something needs one release (a gene set or a conversion table of one release, a file fetched at one release, an age), it is the band's newest, with the oldest beside it where a table shows it; where IDTrack can read a range, the list is read at the range (the package's own reading). A band is read as its span, from its oldest to its newest release: IDTrack 0.2.0's range is that span, and of 0.1.3's stored datings no list of ids has best-fitting releases that are not consecutive, and 132 of the census's 35,133 lists dated by their symbols (3 of the pilot's 103) have. Two lists date to one release when their bands meet (share a release); a series mixes releases when two of its lists' bands do not meet. The distance between two datings is the least number of releases apart: zero where the bands meet, else from the newer band's oldest release to the older band's newest; a series' distance is the largest among its lists. Of two lists, the older is the one whose newest release is lower, then whose oldest is lower; two lists of equal bands are not ordered, and a comparison that needs an older list leaves such a pair out. An age is the months from the month of a release's date to the month of the deposit's date: from the band's newest release, with the age from its oldest beside it. A check against a stated release holds when the stated release lies in the band. The rules are one module, `experiments/bands.py`, that every experiment reads.

## The stated release

`survey.stated` reads what a series' own metadata says of its annotation, from its SOFT file (`soft/<GSE>_family.soft.gz`: the series record and every sample record), read from its head: a byte range of 4 MiB, inflated as far as it goes. (A series of arrays holds its platforms' and samples' tables in the SOFT file, which reaches gigabytes; a series of sequencing holds none, and 4 MiB is its whole file in most cases; a cut file is marked `soft_partial`.) The fields read are the processing lines, the descriptions, the overall design and the summary (`stated.FIELDS`).

The patterns, the vendor's table and GENCODE's table are data in one file, `stated.tsv`:

- `pattern` rows: regular expressions with named groups: an Ensembl release (`Ensembl 98`, `Homo_sapiens.GRCh38.104.gtf`, `GRCh38.98`, `ftp.ensembl.org/pub/release-98`), a GENCODE release (`GENCODE v32`, `gencode.vM23`), a 10x reference package (`refdata-gex-GRCh38-2020-A`, `GRCh38 (v 3.0.0)`, `mm10-3.0.0`, `2020-A` alone), an assembly only (never read as a release), the version of the vendor's software (never read as a release);
- `vendor` rows: 10x's reference packages with their genome and Ensembl release, as 10x's release notes give them (read from the Internet Archive's copies, whose addresses are in `source`: 1.2.0 Ensembl 84 for GRCh38 and mm10, 82 for hg19; 2.1.0 82 (hg19) and 84 (mm10); 3.0.0 93, hg19 87; 3.1.0 93; 2020-A 98; 2024-A 110);
- `gencode` rows: each GENCODE release with its Ensembl release, from GENCODE's tables of releases (https://www.gencodegenes.org/human/releases.html, .../mouse/releases.html, fetched 2026-11-30).

A series' statement is the set of Ensembl releases its matches give, by organism; a package without a genome takes the vendor's rows of the series' organisms, and a package with two genomes of one organism (GRCh38 and hg19 of 3.0.0) gives both. A series whose patterns give no release is "not stated by pattern" (with the assembly where one is stated), and goes to a seeded sample read by a person (`stated.reading_sample`). Where a release is stated, the pilot asks whether the dating's band holds it: the pilot of the dating's validation.

## The pilot

`python -m idtrack_reproducibility.experiments.survey.pilot <step>` runs the steps in order: `universe`, `sample`, `fetch`, `ranges`, `read`, `stated`; then `survey.dating` in the tree's environment; then `summary`. The sample: seed 20261130, stratified by year of first public date (2015 to 2026) and organism (human alone, mouse alone, any other or several), 8 series per stratum (36 strata, 288 series); per series up to three lists, one per sample (the samples drawn by the seed; a series' own lists where it has them). Shares of the universe are weighted by stratum (a series of a stratum of N series of which n were drawn stands for N / n).

What the pilot found is in `<experiments>/survey/records/summary.json`, written by `survey.summary` from the records alone (the keys named below). The pilot was run on 2026-11-30 against IDTrack 0.1.3 (`ac7fd58`) and its released graphs of human, mouse, pig and rhesus.

| what | the pilot | key |
| --- | --- | --- |
| the universe | 35,430 series (34,783 first public in 2015 to 2026) | `universe` |
| series whose list is a file of its own | 59 of 288; 32 % of the universe weighted by stratum (39 % of the series of expression profiling by sequencing) | `reach`, `reach_hts_expression` |
| the other reaches | an HDF5 file or a compressed bundle 18 %, a dense table only 36 %, none 13 % (weighted) | `reach` |
| lists fetched | 133, none failed; 273 kB median (417 kB at most), 0.39 s median | `fetches` |
| forms | 108 lists of Ensembl ids, 25 without (symbols or other names) | `reader` |
| dated | 104 lists of human, mouse, pig and rhesus; every id found at one release at least; the band of the ids one release in 51 of 94 lists, two in 32 | `dating` |
| ids and symbols | the symbols' band meets the ids' band in 94 of 94 lists (the two bands are equal in 54); the symbols' band is narrower in 40 | `dating.ids_vs_symbols` |
| samples of one series | 32 of 33 series (and organism) whose lists were dated date to one release (their lists' bands meet); one has two lists at 83 to 84 and one at 92 to 93 | `dating.within_series` |
| stated | 32 of 288 series state a release by pattern (11 % weighted); 176 state an assembly only | `stated` |
| dating and statement | on the open half, 2 series are both dated and stated: in 1 the band holds the stated release, in 1 it does not (8 lists: the band of the ids holds it in 3 of 4, of the symbols in 3 of 4) | `validation` |
| reading by ranges | a member of a `RAW.tar`: 1 request, 218 kB; a list in an 80 MB `.tar.gz`: 1 request of 1 MiB; 10x `.h5` of 1.9 and 14.9 MB: 3 and 4 requests, 0.75 and 1.0 MiB; AnnData `.h5ad` of 335 MB and 1.19 GB: 8 requests, 2.0 MB each | `range_trials` |
| dense tables | the heads of 151 tables: 47 hold genes as rows (the whole file is needed), none as columns, 104 neither | `table_heads` |
| the full census, projected | the pilot's design (up to three lists a series): about 120,000 requests, 9.8 GB, 33 hours at the store's rates, 12 core hours of dating; every sample's list: about 163,000 requests, 20 GB, 45 hours, 32 core hours | `projection` |

## The census

`python -m idtrack_reproducibility.experiments.survey.census <step>` goes through every series of the universe in a seeded order (the sha256 of 20261201 and the accession), so that the series done at any moment are a random sample of the universe and a run that stops is a sample, not a bias. Per series: its listing and `filelist.txt`, the head of its SOFT file, and up to three lists, one per sample (drawn by the seed); where a series holds no list of its own, up to three HDF5 files or matrix bundles, one per sample, read by byte ranges (blocks of 1 MiB, at most 16 MiB of one HDF5 file: a file whose features are genomic bins is not a gene list; a bundle's head up to 4 MiB; a bundle is taken only when its name says it is a matrix folder). The first 1,000 series of the order whose list can be reached have every sample's list (at most 200, drawn by the seed), to measure how the samples of one series agree. Steps: `fetch` (the only one that asks a host), then, from the store alone, `read` (each distinct list's ids, symbols and (id, symbol) pairs stored once in `records/census/contents/`), `stated` (each series' statement and its dates: submission, last update, public), `fields` (the release fields an HDF5 file read by ranges carries itself: its attributes and 10x's `features/genome`) and `labels` (which series hold a matrix with their authors' cell labels: an `.h5ad`, or a table whose name says cell metadata beside a matrix).

**Resuming and forcing.** `fetch` skips every series that `records/census/series.jsonl` holds: it is run until that file holds every series of the universe, and run again it asks no host for what it holds; it has no force. The four offline steps resume too: each appends a row for every list or series its output does not hold yet, so that a run that stopped goes on where it stopped and keeps the rows already written. Each declares `--force`, which writes the step's output again from the start into a new file beside it (`<file>.new`, begun empty) that replaces the old file only when the step is complete; the spine adds it whenever it runs a step whose outputs were not made by the present code and inputs (stale, unstamped or incomplete), so that rows written by earlier code are never kept and stamped as current. The dating by overlap and the second frame's and the bulk stratum's `read` and dating by overlap work the same way (`census.output`, `census.replaced`). A forced run that stops leaves the old file in place and its new file is begun again by the next forced run.

**The fold.** Every series is open or sealed by a salted hash of its accession (sealed when the first eight hexadecimal digits of the sha256 of `idtrack-fold-2026-11-30:<accession>` are odd). Everything that scores IDTrack's dating or answers (its validation against stated releases, the cost of a band, the reading by the year of deposit, the row-level check) is computed on the open half only (the pilot's validation is written for the open half, the sealed half without the survey's units on the list of what was seen, and both, each with its judged series and the series left out: the open half into `records/summary.json`, the sealed half and both into `records/summary_sealed.json`, which no table publishes until the fold is opened: [the sealed half](../reproduce.md#the-sealed-half)); the instrument's own measures (the reach, the statements, the dating by overlap, the joins of two lists without a tool) on both.

## The dating by overlap

`survey.overlap` dates each distinct list with no graph and no IDTrack: its ids (and, apart, its symbols) are counted in the gene table of every release of the truth store (`<truth>/<organism>/gtf/genes_<release>.tsv.gz`, from Ensembl's GTF of each release, releases up to the target release, `target.py`; a rerun with `--force`, as the spine runs a stale step, dates every list again into a new file); the band is the releases that a one-sided sign test (level 0.05) does not find fewer than the release with the most (the earliest where tied, `best`), the rule IDTrack's source inference states, applied to the tables. A list is **whole** when it holds at least 90 % of the protein-coding genes on the primary assembly of that release with the most (a vendor's or a pipeline's list holds them all; a detected-genes filter or a list of variable genes drops many); that share is the one use of the release with the most. Dating is claimed for whole lists only, and partial lists and human lists of GRCh37 (the ids' band ends at 75 or before: Ensembl froze that gene set at 75) are reported as rows of their own. This dating is the basis of every distance, stratum and weight of the survey (a series' release, the age of its annotation, the releases in use, the strata of pairs, the coverage by reference); IDTrack's dating stands beside it as a sensitivity.

**A series' release.** The band of a series (per organism) is the intersection of its whole lists' bands, and its release is that band's newest (`release`, the oldest beside it: `release_oldest`); a series two of whose lists' bands do not meet is **mixed** (its samples were made with different references) and is given no release: the tables that place every series at a release (the releases in use by year, the ages, the first figure's table `figure1_series.tsv`, the reading by the year of deposit) place a mixed series at the newest release of its lists' bands, in the column `release_mixed` (the least age any of its lists has), and count the mixed series apart (`mixed`). How far apart a mixed series' lists lie is the series' distance (`front.mixed_series.releases_apart`). **Age**: months from the month of the series' release (Ensembl's release dates) to the month of its first public date, and to its submission date, with the age from the band's oldest release beside it (`age.all_from_oldest`); shares carry 95 % Wilson intervals, medians 95 % bootstrap intervals over series.

## Other guessers

`survey.guessers` runs, in the environment `environments/survey_guessers.yml`, the two published release guessers on the same lists: genevintage (R, CRAN 0.1.3: `detect_release(ids)`; its first row and the rows within its distance) and UCSC Cell Browser's `cbGenes guess` (1.2.22, human and mouse, on the ids and apart on the symbols; its signature files are downloaded by the tool itself into `<experiments>/survey/raw/_tools/cellbrowserData/`). A GENCODE answer is read as the Ensembl release of GENCODE's table.

## What the band costs

`survey.conversions` converts every distinct id and symbol of the dated lists, from each release of any band and without a release, to the target release (`API.convert_many`, one table per release). The analysis gives, per dated list, the share of its identifiers whose answer at the target release differs between the releases of its band (if none, the band costs a user nothing), by kind and length of list; and, learned on half the series and judged on the other, how often reading a list at the release most in use in its year of deposit gives the answer at the newest release of its own band (the conversion tables are of one release each), against reading it today, and how often that release of the year lies in the list's band (`mode_in_band`).

## Two lists, no tool

`survey.pairs` compares two distinct lists of one organism by their own two columns: the symbols present in both under different ids, split by whether the older list's id is in the newer under another symbol (a provable swap); and what a join by id, by symbol, and by id then symbol loses or joins wrongly; named genes and placeholders apart (a placeholder: an Ensembl id, a sequence accession with its version, a clone-based name, NCBI's `LOC`, MGI's `Gm`, a RIKEN clone name). The pairs: per organism, a seeded sample stratified by the distance between the lists' bands by overlap (0 where they meet, 1 to 4, 5 to 9, 10 to 19, 20 and more), and every pair among the shared reference lists (an id set found in at least three series); the older list of a pair is the one of the older band, and a pair of equal bands, having no older list, is not drawn. These joins score no route of IDTrack; each pair's counts are stored with its fold (`records/census/pairs_compared.jsonl`).

## A second frame

`survey.arrayexpress` takes ArrayExpress's studies of the type "RNA-seq of coding RNA from single cells" through BioStudies' search API (imports from GEO left out), their file listings, their IDF files (the protocols' text, read by the same patterns) and up to three gene lists each; read and dated as the census's lists, reported apart (its `read` resumes and declares `--force` as the census's offline steps).

## Bulk RNA sequencing

`survey.bulk` draws a seeded sample of 2,000 GEO series of expression profiling by sequencing with a text or table supplementary file and none of the single-cell words; per series one count table (the smallest whose name says counts), fetched whole up to 30 MiB, else its head; its first column read and dated as a list (its `read` resumes and declares `--force` as the census's offline steps). Its first 50 series are a pilot whose cost decides the rest.

## One series, two references

`survey.instance` chooses, among the census series two of whose whole lists' ids' bands do not meet (a mixed series), the one with the most molecules recorded (the bytes of its samples' matrices), and of it the two samples whose bands do not meet with the most together, the older first; it fetches their matrices and joins the two samples by symbol and by gene id: the 50 largest differences (molecules per million) and how many are one gene under two names (the gene's id carries another symbol in the other sample's list).

## Known limitations

- The universe is a text proxy: it holds series of other assays and misses single-cell series that use none of its words.
- The reach is read from file names and sizes; a file named like a list that holds something else is found only when it is read.
- A list of symbols is dated only when its series names one organism; a mixed reference's second organism is set apart, not dated.
- A list made at a release after the target release (the last release of the graphs and of the truth store's gene tables) cannot be dated at its own release.
- The stated release is read by patterns; a statement in other words is "not stated by pattern" and needs a person's reading.
- In the mode `release` a release counts on the assembly that serves it: human GRCh37 serves releases up to 75, so a list of GRCh37 genes made from a later release of Ensembl's GRCh37 archive (10x's hg19 packages name Ensembl 82 and 87) is dated at 75 or before; in the pilot, 9 lists of 32,738 human genes (3 series) have the band 74 to 75 by their ids and 75 by their symbols.
- The form `symbols` holds every list without Ensembl ids and without a recognised scheme: gene names, and also other schemes' identifiers (NCBI's `LOC` names, a parasite's locus tags, another genome project's ids), which the dating finds at no release.
- A member of a `RAW.tar` that no sample names (a platform's file) has no file of its own; only the archive reaches it.

## Reproduce

`idtrack-repro experiments submit survey` makes every step of the pilot below ([Reproducing the paper](../reproduce.md)); its steps:

<!-- steps: survey (generated by `idtrack-repro experiments plan --markdown`; do not edit) -->
| step | what | command | writes | after | cores, memory, time limit | needs |
|---|---|---|---|---|---|---|
| universe | the universe of the day: GEO's single-cell series by NCBI's query service | `python -m idtrack_reproducibility.experiments.survey.pilot universe --day 2026-11-30` | `records/universe_2026-11-30.jsonl` |  | 1, 1 GB, 0.5 h | network |
| sample | the seeded stratified sample of 288 series | `python -m idtrack_reproducibility.experiments.survey.pilot sample --day 2026-11-30` | `records/pilot_sample.jsonl` | `universe` | 1, 2 GB, 0.5 h |  |
| fetch | per series its listing, SOFT file and up to three gene lists | `python -m idtrack_reproducibility.experiments.survey.pilot fetch --day 2026-11-30` | `records/pilot_series.jsonl`, `records/pilot_fetches.jsonl` | `sample` | 1, 1 GB, 1 h | network |
| ranges | the trials of reading by byte ranges | `python -m idtrack_reproducibility.experiments.survey.pilot ranges --day 2026-11-30` | `records/range_trials.jsonl` | `fetch` | 1, 2 GB, 1 h | network |
| read | every fetched list read by the reader | `python -m idtrack_reproducibility.experiments.survey.pilot read --day 2026-11-30` | `records/readings.jsonl`, `records/lists.jsonl` | `fetch` | 1, 2 GB, 0.5 h |  |
| stated | each series' statement of its release, from its SOFT file | `python -m idtrack_reproducibility.experiments.survey.pilot stated --day 2026-11-30` | `records/stated.jsonl` | `fetch` | 1, 2 GB, 0.5 h |  |
| dating | each list dated by IDTrack | `python -m idtrack_reproducibility.experiments.survey.dating --readings {root}/records/readings.jsonl --out {root}/records/datings_{organism}.jsonl --graph {organism}={graph} --organisms {organism}` (per organism: homo_sapiens, mus_musculus, sus_scrofa, macaca_mulatta) | `records/datings_{organism}.jsonl` | `read` | 1, 4 GB, 0.5 h | IDTrack |
| summary | the pilot's tables from its records | `python -m idtrack_reproducibility.experiments.survey.summary --day 2026-11-30 --release-dates {idtrack_package}/default_config/ensembl_release_dates.json` | `records/summary.json`, `records/summary_sealed.json` | `dating`, `stated`, `ranges` | 1, 2 GB, 0.5 h | IDTrack |
| census_fetch | the census: every series of the universe, its listing, SOFT head and lists | `python -m idtrack_reproducibility.experiments.survey.census fetch --day 2026-11-30 --max-hours 23.2` | `records/census/series.jsonl`, `records/census/fetches.jsonl`, `records/census/range_lists/*/*` | `universe` | 1, 5 GB, 24 h | network |
| census_read | every fetched list read; each distinct content stored once | `python -m idtrack_reproducibility.experiments.survey.census read --day 2026-11-30` | `records/census/readings.jsonl`, `records/census/lists.jsonl` | `census_fetch` | 1, 8 GB, 8 h |  |
| census_stated | every census series' statement and dates | `python -m idtrack_reproducibility.experiments.survey.census stated --day 2026-11-30` | `records/census/stated.jsonl` | `census_fetch` | 1, 4 GB, 4 h |  |
| census_fields | the release fields of the HDF5 files read by ranges | `python -m idtrack_reproducibility.experiments.survey.census fields --day 2026-11-30` | `records/census/file_fields.jsonl` | `census_fetch` | 1, 4 GB, 4 h |  |
| census_labels | which series hold a matrix with their authors' cell labels | `python -m idtrack_reproducibility.experiments.survey.census labels --day 2026-11-30` | `records/census/labels.jsonl` | `census_fetch` | 1, 4 GB, 4 h |  |
| census_overlap | each distinct list dated by overlap with every release's gene table | `python -m idtrack_reproducibility.experiments.survey.overlap --frame census` | `records/census/overlap.jsonl` | `census_read` | 1, 8 GB, 4 h |  |
| census_dating | each census list dated by IDTrack | `python -m idtrack_reproducibility.experiments.survey.dating --readings {root}/records/census/readings.jsonl --out {root}/records/census/datings/idtrack-{label}/{organism}_0of1.jsonl --graph {organism}={graph} --organisms {organism} --shard 0/1` (per organism: homo_sapiens, mus_musculus, sus_scrofa, macaca_mulatta, macaca_fascicularis) | `records/census/datings/idtrack-{label}/{organism}_*.jsonl` | `census_read` | 1, 4 GB, 24 h | IDTrack |
| census_guessers | the two published release guessers on every census list | `python -m idtrack_reproducibility.experiments.survey.guessers run` | `records/census/guessers.jsonl` | `census_read` | 1, 8 GB, 24 h | network, environment `survey_guessers` |
| census_conversions_plan | the strings of the whole lists and the releases to read them at | `python -m idtrack_reproducibility.experiments.survey.conversions plan --label idtrack-{label}` | `records/census/conversions/idtrack-{label}/*/plan.json` | `census_dating`, `census_overlap` | 1, 8 GB, 2 h | IDTrack |
| census_conversions | each string converted from each planned release to the target release | `python -m idtrack_reproducibility.experiments.survey.conversions run --label idtrack-{label} --organism {organism} --graph {graph}` (per organism: homo_sapiens, mus_musculus, sus_scrofa, macaca_mulatta, macaca_fascicularis) | `records/census/conversions/idtrack-{label}/{organism}/none.json.gz` | `census_conversions_plan` | 1, 7 GB, 24 h | IDTrack |
| census_analysis | the census's numbers with their intervals, open and sealed halves apart | `python -m idtrack_reproducibility.experiments.survey.analysis --label idtrack-{label} --release-dates {idtrack_package}/default_config/ensembl_release_dates.json` | `records/census/analysis_idtrack-{label}.json`, `records/census/figure1_series.tsv` | `census_conversions`, `census_guessers`, `census_stated`, `census_fields`, `census_labels`, `arrayexpress_overlap`, `bulk_overlap` | 1, 24 GB, 8 h | IDTrack |
| instance_choose | the instance by rule among the series two of whose lists' bands do not meet | `python -m idtrack_reproducibility.experiments.survey.instance choose` | `records/census/instance.json` | `census_overlap` | 1, 4 GB, 1 h |  |
| instance_opening | the instance's two samples fetched and joined by name and by id | `python -m idtrack_reproducibility.experiments.survey.instance opening --graph {graph:homo_sapiens}` | `records/census/instance_*.json` | `instance_choose` | 1, 12 GB, 4 h | network, IDTrack |
| arrayexpress_fetch | the second frame: ArrayExpress's single-cell studies | `python -m idtrack_reproducibility.experiments.survey.arrayexpress fetch` | `records/arrayexpress/studies.jsonl` |  | 1, 2 GB, 4 h | network |
| arrayexpress_read | the second frame's lists and statements read | `python -m idtrack_reproducibility.experiments.survey.arrayexpress read` | `records/arrayexpress/readings.jsonl`, `records/arrayexpress/stated.jsonl` | `arrayexpress_fetch` | 1, 2 GB, 1 h |  |
| arrayexpress_overlap | the second frame's lists dated by overlap | `python -m idtrack_reproducibility.experiments.survey.overlap --frame arrayexpress` | `records/arrayexpress/overlap.jsonl` | `arrayexpress_read` | 1, 8 GB, 2 h |  |
| bulk_frame | the bulk stratum's frame and its seeded sample of 2,000 (NCBI's hours) | `python -m idtrack_reproducibility.experiments.survey.bulk frame --ncbi-hours` | `records/bulk/universe_2026-12-01.jsonl` |  | 1, 2 GB, 12 h | network |
| bulk_fetch | per sampled series its listing, SOFT head and one count table | `python -m idtrack_reproducibility.experiments.survey.bulk fetch --n 2000` | `records/bulk/series.jsonl` | `bulk_frame` | 1, 4 GB, 12 h | network |
| bulk_read | the count tables' first columns and the statements read | `python -m idtrack_reproducibility.experiments.survey.bulk read` | `records/bulk/readings.jsonl`, `records/bulk/stated.jsonl` | `bulk_fetch` | 1, 4 GB, 2 h |  |
| bulk_overlap | the bulk stratum's lists dated by overlap | `python -m idtrack_reproducibility.experiments.survey.overlap --frame bulk` | `records/bulk/overlap.jsonl` | `bulk_read` | 1, 8 GB, 2 h |  |
<!-- end of steps -->

The universe is the answer of NCBI's query service on the day it names (`--day 2026-11-30`): asked again on a later day, the service answers for that day, so the pilot's universe and sample are made again exactly only from the deposited store (`IDTRACK_REPRO_RAW_MIRROR`). The numbers of [the pilot](#the-pilot) are the keys of `records/summary.json` that its table names: the universe 35,430 series (`universe`); 59 of 288 series with a list as a file of its own (`reach`); 104 lists dated (`dating`); 32 of 288 series stating a release by pattern (`stated`).
