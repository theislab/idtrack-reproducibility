# Experiment `uc_lists`: an undated gene list read right

A gene list deposited with its genes named by symbols alone carries no release: the analyst who joins it to newer data, or the curator who must give every row an Ensembl gene id before a portal accepts it, reads each name in some table. This experiment measures, on real symbol-only deposits of public single-cell series, how often each way of reading the names gives each row its own gene, by a truth that IDTrack did not write: the reference list the deposit's counts were made with, which pairs each row with its gene id. Beside IDTrack it runs every careful route a reader could take, and says what each would have needed to know.

## The inputs

- **The deposits** (`frame`): every gene list of the survey's store ([survey.md](survey.md)) of human or mouse, as the survey's fetch records stood when the frame was fixed (`design.toml`, `[frame]`: the first 133 lines of the pilot's record and 3,208 of the census's), read again row by row with the survey's reader. A list enters when the reader finds no column of identifiers, its series names one organism, it holds at least 5,000 rows of gene expression, and it is a list of gene symbols: not when at least 1 % of its tokens are genomic intervals (accessible regions of a multiome or ATAC list) or at least half begin with an Ensembl gene id (ids behind a genome prefix or before a suffix) (`frame.symbol_only_class`). Lists with the same rows are one content.
- **The reference library**: every list of the same store that pairs an Ensembl gene id with a symbol (human or mouse, at least 5,000 rows).
- **The vendor's lists** (`vendor`): six filtered matrices of the vendor's public samples (hg19 1.1.0, GRCh38 1.2.0, 3.0.0 and 2020-A; mm10 1.2.0 and 3.0.0) stripped of their ids, whole and in three parts made from their counts: the genes detected in at least three cells, the 2,000 detected genes of largest variance of log1p counts per 10,000, and 2,000 genes drawn at random (seed 20261130). The partial lists are what a deposit of filtered or variable genes holds.
- **A names-only published table** (`published`): the LINCS L1000 gene table (GSE92742's `gene_info`, 12,328 rows), whose symbols name its genes with no release stated anywhere; its authors' NCBI Gene numbers judge it.
- **End to end** (`endtoend`): one open deposit whose rows the reference reads by order, with its matrix and its authors' labels of cell types (GSE163837, sample GSM4988080), joined to the largest portal's pinned gene reference (its schema 7.0, Ensembl 114).

## The truth

- **T1, the row's identity** (`reference`). For each deposit the library's list that holds its rows: in `order` mode the deposit's symbols, read in order, are an ordered subsequence of the reference's symbol column (a token the reference lacks is set apart as `not_held`), so that each row has the id of its row in the reference; in `set` mode a reference holds at least 99.5 % of the deposit's distinct symbols and a symbol it gives one gene has that gene. A symbol the reference gives several genes is `several` (in `order` mode, unless the deposit holds it as often as the reference, when the order places each). A repeated symbol made unique by a suffix (`.1`, `-1`, `_1`) is read as its stem only where the reference repeats the stem. The `order` mode is the stronger: a list in the order of one reference was written by it. The reference's release is read from its pairs of id and name: the releases of Ensembl's gene tables that hold the largest number of them (the band; clone-based names apart); r* is the band's last release. For the vendor's lists the row's own id is its truth; for the published table, the gene NCBI's own record links today to the authors' number (followed through NCBI's replacements; the authority experiment's `ncbi_fate` table).
- **At release 115**: the T1 gene where release 115 lists it (`alive`); for a retired gene Ensembl's record in three tiers: the gene-level record walked from r* to 115 (`gene_record`), else the transcript- and translation-level record (the gene's transcripts and proteins at r* walked through the events of the 115 core database to the genes of 115 that hold them: `subgene_record`), else `none` (the right answer is no gene).
- **T2, a second truth**: HGNC's dated complete set of the deposit's date (the last set before it; the store's sets begin 2020-07-01) read for the token: the approved symbol there and its Ensembl gene there; MGI's current reports for mouse. T1 is judged against T2 (`agreement.tsv`); neither uses IDTrack.

What the truth cannot decide: a deposit no library list holds (counted apart, with the share its best candidate holds); rows `several` and `not_held`; the name of a gene whose reference is a `set` match where two references would give the name to different genes. A right answer by T1 shows that a route reads a name as the deposit's own reference read it; it is Ensembl's naming of r* read back, judged by identity, not by sequence.

## The routes

Every route gives each row a set of gene ids at 115 (`routes.py`, `answers.py`):

| route | what a reader does | what it needs |
| --- | --- | --- |
| `exact_115` | join the names to a current table (its names; an unnamed gene by its id) | nothing |
| `committee` | the committee's updater (approved, else a unique previous symbol, else a unique alias, else a withdrawn symbol merged into one entry), then the entry's own Ensembl id | the committee's current file |
| `updater_115` | the updater, then the current names | the committee's current file |
| `two_line` | a token that is an Ensembl id by id, every other by `updater_115` | the committee's current file |
| `table_right` | the names read in Ensembl's table of r*, each gene carried to 115 by the gene-level record walked (the release-aware baseline) | the right release and its table |
| `table_right_join` | the same without the walk (kept where release 115 lists the gene) | the right release |
| `table_before`, `table_after` | as `table_right` at the release just before or after the reference's band | a release one off |
| `table_hand` | as `table_right` at the release found by hand: the latest release whose table holds the most of the list's named tokens (every release's table compared) | every release's table |
| `idtrack_undated` | `convert_many` to 115 without a release | IDTrack |
| `idtrack_selfdated` | `source_inference` on the list, then `convert_many` from the first release of its band | IDTrack |
| `idtrack_given` | `convert_many` from r* | IDTrack and the right release |

IDTrack's routes run with inferred links allowed and, apart, with recorded links only (`_recorded`).

## Scoring

One rule scores one answer against the truth of one row (`score.py`): `right` (one gene, the truth's), `wrong` (one other gene), `several` (more than one gene; `several_with_truth` when the truth is among them), `none`. Against a truth `none` an empty answer is `right` and any gene is `unjudged`. `harm` counts rows a route answers wrongly where `exact_115` was right or gave nothing. The rows at issue are those `exact_115` does not get right. Shares carry Wilson 95 % intervals over rows; shares pooled over deposits a bootstrap over series (2,000 resamples); IDTrack's routes against every other route are paired on the same rows. The dating is judged by whether the reference's band holds the release found (`dating.tsv`).

**The sealed fold** (the addendum's rule): a deposit belongs to the half of its series accession, a vendor's list to that of the checksum of its whole list, the published table to that of its file's checksum. IDTrack is run only on the open half; the sealed half's inputs are kept unseen as a regression set for a later version. The routes that use no IDTrack, the truths and the overlap dating are made on both halves.

## The fixed files

`design.toml` holds every choice. Two of its rules were set after the first reading of the frame and before any route was run, and are stated there: the classes of lists that are not gene symbols, and `min_share` 0.995 (at 1.0, the deposits holding a handful of their own features, a transgene or a newer reference's ids, had no reference).

## How to run

`steps.py` lists the steps in order with their inputs, outputs, cost and whether they run IDTrack. `<data>` is the experiment's data root; `<root>` the benchmarks' data root (read only).

```
python -m idtrack_reproducibility.experiments.uc_lists.tables --truth <root>/truth --data <data> --organism homo_sapiens
python -m idtrack_reproducibility.experiments.uc_lists.tables --truth <root>/truth --data <data> --organism mus_musculus
python -m idtrack_reproducibility.experiments.uc_lists.store import --data <data> --from <SOURCES.tsv> ...
python -m idtrack_reproducibility.experiments.uc_lists.store fetch --data <data> <address> ...    # manifest.tsv
python -m idtrack_reproducibility.experiments.uc_lists.frame --survey <root>/experiments/survey --data <data>
python -m idtrack_reproducibility.experiments.uc_lists.vendor --data <data>
python -m idtrack_reproducibility.experiments.uc_lists.published --data <data> --vocabularies-raw <root>/experiments/vocabularies/raw --authority-tables <root>/experiments/authority_record/tables
python -m idtrack_reproducibility.experiments.uc_lists.reference --data <data>
python -m idtrack_reproducibility.experiments.uc_lists.routes --data <data> --truth <root>/truth --authority <root>/experiments/authority_record/raw --survey <root>/experiments/survey
python -m idtrack_reproducibility.experiments.uc_lists.answers --data <data> --organism homo_sapiens --graph <graph>
python -m idtrack_reproducibility.experiments.uc_lists.answers --data <data> --organism mus_musculus --graph <graph>
python -m idtrack_reproducibility.experiments.uc_lists.score --data <data> --version <IDTrack's version>
python -m idtrack_reproducibility.experiments.uc_lists.endtoend --data <data> --survey <root>/experiments/survey --pin <the portal's genes_mus_musculus.csv.gz> --version <IDTrack's version>
```

`routes` reads Ensembl's history through the harness (`IDTRACK_REPRO_CONFIG`) and needs about 12 GB; `answers` runs in IDTrack's environment with the package on the path and a released graph (about 2 GB).

## What is stored

- `raw/`: every file fetched or imported, never overwritten, with `raw/index.tsv` (address, time, bytes, sha256, Last-Modified, status, and for an imported file the source line it came from); a failed response is kept under its own name. `manifest.tsv` in this subpackage lists them with whether each can be fetched again byte for byte.
- `derived/` (rebuildable from `raw/`, the survey's store and the truth folder): `tables/`, `frame/` (`lists.tsv`, `rows/<content>.tsv.gz`), `vendor/`, `published/`, `reference/` (`deposits.tsv`, `candidates.tsv`, `rows/`), `routes/` (per content the routes' answers and the truth; `releases.tsv`), `answers/idtrack_<version>/`, `scores/` (`rows.tsv.gz`, `table.tsv`, `pooled.tsv`, `paired.tsv`, `dating.tsv`, `agreement.tsv`), `endtoend/<series>/`.

When IDTrack changes, only `answers`, `score` and `endtoend` are made again.
