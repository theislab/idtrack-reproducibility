# The connected experiment: matching across kinds of identifier and data types

IDTrack's graph holds, for one organism, every identifier of every database that Ensembl attached to a gene at any release. This experiment asks whether the matches the graph makes beyond one release's table are right, judged by truths IDTrack did not write: the databases' own records, the protein's sequence, the gene's place, and the data of two data types measured on the same samples. It also measures where one release's table is already complete (negative controls).

## What it measures

1. **What the graph adds** (Figure 6a). The units are the identifiers of five databases (UniProt reviewed and unreviewed accessions, NCBI gene ids, RefSeq curated and predicted protein accessions; curated and predicted apart) that some Ensembl release attached to a gene of the organism and that the last release (115) attaches under no database, on no assembly. An identifier the last release attaches on an older assembly only (human GRCh37's annotation of 115) is counted apart; so is an old version of a RefSeq accession whose accession, without its version, the last release's table holds. Each unit is classed by route: carried to the right gene, a tie that holds the right gene and another, another gene, answered although the truth is none, rightly unanswered, wrongly unanswered, undecided.
2. **Negative controls**. Every identifier of those databases that Ensembl's table of the last release (BioMart) pairs with a gene, read by IDTrack at that release: IDTrack must answer the table's genes; every difference is listed with its class.
3. **Two data types on the same samples** (support, not truth). The CCLE proteomics table (UniProt accessions and symbols) and DepMap's RNA of the same cell lines (symbols and NCBI gene ids), joined protein row to RNA column by each route; the pairs only one route makes are compared with the pairs every route makes and with a hard null of paralogues.

## The truths

- **The database's own record first.** UniProt (release 2026_04): a secondary accession has its primary's genes (UniProt's Ensembl cross-references); an entry UniProt deleted (`delac_sp.txt`, `delac_tr.txt.gz`) has none, by its maker's declaration; an entry name is read through UniProt's table of names. NCBI: a GeneID is followed through `gene_history` to the current GeneID that replaced it and paired with Ensembl genes by `gene2ensembl`; a withdrawn GeneID has none. RefSeq (release 238): a current accession has its GeneID's genes; an accession no longer in RefSeq has none.
- **Sequence second**, and first where the record does not decide (a live UniProt entry its record pairs with no Ensembl gene): the protein's own sequence (UniProt's current entry; UniSave's last version of a deleted entry; NCBI's record of a RefSeq accession) identical to a translation of the last release, or at least 95 % identical over at least 90 % of its length (DIAMOND), names the gene. A live entry whose protein no translation encodes is undecided.
- **Place**, for NCBI gene ids, a second reading beside NCBI's table: the Ensembl genes of the last release on the same chromosome and strand whose span overlaps the NCBI gene's span (`gene2refseq`) by at least half of the shorter span.
- The truths are crossed with each other (record against sequence, record against place) on both halves of the fold.

## Routes

`today_table` (Ensembl's table of the last release: by the units' definition it answers none of them; read from BioMart's tables to check that), `release_walk` (the release-aware baseline: the genes the identifier's own last release attached it to, then Ensembl's record of gene events walked to the last release by the harness's walk; no graph and no IDTrack), `idtrack_recorded` (`allow_bridges=False`), `idtrack_inferred` (the default). The database's own service is the record itself for UniProt and NCBI: UniProt's ID mapping, asked for a seeded sample of 300 units per stratum, answers what UniProt's files give (`services`), so it is shown as reach and never scored against itself. Every route's answer for every unit is stored under one schema (`derived/score/answers_<organism>_idtrack-<version>.tsv.gz`).

## The design fixed in advance

- **The fold.** Every unit belongs to the open or the sealed half by the paper's salted hash of the identifier string (`common.fold`). IDTrack's accuracy is computed and read on the open half only until the package is frozen; the truths' crossings and the instrument's checks use both.
- **One rule scores one answer**: right when the answer is not empty and every answered gene is in the truth (a tie is right only if all its genes are).
- **Thresholds** (`src/idtrack_reproducibility/experiments/connected/thresholds.toml`, sha256 `7717375e529e59a13625b41a1c22cb87d832665719b7f62c30248d5216da2a24`): sequence identity and coverage; the correlation's minimum samples, variance filter and minimum number of private pairs judged (30); the overlap of place.
- **Intervals**: Wilson for shares; a bootstrap over clusters (the gene the identifier was last attached to; 1,000 draws, seed 20261130). Strata: database, record status, the era of the last attachment.
- **The correlation** (support): Spearman across at least 20 lines; references from the same data (agreed pairs; each agreed protein with the mRNA of its closest paralogue by sequence; random pairs); a route's private pairs judged only when at least 30 lie on the open half, the share wrong bounded by the mixture of the two references.

## How to run it

The steps are modules of `idtrack_reproducibility.experiments.connected` (see the package's docstring for each); `census`, `answers` and `pairs answers` need IDTrack on the path, the others the environment `environments/exp_connected.yml` (this package's Python and DIAMOND). In order, per organism: `census`, `answers` (and `answers --controls`), `truth` (after the census's UniProt accessions have been looked up once in UniProt's list of deleted TrEMBL entries), `sequence fetch_uniprot` and `sequence fetch_refseq` (network, polite: one connection per host, a pause between requests), `sequence match`, `place`, `score`, `controls`, `services`; for the human cell lines `pairs answers`, `pairs paralogues`, `pairs support`.

## What is stored

Everything fetched is kept as fetched in `<data root>/experiments/connected/raw/`, with an appended index `SOURCES.tsv` (address, what was asked, time, bytes, sha256, the server's Last-Modified, status): Ensembl 115's translations (checked against the release's CHECKSUMS), UniProt's current entries per organism, UniSave's versions of a sample of deleted entries, NCBI's summaries of every RefSeq unit and sequences of a sample, UniProt ID mapping's answers for a sample, the CCLE proteomics table and DepMap 24Q4's RNA and model table (checked against figshare's md5). The authorities' files already in the data root's truth folder are read there. Rebuilt from them: the census, the truths, the sequence matches, IDTrack's answers (named by IDTrack's version), the scores. When IDTrack changes, only `answers`, `pairs answers` and the scoring are made again.
