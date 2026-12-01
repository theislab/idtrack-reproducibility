# First results of the truth tables (homo_sapiens)

Both halves of the fold: these counts use no answer of IDTrack.

## 1. Retired named ids (homo_sapiens)

Rows of table (c): 56,298; retired (not listed at 115): 7,501, of which on the reference assembly at their last release 4,591 and on a haplotype or patch 2,910 (counted apart below).

### Reading `d` (the committee's own dated files), reference assembly: 293 retired ids

| committee \ Ensembl's record | gene-level successor | transcript or translation only | none | all |
| --- | --- | --- | --- | --- |
| alive | 21 | 14 | 16 | 51 |
| alive, merged record | 101 | 8 | 4 | 113 |
| committee_withdrawn | 1 | 1 | 5 | 7 |
| committee_merged | 1 | 0 | 0 | 1 |
| committee_no_ensembl | 5 | 10 | 20 | 35 |
| committee_dead_id | 37 | 22 | 27 | 86 |
| all | 166 | 55 | 72 | 293 |

No recorded successor at any level while the committee's gene is alive: 20 of 293 (6.8 %, 95 % interval 4.5 to 10.3); bootstrap over committee identifiers 4.1 to 9.6 %.
Recorded successor at the gene level: 166; only at the transcript or translation level: 55; none: 72.

Of the 20 silent ids: coexisting duplicates (the committee's gene listed and named the same at the last release) 1 of 20 (5.0 %, 95 % interval 0.9 to 23.6); the committee's gene listed then under another name 10 of 20 (50.0 %, 95 % interval 29.9 to 70.1); the committee's gene an id created later 9 of 20 (45.0 %, 95 % interval 25.8 to 65.8).

| silent ids | overlaps the retired id's place | elsewhere | no place at 115's assembly |
| --- | --- | --- | --- |
| coexisting duplicate | 1 | 0 | 0 |
| coexisting, other name | 10 | 0 | 0 |
| created later | 9 | 0 | 0 |

Not a duplicate, the committee's gene created later at the retired id's place: 9 of 293 (3.1 %, 95 % interval 1.6 to 5.7) of all retired ids this reading names; its gene first listed at the next release for 3.

| assembly at the last release | next release on another assembly | retired ids | silent | silent, created later at the place |
| --- | --- | --- | --- | --- |
| GRCh37 | yes | 1 | 0 | 0 |
| GRCh38 | no | 292 | 20 | 9 |

Biotypes of the silent ids, old (at the last release) against new (the committee's gene at 115), the twelve most counted pairs:

| old biotype | new biotype | ids |
| --- | --- | --- |
| protein_coding | protein_coding | 4 |
| lncRNA | lncRNA | 4 |
| lncRNA | protein_coding | 3 |
| processed_pseudogene | processed_pseudogene | 2 |
| transcribed_unitary_pseudogene | protein_coding | 1 |
| protein_coding | lncRNA | 1 |
| transcribed_unprocessed_pseudogene | lncRNA | 1 |
| snoRNA | snoRNA | 1 |
| lincRNA | lncRNA | 1 |
| processed_transcript | transcribed_unprocessed_pseudogene | 1 |
| unitary_pseudogene | protein_coding | 1 |

### Reading `d` (the committee's own dated files), haplotypes and patches: 1 retired ids

| committee \ Ensembl's record | gene-level successor | transcript or translation only | none | all |
| --- | --- | --- | --- | --- |
| alive | 1 | 0 | 0 | 1 |
| all | 1 | 0 | 0 | 1 |

### Reading `a` (Ensembl's display attachment), reference assembly: 4,584 retired ids

| committee \ Ensembl's record | gene-level successor | transcript or translation only | none | all |
| --- | --- | --- | --- | --- |
| alive | 434 | 900 | 2,096 | 3,430 |
| alive, merged record | 109 | 64 | 119 | 292 |
| committee_withdrawn | 10 | 25 | 380 | 415 |
| committee_merged | 1 | 1 | 5 | 7 |
| committee_absent | 1 | 6 | 13 | 20 |
| committee_no_ensembl | 8 | 45 | 281 | 334 |
| committee_dead_id | 33 | 21 | 32 | 86 |
| all | 596 | 1,062 | 2,926 | 4,584 |

No recorded successor at any level while the committee's gene is alive: 2,215 of 4,584 (48.3 %, 95 % interval 46.9 to 49.8); bootstrap over committee identifiers 46.6 to 49.9 %.
Recorded successor at the gene level: 596; only at the transcript or translation level: 1,062; none: 2,926.

Of the 2,215 silent ids: coexisting duplicates (the committee's gene listed and named the same at the last release) 284 of 2,215 (12.8 %, 95 % interval 11.5 to 14.3); the committee's gene listed then under another name 446 of 2,215 (20.1 %, 95 % interval 18.5 to 21.9); the committee's gene an id created later 1,485 of 2,215 (67.0 %, 95 % interval 65.1 to 69.0).

| silent ids | overlaps the retired id's place | elsewhere | no place at 115's assembly |
| --- | --- | --- | --- |
| coexisting duplicate | 196 | 71 | 17 |
| coexisting, other name | 291 | 57 | 98 |
| created later | 1,219 | 84 | 182 |

Not a duplicate, the committee's gene created later at the retired id's place: 1,219 of 4,584 (26.6 %, 95 % interval 25.3 to 27.9) of all retired ids this reading names; its gene first listed at the next release for 653.

| assembly at the last release | next release on another assembly | retired ids | silent | silent, created later at the place |
| --- | --- | --- | --- | --- |
| GRCh37 | no | 1,283 | 664 | 349 |
| GRCh37 | yes | 969 | 414 | 89 |
| GRCh38 | no | 1,071 | 229 | 60 |
| NCBI36 | no | 223 | 169 | 132 |
| NCBI36 | yes | 1,038 | 739 | 589 |

Biotypes of the silent ids, old (at the last release) against new (the committee's gene at 115), the twelve most counted pairs:

| old biotype | new biotype | ids |
| --- | --- | --- |
| protein_coding | protein_coding | 514 |
| IG_pseudogene | IG_V_pseudogene | 272 |
| processed_pseudogene | processed_pseudogene | 251 |
| protein_coding | lncRNA | 124 |
| unprocessed_pseudogene | unprocessed_pseudogene | 75 |
| miRNA | miRNA | 71 |
| protein_coding | transcribed_unprocessed_pseudogene | 62 |
| snoRNA | snoRNA | 56 |
| pseudogene | processed_pseudogene | 53 |
| pseudogene | transcribed_unprocessed_pseudogene | 42 |
| pseudogene | protein_coding | 41 |
| unprocessed_pseudogene | transcribed_unprocessed_pseudogene | 39 |

### Reading `a` (Ensembl's display attachment), haplotypes and patches: 2,910 retired ids

| committee \ Ensembl's record | gene-level successor | transcript or translation only | none | all |
| --- | --- | --- | --- | --- |
| alive | 1,518 | 52 | 1,274 | 2,844 |
| alive, merged record | 18 | 3 | 5 | 26 |
| committee_withdrawn | 1 | 2 | 13 | 16 |
| committee_merged | 0 | 1 | 0 | 1 |
| committee_no_ensembl | 2 | 0 | 21 | 23 |
| all | 1,539 | 58 | 1,313 | 2,910 |

Control, reading `d`: of 42,660 ids alive at 115 on the reference assembly, the committee names the id itself for 42,610 of 42,660 (99.9 %, 95 % interval 99.8 to 99.9); another gene alive at 115 for 28; committee_dead_id 2, committee_merged 3, committee_no_ensembl 3, committee_withdrawn 14.

Control, reading `a`: of 41,948 ids alive at 115 on the reference assembly, the committee names the id itself for 41,300 of 41,948 (98.5 %, 95 % interval 98.3 to 98.6); another gene alive at 115 for 506; committee_absent 3, committee_dead_id 10, committee_merged 5, committee_no_ensembl 65, committee_withdrawn 59.

## 2. Agreement of the two readings (homo_sapiens)

Retired ids on the reference assembly that both readings name: 286; the same committee identifier 282 of 286 (98.6 %, 95 % interval 96.5 to 99.5); the same committee gene today 282 of 286 (98.6 %, 95 % interval 96.5 to 99.5).

## 3. Symbols over time (human)

HGNC's events between consecutive archived complete sets (the year of the later file; the archive begins 2020-07-01):

| year | renamed | withdrawn | merged | reassigned | new |
| --- | --- | --- | --- | --- | --- |
| 2020 | 22 | 2 | 0 | 0 | 127 |
| 2021 | 325 | 22 | 5 | 0 | 725 |
| 2022 | 167 | 1 | 10 | 0 | 313 |
| 2023 | 161 | 6 | 9 | 1 | 565 |
| 2024 | 44 | 5 | 102 | 0 | 175 |
| 2025 | 204 | 3 | 7 | 0 | 863 |
| 2026 | 112 | 2 | 6 | 0 | 711 |

Approved records by the year of their latest symbol change (`date_symbol_changed` of the current file: one change per record, earlier changes of the same record not counted):

| year | records |
| --- | --- |
| 2001 | 78 |
| 2002 | 201 |
| 2003 | 179 |
| 2004 | 405 |
| 2005 | 559 |
| 2006 | 594 |
| 2007 | 460 |
| 2008 | 1,101 |
| 2009 | 372 |
| 2010 | 857 |
| 2011 | 621 |
| 2012 | 1,057 |
| 2013 | 412 |
| 2014 | 833 |
| 2015 | 234 |
| 2016 | 349 |
| 2017 | 331 |
| 2018 | 239 |
| 2019 | 430 |
| 2020 | 141 |
| 2021 | 248 |
| 2022 | 142 |
| 2023 | 147 |
| 2024 | 36 |
| 2025 | 93 |
| 2026 | 120 |

Reassigned symbols by HGNC's files: archive 1, current_vs_previous 232, current_vs_withdrawn 14.

NCBI's table as packaged (homo_sapiens): between consecutive packages, by the year of the later one: a gene id's symbol changed (renamed), a symbol held by another gene id that NCBI's history does not join to the first (reassigned):

(`shared`: a symbol that two NCBI gene ids hold in the same package, counted where the second begins.)

| year | renamed | reassigned | shared |
| --- | --- | --- | --- |
| 2007 | 0 | 0 | 12 |
| 2008 | 1,354 | 15 | 26 |
| 2009 | 2,697 | 27 | 4 |
| 2010 | 2,095 | 30 | 5 |
| 2011 | 1,989 | 13 | 7 |
| 2012 | 1,418 | 11 | 2 |
| 2013 | 1,623 | 27 | 0 |
| 2014 | 4,014 | 12 | 19 |
| 2015 | 778 | 6 | 16 |
| 2016 | 559 | 118 | 47 |
| 2017 | 1,588 | 15 | 19 |
| 2018 | 502 | 3 | 0 |
| 2019 | 916 | 3 | 0 |
| 2020 | 816 | 16 | 0 |
| 2021 | 663 | 3 | 1 |
| 2022 | 460 | 12 | 97 |
| 2023 | 523 | 6 | 0 |
| 2024 | 190 | 1 | 0 |
| 2025 | 517 | 0 | 0 |

## 4. NCBI's fates (homo_sapiens)

NCBI gene ids listed by at least one dated package: 231,521: alive today 193,575, replaced 7,735, discontinued 30,211, unrecorded 0. Replaced ids whose current gene has a committee identifier: 6,572.

