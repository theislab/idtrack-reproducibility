# First results of the truth tables (homo_sapiens)

Both halves of the fold: these counts use no answer of IDTrack.

## 1. Retired named ids (homo_sapiens)

Rows of table (c): 56,344; retired (not listed at the target): 7,508, of which on the reference assembly at their last release 4,598 and on a haplotype or patch 2,910 (counted apart below).

### Reading `d` (the committee's own dated files), reference assembly: 300 retired ids

| committee \ Ensembl's record | gene-level successor | transcript or translation only | none | all |
| --- | --- | --- | --- | --- |
| alive | 22 | 14 | 16 | 52 |
| alive, merged record | 102 | 8 | 7 | 117 |
| committee_withdrawn | 1 | 1 | 6 | 8 |
| committee_merged | 1 | 0 | 0 | 1 |
| committee_no_ensembl | 5 | 10 | 20 | 35 |
| committee_dead_id | 39 | 20 | 28 | 87 |
| all | 170 | 53 | 77 | 300 |

No recorded successor at any level while the committee's gene is alive: 23 of 300 (7.7 %, 95 % interval 5.2 to 11.2); bootstrap over committee identifiers 4.7 to 10.7 %.
Recorded successor at the gene level: 170; only at the transcript or translation level: 53; none: 77.

Of the 23 silent ids: coexisting duplicates (the committee's gene listed and named the same at the last release) 1 of 23 (4.3 %, 95 % interval 0.8 to 21.0); the committee's gene listed then under another name 13 of 23 (56.5 %, 95 % interval 36.8 to 74.4); the committee's gene an id created later 9 of 23 (39.1 %, 95 % interval 22.2 to 59.2).

| silent ids | overlaps the retired id's place | elsewhere | no place at the target's assembly |
| --- | --- | --- | --- |
| coexisting duplicate | 1 | 0 | 0 |
| coexisting, other name | 13 | 0 | 0 |
| created later | 9 | 0 | 0 |

Not a duplicate, the committee's gene created later at the retired id's place: 9 of 300 (3.0 %, 95 % interval 1.6 to 5.6) of all retired ids this reading names; its gene first listed at the next release for 3.

| assembly at the last release | next release on another assembly | retired ids | silent | silent, created later at the place |
| --- | --- | --- | --- | --- |
| GRCh37 | yes | 1 | 0 | 0 |
| GRCh38 | no | 299 | 23 | 9 |

Biotypes of the silent ids, old (at the last release) against new (the committee's gene at the target), the twelve most counted pairs:

| old biotype | new biotype | ids |
| --- | --- | --- |
| lncRNA | protein_coding | 5 |
| lncRNA | lncRNA | 5 |
| protein_coding | protein_coding | 4 |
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

### Reading `a` (Ensembl's display attachment), reference assembly: 4,590 retired ids

| committee \ Ensembl's record | gene-level successor | transcript or translation only | none | all |
| --- | --- | --- | --- | --- |
| alive | 437 | 898 | 2,096 | 3,431 |
| alive, merged record | 110 | 64 | 121 | 295 |
| committee_withdrawn | 10 | 25 | 381 | 416 |
| committee_merged | 1 | 1 | 5 | 7 |
| committee_absent | 1 | 6 | 13 | 20 |
| committee_no_ensembl | 8 | 45 | 281 | 334 |
| committee_dead_id | 35 | 19 | 33 | 87 |
| all | 602 | 1,058 | 2,930 | 4,590 |

No recorded successor at any level while the committee's gene is alive: 2,217 of 4,590 (48.3 %, 95 % interval 46.9 to 49.7); bootstrap over committee identifiers 46.7 to 49.9 %.
Recorded successor at the gene level: 602; only at the transcript or translation level: 1,058; none: 2,930.

Of the 2,217 silent ids: coexisting duplicates (the committee's gene listed and named the same at the last release) 284 of 2,217 (12.8 %, 95 % interval 11.5 to 14.3); the committee's gene listed then under another name 448 of 2,217 (20.2 %, 95 % interval 18.6 to 21.9); the committee's gene an id created later 1,485 of 2,217 (67.0 %, 95 % interval 65.0 to 68.9).

| silent ids | overlaps the retired id's place | elsewhere | no place at the target's assembly |
| --- | --- | --- | --- |
| coexisting duplicate | 196 | 71 | 17 |
| coexisting, other name | 293 | 57 | 98 |
| created later | 1,219 | 84 | 182 |

Not a duplicate, the committee's gene created later at the retired id's place: 1,219 of 4,590 (26.6 %, 95 % interval 25.3 to 27.9) of all retired ids this reading names; its gene first listed at the next release for 653.

| assembly at the last release | next release on another assembly | retired ids | silent | silent, created later at the place |
| --- | --- | --- | --- | --- |
| GRCh37 | no | 1,283 | 664 | 349 |
| GRCh37 | yes | 969 | 414 | 89 |
| GRCh38 | no | 1,077 | 231 | 60 |
| NCBI36 | no | 223 | 169 | 132 |
| NCBI36 | yes | 1,038 | 739 | 589 |

Biotypes of the silent ids, old (at the last release) against new (the committee's gene at the target), the twelve most counted pairs:

| old biotype | new biotype | ids |
| --- | --- | --- |
| protein_coding | protein_coding | 514 |
| IG_pseudogene | IG_V_pseudogene | 272 |
| processed_pseudogene | processed_pseudogene | 251 |
| protein_coding | lncRNA | 124 |
| unprocessed_pseudogene | unprocessed_pseudogene | 75 |
| miRNA | miRNA | 71 |
| protein_coding | transcribed_unprocessed_pseudogene | 62 |
| snoRNA | snoRNA | 57 |
| pseudogene | processed_pseudogene | 53 |
| pseudogene | transcribed_unprocessed_pseudogene | 42 |
| pseudogene | protein_coding | 41 |
| unprocessed_pseudogene | transcribed_unprocessed_pseudogene | 39 |

### Reading `a` (Ensembl's display attachment), haplotypes and patches: 2,910 retired ids

| committee \ Ensembl's record | gene-level successor | transcript or translation only | none | all |
| --- | --- | --- | --- | --- |
| alive | 1,521 | 49 | 1,274 | 2,844 |
| alive, merged record | 18 | 3 | 5 | 26 |
| committee_withdrawn | 1 | 2 | 13 | 16 |
| committee_merged | 0 | 1 | 0 | 1 |
| committee_no_ensembl | 2 | 0 | 21 | 23 |
| all | 1,542 | 55 | 1,313 | 2,910 |

Control, reading `d`: of 42,653 ids alive at the target on the reference assembly, the committee names the id itself for 42,609 of 42,653 (99.9 %, 95 % interval 99.9 to 99.9); another gene alive at the target for 23; committee_dead_id 2, committee_merged 3, committee_no_ensembl 3, committee_withdrawn 13.

Control, reading `a`: of 42,355 ids alive at the target on the reference assembly, the committee names the id itself for 41,684 of 42,355 (98.4 %, 95 % interval 98.3 to 98.5); another gene alive at the target for 498; committee_absent 3, committee_dead_id 11, committee_merged 5, committee_no_ensembl 97, committee_withdrawn 57.

## 2. Agreement of the two readings (homo_sapiens)

Retired ids on the reference assembly that both readings name: 292; the same committee identifier 288 of 292 (98.6 %, 95 % interval 96.5 to 99.5); the same committee gene today 288 of 292 (98.6 %, 95 % interval 96.5 to 99.5).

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

