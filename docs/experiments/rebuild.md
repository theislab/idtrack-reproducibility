# Rebuilding a release step from two gene sets (an experiment)

Everything IDTrack follows of what became of a gene id comes from Ensembl's stable-id history, a table Ensembl publishes with each numbered release. This experiment asks how well the events of one release step can be rebuilt from the gene models of the two releases alone (their places, transcripts and exons), when no history table is published, and scores every rebuilt link against the record Ensembl did publish for every past step. It needs no answer of IDTrack, except in one comparison: IDTrack's inferred links beside the rebuilt ones on the ids the record retires without a successor.

## What is measured

- **A step** is a mapping session of the release-115 core database (`stable_id_event`, `mapping_session`), crossed between the two GTF releases on its sides where its effect appears in the GTFs (the harness's placement, `harness.make_queries.Truth.sides`). Consecutive releases with no session between them have the same gene ids.
- **A question** is a gene id the step retires: in the GTF of the old side, not in the GTF of the new side. An id present on both sides is not asked.
- **The record, in three tiers.** Tier 1: the other gene ids the retired id's gene events of the session lead to. Tier 2: the genes that hold, on the new side, a transcript or a translation into which one of the retired gene's transcripts or translations leads by an event of the session, or which keeps its id there. An id is *without a recorded successor* only when both tiers are empty. Tier 2 is also scored as a rule of its own (`record_tier2`): a link that Ensembl records at transcript or translation level, before any inference.
- **The rules**, each applied alone to every question, with every gene of the new release as a candidate (`rules.py`):
  - `a_coordinates`: the same sequence, start, end and strand;
  - `b_transcript_set`: the same set of transcript exon chains; `b_one_transcript`: at least one transcript with the same exon chain; `b_transcript_ids`: the same set of transcript ids;
  - `c_overlap_1to1`: the gene with which the retired gene shares the most exonic bases on its strand, where the retired gene is also that gene's best partner among the old release's genes and the shared bases are at least half of each gene's exonic bases;
  - `d_overlap_nm`: every gene with which it shares at least half of one of the two genes' exonic bases (splits and merges);
  - `e_ensembl_published`: a gene holding a transcript that matches one of the retired gene's by the thresholds Ensembl publishes for its own mapping (Ruffier et al. 2017, *Database* bax020: exons the same at 90 % of their bases, transcripts at 25 % of their exon sets), without its penalties for a change of biotype;
  - `span`: every gene whose span overlaps on the strand; `portal`: `a_coordinates` or `b_transcript_ids` to a gene born at the step (the rule of the largest single-cell portal at its migrations);
  - `cascade`: the first of `a`, `b_transcript_set`, `b_one_transcript`, `c`, `d` that links the gene.
  A gene's exonic bases are the union of its transcripts' exons. Across a change of assembly the old genes are first mapped through Ensembl's chain file (`lift.py`; kept where at least half of a gene's exonic bases align in one group), and only `c`, `d`, `e` and `span` apply.
- **Scores** (`score.py`). The headline unit is the retired id: of the ids with a recorded successor (either tier), the share for which a rule links at least one recorded successor (`recorded_found`), and the share for which it links only genes the record does not name (`only_other`); of the ids without one, the share it links at all (`proposes`). Event-level recall is given beside it twice: per event, and per id (each retired id weighing one, shared among its recorded successors), because the record links a multi-copy gene (snoRNAs, rRNAs, miRNA families) to every identical copy elsewhere with a score of 1, and such fan-outs dominate a count of events across a change of assembly. Recall (the share of recorded gene events from a retired id to a gene of the new release that a rule finds), by class of event (`one_to_one`, `split`, `merge`, `split_and_merge`, `into_present`: into a gene that already existed), by the old biotype and by Ensembl's score; agreement (the share of a rule's links that the record at either tier confirms, over the links whose retired id has a recorded successor); every link's verdict (`tier1`, `tier2`, `elsewhere`: the record sends the id to another gene, `silent`: the record gives the id no successor, a candidate for a hole of the record, judged by other instruments); per question, `same`, `part`, `other`, `missed`, `hole`, `none`; per step, the share of its events the cascade rebuilds and the links it adds against the record (the picture for a step whose table was never published). Intervals: Wilson for shares, and a bootstrap over steps (1,000 resamples, seeded).
- **Strata.** The headline is the primary assembly within an assembly; patches and haplotypes are rows of their own, and so is every step across a change of assembly. Within an assembly, agreement of a rule by place with the record is not independent of place (Ensembl's own mapping uses exon overlap); the estimate independent of place is the one across a change of assembly.
- **The fold.** Every question and event carries its unit (the smallest gene id of its lineage, the ids joined by gene-level links of the release-115 dump) and its half (`sealed` when the first eight hexadecimal digits of SHA-256 of `idtrack-fold-2026-11-30:<unit>` give an odd number). Scores are computed on the open half; the control uses both.
- **The control** (`step.py`): for a seeded sample of 3,000 genes present on both sides of each step, the rules applied as if the id were unknown: how often each rule links the gene to itself, and to how many other genes.
- **Across a gap** (`gap.py`): for every retired id within an assembly, the first later release at which a gene absent at the old release has exactly the retired gene's sequence, start, end and strand (a gene removed and brought back under a new id), with what the step itself gave the id.
- **By sequence** (`judge.py`): every link of the cascade, of each rule, of the record's two tiers and of IDTrack's answers, judged against the sequence experiment's table of retired genes (`experiments.sequence`: each retired gene's transcripts aligned to a later genome): `same`, `copy`, `part`, `touch`, `elsewhere`, or the sequence's abstention; at the step's new release where that table holds the gene with that target, else at release 115 (the route's genes carried there by the record).
- **Beside IDTrack** (`answers.py`, `compare.py`): every retired id of the open half without a tier-1 successor is asked from the old release to the step's new release and to release 115, with bridges allowed and with the record alone; the rules' links (carried to 115 by the record) and IDTrack's best genes are compared per id (`both_none`, `only_rule`, `only_idtrack`, `same`, `overlap`, `differ`).

## The design fixed in advance

The thresholds are in `src/idtrack_reproducibility/experiments/rebuild/thresholds.toml` (sha256 `9fa6c9e6a07b2c50a883af36bdbd6597693a89eca8788408b465530ba65c2b99`), written before any link was scored; the sweep of shares it lists is reported as curves and never used to choose a share. Release 116 is never fetched or read.

## How to run it

```
python -m idtrack_reproducibility.experiments.rebuild.fetch --organism homo_sapiens --releases 75-115
python -m idtrack_reproducibility.experiments.rebuild.step --organism homo_sapiens --first 75 --last 115
python -m idtrack_reproducibility.experiments.rebuild.score --organism homo_sapiens
python -m idtrack_reproducibility.experiments.rebuild.gap --organism homo_sapiens
python -m idtrack_reproducibility.experiments.rebuild.answers --organism homo_sapiens --export
PYTHONPATH=<idtrack checkout>:$PYTHONPATH python -m idtrack_reproducibility.experiments.rebuild.answers --organism homo_sapiens --graph <graph file>
python -m idtrack_reproducibility.experiments.rebuild.compare --organism homo_sapiens --version 0.1.3
python -m idtrack_reproducibility.experiments.rebuild.judge --organism homo_sapiens --sequence <the sequence experiment's sequence.tsv.gz>
```

`step` is resumable: a step already written is skipped. Everything but `answers` reads the store and the truth only; `answers --export` writes the ids to ask as a table, so that IDTrack's environment needs no reader of parquet files.

## What is stored

- `<experiments>/rebuild/raw/`: the GTF files as fetched from Ensembl's FTP site over HTTPS (for each release the file with patches and haplotypes where Ensembl publishes one, else the primary assembly's), their folders' listings and `CHECKSUMS`, and the index `SOURCES.tsv` (address, what was asked, path, time, bytes, sha256, Last-Modified, status, the check against `CHECKSUMS`). Kept for good; never fetched twice.
- `<experiments>/rebuild/derived/<organism>/`: the parsed gene models per release and the history dump as a table (rebuilt from the store and the truth when missing).
- `<experiments>/rebuild/products/<organism>/`: the step tables (questions, links, events, control), IDTrack's answers named by its version, and `scores/`.
