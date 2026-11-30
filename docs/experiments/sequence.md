# The sequence experiment: Ensembl's record and IDTrack judged by the genes' own sequence

IDTrack follows a gene id through Ensembl's releases by Ensembl's own history of stable ids (**recorded links**, each with Ensembl's mapping score) and, where that record ends, may pass to the gene at the same place that carries the same external identifier next (**inferred links**, IDTrack's bridges); otherwise the id is **unresolved**. The benchmark's harness takes Ensembl's history table as its truth, and its other truth, the place of the gene model, is the very rule by which IDTrack admits a bridge. This experiment judges all three by a truth that neither reads: **the transcripts of the old gene, aligned to the genome of a later release, land on that release's genes or on none.** It needs no assembly mapping, so it judges the organisms whose assemblies changed without one as it judges the others.

Its code is `idtrack_reproducibility.experiments.sequence`, its environment `environments/exp_sequence.yml` (the aligner minimap2, pinned), its tests `tests/test_experiment_sequence.py`, its data `<root>/experiments/sequence/` of the data root (`raw/`, `derived/`, `products/<organism>/`).

## The units

Read from Ensembl's files only (the truth store's GTF gene tables of every release and the history tables of the release-115 core database, through the harness's `Truth`), never from IDTrack (`units.py`):

- **retired ids**: every gene id that a later release no longer lists, taken at the last release that lists it (`L`), with its region there (the reference sequence or a patch) and its **lineage** (the ids Ensembl's events join to it, one cluster for intervals);
- **recorded links**: every event between two different ids, the old id at the release before its session takes effect (`L`), the new one at the first release after it (`T`), with Ensembl's score;
- **the record's second tier**: the transcripts and translations of a retired gene at `L` (the truth store's transcript tables) followed through the transcript- and translation-level events of the same history dump in the sessions between `L` and the next release; the genes of the next release that hold an id the record carries them to are successors Ensembl itself states, though not at the gene level. An id is **without a recorded successor** only when neither the gene-level walk nor this second tier reaches a gene of the target;
- **the fold**: every unit belongs to the open or the sealed half of the development data, by its lineage (sealed when the first eight hexadecimal digits of the SHA-256 of `idtrack-fold-2026-11-30:<smallest gene id of the lineage>` give an odd number; `units.fold`); every table carries the column `fold`. IDTrack's accuracy is read on the open half only until the freeze; the instrument's controls and Ensembl's record, which hold no answer of IDTrack, use both;
- **controls**: genes listed with the same id and version at `L` and at the target (unchanged; where the GTF of `L` writes no versions, no event of a session between them changes the version or joins the id to another), drawn per biotype group with a recorded seed (300 per group and release of the controls), each paired with negatives at the target: its **nearest neighbour** (the gene whose span is closest without sharing an exon base, either strand), its **tandem neighbour** (the nearest such gene on its own strand), an **antisense gene** (on the other strand, its span overlapping the control's), its **nearest paralogue** by Ensembl's own homology (the paralogue of highest identity in the release's BioMart, step `paralogs`; Ensembl computes paralogues for protein-coding genes, IG and TR segments and some small RNAs only) and a **random gene of its biotype group**.

Biotype groups (`units.group`, by Ensembl's biotype names over the releases): `protein_coding`, `lncrna`, `pseudogene`, `small_rna`, `ig_tr` (IG and TR segments with their pseudogenes), `other`.

## The sequence instrument

1. **Sequences** (`fasta.py`): every transcript of the old gene at `L`, from Ensembl's cDNA and ncRNA files of that release (`fasta/<organism>/cdna/*.cdna.all.fa.gz`, `ncrna/*.ncrna.fa.gz`); a transcript table per release (id, gene, biotypes, length, the sha256 of the sequence in upper case).
2. **Alignment** (`align.py`): minimap2, splice-aware (`-x splice:hq`, the transcripts' own strand `-uf`), to the genome of the target's assembly (`*.dna.primary_assembly.fa.gz`, else `*.dna.toplevel.fa.gz` where the assembly has no patches), secondary alignments down to 0.9 of the primary's score. The preset's thresholds of a chain and of an alignment are lowered (`-s 20 -m 15 -n 2`): with the preset's own, Ensembl's small RNA genes of 60 to 80 bases (mitochondrial tRNAs, snoRNAs, miRNA precursors) give no alignment at all; on the transcripts that align either way, the lowered thresholds leave the accepted alignment as it was.
3. **A transcript is aligned** where its best primary alignment reaches 95 % identity (matching bases over aligned columns, introns left out) over 80 % of its length; an **equal copy** is a secondary alignment that passes the same thresholds, scores at least 0.99 of the primary and shares no base with it.
4. **The old gene's answer** (`instrument.gene_evidence`): the union of its aligned transcripts' exonic blocks, per sequence and strand; the exon bases each gene of the target release shares with them on the strand (the target's gene models, merged exons of the main GTF); and the class, by the rules and thresholds family D1 publishes for places:
   - `one`: the only gene held, with at least half of the aligned bases;
   - `dominant`: several held, one told by shares (it holds half of the aligned bases, every other less than half and less than half of what it holds) or by mutual shares (the only gene that holds half of the aligned bases and has half of its own covered);
   - `below_share`, `several`: genes held, none told;
   - `none`: aligned, no gene of the target there;
   - `copies`: a multi-copy gene (below) whose equal copies lie in more than one gene of the target: no gene is named, since which copy the aligner made primary is no evidence;
   - `unaligned`: no transcript aligned (the instrument abstains); `no_sequence`: the release's files hold no transcript of the gene (Ensembl writes no sequence file for some biotypes, e.g. `TEC`).
   
   Beside the class: whether the gene is **multi-copy** (half of its aligned transcripts have an equal copy elsewhere) and the genes holding the copies; and the **stricter tier**: the genes of the target with a transcript of identical sequence (by checksum).
5. **A pair** (the old gene and one gene of the target: a recorded successor, a tool's answer, a control's own gene or its neighbour) is judged (`instrument.judge_pair`): `same` (the gene named), `copy` (a gene holding one of a multi-copy gene's equal copies), `part` (not named, but it holds a fifth of the aligned bases or has a fifth of its own exon bases covered: a split or a merge), `touch` (it holds some bases), `elsewhere`, `no_gene`, `unaligned`, `no_sequence`. **Right by sequence** is `same` or `part`; **strict** is `same`.

Every threshold is in `src/idtrack_reproducibility/experiments/sequence/thresholds.toml`, whose sha256 every product records; a changed value is a new file and a new run.

## The place instrument, beside it

The benchmark's own (`place.py`): family D1's `Locus` used as a library: the old gene's merged exons at `L`, through Ensembl's chain files where the assembly changed (`harness/assembly_map.py`), against the target's gene models by exon bases on the strand, with D1's classes. Gene models come from the truth store (`truth/<organism>/exons/<release>.tsv.gz`) where it holds the release, else from the experiment's table made the same way from the stored GTF (`derived/<organism>/exons/`). It is reported beside the sequence, never in its stead: a bridge is admitted by a rule of place, so place is no outside truth for bridges.

## The controls and the correction

For each release of the controls and each biotype group (`scores/controls.tsv`): the **sensitivity** of the call right (`same` or `part`) and of the strict call on the control's own gene (among the judged: the instrument's abstentions and the multi-copy controls whose own gene is one of equal copies are counted apart), and the **specificity** against each negative and against the hard ones pooled (nearest neighbour, tandem neighbour, antisense gene, nearest paralogue). The rates of recorded links are given raw and corrected for these (Rogan and Gladen), each biotype group by the controls of its group drawn on the old gene's assembly.

## What is scored

From the products and IDTrack's answers (`score.py`; `products/<organism>/scores/`):

- **Ensembl's recorded links** (`links.tsv`, `links_summary.tsv`, `links_by_old_gene.tsv`): each link's verdict at the session's other side (`T`), by Ensembl's score bin (`[0,0.5)`, `[0.5,0.75)`, `[0.75,0.9)`, `[0.9,0.99)`, `[0.99,1]`), within an assembly or across a change, multi-copy old genes apart, with the identical-transcript tier and place's verdict; and per old gene whether its recorded successors include the gene its sequence names.
- **Every route's answer per retired id** (`answers.py`, then `answers.tsv`, `answers_summary.tsv`, by fold): IDTrack (bridges allowed, the default; the best answer's route `recorded` or `inferred`) and IDTrack with Ensembl's history alone (`allow_bridges=False`), both asked from `L` to the target with `explain=True`; the release-aware baseline (the id read at its own release, the benchmark's own walk of the gene-level history table to the target, `Truth.walk_fwd`, broad); the record's second tier walked on to the target; the recipe by symbol (the genes of the target whose name is the old gene's name at `L`, exactly: the gene id itself is no gene of the target). One rule scores every route: an answer of one gene, of several (a tie included) or of none is given the best verdict among its genes against the instrument's answer (one gene named, `copies`, several, none or abstention), and the number of genes is kept beside it. The record's tier of each id (`gene`, `transcript_or_translation`, `none`), the old and the new biotype, and the ties are in the same rows.
- **The headlines** (`headlines.tsv`): each a share with a 95 % interval from a bootstrap over lineages, on the primary assembly (patches apart): recorded links right by sequence within an assembly and across a change (multi-copy old genes apart); old genes whose recorded successors include the gene their sequence names; ids without a recorded successor (after both tiers) that have exactly one gene by sequence; on the open fold, IDTrack's inferred links right by sequence (within an assembly labelled *not independent of place*: aligned transcripts reproduce place; across a change of assembly the estimate independent of place), its recorded answers, where it reaches the gene the record no longer reaches, and the other routes where they answer.
- **The benchmark's undetermined lines** (`undetermined.tsv`): the harness's answers of the released tree left undetermined (the modest run of `r2`, `<modest>/r2/<organism>/harness/outcomes/`) for the scope's retired ids asked to the target, judged by sequence.
- **Place beside sequence** (`place_vs_sequence.tsv`): both instruments' answers for every retired id at the target.

## Running it

In the environment of `environments/exp_sequence.yml` with this repository's `src/` on the path, for each organism:

```
python -m idtrack_reproducibility.experiments.sequence units --organism <o> --scope pilot
python -m idtrack_reproducibility.experiments.sequence paralogs --organism <o>    # the controls' paralogues (BioMart)
python -m idtrack_reproducibility.experiments.sequence plan --organism <o>        # what would be fetched, sizes
python -m idtrack_reproducibility.experiments.sequence fetch --organism <o>
python -m idtrack_reproducibility.experiments.sequence sequences --organism <o>
python -m idtrack_reproducibility.experiments.sequence align --organism <o> --threads 8
python -m idtrack_reproducibility.experiments.sequence evaluate --organism <o>
python -m idtrack_reproducibility.experiments.sequence answers --organism <o> --graph <IDTrack graph file>   # IDTrack's environment
python -m idtrack_reproducibility.experiments.sequence score --organism <o>
```

`projection --organism <o> --releases <first>:<last>` writes the size of the full experiment from Ensembl's listings (`products/<o>/projection.json`). The scope `pilot` (`pipeline.SCOPES`): human, the ids last listed at 97 to 114 (one assembly) and at 75 (the change from GRCh37 to GRCh38), controls drawn at 75 and 112; pig, the ids last listed at 98 to 109, controls at 106.

## The store

Everything fetched lies in `raw/` under its path on Ensembl's FTP (`store.py`), kept for good: fetched once over HTTPS, one connection to one host, a pause between requests, a generic client name; each attempt appended to `raw/SOURCES.tsv` (address, path, time, bytes, sha256, status, the check against the folder's `CHECKSUMS`); a stored file is never fetched again or overwritten, and a failed attempt keeps what arrived under its own name. Folder listings are stored files like any other; a query of a service (BioMart's paralogues) is stored under a path the step chooses from the question (`biomart/release-<R>/<organism>/paralogs_<batch>_<hash of the query>.tsv`). What is derived (`derived/`: transcript tables, exon tables, the aligner's index, the alignments) is rebuilt from `raw/` by the steps above.

## What it cannot judge

- A gene whose sequence the release's files do not hold (`no_sequence`: Ensembl's `TEC` and `artifact` biotypes have no cDNA or ncRNA file) or whose transcripts do not align (`unaligned`): the instrument abstains; both are counted in every table.
- Copies of near-identical sequence (paralogues, tandem copies, repeated small RNAs) align equally well to several places; the old gene is then multi-copy, and a link to another copy is `elsewhere` by place and by sequence alike: such links are reported apart.
- An old gene whose model was an artefact has the truth `none`, so any answer is wrong for it; silence is favoured there, and both the strict and the within-set readings are given.
