"""Experiment `tools`: the comparison's fair baselines (docs/experiments/tools.md).

Steps, each run as `python -m idtrack_reproducibility.experiments.tools.<step>`:

- `follow`: Ensembl REST's `archive/id` followed to the end: every replacement id the stored responses name that is not
  current is asked in turn until every chain ends in current ids or in an id with no replacement; the responses go to
  the experiment's store (`<experiments>/tools/raw/`), never to family G's.
- `answers`: the followed service's answer to each of G's id lines, from the two stores only (no network).
- `walk`: the converter's walk of Ensembl's recorded events (the stored core tables), the equivalent of the ID History
  Converter's successor history, for the same lines.
- `idtrack`: IDTrack's answers to the same lines with recorded links only and with inferred links (a job).
- `score`: every route scored by the common scorer on the same lines, with the rule of equal truth; the tables.
- `cost`: the cost of asking every stored request again on a later date.
"""
