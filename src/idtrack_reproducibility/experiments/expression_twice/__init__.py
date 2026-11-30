"""Truth by expression: the same samples quantified at two releases by their makers (docs/experiments/expression_twice.md).

Steps, each run as `python -m idtrack_reproducibility.experiments.expression_twice.<step>`: `fetch` (the store),
`prepare` (samples, genes, log expression), `fingerprints` (the instrument: controls, null, threshold, partners),
`routes` (the routes' answers; IDTrack's in its own environment by `idtrack_answers.py`), `score`.
"""
