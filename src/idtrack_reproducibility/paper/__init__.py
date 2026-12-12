"""The paper on IDTrack: its numbers, its tables and its figures, made from the stored results (docs/paper.md).

- `values`: the registry of the paper's numbers, their formats and directional rounding, written as
  `generated/values.tex` and `generated/values.json`;
- `numbers`: the numbers and tables the paper states, each read from the file that holds it;
- `tables`: the rows of the paper's tables, written as `generated/<name>.tex`;
- `figures`: the figures, in one style (`figures.style`) and one visual vocabulary (`figures.draw`);
- `after`: the table of analyses made after the opening of the held-out half, one module per part, written as
  `results/paper/after_opening.tsv` and `generated/after_opening.json`;
- `cli`: `idtrack-repro paper`.
"""
