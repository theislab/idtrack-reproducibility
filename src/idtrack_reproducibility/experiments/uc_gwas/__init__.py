"""Experiment `uc_gwas`: the genes that association studies reported, read at their date (docs/experiments/uc_gwas.md).

Steps (each `python -m idtrack_reproducibility.experiments.uc_gwas.<step>`; `steps.STEPS` lists them in order):

- `fetch`: the outside files the experiment reads besides the association catalogue (whose file is the `knowledge`
  experiment's), fetched once into the store's `raw/`;
- `units`: one row per (paper, reported string), with its lead variants' places, dates, kind of string and fold;
- `routes`: the answers of every route that reads no IDTrack (the committee's checker, NCBI's records, Ensembl's
  archived gene tables with the recorded history walked, the composite of the careful routes);
- `answers`: IDTrack's answers, named by the package's version;
- `score`: every route against the truths of place and NCBI's dated symbol;
- `examples`: the named cases and the reproducers of the package's faults, by rules fixed before looking;
- `enrich`: the end-to-end demonstration (a trait gene-set library built from the reported genes, used as published);
- `control`: the constraint table of an older assembly joined to current genes (where an id route is safe);
- `report`: the tables a reader sees.
"""
