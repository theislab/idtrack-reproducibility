"""Experiment `knowledge`: published gene lists read at their date (docs/experiments/knowledge.md).

Steps (each `python -m idtrack_reproducibility.experiments.knowledge.<step>`):

- `fetch`: every outside file the experiment reads, fetched once into the store's `raw/` with an appended index;
- `tables`: the parsed entries of each collection with the truth the collection writes beside each symbol
  (independent of IDTrack);
- `updaters`: the symbol updaters' answers (HGNChelper, limma `alias2Symbol`, Seurat `UpdateSymbolList`'s rule);
- `answers`: IDTrack's answers, named by the package's version;
- `score`: the classes per route and the rates, from the three above.
"""
