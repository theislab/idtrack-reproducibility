"""Matching across kinds of identifier and data types (docs/experiments/connected.md).

Steps, each a module run by ``python -m idtrack_reproducibility.experiments.connected.<step>``:

- ``census``: from a released graph, every identifier of the databases studied, the releases that attach it and the
  gene it was last attached to; the units are those attached at some release and at the last release under no
  database (needs IDTrack on the path, to read the graph).
- ``fetch``: the files and service answers the truths need, kept in the store (``store``).
- ``truth``: per unit, what the database's own record says (UniProt's lists of secondary and deleted accessions and
  its cross-references; NCBI's gene history and its table to Ensembl; RefSeq's catalogue).
- ``sequence``: per protein unit with a sequence, the genes of the last release whose translation it is.
- ``answers``: IDTrack's answers for the units, named by the package's version (needs IDTrack).
- ``score``: the classes of Figure 6a, with Wilson intervals and a bootstrap over the clusters.
- ``controls``: the negative controls: identifiers the last release's own table connects, through IDTrack at that
  release, against the table.
"""
