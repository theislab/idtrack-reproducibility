"""Experiment `crossmodal`: tables of other data types joined to today's genes (docs/experiments/crossmodal.md).

Each task is a subpackage (`legacy`, `mutations`, `arrays`, `guides`, `chromatin`, `proteomes`, `network`, `pqtl`,
`antibodies`) with the same shape: its inputs fetched once into the store (`<task>.fetch`), its units with a truth no
identifier table wrote (`<task>.units`), and the answers of every route that reads no IDTrack, with the questions it
asks IDTrack (`<task>.routes`). Three steps are shared by every task:

- `answers`: IDTrack's answers to every task's questions, undated, dated by the table itself, and with recorded links
  only, named by the package's version;
- `score`: every route's verdict per unit; the rates with their intervals, the paired differences with the coalesced
  route, the graph's own contribution, the withdrawn identifiers per database and the denominator of kinds, each on
  the fold's open half, sealed half and both (IDTrack's sealed half and both in sealed twins), and the named cases;
- `report`: the tables a reader sees, per task and across tasks.

The order of every coalesced route and each route's role are fixed in `design.tsv` (its checksum in the document),
read by the tasks' code and the scoring alike.
"""
