"""The target release: the one Ensembl release that every experiment and the harness ask to and judge at.

`TARGET` is the release that IDTrack's answers are asked to (`to_release`), the release of the truth an answer is
judged against, and the snapshot of IDTrack's graphs that the experiments ask (`graph_<organism>_*_max<TARGET>.npz`).
Every step reads it from here, so that it is stated once; a step that imports this module is stale when it changes.
Releases that are data of an experiment (a counted release, a pinned file, a member of a series of past releases) are
not the target and stay where they are named.
"""

TARGET = 116
