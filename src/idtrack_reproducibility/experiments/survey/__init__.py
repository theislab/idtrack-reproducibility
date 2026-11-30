"""The survey of public deposits: the annotation release of the gene lists of public single-cell deposits, read from
their identifiers by IDTrack's source inference, without fetching a matrix (docs/experiments/survey.md).

Modules: `store` (the store of fetched files and the fetcher), `frame` (the universe of series and the reach of each
series' list), `ranges` (reading a list out of a larger file by byte ranges), `reader` (a list to its identifiers),
`stated` (what a deposit's metadata states of its release), `dating` (IDTrack's source inference on each list),
`pilot` (the pilot's steps) and `summary` (the pilot's tables)."""
