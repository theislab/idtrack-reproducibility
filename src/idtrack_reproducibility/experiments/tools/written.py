"""The tables the tools experiment's `score` and `blocks` steps write (`steps.py` declares them with these names). It
holds no declaration, so that the record of family G's sets each table was made from (`families/g/sets_read.py`)
names the tables without a declaration in the code of the steps that write it."""
TABLES = ("followed", "followed_by_distance", "followed_by_successor", "followed_by_region", "followed_by_tier",
          "paired", "readings", "tiers", "adds", "requests", "left_out")
"""The tables of `score`, each `tables/<table>.tsv`."""
TWINS = ("followed", "followed_by_distance", "followed_by_successor", "followed_by_region", "followed_by_tier",
         "paired", "tiers", "adds")
"""The tables of IDTrack's routes written for three halves, each with its sealed twin (`tables/<table>_sealed.tsv`)."""
SCORE = tuple(f"tables/{t}.tsv" for t in TABLES) + ("tables/checks.json",) + tuple(f"tables/{t}_sealed.tsv"
                                                                                   for t in TWINS)
"""Every table `score` writes from G's lines."""
BLOCKS = ("tables/blocks.tsv", "tables/blocks_idtrack.tsv", "tables/blocks_sealed.tsv",
          "tables/blocks_idtrack_sealed.tsv")
"""Every table `blocks` writes from G's lines."""
