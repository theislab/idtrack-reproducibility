"""How published analyses join public single-cell datasets: a seeded sample of open-access articles read with a fixed
codebook, and what each article's own rule of matching genes loses and swaps on its own inputs
(docs/experiments/practice.md).

Modules: `store` (the store of fetched files and the fetcher), `frame` (the query, the frame and the order of reading),
`codebook.md` and `codes` (the codebook, its closed codes and the check of a reading), `fulltext` (the full texts and
the reading packets), `inputs` (the inputs of the coded articles: their gene lists, read and dated with the survey's
machinery), `joins` (each article's rule applied to its own inputs), `summary` (the reading's tables), `report`
(the headline table) and `steps` (the declaration of the steps, run by the spine). The readings are tables of this
package (`reader_r1.jsonl`, `reader_r1_frame_v1.jsonl`), inputs made by no step."""
