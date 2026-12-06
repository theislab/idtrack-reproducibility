"""The tasks of the crossmodal experiment, in the order of the document: each a subpackage with its modules `fetch`
(the inputs, once, into `raw/<task>/`), `units` (the units and the truth) and `routes` (the routes without IDTrack, the
questions to IDTrack and the task's target genes, `target_genes`: what every route's answer is cut to before it is
judged), and where the truth is judged by data, `judge`."""

TASKS = ("legacy", "mutations", "arrays", "guides", "chromatin", "proteomes", "network", "pqtl", "antibodies")
