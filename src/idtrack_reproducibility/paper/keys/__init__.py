"""The declarations of the paper's numbers, one module per part of the paper (`numbers.declarations`).

Each module has `declare(d)`, which declares its numbers with a `numbers.Declare`: the census and the lists that data
are joined to (`dating`); recounted reads, the marker database, joins, the record's facts, the engine and its contests
(`routes`); names in papers and in deposits (`names`); Ensembl's record judged by sequence, the tools, the portal, the
committees' records and the connected identifiers (`record`); identifiers across modalities and models in use
(`use`); the halves of every accuracy side by side and the scorecard (`whole`)."""
from idtrack_reproducibility.paper.keys import dating, names, record, routes, use, whole

MODULES = (dating, routes, names, record, use, whole)
"""The modules, in the order of the paper."""
