"""Which routes' rows on held-out units lie in the sealed files until the fold is opened (docs/fold.md, "Which half each
stated number reads", point 3): IDTrack's routes, and the routes the authors composed.

Every experiment declares, where its routes are defined, the sources each route draws its answers from
(`ROUTE_SOURCES`: {route: (source, ...)}). A source is one maker's table or record, as its maker publishes it:
Ensembl's annotation of any release with its recorded history and cross-references (`ensembl`; GENCODE's files are the
same annotation), the naming committee's sets and checker (`committee`), NCBI's gene tables (`ncbi`), UniProt's record
(`uniprot`), an updater's own table (`hgnchelper`, `limma`, `seurat`), another tool's database, a model's own
dictionaries, and IDTrack (`idtrack`). The declaration names one source for each source the route tries in turn for a
token (the next where the one before gives no answer), or reads for one kind of token (an identifier by id and every
other token through an updater). What one source does within itself is one entry: a checker's order (approved, then
previous, then alias symbols), the tiers of Ensembl's record, a name read with or without its letter case, a gene
read by its id or by its name in one release's table. So is a chain that every token passes through, its last step
the join to the target's own table (an updater, a token it does not know kept as it is, then the join).

- `idtrack`: the route reads IDTrack's answers (a source `idtrack`, or a route named `idtrack...`, as every experiment
  names IDTrack's routes);
- `composed`: the route draws on more than one source: the authors chose the sources and their order, so its rows on
  held-out units are treated as IDTrack's;
- `one_source`: the route reads one source, as its maker publishes it; its rows on every half are published.

The rows of a route that is IDTrack's or composed on a half held out (`fold.held_out`) lie in the sealed twins, and so
does every row that compares another route with one (a pair, a difference against it); no published file holds them,
nor a scope of every unit or a tally over both halves of such a route.
"""
IDTRACK = "idtrack"
KINDS = ("idtrack", "composed", "one_source")


def kind(sources):
    """The class of a route that draws on `sources` (a tuple of source names, one per source tried in turn or read
    for one kind of token)."""
    sources = tuple(sources)
    if not sources or not all(isinstance(s, str) and s for s in sources):
        raise ValueError(f"a route draws on at least one named source: {sources!r}")
    if IDTRACK in sources:
        return "idtrack"
    return "composed" if len(set(sources)) > 1 else "one_source"


def kind_of(declared, route):
    """The class of `route` under an experiment's declaration `declared` ({route: sources}). A route named
    `idtrack...` is IDTrack's whatever it carries after the name (a version label, a reading); any other route must be
    declared, so that a route added to an experiment is classed before its rows are written."""
    route = str(route)
    if route.startswith(IDTRACK):
        return "idtrack"
    if route not in declared:
        raise KeyError(f"route {route!r} has no declared sources (ROUTE_SOURCES)")
    return kind(declared[route])


def sealed(declared, route):
    """Whether the rows of `route` on held-out units lie in the sealed twins: it is IDTrack's or composed."""
    return kind_of(declared, route) != "one_source"


def sealed_any(declared, *routes):
    """Whether a row that names several routes (a pair, a route against a baseline) rests on a sealed route; an empty
    or missing name is no route."""
    return any(sealed(declared, r) for r in routes if isinstance(r, str) and r)


def sealed_routes(declared):
    """The declared routes whose rows on held-out units are sealed."""
    return frozenset(r for r in declared if sealed(declared, r))
