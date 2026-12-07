"""The routes of joining: for every gene of release a, the genes of release b a route puts its counts on.

Each route is a file `<route>.tsv` in `routes/<library>/<a>_<b>/` with columns `a_gene` and `answers` (the genes of b,
`;`-joined; empty when the route drops the gene). A route that answers several genes leaves the choice to its user:
it is scored as dropping the gene, with whether the right gene was among its answers (`score.py`).

Routes made here (`write_local`), needing nothing but the two GTFs and Ensembl's history:

- `exact_id`: the gene's id without version, if b has it;
- `exact_symbol`: the gene's name as a matrix holds it (the vendor's feature list: the GTF's `gene_name`, else the id),
  made unique in file order as the common readers do (`gtf.make_unique`), matched exactly to b's names made unique the
  same way;
- `overlap`: the gene of b on the same sequence and strand whose exons overlap the gene's exons by the most bases
  (a tie: all tied genes); within one assembly the coordinates are compared as they are; across assemblies a's exons
  are first lifted to b's assembly by Ensembl's chain file (`lift.py`);
- `ensembl_walk`: Ensembl's history (the core database of the target release, `HISTORY_RELEASE`: mapping sessions and
  gene events) walked from a to b through every session, every successor followed, as the accuracy harness reads it
  (`harness.make_queries.Truth`, `walk_fwd`, neither `living` nor `resurrect`), the ids present in b's GTF.

Hybrids (`hybrid`), the join a careful analyst makes with a matrix that carries both ids and names: the id where b
has it, else the name: `hybrid_exact_symbol` (exact name), `hybrid_<updater>` (the name after that updater).

The release-aware baseline (`release_aware`): the list read with the gene table of its own release (stated here: the
release of a), joined by gene id where b has the id, else Ensembl's record walked to b (`ensembl_walk`). The record's
tiers: `ensembl_walk` is the gene-level record; `ensembl_walk_tiers` adds, for a gene the gene-level record leaves
without a gene at b, its transcripts' and translations' records (`ensembl_walk_tiers`); `release_aware_tiers` is the
baseline on all three tiers. The two-line recipe is `hybrid_<updater>` (by id, else the updated symbol), or
`hybrid_exact_symbol` where no updater is at hand.

Routes made in their own environments, written to the same folder: `idtrack_strict` (IDTrack by recorded links only,
inferred links off, `inference=False`), `idtrack` (with inferred links, the default), `idtrack_symbol` (IDTrack asked the symbol at
release a) by `idtrack_answers.py`; `hgnchelper` and `limma` (each symbol updated, then matched as `exact_symbol`) by
`updaters.R`. The input of both is `a_genes.tsv` (gene id, the name as a matrix holds it).
"""
import bisect
import os

import pandas as pd

from idtrack_reproducibility.experiments.recount import gtf as G
from idtrack_reproducibility.target import TARGET

ROUTE_SOURCES = {
    "exact_id": ("ensembl",), "exact_symbol": ("ensembl",), "overlap": ("ensembl",), "ensembl_walk": ("ensembl",),
    "ensembl_walk_tiers": ("ensembl",),
    # the id where b has it, else Ensembl's record walked (the record of an id b keeps is the id): one source
    "release_aware": ("ensembl",), "release_aware_tiers": ("ensembl",),
    # the id where b has it, else the exact name in b's table: Ensembl's tables alone
    "hybrid_exact_symbol": ("ensembl",),
    "seurat": ("seurat",), "hgnchelper": ("hgnchelper",), "limma": ("limma",),
    # the id where b has it, else the updater's symbol: one source per kind of token
    "hybrid_seurat": ("ensembl", "seurat"), "hybrid_hgnchelper": ("ensembl", "hgnchelper"),
    "hybrid_limma": ("ensembl", "limma"),
    # the ceiling: each gene's molecules' own top gene at b (`score.oracle`); the retired genes' instruments
    "oracle": ("molecules",), "place": ("ensembl",), "sequence": ("ensembl",),
}
"""The sources each route draws its answers from (`experiments/composed.py`): the hybrids of an updater are composed;
IDTrack's routes are named `idtrack...`."""


def matrix_names(genes):
    """The names a matrix of the release holds, in file order: `gene_name`, else the id; made unique."""
    g = genes.sort_values("order")
    names = [n if n else i for n, i in zip(g["gene_name"], g["gene_id"])]
    return pd.Series(G.make_unique(names), index=g["gene_id"].to_numpy())


def exact_id(ga, gb):
    have = set(gb["gene_id"])
    return {g: [g] if g in have else [] for g in ga["gene_id"]}


def exact_symbol(ga, gb):
    na, nb = matrix_names(ga), matrix_names(gb)
    by_name = {n: g for g, n in nb.items()}
    return {g: [by_name[n]] if n in by_name else [] for g, n in na.items()}


def hybrid(by_id, fallback):
    """The careful analyst's join of a matrix that carries both columns: the gene id where release b has it, else the
    fallback route's answer (a symbol, exact or after an updater)."""
    return {g: (v if v else fallback.get(g, [])) for g, v in by_id.items()}


def by_symbol(symbols, gb):
    """Genes of b for updated symbols ({gene of a: symbols `;`-joined}), each matched to b's matrix names."""
    by_name = {n: g for g, n in matrix_names(gb).items()}
    return {g: sorted({by_name[x] for x in s.split(";") if x in by_name}) for g, s in symbols.items()}


def from_updaters(folder, gb):
    """The routes of the symbol updaters (`updaters/<tool>.tsv`, written by updaters.R), matched to b's names."""
    d = os.path.join(folder, "updaters")
    if not os.path.isdir(d):
        return {}
    out = {}
    for f in sorted(os.listdir(d)):
        if f.endswith(".tsv") and f != "versions.tsv":
            u = pd.read_csv(os.path.join(d, f), sep="\t", dtype=str, keep_default_na=False)
            out[f[:-4]] = by_symbol(dict(zip(u["a_gene"], u["updated"])), gb)
    return out


def overlap(ea, eb, genes_a=None):
    """{gene of a: genes of b with the largest exonic overlap on the same sequence and strand}."""
    out = {}
    eb = eb.sort_values(["seqname", "strand", "start"])
    idx = {}
    for (s, st), d in eb.groupby(["seqname", "strand"], sort=False):
        starts = d["start"].to_numpy()
        ends = d["end"].to_numpy()
        # the longest exon bounds how far back an overlapping exon can start
        idx[(s, st)] = (starts, ends, d["gene_id"].to_numpy(), int((ends - starts).max()) + 1)
    for g, d in ea.groupby("gene_id", sort=False):
        if genes_a is not None and g not in genes_a:
            continue
        bp = {}
        for s, st, a0, a1 in zip(d["seqname"], d["strand"], d["start"], d["end"]):
            if (s, st) not in idx:
                continue
            starts, ends, gid, span = idx[(s, st)]
            lo = bisect.bisect_left(starts, a0 - span)
            hi = bisect.bisect_right(starts, a1)
            for k in range(lo, hi):
                ov = min(a1, ends[k]) - max(a0, starts[k]) + 1
                if ov > 0:
                    bp[gid[k]] = bp.get(gid[k], 0) + ov
        if bp:
            best = max(bp.values())
            out[g] = sorted(h for h, v in bp.items() if v == best)
        else:
            out[g] = []
    return out


HISTORY_RELEASE = TARGET  # the core database whose history is walked: the target release's (target.py)
_TRUTH = {}


def ensembl_walk(organism, a, b, genes_a, history=HISTORY_RELEASE):
    from idtrack_reproducibility.harness import make_queries as MQ
    if (organism, history) not in _TRUTH:
        _TRUTH[(organism, history)] = MQ.Truth(organism, history)
    tr = _TRUTH[(organism, history)]
    if a == b:
        return {g: [g] if b in tr.present.get(g, ()) else [] for g in genes_a}
    return {g: sorted(tr.walk_fwd(g, a, b, strict=False)) for g in genes_a}


def _events(organism, history, kinds):
    """Ensembl's events of the given kinds (`transcript`, `translation`) in the core database of `history`:
    {mapping session: {old id: {new ids}}} (a retirement is a new id of None)."""
    import collections
    import gzip
    from idtrack_reproducibility.harness import harness_lib as H
    raw = os.path.join(H.truth_dir(organism), "core")
    f = [x for x in os.listdir(raw) if x.endswith(".stable_id_event.txt.gz") and f"_core_{history}_" in x]
    succ = collections.defaultdict(lambda: collections.defaultdict(set))
    with gzip.open(os.path.join(raw, f[0]), "rt") as fh:
        for line in fh:
            x = line.rstrip("\n").split("\t")
            if x[5] in kinds and x[0] != "\\N":
                succ[int(x[4])][x[0]].add(None if x[2] == "\\N" else x[2])
    return succ


def ensembl_walk_tiers(organism, a, b, genes_a, gene_walk, tx_a, tx_b, history=HISTORY_RELEASE):
    """The second and third tiers of Ensembl's record, for the genes the gene-level walk gives nothing at b: each
    transcript and translation of the gene at a walked through the same sessions (every successor followed), and the
    genes of b that hold the ids reached. A gene the gene-level walk answers keeps that answer."""
    if a == b:
        return dict(gene_walk)
    tr = _TRUTH.get((organism, history))
    if tr is None:
        ensembl_walk(organism, a, a, [], history)
        tr = _TRUTH[(organism, history)]
    sessions = tr.sessions_between(a, b)
    succ = _events(organism, history, {"transcript", "translation"})
    gene_of_b = dict(zip(tx_b["transcript_id"], tx_b["gene_id"]))
    gene_of_b.update({p: g for p, g in zip(tx_b["protein_id"], tx_b["gene_id"]) if p})
    ids_of_a = {}
    for t, g, p in zip(tx_a["transcript_id"], tx_a["gene_id"], tx_a["protein_id"]):
        ids_of_a.setdefault(g, set()).add(t)
        if p:
            ids_of_a[g].add(p)
    out = {}
    for g in genes_a:
        if gene_walk.get(g):
            out[g] = gene_walk[g]
            continue
        fr = set(ids_of_a.get(g, ()))
        for sess in sessions:
            moves = succ.get(sess, {})
            nxt = set()
            for x in fr:
                nxt |= (moves[x] - {None}) if x in moves else {x}
            fr = nxt
        out[g] = sorted({gene_of_b[x] for x in fr if x in gene_of_b})
    return out


def write(route, answers, out):
    os.makedirs(out, exist_ok=True)
    rows = [(g, ";".join(v)) for g, v in answers.items()]
    pd.DataFrame(rows, columns=["a_gene", "answers"]).to_csv(os.path.join(out, f"{route}.tsv"), sep="\t", index=False)


def seurat(names):
    """The toolkit's `UpdateSymbolList` as shipped today (human only), computed from HGNC's complete set of the data
    root by the rule of the knowledge experiment (`experiments.knowledge.updaters.seurat_rule`, checked there against
    HGNC's service): {gene of a: the updated symbol}."""
    from idtrack_reproducibility.experiments.knowledge import names as N
    from idtrack_reproducibility.experiments.knowledge import updaters as U
    hg = N.Hgnc()
    return {g: U.seurat_rule(n, hg, "seurat_today") for g, n in names.items()}


def write_names(ga, out):
    os.makedirs(out, exist_ok=True)
    names = matrix_names(ga)
    pd.DataFrame({"a_gene": names.index, "name": names.to_numpy()}).to_csv(os.path.join(out, "a_genes.tsv"), sep="\t",
                                                                            index=False)
    return os.path.join(out, "a_genes.tsv")


def write_local(ga, ea, gb, eb, a, b, organism, out, walk=True, tx_a=None, tx_b=None, chain=None):
    """The routes made here, in `out`; `a_genes.tsv` there is the step `names`'s alone (`write_names`), read and
    never written again by the routes."""
    names = matrix_names(ga)
    ids, syms = exact_id(ga, gb), exact_symbol(ga, gb)
    write("exact_id", ids, out)
    write("exact_symbol", syms, out)
    write("hybrid_exact_symbol", hybrid(ids, syms), out)
    if chain:
        from idtrack_reproducibility.experiments.recount import lift as LF
        ea = LF.lift_exons(ea, chain)
    write("overlap", overlap(ea, eb), out)
    if organism == "homo_sapiens":
        sym = by_symbol(seurat(names), gb)
        write("seurat", sym, out)
        write("hybrid_seurat", hybrid(ids, sym), out)
    if walk:
        if not os.path.exists(os.path.join(out, "ensembl_walk.tsv")):
            write("ensembl_walk", ensembl_walk(organism, a, b, list(ga["gene_id"])), out)
        from idtrack_reproducibility.experiments.recount import score as SC
        gw = SC.read_answers(os.path.join(out, "ensembl_walk.tsv"))
        write("release_aware", hybrid(ids, gw), out)
        if tx_a is not None and not os.path.exists(os.path.join(out, "ensembl_walk_tiers.tsv")):
            write("ensembl_walk_tiers", ensembl_walk_tiers(organism, a, b, list(ga["gene_id"]), gw, tx_a, tx_b), out)
        if os.path.exists(os.path.join(out, "ensembl_walk_tiers.tsv")):
            write("release_aware_tiers", hybrid(ids, SC.read_answers(os.path.join(out, "ensembl_walk_tiers.tsv"))), out)
    for tool, answers in from_updaters(out, gb).items():
        write(tool, answers, out)
        write(f"hybrid_{tool}", hybrid(ids, answers), out)
    return out
