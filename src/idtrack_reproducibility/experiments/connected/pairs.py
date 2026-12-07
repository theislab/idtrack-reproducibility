"""The same cell lines on two data types: which protein-mRNA pairs each route makes, and the data's support for them.

Data (fetched once into the store): the CCLE proteomics table of 375 cell lines (``protein_quant_current_normalized
.csv.gz``, rows written as UniProt accessions with a gene symbol; columns ``<CCLE name>_TenPx<nn>``, replicates
averaged) and DepMap's RNA of release 24Q4 (``OmicsExpressionProteinCodingGenesTPMLogp1.csv``, columns written
``SYMBOL (NCBI GeneID)``, rows DepMap model ids; ``Model.csv`` names each model's CCLE name).

Routes, each pairing a protein row with at most one RNA column (several candidates: no pair):

- ``symbol``: the row's gene symbol equal to the column's symbol;
- ``uniprot_geneid``: the accession's NCBI GeneID by UniProt's table of today (``idmapping_selected``) equal to the
  column's GeneID;
- ``ensembl_table``: the accession's genes and the column GeneID's genes by Ensembl's tables of the target (BioMart)
  sharing a gene;
- ``idtrack``: the accession and the column's GeneID each converted by IDTrack to one gene of the target, the same.

Every route reads the accession as written (an isoform accession ``P04637-2`` as such).

The support (thresholds fixed in advance, ``thresholds.toml``, ``[correlation]``): Spearman's rho of a pair across the
lines with both values (at least ``min_samples``). References from the same data: the pairs every route makes
(``agreed``), and a hard null of paralogues (each agreed protein with the mRNA of the gene, other than its own, whose
translation of the target release is most similar to the protein's sequence; DIAMOND) beside random pairs. A route's
private pairs (made by it and by no other route) are judged only when there are at least ``min_private_pairs`` in the
half; the share of them that are wrong is bounded from the mixture of the two references (``bounds``), with a
bootstrap over cell lines. Correlation is support, never the truth of one pair.

The support is written for the open half, the sealed half and both (``fold.halves`` over the accessions; column
``fold``, with the judged units and the units left out as seen). A route's private pairs are private against IDTrack's
pairs too, so every row rests on IDTrack's answers: ``support_<label>.tsv`` holds the open half, its sealed twin
``support_<label>_sealed.tsv`` the sealed half and both. A pair is agreed only where IDTrack makes it too, so the
references rest on IDTrack's answers as well and are drawn within the half whose rows they serve (``references``):
the agreed pairs of the half, the null of paralogues of those pairs and random pairs on their rows, seeded per half
(``half_seed``). ``references_<label>.tsv.gz`` holds the open half's, its sealed twin the sealed half's and both's.

IDTrack's answers are written to ``idtrack_<label>.tsv.gz`` and every file of the support is named by the same label:
the run's label of IDTrack (the installed IDTrack's version under a run of record), which the step passes to both
commands; the installed version is a column of the answers (``package_version``).

    python -m idtrack_reproducibility.experiments.connected.pairs answers <graph.npz> <label>   (needs IDTrack)
    python -m idtrack_reproducibility.experiments.connected.pairs paralogues
    python -m idtrack_reproducibility.experiments.connected.pairs support <label>
"""
import gzip
import hashlib
import os
import re
import subprocess
import sys

import numpy as np
import pandas as pd

from idtrack_reproducibility import words as W
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import sealed_twin as ST
from idtrack_reproducibility.experiments.connected import common as C
from idtrack_reproducibility.experiments.connected import sequence as S
from idtrack_reproducibility.experiments.connected import store
from idtrack_reproducibility.experiments.connected import truth as TR

ORG = "homo_sapiens"
PROT = "ccle/gygi/protein_quant_current_normalized.csv.gz"
RNA = "ccle/depmap_24q4/OmicsExpressionProteinCodingGenesTPMLogp1.csv"
MODEL = "ccle/depmap_24q4/Model.csv"
ROUTES = ("symbol", "uniprot_geneid", "ensembl_table", "idtrack")
# The sources each route reads (`experiments/composed.py`; IDTrack's routes are IDTrack's by name): the data's own
# symbols, UniProt's table, Ensembl's tables: one source each, none composed. Every row of this experiment's summaries
# rests on IDTrack's pairs (a private pair is private against IDTrack's), so every held-out row is sealed.
ROUTE_SOURCES = {"symbol": ("dataset",), "uniprot_geneid": ("uniprot",), "ensembl_table": ("ensembl",)}
SENSITIVITY = ("idtrack_base",)  # IDTrack given the accession without its isoform suffix (``P04637-2`` as ``P04637``)
SEED = 20261130
"""The fixed seed of the random pairs; each half draws with its own seed derived from it (`half_seed`)."""


def load_protein():
    p = pd.read_csv(store.stored(PROT))
    ann = list(p.columns[:6])
    samples = [c for c in p.columns[6:] if not c.endswith("_Peptides")]
    values = p[samples].T
    values.index = [c.rsplit("_TenPx", 1)[0] for c in samples]
    values = values.groupby(level=0).mean().T  # replicates of a line averaged
    meta = p[ann].copy()
    meta["row"] = np.arange(len(p))
    meta["Uniprot_Acc"] = meta.Uniprot_Acc.astype(str)
    meta["Gene_Symbol"] = meta.Gene_Symbol.fillna("").astype(str)
    return meta, values


def load_rna():
    r = pd.read_csv(store.stored(RNA), index_col=0)
    models = pd.read_csv(store.stored(MODEL), dtype=str)
    ccle = dict(zip(models.ModelID, models.CCLEName))
    r.index = [ccle.get(m, "") for m in r.index]
    r = r[r.index != ""]
    r = r.groupby(level=0).mean()
    cols = []
    for c in r.columns:
        m = re.match(r"^(.*) \((\d+)\)$", c)
        cols.append((c, m.group(1) if m else c, m.group(2) if m else ""))
    return r, pd.DataFrame(cols, columns=["column", "symbol", "geneid"])


def single(cands):
    cands = set(cands)
    return next(iter(cands)) if len(cands) == 1 else ""


def route_pairs(meta, rcols, idtrack_prot=None, idtrack_rna=None, idtrack_base=None):
    by_sym = rcols.groupby("symbol").column.apply(set).to_dict()
    by_gid = rcols.groupby("geneid").column.apply(set).to_dict()
    idm, _names = TR.read_idmapping(ORG)
    from idtrack_reproducibility.experiments.connected.score import biomart_table

    sp, tr = biomart_table(ORG, "uniprot_reviewed"), biomart_table(ORG, "uniprot_unreviewed")
    ent = biomart_table(ORG, "ncbi_gene")
    gene_cols = {}
    for c, gid in zip(rcols.column, rcols.geneid):
        for g in ent.get(gid, ()):
            gene_cols.setdefault(g, set()).add(c)
    out = pd.DataFrame({"row": meta.row, "accession": meta.Uniprot_Acc, "symbol": meta.Gene_Symbol})
    out["symbol_pair"] = [single(by_sym.get(s, ())) if s else "" for s in meta.Gene_Symbol]
    out["uniprot_geneid_pair"] = [single(set().union(*[by_gid.get(g, set()) for g in idm.get(a, (set(), set()))[1]]))
                                  for a in meta.Uniprot_Acc]
    ens = []
    for a in meta.Uniprot_Acc:
        genes = sp.get(a, set()) | tr.get(a, set())
        ens.append(single(set().union(*[gene_cols.get(g, set()) for g in genes])) if genes else "")
    out["ensembl_table_pair"] = ens
    if idtrack_prot is not None:
        rna_by_gene = {}
        for c, g in idtrack_rna.items():
            if g:
                rna_by_gene.setdefault(g, set()).add(c)
        out["idtrack_pair"] = [single(rna_by_gene.get(idtrack_prot.get(a, ""), ())) if idtrack_prot.get(a) else ""
                               for a in meta.Uniprot_Acc]
        base = [a.split("-")[0] for a in meta.Uniprot_Acc]
        idtrack_base = idtrack_base or {}
        out["idtrack_base_pair"] = [single(rna_by_gene.get(idtrack_base.get(b, ""), ())) if idtrack_base.get(b) else ""
                                    for b in base]
    return out


def answers(graph_path, label):
    from idtrack import API

    from idtrack_reproducibility.experiments.connected.answers import package_version

    version = package_version()
    api = API.load(graph_path)
    meta, _ = load_protein()
    _, rcols = load_rna()
    rows = []
    # the column as written is one batch (as a user converts it); the accessions without their isoform suffix are
    # another (a batch's reading of ``-<n>`` suffixes depends on what else it holds: copies made unique)
    for what, ids, db in (("protein", sorted(set(meta.Uniprot_Acc)), None),
                          ("protein_base", sorted({a.split("-")[0] for a in meta.Uniprot_Acc}), None),
                          ("rna", sorted(set(g for g in rcols.geneid if g)), "EntrezGene")):
        for q, r in zip(ids, api.convert_many(ids, from_database=db)):
            best = r.view("best") if r.candidates else ()
            rows.append(dict(side=what, identifier=q, status=r.status,
                             best_genes=C.join_set(C.base_id(c.gene) for c in best),
                             bridges="" if W.most_bridges(best) is None else (W.most_bridges(best) or 0)))
    df = pd.DataFrame(rows)
    df["package_version"] = version
    C.write_tsv(df, os.path.join(C.derived_dir("pairs"), f"idtrack_{label}.tsv.gz"))
    print(df.groupby(["side", "status"]).size().to_string())


def paralogues():
    """Each protein's closest paralogue among the genes of the target (DIAMOND), from its current UniProt sequence."""
    meta, _ = load_protein()
    cur = store.stored(f"uniprot/proteome/{ORG}_current.fasta.gz")
    seqs = {}
    with gzip.open(cur, "rt") as fh:
        for name, seq in S.read_fasta(fh):
            acc = name.split("|")[1] if "|" in name else name.split()[0]
            seqs[acc] = seq
    work = C.derived_dir("pairs", "diamond")
    qfa = os.path.join(work, "proteins.fa")
    with open(qfa, "w") as fo:
        for a in sorted(set(meta.Uniprot_Acc)):
            base = a.split("-")[0]
            if base in seqs:
                fo.write(f">{a}\n{seqs[base]}\n")
    _by_seq, genes_of, pep = S.translations(ORG)
    db = os.path.join(C.derived_dir("sequence", ORG), "pep_target")
    if not os.path.exists(db + ".dmnd"):  # made whole or not at all (`sequence.makedb`)
        S.makedb(pep, db)
    hits = os.path.join(work, "hits.tsv")
    subprocess.run([os.environ.get("DIAMOND", "diamond"), "blastp", "-q", qfa, "-d", db, "-o", hits, "--sensitive",
                    "--max-target-seqs", "50", "--threads", "8", "--quiet", "--outfmt", "6", "qseqid", "sseqid",
                    "pident", "bitscore"], check=True)
    h = pd.read_csv(hits, sep="\t", header=None, names=["q", "s", "pident", "bitscore"])
    h["gene"] = [genes_of.get(s, ("", False))[0] for s in h.s]
    h = h.sort_values(["q", "bitscore"], ascending=[True, False])
    rows = []
    for q, part in h.groupby("q", sort=False):
        genes = list(dict.fromkeys(part.gene))  # by falling score
        rows.append(dict(accession=q, own_gene=genes[0] if genes else "", paralogue=genes[1] if len(genes) > 1 else "",
                         paralogue_identity=part[part.gene == genes[1]].pident.max() if len(genes) > 1 else ""))
    C.write_tsv(pd.DataFrame(rows), os.path.join(C.derived_dir("pairs"), "paralogues.tsv.gz"))


def spearman_rows(P, R, min_n):
    """Spearman's rho of the rows of P with the rows of R (same shape), over the columns both hold."""
    out = np.full(len(P), np.nan)
    from scipy.stats import spearmanr

    for i in range(len(P)):
        ok = ~(np.isnan(P[i]) | np.isnan(R[i]))
        if ok.sum() >= min_n:
            out[i] = spearmanr(P[i][ok], R[i][ok]).statistic
    return out


def bounds(private, agreed, null):
    """Bounds on the share of wrong pairs among ``private``: the mixture weight w with
    F_private(t) = (1 - w) F_agreed(t) + w F_null(t), solved at thresholds t from the 10th to the 90th percentile of
    the agreed pairs; returned as (lowest, at the agreed median, highest), each clipped to [0, 1]. With no private
    pair, or no reference of either kind (a half with no agreed pair, as where the answers on it are empty), nothing
    is bounded: all three are NaN."""
    private, agreed, null = (np.asarray(x)[~np.isnan(x)] for x in (private, agreed, null))
    if len(private) == 0 or len(agreed) == 0 or len(null) == 0:
        return (np.nan, np.nan, np.nan)
    ws = []
    for q in np.linspace(0.1, 0.9, 17):
        t = np.quantile(agreed, q)
        fa, fn, fp = (np.mean(x <= t) for x in (agreed, null, private))
        if fn - fa > 0.05:
            ws.append(min(1.0, max(0.0, (fp - fa) / (fn - fa))))
    t = np.median(agreed)
    fa, fn, fp = (np.mean(x <= t) for x in (agreed, null, private))
    mid = min(1.0, max(0.0, (fp - fa) / (fn - fa))) if fn - fa > 0.05 else np.nan
    return (min(ws) if ws else np.nan, mid, max(ws) if ws else np.nan)


def support(label):
    th = S.thresholds() if False else None  # noqa: F841 - thresholds read below from the same file
    import tomllib

    with open(os.path.join(S.HERE, "thresholds.toml"), "rb") as fh:
        th = tomllib.load(fh)["correlation"]
    meta, prot = load_protein()
    rna, rcols = load_rna()
    lines = sorted(set(prot.columns) & set(rna.index))
    prot, rna = prot[lines], rna.loc[lines]
    ans = C.read_tsv(os.path.join(C.derived_dir("pairs"), f"idtrack_{label}.tsv.gz"))
    one = ans[ans.best_genes.str.count(";") == 0]
    pmap = dict(zip(one[one.side == "protein"].identifier, one[one.side == "protein"].best_genes))
    bmap = dict(zip(one[one.side == "protein_base"].identifier, one[one.side == "protein_base"].best_genes))
    gmap = dict(zip(one[one.side == "rna"].identifier, one[one.side == "rna"].best_genes))
    rmap = {c: gmap.get(g, "") for c, g in zip(rcols.column, rcols.geneid)}
    pairs = route_pairs(meta, rcols, pmap, rmap, bmap)
    pairs["fold"] = [FO.fold(a) for a in pairs.accession]
    P = prot.to_numpy(dtype=float)
    Rm = rna.T  # genes x lines
    col_index = {c: i for i, c in enumerate(Rm.index)}
    R = Rm.to_numpy(dtype=float)

    def rho_of(rows, cols):
        rows = np.asarray(rows, dtype=int)
        Pi = P[rows]
        Ri = np.vstack([R[col_index[c]] for c in cols]) if len(cols) else np.empty((0, P.shape[1]))
        return spearman_rows(Pi, Ri, th["min_samples"])

    iqr_ok = (np.nanpercentile(P, 75, axis=1) - np.nanpercentile(P, 25, axis=1)) > th["min_iqr"]
    long = []
    for route in ROUTES + SENSITIVITY:
        sel = pairs[pairs[f"{route}_pair"] != ""]
        long.append(pd.DataFrame({"row": sel.row, "accession": sel.accession, "route": route,
                                  "column": sel[f"{route}_pair"], "fold": sel.fold}))
    long = pd.concat(long, ignore_index=True)
    long = long[iqr_ok[long.row.to_numpy()]]
    made = made_pairs(long, meta.Uniprot_Acc.to_numpy(), rho_of)
    par = C.read_tsv(os.path.join(C.derived_dir("pairs"), "paralogues.tsv.gz"))
    par_gene = dict(zip(par.accession, par.paralogue))
    from idtrack_reproducibility.experiments.connected.score import biomart_table

    ent = biomart_table(ORG, "ncbi_gene")
    cols_of_gene = {}
    for c, gid in zip(rcols.column, rcols.geneid):
        for g in ent.get(gid, ()):
            cols_of_gene.setdefault(g, set()).add(c)
    paralogue_column = {a: single(cols_of_gene.get(g, ())) for a, g in par_gene.items()}
    refs_pub, support_pub = write_support(made, long, paralogue_column, list(col_index), rho_of, th,
                                          C.derived_dir("pairs"), label)
    iso = made[(made.private_to == "symbol") & (made.fold == "open")]
    print("open-half symbol-private pairs whose accession is an isoform accession:",
          int(iso.accession.str.contains("-").sum()), "of", len(iso))
    # printed: the data's sizes, the open half's references and support (the published files)
    print("lines", len(lines), "protein rows", len(meta))
    for group in ("paralogue_null", "random"):
        rho = refs_pub[(refs_pub.fold == "open") & (refs_pub.group == group)].rho.to_numpy(dtype=float)
        print("open half's references: %s median rho %.3f (n=%d)" % (
            group, np.nanmedian(rho) if np.isfinite(rho).any() else np.nan, np.isfinite(rho).sum()))
    print(support_pub[support_pub.fold == "open"].to_string(index=False))


def made_pairs(long, accessions, rho_of):
    """Every pair (protein row, RNA column) a route makes (``long``: one row per route and pair): its routes, its rho,
    whether every main route makes it (``agreed``), the one main route that makes it alone (``private_to``), whether
    IDTrack given the accession without its isoform suffix makes it where no main route does (``private_base``), the
    row's accession (``accessions``, by protein row) and its half."""
    made = long.groupby(["row", "column"]).route.apply(frozenset).rename("routes").reset_index()
    made["rho"] = rho_of(made.row, made.column)
    main_routes = [r & frozenset(ROUTES) for r in made.routes]
    made["agreed"] = [len(r) == len(ROUTES) for r in main_routes]
    made["private_to"] = [next(iter(r)) if len(r) == 1 else "" for r in main_routes]
    made["private_base"] = ["idtrack_base" in r and not m for r, m in zip(made.routes, main_routes)]
    made["accession"] = np.asarray(accessions)[made.row.to_numpy()]
    made["fold"] = [FO.fold(a) for a in made.accession]
    return made


def write_support(made, long, paralogue_column, columns, rho_of, th, out, label):
    """Write every pair (sealed whole), the references and the support, each as its published file and its sealed
    twin (`sealed_twin.write_pair`); returns the published references and support."""
    summ, refs = support_and_references(made, long, paralogue_column, columns, rho_of, th)
    C.write_tsv(made.assign(routes=made.routes.apply(lambda r: ";".join(sorted(r)))),
                os.path.join(out, f"pairs_{label}.tsv.gz"))
    refs_pub = ST.write_pair(refs, os.path.join(out, f"references_{label}.tsv.gz"), True, C.write_tsv, half="fold",
                             organism=ORG)
    support_pub = ST.write_pair(summ, os.path.join(out, f"support_{label}.tsv"), True, C.write_tsv, half="fold",
                                organism=ORG)
    return refs_pub, support_pub


def half_seed(half, seed=SEED):
    """The seed of a half's random pairs: the first 16 hexadecimal digits of SHA-256 of `<seed>:<half>` (`open`,
    `sealed`, `both`), so that no half's draw depends on another half's rows."""
    return int(hashlib.sha256(f"{seed}:{half}".encode()).hexdigest()[:16], 16)


def references(agreed, paralogue_column, columns, rho_of, half):
    """The references of one half, drawn from its agreed pairs alone: (their rho, the paralogue null, random pairs).
    The null pairs each agreed protein row with the RNA column of its closest paralogue (`paralogue_column`:
    accession to one column, empty where none), where that column is not the pair's own; the random pairs are
    min(5,000, agreed pairs) rows drawn from the agreed pairs' rows, each with an RNA column drawn from `columns`, by a
    generator seeded with `half_seed(half)`. `rho_of(rows, columns)` gives the rho of protein rows with RNA columns."""
    nrows, ncols = [], []
    for r in agreed.itertuples():
        c = paralogue_column.get(r.accession, "")
        if c and c != r.column:
            nrows.append(r.row)
            ncols.append(c)
    null = rho_of(nrows, ncols)
    rng = np.random.default_rng(half_seed(half))
    k = min(5000, len(agreed))
    rrows = rng.choice(agreed.row.to_numpy(), size=k)
    rcols = rng.choice(np.asarray(columns), size=k)
    return agreed.rho.to_numpy(dtype=float), null, rho_of(rrows, rcols)


def support_and_references(made, long, paralogue_column, columns, rho_of, th, experiment="connected"):
    """(the support rows, the references) of every half (`fold.halves` over the accessions): each half's references
    are drawn from its own pairs (`references`) and its private pairs are bounded against them alone (open rows read
    the open half's, sealed rows the sealed half's, both read both). The references: columns `group` (`agreed`,
    `paralogue_null`, `random`), `rho`, `fold`."""
    refs, by_half = [], {}
    for half, part, _left in ST.frame_halves(made.reset_index(drop=True), experiment, "accession", "fold"):
        agreed_rho, null, rand = references(part[part.agreed], paralogue_column, columns, rho_of, half)
        by_half[half] = (agreed_rho, null)
        refs += [pd.DataFrame({"group": g, "rho": x, "fold": half})
                 for g, x in (("agreed", agreed_rho), ("paralogue_null", null), ("random", rand))]
    return support_rows(made, long, th, by_half, experiment), pd.concat(refs, ignore_index=True)


def support_rows(made, long, th, refs, experiment="connected"):
    """Per half (``fold.halves`` over the accessions) and route: the pairs made, the private pairs and those with a
    correlation, and, where at least ``min_private_pairs`` have one, the bounds on the share wrong against the
    references of the same half (``refs``: {half: (the agreed pairs' rho, the paralogue null)}, `references`); the
    judged units (accessions) and the units left out as seen."""
    made = made.reset_index(drop=True)
    long_by_half = {h: rows for h, rows, _ in ST.frame_halves(long.reset_index(drop=True), experiment, "accession",
                                                               "fold")}
    summ = []
    for half, part, left in ST.frame_halves(made, experiment, "accession", "fold"):
        lp = long_by_half[half]
        for route, pv, made_n in [(r, part[part.private_to == r], int((lp.route == r).sum())) for r in ROUTES] + [
                ("idtrack_base (sensitivity: pairs no main route makes)", part[part.private_base],
                 int((lp.route == "idtrack_base").sum()))]:
            n = int(pv.rho.notna().sum())
            row = dict(route=route, fold=half, pairs_made=made_n, private=len(pv), private_with_rho=n,
                       judged_units=ST.judged(pv[pv.rho.notna()], "accession"), seen_left_out=left,
                       judged=n >= th["min_private_pairs"], median_rho=float(np.nanmedian(pv.rho)) if n else np.nan)
            if n >= th["min_private_pairs"]:
                lo, mid, hi = bounds(pv.rho, *refs[half])
                row.update(wrong_low=lo, wrong_mid=mid, wrong_high=hi)
            summ.append(row)
    return pd.DataFrame(summ)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    step = argv[0]
    if step == "answers":
        answers(argv[1], argv[2])
    elif step == "paralogues":
        paralogues()
    elif step == "support":
        support(argv[1])


if __name__ == "__main__":
    main()
