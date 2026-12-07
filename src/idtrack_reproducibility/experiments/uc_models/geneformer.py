"""An id-keyed model fed data of another assembly: Geneformer V2's input from the vendor's libraries (U16, the control).

    python -m idtrack_reproducibility.experiments.uc_models.geneformer --label <v>

Geneformer reads a dataset by its Ensembl ids: its tokenizer upper-cases each id, maps it through the model's
collapsing dictionary (`ensembl_mapping_dict_gc104M.pkl`, kept to ids the token dictionary holds), sums the columns
that reach one id, divides each cell's counts by its total times 10,000 and by the gene's median of the model's corpus
(`gene_median_dictionary_gc104M.pkl`), and ranks the genes of each cell; the first 4,094 ranks after the special token
are the model's input (`tokenizer.py`, `tokenize_anndata`, `rank_genes`). No weight of the model is run.

Routes, per column of a library (its gene id and symbol): `own_rule` (the tokenizer's); `careful` (the tokenizer's
rule; where it gives no token, the symbol through the model's own dictionary of names, `gene_name_id_dict_gc104M.pkl`,
then the collapsing dictionary); the release-aware routes and the two-line recipe of routes.py; IDTrack from the id at
the stated release, recorded links only and with inferred links, and from the symbol.

Every library of both halves is read. Writes `tables/tokens_routes.tsv` (per library and route: the library's half,
`fold`, and whether it is a unit of the sealed half seen before the freeze, `seen`; the tokens fed, the share of counts
fed, the cells whose 4,094 input tokens differ from the tokenizer's, the cells where a token the tokenizer does not feed
enters the first 100 ranks; the rows of IDTrack's routes and of the composed `two_line` (`ROUTE_SOURCES`) on a library
held out, with those of every route on it, lie in its sealed twin `tables/tokens_routes_sealed.tsv`),
`tables/tokens_lines.tsv.gz` (IDTrack's tokens on both halves: a file declared sealed) (per column: each route's token
and the agreement of IDTrack's token with the careful route's: `same`, `other_token` (another gene's token: a wrong copy
unless a truth says otherwise), `idtrack_only`, `careful_only`) and `tables/tokens_named.tsv` (per library, the ten most
counted columns that the tokenizer feeds nothing and the careful route feeds, with the cells they enter and their median
rank there).

The truth of a token reached through a changed id: the same name at the vocabulary's release, else the same committee
record (the updater of both symbols agrees), else `different_record` where both have a committee symbol, else
`unverified`.
"""
import argparse
import csv
import gzip
import os

import numpy as np
import pandas as pd
import scipy.sparse as sp

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.uc_models import layout as LY
from idtrack_reproducibility.experiments.uc_models import names as N
from idtrack_reproducibility.experiments.uc_models import portal as PO
from idtrack_reproducibility.experiments.uc_models import routes as RT
from idtrack_reproducibility.experiments.uc_models import safepickle
from idtrack_reproducibility.experiments.uc_models import sources as S

HF = "https://huggingface.co/ctheodoris/Geneformer/resolve/main/geneformer/"
TOKENS = HF + "token_dictionary_gc104M.pkl"
MAPPING = HF + "ensembl_mapping_dict_gc104M.pkl"
MEDIANS = HF + "gene_median_dictionary_gc104M.pkl"
NAMES = HF + "gene_name_id_dict_gc104M.pkl"
INPUT = 4094
FIRST = 100
ROUTES = ["own_rule", "careful", "exact", "release_stated", "release_dated", "release_union", "release_latest",
          "two_line"]
ID_ROUTES = ["idtrack_recorded:given_id", "idtrack_inferred:given_id", "idtrack_inferred:given"]
# The sources of the routes defined here (`experiments/composed.py`): the tokenizer's rule and its careful reading read
# the model's own dictionaries alone; the other routes are routes.py's.
ROUTE_SOURCES = {**RT.ROUTE_SOURCES, "own_rule": ("geneformer",), "careful": ("geneformer",)}


def dictionaries(L):
    tok = safepickle.load(S.file_of(L, TOKENS))
    keys = {k for k in tok if not str(k).startswith("<")}
    mapping = {k: v for k, v in safepickle.load(S.file_of(L, MAPPING)).items() if v in keys}
    med = safepickle.load(S.file_of(L, MEDIANS))
    nm = safepickle.load(S.file_of(L, NAMES))
    return keys, mapping, med, nm


def line_tokens(L, lid, label, keys, mapping, nm):
    meta, lines, targets = RT.read_list(L, lid)
    out = {r: [""] * len(lines) for r in ROUTES + ID_ROUTES}
    for i, (s, g) in enumerate(lines):
        out["own_rule"][i] = mapping.get(g.upper(), "") if g else ""
        c = out["own_rule"][i]
        if not c and s and nm.get(s):
            c = mapping.get(str(nm[s]).upper(), "")
        out["careful"][i] = c
    R = PO.read_routes(L, lid)
    for (i, r), t in R.items():
        if r in out and len(t.split()) == 1:
            out[r][i] = t
    p = L.derived("answers", label, f"{lid}.tsv.gz")
    if os.path.exists(p):
        T = RT.Tokens(L, meta, targets)
        with gzip.open(p, "rt") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                key = f"{r['route']}:{r['mode']}"
                if key in out:
                    t = T(r["ids"].split())
                    out[key][int(r["line"])] = t[0] if len(t) == 1 else ""
    return meta, lines, out


def encode(X, total, tokens, med):
    """Per cell, the ranked tokens of the model's input (the tokenizer's rank-value encoding)."""
    toks = sorted({t for t in tokens if t})
    col = {t: k for k, t in enumerate(toks)}
    rows = [i for i, t in enumerate(tokens) if t]
    A = sp.csr_matrix((np.ones(len(rows)), (rows, [col[tokens[i]] for i in rows])), shape=(X.shape[1], len(toks)))
    F = sp.csr_matrix(X @ A)
    norm = np.array([med.get(t, np.nan) for t in toks], dtype=np.float64)
    F = sp.csr_matrix(F.multiply(1e4 / total[:, None]).multiply(1.0 / norm[None, :]))
    ranked = []
    names = np.array(toks)
    for i in range(F.shape[0]):
        a, b = F.indptr[i], F.indptr[i + 1]
        idx, val = F.indices[a:b], F.data[a:b]
        order = np.argsort(-val, kind="stable")[:INPUT]
        ranked.append(names[idx[order]])
    return ranked, F


def truth_of(symbol, token, names_V, upd):
    n = names_V.get(token, "")
    if n and n == symbol:
        return "same_name"
    a, b = upd(symbol) if symbol else "", upd(n) if n else ""
    if a and b:
        return "same_record" if a == b else "different_record"
    return "unverified"


def score(L, label):
    keys, mapping, med, nm = dictionaries(L)
    rrows, lrows, nrows = [], [], []
    upd = N.Updater(L, "homo_sapiens")
    for lid in RT.all_lists(L):
        if not lid.startswith("tokens__"):
            continue
        meta, lines, tok = line_tokens(L, lid, label, keys, mapping, nm)
        unit = meta["unit"]
        half = dict(fold=meta["fold"], seen=int(unit in FO.seen(PO.EXPERIMENT)))
        names_V = N.names_at(L, "homo_sapiens", meta["target_release"])
        X = sp.load_npz(L.derived("deposits", unit, "counts.npz")).astype(np.float64).tocsr()
        total = np.asarray(X.sum(axis=1)).ravel()
        keep = total > 0
        X, total = X[keep], total[keep]
        colsum = np.asarray(X.sum(axis=0)).ravel()
        base, _ = encode(X, total, tok["own_rule"], med)
        base_sets = [set(c) for c in base]
        for r, t in tok.items():
            if not any(t):
                continue
            ranked, _ = encode(X, total, t, med)
            fed = {x for x in t if x}
            share = float(colsum[[i for i, x in enumerate(t) if x]].sum() / colsum.sum())
            changed = sum(1 for a, b in zip(ranked, base) if len(a) != len(b) or (a != b).any())
            first = sum(1 for a, bs in zip(ranked, base_sets) if any(x not in bs for x in a[:FIRST]))
            rrows.append(dict(unit=unit, route=r, **half, columns=len(lines), tokens_fed=len(fed),
                              share_of_counts=round(share, 5), cells=len(ranked), cells_input_changed=changed,
                              cells_new_token_in_first_100=first))
        for i, (s, g) in enumerate(lines):
            c, it = tok["careful"][i], tok["idtrack_inferred:given_id"][i]
            agree = ("same" if c == it else "other_token") if c and it else ("idtrack_only" if it else
                                                                               ("careful_only" if c else ""))
            if not agree and not any(tok[r][i] for r in tok):
                continue
            row = dict(unit=unit, **half, line=i, symbol=s, gene_id=g, counts=int(colsum[i]), agreement=agree,
                       **{r: tok[r][i] for r in tok})
            row["truth_idtrack"] = truth_of(s, it, names_V, upd) if it and it != g else ""
            row["truth_careful"] = truth_of(s, c, names_V, upd) if c and c != g else ""
            lrows.append(row)
        gained = [i for i in range(len(lines)) if tok["careful"][i] and not tok["own_rule"][i]]
        gained.sort(key=lambda i: -colsum[i])
        if gained:
            ranked, _ = encode(X, total, tok["careful"], med)
            for i in gained[:10]:
                t = tok["careful"][i]
                pos = [int(np.where(c == t)[0][0]) for c in ranked if t in set(c)]
                nrows.append(dict(unit=unit, **half, symbol=lines[i][0], gene_id=lines[i][1], token=t,
                                  counts=int(colsum[i]),
                                  cells_with_token=len(pos), median_rank=int(np.median(pos)) if pos else ""))
        print(lid, flush=True)
    PO.write_halves(L.derived("tables", label, "tokens_routes.tsv"), rrows,
                    lambda x: RT.sealed(x["route"], ROUTE_SOURCES))
    PO._write(L.derived("tables", label, "tokens_lines.tsv.gz"), lrows)
    PO._write(L.derived("tables", label, "tokens_named.tsv"), nrows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    LY.add_arguments(ap)
    ap.add_argument("--label", required=True, help="IDTrack's version label of the answers read")
    a = ap.parse_args(argv)
    score(LY.from_args(a), a.label)


if __name__ == "__main__":
    main()
