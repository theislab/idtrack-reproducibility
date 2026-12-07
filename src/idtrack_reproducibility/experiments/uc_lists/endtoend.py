"""End to end: one real symbol-only deposit joined to the largest portal's current gene reference, with and without
re-keying: genes and molecules recovered, and the markers of its labelled cell types present under the right id.

    python -m idtrack_reproducibility.experiments.uc_lists.endtoend --label <IDTrack's version> [--series GSE163837]

The deposit is chosen by a rule fixed before any of its rows was scored: among the open symbol-only deposits whose rows
the reference reads by order (row identity), the one whose series holds a matrix and a table of its cells with the
authors' labels of cell types, with the smallest download (GSE163837's sample GSM4988080: the others' tables of cells
hold hashtags or genotypes only, or their matrix is larger). Reads the
deposit's list (the survey's store), matrix, barcodes and table of cells (this experiment's store), the truth and the
routes of its rows (`routes.py`, `answers.py`), and the portal's pinned gene file (its schema 7.0 reference, read
only). Writes `derived/endtoend/<label>/<series>/`:

- `genes.tsv.gz`: per row, its token, its truth at the target release, its molecules and cells, and each route's id;
- `summary.tsv`: per route, the rows, distinct genes and molecules that land on the right gene of the pin, on a wrong
  gene, or on none; the share of molecules on the right gene;
- `markers.tsv`: per label with at least `min_cells` cells, its `n_markers` markers (by the row's truth: detected in at
  least a tenth of the label's cells, ranked by the difference of mean log1p counts per 10,000 between the label and the
  other cells), and per route whether each marker reaches the right gene.

Routes: `exact_pin` (the token matched to the pin's gene names: joining without re-keying), and every route of
`routes.py` and of IDTrack whose answer is one gene of the pin.

The deposit is one input of the fold: its half (`fold`) is the one `reference.py` draws for its content
(`deposits.tsv`, `fold.of_units` of its series). Where it is held out (`fold.held_out`), the rows of IDTrack's routes
and of the composed routes (`routes.ROUTE_SOURCES`) in `summary.tsv` lie, with every route's, in its sealed twin
`summary_sealed.tsv` (`score.write_halves`), and `markers.tsv` keeps their columns empty, its rows whole in
`markers_sealed.tsv`; `genes.tsv.gz` holds every route's id on both halves and is declared sealed.
"""
import argparse
import collections
import csv
import gzip
import io
import os

import numpy as np
import scipy.io

from idtrack_reproducibility.experiments import composed as CO
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import sealed_twin as ST
from idtrack_reproducibility.experiments.uc_lists import design as D
from idtrack_reproducibility.experiments.uc_lists import routes as RT
from idtrack_reproducibility.experiments.uc_lists import score as SC
from idtrack_reproducibility.experiments.uc_lists import store as S

GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/"
DEPOSITS = {
    "GSE163837": dict(matrix="https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4988nnn/GSM4988080/suppl/GSM4988080_GFP.matrix.mtx.gz",
                      barcodes="https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM4988nnn/GSM4988080/suppl/GSM4988080_GFP.barcodes.tsv.gz",
                      cells=GEO + "GSE163nnn/GSE163837/suppl/GSE163837_scRNA-Seq.SoupX.metadata.txt.gz",
                      list="raw/GSM4988080/GSM4988080_GFP.genes.tsv.gz", cell_key="cell_id", barcode_suffix=".GFP",
                      label="Cluster", organism="mus_musculus"),
}
MIN_CELLS, N_MARKERS = 50, 20
# The portal's pinned gene reference of its schema 7.0 (Ensembl 114), in the vocabularies experiment's store.
PIN = {"homo_sapiens": ("cxg_pin_7.0_hs", "genes_homo_sapiens.csv.gz"),
       "mus_musculus": ("cxg_pin_7.0_mm", "genes_mus_musculus.csv.gz")}


def read_pin(path):
    ids, names = set(), collections.defaultdict(set)
    with gzip.open(path, "rt") as fh:
        for f in csv.reader(fh):
            if f and f[0].startswith("ENS"):
                ids.add(f[0])
                names[f[1]].add(f[0])
    return ids, names


def half_of(content, series):
    """The deposit's half: `reference.py`'s for its content (`deposits.tsv`), else that of its series alone."""
    p = D.derived("reference", "deposits.tsv")
    drawn = {d["content"]: d["fold"] for d in (D.read_tsv(p) if os.path.exists(p) else [])}
    return drawn.get(content) or FO.of_units([series])


def sealed_column(column):
    """Whether a column of the markers is a route's that is sealed on a held-out deposit: IDTrack's or composed
    (`routes.ROUTE_SOURCES`)."""
    return (column.startswith(CO.IDTRACK) or column in RT.ROUTE_SOURCES) and CO.sealed(RT.ROUTE_SOURCES, column)


def write_markers(rows, path, organism):
    """`markers.tsv` (a held-out deposit's columns of IDTrack's and the composed routes empty, `sealed_column`) and its
    sealed twin (its rows whole)."""
    cols = list(dict.fromkeys(k for r in rows for k in r))
    held = [ST.held_one(r["fold"], organism) for r in rows]
    gone = {k for k in cols if sealed_column(k)}
    D.write_tsv(path, [{k: "" if h and k in gone else v for k, v in r.items()}
                       for r, h in zip(rows, held)], cols)
    D.write_tsv(path[: -len(".tsv")] + "_sealed.tsv", [r for r, h in zip(rows, held) if h], cols)


def build(version, series):
    survey, pin = D.other("survey"), D.other("vocabularies", "raw", *PIN[DEPOSITS[series]["organism"]])
    spec = DEPOSITS[series]
    from idtrack_reproducibility.experiments.uc_lists import frame as F
    from idtrack_reproducibility.experiments.survey import reader as R
    with open(os.path.join(survey, spec["list"]), "rb") as fh:
        raw = fh.read()
    rows = F.ordered_rows(raw, R.read_list(raw, os.path.basename(spec["list"])))
    content = F.content_key(rows)
    half = half_of(content, series)
    truth = {int(r["row"]): r for r in D.read_tsv(D.derived("routes", f"{content}.truth.tsv.gz"))}
    answers = collections.defaultdict(dict)
    for p in (D.derived("routes", f"{content}.tsv.gz"),
              D.answers(version, spec["organism"], f"{content}.tsv.gz")):
        if os.path.exists(p):
            for r in D.read_tsv(p):
                answers[r["route"]][int(r["row"])] = r["answer"]
    pin_ids, pin_names = read_pin(pin)
    answers["exact_pin"] = {i: " ".join(sorted(pin_names.get(t, ()))) for i, (_, t) in enumerate(rows)}
    mat = scipy.io.mmread(io.BytesIO(gzip.decompress(open(S.local(spec["matrix"]), "rb").read()))).tocsr()
    if mat.shape[0] != len(rows):
        raise SystemExit(f"matrix rows {mat.shape[0]} differ from the list's {len(rows)}")
    with gzip.open(S.local(spec["barcodes"]), "rt") as fh:
        barcodes = [x.strip().split("\t")[0] for x in fh if x.strip()]
    with gzip.open(S.local(spec["cells"]), "rt") as fh:
        cells = {r[spec["cell_key"]]: r[spec["label"]] for r in csv.DictReader(fh, delimiter="\t")}
    labels = np.array([cells.get(b + spec.get("barcode_suffix", ""), "") for b in barcodes], dtype=object)
    labelled = labels != ""
    mol = np.asarray(mat.sum(axis=1)).ravel()
    ncell = np.asarray((mat > 0).sum(axis=1)).ravel()
    out = D.derived("endtoend", version, series)
    os.makedirs(out, exist_ok=True)
    route_names = sorted(answers)
    # per route: where each row lands
    summary = []
    t_target = {i: truth[i]["truth_target"]
                if truth[i]["truth_class"] in ("alive", "gene_record", "subgene_record") and
            len(truth[i]["truth_target"].split()) == 1 else "" for i in truth}
    judged = [i for i in truth if t_target[i] and t_target[i] in pin_ids]
    total_mol = float(mol[judged].sum())
    land = {}
    for route in route_names:
        a = answers[route]
        res = {}
        for i in judged:
            ans = a.get(i, "").split()
            g = ans[0] if len(ans) == 1 and ans[0] in pin_ids else ""
            res[i] = "right" if g == t_target[i] else ("none" if not g else "wrong")
        land[route] = res
        c = collections.Counter(res.values())
        m = collections.Counter()
        for i, o in res.items():
            m[o] += mol[i]
        summary.append(dict(route=route, fold=half, members=series, organism=spec["organism"], rows_judged=len(judged),
                            right=c["right"], wrong=c["wrong"], none=c["none"],
                            molecules=int(total_mol), molecules_right=int(m["right"]), molecules_wrong=int(m["wrong"]),
                            molecules_none=int(m["none"]),
                            molecule_share_right=round(m["right"] / total_mol, 6) if total_mol else "",
                            expressed_rows=sum(1 for i in judged if ncell[i] >= 0.1 * labelled.sum()),
                            expressed_right=sum(1 for i in judged if ncell[i] >= 0.1 * labelled.sum() and res[i] == "right")))
    SC.write_halves(summary, os.path.join(out, "summary.tsv"))
    D.write_tsv(os.path.join(out, "genes.tsv.gz"),
                ([dict(row=i, token=truth[i]["token"], truth_target=t_target[i], in_pin=int(t_target[i] in pin_ids),
                       molecules=int(mol[i]), cells=int(ncell[i]), fold=half,
                       **{r: answers[r].get(i, "") for r in route_names}) for i in sorted(truth)]))
    # markers of each label, by the truth
    lib = np.asarray(mat.sum(axis=0)).ravel()
    lib[lib == 0] = 1
    norm = mat.multiply(1e4 / lib).tocsr()
    norm.data = np.log1p(norm.data)
    markers = []
    for lab, n in collections.Counter(labels[labelled]).most_common():
        if n < MIN_CELLS:
            continue
        inn = labels == lab
        rest = labelled & ~inn
        det = np.asarray((mat[:, inn] > 0).sum(axis=1)).ravel() / n
        diff = np.asarray(norm[:, inn].mean(axis=1)).ravel() - np.asarray(norm[:, rest].mean(axis=1)).ravel()
        cand = [i for i in judged if det[i] >= 0.1]
        cand.sort(key=lambda i: (-diff[i], i))
        for rank, i in enumerate(cand[:N_MARKERS], 1):
            markers.append(dict(label=lab, fold=half, members=series, cells=n, rank=rank, row=i,
                                token=truth[i]["token"],
                                truth_target=t_target[i],
                                diff=round(float(diff[i]), 4), detected=round(float(det[i]), 3),
                                **{r: land[r][i] for r in route_names}))
    write_markers(markers, os.path.join(out, "markers.tsv"), spec["organism"])
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--label", required=True, help="IDTrack's version: the answers read and the outputs' folder")
    ap.add_argument("--series", default="GSE163837", choices=sorted(DEPOSITS))
    a = ap.parse_args(argv)
    print(build(a.label, a.series))


if __name__ == "__main__":
    main()
