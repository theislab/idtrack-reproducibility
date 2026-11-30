"""Every model of the classifier's registry against the largest portal's current gene names (U14, first part).

    python -m idtrack_reproducibility.experiments.uc_models.portal prepare
    python -m idtrack_reproducibility.experiments.uc_models.portal score --label <v>

A dataset downloaded from the portal names its genes by the portal's pinned gene table (schema 7.0: GENCODE 48,
Ensembl 114); the classifier matches its model's features to the dataset's names exactly. `prepare` writes one list per
model of human or mouse cells (`portal__<model>`): its features as lines, the pin's names as the vocabulary, release 114
as the target. `score` reads the routes and IDTrack's answers and writes:

- `tables/portal_models.tsv`: per model, its features, those absent from the pin's names, their share of the model's
  weight (the sum over cell types of the absolute coefficients), the class of each absent feature (`absent_class`), and
  per route the absent features it reaches (a name of the pin) and their weight; IDTrack's on the open half only;
- `tables/portal_features.tsv.gz`: every absent feature with its class, weight and each route's token;
- `tables/portal_cell_types.tsv.gz`: per model and cell type, the share of the cell type's absolute weight on absent
  features and how many of its 50 largest positive coefficients are on absent features.

Classes of an absent feature, the first that applies: `clone` (a clone- or accession-based name), `renamed` (the
committee's updater gives another symbol that the pin holds), `named_once` (a gene name in some release's Ensembl
table), `never_named` (in no release's table), and `other`.
"""
import argparse
import csv
import gzip
import json

import numpy as np

from idtrack_reproducibility.experiments.uc_models import layout as LY
from idtrack_reproducibility.experiments.uc_models import names as N
from idtrack_reproducibility.experiments.uc_models import routes as RT

PIN = {"homo_sapiens": "cxg_pin_7.0_hs", "mus_musculus": "cxg_pin_7.0_mm"}
PIN_RELEASE = 114
ROUTES = ["updater", "release_dated", "release_union", "release_latest", "release_off", "two_line"]
ID_ROUTES = [("idtrack_recorded", "given"), ("idtrack_inferred", "given"), ("idtrack_inferred", "undated"),
             ("idtrack_inferred", "self")]


def models_table(L):
    with open(L.derived("models", "models.tsv")) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def prepare(L):
    for m in models_table(L):
        org = m["organism"]
        if org not in PIN:
            continue
        z = np.load(L.derived("models", f"{m['model']}.npz"))
        pin = N.pin_table(L, PIN[org])
        RT.write_list(L, dict(list_id=f"portal__{m['model']}", piece="portal", organism=org, unit=m["model"],
                              release_stated=None, target_release=PIN_RELEASE, target_kind="symbol",
                              target_name=PIN[org]), [(str(f), "") for f in z["features"]], set(pin.values()))
        print(m["model"], flush=True)


def read_routes(L, list_id):
    out = {}
    with gzip.open(L.derived("routes", f"{list_id}.tsv.gz"), "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out[(int(r["line"]), r["route"])] = r["token"]
    return out


def read_idtrack(L, list_id, label, meta, targets):
    import os
    p = L.derived("answers", label, f"{list_id}.tsv.gz")
    if not os.path.exists(p):
        return None
    T = RT.Tokens(L, meta, targets)
    out = {}
    with gzip.open(p, "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["kind"] != "symbol":
                continue
            out[(int(r["line"]), f"{r['route']}:{r['mode']}")] = " ".join(T(r["ids"].split()))
    return out


def absent_class(f, upd, pin_names, P):
    if RT.is_clone(f):
        return "clone"
    u = upd(f)
    if u and u != f and u in pin_names:
        return "renamed"
    if P.mask("symbol", f):
        return "named_once"
    return "never_named"


def score(L, label):
    rows, frows, crows = [], [], []
    upds, pres = {}, {}
    for m in models_table(L):
        org = m["organism"]
        if org not in PIN:
            continue
        lid = f"portal__{m['model']}"
        meta, lines, targets = RT.read_list(L, lid)
        pin_names = set(targets)
        if org not in upds:
            upds[org], pres[org] = N.Updater(L, org), N.presence(L, org)
        z = np.load(L.derived("models", f"{m['model']}.npz"))
        coef = z["coef"]
        w = np.abs(coef).sum(axis=0)
        feats = [str(f) for f in z["features"]]
        absent = np.array([f not in pin_names for f in feats])
        R = read_routes(L, lid)
        I = read_idtrack(L, lid, label, meta, targets) if meta["fold"] == "open" else None
        with open(L.derived("dating", f"{lid}.json")) as fh:
            d = json.load(fh)
        row = dict(model=m["model"], organism=org, fold=meta["fold"], features=len(feats),
                   dated_release=d.get("dated_release"), dating_class=d.get("symbol", {}).get("cls", ""),
                   absent=int(absent.sum()), absent_weight_share=round(float(w[absent].sum() / w.sum()), 5))
        cls_count = {}
        reach = {r: [0, 0.0] for r in ROUTES + [f"{a}:{b}" for a, b in ID_ROUTES]}
        for i, f in enumerate(feats):
            if not absent[i]:
                continue
            c = absent_class(f, upds[org], pin_names, pres[org])
            cls_count[c] = cls_count.get(c, 0) + 1
            fr = dict(model=m["model"], fold=meta["fold"], feature=f, absent_class=c, weight=round(float(w[i]), 5))
            for r in ROUTES:
                tok = R.get((i, r), "")
                fr[r] = tok
                if tok and len(tok.split()) == 1:
                    reach[r][0] += 1
                    reach[r][1] += float(w[i])
            for a, b in ID_ROUTES:
                key = f"{a}:{b}"
                tok = I.get((i, key), "") if I is not None else ""
                fr[key] = tok if I is not None else "(sealed)" if meta["fold"] == "sealed" else "(not asked)"
                if tok and len(tok.split()) == 1:
                    reach[key][0] += 1
                    reach[key][1] += float(w[i])
            frows.append(fr)
        for c in ("clone", "renamed", "named_once", "never_named"):
            row[f"absent_{c}"] = cls_count.get(c, 0)
        for r, (n, wt) in reach.items():
            if r.startswith("idtrack") and I is None:
                row[f"reached_{r}"] = ""
                row[f"reached_weight_{r}"] = ""
            else:
                row[f"reached_{r}"] = n
                row[f"reached_weight_{r}"] = round(wt / float(w.sum()), 5)
        rows.append(row)
        for k, ct in enumerate(z["cell_types"]):
            a = np.abs(coef[k])
            top = np.argsort(-coef[k])[:50]
            crows.append(dict(model=m["model"], fold=meta["fold"], cell_type=str(ct),
                              absent_weight_share=round(float(a[absent].sum() / a.sum()), 5),
                              top50_positive_absent=int(absent[top].sum())))
    _write(L.derived("tables", label, "portal_models.tsv"), rows)
    _write(L.derived("tables", label, "portal_features.tsv.gz"), frows)
    _write(L.derived("tables", label, "portal_cell_types.tsv.gz"), crows)


def _write(path, rows):
    if not rows:
        return
    cols = list(rows[0])
    for r in rows:
        for k in r:
            if k not in cols:
                cols.append(k)
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "wt") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", restval="")
        w.writeheader()
        w.writerows(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("what", choices=["prepare", "score"])
    LY.add_arguments(ap)
    ap.add_argument("--label", required=True, help="IDTrack's version label of the answers read")
    a = ap.parse_args(argv)
    L = LY.from_args(a)
    prepare(L) if a.what == "prepare" else score(L, a.label)


if __name__ == "__main__":
    main()
