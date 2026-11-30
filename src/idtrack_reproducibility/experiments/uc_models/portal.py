"""Every model of the classifier's registry against the largest portal's current gene names (U14, first part).

    python -m idtrack_reproducibility.experiments.uc_models.portal prepare
    python -m idtrack_reproducibility.experiments.uc_models.portal score --label <v>
    python -m idtrack_reproducibility.experiments.uc_models.portal pooled --label <v>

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

`pooled` reads those tables and writes each route's reach pooled over the open models with intervals over models,
and IDTrack's routes against every other route on the same models (`tables/portal_pooled.tsv`,
`tables/portal_paired.tsv`; `pooled`).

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


SEED = 20261130
N_BOOT = 2000


def _reach(cells, idx):
    """The share of the absent features reached, summed over the models `idx` (rows of [absent, reached])."""
    s = cells[idx].sum(axis=0)
    return s[1] / s[0] if s[0] else float("nan")


def pooled(L, label, boot=N_BOOT):
    """Each route's reach of the absent features, pooled over the open models, with intervals (the model is the unit
    of independence: a bootstrap over models, `boot` draws, seed `SEED`), from `tables/portal_models.tsv` and
    `tables/portal_features.tsv.gz`. A route reaches a feature when it gives one name of the pin; whether that name is
    the gene the model meant is not judged.

    - `tables/portal_pooled.tsv`: per organism and route: the open models, their absent features, those reached and
      the share (summed over models) with its 95 % interval; the largest model's share of the absent features.
    - `tables/portal_paired.tsv`: per organism, each of IDTrack's routes against each other route on the same models:
      the difference in share reached with its 95 % interval (the same draws of models for both), the models where
      IDTrack's route reaches more, fewer and as many; and over the absent features, those both reach with the same
      name and with another name, and those only one of the two reaches."""
    models = [r for r in csv.DictReader(open(L.derived("tables", label, "portal_models.tsv")), delimiter="\t")
              if r["fold"] == "open"]
    with gzip.open(L.derived("tables", label, "portal_features.tsv.gz"), "rt") as fh:
        feats = [r for r in csv.DictReader(fh, delimiter="\t") if r["fold"] == "open"]
    routes = ROUTES + [f"{a}:{b}" for a, b in ID_ROUTES]
    ours = [f"{a}:{b}" for a, b in ID_ROUTES]
    rows, prows = [], []
    for org in sorted({m["organism"] for m in models}):
        mm = [m for m in models if m["organism"] == org]
        names = {m["model"] for m in mm}
        ff = [f for f in feats if f["model"] in names]
        absent = np.array([int(m["absent"]) for m in mm], dtype=float)
        reached = {r: np.array([int(m[f"reached_{r}"] or 0) for m in mm], dtype=float) for r in routes}
        rng = np.random.default_rng(SEED)
        draws = rng.integers(0, len(mm), size=(boot, len(mm))) if len(mm) > 1 else np.zeros((0, len(mm)), int)
        for r in routes:
            cells = np.stack([absent, reached[r]], axis=1)
            est = [_reach(cells, ix) for ix in draws]
            lo, hi = (np.nanpercentile(est, [2.5, 97.5]) if len(est) else (float("nan"), float("nan")))
            rows.append(dict(organism=org, route=r, models=len(mm), absent=int(absent.sum()),
                             reached=int(reached[r].sum()), share=round(float(reached[r].sum() / absent.sum()), 4),
                             lower=round(float(lo), 4), upper=round(float(hi), 4),
                             largest_model_share=round(float(absent.max() / absent.sum()), 4)))
        one = lambda t: bool(t) and len(t.split()) == 1  # noqa: E731  (a route reaches a feature with one name)
        for a in ours:
            for b in routes:
                if b == a:
                    continue
                d = (reached[a] - reached[b]).sum() / absent.sum()
                est = [((reached[a][ix] - reached[b][ix]).sum() / absent[ix].sum()) for ix in draws if absent[ix].sum()]
                lo, hi = (np.percentile(est, [2.5, 97.5]) if est else (float("nan"), float("nan")))
                both = [f for f in ff if one(f[a]) and one(f[b])]
                prows.append(dict(organism=org, idtrack=a, route=b, models=len(mm), absent=int(absent.sum()),
                                  difference=round(float(d), 4), lower=round(float(lo), 4), upper=round(float(hi), 4),
                                  models_ahead=int((reached[a] > reached[b]).sum()),
                                  models_behind=int((reached[a] < reached[b]).sum()),
                                  models_level=int((reached[a] == reached[b]).sum()),
                                  both_same_name=sum(f[a] == f[b] for f in both),
                                  both_other_name=sum(f[a] != f[b] for f in both),
                                  only_idtrack=sum(one(f[a]) and not one(f[b]) for f in ff),
                                  only_route=sum(one(f[b]) and not one(f[a]) for f in ff)))
    _write(L.derived("tables", label, "portal_pooled.tsv"), rows)
    _write(L.derived("tables", label, "portal_paired.tsv"), prows)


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
    ap.add_argument("what", choices=["prepare", "score", "pooled"])
    LY.add_arguments(ap)
    ap.add_argument("--label", help="IDTrack's version label of the answers read (score only)")
    a = ap.parse_args(argv)
    if a.what == "score" and not a.label:
        ap.error("score reads IDTrack's answers: --label is required")
    L = LY.from_args(a)
    {"prepare": lambda: prepare(L), "score": lambda: score(L, a.label), "pooled": lambda: pooled(L, a.label)}[a.what]()


if __name__ == "__main__":
    main()
