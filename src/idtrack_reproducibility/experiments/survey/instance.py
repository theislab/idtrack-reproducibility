"""The instance: one public series whose samples were made with two references, its two samples joined by symbol and
by gene id (docs/experiments/survey.md, "One series, two references").

Usage: python -m idtrack_reproducibility.experiments.survey.instance choose | fetch | compare

- `choose` (no network): among the census series whose whole lists date (by overlap) to two releases or more, the one
  with the most cells, read as the bytes of its samples' matrices in its listings (`frame.series_files` from the
  store); of it, the two samples of different releases with the most cells -> `records/census/instance.json`.
- `fetch`: those two samples' barcode lists and matrices (`.mtx.gz`), as fetched, into the store.
- `compare`: each sample's molecules per feature (the matrix's rows summed), joined by symbol and by gene id: the
  features of the largest differences (by molecules per million, both ways), and for each whether it is one gene
  under two names (its id carries another symbol in the other sample's list: the files' own two columns, no tool)
  -> `records/census/instance_compare.json`.
"""
import argparse
import collections
import gzip
import io
import json
import os
import sys

from idtrack_reproducibility.experiments.survey import analysis as AN
from idtrack_reproducibility.experiments.survey import census as CE
from idtrack_reproducibility.experiments.survey import frame as F
from idtrack_reproducibility.experiments.survey import reader as R
from idtrack_reproducibility.experiments.survey import store as S

TOP = 50


def choose():
    ov = [d for d in AN.overlap_datings() if AN.whole(d) and not AN.grch37_frozen(d)]
    by = collections.defaultdict(list)
    for d in ov:
        by[(d["series"], d["organism"])].append(d)
    off = CE.Offline(S.Store())
    cands = []
    for (acc, org), ds in by.items():
        bests = {d["ids_best"] for d in ds if d.get("ids_best") is not None}
        if len(bests) < 2:
            continue
        files, _ = F.series_files(off, acc)
        bc = {f["where"]: f["bytes"] or 0 for f in files if f["kind"] == "mtx"}
        per = [(bc.get(d["where"], 0), d) for d in ds]
        cands.append((sum(b for b, _ in per), acc, org, per))
    cands.sort(key=lambda c: -c[0])
    if not cands:
        return None
    total, acc, org, per = cands[0]
    by_rel = collections.defaultdict(list)
    for b, d in per:
        by_rel[d["ids_best"]].append((b, d))
    tops = sorted(((max(v, key=lambda x: x[0]), r) for r, v in by_rel.items()), key=lambda x: -x[0][0])[:2]
    pick = [dict(sample=d["where"], list=d["list"], release=r, barcode_bytes=b, content=d["content"]) for (b, d), r in tops]
    out = dict(series=acc, organism=org, barcode_bytes=total, candidates=[(c[1], c[2], c[0]) for c in cands[:10]],
               samples=pick, rule="the series with most matrix bytes (molecules recorded) among those whose whole lists date to two releases "
                                  "or more; its two samples of different releases with most matrix bytes")
    with open(CE.rec("instance.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    return out


def sample_files(acc, sample):
    files, _ = F.series_files(CE.Offline(S.Store()), acc)
    return [f for f in files if f["where"] == sample and f["kind"] in ("mtx", "barcodes", "list")]


def fetch():
    with open(CE.rec("instance.json")) as fh:
        inst = json.load(fh)
    fetcher = S.Fetcher(log=print)
    for s in inst["samples"]:
        for f in sample_files(inst["series"], s["sample"]):
            r = fetcher.get(f["url"], f"{s['sample']}/{f['name']}", inst["series"], ext="gz")
            print(f["name"], r.get("http_status"), r.get("bytes"))


def molecules(data):
    """{row index (1-based): molecules} of a Matrix Market file (features as rows)."""
    out = collections.Counter()
    with gzip.open(io.BytesIO(data), "rt") as fh:
        header = True
        for line in fh:
            if line.startswith("%"):
                continue
            if header:
                header = False
                continue
            i, _j, v = line.split()
            out[int(i)] += float(v)
    return out


def compare():
    with open(CE.rec("instance.json")) as fh:
        inst = json.load(fh)
    store = S.Store()
    sides = []
    for s in inst["samples"]:
        fs = sample_files(inst["series"], s["sample"])
        mtx = [f for f in fs if f["kind"] == "mtx"][0]
        lst = [f for f in fs if f["kind"] == "list"][0]
        counts = molecules(store.read(f"{s['sample']}/{mtx['name']}"))
        text = R.unpack(store.read(f"{s['sample']}/{lst['name']}")).decode()
        rows = [line.split("\t") for line in text.splitlines() if line.strip()]
        feats = [(r[0].split(".")[0], r[1] if len(r) > 1 else r[0]) for r in rows]
        total = sum(counts.values())
        by_id, by_sym, sym_of = collections.Counter(), collections.Counter(), {}
        for k, (i, sym) in enumerate(feats, 1):
            by_id[i] += counts.get(k, 0)
            by_sym[sym] += counts.get(k, 0)
            sym_of[i] = sym
        sides.append(dict(sample=s["sample"], release=s["release"], total=total, by_id=by_id, by_sym=by_sym,
                          sym_of=sym_of, ids_of=collections.defaultdict(set)))
        for i, sym in feats:
            sides[-1]["ids_of"][sym].add(i)
    a, b = sides

    def diffs(key):
        keys = set(a[key]) | set(b[key])
        rows_ = []
        for k in keys:
            pa, pb = 1e6 * a[key].get(k, 0) / a["total"], 1e6 * b[key].get(k, 0) / b["total"]
            rows_.append((abs(pa - pb), k, a[key].get(k, 0), b[key].get(k, 0), round(pa, 1), round(pb, 1)))
        rows_.sort(reverse=True)
        return rows_[:TOP]

    sym_top = []
    for d, k, ca, cb, pa, pb in diffs("by_sym"):
        ia, ib = a["ids_of"].get(k, set()), b["ids_of"].get(k, set())
        renamed = [i for i in ia if i in b["sym_of"] and b["sym_of"][i] != k] + \
                  [i for i in ib if i in a["sym_of"] and a["sym_of"][i] != k]
        ids = ia | ib
        ida = sum(1e6 * a["by_id"].get(i, 0) / a["total"] for i in ids)
        idb = sum(1e6 * b["by_id"].get(i, 0) / b["total"] for i in ids)
        # joined by gene id, the same genes: a difference remains when it is at least half the difference by symbol
        remains = abs(ida - idb) >= 0.5 * abs(pa - pb)
        sym_top.append(dict(symbol=k, molecules=[ca, cb], per_million=[pa, pb], ids=[sorted(ia), sorted(ib)],
                            by_id_per_million=[round(ida, 1), round(idb, 1)], remains_by_id=remains,
                            one_gene_two_names=bool(renamed), other_names=sorted({a["sym_of"].get(i) or b["sym_of"].get(i)
                                                                               for i in renamed})))
    id_top = [dict(id=k, molecules=[ca, cb], per_million=[pa, pb], symbols=[a["sym_of"].get(k), b["sym_of"].get(k)])
              for d, k, ca, cb, pa, pb in diffs("by_id")]
    out = dict(series=inst["series"], samples=[(s["sample"], s["release"], s["total"]) for s in sides],
               by_symbol=dict(top=sym_top, one_gene_two_names=sum(1 for x in sym_top if x["one_gene_two_names"]),
                              remain_by_id=sum(1 for x in sym_top if x["remains_by_id"]),
                              remain_rule="joined by gene id over the same ids, the difference is at least half the "
                                          "difference by symbol"),
               by_id=dict(top=id_top), fold=AN.fold(inst["series"]))
    with open(CE.rec("instance_compare.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("step", choices=["choose", "fetch", "compare"])
    a = ap.parse_args(argv)
    print(json.dumps({"choose": choose, "fetch": fetch, "compare": compare}[a.step](), default=str)[:3000])
    return 0


if __name__ == "__main__":
    sys.exit(main())
