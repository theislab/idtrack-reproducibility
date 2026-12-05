"""The instance: one public series whose samples were made with two references, its two samples joined by symbol and
by gene id (docs/experiments/survey.md, "One series, two references").

Usage: python -m idtrack_reproducibility.experiments.survey.instance choose | fetch | compare | opening

- `choose` (no network): among the census series two of whose whole lists date (by overlap) to bands that do not meet
  (`experiments/bands.py`), the one with the most cells, read as the bytes of its samples' matrices in its listings
  (`frame.series_files` from the store); of it, the two samples whose ids' bands do not meet with the most cells
  together -> `records/census/instance.json`.
- `fetch`: those two samples' barcode lists and matrices (`.mtx.gz`), as fetched, into the store.
- `compare`: each sample's molecules per feature (the matrix's rows summed), joined by symbol and by gene id: the
  features of the largest differences (by molecules per million, both ways), and for each whether it is one gene
  under two names (its id carries another symbol in the other sample's list: the files' own two columns, no tool)
  -> `records/census/instance_compare.json`.
- `opening`: the instance's table from the stored files, with IDTrack's reading of the two lists by name (`opening`)
  -> `records/census/instance_<series>.json`, IDTrack's reading on the sealed half and both (a row's unit is its gene
  id) in `records/census/instance_<series>_sealed.json`.
"""
import argparse
import collections
import gzip
import io
import itertools
import json
import math
import os
import sys

from idtrack_reproducibility.experiments import bands as B
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import stricter as SP
from idtrack_reproducibility.experiments.survey import analysis as AN
from idtrack_reproducibility.experiments.survey import census as CE
from idtrack_reproducibility.experiments.survey import frame as F
from idtrack_reproducibility.experiments.survey import halves as H
from idtrack_reproducibility.experiments.survey import reader as R
from idtrack_reproducibility.experiments.survey import store as S
from idtrack_reproducibility.target import TARGET

TOP = 50


def choose():
    ov = [d for d in AN.overlap_datings() if AN.whole(d) and not AN.grch37_frozen(d)]
    by = collections.defaultdict(list)
    for d in ov:
        by[(d["series"], d["organism"])].append(d)
    off = CE.Offline(S.Store())
    cands = []
    for (acc, org), ds in by.items():
        ids = [d for d in ds if d.get("ids_band")]
        if not any(not B.meet(a["ids_band"], b["ids_band"]) for a, b in itertools.combinations(ids, 2)):
            continue
        files, _ = F.series_files(off, acc)
        bc = {f["where"]: f["bytes"] or 0 for f in files if f["kind"] == "mtx"}
        per = [(bc.get(d["where"], 0), d) for d in ids]
        cands.append((sum(b for b, _ in per), acc, org, per))
    cands.sort(key=lambda c: -c[0])
    if not cands:
        return None
    total, acc, org, per = cands[0]
    pairs = [(x, y) for x, y in itertools.combinations(per, 2) if not B.meet(x[1]["ids_band"], y[1]["ids_band"])]
    two = max(pairs, key=lambda p: (p[0][0] + p[1][0], p[0][1]["list"], p[1][1]["list"]))
    pick = [dict(sample=d["where"], list=d["list"], band=list(B.ends(d["ids_band"])), matrix_bytes=b,
                 content=d["content"]) for b, d in sorted(two, key=lambda x: B.ends(x[1]["ids_band"])[::-1])]
    out = dict(series=acc, organism=org, matrix_bytes=total, candidates=[(c[1], c[2], c[0]) for c in cands[:10]],
               samples=pick, rule="the series with most matrix bytes (molecules recorded) among those two of whose "
                                  "whole lists' ids' bands do not meet; its two samples whose bands do not meet with "
                                  "most matrix bytes together, the older first")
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
        sides.append(dict(sample=s["sample"], band=s["band"], total=total, by_id=by_id, by_sym=by_sym,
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
    out = dict(series=inst["series"], samples=[(s["sample"], s["band"], s["total"]) for s in sides],
               by_symbol=dict(top=sym_top, one_gene_two_names=sum(1 for x in sym_top if x["one_gene_two_names"]),
                              remain_by_id=sum(1 for x in sym_top if x["remains_by_id"]),
                              remain_rule="joined by gene id over the same ids, the difference is at least half the "
                                          "difference by symbol"),
               by_id=dict(top=id_top), fold=FO.fold(inst["series"]))
    with open(CE.rec("instance_compare.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    return out


def stored(sample, name):
    """A file of a sample from the store (the survey's, else another experiment's copy of NCBI's file server under
    `<experiments>/<experiment>/raw/ftp.ncbi.nlm.nih.gov/...`): its bytes, or None."""
    st = S.Store()
    if st.has(f"{sample}/{name}"):
        return st.read(f"{sample}/{name}")
    base = os.path.dirname(os.path.dirname(S.raw_root()))  # <experiments>
    rel = f"ftp.ncbi.nlm.nih.gov/geo/samples/{F.range_folder(sample)}/{sample}/suppl/{name}"
    for exp in sorted(os.listdir(base)):
        p = os.path.join(base, exp, "raw", rel)
        if os.path.exists(p):
            with open(p, "rb") as fh:
                return fh.read()
    return None


def rows_of(data):
    text = R.unpack(data).decode()
    return [(r[0].split(".")[0], r[1] if len(r) > 1 else r[0]) for r in (x.split("\t") for x in text.splitlines() if x.strip())]


MIN_MOLECULES = 50


def top_rows(a, b, ranked, pm):
    """The rows of the largest differences: each name's molecules, its ids in each sample, whether it is one gene under
    two names (an id it carries in one sample carries another name in the other), and whether the difference remains
    when the same genes are joined by id (at least half the difference by name)."""
    rows_top = []
    for n in ranked:
        ia, ib = a["ids_of"].get(n, set()), b["ids_of"].get(n, set())
        other = sorted({b["name_of"][i] for i in ia if i in b["name_of"] and b["name_of"][i] != n} |
                       {a["name_of"][i] for i in ib if i in a["name_of"] and a["name_of"][i] != n})
        ids = ia | ib
        da, db = pm(a, n, "by_name"), pm(b, n, "by_name")
        ida, idb = sum(pm(a, i, "by_id") for i in ids), sum(pm(b, i, "by_id") for i in ids)
        rows_top.append(dict(name=n, molecules=[a["by_name"].get(n, 0), b["by_name"].get(n, 0)],
                             per_million=[round(da, 1), round(db, 1)], ids=[sorted(ia), sorted(ib)],
                             one_gene_two_names=bool(other), other_names=other,
                             by_id_per_million=[round(ida, 1), round(idb, 1)],
                             remains_by_id=abs(ida - idb) >= 0.5 * abs(da - db),
                             folds=sorted({FO.fold(i) for i in ids})))
    return rows_top


def opening(series, samples, graph=None, organism="homo_sapiens", top=TOP):
    """The instance's table for one series and two samples [(sample, list file, matrix file)], from stored files only:
    each name's molecules in both (a join by name that keeps every row: a name absent from a sample counts 0 there);
    the `top` largest differences by the absolute difference of molecules per million; one gene under two names among
    them (judged by the rows' own gene ids); what remains joined by gene id; the whole lists joined by name and by id;
    and, with a graph, the two lists read by IDTrack from their names alone (ids removed, no release given, each list
    dated by itself and read at its dating: `uc_lists`' route `idtrack_selfdated`), judged by the rows' own gene ids
    (`names_only`). IDTrack's reading on the open half is written into `instance_<series>.json`, on the sealed half and
    both into its sealed twin `instance_<series>_sealed.json` (`survey.halves`: a row's unit is its gene id)."""
    side = []
    for sample, lst, mtx in samples:
        feats = rows_of(stored(sample, lst))
        counts = molecules(stored(sample, mtx))
        by_name, ids_of, name_of, by_id = collections.Counter(), collections.defaultdict(set), {}, collections.Counter()
        for k, (i, n) in enumerate(feats, 1):
            by_name[n] += counts.get(k, 0)
            by_id[i] += counts.get(k, 0)
            ids_of[n].add(i)
            name_of[i] = n
        side.append(dict(sample=sample, feats=feats, total=sum(counts.values()), by_name=by_name, by_id=by_id,
                         ids_of=ids_of, name_of=name_of))
    a, b = side
    pm = lambda x, k, key: 1e6 * x[key].get(k, 0) / x["total"]  # noqa: E731
    names = set(a["by_name"]) | set(b["by_name"])
    # two measures of a difference, each over the join by name that keeps every row: the absolute difference of
    # molecules per million (dominated by the most expressed genes), and the absolute log2 ratio of molecules per
    # million with a pseudocount of 1 among names with at least MIN_MOLECULES molecules in one sample (dominated by
    # names present in one sample and absent from the other)
    def lfc(n):
        return abs(math.log2((pm(a, n, "by_name") + 1) / (pm(b, n, "by_name") + 1)))
    measures = {
        "per_million_difference": sorted(names, key=lambda n: (-abs(pm(a, n, "by_name") - pm(b, n, "by_name")), n))[:top],
        "log2_ratio": sorted((n for n in names if max(a["by_name"].get(n, 0), b["by_name"].get(n, 0)) >= MIN_MOLECULES),
                             key=lambda n: (-lfc(n), n))[:top]}
    tops = {}
    for mname, ranked in measures.items():
        tops[mname] = top_rows(a, b, ranked, pm)
    rows_top = tops["per_million_difference"]
    out_measures = {m: dict(top=t, one_gene_two_names=sum(1 for r in t if r["one_gene_two_names"]),
                            remain_by_id=sum(1 for r in t if r["remains_by_id"])) for m, t in tops.items()}
    # the whole lists
    whole = {}
    for x, y, tag in ((a, b, "a_to_b"), (b, a, "b_to_a")):
        c = collections.Counter()
        for i, n in x["feats"]:
            f = FO.fold(i)
            if n in y["ids_of"]:
                key = "meet_same_gene" if i in y["ids_of"][n] else "meet_on_another_genes_row"
            else:
                key = "no_partner"
            c[f"by_name:{key}"] += 1
            c[f"by_name:{key}:{f}"] += 1
            k2 = "meet" if i in y["name_of"] else "no_partner"
            c[f"by_id:{k2}"] += 1
            c[f"by_id:{k2}:{f}"] += 1
        whole[tag] = dict(sorted(c.items()))
    out = dict(series=series, series_fold=FO.fold(series),
               samples=[(x["sample"], len(x["feats"]), x["total"]) for x in side],
               join="by name, keeping every row: a name absent from a sample counts 0 there",
               measures=out_measures, min_molecules_for_log2_ratio=MIN_MOLECULES,
               remain_rule="joined by gene id over the same ids, the difference is at least half the difference by name",
               whole_lists=whole)
    out["dating_by_overlap"] = overlap_of(side, organism)
    sealed = {}
    if graph:
        out["idtrack_names_only"], sealed = names_only(side, graph, list(tops.values()), organism)
    path = CE.rec(f"instance_{series}.json")
    for p, o in ((path, out), (SP.sealed_name(path), dict(series=series, idtrack_names_only=sealed))):
        with open(p, "w") as fh:
            json.dump(o, fh, indent=1, default=sorted)
    return out


def overlap_of(side, organism):
    """Each list dated as every other census list is (survey.overlap: its ids and names against every release's table)."""
    from idtrack_reproducibility.experiments.survey import overlap as OV
    rels, ids, names, pc_ids, pc_names = OV.tables(organism)
    out = []
    for x in side:
        row = dict(sample=x["sample"])
        for kind, vals, masks, pcm in (("ids", [i for i, _ in x["feats"]], ids, pc_ids),
                                       ("names", [n for _, n in x["feats"]], names, pc_names)):
            d = OV.date(vals, masks, len(rels))
            # the coding share is of the release with most identifiers (the earliest where tied), as the census's
            row[kind] = dict(band=[rels[i] for i in d["band"]], n=d["n"],
                             count_at_newest=int(d["counts"][max(d["band"])]),
                             coding_share=OV.coding_share(vals, pcm, d["best"]))
        out.append(row)
    return out


def names_only(side, graph, rows_top, organism):
    """IDTrack on the names alone of each list (no ids, no release): the list dated by IDTrack (`words.date` on the
    distinct names), read at its dating (IDTrack 0.2.0's range, read whole: `from_release=<range>`; a tree with source
    inference: the band's first release, the one release it reads at), then `convert_many` to the target release (database
    `base_ensembl_gene`, inferred links allowed). Returns (published, sealed): the datings and, per half
    (`survey.halves`), the rows of the first list (a row's unit its gene id) and the names of the largest differences
    that are one gene under two names (a pair sealed when any of its gene ids is), the open half published, the sealed
    half and both sealed (`judge`)."""
    from idtrack import API
    from idtrack_reproducibility import words as W
    api = API.load(graph)
    of = W.interface_of(api)
    ans = []
    for x in side:
        names = list(dict.fromkeys(n for _, n in x["feats"]))
        si = W.date(api, names)
        if si is None:
            raise SystemExit("instance: no name of a list counts at any release")
        rel = si["read"]  # the list read at its dating, as IDTrack reads it
        res = api.convert_many(names, from_release=rel, to_release=TARGET,
                               **W.arguments(dict(final_database="base_ensembl_gene"), of))
        by = {}
        for q, r in zip(names, res):
            by[q] = frozenset(t.split(".")[0] for t in r.targets()) if r.status != "error" else frozenset()
        ans.append(dict(band=sorted(int(o) for o in si["band"]), read_at=str(rel), by=by))
    published, sealed = judge(side, ans, rows_top, organism)
    return dict(dating=[dict(band=x["band"], read_at=x["read_at"]) for x in ans], **published), sealed


def judge(side, ans, rows_top, organism):
    """(published, sealed) of IDTrack's reading of the two lists by name (`ans`: per list its answer for each name,
    `by`): `rows_a_to_b`, per half, how each row of the first list meets the second's rows (right when the rows met
    carry the first row's own gene id); `pairs`, per half, the names of the largest differences that are one gene under
    two names and how many IDTrack reads as one gene."""
    a, b = side
    b_by_answer = collections.defaultdict(set)
    for i, n in b["feats"]:
        for g in ans[1]["by"].get(n, ()):
            b_by_answer[g].add(i)
    rows_ = []
    for i, n in a["feats"]:
        got = ans[0]["by"].get(n, frozenset())
        partners = set().union(*(b_by_answer[g] for g in got)) if got else set()
        if not got:
            key = "no_answer"
        elif not partners:
            key = "no_partner"
        elif i in partners and len(got) == 1:
            key = "meet_same_gene"
        elif i in partners:
            key = "meet_same_gene_among_several"
        else:
            key = "meet_on_another_genes_row"
        if key != "no_answer" and not partners and i in b["name_of"]:
            key = "no_partner_though_the_gene_is_there"
        rows_.append(dict(unit=i, key=key))
    pairs = []
    for r in {r["name"]: r for t in rows_top for r in t if r["one_gene_two_names"]}.values():
        n = r["name"]
        ga = ans[0]["by"].get(n) or frozenset().union(*(ans[0]["by"].get(o, frozenset()) for o in r["other_names"]))
        gb = ans[1]["by"].get(n) or frozenset().union(*(ans[1]["by"].get(o, frozenset()) for o in r["other_names"]))
        ids = sorted(set().union(*r["ids"]))
        # the pair's unit: its smallest sealed gene id, else its smallest gene id
        unit = min(ids, key=lambda i: (FO.fold(i) != "sealed", i)) if ids else ""
        pairs.append(dict(unit=unit, half="sealed" if "sealed" in r["folds"] else "open", name=n,
                          other_names=r["other_names"], folds=r["folds"], read_as_one=bool(ga) and ga == gb))

    def rows_summary(rs):
        return dict(rows=dict(sorted(collections.Counter(r["key"] for r in rs).items())))

    def pairs_summary(ps):
        return dict(pairs_one_gene_two_names=len(ps), pairs_read_as_one_gene=sum(1 for p in ps if p["read_as_one"]),
                    pairs_read=[dict(name=p["name"], other_names=p["other_names"], folds=p["folds"]) for p in ps])
    unit = lambda r: r["unit"]  # noqa: E731
    same = lambda r: organism  # noqa: E731
    rows_pub, rows_sealed = H.summarise(rows_, rows_summary, unit_of=unit, organism_of=same)
    pairs_pub, pairs_sealed = H.summarise(pairs, pairs_summary, unit_of=unit, organism_of=same,
                                          half_of=lambda p: p["half"])
    rule = ("a row of the first list meets the rows of the second whose names IDTrack reads to a gene it reads the "
            "first row's name to; right when those rows carry the first row's own gene id")
    return (dict(rows_a_to_b=rows_pub, pairs=pairs_pub, rule=rule),
            dict(rows_a_to_b=rows_sealed, pairs=pairs_sealed, rule=rule))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("step", choices=["choose", "fetch", "compare", "opening"])
    ap.add_argument("--series")
    ap.add_argument("--sample", action="append", default=[], help="sample:list file:matrix file (twice)")
    ap.add_argument("--graph", default=None)
    ap.add_argument("--organism", default="homo_sapiens")
    a = ap.parse_args(argv)
    if a.step == "opening":
        if a.series:
            series, samples, organism = a.series, [tuple(x.split(":")) for x in a.sample], a.organism
        else:  # the instance the rule chose (`choose`); its files fetched first (what is stored is not asked again)
            fetch()
            with open(CE.rec("instance.json")) as fh:
                inst = json.load(fh)
            series, organism, samples = inst["series"], inst["organism"], []
            for s_ in inst["samples"]:
                fs = sample_files(series, s_["sample"])
                samples.append((s_["sample"], [f["name"] for f in fs if f["kind"] == "list"][0],
                                [f["name"] for f in fs if f["kind"] == "mtx"][0]))
        out = opening(series, samples, a.graph, organism)
        print(json.dumps({k: v for k, v in out.items() if k != "top"}, default=sorted)[:4000])
        return 0
    print(json.dumps({"choose": choose, "fetch": fetch, "compare": compare}[a.step](), default=str)[:3000])
    return 0


if __name__ == "__main__":
    sys.exit(main())
