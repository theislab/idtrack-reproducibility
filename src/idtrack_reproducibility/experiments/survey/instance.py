"""The instance: one public series whose samples were made with two references, its two samples joined by symbol and
by gene id (docs/experiments/survey.md, "One series, two references").

Usage: python -m idtrack_reproducibility.experiments.survey.instance choose | fetch | compare | opening

- `choose` (no network): among the census series two of whose whole lists date (by overlap) to bands that do not meet
  (`experiments/bands.py`), the one with the most cells, read as the bytes of its samples' matrices in its listings
  (`frame.series_files` from the store); of it, the two samples whose ids' bands do not meet with the most cells
  together -> `records/census/instance.json`.
- `fetch`: those two samples' barcode lists and matrices (`.mtx.gz`), as fetched, into the store (what the store
  holds is not asked again).
- `compare`: each sample's molecules per feature (the matrix's rows summed), joined by symbol and by gene id: the
  features of the largest differences (by molecules per million, both ways), and for each whether it is one gene
  under two names (its id carries another symbol in the other sample's list: the files' own two columns, no tool)
  -> `records/census/instance_compare.json`.
- `opening`: the instance's table from the stored files, with IDTrack's reading of the two lists by name (`opening`)
  -> `records/census/instance_<series>.json`; without `--series`, for the instance the rule chose and for the case the
  paper opens on (`case.py`: its series and two samples), each one's files fetched first.

The file names what it states by field, never by position: each list by its role, `older` or `newer` (the older by
its ids' band by overlap, `bands.older`; equal bands keep the order given), with its dated range `low` and `high` (the
ends of that band: the census's dating, no answer of IDTrack); the top rows keyed by name, each with its `rank` and
each sample's value by role; the whole lists' joins by join, outcome and half of the fold (`all` beside the halves).

The instance is a case, of the open half by its nature: the series was chosen and read during development, so nothing
of it is held-out evidence, whatever the fold of its accession (`series_fold`; docs/fold.md, "Which half each stated
number reads"). IDTrack's reading of its lists is judged on the rows whose gene id is of the open half; no row of
IDTrack's reading on the sealed half or on both is written. The joins without a tool hold no answer of IDTrack and
count every row, by the fold of its gene id.
"""
import argparse
import collections
import gzip
import hashlib
import io
import itertools
import json
import math
import os
import sys

from idtrack_reproducibility.experiments import bands as B
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.survey import analysis as AN
from idtrack_reproducibility.experiments.survey import case as CASE
from idtrack_reproducibility.experiments.survey import census as CE
from idtrack_reproducibility.experiments.survey import frame as F
from idtrack_reproducibility.experiments.survey import reader as R
from idtrack_reproducibility.experiments.survey import store as S
from idtrack_reproducibility.target import TARGET

TOP = 50
ROLES = ("older", "newer")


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


def fetch(series=None, samples=None):
    """The samples' lists, barcode lists and matrices into the store (the instance the rule chose, by default); a file
    the store holds is not asked again. Prints each file's name, status, bytes and sha256."""
    if series is None:
        with open(CE.rec("instance.json")) as fh:
            inst = json.load(fh)
        series, samples = inst["series"], [s["sample"] for s in inst["samples"]]
    fetcher = S.Fetcher(log=print)
    for sample in samples:
        for f in sample_files(series, sample):
            r = fetcher.get(f["url"], f"{sample}/{f['name']}", series, ext="gz")
            print(f["name"], r.get("http_status"), r.get("bytes"), r.get("sha256"))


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
               by_id=dict(top=id_top), fold=FO.fold(inst["series"]), half="open")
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


def by_role(a, b):
    """A value of each sample, by its role (the first is the older)."""
    return dict(zip(ROLES, (a, b)))


def top_rows(a, b, ranked, pm):
    """The rows of the largest differences, by rank: each name's molecules, its ids in each sample, whether it is one
    gene under two names (an id it carries in one sample carries another name in the other), and whether the
    difference remains when the same genes are joined by id (at least half the difference by name)."""
    rows_top = []
    for rank, n in enumerate(ranked, 1):
        ia, ib = a["ids_of"].get(n, set()), b["ids_of"].get(n, set())
        other = sorted({b["name_of"][i] for i in ia if i in b["name_of"] and b["name_of"][i] != n} |
                       {a["name_of"][i] for i in ib if i in a["name_of"] and a["name_of"][i] != n})
        ids = ia | ib
        da, db = pm(a, n, "by_name"), pm(b, n, "by_name")
        ida, idb = sum(pm(a, i, "by_id") for i in ids), sum(pm(b, i, "by_id") for i in ids)
        rows_top.append(dict(name=n, rank=rank, molecules=by_role(a["by_name"].get(n, 0), b["by_name"].get(n, 0)),
                             per_million=by_role(round(da, 1), round(db, 1)), ids=by_role(sorted(ia), sorted(ib)),
                             one_gene_two_names=bool(other), other_names=other,
                             by_id_per_million=by_role(round(ida, 1), round(idb, 1)),
                             remains_by_id=abs(ida - idb) >= 0.5 * abs(da - db),
                             folds=sorted({FO.fold(i) for i in ids})))
    return rows_top


def keyed(rows_top):
    """The top rows keyed by name, in their order of rank."""
    return {r["name"]: {k: v for k, v in r.items() if k != "name"} for r in rows_top}


def ordered(side):
    """The two sides with the older first: the one whose ids' band by overlap is the older (`bands.older`); where a
    band is missing or the two are equal, the order given."""
    bands = [x["dating_by_overlap"]["ids"]["band"] for x in side]
    if all(bands) and B.older(*bands) == 1:
        return side[::-1]
    return side


def listed(x):
    """A list of the instance: its sample, files, rows and molecules, and its dated range by overlap of its ids."""
    span = B.ends(x["dating_by_overlap"]["ids"]["band"]) if x["dating_by_overlap"]["ids"]["band"] else None
    return dict(sample=x["sample"], list=x["list"], matrix=x["matrix"], rows=len(x["feats"]), molecules=x["total"],
                low=span[0] if span else None, high=span[1] if span else None,
                dated_by="the ends of the band of its gene ids by overlap with every release's gene table "
                         "(survey.overlap)", dating_by_overlap=x["dating_by_overlap"])


def joins(x, y):
    """The whole list `x` joined to `y` by name and by gene id: each outcome's rows, over all and by the half of the
    fold of the row's gene id."""
    outcomes = {"by_name": ("meet_same_gene", "meet_on_another_genes_row", "no_partner"),
                "by_id": ("meet", "no_partner")}
    c = {j: {k: dict(all=0, open=0, sealed=0) for k in ks} for j, ks in outcomes.items()}
    for i, n in x["feats"]:
        f = FO.fold(i)
        if n in y["ids_of"]:
            by_name = "meet_same_gene" if i in y["ids_of"][n] else "meet_on_another_genes_row"
        else:
            by_name = "no_partner"
        for j, k in (("by_name", by_name), ("by_id", "meet" if i in y["name_of"] else "no_partner")):
            c[j][k]["all"] += 1
            c[j][k][f] = c[j][k].get(f, 0) + 1
    return c


def opening(series, samples, graph=None, organism="homo_sapiens", top=TOP):
    """The instance's table for one series and two samples [(sample, list file, matrix file)], from stored files only:
    each name's molecules in both (a join by name that keeps every row: a name absent from a sample counts 0 there);
    the `top` largest differences by the absolute difference of molecules per million; one gene under two names among
    them (judged by the rows' own gene ids); what remains joined by gene id; the whole lists joined by name and by id;
    and, with a graph, the two lists read by IDTrack from their names alone (ids removed, no release given, each list
    dated by itself and read at its dating: `uc_lists`' route `idtrack_selfdated`), judged by the rows' own gene ids
    (`names_only`), on the rows whose gene id is of the open half (module docstring: the instance is a case)."""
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
        side.append(dict(sample=sample, list=lst, matrix=mtx, feats=feats, total=sum(counts.values()),
                         by_name=by_name, by_id=by_id, ids_of=ids_of, name_of=name_of))
    for x, d in zip(side, overlap_of(side, organism)):
        x["dating_by_overlap"] = d
    side = ordered(side)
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
    out_measures = {m: dict(top=keyed(t), one_gene_two_names=sum(1 for r in t if r["one_gene_two_names"]),
                            remain_by_id=sum(1 for r in t if r["remains_by_id"])) for m, t in tops.items()}
    out = dict(series=series, series_fold=FO.fold(series), half="open",
               lists={role: listed(x) for role, x in zip(ROLES, side)},
               join="by name, keeping every row: a name absent from a sample counts 0 there",
               measures=out_measures, min_molecules_for_log2_ratio=MIN_MOLECULES,
               remain_rule="joined by gene id over the same ids, the difference is at least half the difference by name",
               whole_lists={"older_to_newer": joins(a, b), "newer_to_older": joins(b, a)})
    if graph:
        out["idtrack_names_only"] = names_only(side, graph, list(tops.values()))
    with open(CE.rec(f"instance_{series}.json"), "w") as fh:
        json.dump(out, fh, indent=1, default=sorted)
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


def names_only(side, graph, rows_top):
    """IDTrack on the names alone of each list (no ids, no release): the list dated by IDTrack (`words.date` on the
    distinct names), read at its dating (IDTrack 0.2.0's range, read whole: `from_release=<range>`; a tree with source
    inference: the band's first release, the one release it reads at), then `convert_many` to the target release (database
    `base_ensembl_gene`, inferred links allowed). Returns the datings and the reading judged on the open half
    (`judge`)."""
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
    return dict(dating={role: dict(band=x["band"], read_at=x["read_at"]) for role, x in zip(ROLES, ans)},
                **judge(side, ans, rows_top))


def judge(side, ans, rows_top):
    """IDTrack's reading of the two lists by name (`ans`: per list its answer for each name, `by`), on the rows of the
    open half (the instance is a case: no row of the sealed half or of both is written): `rows_older_to_newer`, how
    each row of the older list whose gene id is of the open half meets the newer's rows (right when the rows met carry
    the older row's own gene id); `pairs`, the names of the largest differences that are one gene under two names, every
    gene id of the open half, and how many IDTrack reads as one gene."""
    a, b = side
    b_by_answer = collections.defaultdict(set)
    for i, n in b["feats"]:
        for g in ans[1]["by"].get(n, ()):
            b_by_answer[g].add(i)
    rows_ = collections.Counter()
    units = set()
    for i, n in a["feats"]:
        if FO.fold(i) != "open":
            continue
        units.add(i)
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
        rows_[key] += 1
    pairs = []
    for r in {r["name"]: r for t in rows_top for r in t if r["one_gene_two_names"]}.values():
        if any(f != "open" for f in r["folds"]):
            continue
        n = r["name"]
        ga = ans[0]["by"].get(n) or frozenset().union(*(ans[0]["by"].get(o, frozenset()) for o in r["other_names"]))
        gb = ans[1]["by"].get(n) or frozenset().union(*(ans[1]["by"].get(o, frozenset()) for o in r["other_names"]))
        pairs.append(dict(name=n, other_names=r["other_names"], read_as_one=bool(ga) and ga == gb))
    return dict(half="open", rows_older_to_newer=dict(sorted(rows_.items())), judged_units=len(units),
                pairs_one_gene_two_names=len(pairs), pairs_read_as_one_gene=sum(1 for p in pairs if p["read_as_one"]),
                pairs_read=[dict(name=p["name"], other_names=p["other_names"]) for p in pairs],
                rule="a row of the first list meets the rows of the second whose names IDTrack reads to a gene it "
                     "reads the first row's name to; right when those rows carry the first row's own gene id")


def chosen():
    """[(series, organism, [two samples])]: the instance the rule chose (`records/census/instance.json`) and the case
    the paper opens on (`case.py`), once where they are the same."""
    with open(CE.rec("instance.json")) as fh:
        inst = json.load(fh)
    out = [(inst["series"], inst["organism"], [s["sample"] for s in inst["samples"]]),
           (CASE.SERIES, CASE.ORGANISM, list(CASE.SAMPLES))]
    if out[0][0] == out[1][0]:
        if sorted(out[0][2]) != sorted(out[1][2]):
            raise SystemExit(f"instance: the rule chose the case's series {CASE.SERIES} with other samples; "
                             "one file per series holds one pair")
        return out[1:]
    return out


def files_of(series, sample):
    """(sample, its list's file, its matrix's file) from the series' listing."""
    fs = sample_files(series, sample)
    return (sample, [f["name"] for f in fs if f["kind"] == "list"][0], [f["name"] for f in fs if f["kind"] == "mtx"][0])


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
            runs = [(a.series, [tuple(x.split(":")) for x in a.sample], a.organism)]
        else:  # the instance the rule chose (`choose`) and the case the paper opens on, their files fetched first
            runs = []
            for series, organism, samples in chosen():
                fetch(series, samples)
                runs.append((series, [files_of(series, s_) for s_ in samples], organism))
        for series, samples, organism in runs:
            opening(series, samples, a.graph, organism)
            path = CE.rec(f"instance_{series}.json")
            with open(path, "rb") as fh:
                data = fh.read()
            print(os.path.basename(path), len(data), hashlib.sha256(data).hexdigest())
        return 0
    print(json.dumps({"choose": choose, "fetch": fetch, "compare": compare}[a.step](), default=str)[:3000])
    return 0


if __name__ == "__main__":
    sys.exit(main())
