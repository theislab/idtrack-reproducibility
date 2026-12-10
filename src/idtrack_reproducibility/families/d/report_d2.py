"""D2's own report (beside F0's report.tsv): source inference by list size and noise, and how the answers miss.

Usage: report_d2.py <scored folder> --organism <o> [--sets d2_v3]

Usage (the band's price): report_d2.py <scored folder> --organism <o> --price [--sets <sets>]

Writes `<scored>/d2/`:
  synthetic.tsv  size, noise: lines, right, wrong, rate; of the wrong: the answer holds the expected releases and more
                 (`superset`: IDTrack ties releases the GTFs tell apart), a part of them (`subset`), other releases
                 (`other`), with the drawn release among the answer (`drawn_in_answer`)
  price.tsv      (`--price`; the judge accepts any answer between the exact tie and the band, so what the
                 band costs and gains is measured beside the rate) per stratum and per group (`d2_synth_ids`, every
                 synthetic id list; `*`): lines judged, right, wrong, rate; the number of releases per answer (mean,
                 median), of the tie and of the band (mean); the share of answers that hold the drawn release, whose first
                 (best) origin is the drawn release, and that are the exact tie; and for a tree that dates the list
                 (below) the answers the tree calls not datable (`not_datable`) and, of them, those without a range
                 (`no_range`)
  lines.tsv.gz   (`--price`) every D2 line: qid, stratum, drawn, tie, band, answer, first origin, outcome, datable
The answer of a right line is its expected set (F0 stores the answer of non-right rows only); `--price` reads the
answers themselves. The first origin is the first release the call returned (the answer's `flags.order`, recorded since
2026-11-20); for an answer stored without it, the documented order of `d4c2dda` and `71690ab` (the tied releases,
ascending: the first is the lowest), else unknown (empty).

A tree without `infer_source` that dates a list (IDTrack 0.2.0's `date_list`; `families/asked.py`) answers a D2 line
with the releases of the list's range. A range has no first origin: nothing is chosen within it, so `first` and
`first_is_drawn` are empty for such a tree. Its answers carry the dating's own word on the list (the answer's
`flags.datable` and `flags.range`): `not_datable` counts the judged answers whose dating says the list cannot be read at
its range (no range, or one too wide), `no_range` those of them with no range at all, which are the empty answers the
judge calls wrong where Ensembl's records date the list; `datable` in `lines.tsv.gz` is `yes` or `no` per line. The
three are empty for an answer of source inference, which has no such word.

A folder with no answer or no outcome (a tree whose D2 lines no call answers: the runner names them in
`answers/skipped_*.json`) gets each table with its header alone, and the log says what is empty and why.
"""
import argparse
import collections
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
from idtrack_reproducibility.families import lines as L
from idtrack_reproducibility.families import report as RP


ASCENDING = ("d4c2dda", "71690ab")  # trees whose infer_source returns the tied releases in ascending order


def empty_because(folder):
    """Why a folder holds no answer of D2: the lines not asked as calls the tree removed (`answers/skipped_*.json`),
    else that none is stored."""
    import glob
    import json
    n, removed = 0, set()
    for p in glob.glob(os.path.join(folder, "answers", "skipped_*.json")):
        d = json.load(open(p))
        n += int(d.get("n") or 0)
        removed |= set(d.get("removed_calls") or ())
    if n:
        calls = ", ".join(sorted(removed)) if removed else "named in answers/skipped_*.json"
        return f"{n} lines not asked, each a call the tree removed ({calls})"
    return "no answer is stored"


def price(a):
    """`--price` (module docstring)."""
    import gzip
    import json
    import statistics
    import pandas as pd
    from idtrack_reproducibility.families import common as C
    sets = a.sets.split(",") if a.sets else [x for x in L.set_names("d", a.organism) if x.startswith("d2")]
    lines = {q["qid"]: q for q in L.load("d", a.organism, sets)[0] if q["qid"].startswith("d2")}
    info = json.load(open(os.path.join(a.scored, "run.json")))
    ascending = any(str(info.get("commit") or "").startswith(t) for t in ASCENDING)
    cols = ["qid", "view", "outcome", "got", "flags"]
    files = C.answer_files(a.scored)
    if files:
        ans = pd.concat([pd.read_parquet(f, columns=cols) for f in files])
    else:
        ans = pd.DataFrame(columns=cols)
        print(f"no answer of D2 in {a.scored}: {empty_because(a.scored)}; price.tsv and lines.tsv.gz hold their "
              "headers", file=sys.stderr)
    ans = ans[ans.qid.isin(lines.keys())].drop_duplicates(["qid", "view"], keep="last")
    outc = RP.read_outcomes(a.scored, columns=["qid", "outcome"])
    outc = dict(zip(outc["qid"], outc["outcome"]))
    out = os.path.join(a.scored, "d2")
    os.makedirs(out, exist_ok=True)
    groups = collections.defaultdict(list)
    with gzip.open(os.path.join(out, "lines.tsv.gz"), "wt") as fo:
        fo.write("qid\tstratum\tdrawn\ttie\tband\tanswer\tfirst\toutcome\tdatable\n")
        for qid, o, got, flags in zip(ans["qid"], ans["outcome"], ans["got"], ans["flags"]):
            q = lines[qid]
            g = sorted({str(x) for x in (got if got is not None else [])}, key=int) if o == "answer" else []
            flags = json.loads(flags) if isinstance(flags, str) and flags else {}
            order = flags.get("order")
            first = str(order[0]) if order else (g[0] if g and ascending else "")
            # a dating's own word on the list (an answer of `date_list`); None for an answer of source inference
            datable = bool(flags["datable"]) if o == "answer" and flags.get("datable") is not None else None
            oc = outc.get(qid, "")
            drawn = "" if q.get("drawn") is None else str(q["drawn"])
            fo.write("\t".join([qid, q["stratum"], drawn, ",".join(q["expect"]), ",".join(q.get("band") or []), ",".join(g),
                                 first, oc, "" if datable is None else "yes" if datable else "no"]) + "\n")
            if q.get("open") or oc not in ("right", "wrong", "error"):
                continue
            rec = dict(outcome=oc, width=len(g), tie=len(q["expect"]), band=len(q.get("band") or []),
                       drawn=(drawn in g) if drawn else None, first=(first == drawn) if drawn and first else None,
                       is_tie=set(g) == set(q["expect"]), datable=datable,
                       no_range=None if datable is None else flags.get("range") is None)
            st = q["stratum"]
            for k in (st, "d2_synth_ids" if st.startswith("d2_synth_") and "names" not in st and "versioned" not in st else None, "*"):
                if k:
                    groups[k].append(rec)
    cols = ["stratum", "lines", "right", "wrong", "rate", "width_mean", "width_median", "tie_mean", "band_mean",
            "holds_drawn", "first_is_drawn", "is_tie", "not_datable", "no_range"]
    with open(os.path.join(out, "price.tsv"), "w") as fo:
        fo.write("\t".join(cols) + "\n")
        for k in sorted(groups):
            rs = groups[k]
            n = len(rs)
            right = sum(r["outcome"] == "right" for r in rs)
            dr = [r["drawn"] for r in rs if r["drawn"] is not None]
            fi = [r["first"] for r in rs if r["first"] is not None]
            dated = [r for r in rs if r["datable"] is not None]
            row = [k, n, right, n - right, f"{right / n:.4f}", f"{sum(r['width'] for r in rs) / n:.2f}",
                   f"{statistics.median(r['width'] for r in rs):g}", f"{sum(r['tie'] for r in rs) / n:.2f}",
                   f"{sum(r['band'] for r in rs) / n:.2f}", f"{sum(dr) / len(dr):.4f}" if dr else "",
                   f"{sum(fi) / len(fi):.4f}" if fi else "", f"{sum(r['is_tie'] for r in rs) / n:.4f}",
                   sum(not r["datable"] for r in dated) if dated else "",
                   sum(not r["datable"] and r["no_range"] for r in dated) if dated else ""]
            fo.write("\t".join(map(str, row)) + "\n")
    print(open(os.path.join(out, "price.tsv")).read())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("scored")
    ap.add_argument("--organism", required=True)
    ap.add_argument("--sets", default="d2_v3")
    ap.add_argument("--price", action="store_true", help="the band's price: price.tsv and lines.tsv.gz")
    a = ap.parse_args()
    if a.price:
        if a.sets == "d2_v3":
            a.sets = None  # every published D2 set
        return price(a)
    lines, _, _ = L.load("d", a.organism, a.sets.split(","))
    by = {q["qid"]: q for q in lines if q["qid"].startswith("d2")}
    df = RP.read_outcomes(a.scored, columns=["qid", "outcome", "got"])
    df = df[df["qid"].isin(by.keys())]
    if df.empty:
        print(f"no outcome of D2 in {a.scored}: {empty_because(a.scored)}; synthetic.tsv holds its header",
              file=sys.stderr)
    out = os.path.join(a.scored, "d2")
    os.makedirs(out, exist_ok=True)
    syn = collections.defaultdict(collections.Counter)
    for qid, o, got in zip(df["qid"], df["outcome"], df["got"]):
        q = by[qid]
        E = set(q["expect"])
        g = E if o == "right" else set((got or "").split(",")) - {""}
        if qid.startswith("d2s|"):
            for key in ((q["size"], q["noise"]), (q["size"], "*"), ("*", q["noise"]), ("*", "*")):
                c = syn[key]
                c["lines"] += 1
                c[o] += 1
                if o == "wrong":
                    c["superset" if g > E else "subset" if g and g < E else "other"] += 1
                    c["drawn_in_answer"] += str(q["drawn"]) in g
    with open(os.path.join(out, "synthetic.tsv"), "w") as fo:
        keys = ["lines", "right", "wrong", "undetermined", "error", "timeout", "superset", "subset", "other", "drawn_in_answer"]
        fo.write("\t".join(["size", "noise"] + keys + ["rate"]) + "\n")
        for (s, n), c in sorted(syn.items(), key=lambda kv: (str(kv[0][0]).zfill(5), kv[0][1])):
            den = c["right"] + c["wrong"] + c["error"]
            fo.write("\t".join(map(str, [s, n] + [c[k] for k in keys] + [f"{c['right'] / den:.4f}" if den else ""])) + "\n")
    print(open(os.path.join(out, "synthetic.tsv")).read())


if __name__ == "__main__":
    main()
