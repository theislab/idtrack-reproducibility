"""IDTrack's answers to every question, named by the package's version.

Usage: python -m idtrack_reproducibility.experiments.uc_lncrna.answers --graph <human graph> --label <version>
       [--target <release>] [--questions tables/questions.tsv] [--out answers.tsv]

Runs in an environment with IDTrack importable (the version under test). Writes `answers/<label>/answers.tsv` (the
routes' schema of `routes.COLUMNS`, with `match`, `read_at`, `inferred`, `other_readings` (the releases at which the
string names another gene, `|`-joined, as the result lists them) and `seconds`) and `answers/<label>/manifest.json`
(the package's version, the graph's file and size, the time taken).

The routes (`ROUTES`):

- `idtrack_undated`: `convert(name)` with no release: what one call answers when the reader does not know the
  release;
- `idtrack_recorded`: the same with inferred links off (`inference=False`; `allow_bridges=False` before IDTrack
  0.2.0): recorded links only;
- `idtrack_self_dated`: the paper's names dated by IDTrack itself (`words.date`: the range of `date_list`, or the
  first release of the band of `source_inference` on a tree that has it), then
  `convert(name, from_release=<that release or range>)`;
- `idtrack_given`: `convert(name, from_release=<the stated release>)` where the paper states one (else not asked);
- `idtrack_era`: `convert(name, from_release=<the era release>)` (a sensitivity: the release rule of the archive-file
  route `era`).
"""
import argparse
import csv
import json
import os
import sys
import time

from idtrack_reproducibility import words as W
from idtrack_reproducibility.experiments.uc_lncrna import paths as P

ROUTES = ("idtrack_undated", "idtrack_recorded", "idtrack_self_dated", "idtrack_given", "idtrack_era")
COLUMNS = ("unit", "name", "route", "release", "answer", "status", "tier", "match", "read_at", "inferred",
           "other_readings", "seconds")


def base(x):
    return x.split(".")[0]


def row_of(u, n, route, release, res, seconds, of):
    best = list(res.view("best")) if res.candidates else []
    genes = sorted({base(c.target) for c in best})
    other = sorted({r for o in res.other_readings for r in (o.releases or ())})
    st = "one" if len(genes) == 1 else "several" if genes else ("not_a_name" if res.graph_id is None else "none")
    links = W.most_bridges(best)  # on 0.2.0, 1 where a best candidate rests on an inferred link; None: no route stated
    return dict(unit=u, name=n, route=route, release=release or "", answer="|".join(genes), status=st,
                tier="" if links is None or not genes else ("inferred" if links else "recorded"),
                match=res.match or "", read_at=W.read_at(res, of) or "", inferred="" if links is None else int(links > 0),
                other_readings="|".join(str(r) for r in other), seconds=round(seconds, 4))


def dated(api, names):
    """Where the paper's names are dated (`words.date`: a range, or a release on a tree with source inference), or
    None where no name counts."""
    d = W.date(api, sorted(names))
    return None if d is None else d["read"]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--graph", required=True)
    ap.add_argument("--label", required=True)
    ap.add_argument("--target", type=int, default=P.SNAPSHOT)
    ap.add_argument("--questions", default=None, help="a questions table (default tables/questions.tsv)")
    ap.add_argument("--out", default=None, help="the answers table (default answers/<label>/answers.tsv)")
    args = ap.parse_args(argv)
    import idtrack
    from idtrack import API
    t0 = time.time()
    api = API.load(args.graph)
    of = W.interface_of(api)
    load = time.time() - t0
    qs = list(csv.DictReader(open(args.questions or P.tables("questions.tsv")), delimiter="\t"))
    by_paper = {}
    for q in qs:
        by_paper.setdefault(q["unit"], set()).add(q["name"])
    self_rel = {u: dated(api, ns) for u, ns in by_paper.items()}
    out = []
    t1 = time.time()
    for q in qs:
        u, n = q["unit"], q["name"]
        asks = [("idtrack_undated", None, {}), ("idtrack_recorded", None, dict(inference=False)),
                ("idtrack_self_dated", self_rel[u], {}), ("idtrack_given", q.get("stated_release") or None, {}),
                ("idtrack_era", q.get("era_release") or None, {})]
        for route, rel, kw in asks:
            if route in ("idtrack_self_dated", "idtrack_given", "idtrack_era") and not rel:
                out.append(dict(unit=u, name=n, route=route, release="", answer="", status="not_asked", tier="",
                                match="", read_at="", inferred="", other_readings="", seconds=""))
                continue
            s = time.time()
            at = (int(rel) if isinstance(rel, (str, int)) else rel) if rel else None  # a range the dating gives, as it is
            res = api.convert(n, from_release=at, to_release=args.target, **W.arguments(kw, of))
            out.append(row_of(u, n, route, rel, res, time.time() - s, of))
    path = args.out or P.answers(args.label, "answers.tsv")
    with open(P.ensure(path), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t")
        w.writeheader()
        w.writerows(out)
    with open(os.path.join(os.path.dirname(path), "manifest.json" if not args.out else
                           os.path.basename(path) + ".json"), "w") as fh:
        json.dump(dict(idtrack_version=getattr(idtrack, "__version__", "?"), label=args.label, graph=os.path.basename(args.graph),
                       graph_bytes=os.path.getsize(args.graph), target=args.target, load_seconds=round(load, 1),
                       answer_seconds=round(time.time() - t1, 1), questions=len(qs),
                       self_dated={u: r for u, r in sorted(self_rel.items())}), fh, indent=1, default=str)
    print(len(out), "answers in", round(time.time() - t1, 1), "s")


if __name__ == "__main__":
    sys.exit(main())
