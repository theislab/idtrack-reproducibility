"""A random cut of every tested shared reference: the test of names alone on the census's shared references
(`shared_references.py`; docs/experiments/uc_lists.md, "Names alone on the census's shared references") run again on
a seeded draw of each tested list's scored rows, as a deposit's list cut to the genes it kept
(docs/experiments/uc_lists.md, "A random cut of every tested shared reference").

    python -m idtrack_reproducibility.experiments.uc_lists.shared_references_cut frame --label <label> \
        [--store <folder>]
    python -m idtrack_reproducibility.experiments.uc_lists.shared_references_cut routes --organism <organism> \
        [--store <folder>]
    python -m idtrack_reproducibility.experiments.uc_lists.shared_references_cut answers --organism <organism> \
        --graph <graph file> --label <label> [--shard <i>/<n>] [--store <folder>]
    python -m idtrack_reproducibility.experiments.uc_lists.shared_references_cut score --label <label> \
        [--store <folder>]

The rule, fixed before any answer was read:

- **What is read.** The stored files of the test of the whole lists (`shared_references.folder`: its tested lists,
  `reference/deposits.tsv` and `reference/rows/`; their truth, `routes/<content>.truth.tsv.gz`; their routes' and
  IDTrack's answers and IDTrack's dating of each whole list, `routes/`, `answers/idtrack_<label>/`; its table per
  reference, `scores/<label>/references.tsv`). The 172 tested references and their rows scored there are counted again
  from these files and checked against that table (the scored rows of every reference); the step stops where they
  differ.
- **The cut.** For every tested reference, the rows the test of the whole list scored (truth of one of the classes
  `score.SCORED`, and a name the list carries on one row only), sorted by row; `N` (2,000) of them drawn by
  `random.Random(f"{SEED}:{content}")` (`SEED` 20261214), all of them where fewer, then listed in the list's order.
  The rows keep their numbers, names and truth. Nothing else of the reference is kept: the cut list is the input, as
  a deposit's list cut to the genes it kept.
- **The routes and the scoring.** Those of the test of the whole lists, unchanged: the experiment's own steps with
  its area moved to this analysis' folder (`moved_area`): `routes.build` and `answers.run` (IDTrack 0.2.0 on its
  released graph, the environment and the graphs the whole lists were answered with). The reference's release (the
  census's dating by overlap of the whole list's gene ids, its band and r*) is the deposit's, as there: the routes
  given a release read the cut at r*; IDTrack dating the list by itself dates the cut from its names alone. Every row
  is scored by `shared_references.tally` (`score.outcome`); the routes reported are `shared_references.REPORTED`.
- **What is reported** (`scores/<label>/`). Per reference and route (`references.tsv`), the cut's rows right, on
  another gene, tied and with no gene, over its scored rows and its rows at issue (those exact matching does not get
  right), and the same rows as the test of the whole list answered them (`list` `whole`: the whole list's stored
  answers on the rows drawn), with the number of rows whose answer differs between the two; pooled per organism and
  over both, on each half and both, as sums and as shares weighted by the series that carry each reference, each share
  with a 95 % interval from 2,000 resamples of references (`shared_references.pooled`, `pooled.tsv`). Per reference
  (`dating.tsv`): the release or range IDTrack reads the whole list and the cut at (`words.date`'s `read`), and how
  the cut's stands to the whole list's (`RELATIONS`: the same; inside it; around it; overlapping it; apart from it;
  the cut not dated; the whole list not dated; neither), and whether it holds r*.
- **Cost.** Estimated before the run from the test of the whole lists' measured cost (its document section).

Writes `<store>/uc_lists/derived/shared_references_cut/` (`after_store.root`: the argument `--store`, else the variable
`IDTRACK_REPRO_AFTER_STORE`, else the configuration's experiments location): `frame.json`, `reference/deposits.tsv`
and `reference/rows/<content>.tsv.gz`, `routes/`, `answers/idtrack_<label>/<organism>/` and `scores/<label>/`. A
step continues what it finds stored, as the test of the whole lists' steps do.
"""

from __future__ import annotations

import argparse
import collections
import contextlib
import json
import os
import random

from idtrack_reproducibility.experiments import after_store as AS
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.uc_lists import design as D
from idtrack_reproducibility.experiments.uc_lists import shared_references as SH

AREA = ("uc_lists", "derived", "shared_references_cut")
"""The analysis' folder under the store: beside the test of the whole lists."""
SEED = 20261214
N = 2000
RELATIONS = ("same", "inside", "around", "overlapping", "apart", "cut_not_dated", "whole_not_dated", "neither_dated")
"""How the cut's dating stands to the whole list's (module docstring)."""


def folder(store: str | None = None) -> str:
    """`<store>/uc_lists/derived/shared_references_cut`."""
    return AS.path(*AREA, store=store)


@contextlib.contextmanager
def moved_area(store: str | None = None):
    """The experiment's steps with its area moved to this analysis' folder (as `shared_references.moved_area`)."""
    original = D.area
    base = folder(store)

    def area(*parts):
        if parts[:2] == ("derived", "tables"):
            return original(*parts)
        if not parts or parts[0] != "derived":
            raise ValueError(f"the analysis writes only derived files, not {parts}")
        return os.path.join(base, *parts[1:])

    D.area = area
    try:
        yield base
    finally:
        D.area = original


def scored_rows(truth: list[dict]) -> list[str]:
    """The rows the test of a whole list scores (`shared_references.tally`): truth of a scored class and a name the
    list carries once, by row."""
    from idtrack_reproducibility.experiments.uc_lists import score as SC

    repeats = collections.Counter(t["token"] for t in truth)
    return sorted((t["row"] for t in truth if t["truth_class"] in SC.SCORED and repeats[t["token"]] == 1), key=int)


def cut(rows: list[str], content: str) -> list[str]:
    """`N` of the rows drawn by the seed (all where fewer), in the list's order."""
    pick = rows if len(rows) <= N else random.Random(f"{SEED}:{content}").sample(rows, N)
    return sorted(pick, key=int)


def frame(label: str, store: str | None = None) -> dict:
    """The cut of every tested reference, written as the experiment's reference step writes its inputs; the
    references and their scored rows checked against the test of the whole lists' table."""
    whole = SH.folder(store)
    deposits = D.read_tsv(os.path.join(whole, "reference", "deposits.tsv"))
    table = D.read_tsv(os.path.join(whole, "scores", label, "references.tsv"))
    want = {r["content"]: int(r["scored"]) for r in table if r["route"] == "exact_target"}
    base = folder(store)
    out, meta = [], dict(references=len(deposits), rows_drawn=0, scored_whole=0, drawn_all=0)
    for d in deposits:
        c = d["content"]
        truth = D.read_tsv(os.path.join(whole, "routes", f"{c}.truth.tsv.gz"))
        rows = scored_rows(truth)
        if len(rows) != want.get(c):
            raise SystemExit(f"shared_references_cut: {c[:12]}: {len(rows)} scored rows, the table {want.get(c)}")
        keep = set(cut(rows, c))
        ref = [r for r in D.read_tsv(os.path.join(whole, "reference", "rows", f"{c}.tsv.gz")) if r["row"] in keep]
        D.write_tsv(os.path.join(base, "reference", "rows", f"{c}.tsv.gz"), ref,
                    ["row", "token", "read_as", "truth_id", "truth_status"])
        out.append(dict(d, rows=len(ref), distinct=len({r["token"] for r in ref}), reference_rows=len(ref),
                        reference_pairs=len(ref), one=len(ref)))
        meta["rows_drawn"] += len(ref)
        meta["scored_whole"] += len(rows)
        meta["drawn_all"] += int(len(rows) <= N)
    if set(want) != {d["content"] for d in deposits}:
        raise SystemExit("shared_references_cut: the tested lists are not those of the whole lists' table")
    D.write_tsv(os.path.join(base, "reference", "deposits.tsv"), out, list(out[0]) if out else None)
    with open(os.path.join(base, "frame.json"), "w") as fh:
        json.dump(dict(meta, seed=SEED, n=N), fh, indent=1, sort_keys=True)
    return meta


def deposits(store: str | None = None, organism: str | None = None) -> list[dict]:
    rows = D.read_tsv(os.path.join(folder(store), "reference", "deposits.tsv"))
    return [d for d in rows if organism is None or d["organism"] == organism]


def routes(organism: str, store: str | None = None) -> list[str]:
    """The experiment's routes and truth (`routes.build`) for the cut lists of one organism not stored yet."""
    from idtrack_reproducibility.experiments.uc_lists import routes as RT

    with moved_area(store) as base:
        todo = [d["content"] for d in deposits(store, organism)
                if not os.path.exists(os.path.join(base, "routes", f"{d['content']}.truth.tsv.gz"))]
        if todo:
            RT.build(todo)
    return todo


def answers(organism: str, graph: str, label: str, store: str | None = None, shard: str = "0/1") -> str:
    """IDTrack's answers (`answers.run`) for the cut lists of one organism, or of one shard of them."""
    from idtrack_reproducibility.experiments.uc_lists import answers as AN

    i, n = map(int, shard.split("/"))
    only = [d["content"] for d in deposits(store, organism)][i::n]
    with moved_area(store):
        return AN.run(organism, graph, label, only=only) if only else ""


def _answers(base: str, label: str, d: dict) -> dict:
    """{row: {route: answer row}} of a list's stored routes and IDTrack's answers in a folder."""
    c = d["content"]
    ans = collections.defaultdict(dict)
    for r in D.read_tsv(os.path.join(base, "routes", f"{c}.tsv.gz")):
        ans[r["row"]][r["route"]] = r
    for r in D.read_tsv(os.path.join(base, "answers", f"idtrack_{label}", d["organism"], f"{c}.tsv.gz")):
        ans[r["row"]][r["route"]] = r
    return ans


def _range(text: str) -> tuple[int, int] | None:
    text = (text or "").strip()
    if not text:
        return None
    lo, _, hi = text.partition("-")
    return int(lo), int(hi or lo)


def relation(cut_read: str, whole_read: str) -> str:
    """How the cut's release or range stands to the whole list's (`RELATIONS`)."""
    a, b = _range(cut_read), _range(whole_read)
    if a is None or b is None:
        return "neither_dated" if a is None and b is None else ("cut_not_dated" if a is None else "whole_not_dated")
    if a == b:
        return "same"
    if b[0] <= a[0] and a[1] <= b[1]:
        return "inside"
    if a[0] <= b[0] and b[1] <= a[1]:
        return "around"
    if a[0] <= b[1] and b[0] <= a[1]:
        return "overlapping"
    return "apart"


def score(label: str, store: str | None = None) -> str:
    """`scores/<label>/references.tsv`, `pooled.tsv` and `dating.tsv` (module docstring)."""
    from idtrack_reproducibility.experiments.uc_lists import score as SC

    des = D.design()
    nboot, seed = des["score"]["bootstrap"], des["dating"]["seed"]
    base, whole = folder(store), SH.folder(store)
    gone = FO.seen(SH.EXPERIMENT)
    per_ref, datings = {"cut": [], "whole": []}, []
    for d in deposits(store):
        c = d["content"]
        truth = D.read_tsv(os.path.join(base, "routes", f"{c}.truth.tsv.gz"))
        drawn = {t["row"] for t in truth}
        mine = _answers(base, label, d)
        theirs = {r: a for r, a in _answers(whole, label, d).items() if r in drawn}
        differ = {r: sum(1 for row in drawn if (mine.get(row, {}).get(r) or {}).get("answer") !=
                         (theirs.get(row, {}).get(r) or {}).get("answer")) for r in SH.REPORTED}
        units = d["series"].split()
        head = dict(key=d["key"], organism=d["organism"], band=f"{d['band_lo']}-{d['band_hi']}", r_star=d["r_star"],
                    series_carrying=len(units), list_series=d["reference_series"], list=d["paths"], content=c,
                    fold=d["fold"], unit=SC.fold_unit(units, gone), rows=len(truth))
        for which, ans in (("cut", mine), ("whole", theirs)):
            counts = SH.tally(truth, ans)
            for r in SH.REPORTED:
                x = counts[r]
                per_ref[which].append(dict(head, answers_from=which, route=r, scored=x["scored_n"],
                                           at_issue=x["issue_n"], named_by_id=x["named_by_id"],
                                           **{o: x[f"scored_{o}"] for o in SH.OUTCOMES},
                                           **{f"at_issue_{o}": x[f"issue_{o}"] for o in SH.OUTCOMES},
                                           missing=x["scored_missing"], answers_differ=differ[r]))
        dc = D.read_tsv(os.path.join(base, "answers", f"idtrack_{label}", d["organism"], "dating", f"{c}.tsv"))[0]
        dw = D.read_tsv(os.path.join(whole, "answers", f"idtrack_{label}", d["organism"], "dating", f"{c}.tsv"))[0]
        rc = _range(dc["read"])
        datings.append(dict(key=d["key"], organism=d["organism"], content=c, fold=d["fold"],
                            series_carrying=len(units), rows=len(truth), r_star=d["r_star"],
                            census_band=f"{d['band_lo']}-{d['band_hi']}", whole_read=dw["read"],
                            whole_band=dw["band"], cut_read=dc["read"], cut_band=dc["band"],
                            cut_found=dc["found"], cut_not_found=dc["not_found"],
                            relation=relation(dc["read"], dw["read"]),
                            cut_holds_r_star=int(bool(rc and d["r_star"] and rc[0] <= int(d["r_star"]) <= rc[1]))))
    out = os.path.join(base, "scores", label)
    os.makedirs(out, exist_ok=True)
    rows = per_ref["cut"] + per_ref["whole"]
    D.write_tsv(os.path.join(out, "references.tsv"), rows, list(rows[0]) if rows else None)
    pooled = [dict(answers_from=which, **p) for which in ("cut", "whole")
              for p in SH.pooled(per_ref[which], nboot, seed)]
    D.write_tsv(os.path.join(out, "pooled.tsv"), pooled, list(pooled[0]) if pooled else None)
    D.write_tsv(os.path.join(out, "dating.tsv"), datings, list(datings[0]) if datings else None)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="step", required=True)
    for name in ("frame", "routes", "answers", "score"):
        p = sub.add_parser(name)
        p.add_argument("--store", default=None, help="the folder laid out as the experiments location "
                                                       "(after_store.root)")
        if name in ("routes", "answers"):
            p.add_argument("--organism", required=True, choices=D.ORGANISMS)
        if name == "answers":
            p.add_argument("--graph", required=True)
            p.add_argument("--shard", default="0/1", help="i/n: the lists at positions i, i+n, ... (default all)")
        if name in ("frame", "answers", "score"):
            p.add_argument("--label", required=True, help="IDTrack's version: it names the outputs")
    a = ap.parse_args(argv)
    if a.step == "frame":
        print(json.dumps(frame(a.label, a.store), indent=1, sort_keys=True))
    elif a.step == "routes":
        print(len(routes(a.organism, a.store)), "lists read")
    elif a.step == "answers":
        print(answers(a.organism, a.graph, a.label, a.store, a.shard))
    else:
        print(score(a.label, a.store))


if __name__ == "__main__":
    main()
