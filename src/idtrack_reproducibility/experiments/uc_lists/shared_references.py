"""Names alone on the census's shared references: the test of the vendor's lists with their ids hidden
(docs/experiments/uc_lists.md, input `vendor_whole`), run on every shared reference of the census that a stored list
carries with a name beside every gene id (docs/experiments/uc_lists.md, "Names alone on the census's shared
references").

    python -m idtrack_reproducibility.experiments.uc_lists.shared_references frame [--store <folder>]
    python -m idtrack_reproducibility.experiments.uc_lists.shared_references routes --organism <organism> \
        [--store <folder>]
    python -m idtrack_reproducibility.experiments.uc_lists.shared_references answers --organism <organism> \
        --graph <graph file> --label <label> [--shard <i>/<n>] [--store <folder>]
    python -m idtrack_reproducibility.experiments.uc_lists.shared_references score --label <label> [--store <folder>]

The rule, fixed before any answer was read:

- **What is read.** The census's records in the configuration's data root (`<experiments>/survey/records/census/`:
  the readings, the stored contents of each list, the dating by overlap; docs/experiments/survey.md). The shared
  references are made again by the census's own rule and functions: the whole lists dated by overlap, the human lists
  of GRCh37's frozen gene set apart (`survey.analysis.whole`, `grch37_frozen`), each list's gene set keyed as
  `survey.analysis.idset_key` keys it (`idset_key` here, reading each content once), and a gene set found among the
  whole lists of at least `survey.pairs.SHARED` series is a shared reference (the rule of
  `survey.analysis.part_coverage`); the counts of shared references and of the dated series that carry one are checked
  against the census's analysis (`front.packaged_references`), and the step stops where they differ. A reference's organism is that of its first list in the census's order of lists, as
  `front.packaged_references` names it.
- **Which references are tested, and which list of each.** Every shared reference of human or mouse. Of a reference's
  lists (the whole lists whose gene set is the reference), ordered by the number of the series' accession, then the
  accession, then the list's stored name, the first that is dated by its gene ids (`ids_band`) and whose stored
  content gives a non-empty name beside every one of its gene ids (every id of the content is the id of one of its
  (id, name) pairs) is the list read. A reference of another organism, or none of whose lists is so, is not tested:
  it is counted and named in `frame.tsv` with its reason, and no other list or reference takes its place.
- **The rows.** The content's (id, name) pairs in the order of the list (the census stores each pair of a list once).
  The name is the token read; the row's own id is its truth, as the experiment's reference step writes the vendor's
  lists (`reference.py`: status `one`). A row whose name is itself an Ensembl gene id (a reference that names an
  unnamed gene by its id) is read as every other row and counted apart in the tables.
- **The list's release.** The census's dating by overlap of the list's gene ids (`ids_band`), its band; r* is the
  band's newest release, the release IDTrack is given (`idtrack_given`). The experiment's routes read the band as they
  read every input's (`routes.py`): the release's own file at the band's last release, or where the band reaches 98 at
  its last release whose GENCODE file the store holds, and the truth at the target from that release.
- **The routes and the scoring.** The experiment's own steps, unchanged, with the experiment's area moved to this
  analysis' folder (`moved_area`; the gene tables of the experiment are read where they lie): `routes.build` (every
  route without IDTrack and the truth at the target in its tiers) and `answers.run` (IDTrack 0.2.0 on its released
  graph: undated, dated by itself, given r*; inferred links allowed and, apart, recorded links only). Every row is
  scored by the experiment's own rule (`score.outcome`, `score.SCORED`): right, another gene (`wrong`), a tie of
  several genes (`several`, the truth among them or not), no gene (`none`); rows whose truth is `none` (no tier of
  Ensembl's record names a successor) and rows whose name the list carries on more than one row (`repeated_in_list`)
  are not scored and are counted apart, as `score.build` counts them. The rows at issue are those `exact_target` does
  not get right.
- **The routes reported** (`REPORTED`): `exact_target` (exact matching to today's table), `idtrack_undated` (IDTrack
  given no release), `idtrack_selfdated` (IDTrack dating the list by itself, `from_release="infer"` read at its range),
  `idtrack_given` (IDTrack given r*), `table_right` (the release's own file, each gene carried by the gene-level record)
  and `table_right_tiers` (the same through both tiers). The other routes the experiment's steps write (the
  committee's updater, the joins at other releases, the recorded-links twins of IDTrack's routes) are stored and not
  reported.
- **What is reported** (`scores/<label>/references.tsv`, one row per tested reference and route; `pooled.tsv`). Per
  reference: its organism, key, dated band and r*, the series that carry it, the list read (its series and stored
  name), its rows, the rows scored, at issue and not scored by reason, the rows named by an id; per route, the rows
  right, on another gene, returned as a tie and with no gene, over the scored rows and over the rows at issue. Pooled,
  per organism and over both, on each half of the fold and on both halves (`fold.halves`; a reference is a content
  shared by several series, sealed when any of its series is, `fold.of_units`, and the unit that decides its half is
  `score.fold_unit`'s): the sums over references, and the share of each outcome weighted by the series that carry each
  reference (the mean of the references' shares, each weighted by its series), each share with a 95 % interval from
  2,000 resamples of references (`score.boot_ci`, the design's seed). Beside them, the share of the census's dated
  series that carry a tested reference (a series and organism of `survey.analysis.series_releases` with a whole list
  of a tested gene set), with the census's own count for all shared references.
- **Cost.** One list, every step, was timed before the rest was run; the measurement and the cost of the whole run
  are in the document's section.

Writes `<store>/uc_lists/derived/shared_references/` (`after_store.root`: the argument `--store`, else the variable
`IDTRACK_REPRO_AFTER_STORE`, else the configuration's experiments location): `frame.tsv` and `frame.json` (every shared
reference, tested or not, with its reason; the census's counts checked), `reference/deposits.tsv` and
`reference/rows/<content>.tsv.gz` (the tested lists as the experiment's reference step writes its inputs), `routes/`,
`answers/idtrack_<label>/<organism>/` and `scores/<label>/` as the experiment's steps write theirs. A step continues
what it finds stored: `routes` reads a content again only where its truth file is missing, `answers` only where its
answers' file is missing (`answers.run`).
"""

from __future__ import annotations

import argparse
import collections
import contextlib
import json
import os
import re

from idtrack_reproducibility.experiments import after_store as AS
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.uc_lists import design as D

AREA = ("uc_lists", "derived", "shared_references")
"""The analysis' folder under the store: beside the experiment's own derived files."""
REPORTED = ("exact_target", "table_right", "table_right_tiers", "idtrack_undated", "idtrack_selfdated",
            "idtrack_given")
"""The routes the analysis reports, in this order."""
OUTCOMES = ("right", "wrong", "several", "none")
"""The outcomes of a scored row: right, another gene, a tie of several genes, no gene."""
ENS = re.compile(r"^ENS[A-Z]*G\d{11}$")
EXPERIMENT = "uc_lists"


def folder(store: str | None = None) -> str:
    """`<store>/uc_lists/derived/shared_references`."""
    return AS.path(*AREA, store=store)


@contextlib.contextmanager
def moved_area(store: str | None = None):
    """The experiment's steps with its area moved to this analysis' folder: every derived file under `folder` but the
    experiment's gene tables (`derived/tables/`), which are read where the configuration places them."""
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


def accession_order(d: dict) -> tuple:
    """A list's place in the order of accessions: the series' number, the accession, the list's stored name."""
    acc = d["series"]
    digits = re.sub(r"\D", "", acc)
    return (int(digits) if digits else float("inf"), acc, d["list"])


def idset_key(doc: dict) -> str:
    """A stored content's gene set as the census keys it (`survey.analysis.idset_key`, which reads the content through
    the census's cache of contents): the sha256 of its sorted ids, else of its sorted symbols, its first 20 digits."""
    import hashlib

    vals = doc.get("ids") or doc.get("symbols") or []
    return hashlib.sha256("\n".join(sorted(vals)).encode()).hexdigest()[:20]


def named_throughout(doc: dict) -> bool:
    """Whether a stored content gives a non-empty name beside every one of its gene ids."""
    ids = doc.get("ids") or []
    named = {i for i, s in doc.get("pairs") or [] if s}
    return bool(ids) and set(ids) <= named


def frame(store: str | None = None) -> dict:
    """The shared references of the census, each tested or not with its reason, and the tested lists written as the
    experiment's reference step writes its inputs (module docstring). Checks the census's counts of shared references
    and of the dated series that carry one against its analysis (`analysis_<label>.json`, `front.packaged_references`)
    and stops where they differ."""
    from idtrack_reproducibility.experiments.survey import analysis as AN
    from idtrack_reproducibility.experiments.survey import census as CE
    from idtrack_reproducibility.experiments.survey import pairs as PA

    series_by = AN.last_by(AN.rows("series.jsonl"), "accession")
    ov_all = [d for d in AN.overlap_datings() if d["series"] in series_by]
    ov = [d for d in ov_all if AN.whole(d) and not AN.grch37_frozen(d)]
    srel = AN.series_releases(ov)
    # the census's keys (`part_coverage`): each dated whole list's gene set, read once per stored content
    key_by_content, key_series, key_of = {}, collections.defaultdict(set), collections.defaultdict(list)
    lists_of = collections.defaultdict(list)
    for d in ov:
        if not AN.list_band(d):
            continue
        if d["content"] not in key_by_content:
            key_by_content[d["content"]] = idset_key(CE.get_content(d["content"]))
        k = key_by_content[d["content"]]
        key_series[k].add(d["series"])
        if k not in key_of[(d["series"], d["organism"])]:
            key_of[(d["series"], d["organism"])].append(k)
        lists_of[k].append(d)
    shared = {k for k, v in key_series.items() if len(v) >= PA.SHARED}
    dated_series = {a for (a, _o) in srel}
    carry = {a for (a, o) in srel if any(k in shared for k in key_of.get((a, o), []))}
    census = census_counts(CE)
    got = dict(keys=len(shared), series_k=len(carry), series_n=len(dated_series))
    if census and (census["keys"], census["series_k"], census["series_n"]) != (got["keys"], got["series_k"],
                                                                           got["series_n"]):
        raise SystemExit(f"the shared references made again ({got}) are not the census's ({census})")
    base = folder(store)
    os.makedirs(os.path.join(base, "reference", "rows"), exist_ok=True)
    rows_frame, deposits = [], []
    for k in sorted(shared, key=lambda k: (-len(key_series[k]), k)):
        org = lists_of[k][0]["organism"]  # the first list of the gene set in the census's order of lists
        cands = sorted(lists_of[k], key=accession_order)
        pick, reason = None, ""
        if org not in D.ORGANISMS:
            reason = "organism"
        else:
            pick = next((d for d in cands if d.get("ids_band") and named_throughout(CE.get_content(d["content"]))),
                        None)
            reason = "" if pick else "no list with a name beside every id"
        band = sorted(pick["ids_band"]) if pick else []
        series = sorted(key_series[k])
        rec = dict(key=k, organism=org, series_carrying=len(series), lists=len(cands), tested=int(pick is not None),
                   reason=reason, list=pick["list"] if pick else "", list_series=pick["series"] if pick else "",
                   content=pick["content"] if pick else "", band_lo=band[0] if band else "",
                   band_hi=band[-1] if band else "", fold=FO.of_units(series))
        rows_frame.append(rec)
        if not pick:
            continue
        doc = CE.get_content(pick["content"])
        pairs = [(i, s) for i, s in doc["pairs"] if s]
        D.write_tsv(os.path.join(base, "reference", "rows", f"{pick['content']}.tsv.gz"),
                    (dict(row=i, token=s, read_as=s, truth_id=g, truth_status="one") for i, (g, s) in enumerate(pairs)),
                    ["row", "token", "read_as", "truth_id", "truth_status"])
        deposits.append(dict(content=pick["content"], input="shared_reference", organism=org, series=" ".join(series),
                             lists=len(cands), paths=pick["list"], fold=rec["fold"], rows=len(pairs),
                             distinct=len({s for _, s in pairs}), best_share=1, candidates_at_min=1,
                             reference=pick["content"], reference_series=pick["series"], reference_rows=len(pairs),
                             mode="own", reference_pairs=len(pairs), pairs_best="", band=" ".join(map(str, band)),
                             band_lo=band[0], band_hi=band[-1], r_star=band[-1], one=len(pairs), several=0,
                             not_held=0, no_reference=0, key=k, named_by_id=sum(1 for _, s in pairs if ENS.match(s))))
    D.write_tsv(os.path.join(base, "frame.tsv"), rows_frame)
    D.write_tsv(os.path.join(base, "reference", "deposits.tsv"), deposits)
    tested = {r["key"] for r in rows_frame if r["tested"]}
    covered = {a for (a, o) in srel if any(k in tested for k in key_of.get((a, o), []))}
    meta = dict(shared_references=len(shared), tested=len(tested),
                not_tested=dict(collections.Counter(r["reason"] for r in rows_frame if not r["tested"])),
                tested_by_organism=dict(collections.Counter(r["organism"] for r in rows_frame if r["tested"])),
                dated_series=len(dated_series), series_carrying_a_shared_reference=len(carry),
                series_carrying_a_tested_reference=len(covered), census=census)
    with open(os.path.join(base, "frame.json"), "w") as fh:
        json.dump(meta, fh, indent=1, sort_keys=True)
    return meta


def census_counts(CE) -> dict | None:
    """The census's own counts (`front.packaged_references` of `analysis_<label>.json`, the one analysis file of the
    census's records), or None where the census holds no analysis."""
    import glob

    files = sorted(f for f in glob.glob(CE.rec("analysis_idtrack-*.json")) if not f.endswith("_sealed.json"))
    if not files:
        return None
    with open(files[-1]) as fh:
        pr = json.load(fh)["front"]["packaged_references"]
    return dict(keys=pr["keys"], series_k=pr["series"]["all"]["k"], series_n=pr["series"]["all"]["n"])


def deposits(store: str | None = None, organism: str | None = None) -> list[dict]:
    rows = D.read_tsv(os.path.join(folder(store), "reference", "deposits.tsv"))
    return [d for d in rows if organism is None or d["organism"] == organism]


def routes(organism: str, store: str | None = None) -> list[str]:
    """The experiment's routes and truth (`routes.build`) for the tested lists of one organism whose truth file is not
    stored yet."""
    from idtrack_reproducibility.experiments.uc_lists import routes as RT

    with moved_area(store) as base:
        todo = [d["content"] for d in deposits(store, organism)
                if not os.path.exists(os.path.join(base, "routes", f"{d['content']}.truth.tsv.gz"))]
        if todo:
            RT.build(todo)
    return todo


def answers(organism: str, graph: str, label: str, store: str | None = None, shard: str = "0/1") -> str:
    """IDTrack's answers (`answers.run`) for the tested lists of one organism, or of one shard of them (`i/n`: the
    lists at positions i, i+n, ... of `deposits.tsv`, so that shards run apart); a list whose answers are stored is not
    asked again."""
    from idtrack_reproducibility.experiments.uc_lists import answers as AN

    i, n = map(int, shard.split("/"))
    only = [d["content"] for d in deposits(store, organism)][i::n]
    with moved_area(store):
        return AN.run(organism, graph, label, only=only) if only else ""


def tally(truth: list[dict], ans: dict) -> dict:
    """{route: Counter} of one list, over the scored rows (`scored_<outcome>`) and the rows at issue
    (`issue_<outcome>`), with the rows not scored by reason (module docstring; the rule of `score.build`)."""
    from idtrack_reproducibility.experiments.uc_lists import score as SC

    repeats = collections.Counter(t["token"] for t in truth)
    out = {r: collections.Counter() for r in REPORTED}
    for t in truth:
        a = ans.get(t["row"], {})
        cls = t["truth_class"]
        if cls in SC.SCORED and repeats[t["token"]] > 1:
            cls = "repeated_in_list"
        if cls not in SC.SCORED:
            for r in REPORTED:
                out[r][f"undecided_{cls}"] += 1
                if cls == "none" and r in a and a[r]["answer"]:
                    out[r]["record_none_answered"] += 1
            continue
        oc = {r: SC.outcome(cls, t["truth_target"], a[r]["answer"]) if r in a else "missing" for r in REPORTED}
        issue = oc["exact_target"] != "right"
        for r in REPORTED:
            o = "several" if oc[r] == "several_with_truth" else oc[r]
            out[r][f"scored_{o}"] += 1
            out[r]["scored_n"] += 1
            out[r]["named_by_id"] += bool(ENS.match(t["token"]))
            if issue:
                out[r][f"issue_{o}"] += 1
                out[r]["issue_n"] += 1
    return out


def score(label: str, store: str | None = None) -> str:
    """`scores/<label>/references.tsv` and `pooled.tsv` from the stored truth, routes and answers (module
    docstring)."""
    from idtrack_reproducibility.experiments.uc_lists import score as SC

    des = D.design()
    nboot, seed = des["score"]["bootstrap"], des["dating"]["seed"]
    base = folder(store)
    gone = FO.seen(EXPERIMENT)
    per_ref = []
    for d in deposits(store):
        c = d["content"]
        truth = D.read_tsv(os.path.join(base, "routes", f"{c}.truth.tsv.gz"))
        ans = collections.defaultdict(dict)
        for r in D.read_tsv(os.path.join(base, "routes", f"{c}.tsv.gz")):
            ans[r["row"]][r["route"]] = r
        for r in D.read_tsv(os.path.join(base, "answers", f"idtrack_{label}", d["organism"], f"{c}.tsv.gz")):
            ans[r["row"]][r["route"]] = r
        rstar = next((r["release_read"] for rr in ans.values() for r in rr.values() if r["route"] == "table_right"),
                     "")
        counts = tally(truth, ans)
        units = d["series"].split()
        head = dict(key=d["key"], organism=d["organism"], band=f"{d['band_lo']}-{d['band_hi']}", r_star=d["r_star"],
                    release_read=rstar, series_carrying=len(units), list_series=d["reference_series"], list=d["paths"],
                    content=c, fold=d["fold"], unit=SC.fold_unit(units, gone), rows=len(truth))
        for r in REPORTED:
            x = counts[r]
            per_ref.append(dict(head, route=r, scored=x["scored_n"], at_issue=x["issue_n"],
                                named_by_id=x["named_by_id"], repeated_in_list=x["undecided_repeated_in_list"],
                                record_none=x["undecided_none"], record_none_answered=x["record_none_answered"],
                                **{o: x[f"scored_{o}"] for o in OUTCOMES},
                                **{f"at_issue_{o}": x[f"issue_{o}"] for o in OUTCOMES},
                                missing=x["scored_missing"]))
    out = os.path.join(base, "scores", label)
    os.makedirs(out, exist_ok=True)
    cols = list(per_ref[0]) if per_ref else []
    D.write_tsv(os.path.join(out, "references.tsv"), per_ref, cols)
    D.write_tsv(os.path.join(out, "pooled.tsv"), pooled(per_ref, nboot, seed))
    return out


def pooled(per_ref: list[dict], nboot: int, seed: int) -> list[dict]:
    """Per organism (and over both), half and route, over the scored rows and the rows at issue: the sums over
    references, each outcome's share of the rows, and its share weighted by the series that carry each reference,
    with 95 % intervals from resamples of references (`score.boot_ci`)."""
    from idtrack_reproducibility.experiments.uc_lists import score as SC

    out = []
    for org in ("homo_sapiens", "mus_musculus", "both"):
        for r in REPORTED:
            mine = [x for x in per_ref if x["route"] == r and (org == "both" or x["organism"] == org)]
            for half, part, left in FO.halves(mine, EXPERIMENT, lambda x: x["unit"], lambda x: x["fold"]):
                for rows, pre in (("scored", ""), ("at_issue", "at_issue_")):
                    n_of = (lambda x: int(x["scored"])) if rows == "scored" else (lambda x: int(x["at_issue"]))
                    rec = dict(organism=org, half=half, route=r, rows=rows, references=len(part),
                               series_carrying=sum(int(x["series_carrying"]) for x in part), seen_left_out=left,
                               n=sum(n_of(x) for x in part))
                    for o in OUTCOMES:
                        k_of = (lambda x, o=o, pre=pre: int(x[f"{pre}{o}"]))
                        k = sum(k_of(x) for x in part)
                        units = [(k_of(x), n_of(x), int(x["series_carrying"])) for x in part]
                        rows_share = (lambda s: sum(u[0] for u in s) / sum(u[1] for u in s)
                                      if sum(u[1] for u in s) else None)
                        weighted = (lambda s: sum(u[2] * u[0] / u[1] for u in s if u[1]) /
                                    sum(u[2] for u in s if u[1]) if any(u[1] for u in s) else None)
                        lo, hi = SC.boot_ci(units, rows_share, nboot, seed) if len(units) > 1 else ("", "")
                        wlo, whi = SC.boot_ci(units, weighted, nboot, seed) if len(units) > 1 else ("", "")
                        rs, ws = rows_share(units), weighted(units)
                        rec.update({o: k, f"{o}_share": round(rs, 6) if rs is not None else "",
                                    f"{o}_lo": lo, f"{o}_hi": hi,
                                    f"{o}_weighted": round(ws, 6) if ws is not None else "",
                                    f"{o}_weighted_lo": wlo, f"{o}_weighted_hi": whi})
                    out.append(rec)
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
        if name in ("answers", "score"):
            p.add_argument("--label", required=True, help="IDTrack's version: it names the outputs")
    a = ap.parse_args(argv)
    if a.step == "frame":
        print(json.dumps(frame(a.store), indent=1, sort_keys=True))
    elif a.step == "routes":
        print(len(routes(a.organism, a.store)), "lists read")
    elif a.step == "answers":
        print(answers(a.organism, a.graph, a.label, a.store, a.shard))
    else:
        print(score(a.label, a.store))


if __name__ == "__main__":
    main()
