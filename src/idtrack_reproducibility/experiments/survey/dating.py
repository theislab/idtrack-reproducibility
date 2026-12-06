"""The dating: IDTrack's dating of each list by its ids and, apart, by its symbols (docs/experiments/survey.md,
"The dating").

Usage (in the environment of the IDTrack tree, its checkout on the path):

    python -m idtrack_reproducibility.experiments.survey.dating --readings <readings.jsonl> --out <datings.jsonl>
        --graph homo_sapiens=<graph.npz> --graph mus_musculus=<graph.npz> ... [--force]

Each reading (one row of `readings.jsonl`, written by `survey.pilot read`) names the list's main organism, its
unversioned Ensembl gene ids and its symbols. For a list whose organism has a graph, the list is dated once on the
ids and once on the symbols (`words.date`: `date_list`, its counts per release those of the kind dated; or
`source_inference(..., mode="release")` on a tree that has it); a list with neither is recorded without a dating.
Lists of the same content (the same ids and symbols, as the samples of one series often are) are dated once and the
dating is given to each (`content`, the sha256 of the identifiers). The output has one row per list (`SCHEMA`).
Nothing is written beside the graphs.

A run continues the rows of its output that the IDTrack running made (lists already there are skipped; a line cut by
a run that was stopped while writing it is skipped and its list dated again, `census.read_rows`). An output that holds
a row of another IDTrack (its version or its commit, `idtrack`, `idtrack_commit`) is not continued: the run stops
unless told `--force`. With `--force` every list is dated again, into a new file beside the output (`<out>.new`, begun
empty; one left by a forced run that stopped is begun again) that replaces it once every list is dated
(`census.output`, `census.replaced`): no row made by other code is kept. Both steps that run the dating declare the
force, so that the spine adds it to every run of a unit whose outputs the present code did not make.
"""
import argparse
import collections
import hashlib
import json
import os
import sys
import time

from idtrack_reproducibility import words as W
from idtrack_reproducibility.experiments.survey import census as CE

SCHEMA = [
    ("list", "the list: `<accession>/<file name>` in the store"),
    ("series", "the series' accession"),
    ("where", "`series`, or the sample's accession the list belongs to"),
    ("organism", "the list's main organism (from its Ensembl ids; for a list of symbols, the series' single organism)"),
    ("content", "sha256 of the list's content (the census's content file; else of its ids and symbols): lists of one "
                "content are dated once"),
    ("graph", "the graph's file name"),
    ("idtrack", "the IDTrack version that dated it (`unknown` for a checkout on the path that is not installed)"),
    ("idtrack_commit", "the git commit of the IDTrack that dated it"),
    ("{kind}_n", "distinct ids (kind `ids`) or symbols (kind `symbols`) given"),
    ("{kind}_found", "distinct identifiers counted at one release at least"),
    ("{kind}_not_found", "distinct strings counted at no release"),
    ("{kind}_band", "the releases that fit the list best: the releases it cannot tell apart (sorted; on IDTrack 0.2.0 "
                    "every release of the dated range)"),
    ("{kind}_band_lo", "the band's oldest release"),
    ("{kind}_band_hi", "the band's newest release"),
    ("{kind}_band_n", "the band's size in releases"),
    ("{kind}_margin", "the best count in the band minus the count of the best release outside it (None: every release "
                      "in it)"),
    ("{kind}_seconds", "seconds of the inference"),
    ("{kind}_counts", "every release with the identifiers found there ({release: count})"),
    ("{kind}_error", "the error's type and message where the inference raised"),
]
KINDS = ("ids", "symbols")


def content_of(reading):
    h = hashlib.sha256()
    for kind in KINDS:
        for x in reading.get(kind) or []:
            h.update(x.encode() + b"\n")
        h.update(b"--\n")
    return h.hexdigest()


def date_one(api, values):
    out = {}
    if not values:
        return dict(n=0)
    t0 = time.monotonic()
    try:
        d = W.date(api, values)
    except Exception as e:  # noqa: BLE001  (recorded, not fatal)
        return dict(n=len(values), error=f"{type(e).__name__}: {e}"[:300], seconds=round(time.monotonic() - t0, 2))
    if d is None:  # none of the list's strings counts at any release
        return dict(n=len(values), error="none of the strings counts at any release",
                    seconds=round(time.monotonic() - t0, 2))
    band = sorted(d["band"])
    # the band is the datum: no one release stands for it (experiments/bands.py)
    out.update(n=len(values), found=d["found"], not_found=d["not_found"], band=band, band_lo=band[0],
               band_hi=band[-1], band_n=len(band), margin=d["margin"], seconds=round(time.monotonic() - t0, 2),
               counts={str(int(o)): int(c) for o, c in d["counts"]})
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--readings", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--graph", action="append", default=[], help="organism=path (repeat)")
    ap.add_argument("--organisms", default=None, help="comma-separated: date only these organisms' lists")
    ap.add_argument("--shard", default=None, help="i/n: date only the lists whose content falls in shard i of n")
    ap.add_argument("--force", action="store_true",
                    help="date every list again, into a new file that replaces the output when complete")
    a = ap.parse_args(argv)
    graphs = dict(g.split("=", 1) for g in a.graph)
    only = set(a.organisms.split(",")) if a.organisms else None
    shard = tuple(int(x) for x in a.shard.split("/")) if a.shard else None
    from idtrack import API
    from idtrack import _version
    code = dict(idtrack=_version.package_version(), idtrack_commit=_version.package_commit())
    readings = []
    with open(a.readings) as fh:
        for x in fh:
            if x.strip():
                try:
                    readings.append(json.loads(x))
                except json.JSONDecodeError:  # a line still being written by the census's reader
                    pass
    out = CE.output(a.out, a.force)
    done, by_content, other = set(), {}, collections.Counter()
    for r in CE.read_rows(out):
        if (r.get("idtrack"), r.get("idtrack_commit")) != (code["idtrack"], code["idtrack_commit"]):
            other[(r.get("idtrack"), r.get("idtrack_commit"))] += 1
            continue
        done.add(r["list"])
        by_content[(r["organism"], r["content"])] = r
    if other:
        found = ", ".join(f"{v} {c}" for v, c in sorted(other, key=str))
        running = " ".join(str(code[k]) for k in ("idtrack", "idtrack_commit"))
        raise SystemExit(f"{a.out} holds {sum(other.values())} rows of another IDTrack ({found}; running {running}): "
                         "not continued; --force dates every list again")
    apis = {}
    for rd in readings:
        org = rd.get("organism")
        if rd["list"] in done or not org or org not in graphs or (only and org not in only):
            continue
        content = rd["content_file"] if "content_file" in rd else content_of(rd)
        if shard and int(content[:8], 16) % shard[1] != shard[0]:
            continue
        if "content_file" in rd and (org, content) not in by_content:
            # the census's readings name their content (census.put_content): read only when it is dated
            rd = dict(rd, **{k: v for k, v in CE.get_content(content).items() if k in KINDS})
        row = dict(list=rd["list"], series=rd["series"], where=rd["where"], organism=org, content=content,
                   graph=os.path.basename(graphs[org]), **code)
        prev = by_content.get((org, content))
        if prev:
            row.update({k: v for k, v in prev.items() if k.startswith(KINDS)}, dated_as=prev["list"])
        else:
            if org not in apis:
                t0 = time.monotonic()
                before = set(os.listdir(os.path.dirname(os.path.realpath(graphs[org]))))
                apis[org] = API.load(graphs[org])
                after = set(os.listdir(os.path.dirname(os.path.realpath(graphs[org]))))
                print(f"loaded {org} in {time.monotonic() - t0:.1f} s; files written beside the graph: "
                      f"{sorted(after - before) or 'none'}", flush=True)
            for kind in KINDS:
                row.update({f"{kind}_{k}": v for k, v in date_one(apis[org], rd.get(kind) or []).items()})
            by_content[(org, content)] = row
        CE.append(out, row)
        print(rd["list"], row.get("ids_band_lo"), row.get("ids_band_hi"), row.get("symbols_band_lo"),
              row.get("symbols_band_hi"), row.get("ids_seconds"), row.get("symbols_seconds"), flush=True)
    CE.replaced(a.out, a.force)
    return 0


if __name__ == "__main__":
    sys.exit(main())
