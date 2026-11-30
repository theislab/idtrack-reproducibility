"""IDTrack's answers for every row of every deposit (and every list of the dating), named by the package's version.

    python -m idtrack_reproducibility.experiments.uc_lists.answers --data <data root> --organism homo_sapiens \
        --graph <graph file> [--only <content> ...]

Run in IDTrack's own environment with the package on the path and a released graph (about 2.5 GB in memory). Three
routes, each a call of `API.convert_many` to release 115 and `final_database="base_ensembl_gene"`:

- `idtrack_undated`: no `from_release` (IDTrack reads a name at 115 where it is one there, else at its latest
  release);
- `idtrack_selfdated`: `from_release` the first release of the band of `API.source_inference(tokens, mode="release")`
  on the deposit's distinct tokens (IDTrack dating the list by itself);
- `idtrack_given`: `from_release` r*, the reference's release (what a reader who knew the release would give).

Only deposits of the open half are asked (the sealed half is kept unseen: no answer of IDTrack is made for it).
Each with inferred links allowed (the default) and, apart, with recorded links only (`allow_bridges=False`, route
names ending `_recorded`). Writes `derived/answers/idtrack_<version>/<content>.tsv.gz` (row, token, route,
release_read, answer, status, detail: IDTrack's status, reason and the rule that decided) and
`derived/answers/idtrack_<version>/dating/<content>.tsv` (per deposit: the band, margin, counts at the top five
releases).
A deposit whose file exists is not asked again (a rerun continues).
"""
import argparse
import os

from idtrack_reproducibility.experiments.uc_lists import design as D


def version_label():
    from importlib.metadata import PackageNotFoundError, version
    try:
        v = version("idtrack")
    except PackageNotFoundError:
        import idtrack
        v = getattr(idtrack, "__version__", "path")
    return os.environ.get("IDTRACK_VERSION_LABEL", v)


def run(data, organism, graph, only=None):
    from idtrack import API
    api = API.load(graph)
    ver = version_label()
    out = D.derived(data, "answers", f"idtrack_{ver}")
    deposits = [d for d in D.read_tsv(D.derived(data, "reference", "deposits.tsv"))
                if d["organism"] == organism and d["fold"] == "open" and (not only or d["content"] in only)]
    dating = {}
    os.makedirs(os.path.join(out, "dating"), exist_ok=True)
    for d in deposits:
        dpath = os.path.join(out, "dating", f"{d['content']}.tsv")
        if os.path.exists(dpath):
            dating[d["content"]] = D.read_tsv(dpath)[0]
        content = d["content"]
        path = os.path.join(out, f"{content}.tsv.gz")
        trows = D.read_tsv(D.derived(data, "reference", "rows", f"{content}.tsv.gz"))
        tokens = [r["token"] for r in trows]
        distinct = list(dict.fromkeys(tokens))
        if content not in dating:
            si = api.source_inference(distinct, mode="release")
            dating[content] = dict(content=content, organism=organism, band=" ".join(map(str, si.band)),
                                   margin=si.margin if si.margin is not None else "", found=si.identifiers,
                                   not_found=si.not_found, top=" ".join(f"{o}:{c}" for o, c in si.counts[:5]))
        if not os.path.exists(dpath):
            D.write_tsv(dpath, [dating[content]])
        if os.path.exists(path):
            continue
        band = dating[content]["band"].split()
        selfd = int(band[0]) if band else None
        rstar = int(d["r_star"]) if d["r_star"] else None
        rows = []
        for route, fr in (("idtrack_undated", None), ("idtrack_selfdated", selfd), ("idtrack_given", rstar)):
            if route != "idtrack_undated" and fr is None:
                continue
            for bridges, suffix in ((True, ""), (False, "_recorded")):
                res = api.convert_many(distinct, from_release=fr, to_release=115, final_database="base_ensembl_gene",
                                       allow_bridges=bridges)
                by = {}
                for q, r in zip(distinct, res):
                    tg = sorted({t.split(".")[0] for t in r.targets()}) if r.status != "error" else []
                    by[q] = (" ".join(tg), "one" if len(tg) == 1 else ("several" if tg else "none"),
                             f"{r.status}:{r.reason or ''}:{getattr(r, 'decided_by', '') or ''}")
                for tr in trows:
                    a, s, det = by[tr["token"]]
                    rows.append(dict(row=tr["row"], token=tr["token"], route=route + suffix, release_read=fr or "",
                                     answer=a, status=s, detail=det))
        D.write_tsv(path, rows, ["row", "token", "route", "release_read", "answer", "status", "detail"])
        print(organism, content[:12], d["series"], len(trows), "self", selfd, "r*", rstar, flush=True)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--data", required=True)
    ap.add_argument("--organism", required=True, choices=D.ORGANISMS)
    ap.add_argument("--graph", required=True)
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args(argv)
    print(run(a.data, a.organism, a.graph, a.only))


if __name__ == "__main__":
    main()
