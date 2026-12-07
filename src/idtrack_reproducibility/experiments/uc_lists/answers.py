"""IDTrack's answers for every row of every deposit and list of both halves, named by IDTrack's version label.

    python -m idtrack_reproducibility.experiments.uc_lists.answers --organism homo_sapiens --graph <graph file> \
        --label <label> [--only <content> ...] [--force]

Run in IDTrack's own environment with the package on the path and a released graph (about 4 GB in memory, human).
Three routes, each a call of `API.convert_many` to the target release and `final_database="base_ensembl_gene"`:

- `idtrack_undated`: no `from_release` (IDTrack reads a name at the target where it is one there, else at its latest
  release);
- `idtrack_selfdated`: `from_release` where IDTrack dates the deposit's distinct tokens itself (`words.date`:
  `API.date_list`'s range, read at every release of it, a tie where they differ; the first release of the band of
  `API.source_inference(tokens, mode="release")` on a tree that has it);
- `idtrack_given`: `from_release` r*, the reference's release (what a reader who knew the release would give).

Every deposit and list of both halves is asked; `score` writes what the answers give per half. Each with inferred
links allowed (the default) and, apart, with recorded links only (inferred links off (`inference=False`;
`allow_bridges=False` before IDTrack 0.2.0), route names ending `_recorded`). Writes, in the organism's own folder
(`design.answers`; each organism's unit of the step declares its own files),
`derived/answers/idtrack_<label>/<organism>/<content>.tsv.gz` (row, token, route, release_read, answer, status,
detail: IDTrack's status, its first note's code and what decided) and
`derived/answers/idtrack_<label>/<organism>/dating/<content>.tsv` (per deposit: the band, margin, identifiers found and not
found, the counts at the top five releases, `top`, of the kinds of identifier the dating rests on, and the release
or range read, `read`).
A deposit whose file exists is not asked again (a rerun continues).
"""
import argparse
import os

from idtrack_reproducibility import words as W
from idtrack_reproducibility.experiments.uc_lists import design as D
from idtrack_reproducibility.target import TARGET


def dating_row(api, content, organism, tokens):
    """The list dated by IDTrack (`words.date`): the band, its margin, the identifiers found and not found, the counts
    at the top five releases, and the release or range the list is read at (`read`; empty where nothing counts)."""
    d = W.date(api, tokens)
    if d is None:
        return dict(content=content, organism=organism, band="", margin="", found=0, not_found=len(tokens), top="",
                    read="")
    return dict(content=content, organism=organism, band=" ".join(map(str, d["band"])),
                margin=d["margin"] if d["margin"] is not None else "", found=d["found"], not_found=d["not_found"],
                top=" ".join(f"{o}:{c}" for o, c in d["counts"][:5]), read=str(d["read"]))


def run(organism, graph, label, only=None, force=False):
    from idtrack import API
    api = API.load(graph)
    out = D.answers(label, organism)
    deposits = [d for d in D.read_tsv(D.derived("reference", "deposits.tsv"))
                if d["organism"] == organism and (not only or d["content"] in only)]
    dating = {}
    os.makedirs(os.path.join(out, "dating"), exist_ok=True)
    for d in deposits:
        dpath = os.path.join(out, "dating", f"{d['content']}.tsv")
        if os.path.exists(dpath) and not force:
            dating[d["content"]] = D.read_tsv(dpath)[0]
        content = d["content"]
        path = os.path.join(out, f"{content}.tsv.gz")
        trows = D.read_tsv(D.derived("reference", "rows", f"{content}.tsv.gz"))
        tokens = [r["token"] for r in trows]
        distinct = list(dict.fromkeys(tokens))
        if content not in dating:
            dating[content] = dating_row(api, content, organism, distinct)
        if force or not os.path.exists(dpath):
            D.write_tsv(dpath, [dating[content]])
        if os.path.exists(path) and not force:
            continue
        selfd = W.reading(dating[content]["read"])
        rstar = int(d["r_star"]) if d["r_star"] else None
        rows = []
        for route, fr in (("idtrack_undated", None), ("idtrack_selfdated", selfd), ("idtrack_given", rstar)):
            if route != "idtrack_undated" and fr is None:
                continue
            for bridges, suffix in ((True, ""), (False, "_recorded")):
                of = W.interface_of(api)
                res = api.convert_many(distinct, from_release=fr, to_release=TARGET,
                                       **W.arguments(dict(final_database="base_ensembl_gene", inference=bridges), of))
                by = {}
                for q, r in zip(distinct, res):
                    tg = sorted({t.split(".")[0] for t in r.targets()}) if r.status != "error" else []
                    by[q] = (" ".join(tg), "one" if len(tg) == 1 else ("several" if tg else "none"),
                             f"{r.status}:{(W.notes(r, of) or ('',))[0]}:{getattr(r, 'decided_by', '') or ''}")
                for tr in trows:
                    a, s, det = by[tr["token"]]
                    rows.append(dict(row=tr["row"], token=tr["token"], route=route + suffix, release_read=fr or "",
                                     answer=a, status=s, detail=det))
        D.write_tsv(path, rows, ["row", "token", "route", "release_read", "answer", "status", "detail"])
        # printed: IDTrack's own dating of an input of the open half only
        print(organism, content[:12], d["series"], len(trows), "self", selfd if d["fold"] == "open" else "(held out)",
              "r*", rstar, flush=True)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--organism", required=True, choices=D.ORGANISMS)
    ap.add_argument("--graph", required=True)
    ap.add_argument("--label", required=True, help="IDTrack's version: it names the outputs")
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--force", action="store_true", help="ask again what is stored")
    a = ap.parse_args(argv)
    print(run(a.organism, a.graph, a.label, a.only, a.force))


if __name__ == "__main__":
    main()
