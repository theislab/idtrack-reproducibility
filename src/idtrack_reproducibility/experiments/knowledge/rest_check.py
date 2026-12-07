"""The check of the toolkit's rule (`updaters.seurat_rule`, `seurat_today`) against the service it asks.

Usage:
    python -m idtrack_reproducibility.experiments.knowledge.rest_check [--sample 300]

It asks HGNC's REST service (`/fetch/prev_symbol/<symbol>`, the address the function asks) for every symbol the
`seurat_today` rule changes among the approved symbols and for a seeded sample of the approved symbols it leaves
alone; each response is kept in the store (`raw/hgnc_rest/prev_symbol/`), and the agreement is written to
`updaters/seurat_rest_check.tsv`. A symbol the service answers it holds no record of (HTTP 404 or 410) is recorded
`fetch_failed`; any other failure ends the step with a non-zero exit naming each symbol with its status, and no table
is written (`fetch.failure`).

It is the experiment's one fetch step besides `fetch`, in a module of its own so that the modules other steps import
(`updaters`, `names`, `paths`) hold no fetch code.
"""
import argparse
import collections
import json
import random
import urllib.parse

from idtrack_reproducibility.experiments.knowledge import fetch as F
from idtrack_reproducibility.experiments.knowledge import names as N
from idtrack_reproducibility.experiments.knowledge import paths as P
from idtrack_reproducibility.experiments.knowledge.updaters import seurat_rule

SEED = 20261130


def rest_name(symbol):
    """The store's name of HGNC REST's answer for the genes whose previous symbol is `symbol`."""
    return f"hgnc_rest/prev_symbol/{urllib.parse.quote(symbol, safe='')}.json"


def check(sample):
    F.PAUSE = 0.5  # HGNC documents 10 requests per second; one request every half second
    hg = N.Hgnc()
    changed = sorted(s for s in hg.approved if seurat_rule(s, hg, "seurat_today") != s)
    rest = sorted(s for s in hg.approved if seurat_rule(s, hg, "seurat_today") == s)
    random.Random(SEED).shuffle(rest)
    rows, failed = [], []
    for kind, syms in (("changed", changed), ("unchanged_sample", sorted(rest[:sample]))):
        for s in syms:
            name = rest_name(s)
            url = f"https://rest.genenames.org/fetch/prev_symbol/{urllib.parse.quote(s, safe='')}"
            r = F.get(name, url, f"HGNC REST: entries whose previous symbol is {s}", headers={"Accept": "application/json"})
            if r["status"] != "200":
                # the service's answer that it holds no such record is a verdict; any other failure decides nothing
                if F.failure(r["status"]) != "absent":
                    failed.append(f"{s}: {r['status']}")
                rows.append((kind, s, seurat_rule(s, hg, "seurat_today"), "", "fetch_failed"))
                continue
            d = json.load(open(P.raw(name)))
            docs = d["response"]["docs"]
            service = docs[0]["symbol"] if d["response"]["numFound"] == 1 else s
            mine = seurat_rule(s, hg, "seurat_today")
            rows.append((kind, s, mine, service, "agree" if mine == service else "differ"))
    if failed:
        raise SystemExit(f"knowledge: HGNC's REST service could not be had for {failed}; the attempts are kept under "
                         "raw/failed/: submit the step again")
    with open(P.updaters("seurat_rest_check.tsv"), "w") as fh:
        fh.write("kind\tsymbol\trule_from_file\tservice\tverdict\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    c = collections.Counter((r[0], r[4]) for r in rows)
    print(dict(c))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", type=int, default=300)
    check(ap.parse_args(argv).sample)


if __name__ == "__main__":
    main()
