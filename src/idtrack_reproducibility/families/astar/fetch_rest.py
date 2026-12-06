"""A*'s second, independent reading of the history: Ensembl REST `archive/id` (release of the service at fetch time)
for every selected id of one organism and every id on its `possible_replacement` chains (docs/methods.md, A*).

Usage: fetch_rest.py <organism> [--ids <file of extra ids>]

One connection to rest.ensembl.org, POST of up to 1000 ids (the endpoint's documented maximum), at most 2 requests per
second, `Retry-After` honoured. Records are kept in the one truth store,
`<truth>/<organism>/rest/archive_astar.json` (id -> record; ids REST has no record of -> {"_error": ...}), written
once with every record (`rawfile`: a stored file is never replaced) and listed in `SOURCES.tsv` with URL, size, md5 and
time. The service's release is read from `info/data` and stored in the record file's `_meta`. Where the file is
there, nothing is asked when it holds every id; when it lacks some, the command stops before asking anything. A
request that fails after its attempts is kept with its error under `rest/archive_astar.json.failed` (the next free
name, `rawfile.keep`), and the command stops without writing the records.
"""
import argparse
import datetime
import gzip
import hashlib
import json
import os
import time
import urllib.error
import urllib.request

from idtrack_reproducibility import rawfile as RF
from idtrack_reproducibility.harness import harness_lib as H

from idtrack_reproducibility.families import common as C


def _data():
    return os.path.join(C.BENCH, "astar")
REST = "https://rest.ensembl.org"
BATCH = 1000


def call(path, payload=None, tries=8):
    err = None
    for i in range(tries):
        try:
            req = urllib.request.Request(REST + path, data=json.dumps(payload).encode() if payload is not None else None,
                                         headers={"Content-Type": "application/json", "Accept": "application/json",
                                                  "User-Agent": "python-urllib"})
            with urllib.request.urlopen(req, timeout=600) as r:
                return json.loads(r.read().decode())
        except urllib.error.HTTPError as e:
            err = f"{e.code} {e.read()[:200]!r}"
            time.sleep(float(e.headers.get("Retry-After") or 5 * (i + 1)) + 1)
        except Exception as e:  # noqa: BLE001
            err = repr(e)
            time.sleep(5 * (i + 1))
    raise RuntimeError(err)


def fetch(org, ids, ask=call):
    """The records of `ids` and of their `possible_replacement` chains, written once as `rest/archive_astar.json`;
    returns its path."""
    path = os.path.join(H.truth_dir(org), "rest", "archive_astar.json")
    if os.path.exists(path):
        with open(path) as fh:
            held = json.load(fh)
        lacking = sorted(x for x in ids if x not in held)
        if lacking:
            raise RF.Taken(f"{path} holds {len(held) - ('_meta' in held)} records and lacks {len(lacking)} of the "
                           f"{len(ids)} ids (e.g. {lacking[0]}): a stored file is never replaced; nothing asked")
        print(org, len(held) - ("_meta" in held), "records held; nothing asked")
        return path
    os.makedirs(os.path.dirname(path), exist_ok=True)

    def asked(where, payload=None):
        try:
            return ask(where, payload)
        except RuntimeError as e:
            what = f"{REST}{where}" + (f" (POST, {len(payload['id'])} ids from {payload['id'][0]})" if payload else "")
            kept = RF.write_kept(path + ".failed", f"{what}: {e}\n".encode())
            raise SystemExit(f"{org}: REST did not answer ({e}); kept as {kept}; nothing written") from None

    info = asked("/info/data")
    meta = dict(releases=[info["releases"]] if info.get("releases") else [], calls=0)
    arch = {}
    todo = sorted(ids)
    rounds = 0
    while todo:
        rounds += 1
        for i in range(0, len(todo), BATCH):
            batch = todo[i:i + BATCH]
            ans = asked("/archive/id", {"id": batch})
            meta["calls"] += 1
            got = {r["id"]: r for r in ans if isinstance(r, dict) and "id" in r}
            for x in batch:
                arch[x] = got.get(x, {"_error": "no record"})
            time.sleep(0.5)
            print(org, "round", rounds, i + len(batch), "of", len(todo), flush=True)
        nxt = set()
        for r in arch.values():
            for p in (r.get("possible_replacement") or []):
                if p["stable_id"] not in arch:
                    nxt.add(p["stable_id"])
        todo = sorted(nxt)
    meta["fetched"] = datetime.datetime.now().isoformat(timespec="seconds")
    arch["_meta"] = meta
    data = json.dumps(arch, sort_keys=True).encode()
    RF.write_new(path, data)
    H.add_source(org, "rest/archive_astar.json",
                 f"{REST}/archive/id (POST, {BATCH} ids per call; A*'s {len(ids)} selected ids and their "
                 f"possible_replacement chains; service release {meta['releases']})",
                 len(data), hashlib.md5(data).hexdigest(), meta["fetched"])
    print(org, len(arch) - 1, "records", meta)
    return path


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("organism")
    ap.add_argument("--ids", default=None, help="a file of extra ids (one per line) to fetch as well")
    a = ap.parse_args()
    org = a.organism
    ids = set()
    with gzip.open(os.path.join(_data(), "selection", f"{org}.tsv.gz"), "rt") as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[6] != "0":  # present in a GTF of the window
                ids.add(f[0])
    if a.ids:
        ids |= {x.strip() for x in open(a.ids) if x.strip()}
    fetch(org, ids)


if __name__ == "__main__":
    main()
