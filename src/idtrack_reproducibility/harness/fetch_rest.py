"""Fetch Ensembl REST `archive/id` records for a seeded sample of retired gene ids (the cross-check of check_truth.py).

Usage: fetch_rest.py --organism <name> [--n 1500]

The sample: `--n` gene ids that exist in some GTF release but not at the target release (sorted, seeded), and then
every id named in a `possible_replacement` that is not current, until the chains are closed. POST requests of up to
200 ids, at most 4 requests per second.

The record of a sample is named by the release it was drawn at, the target (`record_name`):
`<truth>/<organism>/rest/archive_harness_<release>.json`, written once with every record, and a SOURCES line
(`rawfile`: a stored file is never replaced). The record of the sample drawn at 115 was stored before records took
their release in their name: it is read under the name it was stored with, `archive_harness.json` (nothing of a store
is renamed), and the record of another target joins the store beside it. Where the target's record is there, nothing
is asked when it holds every sampled id; when it lacks some, the command stops before asking anything. A request that
fails after its attempts is kept with its error under `<record>.failed` (the next free name, `rawfile.keep`), and the
command stops without writing the records. `check_truth` reads the record of its target.
"""
import argparse
import datetime
import hashlib
import json
import os
import random
import time
import urllib.error
import urllib.request

from idtrack_reproducibility import rawfile as RF
from idtrack_reproducibility.harness import harness_lib as H
from idtrack_reproducibility.harness.make_queries import SEED, Truth

REST = "https://rest.ensembl.org/archive/id"
# The names records were stored with before they took their release in their name: {release drawn at: name}.
STORED_AS = {115: "archive_harness.json"}


def record_name(release):
    """The file name, in `rest/`, of the record of the sample drawn at `release`."""
    return STORED_AS.get(release, f"archive_harness_{release}.json")


def post(ids, tries=6):
    err = None
    for i in range(tries):
        try:
            req = urllib.request.Request(REST, data=json.dumps({"id": ids}).encode(),
                                         headers={"Content-Type": "application/json", "Accept": "application/json",
                                                  "User-Agent": "python-urllib"})
            with urllib.request.urlopen(req, timeout=300) as r:
                return json.loads(r.read().decode())
        except urllib.error.HTTPError as e:
            err = f"{e.code} {e.read()[:200]!r}"
            time.sleep(float(e.headers.get("Retry-After", 5 * (i + 1))) + 1)
        except Exception as e:  # noqa: BLE001
            err = repr(e)
            time.sleep(5 * (i + 1))
    raise RuntimeError(err)


def fetch(org, ids, cur, release, ask=post):
    """The records of `ids` (the sample drawn at `release`) and of their `possible_replacement` chains (ids of `cur`
    excluded), written once as `rest/<record_name(release)>`; returns its path."""
    name = record_name(release)
    path = os.path.join(H.truth_dir(org), "rest", name)
    if os.path.exists(path):
        with open(path) as fh:
            held = json.load(fh)
        lacking = [x for x in ids if x not in held]
        if lacking:
            raise RF.Taken(f"{path} holds {len(held)} records and lacks {len(lacking)} of the {len(ids)} sampled ids "
                           f"(e.g. {lacking[0]}): a stored file is never replaced; nothing asked")
        print(org, len(held), "records held; nothing asked")
        return path
    os.makedirs(os.path.dirname(path), exist_ok=True)
    arch = {}
    todo = list(ids)
    while todo:
        for i in range(0, len(todo), 200):
            batch = todo[i:i + 200]
            try:
                ans = ask(batch)
            except RuntimeError as e:
                kept = RF.write_kept(path + ".failed", f"POST {REST} ({len(batch)} ids from {batch[0]}): {e}\n".encode())
                raise SystemExit(f"{org}: REST did not answer ({e}); kept as {kept}; nothing written") from None
            got = {r["id"]: r for r in ans if isinstance(r, dict) and "id" in r}
            for x in batch:
                arch[x] = got.get(x, {"_error": "no record"})
            time.sleep(0.3)
        nxt = set()
        for r in arch.values():
            for p in r.get("possible_replacement") or []:
                if p["stable_id"] not in arch and p["stable_id"] not in cur:
                    nxt.add(p["stable_id"])
        todo = sorted(nxt)
    data = json.dumps(arch, sort_keys=True).encode()
    RF.write_new(path, data)
    H.add_source(org, f"rest/{name}", f"{REST} (POST; {len(ids)} ids sampled at release {release} and their chains)",
                 len(data), hashlib.md5(data).hexdigest(), datetime.datetime.now().isoformat(timespec="seconds"))
    print(org, len(arch), "records")
    return path


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--organism", required=True)
    ap.add_argument("--n", type=int, default=1500)
    a = ap.parse_args()
    org, T = a.organism, H.ORGANISMS[a.organism][2]
    tr = Truth(org, T)
    cur = set(tr.genes[T])
    pop = sorted(g for g in tr.present if g not in cur)
    ids = sorted(random.Random(f"{SEED}:{org}:rest").sample(pop, min(a.n, len(pop))))
    fetch(org, ids, cur, T)


if __name__ == "__main__":
    main()
