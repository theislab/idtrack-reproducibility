"""Ensembl REST's `archive/id` followed to the end: every id a stored response names as a `possible_replacement` and
that is not current is asked in turn, until every chain ends (docs/experiments/tools.md, "The followed service").

Usage: python -m idtrack_reproducibility.experiments.tools.follow --organisms <o,...> [--dry]

What a patient user does with the service: ask `archive/id` for the ids, and ask it again for every replacement that
is not current, until each answer is current (`is_current` = 1) or has no replacement. The records already asked are
read from family G's store (`<families>/g/raw/ensembl_rest/<release>/<organism>/`, every `archive/id` endpoint; read
only) and from this experiment's store (`<experiments>/tools/raw/ensembl_rest/<release>/<organism>/`); only ids
neither store has asked are asked, in POST batches of 400 ids (the service's advice for archive lookups), through G's
client (one connection, half the documented rate, a generic client name, every response stored as fetched before it
is read). An id asked whose response holds no record of it is the service's answer "unknown" and is not asked again.
`--dry` counts what would be asked and asks nothing.
"""
import argparse
import datetime
import json
import os

from idtrack_reproducibility import rawfile
from idtrack_reproducibility.experiments.tools import common as E
from idtrack_reproducibility.families import common as C
from idtrack_reproducibility.families.g import client as K
from idtrack_reproducibility.families.g import tools as T

ENDPOINT = "archive/id@follow"
BATCH = 400


def g_store(organism, release=str(E.REST_RELEASE)):
    return K.RawStore.of("ensembl_rest", release, organism)


def own_store(organism, release=str(E.REST_RELEASE)):
    return K.RawStore(E.raw_dir("ensembl_rest", release, organism), "ensembl_rest", release, organism)


def archive_rows(store):
    """The usable `archive/id` responses of a store (every form, the pilot's too), oldest first."""
    rows = [r for r in store.rows.values() if r["endpoint"].split("@", 1)[0] == "archive/id" and K.usable(r)]
    return sorted(rows, key=lambda r: (r.get("asked_at") or "", r["request_id"]))


def read_records(stores):
    """({base id: record}, {base id asked}, {base id: (asked_at, store tool folder)}) from the stores' archive/id
    responses; a later response of an id replaces an earlier one (the records of one id agree in every pass read:
    `disagree` counts the ids where they do not)."""
    recs, asked, when, disagree = {}, set(), {}, set()
    for st in stores:
        for r in archive_rows(st):
            body = r.get("body")
            if isinstance(body, str):
                body = json.loads(body)
            for x in (body or {}).get("id") or []:
                asked.add(C.base_id(x))
            if not r.get("file"):
                continue
            doc = json.loads(st.body(r))
            for x in doc if isinstance(doc, list) else []:
                if not isinstance(x, dict) or not x.get("id"):
                    continue
                b = C.base_id(x["id"])
                old = recs.get(b)
                if old is not None and _core(old) != _core(x):
                    disagree.add(b)
                recs[b] = x
                when[b] = r.get("asked_at")
    return recs, asked, when, disagree


def _core(rec):
    return (str(rec.get("is_current")), sorted(p["stable_id"] for p in rec.get("possible_replacement") or []))


def is_current(rec):
    return str(rec.get("is_current")) == "1"


def replacements(rec):
    return [p["stable_id"] for p in rec.get("possible_replacement") or [] if p.get("stable_id")]


def open_ids(recs, asked):
    """Replacement ids named by a record that is not current and that no store has asked."""
    out = set()
    for rec in recs.values():
        if is_current(rec):
            continue
        for p in replacements(rec):
            b = C.base_id(p)
            if b not in asked and b not in recs:
                out.add(b)
    return out


def chase(start, recs):
    """The followed answer of one id: (current ids reached, ids with no replacement reached, ids with no record,
    levels asked). Level 1 is the id's own record; each further level is one more request of a patient user."""
    seen, frontier, cur, dead, missing, levels = set(), {C.base_id(start)}, set(), set(), set(), 0
    while frontier:
        levels += 1
        nxt = set()
        for x in sorted(frontier):
            seen.add(x)
            rec = recs.get(x)
            if rec is None:
                missing.add(x)
            elif is_current(rec):
                cur.add(x)
            else:
                reps = [C.base_id(p) for p in replacements(rec)]
                if not reps:
                    dead.add(x)
                nxt.update(p for p in reps if p not in seen)
        frontier = nxt
    return cur, dead, missing, levels


def version_pass(client, organism):
    """The service's version calls for this pass (salted, so each pass asks them), stored under `_versions`; the
    release it serves."""
    st = K.RawStore(E.raw_dir("ensembl_rest", "_versions", organism), "ensembl_rest", "_versions", organism)
    salt = f"follow:{K.now()}"
    rows = [client.fetch(st, **v, salt=salt, version="_versions") for v in T.TOOLS["ensembl_rest"].version_calls(organism)]
    data = [r for r in rows if r["endpoint"] == "info/data"][0]
    return str(json.loads(st.body(data))["releases"][0]), rows


def run(organism, dry=False, log=print):
    stores = [g_store(organism), own_store(organism)]
    recs, asked, _, disagree = read_records(stores)
    todo = open_ids(recs, asked)
    log(organism, f"records {len(recs)}, asked {len(asked)}, disagreeing {len(disagree)}, open {len(todo)}")
    if dry or not todo:
        return dict(organism=organism, records=len(recs), open=len(todo), requests=0)
    client = K.Client(log=lambda *a: log(*a))
    release, _ = version_pass(client, organism)
    if release != str(E.REST_RELEASE):
        raise SystemExit(f"the service now serves release {release}: its records would not join G's store of "
                         f"{E.REST_RELEASE}")
    mine = stores[1]
    started, n_req, n_ids, rounds = K.now(), 0, 0, 0
    while todo:
        rounds += 1
        batch_ids = sorted(todo)
        for i in range(0, len(batch_ids), BATCH):
            b = batch_ids[i:i + BATCH]
            client.fetch(mine, "POST", f"{T.REST}/archive/id", json_body={"id": b}, headers=T.JSON,
                         qids=[f"follow|{x}" for x in b], endpoint=ENDPOINT, version=release)
            n_req += 1
            n_ids += len(b)
        recs, asked, _, disagree = read_records(stores)
        todo = open_ids(recs, asked)
        log(organism, f"round {rounds}: asked {len(batch_ids)} ids; open now {len(todo)}")
    rawfile.append_row(os.path.join(mine.folder, "passes.jsonl"),  # a row cut short stays a line of its own
                       json.dumps(dict(pass_="follow", started=started, finished=K.now(), release=int(release),
                                       ids=n_ids, requests=n_req, rounds=rounds,
                                       interval=K.HOSTS["ensembl_rest"].interval), sort_keys=True))
    mine.compile()
    return dict(organism=organism, records=len(recs), open=0, requests=n_req, ids=n_ids, rounds=rounds)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m idtrack_reproducibility.experiments.tools.follow",
                                 description=__doc__.split("\n\n")[0])
    ap.add_argument("--organisms", default=",".join(E.ORGANISMS))
    ap.add_argument("--dry", action="store_true")
    a = ap.parse_args(argv)
    for o in a.organisms.split(","):
        print(json.dumps(run(o, a.dry, log=lambda *x: print(datetime.datetime.now().isoformat(timespec="seconds"), *x,
                                                             flush=True))), flush=True)


if __name__ == "__main__":
    main()
