"""The database's own mapping service, asked for a seeded sample of units: UniProt's ID mapping.

For UniProt accessions the service's answer is, by its documentation, the record (a secondary accession is mapped
through its primary; a deleted entry is not mapped), so this experiment reads the service's answer from UniProt's own
files for every unit (``truth``), and asks the live service for a sample to check that reading: per organism and
record status, the first ``SAMPLE`` units by a salted hash, in one job of UniProt's ID mapping
(``idmapping/run``, from ``UniProtKB_AC-ID`` to ``Ensembl``), its status polled, its results streamed as TSV and
the list of ids it could not map kept as answered. Everything is kept in the store. The table of the sample
(``derived/services/uniprot_idmapping_<organism>.tsv.gz``) holds no answer of IDTrack and is published over both
halves of the fold: its units are drawn from the census of IDTrack's graph, the instrument (``steps.INSTRUMENT``).

    python -m idtrack_reproducibility.experiments.connected.services <organism>
"""
import hashlib
import json
import os
import sys
import time

import pandas as pd

from idtrack_reproducibility.experiments.connected import common as C
from idtrack_reproducibility.experiments.connected import store

UNIPROT = "https://rest.uniprot.org/"
SAMPLE = 300
SALT = "connected-service-sample:"


def sample(organism):
    rec = C.read_tsv(os.path.join(C.derived_dir("truth"), f"record_{organism}.tsv.gz"))
    census = C.read_tsv(os.path.join(C.derived_dir("census"), f"{organism}.tsv.gz"))
    units = census[(census.at_last_any == "False") & (census.at_last_other_assembly == "False")]
    u = units[["family", "identifier"]].merge(rec, on=["family", "identifier"])
    u = u[u.family.isin(C.UNIPROT_FAMILIES) & ~u.identifier.str.contains("_")]
    out = []
    for _key, part in u.groupby(["family", "record_status"]):
        out += sorted(part.identifier, key=lambda x: hashlib.sha256((SALT + x).encode()).hexdigest())[:SAMPLE]
    return sorted(set(out))


def ask(organism):
    ids = sample(organism)
    key = hashlib.sha256(",".join(ids).encode()).hexdigest()[:16]
    base = f"uniprot/idmapping/{organism}_{key}"
    run = store.fetch(UNIPROT + "idmapping/run", base + "_run.json", method="POST",
                      data={"from": "UniProtKB_AC-ID", "to": "Ensembl", "ids": ",".join(ids)})
    job = json.load(open(run))["jobId"]
    for attempt in range(60):
        path = f"{base}_status_{attempt:02d}.json"
        st = store.fetch(UNIPROT + f"idmapping/status/{job}", path, params=None)
        body = json.load(open(st)) if st else {}
        if body.get("jobStatus") in (None,) and ("results" in body or "failedIds" in body):
            break
        if body.get("jobStatus") == "FINISHED":
            break
        time.sleep(5)
    res = store.fetch(UNIPROT + f"idmapping/stream/{job}", base + "_results.tsv", params={"format": "tsv"})
    return ids, res


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    organism = argv[0]
    ids, res = ask(organism)
    df = pd.read_csv(res, sep="\t", dtype=str) if res and os.path.getsize(res) else pd.DataFrame(columns=["From", "To"])
    got = df.groupby("From").To.apply(lambda s: C.join_set(C.base_id(x) for x in s)).to_dict()
    rec = C.read_tsv(os.path.join(C.derived_dir("truth"), f"record_{organism}.tsv.gz"))
    rec = rec[rec.identifier.isin(ids)].drop_duplicates("identifier")
    rec["service_genes"] = [got.get(a, "") for a in rec.identifier]
    rec["service_equals_record"] = [C.split_set(s) == C.split_set(r) for s, r in zip(rec.service_genes,
                                                                                   rec.record_genes)]
    C.write_tsv(rec, os.path.join(C.derived_dir("services"), f"uniprot_idmapping_{organism}.tsv.gz"))
    print(rec.groupby(["family", "record_status", "service_equals_record"]).size().to_string())


if __name__ == "__main__":
    main()
