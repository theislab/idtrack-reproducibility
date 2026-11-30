"""The census's UniProt accessions looked up in UniProt's list of deleted TrEMBL entries, once for both organisms (an
input of `truth`).

    python -m idtrack_reproducibility.experiments.connected.deleted

Reads ``derived/census/<organism>.tsv.gz`` of every organism (the identifiers of the families ``uniprot_reviewed``
and ``uniprot_unreviewed``) and the truth store's ``_shared/uniprot/delac_tr.txt.gz`` (one accession a line, with
UniProt's header). Writes ``derived/truth/uniprot_all_ids.txt`` (those identifiers, each once, in sorted order) and
``derived/truth/delac_tr_hits.txt`` (every line of the deleted list that is one of them, in the list's order): the
list is 1.3 GB unpacked, so it is read once here rather than by each organism's `truth`.
"""
import csv
import gzip
import os
import sys

from idtrack_reproducibility.experiments.connected import common as C

FAMILIES = ("uniprot_reviewed", "uniprot_unreviewed")


def main(argv=None):
    ids = set()
    for org in C.ORGANISMS:
        with gzip.open(os.path.join(C.derived_dir("census"), f"{org}.tsv.gz"), "rt", newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["family"] in FAMILIES:
                    ids.add(r["identifier"])
    out = C.derived_dir("truth")
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "uniprot_all_ids.txt.tmp"), "w") as fh:
        fh.writelines(f"{x}\n" for x in sorted(ids))
    hits = []
    with gzip.open(C.truth_file("_shared", "uniprot", "delac_tr.txt.gz"), "rt") as fh:
        for line in fh:
            x = line.rstrip("\n")
            if x in ids:
                hits.append(x)
    with open(os.path.join(out, "delac_tr_hits.txt.tmp"), "w") as fh:
        fh.writelines(f"{x}\n" for x in hits)
    for name in ("uniprot_all_ids.txt", "delac_tr_hits.txt"):
        os.replace(os.path.join(out, name + ".tmp"), os.path.join(out, name))
    print(len(ids), "accessions;", len(hits), "in the deleted list", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
