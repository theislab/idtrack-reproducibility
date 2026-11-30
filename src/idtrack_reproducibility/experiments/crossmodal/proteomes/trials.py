"""Take the files that the trials on protein tables fetched into this experiment's store, once (a helper; no step
runs it): every file of the trials' index whose request was answered (status 200) is copied into `raw/<task>/` under
its own path, with the address and time of that fetch and its sha256 checked (`store.import_local`): the network's
files and Ensembl's older translations into `raw/network/`, the supplementary tables of the protein QTL paper into
`raw/pqtl/`, the deposits' protein tables, their listings and ProteomeXchange records, the archive's month listings
and UniSave's last versions of deleted entries into `raw/proteomes/`. A file is never fetched again once stored.

    python -m idtrack_reproducibility.experiments.crossmodal.proteomes.trials <the trials' folder of fetched files>
"""
import csv
import os
import sys

from idtrack_reproducibility.experiments.crossmodal import store

TASK_OF = (("string/", "network"), ("ensembl/", "network"), ("papers/", "pqtl"))


def task_of(path):
    for prefix, task in TASK_OF:
        if path.startswith(prefix):
            return task
    return None if path.startswith("probe/") else "proteomes"


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 1:
        sys.exit(__doc__)
    folder = argv[0]
    n = 0
    with open(os.path.join(folder, "SOURCES.tsv"), newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if not r["status"].startswith("200") or not r["path"]:
                continue
            task = task_of(r["path"])
            src = os.path.join(folder, r["path"])
            if task is None or not os.path.exists(src):
                continue
            store.import_local(task, r["path"], src, r["address"], r["time"], r["sha256"])
            n += 1
    print(n, "files taken in")


if __name__ == "__main__":
    main()
