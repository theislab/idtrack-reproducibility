"""The inputs of the task `chromatin`, once, into `raw/chromatin/`.

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.chromatin.fetch [--trial <folder of an earlier trial's fetched files>]

- The chromatin tool's gene annotations (ArchR's `geneAnnoHg38` and `geneAnnoMm10`, R data files of its repository):
  the repository's list of the commits that last changed each file (GitHub's API, stored), then each file at that
  commit. The human file fetched before by a trial of this task from the repository's default branch is taken in with
  its address, time and sha256 (`--trial`), and is the same file as the commit's where the sha256 agrees (checked and
  written to `tables/chromatin/annotation_check.tsv`).
- The RNA references' gene lists and the outcome's data: 10x Genomics' public multiome datasets, the smallest PBMC one
  (counted against GRCh38-2020-A: its filtered matrix and its ATAC fragments) and the mouse one (mm10-2020-A: its
  filtered matrix, whose features list the reference's genes).
"""
import argparse
import csv
import json
import os

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal import store as S

TASK = "chromatin"
REPO = "GreenleafLab/ArchR"
ANNOTATIONS = {"homo_sapiens": "geneAnnoHg38", "mus_musculus": "geneAnnoMm10"}
TENX = "https://cf.10xgenomics.com/samples/cell-arc/2.0.0"
DATASETS = {  # organism: (dataset, files): the files of 10x's public multiome datasets this task reads
    "homo_sapiens": ("pbmc_granulocyte_sorted_3k", ("filtered_feature_bc_matrix.h5", "atac_fragments.tsv.gz")),
    "mus_musculus": ("e18_mouse_brain_fresh_5k", ("filtered_feature_bc_matrix.h5",)),
}


def commits_path(name):
    return f"archr/commits_{name}.json"


def annotation_path(name):
    return f"archr/{name}.rda"


def dataset_path(organism, f):
    ds, _ = DATASETS[organism]
    return f"tenx/{ds}_{f}"


def import_trial(folder):
    """Take the trial's ArchR file in with its own record (SOURCES.tsv: address, time, bytes, sha256, path, status)."""
    with open(os.path.join(folder, "SOURCES.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["path"] == "archr/geneAnnoHg38.rda" and r["http_status"] == "200":
                S.import_local(TASK, "archr/trial_geneAnnoHg38.rda", os.path.join(folder, r["path"]), r["address"],
                               r["time"], r["sha256"])


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--trial", help="a folder of files fetched before by a trial of this task (its SOURCES.tsv)")
    a = ap.parse_args(argv)
    if a.trial:
        import_trial(a.trial)
    checks = []
    for org, name in ANNOTATIONS.items():
        f = S.fetch(TASK, f"https://api.github.com/repos/{REPO}/commits",
                    commits_path(name), params={"path": f"data/{name}.rda", "per_page": "1"})
        sha = json.load(open(f))[0]["sha"]
        got = S.fetch(TASK, f"https://raw.githubusercontent.com/{REPO}/{sha}/data/{name}.rda", annotation_path(name))
        checks.append(dict(organism=org, annotation=name, commit=sha, sha256=S.sha256(got)))
    trial = S.stored(TASK, "archr/trial_geneAnnoHg38.rda")
    for c in checks:
        c["trial_sha256"] = S.sha256(trial) if trial and c["annotation"] == "geneAnnoHg38" else ""
        c["same_as_trial"] = int(c["trial_sha256"] == c["sha256"]) if c["trial_sha256"] else ""
    with open(C.ensure_dir(C.tables(TASK, "annotation_check.tsv")), "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(checks[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(checks)
    for org, (ds, files) in DATASETS.items():
        for f in files:
            S.fetch(TASK, f"{TENX}/{ds}/{ds}_{f}", dataset_path(org, f))
    print("stored:", sorted(S.read_index(TASK)))


if __name__ == "__main__":
    main()
