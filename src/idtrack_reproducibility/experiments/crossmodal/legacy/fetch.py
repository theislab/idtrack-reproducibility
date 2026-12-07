"""The legacy matrices of the chosen cohorts, and the harmonized matrices the `uc_lncrna` store does not hold, once.

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.legacy.fetch [--import-trial <folder>]

The cohorts and the rule that chose them: `COHORTS` (docs/experiments/crossmodal.md, `legacy`). For each cohort the
Firehose run's listing of the cohort, the legacy RSEM genes (normalized) archive of the HiSeq RNASeqV2 platform and
its md5 file go to `raw/legacy/firehose/`; an archive whose md5 differs from its md5 file stops the step, the file
kept as stored. A cohort's harmonized matrix that the `uc_lncrna` store lacks is fetched from the same hub into
`raw/legacy/xena/`. `--import-trial` takes the files the first trial fetched (their `SOURCES.tsv`: address, time,
sha256) into the store instead of fetching them again.
"""
import argparse
import csv
import hashlib
import os

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal import store as S

TASK = "legacy"
RUN = "stddata__2016_01_28"
DATE = "20160128"
FIREHOSE = "https://gdac.broadinstitute.org/runs/{run}/data/{c}/{d}/"
ARCHIVE = ("gdac.broadinstitute.org_{c}.Merge_rnaseqv2__illuminahiseq_rnaseqv2__unc_edu__Level_3__RSEM_genes_"
           "normalized__data.Level_3.{d}00.0.0.tar.gz")
XENA = "https://gdc.xenahubs.net/download/"
# The cohort tried first; testis (the tissue that transcribes the most non-coding genes and pseudogenes); and the
# cohort with the most tumours in each of three other organ systems among the harmonized matrices `uc_lncrna` stores
# (tumour samples in their headers: kidney 538, lung 530, digestive tract 473).
COHORTS = ("ACC", "TGCT", "KIRC", "LUAD", "COAD")


def archive_path(cohort):
    return f"firehose/{ARCHIVE.format(c=cohort, d=DATE)}"


def harmonized(cohort):
    """The harmonized matrix of a cohort: in `uc_lncrna`'s store where it lies, else in this task's store."""
    own = C.raw(TASK, "xena", f"TCGA-{cohort}.star_fpkm.tsv.gz")
    if S.stored(TASK, f"xena/TCGA-{cohort}.star_fpkm.tsv.gz"):
        return own
    return C.other_store("uc_lncrna", "raw", "xena", f"TCGA-{cohort}.star_fpkm.tsv.gz")


def probemap():
    return C.other_store("uc_lncrna", "raw", "xena", "gencode.v36.annotation.gtf.gene.probemap")


def import_trial(folder):
    names = {f"firehose_{c}_RSEM_genes_normalized.tar.gz": archive_path(c) for c in COHORTS}
    names.update({f"firehose_{c}_RSEM_genes_normalized.tar.gz.md5": archive_path(c) + ".md5" for c in COHORTS})
    names.update({f"firehose_{c}_{DATE}_listing.html": f"firehose/{c}_listing.html" for c in COHORTS})
    with open(os.path.join(folder, "SOURCES.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("name") in names and r.get("http_code") == "200":
                print(S.import_local(TASK, names[r["name"]], os.path.join(folder, r["name"]), r["address"],
                                     r["time"], r["sha256"]))


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--import-trial")
    a = ap.parse_args(argv)
    if a.import_trial:
        import_trial(a.import_trial)
    for c in COHORTS:
        base = FIREHOSE.format(run=RUN, c=c, d=DATE)
        if not S.fetch(TASK, base, f"firehose/{c}_listing.html"):  # a record of the run, read by no step
            print(c, "listing:", S.refusal(TASK, f"firehose/{c}_listing.html", base), flush=True)
        url = base + ARCHIVE.format(c=c, d=DATE)
        arch = S.needed(TASK, S.fetch(TASK, url, archive_path(c)), archive_path(c), url)
        sums = archive_path(c) + ".md5"
        m = S.needed(TASK, S.fetch(TASK, url + ".md5", sums), sums, url + ".md5")
        want, got = open(m).read().split()[0], md5(arch)
        if got != want:  # no later step checks it: an archive that is not the one published stops the step here
            raise SystemExit(f"{TASK}: {archive_path(c)}: md5 {got} differs from {want} of {url}.md5; the file stays "
                             "as stored")
        print(c, "md5 ok", flush=True)
        if not os.path.exists(C.other_store("uc_lncrna", "raw", "xena", f"TCGA-{c}.star_fpkm.tsv.gz")):
            path, url = f"xena/TCGA-{c}.star_fpkm.tsv.gz", f"{XENA}TCGA-{c}.star_fpkm.tsv.gz"
            print(c, "harmonized", S.needed(TASK, S.fetch(TASK, url, path), path, url))


if __name__ == "__main__":
    main()
