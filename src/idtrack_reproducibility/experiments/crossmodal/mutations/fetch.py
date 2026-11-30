"""The portal's study list and the chosen studies' mutation tables, once (docs/experiments/crossmodal.md,
`mutations`).

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.mutations.fetch

The study list (`STUDIES`, the portal's study service with every study's details) is fetched once into
`raw/mutations/cbioportal_studies.json`; `choose()` applies the rule of the document to it (per year of the citation
from `FIRST_YEAR` to `LAST_YEAR`, the study of one cancer type with the most sequenced samples whose table the hub
serves), and each chosen study's `data_mutations.txt` is fetched whole from the data hub (`HUB`) into
`raw/mutations/datahub/<study>/`. Where the hub serves a Git LFS pointer in place of a table (its file store no
longer holds the table), the pointer is kept as served and the next study of the year by the same order is asked.
"""
import json
import re

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal import store as S

TASK = "mutations"
STUDIES = "https://www.cbioportal.org/api/studies?projection=DETAILED&pageSize=10000"
LIST = "cbioportal_studies.json"
# The hub keeps large files in Git LFS (served by its media host) and small ones in the repository itself (served raw);
# a file is asked of the media host first and, where that host has none, of the raw host.
HUB = ("https://media.githubusercontent.com/media/cBioPortal/datahub/master/public/{study}/data_mutations.txt",
       "https://raw.githubusercontent.com/cBioPortal/datahub/master/public/{study}/data_mutations.txt")
LFS_POINTER = b"version https://git-lfs"
FIRST_YEAR, LAST_YEAR = 2008, 2024
MIXED = "mixed"
MAX_TRIES = 10  # studies asked per year before the year is left without a table


def year(citation):
    m = re.search(r"(?:19|20)\d\d", citation or "")
    return int(m.group()) if m else None


def candidates(studies):
    """{year: the studies of one cancer type of that year, by most sequenced samples (ties: the study id)}."""
    out = {}
    for s in studies:
        y = year(s.get("citation"))
        if y is None or not FIRST_YEAR <= y <= LAST_YEAR or s.get("cancerTypeId") == MIXED:
            continue
        out.setdefault(y, []).append(s)
    return {y: sorted(v, key=lambda s: (-int(s.get("sequencedSampleCount") or 0), s["studyId"]))
            for y, v in sorted(out.items())}


def table_path(study):
    return f"datahub/{study}/data_mutations.txt"


def served(local):
    """A stored file that is the table itself (the hub serves a Git LFS pointer where its file store lacks the
    table)."""
    with open(local, "rb") as fh:
        return fh.read(len(LFS_POINTER)) != LFS_POINTER


def record(y, s):
    return dict(year=y, study=s["studyId"], name=s.get("name", ""), citation=s.get("citation", ""),
                pmid=s.get("pmid", ""), sequenced=s.get("sequencedSampleCount"), genome=s.get("referenceGenome", ""),
                cancer_type=s.get("cancerTypeId", ""), import_date=s.get("importDate", ""))


def choose(studies, index=None):
    """Per year, the first study of `candidates` whose table the store holds as served (the rule of the document:
    the study with the most sequenced samples; where the hub no longer serves its table, the next by the same
    order)."""
    index = S.read_index(TASK) if index is None else index
    out = []
    for y, cands in candidates(studies).items():
        for s in cands:
            p = table_path(s["studyId"])
            if p in index and served(C.raw(TASK, p)):
                out.append(record(y, s))
                break
    return out


def studies():
    with open(C.raw(TASK, LIST)) as fh:
        return json.load(fh)


def main(argv=None):
    S.fetch(TASK, STUDIES, LIST)
    for y, cands in candidates(studies()).items():
        for s in cands[:MAX_TRIES]:
            path = table_path(s["studyId"])
            got = None
            for url in HUB:
                got = S.fetch(TASK, url.format(study=s["studyId"]), path, retries=1)
                if got:
                    break
            ok = bool(got) and served(got)
            print(y, s["studyId"], s.get("sequencedSampleCount"), s.get("referenceGenome"), "table" if ok else
                  "not served", flush=True)
            if ok:
                break


if __name__ == "__main__":
    main()
