"""The platforms of the task `arrays` with the samples GEO lists for each, as GEO's platform records stated it on the
day they were fetched (docs/experiments/crossmodal.md, `arrays`). No request: it reads the records `arrays_fetch`
stored.

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.arrays.platforms

Per organism, GEO's platform records in the order of the rule (`fetch.platform_records`: the stored E-utilities
`esummary` answers, most samples first), down to the last platform the rule chooses (`fetch.choose`): each platform's
rank in that order, its accession (`platform`), title and technology, the samples GEO lists (`samples`: its record's
`n_samples`, a count of the archive on the day the record was fetched, not of this experiment), that day (`fetched`:
the date, in UTC, of the store's index row of the `esummary` answer that holds the record), and whether the rule
chose it (`chosen`: 1 or 0) or why it passed it over (`why`: not an array technology, or the reason `fetch.choose`
gives). Writes `tables/arrays/platforms.tsv`; it holds no answer of IDTrack, so both halves.
"""
import glob
import json
import os

import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal import store as S
from idtrack_reproducibility.experiments.crossmodal.arrays import fetch as F

TASK = "arrays"
COLUMNS = ["organism", "rank", "platform", "title", "technology", "samples", "fetched", "chosen", "why"]
NOT_ARRAY = "not an array technology"


def fetched_on(organism):
    """{accession: the UTC date its platform record was fetched}: the store's index row of each stored `esummary`
    answer of the organism (`fetch.platform_records` reads the same files)."""
    index = S.read_index(TASK)
    org = F.ORGANISMS[organism].replace(" ", "_")
    out = {}
    for p in sorted(glob.glob(C.raw(TASK, "geo", f"esummary_gpl_{org}_*.json"))):
        row = index.get(os.path.relpath(p, C.raw(TASK)).replace(os.sep, "/"))
        if row is None:
            raise ValueError(f"{p}: a platform record that the store's index does not hold")
        d = json.load(open(p))["result"]
        for k in d["uids"]:
            out[d[k]["accession"]] = str(row["time"])[:10]
    return out


def platforms(organism):
    """The rows of `platforms.tsv` of one organism (module docstring)."""
    chosen, skipped = F.choose(organism)
    if not chosen:
        raise ValueError(f"{organism}: the rule chooses no platform from the stored records")
    picked = {c["gpl"] for c in chosen}
    why = {s["gpl"]: s["why"] for s in skipped}
    when = fetched_on(organism)
    rows = []
    for rank, (samples, gpl, tech, title) in enumerate(F.platform_records(organism), start=1):
        reason = "" if gpl in picked else why.get(gpl, NOT_ARRAY if tech not in F.ARRAY_TECHNOLOGIES else "")
        rows.append(dict(organism=organism, rank=rank, platform=gpl, title=title, technology=tech, samples=samples,
                         fetched=when[gpl], chosen=int(gpl in picked), why=reason))
        if picked <= {r["platform"] for r in rows}:
            break
    return rows


def main(argv=None):
    rows = [r for organism in F.ORGANISMS for r in platforms(organism)]
    df = pd.DataFrame(rows, columns=COLUMNS)
    C.write_tsv(df, C.tables(TASK, "platforms.tsv"))
    print(len(df), "platforms,", int(df["chosen"].sum()), "chosen")


if __name__ == "__main__":
    main()
