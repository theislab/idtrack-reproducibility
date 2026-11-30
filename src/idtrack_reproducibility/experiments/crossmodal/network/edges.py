"""The links of the task `network` kept by each route (a table of the task's own, for one version of IDTrack).

    python -m idtrack_reproducibility.experiments.crossmodal.network.edges <label> [--score 700]

A link of the table's links file with a combined score at or above the threshold, each undirected link once, is kept
by a route when the route answers both its proteins (`scores/<label>/network/lines.tsv.gz`); a kept link is `right`
when both answers are right by the truth, `another` when both proteins' truths decide and either answer is on
another gene, `undecided` otherwise; a link not kept is `lost`. Every route is counted on every link and, apart, on
the links whose two proteins lie on the fold's open half (`half`: `all`, `open`); IDTrack's readings on the open
links only. Writes `scores/<label>/network/edges.tsv`.
"""
import argparse

import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.network import fetch as F

TASK = "network"
IDT = ("idtrack", "idtrack_dated", "idtrack_recorded", "idtrack_extra")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("label")
    ap.add_argument("--score", type=int, default=700)
    a = ap.parse_args(argv)
    lines = C.read_tsv(C.scores(a.label, TASK, "lines.tsv.gz"))
    tabs = C.read_tsv(C.tables(TASK, "tables.tsv"))
    out = []
    for v, org in zip(tabs["version"], tabs["organism"]):
        table = f"v{v}:{org}"
        ln = lines[lines["table"] == table]
        openp = set(ln.loc[ln["fold"] == "open", "row"])
        cls = {r: dict(zip(d["row"], d["class"])) for r, d in ln.groupby("route")}
        roles = dict(zip(ln["route"], ln["role"]))
        counts = {(r, h): dict(links=0, kept=0, right=0, another=0, undecided=0, lost=0)
                  for r in cls for h in ("all", "open")}
        with C.open_text(C.raw(TASK, F.path(v, org, "links"))) as fh:
            next(fh)
            for line in fh:
                p1, p2, s = line.split()
                if p1 >= p2 or int(s) < a.score:
                    continue
                p1, p2 = p1.split(".", 1)[1], p2.split(".", 1)[1]
                both_open = p1 in openp and p2 in openp
                for r, c in cls.items():
                    for h in ("all", "open"):
                        if (h == "open" and not both_open) or (h == "all" and roles[r] in IDT):
                            continue
                        x = counts[(r, h)]
                        x["links"] += 1
                        c1, c2 = c.get(p1, "none"), c.get(p2, "none")
                        if c1 in ("none", "rightly_none") or c2 in ("none", "rightly_none"):
                            x["lost"] += 1
                            continue
                        x["kept"] += 1
                        if c1 == "right" and c2 == "right":
                            x["right"] += 1
                        elif "undecided" in (c1, c2):
                            x["undecided"] += 1
                        else:
                            x["another"] += 1
        for (r, h), x in counts.items():
            if x["links"]:
                out.append(dict(table=table, version=v, organism=org, route=r, role=roles[r], half=h, **x))
        print(table, flush=True)
    C.write_tsv(pd.DataFrame(out), C.scores(a.label, TASK, "edges.tsv"))


if __name__ == "__main__":
    main()
