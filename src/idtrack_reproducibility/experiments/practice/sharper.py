"""A sharper frame tried on the articles already read (docs/experiments/practice.md, "Two readings").

    python -m idtrack_reproducibility.experiments.practice.sharper

The frame's second version keeps about one article in four as eligible. A sharper frame would add two conditions that
Europe PMC can ask: that the Methods name an integration tool (`TOOLS`, in the Methods sections) and that the article
holds a mined GEO accession (`ACCESSION_TYPE:geo`). This step applies both to the stored full texts of the articles read
(`raw/epmc/fulltext/<PMCID>.xml`), as text conditions on the same sections the reading packets call methods
(`fulltext.kind_of`) and on a GEO series or sample accession anywhere in the text (Europe PMC's mining of accessions is
approximated by `fulltext.ACCESSION`), and measures, against the eligibility after the third reading
(`records/agreement.json`), what share of the eligible articles each frame keeps and what share of the others it
drops, its precision, and whether the kept eligible articles differ from the dropped ones on the headline item (the
matching rule not stated). With the first reading's minutes per article (median for eligible and for other articles)
it gives what a full reading of 100 and of 300 eligible articles would cost per reader. Writes
`records/frame_sharper.json`.
"""
import argparse
import json
import os
import re
import sys

from idtrack_reproducibility.experiments.practice import agreement as A
from idtrack_reproducibility.experiments.practice import codes as C
from idtrack_reproducibility.experiments.practice import fulltext as FT
from idtrack_reproducibility.experiments.practice import store as S
from idtrack_reproducibility.experiments.practice import summary as SM
from idtrack_reproducibility.experiments.survey import frame as SF

# Integration and mapping tools a Methods section would name (case-insensitive, whole words), fixed before measuring.
TOOLS = ("harmony", "IntegrateData", "FindIntegrationAnchors", "integration anchors", "anchors", "reciprocal PCA",
         "RPCA", "canonical correlation analysis", "CCA", "scVI", "scANVI", "scArches", "BBKNN", "LIGER", "rliger",
         "Scanorama", "fastMNN", "mnnCorrect", "MNN", "Symphony", "Azimuth", "CellTypist", "Conos", "Seurat v3 "
         "integration", "label transfer", "TransferData", "MapQuery", "ingest")
TOOL = re.compile(r"\b(?:" + "|".join(re.escape(t) for t in TOOLS) + r")\b", re.I)
GEO = re.compile(r"\b(?:GSE|GSM)\d{3,}\b")
TARGETS = (100, 300)
FULL_METHODS = 2.5  # the first reader's estimate: reading whole Methods sections takes two to three times its pace


def conditions(xml_bytes):
    """(names an integration tool in its Methods, holds a GEO accession, holds any archive accession)."""
    art = FT.parse(xml_bytes)
    methods = " ".join(t for path, part, t in art["sections"] if FT.kind_of(path, part) == "methods")
    every = " ".join([t for _, _, t in art["sections"]] + art["links"])
    return bool(TOOL.search(methods)), bool(GEO.search(every)), bool(FT.ACCESSION.search(every))


def measure(rows, frame):
    """rows: dicts with eligible, not_stated and the conditions; frame: the conditions an article must meet."""
    kept = [r for r in rows if all(r[c] for c in frame)]
    el = [r for r in rows if r["eligible"]]
    other = [r for r in rows if not r["eligible"]]
    kept_el = [r for r in kept if r["eligible"]]
    dropped_el = [r for r in el if r not in kept_el]
    return dict(frame="+".join(frame), kept=len(kept),
                eligible_kept=SM.share(len(kept_el), len(el)),
                others_dropped=SM.share(sum(1 for r in other if r not in kept), len(other)),
                precision=SM.share(len(kept_el), len(kept)),
                not_stated_among_kept=SM.share(sum(r["not_stated"] for r in kept_el), len(kept_el)),
                not_stated_among_dropped=SM.share(sum(r["not_stated"] for r in dropped_el), len(dropped_el)),
                dropped_eligible=[r["pmcid"] for r in dropped_el])


def cost(precision, minutes_eligible, minutes_other):
    out = {}
    for t in TARGETS:
        articles = t / precision if precision else None
        minutes = None if articles is None else t * minutes_eligible + (articles - t) * minutes_other
        out[str(t)] = dict(articles=None if articles is None else round(articles),
                           hours_per_reader_at_pilot_pace=None if minutes is None else round(minutes / 60, 1),
                           hours_per_reader_whole_methods=None if minutes is None else
                           round(minutes * FULL_METHODS / 60, 1))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--first", default=S.READINGS, help="the first reading (its minutes per article)")
    a = ap.parse_args(argv)
    rec = S.records_root()
    with open(os.path.join(rec, "agreement.json")) as fh:
        after = set(json.load(fh)["eligible_after"])
    first = {r["pmcid"]: r for r in SF.read_jsonl(a.first)}
    second = {r["pmcid"]: r for r in SF.read_jsonl(A.SECOND)}
    third = {(r["pmcid"], r["item"]): r for r in SF.read_jsonl(A.THIRD)}
    decided = A.decided(first, second, third)
    rows, missing = [], []
    for p in sorted(first):
        path = os.path.join(S.raw_root(), "epmc", "fulltext", f"{p}.xml")
        if not os.path.exists(path):
            missing.append(p)
            continue
        with open(path, "rb") as fh:
            tool, geo, acc = conditions(fh.read())
        el = p in after
        rows.append(dict(pmcid=p, eligible=el, tool=tool, geo=geo, accession=acc,
                         not_stated=el and A.code(decided[p], "match_stated") == "not stated"))
    frames = [("tool",), ("geo",), ("accession",), ("tool", "geo"), ("tool", "accession")]
    mins_el = sorted(r["minutes"] for r in first.values() if C.base(r["eligibility"]) in C.ELIGIBLE)
    mins_other = sorted(r["minutes"] for r in first.values() if C.base(r["eligibility"]) not in C.ELIGIBLE)
    med_el, med_other = mins_el[len(mins_el) // 2], mins_other[len(mins_other) // 2]
    out = dict(articles=len(rows), missing_texts=missing, eligible=sum(r["eligible"] for r in rows),
               tools=list(TOOLS), minutes_first_reader=dict(eligible_median=med_el, other_median=med_other),
               full_methods_factor=FULL_METHODS, frames=[])
    base = SM.share(sum(r["eligible"] for r in rows), len(rows))
    out["frames"].append(dict(frame="version 2 (as read)", kept=len(rows), precision=base,
                              cost=cost(base["share"], med_el, med_other)))
    for f in frames:
        m = measure(rows, f)
        m["cost"] = cost(m["precision"]["share"], med_el, med_other)
        out["frames"].append(m)
    out["per_article"] = rows
    with open(os.path.join(rec, "frame_sharper.json"), "w") as fh:
        json.dump(out, fh, indent=1, sort_keys=True)
    for m in out["frames"]:
        print(m["frame"], m["kept"], m.get("eligible_kept", {}).get("share"), m.get("others_dropped", {}).get("share"),
              m["precision"]["share"], m["cost"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
