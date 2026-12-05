"""The answers of an IDTrack tree for the reference's units: what the reach and the reliability tables read.

    python -m idtrack_reproducibility.experiments.reliability.engine_answers --organism <organism> --graph <graph>
        --label <label> --reference-label <label of the reference> --molecules <recount truth>
        --expression <expression truth> --idtrack-path <tree>

Every unit of the contests experiment's reference (`contests/reference.py`: the statements read by that experiment's
own code from the graphs, never from the engine) is asked once, from the release read to the target, as IDTrack answers by
default: every retired id, and the listed ids of the pairs a stored truth reads whose key the molecules' or the
expression's truth holds (open or sealed: only the key is read, never a verdict). Per unit: the status, the answer's
genes (`targets("best")`, stable ids), whether it is a tie, the kind that decided (`decided_by`), the agreement, the
relation of the assemblies, whether a fork is among its evidence, and the class of the answer. Nothing is judged here.
Writes `<label>/answers/<organism>.tsv.gz` and `<organism>.json` (the IDTrack imported: label, version and commit; the
graph, the time). The checkout of `--idtrack-path` must be at the installed IDTrack's commit (`idtrack_import.py`).
"""
import argparse
import csv
import gzip
import json
import os
import time

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments.contests import contest as CT
from idtrack_reproducibility.experiments.contests import truths as TR
from idtrack_reproducibility.idtrack_import import import_idtrack

COLUMNS = ("set", "gene_id", "read", "target", "relation", "status", "genes", "tie", "decided_by", "agreement",
           "assembly_relation", "fork", "answer_class", "error")


def out_path(label, organism, ext="tsv.gz"):
    return os.path.join(CFG.get().experiments, "reliability", label, "answers", f"{organism}.{ext}")


def _stable(gene):
    return str(gene).split(".")[0]


def ask(api, u):
    try:
        r = api.convert(u["gene_id"], from_release=u["read"], to_release=u["target"])
    except Exception as e:  # noqa: BLE001  (an error is an answer: recorded, never raised)
        return dict(status="error", error=f"{type(e).__name__}: {e}"[:300])
    return dict(status=r.status, genes=";".join(sorted({_stable(g) for g in r.targets("best")})), tie=int(bool(r.tie)),
                decided_by=r.decided_by or "", agreement=r.agreement or "", assembly_relation=r.assembly_relation or "",
                fork="" if r.fork is None else int(bool(r.fork)), answer_class=r.answer_class or "", error="")


def run(organism, graph, label, molecules, expression, reference_label, limit=None, checkout=""):
    idtrack, imported = import_idtrack(checkout, label)

    from idtrack_reproducibility.experiments.expression_twice import sources as EXS

    base = os.path.join(CFG.get().experiments, "contests", reference_label)
    units = CT.read_reference(os.path.join(base, "reference", f"{organism}.tsv.gz"))
    target = max(u["target"] for u in units if u["set"] == "retired")
    mine = TR.belongs_to({u["gene_id"] for u in units})
    keys = set()
    m = TR.molecules(molecules, target, mine)
    keys |= set(m.rows) | m.sealed
    old, new = EXS.RELEASES[EXS.OLD]["ensembl"], EXS.RELEASES[EXS.NEW]["ensembl"]
    e = TR.expression(expression, old, new, mine)
    keys |= set(e.rows) | e.sealed
    asked = [u for u in units if u["set"] == "retired" or u.key in keys][:limit]
    t0 = time.time()
    api = idtrack.API.load(graph)
    load = time.time() - t0
    path = out_path(label, organism)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with gzip.open(path + ".part", "wt", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n", restval="")
        w.writeheader()
        for i, u in enumerate(asked):
            w.writerow(dict(set=u["set"], gene_id=u["gene_id"], read=u["read"], target=u["target"],
                            relation=u["relation"], **ask(api, u)))
            if i % 20000 == 0:
                print(f"{i} of {len(asked)} in {time.time() - t0:.0f} s", flush=True)
    os.replace(path + ".part", path)
    meta = dict(organism=organism, idtrack=imported, reference=reference_label, graph=os.path.basename(graph),
                units=len(asked), load_seconds=round(load, 1), seconds=round(time.time() - t0),
                time=time.strftime("%Y-%m-%dT%H:%M:%S"))
    with open(out_path(label, organism, "json"), "w") as f:
        json.dump(meta, f, indent=1)
    print(json.dumps(meta), flush=True)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--organism", required=True)
    ap.add_argument("--graph", required=True)
    ap.add_argument("--label", required=True)
    ap.add_argument("--reference-label", required=True, help="the label whose reference holds the units")
    ap.add_argument("--limit", type=int, help="ask the first units only (a trial)")
    ap.add_argument("--molecules", required=True)
    ap.add_argument("--expression", required=True)
    ap.add_argument("--idtrack-path", default="", help="a checkout of IDTrack put first on the import path (empty: "
                    "the installed one); it must be at the installed IDTrack's commit")
    a = ap.parse_args(argv)
    run(a.organism, a.graph, a.label, a.molecules, a.expression, a.reference_label, a.limit, a.idtrack_path)


if __name__ == "__main__":
    main()
