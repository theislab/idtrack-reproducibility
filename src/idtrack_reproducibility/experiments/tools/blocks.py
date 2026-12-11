"""Every tool of family G by kind of question and block, on all its lines and on the lines its documentation claims,
beside IDTrack and the empty answer on the same lines (no network; G's scored folders read only).

Usage: python -m idtrack_reproducibility.experiments.tools.blocks --organisms <o,...>

Every line has its fold (`experiments/fold.py`) by its unit: an Ensembl gene id's lineage (`record.lineage_units`), any other
string (a name, an external identifier) itself, as the line's unit names it. Every row is written for the open half,
the sealed half and both (`fold.halves` per cell; column `half`, with the units left out as seen, `seen_left_out`).
IDTrack's columns (`idtrack_*`) on the sealed half and both lie in the sealed twins `blocks_sealed.tsv` (the whole row)
and `blocks_idtrack_sealed.tsv`; in `blocks.tsv` those rows keep the tools' and the empty answer's columns, which use
no answer of IDTrack, with IDTrack's columns empty.

For each subject's scored folder of G (form `best`, view `all`, the lines it posed and kept by the rule of equal
truth, as G's `tool_task.tsv` counts them) each line gets its block and kind (`classes`), and whether the tool's
documentation claims the kind (`documented_uses.tsv`). Every subject is judged on the set its documented call returns,
by one test: the answer is right when it is exactly the truth's genes (the view `all`). For IDTrack that set is its
answer, `result.targets("best")` (`report.idtrack_answer`); its listing of every gene a statement names,
`result.targets("all")`, stands beside it by the same test (`idtrack_listing_*`), and every subject's answer stands
beside it by the lenient test (`*_lenient`: the view `best`, a non-empty part of the truth's genes, or nothing where the
truth is nothing). Writes `<experiments>/tools/tables/blocks.tsv` (organism x subject x block x kind x claimed: lines,
right, wrong, undetermined, error, the rate on decided lines and with undetermined counted wrong, and the lenient
test's; IDTrack's and the empty answer's on the same lines) and `blocks_idtrack.tsv` (IDTrack's answer, its listing and
its answer by the lenient test on every one of G's lines by block and kind).
"""
import argparse
import json
import os

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import sealed_twin as ST
from idtrack_reproducibility.experiments.tools import classes as K
from idtrack_reproducibility.experiments.tools import common as E
from idtrack_reproducibility.experiments.tools import record as RC
from idtrack_reproducibility.harness import harness_lib as H

COUNTED = ("right", "wrong", "error")
EXPERIMENT = "tools"


def _counts(outcomes, lenient=None):
    """The counts and rates of one cell's outcomes by the exact test, and with `lenient` (the same lines' outcomes by
    the lenient test) the lenient test's right lines and rates beside them."""
    import collections
    c = collections.Counter(outcomes)
    n = sum(c.values())
    right, wrong, und, err = c.get("right", 0), c.get("wrong", 0), c.get("undetermined", 0), c.get("error", 0)
    dec = right + wrong + err
    r = dict(lines=n, right=right, wrong=wrong, undetermined=und, error=err,
             rate=right / dec if dec else float("nan"), rate_und_wrong=right / n if n else float("nan"))
    if lenient is not None:
        cl = collections.Counter(lenient)
        rl, dl = cl.get("right", 0), sum(cl.get(x, 0) for x in COUNTED)
        r.update(right_lenient=rl, rate_lenient=rl / dl if dl else float("nan"),
                 rate_lenient_und_wrong=rl / n if n else float("nan"))
    return r


def organism_tables(organism, log=print):
    import pandas as pd
    from idtrack_reproducibility.families import scorer as S
    from idtrack_reproducibility.families.g import fetch as F
    from idtrack_reproducibility.families.g import report as GR
    from idtrack_reproducibility.harness import score as HS
    lines = {q["qid"]: q for q in F.g_lines(organism, "local") if not q.get("excluded")}
    from idtrack_reproducibility.families import lines as L
    lf = GR.likeforlike(organism)
    sc = GR.scored(organism)
    stored = GR.frame(sc[("idtrack", "stated")])
    views = {v: dict(zip(g.qid, g.outcome)) for v, g in stored.groupby("view")}
    listing, lenient = views.get("all", {}), views.get("best", {})  # the listing, exact; the answer, lenient
    answer = {q: x[0] for q, x in GR.idtrack_answer(sc[("idtrack", "stated")], organism, lines).items()}
    units = RC.lineage_units(organism, gene_events=RC.events(organism, E.TARGET, "gene"),
                             sessions=H.core_tables(organism, E.TARGET)[2])
    unit = {q: units.get(L.unit_of(line), L.unit_of(line)) for q, line in lines.items()}
    fold = {q: FO.fold(u) for q, u in unit.items()}
    places = HS.Places(organism)
    null_cache = {}

    def null(q, view):
        """The empty answer's outcome on line `q` by the exact test (`all`, the line's own view where it has no
        `all`) or by the lenient test (`best`)."""
        if (q, view) not in null_cache:
            line = lines[q]
            vs = L.views(line)
            v = view if view == "best" or "all" in vs else vs[0]
            null_cache[(q, view)] = S.score_line(line, v, dict(outcome="answer", got=[], flags=None), places)[0]
        return null_cache[(q, view)]

    rows = []
    for (subj, form), folder in sorted(sc.items()):
        if subj == "idtrack" or form != "best":
            continue
        o = GR.frame(folder)
        best = o[o.view == "best"]
        o_lenient = dict(zip(best.qid, best.outcome))
        o = o[(o.view == "all") & (o.outcome != "not_supported")]
        o["kept"], _ = GR.kept_mask(o, lines, lf)
        o = o[o.kept & o.qid.isin(lines.keys())]
        o["block"] = o.qid.map(lambda q: K.block(lines[q]))
        o["kind"] = o.qid.map(lambda q: K.kind(lines[q]))
        o["claimed"] = o.kind.map(lambda k: K.claims(subj, k))
        o["fold"] = o.qid.map(fold)
        o["unit"] = o.qid.map(unit)
        for (blk, knd, cl), cell in o.groupby(["block", "kind", "claimed"]):
            for half, g, left in ST.frame_halves(cell, EXPERIMENT, "unit", "fold"):
                r = dict(organism=organism, subject=subj, half=half, block=blk, kind=knd, claimed=bool(cl),
                         judged_units=ST.judged(g, "unit"), seen_left_out=left,
                         **_counts(g.outcome, [o_lenient.get(q, "missing") for q in g.qid]))
                nu = _counts([null(q, "all") for q in g.qid], [null(q, "best") for q in g.qid])
                r.update({f"nothing_{k}": v for k, v in nu.items() if k != "lines"})
                it = _counts([answer.get(q, "missing") for q in g.qid], [lenient.get(q, "missing") for q in g.qid])
                r.update({f"idtrack_{k}": v for k, v in it.items() if k != "lines"})
                il = _counts([listing.get(q, "missing") for q in g.qid])
                r.update({f"idtrack_listing_{k}": v for k, v in il.items() if k != "lines"})
                rows.append(r)
        log(organism, subj, len(o), "kept lines")
    own = []
    idt = pd.DataFrame(dict(qid=sorted(q for q in answer if q in lines)))
    idt["outcome"] = idt.qid.map(answer)
    idt["block"] = idt.qid.map(lambda q: K.block(lines[q]))
    idt["kind"] = idt.qid.map(lambda q: K.kind(lines[q]))
    idt["tier"] = idt.qid.map(lambda q: lines[q].get("tier"))
    idt = idt.assign(unit=idt.qid.map(unit), fold=idt.qid.map(fold))
    for (tier, blk, knd), cell in idt.groupby(["tier", "block", "kind"]):
        for half, g, left in ST.frame_halves(cell, EXPERIMENT, "unit", "fold"):
            r = dict(organism=organism, tier=tier, block=blk, kind=knd, half=half, judged_units=ST.judged(g, "unit"),
                     seen_left_out=left, **_counts(g.outcome, [lenient.get(q, "missing") for q in g.qid]))
            r.update({f"listing_{k}": v for k, v in _counts([listing.get(q, "missing") for q in g.qid]).items()
                      if k != "lines"})
            own.append(r)
    return pd.DataFrame(rows), pd.DataFrame(own)


def write_blocks(rows, own, folder):
    """`blocks.tsv` (every row; on a held-out half, IDTrack's columns empty) with its sealed twin (the held-out rows
    whole), and `blocks_idtrack.tsv` (IDTrack's alone) with its sealed twin."""
    held = ST.held(rows, "half", "organism")
    published = rows.copy()
    published.loc[held, [c for c in rows.columns if c.startswith("idtrack_")]] = None
    published.to_csv(os.path.join(folder, "blocks.tsv"), sep="\t", index=False)
    rows[held].to_csv(os.path.join(folder, "blocks_sealed.tsv"), sep="\t", index=False)
    ST.write_pair(own, os.path.join(folder, "blocks_idtrack.tsv"), True,
                  lambda d, p: d.to_csv(p, sep="\t", index=False), half="half", organism="organism")


def main(argv=None):
    import pandas as pd
    ap = argparse.ArgumentParser(prog="python -m idtrack_reproducibility.experiments.tools.blocks",
                                 description=__doc__.split("\n\n")[0])
    ap.add_argument("--organisms", default=",".join(E.ORGANISMS))
    a = ap.parse_args(argv)
    rs, os_ = [], []
    for o in a.organisms.split(","):
        r, own = organism_tables(o, log=lambda *x: print(*x, flush=True))
        rs.append(r)
        os_.append(own)
    t = E.tables_dir()
    write_blocks(pd.concat(rs, ignore_index=True), pd.concat(os_, ignore_index=True), t)
    from idtrack_reproducibility.families.g import sets_read as SR
    SR.write(os.path.join(t, "blocks.sets.json"), a.organisms.split(","), SR.WRITERS["tools blocks"][2]())
    print(json.dumps(dict(tables=t)))


if __name__ == "__main__":
    main()
