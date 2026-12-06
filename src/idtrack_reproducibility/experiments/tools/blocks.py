"""Every tool of family G by kind of question and block, on all its lines and on the lines its documentation claims,
beside IDTrack and the empty answer on the same lines (no network; G's scored folders read only).

Usage: python -m idtrack_reproducibility.experiments.tools.blocks --organisms <o,...>

Every line has its fold (`experiments/fold.py`) by its unit: an Ensembl gene id's lineage (`record.lineage_units`), any other
string (a name, an external identifier) itself, as the line's unit names it. IDTrack's columns are computed on the open
half only; the tools' and the empty answer's columns are given on the open half (beside IDTrack) and on both halves.

For each subject's scored folder of G (form `best`, view `all`, the lines it posed and kept by the rule of equal
truth, as G's `tool_task.tsv` counts them) each line gets its block and kind (`classes`), and whether the tool's
documentation claims the kind (`documented_uses.tsv`). Writes `<experiments>/tools/tables/blocks.tsv` (organism x
subject x block x kind x claimed: lines, right, wrong, undetermined, error, the rate on decided lines and with
undetermined counted wrong; IDTrack's and the empty answer's on the same lines) and `blocks_idtrack.tsv` (IDTrack on
every one of G's lines by block and kind).
"""
import argparse
import json
import os

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.tools import classes as K
from idtrack_reproducibility.experiments.tools import common as E
from idtrack_reproducibility.experiments.tools import record as RC

COUNTED = ("right", "wrong", "error")


def _counts(outcomes):
    import collections
    c = collections.Counter(outcomes)
    n = sum(c.values())
    right, wrong, und, err = c.get("right", 0), c.get("wrong", 0), c.get("undetermined", 0), c.get("error", 0)
    dec = right + wrong + err
    return dict(lines=n, right=right, wrong=wrong, undetermined=und, error=err,
                rate=right / dec if dec else float("nan"), rate_und_wrong=right / n if n else float("nan"))


def organism_tables(organism, log=print):
    import pandas as pd
    from idtrack_reproducibility.families import scorer as S
    from idtrack_reproducibility.families.g import fetch as F
    from idtrack_reproducibility.families.g import report as GR
    from idtrack_reproducibility.harness import score as HS
    lines = {q["qid"]: q for q in F.g_lines(organism, "local") if not q.get("excluded")}
    lf = GR.likeforlike(organism)
    sc = GR.scored(organism)
    idt = GR.frame(sc[("idtrack", "stated")])
    idt = idt[idt.view == "all"]
    idt_o = dict(zip(idt.qid, idt.outcome))
    from idtrack_reproducibility.families import lines as L
    units = RC.lineage_units(gene_events=RC.events(organism, E.TARGET, "gene"))
    fold = {q: FO.fold(units.get(L.unit_of(line), L.unit_of(line))) for q, line in lines.items()}
    places = HS.Places(organism)
    null_cache = {}

    def null(q):
        if q not in null_cache:
            line = lines[q]
            from idtrack_reproducibility.families import lines as L
            vs = L.views(line)
            v = "all" if "all" in vs else vs[0]
            null_cache[q] = S.score_line(line, v, dict(outcome="answer", got=[], flags=None), places)[0]
        return null_cache[q]

    rows = []
    for (subj, form), folder in sorted(sc.items()):
        if subj == "idtrack" or form != "best":
            continue
        o = GR.frame(folder)
        o = o[(o.view == "all") & (o.outcome != "not_supported")]
        o["kept"], _ = GR.kept_mask(o, lines, lf)
        o = o[o.kept & o.qid.isin(lines.keys())]
        o["block"] = o.qid.map(lambda q: K.block(lines[q]))
        o["kind"] = o.qid.map(lambda q: K.kind(lines[q]))
        o["claimed"] = o.kind.map(lambda k: K.claims(subj, k))
        o["fold"] = o.qid.map(fold)
        for half, oo in (("open", o[o.fold == "open"]), ("both", o)):
            for (blk, knd, cl), g in oo.groupby(["block", "kind", "claimed"]):
                r = dict(organism=organism, subject=subj, half=half, block=blk, kind=knd, claimed=bool(cl),
                         **_counts(g.outcome))
                nu = _counts([null(q) for q in g.qid])
                r.update({f"nothing_{k}": v for k, v in nu.items() if k != "lines"})
                if half == "open":
                    it = _counts([idt_o.get(q, "missing") for q in g.qid])
                    r.update({f"idtrack_{k}": v for k, v in it.items() if k != "lines"})
                rows.append(r)
        log(organism, subj, len(o), "kept lines")
    own = []
    idt["block"] = idt.qid.map(lambda q: K.block(lines[q]) if q in lines else None)
    idt["kind"] = idt.qid.map(lambda q: K.kind(lines[q]) if q in lines else None)
    idt["tier"] = idt.qid.map(lambda q: lines[q].get("tier") if q in lines else None)
    idt = idt[idt.qid.map(lambda q: fold.get(q) == "open")]  # IDTrack on the open half only
    for (tier, blk, knd), g in idt[idt.block.notna()].groupby(["tier", "block", "kind"]):
        own.append(dict(organism=organism, tier=tier, block=blk, kind=knd, **_counts(g.outcome)))
    return pd.DataFrame(rows), pd.DataFrame(own)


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
    pd.concat(rs).to_csv(os.path.join(t, "blocks.tsv"), sep="\t", index=False)
    pd.concat(os_).to_csv(os.path.join(t, "blocks_idtrack.tsv"), sep="\t", index=False)
    from idtrack_reproducibility.families.g import sets_read as SR
    SR.write(os.path.join(t, "blocks.sets.json"), a.organisms.split(","), SR.WRITERS["tools blocks"][2]())
    print(json.dumps(dict(tables=t)))


if __name__ == "__main__":
    main()
