"""Experiment `record`: Ensembl's record read from the tables against IDTrack 0.1.3's answers, every primary gene id of
every release to the target (docs/experiments/record.md, "The tables against IDTrack").

Usage: python -m idtrack_reproducibility.experiments.record.agree --organism <o> --label <IDTrack's version label>

Per line: the gene-level record's continuation (history.History.walk), the transcript-level record's where the first is
empty (history.TierTwo), IDTrack's best answer with recorded links only (inferred links off (`inference=False`; `allow_bridges=False` before IDTrack 0.2.0)) and with inferred links.
Classes of the recorded-links answer against the gene-level record: `agree`, `idtrack_more` (a superset), `idtrack_fewer`
(a subset, not empty), `differ` (other genes), `idtrack_none` (record has genes, IDTrack none), `record_none` (IDTrack
has genes, the record none). Rates are summed on the open half of the fold only (experiments/fold.py, by the lineage: history.History.fold); every line keeps its
`fold`.

Reads `answers/<label>/<organism>/` (record/answers.py). Writes `experiments/record/<organism>/`:
`agree_<label>_lines.tsv.gz` (every line), `agree_<label>_summary.tsv` (open half), `agree_<label>_disagreements.tsv.gz`
(every line of the open half that is not `agree`).
"""
import argparse
import collections
import os

from idtrack_reproducibility.experiments.joins import pairs as PA
from idtrack_reproducibility.experiments.record import fates as FA
from idtrack_reproducibility.experiments.record import history as HI
from idtrack_reproducibility.harness import harness_lib as H

COLS = ["release", "gene_id", "group", "fold", "record", "record_t2", "idtrack_recorded", "idtrack_bridges",
        "recorded_vs_record", "bridges_vs_record"]


def compare(a, b):
    if a == b:
        return "agree"
    if not a:
        return "record_none"
    if not b:
        return "idtrack_none"
    if a < b:
        return "idtrack_more"
    if b < a:
        return "idtrack_fewer"
    return "differ"


def run(h, answers, label, log=print):
    d = HI.out_dir("record", h.org)
    T = h.T
    lines, summ = [], collections.Counter()
    for R in h.rels:
        if R >= T:
            continue
        rec = PA.read_answers(os.path.join(answers, f"R{R}_T{T}_recorded.tsv.gz"))
        bri = PA.read_answers(os.path.join(answers, f"R{R}_T{T}_bridges.tsv.gz"))
        if rec is None or bri is None:
            log(f"agree {h.org} {R}: no answers")
            continue
        ids = sorted(h.primary[R])
        cc = FA.continuations(h, R, ids, [T])
        for x in ids:
            w1, w2 = cc[x][T]
            w1 = w1 & h.primary[T] if x not in h.genes[T] else ({x} & h.primary[T])
            w2 = w2 & h.primary[T]
            a, b = rec.get(x, set()), bri.get(x, set())
            f = h.fold(x)
            k1, k2 = compare(w1, a), compare(w1 or w2, b)
            g = HI.biotype_group(h.genes[R][x]["gene_biotype"])
            lines.append(dict(release=R, gene_id=x, group=g, fold=f, record=";".join(sorted(w1)),
                              record_t2=";".join(sorted(w2)), idtrack_recorded=";".join(sorted(a)),
                              idtrack_bridges=";".join(sorted(b)), recorded_vs_record=k1, bridges_vs_record=k2))
            if f == "open":
                for gs in ("all",) + (("protein_coding",) if g == "protein_coding" else ()):
                    summ[(R, gs, "recorded_vs_record", k1)] += 1
                    summ[(R, gs, "bridges_vs_record_both_tiers", k2)] += 1
                    summ[(R, gs, "_n", "")] += 1
        log(f"agree {h.org} {R}: {len(ids)} ids")
    H.write_tsv_gz(os.path.join(d, f"agree_{label}_lines.tsv.gz"), COLS, ([r[c] for c in COLS] for r in lines))
    H.write_tsv_gz(os.path.join(d, f"agree_{label}_disagreements.tsv.gz"), COLS,
                   ([r[c] for c in COLS] for r in lines if r["fold"] == "open" and r["recorded_vs_record"] != "agree"))
    out = []
    for (R, gs, what, k), n in sorted(summ.items()):
        if what == "_n":
            continue
        tot = summ[(R, gs, "_n", "")]
        lo, hi = H.wilson(n, tot)
        out.append(dict(organism=h.org, release=R, fold="open", gene_set=gs, comparison=what, verdict=k, n=n,
                        total=tot, share=round(n / tot, 6), lo=round(lo, 6), hi=round(hi, 6)))
    FA.write_tsv(os.path.join(d, f"agree_{label}_summary.tsv"), out,
                 ["organism", "release", "fold", "gene_set", "comparison", "verdict", "n", "total", "share", "lo", "hi"])


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--organism", required=True)
    ap.add_argument("--target", type=int, default=HI.TARGET)
    ap.add_argument("--label", required=True, help="IDTrack's version label of the answers read")
    a = ap.parse_args(argv)
    h = HI.History(a.organism, a.target)
    run(h, HI.out_dir("record", "answers", a.label, a.organism), a.label)


if __name__ == "__main__":
    main()
