"""Experiment `record`: Ensembl's record read from the tables against IDTrack's answers, every primary gene id of every
release to the target (docs/experiments/record.md, "The tables against IDTrack").

Usage: python -m idtrack_reproducibility.experiments.record.agree --organism <o> --label <IDTrack's version label>

Per line: the gene-level record's continuation (history.History.walk), the transcript-level record's where the first is
empty (history.TierTwo), IDTrack's best answer with recorded links only (inferred links off: `inference=False`) and
with inferred links. Classes of the recorded-links answer against the gene-level record: `agree`, `idtrack_more` (a
superset), `idtrack_fewer` (a subset, not empty), `differ` (other genes), `idtrack_none` (record has genes, IDTrack
none), `record_none` (IDTrack has genes, the record none). Every line keeps its lineage unit (`unit`,
history.History.lineages) and its `fold`.

The summary counts the classes per release, per half (`stricter.halves`: `open`, `sealed`, `both`, and the stricter
row `sealed_strict`) and per gene set, each with its total, its interval, its judged lineages (`units`) and the
half's units left out as seen (`left_out`) and out of the stricter row (`strict_left_out`); per release (`step`
`last_step` for the release just before the target, the last step into it; `earlier` for the others) and over every
release (`release` and `step` `all`). A lineage, the fold's unit, holds many lines (its ids in every release), so a
row's interval (`lo`, `hi`) is the bootstrap over lineages (`experiments/unit_bootstrap.py`, `SEED`): each of 2,000
resamples draws the half's lineages with replacement, every row of the half is counted on the lines of the drawn
lineages (a lineage drawn twice counts twice), and the 2.5th and 97.5th percentiles of a row's resampled shares are
its ends; its share, `n` and `total` stay those of the lines (`lineage_counts`).

Reads `answers/<label>/<organism>/` (record/answers.py). Writes `experiments/record/<organism>/`:
`agree_<label>_lines.tsv.gz` (every line), `agree_<label>_summary.tsv` (the rows of the open half; every row of an
organism on which nothing was developed is held out) and its sealed twin `agree_<label>_summary_sealed.tsv` (the rows
of the halves held out, `stricter.split`), `agree_<label>_strict_sealed.tsv` (the sealed lineages left out of the
stricter row), `agree_<label>_disagreements.tsv.gz` (every line of the open half that is not `agree`, where the open
half is not held out).
"""
import argparse
import collections
import itertools
import os

import numpy as np
from scipy import sparse

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import stricter as ST
from idtrack_reproducibility.experiments import unit_bootstrap as UB
from idtrack_reproducibility.experiments.joins import pairs as PA
from idtrack_reproducibility.experiments.record import fates as FA
from idtrack_reproducibility.experiments.record import history as HI
from idtrack_reproducibility.harness import harness_lib as H

COLS = ["release", "gene_id", "unit", "group", "fold", "record", "record_t2", "idtrack_recorded", "idtrack_bridges",
        "recorded_vs_record", "bridges_vs_record"]
SUMMARY_COLS = ["organism", "release", "step", "fold", "gene_set", "comparison", "verdict", "n", "total", "units",
                "left_out", "strict_left_out", "share", "lo", "hi"]
COMPARISONS = (("recorded_vs_record", "recorded_vs_record"), ("bridges_vs_record_both_tiers", "bridges_vs_record"))
SEED = 20261207
"""The seed of the bootstrap over lineages (module docstring)."""
ALL = "all"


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


def gene_sets(r):
    return ("all",) + (("protein_coding",) if r["group"] == "protein_coding" else ())


def lineage_counts(rows, seed=SEED, b=UB.B):
    """{(release, gene set) and (release, gene set, comparison, verdict): its count of lines in each of `b`
    resamples of the lineages of `rows`} (module docstring), the release `ALL` for every release together. Each
    lineage's lines are counted once into a sparse table (lineages by cells), and each block of resamples' draws of
    the lineages (`unit_bootstrap.weights`) multiplies it."""
    units, cols, ri, ci = {}, {}, [], []
    for r in rows:
        u = units.setdefault(r["unit"], len(units))
        for gs in gene_sets(r):
            for key in [(r["release"], gs)] + [(r["release"], gs, what, r[col]) for what, col in COMPARISONS]:
                ri.append(u)
                ci.append(cols.setdefault(key, len(cols)))
    if not units:
        return {}
    table = sparse.csr_matrix((np.ones(len(ri)), (ri, ci)), shape=(len(units), len(cols))).T.tocsr()
    every = {}
    for key, j in cols.items():  # the release `ALL`: the sum of every release's cell
        every.setdefault((ALL,) + key[1:], []).append(j)
    keys = list(cols) + list(every)
    to_all = np.zeros((len(cols), len(every)))
    for i, js in enumerate(every.values()):
        to_all[js, i] = 1
    blocks = []
    for w in UB.weights(len(units), seed, b):
        k = np.asarray(table @ w.T.astype(float)).T
        blocks.append(np.hstack([k, k @ to_all]))
    counts = np.vstack(blocks)
    return {key: counts[:, i] for i, key in enumerate(keys)}


def summarize(org, lines, strict, last, seed=SEED):
    """The summary's rows (module docstring) of the lines: one row per release, half, gene set, comparison and
    verdict. A half's rows are sorted by release before they are grouped, since a half need not come in release order
    (`both` is the open rows followed by the sealed ones), so each release of a half is counted once and whole."""
    out = []

    def emit(release, step, half, rows, gone, sleft, boot):
        cnt, tot, units = collections.Counter(), collections.Counter(), collections.defaultdict(set)
        for r in rows:
            for gs in gene_sets(r):
                tot[gs] += 1
                units[gs].add(r["unit"])
                for what, col in COMPARISONS:
                    cnt[(gs, what, r[col])] += 1
        for (gs, what, k), n in sorted(cnt.items()):
            with np.errstate(invalid="ignore", divide="ignore"):
                lo, hi = UB.ends(boot[(release, gs, what, k)] / boot[(release, gs)])
            out.append(dict(organism=org, release=release, step=step, fold=half, gene_set=gs, comparison=what,
                            verdict=k, n=n, total=tot[gs], units=len(units[gs]), left_out=gone, strict_left_out=sleft,
                            share=round(n / tot[gs], 6), lo=round(lo, 6), hi=round(hi, 6)))

    for half, rows, gone, sleft in ST.halves(lines, "record", lambda r: r["unit"], strict):
        boot = lineage_counts(rows, seed)
        emit(ALL, ALL, half, rows, gone, sleft, boot)
        for R, rr in itertools.groupby(sorted(rows, key=lambda r: r["release"]), key=lambda r: r["release"]):
            emit(R, ST.LAST_STEP if R == last else "earlier", half, list(rr), gone, sleft, boot)
    return out


def run(h, answers, label, log=print):
    d = HI.out_dir("record", h.org)
    T = h.T
    lines = []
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
            u = h.lineages().find(x)
            g = HI.biotype_group(h.genes[R][x]["gene_biotype"])
            lines.append(dict(release=R, gene_id=x, unit=u, group=g, fold=FO.fold(u), record=";".join(sorted(w1)),
                              record_t2=";".join(sorted(w2)), idtrack_recorded=";".join(sorted(a)),
                              idtrack_bridges=";".join(sorted(b)), recorded_vs_record=compare(w1, a),
                              bridges_vs_record=compare(w1 or w2, b)))
        log(f"agree {h.org} {R}: {len(ids)} ids")
    ex = ST.excluded(h.lineages().find, {r["unit"] for r in lines if r["fold"] == "sealed"}, ST.open_judged(h.org))
    FA.write_tsv(os.path.join(d, f"agree_{label}_strict_sealed.tsv"), ST.excluded_rows(h.org, ex), ST.EXCLUDED_COLS)
    H.write_tsv_gz(os.path.join(d, f"agree_{label}_lines.tsv.gz"), COLS, ([r[c] for c in COLS] for r in lines))
    open_out = not FO.held_out("open", h.org)
    H.write_tsv_gz(os.path.join(d, f"agree_{label}_disagreements.tsv.gz"), COLS,
                   ([r[c] for c in COLS] for r in lines
                    if open_out and r["fold"] == "open" and r["recorded_vs_record"] != "agree"))
    pub, sealed = ST.split(summarize(h.org, lines, ex, ST.release_before(h.rels, T)))
    path = os.path.join(d, f"agree_{label}_summary.tsv")
    FA.write_tsv(path, pub, SUMMARY_COLS)
    FA.write_tsv(ST.sealed_name(path), sealed, SUMMARY_COLS)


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
