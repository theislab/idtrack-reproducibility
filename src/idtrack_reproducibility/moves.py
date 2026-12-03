"""The moved answers of two modest runs, each classed by the rule of the later tree that gave it.

Usage: python -m idtrack_reproducibility.moves <run a> <run b> [--out <folder>]

A line (a qid and a view, in a part of an organism) moved where the two runs' answers differ in their genes or their
status. Each moved line is classed by what the later run's answer says decided it, read from the answer itself (its
class, `flags.answer_class`, from IDTrack 0.2.0 on; its status where it has no answer): the record's own answer; a tie
of the genes the first kind of statement that speaks names; content where the record is silent; the gene at the
identical place where the record and the content are silent; a shared identifier, the last kind; the release's own
table; or no answer, by its status. A line whose genes are the same and whose status differs is its own class. Beside
each class: the earlier answer's status, the outcome's move, and whether the new genes are the record's own answer
(`flags.record_answer`).

Writes `<out>/moves.tsv.gz` (one row per moved line) and `<out>/moves_summary.tsv` (per organism, part, view, class
and move of the outcome: the lines; and per class over every organism: better, worse, the same judgement).
"""
import argparse
import glob
import json
import os
from collections import Counter

ORDER = {"right": 3, "undetermined": 2, "expected_error": 3, "wrong": 0, "error": 0, "timeout": 1, "missing": 1}

CLASSES = {
    "record": "the record names one gene: its answer",
    "tie": "a tie of the genes the first kind of statement that speaks names",
    "content": "content where the record is silent",
    "place": "the gene at the identical place, where the record and the content are silent",
    "shared_identifier": "a shared identifier, the last kind",
    "same_release": "the release's own table",
}


def _outcomes(folder):
    import pandas as pd
    import pyarrow.parquet as pq

    parts = sorted(glob.glob(os.path.join(folder, "outcomes", "*.parquet")))
    if not parts:
        return None
    t = pd.concat([pq.read_table(p, columns=["qid", "view", "outcome", "got", "status", "stratum", "match", "query"]).to_pandas()
                   for p in parts])
    return t.drop_duplicates(["qid", "view"], keep="last").set_index(["qid", "view"])


def _flags(folder):
    """{(qid, view): flags} of a run folder's answers."""
    import pyarrow.parquet as pq

    out = {}
    for p in sorted(glob.glob(os.path.join(folder, "answers", "*.parquet"))):
        t = pq.read_table(p, columns=["qid", "view", "flags"]).to_pandas()
        for q, v, f in zip(t["qid"], t["view"], t["flags"]):
            out[(q, v)] = json.loads(f) if isinstance(f, str) and f else {}
    return out


def class_of(flags, status, same_genes):
    """The class of a moved line from the later answer."""
    if same_genes:
        return "the same genes (the status differs)"
    decided = (flags.get("answer_class") or "").split("/")[0]
    if decided:
        return CLASSES.get(decided, decided)
    return f"no answer ({status})"


def compare_part(a, b, organism, part, answers=None):
    """The moved lines of one part: `a`, `b` its scored folders, `answers` the later run's folder of answers (default
    `b`; a part scored in a subfolder reads its answers from the part's own folder)."""
    oa, ob = _outcomes(a), _outcomes(b)
    if oa is None or ob is None:
        return []
    fb = _flags(answers or b)
    both = oa.add_suffix("_a").join(ob.add_suffix("_b"), how="inner")
    moved = both[(both["got_a"].fillna("") != both["got_b"].fillna("")) |
                 (both["status_a"].fillna("") != both["status_b"].fillna(""))]
    rows = []
    for (qid, view), r in moved.iterrows():
        f = fb.get((qid, view), {})
        same = (r["got_a"] or "") == (r["got_b"] or "")
        rec = f.get("record_answer")
        got = sorted(x for x in str(r["got_b"] or "").split(",") if x) if r["got_b"] else []
        rows.append(dict(organism=organism, part=part, view=view, qid=qid, stratum=r["stratum_b"],
                         status_a=r["status_a"], status_b=r["status_b"], got_a=r["got_a"], got_b=r["got_b"],
                         match_a=r["match_a"], match_b=r["match_b"], query=r["query_b"],
                         outcome_a=r["outcome_a"], outcome_b=r["outcome_b"],
                         cls=class_of(f, r["status_b"], same), answer_class=f.get("answer_class") or "",
                         is_record_answer="" if rec is None else int(sorted(rec) == got)))
    return rows


def move_of(a, b):
    da, db = ORDER.get(a, 1), ORDER.get(b, 1)
    return "better" if db > da else "worse" if db < da else "same judgement"


def run(run_a, run_b):
    rows = []
    for org_dir in sorted(glob.glob(os.path.join(run_b, "*", "modest.json"))):
        o = os.path.basename(os.path.dirname(org_dir))
        for part_dir in sorted(glob.glob(os.path.join(run_b, o, "*"))):
            part = os.path.basename(part_dir)
            subs = ["scores_now"] if part == "e" else [""]
            for sub in subs:
                pa, pb = os.path.join(run_a, o, part, sub), os.path.join(part_dir, sub)
                if os.path.isdir(os.path.join(pb, "outcomes")) and os.path.isdir(os.path.join(pa, "outcomes")):
                    rows += compare_part(pa, pb, o, part, part_dir)
    return rows


def summary(rows):
    by = Counter((r["organism"], r["part"], r["view"], r["cls"], f"{r['outcome_a']} -> {r['outcome_b']}")
                 for r in rows)
    per = Counter((r["cls"], r["view"], move_of(r["outcome_a"], r["outcome_b"])) for r in rows)
    out = [dict(organism=o, part=p, view=v, cls=c, move=m, lines=n) for (o, p, v, c, m), n in sorted(by.items())]
    classes = sorted({(c, v) for c, v, _ in per}, key=lambda x: -sum(per[(x[0], x[1], m)] for m in
                                                                     ("better", "worse", "same judgement")))
    for c, v in classes:
        out.append(dict(organism="all", part="all", view=v, cls=c, move="all",
                        lines=sum(per[(c, v, m)] for m in ("better", "worse", "same judgement")),
                        better=per[(c, v, "better")], worse=per[(c, v, "worse")],
                        same_judgement=per[(c, v, "same judgement")]))
    return out


def main(argv=None):
    import csv
    import gzip

    ap = argparse.ArgumentParser(prog="python -m idtrack_reproducibility.moves", description=__doc__.split("\n\n")[0])
    ap.add_argument("a")
    ap.add_argument("b")
    ap.add_argument("--out", help="the folder of the tables (default: the later run's folder)")
    a = ap.parse_args(argv)
    out = a.out or a.b
    rows = run(a.a, a.b)
    os.makedirs(out, exist_ok=True)
    name = os.path.basename(os.path.normpath(a.a))
    with gzip.open(os.path.join(out, f"moves_vs_{name}.tsv.gz"), "wt", newline="") as f:
        cols = list(rows[0]) if rows else ["organism"]
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    s = summary(rows)
    keys = []
    for r in s:
        keys += [k for k in r if k not in keys]
    with open(os.path.join(out, f"moves_vs_{name}_summary.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, delimiter="\t", lineterminator="\n", restval="")
        w.writeheader()
        w.writerows(s)
    print(f"{len(rows)} moved lines")


if __name__ == "__main__":
    main()
