"""The sequence experiment's command line (docs/experiments/sequence.md; its steps are declared in `steps.py`):

    python -m idtrack_reproducibility.experiments.sequence.cli <step> --organism <o> [--organism <o> ...]
        [--scope pilot|full] [--thresholds primary|ensembl] [--threads n] [--drop-index] [--force]
        [--graph <file>] [--label <IDTrack's version>] [--harness-tree <tree>]

Steps, in order: `fetch` (`plan`: what would be fetched, with sizes), `units`, `paralogs` (the controls'
paralogues from BioMart), `sequences`, `align`, `evaluate`; then, in IDTrack's environment, `answers` (`--graph`,
`--label`); then `score` (`--label`; `--harness-tree`: the tree of the modest run whose undetermined harness lines
are scored again) and `summary` (`--label`: the tables of every organism given). `projection` prints the size of
the whole fetch from Ensembl's listings for the organisms and releases given.
"""
import argparse

from idtrack_reproducibility.experiments.sequence import pipeline as P

STEPS = ["fetch", "plan", "units", "paralogs", "sequences", "align", "evaluate", "answers", "score", "summary",
         "projection"]


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m idtrack_reproducibility.experiments.sequence.cli")
    ap.add_argument("step", choices=STEPS)
    ap.add_argument("--organism", action="append", default=[])
    ap.add_argument("--scope", default="pilot", choices=sorted(P.SCOPES))
    ap.add_argument("--thresholds", default="primary", help="the thresholds file: primary, or ensembl (sensitivity)")
    ap.add_argument("--drop-index", action="store_true", help="align: remove each genome index after its alignment")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--graph", help="answers: IDTrack's graph file of the organism")
    ap.add_argument("--releases", help="projection: first:last release")
    ap.add_argument("--label", help="answers, score, summary: IDTrack's version label, which names their outputs")
    ap.add_argument("--harness-tree", help="score: the tree of the modest run whose undetermined lines are scored")
    ap.add_argument("--force", action="store_true", help="align: align again where an alignment is stored")
    a = ap.parse_args(argv)
    P.configure(a.scope, a.thresholds)
    if a.step in ("answers", "score", "summary") and not a.label:
        ap.error(f"{a.step} needs --label (IDTrack's version, which names its outputs)")
    if a.step == "summary":
        from idtrack_reproducibility.experiments.sequence import summary
        summary.run(a.organism, a.label)
        return
    for org in a.organism:
        if a.step == "units":
            P.step_units(org, a.scope)
        elif a.step == "paralogs":
            P.step_paralogs(org, a.scope)
        elif a.step in ("plan", "fetch"):
            P.step_plan(org, a.scope, dry=a.step == "plan")
        elif a.step == "sequences":
            P.step_sequences(org, a.scope)
        elif a.step == "align":
            P.step_align(org, a.scope, a.threads, drop_index=a.drop_index, force=a.force)
        elif a.step == "evaluate":
            P.step_evaluate(org, a.scope)
        elif a.step == "answers":
            from idtrack_reproducibility.experiments.sequence import answers
            answers.run(org, a.graph, a.label)
        elif a.step == "score":
            from idtrack_reproducibility.experiments.sequence import score
            score.run(org, a.label, harness_tree=a.harness_tree)
        elif a.step == "projection":
            from idtrack_reproducibility.experiments.sequence import projection
            lo, hi = map(int, a.releases.split(":"))
            projection.run(org, lo, hi)


if __name__ == "__main__":
    main()
