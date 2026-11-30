"""The sequence experiment's command line (docs/experiments/sequence.md):

    python -m idtrack_reproducibility.experiments.sequence <step> --organism <o> [--scope pilot|full]
        [--thresholds primary|ensembl] [--threads n] [--drop-index]

Steps, in order: `units`, `paralogs` (the controls' paralogues from BioMart), `plan` (what would be fetched, with sizes), `fetch`, `sequences`, `align`, `evaluate`;
then, in IDTrack's environment, `answers` (`--graph <file>`); then `score`. `projection` prints the size of the
full fetch from Ensembl's listings for the organisms and releases given.
"""
import argparse

from idtrack_reproducibility.experiments.sequence import pipeline as P

STEPS = ["units", "paralogs", "plan", "fetch", "sequences", "align", "evaluate", "answers", "score", "projection"]


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m idtrack_reproducibility.experiments.sequence")
    ap.add_argument("step", choices=STEPS)
    ap.add_argument("--organism", action="append", default=[])
    ap.add_argument("--scope", default="pilot", choices=sorted(P.SCOPES))
    ap.add_argument("--thresholds", default="primary", help="the thresholds file: primary, or ensembl (sensitivity)")
    ap.add_argument("--drop-index", action="store_true", help="align: remove each genome index after its alignment")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--graph", help="answers: IDTrack's graph file of the organism")
    ap.add_argument("--releases", help="projection: first:last release")
    a = ap.parse_args(argv)
    P.configure(a.scope, a.thresholds)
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
            P.step_align(org, a.scope, a.threads, drop_index=a.drop_index)
        elif a.step == "evaluate":
            P.step_evaluate(org, a.scope)
        elif a.step == "answers":
            from idtrack_reproducibility.experiments.sequence import answers
            answers.run(org, a.graph)
        elif a.step == "score":
            from idtrack_reproducibility.experiments.sequence import score
            score.run(org)
        elif a.step == "projection":
            from idtrack_reproducibility.experiments.sequence import projection
            lo, hi = map(int, a.releases.split(":"))
            projection.run(org, lo, hi)


if __name__ == "__main__":
    main()
