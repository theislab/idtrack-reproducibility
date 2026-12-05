"""The sequence experiment's command line (docs/experiments/sequence.md; its steps are declared in `steps.py`):

    python -m idtrack_reproducibility.experiments.sequence.cli <step> --organism <o> [--organism <o> ...]
        [--scope pilot|full] [--thresholds primary|ensembl] [--threads n] [--drop-index] [--force]

Steps, in order: `fetch` (`plan`: what would be fetched, with sizes), `units`, `paralogs` (the controls'
paralogues from BioMart), `sequences`, `align`, `evaluate`; then the modules of their own `answers` (in IDTrack's
environment), `score` and `summary`, each with its command line. `projection` prints the size of the whole fetch
from Ensembl's listings for the organisms and releases given. Only `fetch`, `paralogs`, `plan` and `projection` ask
the network (`NETWORK_STEPS`); the other steps read the store.
"""
import argparse

from idtrack_reproducibility.experiments.sequence import pipeline as P
from idtrack_reproducibility.experiments.sequence import store as S

STEPS = ["fetch", "plan", "units", "paralogs", "sequences", "align", "evaluate", "projection"]
# The steps that ask the network for what the store lacks: those `steps.py` declares to fetch (`fetches=True`), and
# the two commands run by hand that size a fetch from Ensembl's folder listings (storing the listings they read).
# Every other step reads the store only: a file it lacks is an error that names the step that fetches it.
FETCHING_STEPS = ("fetch", "paralogs")
NETWORK_STEPS = FETCHING_STEPS + ("plan", "projection")


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m idtrack_reproducibility.experiments.sequence.cli")
    ap.add_argument("step", choices=STEPS)
    ap.add_argument("--organism", action="append", default=[])
    ap.add_argument("--scope", default="pilot", choices=sorted(P.SCOPES))
    ap.add_argument("--thresholds", default="primary", help="the thresholds file: primary, or ensembl (sensitivity)")
    ap.add_argument("--drop-index", action="store_true", help="align: remove each genome index after its alignment")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--releases", help="projection: first:last release")
    ap.add_argument("--force", action="store_true",
                    help="sequences, align: make the tables and alignments again where they are stored")
    a = ap.parse_args(argv)
    P.configure(a.scope, a.thresholds)
    S.allow_network(a.step in NETWORK_STEPS)
    for org in a.organism:
        if a.step == "units":
            P.step_units(org, a.scope)
        elif a.step == "paralogs":
            P.step_paralogs(org, a.scope)
        elif a.step in ("plan", "fetch"):
            P.step_plan(org, a.scope, dry=a.step == "plan")
        elif a.step == "sequences":
            P.step_sequences(org, a.scope, force=a.force)
        elif a.step == "align":
            P.step_align(org, a.scope, a.threads, drop_index=a.drop_index, force=a.force)
        elif a.step == "evaluate":
            P.step_evaluate(org, a.scope)
        elif a.step == "projection":
            from idtrack_reproducibility.experiments.sequence import projection
            lo, hi = map(int, a.releases.split(":"))
            projection.run(org, lo, hi)


if __name__ == "__main__":
    main()
