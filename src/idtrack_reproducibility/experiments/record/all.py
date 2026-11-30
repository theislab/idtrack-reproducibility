"""Every table step of experiments `record` and `joins` for one organism in one process (the tables are read once).

Usage: python -m idtrack_reproducibility.experiments.record.all --organism <o> [--steps fates,events,census,churn]
           [--label <IDTrack's version label: for the steps agree and joins>] [--only <releases>] [--shard i/n]
"""
import argparse
import json
import os
import resource
import time

from idtrack_reproducibility.experiments.joins import pairs as PA
from idtrack_reproducibility.experiments.record import agree as AG
from idtrack_reproducibility.experiments.record import census as CE
from idtrack_reproducibility.experiments.record import churn as CH
from idtrack_reproducibility.experiments.record import events as EV
from idtrack_reproducibility.experiments.record import fates as FA
from idtrack_reproducibility.experiments.record import history as HI

STEPS = ("fates", "events", "census", "churn", "agree", "joins")


def log(msg):
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6
    print(f"{time.strftime('%H:%M:%S')} [{rss:.1f} GB] {msg}", flush=True)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--organism", required=True)
    ap.add_argument("--target", type=int, default=HI.TARGET)
    ap.add_argument("--steps", default=",".join(STEPS))
    ap.add_argument("--label", default="", help="IDTrack's version label (steps agree, joins)")
    ap.add_argument("--only", default="")
    ap.add_argument("--shard", default="1/1", help="joins only: the i-th of n shards of the releases R1")
    a = ap.parse_args(argv)
    steps = a.steps.split(",")
    t0 = time.time()
    h = HI.History(a.organism, a.target)
    log(f"history {a.organism}: {len(h.rels)} releases read")
    studied = HI.Studied(h) if {"fates", "churn", "joins"} & set(steps) else None
    log("publications read")
    if {"agree", "joins"} & set(steps) and not a.label:
        raise SystemExit("the steps agree and joins read IDTrack's answers: give --label")
    answers = HI.out_dir("record", "answers", a.label, a.organism) if a.label else None
    times = {}
    for s in steps:
        t = time.time()
        if s == "fates":
            FA.run(h, studied, log)
        elif s == "events":
            EV.run(h, log)
        elif s == "census":
            CE.run(h, log)
        elif s == "churn":
            CH.run(h, studied, log)
        elif s == "agree":
            AG.run(h, answers, a.label, log)
        elif s == "joins":
            PA.run(h, studied, answers, log, only={int(x) for x in a.only.split(",") if x} or None, shard=a.shard,
                   label=a.label)
        times[s] = round(time.time() - t)
        log(f"step {s} done in {times[s]} s")
    tag = "_".join(steps) + ("" if a.shard == "1/1" else "_" + a.shard.replace("/", "of"))
    with open(os.path.join(HI.out_dir("record", a.organism), f"run_{tag}.json"), "w") as fo:
        json.dump(dict(organism=a.organism, target=a.target, steps=times, seconds=round(time.time() - t0),
                       peak_rss_gb=round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6, 2),
                       tier2_events=dict(h.tier2().events) if hasattr(h, "_tier2") else None), fo, indent=1)


if __name__ == "__main__":
    main()
