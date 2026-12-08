"""A stored run of the arm `exact`, taken under another label of IDTrack without a GPU.

    python -m idtrack_reproducibility.experiments.uc_models.adopt --stored <label> --label <label> --seed <k>

The arm `exact` is the tutorial's own lookup: its inputs do not depend on IDTrack, and `finetune_arms_compare`
(`arms_compare.py`) shows it, row by row, for the two labels' inputs. Where it has, the stored run of the arm and seed
(`derived/finetune/<stored>/runs/exact_s<k>/`, made by `finetune train`) is the run the arm would make again, and this
step copies it into the label's folder under the same file names `finetune train` writes (`FILES`), beside a record of
what was taken (`adopted.json`). It refuses, before writing anything,

- where the comparison has not passed: its summary (`arms_against_<stored>_summary.tsv`) or its stamp is missing, or
  the two labels' inputs, read again here, do not hold the same genes in the same order with the arm `exact` equal on
  every row (`arms_compare.compare`);
- where the stored run is not that arm and seed under the stored label (its `done.json`), or any file it takes, or
  the stored label's inputs of the arms (`arms.tsv`, which the comparison reads), does not have the size and sha256
  that the record of the stored runs holds (`STORED`, `stored_runs.tsv`, committed with the code: the sizes and
  digests were read on 2026-12-06 and 2026-12-08 from the files as made on 2026-12-01; the inputs' row names no arm
  and no seed);
- where the label is the stored label: the stored runs are never a run's destination;
- where any file of the run is already in the label's folder: it never writes over a file, and it copies, never moving
  or linking into the stored runs. `--force` removes the label's run folder first, so that the run is taken anew; it
  refuses, before removing anything, where the label is the stored label.

`adopted.json` holds, for the run: the stored run's label and IDTrack's version, the day it was made, the environment
and the GPU it ran on, every file taken with its sha256, and the comparison it rests on (its summary's sha256 and its
stamp). `finetune evaluate` reads an adopted run as it reads one it made, and `finetune_runs.tsv` says of every run
the label it was trained under and whether it was adopted.
"""
import argparse
import csv
import hashlib
import json
import os
import shutil

from idtrack_reproducibility.experiments.uc_models import arms_compare as AC
from idtrack_reproducibility.experiments.uc_models import layout as LY

ARM = "exact"
FILES = ("test.npz", "epochs.tsv", "best_model.pt", "done.json")
"""The files `finetune train` writes into a run's folder, in the order they are copied (`done.json`, which marks a
run as made, last)."""
RECORD = "adopted.json"
STORED = os.path.join(os.path.dirname(os.path.abspath(__file__)), "stored_runs.tsv")
COMPARE_UNIT = "uc_models:finetune_arms_compare"


class Refused(ValueError):
    """A stored run that this step does not take."""


def _sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def stored_record(path=STORED):
    """{(label, arm, seed): [row per file]} of the record of the stored runs; the stored label's inputs of the arms
    under (label, "", None)."""
    out = {}
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out.setdefault((r["label"], r["arm"], int(r["seed"]) if r["seed"] else None), []).append(r)
    return out


def _held(p, r):
    """Whether the file `p` has the size and sha256 of its record's row."""
    return os.path.exists(p) and os.path.getsize(p) == int(r["bytes"]) and _sha256(p) == r["sha256"]


def _run_dir(L, label, seed):
    from idtrack_reproducibility.experiments.uc_models import finetune as FT
    return FT.run_dir(L, label, ARM, seed)


def check(L, stored, label, seed, record=None):
    """(the record's rows of the files taken, the comparison's summary path, its stamp), or `Refused`."""
    if label == stored:
        raise Refused(f"the label {label} is the stored runs' own: nothing is taken into the stored runs")
    summary = L.derived("finetune", label, f"arms_against_{stored}_summary.tsv")
    stamp_file = os.path.join(L.base, ".stamps", COMPARE_UNIT.replace(":", "__") + ".json")
    if not os.path.exists(summary):
        raise Refused(f"no comparison of the arms' inputs: {summary} is missing")
    if not os.path.exists(stamp_file):
        raise Refused(f"the comparison of the arms' inputs has no stamp: {stamp_file} is missing")
    with open(summary, newline="") as fh:
        (row,) = list(csv.DictReader(fh, delimiter="\t"))
    record = record if record is not None else stored_record()
    inputs = record.get((stored, "", None)) or []
    stored_arms = L.derived("finetune", stored, "arms.tsv")
    if [r["file"] for r in inputs] != ["arms.tsv"]:
        raise Refused(f"the record of the stored runs holds no row of {stored}'s inputs of the arms (arms.tsv)")
    if not _held(stored_arms, inputs[0]):
        raise Refused(f"{stored_arms} is not the stored file the record holds (sha256 {inputs[0]['sha256']})")
    try:
        _, again = AC.compare(AC._tsv(L.derived("finetune", stored, "arms.tsv")),
                              AC._tsv(L.derived("finetune", label, "arms.tsv")))
    except AC.NotTheSameExperiment as e:
        raise Refused(f"the arm {ARM}'s inputs are not equal row by row: {e}") from None
    if (row["stored"], row["label"], int(row["rows"])) != (stored, label, again["rows"]):
        raise Refused(f"the comparison's summary is not of these inputs: {dict(row)}")
    rows = record.get((stored, ARM, seed))
    if not rows or sorted(r["file"] for r in rows) != sorted(FILES):
        raise Refused(f"the record of the stored runs holds no run {ARM}_s{seed} of {stored} with {', '.join(FILES)}")
    src = _run_dir(L, stored, seed)
    with open(os.path.join(src, "done.json")) as fh:
        done = json.load(fh)
    if (done.get("arm"), done.get("seed"), done.get("label")) != (ARM, seed, stored):
        raise Refused(f"{src}/done.json is not the run {ARM}_s{seed} of {stored}")
    for r in rows:
        p = os.path.join(src, r["file"])
        if not _held(p, r):
            raise Refused(f"{p} is not the stored file the record holds (sha256 {r['sha256']})")
    out = _run_dir(L, label, seed)
    there = [f for f in FILES + (RECORD,) if os.path.exists(os.path.join(out, f))]
    if there:
        raise Refused(f"{out} already holds {', '.join(there)}: nothing is written over")
    with open(stamp_file) as fh:
        stamp = json.load(fh)["stamp"]
    return rows, summary, stamp


def adopt(L, stored, label, seed, record=None):
    """Copy the stored run `exact_s<seed>` of `stored` into the label's folder (module docstring); returns the
    record written (`adopted.json`)."""
    rows, summary, stamp = check(L, stored, label, seed, record)
    src, out = _run_dir(L, stored, seed), _run_dir(L, label, seed)
    os.makedirs(out, exist_ok=True)
    by = {r["file"]: r for r in rows}
    for f in FILES:
        part = os.path.join(out, f + ".part")
        shutil.copyfile(os.path.join(src, f), part)
        if _sha256(part) != by[f]["sha256"]:
            os.unlink(part)
            raise Refused(f"the copy of {f} does not have the stored sha256")
        os.link(part, os.path.join(out, f))  # fails where the file appeared meanwhile: nothing is written over
        os.unlink(part)
    first = rows[0]
    rec = dict(arm=ARM, seed=seed, label=label, stored_label=stored, stored_idtrack=first["idtrack"],
               made=first["made"], environment=first["environment"], gpu=first["gpu"],
               files={f: by[f]["sha256"] for f in FILES},
               comparison=dict(unit=COMPARE_UNIT, stamp=stamp, summary=os.path.basename(summary),
                               summary_sha256=_sha256(summary)))
    with open(os.path.join(out, RECORD + ".part"), "w") as fh:
        json.dump(rec, fh, indent=1, sort_keys=True)
    os.link(os.path.join(out, RECORD + ".part"), os.path.join(out, RECORD))
    os.unlink(os.path.join(out, RECORD + ".part"))
    return rec


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    LY.add_arguments(ap, force=True)
    ap.add_argument("--stored", required=True, help="the label of IDTrack's version of the stored runs")
    ap.add_argument("--label", required=True, help="the label of IDTrack's version the run is taken under")
    ap.add_argument("--seed", required=True, type=int)
    a = ap.parse_args(argv)
    L = LY.from_args(a)
    if a.label == a.stored:
        raise SystemExit(f"refused: the label {a.label} is the stored runs' own: nothing is removed or taken")
    if a.force:
        shutil.rmtree(_run_dir(L, a.label, a.seed), ignore_errors=True)
    try:
        rec = adopt(L, a.stored, a.label, a.seed)
    except Refused as e:
        raise SystemExit(f"refused: {e}") from None
    print(json.dumps(rec, sort_keys=True))


if __name__ == "__main__":
    main()
