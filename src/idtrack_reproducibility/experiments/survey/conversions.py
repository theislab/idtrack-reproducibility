"""What a list's release changes in its conversion (docs/experiments/survey.md, "What the band costs").

Usage:
    python -m idtrack_reproducibility.experiments.survey.conversions plan --label <label>
    python -m idtrack_reproducibility.experiments.survey.conversions run --label <label> --organism <o>
        --graph <graph.npz> [--shard i/n]            (in the IDTrack tree's environment, its checkout on the path)

`<label>` is the folder of IDTrack's version under test, `idtrack-<version>` (the steps give `idtrack-{label}`, the
spine's label).

- `plan` (no IDTrack): per organism, every distinct id and symbol of the dated whole lists (`strings.json.gz`) and the
  releases to read them at: every release of any list's band, and `none`
  (read as IDTrack reads a string without a release: at the snapshot release, or the latest at which it is active):
  `<records>/census/conversions/<label>/<organism>/plan.json`.
- `run`: each string converted from each planned release to the target release (`target.py`), as
  `API.convert_many(strings, from_release=r, to_release=TARGET)`; the answer of a string is its best targets (sorted,
  `|` between them) and its status: `<release>.json.gz`, one table per release, written whole (`write_table`:
  `{"digest": ..., "answers": {string: answer}}`). With `--shard i/n` a run makes only the tables of the releases `r`
  with `r % n == i` (`none` with shard 0, as release 0), so that the tables of one shard are known by their names
  before the plan is made (shard `i` of 5: the releases ending in `i` or `i + 5`) and the shards of one organism run
  side by side, each its own unit (`steps.py`, `census_conversions_<i>of<n>`).

**A table is kept only where it was made from what the run would make it from.** Its `digest` (`digest`) is the
sha256 of the plan's strings, the target release, this module's code and the IDTrack that answered (its version and
commit); a run skips a release whose table carries the present digest (so a run that stops goes on) and makes every
other table again: a string added to the plan, another target, a change of this code or another IDTrack never leaves a
table whose answers are of other strings or another reading. The analysis reads a table only in this form and refuses
one that lacks a string of the plan (`analysis.Codes`), so that a string is never read as answered by nothing.

The analysis reads these tables: the share of a list's identifiers whose answer differs between the releases of its
band (`band_cost`), and the share whose answer at a release chosen from the year of deposit equals the answer at the
newest release of the list's own band (`year_reading`).
"""
import argparse
import gzip
import hashlib
import json
import os
import re
import sys
import time

from idtrack_reproducibility.experiments.survey import store as S
from idtrack_reproducibility.target import TARGET

KINDS = ("ids", "symbols")
CHUNK = 20000


def folder(label, organism):
    return os.path.join(S.records_root(), "census", "conversions", label, organism)


def answer_key(result):
    targets = sorted(c.target for c in result.view("best")) if result.status != "error" else []
    return "|".join(targets) + "#" + str(result.status)


def plan(label, datings, contents):
    """datings: [dating row]; contents: sha -> content doc. Writes the plans; returns {organism: (strings, releases)}."""
    by = {}
    for d in datings:
        org = d["organism"]
        strings, releases = by.setdefault(org, (set(), set()))
        doc = contents(d["content"])
        for kind in KINDS:
            if not d.get(f"{kind}_band"):
                continue
            strings.update(doc.get(kind) or [])
            releases.update(int(r) for r in d[f"{kind}_band"])
    out = {}
    for org, (strings, releases) in by.items():
        f = folder(label, org)
        os.makedirs(f, exist_ok=True)
        with gzip.open(os.path.join(f, "strings.json.gz.tmp"), "wt") as fh:
            json.dump(sorted(strings), fh)
        os.replace(os.path.join(f, "strings.json.gz.tmp"), os.path.join(f, "strings.json.gz"))
        rel = sorted(r for r in releases if r <= TARGET) + ["none"]
        with open(os.path.join(f, "plan.json"), "w") as fh:
            json.dump(dict(organism=org, strings=len(strings), releases=rel), fh)
        out[org] = (len(strings), rel)
    return out


def digest(strings, package):
    """The digest a table carries: the sha256 of the plan's strings (in the plan's order), the target release, this
    module's code and `package` (the IDTrack that answers: its version and commit, `idtrack` and `idtrack_commit`)."""
    with open(os.path.abspath(__file__), "rb") as fh:
        code = hashlib.sha256(fh.read()).hexdigest()
    of = hashlib.sha256(json.dumps(strings, separators=(",", ":")).encode()).hexdigest()
    doc = dict(strings=of, target=TARGET, code=code, package=package)
    return hashlib.sha256(json.dumps(doc, sort_keys=True).encode()).hexdigest()


def write_table(fh, answers, digest_):
    """A table to the open text file `fh`: its digest first, then its answers ({string: answer})."""
    json.dump(dict(digest=digest_, answers=answers), fh)


def read_table(fh):
    """(digest, answers) of a table read from the open text file `fh`; a file of another form is refused."""
    doc = json.load(fh)
    if not isinstance(doc, dict) or set(doc) != {"digest", "answers"}:
        raise ValueError("not a conversion table of this form (`write_table`): made by other code")
    return doc["digest"], doc["answers"]


HEAD = re.compile(r'^\{"digest": "([0-9a-f]{64})"')


def table_digest(path):
    """The digest a stored table carries, read from its head alone (None where it carries none)."""
    try:
        with gzip.open(path, "rt") as fh:
            m = HEAD.match(fh.read(100))
    except (OSError, EOFError):  # a file that is not a whole gzip file
        return None
    return m.group(1) if m else None


def load_table(label, organism, release):
    p = os.path.join(folder(label, organism), f"{release}.json.gz")
    if not os.path.exists(p):
        return None
    with gzip.open(p, "rt") as fh:
        return read_table(fh)[1]


def run(label, organism, graph, shard=None):
    from idtrack import API
    from idtrack import _version
    f = folder(label, organism)
    with open(os.path.join(f, "plan.json")) as fh:
        pl = json.load(fh)
    with gzip.open(os.path.join(f, "strings.json.gz"), "rt") as fh:
        strings = json.load(fh)
    present = digest(strings, dict(idtrack=_version.package_version(), idtrack_commit=_version.package_commit()))
    api = None
    for rel in pl["releases"]:
        if shard and (0 if rel == "none" else int(rel)) % shard[1] != shard[0]:
            continue
        out = os.path.join(f, f"{rel}.json.gz")
        if table_digest(out) == present:  # made from the present plan, target, code and IDTrack
            continue
        if api is None:
            api = API.load(graph)
        t0 = time.monotonic()
        table = {}
        for j in range(0, len(strings), CHUNK):  # in chunks: the results of a chunk are dropped once keyed
            part = strings[j:j + CHUNK]
            res = api.convert_many(part, from_release=None if rel == "none" else int(rel), to_release=TARGET)
            table.update((s, answer_key(r)) for s, r in zip(part, res))
        with gzip.open(out + f".{os.getpid()}.tmp", "wt") as fh:
            write_table(fh, table, present)
        os.replace(out + f".{os.getpid()}.tmp", out)
        print(f"{organism} {rel}: {len(strings)} strings in {time.monotonic() - t0:.0f} s", flush=True)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("step", choices=["plan", "run"])
    ap.add_argument("--label", required=True, help="idtrack-<version>: the folder of IDTrack's version under test")
    ap.add_argument("--organism")
    ap.add_argument("--graph")
    ap.add_argument("--shard", default=None, help="i/n: only the releases r with r %% n == i (none with shard 0)")
    a = ap.parse_args(argv)
    if a.step == "plan":
        from idtrack_reproducibility.experiments.survey import analysis as AN
        # whole lists only (the dating's claim; a partial list or a list of other features would add millions of strings)
        keep = {d["list"] for d in AN.overlap_datings() if AN.whole(d) and not AN.grch37_frozen(d)}
        print({o: (n, len(r)) for o, (n, r) in plan(a.label, [d for d in AN.datings(a.label) if d["list"] in keep],
                                                     AN.content).items()})
    else:
        run(a.label, a.organism, a.graph, tuple(int(x) for x in a.shard.split("/")) if a.shard else None)
    return 0


if __name__ == "__main__":
    sys.exit(main())
