"""`idtrack-repro seed-truth`: the truth store seeded from a deposited copy, by its committed manifest.

Usage: idtrack-repro seed-truth --mirror <folder or https address> [--dry]

The truth store (`<data>/truth/`, written by its fetchers: `fetch-gtf`, `fetch-tables`, `fetch-rest` and the families'
fetchers, each recording what it fetched in its organism's `SOURCES.tsv`) is described by the data manifest
`manifests/truth.tsv` (`idtrack-repro manifest truth`): one row per file with its path, bytes and sha256. The mirror
is laid out as the data root's truth location (`<mirror>/<organism>/...`: a deposited copy of the truth, or another
data root's `truth/` folder). Every file of the manifest that the store lacks is taken from the mirror when its sha256
is the manifest's; a file of the mirror whose checksum differs is not taken and is reported. Nothing in the store is
overwritten: a file the store holds stays as it is (one whose size is not the manifest's is reported).

The tables the fetchers append a row to for every fetch (`APPENDED`: `SOURCES.tsv`, and `_unavailable.tsv` where a
source refused) are not files to take whole: the store's own table keeps its rows, and the rows of the mirror's table
(when its sha256 is the manifest's) that the store's lacks are appended in the mirror's order, a row the store already
holds never twice. Rows are added only once every file the store lacked under the table's folder has been taken, so
that the store never records a file it does not hold; then a store that held the files of the manifest it was copied
from, and the rows of its tables as a beginning of the mirror's, ends byte for byte as the manifest describes it.

The seeding is a command of its own, run before the truth's fetchers: they skip a file the store holds, so after it
they ask the network only for what the mirror did not hold. `--dry` counts what would be taken and writes nothing. A
file not taken, a table held back and a store's file of other size are reported, and the exit status is then 1;
`idtrack-repro check --data` verifies the store against the manifest afterwards.
"""
import argparse
import collections
import hashlib
import os
import sys

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility import manifests as M

APPENDED = ("SOURCES.tsv", "_unavailable.tsv")  # the truth's tables of rows, appended to by the fetchers
AREA = "truth"


def manifest_rows(root=None):
    """The rows of the committed manifest of the truth (`manifests/truth.tsv` or `.tsv.gz`)."""
    if root is None:
        from idtrack_reproducibility.check import ROOT as root
    for name in (f"{AREA}.tsv", f"{AREA}.tsv.gz"):
        p = os.path.join(root, "manifests", name)
        if os.path.exists(p):
            return M.read_manifest(p)
    raise SystemExit(f"no manifest of the truth in {os.path.join(root, 'manifests')}: "
                     "run `idtrack-repro manifest truth`")


def _open(base, rel):
    """A binary stream of `<base>/<rel>` (a folder or an https address), or None where the mirror lacks it."""
    if base.startswith(("https://", "http://")):
        import requests
        from idtrack_reproducibility.families.g import client as K
        r = requests.get(base.rstrip("/") + "/" + rel, headers={"User-Agent": K.USER_AGENT}, timeout=(30, 600),
                         stream=True)
        if r.status_code != 200:
            return None
        r.raw.decode_content = True
        return r.raw
    p = os.path.join(base, rel)
    return open(p, "rb") if os.path.isfile(p) else None


def _read(base, rel):
    fh = _open(base, rel)
    if fh is None:
        return None
    with fh:
        return fh.read()


def _take(base, rel, target, sha, dry):
    """Copy `<base>/<rel>` to `target` when its sha256 is `sha`: 'taken', 'absent' or 'differs'."""
    fh = _open(base, rel)
    if fh is None:
        return "absent"
    h = hashlib.sha256()
    tmp = target + ".seed.tmp"
    out = None
    try:
        if not dry:
            os.makedirs(os.path.dirname(target), exist_ok=True)
            if os.path.exists(tmp):
                os.unlink(tmp)  # this command's own copy left by a run that stopped
            out = open(tmp, "xb")
        with fh:
            for b in iter(lambda: fh.read(1 << 20), b""):
                h.update(b)
                if out:
                    out.write(b)
        if out:
            out.close()
        if h.hexdigest() != sha:
            if out:
                os.unlink(tmp)
            return "differs"
        if out:
            os.link(tmp, target)  # fails where a file of that name appeared: never written over
            os.unlink(tmp)
            src = os.path.join(base, rel)
            if os.path.isfile(src):  # a folder mirror: the file keeps its time (the manifest's `time` of a made file)
                st = os.stat(src)
                os.utime(target, ns=(st.st_atime_ns, st.st_mtime_ns))
        return "taken"
    except BaseException:
        if out and not out.closed:
            out.close()
        if out and os.path.exists(tmp):
            os.unlink(tmp)
        raise


def merge_rows(have, mirror):
    """The lines of the table `mirror` that the table `have` lacks, in the mirror's order (a line `have` holds n times
    is not added for its first n occurrences)."""
    left = collections.Counter(have.splitlines())
    out = []
    for line in mirror.splitlines():
        if left[line] > 0:
            left[line] -= 1
        else:
            out.append(line)
    return out


def seed(mirror, dry=False, rows=None, truth=None, out=print):
    """Take from the mirror what the store lacks (module docstring). Returns (counts, problems)."""
    truth = truth or CFG.get().truth
    rows = manifest_rows() if rows is None else rows
    counts = collections.Counter()
    problems, missed = [], []  # missed: files the store lacked and did not get
    tables = []
    for r in rows:
        if not r["path"].startswith(AREA + "/"):
            raise SystemExit(f"{r['path']}: not a path of the truth in its manifest")
        rel = r["path"][len(AREA) + 1:]
        if os.path.basename(rel) in APPENDED:
            tables.append((rel, r))
            continue
        target = os.path.join(truth, rel)
        if os.path.exists(target):
            if os.path.getsize(target) != int(r["bytes"]):
                counts["other bytes in the store"] += 1
                problems.append(f"{rel}: the store's file has {os.path.getsize(target)} bytes, the manifest's "
                                f"{r['bytes']}; kept as it is")
            else:
                counts["held"] += 1
            continue
        got = _take(mirror, rel, target, r["sha256"], dry)
        counts[got] += 1
        if got != "taken":
            missed.append(rel)
            problems.append(f"{rel}: " + ("not in the mirror" if got == "absent" else
                                          "the mirror's file has another sha256 than the manifest's; not taken"))
    for rel, r in tables:
        folder = os.path.dirname(rel)
        lacking = [m for m in missed if m.startswith(folder + "/")] if folder else missed
        body = _read(mirror, rel)
        if body is None:
            counts["table not in the mirror"] += 1
            problems.append(f"{rel}: not in the mirror; no row added")
            continue
        if hashlib.sha256(body).hexdigest() != r["sha256"]:
            counts["table differs"] += 1
            problems.append(f"{rel}: the mirror's table has another sha256 than the manifest's; no row added")
            continue
        if lacking:
            counts["table held back"] += 1
            problems.append(f"{rel}: no row added, {len(lacking)} file(s) under {folder or '.'} not taken "
                            f"(first: {lacking[0]})")
            continue
        target = os.path.join(truth, rel)
        have = open(target, encoding="utf-8", newline="").read() if os.path.exists(target) else ""
        add = merge_rows(have, body.decode("utf-8"))
        counts["lines added"] += len(add)
        counts["tables"] += 1
        if add and not dry:
            os.makedirs(os.path.dirname(target), exist_ok=True)
            with open(target, "a", encoding="utf-8", newline="") as fh:
                fh.write(("\n" if have and not have.endswith("\n") else "") + "\n".join(add) + "\n")
    for p in problems:
        out("problem: " + p)
    out(f"truth: from the mirror {dict(sorted(counts.items()))}" + (" (dry: nothing written)" if dry else ""))
    return counts, problems


def main(argv=None):
    ap = argparse.ArgumentParser(prog="idtrack-repro seed-truth", description=__doc__.split("\n\n")[0])
    ap.add_argument("--mirror", required=True,
                    help="a folder or https address laid out as the data root's truth location")
    ap.add_argument("--dry", action="store_true", help="count what would be taken; write nothing")
    a = ap.parse_args(argv)
    counts, problems = seed(a.mirror, dry=a.dry)
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
