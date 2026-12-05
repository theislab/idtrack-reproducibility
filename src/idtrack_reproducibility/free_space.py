"""The free space a job checks before its step starts: a step that finds too little stops and writes nothing.

Every job that `idtrack-repro experiments submit` writes runs, as its first command,

    python -m idtrack_reproducibility.free_space <folder> <minimum GB>

with the folder its step writes into (its experiment's folder in the data root) and the minimum of the configuration:

    [jobs]
    min_free_gb = 1000             # default 1000 (1 TB); 0 turns the check off

It ends with an error where the file system that holds the folder has less free space than the minimum (in GB of
10^9 bytes, as `shutil.disk_usage` counts the space a user may write), so that the job stops before the step runs:
the step writes nothing, its stamp is not written, and a later submission runs it again. A shared file system without
a quota per group can be filled by others' writes; the check is cheap, so every job makes it, whatever it writes.
"""
import os
import shutil
import sys

from . import config as CFG

DEFAULT_MIN_FREE_GB = 1000  # 1 TB
GB = 10**9


def min_free_gb():
    """The minimum free space of a job (`[jobs] min_free_gb`, GB; 0 turns the check off)."""
    v = CFG.get().raw.get("jobs", {}).get("min_free_gb", DEFAULT_MIN_FREE_GB)
    if isinstance(v, bool) or not isinstance(v, (int, float)) or v < 0:
        raise SystemExit(f"[jobs] min_free_gb must be a number of GB, 0 or more (0 turns the check off), not {v!r}")
    return v


def existing(path):
    """The folder itself, or its nearest ancestor that exists (a folder a step has yet to make lies on its file
    system)."""
    p = os.path.abspath(path)
    while not os.path.exists(p) and os.path.dirname(p) != p:
        p = os.path.dirname(p)
    return p


def check(path, min_gb, usage=shutil.disk_usage):
    """The free space at `path` in GB; an error that says so where it is under `min_gb` (0: never)."""
    where = existing(path)
    free = usage(where).free / GB
    if min_gb and free < min_gb:
        raise SystemExit(f"stopped before the step started, nothing written: {where} has {free:,.0f} GB free, under "
                         f"the {min_gb:,g} GB that [jobs] min_free_gb asks (0 turns the check off). Free space, then "
                         "submit again: the step has no stamp, so it runs again.")
    return free


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 2:
        raise SystemExit("usage: python -m idtrack_reproducibility.free_space <folder> <minimum GB>")
    min_gb = float(argv[1])
    free = check(argv[0], min_gb)
    print(f"free space: {free:,.0f} GB at {existing(argv[0])} (at least {min_gb:,g} GB asked)", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
