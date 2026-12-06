"""IDTrack's graph of an organism, put once into the experiments' graphs folder (the step `idtrack:graph` of
docs/reproduce.md). Runs in the `idtrack` environment.

    python -m idtrack_reproducibility.experiments.graph --organism homo_sapiens --folder <graphs> [--snapshot <r>]
        [--source <folder of the released graph files>]

The snapshot defaults to the target release (`target.py`). Where the installed IDTrack's catalogue of released graphs
lists the organism at the snapshot, the graph is the released one: `idtrack.catalogue.fetch` copies it into the folder
from the catalogue's addresses, or from `--source` (a folder holding the released files, for a release whose files are
not downloadable yet), and accepts it only when the content digest computed from its content is the catalogue's; a
file of another graph under its name is refused, never replaced, and a folder that holds the graph already is not
fetched into again. Where the catalogue lists none, `API.build(organism, snapshot, folder)` builds the graph and the
tables it is built from into the folder, or loads the file where the folder holds it already, and nothing is fetched.

Writes `graph_<organism>_<snapshot>.json` beside the graph: the file, its size and sha256, the content digest, how it
came (`released` with the catalogue's digest and sha256 and whether the bytes are the published file's, `built`, or
`loaded`), from where (`the catalogue's address <url>`, `the configured folder`, `the folder already`; a folder's path
is not written) and IDTrack's version and commit. Prints the file and the record.
"""
import argparse
import hashlib
import json
import os
import time

from idtrack_reproducibility.target import TARGET


def sha256_of(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def record_path(folder, organism, snapshot):
    return os.path.join(folder, f"graph_{organism}_{snapshot}.json")


def released_entry(organism, snapshot):
    """The installed IDTrack's catalogue entry of the organism at the snapshot, or None (none listed, or a version
    without a catalogue)."""
    try:
        from idtrack import catalogue
    except ImportError:
        return None
    return catalogue.catalogue().find(organism, snapshot)


def put(organism, folder, snapshot, source=""):
    """Put the graph into the folder (released, built or loaded); returns the record written beside it."""
    from idtrack import API
    from idtrack import _version

    os.makedirs(folder, exist_ok=True)
    t0 = time.monotonic()
    entry = released_entry(organism, snapshot)
    if entry is not None:
        from idtrack import catalogue

        fetched = catalogue.fetch(entry, folder, source or None)
        path, how = fetched.path, "released"
        came = ("the folder already" if fetched.address is None else "the configured folder" if source
                else f"the catalogue's address {fetched.address}")
        api = API.load(path)
        extra = dict(catalogue_digest=entry.digest, catalogue_sha256=entry.sha256,
                     identical_to_published=fetched.identical_bytes)
    else:
        path = API.graph_path(organism, snapshot, folder)
        if os.path.exists(path):
            api, how, came = API.load(path), "loaded", "the folder already"
        else:
            api, how, came = API.build(organism, snapshot, folder), "built", "Ensembl's tables"
        extra = {}
    rec = api.graph.record
    out = dict(organism=organism, snapshot=snapshot, file=os.path.basename(path), bytes=os.path.getsize(path),
               sha256=sha256_of(path), content_digest=None if rec is None else rec.content_digest, how=how,
               came_from=came, idtrack=_version.package_version(), idtrack_commit=_version.package_commit(),
               seconds=round(time.monotonic() - t0, 1), **extra)
    if how == "released" and out["content_digest"] != entry.digest:
        raise SystemExit(f"{path}: content digest {out['content_digest']}, the catalogue's {entry.digest}")
    target = record_path(folder, organism, snapshot)
    with open(target + ".tmp", "w") as fh:
        json.dump(out, fh, indent=1, sort_keys=True)
        fh.write("\n")
    os.replace(target + ".tmp", target)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--organism", required=True)
    ap.add_argument("--folder", required=True)
    ap.add_argument("--snapshot", type=int, default=TARGET)
    ap.add_argument("--source", default="", help="a folder holding the released graph files (empty: the catalogue's "
                                                 "addresses)")
    a = ap.parse_args(argv)
    out = put(a.organism, a.folder, a.snapshot, a.source)
    print(a.organism, os.path.join(a.folder, out["file"]), json.dumps(out, sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
