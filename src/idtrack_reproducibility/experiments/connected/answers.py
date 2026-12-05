"""IDTrack's answers for the units of the census: each identifier to the genes of the last release.

Each unit is converted as a user converts a column of that database: ``convert_many(..., to_release=<last>,
from_database=<the database that last attached it>)``, once with inferred links allowed (the default) and once with
recorded links only (``inference=False``; ``allow_bridges=False`` before IDTrack 0.2.0). Per unit and mode: the
status, the release it was read at (``read_at``), the best genes (base ids, a tie as several), every candidate gene,
the inferred links on the best path, the genes on alternative loci set aside, and the codes of the notes (``notes``).

    python -m idtrack_reproducibility.experiments.connected.answers <organism> <graph.npz> <label> [--controls]

Writes ``derived/answers/<label>/<organism>.tsv.gz`` (with ``--controls``: the identifiers the last release's own
table attaches, read at that release, ``derived/answers/<label>/controls_<organism>.tsv.gz``), where ``<label>`` is
IDTrack's version label of the run (the spine's ``{label}``), so that the answers of one version are never read or
overwritten by a run of another; each row also carries the installed package's own version (``package_version``).
Needs IDTrack.
"""
import os
import sys
import time

import pandas as pd

from idtrack_reproducibility import words as W
from idtrack_reproducibility.experiments.connected import common as C

MODES = {"inferred": True, "recorded": False}


def package_version():
    """IDTrack's version: the installed distribution's, else the ``pyproject.toml`` of the checkout that runs, with
    its commit where git can tell it (``0.1.3+ac7fd58``)."""
    import subprocess
    import tomllib

    import idtrack

    if idtrack.__version__ != "unknown":
        return idtrack.__version__
    top = os.path.dirname(os.path.dirname(os.path.abspath(idtrack.__file__)))
    with open(os.path.join(top, "pyproject.toml"), "rb") as fh:
        version = tomllib.load(fh)["project"]["version"]
    try:
        commit = subprocess.run(["git", "-C", top, "rev-parse", "--short", "HEAD"], capture_output=True, text=True,
                                check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return version
    return f"{version}+{commit}"


def answer_rows(api, identifiers, database, last, from_release=None):
    rows = []
    of = W.interface_of(api)
    for mode, bridges in MODES.items():
        results = api.convert_many(identifiers, from_release=from_release, to_release=last, from_database=database,
                                   **W.arguments(dict(inference=bridges), of))
        for q, r in zip(identifiers, results):
            best = r.view("best") if r.candidates else ()
            rows.append(dict(
                identifier=q, database=database, mode=mode, status=r.status, read_at=W.read_at(r, of) or "",
                best_genes=C.join_set(C.base_id(c.gene) for c in best),
                all_genes=C.join_set(C.base_id(c.gene) for c in r.candidates),
                best_bridges="" if W.most_bridges(best) is None else (W.most_bridges(best) or 0),
                entry_genes=C.join_set(C.base_id(c.entry_gene) for c in best),
                alternative_locus_genes=C.join_set(C.base_id(g) for g in r.alternative_locus_genes),
                tie=bool(r.tie), notes=",".join(W.notes(r, of)), error=(r.error.type if r.error else ""),
            ))
    return rows


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    organism, graph_path, label = argv[0], argv[1], argv[2]
    controls = "--controls" in argv
    from idtrack import API

    t0 = time.time()
    version = package_version()
    api = API.load(graph_path)
    last = api.releases()[-1]
    census = C.read_tsv(os.path.join(C.derived_dir("census"), f"{organism}.tsv.gz"))
    if controls:
        chosen = census[census.at_last_family == "True"].copy()
        chosen["database"] = chosen.last_databases.str.split(";").str[0]
        from_release = last
        name = f"controls_{organism}.tsv.gz"
    else:
        chosen = census[(census.at_last_any == "False") & (census.at_last_other_assembly == "False")].copy()
        chosen["database"] = chosen.last_databases.str.split(";").str[-1]
        from_release = None
        name = f"{organism}.tsv.gz"
    rows = []
    for (fam, database), part in chosen.groupby(["family", "database"]):
        ids = sorted(set(part.identifier))
        t1 = time.time()
        for r in answer_rows(api, ids, database, last, from_release):
            r["family"] = fam
            rows.append(r)
        print(organism, fam, database, len(ids), round(time.time() - t1), "s", flush=True)
    df = pd.DataFrame(rows)
    df["package_version"] = version
    out = os.path.join(C.derived_dir("answers"), label, name)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    C.write_tsv(df, out)
    print("written", out, len(df), round(time.time() - t0), "s")
    return out


if __name__ == "__main__":
    main()
