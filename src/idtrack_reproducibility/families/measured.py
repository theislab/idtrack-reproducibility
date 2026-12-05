"""The strata a family measures (docs/methods.md, "Measurement design").

A family may declare in its package (`families/<family>/__init__.py`) `MEASURED`: a regular expression that the name
of every stratum it measures matches whole, the strata its generators make. A published set is never rewritten, so a
set may hold lines of strata the family no longer measures; the runner (`runner`, family D's `run_d`), the modest set,
the panel and the family's own reports read the measured strata only, and a scoring through them names its strata in
`run.json` (the scorer's `--strata`), so that scoring it again keeps them. A family without the declaration measures
every stratum of its sets.

Usage: python -m idtrack_reproducibility.families.measured --family <f> [--organisms <o,...>]
       the lines of the measured strata per published set and organism, from the sets' manifests (a TSV)
"""
import argparse
import functools
import importlib
import json
import os
import re

from idtrack_reproducibility.families import lines as L


@functools.lru_cache(maxsize=None)
def pattern(family):
    """The family's compiled `MEASURED`, or None (every stratum)."""
    try:
        mod = importlib.import_module(f"idtrack_reproducibility.families.{family}")
    except ModuleNotFoundError:
        return None
    p = getattr(mod, "MEASURED", None)
    return re.compile(p) if isinstance(p, str) else p


def measures(family, stratum):
    """Whether the family measures the stratum."""
    p = pattern(family)
    return p is None or bool(p.fullmatch(str(stratum)))


def strata(family, organism, sets=None):
    """The measured strata of the named sets and selections (default every published set of the family), sorted, from
    their manifests' counts; None where the family measures every stratum."""
    p = pattern(family)
    if p is None:
        return None
    names = list(sets) if sets else L.set_names(family, organism)
    found = set()
    for n in names:
        if L.is_panel(family, organism, n):
            m = json.load(open(os.path.join(L.panel_dir(family, organism), f"{n}.manifest.json")))
        else:
            m = L.manifest(family, organism, n)
        found |= set(m.get("counts") or {})
    if any(L.is_panel(family, organism, n) for n in names):
        for n in L.set_names(family, organism):  # a selection's lines are the latest of every set: their strata too
            found |= set(L.manifest(family, organism, n).get("counts") or {})
    out = sorted(s for s in found if p.fullmatch(s))
    if not out:
        raise SystemExit(f"{family}/{organism}: the sets {','.join(names)} hold no stratum the family measures")
    return out


def lines_per_set(family, organisms):
    """[(set, organism, lines of the measured strata)] of every published set, from its manifest's counts."""
    p = pattern(family)
    out = []
    for o in organisms:
        for n in L.set_names(family, o):
            counts = L.manifest(family, o, n).get("counts") or {}
            out.append((n, o, sum(v for k, v in counts.items() if p is None or p.fullmatch(k))))
    return out


def main(argv=None):
    from idtrack_reproducibility import config as CFG
    ap = argparse.ArgumentParser(prog="python -m idtrack_reproducibility.families.measured", description=__doc__.split("\n\n")[0])
    ap.add_argument("--family", required=True)
    ap.add_argument("--organisms", default=",".join(CFG.ORGANISMS))
    a = ap.parse_args(argv)
    print("set\torganism\tlines")
    for n, o, k in lines_per_set(a.family, a.organisms.split(",")):
        print(f"{n}\t{o}\t{k}")


if __name__ == "__main__":
    main()
