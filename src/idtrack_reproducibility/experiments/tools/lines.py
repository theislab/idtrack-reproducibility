"""The lines of the experiment: family G's published lines, as the common scorer reads them.

`id_lines(organism)`: G's lines of tasks a (an old Ensembl id to its gene at 115) and b (an id of 115 at 115) of the
tier asked of the web services, the latest line of every qid over G's sets and their revision sets (the judge
`revised`, as G scores them) in the strata G measures (`families/measured.py`), without the lines their source family
withdrew. Nothing is drawn here: the lines are
G's, fixed on 2026-11-24, so every route is asked exactly the lines Ensembl REST was asked.
"""
from idtrack_reproducibility.families import lines as L
from idtrack_reproducibility.families import measured as M

ID_TASKS = ("a", "b")


def g_lines(organism):
    lines, _, _ = L.load("g", organism, strata=M.strata("g", organism), judge="revised")
    return lines


def id_lines(organism):
    return [q for q in g_lines(organism) if q.get("tier") == "web" and q.get("task") in ID_TASKS]


def distance(line):
    """Releases between the line's release and its target (None without a release)."""
    f, t = line.get("from_release"), line.get("to_release")
    return None if f is None or t is None else int(t) - int(f)


def source(line):
    """The source family of the line (`a1`, `astar`)."""
    return (line.get("set") or "").replace("g_", "").split("_")[0] if line.get("set") else line.get("source_family")
