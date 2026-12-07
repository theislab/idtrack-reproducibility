"""The kinds of question and the two blocks, by a rule fixed before any scoring (docs/experiments/tools.md, "The two
blocks").

The lines are family G's, asked to G's release (`families/g/likeforlike.TARGET`) or at an earlier release. A line
**needs history** when its value is read at a release before the one it is asked at (`from_release` before
`to_release`: an old id, a name as an earlier release wrote it carried to G's release), or when the value is not
current in its own database at G's release: its stratum is one of the source family's strata of values that are no
longer current (`NOT_CURRENT`: retired, discontinued, deleted, an old or never-had version, a secondary accession
once held as primary). A line asked **at an earlier release** (`to_release` before G's release: a name read at R
and asked at R) is a question of that release; it is counted apart and belongs to the history block when two blocks are
shown (it needs the release's own data). Every other line **needs no history**: an id, a name, a synonym or an
external identifier of G's release.

The kind of question (`KINDS`) joins the task with the block; `documented_uses.tsv` says, per tool and kind, whether
the tool's documentation claims the kind.
"""
import csv
import os

NOT_CURRENT = ("retired", "discontinued", "deleted", "oldver", "secondary_held", "ver_lower", "ver_gap")
BLOCKS = ("no_history", "history", "at_earlier_release")
KINDS = {("a", "history"): "old_id", ("b", "no_history"): "current_id", ("c", "no_history"): "name_current",
         ("c", "history"): "name_earlier", ("c", "at_earlier_release"): "name_at_earlier",
         ("d", "no_history"): "alias_current", ("d", "history"): "name_earlier",
         ("d", "at_earlier_release"): "name_at_earlier", ("e", "no_history"): "external_current",
         ("e", "history"): "external_retired", ("e", "at_earlier_release"): "external_at_earlier"}


def block(line):
    from idtrack_reproducibility.families.g.likeforlike import TARGET as G_RELEASE  # the release of G's lines
    fr, to = line.get("from_release"), line.get("to_release")
    if fr is not None and to is not None and int(fr) < int(to):
        return "history"
    if to is not None and int(to) < G_RELEASE:
        return "at_earlier_release"
    st = line.get("source_stratum") or line.get("stratum") or ""
    if any(tok in st for tok in NOT_CURRENT):
        return "history"
    return "no_history"


def kind(line):
    b = block(line)
    return KINDS.get((line.get("task"), b), f"{line.get('task')}:{b}")


def documented_uses():
    """{(tool, kind): claims} from `documented_uses.tsv` (claims: `yes`, `no`, or the documentation's limit)."""
    p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "documented_uses.tsv")
    with open(p, newline="") as fh:
        return {(r["tool"], r["kind"]): r["claims"] for r in csv.DictReader(fh, delimiter="\t")}


def claims(tool, kind_):
    """Whether the documentation claims the kind for the tool: any entry other than `no` and `not stated`."""
    c = documented_uses().get((tool, kind_))
    return c is not None and c not in ("no", "not stated")
