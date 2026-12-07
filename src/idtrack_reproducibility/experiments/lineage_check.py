"""Whether the fold's lineage units hold at the target release (docs/fold.md, "The lineages as drawn"): every gene id
of the stored runs keeps, at the target, the unit and the half it was drawn into.

`idtrack-repro experiments lineages [--organism <o> ...] [--stored <experiments location>]` makes two checks per
organism and prints one row per experiment and file:

- **The stored runs.** For each experiment whose unit is a lineage, the gene ids of its stored files with the unit and
  the half written beside them (`SOURCES`), against the unit the experiment's own code gives at the target release
  (`builders`); an id the target's events do not name is its own unit, as in every experiment. A file that stores the
  half alone is checked for the half. The joins experiment's unit is the record experiment's, and the contests and the
  reliability of answers use each truth's own unit (the sequence experiment's for the sequence truth), so the rows of
  the record and of the sequence experiment cover them.
- **The record.** Every gene id that Ensembl's record of `fold.RECORD_RELEASE` names (the gene-level rows of that
  release's core `stable_id_event` and the genes of its core `gene`, `fold.drawn_pairs`), its unit drawn on that
  record alone against its unit at the target (both by `fold.lineage_units`). Beside it, what the target's table
  adds to that record: its gene-level events the record of `fold.RECORD_RELEASE` does not hold, those of them filed
  under a mapping session into that release or an earlier one, those that join two different ids, and the ids of
  those sessions that record does not name; and the record's events the target's table no longer holds.
- **The two readings.** Which ids of the target's history table that the history table of `fold.RECORD_RELEASE` does
  not name existed when the fold was drawn: by the code's reading (`fold.existed`: the gene table of
  `fold.RECORD_RELEASE` lists them, or an event names them in a session into that release or an earlier one) and by
  the rule's meaning (Ensembl's gene tables of every release, read from the genes of each release's GTF in the truth,
  list them at `fold.RECORD_RELEASE` or earlier). The ids of each reading the other lacks are printed.

A unit or a half that moved is counted and its first ids are printed; the command ends with status 1 when anything
moved or the two readings differ. It reads no file an experiment declares sealed (`SEALED`, or a name with
`_sealed`), and of the files it reads only the id, the unit and the half.

The step `record:lineages` (`python -m idtrack_reproducibility.experiments.lineage_check --organism <o> --out <file>`)
runs the record's check and the two readings for one organism, on the truth alone, before any step that draws a
lineage unit: it ends with status 1, printing the ids, when a unit of the record moved or the readings differ, and
otherwise writes its counts."""
import csv
import fnmatch
import glob
import gzip
import os
import re

from idtrack_reproducibility.experiments import fold as FO

GENE_ID = re.compile(r"^ENS[A-Z]*G\d+$")
"""An Ensembl gene id, unversioned: the ids a lineage joins (other strings are units of their own)."""

SOURCES = [
    # (experiment, stored file under the experiments location, id column, unit column or None, half column, builder)
    ("sequence", "sequence/products/full/{organism}/queries.tsv.gz", "gene_id", "lineage", "fold", "sequence"),
    ("sequence", "sequence/products/full/{organism}/links.tsv.gz", "x", "lineage", "fold", "sequence"),
    ("rebuild", "rebuild/products/{organism}/steps/*.questions.parquet", "gene_id", "unit", "fold", "rebuild"),
    ("rebuild", "rebuild/products/{organism}/steps/*.control.parquet", "gene_id", "unit", "fold", "rebuild"),
    ("record", "record/{organism}/fates_ids.tsv.gz", "gene_id", None, "fold", "record"),
    ("portal", "portal/derived/truth_{organism}.tsv", "feature_id", "lineage_unit", "fold", "portal"),
    ("tools", "tools/runs/walk/{organism}/outcomes.parquet", "line_unit", "unit", "fold", "tools"),
]
"""The stored files whose rows carry a gene id with its lineage unit and half, per experiment. The tools experiment's
route `walk` (Ensembl's record walked, no answer of IDTrack) holds every line the experiment judges."""

COLUMNS = ["organism", "experiment", "file", "ids", "named_at_target", "unit_moved", "half_moved", "open_to_sealed",
           "sealed_to_open", "half_not_of_unit", "first_moved"]


def base(x):
    return (x or "").split(".")[0].replace("_PAR_Y", "")


def is_sealed(experiment, rel):
    """Whether `rel` (a path under the experiments location) is a file the experiment declares sealed."""
    from idtrack_reproducibility.experiments import spine as SP

    if "_sealed" in os.path.basename(rel):
        return True
    sealed = getattr(SP.declaration(experiment), "SEALED", {}) or {}
    inner = rel.split("/", 1)[1] if "/" in rel else rel
    for pat in sealed:
        p = re.sub(r"\{[a-z_]+\}", "*", pat)
        if fnmatch.fnmatch(inner, p):
            return True
    return False


def read_rows(path, columns):
    """The `columns` of a stored table (TSV, gzipped TSV or parquet), as tuples; a table of no rows written without
    columns (a step with no question) has none."""
    if path.endswith(".parquet"):
        import pandas as pd
        import pyarrow.parquet as pq

        meta = pq.ParquetFile(path)
        if meta.metadata.num_rows == 0:
            return []
        df = pd.read_parquet(path, columns=columns)
        return list(zip(*(df[c].astype(str).tolist() for c in columns)))
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", newline="") as fh:
        return [tuple(r.get(c, "") for c in columns) for r in csv.DictReader(fh, delimiter="\t")]


def builders(organism, target):
    """{builder name: a function of a lazy unit look-up}: each experiment's own unit of a gene id at `target`."""
    from idtrack_reproducibility.harness import harness_lib as H

    memo = {}

    def drawn():
        if "drawn" not in memo:
            memo["drawn"] = FO.drawn_pairs(organism)
        return memo["drawn"]

    def core():
        if "core" not in memo:
            memo["core"] = H.core_tables(organism, target)
        return memo["core"]

    def units():
        if "units" not in memo:
            from idtrack_reproducibility.experiments.sequence import units as SU
            memo["units"] = SU.Units(organism, target)
        return memo["units"]

    def sequence():
        lin = units().lineages()
        return lambda x: lin.get(x, x)

    def record():
        from idtrack_reproducibility.experiments.record import history as RH

        _, ev, sessions = core()
        return RH.Lineages(ev, sessions, drawn()).find

    def rebuild():
        from idtrack_reproducibility.experiments.rebuild import record as RB

        _, ev, sessions = core()
        units = RB.units(dict(old_id=[e[0] for e in ev], new_id=[e[2] for e in ev], session=[e[4] for e in ev]),
                         sessions, drawn())
        return lambda x: units.get(x, x)

    def portal():
        from idtrack_reproducibility.experiments.portal.lineages import Lineages

        _, ev, sessions = core()
        return Lineages(ev, sessions, drawn()).unit

    def tools():
        from idtrack_reproducibility.experiments.tools import record as TR

        found = TR.lineage_units(organism, truth=units().T)  # the sequence experiment's Truth: one read of the record
        return lambda x: found.get(x, x)

    def named():
        _, ev, _ = core()
        return {x for e in ev for x in (e[0], e[2]) if x}

    return dict(sequence=sequence, record=record, rebuild=rebuild, portal=portal, tools=tools, named=named)


def compare(rows, unit_at, named):
    """The counts of one file: `rows` are (id, stored unit or None, stored half); `unit_at` the unit at the target."""
    ids, moved, flips, o2s, bad = set(), set(), set(), set(), set()
    for gid, unit, half in rows:
        gid, unit = base(gid), base(unit) if unit else None
        if not GENE_ID.match(gid):
            continue
        ids.add(gid)
        now = unit_at(gid)
        if unit and now != unit:
            moved.add(gid)
        if FO.fold(now) != half:
            flips.add(gid)
            if half == "open":
                o2s.add(gid)
        if unit and FO.fold(unit) != half:
            bad.add(gid)
    return dict(ids=len(ids), named_at_target=len(ids & named), unit_moved=len(moved), half_moved=len(flips),
                open_to_sealed=len(o2s), sealed_to_open=len(flips) - len(o2s), half_not_of_unit=len(bad),
                first_moved=",".join(sorted(moved | flips)[:5]))


def drawn_against_target(organism, target, record_release=FO.RECORD_RELEASE):
    """The counts of the record's check: every id of the record of `record_release`, its unit drawn on that record
    alone against its unit at `target`."""
    from idtrack_reproducibility.harness import harness_lib as H

    drawn = FO.drawn_pairs(organism, record_release)
    _, ev, sessions = H.core_tables(organism, target)
    then = FO.lineage_units([], drawn)
    now = FO.lineage_units(((e[0], e[2], into(sessions, e[4])) for e in ev), drawn)
    rows = [(x, then[x], FO.fold(then[x])) for x in then]
    return compare(rows, lambda x: now.get(x, x), {x for e in ev for x in (e[0], e[2]) if x})


def into(sessions, s):
    """The release a mapping session leads into."""
    from idtrack_reproducibility.harness import harness_lib as H

    return H.rel_int(sessions[s]["new_release"])


def listed_up_to(organism, release, ids):
    """(the ids among `ids` that Ensembl's gene tables, the genes of the GTF of every release in the truth, list at
    `release` or earlier; the releases whose GTF it read, none where `ids` is empty). An organism with ids to look up
    and no gene table of those releases in the truth is an error: the meaning cannot be read."""
    from idtrack_reproducibility.harness import harness_lib as H

    if not ids:
        return set(), []
    releases = [r for r in H.gtf_releases(organism) if r <= release]
    if not releases:
        raise SystemExit(f"{organism}: no gene table of a release up to {release} in the truth, so which of "
                         f"{len(ids)} ids existed then cannot be read")
    found = set()
    for r in releases:
        with gzip.open(os.path.join(H.truth_dir(organism), "gtf", f"genes_{r}.tsv.gz"), "rt") as fh:
            found.update(x for x in (line.split("\t", 1)[0] for line in fh) if x in ids)
    return found, releases


def gtf_read(releases):
    """The line of the GTFs a reading read: their first and last release and their number, or none."""
    return f"releases {releases[0]} to {releases[-1]}, {len(releases)} files" if releases else "none"


def readings(organism, target, record_release=FO.RECORD_RELEASE):
    """The two readings of which ids existed when the fold was drawn, over the ids of the target's history table that
    the history table of `record_release` does not name: (by the code, `fold.existed` on the record the fold is drawn
    on, `fold.drawn_pairs`; by the genes of the GTFs of releases up to `record_release`; the releases of the GTFs
    read)."""
    from idtrack_reproducibility.harness import harness_lib as H

    drawn = FO.drawn_pairs(organism, record_release)
    _, ev0, _ = H.core_tables(organism, record_release)
    _, ev, sessions = H.core_tables(organism, target)
    named = {x for e in ev0 for x in (e[0], e[2]) if x}
    others = {x for e in ev for x in (e[0], e[2]) if x} - named
    by_code = FO.existed([(e[0], e[2], into(sessions, e[4])) for e in ev], drawn, record_release) & others
    by_tables, read = listed_up_to(organism, record_release, others)
    return by_code, by_tables, read


def added(organism, target, record_release=FO.RECORD_RELEASE):
    """What the target's table adds to the record of `record_release`, in its gene-level events (old id and version,
    new id and version, session): {added, in_earlier_sessions, joining_two_ids, ids_not_named, gone}. A session is
    earlier when it leads into `record_release` or an earlier release; `ids_not_named` are the ids of the added events
    of earlier sessions that the record does not name; `gone` the record's events the target's table no longer holds.

    Which ids existed when the fold was drawn, by the two readings (`readings`): by the code (`existed_by_code`, the
    ids themselves in `only_by_code`) and by Ensembl's gene tables (`existed_by_gene_tables`, `only_by_gene_tables`,
    the releases of the GTFs read in `gtf_read`). Beside them, what a plain redraw would move: the ids of the record
    whose lineage, drawn on the target's table alone, has another unit than drawn on the record (`redrawn_unit`), or
    another half (`redrawn_half`, `redrawn_open_to_sealed`)."""
    from idtrack_reproducibility.harness import harness_lib as H

    _, ev0, _ = H.core_tables(organism, record_release)
    _, ev1, s1 = H.core_tables(organism, target)
    then, now = {e[:5] for e in ev0}, {e[:5] for e in ev1}
    named = {x for e in ev0 for x in (e[0], e[2]) if x}
    new = now - then
    early = [e for e in new if into(s1, e[4]) <= record_release]
    by_code, by_tables, read = readings(organism, target, record_release)
    drawn = FO.lineage_units([], [(e[0], e[2]) for e in ev0])
    pairs = [(e[0], e[2]) for e in ev1]
    redrawn = FO.lineage_units([p + (into(s1, e[4]),) for p, e in zip(pairs, ev1)], pairs)
    r = compare([(x, u, FO.fold(u)) for x, u in drawn.items()], lambda x: redrawn.get(x, x), set(redrawn))
    return dict(added=len(new), in_earlier_sessions=len(early),
                joining_two_ids=sum(1 for e in early if e[0] and e[2] and e[0] != e[2]),
                ids_not_named=len({x for e in early for x in (e[0], e[2]) if x} - named), gone=len(then - now),
                existed_by_code=len(by_code), existed_by_gene_tables=len(by_tables),
                only_by_code=sorted(by_code - by_tables), only_by_gene_tables=sorted(by_tables - by_code),
                gtf_read=read, redrawn_unit=r["unit_moved"], redrawn_half=r["half_moved"],
                redrawn_open_to_sealed=r["open_to_sealed"])


def surplus(a):
    """The line of the ids of each reading the other lacks."""
    return (f"only by the code: {','.join(a['only_by_code']) or '-'}; only by the gene tables: "
            f"{','.join(a['only_by_gene_tables']) or '-'}")


def check(organisms, stored, target, out=print):
    """Print the rows of the checks for `organisms`; returns (the number of ids whose unit or half moved, the number
    of ids on which the two readings differ)."""
    out("\t".join(COLUMNS))
    moved, differ, notes = 0, 0, []
    for org in organisms:
        b = builders(org, target)
        made = {}
        for exp, pat, id_col, unit_col, half_col, name in SOURCES:
            files = sorted(glob.glob(os.path.join(stored, pat.format(organism=org))))
            files = [f for f in files if not is_sealed(exp, os.path.relpath(f, stored))]
            if not files:
                continue
            if name not in made:
                made[name] = b[name]()
            cols = [id_col] + ([unit_col] if unit_col else []) + [half_col]
            rows = []
            for f in files:
                for r in read_rows(f, cols):
                    rows.append((r[0], r[1], r[2]) if unit_col else (r[0], None, r[1]))
            if "named" not in made:
                made["named"] = b["named"]()
            c = compare(rows, made[name], made["named"])
            moved += c["unit_moved"] + c["half_moved"]
            label = pat.format(organism=org) + (f" ({len(files)} files)" if len(files) > 1 else "")
            out("\t".join(str(v) for v in [org, exp, label] + [c[k] for k in COLUMNS[3:]]))
        c = drawn_against_target(org, target)
        moved += c["unit_moved"] + c["half_moved"]
        out("\t".join(str(v) for v in [org, "(the record)", f"ids of release {FO.RECORD_RELEASE}'s record"]
                      + [c[k] for k in COLUMNS[3:]]))
        a = added(org, target)
        differ += len(a["only_by_code"]) + len(a["only_by_gene_tables"])
        notes.append(f"# {org}: release {target}'s table holds {a['added']} gene-level events release "
                     f"{FO.RECORD_RELEASE}'s does not, {a['in_earlier_sessions']} of them in sessions from a release "
                     f"before {FO.RECORD_RELEASE}, {a['joining_two_ids']} of those joining two ids, naming "
                     f"{a['ids_not_named']} ids release {FO.RECORD_RELEASE}'s does not; it no longer holds "
                     f"{a['gone']} of release {FO.RECORD_RELEASE}'s. Of its ids that release {FO.RECORD_RELEASE}'s "
                     f"history table does not name, {a['existed_by_code']} existed at {FO.RECORD_RELEASE} by the "
                     f"code's reading and {a['existed_by_gene_tables']} by Ensembl's gene tables ({surplus(a)}; "
                     f"the GTFs read: {gtf_read(a['gtf_read'])}). "
                     f"Drawn again on release {target}'s table alone, "
                     f"{a['redrawn_unit']} ids of release {FO.RECORD_RELEASE}'s record would change unit and "
                     f"{a['redrawn_half']} half ({a['redrawn_open_to_sealed']} from open to sealed)")
    for n in notes:
        out(n)
    return moved, differ


def cmd_lineages(organisms=None, stored=None, out=print):
    """The checks for `organisms` (default: the development organisms) on the stored runs under `stored` (default:
    the configured experiments location), at the target release; returns 1 when a unit or a half moved or the two
    readings differ."""
    from idtrack_reproducibility import config as CFG
    from idtrack_reproducibility.target import TARGET

    moved, differ = check(organisms or list(CFG.ORGANISMS), stored or CFG.get().experiments, TARGET, out)
    out(f"# moved: {moved}; the two readings differ on: {differ}")
    return 1 if moved or differ else 0


GATE = ["organism", "target", "record_ids", "unit_moved", "half_moved", "existed_by_code", "existed_by_gene_tables",
        "only_by_code", "only_by_gene_tables", "gtf_first", "gtf_last"]


def gate(organism, target, out=print):
    """The step's check of one organism: the record's ids against their units at `target`, and the two readings.
    Returns (the row of `GATE`, whether it holds)."""
    c = drawn_against_target(organism, target)
    by_code, by_tables, read = readings(organism, target)
    a = dict(only_by_code=sorted(by_code - by_tables), only_by_gene_tables=sorted(by_tables - by_code))
    row = dict(organism=organism, target=target, record_ids=c["ids"], unit_moved=c["unit_moved"],
               half_moved=c["half_moved"], existed_by_code=len(by_code), existed_by_gene_tables=len(by_tables),
               only_by_code=",".join(a["only_by_code"]), only_by_gene_tables=",".join(a["only_by_gene_tables"]),
               gtf_first=read[0] if read else "-", gtf_last=read[-1] if read else "-")
    holds = not (c["unit_moved"] or c["half_moved"] or a["only_by_code"] or a["only_by_gene_tables"])
    out(f"# {organism}: {c['ids']} ids of release {FO.RECORD_RELEASE}'s record, {c['unit_moved']} moved unit and "
        f"{c['half_moved']} half at {target} (first: {c['first_moved'] or '-'}); of the ids of release {target}'s "
        f"history table that release {FO.RECORD_RELEASE}'s does not name, {len(by_code)} existed at "
        f"{FO.RECORD_RELEASE} by the code's reading and {len(by_tables)} by Ensembl's gene tables ({surplus(a)}; the "
        f"GTFs read: {gtf_read(read)}): {'holds' if holds else 'FAILS'}")
    return row, holds


def main(argv=None):
    import argparse

    from idtrack_reproducibility.target import TARGET

    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--organism", required=True)
    ap.add_argument("--out", required=True, help="the counts, written only where the check holds")
    a = ap.parse_args(argv)
    row, holds = gate(a.organism, TARGET)
    if not holds:
        raise SystemExit(1)
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    tmp = a.out + ".tmp"
    with open(tmp, "w") as fh:
        fh.write("\t".join(GATE) + "\n" + "\t".join(str(row[k]) for k in GATE) + "\n")
    os.replace(tmp, a.out)


if __name__ == "__main__":
    main()
