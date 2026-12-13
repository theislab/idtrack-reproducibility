"""`idtrack-repro paper`: the paper's figures, numbers and tables from the stored results (docs/paper.md).

    idtrack-repro paper figures [--only <name>] --to <folder>    the figures, as PDF and PNG, into <folder>
    idtrack-repro paper values --to <manuscript>                 the numbers and tables into <manuscript>/generated/
    idtrack-repro paper all <manuscript>                         both: figures into <manuscript>/figures/, and the
                                                                 supplementary tables
    idtrack-repro paper supplementary --to <manuscript>          the three large tables as supplementary files into
                                                                 <manuscript>/supplementary/ and the rows of their
                                                                 printed summaries into its generated/
    idtrack-repro paper accessions --to <manuscript>             the public data of each experiment: the full list of
                                                                 its accessions into <manuscript>/supplementary/ and
                                                                 the rows of the supplement's table into generated/
    idtrack-repro paper check <manuscript>                       the written numbers and tables against their files,
                                                                 the declarations against their rule, the list and
                                                                 the other files of results/paper/, every number
                                                                 read (before the opening: the open half's and both
                                                                 halves', the sealed ones in shape from their open
                                                                 twins)
    idtrack-repro paper list                                     the list of stated numbers, with its SHA-256
    idtrack-repro paper halves                                   the halves of every accuracy, side by side
    idtrack-repro paper scorecard                                the scorecard
    idtrack-repro paper cases --graph <graph file> [--figure <f>] the real cases the illustrations draw, read again
    idtrack-repro paper after [--to <manuscript>] [--check]      the table of analyses made after the opening and
                                                                 the tables its parts store, and with --to its JSON
                                                                 and its definitions for the text; --check computes
                                                                 them again against the stored ones
    idtrack-repro paper after --stored --to <manuscript>         the manuscript's files of that table from the
                                                                 stored table alone
    idtrack-repro paper recomputed [--check] [--to <manuscript>] the table of the independent recomputation from its
                                                                 records, or its check; with --to the counts the
                                                                 manuscript prints
    idtrack-repro paper recomputed --run <group> --out <folder>  the recomputation's scripts of a group, run again

A number or a table read from the data root needs it: `--data <root>`, or the configuration's `[data] root`
(README, "Configuration") where that folder exists.
"""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

from idtrack_reproducibility.paper import after, halves, numbers, recomputed, scorecard, stated, tables
from idtrack_reproducibility.paper import values as V

ROOT = Path(__file__).resolve().parents[3]
"""This repository."""


def _data(given: str | None) -> Path | None:
    if given:
        return Path(given)
    from idtrack_reproducibility import config as CFG

    root = Path(CFG.get().root)
    return root if root.is_dir() else None


def figures(folder: Path, only: list[str] | None, data: Path | None) -> list[Path]:
    from idtrack_reproducibility.paper.figures import FIGURES, render

    names = only or list(FIGURES)
    return [render(name, folder, ROOT, data) for name in names]


def write_values(manuscript: Path, data: Path | None) -> list[Path]:
    generated = manuscript / "generated"
    reg = numbers.registry(ROOT, data)
    written = list(reg.write(generated))
    index = {}
    for table, records in numbers.tables(ROOT, data):
        index[table.name] = table.write(records, generated, reg.base(table.source.root))
        written.append(generated / f"{table.name}.tex")
    written.append(tables.write_index(index, generated))
    return written


def check_declarations(repository: Path = ROOT) -> list[str]:
    """What the rule refuses in the declarations (`stated.problems`), and where the stored list differs from them
    (`stated.check_list`)."""
    declared = numbers.declarations()
    return stated.problems(declared) + stated.check_list(declared, repository)


WRITTEN = (stated.LIST, halves.FILE, scorecard.FILE, after.FILE) + after.STORED
"""The files of `results/paper/`, each written by one command of the paper (`list`, `halves`, `scorecard`, `after`:
the table of analyses made after the opening and the tables its parts store and read)."""
WRITTEN += (recomputed.FILE,)  # `recomputed`: the table of the independent recomputation (docs/recomputation.md)


def check_written(repository: Path = ROOT, data: Path | None = None) -> tuple[list[str], list[str]]:
    """(problems, checks skipped) of the files of `results/paper/`: the declarations against their rule and the list
    against the declarations and the fold's log (`check_declarations`); a file there that no command of the paper
    writes; a table of the halves or a scorecard that is not what its command writes from the stored list and the
    stored results (read again where the data root is present, since a number may be read from it); a table of the
    analyses made after the opening, or a table its parts store, that is missing, or a table that breaks its rule or
    is not the text its command writes (`after.check_stored`); and the real tasks of the design that disagree with
    `design.TASKS` or name a number that is not declared (`tasks.problems`). The results' own check passes over this
    folder and
    `idtrack-repro check` runs this one
    (its section `paper`)."""
    problems, skipped = check_declarations(repository), []
    folder = Path(repository) / "results" / "paper"
    for p in sorted(folder.rglob("*")) if folder.is_dir() else []:
        rel = p.relative_to(repository).as_posix()
        if p.is_file() and rel not in WRITTEN:
            problems.append(f"{rel}: no command of the paper writes it")
    for module, command in ((halves, "halves"), (scorecard, "scorecard")):
        if not (Path(repository) / module.FILE).exists():
            continue
        if data is None:
            skipped.append(f"{module.FILE}: no data root to read it again from")
        elif (Path(repository) / module.FILE).read_text(encoding="utf-8") != module.text(repository, data):
            problems.append(f"{module.FILE}: not what `idtrack-repro paper {command}` writes from the stored list "
                            "and results (written before they changed, or edited by hand)")
    problems += after.check_stored(repository)
    from idtrack_reproducibility.paper import tasks

    problems += tasks.problems()
    problems += recomputed.check(repository, data)
    return problems, skipped


def check(manuscript: Path, data: Path | None) -> list[str]:
    generated = manuscript / "generated"
    problems = check_written(ROOT, data)[0]
    opened = stated.opened(ROOT)
    # a number whose file exists is read or is a problem: before the opening those of the open half and of both
    # halves, with every sealed number read in shape from its open twin; once a sealed half is opened, every number
    problems += numbers.unregistered(ROOT, data, waiting=opened)
    from idtrack_reproducibility.paper.keys import record  # the organisms whose agreement is not stated
    problems += record.calibration_problems(ROOT, data)
    if not opened:
        problems += numbers.twin_problems(ROOT, data)
    problems += V.check(generated / "values.json", ROOT, data)
    problems += V.check_parts(generated)
    problems += tables.check_index(generated / "tables.json", ROOT, data)
    written = generated / "values.json"
    if written.exists():
        import json

        keys = {s.key for s in numbers.declarations()}
        problems += [f"{k}: written, but not declared" for k in sorted(json.loads(written.read_text()))
                     if k not in keys]
    from idtrack_reproducibility.paper.after import printed

    if any((generated / name).exists() for name in (after.JSON, *printed.written([]))):
        problems += after.check_json(generated / after.JSON, ROOT) if (generated / after.JSON).exists() else [
            f"{generated / after.JSON}: not written (`idtrack-repro paper after --to`)"]
        stored = Path(ROOT) / after.FILE
        if stored.exists():
            problems += printed.check(manuscript, after.parse(stored.read_text(encoding="utf-8")))
    from idtrack_reproducibility.paper import supplementary

    if (manuscript / supplementary.FOLDER).exists() or any(
            (generated / name).exists() for name in supplementary.SUMMARIES.values()):
        problems += supplementary.check(ROOT, manuscript)
    from idtrack_reproducibility.paper import accessions

    if (manuscript / accessions.FILE).exists() or (manuscript / accessions.ROWS).exists():
        problems += accessions.check(ROOT, manuscript, data)
    return problems


def after_stored(manuscript: Path) -> int:
    """`paper after --stored --to <manuscript>`: the manuscript's files of the table of analyses made after the
    opening (its JSON and `after.printed`'s files) written from the stored table alone, which is checked against its
    rule first; nothing is computed again and the data root is not read (the manuscript's `make`)."""
    problems = after.check_stored(ROOT)
    for p in problems:
        print(p)
    if problems:
        print(f"{len(problems)} problems", file=sys.stderr)
        return 1
    from idtrack_reproducibility.paper.after import printed

    rows = after.parse((ROOT / after.FILE).read_text(encoding="utf-8"))
    print(f"generated\t{os.path.relpath(after.write_json(rows, manuscript))}")
    for path in printed.write(rows, manuscript):
        print(f"generated\t{os.path.relpath(path)}")
    return 0


def after_table(manuscript: Path | None, check_only: bool) -> int:
    """`paper after`: the tables the parts store (`after.tables`) and then every part's rows (`after.rows`, which
    read them), each read from the configuration's data root, refused where they break the table's rule; written into
    the stored tables and, with a manuscript, into its `generated/after_opening.json` and the files its text and its
    supplement's table read (`after.printed`); with `check_only`, compared with the stored tables and nothing
    written."""
    texts = after.tables()
    problems = after.compare_tables(texts, ROOT) if check_only else after.unlisted(texts)
    if not check_only and not problems:
        for path in after.write_tables(texts, ROOT):
            print(f"stored\t{os.path.relpath(path)}")
    rows = after.rows()
    problems += after.problems(rows, after.stated_keys(ROOT))
    if check_only and not problems:
        problems = after.compare(rows, ROOT)
    for p in problems:
        print(p)
    if problems:
        print(f"{len(problems)} problems", file=sys.stderr)
        return 1
    if not check_only:
        print(f"after\t{os.path.relpath(after.write(rows, ROOT))}")
        if manuscript is not None:
            from idtrack_reproducibility.paper.after import printed

            print(f"generated\t{os.path.relpath(after.write_json(rows, manuscript))}")
            for path in printed.write(rows, manuscript):
                print(f"generated\t{os.path.relpath(path)}")
    return 0


def recomputed_command(args: argparse.Namespace, data: Path | None, ap: argparse.ArgumentParser) -> int:
    """`paper recomputed`: the table of the independent recomputation (`recomputed.write`), or with `--check` its
    check, then its counts; with `--to` the manuscript's files of the counts; with `--run` the groups' scripts run
    again by `recomputation/run.py`, as a separate process."""
    if args.run:
        if args.out is None:
            ap.error("--run writes the run's outputs: give --out")
        return recomputed.run(args.run, args.out, ROOT, data)
    if args.check:
        problems = recomputed.check(ROOT, data)
        for p in problems:
            print(p)
        if problems:
            print(f"{len(problems)} problems", file=sys.stderr)
            return 1
    else:
        print(f"recomputed\t{os.path.relpath(recomputed.write(ROOT, data)[0])}")
    for name, value in recomputed.generated(ROOT, data).items():
        print(f"{name}\t{value['value']}")
    if args.to is not None:
        for path in recomputed.write_generated(args.to, ROOT, data):
            print(f"generated\t{os.path.relpath(path)}")
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="idtrack-repro paper", description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="what", required=True)
    f = sub.add_parser("figures", help="draw the figures")
    f.add_argument("--only", action="append", help="a figure's name (repeatable); default every figure")
    f.add_argument("--to", required=True, type=Path, help="the folder the PDFs and PNGs are written into")
    v = sub.add_parser("values", help="write the numbers and tables")
    v.add_argument("--to", required=True, type=Path, help="the manuscript's folder (writes its generated/)")
    a = sub.add_parser("all", help="figures, numbers and tables into a manuscript's folder")
    a.add_argument("manuscript", type=Path)
    u = sub.add_parser("supplementary", help="write the supplementary tables and their summaries' rows (reads the "
                                             "manuscript's generated/values.json)")
    u.add_argument("--to", required=True, type=Path, help="the manuscript's folder")
    x = sub.add_parser("accessions", help="write the accessions of each experiment's public data and the rows of "
                                          "their table")
    x.add_argument("--to", required=True, type=Path, help="the manuscript's folder")
    c = sub.add_parser("check", help="compare the written numbers and tables with their files")
    c.add_argument("manuscript", type=Path)
    sub.add_parser("list", help="write the list of stated numbers and print its SHA-256")
    h = sub.add_parser("halves", help="write the halves of every accuracy of the list, side by side")
    s = sub.add_parser("scorecard", help="write the scorecard from the list")
    k = sub.add_parser("cases", help="read the illustrations' cases from the data root and a graph")
    k.add_argument("--graph", required=True, type=Path, help="the graph file of the organism (IDTrack's)")
    k.add_argument("--figure", action="append", help="a figure that holds cases (repeatable); default every one")
    t = sub.add_parser("after", help="write the table of analyses made after the opening (from the configuration's "
                                     "data root)")
    t.add_argument("--to", type=Path, default=None, help="a manuscript's folder: also writes its "
                                                         "generated/after_opening.json and after_opening.tex")
    t.add_argument("--check", action="store_true", help="compute the table and the tables its parts store again "
                                                        "and compare them with the stored ones; write nothing")
    t.add_argument("--stored", action="store_true", help="with --to: write the manuscript's files from the stored "
                                                         "table alone, computing nothing and reading no data root")
    r = sub.add_parser("recomputed", help="write or check the table of the independent recomputation")
    r.add_argument("--check", action="store_true", help="write nothing: check the stored table and print its counts")
    r.add_argument("--to", type=Path, default=None, help="a manuscript's folder: also writes its "
                                                         "generated/recomputed.tex and recomputed.json")
    r.add_argument("--run", action="append", default=None, help="a group whose scripts to run again (repeatable; "
                                                                "'all' for every group); needs --out")
    r.add_argument("--out", type=Path, default=None, help="with --run: the folder of the run's outputs")
    for p in (f, v, a, c, k, h, s, x, r):
        p.add_argument("--data", default=None, help="the data root (default: the configuration's, where it exists)")
    args = ap.parse_args(argv)
    if args.what == "list":
        path, digest = stated.write_list(numbers.declarations(), ROOT)
        print(f"list\t{os.path.relpath(path)}\nsha256\t{digest}")
        return 0
    if args.what == "supplementary":
        from idtrack_reproducibility.paper import supplementary

        for path in supplementary.write(ROOT, args.to):
            print(f"generated\t{os.path.relpath(path)}")
        return 0
    if args.what == "after":
        if args.stored:
            if args.to is None or args.check:
                ap.error("--stored writes a manuscript's files: give --to, and not --check")
            return after_stored(args.to)
        return after_table(args.to, args.check)
    data = _data(args.data)
    if args.what == "recomputed":
        return recomputed_command(args, data, ap)
    if args.what == "accessions":
        from idtrack_reproducibility.paper import accessions

        paths, acc = accessions.write(ROOT, args.to, data)
        for path in paths:
            print(f"generated\t{os.path.relpath(path)}")
        for what, counts in (("values of an item table that no pattern tells", acc.untold),
                             ("fetches whose address and path name no accession", acc.unclassified)):
            for e, n in sorted(counts.items()):
                print(f"{e}\t{n} {what}", file=sys.stderr)
        for item in acc.missing:
            print(f"{item}\tthe item table is in neither the repository nor the data root", file=sys.stderr)
        return 0
    if args.what in ("halves", "scorecard"):
        print(f"{args.what}\t{os.path.relpath((halves if args.what == 'halves' else scorecard).write(ROOT, data))}")
        return 0
    if args.what == "cases":
        from idtrack_reproducibility.paper import cases

        if data is None:
            ap.error("the cases are read from the data root: give --data")
        for path in cases.write(data, args.graph, tuple(args.figure) if args.figure else None):
            print(f"cases\t{os.path.relpath(path)}")
        return 0
    if args.what in ("figures", "all"):
        folder = args.to if args.what == "figures" else args.manuscript / "figures"
        for path in figures(folder, getattr(args, "only", None), data):
            print(f"figure\t{os.path.relpath(path)}")
    if args.what in ("values", "all"):
        for path in write_values(args.to if args.what == "values" else args.manuscript, data):
            print(f"generated\t{os.path.relpath(path)}")
    if args.what == "all":
        from idtrack_reproducibility.paper import supplementary

        for path in supplementary.write(ROOT, args.manuscript):
            print(f"generated\t{os.path.relpath(path)}")
    if args.what == "check":
        problems = check(args.manuscript, data)
        for p in problems:
            print(p)
        print(f"{len(problems)} problems", file=sys.stderr)
        return 1 if problems else 0
    return 0


if __name__ == "__main__":
    sys.exit(main())
