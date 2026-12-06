"""Whether the truth store's BioMart tables of a release are whole, by a rule computed from the tables themselves.

BioMart writes a row for every key of the table asked, also where the attribute is empty, so every table of a release
(`biomart/<release>/<group>.tsv`, `fetch_tables biomart`) holds exactly the genes of the release's gene table
(`genes.tsv`); the protein tables (`PROTEIN`) hold exactly the genes with a peptide in `transcripts.tsv`. An answer cut
short lacks genes, also when it is cut at the end of a row, so the rule holds whether the answer carried BioMart's
completion stamp or not. Besides: every row has the header's width, and every file ends with a newline.

Usage: idtrack-repro check-biomart --organism <name> [--releases R,R | all]

Prints one line per table (organism, release, table, rows, genes, genes expected, missing, extra, rows of another
width, ends with a newline, verdict) and exits with 1 when a table is not whole. A protein table of a release whose transcripts table
the store lacks is reported unjudged. Reads only; writes nothing.
"""
import argparse
import os
import sys

from idtrack_reproducibility.harness import harness_lib as H

PROTEIN = ("refseq_peptide", "refseq_peptide_predicted", "swissprot", "swissprot_acc", "sptrembl")
COLUMNS = ["organism", "release", "table", "rows", "genes", "expected", "missing", "extra", "bad_width", "newline",
           "verdict"]
NOT_WHOLE = "NOT WHOLE"
UNJUDGED = "unjudged: no transcripts.tsv"


def read(path):
    """(rows, the set of the first column's values, rows of another width than the header's, ends with a newline)."""
    with open(path, "rb") as fh:
        data = fh.read()
    lines = data.decode("utf-8", "replace").split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    width = len(lines[0].split("\t")) if lines else 0
    rows = [x.split("\t") for x in lines[1:]]
    return rows, {r[0] for r in rows}, sum(len(r) != width for r in rows), data.endswith(b"\n")


def check(org, rel):
    """One dict per table of `biomart/<rel>/` (COLUMNS)."""
    d = os.path.join(H.truth_dir(org), "biomart", str(rel))
    _, genes, _, _ = read(os.path.join(d, "genes.tsv"))
    peptide = None
    out = []
    for name in sorted(os.listdir(d)):
        if not name.endswith(".tsv"):
            continue
        table = name[:-4]
        rows, have, bad, newline = read(os.path.join(d, name))
        if table in PROTEIN:
            if peptide is None and os.path.exists(os.path.join(d, "transcripts.tsv")):
                tx, _, _, _ = read(os.path.join(d, "transcripts.tsv"))
                peptide = {r[0] for r in tx if len(r) > 2 and r[2]}
            want = peptide
        else:
            want = genes
        if want is None:  # a protein table of a release without its transcripts table: nothing to judge it by
            out.append(dict(organism=org, release=rel, table=table, rows=len(rows), genes=len(have), expected="",
                            missing="", extra="", bad_width=bad, newline=newline, verdict=UNJUDGED))
            continue
        missing, extra = len(want - have), len(have - want)
        whole = not missing and not extra and not bad and newline
        out.append(dict(organism=org, release=rel, table=table, rows=len(rows), genes=len(have), expected=len(want),
                        missing=missing, extra=extra, bad_width=bad, newline=newline,
                        verdict="whole" if whole else NOT_WHOLE))
    return out


def releases(org):
    d = os.path.join(H.truth_dir(org), "biomart")
    return sorted(int(x) for x in os.listdir(d) if x.isdigit() and os.path.exists(os.path.join(d, x, "genes.tsv")))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--organism", required=True)
    ap.add_argument("--releases", default="all")
    a = ap.parse_args(argv)
    rels = releases(a.organism) if a.releases == "all" else [int(x) for x in a.releases.split(",")]
    print("\t".join(COLUMNS))
    bad = unjudged = 0
    for rel in rels:
        for r in check(a.organism, rel):
            bad += r["verdict"] == NOT_WHOLE
            unjudged += r["verdict"] == UNJUDGED
            print("\t".join(str(r[c]) for c in COLUMNS), flush=True)
    print(f"{a.organism}: {bad} tables not whole, {unjudged} unjudged", file=sys.stderr)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
