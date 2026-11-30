"""The committees' own dated links between their identifiers and Ensembl's gene ids: the primary truth of table (c).

Usage: python -m idtrack_reproducibility.experiments.authority_record.dated --organism <o>
       (writes `tables/dated_links_<organism>.tsv.gz`)

One row per (Ensembl gene id, committee identifier, source): the first and the last date at which the source's own
dated file names that Ensembl gene for that identifier, the number of dated files that do, and the symbol the last of
them gives. Sources, each a file its maker wrote and dated, none of them Ensembl's:

- `hgnc_archive` (human): HGNC's complete set at every archived date (`ensembl_gene_id` of each record), 2020-07-01
  onward, and the current set.

No other dated file links a committee identifier to an Ensembl gene id without Ensembl's help: MGI keeps no archive,
and the Ensembl tables of Bioconductor's packages of NCBI's table are made from Ensembl's files. Ensembl's own
attachment of a committee identifier (its display cross-reference) is not a source of this table: it is table (c)'s
secondary reading, reported apart.
"""
import argparse
import collections
import gzip
import os
import sys

from idtrack_reproducibility.experiments.authority_record import committees as K
from idtrack_reproducibility.experiments.authority_record import store as S
from idtrack_reproducibility.experiments.authority_record import symbols as SY
from idtrack_reproducibility.families import common as C

COLUMNS = ["gene_id", "committee_id", "source", "first_date", "last_date", "n_files", "symbol_last"]


def hgnc_links(log=print):
    acc = {}
    files = SY.snapshot_files()
    cdate = SY.current_date()
    files = files + ([(cdate, S.truth_file("homo_sapiens", SY.CURRENT))] if cdate > files[-1][0] else [])
    for d, p in files:
        for hid, r in K.hgnc_set(p).items():
            g = C.base_id(r.get("ensembl_gene_id", ""))
            if not g:
                continue
            k = (g, hid)
            if k in acc:
                a = acc[k]
                acc[k] = (min(a[0], d), max(a[1], d), a[2] + 1, r["symbol"] if d >= a[1] else a[3])
            else:
                acc[k] = (d, d, 1, r["symbol"])
    log(f"hgnc_archive: {len(files)} files, {len(acc):,} links")
    return [dict(gene_id=g, committee_id=h, source="hgnc_archive", first_date=a[0], last_date=a[1], n_files=a[2],
                 symbol_last=a[3]) for (g, h), a in sorted(acc.items())]


def read(org):
    """{gene id: [row]} of the dated links table, or {} where it is not built."""
    p = os.path.join(S.tables_dir(), f"dated_links_{org}.tsv.gz")
    out = collections.defaultdict(list)
    if os.path.exists(p):
        with gzip.open(p, "rt") as fh:
            head = next(fh).rstrip("\n").split("\t")
            for line in fh:
                r = dict(zip(head, line.rstrip("\n").split("\t")))
                r["n_files"] = int(r["n_files"])
                out[r["gene_id"]].append(r)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--organism", required=True, choices=["homo_sapiens", "mus_musculus"])
    a = ap.parse_args(argv)
    log = lambda *x: print(*x, file=sys.stderr, flush=True)  # noqa: E731
    rows = hgnc_links(log) if a.organism == "homo_sapiens" else []
    SY.write_tsv(os.path.join(S.tables_dir(), f"dated_links_{a.organism}.tsv.gz"), COLUMNS, rows)
    log(f"{a.organism}: {len(rows):,} dated links")


if __name__ == "__main__":
    main()
