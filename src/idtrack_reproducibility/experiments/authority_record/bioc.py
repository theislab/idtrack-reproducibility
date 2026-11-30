"""NCBI Gene's symbols at dates, from Bioconductor's packages of NCBI's table (`org.Hs.eg.db`, `org.Mm.eg.db`).

Usage: python -m idtrack_reproducibility.experiments.authority_record.bioc --organism <o>
       (writes `tables/ncbi_symbols_<organism>.tsv.gz`)

NCBI keeps no dated copies of its gene table; Bioconductor has packaged it at each of its releases since 2007 (the
store's `raw/bioc/`), each package stating the date of NCBI's files it was made from (`metadata.EGSOURCEDATE`). From
each package: every NCBI gene id with its symbol (`gene_info.symbol`, NCBI's symbol: the committee's where the
committee has named the gene) and its aliases (`alias.alias_symbol`). One row per (symbol, NCBI gene id, kind): the
first and last date at which a package gives it, and how many do. The packages' Ensembl tables are not read: they are
made from Ensembl's own files (`metadata.ENSOURCENAME`). A row is a run of consecutive packages that list the triple
(`first_date`, `last_date`, `ends_by`: the date of the next package, which does not list it); the dates of the packages
are written beside (`tables/ncbi_packages_<organism>.tsv`).

Each package's database is extracted, read and removed in turn, in a folder of its own under the experiment's
`work/` (a rebuildable copy of part of the stored archive, which is never touched).
"""
import argparse
import datetime
import os
import re
import sqlite3
import sys
import tarfile

from idtrack_reproducibility.experiments.authority_record import store as S
from idtrack_reproducibility.experiments.authority_record import symbols as SY

PKG = {"homo_sapiens": "org.Hs.eg.db", "mus_musculus": "org.Mm.eg.db"}
MONTHS = {m: i for i, m in enumerate(["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"], 1)}
COLUMNS = ["symbol", "ncbi_gene_id", "kind", "first_date", "last_date", "n_packages", "package_first", "package_last",
           "ends_by"]


def source_date(v):
    """`2007-Aug23` (the packages' form) as `2007-08-23`."""
    m = re.match(r"^(\d{4})-([A-Z][a-z]{2})(\d{1,2})$", v.strip())
    if not m:
        raise ValueError(f"EGSOURCEDATE {v!r}")
    return datetime.date(int(m.group(1)), MONTHS[m.group(2)], int(m.group(3))).isoformat()


def packages(org):
    """[(package file name, path)] of the organism's stored packages."""
    pk = PKG[org]
    out = []
    for url, p in S.stored("bioc").items():
        leaf = url.rsplit("/", 1)[-1]
        if leaf.startswith(pk + "_") and leaf.endswith(".tar.gz"):
            out.append((leaf, p))
    return sorted(out)


def database(leaf, path, folder):
    """The package's SQLite database extracted into `folder` (its member read as data, never run); the caller removes
    it when read (a rebuildable copy of part of the stored archive)."""
    out = os.path.join(folder, leaf.replace(".tar.gz", ".sqlite"))
    with tarfile.open(path) as t:
        mem = [m for m in t.getmembers() if m.isfile() and m.name.endswith(".sqlite")]
        if len(mem) != 1:
            raise SystemExit(f"{leaf}: {len(mem)} databases")
        src = t.extractfile(mem[0])
        with open(out, "xb") as fh:
            while True:
                b = src.read(1 << 22)
                if not b:
                    break
                fh.write(b)
    return out


def read_package(db):
    """(source date, {(symbol, gene id, kind)}) of one package's database."""
    c = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    meta = dict(c.execute("select name, value from metadata").fetchall())
    date = source_date(meta["EGSOURCEDATE"])
    k = "_id" if "_id" in {r[1] for r in c.execute("pragma table_info(genes)")} else "id"  # `id` before 2008's schema 1.0
    rows = {(s, g, "symbol") for g, s in c.execute(f"select g.gene_id, i.symbol from genes g join gene_info i on g.{k} = i.{k}") if s}
    rows |= {(s, g, "alias") for g, s in c.execute(f"select g.gene_id, a.alias_symbol from genes g join alias a on g.{k} = a.{k}") if s}
    c.close()
    return date, rows


def build(org, log=print):
    """Runs of consecutive packages in which a (symbol, NCBI gene id, kind) is listed: [row of COLUMNS]."""
    pk = packages(org)
    if not pk:
        raise SystemExit("no Bioconductor package in the store: run `fetch bioc`")
    pk.sort(key=lambda lp: tuple(int(x) for x in re.findall(r"\d+", lp[0].rsplit("_", 1)[1])))  # by version
    folder = os.path.join(S.exp_dir(), "work", f"bioc_{org}_{os.getpid()}")
    os.makedirs(folder, exist_ok=False)
    out, open_, dates = [], {}, []
    try:
        for leaf, path in pk:
            db = database(leaf, path, folder)
            try:
                date, rows = read_package(db)
            finally:
                os.unlink(db)  # the extracted copy only; the stored archive stays
            if dates and date < dates[-1][0]:
                raise SystemExit(f"{leaf}: NCBI's date {date} before the previous package's {dates[-1][0]}")
            dates.append((date, leaf))
            for key in list(open_):
                if key not in rows:
                    f, l, n, pf, pl = open_.pop(key)
                    out.append(dict(symbol=key[0], ncbi_gene_id=key[1], kind=key[2], first_date=f, last_date=l,
                                    n_packages=n, package_first=pf, package_last=pl, ends_by=date))
            for key in rows:
                if key in open_:
                    f, l, n, pf, pl = open_[key]
                    open_[key] = (f, date, n + 1, pf, leaf)
                else:
                    open_[key] = (date, date, 1, leaf, leaf)
            log(f"{leaf}: NCBI's files of {date}, {len(rows):,} rows")
    finally:
        os.rmdir(folder)
    for key, (f, l, n, pf, pl) in open_.items():
        out.append(dict(symbol=key[0], ncbi_gene_id=key[1], kind=key[2], first_date=f, last_date=l, n_packages=n,
                        package_first=pf, package_last=pl, ends_by=""))
    out.sort(key=lambda r: (r["symbol"], r["first_date"], r["ncbi_gene_id"], r["kind"]))
    return out, dates


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--organism", required=True, choices=sorted(PKG))
    a = ap.parse_args(argv)
    log = lambda *x: print(*x, file=sys.stderr, flush=True)  # noqa: E731
    rows, dates = build(a.organism, log)
    SY.write_tsv(os.path.join(S.tables_dir(), f"ncbi_symbols_{a.organism}.tsv.gz"), COLUMNS, rows)
    SY.write_tsv(os.path.join(S.tables_dir(), f"ncbi_packages_{a.organism}.tsv"), ["date", "package"],
                 [dict(date=d, package=p) for d, p in dates])
    log(f"{a.organism}: {len(rows):,} rows")


if __name__ == "__main__":
    main()
