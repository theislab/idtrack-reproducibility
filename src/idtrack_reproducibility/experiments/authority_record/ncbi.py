"""Truth table (b): what NCBI's own history says became of an NCBI gene id. Nothing here reads IDTrack.

Usage: python -m idtrack_reproducibility.experiments.authority_record.ncbi --organism <o>
       (writes `tables/ncbi_fate_<organism>.tsv.gz`)

Population: every NCBI gene id of the organism that NCBI's current table lists (`gene_info`), that its history lists as
discontinued (`gene_history`), or that a dated package of NCBI's table listed (`tables/ncbi_symbols_<o>.tsv.gz`, where
built), each file of the truth store holding the organism's rows. Fates: `alive` (listed today); `replaced` (NCBI's
history replaced it, followed through every later replacement to an id listed today: `current_id`); `discontinued`
(the history ends in no gene, `-`, or in an id not listed today); `unrecorded` (listed at a date, neither listed today
nor in the history). For the gene today: its symbol, its committee identifier (NCBI's cross-reference to HGNC or MGI),
the Ensembl gene ids NCBI gives it (`gene_info` dbXrefs) and the committee's own Ensembl gene for that identifier (the
committee's current file).
"""
import argparse
import gzip
import os
import sys

from idtrack_reproducibility.experiments.authority_record import committees as K
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.authority_record import store as S
from idtrack_reproducibility.experiments.authority_record import symbols as SY

FILES = {"homo_sapiens": ("ncbi/gene_history.tsv.gz", "ncbi/Homo_sapiens.gene_info.gz"),
         "mus_musculus": ("ncbi/gene_history.tsv.gz", "ncbi/Mus_musculus.gene_info.gz")}
COLUMNS = ["ncbi_gene_id", "fold", "fate", "current_id", "steps", "discontinued_date", "discontinued_symbol",
           "symbol_today", "committee_id_today", "ensembl_ncbi_today", "ensembl_committee_today", "seen_first",
           "seen_last"]


def fates(history, alive):
    """{gene id: (fate, current id or "", steps, date, symbol)} by following NCBI's history (`ncbi_history` rows)."""
    nxt = {old: (new, sym, date) for old, new, sym, date in history}
    out = {g: ("alive", g, 0, "", "") for g in alive}
    for old, (new, sym, date) in nxt.items():
        if old in alive:
            continue
        cur, steps, seen = new, 1, {old}
        while cur and cur not in alive and cur in nxt and cur not in seen:
            seen.add(cur)
            cur, steps = nxt[cur][0], steps + 1
        if cur and cur in alive:
            out[old] = ("replaced", cur, steps, date, sym)
        else:
            out[old] = ("discontinued", "", steps, date, sym)
    return out


def committee_gene(org):
    """{committee id: its Ensembl gene by the committee's current file}."""
    if org == "homo_sapiens":
        return {h: r.get("ensembl_gene_id", "") for h, r in K.hgnc_set(S.truth_file(org, "hgnc/hgnc_complete_set.txt")).items()}
    return K.mgi_ensembl(S.truth_file(org, "mgi/MRK_ENSEMBL.rpt"))


def seen_ids(org):
    """{gene id: (first date, last date)} of the dated packages (table `ncbi_symbols`), or {}."""
    p = os.path.join(S.tables_dir(), f"ncbi_symbols_{org}.tsv.gz")
    out = {}
    if os.path.exists(p):
        with gzip.open(p, "rt") as fh:
            head = next(fh).rstrip("\n").split("\t")
            for line in fh:
                r = dict(zip(head, line.rstrip("\n").split("\t")))
                g = r["ncbi_gene_id"]
                a = out.get(g)
                out[g] = (r["first_date"], r["last_date"]) if a is None else (min(a[0], r["first_date"]), max(a[1], r["last_date"]))
    return out


def build(org):
    fh_, fi = (S.truth_file(org, p) for p in FILES[org])
    info = K.ncbi_info(fi)
    hist = K.ncbi_history(fh_)
    f = fates(hist, set(info))
    seen = seen_ids(org)
    cg = committee_gene(org)
    rows = []
    for g in sorted(set(f) | set(seen), key=lambda x: int(x) if x.isdigit() else 0):
        fate, cur, steps, date, sym = f.get(g, ("unrecorded", "", 0, "", ""))
        today = info.get(cur, {}) if cur else {}
        com = today.get("committee", [])
        com = [c if c.startswith(("HGNC:", "MGI:")) else f"HGNC:{c}" if c.isdigit() else c for c in com]
        rows.append(dict(ncbi_gene_id=g, fold=FO.fold_or_none(com[0]) if com else "none", fate=fate, current_id=cur, steps=steps,
                         discontinued_date=date, discontinued_symbol=sym, symbol_today=today.get("symbol", ""),
                         committee_id_today=",".join(com), ensembl_ncbi_today=",".join(today.get("ensembl", [])),
                         ensembl_committee_today=",".join(sorted({cg.get(c, "") for c in com} - {""})),
                         seen_first=seen.get(g, ("", ""))[0], seen_last=seen.get(g, ("", ""))[1]))
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--organism", required=True, choices=sorted(FILES))
    a = ap.parse_args(argv)
    S.record_inputs([(a.organism, p) for p in FILES[a.organism]], f"ncbi_{a.organism}")
    rows = build(a.organism)
    SY.write_tsv(os.path.join(S.tables_dir(), f"ncbi_fate_{a.organism}.tsv.gz"), COLUMNS, rows)
    print(f"{a.organism}: {len(rows):,} NCBI gene ids", file=sys.stderr)


if __name__ == "__main__":
    main()
