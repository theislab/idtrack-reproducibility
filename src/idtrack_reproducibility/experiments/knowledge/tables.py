"""The entries of every collection, each with the truth the collection itself writes beside the symbol (nothing of
IDTrack is read).

Usage: python -m idtrack_reproducibility.experiments.knowledge.tables

Writes `tables/entries.tsv.gz`: one row per unit, a (symbol, second identifier) pair of one collection version, with

- `collection`, `symbol` (as the collection writes it), `second` (the identifier written beside it: `NCBI:<GeneID>`,
  `HGNC:<n>` or `list:<symbol>` for a list whose truth is another list), `uniprot` (CellMarker's second vote),
- `date` (the entry's date: the publication it cites, or the collection version's date) and `release_at_date` (the
  latest Ensembl release published on or before it; 48 for a date before 48),
- `truth` (the HGNC id of today the second identifier is carried to; empty when it cannot be), `truth_how` (`current`,
  `merged` through NCBI's gene_history, `discontinued`, `unknown`, `own` for the census, `committee` where the only
  truth is the committee's reading), `uniprot_vote` (`agrees`, `disagrees`, `none`),
- `n_lists` (the sets, cell types or signatures that hold the pair) and `n_rows`.

`tables/memberships.tsv.gz` keeps which lists hold which unit (collection, list, symbol, second).
"""
import collections
import csv
import datetime
import gzip
import io
import os
import zipfile

from idtrack_reproducibility.experiments.knowledge import names as N
from idtrack_reproducibility.experiments.knowledge import paths as P
from idtrack_reproducibility.target import TARGET

COLUMNS = ("collection", "symbol", "second", "uniprot", "date", "release_at_date", "truth", "truth_how",
           "uniprot_vote", "n_lists", "n_rows")
FIRST_RELEASE = 48  # the first human release of IDTrack's graph of human

# Dates of the published signatures (the publications genefu's objects cite; given in the document).
SIGNATURE_DATES = {"pam50": "2009-02-10", "gene70": "2002-01-31", "oncotypedx": "2004-12-30"}
CC_DATE = "2016-04-08"  # the publication of the cell-cycle lists (doi:10.1126/science.aad0501)


def release_dates():
    """{release: date it was public}: Ensembl's archive index (first day of its month), else the human GTF's date plus
    31 days (the files of the data root's family D inputs; for releases 48 to 53, which they do not date, the GTF's
    date in Ensembl's FTP listing kept in the store)."""
    import re

    out = {}
    for line in open(P.d_inputs("ensembl_releases.tsv")).read().splitlines()[1:]:
        r, m = line.split("\t")
        out[int(r)] = datetime.date.fromisoformat(m + "-01")
    for line in open(P.d_inputs("ensembl_gtf_dates.tsv")).read().splitlines()[1:]:
        r, d = line.split("\t")
        if d and int(r) not in out:
            out[int(r)] = datetime.date.fromisoformat(d) + datetime.timedelta(days=31)
    for r in range(FIRST_RELEASE, 54):
        p = P.raw(f"ensembl_ftp_release-{r}_gtf_homo_sapiens.html")
        m = re.search(r'gtf\.gz</a></td><td align="right">(\d{4}-\d\d-\d\d)', open(p).read()) if os.path.exists(p) else None
        if m and r not in out:
            out[r] = datetime.date.fromisoformat(m.group(1)) + datetime.timedelta(days=31)
    return out


def release_at(date, dates):
    if not date:
        return TARGET
    d = datetime.date.fromisoformat(str(date)[:10])
    ok = [r for r, rd in dates.items() if FIRST_RELEASE <= r <= TARGET and rd <= d]
    return max(ok) if ok else FIRST_RELEASE


def _gmt(path):
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        yield f[0], [x for x in f[2:] if x]


def msigdb_pairs(version):
    """[(set, symbol, GeneID)] of one MSigDB version, the symbols and NCBI ids files read in parallel (one set,
    position by position; a set whose two lists differ in length is reported and left out)."""
    sym = dict(_gmt(P.raw(f"msigdb.v{version}.symbols.gmt")))
    ent = dict(_gmt(P.raw(f"msigdb.v{version}.entrez.gmt")))
    out, bad = [], []
    for s, members in sym.items():
        e = ent.get(s)
        if e is None or len(e) != len(members):
            bad.append(s)
            continue
        out += [(s, a, b) for a, b in zip(members, e)]
    return out, bad


def cellmarker_rows():
    with zipfile.ZipFile(P.d_inputs("cellmarker", "all_cell_marker.zip")) as z, z.open("all_cell_marker.txt") as raw:
        fh = io.TextIOWrapper(raw, encoding="utf-8", errors="replace")
        head = fh.readline().rstrip("\n").split("\t")
        ix = {k: head.index(k) for k in head}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(head) or f[ix["species"]] != "Human":
                continue
            yield {k: f[i].strip() for k, i in ix.items()}


def _num(x):
    x = (x or "").strip()
    if not x or x.lower() == "nan":
        return ""
    return x[:-2] if x.endswith(".0") else x


def build():
    hg, nc, dates = N.Hgnc(), N.Ncbi(), release_dates()
    units = collections.OrderedDict()  # key -> row
    os.makedirs(P.tables(), exist_ok=True)
    mfh = gzip.open(P.tables("memberships.tsv.gz"), "wt")
    mfh.write("collection\tlist\tsymbol\tsecond\tdate\n")

    def put(collection, lst, symbol, second, date, truth, how, uniprot="", vote="none"):
        key = (collection, symbol, second, str(date or ""))
        if key not in units:
            units[key] = dict(collection=collection, symbol=symbol, second=second, uniprot=uniprot, date=date or "",
                              release_at_date=release_at(date, dates), truth=truth or "", truth_how=how,
                              uniprot_vote=vote, lists=set(), n_rows=0)
        u = units[key]
        u["lists"].add(lst)
        u["n_rows"] += 1
        mfh.write("\t".join((collection, lst, symbol, second, str(date or ""))) + "\n")

    def by_ncbi(gid):
        g, how = nc.carry(gid)
        h = hg.by_entrez.get(g) if g else None
        if g and not h:
            how = how + "_no_hgnc"
        return h, how

    # the census: every approved symbol of today is its own truth
    for s, h in hg.approved.items():
        put("census_hgnc", "approved", s, h, None, h, "own")
    # the toolkit's cell-cycle lists: the original (2016) and its 2019 update; the update's truth is the gene of the
    # original entry at the same place of the same list
    cc = _seurat_cc()
    for phase, (orig, upd) in cc.items():
        for a, b in zip(orig, upd):
            t, how = hg.authority(a)
            t = next(iter(t)) if len(t) == 1 else None
            put("cc_genes_2016", phase, a, f"list:{a}", CC_DATE, t, "committee" if t else "committee_open")
            put("cc_genes_updated_2019", phase, b, f"list:{a}", "2019-09-13", t, "committee" if t else "committee_open")
    # genefu's signatures and its cohorts' annotation, with their NCBI ids
    gdir = P.tables("genefu")
    for name, f, col in (("pam50", "pam50_map.tsv", "probe"), ("gene70", "sig.gene70.tsv", "NCBI.gene.symbol"),
                         ("oncotypedx", "sig.oncotypedx.tsv", "symbol")):
        for r in csv.DictReader(open(os.path.join(gdir, f)), delimiter="\t"):
            s, e = (r.get(col) or "").strip(), _num(r.get("EntrezGene.ID"))
            if s and e:
                put(f"signature_{name}", name, s, f"NCBI:{e}", SIGNATURE_DATES[name], *by_ncbi(e))
    # CellMarker 2.0: the marker as the paper wrote it, its NCBI id, its UniProt accession, its paper's year
    for r in cellmarker_rows():
        m, e, y, u = r["marker"], _num(r["gene_id"]), _num(r["year"]), r["uniprot_id"]
        if not m or not e:
            continue
        date = f"{y}-06-30" if y else None
        h, how = by_ncbi(e)
        vote = "none"
        if u and u.lower() != "nan":
            hs = hg.by_uniprot.get(u, set())
            vote = "none" if not hs else "agrees" if h in hs else "disagrees"
        put("cellmarker2", f"{r['tissue_type']}|{r['cell_name']}", m, f"NCBI:{e}", date, h, how, u, vote)
    # PanglaoDB: no identifier beside the symbol; the committee's reading of today is all there is
    with gzip.open(P.d_inputs("panglaodb", "PanglaoDB_markers_27_Mar_2020.tsv.gz"), "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if "Hs" in r["species"].split() and r["official gene symbol"].strip():
                s = r["official gene symbol"].strip()
                t, how = hg.authority(s)
                put("panglaodb", r["cell type"], s, "none", "2020-03-27", next(iter(t)) if len(t) == 1 else None,
                    "committee" if len(t) == 1 else "committee_open")
    # MSigDB 6.0 and 2026.2: each set's symbols with the NCBI ids of the same file pair
    for version, date in (("6.0", "2017-04-05"), ("2026.2.Hs", "2026-10-15")):
        pairs, bad = msigdb_pairs(version)
        with open(P.tables(f"msigdb_{version}_sets_left_out.txt"), "w") as fh:
            fh.write("\n".join(bad) + "\n")
        for s, a, e in pairs:
            put(f"msigdb_{version}", s, a, f"NCBI:{e}", date, *by_ncbi(e))
    mfh.close()
    with gzip.open(P.tables("entries.tsv.gz"), "wt") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for u in units.values():
            u["n_lists"] = len(u.pop("lists"))
            fh.write("\t".join(str(u[k]) for k in COLUMNS) + "\n")
    return len(units)


def _seurat_cc():
    """{phase: (original list, updated list)} from the toolkit's shipped objects (tables/seurat_cc.tsv, written by
    seurat_cc.R)."""
    out = collections.defaultdict(lambda: ([], []))
    for r in csv.DictReader(open(P.tables("seurat_cc.tsv")), delimiter="\t"):
        out[r["phase"]][0].append(r["cc_genes"])
        out[r["phase"]][1].append(r["cc_genes_updated_2019"])
    return dict(out)


def main():
    print(build(), "units")


if __name__ == "__main__":
    main()
