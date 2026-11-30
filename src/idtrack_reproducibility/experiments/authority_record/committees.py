"""Readers of the committees' and NCBI's files, as their makers write them. Nothing here reads IDTrack.

- HGNC (human): the complete set (current, in the truth store, and every dated archive of the experiment's store), the
  withdrawn list (`HGNC_ID`, `STATUS` "Entry Withdrawn" or "Merged/Split", `WITHDRAWN_SYMBOL`, the records it was
  merged into as `HGNC_ID|SYMBOL|STATUS`, several joined by commas);
- MGI (mouse): `MRK_List2.rpt` (current markers), `MRK_List1.rpt` (with the withdrawn ones: status `W`, their current
  accession and symbol), `MRK_ENSEMBL.rpt` (MGI's own Ensembl gene of each marker);
- VGNC (pig, macaques): the gene sets (`vgnc_id`, `symbol`, `prev_symbol`, `ensembl_gene_id`, `ncbi_id`);
- NCBI Gene (each organism's rows, kept by the truth store): `gene_history` (a discontinued gene id and the id that
  replaced it, or `-`, with the date), `gene_info` (the living gene ids), `gene2ensembl`.
"""
import collections
import csv
import gzip
import os
import re

csv.field_size_limit(1 << 30)
HGNC_ID = re.compile(r"^(?:HGNC:)?(\d+)$")


def _open(p):
    return gzip.open(p, "rt", encoding="utf-8", errors="replace") if p.endswith(".gz") else open(p, encoding="utf-8", errors="replace")


def split_multi(v):
    """A field of several values as HGNC writes it (`"A|B"`, quoted or not), as a list."""
    v = (v or "").strip().strip('"')
    return [x for x in v.split("|") if x] if v else []


def hgnc_norm(acc):
    """`HGNC:<n>` of an HGNC accession written with or without its prefix (Ensembl's tables before 2014 write `<n>`)."""
    m = HGNC_ID.match((acc or "").strip())
    return f"HGNC:{m.group(1)}" if m else None


# ---------------------------------------------------------------------------------------------- HGNC

HGNC_KEEP = ("hgnc_id", "symbol", "status", "locus_type", "prev_symbol", "alias_symbol", "date_approved_reserved",
             "date_symbol_changed", "ensembl_gene_id", "entrez_id", "mgd_id")


def hgnc_set(path):
    """{hgnc id: {column: value}} of a complete set (current or a dated archive), the columns of `HGNC_KEEP` that the
    file has; `prev_symbol` and `alias_symbol` as lists."""
    out = {}
    with _open(path) as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        for r in rd:
            hid = hgnc_norm(r.get("hgnc_id"))
            if not hid:
                continue
            d = {k: (r.get(k) or "").strip().strip('"') for k in HGNC_KEEP if k in r}
            d["hgnc_id"] = hid
            d["prev_symbol"] = split_multi(r.get("prev_symbol"))
            d["alias_symbol"] = split_multi(r.get("alias_symbol"))
            out[hid] = d
    return out


def hgnc_withdrawn(path):
    """{hgnc id: dict(status, symbol, merged_into=[(hgnc id, symbol, status)])} of a withdrawn list."""
    out = {}
    with _open(path) as fh:
        rd = csv.reader(fh, delimiter="\t")
        head = next(rd)
        for c in rd:
            if len(c) < 3:
                continue
            hid = hgnc_norm(c[0])
            into = []
            for part in (c[3] if len(c) > 3 else "").split(","):
                f = part.strip().split("|")
                if len(f) >= 2 and hgnc_norm(f[0]):
                    into.append((hgnc_norm(f[0]), f[1], f[2] if len(f) > 2 else ""))
            out[hid] = dict(status=c[1].strip(), symbol=c[2].strip(), merged_into=into)
    del head
    return out


# ---------------------------------------------------------------------------------------------- MGI

def mgi_markers(path):
    """{MGI id: dict(symbol, status, type, synonyms)} of `MRK_List2.rpt` (or the current rows of `MRK_List1.rpt`)."""
    out = {}
    with _open(path) as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        for r in rd:
            acc = (r.get("MGI Accession ID") or "").strip()
            if not acc.startswith("MGI:"):
                continue
            out[acc] = dict(symbol=r["Marker Symbol"].strip(), status=r["Status"].strip(), type=r.get("Marker Type", ""),
                            synonyms=[x for x in (r.get("Marker Synonyms (pipe-separated)") or "").split("|") if x])
    return out


def mgi_withdrawn(path):
    """{withdrawn symbol: [(current MGI id, current symbol)]} of the withdrawn rows of `MRK_List1.rpt` (status W;
    MGI writes no accession of the withdrawn marker itself)."""
    out = collections.defaultdict(list)
    with _open(path) as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        for r in rd:
            if (r.get("Status") or "").strip() != "W":
                continue
            cur = (r.get("Current MGI Accession ID (if withdrawn)") or "").strip()
            sym = (r.get("Current Marker Symbol (if withdrawn)") or "").strip()
            out[r["Marker Symbol"].strip()].append((cur, sym))
    return dict(out)


def mgi_ensembl(path):
    """{MGI id: Ensembl gene id} of `MRK_ENSEMBL.rpt` (column 6; no header)."""
    out = {}
    with _open(path) as fh:
        for line in fh:
            c = line.rstrip("\n").split("\t")
            if len(c) > 5 and c[0].startswith("MGI:") and c[5].startswith("ENS"):
                out[c[0]] = c[5].strip()
    return out


# ---------------------------------------------------------------------------------------------- VGNC

def vgnc_set(path):
    out = {}
    with _open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out[r["vgnc_id"]] = dict(symbol=r["symbol"], status=r.get("status", ""), prev_symbol=split_multi(r.get("prev_symbol")),
                                     ensembl_gene_id=(r.get("ensembl_gene_id") or "").strip(), ncbi_id=(r.get("ncbi_id") or "").strip(),
                                     date_symbol_changed=r.get("date_symbol_changed", ""))
    return out


# ---------------------------------------------------------------------------------------------- NCBI

def ncbi_history(path):
    """[(discontinued id, replaced by id or None, discontinued symbol, date yyyymmdd)] of `gene_history`."""
    out = []
    with _open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) >= 5:
                out.append((c[2], None if c[1] == "-" else c[1], c[3], c[4]))
    return out


def ncbi_info(path):
    """{gene id: dict(symbol, authority symbol, type, ensembl ids from dbXrefs, committee id from dbXrefs)}."""
    out = {}
    with _open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 11:
                continue
            xr = c[5].split("|") if c[5] != "-" else []
            ens = sorted({x.split(":", 1)[1] for x in xr if x.startswith("Ensembl:")})
            com = sorted({x.split(":", 1)[1] for x in xr if x.startswith(("HGNC:", "MGI:", "VGNC:"))})
            out[c[1]] = dict(symbol=c[2], authority_symbol=c[10], type=c[9], ensembl=ens, committee=com)
    return out


def ncbi_gene2ensembl(path):
    """{NCBI gene id: {Ensembl gene ids}} of `gene2ensembl`."""
    out = collections.defaultdict(set)
    with _open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            c = line.split("\t", 3)
            if len(c) >= 3:
                out[c[1]].add(c[2])
    return dict(out)


def exists(p):
    return p and os.path.exists(p)
