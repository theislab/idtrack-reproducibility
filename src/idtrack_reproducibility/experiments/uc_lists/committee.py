"""The committees' tables as a symbol updater (HGNC for human, MGI for mouse), and HGNC's dated record (truth T2).

The updater, as the committees' own checkers and the usual scripts apply it: a symbol that is an approved symbol is kept;
else a previous symbol of exactly one approved entry becomes that entry's symbol; else an alias of exactly one approved
entry; else a withdrawn symbol that the committee merged into exactly one entry becomes that entry's symbol; else none.
The entry's own Ensembl gene id (HGNC's `ensembl_gene_id`; MGI's MRK_ENSEMBL report) is the committee's answer.

Files (read only): HGNC's complete set and withdrawn list of the truth store (`<truth>/homo_sapiens/hgnc/`), HGNC's
dated complete sets of the authority store (`<experiments>/authority_record/raw/`, by their SOURCES.tsv), MGI's
MRK_List1 and MRK_ENSEMBL reports (`<truth>/mus_musculus/mgi/`).
"""
import collections
import csv
import os
import re

from idtrack_reproducibility import rawfile


class Updater:
    """`update(symbol)` -> (current symbol or '', committee id or '', how), `ensembl(committee id)` -> gene id or ''."""

    def __init__(self):
        self.approved = {}
        self.prev = collections.defaultdict(set)
        self.alias = collections.defaultdict(set)
        self.withdrawn = {}
        self.ens = {}
        self.symbol_of = {}

    def update(self, s):
        if s in self.approved:
            return s, self.approved[s], "approved"
        for table, how in ((self.prev, "previous"), (self.alias, "alias")):
            ids = table.get(s)
            if ids and len(ids) == 1:
                cid = next(iter(ids))
                return self.symbol_of[cid], cid, how
            if ids:
                return "", "", f"{how}_several"
        cid = self.withdrawn.get(s)
        if cid:
            return self.symbol_of.get(cid, ""), cid, "withdrawn_merged"
        return "", "", "none"

    def ensembl(self, cid):
        return self.ens.get(cid, "")


def _split(v, sep="|"):
    return [x.strip().strip('"') for x in v.split(sep) if x.strip().strip('"')] if v else []


def hgnc(path_complete, path_withdrawn=None):
    u = Updater()
    with open(path_complete, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("status", "Approved") != "Approved":
                continue
            cid, s = r["hgnc_id"], r["symbol"]
            u.approved[s] = cid
            u.symbol_of[cid] = s
            u.ens[cid] = r.get("ensembl_gene_id", "") or ""
            for p in _split(r.get("prev_symbol", "")):
                u.prev[p].add(cid)
            for a in _split(r.get("alias_symbol", "")):
                u.alias[a].add(cid)
    if path_withdrawn and os.path.exists(path_withdrawn):
        with open(path_withdrawn, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r.get("STATUS") != "Merged/Split":
                    continue
                into = re.findall(r"(HGNC:\d+)\|[^,]*?\|Approved", r.get("MERGED_INTO_REPORT(S) (i.e HGNC_ID|SYMBOL|STATUS)", ""))
                if len(set(into)) == 1 and r["WITHDRAWN_SYMBOL"] not in u.approved:
                    u.withdrawn[r["WITHDRAWN_SYMBOL"]] = into[0]
    return u


def mgi(path_list1, path_ensembl):
    u = Updater()
    current_of = {}
    with open(path_list1, newline="", encoding="utf-8", errors="replace") as fh:
        rd = csv.reader(fh, delimiter="\t")
        head = next(rd)
        ix = {c: i for i, c in enumerate(head)}
        rows = list(rd)
    for f in rows:
        if len(f) < len(head) or f[ix["Marker Type"]] != "Gene":
            continue
        s, st = f[ix["Marker Symbol"]], f[ix["Status"]]
        if st == "O":
            cid = f[ix["MGI Accession ID"]]
            u.approved[s] = cid
            u.symbol_of[cid] = s
            for a in _split(f[ix["Marker Synonyms (pipe-separated)"]]):
                u.alias[a].add(cid)
        elif st == "W":
            cur = f[ix["Current MGI Accession ID (if withdrawn)"]]
            if cur and "|" not in cur:
                current_of[s] = cur
    for s, cid in current_of.items():
        if s not in u.approved and cid in u.symbol_of:
            u.withdrawn[s] = cid
    with open(path_ensembl, newline="", encoding="utf-8", errors="replace") as fh:
        for f in csv.reader(fh, delimiter="\t"):
            if len(f) > 5 and f[5].startswith("ENSMUSG"):
                u.ens[f[0]] = f[5]
    return u


def current(truth, organism):
    if organism == "homo_sapiens":
        d = os.path.join(truth, "homo_sapiens", "hgnc")
        return hgnc(os.path.join(d, "hgnc_complete_set.txt"), os.path.join(d, "withdrawn.txt"))
    d = os.path.join(truth, "mus_musculus", "mgi")
    return mgi(os.path.join(d, "MRK_List1.rpt"), os.path.join(d, "MRK_ENSEMBL.rpt"))


def hgnc_archives(authority_raw):
    """[(date, path)] of HGNC's dated complete sets in the authority store, by date."""
    out = []
    for r in rawfile.table_rows(os.path.join(authority_raw, "SOURCES.tsv"))[1]:  # a row cut short is left out
        m = re.search(r"hgnc_complete_set_(\d{4}-\d{2}-\d{2})\.txt$", r["what"])
        if m and r["http_status"] == "200" and os.path.exists(os.path.join(authority_raw, r["file"])):
            out.append((m.group(1), os.path.join(authority_raw, r["file"])))
    return sorted(set(out))


def archive_at(archives, date):
    """The last dated set on or before `date` (ISO), else the first one: (its date, its path, 'before'|'after')."""
    before = [a for a in archives if a[0] <= date]
    if before:
        return before[-1] + ("before",)
    return archives[0] + ("after",)
