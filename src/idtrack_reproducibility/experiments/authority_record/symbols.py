"""Truth table (a): what a symbol named at a date, by the committee's own dated files, and that gene's Ensembl id today.
Nothing here reads IDTrack.

Usage: python -m idtrack_reproducibility.experiments.authority_record.symbols
       (writes `tables/symbol_periods_homo_sapiens.tsv.gz`, `tables/symbol_events_homo_sapiens.tsv.gz`,
       `tables/reassigned_homo_sapiens.tsv`, `tables/symbol_periods_mus_musculus.tsv.gz`)

**Human, dated** (`strength = archive`): HGNC's complete set at every archived date (the experiment's store, 2020-07-01
onward; one file per distinct content) and the current set of the truth store (dated by its fetch). A **period** is a
run of consecutive snapshots in which a symbol is the approved symbol of one HGNC id: `(symbol, hgnc id, first seen,
last seen, next snapshot)`; the symbol named that id at every date from `first_seen` to `last_seen`, and at no date
from the next snapshot on if `next_snapshot` is set. Between `last_seen` and `next_snapshot` the record cannot say.

**Human, before the archive** (weaker, reported apart): the current set's `date_symbol_changed` (else
`date_approved_reserved`) dates the start of each current symbol (`strength = current_since`: the symbol named the id
from that date); a previous symbol (`prev_symbol`) named the id at some date before `date_symbol_changed` that the file
does not give (`strength = previous_undated`); a withdrawn record's symbol named it at some date before its
withdrawal (`strength = withdrawn_undated`).

**A symbol at a date D** (`named_at`): `approved` (one id had it as its approved symbol at the last snapshot on or
before D), `previous` (no id had it approved there, exactly one listed it among its previous symbols), `alias` (only
as an alias of exactly one id), `several` (as previous or alias symbol of several ids), `not_named` (in no field of
that snapshot), and, for D before the first snapshot, `current_since` where the current set dates the symbol's start
on or before D, else `cannot_decide` (the authority cannot decide at that date: a counted class).

**Events between consecutive snapshots** (`symbol_events`): `renamed` (an id's approved symbol changed), `withdrawn`
and `merged` (an id left the set; the withdrawn list of the later date says which), `new` (an id entered), and
`reassigned` (a symbol approved for one id at a snapshot is approved for another id at a later one: the paper's "same
name, different gene").

**Reassigned symbols** (`reassigned_homo_sapiens.tsv`, the supplementary table): every symbol that names two HGNC ids
at two dates, from three sources, each named in `evidence`: `archive` (both periods dated), `current_vs_previous` (the
current set's approved symbol of one id is a previous symbol of another), `current_vs_withdrawn` (the symbol of a
withdrawn record is now another id's approved symbol: a withdrawn symbol reused); with both ids, their symbols and
genes today and the dates each source gives.

**Mouse** (`strength = undated`): MGI publishes no dated archive of its markers (its reports index, kept in the store):
the current markers (`MRK_List2.rpt`), the withdrawn symbols with their current marker (`MRK_List1.rpt`) and the
synonyms give what a symbol names now, with no date; every date is `cannot_decide` for the dated question.
"""
import argparse
import bisect
import collections
import datetime
import gzip
import os
import re
import sys

from idtrack_reproducibility.experiments.authority_record import committees as K
from idtrack_reproducibility.experiments.authority_record import store as S

SNAP = re.compile(r"hgnc_complete_set_(\d{4}-\d{2}-\d{2})\.(txt|tsv)$")
WD = re.compile(r"withdrawn_(\d{4}-\d{2}-\d{2})\.(txt|tsv)$")
CURRENT = "hgnc/hgnc_complete_set.txt"
CURRENT_WD = "hgnc/withdrawn.txt"


def current_date():
    """The date the truth store fetched HGNC's current set (its `SOURCES.tsv` line)."""
    p = S.truth_file("homo_sapiens", "SOURCES.tsv")
    with open(p) as fh:
        for line in fh:
            c = line.rstrip("\n").split("\t")
            if c and c[0] == CURRENT:
                return c[-1][:10]
    raise SystemExit(f"{CURRENT} has no line in {p}")


def snapshot_files():
    """[(date, path)] of the stored complete sets, one per date (where a date has two distinct files, `.txt` first)."""
    by = {}
    for url, p in S.stored("hgnc").items():
        m = SNAP.search(url)
        if m:
            d = m.group(1)
            if d not in by or m.group(2) == "txt":
                by[d] = p
    return sorted(by.items())


def withdrawn_files():
    by = {}
    for url, p in S.stored("hgnc").items():
        m = WD.search(url)
        if m and (m.group(1) not in by or m.group(2) == "txt"):
            by[m.group(1)] = p
    return sorted(by.items())


class Snap:
    """One snapshot: approved symbol -> id, id -> (symbol, Ensembl gene, previous symbols, aliases)."""

    def __init__(self, date, rows):
        self.date = date
        self.ids = {}
        self.approved = {}
        self.prev = collections.defaultdict(set)
        self.alias = collections.defaultdict(set)
        for hid, r in rows.items():
            if r.get("status", "Approved") not in ("Approved", ""):
                continue
            self.ids[hid] = (r["symbol"], r.get("ensembl_gene_id", ""))
            self.approved[r["symbol"]] = hid
            for p in r["prev_symbol"]:
                self.prev[p].add(hid)
            for a in r["alias_symbol"]:
                self.alias[a].add(hid)

    def named(self, sym):
        """(class, {ids}) of a symbol in this snapshot (module docstring)."""
        if sym in self.approved:
            return "approved", {self.approved[sym]}
        p = self.prev.get(sym, set())
        if len(p) == 1:
            return "previous", set(p)
        a = self.alias.get(sym, set())
        if not p and len(a) == 1:
            return "alias", set(a)
        if p or a:
            return "several", p | a
        return "not_named", set()


def periods(snaps):
    """[(symbol, id, first, last, next or "")]: runs of consecutive snapshots where the symbol is the id's approved
    symbol."""
    out, open_ = [], {}
    for i, s in enumerate(snaps):
        cur = {(sym, hid) for sym, hid in s.approved.items()}
        for key in list(open_):
            if key not in cur:
                first, last = open_.pop(key)
                out.append((key[0], key[1], first, last, s.date))
        for key in cur:
            if key in open_:
                open_[key] = (open_[key][0], s.date)
            else:
                open_[key] = (s.date, s.date)
    for key, (first, last) in open_.items():
        out.append((key[0], key[1], first, last, ""))
    return sorted(out)


def events(snaps, wds):
    """[(date of the later snapshot, previous date, kind, symbol, id, other symbol, other id)] between consecutive
    snapshots (module docstring); `wds` {date: withdrawn list} says withdrawn or merged."""
    out = []
    wd_dates = sorted(wds)
    ever = {}  # symbol -> the id it was last approved for
    for a, b in zip(snaps, snaps[1:]):
        for sym, hid in a.approved.items():
            ever[sym] = hid
        i = bisect.bisect_left(wd_dates, b.date)
        wd = wds[wd_dates[min(i, len(wd_dates) - 1)]] if wd_dates else {}
        for hid, (sym, _) in a.ids.items():
            if hid in b.ids:
                nsym = b.ids[hid][0]
                if nsym != sym:
                    out.append((b.date, a.date, "renamed", sym, hid, nsym, hid))
            else:
                w = wd.get(hid)
                if w and w["status"].startswith("Merged"):
                    into = ";".join(f"{i}|{s_}" for i, s_, _ in w["merged_into"])
                    out.append((b.date, a.date, "merged", sym, hid, into, ""))
                else:
                    out.append((b.date, a.date, "withdrawn", sym, hid, "", ""))
        for hid, (sym, _) in b.ids.items():
            if hid not in a.ids:
                out.append((b.date, a.date, "new", sym, hid, "", ""))
            old = ever.get(sym)
            if old and old != hid:
                out.append((b.date, a.date, "reassigned", sym, old, sym, hid))
    return out


def build_human(log=print):
    files = snapshot_files()
    if not files:
        raise SystemExit("no HGNC archive in the store: run the fetch step")
    cdate = current_date()
    snaps = []
    for d, p in files:
        snaps.append(Snap(d, K.hgnc_set(p)))
    cur_rows = K.hgnc_set(S.truth_file("homo_sapiens", CURRENT))
    if cdate > snaps[-1].date:
        snaps.append(Snap(cdate, cur_rows))
    log(f"human: {len(snaps)} snapshots {snaps[0].date} to {snaps[-1].date}")
    wds = {d: K.hgnc_withdrawn(p) for d, p in withdrawn_files()}
    wds[cdate] = K.hgnc_withdrawn(S.truth_file("homo_sapiens", CURRENT_WD))
    return snaps, cur_rows, wds, cdate


def reassigned(snaps, cur_rows, wd_now, per):
    """The supplementary table's rows (module docstring, "Reassigned symbols")."""
    rows = []
    by_sym = collections.defaultdict(list)
    for sym, hid, first, last, nxt in per:
        by_sym[sym].append((first, last, nxt, hid))
    for sym, ps in by_sym.items():
        ids = {p[3] for p in ps}
        if len(ids) > 1:
            ps.sort()
            for x, y in zip(ps, ps[1:]):
                if x[3] != y[3]:
                    rows.append(dict(symbol=sym, evidence="archive", old_id=x[3], old_from=x[0], old_to=x[1], new_id=y[3],
                                     new_from=y[0]))
    prev_of = collections.defaultdict(set)
    for hid, r in cur_rows.items():
        for p in r["prev_symbol"]:
            prev_of[p].add(hid)
    for hid, r in cur_rows.items():
        sym = r["symbol"]
        start = r.get("date_symbol_changed") or r.get("date_approved_reserved", "")
        for oid in sorted(prev_of.get(sym, set()) - {hid}):
            o = cur_rows[oid]
            rows.append(dict(symbol=sym, evidence="current_vs_previous", old_id=oid, old_from="",
                             old_to=o.get("date_symbol_changed", ""), new_id=hid, new_from=start))
    wd_sym = collections.defaultdict(set)
    for wid, w in wd_now.items():
        wd_sym[w["symbol"]].add(wid)
    for hid, r in cur_rows.items():
        sym = r["symbol"]
        start = r.get("date_symbol_changed") or r.get("date_approved_reserved", "")
        for wid in sorted(wd_sym.get(sym, set())):
            rows.append(dict(symbol=sym, evidence="current_vs_withdrawn", old_id=wid, old_from="", old_to="",
                             new_id=hid, new_from=start, old_status=wd_now[wid]["status"]))
    return rows


def write_tsv(path, cols, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    op = gzip.open if path.endswith(".gz") else open
    tmp = path + ".tmp"
    with op(tmp, "wt") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join("" if r.get(c) is None else str(r.get(c)) for c in cols) + "\n")
    os.replace(tmp, path)


def gene_today(cur_rows, wd_now, hid):
    """(status today, symbol today, Ensembl gene today) of an HGNC id by the current set."""
    if hid in cur_rows:
        r = cur_rows[hid]
        return "approved", r["symbol"], r.get("ensembl_gene_id", "")
    w = wd_now.get(hid)
    if w:
        st = "merged" if w["status"].startswith("Merged") else "withdrawn"
        into = [i for i, _, _ in w["merged_into"]]
        genes = sorted({cur_rows[i].get("ensembl_gene_id", "") for i in into if i in cur_rows} - {""})
        return st, ";".join(f"{i}|{s}" for i, s, _ in w["merged_into"]), ",".join(genes)
    return "absent", "", ""


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.parse_args(argv)
    log = lambda *x: print(*x, file=sys.stderr, flush=True)  # noqa: E731
    S.record_inputs([("homo_sapiens", CURRENT), ("homo_sapiens", CURRENT_WD), ("mus_musculus", "mgi/MRK_List1.rpt"),
                     ("mus_musculus", "mgi/MRK_List2.rpt"), ("mus_musculus", "mgi/MRK_ENSEMBL.rpt")])
    snaps, cur_rows, wds, cdate = build_human(log)
    wd_now = wds[cdate]
    per = periods(snaps)
    rows = []
    for sym, hid, first, last, nxt in per:
        st, s_now, g = gene_today(cur_rows, wd_now, hid)
        rows.append(dict(symbol=sym, committee_id=hid, strength="archive", valid_from=first, valid_to=last, ends_by=nxt,
                         status_today=st, symbol_today=s_now, ensembl_today=g))
    first_date = snaps[0].date
    for hid, r in cur_rows.items():
        start = r.get("date_symbol_changed") or r.get("date_approved_reserved", "")
        if start and start < first_date:
            rows.append(dict(symbol=r["symbol"], committee_id=hid, strength="current_since", valid_from=start,
                             valid_to=first_date, ends_by="", status_today="approved", symbol_today=r["symbol"],
                             ensembl_today=r.get("ensembl_gene_id", "")))
        for p in r["prev_symbol"]:
            rows.append(dict(symbol=p, committee_id=hid, strength="previous_undated", valid_from="",
                             valid_to=r.get("date_symbol_changed", ""), ends_by="", status_today="approved",
                             symbol_today=r["symbol"], ensembl_today=r.get("ensembl_gene_id", "")))
    for wid, w in wd_now.items():
        st, s_now, g = gene_today(cur_rows, wd_now, wid)
        rows.append(dict(symbol=w["symbol"], committee_id=wid, strength="withdrawn_undated", valid_from="", valid_to="",
                         ends_by="", status_today=st, symbol_today=s_now, ensembl_today=g))
    cols = ["symbol", "committee_id", "strength", "valid_from", "valid_to", "ends_by", "status_today", "symbol_today",
            "ensembl_today"]
    write_tsv(os.path.join(S.tables_dir(), "symbol_periods_homo_sapiens.tsv.gz"), cols, rows)
    ev = events(snaps, wds)
    write_tsv(os.path.join(S.tables_dir(), "symbol_events_homo_sapiens.tsv.gz"),
              ["date", "previous_date", "kind", "symbol", "committee_id", "other", "other_id"],
              [dict(zip(["date", "previous_date", "kind", "symbol", "committee_id", "other", "other_id"], e)) for e in ev])
    ra = reassigned(snaps, cur_rows, wd_now, per)
    for r in ra:
        for side in ("old", "new"):
            st, s_now, g = gene_today(cur_rows, wd_now, r[f"{side}_id"])
            r[f"{side}_status_today"], r[f"{side}_symbol_today"], r[f"{side}_ensembl_today"] = st, s_now, g
    write_tsv(os.path.join(S.tables_dir(), "reassigned_homo_sapiens.tsv"),
              ["symbol", "evidence", "old_id", "old_from", "old_to", "old_status", "old_status_today", "old_symbol_today",
               "old_ensembl_today", "new_id", "new_from", "new_status_today", "new_symbol_today", "new_ensembl_today"], ra)
    log(f"human: {len(per):,} dated periods, {len(rows):,} rows, {len(ev):,} events, {len(ra):,} reassignment rows")
    # mouse: undated
    f1, f2, fe = (S.truth_file("mus_musculus", p) for p in ("mgi/MRK_List1.rpt", "mgi/MRK_List2.rpt", "mgi/MRK_ENSEMBL.rpt"))
    cur, wd, ens = K.mgi_markers(f2), K.mgi_withdrawn(f1), K.mgi_ensembl(fe)
    mrows = []
    for mid, m in cur.items():
        mrows.append(dict(symbol=m["symbol"], committee_id=mid, strength="undated_current", status_today="approved",
                          symbol_today=m["symbol"], ensembl_today=ens.get(mid, "")))
        for syn in m["synonyms"]:
            mrows.append(dict(symbol=syn, committee_id=mid, strength="undated_synonym", status_today="approved",
                              symbol_today=m["symbol"], ensembl_today=ens.get(mid, "")))
    for sym, into in wd.items():
        for cid, csym in into:
            mrows.append(dict(symbol=sym, committee_id=cid or "", strength="undated_withdrawn",
                              status_today="merged" if cid else "withdrawn", symbol_today=csym,
                              ensembl_today=ens.get(cid, "") if cid else ""))
    write_tsv(os.path.join(S.tables_dir(), "symbol_periods_mus_musculus.tsv.gz"), cols, mrows)
    log(f"mouse: {len(mrows):,} undated rows")


def release_dates():
    """{release: first day of its month} of Ensembl's release months (IDTrack's table of Ensembl's dates, the package
    file `idtrack/default_config/ensembl_release_dates.json` is not read: the benchmark keeps no copy, so the months
    are read from the documentation's `release_dates.csv` of the IDTrack checkout named by `IDTRACK_CLONE`)."""
    import csv
    clone = os.environ.get("IDTRACK_CLONE")
    if not clone:
        raise SystemExit("IDTRACK_CLONE: the IDTrack checkout whose docs/release_dates.csv dates Ensembl's releases")
    months = {m: i for i, m in enumerate(["January", "February", "March", "April", "May", "June", "July", "August",
                                          "September", "October", "November", "December"], 1)}
    out = {}
    with open(os.path.join(clone, "docs", "release_dates.csv")) as fh:
        for r in csv.DictReader(fh):
            mo, yr = r["published"].split()
            out[int(r["release"])] = datetime.date(int(yr), months[mo], 1).isoformat()
    return out


def release_at(date, rd):
    """The latest release published in or before the month of `date` (yyyy-mm-dd)."""
    ym = date[:7]
    ok = [r for r, d in rd.items() if d[:7] <= ym]
    return max(ok) if ok else None


if __name__ == "__main__":
    main()
