"""The first results, from the truth tables alone (no answer of IDTrack): both halves of the fold.

Usage: python -m idtrack_reproducibility.experiments.authority_record.measure --organism <o>
       (writes `results/measure_<organism>.md` and the tables `results/<what>_<organism>.tsv`)

1. **Retired named ids** (table (c)), on the reference assembly, for each reading (`d`: the committee's own dated
   files; `a`: Ensembl's display attachment): the two-by-two over every retired id the reading names, Ensembl's record
   (a successor at the gene level, only at the transcript or translation level, none) against the committee (its gene
   alive at the target, or the committee's other classes, each a row); within "no recorded successor, the committee's
   gene alive": coexisting duplicates (`coexist_named`: the committee's gene was listed and displayed the same
   committee id at the retired id's last release), coexisting under another name, and a gene id created later; the
   place of the committee's gene against the retired id's; by assembly of the last release and whether the next release
   changed the assembly; the biotypes old against new. Ids last listed on a haplotype or a patch are counted apart.
   Shares with a bootstrap over committee identifiers. The control: ids alive at the target, where the committee should
   name the id itself.
2. **Agreement of the two readings** where both name a retired id.
3. **Symbols over time** (table (a) and NCBI's dated table): HGNC's events between consecutive archived files by
   year; renames by the year of `date_symbol_changed` in the current file (each record's latest change only, a lower
   bound); NCBI's renames and reassignments between consecutive packages by year; the reassigned symbols (the
   supplementary table, written as `results/reassigned_<organism>.tsv`).
4. **NCBI's fates** (table (b)).
"""
import argparse
import collections
import os
import sys

from idtrack_reproducibility.experiments.authority_record import stats as ST
from idtrack_reproducibility.experiments.authority_record import store as S
from idtrack_reproducibility.experiments.authority_record import symbols as SY
from idtrack_reproducibility.experiments.authority_record.lines import read_gz, read_tsv

ALIVE = ("agree", "disagree", "ensembl_silent")
COMMITTEE_ROWS = ["alive", "alive, merged record", "committee_withdrawn", "committee_merged", "committee_absent", "committee_no_ensembl",
                  "committee_dead_id"]
TIERS = ["gene", "transcript", "none"]


def committee_row(cls, status=""):
    if cls in ALIVE:
        return "alive, merged record" if status == "merged" else "alive"
    return cls


class Out:
    def __init__(self):
        self.lines = []

    def __call__(self, *x):
        self.lines.append(" ".join(str(v) for v in x))

    def table(self, head, rows):
        self.lines.append("| " + " | ".join(head) + " |")
        self.lines.append("| " + " | ".join("---" for _ in head) + " |")
        for r in rows:
            self.lines.append("| " + " | ".join(str(v) for v in r) + " |")
        self.lines.append("")


def retired(org, out, tsv):
    rows = list(read_gz(os.path.join(S.tables_dir(), f"ensembl_ids_{org}.tsv.gz")))
    ret = [r for r in rows if r["retired"] == "1"]
    out(f"## 1. Retired named ids ({org})\n")
    out(f"Rows of table (c): {len(rows):,}; retired (not listed at the target): {len(ret):,}, of which on the "
        f"reference assembly at their last release {sum(r['reference_at_last'] == '1' for r in ret):,} and on a haplotype or patch "
        f"{sum(r['reference_at_last'] == '0' for r in ret):,} (counted apart below).\n")
    for p, name in (("d", "the committee's own dated files"), ("a", "Ensembl's display attachment")):
        for ref, where in (("1", "reference assembly"), ("0", "haplotypes and patches")):
            x = [r for r in ret if r["reference_at_last"] == ref and r[f"{p}_cls"] != "no_reading"]
            out(f"### Reading `{p}` ({name}), {where}: {len(x):,} retired ids\n")
            if not x:
                out("No id.\n")
                continue
            c = collections.Counter((committee_row(r[f"{p}_cls"], r[f"{p}_status"]), r["record_tier"]) for r in x)
            body = []
            for cr in COMMITTEE_ROWS:
                vals = [c[(cr, t)] for t in TIERS]
                if sum(vals):
                    body.append([cr] + [f"{v:,}" for v in vals] + [f"{sum(vals):,}"])
            body.append(["all"] + [f"{sum(c[(cr, t)] for cr in COMMITTEE_ROWS):,}" for t in TIERS] + [f"{len(x):,}"])
            out.table(["committee \\ Ensembl's record", "gene-level successor", "transcript or translation only",
                       "none", "all"], body)
            for cr in COMMITTEE_ROWS:
                for t in TIERS:
                    tsv.append(dict(organism=org, reading=p, reference=ref, committee=cr, record=t, n=c[(cr, t)]))
            if ref != "1":
                continue
            silent = [r for r in x if r[f"{p}_cls"] == "ensembl_silent"]
            n = len(x)
            est = ST.cluster_boot(x, lambda r: r[f"{p}_id"], lambda r: float(r[f"{p}_cls"] == "ensembl_silent"))
            out(f"No recorded successor at any level while the committee's gene is alive: {ST.fmt_share(len(silent), n)}; "
                f"bootstrap over committee identifiers {100 * est[1]:.1f} to {100 * est[2]:.1f} %." if est and est[1] is not None else "")
            out(f"Recorded successor at the gene level: {sum(r['record_tier'] == 'gene' for r in x):,}; only at the "
                f"transcript or translation level: {sum(r['record_tier'] == 'transcript' for r in x):,}; none: "
                f"{sum(r['record_tier'] == 'none' for r in x):,}.\n")
            if not silent:
                continue
            co = collections.Counter(r[f"{p}_coexist"] + r[f"{p}_coexist_named"] for r in silent)
            out(f"Of the {len(silent):,} silent ids: coexisting duplicates (the committee's gene listed and named the same "
                f"at the last release) {ST.fmt_share(co['11'], len(silent))}; the committee's gene listed then under "
                f"another name {ST.fmt_share(co['10'], len(silent))}; the committee's gene an id created later "
                f"{ST.fmt_share(co['00'], len(silent))}.\n")
            pl = collections.Counter((r[f"{p}_coexist"] + r[f"{p}_coexist_named"], r[f"{p}_place"]) for r in silent)
            out.table(["silent ids", "overlaps the retired id's place", "elsewhere",
                       "no place at the target's assembly"],
                      [[lab] + [f"{pl[(k, v)]:,}" for v in ("overlaps", "elsewhere", "unmapped")]
                       for k, lab in (("11", "coexisting duplicate"), ("10", "coexisting, other name"), ("00", "created later"))])
            new = [r for r in silent if r[f"{p}_coexist"] == "0"]
            new_here = [r for r in new if r[f"{p}_place"] == "overlaps"]
            out(f"Not a duplicate, the committee's gene created later at the retired id's place: "
                f"{ST.fmt_share(len(new_here), len(x))} of all retired ids this reading names; its gene first listed at "
                f"the next release for {sum(int(r[p + '_gene_first'] or 0) == int(r['last_release']) + 1 for r in new_here):,}.\n")
            era = collections.Counter((r["assembly_at_last"], r["across_assembly"]) for r in x)
            era_s = collections.Counter((r["assembly_at_last"], r["across_assembly"]) for r in silent)
            era_n = collections.Counter((r["assembly_at_last"], r["across_assembly"]) for r in new_here)
            out.table(["assembly at the last release", "next release on another assembly", "retired ids", "silent",
                       "silent, created later at the place"],
                      [[a, "yes" if b == "1" else "no", f"{era[(a, b)]:,}", f"{era_s[(a, b)]:,}", f"{era_n[(a, b)]:,}"]
                       for a, b in sorted(era)])
            bt = collections.Counter((r["biotype_at_last"], r[f"{p}_gene_biotype_target"]) for r in silent)
            out("Biotypes of the silent ids, old (at the last release) against new (the committee's gene at the "
                "target), the twelve most counted pairs:\n")
            out.table(["old biotype", "new biotype", "ids"], [[a, b, f"{v:,}"] for (a, b), v in bt.most_common(12)])
    # control
    for p in ("d", "a"):
        al = [r for r in rows if r["retired"] == "0" and r["reference_at_last"] == "1" and r[f"{p}_cls"] != "no_reading"]
        if al:
            c = collections.Counter(r[f"{p}_cls"] for r in al)
            out(f"Control, reading `{p}`: of {len(al):,} ids alive at the target on the reference assembly, the "
                f"committee names the id itself for {ST.fmt_share(c['alive_same'], len(al))}; another gene alive at the target for "
                f"{c['alive_other']:,}; " + ", ".join(f"{k} {v:,}" for k, v in sorted(c.items()) if k not in ("alive_same", "alive_other")) + ".\n")
    both = [r for r in ret if r["reference_at_last"] == "1" and r["d_cls"] != "no_reading" and r["a_cls"] != "no_reading"]
    out(f"## 2. Agreement of the two readings ({org})\n")
    if both:
        same_id = sum(r["d_id"] == r["a_id"] for r in both)
        same_gene = sum(r["d_gene"] == r["a_gene"] for r in both)
        out(f"Retired ids on the reference assembly that both readings name: {len(both):,}; the same committee "
            f"identifier {ST.fmt_share(same_id, len(both))}; the same committee gene today {ST.fmt_share(same_gene, len(both))}.\n")
    else:
        out("No retired id is named by both readings (the committee keeps no dated file for this organism).\n")


def symbols_human(out, tsv):
    out("## 3. Symbols over time (human)\n")
    ev = list(read_gz(os.path.join(S.tables_dir(), "symbol_events_homo_sapiens.tsv.gz")))
    c = collections.Counter((e["date"][:4], e["kind"]) for e in ev)
    kinds = ["renamed", "withdrawn", "merged", "reassigned", "new"]
    years = sorted({y for y, _ in c})
    out("HGNC's events between consecutive archived complete sets (the year of the later file; the archive begins "
        "2020-07-01):\n")
    out.table(["year"] + kinds, [[y] + [f"{c[(y, k)]:,}" for k in kinds] for y in years])
    for y in years:
        for k in kinds:
            tsv.append(dict(organism="homo_sapiens", source="hgnc_archive", year=y, kind=k, n=c[(y, k)]))
    from idtrack_reproducibility.experiments.authority_record import committees as K
    cur = K.hgnc_set(S.truth_file("homo_sapiens", SY.CURRENT))
    yc = collections.Counter(r["date_symbol_changed"][:4] for r in cur.values() if r.get("date_symbol_changed"))
    out("Approved records by the year of their latest symbol change (`date_symbol_changed` of the current file: one "
        "change per record, earlier changes of the same record not counted):\n")
    out.table(["year", "records"], [[y, f"{v:,}"] for y, v in sorted(yc.items())])
    for y, v in yc.items():
        tsv.append(dict(organism="homo_sapiens", source="hgnc_current_latest_change", year=y, kind="renamed", n=v))


def ncbi_changes(org, out, tsv):
    """Renames (a gene id's symbol changed) and reassignments (a symbol moved to another NCBI gene id that NCBI's history
    does not join to the first) between consecutive packages, by the year of the later package."""
    runs = [r for r in read_gz(os.path.join(S.tables_dir(), f"ncbi_symbols_{org}.tsv.gz")) if r["kind"] == "symbol"]
    fate = {r["ncbi_gene_id"]: r for r in read_gz(os.path.join(S.tables_dir(), f"ncbi_fate_{org}.tsv.gz"))}
    by_gene = collections.defaultdict(list)
    by_sym = collections.defaultdict(list)
    for r in runs:
        by_gene[r["ncbi_gene_id"]].append(r)
        by_sym[r["symbol"]].append(r)
    c = collections.Counter()
    for g, rs in by_gene.items():
        rs.sort(key=lambda r: r["first_date"])
        for a, b in zip(rs, rs[1:]):
            if a["symbol"] != b["symbol"]:
                c[(b["first_date"][:4], "renamed")] += 1
    reas = []

    def today(g):
        f = fate.get(g, {})
        return f.get("current_id") or ""
    for s, rs in by_sym.items():
        rs.sort(key=lambda r: r["first_date"])
        for a, b in zip(rs, rs[1:]):
            if a["ncbi_gene_id"] == b["ncbi_gene_id"]:
                continue
            if b["first_date"] <= a["last_date"]:
                c[(b["first_date"][:4], "shared")] += 1  # two NCBI genes hold the symbol in one package: not a move
                continue
            ta, tb = today(a["ncbi_gene_id"]), today(b["ncbi_gene_id"])
            if ta and ta == tb:
                continue  # NCBI's history joins the two ids: one gene under a new id
            c[(b["first_date"][:4], "reassigned")] += 1
            fa, fb = fate.get(a["ncbi_gene_id"], {}), fate.get(b["ncbi_gene_id"], {})
            reas.append(dict(symbol=s, evidence="ncbi_bioc", old_id=f"NCBIGene:{a['ncbi_gene_id']}", old_from=a["first_date"],
                             old_to=a["last_date"], old_status_today=fa.get("fate", ""), old_symbol_today=fa.get("symbol_today", ""),
                             old_ensembl_today=fa.get("ensembl_committee_today") or fa.get("ensembl_ncbi_today", ""),
                             new_id=f"NCBIGene:{b['ncbi_gene_id']}", new_from=b["first_date"], new_status_today=fb.get("fate", ""),
                             new_symbol_today=fb.get("symbol_today", ""),
                             new_ensembl_today=fb.get("ensembl_committee_today") or fb.get("ensembl_ncbi_today", "")))
    years = sorted({y for y, _ in c})
    out(f"NCBI's table as packaged ({org}): between consecutive packages, by the year of the later one: a gene id's "
        f"symbol changed (renamed), a symbol held by another gene id that NCBI's history does not join to the first "
        f"(reassigned):\n")
    out("(`shared`: a symbol that two NCBI gene ids hold in the same package, counted where the second begins.)\n")
    out.table(["year", "renamed", "reassigned", "shared"], [[y, f"{c[(y, 'renamed')]:,}", f"{c[(y, 'reassigned')]:,}",
                                                           f"{c[(y, 'shared')]:,}"] for y in years])
    for y in years:
        for k in ("renamed", "reassigned", "shared"):
            tsv.append(dict(organism=org, source="ncbi_bioc", year=y, kind=k, n=c[(y, k)]))
    return reas


def ncbi_fates(org, out):
    rows = list(read_gz(os.path.join(S.tables_dir(), f"ncbi_fate_{org}.tsv.gz")))
    seen = [r for r in rows if r["seen_first"]]
    c = collections.Counter(r["fate"] for r in seen)
    out(f"## 4. NCBI's fates ({org})\n")
    out(f"NCBI gene ids listed by at least one dated package: {len(seen):,}: alive today {c['alive']:,}, replaced "
        f"{c['replaced']:,}, discontinued {c['discontinued']:,}, unrecorded {c['unrecorded']:,}. Replaced ids whose current "
        f"gene has a committee identifier: {sum(1 for r in seen if r['fate'] == 'replaced' and r['committee_id_today']):,}.\n")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--organism", required=True, choices=["homo_sapiens", "mus_musculus"])
    a = ap.parse_args(argv)
    out, t1, t3 = Out(), [], []
    out(f"# First results of the truth tables ({a.organism})\n")
    out("Both halves of the fold: these counts use no answer of IDTrack.\n")
    retired(a.organism, out, t1)
    reas = []
    if a.organism == "homo_sapiens":
        symbols_human(out, t3)
        reas = list(read_tsv(os.path.join(S.tables_dir(), "reassigned_homo_sapiens.tsv")))
        cnt = collections.Counter(r["evidence"] for r in reas)
        out("Reassigned symbols by HGNC's files: " + ", ".join(f"{k} {v:,}" for k, v in sorted(cnt.items())) + ".\n")
    else:
        out("## 3. Symbols over time (mouse)\n")
        out("MGI keeps no dated archive of its markers (its reports index in the store); its current files date nothing.\n")
    nre = ncbi_changes(a.organism, out, t3)
    reas += nre
    ncbi_fates(a.organism, out)
    os.makedirs(S.results_dir(), exist_ok=True)
    SY.write_tsv(os.path.join(S.results_dir(), f"retired_2x2_{a.organism}.tsv"),
                 ["organism", "reading", "reference", "committee", "record", "n"], t1)
    SY.write_tsv(os.path.join(S.results_dir(), f"symbol_changes_{a.organism}.tsv"), ["organism", "source", "year", "kind", "n"], t3)
    cols = ["symbol", "evidence", "old_id", "old_from", "old_to", "old_status", "old_status_today", "old_symbol_today",
            "old_ensembl_today", "new_id", "new_from", "new_status_today", "new_symbol_today", "new_ensembl_today"]
    SY.write_tsv(os.path.join(S.results_dir(), f"reassigned_{a.organism}.tsv"), cols, reas)
    with open(os.path.join(S.results_dir(), f"measure_{a.organism}.md"), "w") as fh:
        fh.write("\n".join(out.lines) + "\n")
    print(os.path.join(S.results_dir(), f"measure_{a.organism}.md"), file=sys.stderr)


if __name__ == "__main__":
    main()
