"""The named cases, judged by the truth tables and by IDTrack's stored answers.

Usage: python -m idtrack_reproducibility.experiments.authority_record.cases --organism homo_sapiens --label <version>
       (writes `results/cases_<organism>.md` and its sealed twin `results/cases_<organism>_sealed.md`; IDTrack's
       answers are those of `answers/retired_<organism>_idtrack-<version>`)

The step reads IDTrack's answers, so a case lies in the published file only where every unit it names is of a half
that is not held out (`fold.held_out`): a named symbol's committee identifiers, its NCBI genes' units
(`lines.ncbi_unit`) and, for each of its Ensembl gene ids, the id's unit and the committee identifiers of both
readings; the same for a chosen id. Every other case lies whole, with
IDTrack's answers, in the sealed twin, unpublished until the fold is opened.

Two sets of cases:

- **Named before any rule** (`NAMED`): the cases the proposals told from IDTrack's reading alone; they are reported as
  seen before, never as chosen.
- **Chosen by a rule** stated before looking: for each class of retired named ids on the reference assembly (reading
  `a`: `ensembl_silent` created later at the place, `ensembl_silent` coexisting duplicate, `disagree`), the first three
  protein-coding ids by the order (latest last release first, then gene id).

For each symbol: what HGNC's dated files say it named and when (`symbol_periods`), the current and withdrawn records
that hold it, NCBI's dated table (the gene ids that held it as their symbol, with dates), the Ensembl gene ids whose
display it was (table (c)), and the answers stored for them.
"""
import argparse
import collections
import os

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.authority_record import store as S
from idtrack_reproducibility.experiments.authority_record.lines import ncbi_unit, read_gz

NAMED = {"homo_sapiens": ["MYH16", "NAA38", "LSM8", "TAF9", "AK6", "ADORA3", "TMIGD3", "MIR1302-10", "HIST1H4A", "H4C1"]}
RULE_CLASSES = [("ensembl_silent", "00", "silent, the committee's gene created later"),
                ("ensembl_silent", "11", "silent, a coexisting duplicate"), ("disagree", None, "the record and the committee disagree")]


def held(unit, org):
    """Whether a unit named (a committee identifier or `NCBIGene:<id>`) is of a half held out (empty: names none)."""
    return bool(unit) and FO.held_out(FO.fold(unit), org)


def named_held(r, org):
    """Whether a row of `ensembl_ids` names a unit of a half held out: its own (`fold`) or either reading's."""
    return FO.held_out(r["fold"], org) or held(r["a_id"], org) or held(r["d_id"], org)


def symbol_record(sym, periods, ncbi):
    out = []
    for r in periods.get(sym, []):
        out.append(f"HGNC `{r['strength']}`: {r['committee_id']} from {r['valid_from'] or '?'} to {r['valid_to'] or '?'}"
                   f"{' (ends by ' + r['ends_by'] + ')' if r['ends_by'] else ''}; today {r['status_today']} "
                   f"{r['symbol_today']} {r['ensembl_today']}")
    for r in ncbi.get(sym, []):
        out.append(f"NCBI ({r['kind']}): gene {r['ncbi_gene_id']} from {r['first_date']} to {r['last_date']}")
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--organism", default="homo_sapiens")
    ap.add_argument("--label", required=True, help="IDTrack's version whose stored answers are read (e.g. 0.1.3)")
    a = ap.parse_args(argv)
    org = a.organism
    periods = collections.defaultdict(list)
    p = os.path.join(S.tables_dir(), f"symbol_periods_{org}.tsv.gz")
    if os.path.exists(p):
        for r in read_gz(p):
            periods[r["symbol"]].append(r)
    ncbi = collections.defaultdict(list)
    for r in read_gz(os.path.join(S.tables_dir(), f"ncbi_symbols_{org}.tsv.gz")):
        if r["kind"] == "symbol":
            ncbi[r["symbol"]].append(r)
    fate = {r["ncbi_gene_id"]: r for r in read_gz(os.path.join(S.tables_dir(), f"ncbi_fate_{org}.tsv.gz"))}
    ids = list(read_gz(os.path.join(S.tables_dir(), f"ensembl_ids_{org}.tsv.gz")))
    by_label = collections.defaultdict(list)
    for r in ids:
        for lab in {r["a_label"], r["d_label"]} - {""}:
            by_label[lab].append(r)
    answers = collections.defaultdict(dict)
    ap_ = os.path.join(S.exp_dir(), "answers", f"retired_{org}_idtrack-{a.label}.tsv.gz")
    if os.path.exists(ap_):
        for r in read_gz(ap_):
            answers[r["qid"]][r["route"]] = r

    def answer(r):
        q = answers.get(f"R:{r['gene_id']}", {})
        return "; ".join(f"{k}: {v['targets'] or 'none'}" for k, v in sorted(q.items()))

    pub, twin = [f"# Named cases ({org})\n"], [f"# Named cases ({org}): the cases of the halves held out\n"]
    for out in (pub, twin):
        out.append("## Named before any rule (seen before; told by IDTrack's reading in the proposals)\n")
    for sym in NAMED.get(org, []):
        units = [r["committee_id"] for r in periods.get(sym, [])]
        units += [ncbi_unit(r["ncbi_gene_id"], fate.get(r["ncbi_gene_id"], {})) for r in ncbi.get(sym, [])]
        rows = by_label.get(sym, [])
        out = twin if any(held(u, org) for u in units) or any(named_held(r, org) for r in rows) else pub
        out.append(f"### {sym}\n")
        for x in symbol_record(sym, periods, ncbi):
            out.append(f"- {x}")
        for r in rows:
            ans = answer(r)
            out.append(f"- Ensembl {r['gene_id']} ({r['first_release']} to {r['last_release']}, {r['biotype_at_last']}, "
                       f"retired {r['retired']}): attached {r['a_id']} -> {r['a_gene'] or '-'} ({r['a_cls']}); dated "
                       f"{r['d_id'] or '-'} -> {r['d_gene'] or '-'} ({r['d_cls']}); record {r['record_tier']}: "
                       f"{r['record_walk'] or r['record_tx_genes'] or 'nothing'}; coexist {r['a_coexist']}{r['a_coexist_named']}; "
                       f"place {r['a_place'] or '-'}; fold {r['fold']}; {ans}")
        out.append("")
    for out in (pub, twin):
        out.append("## Chosen by the rule (first three protein-coding ids per class, latest last release first, then "
                   "id)\n")
    ret = [r for r in ids if r["retired"] == "1" and r["reference_at_last"] == "1" and r["biotype_at_last"] == "protein_coding"]
    for cls, co, name in RULE_CLASSES:
        pick = [r for r in ret if r["a_cls"] == cls and (co is None or r["a_coexist"] + r["a_coexist_named"] == co)
                and (co != "00" or r["a_place"] == "overlaps")]
        pick.sort(key=lambda r: (-int(r["last_release"]), r["gene_id"]))
        for out in (pub, twin):
            out.append(f"### {name}: {len(pick):,} protein-coding ids\n")
        for rank, r in enumerate(pick[:3], 1):
            ans = answer(r)
            out = twin if named_held(r, org) else pub
            out.append(f"{rank}. {r['a_label']} {r['gene_id']} (last {r['last_release']}, {r['assembly_at_last']}): "
                       f"{r['a_id']} -> {r['a_gene']} (first listed {r['a_gene_first']}, {r['a_gene_biotype_target']}); record "
                       f"{r['record_tier']}: {r['record_walk'] or r['record_tx_genes'] or 'nothing'}; place {r['a_place']}; "
                       f"fold {r['fold']}; {ans}")
        for out in (pub, twin):
            out.append("")
    os.makedirs(S.results_dir(), exist_ok=True)
    for name, out in (("", pub), ("_sealed", twin)):
        p = os.path.join(S.results_dir(), f"cases_{org}{name}.md")
        with open(p + ".tmp", "w") as fh:
            fh.write("\n".join(out) + "\n")
        os.replace(p + ".tmp", p)
        print(p)


if __name__ == "__main__":
    main()
