"""Revision sets of D3 (a published set is never rewritten: the changed lines under their published qids).

Usage: revise_d3.py --organism <o> --set <new set> [--revision par_shared_names|names_broad] [--dry]

The sets named below are published, for human, as their lines of D's strata (`d3_v1` as `d3_v2`, `d3_r1` and `d3_r2`
as `d3_r3` and `d3_r4`: `families/replace.py`, the record `<families>/d/replaced.tsv`); mouse's are published as made.

- `par_shared_names` (2026-11-20, `d3_r1`; rule `par_shared_names`, decided, built from IDTrack's next version on): a
  marker symbol that the X and Y copies of a pseudoautosomal gene share (`CD99`) names the X gene, the Y copy reported
  apart: the accuracy harness's revision of the same name (`make_queries.rev_par_shared_names`: Ensembl's assembly
  exceptions and GTF places) applied to D3's latest lines (judge `rules`).
- `names_broad` (the corrected judge's `names_broad`, rule `judge_corrections`, judge `78`; the accuracy harness's
  revision of that name and family B's truth read names so): a symbol that other genes carry as a name in another name
  source at the release read (`read_at`) cannot tell those genes from the genes whose GTF name it is, so the genes
  those carriers become at 115 are `broad` (an answer among them is undetermined), or, on a line open within the genes
  that carry it at 115, within them (an answer among them is undetermined, not wrong). The name sources at the release
  read (`other_names`): BioMart's name tables (HGNC, MGI, UniProt gene name, NCBI label, WikiGene), the VGNC symbol and
  the Vega gene name where an archive answers (the harness's `Ctx78.name_genes`), and Ensembl's core cross-references
  of that release in the name databases (`truth_b.NAME_DB`: HGNC, MGI, VGNC, UniProt gene name, NCBI gene, WikiGene,
  Vega gene, clone-based names); synonyms are no names (rule `names_before_synonyms`), the string is read exactly as
  written, and only genes of the release's primary assembly count (copies on patches and haplotypes are rule
  `judge_copies_apart`'s). A carrier becomes at 115 what Ensembl's history walks it to (the broad walk with living
  ids, as the harness's `names_broad` walks it).
"""
import argparse
import collections
import os

from idtrack_reproducibility.families import common as C_
from idtrack_reproducibility.families import lines as L
from idtrack_reproducibility.harness import harness_lib as H
from idtrack_reproducibility.harness import make_queries as M

TARGET = 115  # the release every D3 line is asked to (gen_d3.TARGET)


def other_names(org, R, C):
    """{string: {gene ids}} of the strings genes carry as a name in a name source other than the GTF at R (the module's
    docstring, `names_broad`)."""
    from idtrack_reproducibility.families.b import truth_b as TB
    out = collections.defaultdict(set)
    for grp, col in M.NAME_SOURCES:
        pp = C.bm(R, grp, col)
        if pp:
            for v, gs in pp[1].items():
                out[v] |= gs
    for pp in (C.vgnc(R), C.vega(R)):
        if pp:
            for v, gs in pp[1].items():
                out[v] |= gs
    cx = TB.core_names(org, R)
    if cx is not None:
        for v, gs in cx[0].items():
            out[v] |= gs
    return {v: {C_.base_id(g) for g in gs} for v, gs in out.items()}


def names_broad(org, lines, log=print, tr=None, names_of=None):
    """`names_broad` (the module's docstring) on the latest D3 lines: the revised lines. `genes_at_read` holds the genes
    the truth read the symbol as (the GTF's names at the release read), `read_at` the release it read. `tr` (the
    history: `genes`, `walk_fwd`) and `names_of` (R -> `other_names`) are read from the truth store unless given."""
    todo = collections.defaultdict(list)
    for q in lines:
        if q.get("kind") == "d3_symbol" and not q.get("excluded") and q.get("read_at") is not None and \
                (q.get("expect") or q.get("open_within") is not None):
            todo[q["read_at"]].append(q)
    if not todo:
        return []
    if tr is None:
        from idtrack_reproducibility.families.astar.truth import TruthA
        tr = TruthA(org, TARGET)
    if names_of is None:
        C = M.Ctx78(org, TARGET, truth=tr)
        names_of = lambda R: other_names(org, R, C)  # noqa: E731
    out, walks = [], {}
    for R in sorted(todo):
        names = names_of(R)
        # genes of R's primary assembly: copies on patches and haplotypes are the judge's `judge_copies_apart`, not names
        genes_r = {g for g, row in tr.genes.get(R, {}).items() if row.get("region") in (None, "primary", "core_only")}
        for q in todo[R]:
            others = (names.get(q["id"], set()) & genes_r) - {C_.base_id(g) for g in q.get("genes_at_read") or []}
            add = set()
            for g in sorted(others):
                if (g, R) not in walks:
                    walks[(g, R)] = {C_.base_id(x) for x in (tr.walk_fwd(g, R, TARGET, False, living=True)
                                                              if R < TARGET else {g})}
                add |= walks[(g, R)]
            new = None
            if q.get("expect"):
                base = set(q.get("broad") or q["expect"])
                if add - base:
                    new = dict(q, broad=sorted(base | add))
            elif add - set(q["open_within"]):
                new = dict(q, open_within=sorted(set(q["open_within"]) | add))
            if new is not None:
                new.pop("set", None)
                new["revised_by"] = list(q.get("revised_by") or []) + ["names_broad"]
                new["names_broad_genes"] = sorted(others)
                out.append(new)
        log(f"{org}: release {R}: {len(todo[R])} lines read, {sum(1 for q in out if q['read_at'] == R)} revised")
    return out


def report(org, out, show=3):
    """The revised lines per stratum and what changed (broad or open_within), with a few examples."""
    by = collections.Counter((q["stratum"], "broad" if q.get("expect") else "open_within") for q in out)
    for (st, what), n in sorted(by.items()):
        print(f"  {st:32s} {what:12s} {n}")
    shown = collections.Counter()
    for q in out:
        if shown[q["stratum"]] < show:
            shown[q["stratum"]] += 1
            print("  e.g.", q["qid"], "genes", q.get("genes_at_read"), "expect", q.get("expect"),
                  "others", q["names_broad_genes"], "broad", q.get("broad"), "within", q.get("open_within"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--organism", required=True)
    ap.add_argument("--set", required=True)
    ap.add_argument("--revision", default="par_shared_names", choices=["par_shared_names", "names_broad"])
    ap.add_argument("--dry", action="store_true")
    ap.add_argument("--lines-to", default=None, help="with --dry: the revised lines, for reading before publishing")
    a = ap.parse_args()
    sets = [s for s in L.set_names("d", a.organism) if s.startswith("d3")]
    lines = [dict(q) for q in L.load("d", a.organism, sets)[0] if q["qid"].startswith("d3|")]
    for q in lines:
        q.pop("set", None)
    if a.revision == "names_broad":
        out = names_broad(a.organism, lines)
        report(a.organism, out)
    else:
        out = [r for v in M.rev_par_shared_names(a.organism, lines, M.Ctx78(a.organism, H.ORGANISMS[a.organism][2])).values()
               for r in v]
    if a.dry and a.lines_to:
        import gzip
        import json
        with gzip.open(a.lines_to, "wt") as fo:
            for q in out:
                fo.write(json.dumps(q, sort_keys=True, default=str) + "\n")
    print(f"{a.organism}: {len(out)} lines revised ({a.revision})")
    if out and not a.dry:
        L.publish("d", a.organism, a.set, out, description=f"D3 revision {a.revision} (revise_d3.py docstring)",
                  generator=os.path.abspath(__file__), revises=sets, judge="78" if a.revision == "names_broad" else "rules")
        print("published", a.set)


if __name__ == "__main__":
    main()
