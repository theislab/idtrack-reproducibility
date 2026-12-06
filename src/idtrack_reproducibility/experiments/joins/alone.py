"""Experiment `joins`, part A: the swap counted from the two lists alone, for every pair of releases R1 < R2 of one
organism (docs/experiments/joins.md). No tool and no answer of IDTrack is read: the count rests on the two releases'
gene lists and, for the symbols of the named pairs, on Ensembl's own history (the truth's record), so its files are
independent of IDTrack by declaration (its step reads no answer of the package and waits for none).

Usage: python -m idtrack_reproducibility.experiments.joins.alone --organism <o> [--target <release>]

**Lists** as in `pairs.py`: a release's genes on the primary assembly (`all`), or those the vendor filter keeps
(`vendor`), each written as the gene id without version and the gene's name.

**The count**: the names written in both lists under disjoint sets of gene ids (`on_other_ids` of `shared_names`),
split by whether an older id is still in the newer list with another name (`old_id_present_other_name`), with none
(`old_id_present_unnamed`) or absent from it (`old_id_absent`); by the name's class (history.name_class, `names`) and
the older gene's biotype (`gene_set`).

**The symbols** of the pairs among `pairs.NAMED_RELEASES` (every such name is listed, on every half: no row holds an
answer of IDTrack): the ids of each list, the old ids still listed and their names there, what the record says of the
old ids (`record_says`: `right` where the gene-level record, else the transcript- and translation-level record,
carries an old id to a gene of the newer list that holds the name; `wrong` where it carries it elsewhere;
`no_record`), and the fold of the name's lineage unit (`fold`).

Writes `experiments/joins/<organism>/`: `lists_alone.tsv.gz`, `lists_alone_symbols.tsv.gz`. Within a pair, the rows
follow the gene sets, the classes and the symbols in sorted order, and no gzip header holds a time: two runs on the
same data write the same bytes.
"""
import argparse
import collections
import os

from idtrack_reproducibility.experiments.joins import pairs as PA
from idtrack_reproducibility.experiments.record import history as HI

ALONE_COLS = ["organism", "r1", "r2", "releases_apart", "years_apart", "assembly_change", "list", "gene_set", "names",
              "shared_names", "on_other_ids", "old_id_present_other_name", "old_id_present_unnamed", "old_id_absent"]
ALONE_SYM_COLS = ["organism", "r1", "r2", "list", "symbol", "name_class", "group", "ids_r1", "ids_r2", "old_id_in_r2",
                  "names_of_old_id_in_r2", "record_says", "fold"]


def count(P, r1, r2, cont):
    """(the counts' rows, the symbols' rows) of one pair; `cont` is `Pairs.conts(r1)` where the pair is among the
    named releases (only the symbols' `record_says` reads it)."""
    h = P.h
    A, B = P.lists[r1], P.lists[r2]
    dist_y = round((h.dates[r2][0] - h.dates[r1][0]).days / 365.25, 2) if r1 in h.dates and r2 in h.dates else ""
    asm_change = int(h.assembly.get(r1) != h.assembly.get(r2))
    named = r1 in PA.NAMED_RELEASES and r2 in PA.NAMED_RELEASES
    alone, alone_syms = [], []
    for which in ("all", "vendor"):
        LA, LB = A.of(which), B.of(which)
        nameA = PA.by_string(LA, lambda x: A.name[x])
        nameB = PA.by_string(LB, lambda x: B.name[x])
        ac = collections.Counter()
        for s in sorted(set(nameA) & set(nameB)):
            ia, ib = nameA[s], nameB[s]
            if ia & ib:
                kind = None
            else:
                present = [x for x in ia if x in LB]
                if any(B.name[x] for x in present):
                    kind = "old_id_present_other_name"
                elif present:
                    kind = "old_id_present_unnamed"
                else:
                    kind = "old_id_absent"
            nc = HI.name_class(s)
            pc = any(h.genes[r1][x]["gene_biotype"] == "protein_coding" for x in ia)
            for gs in (("all", "protein_coding") if pc else ("all",)):
                for names in ("all", nc):
                    ac[(gs, names, "shared_names")] += 1
                    if kind:
                        ac[(gs, names, "on_other_ids")] += 1
                        ac[(gs, names, kind)] += 1
            if kind and named:
                present = sorted(x for x in ia if x in LB)
                says = set()
                for x in ia:
                    cx = cont.get(x)
                    right = ({x} & B.all) if cx is None else (cx[r2][0] or cx[r2][1])
                    says.add("right" if ib & right else ("wrong" if right else "no_record"))
                alone_syms.append(dict(
                    organism=h.org, r1=r1, r2=r2, list=which, symbol=s, name_class=nc,
                    group=",".join(sorted({HI.biotype_group(h.genes[r1][x]["gene_biotype"]) for x in ia})),
                    ids_r1=";".join(sorted(ia)), ids_r2=";".join(sorted(ib)), old_id_in_r2=";".join(present),
                    names_of_old_id_in_r2=";".join(B.name[x] or "-" for x in present),
                    record_says=",".join(sorted(says)), fold=h.fold(min(ia))))
        for gs, names in sorted({(k[0], k[1]) for k in ac}):
            alone.append(dict(organism=h.org, r1=r1, r2=r2, releases_apart=r2 - r1, years_apart=dist_y,
                              assembly_change=asm_change, list=which, gene_set=gs, names=names,
                              **{c: ac[(gs, names, c)] for c in ALONE_COLS[9:]}))
    return alone, alone_syms


def run(h, log=print):
    """Every pair of releases below the target and to it, into `experiments/joins/<organism>/` (module docstring)."""
    d = HI.out_dir("joins", h.org)
    P = PA.Pairs(h, None, None, None)
    names = ("lists_alone.tsv.gz", "lists_alone_symbols.tsv.gz")
    fa, fs = (PA.gz_text(os.path.join(d, n + ".tmp")) for n in names)
    for f, cols in ((fa, ALONE_COLS), (fs, ALONE_SYM_COLS)):
        f.write("\t".join(cols) + "\n")
    n_pairs = 0
    for r1 in h.rels:
        if r1 >= h.T:
            continue
        cont = P.conts(r1) if r1 in PA.NAMED_RELEASES else {}
        for r2 in h.rels:
            if r2 <= r1:
                continue
            alone, syms = count(P, r1, r2, cont)
            for f, cols, rr in ((fa, ALONE_COLS, alone), (fs, ALONE_SYM_COLS, syms)):
                for r in rr:
                    f.write("\t".join("" if r[c] is None else str(r[c]) for c in cols) + "\n")
            n_pairs += 1
        log(f"joins lists alone {h.org} r1={r1}: done, {n_pairs} pairs")
    for f in (fa, fs):
        f.close()
    for name in names:
        os.replace(os.path.join(d, name + ".tmp"), os.path.join(d, name))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--organism", required=True)
    ap.add_argument("--target", type=int, default=HI.TARGET)
    a = ap.parse_args(argv)
    run(HI.History(a.organism, a.target))


if __name__ == "__main__":
    main()
