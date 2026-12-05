"""Experiment `record`, part (a): the fate at the target release of every gene id and every symbol of every earlier
release (docs/experiments/record.md, "Fates").

Usage: python -m idtrack_reproducibility.experiments.record.fates --organism <o> [--target <release>]

**Ids.** The cohort of release R is every gene of R's GTF (both regions; headline counts on the primary assembly, the
pseudoautosomal copies and the other regions as rows of their own: history.History.region_class). Fates (ID_CLASSES):
`same` (the id is in the target's GTF), `replaced_one_to_one`, `replaced_merged` (the one successor is also reached by
another id of the cohort), `replaced_split` (two or more successors) by the gene-level record, `replaced_by_transcript_record`
(no gene-level successor, but the record of the gene's transcripts or translations carries them to a gene of the
target: history.TierTwo), and `no_recorded_successor` after both tiers, split by place (`place`: a primary gene of the
target at the id's place on its strand, none, or undecided where no chain joins the assemblies).

**Symbols.** The names (not unnamed) of the primary genes of R. G = the genes named s at R, W = their continuations at
the target by the gene-level record and, where that has none, the transcript-level record, N = the primary genes named s
at the target. Fates (SYMBOL_CLASSES): `same_gene` (s names only continuations), `renamed` (the gene stayed, s names
nothing today: a symbol join only loses it), `reassigned` (s names one other gene today: a symbol join joins two genes),
`shared_today` (s names two or more genes today, not only continuations), `no_successor_name_free`, and where the gene
has no recorded successor but s names a gene today, by place: `..._same_place`, `..._elsewhere`, `..._place_undecided`;
`held_by_several_at_start` (s named two or more genes at R; counted apart).

Writes `experiments/record/<organism>/`: `fates_summary.tsv` (counts with Wilson intervals per cohort release, unit,
stratum and class), `fates_ids.tsv.gz` and `fates_symbols.tsv.gz` (one line per id and per symbol of every cohort, with
the lineage's `fold`), `retired_gene_there_biotypes.tsv` (the old biotype group against the groups of the genes at the
place, for the ids without a recorded successor).
"""
import argparse
import collections
import os

from idtrack_reproducibility.experiments.record import history as HI
from idtrack_reproducibility.harness import harness_lib as H

ID_CLASSES = ("same", "replaced_one_to_one", "replaced_merged", "replaced_split", "replaced_by_transcript_record",
              "no_recorded_successor")
SYMBOL_CLASSES = ("same_gene", "renamed", "reassigned", "shared_today", "no_successor_name_free",
                  "no_successor_name_on_gene_same_place", "no_successor_name_on_gene_elsewhere",
                  "no_successor_name_on_gene_place_undecided", "held_by_several_at_start")


def continuations(h, R, ids, targets):
    """{x: {t: (gene-level ids, transcript-level genes)}} for ids of R (the second only where the first is empty)."""
    t2 = h.tier2()
    out = {}
    for x in ids:
        w = h.walk(x, R, targets)
        need = [t for t in targets if not w.get(t) and x not in h.genes[t]]
        w2 = t2.successors(x, R, need) if need else {}
        out[x] = {t: (w.get(t, set()), w2.get(t, set())) for t in targets}
    return out


def id_fates(h, R, studied=None):
    T = h.T
    cohort = sorted(h.genes[R])
    cc = continuations(h, R, cohort, [T])
    cont = {x: cc[x][T] for x in cohort}
    reach = collections.Counter(y for ys, _ in cont.values() for y in ys)
    out = []
    for x in cohort:
        ys, ys2 = cont[x]
        g = h.row(x, R)
        if x in h.genes[T]:
            fate, succ, tier = "same", {x}, "same"
        elif ys:
            tier = "gene"
            succ = ys
            fate = "replaced_split" if len(ys) > 1 else ("replaced_merged" if reach[next(iter(ys))] > 1 else "replaced_one_to_one")
        elif ys2:
            fate, succ, tier = "replaced_by_transcript_record", ys2, "transcript"
        else:
            fate, succ, tier = "no_recorded_successor", set(), "none"
        place, there = "", []
        if fate == "no_recorded_successor":
            place, there = h.genes_at_place(x, R, T)
        pubs, rank, linked = studied.of(x, R, succ) if studied else (0, None, False)
        out.append(dict(release=R, gene_id=x, version=g.get("gene_version", ""), region=h.region_class(x, R),
                        name=h.name(x, R), name_class=HI.name_class(g["gene_name"], x), biotype=g["gene_biotype"],
                        group=HI.biotype_group(g["gene_biotype"]), fate=fate, tier=tier,
                        successors=";".join(sorted(succ)), returned=int(fate == "same" and h.returned(x, R, T)),
                        place=place, genes_at_place=";".join(there),
                        groups_at_place=";".join(sorted({HI.biotype_group(h.genes[T][y]["gene_biotype"]) for y in there})),
                        by_sequence="", pubs=pubs, rank=rank or "", ncbi_linked=int(linked), fold=h.fold(x)))
    return out, {x: (cont[x][0] or cont[x][1]) if x not in h.genes[T] else {x} for x in cohort}


def symbol_fates(h, R, cont, studied=None):
    T = h.T
    named_R = collections.defaultdict(set)
    for x in h.primary[R]:
        n = h.name(x, R)
        if n:
            named_R[n].add(x)
    named_T = collections.defaultdict(set)
    for x in h.primary[T]:
        n = h.name(x, T)
        if n:
            named_T[n].add(x)
    out = []
    for s in sorted(named_R):
        G = named_R[s]
        W = set().union(*(cont[g] for g in G))
        N = named_T.get(s, set())
        place = ""
        if len(G) > 1:
            fate = "held_by_several_at_start"
        elif W:
            if N & W and N <= W:
                fate = "same_gene"
            elif len(N) >= 2:
                fate = "shared_today"
            elif N:
                fate = "reassigned"
            else:
                fate = "renamed"
        elif not N:
            fate = "no_successor_name_free"
        else:
            g = next(iter(G))
            verdict, there = h.genes_at_place(g, R, T)
            place = verdict
            if verdict == "undecided":
                fate = "no_successor_name_on_gene_place_undecided"
            elif set(there) & N:
                fate = "no_successor_name_on_gene_same_place"
            else:
                fate = "no_successor_name_on_gene_elsewhere"
        g = min(G)
        row = h.row(g, R)
        pubs, rank, linked = studied.of(g, R, cont[g]) if studied else (0, None, False)
        out.append(dict(release=R, symbol=s, name_class=HI.name_class(s), genes=";".join(sorted(G)), region="primary",
                        biotype=row["gene_biotype"], group=HI.biotype_group(row["gene_biotype"]), fate=fate,
                        continuation=";".join(sorted(W)), names_now=";".join(sorted(N)),
                        continuation_names=";".join(sorted({h.name(w, T) or "-" for w in W if w in h.genes[T]})),
                        place=place, pubs=pubs, rank=rank or "", ncbi_linked=int(linked), fold=h.fold(g)))
    return out


def strata(r):
    """The strata a line counts in: headline strata on the primary assembly, and `region:<class>` for every line."""
    out = [f"region:{r['region']}"]
    if r["region"] != "primary":
        return out
    pc = r["group"] == "protein_coding"
    st = HI.studied_strata(r["pubs"], r["rank"] or None)[1:]
    base = ["all", f"group:{r['group']}", f"names:{r['name_class']}", f"fold:{r['fold']}"] + [f"studied:{s}" for s in st]
    out += base
    if pc:
        out += [f"protein_coding|{b}" for b in base[2:]]
    if r["name_class"] == "named":
        out += [f"named|studied:{s}" for s in st]
    return out


def summarize(rows, unit, R, h):
    cnt = collections.Counter()
    for r in rows:
        for st in strata(r):
            cnt[(st, r["fate"])] += 1
            cnt[(st, "_n")] += 1
    date, _ = h.dates.get(R, (None, ""))
    out = []
    for (st, k), n in sorted(cnt.items()):
        if k == "_n":
            continue
        tot = cnt[(st, "_n")]
        lo, hi = H.wilson(n, tot)
        out.append(dict(organism=h.org, release=R, date=date or "", assembly=h.assembly.get(R, ""), target=h.T,
                        unit=unit, stratum=st, fate=k, n=n, total=tot, share=round(n / tot, 6), lo=round(lo, 6),
                        hi=round(hi, 6)))
    return out


def write_tsv(path, rows, cols):
    if path.endswith(".gz"):
        H.write_tsv_gz(path, cols, ([r[c] for c in cols] for r in rows))
        return
    tmp = path + ".tmp"
    with open(tmp, "w") as fo:
        fo.write("\t".join(cols) + "\n")
        for r in rows:
            fo.write("\t".join("" if r[c] is None else str(r[c]) for c in cols) + "\n")
    os.replace(tmp, path)


_write = write_tsv
ID_COLS = ["release", "gene_id", "version", "region", "name", "name_class", "biotype", "group", "fate", "tier",
           "successors", "returned", "place", "genes_at_place", "groups_at_place", "by_sequence", "pubs", "rank",
           "ncbi_linked", "fold"]
SYM_COLS = ["release", "symbol", "name_class", "genes", "region", "biotype", "group", "fate", "continuation",
            "names_now", "continuation_names", "place", "pubs", "rank", "ncbi_linked", "fold"]
SUM_COLS = ["organism", "release", "date", "assembly", "target", "unit", "stratum", "fate", "n", "total", "share",
            "lo", "hi"]


def run(h, studied, log=print):
    d = HI.out_dir("record", h.org)
    summ, bio = [], collections.Counter()
    fi = os.path.join(d, "fates_ids.tsv.gz")
    fs = os.path.join(d, "fates_symbols.tsv.gz")
    import gzip
    oi, os_ = gzip.open(fi + ".tmp", "wt", compresslevel=1), gzip.open(fs + ".tmp", "wt", compresslevel=1)
    oi.write("\t".join(ID_COLS) + "\n")
    os_.write("\t".join(SYM_COLS) + "\n")
    for R in h.rels:
        if R >= h.T:
            continue
        ids, cont = id_fates(h, R, studied)
        syms = symbol_fates(h, R, cont, studied)
        summ += summarize(ids, "gene_id", R, h) + summarize(syms, "symbol", R, h)
        for r in ids:
            oi.write("\t".join("" if r[c] is None else str(r[c]) for c in ID_COLS) + "\n")
            if r["fate"] == "no_recorded_successor" and r["place"] == "gene_there":
                bio[(R, r["region"], r["group"], r["groups_at_place"])] += 1
        for r in syms:
            os_.write("\t".join("" if r[c] is None else str(r[c]) for c in SYM_COLS) + "\n")
        log(f"fates {h.org} {R}: ids {len(ids)} symbols {len(syms)}")
    oi.close()
    os_.close()
    os.replace(fi + ".tmp", fi)
    os.replace(fs + ".tmp", fs)
    write_tsv(os.path.join(d, "fates_summary.tsv"), summ, SUM_COLS)
    write_tsv(os.path.join(d, "retired_gene_there_biotypes.tsv"),
              [dict(organism=h.org, release=R, region=rg, old_group=a, groups_at_place=b, ids=n)
               for (R, rg, a, b), n in sorted(bio.items())],
              ["organism", "release", "region", "old_group", "groups_at_place", "ids"])


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--organism", required=True)
    ap.add_argument("--target", type=int, default=HI.TARGET)
    a = ap.parse_args(argv)
    h = HI.History(a.organism, a.target)
    run(h, HI.Studied(h))


if __name__ == "__main__":
    main()
