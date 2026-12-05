"""Experiment `record`, part (e): the census of symbols that named different genes at different releases, the
distributions of genes per symbol and symbols per gene since the first release, and the names held by several genes at
one release (docs/experiments/record.md, "Same name, different gene").

Usage: python -m idtrack_reproducibility.experiments.record.census --organism <o> [--target <release>]

A **gene** here is a lineage of Ensembl's record: the gene ids that recorded links (events between two different ids
in any session of the dump) join, in either direction. A symbol has named **different genes** when the primary genes
it named, over all releases, fall into two or more lineages. Beside the count by record, the count by record and place:
two lineages are one when the gene of one, at a release where it held the symbol, lies at the place of the gene of the
other at a release where that one held it (same strand; across assemblies through the chain files; where no chain
exists the two stay apart and the row says so).

Writes `experiments/record/<organism>/`: `census_symbols.tsv.gz` (every symbol that named two or more lineages by
record), `genes_per_symbol.tsv` and `symbols_per_gene.tsv` (the distributions), `extremes.tsv` (the largest cases of
both), `shared_names_per_release.tsv` (names held by two or more primary genes of one release, by biotype pair).
"""
import argparse
import collections
import os

from idtrack_reproducibility.experiments.record import fates as FA
from idtrack_reproducibility.experiments.record import history as HI
from idtrack_reproducibility.harness import harness_lib as H


def holders(h):
    """{symbol: {gene id: [releases at which the primary gene carried it]}} over every release."""
    out = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in h.rels:
        for x in h.primary[r]:
            n = h.name(x, r)
            if n:
                out[n][x].append(r)
    return out


def timing(periods):
    """(concurrent, handover): two of the lineages (or place clusters) held the name at one release; one of them
    held it only after another had stopped holding it (the name passed from one gene to another)."""
    held = collections.Counter(r for rr in periods.values() for r in rr)
    conc = int(any(n > 1 for n in held.values()))
    spans = sorted((min(rr), max(rr)) for rr in periods.values())
    hand = int(any(b[0] > a[1] for i, a in enumerate(spans) for b in spans[i + 1:]))
    return conc, hand


def cut(text, n=1500):
    return text if len(text) <= n else text[:n] + " ..."


def span(rr):
    return f"{min(rr)}-{max(rr)}" if len(rr) > 1 else str(rr[0])


def place_clusters(h, comps):
    """Number of clusters of lineages joined by place (module docstring), and whether any pair could not be compared."""
    keys = list(comps)
    parent = {k: k for k in keys}

    def find(k):
        while parent[k] != k:
            k = parent[k]
        return k

    undecided = False
    for i, a in enumerate(keys):
        for b in keys[i + 1:]:
            if find(a) == find(b):
                continue
            joined = False
            for xa, ra in comps[a]:
                for xb, rb in comps[b]:
                    verdict, there = h.genes_at_place(xa, ra, rb)
                    if verdict == "undecided":
                        undecided = True
                        continue
                    if xb in there:
                        joined = True
                        break
                if joined:
                    break
            if joined:
                parent[find(b)] = find(a)
    return len({find(k) for k in keys}), undecided, {k: find(k) for k in keys}


def run(h, log=print):
    d = HI.out_dir("record", h.org)
    _, ev, _ = H.core_tables(h.org, h.T)
    L = h.lineages()
    hold = holders(h)
    census, gps = [], collections.Counter()
    gps_named, gps_symbols = collections.Counter(), collections.Counter()
    for s in sorted(hold):
        by = collections.defaultdict(list)
        for x, rr in hold[s].items():
            by[L.find(x)].append((x, rr))
        k = len(by)
        gps[k] += 1
        if HI.name_class(s) == "named":
            gps_named[k] += 1
        labels = {h.display_db(r).get(x, "") for x, rr in hold[s].items() for r in (min(rr), max(rr))} & LABEL_DBS
        if not labels:
            gps_symbols[k] += 1
        if k < 2:
            continue
        comps = {c: [(x, min(rr)) for x, rr in xs] + [(x, max(rr)) for x, rr in xs if len(rr) > 1] for c, xs in by.items()}
        if k <= MAX_PLACE_PAIRS:
            kp, undecided, part = place_clusters(h, comps)
        else:
            kp, undecided, part = "", 2, None  # not compared: more lineages than MAX_PLACE_PAIRS (family labels)
        periods = {c: set().union(*(set(rr) for _, rr in xs)) for c, xs in by.items()}
        conc, hand = timing(periods)
        if part is not None:
            pp = collections.defaultdict(set)
            for c, root in part.items():
                pp[root] |= periods[c]
            conc_p, hand_p = timing(pp)
        else:
            conc_p, hand_p = "", ""
        dbs = sorted({h.display_db(r).get(x, "") or "-" for xs in by.values() for x, rr in xs for r in (min(rr), max(rr))})
        first = sorted(by.values(), key=lambda xs: min(min(rr) for _, rr in xs))
        desc = " | ".join(",".join(f"{x}[{span(rr)}]" for x, rr in sorted(xs, key=lambda t: min(t[1]))) for xs in first)
        bt = sorted({h.genes[max(rr)][x]["gene_biotype"] for xs in by.values() for x, rr in xs})
        census.append(dict(organism=h.org, symbol=s, name_class=HI.name_class(s), family_label=int(bool(set(dbs) & LABEL_DBS)),
                           lineages_by_record=k,
                           lineages_by_record_and_place=kp, place_undecided=int(undecided),
                           concurrent=conc, handover=hand, concurrent_by_place=conc_p, handover_by_place=hand_p,
                           ids=sum(len(xs) for xs in by.values()), biotypes=",".join(bt), display_dbs=",".join(dbs),
                           first_release=min(min(rr) for xs in by.values() for _, rr in xs),
                           holders=desc))
    H.write_tsv_gz(os.path.join(d, "census_symbols.tsv.gz"), CENSUS_COLS, ([r[c] for c in CENSUS_COLS] for r in census))
    FA._write(os.path.join(d, "genes_per_symbol.tsv"),
              [dict(organism=h.org, lineages=k, names=gps[k], named=gps_named[k], not_family_labels=gps_symbols[k])
               for k in sorted(gps)],
              ["organism", "lineages", "names", "named", "not_family_labels"])
    # symbols carried per gene id and per lineage
    per_id = collections.defaultdict(set)
    for s, xs in hold.items():
        for x in xs:
            per_id[x].add(s)
    per_lin = collections.defaultdict(set)
    lin_ids = collections.defaultdict(set)
    for x, ss in per_id.items():
        per_lin[L.find(x)] |= ss
        lin_ids[L.find(x)].add(x)
    named_of = {k: {s for s in v if HI.name_class(s) == "named"} for k, v in per_lin.items()}
    spg = []
    for unit, table in (("gene_id", per_id), ("lineage", per_lin), ("lineage_named", named_of)):
        c = collections.Counter(len(v) for v in table.values())
        spg += [dict(organism=h.org, unit=unit, symbols=k, genes=c[k]) for k in sorted(c)]
    FA._write(os.path.join(d, "symbols_per_gene.tsv"), spg, ["organism", "unit", "symbols", "genes"])
    ext = []
    for lab in (0, 1):
        for r in sorted((r for r in census if r["family_label"] == lab and (lab or r["name_class"] == "named")),
                        key=lambda r: (-r["lineages_by_record"], r["symbol"]))[:25]:
            ext.append(dict(organism=h.org, kind="genes_per_symbol" + ("_family_label" if lab else ""), key=r["symbol"],
                            count=r["lineages_by_record"], detail=cut(r["holders"])))
    top = sorted(named_of, key=lambda k: (-len(named_of[k]), k))[:25]
    for k in top:
        names = []
        for x in sorted(lin_ids[k]):
            for s in sorted(per_id[x], key=lambda s: min(hold[s][x])):
                if s in named_of[k]:
                    names.append(f"{s}[{span(hold[s][x])}]")
        ext.append(dict(organism=h.org, kind="named_symbols_per_lineage", key=",".join(sorted(lin_ids[k])[:5]),
                        count=len(named_of[k]), detail=cut("; ".join(names))))
    FA._write(os.path.join(d, "extremes.tsv"), ext, ["organism", "kind", "key", "count", "detail"])
    shared = []
    for r in h.rels:
        by = collections.defaultdict(set)
        for x in h.primary[r]:
            n = h.name(x, r)
            if n:
                by[n].add(x)
        c = collections.Counter()
        for n, xs in by.items():
            if len(xs) > 1:
                pair = "+".join(sorted({HI.biotype_group(h.genes[r][x]["gene_biotype"]) for x in xs}))
                c[(HI.name_class(n), pair)] += 1
        for (nc, pair), k in sorted(c.items()):
            shared.append(dict(organism=h.org, release=r, name_class=nc, biotype_groups=pair, names=k))
    FA._write(os.path.join(d, "shared_names_per_release.tsv"), shared,
              ["organism", "release", "name_class", "biotype_groups", "names"])
    check = collections.Counter()
    for r in h.rels:
        dd = h.display_db(r)
        if not dd:
            continue
        for x in h.primary[r]:
            check[(r, HI.name_class(h.genes[r][x]["gene_name"], x), dd.get(x, "-"))] += 1
    FA._write(os.path.join(d, "name_class_check.tsv"),
              [dict(organism=h.org, release=r, name_class=nc, display_db=db, genes=n) for (r, nc, db), n in sorted(check.items())],
              ["organism", "release", "name_class", "display_db", "genes"])
    log(f"census {h.org}: {len(hold)} symbols, {len(census)} named two or more lineages by record, "
        f"{sum(r['lineages_by_record_and_place'] != '' and r['lineages_by_record_and_place'] > 1 for r in census)} by record and place")
    return census


CENSUS_COLS = ["organism", "symbol", "name_class", "family_label", "lineages_by_record", "lineages_by_record_and_place",
               "place_undecided", "concurrent", "handover", "concurrent_by_place", "handover_by_place", "ids", "biotypes", "display_dbs", "first_release", "holders"]
# A name Ensembl files under a database of RNA families (Rfam's family names, miRBase's) at a release where it named the
# gene is a family label (Y_RNA, U6, Metazoa_SRP), not a gene's symbol: counted apart in the distributions.
LABEL_DBS = {"RFAM", "miRBase"}
MAX_PLACE_PAIRS = 40  # lineages of one symbol compared by place pairwise; beyond, the row says "not compared" (2)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--organism", required=True)
    ap.add_argument("--target", type=int, default=HI.TARGET)
    a = ap.parse_args(argv)
    run(HI.History(a.organism, a.target))


if __name__ == "__main__":
    main()
