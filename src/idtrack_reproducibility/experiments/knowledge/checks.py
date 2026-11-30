"""Was a collection's second identifier filled from its symbol? And what does a rule "only where two sources agree" drop?

Usage: python -m idtrack_reproducibility.experiments.knowledge.checks [--version 0.1.3]

A second identifier is an independent truth for a symbol only if it was not looked up from that symbol. Three readings
of each collection, none of them IDTrack's:

1. **Agreement with the committee's reading of today** (approved, else previous, else alias symbol): the share of
   units whose identifier is the gene the committee reads the symbol as today. Identifiers filled from symbols with a
   recent table agree (nearly) always, whatever the entry's age; identifiers carried from the source disagree where a
   symbol has changed meaning since.
2. **Symbols given to their gene after the entry's date** (the committee's `date_symbol_changed` of the gene that holds
   the symbol today is later than the entry's date): at the entry's date the symbol was not that gene's approved
   symbol. An identifier that names that gene anyway was read with a table later than the entry (or the source used
   the symbol as an alias of that gene); one that names another gene was read at the entry's date.
3. **Symbols that changed owner** (dated): the units dated before 2020-07-01 whose symbol the committee's file of
   2020-07-01 approves for one gene and today's for another: an identifier that names today's owner was filled from a
   table later than the entry; one that names the symbol's gene of 2020 was not.
4. **CellMarker's own normalisation** (`marker`, as the paper wrote it, against CellMarker's `symbol`): where the two
   differ, whether the NCBI id is the gene of CellMarker's `symbol` (filled from the normalised symbol) or not.

And for CellMarker, the rule "only where two sources agree": the units whose UniProt accession leads (through the
committee's UniProt column) to the same gene as the NCBI id, and what the rule drops, by class.

Writes `scores/<version>/second_id_checks.tsv` and prints it.
"""
import argparse

import pandas as pd

from idtrack_reproducibility.experiments.knowledge import names as N
from idtrack_reproducibility.experiments.knowledge import paths as P
from idtrack_reproducibility.experiments.knowledge import tables as T


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--version", default="0.1.3")
    v = ap.parse_args(argv).version
    hg, nc = N.Hgnc(), N.Ncbi()
    h20 = N.Hgnc(P.raw("hgnc_complete_set_2020-07-01.txt"))
    d = pd.read_csv(P.scores(v, "lines.tsv.gz"), sep="\t", dtype=str, keep_default_na=False)
    d = d[~d["collection"].isin(["census_hgnc"])]
    out = []
    for coll, g in d.groupby("collection"):
        g = g[g["truth"] != ""]
        auth = [hg.authority(s) for s in g["symbol"]]
        agree = sum(len(a) == 1 and t in a for (a, _), t in zip(auth, g["truth"]))
        read = sum(len(a) >= 1 for a, _ in auth)
        out.append(dict(collection=coll, check="agrees_with_committee_today", n=read, k=agree))
        late, late_same = 0, 0
        for s, t, dt in zip(g["symbol"], g["truth"], g["date"]):
            x = hg.approved.get(s)
            ch = hg.changed.get(x, "") if x else ""
            if x and ch and dt and ch[:10] > dt[:10]:
                late += 1
                late_same += int(t == x)
        out.append(dict(collection=coll, check="symbol_given_to_its_gene_after_the_entry_date", n=late, k=late_same,
                        note="k: the identifier names the gene that holds the symbol today"))
        moved, to_now, to_then = 0, 0, 0
        for s_, t, dt in zip(g["symbol"], g["truth"], g["date"]):
            if not dt or dt[:10] >= "2020-07-01":
                continue
            y, x = h20.approved.get(s_), hg.approved.get(s_)
            if y and x and y != x:
                moved += 1
                to_now += int(t == x)
                to_then += int(t == y)
        out.append(dict(collection=coll, check="symbol_changed_owner_after_2020-07 (entries before 2020-07)", n=moved, k=to_now,
                        note=f"k: the identifier names the symbol's gene of today; names the symbol's gene of 2020-07: {to_then}"))
    # CellMarker's own normalisation
    seen, n_diff, same_as_symbol, same_as_marker = set(), 0, 0, 0
    for r in T.cellmarker_rows():
        m, s, e = r["marker"], r["symbol"], T._num(r["gene_id"])
        if not m or not e or (m, s, e) in seen:
            continue
        seen.add((m, s, e))
        if m == s:
            continue
        n_diff += 1
        g, _ = nc.carry(e)
        h = hg.by_entrez.get(g) if g else None
        same_as_symbol += int(h is not None and hg.approved.get(s) == h)
        same_as_marker += int(h is not None and hg.approved.get(m) == h)
    out.append(dict(collection="cellmarker2", check="marker_differs_from_symbol: id is the gene of CellMarker's symbol",
                    n=n_diff, k=same_as_symbol))
    out.append(dict(collection="cellmarker2", check="marker_differs_from_symbol: id is the gene the marker names today",
                    n=n_diff, k=same_as_marker))
    cm = d[(d["collection"] == "cellmarker2") & (d["truth"] != "")]
    for cls, g in cm.groupby("cls"):
        out.append(dict(collection="cellmarker2", check=f"two_sources_agree (NCBI id and UniProt), class {cls}", n=len(g),
                        k=int((g["uniprot_vote"] == "agrees").sum()),
                        note=f"dropped by the rule: {int((g['uniprot_vote'] != 'agrees').sum())} "
                             f"(no UniProt: {int((g['uniprot_vote'] == 'none').sum())})"))
    r = pd.DataFrame(out)
    r["share"] = r["k"] / r["n"].where(r["n"] > 0)
    r.to_csv(P.scores(v, "second_id_checks.tsv"), sep="\t", index=False, float_format="%.6g")
    pd.set_option("display.width", 250)
    print(r.to_string())


if __name__ == "__main__":
    main()
