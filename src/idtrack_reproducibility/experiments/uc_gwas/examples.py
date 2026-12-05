"""Named cases by rules fixed before looking, and the reproducers of the released package's faults (open units only).

Usage: python -m idtrack_reproducibility.experiments.uc_gwas.examples [--version 0.1.3]

The rules (each over the units that are not held out; strings ranked by the number of papers that report them, then
by the string; the first `TOP` of each):

- `idtrack_only`: a changed string whose IDTrack reading (`idtrack_date`) is on or nearest to the paper's variant and
  whose composite reading is not within 1 Mb;
- `composite_only`: the reverse (the composite on or nearest, IDTrack not within 1 Mb);
- `harm`: IDTrack's single answer more than 1 Mb from the variant or on another chromosome where the composite is
  within 1 Mb;
- the fault classes of the released package, each a rule on the stored answers:
  `writer` (an approved symbol of today read at the paper's date to another gene than the committee's gene, where
  NCBI's dated symbol names the committee's gene), `dated_name` (the dated reading differs from the reading without a
  release and NCBI's dated symbol says the dated one is wrong), `place` (an answer reached through a bridge whose gene
  is more than 1 Mb from the variant, or a reading through a synonym only that is not within 1 Mb), `copy` (a tie, or
  a reading with other readings, whose answer is not within 1 Mb).

Writes `scores/<version>/examples.tsv` (rule, string, papers, units, the release read, each route's answer and place,
IDTrack's status, match and bridges, and the call that reproduces the answer).
"""
import argparse
import os

import pandas as pd

from idtrack_reproducibility.experiments.uc_gwas import paths as P

TOP = 10
RIGHT = ("on", "nearest")
NEAR = ("on", "nearest", "near")


def rules(d):
    i, c = d["idtrack_date_place"], d["composite_place"]
    parts = d["idtrack_date_how"].str.extract(r"^([^:]*):(.*):b(\d*)$")
    bridged = pd.to_numeric(parts[2], errors="coerce").fillna(0) > 0
    synonym = parts[1].fillna("").str.startswith("synonym")
    yield "idtrack_only", (d["changed"] == "1") & i.isin(RIGHT) & ~c.isin(NEAR)
    yield "composite_only", (d["changed"] == "1") & c.isin(RIGHT) & ~i.isin(NEAR)
    yield "harm", (i == "far") & c.isin(NEAR)
    yield "writer", (d["changed"] == "0") & (d["idtrack_date"] != d["committee"]) & (d["committee_ncbi"] == "right") & (
        d["idtrack_date_ncbi"] == "wrong")
    yield "dated_name", (d["idtrack_date"] != d["idtrack_none"]) & (d["idtrack_date_ncbi"] == "wrong") & (
        d["idtrack_none_ncbi"] == "right")
    yield "place", ((bridged | synonym) & ~i.isin(NEAR) & (i != "none"))
    yield "copy", (i == "tie") & (d["idtrack_date_tie_1mb"] == "0")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--version", default="0.1.3")
    a = ap.parse_args(argv)
    d = pd.read_csv(P.scores(a.version, "lines.tsv.gz"), sep="\t", dtype=str, keep_default_na=False)
    d = d[d["held_out"] == "0"]
    out = []
    for rule, m in rules(d):
        x = d[m]
        counts = x.groupby("string").agg(papers=("pmid", "nunique"), units=("pmid", "size")).reset_index()
        counts = counts.sort_values(["papers", "string"], ascending=[False, True])
        for s, n_p, n_u in counts.head(TOP).itertuples(index=False):
            u = x[x["string"] == s].sort_values("date").iloc[0]
            st, rest = (u["idtrack_date_how"].split(":", 1) + [""])[:2]
            match, _, br = rest.rpartition(":")
            out.append(dict(rule=rule, string=s, papers=n_p, units=n_u, total_units=int(m.sum()),
                            total_strings=x["string"].nunique(), total_papers=x["pmid"].nunique(), first_pmid=u["pmid"],
                            year=u["year"], release=u["release_at_date"], positions=u["positions"], traits=u["traits"],
                            idtrack_date=u["idtrack_date"], idtrack_date_place=u["idtrack_date_place"], status=st,
                            match=match, bridges=br.lstrip("b"), idtrack_none=u["idtrack_none"],
                            composite=u["composite"], composite_how=u["composite_how"],
                            composite_place=u["composite_place"], committee=u["committee"], ncbi_truth=u["ncbi_truth"],
                            call=f"api.convert({s!r}, from_release={u['release_at_date']}, to_release={P.TARGET})"))
    pd.DataFrame(out).to_csv(P.scores(a.version, "examples.tsv"), sep="\t", index=False)
    print(pd.DataFrame(out)[["rule", "string", "papers", "total_units", "total_papers"]].to_string())


if __name__ == "__main__":
    main()
