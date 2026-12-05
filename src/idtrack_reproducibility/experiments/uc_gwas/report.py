"""The tables a reader sees, written as one text file from the scores (nothing is computed here that a score file
does not hold, but for the self-dating's distances).

Usage: python -m idtrack_reproducibility.experiments.uc_gwas.report [--version 0.1.3]

Writes `scores/<version>/summary.txt`.
"""
import argparse
import json
import os

import pandas as pd

from idtrack_reproducibility.experiments import bands as B
from idtrack_reproducibility.experiments.uc_gwas import paths as P

PANEL = ("exact", "committee", "ncbi_today", "release_aware", "release_prev", "archive_nearest", "loc_ncbi",
         "composite", "idtrack_date_recorded", "idtrack_none", "idtrack_self", "idtrack_date")


def pct(x):
    return f"{100 * x:.1f}"


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--version", default="0.1.3")
    a = ap.parse_args(argv)
    s = P.scores(a.version)
    out = []
    r = pd.read_csv(os.path.join(s, "rates.tsv"), sep="\t")
    for subset in ("changed", "all"):
        d = r[(r["scope"] == "open") & (r["subset"] == subset)].set_index("route")
        out.append(f"== open units, {subset}: n = {int(d['units'].iloc[0])} units, {int(d['papers'].iloc[0])} papers")
        out.append("route\twithin_1mb % [95% CI]\tnearest % [CI]\ton %\tfar\ttie\tnone\tNCBI right/wrong of judged")
        for route in PANEL:
            x = d.loc[route]
            out.append(f"{route}\t{pct(x.right_1mb_share)} [{pct(x.right_1mb_lo)}, {pct(x.right_1mb_hi)}]\t"
                       f"{pct(x.right_nearest_share)} [{pct(x.right_nearest_lo)}, {pct(x.right_nearest_hi)}]\t"
                       f"{pct(x.right_on_share)}\t{int(x.far)}\t{int(x.tie)}\t{int(x.none)}\t"
                       f"{int(x.ncbi_right)}/{int(x.ncbi_wrong)} of {int(x.ncbi_judged)}"
                       + ("" if x.ncbi_independent else " (not independent)"))
    p = pd.read_csv(os.path.join(s, "paired.tsv"), sep="\t")
    out.append("== paired on the open units (difference a - b, bootstrap over papers)")
    for x in p[(p["scope"] == "open") & p["subset"].isin(("changed", "all"))].itertuples():
        out.append(f"{x.a} - {x.b} [{x.subset}]: within 1 Mb {pct(x.right_1mb_diff)} points [{pct(x.right_1mb_diff_lo)}, "
                   f"{pct(x.right_1mb_diff_hi)}] (a only {x.right_1mb_a_only} units / {x.right_1mb_a_only_papers} papers; "
                   f"b only {x.right_1mb_b_only} / {x.right_1mb_b_only_papers}); nearest {pct(x.right_nearest_diff)} "
                   f"[{pct(x.right_nearest_diff_lo)}, {pct(x.right_nearest_diff_hi)}]; harm of a: far {x.harm_far}, "
                   f"NCBI {x.harm_ncbi}; harm of b: far {x.harm_far_b}, NCBI {x.harm_ncbi_b}")
    for f in ("chance.tsv", "papers.tsv", "tiers.tsv"):
        t = pd.read_csv(os.path.join(s, f), sep="\t")
        out.append(f"== {f}" + (", open units" if "scope" in t.columns else ""))
        t = t[t["scope"] == "open"] if "scope" in t.columns else t
        out.append(t.to_csv(sep="\t", index=False, float_format="%.4g"))
    y = pd.read_csv(os.path.join(s, "years.tsv"), sep="\t")
    y = y[(y["scope"] == "open") & (y["truth"] == "right_1mb")].pivot_table(index="year", columns="route",
                                                                             values="share")
    out.append("== changed open units within 1 Mb by year of publication")
    out.append(y.round(3).to_csv(sep="\t"))
    sd = pd.read_csv(P.answers(a.version, "self_dating.tsv.gz"), sep="\t", dtype=str, keep_default_na=False)
    u = pd.read_csv(P.tables("papers.tsv.gz"), sep="\t", dtype=str, keep_default_na=False).set_index("pmid")
    sd = sd[sd["pmid"].map(lambda x: u.at[x, "fold"] == "open" and u.at[x, "part"] == "through_2020")]
    ok = sd[sd["release_read"] != ""]
    # the release read is a release or a range (`a-b`): measured from its newest release, its oldest beside
    at_date = ok["release_at_date"].astype(int)
    dist = ok["release_read"].map(B.newest) - at_date
    dist_oldest = ok["release_read"].map(B.oldest) - at_date
    width = ok["band"].map(lambda b: len(b.split("|")))
    out.append(f"== self-dating of the open papers: {len(sd)} papers, {len(ok)} dated; the newest release read minus "
               f"the release at the date: median {dist.median():.0f}, within 5 releases "
               f"{int((dist.abs() <= 5).sum())}, after the date by more than 5 {int((dist > 5).sum())}, before by more "
               f"than 5 {int((dist < -5).sum())}; "
               f"from the oldest release read: median {dist_oldest.median():.0f}; band width median "
               f"{width.median():.0f}, one release {int((width == 1).sum())}")
    e = os.path.join(s, "enrich", "summary.tsv")
    if os.path.exists(e):
        out.append("== enrichment (Enrichr GWAS_Catalog_2019 asked with MSigDB hallmark and Reactome sets)")
        out.append(pd.read_csv(e, sep="\t").to_csv(sep="\t", index=False))
    c = os.path.join(s, "control.tsv")
    if os.path.exists(c):
        cc = pd.read_csv(c, sep="\t")
        out.append("== control (gnomAD v2.1.1 to genes of the target), open half")
        out.append(cc[cc["fold"] == "open"].to_csv(sep="\t", index=False, float_format="%.4g"))
    gtf = [line.split("\t") for line in open(P.truth("SOURCES.tsv")).read().splitlines()[1:]]
    gtf = [(int(f[0][4:]), int(f[2])) for f in gtf if f[0][:4] == "gtf/" and f[0][4:].isdigit() and "chr_patch" not in f[1]
           and 48 <= int(f[0][4:]) <= P.TARGET]
    out.append(f"== the careful routes' inputs: Ensembl's gene tables of {len({r for r, _ in gtf})} releases "
               f"({min(r for r, _ in gtf)} to {max(r for r, _ in gtf)}), {sum(b for _, b in gtf) / 1e9:.2f} GB as GTF files; "
               f"the transcript and translation history of the target's core database; the committee's file; NCBI's gene_info, "
               f"gene_history and gene2ensembl")
    m = json.load(open(P.answers(a.version, "manifest.json")))
    out.append(f"== cost: graph load {m['load_seconds']} s; every reading {m['seconds']} s; per route {m['route_seconds']}")
    open(os.path.join(s, "summary.txt"), "w").write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
