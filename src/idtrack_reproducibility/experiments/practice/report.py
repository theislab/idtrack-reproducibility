"""The headline table of the experiment (docs/experiments/practice.md, "The pilot").

    python -m idtrack_reproducibility.experiments.practice.report --label <label>

Reads `records/summary_r1.json` and `records/<label>/joins.jsonl`; writes `records/<label>/headline.tsv` (one row per
number: what, k, n, the share and its Wilson interval, the unit), `records/<label>/headline_dated.tsv` (the same for
the numbers that rest on IDTrack's dating of the inputs: the articles with a list dated at no release, those joined,
and the symbol joins that join two genes in one row; over every article, with the package as the instrument) and
`records/<label>/joins_summary.json` (per joined article its inputs' dated releases and what its rule loses and swaps,
by symbol and by gene id). Only articles of the sample enter (the readings beyond a year's cut do not).
"""
import argparse
import csv
import json
import os
import sys

from idtrack_reproducibility.experiments.practice import store as S
from idtrack_reproducibility.experiments.practice import summary as SM
from idtrack_reproducibility.experiments.survey import frame as SF


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--label", required=True)
    a = ap.parse_args(argv)
    rec = S.records_root()
    with open(os.path.join(rec, "summary_r1.json")) as fh:
        s = json.load(fh)
    beyond = set(s["reading"]["read_beyond_the_cut"])
    joins = [r for r in SF.read_jsonl(os.path.join(rec, a.label, "joins.jsonl")) if r["pmcid"] not in beyond]
    it, rd = s["items"], s["reading"]
    rows, dated = [], []

    def add(what, d, unit, to=rows):
        to.append(dict(what=what, k=d["k"], n=d["n"], share=d["share"], lo=d["lo"], hi=d["hi"], unit=unit))

    add("frame v2: read articles that are eligible", rd["precision"], "an article read")
    add("frame v1: read articles that are eligible", s["frame_v1"]["precision"], "an article read")
    add("matching rule stated (any code but not_stated)", it["matching_rule_stated"], "an eligible article")
    for code in ("not_stated", "recount", "symbol", "gene_id", "converted", "portal", "orthologs"):
        d = it["match"].get(code, dict(k=0, n=rd["eligible"]))
        add(f"match: {code}", SM.share(d["k"], rd["eligible"]), "an eligible article")
    for code in ("all_inputs", "some_inputs", "output_only", "assembly_only", "none"):
        d = it["release_stated"].get(code, dict(k=0))
        add(f"release stated: {code}", SM.share(d["k"], rd["eligible"]), "an eligible article")
        d = it["release_human_mouse"].get(code, dict(k=0, n=0))
        n_hm = next(iter(it["release_human_mouse"].values()))["n"] if it["release_human_mouse"] else 0
        add(f"release stated: {code} (human or mouse data)", SM.share(d["k"], n_hm), "an eligible article")
    add("states a release for any input or its own processing", it["states_a_release_for_any_input"],
        "an eligible article")
    for code in ("intersection", "union_zero", "reference_space", "selected_features", "not_applicable", "not_stated"):
        d = it["unshared"].get(code, dict(k=0))
        add(f"genes not shared: {code}", SM.share(d["k"], rd["eligible"]), "an eligible article")
    d = it["loss_reported"].get("count", dict(k=0))
    add("loss reported with a number", SM.share(d["k"], rd["eligible"]), "an eligible article")
    d = it["updater"].get("none_stated", dict(k=0))
    add("no updater or conversion service named", SM.share(d["k"], rd["eligible"]), "an eligible article")
    with_gse = [r for r in joins if len(r["gse"]) >= 2]
    reach = [r for r in with_gse if len(r["with_list"]) >= 2]
    joined = [r for r in joins if "by_symbol" in r or "by_id" in r]
    add("eligible articles naming two or more GEO series", SM.share(len(with_gse), rd["eligible"]), "an eligible article")
    add("of these, two or more lists reached", SM.share(len(reach), len(with_gse)), "an eligible article")
    recount = [r for r in with_gse if (r.get("not_joined") or "").startswith("recount")]
    undated = [r for r in with_gse if (r.get("not_joined") or "").startswith("a list whose")]
    add("of these, counted again from reads (their deposits' lists are not their inputs)",
        SM.share(len(recount), len(with_gse)), "an eligible article")
    add("of these, a list dated at no release (not joined)", SM.share(len(undated), len(with_gse)),
        "an eligible article", dated)
    add("of these, two or more lists of one organism joined", SM.share(len(joined), len(with_gse)),
        "an eligible article", dated)
    sw = [r for r in joined if (r.get("by_symbol") or {}).get("swapped")]
    add("of the joined, a symbol join that joins two genes in one row at least once",
        SM.share(len(sw), sum(1 for r in joined if r.get("by_symbol"))), "a joined article", dated)
    per = []
    for r in joined:
        sym, gid = r.get("by_symbol") or {}, r.get("by_id") or {}
        per.append(dict(pmcid=r["pmcid"], fold=r["fold"], organism=r["organism"], series=r["joined_series"],
                        releases=r["releases"], distance=r["distance"], per_list=sym.get("per_list") or gid.get("per_list"),
                        symbol_joined=sym.get("joined"), symbol_lost=sym.get("lost_per_list"),
                        symbol_lost_why=sym.get("lost_why_per_list"), swapped=sym.get("swapped"),
                        swapped_duplicate_symbol=sym.get("swapped_duplicate_key"),
                        swapped_examples=(sym.get("swapped_examples") or [])[:5], id_joined=gid.get("joined"),
                        id_lost=gid.get("lost_per_list"), id_lost_why=gid.get("lost_why_per_list"),
                        id_rows_with_two_symbols=gid.get("renamed_in_join"), lists_without_ids=r["lists_without_ids"],
                        lists_without_symbols=r.get("lists_without_symbols"),
                        match_coded=r["match"]))
    os.makedirs(os.path.join(rec, a.label), exist_ok=True)
    with open(os.path.join(rec, a.label, "joins_summary.json"), "w") as fh:
        json.dump(dict(label=a.label, articles=per), fh, indent=1, sort_keys=True)
    for name, table in (("headline.tsv", rows), ("headline_dated.tsv", dated)):
        with open(os.path.join(rec, a.label, name), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=["what", "k", "n", "share", "lo", "hi", "unit"], delimiter="\t")
            w.writeheader()
            w.writerows(table)
    for r in rows + dated:
        print(f"{r['what']}: {r['k']}/{r['n']} = {r['share']} [{r['lo']}, {r['hi']}]")
    return 0


if __name__ == "__main__":
    sys.exit(main())
