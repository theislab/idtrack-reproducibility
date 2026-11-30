"""The paper's tables of the sequence experiment across organisms (`products/<scope>/summary_<label>/`), from each
organism's scores of IDTrack's version `<label>` (`score.py`), every rate with its 95 % interval from a bootstrap over
lineages; per identifier first, per link beside it.

- `item4_a_calibration.tsv`: Ensembl's recorded links against its mapping score. Per identifier: the old gene's
  successors at the session that retires it, binned by the highest score among them (tenths), whether they include
  the gene its sequence names (`include_exact`) and whether every one is that gene or holds part of it
  (`every_right`); per link: exact and right. Within an assembly, across a change, and per pair of assemblies.
- `item4_b_tiers.tsv`: the retired ids by the tier of Ensembl's record that reaches the target (gene-level walk; the
  transcript- and translation-level record; none), and what the second tier adds: the ids it alone gives a successor,
  and how often that successor is right by sequence.
- `item4_c_record_ends.tsv`: the ids with no recorded successor in either tier: the share with exactly one gene by
  sequence, with no gene, abstained; what IDTrack's inferred link names there (open fold: the gene, another gene,
  nothing) and what the rule on gene models (place) names (both folds, and on the open fold's lines), with the
  answers where the sequence has no gene (harm).
- `item4_c_biotypes.tsv`: those ids with one gene by sequence, the old biotype against the new.
- `item4_controls.tsv`: the instrument's error per organism, every pair of control releases and both kinds pooled.
- `item4_ranking.tsv`: the ranking among two or more recorded successors (open fold): Ensembl's highest score,
  IDTrack's answer, the rule with the score before the support of a name, place.
All on the primary assembly; the other regions are in each organism's scores.
"""
import collections
import csv
import os

from idtrack_reproducibility.experiments.sequence import pipeline as P
from idtrack_reproducibility.experiments.sequence import score as SC

CHANGES = ("within", "across", "all")


def _read(org, label, name):
    p = os.path.join(P.results(org), f"scores_{label}", name)
    if not os.path.exists(p):
        raise SystemExit(f"{p}: missing (run the score step of {org} with --label {label})")
    with open(p) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _rate(rows, hit):
    k, n, r, lo, hi = SC.boot(rows, lambda x: x["lineage"], hit)
    return dict(k=k, n=n, rate=r, lower=lo, upper=hi, lineages=len({x["lineage"] for x in rows}))


def _write(path, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    cols = []
    for r in rows:
        for k in r:
            if k not in cols:
                cols.append(k)
    with open(path, "w") as fo:
        fo.write("\t".join(cols) + "\n")
        for r in rows:
            fo.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")


def calibration(org, label):
    links = [r for r in _read(org, label, "links.tsv") if r["x_region"] == "primary"]
    out = []
    by_x = collections.defaultdict(list)
    for r in links:
        by_x[(r["x"], r["L"], r["T"])].append(r)
    genes = []
    for (x, L, T), rr in by_x.items():
        if rr[0]["x_class"] not in ("one", "dominant"):
            continue  # the sequence names no one gene: no identifier-level verdict
        top = max(float(r["score"] or 0) for r in rr)
        genes.append(dict(lineage=rr[0]["lineage"], change=rr[0]["change"],
                          pair=f"{rr[0]['assembly']} to {rr[0]['target_assembly']}",
                          decile=SC.score_decile(top), multi=len(rr) > 1,
                          include=any(r["verdict"] == "same" for r in rr),
                          every=all(r["verdict"] in SC.RIGHT for r in rr)))
    scopes = sorted({("change", g["change"]) for g in genes} | {("pair", g["pair"]) for g in genes}) + [("all", "all")]
    for kind, sc in scopes:
        for dec in ["all"] + sorted({g["decile"] for g in genes}):
            gg = [g for g in genes if (kind == "all" or g[kind] == sc) and (dec == "all" or g["decile"] == dec)]
            ll = [r for r in links if (kind == "all" or (r["change"] if kind == "change" else
                                                            f"{r['assembly']} to {r['target_assembly']}") == sc)
                  and (dec == "all" or r["decile"] == dec) and r["verdict"] in SC.JUDGED and r["verdict"] != "copy"]
            if not gg and not ll:
                continue
            inc, every = _rate(gg, lambda g: g["include"]), _rate(gg, lambda g: g["every"])
            ex, ri = _rate(ll, lambda r: r["verdict"] == "same"), _rate(ll, lambda r: r["verdict"] in SC.RIGHT)
            out.append(dict(organism=org, scope=sc, decile=dec, ids=inc["n"], id_lineages=inc["lineages"],
                            include_exact=inc["rate"], include_lower=inc["lower"], include_upper=inc["upper"],
                            every_right=every["rate"], every_lower=every["lower"], every_upper=every["upper"],
                            ids_several_successors=sum(g["multi"] for g in gg),
                            links=ex["n"], link_exact=ex["rate"], link_exact_lower=ex["lower"],
                            link_exact_upper=ex["upper"], link_right=ri["rate"]))
    return out


def tiers(org, label):
    rows = [r for r in _read(org, label, "answers.tsv") if r["region"] == "primary"]
    out = []
    for change in CHANGES:
        rr = [r for r in rows if change == "all" or r["change"] == change]
        if not rr:
            continue
        c = collections.Counter(r["record"] for r in rr)
        no_gene = [r for r in rr if not int(r["walk_n"] or 0)]
        add = _rate(no_gene, lambda r: r["record"] == "transcript_or_translation")
        t2 = [r for r in rr if r["record"] == "transcript_or_translation" and r["tier2_verdict"] in SC.JUDGED
              and r["tier2_verdict"] != "copy"]
        t2e, t2r = _rate(t2, lambda r: r["tier2_verdict"] == "same"), _rate(t2, lambda r: r["tier2_verdict"] in SC.RIGHT)
        g1 = [r for r in rr if r["record"] == "gene" and r["walk_verdict"] in SC.JUDGED and r["walk_verdict"] != "copy"]
        g1e = _rate(g1, lambda r: r["walk_verdict"] == "same")
        out.append(dict(organism=org, scope=change, retired=len(rr), record_gene=c["gene"],
                        record_transcript_or_translation=c["transcript_or_translation"], record_none=c["none"],
                        second_tier_adds=add["rate"], second_tier_adds_lower=add["lower"],
                        second_tier_adds_upper=add["upper"], second_tier_of=add["n"],
                        second_tier_exact=t2e["rate"], second_tier_exact_lower=t2e["lower"],
                        second_tier_exact_upper=t2e["upper"], second_tier_right=t2r["rate"], second_tier_judged=t2e["n"],
                        gene_tier_includes_exact=g1e["rate"], gene_tier_lower=g1e["lower"],
                        gene_tier_upper=g1e["upper"], gene_tier_judged=g1e["n"]))
    return out


def record_ends(org, label):
    rows = [r for r in _read(org, label, "answers.tsv") if r["region"] == "primary" and r["record"] == "none"]
    out, bt = [], []
    for change in CHANGES:
        rr = [r for r in rows if change == "all" or r["change"] == change]
        if not rr:
            continue
        one = [r for r in rr if r["seq_class"] in ("one", "dominant")]
        op = [r for r in one if r["fold"] == "open"]
        gone = [r for r in rr if r["seq_class"] == "none"]
        res = dict(organism=org, scope=change, ids=len(rr))
        for key, sub, hit in (
                ("one_gene", rr, lambda r: r["seq_class"] in ("one", "dominant")),
                ("no_gene", rr, lambda r: r["seq_class"] == "none"),
                ("abstains", rr, lambda r: r["seq_class"] in ("unaligned", "no_sequence")),
                ("idtrack_reaches", op, lambda r: r.get("idtrack_verdict") == "same"),
                ("idtrack_other_gene", op, lambda r: r.get("idtrack_verdict") in ("touch", "elsewhere", "no_gene")),
                ("idtrack_nothing", op, lambda r: r.get("idtrack_route") in ("none", "", None)),
                ("place_reaches", one, lambda r: r["place_rule_verdict"] == "same" and r["place_rule_n"] == "1"),
                ("place_other_gene", one, lambda r: r["place_rule_verdict"] in ("touch", "elsewhere", "no_gene")),
                ("place_reaches_open", op, lambda r: r["place_rule_verdict"] == "same" and r["place_rule_n"] == "1"),
                ("place_other_gene_open", op, lambda r: r["place_rule_verdict"] in ("touch", "elsewhere", "no_gene")),
                ("idtrack_answers_gone", [r for r in gone if r["fold"] == "open"],
                 lambda r: r.get("idtrack_route") not in ("none", "", None)),
                ("place_answers_gone", gone, lambda r: int(r["place_rule_n"] or 0) > 0)):
            x = _rate(sub, hit)
            res.update({key: x["rate"], f"{key}_lower": x["lower"], f"{key}_upper": x["upper"], f"{key}_of": x["n"]})
        out.append(res)
    one = [r for r in rows if r["seq_class"] in ("one", "dominant")]
    for (old, new), n in sorted(collections.Counter((r["gene_biotype"], r["seq_named_biotype"]) for r in one).items(),
                                key=lambda kv: -kv[1]):
        bt.append(dict(organism=org, old_biotype=old, new_biotype=new, ids=n))
    return out, bt


def controls(org, label):
    rows = [r for r in _read(org, label, "controls.tsv") if r["group"] == "all" and r["kind"] == "all"]
    out = []
    for r in rows:
        out.append({k: r[k] for k in ("release", "target", "assembly", "target_assembly", "n", "abstain", "copies",
                                      "judged", "sens_right", "sens_same", "hard_judged", "hard_same", "hard_part",
                                      "hard_spec_right", "paralog_judged", "paralog_same", "antisense_judged",
                                      "antisense_same", "tandem_judged", "tandem_same")} | dict(organism=org))
    return out


def ranking(org, label):
    rows = [r for r in _read(org, label, "ranking.tsv") if r["region"] == "primary" and r["idtrack_status"] != "not_asked"]
    out = []
    for change in CHANGES:
        rr = [r for r in rows if change == "all" or r["change"] == change]
        for field in ("top_status", "idtrack_status", "rule_status", "name_status", "place_status", "identical_status",
                      "decided_by"):
            for v, n in sorted(collections.Counter(r[field] for r in rr).items()):
                out.append(dict(organism=org, scope=change, field=field, value=v, n=n, of=len(rr)))
        for (a, b), n in sorted(collections.Counter((r["top_status"], r["idtrack_status"]) for r in rr).items()):
            out.append(dict(organism=org, scope=change, field="top_status x idtrack_status", value=f"{a} x {b}", n=n,
                            of=len(rr)))
        diff = collections.Counter((r["idtrack_status"], r["rule_status"]) for r in rr
                                   if r["idtrack_status"] != r["rule_status"])
        for (a, b), n in sorted(diff.items()):
            out.append(dict(organism=org, scope=change, field="idtrack_status -> rule_status", value=f"{a} -> {b}", n=n, of=len(rr)))
    return out


def run(organisms, label):
    folder = os.path.join(summary_root(), f"summary_{label}")
    tables = collections.defaultdict(list)
    for org in organisms:
        tables["item4_a_calibration.tsv"] += calibration(org, label)
        tables["item4_b_tiers.tsv"] += tiers(org, label)
        ends, bt = record_ends(org, label)
        tables["item4_c_record_ends.tsv"] += ends
        tables["item4_c_biotypes.tsv"] += bt
        tables["item4_controls.tsv"] += controls(org, label)
        tables["item4_ranking.tsv"] += ranking(org, label)
    for name, rows in tables.items():
        _write(os.path.join(folder, name), rows)
    print(f"summary of {len(organisms)} organisms written to {folder}", flush=True)


def summary_root():
    """The scope's folder (beside the organisms' folders), or the thresholds file's sub-folder of it."""
    base = os.path.join(P.S.root(), "products", P.STATE["scope"])
    t = P.STATE["thresholds"]
    return base if t == "primary" else os.path.join(base, f"thresholds_{t}")


def main(argv=None):
    import argparse

    ap = argparse.ArgumentParser(prog="python -m idtrack_reproducibility.experiments.sequence.summary")
    ap.add_argument("--organism", action="append", default=[], required=True)
    ap.add_argument("--scope", default="pilot", choices=sorted(P.SCOPES))
    ap.add_argument("--label", required=True, help="IDTrack's version label, which names the outputs")
    a = ap.parse_args(argv)
    P.configure(a.scope, "primary")
    run(a.organism, a.label)

if __name__ == "__main__":
    main()
