"""The paper's tables of the sequence experiment across organisms (`products/<scope>/summary_<label>/`), from each
organism's scores of IDTrack's version `<label>` (`score.py`), every rate with its 95 % interval from a bootstrap over
lineages; per identifier first, per link beside it.

**Halves.** Every table that holds an answer of IDTrack is written per half (`fold`: `open`, `sealed`, `both` by
`fold.halves`, and `sealed_strict`, the stricter row, `stricter.halves`), every column of a row on the lines of its
half, each row with its judged lineages and the half's units left out as seen (`left_out`) and out of the stricter
row (`strict_left_out`). Such a table is written twice (`stricter.split`): the published file holds every row, with
IDTrack's columns (`of_idtrack`) only where the half is not held out (`fold.held_out`), and its sealed twin
(`<name>_sealed.tsv`) the rows of the halves held out, whole. The scope `last_step` is the step into the target: the
ids whose last release is the release just before it.

- `item4_a_calibration.tsv`: Ensembl's recorded links against its mapping score. Per identifier: the old gene's
  successors at the session that retires it, binned by the highest score among them (tenths), whether they include
  the gene its sequence names (`include_exact`) and whether every one is that gene or holds part of it
  (`every_right`); per link: exact and right. Within an assembly, across a change, and per pair of assemblies; beside
  the tenths, every row `all` and the pooled row `below_0.9` (the tenths 0.0 to 0.8; `BELOW`).
- `item4_b_tiers.tsv`: the retired ids by the tier of Ensembl's record that reaches the target (gene-level walk; the
  transcript- and translation-level record; none), and what the second tier adds: the ids it alone gives a successor,
  and how often that successor is right by sequence (`scopes`).
- `item4_c_record_ends.tsv` (and its twin): the ids with no recorded successor in either tier: the share with exactly
  one gene by sequence, with no gene, abstained; what IDTrack's best answer names there (the gene, another gene,
  nothing) and what the rule on gene models (place) names, with the answers where the sequence has no gene (harm).
- `item4_c_biotypes.tsv`: those ids with one gene by sequence, the old biotype against the new.
- `item4_controls.tsv`: the instrument's error per organism, every pair of control releases and both kinds pooled.
- `item4_gate0.tsv`: per organism, the retired ids on the primary assembly with no recorded successor in either tier
  (`retired_no_successor`, both halves) against gate 0 (`GATES`).
- `item4_check_single_high.tsv`: a single recorded successor at a score of 0.99 or more across a change of
  assembly, judged by sequence (`single_high`), per half.
- `item4_c_chain.tsv` (and its twin): item (c) where place is independent of the instrument: across a change of
  assembly that a chain file joins to the target release (`record_ends_chain`).
- `item4_check_single_high_parts.tsv`: those ids taken apart: what the sequence says of the old gene, the verdict,
  the pair of assemblies, biotypes, where the successor lies, names, the place instrument (`single_high_parts`).
- `item4_counts.tsv` (and its twin): per organism, half and scope: the retired ids by the tier of the record, those
  where it ends with one gene by sequence, and those IDTrack reads to that gene by an inferred link (`counts`).
- `item4_c_precision.tsv` (and its twin): where the record ends, IDTrack's inferred answers and the rule on gene
  models' answers as precision, and their silence where the sequence finds no gene (`precision`); each row with the
  organism's status at the gates (`gate`, `gates`).
- `item4_c_kinds.tsv` (and its twin): the ids where the record ends with one gene by sequence, split by what the old
  model was (`kind_of`), with what IDTrack and the rule on gene models answer in each part (`record_end_kinds`).
- `item4_cases.tsv`: two named cases, by the rule of `cases` (human; needs `--pubmed`), of the open half by rule.
- `item4_strict_sealed.tsv`: the sealed lineages left out of the stricter row, with the truths that judge one of their
  gene ids on the open half (`score.strict_out`).
All on the primary assembly; the other regions are in each organism's scores.
"""
import collections
import csv
import os

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import stricter as ST
from idtrack_reproducibility.experiments.sequence import pipeline as P
from idtrack_reproducibility.experiments.sequence import score as SC
from idtrack_reproducibility.experiments.sequence.instrument import NAMED

CHANGES = ("within", "across", "all")
UNIT = (lambda r: r["lineage"])
BELOW = ("below_0.9", 0.9)
"""The calibration's pooled row (`calibration`): its name and the score below which the tenths are pooled."""
GATES = {"gate0": {"retired_no_successor": 540}, "gate1": {"sens_same": 0.85, "hard_spec_right": 0.98}}
"""The gates an organism on which nothing was developed passes before it is judged, as the fold's log declares them
(its two `declared` rows of 2026-12-08), the one place their thresholds are held: gate 0, at least this many retired
gene ids on the primary assembly with no recorded successor (`item4_gate0.tsv`); gate 1, the instrument's sensitivity
on the control's own gene and its specificity against the hard negatives, each the lowest over the organism's controls
(`item4_controls.tsv`), at least these."""


def last_release(org):
    """The release just before the target among the releases of the organism's gene tables (`stricter.release_before`),
    as the tables write it."""
    from idtrack_reproducibility.harness import harness_lib as H

    return str(ST.release_before(H.gtf_releases(org), P.TARGET))


def scopes(rows, last):
    """[(scope, its rows)]: `CHANGES`, and `last_step`: the ids whose last release is `last`, the release just before
    the target."""
    return [(c, [r for r in rows if c == "all" or r["change"] == c]) for c in CHANGES] + [
        (ST.LAST_STEP, [r for r in rows if r["release"] == last])]


def strict_out(org, label):
    """The units left out of the stricter row (`score.strict_out`, `strict_sealed.tsv`), and its rows."""
    rows = _read(org, label, "strict_sealed.tsv")
    return {r["unit"] for r in rows}, rows


def halves(rows, strict):
    """`stricter.halves` of the lines, over lineages."""
    return ST.halves(rows, "sequence", UNIT, strict)


def of_idtrack(column):
    """Whether a column of a summary holds an answer of IDTrack (IDTrack's rates, a paired difference with it, the
    lines where its answer differs from another route's)."""
    return column.startswith(("idtrack", "paired_", "differ"))


def _read(org, label, name):
    p = os.path.join(P.results(org), f"scores_{label}", name)
    if not os.path.exists(p):
        raise SystemExit(f"{p}: missing (run the score step of {org} with --label {label})")
    with open(p) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _rate(rows, hit):
    k, n, r, lo, hi = SC.boot(rows, lambda x: x["lineage"], hit)
    return dict(k=k, n=n, rate=r, lower=lo, upper=hi, lineages=len({x["lineage"] for x in rows}))


def _columns(rows, first=()):
    cols = list(first)
    for r in rows:
        for k in r:
            if k not in cols:
                cols.append(k)
    return cols


def _write(path, rows, cols=None):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    cols = cols or _columns(rows)
    with open(path, "w") as fo:
        fo.write("\t".join(cols) + "\n")
        for r in rows:
            fo.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")


def in_decile(decile, row):
    """Whether an id or a link of score tenth `decile` (`score.score_decile`) counts in the calibration's row `row`:
    `all`, its own tenth, or the pooled row (`BELOW`), which holds the measured tenths below its score (0.0 to 0.8; an
    unmeasured or unscored link is in no tenth)."""
    if row == "all":
        return True
    if row == BELOW[0]:
        return decile not in ("unmeasured", "unscored") and float(decile) < BELOW[1]
    return decile == row


def calibration(org, label):
    """`item4_a_calibration.tsv`: per scope (change, pair of assemblies, all) and row of scores (`all`, each tenth of
    the highest score among an old gene's successors, and the pooled tenths below 0.9, `BELOW`), per identifier whether
    the successors include the gene the old gene's sequence names (`include_exact`) and whether every one is right
    (`every_right`), per link exact and right, each with its interval over lineages."""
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
        for dec in ["all"] + sorted({g["decile"] for g in genes}) + [BELOW[0]]:
            gg = [g for g in genes if (kind == "all" or g[kind] == sc) and in_decile(g["decile"], dec)]
            ll = [r for r in links if (kind == "all" or (r["change"] if kind == "change" else
                                                            f"{r['assembly']} to {r['target_assembly']}") == sc)
                  and in_decile(r["decile"], dec) and r["verdict"] in SC.JUDGED and r["verdict"] != "copy"]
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


def tiers(org, label, last=None):
    rows = [r for r in _read(org, label, "answers.tsv") if r["region"] == "primary"]
    out = []
    for change, rr in scopes(rows, last):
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


def _cell(key, rows, hit):
    """A rate's columns: the share (`<key>`), its interval, the lines it holds for (`_k`, an integer) of its lines
    (`_of`), and its judged lineages (`_units`)."""
    x = _rate(rows, hit)
    return {key: x["rate"], f"{key}_lower": x["lower"], f"{key}_upper": x["upper"], f"{key}_k": x["k"],
            f"{key}_of": x["n"], f"{key}_units": x["lineages"]}


def record_ends(org, label, strict=frozenset(), last=None):
    """The ids with no recorded successor in either tier (`item4_c_record_ends.tsv`), per scope (`scopes`) and half
    (`stricter.HALVES`), every column on the lines of its half: the share whose sequence names one gene, no gene, or
    abstains; on the ids with one gene, what IDTrack's best answer is and what the rule on gene models (place)
    names, both read by one rule (`score.reaches`: exactly that gene; `includes`: that gene among others); where the
    sequence finds no gene, how often each answers. Each row with the half's units left out as seen
    and out of the stricter row. The old biotype against the new (`item4_c_biotypes.tsv`), every line."""
    rows = [_ints(r) for r in _read(org, label, "answers.tsv") if r["region"] == "primary" and r["record"] == "none"]
    out, bt = [], []
    for half, rows_h, gone, sleft in halves(rows, strict):
        for change, rr in scopes(rows_h, last):
            if not rr:
                continue
            one = [r for r in rr if r["seq_class"] in ("one", "dominant")]
            no = [r for r in rr if r["seq_class"] == "none"]
            res = dict(organism=org, scope=change, fold=half, ids=len(rr), units=FO.judged_units(rr, UNIT),
                       left_out=gone, strict_left_out=sleft)
            for key, sub, hit in (
                    ("one_gene", rr, lambda r: r["seq_class"] in ("one", "dominant")),
                    ("no_gene", rr, lambda r: r["seq_class"] == "none"),
                    ("abstains", rr, lambda r: r["seq_class"] in ("unaligned", "no_sequence")),
                    ("idtrack_reaches", one, lambda r: SC.reaches(r, "idtrack")),
                    ("idtrack_includes", one, lambda r: SC.outcome(r, "idtrack") == "includes"),
                    ("idtrack_other_gene", one,
                     lambda r: r.get("idtrack_verdict") in ("touch", "elsewhere", "no_gene")),
                    ("idtrack_nothing", one, lambda r: r.get("idtrack_route") in ("none", "", None)),
                    ("idtrack_part", one, lambda r: r.get("idtrack_verdict") == "part"),
                    ("idtrack_copy", one, lambda r: r.get("idtrack_verdict") == "copy"),
                    ("place_reaches", one, lambda r: SC.reaches(r, "place_rule")),
                    ("place_includes", one, lambda r: SC.outcome(r, "place_rule") == "includes"),
                    ("place_other_gene", one, lambda r: r["place_rule_verdict"] in ("touch", "elsewhere", "no_gene")),
                    ("idtrack_answers_gone", no, lambda r: r.get("idtrack_route") not in ("none", "", None)),
                    ("place_answers_gone", no, lambda r: r["place_rule_n"] > 0)):
                res.update(_cell(key, sub, hit))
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


def gates(org, count_rows, control_rows):
    """(the organism's row of `item4_gate0.tsv`, its status at the gates). Gate 0 reads the retired ids on the primary
    assembly with no recorded successor in either tier, both halves (`counts`: scope `all`, `record_none`); gate 1 the
    lowest of each column of `GATES["gate1"]` over the organism's controls (`controls`), a control without a measured
    value left out and an organism with none failing it. The status is `passed`, or the gates that failed (`gate0`,
    `gate1`, `gate0+gate1`). Each threshold is read from `GATES`; the rule is the same for every organism, and the paper
    reads it for those on which nothing was developed."""
    both = next(r for r in count_rows if r["scope"] == "all" and r["fold"] == "both")
    n, floor = int(both["record_none"]), GATES["gate0"]["retired_no_successor"]
    failed = [] if n >= floor else ["gate0"]
    for col, bar in GATES["gate1"].items():
        values = [float(r[col]) for r in control_rows if r.get(col) not in ("", None)]
        if not values or min(values) < bar:
            failed.append("gate1")
            break
    row = dict(organism=org, retired_no_successor=n, at_least=floor, gate0="failed" if "gate0" in failed else "passed")
    return row, "+".join(failed) or "passed"


def single_high(org, label):
    """The check of a single recorded successor at a high score (`item4_check_single_high.tsv`): the retired ids whose
    session crosses a change of assembly, with exactly one recorded successor there, scored 0.99 or more by Ensembl,
    on the primary assembly; whether that successor is the gene the old gene's sequence names (`exact`) or that gene
    or one holding part of its sequence (`right`), of those the sequence judges (its abstentions apart); on every half
    of the fold (`fold.halves`; no answer of IDTrack is involved, so every row is published), every biotype and
    protein-coding genes alone. The same share on the denominator of `item4_a_calibration.tsv` (`named_exact`: the ids
    whose sequence names one gene), and beside it every id across a change whose sequence names one gene, at any
    score, by the number of its recorded successors (`across_*`: one successor and whether it is that gene; several,
    whether they include it, and how many links they hold)."""
    every = [r for r in _read(org, label, "links.tsv") if r["change"] == "across" and r["x_region"] == "primary"]
    links = [r for r in every if r["successors"] == "1" and r["score"] not in ("", None) and float(r["score"]) >= 0.99]
    # beside it, every id across a change whose sequence names one gene, by the number of its recorded successors
    by_x = collections.defaultdict(list)
    for r in every:
        if r["x_class"] in NAMED:
            by_x[(r["x"], r["L"], r["T"])].append(r)
    groups = dict((h, xx) for h, xx, _ in FO.halves(list(by_x.values()), "sequence", lambda v: v[0]["lineage"]))
    out = []
    for fold, lk, gone in FO.halves(links, "sequence", UNIT):
        for grp in ("all", "protein_coding"):
            rr = [r for r in lk if grp == "all" or r["group"] == grp]
            xs = [v for v in groups[fold] if grp == "all" or v[0]["group"] == grp]
            several = [v for v in xs if len(v) > 1]
            one = [v for v in xs if len(v) == 1]
            context = dict(across_named_ids=len(xs), across_one_successor=len(one),
                           across_one_successor_exact=sum(v[0]["verdict"] == "same" for v in one),
                           across_several_successors=len(several),
                           across_several_include_exact=sum(any(r["verdict"] == "same" for r in v) for v in several),
                           across_several_links=sum(len(v) for v in several))
            judged = [r for r in rr if r["verdict"] in SC.JUDGED]
            ex, ri = _rate(judged, lambda r: r["verdict"] == "same"), _rate(judged, lambda r: r["verdict"] in SC.RIGHT)
            # on the denominator of `item4_a_calibration.tsv`: the ids whose sequence names one gene
            nm = _rate([r for r in judged if r["x_class"] in NAMED], lambda r: r["verdict"] == "same")
            out.append(dict(organism=org, fold=fold, biotype_group=grp, ids=len(rr), abstained=len(rr) - len(judged),
                            judged=ex["n"], exact=ex["k"], exact_share=ex["rate"], exact_lower=ex["lower"],
                            exact_upper=ex["upper"], right=ri["k"], right_share=ri["rate"], right_lower=ri["lower"],
                            right_upper=ri["upper"], lineages=ex["lineages"], left_out=gone, named=nm["n"],
                            named_exact=nm["k"], named_exact_share=nm["rate"], named_exact_lower=nm["lower"],
                            named_exact_upper=nm["upper"], **context))
    return out


def seq_part(cls):
    """What the sequence says of an old gene at the session's other side, in five parts: `named` (one gene), `copies`
    (a multi-copy gene's equal copies in several genes), `none` (aligned, no gene there), `unclear` (genes held, none
    told), `abstains` (no transcript aligned or read)."""
    if cls in NAMED:
        return "named"
    if cls in ("copies", "none"):
        return cls
    return "abstains" if cls in ("unaligned", "no_sequence", "") else "unclear"


def _places(s):
    """[(sequence, start, end)] of the instrument's `places` column (`<seq>:<strand>:<start>-<end>;...`)."""
    out = []
    for p in filter(None, (s or "").split(";")):
        seq, _, span = p.rsplit(":", 2)
        a, b = span.split("-")
        out.append((seq, int(a), int(b)))
    return out


def distance_class(gene, places):
    """Where a gene of the target (a GTF gene row) lies from the old gene's aligned places at the target: `overlap`,
    `within_100kb`, `within_1mb`, `farther` (same sequence), `other_sequence`, `no_place` (no aligned place or no
    such gene)."""
    if not gene or not places:
        return "no_place"
    best = None
    for seq, a, b in places:
        if seq != gene["seqname"]:
            continue
        d = max(0, max(a, int(gene["start"])) - min(b, int(gene["end"])))
        best = d if best is None else min(best, d)
    if best is None:
        return "other_sequence"
    return "overlap" if best == 0 else "within_100kb" if best <= 100_000 else "within_1mb" if best <= 1_000_000 \
        else "farther"


DISTANCES = ("overlap", "within_100kb", "within_1mb", "farther", "other_sequence", "no_place")


def _sequence_rows(org, keys):
    """{(gene, release, target): row of the instrument's table} for the keys asked."""
    import gzip

    out = {}
    with gzip.open(os.path.join(P.results(org), "sequence.tsv.gz"), "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            k = (r["gene_id"], r["release"], r["target"])
            if k in keys:
                out[k] = r
    return out


def single_high_parts(org, label):
    """The ids of `single_high` taken apart (`item4_check_single_high_parts.tsv`; both halves, every biotype): per
    pair of assemblies (and all pairs) and per what the sequence says of the old gene at the session's other side
    (`seq_part`) and the verdict on Ensembl's one successor: the ids and lineages; their biotype groups; where the
    successor lies from the old gene's aligned places (`distance_class`); how many of the sequence's genes and of the
    successors carry the old gene's name; and the place instrument's verdict on the successor (the chain-lifted old
    model against the gene models, independent of the alignment where the assembly changed)."""
    from idtrack_reproducibility.harness import harness_lib as H

    links = [r for r in _read(org, label, "links.tsv")
             if r["change"] == "across" and r["successors"] == "1" and r["x_region"] == "primary"
             and r["score"] not in ("", None) and float(r["score"]) >= 0.99]
    seq = _sequence_rows(org, {(r["x"], r["L"], r["T"]) for r in links})
    genes = {}

    def gtf(rel):
        if rel not in genes:
            genes[rel] = H.gtf_genes(org, int(rel)) or {}
        return genes[rel]

    rows = []
    for r in links:
        q = seq.get((r["x"], r["L"], r["T"]), {})
        old = gtf(r["L"]).get(r["x"], {}).get("gene_name", "")
        named = (q.get("named") or "").split(";")[0]
        rows.append(dict(lineage=r["lineage"], pair=f"{r['assembly']} to {r['target_assembly']}",
                         part=seq_part(r["x_class"]), verdict=r["verdict"], group=r["group"], place=r["place"],
                         where=distance_class(gtf(r["T"]).get(r["y"]), _places(q.get("places"))),
                         named_keeps_name=int(bool(old and named and gtf(r["T"]).get(named, {}).get("gene_name") == old)),
                         successor_keeps_name=int(bool(old and gtf(r["T"]).get(r["y"], {}).get("gene_name") == old))))
    groups = sorted({r["group"] for r in rows})
    places = sorted({r["place"] for r in rows})
    out = []
    for pair in ["all"] + sorted({r["pair"] for r in rows}):
        pr = [r for r in rows if pair == "all" or r["pair"] == pair]
        for (part, verdict), n in sorted(collections.Counter((r["part"], r["verdict"]) for r in pr).items()):
            rr = [r for r in pr if r["part"] == part and r["verdict"] == verdict]
            row = dict(organism=org, pair=pair, seq_part=part, verdict=verdict, ids=n,
                       lineages=len({r["lineage"] for r in rr}))
            row.update({f"group_{g}": sum(r["group"] == g for r in rr) for g in groups})
            row.update({f"successor_{d}": sum(r["where"] == d for r in rr) for d in DISTANCES})
            row.update(named_keeps_name=sum(r["named_keeps_name"] for r in rr),
                       successor_keeps_name=sum(r["successor_keeps_name"] for r in rr))
            row.update({f"place_{p}": sum(r["place"] == p for r in rr) for p in places})
            out.append(row)
    return out


def _gene_bases(org):
    """{gene of the target release: its merged exon bases} of the place instrument's gene models."""
    import gzip

    from idtrack_reproducibility.experiments.sequence import place as PL

    out = {}
    with gzip.open(PL.exon_table(org, P.TARGET), "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out[r["gene_id"]] = int(r["bases"])
    return out


def _hits(s):
    out = {}
    for h in filter(None, (s or "").split(";")):
        g, b = h.rsplit(":", 1)
        out[g] = int(b)
    return out


KINDS = ("identical_transcript", "within_larger_gene", "like_extent")


def kind_of(gene, identical, held, gene_bases, min_share):
    """What the old model was, for an id with no recorded successor whose sequence names one gene of the target release
    (`gene`), the first that applies: `identical_transcript` (that gene holds a transcript of identical sequence),
    `within_larger_gene` (the old gene's aligned bases it holds cover less than `min_share` of its own exon bases: the
    old model lies within a larger gene), `like_extent` (they cover at least that share: a model of about the gene's
    extent, with no identical transcript)."""
    if gene in identical:
        return "identical_transcript"
    if not gene_bases:
        raise ValueError(f"{gene}: no exon bases in the gene models the instrument named it from")
    if held / gene_bases < min_share:
        return "within_larger_gene"
    return "like_extent"


def _outcome_columns(rows, route, key):
    """The shares of `score.outcome` for one route on lines whose sequence names one gene: `exact`, `includes`, `part`,
    `wrong`, `none` (no answer), each with its interval over lineages."""
    out = {}
    for o in ("exact", "includes", "part", "wrong", "none"):
        x = _rate(rows, lambda r, o=o: SC.outcome(r, route) == o)
        out.update({f"{key}_{o}": x["k"], f"{key}_{o}_share": x["rate"], f"{key}_{o}_lower": x["lower"],
                    f"{key}_{o}_upper": x["upper"]})
    return out


def record_end_kinds(org, label, strict=frozenset(), last=None):
    """The ids where the record ends and the sequence names one gene, split by what the old model was (`kind_of`;
    `item4_c_kinds.tsv`): per scope (`scopes`), kind and half (`stricter.HALVES`), on the lines of the half: the ids
    and their share of the class, the old gene's biotype group and the gene's biotype, what IDTrack answers there and
    what the rule on gene models answers, by the outcomes of `score.outcome`."""
    th = P.thresholds()[0]
    rows = [_ints(r) for r in _read(org, label, "answers.tsv")
            if r["region"] == "primary" and r["record"] == "none" and r["seq_class"] in NAMED
            and r["seq_named"] and ";" not in r["seq_named"]]
    seq = _sequence_rows(org, {(r["gene_id"], r["release"], str(P.TARGET)) for r in rows})
    gb = _gene_bases(org)
    for r in rows:
        g = r["seq_named"]
        held = _hits(seq.get((r["gene_id"], r["release"], str(P.TARGET)), {}).get("hits")).get(g, 0)
        r["kind"] = kind_of(g, set((r["identical"] or "").split(";")), held, gb.get(g, 0), th["gene"]["min_share"])
    out = []
    for half, rows_h, gone, sleft in halves(rows, strict):
        for change, rr in scopes(rows_h, last):
            if not rr:
                continue
            for kind in KINDS:
                x = _rate(rr, lambda r, kind=kind: r["kind"] == kind)
                kk = [r for r in rr if r["kind"] == kind]
                res = dict(organism=org, scope=change, kind=kind, fold=half, ids=x["k"], of=x["n"], share=x["rate"],
                           share_lower=x["lower"], share_upper=x["upper"], lineages=FO.judged_units(kk, UNIT),
                           left_out=gone, strict_left_out=sleft,
                           old_protein_coding=sum(r["group"] == "protein_coding" for r in kk),
                           gene_protein_coding=sum(r["seq_named_biotype"] == "protein_coding" for r in kk))
                res.update(_outcome_columns(kk, "idtrack", "idtrack"))
                res.update(_outcome_columns(kk, "place_rule", "place"))
                out.append(res)
    return out


def precision(org, label, strict=frozenset(), last=None):
    """Trust said as precision, where the record ends in both tiers (`item4_c_precision.tsv`; primary assembly), per
    scope (`scopes`) and half (`stricter.HALVES`), on the lines of the half. On the ids whose sequence names exactly
    one gene of the target release: of IDTrack's answers by an inferred link, the share that is exactly that gene
    (`exact`), that gene among others (`includes`), a gene holding part of its sequence (`part`), a gene holding an
    equal copy of a multi-copy gene (`copy`), another gene (`other_gene`); the same of the rule on gene models'
    answers. On the ids whose sequence finds no gene at the target release: the share for which IDTrack gives no
    answer (`idtrack_silent`), and the rule on gene models (`place_silent`). Each population with its judged lineages
    (`_units`)."""
    rows = [_ints(r) for r in _read(org, label, "answers.tsv") if r["region"] == "primary" and r["record"] == "none"]

    def kind(r, route):
        v = r[f"{route}_verdict"]
        if v == "same":
            return "exact" if r[f"{route}_n"] == 1 else "includes"
        return {"part": "part", "copy": "copy"}.get(v, "other_gene")

    out = []
    for half, rows_h, gone, sleft in halves(rows, strict):
        for change, rr in scopes(rows_h, last):
            if not rr:
                continue
            one = [r for r in rr if r["seq_class"] in NAMED and r["seq_named"] and ";" not in r["seq_named"]]
            inf = [r for r in one if r["idtrack_n"] and r["idtrack_route"] == "inferred"]
            ans = [r for r in one if r["place_rule_n"]]
            res = dict(organism=org, scope=change, fold=half, left_out=gone, strict_left_out=sleft,
                       one_gene=len(one), one_gene_units=FO.judged_units(one, UNIT),
                       idtrack_answers_inferred=len(inf), idtrack_answers_inferred_units=FO.judged_units(inf, UNIT),
                       idtrack_answers_recorded=sum(1 for r in one
                                                    if r["idtrack_n"] and r["idtrack_route"] == "recorded"),
                       idtrack_silent_one_gene=sum(1 for r in one if not r["idtrack_n"]),
                       place_answers=len(ans), place_answers_units=FO.judged_units(ans, UNIT))
            for route, key, sub in (("idtrack", "idtrack", inf), ("place_rule", "place", ans)):
                for k in ("exact", "includes", "part", "copy", "other_gene"):
                    x = _rate(sub, lambda r, k=k, route=route: kind(r, route) == k)
                    res.update({f"{key}_{k}": x["k"], f"{key}_{k}_share": x["rate"], f"{key}_{k}_lower": x["lower"],
                                f"{key}_{k}_upper": x["upper"]})
            gone_rows = [r for r in rr if r["seq_class"] == "none"]
            for key, route in (("idtrack_silent", "idtrack"), ("place_silent", "place_rule")):
                x = _rate(gone_rows, lambda r, route=route: not r[f"{route}_n"])
                res.update({key: x["k"], f"{key}_of": x["n"], f"{key}_units": x["lineages"], f"{key}_share": x["rate"],
                            f"{key}_lower": x["lower"], f"{key}_upper": x["upper"]})
            out.append(res)
    return out


def counts(org, label, strict=frozenset(), last=None):
    """The retired ids counted per half (`stricter.HALVES`) and scope (`all`; `last_step`: the ids whose last release
    is the release just before the target) (`item4_counts.tsv`): over every region and on the primary assembly, and on
    the primary assembly: those for which Ensembl's gene-level record names a successor at the target (`record_gene`),
    those for which only the transcript- and translation-level record does (`record_second_tier_only`), those with no
    recorded successor in either tier (`record_none`) and of these the ids whose sequence names exactly one gene of
    the target (`record_none_one_gene`); with the ids IDTrack reads to exactly that gene by an inferred link
    (`idtrack_inferred_exact`) or to it among others (`idtrack_inferred_includes`). The record's columns are
    published for every half and organism; IDTrack's columns of a half held out lie in the sealed twin."""
    every = _read(org, label, "answers.tsv")
    out = []
    for half, rows_h, gone, sleft in halves(every, strict):
        for scope, sub_every in (("all", rows_h), (ST.LAST_STEP, [r for r in rows_h if r["release"] == last])):
            sub = [r for r in sub_every if r["region"] == "primary"]
            c = collections.Counter(r["record"] for r in sub)
            one = [r for r in sub if r["record"] == "none" and r["seq_class"] in NAMED and r["seq_named"]
                   and ";" not in r["seq_named"]]
            inf = [r for r in one if r["idtrack_route"] == "inferred" and r["idtrack_verdict"] == "same"]
            out.append(dict(organism=org, scope=scope, fold=half, retired_every_region=len(sub_every),
                            retired_primary=len(sub), units=FO.judged_units(sub, UNIT), left_out=gone,
                            strict_left_out=sleft, record_gene=c["gene"],
                            record_second_tier_only=c["transcript_or_translation"], record_none=c["none"],
                            record_none_one_gene=len(one),
                            idtrack_inferred_exact=sum(1 for r in inf if r["idtrack_n"] == "1"),
                            idtrack_inferred_includes=sum(1 for r in inf if r["idtrack_n"] not in ("", "0", "1"))))
    return out


def _ints(r):
    for k in ("idtrack_n", "place_rule_n", "history_n", "walk_n", "tier2_n", "symbol_n"):
        r[k] = int(r.get(k) or 0)
    return r


def chained(org):
    """{(assembly, assembly of the target)} joined by Ensembl's chain files (directly or through one assembly: the
    place instrument's own paths, `harness.assembly_map.Mapper.path`)."""
    from idtrack_reproducibility.harness import assembly_map as AM
    from idtrack_reproducibility.harness import harness_lib as H

    asm, mapper = H.gtf_assemblies(org), AM.Mapper(org)
    target = asm[P.TARGET]
    return {a for a in set(asm.values()) if a != target and mapper.path(a, target)}, asm


def record_ends_chain(org, label, strict=frozenset()):
    """Item (c) where place is independent of the instrument (`item4_c_chain.tsv`), per half (`stricter.HALVES`):
    retired ids of the half on the primary assembly whose last release lies on another assembly than the target
    release and is joined to it by a chain file, with no recorded successor in either tier. Where the sequence names
    exactly one gene (class `one` or `dominant`): IDTrack's answer (`reaches`: exactly that gene; `other`: an answer
    without it, or with it among others; `nothing`: no answer) beside the rule on gene models (the place instrument's
    answer, read the same way); the paired difference of the shares that reach the gene, with its interval from a
    bootstrap over lineages; where the two answers differ and at least one answers, which is exactly right. Where the
    sequence finds no gene (class `none`): how often each answers at all."""
    ok, asm = chained(org)
    every = [_ints(r) for r in _read(org, label, "answers.tsv")
             if r["region"] == "primary" and r["record"] == "none" and asm.get(int(r["release"])) in ok]
    return [_chain_row(org, ok, half, rows, left, sleft) for half, rows, left, sleft in halves(every, strict)]


def _chain_row(org, ok, half, rows, left, sleft):
    """One half's row of `record_ends_chain`."""
    one = [r for r in rows if r["seq_class"] in ("one", "dominant") and ";" not in r["seq_named"]]
    gone = [r for r in rows if r["seq_class"] == "none"]

    def state(r, route):
        o = SC.outcome(r, route)
        return "reaches" if o == "exact" else ("nothing" if o == "none" else "other")

    out = dict(organism=org, fold=half, assemblies=";".join(sorted(ok)), ids=len(rows),
               units=FO.judged_units(rows, UNIT), left_out=left, strict_left_out=sleft, one_gene=len(one),
               one_gene_units=FO.judged_units(one, UNIT), no_gene=len(gone))
    for route, key in (("idtrack", "idtrack"), ("place_rule", "place")):
        for st in ("reaches", "other", "nothing"):
            x = _rate(one, lambda r, route=route, st=st: state(r, route) == st)
            out.update({f"{key}_{st}": x["k"], f"{key}_{st}_share": x["rate"], f"{key}_{st}_lower": x["lower"],
                        f"{key}_{st}_upper": x["upper"]})
        # `other` split by the outcome of `score.outcome`: the gene among others, a gene holding part of the old
        # gene's sequence, another gene (or a copy of a multi-copy gene)
        oc = collections.Counter(SC.outcome(r, route) for r in one)
        out.update({f"{key}_other_includes": oc["includes"], f"{key}_other_part": oc["part"],
                    f"{key}_other_wrong": oc["wrong"]})
        # precision: of the lines it answers, the share whose answer is exactly the sequence's gene
        p = _rate([r for r in one if state(r, route) != "nothing"], lambda r, route=route: state(r, route) == "reaches")
        out.update({f"{key}_precision": p["rate"], f"{key}_precision_lower": p["lower"],
                    f"{key}_precision_upper": p["upper"]})
        g = _rate(gone, lambda r, route=route: SC.outcome(r, route) != "none")
        out.update({f"{key}_answers_where_no_gene": g["k"], f"{key}_answers_where_no_gene_share": g["rate"],
                    f"{key}_answers_where_no_gene_lower": g["lower"], f"{key}_answers_where_no_gene_upper": g["upper"]})
    pa, pb, d, lo, hi = SC.paired_boot(one, "idtrack", "place_rule", lambda o: o == "exact")
    out.update(paired_idtrack=pa, paired_place=pb, paired_difference=d, paired_lower=lo, paired_upper=hi)
    differ = [r for r in one if (r["idtrack_best"] or "") != (r["place_rule"] or "")
              and (r["idtrack_n"] or r["place_rule_n"])]
    c = collections.Counter((state(r, "idtrack") == "reaches", state(r, "place_rule") == "reaches") for r in differ)
    out.update(differ=len(differ), differ_idtrack_right=c[(True, False)], differ_place_right=c[(False, True)],
               differ_neither_right=c[(False, False)])
    return out


def pubmed_counts(path):
    """{NCBI gene id: number of PubMed articles} of NCBI's gene2pubmed (human rows, tax id 9606)."""
    import gzip

    n = collections.Counter()
    with gzip.open(path, "rt") as fh:
        next(fh)
        for line in fh:
            if line.startswith("9606\t"):
                n[line.split("\t", 2)[1]] += 1
    return n


def cases(org, label, pubmed):
    """Two named cases, chosen by a rule fixed before they were looked at (`item4_cases.tsv`); human, open half,
    primary assembly. (A) A retired id the gene-level record leaves without a successor and the transcript and
    translation tier carries, at the target release, to exactly one gene, the one its sequence names exactly. (B) A
    retired id with no recorded successor in either tier whose sequence names exactly one gene that the rule on gene
    models names too, alone. Among the candidates of each, the one whose gene at the target release has most articles in
    NCBI's gene2pubmed (Ensembl gene id to NCBI gene id by HGNC's complete set), ties broken by the smaller gene id.
    Each with the size of its class and its rank."""
    from idtrack_reproducibility import config as CFG

    rows = [_ints(r) for r in _read(org, label, "answers.tsv") if r["region"] == "primary" and r["fold"] == "open"]
    hgnc = {}
    with open(os.path.join(CFG.get().truth, org, "hgnc", "hgnc_complete_set.txt")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("ensembl_gene_id") and r.get("entrez_id"):
                hgnc[r["ensembl_gene_id"]] = (r["entrez_id"], r["symbol"])
    pm = pubmed_counts(pubmed)
    seqrows = {}
    import gzip
    with gzip.open(os.path.join(P.results(org), "sequence.tsv.gz"), "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["target"] == str(P.TARGET):
                seqrows[(r["gene_id"], r["release"])] = r
    single = lambda r: r["seq_class"] in ("one", "dominant") and r["seq_named"] and ";" not in r["seq_named"]  # noqa: E731
    classes = {
        "A_second_tier_only": [r for r in rows if r["record"] == "transcript_or_translation" and single(r)
                               and r["tier2"] == r["seq_named"]],
        "B_record_ends_place_agrees": [r for r in rows if r["record"] == "none" and single(r)
                                       and r["place_rule"] == r["seq_named"]],
    }
    out = []
    for name, cand in classes.items():
        ranked = sorted(cand, key=lambda r: (-pm.get(hgnc.get(r["seq_named"], ("", ""))[0], 0), r["gene_id"]))
        for rank, r in enumerate(ranked[:5], 1):
            sq = seqrows.get((r["gene_id"], r["release"]), {})
            out.append(dict(organism=org, case=name, rank=rank, class_size=len(cand), gene_id=r["gene_id"],
                            last_release=r["release"], change=r["change"], old_name=r["name"],
                            old_biotype=r["gene_biotype"], gene_at_target=r["seq_named"],
                            name_at_target=hgnc.get(r["seq_named"], ("", ""))[1], new_biotype=r["seq_named_biotype"],
                            pubmed_articles=pm.get(hgnc.get(r["seq_named"], ("", ""))[0], 0),
                            tier2_next=r["tier2_next"], place_rule=r["place_rule"],
                            idtrack_best=r["idtrack_best"], idtrack_route=r["idtrack_route"],
                            identical_transcript=int(r["seq_named"] in (r["identical"] or "").split(";")),
                            transcripts=sq.get("n_transcripts", ""), aligned=sq.get("n_aligned", ""),
                            identity_min=sq.get("identity_min", ""), sequence_hits=sq.get("hits", "")))
    return out


SEALED_TABLES = ("item4_counts.tsv", "item4_c_precision.tsv", "item4_c_kinds.tsv", "item4_c_chain.tsv",
                 "item4_c_record_ends.tsv")
"""The tables that hold IDTrack's answers beside the record's: each written with its sealed twin
(`stricter.split`; the columns of IDTrack, `of_idtrack`)."""
GATE0_TABLE = "item4_gate0.tsv"
"""Gate 0 per organism (`gates`)."""
STRICT_TABLE = "item4_strict_sealed.tsv"
"""The sealed lineages left out of the stricter row, every organism (`score.strict_out`)."""


def run(organisms, label, pubmed=None):
    folder = os.path.join(summary_root(), f"summary_{label}")
    tables = collections.defaultdict(list)
    for org in organisms:
        strict, strict_rows = strict_out(org, label)
        last = last_release(org)
        tables[STRICT_TABLE] += strict_rows
        tables["item4_check_single_high.tsv"] += single_high(org, label)
        tables["item4_check_single_high_parts.tsv"] += single_high_parts(org, label)
        count_rows, control_rows = counts(org, label, strict, last), controls(org, label)
        gate0, status = gates(org, count_rows, control_rows)
        tables["item4_counts.tsv"] += count_rows
        tables[GATE0_TABLE].append(gate0)
        tables["item4_c_precision.tsv"] += [r | {"gate": status} for r in precision(org, label, strict, last)]
        tables["item4_c_kinds.tsv"] += record_end_kinds(org, label, strict, last)
        tables["item4_c_chain.tsv"] += record_ends_chain(org, label, strict)
        if pubmed and org == "homo_sapiens":
            tables["item4_cases.tsv"] += cases(org, label, pubmed)
        tables["item4_a_calibration.tsv"] += calibration(org, label)
        tables["item4_b_tiers.tsv"] += tiers(org, label, last)
        ends, bt = record_ends(org, label, strict, last)
        tables["item4_c_record_ends.tsv"] += ends
        tables["item4_c_biotypes.tsv"] += bt
        tables["item4_controls.tsv"] += control_rows
    for name, rows in tables.items():
        cols = _columns(rows, ST.EXCLUDED_COLS if name == STRICT_TABLE else ())
        if name in SEALED_TABLES:
            rows, sealed = ST.split(rows, columns=of_idtrack)
            _write(ST.sealed_name(os.path.join(folder, name)), sealed, cols)
        _write(os.path.join(folder, name), rows, cols)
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
    ap.add_argument("--pubmed", help="NCBI's gene2pubmed.gz (the record experiment's store): ranks the named cases")
    a = ap.parse_args(argv)
    P.configure(a.scope, "primary")
    run(a.organism, a.label, a.pubmed)

if __name__ == "__main__":
    main()
