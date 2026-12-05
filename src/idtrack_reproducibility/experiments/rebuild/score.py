"""Score the rebuilt links of one organism against Ensembl's record, from the stored step tables (`step.py`).

The unit of a question is a gene id a step retires; the unit of recall is a recorded gene event from a retired id to
a gene of the new release; the unit of agreement is a link a rule proposes. Every rate is given with a Wilson
interval and with a bootstrap over release steps (the steps resampled with replacement, `BOOT` times, seeded).
Every table of the rules' scores (`rules.tsv`, `recall_by_class.tsv`, `outcomes.tsv`, `by_step.tsv`) is written for
the open half, the sealed half and both (`fold.halves` over the questions' and events' lineage units; column `fold`),
each row with its judged units (`judged_units`, the lineages of the cell) and the lineages left out of the sealed half
as seen (`seen_left_out`); no answer of IDTrack is read, so every half is published. Each half draws its bootstraps
from its own generator of the seed. The record's tiers (`tiers.tsv`, by the questions' fold) and the control (no
answer of anything but the rules on genes whose identity is known; it draws after the open half) read both halves;
the seeded samples of disagreements are drawn from the open half. Within an assembly the agreement of a rule by place
with the record is not independent of place: Ensembl's own mapping uses exon overlap.

A link's verdict: `tier1` (the gene-level record links the two ids), `tier2` (only the transcript- or
translation-level record does), `elsewhere` (the record gives the retired id another successor and not this gene),
`silent` (the record gives the id no successor at either tier: a candidate for a hole of the record, to be judged by
sequence). A question's outcome per rule: `same` (the rule's genes are the tier-1 successors), `part` (some of
them, or more), `other` (none of them), `missed` (the rule links nothing, the record has a successor), `hole`
(the rule links, the record has none at either tier), `none` (neither).

Writes `products/<organism>/scores/`: `tiers.tsv`, `rules.tsv` (recall and agreement per rule and stratum),
`outcomes.tsv`, `by_step.tsv` (the leave-one-step-out picture), `control.tsv`, `tier2_rule.tsv`, `samples_*.tsv`
(seeded samples of the disagreements, with both genes' places and names), and `summary.json`.

    python -m idtrack_reproducibility.experiments.rebuild.score --organism homo_sapiens
"""
import argparse
import glob
import json
import os
import random

import numpy as np

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import sealed_twin as SV
from idtrack_reproducibility.experiments.rebuild import step as ST
from idtrack_reproducibility.harness import harness_lib as H

BOOT = 1000
SEED = 20261130
EXPERIMENT = "rebuild"
SAMPLE = 25
SCORE_BINS = [(1.0, 1.01, "1"), (0.9, 1.0, "0.9-1"), (0.5, 0.9, "0.5-0.9"), (0.0, 0.5, "<0.5")]


def load(organism):
    import pandas as pd

    d = os.path.join(ST.products(organism), "steps")
    out = {}
    for name in ("questions", "links", "events", "control"):
        parts = [pd.read_parquet(p) for p in sorted(glob.glob(os.path.join(d, f"*.{name}.parquet")))]
        parts = [p for p in parts if len(p)]
        out[name] = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
    info = [pd.read_csv(p, sep="\t") for p in sorted(glob.glob(os.path.join(d, "*.info.tsv")))]
    out["info"] = pd.concat(info, ignore_index=True) if info else pd.DataFrame()
    return out


def ratio(k_by_step, n_by_step, rng):
    """(rate, Wilson low, high, bootstrap low, high) of sum k / sum n, the bootstrap over steps."""
    k, n = np.asarray(k_by_step, float), np.asarray(n_by_step, float)
    K, N = k.sum(), n.sum()
    if N == 0:
        return dict(k=0, n=0, rate=None, wilson=None, boot=None)
    lo, hi = H.wilson(int(K), int(N))
    if len(k) > 1:
        idx = rng.integers(0, len(k), size=(BOOT, len(k)))
        num, den = k[idx].sum(1), n[idx].sum(1)
        b = num[den > 0] / den[den > 0]
        blo, bhi = (float(np.quantile(b, 0.025)), float(np.quantile(b, 0.975))) if len(b) else (None, None)
    else:
        blo = bhi = None
    return dict(k=int(K), n=int(N), rate=round(K / N, 4), wilson=[round(lo, 4), round(hi, 4)],
                boot=None if blo is None else [round(blo, 4), round(bhi, 4)])


def split_ids(s):
    return set(s.split(";")) if isinstance(s, str) and s else set()


def verdicts(q, links, only_tier1=False):
    """The links with their verdict against the questions' tiers (`only_tier1`: against the gene-level record alone,
    for the tier-2 record scored as a rule)."""
    t1 = dict(zip(zip(q["session"], q["gene_id"]), q["tier1"].map(split_ids)))
    t2 = {} if only_tier1 else dict(zip(zip(q["session"], q["gene_id"]), q["tier2"].map(split_ids)))
    out = []
    for s, x, y in zip(links["session"], links["gene_id"], links["linked"]):
        a, b = t1.get((s, x), set()), t2.get((s, x), set())
        out.append("tier1" if y in a else "tier2" if y in b else "elsewhere" if (a or b) else "silent")
    links = links.copy()
    links["verdict"] = out
    return links


def outcome(rule_genes, t1, t2):
    if not rule_genes:
        return "missed" if (t1 or t2) else "none"
    if not t1 and not t2:
        return "hole"
    ref = t1 or t2
    if rule_genes == ref:
        return "same"
    return "part" if rule_genes & ref else "other"


def stratum_masks(q):
    """{stratum: mask over questions}: the headline (primary assembly, within an assembly) and its rows."""
    within = ~q["assembly_change"].astype(bool)
    primary = q["seq_kind"] != "patch_or_haplotype"
    return {"primary_within": within & primary, "patch_or_haplotype_within": within & ~primary,
            "primary_across": ~within & primary, "patch_or_haplotype_across": ~within & ~primary}


def score_half(qf, ef, links, info, sessions, rng):
    """The rules' scores on one half's questions `qf` and events `ef` (retired ids, new genes in the GTF): the rows of
    `rules.tsv`, `recall_by_class.tsv`, `outcomes.tsv` and `by_step.tsv`, and what the samples read."""
    import pandas as pd

    lf = links[links["gene_id"].isin(set(qf["gene_id"]))].merge(qf[["session", "gene_id"]], on=["session", "gene_id"])
    lf = verdicts(qf, lf)
    ef = ef.merge(qf[["session", "gene_id", "seq_kind", "assembly_change", "mapped"]],
                  left_on=["session", "old_id"], right_on=["session", "gene_id"], how="left")
    rules = sorted(set(links["rule"]))
    found = {r: set(zip(g["session"], g["gene_id"], g["linked"])) for r, g in lf.groupby("rule")}
    casc = {}
    for s, x, r in zip(qf["session"], qf["gene_id"], qf["cascade"]):
        if r:
            casc[(s, x)] = r
    cascade_links = {(s, x, y) for (s, x, y) in set().union(*found.values()) if casc.get((s, x)) and
                     (s, x, y) in found.get(casc[(s, x)], set())} if found else set()
    found["cascade"] = cascade_links
    # the tier-2 record as a rule of its own: its links from the questions' tier 2
    t2links = {(s, x, y) for s, x, t in zip(qf["session"], qf["gene_id"], qf["tier2"]) for y in split_ids(t)}
    found["record_tier2"] = t2links
    all_rules = rules + ["cascade", "record_tier2"]
    lf_c = lf[[casc.get((s, x)) == r for s, x, r in zip(lf["session"], lf["gene_id"], lf["rule"])]].copy()
    lf_c["rule"] = "cascade"
    lf_t2 = pd.DataFrame([dict(rule="record_tier2", session=s, gene_id=x, linked=y) for s, x, y in t2links])
    if len(lf_t2):
        lf_t2 = verdicts(qf, lf_t2, only_tier1=True)
    lall = pd.concat([lf, lf_c, lf_t2], ignore_index=True)
    lall = lall.merge(qf[["session", "gene_id", "seq_kind", "assembly_change", "biotype", "unit"]],
                      on=["session", "gene_id"], how="left")
    steps = sorted(set(qf["session"]))
    rows = []
    strata = {"all": None}
    for name in ("primary_within", "patch_or_haplotype_within", "primary_across", "patch_or_haplotype_across"):
        strata[name] = name
    for rule in all_rules:
        F = found.get(rule, set())
        for sname in strata:
            if sname == "all":
                e_m = ef
                l_m = lall[lall["rule"] == rule]
            else:
                within = sname.endswith("within")
                prim = sname.startswith("primary")
                e_m = ef[(ef["assembly_change"].astype(bool) != within) & ((ef["seq_kind"] != "patch_or_haplotype") == prim)]
                lr = lall[lall["rule"] == rule]
                l_m = lr[(lr["assembly_change"].astype(bool) != within) & ((lr["seq_kind"] != "patch_or_haplotype") == prim)]
            if not len(e_m) and not len(l_m):
                continue
            hit = [((s, x, y) in F) for s, x, y in zip(e_m["session"], e_m["old_id"], e_m["new_id"])]
            e_m = e_m.assign(hit=hit)
            k_rec = [int(e_m[e_m["session"] == s]["hit"].sum()) for s in steps]
            n_rec = [int((e_m["session"] == s).sum()) for s in steps]
            rec = ratio(k_rec, n_rec, rng)
            # each retired id weighs one, shared among its recorded successors (a multi-copy family's fan-out of
            # identical copies counts once)
            w = 1.0 / e_m.groupby(["session", "old_id"])["new_id"].transform("size") if len(e_m) else e_m["hit"]
            e_m = e_m.assign(w=w)
            wk = [float((e_m["w"] * e_m["hit"])[e_m["session"] == s].sum()) for s in steps]
            wn = [float(e_m["w"][e_m["session"] == s].sum()) for s in steps]
            wtot = sum(wn)
            wrec = round(sum(wk) / wtot, 4) if wtot else None
            if len(steps) > 1 and wtot:
                idx = rng.integers(0, len(steps), size=(BOOT, len(steps)))
                num, den = np.asarray(wk)[idx].sum(1), np.asarray(wn)[idx].sum(1)
                b = num[den > 0] / den[den > 0]
                wboot = [round(float(np.quantile(b, 0.025)), 4), round(float(np.quantile(b, 0.975)), 4)]
            else:
                wboot = None
            ver = l_m["verdict"] if len(l_m) else pd.Series([], dtype=str)
            k_ag = [int(((l_m["session"] == s) & l_m["verdict"].isin(["tier1", "tier2"])).sum()) for s in steps] if len(l_m) else [0]
            n_judged = [int(((l_m["session"] == s) & (l_m["verdict"] != "silent")).sum()) for s in steps] if len(l_m) else [0]
            ag = ratio(k_ag, n_judged, rng)
            rows.append(dict(rule=rule, stratum=sname, events=rec["n"], found=rec["k"], recall=rec["rate"],
                             recall_wilson=rec["wilson"], recall_boot=rec["boot"], ids=round(wtot),
                             recall_per_id=wrec, recall_per_id_boot=wboot, links=int(len(l_m)),
                             tier1=int((ver == "tier1").sum()), tier2=int((ver == "tier2").sum()),
                             elsewhere=int((ver == "elsewhere").sum()), silent=int((ver == "silent").sum()),
                             agreement=ag["rate"], agreement_wilson=ag["wilson"], agreement_boot=ag["boot"],
                             judged_units=len(set(e_m["unit"]) | set(l_m["unit"] if len(l_m) else ()))))
    rtab = pd.DataFrame(rows)

    # recall by class, biotype and Ensembl's score (headline stratum), for the cascade and each base rule
    head = ef[(~ef["assembly_change"].astype(bool)) & (ef["seq_kind"] != "patch_or_haplotype")].copy()

    def sbin(v):
        if v is None or (isinstance(v, float) and np.isnan(v)):
            return "none"
        for lo, hi, name in SCORE_BINS:
            if lo <= v < hi:
                return name
        return "other"

    head["score_bin"] = head["score"].map(sbin)
    top_bt = head["old_biotype"].value_counts().index[:6].tolist()
    head["biotype_class"] = head["old_biotype"].where(head["old_biotype"].isin(top_bt), "other")
    nsucc = head.groupby(["session", "old_id"])["new_id"].transform("size")
    head["successors"] = np.where(nsucc == 1, "1", np.where(nsucc <= 10, "2-10", ">10"))
    crows = []
    for rule in ["a_coordinates", "b_one_transcript", "c_overlap_1to1", "d_overlap_nm", "e_ensembl_published", "portal",
                 "cascade", "record_tier2"]:
        F = found.get(rule, set())
        hit = [((s, x, y) in F) for s, x, y in zip(head["session"], head["old_id"], head["new_id"])]
        h = head.assign(hit=hit)
        for col in ("kind", "biotype_class", "score_bin", "successors"):
            for val, g in h.groupby(col):
                r = ratio([int(g[g["session"] == s]["hit"].sum()) for s in steps], [int((g["session"] == s).sum()) for s in steps], rng)
                crows.append(dict(rule=rule, by=col, value=val, events=r["n"], found=r["k"], recall=r["rate"],
                                  wilson=r["wilson"], boot=r["boot"], judged_units=g["unit"].nunique()))

    # per question outcomes per rule (headline stratum)
    orows = []
    for sname, smask in stratum_masks(qf).items():
        qh = qf[smask]
        if not len(qh):
            continue
        for rule in all_rules:
            F = found.get(rule, set())
            by_q = {}
            for s, x, y in F:
                by_q.setdefault((s, x), set()).add(y)
            oc = [outcome(by_q.get((s, x), set()), split_ids(a), set() if rule == "record_tier2" else split_ids(b)) for s, x, a, b in
                  zip(qh["session"], qh["gene_id"], qh["tier1"], qh["tier2"])]
            vc = pd.Series(oc).value_counts()
            ocs = pd.DataFrame(dict(session=qh["session"].to_numpy(), oc=oc))
            rec_q = ocs[ocs["oc"].isin(["same", "part", "other", "missed"])]
            sil_q = ocs[ocs["oc"].isin(["hole", "none"])]
            hit = ratio([int(((rec_q["session"] == s) & rec_q["oc"].isin(["same", "part"])).sum()) for s in steps],
                        [int((rec_q["session"] == s).sum()) for s in steps], rng)
            wrong = ratio([int(((rec_q["session"] == s) & (rec_q["oc"] == "other")).sum()) for s in steps],
                          [int((rec_q["session"] == s).sum()) for s in steps], rng)
            hole = ratio([int(((sil_q["session"] == s) & (sil_q["oc"] == "hole")).sum()) for s in steps],
                         [int((sil_q["session"] == s).sum()) for s in steps], rng)
            orows.append(dict(stratum=sname, rule=rule, questions=int(len(qh)), **{k: int(vc.get(k, 0)) for k in
                                                                       ("same", "part", "other", "missed", "hole", "none")},
                              with_record=hit["n"], recorded_found=hit["rate"], recorded_found_wilson=hit["wilson"],
                              recorded_found_boot=hit["boot"], only_other=wrong["rate"], only_other_wilson=wrong["wilson"],
                              without_record=hole["n"], proposes=hole["rate"], proposes_wilson=hole["wilson"],
                              judged_units=qh["unit"].nunique()))

    # the leave-one-step-out picture: per step, the cascade's recall and its links by verdict
    brows = []
    casc_by_q = {}
    for a, b, c in found["cascade"]:
        casc_by_q.setdefault((a, b), set()).add(c)
    for s in sessions:
        qs = qf[qf["session"] == s]
        es = ef[ef["session"] == s]
        ls = lall[(lall["rule"] == "cascade") & (lall["session"] == s)]
        lc = lall[(lall["rule"] == "c_overlap_1to1") & (lall["session"] == s)]
        hits = sum((a, b, c) in found["cascade"] for a, b, c in zip(es["session"], es["old_id"], es["new_id"]))
        hits_c = sum((a, b, c) in found.get("c_overlap_1to1", set()) for a, b, c in zip(es["session"], es["old_id"], es["new_id"]))
        i = info[info["session"] == s].iloc[0] if len(info[info["session"] == s]) else {}
        prim = qs[qs["seq_kind"] != "patch_or_haplotype"]
        with_t1 = [(x, split_ids(t)) for x, t in zip(prim["gene_id"], prim["tier1"]) if split_ids(t)]
        silent = [x for x, t, u in zip(prim["gene_id"], prim["tier1"], prim["tier2"]) if not split_ids(t) and not split_ids(u)]
        brows.append(dict(primary_ids_with_tier1=len(with_t1),
                          primary_ids_found=sum(1 for x, t in with_t1 if casc_by_q.get((s, x), set()) & t),
                          primary_ids_only_other=sum(1 for x, t in with_t1 if casc_by_q.get((s, x)) and not casc_by_q[(s, x)] & t),
                          primary_ids_silent=len(silent), primary_silent_linked=sum(1 for x in silent if casc_by_q.get((s, x))),
                          session=s, old_release=i.get("old_release"), new_release=i.get("new_release"),
                          assembly_change=i.get("assembly_change"), retired=int(len(qs)),
                          tier1=int((qs["tier"] == "tier1").sum()), tier2_only=int((qs["tier"] == "tier2_only").sum()),
                          events=int(len(es)), cascade_found=int(hits), c_found=int(hits_c),
                          cascade_links=int(len(ls)), cascade_tier1=int((ls["verdict"] == "tier1").sum()),
                          cascade_tier2=int((ls["verdict"] == "tier2").sum()),
                          cascade_elsewhere=int((ls["verdict"] == "elsewhere").sum()),
                          cascade_silent=int((ls["verdict"] == "silent").sum()),
                          c_links=int(len(lc)), c_elsewhere=int((lc["verdict"] == "elsewhere").sum()),
                          c_silent=int((lc["verdict"] == "silent").sum()), judged_units=qs["unit"].nunique()))
    return dict(tables=dict(rules=rows, recall_by_class=crows, outcomes=orows, by_step=brows), lall=lall, head=head,
                found=found)


def run(organism, folds=FO.HALVES):
    """Score the rules of one organism for each half of `folds` (module docstring)."""
    import pandas as pd

    T = load(organism)
    q, links, ev, ctl, info = T["questions"], T["links"], T["events"], T["control"], T["info"]
    out_dir = os.path.join(ST.products(organism), "scores")
    os.makedirs(out_dir, exist_ok=True)
    summary = dict(organism=organism, folds=list(folds), steps=int(len(info)),
                   steps_rebuilt=int((info["status"] == "rebuilt").sum()) if len(info) else 0)
    if "cascade" not in q:
        q["cascade"] = ""
    q["cascade"] = q["cascade"].fillna("")
    q["tier"] = np.where(q["tier1"].fillna("") != "", "tier1", np.where(q["tier2"].fillna("") != "", "tier2_only", "none"))

    # the record's tiers, every fold (no answer of a rule involved)
    tiers = (q.groupby(["session", "old_release", "new_release", "assembly_change", "seq_kind", "fold", "tier"])
             .size().unstack("tier", fill_value=0).reset_index())
    tiers.to_csv(os.path.join(out_dir, "tiers.tsv"), sep="\t", index=False)
    tsum = {}
    for name, m in stratum_masks(q).items():
        sub = q[m]
        tsum[name] = {k: int(v) for k, v in sub["tier"].value_counts().items()}
    summary["tiers_both_folds"] = tsum

    halves_q = SV.frame_halves(q, EXPERIMENT, "unit", "fold")
    halves_e = dict((h, rows) for h, rows, _ in SV.frame_halves(ev, EXPERIMENT, "unit", "fold")) if len(ev) else {}
    tables, opened = {}, None
    for half, qf, left in halves_q:
        if half not in folds:
            continue
        rng = np.random.default_rng(SEED)
        ef = halves_e.get(half, ev)
        ef = ef[ef["old_retired"] & ef["new_in_gtf"]].copy() if len(ef) else ef
        got = score_half(qf.copy(), ef, links, info, sorted(set(q["session"])), rng)
        for name, rows in got["tables"].items():
            tables.setdefault(name, []).extend(dict(r, fold=half, seen_left_out=left) for r in rows)
        summary.setdefault("halves", {})[half] = dict(seen_left_out=left, outcomes=got["tables"]["outcomes"])
        if half == "open":
            opened = (got, rng)
    for name, rows in tables.items():
        pd.DataFrame(rows).to_csv(os.path.join(out_dir, f"{name}.tsv"), sep="\t", index=False)
    summary["rules"] = tables.get("rules", [])
    rng = opened[1] if opened else np.random.default_rng(SEED)

    # the control: both folds
    if len(ctl):
        cr = []
        ctl = ctl.merge(info[["session", "assembly_change"]], on="session", how="left")
        for (rule, same, across), g in ctl.groupby(["rule", "same_model", "assembly_change"]):
            r = ratio([int(g[g["session"] == s]["self_linked"].sum()) for s in sorted(set(g["session"]))],
                      [int((g["session"] == s).sum()) for s in sorted(set(g["session"]))], rng)
            cr.append(dict(rule=rule, same_model=bool(same), assembly_change=bool(across), genes=r["n"], self_linked=r["k"], rate=r["rate"],
                           wilson=r["wilson"], boot=r["boot"], with_others=int((g["others"] > 0).sum()),
                           others_mean=round(float(g["others"].mean()), 4)))
        pd.DataFrame(cr).to_csv(os.path.join(out_dir, "control.tsv"), sep="\t", index=False)
        summary["control_both_folds"] = cr

    if opened:
        samples(organism, q, opened[0], out_dir, info)
    with open(os.path.join(out_dir, "summary.json"), "w") as fo:
        json.dump(summary, fo, indent=1, default=str)
    print(json.dumps({k: v for k, v in summary.items() if k != "rules"}, default=str)[:3000])


def samples(organism, q, got, out_dir, info):
    """Seeded samples of the disagreements of the open half (headline stratum), with places and names."""
    lall, head, found = got["lall"], got["head"], got["found"]
    rnd = random.Random(SEED)
    for kind, frame in (("silent", lall[(lall["rule"] == "cascade") & (lall["verdict"] == "silent")]),
                        ("elsewhere", lall[(lall["rule"] == "cascade") & (lall["verdict"] == "elsewhere")])):
        frame = frame[(~frame["assembly_change"].astype(bool)) & (frame["seq_kind"] != "patch_or_haplotype")]
        keys = sorted(set(zip(frame["session"], frame["gene_id"])))
        pick = rnd.sample(keys, min(SAMPLE, len(keys)))
        _sample(organism, q, frame, pick, kind, out_dir, info)
    miss = head[~head.apply(lambda r: (r["session"], r["old_id"], r["new_id"]) in found["cascade"], axis=1)]
    keys = sorted(set(zip(miss["session"], miss["old_id"], miss["new_id"])))
    pick = rnd.sample(keys, min(SAMPLE, len(keys)))
    _sample_missed(organism, q, lall, pick, out_dir, info)


def _place(org, rel, gid, cache):
    if rel not in cache:
        cache[rel] = H.gtf_genes(org, rel) or {}
    g = cache[rel].get(gid)
    if not g:
        return f"{gid} (not in the GTF of {rel})"
    return f"{gid} {g['gene_name'] or '-'} {g['gene_biotype']} {g['seqname']}:{g['start']}-{g['end']}{g['strand']}"


def _sample(org, q, frame, pick, kind, out_dir, info):
    import pandas as pd

    cache, rows = {}, []
    for s, x in pick:
        qi = q[(q["session"] == s) & (q["gene_id"] == x)].iloc[0]
        ys = frame[(frame["session"] == s) & (frame["gene_id"] == x)]
        rows.append(dict(session=s, old_release=qi["old_release"], new_release=qi["new_release"],
                         retired=_place(org, int(qi["old_release"]), x, cache),
                         rule=qi["cascade"], linked=" | ".join(_place(org, int(qi["new_release"]), y, cache) + f" [{d}]"
                                                             for y, d in zip(ys["linked"], ys["detail"])),
                         tier1=" | ".join(_place(org, int(qi["new_release"]), y, cache) for y in split_ids(qi["tier1"])),
                         tier2=" | ".join(_place(org, int(qi["new_release"]), y, cache) for y in split_ids(qi["tier2"])),
                         by_sequence="", by_committee=""))
    pd.DataFrame(rows).to_csv(os.path.join(out_dir, f"samples_{kind}.tsv"), sep="\t", index=False)


def _sample_missed(org, q, lall, pick, out_dir, info):
    import pandas as pd

    cache, rows = {}, []
    for s, x, y in pick:
        qi = q[(q["session"] == s) & (q["gene_id"] == x)].iloc[0]
        ls = lall[(lall["session"] == s) & (lall["gene_id"] == x) & (lall["rule"] == "cascade")]
        dl = lall[(lall["session"] == s) & (lall["gene_id"] == x) & (lall["rule"] == "d_overlap_nm") & (lall["linked"] == y)]
        rows.append(dict(session=s, old_release=qi["old_release"], new_release=qi["new_release"],
                         retired=_place(org, int(qi["old_release"]), x, cache),
                         recorded=_place(org, int(qi["new_release"]), y, cache),
                         cascade=qi["cascade"], cascade_links=" | ".join(_place(org, int(qi["new_release"]), z, cache)
                                                                         for z in ls["linked"]),
                         d_detail=";".join(dl["detail"]), mapped=qi["mapped"], by_sequence="", by_committee=""))
    pd.DataFrame(rows).to_csv(os.path.join(out_dir, "samples_missed.tsv"), sep="\t", index=False)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--organism", required=True)
    a = ap.parse_args(argv)
    run(a.organism)


if __name__ == "__main__":
    main()
