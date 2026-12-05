"""Experiment `record`, parts (b) and (d): what changes at each release, and which records of Ensembl's history
contradict Ensembl's own gene sets (docs/experiments/record.md, "Events" and "Contradictions").

Usage: python -m idtrack_reproducibility.experiments.record.events --organism <o> [--target <release>]

Writes `experiments/record/<organism>/`: `events_per_release.tsv` (from the gene sets of consecutive releases),
`events_per_session.tsv` (from the history dump), `contradictions.tsv` (one row per class: count and examples) and
`contradiction_rows.tsv.gz` (every record counted).
"""
import argparse
import collections
import os

from idtrack_reproducibility.experiments.record import fates as FA
from idtrack_reproducibility.experiments.record import history as HI
from idtrack_reproducibility.harness import harness_lib as H

PER_RELEASE_COLS = ["organism", "release", "previous", "date", "assembly", "assembly_change", "genes", "primary",
                    "born", "returned", "retired", "retired_for_good", "retired_protein_coding",
                    "renamed", "renamed_named_to_named", "renamed_placeholder_to_named", "renamed_to_unnamed",
                    "named_from_unnamed", "renamed_protein_coding", "biotype_changed", "chromosome_changed",
                    "strand_changed"]
PER_SESSION_COLS = ["organism", "session", "old_release", "new_release", "effective_release", "old_assembly",
                    "new_assembly", "created", "events", "self", "changed", "retired", "born", "splitting_ids",
                    "merging_ids"]
CONTRA_COLS = ["organism", "class", "n", "ids", "examples", "rule"]
CONTRA_RULES = {
    "session_release_not_after_old": "a mapping session whose new release is not after its old release",
    "retired_but_listed_after": "an event retires an id (no new id) that the gene set just after the session still lists",
    "born_but_listed_before": "an event creates an id (no old id) that the gene set just before the session already lists",
    "old_id_not_listed_before": "an event leaves from an id that the gene set just before the session does not list",
    "new_id_not_listed_after": "an event leads to an id that the gene set just after the session does not list",
    "missing_self_event": "an id listed on both sides of a session with events to other ids there but none to itself",
    "equal_scores_to_several": "an id mapped in one session to two or more other ids at identical scores, none to itself",
    "returned_after_retirement": "an id that the gene sets list again after a release that did not list it",
    "mito_nuclear_step": "a step between the mitochondrial genome and a nuclear sequence (rule no_mito_nuclear_step)",
    "chromosome_changed_same_assembly": "a primary gene on another sequence at the next release of the same assembly",
    "strand_changed_same_assembly": "a primary gene on the other strand at the next release of the same assembly",
    "moved_same_version": "a primary id.version whose sequence, strand or coordinates differ at the next release of one assembly",
    "biotype_changed_same_version": "an id.version whose biotype moves to another biotype group between two releases",
    "biotype_renamed_same_version": "an id.version whose biotype changes within its group (lincRNA to lncRNA and the like)",
}


def per_release(h):
    out = []
    seen = set()
    rels = h.rels
    later = collections.defaultdict(set)  # releases each id is in
    for r in rels:
        for x in h.genes[r]:
            later[x].add(r)
    for i, r in enumerate(rels):
        g = h.genes[r]
        if i == 0:
            seen |= set(g)
            continue
        p = rels[i - 1]
        gp = h.genes[p]
        ids_r, ids_p = set(g), set(gp)
        born = {x for x in ids_r - ids_p if x not in seen}
        returned = (ids_r - ids_p) - born
        retired = ids_p - ids_r
        for_good = {x for x in retired if not any(q > p for q in later[x])}
        same_asm = h.assembly.get(p) == h.assembly.get(r)
        c = collections.Counter()
        for x in h.primary[p] & h.primary[r]:
            a, b = gp[x], g[x]
            na, nb = h.name(x, p), h.name(x, r)
            if na != nb:
                c["renamed"] += 1
                ca, cb = HI.name_class(na, x), HI.name_class(nb, x)
                if ca == "named" and cb == "named":
                    c["renamed_named_to_named"] += 1
                elif ca == "placeholder" and cb == "named":
                    c["renamed_placeholder_to_named"] += 1
                elif cb == "unnamed":
                    c["renamed_to_unnamed"] += 1
                elif ca == "unnamed":
                    c["named_from_unnamed"] += 1
                if b["gene_biotype"] == "protein_coding":
                    c["renamed_protein_coding"] += 1
            if a["gene_biotype"] != b["gene_biotype"]:
                c["biotype_changed"] += 1
            if same_asm and a["seqname"] != b["seqname"]:
                c["chromosome_changed"] += 1
            if same_asm and a["strand"] != b["strand"]:
                c["strand_changed"] += 1
        seen |= ids_r
        date, _ = h.dates.get(r, ("", ""))
        out.append(dict(organism=h.org, release=r, previous=p, date=date, assembly=h.assembly.get(r, ""),
                        assembly_change=int(not same_asm), genes=len(ids_r), primary=len(h.primary[r]),
                        born=len(born), returned=len(returned), retired=len(retired), retired_for_good=len(for_good),
                        retired_protein_coding=sum(gp[x]["gene_biotype"] == "protein_coding" for x in retired),
                        **{k: c[k] for k in PER_RELEASE_COLS if k in ("renamed", "renamed_named_to_named",
                           "renamed_placeholder_to_named", "renamed_to_unnamed", "named_from_unnamed",
                           "renamed_protein_coding", "biotype_changed", "chromosome_changed", "strand_changed")}))
    return out


def per_session(h, ev):
    by = collections.defaultdict(list)
    for e in ev:
        by[e[4]].append(e)
    out = []
    for s in h.tr.order:
        rows = by.get(s, [])
        ss = h.tr.sessions[s]
        succ, pred = collections.defaultdict(set), collections.defaultdict(set)
        c = collections.Counter()
        for o, ov, n, nv, _, sc in rows:
            if o and n:
                c["self" if o == n else "changed"] += 1
                if o != n:
                    succ[o].add(n)
                    pred[n].add(o)
            elif o:
                c["retired"] += 1
            elif n:
                c["born"] += 1
        out.append(dict(organism=h.org, session=s, old_release=ss["old_release"], new_release=ss["new_release"],
                        effective_release=h.tr.eff[s], old_assembly=ss["old_assembly"],
                        new_assembly=ss["new_assembly"], created=ss["created"], events=len(rows), self=c["self"],
                        changed=c["changed"], retired=c["retired"], born=c["born"],
                        splitting_ids=sum(len(v) > 1 for v in succ.values()),
                        merging_ids=sum(len(v) > 1 for v in pred.values())))
    return out


def contradictions(h, ev):
    """{class: [(id, detail)]} (CONTRA_RULES)."""
    tr = h.tr
    found = collections.defaultdict(list)
    for s, ss in tr.sessions.items():
        if H.rel_int(ss["new_release"]) <= H.rel_int(ss["old_release"]):
            found["session_release_not_after_old"].append((f"session {s}", f"{ss['old_release']} -> {ss['new_release']}"))
    by = collections.defaultdict(list)
    for e in ev:
        by[e[4]].append(e)
    window = (min(h.rels), max(h.rels))
    for s, rows in by.items():
        b0, a0 = tr.sides(s)
        if b0 is None or a0 is None or not (window[0] < tr.eff[s] <= window[1]):
            continue  # a session outside the gene sets' window cannot be checked against them
        before, after = h.genes[b0], h.genes[a0]
        out_of = collections.defaultdict(list)
        for o, ov, n, nv, _, sc in rows:
            tag = f"session {s} ({b0} -> {a0})"
            if o and not n and o in after:
                found["retired_but_listed_after"].append((o, tag))
            if n and not o and n in before:
                found["born_but_listed_before"].append((n, tag))
            if o and n:
                if o not in before:
                    found["old_id_not_listed_before"].append((o, f"{tag} -> {n}"))
                if n not in after:
                    found["new_id_not_listed_after"].append((n, f"{tag} from {o}"))
                out_of[o].append((n, sc))
        for o, targets in out_of.items():
            others = [(n, sc) for n, sc in targets if n != o]
            if not others or any(n == o for n, _ in targets):
                continue
            if o in before and o in after:
                found["missing_self_event"].append((o, f"session {s}: -> {','.join(sorted(n for n, _ in others))}"))
            if len({n for n, _ in others}) > 1 and len({sc for _, sc in others}) == 1:
                found["equal_scores_to_several"].append((o, f"session {s}: {len(others)} ids at {others[0][1]}"))
    rels = h.rels
    for x, pr in tr.present.items():
        rr = sorted(pr)
        gaps = [r for r in rels if rr[0] < r < rr[-1] and r not in pr]
        if gaps:
            found["returned_after_retirement"].append((x, f"absent at {gaps[0]}..{gaps[-1]}, back by {rr[-1]}"))
    for x in sorted(tr.mito_steps()):
        found["mito_nuclear_step"].append((x, ""))
    for p, r in zip(rels, rels[1:]):
        if h.assembly.get(p) != h.assembly.get(r):
            continue
        gp, g = h.genes[p], h.genes[r]
        for x in sorted(h.primary[p] & h.primary[r]):  # the primary assembly on both sides (patch sequences are renamed)
            a, b = gp[x], g[x]
            if a["seqname"] != b["seqname"]:
                found["chromosome_changed_same_assembly"].append((x, f"{p} {a['seqname']} -> {r} {b['seqname']}"))
            elif a["strand"] != b["strand"]:
                found["strand_changed_same_assembly"].append((x, f"{p} {a['strand']} -> {r} {b['strand']}"))
            if a.get("gene_version") and a.get("gene_version") == b.get("gene_version"):
                if (a["seqname"], a["strand"], a["start"], a["end"]) != (b["seqname"], b["strand"], b["start"], b["end"]):
                    found["moved_same_version"].append((f"{x}.{a['gene_version']}", f"{p} -> {r}"))
                if a["gene_biotype"] != b["gene_biotype"]:
                    same_group = HI.biotype_group(a["gene_biotype"]) == HI.biotype_group(b["gene_biotype"])
                    found["biotype_renamed_same_version" if same_group else "biotype_changed_same_version"].append(
                        (f"{x}.{a['gene_version']}", f"{p} {a['gene_biotype']} -> {r} {b['gene_biotype']}"))
    return found


def run(h, log=print):
    d = HI.out_dir("record", h.org)
    core, ev, _ = H.core_tables(h.org, h.T)
    FA._write(os.path.join(d, "events_per_release.tsv"), per_release(h), PER_RELEASE_COLS)
    FA._write(os.path.join(d, "events_per_session.tsv"), per_session(h, ev), PER_SESSION_COLS)
    found = contradictions(h, ev)
    rows = []
    for k in CONTRA_RULES:
        v = found.get(k, [])
        rows.append(dict(organism=h.org, **{"class": k}, n=len(v), ids=len({x for x, _ in v}),
                         examples="; ".join(f"{x} {d_}".strip() for x, d_ in v[:5]), rule=CONTRA_RULES[k]))
    FA._write(os.path.join(d, "contradictions.tsv"), rows, CONTRA_COLS)
    H.write_tsv_gz(os.path.join(d, "contradiction_rows.tsv.gz"), ["class", "id", "detail"],
                   ((k, x, d_) for k in CONTRA_RULES for x, d_ in found.get(k, [])))
    log(f"events {h.org}: dump {core}, {len(ev)} gene events; " + ", ".join(f"{r['class']} {r['n']}" for r in rows))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--organism", required=True)
    ap.add_argument("--target", type=int, default=HI.TARGET)
    a = ap.parse_args(argv)
    run(HI.History(a.organism, a.target))


if __name__ == "__main__":
    main()
