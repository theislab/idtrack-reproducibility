"""Compare two answer files of the corpus (`run_corpus.py` or `run_harmonize.py` output) call by call.

Usage: python -m idtrack_reproducibility.corpus.compare <a.jsonl.gz> <b.jsonl.gz> [--corpus <corpus.jsonl>]
           [--examples 5] [--json <report.json>]

Prints `IDENTICAL (<n> calls)` (exit 0) when every call has the same canonical answer, else `DIFFERENT: <k> of <n>
calls` and the differing calls grouped by entry and class of difference, with examples (exit 1). The classes:

- `missing_in_a` / `missing_in_b`: the call ran in one file only;
- `timeout_a` / `timeout_b` / `timeout_both`: the call hit the cap of `run_corpus.py --timeout` on that side (not an
  answer difference; `timeout_both` is listed so that no call is silently skipped);
- `ok_vs_error`: one side answered, the other raised;
- `error_type`: both raised, different exception types;
- `error_message`: same type, different normalised message;
- `error_message_order_only`: the messages differ only in the order of the items of a printed set or dict (the same
  normalised message, or the same multiset of characters);
- `order_only`: the answers differ only in the order of list items;
- for `convert_identifier`: `target_id:subset` (b drops targets), `target_id:superset` (b adds targets),
  `target_id:changed`; then `value:<field>`, the first top-level field that differs, read in the order `target_id`,
  `no_corresponding`, `no_conversion`, `no_target`, `final_database`, `last_node` and then alphabetically (the answer
  first, then how it was reached);
- for `track_convert`: `candidates_changed` (the set of Ensembl genes reached differs) or `candidate:<fields>` (the
  same genes; the fields that differ, `final_elements_changed` when the targets of a gene differ and
  `final_conversion_details` when only their details do);
- `value:<field>` for other dict answers, `value` for anything else.

Where a run's header names fields its tree states nothing of (`meta.not_compared`: `external_jump`, `external_gap`,
`initial_filter` on a tree whose result has no count of links through a shared identifier, IDTrack 0.2.0 from 4ed8ba9
on; `score`, `entry_support`, `external_step`, `same_as_input_filter`, `node_importance_filter` on a tree whose
candidates carry no ranking record of 0.1's engine, from 944c052 on), they are left out of both answers, and the
report lists them with the reason (`not compared: ...`). A field that one call's line names (`not_compared`:
`ensembl_step` on a call without a returned path, on a tree from 944c052 on) is left out of that call alone, on both
sides, and the report counts the calls; a difference in it is reported only where both sides state it.

A batch's `classified` is compared where both answers hold it: a tree of IDTrack 0.2.0's interface does not classify a
batch (0.2.0 removed `API.classify`), and its batch answers are compared by their `results`.

Groups are keyed by (entry, class) and, when a corpus is given, list the strata involved. `dt` is ignored.
"""

from __future__ import annotations

import argparse
import collections
import gzip
import json
import sys

from idtrack_reproducibility.corpus.run_corpus import norm_message

CONVERT_FIELDS_FIRST = ["target_id", "no_corresponding", "no_conversion", "no_target", "final_database", "last_node"]


def load(path):
    """(answers by qid, meta) of an answer file; the meta lines (`meta`, `meta_end`) are merged."""
    out, meta = {}, {}
    with gzip.open(path, "rt") as fh:
        for ln in fh:
            r = json.loads(ln)
            if "meta" in r or "meta_end" in r:
                meta.update(r)
                continue
            r.pop("dt", None)
            out[r["qid"]] = r
    return out, meta


def _key(x):
    return json.dumps(x, sort_keys=True)


def unorder(x):
    """The answer with every list sorted (recursively), for order-only detection."""
    if isinstance(x, dict):
        return {k: unorder(v) for k, v in x.items()}
    if isinstance(x, list):
        return sorted((unorder(i) for i in x), key=_key)
    return x


def classify(a, b):
    """The class of difference between two answer records of one call, or None when they are the same answer."""
    ta, tb = "timeout" in a, "timeout" in b
    if ta or tb:
        return "timeout_both" if ta and tb else ("timeout_a" if ta else "timeout_b")
    if a["ok"] != b["ok"]:
        return "ok_vs_error"
    if not a["ok"]:
        ea, eb = a["error"], b["error"]
        if ea["type"] != eb["type"]:
            return "error_type"
        if norm_message(ea["message"]) != norm_message(eb["message"]):
            if sorted(ea["message"]) == sorted(eb["message"]):
                return "error_message_order_only"  # same characters: only the order of items in a printed container
            return "error_message"
        if ea["message"] != eb["message"]:
            return "error_message_order_only"
        return None
    ra, rb = a["result"], b["result"]
    if a["entry"] == "convert_identifier_multiple" and isinstance(ra, dict) and isinstance(rb, dict) and \
            ("classified" in ra) != ("classified" in rb):
        # a tree of 0.2.0's interface does not classify a batch (it removed `API.classify`): the results are compared
        ra, rb = {k: v for k, v in ra.items() if k != "classified"}, {k: v for k, v in rb.items() if k != "classified"}
    if ra == rb:
        return None
    if unorder(ra) == unorder(rb):
        return "order_only"
    if a["entry"] == "track_convert" and isinstance(ra, dict) and isinstance(rb, dict):
        if set(ra) != set(rb):
            return "candidates_changed"  # the Ensembl genes reached differ
        sub = set()
        for g in ra:
            if ra[g] != rb[g]:
                for k in set(ra[g]) | set(rb[g]):
                    if ra[g].get(k) != rb[g].get(k):
                        if k == "final_conversion":
                            fa, fb = ra[g][k], rb[g][k]
                            if set(fa.get("final_elements", {})) != set(fb.get("final_elements", {})):
                                sub.add("final_elements_changed")
                            else:
                                sub.add("final_conversion_details")
                        else:
                            sub.add(k)
        return "candidate:" + "+".join(sorted(sub))
    if isinstance(ra, dict) and isinstance(rb, dict):
        keys = sorted(set(ra) | set(rb))
        if a["entry"] == "convert_identifier":  # the answer first, then how it was reached
            keys = [k for k in CONVERT_FIELDS_FIRST if k in keys] + [k for k in keys if k not in CONVERT_FIELDS_FIRST]
        for k in keys:
            if ra.get(k) != rb.get(k):
                if k == "target_id" and a["entry"] == "convert_identifier":
                    sa, sb = {_key(i) for i in ra[k]}, {_key(i) for i in rb[k]}
                    if sb < sa:
                        return "target_id:subset"
                    if sb > sa:
                        return "target_id:superset"
                    return "target_id:changed"
                return f"value:{k}"
    return "value"


def compare_records(A: dict, B: dict, corpus: dict | None = None, examples: int = 5) -> dict:
    """The comparison report of two answer sets (qid -> record)."""
    corpus = corpus or {}
    groups = collections.defaultdict(list)
    for qid in sorted(set(A) | set(B)):
        if qid not in A:
            groups[(B[qid]["entry"], "missing_in_a")].append(qid)
            continue
        if qid not in B:
            groups[(A[qid]["entry"], "missing_in_b")].append(qid)
            continue
        kind = classify(A[qid], B[qid])
        if kind:
            groups[(A[qid]["entry"], kind)].append(qid)
    report = {"calls": len(set(A) | set(B)), "differing": sum(len(v) for v in groups.values()), "groups": []}
    for (entry, kind), qids in sorted(groups.items(), key=lambda kv: (-len(kv[1]), kv[0])):
        g = {"entry": entry, "kind": kind, "count": len(qids)}
        if corpus:
            g["strata"] = dict(collections.Counter(corpus[q]["stratum"] for q in qids if q in corpus).most_common())
        ex = []
        for q in qids[:examples]:
            e = {"qid": q}
            if q in corpus:
                e["args"] = corpus[q]["args"]
            for side, D in (("a", A), ("b", B)):
                r = D.get(q)
                e[side] = None if r is None else (r.get("result") if r["ok"] else r["error"])
            ex.append(e)
        g["examples"] = ex
        g["qids"] = qids
        report["groups"].append(g)
    return report


def read_corpus(path):
    out = {}
    if path:
        with open(path) as fh:
            for ln in fh:
                q = json.loads(ln)
                out[q["qid"]] = q
    return out


def without(x, keys):
    """An answer with the fields `keys` left out at every depth."""
    if isinstance(x, dict):
        return {k: without(v, keys) for k, v in x.items() if k not in keys}
    if isinstance(x, list):
        return [without(v, keys) for v in x]
    return x


def compare(a: str, b: str, corpus: str | None = None, examples: int = 5) -> dict:
    A, ma = load(a)
    B, mb = load(b)
    from idtrack_reproducibility.corpus.run_corpus import CALL_NOT_COMPARED, NOT_COMPARED as N1, \
        RANKING_NOT_COMPARED as N2
    NOT_COMPARED = {**N1, **N2}
    skip = set(ma.get("meta", {}).get("not_compared") or ()) | set(mb.get("meta", {}).get("not_compared") or ())
    if skip:  # a tree that states nothing of these fields: left out on both sides, and the report says so
        for D in (A, B):
            for r in D.values():
                if r.get("ok") and "result" in r:
                    r["result"] = without(r["result"], skip)
    calls = collections.Counter()  # a call one side states nothing of a field in: that field left out of the call
    for q in set(A) & set(B):
        left = (set(A[q].get("not_compared") or ()) | set(B[q].get("not_compared") or ())) - skip
        if left:
            calls.update(left)
            for r in (A[q], B[q]):
                if r.get("ok") and "result" in r:
                    r["result"] = without(r["result"], left)
    report = compare_records(A, B, read_corpus(corpus), examples)
    nc = {k: NOT_COMPARED.get(k, "") for k in sorted(skip)}
    nc.update({k: f"{CALL_NOT_COMPARED.get(k, '')}; in {n} calls" for k, n in sorted(calls.items())})
    return {"a": a, "b": b, "not_compared": nc, **report}


def text(report: dict) -> str:
    """The printed form: the first line is `IDENTICAL (<n> calls)` or `DIFFERENT: <k> of <n> calls`."""
    nc = "".join(f"not compared: {k} ({why})\n" for k, why in (report.get("not_compared") or {}).items())
    if not report["groups"]:
        return f"IDENTICAL ({report['calls']} calls)\n" + nc
    lines = [f"DIFFERENT: {report['differing']} of {report['calls']} calls"] + nc.splitlines()
    for g in report["groups"]:
        lines.append(f"\n== {g['entry']} / {g['kind']}: {g['count']}" + (f"  strata={g['strata']}" if "strata" in g else ""))
        for e in g["examples"]:
            s = json.dumps(e, sort_keys=True)
            lines.append("    " + s[:1500] + (" ..." if len(s) > 1500 else ""))
    return "\n".join(lines) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="compare", description=__doc__.split("\n\n")[0])
    ap.add_argument("a")
    ap.add_argument("b")
    ap.add_argument("--corpus", default=None)
    ap.add_argument("--examples", type=int, default=5)
    ap.add_argument("--json", default=None)
    args = ap.parse_args(argv)
    report = compare(args.a, args.b, args.corpus, args.examples)
    if args.json:
        with open(args.json, "w") as fh:
            json.dump(report, fh, indent=1)
    sys.stdout.write(text(report))
    return 0 if not report["groups"] else 1


if __name__ == "__main__":
    sys.exit(main())
