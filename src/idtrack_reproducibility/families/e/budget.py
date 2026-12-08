"""E6 budgets: the slowest queries of every family asked under budgets from one search state to the default.

Usage (a tree of the `convert` generation, 71690ab on: `budget_states` and `budget_seconds` are its arguments; d4c2dda
has neither):
  budget.py run --organism <o> --clone <clone> --graph <graph> --out <run>/<organism> --from <answers folder> [...]
  budget.py submit ... (one job)

The lines: the 200 slowest single calls of each run folder given with `--from` (F0's answers: the harness's sets
asked by F0's check run; family E's runs; A*'s), by their `seconds`, each with its own arguments. For each line:

- the unbounded answer U (`budget_states` 10^9, `budget_seconds` 10^6), as its canonical `to_dict()` (det.py);
- under `budget_states` b for b in 1, 2, 3, 5, 10, 20, 50, ... up to the package's default (`idtrack.settings.
  SearchSettings().budget_states`, the last rung) and `budget_seconds` 10^6, the outcome is one of three (`lawful`):
  (i) `SearchBudgetExceededError`; (ii) exactly U; (iii) an answer whose own fields equal U's, whose notes hold the
  warning `other_reading_not_followed`, and whose `other_readings` differ from U's only by one or more entries of the
  reason `not_followed`, which name no gene (the answer stands; a reading beside it was not followed within the
  budget): every reading it lists as followed is one of U's, equal to it and in U's order; every reading of U it does
  not list so is stood for by a `not_followed` entry (one of the same node and match, or one that lists every release
  of it); and a `not_followed` entry may stand where U lists no reading: the full search drops a meaning of other
  releases whose reading answers the answer's own genes (`idtrack.dating._with_other_meanings`), and where the
  budget stops that reading the package cannot know so and lists it as not followed. Never any other answer. Once a
  b gives (ii), every larger b gives (ii); once a b gives (iii) or (ii), no larger b gives the error; and since every
  rung is judged so, a reading not followed at b is not followed again or listed as U lists it at every larger b;
- under `budget_seconds` s for s in 10^-5 to 30 (states 10^9), E6's own design of a budget of seconds asked on
  purpose: the outcome is (i), (ii) or (iii);
- in a batch (`convert_many`) of the line's identifier beside two others, under `budget_states` 1: the item's status is
  `error` with the budget error, and the other items are answered (rule `typed_api` g: a batch never stops).

Each answer is read as its canonical dict (`canonical`: `to_dict()` without the explained path, through det.py's
canonical JSON) and kept in the lines' record by its digest. Each line's row is appended to `<out>/e6/lines.jsonl.part`
as it is asked, so that a run that stops goes on where it stopped (the rows there are not asked again); when every
line is asked, the run writes `<out>/e6/lines.jsonl.gz` (per line: the outcomes per budget) and `<out>/e6_report.tsv`
(per family: lines, violations by kind: partial answer, a finished answer changed by a larger budget, another error,
a batch stopped) from them.
"""
import argparse
import gzip
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
from idtrack_reproducibility.families import common as C
from idtrack_reproducibility.families import lines as L

SECONDS = [1e-5, 1e-4, 1e-3, 1e-2, 0.1, 1.0, 10.0, 30.0]
NOT_FOLLOWED, NOTE = "not_followed", "other_reading_not_followed"


def ladder(default):
    """The budgets of states asked: 1, 2, 3, then 5, 10, 20, 50, ... below the package's default, and the default."""
    out, k = [1, 2, 3], 5
    while k < default:
        out.append(k)
        k = k * 2 if str(k)[0] in "15" else k * 5 // 2
    return out + [default]


def stands_for(a, b):
    """Whether a `not_followed` entry `a` stands for U's reading `b`: it names it (the same node and match: a reading
    set aside or of another release, read beside the answer), or it lists every release of it (a meaning of other
    releases, listed by the releases at which the string has it)."""
    if (a.get("graph_id"), a.get("match")) == (b.get("graph_id"), b.get("match")):
        return True
    return bool(b.get("releases")) and set(b["releases"]) <= set(a.get("releases") or ())


def lawful(got, u):
    """The class of an answer `got` against the unbounded answer `u` (both canonical dicts): `answer` (exactly U),
    `not_followed` (U's own fields and the warning note; its readings U's but for entries `not_followed` without
    genes, each reading of U it does not list as followed stood for by one: module docstring, (iii)), or None (an
    answer the rule does not allow). A reading is matched as a whole entry, in U's order: the package's
    `OtherReading` holds no field that names one reading apart from the others."""
    if got == u:
        return "answer"
    own = {k: v for k, v in got.items() if k not in ("other_readings", "notes")}
    if own != {k: v for k, v in u.items() if k not in ("other_readings", "notes")}:
        return None
    mine, theirs = got.get("other_readings") or [], list(u.get("other_readings") or [])
    unfollowed = [a for a in mine if a.get("reason") == NOT_FOLLOWED]
    if not unfollowed or any(a.get("genes") for a in unfollowed):
        return None
    left, i = [], 0  # U's readings not listed as followed; every followed one is U's, in U's order
    for a in (a for a in mine if a.get("reason") != NOT_FOLLOWED):
        while i < len(theirs) and theirs[i] != a:
            left.append(theirs[i])
            i += 1
        if i == len(theirs):
            return None
        i += 1
    left += theirs[i:]
    if not all(any(stands_for(a, b) for a in unfollowed) for b in left):
        return None
    if not any(n.get("code") == NOTE for n in got.get("notes") or []):
        return None
    return NOT_FOLLOWED


def violations(u, by_states, by_seconds):
    """The rule's violations of one line (module docstring): `u` the unbounded outcome, `by_states` {b: outcome} in
    ascending b, `by_seconds` {s: outcome}; an outcome is ("answer", the canonical dict: `canonical`), ("budget",
    None) or ("error", text)."""
    v = []
    if u[0] != "answer":
        return [f"unbounded: {u[0]} {u[1]}"]
    kinds = {}
    for b, r in list(by_states.items()) + [(f"s{s}", r) for s, r in by_seconds.items()]:
        if r[0] == "answer":
            kinds[b] = lawful(r[1], u[1])
            if kinds[b] is None:
                v.append(f"partial_or_other_answer@{b}")
        elif r[0] == "error":
            v.append(f"other_error@{b}: {r[1]}")
        else:
            kinds[b] = "budget"
    bs = list(by_states)
    for i, b in enumerate(bs):
        later = bs[i + 1:]
        if kinds.get(b) == "answer" and any(kinds.get(x) != "answer" for x in later):
            v.append(f"finished_then_changed_after@{b}")
        if kinds.get(b) in ("answer", NOT_FOLLOWED) and any(kinds.get(x) == "budget" for x in later):
            v.append(f"answered_then_stopped_after@{b}")
    # a reading not followed at b is not followed again or listed as U lists it at every larger b: every rung's answer
    # is judged by `lawful`, which allows no other reading
    return v


def lines_of(family, organism, qids):
    """The latest line of each of the given qids (sets of tens of millions of lines read by qid, not whole)."""
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.parquet as pq
    out = {}
    d = L.query_dir(family, organism)
    for s in L.set_names(family, organism):
        p = L._set_file(d, s)
        if p.endswith(".parquet"):
            t = pq.read_table(p, filters=[("qid", "in", sorted(qids))])
            for r in t.to_pylist():
                out[r["qid"]] = L.from_row(r)
        else:
            for q in L.iter_set(p):
                if q["qid"] in qids:
                    out[q["qid"]] = q
    return out


def slowest(run, family, organism, k=200):
    """The k slowest lines (by the seconds of their call) of a run folder, with the family of its lines."""
    import pyarrow.parquet as pq
    import pandas as pd
    parts = C.answer_files(run)  # in the runner's order, so that lines of equal seconds keep one order
    if not parts:
        return []
    df = pd.concat([pq.read_table(p, columns=["qid", "seconds", "outcome"]).to_pandas() for p in parts])
    df = df[df["outcome"] != "error"].groupby("qid")["seconds"].max().sort_values(ascending=False)
    want = list(df.index[: 5 * k])
    by = lines_of(family, organism, set(want))
    out = []
    for qid in want:
        q = by.get(qid)
        if q is None or (q.get("call") or "convert") != "convert" or q.get("kwargs") or (q.get("id_codec") or "str") != "str":
            continue
        out.append(dict(family=family, qid=qid, id=q["id"], seconds=float(df[qid]),
                        kw={x: q.get(x) for x in ("from_release", "to_release", "final_database", "from_database") if q.get(x) is not None}))
        if len(out) >= k:
            break
    return out


def _kind(r, u):
    """The word of one outcome in the lines' record: `budget`, `error`, `answer` (exactly U), `not_followed`, or
    `other_answer` (outcomes as `violations` takes them)."""
    if r[0] != "answer":
        return r[0]
    return (lawful(r[1], u[1]) or "other_answer") if u[0] == "answer" else "answer"


def canonical(result):
    """A result's canonical answer as `lawful` reads it: `to_dict()` without the explained path, through det.py's
    canonical JSON (the form whose digest the lines' record keeps)."""
    from idtrack_reproducibility.families.e import det
    return json.loads(det.canon(result.to_dict() | {"path": None}))


def stored(r):
    """An outcome as the lines' record keeps it: an answer by the digest of its canonical form."""
    from idtrack_reproducibility.families.e import det
    return (r[0], det.dig(r[1])) if r[0] == "answer" else r


def done_rows(part):
    """The rows a run of this folder wrote before (its `.part` file), in order; a row cut by an interruption is asked
    again."""
    rows = []
    if os.path.exists(part):
        for x in open(part):
            try:
                rows.append(json.loads(x))
            except ValueError:
                pass
    return rows


def run(a):
    sys.path.insert(0, a.clone)
    from idtrack_reproducibility.families import adapter as F0
    import idtrack
    from idtrack.errors import SearchBudgetExceededError as Budget
    from idtrack.settings import SearchSettings
    states = ladder(SearchSettings().budget_states)
    from idtrack_reproducibility import words as W
    link = F0.link_graph(a.graph, a.out)
    api = idtrack.API.load(link)
    itf = W.interface(a.clone)
    import gc
    gc.collect()
    gc.freeze()
    picked = []
    for spec in a.sources:
        fam, run_ = spec.split("=", 1)
        picked += slowest(run_, fam, a.organism)
    os.makedirs(os.path.join(a.out, "e6"), exist_ok=True)
    part = os.path.join(a.out, "e6", "lines.jsonl.part")
    res_rows = done_rows(part)  # a run that stopped goes on where it stopped
    done = {(r["family"], r["qid"]) for r in res_rows}
    t0 = time.time()
    fh = open(part, "a")
    for q in picked:
        if (q["family"], q["qid"]) in done:
            continue

        def ask(**b):
            try:
                return ("answer", canonical(api.convert(q["id"], **W.arguments(q["kw"], itf), **b)))
            except Budget:
                return ("budget", None)
            except Exception as e:  # noqa: BLE001
                return ("error", f"{type(e).__name__}: {str(e)[:200]}")
        u = ask(budget_states=10 ** 9, budget_seconds=1e6)
        st = {b: ask(budget_states=b, budget_seconds=1e6) for b in states}
        se = {s: ask(budget_states=10 ** 9, budget_seconds=s) for s in SECONDS}
        v = violations(u, st, se)
        first = next((b for b in states if _kind(st[b], u) == "answer"), None)
        try:  # in a batch: the item stopped by the budget, the other item answered
            br = api.convert_many([q["id"], "zz_nothing_zz"], **W.arguments(q["kw"], itf), budget_states=1, budget_seconds=1e6)
            if br[0].status == "error" and br[0].error.type != "SearchBudgetExceededError":
                v.append(f"batch_item_other_error: {br[0].error.type}")
            if br[1].status == "error":
                v.append("batch_other_item_error")
        except Exception as e:  # noqa: BLE001
            v.append(f"batch_raised: {type(e).__name__}: {str(e)[:200]}")
        row = dict(q, unbounded=stored(u), states={str(k): _kind(r, u) for k, r in st.items()},
                   first_finished_states=first, seconds_outcomes={str(k): _kind(r, u) for k, r in se.items()},
                   violations=v)
        fh.write(json.dumps(row, default=str) + "\n")
        fh.flush()
        res_rows.append(json.loads(json.dumps(row, default=str)))
    fh.close()
    with gzip.open(os.path.join(a.out, "e6", "lines.jsonl.gz.tmp"), "wt") as fo:
        for r in res_rows:
            fo.write(json.dumps(r, default=str) + "\n")
    os.replace(os.path.join(a.out, "e6", "lines.jsonl.gz.tmp"), os.path.join(a.out, "e6", "lines.jsonl.gz"))
    fams = sorted({r["family"] for r in res_rows})
    hdr = ["family", "organism", "lines", "lines_with_violation", "partial_answer", "changed_by_larger", "other_error",
           "batch", "unbounded_not_answered", "median_first_finished_states", "max_first_finished_states"]
    with open(os.path.join(a.out, "e6_report.tsv"), "w") as fo:
        fo.write("\t".join(hdr) + "\n")
        for f in fams:
            rr = [r for r in res_rows if r["family"] == f]
            ff = sorted(r["first_finished_states"] for r in rr if r["first_finished_states"] is not None)

            def cnt(p):
                return sum(any(x.startswith(p) for x in r["violations"]) for r in rr)
            fo.write("\t".join(str(x) for x in [f, a.organism, len(rr), sum(bool(r["violations"]) for r in rr),
                                                cnt("partial_or_other_answer"),
                                                cnt("finished_then_changed") + cnt("answered_then_stopped"),
                                                cnt("other_error"),
                                                cnt("batch"), cnt("unbounded"), ff[len(ff) // 2] if ff else "", ff[-1] if ff else ""]) + "\n")
    json.dump(dict(organism=a.organism, lines=len(res_rows), seconds=round(time.time() - t0, 1),  # this run's own
                   clone=a.clone,
                   commit=C.git_commit(a.clone)[0], sources=a.sources), open(os.path.join(a.out, "e6", "info.json"), "w"), indent=1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("what", choices=["run", "submit"])
    ap.add_argument("--organism", required=True)
    ap.add_argument("--clone", required=True)
    ap.add_argument("--graph", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--from", dest="sources", action="append", default=[], help="<family>=<run folder of that family>")
    ap.add_argument("--mem", type=int, default=16, help="GB of the submitted job (a mouse or human run on main took more than 16)")
    a = ap.parse_args()
    a.out, a.clone, a.graph = (os.path.abspath(x) for x in (a.out, a.clone, a.graph))
    if C.generation(a.clone) != "convert":
        raise SystemExit("E6 asks budget_states and budget_seconds: a tree of the convert generation (71690ab on)")
    if a.what == "run":
        return run(a)
    logs = os.path.join(a.out, "e6", "logs")
    os.makedirs(logs, exist_ok=True)
    src = " ".join(f"--from {s}" for s in a.sources)
    from idtrack_reproducibility import jobs
    print(jobs.submit(f"e6_{a.organism}", jobs.module(C.python_for(a.clone), "idtrack_reproducibility.families.e.budget",
                                                      f"run --organism {a.organism} --clone {a.clone} --graph {a.graph} "
                                                      f"--out {a.out} {src}"),
                      logs, cpus=2, mem_gb=a.mem, time="12:00:00"))


if __name__ == "__main__":
    main()
