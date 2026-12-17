"""The tables of family G from its scored folders (docs/families/g.md, "Tables").

Usage: python -m idtrack_reproducibility.families.g.report [--organisms ...] [--out <folder>]
       python -m idtrack_reproducibility.families.g.report --publish   (after `report` and `reading`: PUBLISHED below)

Reads every scored folder `<families>/g/runs/<subject>/<form>/<organism>/` (the record's rows), G's lines (tier,
task, the source family's fields), the rule of equal truth (`<families>/g/likeforlike/<organism>/release_<T>.parquet`)
and the raw index (`<families>/g/raw/`), and writes into `--out` (default `<families>/g/report/`):

  tool_task.tsv        subject x form x organism x task: the tier's lines (without the lines their source family
                       withdrew, `excluded`, counted apart), `not_supported`, posed (answered),
                       `not_answered` (posable, no usable response stored: not answered by the service on the dates
                       asked), left out
                       by the rule of equal truth, kept, right / wrong / undetermined / error under `all` and `best`,
                       the rate with its Wilson interval, coverage (kept lines with a gene), and IDTrack's rates on
                       the same kept lines: its listing and its answer as the views `all` and `best` score them, and
                       its answer by the exact test (`answer`, `idtrack_rate_answer`; `idtrack_answer`); after every
                       other column, IDTrack's lines of each outcome behind those rates (`idtrack_<outcome>_<view>`,
                       the outcomes of `OUTCOMES`, the views `all`, `best` and `answer`)
  not_supported.tsv    subject x organism x reason: the lines a subject cannot pose, counted by reason
  by_distance.tsv      A1's and A*'s lines by distance in releases to 115: n, right, rate per subject (form best,
                       view all; IDTrack's answer by the exact test)
  forms.tsv            per subject and organism: the posed lines whose two readings differ, and how many of them
                       change their outcome between the forms
  speed.tsv            per subject and organism: requests, seconds of the requests, lines asked, seconds per 1,000 lines
  failures.tsv         per organism and task: the sets of subjects wrong (form best, view all) on the lines kept for
                       every subject of the set, counted (an UpSet's table)
  disagreements.tsv    every line where a subject (form best, view all) and IDTrack's answer by the exact test
                       disagree, its class, and a seeded
                       sample of at most 200 per subject, task and organism stratified by the outcome pair (`sampled`)
  disagreement_classes.tsv  the classes counted: `idtrack wrong` (the subject right, IDTrack wrong), `the tool wrong`
                       (IDTrack right), `both wrong`, `the truth cannot decide` (either undetermined)

Every subject is judged on the set its documented call returns, by one test: the answer is right when it is exactly
the truth's genes (the common scorer's view `all`). For a tool that is the one set it returns; for IDTrack it is its
answer, `result.targets("best")`, which the families store as the view `best` of every line (`idtrack_answer`).
IDTrack's listing of every gene a statement names (`result.targets("all")`, the view `all`) and every answer by the
lenient test (the view `best`: a non-empty part of the truth's genes) stand beside it in `tool_task.tsv`.

A table's rows follow its content (the organisms in the order asked, then subject, form and task), never the order in
which the file system lists the folders: every listing read is sorted by its paths. Beside them, `report.sets.json`
records the sha256 of each of G's sets read (`sets_read`).
"""
import argparse
import collections
import glob
import json
import os
import random

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility import rawfile
from idtrack_reproducibility.families import common as C
from idtrack_reproducibility.families import report as R
from idtrack_reproducibility.families.g import fetch as F

COUNTED = ("right", "wrong", "error")
# the outcomes `tool_task` counts in a column each, a tool's (`<outcome>_<view>`) and IDTrack's
# (`idtrack_<outcome>_<view>`); a rate is right over COUNTED, the undetermined lines set aside
OUTCOMES = ("right", "wrong", "undetermined", "error")
ANSWER = "answer"  # IDTrack's answer judged by the exact test: its key beside the views' (`idtrack_answer`)
# the tables `run` writes (their record of G's sets read: `sets_read`, `report.sets.json`)
TABLES = ("tool_task", "not_supported", "by_distance", "forms", "speed", "failures", "disagreements",
          "disagreement_classes")
DIST_BINS = ((0, 0), (1, 5), (6, 15), (16, 30), (31, 10_000))


def dist_bin(d):
    for lo, hi in DIST_BINS:
        if lo <= d <= hi:
            return f"{lo}-{hi}" if hi < 10_000 else f"{lo}+"
    return "?"


def scored(organism):
    """{(subject, form): scored folder} of an organism, in the order of (subject, form)."""
    out = {}
    for p in sorted(glob.glob(os.path.join(C.family_dir("g"), "runs", "*", "*", organism, "run.json"))):
        d = os.path.dirname(p)
        subject, form = d.split(os.sep)[-3], d.split(os.sep)[-2]
        out[(subject, form)] = d
    return out


def frame(folder):
    import pandas as pd
    import pyarrow.parquet as pq
    o = R.read_outcomes(folder, columns=["qid", "view", "outcome", "got", "reason"])
    a = pd.concat([pq.read_table(p, columns=["qid", "view", "flags"]).to_pandas() for p in C.answer_files(folder)])
    rel = {q: json.loads(f).get("release") for q, f in zip(a["qid"], a["flags"]) if isinstance(f, str) and f}
    o["release"] = o["qid"].map(rel)
    return o


def iter_answers(folder, qids, views=("all", "best")):
    """The stored answer rows (dicts) of a scored folder to the lines `qids` in the views `views`, file by file in the
    runner's order (a later row of a (qid, view) replaces an earlier one), each as `scorer.read_answers` reads it (but
    the path and the traceback); one file's rows at a time are held."""
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.parquet as pq
    want_q, want_v = pa.array(sorted(qids), type=pa.string()), pa.array(sorted(views), type=pa.string())
    for p in C.answer_files(folder):
        names = [c for c in pq.ParquetFile(p).schema_arrow.names if c not in ("path", "traceback")]
        t = pq.read_table(p, columns=names)
        t = t.filter(pc.and_(pc.is_in(t.column("qid"), value_set=want_q), pc.is_in(t.column("view"), value_set=want_v)))
        yield from t.to_pandas().to_dict("records")


def answers_of(folder, qids, views=("all", "best")):
    """{(qid, view): answer row} of a scored folder's stored answers to the lines `qids` (`iter_answers`; the last
    answer of a (qid, view) wins)."""
    return {(r["qid"], r["view"]): r for r in iter_answers(folder, qids, views)}


def genes_of(got):
    """The genes of a stored answer: a list, or a comma-separated text."""
    if got is None or (isinstance(got, float) and got != got):
        return []
    if isinstance(got, str):
        return [x for x in got.split(",") if x]
    return [str(x) for x in got]


def idtrack_answer(folder, organism, lines):
    """{qid: (outcome, reason, got, status, match)} of IDTrack's answer, `result.targets("best")` (the view `best` of
    the folder's stored answers), judged by the exact test (the common scorer's view `all`) on G's lines `lines`
    ({qid: line})."""
    from idtrack_reproducibility.families import scorer as S
    from idtrack_reproducibility.harness import score as HS
    places = HS.Places(organism)
    out = {}
    for a in iter_answers(folder, lines, ("best",)):  # scored row by row: a later answer of a line replaces it
        q = a["qid"]
        o, why = S.score_line(lines[q], "all", a, places)
        out[q] = (o, why, ",".join(genes_of(a.get("got"))), a.get("status"), a.get("match"))
    return dict(sorted(out.items()))


def likeforlike(organism):
    import pandas as pd
    out = {}
    for p in sorted(glob.glob(os.path.join(C.family_dir("g"), "likeforlike", organism, "release_*.parquet"))):
        t = pd.read_parquet(p)
        out[int(p.rsplit("_", 1)[1].split(".")[0])] = dict(zip(t["qid"], zip(t["equal"], t["reason"])))
    return out


def kept_mask(o, lines, lf):
    """(kept, left out reason) per row: a line asked at release 115 of a tool answering at T != 115 is kept when the
    rule of equal truth keeps it at T; every other posed line is kept."""
    kept, why = [], []
    for q, rel in zip(o["qid"], o["release"]):
        ln = lines.get(q)
        if ln is None or rel is None or rel != rel or ln.get("to_release") != 115 or int(rel) == 115:
            kept.append(True)
            why.append("")
            continue
        eq, r = lf.get(int(rel), {}).get(q, (False, f"no table of release {int(rel)}"))
        kept.append(bool(eq))
        why.append("" if eq else r.split(":")[0])
    return kept, why


def idtrack_rate(idt, qids, view):
    """(lines with an outcome, rate on decided lines, the lines of each outcome) of IDTrack's outcomes `idt` under
    `view` on the lines `qids`: the rate is right / (right + wrong + error), the undetermined lines set aside."""
    ic = collections.Counter(x for x in (idt.get((q, view)) for q in qids) if x)
    iden = sum(ic[x] for x in COUNTED)
    return sum(ic.values()), round(ic["right"] / iden, 4) if iden else None, ic


def run(organisms, out):
    import pandas as pd
    os.makedirs(out, exist_ok=True)
    tt, ns, dist, forms, speed, fail, dis = [], [], [], [], [], [], []
    done = []  # the organisms whose lines were read
    for org in organisms:
        sc = scored(org)
        if not sc:
            continue
        done.append(org)
        lines = {q["qid"]: q for q in F.g_lines(org, "local")}
        lf = likeforlike(org)
        idt = None
        if ("idtrack", "stated") in sc:
            idt = frame(sc[("idtrack", "stated")])
            idt = {(q, v): o for q, v, o in zip(idt["qid"], idt["view"], idt["outcome"])}
            idt.update({(q, ANSWER): x[0] for q, x in idtrack_answer(sc[("idtrack", "stated")], org, lines).items()})
        per_subject = {}
        for (subj, form), folder in sorted(sc.items()):
            if subj == "idtrack":
                continue
            info = json.load(open(os.path.join(folder, "run.json")))
            tier = (info.get("g") or {}).get("tier", "web")
            o = frame(folder)
            o["task"] = o["qid"].map(lambda q: lines.get(q, {}).get("task"))
            o["kept"], o["left_out"] = kept_mask(o, lines, lf)
            if form == "best":
                per_subject[subj] = o
            tier_all = [q for q in lines.values() if tier == "local" or q.get("tier") == "web"]
            tier_lines = [q for q in tier_all if not q.get("excluded")]  # withdrawn by the source family: never scored
            for task in sorted({q["task"] for q in tier_all}):
                n_lines = sum(1 for q in tier_lines if q["task"] == task)
                sub = o[(o.task == task)]
                row = dict(subject=subj, form=form, organism=org, task=task, tier=tier, lines=n_lines,
                           excluded=sum(1 for q in tier_all if q["task"] == task and q.get("excluded")))
                ours = {}  # IDTrack's lines of each outcome per view, the columns after every other
                for view in ("all", "best", ANSWER):
                    if view == ANSWER:  # IDTrack's answer by the exact test on the lines the tool's view `all` keeps
                        if idt is not None:
                            row[f"idtrack_n_{view}"], row[f"idtrack_rate_{view}"], ours[view] = idtrack_rate(
                                idt, k_all.qid, view)
                        continue
                    v = sub[sub.view == view]
                    row["not_supported"] = int((v.outcome == "not_supported").sum())
                    posed = v[v.outcome != "not_supported"]
                    row["posed"] = len(posed)
                    # lines the tool can pose that no usable stored response answers: not answered by the service on
                    # the dates asked (never scored, never dropped: the next pass asks them and they join the tables)
                    row["not_answered"] = n_lines - row["not_supported"] - len(posed)
                    row["left_out"] = int((~posed.kept).sum())
                    k = posed[posed.kept]
                    row["kept"] = len(k)
                    c = k.outcome.value_counts().to_dict()
                    for x in OUTCOMES:
                        row[f"{x}_{view}"] = int(c.get(x, 0))
                    den = sum(int(c.get(x, 0)) for x in COUNTED)
                    row[f"rate_{view}"] = round(c.get("right", 0) / den, 4) if den else None
                    lo, hi = R.wilson(int(c.get("right", 0)), den) if den else (None, None)
                    row[f"wilson_low_{view}"], row[f"wilson_high_{view}"] = lo, hi
                    if view == "all":
                        row["coverage"] = round(float((k.got.fillna("") != "").mean()), 4) if len(k) else None
                        k_all = k
                    if idt is not None:
                        row[f"idtrack_n_{view}"], row[f"idtrack_rate_{view}"], ours[view] = idtrack_rate(idt, k.qid,
                                                                                                         view)
                row.update({f"idtrack_{x}_{view}": int(ic[x]) for view, ic in ours.items() for x in OUTCOMES})
                tt.append(row)
            v = o[o.view == "all"]
            for reason, n in v[v.outcome == "not_supported"].reason.value_counts().items():
                ns.append(dict(subject=subj, form=form, organism=org, reason=reason, lines=int(n)))
            # speed: the raw index of the subject's stored responses
        for subj in per_subject:
            rows = []
            for f in sorted(glob.glob(os.path.join(C.family_dir("g"), "raw",
                                                   "ensembl_rest" if subj == "ensembl_rest_lookup" else subj,
                                                   "*", org, "index.jsonl"))):
                if "/_versions/" in f:
                    continue
                # the passes, not the pilot; a row cut short is left out, counted
                rows += [r for r in rawfile.jsonl_rows(f) if "@" in r["endpoint"]]
            if subj.startswith("ensembl_rest"):
                rows = [r for r in rows if r["endpoint"].startswith("lookup/symbol") == (subj == "ensembl_rest_lookup")]
            secs = sum(r.get("seconds") or 0 for r in rows)
            nl = len({q for r in rows for q in r.get("qids") or []})
            speed.append(dict(subject=subj, organism=org, requests=len(rows), seconds=round(secs, 1), lines=nl,
                              seconds_per_1000_lines=round(1000 * secs / nl, 2) if nl else None))
        # forms
        for (subj, form), folder in sorted(sc.items()):
            if form != "stated" or (subj, "best") not in sc:
                continue
            from idtrack_reproducibility.families.g import tools as T
            b, s = per_subject.get(subj), frame(folder)
            changed = {q["qid"] for q in T.in_form(list(lines.values()), "best")}
            bm = {(q, v): x for q, v, x in zip(b.qid, b.view, b.outcome)}
            sm = s[(s.view == "all") & (s.outcome != "not_supported")]
            diff = [q for q in sm.qid if q in changed]
            moved = sum(1 for q, x in zip(sm.qid, sm.outcome) if q in changed and bm.get((q, "all")) != x)
            forms.append(dict(subject=subj, organism=org, posed=len(sm), readings_differ=len(diff), outcome_moved=moved))
        # by distance (A1 and A*: the source release's distance to 115); IDTrack's answer by the exact test
        for subj, o in list(per_subject.items()) + ([("idtrack", None)] if idt is not None else []):
            if o is not None:
                v = o[(o.view == "all") & (o.outcome != "not_supported") & o.kept]
                pairs_ = zip(v.qid, v.outcome)
            else:
                pairs_ = sorted((q, x) for (q, view), x in idt.items() if view == ANSWER)
            c = collections.defaultdict(collections.Counter)
            for q, x in pairs_:
                ln = lines.get(q) or {}
                if ln.get("source_family") in ("a", "astar") and ln.get("from_release") is not None:
                    c[dist_bin(115 - int(ln["from_release"]))][x] += 1
            for b_, cc in sorted(c.items()):
                den = sum(cc[x] for x in COUNTED)
                dist.append(dict(subject=subj, organism=org, distance=b_, n=sum(cc.values()), right=cc["right"],
                                 rate=round(cc["right"] / den, 4) if den else None))
        # failures' overlap and disagreements (form best, view all, kept lines)
        wrong_by = collections.defaultdict(set)
        kept_by = collections.defaultdict(set)
        for subj, o in per_subject.items():
            v = o[(o.view == "all") & (o.outcome != "not_supported") & o.kept]
            for q, x, t in zip(v.qid, v.outcome, v.task):
                kept_by[(t, q)].add(subj)
                if x in ("wrong", "error"):
                    wrong_by[(t, q)].add(subj)
            if idt is None:
                continue
            pairs = collections.defaultdict(list)
            for q, x, t, got in zip(v.qid, v.outcome, v.task, v.got):
                y = idt.get((q, ANSWER))
                if y is None or x == y:
                    continue
                cls = ("idtrack wrong" if x == "right" and y in ("wrong", "error") else
                       "the tool wrong" if y == "right" and x in ("wrong", "error") else
                       "the truth cannot decide" if "undetermined" in (x, y) else "both wrong")
                pairs[(t, x, y)].append(dict(subject=subj, organism=org, task=t, qid=q, tool=x, idtrack=y, cls=cls,
                                             got=got, expected=",".join((lines.get(q) or {}).get("expect") or [])))
            by_task = collections.defaultdict(list)
            for (t, x, y), rs in pairs.items():
                by_task[t].append(rs)
            for t, groups in by_task.items():
                rng = random.Random(f"{C.SEED}:{org}:{subj}:{t}")
                quota, left = {}, 200
                groups = sorted(groups, key=len)
                for i, g in enumerate(groups):
                    quota[id(g)] = min(len(g), left // (len(groups) - i))
                    left -= quota[id(g)]
                for g in groups:
                    pick = {r["qid"] for r in rng.sample(sorted(g, key=lambda r: r["qid"]), quota[id(g)])}
                    for r in g:
                        dis.append(dict(r, sampled=r["qid"] in pick))
        combos = collections.Counter()
        for (t, q), subs in wrong_by.items():
            combos[(t, ",".join(sorted(subs)), len(kept_by[(t, q)]))] += 1
        for (t, subs, nk), n in sorted(combos.items()):
            fail.append(dict(organism=org, task=t, wrong=subs, subjects_kept=nk, lines=n))
    tabs = dict(tool_task=tt, not_supported=ns, by_distance=dist, forms=forms, speed=speed, failures=fail,
                disagreements=dis)
    for name, rows in tabs.items():
        pd.DataFrame(rows).to_csv(os.path.join(out, f"{name}.tsv"), sep="\t", index=False)
    d = pd.DataFrame(dis)
    written = [f"{n}.tsv" for n in tabs]
    if len(d):
        d.groupby(["subject", "organism", "task", "cls"]).agg(lines=("qid", "size"), sampled=("sampled", "sum")) \
            .reset_index().to_csv(os.path.join(out, "disagreement_classes.tsv"), sep="\t", index=False)
        written.append("disagreement_classes.tsv")
    from idtrack_reproducibility.families.g import sets_read as SR
    SR.write(os.path.join(out, "report.sets.json"), done, written)
    return {k: len(v) for k, v in tabs.items()}


# The tables published in the repository (results/g/v0.2.0/all/: the tables a manuscript cites, one row per subject,
# task, class or organism) and the per-line tables that stay in the data root (`<families>/g/report/`, listed in the
# family's data manifest): every disagreement (`disagreements.tsv`, about 1 million lines) and every sampled line read
# (`reading.tsv`), as the other families keep their per-line tables (wrong.tsv.gz, causes.tsv.gz) in their runs.
PUBLISHED = ("tool_task", "not_supported", "by_distance", "forms", "speed", "failures", "disagreement_classes",
             "reading_classes", "reading_summary")
PER_LINE = ("disagreements", "reading")
PUBLISH_DIR = os.path.join("results", "g", "v0.2.0", "all")
GENERATOR = "python -m idtrack_reproducibility.families.g.report --publish"


def publish(root):
    """The published tables (PUBLISHED) copied from `<families>/g/report/` into `results/g/v0.2.0/all/`, each with its
    `.provenance` (sources: the table in the data root, every registered scored folder's run.json, the store's summary),
    and the document's tables written from them (`write_doc`)."""
    import datetime
    import shutil
    from idtrack_reproducibility import results as RES
    data = CFG.get().root
    rep = os.path.join(C.family_dir("g"), "report")
    out = os.path.join(root, PUBLISH_DIR)
    os.makedirs(out, exist_ok=True)
    runs = [os.path.join(f, "run.json") for e, _, f in RES.registered_runs(root, data) if e["family"] == "g"]
    runs = [p for p in runs if os.path.exists(p)]
    store = os.path.join(C.family_dir("g"), "raw", "STORE_SUMMARY.tsv")
    now = datetime.datetime.now().isoformat(timespec="seconds")
    common = [(os.path.relpath(p, data), RES.sha256(p)) for p in runs + [store]]
    for name in PUBLISHED:
        src = os.path.join(rep, f"{name}.tsv")
        dst = os.path.join(out, f"{name}.tsv")
        shutil.copyfile(src, dst + ".tmp")
        os.replace(dst + ".tmp", dst)
        rel = os.path.relpath(dst, root)
        prov = [dict(file=rel, sha256="", generated_by=GENERATOR, source=s, source_sha256=h, generated_at=now)
                for s, h in [(os.path.relpath(src, data), RES.sha256(src))] + common]
        RES.write_tsv(dst + ".provenance", RES.PROV_COLS, prov)
    write_doc(root)
    return len(PUBLISHED)


ORGANISMS = ("sus_scrofa", "mus_musculus", "homo_sapiens", "macaca_mulatta", "macaca_fascicularis")
ORGANISM_NAMES = {"sus_scrofa": "pig", "mus_musculus": "mouse", "homo_sapiens": "human", "macaca_mulatta": "rhesus",
                  "macaca_fascicularis": "cynomolgus"}
SUBJECT_NAMES = {"ensembl_rest": "Ensembl REST", "ensembl_rest_lookup": "Ensembl REST `lookup/symbol`",
                 "biomart": "BioMart", "gprofiler": "g:Profiler", "mygene": "MyGene.info", "hgnc": "HGNC",
                 "uniprot": "UniProt", "bridgedb": "BridgeDb", "pyensembl": "pyensembl", "orgdb": "org.\\*.eg.db",
                 "ensdb": "EnsDb 113", "seurat": "Seurat", "gget": "gget", "limma": "limma", "hgnchelper": "HGNChelper",
                 "ncbi_files": "NCBI's files"}
GROUPS = ("truly wrong", "right under another reading", "not a question the tool claims", "the service failed")


def _pct(x):
    return "–" if x in (None, "", "nan") or x != x else f"{100 * float(x):.0f}"


def doc_tables(root):
    """{block: Markdown table} of the document's tables, from the published tables (`results/g/v0.2.0/all/`): `rates`
    (each tool's rate, form best, view all, then IDTrack's answer by the exact test and its listing on the same kept
    lines, with the kept lines; a dash where the published table holds no such rate) and `reading` (the reading's
    groups per tool and task, weighted shares)."""
    import pandas as pd
    d = os.path.join(root, PUBLISH_DIR)
    tt = pd.read_csv(os.path.join(d, "tool_task.tsv"), sep="\t")
    tt = tt[tt.form == "best"]
    lines = ["| tool | task | " + " | ".join(ORGANISM_NAMES[o] for o in ORGANISMS) + " |",
             "| --- | --- | " + " | ".join("---" for _ in ORGANISMS) + " |"]
    for (s, t), g in tt.groupby(["subject", "task"]):
        if g.rate_all.isna().all():
            continue
        cells = []
        for o in ORGANISMS:
            r = g[g.organism == o]
            if not len(r) or r.rate_all.isna().iloc[0] or r.kept.iloc[0] == 0:
                cells.append("–")
                continue
            r = r.iloc[0]
            cells.append(f"{_pct(r.rate_all)} / {_pct(r.get('idtrack_rate_answer'))} / {_pct(r.idtrack_rate_all)} "
                         f"({int(r.kept):,})")
        lines.append(f"| {SUBJECT_NAMES.get(s, s)} | {t} | " + " | ".join(cells) + " |")
    out = {"rates": "\n".join(lines)}
    rs = pd.read_csv(os.path.join(d, "reading_summary.tsv"), sep="\t")
    lines = ["| tool | task | tool wrong, read | " + " | ".join(GROUPS) + " | IDTrack wrong, read | of them a known limitation |",
             "| --- | --- | --- | " + " | ".join("---" for _ in GROUPS) + " | --- | --- |"]
    for _, r in rs.iterrows():
        lines.append(f"| {SUBJECT_NAMES.get(r.subject, r.subject)} | {r.task} | {int(r.tool_wrong_sampled):,} | "
                     + " | ".join(_pct(r[g]) for g in GROUPS)
                     + f" | {int(r.idtrack_wrong_sampled):,} | {_pct(r.idtrack_known_limitation)} |")
    out["reading"] = "\n".join(lines)
    return out


DOC = os.path.join("docs", "families", "g.md")


def doc_block(text, name):
    """The text between the document's markers of a table (`<!-- table g:<name> -->` ... `<!-- /table -->`)."""
    start = f"<!-- table g:{name} -->\n"
    i = text.index(start) + len(start)
    return i, text.index("\n<!-- /table -->", i)


def write_doc(root):
    """The document's tables (between their markers) written from the published tables."""
    p = os.path.join(root, DOC)
    text = open(p).read()
    for name, table in doc_tables(root).items():
        i, j = doc_block(text, name)
        text = text[:i] + table + text[j:]
    open(p + ".tmp", "w").write(text)
    os.replace(p + ".tmp", p)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m idtrack_reproducibility.families.g.report", description=__doc__.split("\n\n")[0])
    ap.add_argument("--organisms", default="all")
    ap.add_argument("--out", default=None)
    ap.add_argument("--publish", action="store_true", help="publish the tables in results/g/ and write the document's "
                    "tables from them (after `report` and `reading`)")
    a = ap.parse_args(argv)
    if a.publish:
        from idtrack_reproducibility.check import ROOT
        print(publish(ROOT), "tables published")
        return
    orgs = CFG.ORGANISMS if a.organisms == "all" else a.organisms.split(",")
    print(run(orgs, a.out or os.path.join(C.family_dir("g"), "report")))


if __name__ == "__main__":
    main()
