"""The routes' answers to the experiment's id lines, from the stores and the stored tables only (no network).

Each route gives, per line, an answer the common scorer reads (`outcome`, `got`, `flags` with the release the route
answers at), and its own fields (`status`, `levels`, `requests`):

- `rest_one`: Ensembl REST `archive/id` asked once (family G's adapter on G's store, form `best`: the id without its
  version): a current id itself, a retired one its `possible_replacement` ids. REST's release (`REST_RELEASE`).
- `rest_followed`: the same service asked again for every replacement that is not current, until each chain ends
  (`follow.chase` on G's store and this experiment's): the current ids reached. REST's release. `levels`: the requests
  a patient user makes for the id (one per step of the longest chain).
- `rest_followed_target`: the followed chains stopped at the first ids that Ensembl's GTF of the target release holds
  (as the harness's check against REST reads them): the same records, read at the target, so the rule of equal truth
  is not needed.
- `converter`: the ID History Converter's answer. The web tool runs Ensembl's `IDmapper.pl` (public-plugins
  `tools_hive/conf/SiteDefs.pm`, `IDMAPPER_SCRIPT`), which prints every row of `stable_id_event` whose old id is the
  id asked, ordered by version and release; its answer is the new ids of the id's latest mapping session (none where
  that row is `<retired>`). Read here from the target release's core tables of the truth store, so it answers at the
  target (the web tool answers at its site's release, from the same table of that release).
  This is `converter_rows` (the rows as printed, one step); the converter's tree is read by two rules fixed before
  any scoring: `converter_all`, every current id of the id's tree of successors (every successor of every session,
  from the line's release to the target: `Truth.walk_fwd`, not strict), and `converter_best`, the best-scored branch
  (at each session the successors with the highest mapping score, ties kept; an id carried to itself keeps itself only
  if that row scores highest).
- `walk`: Ensembl's recorded events walked from the line's release to the target (the harness's `Truth.walk_fwd`,
  strict): the converter's rows followed to the end, which the converter leaves to its user. It is also the
  release-aware baseline (the id read with its own release's gene table, joined by gene id, the record walked to the
  release asked).
- `recipe`: the two-line recipe: the id itself where Ensembl's GTF of the target holds it, else its gene name at the
  line's release (the GTF of that release) read as a name of the target (exact; no updater is at hand for every
  organism).
- `nothing`: the empty answer on every line (the baseline a silent tool scores).
"""
import json

from idtrack_reproducibility.experiments import composed as CO
from idtrack_reproducibility.experiments.tools import common as E
from idtrack_reproducibility.experiments.tools import follow as FW
from idtrack_reproducibility.families import common as C
from idtrack_reproducibility.families.g import adapters as A
from idtrack_reproducibility.families.g import tools as T

REST_RELEASE = E.REST_RELEASE
# The sources each route reads (`experiments/composed.py`; IDTrack's routes, `idtrack_*`, are IDTrack's by name), one
# row per route the score scores (`score.ROUTES`): REST, the converter and the walk read Ensembl's record; `recipe`
# reads the target's GTF by id, else the name the line's release's GTF gives it in the target's: Ensembl's annotation
# alone, one source; `hca_rule` reads the target's GTF and the gene events of Ensembl's record: Ensembl's annotation
# with its recorded history, one source; `geneslator` is its package's database; `nothing` answers nothing. No route
# here is composed.
ROUTE_SOURCES = {"rest_one": ("ensembl",), "rest_followed": ("ensembl",), "rest_followed_target": ("ensembl",),
                 "converter_rows": ("ensembl",), "converter_all": ("ensembl",), "converter_best": ("ensembl",),
                 "walk": ("ensembl",), "recipe": ("ensembl",), "hca_rule": ("ensembl",), "nothing": ("none",),
                 "geneslator": ("geneslator",)}


def sealed(route):
    """Whether the held-out rows of `route` are sealed (`composed.sealed`): IDTrack's routes; none here is composed."""
    return CO.sealed(ROUTE_SOURCES, route)


def _ans(got, release, status, **extra):
    return dict(outcome="answer", got=sorted({C.base_id(x) for x in got}), status=status,
                flags=json.dumps({"release": release}), extra=extra)


def posed(lines, organism):
    """The lines Ensembl REST can pose (all of G's id lines of the web tier; `tools.EnsemblRest.posable`)."""
    tool = T.TOOLS["ensembl_rest"]
    return [q for q in lines if tool.posable(q, organism)[0] is not None]


def rest_one(lines, organism):
    got = A.answers("ensembl_rest", organism, str(REST_RELEASE), lines, form="best")
    out = {}
    for q in lines:
        a = got.get(q["qid"])
        if a is None:
            continue
        if a.outcome != "answer":
            out[q["qid"]] = dict(outcome=a.outcome, got=[], error=a.error, status=a.status,
                                 flags=json.dumps({"release": REST_RELEASE}), extra={})
        else:
            out[q["qid"]] = _ans(a.got, REST_RELEASE, a.status, requests=1)
    return out


def rest_followed(lines, organism, at_target=None):
    """The followed service; with `at_target` (the ids of Ensembl's GTF of the target release) a chain stops at the
    first ids it holds."""
    recs, asked, _, _ = FW.read_records([FW.g_store(organism), FW.own_store(organism)])
    out = {}
    for q in lines:
        x = C.base_id(q["id"])
        if x not in asked:
            continue  # not asked of the service (the line is not answered)
        if at_target is None:
            cur, dead, missing, levels = FW.chase(x, recs)
            status = ("current" if cur == {x} else "replaced") if cur else ("not_found" if missing and not dead else
                                                                             "retired")
            out[q["qid"]] = _ans(cur, REST_RELEASE, status, levels=levels, dead=len(dead), missing=len(missing),
                                 requests=levels)
        else:
            got, levels = _chase_until(x, recs, at_target)
            out[q["qid"]] = _ans(got, E.TARGET, "found" if got else "nothing", levels=levels, requests=levels)
    return out


def _chase_until(x, recs, keep):
    seen, frontier, got, levels = set(), {x}, set(), 0
    while frontier:
        levels += 1
        nxt = set()
        for y in sorted(frontier):
            seen.add(y)
            if y in keep:
                got.add(y)
                continue
            rec = recs.get(y)
            if rec is None or FW.is_current(rec):
                continue
            nxt.update(C.base_id(p) for p in FW.replacements(rec) if C.base_id(p) not in seen)
        frontier = nxt
    return got, levels


def converter_rows(lines, truth):
    """`IDmapper.pl`'s latest rows for each id, from the core tables `truth` (a harness `Truth`) holds."""
    last = {}
    for s in truth.order:  # sessions in the order they take effect: a later session's rows replace an earlier one's
        for old, news in truth.succ[s].items():
            last[old] = news
    out = {}
    for q in lines:
        x = C.base_id(q["id"])
        news = last.get(x)
        if news is None:
            status = "current" if x in truth.genes.get(truth.T, {}) else "no_rows"
            out[q["qid"]] = _ans([x] if status == "current" else [], truth.T, status)
            continue
        got = {n for n in news if n}
        out[q["qid"]] = _ans(got, truth.T, "retired" if not got else ("current" if got == {x} else "replaced"))
    return out


def walk(lines, truth):
    out = {}
    for q in lines:
        x = C.base_id(q["id"])
        a = q.get("from_release")
        if a is None:
            a = max(truth.present.get(x) or {truth.T})
        got = truth.walk_fwd(x, int(a), truth.T, True) if int(a) < truth.T else ({x} if x in truth.genes[truth.T] else set())
        out[q["qid"]] = _ans(got, truth.T, "found" if got else "nothing")
    return out


def nothing(lines):
    return {q["qid"]: _ans([], E.TARGET, "nothing") for q in lines}


def _release(q, truth, x):
    a = q.get("from_release")
    if a is None:
        a = max(truth.present.get(x) or {truth.T})
    return int(a)


def converter_all(lines, truth):
    out = {}
    for q in lines:
        x = C.base_id(q["id"])
        a = _release(q, truth, x)
        got = truth.walk_fwd(x, a, truth.T, False) if a < truth.T else ({x} if x in truth.genes[truth.T] else set())
        out[q["qid"]] = _ans(got, truth.T, "found" if got else "nothing")
    return out


def scored_steps(truth, gene_events):
    """{session: {old: {new: score}}} of the gene events (`record.events`)."""
    import collections
    sc = collections.defaultdict(lambda: collections.defaultdict(dict))
    for o, n, s, score in gene_events:
        if o:
            sc[s][o][n] = max(score, sc[s][o].get(n, float("-inf")))
    return sc


def converter_best(lines, truth, scores):
    out = {}
    for q in lines:
        x = C.base_id(q["id"])
        a = _release(q, truth, x)
        fr = {x}
        if a < truth.T:
            for s in truth.sessions_between(a, truth.T):
                nxt = set()
                for y in fr:
                    row = scores[s].get(y)
                    if row is None:
                        nxt.add(y)
                        continue
                    cand = {n: v for n, v in row.items() if n}
                    if not cand:
                        continue
                    top = max(cand.values())
                    nxt |= {n for n, v in cand.items() if v == top}
                fr = nxt
            fr = {y for y in fr if truth.T in truth.present.get(y, ())}
        else:
            fr = fr if x in truth.genes[truth.T] else set()
        out[q["qid"]] = _ans(fr, truth.T, "found" if fr else "nothing")
    return out


def recipe(lines, truth):
    import collections
    by_name = collections.defaultdict(set)
    for g, r in truth.genes[truth.T].items():
        if r.get("gene_name"):
            by_name[r["gene_name"]].add(g)
    out = {}
    for q in lines:
        x = C.base_id(q["id"])
        if x in truth.genes[truth.T]:
            out[q["qid"]] = _ans([x], truth.T, "by_id")
            continue
        a = _release(q, truth, x)
        name = (truth.genes.get(a, {}).get(x) or {}).get("gene_name")
        got = by_name.get(name, set()) if name else set()
        out[q["qid"]] = _ans(got, truth.T, "by_name" if got else ("name_absent" if name else "no_name"))
    return out


def geneslator(lines, organism, folder):
    """Geneslator's answer, as its `mapIds(db, keys, column = "ENSEMBL", keytype = "ENSEMBL", search.archives = TRUE,
    multiVals = "list")` gives it (geneslator `R/db-querying.R`, main branch): the keytypes ENSEMBL then ENSEMBLOLD,
    each against the columns ENSEMBL then ENSEMBLOLD, the first that finds a value answering; the query of
    AnnotationDbi's `select` (the gene records whose table holds the key, joined by `_id`), run here on the database
    file of the record fetched (read only). The release its data hold is not written in the database: see
    `geneslator_release`."""
    import sqlite3
    name = {"homo_sapiens": "Hsapiens", "mus_musculus": "Mmusculus", "sus_scrofa": "Sscrofa"}.get(organism)
    if name is None:
        return {}
    db = sqlite3.connect(f"file:{folder}/org.{name}.db.sqlite?mode=ro", uri=True)
    table = {"ENSEMBL": ("ensembl", "ENSEMBL"), "ENSEMBLOLD": ("ensemblOld", "ENSEMBLOLD")}
    idx = {}
    for kt, (tab, col) in table.items():
        by_key, by_id = {}, {}
        for _id, v in db.execute(f"select _id, {col} from {tab}"):
            by_key.setdefault(v, set()).add(_id)
            by_id.setdefault(_id, set()).add(v)
        idx[kt] = (by_key, by_id)
    out = {}
    for q in lines:
        x = C.base_id(q["id"])
        got, how = set(), "not_found"
        for kt in ("ENSEMBL", "ENSEMBLOLD"):
            for col in ("ENSEMBL", "ENSEMBLOLD"):
                if got:
                    break
                recs = idx[kt][0].get(x, set())
                got = set().union(*(idx[col][1].get(r, set()) for r in recs)) if recs else set()
                if got:
                    how = f"{kt}->{col}"
        out[q["qid"]] = _ans(got, REST_RELEASE, how)
    return out


def geneslator_release(organism, folder, truth):
    """Which release the database's current Ensembl ids hold: how many are genes of Ensembl's GTF of the target release
    and how many of the gene table of the core of REST's release (`REST_RELEASE`, the truth store); where the two
    releases are one, the two counts are of one release."""
    import gzip
    import os
    import sqlite3
    from idtrack_reproducibility.harness import harness_lib as H
    name = {"homo_sapiens": "Hsapiens", "mus_musculus": "Mmusculus", "sus_scrofa": "Sscrofa"}[organism]
    db = sqlite3.connect(f"file:{folder}/org.{name}.db.sqlite?mode=ro", uri=True)
    ids = {v for (v,) in db.execute("select ENSEMBL from ensembl")}
    raw = os.path.join(H.truth_dir(organism), "core")
    f = [x for x in os.listdir(raw) if x.endswith(".gene.txt.gz") and f"_core_{REST_RELEASE}_" in x]
    g_rest = set()
    if f:
        with gzip.open(os.path.join(raw, f[0]), "rt") as fh:
            for line in fh:
                for tok in line.split("\t"):
                    if tok.startswith("ENS") and tok[3:4].isalpha():
                        g_rest.add(tok)
                        break
    g_target = set(truth.genes[truth.T])
    return dict(organism=organism, ids=len(ids), target=truth.T, rest_release=REST_RELEASE,
                in_target=len(ids & g_target), in_rest_release=len(ids & g_rest),
                only_rest_release=len((ids & g_rest) - g_target), only_target=len((ids & g_target) - g_rest),
                in_neither=len(ids - g_target - g_rest))


def hca_rule(lines, truth, gene_events):
    """The consortium validator's rule (clevercanary/hca-validation-tools, `notebooks/retired-ensembl-identifiers.ipynb`,
    main branch, fetched 2026-11-30), run on the stored core of the target release instead of Ensembl's MySQL server:
    an id the reference (here Ensembl's GTF of the target) holds is itself; otherwise its gene events to a different id
    with a score above 0 in any session give its successor, one per id (`dict(zip(retired, successor))`: the last row
    the query returns; here the last row in the dump's order), followed until an id the reference holds, else nothing.
    Its
    coordinate check is evidence beside the answer and does not change it."""
    edges = {}
    for o, n, _, score in gene_events:
        if o and n and o != n and score > 0:
            edges[o] = n
    cur = set(truth.genes[truth.T])
    out = {}
    for q in lines:
        x = C.base_id(q["id"])
        if x in cur:
            out[q["qid"]] = _ans([x], truth.T, "current")
            continue
        seen, y = set(), x
        while y in edges and y not in seen:
            seen.add(y)
            y = edges[y]
        out[q["qid"]] = _ans([y] if y in cur else [], truth.T, "resolved" if y in cur else "deleted")
    return out
