"""The adapter (F0): ask one query line of any family through one IDTrack tree, whatever its api generation.

    a = Adapter(clone, graph_file, organism, release, workdir)   # loads the graph once (gc.freeze after)
    answers = a.ask(line, explain=False)                          # one answer per view of the line

Generations (`common.generation`):

- `d4c2dda`: `API(local_repository=...).build_graph(organism, snapshot_release)`, then `API.convert_identifier`
  once per view (`best`, `all`): a line with `strategy: both` costs two calls. The ids answered are read by the
  harness's own `score.targets_of` (nothing when `no_corresponding` / `no_conversion`; with a `final_database`,
  nothing when `no_target` or another database).
- `convert` (71690ab and later): `API.load(graph)`, then one `API.convert` call; `result.targets(view)` for each
  view, with the same reading (nothing for `not_found`, `unknown_version`, `unresolved`; with a database, nothing for
  `no_target` or another database). Its interface (`words.interface`) is `0.1` (71690ab to the release 0.1.3) or
  `0.2` (IDTrack 0.2.0's): a line's database is passed as `final_database` or `to_database`, and the result's release
  read, fallback, notes and status are read through `words` (`read_at`, `fallback`, `notes`, `status`).

An answer (one per view; plain data, the runner's Parquet row, record version 1): `qid`, `view`, `outcome` (`answer`,
`timeout`, `error`, `guard`: the harness's guard stopped the call), `got` (the ids, sorted), `apart` (copies reported apart; None when the tree has no such list),
`status` (the subject's own word: `converted`, `tie`, `no_target`, `not_found`, `unknown_version`, and `unresolved`
(0.2) or `no_conversion` (d4c2dda to 0.1.3), which `words.status` reads as one; for d4c2dda derived from its flags),
`match`, `tie`, `from_release` (the release the identifier was read at: the result's `read_at`, `from_release` on
trees before 0.2.0), `fallback` (read at another release than the one given), `final_database` (of the result),
`flags` (the harness's judge reads these: `no_corresponding`, `no_conversion`, `no_target`, in d4c2dda's names, the
reference whose dict the judge was written for; every generation fills them; `read_at` holds the text of a range of
several releases where a result read one; `record_answer` the ids that Ensembl's gene record alone gives, where the
result carries them, `words.record_answer`, scored apart by `families.record_answer`; `answer_class` and `agreement`,
the class label and the agreement of origins where the engine states them, kept for the tables of the class),
`error_type`, `error_mro` (class names, for the rule `expect_error`),
`error` (message), `traceback`, `seconds` (of the call that gave this view), `calls` (calls made for the line), and
with `explain` `path` (JSON: per candidate of the view `ensembl_gene`, `target_id`, `entry_gene`, `external_jump`,
`external_gap`, `score`, `edges` [source, target, kind, release], `edge_dbs` [`<database>@<assembly>`, ...]: the format
the cause classifier reads, for both generations; `external_jump` is the candidate's links through a shared
identifier, counted from its explained path on a tree from 4ed8ba9 on, whose result has no `bridges`
(`words.bridges_of`), and `external_gap` their release distance, None there (`words.bridge_gap_of`); `score` is the
product of Ensembl's mapping scores along the path's history (0.1's ranking record), None on a tree from 944c052 on,
which states none (`words.ranking`)).

The writer: the families' truth is Ensembl's tables, the annotation's reading, so a tree whose `convert` takes
`written_by` is asked with `written_by="annotation"` (`words.FAMILIES_WRITTEN_BY`; the load record says so).

Budget: no outcome of IDTrack depends on the clock. From 71690ab on a call is bounded by the package's budget of
states (its default, unless a line of a design asks a budget on purpose), and the benchmark gives no budget of
seconds: where the package's own default budget of seconds is a number (it reads the clock unless told otherwise;
a tree without `idtrack.settings.SearchSettings` is taken so), every call passes `budget_seconds=NO_CLOCK` (10^6 s);
where the default is none, nothing (`no_clock`). A `SearchBudgetExceededError` is the outcome `timeout`: stopped on
its budget of states (or of seconds, where a line of a design asks one). A guard against a hang stays
(`GUARD_SECONDS` per call, `GUARD_ITEM_SECONDS` more per item of a batch); where it fires, the answer's outcome is
`guard`, a failure of the harness and no outcome of IDTrack (the scorer gives the line `missing` with the reason).
d4c2dda: SIGALRM at `timeout` (the harness's limit, its only bound beside its own budget of states), the outcome
`timeout`; its answers are stored and read, not asked again.

Graph files: d4c2dda and 71690ab keep the graph's manifest in `graph.graph["manifest"]`; from graph format 3 on the
file's own record is `graph.record` (`content_digest`, `package_commit`). Either is read into the load record.

Database names: from graph format 3 on, a graph records the names Ensembl gives a database at some release that the
graph gives another name (`graph.renamed_databases`, rule `one_kind_per_database`). A line's `final_database` and
`from_database` are asked under the graph's name where the graph records the line's name so; the comparison of the
answer's database uses the name asked. A graph without the record (d4c2dda, 71690ab) is asked as the line names it.

Label rows: from graph format 3 on, a database whose label rows and accession rows Ensembl gives one name (`RFAM`) has
its labels under a name of their own (rule `one_kind_per_database`; the graph's `record.label_names`, by Ensembl's
database name). A line that asks a database's labels says so (`from_database_rows: labels`) and is asked under the
graph's name for those labels where the graph records one; a graph without the record (d4c2dda, 71690ab) holds labels
and accessions under Ensembl's one name and is asked under it.
"""
import gc
import json
import math
import os
import signal
import sys
import time
import traceback

from idtrack_reproducibility import words as W
from idtrack_reproducibility.families import common as C


class QueryTimeout(BaseException):  # not an Exception: the package must not swallow it
    pass


NO_CLOCK = 1e6
"""The budget of seconds that is no bound (11.6 days): passed where the package's own default reads the clock."""
GUARD_SECONDS = 1800.0
"""The guard against a hang, per call. The largest search measured on the twelve graphs of Ensembl 116 counts 6,293,041
states and takes about two minutes (a zebrafish accession read at release 59: the package's page of limitations, the
table of its search budget), under the package's default budget of 10,000,000 states; an asking holds a few searches,
and 1,800 s is fifteen times that search, far above what the budget of states can take."""
GUARD_ITEM_SECONDS = 1.0
"""The guard's allowance per item of a batch, beside `GUARD_SECONDS`: a batch may rightly hold many long searches."""


def no_clock(idtrack=None):
    """The arguments that keep a call of a convert-generation tree off the clock: `{"budget_seconds": NO_CLOCK}` where
    the package's default budget of seconds is a number (`idtrack.settings.SearchSettings`), or where the tree has
    no such settings; `{}` where the default is none."""
    import importlib
    try:
        settings = importlib.import_module("idtrack.settings")
        default = settings.SearchSettings().budget_seconds
    except (ImportError, AttributeError):
        return {"budget_seconds": NO_CLOCK}
    return {} if default is None else {"budget_seconds": NO_CLOCK}


def _alarm(signum, frame):
    raise QueryTimeout()


def decode_id(line):
    """The identifier argument of a line (`id_codec`: str, json, bytes_hex, float_nan)."""
    codec = line.get("id_codec") or "str"
    v = line["id"]
    if codec == "str":
        return v
    if codec == "json":
        return json.loads(v)
    if codec == "bytes_hex":
        return bytes.fromhex(v)
    if codec == "float_nan":
        return math.nan
    raise ValueError(f"unknown id_codec {codec}")


def graph_manifest(graph):
    """{content_digest, package_commit} of a loaded graph: the file's record (graph format 3 on: `graph.record`), else
    the manifest that d4c2dda and 71690ab keep in `graph.graph["manifest"]`; {} when neither is there."""
    record = getattr(graph, "record", None)
    if record is not None and not callable(record):
        return dict(content_digest=getattr(record, "content_digest", None),
                    package_commit=getattr(record, "package_commit", None))
    inner = getattr(graph, "graph", None)
    return (inner.get("manifest") if isinstance(inner, dict) else None) or {}


def label_names(graph):
    """{Ensembl's database name: the graph's name for its label rows} as the graph records it (graph format 3 on); {}
    for a graph without the record."""
    try:
        record = getattr(graph, "record", None)
        names = getattr(record, "label_names", None) if record is not None and not callable(record) else None
    except Exception:  # noqa: BLE001  a graph of an older format may raise on a missing record field
        return {}
    return dict(names) if isinstance(names, dict) else {}


def renamed_databases(graph):
    """{name Ensembl gives a database at some release: the graph's name for it} as the graph records it (graph format
    3 on); {} for a graph without the record."""
    try:
        renamed = getattr(graph, "renamed_databases", None)
    except Exception:  # noqa: BLE001  a graph of an older format may raise on a missing record field
        return {}
    return dict(renamed) if isinstance(renamed, dict) else {}


def link_graph(graph, workdir):
    """Link the graph file into <workdir>/repo/ (nothing is written beside the original); return the link."""
    repo = os.path.join(workdir, "repo")
    os.makedirs(repo, exist_ok=True)
    link = os.path.join(repo, os.path.basename(graph))
    try:  # shards start at the same time: the first one makes the link
        os.symlink(os.path.abspath(graph), link)
    except FileExistsError:
        pass
    if os.path.realpath(link) != os.path.realpath(graph):
        raise SystemExit(f"{link} points to {os.path.realpath(link)}, not to {graph}: use another run folder")
    return link


class Adapter:
    def __init__(self, clone, graph, organism, release, workdir, timeout=30.0, guard=GUARD_SECONDS):
        self.clone, self.organism, self.release, self.timeout = os.path.abspath(clone), organism, release, timeout
        self.guard = guard or GUARD_SECONDS  # the convert generation's guard against a hang; `timeout`: d4c2dda's alarm
        self.gen = C.generation(self.clone)
        self.interface = W.interface(self.clone) if self.gen == "convert" else None
        sys.path.insert(0, self.clone)
        import idtrack  # noqa: E402

        self.idtrack = idtrack
        if os.path.isdir(graph):
            raise SystemExit("--graph is the graph file (it is linked into the run folder)")
        link = link_graph(graph, workdir)
        repo = os.path.dirname(link)
        before = set(os.listdir(repo))
        t0 = time.time()
        if self.gen == "d4c2dda":
            self.api = idtrack.API(local_repository=repo)
            self.api.build_graph(organism_name=organism, snapshot_release=release)
            self.graph = self.api.track.graph
            from idtrack._track import SearchBudgetExceededError as Budget
        else:
            self.api = idtrack.API.load(link)
            self.graph = self.api.graph
            from idtrack.errors import SearchBudgetExceededError as Budget
        self.budget_error = Budget
        self.no_clock = no_clock() if self.gen == "convert" else {}
        # the families' truth is Ensembl's tables: a tree whose `convert` takes the writer is asked as the annotation
        self.written_by = W.FAMILIES_WRITTEN_BY if self.gen == "convert" and W.takes(self.api, "written_by") else None
        manifest = graph_manifest(self.graph)
        self.renamed = renamed_databases(self.graph)
        self.label_names = label_names(self.graph)
        gc.collect()
        gc.freeze()  # a full collection over the loaded graph pauses for seconds; it would be counted as query time
        signal.signal(signal.SIGALRM, _alarm)
        self.info = dict(generation=self.gen, interface=self.interface, written_by=self.written_by,
                         no_clock=self.no_clock, guard_seconds=self.guard if self.gen == "convert" else None,
                         idtrack_file=idtrack.__file__, pythonhashseed=os.environ.get("PYTHONHASHSEED"),
                         python=sys.version.split()[0], load_seconds=round(time.time() - t0, 1), graph=os.path.abspath(graph),
                         graph_real=os.path.realpath(graph), files_written_in_repo=sorted(set(os.listdir(repo)) - before),
                         content_digest=manifest.get("content_digest"), package_commit=manifest.get("package_commit"),
                         renamed_databases=dict(sorted(self.renamed.items())), label_names=dict(sorted(self.label_names.items())))

    def database(self, name):
        """The name a line's database is asked under in this graph (the graph's own name where it records the line's
        name as renamed; else the name itself)."""
        return self.renamed.get(name, name) if isinstance(name, str) else name

    def from_database(self, line):
        """The name a line's `from_database` is asked under: a line asking a database's labels
        (`from_database_rows: labels`) under the graph's name for them where the graph records one; else `database`."""
        name = line["from_database"]
        if line.get("from_database_rows") == "labels" and isinstance(name, str) and name in self.label_names:
            return self.label_names[name]
        return self.database(name)

    # ---------------- one line ----------------

    def ask(self, line, explain=False):
        vs = ["best", "all"] if (line.get("strategy") or "best") == "both" else [line.get("strategy") or "best"]
        if self.gen == "d4c2dda":
            out = [self._ask_d4c2dda(line, v, explain) for v in vs]
        else:
            out = self._ask_convert(line, vs, explain)
        for a in out:
            a["calls"] = len(vs) if self.gen == "d4c2dda" else 1
        return out

    def _call(self, fn, limit=None):
        """Run fn() under the guard (or `limit` seconds of the whole call: a batch of many items); returns (result,
        None) or (None, failure dict). The guard that fires is the outcome `guard` (a failure of the harness); on
        d4c2dda the alarm at `timeout` is its outcome `timeout`, as it always was."""
        limit = limit or (self.timeout if self.gen == "d4c2dda" else self.guard)
        t0 = time.perf_counter()
        try:
            signal.setitimer(signal.ITIMER_REAL, limit)
            try:
                res = fn()
            finally:
                signal.setitimer(signal.ITIMER_REAL, 0)
            return res, None, time.perf_counter() - t0
        except QueryTimeout:
            if self.gen == "d4c2dda":
                return None, dict(outcome="timeout", error_type="alarm", error=f"over {limit} s"), \
                    time.perf_counter() - t0
            return None, dict(outcome="guard", error_type="guard",
                              error=f"stopped by the harness's guard after {limit} s"), time.perf_counter() - t0
        except self.budget_error as e:
            return None, dict(outcome="timeout", error_type=type(e).__name__, error=str(e)[:500]), time.perf_counter() - t0
        except Exception as e:  # noqa: BLE001  a crash on a valid query is a result
            return None, dict(outcome="error", error_type=type(e).__name__, error_mro=[k.__name__ for k in type(e).__mro__],
                              error=f"{type(e).__name__}: {e}"[:500], traceback=traceback.format_exc()[-1200:]), \
                time.perf_counter() - t0

    @staticmethod
    def _blank(line, view):
        return dict(qid=line["qid"], view=view, outcome="answer", got=[], apart=None, status=None, match=None, graph_id=None, tie=None,
                    from_release=None, fallback=None, final_database=None, flags=None, error_type=None, error_mro=None,
                    error=None, traceback=None, seconds=None, calls=None, path=None)

    def _ask_d4c2dda(self, line, view, explain):
        from idtrack_reproducibility.harness import score  # the harness's reading of d4c2dda's answer (score.targets_of)

        kw = dict(from_release=line.get("from_release"), to_release=line.get("to_release"),
                  final_database=line.get("final_database"), strategy=view)
        if explain:
            kw["explain"] = True
        if line.get("from_database") is not None:
            kw["from_database"] = line["from_database"]
        ident = decode_id(line)
        res, fail, sec = self._call(lambda: self.api.convert_identifier(ident, **kw))
        a = self._blank(line, view)
        a["seconds"] = round(sec, 6)
        if fail:
            a.update(fail)
            return a
        a["got"] = sorted(set(score.targets_of(res, line)))
        if "alternative_locus_genes" in res:
            a["apart"] = sorted(str(x) for x in res["alternative_locus_genes"])
        a["flags"] = {f: bool(res.get(f)) for f in ("no_corresponding", "no_conversion", "no_target") if f in res}
        if res.get("no_corresponding"):
            a["status"] = "unknown_version" if res.get("known_versions") else "not_found"
        elif res.get("no_conversion"):
            a["status"] = "no_conversion"
        elif res.get("no_target"):
            a["status"] = "no_target"
        elif res.get("tie"):
            a["status"] = "tie"
        else:
            a["status"] = "converted"
        a.update(match=res.get("match"), graph_id=res.get("graph_id"), tie=bool(res.get("tie")), from_release=res.get("from_release"),
                 fallback=res.get("from_release_fallback"), final_database=res.get("final_database"))
        if explain:
            a["path"] = json.dumps(self._paths_d4c2dda(res.get("the_path") or []), default=str)
        return a

    def fill(self, a, res, view="best"):
        """The answer row's fields read from a ConversionResult (71690ab on) for one view, in the record's columns (the
        ids apart); where the result carries Ensembl's gene record's own answer, its ids in `flags.record_answer`."""
        a.update(status=res.status, match=res.match, graph_id=res.graph_id, tie=bool(res.tie),
                 from_release=W.read_at(res, self.interface), fallback=W.fallback(res, self.interface),
                 final_database=res.final_database)
        a["flags"] = dict(no_corresponding=res.status in ("not_found", "unknown_version"),
                          no_conversion=W.status(res.status) == "unresolved", no_target=bool(res.no_target))
        rng = W.read_at_range(res, self.interface)
        if rng is not None:
            a["flags"]["read_at"] = rng
        rec = W.record_answer(res, view)
        if rec is not None:
            a["flags"]["record_answer"] = rec
        label, agreement = W.answer_class(res)
        if label is not None or agreement is not None:  # the class of the answer, for the tables of the class
            a["flags"].update(answer_class=label, agreement=agreement)

    def _ask_convert(self, line, views, explain):
        db = self.database(line.get("final_database"))
        kw = W.arguments(dict(from_release=line.get("from_release"), to_release=line.get("to_release"),
                              final_database=db, **self.no_clock), self.interface)
        if self.written_by:
            kw["written_by"] = self.written_by
        if explain:
            kw["explain"] = True
        if line.get("from_database") is not None:
            kw["from_database"] = self.from_database(line)
        ident = decode_id(line)
        res, fail, sec = self._call(lambda: self.api.convert(ident, **kw))
        out = []
        for v in views:
            a = self._blank(line, v)
            a["seconds"] = round(sec, 6)
            if fail:
                a.update(fail)
                out.append(a)
                continue
            got = list(res.targets(v))
            if W.status(res.status) in ("not_found", "unknown_version", "unresolved"):
                got = []
            if db and (res.no_target or res.final_database not in (None, db)):
                got = []
            a["got"] = sorted(set(str(x) for x in got))
            a["apart"] = sorted(str(x) for x in res.alternative_locus_genes)
            self.fill(a, res, v)
            if explain:
                a["path"] = json.dumps(self._paths_convert(res, v), default=str)
            out.append(a)
        return out

    # ---------------- explained paths, in one format for both generations ----------------

    def _edge_dbs_d4c2dda(self, edges):
        G = self.graph
        dbs = []
        for e in edges:
            a, b = e[0], e[1]
            rel = e[3] if len(e) > 3 else None
            if a is None or b is None:
                dbs.append(None)
                continue
            ens_a, ens_b = bool(C.ENS_ID.match(str(a))), bool(C.ENS_ID.match(str(b)))
            ext, ens = (b, a) if ens_a and not ens_b else ((a, b) if ens_b and not ens_a else (None, None))
            if ext is None:
                dbs.append(None)
                continue
            found = set()
            try:
                for t, c in G.xref_edges(ext):
                    if t == ens:
                        for d, asm, rs in c.items:
                            if rel is None or rel in rs:
                                found.add(f"{d}@{asm}")
            except Exception as ex:  # noqa: BLE001
                found.add(f"?{type(ex).__name__}")
            dbs.append(sorted(found))
        return dbs

    def _paths_d4c2dda(self, the_path, keep=40):
        out, seen = [], {}
        for p in the_path:
            k = str(p.get("ensembl_gene"))
            if seen.get(k, 0) >= 2:
                continue
            seen[k] = seen.get(k, 0) + 1
            q = dict(ensembl_gene=p.get("ensembl_gene"), target_id=p.get("target_id"), entry_gene=p.get("entry_gene"),
                     external_jump=p.get("external_jump"), external_gap=p.get("external_gap"), score=p.get("score"),
                     edges=p.get("edges") or [])
            q["edge_dbs"] = self._edge_dbs_d4c2dda(q["edges"])
            out.append(q)
            if len(out) >= keep:
                break
        return out

    def _paths_convert(self, res, view, keep=40):
        steps = res.path.steps if res.path is not None else ()
        out, seen = [], {}
        for c in res.view(view):
            if seen.get(c.gene, 0) >= 2:
                continue
            seen[c.gene] = seen.get(c.gene, 0) + 1
            idx = list(c.path) + list(c.final_path)
            edges, dbs = [], []
            for i in idx:
                s = steps[i]
                edges.append([s.source, s.target, s.kind, s.release if s.release is not None else s.new_release])
                dbs.append([f"{d}@{s.assembly}" for d in s.databases] if s.databases else None)
            out.append(dict(ensembl_gene=c.gene, target_id=c.target, entry_gene=c.entry_gene,
                            external_jump=W.bridges_of(c, steps), external_gap=W.bridge_gap_of(c),
                            score=W.ranking(c, "score"),
                            edges=edges, edge_dbs=dbs))
            if len(out) >= keep:
                break
        return out
