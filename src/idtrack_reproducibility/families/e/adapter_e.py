"""Family E's adapter: F0's adapter (`../adapter.py`) widened to every call and argument family E asks.

A line of family E is F0's line (docs/families/f0.md, "The query line") plus:

- `call`: `convert` (default; F0's reading of the answer), `convert_many` (a batch; the item `pos` is scored, or the
  call as a whole when `pos` is None), `infer_source`, `date_list` (a list dated, read as source inference is: the
  releases of its range, or its assembly with `mode: assembly`), `classify` (a batch converted, then classified), `api` (any
  other method of the API: `method`, `args`, `kwargs`).
- `kwargs`: arguments of the call, each an *encoded value* (below); they replace the line's typed fields
  (`from_release`, `to_release`, `final_database`, `from_database`), so a release can be `"115"`, `115.0`, `True`,
  NaN or a NumPy integer. A published line names the arguments as the interface of its time did (`final_database`,
  `allow_bridges`); they are passed in the names of the tree's interface (`words.arguments`: `to_database`,
  `inference` on a tree of 0.2.0).
- `id_codec`: F0's codecs (`str`, `json`, `bytes_hex`, `float_nan`) plus `enc` (`id` is the JSON of an encoded value).
- `batch` (a list of encoded values) and `batch_container` (`list` default, `tuple`, `np_object`, `np_str`,
  `pd_series`, `pd_series_string`, `pd_index`, `pd_categorical`, `generator`, `set`, `str`: the batch argument as
  that container; `str` passes the first item alone as the batch), `pos`; or `batch_ref` = {"set": <set>, "key": <k>}
  in place of `batch`: the list `<k>` of the set's published lists (`<set>.lists.json.gz` beside the set, its sha256
  in the set's manifest), for lists of tens of thousands of items that many lines share (one line per item asked).
  A batch of a `batch_ref` is converted once per set of arguments and its result kept for the lines that follow
  (the two latest batches; a set holds the lines of one list together), each such line's `flags.batch_cached` says so.
- `generations`: the api generations the line is asked on (default both; a line whose argument only one generation
  has names it). A line whose `call` the tree's API no longer has (`words.removed_calls`: `classify` and
  `infer_source` on the trees of 0.2.0 that removed them) is asked through the call of that tree that answers what it
  asks, where there is one (`families/asked.py`, `asked_call`: a line of `infer_source` whose only argument is the mode `release` or
  `assembly` and whose truth is no error of that call is asked through `date_list`), and is not asked on it otherwise.
  A line not asked is left out by `run_e.py` and counted in its log.

An *encoded value* is a JSON value (a string, number, boolean, null, list) or `{"$": codec, "v": value}` with codec
`float` (`"nan"`, `"inf"`, `"-inf"` or a number), `np` (`[dtype, value]`: `np.int64(115)`, `np.float64(nan)`,
`np.str_("TP53")`), `bytes_hex`, `pd_na`, `pd_nat`, `decimal`, `tuple`, `object` (a plain `object()`).

The answer row is F0's (`../adapter.py`). Added: `flags` (JSON) carries `digest` (sha256 of the canonical whole
result: `to_dict()` from 71690ab on, the result dict on d4c2dda, both as `json.dumps(sort_keys=True)`; for a
batch, of item `pos`; for `infer_source`, of the returned list), `notes` (the codes of the result's notes; a stored
answer of a tree before 0.2.0 holds its first reason as `reason`, read through `words.notes_of`), `status` of the
item, `n_items`; the error classes
of a d4c2dda error are tagged `d4c2dda:<class>` in `error_mro` beside the plain names (d4c2dda raises the built-in
`TypeError` and `ValueError` where 71690ab raises its own classes that derive from them; an `expect_error` of
`MissingValueError|d4c2dda:ValueError` is then strict on both trees); an item of a batch whose conversion raised
(status `error`) is the outcome `error` with the item's error class and its classes (looked up in `idtrack.errors`).
"""
import collections
import decimal
import hashlib
import json
import math
import os
import sys
import time

from idtrack_reproducibility import words as W
from idtrack_reproducibility.families import adapter as F0
from idtrack_reproducibility.families import asked as ASK
from idtrack_reproducibility.families import common as C

GENERATIONS = ("d4c2dda", "convert")
# d4c2dda's whole-call alarm of a batch: its per-call alarm and half a minute, and this much per item (a list of a
# release's display names holds up to tens of thousands; the measured cost is under a millisecond per item); the
# convert generation's batch has the guard (`_batch_limit`)
BATCH_ITEM_SECONDS = 0.05
# d4c2dda's names of the infer_source modes (71690ab renamed two)
MODE_D4C2DDA = {"release": "ensembl_release", "assembly_release": "assembly_ensembl_release"}


def decode(v):
    """An encoded value (module docstring) as the Python value passed to IDTrack."""
    if not isinstance(v, dict) or "$" not in v:
        return v
    c, x = v["$"], v.get("v")
    if c == "float":
        return float(x)
    if c == "np":
        import numpy as np
        dtype, val = x
        if dtype == "str_":
            return np.str_(val)
        if dtype == "bool_":
            return np.bool_(val)
        return getattr(np, dtype)(float(val) if isinstance(val, str) else val)
    if c == "bytes_hex":
        return bytes.fromhex(x)
    if c == "pd_na":
        import pandas as pd
        return pd.NA
    if c == "pd_nat":
        import pandas as pd
        return pd.NaT
    if c == "decimal":
        return decimal.Decimal(x)
    if c == "tuple":
        return tuple(decode(y) for y in x)
    if c == "object":
        return object()
    if c == "list":
        return [decode(y) for y in x]
    if c == "dict":
        return {k: decode(y) for k, y in x.items()}
    raise ValueError(f"unknown codec {c}")


def decode_id(line):
    if (line.get("id_codec") or "str") == "enc":
        return decode(json.loads(line["id"]))
    return F0.decode_id(line)


def container(items, kind):
    kind = kind or "list"
    if kind == "list":
        return list(items)
    if kind == "tuple":
        return tuple(items)
    if kind == "set":
        return set(items)
    if kind == "generator":
        return (x for x in items)
    if kind == "str":
        return items[0]
    import numpy as np
    if kind == "np_object":
        return np.array(items, dtype=object)
    if kind == "np_str":
        return np.array(items, dtype=str)
    import pandas as pd
    if kind == "pd_series":
        return pd.Series(items, dtype=object)
    if kind == "pd_series_string":
        return pd.Series(items, dtype="string")
    if kind == "pd_index":
        return pd.Index(items)
    if kind == "pd_categorical":
        return pd.Series(pd.Categorical(items))
    raise ValueError(f"unknown batch_container {kind}")


def canonical(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), default=str, allow_nan=True)


def digest(obj):
    return hashlib.sha256(canonical(obj).encode()).hexdigest()[:32]


class AdapterE(F0.Adapter):
    """F0's adapter with every call of family E (module docstring)."""

    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        if self.gen == "convert":
            import idtrack.errors as errors
            self.errors = errors
        else:
            self.errors = None

    # ---------------- helpers ----------------

    def _fail_tag(self, fail):
        """Tag d4c2dda's error classes (`d4c2dda:<class>`) beside the plain names."""
        if fail and fail.get("outcome") == "error" and self.gen == "d4c2dda" and fail.get("error_mro"):
            fail["error_mro"] = list(fail["error_mro"]) + [f"d4c2dda:{x}" for x in fail["error_mro"]]
        return fail

    def _mro_of(self, name):
        """The classes of an error named by a batch item (idtrack.errors, else a built-in)."""
        import builtins
        cls = getattr(self.errors, name, None) if self.errors is not None else None
        cls = cls or getattr(builtins, name, None)
        if isinstance(cls, type):
            mro = [k.__name__ for k in cls.__mro__]
        else:
            mro = [name]
        if self.gen == "d4c2dda":
            mro += [f"d4c2dda:{x}" for x in mro]
        return mro

    def _kwargs(self, line, keys=("from_release", "to_release", "final_database", "from_database")):
        """The call's arguments: the line's typed fields, then its `kwargs` decoded, in the names of the tree's
        interface (d4c2dda's and 0.1's names are the line's)."""
        kw = {k: line.get(k) for k in keys if line.get(k) is not None}
        for k, v in (line.get("kwargs") or {}).items():
            kw[k] = decode(v)
        if not self.interface:
            return kw
        kw = W.arguments(kw, self.interface)
        if self.written_by and line.get("call") in (None, "convert", "convert_many"):
            kw.setdefault("written_by", self.written_by)
        return kw

    @staticmethod
    def database_asked(line):
        """The database the line asks into (its field, or its `kwargs` in either interface's name), encoded."""
        kw = line.get("kwargs") or {}
        return line.get("final_database") or kw.get("final_database") or kw.get("to_database")

    # ---------------- one line ----------------

    def ask(self, line, explain=False):
        call = line.get("call") or "convert"
        if call == "convert" and not line.get("kwargs") and (line.get("id_codec") or "str") != "enc":
            out = super().ask(line, explain)
            for a in out:
                self._fail_tag(a)
            return out
        if call in W.REMOVED_CALLS:  # asked through the call of the tree that answers it, where the tree removed it
            call = ASK.asked_call(line, self.clone) or call
        vs = ["best", "all"] if (line.get("strategy") or "best") == "both" else [line.get("strategy") or "best"]
        fn = getattr(self, f"_ask_{call}")
        out = fn(line, vs, explain)
        for a in out:
            a["calls"] = a.get("calls") or 1
        return out

    def _fill_convert(self, a, res, line, view):
        """Fill an answer row from one ConversionResult (71690ab on) for one view (F0's reading)."""
        db = self.database_asked(line)
        got = list(res.targets(view))
        if W.status(res.status) in ("not_found", "unknown_version", "unresolved", "error"):
            got = []
        # F0's reading (nothing for no_target or another database); a spelling of the database (E5) is the database
        if isinstance(db, str) and (res.no_target or (res.final_database is not None
                                                      and res.final_database.casefold() != db.strip().casefold())):
            got = []
        a["got"] = sorted(set(str(x) for x in got))
        a["apart"] = sorted(str(x) for x in res.alternative_locus_genes)
        self.fill(a, res, view)
        a["flags"].update(digest=digest(res.to_dict()), notes=list(W.notes(res, self.interface)))
        if res.status == "error" and res.error is not None:
            a.update(outcome="error", error_type=res.error.type, error_mro=self._mro_of(res.error.type),
                     error=f"{res.error.type}: {res.error.message}"[:500])

    def _fill_d4c2dda(self, a, res, line, view):
        from idtrack_reproducibility.harness import score
        rec = dict(line)
        if line.get("kwargs") and "final_database" in line["kwargs"]:
            db = decode(line["kwargs"]["final_database"])
            # a spelling of the database (E5) is the database the result names
            if isinstance(db, str) and isinstance(res.get("final_database"), str) and \
                    res["final_database"].casefold() == db.strip().casefold():
                db = res["final_database"]
            rec["final_database"] = db
        a["got"] = sorted(set(score.targets_of(res, rec)))
        if "alternative_locus_genes" in res:
            a["apart"] = sorted(str(x) for x in res["alternative_locus_genes"])
        if res.get("no_corresponding"):
            st = "unknown_version" if res.get("known_versions") else "not_found"
        elif res.get("no_conversion"):
            st = "no_conversion"
        elif res.get("no_target"):
            st = "no_target"
        elif res.get("error"):
            st = "error"
        elif res.get("tie"):
            st = "tie"
        else:
            st = "converted"
        a.update(status=st, match=res.get("match"), graph_id=res.get("graph_id"), tie=bool(res.get("tie")),
                 from_release=res.get("from_release"), fallback=res.get("from_release_fallback"),
                 final_database=res.get("final_database"))
        a["flags"] = {f: bool(res.get(f)) for f in ("no_corresponding", "no_conversion", "no_target")}
        a["flags"]["digest"] = digest(res)
        if res.get("error"):
            e = res["error"]
            a["got"] = []
            a.update(outcome="error", error_type=e.get("type"), error_mro=self._mro_of(e.get("type")),
                     error=f"{e.get('type')}: {e.get('message')}"[:500])

    def _ask_convert(self, line, views, explain):  # noqa: D401 - overrides F0's (lines with kwargs or encoded ids)
        if line.get("call") in (None, "convert") and not line.get("kwargs") and (line.get("id_codec") or "str") != "enc":
            return super()._ask_convert(line, views, explain)
        kw = self._kwargs(line)
        ident = decode_id(line)
        out = []
        if self.gen == "d4c2dda":
            for v in views:
                k2 = dict(kw)
                k2.setdefault("strategy", v)
                for x in ("budget_states", "budget_seconds", "allow_bridges"):
                    k2.pop(x, None)
                res, fail, sec = self._call(lambda: self.api.convert_identifier(ident, **k2))
                a = self._blank(line, v)
                a["seconds"] = round(sec, 6)
                if fail:
                    a.update(self._fail_tag(fail))
                else:
                    self._fill_d4c2dda(a, res, line, v)
                a["calls"] = len(views)
                out.append(a)
            return out
        for k, v in self.no_clock.items():  # off the clock, unless the line asks a budget of seconds
            kw.setdefault(k, v)
        kw.pop("strategy", None)
        res, fail, sec = self._call(lambda: self.api.convert(ident, **kw))
        for v in views:
            a = self._blank(line, v)
            a["seconds"] = round(sec, 6)
            if fail:
                a.update(fail)
            else:
                self._fill_convert(a, res, line, v)
            out.append(a)
        return out

    def _lists(self, name):
        """{key: [items]} of a set's published lists (`batch_ref`)."""
        cache = self.__dict__.setdefault("_lists_cache", {})
        if name not in cache:
            import gzip
            from idtrack_reproducibility.families import lines as L
            with gzip.open(os.path.join(L.query_dir("e", self.organism), f"{name}.lists.json.gz"), "rt") as fh:
                cache[name] = json.load(fh)
        return cache[name]

    def _batch(self, line):
        if line.get("batch_ref"):
            ref = line["batch_ref"]
            return container(list(self._lists(ref["set"])[ref["key"]]), line.get("batch_container"))
        return container([decode(x) for x in line["batch"]], line.get("batch_container"))

    def _n_items(self, line):
        if line.get("batch_ref"):
            ref = line["batch_ref"]
            return len(self._lists(ref["set"])[ref["key"]])
        return len(line["batch"])

    def _batch_limit(self, line):
        """The seconds a batch call may take before the guard stops it: `GUARD_SECONDS` and `GUARD_ITEM_SECONDS` per
        item; on d4c2dda the alarm of its runs, `timeout` + 30 s and `BATCH_ITEM_SECONDS` per item."""
        n = self._n_items(line)
        if self.gen == "d4c2dda":
            return self.timeout + 30 + BATCH_ITEM_SECONDS * n
        return self.guard + F0.GUARD_ITEM_SECONDS * n

    def _kept_batch(self, line, kw, fn):
        """(result, failure, seconds, cached) of a batch call; a `batch_ref` batch is called once per arguments (the two
        latest kept)."""
        if not line.get("batch_ref"):
            return fn(None) + (False,)
        key = canonical([line["batch_ref"], line.get("batch_container"), {k: repr(v) for k, v in sorted(kw.items())}])
        kept = self.__dict__.setdefault("_batch_kept", collections.OrderedDict())
        if key in kept:
            kept.move_to_end(key)
            return kept[key] + (True,)
        out = fn(self._batch_limit(line))
        kept[key] = out
        while len(kept) > 2:
            kept.popitem(last=False)
        return out + (False,)

    def _ask_convert_many(self, line, views, explain):
        kw = self._kwargs(line)
        pos = line.get("pos")
        n_items = self._n_items(line)
        out = []
        if self.gen == "d4c2dda":
            for x in ("budget_states", "budget_seconds", "allow_bridges", "progress"):
                kw.pop(x, None)
            kw.setdefault("verbose", False)
            for v in views:
                k2 = dict(kw)
                k2.setdefault("strategy", v)
                res, fail, sec, cached = self._kept_batch(line, k2, lambda lim: self._call(
                    lambda: self.api.convert_identifier_multiple(self._batch(line), **k2), lim))
                a = self._blank(line, v)
                a["seconds"] = round(sec, 6)
                if fail:
                    a.update(self._fail_tag(fail))
                elif pos is None:
                    a["got"] = []
                    a["flags"] = dict(digest=digest(res), n_items=len(res))
                else:
                    self._fill_d4c2dda(a, res[pos], line, v)
                    a["flags"]["n_items"] = len(res)
                    if cached:
                        a["flags"]["batch_cached"] = True
                a["calls"] = len(views)
                out.append(a)
            return out
        for k, v in self.no_clock.items():  # off the clock, unless the line asks a budget of seconds
            kw.setdefault(k, v)
        res, fail, sec, cached = self._kept_batch(line, kw, lambda lim: self._call(
            lambda: self.api.convert_many(self._batch(line), **kw), lim))
        for v in views:
            a = self._blank(line, v)
            a["seconds"] = round(sec, 6)
            if fail:
                a.update(fail)
            elif pos is None:
                a["got"] = []
                a["status"] = ",".join(sorted({r.status for r in res}))
                a["flags"] = dict(digest=digest([r.to_dict() for r in res]), n_items=len(res))
            else:
                self._fill_convert(a, res[pos], line, v)
                a["flags"]["n_items"] = len(res)
                if cached:
                    a["flags"]["batch_cached"] = True
            out.append(a)
        _ = n_items
        return out

    def _ask_infer_source(self, line, views, explain):
        kw = {k: decode(v) for k, v in (line.get("kwargs") or {}).items()}
        batch = self._batch(line)
        if self.gen == "d4c2dda":
            if "mode" in kw and isinstance(kw["mode"], str):
                kw["mode"] = MODE_D4C2DDA.get(kw["mode"], kw["mode"])
            fn = lambda: self.api.infer_identifier_source(batch, **kw)  # noqa: E731
        else:
            fn = lambda: self.api.infer_source(batch, **kw)  # noqa: E731
        res, fail, sec = self._call(fn)
        out = []
        for v in views:
            a = self._blank(line, v)
            a["seconds"] = round(sec, 6)
            if fail:
                a.update(self._fail_tag(fail))
            else:
                a["got"] = sorted(canonical(x) for x in res)
                a["status"] = "inferred"
                # `order`: the origins as the call returned them (the first is the best origin, every tree's docs)
                a["flags"] = dict(digest=digest(res), n=len(res), order=[canonical(x) for x in res])
            out.append(a)
        return out

    def _ask_date_list(self, line, views, explain):
        """A list dated by `date_list` (a tree without source inference), read as source inference is: mode `release`
        (the default) the releases of the range, mode `assembly` the range's assembly; nothing where it has none."""
        mode = (line.get("kwargs") or {}).get("mode", "release")
        batch = self._batch(line)
        res, fail, sec = self._call(lambda: self.api.date_list(batch))
        out = []
        for v in views:
            a = self._blank(line, v)
            a["seconds"] = round(sec, 6)
            if fail:
                a.update(self._fail_tag(fail))
            else:
                if mode == "assembly":
                    a["got"] = [str(res.assembly)] if res.assembly is not None else []
                else:
                    a["got"] = [str(r) for r in res.range] if res.range is not None else []
                a["status"] = "dated"
                a["flags"] = dict(digest=digest(res.to_dict()), range=None if res.range is None else str(res.range),
                                  assembly=res.assembly, margin=res.margin, datable=res.datable)
            out.append(a)
        return out

    def _ask_classify(self, line, views, explain):
        kw = {k: decode(v) for k, v in (line.get("kwargs") or {}).items()}
        batch = self._batch(line)
        strategy = kw.pop("strategy", "best")
        out = []

        def fn():
            if self.gen == "d4c2dda":
                return self.api.classify_multiple_conversion(self.api.convert_identifier_multiple(batch, verbose=False,
                                                                                                  strategy="best"))
            return self.api.classify(self.api.convert_many(batch), strategy=strategy)

        res, fail, sec = self._call(fn)
        for v in views:
            a = self._blank(line, v)
            a["seconds"] = round(sec, 6)
            if fail:
                a.update(self._fail_tag(fail))
            else:
                a["got"] = sorted(f"{k}:{len(x)}" for k, x in res.items())
                a["status"] = "classified"
                a["flags"] = dict(digest=digest({k: len(x) for k, x in res.items()}))
            out.append(a)
        return out

    def _ask_api(self, line, views, explain):
        method = line["method"] if self.gen == "convert" else (line.get("method_d4c2dda") or line["method"])
        args = [decode(x) for x in (line.get("args") or [])]
        kw = {k: decode(v) for k, v in (line.get("kwargs") or {}).items()}
        if self.interface:
            kw = W.arguments(kw, self.interface)
        fn = getattr(self.api, method)
        res, fail, sec = self._call(lambda: fn(*args, **kw))
        out = []
        for v in views:
            a = self._blank(line, v)
            a["seconds"] = round(sec, 6)
            if fail:
                a.update(self._fail_tag(fail))
            else:
                plain = res.to_dict() if hasattr(res, "to_dict") else (
                    [x.to_dict() if hasattr(x, "to_dict") else x for x in res] if isinstance(res, (list, tuple)) else res)
                a["got"] = [] if res is None else sorted({canonical(x) for x in (plain if isinstance(plain, list) else [plain])})[:50]
                a["status"] = "answered"
                a["flags"] = dict(digest=digest(plain))
            out.append(a)
        return out


def asked_on(line, gen, clone=None):
    """Whether a line is asked on the checkout `clone` of api generation `gen`: its `generations` hold the generation,
    and the checkout's API has a call that answers it (`asked.asked_call`: its own, or `date_list` for a line of the
    removed `infer_source` that a dating answers). Without `clone` only the generation is read."""
    if clone is not None and ASK.asked_call(line, clone) is None:
        return False
    g = line.get("generations")
    return not g or gen in g


def now():
    return time.strftime("%Y-%m-%d %H:%M:%S")


_ = math
