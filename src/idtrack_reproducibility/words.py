"""IDTrack's words as the benchmarks use them, and the one place where the words of earlier versions are read.

IDTrack 0.2.0 renamed words of its interface (its documentation's changes page lists them). The benchmarks' code speaks
0.2.0's words. Two things keep the words they were made in, and are read here and nowhere else:

- **a stored file** keeps the words it was written in: the answers of every tree up to the release 0.1.3 (status
  `no_conversion`), the hunts' runs, the regression corpus's runs, the experiments' answer tables, and the published
  query lines (family E's `kwargs` name the arguments `final_database` and `allow_bridges`). A reader maps such a word
  at the boundary: `status` for a status, `arguments` for the arguments a stored line names, `notes_of` for the codes a
  stored answer kept as reasons;
- **a tree of an earlier interface** is asked in its own words: `interface` says which a checkout has, `arguments`
  turns the arguments of a call into that interface's names, and `read_at`, `fallback`, `notes` read its result.

The tables below are 0.1's word -> 0.2's word. The record's columns (docs/records.md) are not renamed: they are record
version 1, which every stored scoring and the judge's code share; an answer's `status` holds the subject's own word,
read as today's through `status`.
"""
import os

# A result's status, and the harmonizer's status of a feature: 0.1's word -> 0.2's.
STATUS = {"no_conversion": "unresolved", "unconverted_no_conversion": "unconverted_unresolved",
          # the harmonizer's words for a feature whose conversion is a tie, up to its rename: the conversion's status
          # `unconverted_ambiguous`, the feature table's `ambiguous`
          "unconverted_ambiguous": "unconverted_tie", "ambiguous": "tie"}

# The arguments of `convert`, `convert_many` and the harmonizer: 0.1's name -> 0.2's.
ARGUMENTS = {"final_database": "to_database", "allow_bridges": "inference"}

# The calls of the 0.1 interface that 0.2.0 removes, by a line's `call`: the API's method, and what replaces it. A line
# that asks one is asked on a tree whose API no longer has the method only where another call of that tree answers
# what the line asks (`asked_call`), and is not asked otherwise (`removed_calls`).
REMOVED_CALLS = {"classify": ("classify", "ConversionTable.summary()"),
                 "infer_source": ("infer_source", "API.date_list(): a list dated from its identifiers")}

# The modes of source inference that the dating of a list answers: the releases the list fits (its range), and the
# assembly of that range.
DATED_MODES = ("release", "assembly")

INTERFACES = ("0.1", "0.2")

# The kinds of the steps of a link through an identifier two genes carried: 0.1's and 8413d5a's `bridge_near` and
# `bridge_far`; from 4ed8ba9 on both sides are `shared_identifier`, told apart by their reason (`SHARED_OUT` leaves a
# gene).
SHARED_IDENTIFIER_STEPS = ("bridge_near", "bridge_far", "shared_identifier")
SHARED_OUT = "shared_identifier_out"

# The route of a candidate (IDTrack 0.2.0's `Candidate.route`, a key of `idtrack.results.ROUTES`) that rests on
# IDTrack's inference where Ensembl's record ends; the other routes rest on Ensembl's record.
INFERRED_ROUTE = "inferred"

# The kinds of the steps of an explained path that are events of Ensembl's gene id history (an event, a scored
# re-mapping of a gene to itself): what 0.1's `Candidate.history_steps` counted.
HISTORY_STEPS = ("history", "self_loop")

# A step's reason: 0.1's and 8413d5a's word -> 4ed8ba9's (the side that leaves a gene, the side that enters another).
STEP_REASONS = {"bridge_near": "shared_identifier_out", "bridge_far": "shared_identifier_in"}

# What a comparison of a tree from 4ed8ba9 on with stored answers never compares, and why: the result no longer has
# the field, or its word means another thing there (`decided_by` was a ranking criterion; from 4ed8ba9 on it is the
# kind of statement that decided, `None` until the engine states it).
NOT_COMPARED = {
    "bridges": "the result of IDTrack 0.2.0 (4ed8ba9 on) has no count of links through a shared identifier",
    "bridge_gap": "IDTrack 0.2.0 states no release distance between two carriers of an identifier",
    "decided_by": "0.1's ranking criterion; from 4ed8ba9 on the kind of statement that decided, None until the engine "
                  "states it",
    "ranking": "0.1's ranking record of a candidate (`RANKING`: its score, entry support, steps outside Ensembl, "
               "sameness to the query, annotation), which IDTrack's engine from 944c052 on replaces by the kinds of "
               "statement read at the target release and does not state",
}

# The ranking record of 0.1's `Candidate`, what its engine compared (the release 0.1.3 and the trees up to IDTrack's
# commit 944c052, which decides an answer by the kinds of statement read at the target release and removes these
# fields): `score` is the product of Ensembl's mapping scores along the history of the path (1.0 without a scored
# event). Read through `ranking`: the value where a tree's candidate has the field, None where the tree states none.
# (`history_steps`, of the same record, is counted from an explained path on such a tree: `history_steps`.)
RANKING = ("score", "entry_support", "own_version", "unscored_steps", "same_as_query", "external_steps", "annotation")

# The writer of every identifier the benchmark families ask: their truth is Ensembl's tables, the annotation's reading,
# so a tree whose `convert` takes `written_by` (IDTrack 0.2.0's engine) is asked under it.
FAMILIES_WRITTEN_BY = "annotation"

# `idtrack verify`'s option naming the tables a graph was built from, per interface.
VERIFY_TABLES = {"0.1": "--repository", "0.2": "--tables"}


def status(word):
    """A status in today's word (a stored status of 0.1 mapped; any other word, None included, as it is)."""
    return STATUS.get(word, word)


def step_reason(word):
    """A step's reason in today's word (a stored `bridge_near` or `bridge_far` mapped; any other as it is)."""
    return STEP_REASONS.get(word, word)


def in_0_1_words(x):
    """A canonical answer (dicts, lists, strings) with 0.2's renamed words written as 0.1 wrote them: a key that names a
    renamed argument (`to_database` -> `final_database`), a string that is a renamed status (`unresolved` ->
    `no_conversion`). The regression corpus writes every tree's answers in the reference's form, so that its comparator
    compares answers, not words."""
    keys = {new: old for old, new in ARGUMENTS.items()}
    words = {new: old for old, new in STATUS.items()}
    if isinstance(x, dict):
        return {keys.get(k, k): in_0_1_words(v) for k, v in x.items()}
    if isinstance(x, list):
        return [in_0_1_words(v) for v in x]
    if isinstance(x, str):
        return words.get(x, x)
    return x


def removed_calls(clone):
    """The calls of `REMOVED_CALLS` whose method the checkout's API no longer defines (`def <method>(` in
    `idtrack/api.py`); a checkout without `idtrack/api.py` (d4c2dda) removes none of them. Reads the source; imports
    nothing."""
    text = _api_source(clone)
    if text is None:
        return frozenset()
    return frozenset(call for call, (method, _) in REMOVED_CALLS.items() if f"def {method}(" not in text)


_API_SOURCE = {}  # the path of a checkout's `idtrack/api.py` -> (its size and time of change, its text)


def _api_source(clone):
    """The text of the checkout's `idtrack/api.py` (None where it has none), read once per state of the file."""
    path = os.path.join(clone, "idtrack", "api.py")
    try:
        st = os.stat(path)
    except OSError:
        return None
    state = (st.st_size, st.st_mtime_ns)
    if _API_SOURCE.get(path, (None, None))[0] != state:
        with open(path, encoding="utf-8") as fh:
            _API_SOURCE[path] = (state, fh.read())
    return _API_SOURCE[path][1]


def asked_call(line, clone):
    """The call through which a line is asked on the checkout, or None where the line is not asked on it.

    A line is asked through its own `call` wherever the checkout's API has it. A line of `infer_source` is asked
    through `date_list` on a checkout that has no source inference and dates lists (`def date_list(` in
    `idtrack/api.py`), where the dating answers what the line asks: its only argument is the mode, `release` or
    `assembly` (`DATED_MODES`: the releases of the list's range, or the range's assembly), and its truth is not an
    error of the removed call (no `expect_error`). Every other line of a call the checkout removed
    (`removed_calls`) is not asked. Reads the source; imports nothing."""
    call = line.get("call") or "convert"
    if call not in removed_calls(clone):
        return call
    kwargs = line.get("kwargs") or {}
    if call == "infer_source" and "def date_list(" in (_api_source(clone) or "") and not line.get("expect_error") \
            and set(kwargs) == {"mode"} and isinstance(kwargs["mode"], str) and kwargs["mode"] in DATED_MODES:
        return "date_list"
    return None


def interface(clone):
    """`0.2` for a checkout of IDTrack with 0.2.0's interface (its result table, `ConversionTable` in
    `idtrack/results.py`), else `0.1` (71690ab to the release 0.1.3; d4c2dda's own api is the adapter's generation
    `d4c2dda`). Reads the checkout's source; imports nothing."""
    path = os.path.join(clone, "idtrack", "results.py")
    if os.path.exists(path):
        with open(path, encoding="utf-8") as fh:
            if "class ConversionTable" in fh.read():
                return "0.2"
    return "0.1"


def interface_of(api):
    """`0.2` or `0.1`: the interface of a loaded IDTrack API (0.2.0's `convert` takes `inference`, 0.1's
    `allow_bridges`), for code that imports the installed package rather than a checkout."""
    import inspect
    return "0.2" if "inference" in inspect.signature(type(api).convert).parameters else "0.1"


def arguments(kwargs, to):
    """The arguments `kwargs` (in either interface's names) in the names of interface `to` (`0.1` or `0.2`)."""
    if to not in INTERFACES:
        raise ValueError(f"unknown interface {to!r}")
    names = ARGUMENTS if to == "0.2" else {new: old for old, new in ARGUMENTS.items()}
    return {names.get(k, k): v for k, v in kwargs.items()}


def read_at(result, of):
    """The release a result read the identifier at (an int), or None: 0.2's `read_at` when it is one release
    (`read_at_range` gives a range of several), 0.1's `from_release`."""
    if of == "0.2":
        r = result.read_at
        return None if r is None else r.release
    return result.from_release


def read_at_range(result, of):
    """The text of a range of several releases a 0.2 result read the identifier at (`74-75`), else None."""
    if of == "0.2" and result.read_at is not None and result.read_at.release is None:
        return str(result.read_at)
    return None


def fallback(result, of):
    """Whether the result read the identifier at another release than the one given (0.2's `read_at_fallback`, 0.1's
    `from_release_fallback`)."""
    return result.read_at_fallback if of == "0.2" else result.from_release_fallback


def notes(result, of):
    """The codes of a result's notes, in order (0.2's `note_codes()`; 0.1's reasons, which carry the same codes)."""
    return tuple(result.note_codes()) if of == "0.2" else tuple(result.reasons or ())


def notes_of(stored):
    """The note codes a stored answer's flags hold (0.2: `notes`; 0.1: its first reason, `reason`), as a list."""
    stored = stored or {}
    if "notes" in stored:
        return list(stored["notes"] or [])
    return [stored["reason"]] if stored.get("reason") else []


def takes(api, argument):
    """Whether a loaded API's `convert` takes `argument` (a field a later engine adds: `written_by`)."""
    import inspect
    return argument in inspect.signature(type(api).convert).parameters


def record_answer(result, view="best"):
    """The ids that Ensembl's gene record alone gives a result (its `record_answer`, beside the answer itself), sorted,
    or None for a result without the field. The field is a result of its own (its targets in the view), a sequence of
    candidates (their targets, else their genes) or a sequence of ids."""
    rec = getattr(result, "record_answer", None)
    if rec is None:
        return None
    if hasattr(rec, "targets"):
        ids = rec.targets(view)
    else:
        ids = [x if isinstance(x, str) else (getattr(x, "target", None) or getattr(x, "gene", None)) for x in rec]
    return sorted({str(x) for x in ids if x is not None})


def bridges_of(candidate, steps=None):
    """The links through a shared identifier on a candidate's path: its `bridges` (0.1, 8413d5a); from 4ed8ba9 on,
    where the result has no such field, the steps of the candidate's explained path (`steps`, the result's
    `path.steps`) that leave a gene through a shared identifier (kind `shared_identifier`, reason `SHARED_OUT`).
    Without an explained path, the candidate's `route` (IDTrack 0.2.0: what it rests on, a key of
    `idtrack.results.ROUTES`) says whether an inferred link is on the way: 1 for `inferred` (at least one: the gene
    at the identical place, or a gene that carried the same identifier, where Ensembl's record ends), 0 for a route
    of Ensembl's record (`same_id`, `gene_record`, `transcript_record`); None where the result states neither."""
    n = getattr(candidate, "bridges", None)
    if n is not None:
        return n
    if steps is None:
        route = getattr(candidate, "route", None)
        return None if route is None else int(route == INFERRED_ROUTE)
    idx = list(getattr(candidate, "path", ()) or ()) + list(getattr(candidate, "final_path", ()) or ())
    return sum(1 for i in idx if steps[i].kind == "shared_identifier" and getattr(steps[i], "reason", "") == SHARED_OUT)


def history_steps(candidate, steps=None):
    """The events of Ensembl's gene id history on a candidate's path: 0.1's `history_steps` (history edges and
    scored re-mappings of a gene to itself); from IDTrack 0.2.0 on, which removes the field, the steps of the
    candidate's explained path (`steps`, the result's `path.steps`) of the kinds `HISTORY_STEPS`, or None without an
    explained path."""
    n = getattr(candidate, "history_steps", None)
    if n is not None:
        return n
    if steps is None:
        return None
    return sum(1 for i in getattr(candidate, "path", ()) or () if steps[i].kind in HISTORY_STEPS)


def bridge_gap_of(candidate):
    """0.1's and 8413d5a's release distance of a candidate's links through a shared identifier; None from 4ed8ba9 on,
    which states none (`NOT_COMPARED`)."""
    return getattr(candidate, "bridge_gap", None)


def ranking(candidate, field):
    """A field of 0.1's ranking record of a candidate (`RANKING`: `score`, `entry_support`, ...): its value where the
    tree's candidate has the field (0.1, up to IDTrack's commit 944c052), None from 944c052 on, which states none
    (`NOT_COMPARED`)."""
    if field not in RANKING:
        raise ValueError(f"{field!r} is not a field of 0.1's ranking record of a candidate: {RANKING}")
    return getattr(candidate, field, None)


def shared_identifier_checks(path):
    """The checks of the links through a shared identifier of an explained path (`shared_identifiers` from 4ed8ba9
    on, `bridges` before)."""
    if path is None:
        return ()
    return getattr(path, "shared_identifiers", None) or getattr(path, "bridges", None) or ()


def answer_class(result):
    """(the class label, `agreement`) of a result of 0.2.0's engine, for the tables of the class (each None where the
    result has no such field or the engine does not state it yet)."""
    return getattr(result, "answer_class", None), getattr(result, "agreement", None)


def most_bridges(candidates, steps=None):
    """The most links through a shared identifier on these candidates' paths (`bridges_of`; without an explained path
    on IDTrack 0.2.0, 1 where a candidate rests on an inferred link), or None where a result states no count (a tree
    from 4ed8ba9 on whose candidates state no route, without an explained path)."""
    counts = [bridges_of(c, steps) for c in candidates]
    if any(n is None for n in counts):
        return None
    return max(counts, default=None)


def date(api, strings, every_kind=False):
    """A list dated by its identifiers, in one form for either interface, or None where nothing of it counts:
    `{"read": the release or range the list is read at, "band": the releases (ints, ascending on 0.2, the origins'
    order on 0.1), "margin", "found", "not_found", "counts": [(release, count), ...], "assembly"}`.

    A tree with source inference (0.1 and 0.2.0 before the dating): `source_inference(strings, mode="release")`, read
    at the first origin of its band. A tree without it: `date_list(strings)`, read at its range (`from_release=<range>`:
    a tie where the answers differ within it), the band the range's releases; the counts per release are those of
    the kinds of identifier the range rests on (`by_kind_counts`), or of every kind with `every_kind`."""
    if hasattr(type(api), "source_inference"):
        try:
            inf = api.source_inference(strings, mode="release")
        except Exception as e:  # noqa: BLE001  nothing of the list counts at any origin
            if type(e).__name__ == "UnknownIdentifierError":
                return None
            raise
        band = [int(o[-1]) if isinstance(o, (list, tuple)) else int(o) for o in inf.band]
        nf = inf.not_found if isinstance(inf.not_found, int) else len(inf.not_found)
        return dict(read=band[0] if band else None, band=band, margin=inf.margin, found=inf.identifiers, not_found=nf,
                    counts=[(o, int(c)) for o, c in inf.counts], assembly=None)
    d = api.date_list(strings)
    if d.range is None:
        return None
    return dict(read=d.range, band=list(d.range), margin=d.margin, found=d.found, not_found=d.distinct - d.found,
                counts=by_kind_counts(d, every_kind), assembly=d.assembly)


def by_kind_counts(dating, every_kind=False):
    """The counts per release of a dating of IDTrack 0.2.0 (`ListDate`): each kind of identifier is counted apart
    (`by_kind[kind].counts`, the distinct identifiers of that kind found at each release); the kinds summed are those
    the dating rests on (`rests_on`: `gene ids`, `symbols`, or both), or every kind the list holds with `every_kind`.
    `[(release, count), ...]` by descending count, then release, as 0.1's source inference ordered them."""
    kinds = list(dating.by_kind) if every_kind else [k for k in dating.by_kind if k in dating.rests_on.split(" and ")]
    total = {}
    for kind in kinds:
        for release, n in dating.by_kind[kind].counts:
            total[int(release)] = total.get(int(release), 0) + int(n)
    return sorted(total.items(), key=lambda rc: (-rc[1], rc[0]))


def reading(text):
    """The release or range a stored text names, as `from_release` takes it: None for an empty text, an int for one
    release (`98`), IDTrack 0.2.0's `ReleaseRange` for a range (`74-75`, the form `str()` of a range writes)."""
    text = str(text or "").strip()
    if not text:
        return None
    if "-" not in text:
        return int(text)
    from idtrack.releases import ReleaseRange
    return ReleaseRange.parse(text)


def first_release(x):
    """A release or range (or None) as a sort key: None last, else its first release."""
    return (x is None, 0 if x is None else getattr(x, "first", x))
