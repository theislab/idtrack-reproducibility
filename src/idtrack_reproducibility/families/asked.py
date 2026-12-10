"""The call through which a line of a family is asked on a checkout of IDTrack.

A published line keeps the call it was written for (its `call`). A checkout whose API no longer has that call
(`words.removed_calls`) is asked through another of its calls where that call answers what the line asks
(`asked_call`), and is not asked the line otherwise. Used by family E's adapter (`families/e/adapter_e.py`, which
family D's runner asks through as well) and by the hunts' reproducers. Reads the checkout's source; imports nothing
of it.
"""
import os

from idtrack_reproducibility import words as W

# The modes of source inference that the dating of a list answers: the releases the list fits (its range), and the
# assembly of that range.
DATED_MODES = ("release", "assembly")

_API = {}  # the path of a checkout's `idtrack/api.py` -> (its size and time of change, its text, the calls it removed)


def _api(clone):
    """(the text of the checkout's `idtrack/api.py`, None where it has none; the calls of `words.REMOVED_CALLS` it
    removed), read once per state of the file."""
    path = os.path.join(clone, "idtrack", "api.py")
    try:
        st = os.stat(path)
    except OSError:
        return None, frozenset()
    state = (st.st_size, st.st_mtime_ns)
    if _API.get(path, (None,))[0] != state:
        with open(path, encoding="utf-8") as fh:
            text = fh.read()
        _API[path] = (state, text, W.removed_calls(clone))
    return _API[path][1:]


def asked_call(line, clone):
    """The call through which a line is asked on the checkout, or None where the line is not asked on it.

    A line is asked through its own `call` wherever the checkout's API has it. A line of `infer_source` is asked
    through `date_list` on a checkout that has no source inference and dates lists (`def date_list(` in
    `idtrack/api.py`), where the dating answers what the line asks: its only argument is the mode, `release` or
    `assembly` (`DATED_MODES`: the releases of the list's range, or the range's assembly), and its truth is not an
    error of the removed call (no `expect_error`). Every other line of a call the checkout removed
    (`words.removed_calls`) is not asked."""
    call = line.get("call") or "convert"
    text, removed = _api(clone)
    if call not in removed:
        return call
    kwargs = line.get("kwargs") or {}
    if call == "infer_source" and "def date_list(" in (text or "") and not line.get("expect_error") \
            and set(kwargs) == {"mode"} and isinstance(kwargs["mode"], str) and kwargs["mode"] in DATED_MODES:
        return "date_list"
    return None
