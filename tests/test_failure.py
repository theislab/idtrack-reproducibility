"""One rule for a request that gave no file (`experiments/failure.py`), read alike by every store's own classifier."""
import pytest

from idtrack_reproducibility.experiments import failure as FA

# (HTTP status or None, the error a store records beside it, the class): the table every store is read against
TABLE = [
    (200, None, None),
    (206, None, None),
    (206, "partial: 5 of 10 bytes", "passing"),  # a body cut short
    (404, None, "absent"),
    (410, None, "absent"),
    (400, None, "refused"),
    (401, None, "refused"),
    (403, None, "refused"),
    (416, None, "refused"),
    (408, None, "passing"),
    (429, None, "passing"),
    (500, None, "passing"),
    (502, None, "passing"),
    (503, None, "passing"),
    (None, "ReadTimeout: read timed out", "passing"),
    (None, "ConnectionError: connection reset", "passing"),
]


def _family_g(status, error):
    """A row of family G's client and of the stores built on the survey's (portal, uc_lncrna)."""
    return FA.of_row(dict(http_status=status, error=error or (f"HTTP {status}" if status and status >= 500 else None)))


def _uc_models(status, error):
    """The uc_models store: an exception's status, and a kept row's error read back into a status."""
    from idtrack_reproducibility.experiments.uc_models import store as ST
    if status in FA.OK_STATUS and not error:
        return None
    got = ST.FetchFailed("x", None if error else status).kind
    if status is not None and not error:
        assert ST.kind(ST.status_of(f"HTTP {status} ")) == got  # a stored failed row reads as the answer did
    return got


def _status_string(store):
    """The crossmodal and connected stores: `ok`, or `failed: <HTTP status | error>`, read by `absent`, `passing`."""
    def classify(status, error):
        if status in FA.OK_STATUS and not error:
            return None
        text = f"failed: {error}" if error else f"failed: HTTP {status}"
        return "absent" if store.absent(text) else "passing" if store.passing(text) else "refused"
    return classify


def _crossmodal(status, error):
    from idtrack_reproducibility.experiments.crossmodal import store as ST
    return _status_string(ST)(status, error)


def _connected(status, error):
    from idtrack_reproducibility.experiments.connected import store as ST
    return _status_string(ST)(status, error)


def _knowledge(status, error):
    """The knowledge store: an index row's status, the HTTP status or `error:<kind>` (a body cut short among them)."""
    from idtrack_reproducibility.experiments.knowledge import fetch as F
    return F.failure("error:" + error.split(":")[0] if error else str(status))


STORES = [_family_g, _uc_models, _crossmodal, _connected, _knowledge]


@pytest.mark.parametrize("store", STORES, ids=[s.__name__.strip("_") for s in STORES])
def test_every_store_reads_a_failed_request_in_the_same_three_classes(store):
    """The day one store's classifier drifts from the rule, this fails: each row of the table gives the same class
    in every store."""
    assert [(s, e, store(s, e)) for s, e, _ in TABLE] == TABLE


def test_a_step_passes_over_only_an_absent_record_and_a_needed_file_stops_it_on_any_failure():
    """`answered` stops at once on a passing or refused row; `Fetches` remembers a failed needed file or candidate,
    asks the rest, and `end` names every one."""
    rows = {k: dict(url=f"https://example.org/{k}", endpoint=k, http_status=s, error=e)
            for k, (s, e) in dict(ok=(200, None), gone=(404, None), busy=(503, "HTTP 503"), no=(403, None)).items()}
    assert FA.answered("t", rows["ok"]) is True and FA.answered("t", rows["gone"]) is False
    for k in ("busy", "no"):
        with pytest.raises(SystemExit, match=f"t: could not have https://example.org/{k}"):
            FA.answered("t", rows[k])
    f = FA.Fetches()
    f.who = "t"
    assert f.candidate(rows["gone"]) is False and f.candidate(rows["ok"]) is True
    f.end()  # an absent candidate decides nothing against the step
    f.need(rows["gone"])
    f.candidate(rows["busy"])
    with pytest.raises(SystemExit, match="gone\\): HTTP 404; .*busy\\): HTTP 503"):
        f.must(rows["no"])
