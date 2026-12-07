"""One rule for a request that gave no file, read alike by every experiment's store and fetch steps.

By the last attempt's status a request that gave no file is of one of three classes (`of_status`):

- **absent**: HTTP 404 or 410, the service's answer that it holds no such record. A store may keep it as the answer
  and not ask it again; a step that can do without the record passes it over, and prints what it passed over.
- **passing**: a transport error or a time-out of any kind (no status), a 5xx, a 408 or a 429, a body cut short. No
  store keeps it as an answer: the next submission asks again. It decides nothing: the step ends non-zero.
- **refused**: any other status (another 4xx, a 416, a 3xx a client did not follow). It is no word of the service about
  the record (a block of the client, an address or a range the service will not serve): no store keeps it, and the
  step ends non-zero.

A file a step needs (a later step reads it, or it is a declared output) that cannot be had, whatever its class, ends
the step with a non-zero exit, each request named with its status; where the step goes on with its other requests
today, it asks them first (`Fetches.need`, `Fetches.end`). A record the step can do without is passed over only when
it is absent (`Fetches.candidate`, `answered`). Nothing is read as empty because a fetch failed.

`of_row` reads a row of family G's client and of the stores built on the survey's (`http_status`, `error`); a store
with an index of its own reads its status into an HTTP status (an integer, or None) and calls `of_status`.

A 416 to a range request is the service's answer, not a failure, where its `Content-Range` is `bytes */n` with n at or
below the range's first byte: the file holds n bytes, none of them in the range (an empty file asked for its first
block). The header is read from the store's `headers.jsonl` (`headers_of`). Any other 416 (no such header, a length
above the range's first byte, no range asked) is refused (`past_end`).
"""
import re

OK_STATUS = (200, 206)
ABSENT_STATUS = (404, 410)
PASSING_STATUS = (408, 429)  # with every 5xx and every failure without a status


def of_status(status):
    """The class of a request that gave no file, by its HTTP status (None for a transport error, a time-out or a body
    cut short): `absent`, `passing` or `refused` (module docstring)."""
    if status is None or status >= 500 or status in PASSING_STATUS:
        return "passing"
    return "absent" if status in ABSENT_STATUS else "refused"


UNSATISFIED = re.compile(r"bytes \*/(\d+)$")


def past_end(row, byte_range=None, headers=None):
    """The file's size n where the row is a 416 to the range `byte_range` (first, last) whose `Content-Range` is
    `bytes */n` with n at or below the range's first byte, else None (module docstring)."""
    if row.get("http_status") != 416 or not byte_range or not headers:
        return None
    m = UNSATISFIED.match((headers.get("Content-Range") or headers.get("content-range") or "").strip())
    return int(m.group(1)) if m and int(m.group(1)) <= byte_range[0] else None


def of_row(row, byte_range=None, headers=None):
    """The class of a stored row of family G's client (`http_status`, `error`), or None where it holds the answer
    (200 or 206 without an error, one with an error being a body cut short, passing; a 416 past the file's end, read
    with the range asked and the response's headers, `past_end`)."""
    st = row.get("http_status")
    if st in OK_STATUS:
        return "passing" if row.get("error") else None
    if past_end(row, byte_range, headers) is not None:
        return None
    return of_status(st)


def said(row):
    """A row's request and its last attempt's status, as a stopped step names them."""
    return f"{row.get('url')} ({row.get('endpoint')}): {row.get('error') or 'HTTP ' + str(row.get('http_status'))}"


def stop(who, rows):
    """End the step with a non-zero exit, each request named with its last attempt's status."""
    raise SystemExit(f"{who}: could not have {'; '.join(said(r) for r in rows)}; the attempts are kept in the store "
                     "under their own names: submit the step again")


def answered(who, row, byte_range=None, headers=None):
    """A record the step can do without, read now: True where the row holds it (or a 416 past the file's end), False
    where it is absent; a passing or refused failure ends the step at once."""
    kind = of_row(row, byte_range, headers)
    if kind not in (None, "absent"):
        stop(who, [row])
    return kind is None


class Fetches:
    """The step helpers of a fetcher whose requests give rows of family G's client; `who` names the experiment."""

    who = "fetch"

    @property
    def failed(self):
        return self.__dict__.setdefault("_failed", [])

    def need(self, row):
        """A file the step needs: a row that holds none, whatever its class, is remembered and the step goes on with its
        other requests; `end` stops it."""
        if of_row(row):
            self.failed.append(row)
        return row

    def candidate(self, row):
        """A record the step can do without: True where the row holds it, False where it is absent; a passing or
        refused failure is remembered, and `end` stops the step."""
        kind = of_row(row)
        if kind not in (None, "absent"):
            self.failed.append(row)
        return kind is None

    def must(self, row):
        """A file the step cannot go on without: the row, or the step ends now, naming it with the needed files that
        failed before it."""
        self.need(row)
        if of_row(row):
            self.end()
        return row

    def end(self):
        """End the step with a non-zero exit where a request was remembered as failed (`need`, `candidate`)."""
        if self.failed:
            stop(self.who, self.failed)
