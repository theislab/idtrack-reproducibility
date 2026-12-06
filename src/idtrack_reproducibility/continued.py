"""How a store continues a download from a partial file: it states which file the partial file holds a head of, and
takes the rest only of that file.

The stores that continue large downloads (recount, uc_models, the expression experiment's) follow one rule:

- **The validator of a part.** When the answer to a download's request arrives, before any byte of its body is
  written, a line is appended to `headers.jsonl` beside the store's index (`note`): the time, the address, the part
  the body goes to (its path in the store), the status, the answer's headers and the part's validator. The validator
  is the answer's entity tag (`ETag`; a weak tag, `W/...`, does not say that the bytes are the same, and is not
  one), else its `Last-Modified` (`validator`).
- **Which part is continued.** Of the partial files a download may continue from (`rawfile.partials`), only one whose
  validator is recorded, the one written last (`choose`); where the store knows the validator of the file the server
  holds now (from a HEAD), only a part of that validator. A partial file without a validator (one written before
  validators were recorded, one whose server named none, or one whose answer had not arrived when its attempt
  stopped) is never continued: it stays as it is, and the download starts afresh.
- **The request says what it continues**: `Range: bytes=<have>-` with `If-Range: <the part's validator>` (`ask`).
  The server answers 206 with the rest only where its file is still the one the part holds; a 206 that names another
  validator than the part's, or that starts elsewhere than at the part's end, is a failed attempt (`agrees`). Where
  its file changed, the server answers 200 with the whole file: that answer is written from the first byte (the bytes
  copied from the partial file leave the new part; the partial file stays as it is), and its validator is the new
  part's.
- **A 416** (the range starts at or after the end of the file) makes the part the whole file only where the size the
  answer announces (`Content-Range: bytes */<size>`) equals the part's (`whole_at_416`); otherwise the attempt has
  failed, is recorded as such, and nothing takes the file's name.
"""
import datetime
import json
import os
import re

from idtrack_reproducibility import rawfile

LOG = "headers.jsonl"


def _header(headers, name):
    for k, v in dict(headers or {}).items():
        if k.lower() == name.lower():
            return v
    return None


def validator(headers):
    """The answer's strong entity tag, else its Last-Modified, else ""."""
    etag = _header(headers, "ETag") or ""
    if etag and not etag.startswith("W/"):
        return etag
    return _header(headers, "Last-Modified") or ""


def note(root, url, part, status, headers, valid):
    """Append the line of an answer whose body goes to `part` (module docstring), before any byte of it is written."""
    path = os.path.join(root, LOG)
    line = json.dumps(dict(time=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"), url=url,
                           part=os.path.relpath(part, root), status=status, headers=dict(headers or {}),
                           validator=valid), sort_keys=True)
    with open(path, "a") as fh:
        if fh.tell() and not _ends_with_newline(path):
            fh.write("\n")  # a line cut by a stopped writer stays as it is, a line of its own
        fh.write(line + "\n")


def _ends_with_newline(path):
    with open(path, "rb") as fh:
        fh.seek(-1, os.SEEK_END)
        return fh.read(1) == b"\n"


def recorded(root):
    """{part's path in the store: its validator}, the last line of a part winning; a line that does not parse (cut by
    a stopped writer) names no part."""
    out = {}
    path = os.path.join(root, LOG)
    if not os.path.exists(path):
        return out
    with open(path) as fh:
        for raw in fh:
            try:
                r = json.loads(raw)
                out[r["part"]] = r.get("validator") or ""
            except (ValueError, KeyError, TypeError):
                continue
    return out


def choose(root, dest, want=None):
    """(path, validator) of the partial file of `dest` a download continues (module docstring), or (None, "")."""
    known = recorded(root)
    best = None
    for _, p in rawfile.partials(dest):
        v = known.get(os.path.relpath(p, root))
        if not v or (want is not None and v != want):
            continue
        t = os.lstat(p).st_mtime_ns
        if best is None or t > best[0]:
            best = (t, p, v)
    return (best[1], best[2]) if best else (None, "")


def resume(root, dest, want=None):
    """(file, bytes, validator): a new part of `dest` (`rawfile.resume`) holding the bytes of the partial file
    `choose` names, with that file's validator; no bytes and no validator where there is none."""
    chosen, v = choose(root, dest, want)
    fh, have = rawfile.resume(dest, accept=lambda p: p == chosen)
    return fh, have, (v if have else "")


def ask(have, valid):
    """The headers of a request that continues a part of `have` bytes of validator `valid`."""
    return {"Range": f"bytes={have}-", "If-Range": valid} if have else {}


def agrees(headers, have, valid):
    """Whether a 206 continues the part: it starts at the part's end, and names the part's validator or none."""
    m = re.match(r"bytes (\d+)-", (_header(headers, "Content-Range") or "").strip())
    if not m or int(m.group(1)) != have:
        return False
    named = {x for x in (_header(headers, "ETag"), _header(headers, "Last-Modified")) if x}
    return not valid or not named or valid in named


def whole_at_416(headers, have):
    """Whether a 416 announces a file of exactly the part's size (`Content-Range: bytes */<size>`)."""
    m = re.fullmatch(r"bytes \*/(\d+)", (_header(headers, "Content-Range") or "").strip())
    return bool(m) and int(m.group(1)) == have
