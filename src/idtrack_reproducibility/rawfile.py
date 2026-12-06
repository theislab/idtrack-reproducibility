"""How a store writes a file under its `raw/`: never into a name that is there.

The stores of the experiments and of family G write the files they fetch, import or keep through this module, by one
rule:

- **A new file** is written under a temporary name of its writer's own, `<name>.<12 hex digits>.part` (or `.tmp`),
  created exclusively in the destination's folder (`create`): a name that exists, as a file or as a symbolic link, is
  never opened for writing or appending. The file then takes its final name (`publish`) by a hard link that fails
  where the name exists: **a stored file is never replaced**, and a writer that finds its name taken stops with an
  error that names the file (steps skip what they hold, so reaching the writer with a taken name is a fault of the
  caller). Only a file the step derives itself (a choice table, an index) is declared so (`derived=True`) and
  replaces its older version by `os.replace`.
- **A download continued** from a partial file (`resume`) reads only a partial file of its own destination
  (`<name>.part` or `<name>.<12 hex digits>.part`) that is a regular file of this user with no other name: not a
  symbolic link, not a file another folder links. Its bytes are copied into a new temporary file, and the download
  continues there; the partial file stays as it is. Where no partial file qualifies, the download starts afresh. An
  attempt that receives no byte removes its own copy (`settle`), which holds nothing the partial file does not.
- **A failed, refused or partial response** is kept under its own name (`keep`): the name its store gives it, or, where
  that name is taken, the first free one of `<name>.2`, `<name>.3`, ...; a second response never replaces the first.
  A body read by pieces is checked against the length its answer announced before the file takes its name
  (`check_whole`): `urllib`'s `read(n)` ends a body cut short (a connection closed early) with no bytes and no error,
  so a body shorter than its Content-Length raises `http.client.IncompleteRead` inside the reading block and goes down
  the store's road of a failed attempt, kept under its own name and asked again.

**A file under its final name is whole.** It takes that name only by `publish`, after the length check and the store's
other checks, and its index row is written after `publish`. A run stopped between the two leaves a file under its name
without its row: a store that finds one records it from its bytes (`found`: the size, the sha256 and the file's
modification time, with the address the step declares for it; marked recovered where the index has a column for how
a file came or was checked) and does not ask for it again. No store stops for a hand at such a file, and none asks the
network for what it holds.

**An index is only appended to, one row a line** (`append_row`). A run stopped while it wrote a row leaves a line
without its end; the next append closes it with a newline first, so the cut line stays as a line of its own and the
next row is whole (a row whole but for its newline is kept whole). The readers (`jsonl_rows`, `table_rows`) leave out
a line cut short (a JSON line that does not parse; a table's line with another number of fields than its header) and
count it on standard error, by number only.

**A failure of this file system is not an answer** (`local_write_error`). A write refused here (the file system full
or over its quota, read-only, an input/output error, a refusal of permission, which a full shared file system often
shows) is no answer of the service asked: a step never records it as a fetched outcome, which the store would keep
for good and count as done, but ends with the error, writing no stamp, and its rerun asks again.
"""
import csv
import datetime
import errno
import hashlib
import http.client
import json
import os
import re
import secrets
import shutil
import stat
import sys

COPY_CHUNK = 1 << 24


def create(dest, suffix=".part"):
    """A new file opened for binary writing under a temporary name unique to this writer, beside `dest`; its path is
    the file object's `name`."""
    for _ in range(100):
        tmp = f"{dest}.{secrets.token_hex(6)}{suffix}"
        try:
            return open(tmp, "xb")  # "x": O_CREAT | O_EXCL, refused where the name exists, a link included
        except FileExistsError:
            continue
    raise FileExistsError(f"{dest}: no free temporary name")


class Taken(SystemExit):
    """A writer found the name of a stored file taken: the step stops, the stored file as it was."""


def publish(tmp, dest, derived=False):
    """Give the finished temporary file `tmp` its name `dest`. A hard link that fails where `dest` exists, a file or a
    link: the step stops (`Taken`, naming `dest`; the new bytes stay at `tmp`). With `derived=True`, for a file the
    step derives itself, `os.replace` (a rename: the older file under `dest` is not written, only replaced)."""
    if derived:
        os.replace(tmp, dest)
        return dest
    try:
        os.link(tmp, dest)
    except FileExistsError:
        raise Taken(f"{dest}: a stored file has this name, and a stored file is never replaced; the step reached its "
                    f"writer with a name it holds (the new bytes stay at {tmp})") from None
    os.unlink(tmp)  # the temporary name only: its bytes lie under `dest`
    return dest


def write_new(dest, data, derived=False):
    """`data` (bytes) as the file `dest`, by a temporary file of its own (`publish`)."""
    with create(dest) as fh:
        fh.write(data)
    return publish(fh.name, dest, derived)


def copy_new(source, dest, derived=False):
    """A copy of the file `source` as the file `dest`, by a temporary file of its own (`publish`)."""
    with open(source, "rb") as src, create(dest) as fh:
        shutil.copyfileobj(src, fh, COPY_CHUNK)
    return publish(fh.name, dest, derived)


def keep(tmp, name):
    """Move the temporary file `tmp` onto the first free name of `name`, `name.2`, `name.3`, ...; return that name."""
    for i in range(1, 10_000):
        cand = name if i == 1 else f"{name}.{i}"
        try:
            fd = os.open(cand, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o666)  # the name reserved, by this writer
        except FileExistsError:
            continue
        os.close(fd)
        os.replace(tmp, cand)  # onto the empty file this writer just made
        return cand
    raise FileExistsError(f"{name}: no free name")


def write_kept(name, data):
    """`data` (bytes) kept under the first free name of `name` (`keep`); return that name."""
    with create(name) as fh:
        fh.write(data)
    return keep(fh.name, name)


def partials(dest):
    """The partial files of `dest` a download may continue from: `<name>.part` and `<name>.<12 hex>.part` beside it
    that are regular files (not links) of this user with one name, largest first, as (bytes, path)."""
    folder, base = os.path.split(dest)
    pattern = re.compile(re.escape(base) + r"(\.[0-9a-f]{12})?\.part")
    out = []
    try:
        names = os.listdir(folder or ".")
    except FileNotFoundError:
        return out
    for n in names:
        if pattern.fullmatch(n):
            p = os.path.join(folder, n)
            st = os.lstat(p)
            if _own(st):
                out.append((st.st_size, p))
    return sorted(out, reverse=True)


def _own(st):
    return stat.S_ISREG(st.st_mode) and st.st_nlink == 1 and st.st_uid == os.getuid()


def own(path):
    """Whether `path` is a regular file of this user with no other name (not a link, not a file another name holds)."""
    return _own(os.lstat(path))


def resume(dest, accept=None):
    """(file, bytes): a new temporary file of `dest` (`create`) that holds the bytes of the largest partial file a
    download may continue from (`partials`; with `accept`, of those `accept(path)` admits), opened for writing at
    their end; no bytes where there is none."""
    found = [(n, p) for n, p in partials(dest) if accept is None or accept(p)]
    fh = create(dest)
    try:
        for _, p in found:
            try:
                fd = os.open(p, os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0))
            except OSError:
                continue  # gone, or replaced by a link, since it was listed
            with os.fdopen(fd, "rb") as src:
                if not _own(os.fstat(src.fileno())):
                    continue
                shutil.copyfileobj(src, fh, COPY_CHUNK)
            break
        fh.flush()
        return fh, fh.tell()
    except BaseException:
        fh.close()
        os.unlink(fh.name)
        raise


def settle(fh, copied):
    """Close a temporary file of `resume` that did not become its file; return its path, the partial file a later
    download continues from, or None where it holds nothing beyond the `copied` bytes (then it is removed: those
    bytes are a copy of the partial file they came from, which stays)."""
    fh.close()
    if os.path.getsize(fh.name) > copied:
        return fh.name
    os.unlink(fh.name)
    return None


def check_whole(r):
    """Raise `http.client.IncompleteRead` where the answer `r` (`urllib`'s) announced more bytes than its body gave:
    its `length` keeps what is still missing after an early end (None where no length was announced, or the body is
    chunked, whose cut `http.client` raises itself)."""
    missing = getattr(r, "length", None)
    if missing:
        raise http.client.IncompleteRead(b"", missing)


def found(path):
    """What a store records of a file found under its name without its index row: its size (`bytes`), its `sha256`
    and its modification time (`time`, a datetime in UTC)."""
    h, n = hashlib.sha256(), 0
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(COPY_CHUNK), b""):
            h.update(b)
            n += len(b)
    when = datetime.datetime.fromtimestamp(os.stat(path).st_mtime, datetime.timezone.utc)
    return dict(bytes=n, sha256=h.hexdigest(), time=when)


LOCAL_WRITE_ERRNOS = frozenset({errno.ENOSPC, errno.EDQUOT, errno.EROFS, errno.EIO, errno.EACCES, errno.EPERM,
                                errno.EFBIG})
"""The errors of this file system that end a step (module docstring, "A failure of this file system")."""


def local_write_error(e):
    """True where `e` is a failure of this file system (`LOCAL_WRITE_ERRNOS`), not an answer of a service asked."""
    return isinstance(e, OSError) and e.errno in LOCAL_WRITE_ERRNOS


def append_row(path, line, header=None):
    """Append one row, `line` (text without its newline), to the table of rows `path` (made with its folder where
    missing; `header` its first line where the file is empty); a line cut short at the file's end is closed first."""
    folder = os.path.dirname(path)
    if folder:
        os.makedirs(folder, exist_ok=True)
    with open(path, "a+b") as fh:  # appends at the end, whatever was read
        size = fh.seek(0, os.SEEK_END)
        lead = b""
        if size:
            fh.seek(size - 1)
            if fh.read(1) != b"\n":
                lead = b"\n"  # a row cut short by a stopped writer: it stays, as a line of its own
        elif header is not None:
            lead = header.encode() + b"\n"
        fh.write(lead + line.encode() + b"\n")


_REPORTED = set()


def _report_cut(path, n):
    if n and (path, n) not in _REPORTED:
        _REPORTED.add((path, n))
        print(f"{path}: {n} line{'s' if n > 1 else ''} cut short by a stopped writer, left out", file=sys.stderr,
              flush=True)


def jsonl_rows(path):
    """The rows of a file of JSON lines (none where it is absent), a line cut short left out and counted."""
    if not os.path.exists(path):
        return []
    out, cut = [], 0
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.strip():
                try:
                    out.append(json.loads(line))
                except json.JSONDecodeError:
                    cut += 1
    _report_cut(path, cut)
    return out


def table_rows(path, quoted=False):
    """(header, rows as dicts) of a table of tab-separated rows (([], []) where it is absent); a line with another
    number of fields than the header is a line cut short, left out and counted. `quoted`: fields quoted as `csv`
    writes them (a line is still one row)."""
    if not os.path.exists(path):
        return [], []
    with open(path, newline="") as fh:
        lines = fh.read().split("\n")
    split = (lambda x: next(csv.reader([x], delimiter="\t"))) if quoted else (lambda x: x.rstrip("\r").split("\t"))
    head = split(lines[0]) if lines and lines[0] else []
    rows, cut = [], 0
    for line in lines[1:]:
        if not line:
            continue
        f = split(line)
        if len(f) != len(head):
            cut += 1
            continue
        rows.append(dict(zip(head, f)))
    _report_cut(path, cut)
    return head, rows
