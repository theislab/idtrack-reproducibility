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
"""
import os
import re
import secrets
import shutil
import stat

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
