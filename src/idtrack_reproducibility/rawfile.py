"""How a store writes a file under its `raw/`: never into a name that is there.

The stores of the experiments and of family G write the files they fetch, import or keep through this module, by one
rule:

- **A new file** is written under a temporary name of its writer's own, `<name>.<12 hex digits>.part` (or `.tmp`),
  created exclusively in the destination's folder (`create`): a name that exists, as a file or as a symbolic link, is
  never opened for writing or appending. The file then takes its final name by a rename (`publish`): `os.replace`, or,
  for a store that never puts a file over an existing name, a hard link that fails where the name exists.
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


def publish(tmp, dest, replace=True):
    """Give the finished temporary file `tmp` its name `dest`: `os.replace` (a rename: the file under `dest`, if any,
    is not written), or with `replace=False` a hard link that fails where `dest` exists (FileExistsError, `tmp`
    left as it is)."""
    if replace:
        os.replace(tmp, dest)
    else:
        os.link(tmp, dest)
        os.unlink(tmp)  # the temporary name only: its bytes lie under `dest`
    return dest


def write_new(dest, data, replace=True):
    """`data` (bytes) as the file `dest`, by a temporary file of its own."""
    with create(dest) as fh:
        fh.write(data)
    return publish(fh.name, dest, replace)


def copy_new(source, dest, replace=True):
    """A copy of the file `source` as the file `dest`, by a temporary file of its own."""
    with open(source, "rb") as src, create(dest) as fh:
        shutil.copyfileobj(src, fh, COPY_CHUNK)
    return publish(fh.name, dest, replace)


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


def resume(dest):
    """(file, bytes): a new temporary file of `dest` (`create`) that holds the bytes of the largest partial file a
    download may continue from (`partials`), opened for writing at their end; no bytes where there is none."""
    found = partials(dest)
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
