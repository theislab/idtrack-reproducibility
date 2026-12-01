"""Reading a gene list out of a larger file by byte ranges (docs/experiments/survey.md, "Reading by byte ranges").

NCBI's file server answers `Range: bytes=a-b` with 206 and the bytes asked. Two holdings are read so:

- **A member of an uncompressed tar** (`GSE<n>_RAW.tar`): the archive's `filelist.txt` lists its members in order with
  their exact sizes, so a member's offset is the sum, over the members before it, of a 512-byte header and the data
  padded to 512 bytes (`tar_offsets`). One range of the member's header and data is asked; the header's name and size
  are checked against the list before the data are used (`tar_member`).
- **A member of a compressed tar** (`.tar.gz`, a sample's 10x output folder as one file): the archive's head is read
  by ranges in turn, inflated as it comes, until the member is whole (`bundle_member`).
- **An HDF5 group** (a 10x `.h5`, an AnnData `.h5ad`, a `.loom`): the file is opened through `RangeFile`, a read-only
  file object whose reads are served from blocks of `BLOCK` bytes, each block asked once by range and stored; h5py
  reads the groups that hold the genes (`H5_PATHS`) and nothing else.

Every range is stored as fetched, under `<accession>/<file name>.range-<a>-<b>` (survey.store).
"""
import io
import re

BLOCK = 256 * 1024
# Where the genes lie: 10x's format 3 (Cell Ranger 3 on), 10x's format 2 (`<genome>/genes`, `gene_names`), AnnData
# (`var/_index` or the index named by var's `_index` attribute, `var/gene_ids`), loom (`row_attrs/Gene`, `Accession`).
H5_PATHS = (("matrix/features/id", "matrix/features/name"), ("var/gene_ids", "var/_index"),
            ("row_attrs/Accession", "row_attrs/Gene"))


def tar_offsets(members):
    """{name: (header offset, size)} of the members of a tar listed in order with their sizes (`filelist.txt`)."""
    out, off = {}, 0
    for name, size in members:
        out[name] = (off, size)
        off += 512 + ((size + 511) // 512) * 512
    return out


def tar_header(block):
    name = block[:100].split(b"\0", 1)[0].decode("utf-8", "replace")
    size = int(block[124:136].split(b"\0", 1)[0].strip() or b"0", 8)
    return name, size


def tar_member(fetcher, accession, tar_url, tar_name, members, wanted):
    """The bytes of member `wanted` of the tar at `tar_url`, by one range, with what it cost:
    (bytes or None, dict(requests, bytes, problem))."""
    offs = tar_offsets(members)
    off, size = offs[wanted]
    a, b = off, off + 512 + size - 1
    row = fetcher.get(tar_url, f"{accession}/{tar_name}.range-{a}-{b}", accession, byte_range=(a, b))
    cost = dict(requests=1, bytes=row.get("bytes"), status=row.get("http_status"), seconds=row.get("seconds"))
    if row.get("http_status") != 206:
        return None, dict(cost, problem=f"HTTP {row.get('http_status')} {row.get('error') or ''}".strip())
    data = fetcher.store.read(row["endpoint"])
    name, got = tar_header(data[:512])
    if name != wanted or got != size:
        return None, dict(cost, problem=f"header at {a} names {name!r} of {got} bytes, not {wanted!r} of {size}")
    return data[512:512 + size], dict(cost, problem=None)


def bundle_member(fetcher, accession, url, name, size, is_wanted, step=1024 * 1024, cap=16 * 1024 * 1024):
    """The first member of a compressed tar (`.tar.gz`) for which `is_wanted(member name)` holds, read from the
    archive's head: ranges of `step` bytes are asked in turn and inflated as they come, the tar's headers are read as the
    inflated stream passes them, and the reading stops when the member is whole (or at `cap` bytes, or the end).
    (bytes or None, dict(requests, bytes, member, problem))."""
    import zlib
    inflate = zlib.decompressobj(16 + zlib.MAX_WBITS)
    stream, pos, fetched, requests, off = b"", 0, 0, 0, 0
    member = None
    while pos < min(size, cap):
        a, b = pos, min(size, pos + step) - 1
        row = fetcher.get(url, f"{accession}/{name}.range-{a}-{b}", accession, byte_range=(a, b))
        requests += 1
        if row.get("http_status") != 206:
            return None, dict(requests=requests, bytes=fetched, member=member,
                              problem=f"HTTP {row.get('http_status')} {row.get('error') or ''}".strip())
        chunk = fetcher.store.read(row["endpoint"])
        fetched += len(chunk)
        pos = b + 1
        try:
            stream += inflate.decompress(chunk)
        except zlib.error as e:
            return None, dict(requests=requests, bytes=fetched, member=member, problem=f"inflate: {e}")
        while len(stream) >= off + 512:
            try:
                mname, msize = tar_header(stream[off:off + 512])
            except ValueError:  # a compressed file that is not a tar (its header's size field is not octal)
                return None, dict(requests=requests, bytes=fetched, member=None, problem="not a tar archive")
            if not mname:
                return None, dict(requests=requests, bytes=fetched, member=None, problem="end of the archive")
            if is_wanted(mname):
                member = mname
                if len(stream) >= off + 512 + msize:
                    return stream[off + 512:off + 512 + msize], dict(requests=requests, bytes=fetched, member=mname,
                                                                     problem=None)
                break
            off += 512 + ((msize + 511) // 512) * 512
    return None, dict(requests=requests, bytes=fetched, member=member, problem=f"not whole within {cap} bytes")


class RangeFile(io.RawIOBase):
    """A read-only file over byte ranges of one URL (module docstring); `requests` and `fetched` count the cost."""

    def __init__(self, fetcher, url, name, accession, size, block=BLOCK, limit=None):
        self.fetcher, self.url, self.name, self.acc, self.size, self.block = fetcher, url, name, accession, size, block
        self.limit = limit  # the most bytes read from one file (a group of genes larger than this is not read)
        self.pos, self.blocks, self.requests, self.fetched = 0, {}, 0, 0

    def readable(self):
        return True

    def seekable(self):
        return True

    def seek(self, pos, whence=0):
        self.pos = {0: pos, 1: self.pos + pos, 2: self.size + pos}[whence]
        return self.pos

    def tell(self):
        return self.pos

    def _block(self, i):
        if i not in self.blocks:
            if self.limit is not None and (len(self.blocks) + 1) * self.block > self.limit:
                raise OSError(f"more than {self.limit} bytes of the file would be read")
            a = i * self.block
            b = min(self.size, a + self.block) - 1
            row = self.fetcher.get(self.url, f"{self.acc}/{self.name}.range-{a}-{b}", self.acc, byte_range=(a, b))
            if row.get("http_status") != 206:
                raise OSError(f"range {a}-{b}: HTTP {row.get('http_status')} {row.get('error') or ''}")
            self.requests += 1
            self.fetched += row.get("bytes") or 0
            self.blocks[i] = self.fetcher.store.read(row["endpoint"])
        return self.blocks[i]

    def readinto(self, buf):
        n = min(len(buf), max(0, self.size - self.pos))
        out, done = memoryview(buf), 0
        while done < n:
            i, k = divmod(self.pos + done, self.block)
            chunk = self._block(i)[k:k + n - done]
            out[done:done + len(chunk)] = chunk
            done += len(chunk)
        self.pos += n
        return n


def size_of(fetcher, url, name, accession, block=BLOCK):
    """A file's exact size from the `Content-Range` of its first block (asked as the first block of a `RangeFile`)."""
    row = fetcher.get(url, f"{accession}/{name}.range-0-{block - 1}", accession, byte_range=(0, block - 1))
    h = fetcher.store.headers_of(row["request_id"])
    m = CONTENT_RANGE.match(h.get("Content-Range") or h.get("content-range") or "")
    return int(m.group(1)) if m else None


def h5_genes(fetcher, url, name, accession, size, block=BLOCK, limit=None):
    """(ids, symbols, cost) of an HDF5 file's genes read by ranges (module docstring); at most `limit` bytes read."""
    import h5py
    rf = RangeFile(fetcher, url, name, accession, size, block=block, limit=limit)
    ids = syms = None
    problem = None
    try:
        with h5py.File(rf, "r") as h:
            paths = list(H5_PATHS)
            for g in h.keys():  # 10x format 2: one group per genome
                if isinstance(h[g], h5py.Group) and "genes" in h[g] and "gene_names" in h[g]:
                    paths.insert(0, (f"{g}/genes", f"{g}/gene_names"))
            if "var" in h and "_index" in h["var"].attrs:
                idx = h["var"].attrs["_index"]
                idx = idx.decode() if isinstance(idx, bytes) else idx
                paths.insert(1, ("var/gene_ids", f"var/{idx}"))
            for pid, psym in paths:
                if pid in h or psym in h:
                    ids = [_s(x) for x in h[pid][()]] if pid in h and isinstance(h[pid], h5py.Dataset) else None
                    syms = [_s(x) for x in h[psym][()]] if psym in h and isinstance(h[psym], h5py.Dataset) else None
                    break
            if ids is None and syms is None:
                problem = "no gene group found: " + ",".join(sorted(h.keys()))[:200]
    except Exception as e:  # noqa: BLE001
        problem = f"{type(e).__name__}: {e}"[:300]
    return ids, syms, dict(requests=rf.requests, bytes=rf.fetched, size=size, problem=problem)


def _s(x):
    return x.decode("utf-8", "replace") if isinstance(x, bytes) else str(x)


CONTENT_RANGE = re.compile(r"bytes \d+-\d+/(\d+)")
