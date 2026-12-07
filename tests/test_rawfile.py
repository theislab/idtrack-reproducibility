"""How the stores write under `raw/` (`rawfile`): never into a name that is there, a link included; a second failed
response under a name of its own; a download continued only from a partial file of the store's own, by a copy."""
import io
import os
import re
import urllib.error

import pytest

from idtrack_reproducibility import rawfile

SRC = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "src", "idtrack_reproducibility")


def _held(tmp_path, data=b"held elsewhere"):
    """A read-only file outside the store, as a file of another data root that a link points to."""
    other = tmp_path / "elsewhere" / "file"
    other.parent.mkdir(parents=True, exist_ok=True)
    other.write_bytes(data)
    other.chmod(0o444)
    return other


def _link(path, target):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    os.symlink(target, path)


# ---------- the rule ----------


def test_a_new_file_never_opens_a_name_that_is_there(tmp_path, monkeypatch):
    held = _held(tmp_path)
    dest = tmp_path / "raw" / "a.txt"
    _link(f"{dest}.000000000000.part", held)  # the first name drawn is a link
    (tmp_path / "raw" / "a.txt.111111111111.part").write_bytes(b"a part of another writer")  # the second a file
    tokens = iter(["000000000000", "111111111111", "222222222222"])
    monkeypatch.setattr(rawfile.secrets, "token_hex", lambda n: next(tokens))
    rawfile.write_new(str(dest), b"new")
    assert dest.read_bytes() == b"new"
    assert held.read_bytes() == b"held elsewhere" and os.path.islink(f"{dest}.000000000000.part")
    assert (tmp_path / "raw" / "a.txt.111111111111.part").read_bytes() == b"a part of another writer"
    assert not os.path.exists(f"{dest}.222222222222.part")  # the temporary name took the file's name


def test_a_stored_file_is_never_replaced_and_only_a_derived_file_replaces_its_older_version(tmp_path):
    dest = str(tmp_path / "f")
    rawfile.write_new(dest, b"first")
    with pytest.raises(rawfile.Taken, match="f: a stored file has this name"):
        rawfile.write_new(dest, b"second")
    assert open(dest, "rb").read() == b"first"
    held = _held(tmp_path)
    _link(str(tmp_path / "g"), held)
    with pytest.raises(rawfile.Taken):  # a link at the name is a stored file too
        rawfile.write_new(str(tmp_path / "g"), b"new")
    assert os.path.islink(tmp_path / "g") and held.read_bytes() == b"held elsewhere"
    rawfile.write_new(dest, b"derived again", derived=True)  # a table the step derives replaces its older version
    assert open(dest, "rb").read() == b"derived again"


def test_two_failures_under_one_name_keep_two_files(tmp_path):
    held = _held(tmp_path)
    name = str(tmp_path / "raw" / "x.failed_404")
    _link(name + ".3", held)
    a = rawfile.write_kept(name, b"first")
    b = rawfile.write_kept(name, b"second")
    c = rawfile.write_kept(name, b"third")
    assert (a, b, c) == (name, name + ".2", name + ".4")  # `.3` is taken (a link): never written through
    assert [open(p, "rb").read() for p in (a, b, c)] == [b"first", b"second", b"third"]
    assert held.read_bytes() == b"held elsewhere"
    assert sorted(f for f in os.listdir(tmp_path / "raw") if f.endswith(".part")) == []


def test_a_resume_copies_its_own_partial_file_and_never_reads_a_link_or_a_shared_file(tmp_path):
    raw = tmp_path / "raw"
    dest = raw / "big.tar"
    raw.mkdir()
    (raw / "big.tar.part").write_bytes(b"abc")
    (raw / "big.tar.0123456789ab.part").write_bytes(b"abcde")
    fh, have = rawfile.resume(str(dest))
    fh.write(b"fgh")
    fh.close()
    assert have == 5 and open(fh.name, "rb").read() == b"abcdefgh"
    assert (raw / "big.tar.part").read_bytes() == b"abc"
    assert (raw / "big.tar.0123456789ab.part").read_bytes() == b"abcde"
    os.unlink(fh.name)
    # a partial file that is a link, or that another name holds too, is not continued: the download starts afresh
    other = tmp_path / "other"
    other.mkdir()
    for p in (raw / "big.tar.part", raw / "big.tar.0123456789ab.part"):
        p.unlink()
    held = _held(tmp_path, b"abcdefg")
    _link(str(raw / "big.tar.part"), held)
    (other / "shared").write_bytes(b"abcdef")
    os.link(other / "shared", raw / "big.tar.0123456789ab.part")
    fh, have = rawfile.resume(str(dest))
    assert have == 0
    assert rawfile.settle(fh, have) is None and not os.path.exists(fh.name)  # nothing came: its own copy goes
    assert held.read_bytes() == b"abcdefg" and (other / "shared").read_bytes() == b"abcdef"


def test_a_resume_continues_only_a_partial_file_its_caller_accepts(tmp_path):
    raw = tmp_path / "raw"
    raw.mkdir()
    (raw / "big.tar.0123456789ab.part").write_bytes(b"abcde")
    (raw / "big.tar.part").write_bytes(b"abc")
    fh, have = rawfile.resume(str(raw / "big.tar"), accept=lambda p: p.endswith("big.tar.part"))
    assert have == 3  # the larger partial file is not one the caller accepts
    assert rawfile.settle(fh, have) is None
    fh, have = rawfile.resume(str(raw / "big.tar"), accept=lambda p: False)
    assert have == 0 and rawfile.settle(fh, have) is None


# ---------- every store: a file or a link under the old fixed temporary name is never written ----------


class _Asked(BaseException):
    """The network asked where a test patched it to fail (not an `Exception`: no store's own handler takes it)."""


NET = {"down": False}  # `_no_network` sets it: every made answer below then raises `_Asked`


def _no_network(monkeypatch):
    monkeypatch.setitem(NET, "down", True)


def _up():
    if NET["down"]:
        raise _Asked("the network was asked")


class _Answer(io.BytesIO):
    """An answer of `urllib.request.urlopen`."""

    def __init__(self, data, status=200):
        super().__init__(data)
        self.status, self.headers = status, {}

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False


class _Cut(_Answer):
    """An answer of `urlopen` whose connection ends before its announced length, as `http.client.HTTPResponse` reads
    it: `read(n)` gives no bytes at the early end and raises nothing, and `length` keeps the bytes still missing."""

    def __init__(self, data, announced):
        super().__init__(data)
        self.length = announced

    def read(self, n=-1):
        b = super().read(n)
        self.length -= len(b)
        return b


class _Response:
    """An answer of a `requests` session."""

    def __init__(self, data, status=200, headers=None):
        self.data, self.status_code, self.headers = data, status, dict(headers or {})
        self.content = data

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False

    def iter_content(self, n):
        yield self.data

    def close(self):
        pass


class _Session:
    def __init__(self, data):
        self.data = data

    def request(self, method, url, **kw):
        _up()
        return _Response(self.data)


BODY = b"the served bytes"


class _Store:
    """A store's fetch of one address: the file's name, the call that fetches it, the store's index, and the call a
    rerun of the step makes (the fetch itself, but for `record`'s command)."""

    def __init__(self, dest, fetch, index, again=None):
        self.dest, self.fetch, self.index, self.again = dest, fetch, index, again or fetch


def _urlopen(monkeypatch):
    def urlopen(req, timeout=None):
        _up()
        return _Answer(BODY)

    monkeypatch.setattr("urllib.request.urlopen", urlopen)


def _rebuild(monkeypatch, n=1):
    from idtrack_reproducibility.experiments.rebuild import store as M
    monkeypatch.setattr(M, "PAUSE", 0)
    _urlopen(monkeypatch)
    address = M.HOST + f"release-1/gtf/x{n}.gtf.gz"
    return _Store(os.path.join(M.raw_dir(), M.path_of(address)), lambda: M.fetch(address), M.index_path())


def _sequence(monkeypatch, n=1):
    from idtrack_reproducibility.experiments.sequence import store as M
    monkeypatch.setattr(M, "PAUSE", 0)
    monkeypatch.setitem(M.NETWORK, "allowed", True)
    _urlopen(monkeypatch)
    address = M.HOST + f"release-1/fasta/x{n}.fa.gz"
    return _Store(M.local(address), lambda: M.fetch(address), M.index_path())


def _uc_lists(monkeypatch, n=1):
    from idtrack_reproducibility.experiments.uc_lists import store as M
    monkeypatch.setattr(M, "PAUSE", 0)
    _urlopen(monkeypatch)
    address = f"https://example.org/lists/x{n}.tsv"
    return _Store(M.raw(M.path_of(address)), lambda: M.fetch([address]), M.raw("index.tsv"))


def _knowledge(monkeypatch, n=1):
    from idtrack_reproducibility.experiments.knowledge import fetch as M
    from idtrack_reproducibility.experiments.knowledge import paths as P
    monkeypatch.setattr(M, "PAUSE", 0)
    _urlopen(monkeypatch)
    os.makedirs(P.raw(), exist_ok=True)
    return _Store(P.raw(f"x{n}.tsv"), lambda: M.get(f"x{n}.tsv", f"https://example.org/x{n}.tsv", "a file"),
                  P.raw("index.tsv"))


def _uc_gwas(monkeypatch, n=1):
    from idtrack_reproducibility.experiments.uc_gwas import fetch as M
    from idtrack_reproducibility.experiments.uc_gwas import paths as P
    monkeypatch.setattr(M, "PAUSE", 0)
    _urlopen(monkeypatch)
    os.makedirs(P.raw(), exist_ok=True)
    return _Store(P.raw(f"x{n}.tsv"), lambda: M.get(f"x{n}.tsv", f"https://example.org/x{n}.tsv", "a file"),
                  P.raw("index.tsv"))


def _record(monkeypatch, n=1):
    from idtrack_reproducibility.experiments.record import fetch as M
    _urlopen(monkeypatch)
    raw = M.HI.out_dir("record", "raw")
    os.makedirs(raw, exist_ok=True)
    name = "gene2pubmed.gz" if n == 1 else f"gene2pubmed.2026120{n}T000000Z.gz"  # a fetch again, `--force`
    return _Store(os.path.join(raw, name), lambda: M.fetch(raw, name), os.path.join(raw, "index.tsv"),
                  again=lambda: M.main([]))


def _connected(monkeypatch, n=1):
    from idtrack_reproducibility.experiments.connected import store as M
    monkeypatch.setattr(M, "DEFAULT_PAUSE", 0)
    monkeypatch.setattr(M, "_session", lambda host: _Session(BODY))
    return _Store(os.path.join(M.C.raw_dir(), f"x/y{n}.tsv"),
                  lambda: M.fetch(f"https://example.org/y{n}.tsv", f"x/y{n}.tsv"), M.index_path())


def _crossmodal(monkeypatch, n=1):
    from idtrack_reproducibility.experiments.crossmodal import store as M
    monkeypatch.setattr(M, "DEFAULT_PAUSE", 0)
    monkeypatch.setattr(M, "_session", lambda host: _Session(BODY))
    return _Store(M.C.raw("antibodies", f"x/y{n}.tsv"),
                  lambda: M.fetch("antibodies", f"https://example.org/y{n}.tsv", f"x/y{n}.tsv"),
                  M.index_path("antibodies"))


STORES = [_rebuild, _sequence, _uc_lists, _knowledge, _uc_gwas, _record, _connected, _crossmodal]
URLLIB = [_rebuild, _sequence, _uc_lists, _knowledge, _uc_gwas, _record]  # the stores that read a body by `read(n)`


@pytest.mark.parametrize("store", STORES, ids=[s.__name__[1:] for s in STORES])
@pytest.mark.parametrize("kind", ["link", "file"])
def test_a_store_never_writes_into_a_temporary_name_that_is_there(data_root, tmp_path, monkeypatch, store, kind):
    """A file or a link (to a read-only file of another root) under the name a store once wrote its temporary file
    to (`<file>.part`) stays as it is; the fetched file comes whole."""
    s = store(monkeypatch)
    dest = s.dest
    old = dest + ".part"
    if kind == "link":
        held = _held(tmp_path)
        _link(old, held)
    else:
        os.makedirs(os.path.dirname(old), exist_ok=True)
        open(old, "wb").write(b"a stale part")
    s.fetch()
    assert open(dest, "rb").read() == BODY
    if kind == "link":
        assert os.path.islink(old) and held.read_bytes() == b"held elsewhere"
    else:
        assert open(old, "rb").read() == b"a stale part"
    left = [f for f in os.listdir(os.path.dirname(dest)) if re.fullmatch(r".*\.[0-9a-f]{12}\.part", f)]
    assert left == []  # its own temporary file took the file's name


@pytest.mark.parametrize("store", URLLIB, ids=[s.__name__[1:] for s in URLLIB])
def test_a_body_shorter_than_announced_is_a_failed_attempt_kept_under_its_own_name(data_root, monkeypatch, store):
    """`urllib`'s `read(n)` ends a body cut short with no bytes and no error: the store compares what came with the
    announced length, so the cut body is kept under a name of its own and never takes the file's name."""
    import contextlib
    import time
    s = store(monkeypatch)
    monkeypatch.setattr(time, "sleep", lambda t: None)
    monkeypatch.setattr("urllib.request.urlopen", lambda req, timeout=None: _Cut(BODY[:5], len(BODY)))
    with contextlib.suppress(SystemExit):
        s.fetch()
    assert not os.path.lexists(s.dest)
    kept = [os.path.join(dp, f) for dp, _, fs in os.walk(data_root) for f in fs
            if open(os.path.join(dp, f), "rb").read() == BODY[:5]]
    assert kept and all(os.path.basename(k) != os.path.basename(s.dest) for k in kept)
    # a whole answer, announced, is the file
    monkeypatch.setattr("urllib.request.urlopen", lambda req, timeout=None: _Cut(BODY, len(BODY)))
    s.again()
    assert open(s.dest, "rb").read() == BODY


def test_uc_lists_keeps_two_failures_with_one_status(data_root, monkeypatch):
    from idtrack_reproducibility.experiments.uc_lists import store as M
    monkeypatch.setattr(M, "PAUSE", 0)
    answers = iter([b"refused, first", b"refused, second"])

    def urlopen(req, timeout=None):
        raise urllib.error.HTTPError(req.full_url, 503, "busy", {}, io.BytesIO(next(answers)))

    monkeypatch.setattr(M.urllib.request, "urlopen", urlopen)
    address = "https://example.org/lists/x.tsv"
    for _ in range(2):  # an address the fetch cannot have ends it non-zero, the attempt kept under its own name
        with pytest.raises(SystemExit, match="uc_lists: could not have https://example.org/lists/x.tsv: 503"):
            M.fetch([address])
    rows = M.index()
    assert [r["status"] for r in rows] == ["503", "503"]
    assert [r["file"] for r in rows] == [M.path_of(address) + ".failed_503", M.path_of(address) + ".failed_503.2"]
    assert [open(M.raw(r["file"]), "rb").read() for r in rows] == [b"refused, first", b"refused, second"]


# ---------- the stores that continue a download ----------


class _RangeSession:
    """Answers a GET with the body, or with its bytes from a range's start (206) where an `If-Range` that comes with
    the range names the body's entity tag (else the whole body, 200); a range past the end gets a 416."""

    def __init__(self, body, etag='"one"'):
        self.body, self.etag, self.asked, self.conditions, self.headers = body, etag, [], [], {}

    def get(self, url, headers=None, stream=True, timeout=None, **kw):
        _up()
        rng, cond = (headers or {}).get("Range"), (headers or {}).get("If-Range")
        self.asked.append(rng)
        self.conditions.append(cond)
        tag = {"ETag": self.etag}
        if rng and cond in (None, self.etag):
            start, _, end = rng.split("=")[1].partition("-")
            if int(start) >= len(self.body):
                return _Response(b"", 416, {"Content-Range": f"bytes */{len(self.body)}", **tag})
            stop = int(end) + 1 if end else len(self.body)
            part = self.body[int(start):stop]
            return _Response(part, 206, {"Content-Range": f"bytes {start}-{stop - 1}/{len(self.body)}", **tag})
        return _Response(self.body, 200, {"Content-Length": str(len(self.body)), **tag})

    def head(self, url, **kw):
        _up()
        r = _Response(b"", 200, {"Content-Length": str(len(self.body)), "ETag": self.etag})
        r.ok = True
        return r


def _recount(tmp_path, monkeypatch, session):
    from idtrack_reproducibility.experiments.recount import sources as S
    from idtrack_reproducibility.experiments.recount import store as M
    monkeypatch.setattr(M, "PAUSE", 0.0)
    st = M.Store(str(tmp_path / "raw"))
    url = S.VENDOR + "/x/y.h5"
    return st.full(S.store_path(url)), lambda: st.fetch(url, session=session)


def _uc_models(tmp_path, monkeypatch, session):
    from idtrack_reproducibility.experiments.uc_models import store as M
    monkeypatch.setattr(M, "PAUSE", 0.0)
    st = M.Store(str(tmp_path / "raw"))
    url = "https://example.org/w/y.h5"
    return st.full(M.store_path(url)), lambda: st.fetch(url, session=session)


def _expression_twice(tmp_path, monkeypatch, session):
    from idtrack_reproducibility.experiments.expression_twice import store as M
    monkeypatch.setattr(M, "PAUSE", 0.0)
    monkeypatch.setattr(M, "CHUNK", 4)  # every file larger than a range
    url = "https://example.org/w/y.h5"
    return os.path.join(M.raw(), M.store_path(url)), lambda: M.fetch(url, session=session, log=lambda *a: None)


RESUMERS = [_recount, _uc_models, _expression_twice]
FULL = b"abcdefghij"


@pytest.mark.parametrize("store", RESUMERS, ids=[s.__name__[1:] for s in RESUMERS])
def test_a_resume_from_a_linked_partial_never_writes_through_the_link(data_root, tmp_path, monkeypatch, store):
    session = _RangeSession(FULL)
    dest, fetch = store(tmp_path, monkeypatch, session)
    held = _held(tmp_path, FULL[:3])
    _link(dest + ".part", held)
    fetch()
    assert open(dest, "rb").read() == FULL
    assert os.path.islink(dest + ".part") and held.read_bytes() == FULL[:3]
    assert session.asked[0] in (None, "bytes=0-3")  # from the start: the link is not continued


def _store_root(dest):
    p = dest
    while os.path.basename(p) != "raw":
        p = os.path.dirname(p)
    return p


def _part(dest, data, valid=None, name=".part"):
    """A partial file of `dest`; with `valid`, its line in the store's `headers.jsonl` names its validator."""
    import json
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    with open(dest + name, "wb") as fh:
        fh.write(data)
    if valid is not None:
        root = _store_root(dest)
        with open(os.path.join(root, "headers.jsonl"), "a") as fh:
            fh.write(json.dumps(dict(time="2026-01-01T00:00:00+00:00", url="https://example.org/", status=200,
                                     part=os.path.relpath(dest + name, root), headers={"ETag": valid},
                                     validator=valid)) + "\n")
    return dest + name


@pytest.mark.parametrize("store", RESUMERS, ids=[s.__name__[1:] for s in RESUMERS])
def test_a_resume_continues_a_copy_of_its_own_partial_file(data_root, tmp_path, monkeypatch, store):
    session = _RangeSession(FULL)
    dest, fetch = store(tmp_path, monkeypatch, session)
    _part(dest, FULL[:3], '"one"')
    fetch()
    assert open(dest, "rb").read() == FULL
    assert session.asked[0].startswith("bytes=3-")  # continued from the partial file's end
    assert session.conditions[0] == '"one"'  # of the file the partial file holds a head of, and of no other
    assert open(dest + ".part", "rb").read() == FULL[:3]  # read, never written: it stays as it is


@pytest.mark.parametrize("store", RESUMERS, ids=[s.__name__[1:] for s in RESUMERS])
def test_a_partial_file_without_a_validator_is_never_continued(data_root, tmp_path, monkeypatch, store):
    session = _RangeSession(FULL)
    dest, fetch = store(tmp_path, monkeypatch, session)
    part = _part(dest, b"abc")  # of a file no record names
    fetch()
    assert open(dest, "rb").read() == FULL
    assert session.asked[0] in (None, "bytes=0-3")  # from the start
    assert open(part, "rb").read() == b"abc"  # it stays as it is


@pytest.mark.parametrize("store", RESUMERS, ids=[s.__name__[1:] for s in RESUMERS])
def test_a_changed_file_is_fetched_whole_never_joined_to_the_head_of_the_old_one(data_root, tmp_path, monkeypatch,
                                                                                  store):
    new = b"ABCDEFGHIJKLMN"
    session = _RangeSession(new, etag='"two"')
    dest, fetch = store(tmp_path, monkeypatch, session)
    part = _part(dest, b"abc", '"one"')
    fetch()
    assert open(dest, "rb").read() == new  # the new file whole, not b"abc" + its tail
    assert open(part, "rb").read() == b"abc"


@pytest.mark.parametrize("store", RESUMERS[:2], ids=[s.__name__[1:] for s in RESUMERS[:2]])
def test_a_416_gives_the_part_the_files_name_only_at_the_size_announced(data_root, tmp_path, monkeypatch, store):
    session = _RangeSession(FULL)
    dest, fetch = store(tmp_path, monkeypatch, session)
    _part(dest, FULL, '"one"')
    fetch()  # the part holds the whole file: the server answers 416 with its size, the part's
    assert open(dest, "rb").read() == FULL and session.asked == [f"bytes={len(FULL)}-"]
    session = _RangeSession(FULL)
    dest, fetch = store(tmp_path / "other", monkeypatch, session)
    _part(dest, FULL + b"zz", '"one"')
    with pytest.raises(BaseException) as e:
        fetch()  # the server's file is shorter than the part: a failed attempt, the part never the file
    assert not isinstance(e.value, (AssertionError, KeyboardInterrupt))
    assert not os.path.exists(dest)
    assert open(dest + ".part", "rb").read() == FULL + b"zz"


# ---------- the sources ----------


WRITERS = ["experiments/connected/store.py", "experiments/crossmodal/store.py",
           "experiments/crossmodal/proteomes/fetch.py", "experiments/rebuild/store.py", "experiments/sequence/store.py", "experiments/record/fetch.py",
           "experiments/uc_lists/store.py", "experiments/knowledge/fetch.py", "experiments/uc_gwas/fetch.py",
           "experiments/recount/store.py", "experiments/uc_models/store.py", "experiments/expression_twice/store.py",
           "experiments/survey/cbgenes.py", "experiments/authority_record/fetch.py", "experiments/uc_lncrna/store.py"]


@pytest.mark.parametrize("path", WRITERS)
def test_no_store_opens_a_file_it_writes_by_a_name_it_did_not_create(path):
    """The stores write their files through `rawfile` only: no binary `open` for writing or appending (one for
    exclusive creation, "xb", refuses a name that is there), no `shutil.copyfile`, no fixed `.part` (their indexes
    are appended to as text, by design)."""
    text = open(os.path.join(SRC, path)).read()
    assert "rawfile" in text
    assert not re.search(r"""["'](wb|ab)["']""", text), path
    assert "copyfile(" not in text and '+ ".part"' not in text and "'.part'" not in text, path


def test_cbgenes_downloads_by_rawfile(tmp_path, monkeypatch):
    """The cell browser's download, as `survey.cbgenes` replaces it: a link at the tool's fixed `.download` name and the
    file's own name taken by a link are never written through."""
    import sys
    import types
    from idtrack_reproducibility.experiments.survey import cbgenes as CB
    cb = types.SimpleNamespace(getDownloadsUrl=lambda: "https://cells.example/downloads/",
                               downloadUrlBinary=lambda url: b"signatures of " + url.encode())
    pkg = types.ModuleType("cellbrowser")
    pkg.cellbrowser = cb
    monkeypatch.setitem(sys.modules, "cellbrowser", pkg)
    monkeypatch.setitem(sys.modules, "cellbrowser.cellbrowser", cb)
    local = tmp_path / "cbdata" / "genes" / "gencode-40.symbols.tsv.gz"
    held = _held(tmp_path)
    _link(f"{local}.download", held)
    assert CB.download_static_file("genes/gencode-40.symbols.tsv.gz", str(local))
    assert local.read_bytes() == b"signatures of https://cells.example/downloads/genes/gencode-40.symbols.tsv.gz"
    assert held.read_bytes() == b"held elsewhere" and os.path.islink(f"{local}.download")
    cb.downloadUrlBinary = lambda url: None
    assert CB.download_static_file("genes/other.tsv.gz", str(tmp_path / "cbdata" / "genes" / "other.tsv.gz")) is False


def test_vocabularies_keeps_a_second_copy_and_never_writes_through_a_link(tmp_path):
    """The vocabularies store: a second failed answer under a taken name gets `<name>.2`; a good file under its name
    is never asked or written again; the head of a streamed archive is written beside a link at its old fixed name
    `<file>.partial`, never through it."""
    import tarfile
    from idtrack_reproducibility.experiments.vocabularies import fetch as VF
    store = VF.Store(str(tmp_path / "data"))
    held = _held(tmp_path)

    class Plain:
        def __init__(self, data, status=200):
            self.status_code, self.headers, self.url, self.data = status, {}, "https://example.org/v.txt", data

        def iter_content(self, n):
            yield self.data

    class Session:
        def __init__(self, answer):
            self.answer, self.asked = answer, 0

        def get(self, *a, **k):
            self.asked += 1
            return self.answer

    assert VF.fetch_plain(Session(Plain(b"busy", 503)), store, "L", "https://example.org/v.txt") == 503
    assert VF.fetch_plain(Session(Plain(b"busy again", 503)), store, "L", "https://example.org/v.txt") == 503
    assert VF.fetch_plain(Session(Plain(b"one")), store, "L", "https://example.org/v.txt") == 200
    again = Session(Plain(b"two"))
    assert VF.fetch_plain(again, store, "L", "https://example.org/v.txt") == 200 and again.asked == 0
    folder = os.path.join(store.folder, "L")
    assert sorted(os.listdir(folder)) == ["v.txt", "v.txt.failed_503", "v.txt.failed_503.2"]
    assert [open(os.path.join(folder, f), "rb").read() for f in sorted(os.listdir(folder))] == \
        [b"one", b"busy", b"busy again"]
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as tar:
        info = tarfile.TarInfo("m/vocab.txt")
        info.size = 2
        tar.addfile(info, io.BytesIO(b"A\n"))

    class Streamed:
        status_code, headers = 200, {}

        def __init__(self, data):
            self.raw = io.BytesIO(data)

        def close(self):
            pass

    _link(os.path.join(store.folder, "T", "a.tar.gz.partial"), held)
    assert VF.fetch_archive_head(Session(Streamed(buf.getvalue())), store, "T", "https://example.org/a.tar.gz") == \
        "partial"
    names = sorted(os.listdir(os.path.join(store.folder, "T")))
    assert f"a.tar.gz.head_{len(buf.getvalue())}" in names and "m__vocab.txt" in names
    assert held.read_bytes() == b"held elsewhere"
    assert os.path.islink(os.path.join(store.folder, "T", "a.tar.gz.partial"))


def _recount_plain(monkeypatch, n=1, root=None):
    from idtrack_reproducibility.experiments.recount import sources as S
    from idtrack_reproducibility.experiments.recount import store as M
    monkeypatch.setattr(M, "PAUSE", 0.0)
    st = M.Store(root)
    url = S.VENDOR + f"/x/y{n}.h5"
    return _Store(st.full(S.store_path(url)), lambda: M.Store(root).fetch(url, session=_RangeSession(BODY)), st.index)


def _recount_store(monkeypatch, n=1):
    from idtrack_reproducibility.experiments.recount import layout
    return _recount_plain(monkeypatch, n, layout.raw())


def _uc_models_store(monkeypatch, n=1):
    from idtrack_reproducibility import config as CFG
    from idtrack_reproducibility.experiments.uc_models import store as M
    monkeypatch.setattr(M, "PAUSE", 0.0)
    root = os.path.join(CFG.get().experiments, "uc_models", "raw")
    url = f"https://example.org/w/y{n}.h5"
    return _Store(M.Store(root).full(M.store_path(url)),
                  lambda: M.Store(root).fetch(url, session=_RangeSession(BODY)), os.path.join(root, "INDEX.tsv"))


def _expression_twice_store(monkeypatch, n=1):
    from idtrack_reproducibility.experiments.expression_twice import store as M
    monkeypatch.setattr(M, "PAUSE", 0.0)
    monkeypatch.setattr(M, "CHUNK", 4)  # a file in ranges
    url = f"https://example.org/w/y{n}.h5"
    return _Store(os.path.join(M.raw(), M.store_path(url)),
                  lambda: M.fetch(url, session=_RangeSession(BODY), log=lambda *a: None),
                  os.path.join(M.raw(), "INDEX.tsv"))


INDEXED = STORES + [_recount_store, _uc_models_store, _expression_twice_store]  # every store with an index


def _stored(path, data=b"the stored response"):
    """A whole file under its name with no index row, as a run stopped between `publish` and the row leaves it."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "wb") as fh:
        fh.write(data)
    os.utime(path, ns=(1_000_000_000_000_000_000, 1_000_000_000_000_000_000))
    return os.stat(path)


@pytest.mark.parametrize("store", INDEXED, ids=[s.__name__[1:] for s in INDEXED])
def test_a_file_under_its_name_without_its_row_is_recorded_from_its_bytes_and_not_asked_again(data_root, monkeypatch,
                                                                                               store):
    """A file has its name only by `publish`, so a file found under its name is whole: a rerun records it from its
    bytes (size, sha256, the file's time, the declared address) and asks the network for nothing; the file stays as
    it was; a second rerun adds no row."""
    import hashlib
    s = store(monkeypatch)
    before = _stored(s.dest)
    _no_network(monkeypatch)
    s.again()  # neither asks (`_Asked`) nor stops
    after = os.stat(s.dest)
    assert open(s.dest, "rb").read() == b"the stored response"
    assert (after.st_mtime_ns, after.st_ino) == (before.st_mtime_ns, before.st_ino)
    lines = open(s.index).read().splitlines()
    sha = hashlib.sha256(b"the stored response").hexdigest()
    row = [x for x in lines if sha in x]
    assert len(row) == 1 and str(len(b"the stored response")) in row[0].split("\t")
    assert "2001-09-09" in row[0]  # the file's time
    s.again()
    assert open(s.index).read().splitlines() == lines


@pytest.mark.parametrize("store", INDEXED, ids=[s.__name__[1:] for s in INDEXED])
def test_a_row_cut_short_in_an_index_keeps_the_next_row_whole(data_root, monkeypatch, capsys, store):
    """A run stopped while it wrote an index row leaves a line without its end: the next row is written on a line of
    its own (the cut line stays, as its own line), the store reads every whole row and counts the cut line."""
    first = store(monkeypatch, 1)
    first.fetch()
    with open(first.index, "ab") as fh:
        fh.write(b"https://example.org/cut\tcut sh")  # a row cut short
    second = store(monkeypatch, 2)
    second.fetch()
    lines = open(second.index).read().splitlines()
    assert "https://example.org/cut\tcut sh" in lines  # the cut row as its own line, nothing appended to it
    assert os.path.exists(second.dest) and open(second.dest, "rb").read() == BODY
    _no_network(monkeypatch)
    first.again()
    second.again()  # both read back from the index: nothing asked, no row added
    assert open(second.index).read().splitlines() == lines
    assert "1 line cut short" in capsys.readouterr().err


def test_an_import_meets_a_file_without_its_row(data_root, tmp_path, monkeypatch):
    """The commands that take an earlier fetch into a store (`uc_gwas --import-local`, `crossmodal.store import`)
    record a file they find under its name without its row when it holds the bytes they would take in."""
    import hashlib
    from idtrack_reproducibility.experiments.crossmodal import store as XS
    from idtrack_reproducibility.experiments.uc_gwas import fetch as GF
    from idtrack_reproducibility.experiments.uc_gwas import paths as GP
    _no_network(monkeypatch)
    src = tmp_path / "earlier" / "t.tsv"
    src.parent.mkdir()
    src.write_bytes(b"the stored response")
    sha = hashlib.sha256(b"the stored response").hexdigest()
    _stored(GP.raw("t.tsv"))
    row = GF.import_local("t.tsv", str(src), "https://example.org/t.tsv", "2026-11-01T00:00:00Z", sha)
    assert row["status"] == "200" and GF.stored()["t.tsv"]["sha256"] == sha
    _stored(XS.C.raw("guides", "t.tsv"))
    assert XS.import_local("guides", "t.tsv", str(src), "https://example.org/t.tsv", "2026-11-01", sha) == \
        XS.C.raw("guides", "t.tsv")
    assert XS.read_index("guides")["t.tsv"]["sha256"] == sha


# ---------- the survey's tables of rows and its store's index ----------


def test_the_census_appends_after_a_cut_row_and_counts_it(data_root, capsys):
    """A row cut short (a run stopped while writing it) is closed by the next append: the next row is kept, the cut
    one stays as its own line and is counted, and a row whole but for its end of line is kept whole."""
    import json
    from idtrack_reproducibility.experiments.survey import census as CE
    p = CE.rec("guessers.jsonl")
    CE.append(p, dict(content="a", organism="h"))
    with open(p, "ab") as fh:
        fh.write(b'{"content": "b", "orga')
    CE.append(p, dict(content="c", organism="h"))
    assert [r["content"] for r in CE.read_rows(p)] == ["a", "c"]
    assert "1 line cut short" in capsys.readouterr().err
    with open(p, "ab") as fh:
        fh.write(json.dumps(dict(content="d", organism="h")).encode())
    CE.append(p, dict(content="e", organism="h"))
    assert [r["content"] for r in CE.read_rows(p)] == ["a", "c", "d", "e"]


def test_a_series_stopped_between_its_fetch_rows_and_its_row_is_neither_lost_nor_read_twice(data_root, monkeypatch,
                                                                                           capsys):
    """`census_one` writes a series' fetch rows, then its row, all under one attempt: the rows of an attempt that no
    series row names (a run stopped between them) stay in the file and are left out, counted; the series is done
    again and its fetch rows are read once."""
    import types
    from idtrack_reproducibility.experiments.survey import census as CE
    files = [dict(kind="list", where="GSM1", name="a.txt.gz", url="https://example.org/a", bytes=3, exact=True)]
    monkeypatch.setattr(CE.F, "series_files", lambda fetcher, acc: (files, "listing ok"))
    fetcher = types.SimpleNamespace(client=types.SimpleNamespace(asked=0),
                                    store=types.SimpleNamespace(has=lambda n: True),
                                    get=lambda url, name, acc, **kw: dict(http_status=200, endpoint=name, bytes=3))
    real = CE.append

    def stopped(path, row):
        if path.endswith("series.jsonl"):
            raise SystemExit("stopped")
        real(path, row)

    monkeypatch.setattr(CE, "append", stopped)
    with pytest.raises(SystemExit):
        CE.census_one(fetcher, dict(accession="GSE1"), False, log=lambda *a: None)
    monkeypatch.setattr(CE, "append", real)
    CE.census_one(fetcher, dict(accession="GSE1"), False, log=lambda *a: None)
    assert len(CE.read_rows(CE.rec("fetches.jsonl"))) == 2  # the stopped attempt's row stays where it was written
    assert [(r["series"], r["name"]) for r in CE.fetch_rows()] == [("GSE1", "a.txt.gz")]
    assert "1 row of an attempt no series row names" in capsys.readouterr().err


def _stopped_at(monkeypatch, CE, row_file):
    """`CE.append` stops before the first row of `row_file`: a run stopped between a series' fetch rows and its row."""
    real = CE.append

    def stopped(path, row):
        if path.endswith(row_file):
            raise SystemExit("stopped")
        real(path, row)

    monkeypatch.setattr(CE, "append", stopped)
    return real


def _a_list_store(monkeypatch, M, CE):
    """A store that holds every response, each fetch of a list answered under a name of its own; the reader stubbed."""
    import types
    asked = []

    def get(url, name, acc, **kw):
        asked.append(name)
        return dict(http_status=200, endpoint=f"{name}@{len(asked)}", bytes=3)

    monkeypatch.setattr(M.R, "read_list", lambda data, name: dict(main_organism=None, form="none"))
    monkeypatch.setattr(CE, "put_content", lambda doc: "0" * 64)
    store = types.SimpleNamespace(has=lambda n: "@" in n and "soft" not in n,
                                  read=lambda n: b'{"httpLink": "https://example.org/E"}')
    return types.SimpleNamespace(client=types.SimpleNamespace(asked=0), store=store, get=get)


def test_a_bulk_series_stopped_between_its_fetch_row_and_its_row_is_read_once(data_root, monkeypatch, capsys):
    """The bulk frame writes a series' fetch row, then its row, under one attempt: the read step reads only the fetch
    rows of the attempt the series row names; those of a stopped run stay in the file and are counted."""
    from idtrack_reproducibility.experiments.survey import bulk as M
    from idtrack_reproducibility.experiments.survey import census as CE
    files = [dict(kind="table", where="series", name="counts.txt.gz", url="https://example.org/c", bytes=3)]
    monkeypatch.setattr(M.F, "series_files", lambda fetcher, acc: (files, "listing ok"))
    fetcher = _a_list_store(monkeypatch, M, CE)
    universe = [dict(accession="GSE1")]
    real = _stopped_at(monkeypatch, CE, "series.jsonl")
    with pytest.raises(SystemExit):
        M.fetch(fetcher, universe, 1, log=lambda *a: None)
    monkeypatch.setattr(CE, "append", real)
    M.fetch(fetcher, universe, 1, log=lambda *a: None)
    M.read(fetcher.store, universe)
    assert len(CE.read_rows(M.rec("fetches.jsonl"))) == 2  # the stopped run's row stays where it was written
    assert [r["list"] for r in CE.read_rows(M.rec("lists.jsonl"))] == ["GSE1/counts.txt.gz@4"]
    assert "1 row of an attempt no series row names" in capsys.readouterr().err


def test_an_arrayexpress_study_stopped_between_its_fetch_rows_and_its_row_is_read_once(data_root, monkeypatch, capsys):
    """ArrayExpress's frame writes a study's fetch rows, then its row, under one attempt: the read step reads only the
    fetch rows of the attempt the study's row names; those of a stopped run stay in the file and are counted."""
    from idtrack_reproducibility.experiments.survey import arrayexpress as M
    from idtrack_reproducibility.experiments.survey import census as CE
    monkeypatch.setattr(M, "studies", lambda fetcher, day, log=print: ([dict(accession="E-MTAB-1")], 1))
    monkeypatch.setattr(M, "listing", lambda text: [("genes.tsv.gz", "2026-01-01 00:00", 100)])
    monkeypatch.setattr(M.F, "file_kind", lambda name, size: "list")
    monkeypatch.setattr(M.F, "holding", lambda files: ("lists",))
    fetcher = _a_list_store(monkeypatch, M, CE)
    real = _stopped_at(monkeypatch, CE, "studies.jsonl")
    with pytest.raises(SystemExit):
        M.fetch(fetcher, "2026-12-01", log=lambda *a: None)
    monkeypatch.setattr(CE, "append", real)
    M.fetch(fetcher, "2026-12-01", log=lambda *a: None)
    M.read(fetcher.store)
    assert len(CE.read_rows(M.rec("fetches.jsonl"))) == 2  # the stopped run's row stays where it was written
    assert [r["list"] for r in CE.read_rows(M.rec("lists.jsonl"))] == ["E-MTAB-1/genes.tsv.gz@6"]
    assert "1 row of an attempt no series row names" in capsys.readouterr().err


def _geneslator(monkeypatch, n=1):
    import requests
    from idtrack_reproducibility.experiments.tools import geneslator as M
    monkeypatch.setattr(M, "PAUSE", 0)

    def get(url, **kw):
        _up()
        r = _Response(BODY, 200, {"Content-Length": str(len(BODY))})
        r.reason = "OK"
        return r

    monkeypatch.setattr(requests, "get", get)
    name = f"x{n}.sqlite"
    return _Store(os.path.join(M.folder(), name), lambda: M.fetch(name), os.path.join(M.folder(), "index.jsonl"))


@pytest.mark.parametrize("cut", [False, True], ids=["whole", "after_a_cut_row"])
def test_geneslator_records_a_file_without_its_row_and_reads_past_a_cut_row(data_root, monkeypatch, capsys, cut):
    """Geneslator's store: a file under its name without its row is recorded from its bytes (size, sha256, md5, its
    time) and not asked again; a row cut short stays a line of its own, the next row is whole, and the reader counts
    the cut line."""
    import hashlib
    s = _geneslator(monkeypatch)
    if cut:
        s.fetch()
        with open(s.index, "ab") as fh:
            fh.write(b'{"url": "https://example.org/cut", "fi')  # a row cut short
        s = _geneslator(monkeypatch, 2)
    before = _stored(s.dest)
    _no_network(monkeypatch)
    row = s.fetch()  # neither asks nor stops
    after = os.stat(s.dest)
    assert (after.st_mtime_ns, after.st_ino) == (before.st_mtime_ns, before.st_ino)
    assert row["sha256"] == hashlib.sha256(b"the stored response").hexdigest() and row["http_status"] == 200
    assert row["md5"] == hashlib.md5(b"the stored response").hexdigest() and row["asked_at"].startswith("2001-09-09")
    lines = open(s.index).read().splitlines()
    s.fetch()
    assert open(s.index).read().splitlines() == lines
    if cut:
        assert '{"url": "https://example.org/cut", "fi' in lines
        assert "1 line cut short" in capsys.readouterr().err


def test_the_survey_store_reads_past_a_cut_index_row(data_root, capsys):
    from idtrack_reproducibility.experiments.survey import store as S
    st = S.Store()
    st.put(dict(request_id="r1", endpoint="GSE1/a.txt", http_status=200, error=None), b"abc", "txt", {})
    with open(st.index_path, "ab") as fh:
        fh.write(b'{"request_id": "r2", "endp')
    again = S.Store()
    assert again.has("GSE1/a.txt")
    again.put(dict(request_id="r3", endpoint="GSE1/b.txt", http_status=200, error=None), b"def", "txt", {})
    third = S.Store()
    assert third.has("GSE1/a.txt") and third.has("GSE1/b.txt")
    assert "1 line cut short" in capsys.readouterr().err


def _records(ids):
    return [{"id": x, "release": "100", "possible_replacement": [{"stable_id": "B" + x[1:]}] if x.startswith("A") else []}
            for x in ids]


def test_the_rest_records_are_written_once_and_never_replaced(data_root, monkeypatch):
    import json

    from idtrack_reproducibility.families.astar import fetch_rest as AR
    from idtrack_reproducibility.harness import fetch_rest as HR
    from idtrack_reproducibility.harness import harness_lib as H

    monkeypatch.setattr(HR.time, "sleep", lambda s: None)
    monkeypatch.setattr(AR.time, "sleep", lambda s: None)
    asked = []

    def post(batch):
        asked.append(list(batch))
        return _records(batch)

    # the harness's sample: the records of the ids and of their chains, written once
    path = HR.fetch("sus_scrofa", ["A1", "C2"], cur=set(), release=115, ask=post)
    rec = json.load(open(path))
    assert sorted(rec) == ["A1", "B1", "C2"] and asked == [["A1", "C2"], ["B1"]]
    src = open(os.path.join(H.truth_dir("sus_scrofa"), "SOURCES.tsv")).read()
    assert "rest/archive_harness.json" in src
    before = open(path, "rb").read()
    # held whole: nothing asked
    assert HR.fetch("sus_scrofa", ["A1"], cur=set(), release=115, ask=post) == path and len(asked) == 2
    # an id the file lacks: the command stops before asking, the file as it was
    with pytest.raises(rawfile.Taken, match="lacks 1 of the 2"):
        HR.fetch("sus_scrofa", ["A1", "D3"], cur=set(), release=115, ask=post)
    assert len(asked) == 2 and open(path, "rb").read() == before

    # A*'s records; a request that fails is kept with its error and nothing is written
    def down(where, payload=None):
        raise RuntimeError("503 b'unavailable'")

    with pytest.raises(SystemExit, match="kept as"):
        AR.fetch("mus_musculus", {"A7"}, ask=down)
    d = os.path.join(H.truth_dir("mus_musculus"), "rest")
    assert sorted(os.listdir(d)) == ["archive_astar.json.failed"]
    assert "503" in open(os.path.join(d, "archive_astar.json.failed")).read()
    with pytest.raises(SystemExit):
        AR.fetch("mus_musculus", {"A7"}, ask=down)
    assert sorted(os.listdir(d)) == ["archive_astar.json.failed", "archive_astar.json.failed.2"]

    def call(where, payload=None):
        return {"releases": [116]} if where == "/info/data" else _records(payload["id"])

    p = AR.fetch("mus_musculus", {"A7", "C8"}, ask=call)
    rec = json.load(open(p))
    assert sorted(rec) == ["A7", "B7", "C8", "_meta"] and rec["_meta"]["releases"] == [[116]]
    with pytest.raises(rawfile.Taken):
        AR.fetch("mus_musculus", {"A9"}, ask=call)
    assert json.load(open(p)) == rec


def test_the_harness_rest_record_of_a_target_joins_the_store_beside_the_one_of_115(data_root, monkeypatch):
    """The record of the sample drawn at a target is named by that release; the record of 115, stored under the name it
    was written with, stays as it is, and the check reads the record of its target."""
    import json

    from idtrack_reproducibility.harness import check_truth as CT
    from idtrack_reproducibility.harness import fetch_rest as HR
    from idtrack_reproducibility.harness import harness_lib as H

    monkeypatch.setattr(HR.time, "sleep", lambda s: None)
    rd = os.path.join(H.truth_dir("sus_scrofa"), "rest")
    os.makedirs(rd)
    stored = os.path.join(rd, "archive_harness.json")  # the sample drawn at 115, as the store holds it
    with open(stored, "w") as fh:
        json.dump({"A1": {"id": "A1"}}, fh)
    before = open(stored, "rb").read()
    asked = []

    def post(batch):
        asked.append(list(batch))
        return _records(batch)

    path = HR.fetch("sus_scrofa", ["A1", "C2"], cur=set(), release=116, ask=post)
    assert os.path.basename(path) == "archive_harness_116.json" and asked == [["A1", "C2"], ["B1"]]
    assert open(stored, "rb").read() == before  # the record of 115 stays
    assert HR.fetch("sus_scrofa", ["A1"], cur=set(), release=115, ask=post) == stored and len(asked) == 2
    assert sorted(CT.records("sus_scrofa", 116)) == ["A1", "B1", "C2"]
    assert sorted(CT.records("sus_scrofa", 115)) == ["A1"]
