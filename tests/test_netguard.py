"""The guard that runs a step with the network closed (`netguard.py`; `idtrack-repro experiments misses`): each test
runs a module under the guard in its own process, so that the guard is installed in no test's process. The tests
need no more than the standard library: `python tests/test_netguard.py` runs them with any Python, without pytest."""
import os
import subprocess
import sys
import tempfile
from pathlib import Path

SRC = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "src")


def _guarded(tmp_path, module, *args, misses=None):
    """Run `module` (a file of tmp_path/mods) under the guard with this Python."""
    env = dict(os.environ, PYTHONPATH=os.pathsep.join([str(tmp_path / "mods"), SRC]))
    if misses:
        env["IDTRACK_REPRO_MISSES"] = str(misses)
    return subprocess.run([sys.executable, "-m", "idtrack_reproducibility.netguard", module, *args], env=env,
                          capture_output=True, text=True, timeout=120)


_PROBE = '''import socket, sys, time, urllib.request
t = time.monotonic()
try:
    urllib.request.urlopen("https://example.org/a?b=1", timeout=5)
except OSError as e:
    print("refused:", e)
try:
    socket.create_connection(("example.org", 21), timeout=5)
except OSError as e:
    print("refused:", e)
time.sleep(60)
try:
    open(sys.argv[1], "a").write("through the link")
except PermissionError as e:
    print("refused:", e)
open(sys.argv[2], "w").write("a new file")
print("the wait ended at once:", time.monotonic() - t < 30)
'''


def test_the_network_guard_records_and_refuses_requests_waits_and_writes_through_links(tmp_path):
    mods = tmp_path / "mods"
    mods.mkdir()
    (mods / "probe_net.py").write_text(_PROBE)
    store = tmp_path / "store.tsv"
    store.write_text("stored\n")
    link = tmp_path / "link.tsv"
    link.symlink_to(store)
    misses = tmp_path / "misses.tsv"
    r = _guarded(tmp_path, "probe_net", str(link), str(tmp_path / "new.tsv"), misses=misses)
    assert r.returncode == 0, r.stderr
    assert r.stdout.count("refused:") == 3 and "the wait ended at once: True" in r.stdout  # 60 s asked
    rows = [x.split("\t") for x in misses.read_text().splitlines()]
    assert rows == [["request", "GET https://example.org/a?b=1", "probe_net"],
                    ["connect", "example.org:21", "probe_net"], ["write", str(link), "probe_net"]]
    assert store.read_text() == "stored\n" and (tmp_path / "new.tsv").read_text() == "a new file"


_HELD = '''import io, os, pathlib, socket, sys, time
folder = pathlib.Path(sys.argv[1])


class Holder:  # each replacement held as a class attribute and called through an instance, as pathlib's accessor
    open = io.open  # holds `io.open` on Python 3.10
    os_open = os.open
    connect = socket.create_connection
    sleep = time.sleep


h = Holder()
with h.open(str(folder / "a.txt"), "w") as fh:
    fh.write("written")
with h.open(str(folder / "a.txt")) as fh:
    print("read:", fh.read())
os.close(h.os_open(str(folder / "b.txt"), os.O_WRONLY | os.O_CREAT))
try:
    h.connect(("example.org", 21), timeout=5)
except OSError as e:
    print("refused:", e)
t = time.monotonic()
h.sleep(60)
print("the wait ended at once:", time.monotonic() - t < 30)
(folder / "c.txt").write_text("through pathlib")
print("pathlib:", (folder / "c.txt").read_text())
try:
    (folder / "link.txt").write_text("through the link")
except PermissionError as e:
    print("refused:", e)
'''


def test_the_guards_replacements_are_not_bound_as_methods_where_a_class_holds_them(tmp_path):
    mods = tmp_path / "mods"
    mods.mkdir()
    (mods / "probe_held.py").write_text(_HELD)
    (tmp_path / "store.txt").write_text("stored")
    (tmp_path / "link.txt").symlink_to(tmp_path / "store.txt")
    misses = tmp_path / "misses.tsv"
    r = _guarded(tmp_path, "probe_held", str(tmp_path), misses=misses)
    assert r.returncode == 0, r.stderr
    assert "read: written" in r.stdout and "pathlib: through pathlib" in r.stdout and r.stdout.count("refused:") == 2
    assert "the wait ended at once: True" in r.stdout
    assert (tmp_path / "b.txt").exists() and (tmp_path / "store.txt").read_text() == "stored"
    assert [x.split("\t")[0] for x in misses.read_text().splitlines()] == ["connect", "write"]


if __name__ == "__main__":
    for name, test in sorted(globals().items()):
        if name.startswith("test_"):
            with tempfile.TemporaryDirectory() as d:
                test(Path(d))
            print("passed:", name)
