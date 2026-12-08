"""Run a module with the network closed, recording what it would have asked (`python -m idtrack_reproducibility.netguard
<module> <args...>`; `idtrack-repro experiments misses` runs each fetching step so).

Within the process:

- every HTTP request (`http.client`, and through it `urllib`, `requests` and `urllib3`) is recorded with its method
  and address and refused (`OSError`) before a connection is opened; any other connection of a network socket (FTP
  and other clients) is recorded with its host and port and refused;
- a subprocess (curl, R) gets a proxy that answers nothing, so that its requests fail too (they are not recorded: the
  step stops, and the listing says it failed);
- `time.sleep` returns at once, so that a step's waits between attempts end at once;
- a file opened for writing at a path that is a symbolic link is refused and recorded: the scratch root a step runs
  in is a link farm of a store, and a write through a link would reach the store.

Each record is one line of `$IDTRACK_REPRO_MISSES` (kind, what, the module; kinds `request`, `connect`, `write`),
or of standard error when the variable is unset. The guard is imported by no step, so it is part of no stamp.
"""
import builtins
import functools
import http.client
import io
import os
import runpy
import socket
import subprocess
import sys
import time

DEAD_PROXY = "http://127.0.0.1:9"  # the discard port: a proxy that answers nothing
PROXIES = ("http_proxy", "https_proxy", "ftp_proxy", "all_proxy", "HTTP_PROXY", "HTTPS_PROXY", "FTP_PROXY",
           "ALL_PROXY")
WRITING = ("w", "a", "x", "+")
RECORD = "IDTRACK_REPRO_MISSES"  # the variable that names the file of the records


def record(kind, what, module):
    line = f"{kind}\t{' '.join(str(what).split())}\t{module}\n"
    path = os.environ.get(RECORD)
    if path:
        with _open(path, "a") as fh:
            fh.write(line)
    else:
        sys.stderr.write("netguard: " + line)


_open = builtins.open
_os_open = os.open


class _Function:
    """What the guard puts in the place of a function of the standard library (`open`, `io.open`, `os.open`,
    `socket.create_connection`, `time.sleep`): called as that function, and never bound as a method where a class
    holds it as an attribute, as a plain function would be (pathlib's accessor holds `io.open` so on Python 3.10, and
    calls it through an instance)."""

    def __init__(self, replaced, call):
        functools.update_wrapper(self, replaced)
        self._call = call

    def __call__(self, *a, **kw):
        return self._call(*a, **kw)


def install(module):
    """Close the network, the waits and the writes through links of this process (module docstring)."""

    def putrequest(self, method, url, *a, **kw):
        scheme = "https" if "HTTPS" in type(self).__name__ or self.port == 443 else "http"
        address = url if "://" in url else f"{scheme}://{self.host}{'' if self.port in (80, 443) else f':{self.port}'}{url}"
        record("request", f"{method} {address}", module)
        raise OSError(f"offline (netguard): {method} {address}")

    connect = socket.socket.connect

    def guarded_connect(self, address):
        if self.family in (socket.AF_INET, socket.AF_INET6):
            record("connect", f"{address[0]}:{address[1]}", module)
            raise OSError(f"offline (netguard): {address[0]}:{address[1]}")
        return connect(self, address)

    def create_connection(address, *a, **kw):  # before the name is resolved: the host as asked, no lookup
        record("connect", f"{address[0]}:{address[1]}", module)
        raise OSError(f"offline (netguard): {address[0]}:{address[1]}")

    def guarded_open(file, mode="r", *a, **kw):
        if isinstance(file, (str, bytes, os.PathLike)) and any(c in mode for c in WRITING) and os.path.islink(file):
            record("write", os.fspath(file), module)
            raise PermissionError(f"a write through a symbolic link refused (netguard): {os.fspath(file)}")
        return _open(file, mode, *a, **kw)

    def guarded_os_open(path, flags, *a, **kw):
        if flags & (os.O_WRONLY | os.O_RDWR | os.O_APPEND | os.O_TRUNC) and os.path.islink(path):
            record("write", os.fspath(path), module)
            raise PermissionError(f"a write through a symbolic link refused (netguard): {os.fspath(path)}")
        return _os_open(path, flags, *a, **kw)

    popen_init = subprocess.Popen.__init__

    def guarded_popen(self, *a, env=None, **kw):
        env = dict(os.environ if env is None else env)
        env.update({k: DEAD_PROXY for k in PROXIES})
        env.pop("no_proxy", None)
        env.pop("NO_PROXY", None)
        popen_init(self, *a, env=env, **kw)

    http.client.HTTPConnection.putrequest = putrequest
    socket.socket.connect = guarded_connect
    socket.create_connection = _Function(socket.create_connection, create_connection)
    builtins.open = io.open = _Function(_open, guarded_open)
    os.open = _Function(_os_open, guarded_os_open)
    subprocess.Popen.__init__ = guarded_popen
    time.sleep = _Function(time.sleep, lambda seconds: None)


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv:
        raise SystemExit("usage: python -m idtrack_reproducibility.netguard <module> [arguments]")
    module = argv[0]
    install(module)
    sys.argv = argv
    runpy.run_module(module, run_name="__main__", alter_sys=True)


if __name__ == "__main__":
    main()
