"""IDTrack imported by a step, and the check that it is the IDTrack the run's label names.

A run names its outputs by one label: the version of IDTrack installed in the `idtrack` environment
(`experiments/spine.py`, `label`). A step that imports IDTrack from a checkout (`[experiments] idtrack_source`, passed
as `--idtrack-path` or `--clone`) gives the answers of that checkout, so the label names them only where the checkout
is the installed IDTrack's code. `import_idtrack` imports IDTrack (the checkout first on the path, when one is given),
reads the commit of what was imported, and compares it with the commit of the IDTrack installed in the environment of
the Python that runs the step, which every such step runs in the `idtrack` environment:

- **the installed commit** is pip's record of the installation (`direct_url.json`, PEP 610): the commit it names for an
  installation from git (as `pip install -e ".[idtrack]"` installs the tag of this repository's version), or the
  commit checked out in the folder of an editable installation. An installation that records no commit (a wheel from an
  index, a folder installed without git) cannot be checked, and the step stops;
- **the imported commit** is the installed commit where the imported code is the installed distribution's, else the
  commit checked out in the git work tree whose root holds the imported package (`git rev-parse HEAD`). A package
  folder that differs from that commit (a tracked file changed, a file not tracked) is no commit's code, and the step
  stops.

Where the commits differ, the step stops and says which. Otherwise it returns the module with a record of what it
imported (`label`, `version`: the installed version, which is that commit's; `commit`; `imported_from`: the folder of
the package imported), which the step writes into the meta it already writes. Nothing here imports more than the
standard library, so that a step running IDTrack's own environment only can use it.
"""
import json
import os
import subprocess
import sys
import urllib.parse
import urllib.request
from importlib import metadata


def git_state(root):
    """(the commit checked out, whether the package's folder differs from it) of the git work tree whose root is
    `root`; None where `root` is not the root of a work tree (a folder inside another project's work tree is not taken
    for it). The package's folder `idtrack/` differs where a tracked file is changed or a file git does not ignore is
    not tracked: such code is no commit's. Changes outside it (documents, tools) are not code that answers."""
    try:
        r = subprocess.run(["git", "-C", root, "rev-parse", "--show-toplevel", "HEAD"], capture_output=True,
                           text=True)
    except OSError:
        return None
    lines = r.stdout.split()
    if r.returncode or len(lines) != 2 or os.path.realpath(lines[0]) != os.path.realpath(root):
        return None
    s = subprocess.run(["git", "-C", root, "status", "--porcelain", "--", "idtrack"], capture_output=True, text=True)
    return lines[1], bool(s.returncode or s.stdout.strip())


def installed(exclude=""):
    """(version, commit, folder of the package) of the IDTrack installed in this Python's environment, from pip's
    record; a folder put on the path for the import (`exclude`) is not searched for it."""
    skip = os.path.realpath(exclude) if exclude else None
    path = [p for p in sys.path if os.path.realpath(p or os.getcwd()) != skip]
    dist = next(iter(metadata.distributions(name="idtrack", path=path)), None)
    if dist is None:
        raise SystemExit("no IDTrack is installed in the environment of this step's Python, so the IDTrack the run's "
                         "label names cannot be known: install it (`pip install -e \".[idtrack]\"`)")
    folder = os.path.dirname(os.path.realpath(str(dist.locate_file("idtrack/__init__.py"))))
    direct = json.loads(dist.read_text("direct_url.json") or "{}")
    commit = direct.get("vcs_info", {}).get("commit_id")
    url = direct.get("url", "")
    if not commit and direct.get("dir_info", {}).get("editable") and url.startswith("file:"):
        source = urllib.request.url2pathname(urllib.parse.urlparse(url).path)
        state = git_state(source)
        if state and state[1]:
            raise SystemExit(f"the IDTrack installed in this environment (editable, from {source}) differs from its "
                             "commit: no commit names the code that answers")
        commit, folder = (state[0] if state else None), os.path.realpath(os.path.join(source, "idtrack"))
    if not commit:
        raise SystemExit(f"the IDTrack installed in this environment (version {dist.version}) records no commit "
                         "(pip's direct_url.json names none), so a checkout cannot be checked against it: install "
                         "IDTrack from git (`pip install -e \".[idtrack]\"` installs the tag of this repository's "
                         "version)")
    return str(dist.version), commit, folder


def import_idtrack(checkout="", label=""):
    """IDTrack imported (from `checkout` where one is given, put first on the path) and the record of what was
    imported; the step stops where its commit is not the installed IDTrack's (module docstring)."""
    if checkout:
        sys.path.insert(0, os.path.abspath(checkout))
    import idtrack

    version, want, installed_folder = installed(exclude=checkout)
    folder = os.path.dirname(os.path.realpath(idtrack.__file__))
    if folder == installed_folder:
        commit = want
    else:
        state = git_state(os.path.dirname(folder))
        if state is None:
            raise SystemExit(f"the IDTrack imported from {folder} is neither the installed one nor in a git work "
                             "tree: its commit cannot be known")
        if state[1]:
            raise SystemExit(f"the IDTrack imported from {folder} differs from the commit checked out there: no "
                             "commit names the code that answers")
        commit = state[0]
    if commit != want:
        raise SystemExit(f"the IDTrack imported from {folder} is at commit {commit}, but the IDTrack installed in "
                         f"this environment (version {version}; the run's label {label or 'not given'}) is at {want}: "
                         f"check out {want} in the checkout ([experiments] idtrack_source), or install IDTrack at "
                         f"{commit}")
    record = dict(label=label, version=version, commit=commit, imported_from=folder)
    print("IDTrack imported:", json.dumps(record), flush=True)
    return idtrack, record
