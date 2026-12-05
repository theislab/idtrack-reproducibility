"""The stand-ins of the exercise `standin` (experiments/exercise.py, docs/fold.md): for each experiment that asks
IDTrack, the files of IDTrack's answers that its summaries read, written from a route of the experiment's own that
asks no package, in IDTrack's formats and under the label `standin`, one module per experiment. Each writer takes an
`exercise.Standin`, reads the exercise's data root (`ctx.path`), writes with `ctx.dst` and leaves an answer empty
where `ctx.empty(unit)` holds (the second run: units sealed as drawn); `register` sets it as its experiment's."""
import importlib
import json
import pkgutil

from idtrack_reproducibility.experiments import exercise as EX


def register(name):
    def put(fn):
        EX.EXERCISES[name].standin = fn
        return fn
    return put


def write_json(path, **kw):
    """A stand-in's record beside an answer file: what it is made of, with the label."""
    with open(path, "w") as fh:
        json.dump(dict(kw, label=EX.LABEL), fh, indent=1, sort_keys=True)


for _m in pkgutil.iter_modules(__path__):
    importlib.import_module(f"{__name__}.{_m.name}")
