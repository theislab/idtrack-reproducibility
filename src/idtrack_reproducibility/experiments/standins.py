"""The stand-ins of the exercise `standin` (experiments/exercise.py, docs/fold.md): for each experiment, the files of
IDTrack's answers that its summaries read, written from a route of the experiment's own that asks no package, in
IDTrack's formats and under the label `standin`. Each writer takes an `exercise.Standin` and writes with `ctx.dst`; it
leaves an answer empty where `ctx.empty(unit)` holds (the second run: units sealed as drawn)."""
from idtrack_reproducibility.experiments import exercise as EX


def _register(name):
    def put(fn):
        EX.EXERCISES[name].standin = fn
        return fn
    return put
