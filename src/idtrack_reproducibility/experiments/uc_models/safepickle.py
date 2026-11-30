"""Read a pickle of plain data without running its code: containers, numpy arrays and inert stand-ins for any other class
(GEARS's gene lists and Geneformer's dictionaries are pickles; nothing of them is executed)."""
import collections
import importlib
import pickle


class Stub:
    def __init__(self, *a, **k):
        self._args = a

    def __setstate__(self, state):
        self.__dict__.update(state if isinstance(state, dict) else {"_state": state})


ALLOWED = {("collections", "OrderedDict"): collections.OrderedDict,
           ("collections", "defaultdict"): collections.defaultdict, ("builtins", "set"): set,
           ("builtins", "frozenset"): frozenset, ("builtins", "dict"): dict, ("builtins", "list"): list,
           ("builtins", "tuple"): tuple, ("builtins", "bytearray"): bytearray, ("builtins", "slice"): slice,
           ("builtins", "complex"): complex, ("builtins", "object"): object}
NUMPY_NAMES = ("_reconstruct", "scalar", "ndarray", "dtype", "_frombuffer")


def _reconstructor(cls, base, state):
    return cls.__new__(cls) if isinstance(cls, type) else Stub()


class SafeUnpickler(pickle.Unpickler):
    def find_class(self, module, name):
        if (module, name) == ("copyreg", "_reconstructor"):
            return _reconstructor
        if (module, name) in ALLOWED:
            return ALLOWED[(module, name)]
        if module.split(".")[0] == "numpy":
            if name in NUMPY_NAMES:
                for mod in (module.replace("numpy.core", "numpy._core"), "numpy._core.multiarray", "numpy"):
                    try:
                        return getattr(importlib.import_module(mod), name)
                    except (ImportError, AttributeError):
                        continue
            raise pickle.UnpicklingError(f"refused numpy global {module}.{name}")
        return type(name, (Stub,), {"_module": module})


def load(path):
    with open(path, "rb") as fh:
        return SafeUnpickler(fh).load()
