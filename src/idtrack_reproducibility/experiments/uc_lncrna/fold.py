"""The fold of the development data: every unit belongs to the open or the sealed half by a salted hash fixed before
any accuracy was read. This experiment's unit is the paper (`PMID:<n>`). Until the freeze, IDTrack's accuracy is
computed and read on the open half only; the sealed half's inputs are stored and not read."""
import hashlib

SALT = "idtrack-fold-2026-11-30:"


def fold(unit):
    """`sealed` or `open` of a unit (an empty unit is `none`)."""
    if not unit:
        return "none"
    return "sealed" if int(hashlib.sha256((SALT + unit).encode()).hexdigest()[:8], 16) % 2 == 1 else "open"
