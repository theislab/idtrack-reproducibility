"""The fold of the development data (the plan's sealed half): every unit belongs to the open or the sealed half by a
salted hash fixed before any accuracy was read. This experiment's unit is the committee identifier, written as the
committee writes it (`HGNC:5`, `MGI:102487`). Until the freeze, IDTrack's accuracy is computed and read on the open
half only; the instrument's own controls, which use no answer of IDTrack, use both halves."""
import hashlib

SALT = "idtrack-fold-2026-11-30:"


def fold(unit):
    """`sealed` or `open` of a unit (an empty unit, a row with no committee identifier, is `none`)."""
    if not unit:
        return "none"
    return "sealed" if int(hashlib.sha256((SALT + unit).encode()).hexdigest()[:8], 16) % 2 == 1 else "open"
