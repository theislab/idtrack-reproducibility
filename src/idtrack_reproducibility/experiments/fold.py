"""The fold of the development data, one for every experiment: each unit belongs to the open or the sealed half by a
salted hash fixed before any accuracy was read. A unit is sealed when the first eight hexadecimal digits of SHA-256 of
`SALT + unit` give an odd number, else open. Until the package is frozen, IDTrack's accuracy is computed and read on
the open half only; the instruments' own checks, which use no answer of IDTrack, use both halves. What a unit is
(a lineage's smallest gene id, a committee identifier, a gene id of an earlier table) is each experiment's, stated in
its document."""
import hashlib

SALT = "idtrack-fold-2026-11-30:"


def fold(unit, salt=SALT):
    """`sealed` or `open` of a unit."""
    return "sealed" if int(hashlib.sha256((salt + unit).encode()).hexdigest()[:8], 16) % 2 == 1 else "open"


def fold_or_none(unit):
    """`fold(unit)`, or `none` for a row without a unit (an empty one)."""
    return fold(unit) if unit else "none"
