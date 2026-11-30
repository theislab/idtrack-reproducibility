"""Cell barcodes and molecular identifiers: correction against the vendor's barcode list, and their integer codes.

The rule (docs/experiments/recount.md, "Barcodes"), the one the vendor's counting software of 2018 (Cell Ranger 3)
applied and STARsolo reproduces as `1MM_multi_Nbase_pseudocounts`:

- a barcode on the list is kept as read;
- a barcode not on the list is corrected to a barcode of the list one substitution away when the posterior of the
  best such barcode is at least `CONFIDENCE` (0.975): each candidate's weight is its prior, the number of reads whose
  barcode matched it exactly plus one, times the probability that the base at the substituted position was misread,
  10^(-q/10) from its quality q (an `N` is a certain misread); the posterior is the weight over the sum of the weights;
- otherwise the read has no cell barcode and is not counted.

A molecular identifier that holds an `N` is not counted. None of this reads an annotation: the molecules are the same
under every release.

Codes: a barcode is its index in the sorted list (int32), a molecular identifier of up to 15 bases its 2-bit code
(A=0, C=1, G=2, T=3, first base most significant), so that a molecule is one int64 (`molecule_key`).
"""
import gzip

import numpy as np

CONFIDENCE = 0.975
BASES = "ACGT"
_CODE = {b: i for i, b in enumerate(BASES)}
UMI_BITS = 30  # up to 15 bases


def read_list(path):
    """The vendor's barcode list (one barcode per line, gzipped or plain), sorted."""
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        out = sorted({line.strip().split("-")[0] for line in fh if line.strip() and not line.startswith("#")})
    return out


def umi_code(umi):
    """The 2-bit code of a molecular identifier, or -1 if it holds a base other than A, C, G, T."""
    v = 0
    for c in umi:
        x = _CODE.get(c)
        if x is None:
            return -1
        v = (v << 2) | x
    return v


def umi_text(code, length):
    out = []
    for _ in range(length):
        out.append(BASES[code & 3])
        code >>= 2
    return "".join(reversed(out))


def molecule_key(cb_index, umi):
    return (np.asarray(cb_index, dtype=np.int64) << UMI_BITS) | np.asarray(umi, dtype=np.int64)


def split_key(key):
    key = np.asarray(key, dtype=np.int64)
    return (key >> UMI_BITS).astype(np.int32), (key & ((1 << UMI_BITS) - 1)).astype(np.int64)


class Corrector:
    """Barcode correction against a list, with priors from the exact matches counted beforehand (`count`)."""

    def __init__(self, barcodes):
        self.barcodes = list(barcodes)
        self.index = {b: i for i, b in enumerate(self.barcodes)}
        self.exact = np.zeros(len(self.barcodes), dtype=np.int64)
        self._cands = {}

    def count(self, barcode):
        i = self.index.get(barcode)
        if i is not None:
            self.exact[i] += 1

    def candidates(self, barcode):
        """(position, index) of every barcode of the list one substitution away (cached per barcode)."""
        c = self._cands.get(barcode)
        if c is None:
            c = []
            for p, base in enumerate(barcode):
                head, tail = barcode[:p], barcode[p + 1:]
                for alt in BASES:
                    if alt != base:
                        i = self.index.get(head + alt + tail)
                        if i is not None:
                            c.append((p, i))
            if len(self._cands) < 5_000_000:
                self._cands[barcode] = c
        return c

    def correct(self, barcode, quality, offset=33):
        """The index of the barcode in the list (as read or corrected), or -1; and how: `exact`, `corrected`, `none`."""
        i = self.index.get(barcode)
        if i is not None:
            return i, "exact"
        cands = self.candidates(barcode)
        if not cands:
            return -1, "none"
        weights = []
        for p, j in cands:
            q = ord(quality[p]) - offset
            err = 1.0 if barcode[p] == "N" else 10.0 ** (-q / 10.0)
            weights.append((self.exact[j] + 1) * err)
        total = sum(weights)
        k = max(range(len(weights)), key=weights.__getitem__)
        if total > 0 and weights[k] / total >= CONFIDENCE:
            return cands[k][1], "corrected"
        return -1, "none"


def main(argv=None):
    """Add every chemistry's barcode list from an installed copy of the vendor's counting software to the store."""
    import argparse
    from idtrack_reproducibility.experiments.recount import run as RN
    ap = argparse.ArgumentParser(prog="python -m idtrack_reproducibility.experiments.recount.barcodes")
    ap.add_argument("--cellranger", required=True, help="the vendor's installed counting software (its folder)")
    RN.barcodes_from(ap.parse_args(argv).cellranger)


if __name__ == "__main__":
    main()
