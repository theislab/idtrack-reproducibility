"""The codebook's closed codes (`codes.tsv`) and the check of a reading against them (docs/experiments/practice.md,
"The codebook").

    python -m idtrack_reproducibility.experiments.practice.codes check <readings/reader_<r>.jsonl>

A code `other` is written `other: <words>`. An eligible reading must carry every item; a reading that is not eligible
carries the eligibility, its quote and notes only. The check prints every fault and exits 1 when there is one.
"""
import csv
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CODEBOOK = os.path.join(HERE, "codebook.md")
CODES = os.path.join(HERE, "codes.tsv")
ELIGIBLE = ("public_only", "own_and_public")
REQUIRED = ("pmcid", "reader", "codebook_sha256", "read_at", "minutes", "eligibility", "eligibility_quote")
ELIGIBLE_REQUIRED = ("organisms", "cross_species", "n_datasets", "datasets", "match", "match_quote", "match_implied",
                     "match_confidence", "code_link", "code_match", "release_stated", "releases", "release_quote",
                     "unshared", "unshared_quote", "updater", "loss_reported", "cannot_tell")


def load_codes(path=CODES):
    with open(path) as fh:
        return {r["item"]: (r["kind"], tuple(r["codes"].split(","))) for r in csv.DictReader(fh, delimiter="\t")}


def codebook_sha256(path=CODEBOOK):
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def base(code):
    """`other: words` -> `other`."""
    return code.split(":", 1)[0].strip() if isinstance(code, str) else code


def faults(reading, codes=None):
    codes = codes or load_codes()
    out = []
    for k in REQUIRED:
        if k not in reading:
            out.append(f"missing {k}")
    if reading.get("eligibility") is None:
        return out

    def check(item, value):
        kind, allowed = codes[item]
        values = value if isinstance(value, list) else [value]
        if kind == "one" and isinstance(value, list):
            out.append(f"{item}: one code expected, got a list")
        if kind == "list" and not values:
            out.append(f"{item}: empty")
        for v in values:
            b = base(v)
            if b not in allowed:
                out.append(f"{item}: {v!r} is not a code ({', '.join(allowed)})")
            elif b == "other" and not (isinstance(v, str) and ":" in v and v.split(":", 1)[1].strip()):
                out.append(f"{item}: 'other' must be written out ('other: <words>')")

    check("eligibility", reading["eligibility"])
    if base(reading["eligibility"]) not in ELIGIBLE:
        return out
    for k in ELIGIBLE_REQUIRED:
        if k not in reading:
            out.append(f"missing {k}")
    for item in ("cross_species", "match", "match_implied", "match_confidence", "code_match", "release_stated",
                 "unshared", "loss_reported"):
        if item in reading:
            check(item, reading[item])
    for d in reading.get("datasets") or []:
        if "from" not in d or "accession" not in d:
            out.append(f"dataset without accession or from: {d}")
        else:
            check("from", d["from"])
    quoted = {"match": "match_quote", "release_stated": "release_quote", "unshared": "unshared_quote",
              "loss_reported": "loss_quote"}
    for item, q in quoted.items():
        v = reading.get(item)
        vs = v if isinstance(v, list) else [v]
        if any(base(x) not in ("not_stated", "none", "not_applicable") for x in vs) and not reading.get(q):
            out.append(f"{item} is {v!r} without {q}")
    return out


def main(argv=None):
    argv = argv if argv is not None else sys.argv[1:]
    if len(argv) != 2 or argv[0] != "check":
        print(__doc__)
        return 2
    codes, bad = load_codes(), 0
    with open(argv[1]) as fh:
        for n, raw in enumerate(fh, 1):
            if not raw.strip():
                continue
            r = json.loads(raw)
            for f in faults(r, codes):
                bad += 1
                print(f"line {n} {r.get('pmcid')}: {f}")
    print(f"{bad} faults")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
