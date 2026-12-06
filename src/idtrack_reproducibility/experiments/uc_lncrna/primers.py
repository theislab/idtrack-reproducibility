"""The genes the papers' primers measure: each primer pair matched exactly to the target release's transcript
sequences.

Usage: python -m idtrack_reproducibility.experiments.uc_lncrna.primers [--half open] [--force]

Reads `tables/primers.tsv` and the stored transcript sequences of the target release (`raw/ensembl/release-<target>/`:
the cDNA and the non-coding RNA files, every transcript of every gene) and writes `tables/primer_genes.tsv`: per primer
pair (`unit`, `label`, `label_kind`, `forward`, `reverse`) the genes it measures (`genes`, `|`-joined, versionless),
the class (`CLASSES`), the transcripts and the amplicon's length (shortest). The exact occurrences of every primer
string are kept in `tables/primer_hits.tsv.gz` (rebuildable: the search is the step's only slow part), and read again
by a rerun where they hold every string; `--force` searches again (its steps declare it: the spine adds it where the
outputs are not the present code's, so a hits file of other transcript files or of another search is never read).

**The rule** (fixed before reading any answer): a pair measures a gene when one of the gene's transcripts holds the
forward primer and, downstream on the same transcript, the reverse primer's reverse complement, with the amplicon at
most `MAX_AMPLICON` bases long. Exact matches only, every base of both primers. A
pair that no transcript holds whole is classed by what each primer alone matches. The sequence and the transcript's
gene come from Ensembl's FASTA headers, not from any name.

- `pair`: one or more genes hold an amplicon with the primers in the order the paper writes them (forward on the
  transcript, the reverse primer's reverse complement downstream; `genes`: all of them; several genes is a tie, e.g.
  a read-through transcript and its parts, or identical paralogous copies);
- `pair_swapped`: no gene holds the pair in that order, and one or more hold it in the other (the reverse primer on
  the transcript): the primers written in the other order, or a transcript of the other strand at the same place
  (an antisense partner), which the pair alone cannot tell apart; not a truth;
- `one_primer`: no amplicon, and the transcripts that hold either primer belong to these genes;
- `none`: neither primer lies in any transcript of the target release (designed on a transcript model that changed, on
  intronic or intergenic sequence, or misprinted).
"""
import argparse
import csv
import gzip
import re
import sys

import numpy as np

from idtrack_reproducibility.experiments.uc_lncrna import paths as P

MAX_AMPLICON = 3000
SEED = 15  # bases of each primer used as the seed of the exact search
FASTAS = P.FASTAS
CLASSES = ("pair", "pair_swapped", "one_primer", "none")
HEADER = re.compile(r"^>(\S+)(?:.*?\bgene:(ENSG\d+))?")
CODE = np.full(256, 255, dtype=np.uint8)
for i, b in enumerate(b"ACGT"):
    CODE[b] = i
COMP = str.maketrans("ACGTN", "TGCAN")


def revcomp(s):
    return s.translate(COMP)[::-1]


def read_fasta(paths):
    """[(transcript id, gene id, sequence)] of the FASTA files (the gene from the header's `gene:` field)."""
    out = []
    for p in paths:
        tid, gid, buf = None, None, []
        with gzip.open(p, "rt") as fh:
            for line in fh:
                if line.startswith(">"):
                    if tid:
                        out.append((tid, gid, "".join(buf)))
                    m = HEADER.match(line)
                    tid, gid, buf = m.group(1).split(".")[0], m.group(2), []
                else:
                    buf.append(line.strip().upper())
        if tid:
            out.append((tid, gid, "".join(buf)))
    return out


def seed_code(s):
    v = 0
    for ch in s[:SEED]:
        c = CODE[ord(ch)]
        if c == 255:
            return None
        v = (v << 2) | int(c)
    return v


def find_all(transcripts, queries):
    """{query: [(transcript index, offset)]} of every exact occurrence of each query in the transcripts."""
    seeds = {}
    for q in queries:
        c = seed_code(q)
        if c is not None and len(q) >= SEED:
            seeds.setdefault(c, []).append(q)
    want = np.array(sorted(seeds), dtype=np.uint32)
    hits = {q: [] for q in queries}
    mask = (1 << (2 * SEED)) - 1
    for ti, (_, _, s) in enumerate(transcripts):
        if len(s) < SEED:
            continue
        a = CODE[np.frombuffer(s.encode(), dtype=np.uint8)]
        bad = a == 255
        a = np.where(bad, 0, a).astype(np.uint32)
        n = len(a) - SEED + 1
        codes = np.zeros(n, dtype=np.uint32)
        for k in range(SEED):
            codes = ((codes << 2) | a[k:k + n]) & mask
        if bad.any():
            badwin = np.convolve(bad.astype(np.int32), np.ones(SEED, dtype=np.int32), "valid") > 0
            codes = np.where(badwin, np.uint32(0xFFFFFFFF), codes)
        idx = np.nonzero(np.isin(codes, want))[0]
        for off in idx:
            for q in seeds.get(int(codes[off]), ()):
                if s.startswith(q, int(off)):
                    hits[q].append((ti, int(off)))
    return hits


def classify(fw, rv, hits, transcripts):
    """(class, genes, transcripts, shortest amplicon) of one pair (module docstring)."""
    def amplicons(a, b):
        amp, bt = {}, {}
        for ti, off in hits.get(b, ()):
            bt.setdefault(ti, []).append(off)
        for ti, off in hits.get(a, ()):
            for ob in bt.get(ti, ()):
                ln = ob + len(b) - off
                if ob >= off and ln <= MAX_AMPLICON:
                    amp[ti] = min(amp.get(ti, ln), ln)
        return amp

    for cls, (a, b) in (("pair", (fw, revcomp(rv))), ("pair_swapped", (rv, revcomp(fw)))):
        amp = amplicons(a, b)
        if amp:
            genes = sorted({transcripts[t][1] or "" for t in amp} - {""})
            tx = sorted(transcripts[t][0] for t in amp)
            return cls, genes, tx, min(amp.values())
    one = set()
    for q in (fw, rv, revcomp(fw), revcomp(rv)):
        one |= {transcripts[t][1] or "" for t, _ in hits.get(q, ())}
    one -= {""}
    if one:
        return "one_primer", sorted(one), [], None
    return "none", [], [], None


def load_hits(queries, transcripts, path, force=False):
    """The exact occurrences of the primer strings, from `path` when it holds every string and not `force`, else
    searched again."""
    import os
    if os.path.exists(path) and not force:
        hits, have = {}, set()
        with gzip.open(path, "rt") as fh:
            next(fh)
            for line in fh:
                q, ti, off = line.rstrip("\n").split("\t")
                have.add(q)
                if ti:
                    hits.setdefault(q, []).append((int(ti), int(off)))
        if queries <= have:
            return hits
    hits = find_all(transcripts, queries)
    with gzip.open(path + ".part", "wt") as fh:
        fh.write("query\ttranscript_index\toffset\n")
        for q in sorted(queries):
            for ti, off in hits.get(q, ()) or [("", "")]:
                fh.write(f"{q}\t{ti}\t{off}\n")
    os.replace(path + ".part", path)
    return hits


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--half", default="open", choices=("open", "sealed", "both"))
    ap.add_argument("--force", action="store_true", help="search the primer strings again (no stored hits read)")
    args = ap.parse_args(argv)
    suffix = "" if args.half == "open" else f"_{args.half}"
    rows = list(csv.DictReader(open(P.tables(f"primers{suffix}.tsv")), delimiter="\t"))
    queries = set()
    for r in rows:
        for q in (r["forward"], r["reverse"]):
            queries |= {q, revcomp(q)}
    transcripts = read_fasta([P.raw(f) for f in FASTAS])
    print(len(transcripts), "transcripts;", len(queries), "primer strings", flush=True)
    hits = load_hits(queries, transcripts, P.tables(f"primer_hits{suffix}.tsv.gz"), args.force)
    out = []
    for r in rows:
        cls, genes, tx, ln = classify(r["forward"], r["reverse"], hits, transcripts)
        out.append(dict(unit=r["unit"], label=r["label"], label_kind=r["label_kind"], forward=r["forward"],
                        reverse=r["reverse"], where=r["where"], cls=cls, genes="|".join(genes),
                        transcripts="|".join(tx[:20]), amplicon=ln if ln is not None else ""))
    with open(P.tables(f"primer_genes{suffix}.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t")
        w.writeheader()
        w.writerows(out)
    import collections
    print(collections.Counter(o["cls"] for o in out))


if __name__ == "__main__":
    sys.exit(main())
