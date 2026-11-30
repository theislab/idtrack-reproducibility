"""An article's own rule applied to its own inputs (docs/experiments/practice.md, "What the rule did").

The inputs of an article are the gene lists of the datasets it joined (`inputs`), each a list of rows that carry an
Ensembl gene id and a symbol as the depositor wrote them. `join` applies one key to them as exact matching does:

- **by symbol**: a gene is joined when its symbol is in every list. A list's gene is **lost** when its symbol is in
  not every list. A symbol in every list is **swapped** when the lists' rows of that symbol carry ids of two different
  genes (`same_gene` is the truth, below); it is **one gene under another id** when the ids differ but are one gene.
- **by gene id** (unversioned): a gene is joined when its id is in every list; lost otherwise. An id join cannot swap;
  the rows it joins whose symbols differ between the lists are counted (`renamed_in_join`).

Rows whose symbol is written twice in one list (a symbol on several ids of one release) are counted
(`duplicate_symbols`) and the first row is used, as `make.unique` keeps the first unchanged.

**The truth of "the same gene"** (`Places.same_gene`) is Ensembl's gene tables of every release in the data root
(`truth/<organism>/gtf/genes_<release>.tsv.gz`), never IDTrack: two ids that are both listed as genes at one release
are two genes; two ids never listed together whose last place before one and first place after the other lie on one
assembly are one gene when their spans overlap on the strand, two genes when they do not; otherwise the pair cannot
be decided (`undecided`). The assembly of a release is the one its GTF is named by, read from the addresses the truth's
record of sources holds (`truth/<organism>/SOURCES.tsv`: `.../release-<R>/gtf/<organism>/<Name>.<assembly>.<R>.gtf.gz`).
Only releases up to `last_release` are read (the releases after the package's last are held out).
"""
import collections
import glob
import gzip
import os
import re


def join(lists, key, same_gene, in_release=None):
    """Exact matching of `lists` (each a list of {id, symbol}) by `key` ("symbol" or "id"); counts of the join.

    `in_release(key, i)`, where given, tells whether `key` is a gene's identifier at the release list `i` was dated to
    (True, False, or None where it cannot tell): a gene lost from one list because another list lacks its key is then
    counted as absent from that list's release (the release's doing) or present there and left out of the list (the
    depositor's filter or detection)."""
    firsts, dups, dup_keys = [], [], set()
    for rows in lists:
        seen, d = {}, 0
        for r in rows:
            k = r.get(key)
            if not k:
                continue
            if k in seen:
                d += 1
                dup_keys.add(k)
                continue
            seen[k] = r
        firsts.append(seen)
        dups.append(d)
    shared = set(firsts[0])
    for f in firsts[1:]:
        shared &= set(f)
    out = dict(key=key, n_lists=len(lists), per_list=[len(f) for f in firsts], joined=len(shared),
               lost_per_list=[len(set(f) - shared) for f in firsts], union=len(set().union(*firsts)),
               duplicate_keys=dups, swapped=0, swapped_duplicate_key=0, same_gene_other_id=0, undecided=0,
               renamed_in_join=0, swapped_examples=[], undecided_examples=[])
    if in_release is not None:
        why = []
        for i, f in enumerate(firsts):
            c = collections.Counter()
            for k in set(f) - shared:
                missing = [j for j, g in enumerate(firsts) if j != i and k not in g]
                v = [in_release(k, j) for j in missing]
                c["absent_from_release" if any(x is False for x in v) else
                  "in_release_not_in_list" if all(x is True for x in v) else "cannot_tell"] += 1
            why.append(dict(c))
        out["lost_why_per_list"] = why
    for k in sorted(shared):
        rows = [f[k] for f in firsts]
        if key == "symbol":
            ids = sorted({r["id"] for r in rows if r.get("id")})
            if len(ids) < 2:
                continue
            verdicts = [same_gene(a, b) for i, a in enumerate(ids) for b in ids[i + 1:]]
            if any(v is False for v in verdicts):
                out["swapped"] += 1
                out["swapped_duplicate_key"] += k in dup_keys
                if len(out["swapped_examples"]) < 20:
                    out["swapped_examples"].append((k, ids))
            elif all(v is True for v in verdicts):
                out["same_gene_other_id"] += 1
            else:
                out["undecided"] += 1
                if len(out["undecided_examples"]) < 20:
                    out["undecided_examples"].append((k, ids))
        else:
            syms = {r.get("symbol") for r in rows if r.get("symbol")}
            if len(syms) > 1:
                out["renamed_in_join"] += 1
    return out


GTF_URL = re.compile(r"release-(\d+)/gtf/\w+/[A-Za-z_]+\.(.+?)\.\1\.gtf\.gz")


def assemblies(truth_dir, organism):
    """{release: assembly name} from the truth's record of sources (module docstring)."""
    out = {}
    with open(os.path.join(truth_dir, organism, "SOURCES.tsv")) as fh:
        for line in fh:
            m = GTF_URL.search(line)
            if m:
                out[int(m.group(1))] = m.group(2)
    return out


class ReleaseSets:
    """The gene ids and names of one organism at each release, from Ensembl's gene tables (read when first asked)."""

    def __init__(self, truth_dir, organism, last_release):
        self.dir = os.path.join(truth_dir, organism, "gtf")
        self.last = last_release
        self.sets = {}

    def at(self, release):
        if release > self.last:
            return None
        if release not in self.sets:
            p = os.path.join(self.dir, f"genes_{release}.tsv.gz")
            ids, names = set(), set()
            if os.path.exists(p):
                with gzip.open(p, "rt") as fh:
                    head = fh.readline().rstrip("\n").split("\t")
                    ix = {h: i for i, h in enumerate(head)}
                    for line in fh:
                        c = line.rstrip("\n").split("\t")
                        ids.add(c[ix["gene_id"]])
                        if c[ix["gene_name"]]:
                            names.add(c[ix["gene_name"]])
            self.sets[release] = (ids, names) if ids else None
        return self.sets[release]

    def has(self, key, release):
        s = self.at(release) if release else None
        if s is None:
            return None
        return key in s[0] or key in s[1]


class Places:
    """Ensembl's gene tables of one organism, read for the ids asked (module docstring, "the truth")."""

    def __init__(self, truth_dir, organism, last_release):
        self.files = {}
        for p in glob.glob(os.path.join(truth_dir, organism, "gtf", "genes_*.tsv.gz")):
            m = re.search(r"genes_(\d+)\.tsv\.gz$", p)
            if m and int(m.group(1)) <= last_release:
                self.files[int(m.group(1))] = p
        self.assembly = assemblies(truth_dir, organism)
        self.seen = collections.defaultdict(dict)  # id -> {release: (seqname, start, end, strand)}

    def load(self, ids):
        want = set(ids) - set(self.seen)
        if not want:
            return
        for rel, p in sorted(self.files.items()):
            with gzip.open(p, "rt") as fh:
                head = fh.readline().rstrip("\n").split("\t")
                ix = {h: i for i, h in enumerate(head)}
                for line in fh:
                    c = line.rstrip("\n").split("\t")
                    g = c[ix["gene_id"]]
                    if g in want:
                        self.seen[g][rel] = (c[ix["seqname"]], int(c[ix["start"]]), int(c[ix["end"]]), c[ix["strand"]])
        for g in want:
            self.seen.setdefault(g, {})

    def same_gene(self, a, b):
        """True (one gene), False (two genes) or None (undecided)."""
        self.load([a, b])
        ra, rb = self.seen[a], self.seen[b]
        if not ra or not rb:
            return None
        if set(ra) & set(rb):
            return False
        first, second = (ra, rb) if max(ra) < min(rb) else (rb, ra)
        if max(first) >= min(second):
            return None  # interleaved lifetimes: neither the record's step nor two genes at once
        r1, r2 = max(first), min(second)
        if self.assembly.get(r1) is None or self.assembly.get(r1) != self.assembly.get(r2):
            return None
        s1, s2 = first[r1], second[r2]
        if s1[0] != s2[0] or s1[3] != s2[3]:
            return False
        return s1[1] <= s2[2] and s2[1] <= s1[2]
