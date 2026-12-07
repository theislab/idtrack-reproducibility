"""The routes people use to read a name, other than IDTrack: today's tables, the archive files, and Ensembl's record.

Usage: python -m idtrack_reproducibility.experiments.uc_lncrna.routes

Reads `tables/questions.tsv` (and, for the release found by hand, every name of each paper) and writes
`routes/answers.tsv`, one row per question and route (`COLUMNS`): the answer as Ensembl gene ids of the target
release (`answer`, `|`-joined; several is a tie), `status` (`one`, `several`, `none`: read but the record ends;
`not_a_name`: the table read holds no such name), the record's `tier` that carried the answer (`same`: the id lives
at the target; `gene`; `product`; `none`), and the release read (`release`). Also `routes/readings.tsv`: every name's
readings over the releases (the distinct gene sets it named on the primary assembly, with the releases of each) and
`routes/by_hand.tsv`: the release found by hand per paper, with how many releases were compared.

The routes (`ROUTES`), each as its documentation or common practice gives it:

- `exact_target`: the name in the target release's gene table (GENCODE's release of it), exactly as written.
- `hgnc`: HGNC's current set, the way its multi-symbol checker reads a name: an approved symbol, else a previous
  symbol, else an alias (letter case ignored), to the Ensembl gene id HGNC gives.
- `ncbi`: NCBI's gene_info: a symbol, else a synonym, to the Ensembl ids of its cross-references.
- `two_line`: the two-line recipe for a list without ids: the updated symbol (HGNC) where the updater knows the name,
  else the exact name.
- `stated`: the archive table of the release the paper's methods state, read there and Ensembl's record walked to
  the target (`names.Walk`); `stated_next` and `stated_prev`: one release off (the next or previous release of the
  store).
- `era`: the archive table of the newest release at least a year before the paper (`names.era_release`).
- `newest`: the newest table that holds the name (the careful reader without the release: GENCODE's newest file that
  still knows it).
- `by_hand`: the release found by hand: the release whose table holds the most of the paper's clone-based and
  accession-based names (all tables compared; a tie goes to the newest of the tied releases).
- `release_aware`: the release-aware baseline: the stated release where the paper states one, else the release found
  by hand; read there, walked to the target.
"""
import collections
import csv
import gzip
import sys

from idtrack_reproducibility.experiments import composed as CO
from idtrack_reproducibility.experiments.uc_lncrna import names as N
from idtrack_reproducibility.experiments.uc_lncrna import paths as P
from idtrack_reproducibility.experiments.uc_lncrna import truth as T

ROUTES = ("exact_target", "hgnc", "ncbi", "two_line", "stated", "stated_next", "stated_prev", "era", "newest",
          "by_hand", "release_aware")
COLUMNS = ("unit", "name", "route", "release", "answer", "status", "tier")
# The sources each route reads (`experiments/composed.py`; IDTrack's routes are IDTrack's by name): every route here
# reads one source. `two_line` passes every name through the committee's updater (a name it does not know kept as it
# is) and then joins the target's table: one chain, one source. The archive routes read Ensembl's tables (GENCODE's are
# the same annotation) and its record. `exact_v36` is `signatures.py`'s: the term among the matrix's own gene names,
# GENCODE 36's.
ROUTE_SOURCES = {"exact_target": ("ensembl",), "hgnc": ("committee",), "ncbi": ("ncbi",), "two_line": ("committee",),
                 "stated": ("ensembl",), "stated_next": ("ensembl",), "stated_prev": ("ensembl",),
                 "era": ("ensembl",), "newest": ("ensembl",), "by_hand": ("ensembl",), "release_aware": ("ensembl",),
                 "exact_v36": ("ensembl",)}


def sealed(route):
    """Whether the held-out rows of `route` are sealed (`composed.sealed`): IDTrack's routes; none here is composed."""
    return CO.sealed(ROUTE_SOURCES, route)


class Hgnc:
    def __init__(self):
        self.sym, self.prev, self.alias = (collections.defaultdict(set) for _ in range(3))
        with open(P.truth(*P.HGNC_CURRENT)) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                g = r["ensembl_gene_id"]
                if not g:
                    continue
                self.sym[r["symbol"].upper()].add(g)
                for s in filter(None, r["prev_symbol"].split("|")):
                    self.prev[s.upper()].add(g)
                for s in filter(None, r["alias_symbol"].split("|")):
                    self.alias[s.upper()].add(g)

    def __call__(self, name):
        u = name.upper()
        for d in (self.sym, self.prev, self.alias):
            if d.get(u):
                return set(d[u])
        return set()


class Ncbi:
    def __init__(self):
        self.sym, self.syn = collections.defaultdict(set), collections.defaultdict(set)
        with gzip.open(P.truth(*P.NCBI_GENE_INFO), "rt") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                c = line.rstrip("\n").split("\t")
                ens = {x.split(":", 1)[1] for x in c[5].split("|") if x.startswith("Ensembl:")}
                if not ens:
                    continue
                self.sym[c[2].upper()] |= ens
                for s in c[4].split("|"):
                    if s and s != "-":
                        self.syn[s.upper()] |= ens

    def __call__(self, name):
        u = name.upper()
        return set(self.sym.get(u) or self.syn.get(u) or ())


def answer_row(u, n, route, release, genes, tier, read):
    if not read:
        return dict(unit=u, name=n, route=route, release=release or "", answer="", status="not_a_name", tier="")
    st = "one" if len(genes) == 1 else "several" if genes else "none"
    return dict(unit=u, name=n, route=route, release=release or "", answer="|".join(sorted(genes)), status=st,
                tier=tier)


def read_at(tables, walk, name, release, target=P.SNAPSHOT):
    """(genes at target, tier, read?) of a name read in the table of `release` and walked to `target`."""
    if not release:
        return set(), "", False
    genes = tables.genes(name, int(release))
    if not genes:
        return set(), "", False
    if int(release) == target:
        return genes, "same", True
    got, tier = walk.walk_all(genes, int(release), target)
    if got and all(g in got for g in genes) and len(got) == len(genes):
        tier = "same"
    return got, tier, True


def neighbours(releases, r):
    rs = sorted(releases)
    if r not in rs:
        return None, None
    i = rs.index(r)
    return (rs[i + 1] if i + 1 < len(rs) else None), (rs[i - 1] if i > 0 else None)


def by_hand(tables, names_of_paper):
    """(release, count, compared) where the most of a paper's names are held; a tie goes to the newest."""
    best, cnt = None, -1
    for r in tables.releases:
        c = sum(1 for n in names_of_paper if tables.genes(n, r))
        if c >= cnt and c > 0:
            best, cnt = r, c
    return best, max(cnt, 0), len(tables.releases)


def main(argv=None):
    qs = T.read("questions.tsv")
    papers_names = collections.defaultdict(set)
    for q in qs:
        papers_names[q["unit"]].add(q["name"])
    tables = N.Tables({q["name"] for q in qs})
    walk = N.Walk()
    hg, nc = Hgnc(), Ncbi()
    hand = {u: by_hand(tables, ns) for u, ns in papers_names.items()}
    out, readings = [], []
    for n in sorted({q["name"] for q in qs}):
        rd = collections.defaultdict(list)
        for r, gs in tables.readings(n).items():
            rd[gs].append(r)
        readings.append(dict(name=n, n_readings=len(rd), readings=" ; ".join(
            f"{'|'.join(sorted(g))}@{min(rs)}-{max(rs)}" for g, rs in sorted(rd.items(), key=lambda x: min(x[1])))))
    for q in qs:
        u, n = q["unit"], q["name"]
        g = tables.genes(n, P.SNAPSHOT)
        out.append(answer_row(u, n, "exact_target", P.SNAPSHOT, g, "same", bool(g)))
        h = hg(n)
        out.append(answer_row(u, n, "hgnc", "", h, "same", bool(h)))
        c = nc(n)
        out.append(answer_row(u, n, "ncbi", "", c, "same", bool(c)))
        out.append(answer_row(u, n, "two_line", "", h or g, "same", bool(h or g)))
        s = int(q["stated_release"]) if q["stated_release"] else None
        nxt, prv = neighbours(tables.releases, s) if s else (None, None)
        for route, rel in (("stated", s), ("stated_next", nxt), ("stated_prev", prv),
                           ("era", int(q["era_release"]) if q["era_release"] else None)):
            got, tier, read = read_at(tables, walk, n, rel)
            out.append(answer_row(u, n, route, rel, got, tier, read))
        hold = tables.holders(n)
        rel = hold[-1] if hold else None
        got, tier, read = read_at(tables, walk, n, rel)
        out.append(answer_row(u, n, "newest", rel, got, tier, read))
        rel = hand[u][0]
        got, tier, read = read_at(tables, walk, n, rel)
        out.append(answer_row(u, n, "by_hand", rel, got, tier, read))
        rel = s or hand[u][0]
        got, tier, read = read_at(tables, walk, n, rel)
        out.append(answer_row(u, n, "release_aware", rel, got, tier, read))
    with open(P.ensure(P.routes("answers.tsv")), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t")
        w.writeheader()
        w.writerows(out)
    T.write_to(P.routes("readings.tsv"), readings, ["name", "n_readings", "readings"])
    T.write_to(P.routes("by_hand.tsv"), [dict(unit=u, release=v[0] or "", names_held=v[1], names=len(papers_names[u]),
                                           compared=v[2]) for u, v in sorted(hand.items())],
            ["unit", "release", "names_held", "names", "compared"])
    print(len(out), "answers;", collections.Counter((r["route"], r["status"]) for r in out))


if __name__ == "__main__":
    sys.exit(main())
