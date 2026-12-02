"""The engine's four kinds of statement about a gene, computed a second time from the graph's look-ups alone.

For a gene id read at release `a` and a target release `b` (later or earlier), each statement names genes of `b`
(docs/experiments/contests.md, "The four statements"); the rules are those the engine's design fixes, written here
apart from the engine so that the engine can be compared with them:

- **record**: the genes of `b` that Ensembl's gene-level events reach from the gene's versions listed at `a`, and the
  gene's own id where `b` lists it. A walk forward takes an event whose old side is held at or after the release the
  walk holds and whose new side begins by `b`; backward, the same events read from their new side. Every gene reached
  keeps the first fork it passed (the events of one old stable id at one release step that name more than one new id)
  and the score of its branch there: a score is compared only inside one fork.
- **content**: the genes of `b` that hold the gene's transcripts of `a`. A transcript is carried by its own stable id
  where `b` lists it, else by its own recorded events where they lead to exactly one id listed at `b` (several: a
  fork, every holder a marked candidate, no vote). A translation is carried only in place of a transcript that cannot
  be carried, and then stands for it. One transcript, one vote; held at `b` by several genes, it votes for none and its
  holders are candidates. Content names the genes with the most votes. No step through an intermediate gene: the
  holders are read at `b`.
- **place**: the genes listed at `b` at the gene's identical place (assembly, region, strand, first and last base), on
  the later of the two assemblies, a place of the earlier one carried there by Ensembl's mapping. Apart from it, the
  nearest class of place (`identical`, `half`, `overlap`) of any gene against the gene read selects among genes another
  statement named; it names none.
- **keys**: the genes of `b` that hold as their own the records of other databases that were the gene's own at `a`;
  a record that no gene holds as its own at `b` is read at the release nearest `b` at which one does, and the gene
  record is walked from there to `b`.

The graph is any object with the look-ups of IDTrack's graph layer (`versions_at`, `gene_events`, `part_events`,
`parts_of`, `holders_of_part`, `keys_of`, `holders_of_key`, `key_releases`, `places`, `carried_places`,
`genes_at_place`, `place_class`, `assembly_relation`, `serving_assembly`, `releases`): this module imports nothing of
IDTrack and reads no answer of it.
"""
from __future__ import annotations

import dataclasses
from collections import Counter

PLACE_ORDER = ("identical", "half", "overlap")  # the nearest class first


def stable(version):
    """The stable id of an `<id>.<version>` name."""
    return version.rsplit(".", 1)[0]


@dataclasses.dataclass
class Record:
    """What the record names: gene versions of `b`, each with the first forks of the branches that reach it."""

    genes: dict  # gene version at b -> set of (fork group, fork size, score of the branch) or None (no fork passed)

    def ids(self):
        return sorted({stable(v) for v in self.genes})

    @property
    def forked(self):
        return any(ff is not None for fs in self.genes.values() for ff in fs)


@dataclasses.dataclass
class Content:
    """What content names: one vote per transcript of `a` carried to `b`."""

    transcripts: int = 0  # the gene's transcripts at a
    votes: Counter = dataclasses.field(default_factory=Counter)  # stable id of b -> votes
    how: Counter = dataclasses.field(default_factory=Counter)  # carried by: kept_transcript, transcript_record, ...
    candidates: set = dataclasses.field(default_factory=set)  # held by a fork or by several genes: no vote

    def ids(self):
        """The genes with the most votes (none where no transcript voted)."""
        if not self.votes:
            return []
        top = max(self.votes.values())
        return sorted(g for g, n in self.votes.items() if n == top)


@dataclasses.dataclass
class Place:
    genes: list  # stable ids of b at the identical place
    compared: bool  # the gene had a place at a on the later assembly (else the statement cannot speak)


class Statements:
    """The four statements on one graph, with the look-ups it repeats kept (one object per graph and target)."""

    def __init__(self, graph):
        self.g = graph
        self._listed = {}
        self.serving = dict(graph.serving_assembly)

    # --- small look-ups ------------------------------------------------------------------------------------------

    def listed(self, stable_id, release):
        """The versions of a gene id that a release lists."""
        k = (stable_id, release)
        if k not in self._listed:
            self._listed[k] = tuple(self.g.versions_at(stable_id, release))
        return self._listed[k]

    def relation(self, a, b):
        return self.g.assembly_relation(a, b)

    # --- record --------------------------------------------------------------------------------------------------

    def record(self, versions, a, b):
        """The genes of b that the gene-level events reach from the versions held at a, and the own id listed at b."""
        reverse = b < a
        out = {}
        seen = set()
        stack = [(v, a, None) for v in versions]
        while stack:
            v, r, first = stack.pop()
            if (v, r, first) in seen:
                continue
            seen.add((v, r, first))
            if v in self.listed(stable(v), b):
                out.setdefault(v, set()).add(first)
            for e in self.g.gene_events(v, reverse):
                if reverse:
                    if not (e.new_release <= r and e.old_release >= b):
                        continue
                    nxt, at = e.old, e.old_release
                    size = e.merge_size
                    group = e.merge
                else:
                    if not (e.old_release >= r and e.new_release <= b):
                        continue
                    nxt, at = e.new, e.new_release
                    size = e.fork_size
                    group = e.fork
                f = first
                if f is None and size > 1:
                    f = (group, size, e.score)
                stack.append((nxt, at, f))
        for v in versions:
            for w in self.listed(stable(v), b):
                out.setdefault(w, set()).add(None)
        return Record(out)

    # --- content -------------------------------------------------------------------------------------------------

    def _carry(self, part, b, a):
        """Where a transcript or translation version of release a is at b: (holders' gene versions, how) or
        (candidates, `fork`) or ((), None) where it cannot be carried."""
        sid = stable(part)
        held = self.g.holders_of_part(sid, b)
        if held:
            return tuple(sorted({h.gene for h in held})), "kept"
        reached = self._part_walk(part, a, b)
        if not reached:
            return (), None
        ids = {stable(p) for p in reached}
        genes = tuple(sorted({h.gene for p in ids for h in self.g.holders_of_part(p, b)}))
        return genes, ("record" if len(ids) == 1 else "fork")

    def _part_walk(self, part, a, b):
        """The part versions listed at b that the part's own recorded events reach (ids changing only)."""
        reverse = b < a
        out, seen, stack = set(), set(), [(part, a)]
        while stack:
            p, r = stack.pop()
            if (p, r) in seen:
                continue
            seen.add((p, r))
            if p != part and self.g.holders_of_part(stable(p), b):
                out.add(p)
                continue
            for e in self.g.part_events(p, reverse):
                if reverse:
                    if e.new_release <= r and e.old_release >= b:
                        stack.append((e.old, e.old_release))
                elif e.old_release >= r and e.new_release <= b:
                    stack.append((e.new, e.new_release))
        return out

    def content(self, versions, a, b):
        c = Content()
        for v in versions:
            transcripts = self.g.parts_of(v, a, "transcript")
            standing = {}  # transcript version -> its translation versions at a
            for p in self.g.parts_of(v, a, "translation"):
                for h in self.g.holders_of_part(stable(p), a):
                    if h.gene == v and h.via:
                        standing.setdefault(h.via, []).append(p)
            for t in transcripts:
                c.transcripts += 1
                genes, how = self._carry(t, b, a)
                level = "transcript"
                if how is None:
                    for p in sorted(standing.get(t, ())):
                        genes, how = self._carry(p, b, a)
                        level = "translation"
                        if how is not None:
                            break
                if how is None:
                    c.how["not_carried"] += 1
                    continue
                ids = sorted({stable(x) for x in genes})
                if how == "fork" or len(ids) > 1:
                    c.candidates.update(ids)
                    c.how[f"{level}_{'fork' if how == 'fork' else 'several_holders'}"] += 1
                    continue
                c.votes[ids[0]] += 1
                c.how[f"{'kept' if how == 'kept' else 'record'}_{level}"] += 1
        return c

    # --- place ---------------------------------------------------------------------------------------------------

    def place(self, versions, a, b):
        later = self.serving[max(a, b)]
        rows = set()
        for v in versions:
            for p in tuple(self.g.places(v)) + tuple(self.g.carried_places(v)):
                if p.assembly == later and a in p.releases:
                    rows.add((p.assembly, p.region, p.strand, p.start, p.end))
        genes = set()
        for row in rows:
            genes.update(stable(x) for x in self.g.genes_at_place(*row, b))
        return Place(sorted(genes), bool(rows))

    def _assemblies(self, version, release):
        """The assemblies on which a gene version has a place at a release, its own or carried by Ensembl's mapping."""
        return {p.assembly for p in tuple(self.g.places(version)) + tuple(self.g.carried_places(version))
                if release in p.releases}

    def nearest(self, versions, a, b, candidates):
        """{candidate stable id: nearest class of place against the gene read} for genes of b: `identical`, `half`,
        `overlap`; `apart` where the places are compared on one assembly (own or carried) and share no base on one
        strand; None where nothing compares them."""
        out = {}
        for c in candidates:
            best, compared = None, False
            for w in self.listed(c, b):
                for v in versions:
                    k = self.g.place_class(w, b, v, a)
                    if k in PLACE_ORDER and (best is None or PLACE_ORDER.index(k) < PLACE_ORDER.index(best)):
                        best = k
                    compared = compared or bool(self._assemblies(w, b) & self._assemblies(v, a))
            out[c] = best or ("apart" if compared else None)
        return out

    # --- keys ----------------------------------------------------------------------------------------------------

    def keys(self, versions, a, b):
        """The genes of b holding as their own the records that were the gene's own at a."""
        return sorted(self.keys_by_database(versions, a, b))

    def keys_by_database(self, versions, a, b):
        """{gene of b: the databases of the records that name it} for the keys statement."""
        genes = {}
        for v in versions:
            for key in self.g.keys_of(v, a, own=True):
                for g in self.genes_of_key(key, a, b):
                    genes.setdefault(g, set()).add(key.database)
        return genes

    def genes_of_key(self, key, a, b):
        """The genes of b that a record of another database names: those that hold it as their own at b; where none
        does, the genes that hold it as their own at the release nearest to b that attaches it (then nearest to a),
        walked by their record to b."""
        held = self.g.holders_of_key(key, b, own=True)
        if held:
            return {stable(h.gene) for h in held}
        at = sorted(self.g.key_releases(key, own=True), key=lambda r: (abs(r - b), abs(r - a)))
        if not at:
            return set()
        holders = sorted({h.gene for h in self.g.holders_of_key(key, at[0], own=True)})
        return set(self.record(holders, at[0], b).ids())

    # --- the step-wise reading of content: the first holder ------------------------------------------------------

    def first_holder(self, versions, a, b):
        """The reading that links a gene to the first gene that holds its transcripts after a, then walks that gene's
        record to b: (first holder's stable id, its release, the genes of b it reaches) or None where no transcript
        kept by its own id is held by another gene before or at b, or the first holders tie."""
        if b <= a:
            return None
        own = {stable(v) for v in versions}
        releases = [r for r in self.g.releases if a < r <= b]
        votes, when = Counter(), {}
        for v in versions:
            for t in self.g.parts_of(v, a, "transcript"):
                sid = stable(t)
                if not self.g.holders_of_part(sid, b):
                    continue
                for r in releases:
                    held = {h.gene for h in self.g.holders_of_part(sid, r)}
                    others = {x for x in held if stable(x) not in own}
                    if others:
                        if len(others) == 1:
                            (x,) = others
                            votes[stable(x)] += 1
                            when.setdefault(stable(x), (r, x))
                        break
                    if held:
                        continue
        if not votes:
            return None
        top = max(votes.values())
        firsts = [x for x, n in votes.items() if n == top]
        if len(firsts) != 1:
            return None
        r, version = when[firsts[0]]
        return firsts[0], r, self.record([version], r, b).ids()


def separate(among, content=None, nearest=None, keys=None):
    """Rule B: among several genes, the first kind below that names exactly one of them, in the order content, nearest
    place, keys. Returns (kind, gene) or (None, None)."""
    among = set(among)
    if content is not None:
        v = {g: content.votes.get(g, 0) for g in among}
        top = max(v.values(), default=0)
        if top > 0 and sum(1 for n in v.values() if n == top) == 1:
            return "content", next(g for g, n in v.items() if n == top)
    if nearest is not None:
        for k in PLACE_ORDER:
            hit = [g for g in among if nearest.get(g) == k]
            if hit:
                if len(hit) == 1:
                    return "place", hit[0]
                break
    if keys is not None:
        hit = [g for g in among if g in set(keys)]
        if len(hit) == 1:
            return "keys", hit[0]
    return None, None


def top_score(record):
    """The record's gene of the unique highest score inside one fork, where every gene it names is reached through one
    fork and its score is known: (`top`, gene), or (reason, None) with reason `one_gene`, `several_forks`,
    `unscored`, `tied`."""
    genes = {stable(v): fs for v, fs in record.genes.items()}
    if len(genes) < 2:
        return "one_gene", None
    forks, scores = set(), {}
    for g, fs in genes.items():
        if None in fs or len(fs) != 1:
            return "several_forks", None
        (f,) = fs
        forks.add(f[0])
        scores[g] = f[2]
    if len(forks) != 1:
        return "several_forks", None
    if any(s is None for s in scores.values()):
        return "unscored", None
    best = max(scores.values())
    top = [g for g, s in scores.items() if s == best]
    return ("top", top[0]) if len(top) == 1 else ("tied", None)
