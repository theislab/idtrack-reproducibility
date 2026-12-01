"""The contests experiment on made-up graphs and tables: the four statements, the matrix, the bar, the scoring rule, the
fold applied before any truth is joined, and the contests' classes. The made-up graph has the look-ups of IDTrack's
graph layer and nothing else, so the tests need no IDTrack; it holds what today's graphs leave empty (the events of
transcripts whose id changes, the records of other databases) so that the code for both is tested before the graphs
that fill them exist."""
import collections
import gzip
import hashlib
import os

import pytest

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.contests import bar as BAR
from idtrack_reproducibility.experiments.contests import contest as CT
from idtrack_reproducibility.experiments.contests import matrix as MX
from idtrack_reproducibility.experiments.contests import statements as S
from idtrack_reproducibility.experiments.contests import truths as TR

Event = collections.namedtuple("Event", "old new old_release new_release score fork fork_size merge merge_size")
Holder = collections.namedtuple("Holder", "gene object via database own")
Place = collections.namedtuple("Place", "assembly region strand start end releases")
Key = collections.namedtuple("Key", "database accession")


class FakeGraph:
    """A graph written by hand with the look-ups the statements use. Releases 1 to 9; assembly 37 serves 1 to 4 and
    38 serves 5 to 9 (`chained`: Ensembl maps 37 onto 38)."""

    def __init__(self, chained=True):
        self.releases = tuple(range(1, 10))
        self.serving_assembly = {r: 37 if r <= 4 else 38 for r in self.releases}
        self.chained = chained
        self.genes, self.events, self.part_ev, self.holders = {}, [], [], {}
        self.own_places, self.carried, self.keys = {}, {}, {}

    # writing
    def gene(self, version, releases):
        self.genes[version] = set(releases)
        return self

    def event(self, old, new, old_release, score, level="gene"):
        (self.events if level == "gene" else self.part_ev).append((old, new, old_release, old_release + 1, score))
        return self

    def part(self, part, gene, releases, via=None):
        self.holders.setdefault(part, []).append((gene, via, set(releases)))
        return self

    def place(self, version, assembly, start, end, releases, strand=1, carried=False):
        (self.carried if carried else self.own_places).setdefault(version, []).append(
            Place(assembly, "1", strand, start, end, set(releases)))
        return self

    def key(self, accession, gene, releases, own):
        self.keys[(accession, gene)] = (set(releases), set(own))
        return self

    # the look-ups
    def _groups(self, rows, side):
        out = collections.defaultdict(set)
        for r in rows:
            k = (S.stable(r[side]), r[2])
            out[k].add(S.stable(r[1 - side]))
        keys = sorted(out)
        return {k: (i, len(out[k])) for i, k in enumerate(keys)}

    def _events(self, rows, node, reverse):
        forks, merges = self._groups(rows, 0), self._groups(rows, 1)
        out = []
        for old, new, o, n, s in rows:
            if (new if reverse else old) != node:
                continue
            f, fs = forks[(S.stable(old), o)]
            m, ms = merges[(S.stable(new), o)]
            out.append(Event(old, new, o, n, s, f, fs, m, ms))
        return tuple(out)

    def gene_events(self, node, reverse=False):
        return self._events(self.events, node, reverse)

    def part_events(self, node, reverse=False):
        return self._events(self.part_ev, node, reverse)

    def active_releases(self, version):
        return self.genes.get(version, set())

    def versions_at(self, stable_id, release):
        found = [v for v, rs in self.genes.items() if S.stable(v) == stable_id and release in rs]
        found += [p for p, hs in self.holders.items() if S.stable(p) == stable_id and any(release in r for _, _, r in hs)]
        return tuple(sorted(set(found)))

    def parts_of(self, gene, release, form="transcript"):
        out = []
        for p, hs in self.holders.items():
            for g, via, rs in hs:
                if g == gene and release in rs and (via is not None) == (form == "translation"):
                    out.append(p)
        return tuple(sorted(set(out)))

    def holders_of_part(self, stable_id, release):
        return tuple(Holder(g, p, via, None, False) for p, hs in sorted(self.holders.items())
                     if S.stable(p) == stable_id for g, via, rs in hs if release in rs)

    def keys_of(self, gene, release, own=True):
        return tuple(sorted(Key("HGNC", acc) for (acc, g), (rs, owns) in self.keys.items()
                            if g == gene and release in (owns if own else rs)))

    def holders_of_key(self, key, release, own=False):
        return tuple(Holder(g, acc, g, "HGNC", release in owns) for (acc, g), (rs, owns) in sorted(self.keys.items())
                     if acc == key.accession and release in (owns if own else rs))

    def key_releases(self, key, own=False):
        return set().union(*[(owns if own else rs) for (acc, _), (rs, owns) in self.keys.items()
                             if acc == key.accession] or [set()])

    def places(self, node):
        return tuple(self.own_places.get(node, ()))

    def carried_places(self, node):
        return tuple(self.carried.get(node, ())) if self.chained else ()

    def genes_at_place(self, assembly, region, strand, start, end, release):
        out = []
        for v, rs in self.genes.items():
            if release not in rs:
                continue
            for p in self.places(v) + self.carried_places(v):
                if (p.assembly, p.region, p.strand, p.start, p.end) == (assembly, region, strand, start, end) and \
                        release in p.releases:
                    out.append(v)
        return tuple(sorted(set(out)))

    def place_class(self, one, release, other, other_release):
        def at(node, r):
            return [p for p in self.places(node) + self.carried_places(node) if r in p.releases]
        best = None
        for a in at(one, release):
            for b in at(other, other_release):
                if (a.assembly, a.region, a.strand) != (b.assembly, b.region, b.strand):
                    continue
                shared = min(a.end, b.end) - max(a.start, b.start) + 1
                if shared <= 0:
                    continue
                if (a.start, a.end) == (b.start, b.end):
                    k = 0
                elif 2 * shared >= a.end - a.start + 1 and 2 * shared >= b.end - b.start + 1:
                    k = 1
                else:
                    k = 2
                best = k if best is None else min(best, k)
        return None if best is None else S.PLACE_ORDER[best]

    def assembly_relation(self, release, other):
        a, b = self.serving_assembly[min(release, other)], self.serving_assembly[max(release, other)]
        return "same" if a == b else ("chain" if self.chained else "none")


EARLY, LATE = range(1, 5), range(5, 10)


@pytest.fixture
def graph():
    g = FakeGraph()
    # A splits at 4 into B (0.9) and C (0.1); D merges into B (0.5); G lives throughout
    g.gene("A.1", EARLY).gene("B.1", LATE).gene("C.1", LATE).gene("D.1", EARLY).gene("G.1", range(1, 10))
    g.event("A.1", "B.1", 4, 0.9).event("A.1", "C.1", 4, 0.1).event("D.1", "B.1", 4, 0.5)
    # A's transcripts: TA1 kept under C at 5-9; TA2 kept under C; TA3 kept under B (content: C 2 votes, B 1)
    for t, at_late in (("TA1.1", "C.1"), ("TA2.1", "C.1"), ("TA3.1", "B.1")):
        g.part(t, "A.1", EARLY).part(t, at_late, LATE)
    # places: A on 37 carried onto 38 identical to B; C overlaps half; G on the other strand
    g.place("A.1", 37, 1000, 2000, EARLY).place("A.1", 38, 5000, 6000, EARLY, carried=True)
    g.place("B.1", 38, 5000, 6000, LATE).place("C.1", 38, 5500, 6400, LATE)
    g.place("G.1", 38, 5000, 6000, range(1, 10), strand=-1)
    return g


# --- the record --------------------------------------------------------------------------------------------------


def test_record_walks_a_split_forward_and_keeps_its_fork(graph):
    """Fails if the walk stops at the first event, if a fork is not kept, or if Ensembl's score chooses."""
    st = S.Statements(graph)
    r = st.record(["A.1"], 2, 9)
    assert r.ids() == ["B", "C"] and r.forked
    assert S.top_score(r) == ("top", "B")


def test_record_walks_backward_through_a_merge_and_ignores_events_before_the_read(graph):
    """Rule H: the same code path read from the new side; an event before the release read is not the gene's."""
    st = S.Statements(graph)
    assert st.record(["B.1"], 7, 2).ids() == ["A", "D"]
    assert st.record(["B.1"], 6, 9).ids() == ["B"]
    assert st.record(["G.1"], 2, 9).ids() == ["G"]  # its own id, listed at the target


def test_record_ignores_events_beyond_the_target(graph):
    graph.gene("B.1", range(5, 8)).gene("E.1", range(8, 10)).event("B.1", "E.1", 7, 1.0)
    st = S.Statements(graph)
    assert st.record(["A.1"], 2, 6).ids() == ["B", "C"]
    assert st.record(["A.1"], 2, 9).ids() == ["C", "E"]


def test_top_score_needs_one_fork_and_known_distinct_scores(graph):
    graph.event("A.1", "B.1", 4, 0.5)  # a second event of the same pair: one branch, two scores
    st = S.Statements(graph)
    assert S.top_score(st.record(["A.1"], 2, 9))[0] in ("top", "several_forks")
    g = FakeGraph()
    g.gene("A.1", EARLY).gene("B.1", LATE).gene("C.1", LATE).event("A.1", "B.1", 4, 0.5).event("A.1", "C.1", 4, 0.5)
    assert S.top_score(S.Statements(g).record(["A.1"], 2, 9)) == ("tied", None)
    g2 = FakeGraph()
    g2.gene("A.1", EARLY).gene("B.1", LATE).gene("C.1", LATE).event("A.1", "B.1", 4, None).event("A.1", "C.1", 4, 0.5)
    assert S.top_score(S.Statements(g2).record(["A.1"], 2, 9)) == ("unscored", None)


# --- content -----------------------------------------------------------------------------------------------------


def test_content_one_transcript_one_vote_read_at_the_target(graph):
    """Content names the genes with the most votes; shares are counts."""
    c = S.Statements(graph).content(["A.1"], 3, 9)
    assert c.transcripts == 3 and c.votes == {"C": 2, "B": 1} and c.ids() == ["C"]
    assert c.how["kept_transcript"] == 3


def test_content_takes_no_step_through_an_intermediate_gene():
    """A transcript under a host for some releases, then under a gene of its own, arrives at that gene; the first
    holder is the host. Fails if the transcript is read at the first gene met on the way."""
    g = FakeGraph()
    g.gene("D.1", EARLY).gene("H.1", range(5, 10)).gene("N.1", range(7, 10))
    g.part("T9.1", "D.1", EARLY).part("T9.1", "H.1", (5, 6)).part("T9.1", "N.1", range(7, 10))
    st = S.Statements(g)
    assert st.content(["D.1"], 4, 9).ids() == ["N"]
    assert st.first_holder(["D.1"], 4, 9) == ("H", 5, ["H"])


def test_content_by_the_part_record_and_a_part_fork():
    """A transcript whose id changes is carried by its own events to one id; a fork of its record votes for none."""
    g = FakeGraph()
    g.gene("A.1", EARLY).gene("B.1", LATE).gene("C.1", LATE)
    g.part("T1.1", "A.1", EARLY).part("T2.1", "B.1", LATE).event("T1.1", "T2.1", 4, 0.8, level="part")
    c = S.Statements(g).content(["A.1"], 3, 9)
    assert c.ids() == ["B"] and c.how["record_transcript"] == 1
    g.part("T3.1", "C.1", LATE).event("T1.1", "T3.1", 4, 0.2, level="part")
    c = S.Statements(g).content(["A.1"], 3, 9)
    assert c.ids() == [] and c.candidates == {"B", "C"} and c.how["transcript_fork"] == 1


def test_a_translation_stands_only_for_a_transcript_that_cannot_be_carried():
    g = FakeGraph()
    g.gene("E.1", EARLY).gene("F.1", LATE).gene("X.1", LATE)
    g.part("T5.1", "E.1", EARLY).part("P5.1", "E.1", EARLY, via="T5.1").part("P5.1", "F.1", LATE, via="T6.1")
    g.part("T7.1", "E.1", EARLY).part("T7.1", "X.1", LATE).part("P7.1", "E.1", EARLY, via="T7.1")
    g.part("P7.1", "F.1", LATE, via="T6.1")
    c = S.Statements(g).content(["E.1"], 2, 9)
    # T5.1 is not carried: its translation stands for it (F); T7.1 is kept under X: its translation is not counted
    assert c.votes == {"F": 1, "X": 1} and c.how["kept_translation"] == 1 and c.transcripts == 2


# --- place -------------------------------------------------------------------------------------------------------


def test_identical_place_through_the_chain_and_silence_without_one(graph):
    st = S.Statements(graph)
    p = st.place(["A.1"], 3, 9)
    assert p.genes == ["B"] and p.compared  # G lies there on the other strand; C only overlaps
    assert st.nearest(["A.1"], 3, 9, ["B", "C", "G"]) == {"B": "identical", "C": "half", "G": None}
    unchained = FakeGraph(chained=False)
    unchained.genes, unchained.own_places, unchained.carried = graph.genes, graph.own_places, graph.carried
    p = S.Statements(unchained).place(["A.1"], 3, 9)
    assert p.genes == [] and not p.compared


def test_place_backward_compares_on_the_later_assembly(graph):
    st = S.Statements(graph)
    assert st.place(["B.1"], 7, 3).genes == ["A"]


# --- keys --------------------------------------------------------------------------------------------------------


def test_keys_read_at_the_target_and_at_the_nearest_release_that_attaches_them(graph):
    graph.key("HGNC:1", "A.1", EARLY, EARLY).key("HGNC:1", "B.1", LATE, LATE)
    graph.key("HGNC:9", "A.1", EARLY, EARLY).key("HGNC:9", "C.1", (5, 6), (5, 6)).key("HGNC:8", "A.1", EARLY, ())
    st = S.Statements(graph)
    assert st.keys(["A.1"], 3, 9) == ["B", "C"]  # HGNC:9 held at 6 by C, whose record reaches C at 9
    graph.key("HGNC:1", "B.1", LATE, ())  # no longer B's own: the nearest release that holds it as own is 4 (A's),
    graph.key("HGNC:9", "C.1", (5, 6), ())  # and the record walked from there names B and C
    assert st.keys(["A.1"], 3, 9) == ["B", "C"]
    graph.events = [e for e in graph.events if e[0] != "A.1"]
    assert S.Statements(graph).keys(["A.1"], 3, 9) == []


# --- rule B ------------------------------------------------------------------------------------------------------


def test_separation_in_the_order_content_place_keys(graph):
    st = S.Statements(graph)
    c = st.content(["A.1"], 3, 9)
    assert S.separate(["B", "C"], content=c) == ("content", "C")
    tie = S.Content(votes=collections.Counter({"B": 1, "C": 1}))
    assert S.separate(["B", "C"], content=tie, nearest={"B": "identical", "C": "half"}) == ("place", "B")
    assert S.separate(["B", "C"], content=tie, nearest={"B": "half", "C": "half"}, keys=["C"]) == ("keys", "C")
    assert S.separate(["B", "C"], content=tie, nearest={}, keys=[]) == (None, None)


# --- the matrix --------------------------------------------------------------------------------------------------


@pytest.mark.parametrize("truth,statement,relation,how", [
    ("sequence", "place", "same", None), ("molecules", "place", "same", None),
    ("committees", "keys", None, "committee"), ("committees", "authority", None, None),
    ("sequence", "place", "none", None)])
def test_a_forbidden_cell_cannot_be_computed(truth, statement, relation, how):
    with pytest.raises(MX.ForbiddenCell):
        MX.judge(truth, statement, relation, how)


def test_place_through_a_chain_by_sequence_is_said_and_alone_is_agreement_only():
    assert MX.judge("sequence", "place", "chain", "selecting") == MX.SAME_NOTION
    with pytest.raises(MX.ForbiddenCell):
        MX.judge("sequence", "place", "chain", "alone")
    assert MX.judge("sequence", "place", "chain", "alone", use=MX.AGREEMENT) == MX.AGREEMENT
    for t in MX.TRUTHS:
        assert MX.judge(t, "record") == MX.ACCURACY and MX.judge(t, "content") == MX.ACCURACY
    assert MX.judge("committees", "place", "same") == MX.ACCURACY
    assert MX.judge("committees_archive", "authority") == MX.ACCURACY
    assert len(MX.table()) == len(MX.CELLS)


# --- the bar and the scoring rule ---------------------------------------------------------------------------------


def test_wilson_and_the_bar():
    lo, hi = BAR.wilson(40, 40)
    assert round(lo, 3) == 0.912 and hi == 1.0
    assert BAR.outcome([(29, 29)]) == "not_run"
    assert BAR.outcome([(40, 40), (5, 10)]) == "decides"  # the cell under 30 does not count
    assert BAR.outcome([(40, 40), (30, 40)]) == "tie"
    assert BAR.outcome([(40, 40), (15, 40)]) == "default"
    assert BAR.outcome([(36, 40)], bar=0.85) == "tie" and BAR.outcome([(39, 40)], bar=0.85) == "decides"


def test_one_scoring_rule_for_one_gene_and_several():
    assert BAR.score(["A"], "A") == (1.0, 0.0, 0.0)
    assert BAR.score(["A", "B"], "A") == (0.5, 0.5, 0.0)
    assert BAR.score(["B"], "A") == (0.0, 1.0, 0.0)
    assert BAR.score([], "A") == (0.0, 0.0, 1.0)
    # naming one of k genes at random scores, in expectation, what answering the k genes scores
    k = ["A", "B", "C", "D"]
    assert sum(BAR.score([g], "A")[0] for g in k) / len(k) == BAR.score(k, "A")[0]


# --- the fold, before any truth is joined ------------------------------------------------------------------------


def _write(path, header, rows):
    with gzip.open(path, "wt") as f:
        f.write("\t".join(header) + "\n")
        for r in rows:
            f.write("\t".join(str(r.get(h, "")) for h in header) + "\n")


def _units(n):
    """n open and n sealed unit names, by the fold."""
    opened, sealed, i = [], [], 0
    while len(opened) < n or len(sealed) < n:
        u = f"U{i}"
        (opened if FO.fold(u) == "open" else sealed).append(u)
        i += 1
    return opened[:n], sealed[:n]


def _reference_unit(gene, record, content, read=3, target=9, relation="same", own=False, kind="retired"):
    u = CT.Unit(gene_id=gene, read=read, target=target, relation=relation, own_listed=own, set=kind,
                record=record, content=content, candidates=[], place=[], keys=[], first_reach=[],
                votes={g: 2 for g in content}, nearest={}, top=("one_gene", None))
    return u


def test_a_sealed_unit_cannot_reach_a_contest(tmp_path):
    """Sealed rows of a truth are never read beyond their unit and never reach a contest's table or its listing."""
    opened, sealed = _units(40)
    header = ["gene_id", "release", "target", "roles", "region", "lineage", "fold", "class", "named"]
    rows = [dict(gene_id=u, release=3, target=9, roles="retired", region="primary", lineage=u, fold="open",
                 class_="one", named="C") for u in opened]
    rows += [dict(gene_id=u, release=3, target=9, roles="retired", region="primary", lineage=u, fold="sealed",
                  class_="INVALID", named="SEALED_GENE") for u in sealed]
    for r in rows:
        r["class"] = r.pop("class_")
    path = os.path.join(tmp_path, "sequence.tsv.gz")
    _write(path, header, rows)
    table = TR.sequence(path, 9)
    assert set(k[0] for k in table.rows) == set(opened) and table.sealed == {(u, 3, 9) for u in sealed}
    assert all(t.gene != "SEALED_GENE" for t in table.rows.values())
    assert table.counts["sealed"] == 40 and table.counts["open"] == 40
    reference = {"org": [_reference_unit(u, ["B"], ["C"]) for u in opened + sealed]}
    spec = dict(CT.CONTESTS["content_against_record"])
    out, listed = CT.run_contest("content_against_record", spec, reference, {("sequence", "org"): table},
                                 "cmd", "commit", "label")
    cell = next(r for r in out if r["truth"] == "sequence" and r["cls"] == "id_retired")
    assert cell["dropped_sealed"] == 40 and cell["judged"] == 40 and cell["challenger_right"] == 40
    assert not {r["gene_id"] for r in listed} & set(sealed) and len(listed) == CT.LISTED
    assert "SEALED_GENE" not in repr(out) + repr(listed)
    total = next(r for r in out if r["organism"] == "all" and r["cls"] == "id_retired")
    assert total["outcome_0.90"] == "decides" and total["outcome_0.95"] == "tie"


def test_a_stored_fold_that_says_sealed_is_obeyed(tmp_path):
    opened, _ = _units(2)
    path = os.path.join(tmp_path, "s.tsv.gz")
    _write(path, ["gene_id", "release", "target", "roles", "region", "lineage", "fold", "class", "named"],
           [dict(gene_id=opened[0], release=3, target=9, roles="retired", region="primary", lineage=opened[0],
                 fold="sealed", **{"class": "one"}, named="X")])
    t = TR.sequence(path, 9)
    assert not t.rows and t.counts["fold_disagrees"] == 1


# --- the contests' classes ---------------------------------------------------------------------------------------


def test_classes_of_the_contests():
    u = _reference_unit("G1", ["B"], ["C"], own=True)
    assert CT.content_against_record(u)[:3] == ("id_listed", "C", ["B"])
    assert CT.content_against_record(_reference_unit("G1", ["B"], ["C"], relation="chain")) is None
    fork = _reference_unit("G2", ["B", "C"], [])
    fork["nearest"] = {"B": "identical", "C": "overlap"}
    assert CT.separation_among_successors(fork)[:3] == ("by_nearest_place", "B", ["B", "C"])
    fork["votes"] = {"C": 3, "B": 1}
    assert CT.separation_among_successors(fork)[:3] == ("content_and_place_differ", "C", ["B"])
    tie = _reference_unit("G3", ["B", "C"], [])
    tie["votes"], tie["top"] = {}, ("top", "C")
    assert CT.top_score_of_a_fork(tie)[:2] == ("unique_top_score", "C")
    silent = _reference_unit("G4", [], [], relation="chain")
    silent["votes"], silent["place"] = {}, ["P"]
    assert CT.identical_place_where_record_silent(silent)[:2] == ("chain", "P")
    first = _reference_unit("G5", [], ["N"])
    first["first_reach"] = ["H"]
    assert CT.holder_at_target_against_first_holder(first)[:3] == ("retired", "H", ["N"])
    d2 = _reference_unit("G6", ["B"], ["C"])
    d2["keys"] = ["C"]
    assert CT.content_and_second_origin_against_record(d2)[:2] == ("with_keys", "C")


def test_a_contest_under_thirty_units_keeps_its_default(tmp_path):
    opened, _ = _units(10)
    path = os.path.join(tmp_path, "s.tsv.gz")
    _write(path, ["gene_id", "release", "target", "roles", "region", "lineage", "fold", "class", "named"],
           [dict(gene_id=u, release=3, target=9, roles="retired", region="primary", lineage=u, fold="open",
                 **{"class": "one"}, named="C") for u in opened])
    reference = {"org": [_reference_unit(u, ["B"], ["C"]) for u in opened]}
    out, _ = CT.run_contest("content_against_record", CT.CONTESTS["content_against_record"], reference,
                            {("sequence", "org"): TR.sequence(path, 9)}, "cmd", "commit", "label")
    total = next(r for r in out if r["organism"] == "all" and r["cls"] == "id_retired")
    assert total["outcome_0.90"] == "not_run" and total["judged"] == 10


def test_keys_against_shared_identifiers_reads_the_open_half_only(tmp_path):
    """The released answers are read for the open keys only; keys suffice where they give nine tenths of the right
    answers and no more wrong ones."""
    import json

    opened, sealed = _units(40)
    path = os.path.join(tmp_path, "answers.jsonl.gz")
    with gzip.open(path, "wt") as f:
        for u in opened + sealed:
            rec = dict(gene_id=u, release=3, bridges_allowed=True,
                       candidates=[dict(gene="C.1", best=True, kinds=["entry", "shared_identifier", "final"])])
            f.write(json.dumps(rec) + "\n")
    found = CT.released_shared_identifier_answers(path, {(u, 3) for u in opened})
    assert set(k[0] for k in found) == set(opened) and found[(opened[0], 3)] == ["C"]
    seq = TR.Table("sequence", {(u, 3, 9): TR.Truth("one", "C", u) for u in opened}, collections.Counter(),
                   {(u, 3, 9) for u in sealed})
    reference = {"org": []}
    for u in opened + sealed:
        x = _reference_unit(u, [], [])
        x["votes"], x["keys"] = {}, ["C"]
        reference["org"].append(x)
    rows, outcome = CT.keys_against_shared_identifiers(reference, {"org": seq}, {"org": found})
    assert rows[0]["judged"] == 40 and rows[0]["keys_right"] == 40 and outcome == "delete_shared_identifiers"
    for x in reference["org"]:
        x["keys"] = ["B"]
    assert CT.keys_against_shared_identifiers(reference, {"org": seq}, {"org": found})[1] == \
        "keep_shared_identifiers_one_release"


def test_scheme_readings_come_from_the_measured_schemes_alone():
    from idtrack_reproducibility.experiments.contests import schemes as SC

    schemes = {"NCBI_label": {"embeds": [dict(form="LOC#", prefix="LOC", suffix="", database="EntrezGene", rows=51)]},
               "Isoform": {"embeds": [dict(form="", prefix="", suffix="-#", database="Uniprot", rows=15)]},
               "One": {"embeds": [dict(form="XY#", prefix="XY", suffix="", database="Z", rows=1)]}}
    assert SC.readings("LOC100128288", schemes) == [("EntrezGene", "100128288", "NCBI_label", 51)]
    assert SC.readings("P04637-2", schemes) == [("Uniprot", "P04637", "Isoform", 15)]
    assert SC.readings("XY12", schemes) == []  # a scheme resting on one identifier reads nothing
    assert SC.readings("LOCUS", schemes) == [] and SC.form("NM_000546.6") == "NM_#"
    assert SC.scheme_class("LOC1", schemes)[0] == "EntrezGene"


def test_a_contest_asking_a_forbidden_cell_computes_nothing_in_it(tmp_path):
    """Identical place within one assembly judged by sequence: every unit is dropped as a forbidden cell."""
    opened, _ = _units(40)
    seq = TR.Table("sequence", {(u, 3, 9): TR.Truth("one", "P", u) for u in opened}, collections.Counter())
    reference = {"org": []}
    for u in opened:
        x = _reference_unit(u, [], [])
        x["votes"], x["place"] = {}, ["P"]
        reference["org"].append(x)
    spec = dict(CT.CONTESTS["identical_place_where_record_silent"], truths={"same": {"same": ("sequence",)}},
                no_bar=(), agreement={})
    out, listed = CT.run_contest("t", spec, reference, {("sequence", "org"): seq}, "cmd", "commit", "label")
    cell = next(r for r in out if r["truth"] == "sequence")
    assert cell["dropped_forbidden_cell"] == 40 and cell["judged"] == 0 and not listed
    spec = dict(spec, truths={"same": {"chain": ("committees",)}})
    tables = {("committees", "org"): TR.Table("committees", dict(seq.rows), collections.Counter())}
    out, _ = CT.run_contest("t", spec, reference, tables, "cmd", "commit", "label")
    cell = next(r for r in out if r["truth"] == "committees")
    assert cell["dropped_judged_by_another_truth"] == 40 and cell["dropped_forbidden_cell"] == 0


def test_one_unit_per_gene_at_its_earliest_release_read():
    t = TR.Table("molecules", {("G", 5, 9): TR.Truth("one", "X", "G"), ("G", 7, 9): TR.Truth("one", "X", "G")},
                 collections.Counter())
    members = [(_reference_unit("G", ["B"], ["C"], read=r, kind="listed"), "C", ["B"], ()) for r in (3, 7, 5)]
    (kept,) = CT._dedupe_earliest(members, t)
    assert kept[0]["read"] == 5


def test_a_contest_not_run_says_why_even_without_a_unit():
    out, listed = CT.run_contest("scheme_rules", CT.CONTESTS["scheme_rules"], {"org": []}, {}, "cmd", "c", "l")
    assert listed == [] and any(r["organism"] == "all" and r["note"].startswith("not run") for r in out)
