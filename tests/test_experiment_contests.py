"""The contests experiment on made-up graphs and tables: the four statements, the matrix, the bar, the scoring rule, the
fold applied before any truth is joined, and the contests' classes. The made-up graph has the look-ups of IDTrack's
graph layer and nothing else, so the tests need no IDTrack; it holds what today's graphs leave empty (the events of
transcripts whose id changes, the records of other databases) so that the code for both is tested before the graphs
that fill them exist."""
import collections
import csv
import dataclasses
import gzip
import hashlib
import io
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
    assert st.nearest(["A.1"], 3, 9, ["B", "C", "G"]) == {"B": "identical", "C": "half", "G": "apart"}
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


def test_place_through_a_chain_by_sequence_is_agreement_only():
    with pytest.raises(MX.ForbiddenCell):
        MX.judge("sequence", "place", "chain")
    assert MX.judge("sequence", "place", "chain", use=MX.AGREEMENT) == MX.AGREEMENT
    assert MX.judge("committees", "place", "chain") == MX.ACCURACY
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
                votes={g: 2 for g in content}, nearest={}, top=("one_gene", None), place_compared="1")
    return u


def _sequence_table(tmp_path, opened, sealed=(), gene="C", name="sequence.tsv.gz", sealed_class="INVALID",
                    sealed_gene="SEALED_GENE"):
    header = ["gene_id", "release", "target", "roles", "region", "lineage", "fold", "class", "named"]
    rows = [dict(gene_id=u, release=3, target=9, roles="retired", region="primary", lineage=u, fold="open",
                 **{"class": "one"}, named=gene) for u in opened]
    rows += [dict(gene_id=u, release=3, target=9, roles="retired", region="primary", lineage=u, fold="sealed",
                  **{"class": sealed_class}, named=sealed_gene) for u in sealed]
    path = os.path.join(tmp_path, name)
    _write(path, header, rows)
    return TR.sequence(path, 9)


def total_of(rows, cls=None):
    return next(r for r in rows if r["organism"] == "all" and (cls is None or r["cls"] == cls))


def _run(name, reference, tables, lineages=None):
    return CT.run_contest(CT.BY_NAME[name], reference, tables, lineages or {}, "cmd", "commit", "label")


def _seen(monkeypatch, units, experiment="sequence"):
    """The list of what was seen, made: `units` of `experiment`."""
    monkeypatch.setattr(FO, "seen", lambda e, path=None: frozenset(units) if e == experiment else frozenset())


def test_every_cell_is_judged_on_three_halves_without_the_units_seen(tmp_path, monkeypatch):
    """Both halves of a truth are read; each cell is judged on the open half, the sealed half without the units seen
    and both, with its judged units; the listed units are of the open half; the sealed half and both go to the twins,
    and the published files hold no row of them."""
    opened, sealed = _units(40)
    _seen(monkeypatch, sealed[:4])
    table = _sequence_table(tmp_path, opened, sealed, sealed_class="one", sealed_gene="B")
    assert set(k[0] for k in table.rows) == set(opened + sealed) and table.sealed == {(u, 3, 9) for u in sealed}
    assert {t.half for k, t in table.rows.items() if k[0] in sealed} == {"sealed"}
    assert table.counts["sealed"] == 40 and table.counts["open"] == 40
    reference = {"org": [_reference_unit(u, ["B"], ["C"]) for u in opened + sealed]}
    out, listed = _run("content_against_retired_record", reference, {("sequence", "org"): table})
    cells = {r["half"]: r for r in out["same"] if r["truth"] == "sequence"}
    assert set(cells) == set(FO.HALVES)
    o, s_, b = cells["open"], cells["sealed"], cells["both"]
    assert (o["judged"], o["right"], o["judged_units"], o["left_out_seen"]) == (40, 40, 40, 0)
    assert (s_["judged"], s_["right"], s_["judged_units"], s_["left_out_seen"]) == (36, 0, 36, 4)
    assert (b["judged"], b["right"], b["judged_units"], b["left_out_seen"]) == (76, 40, 76, 4)
    assert o["record_lacks_truth"] == 40 and o["lineages"] == 40 and o["lineage_low"] == 1.0
    totals = {r["half"]: r for r in out["same"] if r["organism"] == "all"}
    assert totals["open"]["outcome_0.90"] == "decides" and totals["open"]["outcome_0.95"] == "tie"
    assert totals["sealed"]["outcome_0.90"] == "default" and totals["both"]["judged"] == 76
    assert {t["word"] for t in totals.values()} == {"content"}  # the open half's word, the one the engine copies
    assert totals["open"]["kind"] == CT.CHALLENGER
    assert {r["half"] for r in listed} == {"open"} and len(listed) == CT.LISTED
    units = CT.run_contest.units
    assert {r["half"] for r in units} == {"open", "sealed"} and not {r["gene_id"] for r in units} & set(sealed[:4])
    assert {r["gene_id"] for r in CT.run_contest.judged} == set(opened + sealed)  # the seen ones, for a split again
    path = os.path.join(tmp_path, "outcomes", "c_same.tsv")
    monkeypatch.setattr(FO, "developed_on", lambda o: o == "org")  # the made-up organism is one development read
    pub, twin = CT.write_twins(path, out["same"], ["org"])
    assert {r["half"] for r in pub} == {"open"} and {r["half"] for r in twin} == {"sealed", "both"}
    with open(path) as f:
        published = list(csv.DictReader(f, delimiter="\t"))
    with open(path[:-4] + "_sealed.tsv") as f:
        assert {r["half"] for r in csv.DictReader(f, delimiter="\t")} == {"sealed", "both"}
    assert {r["half"] for r in published} == {"open"}


def test_an_organism_on_which_nothing_was_developed_is_held_out_on_every_half():
    """Development read the families' organisms; a row of any other organism is held out on every half."""
    rows = [dict(organism="danio_rerio", half="open"), dict(organism="all", half="open"), dict(organism="x", truth="")]
    pub, twin = CT.split(rows, ["danio_rerio"])
    assert pub == [rows[2]] and twin == rows[:2]
    pub, twin = CT.split([dict(organism="homo_sapiens", half="open"), dict(organism="all", half="both")],
                         ["homo_sapiens"])
    assert [r["half"] for r in pub] == ["open"] and [r["half"] for r in twin] == ["both"]


def test_a_stored_fold_that_says_sealed_is_obeyed(tmp_path):
    opened, _ = _units(2)
    path = os.path.join(tmp_path, "s.tsv.gz")
    _write(path, ["gene_id", "release", "target", "roles", "region", "lineage", "fold", "class", "named"],
           [dict(gene_id=opened[0], release=3, target=9, roles="retired", region="primary", lineage=opened[0],
                 fold="sealed", **{"class": "one"}, named="X")])
    t = TR.sequence(path, 9)
    assert t.rows[(opened[0], 3, 9)].half == "sealed" and t.sealed == {(opened[0], 3, 9)}
    assert t.counts["fold_disagrees"] == 1 and t.unit_of((opened[0], 3, 9)) == (opened[0], "sealed")


def test_the_named_duplicate_is_the_rule_and_the_wider_one_is_printed_beside(tmp_path):
    opened, _ = _units(3)
    header = ["gene_id", "fold", "last_release", "retired", "reference_at_last", "committee", "d_id", "a_id"] + [
        f"{x}_{c}" for x in "da" for c in ("status", "gene", "gene_alive", "coexist", "coexist_named")]
    base = dict(last_release=3, retired=1, reference_at_last=1, committee="HGNC", d_id="", a_status="approved",
                a_gene="X.1", a_gene_alive=1, fold="open")
    rows = [dict(base, gene_id="G1", a_id=opened[0], a_coexist=1, a_coexist_named=1),
            dict(base, gene_id="G2", a_id=opened[1], a_coexist=1, a_coexist_named=0),
            dict(base, gene_id="G3", a_id=opened[2], a_coexist=0, a_coexist_named=0)]
    path = os.path.join(tmp_path, "ensembl_ids_org.tsv.gz")
    _write(path, header, rows)
    named, wider = TR.committees(path, 9, "named"), TR.committees(path, 9, "any")
    assert set(k[0] for k in named.rows) == {"G2", "G3"} and set(k[0] for k in wider.rows) == {"G3"}
    assert named.get(("G3", 3, 9)).gene == "X" and TR.committee_database(path) == "HGNC"


# --- the contests' classes ---------------------------------------------------------------------------------------


def test_classes_of_the_contests():
    u = _reference_unit("G1", ["G1"], ["C"], own=True)
    assert CT.first_exception(u)[:3] == ("id_listed", "C", ["G1"])
    assert CT.content_against_retired_record(u) is None
    fork = _reference_unit("G2", ["B", "C"], [])
    fork["votes"] = {}
    fork["nearest"] = {"B": "identical", "C": "overlap"}
    assert CT.nearest_place_as_separator(fork)[:3] == ("nearest_place", "B", ["B", "C"])
    assert CT.content_as_separator(fork) is None
    fork["votes"] = {"C": 3, "B": 1}
    assert CT.content_and_place_differ(fork)[:3] == ("differ", "C", ["B"])
    assert [x[:2] for x in CT.content_as_separator(fork)] == [("as_worded", "C")]  # whatever place says
    assert CT.nearest_place_as_separator(fork)[:2] == ("nearest_place", "B")
    fork["nearest"] = {}
    assert [x[:2] for x in CT.content_as_separator(fork)] == [("as_worded", "C"), ("content_alone", "C")]
    tie = _reference_unit("G3", ["B", "C"], [])
    tie["votes"], tie["top"] = {"C": 4}, ("top", "C")
    assert CT.top_score(tie)[:2] == ("unique_top_score", "C")  # content no longer separates
    silent = _reference_unit("G4", [], [], relation="chain")
    silent["votes"], silent["place"] = {}, ["P"]
    assert CT.identical_place(silent)[:2] == ("place_where_record_silent", "P")
    first = _reference_unit("G5", [], ["N"])
    first["first_reach"] = ["H"]
    assert CT.first_holder(first)[:3] == ("retired", "H", ["N"])
    d2 = _reference_unit("G6", ["B"], ["C"])
    d2["keys"] = ["C"]
    assert CT.second_origin(d2)[:2] == ("with_keys", "C")
    assert CT.record_one_successor(d2)[:2] == ("record_one_gene", "B")


def test_every_outcome_is_by_relation_and_a_cell_needs_its_own_thirty_units(tmp_path):
    opened, _ = _units(50)
    table = _sequence_table(tmp_path, opened)
    reference = {"org": [_reference_unit(u, ["B"], ["C"], relation="chain" if i < 40 else "same")
                         for i, u in enumerate(opened)]}
    out, _ = _run("content_against_retired_record", reference, {("sequence", "org"): table})
    assert set(out) == set(CT.RELATIONS)
    same = next(r for r in out["same"] if r["organism"] == "all")
    assert same["judged"] == 10 and same["outcome_0.90"] == "not_run" and same["word"] == "record"
    chain = next(r for r in out["chain"] if r["organism"] == "all")
    assert chain["word"] == "record"  # the rule is bound to one assembly: no bar carries it across


def test_a_rule_in_force_is_measured_and_printed_held_to_the_bar(tmp_path):
    opened, _ = _units(40)
    table = _sequence_table(tmp_path, opened)
    reference = {"org": []}
    for u in opened:
        x = _reference_unit(u, ["B", "C"], [])
        x["votes"], x["nearest"] = {"C": 2}, {}
        reference["org"].append(x)
    out, _ = _run("content_as_separator", reference, {("sequence", "org"): table})
    totals = {r["cls"]: r for r in out["same"] if r["organism"] == "all"}
    assert set(totals) == {"as_worded", "content_alone"} and totals["as_worded"]["judged"] == 40
    total = totals["as_worded"]
    assert total["kind"] == CT.RULE and total["word"] == "no" and total["as_challenger_0.90"] == "decides"


def test_place_through_a_chain_is_judged_by_the_committees_and_the_sequence_agrees(tmp_path):
    opened, _ = _units(40)
    seq = _sequence_table(tmp_path, opened, gene="P")
    com = TR.Table("committees", {(u, 3, 9): TR.Truth("one", "P", u) for u in opened}, collections.Counter())
    reference = {"org": []}
    for u in opened:
        x = _reference_unit(u, [], [], relation="chain")
        x["votes"], x["place"] = {}, ["P"]
        reference["org"].append(x)
    out, _ = _run("identical_place", reference, {("sequence", "org"): seq, ("committees", "org"): com})
    rows = {r["truth"]: r for r in out["chain"] if r["organism"] == "org"}
    assert rows["sequence"]["use"] == MX.LABELS[MX.AGREEMENT] and "cell_0.90" not in rows["sequence"]
    assert rows["committees"]["use"] == MX.LABELS[MX.ACCURACY]
    total = next(r for r in out["chain"] if r["organism"] == "all")
    assert total["word"] == "yes" and total["as_challenger_0.90"] == "decides"
    assert next(r for r in out["none"] if r["organism"] == "all")["word"] == "cannot speak"


def test_keys_against_shared_identifiers_is_a_step_on_three_halves(tmp_path):
    """The contest of keys against the run's own answers through a shared identifier is a step: the step passes the
    run's label (`--released {label}`), waits for the sequence experiment's answers and declares the table and its
    sealed twin. The answers are read for the keys given only; keys suffice where they give nine tenths of the right
    answers and no more wrong ones, on each half; the published file holds the open half alone."""
    import json

    from idtrack_reproducibility.experiments.contests import steps as CS
    step = {s.name: s for s in CS.STEPS}["contests"]
    assert step.args[step.args.index("--released") + 1] == "{label}"
    assert "sequence:answers" in step.after
    table = "{label}/outcomes/keys_against_shared_identifiers_by_sequence.tsv"
    assert table in step.writes and table in CS.PUBLISH
    opened, sealed = _units(40)
    path = os.path.join(tmp_path, "answers.jsonl.gz")
    with gzip.open(path, "wt") as f:
        for u in opened + sealed:
            for bridges in (True, False):
                rec = dict(gene_id=u, release=3, bridges_allowed=bridges,
                           candidates=[dict(gene="C.1", best=True, kinds=["entry", "shared_identifier", "final"])])
                f.write(json.dumps(rec) + "\n")
    keys = {(u, 3) for u in opened + sealed}
    found = CT.released_shared_identifier_answers(path, {(u, 3) for u in opened})
    assert set(k[0] for k in found) == set(opened) and found[(opened[0], 3)] == ["C"]
    found = CT.released_shared_identifier_answers(path, keys)
    seq = TR.Table("sequence", {(u, 3, 9): TR.Truth("one", "C", u) for u in opened + sealed}, collections.Counter(),
                   {(u, 3, 9) for u in sealed})
    reference = {"homo_sapiens": []}
    for u in opened + sealed:
        x = _reference_unit(u, [], [])
        x["votes"], x["keys"] = {}, ["C"]
        reference["homo_sapiens"].append(x)
    rows, outcomes = CT.keys_against_shared_identifiers(reference, {"homo_sapiens": seq}, {"homo_sapiens": found})
    by = {r["half"]: r for r in rows}
    assert set(by) == {"open", "sealed", "both"}
    assert by["open"]["judged"] == 40 and by["open"]["keys_right"] == 40 and by["open"]["judged_units"] == 40
    assert set(outcomes) == set(FO.HALVES) and outcomes["open"] == "delete_shared_identifiers"
    pub, held = CT.write_twins(os.path.join(tmp_path, "k.tsv"), rows, ["homo_sapiens"])
    assert {r["half"] for r in pub} == {"open"} and {r["half"] for r in held} == {"sealed", "both"}
    for x in reference["homo_sapiens"]:
        x["keys"] = ["B"]
    assert CT.keys_against_shared_identifiers(reference, {"homo_sapiens": seq}, {"homo_sapiens": found})[1]["open"] \
        == "keep_shared_identifiers_one_release"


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
    held = {("Uniprot", "P04637")}
    assert SC.readings("NKX2-3", schemes, lambda d, a: (d, a) in held) == []  # no accession before the suffix
    assert SC.readings("P04637-2", schemes, lambda d, a: (d, a) in held)[0][:2] == ("Uniprot", "P04637")
    twice = dict(schemes, Synonym={"embeds": [dict(form="LOC#", prefix="LOC", suffix="", database="EntrezGene",
                                                   rows=3)]})
    assert SC.scheme_class("LOC100128288", twice)[:2] == ("EntrezGene", "100128288")  # one identifier, two schemes


def test_a_contest_asking_a_forbidden_cell_computes_nothing_in_it(tmp_path):
    """Identical place within one assembly judged by sequence: every unit is dropped as a forbidden cell."""
    opened, _ = _units(40)
    seq = TR.Table("sequence", {(u, 3, 9): TR.Truth("one", "P", u) for u in opened}, collections.Counter())
    reference = {"org": []}
    for u in opened:
        x = _reference_unit(u, [], [])
        x["votes"], x["place"] = {}, ["P"]
        reference["org"].append(x)
    spec = dataclasses.replace(CT.BY_NAME["identical_place"], truths={"same": ("sequence",)}, no_bar=())
    out, listed = CT.run_contest(spec, reference, {("sequence", "org"): seq}, {}, "cmd", "commit", "label")
    cell = next(r for r in out["same"] if r["truth"] == "sequence")
    assert cell["dropped_forbidden_cell"] == 40 and cell["judged"] == 0 and not listed


def test_one_unit_per_gene_at_its_earliest_release_read():
    t = TR.Table("molecules", {("G", 5, 9): TR.Truth("one", "X", "G"), ("G", 7, 9): TR.Truth("one", "X", "G")},
                 collections.Counter())
    members = [(_reference_unit("G", ["B"], ["C"], read=r, kind="listed"), "C", ["B"], ()) for r in (3, 7, 5)]
    (kept,) = CT.dedupe_earliest(members, t)
    assert kept[0]["read"] == 5


def test_a_contest_not_run_says_why_even_without_a_unit():
    out, listed = _run("scheme_rules", {"org": []}, {})
    assert listed == [] and all(any(r["organism"] == "all" and r["note"].startswith("not run") for r in rows)
                                for rows in out.values())


def test_the_lineage_interval_widens_where_units_cluster():
    lo1, _ = BAR.lineage_interval([(f"L{i}", i % 10 != 0) for i in range(100)])
    lo2, _ = BAR.lineage_interval([(f"L{i // 10}", i < 90) for i in range(100)])
    assert lo2 < lo1 and BAR.lineage_interval([]) != BAR.lineage_interval([("a", 1)])


# --- the tables --------------------------------------------------------------------------------------------------


def test_the_tables_from_made_up_units(tmp_path):
    from idtrack_reproducibility.experiments.contests import tables as TB

    opened, _ = _units(6)
    com = TR.Table("committees", {(u, 3, 9): TR.Truth("one", "B", u) for u in opened}, collections.Counter())
    reference = {"org": []}
    for i, u in enumerate(opened):
        x = _reference_unit(u, ["B", "C"], [], relation="chain")
        x["votes"], x["nearest"], x["top"] = {}, {"B": "identical"}, ("top", "C" if i < 4 else "B")
        reference["org"].append(x)
    paired = {r["half"]: r for r in TB.right_copy_paired(reference, {("committees", "org"): com})
              if r["relation"] == "chain"}["open"]
    assert (paired["place_exact"], paired["score_exact"], paired["place_exact_score_not"],
            paired["score_exact_place_not"], paired["record_set_expected_right"]) == (6, 2, 4, 0, 3.0)
    one = {"org": [_reference_unit(u, ["B"], ["B"] if i % 2 else ["X"], relation="chain") for i, u in enumerate(opened)]}
    rows = TB.record_one_successor(one, {("committees", "org"): com})
    by = {r["content"]: (r["judged"], r["record_right"]) for r in rows if r["half"] == "open"}
    assert by == {"the record's gene": (3, 3), "another gene": (3, 3)}
    speaks = {r["first_speaks"]: r for r in TB.first_speaks(reference, {("committees", "org"): com})
              if r["half"] == "open" and r["relation"] == "chain"}
    assert speaks["record_several"]["committees_right"] == 3.0
    keyed = {"org": []}
    for i, u in enumerate(opened):
        x = _reference_unit(u, [], [])
        x["keys"], x["keys_by"] = ["B"], {"B": {"CommitteeDB" if i < 2 else "NCBI"}}
        keyed["org"].append(x)
    row = {(r["relation"], r["first_speaks"], r["half"]): r
           for r in TB.first_speaks(keyed, {("committees", "org"): com}, {"org": "CommitteeDB"})}
    assert len(row) == len(CT.RELATIONS) * len(TB.RUNGS) * len(FO.HALVES)  # every statement, whatever ids there are
    row = row[("same", "keys_one_gene", "open")]
    assert (row["committees_judged"], row["committees_right"]) == (4, 4.0)
    # the detector: two listed ids, one whose molecules moved to the gene content names, one that stayed
    mol = TR.Table("molecules", {("G1", 3, 9): TR.Truth("one", "N", "G1"), ("G2", 3, 9): TR.Truth("one", "G2", "G2")},
                   collections.Counter())
    listed = {"org": [_reference_unit("G1", ["G1"], ["N"], own=True, kind="listed"),
                      _reference_unit("G2", ["G2"], ["G2"], own=True, kind="listed")]}
    det = {r["statements"]: r for r in TB.first_exception_detector(listed, {("molecules", "org"): mol})
           if r["half"] == "both" and r["relation"] == "same"}
    assert set(det) == set(TB.FLAG_CLASSES)  # every class, whatever ids there are
    assert det["flagged"]["moved_to_the_gene_content_names"] == 1 and det["not_flagged"]["stayed"] == 1
    assert TB.flag_class(_reference_unit("G3", ["G3"], ["G3", "N"], own=True)) == "equal_votes"


def test_the_tables_are_written_on_three_halves_and_publish_the_open_half_alone(tmp_path, monkeypatch):
    """Each table of `tables.py` has open, sealed and both rows with judged units, leaves the units seen out of the
    sealed half and both, and its published file holds no row of them: those lie in its twin."""
    import csv

    from idtrack_reproducibility.experiments.contests import tables as TB

    opened, sealed = _units(10)
    _seen(monkeypatch, sealed[:2], "authority_record")
    monkeypatch.setattr(FO, "developed_on", lambda o: o == "org")
    rows = {(u, 3, 9): TR.Truth("one", "B", u, half=FO.fold(u)) for u in opened + sealed}
    com = TR.Table("committees", rows, collections.Counter(), {(u, 3, 9) for u in sealed})
    reference = {"org": []}
    for u in opened + sealed:
        x = _reference_unit(u, ["B", "C"], [], relation="chain")
        x["votes"], x["nearest"], x["top"] = {}, {"B": "identical"}, ("top", "C")
        reference["org"].append(x)
    by = {r["half"]: r for r in TB.right_copy_paired(reference, {("committees", "org"): com})
          if r["relation"] == "chain"}
    assert {h: (r["judged"], r["judged_units"], r["left_out_seen"]) for h, r in by.items()} == {
        "open": (10, 10, 0), "sealed": (8, 8, 2), "both": (18, 18, 2)}
    TB.write_all(str(tmp_path), reference, {("committees", "org"): com}, {}, str(tmp_path), str(tmp_path), {}, ["org"])
    for name in ("right_copy_paired", "first_speaks", "record_one_successor"):
        with open(os.path.join(tmp_path, "tables", f"{name}.tsv")) as f:
            assert {r["half"] for r in csv.DictReader(f, delimiter="\t")} <= {"open", ""}, name
        with open(os.path.join(tmp_path, "tables", f"{name}_sealed.tsv")) as f:
            assert {r["half"] for r in csv.DictReader(f, delimiter="\t")} <= {"sealed", "both"}, name
    # the recount's retired units of both halves, each by its own `fold`
    recs = [dict(library="L1", a="3", b="9", gene_id=g, fold=FO.fold(g), judged="True", record="none", top_gene="P",
                 place_gene="P", molecules="50") for g in opened[:3] + sealed[:3]]
    ref = {"org": []}
    for g in opened[:3] + sealed[:3]:
        u = _reference_unit(g, [], [], kind="listed", relation="chain")
        u["place"] = ["P"]
        ref["org"].append(u)
    _seen(monkeypatch, sealed[:1], "recount")
    out, units = TB.place_where_record_ends_by_molecules(ref, {"org": recs})
    l1 = {r["half"]: r for r in out if r["library"] == "L1"}
    assert {h: (r["units"], r["rule_top"], r["left_out_seen"]) for h, r in l1.items()} == {
        "open": (3, 3, 0), "sealed": (2, 2, 1), "both": (5, 5, 1)}
    assert {u["half"] for u in units} == {"open", "sealed"} and sealed[0] not in {u["gene_id"] for u in units}


def test_no_statement_of_a_sealed_unit_changes_a_byte_of_a_published_file(tmp_path, monkeypatch):
    """The statements of the sealed units as the graph gives them, or emptied as the exercise's second run empties
    them: every published file of the outcomes, the listed and judged units, the sizing table and the tables is the
    same bytes in both runs (no row, column or count of a sealed unit reaches it); only the twins differ."""
    from idtrack_reproducibility.experiments.contests import tables as TB

    monkeypatch.setattr(FO, "developed_on", lambda o: o == "org")
    opened, sealed = _units(50)
    seq = _sequence_table(tmp_path, opened[:40], sealed[:40], sealed_class="one", sealed_gene="B")
    com = TR.Table("committees", {(u, 3, 9): TR.Truth("one", "B", u, half=FO.fold(u)) for u in opened + sealed},
                   collections.Counter(), {(u, 3, 9) for u in sealed})
    mol = TR.Table("molecules", {(u, 3, 9): TR.Truth("one", "N", u, half=FO.fold(u)) for u in opened + sealed},
                   collections.Counter(), {(u, 3, 9) for u in sealed})
    tables = {("sequence", "org"): seq, ("committees", "org"): com, ("molecules", "org"): mol}

    def reference(empty):
        units = [_reference_unit(u, ["B"], ["C"]) for u in opened[:40]]
        units += [_reference_unit(u, [u], ["N"], own=True, kind="listed") for u in opened[40:]]
        for i, u in enumerate(sealed[:40]):
            x = _reference_unit(u, [] if empty else ["B", "C"] if i % 2 else ["B"], [] if empty else ["C"],
                                relation=CT.RELATIONS[i % 3])
            if not empty:
                x["nearest"], x["top"] = {"B": "identical", "C": "apart"}, ("top", "B")
                x["place"], x["keys"] = ["C"], ["C"]
                x["keys_by"], x["first_reach"] = {"C": {"NCBI"}}, ["X"]
            units.append(x)
        units += [_reference_unit(u, [] if empty else [u], [] if empty else ["N"], own=True, kind="listed",
                                  relation=CT.RELATIONS[i % 3]) for i, u in enumerate(sealed[40:])]
        for x in units:
            x["transcripts"] = "3"
        return {"org": units}

    def published(empty):
        ref, base = reference(empty), os.path.join(tmp_path, "empty" if empty else "full")
        separator = []
        for spec in CT.CONTESTS:
            out, chosen = CT.run_contest(spec, ref, tables, {}, "cmd", "commit", "label", {"org": "CommitteeDB"})
            for rel, rows in out.items():
                CT.write_twins(os.path.join(base, "outcomes", f"{spec.name}_{rel}.tsv"), rows, ["org"])
            CT.write_tsv(os.path.join(base, "listed", f"{spec.name}.tsv"), CT.split(chosen, ["org"])[0])
            CT.write_twins(os.path.join(base, "units", f"{spec.name}.tsv"), CT.run_contest.units, ["org"])
            if spec.name == CT.KEYS_RULE:
                separator = CT.run_contest.judged
        CT.write_twins(os.path.join(base, "sizes.tsv"), CT.sizes(ref, tables), ["org"])
        CT.write_twins(os.path.join(base, "tables", "keys_by_database.tsv"),
                       TB.keys_by_database(ref, tables, {"org": "CommitteeDB"}, separator), ["org"])
        cells, units = TB.first_exception_fresh(ref, tables, {}, ["org"])
        for rel in CT.RELATIONS:
            CT.write_twins(os.path.join(base, "outcomes", f"first_exception_fresh_{rel}.tsv"),
                           [r for r in cells if r["relation"] == rel], ["org"])
        TB.write_all(base, ref, tables, {}, str(tmp_path), str(tmp_path), {"org": "CommitteeDB"}, ["org"])
        found = {}
        for d, _, names in os.walk(base):
            for n in names:
                with open(os.path.join(d, n), "rb") as f:
                    found[os.path.relpath(os.path.join(d, n), base)] = f.read()
        return found

    full, empty = published(False), published(True)
    assert set(full) == set(empty)
    shown = [n for n in full if not n.endswith("_sealed.tsv")]
    assert len(shown) > 60 and [n for n in shown if full[n] != empty[n]] == []
    assert [n for n in full if n.endswith("_sealed.tsv") and full[n] != empty[n]]  # the sealed units were read
    rows = list(csv.DictReader(io.StringIO(full["outcomes/content_as_separator_none.tsv"].decode()), delimiter="\t"))
    assert {(r["cls"], r["half"]) for r in rows if r["organism"] == "org" and r["truth"] == "sequence"} == {
        ("as_worded", "open"), ("content_alone", "open")}  # the declared classes, though no open unit is in them
    assert "no_unit" not in rows[0]


def test_the_counts_hold_the_ids_of_both_halves_by_their_first_statement_and_the_record_s_one_gene(tmp_path,
                                                                                                  monkeypatch):
    """The ids of both halves per cell of the tables `first_speaks` and `record_one_successor` are the counts' (an
    instrument's measure), not the tables'."""
    import types

    from idtrack_reproducibility.experiments.contests import counts as CN

    monkeypatch.setattr(CN.CFG, "get", lambda: types.SimpleNamespace(experiments=str(tmp_path)))
    ref = os.path.join(tmp_path, "contests", "L", "reference")
    os.makedirs(ref)
    cols = ["gene_id", "read", "target", "set", "relation", "own_listed", "record", "content", "candidates", "place",
            "keys", "first_reach", "votes", "nearest", "keys_by", "top", "transcripts", "place_compared"]
    base = dict(read=3, target=9, set="retired", relation="same", own_listed=0, candidates="", keys="", first_reach="",
                votes="", nearest="", keys_by="", top="one_gene:", transcripts=0, place_compared=1, content="",
                place="")
    _write(os.path.join(ref, "org.tsv.gz"), cols, [dict(base, gene_id="G1", record="B", place="B"),
                                                  dict(base, gene_id="G2", record="B;C"),
                                                  dict(base, gene_id="G3", record="", content="C"),
                                                  dict(base, gene_id="G4", record="")])
    with open(os.path.join(ref, "org_census.json"), "w") as f:
        f.write('{"census": {"relations": {}}}')
    with open(os.path.join(ref, "org_listed.tsv"), "w") as f:
        f.write("organism\tread\ttarget\trelation\n")
    with open(os.path.join(ref, "org_forks.tsv"), "w") as f:
        f.write("organism\tlevel\trelation\tsize\tforks\n")
    CN.run("L", ["org"])
    out = os.path.join(tmp_path, "contests", "L", "counts")
    with open(os.path.join(out, "first_speaks.tsv")) as f:
        got = {r["first_speaks"]: r["retired"] for r in csv.DictReader(f, delimiter="\t")}
    assert got == {"record_one_gene": "1", "record_several": "1", "content_one_gene": "1", "none": "1"}
    with open(os.path.join(out, "record_one_successor.tsv")) as f:
        got = [(r["place"], r["content"], r["retired"]) for r in csv.DictReader(f, delimiter="\t")]
    assert got == [("the record's gene", "silent", "1")]


# --- an organism held out ----------------------------------------------------------------------------------------


def test_the_held_out_line():
    assert CT.line_verdict(29, 29).startswith("under 30")
    assert CT.line_verdict(40, 40) == "holds at the bar"
    assert CT.line_verdict(20, 40) == "fails"
    assert CT.line_verdict(37, 40) == "measured, short of the bar"


def test_a_held_out_organism_judges_both_halves_once(tmp_path):
    opened, sealed = _units(2)
    header = ["gene_id", "fold", "last_release", "retired", "reference_at_last", "committee", "d_id", "a_id"] + [
        f"{x}_{c}" for x in "da" for c in ("status", "gene", "gene_alive", "coexist", "coexist_named")]
    base = dict(last_release=3, retired=1, reference_at_last=1, committee="ZFIN_ID", d_id="", a_status="approved",
                a_gene="X", a_gene_alive=1, a_coexist=0, a_coexist_named=0)
    rows = [dict(base, gene_id=f"G{i}", a_id=u, fold=FO.fold(u)) for i, u in enumerate(opened + sealed)]
    path = os.path.join(tmp_path, "ensembl_ids_org.tsv.gz")
    _write(path, header, rows)
    t = TR.committees(path, 9)
    assert len(t.rows) == 4 and sorted(x.half for x in t.rows.values()) == ["open", "open", "sealed", "sealed"]
    assert {(x.unit, x.half) for x in t.rows.values()} == {(u, FO.fold(u)) for u in opened + sealed}


def test_the_organism_held_out_writes_its_outcomes_into_sealed_files_alone(tmp_path, monkeypatch):
    """Nothing was developed on the organism held out: every half of its outcomes, its judged and listed units and its
    line lie in the sealed files; its published outcome files hold the rows that judge nothing."""
    import csv
    import types

    opened, sealed = _units(20)
    monkeypatch.setattr(CT.CFG, "get", lambda: types.SimpleNamespace(experiments=str(tmp_path)))
    ref = os.path.join(tmp_path, "contests", "L", "reference")
    os.makedirs(ref)
    cols = ["gene_id", "read", "target", "set", "relation", "own_listed", "record", "content", "candidates", "place",
            "keys", "first_reach", "votes", "nearest", "keys_by", "top", "transcripts", "place_compared"]
    _write(os.path.join(ref, "danio_rerio.tsv.gz"), cols,
           [dict(gene_id=u, read=3, target=9, set="retired", relation="chain", own_listed=0, record="B;C",
                 content="", candidates="", place="", keys="", first_reach="", votes="", nearest="B:identical",
                 keys_by="", top="one_gene:", transcripts=0, place_compared=1) for u in opened + sealed])
    header = ["gene_id", "fold", "last_release", "retired", "reference_at_last", "committee", "d_id", "a_id"] + [
        f"{x}_{c}" for x in "da" for c in ("status", "gene", "gene_alive", "coexist", "coexist_named")]
    base = dict(last_release=3, retired=1, reference_at_last=1, committee="ZFIN_ID", d_id="", a_status="approved",
                a_gene="B", a_gene_alive=1, a_coexist=0, a_coexist_named=0)
    _write(os.path.join(tmp_path, "ensembl_ids_danio_rerio.tsv.gz"), header,
           [dict(base, gene_id=u, a_id=f"Z{u}", fold=FO.fold(f"Z{u}")) for u in opened + sealed])
    CT.held_out("L", "danio_rerio", str(tmp_path))
    out = os.path.join(tmp_path, "contests", "L", "held_out", "danio_rerio")
    assert not os.path.exists(os.path.join(out, "line.tsv"))
    with open(os.path.join(out, "line_sealed.tsv")) as f:
        lines = list(csv.DictReader(f, delimiter="\t"))
    near = next(x for x in lines if x["rule"] == "nearest_place_as_separator" and x["relation"] == "chain")
    assert (near["half"], near["judged"], near["right"]) == ("both", "40", "40")
    for name in os.listdir(os.path.join(out, "outcomes")):
        with open(os.path.join(out, "outcomes", name)) as f:
            halves = {r.get("half", "") for r in csv.DictReader(f, delimiter="\t")}
        assert halves <= {""} if not name.endswith("_sealed.tsv") else halves <= set(FO.HALVES) | {""}, name
        if not name.endswith("_sealed.tsv"):  # the rows that judge nothing, with no count of units
            with open(os.path.join(out, "outcomes", name)) as f:
                assert f.readline().rstrip("\n").split("\t") == list(CT.JUDGES_NOTHING), name
    assert sorted(os.listdir(os.path.join(out, "units"))) == sorted(f"{c.name}_sealed.tsv" for c in CT.CONTESTS)
    assert all(n.endswith("_sealed.tsv") for n in os.listdir(os.path.join(out, "listed")))


def test_the_committee_s_merges_are_followed_and_a_deletion_is_withdrawn():
    from idtrack_reproducibility.experiments.authority_record import held_out as HO

    pairs, history = {"Z3": "E3"}, {"Z1": "Z2", "Z2": "Z3", "Z4": ""}
    assert HO.follow("Z1", history, pairs) == ("Z3", "merged")
    assert HO.follow("Z3", history, pairs) == ("Z3", "approved")
    assert HO.follow("Z4", history, pairs) == ("", "withdrawn")
    assert HO.follow("Z5", history, pairs) == ("Z5", "absent")


def test_ensembl_s_stored_tables_are_read_without_the_package(tmp_path):
    import json

    import h5py
    import numpy as np

    from idtrack_reproducibility.experiments.authority_record import held_out as HO

    path = os.path.join(tmp_path, "t.h5")
    with h5py.File(path, "w") as f:
        f.attrs["columns"], f.attrs["tags"] = json.dumps(["gene_id", "stable_id"]), json.dumps(["int64", "text"])
        f["c0"] = np.array([1, 2])
        blob = "AB".encode()
        f["c1.blob"], f["c1.offsets"], f["c1.codes"] = np.frombuffer(blob, np.uint8), np.array([0, 1, 2]), np.array([1, 0])
    t = HO.read_stored_table(path)
    assert t["gene_id"].tolist() == [1, 2] and t["stable_id"].tolist() == ["B", "A"]


def test_the_nearest_place_is_withdrawn_and_keys_wait_as_a_challenger(tmp_path):
    opened, _ = _units(40)
    com = TR.Table("committees", {(u, 3, 9): TR.Truth("one", "B", u) for u in opened}, collections.Counter())
    reference = {"org": []}
    for u in opened:
        x = _reference_unit(u, ["B", "C"], [], relation="chain")
        x["votes"], x["nearest"] = {}, {"B": "identical"}
        reference["org"].append(x)
    out, _ = _run("nearest_place_as_separator", reference, {("committees", "org"): com})
    for rel in CT.RELATIONS:
        total = total_of(out[rel])
        assert total["word"] == "no" and total["kind"] == CT.WITHDRAWN
    assert total_of(out["chain"])["as_challenger_0.90"] == "decides"  # the measurement stays printed
    keyed = _reference_unit("G", ["B", "C"], [])
    keyed["keys"] = ["C"]
    assert CT.keys_as_separator(keyed)[:2] == ("keys", "C") and CT.BY_NAME["keys_as_separator"].run
    assert all(w == "tie" for w in CT.BY_NAME["content_and_place_differ"].words.values())


def test_keys_through_a_committee_s_record_are_never_judged_by_the_committees(tmp_path):
    opened, _ = _units(40)
    com = TR.Table("committees", {(u, 3, 9): TR.Truth("one", "C", u) for u in opened}, collections.Counter())
    for database, judged in (("CommitteeDB", 0), ("NCBI", 40)):
        reference = {"org": []}
        for u in opened:
            x = _reference_unit(u, ["B", "C"], [])
            x["keys"], x["keys_by"] = ["C"], {"C": {database}}
            reference["org"].append(x)
        out, _ = CT.run_contest(CT.BY_NAME["keys_as_separator"], reference, {("committees", "org"): com}, {}, "cmd",
                                "commit", "label", {"org": "CommitteeDB"})
        row = next(r for r in out["same"] if r["organism"] == "org" and r["truth"] == "committees")
        assert row["judged"] == judged and row["dropped_forbidden_cell"] == 40 - judged
    assert total_of(out["same"])["as_challenger_0.90"] == "decides"  # measured; the word is `no`


def test_the_second_and_third_exceptions_are_read_from_the_statements():
    u = _reference_unit("G", ["R"], ["C"])
    u["place"] = ["C"]
    assert CT.second_origin(u)[:2] == ("with_place", "C")
    u["keys"] = ["C"]
    assert CT.second_origin(u)[0] == "with_place_and_keys" and CT.place_and_keys(u) is None  # content speaks
    v = _reference_unit("G", ["R"], [])
    v["place"], v["keys"] = ["P"], ["P"]
    assert CT.place_and_keys(v)[:3] == ("place_and_keys", "P", ["R"])
    v["keys"] = ["Q"]
    assert CT.place_and_keys(v) is None and CT.second_origin(v) is None


def _fresh_reference(genes, holder_votes, transcripts=4, relation="same"):
    out = []
    for g in genes:
        u = _reference_unit(g, [g], ["H"], kind="listed", own=True, relation=relation)
        u["votes"], u["transcripts"] = {g: transcripts - holder_votes, "H": holder_votes}, transcripts
        out.append(u)
    return out


def test_the_first_exception_on_fresh_genes_by_both_wordings():
    from idtrack_reproducibility.experiments.contests import tables as TB

    opened, sealed = _units(50)
    reference = {"org": _fresh_reference(opened[:45] + sealed[:3], 3) + _fresh_reference(opened[45:], 2)}
    # 45 ids: H holds 3 of 4 (both wordings); 5 ids: H holds 2 of 4 and the id 2 (neither wording: no unique top)
    for u in reference["org"][48:]:
        u["content"] = []
    rows = {(u, 3, 9): TR.Truth("one", "H", u) for u in opened}
    t = TR.Table("molecules", rows, collections.Counter(), {(u, 3, 9) for u in sealed[:3]})
    before = {"org": {(opened[0], 1, 9)}}  # judged by a library of the earlier measurement: not fresh
    cells, units = TB.first_exception_fresh(reference, {("molecules", "org"): t}, before, ["org"])
    for wording in TB.WORDINGS:
        row = {r["half"]: r for r in cells if r["organism"] == "org" and r["wording"] == wording
               and r["relation"] == "same"}
        assert (row["open"]["units"], row["open"]["judged"], row["open"]["holder_right"]) == (44, 44, 44)
        assert (row["sealed"]["units"], row["sealed"]["judged"], row["both"]["units"]) == (3, 0, 47)
        total = {r["half"]: r for r in cells
                 if r["organism"] == "all" and r["wording"] == wording and r["relation"] == "same"}
        assert total["open"]["outcome_0.90"] == "decides" and total["sealed"]["outcome_0.90"] == "not_run"
        assert {x["word"] for x in total.values()} == {"holder"}
    assert opened[0] not in {x["gene_id"] for x in units} and {x["half"] for x in units} == {"open"}
    # (ii) alone: H holds exactly half -> not more than half; (i) holds where H holds more than the id
    reference = {"org": _fresh_reference(opened[:40], 2, transcripts=4)}
    for u in reference["org"]:
        u["votes"]["X"], u["votes"][u["gene_id"]] = 0, 1
    cells, _ = TB.first_exception_fresh(reference, {("molecules", "org"): t}, {}, ["org"])
    got = {r["wording"]: r.get("units") for r in cells
           if r["organism"] == "org" and r["half"] == "open" and r["relation"] == "same"}
    assert got == {"strictly_more_than_the_id": 40, "more_than_half": 0}  # every relation, whatever units there are


def test_every_contest_step_s_arguments_reach_its_mode(monkeypatch):
    """Each step that runs `contest` parses with its declared arguments alone and reaches the mode it names: an
    argument is required only by the modes that read it (the continued fresh test reads no committees' tables)."""
    import re

    from idtrack_reproducibility.experiments.contests import steps as CS

    reached = []
    for mode in ("fresh_continued", "held_out", "run"):
        monkeypatch.setattr(CT, mode, lambda *a, _m=mode, **k: reached.append(_m))
    for step in (s for s in CS.STEPS if s.module == ".contest"):
        reached.clear()
        CT.main([re.sub(r"\{[a-z_:]+\}", "x", a) for a in step.args])
        assert reached and set(reached) == {step.name if step.name != "contests" else "run"}, step.name
    with pytest.raises(SystemExit):
        CT.main(["--label", "x", "--organism", "x"])  # the contests themselves read the committees' tables


def test_the_fresh_test_continued_is_a_step_and_leaves_out_every_half_held_out(monkeypatch):
    """The continued fresh test is a declared step; its counts, which decide where it is judged, read the units of
    the open half alone (every half `fold.held_out` left out, the exercise's `withheld` with them); it is judged at
    that library, counts no library after it, and its cells lie on three halves for the twins."""
    from idtrack_reproducibility.experiments.contests import steps as CS
    from idtrack_reproducibility.experiments.contests import tables as TB

    step = next(s for s in CS.STEPS if s.name == "fresh_continued")
    assert "--fresh-continued" in step.args and "--judge" in step.args and step.package
    assert all(w.startswith("{label}/fresh_continued/") for w in step.writes)
    opened, sealed = _units(50)
    withheld = sealed[10:20]  # in the exercise `split`, sealed units are withheld (as the molecules' table marks them)
    units = _fresh_reference(opened[:40] + sealed[:10] + withheld, 3)
    tables = {}

    def molecules(folder, target, belongs, libraries_only=None):  # every unit judged from the second library on
        n = len(libraries_only)
        rows = {(u, 3, 9): TR.Truth("one", "H", u) for u in opened[:40] + sealed[:10] + withheld} if n > 2 else {}
        halves = {(u, 3, 9): (u, "open" if u in opened else FO.WITHHELD if u in withheld else "sealed")
                  for u, _r, _t in rows}
        tables[n] = TR.Table("molecules", rows, collections.Counter(), {k for k, v in halves.items()
                                                                          if v[1] == "sealed"}, halves)
        return tables[n]
    monkeypatch.setattr(TR, "molecules", molecules)
    counts, cells, judged = TB.fresh_continued(units, "m", 9, None, ["B"], ["L0", "L1", "L2", "L3"], judge=True,
                                               organism="homo_sapiens")
    # the first library judges nothing; at the second the open half's 40 judged units reach 35: judged there
    assert [r["library"] for r in counts] == ["L0", "L1"] and [r["judged_here"] for r in counts] == [0, 1]
    assert (counts[1][f"{TB.WORDINGS[0]}_same_units"], counts[1][f"{TB.WORDINGS[0]}_same_judged"]) == (40, 40)
    row = {(r["wording"], r["half"]): r for r in cells if r["relation"] == "same"}
    # (outside the exercise `fold.halves` puts a unit of any half but the open one on the sealed side)
    assert (row[(TB.WORDINGS[0], "open")]["judged"], row[(TB.WORDINGS[0], "sealed")]["judged"]) == (40, 20)
    assert {r["judged_at"] for r in cells} == {"L1"} and {r["half"] for r in cells} == set(FO.HALVES)
    pub, held = CT.split(cells, ["homo_sapiens"])
    assert {r["half"] for r in pub} == {"open"} and {r["half"] for r in held} == {"sealed", "both"}
    assert {u["gene_id"] for u in CT.split(judged, ["homo_sapiens"])[0]} == set(opened[:40])


def test_the_identical_place_where_the_record_ends_judged_by_molecules_through_a_chain_only():
    from idtrack_reproducibility.experiments.contests import tables as TB

    opened, _ = _units(4)
    reference = {"org": []}
    for i, g in enumerate(opened):
        u = _reference_unit(g, [], [], kind="listed", relation="chain" if i < 3 else "same")
        u["place"] = ["P"] if i != 2 else []
        reference["org"].append(u)
    recs = [dict(library=lib, a="3", b="9", gene_id=g, fold="open", judged="True", record="none",
                 top_gene="P" if g != opened[1] else "Q", place_gene="P;Q" if g == opened[0] else "P", molecules="50")
            for lib in ("L1", "L2") for g in opened]
    recs.append(dict(library="L1", a="3", b="9", gene_id=opened[0], fold="open", judged="False", record="none",
                     top_gene="P", place_gene="P", molecules="5"))
    t = TR.Table("molecules", {(g, 3, 9): TR.Truth("one", "P", g) for g in opened}, collections.Counter())
    rows, units = TB.place_where_record_ends_by_molecules(reference, {"org": recs}, {("molecules", "org"): t})
    l1 = {r["relation"]: r for r in rows if r["library"] == "L1" and r["half"] == "open"}
    assert (l1["chain"]["units"], l1["chain"]["rule_speaks"], l1["chain"]["rule_top"]) == (3, 2, 1)
    assert l1["chain"]["recount_place_names"] == 2 and l1["chain"]["recount_place_top"] == 1
    assert l1["same"]["rule_speaks"] == 1 and l1["same"]["rule_top"] == ""  # within one assembly: reach only
    distinct = {r["relation"]: r for r in rows if r["library"].startswith("distinct") and r["half"] == "open"}
    assert distinct["chain"]["units"] == 3 and distinct["chain"]["rule_right"] == 2  # not 2 libraries added
    assert len(units) == 8


def test_content_where_the_record_is_silent_by_the_place_of_its_gene_and_the_line_on_apart(tmp_path):
    opened, _ = _units(40)
    com = TR.Table("committees", {(u, 3, 9): TR.Truth("one", "W", u) for u in opened}, collections.Counter())
    reference = {"org": []}
    for u in opened:
        x = _reference_unit(u, [], ["C"])
        x["nearest"] = {"C": "apart"}
        reference["org"].append(x)
    out, _ = _run("content_where_record_silent", reference, {("committees", "org"): com})
    cell = next(r for r in out["same"] if r["truth"] == "committees" and r["organism"] == "org")
    assert cell["cls"] == "apart" and cell["line"] == "fails" and cell["statement_could_not_name"] == 40
    total = total_of(out["same"], "apart")
    assert total["word"] == "no" and total["kind"] == CT.RULE
    x = _reference_unit("G", [], ["C"])
    assert CT.content_where_record_silent(x)[0] == "not_comparable"


def test_the_scheme_rules_are_judged_by_the_lead_variants_on_three_halves(tmp_path, monkeypatch):
    from idtrack_reproducibility.experiments.contests import tables as TB
    from idtrack_reproducibility.experiments.uc_gwas import score as GS

    genes = GS.Genes({"ON": ("1", 100, 200), "NEAR": ("1", 600, 700), "FAR": ("2", 10, 20)})
    path = os.path.join(tmp_path, "units.tsv.gz")
    header = ["pmid", "string", "positions", "held_out"]
    rows = [dict(pmid=f"P{i}", string=f"LOC{i}", positions="1:150|1:300", held_out="0") for i in range(40)]
    rows.append(dict(pmid="SEALED", string="LOC99", positions="1:150", held_out="1"))
    _write(path, header, rows)
    readings = [dict(pmid=f"P{i}", string=f"LOC{i}", relation="same", scheme="NCBI_label", database="EntrezGene",
                     genes="ON" if i < 30 else "NEAR" if i < 35 else "FAR" if i < 38 else "") for i in range(40)]
    readings.append(dict(pmid="SEALED", string="LOC99", relation="same", scheme="NCBI_label", database="EntrezGene",
                         genes="ON"))
    _seen(monkeypatch, [], "uc_gwas")
    out, units = TB.scheme_rules(readings, path, genes)
    rows = {r["half"]: r for r in out if r["cls"] == "every reading"}
    row = rows["open"]
    assert (row["units"], row["judged"], row["names_none"], row["judged_units"]) == (40, 38, 2, 38)
    assert (row["right_on"], row["right_nearest"], row["right_within_1mb"]) == (30, 30, 35)
    assert (rows["sealed"]["units"], rows["sealed"]["right_on"], rows["both"]["units"]) == (1, 1, 41)
    assert row["word"] == "read" and {u["half"] for u in units if u["pmid"] == "SEALED"} == {"sealed"}
    _seen(monkeypatch, ["SEALED"], "uc_gwas")
    rows = {r["half"]: r for r in TB.scheme_rules(readings, path, genes)[0] if r["cls"] == "every reading"}
    assert (rows["sealed"]["units"], rows["sealed"]["left_out_seen"], rows["both"]["units"]) == (0, 1, 40)


def test_keys_on_the_organism_held_out_hold_only_where_every_relation_of_thirty_holds():
    def line(rel, right, n):
        return dict(rule=CT.KEYS_RULE, relation=rel, judged=n, right=right, verdict=CT.line_verdict(right, n))

    assert CT.organism_line([line("chain", 50, 50), line("none", 3, 10)]) == "holds"
    assert CT.organism_line([line("chain", 50, 50), line("none", 27, 30)]) == "does not hold"  # short of the bar
    assert CT.organism_line([line("chain", 20, 20)]) == "does not hold"  # under 30 judged units
    assert CT.organism_line([]) == "does not hold"
    spec = dataclasses.replace(CT.BY_NAME[CT.KEYS_RULE], kind=CT.NOT_SHOWN, words={r: "no" for r in CT.RELATIONS},
                               as_challenger=True)
    opened, _ = _units(40)
    com = TR.Table("committees", {(u, 3, 9): TR.Truth("one", "C", u) for u in opened}, collections.Counter())
    reference = {"org": []}
    for u in opened:
        x = _reference_unit(u, ["B", "C"], [])
        x["keys"], x["keys_by"] = ["C"], {"C": {"NCBI"}}
        reference["org"].append(x)
    out, _ = CT.run_contest(spec, reference, {("committees", "org"): com}, {}, "cmd", "commit", "label", {})
    total = total_of(out["same"])
    assert total["word"] == "no" and total["as_challenger_0.90"] == "decides" and total["kind"] == CT.NOT_SHOWN


def test_a_key_passes_where_one_id_leaves_it_and_another_takes_it_at_the_next_release():
    from idtrack_reproducibility.experiments.contests import keys_continuity as KC

    bit = lambda *rs: sum(1 << r for r in rs)  # noqa: E731
    found = KC.steps({"A": bit(1, 2), "B": bit(3), "C": bit(1, 2, 3)}, [1, 2, 3])
    assert found == [(2, 3, ["A"], {"B"})]  # C holds it throughout: no pass
    assert KC.steps({"A": bit(1)}, [1, 2]) == [] and KC.steps({"A": bit(1), "B": bit(1)}, [1, 2]) == []
    assert KC.shared_own([bit(1, 2), bit(2)]) and not KC.shared_own([bit(1), bit(2)])


def test_each_database_is_judged_as_a_key_where_the_matrix_allows():
    from idtrack_reproducibility.experiments.contests import tables as TB

    opened, _ = _units(40)
    com = TR.Table("committees", {(u, 3, 9): TR.Truth("one", "K", u) for u in opened}, collections.Counter())
    reference = {"org": []}
    for i, u in enumerate(opened):
        x = _reference_unit(u, [], [])
        x["keys"], x["keys_by"] = ["K"], {"K": {"CommitteeDB", "NCBI"} if i < 5 else {"NCBI"}}
        reference["org"].append(x)
    rows = TB.keys_by_database(reference, {("committees", "org"): com}, {"org": "CommitteeDB"})
    assert [r["half"] for r in rows] == list(FO.HALVES)
    row = rows[0]  # the committee's own record is never judged by the committees; NCBI's where it is not there
    assert (row["database"], row["judged"], row["alone_judged"]) == ("NCBI", 35, 35)


def test_the_contests_read_the_recount_s_retired_units_of_their_own_run():
    from idtrack_reproducibility.experiments.contests import steps as CS
    step = [s for s in CS.STEPS if s.name == "contests"][0]
    assert step.args[step.args.index("--retired") + 1] == "{experiments}/recount/retired/{label}"
    assert "recount:retired" in step.after and "experiments/recount/retired" in step.reads
