"""Experiment `joins`, part A, on the invented history of test_experiment_record's store (no real data, no idtrack)."""
import collections

from idtrack_reproducibility.experiments.joins import alone as AL
from idtrack_reproducibility.experiments.joins import pairs as PA

from test_experiment_record import A, B, C, D, F, G, B0, hist, store  # noqa: F401  (fixtures)


def test_pair_routes(hist):
    P = PA.Pairs(hist, None, None, None)
    cont = P.conts(1)
    info = P.info(1, cont, {})
    rows = P.pair(1, 3, cont, info)
    alone, _ = AL.count(P, 1, 3, cont)
    by = {(r["route"], r["list"]): r for r in rows if r["stratum"] == "all:all" and r["gene_set"] == "all"}
    sym = by[("symbol", "all")]
    assert sym["swapped"] == 1 and sym["kept"] == 1 and sym["lost_replaced"] == 1 and sym["lost_replaced_t2"] == 1
    ra = by[("release_aware", "all")]
    assert ra["kept"] == 3 and ra["lost_replaced_t2"] == 1 and ra["harm"] == 0
    idr = by[("id", "all")]
    assert idr["kept"] == 0 and idr["lost_replaced"] == 3
    al = [r for r in alone if r["list"] == "all" and r["gene_set"] == "all" and r["names"] == "all"][0]
    assert al["shared_names"] == 2 and al["on_other_ids"] == 2 and al["old_id_absent"] == 2


def test_classify_place_classes():
    gene_there = lambda: ("gene_there", ["x"])  # noqa: E731
    assert PA.classify({"x"}, set(), "none", "a", set(), set(), "n", gene_there) == "matched_same_place"
    assert PA.classify({"y"}, set(), "none", "a", set(), set(), "n", gene_there) == "swapped_by_place"
    assert PA.classify(set(), set(), "none", "a", set(), set(), "n", gene_there) == "lost_retired_gene_there"
    assert PA.classify(set(), set(), "none", "a", set(), {"z"}, "n", gene_there) == "lost_left_out_by_filter"
    assert PA.classify(set(), set(), "gene", "a", {"a"}, set(), "", gene_there) == "lost_no_symbol"


def _halves(monkeypatch, seen=()):
    """The fixture's lineages are one sealed lineage (ENSSSCG...001) and G's own (ENSSSCG...007): G is made open, and
    `seen` the units seen before the freeze."""
    from idtrack_reproducibility.experiments import fold as FO
    monkeypatch.setattr(FO, "fold", lambda u, salt=FO.SALT: "open" if u == G else "sealed")
    monkeypatch.setattr(FO, "seen", lambda experiment, path=None: frozenset(seen))


def test_every_route_is_written_on_three_halves_with_its_units(hist, monkeypatch):
    _halves(monkeypatch)
    P = PA.Pairs(hist, None, None, None)
    cont = P.conts(1)
    rows = P.pair(1, 3, cont, P.info(1, cont, {}))
    by = {r["stratum"]: r for r in rows if r["route"] == "id" and r["list"] == "all" and r["gene_set"] == "all"}
    assert (by["fold:open"]["genes"], by["fold:open"]["units"], by["fold:open"]["left_out"]) == (1, 1, 0)
    assert (by["fold:sealed"]["genes"], by["fold:sealed"]["units"]) == (3, 1)
    assert (by["fold:both"]["genes"], by["fold:both"]["units"], by["all:all"]["genes"]) == (4, 2, 4)


def test_the_units_seen_are_left_out_of_the_sealed_half_and_both(hist, monkeypatch):
    _halves(monkeypatch, seen=(A,))  # A's lineage unit: the fixture's one sealed lineage
    P = PA.Pairs(hist, None, None, None)
    cont = P.conts(1)
    rows = P.pair(1, 3, cont, P.info(1, cont, {}))
    by = {r["stratum"]: r for r in rows if r["route"] == "id" and r["list"] == "all" and r["gene_set"] == "all"}
    assert "fold:sealed" not in by
    assert (by["fold:both"]["genes"], by["fold:both"]["units"], by["fold:both"]["left_out"]) == (1, 1, 1)
    assert by["all:all"]["genes"] == 4


def test_idtracks_rows_of_the_sealed_half_are_written_apart(hist, monkeypatch, tmp_path):
    assert PA.sealed_row(dict(route="idtrack", stratum="all:all"))
    assert PA.sealed_row(dict(route="idtrack_recorded", stratum="fold:sealed"))
    assert PA.sealed_row(dict(route="idtrack", stratum="fold:both"))
    assert not PA.sealed_row(dict(route="idtrack", stratum="fold:open"))
    assert PA.sealed_row(dict(route="idtrack", stratum="fold:open"), "an_organism_nothing_was_developed_on")
    assert not PA.sealed_row(dict(route="symbol", stratum="fold:sealed"))
    import gzip
    import os
    from conftest import write_gz
    from idtrack_reproducibility.experiments.record import history as HI
    _halves(monkeypatch)
    ans = tmp_path / "answers"
    ans.mkdir()
    for mode in ("bridges", "recorded"):
        write_gz(str(ans / f"R1_T3_{mode}.tsv.gz"), ["query", "status", "read_at", "fallback", "best", "tie",
                                                     "bridges"], [(A, "converted", 1, 0, D, 0, ""),
                                                                  (G, "converted", 1, 0, D, 0, "")])
    PA.run(hist, None, str(ans), log=lambda *a: None, label="t")
    d = HI.out_dir("joins", hist.org, "t")

    def read(name):
        with gzip.open(os.path.join(d, name), "rt") as fh:
            head = fh.readline().rstrip("\n").split("\t")
            assert head == PA.PAIR_COLS
            return [dict(zip(head, x.rstrip("\n").split("\t"))) for x in fh]
    pub, sealed = read("pairs.tsv.gz"), read("pairs_sealed.tsv.gz")
    assert pub and not any(PA.sealed_row(r) for r in pub)
    assert {r["stratum"] for r in pub if r["route"] == "idtrack"} == {"fold:open"}
    assert sealed and all(PA.sealed_row(r) for r in sealed)
    assert {"fold:sealed", "fold:both", "all:all"} <= {r["stratum"] for r in sealed}
    assert {r["stratum"] for r in pub if r["route"] == "symbol"} >= {"fold:open", "fold:sealed", "fold:both"}


def test_the_published_tables_stamp_no_time_and_follow_a_sorted_order(hist, monkeypatch):
    """No gzip header holds a time, and the rows of a pair follow the sorted strata and symbols, never a set's order."""
    import gzip
    import os

    from idtrack_reproducibility.experiments.record import history as HI
    _halves(monkeypatch)
    PA.run(hist, None, None, log=lambda *a: None, label="t")
    AL.run(hist, log=lambda *a: None)
    d = HI.out_dir("joins", hist.org, "t")
    assert not {"lists_alone.tsv.gz", "lists_alone_symbols.tsv.gz"} & set(os.listdir(d))
    for name in ("pairs.tsv.gz", "pairs_sealed.tsv.gz", "../lists_alone.tsv.gz", "../lists_alone_symbols.tsv.gz"):
        with open(os.path.join(d, name), "rb") as fh:
            assert fh.read(8)[4:8] == b"\0\0\0\0", name
    with gzip.open(os.path.join(d, "pairs.tsv.gz"), "rt") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        rows = [dict(zip(head, x.rstrip("\n").split("\t"))) for x in fh]
    for pair in {(r["r1"], r["r2"]) for r in rows}:
        keys = [(r["list"], r["gene_set"], r["stratum"], r["route"]) for r in rows if (r["r1"], r["r2"]) == pair]
        assert len(keys) > 1
        by_list = collections.defaultdict(list)
        for k in keys:
            by_list[k[0]].append(k[1:])
        assert all(v == sorted(v, key=lambda x: (x[0], tuple(x[1].split(":", 1)), x[2])) for v in by_list.values())
    P = PA.Pairs(hist, None, None, None)
    cont = P.conts(1)
    _, syms = AL.count(P, 1, 3, cont)
    for which in ("all", "vendor"):
        got = [r["symbol"] for r in syms if r["list"] == which]
        assert got == sorted(got)


def test_the_count_from_the_lists_alone_is_a_step_that_reads_no_answer_of_idtrack():
    """The two files of the count from the lists alone are written by a step that reads no answer of IDTrack and waits
    for none, so that they are independent of IDTrack by declaration (`spine.reads_package`); `pairs` writes neither."""
    from idtrack_reproducibility.experiments import spine as S

    d = S.declaration("joins")
    us = S.units(["joins", "record"])
    alone = [p for p in d.PUBLISH if "lists_alone" in p]
    assert sorted(alone) == ["{organism}/lists_alone.tsv.gz", "{organism}/lists_alone_symbols.tsv.gz"]
    for pat in alone:
        writers = S.writers_of("joins", pat, us)
        assert writers and {w.step.name for w in writers} == {"lists_alone"}
        assert not any(S.reads_package(w, us) for w in writers)
    pairs = next(s for s in d.STEPS if s.name == "pairs")
    assert not any("lists_alone" in w for w in pairs.writes)


def test_the_pairs_step_declares_every_file_it_writes():
    """`pairs.run` writes the three tables and the run's record into the label's folder; the step declares each (the
    step runs whole: no shard's suffix)."""
    import inspect
    import re

    from idtrack_reproducibility.experiments import spine as S
    from idtrack_reproducibility.experiments.joins import pairs as PA

    src = inspect.getsource(PA.run)
    tables = re.search(r'names = tuple\(f"\{n\}\{suffix\}\.tsv\.gz" for n in \(([^)]*)\)\)', src).group(1)
    made = {f"{n.strip().strip(chr(34))}.tsv.gz" for n in tables.split(",")}
    made |= {f"{n}.json" for n in re.findall(r'f"(\w+)\{suffix\}\.json"', src)}
    assert made == {"pairs.tsv.gz", "lines.tsv.gz", "pairs_sealed.tsv.gz", "run.json"}
    pairs = next(s for s in S.declaration("joins").STEPS if s.name == "pairs")
    assert set(pairs.writes) == {f"{{organism}}/{{label}}/{f}" for f in made}
