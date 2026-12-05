"""The closed list of sealed units seen before the freeze (experiments/seen.tsv) and its reader (experiments/fold.py):
its columns, its units sealed by each experiment's fold and written as that fold computes them, and its size, so that
a later edit is seen."""
import csv
import re
from collections import Counter

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import spine as S

# rows per experiment, as the list was closed before the opening
ROWS = {"authority_record": 17, "connected": 2, "crossmodal": 31, "expression_twice": 187, "joins": 1, "knowledge": 2,
        "portal": 1, "rebuild": 1, "record": 1, "recount": 187, "sequence": 27, "survey": 17, "tools": 1,
        "uc_gwas": 2, "uc_lists": 3, "uc_models": 5}

GENE = r"ENS[A-Z]*G\d{11}"
UNIT = {  # the form of each experiment's unit (its document, "The fold")
    "sequence": GENE, "record": GENE, "joins": GENE, "portal": GENE, "rebuild": GENE, "tools": GENE,
    "recount": GENE, "expression_twice": GENE,
    "authority_record": r"(?:HGNC|MGI|NCBIGene):\d+", "knowledge": r"HGNC:\d+",
    "survey": rf"GSE\d+|{GENE}", "uc_gwas": r"\d+", "uc_lists": r"[0-9a-f]{64}", "uc_models": r"GSE\d+|[a-z0-9_]+",
    "connected": r"[A-Z0-9][A-Za-z0-9_.-]*", "crossmodal": r"[A-Za-z0-9_.|-]+",
}


def test_the_list_has_its_columns_and_one_row_per_experiment_and_unit():
    with open(FO.SEEN, newline="") as fh:
        rd = csv.reader(fh, delimiter="\t")
        assert next(rd) == FO.SEEN_COLS
        rows = list(rd)
    assert all(len(r) == len(FO.SEEN_COLS) for r in rows)
    keys = [(r[0], r[1]) for r in rows]
    assert len(set(keys)) == len(keys) and keys == sorted(keys)
    for r in FO.seen_rows():
        what = r["what"].split("; ")
        assert what and set(what) <= set(FO.SEEN_WHAT) and what == [w for w in FO.SEEN_WHAT if w in what], r
        assert re.fullmatch(r"2026-1[12]-\d\d", r["when"]) and r["when"] < "2026-12-05", r
        assert r["source"].strip(), r


def test_every_unit_is_sealed_by_its_experiments_fold_and_written_as_it_computes_it():
    names = set(S.experiment_names())
    for r in FO.seen_rows():
        assert r["experiment"] in names, r
        assert FO.fold(r["unit"]) == "sealed", r
        assert re.fullmatch(UNIT[r["experiment"]], r["unit"]), r


def test_the_list_is_closed():
    assert Counter(r["experiment"] for r in FO.seen_rows()) == ROWS
    assert sum(ROWS.values()) == 485


def test_seen_reads_one_experiments_units(tmp_path):
    p = tmp_path / "seen.tsv"
    p.write_text("\t".join(FO.SEEN_COLS) + "\n" + "a\tu1\tanswer\t2026-11-30\tx\n" + "a\tu2\ttruth\t2026-12-01\ty\n"
                 + "b\tu1\trecords\t2026-12-01\tz\n")
    assert FO.seen("a", path=str(p)) == {"u1", "u2"}
    assert FO.seen("b", path=str(p)) == {"u1"} and FO.seen("c", path=str(p)) == frozenset()
    assert "ENSG00000204628" in FO.seen("record")  # the opening case of the first figure
    assert FO.seen("sequence") <= {r["unit"] for r in FO.seen_rows() if r["experiment"] == "sequence"}


def test_lineage_units_are_drawn_on_the_record_of_the_fold():
    from idtrack_reproducibility.experiments import fold as FO
    R = FO.RECORD_RELEASE
    ev = [("A2", "A2", R - 2), ("A5", "A5", R - 2), ("A9", "A9", R - 1),  # three ids of the record, apart
          ("A5", "A3", R - 1),                                              # a lineage {A3, A5} drawn
          ("A9", "A2", R),                                                 # a later event joins A9 to A2
          ("A5", "B1", R), ("B1", "A4", R + 1),                             # later ids join the drawn lineage
          ("C7", "C6", R), ("A2", "B0", R)]                                 # later ids apart; B0 joins A2 and A9
    u = FO.lineage_units(ev)
    assert u["A2"] == "A2" and u["A9"] == "A9"          # an id of the record never moves
    assert u["A5"] == u["A3"] == "A3"
    assert u["B1"] == u["A4"] == "A3"                   # later ids take the drawn unit they are joined to
    assert u["B0"] == "A2"                              # joined to the units A2 and A9: the smallest
    assert u["C6"] == u["C7"] == "C6"                   # no connection to the record: its own lineage
    assert FO.lineage_units([(o, n, r) for o, n, r in ev if r < R]) == {k: v for k, v in u.items() if k in
                                                                      {"A2", "A3", "A5", "A9"}}


def test_halves_leave_out_the_seen_units_and_count_them():
    from idtrack_reproducibility.experiments import fold as FO
    seen = sorted(FO.seen("sequence"))[0]
    opens = [f"U{i}" for i in range(200) if FO.fold(f"U{i}") == "open"][:3]
    seals = [f"U{i}" for i in range(200) if FO.fold(f"U{i}") == "sealed"][:2]
    rows = [dict(u=u) for u in opens + seals + [seen, seen]]
    got = {h: (len(rr), left) for h, rr, left in FO.halves(rows, "sequence", lambda r: r["u"])}
    assert got == {"open": (3, 0), "sealed": (2, 1), "both": (5, 1)}
    assert FO.judged_units(rows, lambda r: r["u"]) == 6


def test_an_organism_nothing_was_developed_on_holds_out_both_halves():
    from idtrack_reproducibility import config as CFG
    from idtrack_reproducibility.experiments import fold as FO
    assert all(FO.developed_on(o) for o in CFG.ORGANISMS)
    assert not FO.developed_on("rattus_norvegicus")
    assert [FO.held_out(h, "homo_sapiens") for h in FO.HALVES] == [False, True, True]
    assert [FO.held_out(h, "rattus_norvegicus") for h in FO.HALVES] == [True, True, True]
