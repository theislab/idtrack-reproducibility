"""The closed list of sealed units seen before the freeze (experiments/seen.tsv) and its reader (experiments/fold.py):
its columns, its units sealed by each experiment's fold and written as that fold computes them, and its size, so that
a later edit is seen."""
import csv
import hashlib
import os
import re
from collections import Counter

import pandas as pd
import pytest

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import sealed_twin as SV
from idtrack_reproducibility.experiments import spine as S
from idtrack_reproducibility.experiments import stricter as SP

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


# --- the exercises of the sealed half's code (fold.exercise) -------------------------------------------------------

MADE = [f"unit{i}" for i in range(2000)]
# the halves of the made units as the fold was drawn, one letter each: any change of a half fails
MADE_DIGEST = "c652a6c38c81860a213fef54fff66671ef2afb60b1fce59f3677a05fb4b42d77"


def _plain(unit):
    return "sealed" if int(hashlib.sha256((FO.SALT + unit).encode()).hexdigest()[:8], 16) % 2 == 1 else "open"


@pytest.fixture
def setting(tmp_path, monkeypatch):
    """`setting(mode, marker, of_record)`: a configuration with `[fold] exercise = mode` (of a run of record or not)
    and a data root whose marker names `marker` (none: no marker)."""
    for k in list(os.environ):
        if k.startswith("IDTRACK_REPRO_"):
            monkeypatch.delenv(k)

    def make(mode, marker=None, of_record=False):
        cfg = tmp_path / "idtrack-repro.toml"
        cfg.write_text('[data]\nroot = "data"\n' + ("of_record = true\n" if of_record else "")
                       + (f'[fold]\nexercise = "{mode}"\n' if mode else ""))
        (tmp_path / "data").mkdir(exist_ok=True)
        if marker is not None:
            (tmp_path / "data" / FO.MARKER).write_text(marker + "\n")
        monkeypatch.setenv("IDTRACK_REPRO_CONFIG", str(cfg))
        CFG.reset()
    yield make
    CFG.reset()


def test_without_an_exercise_the_fold_is_the_drawn_hash(setting):
    setting(None)
    assert FO.exercise() == ""
    assert all(FO.fold(u) == _plain(u) == FO.drawn(u) for u in MADE + [f"ENSG{i:011d}" for i in range(8000)])
    assert hashlib.sha256("".join(FO.fold(u)[0] for u in MADE).encode()).hexdigest() == MADE_DIGEST
    assert FO.fold_or_none("") == "none"


def test_without_an_exercise_the_writers_choose_as_before(setting):
    setting(None)
    rows = [dict(u=u, h=FO.fold(u)) for u in MADE[:300]]
    got = FO.halves(rows, "nothing", lambda r: r["u"])
    assert [len(x[1]) for x in got] == [sum(r["h"] == "open" for r in rows), sum(r["h"] == "sealed" for r in rows),
                                         len(rows)]
    # the rules these replace, written out: a group is sealed when any member is; a row is held when its half is one
    assert all(FO.of_units(g) == ("sealed" if any(_plain(x) == "sealed" for x in g) else "open")
               for g in (MADE[i:i + 3] for i in range(0, 300, 3)))
    assert FO.of_units([]) == "open"
    df = pd.DataFrame(dict(fold=["open", "sealed", "both", "every"], route=["idtrack"] * 4))
    assert SV.held(df) == [False, True, True, False]
    pub, sealed = SP.split([dict(fold=h) for h in ("open", "sealed", "both")], "homo_sapiens")
    assert [r["fold"] for r in pub] == ["open"] and [r["fold"] for r in sealed] == ["sealed", "both"]


def test_an_exercise_runs_only_in_a_data_root_made_for_it(setting):
    setting("split")
    with pytest.raises(SystemExit, match="does not exist"):
        FO.fold("x")
    setting("split", marker="standin")
    with pytest.raises(SystemExit, match="names 'standin'"):
        FO.exercise()
    setting("sideways", marker="sideways")
    with pytest.raises(SystemExit, match="must be one of"):
        FO.exercise()
    setting("standin", marker="standin")
    assert FO.exercise() == "standin" and all(FO.fold(u) == _plain(u) for u in MADE)


def test_nothing_is_published_from_an_exercise(setting):
    setting("standin", marker="standin")
    with pytest.raises(SystemExit, match="nothing of it is published"):
        S.cmd_publish([], out=lambda *a: None)


def test_the_split_withholds_the_sealed_half_and_splits_the_open_one(setting):
    setting("split", marker="split")
    got = {u: FO.fold(u) for u in MADE}
    assert all((h == FO.WITHHELD) == (_plain(u) == "sealed") for u, h in got.items())
    mock = [h for h in got.values() if h != FO.WITHHELD]
    assert set(mock) == {"open", "sealed"} and 0.45 < mock.count("sealed") / len(mock) < 0.55
    with pytest.raises(ValueError):
        FO.fold("x", salt="another:")
    rows = [dict(u=u) for u in MADE]
    # whatever half a caller passes (here the drawn one, as a column written without the exercise would hold), a
    # sealed unit lies in no half
    for half_of in (None, lambda r: _plain(r["u"]), lambda r: "sealed"):
        out = {h: rr for h, rr, _ in FO.halves(rows, "record", lambda r: r["u"], half_of)}
        assert all(_plain(r["u"]) == "open" for rr in out.values() for r in rr)
        assert len(out["both"]) == len(out["open"]) + len(out["sealed"]) == len(mock)
    assert FO.halves(rows, "record", lambda r: r["u"])[1][2] == 0  # every unit seen is sealed: none left out
    assert FO.of_units([u for u in MADE if _plain(u) == "sealed"][:1] + MADE[:5]) == FO.WITHHELD


def test_a_withheld_row_is_never_published(setting):
    setting("split", marker="split")
    df = pd.DataFrame(dict(fold=["open", "sealed", FO.WITHHELD, "every"]))
    assert SV.held(df) == [False, True, True, False]
    pub, twin = SV.split(df, True)
    assert FO.WITHHELD not in set(pub.fold) and FO.WITHHELD in set(twin.fold)
    pub, sealed = SP.split([dict(fold=FO.WITHHELD)], "homo_sapiens")
    assert not pub and sealed
    assert FO.held_out(FO.WITHHELD) and FO.held_out(FO.WITHHELD, "danio_rerio")


def test_the_sites_that_named_two_halves_carry_the_withheld_one(setting):
    from idtrack_reproducibility.experiments.contests import truths as TR
    setting("split", marker="split")
    sealed = next(u for u in MADE if _plain(u) == "sealed")
    counts = Counter()
    # a column written without the exercise says sealed; the unit is withheld all the same
    assert TR._half(sealed, "sealed", counts) == FO.WITHHELD and counts[FO.WITHHELD] == 1
    opened = next(u for u in MADE if _plain(u) == "open" and FO.fold(u) == "sealed")
    assert TR._half(opened, "open", counts) == "sealed"


def test_a_run_of_record_refuses_every_exercise(setting, capsys):
    from idtrack_reproducibility import check as CH
    setting(None, of_record=True)
    assert FO.record_problems() == [] and FO.exercise() == ""
    setting("split", marker="split", of_record=True)
    assert len(FO.record_problems()) == 2
    with pytest.raises(SystemExit, match="a run of record"):
        FO.fold("x")
    with pytest.raises(SystemExit, match="a run of record"):
        S.cmd_submit([], dry=True, out=lambda *a: None)
    problems = []
    CH.check_experiments(problems)
    assert [p for p in problems if p[1] == "configuration"] == [("experiments", "configuration", m)
                                                                 for m in FO.record_problems()]
    setting(None, marker="standin", of_record=True)  # a marker left in the root alone
    assert FO.record_problems() == [f"a run of record's data root holds no {FO.MARKER} ({CFG.get().root})"]
