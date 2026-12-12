"""The closed list of sealed units seen before the freeze (experiments/seen.tsv) and its reader (experiments/fold.py):
its columns, its units sealed by each experiment's fold and written as that fold computes them, and its size, so that
a later edit is seen."""
import csv
import gzip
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
from idtrack_reproducibility.harness import harness_lib as H

# rows per experiment, as the list was closed before the opening
ROWS = {"authority_record": 16, "connected": 2, "crossmodal": 31, "expression_twice": 187, "joins": 1, "knowledge": 2,
        "portal": 1, "rebuild": 1, "record": 1, "recount": 187, "sequence": 27, "survey": 17, "tools": 1,
        "uc_gwas": 2, "uc_lists": 3, "uc_models": 7}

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
        assert re.fullmatch(r"2026-1[12]-\d\d", r["when"]) and r["when"] <= "2026-12-05", r
        assert r["source"].strip(), r


def test_every_unit_is_sealed_by_its_experiments_fold_and_written_as_it_computes_it():
    names = set(S.experiment_names())
    for r in FO.seen_rows():
        assert r["experiment"] in names, r
        assert FO.fold(r["unit"]) == "sealed", r
        assert re.fullmatch(UNIT[r["experiment"]], r["unit"]), r


def test_the_list_is_closed():
    assert Counter(r["experiment"] for r in FO.seen_rows()) == ROWS
    assert sum(ROWS.values()) == 486


def test_the_models_deposits_whose_dating_was_shown_leave_the_sealed_half_and_both():
    """Two deposits of the models' use case whose lists' dating was shown during a rehearsal are on the list: every
    count of the sealed half and of both leaves them out; the third sealed deposit stays in."""
    rows = [dict(unit=u) for u in ("GSE182434", "GSE185427", "GSE124731")]
    assert all(FO.fold(r["unit"]) == "sealed" for r in rows)
    (_, o, _), (_, s, left), (_, b, left_b) = FO.halves(rows, "uc_models", lambda r: r["unit"])
    assert not o and [r["unit"] for r in s] == [r["unit"] for r in b] == ["GSE124731"] and left == left_b == 2


def test_seen_reads_one_experiments_units(tmp_path):
    p = tmp_path / "seen.tsv"
    p.write_text("\t".join(FO.SEEN_COLS) + "\n" + "a\tu1\tanswer\t2026-11-30\tx\n" + "a\tu2\ttruth\t2026-12-01\ty\n"
                 + "b\tu1\trecords\t2026-12-01\tz\n")
    assert FO.seen("a", path=str(p)) == {"u1", "u2"}
    assert FO.seen("b", path=str(p)) == {"u1"} and FO.seen("c", path=str(p)) == frozenset()
    assert "ENSG00000204628" in FO.seen("record")  # the opening case of the first figure
    assert FO.seen("sequence") <= {r["unit"] for r in FO.seen_rows() if r["experiment"] == "sequence"}


# The form of the unit each experiment's code draws its fold by (docs/fold.md, "What a unit is"), where it has one
# shape: a lineage is the smallest Ensembl gene id of the ids joined, unversioned; a committee's identifier keeps its
# prefix; the association use case's paper is the GWAS Catalog's bare PubMed number, the lncRNA use case's `PMID:<n>`.
LINEAGE = r"ENS[A-Z]*G\d{11}"
UNIT_FORMS = {
    **dict.fromkeys(("expression_twice", "joins", "portal", "rebuild", "record", "recount", "sequence", "tools"),
                    LINEAGE),
    "authority_record": r"(?:HGNC|NCBIGene):\d+",
    "knowledge": r"HGNC:\d+",
    "uc_gwas": r"\d+",
    "uc_lncrna": r"PMID:\d+|[A-Z]+:[\w.]+",
    "survey": r"GSE\d+|E-[A-Z]+-\d+|" + LINEAGE,  # a series or accession; the opening instance's genes
    "uc_lists": r"[0-9a-f]{64}|GSE\d+",  # a vendor's list or a published table by its checksum; a deposit's series
    "connected": r"[OPQ]\d[A-Z\d]{3}\d(?:-\d+)?|[A-NR-Z]\d(?:[A-Z][A-Z\d]{2}\d){1,2}(?:-\d+)?",
}
"""The experiments whose seen units have no single shape (crossmodal's tasks' units, uc_models' screens and models)
are held by the count of each seen unit found among the units their tables draw."""


def test_every_seen_unit_is_in_the_form_its_experiments_code_draws_by():
    rows = FO.seen_rows()
    bad = [(r["experiment"], r["unit"]) for r in rows if r["experiment"] in UNIT_FORMS
           and not re.fullmatch(UNIT_FORMS[r["experiment"]], r["unit"])]
    assert not bad
    assert {r["experiment"] for r in rows} - set(UNIT_FORMS) == {"crossmodal", "uc_models"}
    assert re.fullmatch(UNIT_FORMS["uc_gwas"], "15761122") and not re.fullmatch(UNIT_FORMS["uc_gwas"], "PMID:15761122")


def test_every_seen_row_is_found_or_no_unit_of_this_run(tmp_path):
    """The check of the list against the run's tables puts every row in one of two classes, printed apart: `found`
    (a unit the run's tables draw) or `no unit of this run` (a thing seen that leaves nothing out). It reads the tables
    of every experiment on the list, and never a sealed file."""
    from idtrack_reproducibility.experiments import seen_check as SC
    assert {r["experiment"] for r in FO.seen_rows()} <= set(SC.TABLES) | set(SC.RECORD) | {"survey"}
    p = tmp_path / "seen.tsv"
    rows = "".join(f"uc_gwas\t{u}\tanswer\t2026-11-30\tx\n" for u in ("1", "2"))
    p.write_text("\t".join(FO.SEEN_COLS) + "\n" + rows)
    d = tmp_path / "experiments" / "uc_gwas" / "tables"
    d.mkdir(parents=True)
    for name, units in (("papers.tsv.gz", ("1", "3")), ("papers_sealed.tsv.gz", ("2",))):
        with gzip.open(d / name, "wt") as fh:
            fh.write("pmid\tfold\n" + "".join(f"{u}\tsealed\n" for u in units))
    said = []
    got = SC.check(["uc_gwas"], out=said.append, path=str(p), root=str(tmp_path))
    assert got == {"uc_gwas": {"found": ["1"], "no unit of this run": ["2"]}}
    assert said == ["uc_gwas: 1 found, 1 no unit of this run", "uc_gwas\t1\tfound", "uc_gwas\t2\tno unit of this run"]


def test_the_seen_check_opens_no_file_declared_sealed_or_holding_answers(tmp_path, monkeypatch):
    """The files the check opens for every experiment on the list share nothing with the files the spine declares
    sealed (`SEALED`) or that a step reading IDTrack's answers writes (`package`), with every declared file and every
    unit table present; and the check refuses before opening anything where a table it names is such a file."""
    from idtrack_reproducibility.experiments import seen_check as SC
    from idtrack_reproducibility.experiments import spine as S
    monkeypatch.setattr(SC, "_record_files", lambda: [])  # Ensembl's core tables in the truth, outside any experiment
    organisms = sorted({o for n in S.experiment_names() for s in S.declaration(n).STEPS for o in s.organisms})

    def make(n, pat):
        for o in organisms:
            rel = re.sub(r"\{[^}]*\}", "x", pat.replace("{organism}", o).replace("{label}", "0.2.0")).replace("*", o)
            f = tmp_path / "experiments" / n / rel
            try:
                f.parent.mkdir(parents=True, exist_ok=True)
                if not f.exists():
                    f.write_text("")
            except OSError:  # a declared folder holding a declared file, or the reverse
                pass

    for n in S.experiment_names():
        d = S.declaration(n)
        for pat in [*getattr(d, "SEALED", {}), *(w for s in d.STEPS if s.package for w in s.writes)]:
            if not os.path.isabs(pat):
                make(n, pat)
    for n, tables in SC.TABLES.items():
        for pat, _ in tables:
            make(n, pat)
    for x in SC.SURVEY:
        make("survey", x)
    refused = SC.declared(str(tmp_path))
    assert refused
    listed = sorted({r["experiment"] for r in FO.seen_rows()})
    for n in listed:
        files = [os.path.realpath(p) for p, _ in SC.opened(n, str(tmp_path))]
        assert files or n in SC.RECORD, n
        assert not set(files) & set(refused), n
    answers = next(p for p, why in refused.items() if "connected" in why[0] and "pairs" in p)
    monkeypatch.setitem(SC.TABLES, "connected", [(os.path.relpath(answers, tmp_path / "experiments" / "connected"),
                                                  ("identifier",))])
    with pytest.raises(RuntimeError, match="declared file"):
        SC.drawn("connected", str(tmp_path))


def test_lineage_units_are_drawn_on_the_record_of_the_fold():
    from idtrack_reproducibility.experiments import fold as FO
    R = FO.RECORD_RELEASE
    drawn = [("A2", "A2"), ("A5", "A5"), ("A9", "A9"),  # three ids of the drawn record, apart
             ("A5", "A3"), ("A8", None)]                # a lineage {A3, A5} drawn; an id that ends
    later = [(o, n, R - 1) for o, n in drawn] + [
        ("A9", "A2", R - 3), ("A9", "A2", R + 1),       # a later table joins A9 to A2, in any session
        ("A5", "B1", R + 1), ("B1", "A4", R + 1),       # ids first listed after R join the drawn lineage
        ("C7", "C6", R + 1), ("A2", "B0", R + 1),       # later ids apart; B0 joins A2 and A9
        ("A8", "A1", R - 2),                            # an id listed before R that the drawn table names in no
                                                        # event, to which a later table adds one in an earlier session
        ("A5", "A0", R + 1)]                            # an id first listed after R, joined to a drawn lineage
    u = FO.lineage_units(later, drawn)
    assert u["A2"] == "A2" and u["A9"] == "A9" and u["A8"] == "A8"  # an id of the drawn record never moves
    assert u["A5"] == u["A3"] == "A3"
    assert u["A1"] == "A1"                              # it existed when the fold was drawn: its own unit
    assert u["A0"] == "A3"                              # it did not: it joins the drawn unit, not its own
    assert u["B1"] == u["A4"] == "A3"                   # later ids take the drawn unit they are joined to
    assert u["B0"] == "A2"                              # joined to the units A2 and A9: the smallest
    assert u["C6"] == u["C7"] == "C6"                   # no connection to the record: its own lineage
    assert FO.existed(later, drawn) == {"A1", "A2", "A3", "A5", "A8", "A9"}
    assert FO.lineage_units([], drawn) == {k: v for k, v in u.items() if k in {"A2", "A3", "A5", "A8", "A9"}}
    assert FO.lineage_units(later[1:], drawn) == u      # an event the later table no longer holds stays drawn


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


def test_a_twin_holds_every_label_but_the_open_half_and_the_scopes_a_table_names():
    df = pd.DataFrame(dict(half=["open", "sealed", "both", "sealed_strict", "a_label_never_named", "every_unit"],
                           route=["idtrack"] * 6))
    assert SV.held(df, "half", "homo_sapiens") == [False, True, True, True, True, True]
    assert SV.held(df, "half", "homo_sapiens", own_scope=("every_unit",)) == [False, True, True, True, True, False]
    pub, twin = SV.split(df, True, "half", "homo_sapiens", own_scope=("every_unit",))
    assert list(pub.half) == ["open", "every_unit"]
    assert list(twin.half) == ["sealed", "both", "sealed_strict", "a_label_never_named"]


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
    assert SV.held(df, own_scope=("every",)) == [False, True, True, False]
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
    assert SV.held(df, own_scope=("every",)) == [False, True, True, False]
    pub, twin = SV.split(df, True, own_scope=("every",))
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
    CH.check_experiments(problems, [])
    assert [p for p in problems if p[1] == "configuration"] == [("experiments", "configuration", m)
                                                                 for m in FO.record_problems()]
    setting(None, marker="standin", of_record=True)  # a marker left in the root alone
    assert FO.record_problems() == [f"a run of record's data root holds no {FO.MARKER} ({CFG.get().root})"]


def test_an_exercise_writes_only_inside_its_own_data_root(setting, monkeypatch, tmp_path):
    """Every location an exercise writes lies inside its data root: a variable that moves one elsewhere (the run's
    experiments) stops every step, named."""
    setting("split", marker="split")
    assert FO.exercise() == "split"
    for loc in FO.WRITTEN:
        monkeypatch.setenv(f"IDTRACK_REPRO_{loc.upper()}", str(tmp_path / "run" / "data" / loc))
        CFG.reset()
        with pytest.raises(SystemExit, match=f"IDTRACK_REPRO_{loc.upper()} puts {loc} at"):
            FO.fold("x")
        monkeypatch.delenv(f"IDTRACK_REPRO_{loc.upper()}")
    monkeypatch.setenv("IDTRACK_REPRO_EXPERIMENTS", str(tmp_path / "data" / "experiments"))  # inside: as configured
    CFG.reset()
    assert FO.exercise() == "split"


def test_a_data_root_made_for_an_exercise_runs_under_that_exercise_alone(setting, monkeypatch, tmp_path):
    """A configuration that names no exercise refuses a data root that holds the marker, and an experiments location
    beside one (the variable pointing a run at an exercise's experiments), in every command of the experiments."""
    setting(None, marker="split")
    with pytest.raises(SystemExit, match="made for the exercise 'split'"):
        FO.exercise()
    with pytest.raises(SystemExit, match="made for the exercise 'split'"):
        S.main(["stale"])
    (tmp_path / "data" / FO.MARKER).unlink()
    (tmp_path / "ex" / "data").mkdir(parents=True)
    (tmp_path / "ex" / "data" / FO.MARKER).write_text("standin\n")
    monkeypatch.setenv("IDTRACK_REPRO_EXPERIMENTS", str(tmp_path / "ex" / "data" / "experiments"))
    CFG.reset()
    assert FO.root_problems() == [f"{tmp_path / 'ex' / 'data' / FO.MARKER} marks a data root made for the exercise "
                                  "'standin', which the configuration does not name ([fold] exercise)"]
    with pytest.raises(SystemExit, match="made for the exercise 'standin'"):
        S.cmd_publish([], out=lambda *a: None)


def test_a_run_of_record_keeps_its_experiments_and_names_the_installed_version(setting, monkeypatch, tmp_path):
    setting(None, of_record=True)
    monkeypatch.setenv("IDTRACK_REPRO_EXPERIMENTS", str(tmp_path / "elsewhere"))
    CFG.reset()
    assert FO.record_problems() == [f"a run of record keeps its experiments inside its data root {tmp_path / 'data'}: "
                                    f"IDTRACK_REPRO_EXPERIMENTS puts them at {tmp_path / 'elsewhere'}"]
    monkeypatch.delenv("IDTRACK_REPRO_EXPERIMENTS")
    monkeypatch.setattr(S, "installed_label", lambda: "0.2.0", raising=False)
    cfg = tmp_path / "idtrack-repro.toml"
    for label, refused in (("0.2.0", False), ("0.2.0-local", True), ("", False)):
        cfg.write_text('[data]\nroot = "data"\nof_record = true\n' + (f'[experiments]\nlabel = "{label}"\n'
                                                                      if label else ""))
        CFG.reset()
        got = FO.record_problems()
        assert bool(got) == refused, label
        if refused:
            assert got == ["a run of record's label is the installed IDTrack's version: [experiments] label = "
                           "'0.2.0-local', IDTrack '0.2.0' is installed (leave the label unset)"]
            with pytest.raises(SystemExit, match="installed IDTrack's version"):
                FO.fold("x")


def _made_record(monkeypatch, tmp_path, added=()):
    """Ensembl's record of a made organism at the fold's release and one release later, with its gene tables (the
    genes of each release's GTF): the later table files an event that joins an id of the record (G9) to another
    lineage (G2's) under an earlier session, joins a later id (G7) to a drawn lineage ({G3, G5}) in a later one, and
    adds the events `added` (old key, new key, session)."""
    import gzip
    import os
    R = FO.RECORD_RELEASE
    g = {k: f"ENSTSTG{k:04d}" for k in range(10)}
    early = [(g[2], g[2], 1), (g[5], g[5], 1), (g[9], g[9], 2), (g[5], g[3], 2)]
    sessions = {s: dict(old_release=str(R - 3 + s), new_release=str(R - 2 + s)) for s in (1, 2, 3)}
    tables = {R: early, R + 1: early + [(g[9], g[2], 1), (g[5], g[7], 3)] + [(g[o], g[n], s) for o, n, s in added]}
    listed = {R - 1: (2, 5, 6), R: (2, 3, 4, 5, 9), R + 1: (2, 3, 4, 7, 8, 9)}  # G6 before R, G8 only after it;
    # G4 is a gene of the record of R that its history table names in no event

    def core_tables(org, release=None):
        if release not in tables:
            raise FileNotFoundError(release)
        return "core", [(o, "1", n, "1", s, 1.0) for o, n, s in tables[release]], sessions
    monkeypatch.setattr(H, "core_tables", core_tables)
    monkeypatch.setattr(H, "truth_dir", lambda org: str(tmp_path / "truth" / org))
    os.makedirs(tmp_path / "truth" / "made" / "gtf")
    for r, ks in listed.items():
        with gzip.open(tmp_path / "truth" / "made" / "gtf" / f"genes_{r}.tsv.gz", "wt") as fh:
            fh.write("gene_id\tgene_name\n" + "".join(f"{g[k]}\tN{k}\n" for k in ks))
    os.makedirs(tmp_path / "truth" / "made" / "core")
    with gzip.open(tmp_path / "truth" / "made" / "core" / "core.gene.txt.gz", "wt") as fh:  # the core gene of R
        fh.write("".join(f"{k}\tprotein_coding\t1\tdescribed as ENSTSTG{k:04d}\t{g[k]}\t1\n" for k in listed[R]))
    return g


def _stored(root, g, portal_unit_of_g9):
    import gzip
    import os

    import pandas as pd
    for d in ("portal/derived", "record/made", "rebuild/products/made/steps"):
        os.makedirs(os.path.join(root, d), exist_ok=True)
    with open(os.path.join(root, "portal/derived/truth_made.tsv"), "w") as fh:
        fh.write("feature_id\tlineage_unit\tfold\n")
        for x, u in ((g[9], portal_unit_of_g9), (g[3], g[3]), (g[5], g[3])):
            fh.write(f"{x}\t{u}\t{FO.fold(u)}\n")
    with gzip.open(os.path.join(root, "record/made/fates_ids.tsv.gz"), "wt") as fh:
        fh.write("gene_id\tfold\n" + "".join(f"{x}.4\t{FO.fold(u)}\n" for x, u in ((g[2], g[2]), (g[5], g[3]))))
    pd.DataFrame(dict(gene_id=[g[9], g[2], "a name"], unit=[g[9], g[2], "a name"], fold=[
        FO.fold(g[9]), FO.fold(g[2]), "open"])).to_parquet(
        os.path.join(root, "rebuild/products/made/steps/3.questions.parquet"))
    pd.DataFrame().to_parquet(os.path.join(root, "rebuild/products/made/steps/4.questions.parquet"))  # no question


def test_the_lineage_check_finds_no_unit_moved_where_the_units_are_drawn_with_the_fold(monkeypatch, tmp_path):
    from idtrack_reproducibility.experiments import lineage_check as LC
    g = _made_record(monkeypatch, tmp_path)
    _stored(str(tmp_path), g, g[9])
    lines = []
    assert LC.check(["made"], str(tmp_path), FO.RECORD_RELEASE + 1, lines.append) == (0, 0)
    rows = {(r.split("\t")[1]): dict(zip(LC.COLUMNS, r.split("\t"))) for r in lines[1:]
            if not r.startswith("#")}
    assert set(rows) == {"rebuild", "record", "portal", "(the record)"}
    assert rows["portal"]["ids"] == "3" and rows["portal"]["unit_moved"] == "0"
    assert rows["record"]["ids"] == "2" and rows["record"]["half_moved"] == "0"  # versions are read without them
    assert rows["rebuild"]["ids"] == "2"  # a string that is no gene id is a unit of its own, not checked; an empty step
    assert rows["rebuild"]["file"].endswith("(2 files)")
    assert rows["(the record)"]["ids"] == "5" and rows["(the record)"]["unit_moved"] == "0"  # G4 by its gene table
    # drawn again on the later table itself, G9 would join G2's lineage: that is what the fold's rule prevents
    later = [(o, n) for o, _, n, _, _, _ in H.core_tables("made", FO.RECORD_RELEASE + 1)[1]]
    assert FO.lineage_units([], later)[g[9]] == g[2]
    notes = [x for x in lines if x.startswith("# made:")]
    assert len(notes) == 1 and "holds 2 gene-level events" in notes[0] and "1 of them in sessions" in notes[0]
    flip = int(FO.fold(g[9]) != FO.fold(g[2]))  # a plain redraw moves G9 into G2's lineage
    assert LC.added("made", FO.RECORD_RELEASE + 1) == dict(
        added=2, in_earlier_sessions=1, joining_two_ids=1, ids_not_named=0, gone=0, existed_by_code=0,
        existed_by_gene_tables=0, only_by_code=[], only_by_gene_tables=[],
        gtf_read=[FO.RECORD_RELEASE - 1, FO.RECORD_RELEASE],  # G7 is looked up: the GTFs up to the fold's release
        redrawn_unit=1, redrawn_half=flip, redrawn_open_to_sealed=flip * int(FO.fold(g[9]) == "open"))


def test_an_event_added_to_an_earlier_session_moves_no_unit(monkeypatch, tmp_path):
    """A later table that adds an event to an earlier session, joining two ids of the drawn record, moves no unit in
    any experiment that draws lineages from the core's table."""
    from idtrack_reproducibility.experiments import lineage_check as LC
    g = _made_record(monkeypatch, tmp_path)
    R = FO.RECORD_RELEASE
    _, ev, sessions = H.core_tables("made", R + 1)
    joined = [e for e in ev if (e[0], e[2]) == (g[9], g[2])]
    assert joined and H.rel_int(sessions[joined[0][4]]["old_release"]) < R  # filed under an earlier session
    b = LC.builders("made", R + 1)
    for name in ("record", "rebuild", "portal"):
        unit = b[name]()
        assert (unit(g[9]), unit(g[2]), unit(g[5]), unit(g[7])) == (g[9], g[2], g[3], g[3]), name


def test_the_lineage_check_counts_a_unit_that_moved(monkeypatch, tmp_path):
    from idtrack_reproducibility.experiments import lineage_check as LC
    g = _made_record(monkeypatch, tmp_path)
    _stored(str(tmp_path), g, g[2])  # a stored unit that the fold's units at the later release do not give
    lines = []
    moved, differ = LC.check(["made"], str(tmp_path), FO.RECORD_RELEASE + 1, lines.append)
    portal = [dict(zip(LC.COLUMNS, r.split("\t"))) for r in lines if r.split("\t")[1:2] == ["portal"]][0]
    assert portal["unit_moved"] == "1" and portal["first_moved"].startswith(g[9])
    assert portal["half_moved"] == str(int(FO.fold(g[2]) != FO.fold(g[9])))
    assert moved >= 1 and differ == 0


def test_an_id_that_existed_keeps_its_unit_by_both_readings(monkeypatch, tmp_path):
    """G6, listed in a gene table before the fold's release and named by no event of the drawn table, gains an event
    in an earlier session of the later table: both readings say it existed, and it keeps its own unit. G4, a gene of
    the drawn record that its history table names in no event, gains one in a later session: it existed too, by its
    gene table, and keeps its own unit. G8, first listed after that release, gains one in a later session: by neither,
    and it joins the drawn lineage."""
    from idtrack_reproducibility.experiments import lineage_check as LC
    g = _made_record(monkeypatch, tmp_path, added=[(5, 6, 1), (5, 8, 3), (5, 4, 3)])
    R = FO.RECORD_RELEASE
    b = LC.builders("made", R + 1)
    for name in ("record", "rebuild", "portal"):
        unit = b[name]()
        assert (unit(g[6]), unit(g[4]), unit(g[8]), unit(g[5])) == (g[6], g[4], g[3], g[3]), name
    assert LC.readings("made", R + 1) == ({g[4], g[6]}, {g[4], g[6]}, [R - 1, R])  # the GTFs up to R
    lines = []
    row, holds = LC.gate("made", R + 1, out=lines.append)
    assert holds and row["existed_by_code"] == row["existed_by_gene_tables"] == 2
    assert (row["gtf_first"], row["gtf_last"]) == (R - 1, R) and f"releases {R - 1} to {R}, 2 files" in lines[-1]
    assert row["only_by_code"] == row["only_by_gene_tables"] == ""


def test_the_lineage_check_fails_where_the_two_readings_differ(monkeypatch, tmp_path):
    """A table that names G8 (first listed after the fold's release) in an earlier session, and G6 (listed before it)
    only in a later one: the code's reading and the gene tables' differ on both, the check fails and names them, and
    the step writes nothing."""
    import pytest

    from idtrack_reproducibility.experiments import lineage_check as LC
    from idtrack_reproducibility.target import TARGET
    g = _made_record(monkeypatch, tmp_path, added=[(5, 8, 1), (5, 6, 3)])
    R = FO.RECORD_RELEASE
    a = LC.added("made", R + 1)
    assert (a["only_by_code"], a["only_by_gene_tables"]) == ([g[8]], [g[6]])
    lines = []
    assert LC.check(["made"], str(tmp_path / "none"), R + 1, lines.append) == (0, 2)
    note = [x for x in lines if x.startswith("# made:")][0]
    assert f"only by the code: {g[8]}; only by the gene tables: {g[6]}" in note
    monkeypatch.setattr(LC, "check", lambda organisms, stored, target, out: (0, 2))
    assert LC.cmd_lineages(["made"], str(tmp_path), out=lines.append) == 1
    assert lines[-1] == "# moved: 0; the two readings differ on: 2"
    out = tmp_path / "gate" / "made.tsv"
    if TARGET == R + 1:
        with pytest.raises(SystemExit):
            LC.main(["--organism", "made", "--out", str(out)])
        assert not out.exists()
    row, holds = LC.gate("made", R + 1, out=lines.append)
    assert not holds and row["only_by_code"] == g[8] and row["only_by_gene_tables"] == g[6]
    assert lines[-1].endswith("FAILS")


def test_every_step_that_draws_a_lineage_unit_waits_for_the_check_of_its_organism():
    """The step `record:lineages` holds the code's reading of the ids that existed when the fold was drawn equal to
    Ensembl's gene tables; every unit whose code draws a lineage unit waits for it: for its own organism, and a unit
    of no organism for every organism of its experiment."""
    import os

    from idtrack_reproducibility import config as CFG
    src = os.path.join(S.SRC, "idtrack_reproducibility", "experiments")
    drawing = set()
    for d, _, fs in os.walk(src):
        for f in fs:
            p = os.path.join(d, f)
            if f.endswith(".py") and f not in ("fold.py", "lineage_check.py") and "lineage_units(" in open(p).read():
                drawing.add(os.path.realpath(p))
    assert len(drawing) >= 6
    us = S.units()
    gates = {u.organism: i for i, u in us.items() if (u.experiment, u.step.name) == ("record", "lineages")}
    waiting, memo = 0, {}

    def before(i):
        if i not in memo:
            memo[i] = set(us[i].after).union(*(before(a) for a in us[i].after)) if us[i].after else set()
        return memo[i]
    for i, u in us.items():
        if u.experiment == "idtrack" or i in gates.values():
            continue
        if not drawing & {os.path.realpath(f) for f in S.code_files(u.module)}:
            continue
        of = getattr(S.declaration(u.experiment), "ORGANISMS", CFG.ORGANISMS)  # the organisms of its experiment
        need = {gates[u.organism]} if u.organism else {gates[o] for o in of}
        assert u.organism is None or u.organism in gates, i
        assert need <= before(i), i
        waiting += 1
    assert waiting > 20


def test_the_lineage_check_reads_no_sealed_file():
    from idtrack_reproducibility.experiments import lineage_check as LC
    for exp, pat, *_ in LC.SOURCES:
        assert exp in S.experiment_names() and not LC.is_sealed(exp, pat.format(organism="homo_sapiens"))
    assert LC.is_sealed("joins", "joins/homo_sapiens/0.2.0/lines.tsv.gz")
    assert LC.is_sealed("tools", "tools/runs/idtrack_0.2.0_inferred/homo_sapiens/outcomes.parquet")
    assert LC.is_sealed("record", "record/homo_sapiens/agree_0.2.0_summary_sealed.tsv")


def test_a_places_unit_is_the_committees_one_gene_else_the_symbol():
    """`fold.place_unit`: the one rule of a place entry's unit, which the knowledge experiment's places and its
    stand-in both call (no copy of it elsewhere)."""
    import inspect

    from idtrack_reproducibility.experiments._standins import knowledge as SK
    from idtrack_reproducibility.experiments.knowledge import places
    assert FO.place_unit("TP53", {"HGNC:11998"}) == "HGNC:11998"
    assert FO.place_unit("ABC", {"HGNC:2", "HGNC:1"}) == "ABC"
    assert FO.place_unit("ABC", set()) == "ABC"
    for module in (places, SK):
        src = inspect.getsource(module)
        assert "FO.place_unit(" in src and "len(ch) == 1" not in src
