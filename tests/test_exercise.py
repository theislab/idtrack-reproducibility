"""The exercises of the sealed code (experiments/exercise.py, docs/fold.md): every step that reads the package is
classified; an exercise's data root is made from a run's without writing into it, holds no outcome of IDTrack in the
exercise `standin`, and is checked (current units, writes through a link, sealed units in a file read, byte equality
of the published files between the two passes of the stand-in)."""
import gzip
import os
import time

import pytest

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments import exercise as EX
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import spine as S

O = "homo_sapiens"
GENES = [f"ENSG{i:011d}" for i in range(40)]


def test_every_step_that_reads_the_package_is_classified():
    for n in S.experiment_names():
        steps = {s.name: s for s in S.declaration(n).STEPS}
        package = {k for k, s in steps.items() if s.package}
        if n not in EX.EXERCISES:
            assert n in EX.NOT_EXERCISED or not package, n
            continue
        ex = EX.EXERCISES[n]
        for field in ("asks", "summaries", "split_also", "instruments"):
            assert set(getattr(ex, field)) <= set(steps), (n, field)
        assert set(ex.asks) | set(ex.summaries) | set(ex.instruments) <= package, n
        assert package <= set(ex.asks) | set(ex.summaries) | set(ex.instruments) | set(EX.NOT_RUN.get(n, ())), n
        assert not set(ex.instruments) & (set(ex.asks) | set(ex.summaries)), n
    assert set(EX.NOT_EXERCISED) <= set(S.experiment_names())


def test_no_step_an_exercise_runs_fetches():
    """An exercise fetches nothing (`build` refuses a unit that fetches): a summary or a step that writes the halves
    and that fetches is a step neither exercise runs (`NOT_RUN`), so that every exercised experiment builds."""
    for n in EX.EXERCISES:
        for mode in ("standin", "split"):
            assert not [u.id for u in EX.exercise_units([n], mode) if u.step.fetches], (n, mode)


def test_every_experiment_that_asks_idtrack_has_its_standin():
    assert not [n for n, ex in EX.EXERCISES.items() if ex.asks and ex.standin is None]


def test_every_experiment_that_asks_idtrack_has_its_emptier():
    assert not [n for n, ex in EX.EXERCISES.items() if ex.asks and ex.emptier is None]


def test_an_experiment_whose_summaries_read_anothers_is_exercised_with_it():
    us = EX.exercise_units(["record"], "split")
    waits = EX.closure_problems(us, ["record"], "split")
    assert any("expression_twice:score" in w for w in waits) and any("joins:pairs" in w for w in waits)
    us = EX.exercise_units(["joins"], "standin")
    assert any("record:answers" in w for w in EX.closure_problems(us, ["joins"], "standin"))
    assert not EX.closure_problems(us, ["joins"], "split")  # the split reads IDTrack's own answers
    us = EX.exercise_units(["sequence"], "split")
    waits = EX.closure_problems(us, ["sequence"], "split")
    assert any("recount:truth" in w and "writes the halves" in w for w in waits)


def _gz(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        fh.write(text)


@pytest.fixture
def run(tmp_path, monkeypatch):
    """A made run: its configuration and data root, with files of the experiments joins and record; `use(path)` makes
    a configuration the present one."""
    for k in list(os.environ):
        if k.startswith("IDTRACK_REPRO_"):
            monkeypatch.delenv(k)
    root = tmp_path / "run"
    (root / "data").mkdir(parents=True)
    (root / "idtrack-repro.toml").write_text('[data]\nroot = "data"\n[experiments]\nlabel = "v-made"\n'
                                             '[jobs]\nname_prefix = "made_"\n')
    d = root / "data"
    e = d / "experiments"
    _gz(e / "joins" / O / "updaters.tsv.gz", "gene\tupdated\n" + "".join(f"{g}\t{g}\n" for g in GENES))
    (e / "joins" / O / "updaters.json").write_text("{}\n")
    _gz(e / "joins" / O / "v-made" / "pairs.tsv.gz", "unit\tpair\n")  # the summary's output: made again
    for name in ("lists_alone.tsv.gz", "lists_alone_symbols.tsv.gz"):  # no answer of IDTrack: copied
        _gz(e / "joins" / O / name, "pair\tnames\n")
    _gz(e / "record" / "answers" / "v-made" / O / "R100_T116_ids.tsv.gz", "query\tanswer\n")  # IDTrack's answers
    (e / "record" / O).mkdir(parents=True)
    (e / "record" / O / "agree_v-made_summary.tsv").write_text("half\tunits\n")  # an outcome of IDTrack
    (e / "record" / O / "fates_summary.tsv").write_text("fate\tn\n" + "x" * 3000 + "\t1\n")  # larger: linked
    (e / "record" / "raw").mkdir()
    (e / "record" / "raw" / "index.tsv").write_text("path\n")
    (d / "truth" / O).mkdir(parents=True)
    (d / "truth" / O / "core.tsv").write_text("x\n")
    (e / "survey").mkdir()
    (e / "survey" / "small.tsv").write_text("x\n")  # of an experiment the exercise neither runs nor reads: linked
    (d / "cache").mkdir()
    (d / "cache" / "reader.pkl").write_text("x")
    monkeypatch.setattr(EX, "COPY_BELOW", 2000)

    def standin_record(ctx):
        rows = "".join(f"{g}\t{'' if ctx.empty(g) else g}\n" for g in GENES)
        with gzip.open(ctx.dst("answers", EX.LABEL, O, "R100_T116_ids.tsv.gz"), "wt") as fh:
            fh.write("query\tanswer\n" + rows)

    monkeypatch.setitem(EX.EXERCISES, "joins", EX.Exercise(summaries=("pairs",)))
    monkeypatch.setitem(EX.EXERCISES, "record", EX.Exercise(asks=("answers",), standin=standin_record))

    def use(path):
        monkeypatch.setenv("IDTRACK_REPRO_CONFIG", str(path))
        CFG.reset()
        FO._EXERCISE.clear()

    use(root / "idtrack-repro.toml")
    yield root, use
    CFG.reset()
    FO._EXERCISE.clear()


def _snapshot(folder):
    out = {}
    for dp, dns, fns in os.walk(folder):
        for f in fns:
            p = os.path.join(dp, f)
            st = os.stat(p)
            out[p] = (st.st_size, st.st_mtime_ns)
    return out


def test_a_split_root_is_the_runs_files_with_the_exercises_outputs_left_out(run, tmp_path):
    root, use = run
    before = _snapshot(root)
    said = []
    units = EX.build("split", tmp_path / "ex", ["joins"], organisms=[O], out=said.append)
    assert [u.id for u in units] == [f"joins:pairs:{O}"]
    assert _snapshot(root) == before  # nothing of the run is written
    d = tmp_path / "ex" / "data"
    e = d / "experiments"
    assert (d / FO.MARKER).read_text() == "split\n"
    assert not (e / "joins" / O / "v-made" / "pairs.tsv.gz").exists()
    for rel in ("joins/homo_sapiens/updaters.tsv.gz", "record/answers/v-made/homo_sapiens/R100_T116_ids.tsv.gz"):
        assert not os.path.islink(e / rel)
        assert (e / rel).read_bytes() == (root / "data" / "experiments" / rel).read_bytes()
    assert os.path.islink(e / "record" / O / "fates_summary.tsv")  # a large file is linked
    assert os.path.islink(e / "survey" / "small.tsv")
    assert os.path.islink(e / "record" / "raw") and os.path.islink(d / "truth")  # stores and truth are linked whole
    assert os.path.isdir(d / "cache") and not os.listdir(d / "cache")
    use(tmp_path / "ex" / "idtrack-repro.toml")
    assert FO.exercise() == "split" and S.label() == "v-made" and CFG.get().name_prefix == "made_ex_"
    assert CFG.get().root == str(d)
    assert said[-1].endswith(f"submit --only joins:pairs:{O}")


def test_an_exercise_s_configuration_names_the_runs_external_inputs_where_they_are(run, tmp_path):
    """A run's `[sources]` (external inputs, a path relative to its configuration) reach the exercise's configuration
    as the absolute paths the run reads. Fails if a configuration with `[sources]` stops the build."""
    root, use = run
    cfg = root / "idtrack-repro.toml"
    cfg.write_text(cfg.read_text() + '[sources]\nkit = "inputs/kit"\n')
    use(cfg)
    EX.build("split", tmp_path / "ex", ["joins"], organisms=[O], out=lambda s: None)
    use(tmp_path / "ex" / "idtrack-repro.toml")
    assert CFG.get().raw["sources"] == {"kit": str(root / "inputs" / "kit")}


def test_an_exercise_is_built_only_where_it_cannot_reach_the_run(run, tmp_path, monkeypatch):
    root, use = run
    monkeypatch.setitem(EX.EXERCISES, "portal", EX.Exercise(asks=("answers",)))  # an experiment without a stand-in
    (tmp_path / "full").mkdir()
    (tmp_path / "full" / "x").write_text("x")
    for kw, said in ((dict(mode="split", root=tmp_path / "full"), "not empty"),
                     (dict(mode="split", root=root / "data" / "ex"), "neither inside"),
                     (dict(mode="split", root=tmp_path, names=["joins"]), "neither inside"),
                     (dict(mode="split", root=tmp_path / "a", sealed_empty=True), "no emptier is written for record"),
                     (dict(mode="split", root=tmp_path / "a", names=["integration"]), "not exercised"),
                     (dict(mode="standin", root=tmp_path / "a", names=["portal"]), "no stand-in"),
                     (dict(mode="standin", root=tmp_path / "a", names=["joins"]), "exercise record with it")):
        names = kw.pop("names", ["joins"])
        with pytest.raises(SystemExit, match=said):
            EX.build(kw.pop("mode"), kw.pop("root"), names, organisms=[O], out=lambda s: None, **kw)
    EX.build("split", tmp_path / "ex", ["joins"], organisms=[O], out=lambda s: None)
    use(tmp_path / "ex" / "idtrack-repro.toml")
    with pytest.raises(SystemExit, match="is an exercise's"):
        EX.build("split", tmp_path / "b", ["joins"], out=lambda s: None)


def test_an_exercise_is_built_only_from_a_run_whose_written_locations_lie_in_its_data_root(run, tmp_path,
                                                                                            monkeypatch):
    """The farm copies the run's data root: a run whose experiments lie elsewhere would leave them out of the exercise
    and the exercise's configuration would write into them."""
    root, use = run
    monkeypatch.setenv("IDTRACK_REPRO_EXPERIMENTS", str(tmp_path / "elsewhere"))
    use(root / "idtrack-repro.toml")
    with pytest.raises(SystemExit, match="IDTRACK_REPRO_EXPERIMENTS puts experiments at"):
        EX.build("split", tmp_path / "ex", ["joins"], organisms=[O], out=lambda s: None)
    assert not (tmp_path / "ex").exists()


def test_a_stamp_the_exercise_makes_never_equals_the_runs(run, tmp_path):
    """The exercise's mode is a part of the stamp of every unit of a step it runs, so that none of its stamps is one
    of the fold as drawn; a unit it carries over from the run keeps the run's stamp, and so stays current."""
    root, use = run
    EX.build("split", tmp_path / "ex", ["joins"], organisms=[O], out=lambda s: None)
    us = S.units(["joins"])
    pairs, updaters = us[f"joins:pairs:{O}"], us[f"joins:updaters:{O}"]
    drawn = {u.id: S.stamp_of(u, us) for u in (pairs, updaters)}
    assert "exercise" not in S.stamp_parts(pairs, us)
    use(tmp_path / "ex" / "idtrack-repro.toml")
    us = S.units(["joins"])
    assert S.stamp_parts(us[pairs.id], us)["exercise"] == "split"
    assert S.stamp_of(us[pairs.id], us) != drawn[pairs.id]
    assert S.stamp_of(us[updaters.id], us) == drawn[updaters.id]


def _run_joins(use, folder, change=b""):
    """Run the exercise's unit joins:pairs as a made step would: its outputs and its stamp."""
    use(folder / "idtrack-repro.toml")
    u = next(x for x in S.units(["joins"]).values() if x.id == f"joins:pairs:{O}")
    for w in u.step.writes:
        p = S.out_path(u, w)
        os.makedirs(os.path.dirname(p), exist_ok=True)
        if not p.endswith(".gz"):  # the run's record
            with open(p, "w") as fh:
                fh.write("{}\n")
            continue
        with gzip.GzipFile(p, "wb", mtime=0) as fh:
            fh.write(b"unit\tpair\n" + change)
    S.write_stamp(u, S.units(["joins"]), 0)


def test_a_standin_root_holds_no_outcome_of_idtrack_and_its_two_passes_publish_the_same(run, tmp_path,
                                                                                         monkeypatch):
    root, use = run
    EX.build("standin", tmp_path / "a", ["joins", "record"], organisms=[O], out=lambda s: None)
    use(root / "idtrack-repro.toml")
    EX.build("standin", tmp_path / "b", ["joins", "record"], organisms=[O], sealed_empty=True, out=lambda s: None)
    for x in ("a", "b"):
        use(tmp_path / x / "idtrack-repro.toml")
        EX.standin("record", out=lambda s: None)
        with pytest.raises(SystemExit, match="is written"):
            EX.standin("record", out=lambda s: None)
    for x in ("a", "b"):
        e = tmp_path / x / "data" / "experiments" / "record"
        assert not os.listdir(e / "answers" / "v-made" / O) and not (e / O / "agree_v-made_summary.tsv").exists()
        assert (e / O / "fates_summary.tsv").exists()
    read = {x: gzip.open(tmp_path / x / "data" / "experiments" / "record" / "answers" / EX.LABEL / O
                         / "R100_T116_ids.tsv.gz", "rt").read().splitlines()[1:] for x in ("a", "b")}
    sealed = [g for g in GENES if FO.drawn(g) == "sealed"]
    assert sealed and all(f"{g}\t{g}" in read["a"] for g in GENES)
    assert all(f"{g}\t" in read["b"] for g in sealed)
    assert all(f"{g}\t{g}" in read["b"] for g in GENES if g not in sealed)
    _run_joins(use, tmp_path / "b")
    _run_joins(use, tmp_path / "a")
    said = []
    monkeypatch.setitem(EX.EXERCISES, "joins", EX.Exercise(summaries=("pairs",), not_reached="the code of no tier"))
    # a second published file that the summary writes (beside the count from the lists alone, copied from the run)
    monkeypatch.setattr(S.declaration("joins"), "PUBLISH", S.declaration("joins").PUBLISH
                        + ["{organism}/{label}/lines.tsv.gz"])
    assert EX.check(["joins"], against=tmp_path / "b", out=said.append) == []
    assert any("4 published files compared" in s for s in said)
    assert "  not reached by the stand-in: the code of no tier" in said  # the record claims no more than it ran
    assert "web tier" in EX.EXERCISES["tools"].not_reached
    _run_joins(use, tmp_path / "b", change=b"x\t1\n")
    use(tmp_path / "a" / "idtrack-repro.toml")
    problems = EX.check(["joins"], against=tmp_path / "b", out=lambda s: None)
    assert {w for _, _, w in problems} == {"differs with the answers emptied (the stand-in's on the units sealed as "
                                           "drawn)"}
    assert len(problems) == 2
    # a file declared an instrument's measure over both halves may differ, and is listed; the others still fail
    monkeypatch.setattr(S.declaration("joins"), "INSTRUMENT", ("{organism}/{label}/pairs.tsv.gz",), raising=False)
    said = []
    problems = EX.check(["joins"], against=tmp_path / "b", out=said.append)
    assert sorted(rel for _, rel, _ in problems) == [f"{O}/{EX.LABEL}/lines.tsv.gz"]
    assert any(s.endswith(f"(INSTRUMENT): {O}/{EX.LABEL}/pairs.tsv.gz") for s in said)


def test_the_instrument_files_are_published_and_named_in_the_fold_document():
    """Each experiment's `INSTRUMENT` (the published files over both halves with the package as the instrument, the
    only ones that may move between the stand-in's two passes) lies within its `PUBLISH`, and docs/fold.md lists the
    same files of the exercised experiments under the stand-in's exercise (an experiment neither exercise runs takes
    part in no pass); each is named in the experiment's own document."""
    import re
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    every = {(n, f) for n in S.experiment_names() for f in getattr(S.declaration(n), "INSTRUMENT", ())}
    declared = {(n, f) for n, f in every if n in EX.EXERCISES}
    assert declared
    for n, f in every:
        assert f in S.declaration(n).PUBLISH, (n, f)
        with open(os.path.join(here, "docs", "experiments", f"{n}.md")) as fh:
            assert f"`{f.split('/', 1)[1] if f.startswith('{label}/') else f}` measures" in fh.read(), (n, f)
    with open(os.path.join(here, "docs", "fold.md")) as fh:
        text = fh.read()
    block = text.split("These files, and no others, are:\n", 1)[1].split("\n\n", 1)[0]
    listed = {(m.group(1), f) for m in re.finditer(r"^  - (\w+): (.+)$", block, re.M)
              for f in re.findall(r"`([^`]+)`", m.group(2))}
    assert listed == declared


def test_what_the_exercises_leave_unrun_is_said_in_the_code_and_in_the_fold_document():
    """A stand-in whose answer files answer nothing says so (`not_reached`, printed by `check`), and docs/fold.md names
    the same experiments; it names every step neither exercise runs (`NOT_RUN`) and every experiment not exercised
    (`NOT_EXERCISED`)."""
    import re
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    with open(os.path.join(here, "docs", "fold.md")) as fh:
        text = fh.read()
    section = text.split("### The exercises of the sealed code", 1)[1]
    said = section.split("(`Exercise.not_reached`, printed by `check`):\n", 1)[1].split("\n\n", 1)[0]
    named = set(re.findall(r"^  - (\w+): ", said, re.M))
    reached = {n for n, ex in EX.EXERCISES.items() if ex.not_reached}
    assert reached == {"contests", "crossmodal", "sequence", "survey", "tools", "vocabularies"}
    assert named == reached
    unrun = section.split("Neither exercise runs ", 1)[1].split(" things:\n", 1)[1].split("\n\n", 1)[0]
    assert len(re.findall(r"^- ", unrun, re.M)) == len(EX.NOT_RUN) + len(EX.NOT_EXERCISED)
    for n, steps in EX.NOT_RUN.items():
        assert n in unrun and all(f"`{s}`" in unrun or s.rsplit("_", 1)[0] in unrun for s in steps), n
    for n in EX.NOT_EXERCISED:
        assert f"- {n} (`exercise.NOT_EXERCISED`)" in unrun, n


def test_check_finds_a_write_through_a_link_an_outcome_and_a_unit_not_run(run, tmp_path):
    root, use = run
    said = []
    EX.build("standin", tmp_path / "a", ["joins", "record"], organisms=[O], out=said.append)
    # the stand-in is written for an experiment that asks IDTrack; one that asks nothing has none to write
    assert [s.split()[-1] for s in said if " exercise standin " in s] == ["record"]
    use(tmp_path / "a" / "idtrack-repro.toml")
    problems = EX.check(["joins", "record"], out=lambda s: None)
    assert [(e, w) for e, _, w in problems] == [("joins", "missing: no output"),
                                                ("record", "no stand-in written (exercise standin)")]
    EX.standin("record", out=lambda s: None)
    (root / "data" / "experiments" / "record" / O / "fates_summary.tsv").write_text("written through the link\n")
    os.utime(root / "data" / "experiments" / "record" / O / "fates_summary.tsv", ns=(1, 1))
    e = tmp_path / "a" / "data" / "experiments"
    (e / "record" / O / "agree_standin_summary.tsv").write_text("half\tunits\n")
    _run_joins(use, tmp_path / "a")
    (e / "joins" / O / "stray.tsv").write_text("x\n")
    problems = EX.check(["joins"], out=lambda s: None)
    whats = sorted((os.path.basename(p), w) for _, p, w in problems)
    assert whats == [("agree_standin_summary.tsv", "an outcome of IDTrack in the stand-in's data root"),
                     ("fates_summary.tsv", "the run's file changed after the build (written through the link?)"),
                     ("stray.tsv", "a file that no unit of the exercise declares")]


def test_the_farms_check_sees_a_folder_linked_whole_by_its_own_time_and_names_the_stores_checks(run, tmp_path):
    """What `farm_problems` sees of a folder linked whole is its own time of change: an entry added directly in it,
    not a file rewritten deeper in it. The module's docstring and docs/fold.md say so and name the checks that cover
    the stores themselves after an exercise."""
    root, use = run
    (root / "data" / "truth" / O / "deeper").mkdir()
    EX.build("split", tmp_path / "ex", ["joins"], organisms=[O], out=lambda s: None)
    use(tmp_path / "ex" / "idtrack-repro.toml")
    (root / "data" / "truth" / O / "core.tsv").write_text("rewritten in place\n")
    (root / "data" / "truth" / O / "deeper" / "added.tsv").write_text("x\n")
    assert EX.farm_problems() == []  # neither shows at the link `truth`
    (root / "data" / "truth" / "added.tsv").write_text("x\n")
    later = int((time.time() + 5) * 1e9)  # the file system's times may be of whole seconds
    os.utime(root / "data" / "truth", ns=(later, later))
    assert EX.farm_problems() == [("truth", "the run's folder changed after the build")]
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    with open(os.path.join(here, "docs", "fold.md")) as fh:
        text = " ".join(fh.read().split())
    for said in (" ".join(EX.__doc__.split()), text):
        assert "by its own time of change only" in said, said[:80]
        assert "experiments fetch --compare`" in said and "check --data`" in said
        assert "The check sees a change, not its writer" in said and "built from a run at rest" in said


def test_a_link_of_the_run_whose_file_is_gone_is_linked_as_it_is_and_watched(run, tmp_path):
    """A run's data root may hold a link to a file no longer there (a store's file moved): the build links it as it
    is instead of stopping, and `check` reports the file if it is there after the build."""
    root, use = run
    gone = tmp_path / "store" / "queries.jsonl.gz"
    (root / "data" / "families" / "g" / "queries").mkdir(parents=True)
    os.symlink(gone, root / "data" / "families" / "g" / "queries" / "queries.jsonl.gz")
    EX.build("split", tmp_path / "ex", ["joins"], organisms=[O], out=lambda s: None)
    use(tmp_path / "ex" / "idtrack-repro.toml")
    link = tmp_path / "ex" / "data" / "families" / "g" / "queries" / "queries.jsonl.gz"
    assert os.path.islink(link) and os.readlink(link) == str(gone) and not os.path.exists(link)
    assert EX.farm_problems() == []
    gone.parent.mkdir()
    gone.write_text("x\n")
    assert EX.farm_problems() == [("families/g/queries/queries.jsonl.gz",
                                   "the run's file, absent at the build, is there now (written through the link?)")]


def test_the_files_an_exercise_wrote_are_its_steps_outputs_not_the_spines_stamps_or_logs(tmp_path):
    """The check reads the files a step wrote; a stamp (its `unit` names a unit of the spine, which the fold would
    draw as any string) and a job's log are the spine's records and are not read as tables."""
    folder = tmp_path / "experiments" / "joins"
    for rel in (".stamps/joins__pairs.json", "logs/job.out", "pig/t.tsv"):
        (folder / rel).parent.mkdir(parents=True, exist_ok=True)
        (folder / rel).write_text("x\n")
    assert EX._written(str(tmp_path), "joins", []) == [str(folder / "pig" / "t.tsv")]


def test_a_unit_cell_is_one_unit_or_several_joined_by_a_semicolon_and_a_bar_is_part_of_a_unit(tmp_path):
    """A unit may carry a bar (the cross-modal tables' `<symbol>|<NCBI gene>`, drawn whole): `scan` reads a cell as
    one unit, or as several joined by `;` (a members cell), never by its parts around a bar."""
    p = tmp_path / "t.tsv"
    p.write_text("unit\nEGFR|1956\nBRCA1|672\nTP53|7157;KRAS|3845\n")
    assert [FO.drawn(u) for u in ("EGFR|1956", "BRCA1|672", "TP53|7157", "KRAS|3845")] == \
        ["sealed", "open", "open", "sealed"]
    assert FO.drawn("672") == "sealed" and FO.drawn("EGFR") == FO.drawn("1956") == "open"
    assert EX.scan(str(p), ("unit",)) == (0, 2)


def test_check_counts_the_sealed_units_of_a_split_and_holds_both_open_and_sealed(tmp_path):
    sealed = next(g for g in GENES if FO.drawn(g) == "sealed")
    opened = next(g for g in GENES if FO.drawn(g) == "open")
    p = tmp_path / "t.tsv"
    p.write_text(f"unit\thalf\n{sealed}\topen\n{opened}\t{FO.WITHHELD}\n{opened};{sealed}\topen\n")
    assert EX.scan(str(p), ("unit",)) == (1, 2)
    t = tmp_path / "s.tsv"
    t.write_text("route\thalf\tunits\trate\nA\topen\t3\t0.5\nA\tsealed\t2\t0.1\nA\tboth\t5\t0.3\n"
                 "B\topen\t3\t0.5\nB\tsealed\t2\t0.1\nB\tboth\t6\t0.3\n")
    problems = []
    assert EX._halves_add_up(str(t), problems, "x") == 2
    assert problems == [("x", str(t), "1 cells where both is not open + sealed")]
    # a number before the count that tells rows apart (a year) is a key too: no cell mixes two years' rows
    y = tmp_path / "y.tsv"
    y.write_text("scope\tyear\troute\tunits\tshare\n" + "".join(
        f"{h}\t{year}\tA\t{n}\t0.5\n" for year, cells in ((2019, (3, 2, 5)), (2020, (1, 4, 5)))
        for h, n in zip(("open", "sealed", "both"), cells)))
    problems = []
    assert EX._halves_add_up(str(y), problems, "x") == 2 and not problems


def test_a_published_file_is_independent_of_idtrack_by_the_steps_declarations_alone(made_root):
    """A published file whose writers read no answer of the package, neither themselves nor through any unit they
    wait for, is independent of IDTrack, and the split's check does not count the sealed units it lists as a fault;
    the derivation reads the steps' declarations (`package`, `after`), no list kept by hand."""
    config = '[data]\nroot = "data"\n[experiments]\nlabel = "v-x"\n'
    (made_root.parent.parent / "idtrack-repro.toml").write_text(config)
    CFG.reset()
    for name, independent, dependent in (
            ("rebuild", "products/homo_sapiens/scores/gap.tsv",
             "products/homo_sapiens/scores/compare_v-x_summary.tsv"),
            ("portal", "derived/lists_check.tsv", "scored_v-x/removed_ids.tsv"),
            ("joins", "*/lists_alone_symbols.tsv.gz", "*/v-x/pairs.tsv.gz"),
            ("recount", None, "tables/v-x/kept_id_moved_open.tsv"),
            ("knowledge", None, "scores/v-x/tables/red_rows_cc_genes_2016.tsv")):
        us = S.units([name])
        got = EX.independent_patterns(name, us)
        for pat in getattr(S.declaration(name), "PUBLISH", []):
            writers = S.writers_of(name, pat, us)
            filled = pat.replace("{label}", "v-x").replace("{organism}", "*")
            assert (filled in got) == (bool(writers) and not any(S.reads_package(w, us) for w in writers))
        assert independent is None or independent in got
        assert dependent not in got


def test_the_spine_hands_the_exercise_its_arguments(run):
    with pytest.raises(SystemExit, match="an exercise's configuration"):
        S.main(["exercise", "units", "joins"])
    with pytest.raises(SystemExit, match="an exercise's configuration"):
        S.main(["exercise", "check", "joins"])


# --- the stand-ins, on made inputs ----------------------------------------------------------------------------------


@pytest.fixture
def made_root(tmp_path, monkeypatch):
    """A configuration whose data root is `tmp_path/data`; returns the experiments' folder."""
    for k in list(os.environ):
        if k.startswith("IDTRACK_REPRO_"):
            monkeypatch.delenv(k)
    (tmp_path / "idtrack-repro.toml").write_text('[data]\nroot = "data"\n')
    monkeypatch.setenv("IDTRACK_REPRO_CONFIG", str(tmp_path / "idtrack-repro.toml"))
    CFG.reset()
    yield tmp_path / "data" / "experiments"
    CFG.reset()


def _sealed_and_open():
    return (next(g for g in GENES if FO.drawn(g) == "sealed"), next(g for g in GENES if FO.drawn(g) == "open"))


def _ctx(name, empty, organisms=(O,)):
    return EX.Standin(name, tuple(organisms), empty)


def test_the_expression_standin_is_the_walk_and_the_recipe_with_sealed_genes_emptied(made_root):
    sealed, opened = _sealed_and_open()
    e = made_root / "expression_twice"
    (e / "prepared").mkdir(parents=True)
    (e / "prepared" / "genes_v8.tsv").write_text(f"row\tid\n0\t{sealed}_PAR_Y\n1\t{opened}\n")
    (e / "routes").mkdir()
    for own, ids in (("walk", ("W1", "W2")), ("recipe", ("C1", "C2"))):
        (e / "routes" / f"{own}.tsv").write_text(f"old_row\trows\tids\toutside\n0\t5\t{ids[0]}\t\n1\t6\t{ids[1]}\tX\n")
    for empty in (False, True):
        ctx = _ctx("expression_twice", empty)
        EX.EXERCISES["expression_twice"].standin(ctx)
        d = e / "routes" / f"idtrack-{EX.LABEL}"
        strict, full = (d / "idtrack_strict.tsv").read_text(), (d / "idtrack.tsv").read_text()
        row0 = "0\t\t\t" if empty else "0\t5\tW1\t"
        assert strict == f"old_row\trows\tids\toutside\n{row0}\n1\t6\tW2\tX\n"
        assert full.endswith("1\t6\tC2\tX\n") and (("0\t\t\t\n" in full) == empty)
        for p in ctx.written:
            os.remove(p)


def test_the_record_standin_is_the_records_walk_with_sealed_lineages_emptied(made_root, monkeypatch):
    from idtrack_reproducibility.experiments.record import answers as AN
    from idtrack_reproducibility.experiments.record import fates as FA
    from idtrack_reproducibility.experiments.record import history as HI
    from idtrack_reproducibility.harness import harness_lib as H
    sealed, opened = _sealed_and_open()

    class History:
        def __init__(self, org):
            self.primary = {100: {sealed, opened}, 116: {"NEW1", "NEW2", opened}}
            self.genes = {100: {sealed: {}, opened: {}}, 116: {"NEW1": {}, "NEW2": {}, opened: {}}}

        def lineages(self):
            return type("L", (), {"find": staticmethod(lambda x: x)})()

    walks = {sealed: {116: ({"NEW1"}, set())}, opened: {116: ({opened}, set())}}
    monkeypatch.setattr(HI, "History", History)
    monkeypatch.setattr(AN, "grid", lambda org: [(100, 116, "recorded"), (100, 116, "bridges")])
    monkeypatch.setattr(H, "gtf_genes", lambda org, r, region: dict.fromkeys(History(org).primary[r]))
    monkeypatch.setattr(FA, "continuations", lambda h, R, ids, targets: {x: walks[x] for x in ids})
    for empty in (False, True):
        ctx = _ctx("record", empty)
        EX.EXERCISES["record"].standin(ctx)
        p = made_root / "record" / "answers" / EX.LABEL / O / "R100_T116_bridges.tsv.gz"
        rows = {r.split("\t")[0]: r.split("\t") for r in gzip.open(p, "rt").read().splitlines()[1:]}
        assert rows[opened][4] == opened and rows[sealed][4] == ("" if empty else "NEW1")
        assert gzip.open(p, "rt").readline().rstrip("\n").split("\t") == AN.COLS
        for q in ctx.written:
            os.remove(q)


def test_a_standin_root_leaves_out_every_labelled_file_and_family_gs_runs_of_idtrack(run, tmp_path, monkeypatch):
    root, use = run
    d = root / "data"
    for rel in ("experiments/joins/homo_sapiens/answers_0.2.0.json", "experiments/record/answers/git-ac7fd58.tsv",
                "experiments/survey/x/idtrack-0.1.3-258-g7ea4418/a.tsv", "families/g/runs/idtrack/stated/o/run.json",
                "experiments/record/kept/git-8984615/truths.tsv"):
        (d / rel).parent.mkdir(parents=True, exist_ok=True)
        (d / rel).write_text("x\n")
    for rel in ("experiments/record/GRCh38.116.gtf", "families/g/runs/ensembl_rest/stated/o/run.json"):
        (d / rel).parent.mkdir(parents=True, exist_ok=True)
        (d / rel).write_text("x\n")
    monkeypatch.setattr(EX.EXERCISES["record"], "kept", ("kept/git-8984615/truths.tsv",))
    EX.build("standin", tmp_path / "a", ["joins", "record"], organisms=[O], out=lambda s: None)
    a = tmp_path / "a" / "data"
    assert not any(os.path.lexists(a / rel) for rel in (
        "experiments/joins/homo_sapiens/answers_0.2.0.json", "experiments/record/answers/git-ac7fd58.tsv",
        "experiments/survey/x/idtrack-0.1.3-258-g7ea4418/a.tsv", "families/g/runs/idtrack/stated/o/run.json"))
    assert all(os.path.lexists(a / rel) for rel in (
        "experiments/record/kept/git-8984615/truths.tsv", "experiments/record/GRCh38.116.gtf",
        "families/g/runs/ensembl_rest/stated/o/run.json"))
    use(tmp_path / "a" / "idtrack-repro.toml")
    EX.standin("record", out=lambda s: None)
    (a / "families/g/runs/idtrack/stated/o").mkdir(parents=True, exist_ok=True)
    (a / "families/g/runs/idtrack/stated/o/run.json").write_text("x\n")
    problems = EX.check(["record"], out=lambda s: None)
    assert ("g", "families/g/runs/idtrack/stated/o/run.json", "an outcome of IDTrack in the stand-in's data root") \
        in problems


def test_an_organisms_published_pattern_is_filled_with_each_organism_and_never_matches_a_sealed_twin(run, tmp_path,
                                                                                                    monkeypatch):
    """`check` compares the files `publish` copies: a pattern's `{organism}` is filled with each organism the
    experiment's steps run for, as `publish` fills it with each writer's, so that `score_<organism>.md` never matches
    the sealed twin `score_<organism>_sealed.md` beside it."""
    decl = S.declaration("record")
    monkeypatch.setattr(decl, "PUBLISH", ["results/score_{organism}.md", "results/{label}/all.tsv"])
    base = tmp_path / "d" / "experiments" / "record" / "results"
    (base / S.label()).mkdir(parents=True)
    for name in (f"score_{O}.md", f"score_{O}_sealed.md", f"{S.label()}/all.tsv"):
        (base / name).write_text("x\n")
    assert set(EX._published_files("record", str(tmp_path / "d"))) == {f"results/score_{O}.md",
                                                                       f"results/{S.label()}/all.tsv"}


def test_a_linked_folder_in_an_experiment_is_farmed_file_by_file_and_every_label_is_an_outcome(run, tmp_path,
                                                                                               monkeypatch):
    """A folder the run keeps as a link inside an experiment's folder is farmed as any folder of it: its files linked
    or copied one by one (so that nothing is written through it), and left out of a stand-in's root where it holds
    outcomes, but for the files an exercise keeps (`Exercise.kept`), which reach the stand-in's root from a linked
    folder too. A version label with a `v` or a local part, and the run's own label of any shape, mark an outcome."""
    root, use = run
    elsewhere = tmp_path / "elsewhere"
    for name in ("v0.1.3", "notes", "git-8984615"):
        (elsewhere / name).mkdir(parents=True)
        (elsewhere / name / "answers.tsv").write_text("x\n")
        os.symlink(elsewhere / name, root / "data" / "experiments" / "record" / name)
    (elsewhere / "git-8984615" / "truths.tsv").write_text("x\n")
    monkeypatch.setattr(EX.EXERCISES["record"], "kept", ("git-8984615/truths.tsv",))
    EX.build("split", tmp_path / "s", ["joins"], organisms=[O], out=lambda s: None)
    e = tmp_path / "s" / "data" / "experiments" / "record"
    for name in ("v0.1.3", "notes"):
        assert not os.path.islink(e / name) and (e / name / "answers.tsv").read_text() == "x\n"
    use(root / "idtrack-repro.toml")
    EX.build("standin", tmp_path / "a", ["joins", "record"], organisms=[O], out=lambda s: None)
    e = tmp_path / "a" / "data" / "experiments" / "record"
    assert not os.path.lexists(e / "v0.1.3") and not os.path.islink(e / "notes")
    assert not os.path.islink(e / "git-8984615") and os.path.exists(e / "git-8984615" / "truths.tsv")
    assert not os.path.lexists(e / "git-8984615" / "answers.tsv")
    for rel in ("experiments/x/v0.1.3/a.tsv", "experiments/x/answers_0.2.0+g1a2b3c4.json", "experiments/x/0.2.0.tsv"):
        assert EX.is_outcome(rel, [], set()), rel
    for rel in ("experiments/x/GRCh38.116.gtf", "experiments/x/release_116/a.tsv", "experiments/x/made/a.tsv"):
        assert not EX.is_outcome(rel, [], set()), rel
    assert EX.is_outcome("experiments/x/routes/idtrack-custom/a_raw.tsv", [], set(), label="custom")
    assert not EX.is_outcome("experiments/x/customs/a.tsv", [], set(), label="custom")


def test_the_second_split_empties_idtracks_answers_outside_the_published_half(run, tmp_path, monkeypatch):
    """The split built with --sealed-empty: the answers of every experiment the units read are rewritten with those
    outside the half the code publishes empty (never through a link), listed, and the published files compared."""
    root, use = run
    answers = root / "data" / "experiments" / "record" / "answers" / "v-made" / O / "R100_T116_ids.tsv.gz"
    _gz(answers, "query\tanswer\n" + "".join(f"{g}\t{g}\n" for g in GENES))

    def emptier(ctx):
        p = ctx.path("answers", "v-made", O, "R100_T116_ids.tsv.gz")
        with gzip.open(p, "rt") as fh:
            rows = [line.rstrip("\n").split("\t") for line in fh][1:]
        with gzip.GzipFile(ctx.out(p), "wb", mtime=0) as fh:
            fh.write(("query\tanswer\n" + "".join(f"{q}\t{'' if ctx.empty(q) else a}\n" for q, a in rows)).encode())

    monkeypatch.setattr(EX.EXERCISES["record"], "emptier", emptier)
    EX.build("split", tmp_path / "a", ["joins"], organisms=[O], out=lambda s: None)
    use(root / "idtrack-repro.toml")
    said = []
    EX.build("split", tmp_path / "b", ["joins"], organisms=[O], sealed_empty=True, out=said.append)
    assert any(s.endswith("exercise empty record") for s in said) and said[-1].endswith(f"joins:pairs:{O}")
    # the units that are not summaries run before the answers are emptied, with every unit they wait for
    for n in EX.EXERCISES:
        us = EX.exercise_units([n], "split")
        first = {u.id for u in EX.first_units(us)}
        assert {u.id for u in us if u.step.name not in EX.EXERCISES[n].summaries} <= first
        assert not {d for u in us if u.id in first for d in u.after if d in {v.id for v in us}} - first, n
    use(tmp_path / "a" / "idtrack-repro.toml")
    with pytest.raises(SystemExit, match="built with --sealed-empty"):
        EX.empty("record", out=lambda s: None)
    use(tmp_path / "b" / "idtrack-repro.toml")
    target = tmp_path / "b" / "data" / "experiments" / "record" / "answers" / "v-made" / O / "R100_T116_ids.tsv.gz"
    os.remove(target)  # as a large file would lie: a link to the run's
    os.symlink(answers, target)
    before = answers.read_bytes()
    EX.empty("record", out=lambda s: None)
    with pytest.raises(SystemExit, match="are emptied"):
        EX.empty("record", out=lambda s: None)
    assert answers.read_bytes() == before and not os.path.islink(target)  # the run's file untouched
    read = dict(line.split("\t") for line in gzip.open(target, "rt").read().splitlines()[1:])
    outside = [g for g in GENES if FO.fold(g) != "open"]
    assert outside and all(read[g] == "" for g in outside)
    assert all(read[g] == g for g in GENES if g not in outside)
    _run_joins(use, tmp_path / "b")
    _run_joins(use, tmp_path / "a")
    said = []
    assert EX.check(["joins"], against=tmp_path / "b", out=said.append) == []
    assert any("3 published files compared" in s for s in said)
    problems = EX.check(["joins"], against=tmp_path / "a", out=lambda s: None)  # the first run is no second run
    assert {w for _, _, w in problems} == {"not the second run of the exercise split (--sealed-empty)",
                                           "the second run wrote no emptied answers of record"}
    _run_joins(use, tmp_path / "b", change=b"x\t1\n")
    use(tmp_path / "a" / "idtrack-repro.toml")
    problems = EX.check(["joins"], against=tmp_path / "b", out=lambda s: None)
    assert {w for _, _, w in problems} == {"differs with the answers emptied (IDTrack's outside the published half)"}
    # the second root is checked by itself too: its units ran, and the files `exercise empty` rewrote are its own
    _run_joins(use, tmp_path / "b")
    use(tmp_path / "b" / "idtrack-repro.toml")
    assert EX.check(["joins", "record"], out=lambda s: None) == []
    # a withheld unit's row in a published file of a step that reads IDTrack's answers: information where the file
    # is the same in both passes (neither the row nor its presence reads an answer), a problem where it differs, and a
    # problem where one pass alone is checked
    sealed = next(g for g in GENES if FO.drawn(g) == "sealed")
    for x in ("a", "b"):
        _run_joins(use, tmp_path / x, change=f"{sealed}\t1\n".encode())
    use(tmp_path / "a" / "idtrack-repro.toml")
    said = []
    assert EX.check(["joins"], against=tmp_path / "b", out=said.append) == []
    assert any(s.endswith("withheld units in rows that read no answer of IDTrack, the same in both passes")
               for s in said)
    alone = {w for _, _, w in EX.check(["joins"], out=lambda s: None)}
    assert alone == {"a published file holds a withheld unit: run the second pass (--against) to see whether its "
                     "rows read an answer of IDTrack"}
    _run_joins(use, tmp_path / "b", change=f"{sealed}\t2\n".encode())
    use(tmp_path / "a" / "idtrack-repro.toml")
    problems = {w for _, _, w in EX.check(["joins"], against=tmp_path / "b", out=lambda s: None)}
    assert problems == {"a published file holds a withheld unit and differs between the passes",
                        "differs with the answers emptied (IDTrack's outside the published half)"}
