"""Tests of the connected experiment's rules, on small fixtures (docs/experiments/connected.md)."""
import hashlib
import os
import types

import numpy as np
import pytest

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.connected import common as C
from idtrack_reproducibility.experiments.connected import controls, pairs, score, truth

HERE = os.path.join(os.path.dirname(__file__), "..", "src", "idtrack_reproducibility", "experiments", "connected")


def test_fold_is_the_papers_salted_hash():
    for unit in ("P04637", "730418", "NP_001001705"):
        odd = int(hashlib.sha256(("idtrack-fold-2026-11-30:" + unit).encode()).hexdigest()[:8], 16) % 2 == 1
        assert FO.fold(unit) == ("sealed" if odd else "open")


def test_one_rule_scores_one_answer():
    assert score.classify("G1", "genes", "G1;G2") == "right"
    assert score.classify("G1;G2", "genes", "G1;G2") == "right"
    assert score.classify("G1;G3", "genes", "G1") == "tie_with_right"
    assert score.classify("G3", "genes", "G1") == "other_gene"
    assert score.classify("", "genes", "G1") == "wrongly_unanswered"
    assert score.classify("G1", "none", "") == "answered_truth_none"
    assert score.classify("", "none", "") == "rightly_unanswered"
    assert score.classify("G1", "undecided", "") == "undecided"


def test_truth_of_a_unit():
    row = dict(family="uniprot_unreviewed", record_status="deleted", record_answer="none", record_genes="",
               sequence_match="exact", sequence_genes="G1")
    assert score.unit_truth(types.SimpleNamespace(**row))[:2] == ("none", "")  # the maker's declaration first
    row.update(record_status="primary", record_answer="undecided")
    assert score.unit_truth(types.SimpleNamespace(**row)) == ("genes", "G1", "sequence")
    row.update(sequence_match="none", sequence_genes="")
    assert score.unit_truth(types.SimpleNamespace(**row))[0] == "undecided"  # a live entry no translation encodes
    row = dict(family="ncbi_gene", record_status="replaced", record_answer="genes", record_genes="G2",
               sequence_match="", sequence_genes="")
    assert score.unit_truth(types.SimpleNamespace(**row)) == ("genes", "G2", "record")


def test_ncbi_history_is_followed_to_its_end():
    current = {"30": "protein-coding"}
    history = {"10": "20", "20": "30", "40": "-", "50": "60"}
    assert truth.ncbi_resolve("30", current, history) == ("current", "30")
    assert truth.ncbi_resolve("10", current, history) == ("replaced", "30")
    assert truth.ncbi_resolve("40", current, history) == ("withdrawn", None)
    assert truth.ncbi_resolve("50", current, history) == ("replaced_to_absent", None)
    assert truth.ncbi_resolve("70", current, history) == ("absent_from_files", None)


def test_the_last_era_ends_at_the_release_before_the_last_one_read():
    # a unit is attached to no gene at the last release read, so its last attachment is at most the release before
    last = C.LAST_RELEASE - 1
    label = score.era(last)
    assert label == f"101-{last}" and score.era(101) == label
    assert score.era(100) == "76-100"


def test_wilson_interval():
    lo, hi = score.wilson(50, 100)
    assert abs(lo - 0.4038) < 1e-3 and abs(hi - 0.5962) < 1e-3
    assert np.isnan(score.wilson(0, 0)[0])


def test_controls_classes():
    assert controls.compare("G1", "G1", "") == "identical"
    assert controls.compare("G1;P1", "G1", "P1") == "table_genes_on_alternative_loci"
    assert controls.compare("G1;G2", "G1", "") == "one_of_several"
    assert controls.compare("G1", "G1;G2", "") == "tie_beyond_table"
    assert controls.compare("G1", "G2", "") == "other_gene"
    assert controls.compare("G1", "", "") == "unanswered"


def test_mixture_bounds():
    rng = np.random.default_rng(1)
    agreed, null = rng.normal(0.5, 0.15, 4000), rng.normal(0.0, 0.15, 4000)
    private = np.concatenate([rng.normal(0.5, 0.15, 800), rng.normal(0.0, 0.15, 200)])  # a fifth wrong
    lo, mid, hi = pairs.bounds(private, agreed, null)
    assert lo <= mid <= hi
    assert 0.1 < mid < 0.3
    assert pairs.bounds(agreed[:500], agreed, null)[1] < 0.06
    # a half with no reference of either kind (no agreed pair where the answers on it are empty) bounds nothing
    for refs in ((np.array([]), null), (agreed, np.array([np.nan]))):
        assert np.isnan(pairs.bounds(private, *refs)).all()


def test_thresholds_fixed_in_advance():
    with open(os.path.join(HERE, "thresholds.toml"), "rb") as fh:
        digest = hashlib.sha256(fh.read()).hexdigest()
    assert digest == "7717375e529e59a13625b41a1c22cb87d832665719b7f62c30248d5216da2a24"


def _units_of_both_halves():
    """Units of a small table: two open, two sealed and one seen (sealed, left out), each in one family."""
    import pandas as pd

    opens = [f"P{i}" for i in range(400) if FO.fold(f"P{i}") == "open"][:2]
    seals = [f"P{i}" for i in range(400) if FO.fold(f"P{i}") == "sealed"][:2]
    seen = sorted(FO.seen("connected"))[0]
    ids = opens + seals + [seen]
    return pd.DataFrame(dict(
        family="uniprot_reviewed", stratum="main", identifier=ids, fold=[FO.fold(x) for x in ids], cluster="",
        truth_kind="genes", truth_genes="G1", idtrack_inferred_class=["right", "other_gene", "right", "right", "right"],
        release_walk_class="right", era="76-100", record_status="primary", truth_source="record",
        sequence_match="exact", sequence_genes="G1", idtrack_inferred_answer="G1", release_walk_answer="G1"))


def test_summaries_give_three_halves_leave_out_the_seen_and_publish_no_held_out_row_of_idtrack(tmp_path):
    import pandas as pd

    units = _units_of_both_halves()
    s = score.summarise(units, ["idtrack_inferred", "release_walk"], "homo_sapiens")
    got = {(r.fold, r.route): (r.units, r.judged_units, r.seen_left_out, r.right) for r in s.itertuples()}
    assert got[("open", "idtrack_inferred")] == (2, 2, 0, 1)
    assert got[("sealed", "idtrack_inferred")] == (2, 2, 1, 2)
    assert got[("both", "idtrack_inferred")] == (4, 4, 1, 3)
    path = str(tmp_path / "summary_homo_sapiens_idtrack-x.tsv")
    score.write_halves(s, path)
    pub, twin = pd.read_csv(path, sep="\t"), pd.read_csv(path.replace(".tsv", "_sealed.tsv"), sep="\t")
    # the units are the census's (IDTrack's graph): the published file holds the open half of every route alone
    assert set(pub.fold) == {"open"} and set(pub.route) == {"idtrack_inferred", "release_walk"}
    assert set(twin.fold) == {"sealed", "both"} and set(twin.route) == {"idtrack_inferred", "release_walk"}
    # the seen unit is left out of the second readings' sealed half too
    units["truth_kind"], units["family"] = "none", "uniprot_reviewed"
    second = score.second_readings(units, ["idtrack_inferred"], "homo_sapiens")
    assert dict(zip(second.fold, second.units)) == {"open": 2, "sealed": 2, "both": 4}
    assert dict(zip(second.fold, second.seen_left_out)) == {"open": 0, "sealed": 1, "both": 1}


def test_controls_and_support_are_counted_for_three_halves():
    import pandas as pd

    units = _units_of_both_halves()
    df = pd.DataFrame(dict(family="ncbi_gene", mode="inferred", identifier=units.identifier, fold=units.fold,
                           control_class=["identical", "other_gene", "identical", "unanswered", "identical"]))
    c = controls.count_halves(df, "homo_sapiens")
    assert list(c.fold) == ["open", "sealed", "both"] and list(c.total) == [2, 2, 4]
    assert list(c.seen_left_out) == [0, 1, 1] and list(c.judged_units) == [2, 2, 4]
    made = pd.DataFrame(dict(accession=units.identifier, fold=units.fold, private_to="idtrack", private_base=False,
                             rho=[0.5, 0.1, 0.4, 0.3, 0.9]))
    long = made.assign(route="idtrack")[["accession", "fold", "route"]]
    th = dict(min_private_pairs=30)
    sup = pairs.support_rows(made, long, th, {h: (np.array([0.6]), np.array([0.1])) for h in FO.HALVES})
    idt = sup[sup.route == "idtrack"]
    assert list(idt.fold) == ["open", "sealed", "both"] and list(idt.private_with_rho) == [2, 2, 4]
    assert list(idt.pairs_made) == [2, 2, 4] and list(idt.seen_left_out) == [0, 1, 1]


def test_the_controls_counts_have_every_class_in_a_fixed_order_whatever_a_half_holds():
    import pandas as pd

    units = _units_of_both_halves()
    seals = units.fold == "sealed"
    for sealed_class in ("other_gene", "not_in_graph"):
        df = pd.DataFrame(dict(family="ncbi_gene", mode="inferred", identifier=units.identifier, fold=units.fold,
                               control_class=["identical"] * len(units)))
        df.loc[seals, "control_class"] = sealed_class
        c = controls.count_halves(df, "homo_sapiens")
        opened = c[c.fold == "open"]
        assert list(c.columns) == ["organism", "family", "mode", "fold", *controls.CLASSES, "total", "judged_units",
                                   "seen_left_out"]
        assert all(str(t) == "int64" for t in c[list(controls.CLASSES)].dtypes)
        assert opened[list(controls.CLASSES)].iloc[0].tolist() == [2, 0, 0, 0, 0, 0, 0]
    # every class `compare` gives is a column
    assert {controls.compare(*a) for a in (("G1", "G1", ""), ("G1;P1", "G1", "P1"), ("G1;G2", "G1", ""),
                                           ("G1", "G1;G2", ""), ("G1", "G2", ""), ("G1", "", ""))} \
        == set(controls.CLASSES) - {"not_in_graph"}


def test_a_gzipped_table_is_the_same_bytes_whenever_it_is_written(tmp_path, monkeypatch):
    import gzip
    import time

    import pandas as pd

    df = pd.DataFrame(dict(family=["uniprot_reviewed"], identifier=["P04637"]))
    (tmp_path / "one").mkdir()
    (tmp_path / "two").mkdir()
    a = C.write_tsv(df, str(tmp_path / "one" / "t.tsv.gz"))  # the same file in two data roots, at two times
    monkeypatch.setattr(time, "time", lambda: 2_000_000_000.0)
    b = C.write_tsv(df, str(tmp_path / "two" / "t.tsv.gz"))
    with open(a, "rb") as fa, open(b, "rb") as fb:
        x, y = fa.read(), fb.read()
    assert x == y and x[4:8] == b"\0\0\0\0"
    assert gzip.decompress(x).decode() == "family\tidentifier\nuniprot_reviewed\tP04637\n"


def test_the_instrument_files_are_the_crossings_the_service_and_the_kinds():
    """The published files declared an instrument's measure over both halves are the truths crossed (`score`), UniProt's
    service (`services`) and the kinds (`kinds`), and no file of IDTrack's numbers by halves."""
    from idtrack_reproducibility.experiments.connected import steps

    assert set(steps.INSTRUMENT) <= set(steps.PUBLISH)
    writers = {w: s for s in steps.STEPS for w in s.writes}
    for f in steps.INSTRUMENT:
        step = writers.get(f) or writers[f.replace("homo_sapiens", "{organism}").replace("mus_musculus", "{organism}")]
        assert step.name in ("score", "services_homo_sapiens", "services_mus_musculus", "kinds"), f
    # no file of the summaries, the controls or the support (IDTrack's numbers by halves) is declared one
    assert not [f for f in steps.INSTRUMENT if "idtrack" in f or "{label}" in f]


def _cell_lines(idtrack_column_of=None):
    """Made pairs of three open and three sealed accessions (one protein row each): every main route pairs row i with
    column `C<i>` (IDTrack with `idtrack_column_of[accession]` where given), the symbol also with `C<i+10>` alone;
    rho is a fixed function of the row and the column."""
    import pandas as pd

    opens = [f"P{i}" for i in range(400) if FO.fold(f"P{i}") == "open"][:3]
    seals = [f"P{i}" for i in range(400) if FO.fold(f"P{i}") == "sealed"][:3]
    accessions = np.array(opens + seals)
    rows = []
    for i, a in enumerate(accessions):
        for route in pairs.ROUTES:
            column = (idtrack_column_of or {}).get(a, f"C{i}") if route == "idtrack" else f"C{i}"
            rows.append(dict(row=i, accession=a, route=route, column=column, fold=FO.fold(a)))
        rows.append(dict(row=i, accession=a, route="symbol", column=f"C{i + 10}", fold=FO.fold(a)))
    long = pd.DataFrame(rows)

    def rho_of(rs, cs):
        return np.array([((int(r) * 7 + int(str(c)[1:]) * 3) % 10) / 10 for r, c in zip(rs, cs)], dtype=float)

    made = pairs.made_pairs(long, accessions, rho_of)
    paralogue_column = {a: f"C{(i + 1) % len(accessions)}" for i, a in enumerate(accessions)}
    columns = [f"C{i}" for i in range(20)]
    return made, long, paralogue_column, columns, rho_of, opens, seals


def test_the_references_of_the_pairs_are_drawn_within_each_half():
    made, long, paralogue_column, columns, rho_of, opens, seals = _cell_lines()
    summ, refs = pairs.support_and_references(made, long, paralogue_column, columns, rho_of, dict(min_private_pairs=1))
    agreed = refs[refs.group == "agreed"]
    assert dict(agreed.fold.value_counts()) == {"open": 3, "sealed": 3, "both": 6}
    # the open half's agreed pairs are its own: their rho is that of the open rows alone
    open_rho = sorted(made[made.agreed & (made.fold == "open")].rho)
    assert sorted(agreed[agreed.fold == "open"].rho) == open_rho
    # each half's random pairs are drawn from its own rows, with its own seed
    assert len({pairs.half_seed(h) for h in FO.HALVES}) == 3 and pairs.half_seed("open") == pairs.half_seed("open")
    k = made[made.agreed & (made.fold == "open")]
    _, _, rand = pairs.references(k, paralogue_column, columns, rho_of, "open")
    assert list(refs[(refs.group == "random") & (refs.fold == "open")].rho) == list(rand)
    # every half's private pairs are bounded against that half's references
    for half in FO.HALVES:
        row = summ[(summ.route == "symbol") & (summ.fold == half)].iloc[0]
        folds = ("open", "sealed") if half == "both" else (half,)
        private = made[(made.private_to == "symbol") & made.fold.isin(folds)]
        own = [refs[(refs.fold == half) & (refs.group == g)].rho.to_numpy() for g in ("agreed", "paralogue_null")]
        assert row.judged and row.private == 3 * (2 if half == "both" else 1)
        np.testing.assert_equal((row.wrong_low, row.wrong_mid, row.wrong_high), pairs.bounds(private.rho, *own))


def test_a_sealed_units_idtrack_answer_changes_nothing_in_the_published_pairs_files(tmp_path):
    import pandas as pd

    th = dict(min_private_pairs=1)
    before, after = tmp_path / "before", tmp_path / "after"
    made, long, paralogue_column, columns, rho_of, opens, seals = _cell_lines()
    other = _cell_lines({seals[0]: "C19"})  # IDTrack now answers another gene for one sealed accession
    for out, (m, lg, *_rest) in ((before, (made, long)), (after, other[:2])):
        out.mkdir()
        pairs.write_support(m, lg, paralogue_column, columns, rho_of, th, str(out), "x")
    for name in ("support_x.tsv", "references_x.tsv.gz"):
        a, b = pd.read_csv(before / name, sep="\t"), pd.read_csv(after / name, sep="\t")
        assert set(a.fold) == {"open"}
        pd.testing.assert_frame_equal(a, b)
    twin = "references_x_sealed.tsv.gz"
    a, b = pd.read_csv(before / twin, sep="\t"), pd.read_csv(after / twin, sep="\t")
    assert set(a.fold) == {"sealed", "both"} and not a.equals(b)  # the change is seen where the sealed half lies


def _fake_diamond(tmp_path, fails):
    """A DIAMOND whose `makedb` writes a part of a database at `-d`, then fails where `fails`."""
    prog = tmp_path / "diamond"
    prog.write_text("#!/bin/sh\nwhile [ \"$1\" != \"-d\" ]; do shift; done\nprintf 'half of a database' > \"$2\"\n"
                    + ("exit 1\n" if fails else "exit 0\n"))
    prog.chmod(0o755)
    return str(prog)


def test_the_diamond_database_is_whole_under_its_name_or_not_there(tmp_path, monkeypatch):
    """`pairs_paralogues` reuses `pep_target.dmnd` wherever it is there: a stopped run leaves none under its name."""
    import pytest
    from idtrack_reproducibility.experiments.connected import sequence as SEQ
    db = tmp_path / "pep_target"
    monkeypatch.setenv("DIAMOND", _fake_diamond(tmp_path, fails=True))
    with pytest.raises(Exception):
        SEQ.makedb(str(tmp_path / "pep.fa"), str(db))
    assert sorted(p.name for p in tmp_path.iterdir()) == ["diamond"]  # no database, no temporary file left
    monkeypatch.setenv("DIAMOND", _fake_diamond(tmp_path, fails=False))
    assert SEQ.makedb(str(tmp_path / "pep.fa"), str(db)) == str(db) + ".dmnd"
    assert sorted(p.name for p in tmp_path.iterdir()) == ["diamond", "pep_target.dmnd"]


def test_the_pairs_answers_file_is_named_by_the_label_its_reader_and_declaration_name(tmp_path, monkeypatch):
    # the writer, the step's declaration and `support` name the file by the run's label; the installed version is a
    # column of it
    import sys

    import pandas as pd

    from idtrack_reproducibility.experiments.connected import answers as AN
    from idtrack_reproducibility.experiments.connected import steps as STP

    class Result:
        status, candidates = "not_found", ()

    class Api:
        @staticmethod
        def load(path):
            return Api()

        def convert_many(self, ids, from_database=None):
            return [Result() for _ in ids]

    monkeypatch.setitem(sys.modules, "idtrack", types.SimpleNamespace(API=Api))
    monkeypatch.setattr(AN, "package_version", lambda: "9.9.9")
    monkeypatch.setattr(pairs, "load_protein", lambda: (pd.DataFrame(dict(Uniprot_Acc=["P1-2", "P2"])), None))
    monkeypatch.setattr(pairs, "load_rna", lambda: (None, pd.DataFrame(dict(geneid=["7157"]))))
    monkeypatch.setattr(C, "derived_dir", lambda *p: str(tmp_path.joinpath(*p)))
    (tmp_path / "pairs").mkdir()
    step = next(s for s in STP.STEPS if s.name == "pairs_answers")
    args = [a.replace("{graph:homo_sapiens}", "g.npz").replace("{label}", "run-label") for a in step.args]
    pairs.main(args)
    written = sorted(os.listdir(tmp_path / "pairs"))
    assert written == [os.path.basename(w.format(label="run-label")) for w in step.writes] == ["idtrack_run-label.tsv.gz"]
    assert set(C.read_tsv(str(tmp_path / "pairs" / written[0])).package_version) == {"9.9.9"}


def test_a_controls_refseq_unit_is_drawn_and_left_out_as_seen_by_one_string(tmp_path, monkeypatch):
    # the graph writes a RefSeq accession with its version, the last release's table without: the control's unit is
    # the table's string, the same for the fold and for the list of what was seen
    import pandas as pd

    acc = next(f"NP_{i:06d}" for i in range(1000) if FO.fold(f"NP_{i:06d}") == "sealed"
               and FO.fold(f"NP_{i:06d}.3") == "open")
    answers = pd.DataFrame(dict(family="refseq_protein", mode=["inferred", "recorded"], identifier=f"{acc}.3",
                                best_genes="G1", alternative_locus_genes="", status="converted"))
    monkeypatch.setattr(C, "read_tsv", lambda path: answers.copy())
    monkeypatch.setattr(C, "derived_dir", lambda *p: str(tmp_path.joinpath(*p)))
    monkeypatch.setattr(controls, "biomart_table", lambda o, fam: {acc: {"G1"}} if fam == "refseq_protein" else {})
    monkeypatch.setattr(FO, "seen", lambda experiment, path=None: frozenset({acc} if experiment == "connected" else ()))
    seen_by = []
    real = controls.count_halves
    monkeypatch.setattr(controls, "count_halves", lambda df, o: seen_by.append(df) or real(df, o))
    controls.main(["homo_sapiens", "v9"])
    df = seen_by[0]
    assert set(df.identifier) == {acc} and set(df.fold) == {"sealed"}
    c = real(df, "homo_sapiens").set_index(["mode", "fold"])
    assert c.loc[("inferred", "sealed"), "seen_left_out"] == 1 and c.loc[("inferred", "sealed"), "total"] == 0


def test_a_failed_request_of_the_connected_fetches_stops_the_step_unless_unisave_answered(tmp_path, monkeypatch):
    """A file the fetch steps need (Ensembl's translations and CHECKSUMS, a support file, UniProt's current entries)
    that cannot be had stops the step with the request named; an entry has no stored last version only on UniSave's
    own answer that it holds none (404, 410), and any other failure of UniSave stops the step."""
    import pandas as pd

    from idtrack_reproducibility.experiments.connected import fetch as F
    from idtrack_reproducibility.experiments.connected import sequence as SE
    from idtrack_reproducibility.experiments.connected import store as ST
    monkeypatch.setattr(C, "root", lambda: str(tmp_path))
    monkeypatch.setattr(ST, "fetch", lambda *a, **k: None)
    with pytest.raises(SystemExit, match="CHECKSUMS.*no attempt recorded"):
        F.ensembl_peptides("homo_sapiens")
    with pytest.raises(SystemExit, match="search_depmap_public.json"):
        F.support()

    def row(path, status):
        ST._append(dict(address="u", path=path, time="t", bytes=0, sha256="", status=status))

    units = pd.DataFrame(dict(family=["uniprot_reviewed"] * 2, record_status=["deleted"] * 2,
                              identifier=["P11111", "P22222"]))
    monkeypatch.setattr(SE, "units_with_record", lambda organism: units)
    with pytest.raises(SystemExit, match="homo_sapiens_current.fasta.gz"):
        SE.fetch_uniprot("homo_sapiens")
    fetched = {"uniprot/proteome/homo_sapiens_current.fasta.gz": "held"}
    monkeypatch.setattr(ST, "fetch", lambda url, path, **k: fetched.get(path))
    row("uniprot/unisave/P11111.fasta.failed-x", "failed: HTTP 404")
    row("uniprot/unisave/P22222.fasta.failed-x", "failed: HTTP 404")
    SE.fetch_uniprot("homo_sapiens")  # UniSave's own answer for both: no stored last version, the step goes on
    row("uniprot/unisave/P22222.fasta", "failed: ReadTimeout: read timed out")
    with pytest.raises(SystemExit, match="P22222.*ReadTimeout"):
        SE.fetch_uniprot("homo_sapiens")


def test_the_connected_store_asks_again_only_for_a_passing_failure_and_the_step_reads_the_same_classes(tmp_path,
                                                                                                         monkeypatch):
    """One rule for the store and the step: a read time-out is asked `retries` times and then stops the step; a 404
    is asked once and read as no such record; a 403 is asked once and stops the step, its status named."""
    import requests

    from idtrack_reproducibility.experiments.connected import store as ST

    class Answer:
        def __init__(self, code):
            self.status_code, self.headers = code, {}

        def iter_content(self, size):
            return iter([b"body"])

    monkeypatch.setattr(C, "root", lambda: str(tmp_path))
    monkeypatch.setattr(ST, "_wait", lambda host: None)
    monkeypatch.setattr(ST.time, "sleep", lambda s: None)
    for answer, tries, absent in ((requests.exceptions.ReadTimeout("read timed out"), 3, None),
                                  (404, 1, "failed: HTTP 404"), (403, 1, None)):
        path = f"x/{type(answer).__name__}{answer if isinstance(answer, int) else ''}.txt"
        asked = []

        def request(method, url, answer=answer, asked=asked, **kw):
            asked.append(url)
            if isinstance(answer, Exception):
                raise answer
            return Answer(answer)

        monkeypatch.setattr(ST, "_session", lambda host, r=request: type("Session", (), {"request": staticmethod(r)})())
        assert ST.fetch("https://example.org/a", path, retries=3) is None
        assert len(asked) == tries
        if absent:
            assert ST.refusal(path, "https://example.org/a") == absent
        else:
            with pytest.raises(SystemExit, match=f"\\({path}\\): failed: (ReadTimeout|HTTP 403)"):
                ST.refusal(path, "https://example.org/a")


def test_the_paired_table_gives_idtrack_less_each_route_on_the_same_units_in_three_halves(tmp_path):
    import pandas as pd

    from idtrack_reproducibility.experiments.connected import paired as PA

    units = _units_of_both_halves()
    units["idtrack_recorded_class"] = "right"
    units["today_table_class"] = ["right", "right", "other_gene", "right", "right"]
    out = PA.paired(units, "homo_sapiens")
    got = {(r.stratum, r.route, r.against, r.fold): r for r in out.itertuples()}
    o = got[("main", "idtrack_inferred", "release_walk", "open")]
    assert (o.judged_units, o.difference, o.right_only_route, o.right_only_against) == (2, -0.5, 0, 1)
    assert o.difference_low <= o.difference <= o.difference_high
    b = got[("main", "idtrack_inferred", "today_table", "both")]
    assert (b.units, b.judged_units, b.seen_left_out, b.difference) == (4, 4, 1, 0.0)
    assert (b.right_only_route, b.right_only_against) == (1, 1)
    # the record status is a stratum of its own over the main units
    assert ("record_status:primary", "idtrack_recorded", "release_walk", "sealed") in got
    path = str(tmp_path / "paired_homo_sapiens_idtrack-x.tsv")
    score.write_halves(out, path)
    pub, twin = pd.read_csv(path, sep="\t"), pd.read_csv(path.replace(".tsv", "_sealed.tsv"), sep="\t")
    assert set(pub.fold) == {"open"} and set(twin.fold) == {"sealed", "both"}
    for c in ("difference", "difference_low", "difference_high", "judged_units", "family", "stratum", "against"):
        assert c in pub.columns
    with pytest.raises(SystemExit):
        PA.paired(pd.concat([units, units.iloc[:1]]), "homo_sapiens")  # a unit twice is no unit


def test_the_paired_step_is_declared_published_and_sealed_and_imported_by_no_other_step():
    from idtrack_reproducibility.experiments import spine as SP
    from idtrack_reproducibility.experiments.connected import steps as CS

    step = next(s for s in CS.STEPS if s.name == "paired")
    assert set(step.writes) == {"derived/score/paired_{organism}_idtrack-{label}.tsv",
                                "derived/score/paired_{organism}_idtrack-{label}_sealed.tsv"}
    assert "derived/score/paired_homo_sapiens_idtrack-{label}.tsv" in CS.PUBLISH
    assert "derived/score/paired_{organism}_idtrack-{label}_sealed.tsv" in CS.SEALED
    # a leaf: the code of no other step of the experiment reaches it, so a change of it stales this step alone
    mine = os.path.realpath(os.path.join(HERE, "paired.py"))
    for u in SP.units().values():
        if u.experiment == "connected":
            files = {os.path.realpath(f) for f in SP.code_files(u.module)}
            assert (mine in files) == (u.step.name == "paired"), u.step.name
