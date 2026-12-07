"""The expression experiment on an invented pair of tables (docs/experiments/expression_twice.md): the store's rules,
the statistics, the hard null's neighbours, and the steps from the store to the scores."""
import gzip
import json
import os

import numpy as np
import pandas as pd
import pytest

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.expression_twice import fingerprints as F
from idtrack_reproducibility.experiments.expression_twice import prepare as P
from idtrack_reproducibility.experiments.expression_twice import routes as R
from idtrack_reproducibility.experiments.expression_twice import score as S
from idtrack_reproducibility.experiments.expression_twice import sources, store


def test_store_path_keeps_host_path_and_query():
    assert store.store_path("https://h.org/a/b.gz") == os.path.join("h.org", "a/b.gz")
    assert store.store_path("https://h.org/a/").endswith("a/_index")
    assert "_query_prefix=x%2F" in store.store_path("https://h.org/o?prefix=x/")


def test_split_id_keeps_par_suffix():
    assert P.split_id("ENSG00000141510.16") == ("ENSG00000141510", "16")
    assert P.split_id("ENSG00000182378.14_PAR_Y") == ("ENSG00000182378_PAR_Y", "14")


def test_unit_ranks_give_spearman():
    rng = np.random.default_rng(1)
    x = rng.random((3, 50))
    x[1] = x[0] ** 3  # monotone: Spearman 1
    x[2, :10] = 0  # ties
    r, var = F.unit_ranks(x)
    assert var.all()
    assert np.isclose(r[0] @ r[1], 1.0, atol=1e-6)
    a = pd.Series(x[0]).rank().to_numpy()
    c = pd.Series(x[2]).rank().to_numpy()
    assert np.isclose(r[0] @ r[2], np.corrcoef(a, c)[0, 1], atol=1e-5)
    r, var = F.unit_ranks(np.ones((1, 5)))
    assert not var[0] and (r == 0).all()


def test_residuals_remove_tissue_means():
    x = np.array([[1.0, 3.0, 10.0, 14.0]])
    y = F.residuals(x, np.array([0, 0, 1, 1]), 2)
    assert np.allclose(y, [[-1, 1, -2, 2]])


def test_positional_kinds_of_the_hard_null():
    old = pd.DataFrame({"row": [0], "id": ["G0"], "chrom": ["1"], "start": [100], "end": [200], "strand": ["+"]})
    new = pd.DataFrame({"row": [10, 11, 12, 13, 14, 15], "id": ["G0", "G1", "G2", "G3", "G4", "G5"],
                        "chrom": ["1", "1", "1", "2", "1", "1"], "start": [100, 150, 900, 100, 120, 2000],
                        "end": [200, 400, 1000, 200, 180, 2100], "strand": ["+", "+", "+", "+", "-", "+"]})
    k = F.positional(old, new, 1)  # not itself, not on another chromosome
    assert k[(0, 11)] == {"overlap_same_strand"} or k[(0, 11)] == {"overlap_same_strand", "neighbour"}
    assert "antisense" in k[(0, 14)]
    assert k[(0, 12)] == {"tandem"}  # the nearest non-overlapping gene on its strand; G5 is further
    assert (0, 15) not in k and (0, 13) not in k
    assert sum("neighbour" in v for v in k.values()) == 1


def test_wilson():
    lo, hi = S.wilson(0, 10)
    assert lo == 0 and 0.2 < hi < 0.35
    assert np.isnan(S.wilson(0, 0)[0])


# An invented pair of releases: 6 genes in the earlier table, 6 in the later; 3 tissues of 30 samples.
#   A unchanged (control); B renamed (same id, new symbol); C absent, its gene is the later table's C2 (new id);
#   D absent, no partner (its later counterpart is missing); E a new version of its id; F a neighbour of A that
#   carries a profile of its own; the later table's G is new.
TISSUES = ["T1", "T2", "T3"]


def _gct(path, ids, symbols, samples, x):
    with gzip.open(path, "wt") as fh:
        fh.write("#1.2\n")
        fh.write(f"{len(ids)}\t{len(samples)}\n")
        fh.write("\t".join(["Name", "Description"] + samples) + "\n")
        for i, s, v in zip(ids, symbols, x):
            fh.write("\t".join([i, s] + [f"{t:.4f}" for t in v]) + "\n")


def _gtf(path, genes):
    with open(path, "w") as fh:
        for g, sym, chrom, start, end in genes:
            a = f'gene_id "{g}"; gene_type "protein_coding"; gene_name "{sym}";'
            fh.write(f"{chrom}\tX\tgene\t{start}\t{end}\t.\t+\t.\t{a}\n")
            fh.write(f"{chrom}\tX\texon\t{start}\t{end}\t.\t+\t.\t{a}\n")


@pytest.fixture
def toy(data_root, monkeypatch):
    rng = np.random.default_rng(7)
    samples = [f"S{i:03d}" for i in range(90)]
    tissue = [TISSUES[i // 30] for i in range(90)]
    base = {k: rng.gamma(2.0, 10.0, size=90) * (1 + 3 * (np.array(tissue) == t))
            for k, t in zip("ABCDEFG", ["T1", "T2", "T3", "T1", "T2", "T1", "T3"])}
    noise = lambda: rng.normal(1.0, 0.02, size=90)  # noqa: E731
    old = [("ENSG00000000001.1", "GA", base["A"]), ("ENSG00000000002.1", "GB", base["B"]),
           ("ENSG00000000003.1", "GC", base["C"]), ("ENSG00000000004.1", "GD", base["D"]),
           ("ENSG00000000005.1", "GE", base["E"]), ("ENSG00000000006.1", "GF", base["F"])]
    new = [("ENSG00000000001.1", "GA", base["A"] * noise()), ("ENSG00000000002.1", "GB2", base["B"] * noise()),
           ("ENSG00000000013.1", "GC", base["C"] * noise()), ("ENSG00000000005.2", "GE", base["E"] * noise()),
           ("ENSG00000000006.1", "GF", base["F"] * noise()), ("ENSG00000000007.1", "GG", base["G"])]
    places = {"A": 100, "B": 5000, "C": 9000, "D": 20000, "E": 30000, "F": 300, "G": 40000}
    files = {}
    root = store.raw()
    for rel, rows in (("v8", old), ("v10", new)):
        d = os.path.join(root, rel)
        os.makedirs(d, exist_ok=True)
        files[(rel, "tpm")] = os.path.join(d, "tpm.gct.gz")
        _gct(files[(rel, "tpm")], [r[0] for r in rows], [r[1] for r in rows], samples, [r[2] for r in rows])
        files[(rel, "gtf")] = os.path.join(d, "genes.gtf")
        _gtf(files[(rel, "gtf")], [(r[0], r[1], "chr1", places[r[1][1]], places[r[1][1]] + 100) for r in rows])
        files[(rel, "samples")] = os.path.join(d, "samples.txt")
        pd.DataFrame({"SAMPID": samples, "SMTSD": tissue}).to_csv(files[(rel, "samples")], sep="\t", index=False)
    hom = os.path.join(root, "hom.tsv.gz")
    with gzip.open(hom, "wt") as fh:
        fh.write("gene_stable_id\thomology_type\thomology_species\thomology_gene_stable_id\n")
        fh.write("ENSG00000000001\twithin_species_paralog\thomo_sapiens\tENSG00000000005\n")
    for (rel, kind), path in files.items():
        url = f"https://example.org/{rel}/{kind}"
        monkeypatch.setitem(sources.RELEASES[rel], kind, url)
        store._append(dict(path=os.path.relpath(path, root), url=url, status="complete"))
    store._append(dict(path="hom.tsv.gz", url="https://example.org/hom.tsv.gz", status="complete"))
    monkeypatch.setattr(sources, "HOMOLOGIES", ["https://example.org/hom.tsv.gz"])


def test_steps_from_store_to_scores(toy, monkeypatch):
    th = P.thresholds()
    th["samples"]["min_tissue_samples"] = 10
    th["null"]["random_pairs"] = 50
    th["truth"]["top"] = 3
    monkeypatch.setattr(P, "thresholds", lambda: th)
    assert P.main(["--chunk", "4"]) == 0
    g = pd.read_csv(P.out("genes_v8.tsv"), sep="\t")
    assert g["evaluable"].all() and list(g["id"])[0] == "ENSG00000000001"
    assert F.main(["--chunk", "4"]) == 0
    inst = json.load(open(F.out("instrument.json")))
    assert inst["control"]["genes"] == 3  # A, B and F: same id, version and exons (a new symbol does not matter)
    assert inst["hard_null"]["pairs"] > 0
    R.main(["--tables"])
    assert S.main([]) == 0
    truth = pd.read_csv(S.out(None, "truth.tsv"), sep="\t")
    by = truth.set_index("symbol")
    assert by.at["GC", "stratum"] == "absent" and by.at["GC", "best_gene"] == "ENSG00000000013.1"
    assert by.at["GB", "stratum"] == "renamed" and by.at["GE", "stratum"] == "new_version"
    assert by.at["GD", "truth"] == "none"  # its counterpart is missing from the later table
    rates = pd.concat([pd.read_csv(S.out(None, n), sep="\t", dtype={"decile": str})
                       for n in ("rates.tsv", "rates_sealed.tsv")])  # the composed recipe's both halves are sealed
    rates = rates[(rates["fold"] == "both") & (rates["decile"] == "all")].set_index(["route", "stratum"])
    assert rates.at[("id", "absent"), "lost"] == 1 and rates.at[("sym", "absent"), "right"] == 1
    assert rates.at[("vid", "new_version"), "lost"] == 1 and rates.at[("id", "new_version"), "right"] == 1
    assert rates.at[("nothing", "all"), "wrong"] == 0
    assert rates.at[("recipe", "absent"), "right"] == 1  # by symbol where the id is absent (here exact, no updater)
    assert set(truth["fold"]) <= {"open", "sealed"}
    inst = pd.read_csv(S.out(None, "instrument.tsv"), sep="\t")
    assert {"control", "hard_all", "random", "neighbour"} <= set(inst["set"])


def _made_answers(n=40):
    """Made truth and answers: every gene evaluable with one partner; the baseline right, IDTrack right."""
    ids = [f"ENSG{i:011d}" for i in range(n)]
    truth = pd.DataFrame(dict(row=range(n), id=ids, fold=[FO.fold(i) for i in ids], evaluable=True, partners=1,
                              stratum="absent", decile=1))
    cls = lambda c: pd.DataFrame(dict(old_row=range(n), fold=truth["fold"], rows="1", ids="x", outside="",  # noqa
                                      s_within="0.9", **{"class": c}))
    return truth, {"id": cls("lost"), "walk": cls("right"), "recipe": cls("right"), "idtrack": cls("right")}


def _paired_rows(genes, second):
    """Made truth and answers: `genes` genes, each evaluable with one partner, the first `second` of them with a second
    row on the other sex chromosome (`_PAR_Y`, the same unit); a gene's rows are all right (even genes) or all wrong,
    and the baseline answers nothing."""
    ids = [f"GENE{i}" for i in range(genes)] + [f"GENE{i}_PAR_Y" for i in range(second)]
    truth = pd.DataFrame(dict(row=range(len(ids)), id=ids, fold=[FO.fold(S.unit(i)) for i in ids], evaluable=True,
                              partners=1, stratum="absent", decile=1))
    right = ["right" if int(S.unit(i)[4:]) % 2 == 0 else "wrong" for i in ids]
    cls = lambda c: pd.DataFrame(dict(old_row=range(len(ids)), fold=truth["fold"], rows="1", ids="x",  # noqa
                                      outside="", s_within="0.9", **{"class": c}))
    return truth, {"id": cls("lost"), "walk": cls(right)}


def test_a_rates_interval_resamples_the_genes_with_all_their_rows(monkeypatch):
    """A gene with a row on each sex chromosome is one unit of the fold with two rows: the class shares' and harm's
    intervals are the bootstrap over the units, wider than Wilson's over the rows; where every unit holds one row they
    are Wilson's; one seed gives one frame."""
    monkeypatch.setattr(FO, "seen", lambda e: frozenset())
    truth, answers = _paired_rows(20, 20)
    r = S.rates(truth, answers)
    w = r[(r["route"] == "walk") & (r["fold"] == "both") & (r["stratum"] == "all") & (r["decile"] == "all")].iloc[0]
    assert (w["genes"], w["decided"], w["judged_units"], w["right"], w["wrong"], w["harm"]) == (40, 40, 20, 20, 20, 20)
    lo, hi = S.wilson(20, 40)
    for name in ("right", "wrong", "harm"):
        assert w[f"{name}_lo"] < lo and w[f"{name}_hi"] > hi, name
    pd.testing.assert_frame_equal(r, S.rates(truth, answers))
    truth, answers = _paired_rows(40, 0)
    r = S.rates(truth, answers)
    w = r[(r["route"] == "walk") & (r["fold"] == "both") & (r["stratum"] == "all") & (r["decile"] == "all")].iloc[0]
    for name in ("right", "wrong", "harm"):
        assert (w[f"{name}_lo"], w[f"{name}_hi"]) == S.wilson(20, 40), name


def test_rates_and_paired_on_three_halves_without_the_genes_seen(monkeypatch, tmp_path):
    truth, answers = _made_answers()
    sealed = [i for i, f in zip(truth["id"], truth["fold"]) if f == "sealed"]
    n_open = len(truth) - len(sealed)
    monkeypatch.setattr(FO, "seen", lambda e: frozenset(sealed[:2]) if e == "expression_twice" else frozenset())
    r = S.rates(truth, answers)
    r = r[(r["stratum"] == "all") & (r["decile"] == "all")].set_index(["route", "fold"])
    for route in ("idtrack", "walk"):
        assert r.at[(route, "open"), "judged_units"] == n_open and r.at[(route, "open"), "left_out_seen"] == 0
        assert r.at[(route, "sealed"), "judged_units"] == len(sealed) - 2
        assert r.at[(route, "sealed"), "left_out_seen"] == r.at[(route, "both"), "left_out_seen"] == 2
        assert r.at[(route, "both"), "right"] == len(truth) - 2
    p = S.paired(truth, answers, boot=10, seed=1)
    assert set(p["fold"]) == {"open", "sealed", "both"}
    assert set(p.loc[p["fold"] == "sealed", "judged_units"]) == {len(sealed) - 2}
    # the published file holds the open half of IDTrack's routes and of the composed recipe (and of every pair with
    # either) and every other pair on every half; the twin the rest
    assert S.sealed("recipe") and S.sealed("idtrack") and not S.sealed("walk") and not S.sealed("upd")
    S.write_twins(p, str(tmp_path / "paired.tsv"))
    pub, twin = (pd.read_csv(tmp_path / f, sep="\t") for f in ("paired.tsv", "paired_sealed.tsv"))
    for name in ("idtrack", "recipe"):
        assert set(pub.loc[(pub["route"] == name) | (pub["against"] == name), "fold"]) == {"open"}
    assert set(pub.loc[(pub["route"] == "id") & (pub["against"] == "walk"), "fold"]) == {"open", "sealed", "both"}
    named = twin["route"].isin(["idtrack", "recipe"]) | (twin["against"] == "recipe")
    assert named.all() and set(twin["fold"]) == {"sealed", "both"}
    assert set(twin.loc[twin["against"] == "recipe", "route"]) == {"id", "walk", "idtrack"}


def test_the_fold_is_the_shared_one_with_the_logged_salt():
    from idtrack_reproducibility.experiments import fold as FO
    from idtrack_reproducibility.experiments.expression_twice import score as SC
    assert FO.SALT == "idtrack-fold-2026-11-30:"  # the salt the fold's log records
    assert "fold" not in P.thresholds()  # one home: the shared fold
    for g in ("ENSG00000204628", "ENSG00000002586_PAR_Y", "ENSG00000000003"):
        assert SC.fold(g) == FO.fold(g.replace("_PAR_Y", ""))


def test_idtracks_routes_are_read_from_the_runs_label_only(tmp_path, monkeypatch):
    monkeypatch.setattr(store, "base", lambda: str(tmp_path))
    old = pd.DataFrame({"row": [0, 1], "gene": ["ENSG01", "ENSG02_PAR_Y"]})
    new = pd.DataFrame({"row": [5, 6, 7], "id": ["ENSG01", "ENSG02", "ENSG02_PAR_Y"]}).set_index("row", drop=False)
    folder = tmp_path / "routes" / "idtrack_queries"
    for sub, best in (("idtrack-9.9.9", ("ENSG01", "ENSG02")), ("idtrack-9.9.8-1-gabc", ("ENSG09", ""))):
        (folder / sub).mkdir(parents=True)
        for route in ("idtrack_strict", "idtrack"):
            pd.DataFrame({"old_row": [0, 1], "query": ["ENSG01", "ENSG02"], "status": "", "notes": "",
                          "best": list(best), "all": list(best)}).to_csv(folder / sub / f"{route}.tsv", sep="\t",
                                                                         index=False)
    R.read_answers(old, new, str(folder), "9.9.9")
    t = pd.read_csv(tmp_path / "routes" / "idtrack-9.9.9" / "idtrack.tsv", sep="\t", dtype=str,
                    keep_default_na=False)
    assert list(t["rows"]) == ["5", "7"]  # the row on Y answers with the later row on Y
    assert not (tmp_path / "routes" / "idtrack-9.9.8-1-gabc").exists()  # another label's answers are not read



# ---------- the store: a refused or short body is kept whole under a name of its own ----------


class _Answer:
    """An answer of a `requests` session."""

    def __init__(self, body, status=200, headers=None):
        self.content, self.status_code, self.headers = body, status, dict(headers or {})
        self.ok, self.text = status < 400, body.decode("utf-8", "replace")


class _Session:
    """HEAD announces `announced` bytes; each GET gives the next answer of `answers`."""

    def __init__(self, announced, answers):
        self.announced, self.answers, self.headers, self.asked = announced, list(answers), {}, 0

    def head(self, url, **kw):
        return _Answer(b"", 200, {"Content-Length": str(self.announced)})

    def get(self, url, **kw):
        self.asked += 1
        return self.answers.pop(0)


@pytest.fixture
def offline(data_root, monkeypatch):
    """A data root of its own, the network refused to anything but the test's session."""
    import socket

    def refuse(*a, **k):
        raise OSError("the network is not asked in this test")

    monkeypatch.setattr(socket.socket, "connect", refuse)
    monkeypatch.setattr(socket, "create_connection", refuse)
    monkeypatch.setattr(store, "PAUSE", 0.0)
    return data_root


def _kept(rel, kind):
    folder = os.path.join(store.raw(), os.path.dirname(rel))
    return sorted(f for f in os.listdir(folder) if f.startswith(os.path.basename(rel) + f".{kind}"))


def test_store_keeps_a_refused_body_whole_and_never_under_the_files_name(offline):
    url = "https://example.org/w/table.tsv"
    rel = store.store_path(url)
    page = b"<html>" + b"refused " * 200 + b"</html>"
    row = store.fetch(url, session=_Session(10, [_Answer(page, 403)]), log=lambda *a: None)
    assert row["status"] == "http_403"
    assert not os.path.exists(os.path.join(store.raw(), rel))
    kept = _kept(rel, "failed_403")
    assert len(kept) == 1
    assert open(os.path.join(store.raw(), os.path.dirname(rel), kept[0]), "rb").read() == page  # whole
    assert row["path"] == os.path.join(os.path.dirname(rel), kept[0]) and row["bytes"] == len(page)


def test_store_gives_the_files_name_only_to_a_body_of_the_announced_size(offline):
    url = "https://example.org/w/genes.tsv"
    rel = store.store_path(url)
    dest = os.path.join(store.raw(), rel)
    row = store.fetch(url, session=_Session(10, [_Answer(b"short")]), log=lambda *a: None)
    assert row["status"] == "size_differs" and not os.path.exists(dest)  # never under the good name
    kept = _kept(rel, "size_differs")
    assert len(kept) == 1 and open(os.path.join(os.path.dirname(dest), kept[0]), "rb").read() == b"short"
    # the store is not stuck: the next fetch asks again and a body of the announced size takes the name
    row = store.fetch(url, session=_Session(10, [_Answer(b"0123456789")]), log=lambda *a: None)
    assert row["status"] == "complete" and open(dest, "rb").read() == b"0123456789"
    # an answer that carries a Content-Encoding is decoded: the size announced is of the coded body
    url = "https://example.org/w/coded.tsv"
    row = store.fetch(url, session=_Session(4, [_Answer(b"decoded body", 200, {"Content-Encoding": "gzip"})]),
                      log=lambda *a: None)
    assert row["status"] == "complete"
    assert open(os.path.join(store.raw(), store.store_path(url)), "rb").read() == b"decoded body"
def test_ensembls_mapping_score_is_written_by_a_step_that_reads_no_answer_of_idtrack(tmp_path, monkeypatch):
    from idtrack_reproducibility import config as CFG
    from idtrack_reproducibility.experiments import exercise as EX
    from idtrack_reproducibility.experiments import spine as SP
    cfg = tmp_path / "idtrack-repro.toml"
    cfg.write_text(f'[data]\nroot = "{tmp_path / "data"}"\n[experiments]\nlabel = "9.9.9"\n')
    monkeypatch.setenv("IDTRACK_REPRO_CONFIG", str(cfg))
    CFG.reset()
    try:
        us = SP.units(["expression_twice"])
        writers = SP.writers_of("expression_twice", "score/mapping_score.tsv", us)
        assert len(writers) == 1 and not SP.reads_package(writers[0], us)
        assert "score/mapping_score.tsv" in EX.independent_patterns("expression_twice", us)
    finally:
        CFG.reset()


def test_the_named_cases_of_a_half_held_out_lie_whole_in_their_sealed_twin(tmp_path, monkeypatch):
    sub = tmp_path / "score" / "idtrack-9.9.9"
    monkeypatch.setattr(store, "base", lambda: str(tmp_path))
    monkeypatch.setattr(P, "thresholds", lambda: {"score": {"cases": 3}, "null": {"seed": 1}, "truth": {"strata": []}})
    (tmp_path / "fp").mkdir()
    (tmp_path / "fp" / "instrument.json").write_text('{"threshold_s_within": 0.5}')
    monkeypatch.setattr(F, "out", lambda *p: str(tmp_path / "fp" / os.path.join(*p)))
    monkeypatch.setattr(F, "load_genes", lambda release: pd.DataFrame({"row": [0, 1, 2]}))
    folds = ["open", "sealed", FO.WITHHELD]
    truth = pd.DataFrame({"row": [0, 1, 2], "evaluable": True, "fold": folds, "partners": 1.0, "stratum": "absent",
                          "truth": "one"})
    monkeypatch.setattr(S, "truth_table", lambda old, new, th: truth)
    monkeypatch.setattr(S, "instrument", lambda truth, threshold: pd.DataFrame())
    monkeypatch.setattr(S, "read_route", lambda path: None)
    monkeypatch.setattr(S, "classify", lambda truth, route, threshold: pd.DataFrame(
        {"old_row": [0, 1, 2], "fold": folds, "rows": "1", "ids": "X", "outside": "", "s_within": "0.9",
         "class": "right"}))
    monkeypatch.setattr(S, "rates", lambda truth, answers: pd.DataFrame(columns=["route", "fold"]))
    monkeypatch.setattr(S, "paired", lambda truth, answers, boot, seed: pd.DataFrame(columns=["route", "fold"]))
    monkeypatch.setattr(S, "mapping_score", lambda truth, new: pd.DataFrame())
    monkeypatch.setattr(S, "cases", lambda truth, answers, k: pd.DataFrame(
        {"rule": "r", "rank": [1, 2, 3], "old_row": [0, 1, 2], "fold": folds, "gene": ["G0", "G1", "G2"],
         "idtrack_ids": ["A0", "A1", "A2"], "sym_ids": ["B0", "B1", "B2"]}))
    assert S.main(["--idtrack", "9.9.9"]) == 0
    pub, twin = (pd.read_csv(sub / f, sep="\t", dtype=str) for f in ("cases.tsv", "cases_sealed.tsv"))
    assert list(pub["gene"]) == ["G0"] and list(pub["idtrack_ids"]) == ["A0"]
    assert list(twin["gene"]) == ["G1", "G2"] and list(twin["idtrack_ids"]) == ["A1", "A2"]
    from idtrack_reproducibility.experiments.expression_twice import steps as STP
    step = next(s for s in STP.STEPS if s.name == "score")
    twin = "score/idtrack-{label}/cases_sealed.tsv"
    assert twin in step.writes and twin in STP.SEALED
