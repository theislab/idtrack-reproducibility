"""Tests of the vocabularies experiment on small fixtures (no data root, no network, no IDTrack)."""
import hashlib
import pickle

import pytest

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.vocabularies import answers, date, lists, profiles, roster, score
from idtrack_reproducibility.target import TARGET


def test_roster_and_design_are_fixed():
    rows = roster.read()
    ids = [r["list_id"] for r in rows]
    assert len(ids) == len(set(ids))
    assert {"gf_v1", "gf_v2", "scgpt_vocab", "hlca_scarches", "gtex_v8", "open_targets"} <= set(ids)
    d = roster.design()
    assert d["releases"]["last"] == TARGET and d["coverage"]["releases"][-1] == TARGET
    raw = open(roster.DESIGN, encoding="utf-8").read()
    assert "last =" not in raw and str(TARGET) not in raw  # the target is read from target.py, never written here
    assert 0 < d["dating"]["near_share"] < 1


@pytest.mark.parametrize("token,kind", [
    ("ENSG00000141510", "gene_id"), ("ENSG00000141510.18", "versioned_gene_id"),
    ("ENSG00000228572.7_PAR_Y", "versioned_gene_id"), ("ENSGR0000228572.5", "gene_id_par"),
    ("DEPRECATED_ENSG00000001630", "gene_id_marked_deprecated"), ("ENSG00000072694-1", "gene_id_made_unique"),
    ("ENSMUSG00000000001", "gene_id"), ("ENSP00000269305", "protein_id"), ("TP53", "symbol"), ("AC012345.1", "symbol"),
])
def test_kind_of(token, kind):
    assert lists.kind_of(token) == kind


@pytest.mark.parametrize("seq,cls", [("1", "chromosome"), ("MT", "chromosome"), ("GL000220.1", "scaffold"),
                                     ("KI270728.1", "scaffold"), ("HSCHR6_MHC_COX", "alt"), ("HG1287_PATCH", "alt"),
                                     ("CHR_HSCHR1_1_CTG3", "alt"), ("c6_COX", "alt")])
def test_seq_class(seq, cls):
    assert profiles.seq_class(seq) == cls


def test_mask_releases():
    assert profiles.mask_releases(0b1011, 48) == [48, 49, 51]


def _masks(present, releases):
    first = releases[0]
    return [sum(1 << (r - first) for r in rs) for rs in present]


DESIGN = {"dating": {"range_tolerance": 0.001, "dated_width": 3, "near_share": 0.995}}


def test_dating_whole_list():
    rel = list(range(100, 106))
    d = date.dating(_masks([[102, 103]] * 50 + [[103]] * 50, rel), rel, rel[0], DESIGN)
    assert d["cls"] == "whole" and d["best_releases"] == [103] and d["range"] == [103] and d["no_release"] == 0


def test_dating_mixed_list_is_no_single_release():
    rel = list(range(70, 80))
    toks = [[70, 71, 72, 73, 74, 75]] * 90 + [[76, 77, 78, 79]] * 10
    d = date.dating(_masks(toks, rel), rel, rel[0], DESIGN)
    assert d["cls"] == "no_single" and d["best"] == 90 and d["union2"] == 100


def test_dating_counts_tokens_of_no_release_apart():
    rel = [100, 101]
    d = date.dating(_masks([[100, 101]] * 10 + [[]] * 2, rel), rel, rel[0], DESIGN)
    assert d["found"] == 10 and d["no_release"] == 2 and d["cls"] == "whole"


def test_stated_holds():
    assert date.stated_holds("104", [102, 103, 104], False) == "yes"
    assert date.stated_holds("96 and 98", [97, 98], False) == "yes"
    assert date.stated_holds("GRCh37", [74, 75], True) == "yes"
    assert date.stated_holds("113", [110], False) == "no"
    assert date.stated_holds("", [110], False) == ""


def test_fold_rule_matches_the_addendum():
    unit = "ENSG00000141510"
    h = int(hashlib.sha256(("idtrack-fold-2026-11-30:" + unit).encode()).hexdigest()[:8], 16)
    assert FO.fold(unit) == ("sealed" if h % 2 == 1 else "open")
    folds = {FO.fold(f"ENSG{i:011d}") for i in range(200)}
    assert folds == {"open", "sealed"}


def test_safe_unpickler_refuses_code(tmp_path):
    p = tmp_path / "evil.pkl"
    p.write_bytes(pickle.dumps(print))
    with pytest.raises(pickle.UnpicklingError):
        lists.safe_pickle(str(p))
    q = tmp_path / "ok.pkl"
    q.write_bytes(pickle.dumps({"ENSG00000141510": 2, "<pad>": 0}))
    assert lists.safe_pickle(str(q))["ENSG00000141510"] == 2


def test_pickle_strings_reads_without_building(tmp_path):
    p = tmp_path / "m.pkl"
    p.write_bytes(pickle.dumps({"description": {"x": 1}, "features": ["CD3E", "CCL5", "GNB2L1"]}))
    assert lists.pickle_strings(str(p)) == ["description", "x", "features", "CD3E", "CCL5", "GNB2L1"]


def test_intervals():
    lo, hi = score.clopper_pearson(29, 29)
    assert hi == 1.0 and 0.87 < lo < 0.89
    lo, hi = score.wilson(5, 10)
    assert lo < 0.5 < hi


def test_feed_from_answer_ties_feed_nothing():
    class C:
        def vocab_name(self, lid, V, g):
            return {"ENSG1": "A", "ENSG2": "B"}.get(g, "")
    ids, syms = {"ENSG1"}, {"B"}

    def tok(name):
        return name if name in syms else None
    assert score.feed_from_answer(C(), "x", {104: ("one", ["ENSG1"])}, ids, set(), tok) == {"ENSG1"}
    assert score.feed_from_answer(C(), "x", {104: ("tie", ["ENSG1", "ENSG2"])}, ids, set(), tok) == set()
    assert score.feed_from_answer(C(), "x", {104: ("one", ["ENSG2"])}, set(), syms, tok) == {"B"}


def test_continuing_a_partial_archive_asks_nothing_when_the_rest_is_stored(tmp_path):
    import gzip as GZ
    import os
    import io
    import tarfile as TF
    from idtrack_reproducibility.experiments.vocabularies import fetch as VF
    buf = io.BytesIO()
    with TF.open(fileobj=buf, mode="w:gz") as tar:
        for name, body in (("m/config.json", b"{}"), ("m/vocabs/genes.txt", b"A\nB\n")):
            info = TF.TarInfo(name)
            info.size = len(body)
            tar.addfile(info, io.BytesIO(body))
    whole = buf.getvalue()
    assert GZ.decompress(whole)
    head, rest = whole[:40], whole[40:]
    store = VF.Store(str(tmp_path))
    os.makedirs(os.path.join(store.folder, "tf"))
    open(os.path.join(store.folder, "tf", "a.tar.gz.head_40"), "wb").write(head)
    open(os.path.join(store.folder, "tf", "a.tar.gz.rest_from_40"), "wb").write(rest)
    store.add(list_id="tf", address="https://example.org/a.tar.gz", asked="GET, streamed", status="partial",
              bytes=40, file="a.tar.gz.head_40")
    store.add(list_id="tf", address="https://example.org/a.tar.gz", asked="GET Range bytes=40-", status="206",
              bytes=len(rest), file="a.tar.gz.rest_from_40")

    class NoNetwork:
        def get(self, *a, **k):
            raise AssertionError("asked the network for a stored part")

    assert VF.continue_partial(NoNetwork(), store, "tf") == 206
    joined = os.path.join(str(tmp_path), "experiments", "vocabularies", "derived", "archives", "tf", "a.tar.gz")
    assert open(joined, "rb").read() == whole
    assert os.path.exists(os.path.join(store.folder, "tf", "m__vocabs__genes.txt"))
    assert sum(r["asked"].startswith("GET Range") for r in store.rows()) == 1


def _ids(n=40):
    return [f"ENSG{i:011d}" for i in range(n)]


def test_fates_on_three_halves_and_idtracks_held_out_rows_in_the_twin(tmp_path, monkeypatch):
    import csv
    import gzip
    ids = _ids()
    sealed = [g for g in ids if FO.fold(g) == "sealed"]
    monkeypatch.setattr(FO, "seen", lambda e: frozenset(sealed[:2]) if e == "vocabularies" else frozenset())
    for name, route in (("fate_walk.tsv.gz", "walk"), ("fate_idtrack_v9.tsv.gz", "idtrack_inferred")):
        with gzip.open(tmp_path / name, "wt") as fh:
            w = csv.DictWriter(fh, answers.COLUMNS, delimiter="\t")
            w.writeheader()
            w.writerows(dict(piece="p", list_id="L", route=route, query=g, from_release="104", to_release="115",
                             answer=g, status="one", detail="", fold=FO.fold(g)) for g in ids)

    class C:
        ans = out = str(tmp_path)
        label = "v9"
        targets = {"L": ()}

        def names(self, release):
            return {}, {}

        def tokens(self, lid):
            return []
    monkeypatch.setattr(score.A, "VOCABS", ["L"])
    rows, _ = score.fates(C())
    rd = lambda n: list(csv.DictReader(open(tmp_path / n), delimiter="\t"))  # noqa: E731
    pub, twin = rd("fates.tsv"), rd("fates_sealed.tsv")
    assert {r["half"] for r in pub if r["route"] == "walk"} == {"open", "sealed", "both"}
    assert {r["half"] for r in pub if r["route"] == "idtrack_inferred"} == {"open"}
    assert {(r["route"], r["half"]) for r in twin} == {("idtrack_inferred", "sealed"), ("idtrack_inferred", "both")}
    by = {(r["route"], r["half"]): r for r in pub + twin}
    n_open = len(ids) - len(sealed)
    for route in ("walk", "idtrack_inferred"):
        assert by[(route, "open")]["judged_units"] == str(n_open) and by[(route, "open")]["left_out_seen"] == "0"
        assert by[(route, "sealed")]["judged_units"] == str(len(sealed) - 2)
        assert by[(route, "both")]["same_id"] == str(len(ids) - 2) and by[(route, "both")]["left_out_seen"] == "2"
    assert rows == [r for r in rows if not score.held(r)]


def test_input_classes_on_three_halves_without_the_units_seen(monkeypatch):
    ids = _ids()
    sealed = [g for g in ids if FO.fold(g) == "sealed"]
    monkeypatch.setattr(FO, "seen", lambda e: frozenset(sealed[:1]) if e == "vocabularies" else frozenset())
    cols = [(g, "S") for g in ids]
    cnt = {g: dict(counts="5", top100="1", detected="0.5", symbol="S", cells="10") for g in ids}
    feeds = {"own": {g: set() for g in ids}, **{r: {g: {g} for g in ids} for r in
                                                ("walk", "idtrack_recorded", "idtrack_inferred")}}
    rows = score.input_classes(None, "uce", "d", cols, feeds, cnt, {}, set(ids))
    by = {(r["reference"], r["half"]): r for r in rows}
    assert set(by) == {(r, h) for r in ("walk", "idtrack_recorded", "idtrack_inferred") for h in FO.HALVES}
    assert by[("idtrack_inferred", "sealed")]["judged_units"] == len(sealed) - 1
    assert by[("idtrack_inferred", "both")]["dropped_restorable_by_ref"] == len(ids) - 1
    assert [score.held(r, "reference") for r in rows].count(True) == 4


def test_every_file_the_fetch_can_write_matches_a_source_pattern(tmp_path):
    """For every row of the roster that the fetch asks (an address over HTTP) and every Census build the census step
    reads: the stored file, its failed answer and their second copies (`Store.put` never overwrites: a second failed
    or partial answer takes `<name>.2`; a good file is never written twice), and the head of an archive have a row of
    `SOURCES`."""
    import os

    from idtrack_reproducibility import rawfile
    from idtrack_reproducibility.experiments import sources as SRC
    from idtrack_reproducibility.experiments.vocabularies import fetch as VF
    rules = SRC._rules("vocabularies")
    store = VF.Store(str(tmp_path))
    asked = 0
    for row in roster.read():
        lid, address = row["list_id"], row["address"]
        if lid.startswith("census_lts_"):
            names = ["var.tsv"]
        elif address.startswith("http"):
            name = VF.file_name(address)
            names = [name, f"{name}.failed_404"]
            if "archive's head" in row["extract"]:
                names += [f"{name}.partial", f"{name}.head_{VF.HEAD_MAX_BYTES}", f"{name}.rest_from_10"]
        else:
            continue  # not fetched
        asked += 1
        for name in names:
            kept = ".failed_" in name or ".head_" in name or name.endswith(".partial")
            first = store.put(lid, name, [b"first"], kept=kept)
            if kept:
                second = store.put(lid, name, [b"second"], kept=True)
                assert second != first
            else:
                with pytest.raises(rawfile.Taken):
                    store.put(lid, name, [b"second"])
                second = first
            assert open(first, "rb").read() == b"first"
            for p in (first, second):
                rel = os.path.relpath(p, store.folder)
                assert SRC.classify("vocabularies", rel, rules) is not None, rel
    assert asked > 40


def test_idtracks_answers_are_named_by_the_runs_label(monkeypatch):
    """The step hands IDTrack's answers the run's label, which names every file they write (the label the spine's
    stamps and the sealed files name); without it the command stops."""
    from idtrack_reproducibility.experiments import spine as S
    from idtrack_reproducibility.experiments.vocabularies import answers as A
    step = next(s for s in S.declaration("vocabularies").STEPS if s.name == "answers_idtrack")
    assert step.args[step.args.index("--label") + 1] == "{label}"
    assert all("{label}" in w for w in step.writes)
    got = []
    monkeypatch.setattr(A, "run_idtrack", lambda *a, **k: got.append(a))
    A.main(["idtrack", "--data", "d", "--graph", "g.npz", "--label", "v9"])
    assert got == [("d", "g.npz", "v9", 4, False)]
    with pytest.raises(SystemExit):
        A.main(["idtrack", "--data", "d", "--graph", "g.npz"])


def test_idtracks_band_of_a_list_goes_by_the_lists_half():
    """IDTrack's dating of a list has the list as its unit: on the table of lists published for 0.1.3 the fold of
    `list_id` gives 30 open and 26 sealed lists, 15 and 11 of them with a band and a statement; the published table
    keeps the band of the open lists only, and the held-out lists' rows lie whole in the twin."""
    import csv
    import os
    from collections import Counter
    path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "experiments",
                        "vocabularies", "derived", "scores", "table.tsv")
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert Counter(score.list_fold(r["list_id"]) for r in rows) == {"open": 30, "sealed": 26}
    assert Counter(score.list_fold(r["list_id"]) for r in rows if r["idtrack_band"] and r["stated"]) == \
        {"open": 15, "sealed": 11}
    table = [dict(list_id=x, fold=score.list_fold(x), idtrack_band="98 99", stated="98") for x in
             ("a1", "a2", "a3", "a4", "a5", "a6")]
    published, held = score.table_twins(table)
    assert [r["list_id"] for r in published] == [r["list_id"] for r in table]
    for r, p in zip(table, published):
        assert p["idtrack_band"] == ("" if r["fold"] == "sealed" else "98 99") and p["stated"] == "98"
    assert held == [r for r in table if r["fold"] == "sealed"] and held and len(held) < len(table)


# ---------- the store: a good file takes its name only whole; a file found under its name is not asked again ----------


def _offline(monkeypatch):
    import socket

    def refuse(*a, **k):
        raise OSError("the network is not asked in this test")

    monkeypatch.setattr(socket.socket, "connect", refuse)
    monkeypatch.setattr(socket, "create_connection", refuse)


class _Plain:
    def __init__(self, data, status=200):
        self.status_code, self.headers, self.url, self.data = status, {}, "https://example.org/v.txt", data

    def iter_content(self, n):
        yield self.data


class _Asked:
    def __init__(self, answer):
        self.answer, self.n = answer, 0

    def get(self, *a, **k):
        self.n += 1
        return self.answer


def test_a_good_file_is_never_left_empty_under_its_name(tmp_path, monkeypatch):
    """A writer stopped while its file takes its name leaves either nothing or the whole file under that name."""
    import os

    from idtrack_reproducibility import rawfile
    from idtrack_reproducibility.experiments.vocabularies import fetch as VF
    _offline(monkeypatch)
    store = VF.Store(str(tmp_path / "data"))

    def stopped(*a, **k):
        raise KeyboardInterrupt("the job was stopped")

    monkeypatch.setattr(rawfile.os, "replace", stopped)
    monkeypatch.setattr(rawfile.os, "link", stopped)
    with pytest.raises(KeyboardInterrupt):
        VF.fetch_plain(_Asked(_Plain(b"the list")), store, "L", "https://example.org/v.txt")
    good = os.path.join(store.folder, "L", "v.txt")
    assert not os.path.exists(good) or open(good, "rb").read() == b"the list"


def test_a_file_stored_without_its_row_is_recorded_from_its_bytes_and_not_asked_again(tmp_path, monkeypatch):
    """A writer stopped after its file took its name and before its row: the next pass records the file from its bytes
    (marked recovered) and asks nothing."""
    import os

    from idtrack_reproducibility.experiments.vocabularies import fetch as VF
    _offline(monkeypatch)
    store = VF.Store(str(tmp_path / "data"))
    os.makedirs(os.path.join(store.folder, "L"))
    with open(os.path.join(store.folder, "L", "v.txt"), "wb") as fh:
        fh.write(b"the list")
    session = _Asked(_Plain(b"asked again"))
    assert VF.fetch_plain(session, store, "L", "https://example.org/v.txt") == 200
    assert session.n == 0 and store.done("L")
    (row,) = store.rows()
    assert row["file"] == "v.txt" and row["bytes"] == "8" and row["sha256"] == hashlib.sha256(b"the list").hexdigest()
    assert "recovered" in row["note"]
    assert sorted(os.listdir(os.path.join(store.folder, "L"))) == ["v.txt"]


def test_a_member_read_before_its_row_is_recorded_and_not_written_again(tmp_path, monkeypatch):
    import io
    import os
    import tarfile as TF

    from idtrack_reproducibility.experiments.vocabularies import fetch as VF
    _offline(monkeypatch)
    buf = io.BytesIO()
    with TF.open(fileobj=buf, mode="w:gz") as tar:
        info = TF.TarInfo("m/vocab.txt")
        info.size = 2
        tar.addfile(info, io.BytesIO(b"A\n"))
    store = VF.Store(str(tmp_path / "data"))
    os.makedirs(os.path.join(store.folder, "T"))
    with open(os.path.join(store.folder, "T", "m__vocab.txt"), "wb") as fh:  # a stopped pass read it, no row
        fh.write(b"A\n")

    class Streamed:
        status_code, headers = 200, {}

        def __init__(self, data):
            self.raw = io.BytesIO(data)

        def close(self):
            pass

    assert VF.fetch_archive_head(_Asked(Streamed(buf.getvalue())), store, "T", "https://example.org/a.tar.gz") == \
        "partial"
    members = [r for r in store.rows() if r["status"] == "member"]
    assert [(r["file"], "recovered" in r["note"]) for r in members] == [("m__vocab.txt", True)]
    assert not any(f.startswith("m__vocab.txt.") for f in os.listdir(os.path.join(store.folder, "T")))


def test_a_refused_list_is_fetched_once_and_asked_again_only_by_hand(tmp_path, monkeypatch):
    """A refusal is the source's answer of its day: a later run sends no request for the list (it prints it), and
    `--retry-refused` asks once more, keeping the later answer beside the earlier; a 200 then makes the list stored.
    A request that got no answer (an `error` row) is asked again by a plain run."""
    import os

    import requests

    from idtrack_reproducibility.experiments.vocabularies import fetch as VF
    _offline(monkeypatch)
    data = tmp_path / "data"
    store = VF.Store(str(data))
    roster_rows = [dict(list_id="L", address="https://example.org/v.txt", extract=""),
                   dict(list_id="E", address="https://example.org/e.txt", extract="")]
    monkeypatch.setattr(VF.roster_mod, "read", lambda: roster_rows)
    monkeypatch.setattr(VF, "PAUSE", 0)
    answers = {"https://example.org/v.txt": [_Plain(b"Not Found", 404)], "https://example.org/e.txt": []}

    class Session:
        def __init__(self):
            self.headers, self.asked = {}, []

        def get(self, url, **k):
            self.asked.append(url)
            if not answers[url]:
                raise requests.ConnectionError("no answer")
            return answers[url].pop(0)

    sessions = []
    monkeypatch.setattr(VF.requests, "Session", lambda: sessions.append(Session()) or sessions[-1])
    VF.main(["--data", str(data)])
    assert sessions[-1].asked == ["https://example.org/v.txt", "https://example.org/e.txt"]
    assert store.refused("L")["status"] == "404" and store.refused("E") is None
    out = []
    monkeypatch.setattr("builtins.print", lambda *a, **k: out.append(" ".join(map(str, a))))
    VF.main(["--data", str(data)])  # the refusal is not asked again; the error is
    assert sessions[-1].asked == ["https://example.org/e.txt"]
    assert any("not asked again" in x and "'L'" in x and "--retry-refused" in x for x in out)
    answers["https://example.org/v.txt"].append(_Plain(b"the list", 200))
    VF.main(["--data", str(data), "--retry-refused", "--only", "L"])
    assert sessions[-1].asked == ["https://example.org/v.txt"]
    assert sorted(os.listdir(os.path.join(store.folder, "L"))) == ["v.txt", "v.txt.failed_404"]
    assert store.done("L") and store.refused("L") is None
    VF.main(["--data", str(data), "--only", "L"])
    assert sessions[-1].asked == []
