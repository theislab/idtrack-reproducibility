"""Tests of the experiment uc_lists on small fixtures (no data root, no network, no IDTrack)."""
import collections
import re

import pytest

from idtrack_reproducibility.experiments.uc_lists import committee, design, frame, reference, routes, score, steps
from idtrack_reproducibility.target import TARGET


def test_design_is_fixed_and_steps_are_declared():
    d = design.design()
    assert "target" not in d["routes"] and routes.TARGET == TARGET  # the target release is read from target.py
    assert d["frame"]["pilot_fetch_lines"] > 0 and d["frame"]["census_fetch_lines"] > 0
    names = [s.name for s in steps.STEPS]
    assert len(names) == len(set(names))
    for s in steps.STEPS:
        assert all(a in names or ":" in a for a in s.after), s.name
        assert names.index(s.name) > max((names.index(a) for a in s.after if a in names), default=-1)
        assert all(not w.startswith("/") for w in s.writes)
    assert {s.name for s in steps.STEPS if s.package} == {"answers", "score", "endtoend"}


def test_addresses_are_the_fetch_steps_and_classified():
    from idtrack_reproducibility.experiments.uc_lists import store
    import fnmatch
    adds = store.addresses()
    assert adds and len(adds) == len(set(adds)) and all(a.startswith("https://") for a in adds)
    for a in adds:
        p = store.path_of(a)
        assert any(fnmatch.fnmatch(p, pat) for pat, *_ in steps.SOURCES), p


def test_fold_is_the_addendums_rule():
    import hashlib
    for unit in ("GSE275123", "GSE274778", "abc"):
        h = int(hashlib.sha256(("idtrack-fold-2026-11-30:" + unit).encode()).hexdigest()[:8], 16)
        assert design.fold_of(unit) == ("sealed" if h % 2 else "open")
    assert design.fold_of("GSE275123") == "open" and design.fold_of("GSE274778") == "sealed"


def test_ordered_rows_keep_gene_expression_in_order():
    from idtrack_reproducibility.experiments.survey import reader as R
    text = ("ENSG00000243485\tMIR1302-2HG\tGene Expression\nENSG00000237613\tFAM138A\tGene Expression\n"
            "CD3\tCD3_TotalSeqB\tAntibody Capture\nENSG00000186092\tOR4F5\tGene Expression\n").encode()
    reading = R.read_list(text, "features.tsv")
    rows = frame.ordered_rows(text, reading)
    assert rows == [("ENSG00000243485", "MIR1302-2HG"), ("ENSG00000237613", "FAM138A"), ("ENSG00000186092", "OR4F5")]
    sym = b"Xkr4\nGm1992\nRp1\n"
    assert frame.ordered_rows(sym, R.read_list(sym, "genes.tsv")) == [("", "Xkr4"), ("", "Gm1992"), ("", "Rp1")]


PATTERNS = [re.compile(p) for p in design.design()["reference"]["suffix_patterns"]]


def test_suffix_rule_reads_a_made_unique_symbol_as_its_stem_only_when_the_stem_is_repeated():
    held, dup = {"TBCE", "MATR3", "HLA-A"}, {"TBCE", "MATR3"}
    assert reference.suffix_stem("TBCE.1", held, dup, PATTERNS) == "TBCE"
    assert reference.suffix_stem("MATR3-1", held, dup, PATTERNS) == "MATR3"
    assert reference.suffix_stem("HLA-A", held, dup, PATTERNS) == "HLA-A"
    assert reference.suffix_stem("FOO.1", held, dup, PATTERNS) == "FOO.1"


def test_ordered_assignment_places_repeated_symbols_by_order_only_when_all_are_present():
    ref = ["A", "TBCE", "B", "TBCE", "C"]
    held, dup = set(ref), {"TBCE"}
    pos, stems = reference.ordered_assign(["A", "TBCE", "TBCE.1", "C"], ref, dup, PATTERNS, held)
    assert pos == [0, 1, 3, 4] and stems == ["A", "TBCE", "TBCE", "C"]
    pos, _ = reference.ordered_assign(["A", "TBCE", "C"], ref, dup, PATTERNS, held)
    assert pos == [0, -1, 4]
    pos, _ = reference.ordered_assign(["C", "A"], ref, dup, PATTERNS, held)
    assert pos is None
    pos, _ = reference.ordered_assign(["A", "EGFP", "C"], ref, dup, PATTERNS, held)
    assert pos == [0, None, 4]


class FakeTables:
    """Two genes over releases 48 to 51: g1 named X throughout, g2 named Y at 48-49 and Z from 50."""

    def __init__(self):
        b = lambda *rs: sum(1 << (r - 48) for r in rs)  # noqa: E731
        self.pair_mask = {("g1", "X"): b(48, 49, 50, 51), ("g2", "Y"): b(48, 49), ("g2", "Z"): b(50, 51)}
        self.by_name = collections.defaultdict(list)
        for (g, n), m in self.pair_mask.items():
            self.by_name[n].append((g, m))

    @staticmethod
    def bit(r):
        return 1 << (r - 48)


def test_pair_dating_counts_pairs_of_id_and_name_at_each_release(monkeypatch):
    monkeypatch.setattr(reference, "FIRST", 48)
    monkeypatch.setattr(reference, "LAST", 51)
    best, band, counts, n = reference.pair_dating([("g1", "X"), ("g2", "Z")], FakeTables(), [])
    assert (best, band, n) == (2, [50, 51], 2) and counts[48] == 1


def test_hand_release_is_the_latest_best_release(monkeypatch):
    monkeypatch.setattr(routes, "FIRST", 48)
    monkeypatch.setattr(routes, "LAST", 51)
    r, n, counts = routes.hand_release(["X", "Y", "AC012345.1"], FakeTables(), [re.compile(r"^A[CLPF]\d{6}\.\d+$")])
    assert (r, n) == (49, 2) and counts[51] == 1


@pytest.mark.parametrize("cls,truth,answer,out", [
    ("alive", "g1", "g1", "right"), ("alive", "g1", "g2", "wrong"), ("alive", "g1", "", "none"),
    ("alive", "g1", "g1 g2", "several_with_truth"), ("alive", "g1", "g2 g3", "several"),
    ("gene_record", "g2 g3", "g3", "right"), ("gene_record", "g2 g3", "g4", "wrong"),
    ("none", "", "", "right"), ("none", "", "g5", "unjudged"),
])
def test_one_rule_scores_one_answer(cls, truth, answer, out):
    assert score.outcome(cls, truth, answer) == out


def test_wilson_interval():
    lo, hi = score.wilson(50, 100)
    assert lo == pytest.approx(0.4038, abs=1e-3) and hi == pytest.approx(0.5962, abs=1e-3)
    assert score.wilson(0, 0) == ("", "")


def test_committee_updater_order():
    u = committee.Updater()
    u.approved = {"RACK1": "H:1", "ELOB": "H:2", "SEPTIN1": "H:3"}
    u.symbol_of = {"H:1": "RACK1", "H:2": "ELOB", "H:3": "SEPTIN1", "H:4": "OTHER"}
    u.ens = {"H:1": "ENSG1", "H:2": "ENSG2"}
    u.prev = {"GNB2L1": {"H:1"}, "SEPT1": {"H:3"}, "TWO": {"H:1", "H:2"}}
    u.alias = {"TCEB2": {"H:2"}}
    u.withdrawn = {"OLD1": "H:4"}
    assert u.update("RACK1") == ("RACK1", "H:1", "approved")
    assert u.update("GNB2L1") == ("RACK1", "H:1", "previous")
    assert u.update("TCEB2") == ("ELOB", "H:2", "alias")
    assert u.update("TWO") == ("", "", "previous_several")
    assert u.update("OLD1") == ("OTHER", "H:4", "withdrawn_merged")
    assert u.update("NOPE") == ("", "", "none")
    assert u.ensembl("H:1") == "ENSG1" and u.ensembl("H:3") == ""


def test_archive_at_takes_the_last_set_before_the_date():
    arch = [("2020-07-01", "a"), ("2022-01-01", "b"), ("2024-01-01", "c")]
    assert committee.archive_at(arch, "2023-05-05") == ("2022-01-01", "b", "before")
    assert committee.archive_at(arch, "2019-01-01") == ("2020-07-01", "a", "after")


def test_symbol_only_class_sets_apart_peaks_and_ids():
    genes = [("", f"G{i}") for i in range(100)]
    assert frame.symbol_only_class(genes, 50) == "symbol_only"
    assert frame.symbol_only_class(genes[:10], 50) == "small"
    assert frame.symbol_only_class(genes + [("", "chr1:100-200")] * 2, 50) == "peaks"
    ids = [("", f"hg38_egfp_ENSG{i:011d}") for i in range(60)] + [("", f"ENSG{i:011d}.5_3") for i in range(60)]
    assert frame.symbol_only_class(ids, 50) == "ids"


def test_gencode_release_table_is_gencodes_own():
    from idtrack_reproducibility.experiments.uc_lists import tables
    hs, mm = tables.gencode_releases("homo_sapiens"), tables.gencode_releases("mus_musculus")
    assert hs[98] == "32" and hs[115] == "49" and mm[100] == "M25" and mm[103] == "M26" and 101 not in mm


class _Kind:
    def __init__(self, counts):
        self.counts = counts


class _ListDate:
    range, margin, found, distinct, assembly, rests_on = None, 7, 9, 10, "GRCh38", "symbols"
    by_kind = {"symbols": _Kind(((98, 9), (97, 9), (96, 2)))}


class _Range:
    first, last = 97, 98

    def __iter__(self):
        return iter((97, 98))

    def __str__(self):
        return "97-98"


class _Api:
    def __init__(self, dated=True):
        self.dated = dated

    def date_list(self, tokens):
        d = _ListDate()
        d.range = _Range() if self.dated else None
        return d


def test_a_deposit_is_dated_by_idtrack_s_dating_with_its_counts_and_the_range_read():
    """The self-dated route reads the deposit where IDTrack dates it (`words.date`): the dating row keeps the band, the
    counts at the top releases and the range read; a list nothing of which counts is read nowhere. Fails if the
    removed `source_inference` is called, or the counts are left empty."""
    from idtrack_reproducibility.experiments.uc_lists import answers as AN
    row = AN.dating_row(_Api(), "c", "homo_sapiens", ["A", "B"])
    assert (row["band"], row["top"], row["read"], row["found"], row["not_found"]) == ("97 98", "97:9 98:9 96:2",
                                                                                     "97-98", 9, 1)
    row = AN.dating_row(_Api(dated=False), "c", "homo_sapiens", ["A", "B"])
    assert (row["band"], row["read"], row["not_found"]) == ("", "", 2)


def test_pooled_and_paired_give_three_halves_leave_out_the_seen_and_publish_no_held_out_row_of_idtrack(tmp_path):
    import csv

    from idtrack_reproducibility.experiments import fold as FO

    opens = [f"c{i}" for i in range(300) if FO.fold(f"c{i}") == "open"][:2]
    seals = [f"c{i}" for i in range(300) if FO.fold(f"c{i}") == "sealed"][:2]
    seen = sorted(FO.seen("uc_lists"))[0]
    contents = opens + seals + [seen]
    rights = [1, 0, 1, 1, 1]  # IDTrack right on every input but the second; exact_target right on none
    per_input = collections.defaultdict(list)
    rows_out = []
    for i, (c, ok) in enumerate(zip(contents, rights)):
        for r in ("exact_target", "idtrack_selfdated"):
            right = ok if r.startswith("idtrack") else 0
            per_input[("deposit_order", "homo_sapiens", r)].append(dict(
                content=c, unit=c, fold=FO.fold(c), series=f"GSE{i}",
                counts=collections.Counter(n=1, right=right, wrong=1 - right, harm=0, **{"in": 1, "iright": right})))
        rec = dict(input="deposit_order", organism="homo_sapiens", content=c, fold=FO.fold(c), series=f"GSE{i}",
                   at_issue=1, exact_target="none", idtrack_selfdated="right" if ok else "wrong")
        rows_out.append(rec)
    pooled = {(p["route"], p["fold"]): p for p in score.pool(per_input, 20, 1)}
    assert [pooled[("idtrack_selfdated", h)]["right"] for h in ("open", "sealed", "both")] == [1, 2, 3]
    assert [pooled[("idtrack_selfdated", h)]["judged_units"] for h in ("open", "sealed", "both")] == [2, 2, 4]
    assert [pooled[("idtrack_selfdated", h)]["seen_left_out"] for h in ("open", "sealed", "both")] == [0, 1, 1]
    pairs = score.pairs(rows_out, 20, 1, {c: c for c in contents})
    alls = {p["fold"]: p for p in pairs if p["rows"] == "all" and p["b"] == "exact_target"}
    assert {h: (p["n"], p["a_right"], p["seen_left_out"]) for h, p in alls.items()} == {
        "open": (2, 1, 0), "sealed": (2, 2, 1), "both": (4, 3, 1)}
    for name, rows in (("pooled", list(pooled.values())), ("paired", pairs)):
        score.write_halves(rows, str(tmp_path / f"{name}.tsv"))
        pub = list(csv.DictReader(open(tmp_path / f"{name}.tsv"), delimiter="\t"))
        twin = list(csv.DictReader(open(tmp_path / f"{name}_sealed.tsv"), delimiter="\t"))
        key = "route" if name == "pooled" else "a"
        assert {r["fold"] for r in pub if r[key].startswith("idtrack")} == {"open"}
        assert {r["fold"] for r in twin} == {"sealed", "both"}
    assert {r["fold"] for r in csv.DictReader(open(tmp_path / "pooled.tsv"), delimiter="\t")
            if r["route"] == "exact_target"} == {"open", "sealed", "both"}
    # the dating: a held-out input keeps the dating by hand and loses IDTrack's columns in the published file
    rows = [dict(input="deposit_order", content=c, organism="homo_sapiens", fold=FO.fold(c), hand=100,
                 idtrack_first=101) for c in contents]
    score.write_dating(rows, str(tmp_path / "dating.tsv"))
    pub = list(csv.DictReader(open(tmp_path / "dating.tsv"), delimiter="\t"))
    assert [r["hand"] for r in pub] == ["100"] * 5
    assert [r["idtrack_first"] for r in pub] == ["101", "101", "", "", ""]
    assert len(list(csv.DictReader(open(tmp_path / "dating_sealed.tsv"), delimiter="\t"))) == 3


def _halves_of(x):
    from idtrack_reproducibility.experiments import fold as FO
    return FO._hash_half(FO.SALT, x), FO._hash_half(FO.EXERCISE_SALT, x)


def _pick(prefix, want, skip=0):
    return [x for x in (f"{prefix}{i}" for i in range(2000)) if _halves_of(x) == want][skip]


def test_an_inputs_half_is_tested_on_its_members_not_on_the_checksum_of_its_content(monkeypatch):
    """In the exercise split, an input lies in no half where a member (a deposit's series, a vendor's whole list, a
    published file) is sealed as drawn, and in its half otherwise, whatever the checksum of its content hashes to; an
    input is left out of the sealed half as seen where a member was seen."""
    from idtrack_reproducibility.experiments import fold as FO

    monkeypatch.setattr(FO, "exercise", lambda: "split")
    monkeypatch.setattr(FO, "_withheld", lambda e, u: None)
    sealed_content = _pick("c", ("sealed", "sealed"))  # a checksum sealed as drawn
    a, b = _pick("GSE", ("open", "open")), _pick("GSE", ("open", "sealed"))
    gone_series = _pick("GSE", ("sealed", "open"))
    whole = _pick("w", ("open", "open"))
    vendor = {"cv": [whole]}
    inputs = [dict(input="deposit", content=sealed_content, series=a),  # open: kept, its checksum no matter
              dict(input="deposit", content="c2", series=f"{b} {gone_series}"),  # a member sealed as drawn: withheld
              dict(input="vendor_detected", content="cv", series="pbmc"),  # its whole list's half
              dict(input="deposit", content="c3", series=b)]  # sealed by the second salt
    entries = []
    for d in inputs:
        units = score.members(d, vendor, {})
        entries.append(dict(content=d["content"], unit=score.fold_unit(units, frozenset()), fold=FO.of_units(units)))
    assert [e["fold"] for e in entries] == ["open", FO.WITHHELD, "open", "sealed"]
    assert entries[0]["unit"] == a and entries[1]["unit"] == gone_series and entries[2]["unit"] == whole
    got = {h: [e["content"] for e in part] for h, part, _ in FO.halves(entries, "uc_lists", lambda e: e["unit"],
                                                                     lambda e: e["fold"])}
    assert got == {"open": [sealed_content, "cv"], "sealed": ["c3"], "both": [sealed_content, "cv", "c3"]}
    # a member seen before the freeze decides the unit, so the input is left out of the sealed half as seen
    assert score.fold_unit([b, gone_series], frozenset([gone_series])) == gone_series
    assert score.fold_unit([a, b], frozenset()) == min(a, b)


def test_the_split_check_reads_an_inputs_members_not_the_checksum_of_its_content(tmp_path):
    """`exercise check` reads uc_lists' unit of the fold in the column `members` (an input's units, `;`-joined): a
    row whose content checksum hashes as sealed is not counted, a row with a member sealed as drawn is."""
    from idtrack_reproducibility.experiments import exercise as X

    assert X.EXERCISES["uc_lists"].units == ("members",)
    sealed_content = _pick("c", ("sealed", "sealed"))
    a, b = _pick("GSE", ("open", "open")), _pick("GSE", ("sealed", "sealed"))
    path = tmp_path / "table.tsv"
    design.write_tsv(str(path), [dict(content=sealed_content, members=a, fold="open"),
                                 dict(content="c2", members=f"{a};{b}", fold="open")])
    assert X.scan(str(path), X.EXERCISES["uc_lists"].units) == (0, 1)
    assert score.members_cell([b, a]) == f"{a};{b}"


def test_the_end_to_end_deposit_publishes_idtrack_only_where_it_is_not_held_out(tmp_path, monkeypatch):
    import csv

    from idtrack_reproducibility.experiments import fold as FO
    from idtrack_reproducibility.experiments.uc_lists import endtoend as E

    monkeypatch.setattr(design, "derived", lambda *parts: str(tmp_path.joinpath("derived", *parts)))
    design.write_tsv(design.derived("reference", "deposits.tsv"), [dict(content="c1", fold="sealed"),
                                                                   dict(content="c2", fold="open")])
    open_series = next(f"GSE{i}" for i in range(100) if FO.fold(f"GSE{i}") == "open")
    assert [E.half_of("c1", open_series), E.half_of("c2", "x"), E.half_of("c9", open_series)] == [
        "sealed", "open", "open"]

    def read(name):
        with open(tmp_path / name) as fh:
            return list(csv.DictReader(fh, delimiter="\t"))
    for half in ("open", "sealed"):
        summary = [dict(route=r, fold=half, organism="mus_musculus", right=k)
                   for k, r in enumerate(("exact_pin", "table_hand", "two_line", "idtrack_selfdated", "idtrack_given"))]
        markers = [dict(label="B", fold=half, row=k, exact_pin="none", idtrack_selfdated="right", table_hand="right",
                        two_line="right") for k in range(2)]
        score.write_halves(summary, str(tmp_path / f"summary_{half}.tsv"))
        E.write_markers(markers, str(tmp_path / f"markers_{half}.tsv"), "mus_musculus")
        pub, twin = read(f"summary_{half}.tsv"), read(f"summary_{half}_sealed.tsv")
        mk, mk_twin = read(f"markers_{half}.tsv"), read(f"markers_{half}_sealed.tsv")
        if half == "open":
            assert len(pub) == 5 and twin == [] and [m["idtrack_selfdated"] for m in mk] == ["right"] * 2
            assert mk_twin == []
        else:
            assert [r["route"] for r in pub] == ["exact_pin", "table_hand"] and len(twin) == 5
            assert [(m["idtrack_selfdated"], m["table_hand"], m["two_line"]) for m in mk] == [("", "right", "")] * 2
            assert [m["idtrack_selfdated"] for m in mk_twin] == ["right"] * 2


def test_a_gzip_table_is_the_same_bytes_from_the_same_rows(tmp_path):
    import time

    for root in ("one", "two"):
        design.write_tsv(str(tmp_path / root / "t.tsv.gz"), [dict(a="x", b=1)])
        time.sleep(1.1)
    assert (tmp_path / "one" / "t.tsv.gz").read_bytes() == (tmp_path / "two" / "t.tsv.gz").read_bytes()
    assert design.read_tsv(str(tmp_path / "one" / "t.tsv.gz")) == [dict(a="x", b="1")]


def test_idtracks_answers_lie_in_their_organisms_folder_as_each_organisms_unit_declares(tmp_path, monkeypatch):
    """Each organism's unit of `answers` declares the files it writes, `idtrack_<label>/<organism>/`, not the other
    organism's; the sealed declaration names the same files, and the summaries read them there."""
    w = {s.name: s for s in steps.STEPS}["answers"].writes
    assert w == ("derived/answers/idtrack_{label}/{organism}/*.tsv.gz",
                 "derived/answers/idtrack_{label}/{organism}/dating/*.tsv")
    assert [k for k in steps.SEALED if k.startswith("derived/answers/")] == list(w)
    monkeypatch.setattr(design, "derived", lambda *parts: str(tmp_path.joinpath("derived", *parts)))
    cols = ["row", "token", "route", "release_read", "answer", "status", "detail"]
    deposits = []
    for c, org in (("c_h", "homo_sapiens"), ("c_m", "mus_musculus")):
        deposits.append(dict(content=c, input="deposit", mode="order", organism=org, series="GSE1", fold="open"))
        design.write_tsv(design.derived("routes", f"{c}.truth.tsv.gz"), [dict(row=0, token="A")])
        design.write_tsv(design.derived("routes", f"{c}.tsv.gz"), [dict(row=0, token="A", route="exact_target",
                                                                       release_read="", answer="", status="none",
                                                                       detail="")], cols)
        design.write_tsv(design.derived("answers", "idtrack_v", org, f"{c}.tsv.gz"),
                         [dict(row=0, token="A", route="idtrack_undated", release_read="", answer=f"G_{org}",
                               status="one", detail="")], cols)
    design.write_tsv(design.derived("reference", "deposits.tsv"), deposits)
    got = {d["content"]: ans["0"]["idtrack_undated"]["answer"] for d, _, ans in score.load("v")}
    assert got == {"c_h": "G_homo_sapiens", "c_m": "G_mus_musculus"}


def test_an_address_the_fetch_cannot_have_ends_it_non_zero_after_the_rest_and_is_asked_again(tmp_path, monkeypatch):
    """Every address the fetch asks is one a step reads: one that cannot be had (a 503, a time-out, a 404) ends the
    step with a non-zero exit naming it with its status, after the other addresses were asked; the next fetch asks
    only those again."""
    import io
    import socket
    import urllib.error

    from idtrack_reproducibility.experiments.uc_lists import store

    monkeypatch.setattr(design, "area", lambda *parts: str(tmp_path.joinpath("uc_lists", *parts)))
    monkeypatch.setattr(store, "PAUSE", 0)
    answers, asked = {"https://example.org/a.txt": 503, "https://example.org/b.txt": "timeout",
                      "https://example.org/c.txt": 404, "https://example.org/d.txt": 200}, []

    class Answer(io.BytesIO):
        status, headers, length = 200, {}, None

    def urlopen(req, timeout):
        url = req.full_url
        asked.append(url)
        if answers[url] == "timeout":
            raise socket.timeout("timed out")
        if answers[url] != 200:
            raise urllib.error.HTTPError(url, answers[url], "no", {}, io.BytesIO(b"no"))
        return Answer(b"body")

    monkeypatch.setattr(store.urllib.request, "urlopen", urlopen)
    with pytest.raises(SystemExit, match="a.txt: 503; .*b.txt: error; .*c.txt: 404"):
        store.fetch(list(answers))
    assert asked == list(answers) and store.have("https://example.org/d.txt")
    asked.clear()
    answers.update({"https://example.org/a.txt": 200, "https://example.org/b.txt": 200, "https://example.org/c.txt": 200})
    store.fetch(list(answers))
    assert asked == list(answers)[:3]


def test_pooled_and_paired_count_judged_units_as_distinct_units_of_the_fold_not_lists():
    """Two lists of one series are one unit of the fold: the pooled and paired rows count the distinct units of the
    fold their inputs are drawn from (`fold_unit`), not the inputs."""
    from idtrack_reproducibility.experiments import fold as FO

    one, two = [f"GSE{i}" for i in range(900, 1300) if FO.fold(f"GSE{i}") == "open"][:2]
    inputs = [("c1", one), ("c2", one), ("c3", two)]  # c1 and c2: two lists of the series `one`
    per_input = collections.defaultdict(list)
    rows_out = []
    for c, series in inputs:
        for r in ("exact_target", "idtrack_selfdated"):
            per_input[("deposit_order", "homo_sapiens", r)].append(dict(
                content=c, unit=series, fold="open", series=series,
                counts=collections.Counter(n=1, right=1, wrong=0, harm=0, **{"in": 1, "iright": 1})))
        rows_out.append(dict(input="deposit_order", organism="homo_sapiens", content=c, fold="open", series=series,
                             at_issue=1, exact_target="none", idtrack_selfdated="right"))
    pooled = {(p["route"], p["fold"]): p for p in score.pool(per_input, 20, 1)}
    assert pooled[("idtrack_selfdated", "open")]["judged_units"] == 2
    assert pooled[("idtrack_selfdated", "both")]["judged_units"] == 2
    pairs = score.pairs(rows_out, 20, 1, {c: s for c, s in inputs})
    assert {p["judged_units"] for p in pairs if p["fold"] == "open"} == {2}


def test_a_row_of_the_table_counts_its_input_as_one_judged_unit_or_as_left_out_as_seen():
    """Each row of `table.tsv` is one input, one unit of the fold: judged in its half, or, a sealed input whose unit
    was seen before the freeze, left out of the sealed half's counts."""
    from idtrack_reproducibility.experiments import fold as FO

    gone = FO.seen("uc_lists")
    seen = sorted(gone)[0]
    sealed = next(f"GSE{i}" for i in range(900, 1300) if FO.fold(f"GSE{i}") == "sealed" and f"GSE{i}" not in gone)
    assert score.judged_of("open", "GSE1", gone) == (1, 0)
    assert score.judged_of("sealed", sealed, gone) == (1, 0)
    assert score.judged_of("sealed", seen, gone) == (0, 1)


def test_the_example_of_one_table_is_chosen_by_its_rule_and_read_by_three_consecutive_releases():
    """Of the open deposits read by order whose band is one release wide with a release on either side, the one with
    the most rows, ties by its series accession: rows of kind `one_table` with the release each table route reads."""
    from idtrack_reproducibility.experiments import fold as FO

    def dep(content, series, rows, band, mode="order", fold="open"):
        return dict(content=content, input="deposit", organism="homo_sapiens", series=series, fold=fold, mode=mode,
                    rows=str(rows), band=band)

    deposits = [dep("wide", "GSE1", 900, "80 81"), dep("held", "GSE2", 900, "80", fold="sealed"),
                dep("set", "GSE3", 900, "80", mode="set"), dep("edge", "GSE4", 900, "48"),
                dep("b", "GSE20", 500, "90"), dep("a", "GSE10", 500, "70"), dep("small", "GSE5", 400, "60")]
    releases = {d["content"]: dict(content=d["content"], r_star=d["band"].split()[-1],
                                   before=str(int(d["band"].split()[0]) - 1) if d["content"] != "edge" else "",
                                   after=str(int(d["band"].split()[-1]) + 1)) for d in deposits}
    table = [dict(content=c, input="deposit_order", fold="open", route=r, n=10, right=k, wrong=1, none=10 - k - 1)
             for c in ("a", "b", "wide") for k, r in enumerate(("table_before", "table_right", "table_after",
                                                                 "exact_target"))]
    rows = score.one_table(table, deposits, releases)
    assert [(r["kind"], r["route"], r["release"], r["n"], r["right"]) for r in rows] == [
        ("one_table", "table_before", "69", 10, 0), ("one_table", "table_right", "70", 10, 1),
        ("one_table", "table_after", "71", 10, 2)]
    assert {(r["fold"], r["in_series"], r["content"]) for r in rows} == {("open", "GSE10", "a")}
    assert FO.HALVES[0] == "open" and score.one_table(table, deposits[:4], releases) == []
