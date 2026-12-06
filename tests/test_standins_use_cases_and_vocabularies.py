"""The stand-ins of uc_gwas, uc_lists, uc_lncrna, uc_models and vocabularies (experiments/_standins/), on made inputs:
each writes its answer step's files in the step's format, from the experiment's own route, and with the sealed units
left empty changes nothing but the answers of the units sealed as drawn."""
import csv
import gzip
import io
import json
import os

import pytest

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments import exercise as EX
from idtrack_reproducibility.experiments import fold as FO

H = "homo_sapiens"


@pytest.fixture
def made_root(tmp_path, monkeypatch):
    """A configuration whose data root is `tmp_path/data`; returns the experiments' folder."""
    for k in list(os.environ):
        if k.startswith("IDTRACK_REPRO_") or k.startswith("IDTRACK_UC_"):
            monkeypatch.delenv(k)
    (tmp_path / "idtrack-repro.toml").write_text('[data]\nroot = "data"\n')
    monkeypatch.setenv("IDTRACK_REPRO_CONFIG", str(tmp_path / "idtrack-repro.toml"))
    CFG.reset()
    yield tmp_path / "data" / "experiments"
    CFG.reset()


def units(prefix):
    """(a unit sealed as drawn, another, a unit open as drawn, another), named `<prefix><n>`."""
    xs = [f"{prefix}{i}" for i in range(200)]
    s = [x for x in xs if FO.drawn(x) == "sealed"]
    o = [x for x in xs if FO.drawn(x) == "open"]
    return s[0], s[1], o[0], o[1]


def put(path, rows, cols=None):
    """A made table (gzipped when the name ends in .gz)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    cols = cols or list(rows[0])
    text = io.StringIO()
    w = csv.DictWriter(text, cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    if str(path).endswith(".gz"):
        with gzip.open(path, "wt") as fh:
            fh.write(text.getvalue())
    else:
        path.write_text(text.getvalue())


def text(path):
    return (gzip.open(path, "rt", newline="") if str(path).endswith(".gz") else open(path, newline="")).read()


def two_passes(name, organisms=(H,)):
    """{pass (False, True): {path: text}} of an experiment's stand-in files, written twice (the second with the sealed
    units left empty); each pass's files removed before the next."""
    out = {}
    for empty in (False, True):
        ctx = EX.Standin(name, tuple(organisms), empty)
        EX.EXERCISES[name].standin(ctx)
        out[empty] = {p: text(p) for p in ctx.written}
        for p in ctx.written:
            os.remove(p)
    assert set(out[False]) == set(out[True])
    return out


def same_but(a, b, sealed):
    """Every line of two texts is the same, but lines that name a unit of `sealed`."""
    la, lb = a.splitlines(), b.splitlines()
    assert len(la) == len(lb)
    differ = [x for x, y in zip(la, lb) if x != y]
    assert all(any(u in x for u in sealed) for x in differ), differ
    return len(differ)


def test_the_uc_gwas_standin_is_the_composite_and_the_committee_with_sealed_papers_emptied(made_root):
    from idtrack_reproducibility.experiments.uc_gwas import answers as A
    s1, _, o1, _ = units("1000")
    e = made_root / "uc_gwas"
    put(e / "tables" / "papers.tsv.gz", [dict(pmid=s1, date="2015-01-01", release_at_date="80", fold="sealed",
                                              part="through_2020", strings="ONLYSEALED|SHARED"),
                                         dict(pmid=o1, date="2015-01-01", release_at_date="80", fold="open",
                                              part="through_2020", strings="SHARED")])
    routes = []
    for s, gene in (("ONLYSEALED", "ENSG1"), ("SHARED", "ENSG2")):
        routes += [dict(route="committee", string=s, release="", answer=gene + "c", how="approved"),
                   dict(route="composite", string=s, release="80", answer=gene + "|ENSG9", how="committee"),
                   dict(route="release_aware", string=s, release="80", answer=gene + "r", how="gene")]
    put(e / "routes" / "answers.tsv.gz", routes)
    gs, _, go, _ = units("ENSG0000")
    put(e / "control" / "rows.tsv.gz", [dict(gene="X", gene_id=gs, fold="sealed", id_then_committee="ENSG7",
                                             symbol_committee="ENSG8"),
                                        dict(gene="Y", gene_id=go, fold="open", id_then_committee="ENSG5",
                                             symbol_committee="")])
    out = two_passes("uc_gwas")
    base = e / "answers" / EX.LABEL
    for empty in (False, True):
        ans = {(r["route"], r["string"], r["release"]): r
               for r in csv.DictReader(io.StringIO(out[empty][str(base / "answers.tsv.gz")]), delimiter="\t")}
        assert ans[("idtrack_none", "SHARED", "")]["best"] == "ENSG2c"
        assert ans[("idtrack_date", "SHARED", "80")]["best"] == "ENSG2|ENSG9"
        assert ans[("idtrack_date", "SHARED", "80")]["status"] == "tie"
        assert ans[("idtrack_date_recorded", "SHARED", "80")]["best"] == "ENSG2r"
        assert ans[("idtrack_self", "SHARED", "80")]["best"] == "ENSG2|ENSG9"
        assert ans[("idtrack_none", "ONLYSEALED", "")]["best"] == ("" if empty else "ENSG1c")
        assert ans[("idtrack_self", "ONLYSEALED", "80")]["best"] == ("" if empty else "ENSG1|ENSG9")
        dating = {r["pmid"]: r for r in csv.DictReader(io.StringIO(out[empty][str(base / "self_dating.tsv.gz")]),
                                                        delimiter="\t")}
        assert dating[o1]["release_read"] == "80" and dating[s1]["release_read"] == ("" if empty else "80")
        control = {r["gene_id"]: r for r in csv.DictReader(io.StringIO(out[empty][str(base / "control.tsv.gz")]),
                                                            delimiter="\t")}
        assert control[go]["idtrack_id"] == "ENSG5" and control[go]["idtrack_symbol_status"] == "unresolved"
        assert control[gs]["idtrack_symbol"] == ("" if empty else "ENSG8")
    assert out[False][str(base / "answers.tsv.gz")].splitlines()[0].split("\t") == list(A.COLUMNS)
    assert out[False][str(base / "self_dating.tsv.gz")].splitlines()[0] == "pmid\trelease_at_date\tband\tmargin\t" \
                                                                           "release_read"
    assert out[False][str(base / "control.tsv.gz")].splitlines()[0].split("\t") == [
        "gene_id", "gene", "idtrack_id", "idtrack_id_status", "idtrack_symbol", "idtrack_symbol_status"]
    m = json.loads(out[True][str(base / "manifest.json")])
    assert {"load_seconds", "seconds", "route_seconds"} <= set(m) and m == json.loads(out[False][str(base /
                                                                                                    "manifest.json")])
    a, b = out[False][str(base / "answers.tsv.gz")], out[True][str(base / "answers.tsv.gz")]
    assert same_but(a, b, ("ONLYSEALED",)) == 4


def test_the_uc_lists_standin_is_the_updater_the_hand_and_the_table_with_sealed_inputs_emptied(made_root):
    s1, s2, o1, o2 = units("GSE")
    vw = next(x for x in (f"whole{i}" for i in range(200)) if FO.drawn(x) == "sealed")
    e = made_root / "uc_lists" / "derived"
    deposits = [dict(content="C_SEALED", input="deposit", organism=H, series=f"{o1} {s1}", r_star="100"),
                dict(content="C_OPEN", input="deposit", organism=H, series=f"{o1} {o2}", r_star=""),
                dict(content="C_VENDOR", input="vendor_whole", organism=H, series="v", r_star="98"),
                dict(content="C_MOUSE", input="deposit", organism="mus_musculus", series=o1, r_star="100")]
    folds = {"C_SEALED": "sealed", "C_OPEN": "open", "C_VENDOR": "sealed", "C_MOUSE": "open"}
    put(e / "reference" / "deposits.tsv", [dict(d, fold=folds[d["content"]]) for d in deposits])
    put(e / "vendor" / "lists.tsv", [dict(content="C_VENDOR", whole=vw, fold="sealed")])
    for d in deposits:
        c = d["content"]
        put(e / "reference" / "rows" / f"{c}.tsv.gz", [dict(row=0, token="TOKA", read_as="TOKA", truth_id="",
                                                            truth_status="one"),
                                                       dict(row=1, token="TOKB", read_as="TOKB", truth_id="",
                                                            truth_status="one")])
        put(e / "routes" / f"{c}.tsv.gz", [dict(row=i, token=t, route=r, release_read="", answer=f"{c}_{r}_{i}",
                                                status="one", detail="")
                                           for r in ("updater_target", "table_hand", "table_right",
                                                     "table_right_tiers", "exact_target")
                                           for i, t in enumerate(("TOKA", "TOKB"))])
    put(e / "routes" / "releases.tsv", [dict(content=d["content"], hand="95", hand_count="1") for d in deposits])
    out = two_passes("uc_lists")
    a = e / "answers" / f"idtrack_{EX.LABEL}" / H  # each organism's answers in its own folder
    m = e / "answers" / f"idtrack_{EX.LABEL}" / "mus_musculus" / "C_MOUSE.tsv.gz"
    assert not os.path.exists(m) and str(m) not in out[False] and not os.path.exists(a / "C_MOUSE.tsv.gz")
    rows = {(r["route"], r["row"]): r for r in csv.DictReader(io.StringIO(out[False][str(a / "C_OPEN.tsv.gz")]),
                                                               delimiter="\t")}
    assert {r for r, _ in rows} == {"idtrack_undated", "idtrack_undated_recorded", "idtrack_selfdated",
                                    "idtrack_selfdated_recorded"}  # no reference's release: not given
    assert rows[("idtrack_selfdated", "1")]["answer"] == "C_OPEN_table_hand_1"
    assert rows[("idtrack_selfdated", "1")]["release_read"] == "95"
    for empty in (False, True):
        got = {(r["route"], r["row"]): r for r in csv.DictReader(io.StringIO(out[empty][str(a / "C_SEALED.tsv.gz")]),
                                                                  delimiter="\t")}
        assert got[("idtrack_given", "0")]["answer"] == ("" if empty else "C_SEALED_table_right_tiers_0")
        assert got[("idtrack_given_recorded", "0")]["status"] == ("none" if empty else "one")
        assert got[("idtrack_undated", "1")]["answer"] == ("" if empty else "C_SEALED_updater_target_1")
        v = {(r["route"], r["row"]): r for r in csv.DictReader(io.StringIO(out[empty][str(a / "C_VENDOR.tsv.gz")]),
                                                                delimiter="\t")}
        assert v[("idtrack_given", "1")]["answer"] == ("" if empty else "C_VENDOR_table_right_tiers_1")
        dating = list(csv.DictReader(io.StringIO(out[empty][str(a / "dating" / "C_SEALED.tsv")]), delimiter="\t"))
        assert dating[0]["band"] == ("" if empty else "95") and dating[0]["read"] == dating[0]["band"]
    for c in ("C_OPEN",):
        assert out[False][str(a / f"{c}.tsv.gz")] == out[True][str(a / f"{c}.tsv.gz")]
        assert out[False][str(a / "dating" / f"{c}.tsv")] == out[True][str(a / "dating" / f"{c}.tsv")]
    assert out[False][str(a / "C_OPEN.tsv.gz")].splitlines()[0].split("\t") == [
        "row", "token", "route", "release_read", "answer", "status", "detail"]
    assert out[False][str(a / "dating" / "C_OPEN.tsv")].splitlines()[0].split("\t") == [
        "content", "organism", "band", "margin", "found", "not_found", "top", "read"]


def test_the_uc_lists_standin_refuses_an_input_whose_half_is_not_its_units(made_root):
    s1, _, o1, _ = units("GSE")
    e = made_root / "uc_lists" / "derived"
    put(e / "reference" / "deposits.tsv", [dict(content="C", input="deposit", organism=H, series=s1, fold="open",
                                                 r_star="")])
    put(e / "reference" / "rows" / "C.tsv.gz", [dict(row=0, token="T")])
    put(e / "routes" / "C.tsv.gz", [dict(row=0, token="T", route="updater_target", answer="X")])
    with pytest.raises(SystemExit, match="not that of its units"):
        EX.EXERCISES["uc_lists"].standin(EX.Standin("uc_lists", (H,), False))


def test_the_uc_lncrna_standin_is_the_archive_routes_with_sealed_papers_emptied(made_root):
    from idtrack_reproducibility.experiments.uc_lncrna import answers as A
    s1, _, o1, _ = units("PMID:")
    e = made_root / "uc_lncrna"
    qs = [dict(unit=s1, name="RP11-1.1", stated_release="75", era_release="80"),
          dict(unit=o1, name="AC000001.1", stated_release="", era_release="80")]
    own = []
    for q in qs:
        for route in ("newest", "by_hand", "stated", "era", "release_aware"):
            rel = {"stated": q["stated_release"], "newest": "100", "by_hand": "" if q["unit"] == o1 else "90"}
            own.append(dict(unit=q["unit"], name=q["name"], route=route, release=rel.get(route, "80"),
                            answer=f"G_{route}", status="one", tier="gene"))
    for where in (("tables", "questions.tsv"), ("signatures", "questions.tsv"),
                  ("signatures", "questions_sealed.tsv")):
        put(e.joinpath(*where), qs)
    for where in (("routes", "answers.tsv"), ("signatures", "routes.tsv"), ("signatures", "routes_sealed.tsv")):
        put(e.joinpath(*where), own)
    out = two_passes("uc_lncrna")
    files = [e / "answers" / EX.LABEL / "answers.tsv", e / "signatures" / EX.LABEL / "idtrack.tsv",
             e / "signatures" / EX.LABEL / "idtrack_sealed.tsv"]
    for f in files:
        assert out[False][str(f)].splitlines()[0].split("\t") == list(A.COLUMNS)
        for empty in (False, True):
            got = {(r["unit"], r["route"]): r for r in csv.DictReader(io.StringIO(out[empty][str(f)]),
                                                                       delimiter="\t")}
            assert got[(o1, "idtrack_undated")]["answer"] == "G_newest"
            assert got[(o1, "idtrack_era")]["answer"] == "G_era"
            assert got[(o1, "idtrack_given")]["status"] == "not_asked"  # the paper states no release
            assert got[(o1, "idtrack_self_dated")]["status"] == "not_asked"  # no release found by hand
            assert got[(s1, "idtrack_given")]["answer"] == ("" if empty else "G_stated")
            assert got[(s1, "idtrack_self_dated")]["release"] == "90"
            assert got[(s1, "idtrack_recorded")]["status"] == ("none" if empty else "one")
        assert same_but(out[False][str(f)], out[True][str(f)], (s1,)) == 5
    assert json.loads(out[True][str(e / "answers" / EX.LABEL / "manifest.json")])["label"] == EX.LABEL


def test_the_uc_models_standin_is_the_release_aware_routes_with_sealed_lists_emptied(made_root):
    from idtrack_reproducibility.experiments.uc_models import idtrack_answers as IA
    s1, _, o1, _ = units("GSE")
    d = made_root / "uc_models" / "derived"
    for lid, unit, stated in (("classify__S", s1, ""), ("portal__O", o1, 93)):
        (d / "lists").mkdir(parents=True, exist_ok=True)
        (d / "lists" / f"{lid}.json").write_text(json.dumps(dict(list_id=lid, unit=unit, fold=FO.drawn(unit),
                                                                 organism=H, release_stated=stated)))
        put(d / "questions" / f"{lid}.tsv", [dict(list_id=lid, line=0, query="SYM", kind="symbol", mode=m,
                                                  from_release=fr, to_release=104)
                                             for m, fr in (("undated", ""), ("self", "self"), ("given", stated or 90))]
            + [dict(list_id=lid, line=0, query="ENSG1", kind="gene_id", mode="given_id", from_release=stated or 90,
                    to_release=104)])
        put(d / "routes" / f"{lid}.tsv.gz", [dict(list_id=lid, line=0, symbol="SYM", gene_id="ENSG1", route=r,
                                                  read_at=rel, ids=f"I_{r}", token="", status="one")
                                             for r, rel in (("release_latest", 99), ("release_dated", 90),
                                                            ("release_stated", 93), ("exact", ""))])
    out = two_passes("uc_models")
    for empty in (False, True):
        for lid, unit in (("classify__S", s1), ("portal__O", o1)):
            p = str(d / "answers" / EX.LABEL / f"{lid}.tsv.gz")
            assert out[empty][p].splitlines()[0].split("\t") == IA.COLUMNS
            got = {(r["route"], r["mode"]): r for r in csv.DictReader(io.StringIO(out[empty][p]), delimiter="\t")}
            gone = empty and unit == s1
            stated = "release_stated" if unit == o1 else "release_dated"
            want = {"undated": "I_release_latest", "self": "I_release_dated", "given": f"I_{stated}",
                    "given_id": f"I_{stated}"}
            for (route, mode), r in got.items():
                assert r["ids"] == ("" if gone else want[mode]) and r["status"] == ("unresolved" if gone else
                                                                                     "converted")
            assert got[("idtrack_inferred", "self")]["from_release"] == ("" if gone else "90")
            assert len(got) == 8
    p = str(d / "answers" / EX.LABEL / "portal__O.tsv.gz")
    assert out[False][p] == out[True][p]


def test_the_vocabularies_standin_is_the_walk_with_sealed_strings_emptied(made_root, monkeypatch):
    from idtrack_reproducibility.experiments.vocabularies import answers as A
    from idtrack_reproducibility.experiments.vocabularies import date as DT
    from idtrack_reproducibility.experiments.vocabularies import profiles as PR
    from idtrack_reproducibility.experiments.vocabularies import roster
    from idtrack_reproducibility.target import TARGET
    s1, _, o1, _ = units("ENSG0000")
    a = made_root / "vocabularies" / "derived" / "answers"
    walk = [dict(piece="fate", list_id="gf_v1", route="walk", query=g, from_release=110, to_release=TARGET,
                 answer=g + "N", status="one", detail=1, fold=FO.fold(g)) for g in (s1, o1)]
    put(a / "fate_walk.tsv.gz", walk, A.COLUMNS)
    for R in (75, TARGET):
        put(a / f"coverage_walk_{R}.tsv.gz", [dict(w, piece="coverage", list_id=f"ensembl_{R}", from_release=R,
                                                   to_release=V) for w in walk for V in (93, 104)], A.COLUMNS)
    monkeypatch.setattr(PR, "Presence", lambda data, organism: None)
    monkeypatch.setattr(A, "fate_queries", lambda data, presence: [("gf_v1", s1, 110, "gene_id"),
                                                                   ("gf_v1", o1, 110, "gene_id"),
                                                                   ("scgpt_vocab", "SYM1", 104, "symbol")])
    monkeypatch.setattr(roster, "design", lambda: {"coverage": {"releases": [75, TARGET]}})
    monkeypatch.setattr(roster, "read", lambda: [dict(list_id="gf_v1", organism="homo_sapiens"),
                                                 dict(list_id="absent", organism="homo_sapiens")])

    def tokens(data, lid):
        if lid == "absent":
            raise FileNotFoundError(lid)
        return [dict(token=s1, kind="gene_id", organism="homo_sapiens")]
    monkeypatch.setattr(DT, "read_tokens", tokens)
    out = two_passes("vocabularies")
    fate = str(a / f"fate_idtrack_{EX.LABEL}.tsv.gz")
    for empty in (False, True):
        got = {(r["route"], r["query"]): r for r in csv.DictReader(io.StringIO(out[empty][fate]), delimiter="\t")}
        assert out[empty][fate].splitlines()[0].split("\t") == A.COLUMNS
        assert got[("idtrack_inferred", o1)]["answer"] == o1 + "N"
        assert got[("idtrack_recorded", s1)]["answer"] == ("" if empty else s1 + "N")
        assert got[("idtrack_recorded", "SYM1")]["status"] == "none" and got[("idtrack_recorded", "SYM1")]["fold"]
        cov = list(csv.DictReader(io.StringIO(out[empty][str(a / f"coverage_75_idtrack_{EX.LABEL}.tsv.gz")]),
                                  delimiter="\t"))
        assert len(cov) == 8 and {r["route"] for r in cov} == {"idtrack_recorded", "idtrack_inferred"}
        assert {r["answer"] for r in cov if r["query"] == s1} == ({""} if empty else {s1 + "N"})
    for f in (fate, str(a / f"coverage_{TARGET}_idtrack_{EX.LABEL}.tsv.gz")):
        assert same_but(out[False][f], out[True][f], (s1,)) == (2 if f == fate else 4)
    dating = str(a / f"dating_idtrack_{EX.LABEL}.tsv")
    assert out[False][dating] == out[True][dating] == "list_id\tkind\tn\tband\tmargin\tfound\tnot_found\ttop\n" \
                                                      "gf_v1\tgene_id\t1\t\t\t\t\t\n"


def test_the_standins_write_gzip_files_without_a_time(made_root):
    from idtrack_reproducibility.experiments._standins import uc_gwas
    p = made_root / "x.tsv.gz"
    made_root.mkdir(parents=True)
    with uc_gwas._gz(str(p)) as fh:
        fh.write("a\n")
    assert p.read_bytes()[4:8] == b"\0\0\0\0" and gzip.open(p, "rt").read() == "a\n"
