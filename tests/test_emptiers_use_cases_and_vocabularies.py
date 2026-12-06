"""The emptiers of uc_gwas, uc_lists, uc_lncrna, uc_models and vocabularies (experiments/_standins/), on made inputs in
the configuration of an exercise split: each rewrites IDTrack's answer files in their own format, with the answers of
the questions whose units all lie outside the published half empty, every other row byte for byte as it was, and
writes nothing but the files `Emptier.out` names."""
import csv
import gzip
import io
import json
import os

import pandas as pd
import pytest

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments import exercise as EX
from idtrack_reproducibility.experiments import fold as FO

H = "homo_sapiens"
LABEL = "v-made"
NAMES = ("uc_gwas", "uc_lists", "uc_lncrna", "uc_models", "vocabularies")


@pytest.fixture
def split(tmp_path, monkeypatch):
    """A configuration of the exercise split whose data root is `tmp_path/data`; returns the experiments' folder."""
    for k in list(os.environ):
        if k.startswith("IDTRACK_REPRO_") or k.startswith("IDTRACK_UC_"):
            monkeypatch.delenv(k)
    (tmp_path / "idtrack-repro.toml").write_text(f'[data]\nroot = "data"\n[experiments]\nlabel = "{LABEL}"\n'
                                                 '[fold]\nexercise = "split"\n')
    (tmp_path / "data").mkdir()
    (tmp_path / "data" / FO.MARKER).write_text("split\n")
    monkeypatch.setenv("IDTRACK_REPRO_CONFIG", str(tmp_path / "idtrack-repro.toml"))
    CFG.reset()
    FO._EXERCISE.clear()
    assert FO.exercise() == "split"
    yield tmp_path / "data" / "experiments"
    CFG.reset()
    FO._EXERCISE.clear()


def units(prefix):
    """(a unit withheld, one the second salt seals, a unit of the published half, another), named `<prefix><n>`."""
    xs = [f"{prefix}{i}" for i in range(400)]
    got = {h: [x for x in xs if FO.fold(x) == h] for h in ("withheld", "sealed", "open")}
    return got["withheld"][0], got["sealed"][0], got["open"][0], got["open"][1]


def gz_text(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt", newline="") as fh:
        fh.write(text)


def joined(path, cols, rows):
    """A table written as the answer steps that join fields with tabs write it."""
    text = "\t".join(cols) + "\n" + "".join("\t".join(str(r.get(c, "")) for c in cols) + "\n" for r in rows)
    if str(path).endswith(".gz"):
        gz_text(path, text)
    else:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)


def dict_writer(path, cols, rows, **kw):
    """A table written by csv.DictWriter, as the answer steps that use it write it (`kw`: its line ending)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    text = io.StringIO()
    w = csv.DictWriter(text, cols, delimiter="\t", **kw)
    w.writeheader()
    w.writerows(rows)
    if str(path).endswith(".gz"):
        gz_text(path, text.getvalue())
    else:
        with open(path, "w", newline="") as fh:
            fh.write(text.getvalue())


def raw(path):
    """The bytes of a table, decompressed."""
    path = str(path)
    return gzip.open(path, "rb").read() if path.endswith(".gz") else open(path, "rb").read()


def snapshot(folder):
    out = {}
    for dp, _, fns in os.walk(folder):
        for f in fns:
            p = os.path.join(dp, f)
            out[os.path.relpath(p, folder)] = open(p, "rb").read()
    return out


def run(name, experiments):
    """Run an experiment's emptier as `exercise.empty` does: it writes only at the paths `Emptier.out` gives, which
    then replace the files. Returns {path: its bytes (decompressed) before}."""
    data = str(experiments.parent)
    before = snapshot(data)
    ctx = EX.Emptier(name, ())
    EX.EXERCISES[name].emptier(ctx)
    after = snapshot(data)
    tmp = {os.path.relpath(p, data) + ".emptied.tmp" for p in ctx.written}
    assert set(after) == set(before) | tmp
    assert all(after[k] == before[k] for k in before)  # nothing but the new files written
    old = {p: raw(p) for p in ctx.written}
    for p in ctx.written:
        with open(p + ".emptied.tmp", "rb") as fh:
            head = fh.read(2)
        assert (head == b"\x1f\x8b") == p.endswith(".gz")  # compressed as it was
        os.replace(p + ".emptied.tmp", p)
    return old


def check_rows(path, before, emptied, want, quoted):
    """The rewritten table: the same header and number of rows; each row `emptied(row)` names holds `want(row)` (its
    other columns as they were), every other row is byte for byte as it was. Returns the number of rows emptied."""
    a, b = before.splitlines(keepends=True), raw(path).splitlines(keepends=True)
    assert len(a) == len(b) and a[0] == b[0]
    cols = a[0].decode().rstrip("\r\n").split("\t")

    def parse(line):
        line = line.decode()
        return dict(zip(cols, next(csv.reader([line], delimiter="\t")) if quoted else line.rstrip("\r\n").split("\t")))
    n = 0
    for x, y in zip(a[1:], b[1:]):
        r, s = parse(x), parse(y)
        if emptied(r):
            n += 1
            assert s == dict(r, **{k: str(v) for k, v in want(r).items()}), (r, s)
            assert y.endswith(b"\r\n") == x.endswith(b"\r\n")
        else:
            assert x == y
    return n


def test_every_experiment_of_the_group_has_its_emptier():
    assert all(EX.EXERCISES[n].emptier is not None for n in NAMES)


def test_the_uc_gwas_emptier_empties_a_question_only_where_every_paper_that_asks_it_is_outside(split):
    from idtrack_reproducibility.experiments._standins import uc_gwas as G
    from idtrack_reproducibility.experiments.uc_gwas import answers as A
    w, s, o, _ = units("1000")
    e = split / "uc_gwas"
    gz_text(e / "tables" / "papers.tsv.gz", "pmid\tdate\trelease_at_date\tfold\tpart\tstrings\n"
            f"{w}\t2015-01-01\t80\twithheld\tthrough_2020\tONLYOUT|SHARED\n"
            f"{o}\t2015-01-01\t80\topen\tthrough_2020\tSHARED\n"
            f"{s}\t2016-01-01\t82\tsealed\tthrough_2020\tSPLIT\n")
    base = e / "answers" / LABEL
    joined(base / "self_dating.tsv.gz", ["pmid", "release_at_date", "band", "margin", "release_read"],
           [dict(pmid=w, release_at_date=80, band="84|85", margin=3, release_read=85),
            dict(pmid=o, release_at_date=80, band="86", margin=1, release_read=86),
            dict(pmid=s, release_at_date=82, band="", margin="", release_read="")])
    rows = []
    for route, string, rel in (("idtrack_none", "ONLYOUT", ""), ("idtrack_none", "SHARED", ""),
                               ("idtrack_none", "SPLIT", ""), ("idtrack_date", "ONLYOUT", 80),
                               ("idtrack_date", "SHARED", 80), ("idtrack_date_recorded", "SHARED", 80),
                               ("idtrack_date", "SPLIT", 82), ("idtrack_self", "SHARED", 85),
                               ("idtrack_self", "ONLYOUT", 85), ("idtrack_self", "SHARED", 86),
                               ("idtrack_self", "SPLIT", "")):
        rows.append(dict(route=route, string=string, release=rel, status="converted", best="ENSG1", all="ENSG1|ENSG2",
                         bridges=0, match="name", graph_id="g1", from_databases="hgnc", decided_by="history",
                         fallback=1, notes='a"note', other_readings=2))
    joined(base / "answers.tsv.gz", A.COLUMNS, rows)
    control = pd.DataFrame(dict(gene_id=[w, s, o], gene=["X", "Y", 'Q"T'], idtrack_id=["ENSG7", "ENSG8", "ENSG9"],
                                idtrack_id_status=["converted"] * 3, idtrack_symbol=["ENSG7", "", "ENSG9|ENSG5"],
                                idtrack_symbol_status=["converted", "not_found", "tie"]))
    with gzip.open(base / "control.tsv.gz", "wt") as fh:
        control.to_csv(fh, sep="\t", index=False)
    (base / "manifest.json").write_text(json.dumps(dict(load_seconds=1, seconds=2, route_seconds={}), indent=1))
    old = run("uc_gwas", split)
    assert set(old) == {str(base / f) for f in ("answers.tsv.gz", "self_dating.tsv.gz", "control.tsv.gz")}
    out = {("idtrack_none", "ONLYOUT", ""), ("idtrack_none", "SPLIT", ""), ("idtrack_date", "ONLYOUT", "80"),
           ("idtrack_date", "SPLIT", "82"), ("idtrack_self", "SHARED", "85"), ("idtrack_self", "ONLYOUT", "85"),
           ("idtrack_self", "SPLIT", "")}
    assert check_rows(base / "answers.tsv.gz", old[str(base / "answers.tsv.gz")],
                      lambda r: (r["route"], r["string"], r["release"]) in out, lambda r: G.EMPTY, False) == len(out)
    assert check_rows(base / "self_dating.tsv.gz", old[str(base / "self_dating.tsv.gz")], lambda r: r["pmid"] != o,
                      lambda r: dict(band="", margin="", release_read=""), False) == 2
    assert check_rows(base / "control.tsv.gz", old[str(base / "control.tsv.gz")], lambda r: r["gene_id"] != o,
                      lambda r: dict(idtrack_id="", idtrack_id_status="unresolved", idtrack_symbol="",
                                     idtrack_symbol_status="unresolved"), True) == 2
    got = pd.read_csv(base / "control.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    assert list(got.columns) == list(control.columns) and got.loc[2, "gene"] == 'Q"T'


def test_the_uc_lists_emptier_empties_every_input_with_a_member_outside_and_its_dating(split):
    from idtrack_reproducibility.experiments.uc_lists import design as D
    w, s, o, o2 = units("GSE")
    e = split / "uc_lists" / "derived"
    deposits = [dict(content="C_OUT", input="deposit", organism=H, series=f"{o} {w}", r_star="100"),
                dict(content="C_SPLIT", input="deposit", organism=H, series=s, r_star="100"),
                dict(content="C_OPEN", input="deposit", organism=H, series=f"{o} {o2}", r_star="100"),
                dict(content="C_VENDOR", input="vendor_whole", organism=H, series="v", r_star=""),
                dict(content="C_MOUSE", input="deposit", organism="mus_musculus", series=w, r_star="100")]
    D.write_tsv(str(e / "reference" / "deposits.tsv"), [dict(d, fold=FO.of_units(d["series"].split()))
                                                        for d in deposits])
    D.write_tsv(str(e / "vendor" / "lists.tsv"), [dict(content="C_VENDOR", whole=o2, fold="open")])
    a = e / "answers" / f"idtrack_{LABEL}"
    org = {d["content"]: d["organism"] for d in deposits}  # each organism's answers in its own folder
    for d in deposits:
        c = d["content"]
        D.write_tsv(str(e / "reference" / "rows" / f"{c}.tsv.gz"),
                    [dict(row=i, token=t) for i, t in enumerate(("TOKA", '"TOKB', "TOKA"))])
        rows = [dict(row=i, token=t, route=route + sx, release_read=rel, answer=f"ENSG{i}", status="one",
                     detail="converted::history")
                for route, rel in (("idtrack_undated", ""), ("idtrack_selfdated", "95"), ("idtrack_given", "100"))
                for sx in ("", "_recorded") for i, t in enumerate(("TOKA", '"TOKB', "TOKA"))]
        D.write_tsv(str(a / org[c] / f"{c}.tsv.gz"), rows, ["row", "token", "route", "release_read", "answer",
                                                            "status", "detail"])
        D.write_tsv(str(a / org[c] / "dating" / f"{c}.tsv"), [dict(content=c, organism=d["organism"], band="94 95",
                                                                   margin=3, found=2, not_found=0, top="95:2 94:2",
                                                                   read="95")])
    old = run("uc_lists", split)
    out = ("C_OUT", "C_SPLIT", "C_MOUSE")  # an input of any organism: the summaries read every input
    assert set(old) == {str(a / org[c] / f"{c}.tsv.gz") for c in out} | {str(a / org[c] / "dating" / f"{c}.tsv")
                                                                         for c in out}
    for c in out:
        assert check_rows(a / org[c] / f"{c}.tsv.gz", old[str(a / org[c] / f"{c}.tsv.gz")], lambda r: True,
                          lambda r: dict(answer="", status="none", detail="", **(
                              {"release_read": ""} if "selfdated" in r["route"] else {})), True) == 18
        assert check_rows(a / org[c] / "dating" / f"{c}.tsv", old[str(a / org[c] / "dating" / f"{c}.tsv")],
                          lambda r: True,
                          lambda r: dict(band="", margin="", found=0, not_found=2, top="", read=""), True) == 1
    got = D.read_tsv(str(a / H / "C_OUT.tsv.gz"))
    assert {r["release_read"] for r in got if r["route"].startswith("idtrack_given")} == {"100"}
    assert {r["token"] for r in got} == {"TOKA", '"TOKB'}


def test_the_uc_lncrna_emptier_empties_the_papers_outside_and_their_own_datings(split):
    from idtrack_reproducibility.experiments.uc_lncrna import answers as A
    w, s, o, _ = units("PMID:")
    e = split / "uc_lncrna"
    files = [(e / "answers" / LABEL / "answers.tsv", e / "answers" / LABEL / "manifest.json"),
             (e / "signatures" / LABEL / "idtrack.tsv", e / "signatures" / LABEL / "idtrack.tsv.json"),
             (e / "signatures" / LABEL / "idtrack_sealed.tsv", e / "signatures" / LABEL / "idtrack_sealed.tsv.json")]
    for table, record in files:
        rows = []
        for u in (w, s, o):
            for route, rel in (("idtrack_undated", ""), ("idtrack_recorded", ""), ("idtrack_self_dated", "88-90"),
                               ("idtrack_given", "75" if u != o else ""), ("idtrack_era", "80")):
                if not rel and route != "idtrack_undated" and route != "idtrack_recorded":
                    rows.append(dict(unit=u, name="RP11-1.1", route=route, release="", answer="", status="not_asked",
                                     tier="", match="", read_at="", inferred="", other_readings="", seconds=""))
                    continue
                rows.append(dict(unit=u, name="RP11-1.1", route=route, release=rel, answer="ENSG1", status="one",
                                 tier="recorded", match="name", read_at="89", inferred=0, other_readings="70|71",
                                 seconds=0.0123))
        dict_writer(table, A.COLUMNS, rows)
        with open(record, "w") as fh:
            json.dump(dict(idtrack_version="0", label=LABEL, graph="g.npz", graph_bytes=1, target=116,
                           load_seconds=1.5, answer_seconds=2.25, questions=3,
                           self_dated={o: 89, s: "88-90", w: None}), fh, indent=1, default=str)
    old = run("uc_lncrna", split)
    assert set(old) == {str(p) for f in files for p in f}
    for table, record in files:
        assert raw(table).startswith(b"\t".join(c.encode() for c in A.COLUMNS) + b"\r\n")
        assert check_rows(table, old[str(table)], lambda r: r["unit"] != o and r["status"] != "not_asked",
                          lambda r: dict(answer="", status="none", tier="", match="", read_at="", inferred="",
                                         other_readings="", seconds=0, **(
                                             {"release": ""} if r["route"] == "idtrack_self_dated" else {})),
                          True) == 10
        before = json.loads(old[str(record)])
        assert record.read_text() == json.dumps(dict(before, self_dated={o: 89, s: None, w: None}), indent=1)


def test_the_uc_models_emptier_empties_the_lists_outside_and_their_datings(split):
    from idtrack_reproducibility.experiments.uc_models import idtrack_answers as IA
    w, s, o, _ = units("GSE")
    d = split / "uc_models" / "derived"
    a = d / "answers" / LABEL
    dated = dict(band=[89, 90], margin=2, found=2, not_found=0, top=[[90, 2], [89, 2]], read="89-90")
    for lid, unit, dating in (("classify__W__m", w, dated), ("portal__S", s, {}), ("tokens__O__gf", o, dated)):
        (d / "lists").mkdir(parents=True, exist_ok=True)
        (d / "lists" / f"{lid}.json").write_text(json.dumps(dict(list_id=lid, unit=unit, fold=FO.fold(unit))))
        qs = [dict(list_id=lid, line=i, query=q, kind=k, mode=m, from_release=fr, to_release=104)
              for i, (q, k) in enumerate((("SYM", "symbol"), ("SYM2", "symbol"), ("ENSG1", "gene_id")))
              for m, fr in (("undated", ""), ("self", "self"), ("given", 93))]
        dict_writer(d / "questions" / f"{lid}.tsv", list(qs[0]), qs, lineterminator="\n")
        rows = [dict(q, from_release={"self": "89-90"}.get(q["from_release"], q["from_release"]), route=route,
                     ids="ENSG1 ENSG2", status="tie", notes="a,b") for q in qs
                for route in ("idtrack_recorded", "idtrack_inferred")]
        dict_writer(a / f"{lid}.tsv.gz", IA.COLUMNS, rows, lineterminator="\n")
        with open(a / f"{lid}.dating.json", "w") as fh:
            json.dump(dating, fh, indent=1)
    old = run("uc_models", split)
    assert set(old) == {str(a / f"{lid}{x}") for lid in ("classify__W__m", "portal__S")
                        for x in (".tsv.gz", ".dating.json")}
    for lid in ("classify__W__m", "portal__S"):
        assert check_rows(a / f"{lid}.tsv.gz", old[str(a / f"{lid}.tsv.gz")], lambda r: True,
                          lambda r: dict(ids="", status="unresolved", notes="", **(
                              {"from_release": ""} if r["mode"] == "self" else {})), True) == 18
    assert {r["from_release"] for r in EX.read_tsv(str(a / "portal__S.tsv.gz")) if r["mode"] == "given"} == {"93"}
    assert (a / "classify__W__m.dating.json").read_text() == json.dumps(dict(band=[], found=0, not_found=2, read=None),
                                                                        indent=1)
    assert (a / "portal__S.dating.json").read_text() == "{}"  # a list without symbols has no dating to empty


def test_the_vocabularies_emptier_empties_the_strings_and_the_lists_outside(split, monkeypatch):
    from idtrack_reproducibility.experiments.vocabularies import answers as A
    from idtrack_reproducibility.experiments.vocabularies import roster
    from idtrack_reproducibility.target import TARGET
    w, s, o, _ = units("ENSG0000")
    lw, ls, lo, _ = units("list_")
    sym = next(x for x in (f'"SYM{i}' for i in range(100)) if FO.fold(x) == "open")  # a field csv would quote
    monkeypatch.setattr(roster, "design", lambda: {"coverage": {"releases": [75, TARGET]}})
    a = split / "vocabularies" / "derived" / "answers"

    def rows(piece, lid, fr, to):
        return [dict(piece=piece, list_id=lid, route=route, query=q, from_release=fr, to_release=to,
                     answer=f"{q}N", status="one", detail="converted::history", fold=FO.fold(q))
                for route in ("idtrack_recorded", "idtrack_inferred") for q in (w, s, o, sym)]
    tables = {a / f"fate_idtrack_{LABEL}.tsv.gz": rows("fate", "gf_v1", 110, TARGET),
              a / f"parts_idtrack_{LABEL}" / f"fate__gf_v1__110__{TARGET}.tsv.gz": rows("fate", "gf_v1", 110, TARGET)}
    for R in (75, TARGET):
        tables[a / f"coverage_{R}_idtrack_{LABEL}.tsv.gz"] = rows("coverage", f"ensembl_{R}", R, 104)
    for p, rs in tables.items():
        joined(p, A.COLUMNS, rs)
    joined(a / "fate_walk.tsv.gz", A.COLUMNS, rows("fate", "gf_v1", 110, TARGET))  # no answer of IDTrack
    cols = ["list_id", "kind", "n", "band", "margin", "found", "not_found", "top"]
    dict_writer(a / f"dating_idtrack_{LABEL}.tsv", cols,
                [dict(list_id=x, kind=k, n=10, band="74 75", margin=3, found=9, not_found=1, top="75:9 74:9")
                 for x in (lw, ls, lo) for k in ("gene_id", "symbol")], lineterminator="\n")
    old = run("vocabularies", split)
    assert set(old) == {str(p) for p in tables} | {str(a / f"dating_idtrack_{LABEL}.tsv")}
    for p in tables:
        assert check_rows(p, old[str(p)], lambda r: r["query"] in (w, s), lambda r: dict(answer="", status="none",
                                                                                          detail=""), False) == 4
    assert check_rows(a / f"dating_idtrack_{LABEL}.tsv", old[str(a / f"dating_idtrack_{LABEL}.tsv")],
                      lambda r: r["list_id"] != lo,
                      lambda r: dict(band="", margin="", found="", not_found="", top=""), True) == 4
