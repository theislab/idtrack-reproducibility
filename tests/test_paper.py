"""The paper's machinery (docs/paper.md): the formats and directional rounding of its numbers, the registry and its
refusals, the generated tables, where an experiment's table is read from, the style of its figures (sizes, faces,
the palette's distances), the forms of a panel, and every figure drawn without its data."""
import json

import pytest

from idtrack_reproducibility.paper import tables as T
from idtrack_reproducibility.paper import values as V

TABLE = "subject\torganism\tdistance\tn\tright\trate\n" \
        "s\tpig\t0-0\t1173\t1173\t1.0\n" \
        "s\tpig\t31+\t8500\t4277\t0.5636\n" \
        "s\tmouse\t0-0\t1721\t1721\t1.0\n" \
        "s\tmouse\t31+\t8819\t7350\t0.8361\n" \
        "t\tpig\t0-0\t10\t9\t0.9\n"


@pytest.fixture
def repo(tmp_path):
    (tmp_path / "results").mkdir()
    (tmp_path / "results" / "t.tsv").write_text(TABLE)
    (tmp_path / "results" / "j.json").write_text(json.dumps({"a": {"b": [0.125, 7]}}))
    return tmp_path


# ---- formats -----------------------------------------------------------------------------------------------------


def test_count_groups_thousands_from_the_setting():
    assert V.count()(1173).tex == "1,173"
    assert V.count()(999).tex == "999"
    assert V.count()(12379).plain == "12,379"
    assert V.count()(-2500).tex == "$-$2,500"
    with pytest.raises(ValueError):
        V.count()(3.5)


def test_number_percent_ratio():
    assert V.number(2)(0.7732297).tex == "0.77"
    assert V.number(2)(-0.04296).tex == "$-$0.04"
    assert V.number(2)(-0.04296).plain == "\u22120.04"
    assert V.percent(1)(0.5636).tex == "56.4\\%"
    assert V.percent(0)(0.5636).plain == "56%"
    assert V.ratio(1)(2.46).tex == "2.5-fold"
    assert V.ratio(1, style="times")(2.46).plain == "2.5\u00d7"
    assert V.ratio(2, style="bare")(2.0).tex == "2.00"


def test_rounding_is_decimal_and_half_up():
    assert V.number(2)(0.565).tex == "0.57"  # not 0.56 (binary 0.56499...)
    assert V.number(1)(0.25).tex == "0.3"
    assert str(V.rounded(2.675, 2)) == "2.68"


def test_directional_rounding_keeps_the_statement_true():
    # "at most" up, "at least" down
    assert V.percent(0, "at_most")(0.5601).tex == "57\\%"
    assert V.percent(0, "at_least")(0.5699).tex == "56\\%"
    assert V.number(1, "at_most")(0.21).tex == "0.3"
    assert V.number(1, "at_least")(0.29).tex == "0.2"
    # a share below 1 is never printed as 100%, one above 0 never as 0%
    assert V.percent(0)(0.9996).tex == "99\\%"
    assert V.percent(1)(0.99996).tex == "99.9\\%"
    assert V.percent(0)(1.0).tex == "100\\%"
    assert V.percent(0)(0.0004).tex == "1\\%"
    assert V.percent(0)(0.0).tex == "0\\%"
    with pytest.raises(ValueError):
        V.rounded(1.0, 1, "about")


def test_spans_and_intervals_are_rounded_outwards():
    assert V.span(V.percent(0))([0.5636, 0.9185]).tex == "56--92\\%"
    assert V.span(V.percent(0))([0.5636, 0.9185]).plain == "56\u201392%"
    assert V.span(V.count())([1173, 12379]).tex == "1,173--12,379"
    assert V.span(V.number(1))([0.21, 0.29]).tex == "0.2--0.3"
    assert V.span(V.percent(0))([0.5, 0.5]).tex == "50\\%"
    got = V.interval(V.percent(1), label="95% CI")([0.9096, 0.90290, 0.91585])
    assert got.tex == "91.0\\% (95\\% CI 90.2--91.6\\%)"
    assert got.plain == "91.0% (95% CI 90.2\u201391.6%)"
    with pytest.raises(ValueError):
        V.span(V.count())([3, 2])
    with pytest.raises(ValueError):
        V.interval(V.number(1))([0.5, 0.6, 0.7])


def test_a_format_survives_its_spec():
    for fmt in (V.count(), V.number(3, "at_most"), V.percent(1, "at_least"), V.ratio(2, style="times"),
                V.span(V.percent(0)), V.interval(V.number(2), label="95% CI")):
        assert V.Format.from_spec(json.loads(json.dumps(fmt.spec()))) == fmt


# ---- the registry ------------------------------------------------------------------------------------------------


def test_the_registry_reads_writes_and_checks(repo, tmp_path):
    reg = V.Registry(repo)
    reg.tsv("x.oldest.range", "results/t.tsv", V.span(V.percent(0)), column="rate",
            where={"subject": "s", "distance": "31+"}, reduce="range")
    reg.tsv("x.organisms", "results/t.tsv", V.count(), column="rate", where={"subject": "s", "distance": "0-0"},
            reduce="count")
    reg.tsv("x.share", "results/t.tsv", V.percent(1), column="right", divide_by="n", where={"subject": "s"})
    reg.tsv("x.one", "results/t.tsv", V.count(), column="n", where={"subject": "t"})
    reg.add("x.json", V.Source("results/j.json", ["a", "b", 0]), V.number(2))
    assert reg["x.oldest.range"].text == "56--84\\%"
    assert reg["x.organisms"].raw == 2
    assert reg["x.share"].raw == pytest.approx((1173 + 4277 + 1721 + 7350) / (1173 + 8500 + 1721 + 8819))
    assert reg["x.one"].text == "10"
    assert reg["x.json"].text == "0.13"
    out = tmp_path / "out"
    tex, js = reg.write(out)
    lines = [ln for ln in tex.read_text().splitlines() if ln.startswith("\\setval")]
    assert lines == sorted(lines) and "\\setval{x.oldest.range}{56--84\\%}" in lines
    record = json.loads(js.read_text())["x.oldest.range"]
    assert record["file"] == "results/t.tsv" and record["root"] == "repository" and len(record["sha256"]) == 64
    assert record["raw"] == [0.5636, 0.8361] and record["note"] == "a range"
    assert V.check(js, repo) == []
    (repo / "results" / "t.tsv").write_text(TABLE.replace("0.5636", "0.5736"))
    problems = V.check(js, repo)
    assert any("has changed" in p for p in problems) and any("holds" in p for p in problems)


def test_the_registry_refuses_a_duplicate_key(repo):
    reg = V.Registry(repo)
    reg.tsv("x.one", "results/t.tsv", V.count(), column="n", where={"subject": "t"})
    with pytest.raises(ValueError, match="twice"):
        reg.tsv("x.one", "results/t.tsv", V.count(), column="n", where={"subject": "t"})


# the machine paths are written in two parts, so that the repository's own check of its text does not find them here
@pytest.mark.parametrize("file", ["/" "home/someone/results/t.tsv", "~/t.tsv", "../outside/t.tsv", "results/../../t.tsv",
                                  "C:" "\\Users\\x\\t.tsv", "x/" "lustre/groups/t.tsv"])
def test_the_registry_refuses_a_machine_path(file):
    with pytest.raises(ValueError, match="machine path"):
        V.Source(file, {"column": "n"})


@pytest.mark.parametrize("key", ["Upper.case", "a..b", "a.b.", "with space", "a-b", ""])
def test_the_registry_refuses_a_key_that_is_not_dotted_lower_case(repo, key):
    with pytest.raises(ValueError, match="not a key"):
        V.Registry(repo).tsv(key, "results/t.tsv", V.count(), column="n", where={"subject": "t"})


def test_a_value_needs_one_row_or_a_reduction(repo):
    with pytest.raises(ValueError, match="rows"):
        V.Registry(repo).tsv("x.many", "results/t.tsv", V.count(), column="n", where={"subject": "s"})
    with pytest.raises(ValueError, match="data root"):
        V.Registry(repo).add("x.data", V.Source("t.tsv", {"column": "n"}, root="data"), V.count())


# ---- tables ------------------------------------------------------------------------------------------------------


def test_a_table_writes_its_rows_and_its_source(repo, tmp_path):
    table = T.Table("draft", (T.Column("organism"), T.Column("n", V.count()), T.Column("rate", V.percent(1))),
                    V.Source("results/t.tsv", {"where": {"subject": "s"}, "column": ["organism", "n", "rate"]}))
    records = [{"organism": "pig_&_co", "n": 8500, "rate": 0.5636}, {"organism": "mouse", "n": 1721, "rate": ""}]
    entry = table.write(records, tmp_path / "gen", repo)
    rows = (tmp_path / "gen" / "draft.tex").read_text().splitlines()
    assert rows[-2:] == ["pig\\_\\&\\_co & 8,500 & 56.4\\% \\\\", "mouse & 1,721 & -- \\\\"]
    index = T.write_index({"draft": entry}, tmp_path / "gen")
    assert T.check_index(index, repo) == []
    (repo / "results" / "t.tsv").write_text(TABLE + "s\tx\t0-0\t1\t1\t1.0\n")
    assert T.check_index(index, repo) == ["table draft: results/t.tsv has changed since its rows were written"]
    with pytest.raises(ValueError):
        T.Table("Bad.Name", (), V.Source("results/t.tsv", {"column": "n"}))


# ---- the figures' style ------------------------------------------------------------------------------------------


def test_the_style_sizes():
    style = pytest.importorskip("idtrack_reproducibility.paper.figures.style")
    assert style.WIDTH == pytest.approx(372 / 72.27) and round(style.WIDTH, 3) == 5.147
    assert style.HEIGHT["main"] == 6.45 and style.HEIGHT["extended"] == 6.69
    assert min(style.SIZE.values()) >= 5.2 and max(style.SIZE.values()) <= 7.0
    assert style.LETTER == 8.0 and style.LINE == 0.5
    assert set(style.HUES.values()) == {"#2f5fd0", "#c34a00", "#00805d", "#c0399a"}
    assert len(set(style.MARKS.values())) == len(style.MARKS)


def test_the_palette_is_told_apart_under_colour_vision_deficiency():
    style = pytest.importorskip("idtrack_reproducibility.paper.figures.style")
    d = style.cvd_distances()
    # the web app's thresholds (web/tests/palette.test.ts): 15 in full colour, 8 under protanopia and deuteranopia,
    # here with the muted grey of the marks among the colours
    assert min(d["normal"].values()) >= 15
    for vision in ("protanopia", "deuteranopia"):
        assert min(d[vision].values()) >= 8
    # tritanopia, as the module's docstring states it: only blue and green, and orange and magenta, fall under 8
    low = {pair: round(dist, 1) for pair, dist in d["tritanopia"].items() if dist < 8}
    assert low == {("history", "external"): 4.6, ("event", "handoff"): 5.0}


def test_a_figure_larger_than_its_kind_is_refused(tmp_path):
    style = pytest.importorskip("idtrack_reproducibility.paper.figures.style")
    fig = style.figure(6.6)
    with pytest.raises(ValueError, match="larger"):
        style.save(fig, "tall", tmp_path, "main")
    fig = style.figure(2.0)
    style.save(fig, "ok", tmp_path, "main")
    assert (tmp_path / "ok.pdf").exists() and (tmp_path / "ok.png").exists()


def test_the_release_axis_breaks_where_releases_are_left_out():
    draw = pytest.importorskip("idtrack_reproducibility.paper.figures.draw")
    scale = draw.Releases([48, 49, 50, 74, 75, 115])
    assert [scale.x(r) for r in (48, 49, 50)] == [0, 1, 2]
    assert scale.x(74) == pytest.approx(2 + 1 + scale.gap) and len(scale.breaks) == 2
    assert scale.between(49) == pytest.approx(0.5) and scale.between(74) == pytest.approx(scale.x(74) - 0.5)
    with pytest.raises(ValueError):
        scale.x(60)
    assert draw.apart([10.0, 10.5, 30.0], 4.0) == pytest.approx([8.25, 12.25, 30.0])


def test_every_glyph_draws():
    style = pytest.importorskip("idtrack_reproducibility.paper.figures.style")
    draw = pytest.importorskip("idtrack_reproducibility.paper.figures.draw")
    fig = style.figure(1.0)
    ax = fig.add_axes((0, 0, 1, 1))
    for i, kind in enumerate(draw.GLYPHS):
        draw.glyph(ax, kind, i, 0)
        draw.knot(ax, kind, i, 1)
    with pytest.raises(ValueError):
        draw.knot(ax, "nothing", 0, 0)


def test_the_editions_draw_and_a_shelf_places_its_volumes():
    style = pytest.importorskip("idtrack_reproducibility.paper.figures.style")
    draw = pytest.importorskip("idtrack_reproducibility.paper.figures.draw")
    fig = style.figure(2.0)
    ax = fig.add_axes((0, 0, 1, 1))
    ax.set_xlim(0, style.WIDTH)
    ax.set_ylim(0, 2.0)
    years = {r: 2014 + (r - 74) // 3 for r in range(74, 84)}
    assemblies = {r: "one" if r < 76 else "two" for r in range(74, 84)}
    centre = draw.shelf(ax, 0.5, 4.5, 0.5, 74, 83, years, assemblies, raised={80: 0.07}, asked=83,
                        labels={78: ("history", "external")})
    assert [centre[r] for r in range(74, 84)] == sorted(centre[r] for r in range(74, 84))
    # the plate of a change of assembly stands between the last volume of one assembly and the first of the next
    assert centre[75] < centre[-76] < centre[76]
    assert centre[76] - centre[75] > centre[75] - centre[74]
    draw.volume(ax, 0.1, 0.1, 0.1, 0.4, "74")
    draw.page(ax, 0.6, 1.0, 1.0, 0.8)
    draw.stamp(ax, 1.0, 1.0, "edition 84")
    gutter, top = draw.open_volume(ax, 2.0, 1.0, 1.6, 0.8)
    assert gutter == pytest.approx(2.8) and top < 1.8
    draw.entry(ax, 3.8, 1.0, 1.0, 0.8)
    ends = draw.gene_model(ax, 0.5, 2.5, 0.3, (100, 300), 150, 250, [(150, 170), (220, 250)], "-")
    assert ends == pytest.approx((1.0, 2.0))
    assert draw.molecules(ax, 0.5, 0.2, 2500, 100, columns=10) > 0.2  # 25 strokes: three rows
    for kind in draw.STATEMENTS:
        draw.rests(ax, kind, 3.0, 0.3)
        draw.tie(ax, kind, 3.2, 4.0, 0.3)
    with pytest.raises(ValueError):
        draw.rests(ax, "hearsay", 0, 0)
    assert draw.fills(fig, 0.1, 1.9, (("record", "a"), ("inferred", "b"), ("harm", "c"))) < 1.9
    assert style.from_paper(style.SPINES[0]) >= 6 and all(style.from_paper(t) >= 6 for t in style.TINTS.values())


def test_the_stored_cases_hold_what_the_illustrations_draw():
    cases = pytest.importorskip("idtrack_reproducibility.paper.cases").load()
    assert cases is not None
    page = cases["page"]
    assert page["series"] == cases["page"]["series"] and len(page["rows"]) == 8
    gene = [r for r in page["rows"] if r["gene"] == page["gene"]][0]
    assert gene["by_id"] == "right" and gene["by_name"] == "lost" and gene["older"]["name"] != gene["newer"]["name"]
    # a name that meets another gene names, in the other list, a gene of the page: the two rows cross
    crossed = {r["gene"]: r["name_goes_to"] for r in page["rows"] if r["by_name"] == "another"}
    assert crossed and all(crossed[other] == g for g, other in crossed.items())
    thread = cases["threads"][page["gene"]]
    assert [name for name, _, _ in thread["names"]] == [gene["older"]["name"], gene["newer"]["name"]]
    assert cases["path"]["answer"] == [thread["versions"][-1][0]] == cases["undated"]["answer"]
    for case in cases["loci"]["cases"]:
        assert sum(g["molecules"] for g in case["goes_to"]) == case["molecules"]
        assert all(v["right"] + v["another_gene"] <= case["molecules"] for v in case["routes"].values())
    st = cases["statements"]
    assert st["old"].split(".")[0] == st["gene"] and st["keys"]["old"] == st["keys"]["new"]
    # no machine path in what is stored
    assert "/home/" not in str(cases) and all(not f.startswith("/") for f in page["read_from"])


# ---- the sources of an experiment's tables -----------------------------------------------------------------------


def test_a_published_table_is_read_from_the_repository_else_from_the_data_root(tmp_path):
    from idtrack_reproducibility.paper import sources

    repository, data = tmp_path / "repository", tmp_path / "data"
    path = "results/experiments/portal/derived/lists_check.tsv"  # a path the experiment declares in its PUBLISH
    with pytest.raises(sources.Awaited):
        sources.locate(path, repository, data)
    for base, rel, cell in ((data, "experiments/portal/derived", "data"), (repository, path.rsplit("/", 1)[0], "repo")):
        (base / rel).mkdir(parents=True)
        (base / rel / "lists_check.tsv").write_text(f"where\tn\n{cell}\t1\n{cell}\t2\n")
        if base is data:
            assert sources.locate(path, repository, data) == ("data", "experiments/portal/derived/lists_check.tsv")
            assert sources.table(path, repository, data, n="2") == [{"where": "data", "n": "2"}]
            with pytest.raises(sources.Awaited):  # without the data root an unpublished table is awaited
                sources.locate(path, repository, None)
    assert sources.locate(path, repository, data) == ("repository", path)
    assert sources.table(path, repository, data, n=("1", "2"))[0]["where"] == "repo"
    with pytest.raises(ValueError, match="does not declare"):
        sources.locate("results/experiments/portal/derived/another.tsv", repository, data)
    with pytest.raises(ValueError, match="not a published path"):
        sources.locate("results/g/main/all/by_distance.tsv", repository, data)


def test_a_label_and_an_undeclared_table():
    from idtrack_reproducibility.paper import sources

    assert sources.declared("portal", f"scored_{sources.LABELS['portal']}/classes.tsv") == "publish"
    assert sources.declared("survey", "records/datings_mus_musculus.jsonl") == "undeclared"
    assert sources.declared("survey", "records/readings.jsonl") is None
    with pytest.raises(ValueError, match="no label"):
        sources.locate("results/experiments/survey/{label}/x.tsv", ".", None)


def test_a_filter_takes_any_of_several_values(repo):
    reg = V.Registry(repo)
    reg.tsv("x.two", "results/t.tsv", V.count(), column="n", where={"subject": ["s", "t"], "distance": "0-0"},
            reduce="sum")
    assert reg["x.two"].raw == 1173 + 1721 + 10 and reg["x.two"].source.path["where"]["subject"] == ["s", "t"]


# ---- the forms of a panel ----------------------------------------------------------------------------------------


def test_words_print_a_registered_number_and_a_blank_for_an_awaited_one(repo):
    draw = pytest.importorskip("idtrack_reproducibility.paper.figures.draw")
    reg = V.Registry(repo)
    reg.tsv("x.one", "results/t.tsv", V.count(), column="n", where={"subject": "s", "organism": "pig",
                                                                   "distance": "31+"})
    assert draw.words("{x.one} of {x.awaited.n} lines", reg) == f"8,500 of {draw.BLANK} lines"
    assert draw.words("no key {here}", reg) == "no key {here}"
    assert draw.percent(0.9873, 2) == "98.73%" and draw.percent(0.9999) == "99%"


def test_rows_draw_a_bar_its_harm_and_its_columns():
    style = pytest.importorskip("idtrack_reproducibility.paper.figures.style")
    draw = pytest.importorskip("idtrack_reproducibility.paper.figures.draw")
    fig = style.figure(1.5)
    ax = fig.add_axes((0.4, 0.2, 0.3, 0.7))
    items = [draw.Row("the usual route", "usual", 0.4, 0.05, dated=False, reading="today", head="a group"),
             draw.Row("IDTrack", "idtrack", 0.8, 0.1, low=0.7, high=0.9, dated=True, band=True, bold=True,
                      parts=((0.6, "record"), (0.2, "inferred"))),
             draw.Row("awaited", None, None, text="awaiting")]
    ys = draw.rows(ax, items, limits=(0, 1), ticks=(0, 1))
    assert len(ys) == 3 and ys[0] > ys[1] > ys[2]
    harm = [p for p in ax.patches if p.get_facecolor()[:3] == pytest.approx(
        tuple(int(style.HARM[i:i + 2], 16) / 255 for i in (1, 3, 5)))]
    assert sorted(p.get_width() for p in harm) == pytest.approx([0.05, 0.1])  # under each bar, on the bar's scale
    texts = {t.get_text() for t in ax.texts}
    assert {"40%", "80%", "5%", "10%", "awaiting", "right", "another gene", "a group"} <= texts
    zoomed = fig.add_axes((0.4, 0.05, 0.3, 0.1))
    draw.rows(zoomed, items[:2], limits=(0.3, 1), zero=False)
    with pytest.raises(ValueError):
        draw.when(ax, "yesterday", 0, 0)
    assert len(set(map(id, style.MARKS.values()))) == len(style.MARKS) and style.from_paper(style.BAND) >= 8


def test_every_figure_draws_without_its_data(tmp_path):
    """Without the data root every unpublished table is awaited: each figure still draws, at its size, with its
    panels' frames, and nothing under the smallest type."""
    pytest.importorskip("idtrack")
    figures = pytest.importorskip("idtrack_reproducibility.paper.figures")
    pymupdf = pytest.importorskip("pymupdf")
    from idtrack_reproducibility.paper.cli import ROOT
    from idtrack_reproducibility.paper.figures import style

    assert [n for n, f in figures.FIGURES.items() if f.kind == "main"] == [
        "fig1_date", "fig2_safe", "fig3_names", "fig4_record", "fig5_use"]
    for name, entry in figures.FIGURES.items():
        pdf = figures.render(name, tmp_path, ROOT, None)
        page = pymupdf.open(pdf)[0]
        assert page.rect.width / 72 == pytest.approx(style.WIDTH, abs=0.01)
        assert page.rect.height / 72 <= style.HEIGHT[entry.kind] + 0.01
        spans = [s for b in page.get_text("dict")["blocks"] for line in b.get("lines", []) for s in line["spans"]
                 if s["text"].strip()]
        assert min(s["size"] for s in spans) >= style.SMALLEST - 0.05
        letters = [s["text"].strip() for s in spans if s["size"] >= 7.9 and len(s["text"].strip()) == 1]
        assert letters == sorted(letters) and len(letters) >= 4
        if entry.kind == "main":
            assert any("awaiting" in s["text"] for s in spans)
