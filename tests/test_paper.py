"""The paper's machinery (docs/paper.md): the formats and directional rounding of its numbers, the registry and its
refusals, the generated tables, and the style of its figures (sizes, faces, the palette's distances)."""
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
