"""The paper's machinery (docs/paper.md): the formats and directional rounding of its numbers, the registry and its
refusals, the generated tables, where an experiment's table is read from, the style of its figures (sizes, faces,
the palette's distances, the tints as grounds), the objects and the ribbons, the stored cases, the forms of a panel,
and every figure drawn without its data."""
import importlib
import json
import re
import types

import pytest

from idtrack_reproducibility import words as W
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
    assert V.interval(V.number(1))([0.5, 0.6, 0.7]).plain == "0.5 (0.6\u20130.7)"  # a percentile interval
    with pytest.raises(ValueError):
        V.interval(V.number(1))([0.5, 0.7, 0.6])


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
    tex, js, parts = reg.write(out)
    lines = [ln for ln in tex.read_text().splitlines() if ln.startswith("\\setval")]
    assert lines == sorted(lines) and "\\setval{x.oldest.range}{56--84\\%}" in lines
    record = json.loads(js.read_text())["x.oldest.range"]
    assert record["file"] == "results/t.tsv" and record["root"] == "repository" and len(record["sha256"]) == 64
    assert record["raw"] == [0.5636, 0.8361] and record["note"] == "a range"
    assert V.check(js, repo) == []
    lines = parts.read_text().splitlines()
    assert "\\setvalpart{x.oldest.range}{low}{56}" in lines and "\\setvalpart{x.oldest.range}{high}{84}" in lines
    assert "\\setvalpart{x.one}{c}{10}" in lines and not any(ln.startswith("\\setvalpart{x.oldest.range}{c}")
                                                             for ln in lines)
    assert V.check_parts(out) == []
    parts.write_text(parts.read_text().replace("{84}", "{85}"))
    assert V.check_parts(out) and "not the parts" in V.check_parts(out)[0]
    (repo / "results" / "t.tsv").write_text(TABLE.replace("0.5636", "0.5736"))
    problems = V.check(js, repo)
    assert any("has changed" in p for p in problems) and any("holds" in p for p in problems)



def test_a_value_s_parts_are_its_central_value_its_ends_and_its_counts_where_it_holds_them():
    """`values.parts`: the central value in its format's decimals without its unit, the ends rounded outwards, k and n
    of a held share; a held number under the small rule has no rate's parts, a word none at all."""
    share = V.held(V.percent(1))
    got = V.parts(share, [0.07292954, 0.05114363, 0.09565608, 809])
    assert {p: x.tex for p, x in got.items()} == {"c": "7.3", "low": "5.1", "high": "9.6", "n": "809"}
    got = V.parts(share, [0.991069, 0.983134, 0.994826, 312, 38950, 39301, 40327, 40836])
    assert got["k"].tex == "38,950" and got["n"].tex == "39,301" and got["low"].tex == "98.3"
    few = V.parts(share, [0.991069, 0.983134, 0.994826, 3, 38950, 39301, 40327, 40836])
    assert set(few) == {"k", "n"}
    assert V.parts(V.held(V.points(1)), [-0.0104, -0.0172, -0.0031, 120])["c"].tex == "$-$1.0"
    assert V.parts(V.held(V.points(1)), [-0.0104, -0.0172, -0.0031, 120])["c"].plain == "\u22121.0"
    assert {p: x.tex for p, x in V.parts(V.interval(V.percent(1)), [0.8133, 0.79351, 0.832]).items()} == {
        "c": "81.3", "low": "79.3", "high": "83.2"}
    assert set(V.parts(V.span(V.count()), [3, 9])) == {"low", "high"}
    assert V.parts(V.percent(0), 0.5649)["c"].tex == "56" and V.parts(V.ratio(1), 2.54)["c"].tex == "2.5"
    assert V.parts(V.word(), 3) == {} and V.parts(V.label(), "x") == {}


def test_a_figure_s_words_print_parts_of_keys_and_rows_of_the_after_table():
    """`draw.words` fills `{valc:key}` and its companions from the registry and `{aft:name}` and its companions from
    the stored table of analyses made after the opening, in plain type; an unknown row, or a part a key or a row lacks,
    is an error with or without strict."""
    draw = pytest.importorskip("idtrack_reproducibility.paper.figures.draw")
    from idtrack_reproducibility.paper.after.base import Row

    value = types.SimpleNamespace(format=V.held(V.percent(1)), raw=[0.0729, 0.0511, 0.0957, 809],
                                  plain="7.3% (95% CI 5.1\u20139.6%)")
    reg, none = types.SimpleNamespace(values={"x.margin": value}), types.SimpleNamespace(values={})
    rows = {"after.t.gap": Row("5.3", "6.1", "after.t.gap", "e", "sealed", "points", "-1.04", "", "40", "-2.46",
                               "0.17", "bootstrap", "d", "s"),
            "after.t.read": Row("5.3", "6.2", "after.t.read", "e", "open", "count", "7", "7", "9", "", "", "", "d",
                                "s")}
    got = draw.words("{valc:x.margin} points ({vallow:x.margin} to {valhigh:x.margin}), n = {valn:x.margin}; "
                     "{aft:after.t.gap} ({aftlow:after.t.gap} to {afthigh:after.t.gap}); "
                     "{aftk:after.t.read} of {aftn:after.t.read}; {x.margin}", reg, after=rows)
    assert got == ("7.3 points (5.1 to 9.6), n = 809; \u22121.0 (\u22122.5 to 0.2); 7 of 9; "
                   "7.3% (95% CI 5.1\u20139.6%)")
    for bad, why in (("{aft:after.t.none}", "no row"), ("{aftlow:after.t.read}", "has no low"),
                     ("{valk:x.margin}", "no part k")):
        with pytest.raises(KeyError, match=why):
            draw.words(bad, reg, strict=False, after=rows)
    assert draw.words("{valc:x.unread} of it", none, strict=False) == draw.UNREAD + " of it"
    assert draw.words("{valc:x.unread} of it", none, bare="of it") == "of it"


def test_the_stored_after_table_is_read_by_name_for_a_figure_s_code():
    """`after.printed.numbers` and `panels.Sources.after`: a row's value, k, n and ends as numbers, from the stored
    table of the repository alone."""
    from idtrack_reproducibility.paper.after import printed as P
    from idtrack_reproducibility.paper.cli import ROOT

    rows = P.numbers(ROOT)
    assert len(rows) == len(P.stored(ROOT)) > 0
    some = next(iter(rows.values()))
    assert isinstance(some, P.Numbers) and some.unit in ("count", "percent", "points", "releases", "months", "share",
                                                          "text")
    panels = pytest.importorskip("idtrack_reproducibility.paper.figures.panels")
    src = panels.Sources.__new__(panels.Sources)
    src.repository, src.data, src.values, src._after = ROOT, None, {}, None
    name = next(iter(rows))
    assert src.after(name) == rows[name]
    with pytest.raises(KeyError, match="no row"):
        src.after("after.no.such")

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
    assert min(style.PRINT.values()) >= 6.5 and max(style.PRINT.values()) == style.PRINT["title"] == 8.0
    before = dict(style.SIZE), dict(style.LEAD)
    with style.printed():  # the sizes of print for the length of a block, and as they were after it
        assert style.SIZE == style.PRINT and style.LEAD == style.PRINT_LEAD
    assert (style.SIZE, style.LEAD) == before and style.printed(lambda: dict(style.SIZE))() == style.PRINT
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
        draw.knot(ax, kind, i, 1)
    with pytest.raises(ValueError):
        draw.knot(ax, "nothing", 0, 0)


def test_the_objects_draw_and_a_shelf_places_its_volumes():
    style = pytest.importorskip("idtrack_reproducibility.paper.figures.style")
    draw = pytest.importorskip("idtrack_reproducibility.paper.figures.draw")
    fig = style.figure(2.0)
    ax = fig.add_axes((0, 0, 1, 1))
    ax.set_xlim(0, style.WIDTH)
    ax.set_ylim(0, 2.0)
    years = {r: 2014 + (r - 74) // 3 for r in range(74, 84)}
    assemblies = {r: "one" if r < 76 else "two" for r in range(74, 84)}
    centre = draw.shelf(ax, 0.5, 4.5, 0.5, 74, 83, years, assemblies, raised={80: 0.07}, asked=83)
    assert [centre[r] for r in range(74, 84)] == sorted(centre[r] for r in range(74, 84))
    # the plate of a change of assembly stands between the last volume of one assembly and the first of the next
    assert centre[75] < centre[-76] < centre[76]
    assert centre[76] - centre[75] > centre[75] - centre[74]
    draw.volume(ax, 0.1, 0.1, 0.1, 0.4, "74")
    draw.page(ax, 0.6, 1.0, 1.0, 0.8)
    draw.join(ax, 1.6, 2.0, [1.6, 1.5, 1.4, 1.3], ["right", "lost", "another", "another"], [None, None, 3, 2])
    with pytest.raises(ValueError):
        draw.join(ax, 1.6, 2.0, [1.6], ["perhaps"])
    draw.entry(ax, 3.8, 1.0, 1.0, 0.8)
    ends = draw.gene_model(ax, 0.5, 2.5, 0.3, 150, 250, [(150, 170), (220, 250)], "-", (100, 300))
    assert ends == pytest.approx((1.0, 2.0))
    beads, tall = draw.molecules(ax, 0.5, 0.2, 2500, 100, columns=10)
    assert beads == 25 and tall > 0  # 25 beads: three rows
    for kind in draw.STATEMENTS:
        draw.statement(ax, kind, 3.0, 0.3)
        draw.statement(ax, kind, 3.4, 0.3, size=0.62)
    with pytest.raises(ValueError):
        draw.statement(ax, "hearsay", 0, 0)
    for kind in draw.VERDICTS:
        draw.verdict(ax, kind, 4.2, 0.3)
    with pytest.raises(ValueError):
        draw.verdict(ax, "maybe", 0, 0)
    assert draw.fills(fig, 0.1, 1.9, (("record", "a"), ("inferred", "b"), ("none", "c"), ("harm", "d"))) < 1.9


def test_a_history_is_a_ribbon_on_a_lane():
    style = pytest.importorskip("idtrack_reproducibility.paper.figures.style")
    draw = pytest.importorskip("idtrack_reproducibility.paper.figures.draw")
    fig = style.figure(1.0)
    ax = fig.add_axes((0, 0, 1, 1))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 2)
    draw.lane(ax, 0, 10, 1.5, joints=[3, 6], born=True, ended=True)
    draw.ribbon(ax, [2, 6], [1.5, 1.5], "record", "lead")
    draw.ribbon(ax, [2, 2], [1.5, 1.8], "inferred")
    draw.bend(ax, 6, 1.5, 8, 0.5)
    draw.hop(ax, 6, 0.5, 8, 1.0)
    draw.answer(ax, 10, 1.5, "a gene", "its id", other="its record elsewhere")
    draw.answer(ax, 10, 0.5, None)
    draw.numeral(ax, 4, 1.5, 3)
    with pytest.raises(ValueError):
        draw.ribbon(ax, [0, 1], [0, 0], "hearsay")
    # the record is a solid stroke of its hue; an inferred link is never one: its core is dashed
    blue = tuple(int(style.HISTORY[i:i + 2], 16) / 255 for i in (1, 3, 5))
    green = tuple(int(style.EXTERNAL[i:i + 2], 16) / 255 for i in (1, 3, 5))
    strokes = [q for q in ax.patches if q.get_facecolor()[3] == 0]
    solid = ("-", "solid")
    assert any(q.get_edgecolor()[:3] == pytest.approx(blue) and q.get_linestyle() in solid for q in strokes)
    cores = [q for q in strokes if q.get_edgecolor()[:3] == pytest.approx(green)]
    assert cores and all(q.get_linestyle() not in solid for q in cores)
    assert style.RIBBON["lead"] > style.RIBBON["path"] >= style.RIBBON["lane"]  # a ribbon covers its lane's bed


def test_a_stored_thread_is_a_lane_on_the_columns_of_a_shelf():
    """The columns of a shelf (a release's centre, half its pitch, a step, a volume's end), a gene id without its
    version, and a stored gene id's lane on the shelf's releases."""
    style = pytest.importorskip("idtrack_reproducibility.paper.figures.style")
    panels = pytest.importorskip("idtrack_reproducibility.paper.figures.panels")
    draw = pytest.importorskip("idtrack_reproducibility.paper.figures.draw")
    fig = style.figure(1.5)
    ax = fig.add_axes((0, 0, 1, 1))
    ax.set_xlim(0, style.WIDTH)
    ax.set_ylim(0, 1.5)
    years = {r: 2020 + (r - 100) // 4 for r in range(100, 111)}
    at = panels.Columns(draw.shelf(ax, 0.5, 4.5, 1.0, 100, 110, years, {r: "one" for r in years}))
    assert at(101) - at(100) == pytest.approx(2 * at.half) and at.end(110) == pytest.approx(at(110) + at.half)
    assert at.step(105) == pytest.approx((at(104) + at(105)) / 2) and at.plates == {}
    assert panels.base_id("ENSG00000000003.15") == "ENSG00000000003" and panels.base_id("Q9.1") == "Q9.1"
    lanes = {"ENSA": 0.8, "ENSB": 0.6, "ENSC": 0.4, "ENSD": 0.2}
    for gene, first, last in (("ENSA", 100, 110), ("ENSB", 100, 106), ("ENSC", 103, 110), ("ENSD", 100, 105)):
        panels.lane_of(ax, at, {"versions": [[gene + ".1", first, last]]}, lanes[gene], 100, 110)
    assert len(ax.patches) + len(ax.lines) > 0


def test_the_further_forms_draw():
    """A unit chart and small multiples on one release axis: one mark per unit and never a solid fill for an inferred
    link, the multiples on the same columns."""
    style = pytest.importorskip("idtrack_reproducibility.paper.figures.style")
    pytest.importorskip("idtrack")
    from idtrack_reproducibility.paper.figures import draw, panels

    fig = style.figure(3.0)
    ax = fig.add_axes((0, 0.5, 1, 0.5))
    ax.set_xlim(0, style.WIDTH)
    ax.set_ylim(0, 1.5)
    right, foot = draw.units(ax, 0.1, 0.4, ((5, "ink", "counted"), (2, "inferred", "inferred"), (13, "grey", "rest")),
                             columns=10, pitch=0.05)
    assert right == pytest.approx(0.6) and foot == pytest.approx(0.3)  # 20 units: two rows of ten
    squares = [q for q in ax.patches if hasattr(q, "get_width") and q.get_width() == pytest.approx(0.033) and
               q.get_height() == pytest.approx(0.033)]
    assert len(squares) == 20 + 3  # one mark per unit, and one in each line of the key
    green = tuple(int(style.EXTERNAL[i:i + 2], 16) / 255 for i in (1, 3, 5))
    assert not any(q.get_facecolor()[:3] == pytest.approx(green) for q in squares)  # inferred: never a solid fill
    with pytest.raises(ValueError):
        draw.units(ax, 0, 0, ((1, "mauve", "x"),))
    axes, scale = panels.multiples(fig, 0.3, 0.2, 1.2, (0.2, 0.2, 0.2), 100, 110, labels="none", years=False)
    assert len(axes) == 3 and all(a.get_xlim() == axes[0].get_xlim() for a in axes) and scale.x(110) == 10
    assert axes[0].get_position().y0 > axes[1].get_position().y0 > axes[2].get_position().y0


def test_the_shared_measures_and_marks_of_the_figures():
    """A text measured and broken to its room (a break already in it kept, no line wider than the room but a single
    word), the mark of a tie, and the break of an axis in points and in inches."""
    style = pytest.importorskip("idtrack_reproducibility.paper.figures.style")
    from idtrack_reproducibility.paper.figures import draw

    fig = style.figure(1.0)
    ax = fig.add_axes((0, 0, 1, 1))
    ax.set_xlim(0, style.WIDTH)
    ax.set_ylim(0, 1.0)
    text = "one call reads every identifier of a list at the release it was written\nand says why"
    wrapped = draw.wrap(fig, text, 1.0, "small")
    lines = wrapped.split("\n")
    assert len(lines) > 2 and lines[-1] == "and says why" and " ".join(lines[:-1]) == text.split("\n")[0]
    assert all(draw.measure(fig, line, "small") <= 1.0 for line in lines)
    assert draw.measure(fig, "a word", "small", vector=True) >= draw.measure(fig, "a word", "small")
    assert draw.measure(fig, "a word", style.SIZE["small"]) == draw.measure(fig, "a word", "small")
    drawn = ax.text(0.1, 0.5, "a word", fontsize=style.SIZE["small"])
    assert draw.text_width(drawn) == pytest.approx(draw.measure(fig, "a word", "small"))
    assert draw.wrap(fig, "unbreakable", 0.01, "small") == "unbreakable"
    before = len(ax.patches)
    draw.tied(ax, 0.2, 0.2, 0.05, 0.05)
    box, half = ax.patches[before:]
    assert box.get_facecolor()[:3] == pytest.approx((1.0, 1.0, 1.0)) and len(half.get_xy()) >= 3
    lines_before = len(ax.lines)
    draw.break_mark(ax, 1.0, 0.5)
    draw.break_mark(ax, 2.0, 0.5, rise=0.03)
    assert len(ax.lines) == lines_before + 4
    from types import SimpleNamespace

    from idtrack_reproducibility.paper.figures import panels
    held = SimpleNamespace(raw=[0.9, 0.85, 0.95, 40])
    src = SimpleNamespace(values=SimpleNamespace(values={"a.held": held, "a.count": SimpleNamespace(raw=12)}))
    src.raw = lambda key: panels.Sources.raw(src, key)
    assert panels.Sources.raw(src, "a.count") == 12 and panels.Sources.raw(src, "a.missing") is None
    assert panels.Sources.estimate(src, "a.held") == 0.9 and panels.Sources.estimate(src, "a.count") == 12


def test_a_tint_is_a_ground_that_prints_and_is_never_alone(tmp_path):
    """Every tint stands at the floor or more from white; a ground is drawn with what says the same; and in the
    figures two neighbouring grounds of the blue and the green tint (as close as their hues under tritanopia) each
    carry their words."""
    pytest.importorskip("idtrack")
    figures = pytest.importorskip("idtrack_reproducibility.paper.figures")
    import importlib

    from idtrack_reproducibility.paper.cli import ROOT
    from idtrack_reproducibility.paper.figures import draw, style

    assert all(style.from_paper(t) >= style.TINT_FLOOR for t in style.TINTS.values())
    assert style.from_paper(style.LANE) >= style.TINT_FLOOR and style.from_paper(style.SPINES[0]) >= 6
    for vision in ("deuteranopia", "protanopia"):  # without red and green, the tints still differ: in lightness
        light = {name: style.lightness(c, vision) for name, c in style.TINTS.items()}
        assert light["external"] < min(light["history"], light["event"], style.lightness(style.LANE, vision)) - 2
        assert light["handoff"] < light["history"] - 2
    assert style.ground("record") == style.TINTS["history"] and style.ground("inferred") == style.TINTS["external"]
    with pytest.raises(ValueError):
        style.ground("mauve")
    fig = style.figure(1.0)
    ax = fig.add_axes((0, 0, 1, 1))
    with pytest.raises(ValueError, match="never alone"):
        draw.tinted(ax, 0, 0, 1, 1, "record", "")
    tints = {tuple(round(int(c[i:i + 2], 16) / 255, 4) for i in (1, 3, 5)): name for name, c in style.TINTS.items()
             if name != "grey"}
    seen = 0
    for name, entry in figures.FIGURES.items():
        module = importlib.import_module(f"idtrack_reproducibility.paper.figures.{entry.module}")
        fig = module.draw(ROOT, None)
        grounds = []
        for ax in fig.axes:
            for q in ax.patches:
                colour = tuple(round(v, 4) for v in q.get_facecolor()[:3])
                if colour in tints and q.get_facecolor()[3] == 1 and q.get_hatch() is None:
                    gid = q.get_gid() or ""
                    assert gid.startswith("ground:") and gid.split(":", 2)[2], f"{name}: a tint without its words"
                    grounds.append((tints[colour], q.get_window_extent(), gid))
        seen += len(grounds)
        for kind, box, gid in grounds:  # a blue ground beside a green one: both say what they are, differently
            for other, box2, gid2 in grounds:
                if {kind, other} == {"history", "external"} and box.overlaps(box2.expanded(1.05, 1.05)):
                    assert gid.split(":", 2)[2] != gid2.split(":", 2)[2]
    assert seen > 10


def test_the_stored_cases_hold_what_the_illustrations_draw():
    cases = pytest.importorskip("idtrack_reproducibility.paper.cases")
    one = cases.load("fig1")
    assert one is not None and cases.load("fig9") is None
    assert set(one["made_with"]) == {"idtrack", "graph"} and len(one["made_with"]["graph"]["digest"]) == 64
    page = one["page"]
    assert len(page["rows"]) == page["window"]["rows"] == 8
    gene = [r for r in page["rows"] if r["gene"] == page["gene"]][0]
    assert gene["by_id"] == "right" and gene["by_name"] == "lost" and gene["older"]["name"] != gene["newer"]["name"]
    # a name that meets another gene names, in the other list, a gene of the page: the two rows cross
    crossed = {r["gene"]: r["name_goes_to"] for r in page["rows"] if r["by_name"] == "another"}
    assert crossed and all(crossed[other] == g for g, other in crossed.items())
    thread = one["threads"][page["gene"]]
    assert [name for name, _, _ in thread["names"]] == [gene["older"]["name"], gene["newer"]["name"]]
    # each list dates itself: no identifier is missing at the releases it is dated to, and some at every other
    for lst in page["lists"]:
        zero = [int(r) for r, n in lst["not_found"].items() if n == 0]
        assert zero == list(range(lst["low"], lst["high"] + 1)) and lst["read_at"] == lst["high"]
    # the whole lists: the counts add up
    whole = page["whole"]
    assert whole["shared_ids"] + whole["older_without_partner"] == page["lists"][0]["rows"]
    assert sum(whole["by_name"][k] for k in ("right", "lost", "another")) == page["lists"][0]["rows"]
    # what IDTrack reads of the older list is counted on its rows of the open half: those counts add up to that half
    half = whole["read_half"]
    assert half["half"] == "open" and 0 < half["rows"] <= half["of"] == page["lists"][0]["rows"]
    assert sum(whole["read_by_id"].values()) == half["rows"]
    read = whole["without_partner_read"]
    assert read["record"] + read["inferred"] + read["none"] <= read["rows"] <= whole["older_without_partner"]
    judged = whole["read_and_asked_at_the_newer_release"]
    assert judged["rows"] == half["rows"] == judged["own_id_in_the_newer_list"] + read["rows"]
    assert judged["own_id_in_the_newer_list"] <= whole["shared_ids"] and judged["not_judged"] == read["rows"]
    assert (judged["on_the_own_id"] + judged["on_another_row"] + judged["own_id_and_no_row"]
            == judged["own_id_in_the_newer_list"])
    # the groups of lanes: one gene under two names; one name on two genes; an inferred link; an end
    groups = {g["kind"]: g for g in one["groups"]}
    two_names = groups["two_names"]["reads"]
    assert len({r["gene"] for r in two_names}) == 1 and len({r["name"] for r in two_names}) == 2
    assert len({tuple(r["answer"]) for r in two_names}) == 1
    two_genes = groups["two_genes"]["reads"]
    assert len({r["name"] for r in two_genes}) == 1 and len({tuple(r["answer"]) for r in two_genes}) == 2
    assert any(W.step_reason(s["reason"]) == "shared_identifier_in" for r in groups["by_name"]["reads"] for s in r["steps"])
    assert all(W.status(r["status"]) == "unresolved" for r in groups["ends"]["reads"])
    # a lane that the illustration chose is of the open half; the instance's own gene is listed where it is not
    chosen = {r["gene"] for g in one["groups"][1:] for r in g["reads"]}
    assert all(one["threads"][g]["fold"] == "open" for g in chosen)
    assert set(one["sealed_shown"]) <= {page["gene"]}
    # an identifier of another database, of the open half, attached at earlier releases only, read to a gene
    cross = one["crossings"][0]
    assert cross["fold"] == "open" and not cross["in_a_table_of_the_release_asked"]
    assert cross["last_release"] < one["asked"] and cross["status"] == "converted"
    assert [s["to"][:4] for s in cross["steps"] if s["reason"] == "entry"] == ["ENSP", "ENST", "ENSG"]
    # the open record: the gene, a transcript and a protein of it, in Ensembl and in another database
    levels = one["record"]["levels"]
    assert [lv["level"] for lv in levels] == ["gene", "transcript", "protein"]
    assert all(lv["ensembl"] and lv["ids"] for lv in levels)
    two = cases.load("fig2")  # stored only where the recount's truth of its pair is (`write`)
    for case in (two["loci"]["cases"] if two else ()):
        assert sum(g["molecules"] for g in case["goes_to"]) == case["molecules"]
        assert all(v["right"] + v["another_gene"] <= case["molecules"] for v in case["routes"].values())
    st = cases.load("fig4")["statements"]
    assert st["old"].split(".")[0] == st["gene"] and st["keys"]["old"] == st["keys"]["new"]
    # every file says what it was made with and where each part was read; no machine path in what is stored
    for figure in cases.COLLECTORS:
        stored = cases.load(figure)
        if stored is None:
            assert figure == "fig2"
            continue
        assert stored["made_with"]["idtrack"] and not re.search(r"(?:^|[\s'\"(=:,])/[A-Za-z_]", str(stored))
    assert all(not f.startswith("/") for f in page["read_from"])
    with pytest.raises(ValueError, match="open half only"):
        cases._open("sealed", "a gene")


def _recount_pair(data, cases, label):
    """An invented truth folder of Figure 2's pair in a data root: each chosen gene of release a with 100 molecules,
    60 of them on itself at release b and 40 on another gene; every route answers the gene itself."""
    pd = pytest.importorskip("pandas")
    pytest.importorskip("pyarrow")
    spec = cases.FIG2
    genes = [g for _, g in spec["genes"]]
    other = "ENSG00000000003"
    for release in (spec["a"], spec["b"]):
        folder = data / "experiments" / "recount" / "genes" / spec["assembly"]
        folder.mkdir(parents=True, exist_ok=True)
        ids = genes + [other]
        pd.DataFrame({"gene_id": ids, "gene_version": 1, "gene_name": [f"N{k}" for k in range(len(ids))],
                      "gene_biotype": "protein_coding", "seqname": "1", "start": 100, "end": 900,
                      "strand": "+"}).to_parquet(folder / f"{release}.genes.parquet")
        pd.DataFrame({"gene_id": ids, "start": 100, "end": 900}).to_parquet(folder / f"{release}.exons.parquet")
        pd.DataFrame({"gene_id": ids, "transcript_id": [f"ENST{k:011d}" for k in range(len(ids))]}).to_parquet(
            folder / f"{release}.tx.parquet")
    truth = data / "experiments" / "recount" / "truth" / spec["library"] / spec["rule"] / f"{spec['a']}_{spec['b']}"
    truth.mkdir(parents=True)
    pd.DataFrame({"a_gene": genes * 2, "b": genes + [other] * 3, "molecules": [60] * 3 + [40] * 3}).to_parquet(
        truth / "table.parquet")
    pd.DataFrame({"a_gene": genes, "fold": "open", "molecules": 100, "cell_fraction": 0.5}).to_csv(
        truth / "classes.tsv", sep="\t", index=False)
    for route in cases.ROUTES:
        name = f"genes_{route}_{label}.tsv" if route == "idtrack" else f"genes_{route}.tsv"
        pd.DataFrame({"a_gene": genes, "answers": genes, "right": 60, "another_gene": 40,
                      "gene_verdict": "right"}).to_csv(truth / name, sep="\t", index=False)
    return truth


def test_the_loci_of_figure_2_are_read_from_the_truth_of_its_pair(tmp_path, monkeypatch):
    """Figure 2's loci are read from the recount's truth folder of the pair its panels read (release 93 and the target
    release), IDTrack's verdicts from its genes table under the label of its version; where the data root does not
    hold that folder they are awaited, and `paper cases` removes a stored file instead of keeping stale cases."""
    import sys
    import types

    cases = pytest.importorskip("idtrack_reproducibility.paper.cases")
    from idtrack_reproducibility.paper import sources
    from idtrack_reproducibility.target import TARGET

    data = tmp_path / "data"
    assert (cases.FIG2["a"], cases.FIG2["b"]) == (93, TARGET)
    with pytest.raises(sources.Awaited, match=f"93_{TARGET}"):
        cases._loci(data)
    label = sources.LABEL
    truth = _recount_pair(data, cases, label)
    loci = cases._loci(data)
    assert (loci["a"], loci["b"]) == (93, TARGET) and len(loci["cases"]) == 3
    for case in loci["cases"]:
        assert sum(g["molecules"] for g in case["goes_to"]) == case["molecules"] == 100
        assert all(v["right"] + v["another_gene"] <= case["molecules"] for v in case["routes"].values())
        assert set(case["routes"]) == set(cases.ROUTES)
    rel = truth.relative_to(data).as_posix()
    assert f"{rel}/genes_idtrack_{label}.tsv" in loci["read_from"] and f"{rel}/table.parquet" in loci["read_from"]
    (truth / f"genes_idtrack_{label}.tsv").unlink()  # the answers of another version of IDTrack are not read
    with pytest.raises(sources.Awaited):
        cases._loci(data)
    # `write`: a figure whose tables are awaited has no stored file, and one stored before is removed
    stored = tmp_path / "cases_fig2.json"
    stored.write_text("{}")
    monkeypatch.setattr(cases, "file", lambda figure: tmp_path / f"cases_{figure}.json")
    described = types.SimpleNamespace(organism="homo_sapiens", releases=[93, TARGET], content_digest="0" * 64)
    api = types.SimpleNamespace(describe=lambda: described)
    monkeypatch.setitem(sys.modules, "idtrack", types.SimpleNamespace(
        __version__="0", API=types.SimpleNamespace(load=lambda path: api)))
    said = []
    assert cases.write(data, tmp_path / "graph.npz", ("fig2",), log=said.append) == []
    assert not stored.exists() and said and said[0].startswith("awaiting\tfig2")


def test_the_numbers_inside_an_illustration_are_registered():
    """The overview prints its counts from the registry, which reads them from the stored cases."""
    numbers = pytest.importorskip("idtrack_reproducibility.paper.numbers")
    cases = pytest.importorskip("idtrack_reproducibility.paper.cases")
    from idtrack_reproducibility.paper.cli import ROOT

    reg = numbers.registry(ROOT, None).values
    whole = cases.load("fig1")["page"]["whole"]
    assert reg["fig1.a.whole.by_id"].raw == whole["shared_ids"]
    assert reg["fig1.a.whole.by_name"].raw == whole["by_name"]["right"]
    assert reg["fig1.a.window.by_name"].raw == 3 and reg["fig1.a.window.rows"].raw == 8
    assert (reg["fig1.a.join.own"].raw + reg["fig1.a.join.another"].raw + reg["fig1.a.join.not_judged"].raw
            <= reg["fig1.a.read.rows"].raw <= reg["survey.instance_rows"].raw)
    assert reg["fig1.a.join.not_judged"].raw == reg["fig1.a.join.meet"].raw
    assert reg["fig1.a.read.record"].raw + reg["fig1.a.read.inferred"].raw == reg["fig1.a.read.gene"].raw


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
        sources.locate("results/g/v0.2.0/all/by_distance.tsv", repository, data)


def test_a_sealed_twin_is_read_from_the_repository_once_opened_and_awaited_before(tmp_path):
    """A file declared sealed is named by its path once the fold is opened and read from the repository alone, never
    from the data root: a reader of both halves (here IDTrack's dating of the survey's pilot lists) reads the published
    half alone before the opening, and adds the held-out series' lists of the twin once the twin is there."""
    from idtrack_reproducibility.paper import sources

    repository, data = tmp_path / "repository", tmp_path / "data"
    records = sources.PREFIX + "survey/records/"
    twin = sources.SEALED_PREFIX + "survey/records/series_datings_mus_musculus_sealed.jsonl"
    stored = data / "experiments" / "survey" / "records"
    stored.mkdir(parents=True)
    (stored / "series_datings_mus_musculus.jsonl").write_text('{"series": "open", "list": "a"}\n')
    (stored / "series_datings_mus_musculus_sealed.jsonl").write_text('{"series": "held", "list": "b"}\n')

    def both_halves():
        rows = sources.jsonl(records + "series_datings_mus_musculus.jsonl", repository, data)
        try:
            rows += sources.jsonl(twin, repository, data)
        except sources.Awaited:
            pass
        return [r["series"] for r in rows]

    with pytest.raises(sources.Awaited):  # the twin in the data root is never read before the opening
        sources.locate(twin, repository, data)
    assert both_halves() == ["open"]
    (repository / twin).parent.mkdir(parents=True)
    (repository / twin).write_text('{"series": "held", "list": "b"}\n')
    assert sources.locate(twin, repository, data) == ("repository", twin)
    assert both_halves() == ["open", "held"]
    with pytest.raises(ValueError, match="names no sealed file"):
        sources.locate("results/experiments/sealed/survey", repository, data)
    # the files read under the sealed prefix are tables the opening publishes, never records kept in the data root
    # (`SEALED_RECORDS`)
    from idtrack_reproducibility.experiments.survey import steps as survey
    from idtrack_reproducibility.paper import stated
    for organism in survey.DATED:
        rel = f"records/series_datings_{organism}_sealed.jsonl"
        assert rel in survey.SEALED and not stated.is_record("survey", rel)


def test_a_label_and_an_undeclared_table():
    from idtrack_reproducibility.paper import sources

    assert sources.declared("portal", f"scored_{sources.LABEL}/policies.tsv") == "publish"
    assert sources.declared("survey", "records/series_datings_mus_musculus.jsonl") == "publish"
    assert sources.declared("survey", "records/datings_mus_musculus.jsonl") is None
    assert sources.declared("survey", "records/readings.jsonl") is None
    # a file of costs an experiment measures is read as its headline tables are (`COSTS`)
    assert sources.declared("recount", "tables/0.2.0/costs.tsv") == "publish"
    assert sources.declared("recount", "undated_call/0.2.0.tsv") == "publish"
    # `{label}` is the label of the version of IDTrack the paper states, for every experiment
    with pytest.raises(ValueError, match=f"does not declare {sources.LABEL}/x.tsv"):
        sources.locate("results/experiments/survey/{label}/x.tsv", ".", None)


def test_a_filter_takes_any_of_several_values(repo):
    reg = V.Registry(repo)
    reg.tsv("x.two", "results/t.tsv", V.count(), column="n", where={"subject": ["s", "t"], "distance": "0-0"},
            reduce="sum")
    assert reg["x.two"].raw == 1173 + 1721 + 10 and reg["x.two"].source.path["where"]["subject"] == ["s", "t"]


# ---- the forms of a panel ----------------------------------------------------------------------------------------


def test_words_print_a_registered_number_and_the_sentence_without_an_awaited_one(repo):
    draw = pytest.importorskip("idtrack_reproducibility.paper.figures.draw")
    reg = V.Registry(repo)
    reg.tsv("x.one", "results/t.tsv", V.count(), column="n", where={"subject": "s", "organism": "pig",
                                                                   "distance": "31+"})
    assert draw.words("{x.one} lines", reg) == "8,500 lines"
    # a number whose table is awaited is never a blank: the title is its sentence without the number
    assert draw.words("{x.one} of {x.awaited.n} lines", reg, bare="some of the lines") == "some of the lines"
    assert draw.words("{x.one} of {x.awaited.n} lines", reg, bare="{x.one} lines") == "8,500 lines"
    with pytest.raises(KeyError):
        draw.words("{x.one} of {x.awaited.n} lines", reg)
    assert draw.words("no key {here}", reg) == "no key {here}"
    assert draw.percent(0.9873, 2) == "98.73%" and draw.percent(0.9999) == "99%"


def test_rows_draw_a_bar_its_harm_and_its_columns():
    style = pytest.importorskip("idtrack_reproducibility.paper.figures.style")
    draw = pytest.importorskip("idtrack_reproducibility.paper.figures.draw")
    fig = style.figure(1.5)
    ax = fig.add_axes((0.4, 0.2, 0.3, 0.7))
    items = [draw.Row("the usual route", "usual", 0.4, 0.05, dated=False, reading="today", head="a group"),
             draw.Row("the record, walked", "careful", 0.7, 0.1, dated=True, rests="record",
                      statements=("record", "content")),
             draw.Row("IDTrack", "idtrack", 0.8, 0.1, low=0.7, high=0.9, dated=True, band=True, bold=True,
                      parts=((0.6, "record"), (0.2, "inferred"))),
             draw.Row("awaited", None, None, text="awaiting")]
    ys = draw.rows(ax, items, limits=(0, 1), ticks=(0, 1))
    assert len(ys) == 4 and ys[0] > ys[1] > ys[2] > ys[3]
    # a bar's fill is what its answers rest on, whichever route gave them: the record's hue for both routes that
    # walk it, a hatched part for the inferred link, the route's grey for a route that reads no history
    rgb = lambda c: tuple(int(c[i:i + 2], 16) / 255 for i in (1, 3, 5))  # noqa: E731
    bars = [q for q in ax.patches if hasattr(q, "get_height") and q.get_height() == pytest.approx(0.4)]
    blue = sorted(q.get_width() for q in bars if q.get_facecolor()[:3] == pytest.approx(rgb(style.HISTORY)))
    assert blue == pytest.approx([0.6, 0.7])
    assert [q.get_width() for q in bars if q.get_hatch()] == pytest.approx([0.2])
    assert [q.get_width() for q in bars if q.get_facecolor()[:3] == pytest.approx(rgb(style.MUTED))] == \
        pytest.approx([0.4])
    assert sum(q.get_facecolor()[:3] == pytest.approx(rgb(style.LANE)) for q in bars) == 3  # each bar on its track
    with pytest.raises(ValueError):
        draw.rows(fig.add_axes((0.8, 0.8, 0.1, 0.1)), [draw.Row("x", "usual", 0.5, rests="hearsay")])
    harm = [p for p in ax.patches if p.get_facecolor()[:3] == pytest.approx(
        tuple(int(style.HARM[i:i + 2], 16) / 255 for i in (1, 3, 5)))]
    assert sorted(p.get_width() for p in harm) == pytest.approx([0.05, 0.1, 0.1])  # under each bar, on its scale
    texts = {t.get_text() for t in ax.texts}
    assert {"40%", "80%", "5%", "10%", "awaiting", "right", "another gene", "a group"} <= texts
    zoomed = fig.add_axes((0.4, 0.05, 0.3, 0.1))
    draw.rows(zoomed, items[:2], limits=(0.3, 1), zero=False)
    with pytest.raises(ValueError):
        draw.when(ax, "yesterday", 0, 0)
    assert len(set(map(id, style.MARKS.values()))) == len(style.MARKS) and style.from_paper(style.BAND) >= 8


def test_every_figure_draws_without_its_data(tmp_path, monkeypatch):
    """Without the data root every unpublished table is awaited: each figure still draws, at its size, with its
    panels' frames lettered exactly as it declares (none for a figure of one panel), nothing under the smallest
    type, and a main figure that awaits a table says so in the frame of its panel (a figure that reads only the
    repository's tables draws whole)."""
    pytest.importorskip("idtrack")
    figures = pytest.importorskip("idtrack_reproducibility.paper.figures")
    pymupdf = pytest.importorskip("pymupdf")
    from idtrack_reproducibility.paper import sources
    from idtrack_reproducibility.paper.cli import ROOT
    from idtrack_reproducibility.paper.figures import style

    awaited: list[str] = []
    full = sources._full

    def counted(path, repository, data):
        try:
            return full(path, repository, data)
        except sources.Awaited:
            awaited.append(path)
            raise

    monkeypatch.setattr(sources, "_full", counted)

    assert [n for n, f in figures.FIGURES.items() if f.kind == "main"] == [
        "fig1_idea", "fig2_dates", "fig3_joins", "fig4_names", "fig5_across", "fig6_evidence", "fig7_use", "fig8_every"]
    assert all(f.panels >= 2 for f in figures.FIGURES.values() if f.kind == "main")
    for name, entry in figures.FIGURES.items():
        awaited.clear()
        pdf = figures.render(name, tmp_path, ROOT, None)
        if getattr(importlib.import_module(f"idtrack_reproducibility.paper.figures.{entry.module}"), "STUB", False):
            stub = pymupdf.open(pdf)[0]  # registered, not drawn yet: an empty sheet of its planned height
            assert stub.rect.width / 72 == pytest.approx(style.WIDTH, abs=0.01)
            assert stub.rect.height / 72 <= style.HEIGHT[entry.kind] + 0.01 and name in stub.get_text()
            continue
        page = pymupdf.open(pdf)[0]
        assert page.rect.width / 72 == pytest.approx(style.WIDTH, abs=0.01)
        assert page.rect.height / 72 <= style.HEIGHT[entry.kind] + 0.01
        spans = [s for b in page.get_text("dict")["blocks"] for line in b.get("lines", []) for s in line["spans"]
                 if s["text"].strip()]
        assert min(s["size"] for s in spans) >= style.SMALLEST - 0.05
        letters = [s["text"].strip() for s in spans if s["size"] >= 7.9 and len(s["text"].strip()) == 1]
        assert letters == list("abcdefghijklmnopqrstuvwxyz"[:entry.panels]), name
        if entry.kind == "main" and awaited:
            assert any("awaiting" in s["text"] for s in spans), name
        assert not any("___" in s["text"] for s in spans)  # a headline is never drawn with a blank


def test_every_figure_draws_from_a_data_root_that_lacks_its_tables(tmp_path):
    """With a data root given, a number is strict: a sentence whose table is absent is drawn without it (its `bare`
    form), never an error, so that `paper all` ends on a data root that lacks tables."""
    pytest.importorskip("idtrack")
    figures = pytest.importorskip("idtrack_reproducibility.paper.figures")
    from idtrack_reproducibility.paper.cli import ROOT

    data = tmp_path / "data"
    (data / "experiments").mkdir(parents=True)
    for name in figures.FIGURES:
        assert figures.render(name, tmp_path, ROOT, data).exists()


def test_the_sheet_of_the_tools_prints_only_rows_of_the_after_table_and_counts_of_its_tables(tmp_path, monkeypatch):
    """Extended Data Fig. 9 (`ed9_tools`) on G's published tables: its comparisons are part 5.17's, its medians of
    the differences on names and other databases' identifiers are that part's, the 15 tools are its subjects but an
    endpoint, the share a tool serves is (lines - not_supported) / lines (the column lines counts no withdrawn
    line), the reading's groups of a tool fill its bar; every number the sheet prints is a row of the table of
    analyses made after the opening, a constant of the design or a count of the tables, and it never says accuracy.
    The figure reads no stated number, so it draws on an empty registry."""
    pytest.importorskip("idtrack")
    figures = pytest.importorskip("idtrack_reproducibility.paper.figures")
    pymupdf = pytest.importorskip("pymupdf")
    import csv as _csv
    import statistics

    from idtrack_reproducibility.families.g import sets
    from idtrack_reproducibility.paper import numbers
    from idtrack_reproducibility.paper import supplementary as SU
    from idtrack_reproducibility.paper.after.printed import stored
    from idtrack_reproducibility.paper.cli import ROOT
    from idtrack_reproducibility.paper.figures import draw
    from idtrack_reproducibility.paper.figures import ed9_tools as E

    after = stored(ROOT)
    rows = E.comparisons(ROOT)
    assert len(rows) == int(after["after.g.comparisons.behind"].n)
    for task in E.NAMES_IDS:
        diffs = [100 * (float(r["idtrack_rate_answer"]) - float(r["rate_all"])) for r in rows if r["task"] == task]
        assert statistics.median(diffs) == pytest.approx(float(after[f"after.g.task_{task}.points_median"].value))
    names = [E.name(s) for s, _ in E.subjects(ROOT)]
    assert len(E.tools(names)) == 15 and "Ensembl REST lookup/symbol" not in E.tools(names)
    with open(ROOT / SU.TOOLS, newline="") as fh:
        table = [r for r in _csv.DictReader(fh, delimiter="\t") if r["form"] == "best"]
    for r in table:  # the lines a tool cannot pose, those posed and those not answered make up the column lines
        assert int(r["not_supported"]) + int(r["posed"]) + int(r["not_answered"]) == int(r["lines"])
    shares = E.shares_asked(ROOT)
    assert all(0.0 <= v <= 1.0 for v in shares.values()) and shares[("ensembl_rest", "a")] == 1.0
    with open(ROOT / SU.READING, newline="") as fh:
        for r in _csv.DictReader(fh, delimiter="\t"):
            if int(r["tool_wrong_sampled"]):
                assert sum(float(r[g] or 0) for g in SU.READING_GROUPS) == pytest.approx(1.0, abs=0.002)

    monkeypatch.setattr(numbers, "registry", lambda repository, data: types.SimpleNamespace(values={}))
    page = pymupdf.open(figures.render("ed9_tools", tmp_path, ROOT, None))[0]
    text = " ".join(s["text"] for b in page.get_text("dict")["blocks"] for line in b.get("lines", [])
                    for s in line["spans"])
    assert "accura" not in text.lower() and "correct" not in text.lower()

    def part(which: str, name: str) -> str | None:
        try:
            return draw.words("{" + which + ":" + name + "}", {}, after=after)
        except KeyError:  # a part the row does not hold
            return None

    printed = {t for name in after if name.startswith("after.g.") for which in ("aft", "aftk", "aftn")
               if (t := part(which, name))}
    by_tier = [len(E.tools([E.name(s) for s, k in E.subjects(ROOT) if k == t])) for t, _ in E.TIERS]
    counts = {draw.count(n) for n in [*by_tier, sum(by_tier)] + [sum(r["task"] == t for r in rows) for t in E.TASKS]}
    design = {draw.count(sets.N_WEB), draw.count(sets.N_LOCAL), str(sets.TARGET)}
    ticks = {"0", "25", "50", "75", "100", "100%"}
    in_names = {d for n in names for d in re.findall(r"\d+", n)}  # EnsDb 113
    found = set(re.findall(r"\d(?:[\d,]*\d)?(?:\.\d+)?%?", text))  # a comma between digits only
    assert found and found <= printed | counts | design | ticks | in_names, sorted(found - printed - counts - design)


def test_a_field_a_stored_file_does_not_hold_yet_is_awaited(tmp_path):
    """A stored summary written before a field was (the age from a band's newest release) registers nothing for it,
    so the figure prints the sentence without the number; once the field is there, it is read. The repository is one
    of its own, which has not published the summary: it is read from the data root."""
    from idtrack_reproducibility.paper import numbers
    ROOT = tmp_path / "repository"
    ROOT.mkdir()
    records = tmp_path / "experiments" / "survey" / "records"
    records.mkdir(parents=True)
    age = ["dating", "age_months", "from_newest", "ids_one_per_series", "p50"]
    stored = records / "summary_dating.json"
    stored.write_text(json.dumps({"dating": {"age_months": {"ids_one_per_series": {"p50": 58}}}}))
    d = numbers.Declare()
    d.json("t.age.median", numbers.SURVEY_DATING, V.count(), "both", "instrument", *age)
    reg = V.Registry(ROOT, tmp_path)
    assert numbers.register(reg, d.stated[0]) is None and "t.age.median" not in reg.values
    stored.write_text(json.dumps({"dating": {"age_months": {"from_newest": {"ids_one_per_series": {"p50": 56}}}}}))
    reg = V.Registry(ROOT, tmp_path)
    numbers.register(reg, d.stated[0])
    assert reg["t.age.median"].raw == 56


def test_a_published_table_is_read_only_where_the_version_the_paper_states_made_it(tmp_path):
    """The paper states one version of IDTrack (`sources.LABEL`): `{label}` is its label, and a published table that
    another version made (its row of provenance.tsv names another label) is read as not published, from the data root
    where the run of the paper's version wrote it; a table whose unit asks no answer of IDTrack is read as published."""
    from idtrack_reproducibility.paper import sources
    label = sources.LABEL
    published = tmp_path / "results" / "experiments" / "vocabularies" / "derived" / "scores"
    published.mkdir(parents=True)
    for name in ("table.tsv", "coverage.tsv", "fates.tsv"):
        (published / name).write_text("a\n1\n")
    (tmp_path / "results" / "experiments" / "provenance.tsv").write_text(
        "file\tsha256\texperiment\tunit\tsource\tsource_sha256\tstamp\tmade\tidtrack\n"
        "results/experiments/vocabularies/derived/scores/table.tsv\tx\tvocabularies\tu\ts\tx\tx\tt\t0.0.1\n"
        f"results/experiments/vocabularies/derived/scores/coverage.tsv\tx\tvocabularies\tu\ts\tx\tx\tt\t{label}\n"
        "results/experiments/vocabularies/derived/scores/fates.tsv\tx\tvocabularies\tu\ts\tx\tx\tt\t\n")
    assert sources.made_by("results/experiments/vocabularies/derived/scores/table.tsv", tmp_path) == "0.0.1"
    for name in ("coverage.tsv", "fates.tsv"):
        assert sources.locate(f"results/experiments/vocabularies/derived/scores/{name}", tmp_path) == (
            "repository", f"results/experiments/vocabularies/derived/scores/{name}")
    with pytest.raises(sources.Awaited):
        sources.locate("results/experiments/vocabularies/derived/scores/table.tsv", tmp_path)
    data = tmp_path / "data"
    stored = data / "experiments" / "vocabularies" / "derived" / "scores"
    stored.mkdir(parents=True)
    (stored / "table.tsv").write_text("a\n2\n")
    assert sources.locate("results/experiments/vocabularies/derived/scores/table.tsv", tmp_path, data) == (
        "data", "experiments/vocabularies/derived/scores/table.tsv")
    portal = data / "experiments" / "portal" / f"scored_{label}"
    portal.mkdir(parents=True)
    (portal / "policies.tsv").write_text("a\n1\n")
    assert sources.locate("results/experiments/portal/scored_{label}/policies.tsv", tmp_path, data) == (
        "data", f"experiments/portal/scored_{label}/policies.tsv")


# ---- the list of stated numbers ----------------------------------------------------------------------------------


def test_a_path_compares_reduces_combines_and_reads_another_row(tmp_path):
    """The grammar of a path into a table (`values.Source`): comparisons of a number and `not`, the median and the
    distinct values, columns combined (in each row before a reduction), the same path read in another row, a factor, a
    count read beside, one bound of an interval stored in one cell and an interval turned around; a filter that selects
    no row is a row not yet held (`values.NoRow`)."""
    t = tmp_path / "t.tsv"
    t.write_text("route\tfold\tk\tn\tshare\tyears\tci\n"
                 "a\topen\t3\t4\t0.75\t2\t0.3-0.95\n"
                 "a\tboth\t7\t10\t0.7\t7\t0.4-0.89\n"
                 "b\topen\t1\t4\t0.25\t9\t0.05-0.7\n")
    rs = V.read_source
    assert rs(t, {"where": {"years": {"at_least": 6}}, "column": "k", "reduce": "count"}) == 2
    assert rs(t, {"where": {"route": {"not": "b"}}, "column": "k", "reduce": "sum"}) == 10
    assert rs(t, {"where": {"years": {"above": 2, "below": 9}}, "column": "k"}) == 7
    assert rs(t, {"where": {}, "column": "years", "reduce": "median"}) == 7
    assert rs(t, {"where": {}, "column": "route", "reduce": "distinct"}) == 2
    assert rs(t, {"where": {"route": "a", "fold": "open"}, "column": ["k", "n"], "combine": "ratio"}) == 0.75
    assert rs(t, {"where": {"route": "a", "fold": "open"}, "column": ["n", "k"], "combine": "difference"}) == 1
    assert rs(t, {"where": {"route": "a", "fold": "open"}, "column": ["k", "n"], "combine": "rest"}) == 0.25
    assert rs(t, {"where": {"route": "a", "fold": "open"}, "column": "share",
                  "other": {"where": {"route": "b"}, "combine": "difference"}}) == 0.5
    assert rs(t, {"where": {"route": "b", "fold": "open"}, "column": "share", "scale": -1}) == -0.25
    assert rs(t, {"where": {"route": "a", "fold": "open"}, "column": ["share", "k"],
                  "beside": {"where": {"fold": "both"}, "column": ["k", "n"]}}) == [0.75, 3, 7, 10]
    bounds = {"where": {"route": "a", "fold": "open"}, "column": ["share", "ci:low", "ci:high"]}
    assert rs(t, bounds) == [0.75, 0.3, 0.95]
    assert rs(t, {"where": {"fold": "open"}, "column": "ci:high", "reduce": "max"}) == 0.95
    pair = tmp_path / "p.tsv"
    pair.write_text("d\td_ci\n0.01\t(-0.012, 0.031)\n")
    assert rs(pair, {"where": {}, "column": ["d", "d_ci:low", "d_ci:high"]}) == [0.01, -0.012, 0.031]
    by_row = {"where": {"fold": "open"}, "column": ["k", "n"], "combine": "ratio", "per_row": True}
    assert rs(t, {**by_row, "reduce": "range"}) == [0.25, 0.75]
    assert rs(t, {"where": {"route": "a", "fold": "open"}, "column": ["share", "ci:low", "ci:high"],
                  "turned": True}) == [-0.75, -0.95, -0.3]
    with pytest.raises(ValueError, match="not an interval"):
        rs(t, {"where": {"route": "a", "fold": "open"}, "column": "share:low"})
    with pytest.raises(V.NoRow):
        rs(t, {"where": {"route": "c"}, "column": "k"})
    with pytest.raises(ValueError, match="no comparison"):
        rs(t, {"where": {"years": {"over": 1}}, "column": "k"})
    j = tmp_path / "j.json"
    j.write_text(json.dumps({"cases": [{"series": "GSE1", "n": 4}, {"series": "GSE2", "n": 9}]}))
    assert rs(j, ["cases", {"series": "GSE2"}, "n"]) == 9
    assert rs(j, ["cases", "#"]) == 2
    assert rs(j, [["cases", 0, "n"], ["cases", 1, "n"]]) == [4, 9]
    with pytest.raises(ValueError, match="0 elements"):
        rs(j, ["cases", {"series": "GSE3"}, "n"])
    m = tmp_path / "m.py"
    m.write_text('"""A module."""\nMARGIN = {"points": 2, "rows": ("a", "b")}\n')
    assert rs(m, ["MARGIN", "points"]) == 2 and rs(m, ["MARGIN", "rows", "#"]) == 2


def test_a_held_number_follows_the_small_rule_and_a_word_its_number():
    """Under 30 judged units of the held-out half a share is printed as "k of n" with both halves beside it, and a
    difference or a share in words is not printed at all; from 30 on, the estimate with its interval."""
    held = V.held(V.percent(1))
    assert held([0.5, 0.4, 0.6, 30, 15, 30, 40, 70]).tex == "50.0\\% (95\\% CI 40.0--60.0\\%)"
    assert held([0.5, 0.2, 0.8, 12, 6, 12, 20, 30]).plain == "6 of 12 (both halves: 20 of 30)"
    assert held([0.02, -0.01, 0.05, 40]).tex == "2.0\\% (95\\% CI $-$1.0--5.0\\%)"
    with pytest.raises(ValueError, match="not stated on so few"):
        held([0.02, -0.01, 0.05, 12])
    assert V.Format.from_spec(held.spec()) == held
    assert V.word("reciprocal")(0.2).tex == "five"
    assert V.word(scale=1 / 12, bound="at_least")(47).tex == "three"
    assert V.word("complement", 100)(0.06).tex == "94"
    assert V.word("reciprocal")([0.25, 31]).tex == "four"
    with pytest.raises(ValueError, match="no rate is put in words"):
        V.word("reciprocal")([0.25, 12])
    assert V.Format.from_spec(V.word("complement", 100).spec()) == V.word("complement", 100)
    # a range in words, rounded outwards; a complement turns its ends around
    assert V.span(V.word("", 10))([0.62, 0.88]).plain == "six to nine"
    assert V.span(V.word("complement", 10))([0.12, 0.38]).plain == "six to nine"
    assert V.span(V.word("", 10))([0.7, 0.7]).plain == "seven"


def _stated(key, file, kind, half, *, where=None, column="right_share", fmt=None, judged="", paired=()):
    from idtrack_reproducibility.paper import stated as S
    return S.Stated(key, file, {"where": where or {}, "column": column}, fmt or V.percent(1), half, kind,
                    tuple(paired), judged)


RATES = "results/experiments/uc_gwas/scores/{label}/rates.tsv"
RATES_SEALED = "results/experiments/sealed/uc_gwas/scores/{label}/rates_sealed.tsv"


def test_the_rule_decides_what_a_declaration_may_say():
    """One rule for every key (`stated.problems`): a number of a file written by a step that reads IDTrack's
    answers is an accuracy of IDTrack read from the sealed file unless its kind allows another half; its filter
    selects the half it declares; a rate of the sealed half names its judged units and is printed by the small rule;
    a case is never a rate; a comparison is drawn on the same units."""
    from idtrack_reproducibility.paper import stated as S

    held = V.held(V.percent(1))
    good = [
        _stated("a.idtrack", RATES_SEALED, "accuracy", "sealed", where={"scope": "sealed", "route": "idtrack_date"},
                column=["right_1mb_share", "lo", "hi", "units"], fmt=held, judged="units", paired=("a.committee",)),
        _stated("a.committee", RATES, "comparator", "sealed", where={"scope": "sealed", "route": "committee"},
                column=["right_1mb_share", "lo", "hi", "units"], fmt=held, judged="units", paired=("a.idtrack",)),
        _stated("a.alone", RATES, "alone", "both", where={"scope": "both", "route": "committee"}),
        _stated("a.units", "results/experiments/uc_gwas/tables/units_counts.tsv", "no_idtrack", "both",
                column="n", fmt=V.count()),
        _stated("a.dating", "results/experiments/crossmodal/scores/{label}/dating.tsv", "instrument", "both",
                column="tables", fmt=V.count()),
        _stated("a.case", RATES, "case", "open", where={"scope": "open", "route": "committee"}, column="units",
                fmt=V.count()),
        # the stricter row of the sealed half is the sealed half; a scope that is no half selects none
        _stated("a.strict", RATES_SEALED, "accuracy", "sealed", where={"scope": "sealed_strict"},
                column=["right_1mb_share", "lo", "hi", "units"], fmt=held, judged="units"),
        _stated("a.within", RATES, "no_idtrack", "both", where={"scope": "within", "route": "committee"},
                column="units", fmt=V.count()),
    ]
    assert S.problems(good) == []
    bad = {
        "b.on_published": (_stated("b.on_published", RATES, "accuracy", "sealed",
                                   where={"scope": "sealed", "route": "idtrack_date"}, fmt=held, judged="units"),
                           "reads the file its experiment declares sealed"),
        "b.open_accuracy": (_stated("b.open_accuracy", RATES_SEALED, "accuracy", "open",
                                    where={"scope": "open"}, fmt=held, judged="units"), "reads sealed, not open"),
        "b.wrong_filter": (_stated("b.wrong_filter", RATES_SEALED, "accuracy", "sealed",
                                   where={"scope": "both"}, fmt=held, judged="units"), "not the half it declares"),
        "b.no_judged": (_stated("b.no_judged", RATES_SEALED, "accuracy", "sealed", where={"scope": "sealed"},
                                fmt=held), "names the column of its judged units"),
        "b.bare_rate": (_stated("b.bare_rate", RATES_SEALED, "accuracy", "sealed", where={"scope": "sealed"},
                                judged="units"), "printed by the small rule"),
        "b.case_rate": (_stated("b.case_rate", RATES, "case", "open", where={"scope": "open"}),
                        "is a count, never a rate"),
        "b.no_half": (_stated("b.no_half", RATES_SEALED, "accuracy", "sealed", fmt=held, judged="units"),
                      "names its half in its filter"),
        "b.unpaired": (_stated("b.unpaired", RATES, "comparator", "sealed", where={"scope": "sealed"}, fmt=held,
                               judged="units"), "names the keys it is compared with"),
        "b.other_units": (_stated("b.other_units", RATES, "comparator", "sealed", where={"scope": "sealed"},
                                  fmt=held, judged="units", paired=("a.dating",)), "the same units"),
        "b.instrument": (_stated("b.instrument", RATES, "instrument", "both", where={"scope": "both"}),
                         "declares an instrument's measure"),
        "b.independent": (_stated("b.independent", "results/experiments/uc_gwas/tables/units_counts.tsv",
                                  "accuracy", "sealed", fmt=V.count()), "reads the file its experiment declares"),
        "b.undeclared": (_stated("b.undeclared", "results/experiments/uc_gwas/nothing.tsv", "no_idtrack", "both",
                                 fmt=V.count()), "declares that it writes"),
        "b.no_kind": (_stated("b.no_kind", RATES, "guess", "both"), "no kind"),
    }
    for key, (s, why) in bad.items():
        got = S.problems(good + [s])
        assert any(line.startswith(key + ":") and why in line for line in got), (key, got)
    assert any("declared twice" in line for line in S.problems(good + [good[0]]))


def test_the_list_is_sorted_deterministic_and_checked(tmp_path):
    """One command writes the list (`stated.write_list`): one row per key, sorted, its digest the SHA-256 of its
    text; the check names a key added, removed or declared otherwise; a constant of the design is printed whole."""
    import hashlib

    from idtrack_reproducibility.paper import stated as S
    from idtrack_reproducibility.paper.cli import ROOT

    declared = [_stated("z.alone", RATES, "alone", "both", where={"scope": "both"}),
                _stated("a.case", RATES, "case", "open", where={"scope": "open"}, column="units", fmt=V.count()),
                S.Stated("m.margin", "src/idtrack_reproducibility/paper/design.py", ["SCORECARD", "margin_points"],
                         V.count(), "none", "design")]
    (tmp_path / "src/idtrack_reproducibility/paper").mkdir(parents=True)
    (tmp_path / "src/idtrack_reproducibility/paper/design.py").write_text(
        (ROOT / "src/idtrack_reproducibility/paper/design.py").read_text())
    path, digest = S.write_list(declared, tmp_path)
    text = path.read_text()
    assert digest == hashlib.sha256(text.encode()).hexdigest() == S.digest(declared, tmp_path)
    lines = text.splitlines()
    assert lines[0].split("\t") == list(S.LIST_COLUMNS)
    assert [ln.split("\t")[0] for ln in lines[1:]] == ["a.case", "m.margin", "z.alone"]
    assert S.write_list(list(reversed(declared)), tmp_path)[1] == digest
    assert S.check_list(declared, tmp_path) == []
    # the fold's log lists the list's SHA-256 before the opening; the check holds the stored list to its last row
    log = tmp_path / S.FOLD_LOG
    log.parent.mkdir(parents=True)
    head = "when\tevent\twhat\tidtrack\texperiment\tfiles\n"
    log.write_text(head + "2026-12-05\tdeclared\ta rule\t0.2.0\t\t\n")
    assert S.listed(tmp_path) == "" and any("none yet" in p for p in S.check_list(declared, tmp_path))
    log.write_text(head + f"2026-12-07\tlisted\tThe list, its SHA-256 {'0' * 64}.\t0.2.0\t\t{S.LIST}\n"
                   f"2026-12-07\tlisted\tThe list, its SHA-256 {digest}.\t0.2.0\t\t{S.LIST}\n")
    assert S.listed(tmp_path) == digest and S.check_list(declared, tmp_path) == []
    # the constant is read whole from the repository's design module
    row = next(r for r in S.list_rows(declared, tmp_path) if r["key"] == "m.margin")
    assert json.loads(row["constant"])["margin_points"] >= 0 and row["clause"] == ""
    changed = declared[:1] + [_stated("a.case", RATES, "case", "open", where={"scope": "open"}, column="rows",
                                      fmt=V.count()), _stated("n.new", RATES, "alone", "both")]
    got = S.check_list(changed, tmp_path)
    assert "a.case: declared otherwise than the stored list (column)" in got
    assert "n.new: declared, not on the stored list" in got
    assert "m.margin: on the stored list, no longer declared" in got


def test_the_paper_s_check_reads_every_file_of_its_folder(tmp_path, monkeypatch):
    """The paper's own check of `results/paper/` (`cli.check_written`, the section `paper` of `idtrack-repro check`)
    names a list edited by hand, a file there that no command of the paper writes, and leaves a table of the halves
    unread without the data root, saying so."""
    from idtrack_reproducibility.paper import cli as P
    from idtrack_reproducibility.paper import halves as H
    from idtrack_reproducibility.paper import numbers as N
    from idtrack_reproducibility.paper import stated as S

    declared = [_stated("z.alone", RATES, "alone", "both", where={"scope": "both"}),
                _stated("a.case", RATES, "case", "open", where={"scope": "open"}, column="units", fmt=V.count())]
    monkeypatch.setattr(N, "declarations", lambda: declared)
    path, _ = S.write_list(declared, tmp_path)
    before, skipped = P.check_written(tmp_path)
    assert skipped == [] and not any(S.LIST in p for p in before if "fold's log" not in p)
    head, *rows = path.read_text().splitlines(keepends=True)
    path.write_text(head + "".join(reversed(rows)))  # the same rows, not in the order the command writes them
    assert f"{S.LIST}: not the text `idtrack-repro paper list` writes from the declarations (edited by hand)" in \
        P.check_written(tmp_path)[0]
    S.write_list(declared, tmp_path)
    (tmp_path / "results/paper/notes.tsv").write_text("a\n")
    (tmp_path / H.FILE).write_text("key\n")
    found, skipped = P.check_written(tmp_path)
    assert [p for p in found if p not in before] == ["results/paper/notes.tsv: no command of the paper writes it"]
    assert skipped == [f"{H.FILE}: no data root to read it again from"]


def test_the_units_of_the_list_are_those_of_the_fold_s_document():
    """Each experiment's unit as the list prints it is word for word the fold's document's table."""
    from idtrack_reproducibility.paper import stated as S
    from idtrack_reproducibility.paper.cli import ROOT

    doc = (ROOT / "docs" / "fold.md").read_text().split("### The unit of each experiment")[1].split("\n## ")[0]
    table = {m.group(1): m.group(2).replace("`", "") for m in
             re.finditer(r"^\| \[(\w+)\]\([^)]*\) \| (.*) \|$", doc, re.M)}
    assert table == S.UNITS


def test_the_halves_side_by_side_are_read_from_the_list(tmp_path, monkeypatch):
    """The table of the halves (`halves`) reads every accuracy of the stored list three times from its own summary
    (the open half from the published file, both and the sealed half from the twin), gives sealed minus open with
    its interval, and leaves the sealed half empty until the twin is there; under 30 sealed units, no difference."""
    from idtrack_reproducibility.paper import halves as H
    from idtrack_reproducibility.paper import sources
    from idtrack_reproducibility.paper import stated as S

    monkeypatch.setattr(sources, "LABEL", "9.9.9")
    cols = ["right_1mb_share", "lo", "hi", "units", "right", "n"]
    declared = [S.Stated("g.share", RATES_SEALED, {"where": {"scope": "sealed", "route": "idtrack_{label}"},
                                                  "column": cols, "beside": {"where": {"scope": "both"},
                                                                             "column": ["right", "n"]}},
                         V.held(V.percent(1)), "sealed", "accuracy", (), "units"),
                S.Stated("g.small", RATES_SEALED, {"where": {"scope": "sealed", "route": "few"}, "column": cols},
                         V.held(V.percent(1)), "sealed", "accuracy", (), "units")]
    S.write_list(declared, tmp_path)
    head = "scope\troute\tright_1mb_share\tlo\thi\tunits\tright\tn\n"
    pub = tmp_path / "results/experiments/uc_gwas/scores/9.9.9/rates.tsv"
    pub.parent.mkdir(parents=True)
    pub.write_text(head + "open\tidtrack_9.9.9\t0.8\t0.75\t0.85\t200\t160\t200\nopen\tfew\t0.5\t0.3\t0.7\t40\t20\t40\n")
    rows = {r["key"]: r for r in H.read(tmp_path)}
    assert rows["g.share"]["open_estimate"] == 0.8 and rows["g.share"]["sealed_estimate"] is None
    assert rows["g.share"]["differs"] is None
    twin = tmp_path / "results/experiments/sealed/uc_gwas/scores/9.9.9/rates_sealed.tsv"
    twin.parent.mkdir(parents=True)
    twin.write_text(head + "sealed\tidtrack_9.9.9\t0.7\t0.64\t0.76\t180\t126\t180\n"
                    "both\tidtrack_9.9.9\t0.75\t0.71\t0.79\t380\t286\t380\n"
                    "sealed\tfew\t0.4\t0.1\t0.7\t10\t4\t10\nboth\tfew\t0.48\t0.3\t0.6\t50\t24\t50\n")
    rows = {r["key"]: r for r in H.read(tmp_path)}
    g = rows["g.share"]
    d, lo, hi = S.difference((0.7, 0.64, 0.76), (0.8, 0.75, 0.85))
    assert (g["difference"], g["difference_low"], g["difference_high"]) == (d, lo, hi)
    assert round(d, 6) == -0.1 and lo < d < hi and g["differs"] == int(hi < 0)
    assert g["both_estimate"] == 0.75 and g["sealed_units"] == 180
    assert rows["g.small"]["difference"] is None and rows["g.small"]["sealed_units"] == 10
    written = H.write(tmp_path)
    assert written.read_text().splitlines()[0].split("\t") == list(H.COLUMNS)


def test_the_scorecard_s_table_prints_the_design_s_words_and_the_rows_under_a_kind(tmp_path):
    """The generated tables are the scorecard and the tasks (the halves side by side are a supplementary file, not a
    printed table). The scorecard's difference is in points, a row the design words prints its kind with its
    population and how IDTrack was called, and the rows of a database's own history file stand under it, the first
    with the kind's own share of IDTrack, without its interval, and never the words "as above"."""
    from idtrack_reproducibility.paper import numbers as N
    from idtrack_reproducibility.paper import scorecard as SC

    (tmp_path / "results" / "paper").mkdir(parents=True)
    sc = dict.fromkeys(SC.COLUMNS, "") | {"kind": "k", "idtrack": "0.95", "idtrack_low": "0.94",
                                          "idtrack_high": "0.96", "difference": "-0.04", "difference_low": "-0.05",
                                          "difference_high": "-0.032", "verdict": "behind"}
    ncbi = sc | {"kind": "NCBI", "idtrack_key": "table1.ncbi.idtrack_inferred_share", "verdict": "ahead"}
    (tmp_path / SC.FILE).write_text("\t".join(SC.COLUMNS) + "\n" + "\t".join(sc[c] for c in SC.COLUMNS) + "\n"
                                    + "\t".join(ncbi[c] for c in SC.COLUMNS) + "\n")
    (card, crows), (tasks, trows) = N.tables(tmp_path)
    rows = card.rows(crows)
    assert len(rows) == 6 and rows[0].startswith("\\idtspan{\\textit{Judged by a database's own record}")
    assert rows[0].endswith("} \\\\*")  # a group's heading stays on the page of its first row
    assert rows[1].startswith("NCBI gene IDs & no release & ") and rows[1].endswith("& ahead \\\\*")  # and its note
    assert rows[2].startswith("\\idtspan{\\emph{careful route:} the table of the ID's release") and \
        "\\emph{population:} gene IDs an earlier Ensembl release" in rows[2] and rows[2].endswith("} \\\\")
    assert "\\emph{identical answers:} \\aftk{after.scorecard.concordance.ncbi.identical}" in rows[2]
    assert rows[3].startswith(SC.SUB + "NCBI's history file & no release & 95.0\\% & "
                              "\\aft{after.connected.ncbi.history_first_right}")
    assert "\\aft{after.connected.ncbi.history_first_right}" in rows[3] and rows[4].endswith("& -- \\\\")
    assert rows[5].endswith("& $-$4.0 ($-$5.0 to $-$3.2) & behind \\\\")  # a difference's ends joined by a word
    assert not any("as above" in row for row in rows)
    assert not any("dagger" in row for row in rows + tasks.rows(trows))  # no mark of a number made after the opening
    from idtrack_reproducibility.paper.tasks import FURTHER

    assert tasks.name == "tasks" and sum(bool(r["task"]) for r in trows) == 16  # the tasks, and their further rows
    assert len(tasks.rows(trows)) == 16 + len(FURTHER)


def test_the_scorecard_prints_a_verdict_in_the_paper_s_words(tmp_path):
    """A verdict the paper names otherwise than the design (`words.VERDICTS`: the design's "between" is printed
    "inconclusive") is printed so in Extended Data Table 1, while the stored scorecard keeps the design's word; every
    word it maps is a verdict of the design."""
    from idtrack_reproducibility.paper import design, words
    from idtrack_reproducibility.paper import numbers as N
    from idtrack_reproducibility.paper import scorecard as SC

    assert set(words.VERDICTS) <= set(design.SCORECARD["verdicts"]) and words.verdict("ahead") == "ahead"
    (tmp_path / "results" / "paper").mkdir(parents=True)
    row = dict.fromkeys(SC.COLUMNS, "") | {"kind": "NCBI", "idtrack_key": "table1.ncbi.idtrack_inferred_share",
                                           "idtrack": "0.95", "idtrack_low": "0.94", "idtrack_high": "0.96",
                                           "difference": "-0.01", "difference_low": "-0.03", "difference_high": "0.01",
                                           "verdict": "between"}
    (tmp_path / SC.FILE).write_text("\t".join(SC.COLUMNS) + "\n" + "\t".join(row[c] for c in SC.COLUMNS) + "\n")
    (card, crows), _ = N.tables(tmp_path)
    printed = card.rows(crows)
    assert printed[1].endswith("($-$3.0 to 1.0) & inconclusive \\\\*"), printed[1]  # kept with its note


def test_the_scorecard_s_lettered_notes_stand_in_the_order_of_its_rows():
    """Extended Data Table 1 letters its two notes in the order of its rows, as the note under the table gives them:
    a, the row whose halves differ in period, stands above b, the row whose scored set was fixed after its rates had
    been read, and each letter marks one row."""
    from pathlib import Path

    from idtrack_reproducibility.paper import numbers as N
    from idtrack_reproducibility.paper import scorecard as SC

    (card, crows), _ = N.tables(Path(__file__).resolve().parents[1])
    rows = card.rows(crows)
    a = [i for i, row in enumerate(rows) if SC.PERIOD_MARK in row]
    b = [i for i, row in enumerate(rows) if SC.SET_MARK in row]
    assert len(a) == 1 and len(b) == 1 and a[0] < b[0]


def test_the_design_s_words_are_printed_in_the_paper_s_vocabulary(monkeypatch):
    """The tables print the design's words through one mapping of phrases (`words.PRINTED`): every phrase of it stands
    in the words the design gives the tables, none stands in a table after it, and it changes words alone: the keys
    in braces of every text, and the cells, rows and keys of Extended Data Tables 1 and 2, are the same with and
    without it; the design itself is read as it was written."""
    import re

    from idtrack_reproducibility.paper import design, scorecard, words
    from idtrack_reproducibility.paper import tasks as T
    from idtrack_reproducibility.paper.tables import KEEP

    def texts(node):
        if isinstance(node, str):
            yield node
        elif isinstance(node, dict):
            for value in node.values():
                yield from texts(value)
        elif isinstance(node, (tuple, list)):
            for value in node:
                yield from texts(value)

    given = [s.replace("’", "'") for s in texts((design.TASKS, design.TASK_ROUTES, design.SCORECARD_PRINTED,
                                                 design.JUDGE_WORDS, design.CALLS, T.FURTHER))]

    def stands(phrase, text):
        return re.search(r"(?<![A-Za-z])" + re.escape(phrase) + r"(?![A-Za-z])", text) is not None

    for old, new in words.PRINTED:
        assert any(stands(old, s) for s in given), old  # no phrase of the mapping is dead
        assert not stands(old, new), (old, new)  # and none brings itself back
    for s in given:
        out = words.printed(s)
        assert not any(stands(old, out) for old, _ in words.PRINTED), s
        assert T._BRACED.findall(out) == T._BRACED.findall(s), s  # no key in braces changes
    assert words.printed("lineages, and a two-line recipe") == "lineages, and a two-line recipe"  # whole words only

    def tables():
        stored = [dict.fromkeys(scorecard.COLUMNS, "") | {"kind": p["kind"], "idtrack_key": p["idtrack"],
                                                         "verdict": "ahead"} for p in design.SCORECARD_PRINTED]
        cells = {name: (lambda r: "x") for name in ("idtrack", "careful", "difference")}
        return scorecard.printed(stored, cells), T.written(None)[1]

    def cells(record):  # the printed cells of a row, without its flag that keeps it on the page of the next row
        return [cell for name, cell in record.items() if name != KEEP]

    printed = tables()
    for table in printed:
        for record in table:
            for cell in cells(record):
                assert not any(stands(old, cell) for old, _ in words.PRINTED), cell
    assert any("standard:" in cell for record in printed[0] for cell in cells(record))
    assert any("genevintage" in record["careful"] for record in printed[1])
    retired = next(c for record in printed[0] for c in cells(record) if "concordance.retired.identical" in c)
    assert "\\val{tools.old_ids} retired human gene IDs" in retired and "retired.identical} IDs," in retired
    compared = {p["concordance"][0] for p in design.SCORECARD_PRINTED if p.get("concordance")}
    assert set(words.UNITS) <= compared and words.unit("committee", "lines") == "units"  # as the table's note defines it
    monkeypatch.setattr(words, "_RULES", ())
    plain = tables()
    macro = re.compile(r"\\(?:val|aft)[a-z]*\{[^}]*\}")
    for with_words, without in zip(printed, plain):
        assert len(with_words) == len(without)
        for a, b in zip(with_words, without):
            assert list(a) == list(b) and a.get(KEEP) == b.get(KEEP)
            assert [macro.findall(c) for c in cells(a)] == [macro.findall(c) for c in cells(b)]
    assert plain != printed and [(t.group, t.task) for t in T.TASKS] == list(design.TASKS)


def test_the_real_tasks_are_one_constant_of_the_design_and_extended_data_table_2():
    """Figure 8a's tasks and Extended Data Table 2 come from `design.TASK_ROUTES`, the tasks of `design.TASKS` in its
    order; every number they name is declared; every number of the table is a key the manuscript fills, marked
    where a route is counted on its own n."""
    import re

    from idtrack_reproducibility.paper import design
    from idtrack_reproducibility.paper import tasks as T

    assert [(t.group, t.task) for t in T.TASKS] == list(design.TASKS)
    assert T.problems() == []
    uncalled = ({**design.TASK_ROUTES[0], "made": "sometimes"},) + design.TASK_ROUTES[1:]
    assert any("how IDTrack was called is not one of design.CALLS" in p for p in T.problems(routes=uncalled))
    swapped = (design.TASK_ROUTES[1], design.TASK_ROUTES[0]) + design.TASK_ROUTES[2:]
    assert "not the tasks of design.TASKS in their order" in T.problems(routes=swapped)[0]
    broken = ({**design.TASK_ROUTES[0], "usual": {"words": "by name", "key": "no.such_key"}},) + design.TASK_ROUTES[1:]
    assert any("no.such_key is not a stated key" in p for p in T.problems(routes=broken))
    rows = T.records()
    assert len(rows) == 16 and rows[0]["task"].startswith("\\emph{through time}")
    marked = [i for i, r in enumerate(rows) for name in ("usual", "careful", "call") if T.OWN_N in r[name]]
    assert marked == [0, 1]  # tasks 1 and 2: the careful route is counted on another population
    for r in rows:
        for cell in r.values():  # no number typed: every digit stands inside a macro of the manuscript
            assert not re.search(r"\d", re.sub(r"\\(?:val|aft)[a-z]*\{[^}]*\}", "", cell)), cell
    assert rows[15]["usual"].count("uc_models.tutorial_padded") == 1  # words that print the number print it once
    assert {r["made"] for r in rows} <= {words for words, _ in design.CALLS.values()}
    assert rows[2]["usual"].endswith("\\valk{fig3.primers.today} of \\valn{fig3.primers.today}")  # a share of none
    assert T.route_cell(T.Way("", T.NO_MARK)) == "--"
    assert rows[1]["usual"].endswith(": \\val{survey.stated_share}")  # no usual route: the share that says why
    assert T.route_cell(T.Way("words", T.NO_MARK), "a.b") == "words: \\val{a.b}"
    usual = {"words": "by name", "key": "survey.stated_share"}  # a task of NO_ROUTE given a usual route
    routed = (design.TASK_ROUTES[0], {**design.TASK_ROUTES[1], "usual": usual}) + design.TASK_ROUTES[2:]
    assert any("tasks.NO_ROUTE" in p and "has a usual route" in p for p in T.problems(routes=routed))
    assert T.latex_words("{valc:a.b}% of {aftn:after.x.y}") == "\\valc{a.b}\\% of \\aftn{after.x.y}"


def test_a_further_row_of_extended_data_table_2_stands_under_its_task(tmp_path):
    """A task's second outcome, or its outcome on another set, is a row of the table under the task's own, written
    as a task's row with an empty first cell; every number it names is declared, and the tasks themselves are the
    design's, unchanged."""
    import re

    from idtrack_reproducibility.paper import design
    from idtrack_reproducibility.paper import tasks as T

    assert {row["under"] for row in T.FURTHER} <= {task for _, task in design.TASKS}
    table, rows = T.written(tmp_path)
    assert len(rows) == len(T.records()) + len(T.FURTHER) and [r for r in rows if r["task"]] == T.records()
    at = next(i for i, r in enumerate(rows) if r["task"].endswith("join a legacy tumor matrix to its re-quantified "
                                                                  "matrix"))
    under = rows[at + 1]
    assert under["task"] == "" and under["n"] == rows[at]["n"] and under["made"] == rows[at]["made"]
    assert under["usual"].endswith("\\val{crossmodal.legacy_symbol_supported}")
    assert under["careful"].endswith("\\val{crossmodal.legacy_turn_supported}")
    assert under["call"] == "\\val{crossmodal.legacy_idtrack_supported}"
    at = next(i for i, r in enumerate(rows) if r["task"].endswith("give a count table deposited with names alone "
                                                                  "its gene IDs back"))
    mouse = rows[at + 1]
    assert mouse["task"] == "" and mouse["made"] == rows[at]["made"] and mouse["unit"].endswith("deposits of mouse")
    assert mouse["n"] == "\\valn{uc_lists.unread_idtrack_share_mouse}" != rows[at]["n"]
    assert mouse["usual"].endswith("\\val{uc_lists.unread_updater_share_mouse}")
    assert mouse["careful"].endswith("\\val{uc_lists.unread_release_file_share_mouse}")
    assert mouse["call"] == "\\val{uc_lists.unread_idtrack_share_mouse}"
    plain, further = T.records(), T.further_records()
    assert len(further) == len(T.FURTHER) == 2
    for task, record in zip(T.TASKS, plain):  # every further row: right under its task, named by its unit
        own = [row for where, row in further if where == task.task]
        k = rows.index(record)
        assert rows[k + 1:k + 1 + len(own)] == own
        for row in own:
            assert row["task"] == "" and row["made"] == record["made"] and row["unit"] != record["unit"]
            for cell in row.values():  # no number typed
                assert not re.search(r"\d", re.sub(r"\\(?:val|aft)[a-z]*\{[^}]*\}", "", cell)), cell
    assert len(table.rows(rows)) == len(rows)
    broken = ({**T.FURTHER[0], "under": "no such task"},)
    assert [u for u, _ in T._further(broken)] == ["no such task"]


def test_the_scorecard_s_verdicts_follow_its_margin():
    """A row's verdict comes from its paired difference alone, by the margin fixed before the opening; under 30
    judged units there is none."""
    from idtrack_reproducibility.paper import design
    from idtrack_reproducibility.paper import scorecard as SC

    m = 0.02
    assert SC.verdict((0.03, 0.01, 0.05), 100, m) == "ahead"
    assert SC.verdict((0.0, -0.02, 0.02), 100, m) == "within"
    assert SC.verdict((-0.02, -0.05, 0.0), 100, m) == "between"
    assert SC.verdict((-0.06, -0.09, -0.03), 100, m) == "behind"
    assert SC.verdict((0.1, 0.05, 0.15), 12, m) == "few"
    assert set(design.SCORECARD["verdicts"]) == {"ahead", "within", "between", "behind", "few", "none"}
    for row in design.SCORECARD["rows"]:
        assert {"kind", "experiment", "comparator", "idtrack"} <= set(row)
    # every key a row names is declared on the sealed half, IDTrack's as an accuracy, of the row's experiment
    from idtrack_reproducibility.paper import numbers

    declared = {s.key: s for s in numbers.declarations()}
    assert design.SCORECARD["rows"]
    for row in design.SCORECARD["rows"]:
        assert declared[row["idtrack"]].kind == "accuracy" and row["sign"] in (1, -1)
        assert bool(row["careful"]) == bool(row["comparator"])
        for name in ("idtrack", "careful", "difference"):
            if row[name]:
                assert declared[row[name]].half == "sealed" and declared[row[name]].experiment == row["experiment"]


def test_a_share_with_no_spread_takes_wilson_s_interval_and_a_verdict_at_a_bar_its_words():
    """A held share of 0 or 1 whose bootstrap has no spread takes Wilson's interval over its judged units; a rule
    measured at a bar holds, fails, is short of it, or under 30 judged units gives no conclusion."""
    lo, hi = V.wilson(40, 40)
    assert 0.9 < lo < 1 and hi == 1
    assert V.no_spread([1, 1, 1, 40])[:3] == [1, round(lo, 6), round(hi, 6)]
    assert V.no_spread([0, 0, 0, 40, 0, 40])[1:3] == [0, round(V.wilson(0, 40)[1], 6)]
    assert V.no_spread([0.5, 0.4, 0.6, 40]) == [0.5, 0.4, 0.6, 40]
    held = V.held(V.percent(1))
    assert V.is_share(held) and not V.is_share(V.held(V.points(1)))
    with pytest.raises(V.TooFew):
        held([0.02, -0.01, 0.05, 12])
    bar = V.bar(0.9)
    assert bar([0.95, 0.91, 0.98, 40]).plain == "holds at the bar"
    assert bar([0.8, 0.7, 0.85, 40]).plain == "fails"
    assert bar([0.9, 0.85, 0.95, 40]).plain == "short of the bar"
    assert bar([0.9, 0.85, 0.95, 12]).plain == "no conclusion"
    assert bar([1, 1, 1, 40]).plain == "holds at the bar"  # Wilson's lower end over 40 units passes 0.90
    assert V.bar_verdict(float("nan"), 0.9, 40, 0.9) == "few"
    assert V.Format.from_spec(bar.spec()) == bar and bar.spec()["line"] == 0.9
    # a percentile interval of a weighted share need not hold its estimate; its ends are ordered
    assert V.interval(V.percent(1))([0.5, 0.51, 0.6]).plain == "50.0% (51.0–60.0%)"
    with pytest.raises(ValueError, match="lower to its upper end"):
        V.interval(V.percent(1))([0.5, 0.6, 0.51])


def test_a_path_reads_a_cell_s_text_and_a_prefix(tmp_path):
    """A cell read as text (`:text`, a verdict) and a filter on the start of a cell (`prefix`)."""
    t = tmp_path / "t.tsv"
    t.write_text("what\tverdict\trelease\tseconds\n"
                 "idtrack_9.9.9_93_116_genes\t within \t93\t12\n"
                 "recount_93\tbehind\t93-96\t5\n")
    rs = V.read_source
    assert rs(t, {"where": {"what": {"prefix": "idtrack_9.9.9_"}}, "column": "seconds"}) == 12
    assert rs(t, {"where": {"what": {"prefix": "idtrack_"}}, "column": "verdict:text"}) == "within"
    assert V.label()("within").plain == "within"
    with pytest.raises(ValueError, match="a label"):
        V.label()("Within!")
    with pytest.raises(ValueError, match="not an interval"):
        rs(t, {"where": {"what": {"prefix": "idtrack_"}}, "column": "release:low"})
    assert rs(t, {"where": {"what": {"prefix": "recount_"}}, "column": ["release:low", "release:high"]}) == [93.0, 96.0]


def test_the_halves_leave_a_stricter_row_alone_and_test_both_halves_for_30_units(tmp_path, monkeypatch):
    """A row of a stricter half (`sealed_strict`) has no open counterpart: it is read on the sealed half alone and
    raises nothing; a difference of the halves is drawn only where both have 30 judged units."""
    from idtrack_reproducibility.paper import halves as H
    from idtrack_reproducibility.paper import sources
    from idtrack_reproducibility.paper import stated as S

    monkeypatch.setattr(sources, "LABEL", "9.9.9")
    cols = ["right_1mb_share", "lo", "hi", "units"]
    declared = [S.Stated("g.strict", RATES_SEALED, {"where": {"scope": "sealed_strict", "route": "a"}, "column": cols},
                         V.held(V.percent(1)), "sealed", "accuracy", (), "units"),
                S.Stated("g.few_open", RATES_SEALED, {"where": {"scope": "sealed", "route": "b"}, "column": cols},
                         V.held(V.percent(1)), "sealed", "accuracy", (), "units")]
    S.write_list(declared, tmp_path)
    head = "scope\troute\tright_1mb_share\tlo\thi\tunits\n"
    pub = tmp_path / "results/experiments/uc_gwas/scores/9.9.9/rates.tsv"
    pub.parent.mkdir(parents=True)
    pub.write_text(head + "open\tb\t0.5\t0.3\t0.7\t20\n")
    twin = tmp_path / "results/experiments/sealed/uc_gwas/scores/9.9.9/rates_sealed.tsv"
    twin.parent.mkdir(parents=True)
    twin.write_text(head + "sealed_strict\ta\t0.7\t0.6\t0.8\t90\nsealed\tb\t0.6\t0.5\t0.7\t90\n"
                    "both\tb\t0.58\t0.5\t0.66\t110\n")
    rows = {r["key"]: r for r in H.read(tmp_path)}
    assert rows["g.strict"]["sealed_estimate"] == 0.7 and rows["g.strict"]["open_estimate"] is None
    assert rows["g.strict"]["difference"] is None
    assert rows["g.few_open"]["open_units"] == 20 and rows["g.few_open"]["difference"] is None


def test_a_difference_with_a_missing_end_is_few_and_a_row_without_one_says_why():
    """The scorecard gives no verdict where an end of the difference is missing (a bootstrap of too few clusters)."""
    from idtrack_reproducibility.paper import scorecard as SC

    assert SC.verdict((0.0, float("nan"), 0.01), 100, 0.02) == "few"
    assert SC.verdict((0.0, None, 0.01), 100, 0.02) == "few"


def test_the_list_is_fixed_once_a_sealed_half_is_opened(tmp_path):
    """A row `listed` after the first row `opened` of the fold's log is refused by the list's check."""
    from idtrack_reproducibility.paper import stated as S

    declared = [_stated("z.alone", RATES, "alone", "both", where={"scope": "both"})]
    _, digest = S.write_list(declared, tmp_path)
    head = "when\tevent\twhat\tidtrack\texperiment\tfiles\n"
    listed = f"2026-12-07\tlisted\tThe list, its SHA-256 {digest}.\t0.2.0\t\t{S.LIST}\n"
    log = tmp_path / S.FOLD_LOG
    log.parent.mkdir(parents=True)
    log.write_text(head + listed + "2026-12-20\topened\tthe sealed half\t0.2.0\t\t\n")
    assert S.opened(tmp_path) and S.listed_after_opening(tmp_path) == [] and S.check_list(declared, tmp_path) == []
    log.write_text(head + listed + "2026-12-20\topened\tthe sealed half\t0.2.0\t\t\n" + listed)
    assert S.listed_after_opening(tmp_path) == [4]
    assert any("after" in p for p in S.check_list(declared, tmp_path))


def test_a_number_that_waits_on_a_step_is_declared_on_its_names_and_refused_once_opened(tmp_path, monkeypatch):
    """A declaration that waits on a step names what the step is to write; the rule does not refuse it for a file no
    step declares yet, a rule of what waits that matches no declaration is an error, and once a sealed half is
    opened every number that still waits is a problem of the check."""
    from idtrack_reproducibility.paper import numbers as N
    from idtrack_reproducibility.paper import stated as S
    from idtrack_reproducibility.paper.keys import waits as W

    undeclared = _stated("b.undeclared", "results/experiments/uc_gwas/nothing.tsv", "no_idtrack", "both",
                         fmt=V.count())
    assert any("declares that it writes" in p for p in S.problems([undeclared]))
    import dataclasses
    assert S.problems([dataclasses.replace(undeclared, waits="a table to be written")]) == []
    monkeypatch.setattr(W, "RULES", (("a table to be written", lambda s: s.key == "b.undeclared"),))
    marked = W.mark([undeclared])
    assert marked[0].waits == "a table to be written"
    assert S.list_rows(marked)[0]["waits"] == "a table to be written"
    with pytest.raises(ValueError, match="matches no declaration"):
        W.mark([_stated("z.alone", RATES, "alone", "both")])
    monkeypatch.setattr(N, "declarations", lambda: marked)
    assert N.unregistered(tmp_path) == ["b.undeclared: it still waits on a table to be written"]


def test_every_waiting_number_and_every_verdict_of_the_scorecard_is_declared():
    """The list's numbers that wait on a step name what it is to write; each scorecard row with a paired difference
    has its verdict declared as a key, and the scorecard's judged kinds are a key."""
    from idtrack_reproducibility.paper import design
    from idtrack_reproducibility.paper import numbers

    declared = {s.key: s for s in numbers.declarations()}
    assert all(s.waits == "" or len(s.waits) > 20 for s in declared.values())
    for row in design.SCORECARD["rows"]:
        if row["difference"]:
            s = declared[f"scorecard.verdict.{row['idtrack']}"]
            assert s.fmt.kind == "label" and s.path["column"] == "verdict:text"
    assert "scorecard.kinds_judged" in declared and "contests.bar" in declared
    assert all(declared[k].fmt.kind == "bar" for k in declared if k.startswith("fig4.situations.")
               and k.endswith(".verdict"))


def test_an_estimate_left_empty_in_a_cell_with_no_judged_unit_is_no_number(tmp_path):
    """A step leaves the estimate and bounds of a cell with no judged unit empty: a held number reads it as no number
    and prints the small rule's counts, a verdict at the bar says no conclusion; the same empty cell with 30 judged
    units or more, or read by any other format, is a problem."""
    f = tmp_path / "t.tsv"
    f.write_text("half\tshare\tlow\thigh\tjudged_units\tright\tjudged\n"
                 "sealed\t\t\t\t0\t0\t0\nboth\t\t\t\t0\t0\t0\nopen\t\t\t\t40\t0\t40\n")
    reg = V.Registry(tmp_path)
    cols = ["share", "low", "high", "judged_units", "right", "judged"]
    held = {"where": {"half": "sealed"}, "column": cols,
            "beside": {"where": {"half": "both"}, "column": ["right", "judged"]}}
    v = reg.add("a.held", V.Source("t.tsv", held), V.held(V.percent(1)))
    assert v.raw[:4] == [None, None, None, 0] and v.plain == "0 of 0 (both halves: 0 of 0)"
    verdict = {"where": {"half": "sealed"}, "column": cols[:4]}
    assert reg.add("a.bar", V.Source("t.tsv", verdict), V.bar(0.9)).plain == "no conclusion"
    with pytest.raises(ValueError, match="an empty cell"):  # 40 judged units: the estimate is needed
        reg.add("b.held", V.Source("t.tsv", {**held, "where": {"half": "open"}}), V.held(V.percent(1)))
    with pytest.raises(ValueError, match="an empty cell"):  # another format reads the cell as it is
        reg.add("c.share", V.Source("t.tsv", {"where": {"half": "sealed"}, "column": "share"}), V.percent(1))
    with pytest.raises(ValueError, match="an empty cell"):
        V.read_source(f, verdict)  # not read as a held number: every cell is a number


def test_a_count_of_rows_that_the_comparisons_leave_none_of_is_zero(tmp_path):
    """A count whose names select rows and whose comparisons leave none is 0; where the names select no row, the
    table does not hold the rows yet."""
    f = tmp_path / "t.tsv"
    f.write_text("organism\tfold\tlower\nrat\tboth\t0.9\ncow\tboth\t0.95\n")
    path = {"where": {"organism": ["rat", "cow"], "fold": "both", "lower": {"below": 0.85}}, "column": "organism",
            "reduce": "count"}
    assert V.read_source(f, path) == 0
    assert V.read_source(f, {**path, "where": {**path["where"], "lower": {"below": 0.92}}}) == 1
    assert V.Registry(tmp_path).add("a.count", V.Source("t.tsv", path), V.word()).plain == "zero"
    with pytest.raises(V.NoRow):
        V.read_source(f, {**path, "where": {**path["where"], "fold": "open"}})
    with pytest.raises(V.NoRow):  # a value read from one row still needs that row
        V.read_source(f, {"where": {"organism": "rat", "lower": {"below": 0.85}}, "column": "lower"})


def test_the_halves_set_the_half_in_each_json_path_and_give_an_empty_cell_its_units_alone(tmp_path, monkeypatch):
    """A number read by several JSON paths has its half set in each of its first four (estimate, low, high, judged
    units); a cell with no judged unit gives its units alone and the row no difference."""
    from idtrack_reproducibility.paper import halves as H
    from idtrack_reproducibility.paper import sources
    from idtrack_reproducibility.paper import stated as S

    paths = [["v_sealed", "held", "share"], ["v_sealed", "held", "lo"], ["v_sealed", "held", "hi"],
             ["v_sealed", "units"], ["v_sealed", "held", "k"], ["v_both", "held", "k"]]
    assert H.with_half(paths, "open") == [["v_open", "held", "share"], ["v_open", "held", "lo"],
                                          ["v_open", "held", "hi"], ["v_open", "units"]]
    monkeypatch.setattr(sources, "LABEL", "9.9.9")
    cols = ["right_1mb_share", "lo", "hi", "units", "right", "n"]
    S.write_list([S.Stated("g.none", RATES_SEALED, {"where": {"scope": "sealed", "route": "none"}, "column": cols,
                                                    "beside": {"where": {"scope": "both"}, "column": ["right", "n"]}},
                           V.held(V.percent(1)), "sealed", "accuracy", (), "units")], tmp_path)
    head = "scope\troute\tright_1mb_share\tlo\thi\tunits\tright\tn\n"
    pub = tmp_path / "results/experiments/uc_gwas/scores/9.9.9/rates.tsv"
    pub.parent.mkdir(parents=True)
    pub.write_text(head + "open\tnone\t\t\t\t0\t0\t0\n")
    twin = tmp_path / "results/experiments/sealed/uc_gwas/scores/9.9.9/rates_sealed.tsv"
    twin.parent.mkdir(parents=True)
    twin.write_text(head + "sealed\tnone\t\t\t\t0\t0\t0\nboth\tnone\t\t\t\t0\t0\t0\n")
    row = H.read(tmp_path)[0]
    assert (row["open_estimate"], row["open_units"], row["sealed_estimate"], row["sealed_units"]) == (None, 0, None, 0)
    assert row["difference"] is None and row["differs"] is None


def test_the_halves_count_the_compared_rows_those_that_differ_and_those_expected_to_by_chance(tmp_path):
    """Of the table of the halves, `halves.rows` counts every row; a row with a difference of sealed minus open (30
    judged units on either half) has `differs` 1 or 0, and one without it (fewer units, or no open counterpart) has it
    empty. `halves.compared` counts the rows with a difference, `halves.differ` those marked, 0 when none is, and
    `halves.expected` is one in twenty of the compared rows: an empty cell is neither."""
    from idtrack_reproducibility.paper import halves as H
    from idtrack_reproducibility.paper import numbers as PN
    decl = {s.key: s for s in PN.declarations() if s.key.startswith("halves.")}
    assert set(decl) == {"halves.rows", "halves.compared", "halves.differ", "halves.expected"}
    full = tmp_path / "halves.tsv"

    def read(cells):
        rows = [dict.fromkeys(H.COLUMNS, "") | {"key": f"k{i}", "differs": c} for i, c in enumerate(cells)]
        full.write_text("\t".join(H.COLUMNS) + "\n" + "".join("\t".join(r[c] for c in H.COLUMNS) + "\n" for r in rows))
        return {k: V.read_source(full, s.path, held=V.reads_held(s.fmt)) for k, s in decl.items()}

    got = read(["1", "0", "", "1", "0", "0", ""])
    assert got == {"halves.rows": 7, "halves.compared": 5, "halves.differ": 2, "halves.expected": pytest.approx(0.25)}
    got = read(["0", "", "0"])
    assert got == {"halves.rows": 3, "halves.compared": 2, "halves.differ": 0, "halves.expected": pytest.approx(0.1)}
    got = read(["", ""])
    assert got == {"halves.rows": 2, "halves.compared": 0, "halves.differ": 0, "halves.expected": 0}


def test_before_the_opening_the_open_numbers_are_read_and_the_sealed_ones_in_shape_from_their_twins(tmp_path,
                                                                                                   monkeypatch):
    """Before the opening, `paper check` reads every number of the open half and of both halves (one that does not
    register is a problem; one that waits on a step is not, until the opening) and every number of a sealed file in
    shape from its open twin, its half set to open: a twin that is not there, a column it lacks, a filter that selects
    no row of it, a cell its format cannot print. A number with no open counterpart (a qualified half) is checked for
    its twin's columns alone. No sealed file is read: none exists here."""
    import dataclasses

    from idtrack_reproducibility.paper import numbers as N
    from idtrack_reproducibility.paper import sources

    monkeypatch.setattr(sources, "LABEL", "9.9.9")
    cols = ["right_1mb_share", "lo", "hi", "units", "right", "n"]

    def held(key, where, file=RATES_SEALED):
        from idtrack_reproducibility.paper import stated as S
        return S.Stated(key, file, {"where": where, "column": cols,
                                    "beside": {"where": {"scope": "both"}, "column": ["right", "n"]}},
                        V.held(V.percent(1)), "sealed", "accuracy", (), "units")

    declared = [
        held("s.good", {"scope": "sealed", "route": "idtrack_9.9.9"}),
        held("s.no_row", {"scope": "sealed", "route": "absent"}),
        held("s.no_column", {"scope": "sealed", "route": "idtrack_9.9.9", "organism": "cow"}),
        held("s.strict", {"scope": "sealed_strict", "route": "absent"}),
        held("s.empty_cell", {"scope": "sealed", "route": "empty"}),
        _stated("o.count", RATES, "alone", "both", where={"scope": "open", "route": "empty"}, column="right_1mb_share",
                fmt=V.percent(1)),
        dataclasses.replace(_stated("o.waits", RATES, "alone", "both", where={"scope": "open", "route": "x"}),
                            waits="a table to be written"),
    ]
    monkeypatch.setattr(N, "declarations", lambda: declared)
    assert N.twin_problems(tmp_path) == ["s.good: its open twin results/experiments/uc_gwas/scores/{label}/rates.tsv "
                                         "is not stored", "s.no_row: its open twin results/experiments/uc_gwas/scores"
                                         "/{label}/rates.tsv is not stored", "s.no_column: its open twin results/"
                                         "experiments/uc_gwas/scores/{label}/rates.tsv is not stored",
                                         "s.empty_cell: its open twin results/experiments/uc_gwas/scores/{label}/"
                                         "rates.tsv is not stored"]
    pub = tmp_path / "results/experiments/uc_gwas/scores/9.9.9/rates.tsv"
    pub.parent.mkdir(parents=True)
    pub.write_text("scope\troute\tright_1mb_share\tlo\thi\tunits\tright\tn\n"
                   "open\tidtrack_9.9.9\t0.8\t0.75\t0.85\t200\t160\t200\nopen\tempty\t\t\t\t40\t0\t40\n")
    found = N.twin_problems(tmp_path)
    assert [p.split(":")[0] for p in found] == ["s.no_row", "s.no_column", "s.empty_cell"]
    assert "no row of its open twin" in found[0] and "holds no column organism" in found[1]
    assert "an empty cell" in found[2]
    assert N.unregistered(tmp_path, waiting=False) == ["o.count: its file exists and it does not register: an empty "
                                                       "cell"]
    assert N.unregistered(tmp_path)[-1] == "o.waits: it still waits on a table to be written"


def test_the_organisms_whose_agreement_is_not_stated_are_those_the_calibration_lacks(tmp_path, monkeypatch):
    """`record.NO_CALIBRATION` cannot go stale silently: an organism of it whose row the calibration holds, and a
    held-out organism outside it whose row the calibration lacks, are problems; while the table is awaited, none."""
    from idtrack_reproducibility.paper import sources
    from idtrack_reproducibility.paper.keys import record as R

    monkeypatch.setattr(sources, "LABEL", "9.9.9")
    monkeypatch.setattr(R, "HELD_OUT", ("rat", "lemur", "fish"))
    monkeypatch.setattr(R, "NO_CALIBRATION", ("lemur",))
    assert R.calibration_problems(tmp_path) == []
    table = tmp_path / "results/experiments/sequence/products/full/summary_9.9.9/item4_a_calibration.tsv"
    table.parent.mkdir(parents=True)
    table.write_text("organism\tscope\tdecile\tinclude_exact\nrat\tall\tall\t0.9\nfish\tall\tall\t0.8\n"
                     "lemur\tall\t0.9\t0.5\n")
    assert R.calibration_problems(tmp_path) == []
    table.write_text("organism\tscope\tdecile\tinclude_exact\nlemur\tall\tall\t0.9\nfish\tall\tall\t0.8\n")
    assert R.calibration_problems(tmp_path) == [
        "lemur: in record.NO_CALIBRATION, and the calibration of the record has its row",
        "rat: not in record.NO_CALIBRATION, and the calibration of the record has no row of it"]


# ---- the table of analyses made after the opening ----------------------------------------------------------------


AFTER_DECLARED = {"5.1": {"1.1": ("after.s.one",), "1.2": ("after.s.two", "after.s.two.part")},
                  "5.3": {"3.10": ("after.t.ten",)}}


def _after_rows():
    from idtrack_reproducibility.paper.after.common import row

    return [row("5.3", "3.10", "after.t.ten", "t", "sealed", "points", -1.25, "a difference", "x.parquet", n=40,
                low=-2.5, high=0.125, interval="bootstrap over lineages"),
            row("5.1", "1.2", "after.s.two.part", "s", "both", "count", 3, "a part", "y.json", k=3, n=10),
            row("5.1", "1.2", "after.s.two", "s", "both", "share", 0.3, "a share", "y.json", k=3, n=10, low=0.1,
                high=0.6, interval="wilson"),
            row("5.1", "1.1", "after.s.one", "s", "open", "count", 7, "a count", "z.tsv", k=7, n=9)]


def test_a_number_of_the_after_table_is_written_as_computed():
    """An integer as an integer, a decimal in its shortest exact form, nothing and not a number as an empty cell; a
    truth value is refused."""
    import numpy as np

    from idtrack_reproducibility.paper.after.common import text

    assert [text(7), text(np.int64(7)), text(0.1 + 0.2), text(np.float64(0.25)), text(None), text(float("nan")),
            text("x")] == ["7", "7", "0.30000000000000004", "0.25", "", "", "x"]
    with pytest.raises(TypeError):
        text(True)


def test_the_after_table_text_is_sorted_and_the_same_from_the_same_rows():
    """One line per row, sorted by part, row (as numbers: 3.10 after 3.2) and name, the same bytes whatever the
    order of the rows; read back to the same rows; its JSON maps each name to its numbers."""
    from idtrack_reproducibility.paper import after as A

    rows = _after_rows()
    text = A.text(rows)
    assert text == A.text(list(reversed(rows)))
    head, *lines = text.splitlines()
    assert head.split("\t") == list(A.COLUMNS)
    assert [line.split("\t")[2] for line in lines] == ["after.s.one", "after.s.two", "after.s.two.part",
                                                       "after.t.ten"]
    assert A.parse(text) == sorted(rows, key=lambda r: (r.part, len(r.row), r.row, r.name))
    got = A.as_json(rows)
    assert got["after.t.ten"] == {"value": -1.25, "k": None, "n": 40, "low": -2.5, "high": 0.125, "unit": "points"}
    assert got["after.s.one"]["value"] == 7 and isinstance(got["after.s.one"]["value"], int)
    with pytest.raises(ValueError):
        A.parse("part\trow\n")


def test_the_after_table_rule_refuses_what_it_names():
    """A table that meets its declaration has no problem; each breach is named: a name not well formed, twice, a key
    of the list, not declared or declared under another row; a declared row missing; a half, unit or interval not of
    the table's; an interval without its ends; a cell that is not a number."""
    import dataclasses

    from idtrack_reproducibility.paper import after as A

    rows = _after_rows()
    assert A.problems(rows, frozenset(), AFTER_DECLARED) == []
    one, two, part, ten = sorted(rows, key=lambda r: r.name)
    bad = [dataclasses.replace(one, name="after.S.one"), two, two, dataclasses.replace(part, row="1.1"),
           dataclasses.replace(ten, half="all", unit="lines", interval="normal", value="about 1", low="")]
    got = A.problems(bad, frozenset({"after.s.two"}), AFTER_DECLARED)
    assert "after.S.one: not a name of the table (after.<experiment>.<what>, lower case, dots and underscores)" in got
    assert "after.S.one: not declared" in got
    assert "after.s.two: twice in the table" in got
    assert "after.s.two: a key of the list of stated numbers" in got
    assert "after.s.two.part: declared in part 5.1, row 1.2, not 5.1, 1.1" in got
    assert "after.t.ten: half 'all' is none of sealed, open, both" in got
    assert "after.t.ten: unit 'lines' is none of count, percent, points, releases, months, share, text" in got
    assert "after.t.ten: interval 'normal' is not wilson, jeffreys, a bootstrap over its units or none" in got
    assert "after.t.ten: an interval needs its two ends and its kind" in got
    assert "after.t.ten: value 'about 1' is not a number" in got
    assert "after.s.one: declared in part 5.1, row 1.1, and not in the table" in got


def test_the_comparison_with_other_tools_is_summed_up_by_its_rule():
    """Part 5.17 counts the comparisons of the form best by the tool's standing beside IDTrack's answer, by both tests
    and beside the listing, and by the exact test with each side's undecided lines counted as not right (on old gene
    IDs, those where the tool is ahead; on names and other databases' IDs, those where it is behind), takes each task's
    medians on names and other databases' IDs, and counts the rows of the reading by their largest group, the first of
    two equal groups counting. The agreement it computes from the counts, the undecided lines set aside, is the table's
    own rate of each side, so that the standing it gives is the stored rates'."""
    from idtrack_reproducibility.paper.after import part17_comparison as P
    from idtrack_reproducibility.paper.supplementary import READING_GROUPS

    head = ("subject\tform\torganism\ttask\tkept\tright_all\twrong_all\terror_all\trate_all\trate_best\t"
            "idtrack_rate_answer\tidtrack_rate_best\tidtrack_rate_all\tundetermined_all\tidtrack_right_answer\t"
            "idtrack_wrong_answer\tidtrack_undetermined_answer\tidtrack_error_answer")
    lines = [head,
             "t1\tbest\th\tb\t10\t10\t0\t0\t1.0\t1.0\t1.0\t1.0\t0.99\t0\t10\t0\t0\t0",
             "t1\tbest\th\tc\t10\t6\t4\t0\t0.6\t0.7\t0.9\t0.95\t0.8\t0\t9\t1\t0\t0",
             "t2\tbest\th\tc\t10\t8\t1\t1\t0.8\t0.8\t1.0\t1.0\t1.0\t0\t8\t0\t2\t0",
             "t2\tbest\th\td\t10\t5\t5\t0\t0.5\t0.5\t1.0\t1.0\t1.0\t0\t10\t0\t0\t0",
             "t2\tbest\th\te\t10\t7\t3\t0\t0.7\t0.7\t0.9\t0.9\t0.9\t0\t9\t1\t0\t0",
             "t3\tstated\th\tc\t10\t10\t0\t0\t1.0\t1.0\t0.9\t0.9\t0.9\t0\t9\t1\t0\t0",
             "t3\tbest\th\tc\t0\t0\t0\t0\t\t\t\t\t\t0\t0\t0\t0\t0",
             # old gene IDs: behind by the stored rates; with the undecided lines not right, t4 is ahead (0.75 to
             # 0.6667) and t5 still behind
             "t4\tbest\th\ta\t12\t9\t1\t0\t0.9\t0.9\t1.0\t1.0\t1.0\t2\t8\t0\t4\t0",
             "t5\tbest\th\ta\t10\t5\t5\t0\t0.5\t0.5\t1.0\t1.0\t1.0\t0\t10\t0\t0\t0"]
    reading = ["subject\ttask\tidtrack_wrong_sampled\tidtrack_known_limitation\ttool_wrong_sampled\t"
               + "\t".join(READING_GROUPS),
               "t1\tc\t0\t\t4\t0.5\t0\t0.5\t0", "t2\tc\t1\t1\t3\t0.2\t0\t0.8\t0",
               "t2\td\t0\t\t2\t1\t0\t0\t0", "t2\te\t0\t\t2\t0\t0\t1\t0",
               "t9\tc\t0\t\t0\t\t\t\t"]
    got = {r.name: r for r in P.summarize("\n".join(lines) + "\n", "\n".join(reading) + "\n", "t.tsv", "r.tsv",
                                          READING_GROUPS)}
    assert got["after.g.answers_judged"].value == "70"
    assert [(got[f"after.g.comparisons.{w}"].k, got[f"after.g.comparisons.{w}"].n)
            for w in ("behind", "level", "ahead")] == [("6", "7"), ("1", "7"), ("0", "7")]
    one = got["after.g.task_a.undecided_not_right.tool_ahead"]
    assert (one.k, one.n) == ("1", "2") and "counted as not right" in one.definition
    names = got["after.g.names_ids.undecided_not_right.behind"]  # t2's c level (0.8 each), the others behind
    assert (names.k, names.n) == ("3", "4")
    rows_ = P.comparisons("\n".join(lines) + "\n")
    assert [(P.agreement(r, "tool"), P.agreement(r, "idtrack")) for r in rows_] == [
        (float(r["rate_all"]), float(r["idtrack_rate_answer"])) for r in rows_]
    assert P._standing(rows_, lambda r: (P.agreement(r, "tool"), P.agreement(r, "idtrack"))) == P._standing(
        rows_, "rate_all", "idtrack_rate_answer") == (6, 1, 0)
    assert [P._undecided_not_right(r) for r in rows_ if r["task"] == "a"] == [(0.75, 0.6667), (0.5, 1.0)]
    assert (got["after.g.comparisons.level_current"].k, got["after.g.comparisons.level_current"].n) == ("1", "1")
    assert got["after.g.comparisons.ahead_listing"].k == "1"
    assert abs(float(got["after.g.comparisons.ahead_listing_points"].value) - 1.0) < 1e-9
    assert got["after.g.names_ids.behind"].k == got["after.g.names_ids.behind"].n == "4"
    assert got["after.g.names_ids.behind_listing"].k == "4"
    assert float(got["after.g.task_c.tool_median"].value) == 0.7
    assert float(got["after.g.task_c.idtrack_median"].value) == 0.95
    assert abs(float(got["after.g.task_c.points_median"].value) - 25.0) < 1e-9
    assert abs(float(got["after.g.task_c.points_least"].value) - 20.0) < 1e-9
    assert (got["after.g.reading_c.truly_wrong_largest"].k, got["after.g.reading_c.not_claimed_largest"].k,
            got["after.g.reading_c.not_claimed_largest"].n) == ("1", "1", "2")
    assert float(got["after.g.reading_c.not_claimed_median"].value) == 0.65
    assert got["after.g.reading_d.truly_wrong_largest"].k == "1" and got["after.g.reading_e.not_claimed_largest"].k == "1"
    assert {r.part for r in got.values()} == {"5.17"} and {r.half for r in got.values()} == {"both"}
    from idtrack_reproducibility.paper import after as A

    assert A.problems(list(got.values()), frozenset(), {"5.17": A.DECLARED["5.17"]}) == []


def test_the_declared_rows_of_the_after_table_are_names_of_its_own():
    """Every declared name is well formed, declared once, in a declared part, and is no key of the stored list of
    stated numbers."""
    from idtrack_reproducibility.paper import after as A
    from idtrack_reproducibility.paper.cli import ROOT

    names = [n for rows in A.DECLARED.values() for ns in rows.values() for n in ns]
    assert len(names) == len(set(names)) == len(A.declared_names())
    assert all(A.NAME.match(n) for n in names)
    assert set(A.DECLARED) == set(A.PARTS)
    assert not set(names) & A.stated_keys(ROOT)


def test_the_stored_after_table_is_checked_against_its_rule_and_its_text(tmp_path, monkeypatch):
    """`after.check_stored` names a table not written, one that breaks the rule, and one edited by hand; the
    paper's check of `results/paper/` (`cli.check_written`) runs it; a written JSON is compared with the stored
    table."""
    from idtrack_reproducibility.paper import after as A
    from idtrack_reproducibility.paper import cli as P

    monkeypatch.setattr(A, "DECLARED", AFTER_DECLARED)
    monkeypatch.setattr(A, "STORED", ())
    assert A.check_stored(tmp_path) == [f"{A.FILE}: not written (`idtrack-repro paper after`)"]
    rows = _after_rows()
    path = A.write(rows, tmp_path)
    assert A.check_stored(tmp_path) == []
    assert not [p for p in P.check_written(tmp_path)[0] if A.FILE in p]
    assert A.compare(rows, tmp_path) == []
    assert A.compare(rows[1:], tmp_path) == ["after.t.ten: stored, not computed"]
    head, *lines = path.read_text().splitlines(keepends=True)
    path.write_text(head + "".join(reversed(lines)))
    assert A.check_stored(tmp_path) == [f"{A.FILE}: not the text `idtrack-repro paper after` writes from its rows "
                                        "(edited by hand)"]
    A.write(rows[1:], tmp_path)
    assert f"{A.FILE}: after.t.ten: declared in part 5.3, row 3.10, and not in the table" in \
        P.check_written(tmp_path)[0]
    A.write(rows, tmp_path)
    written = A.write_json(rows, tmp_path / "manuscript")
    assert written == tmp_path / "manuscript" / "generated" / A.JSON
    assert A.check_json(written, tmp_path) == []
    written.write_text("{}\n")
    assert A.check_json(written, tmp_path) == [f"{written}: not what `idtrack-repro paper after --to` writes from "
                                               f"{A.FILE}"]


def test_a_row_of_the_after_table_is_printed_by_its_unit_and_its_places():
    """What the manuscript prints of a row (`after.printed`): a share as a percentage, points and a mean to one
    decimal (two significant digits under 0.1, never more places than stored; a mean of 100 or more whole), a count
    grouped, k and n whole
    (a weighted k as a decimal), the ends of an interval rounded outwards in the row's unit, words escaped, and the
    ends of a row of words as the percentages of its share k of n."""
    from idtrack_reproducibility.paper.after import printed as P
    from idtrack_reproducibility.paper.after.common import row

    def p(unit, value, **kw):
        return P.printed(row("5.1", "1.1", "after.x.y", "x", "sealed", unit, value, "d", "s", **kw))

    assert p("share", 0.20515574650912996, k=573, n=2793, low=0.1906, high=0.2205, interval="wilson") == {
        "text": "20.5\\%", "k": "573", "n": "2,793", "low": "19.0\\%", "high": "22.1\\%"}
    assert p("share", 0.3, k=3, n=10, low=0.1, high=0.6, interval="wilson")["text"] == "30\\%"
    assert p("share", 0.8359)["text"] == "83.6\\%" and p("share", 0.0)["text"] == "0\\%"
    assert p("points", -4.449938195302843, n=809, low=-7.956669393327901, high=-1.0982938318311666,
             interval="bootstrap over clusters") == {"text": "$-$4.4", "k": "", "n": "809", "low": "$-$8.0",
                                                     "high": "$-$1.0"}
    assert p("points", -0.056487, n=10, low=-0.104724, high=-0.015295, interval="bootstrap over seeds") == {
        "text": "$-$0.056", "k": "", "n": "10", "low": "$-$0.105", "high": "$-$0.015"}
    assert p("count", 10590, k=10590, n=11500) == {"text": "10,590", "k": "10,590", "n": "11,500", "low": "",
                                                   "high": ""}
    assert p("count", 16.03, n=66, low=6.39, high=26.115, interval="bootstrap over datasets")[
        "text"] == "16.0" and p("count", 2.0, n=48)["text"] == "2.0"
    assert p("releases", 43.5, n=2652)["text"] == "43.5" and p("releases", 69, n=4247)["text"] == "69"
    assert p("count", 4808.6674, n=4746, low=4601.7, high=5023.2, interval="bootstrap over series") == {
        "text": "4,809", "k": "", "n": "4,746", "low": "4,601", "high": "5,024"}
    assert p("count", 100.0)["text"] == "100" and p("count", 99.96)["text"] == "100.0"
    assert p("share", 0.937, k=497.67, n=531)["k"] == "497.7"
    assert p("text", "small_rna", k=388, n=874)["text"] == "small\\_rna"
    assert p("text", "short", k=26.0, n=27, low=0.817, high=0.994, interval="wilson") == {
        "text": "short", "k": "26", "n": "27", "low": "81.7\\%", "high": "99.4\\%"}
    assert P.places("0.000175") == 5 and P.places("12.5") == 1 and P.places("7") == 0


def test_the_after_table_is_written_for_the_text_and_checked(tmp_path, monkeypatch):
    """`paper after --stored --to` writes, from the stored table alone, the JSON, one `\\setaft` line per row and
    `\\aftcount`, the number of rows; `after.printed.check` and the paper's check of a manuscript name a file that
    is missing or not what the stored table gives."""
    from idtrack_reproducibility.paper import after as A
    from idtrack_reproducibility.paper import cli as P
    from idtrack_reproducibility.paper.after import printed as PR

    monkeypatch.setattr(A, "DECLARED", AFTER_DECLARED)
    monkeypatch.setattr(A, "STORED", ())
    monkeypatch.setattr(P, "ROOT", tmp_path)
    rows = _after_rows()
    A.write(rows, tmp_path)
    ms = tmp_path / "manuscript"
    assert PR.check(ms, rows) == [f"{ms / 'generated' / PR.MACROS}: not written (`idtrack-repro paper after --to`)"]
    assert P.after_stored(ms) == 0
    generated = ms / "generated"
    assert sorted(p.name for p in generated.iterdir()) == sorted([A.JSON, PR.MACROS])
    assert PR.check(ms, rows) == [] and A.check_json(generated / A.JSON, tmp_path) == []
    lines = (generated / PR.MACROS).read_text().splitlines()
    assert [line for line in lines if not line.startswith("%")] == [
        "\\setaft{after.s.one}{7}{7}{9}{}{}", "\\setaft{after.s.two}{30\\%}{3}{10}{10\\%}{60\\%}",
        "\\setaft{after.s.two.part}{3}{3}{10}{}{}", "\\setaft{after.t.ten}{$-$1.3}{}{40}{$-$2.5}{0.2}",
        "\\renewcommand{\\aftcount}{4}"]
    (generated / PR.MACROS).write_text("\n".join(lines[:-1]) + "\n")
    assert PR.check(ms, rows) == [f"{generated / PR.MACROS}: not what `idtrack-repro paper after --to` writes from "
                                  "the stored table"]


def test_the_supplementary_tables_are_written_from_the_stored_tables_with_their_summaries(tmp_path, monkeypatch):
    """`paper supplementary`: the list of stated numbers with their printed texts (a key without a value says why),
    the halves as stored with the held-out half so named, the table after the opening whole with the half in a
    reader's word, a README of every column, the summaries' rows by experiment and by part; the check names a file
    edited by hand or missing."""
    import csv as _csv

    from idtrack_reproducibility.paper import after as A
    from idtrack_reproducibility.paper import halves as H
    from idtrack_reproducibility.paper import supplementary as SU
    from idtrack_reproducibility.paper.stated import LIST

    assert SU.reader("the sealed half; a series is sealed. a.sealed.key, experiments/sealed/x") == (
        "the held-out half; a series is held out. a.sealed.key, experiments/sealed/x")
    repo, ms = tmp_path / "repo", tmp_path / "ms"
    (repo / "results" / "paper").mkdir(parents=True)
    (ms / "generated").mkdir(parents=True)
    head = ["key", "file", "filter", "column", "reduce", "half", "kind", "unit", "paired", "judged", "format",
            "clause", "constant", "waits"]
    listed = [["a.share", "results/experiments/sealed/aa/t.tsv", "{}", "right", "", "sealed", "accuracy", "a gene",
               "", "", '{"inner":{"decimals":1,"kind":"percent"},"kind":"held"}', "1", "", ""],
              ["a.gap", "results/experiments/aa/t.tsv", "{}", "gap", "", "sealed", "comparator", "a gene", "", "",
               '{"inner":{"decimals":1,"kind":"number","scale":100},"kind":"held"}', "3", "", ""],
              ["d.bar", "src/x/design.py", "", "BAR", "", "none", "design", "", "", "", '{"kind":"number"}', "", "",
               ""]]
    with open(repo / LIST, "w", newline="") as fh:
        w = _csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerows([head] + listed)
    cells = dict.fromkeys(H.COLUMNS, "0.5") | {"key": "a.share", "experiment": "aa", "file": "f.tsv", "differs": "1"}
    (repo / H.FILE).write_text("\t".join(H.COLUMNS) + "\n" + "\t".join(cells[c] for c in H.COLUMNS) + "\n")
    A.write(_after_rows(), repo)
    published = {v: k for k, v in SU.TABLE4_NAMES.items()}  # the published table names right and wrong
    columns = [published.get(name, name) for name, _ in SU.TABLE4]
    cell = {"subject": "x_tool", "form": "best", "organism": "homo_sapiens"}
    scored = {"lines": "12", "excluded": "0", "not_supported": "3", "posed": "9", "kept": "9", "right_all": "8",
              "wrong_all": "1", "error_all": "0", "rate_all": "0.8888888888888888", "wilson_low_all": "0.565",
              "wilson_high_all": "0.9801", "rate_best": "0.9", "idtrack_rate_answer": "1.0",
              "idtrack_rate_best": "1.0"}
    lines4 = [{**cell, "task": "a", "posed": "0"}, {**cell, "task": "b", **scored},
              {**cell, **scored, "subject": "y_tool", "task": "b", "right_all": "9", "wrong_all": "0",
               "rate_all": "1.0", "wilson_low_all": "0.7", "wilson_high_all": "1.0"},
              {**cell, **scored, "organism": "mus_musculus", "task": "c", "rate_all": "0.7131",
               "wilson_low_all": "0.6998021553216536", "wilson_high_all": "0.7265698459309826"}]
    body = "".join("\t".join(r.get(c, "") for c in columns) + "\n" for r in lines4)
    tools = "\t".join(columns) + "\n" + body
    (repo / SU.TOOLS).parent.mkdir(parents=True)
    (repo / SU.TOOLS).write_text(tools)
    (repo / SU.READING).write_text(
        "subject\ttask\tidtrack_wrong_sampled\tidtrack_known_limitation\ttool_wrong_sampled\t"
        + "\t".join(SU.READING_GROUPS) + "\n" + "x_tool\tb\t4\t0.25\t2\t0.5\t0.5\t0.0\t0.0\n"
        + "y_tool\tb\t0\t\t0\t\t\t\t\n")
    (ms / "generated" / "values.json").write_text(json.dumps({
        "a.share": {"plain": "93.0% (95% CI 92.0\u201394.0%)", "note": "a share, as a percentage", "root": "repository"},
        "d.bar": {"plain": "0.9", "note": "a number", "root": "repository"}}))
    assert SU.check(repo, ms) and all("not written" in p for p in SU.check(repo, ms))
    SU.write(repo, ms)
    assert SU.check(repo, ms) == []
    t1 = list(_csv.reader((ms / SU.FOLDER / SU.FILES[1]).open(), delimiter="\t"))
    assert t1[0][:4] == ["key", "value", "half", "experiment"] and len(t1) == 4
    assert t1[1][:4] == ["a.share", "93.0% (95% CI 92.0\u201394.0%)", "held-out", "aa"]
    assert t1[2][1] == "" and t1[2][6].startswith("not stated: the held-out half has fewer than 30")
    assert t1[3][2:4] == ["", ""]
    t2 = list(_csv.reader((ms / SU.FOLDER / SU.FILES[2]).open(), delimiter="\t"))
    assert "held_out_estimate" in t2[0] and not any("sealed" in c for c in t2[0]) and len(t2[0]) == len(t2[1])
    t3 = list(_csv.reader((ms / SU.FOLDER / SU.FILES[3]).open(), delimiter="\t"))
    assert [r[2] for r in t3[1:]] == ["after.s.one", "after.s.two", "after.s.two.part", "after.t.ten"]
    assert [r[4] for r in t3[1:]] == ["open", "both", "both", "held-out"] and t3[1][12] == "a count"
    readme = (ms / SU.FOLDER / SU.README).read_text()
    assert all(f in readme for f in SU.FILES.values()) and "held_out_low" in readme
    assert all(f"  {name}: " in readme for name, _ in SU.TABLE4 + SU.TABLE4_PRINTED)
    assert "idtrack_agree_answer" in readme and "rounded outwards" in readme
    one = (ms / "generated" / SU.SUMMARIES[1]).read_text().splitlines()[2:]
    assert one == ["aa & 2 & 2 & 0 & 0 & 0 \\\\", "the paper's own files & 1 & 0 & 0 & 0 & 1 \\\\", "\\midrule",
                   "all & 3 & 2 & 0 & 0 & 1 \\\\"]
    assert (ms / "generated" / SU.SUMMARIES[2]).read_text().splitlines()[2:] == ["aa & 1 & 1 \\\\", "\\midrule",
                                                                                "all & 1 & 1 \\\\"]
    three = (ms / "generated" / SU.SUMMARIES[3]).read_text().splitlines()[2:]
    assert three[0].startswith("5.1 & the census of public data") and three[0].endswith("& 3 & 0 \\\\")
    assert three[-1] == " & all & 4 & 1 \\\\"
    # the comparison with other tools: its rows as stored, its columns named for agreement with Ensembl's tables
    head4, _, body4 = (ms / SU.FOLDER / SU.FILES[4]).read_text().partition("\n")
    assert body4 == body and head4.split("\t") == [name for name, _ in SU.TABLE4]
    assert "agree_all" in head4 and "right_all" not in head4 and "right_all" in tools
    # its printed rows: every scored row, by task, organism and tool (highest agreement first): the share of the
    # task's lines the tool serves, the lines scored, the tool's agreement by both tests and IDTrack's answer on
    # the same lines by both; a task no tool was scored on is left out; the interval's ends are rounded outwards, so
    # that the printed interval holds the stored one (0.9801 prints 98.1, 0.69980 prints 69.9)
    four = (ms / "generated" / SU.SUMMARIES[4]).read_text().splitlines()[2:]
    assert four == [f"\\multicolumn{{7}}{{@{{}}l}}{{\\textbf{{b}}, {SU.TASK_WORDS['b']}}} \\\\",
                    "\\multicolumn{7}{@{}l}{\\emph{Human}} \\\\",
                    "\\quad y\\_tool & 75.0 & 9 & 100.0 (70.0--100.0) & 90.0 & 100.0 & 100.0 \\\\",
                    "\\quad x\\_tool & 75.0 & 9 & 88.9 (56.5--98.1) & 90.0 & 100.0 & 100.0 \\\\",
                    "\\addlinespace",
                    f"\\multicolumn{{7}}{{@{{}}l}}{{\\textbf{{c}}, {SU.TASK_WORDS['c']}}} \\\\",
                    "\\multicolumn{7}{@{}l}{\\emph{Mouse}} \\\\",
                    "\\quad x\\_tool & 75.0 & 9 & 71.3 (69.9--72.7) & 90.0 & 100.0 & 100.0 \\\\"]
    # its second part, the reading of the disagreements, whole: a dash where no line was sampled
    reading = (ms / "generated" / SU.READING_SUMMARY).read_text().splitlines()[2:]
    assert reading == ["x\\_tool & b & 2 & 50 & 50 & 0 & 0 & 4 & 25 \\\\",
                       "y\\_tool & b & 0 & -- & -- & -- & -- & 0 & -- \\\\"]
    (ms / SU.FOLDER / SU.FILES[3]).write_text("edited")
    assert SU.check(repo, ms) == [f"{ms / SU.FOLDER / SU.FILES[3]}: not what `idtrack-repro paper supplementary --to` "
                                  "writes from the stored tables"]


def test_no_tool_agrees_with_ensembls_tables_more_often_than_idtracks_answer():
    """What the paper says of the comparison with other tools (the Introduction, the Results, the Discussion and the
    title of Supplementary Table 4), read from the published table, in the form the tools are scored in (best): no
    tool agrees with Ensembl's tables more often than IDTrack's answer on the same kept lines, in any task or organism,
    by the exact test or the lenient one; every tool agrees less often on symbols, previous symbols and other
    databases' identifiers (tasks c, d, e) in every organism, and in human on every task but current gene IDs (task
    b), which most tools answer right on every line."""
    import csv as _csv
    from pathlib import Path

    from idtrack_reproducibility.paper import supplementary as SU

    with open(Path(__file__).resolve().parents[1] / SU.TOOLS, newline="") as fh:
        rows = [r for r in _csv.DictReader(fh, delimiter="\t")
                if r["form"] == "best" and r["kept"] and int(r["kept"]) and r["rate_all"]]
    assert rows and all(float(r["rate_all"]) <= float(r["idtrack_rate_answer"]) for r in rows)
    assert all(float(r["rate_best"]) <= float(r["idtrack_rate_best"]) for r in rows)
    names = [r for r in rows if r["task"] in ("c", "d", "e")]
    assert {r["organism"] for r in names} == {o for o, _ in SU.ORGANISMS}
    assert all(float(r["rate_all"]) < float(r["idtrack_rate_answer"]) for r in names)
    human = [r for r in rows if r["organism"] == "homo_sapiens"]
    assert all(float(r["rate_all"]) < float(r["idtrack_rate_answer"]) for r in human if r["task"] != "b")
    current = [float(r["rate_all"]) for r in human if r["task"] == "b"]
    assert 2 * sum(x == 1.0 for x in current) > len(current)


def test_the_accessions_are_told_by_pattern_counted_once_and_listed_where_first_named(tmp_path, monkeypatch):
    """An experiment's accessions come from its table of items and its manifest: a kind told by a pattern (a
    sample's file names its series too), a vendor's name of an item table told by the manifest's fetch of it, a
    failed fetch listed and not counted unless another fetch of it succeeded, `listed in` the item table before the
    manifest; an item table found nowhere is named; the check names a file edited by hand."""
    from idtrack_reproducibility.paper import accessions as AC

    repo, ms = tmp_path / "repo", tmp_path / "ms"
    head = "path\tindex\trequest_id\turl\tparams\tfetched\tstatus\tbytes\tsha256\tsource\treproducible\n"
    geo = "https://ftp.ncbi.nlm.nih.gov/geo/"
    rows = [("GSE1/GSM10_x.gz", geo + "samples/GSM10nnn/GSM10/suppl/GSM10_x.gz", "200"),
            ("GSE2/l.html", geo + "series/GSE2nnn/GSE2/suppl/", "404"),
            ("GSE3/a", geo + "series/GSE3nnn/GSE3/suppl/", "404"),
            ("GSE3/b", geo + "series/GSE3nnn/GSE3/suppl/b", "206"),
            ("v/m.tar.gz", "https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/m.tar.gz", "200"),
            ("e/x", "https://ftp.ensembl.org/pub/release-102/gtf/homo_sapiens/x.gtf.gz", "200"),
            ("q.json", "https://www.ebi.ac.uk/europepmc/webservices/rest/search", "200"),
            ("SOURCES.tsv", "", "")]
    (repo / AC.MANIFESTS / "ex").mkdir(parents=True)
    (repo / AC.MANIFESTS / "ex" / "fetched.tsv").write_text(head + "".join(
        f"{path}\t0\t\t{url}\t\t2026-12-01\t{status}\t1\t\tsrc\t\n" for path, url, status in rows))
    (repo / "results/experiments/ex/t").mkdir(parents=True)
    (repo / "results/experiments/ex/t/items.tsv").write_text("unit\tpmid\nGSE1\t123\npbmc3k\t\nlist_whole\t\n")
    monkeypatch.setattr(AC, "ITEMS", (AC.Item("ex", "t/items.tsv", ("unit", "pmid")),
                                      AC.Item("gone", "t/none.tsv", ("unit",))))
    monkeypatch.setattr(AC, "ROSTER", AC.Item("vocabularies", "nowhere/roster.tsv", ("address",)))
    acc = AC.collect(repo)
    got = {(r["kind"], r["accession"]): (r["listed_in"].rsplit("/", 1)[-1], r["status"]) for r in acc.rows}
    assert got == {("GEO series", "GSE1"): ("items.tsv:unit", "200"),
                   ("GEO samples", "GSM10"): ("fetched.tsv:url", "200"),
                   ("GEO series", "GSE2"): ("fetched.tsv:url", "404"),
                   ("GEO series", "GSE3"): ("fetched.tsv:url", "206"),
                   ("PubMed records", "123"): ("items.tsv:pmid", ""),
                   ("vendor datasets", "pbmc3k"): ("items.tsv:unit", "200"),
                   ("database releases", "Ensembl 102"): ("fetched.tsv:url", "200")}
    assert acc.untold == {"ex": 1} and acc.unclassified == {"ex": 1}
    assert acc.missing == ["gone: t/none.tsv", "vocabularies: nowhere/roster.tsv"]
    printed = AC.table_text(acc.rows).splitlines()[1:]
    assert printed[1] == ("ex & GEO series & 2 & \\texttt{fetched.tsv:url}; \\texttt{results/\\allowbreak "
                          "experiments/\\allowbreak ex/\\allowbreak t/\\allowbreak items.tsv:unit} \\\\")
    assert [r.split(" & ")[1:3] for r in printed] == [["GEO samples", "1"], ["GEO series", "2"],
                                                      ["PubMed records", "1"], ["database releases", "1"],
                                                      ["vendor datasets", "1"]]
    AC.write(repo, ms)
    assert AC.check(repo, ms) == []
    import gzip

    raw = (ms / AC.FILE).read_bytes()
    assert raw[4:8] == b"\0\0\0\0" and not raw[3] & 0x08  # no time stamp, no file name
    listed = gzip.decompress(raw).decode().splitlines()
    assert listed[0].split("\t") == list(AC.COLUMNS) and len(listed) == 8
    AC.write(repo, ms)
    assert (ms / AC.FILE).read_bytes() == raw
    (ms / AC.ROWS).write_text("edited")
    assert AC.check(repo, ms) == [f"{ms / AC.ROWS}: not what `idtrack-repro paper accessions --to` writes from the "
                                  "manifests and the item tables"]


def test_the_tables_the_parts_store_are_written_checked_and_named_by_the_paper_s_check(tmp_path, monkeypatch):
    """A stored table of a part is one the paper writes (`cli.WRITTEN`); one missing is named; one computed again is
    compared with the stored text, and one that no part computes, or that is not declared stored, is named."""
    from idtrack_reproducibility.paper import after as A
    from idtrack_reproducibility.paper import cli as P

    assert set(A.STORED) <= set(P.WRITTEN)
    assert all(rel.startswith("results/paper/after/") for rel in A.STORED)
    stored = ("results/paper/after/a.tsv", "results/paper/after/b.tsv")
    texts = {stored[0]: "x\n1\n", stored[1]: "y\n2\n"}
    assert A.check_stored(tmp_path, AFTER_DECLARED, stored)[:2] == [
        f"{rel}: not written (`idtrack-repro paper after`)" for rel in stored]
    assert A.compare_tables(texts, tmp_path, stored) == [f"{rel}: computed, not stored" for rel in stored]
    A.write_tables(texts, tmp_path)
    assert A.compare_tables(texts, tmp_path, stored) == []
    (tmp_path / stored[1]).write_text("y\n3\n")
    assert A.compare_tables(texts, tmp_path, stored) == [f"{stored[1]}: computed otherwise than stored"]
    assert A.unlisted({stored[0]: "", "results/paper/after/c.tsv": ""}, stored) == [
        "results/paper/after/c.tsv: computed, but not one of the stored tables (`after.STORED`)",
        f"{stored[1]}: stored, but no part computes it"]
    assert not [p for p in A.check_stored(tmp_path, AFTER_DECLARED, stored) if "a.tsv" in p or "b.tsv" in p]


def test_the_parts_share_one_reading_of_a_stored_table_and_one_word_for_a_name(tmp_path):
    """A table separated by tabs is read alike gzipped or not; `one` refuses none or several rows; a table's or a
    series' name enters a row's name in lower case with underscores; a count's row counts k of n."""
    import gzip

    from idtrack_reproducibility.paper.after import common as C

    (tmp_path / "t.tsv").write_text("a\tb\n1\tx\n1\ty\n")
    with gzip.open(tmp_path / "t.tsv.gz", "wt") as fh:
        fh.write("a\tb\n1\tx\n1\ty\n")
    rows = C.read_tsv(tmp_path / "t.tsv")
    assert rows == C.read_tsv(tmp_path / "t.tsv.gz") == list(C.iter_tsv(tmp_path / "t.tsv")) == [
        {"a": "1", "b": "x"}, {"a": "1", "b": "y"}]
    assert C.one(rows, a="1", b="y") == rows[1]
    with pytest.raises(ValueError):
        C.one(rows, a="1")
    with pytest.raises(ValueError):
        C.one(rows, a="2")
    assert [C.slug(w) for w in ("v11.5:macaca_fascicularis", "GPL1261", "geneAnnoMm10", "GSE243981")] == [
        "v11_5_macaca_fascicularis", "gpl1261", "geneannomm10", "gse243981"]
    r = C.count("5.6", "6.1", "after.x.y", "x", "sealed", 3, 10, "a count", "x.tsv")
    assert (r.unit, r.value, r.k, r.n, r.low, r.interval) == ("count", "3", "3", "10", "", "")


def _seq_line(**kw):
    base = dict(idtrack_n=1, idtrack_verdict="same", seq_class="one", seq_named="G1", record="none",
                idtrack_route="inferred")
    base.update(kw)
    return base


def test_part_5_5_reads_an_answer_by_the_sequence_instrument():
    """IDTrack's answer on a scored line: exact, a tie, another or nothing; the instrument names one gene; the
    inferred answers where the record ends; the verdict at the contests' bar from Wilson's ends."""
    from idtrack_reproducibility.paper.after import part5_record_sequence as P5

    line = _seq_line
    assert P5.outcome(line()) == "exact"
    assert P5.outcome(line(idtrack_n=3)) == "tie"
    assert P5.outcome(line(idtrack_verdict="part")) == "another"
    assert P5.outcome(line(idtrack_verdict="elsewhere", idtrack_n=2)) == "another"
    assert P5.outcome(line(idtrack_n=0, idtrack_verdict="")) == "nothing"
    assert P5.outcome(line(idtrack_verdict="no_answer")) == "nothing"
    assert P5.one_gene(line()) and P5.one_gene(line(seq_class="dominant"))
    assert not P5.one_gene(line(seq_class="several"))
    assert not P5.one_gene(line(seq_named="G1;G2"))
    assert not P5.one_gene(line(seq_named=""))
    rows = [line(), line(record="gene"), line(idtrack_route="recorded"), line(idtrack_n=0), line(seq_class="none")]
    assert P5.inferred_answers(rows) == [rows[0]]
    assert P5.bar_verdict(135, 138) == "holds"
    assert P5.bar_verdict(29, 31) == "short"
    assert P5.bar_verdict(28, 35) == "fails"


def test_part_5_5_reads_the_instrument_s_controls_and_its_genome(tmp_path):
    """The lowest control skips a pair without a value; the groups missed most come first, the total left out; the
    names of a genome file are the first words of its headers."""
    import gzip

    from idtrack_reproducibility.paper.after import part5_record_sequence as P5

    rows = [dict(release="1", sens_same="0.9"), dict(release="2", sens_same=""), dict(release="3", sens_same="0.5")]
    assert P5.lowest_control(rows)["release"] == "3"
    assert P5.lowest_control([dict(sens_same="")]) is None
    rows = [dict(kind="all", group="all", judged="10", pos_same="5"),
            dict(kind="all", group="lncrna", judged="6", pos_same="2"),
            dict(kind="all", group="protein_coding", judged="4", pos_same="3"),
            dict(kind="all", group="pseudogene", judged="0", pos_same="0"),
            dict(kind="one", group="lncrna", judged="6", pos_same="0")]
    assert P5.misses_by_group(rows) == [("lncrna", 4, 6), ("protein_coding", 1, 4)]
    p = tmp_path / "g.fa.gz"
    with gzip.open(p, "wt") as fh:
        fh.write(">1 dna:chromosome chromosome:oryCun2:1:1:100:1 REF\nACGT\n>GL018700 dna:scaffold\nAC\n")
    assert P5.fasta_names(p) == {"1", "GL018700"}


def test_part_5_5_counts_the_cells_of_the_situations_and_splits_the_second_tier_s_lines():
    """The second population of row 5.6 keeps the sealed half's cells of human and mouse, judged by the committees or
    the molecules, of a class IDTrack answers, with at least 30 judged units; the lines of row 5.8 split IDTrack's
    answer and the walk's by the instrument, a line without a gene first."""
    from idtrack_reproducibility.paper.after import part5_record_sequence as P5

    base = dict(half="sealed", organism="homo_sapiens", truth="committees", cls="half", judged_units="31", judged="31")
    rows = [base, dict(base, half="both"), dict(base, organism="all"), dict(base, truth="sequence"),
            dict(base, cls="apart"), dict(base, judged_units="29"), dict(base, truth="molecules", organism="mus_musculus")]
    assert P5.situation_cells(rows) == [rows[0], rows[-1]]
    line = _seq_line
    assert P5.idtrack_split(line(seq_class="none", idtrack_verdict="same")) == "no_gene"
    assert P5.idtrack_split(line()) == "exact"
    assert P5.idtrack_split(line(idtrack_n=2)) == "tie"
    assert P5.idtrack_split(line(idtrack_verdict="copy")) == "copy"
    assert P5.idtrack_split(line(idtrack_verdict="part")) == "part"
    assert P5.idtrack_split(line(idtrack_verdict="elsewhere")) == "elsewhere"
    assert P5.walk_split(dict(seq_class="none", tier2_verdict="same")) == "no_gene"
    assert P5.walk_split(dict(seq_class="one", tier2_verdict="same")) == "right"
    assert P5.walk_split(dict(seq_class="several", tier2_verdict="touch")) == "touch"
    assert set(P5.CLASSES) >= {"exact", "tie", "right", "copy", "part", "touch", "elsewhere", "no_gene"}


def _cell_unit(**kw):
    base = dict(gene_id="G", read="100", half="sealed", in_cell="1", in_lines="0", holder="0", genes="A",
                truth_kind="one", truth_gene="A", region="primary", record="none", tier2_verdict="no_answer")
    base.update(kw)
    return base


def test_part_5_5_scores_a_unit_by_the_reliability_of_answers_rule():
    """An answer scores 1/k where the truth's gene is among its k genes and is exact where it is that gene alone; a
    cell's counts leave out the units without a truth of one gene; a unit's half and what the scored lines say of
    it."""
    from idtrack_reproducibility.paper.after import part5_record_sequence as P5

    unit = _cell_unit
    assert P5.rule_score(["A"], "A") == (1.0, 1)
    assert P5.rule_score(["A", "B"], "A") == (0.5, 0)
    assert P5.rule_score(["B"], "A") == (0.0, 0)
    assert P5.rule_score([""], "A") == (0.0, 0)
    units = [unit(), unit(genes="A;B"), unit(genes="B"), unit(truth_kind="several", truth_gene=""),
             unit(truth_kind="", truth_gene="")]
    assert P5.cell_counts(units) == dict(units=5, no_truth_one_gene=2, judged=3, right=1.5, right_exact=1)
    assert P5.in_half(unit(), "sealed") and P5.in_half(unit(), "both") and not P5.in_half(unit(), "open")
    assert not P5.in_half(unit(half=""), "both")
    assert P5.cell_line(unit(in_lines="1")) == "lines"
    assert P5.cell_line(unit(region="patch")) == "not_primary"
    assert P5.cell_line(unit()) == "record_none"
    assert P5.cell_line(unit(record="gene")) == "record_gene"
    assert P5.cell_line(unit(record="transcript_or_translation", tier2_verdict="copy")) == "tier2_copy"


def test_parts_5_6_to_5_8_read_bands_tables_and_lists():
    """A band's width in releases; the papers without a band left out; tables within a number of points and wholly
    below zero; a mutation row's NCBI gene id; the best route of one existing source; an interval written as text;
    lists equal id for id counted once; the largest merged id with a count."""
    from idtrack_reproducibility.paper.after import part6_names as P6
    from idtrack_reproducibility.paper.after import part7_crossmodal as P7
    from idtrack_reproducibility.paper.after import part8_lists_portal_models as P8

    assert P6.width("55-103") == 49 and P6.width("87") == 1
    assert P6.band_widths([dict(band="48|49|50"), dict(band=""), dict(band="|"), dict(band="110")]) == [3, 1]
    assert P7.within([0.01, -0.01, 0.0101, -0.02, 0.0], 1) == 3
    assert P7.within([0.01, -0.01, 0.0101, -0.02, 0.0], 2) == 5
    rows = [dict(right_diff_high_unit="-0.001"), dict(right_diff_high_unit="0.0"), dict(right_diff_high_unit="nan"),
            dict(right_diff_high_unit="")]
    assert P7.below_zero(rows) == rows[:1]
    assert P7.has_ncbi_id("TP53|7157")
    assert not P7.has_ncbi_id("AGMO|") and not P7.has_ncbi_id("X|0") and not P7.has_ncbi_id("Y")
    rows = [dict(route="idtrack", role="idtrack", right_share="0.99"),
            dict(route="coalesced", role="coalesced", right_share="0.98"),
            dict(route="committee", role="source", right_share="0.9"),
            dict(route="alias", role="own_key", right_share="0.95"),
            dict(route="seq", role="ceiling", right_share="1.0")]
    assert P7.best_single(rows)["route"] == "alias"
    assert P8.ci("(-0.00261, 0.00236)") == (-0.00261, 0.00236)
    assert P8.distinct_lists({"a": ["G1", "G2"], "b": ["G1", "G2"], "c": ["G2", "G1"]}) == 2
    rows = [dict(record_class="merged_into_present", census_nnz="10", name="A"),
            dict(record_class="merged_into_present", census_nnz="absent", name="B"),
            dict(record_class="replaced", census_nnz="99", name="C"),
            dict(record_class="merged_into_present", census_nnz="12", name="D")]
    assert P8.largest_merged(rows)["name"] == "D"


def test_part_5_9_reads_a_question_a_lineage_split_by_a_fold_and_an_answer_of_a_rule_not_applied():
    """A question asks a gene id when its asked id is an Ensembl gene id (versions dropped); a text's gene ids; ids
    taken to their lineages (an id the record does not name is its own unit); the lineages a fold splits; a tie, the
    id itself, the tie of exactly the record's genes; a unit counts where every line of it holds."""
    from idtrack_reproducibility.paper.after import part9_fold_contests as P9

    assert P9.asked_gene("a1|ENSG00000211604.3|53|115") == ("ENSG00000211604", "53", "115")
    assert P9.asked_gene("astar_db|ENSG00000006062|56|115|HGNC Symbol") == ("ENSG00000006062", "56", "115")
    assert P9.asked_gene("astar_tx|ENST00000000233|80|115") is None
    assert P9.asked_gene("name_ambiguous_to_set|A2MP1|None|115|None|best") is None
    assert P9.asked_gene("a1|ENSG00000211604") is None
    assert P9.named_genes('{"id": "ENSG00000000003.15", "expect": ["ENSG00000000005", "ENST00000000233"]}') == {
        "ENSG00000000003", "ENSG00000000005"}
    lineage = {"G1": "G1", "G2": "G1", "G3": "G3"}
    assert P9.units_of(["G2", "G3", "G9"], lineage) == {"G1", "G3", "G9"}
    assert P9.lineages_held(["G1", "G4"], {"G1", "G3"}) == 1
    genes = [("G1", "G1", "open"), ("G2", "G1", "sealed"), ("G3", "G3", "open"), ("G4", "G3", "open")]
    assert P9.split_lineages(genes) == {"G1": {"G1", "G2"}}
    assert P9.is_tie(["A", "B"]) and not P9.is_tie(["A"]) and not P9.is_tie([])
    assert P9.is_id_itself(["G1"], "G1") and not P9.is_id_itself(["G1", "G2"], "G1")
    assert P9.is_record_tie(["B", "A"], ["A", "B"]) and not P9.is_record_tie(["A"], ["A"])
    assert not P9.is_record_tie(["A", "B"], ["A", "B", "C"])
    assert P9.units_whole([("u1", True), ("u1", True), ("u2", True), ("u2", False), ("u3", True)]) == (2, 3)


# ---- the independent recomputation (docs/recomputation.md) -------------------------------------------------------


def _recomputation_repository(tmp_path, records, notes=""):
    """A repository with a list of two keys, a record per group (`records`: group -> rows) and notes."""
    from idtrack_reproducibility.paper import recomputed as RC

    (tmp_path / "results" / "paper").mkdir(parents=True)
    (tmp_path / "results" / "paper" / "stated.tsv").write_text("key\tfile\na.one\tx\na.two\tx\n")
    (tmp_path / "recomputation" / "records").mkdir(parents=True)
    for group in RC.GROUPS:
        body = "".join("\t".join(r) + "\n" for r in records.get(group, []))
        (tmp_path / "recomputation" / "records" / f"{group}.tsv").write_text(
            "key\tstated\trecomputed\tagrees\thow\tscript\n" + body)
    (tmp_path / "recomputation" / "notes.tsv").write_text("key\tdifference\treason\n" + notes)
    return tmp_path


def test_a_record_s_words_are_read_as_one_of_three_verdicts():
    from idtrack_reproducibility.paper import recomputed as RC

    assert RC.verdict("yes") == RC.verdict("yes (rounding)") == "agrees"
    assert RC.verdict("no") == RC.verdict("no (third decimal)") == "differs"
    assert RC.verdict("not recomputed") == "not recomputed"
    assert RC.verdict("maybe") is None and RC.verdict("yesterday") is None


def test_the_recomputation_s_table_is_one_row_per_key_of_the_list_with_its_size_or_reason(tmp_path):
    """Every key of the list once, in its order, with the printed stated value; a difference carries its size, a key
    not recomputed its reason; a key of no record, a key recorded twice, a verdict without its note and a note on a key
    that agrees are refused; the counts add up."""
    from idtrack_reproducibility.paper import recomputed as RC

    words = {"a.one": "1,173", "a.two": "56.4%"}
    repo = _recomputation_repository(
        tmp_path, {"recount": [("a.two", "56.4%", "0.5641", "no (last digit)", "h", "recomputation/recount/x.py")],
                   "fold": [("a.one", "1173", "1173", "yes", "h", "recomputation/fold/y.py"),
                            ("halves.tsv:a.one", "", "", "yes", "", "")]},
        "a.two\t0.0001\t\n")
    rows, problems = RC.rows(repo, words=words)
    assert problems == []
    assert [r["key"] for r in rows] == ["a.one", "a.two"]
    assert rows[0]["stated"] == "1,173" and rows[0]["verdict"] == "agrees" and rows[0]["group"] == "fold"
    assert rows[1]["verdict"] == "differs" and rows[1]["difference"] == "0.0001"
    assert RC.counts(rows) == {"keys": 2, "recomputed": 2, "agree": 1, "differ": 1, "not_recomputed": 0}
    assert RC.text(rows).splitlines()[0].split("\t") == list(RC.COLUMNS)
    bad = _recomputation_repository(
        tmp_path / "bad", {"recount": [("a.one", "", "", "not recomputed", "", "")],
                           "fold": [("a.one", "", "", "yes", "", "")]}, "a.three\t\twhy\n")
    problems = RC.rows(bad, words=words)[1]
    assert any("recorded by recount and by fold" in p for p in problems)
    assert any(p.startswith("a.two: on the list, in no record") for p in problems)
    assert any("not recomputed, and the notes give no reason" in p for p in problems)
    assert any(p.startswith("a.three: a note on a key") for p in problems)


def test_the_stored_recomputation_holds_every_key_of_the_list_once_and_reads_nothing_of_the_package():
    """The stored table's form: the list's keys in its order, three verdicts, a size for every difference and a
    reason for every key not recomputed, the counts adding up; and the recomputation's scripts import nothing of this
    package, which imports nothing of them."""
    import csv
    from pathlib import Path

    from idtrack_reproducibility.paper import recomputed as RC

    root = Path(__file__).resolve().parents[1]
    stored = list(csv.DictReader(open(root / RC.FILE, encoding="utf-8"), delimiter="\t"))
    keys = [r["key"] for r in csv.DictReader(open(root / "results/paper/stated.tsv", encoding="utf-8"),
                                               delimiter="\t")]
    assert [r["key"] for r in stored] == keys
    assert {r["verdict"] for r in stored} <= set(RC.VERDICTS)
    assert all(r["difference"] for r in stored if r["verdict"] == "differs")
    assert all(r["reason"] for r in stored if r["verdict"] == "not recomputed")
    c = RC.counts(stored)
    assert c["keys"] == len(keys) == c["recomputed"] + c["not_recomputed"] and c["recomputed"] == c["agree"] + c["differ"]
    assert RC.rows(root, words={r["key"]: r["stated"] for r in stored})[1] == []
    for script in (root / RC.FOLDER).rglob("*.py"):
        assert not re.search(r"^\s*(from|import)\s+idtrack_reproducibility", script.read_text(), re.M), script
    for module in (root / "src").rglob("*.py"):
        assert not re.search(r"^\s*(from|import)\s+recomputation\b", module.read_text(), re.M), module


def test_the_recomputation_s_counts_are_written_for_the_manuscript(tmp_path):
    from idtrack_reproducibility.paper import recomputed as RC

    repo = _recomputation_repository(tmp_path / "r", {"fold": [("a.one", "1", "1", "yes", "", ""),
                                                              ("a.two", "2", "", "not recomputed", "", "")]},
                                     "a.two\t\tnot read\n")
    rows, _ = RC.rows(repo, words={"a.one": "1", "a.two": "2"})
    (repo / RC.FILE).write_text(RC.text(rows))
    (repo / RC.SPLIT).write_text("experiment\tfiles\tfiles_without_unit_column\trows\trows_half_differs_from_hash\t"
                                 "units\topen_units\tsealed_units\tunits_in_both_halves\n"
                                 "e\t1200\t1\t5\t0\t4\t2\t2\t0\nf\t2369\t2\t7\t0\t6\t3\t3\t0\n")
    written = RC.write_generated(tmp_path / "m", repo)
    tex = written[0].read_text().splitlines()
    assert "\\setrecval{split_files}{3,569}" in tex and "\\setrecval{not_recomputed}{1}" in tex
    assert json.loads(written[1].read_text())["keys"] == {"value": 2, "text": "2"}
    assert RC.check_generated(tmp_path / "m", repo) == []
    written[0].write_text("edited\n")
    assert RC.check_generated(tmp_path / "m", repo) == [f"{written[0]}: not what `idtrack-repro paper recomputed "
                                                         "--to` writes"]
