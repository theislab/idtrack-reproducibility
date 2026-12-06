"""The paper's machinery (docs/paper.md): the formats and directional rounding of its numbers, the registry and its
refusals, the generated tables, where an experiment's table is read from, the style of its figures (sizes, faces,
the palette's distances, the tints as grounds), the objects and the ribbons, the stored cases, the forms of a panel,
and every figure drawn without its data."""
import json
import re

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
    draw.stamp(ax, 1.0, 1.0, "release 84", "2016")
    gutter, top = draw.open_volume(ax, 2.0, 1.0, 1.6, 0.8)
    assert gutter == pytest.approx(2.8) and top < 1.8
    draw.entry(ax, 3.8, 1.0, 1.0, 0.8)
    ends = draw.gene_model(ax, 0.5, 2.5, 0.3, 150, 250, [(150, 170), (220, 250)], "-", (100, 300))
    assert ends == pytest.approx((1.0, 2.0))
    beads, tall = draw.molecules(ax, 0.5, 0.2, 2500, 100, columns=10)
    assert beads == 25 and tall > 0  # 25 beads: three rows
    for kind in draw.STATEMENTS:
        draw.statement(ax, kind, 3.0, 0.3)
        draw.statement(ax, kind, 3.4, 0.3, size=0.62)
        draw.tie(ax, kind, 3.2, 4.0, 0.3)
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
    draw.carried_key(ax, 0.2, 0.2, (("record", "a"), ("inferred", "b"), ("another", "c"), ("assembly", "d")),
                     (0, 2, 2, 2))
    rings = draw.dating_strip(ax, [1, 2, 3, 4, 5], [40, 3, 0, 0, 12], 1.2, 0.3, 40, 0.5)
    assert rings == [3, 4]  # a ring where the release holds every identifier, on the grey ground of the gap
    band = tuple(int(style.BAND[i:i + 2], 16) / 255 for i in (1, 3, 5))
    gap = [q for q in ax.patches if q.get_facecolor()[:3] == pytest.approx(band)]
    assert len(gap) == 1 and gap[0].get_x() == pytest.approx(2.5) and gap[0].get_width() == pytest.approx(2.0)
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
    assert set(style.RESTS.values()) == set(style.HUES.values())
    assert style.RIBBON["lead"] > style.RIBBON["path"] >= style.RIBBON["lane"]  # a ribbon covers its lane's bed


def test_a_reading_follows_the_lanes():
    """The shared follower of a stored reading: the entry of a name, a new version, a merge into another lane, an
    inferred link, and an end without a gene."""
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
    read = {"gene": "ENSA", "by": "name", "read_at": 102, "to_release": 110, "status": "converted",
            "steps": [{"reason": "new_version", "from": "ENSA.1", "to": "ENSA.2", "old_release": 104,
                       "new_release": 105}]}
    drawn: set = set()
    assert panels.follow(ax, at, read, lanes, lead=True, drawn=drawn) == "ENSA"
    merged = {"gene": "ENSB", "by": "id", "read_at": 102, "to_release": 110, "status": "converted",
              "steps": [{"reason": "merge", "from": "ENSB.1", "to": "ENSA.2", "old_release": 106,
                         "new_release": 107}]}
    assert panels.follow(ax, at, merged, lanes, drawn=drawn) == "ENSA"
    hopped = {"gene": "ENSD", "by": "id", "read_at": 102, "to_release": 110, "status": "converted",
              "steps": [{"reason": "bridge_near", "from": "ENSD.1", "to": "a name", "release": 105},
                        {"reason": "bridge_far", "from": "a name", "to": "ENSC.1", "release": 106}]}
    assert panels.follow(ax, at, hopped, lanes, drawn=drawn) == "ENSC"
    ended = {"gene": "ENSD", "by": "id", "read_at": 102, "to_release": 110, "status": "no_conversion", "steps": []}
    assert panels.follow(ax, at, ended, lanes, drawn=drawn) is None
    # two readings that run together on a lane are drawn once: the merged row adds no second ribbon on its new lane
    assert sum(1 for k in drawn if k[0] == "ENSA") == 1


def test_the_further_forms_draw_and_say_what_was_not_judged():
    """A page's rows, a labelled verdict matrix, a unit chart, paired rows on a logarithmic axis, a slope and small
    multiples on one release axis; none leaves an unjudged count to be read as zero."""
    style = pytest.importorskip("idtrack_reproducibility.paper.figures.style")
    pytest.importorskip("idtrack")
    from idtrack_reproducibility.paper.figures import draw, panels

    fig = style.figure(3.0)
    ax = fig.add_axes((0, 0.5, 1, 0.5))
    ax.set_xlim(0, style.WIDTH)
    ax.set_ylim(0, 1.5)
    ys = draw.listing(ax, 0.1, 0.5, 1.2, "a list", "3 rows", [("id A", "one"), ("id B", "two"), ("id C", "three")],
                      grounds={1: ("external", "the name in bold")}, framed=(0,), bold=(1,))
    assert len(ys) == 3 and ys[0] > ys[1] > ys[2]
    assert any((q.get_gid() or "") == "ground:external:the name in bold" for q in ax.patches)
    draw.verdicts(ax, 2.5, 1.2, ("one case", "another"), (("by gene id", "usual", False), ("IDTrack", "idtrack",
                                                                                          True)),
                  (("right", "lost"), ("another", None)), counts=(("12", None), ("3", None)))
    texts = [t.get_text() for t in ax.texts]
    assert draw.NOT_JUDGED in texts and {"one case", "another", "IDTrack", "12"} <= set(texts)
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
    log = fig.add_axes((0.4, 0.1, 0.2, 0.3))
    rows = draw.paired(log, [draw.Pair("a table of names", "rows", 0.3, 0.004, "3,000", "40", between=0.03,
                                       harm="12", case=("an old name", "today’s name")),
                             draw.Pair("old ids", "ids", 0.02, 0.0, "200", "0", harm="0"),
                             draw.Pair("names in papers", "names", 0.12, None, "21", "")],
                       limits=(0.0003, 0.6), ticks=(0.001, 0.01, 0.1), show_harm=True)
    assert len(rows) == 3 and log.get_xscale() == "log"
    assert [t.get_text() for t in log.get_xticklabels()] == ["0.1%", "1%", "10%"]  # plain numbers at a log axis
    words = [t.get_text() for t in log.texts]
    assert "\u00d775" in words and words.count(draw.NOT_JUDGED) == 2  # the factor; an unjudged value says so
    lines = fig.add_axes((0.7, 0.1, 0.2, 0.3))
    lines.set_ylim(0, 1)
    draw.slope(lines, (("a list", 0.3, 0.8), ("another", 0.5, 0.6)), heads=("usual", "IDTrack"), lead=(0,))
    assert "80%" in [t.get_text() for t in lines.texts]
    axes, scale = panels.multiples(fig, 0.3, 0.2, 1.2, (0.2, 0.2, 0.2), 100, 110, labels="none", years=False)
    assert len(axes) == 3 and all(a.get_xlim() == axes[0].get_xlim() for a in axes) and scale.x(110) == 10
    assert axes[0].get_position().y0 > axes[1].get_position().y0 > axes[2].get_position().y0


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
    assert sum(whole["read_by_id"].values()) == page["lists"][0]["rows"]
    read = whole["without_partner_read"]
    assert read["record"] + read["inferred"] + read["none"] <= read["rows"] == whole["older_without_partner"]
    judged = whole["read_and_asked_at_the_newer_release"]
    assert judged["own_id_in_the_newer_list"] == whole["shared_ids"] and judged["not_judged"] == read["rows"]
    assert judged["on_the_own_id"] + judged["on_another_row"] + judged["own_id_and_no_row"] == whole["shared_ids"]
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
        cases._loci(data, tmp_path)
    label = sources.label("recount", tmp_path)
    truth = _recount_pair(data, cases, label)
    loci = cases._loci(data, tmp_path)
    assert (loci["a"], loci["b"]) == (93, TARGET) and len(loci["cases"]) == 3
    for case in loci["cases"]:
        assert sum(g["molecules"] for g in case["goes_to"]) == case["molecules"] == 100
        assert all(v["right"] + v["another_gene"] <= case["molecules"] for v in case["routes"].values())
        assert set(case["routes"]) == set(cases.ROUTES)
    rel = truth.relative_to(data).as_posix()
    assert f"{rel}/genes_idtrack_{label}.tsv" in loci["read_from"] and f"{rel}/table.parquet" in loci["read_from"]
    (truth / f"genes_idtrack_{label}.tsv").unlink()  # the answers of another version of IDTrack are not read
    with pytest.raises(sources.Awaited):
        cases._loci(data, tmp_path)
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
    assert reg["fig1.a.join.own"].raw + reg["fig1.a.join.not_judged"].raw >= reg["fig1.a.whole.by_id"].raw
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
        sources.locate("results/g/main/all/by_distance.tsv", repository, data)


def test_a_sealed_twin_is_read_from_the_repository_once_opened_and_awaited_before(tmp_path):
    """A file declared sealed is named by its path once the fold is opened and read from the repository alone, never
    from the data root; the first figure draws IDTrack's dating of the pilot's lists from the published half, and adds
    the held-out series' lists of the twin once the twin is there."""
    from idtrack_reproducibility.paper import sources
    fig1 = pytest.importorskip("idtrack_reproducibility.paper.figures.fig1_date")

    repository, data = tmp_path / "repository", tmp_path / "data"
    twin = "results/experiments/sealed/survey/records/series_datings_mus_musculus_sealed.jsonl"
    stored = data / "experiments" / "survey" / "records"
    stored.mkdir(parents=True)
    (stored / "series_datings_mus_musculus.jsonl").write_text('{"series": "open", "list": "a"}\n')
    (stored / "series_datings_mus_musculus_sealed.jsonl").write_text('{"series": "held", "list": "b"}\n')

    class Src:
        def jsonl(self, path):
            return sources.jsonl(path, repository, data)

    with pytest.raises(sources.Awaited):  # the twin in the data root is never read before the opening
        sources.locate(twin, repository, data)
    assert [r["series"] for r in fig1._series_datings(Src(), "mus_musculus")] == ["open"]
    (repository / twin).parent.mkdir(parents=True)
    (repository / twin).write_text('{"series": "held", "list": "b"}\n')
    assert sources.locate(twin, repository, data) == ("repository", twin)
    assert [r["series"] for r in fig1._series_datings(Src(), "mus_musculus")] == ["open", "held"]
    with pytest.raises(ValueError, match="names no sealed file"):
        sources.locate("results/experiments/sealed/survey", repository, data)


def test_a_label_and_an_undeclared_table():
    from idtrack_reproducibility.paper import sources

    assert sources.declared("portal", f"scored_{sources.LABELS['portal']}/policies.tsv") == "publish"
    assert sources.declared("survey", "records/series_datings_mus_musculus.jsonl") == "publish"
    assert sources.declared("survey", "records/datings_mus_musculus.jsonl") is None
    assert sources.declared("survey", "records/readings.jsonl") is None
    with pytest.raises(ValueError, match="no label"):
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


def test_a_field_a_stored_file_does_not_hold_yet_is_awaited(tmp_path):
    """A stored summary written before a field was (the age from a band's newest release) registers nothing for it,
    so the figure prints the sentence without the number; once the field is there, it is read."""
    from idtrack_reproducibility.paper import numbers
    from idtrack_reproducibility.paper.cli import ROOT
    records = tmp_path / "experiments" / "survey" / "records"
    records.mkdir(parents=True)
    age = ["dating", "age_months", "from_newest", "ids_one_per_series", "p50"]
    stored = records / "summary_dating.json"
    stored.write_text(json.dumps({"dating": {"age_months": {"ids_one_per_series": {"p50": 58}}}}))
    reg = V.Registry(ROOT, tmp_path)
    numbers._published(reg, "fig1.census.age.median", numbers.SURVEY_DATING, V.count(), keys=age)
    assert "fig1.census.age.median" not in reg.values
    stored.write_text(json.dumps({"dating": {"age_months": {"from_newest": {"ids_one_per_series": {"p50": 56}}}}}))
    reg = V.Registry(ROOT, tmp_path)
    numbers._published(reg, "fig1.census.age.median", numbers.SURVEY_DATING, V.count(), keys=age)
    assert reg["fig1.census.age.median"].raw == 56


def test_a_published_experiment_is_read_at_the_label_its_provenance_names(tmp_path):
    """A run on an installed IDTrack labels its tables by the version (`0.1.3`), a run on a checkout by the commit:
    the paper reads a published experiment at the label its rows of provenance.tsv carry, not at the stored one."""
    from idtrack_reproducibility.paper import sources
    folder = tmp_path / "results" / "experiments" / "portal" / "scored_9.9.9"
    folder.mkdir(parents=True)
    (folder / "policies.tsv").write_text("a\n1\n")
    (tmp_path / "results" / "experiments" / "provenance.tsv").write_text(
        "file\tsha256\texperiment\tunit\tsource\tsource_sha256\tstamp\tmade\tidtrack\n"
        "results/experiments/portal/scored_9.9.9/policies.tsv\tx\tportal\tportal:score\ts\tx\tx\tt\t9.9.9\n")
    assert sources.locate("results/experiments/portal/scored_{label}/policies.tsv", tmp_path) == (
        "repository", "results/experiments/portal/scored_9.9.9/policies.tsv")
    assert sources.published_label("connected", tmp_path) is None  # not published: the stored label applies
